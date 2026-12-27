#include "grid_cost.h"

#include <algorithm>
#include <cmath>
#include <limits>

namespace ModuleGint
{
GridSpans::GridSpans(int rows) : delta_(rows + 1, 0) {}

void GridSpans::add(int width, int first, int past)
{
    // An image can have holes. Intersecting its first-to-last interval
    // with another interval bounds the row range used by PhiOperator.
    delta_[first] += width;
    delta_[past] -= width;
    const int rows = static_cast<int>(delta_.size()) - 1;
    // Density uses a full SYMM for each image, even on partial tiles.
    self_ += double(width) * width * (rows - (past - first));
    ++images_;
    width_ += width;
}

void GridSpans::finish(GridLoad& load)
{
    if (!images_) { return; }
    const int rows = static_cast<int>(delta_.size()) - 1;
    int live = 0;
    for (auto& change : delta_)
    {
        live += change;
        load.products += double(live) * live;
        change = 0;
    }
    // The diagonal correction and the density dot and potential scale.
    load.orbitals += double(width_) * rows;
    load.products += self_ + 2.0 * width_ * rows;
    // Two triangular traversals. This second estimate covers the case
    // where starting many small matrix products dominates the arithmetic.
    load.calls += double(images_) * (images_ + 1.0);
    images_ = 0;
    width_ = 0;
    self_ = 0;
}

void GridCost::add(const GridLoad& load, int ranks, int workers, bool spinor)
{
    products_ += load.products;
    calls_ += load.calls;
    arithmetic = std::max(arithmetic, load.products / workers);
    busiest_ = std::max(busiest_, load.calls / workers);
    dispatch = calls_ > 0 ? busiest_ * (products_ / calls_) : 0;

    // The conversions exchange index lists and values in both directions.
    // Count the largest local bank and mean replicated traffic separately:
    // all-to-all makes extra copies on other ranks visible to a busy owner.
    peak_elements = std::max(peak_elements, load.elements);
    total_elements += load.elements;
    // Compare per real field. A spinor block transfers four complex values
    // for four real fields in one call, with just one atom-pair map.
    const double index_slots = load.indices * ranks * sizeof(int) / sizeof(double);
    const double slots = spinor ? 2.0 * load.elements + 0.25 * index_slots : load.elements + index_slots;
    peak_matrix_ = std::max(peak_matrix_, slots);
    total_matrix_ += slots;
    // Conservative streaming estimate: a cache line of work per serialized
    // gather/scatter, four passes per matrix (pack, transfer, unpack, add).
    constexpr double line = 64.0 / sizeof(double);
    matrix = 2.0 * 4.0 * line * (peak_matrix_ + total_matrix_ / ranks);

    // Count actual two-way payload and local copy/clear operations. Charge
    // a page per active peer for message startup. Native has none of these.
    constexpr double startup = 4096.0 / sizeof(double);
    const double traffic = load.copies + 2.0 * (load.wire + startup * load.peers);
    exchange = std::max(exchange, traffic);
    total_exchange_ += traffic;
    sent_received += load.wire;

    // Bandwidth limit, in double slots. Both the weighted orbitals and
    // the contracted density have a read, a write and two operand reads.
    // Aggregate contention matters even if the worst peer barely changes.
    // The same peak-plus-mean convention applies to the matrix transfers.
    peak_orbitals_ = std::max(peak_orbitals_, load.orbitals);
    streaming = 8.0 * peak_orbitals_ + matrix / line + 2.0 * (exchange + total_exchange_ / ranks);
}

double GridCost::difference(const GridCost& native) const
{
    // Require savings in each supported cost model. A draw,
    // including roundoff at the scale of the scores, preserves ownership.
    const double extra = (matrix - native.matrix) + (exchange - native.exchange);
    double cost = std::max(arithmetic - native.arithmetic, dispatch - native.dispatch) + extra;
    const double scale = std::max(native.arithmetic, native.dispatch) + native.matrix + native.exchange;
    if (!std::isfinite(cost) || !std::isfinite(scale) || !std::isfinite(streaming))
    {
        return std::numeric_limits<double>::infinity();
    }
    if (native.peak_orbitals_ > 0)
    {
        // Express a change in working-set traffic in units of the same
        // original layout. Never add bandwidth and arithmetic timings.
        const double bandwidth = scale * ((streaming - native.streaming) / native.streaming);
        cost = std::max(cost, bandwidth);
    }
    return std::abs(cost) <= 16 * std::numeric_limits<double>::epsilon() * scale ? 0.0 : cost;
}
} // namespace ModuleGint
