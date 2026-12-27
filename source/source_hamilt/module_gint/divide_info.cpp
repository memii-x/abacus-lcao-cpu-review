#include "divide_info.h"

#ifdef __MPI
#include "grid_boxes.h"
#include "grid_cost.h"
#include "source_base/module_parallel/para_world.h"
#include "source_base/parallel_device.h"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <limits>
#include <utility>
#endif

namespace ModuleGint
{

DivideInfo::DivideInfo(
    int startidx_bx_old, int startidx_by_old, int startidx_bz_old,
    int nbx_old, int nby_old, int nbz_old,
    std::shared_ptr<const UnitCellInfo> unitcell_info, bool is_redevided)
    : startidx_bx_old_(startidx_bx_old), startidx_by_old_(startidx_by_old), startidx_bz_old_(startidx_bz_old),
      nbx_old_(nbx_old), nby_old_(nby_old), nbz_old_(nbz_old),
      startidx_bx_new_(startidx_bx_old), startidx_by_new_(startidx_by_old), startidx_bz_new_(startidx_bz_old),
      nbx_new_(nbx_old), nby_new_(nby_old), nbz_new_(nbz_old),
      unitcell_info_(unitcell_info), is_redivided_(is_redevided)
    {
        if(!is_redivided_)
        {
            localcell_info_ = std::make_shared<LocalCellInfo>(startidx_bx_new_, startidx_by_new_, startidx_bz_new_,
                                                            nbx_new_, nby_new_, nbz_new_, unitcell_info_);
        }
        // Paired redistribution starts from a copy of this original FFT box.
    }


#ifdef __MPI
namespace
{
using SlabClock = std::chrono::steady_clock;
constexpr int potential_tag = 26701;
constexpr int density_tag = 26702;

double elapsed_since(const SlabClock::time_point& start)
{
    return std::chrono::duration<double>(SlabClock::now() - start).count();
}
} // namespace

// Gint entry points are sequential on a rank. A single geometry owns the
// mapped field or density increment and the donor's contiguous wire buffer.
struct DivideInfo::Exchange
{
    MPI_Comm comm = MPI_COMM_NULL;
    int rank = 0;
    int step = 0;
    std::size_t count = 0;
    std::size_t omitted = 0;
    std::vector<GridLink> fft_links;
    std::vector<GridLink> grid_links;
    std::vector<std::vector<double>> channels;
    double* channel(int slot)
    {
        // Moving a vector of vectors preserves the allocated inner buffers.
        if (slot >= static_cast<int>(channels.size()))
        {
            channels.resize(slot + 1);
        }
        auto& values = channels[slot];
        values.resize(grid_boxes[rank].volume());
        return values.data();
    }
    int capacity = 0;
    std::vector<double> wire;
    int fields = 0;
    int densities = 0;
    double copy_time = 0.0;
    double message_time = 0.0;


    std::vector<GridBox> fft_boxes{};
    std::vector<GridBox> grid_boxes{};
    std::vector<double> receive;

    void redistribute(const double* from, double* to, bool reverse)
    {
        const auto& src = reverse ? grid_boxes : fft_boxes;
        const auto& dst = reverse ? fft_boxes : grid_boxes;
        const int tag = reverse ? density_tag : potential_tag;
        const auto apply = [reverse](const double* input, double* output, int n) {
            if (reverse)
            {
                for (int i = 0; i < n; ++i) { output[i] += input[i]; }
            }
            else { std::copy_n(input, n, output); }
        };
        const auto local = SlabClock::now();
        src[rank].local_rows(dst[rank], [&](int a, int b, int n) { apply(from + a, to + b, n); });
        copy_time += elapsed_since(local);

        // For phase p, i talks to p-i mod N. This involution visits each
        // peer exactly once even for odd N. Keep the reciprocal send order.
        const int size = static_cast<int>(src.size());
        for (int phase = 0; phase < size; ++phase)
        {
            const int other = phase >= rank ? phase - rank : size - (rank - phase);
            if (other == rank) { continue; }
            const auto& sender = reverse ? grid_links[other] : fft_links[other];
            const auto& receiver = reverse ? fft_links[other] : grid_links[other];
            const int out = sender.count();
            const int in = receiver.count();
            if (!out && !in) { continue; }

            const auto pack = SlabClock::now();
            const int first = sender.direct();
            const double* outgoing = wire.data();
            if (first >= 0) { outgoing = from + first; }
            else if (out)
            {
                sender.rows(src[rank], dst[other], [&](int offset, int pos, int n) {
                    std::copy_n(from + offset, n, wire.data() + pos);
                });
            }
            // Density is additive. It must never overwrite the existing FFT
            // result even when the receive range happens to be contiguous.
            const int target = reverse ? -1 : receiver.direct();
            double* incoming = target >= 0 ? to + target : receive.data();
            copy_time += elapsed_since(pack);

            const auto message = SlabClock::now();
            const auto send = [&]() {
                if (out) { Parallel_Common::send_data(outgoing, out, other, tag, comm); }
            };
            if (rank < other) { send(); }
            if (in) { Parallel_Common::recv_data(incoming, in, other, tag, comm, MPI_STATUS_IGNORE); }
            if (rank > other) { send(); }
            message_time += elapsed_since(message);

            if (!in || target >= 0) { continue; }
            const auto unpack = SlabClock::now();
            receiver.rows(dst[rank], src[other], [&](int offset, int pos, int n) {
                apply(incoming + pos, to + offset, n);
            });
            copy_time += elapsed_since(unpack);
        }
    }

    ~Exchange()
    {
        if (!fields && !densities) { return; }
        // Non-root cout is suppressed by the host. Never synchronize on teardown.
        std::printf("CPU_GRID_EXCHANGE step=%d rank=%d fields=%d densities=%d bytes_each=%zu "
                    "copy_s=%.9g message_s=%.9g skipped_bytes=%zu\n",
                    step, rank, fields, densities, sizeof(double) * count, copy_time, message_time,
                    sizeof(double) * omitted);
    }
};

bool DivideInfo::map_boxes(const Parallel::ParaWorld& pool, const std::vector<int>& widths, int step,
                           const std::vector<GridBox>& fft, const GridPartition& grid, GridLoad& load)
{
    const auto& uc = *unitcell_info_;
    auto ex = std::make_shared<Exchange>();
    ex->fft_boxes = fft;
    ex->grid_boxes = grid.boxes;
    const auto& columns = grid.columns;
    const int rank = pool.rank();
    const GridBox mine = ex->grid_boxes[rank];
    const auto& bg = *uc.get_bgrid_info();
    const int scale[] = {bg.get_nmx(), bg.get_nmy(), bg.get_nmz()};
    for (auto* layout : {&ex->fft_boxes, &ex->grid_boxes})
    {
        for (auto& box : *layout)
        {
            for (int d = 0; d < 3; ++d)
            {
                box.lo[d] *= scale[d];
                box.hi[d] *= scale[d];
            }
            if (box.volume() > std::numeric_limits<int>::max()) { return false; }
        }
    }
    ex->rank = rank;

    ex->step = step;

    ex->comm = pool.comm();
    // One field and one additive density increment. Account for the
    // local intersection and the clear even when the wire is empty.
    const auto& local_fft = ex->fft_boxes[rank];
    const auto& local_grid = ex->grid_boxes[rank];
    load.copies = local_grid.volume() + 2.0 * local_fft.overlap(local_grid).volume();
    const int ny = uc.get_nby();
    const int nz = uc.get_nbz();
    const GridBox empty = {};
    for (int r = 0; r < pool.size(); ++r)
    {
        const auto& peer_grid = r == rank ? empty : ex->grid_boxes[r];
        const auto& peer_fft = r == rank ? empty : ex->fft_boxes[r];
        ex->fft_links.emplace_back(ex->fft_boxes[rank], peer_grid, widths, ny, nz, scale);
        ex->grid_links.emplace_back(ex->grid_boxes[rank], peer_fft, widths, ny, nz, scale);
        const int send = ex->fft_links.back().count();
        const int recv = ex->grid_links.back().count();
        ex->capacity = std::max(ex->capacity, std::max(send, recv));
        load.wire += double(send) + recv;
        if (send || recv) { ++load.peers; }
        // The FFT always adds received density, even for a contiguous span.
        load.copies += send;
        if (ex->fft_links.back().direct() < 0) { load.copies += send; }
        if (ex->grid_links.back().direct() < 0) { load.copies += 2.0 * recv; }
        ex->count += send;
        ex->omitted += ex->fft_boxes[rank].overlap(peer_grid).volume() - send;
    }
    startidx_bx_new_ = mine.lo[0];
    startidx_by_new_ = mine.lo[1];
    startidx_bz_new_ = mine.lo[2];
    nbx_new_ = mine.length(0);
    nby_new_ = mine.length(1);
    nbz_new_ = mine.length(2);
    if (columns.empty())
    {
        localcell_info_ = std::make_shared<LocalCellInfo>(startidx_bx_new_, startidx_by_new_, startidx_bz_new_,
                                                          nbx_new_, nby_new_, nbz_new_, unitcell_info_);
    }
    else
    {
        const int first = columns[rank];
        const int past = columns[rank + 1];
        localcell_info_ = std::make_shared<LocalCellInfo>(startidx_bz_new_, nbx_new_, nby_new_, nbz_new_,
                                                          unitcell_info_, first, past);
    }
    exchange_ = std::move(ex);
    is_redivided_ = true;
    return true;
}

void DivideInfo::allocate_exchange()
{
    // Only the winning owner map needs mesh-sized staging buffers.
    auto& e = *exchange_;
    e.wire.resize(e.capacity);
    e.receive.resize(e.capacity);
    e.channel(0);
}

const double* DivideInfo::import_field(const double* fft, int slot) const
{
    auto& e = *exchange_;
    double* target = e.channel(slot);
    e.redistribute(fft, target, false);
    ++e.fields;
    return target;
}

std::vector<const double*> DivideInfo::import_fields(const std::vector<const double*>& fft, int first) const
{
    std::vector<const double*> views;
    views.reserve(fft.size());
    for (const auto* component : fft)
    {
        views.push_back(import_field(component, first++));
    }
    return views;
}

double* DivideInfo::begin_density(int slot) const
{
    auto& e = *exchange_;
    const auto start = SlabClock::now();
    double* target = e.channel(slot);
    std::fill_n(target, e.grid_boxes[e.rank].volume(), 0.0);
    e.copy_time += elapsed_since(start);
    return target;
}

void DivideInfo::export_density(double* fft, int slot) const
{
    auto& e = *exchange_;
    e.redistribute(e.channel(slot), fft, true);
    ++e.densities;
}
#endif
} // namespace ModuleGint
