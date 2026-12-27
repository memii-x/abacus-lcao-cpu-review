#ifdef __MPI
#include "gint_info.h"
#include "grid_boxes.h"
#include "grid_cost.h"
#include "source_base/memory_recorder.h"
#include "source_base/module_parallel/para_mpi_func.h"
#include "source_base/module_parallel/para_world.h"
#include "source_base/parallel_common.h"
#include "source_base/parallel_reduce.h"

#include <algorithm>
#include <cstdio>
#include <exception>
#include <limits>
#include <memory>
#include <utility>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace ModuleGint
{
namespace
{
struct GridStats
{
    int hits = 0;
    long long images = 0;
    double work = 0;
};

using Blocks = std::vector<std::shared_ptr<BigGrid>>;

GridStats support_widths(const Blocks& blocks, const LocalCellInfo& cell, std::vector<int>& widths)
{
    GridStats stats;
    for (const auto& grid : blocks)
    {
        if (grid->get_atoms().empty()) { continue; }
        ++stats.hits;
        stats.images += grid->get_atoms_num();
        const int width = grid->get_phi_len();
        widths[cell.get_bgrid_global_idx_1D(grid->get_idx())] = std::max(1, width);
        stats.work += double(width) * width;
    }
    return stats;
}

// Mirror the two ends of PhiOperator's row search. Only image intervals
// are needed. No per-pair range, orbital value, or density is retained.
void count_products(const Blocks& blocks, const BigGridInfo& mesh, GridLoad& load)
{
    const int rows = mesh.get_mgrids_num();
    GridSpans spans(rows);
    for (const auto& block : blocks)
    {
        if (block->get_atoms().empty()) { continue; }
        for (const auto* atom : block->get_atoms())
        {
            const auto center = block->get_bgrid_atom_rcoord(atom);
            const auto outside = [&](int i) {
                return (mesh.get_mgrid_coord(i) - center).norm() > atom->get_rcut();
            };
            int first = 0;
            int past = rows;
            while (first < rows && outside(first)) { ++first; }
            while (past > first && outside(past - 1)) { --past; }
            spans.add(atom->get_nw(), first, past);
        }
        spans.finish(load);
    }
}

// Use exactly the ordered blocks consumed by the two transfer routines,
// including both signs of periodic images and partially replicated atoms.
void count_matrix(const std::vector<int>& ijr, const UnitCell& cell, GridLoad& load)
{
    // HTransSerial::cal_ap_indexes groups the j/R records under each
    // nonempty row. Its message is not the flat GintInfo list.
    std::vector<bool> rows(cell.nat, false);
    load.indices = 1;
    std::size_t p = 1;
    for (int pair = 0; pair < ijr.at(0); ++pair)
    {
        const int i = ijr.at(p++);
        const int j = ijr.at(p++);
        const int images = ijr.at(p++);
        if (!rows.at(i))
        {
            load.indices += 2;
            rows[i] = true;
        }
        load.indices += 2 + 3.0 * images;
        const int left = cell.atoms[cell.iat2it[i]].nw;
        const int right = cell.atoms[cell.iat2it[j]].nw;
        load.elements += double(left) * right * images;
        p += 3 * std::size_t(images);
    }
}

struct GridTrial
{
    std::shared_ptr<DivideInfo> owner;
    Blocks blocks;
    std::vector<bool> atoms;
    std::vector<int> ijr;
    long long skipped = -1;
};

// Send the actual owner maps. A vote to switch by itself would not catch
// two ranks having constructed different, individually valid partitions.
struct Proposals
{
    std::vector<GridBox> fft;
    GridPartition rectangle;
    GridPartition columns;
    static constexpr int stride = 9;
    std::vector<double> counters;
    std::vector<int> counts;
    std::vector<int> starts;

    bool prepare(const Parallel::ParaWorld& pool, const UnitCellInfo& cell,
                 const std::vector<int>& widths)
    {
        const int ranks = pool.size();
        int ready = 1;
        int available[2] = {};
        try
        {
            if (pool.rank() == 0)
            {
                counters.resize(stride * std::size_t(ranks));
                counts.resize(ranks);
                starts.resize(ranks);
                for (int r = 0; r < ranks; ++r)
                {
                    counts[r] = stride;
                    starts[r] = r * stride;
                }
                const GridCuts cuts(cell.get_nbx(), cell.get_nby(), cell.get_nbz(), widths);
                cuts.propose(ranks, fft, rectangle, columns);
                available[0] = !rectangle.boxes.empty();
                available[1] = !columns.boxes.empty();
            }
            else
            {
                fft.resize(ranks);
                rectangle.boxes.resize(ranks);
                columns.boxes.resize(ranks);
                columns.columns.resize(ranks + 1);
            }
        }
        catch (const std::exception&) { ready = 0; }
        Parallel_Reduce::reduce_min(ready);
        if (!ready) { return false; }
        Parallel_Common::bcast_int(available, 2);
        if (!available[0]) { rectangle = GridPartition(); }
        if (!available[1]) { columns = GridPartition(); }
        if (!available[0] && !available[1]) { return true; }
        for (auto* boxes : {&fft, &rectangle.boxes, &columns.boxes})
        {
            if (!boxes->empty())
            {
                Parallel_Common::bcast_char(reinterpret_cast<char*>(boxes->data()), ranks * sizeof(GridBox));
            }
        }
        if (available[1]) { Parallel_Common::bcast_int(columns.columns.data(), ranks + 1); }
        return true;
    }

    GridCost evaluate(const Parallel::ParaWorld& pool, const GridLoad& local, int active, bool spinor)
    {
        int workers = 1;
#ifdef _OPENMP
        workers = std::max(1, std::min(active, omp_get_max_threads()));
#endif
        // Gather once in rank order. Only the root scores candidates
        // and publishes the decision, even on heterogeneous nodes.
        const double values[] = {local.products, local.calls, local.elements, local.indices,
                                 local.copies, local.wire, local.peers, local.orbitals, double(workers)};
        static_assert(sizeof(values) / sizeof(double) == stride, "grid load field count");
        Parallel::gatherv_root(values, stride, counters.data(), counts.data(), starts.data(), pool);
        GridCost cost;
        if (pool.rank() != 0) { return cost; }
        for (int r = 0; r < pool.size(); ++r)
        {
            const double* p = counters.data() + r * stride;
            GridLoad load;
            load.products = p[0];
            load.calls = p[1];
            load.elements = p[2];
            load.indices = p[3];
            load.copies = p[4];
            load.wire = p[5];
            load.peers = p[6];
            load.orbitals = p[7];
            cost.add(load, pool.size(), static_cast<int>(p[8]), spinor);
        }
        return cost;
    }
};

void report_cost(int step, const char* name, const GridCost& cost, double difference)
{
    std::printf("CPU_GRID_COST step=%d layout=%s arithmetic=%.9g dispatch=%.9g matrix=%.9g "
                "exchange=%.9g streaming=%.9g peak_elements=%.0f elements=%.0f wire=%.0f delta=%.9g\n",
                step, name, cost.arithmetic, cost.dispatch, cost.matrix, cost.exchange, cost.streaming,
                cost.peak_elements, cost.total_elements, cost.sent_received, difference);
}

} // namespace

void GintInfo::balance(const Parallel::ParaWorld& pool, Grid_Driver& gd, int step)
{
    const int ranks = pool.size();
    const int rank = pool.rank();
    const auto& uc = *unitcell_info_;
    const int nz = uc.get_nbz();
    if (ranks < 2 || nz < ranks)
    {
        std::printf("CPU_GRID balance=off reason=rank_or_slab_count rank=%d\n", rank);
        return;
    }
    const int bz = biggrid_info_->get_nmz();
    const int count = uc.get_bgrids_num();
    const int expected = rank * (nz / ranks) + std::min(rank, nz % ranks);
    const int length = nz / ranks + (rank < nz % ranks);
    const auto original = localcell_info_;
    int eligible = original->get_startidx_bx() == 0 && original->get_startidx_by() == 0
        && original->get_nbx() == uc.get_nbx() && original->get_nby() == uc.get_nby()
        && original->get_startidx_bz() == expected && original->get_nbz() == length
        && nz * bz == uc.get_nmz() && count > 0 && count < std::numeric_limits<int>::max();
    std::vector<int> before;
    try
    {
        if (eligible) { before.resize(count); }
    }
    catch (const std::exception&) { eligible = 0; }
    Parallel_Reduce::reduce_min(eligible);
    if (!eligible)
    {
        std::printf("CPU_GRID balance=off reason=layout rank=%d\n", rank);
        return;
    }

    const GridStats old = support_widths(biggrids_, *original, before);
    Parallel_Reduce::reduce_all(before.data(), count);
    Proposals plans;
    GridLoad baseline;
    int ready = plans.prepare(pool, uc, before);
    const bool alternatives = !plans.rectangle.boxes.empty() || !plans.columns.boxes.empty();
    if (ready && alternatives)
    {
        try
        {
            count_products(biggrids_, *biggrid_info_, baseline);
            count_matrix(ijr_info_, *ucell_, baseline);
        }
        catch (const std::exception&) { ready = 0; }
        Parallel_Reduce::reduce_min(ready);
    }

    GridTrial best;
    const GridPartition* selected = nullptr;
    const char* choice = "native";
    double difference = 0;
    if (ready && alternatives)
    {
        const GridCost native = plans.evaluate(pool, baseline, old.hits, nspin_ == 4);
        if (rank == 0) { report_cost(step, choice, native, difference); }
        for (const auto* proposal : {&plans.rectangle, &plans.columns})
        {
            if (proposal->boxes.empty()) { continue; }
            const char* name = proposal->columns.empty() ? "rectangle" : "columns";
            GridTrial trial;
            GridLoad load;
            int active = 0;
            int valid = 1;
            try
            {
                trial.owner = std::make_shared<DivideInfo>(*divide_info_);
                valid = trial.owner->map_boxes(pool, before, step, plans.fft, *proposal, load);
            }
            catch (const std::exception&) { valid = 0; }
            if (valid)
            {
                // The atom map is shared by all trials for this geometry.
                // Its nodes have stable addresses. Only the block lists and
                // the matrix sparsity pattern are private to the trial.
                trial.blocks.swap(biggrids_);
                trial.atoms.swap(is_atom_in_proc_);
                localcell_info_ = trial.owner->get_localcell_info();
                BigGrid::init_localcell_info(localcell_info_);
                try
                {
                    const int blocks = localcell_info_->get_bgrids_num();
                    biggrids_.reserve(blocks);
                    for (int i = 0; i < blocks; ++i) { biggrids_.push_back(std::make_shared<BigGrid>(i)); }
                    is_atom_in_proc_.assign(ucell_->nat, false);
                    init_atoms_(ucell_->ntype, ucell_->atoms, nullptr);
                    trial.ijr = build_ijr_info_(*ucell_, gd, trial.skipped);
                    count_products(biggrids_, *biggrid_info_, load);
                    count_matrix(trial.ijr, *ucell_, load);
                    for (const auto& block : biggrids_) { active += !block->get_atoms().empty(); }
                }
                catch (const std::exception&) { valid = 0; }
                localcell_info_ = original;
                BigGrid::init_localcell_info(original);
                trial.blocks.swap(biggrids_);
                trial.atoms.swap(is_atom_in_proc_);
            }
            Parallel_Reduce::reduce_min(valid);
            if (!valid)
            {
                if (rank == 0) { std::printf("CPU_GRID skip=%s reason=preparation\n", name); }
                continue;
            }
            const GridCost candidate = plans.evaluate(pool, load, active, nspin_ == 4);
            const double delta = candidate.difference(native);
            bool take = delta < difference;
            if (rank == 0) { report_cost(step, name, candidate, delta); }
            Parallel_Common::bcast_bool(take);
            if (take)
            {
                selected = proposal;
                choice = name;
                best = std::move(trial);
                difference = delta;
            }
        }
    }

    GridStats current = old;
    if (selected)
    {
        std::vector<int> after;
        try
        {
            best.owner->allocate_exchange();
            after.resize(count);
            current = support_widths(best.blocks, *best.owner->get_localcell_info(), after);
        }
        catch (const std::exception&) { ready = 0; }
        Parallel_Reduce::reduce_min(ready);
        if (ready)
        {
            Parallel_Reduce::reduce_all(after.data(), count);
            ready = before == after;
        }
    }
    if (selected && ready)
    {
        // Commit once, after all ranks have the same map and buffers.
        divide_info_ = best.owner;
        localcell_info_ = best.owner->get_localcell_info();
        BigGrid::init_localcell_info(localcell_info_);
        biggrids_.swap(best.blocks);
        is_atom_in_proc_.swap(best.atoms);
        ModuleBase::Memory::record("GintInfo::trace_lo_", -static_cast<long long>(sizeof(int)*trace_lo_.size()), true);
        init_trace_lo_(*ucell_, nspin_);
        const long long old_bytes = sizeof(int) * ijr_info_.size();
        ijr_info_.swap(best.ijr);
        const long long bytes = sizeof(int) * ijr_info_.size();
        ModuleBase::Memory::record("GintInfo::ijr_info_", bytes - old_bytes, true);
        if (best.skipped >= 0)
        {
            std::printf("CPU_GRID_SUPPORT skipped_elements=%lld blocks=%d\n", best.skipped, get_bgrids_num());
        }
        if (!selected->columns.empty())
        {
            std::printf("CPU_GRID_COLUMNS rank=%d first=%d past=%d\n",
                        rank, selected->columns[rank], selected->columns[rank + 1]);
        }
    }
    else
    {
        choice = "native";
        current = old;
        std::printf("CPU_GRID balance=off rank=%d reason=%s\n", rank, ready ? "insufficient_gain" : "support");
    }
    const int begin = localcell_info_->get_startidx_bz() * bz;
    const int end = begin + localcell_info_->get_nbz() * bz;
    std::printf("CPU_GRID_BOX step=%d rank=%d active=%d fft_begin=%d fft_end=%d grid_begin=%d grid_end=%d "
                "old_hits=%d new_hits=%d failed=%d old_images=%lld new_images=%lld "
                "old_work=%.0f new_work=%.0f x_first=%d x_count=%d y_first=%d y_count=%d layout=%s\n",
                step, rank, int(selected && ready), expected * bz, (expected + length) * bz, begin, end,
                old.hits, current.hits, !ready, old.images, current.images, old.work, current.work,
                localcell_info_->get_startidx_bx(), localcell_info_->get_nbx(),
                localcell_info_->get_startidx_by(), localcell_info_->get_nby(), choice);
}
} // namespace ModuleGint
#endif
