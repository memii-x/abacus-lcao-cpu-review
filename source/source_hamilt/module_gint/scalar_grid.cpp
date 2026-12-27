#include "scalar_grid.h"
#include "gint_info.h"
#include "phi_operator.h"
#include "source_base/module_external/blas_connector.h"
#include "source_base/timer.h"
#include <algorithm>
#include <cstdio>
#include <limits>
#include <new>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace ModuleGint
{
namespace
{
int teamsize()
{
#ifdef _OPENMP
    return omp_get_max_threads();
#else
    return 1;
#endif
}

int worker_id()
{
#ifdef _OPENMP
    return omp_get_thread_num();
#else
    return 0;
#endif
}


struct TileAtom
{
    int start;
    int width;
};

struct Pair
{
    int left;
    int right;
    int first;
    int rows;
    std::size_t offset;
};
} // namespace

struct ScalarGrid::Tile
{
    int rows = 0;
    int cols = 0;
    std::vector<int> index;
    std::vector<double> orbitals;
    std::vector<TileAtom> atoms;
    std::vector<Pair> density;
    std::vector<Pair> potential;
    bool prepare(const std::shared_ptr<BigGrid>& grid, const Bank& bank, std::size_t elements);
    void contract(const double* dm, double* work, double* rho) const;
    void integrate(const double* v, double dr3, double* work, double* partial) const;
};

ScalarGrid::ScalarGrid() = default;
ScalarGrid::~ScalarGrid() = default;

bool ScalarGrid::Tile::prepare(const std::shared_ptr<BigGrid>& grid, const Bank& bank, std::size_t elements)
{
    const int n = grid->get_atoms_num();
    if (!n) { return true; }
    PhiOperator op;
    op.set_bgrid(grid);
    rows = op.get_rows();
    cols = op.get_cols();
    grid->set_mgrids_local_idx(index);
    orbitals.resize(std::size_t(rows) * cols);
    op.set_phi(orbitals.data());
    int begin = 0;
    for (int i = 0; i < n; ++i)
    {
        const auto* a = grid->get_atom(i);
        atoms.push_back({begin, a->get_nw()});
        begin += a->get_nw();
        for (int j = 0; j < n; ++j)
        {
            const auto* other = grid->get_atom(j);
            const int ia = a->get_iat();
            const int ib = other->get_iat();
            if (i > j && ia > ib) { continue; }
            const auto image = a->get_R() - other->get_R();
            const auto* block = bank.find_matrix(ia, ib, image);
            if (!block)
            {
                if (i == j) { return false; }
                continue;
            }
            const auto offset = std::size_t(block->get_pointer() - bank.get_wrapper());
            if (block->get_row_size() != a->get_nw() || block->get_col_size() != other->get_nw()
                || offset > elements || std::size_t(a->get_nw()) * other->get_nw() > elements - offset)
            {
                return false;
            }
            // D uses the local image order. The self block uses its stored
            // triangle, whereas other images of the same atom count twice.
            if (i == j) { density.push_back({i, j, 0, rows, offset}); }
            const auto range = op.pair_range(i, j);
            if (range.second < range.first) { continue; }
            const Pair pair{i, j, range.first, range.second - range.first + 1, offset};
            if (i < j) { density.push_back(pair); }
            // compose_hr_gint fills only ia > ib. Keep BOTH image
            // directions for equal atoms, including nonzero translations.
            if (ia <= ib) { potential.push_back(pair); }
        }
    }
    return begin == cols;
}

void ScalarGrid::Tile::contract(const double* dm, double* work, double* rho) const
{
    const auto& t = *this;
    if (t.orbitals.empty()) { return; }
    const int ld = t.cols;
    const double* phi = t.orbitals.data();
    std::fill_n(work, t.orbitals.size(), 0.0);
    for (const auto& pair : t.density)
    {
        const auto& left = t.atoms[pair.left];
        const auto& right = t.atoms[pair.right];
        const int shift = pair.first * ld;
        if (pair.left == pair.right)
        {
            BlasConnector::symm_cm('L', 'U', left.width, t.rows, 1.0, dm + pair.offset, left.width,
                                   phi + left.start, ld, 1.0, work + left.start, ld);
        }
        else
        {
            BlasConnector::gemm('N', 'N', pair.rows, right.width, left.width, 2.0,
                                phi + shift + left.start, ld, dm + pair.offset, right.width,
                                1.0, work + shift + right.start, ld);
        }
    }
    for (int i = 0; i < t.rows; ++i)
    {
        rho[t.index[i]] += BlasConnector::dotc(ld, work + i * ld, 1, phi + i * ld, 1);
    }
}

void ScalarGrid::Tile::integrate(const double* v, double dr3, double* work, double* partial) const
{
    const auto& t = *this;
    if (t.orbitals.empty()) { return; }
    const int ld = t.cols;
    const double* phi = t.orbitals.data();
    for (int i = 0; i < t.rows; ++i)
    {
        const double weight = v[t.index[i]] * dr3;
        for (int j = 0; j < ld; ++j) { work[i * ld + j] = phi[i * ld + j] * weight; }
    }
    for (const auto& pair : t.potential)
    {
        const auto& left = t.atoms[pair.left];
        const auto& right = t.atoms[pair.right];
        const int shift = pair.first * ld;
        BlasConnector::gemm('T', 'N', left.width, right.width, pair.rows, 1.0,
                            phi + shift + left.start, ld, work + shift + right.start, ld,
                            1.0, partial + pair.offset, right.width, base_device::AbacusDevice_t::CpuDevice);
    }
}


std::shared_ptr<ScalarGrid> ScalarGrid::build(GintInfo& info, const Bank& bank)
{
    // Worker zero can accumulate into the destination itself. Other
    // workers need private space until the local potential is reduced.
    // Oversize layouts continue using the streaming grid kernels.
    const std::size_t limit = 512u * 1024 * 1024;
    const auto& grids = info.get_biggrids();
    // get_nnr() walks every atom pair. The bank is immutable throughout
    // preparation, so each tile can check offsets against the same extent.
    const std::size_t elements = bank.get_nnr();
    if (grids.empty() || !elements) { return nullptr; }
    const int workers = std::min(teamsize(), static_cast<int>(grids.size()));
    std::size_t stride = 0;
    long double bytes = static_cast<long double>(elements) * sizeof(double) * (workers - 1);
    for (const auto& grid : grids)
    {
        const std::size_t n = grid->get_atoms_num();
        if (!n) { continue; }
        const std::size_t values = std::size_t(grid->get_mgrids_num()) * grid->get_phi_len();
        if (values > std::numeric_limits<int>::max() || n > 46340) { return nullptr; }
        bytes += values * sizeof(double) + 4 * n * n * sizeof(Pair);
        stride = std::max(stride, values);
    }
    bytes += stride * workers * sizeof(double);
    if (!stride || bytes > limit) { return nullptr; }
    try
    {
        std::shared_ptr<ScalarGrid> result(new ScalarGrid);
        result->workers_ = workers;
        result->stride_ = stride;
        result->elements_ = elements;
        result->tiles_.resize(grids.size());
        int failed = 0;
#pragma omp parallel for num_threads(workers) schedule(dynamic) reduction(|:failed)
        for (int i = 0; i < static_cast<int>(grids.size()); ++i)
        {
            try
            {
                if (!result->tiles_[i].prepare(grids[i], bank, elements)) { failed = 1; }
            }
            catch (const std::bad_alloc&) { failed = 1; }
        }
        if (failed) { return nullptr; }
        std::printf("CPU_GRID panels=on blocks=%zu elements=%zu workers=%d estimated_bytes=%.0Lf\n",
                    grids.size(), result->elements_, workers, bytes);
        return result;
    }
    catch (const std::bad_alloc&) { return nullptr; }
}

bool ScalarGrid::density(const std::vector<Bank>& dm, const std::vector<double*>& rho) const
{
    if (dm.empty() || dm.size() != rho.size()) { return false; }
    for (const auto& part : dm)
    {
        if (part.get_nnr() != elements_ || !part.get_wrapper()) { return false; }
    }
    // Validate and reserve the whole call before modifying any output.
    std::unique_ptr<double[]> work(new (std::nothrow) double[stride_ * workers_]);
    if (!work) { return false; }
    ModuleBase::timer::start("ScalarGrid", "density");
#pragma omp parallel for num_threads(workers_) schedule(dynamic)
    for (int i = 0; i < static_cast<int>(tiles_.size()); ++i)
    {
        double* scratch = work.get() + stride_ * worker_id();
        for (std::size_t spin = 0; spin < dm.size(); ++spin)
        {
            tiles_[i].contract(dm[spin].get_wrapper(), scratch, rho[spin]);
        }
    }
    ModuleBase::timer::end("ScalarGrid", "density");
    return true;
}

bool ScalarGrid::potential(const double* const* v, double dr3, Bank* hr, int components) const
{
    for (int spin = 0; spin < components; ++spin)
    {
        if (hr[spin].get_nnr() != elements_ || !hr[spin].get_wrapper() || !v[spin]) { return false; }
    }
    std::unique_ptr<double[]> work(new (std::nothrow) double[stride_ * workers_]);
    std::unique_ptr<double[]> partial;
    if (workers_ > 1)
    {
        partial.reset(new (std::nothrow) double[elements_ * (workers_ - 1)]);
        if (!partial) { return false; }
    }
    if (!work) { return false; }
    ModuleBase::timer::start("ScalarGrid", "potential");
#pragma omp parallel num_threads(workers_)
    {
        int active = 1;
#ifdef _OPENMP
        active = omp_get_num_threads();
#endif
        const int worker = worker_id();
        double* scratch = work.get() + stride_ * worker;
        // No other worker touches the destination until the tile barrier.
        // Both callers provide fresh, zeroed local matrices per component.
        for (int spin = 0; spin < components; ++spin)
        {
            double* target = hr[spin].get_wrapper();
            double* out = worker ? partial.get() + elements_ * (worker - 1) : target;
            if (worker) { std::fill_n(out, elements_, 0.0); }
#pragma omp for schedule(dynamic)
            for (int i = 0; i < static_cast<int>(tiles_.size()); ++i)
            {
                tiles_[i].integrate(v[spin], dr3, scratch, out);
            }
            if (active == 1) { continue; }
            const int pairs = hr[spin].size_atom_pairs();
#pragma omp for schedule(static)
            for (int p = 0; p < pairs; ++p)
            {
                const auto& pair = hr[spin].get_atom_pair(p);
                // integrate() visits only upper atom blocks. For i == j
                // retain every signed image, including both R and -R.
                if (pair.get_atom_i() > pair.get_atom_j() || !pair.get_R_size()) { continue; }
                double* values = pair.get_pointer(0);
                const std::size_t offset = values - target;
                const std::size_t length = pair.get_R_size() * pair.get_size();
                for (int j = 1; j < active; ++j)
                {
                    const double* add = partial.get() + (j - 1) * elements_ + offset;
                    for (std::size_t i = 0; i < length; ++i) { values[i] += add[i]; }
                }
            }
        }
    }
    ModuleBase::timer::end("ScalarGrid", "potential");
    return true;
}
} // namespace ModuleGint
