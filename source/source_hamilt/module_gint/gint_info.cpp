#include "grid_policy.h"
#include "grid_support.h"
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <map>
#include "source_base/timer.h"
#include "source_base/cpu_scf.h"
#include <cstdio>
#include "source_cell/cal_nelec_nband.h"
#include "gint_info.h"
#include "gint_type.h"
#include "scalar_grid.h"
#ifdef __MPI
#include <stdexcept>
#include "source_base/module_parallel/para_world.h"
#include "source_base/parallel_reduce.h"
#include <algorithm>
#include <cstdio>
#include <limits>
#endif
#include "source_base/memory_recorder.h"

namespace ModuleGint
{

GintInfo::GintInfo(
    int nbx, int nby, int nbz,
    int nmx, int nmy, int nmz,
    int startidx_bx, int startidx_by, int startidx_bz,
    int nbx_local, int nby_local, int nbz_local,
    const Numerical_Orbital* Phi,
    const UnitCell& ucell, Grid_Driver& gd,
    const int nspin, const bool gamma_only, const bool domag, const bool use_gpu, const int nstream)
    : ucell_(&ucell), nspin_(nspin), gamma_only_(gamma_only), domag_(domag), use_gpu_(use_gpu)
{
    // initialize the unitcell information
    unitcell_info_ = std::make_shared<UnitCellInfo>(ucell_->a1 * ucell_->lat0, ucell_->a2 * ucell_->lat0, ucell_->a3 * ucell_->lat0,
                                                    nbx, nby, nbz, nmx, nmy, nmz);

    biggrid_info_ = unitcell_info_->get_bgrid_info();
    meshgrid_info_ = biggrid_info_->get_mgrid_info();

    // initialize the divide information
    divide_info_ = std::make_shared<DivideInfo>(startidx_bx, startidx_by, startidx_bz,
                                                nbx_local, nby_local, nbz_local, unitcell_info_, false);

    // initialize the localcell information
    localcell_info_ = divide_info_->get_localcell_info();

    // initialize the biggrids
    BigGrid::init_localcell_info(localcell_info_);
    BigGrid::init_unitcell_info(unitcell_info_);
    BigGrid::init_bgrid_info(biggrid_info_);

    for (int i = 0; i < localcell_info_->get_bgrids_num(); i++)
    {
        biggrids_.push_back(std::make_shared<BigGrid>(i));
    }

    // initialize the atoms and the numerical orbital
    init_atoms_(ucell_->ntype, ucell_->atoms, Phi);

    // initialize trace_lo_ and lgd_
    init_trace_lo_(ucell, nspin_);

    // initialize the ijr_info
    // this step needs to be done after init_atoms_, because it requires the information of is_atom_on_bgrid
    init_ijr_info_(ucell, gd);

    #ifdef __CUDA
    if(use_gpu_)
    {
        streams_num_ = nstream;  // the default value of num_stream is 4
        const int batch_size = nbz_local;
        init_bgrid_batches_(batch_size);
        gpu_vars_ = std::make_shared<GintGpuVars>(biggrid_info_, ucell, Phi);
    }
    #endif
}

#ifdef __MPI
const DivideInfo* GintInfo::paired_grid() const
{
    return divide_info_ && divide_info_->get_is_redivided() ? divide_info_.get() : nullptr;
}

void GintInfo::balance(const Parallel::ParaWorld& pool, Grid_Driver& gd, int step)
{
    const int ranks = pool.size();
    if (ranks < 2 || unitcell_info_->get_nbz() < ranks)
    {
        std::printf("CPU_GRID balance=off reason=rank_or_slab_count rank=%d\n", pool.rank());
        return;
    }
    const auto original = localcell_info_;
    const int rank = pool.rank();
    const int nz = unitcell_info_->get_nbz();
    const int bz = biggrid_info_->get_nmz();
    const int count = unitcell_info_->get_bgrids_num();
    const int expected = rank * (nz / ranks) + std::min(rank, nz % ranks);
    const int length = nz / ranks + (rank < nz % ranks);
    int eligible = original->get_startidx_bx() == 0 && original->get_startidx_by() == 0
        && original->get_nbx() == unitcell_info_->get_nbx() && original->get_nby() == unitcell_info_->get_nby()
        && original->get_startidx_bz() == expected && original->get_nbz() == length
        && nz * bz == unitcell_info_->get_nmz() && count > 0 && count < std::numeric_limits<int>::max();
    Parallel_Reduce::reduce_min(eligible);
    if (!eligible)
    {
        std::printf("CPU_GRID balance=off reason=layout rank=%d\n", rank);
        return;
    }

    // The original FFT boxes are disjoint. A positive entry is an actual
    // BigGrid hit, including periodic images, even on a zero-width atom.
    const auto measure = [&](std::vector<int>& widths, long long& images, double& cost) {
        int hits = 0;
        for (int i = 0; i < get_bgrids_num(); ++i)
        {
            const auto& grid = biggrids_[i];
            if (grid->get_atoms().empty()) { continue; }
            ++hits;
            const int global = localcell_info_->get_bgrid_global_idx_1D(i);
            images += grid->get_atoms_num();
            const int width = grid->get_phi_len();
            widths[global] = std::max(1, width);
            cost += double(width) * width;
        }
        return hits;
    };
    std::vector<int> before(count, 0);
    long long old_images = 0;
    double old_work = 0.0;
    const int old_hits = measure(before, old_images, old_work);
    Parallel_Reduce::reduce_all(before.data(), count);

    auto next = std::make_shared<DivideInfo>(*divide_info_);
    std::vector<std::shared_ptr<BigGrid>> previous;
    std::vector<bool> old_atoms = is_atom_in_proc_;
    bool changed = false;
    int failed = 0;
    try
    {
        changed = next->balance_boxes(pool, before, step);
        if (changed)
        {
            // Use a single active BigGrid layout. Existing image maps live in
            // this geometry and their map nodes retain stable addresses.
            previous.swap(biggrids_);
            localcell_info_ = next->get_localcell_info();
            BigGrid::init_localcell_info(localcell_info_);
            const int blocks = localcell_info_->get_bgrids_num();
            biggrids_.reserve(blocks);
            for (int i = 0; i < blocks; ++i) { biggrids_.push_back(std::make_shared<BigGrid>(i)); }
            is_atom_in_proc_.assign(ucell_->nat, false);
            init_atoms_(ucell_->ntype, ucell_->atoms, nullptr);
        }
    }
    catch (const std::exception&) { failed = 1; }

    // No rank may publish new owners before the whole mesh agrees.
    // An unchanged partition needs neither a new support scan nor
    // a second mesh-sized reduction.
    int status[2] = {failed, int(changed)};
    Parallel_Reduce::reduce_all(status, 2);
    const bool all_changed = status[1] == ranks;
    bool mismatch = status[0] || (status[1] && !all_changed);
    int new_hits = old_hits;
    long long new_images = old_images;
    double new_work = old_work;
    if (!mismatch && all_changed)
    {
        std::vector<int> after(count, 0);
        new_images = 0;
        new_work = 0.0;
        new_hits = measure(after, new_images, new_work);
        Parallel_Reduce::reduce_all(after.data(), count);
        mismatch = before != after;
    }
    if (mismatch || !all_changed)
    {
        if (changed)
        {
            localcell_info_ = original;
            BigGrid::init_localcell_info(original);
            previous.swap(biggrids_);
            is_atom_in_proc_.swap(old_atoms);
        }
        new_hits = old_hits;
        new_images = old_images;
        new_work = old_work;
        changed = false;
        std::printf("CPU_GRID balance=off rank=%d reason=%s\n", rank, mismatch ? "support" : "insufficient_gain");
    }
    if (changed)
    {
        divide_info_ = next;
        const long long trace_bytes = sizeof(int) * trace_lo_.size();
        const long long map_bytes = sizeof(int) * ijr_info_.size();
        ModuleBase::Memory::record("GintInfo::trace_lo_", -trace_bytes, true);
        ModuleBase::Memory::record("GintInfo::ijr_info_", -map_bytes, true);
        init_trace_lo_(*ucell_, nspin_);
        init_ijr_info_(*ucell_, gd);
    }
    const int begin = localcell_info_->get_startidx_bz() * bz;
    const int end = begin + localcell_info_->get_nbz() * bz;

    std::printf("CPU_GRID_BOX step=%d rank=%d active=%d fft_begin=%d fft_end=%d grid_begin=%d grid_end=%d "
                "old_hits=%d new_hits=%d failed=%d old_images=%lld new_images=%lld "
                "old_work=%.0f new_work=%.0f x_first=%d x_count=%d y_first=%d y_count=%d\n",
                step, rank, int(changed), expected * bz, (expected + length) * bz, begin, end,
                old_hits, new_hits, int(mismatch), old_images, new_images, old_work, new_work,
                localcell_info_->get_startidx_bx(), localcell_info_->get_nbx(),
                localcell_info_->get_startidx_by(), localcell_info_->get_nby());
}
#endif

void GintInfo::prepare_grid(Grid_Driver& gd, int step, int first, int planes, int points, bool fft_owner)
{
    const bool all = ModuleBase::cpu_scf_mode("on");
    const bool local = all || ModuleBase::cpu_scf_mode("local");
    const bool boxes = all || ModuleBase::cpu_scf_mode("boxes");
    const auto policy = grid_policy(local, boxes, !use_gpu_, !gamma_only_, fft_owner);
    plan_pending_ = policy.panels;
#ifdef __MPI
    // Even an unrequested rank votes. No exchange is entered unless the
    // world owns exactly one charge mesh, with all slabs accounted for.
    int matched = policy.boxes
        && divide_info_->matches_fft(unitcell_info_->get_nmx(), unitcell_info_->get_nmy(),
                                     unitcell_info_->get_nmz(), first, planes, points);
    Parallel_Reduce::reduce_min(matched);
    if (matched)
    {
        const auto world = Parallel::ParaWorld::make_mpi("grid", MPI_COMM_WORLD);
        balance(world, gd, step);
    }
    else if (boxes || local)
    {
        std::printf("CPU_GRID balance=off reason=%s local_candidate=%d\n",
                    boxes ? "geometry_or_rank_vote" : "not_requested", int(plan_pending_));
    }
#else
    if (boxes) { std::printf("CPU_GRID balance=off reason=serial\n"); }
#endif
}

const ScalarGrid* GintInfo::scalar_grid(const HContainer<double>& bank)
{
    // A mixed-precision controller may switch between calls. Reuse the
    // immutable geometry only when this particular contraction is fp64.
    if (exec_precision_ != GintPrecision::fp64 || (!scalar_ && !plan_pending_)) { return nullptr; }
    if (bank.is_gamma_only() || !bank.get_wrapper() || bank.get_ijr_info() != ijr_info_)
    {
        std::printf("CPU_GRID panels=off reason=matrix_layout\n");
        return nullptr;
    }
    if (plan_pending_)
    {
        plan_pending_ = false;
        scalar_ = ScalarGrid::build(*this, bank);
        if (!scalar_) { std::printf("CPU_GRID panels=off reason=workspace_or_support\n"); }
    }
    return scalar_.get();
}

GintInfo::~GintInfo()
{
    ModuleBase::Memory::record("GintInfo::trace_lo_", -(long long)(sizeof(int) * trace_lo_.size()), true);
    ModuleBase::Memory::record("GintInfo::ijr_info_", -(long long)(sizeof(int) * ijr_info_.size()), true);
}

void GintInfo::init_atoms_(int ntype, const Atom* atoms, const Numerical_Orbital* Phi)
{
    ModuleBase::timer::start("GintInfo", "init_atoms");
    int first = 0;
    is_atom_in_proc_.resize(ucell_->nat, false);
    atoms_.resize(ucell_->nat);
    orbs_.resize(ntype);

    using Hits = std::vector<std::pair<int, const GintAtom*>>;
#ifdef _OPENMP
    const bool threaded = !use_gpu_ && ModuleBase::cpu_grid_requested();
#endif
    for(int i = 0; i < ntype; i++)
    {
        const auto& atom = atoms[i];
        // A second pass over this same geometry already owns the orbitals.
        if (Phi) { orbs_[i] = Phi[i]; }
        const auto *orb = &orbs_[i];

        // rcut extends to the maximum big grids in x, y, z directions
        Vec3i ext_bgrid = biggrid_info_->max_ext_bgrid_num(atom.Rcut);

        const auto locate = [&](int j, Hits* hits)
        {
            const int iat = first + j;
            Vec3d fraction;
            fraction.x = atom.taud[j].x * unitcell_info_->get_nbx();
            fraction.y = atom.taud[j].y * unitcell_info_->get_nby();
            fraction.z = atom.taud[j].z * unitcell_info_->get_nbz();
            const Vec3i atom_bgrid_idx(static_cast<int>(fraction.x),
                                       static_cast<int>(fraction.y),
                                       static_cast<int>(fraction.z));
            const Vec3d delta(fraction.x - atom_bgrid_idx.x,
                              fraction.y - atom_bgrid_idx.y,
                              fraction.z - atom_bgrid_idx.z);
            const Vec3d tau_in_biggrid = biggrid_info_->get_cartesian_coord(delta);

            const Vec3i ucell_idx_atom = unitcell_info_->get_unitcell_idx(atom_bgrid_idx);
            auto& r_to_atom = atoms_[iat];

            for(int bgrid_x = atom_bgrid_idx.x - ext_bgrid.x; bgrid_x <= atom_bgrid_idx.x + ext_bgrid.x; bgrid_x++)
            {
                for(int bgrid_y = atom_bgrid_idx.y - ext_bgrid.y; bgrid_y <= atom_bgrid_idx.y + ext_bgrid.y; bgrid_y++)
                {
                    for(int bgrid_z = atom_bgrid_idx.z - ext_bgrid.z; bgrid_z <= atom_bgrid_idx.z + ext_bgrid.z; bgrid_z++)
                    {
                        // get the extended biggrid idx of the affected biggrid
                        const Vec3i ext_bgrid_idx(bgrid_x, bgrid_y, bgrid_z);
                        const Vec3i norm_bgrid_idx = unitcell_info_->map_ext_idx_to_ucell(ext_bgrid_idx);
                        if(localcell_info_->is_bgrid_in_lcell(norm_bgrid_idx) == false)
                        {
                            continue;
                        }
                        const int bgrid_local_idx = localcell_info_->get_bgrid_local_idx_1D(norm_bgrid_idx);
                        // get the unitcell idx of the big grid
                        const Vec3i ucell_idx_bgrid = unitcell_info_->get_unitcell_idx(ext_bgrid_idx);

                        // The index of the unitcell containing the biggrid relative to the unitcell containing the atom.
                        const Vec3i ucell_idx_rel = ucell_idx_bgrid - ucell_idx_atom;
                        auto it = r_to_atom.find(ucell_idx_rel);
                        // if the gint_atom is not in the map,
                        // it means this is the first time we find this atom may affect some biggrids,
                        // add it to the r_to_atom map
                        if(it == r_to_atom.end())
                        {
                            Vec3i ext_atom_bgrid_idx(atom_bgrid_idx.x - ucell_idx_bgrid.x * unitcell_info_->get_nbx(),
                                                     atom_bgrid_idx.y - ucell_idx_bgrid.y * unitcell_info_->get_nby(),
                                                     atom_bgrid_idx.z - ucell_idx_bgrid.z * unitcell_info_->get_nbz());
                            it = r_to_atom.insert(std::make_pair(ucell_idx_rel,
                                GintAtom(&atom, i, j, iat, ext_atom_bgrid_idx, ucell_idx_rel, tau_in_biggrid, orb, ucell_))).first;
                        }
                        const auto* image = &it->second;
                        if (biggrids_[bgrid_local_idx]->is_atom_on_bgrid(image))
                        {
                            if (hits)
                            {
                                hits->emplace_back(bgrid_local_idx, image);
                            }
                            else
                            {
                                biggrids_[bgrid_local_idx]->add_atom(image);
                                is_atom_in_proc_[iat] = true;
                            }
                        }
                    }
                }
            }
        };
#ifdef _OPENMP
        if (threaded && atom.na > 1)
        {
            // One map and hit list per atom. Map nodes keep their addresses.
            std::printf("CPU_GRID_ATOMS type=%d atoms=%d\n", i, atom.na);
            std::vector<Hits> pending(atom.na);
            std::exception_ptr error;
#pragma omp parallel for schedule(dynamic, 1)
            for (int j = 0; j < atom.na; ++j)
            {
                try
                {
                    locate(j, &pending[j]);
                }
                catch (...)
                {
#pragma omp critical(gint_locate_atom_error)
                    {
                        if (!error) { error = std::current_exception(); }
                    }
                }
            }
            if (error) { std::rethrow_exception(error); }
            // Replay type, atom, then x/y/z order. Also keep vector<bool>
            // writes serial because unrelated bits may share a storage word.
            for (int j = 0; j < atom.na; ++j)
            {
                for (const auto& hit : pending[j])
                {
                    biggrids_[hit.first]->add_atom(hit.second);
                }
                is_atom_in_proc_[first + j] = !pending[j].empty();
            }
        }
        else
#endif
        {
            for (int j = 0; j < atom.na; ++j)
            {
                locate(j, nullptr);
            }
        }
        first += atom.na;
    }
    ModuleBase::timer::end("GintInfo", "init_atoms");
}

void GintInfo::init_trace_lo_(const UnitCell& ucell, const int nspin)
{
    // same helper that cal_atoms_info() uses to fill PARAM.globalv.nlocal, so this
    // no longer duplicates that formula
    const int nlocal = unitcell::cal_nlocal(ucell.atoms, ucell.ntype, nspin);
    this->trace_lo_ = std::vector<int>(nlocal, -1);
    this->lgd_ = 0;
    int iat = 0;
    int iw_all = 0;
    int iw_local = 0;
    for (int it = 0; it < ucell.ntype; it++)
    {
        for (int ia = 0; ia < ucell.atoms[it].na; ia++)
        {
            if (is_atom_in_proc_[iat]) 
            {
                int nw0 = ucell.atoms[it].nw;
                if (nspin== 4)
                { // added by zhengdy-soc, need to be double in soc
                    nw0 *= 2;
                    this->lgd_ += nw0;
                } else {
                    this->lgd_ += nw0;
                }

                for (int iw = 0; iw < nw0; iw++)
                {
                    this->trace_lo_[iw_all] = iw_local;
                    ++iw_local;
                    ++iw_all;
                }
            } else {
                // global index of atomic orbitals
                iw_all += ucell.atoms[it].nw;
                if (nspin == 4)
                {
                    iw_all += ucell.atoms[it].nw;
                }
            }
            ++iat;
        }
    }
    ModuleBase::Memory::record("GintInfo::trace_lo_", (long long)(sizeof(int) * trace_lo_.size()), true);
}

void GintInfo::init_ijr_info_(const UnitCell& ucell, Grid_Driver& gd)
{
    // Partitioned CPU grids can own many atoms without ever using all
    // their pair images together. Only narrow the grid-local matrix, never
    // the Hamiltonian or density matrix owned by the electronic solver.
    std::unique_ptr<GridSupport> support;
    const bool partitioned = get_bgrids_num() < unitcell_info_->get_bgrids_num();
    if (partitioned && !gamma_only_ && !use_gpu_ && ModuleBase::cpu_grid_requested())
    {
        try
        {
            support.reset(new GridSupport(ucell.nat));
            for (int block = 0; block < get_bgrids_num(); ++block)
            {
                for (const auto* atom : biggrids_[block]->get_atoms())
                {
                    support->add(atom->get_iat(), atom->get_R(), block);
                }
            }
        }
        catch (const std::bad_alloc&)
        {
            support.reset();
        }
    }
    long long skipped = 0;
    HContainer<double> hr_gint_local(ucell.nat);
    // prepare the row_index and col_index for construct AtomPairs, they are
    // same, name as orb_index
    std::vector<int> orb_index(ucell.nat + 1);
    orb_index[0] = 0;
    for (int i = 1; i < orb_index.size(); i++) {
        int type = ucell.iat2it[i - 1];
        orb_index[i] = orb_index[i - 1] + ucell.atoms[type].nw;
    }

    for (int T1 = 0; T1 < ucell.ntype; ++T1) {
            const Atom* atom1 = &(ucell.atoms[T1]);
            for (int I1 = 0; I1 < atom1->na; ++I1) {
                auto& tau1 = atom1->tau[I1];
                const int iat1 = ucell.itia2iat(T1, I1);
                // whether this atom is in this processor.
                if (this->is_atom_in_proc_[iat1]) {
                    gd.Find_atom(ucell, tau1, T1, I1);
                    for (int ad = 0; ad < gd.getAdjacentNum() + 1; ++ad) {
                        const int T2 = gd.getType(ad);
                        const int I2 = gd.getNatom(ad);
                        const int iat2 = ucell.itia2iat(T2, I2);
                        const Atom* atom2 = &(ucell.atoms[T2]);

                        // NOTE: hr_gint wil save total number of atom pairs,
                        // if only upper triangle is saved, the lower triangle will
                        // be lost in 2D-block parallelization. if the adjacent atom
                        // is in this processor.
                        if (this->is_atom_in_proc_[iat2]) {
                            Vec3d dtau = gd.getAdjacentTau(ad) - tau1;
                            double distance = dtau.norm() * ucell.lat0;
                            double rcut = atom1->Rcut + atom2->Rcut;

                            // if(distance < rcut)
                            //  mohan reset this 2013-07-02 in Princeton
                            //  we should make absolutely sure that the distance is
                            //  smaller than rcuts[it] this should be consistant
                            //  with LCAO_nnr::cal_nnrg function typical example : 7
                            //  Bohr cutoff Si orbital in 14 Bohr length of cell.
                            //  distance = 7.0000000000000000
                            //  rcuts[it] = 7.0000000000000008
                            if (distance < rcut - 1.0e-15) {
                                // calculate R index
                                auto& R_index = gd.getBox(ad);
                                if (support && !support->shares_block(iat1, iat2, R_index))
                                {
                                    skipped += static_cast<long long>(atom1->nw) * atom2->nw;
                                    continue;
                                }
                                // insert this atom-pair into this->hr_gint
                                hamilt::AtomPair<double> tmp_atom_pair(
                                    iat1,
                                    iat2,
                                    R_index.x,
                                    R_index.y,
                                    R_index.z,
                                    orb_index.data(),
                                    orb_index.data(),
                                    ucell.nat);
                                hr_gint_local.insert_pair(tmp_atom_pair);
                            }
                        }
                    }
                }
            }
    }
    if (support)
    {
        std::printf("CPU_GRID_SUPPORT skipped_elements=%lld blocks=%d\n", skipped, get_bgrids_num());
    }
    this->ijr_info_ = hr_gint_local.get_ijr_info();
    ModuleBase::Memory::record("GintInfo::ijr_info_", (long long)(sizeof(int) * ijr_info_.size()), true);
    return;
}

#ifdef __CUDA
void GintInfo::init_bgrid_batches_(int batch_size)
{
    for (int i = 0; i < biggrids_.size(); i += batch_size)
    {
        std::vector<std::shared_ptr<BigGrid>> bgrid_vec;
        for(int j = i; j < i + batch_size && j < biggrids_.size(); j++)
        {
            bgrid_vec.push_back(biggrids_[j]);
        }
        auto bgrid_batch = std::make_shared<BatchBigGrid>(bgrid_vec);
        bgrid_batches_.push_back(bgrid_batch);
    }
}
#endif

}
