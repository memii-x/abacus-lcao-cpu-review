#include <cstdio>
#include "gint_interface.h"
#include "source_base/timer.h"
#include "gint_vl.h"
#include "gint_vl_metagga.h"
#include "gint_vl_nspin4.h"
#include "gint_vl_mgga_n4.h"
#include "gint_fvl.h"
#include "gint_fvl_meta.h"
#include "gint_rho.h"
#include "gint_drho.h"
#include "gint_tau.h"
#include "gint_dvlocal.h"

#ifdef __CUDA
#include "gint_vl_gpu.h"
#include "gint_rho_gpu.h"
#include "gint_fvl_gpu.h"
#include "gint_vl_nspin4_gpu.h"
#include "gint_vl_metagga_gpu.h"
#include "gint_vl_mgga_n4_gpu.h"
#include "gint_tau_gpu.h"
#include "gint_fvl_meta_gpu.h"
#endif

namespace ModuleGint
{

#ifdef __MPI
namespace
{
// Only the increment on this integration grid travels back. The caller
// may already have contributions on its FFT grid.
struct GridIncrement
{
    GridIncrement(const DivideInfo& layout, int first, int count)
        : owner(layout), offset(first), views(count)
    {
        for (int i = 0; i < count; ++i)
        {
            views[i] = owner.begin_density(offset + i);
        }
    }

    void add_to(double** fft) const
    {
        for (int i = 0; i < static_cast<int>(views.size()); ++i)
        {
            owner.export_density(fft[i], offset + i);
        }
    }

    const DivideInfo& owner;
    int offset;
    std::vector<double*> views;
};
}
#endif

void cal_gint_vl(
    const double* vr_eff,
    HContainer<double>* hR)
{
#ifdef __CUDA
    if(Gint::get_gint_info().use_gpu())
    {
        Gint_vl_gpu gint_vl(vr_eff, hR);
        gint_vl.cal_gint();
    } else
#endif
    {
#ifdef __MPI
        const auto* layout = Gint::get_gint_info().paired_grid();
        if (layout) { vr_eff = layout->import_field(vr_eff, 0); }
#endif
        Gint_vl gint_vl(vr_eff, hR);
        gint_vl.cal_gint();
    }
}

// nspin == 4 case
void cal_gint_vl(
    std::vector<const double*> vr_eff,
    HContainer<std::complex<double>>* hR)
{
    #ifdef __CUDA
    if(Gint::get_gint_info().use_gpu())
    {
        Gint_vl_nspin4_gpu gint_vl_nspin4(vr_eff, hR);
        gint_vl_nspin4.cal_gint();
    } else
    #endif
    {
#ifdef __MPI
        if (const auto* layout = Gint::get_gint_info().paired_grid())
        {
            vr_eff = layout->import_fields(vr_eff, 0);
        }
#endif
        Gint_vl_nspin4 gint_vl_nspin4(vr_eff, hR);
        gint_vl_nspin4.cal_gint();
    }
}

void cal_gint_vl_metagga(
    const double* vr_eff,
    const double* vfork,
    HContainer<double>* hR)
{
#ifdef __CUDA
    if(Gint::get_gint_info().use_gpu())
    {
        Gint_vl_metagga_gpu gint_vl_metagga(vr_eff, vfork, hR);
        gint_vl_metagga.cal_gint();
    } else
#endif
    {
#ifdef __MPI
        if (const auto* layout = Gint::get_gint_info().paired_grid())
        {
            vr_eff = layout->import_field(vr_eff, 0);
            vfork = layout->import_field(vfork, 1);
        }
#endif
        Gint_vl_metagga gint_vl_metagga(vr_eff, vfork, hR);
        gint_vl_metagga.cal_gint();
    }
}

// nspin == 4 case
void cal_gint_vl_metagga(
    std::vector<const double*> vr_eff,
    std::vector<const double*> vofk,
    HContainer<std::complex<double>>* hR)
{
#ifdef __CUDA
    if(Gint::get_gint_info().use_gpu())
    {
        Gint_vl_metagga_nspin4_gpu gint_vl_metagga_nspin4(vr_eff, vofk, hR);
        gint_vl_metagga_nspin4.cal_gint();
    } else
#endif
    {
#ifdef __MPI
        if (const auto* layout = Gint::get_gint_info().paired_grid())
        {
            vr_eff = layout->import_fields(vr_eff, 0);
            vofk = layout->import_fields(vofk, vr_eff.size());
        }
#endif
        Gint_vl_metagga_nspin4 gint_vl_metagga_nspin4(vr_eff, vofk, hR);
        gint_vl_metagga_nspin4.cal_gint();
    }
}

void cal_gint_rho(
    const std::vector<HContainer<double>*>& dm_vec,
    const int nspin,
    double **rho,
    bool is_dm_symm)
{
    #ifdef __CUDA
    if(Gint::get_gint_info().use_gpu())
    {
        Gint_rho_gpu gint_rho(dm_vec, nspin, rho, is_dm_symm);
        gint_rho.cal_gint();
    } else
#endif
    {
#ifdef __MPI
        const auto* layout = Gint::get_gint_info().paired_grid();
        if (layout)
        {
            GridIncrement increment(*layout, 0, nspin);
            Gint_rho local(dm_vec, nspin, increment.views.data(), is_dm_symm);
            local.cal_gint();
            increment.add_to(rho);
            return;
        }
#endif
        Gint_rho gint_rho(dm_vec, nspin, rho, is_dm_symm);
        gint_rho.cal_gint();
    }
}

void cal_gint_drho(
    const std::vector<HContainer<double>*>& dm_vec,
    const int nspin,
    double** drho_x,
    double** drho_y,
    double** drho_z)
{
    // CPU/fp64 only: set_phi_dphi provides double-precision gradients (no GPU/fp32 path).
#ifdef __MPI
    if (const auto* layout = Gint::get_gint_info().paired_grid())
    {
        GridIncrement x(*layout, 0, nspin);
        GridIncrement y(*layout, nspin, nspin);
        GridIncrement z(*layout, 2 * nspin, nspin);
        Gint_drho local(dm_vec, nspin, x.views.data(), y.views.data(), z.views.data());
        local.cal_gint();
        x.add_to(drho_x);
        y.add_to(drho_y);
        z.add_to(drho_z);
        return;
    }
#endif
    Gint_drho gint_drho(dm_vec, nspin, drho_x, drho_y, drho_z);
    gint_drho.cal_gint();
}

void cal_gint_tau(        
    const std::vector<HContainer<double>*>& dm_vec,
    const int nspin,
    double** tau)
{
    #ifdef __CUDA
    if(Gint::get_gint_info().use_gpu())
    {
        Gint_tau_gpu gint_tau(dm_vec, nspin, tau);
        gint_tau.cal_gint();
    } else
    #endif
    {
#ifdef __MPI
        if (const auto* layout = Gint::get_gint_info().paired_grid())
        {
            GridIncrement increment(*layout, 0, nspin);
            Gint_tau local(dm_vec, nspin, increment.views.data());
            local.cal_gint();
            increment.add_to(tau);
            return;
        }
#endif
        Gint_tau gint_tau(dm_vec, nspin, tau);
        gint_tau.cal_gint();
    }
}

void cal_gint_fvl(
    const int nspin,
    const std::vector<const double*>& vr_eff,
    const std::vector<HContainer<double>*>& dm_vec,
    const bool isforce,
    const bool isstress,
    ModuleBase::matrix* fvl,
    ModuleBase::matrix* svl)
{
#ifdef __CUDA
    if(Gint::get_gint_info().use_gpu())
    {
        Gint_fvl_gpu gint_fvl_gpu(nspin, vr_eff, dm_vec, isforce, isstress, fvl, svl);
        gint_fvl_gpu.cal_gint();
    } else
#endif
    {
#ifdef __MPI
        const auto* layout = Gint::get_gint_info().paired_grid();
        if (layout)
        {
            const auto local = layout->import_fields(vr_eff, 0);
            Gint_fvl mapped(nspin, local, dm_vec, isforce, isstress, fvl, svl);
            mapped.cal_gint();
            std::printf("CPU_GRID_FORCE mapped=1\n");
            return;
        }
#endif
        Gint_fvl gint_fvl(nspin, vr_eff, dm_vec, isforce, isstress, fvl, svl);
        gint_fvl.cal_gint();
    }
}

void cal_gint_fvl_meta(
    const int nspin,
    const std::vector<const double*>& vr_eff,
    const std::vector<const double*>& vofk,
    const std::vector<HContainer<double>*>& dm_vec,
    const bool isforce,
    const bool isstress,
    ModuleBase::matrix* fvl,
    ModuleBase::matrix* svl)
{
#ifdef __CUDA
    if(Gint::get_gint_info().use_gpu())
    {
        Gint_fvl_meta_gpu gint_fvl_meta(nspin, vr_eff, vofk, dm_vec, isforce, isstress, fvl, svl);
        gint_fvl_meta.cal_gint();
    } else
#endif
    {
#ifdef __MPI
        if (const auto* layout = Gint::get_gint_info().paired_grid())
        {
            const auto fields = layout->import_fields(vr_eff, 0);
            const auto kinetic = layout->import_fields(vofk, nspin);
            Gint_fvl_meta mapped(nspin, fields, kinetic, dm_vec, isforce, isstress, fvl, svl);
            mapped.cal_gint();
            std::printf("CPU_GRID_FORCE mapped=1 meta=1\n");
            return;
        }
#endif
        Gint_fvl_meta gint_fvl_meta(nspin, vr_eff, vofk, dm_vec, isforce, isstress, fvl, svl);
        gint_fvl_meta.cal_gint();
    }
}

void cal_dvlocal_R_sparse(
    const int nspin,
    const int npol,
    const int current_spin,
    const int nlocal,
    const double sparse_thr,
    const double* vr_eff,
    const Parallel_Orbitals& pv,
    const UnitCell& ucell,
    const Grid_Driver& gdriver,
    LCAO_HS_Arrays& hs_arrays)
{
    Gint_dvlocal gint_dvlocal(vr_eff, nspin, npol);
    gint_dvlocal.cal_dvlocal();
    gint_dvlocal.cal_dvlocal_R_sparse(
        nspin, current_spin, nlocal, sparse_thr,
        pv, ucell, gdriver, hs_arrays);
}

} // namespace ModuleGint
