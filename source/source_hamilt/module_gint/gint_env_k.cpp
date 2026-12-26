#include "gint_env_k.h"

#include "gint_common.h"
#include "phi_operator.h"

#include <algorithm>
#include <cassert>

namespace ModuleGint
{

Gint_env_k::Gint_env_k(const std::complex<double>* psid,
                       const Parallel_Orbitals* pv,
                       const std::vector<Vec3d>& kvec_d,
                       const int nbands,
                       const int nlocal,
                       const int ik,
                       const int npol,
                       std::complex<double>* wfc)
    : kvec_d_(kvec_d), ik_(ik), npol_(npol), wfc_(wfc)
{
    assert(npol_ == 1 || npol_ == 2);
    assert(wfc_ != nullptr);
    wfc_gint_.resize(nbands * gint_info_->get_lgd());
    wfc_2d_to_gint(psid, nbands, nlocal, *pv, wfc_gint_.data(), *gint_info_);
}

void Gint_env_k::cal_env_band(const int iband)
{
    ModuleBase::TITLE("Gint", "cal_gint_env");
    ModuleBase::timer::start("Gint", "cal_gint_env");
    const int local_mgrid_num = gint_info_->get_local_mgrid_num();
    auto* output = wfc_;
#ifdef __MPI
    const auto* layout = gint_info_->paired_grid();
    std::vector<std::complex<double>> mapped;
    if (layout)
    {
        mapped.resize(npol_ * local_mgrid_num);
        output = mapped.data();
    }
#endif
    std::fill_n(output, npol_ * local_mgrid_num, std::complex<double>{});
    const std::complex<double>* wfc_gint_band = wfc_gint_.empty() ? nullptr
        : wfc_gint_.data() + iband * gint_info_->get_lgd();
#pragma omp parallel
    {
        PhiOperator phi_op;
        std::vector<double> phi;
#pragma omp for schedule(dynamic)
        for (int i = 0; i < gint_info_->get_bgrids_num(); i++)
        {
            const auto& biggrid = gint_info_->get_biggrids()[i];
            if (biggrid->get_atoms().size() == 0)
            {
                continue;
            }
            phi_op.set_bgrid(biggrid);
            const int phi_len = phi_op.get_rows() * phi_op.get_cols();
            phi.resize(phi_len);
            phi_op.set_phi(phi.data());
            phi_op.cal_env_k(phi.data(), wfc_gint_band, gint_info_->get_trace_lo(), ik_, npol_, kvec_d_, local_mgrid_num, output);
        }
    }
#ifdef __MPI
    if (layout)
    {
        // Cubes use the original FFT ownership and spinor stride. Uncovered
        // vacuum points have zero amplitude for every component.
        const int points = layout->fft_points();
        if (iband == 0) { std::printf("CPU_GRID WFC restored=1 components=%d points=%d\n", npol_, points); }
        std::vector<double> fft(points);
        for (int spin = 0; spin < npol_; ++spin)
        {
            for (int part = 0; part < 2; ++part)
            {
                double* local = layout->begin_density(0);
                for (int i = 0; i < local_mgrid_num; ++i)
                {
                    const auto value = output[spin * local_mgrid_num + i];
                    local[i] = part == 0 ? value.real() : value.imag();
                }
                std::fill(fft.begin(), fft.end(), 0.);
                layout->export_density(fft.data(), 0);
                for (int i = 0; i < points; ++i)
                {
                    auto& value = wfc_[spin * points + i];
                    if (part == 0) { value.real(fft[i]); }
                    else { value.imag(fft[i]); }
                }
            }
        }
    }
#endif
    ModuleBase::timer::end("Gint", "cal_gint_env");
}

} // namespace ModuleGint
