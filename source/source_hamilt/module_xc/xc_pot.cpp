#include "source_estate/module_charge/xc_grid_share.h"
// This file contains interface to xc_functional class:
// 1. v_xc : which takes rho as input, and v_xc as output
// 2. v_xc_libxc : which does the same thing as v_xc, but calling libxc
// NOTE : it is only used for nspin = 1 and 2, the nspin = 4 case is treated in v_xc
// 3. v_xc_meta : which takes rho and tau as input, and v_xc as output

#include "source_base/parallel_reduce.h"
#include "source_base/cpu_scf.h"
#include "source_base/timer.h"
#include "xc_functional.h"
#include "pbe_point.h"
#include "xc_grad_internal.h"
#include <cstdio>

#include "xc_functional_ncgga_sf.h"

#ifdef __LIBXC
#include "libxc_abacus.h"
#ifdef __EXX
#include "source_hamilt/module_xc/exx_info.h"
#endif
#endif


namespace
{
// Scalar built-in PBE only. Preserve the two density cutoffs, the
// gradient cutoff, signed energies, valence weights and the Ry conversion.
void pbe_grid(const GradCorrParams& params, ModuleBase::matrix& v, double& etxc, double& vtxc,
              GradCorrBuffers& buf)
{
    const auto& chr = *params.chr;
    const int nrxx = params.rhopw->nrxx;
    gradcorr_prepare_rho(params, v, buf);
    double ge = 0.0;
    double gv = 0.0;
#pragma omp parallel for reduction(+:etxc,vtxc,ge,gv) schedule(static)
    for (int i = 0; i < nrxx; ++i)
    {
        const double signed_rho = buf.rhotmp1[i];
        const double rho = std::abs(signed_rho);
        buf.h1[i] = ModuleBase::Vector3<double>(0.0, 0.0, 0.0);
        if (!(rho > 1.e-10)) { continue; }
        const double root = std::pow(rho, 1.0/3.0);
        const double rs = 0.62035049089940 / root;
        double ex, vx, ec, vc;
        XC_Functional::slater(rs, ex, vx);
        XC_Functional::pw(rs, 0, ec, vc);
        const double e = ex + ec;
        const double u = vx + vc;
        v(0, i) = 2.0 * u;
        etxc += 2.0 * e * signed_rho;
        vtxc += v(0, i) * chr.rho[0][i];
        if (!(rho > 1.e-6)) { continue; }
        const double square = buf.gdr1[i].norm2();
        if (square < 1.e-10) { continue; }
        const double norm = std::sqrt(square);
        double sx, sx1, sx2, sc, sc1, sc2;
        ModuleXC::PBE::exchange(rho, root, norm, 0, sx, sx1, sx2);
        ModuleXC::PBE::correlation(rho, rs, norm, 0, ec, vc, sc, sc1, sc2);
        const double s = sx + sc;
        const double v1 = sx1 + sc1;
        const double v2 = sx2 + sc2;
        v(0, i) += ModuleBase::e2 * v1;
        buf.h1[i] = ModuleBase::e2 * v2 * buf.gdr1[i];
        gv += ModuleBase::e2 * v1 * (signed_rho - chr.rho_core[i]);
        ge += ModuleBase::e2 * s * (signed_rho >= 0.0 ? 1.0 : -1.0);
    }
    std::vector<double> stress;
    gradcorr_assemble_vxc(params, gv, ge, vtxc, etxc, stress, v, buf);
    static const int reported = std::fprintf(stderr, "CPU_XC fused=scalar_pbe\n");
    (void)reported;
}
} // namespace

// [etxc, vtxc, v] = XC_Functional::v_xc(...)
std::tuple<double, double, ModuleBase::matrix> XC_Functional::v_xc(
    const int& nrxx,
    const Charge* const chr,
    const UnitCell* ucell,
    const int nspin,
    const bool domag,
    const bool domag_z,
    const int gga_grad,
    const double hybrid_alpha,
    const double hse_omega)
{
    ModuleBase::TITLE("XC_Functional", "v_xc");


    if (use_libxc)
    {
#ifdef __LIBXC
        return XC_Functional_Libxc::v_xc_libxc(XC_Functional::get_func_id(),
                                               nrxx,
                                               ucell->omega,
                                               ucell->tpiba,
                                               chr,
                                               nspin,
                                               domag,
                                               domag_z,
                                               gga_grad,
                                               &(scaling_factor_xc),
                                               hybrid_alpha,
                                               hse_omega);
#else
        ModuleBase::WARNING_QUIT("v_xc", "compile with LIBXC");
#endif
    }

    // Evaluate the regularized projected local-collinear graph.
    if (nspin == 4 && (domag || domag_z) && gga_grad == 2)
    {
        return ModuleXC::NCGGA_SF_Builtin::v_xc_ncgga_sf_builtin(nrxx, ucell->omega, ucell->tpiba, chr);
    }

    ModuleBase::timer::start("XC_Functional", "v_xc");
    module_charge::XCGridScope derivatives(chr, ucell, nspin, func_type == 2 && nspin == 1);

    //Exchange-Correlation potential Vxc(r) from n(r)
    double etxc = 0.0;
    double vtxc = 0.0;
    ModuleBase::matrix v(nspin, nrxx);

    // the square of the e charge
    // in Rydeberg unit, so * 2.0.
    double e2 = 2.0;
    double vanishing_charge = 1.0e-10;

    const bool fused = ModuleBase::cpu_scf_mode("on") && nspin == 1 && !domag && !domag_z && gga_grad == 0
        && func_type == 2 && func_id.size() == 2 && func_id[0] == XC_GGA_X_PBE && func_id[1] == XC_GGA_C_PBE
        && !get_need_laplacian() && nrxx == chr->rhopw->nrxx;
    if (fused)
    {
        GradCorrParams args{};
        args.chr = chr;
        args.rhopw = chr->rhopw;
        args.ucell = ucell;
        args.nspin = 1;
        args.nspin0 = 1;
        args.fac = 1.0;
        args.func_type = func_type;
        args.func_id = func_id;
        args.hybrid_alpha = hybrid_alpha;
        args.hse_omega = hse_omega;
        GradCorrBuffers workspace;
        pbe_grid(args, v, etxc, vtxc, workspace);
    }
    else if (nspin == 1 || ( nspin ==4 && !domag && !domag_z))
    {
        // spin-unpolarized case
#ifdef _OPENMP
#pragma omp parallel for reduction(+:etxc) reduction(+:vtxc)
#endif
        for (int ir = 0;ir < nrxx;ir++)
        {
            // total electron charge density
            double rhox = chr->rho[0][ir] + chr->rho_core[ir];
            double arhox = std::abs(rhox);
            if (arhox > vanishing_charge)
            {
                double exc = 0.0;
                double vxc = 0.0;
                XC_Functional::xc(arhox, exc, vxc);
                v(0,ir) = e2 * vxc;
                // consider the total charge density
                etxc += e2 * exc * rhox;
                // only consider chr->rho
                vtxc += v(0, ir) * chr->rho[0][ir];
            } // endif
        } //enddo
    }
    else if(nspin ==2)
    {
        // spin-polarized case
#ifdef _OPENMP
#pragma omp parallel for reduction(+:etxc) reduction(+:vtxc)
#endif
        for (int ir = 0;ir < nrxx;ir++)
        {
            double rhox = chr->rho[0][ir] + chr->rho[1][ir] + chr->rho_core[ir];
            double arhox = std::abs(rhox);

            if (arhox > vanishing_charge)
            {
                double zeta = (chr->rho[0][ir] - chr->rho[1][ir]) / arhox;

                if (std::abs(zeta)  > 1.0)
                {
                    zeta = (zeta > 0.0) ? 1.0 : (-1.0);
                }

                double rhoup = arhox * (1.0+zeta) / 2.0;
                double rhodw = arhox * (1.0-zeta) / 2.0;
                double exc = 0.0;
                double vxc[2];
                XC_Functional::xc_spin(arhox, zeta, exc, vxc[0], vxc[1]);

                for (int is = 0;is < nspin;is++)
                {
                    v(is, ir) = e2 * vxc[is];
                }

                etxc += e2 * exc * rhox;
                vtxc += v(0, ir) * chr->rho[0][ir] + v(1, ir) * chr->rho[1][ir];
            }
        }
    }
    else if(nspin == 4)
    {
#ifdef _OPENMP
#pragma omp parallel for reduction(+:etxc) reduction(+:vtxc)
#endif
        for(int ir = 0;ir<nrxx; ir++)
        {
            double amag = sqrt( pow(chr->rho[1][ir],2) + pow(chr->rho[2][ir],2) + pow(chr->rho[3][ir],2) );
            double rhox = chr->rho[0][ir] + chr->rho_core[ir];
            double arhox = std::abs( rhox );

            if ( arhox > vanishing_charge )
            {
                double zeta = amag / arhox;
                double exc = 0.0;
                double vxc[2];

                if ( std::abs( zeta ) > 1.0 )
                {
                    zeta = (zeta > 0.0) ? 1.0 : (-1.0);
                }

                if(use_libxc)
                {
#ifdef __LIBXC
                    double rhoup = arhox * (1.0+zeta) / 2.0;
                    double rhodw = arhox * (1.0-zeta) / 2.0;
                    XC_Functional_Libxc::xc_spin_libxc(XC_Functional::get_func_id(), rhoup, rhodw, exc, vxc[0], vxc[1], hybrid_alpha, hse_omega);
#else
                    ModuleBase::WARNING_QUIT("v_xc", "compile with LIBXC");
#endif
                }
                else
                {
                    double rhoup = arhox * (1.0+zeta) / 2.0;
                    double rhodw = arhox * (1.0-zeta) / 2.0;
                    XC_Functional::xc_spin(arhox, zeta, exc, vxc[0], vxc[1]);
                }

                etxc += e2 * exc * rhox;

                v(0, ir) = e2*( 0.5 * ( vxc[0] + vxc[1]) );
                vtxc += v(0,ir) * chr->rho[0][ir];

                double vs = 0.5 * ( vxc[0] - vxc[1] );
                if ( amag > vanishing_charge )
                {
                    for(int ipol = 1;ipol< 4;ipol++)
                    {
                        v(ipol, ir) = e2 * vs * chr->rho[ipol][ir] / amag;
                        vtxc += v(ipol,ir) * chr->rho[ipol][ir];
                    }
                }
            }
        }
    }
    // energy terms, local-density contributions

    // add gradient corrections (if any)
    // mohan modify 2009-12-15

    // the dummy variable dum contains gradient correction to stress
    // which is not used here
    std::vector<double> dum;
    if (!fused)
    {
        gradcorr(etxc, vtxc, v, chr, chr->rhopw, ucell, dum, false, nspin, domag, domag_z, gga_grad, hybrid_alpha, hse_omega);
    }

    // parallel code : collect vtxc,etxc
    // mohan add 2008-06-01
#ifdef __MPI
    Parallel_Reduce::reduce_pool(etxc);
    Parallel_Reduce::reduce_pool(vtxc);
#endif
    etxc *= ucell->omega / chr->rhopw->nxyz;
    vtxc *= ucell->omega / chr->rhopw->nxyz;

    ModuleBase::timer::end("XC_Functional", "v_xc");
    return std::make_tuple(etxc, vtxc, std::move(v));
}
