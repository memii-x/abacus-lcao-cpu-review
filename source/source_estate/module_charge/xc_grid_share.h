#pragma once
#include "source_base/cpu_scf.h"
#include "source_base/parallel_reduce.h"

#include <algorithm>
#include <complex>
#include <cstdio>
#include <limits>
#include <vector>

class Charge;
class UnitCell;
namespace ModulePW { class PW_Basis; }

namespace module_charge
{
// One dynamic potential update. Neither the electron charge nor any
// reciprocal-space index is carried into a later SCF iteration.
class XCGridScope
{
    using Complex = std::complex<double>;
    static XCGridScope*& slot()
    {
        static thread_local XCGridScope* owner = nullptr;
        return owner;
    }

  public:
    template<class Density>
    XCGridScope(const Density* charge, const UnitCell* cell, int spins, bool gradient)
        : previous_(slot()), charge_(charge), cell_(cell)
    {
        // v_xc may be called by an output or force term, independently of
        // Potential. Reuse a matching scope, otherwise bind a fresh one.
        // A null cell is allowed for the direct four-component transform.
        if (previous_ && previous_->charge_ == charge && previous_->spins_ == spins
            && previous_->grid_ == (charge ? charge->rhopw : nullptr)
            && (previous_->cell_ == cell || (spins == 4 && !cell)))
        {
            return;
        }
        spins_ = spins;
        if (gradient && charge && charge->rhopw && (spins == 1 || spins == 4))
        {
            const auto& pw = *charge->rhopw;
            int missing = !ModuleBase::cpu_scf_mode("on") || pw.gamma_only || pw.get_device() != "cpu"
                          || pw.get_precision() != "double" || pw.nrxx != charge->nrxx
                          || pw.nmaxgr < std::max(pw.nrxx, pw.npw);
            if (pw.poolnproc > 1) { Parallel_Reduce::reduce_pool(&missing, 1); }
            if (!missing)
            {
                grid_ = &pw;
                paired_ = inversion_closed(pw);
                scalar_ = spins == 1;
                if (scalar_)
                {
                    rho_ = charge->rho[0];
                    size_ = pw.nmaxgr;

                    if (paired_)
                    {
                        field.resize(pw.nmaxgr);
                        spectrum.resize(pw.nmaxgr);
                    }
                }
            }
        }
        slot() = this;
    }

    XCGridScope(const XCGridScope&) = delete;
    XCGridScope& operator=(const XCGridScope&) = delete;
    ~XCGridScope() { slot() = previous_; }
    static XCGridScope* current() { return slot(); }
    template<class Density>
    bool matches(const Density* charge) const
    {
        return paired_ && charge == charge_ && charge->rhopw == grid_;
    }

    Complex* hartree_target(const ModulePW::PW_Basis* grid, const UnitCell* cell,
                            const double* rho, int nspin)
    {
        if (!scalar_ || grid != grid_ || cell != cell_ || rho != rho_ || nspin != 1) { return nullptr; }
        valence_.resize(size_);
        available_ = true;
        return valence_.data();
    }

    template<class Density>
    bool consume(const Density* charge, const ModulePW::PW_Basis* grid, const UnitCell* cell)
    {
        if (!scalar_ || charge != charge_ || grid != grid_ || cell != cell_) { return false; }
        int missing = !available_;
        if (charge->rhopw->poolnproc > 1) { Parallel_Reduce::reduce_pool(&missing, 1); }
        available_ = false;
        if (missing) { return false; }
        std::copy_n(valence_.data(), charge->rhopw->npw, charge->rhog[0]);
        static const int reported = std::printf("CPU_XC hartree_to_gradient=1\n");
        (void)reported;
        return true;
    }

    XCGridScope* derivative_pair(const Charge* charge, const ModulePW::PW_Basis* grid, const UnitCell* cell)
    {
        return paired_ && scalar_ && grid == grid_ && cell == cell_ && charge == charge_ ? this : nullptr;
    }

    std::vector<Complex> field;
    std::vector<Complex> spectrum;

    // A full complex PW layout assigns each entire (x,y) stick to one
    // rank. Each record holds count, lowest z and highest z, in signed
    // coordinates. Count must cover the interval without a hole.
    static bool closed(int nx, int ny, int nz, const std::vector<int>& sticks)
    {
        if (nx <= 0 || ny <= 0 || nz <= 0 || sticks.size() != 3u * std::size_t(nx) * ny) { return false; }
        for (int x = 0; x < nx; ++x)
        {
            for (int y = 0; y < ny; ++y)
            {
                const auto* a = sticks.data() + 3 * (x * ny + y);
                if (!a[0]) { continue; }
                if (2*x == nx || 2*y == ny || 2*a[1] <= -nz || 2*a[2] >= nz
                    || a[2] - a[1] + 1 != a[0]) { return false; }
                const int mx = x ? nx - x : 0;
                const int my = y ? ny - y : 0;
                const auto* b = sticks.data() + 3 * (mx * ny + my);
                if (a[0] != b[0] || a[1] != -b[2] || a[2] != -b[1]) { return false; }
            }
        }
        return true;
    }

  private:
    template<class Basis>
    static bool inversion_closed(const Basis& pw)
    {
        int invalid = pw.nx != pw.fftnx || pw.ny != pw.fftny || pw.nz != pw.fftnz
                      || !pw.ig2isz || !pw.is2fftixy || !pw.gdirect
                      || pw.nxy <= 0 || pw.nxy > std::numeric_limits<int>::max() / 3;
        if (pw.poolnproc > 1) { Parallel_Reduce::reduce_pool(&invalid, 1); }
        if (invalid) { return false; }
        std::vector<int> sticks(3 * pw.nxy, 0);
        for (int g = 0; g < pw.npw; ++g)
        {
            const int xy = pw.is2fftixy[pw.ig2isz[g] / pw.nz];
            const int z = static_cast<int>(pw.gdirect[g].z);
            int* band = sticks.data() + 3 * xy;
            band[1] = band[0] ? std::min(band[1], z) : z;
            band[2] = band[0] ? std::max(band[2], z) : z;
            ++band[0];
        }
        if (pw.poolnproc > 1) { Parallel_Reduce::reduce_pool(sticks.data(), static_cast<int>(sticks.size())); }
        return closed(pw.nx, pw.ny, pw.nz, sticks);
    }

    XCGridScope* previous_;
    const Charge* charge_;
    const UnitCell* cell_;
    const ModulePW::PW_Basis* grid_ = nullptr;
    const double* rho_ = nullptr;
    std::vector<Complex> valence_;
    int size_ = 0;
    int spins_ = 0;
    bool scalar_ = false;
    bool paired_ = false;
    bool available_ = false;
};
} // namespace module_charge
