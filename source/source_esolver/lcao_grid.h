#pragma once

#include "source_base/module_parallel/para_world.h"
#include "source_basis/module_pw/pw_basis.h"
#include "source_hamilt/module_gint/gint_info.h"

namespace ModuleESolver
{
// LCAO diagonalization pools do not own the FFT. Check the actual output
// layout, then let every rank vote before any redistribution.
inline void prepare_lcao_grid(ModuleGint::GintInfo& info, Grid_Driver& gd, int step,
                              const ModulePW::PW_Basis& pw, int output_points)
{
#ifdef __MPI
    const auto world = Parallel::ParaWorld::make_mpi("grid", MPI_COMM_WORLD);
    const bool fft_owner = pw.poolrank == world.rank() && pw.poolnproc == world.size()
                               && pw.nrxx == output_points;
#else
    const bool fft_owner = false;
#endif
    info.prepare_grid(gd, step, pw.startz_current, pw.nplane, pw.nrxx, fft_owner);
}
} // namespace ModuleESolver
