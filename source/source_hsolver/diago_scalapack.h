//=====================
// AUTHOR : Peize Lin
// DATE : 2021-11-02
// REFACTORING AUTHOR : Daye Zheng
// DATE : 2022-04-14
//=====================

#ifndef DIAGO_SCALAPACK_H
#define DIAGO_SCALAPACK_H

#include <complex>
#include <utility>
#include <vector>

#include "gvx_workspace.h"
#include "source_base/macros.h"   // GetRealType
#include "source_base/matrix_block.h"
#include "source_psi/psi.h"
#include "source_base/complexmatrix.h"
#include "source_base/matrix.h"
#include "source_basis/module_ao/parallel_orbitals.h"

namespace hsolver
{
    template<typename T>
    class DiagoScalapack
{
private:
    using Real = typename GetTypeReal<T>::type;
  public:
    /// @param nlocal_in global dimension of the NAO Hamiltonian
    /// @param nbands_in number of lowest eigenpairs to compute
    DiagoScalapack(int nlocal_in, int nbands_in) : DiagoScalapack(nlocal_in, nbands_in, nullptr) {}

    DiagoScalapack(int nlocal_in, int nbands_in, int* reorth_columns)
        : reorth_(reorth_columns), nlocal(nlocal_in), nbands(nbands_in)
    {
    }

    void diag(ModuleBase::MatrixBlock<T>& h_mat,
              ModuleBase::MatrixBlock<T>& s_mat,
              psi::Psi<T>& psi,
              Real* eigenvalue_in);
#ifdef __MPI
    // diagnolization used in parallel-k case
    void diag_pool(ModuleBase::MatrixBlock<T>& h_mat, ModuleBase::MatrixBlock<T>& s_mat, psi::Psi<T>& psi, Real* eigenvalue_in, MPI_Comm& comm);
#endif

  private:
    void pdsygvx_diag(const int *const desc,
                      const int ncol,
                      const int nrow,
                      const double *const h_mat,
                      const double *const s_mat,
                      double *const ekb,
                      psi::Psi<double> &wfc_2d);
    void pzhegvx_diag(const int *const desc,
                      const int ncol,
                      const int nrow,
                      const std::complex<double> *const h_mat,
                      const std::complex<double> *const s_mat,
                      double *const ekb,
                      psi::Psi<std::complex<double>> &wfc_2d);

    std::pair<int, std::vector<int>> pdsygvx_once(const int *const desc,
                                                  const int ncol,
                                                  const int nrow,
                                                  const double *const h_mat,
                                                  const double *const s_mat,
                                                  double *const ekb,
                                                  psi::Psi<double> &wfc_2d) const;
    std::pair<int, std::vector<int>> pzhegvx_once(const int *const desc,
                                                  const int ncol,
                                                  const int nrow,
                                                  const std::complex<double> *const h_mat,
                                                  const std::complex<double> *const s_mat,
                                                  double *const ekb,
                                                  psi::Psi<std::complex<double>> &wfc_2d) const;

    GvxReorthogonalization<T> reorth_;

    void post_processing(const int info, const std::vector<int> &vec);

    const int nlocal;
    const int nbands;
};

} // namespace hsolver

#endif
