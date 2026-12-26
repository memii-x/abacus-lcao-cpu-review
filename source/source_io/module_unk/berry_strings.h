#pragma once

#if defined(__MPI) && defined(__LCAO)
#include "unk_overlap_lcao.h"
#include "source_base/cpu_scf.h"
#include "source_base/module_external/blas_connector.h"
#include "source_base/module_external/lapack_connector.h"
#include "source_base/parallel_comm.h"
#include <array>
#include <cmath>
#include <cstdio>
#include <map>

namespace berry_local
{
using Complex = std::complex<double>;
using Vec = ModuleBase::Vector3<double>;

// Index periodic images once per polarization calculation. Preserve the order
// of every sum, the Cartesian k convention and the existing first moment.
class LinkTable
{
    struct Phase
    {
        Vec image, tau;
        Complex value;
    };
    struct Term
    {
        int element, phase;
        double overlap;
        Vec dipole;
    };
    std::vector<Phase> phases;
    std::vector<Term> terms;

  public:
    bool init(const UnitCell& cell, unkOverlap_lcao& ao, int n)
    {
        using Key = std::array<double,6>;
        std::map<Key, int> slots;
        const int npol = cell.get_npol();
        const int spatial = n / npol;
        if (ao.orb1_orb2_R.size() != std::size_t(spatial)) { return false; }
        for (int i = 0; i < spatial; ++i)
        {
            const Vec tau = cell.atoms[ao.iw2it(cell, i)].tau[ao.iw2ia(cell, i)];
            for (int j = 0; j < spatial; ++j)
            {
                const auto& images = ao.orb1_orb2_R[i][j];
                const auto& s = ao.psi_psi[i][j];
                const auto& r = ao.psi_r_psi[i][j];
                if (s.size() != images.size() || r.size() != images.size()) { return false; }
                for (std::size_t h = 0; h < images.size(); ++h)
                {
                    if (terms.size() >= 524288 || phases.size() >= 65536) { return false; }
                    const auto& v = images[h];
                    const Key key = {{v.x, v.y, v.z, tau.x, tau.y, tau.z}};
                    const auto slot = slots.emplace(key, int(phases.size()));
                    if (slot.second) { phases.push_back({v, tau, {}}); }
                    for (int spin = 0; spin < npol; ++spin)
                    {
                        const int index = (j*npol+spin)*n + i*npol+spin;
                        terms.push_back({index, slot.first->second, s[h], r[h]});
                    }
                }
            }
        }
        return !terms.empty();
    }

    void build(const Vec& right, const Vec& dk, double tpiba, std::vector<Complex>& mid)
    {
        for (auto& p : phases)
        {
            const double arg = (right*p.image - dk*p.tau) * ModuleBase::TWO_PI;
            p.value = Complex(std::cos(arg), std::sin(arg));
        }
        std::fill(mid.begin(), mid.end(), Complex{});
        for (const auto& t : terms)
        {
            mid[t.element] += phases[t.phase].value * Complex(t.overlap, -dk * tpiba * t.dipole);
        }
    }
};

// Every occupied column has one owner in the block-cyclic layout. Reduce
// one closed string to each owner in a round, then evaluate links locally.
inline bool evaluate(const UnitCell& cell, const Parallel_Orbitals& pv, const psi::Psi<Complex>& psi,
                     const K_Vectors& kv, unkOverlap_lcao& ao, int n, int max_occ, const std::vector<int>& widths, int spins,
                     const std::vector<std::vector<int>>& strings, int links, std::vector<double>& angles)
{
    int me, ranks, relation;
    MPI_Comm_rank(pv.comm(), &me);
    MPI_Comm_size(pv.comm(), &ranks);
    MPI_Comm_compare(pv.comm(), DIAG_WORLD, &relation);
    const int count = int(strings.size());
    int ready = ModuleBase::cpu_scf_mode("on") && (spins == 1 || spins == 2 || spins == 4)
             && cell.get_npol() == (spins == 4 ? 2 : 1)
             && relation != MPI_UNEQUAL && count >= ranks && links > 1 && max_occ > 0 && n >= max_occ && n <= 1024
             && pv.desc_wfc[2] == n && pv.desc_wfc[3] >= max_occ && pv.desc_wfc[4] == pv.desc[4]
             && pv.desc_wfc[5] == pv.desc[5] && pv.desc_wfc[6] == pv.desc[6] && pv.desc_wfc[7] == pv.desc[7]
             && pv.desc_wfc[1] == pv.desc[1] && psi.get_nbasis() == pv.nrow
             && psi.get_nbands() >= pv.ncol_bands && 1LL*n*max_occ*links <= (1 << 20);
    for (const auto& s : strings)
    {
        if (int(s.size()) != links+1 || s.empty() || s.front() != s.back()) { ready = 0; }
        for (int k : s) { if (k < 0 || k >= psi.get_nk() || k >= kv.get_nks()) { ready = 0; } }
    }
    MPI_Allreduce(MPI_IN_PLACE, &ready, 1, MPI_INT, MPI_MIN, pv.comm());
    if (!ready) { return false; }
    LinkTable table;
    ready = table.init(cell, ao, n);
    MPI_Allreduce(MPI_IN_PLACE, &ready, 1, MPI_INT, MPI_MIN, pv.comm());
    if (!ready) { return false; }

    const int block = n*max_occ;
    std::vector<Complex> send(links*block), columns(links*block), mid(n*n), tmp(block);
    std::vector<int> pivots(max_occ);
    std::fill(angles.begin(), angles.end(), 0.);
    for (int first = 0; first < count; first += ranks)
    {
        for (int root = 0; root < ranks && first+root < count; ++root)
        {
            const auto& s = strings[first+root];
            for (int b = 0; b < widths[first+root]; ++b)
            {
                const int col = pv.global2local_col(b);
                if (col < 0) { continue; }
                for (int i = 0; i < n; ++i)
                {
                    const int row = pv.global2local_row(i);
                    if (row < 0) { continue; }
                    for (int j = 0; j < links; ++j) { send[j*block+b*n+i] = psi(s[j],col,row); }
                }
            }
            MPI_Reduce(send.data(), columns.data(), int(send.size()), MPI_DOUBLE_COMPLEX, MPI_SUM, root, pv.comm());
        }
        const int index = first+me;
        if (index >= count) { continue; }
        const int occ = widths[index];
        if (!occ) { continue; }
        ModuleBase::ComplexMatrix overlap(occ,occ);
        const auto& s = strings[index];
        const Vec dk = kv.kvec_c[s[1]] - kv.kvec_c[s[0]];
        Complex product(1.,0.);
        for (int j = 0; j < links; ++j)
        {
            table.build(kv.kvec_c[s[j+1]], dk, cell.tpiba, mid);
            const Complex* left = columns.data() + j*block;
            const Complex* right = columns.data() + ((j+1)%links)*block;
            BlasConnector::gemm_cm('C','N',occ,n,n,Complex(1),left,n,mid.data(),n,Complex(),tmp.data(),occ);
            BlasConnector::gemm_cm('N','N',occ,occ,n,Complex(1),tmp.data(),occ,right,n,Complex(),overlap.c,occ);
            // ComplexMatrix sees the transpose, which has the same determinant.
            int info = 0;
            LapackConnector::zgetrf(occ,occ,overlap,occ,pivots.data(),&info);
            if (info != 0) { ready = 0; break; }
            for (int b = 0; b < occ; ++b)
            {
                const Complex diagonal = overlap(b,b);
                if (!(std::abs(diagonal) > 1.e-12)) { ready = 0; break; }
                product *= pivots[b] == b+1 ? diagonal : -diagonal;
            }
        }
        if (!(std::abs(product) > 1.e-12) || !std::isfinite(std::abs(product))) { ready = 0; }
        angles[index] = std::arg(product);
    }
    MPI_Allreduce(MPI_IN_PLACE, &ready, 1, MPI_INT, MPI_MIN, pv.comm());
    if (!ready) { return false; }
    MPI_Allreduce(MPI_IN_PLACE, angles.data(), count, MPI_DOUBLE, MPI_SUM, pv.comm());
    if (me == 0) { std::printf("CPU_BERRY local_strings=%d ranks=%d links=%d\n", count, ranks, links); }
    return true;
}
} // namespace berry_local
#endif
