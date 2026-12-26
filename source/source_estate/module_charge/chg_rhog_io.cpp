#include "source_base/cpu_scf.h"
#include <cmath>
#include <exception>
#include <fstream>
#include <vector>
#include "source_base/vector3.h"
#include "source_base/module_parallel/para_mpi_func.h"
#include "chg_rhog_io.h"
#include <algorithm>
#include <limits>
#include <cstdio>
#include <numeric>
#include <unistd.h>

namespace
{
inline void warn(std::ostream* os,
                 const Parallel::ParaWorld& pw_world,
                 const std::string& file,
                 const std::string& desc)
{
    if (pw_world.rank() == 0 && os != nullptr)
    {
        *os << " " << file << "  warning : " << desc << std::endl;
    }
}

// An old file of the right size is only a candidate. Compare the signed
// Miller triples in their actual rank order before skipping any payload.
bool unchanged(std::ifstream& old, std::streampos offset, const int* data, int count)
{
    if (!old.is_open() || !old.seekg(offset)) { return false; }
    int chunk[4096];
    for (int i = 0; i < count; i += 4096)
    {
        const auto size = std::min(4096, count-i);
        if (!old.read(reinterpret_cast<char*>(chunk), size*sizeof(int))
            || !std::equal(chunk, chunk + size, data+i)) { return false; }
    }
    return true;
}

// Stream the same Fortran records in rank order. Limit root workspace to one
// window (16 MiB for the complex payload), even for very large FFT meshes.
bool gather_records(std::ofstream& out, std::ifstream& old, int& skipped,
                    const ModulePW::PW_Basis& pw,
                    std::complex<double>** rho, int nspin, const Parallel::ParaWorld& world)
{
    const int me = world.rank(), ranks = world.size();
    std::vector<int> counts(ranks), displs(ranks), prefix(ranks + 1);
    int local = pw.npw;
    Parallel::allgather_int(local, counts.data(), world);
    for (int r = 0; r < ranks; ++r)
    {
        if (counts[r] < 0 || counts[r] > pw.npwtot - prefix[r]) { return false; }
        prefix[r+1] = prefix[r] + counts[r];
    }
    if (prefix.back() != pw.npwtot) { return false; }

    const int window = std::min(1 << 20, pw.npwtot);
    std::vector<int> xyz(3 * std::min(window, local));
    for (int channel = -1; channel < nspin; ++channel)
    {
        const bool miller = channel == -1;
        const int stride = miller ? 3 : 1;
        const int length = stride * pw.npwtot;
        std::vector<int> indices(me == 0 && miller ? 3 * window : 0);
        std::vector<std::complex<double>> values(me == 0 && !miller ? window : 0);
        if (me == 0) { out.write(reinterpret_cast<const char*>(&length), sizeof(length)); }
        for (int first = 0; first < pw.npwtot; first += window)
        {
            const int last = std::min(first + window, pw.npwtot);
            for (int r = 0; r < ranks; ++r)
            {
                const int start = std::max(first, prefix[r]);
                counts[r] = stride * std::max(0, std::min(last, prefix[r+1]) - start);
                displs[r] = counts[r] ? stride * (start - first) : 0;
            }
            const int begin = std::max(0, first - prefix[me]);
            if (miller)
            {
                for (int j = 0; j < counts[me]/3; ++j)
                {
                    const auto& g = pw.gdirect[begin+j];
                    xyz[3*j] = int(g.x);
                    xyz[3*j+1] = int(g.y);
                    xyz[3*j+2] = int(g.z);
                }
                Parallel::gatherv_root(xyz.data(), counts[me], indices.data(), counts.data(), displs.data(), world);
                if (me == 0)
                {
                    const int size = 3*(last-first);
                    if (unchanged(old, out.tellp(), indices.data(), size))
                    {
                        out.seekp(size*sizeof(int), std::ios::cur);
                        skipped += last-first;
                    }
                    else { out.write(reinterpret_cast<const char*>(indices.data()), size*sizeof(int)); }
                }
            }
            else
            {
                const auto* data = counts[me] ? rho[channel] + begin : nullptr;
                Parallel::gatherv_root(data, counts[me], values.data(), counts.data(), displs.data(), world);
                if (me == 0) { out.write(reinterpret_cast<const char*>(values.data()), (last-first)*sizeof(values[0])); }
            }
        }
        if (me == 0) { out.write(reinterpret_cast<const char*>(&length), sizeof(length)); }
    }
    return true;
}
// Native ABACUS markers count elements, not bytes. A short read must
// return to the collective error path instead of exiting on rank zero.
template <typename T>
bool read_record(std::ifstream& in, T* values, int count)
{
    int marker = 0;
    const std::streamsize bytes = sizeof(T) * static_cast<std::streamsize>(count);
    return in.read(reinterpret_cast<char*>(&marker), sizeof(marker)) && marker == count
        && in.read(reinterpret_cast<char*>(values), bytes)
        && in.read(reinterpret_cast<char*>(&marker), sizeof(marker)) && marker == count;
}

bool read_density_header(std::ifstream& in, int* header)
{
    double lattice[9];
    if (!read_record(in, header, 3) || !read_record(in, lattice, 9))
    {
        return false;
    }
    const int count = header[1];
    const int spins = header[2];
    if ((header[0] != 0 && header[0] != 1) || count <= 0 || count > std::numeric_limits<int>::max() / 3
        || (spins != 1 && spins != 2 && spins != 4))
    {
        return false;
    }
    for (double value : lattice)
    {
        if (!std::isfinite(value))
        {
            return false;
        }
    }
    // Bound allocations using the file, not the current plane-wave cutoff.
    const auto cursor = in.tellg();
    const std::streamoff remaining = (2LL + 3LL * count + 2LL * spins) * sizeof(int)
                                    + 1LL * count * spins * sizeof(std::complex<double>);
    in.seekg(0, std::ios::end);
    return in && in.tellg() - cursor == remaining && in.seekg(cursor);
}

int fft_coordinate(int g, int n)
{
    if (g < -((n - 1) / 2) || g > n / 2)
    {
        return -1;
    }
    return g < 0 ? g + n : g;
}

// Lookup from the actual local list. A stick can be owned here while
// a particular z on that stick lies outside the current cutoff.
bool map_miller(const ModulePW::PW_Basis& pw, const std::vector<int>& miller, std::vector<int>& source)
{
    if (pw.fftnx <= 0 || pw.fftny <= 0 || pw.fftnxy <= 0
        || 1LL * pw.fftnx * pw.fftny != pw.fftnxy || 1LL * pw.fftnxy * pw.nz != pw.fftnxyz
        || pw.npw < 0 || pw.npw > pw.fftnxyz || (pw.npw && (!pw.ig2isz || !pw.is2fftixy)))
    {
        return false;
    }
    std::vector<int> index(pw.fftnxyz, -1);
    for (std::size_t i = 0; i < miller.size(); i += 3)
    {
        const int x = fft_coordinate(miller[i], pw.nx);
        const int y = fft_coordinate(miller[i + 1], pw.ny);
        const int z = fft_coordinate(miller[i + 2], pw.nz);
        if (x < 0 || x >= pw.fftnx || y < 0 || y >= pw.fftny || z < 0)
        {
            continue;
        }
        int& slot = index[(x * pw.fftny + y) * pw.nz + z];
        if (slot >= 0)
        {
            return false;
        }
        slot = static_cast<int>(i / 3);
    }
    source.resize(pw.npw);
    for (int ig = 0; ig < pw.npw; ++ig)
    {
        const int isz = pw.ig2isz[ig];
        if (isz < 0 || isz / pw.nz >= pw.nst)
        {
            return false;
        }
        const int xy = pw.is2fftixy[isz / pw.nz];
        if (xy < 0 || xy >= pw.fftnxy)
        {
            return false;
        }
        int& slot = index[xy * pw.nz + isz % pw.nz];
        if (slot == -2)
        {
            return false;
        }
        source[ig] = slot;
        slot = -2;
    }
    return true;
}
} // namespace

bool module_charge::read_rhog(const std::string& filename,
                              const ModulePW::PW_Basis* pw_rhod,
                              const int nspin,
                              std::complex<double>** rhog,
                              const Parallel::ParaWorld& pw_world,
                              std::ostream* os_warning)
{
    const auto fail = [&](const std::string& reason)
    {
        warn(os_warning, pw_world, "module_charge::read_rhog", reason);
        return false;
    };
    const bool root = pw_world.rank() == 0;
    int channels = nspin;
    Parallel::bcast_int(channels, pw_world);
    int invalid = !pw_rhod || !rhog || channels != nspin || (nspin != 1 && nspin != 2 && nspin != 4)
                  || pw_rhod->nx <= 0 || pw_rhod->ny <= 0 || pw_rhod->nz <= 0;
    Parallel::reduce_max(invalid, pw_world);
    if (invalid)
    {
        return fail("invalid PW_Basis, rhog or nspin on one or more ranks");
    }

    std::ifstream in;
    int header[3] = {};
    int status = 0;
    if (root)
    {
        in.open(filename, std::ios::binary);
        if (!in)
        {
            status = 1;
        }
        else if (!read_density_header(in, header))
        {
            status = 2;
        }
    }
    Parallel::bcast_int(status, pw_world);
    if (status == 1)
    {
        return fail("Can't open file " + filename);
    }
    if (status == 2)
    {
        return fail("invalid density header or file length in " + filename);
    }
    Parallel::bcast_int(header, 3, pw_world);
    const int count = header[1];
    const int spins = header[2];
    if (count > pw_rhod->npwtot)
    {
        warn(os_warning, pw_world, "module_charge::read_rhog", "some planewaves in file are not used");
    }
    else if (count < pw_rhod->npwtot)
    {
        warn(os_warning, pw_world, "module_charge::read_rhog", "some planewaves in file are missing");
    }
    if (spins < nspin)
    {
        warn(os_warning, pw_world, "module_charge::read_rhog", "some spin channels in file are missing");
    }
    invalid = header[0] != pw_rhod->gamma_only;
    Parallel::reduce_max(invalid, pw_world);
    if (invalid)
    {
        return fail("gamma_only read from file is inconsistent with INPUT");
    }
    if (spins > nspin)
    {
        return fail("more spin channels in file than in INPUT");
    }

    std::vector<int> miller;
    std::vector<int> source;
    std::vector<std::complex<double>> values;
    std::vector<std::complex<double>> staged;
    try
    {
        miller.resize(3 * count);
        for (int is = 0; is < nspin; ++is)
        {
            if (pw_rhod->npw && !rhog[is])
            {
                invalid = 1;
            }
        }
    }
    catch (const std::exception&)
    {
        invalid = 1;
    }
    Parallel::reduce_max(invalid, pw_world);
    if (invalid)
    {
        return fail("invalid density buffer or Miller allocation failure");
    }
    bool ok = !root || read_record(in, miller.data(), 3 * count);
    Parallel::bcast_bool(ok, pw_world);
    if (!ok)
    {
        return fail("invalid Miller record in " + filename);
    }
    Parallel::bcast_int(miller.data(), 3 * count, pw_world);
    try
    {
        invalid = !map_miller(*pw_rhod, miller, source);
        if (!invalid)
        {
            values.resize(count);
            staged.resize(source.size() * nspin);
        }
    }
    catch (const std::exception&)
    {
        invalid = 1;
    }
    Parallel::reduce_max(invalid, pw_world);
    if (invalid)
    {
        return fail("invalid Miller mapping or density allocation failure");
    }
    int matched = std::any_of(source.begin(), source.end(), [](int i) { return i >= 0; });
    Parallel::reduce_max(matched, pw_world);
    if (!matched)
    {
        return fail("no common plane waves in " + filename);
    }

    // Publish only after every component, including its trailing marker,
    // has been checked. Keep zero-filled channels for legacy spin upgrades.
    for (int is = 0; is < spins; ++is)
    {
        if (root)
        {
            ok = read_record(in, values.data(), count);
            for (const auto& value : values)
            {
                if (!std::isfinite(value.real()) || !std::isfinite(value.imag()))
                {
                    ok = false;
                    break;
                }
            }
        }
        Parallel::bcast_bool(ok, pw_world);
        if (!ok)
        {
            return fail("invalid density record in " + filename);
        }
        Parallel::bcast_complex(values.data(), count, pw_world);
        const int target = (spins == 2 && nspin == 4 && is == 1) ? 3 : is;
        for (std::size_t ig = 0; ig < source.size(); ++ig)
        {
            if (source[ig] >= 0)
            {
                staged[target * source.size() + ig] = values[source[ig]];
            }
        }
    }
    if (!source.empty())
    {
        for (int is = 0; is < nspin; ++is)
        {
            std::copy_n(staged.data() + is * source.size(), source.size(), rhog[is]);
        }
    }
    return true;
}

bool module_charge::write_rhog(const std::string& fchg,
                          const bool gamma_only,
                          const ModulePW::PW_Basis* pw_rho,
                          const int nspin,
                          const ModuleBase::Matrix3& GT,
                          std::complex<double>** rhog,
                          const Parallel::ParaWorld& pw_world,
                          std::ostream* os_warning)
{
    // All participants agree on record dimensions before any gather.
    int dims[] = {pw_rho ? pw_rho->npwtot : 0, nspin, int(gamma_only)};
    Parallel::bcast_int(dims, 3, pw_world);
    int invalid = !pw_rho || !rhog || nspin != dims[1] || int(gamma_only) != dims[2]
               || (nspin != 1 && nspin != 2 && nspin != 4) || pw_rho->npwtot != dims[0]
               || dims[0] <= 0 || dims[0] > std::numeric_limits<int>::max()/3
               || pw_rho->npw < 0 || pw_rho->npw > dims[0] || (pw_rho->npw && !pw_rho->gdirect);
    if (!invalid && pw_rho->npw)
    {
        for (int spin = 0; spin < nspin; ++spin) { invalid |= !rhog[spin]; }
    }
    Parallel::reduce_max(invalid, pw_world);
    if (invalid)
    {
        warn(os_warning, pw_world, "module_charge::write_rhog", "Invalid buffers or inconsistent density layout");
        return false;
    }
    int gather = ModuleBase::cpu_scf_mode("on");
    Parallel::reduce_min(gather, pw_world);
    const int irank = pw_world.rank();
    const int nrank = pw_world.size();

    // write the header (by rank 0): gamma_only, ngm_g, nspin
    int size = 3;
    int ngm_g = pw_rho->npwtot;
    int gam = gamma_only;
    int nsp = nspin;

    std::ofstream ofs;
    std::ifstream previous;
    Parallel::barrier(pw_world);

    if (irank == 0)
    {
        if (gather)
        {
            previous.open(fchg, std::ios::binary);
            int header[3] = {};
            if (previous && read_density_header(previous, header)
                && header[1] == ngm_g && header[2] == nspin && header[0] == gam)
            {
                ofs.open(fchg, std::ios::in | std::ios::binary);
            }
        }
        if (!ofs.is_open())
        {
            if (previous.is_open()) { previous.close(); }
            ofs.open(fchg, std::ios::binary);
        }
    }
    bool opened = irank != 0 || bool(ofs);
    Parallel::bcast_bool(opened, pw_world);
    if (!opened)
    {
        warn(os_warning, pw_world, "module_charge::write_rhog", "File I/O failure: cannot open file " + fchg);
        return false;
    }
    if (irank == 0)
    {
        // Until all ranks finish, leave an invalid leading marker so a
        // partial update cannot pass a subsequent record check.
        int first = gather ? -size : size;
        ofs.write(reinterpret_cast<char*>(&first), sizeof(first));
        if (previous.is_open()) { ofs.flush(); }
        ofs.write(reinterpret_cast<char*>(&gam), sizeof(gam));
        ofs.write(reinterpret_cast<char*>(&ngm_g), sizeof(ngm_g));
        ofs.write(reinterpret_cast<char*>(&nsp), sizeof(nsp));
        ofs.write(reinterpret_cast<char*>(&size), sizeof(size));
        // write the lattice vectors
        std::vector<double> b = {GT.e11, GT.e12, GT.e13, GT.e21, GT.e22, GT.e23, GT.e31, GT.e32, GT.e33};
        size = 9;
        ofs.write(reinterpret_cast<char*>(&size), sizeof(size));
        for (int i = 0; i < 9; ++i)
        {
            ofs.write(reinterpret_cast<char*>(&b[i]), sizeof(b[i]));
        }
        ofs.write(reinterpret_cast<char*>(&size), sizeof(size));
        if (!gather) { ofs.close(); }
    }
    if (gather)
    {
        int skipped = 0;
        bool ok = gather_records(ofs, previous, skipped, *pw_rho, rhog, nspin, pw_world);
        if (irank == 0)
        {
            if (previous.is_open()) { previous.close(); }
            if (ok && ofs.flush())
            {
                const int valid = 3;
                ofs.seekp(0);
                ofs.write(reinterpret_cast<const char*>(&valid), sizeof(valid));
            }
            ofs.close();
            ok = ok && bool(ofs);
            if (ok)
            {
                std::printf("CPU_CHARGE gathered=1 ranks=%d npw=%d spin=%d reused_miller=%d\n",
                            nrank, ngm_g, nspin, skipped);
            }
        }
        Parallel::bcast_bool(ok, pw_world);
        if (!ok) { warn(os_warning, pw_world, "module_charge::write_rhog", "Incomplete records in " + fchg); }
        return ok;
    }
    Parallel::barrier(pw_world);

    // write the G-vectors in Miller indices
    size = 3 * ngm_g;
    if (irank == 0)
    {
        ofs.open(fchg, std::ios::binary | std::ios::app);
        ofs.write(reinterpret_cast<char*>(&size), sizeof(size));
        ofs.close();
    }
    Parallel::barrier(pw_world);

    for (int i = 0; i < nrank; ++i)
    {
        if (i == irank)
        {
            ofs.open(fchg, std::ios::binary | std::ios::app);
            for (int ig = 0; ig < pw_rho->npw; ++ig)
            {
                const ModuleBase::Vector3<double> g = pw_rho->gdirect[ig];
                std::vector<int> miller = {int(g.x), int(g.y), int(g.z)};
                ofs.write(reinterpret_cast<char*>(&miller[0]), sizeof(miller[0]));
                ofs.write(reinterpret_cast<char*>(&miller[1]), sizeof(miller[1]));
                ofs.write(reinterpret_cast<char*>(&miller[2]), sizeof(miller[2]));
            }
            ofs.close();
        }
        Parallel::barrier(pw_world);
    }

    if (irank == 0)
    {
        ofs.open(fchg, std::ios::binary | std::ios::app);
        ofs.write(reinterpret_cast<char*>(&size), sizeof(size));
        ofs.close();
    }
    Parallel::barrier(pw_world);

    // write the rho(G) values
    std::complex<double> sum_check;
    size = ngm_g;
    for (int ispin = 0; ispin < nspin; ++ispin)
    {
        if (irank == 0)
        {
            ofs.open(fchg, std::ios::binary | std::ios::app);
            ofs.write(reinterpret_cast<char*>(&size), sizeof(size));
            ofs.close();
        }
        Parallel::barrier(pw_world);

        for (int i = 0; i < nrank; ++i)
        {
            if (i == irank)
            {
                ofs.open(fchg, std::ios::binary | std::ios::app);
                sum_check = 0.0;
                for (int ig = 0; ig < pw_rho->npw; ++ig)
                {
                    sum_check += rhog[ispin][ig];
                    ofs.write(reinterpret_cast<char*>(&rhog[ispin][ig]), sizeof(rhog[ispin][ig]));
                }
                ofs.close();
            }
            Parallel::barrier(pw_world);
        }

        if (irank == 0)
        {
            ofs.open(fchg, std::ios::binary | std::ios::app);
            ofs.write(reinterpret_cast<char*>(&size), sizeof(size));
            ofs.close();
        }
        Parallel::barrier(pw_world);
    }
    return true;
}

// self-consistency test with the following python code
// import numpy as np

// with open("rhog_read.txt") as f:
//     read = f.readlines()

// with open("rhog_write.txt") as f:
//     write = f.readlines()

// # convert c++ stype complex number (a,b) to python complex
// def to_complex(s):
//     a, b = s.replace("(", "").replace(")", "").split(",")
//     return complex(float(a), float(b))

// read = [[to_complex(rhog) for rhog in spin.strip().split()] for spin in read]
// write = [[to_complex(rhog) for rhog in spin.strip().split()] for spin in write]

// diff = np.array(read) - np.array(write)
// print(np.max(np.abs(diff)))
// test system: integrated test 118_PW_CHG_BINARY
// yielding error 5.290000000000175e-11