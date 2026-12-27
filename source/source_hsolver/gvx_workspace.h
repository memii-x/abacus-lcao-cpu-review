#ifndef HSOLVER_GVX_WORKSPACE_H
#define HSOLVER_GVX_WORKSPACE_H

#include <limits>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

namespace hsolver
{
// One SCF calculation. Each k/spin index learns only an extra column count,
// never a rank-local buffer length, a matrix or a BLACS context.
class GvxWorkspace
{
  public:
    void reset(int nk)
    {
        columns_.assign(nk, 0);
    }

    int* for_k(int ik)
    {
        // An untracked index can always fall back to a fresh query.
        return static_cast<std::size_t>(ik) < columns_.size() ? &columns_[ik] : nullptr;
    }

  private:
    std::vector<int> columns_;
};

// Storage queried from ScaLAPACK excludes the extra real columns used
// for reorthogonalization. Publish an increased estimate only on success.
template <typename T>
class GvxReorthogonalization
{
  public:
    explicit GvxReorthogonalization(int* saved) : saved_(saved)
    {
        if (saved_ && *saved_ > columns_)
        {
            columns_ = *saved_;
        }
    }

    int size(double queried, int n) const
    {
        const long long extra = static_cast<long long>(n) * columns_;
        const long long limit = std::numeric_limits<int>::max();
        if (n < 0 || !(queried >= 0 && queried <= limit - extra))
        {
            throw std::overflow_error("ScaLAPACK reorthogonalization workspace exceeds the integer range");
        }
        return static_cast<int>(queried) + static_cast<int>(extra);
    }

    void grow(const std::vector<int>& clusters, int n)
    {
        // ICLUSTR contains inclusive, one-based bounds. A cluster of
        // size m needs (m - 1) * n additional real elements.
        int needed = 0;
        for (std::size_t i = 0; i + 1 < clusters.size() && clusters[i] != 0; i += 2)
        {
            const int first = clusters[i];
            const int last = clusters[i + 1];
            if (first < 1 || last < first || last > n)
            {
                throw std::runtime_error("Invalid ScaLAPACK cluster bounds");
            }
            if (last - first > needed)
            {
                needed = last - first;
            }
        }
        if (needed <= columns_)
        {
            throw std::runtime_error("ScaLAPACK INFO=2 without workspace growth, need "
                                     + std::to_string(needed) + ", reserved " + std::to_string(columns_));
        }
        columns_ = needed;
    }

    void accept() const
    {
        if (saved_)
        {
            *saved_ = columns_;
        }
    }

  private:
    // Preserve the original first-call allocation for both GVX drivers.
    int columns_ = std::is_same<T, double>::value ? 0 : 12;
    int* saved_;
};
} // namespace hsolver
#endif
