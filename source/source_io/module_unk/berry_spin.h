#pragma once
#include <vector>

namespace berry_local
{
// arg(det(up) det(down)) modulo 2 pi. An empty channel has phase zero.
inline void combine_spins(std::vector<double>& angles)
{
    const auto half = angles.size() / 2;
    for (std::size_t i = 0; i < half; ++i) { angles[i] += angles[i+half]; }
    angles.resize(half);
}
} // namespace berry_local
