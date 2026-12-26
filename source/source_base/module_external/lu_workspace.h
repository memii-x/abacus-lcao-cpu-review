#pragma once
#include <cstddef>

namespace ModuleBase
{
// P?GETRF requires LOCr(M)+MB pivot indices. Local matrix elements
// (particularly when owning no columns) are not a bound on this workspace.
inline std::size_t lu_pivots(int rows, int block_rows)
{
    return static_cast<std::size_t>(rows) + block_rows;
}

inline std::size_t lu_storage(std::size_t local_elements)
{
    return local_elements == 0 ? 1 : local_elements;
}
} // namespace ModuleBase
