#pragma once

#include <cstdlib>
#include <cstring>

namespace ModuleBase
{
// Set before starting the process. The same mode is required on all ranks.
inline bool cpu_scf_mode(const char* name)
{
    const char* mode = std::getenv("ABACUS_CPU_SCF");
    return mode && std::strcmp(mode, name) == 0;
}

inline bool cpu_grid_requested()
{
    static const bool enabled = cpu_scf_mode("on") || cpu_scf_mode("local") || cpu_scf_mode("boxes");
    return enabled;
}
} // namespace ModuleBase
