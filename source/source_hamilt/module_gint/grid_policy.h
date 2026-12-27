#pragma once

namespace ModuleGint
{
// A decision about where the grid lives is independent of how a given
// real orbital block is contracted. Both are opt-in; the original layout
// still serves every reader if there is no profitable cut.
struct GridPolicy
{
    bool panels;
    bool boxes;
};

inline GridPolicy grid_policy(bool local_requested, bool boxes_requested,
                              bool cpu_grid, bool full_images, bool owns_fft_slab, bool keep_fft_owners)
{
    // The current cache addresses individual periodic images. A Gamma-only
    // container has already folded those images into one matrix.
    return {cpu_grid && full_images && local_requested,
            cpu_grid && full_images && boxes_requested && owns_fft_slab && !keep_fft_owners};
}
} // namespace ModuleGint
