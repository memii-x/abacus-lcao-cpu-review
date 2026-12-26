#pragma once
#include <cstddef>
#include <cstdio>
#include <memory>
#include <vector>

namespace ModulePW
{
class PW_Basis;
// One solver invocation owns the transfer buffers for its charge mesh.
// Other meshes and other pools never borrow this storage.
class StickScope
{
  public:
    explicit StickScope(const PW_Basis* basis) : owner(basis), previous_(slot())
    {
        slot() = owner ? this : nullptr;
    }
    ~StickScope()
    {
        slot() = previous_;
        if (owner)
        {
            std::printf("CPU_FFT_EXCHANGE shared=%d forward=%d backward=%d checks=%d mismatch=%d bytes=%zu\n",
                        int(storage && !unavailable), forward, backward, checks, mismatch, bytes);
        }
    }
    StickScope(const StickScope&) = delete;
    StickScope& operator=(const StickScope&) = delete;
    static StickScope* current() { return slot(); }

    // Two equal slots for each rank. A complete transfer of the other
    // slot, including its barrier, precedes any reuse.
    static std::size_t local_pitch(int max_sticks, int nz, std::size_t page)
    {
        const std::size_t bytes = (std::size_t(max_sticks)*nz+4)*16;
        return ((bytes + page-1)/page)*page;
    }

    const PW_Basis* owner;
    std::vector<int> shifts;
    int gathers = 0;
    int staged = 0;
    std::shared_ptr<void> storage;
    std::size_t bytes = 0;
    bool unavailable = false;
    int forward = 0;
    int backward = 0;
    int checks = 0;
    int mismatch = 0;

  private:
    static StickScope*& slot()
    {
        static thread_local StickScope* value = nullptr;
        return value;
    }
    StickScope* previous_;
};
}
