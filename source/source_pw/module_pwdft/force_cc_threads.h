#ifndef MODULE_PW_FORCE_CC_THREADS_H
#define MODULE_PW_FORCE_CC_THREADS_H

namespace ModulePW
{
// A worker owns an entire force row and sums its G vectors in order.
inline int core_force_threads(int rows, int capacity, bool parallel)
{
    if (!parallel || rows < 2 || capacity < 2) { return 1; }
    return rows < capacity ? rows : capacity;
}
} // namespace ModulePW
#endif
