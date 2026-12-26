#include "../grid_policy.h"
#include "../grid_boxes.h"
#include <gtest/gtest.h>

TEST(GridBoxes, VacuumAndUnevenPartitions)
{
    const int nz = 13;
    const int nxy = 8 * 9;
    std::vector<int> widths(nxy * nz);
    for (int i = 0; i < nxy; ++i)
    {
        widths[i * nz + 4] = 13;
        widths[i * nz + 5] = 13;
    }
    ModuleGint::GridCuts cuts(8, 9, nz, widths);
    for (const int size : {2, 3, 4, 5, 6, 7, 8})
    {
        std::vector<ModuleGint::GridBox> source;
        std::vector<ModuleGint::GridBox> target;
        ASSERT_TRUE(cuts.plan(size, source, target)) << size;
        ASSERT_EQ(target.size(), size);
        int volume = 0;
        for (int i = 0; i < size; ++i)
        {
            EXPECT_GT(target[i].volume(), 0);
            EXPECT_GE(target[i].lo[2], 4);
            EXPECT_LE(target[i].hi[2], 6);
            volume += target[i].volume();
            for (int j = 0; j < i; ++j)
            {
                EXPECT_EQ(0, target[i].overlap(target[j]).volume());
            }
        }
        EXPECT_EQ(2 * nxy, volume);
    }
}

TEST(GridPolicy, CacheDoesNotRequireGridRedistribution)
{
    for (const bool local : {false, true})
    {
        for (const bool balance : {false, true})
        {
            for (const bool fft : {false, true})
            {
                const auto mode = ModuleGint::grid_policy(local, balance, true, true, fft);
                EXPECT_EQ(local, mode.panels);
                EXPECT_EQ(balance && fft, mode.boxes);
            }
        }
    }
    const auto gamma = ModuleGint::grid_policy(true, true, true, false, true);
    EXPECT_FALSE(gamma.panels);
    EXPECT_FALSE(gamma.boxes);
    const auto gpu = ModuleGint::grid_policy(true, true, false, true, true);
    EXPECT_FALSE(gpu.panels);
    EXPECT_FALSE(gpu.boxes);
}
