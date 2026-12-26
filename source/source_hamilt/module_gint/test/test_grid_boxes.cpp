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

namespace
{
using ModuleGint::GridBox;
using ModuleGint::GridCuts;

TEST(GridBoxes, SamePeakSavingsDifferentTraffic)
{
    std::vector<int> widths(40, 100);
    std::fill_n(widths.begin(), 3, 120);
    const GridCuts cuts(1, 1, 40, widths);
    std::vector<GridBox> old_boxes;
    for (int r = 0; r < 4; ++r)
    {
        old_boxes.push_back({{0, 0, 10*r}, {1, 1, 10*r+10}});
    }
    auto grid = old_boxes;
    grid[0].hi[2] = grid[1].lo[2] = 9;
    EXPECT_TRUE(cuts.worth_exchange(old_boxes, grid));
    std::swap(grid[0], grid[1]);
    EXPECT_FALSE(cuts.worth_exchange(old_boxes, grid));
    EXPECT_FALSE(cuts.worth_exchange(old_boxes, old_boxes));
}

TEST(GridBoxes, CopyFloorAndVacuumRecovery)
{
    const std::vector<GridBox> fft = {{{0, 0, 0}, {1, 1, 4}}, {{0, 0, 4}, {1, 1, 8}}};
    const std::vector<GridBox> grid = {{{0, 0, 0}, {1, 1, 2}}, {{0, 0, 2}, {1, 1, 4}}};
    std::vector<int> widths = {1, 1, 1, 1, 0, 0, 0, 0};
    EXPECT_FALSE(GridCuts(1, 1, 8, widths).worth_exchange(fft, grid));
    std::fill_n(widths.begin(), 4, 20);
    EXPECT_TRUE(GridCuts(1, 1, 8, widths).worth_exchange(fft, grid));
}

} // namespace
