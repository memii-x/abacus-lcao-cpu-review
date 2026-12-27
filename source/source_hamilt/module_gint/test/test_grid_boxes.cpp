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
                for (const bool keep_fft : {false, true})
                {
                    const auto mode = ModuleGint::grid_policy(local, balance, true, true, fft, keep_fft);
                    EXPECT_EQ(local, mode.panels);
                    EXPECT_EQ(balance && fft && !keep_fft, mode.boxes);
                }
            }
        }
    }
    const auto gamma = ModuleGint::grid_policy(true, true, true, false, true, false);
    EXPECT_FALSE(gamma.panels);
    EXPECT_FALSE(gamma.boxes);
    const auto gpu = ModuleGint::grid_policy(true, true, false, true, true, false);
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

TEST(GridBoxes, SlightlyHeavierSlabBeatsPerfectButRemoteSplit)
{
    // Cutting x would halve the work exactly but move half the mesh.
    // Moving a single z plane is cheaper and still lowers the peak.
    std::vector<int> widths(80, 100);
    std::fill_n(widths.begin(), 3, 120);
    std::fill_n(widths.begin() + 40, 3, 120);
    const GridCuts cuts(2, 1, 40, widths);
    std::vector<GridBox> fft;
    std::vector<GridBox> grid;
    ASSERT_TRUE(cuts.plan(2, fft, grid));
    EXPECT_EQ(19, grid[0].hi[2]);
    EXPECT_EQ(19, grid[1].lo[2]);
    EXPECT_TRUE(cuts.worth_exchange(fft, grid));
    const std::vector<GridBox> remote = {{{0, 0, 0}, {1, 1, 40}}, {{1, 0, 0}, {2, 1, 40}}};
    EXPECT_FALSE(cuts.worth_exchange(fft, remote));
}

TEST(GridBoxes, TrimOnlyEmptyOuterPlanesOnEachAxis)
{
    std::vector<int> widths(6 * 5 * 8);
    for (int x = 1; x < 5; ++x)
    {
        for (int y = 2; y < 4; ++y)
        {
            widths[(x * 5 + y) * 8 + 2] = 32;
        }
    }
    const GridCuts cuts(6, 5, 8, widths);
    std::vector<GridBox> fft;
    std::vector<GridBox> grid;
    ASSERT_TRUE(cuts.plan(3, fft, grid));
    const GridBox support = {{1, 2, 2}, {5, 4, 3}};
    long long touched = 0;
    for (const auto& owner : grid)
    {
        EXPECT_EQ(owner.volume(), owner.overlap(support).volume());
        touched += owner.volume();
    }
    EXPECT_EQ(support.volume(), touched);
    EXPECT_EQ(6 * 5 * 8, fft[0].volume() + fft[1].volume() + fft[2].volume());
}

TEST(GridBoxes, LocalAndWireOffsetsMatchForUnequalStrides)
{
    const GridBox full = {{1, 3, 2}, {5, 8, 6}};
    for (int x = 0; x < 6; ++x)
    {
        for (int y = 1; y < 9; ++y)
        {
            for (int z = 0; z < 7; ++z)
            {
                const GridBox part = {{x, y, z}, {x + 3, y + 6, z + 5}};
                std::vector<int> source;
                std::vector<int> target;
                full.local_rows(part, [&](int a, int b, int n) {
                    for (int j = 0; j < n; ++j)
                    {
                        source.push_back(a + j);
                        target.push_back(b + j);
                    }
                });
                std::size_t i = 0;
                for (int u = 1; u < 5; ++u)
                {
                    for (int v = 3; v < 8; ++v)
                    {
                        for (int w = 2; w < 6; ++w)
                        {
                            if (u < x || u >= x + 3 || v < y || v >= y + 6 || w < z || w >= z + 5)
                            {
                                continue;
                            }
                            ASSERT_LT(i, source.size());
                            EXPECT_EQ((u - 1) * 20 + (v - 3) * 4 + w - 2, source[i]);
                            EXPECT_EQ((u - x) * 30 + (v - y) * 5 + w - z, target[i]);
                            ++i;
                        }
                    }
                }
                ASSERT_EQ(i, source.size());
                const bool contiguous = i && source.back() - source.front() + 1 == static_cast<int>(i);
                const int start = contiguous ? source.front() : -1;
                EXPECT_EQ(start, full.contiguous_offset(part));
                part.rows(full, [&](int offset, int wire, int n) {
                    for (int j = 0; j < n; ++j) { EXPECT_EQ(target.at(wire + j), offset + j); }
                });
            }
        }
    }
}

TEST(GridBoxes, SparseLinkUsesTheSameOrderAtBothEnds)
{
    const int scale[] = {2, 3, 2};
    const GridBox fft = {{0, 0, 4}, {10, 12, 20}};
    const GridBox grid = {{2, 3, 0}, {8, 9, 16}};
    std::vector<int> widths(5 * 4 * 10, 0);
    for (int mode = 0; mode < 3; ++mode)
    {
        for (int i = 0; i < static_cast<int>(widths.size()); ++i)
        {
            if (mode == 1 && i % 5 == 2) { widths[i] = 1; }
            if (mode == 2) { widths[i] = 64; }
        }
        const ModuleGint::GridLink send(fft, grid, widths, 4, 10, scale);
        const ModuleGint::GridLink receive(grid, fft, widths, 4, 10, scale);
        ASSERT_EQ(send.count(), receive.count());
        std::vector<int> wire(send.count(), -1);
        std::vector<int> mapped(grid.volume(), -1);
        send.rows(fft, grid, [&](int start, int pos, int n) {
            for (int i = 0; i < n; ++i) { wire.at(pos + i) = start + i; }
        });
        receive.rows(grid, fft, [&](int start, int pos, int n) {
            for (int i = 0; i < n; ++i) { mapped.at(start + i) = wire.at(pos + i); }
        });
        int occupied = 0;
        for (int x = 2; x < 8; ++x)
        {
            for (int y = 3; y < 9; ++y)
            {
                for (int z = 0; z < 16; ++z)
                {
                    const int block = (x / 2 * 4 + y / 3) * 10 + z / 2;
                    const bool used = z >= 4 && widths[block] != 0;
                    const int expected = used ? (x * 12 + y) * 16 + z - 4 : -1;
                    EXPECT_EQ(expected, mapped.at((x - 2) * 96 + (y - 3) * 16 + z));
                    occupied += used;
                }
            }
        }
        EXPECT_EQ(occupied, send.count());
    }
}

TEST(GridBoxes, BoundaryPlaneHasOneOwnerPerColumn)
{
    for (int ranks = 2; ranks <= 7; ++ranks)
    {
        const int nx = 15;
        const int ny = 11;
        const int nz = ranks * 3 + 1;
        const std::vector<int> widths(nx * ny * nz, 128);
        const GridCuts cuts(nx, ny, nz, widths);
        std::vector<GridBox> fft;
        std::vector<GridBox> grid;
        std::vector<int> ends;
        cuts.plan(ranks, fft, grid);
        ASSERT_TRUE(cuts.split_boundary(fft, grid, ends));
        ASSERT_EQ(0, ends.front());
        ASSERT_EQ(nx * nz, ends.back());
        std::vector<int> owners(nx * nz, 0);
        for (int r = 0; r < ranks; ++r)
        {
            EXPECT_LT(ends[r], ends[r + 1]);
            EXPECT_LT(ends[r + 1] - ends[r], 4 * nx);
            for (int z = grid[r].lo[2]; z < grid[r].hi[2]; ++z)
            {
                for (int x = 0; x < nx; ++x)
                {
                    const int col = z * nx + x;
                    if (col >= ends[r] && col < ends[r + 1]) { ++owners[col]; }
                }
            }
        }
        for (const auto n : owners) { EXPECT_EQ(1, n); }
    }
}

TEST(GridBoxes, BoundaryPlaneRejectsEmptyOrCheapColumns)
{
    std::vector<GridBox> fft;
    std::vector<GridBox> grid;
    std::vector<int> ends;
    std::vector<int> widths(9 * 7 * 5, 1);
    const GridCuts cheap(9, 7, 5, widths);
    EXPECT_FALSE(cheap.plan(2, fft, grid));
    EXPECT_FALSE(cheap.split_boundary(fft, grid, ends));
    std::fill(widths.begin(), widths.end(), 0);
    widths[1] = 128;
    const GridCuts single(9, 7, 5, widths);
    EXPECT_FALSE(single.plan(2, fft, grid));
    EXPECT_FALSE(single.split_boundary(fft, grid, ends));
}

TEST(GridBoxes, NoGainKeepsOriginalOwners)
{
    std::vector<int> widths(2 * 3 * 4, 64);
    const GridCuts cuts(2, 3, 4, widths);
    std::vector<GridBox> fft;
    std::vector<GridBox> grid;
    EXPECT_FALSE(cuts.plan(2, fft, grid));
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

TEST(GridBoxes, WholeBoundaryAndRectanglesShareOneCandidate)
{
    const int nx = 4;
    const int ny = 2;
    const int nz = 8;
    std::vector<int> widths(nx * ny * nz, 0);
    for (int i = 0; i < nx * ny; ++i)
    {
        widths[nz * i + 1] = 128;
        widths[nz * i + 2] = 128;
    }
    GridCuts cuts(nx, ny, nz, widths);
    std::vector<GridBox> fft;
    ModuleGint::GridPartition rect;
    ModuleGint::GridPartition columns;
    cuts.propose(2, fft, rect, columns);
    ASSERT_EQ(2, fft.size());
    ASSERT_EQ(2, rect.boxes.size());
    EXPECT_EQ(8, fft[1].hi[2]);
    EXPECT_GE(rect.boxes[0].lo[2], 1);

    // A full z cut can coincide with the closest whole-column cut.
    std::vector<int> dense(nx * ny * nz, 48);
    for (int i = 0; i < nx * ny; ++i) { dense[nz * i] = 80; }
    GridCuts(nx, ny, nz, dense).propose(2, fft, rect, columns);
    ASSERT_EQ(2, rect.boxes.size());
    EXPECT_EQ(3, rect.boxes[0].hi[2]);
    EXPECT_TRUE(columns.boxes.empty());
    EXPECT_TRUE(columns.columns.empty());
    // Reusing scratch for an ineligible rank count must not expose stale slabs.
    GridCuts(nx, ny, nz, dense).propose(nz + 1, fft, rect, columns);
    EXPECT_TRUE(fft.empty());
    EXPECT_TRUE(rect.boxes.empty());
    EXPECT_TRUE(columns.boxes.empty());
    EXPECT_TRUE(columns.columns.empty());
    GridCuts(nx, ny, nz, std::vector<int>(nx * ny * nz, 0)).propose(3, fft, rect, columns);
    EXPECT_TRUE(rect.boxes.empty());
    EXPECT_TRUE(columns.columns.empty());
    EXPECT_TRUE(columns.boxes.empty());
}

} // namespace
