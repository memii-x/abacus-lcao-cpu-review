#include "../spatial_tiles.h"
#include <gtest/gtest.h>

TEST(SpatialTiles, StableAxisPermutations)
{
    using namespace pw::spatial;
    const Shape mesh = {{60, 60, 60}};
    const double spacing = 0.015020910253720062;
    const std::array<double, 3> scales = {{spacing, spacing, spacing}};
    for (const Shape& initial : {Shape{{5,3,3}}, Shape{{3,5,3}}, Shape{{3,3,5}}})
    {
        EXPECT_EQ(initial, choose(mesh, initial, 4, scales));
    }
    for (double scale : {1.e-15, 1., 1.e12})
    {
        EXPECT_FALSE(improves(std::nextafter(scale, 0.), scale));
        EXPECT_TRUE(improves(scale * 0.99, scale));
    }
    EXPECT_FALSE(improves(std::numeric_limits<double>::quiet_NaN(), 1.));
}

TEST(SpatialTiles, RetainRealSavingsAndHandleEmptySlabs)
{
    using namespace pw::spatial;
    const Shape mesh = {{48, 48, 36}};
    const Shape original = {{2, 2, 2}};
    const std::array<double, 3> scale = {{0.01,0.02,0.03}};
    const auto selected = choose(mesh, original, 4, scale);
    EXPECT_LT(cost(selected, 36, 4, scale), cost(original, 36, 4, scale));
    const Shape deep = {{4, 3, 6}};
    EXPECT_EQ((Shape{{4,3,4}}), choose(mesh, deep, 8, scale));
    EXPECT_EQ(deep, choose(mesh, deep, 0, scale));
}
