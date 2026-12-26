#include "../force_phases.h"
#include "../force_cc_threads.h"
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

TEST(ForcePhases, RoundoffScalesWithProductsAndRejectsInvalidInput)
{
    using Check = ModulePW::ForcePhases;
    const double inf = std::numeric_limits<double>::infinity();
    const double nan = std::numeric_limits<double>::quiet_NaN();
    EXPECT_TRUE(Check::valid_index(-7., 7));
    EXPECT_FALSE(Check::valid_index(7.1, 8));
    EXPECT_FALSE(Check::valid_index(-8., 7));
    EXPECT_FALSE(Check::valid_index(nan, 7));
    EXPECT_FALSE(Check::valid_index(inf, 7));
    EXPECT_FALSE(Check::matches_component(nan, 0., 0., 0.));
    EXPECT_FALSE(Check::matches_component(1., 0., 0., inf));
    EXPECT_FALSE(Check::matches_component(0., 0., 0., 1.e-30));
    for (double s : {1.e-20, 1., 1.e20})
    {
        EXPECT_TRUE(Check::matches_component(s, -s, 0., 2.e-16*s));
        EXPECT_TRUE(Check::matches_component(s, s, s, std::nextafter(3*s, 0.)));
        EXPECT_FALSE(Check::matches_component(s, -s, 0., 1.e-10*s));
        EXPECT_FALSE(Check::matches_component(s, s, s, -3*s));
    }
}

TEST(ForcePhases, ScanCostDependsOnLocalWork)
{
    using Check = ModulePW::ForcePhases;
    EXPECT_FALSE(Check::worthwhile(32, 32, true, 0, 12, 12, 200));
    EXPECT_FALSE(Check::worthwhile(3, 0, false, 50, 12, 12, 200));
    EXPECT_TRUE(Check::worthwhile(3, 0, false, 10000, 12, 12, 200));
    EXPECT_FALSE(Check::worthwhile(1, 0, false, 100, 24, 24, 24));
    EXPECT_TRUE(Check::worthwhile(1, 1, true, 100, 24, 24, 24));
}

TEST(CoreForce, BoundTeamByIndependentRows)
{
    using ModulePW::core_force_threads;
    EXPECT_EQ(1, core_force_threads(0, 8, true));
    EXPECT_EQ(1, core_force_threads(1, 8, true));
    EXPECT_EQ(3, core_force_threads(3, 8, true));
    EXPECT_EQ(4, core_force_threads(10, 4, true));
    EXPECT_EQ(1, core_force_threads(5, 8, false));
    EXPECT_EQ(1, core_force_threads(5, 1, true));
}
