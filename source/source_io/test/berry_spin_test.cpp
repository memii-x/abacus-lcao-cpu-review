#include "source_io/module_unk/berry_spin.h"
#include <gtest/gtest.h>
#include <cmath>

TEST(BerrySpin, OppositeAndEmptyChannels)
{
    const double pi = std::acos(-1.);
    std::vector<double> phases{0., pi, 0.25, -0.5, pi, 0., 0., -0.25};
    berry_local::combine_spins(phases);
    ASSERT_EQ(4u, phases.size());
    EXPECT_DOUBLE_EQ(-1., std::cos(phases[0]));
    EXPECT_DOUBLE_EQ(-1., std::cos(phases[1]));
    EXPECT_DOUBLE_EQ(0.25, phases[2]);
    EXPECT_DOUBLE_EQ(-0.75, phases[3]);
}
