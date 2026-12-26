#include "../grid_cost.h"
#include <gtest/gtest.h>
#include <limits>

namespace
{
using ModuleGint::GridCost;
using ModuleGint::GridLoad;
using ModuleGint::GridSpans;

TEST(GridCost, IntersectingRowsAndFullSelfTerm)
{
    GridSpans span(6);
    GridLoad load;
    span.add(3, 0, 4);
    span.add(2, 2, 6);
    span.finish(load);
    EXPECT_DOUBLE_EQ(2*(9+25+4) + 2*(9+4) + 2*5*6, load.products);
    EXPECT_DOUBLE_EQ(6, load.calls);
    span.finish(load);
    EXPECT_DOUBLE_EQ(6, load.calls);
    span.add(2, 0, 6);
    span.finish(load);
    EXPECT_DOUBLE_EQ(2*(9+25+4) + 2*(9+4) + 2*5*6 + 6*4 + 2*2*6, load.products);
    EXPECT_DOUBLE_EQ(8, load.calls);
}

GridCost example(double busy, double busy_calls, double elements, double wire, int workers)
{
    GridLoad a;
    a.products = busy;
    a.calls = busy_calls;
    a.elements = elements;
    a.wire = wire;
    a.peers = wire > 0;
    GridLoad b = a;
    b.products = 1000000 - a.products;
    b.calls = 1000 - a.calls;
    b.elements = 100;
    GridCost result;
    result.add(a, 2, workers);
    result.add(b, 2, workers);
    return result;
}

TEST(GridCost, CompareAgainstNativeEvenWhenThePeakFalls)
{
    const GridCost native = example(600000, 600, 100, 0, 2);
    EXPECT_DOUBLE_EQ(0, native.difference(native));
    EXPECT_LT(example(500000, 500, 100, 100, 2).difference(native), 0);
    EXPECT_GT(example(500000, 500, 1100, 100, 2).difference(native), 0);
    EXPECT_GT(example(500000, 500, 100, 30000, 2).difference(native), 0);
    EXPECT_GT(example(500000, 610, 100, 100, 2).difference(native), 0);
}

TEST(GridCost, SameShapesDifferentSerialPressure)
{
    EXPECT_LT(example(500000, 500, 100, 15000, 1).difference(example(600000, 600, 100, 0, 1)), 0);
    EXPECT_GT(example(500000, 500, 100, 15000, 4).difference(example(600000, 600, 100, 0, 4)), 0);
}

TEST(GridCost, EmptyOwnersAndInvalidEstimates)
{
    GridCost native;
    GridLoad empty;
    native.add(empty, 3, 2);
    GridCost bad;
    bad.matrix = std::numeric_limits<double>::quiet_NaN();
    EXPECT_FALSE(bad.difference(native) < 0);
    EXPECT_DOUBLE_EQ(0, native.difference(native));
    GridLoad data;
    data.products = 6000;
    data.calls = 60;
    native.add(data, 3, 2);
    native.add(empty, 3, 2);
    GridCost spread;
    data.products /= 3;
    data.calls /= 3;
    for (int r = 0; r < 3; ++r) { spread.add(data, 3, 2); }
    EXPECT_LT(spread.difference(native), 0);
}
} // namespace
