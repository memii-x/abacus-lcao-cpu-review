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
    result.add(a, 2, workers, false);
    result.add(b, 2, workers, false);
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

TEST(GridCost, MeetingTheFlopTargetDoesNotPayForReplicatedStorage)
{
    GridLoad owner;
    owner.products = 900000;
    owner.calls = 900;
    owner.orbitals = 9000;
    GridLoad other;
    other.products = 100000;
    other.calls = 100;
    other.orbitals = 7000;
    GridCost native;
    native.add(owner, 2, 2, false);
    native.add(other, 2, 2, false);
    GridLoad balanced;
    balanced.products = 500000;
    balanced.calls = 500;
    balanced.orbitals = 8000;
    balanced.copies = 500;
    GridCost small;
    small.add(balanced, 2, 2, false);
    small.add(balanced, 2, 2, false);
    EXPECT_LT(small.difference(native), 0);
    balanced.elements = 600;
    GridCost larger;
    larger.add(balanced, 2, 2, false);
    larger.add(balanced, 2, 2, false);
    EXPECT_GT(larger.difference(native), 0);
}

TEST(GridCost, SpinorUsesOneMapForFourFields)
{
    GridLoad owner;
    owner.elements = 200;
    owner.indices = 8;
    GridCost spinor;
    spinor.add(owner, 2, 1, true);
    owner.elements *= 2;
    owner.indices /= 4;
    GridCost same_traffic;
    same_traffic.add(owner, 2, 1, false);
    EXPECT_DOUBLE_EQ(same_traffic.matrix, spinor.matrix);
    EXPECT_DOUBLE_EQ(200, spinor.total_elements);
}

TEST(GridCost, AggregatePressureAtEqualPeakTraffic)
{
    GridLoad owner;
    owner.orbitals = 30000;
    owner.products = 900000;
    owner.calls = 900;
    GridLoad mostly_local = owner;
    GridLoad remote = owner;
    remote.wire = 4096;
    remote.peers = 1;
    GridCost few;
    GridCost many;
    for (int i = 0; i < 4; ++i)
    {
        few.add(i < 2 ? remote : mostly_local, 4, 2, false);
        many.add(remote, 4, 2, false);
    }
    EXPECT_DOUBLE_EQ(few.exchange, many.exchange);
    EXPECT_GT(many.streaming, few.streaming);
    EXPECT_GT(many.difference(few), 0);
}

TEST(GridCost, EmptyOwnersAndInvalidEstimates)
{
    GridCost native;
    GridLoad empty;
    native.add(empty, 3, 2, false);
    GridCost bad;
    bad.matrix = std::numeric_limits<double>::quiet_NaN();
    EXPECT_FALSE(bad.difference(native) < 0);
    EXPECT_DOUBLE_EQ(0, native.difference(native));
    GridLoad data;
    data.products = 6000;
    data.calls = 60;
    native.add(data, 3, 2, false);
    native.add(empty, 3, 2, false);
    GridCost spread;
    data.products /= 3;
    data.calls /= 3;
    for (int r = 0; r < 3; ++r) { spread.add(data, 3, 2, false); }
    EXPECT_LT(spread.difference(native), 0);
}
} // namespace
