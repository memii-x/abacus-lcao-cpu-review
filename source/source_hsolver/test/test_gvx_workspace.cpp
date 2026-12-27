#include "../gvx_workspace.h"
#include <gtest/gtest.h>
#include <complex>

namespace
{
using ComplexWork = hsolver::GvxReorthogonalization<std::complex<double>>;
using RealWork = hsolver::GvxReorthogonalization<double>;

TEST(GvxWorkspace, SuccessfulRetryIsLocalToKAndScf)
{
    hsolver::GvxWorkspace hints;
    hints.reset(3);
    int* const slot = hints.for_k(2);
    ComplexWork attempt(slot);
    EXPECT_EQ(100 + 12 * 97, attempt.size(100, 97));
    attempt.grow({2, 19, 28, 51, 0, 0}, 97);
    EXPECT_EQ(100 + 23 * 97, attempt.size(100, 97));
    EXPECT_EQ(0, *slot);
    attempt.accept();

    // Re-query the base length, retaining only the additional columns.
    ComplexWork next(slot);
    EXPECT_EQ(350 + 23 * 97, next.size(350, 97));
    next.grow({4, 43}, 97);
    EXPECT_EQ(23, *slot);
    next.accept();
    EXPECT_EQ(39, *slot);
    EXPECT_EQ(0, *hints.for_k(0));
    EXPECT_EQ(0, *hints.for_k(1));
    hints.reset(3);
    EXPECT_EQ(0, *hints.for_k(2));
    hints.reset(1);
    EXPECT_EQ(nullptr, hints.for_k(2));
}

TEST(GvxWorkspace, OneShotAndRealDriver)
{
    hsolver::GvxWorkspace disabled;
    EXPECT_EQ(nullptr, disabled.for_k(0));
    RealWork first(nullptr);
    EXPECT_EQ(250, first.size(250, 64));
    first.grow({3, 8}, 64);
    EXPECT_EQ(250 + 5 * 64, first.size(250, 64));
    first.accept();
    RealWork second(nullptr);
    EXPECT_EQ(250, second.size(250, 64));

    int stored = 0;
    RealWork learned(&stored);
    learned.grow({1, 7}, 64);
    learned.accept();
    RealWork reused(&stored);
    EXPECT_EQ(300 + 6 * 64, reused.size(300, 64));
}

TEST(GvxWorkspace, NoProgressAndOverflowDoNotPublish)
{
    int saved = 19;
    ComplexWork trial(&saved);
    EXPECT_THROW(trial.grow({1, 20}, 50), std::runtime_error);
    EXPECT_THROW(trial.grow({0, 0}, 50), std::runtime_error);
    EXPECT_THROW(trial.grow({2, 51}, 50), std::runtime_error);
    EXPECT_THROW(trial.grow({8, 4}, 50), std::runtime_error);
    trial.grow({2, 34}, 50);
    const int limit = std::numeric_limits<int>::max();
    const double nan = std::numeric_limits<double>::quiet_NaN();
    EXPECT_THROW(trial.size(limit, 50), std::overflow_error);
    EXPECT_THROW(trial.size(10, limit), std::overflow_error);
    EXPECT_THROW(trial.size(nan, 50), std::overflow_error);
    EXPECT_EQ(19, saved);
}
} // namespace
