// The enclosure property of the interval tier: undefined operands stay undefined,
// constants cover the numbers they stand for, and a box encloses the function.

#include "../generated/pbe_energy.hpp"
#include "../generated/spin_pbe_correlation.hpp"
#include "excgrid/interval/interval.hpp"
#include "excgrid/interval/taylor1.hpp"
#include "excgrid/xc_spin_remainder.hpp"

#include <cmath>
#include <gtest/gtest.h>
#include <limits>
#include <string_view>

namespace {

using excgrid::numeric::Interval;
using excgrid::numeric::Taylor1;

TEST(IntervalEnclosure, AnUndefinedOperandStaysUndefined) {
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double inf = std::numeric_limits<double>::infinity();
    const Interval undefined(nan, nan);

    EXPECT_TRUE((undefined * Interval(0.0)).IsNaN());
    EXPECT_TRUE((Interval(0.0) * undefined).IsNaN());
    EXPECT_TRUE((undefined * Interval(1.0, 2.0)).IsNaN());
    EXPECT_FALSE(undefined.IsFinite());

    // Zero times an unbounded range is zero: every member of the range is finite.
    const Interval product = Interval(0.0) * Interval(-inf, inf);
    EXPECT_FALSE(product.IsNaN());
    EXPECT_LE(product.lo, 0.0);
    EXPECT_GE(product.hi, 0.0);
}

TEST(IntervalEnclosure, ARationalExponentIsEnclosed) {
    for (const int denominator : {3, 6, 7})
    {
        for (int numerator = -20; numerator <= 20; ++numerator)
        {
            const Interval quotient =
                excgrid::numeric::detail::RationalExponent(numerator, denominator);

            // The residual of the rounded quotient is exact in fused arithmetic.
            EXPECT_LE(std::fma(quotient.lo, denominator, -numerator), 0.0)
                << numerator << '/' << denominator;
            EXPECT_GE(std::fma(quotient.hi, denominator, -numerator), 0.0)
                << numerator << '/' << denominator;
        }
    }
}

TEST(IntervalEnclosure, APbeCorrelationBoxEnclosesItsPoints) {
    struct Box {
        double rhoLow;
        double rhoHigh;
        double sigmaLow;
        double sigmaHigh;
    };

    constexpr Box boxes[] = {{0.2, 0.4, 0.0, 0.5},
                             {1e-3, 1e-1, 0.0, 1.0},
                             {1e-6, 1e-5, 1e-12, 1e-8},
                             {1e-8, 1e-2, 0.0, 1e4},
                             {1.0, 200.0, 0.0, 1e6}};
    constexpr int steps = 8;

    for (const Box& box : boxes)
    {
        const Interval value = excgrid::generated::PbeCorrelationEnergy(
            Interval(box.rhoLow, box.rhoHigh), Interval(box.sigmaLow, box.sigmaHigh));
        ASSERT_FALSE(value.IsNaN());

        for (int i = 0; i <= steps; ++i)
        {
            for (int j = 0; j <= steps; ++j)
            {
                const double rho = box.rhoLow + (box.rhoHigh - box.rhoLow) * i / steps;
                const double sigma = box.sigmaLow + (box.sigmaHigh - box.sigmaLow) * j / steps;
                const double energy = excgrid::generated::PbeCorrelationEnergy(rho, sigma);
                const double rounding = 1e-12 * std::abs(energy);

                EXPECT_LE(value.lo, energy + rounding) << rho << ' ' << sigma;
                EXPECT_GE(value.hi, energy - rounding) << rho << ' ' << sigma;
            }
        }
    }
}

// Both ends of the spin-polarised bound, against remainders large enough to be
// computed as a difference in double precision.
TEST(IntervalEnclosure, TheSpinRemainderLiesBetweenItsBounds) {
    using Jet = Taylor1<double, 2>;
    using excgrid::generated::PbeCorrelationEnergySpin;

    const double rhoA = 0.3;
    const double rhoB = 0.2;
    const double gradient = 0.4;
    const excgrid::SpinRemainderDirection direction{
        0.006, 0.006, 0.004, 0.004, 0.003, 0.003, gradient};
    const auto bound = excgrid::XcSpinRemainderLowerBound(
        "pbe_c", rhoA, rhoB, gradient * gradient, direction, excgrid::SpinEdgeGuard{1, 1, 0, 0, 0});
    ASSERT_TRUE(bound.has_value());
    ASSERT_EQ(bound->route, excgrid::kRemainderRoutePathJet);

    bool positive = false;

    for (const double changeA : {-0.006, 0.0, 0.006})
    {
        for (const double changeB : {-0.004, 0.0, 0.004})
        {
            for (const double changeGradient : {-0.006, 0.0, 0.006})
            {
                const Jet t = Jet::Variable(0.0);
                const Jet slope = Jet(gradient) + t * Jet(changeGradient);
                const Jet path = PbeCorrelationEnergySpin(
                    Jet(rhoA) + t * Jet(changeA), Jet(rhoB) + t * Jet(changeB), slope * slope);
                const double endGradient = gradient + changeGradient;
                const double end = PbeCorrelationEnergySpin(
                    rhoA + changeA, rhoB + changeB, endGradient * endGradient);
                const double remainder = end - path.c[0] - path.c[1] - path.c[2];

                EXPECT_LE(bound->lower, remainder + 1e-14);
                EXPECT_GE(bound->upper, remainder - 1e-14);
                positive = positive || remainder > 1e-10;
            }
        }
    }

    EXPECT_TRUE(positive) << "no remainder tests the upper bound";
}

} // namespace
