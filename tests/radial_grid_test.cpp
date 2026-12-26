
#include "excgrid/grid.hpp"

#include <cmath>
#include <limits>
#include <numbers>
#include <gtest/gtest.h>

namespace {

TEST(RadialGridTest, MappingShape) {
    // r_i = alpha (q_i / (1 - q_i))^m with q_i = i / (N + 1).
    auto grid = excgrid::RadialGrid::Create(50, 0.5, 2);

    ASSERT_TRUE(grid.has_value());
    EXPECT_EQ(grid->Size(), 50);
    EXPECT_NEAR(grid->Points()[49], 0.5 * 50.0 * 50.0, 1e-12 * 1250.0);
    EXPECT_GT(grid->Points()[1], grid->Points()[0]);

    for (std::size_t i = 0; i < grid->Size(); ++i)
    {
        EXPECT_GT(grid->Points()[i], 0.0);
        EXPECT_GT(grid->Weights()[i], 0.0);
    }
}

TEST(RadialGridTest, IntegratesExponential) {
    // int_0^inf r^2 exp(-2r) dr = 1/4, summed as w_i r_i^2 exp(-2 r_i).
    auto grid = excgrid::RadialGrid::Create(75, 0.5, 2);

    ASSERT_TRUE(grid.has_value());
    double sum = 0.0;

    for (std::size_t i = 0; i < grid->Size(); ++i)
    {
        const double r = grid->Points()[i];
        sum += grid->Weights()[i] * r * r * std::exp(-2.0 * r);
    }

    EXPECT_NEAR(sum, 0.25, 1e-4);
}

TEST(RadialGridTest, RejectsZeroSize) {
    EXPECT_FALSE(excgrid::RadialGrid::Create(0, 0.5).has_value());
    EXPECT_FALSE(excgrid::RadialGrid::Create(10, 0.5, 0).has_value());
    EXPECT_FALSE(excgrid::RadialGrid::Create(10, 0.5, 2, static_cast<excgrid::RadialMap>(7))
                     .has_value());
}

TEST(RadialGridTest, MhlRejectsInvalidScaleAndExponent) {
    using excgrid::ErrorCode;
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double inf = std::numeric_limits<double>::infinity();
    for (const double alpha : {0.0, -0.5, nan, inf, -inf})
    {
        const auto grid = excgrid::RadialGrid::Create(24, alpha, 2,
                                                      excgrid::RadialMap::kMurrayHandyLaming);
        ASSERT_FALSE(grid.has_value()) << "alpha=" << alpha;
        EXPECT_EQ(grid.error(), ErrorCode::kInvalidArgument);
    }

    const auto zeroExponent = excgrid::RadialGrid::Create(24, 0.5, 0,
                                                          excgrid::RadialMap::kMurrayHandyLaming);
    ASSERT_FALSE(zeroExponent.has_value());
    EXPECT_EQ(zeroExponent.error(), ErrorCode::kInvalidArgument);

    const auto hugePointCount = excgrid::RadialGrid::Create(
        std::numeric_limits<std::size_t>::max(), 0.5, 2,
        excgrid::RadialMap::kMurrayHandyLaming);
    ASSERT_FALSE(hugePointCount.has_value());
    EXPECT_EQ(hugePointCount.error(), ErrorCode::kInvalidArgument);
}

TEST(RadialGridTest, MhlRejectsOverflowAndUnderflowProducedByFiniteInputs) {
    using excgrid::ErrorCode;
    const double huge = std::numeric_limits<double>::max();

    const auto hugeScale = excgrid::RadialGrid::Create(
        24, huge, 2, excgrid::RadialMap::kMurrayHandyLaming);
    ASSERT_FALSE(hugeScale.has_value());
    EXPECT_EQ(hugeScale.error(), ErrorCode::kNumericalFailure);

    const auto hugeExponent = excgrid::RadialGrid::Create(
        24, 0.5, std::numeric_limits<std::size_t>::max(),
        excgrid::RadialMap::kMurrayHandyLaming);
    ASSERT_FALSE(hugeExponent.has_value());
    EXPECT_EQ(hugeExponent.error(), ErrorCode::kNumericalFailure);

    const auto tinyScale = excgrid::RadialGrid::Create(
        24, std::numeric_limits<double>::denorm_min(), 2,
        excgrid::RadialMap::kMurrayHandyLaming);
    ASSERT_FALSE(tinyScale.has_value());
    EXPECT_EQ(tinyScale.error(), ErrorCode::kNumericalFailure);
}

TEST(RadialGridTest, M4DoesNotConsumeMhlScaleOrExponent) {
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const auto m4 = excgrid::RadialGrid::Create(24, nan, 0,
                                                excgrid::RadialMap::kTreutlerAhlrichsM4);
    ASSERT_TRUE(m4.has_value());
    ASSERT_EQ(m4->Size(), 24u);
    for (std::size_t i = 0; i < m4->Size(); ++i)
    {
        EXPECT_TRUE(std::isfinite(m4->Points()[i]));
        EXPECT_TRUE(std::isfinite(m4->Weights()[i]));
        EXPECT_GT(m4->Points()[i], 0.0);
        EXPECT_GT(m4->Weights()[i], 0.0);
    }
}

TEST(RadialGridTest, TreutlerAhlrichsM4ShapeAndOrder) {
    auto grid = excgrid::RadialGrid::Create(75, 0.5, 2, excgrid::RadialMap::kTreutlerAhlrichsM4);

    ASSERT_TRUE(grid.has_value());
    ASSERT_EQ(grid->Size(), 75u);

    for (std::size_t i = 0; i < grid->Size(); ++i)
    {
        EXPECT_GT(grid->Points()[i], 0.0);
        EXPECT_GT(grid->Weights()[i], 0.0);

        if (i > 0)
        {
            EXPECT_GT(grid->Points()[i], grid->Points()[i - 1]);
        }
    }

    // The outermost and innermost radial points follow the closed form,
    // evaluated in the stable half-angle variables.
    const auto radialAt = [](double theta) {
        const double sinHalf = std::sin(0.5 * theta);
        const double cosHalf = std::cos(0.5 * theta);
        const double onePlusX = 2.0 * cosHalf * cosHalf;
        const double logTerm = -2.0 * std::log(sinHalf);

        return std::pow(onePlusX, 0.6) * logTerm / std::log(2.0);
    };
    const double outerR = radialAt(std::numbers::pi / 76.0);
    EXPECT_NEAR(grid->Points().back(), outerR, 1e-13 * outerR);
    const double innerR = radialAt(std::numbers::pi * 75.0 / 76.0);
    EXPECT_NEAR(grid->Points().front(), innerR, 1e-13 * innerR);
}

TEST(RadialGridTest, TreutlerAhlrichsM4IntegratesOneCentreGaussians) {
    // Unit-scale M4 at 75 points over a wide exponent range.  The angular
    // part of an s Gaussian integrates exactly to 4 pi, so the radial sum
    // 4 pi sum_i w_i r_i^2 exp(-a r_i^2) approximates (pi/a)^(3/2).
    auto grid = excgrid::RadialGrid::Create(75, 0.5, 2, excgrid::RadialMap::kTreutlerAhlrichsM4);
    ASSERT_TRUE(grid.has_value());

    for (const double exponent : {0.15, 0.3, 1.0, 10.0, 100.0, 300.0, 903.17, 1200.0})
    {
        double sum = 0.0;

        for (std::size_t i = 0; i < grid->Size(); ++i)
        {
            const double r = grid->Points()[i];
            sum += grid->Weights()[i] * r * r * std::exp(-exponent * r * r);
        }

        const double radial = sum * 4.0 * std::numbers::pi;
        const double exact = std::pow(std::numbers::pi / exponent, 1.5);
        EXPECT_LE(std::abs(radial - exact), 1e-10 * exact) << "exponent " << exponent;
    }
}

} // namespace
