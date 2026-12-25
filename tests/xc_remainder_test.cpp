// The interval-tier XC remainder enclosure: rounding and Taylor arithmetic,
// the public bound API, coverage refusals, and a small V1 path-integral check.

#include "excgrid/error.hpp"
#include "excgrid/kernel.hpp"
#include "excgrid/interval/interval.hpp"
#include "excgrid/interval/taylor1.hpp"
#include "excgrid/interval/taylor2.hpp"
#include "excgrid/xc_remainder.hpp"

#include "../generated/lda_energy.hpp"
#include "../generated/pbe_energy.hpp"
#include "data/generated/xc_remainder_diffuse_refused.hpp"
#include "data/generated/xc_remainder_lda_boundary.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numbers>
#include <random>
#include <string_view>
#include <vector>

#include <gtest/gtest.h>

namespace {

using excgrid::ErrorCode;
using excgrid::RemainderBound;
using excgrid::RemainderBoundOptions;
using excgrid::RemainderDirection;
using excgrid::XcIntervalTierVersion;
using excgrid::XcPointEvaluationBounds;
using excgrid::XcRemainderLowerBound;
using excgrid::XcRemainderLowerBoundBatch;
using excgrid::numeric::Interval;
using excgrid::numeric::Taylor1;
using excgrid::numeric::Taylor2;

// A tiny deterministic sample of doubles, including subnormal, zero, signs and infinities.
std::vector<double> SampleDoubles() {
    std::vector<double> values = {
        0.0, -0.0, 1.0, -1.0, 0.5, -0.5, 2.0, -2.0,
        std::numeric_limits<double>::denorm_min(), -std::numeric_limits<double>::denorm_min(),
        1e-310, -1e-310, 1e300, -1e300,
        std::numeric_limits<double>::max(), -std::numeric_limits<double>::max(),
        std::numeric_limits<double>::infinity(), -std::numeric_limits<double>::infinity()};
    for (int i = 0; i < 200; ++i)
    {
        const double mantissa = 1.0 + 0.123456789 * static_cast<double>(i);
        const double exponent = static_cast<double>((i * 37) % 200 - 100);
        values.push_back(std::ldexp(mantissa, static_cast<int>(exponent)));
        values.push_back(-std::ldexp(mantissa, static_cast<int>(exponent)));
    }
    return values;
}

double ReferenceRound(double value, int steps, bool up) {
    for (int i = 0; i < steps; ++i)
    {
        value = std::nextafter(value, up ? std::numeric_limits<double>::infinity()
                                         : -std::numeric_limits<double>::infinity());
    }
    return value;
}

// The independent double-precision energy used by the V1 path integral.
using EnergyFunction = double (*)(double, double);

double DoubleEnergy(double rho, double sigma) {
    return excgrid::generated::PbeEnergy(rho, sigma);
}

double SvwnDoubleEnergy(double rho, double) {
    return excgrid::generated::SvwnEnergy(rho);
}

// h''(t) of h(t) = f(rho + t dr, sigma + 2 t x + t^2 y), by a central difference.
double PathSecondDerivative(double rho, double sigma, double dr, double x, double y, double t,
                            EnergyFunction energy = DoubleEnergy) {
    const double scale = std::max({1.0, std::abs(rho + t * dr), std::abs(sigma + 2.0 * t * x + t * t * y)});
    const double h = 1e-4 * scale;
    auto H = [&](double tt) {
        const double rr = rho + tt * dr;
        const double ss = sigma + 2.0 * tt * x + tt * tt * y;
        return energy(std::max(rr, 1e-300), std::max(ss, 0.0));
    };
    return (H(t + h) - 2.0 * H(t) + H(t - h)) / (h * h);
}

// 12-point Gauss-Legendre on [0, 1].
double ExactR3(double rho, double sigma, double dr, double x, double y,
               EnergyFunction energy = DoubleEnergy) {
    static constexpr std::array<double, 12> kNodes = {
        0.009219682876640378, 0.0479413718147626, 0.11504866290284765, 0.20634102285669126,
        0.31608425050090994, 0.43738329574426554, 0.5626167042557344, 0.6839157494990901,
        0.7936589771433087, 0.8849513370971523, 0.9520586281852375, 0.9907803171233596};
    static constexpr std::array<double, 12> kWeights = {
        0.023587668193255706, 0.05346966299765953, 0.08003916427167321, 0.10158371336153287,
        0.1167462682691773, 0.12457352290670134, 0.12457352290670134, 0.1167462682691773,
        0.10158371336153287, 0.08003916427167321, 0.05346966299765953, 0.023587668193255706};
    const double h0 = PathSecondDerivative(rho, sigma, dr, x, y, 0.0, energy);
    double total = 0.0;
    for (std::size_t i = 0; i < kNodes.size(); ++i)
    {
        const double t = kNodes[i];
        total += kWeights[i] * (1.0 - t) *
                 (PathSecondDerivative(rho, sigma, dr, x, y, t, energy) - h0);
    }
    return total;
}

TEST(IntervalRounding, MatchesNextafterBitForBit) {
    for (const double value : SampleDoubles())
    {
        for (int steps : {1, 2, 4})
        {
            const double down = excgrid::numeric::detail::RoundDown(value, steps);
            const double up = excgrid::numeric::detail::RoundUp(value, steps);
            const double refDown = ReferenceRound(value, steps, false);
            const double refUp = ReferenceRound(value, steps, true);
            if (std::isnan(value))
            {
                EXPECT_TRUE(std::isnan(down));
                EXPECT_TRUE(std::isnan(up));
            } else
            {
                EXPECT_EQ(down, refDown) << "value=" << value << " steps=" << steps;
                EXPECT_EQ(up, refUp) << "value=" << value << " steps=" << steps;
            }
        }
    }
}

TEST(IntervalArithmetic, EvenIntegerPowersEncloseZero) {
    const Interval straddle(-1.0, 1.0);
    const Interval shifted(-2.0, 1.0);
    for (int exponent : {4, 6})
    {
        const Interval even = excgrid::numeric::PowInt(straddle, exponent);
        EXPECT_LE(even.lo, 0.0);
        EXPECT_GE(even.hi, 1.0);
        EXPECT_LT(even.lo, 1.0);
        const Interval viaValue = excgrid::numeric::PowValue(straddle, static_cast<double>(exponent));
        EXPECT_LE(viaValue.lo, 0.0);
        EXPECT_GE(viaValue.hi, 1.0);
        const Interval shiftedEven = excgrid::numeric::PowInt(shifted, exponent);
        EXPECT_LE(shiftedEven.lo, 0.0);
        EXPECT_GE(shiftedEven.hi, std::pow(2.0, static_cast<double>(exponent)));
        const Interval positive = excgrid::numeric::PowInt(Interval(0.5, 2.0), exponent);
        EXPECT_LE(positive.lo, std::pow(0.5, static_cast<double>(exponent)));
        EXPECT_GE(positive.hi, std::pow(2.0, static_cast<double>(exponent)));
        const Interval inverse = excgrid::numeric::PowInt(straddle, -exponent);
        const Interval inverseViaValue =
            excgrid::numeric::PowValue(straddle, -static_cast<double>(exponent));
        for (const Interval& inv : {inverse, inverseViaValue})
        {
            EXPECT_LE(inv.lo, 1.0);
            EXPECT_GE(inv.lo, 0.0);
            EXPECT_TRUE(std::isinf(inv.hi));
            EXPECT_GT(inv.hi, 0.0);
        }
        const Interval inverseShifted = excgrid::numeric::PowInt(shifted, -exponent);
        EXPECT_LE(inverseShifted.lo, 1.0 / std::pow(2.0, static_cast<double>(exponent)));
        EXPECT_TRUE(std::isinf(inverseShifted.hi));
    }
}

TEST(IntervalArithmetic, BasicOperationsEncloseEndpointProducts) {
    const Interval a(-2.0, 3.0);
    const Interval b(0.5, 4.0);
    const Interval product = a * b;
    EXPECT_LE(product.lo, -8.0);
    EXPECT_GE(product.hi, 12.0);
    const Interval quotient = Interval(1.0) / Interval(2.0, 4.0);
    EXPECT_LE(quotient.lo, 0.25);
    EXPECT_GE(quotient.hi, 0.5);
    const Interval reciprocal = excgrid::numeric::Reciprocal(Interval(-1.0, 1.0));
    EXPECT_FALSE(reciprocal.IsFinite());
}

TEST(TaylorArithmetic, DirectDivisionMatchesReciprocalProduct) {
    using Jet = Taylor2<double, 4>;
    const Jet r = Jet::Variable(0.4, 0);
    const Jet s = Jet::Variable(0.7, 1);
    const Jet one(1.0);
    const Jet a = r * r + Jet(0.3) * s + Jet(0.11);
    const Jet b = one + Jet(0.2) * r + Jet(0.4) * s + r * s + Jet(0.05) * (r * r);
    const Jet direct = a / b;
    const Jet viaRecip = a * excgrid::numeric::Recip(b);
    double maxDiff = 0.0;
    for (std::size_t k = 0; k < Jet::kSize; ++k)
    {
        maxDiff = std::max(maxDiff, std::abs(direct.c[k] - viaRecip.c[k]));
    }
    EXPECT_LT(maxDiff, 1e-13);
}

TEST(TaylorArithmetic, UnaryCompositionMatchesKnownSeries) {
    using Jet = Taylor2<double, 6>;
    const Jet r = Jet::Variable(0.5, 0);
    const Jet s = Jet::Variable(0.3, 1);
    const Jet one(1.0);
    const Jet y = excgrid::numeric::log(one + r + s);
    EXPECT_NEAR(y.c[Jet::Index(0, 0)], std::log(1.8), 1e-14);
    EXPECT_NEAR(y.c[Jet::Index(1, 0)], 1.0 / 1.8, 1e-14);
    EXPECT_NEAR(y.c[Jet::Index(0, 1)], 1.0 / 1.8, 1e-14);
    EXPECT_NEAR(y.c[Jet::Index(2, 0)], -0.5 / (1.8 * 1.8), 1e-14);
    const Jet z = excgrid::numeric::powr(one + r, 1, 3);
    EXPECT_NEAR(z.c[Jet::Index(0, 0)], std::cbrt(1.5), 1e-14);
    EXPECT_NEAR(z.c[Jet::Index(1, 0)], (1.0 / 3.0) * std::pow(1.5, -2.0 / 3.0), 1e-14);
    const Jet eps = Jet(1e-12) * (r + s);
    const Jet l = excgrid::numeric::log1p(eps);
    EXPECT_NEAR(l.c[Jet::Index(1, 0)], 1e-12, 1e-20);
    EXPECT_NEAR(l.c[Jet::Index(2, 0)], -0.5e-24, 1e-28);
}

TEST(IntervalTaylor, PositiveIntervalPowersAreEnclosed) {
    const Interval u(0.5, 2.0);
    const Interval p = excgrid::numeric::PowValue(u, -1.0 / 3.0);
    EXPECT_LE(p.lo, std::pow(2.0, -1.0 / 3.0));
    EXPECT_GE(p.hi, std::pow(0.5, -1.0 / 3.0));
}

TEST(IntervalTaylor, AtanEnclosesEndpointsAndMatchesSeries) {
    const Interval box(-1.0, 1.0);
    const Interval angle = excgrid::numeric::atan(box);
    EXPECT_LE(angle.lo, -std::atan(1.0));
    EXPECT_GE(angle.hi, std::atan(1.0));
    EXPECT_TRUE(angle.IsFinite());
    const Interval narrow(0.5, 2.0);
    const Interval bounded = excgrid::numeric::atan(narrow);
    EXPECT_LE(bounded.lo, std::atan(0.5));
    EXPECT_GE(bounded.hi, std::atan(2.0));
    using Jet = Taylor2<double, 6>;
    const Jet x = Jet::Variable(0.8, 0);
    const Jet y = excgrid::numeric::atan(x);
    const double den = 1.64 * 1.64;
    EXPECT_NEAR(y.c[Jet::Index(0, 0)], std::atan(0.8), 1e-14);
    EXPECT_NEAR(y.c[Jet::Index(1, 0)], 1.0 / 1.64, 1e-14);
    EXPECT_NEAR(y.c[Jet::Index(2, 0)], -0.8 / den, 1e-14);
    const Jet s = Jet::Variable(0.5, 1);
    const Jet xy = excgrid::numeric::atan(x + s);
    const double denSum = 2.69 * 2.69;
    EXPECT_NEAR(xy.c[Jet::Index(0, 1)], 1.0 / 2.69, 1e-14);
    EXPECT_NEAR(xy.c[Jet::Index(1, 1)], -2.6 / denSum, 1e-14);
}

TEST(XcRemainderPrograms, DoubleEnergyMatchesFirstTier) {
    const auto* pbe = excgrid::FindFunctional("pbe");
    const auto* pbe_x = excgrid::FindFunctional("pbe_x");
    const auto* pbe_c = excgrid::FindFunctional("pbe_c");
    ASSERT_NE(pbe, nullptr);
    ASSERT_NE(pbe_x, nullptr);
    ASSERT_NE(pbe_c, nullptr);
    double worst_pbe = 0.0;
    double worst_x = 0.0;
    double worst_c_abs = 0.0;
    double worst_c_rel = 0.0;
    for (int ir = -12; ir <= 2; ++ir)
    {
        const double rho = std::pow(10.0, 0.5 * static_cast<double>(ir));
        for (const double sigma : {1e-30, 1e-20, 1e-12, 1e-6, 1e-2, 1.0, 1e3})
        {
            excgrid::PointInputs inputs;
            inputs.Set(excgrid::Component::RhoA, 0.5 * rho);
            inputs.Set(excgrid::Component::RhoB, 0.5 * rho);
            inputs.Set(excgrid::Component::SigmaAa, 0.25 * sigma);
            inputs.Set(excgrid::Component::SigmaAb, 0.25 * sigma);
            inputs.Set(excgrid::Component::SigmaBb, 0.25 * sigma);
            excgrid::PointResult total{};
            excgrid::PointResult exchange{};
            excgrid::PointResult correlation{};
            ASSERT_EQ(pbe->EvaluatePoint(inputs, total), excgrid::KernelStatus::kOk);
            ASSERT_EQ(pbe_x->EvaluatePoint(inputs, exchange), excgrid::KernelStatus::kOk);
            ASSERT_EQ(pbe_c->EvaluatePoint(inputs, correlation), excgrid::KernelStatus::kOk);
            const auto rel = [](double a, double b) {
                return std::abs(a - b) / std::max({1e-300, std::abs(a), std::abs(b)});
            };
            worst_pbe = std::max(worst_pbe, rel(excgrid::generated::PbeEnergy(rho, sigma), total.exc));
            worst_x = std::max(
                worst_x, rel(excgrid::generated::PbeExchangeEnergy(rho, sigma), exchange.exc));
            const double corr_abs = std::abs(
                excgrid::generated::PbeCorrelationEnergy(rho, sigma) - correlation.exc);
            worst_c_abs = std::max(worst_c_abs, corr_abs);
            if (std::abs(correlation.exc) > 1e-10)
            {
                worst_c_rel = std::max(
                    worst_c_rel,
                    rel(excgrid::generated::PbeCorrelationEnergy(rho, sigma), correlation.exc));
            }
        }
    }
    EXPECT_LT(worst_pbe, 1e-13);
    EXPECT_LT(worst_x, 1e-13);
    EXPECT_LT(worst_c_abs, 1e-14);
    EXPECT_LT(worst_c_rel, 1e-10);
}

TEST(XcRemainderPrograms, LdaDoubleEnergyMatchesFirstTier) {
    struct Entry {
        std::string_view name;
        double (*energy)(double);
    };
    const std::array<Entry, 6> entries{{
        {"slater", [](double rho) { return excgrid::generated::SlaterExchangeEnergy(rho); }},
        {"vwn5", [](double rho) { return excgrid::generated::Vwn5CorrelationEnergy(rho); }},
        {"vwn3", [](double rho) { return excgrid::generated::Vwn3CorrelationEnergy(rho); }},
        {"pw92", [](double rho) { return excgrid::generated::Pw92CorrelationEnergy(rho); }},
        {"svwn", [](double rho) { return excgrid::generated::SvwnEnergy(rho); }},
        {"spw92", [](double rho) { return excgrid::generated::Spw92Energy(rho); }},
    }};
    for (const Entry& entry : entries)
    {
        const auto* functional = excgrid::FindFunctional(entry.name);
        ASSERT_NE(functional, nullptr) << entry.name;
        double worst_rel = 0.0;
        double worst_abs = 0.0;
        for (int ir = -20; ir <= 8; ++ir)
        {
            const double rho = std::pow(10.0, 0.5 * static_cast<double>(ir));
            excgrid::PointInputs inputs;
            inputs.Set(excgrid::Component::RhoA, 0.5 * rho);
            inputs.Set(excgrid::Component::RhoB, 0.5 * rho);
            inputs.Set(excgrid::Component::SigmaAa, 0.0);
            inputs.Set(excgrid::Component::SigmaAb, 0.0);
            inputs.Set(excgrid::Component::SigmaBb, 0.0);
            excgrid::PointResult result{};
            ASSERT_EQ(functional->EvaluatePoint(inputs, result), excgrid::KernelStatus::kOk);
            const double generated = entry.energy(rho);
            const double difference = std::abs(generated - result.exc);
            if (std::abs(result.exc) > 1e-12)
            {
                worst_rel = std::max(
                    worst_rel, difference / std::max({1e-300, std::abs(generated), std::abs(result.exc)}));
            } else
            {
                worst_abs = std::max(worst_abs, difference);
            }
        }
        EXPECT_LT(worst_rel, 1e-12) << entry.name;
        EXPECT_LT(worst_abs, 1e-13) << entry.name;
    }
}

TEST(XcRemainderApi, VersionAndPointZero) {
    EXPECT_EQ(XcIntervalTierVersion(), "excgrid-interval-tier-2");
    const auto bound = XcRemainderLowerBound("pbe", 0.0, 0.0, {0.0, 0.0, 0.0});
    ASSERT_TRUE(bound.has_value());
    EXPECT_DOUBLE_EQ(bound->lower, 0.0);
    EXPECT_EQ(bound->route, excgrid::kRemainderRoutePathJet);
    const auto centred = XcRemainderLowerBound(
        "pbe", 0.0, 0.0, {0.0, 0.0, 0.0},
        RemainderBoundOptions{6, 1e-14, 8, 8, excgrid::kRemainderMethodCentred, 4, 4});
    ASSERT_TRUE(centred.has_value());
    EXPECT_EQ(centred->route, excgrid::kRemainderRouteCentred);
    const auto movingDensity = XcRemainderLowerBound("pbe", 0.0, 0.0, {1e-3, 1e-3, 0.0});
    ASSERT_TRUE(movingDensity.has_value());
    EXPECT_EQ(movingDensity->route, excgrid::kRemainderRouteRefused);
    EXPECT_EQ(movingDensity->reason, excgrid::kRemainderReasonDensityBoundary);
    EXPECT_LE(movingDensity->lower, 0.0);
    const auto movingGradient = XcRemainderLowerBound("pbe", 0.0, 0.7, {0.0, 1e-3, 0.8});
    ASSERT_TRUE(movingGradient.has_value());
    EXPECT_EQ(movingGradient->route, excgrid::kRemainderRouteRefused);
    EXPECT_EQ(movingGradient->reason, excgrid::kRemainderReasonDensityBoundary);
    EXPECT_LE(movingGradient->lower, 0.0);
}

TEST(XcRemainderApi, SupportsClosedShellLdaNames) {
    for (const std::string_view name :
         {"slater", "vwn5", "vwn3", "pw92", "svwn", "spw92"})
    {
        const auto bound = XcRemainderLowerBound(name, 0.31, 0.7, {0.02, 0.05, 0.8});
        ASSERT_TRUE(bound.has_value()) << name;
        EXPECT_LE(bound->lower, 0.0) << name;
        EXPECT_TRUE(std::isfinite(bound->lower)) << name;
        EXPECT_NE(bound->route, excgrid::kRemainderRouteRefused) << name;
    }
    const auto noGradient = XcRemainderLowerBound("svwn", 0.31, 0.0, {0.02, 0.0, 0.0});
    const auto withGradient = XcRemainderLowerBound("svwn", 0.31, 0.7, {0.02, 0.05, 0.8});
    ASSERT_TRUE(noGradient.has_value());
    ASSERT_TRUE(withGradient.has_value());
    EXPECT_EQ(noGradient->lower, withGradient->lower);
    EXPECT_EQ(noGradient->route, withGradient->route);
    const auto moving = XcRemainderLowerBound("svwn", 0.0, 0.0, {1e-3, 0.0, 0.0});
    ASSERT_TRUE(moving.has_value());
    EXPECT_EQ(moving->route, excgrid::kRemainderRouteRefused);
    EXPECT_EQ(moving->reason, excgrid::kRemainderReasonDensityBoundary);
}

TEST(XcRemainderApi, RefusesUnknownAndUnsupportedFunctionals) {
    const auto unknown = XcRemainderLowerBound("not_a_functional", 0.31, 0.7, {0.02, 0.05, 0.8});
    ASSERT_FALSE(unknown.has_value());
    EXPECT_EQ(unknown.error(), ErrorCode::kUnknownFunctional);
    const auto unsupported = XcRemainderLowerBound("b3lyp", 0.31, 0.7, {0.02, 0.05, 0.8});
    ASSERT_FALSE(unsupported.has_value());
    EXPECT_EQ(unsupported.error(), ErrorCode::kUnsupported);
    const auto meta = XcRemainderLowerBound("tpss", 0.31, 0.7, {0.02, 0.05, 0.8});
    ASSERT_FALSE(meta.has_value());
    EXPECT_EQ(meta.error(), ErrorCode::kUnsupported);
}

TEST(XcRemainderApi, RejectsInvalidInputsAndOptions) {
    const RemainderDirection good{0.02, 0.05, 0.8};
    EXPECT_EQ(XcRemainderLowerBound("pbe", -1.0, 0.7, good).error(),
              ErrorCode::kInvalidArgument);
    EXPECT_EQ(XcRemainderLowerBound("pbe", 0.31, -0.1, good).error(),
              ErrorCode::kInvalidArgument);
    EXPECT_EQ(XcRemainderLowerBound("pbe", 0.31, 0.7, {-0.1, 0.05, 0.8}).error(),
              ErrorCode::kInvalidArgument);
    EXPECT_EQ(XcRemainderLowerBound("pbe", 0.31, 0.7, {0.02, 0.05, -0.8}).error(),
              ErrorCode::kInvalidArgument);
    const RemainderDirection infDirection{std::numeric_limits<double>::infinity(), 0.05, 0.8};
    EXPECT_EQ(XcRemainderLowerBound("pbe", 0.31, 0.7, infDirection).error(),
              ErrorCode::kInvalidArgument);
    for (const RemainderBoundOptions bad : {RemainderBoundOptions{2, 1e-14, 8, 8},
                                            RemainderBoundOptions{7, 1e-14, 8, 8},
                                            RemainderBoundOptions{6, -1.0, 8, 8},
                                            RemainderBoundOptions{6, 1e-14, 0, 8},
                                            RemainderBoundOptions{6, 1e-14, 8, 33},
                                            RemainderBoundOptions{
                                                6, 1e-14, 8, 8, 2, 4, 4},
                                            RemainderBoundOptions{
                                                6, 1e-14, 8, 8, excgrid::kRemainderMethodPathJet, 0, 4},
                                            RemainderBoundOptions{
                                                6, 1e-14, 8, 8, excgrid::kRemainderMethodPathJet, 4, 2},
                                            RemainderBoundOptions{
                                                6, 1e-14, 8, 8, excgrid::kRemainderMethodPathJet, 4, 33}})
    {
        EXPECT_EQ(XcRemainderLowerBound("pbe", 0.31, 0.7, good, bad).error(),
                  ErrorCode::kInvalidArgument);
    }
}

TEST(XcRemainderApi, BatchMatchesSingleAndChecksShapes) {
    const std::array<double, 3> rho{0.31, 1e-4, 2.5};
    const std::array<double, 3> sigma{0.7, 1e-8, 0.2};
    const std::array<RemainderDirection, 3> dirs{
        RemainderDirection{0.02, 0.05, 0.8},
        RemainderDirection{1e-5, 1e-5, 1e-4},
        RemainderDirection{0.03, 0.02, 0.4}};
    std::array<RemainderBound, 3> out{};
    ASSERT_TRUE(XcRemainderLowerBoundBatch("pbe", rho, sigma, dirs, {}, out).has_value());
    for (std::size_t i = 0; i < rho.size(); ++i)
    {
        const auto single = XcRemainderLowerBound("pbe", rho[i], sigma[i], dirs[i]);
        ASSERT_TRUE(single.has_value());
        EXPECT_EQ(out[i].lower, single->lower);
        EXPECT_EQ(out[i].route, single->route);
    }
    std::array<double, 2> shortRho{0.31, 0.2};
    std::array<RemainderBound, 3> badOut{};
    EXPECT_EQ(XcRemainderLowerBoundBatch("pbe", shortRho, sigma, dirs, {}, badOut).error(),
              ErrorCode::kInvalidArgument);
}

TEST(XcRemainderBounds, TopOrderNestingAndFiniteAtExtremePoints) {
    const RemainderDirection direction{0.02, 0.05, 0.8};
    std::array<double, 4> lowers{};
    int index = 0;
    for (int order : {3, 4, 5, 6})
    {
        const auto bound = XcRemainderLowerBound(
            "pbe", 0.31, 0.7, direction, RemainderBoundOptions{order, 1e-14, 8, 8});
        ASSERT_TRUE(bound.has_value());
        EXPECT_LE(bound->lower, 0.0);
        EXPECT_TRUE(std::isfinite(bound->lower));
        lowers[static_cast<std::size_t>(index++)] = bound->lower;
    }
    // The higher-order enclosures stay valid lower bounds at the same point.
    EXPECT_LE(lowers[0], 0.0);
    EXPECT_LE(lowers[1], 0.0);
    EXPECT_LE(lowers[2], 0.0);
    EXPECT_LE(lowers[3], 0.0);
    // The enclosure is finite on a tiny-density diffuse-tail box and a large box.
    for (const auto& sample : std::array<std::array<double, 4>, 3>{
             std::array<double, 4>{1.6e-9, 2.5e-17, 1.6e-9, 4.2e-9},
             std::array<double, 4>{2.9e-6, 3.5e-11, 7.0e-7, 1.0e-6},
             std::array<double, 4>{290.0, 2100.0, 0.05, 0.05}})
    {
        const auto bound = XcRemainderLowerBound(
            "pbe", sample[0], sample[1], RemainderDirection{sample[2], sample[3], std::sqrt(sample[1])});
        ASSERT_TRUE(bound.has_value());
        EXPECT_TRUE(std::isfinite(bound->lower));
        EXPECT_LE(bound->lower, 0.0);
    }
}

TEST(XcRemainderV1, SmallAnalyticPathChecks) {
    struct Sample {
        double rho;
        double sigma;
        double a;
        double b;
    };
    const std::array<Sample, 7> samples{{
        {0.31, 0.7, 0.02, 0.05},
        {0.05, 0.01, 0.005, 0.008},
        {1.5, 0.2, 0.04, 0.03},
        {1e-7, 1e-14, 2e-8, 3e-8},
        {1.6e-9, 2.5e-17, 1.5e-9, 4.0e-9},
        {2.5e-13, 1e-18, 1e-13, 3e-13},
        {1.1e-14, 1e-12, 1.045e-14, 1e-6},
    }};
    for (const Sample& sample : samples)
    {
        const double rho = sample.rho;
        const double sigma = sample.sigma;
        const double g = std::sqrt(sigma);
        const double a = sample.a;
        const double b = sample.b;
        const auto bound = XcRemainderLowerBound(
            "pbe", rho, sigma, RemainderDirection{a, b, g}, RemainderBoundOptions{6, 1e-14, 8, 8});
        ASSERT_TRUE(bound.has_value());
        for (const std::array<double, 3>& direction : std::array<std::array<double, 3>, 4>{
                 std::array<double, 3>{a, g * b, b * b},
                 std::array<double, 3>{-a, -g * b, b * b},
                 std::array<double, 3>{0.0, 0.0, b * b},
                 std::array<double, 3>{0.5 * a, 0.5 * g * b, 0.25 * b * b}})
        {
            const double endSigma = sigma + 2.0 * direction[1] + direction[2];
            if (endSigma < 0.0 || rho + direction[0] <= 0.0)
            {
                continue;
            }
            const double r3 = ExactR3(rho, sigma, direction[0], direction[1], direction[2]);
            const double f0 = std::abs(DoubleEnergy(rho, sigma));
            EXPECT_GE(r3 + 1e-6 * f0, bound->lower)
                << "rho=" << rho << " sigma=" << sigma << " a=" << a << " b=" << b;
        }
    }
}

TEST(XcRemainderV1, LdaAnalyticPathChecks) {
    struct Sample {
        double rho;
        double sigma;
        double a;
        double b;
    };
    const std::array<Sample, 7> samples{{
        {0.31, 0.7, 0.02, 0.05},
        {0.05, 0.01, 0.005, 0.008},
        {1.5, 0.2, 0.04, 0.03},
        {1e-7, 1e-14, 2e-8, 3e-8},
        {1.6e-9, 2.5e-17, 1.5e-9, 4.0e-9},
        {2.5e-13, 1e-18, 1e-13, 3e-13},
        {1.1e-14, 1e-12, 1.045e-14, 1e-6},
    }};
    for (const Sample& sample : samples)
    {
        const double rho = sample.rho;
        const double sigma = sample.sigma;
        const double g = std::sqrt(sigma);
        const double a = sample.a;
        const double b = sample.b;
        const auto bound = XcRemainderLowerBound(
            "svwn", rho, sigma, RemainderDirection{a, b, g}, RemainderBoundOptions{6, 1e-14, 8, 8});
        ASSERT_TRUE(bound.has_value());
        for (const std::array<double, 3>& direction : std::array<std::array<double, 3>, 4>{
                 std::array<double, 3>{a, g * b, b * b},
                 std::array<double, 3>{-a, -g * b, b * b},
                 std::array<double, 3>{0.0, 0.0, b * b},
                 std::array<double, 3>{0.5 * a, 0.5 * g * b, 0.25 * b * b}})
        {
            const double endSigma = sigma + 2.0 * direction[1] + direction[2];
            if (endSigma < 0.0 || rho + direction[0] <= 0.0)
            {
                continue;
            }
            const double r3 = ExactR3(rho, sigma, direction[0], direction[1], direction[2],
                                      SvwnDoubleEnergy);
            const double f0 = std::abs(SvwnDoubleEnergy(rho, sigma));
            EXPECT_GE(r3 + 1e-6 * f0, bound->lower)
                << "rho=" << rho << " sigma=" << sigma << " a=" << a << " b=" << b;
        }
    }
}

TEST(Taylor1Arithmetic, DirectDivisionMatchesReciprocalProduct) {
    using Jet = Taylor1<double, 6>;
    const Jet t = Jet::Variable(0.4);
    const Jet one(1.0);
    const Jet a = t * t + Jet(0.3) * t + Jet(0.11);
    const Jet b = one + Jet(0.2) * t + Jet(0.4) * t + Jet(0.05) * (t * t);
    const Jet direct = a / b;
    const Jet viaRecip = a * excgrid::numeric::Recip(b);
    for (std::size_t k = 0; k < Jet::kSize; ++k)
    {
        EXPECT_NEAR(direct.c[k], viaRecip.c[k], 1e-13) << "k=" << k;
    }
}

TEST(Taylor1Arithmetic, UnaryCompositionMatchesKnownSeries) {
    using Jet = Taylor1<double, 6>;
    const Jet x = Jet::Variable(0.5);
    const Jet logSeries = excgrid::numeric::log(Jet(1.5) + x);
    EXPECT_NEAR(logSeries.c[0], std::log(2.0), 1e-14);
    EXPECT_NEAR(logSeries.c[1], 1.0 / 2.0, 1e-14);
    EXPECT_NEAR(logSeries.c[2], -0.5 / (2.0 * 2.0), 1e-14);
    EXPECT_NEAR(logSeries.c[3], (1.0 / 3.0) / (2.0 * 2.0 * 2.0), 1e-14);
    const Jet expSeries = excgrid::numeric::exp(x);
    EXPECT_NEAR(expSeries.c[0], std::exp(0.5), 1e-14);
    EXPECT_NEAR(expSeries.c[1], std::exp(0.5), 1e-14);
    EXPECT_NEAR(expSeries.c[2], 0.5 * std::exp(0.5), 1e-14);
    EXPECT_NEAR(expSeries.c[3], std::exp(0.5) / 6.0, 1e-14);
    const Jet atanSeries = excgrid::numeric::atan(x);
    EXPECT_NEAR(atanSeries.c[0], std::atan(0.5), 1e-14);
    EXPECT_NEAR(atanSeries.c[1], 1.0 / 1.25, 1e-14);
    EXPECT_NEAR(atanSeries.c[2], -0.5 / (1.25 * 1.25), 1e-14);
    const Jet cubeRoot = excgrid::numeric::powr(Jet(1.5) + x, 1, 3);
    EXPECT_NEAR(cubeRoot.c[0], std::cbrt(2.0), 1e-14);
    EXPECT_NEAR(cubeRoot.c[1], (1.0 / 3.0) * std::pow(2.0, -2.0 / 3.0), 1e-14);
    const Jet eps = Jet(1e-12) * x;
    const Jet l = excgrid::numeric::log1p(eps);
    EXPECT_NEAR(l.c[1], 1e-12, 1e-20);
    EXPECT_NEAR(l.c[2], -0.5e-24, 1e-28);
}

TEST(Taylor1Interval, WideCoefficientsEncloseIndependentDerivatives) {
    using Jet = Taylor1<Interval, 6>;
    constexpr int kMaxOrder = 6;
    const auto factorial = [](int k) {
        long double value = 1.0L;
        for (int i = 2; i <= k; ++i)
        {
            value *= static_cast<long double>(i);
        }
        return value;
    };
    const auto makeVariable = [](double lo, double hi, double c1Lo = 1.0, double c1Hi = 1.0) {
        Jet x;
        x.c[0] = Interval(lo, hi);
        x.c[1] = Interval(c1Lo, c1Hi);
        return x;
    };
    const auto checkContains = [&](const char* name, int k, const Interval& got, long double exact) {
        const long double tol = 1e-13L * std::fabs(exact) + 1e-17L;
        EXPECT_LE(static_cast<long double>(got.lo), exact + tol)
            << name << " k=" << k << " got=[" << got.lo << "," << got.hi << "] exact=" << exact;
        EXPECT_GE(static_cast<long double>(got.hi), exact - tol)
            << name << " k=" << k << " got=[" << got.lo << "," << got.hi << "] exact=" << exact;
    };
    // log over a wide positive base.
    {
        const double lo = 0.25;
        const double hi = 4.0;
        const Jet got = excgrid::numeric::log(makeVariable(lo, hi));
        for (int k = 0; k <= kMaxOrder; ++k)
        {
            for (double xv : std::array<double, 5>{lo, 0.5 * (lo + hi), hi, 0.625, 3.5})
            {
                const long double x = xv;
                const long double exact =
                    (k == 0) ? std::log(x)
                             : (((k % 2 == 1) ? 1.0L : -1.0L) /
                                (static_cast<long double>(k) * std::pow(x, k)));
                checkContains("log", k, got.c[static_cast<std::size_t>(k)], exact);
            }
        }
    }
    // log1p over a wide base whose 1 + x stays positive.
    {
        const double lo = -0.8;
        const double hi = 3.0;
        const Jet got = excgrid::numeric::log1p(makeVariable(lo, hi));
        for (int k = 0; k <= kMaxOrder; ++k)
        {
            for (double xv : std::array<double, 5>{lo, 0.0, 0.5 * (lo + hi), 1.0, hi})
            {
                const long double u = static_cast<long double>(xv) + 1.0L;
                const long double exact =
                    (k == 0) ? std::log1p(static_cast<long double>(xv))
                             : (((k % 2 == 1) ? 1.0L : -1.0L) /
                                (static_cast<long double>(k) * std::pow(u, k)));
                checkContains("log1p", k, got.c[static_cast<std::size_t>(k)], exact);
            }
        }
    }
    // exp over a wide negative-to-positive base.
    {
        const double lo = -3.0;
        const double hi = 2.0;
        const Jet got = excgrid::numeric::exp(makeVariable(lo, hi));
        for (int k = 0; k <= kMaxOrder; ++k)
        {
            for (double xv : std::array<double, 5>{lo, -1.5, 0.0, 0.75, hi})
            {
                const long double exact =
                    std::exp(static_cast<long double>(xv)) / factorial(k);
                checkContains("exp", k, got.c[static_cast<std::size_t>(k)], exact);
            }
        }
    }
    // atan over a wide symmetric base, against the differentiated closed forms.
    {
        const double lo = -4.0;
        const double hi = 4.0;
        const Jet got = excgrid::numeric::atan(makeVariable(lo, hi));
        for (int k = 0; k <= kMaxOrder; ++k)
        {
            for (double xv : std::array<double, 5>{-4.0, -1.0, 0.0, 1.0, 4.0})
            {
                const long double x = xv;
                const long double x2 = x * x;
                const long double den = 1.0L + x2;
                long double numerator = 0.0L;
                switch (k)
                {
                case 0:
                    checkContains("atan", k, got.c[0], std::atan(x));
                    continue;
                case 1:
                    numerator = 1.0L;
                    break;
                case 2:
                    numerator = -2.0L * x;
                    break;
                case 3:
                    numerator = 2.0L * (3.0L * x2 - 1.0L);
                    break;
                case 4:
                    numerator = -24.0L * x * (x2 - 1.0L);
                    break;
                case 5:
                    numerator = 24.0L * (5.0L * x2 * x2 - 10.0L * x2 + 1.0L);
                    break;
                default:
                    numerator = -240.0L * x * (x2 - 3.0L) * (3.0L * x2 - 1.0L);
                    break;
                }
                const long double exact =
                    numerator / (std::pow(den, k) * factorial(k));
                checkContains("atan", k, got.c[static_cast<std::size_t>(k)], exact);
            }
        }
    }
    // sqrt over a near-zero and wide positive base.
    {
        const double lo = 1e-12;
        const double hi = 4.0;
        const Jet got = excgrid::numeric::sqrt(makeVariable(lo, hi));
        for (int k = 0; k <= kMaxOrder; ++k)
        {
            long double falling = 1.0L;
            for (int i = 0; i < k; ++i)
            {
                falling *= 0.5L - static_cast<long double>(i);
            }
            for (double xv : std::array<double, 5>{lo, 1e-6, 0.25, 1.0, hi})
            {
                const long double exact =
                    falling / factorial(k) *
                    std::pow(static_cast<long double>(xv), 0.5L - static_cast<long double>(k));
                checkContains("sqrt", k, got.c[static_cast<std::size_t>(k)], exact);
            }
        }
    }
    // Positive and negative rational exponents over a wide positive base.
    {
        const double lo = 0.1;
        const double hi = 9.0;
        const Jet x = makeVariable(lo, hi);
        for (const auto& exponent : std::array<std::array<int, 2>, 4>{
                 std::array<int, 2>{4, 3}, std::array<int, 2>{-2, 3},
                 std::array<int, 2>{5, 2}, std::array<int, 2>{-2, 1}})
        {
            const int numeratorInt = exponent[0];
            const int denominatorInt = exponent[1];
            const Jet got = excgrid::numeric::powr(x, numeratorInt, denominatorInt);
            const long double p = static_cast<long double>(numeratorInt) /
                                  static_cast<long double>(denominatorInt);
            for (int k = 0; k <= kMaxOrder; ++k)
            {
                long double falling = 1.0L;
                for (int i = 0; i < k; ++i)
                {
                    falling *= p - static_cast<long double>(i);
                }
                for (double xv : std::array<double, 5>{lo, 0.5, 1.0, 3.0, hi})
                {
                    const long double exact =
                        falling / factorial(k) *
                        std::pow(static_cast<long double>(xv), p - static_cast<long double>(k));
                    checkContains("powr", k, got.c[static_cast<std::size_t>(k)], exact);
                }
            }
        }
    }
    // Reciprocal with a wide constant coefficient and a wide linear direction.
    {
        Jet x;
        x.c[0] = Interval(0.2, 5.0);
        x.c[1] = Interval(0.5, 2.0);
        const Jet got = excgrid::numeric::Recip(x);
        for (int k = 0; k <= kMaxOrder; ++k)
        {
            for (double pv : std::array<double, 4>{0.2, 1.0, 2.5, 5.0})
            {
                for (double qv : std::array<double, 4>{0.5, 1.0, 1.5, 2.0})
                {
                    const long double sign = (k % 2 == 0) ? 1.0L : -1.0L;
                    const long double exact =
                        sign * std::pow(static_cast<long double>(qv), k) /
                        std::pow(static_cast<long double>(pv), k + 1);
                    checkContains("Recip", k, got.c[static_cast<std::size_t>(k)], exact);
                }
            }
        }
    }
    // Direct series division of two wide linear jets against the closed quotient.
    {
        Jet num;
        num.c[0] = Interval(-1.0, 2.0);
        num.c[1] = Interval(0.2, 3.0);
        Jet den;
        den.c[0] = Interval(0.3, 2.5);
        den.c[1] = Interval(-0.4, 0.8);
        const Jet got = num / den;
        for (int k = 0; k <= kMaxOrder; ++k)
        {
            for (double pv : std::array<double, 3>{0.3, 1.0, 2.5})
            {
                for (double qv : std::array<double, 3>{-0.4, 0.0, 0.8})
                {
                    for (double a0v : std::array<double, 3>{-1.0, 0.5, 2.0})
                    {
                        for (double a1v : std::array<double, 3>{0.2, 1.0, 3.0})
                        {
                            const long double p = pv;
                            const long double q = qv;
                            const long double a0 = a0v;
                            const long double a1 = a1v;
                            const long double exact =
                                (k == 0) ? (a0 / p)
                                         : ((a1 * p - a0 * q) *
                                            std::pow(-q, k - 1) / std::pow(p, k + 1));
                            checkContains("division", k, got.c[static_cast<std::size_t>(k)], exact);
                        }
                    }
                }
            }
        }
    }
}

TEST(Taylor1PathIdentity, PolynomialCoefficientMatchesDirectExpansion) {
    // F(rho, sigma) = rho^2 sigma along rho(t) = rho + t D,
    // sigma(t) = sigma + 2 t X + t^2 Y.  Compare the Taylor1 coefficients with
    // the direct expansion in u around t = t0.
    const double rho = 0.7;
    const double sigma = 0.3;
    const double a = 0.05;
    const double b = 0.04;
    const double g = 0.8;
    const auto F = [](const auto& r, const auto& s) { return r * r * s; };
    using Jet = Taylor1<double, 6>;
    for (const double d : {-a, 0.0, a})
    {
        for (const double x : {-g * b, 0.0, g * b})
        {
            for (const double y : {0.0, 0.5 * b * b, b * b})
            {
                const double t0 = 0.25;
                const double r0 = rho + t0 * d;
                const double s0 = sigma + 2.0 * t0 * x + t0 * t0 * y;
                const double q0 = 2.0 * x + 2.0 * t0 * y;
                Jet rhoPath(r0);
                rhoPath.c[1] = d;
                Jet sigmaPath(s0);
                sigmaPath.c[1] = q0;
                sigmaPath.c[2] = y;
                const Jet h = F(rhoPath, sigmaPath);
                // Coefficient of u^k in (r0 + d u)^2 (s0 + q0 u + y u^2).
                const double exact[5] = {
                    r0 * r0 * s0,
                    2.0 * r0 * d * s0 + r0 * r0 * q0,
                    d * d * s0 + 2.0 * r0 * d * q0 + r0 * r0 * y,
                    d * d * q0 + 2.0 * r0 * d * y,
                    d * d * y};
                EXPECT_NEAR(h.c[0], exact[0], 1e-13);
                EXPECT_NEAR(h.c[1], exact[1], 1e-13);
                EXPECT_NEAR(h.c[2], exact[2], 1e-13);
                EXPECT_NEAR(h.c[3], exact[3], 1e-13);
                EXPECT_NEAR(h.c[4], exact[4], 1e-13);
            }
        }
    }
}

TEST(TaylorLagrangeIdentity, SegmentedWeightsEncloseAndBoundTheRemainder) {
    // F(rho, sigma) = rho^2 sigma has the exact path second derivative
    // h''(t) = 2 d^2 s(t) + 4 r(t) d q(t) + 2 r(t)^2 y; the 12-point
    // Gauss-Legendre integral is exact for the cubic integrand.
    const double rho = 0.7;
    const double sigma = 0.3;
    const double dr = 0.05;
    const double x = 0.04;
    const double y = 0.002;
    const auto F = [](const auto& r, const auto& s) { return r * r * s; };
    const auto h = [&](double t) {
        const double r = rho + t * dr;
        const double s = sigma + 2.0 * t * x + t * t * y;
        return r * r * s;
    };
    const auto h1 = [&](double t) {
        const double r = rho + t * dr;
        const double q = 2.0 * x + 2.0 * t * y;
        const double s = sigma + 2.0 * t * x + t * t * y;
        return 2.0 * r * dr * s + r * r * q;
    };
    const auto h2 = [&](double t) {
        const double r = rho + t * dr;
        const double s = sigma + 2.0 * t * x + t * t * y;
        const double q = 2.0 * x + 2.0 * t * y;
        return 2.0 * dr * dr * s + 4.0 * r * dr * q + 2.0 * r * r * y;
    };
    static constexpr std::array<double, 12> kNodes = {
        0.009219682876640378, 0.0479413718147626, 0.11504866290284765, 0.20634102285669126,
        0.31608425050090994, 0.43738329574426554, 0.5626167042557344, 0.6839157494990901,
        0.7936589771433087, 0.8849513370971523, 0.9520586281852375, 0.9907803171233596};
    static constexpr std::array<double, 12> kWeights = {
        0.023587668193255706, 0.05346966299765953, 0.08003916427167321, 0.10158371336153287,
        0.1167462682691773, 0.12457352290670134, 0.12457352290670134, 0.1167462682691773,
        0.10158371336153287, 0.08003916427167321, 0.05346966299765953, 0.023587668193255706};
    double exactR3 = 0.0;
    for (std::size_t i = 0; i < kNodes.size(); ++i)
    {
        const double t = kNodes[i];
        exactR3 += kWeights[i] * (1.0 - t) * (h2(t) - h2(0.0));
    }
    EXPECT_NEAR(exactR3, h(1.0) - h(0.0) - h1(0.0) - 0.5 * h2(0.0), 1e-13);

    for (int order : {3, 4, 5, 6})
    {
        const auto run = [&]<int N>() {
            using Jet = Taylor1<Interval, N>;
            const Interval D(dr);
            const Interval X(x);
            const Interval Y(y);
            Jet rhoPoint(rho);
            rhoPoint.c[1] = D;
            Jet sigmaPoint(sigma);
            sigmaPoint.c[1] = 2.0 * X;
            if constexpr (N >= 2)
            {
                sigmaPoint.c[2] = Y;
            }
            const Jet point = F(rhoPoint, sigmaPoint);
            Interval lowered(0.0);
            for (int k = 3; k < N; ++k)
            {
                lowered = lowered + point.c[static_cast<std::size_t>(k)];
            }
            for (const int pieces : {1, 2, 4, 8})
            {
                Interval sum(0.0);
                Interval weightSum(0.0);
                for (int j = 0; j < pieces; ++j)
                {
                    const double tLow = static_cast<double>(j) / static_cast<double>(pieces);
                    const double tHigh =
                        (j + 1 == pieces) ? 1.0 : static_cast<double>(j + 1) / static_cast<double>(pieces);
                    const Jet t = Jet::Variable(Interval(tLow, tHigh));
                    const Jet rhoPath = Jet(rho) + t * Jet(D);
                    const Jet sigmaPath = Jet(sigma) + 2.0 * (t * Jet(X)) + (t * t) * Jet(Y);
                    const Jet seg = F(rhoPath, sigmaPath);
                    const Interval weight = excgrid::numeric::TaylorLagrangeWeight<N>(tLow, tHigh);
                    const double exactWeight = std::pow(1.0 - tLow, N) - std::pow(1.0 - tHigh, N);
                    EXPECT_LE(weight.lo, exactWeight);
                    EXPECT_GE(weight.hi, exactWeight);
                    EXPECT_GE(weight.lo, 0.0);
                    sum = sum + weight * seg.c[static_cast<std::size_t>(N)];
                    weightSum = weightSum + weight;
                }
                const Interval bound = lowered + sum;
                EXPECT_TRUE(bound.IsFinite());
                EXPECT_LE(bound.lo, exactR3 + 1e-12) << "N=" << N << " pieces=" << pieces;
                EXPECT_LE(weightSum.lo, 1.0);
                EXPECT_GE(weightSum.hi, 1.0);
            }
        };
        switch (order)
        {
        case 3:
            run.template operator()<3>();
            break;
        case 4:
            run.template operator()<4>();
            break;
        case 5:
            run.template operator()<5>();
            break;
        default:
            run.template operator()<6>();
            break;
        }
    }
}

TEST(XcRemainderPathJet, BoundaryAndFloorRouting) {
    // Strictly positive path boxes below the density floor stay eligible for
    // the path jet (Case A); reaching or crossing zero density is a named
    // boundary refusal (Case C), not a floor fallback.  This fixture is
    // genuinely sub-floor: rho - a = 5.25e-16 <= densityFloor = 1e-14 and > 0.
    const double subFloorRho = 1.05e-14;
    const double subFloorA = 0.95 * subFloorRho;
    ASSERT_GT(subFloorRho - subFloorA, 0.0);
    ASSERT_LE(subFloorRho - subFloorA, 1e-14);
    const auto belowFloor = XcRemainderLowerBound(
        "pbe", subFloorRho, 0.09, RemainderDirection{subFloorA, 0.03, 0.3});
    ASSERT_TRUE(belowFloor.has_value());
    EXPECT_EQ(belowFloor->route, excgrid::kRemainderRoutePathJet);
    EXPECT_EQ(belowFloor->reason, excgrid::kRemainderReasonNone);
    EXPECT_EQ(belowFloor->segments, 4);
    EXPECT_TRUE(std::isfinite(belowFloor->lower));
    EXPECT_LE(belowFloor->lower, 0.0);

    const auto atBoundary = XcRemainderLowerBound("pbe", 1e-6, 1e-12, {1e-6, 1e-7, 1e-6});
    ASSERT_TRUE(atBoundary.has_value());
    EXPECT_EQ(atBoundary->route, excgrid::kRemainderRouteRefused);
    EXPECT_EQ(atBoundary->reason, excgrid::kRemainderReasonDensityBoundary);
    EXPECT_DOUBLE_EQ(atBoundary->lower, 0.0);

    const auto crossing = XcRemainderLowerBound("pbe", 1e-6, 1e-12, {2e-6, 1e-7, 1e-6});
    ASSERT_TRUE(crossing.has_value());
    EXPECT_EQ(crossing->route, excgrid::kRemainderRouteRefused);
    EXPECT_EQ(crossing->reason, excgrid::kRemainderReasonDensityBoundary);

    // The legacy centred method remains selectable as a comparison baseline.
    const RemainderDirection direction{0.02, 0.05, 0.8};
    const auto pathJet = XcRemainderLowerBound(
        "pbe", 0.31, 0.7, direction,
        RemainderBoundOptions{6, 1e-14, 8, 8, excgrid::kRemainderMethodPathJet, 4, 4});
    const auto centred = XcRemainderLowerBound(
        "pbe", 0.31, 0.7, direction,
        RemainderBoundOptions{6, 1e-14, 8, 8, excgrid::kRemainderMethodCentred, 4, 4});
    ASSERT_TRUE(pathJet.has_value());
    ASSERT_TRUE(centred.has_value());
    EXPECT_EQ(pathJet->route, excgrid::kRemainderRoutePathJet);
    EXPECT_EQ(pathJet->segments, 4);
    EXPECT_EQ(centred->route, excgrid::kRemainderRouteCentred);
    EXPECT_EQ(centred->segments, 0);
    EXPECT_LE(pathJet->lower, 0.0);
    EXPECT_LE(centred->lower, 0.0);
    EXPECT_TRUE(std::isfinite(pathJet->lower));
    EXPECT_TRUE(std::isfinite(centred->lower));
    EXPECT_GE(pathJet->lower, centred->lower);

    for (const int order : {3, 4, 5, 6})
    {
        const auto pj = XcRemainderLowerBound(
            "pbe", 0.31, 0.7, direction,
            RemainderBoundOptions{order, 1e-14, 8, 8, excgrid::kRemainderMethodPathJet, 4, 4});
        const auto legacy = XcRemainderLowerBound(
            "pbe", 0.31, 0.7, direction,
            RemainderBoundOptions{order, 1e-14, 8, 8, excgrid::kRemainderMethodCentred, 4, 4});
        ASSERT_TRUE(pj.has_value());
        ASSERT_TRUE(legacy.has_value());
        EXPECT_EQ(pj->route, excgrid::kRemainderRoutePathJet);
        EXPECT_EQ(pj->segments, 4);
        EXPECT_EQ(legacy->route, excgrid::kRemainderRouteCentred);
        EXPECT_TRUE(std::isfinite(pj->lower));
        EXPECT_GE(pj->lower, legacy->lower) << "order=" << order;
    }

    for (const int segments : {2, 4, 8, 16})
    {
        const auto bound = XcRemainderLowerBound(
            "pbe", 0.31, 0.7, direction,
            RemainderBoundOptions{6, 1e-14, 8, 8, excgrid::kRemainderMethodPathJet, segments,
                                  segments});
        ASSERT_TRUE(bound.has_value());
        EXPECT_EQ(bound->route, excgrid::kRemainderRoutePathJet);
        EXPECT_EQ(bound->segments, segments);
        EXPECT_TRUE(std::isfinite(bound->lower));
        EXPECT_LE(bound->lower, 0.0);
        EXPECT_GE(bound->lower, centred->lower);
    }

    // The water worst point is where the legacy full-box bound dominates the
    // segmented path top coefficient; the returned path-jet bound must still
    // never lose to the centred bound.
    constexpr double kWaterRho = 0.00032693540457667244;
    constexpr double kWaterSigma = 6.613371100814796e-07;
    const RemainderDirection waterDirection{2.060325805814365e-06, 3.136229155005971e-06,
                                            0.0008132263584522329};
    for (const int order : {3, 4, 5, 6})
    {
        const auto pj = XcRemainderLowerBound(
            "pbe", kWaterRho, kWaterSigma, waterDirection,
            RemainderBoundOptions{order, 1e-14, 8, 8, excgrid::kRemainderMethodPathJet, 4, 4});
        const auto legacy = XcRemainderLowerBound(
            "pbe", kWaterRho, kWaterSigma, waterDirection,
            RemainderBoundOptions{order, 1e-14, 8, 8, excgrid::kRemainderMethodCentred, 4, 4});
        ASSERT_TRUE(pj.has_value());
        ASSERT_TRUE(legacy.has_value());
        EXPECT_EQ(pj->route, excgrid::kRemainderRoutePathJet);
        EXPECT_EQ(pj->segments, 4);
        EXPECT_EQ(legacy->route, excgrid::kRemainderRouteCentred);
        EXPECT_TRUE(std::isfinite(pj->lower));
        EXPECT_GE(pj->lower, legacy->lower) << "water order=" << order;
    }

    const auto fixed = XcRemainderLowerBound(
        "pbe", 0.31, 0.7, direction,
        RemainderBoundOptions{6, 1e-14, 8, 8, excgrid::kRemainderMethodPathJet, 2, 2});
    const auto adaptive = XcRemainderLowerBound(
        "pbe", 0.31, 0.7, direction,
        RemainderBoundOptions{6, 1e-14, 8, 8, excgrid::kRemainderMethodPathJet, 2, 8});
    ASSERT_TRUE(fixed.has_value());
    ASSERT_TRUE(adaptive.has_value());
    EXPECT_EQ(adaptive->route, excgrid::kRemainderRoutePathJet);
    EXPECT_EQ(fixed->segments, 2);
    EXPECT_GT(adaptive->segments, fixed->segments);
    EXPECT_EQ(adaptive->segments, 8);
    EXPECT_GT(adaptive->lower, fixed->lower);
}

TEST(XcRemainderPathJet, NonFinitePathTakesCaseB) {
    // Overflowing density/path pressure makes the path jet non-finite while
    // the value-only fallback remains finite on a strictly positive box.
    const auto fallback = XcRemainderLowerBound(
        "pbe", 1e-14, 1e-30, RemainderDirection{0.9e-14, 0.001, 1e-15});
    ASSERT_TRUE(fallback.has_value());
    EXPECT_EQ(fallback->route, excgrid::kRemainderRouteFallback);
    EXPECT_EQ(fallback->reason, excgrid::kRemainderReasonNone);
    EXPECT_EQ(fallback->segments, 0);
    EXPECT_TRUE(std::isfinite(fallback->lower));
    EXPECT_LE(fallback->lower, 0.0);

    // Regression for the non-finite path-coefficient handling: the path
    // coefficient overflows at this tiny-density box while the legacy box
    // coefficient stays finite.  The path route must fail to Case B rather
    // than report route 3 with the substituted box coefficient.
    const auto recovered = XcRemainderLowerBound(
        "pbe", 1e-14, 1e-20, RemainderDirection{1e-15, 1e-10, 1e-10});
    ASSERT_TRUE(recovered.has_value());
    EXPECT_EQ(recovered->route, excgrid::kRemainderRouteFallback);
    EXPECT_EQ(recovered->reason, excgrid::kRemainderReasonNone);
    EXPECT_EQ(recovered->segments, 0);
    EXPECT_TRUE(std::isfinite(recovered->lower));
    EXPECT_LE(recovered->lower, 0.0);

    // An underflowed-density point where both the path jet and the fallback
    // are non-finite must take the named non-finite refusal, not path jet.
    const auto refused = XcRemainderLowerBound(
        "pbe", 1e-300, 1e-300, RemainderDirection{0.9e-300, 1e-150, 1e-150});
    ASSERT_TRUE(refused.has_value());
    EXPECT_EQ(refused->route, excgrid::kRemainderRouteRefused);
    EXPECT_EQ(refused->reason, excgrid::kRemainderReasonNonFinite);
    EXPECT_EQ(refused->segments, 0);
    EXPECT_DOUBLE_EQ(refused->lower, 0.0);
}

TEST(XcRemainderPathJet, LegacyDiffuseRefusedPointsAreClassified) {
    constexpr std::size_t kExpected = 1239;
    ASSERT_EQ(sizeof(excgrid_test_data::kXcRemainderDiffuseRefused) /
                  sizeof(excgrid_test_data::kXcRemainderDiffuseRefused[0]),
              kExpected);
    int densityBoundary = 0;
    int strictlyPositive = 0;
    for (const auto& point : excgrid_test_data::kXcRemainderDiffuseRefused)
    {
        const auto bound = XcRemainderLowerBound(
            "pbe", point.rho, point.sigma,
            RemainderDirection{point.a, point.b, point.gradNorm});
        ASSERT_TRUE(bound.has_value());
        if (point.a >= point.rho)
        {
            ++densityBoundary;
            EXPECT_EQ(bound->route, excgrid::kRemainderRouteRefused);
            EXPECT_EQ(bound->reason, excgrid::kRemainderReasonDensityBoundary);
            EXPECT_DOUBLE_EQ(bound->lower, 0.0);
        } else
        {
            ++strictlyPositive;
            EXPECT_TRUE(std::isfinite(bound->lower));
            EXPECT_LE(bound->lower, 0.0);
            if (bound->route == excgrid::kRemainderRouteRefused)
            {
                EXPECT_EQ(bound->reason, excgrid::kRemainderReasonNonFinite);
            }
        }
    }
    EXPECT_EQ(densityBoundary + strictlyPositive, static_cast<int>(kExpected));
    EXPECT_EQ(strictlyPositive, 0);
}

TEST(XcRemainderPathJet, LdaBoundaryPointsRefuseDefaultAndLegacyCertifies) {
    constexpr std::size_t kExpected = 2;
    ASSERT_EQ(sizeof(excgrid_test_data::kXcRemainderLdaBoundary) /
                  sizeof(excgrid_test_data::kXcRemainderLdaBoundary[0]),
              kExpected);
    for (const auto& point : excgrid_test_data::kXcRemainderLdaBoundary)
    {
        EXPECT_GT(point.rho, 0.0);
        EXPECT_GT(point.a, point.rho);
        EXPECT_EQ(point.a_over_rho > 1.0, true);
        const auto defaultBound = XcRemainderLowerBound(
            "svwn", point.rho, 0.0, RemainderDirection{point.a, 0.0, 0.0});
        ASSERT_TRUE(defaultBound.has_value());
        EXPECT_EQ(defaultBound->route, excgrid::kRemainderRouteRefused);
        EXPECT_EQ(defaultBound->reason, excgrid::kRemainderReasonDensityBoundary);
        EXPECT_DOUBLE_EQ(defaultBound->lower, 0.0);

        const auto legacyBound = XcRemainderLowerBound(
            "svwn", point.rho, 0.0, RemainderDirection{point.a, 0.0, 0.0},
            RemainderBoundOptions{6, 1e-14, 8, 8, excgrid::kRemainderMethodCentred, 4, 4});
        ASSERT_TRUE(legacyBound.has_value());
        EXPECT_EQ(legacyBound->route, excgrid::kRemainderRouteFallback);
        EXPECT_TRUE(std::isfinite(legacyBound->lower));
        EXPECT_LE(legacyBound->lower, 0.0);
    }
}


TEST(XcRemainderTwoSided, RandomPathRemaindersLieInsideEnclosure) {
    std::mt19937_64 rng(0x5eed1234ULL);
    std::uniform_real_distribution<double> unit(0.0, 1.0);
    std::vector<double> logRho;
    for (int i = 0; i < 180; ++i)
    {
        logRho.push_back(std::pow(10.0, -6.0 + 6.0 * unit(rng)));
    }
    std::size_t inside = 0;
    for (const double rho : logRho)
    {
        const double g = std::pow(10.0, -2.0 + 2.5 * unit(rng));
        const double sigma = g * g;
        const double a = std::min(rho * (0.02 + 0.18 * unit(rng)), rho * 0.5);
        const double b = g * (0.01 + 0.09 * unit(rng));
        const auto bound = XcRemainderLowerBound(
            "pbe", rho, sigma, RemainderDirection{a, b, g},
            RemainderBoundOptions{6, 1e-14, 8, 8, excgrid::kRemainderMethodPathJet, 4, 4});
        ASSERT_TRUE(bound.has_value());
        if (bound->route == excgrid::kRemainderRouteRefused)
        {
            continue;
        }
        EXPECT_LE(bound->lower, bound->upper);
        const double f0 = std::abs(DoubleEnergy(rho, sigma));
        const double scale = std::max({1.0, f0, std::abs(bound->lower), std::abs(bound->upper)});
        for (const std::array<double, 3>& direction : std::array<std::array<double, 3>, 4>{
                 std::array<double, 3>{a, g * b, b * b},
                 std::array<double, 3>{-a, -g * b, b * b},
                 std::array<double, 3>{0.0, 0.0, b * b},
                 std::array<double, 3>{0.5 * a, 0.5 * g * b, 0.25 * b * b}})
        {
            if (rho + direction[0] <= 0.0)
            {
                continue;
            }
            const double r3 = ExactR3(rho, sigma, direction[0], direction[1], direction[2]);
            EXPECT_LE(bound->lower - 1e-9 * scale, r3)
                << "rho=" << rho << " sigma=" << sigma << " a=" << a << " b=" << b;
            EXPECT_GE(bound->upper + 1e-9 * scale, r3)
                << "rho=" << rho << " sigma=" << sigma << " a=" << a << " b=" << b
                << " upper=" << bound->upper << " r3=" << r3;
            ++inside;
        }
    }
    EXPECT_GT(inside, 600u);
}

TEST(XcRemainderTwoSided, OutwardRoundedRadiusRefusesTheDensityBoundary) {
    // The largest double below rho is widened by one ulp to rho itself, so the
    // path reaches zero density at this radius and must be refused as a
    // boundary case.  Without outward rounding, a < rho would stay eligible.
    const double rho = 1.0;
    const double a = std::nextafter(rho, 0.0);
    ASSERT_LT(a, rho);
    const auto bound = XcRemainderLowerBound(
        "pbe", rho, 0.4, RemainderDirection{a, 1e-3, std::sqrt(0.4)});
    ASSERT_TRUE(bound.has_value());
    EXPECT_EQ(bound->route, excgrid::kRemainderRouteRefused);
    EXPECT_EQ(bound->reason, excgrid::kRemainderReasonDensityBoundary);
    EXPECT_DOUBLE_EQ(bound->lower, 0.0);
    EXPECT_DOUBLE_EQ(bound->upper, 0.0);
    EXPECT_DOUBLE_EQ(bound->c2, 0.0);
}

TEST(XcRemainderTwoSided, C2TermMatchesLdaClosedFormAndZeroControl) {
    const double rho = 0.7;
    const double sigma = 0.0;
    RemainderDirection plain{1e-3, 0.0, 0.0};
    const auto withoutC2 = XcRemainderLowerBound("slater", rho, sigma, plain);
    ASSERT_TRUE(withoutC2.has_value());
    EXPECT_DOUBLE_EQ(withoutC2->c2, 0.0);

    RemainderDirection withC2 = plain;
    withC2.y1Density = 1e-3;
    withC2.y2Density = 2e-5;
    withC2.radius = 0.05;
    const auto bound = XcRemainderLowerBound("slater", rho, sigma, withC2);
    ASSERT_TRUE(bound.has_value());
    ASSERT_NE(bound->route, excgrid::kRemainderRouteRefused);
    EXPECT_GT(bound->c2, 0.0);

    // Slater energy density Cx rho^(4/3), Cx = -(3/4)(3/pi)^(1/3):
    // f_rr = (4/9) Cx rho^(-2/3), N11 = |f_rr|/2; gradient-block terms vanish.
    const double cx = -0.75 * std::cbrt(3.0 / std::numbers::pi);
    const double n11 = (2.0 / 9.0) * std::abs(cx) * std::pow(rho, -2.0 / 3.0);
    const double e = withC2.y2Density + withC2.radius * withC2.radius * withC2.y1Density;
    const double expected = n11 * (2.0 * withC2.y1Density * e + e * e);
    EXPECT_NEAR(bound->c2, expected, 1e-12 * expected + 1e-300);

    // The record check must refuse a point whose C2 was set to zero.
    const auto recordAccepts = [](const RemainderBound& value) { return value.c2 > 0.0; };
    EXPECT_FALSE(recordAccepts(*withoutC2));
    EXPECT_TRUE(recordAccepts(*bound));
}

TEST(XcRemainderTwoSided, PbeC2IncludesGradientBlocks) {
    const double rho = 0.31;
    const double sigma = 0.7;
    const double g = std::sqrt(sigma);
    RemainderDirection direction{0.02, 0.05, g};
    direction.y1Density = 1e-3;
    direction.y1Gradient = 2e-3;
    direction.y2Density = 3e-5;
    direction.y2Gradient = 4e-5;
    direction.radius = 1e-2;
    const auto bound = XcRemainderLowerBound("pbe", rho, sigma, direction);
    ASSERT_TRUE(bound.has_value());
    EXPECT_TRUE(std::isfinite(bound->c2));
    EXPECT_GT(bound->c2, 0.0);
}

TEST(XcEvaluationBounds, ZeroWidthIntervalsEncloseValuesAndDerivatives) {
    const double rho = 0.37;
    const double sigma = 0.52;
    auto bounds = XcPointEvaluationBounds("pbe", rho, sigma);
    ASSERT_TRUE(bounds.has_value());
    using T = Taylor2<double, 2>;
    const T point = excgrid::generated::PbeEnergy(T::Variable(rho, 0), T::Variable(sigma, 1));
    const double e = point.c[0];
    const double er = point.c[T::Index(1, 0)];
    const double es = point.c[T::Index(0, 1)];
    const double err = 2.0 * point.c[T::Index(2, 0)];
    const double ers = point.c[T::Index(1, 1)];
    const double ess = 2.0 * point.c[T::Index(0, 2)];
    EXPECT_LE(bounds->energyDensity.lo, e + 1e-15 * std::abs(e));
    EXPECT_GE(bounds->energyDensity.hi, e - 1e-15 * std::abs(e));
    EXPECT_LE(bounds->vRho.lo, er + 1e-14 * std::max(1.0, std::abs(er)));
    EXPECT_GE(bounds->vRho.hi, er - 1e-14 * std::max(1.0, std::abs(er)));
    EXPECT_LE(bounds->vSigma.lo, es + 1e-14 * std::max(1.0, std::abs(es)));
    EXPECT_GE(bounds->vSigma.hi, es - 1e-14 * std::max(1.0, std::abs(es)));
    EXPECT_LE(bounds->fRhoRho.lo, err + 1e-12 * std::max(1.0, std::abs(err)));
    EXPECT_GE(bounds->fRhoRho.hi, err - 1e-12 * std::max(1.0, std::abs(err)));
    EXPECT_LE(bounds->fRhoSigma.lo, ers + 1e-12 * std::max(1.0, std::abs(ers)));
    EXPECT_GE(bounds->fRhoSigma.hi, ers - 1e-12 * std::max(1.0, std::abs(ers)));
    EXPECT_LE(bounds->fSigmaSigma.lo, ess + 1e-12 * std::max(1.0, std::abs(ess)));
    EXPECT_GE(bounds->fSigmaSigma.hi, ess - 1e-12 * std::max(1.0, std::abs(ess)));
    EXPECT_TRUE(bounds->energyDensity.IsFinite());
    EXPECT_TRUE(bounds->vRho.IsFinite());
    EXPECT_TRUE(bounds->vSigma.IsFinite());
    EXPECT_TRUE(bounds->fRhoRho.IsFinite());
    EXPECT_TRUE(bounds->fRhoSigma.IsFinite());
    EXPECT_TRUE(bounds->fSigmaSigma.IsFinite());

    for (const std::string_view name : {"slater", "vwn5", "vwn3", "pw92", "svwn", "spw92"})
    {
        const auto lda = XcPointEvaluationBounds(name, rho, 0.0);
        ASSERT_TRUE(lda.has_value()) << name;
        EXPECT_TRUE(lda->energyDensity.IsFinite());
        EXPECT_TRUE(lda->fRhoRho.IsFinite());
    }
    EXPECT_EQ(XcPointEvaluationBounds("b3lyp", rho, sigma).error(),
              ErrorCode::kUnsupported);
    EXPECT_EQ(XcPointEvaluationBounds("nope", rho, sigma).error(),
              ErrorCode::kUnknownFunctional);
    EXPECT_EQ(XcPointEvaluationBounds("pbe", -1.0, sigma).error(),
              ErrorCode::kInvalidArgument);
    EXPECT_EQ(XcPointEvaluationBounds("pbe", rho, -1.0).error(),
              ErrorCode::kInvalidArgument);
}

} // namespace
