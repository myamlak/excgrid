// The interval-tier XC remainder enclosure: rounding and Taylor arithmetic,
// the public bound API, coverage refusals, and a small V1 path-integral check.

#include "excgrid/error.hpp"
#include "excgrid/kernel.hpp"
#include "excgrid/interval/interval.hpp"
#include "excgrid/interval/taylor2.hpp"
#include "excgrid/xc_remainder.hpp"

#include "../generated/lda_energy.hpp"
#include "../generated/pbe_energy.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <string_view>
#include <vector>

#include <gtest/gtest.h>

namespace {

using excgrid::ErrorCode;
using excgrid::RemainderBound;
using excgrid::RemainderBoundOptions;
using excgrid::RemainderDirection;
using excgrid::XcIntervalTierVersion;
using excgrid::XcRemainderLowerBound;
using excgrid::XcRemainderLowerBoundBatch;
using excgrid::numeric::Interval;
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
        0.009219682876640375, 0.0479413718147626, 0.11504866290284798, 0.19616157779240715,
        0.2836771204454519, 0.3723132654424968, 0.6276867345575032, 0.7163228795545481,
        0.8038384222075929, 0.884951337097152, 0.9520586281852374, 0.9907803171233596};
    static constexpr std::array<double, 12> kWeights = {
        0.023587668193255913, 0.053469662997659215, 0.08003916427167312, 0.10158371336153296,
        0.11674626826917741, 0.1245735229067014, 0.1245735229067014, 0.11674626826917741,
        0.10158371336153296, 0.08003916427167312, 0.053469662997659215, 0.023587668193255913};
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
    EXPECT_FALSE(XcIntervalTierVersion().empty());
    const auto bound = XcRemainderLowerBound("pbe", 0.0, 0.0, {0.0, 0.0, 0.0});
    ASSERT_TRUE(bound.has_value());
    EXPECT_DOUBLE_EQ(bound->lower, 0.0);
    EXPECT_EQ(bound->route, excgrid::kRemainderRouteCentred);
    const auto movingDensity = XcRemainderLowerBound("pbe", 0.0, 0.0, {1e-3, 1e-3, 0.0});
    ASSERT_TRUE(movingDensity.has_value());
    EXPECT_EQ(movingDensity->route, excgrid::kRemainderRouteRefused);
    EXPECT_LE(movingDensity->lower, 0.0);
    const auto movingGradient = XcRemainderLowerBound("pbe", 0.0, 0.7, {0.0, 1e-3, 0.8});
    ASSERT_TRUE(movingGradient.has_value());
    EXPECT_EQ(movingGradient->route, excgrid::kRemainderRouteRefused);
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
                                            RemainderBoundOptions{6, 1e-14, 8, 33}})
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
                 std::array<double, 3>{a, g * b, 0.0},
                 std::array<double, 3>{-a, -g * b, 0.0},
                 std::array<double, 3>{0.0, 0.0, b * b},
                 std::array<double, 3>{0.5 * a, 0.25 * g * b, 0.5 * b * b}})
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
                 std::array<double, 3>{a, g * b, 0.0},
                 std::array<double, 3>{-a, -g * b, 0.0},
                 std::array<double, 3>{0.0, 0.0, b * b},
                 std::array<double, 3>{0.5 * a, 0.25 * g * b, 0.5 * b * b}})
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

} // namespace
