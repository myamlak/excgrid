// Spin-polarised interval-tier primitives and generated energy programs.

#include "../generated/lda_energy.hpp"
#include "../generated/pbe_energy.hpp"
#include "../generated/spin_lda_energy.hpp"
#include "../generated/spin_pbe_correlation.hpp"
#include "excgrid/interval/interval.hpp"
#include "excgrid/interval/taylor1.hpp"
#include "excgrid/interval/taylor2.hpp"

#include <cmath>
#include <cstddef>
#include <gtest/gtest.h>
#include <limits>

namespace {

using excgrid::numeric::Interval;
using excgrid::numeric::Taylor1;
using excgrid::numeric::Taylor2;

TEST(IntervalPrimitive, Expm1EnclosesEndpointValues) {
    for (const double x : {-10.0, -1.0, -1e-8, -1e-16, 0.0, 1e-16, 1e-8, 1.0, 10.0})
    {
        const Interval value = excgrid::numeric::expm1(Interval(x));
        const double exact = std::expm1(x);
        EXPECT_LE(value.lo, exact);
        EXPECT_GE(value.hi, exact);
        EXPECT_TRUE(value.IsFinite());
    }
    const Interval range = excgrid::numeric::expm1(Interval(-0.75, 0.75));
    EXPECT_LE(range.lo, std::expm1(-0.75));
    EXPECT_GE(range.hi, std::expm1(0.75));
    const double scalar = excgrid::numeric::expm1(0.25);
    EXPECT_EQ(scalar, std::expm1(0.25));
}

TEST(IntervalPrimitive, ExpM1Taylor1SeriesMatchesExponentialDerivatives) {
    using Jet = Taylor1<double, 6>;
    const double x0 = 1.3;
    const Jet x = Jet::Variable(x0);
    const Jet y = excgrid::numeric::expm1(x);
    const double e = std::exp(x0);
    EXPECT_DOUBLE_EQ(y.c[0], std::expm1(x0));
    double factorial = 1.0;
    for (int k = 1; k <= 6; ++k)
    {
        factorial *= static_cast<double>(k);
        EXPECT_NEAR(y.c[static_cast<std::size_t>(k)],
                    e / factorial,
                    1e-15 * std::max(1.0, std::abs(e / factorial)));
    }
}

TEST(IntervalPrimitive, ExpM1Taylor2SeriesMatchesExponentialDerivatives) {
    using Jet = Taylor2<double, 4>;
    const double x0 = -0.4;
    const Jet x = Jet::Variable(x0, 0) + Jet::Variable(0.0, 1);
    const Jet y = excgrid::numeric::expm1(x);
    const double e = std::exp(x0);
    EXPECT_DOUBLE_EQ(y.c[0], std::expm1(x0));
    double factorial[5] = {1.0, 1.0, 2.0, 6.0, 24.0};
    for (int i = 0; i <= 4; ++i)
    {
        for (int j = 0; i + j <= 4; ++j)
        {
            if (i + j == 0)
            {
                continue;
            }
            const double expected = e / (factorial[i] * factorial[j]);
            EXPECT_NEAR(y.c[Jet::Index(i, j)], expected, 1e-14 * std::max(1.0, std::abs(expected)));
        }
    }
}

TEST(IntervalPrimitive, SpinGuardAndSpinTinyEncloseBothConventions) {
    const double compiledGuard = 1.0 - 1e-16;
    EXPECT_EQ(excgrid::numeric::spin_guard<double>(), compiledGuard);
    const Interval guard = excgrid::numeric::spin_guard<Interval>();
    EXPECT_EQ(guard.hi, 1.0);
    EXPECT_EQ(guard.lo, 1.0 - std::ldexp(1.0, -53));
    const long double exactGuard = 1.0L - 1e-16L;
    EXPECT_LE(static_cast<long double>(guard.lo), exactGuard);
    EXPECT_GE(static_cast<long double>(guard.hi), exactGuard);

    const double compiledTiny = 1e-16;
    EXPECT_EQ(excgrid::numeric::spin_tiny<double>(), compiledTiny);
    const Interval tiny = excgrid::numeric::spin_tiny<Interval>();
    EXPECT_TRUE(tiny.IsFinite());
    EXPECT_GT(tiny.lo, 0.0);
    const long double exactTiny = 1e-16L;
    EXPECT_LE(static_cast<long double>(tiny.lo), exactTiny);
    EXPECT_GE(static_cast<long double>(tiny.hi), exactTiny);
}

TEST(XcSpinPrograms, LdaFixturesMatchHighPrecisionTable) {
    struct Row {
        double rhoA;
        double rhoB;
        double vwn5;
        double vwn3;
        double pw92;
    };

    const Row rows[] = {
        {0.5, 0.5, -0.0715926123067906597, -0.0918004225662869518, -0.0712003135983903252},
        {0.6, 0.4, -0.0706530883220097350, -0.0906628813441333842, -0.0702545713075142397},
        {0.9, 0.1, -0.0537984066465731812, -0.0722584218672016469, -0.0534540391391789027},
    };
    for (const Row& row : rows)
    {
        const double tolerance = 1e-13;
        EXPECT_NEAR(excgrid::generated::Vwn5CorrelationEnergySpin(row.rhoA, row.rhoB),
                    row.vwn5,
                    tolerance * std::max(1.0, std::abs(row.vwn5)));
        EXPECT_NEAR(excgrid::generated::Vwn3CorrelationEnergySpin(row.rhoA, row.rhoB),
                    row.vwn3,
                    tolerance * std::max(1.0, std::abs(row.vwn3)));
        EXPECT_NEAR(excgrid::generated::Pw92CorrelationEnergySpin(row.rhoA, row.rhoB),
                    row.pw92,
                    tolerance * std::max(1.0, std::abs(row.pw92)));
    }
}

TEST(XcSpinPrograms, OneSpinFixturesMatchHighPrecisionTable) {
    const double tolerance = 1e-13;
    EXPECT_NEAR(excgrid::generated::Vwn5CorrelationOneSpin(1.0), -0.0373592113165607127, tolerance);
    EXPECT_NEAR(excgrid::generated::Vwn3CorrelationOneSpin(1.0), -0.0586618119627831522, tolerance);
    EXPECT_NEAR(excgrid::generated::Pw92CorrelationOneSpin(1.0), -0.0374279447531902690, tolerance);
    EXPECT_NEAR(
        excgrid::generated::PbeCorrelationOneSpin(1.0, 0.05), -0.0372611100765838343, tolerance);
}

TEST(XcSpinPrograms, PbeFixturesMatchHighPrecisionTable) {
    struct Row {
        double rhoA;
        double rhoB;
        double expected;
    };

    const Row rows[] = {
        {0.5, 0.5, -0.0709890324029872838},
        {0.6, 0.4, -0.0700442468596988982},
        {0.9, 0.1, -0.0532618671811482605},
    };
    for (const Row& row : rows)
    {
        const double value = excgrid::generated::PbeCorrelationEnergySpin(row.rhoA, row.rhoB, 0.05);
        EXPECT_NEAR(value, row.expected, 1e-13 * std::max(1.0, std::abs(row.expected)));
    }
}

TEST(XcSpinPrograms, ClosedShellReductionMatchesClosedShellPrograms) {
    const double rho = 0.9;
    const double sigma = 0.27;
    const double tolerance = 1e-12;
    EXPECT_NEAR(excgrid::generated::Vwn5CorrelationEnergySpin(0.5 * rho, 0.5 * rho),
                excgrid::generated::Vwn5CorrelationEnergy(rho),
                tolerance *
                    std::max(1.0, std::abs(excgrid::generated::Vwn5CorrelationEnergy(rho))));
    EXPECT_NEAR(excgrid::generated::Vwn3CorrelationEnergySpin(0.5 * rho, 0.5 * rho),
                excgrid::generated::Vwn3CorrelationEnergy(rho),
                tolerance *
                    std::max(1.0, std::abs(excgrid::generated::Vwn3CorrelationEnergy(rho))));
    EXPECT_NEAR(excgrid::generated::Pw92CorrelationEnergySpin(0.5 * rho, 0.5 * rho),
                excgrid::generated::Pw92CorrelationEnergy(rho),
                tolerance *
                    std::max(1.0, std::abs(excgrid::generated::Pw92CorrelationEnergy(rho))));
    EXPECT_NEAR(excgrid::generated::SlaterExchangeEnergySpin(0.5 * rho, 0.5 * rho),
                excgrid::generated::SlaterExchangeEnergy(rho),
                tolerance * std::max(1.0, std::abs(excgrid::generated::SlaterExchangeEnergy(rho))));
    EXPECT_NEAR(excgrid::generated::SvwnEnergySpin(0.5 * rho, 0.5 * rho),
                excgrid::generated::SvwnEnergy(rho),
                tolerance * std::max(1.0, std::abs(excgrid::generated::SvwnEnergy(rho))));
    EXPECT_NEAR(excgrid::generated::Spw92EnergySpin(0.5 * rho, 0.5 * rho),
                excgrid::generated::Spw92Energy(rho),
                tolerance * std::max(1.0, std::abs(excgrid::generated::Spw92Energy(rho))));
    EXPECT_NEAR(excgrid::generated::PbeCorrelationEnergySpin(0.5 * rho, 0.5 * rho, sigma),
                excgrid::generated::PbeCorrelationEnergy(rho, sigma),
                1e-11 *
                    std::max(1.0, std::abs(excgrid::generated::PbeCorrelationEnergy(rho, sigma))));
}

TEST(XcSpinPrograms, IntervalEnclosuresContainFixtures) {
    const Interval rhoA(0.6);
    const Interval rhoB(0.4);
    const Interval vwn5 = excgrid::generated::Vwn5CorrelationEnergySpin(rhoA, rhoB);
    const Interval pbe = excgrid::generated::PbeCorrelationEnergySpin(rhoA, rhoB, Interval(0.05));
    EXPECT_LE(vwn5.lo, -0.0706530883220097350);
    EXPECT_GE(vwn5.hi, -0.0706530883220097350);
    EXPECT_LE(pbe.lo, -0.0700442468596988982);
    EXPECT_GE(pbe.hi, -0.0700442468596988982);
    EXPECT_TRUE(vwn5.IsFinite());
    EXPECT_TRUE(pbe.IsFinite());
}

TEST(XcSpinPrograms, WidePolarisedIntervalBoxStaysFiniteAndSound) {
    const Interval rhoA(1.442, 1.572);
    const Interval rhoB(0.076, 0.082);
    const Interval gamma(2.5, 3.0);
    const Interval vwn = excgrid::generated::Vwn5CorrelationEnergySpin(rhoA, rhoB);
    const Interval pw92 = excgrid::generated::Pw92CorrelationEnergySpin(rhoA, rhoB);
    const Interval pbe = excgrid::generated::PbeCorrelationEnergySpin(rhoA, rhoB, gamma);
    EXPECT_TRUE(vwn.IsFinite());
    EXPECT_TRUE(pw92.IsFinite());
    EXPECT_TRUE(pbe.IsFinite());
    for (const double a : {1.442, 1.572})
    {
        for (const double b : {0.076, 0.082})
        {
            for (const double gammaValue : {2.5, 3.0})
            {
                const double ePbe = excgrid::generated::PbeCorrelationEnergySpin(a, b, gammaValue);
                EXPECT_LE(pbe.lo, ePbe + 1e-12);
                EXPECT_GE(pbe.hi, ePbe - 1e-12);
                const double eVwn = excgrid::generated::Vwn5CorrelationEnergySpin(a, b);
                EXPECT_LE(vwn.lo, eVwn + 1e-12);
                EXPECT_GE(vwn.hi, eVwn - 1e-12);
                const double ePw = excgrid::generated::Pw92CorrelationEnergySpin(a, b);
                EXPECT_LE(pw92.lo, ePw + 1e-12);
                EXPECT_GE(pw92.hi, ePw - 1e-12);
            }
        }
    }
}

TEST(XcSpinPrograms, MinorityFractionOneEminus16UsesTwoSpinProgram) {
    const double rhoA = 1.0 - 1e-16;
    const double rhoB = 1e-16;
    const double twoSpin = excgrid::generated::PbeCorrelationEnergySpin(rhoA, rhoB, 0.0);
    const double oneSpin = excgrid::generated::PbeCorrelationOneSpin(1.0, 0.0);
    EXPECT_TRUE(std::isfinite(twoSpin));
    EXPECT_NEAR(twoSpin, oneSpin, 1e-9);
}

TEST(XcSpinPrograms, AlgebraicSpinInvariants) {
    // 1 - z^4 = uB (1 + z)(1 + z^2) over positive spin densities.
    const double densities[][2] = {{0.5, 0.5}, {0.6, 0.4}, {0.9, 0.1}, {1.37, 0.23}, {0.02, 0.71}};
    for (const auto& pair : densities)
    {
        const double rho = pair[0] + pair[1];
        const double uB = 2.0 * pair[1] / rho;
        const double z = (pair[0] - pair[1]) / rho;
        const double factored = uB * (1.0 + z) * (1.0 + z * z);
        const double direct = 1.0 - z * z * z * z;
        EXPECT_NEAR(factored, direct, 1e-13 * std::max(1.0, std::abs(direct)));
    }
    // Even spin interpolation: swapping the channels leaves every generated
    // correlation energy density unchanged.
    for (const std::string_view name : {"vwn5", "vwn3", "pw92"})
    {
        const auto eval = [name](double a, double b) {
            if (name == "vwn5")
            {
                return excgrid::generated::Vwn5CorrelationEnergySpin(a, b);
            }
            if (name == "vwn3")
            {
                return excgrid::generated::Vwn3CorrelationEnergySpin(a, b);
            }
            return excgrid::generated::Pw92CorrelationEnergySpin(a, b);
        };
        const double direct = eval(0.63, 0.27);
        const double swapped = eval(0.27, 0.63);
        EXPECT_NEAR(direct, swapped, 1e-13 * std::max(1.0, std::abs(direct))) << name;
    }
    EXPECT_NEAR(
        excgrid::generated::PbeCorrelationEnergySpin(0.63, 0.27, 0.05),
        excgrid::generated::PbeCorrelationEnergySpin(0.27, 0.63, 0.05),
        1e-13 * std::max(1.0,
                         std::abs(excgrid::generated::PbeCorrelationEnergySpin(0.63, 0.27, 0.05))));
    // Compressed PBE correlation at gamma = 0 reduces to the closed-shell
    // PBE LDA value; the equal-spin branch is the closed-shell program.
    const double rho = 0.9;
    const double gammaZeroSpin =
        excgrid::generated::PbeCorrelationEnergySpin(0.5 * rho, 0.5 * rho, 0.0);
    const double gammaZeroClosed = excgrid::generated::PbeCorrelationEnergy(rho, 0.0);
    EXPECT_NEAR(gammaZeroSpin, gammaZeroClosed, 1e-11 * std::max(1.0, std::abs(gammaZeroClosed)));
}
} // namespace
