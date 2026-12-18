// The short-range Becke 88 exchange at omega = 0.33: the generated kernel
// against the 50-digit mpmath oracle (the branch switch a = 1 swept densely),
// the sigma-bracket helper branches, and the omega = 0 limit.

#include "data/generated/sr_b88_switch_oracle.hpp"
#include "excgrid/internal/sr_b88_sigma.hpp"
#include "excgrid/kernel.hpp"
#include "excgrid/kernels.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>

namespace excgrid {
// Test-only omega = 0 generation of the kernel source (tools/gen_sr_b88_omega0_test.py).
XcKernelValue SrBecke88ExchangeW0Test(double rhoA, double rhoB, double sigmaAa, double sigmaAb,
                                      double sigmaBb);
} // namespace excgrid

namespace {

constexpr double kPi = 3.14159265358979323846;

// The tier-1 contract bar, as the numeric-contract comparator states it.
void ExpectTierOne(double got, double reference, const char* label, int row) {
    const double slack = std::max(1e-12 * std::abs(reference), 1e-14);
    EXPECT_LE(std::abs(got - reference), slack)
        << "row " << row << " " << label << ": got " << got << ", oracle " << reference;
}

double B88SpinChannelEnergy(double rho, double sigma) {
    const double tiny = 1e-16;
    const double beta = 0.0042;
    const double x = std::sqrt(sigma) / std::pow(rho + tiny, 4.0 / 3.0);
    const double g = -1.5 * std::cbrt(3.0 / (4.0 * kPi))
                     - beta * x * x / (1.0 + 6.0 * beta * x * std::asinh(x));
    return std::pow(rho, 4.0 / 3.0) * g;
}

} // namespace

TEST(SrB88Test, TheKernelMatchesTheHighPrecisionOracle) {
    for (std::size_t row = 0; row < excgrid::test::kSrB88OracleRows; ++row) {
        const excgrid::test::SrB88OracleRow& expected = excgrid::test::kSrB88Oracle[row];
        const excgrid::XcKernelValue value = excgrid::SrBecke88ExchangeW033(
            expected.rhoA, expected.rhoB, expected.sigmaAa, expected.sigmaAb, expected.sigmaBb);

        ExpectTierOne(value.exc, expected.exc, "exc", static_cast<int>(row));
        ExpectTierOne(value.vrhoA, expected.vrhoA, "vrhoA", static_cast<int>(row));
        ExpectTierOne(value.vrhoB, expected.vrhoB, "vrhoB", static_cast<int>(row));
        ExpectTierOne(value.vsigmaAa, expected.vsigmaAa, "vsigmaAa", static_cast<int>(row));
        ExpectTierOne(value.vsigmaAb, 0.0, "vsigmaAb", static_cast<int>(row));
        ExpectTierOne(value.vsigmaBb, expected.vsigmaBb, "vsigmaBb", static_cast<int>(row));
        EXPECT_EQ(value.vsigmaAb, 0.0) << "row " << row;
    }
}

TEST(SrB88Test, TheSigmaBracketBranchesAgreeAtTheSwitch) {
    using excgrid::internal::SrB88B0;
    using excgrid::internal::SrB88B0Closed;
    using excgrid::internal::SrB88B0Series;
    using excgrid::internal::SrB88B1;
    using excgrid::internal::SrB88B1Closed;
    using excgrid::internal::SrB88B1Series;
    using excgrid::internal::SrB88B2;
    using excgrid::internal::SrB88B2Closed;
    using excgrid::internal::SrB88B2Series;

    // The sigma-bracket branches agree at the switch a = 0.5 (t = 1).
    EXPECT_NEAR(SrB88B0Closed(0.5), SrB88B0Series(1.0), 1e-13 * std::abs(SrB88B0Series(1.0)));
    EXPECT_NEAR(SrB88B1Closed(0.5), SrB88B1Series(1.0), 1e-13 * std::abs(SrB88B1Series(1.0)));
    EXPECT_NEAR(SrB88B2Closed(0.5), SrB88B2Series(1.0), 1e-13 * std::abs(SrB88B2Series(1.0)));

    // The switch itself is at a = 0.5: below it the closed form, at and above
    // it the series.
    EXPECT_EQ(SrB88B0(0.499), SrB88B0Closed(0.499));
    EXPECT_EQ(SrB88B0(0.5), SrB88B0Series(1.0));
    EXPECT_EQ(SrB88B1(2.0), SrB88B1Series(0.25));
    EXPECT_EQ(SrB88B2(2.0), SrB88B2Series(0.25));

    // At a = 0 the bracket is F(0) = 1, its slope is (3/2) F'(0) = -4 sqrt(pi),
    // and its curvature is 2 F''(0) = 32.
    EXPECT_EQ(SrB88B0(0.0), 1.0);
    EXPECT_NEAR(SrB88B1(0.0), -4.0 * std::sqrt(kPi), 1e-14);
    EXPECT_DOUBLE_EQ(SrB88B2(0.0), 32.0);
}

TEST(SrB88Test, TheTestOnlyGenerationAtOmegaZeroIsTheB88Kernel) {
    // Evidence channel E: the same kernel source generated once with hOmega := 0
    // (tools/gen_sr_b88_omega0_test.py, first-derivative tier) equals Becke88Exchange
    // on every oracle point within the tier-1 bar.
    for (std::size_t row = 0; row < excgrid::test::kSrB88OracleRows; ++row) {
        const excgrid::test::SrB88OracleRow& p = excgrid::test::kSrB88Oracle[row];
        const excgrid::XcKernelValue zero =
            excgrid::SrBecke88ExchangeW0Test(p.rhoA, p.rhoB, p.sigmaAa, p.sigmaAb, p.sigmaBb);
        const excgrid::XcKernelValue b88 =
            excgrid::Becke88Exchange(p.rhoA, p.rhoB, p.sigmaAa, p.sigmaAb, p.sigmaBb);
        ExpectTierOne(zero.exc, b88.exc, "exc", static_cast<int>(row));
        ExpectTierOne(zero.vrhoA, b88.vrhoA, "vrhoA", static_cast<int>(row));
        ExpectTierOne(zero.vrhoB, b88.vrhoB, "vrhoB", static_cast<int>(row));
        ExpectTierOne(zero.vsigmaAa, b88.vsigmaAa, "vsigmaAa", static_cast<int>(row));
        ExpectTierOne(zero.vsigmaBb, b88.vsigmaBb, "vsigmaBb", static_cast<int>(row));
        EXPECT_EQ(zero.vsigmaAb, b88.vsigmaAb) << "row " << row;
    }
}

TEST(SrB88Test, AtOmegaZeroTheChannelIsTheB88Channel) {
    // a -> 0 is omega -> 0: F(0) = 1 and the sigma bracket B0(0) = 1, so the
    // short-range channel at zero range separation is the B88 spin channel.
    const double rho = 0.31;
    const double sigma = 0.07;
    const double channel = B88SpinChannelEnergy(rho, sigma);
    const excgrid::XcKernelValue b88 =
        excgrid::Becke88Exchange(rho, 0.0, sigma, 0.0, 0.0);
    EXPECT_NEAR(channel, b88.exc, 1e-14 * std::abs(b88.exc));
    EXPECT_NEAR(channel * excgrid::internal::SrB88B0(0.0), b88.exc,
                1e-14 * std::abs(b88.exc));
}

TEST(SrB88Test, TheSpinChannelsAreSeparable) {
    const double rho = 0.4;
    const double sigma = 0.3;
    const excgrid::XcKernelValue alpha_only =
        excgrid::SrBecke88ExchangeW033(rho, 0.0, sigma, 0.0, 0.0);
    const excgrid::XcKernelValue beta_only =
        excgrid::SrBecke88ExchangeW033(0.0, rho, 0.0, 0.0, sigma);
    const excgrid::XcKernelValue pair =
        excgrid::SrBecke88ExchangeW033(0.4, 0.2, 0.3, 0.05, 0.1);

    EXPECT_DOUBLE_EQ(alpha_only.exc, beta_only.exc);
    EXPECT_DOUBLE_EQ(alpha_only.vrhoA, beta_only.vrhoB);
    EXPECT_DOUBLE_EQ(alpha_only.vsigmaAa, beta_only.vsigmaBb);
    EXPECT_EQ(alpha_only.vrhoB, 0.0);
    EXPECT_EQ(alpha_only.vsigmaAb, 0.0);
    EXPECT_EQ(alpha_only.vsigmaBb, 0.0);

    const excgrid::XcKernelValue alpha_part =
        excgrid::SrBecke88ExchangeW033(0.4, 0.0, 0.3, 0.0, 0.0);
    const excgrid::XcKernelValue beta_part =
        excgrid::SrBecke88ExchangeW033(0.0, 0.2, 0.0, 0.0, 0.1);
    EXPECT_NEAR(pair.exc, alpha_part.exc + beta_part.exc, 1e-15 * std::abs(pair.exc));
    EXPECT_DOUBLE_EQ(pair.vrhoA, alpha_part.vrhoA);
    EXPECT_DOUBLE_EQ(pair.vrhoB, beta_part.vrhoB);
    EXPECT_DOUBLE_EQ(pair.vsigmaAa, alpha_part.vsigmaAa);
    EXPECT_DOUBLE_EQ(pair.vsigmaBb, beta_part.vsigmaBb);
    EXPECT_EQ(pair.vsigmaAb, 0.0);
}
