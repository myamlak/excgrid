// The short-range Becke 88 exchange at omega = 0.33: the kernel
// against the 50-digit mpmath oracle (the branch switch a = 1 swept densely),
// the branches of the attenuation function, and the limits of omega.

#include "data/generated/sr_b88_switch_oracle.hpp"
#include "excgrid/kernel.hpp"
#include "excgrid/vector.hpp"
#include "kernel_functions.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <gtest/gtest.h>

namespace {

constexpr double kPi = 3.14159265358979323846;

void ExpectTierOne(double got, double reference, const char* label, int row) {
    const double slack = std::max(1e-12 * std::abs(reference), 1e-14);
    EXPECT_LE(std::abs(got - reference), slack)
        << "row " << row << " " << label << ": got " << got << ", oracle " << reference;
}

/// One spin of a header-only exchange functional: the energy density and its
/// derivatives by the density and by sigma.
template <class F>
std::array<double, 3> SpinChannel(const F& functional, double rho, double sigma) {
    const double zero = 0.0;
    const std::array<const double*, 5> inputs{&rho, &zero, &sigma, &zero, &zero};
    std::array<double, 6> values{};
    excgrid::vector::EvaluateOpenShell<1>(
        functional, inputs.data(), excgrid::vector::Block{values.data(), 1}, 1);
    return {values[0], values[1], values[3]};
}

} // namespace

TEST(SrB88Test, TheKernelMatchesTheHighPrecisionOracle) {
    for (std::size_t row = 0; row < excgrid::test::kSrB88OracleRows; ++row)
    {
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

TEST(SrB88Test, TheAttenuationBranchesAgreeAtTheSwitch) {
    // The closed form ends at a = 1/4, where the series starts.
    const auto below = excgrid::vector::ShortRangeAttenuation(
        excgrid::vector::ScalarPack(std::nextafter(0.25, 0.0)));
    const auto above = excgrid::vector::ShortRangeAttenuation(excgrid::vector::ScalarPack(0.25));
    EXPECT_NEAR(below.value.value, above.value.value, 1e-14 * above.value.value);
    EXPECT_NEAR(below.first.value, above.first.value, 1e-13 * std::abs(above.first.value));
    EXPECT_NEAR(below.second.value, above.second.value, 1e-12);
    EXPECT_NEAR(below.third.value, above.third.value, 1e-10);
}

TEST(SrB88Test, ASmallRangeParameterGivesTheFullBecke88Exchange) {
    // F(a) = 1 - (8/3) sqrt(pi) a + ..., so the difference is linear in omega.
    for (const double rho : {1e-3, 0.31, 20.0})
    {
        const double sigma = 0.5 * std::pow(rho, 8.0 / 3.0);
        const auto full = SpinChannel(excgrid::vector::Becke88Exchange{}, rho, sigma);
        const auto screened =
            SpinChannel(excgrid::vector::ShortRangeBecke88Exchange{1e-9}, rho, sigma);

        for (std::size_t i = 0; i < full.size(); ++i)
        {
            EXPECT_NEAR(screened[i], full[i], 1e-7 * std::abs(full[i])) << rho << " " << i;
        }
    }
}

TEST(SrB88Test, ALargeRangeParameterFollowsTheContactLimit) {
    // For large a, a^2 F(a) -> 1/36, so e -> -(pi / (2 omega^2)) rho^2.
    const double omega = 1e4;
    const auto channel = SpinChannel(excgrid::vector::ShortRangeBecke88Exchange{omega}, 0.5, 0.1);
    EXPECT_NEAR(channel[0], -kPi / (2.0 * omega * omega) * 0.25, 1e-6 * std::abs(channel[0]));
    EXPECT_NEAR(channel[1], -kPi / (omega * omega) * 0.5, 1e-6 * std::abs(channel[1]));
}

TEST(SrB88Test, TheSpinChannelsAreSeparable) {
    const double rho = 0.4;
    const double sigma = 0.3;
    const excgrid::XcKernelValue alpha_only =
        excgrid::SrBecke88ExchangeW033(rho, 0.0, sigma, 0.0, 0.0);
    const excgrid::XcKernelValue beta_only =
        excgrid::SrBecke88ExchangeW033(0.0, rho, 0.0, 0.0, sigma);
    const excgrid::XcKernelValue pair = excgrid::SrBecke88ExchangeW033(0.4, 0.2, 0.3, 0.05, 0.1);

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
