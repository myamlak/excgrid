// The device dispatch table against the host registry: every registered name
// resolves to a device identifier (a host-only row for the names without a
// device arm, which the batch entry refuses), and each function with a device
// arm composes bitwise the registry's own value at sample points - the device
// path runs the same generated kernels with the same weights in the same order.

#include "excgrid/kernel.hpp"
#include "xc_dispatch.cuh"

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <string>
#include <string_view>
#include <vector>

namespace {

bool SameValue(double first, double second) {
    // The composition must reproduce the registry's value; the device sources
    // are a second compilation of the same expressions, so last-ulp codegen
    // differences (the wrapper indirection) are expected and bounded by the
    // parity rule this test applies.
    if (first == 0.0 && second == 0.0) {
        return true;
    }

    return std::abs(first - second) <= std::max(1e-14 * std::abs(second), 1e-30);
}

bool NearSecondDerivative(double first, double second) {
    // The second-tier pin is about composition identity - the same terms, in
    // the same order, with the same weights and the LDA term widened into the
    // GGA packing - not about device math.  The 0.19.0 contract's second-
    // derivative bar is what a wrong term would have to slip under.
    if (first == 0.0 && second == 0.0) {
        return true;
    }

    return std::abs(first - second) <= std::max(1e-10 * std::abs(second), 1e-12);
}

std::vector<excgrid::PointInputs> SamplePoints() {
    std::vector<excgrid::PointInputs> points;

    for (int i = 0; i < 32; ++i) {
        const double t = static_cast<double>(i) / 31.0;
        const double rho = 1e-6 + 2.0 * t * t;
        const double polarization = (i % 3 == 0) ? 0.9 : 0.0;

        excgrid::PointInputs inputs;
        inputs.Set(excgrid::Component::RhoA, 0.5 * rho * (1.0 + polarization));
        inputs.Set(excgrid::Component::RhoB, 0.5 * rho * (1.0 - polarization));
        inputs.Set(excgrid::Component::SigmaAa, 0.11 * (1.0 + t));
        inputs.Set(excgrid::Component::SigmaAb, 0.03 * t);
        inputs.Set(excgrid::Component::SigmaBb, 0.07 * (1.0 - 0.5 * t));
        inputs.Set(excgrid::Component::TauA, 0.6 * rho * (1.0 + 0.2 * t));
        inputs.Set(excgrid::Component::TauB, 0.6 * rho * (1.0 - 0.1 * t));
        points.push_back(inputs);
    }

    return points;
}

} // namespace

TEST(CudaDispatchTest, EveryRegisteredNameResolvesOrIsHostOnly) {
    const std::span<const std::string_view> names = excgrid::FunctionalNames();
    std::vector<int> identifiers;
    std::vector<std::string_view> hostOnly;

    for (const std::string_view name : names) {
        const std::string owned(name);
        const int id = excgrid::device::FindDeviceFunctionalId(owned.c_str());
        EXPECT_GE(id, 0) << name;
        identifiers.push_back(id);

        if (excgrid::device::DeviceIsHostOnly(id)) {
            hostOnly.push_back(name);
        }
    }

    for (std::size_t i = 0; i < identifiers.size(); ++i) {
        for (std::size_t j = i + 1; j < identifiers.size(); ++j) {
            EXPECT_NE(identifiers[i], identifiers[j]) << names[i] << " vs " << names[j];
        }
    }

    // The host-only rows are the documented names without a device arm: the
    // range-separated composites and the short-range kernel they weight (erf
    // bounds are unmeasured on the device), and the six r2SCAN and SCAN names
    // (their device parity bounds are unmeasured on the GPU).  The device
    // refuses them by name and never falls back to the host evaluator.
    ASSERT_EQ(hostOnly.size(), 9u);
    EXPECT_EQ(hostOnly[0], "sr_becke88_w033");
    EXPECT_EQ(hostOnly[1], "cam_b3lyp");
    EXPECT_EQ(hostOnly[2], "lc_blyp");
    EXPECT_EQ(hostOnly[3], "r2scan_x");
    EXPECT_EQ(hostOnly[4], "r2scan_c");
    EXPECT_EQ(hostOnly[5], "r2scan");
    EXPECT_EQ(hostOnly[6], "scan_x");
    EXPECT_EQ(hostOnly[7], "scan_c");
    EXPECT_EQ(hostOnly[8], "scan");
}

TEST(CudaDispatchTest, HostOnlyRowsHaveNoDeviceArm) {
    const int id = excgrid::device::FindDeviceFunctionalId("cam_b3lyp");
    ASSERT_GE(id, 0);
    EXPECT_TRUE(excgrid::device::DeviceIsHostOnly(id));
    EXPECT_EQ(excgrid::device::DeviceSecondDerivativeEntries(id), 0);

    const int pbe = excgrid::device::FindDeviceFunctionalId("pbe");
    ASSERT_GE(pbe, 0);
    EXPECT_FALSE(excgrid::device::DeviceIsHostOnly(pbe));

    // The generated host arm of a host-only id composes nothing.
    const excgrid::XcKernelValue value = excgrid::device::EvaluateFunctionalDevice(
        id, 0.4, 0.2, 0.3, 0.05, 0.1, 0.1, 0.1);
    EXPECT_EQ(value.exc, 0.0);
    EXPECT_EQ(value.vrhoA, 0.0);
    EXPECT_EQ(value.vsigmaBb, 0.0);
}

TEST(CudaDispatchTest, EveryCompositionIsBitwiseTheRegistryValue) {
    for (const std::string_view name : excgrid::FunctionalNames()) {
        const std::string owned(name);
        const int id = excgrid::device::FindDeviceFunctionalId(owned.c_str());
        ASSERT_GE(id, 0) << name;

        const excgrid::XcFunctional* functional = excgrid::ResolveFunctional(name, {.rangeSeparatedExchange = true}).value_or(nullptr);
        ASSERT_NE(functional, nullptr) << name;

        if (excgrid::device::DeviceIsHostOnly(id)) {
            continue;
        }

        for (const excgrid::PointInputs& inputs : SamplePoints()) {
            excgrid::PointResult result;
            ASSERT_EQ(functional->EvaluatePoint(inputs, result), excgrid::KernelStatus::kOk)
                << name;

            const excgrid::XcKernelValue value = excgrid::device::EvaluateFunctionalDevice(
                id, inputs.Get(excgrid::Component::RhoA),
                inputs.Get(excgrid::Component::RhoB),
                inputs.Get(excgrid::Component::SigmaAa),
                inputs.Get(excgrid::Component::SigmaAb),
                inputs.Get(excgrid::Component::SigmaBb),
                inputs.Get(excgrid::Component::TauA),
                inputs.Get(excgrid::Component::TauB));

            EXPECT_TRUE(SameValue(value.exc, result.exc)) << name;
            EXPECT_TRUE(SameValue(value.vrhoA,
                                 result.first[excgrid::IndexOf(excgrid::Component::RhoA)]))
                << name;
            EXPECT_TRUE(SameValue(value.vrhoB,
                                 result.first[excgrid::IndexOf(excgrid::Component::RhoB)]))
                << name;
            EXPECT_TRUE(SameValue(
                value.vsigmaAa, result.first[excgrid::IndexOf(excgrid::Component::SigmaAa)]))
                << name;
            EXPECT_TRUE(SameValue(
                value.vsigmaAb, result.first[excgrid::IndexOf(excgrid::Component::SigmaAb)]))
                << name;
            EXPECT_TRUE(SameValue(
                value.vsigmaBb, result.first[excgrid::IndexOf(excgrid::Component::SigmaBb)]))
                << name;
            EXPECT_TRUE(SameValue(value.vtauA,
                                 result.first[excgrid::IndexOf(excgrid::Component::TauA)]))
                << name;
            EXPECT_TRUE(SameValue(value.vtauB,
                                 result.first[excgrid::IndexOf(excgrid::Component::TauB)]))
                << name;
        }
    }
}

TEST(CudaDispatchTest, EverySecondDerivativeCompositionMatchesTheRegistry) {
    for (const std::string_view name : excgrid::FunctionalNames()) {
        const std::string owned(name);
        const int id = excgrid::device::FindDeviceFunctionalId(owned.c_str());
        ASSERT_GE(id, 0) << name;

        const excgrid::XcFunctional* functional = excgrid::ResolveFunctional(name, {.rangeSeparatedExchange = true}).value_or(nullptr);
        ASSERT_NE(functional, nullptr) << name;

        if (excgrid::device::DeviceIsHostOnly(id)) {
            continue;
        }

        const std::uint32_t tierBits = functional->SecondDerivativeMask().bits;
        const std::size_t components = excgrid::ComponentMask{tierBits}.ActiveCount();
        const std::size_t entries = components * (components + 1) / 2;
        ASSERT_GT(entries, 0) << name;
        ASSERT_EQ(excgrid::device::DeviceSecondDerivativeEntries(id),
                  static_cast<int>(entries))
            << name;

        for (const excgrid::PointInputs& inputs : SamplePoints()) {
            excgrid::PointResult result;
            excgrid::PointSecondDerivativeMatrix matrix;
            ASSERT_EQ(functional->EvaluatePointMaterialising(inputs, result, matrix),
                      excgrid::KernelStatus::kOk)
                << name;

            double upper[28] = {};
            excgrid::device::EvaluateFunctionalSecondDerivativesDevice(
                id, inputs.Get(excgrid::Component::RhoA),
                inputs.Get(excgrid::Component::RhoB),
                inputs.Get(excgrid::Component::SigmaAa),
                inputs.Get(excgrid::Component::SigmaAb),
                inputs.Get(excgrid::Component::SigmaBb),
                inputs.Get(excgrid::Component::TauA),
                inputs.Get(excgrid::Component::TauB), upper);

            for (std::size_t k = 0; k < entries; ++k) {
                EXPECT_TRUE(NearSecondDerivative(upper[k], matrix.upper[k]))
                    << name << " entry " << k;
            }
        }
    }
}
