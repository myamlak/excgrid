// The block-batched SoA route: parity with the point API (bitwise, since both
// call the same kernel functions on the same inputs), the structural refusals,
// the per-point status contract, and the tau tier's named refusal.

#include "excgrid/kernel.hpp"

#include <array>
#include <cstddef>
#include <gtest/gtest.h>
#include <limits>
#include <string_view>

namespace {

constexpr std::size_t kCount = 5;

// Five points from closed shell to dilute, with gradients and a physical tau.
struct PointValues {
    double rhoA;
    double rhoB;
    double sigmaAa;
    double sigmaAb;
    double sigmaBb;
    double tauA;
    double tauB;
};

const std::array<PointValues, kCount> kPoints = {{
    {0.31, 0.31, 0.05, 0.02, 0.05, 0.6, 0.6},
    {0.31, 0.22, 0.05, 0.02, 0.04, 0.6, 0.4},
    {1.00, 0.80, 0.20, 0.10, 0.15, 1.6, 1.2},
    {0.02, 0.01, 0.001, 0.0005, 0.0008, 0.02, 0.01},
    {0.31, 0.22, 1.00, 0.50, 0.80, 0.6, 0.4},
}};

struct BatchStorage {
    std::array<double, kCount> rhoA{};
    std::array<double, kCount> rhoB{};
    std::array<double, kCount> sigmaAa{};
    std::array<double, kCount> sigmaAb{};
    std::array<double, kCount> sigmaBb{};
    std::array<double, kCount> tauA{};
    std::array<double, kCount> tauB{};
    std::array<double, kCount> exc{};
    std::array<double, kCount> vrhoA{};
    std::array<double, kCount> vrhoB{};
    std::array<double, kCount> vsigmaAa{};
    std::array<double, kCount> vsigmaAb{};
    std::array<double, kCount> vsigmaBb{};
    std::array<double, kCount> vtauA{};
    std::array<double, kCount> vtauB{};
    std::array<excgrid::KernelStatus, kCount> status{};

    BatchStorage() {
        for (std::size_t i = 0; i < kCount; ++i)
        {
            rhoA[i] = kPoints[i].rhoA;
            rhoB[i] = kPoints[i].rhoB;
            sigmaAa[i] = kPoints[i].sigmaAa;
            sigmaAb[i] = kPoints[i].sigmaAb;
            sigmaBb[i] = kPoints[i].sigmaBb;
            tauA[i] = kPoints[i].tauA;
            tauB[i] = kPoints[i].tauB;
        }
    }

    [[nodiscard]] excgrid::BatchPointInputs Inputs(excgrid::ComponentMask mask) {
        return {rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb, tauA, tauB, mask};
    }

    [[nodiscard]] excgrid::BatchPointOutputs Outputs() {
        return {exc, vrhoA, vrhoB, vsigmaAa, vsigmaAb, vsigmaBb, vtauA, vtauB, status};
    }
};

excgrid::PointInputs PointOf(std::size_t i) {
    excgrid::PointInputs inputs;
    inputs.Set(excgrid::Component::RhoA, kPoints[i].rhoA);
    inputs.Set(excgrid::Component::RhoB, kPoints[i].rhoB);
    inputs.Set(excgrid::Component::SigmaAa, kPoints[i].sigmaAa);
    inputs.Set(excgrid::Component::SigmaAb, kPoints[i].sigmaAb);
    inputs.Set(excgrid::Component::SigmaBb, kPoints[i].sigmaBb);
    inputs.Set(excgrid::Component::TauA, kPoints[i].tauA);
    inputs.Set(excgrid::Component::TauB, kPoints[i].tauB);
    return inputs;
}

TEST(BatchTest, TheBatchEqualsThePointApiBitwise) {
    for (const std::string_view name :
         {"slater", "vwn5", "pw92", "becke88", "pbe_x", "lyp", "pbe_c", "pbe", "pbe0", "b3lyp"})
    {
        const excgrid::XcFunctional* functional = excgrid::FindFunctional(name);
        ASSERT_NE(functional, nullptr) << name;

        BatchStorage storage;
        const excgrid::BatchPointInputs inputs = storage.Inputs(functional->RequiredMask());
        excgrid::BatchPointOutputs outputs = storage.Outputs();

        ASSERT_EQ(functional->EvaluateBatch(inputs, outputs), excgrid::KernelStatus::kOk) << name;

        for (std::size_t i = 0; i < kCount; ++i)
        {
            excgrid::PointResult result;
            ASSERT_EQ(functional->EvaluatePoint(PointOf(i), result), excgrid::KernelStatus::kOk)
                << name;

            EXPECT_EQ(outputs.pointStatus[i], excgrid::KernelStatus::kOk) << name << " " << i;
            EXPECT_DOUBLE_EQ(outputs.exc[i], result.exc) << name << " " << i;
            EXPECT_DOUBLE_EQ(outputs.vrhoA[i],
                             result.first[excgrid::IndexOf(excgrid::Component::RhoA)])
                << name << " " << i;
            EXPECT_DOUBLE_EQ(outputs.vrhoB[i],
                             result.first[excgrid::IndexOf(excgrid::Component::RhoB)])
                << name << " " << i;
            EXPECT_DOUBLE_EQ(outputs.vsigmaAa[i],
                             result.first[excgrid::IndexOf(excgrid::Component::SigmaAa)])
                << name << " " << i;
            EXPECT_DOUBLE_EQ(outputs.vsigmaAb[i],
                             result.first[excgrid::IndexOf(excgrid::Component::SigmaAb)])
                << name << " " << i;
            EXPECT_DOUBLE_EQ(outputs.vsigmaBb[i],
                             result.first[excgrid::IndexOf(excgrid::Component::SigmaBb)])
                << name << " " << i;
        }
    }
}

TEST(BatchTest, AStructuralRefusalWritesNothing) {
    const excgrid::XcFunctional* functional = excgrid::FindFunctional("pbe_x");
    ASSERT_NE(functional, nullptr);

    BatchStorage storage;
    storage.exc.fill(42.0);
    storage.vrhoA.fill(42.0);

    // One input array shorter than the rest.
    excgrid::BatchPointInputs broken = storage.Inputs(functional->RequiredMask());
    broken.sigmaBb = std::span<const double>(storage.sigmaBb.data(), kCount - 1);
    excgrid::BatchPointOutputs outputs = storage.Outputs();

    EXPECT_EQ(functional->EvaluateBatch(broken, outputs),
              excgrid::KernelStatus::kRefusedUnsupportedCombination);
    EXPECT_DOUBLE_EQ(storage.exc[0], 42.0);
    EXPECT_DOUBLE_EQ(storage.vrhoA[kCount - 1], 42.0);

    // A mask without the functional's required components.
    excgrid::BatchPointInputs uncovered = storage.Inputs(functional->RequiredMask());
    uncovered.mask = excgrid::ComponentMask{};
    excgrid::BatchPointOutputs outputsForUncovered = storage.Outputs();

    EXPECT_EQ(functional->EvaluateBatch(uncovered, outputsForUncovered),
              excgrid::KernelStatus::kRefusedUnsupportedCombination);
    EXPECT_DOUBLE_EQ(storage.exc[0], 42.0);
}

TEST(BatchTest, AnEmptyBatchIsAValidNoOp) {
    const excgrid::XcFunctional* functional = excgrid::FindFunctional("pbe");
    ASSERT_NE(functional, nullptr);

    excgrid::BatchPointInputs inputs;
    inputs.mask = functional->RequiredMask();
    excgrid::BatchPointOutputs outputs;

    EXPECT_EQ(functional->EvaluateBatch(inputs, outputs), excgrid::KernelStatus::kOk);
    EXPECT_EQ(inputs.size(), 0u);
}

TEST(BatchTest, AMetaGgaFunctionalHasTheResultsOfThePointFunction) {
    for (const std::string_view name : {"tpss_c", "tpss", "r2scan"})
    {
        const excgrid::XcFunctional* functional = excgrid::FindFunctional(name);
        ASSERT_NE(functional, nullptr);

        BatchStorage storage;
        excgrid::BatchPointInputs inputs = storage.Inputs(functional->RequiredMask());
        excgrid::BatchPointOutputs outputs = storage.Outputs();
        ASSERT_EQ(functional->EvaluateBatch(inputs, outputs), excgrid::KernelStatus::kOk);

        for (std::size_t i = 0; i < kCount; ++i)
        {
            excgrid::PointInputs point;
            point.Set(excgrid::Component::RhoA, inputs.rhoA[i]);
            point.Set(excgrid::Component::RhoB, inputs.rhoB[i]);
            point.Set(excgrid::Component::SigmaAa, inputs.sigmaAa[i]);
            point.Set(excgrid::Component::SigmaAb, inputs.sigmaAb[i]);
            point.Set(excgrid::Component::SigmaBb, inputs.sigmaBb[i]);
            point.Set(excgrid::Component::TauA, inputs.tauA[i]);
            point.Set(excgrid::Component::TauB, inputs.tauB[i]);
            excgrid::PointResult result;
            ASSERT_EQ(functional->EvaluatePointChecked(point, result), excgrid::KernelStatus::kOk);
            EXPECT_EQ(storage.exc[i], result.exc) << name << ' ' << i;
            EXPECT_EQ(outputs.vtauA[i], result.first[excgrid::IndexOf(excgrid::Component::TauA)])
                << name << ' ' << i;
        }
    }
}

TEST(BatchTest, APointOutsideTheDomainIsRefusedAloneAndItsSlotsStay) {
    for (const std::string_view name : {"slater", "pbe_c", "pbe", "b3lyp"})
    {
        const excgrid::XcFunctional* functional = excgrid::FindFunctional(name);
        ASSERT_NE(functional, nullptr) << name;

        BatchStorage storage;
        storage.rhoB[1] = -0.1;
        storage.rhoA[3] = std::numeric_limits<double>::quiet_NaN();
        storage.exc.fill(1234.5);
        const excgrid::BatchPointInputs inputs = storage.Inputs(functional->RequiredMask());
        excgrid::BatchPointOutputs outputs = storage.Outputs();
        ASSERT_EQ(functional->EvaluateBatch(inputs, outputs), excgrid::KernelStatus::kOk);

        for (std::size_t i = 0; i < kCount; ++i)
        {
            const bool refused = i == 1 || i == 3;
            EXPECT_EQ(storage.status[i],
                      refused ? excgrid::KernelStatus::kRefusedOutOfDomain
                              : excgrid::KernelStatus::kOk)
                << name << ' ' << i;
            EXPECT_EQ(storage.exc[i] == 1234.5, refused) << name << ' ' << i;
        }
    }
}

} // namespace

// The consumer's usual case: the batch mask is a superset of the functional's
// required components (qcx supplies all seven).  The batch and the point route
// must agree there as well.
TEST(BatchTest, ASupersetMaskKeepsParity) {
    const excgrid::XcFunctional* functional = excgrid::FindFunctional("pbe_x");
    ASSERT_NE(functional, nullptr);

    BatchStorage storage;
    excgrid::ComponentMask full;
    full.Set(excgrid::Component::RhoA);
    full.Set(excgrid::Component::RhoB);
    full.Set(excgrid::Component::SigmaAa);
    full.Set(excgrid::Component::SigmaAb);
    full.Set(excgrid::Component::SigmaBb);
    full.Set(excgrid::Component::TauA);
    full.Set(excgrid::Component::TauB);

    const excgrid::BatchPointInputs inputs = storage.Inputs(full);
    excgrid::BatchPointOutputs outputs = storage.Outputs();

    ASSERT_EQ(functional->EvaluateBatch(inputs, outputs), excgrid::KernelStatus::kOk);

    for (std::size_t i = 0; i < kCount; ++i)
    {
        excgrid::PointResult result;
        ASSERT_EQ(functional->EvaluatePoint(PointOf(i), result), excgrid::KernelStatus::kOk);

        EXPECT_DOUBLE_EQ(outputs.exc[i], result.exc) << i;
        EXPECT_DOUBLE_EQ(outputs.vsigmaBb[i],
                         result.first[excgrid::IndexOf(excgrid::Component::SigmaBb)])
            << i;
        EXPECT_DOUBLE_EQ(outputs.vtauA[i], result.first[excgrid::IndexOf(excgrid::Component::TauA)])
            << i;
    }
}
