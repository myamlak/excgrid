// The device-facing batch API on the CPU-only build: the host batch is the
// per-point scalar path exactly (it is the semantic reference the device
// implementation will be compared against), a structurally invalid batch is
// refused before any point is written, and the device entry points answer the
// named kCudaNotBuilt instead of failing later with an unresolved symbol.

#include "excgrid/cuda/xc_batch.hpp"
#include "excgrid/kernel.hpp"

#include <gtest/gtest.h>

#include <array>
#include <cmath>
#include <cstdint>
#include <string_view>
#include <vector>

namespace {

constexpr std::size_t kPoints = 257;

struct SoaBatch {
    std::vector<double> rhoA, rhoB;
    std::vector<double> sigmaAa, sigmaAb, sigmaBb;
    std::vector<double> tauA, tauB;
    std::vector<double> exc, vrhoA, vrhoB, vsigmaAa, vsigmaAb, vsigmaBb, vtauA, vtauB;
    std::vector<excgrid::KernelStatus> pointStatus;

    explicit SoaBatch(std::size_t count)
        : rhoA(count), rhoB(count), sigmaAa(count), sigmaAb(count), sigmaBb(count),
          tauA(count), tauB(count), exc(count), vrhoA(count), vrhoB(count),
          vsigmaAa(count), vsigmaAb(count), vsigmaBb(count), vtauA(count),
          vtauB(count), pointStatus(count) {
    }

    excgrid::BatchPointInputs Inputs() const {
        return {rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb, tauA, tauB,
                excgrid::ComponentMask::Collinear()};
    }

    excgrid::BatchPointOutputs Outputs() {
        return {exc, vrhoA, vrhoB, vsigmaAa, vsigmaAb, vsigmaBb, vtauA, vtauB,
                pointStatus};
    }
};

// A deterministic, contract-shaped set: log-spaced non-negative densities, a
// balanced and a strongly spin-polarized half, positive-semidefinite sigma
// blocks (built from a gradient vector), and non-negative tau.
void Fill(SoaBatch& batch) {
    for (std::size_t i = 0; i < kPoints; ++i) {
        const double t = static_cast<double>(i) / static_cast<double>(kPoints - 1);
        const double rho = std::pow(10.0, -8.0 + 10.0 * t);
        const double polarization = (i % 2 == 0) ? 0.0 : 0.95;
        batch.rhoA[i] = 0.5 * rho * (1.0 + polarization);
        batch.rhoB[i] = 0.5 * rho * (1.0 - polarization);
        const double gx = 0.3 * std::sin(11.0 * t);
        const double gy = 0.2 * std::cos(7.0 * t);
        batch.sigmaAa[i] = gx * gx;
        batch.sigmaAb[i] = gx * gy;
        batch.sigmaBb[i] = gy * gy;
        batch.tauA[i] = 0.6 * batch.rhoA[i] * (1.0 + 0.1 * t);
        batch.tauB[i] = 0.6 * batch.rhoB[i] * (1.0 + 0.1 * t);
    }
}

constexpr std::array<excgrid::Component, 7> kFirstComponents = {
    excgrid::Component::RhoA,    excgrid::Component::RhoB,
    excgrid::Component::SigmaAa, excgrid::Component::SigmaAb,
    excgrid::Component::SigmaBb, excgrid::Component::TauA,
    excgrid::Component::TauB,
};

} // namespace

TEST(CudaBatchTest, TheHostBatchEqualsThePerPointScalarPath) {
    for (const std::string_view name : {"pbe", "tpss"}) {
        const excgrid::XcFunctional* functional = excgrid::FindFunctional(name);
        ASSERT_NE(functional, nullptr) << name;

        SoaBatch batch(kPoints);
        Fill(batch);
        excgrid::BatchPointOutputs outputs = batch.Outputs();

        ASSERT_EQ(excgrid::xc::EvaluateBatchHost(*functional, batch.Inputs(), outputs),
                  excgrid::xc::XcStatus::kSuccess)
            << name;

        for (std::size_t i = 0; i < kPoints; ++i) {
            ASSERT_EQ(batch.pointStatus[i], excgrid::KernelStatus::kOk) << name << " " << i;
            EXPECT_DOUBLE_EQ(batch.exc[i], outputs.exc[i]) << name << " " << i;
        }

        for (std::size_t atom = 0; atom < kPoints; ++atom) {
            excgrid::PointInputs inputs;
            inputs.Set(excgrid::Component::RhoA, batch.rhoA[atom]);
            inputs.Set(excgrid::Component::RhoB, batch.rhoB[atom]);
            inputs.Set(excgrid::Component::SigmaAa, batch.sigmaAa[atom]);
            inputs.Set(excgrid::Component::SigmaAb, batch.sigmaAb[atom]);
            inputs.Set(excgrid::Component::SigmaBb, batch.sigmaBb[atom]);
            inputs.Set(excgrid::Component::TauA, batch.tauA[atom]);
            inputs.Set(excgrid::Component::TauB, batch.tauB[atom]);

            excgrid::PointResult result;
            ASSERT_EQ(functional->EvaluatePoint(inputs, result), excgrid::KernelStatus::kOk);
            EXPECT_DOUBLE_EQ(outputs.exc[atom], result.exc) << name << " " << atom;

            for (const excgrid::Component component : kFirstComponents) {
                const double expected = result.first[excgrid::IndexOf(component)];
                double got = 0.0;
                switch (component) {
                case excgrid::Component::RhoA: got = outputs.vrhoA[atom]; break;
                case excgrid::Component::RhoB: got = outputs.vrhoB[atom]; break;
                case excgrid::Component::SigmaAa: got = outputs.vsigmaAa[atom]; break;
                case excgrid::Component::SigmaAb: got = outputs.vsigmaAb[atom]; break;
                case excgrid::Component::SigmaBb: got = outputs.vsigmaBb[atom]; break;
                case excgrid::Component::TauA: got = outputs.vtauA[atom]; break;
                case excgrid::Component::TauB: got = outputs.vtauB[atom]; break;
                }
                EXPECT_DOUBLE_EQ(got, expected) << name << " " << atom;
            }
        }
    }
}

TEST(CudaBatchTest, AStructuralMismatchIsRefusedBeforeAnyPoint) {
    const excgrid::XcFunctional* functional = excgrid::FindFunctional("pbe");
    ASSERT_NE(functional, nullptr);

    SoaBatch batch(kPoints);
    Fill(batch);
    batch.rhoB.pop_back();
    excgrid::BatchPointOutputs outputs = batch.Outputs();
    EXPECT_EQ(excgrid::xc::EvaluateBatchHost(*functional, batch.Inputs(), outputs),
              excgrid::xc::XcStatus::kInvalidSpan);
}

TEST(CudaBatchTest, TheDeviceEntryIsNamedNotBuiltInACpuOnlyBuild) {
    const excgrid::XcFunctional* functional = excgrid::FindFunctional("pbe");
    ASSERT_NE(functional, nullptr);

    SoaBatch batch(kPoints);
    Fill(batch);
    excgrid::BatchPointOutputs outputs = batch.Outputs();

    // pbe's second-derivative tier is five components wide: 15 packed entries.
    std::vector<double> upper(15 * kPoints);
    excgrid::xc::BatchSecondDerivativeOutputs second{upper, {}, 0};

#if defined(EXCGRID_TEST_HAS_CUDA_BACKEND)
    // A CUDA build's suite: the entry points must reach the backend, not the
    // stub - kSuccess with the local GPU, kNoDevice without one.
    EXPECT_NE(excgrid::xc::EvaluateBatchCuda(*functional, batch.Inputs(), outputs),
              excgrid::xc::XcStatus::kCudaNotBuilt);
    EXPECT_NE(excgrid::xc::EvaluateBatchCudaSecondDerivatives(*functional, batch.Inputs(),
                                                              outputs, second),
              excgrid::xc::XcStatus::kCudaNotBuilt);
#else
    EXPECT_EQ(excgrid::xc::EvaluateBatchCuda(*functional, batch.Inputs(), outputs),
              excgrid::xc::XcStatus::kCudaNotBuilt);
    EXPECT_EQ(excgrid::xc::EvaluateBatchCudaSecondDerivatives(*functional, batch.Inputs(),
                                                              outputs, second),
              excgrid::xc::XcStatus::kCudaNotBuilt);
#endif
}

TEST(CudaBatchTest, TheHostSecondDerivativeBatchEqualsTheScalarMaterialisingPath) {
    for (const std::string_view name : {"slater", "pbe", "tpss"}) {
        const excgrid::XcFunctional* functional = excgrid::FindFunctional(name);
        ASSERT_NE(functional, nullptr) << name;

        SoaBatch batch(kPoints);
        Fill(batch);
        excgrid::BatchPointOutputs outputs = batch.Outputs();

        const std::uint32_t activeBits =
            batch.Inputs().mask.bits & functional->SecondDerivativeMask().bits;
        const std::size_t components = excgrid::ComponentMask{activeBits}.ActiveCount();
        const std::size_t entries = components * (components + 1) / 2;
        ASSERT_GT(entries, 0) << name;

        std::vector<double> upper(entries * kPoints);
        excgrid::xc::BatchSecondDerivativeOutputs second{upper, {}, 0};

        ASSERT_EQ(excgrid::xc::EvaluateBatchHostSecondDerivatives(
                      *functional, batch.Inputs(), outputs, second),
                  excgrid::xc::XcStatus::kSuccess)
            << name;
        EXPECT_EQ(second.entries, entries) << name;
        EXPECT_EQ(second.mask.bits,
                  batch.Inputs().mask.bits & functional->SecondDerivativeMask().bits)
            << name;

        for (std::size_t atom = 0; atom < kPoints; ++atom) {
            excgrid::PointInputs inputs;
            inputs.Set(excgrid::Component::RhoA, batch.rhoA[atom]);
            inputs.Set(excgrid::Component::RhoB, batch.rhoB[atom]);
            inputs.Set(excgrid::Component::SigmaAa, batch.sigmaAa[atom]);
            inputs.Set(excgrid::Component::SigmaAb, batch.sigmaAb[atom]);
            inputs.Set(excgrid::Component::SigmaBb, batch.sigmaBb[atom]);
            inputs.Set(excgrid::Component::TauA, batch.tauA[atom]);
            inputs.Set(excgrid::Component::TauB, batch.tauB[atom]);

            excgrid::PointResult result;
            excgrid::PointSecondDerivativeMatrix matrix;
            ASSERT_EQ(functional->EvaluatePointMaterialising(inputs, result, matrix),
                      excgrid::KernelStatus::kOk)
                << name << " " << atom;

            EXPECT_DOUBLE_EQ(outputs.exc[atom], result.exc) << name << " " << atom;

            for (std::size_t k = 0; k < entries; ++k) {
                EXPECT_DOUBLE_EQ(upper[k * kPoints + atom], matrix.upper[k])
                    << name << " " << atom << " entry " << k;
            }
        }
    }
}

TEST(CudaBatchTest, AShortSecondDerivativeBlockIsRefusedBeforeAnyPoint) {
    const excgrid::XcFunctional* functional = excgrid::FindFunctional("pbe");
    ASSERT_NE(functional, nullptr);

    SoaBatch batch(kPoints);
    Fill(batch);
    excgrid::BatchPointOutputs outputs = batch.Outputs();

    std::vector<double> upper(15 * kPoints - 1);
    excgrid::xc::BatchSecondDerivativeOutputs second{upper, {}, 0};
    EXPECT_EQ(excgrid::xc::EvaluateBatchHostSecondDerivatives(*functional, batch.Inputs(),
                                                              outputs, second),
              excgrid::xc::XcStatus::kInvalidSpan);
}
