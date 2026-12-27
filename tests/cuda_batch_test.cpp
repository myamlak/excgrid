// The device-facing batch API on the CPU-only build: the host batch is the
// per-point scalar path exactly (it is the semantic reference the device
// implementation will be compared against), a structurally invalid batch is
// refused before any point is written, and the device entry points answer the
// named kCudaNotBuilt instead of failing later with an unresolved symbol.

#include "excgrid/cuda/xc_batch.hpp"
#include "excgrid/kernel.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <limits>
#include <string_view>
#include <vector>

#if defined(EXCGRID_TEST_HAS_CUDA_BACKEND)
#include <cuda_runtime.h>
#endif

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

#if defined(EXCGRID_TEST_HAS_CUDA_BACKEND)
struct DeviceBlock {
    void* pointer = nullptr;

    explicit DeviceBlock(std::size_t bytes) {
        if (cudaMalloc(&pointer, bytes) != cudaSuccess) {
            pointer = nullptr;
        }
    }

    ~DeviceBlock() {
        if (pointer != nullptr) {
            cudaFree(pointer);
        }
    }

    DeviceBlock(const DeviceBlock&) = delete;
    DeviceBlock& operator=(const DeviceBlock&) = delete;

    template <typename T>
    T* As() const {
        return static_cast<T*>(pointer);
    }
};

bool SameBits(double left, double right) {
    return std::bit_cast<std::uint64_t>(left) == std::bit_cast<std::uint64_t>(right);
}
#endif

} // namespace

TEST(CudaBatchTest, HostBatchMarksOutOfDomainPointsWithoutWritingThem) {
    const excgrid::XcFunctional* functional = excgrid::FindFunctional("pbe");
    ASSERT_NE(functional, nullptr);

    SoaBatch batch(kPoints);
    Fill(batch);
    batch.rhoA[0] = -0.1;
    batch.rhoB[1] = -0.1;
    batch.sigmaAa[2] = 1.0;
    batch.sigmaAb[2] = 2.0;
    batch.sigmaBb[2] = 1.0;
    batch.rhoA[3] = std::numeric_limits<double>::quiet_NaN();
    // A negative sigmaAb that is still positive semidefinite stays valid.
    batch.sigmaAa[4] = 1.0;
    batch.sigmaAb[4] = -0.5;
    batch.sigmaBb[4] = 1.0;
    std::fill(batch.exc.begin(), batch.exc.end(), -999.0);
    excgrid::BatchPointOutputs outputs = batch.Outputs();

    ASSERT_EQ(excgrid::xc::EvaluateBatchHost(*functional, batch.Inputs(), outputs),
              excgrid::xc::XcStatus::kSuccess);
    for (const std::size_t index : {0U, 1U, 2U, 3U})
    {
        EXPECT_EQ(batch.pointStatus[index],
                  excgrid::KernelStatus::kRefusedOutOfDomain)
            << index;
        EXPECT_DOUBLE_EQ(batch.exc[index], -999.0) << index;
    }
    EXPECT_EQ(batch.pointStatus[4], excgrid::KernelStatus::kOk);
    EXPECT_TRUE(std::isfinite(batch.exc[4]));
}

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

    excgrid::xc::DeviceBatchPointInputs residentInputs;
    residentInputs.mask = excgrid::ComponentMask::Collinear();
    residentInputs.count = 0;
    excgrid::xc::DeviceBatchPointOutputs residentOutputs;
    excgrid::xc::DeviceBatchSecondDerivativeOutputs residentSecond;

#if defined(EXCGRID_TEST_HAS_CUDA_BACKEND)
    EXPECT_NE(excgrid::xc::EvaluateBatchCudaResident(*functional, residentInputs,
                                                     residentOutputs),
              excgrid::xc::XcStatus::kCudaNotBuilt);
    EXPECT_NE(excgrid::xc::EvaluateBatchCudaResidentSecondDerivatives(
                  *functional, residentInputs, residentOutputs, residentSecond),
              excgrid::xc::XcStatus::kCudaNotBuilt);
#else
    EXPECT_EQ(excgrid::xc::EvaluateBatchCudaResident(*functional, residentInputs,
                                                     residentOutputs),
              excgrid::xc::XcStatus::kCudaNotBuilt);
    EXPECT_EQ(excgrid::xc::EvaluateBatchCudaResidentSecondDerivatives(
                  *functional, residentInputs, residentOutputs, residentSecond),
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

#if defined(EXCGRID_TEST_HAS_CUDA_BACKEND)
// The resident entry points validate pointers, masks and the second-derivative
// block before any launch, and a host-only functional is refused by name.
TEST(CudaBatchTest, TheResidentEntryPointsValidateShapeBeforeLaunch) {
    const excgrid::XcFunctional* functional = excgrid::FindFunctional("pbe");
    ASSERT_NE(functional, nullptr);

    excgrid::xc::DeviceBatchPointInputs inputs;
    inputs.mask = excgrid::ComponentMask::Collinear();
    inputs.count = 4;
    excgrid::xc::DeviceBatchPointOutputs outputs;
    EXPECT_EQ(excgrid::xc::EvaluateBatchCudaResident(*functional, inputs, outputs),
              excgrid::xc::XcStatus::kInvalidSpan);

    inputs.mask = {};
    inputs.count = 0;
    EXPECT_EQ(excgrid::xc::EvaluateBatchCudaResident(*functional, inputs, outputs),
              excgrid::xc::XcStatus::kInvalidSpan);

    double scratch[4] = {};
    excgrid::KernelStatus statuses[4] = {};
    inputs.mask = excgrid::ComponentMask::Collinear();
    inputs.count = 4;
    inputs.rhoA = scratch;
    inputs.rhoB = scratch;
    inputs.sigmaAa = scratch;
    inputs.sigmaAb = scratch;
    inputs.sigmaBb = scratch;
    inputs.tauA = scratch;
    inputs.tauB = scratch;
    outputs.exc = scratch;
    outputs.vrhoA = scratch;
    outputs.vrhoB = scratch;
    outputs.vsigmaAa = scratch;
    outputs.vsigmaAb = scratch;
    outputs.vsigmaBb = scratch;
    outputs.vtauA = scratch;
    outputs.vtauB = scratch;
    outputs.pointStatus = statuses;

    excgrid::xc::DeviceBatchSecondDerivativeOutputs second;
    EXPECT_EQ(excgrid::xc::EvaluateBatchCudaResidentSecondDerivatives(
                  *functional, inputs, outputs, second),
              excgrid::xc::XcStatus::kInvalidSpan);

    const excgrid::Result<const excgrid::XcFunctional*> resolved =
        excgrid::ResolveFunctional("cam_b3lyp", excgrid::ConsumerSupport{true});
    ASSERT_TRUE(resolved.has_value());
    const excgrid::XcFunctional* hostOnly = *resolved;
    ASSERT_NE(hostOnly, nullptr);

    excgrid::xc::DeviceBatchPointInputs emptyInputs;
    emptyInputs.mask = excgrid::ComponentMask::Collinear();
    emptyInputs.count = 0;
    excgrid::xc::DeviceBatchPointOutputs emptyOutputs;
    EXPECT_EQ(excgrid::xc::EvaluateBatchCudaResident(*hostOnly, emptyInputs, emptyOutputs),
              excgrid::xc::XcStatus::kInvalidFunctional);
}

// The resident entry points run the same kernels on caller-owned device
// buffers on the caller's stream; their outputs, statuses and packed matrices
// are bit-identical to the copying entry points on the same inputs.
TEST(CudaBatchTest, TheResidentDeviceBatchMatchesTheCopyBatchBitwise) {
    int deviceCount = 0;
    if (cudaGetDeviceCount(&deviceCount) != cudaSuccess || deviceCount <= 0) {
        GTEST_SKIP() << "no CUDA device";
    }

    cudaStream_t stream = nullptr;
    ASSERT_EQ(cudaStreamCreate(&stream), cudaSuccess);
    struct StreamGuard {
        cudaStream_t value;
        ~StreamGuard() {
            if (value != nullptr) {
                cudaStreamDestroy(value);
            }
        }
    } guard{stream};

    for (const std::string_view name : {"slater", "pbe", "tpss"}) {
        const excgrid::XcFunctional* functional = excgrid::FindFunctional(name);
        ASSERT_NE(functional, nullptr) << name;

        SoaBatch copyBatch(kPoints);
        Fill(copyBatch);
        excgrid::BatchPointOutputs copyOutputs = copyBatch.Outputs();
        ASSERT_EQ(excgrid::xc::EvaluateBatchCuda(*functional, copyBatch.Inputs(), copyOutputs),
                  excgrid::xc::XcStatus::kSuccess)
            << name;

        SoaBatch copySecondBatch(kPoints);
        Fill(copySecondBatch);
        excgrid::BatchPointOutputs copySecondOutputs = copySecondBatch.Outputs();
        const std::uint32_t activeBits =
            copyBatch.Inputs().mask.bits & functional->SecondDerivativeMask().bits;
        const std::size_t components = excgrid::ComponentMask{activeBits}.ActiveCount();
        const std::size_t entries = components * (components + 1) / 2;
        std::vector<double> copyUpper(entries * kPoints);
        excgrid::xc::BatchSecondDerivativeOutputs copySecond{copyUpper, {}, 0};
        ASSERT_EQ(excgrid::xc::EvaluateBatchCudaSecondDerivatives(
                      *functional, copySecondBatch.Inputs(), copySecondOutputs, copySecond),
                  excgrid::xc::XcStatus::kSuccess)
            << name;

        constexpr std::size_t kInputs = 7;
        constexpr std::size_t kOutputs = 8;
        const std::size_t totalDoubles = (kInputs + kOutputs + entries) * kPoints;
        DeviceBlock doubles(totalDoubles * sizeof(double));
        DeviceBlock statuses(kPoints * sizeof(excgrid::KernelStatus));
        ASSERT_NE(doubles.pointer, nullptr) << name;
        ASSERT_NE(statuses.pointer, nullptr) << name;

        double* base = doubles.As<double>();
        double* rawInputs[kInputs] = {};
        const std::array<const std::vector<double>*, kInputs> hostInputs = {
            &copyBatch.rhoA,    &copyBatch.rhoB,    &copyBatch.sigmaAa, &copyBatch.sigmaAb,
            &copyBatch.sigmaBb, &copyBatch.tauA,    &copyBatch.tauB};

        for (std::size_t i = 0; i < kInputs; ++i) {
            rawInputs[i] = base + i * kPoints;
            ASSERT_EQ(cudaMemcpy(rawInputs[i], hostInputs[i]->data(),
                                 kPoints * sizeof(double), cudaMemcpyHostToDevice),
                      cudaSuccess)
                << name;
        }

        double* rawOutputs[kOutputs] = {};
        const std::array<const std::vector<double>*, kOutputs> referenceOutputs = {
            &copyBatch.exc,      &copyBatch.vrhoA,    &copyBatch.vrhoB,
            &copyBatch.vsigmaAa, &copyBatch.vsigmaAb, &copyBatch.vsigmaBb,
            &copyBatch.vtauA,    &copyBatch.vtauB};

        for (std::size_t i = 0; i < kOutputs; ++i) {
            rawOutputs[i] = base + (kInputs + i) * kPoints;
        }

        double* rawUpper = base + (kInputs + kOutputs) * kPoints;
        excgrid::KernelStatus* rawStatus = statuses.As<excgrid::KernelStatus>();

        excgrid::xc::DeviceBatchPointInputs deviceInputs;
        deviceInputs.rhoA = rawInputs[0];
        deviceInputs.rhoB = rawInputs[1];
        deviceInputs.sigmaAa = rawInputs[2];
        deviceInputs.sigmaAb = rawInputs[3];
        deviceInputs.sigmaBb = rawInputs[4];
        deviceInputs.tauA = rawInputs[5];
        deviceInputs.tauB = rawInputs[6];
        deviceInputs.mask = copyBatch.Inputs().mask;
        deviceInputs.count = kPoints;

        excgrid::xc::DeviceBatchPointOutputs deviceOutputs;
        deviceOutputs.exc = rawOutputs[0];
        deviceOutputs.vrhoA = rawOutputs[1];
        deviceOutputs.vrhoB = rawOutputs[2];
        deviceOutputs.vsigmaAa = rawOutputs[3];
        deviceOutputs.vsigmaAb = rawOutputs[4];
        deviceOutputs.vsigmaBb = rawOutputs[5];
        deviceOutputs.vtauA = rawOutputs[6];
        deviceOutputs.vtauB = rawOutputs[7];
        deviceOutputs.pointStatus = rawStatus;

        ASSERT_EQ(excgrid::xc::EvaluateBatchCudaResident(
                      *functional, deviceInputs, deviceOutputs, static_cast<void*>(stream)),
                  excgrid::xc::XcStatus::kSuccess)
            << name;
        ASSERT_EQ(cudaStreamSynchronize(stream), cudaSuccess) << name;

        for (std::size_t channel = 0; channel < kOutputs; ++channel) {
            std::vector<double> resident(kPoints);
            ASSERT_EQ(cudaMemcpy(resident.data(), rawOutputs[channel],
                                 kPoints * sizeof(double), cudaMemcpyDeviceToHost),
                      cudaSuccess)
                << name;
            for (std::size_t i = 0; i < kPoints; ++i) {
                ASSERT_TRUE(SameBits(resident[i], (*referenceOutputs[channel])[i]))
                    << name << " channel " << channel << " point " << i;
            }
        }

        std::vector<excgrid::KernelStatus> residentStatus(kPoints);
        ASSERT_EQ(cudaMemcpy(residentStatus.data(), rawStatus,
                             kPoints * sizeof(excgrid::KernelStatus), cudaMemcpyDeviceToHost),
                  cudaSuccess)
            << name;
        for (std::size_t i = 0; i < kPoints; ++i) {
            EXPECT_EQ(residentStatus[i], copyOutputs.pointStatus[i])
                << name << " point " << i;
        }

        excgrid::xc::DeviceBatchSecondDerivativeOutputs deviceSecond;
        deviceSecond.upper = rawUpper;
        ASSERT_EQ(excgrid::xc::EvaluateBatchCudaResidentSecondDerivatives(
                      *functional, deviceInputs, deviceOutputs, deviceSecond,
                      static_cast<void*>(stream)),
                  excgrid::xc::XcStatus::kSuccess)
            << name;
        EXPECT_EQ(deviceSecond.entries, entries) << name;
        EXPECT_EQ(deviceSecond.mask.bits, activeBits) << name;
        ASSERT_EQ(cudaStreamSynchronize(stream), cudaSuccess) << name;

        const std::array<const std::vector<double>*, kOutputs> secondReferences = {
            &copySecondBatch.exc,      &copySecondBatch.vrhoA,
            &copySecondBatch.vrhoB,    &copySecondBatch.vsigmaAa,
            &copySecondBatch.vsigmaAb, &copySecondBatch.vsigmaBb,
            &copySecondBatch.vtauA,    &copySecondBatch.vtauB};

        for (std::size_t channel = 0; channel < kOutputs; ++channel) {
            std::vector<double> resident(kPoints);
            ASSERT_EQ(cudaMemcpy(resident.data(), rawOutputs[channel],
                                 kPoints * sizeof(double), cudaMemcpyDeviceToHost),
                      cudaSuccess)
                << name;
            for (std::size_t i = 0; i < kPoints; ++i) {
                ASSERT_TRUE(SameBits(resident[i], (*secondReferences[channel])[i]))
                    << name << " second channel " << channel << " point " << i;
            }
        }

        ASSERT_EQ(cudaMemcpy(residentStatus.data(), rawStatus,
                             kPoints * sizeof(excgrid::KernelStatus), cudaMemcpyDeviceToHost),
                  cudaSuccess)
            << name;
        for (std::size_t i = 0; i < kPoints; ++i) {
            EXPECT_EQ(residentStatus[i], copySecondOutputs.pointStatus[i])
                << name << " second point " << i;
        }

        std::vector<double> residentUpper(entries * kPoints);
        ASSERT_EQ(cudaMemcpy(residentUpper.data(), rawUpper,
                             entries * kPoints * sizeof(double), cudaMemcpyDeviceToHost),
                  cudaSuccess)
            << name;
        for (std::size_t i = 0; i < entries * kPoints; ++i) {
            ASSERT_TRUE(SameBits(residentUpper[i], copyUpper[i]))
                << name << " upper entry " << i;
        }
    }
}
#endif
