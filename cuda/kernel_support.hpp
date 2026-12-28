#pragma once

// What the kernels of the functionals share.

#include "excgrid/vector/evaluate.hpp"
#include "functional_kernels.hpp"

#include <cuda_runtime.h>

namespace excgrid::device {

namespace {

constexpr int kThreads = 256;

/// The check of EvaluatePointChecked, for one point.
__device__ KernelStatus CheckPoint(std::uint32_t mask, const double* v) noexcept {
    for (int i = 0; i < kMostInputs; ++i)
    {
        if (!(fabs(v[i]) <= 1.7976931348623157e308))
        {
            return KernelStatus::kRefusedOutOfDomain;
        }
    }

    if (v[0] < 0.0 || v[1] < 0.0)
    {
        return KernelStatus::kRefusedOutOfDomain;
    }

    constexpr std::uint32_t kGradients = 0b11100;

    if ((mask & kGradients) == 0)
    {
        return KernelStatus::kOk;
    }

    if ((mask & kGradients) != kGradients)
    {
        return KernelStatus::kRefusedUnsupportedCombination;
    }

    // As on the host: an underflowed square may be too small by a few subnormal steps.
    constexpr double kUnderflowAllowance = 8.0 * 4.9406564584124654e-324;
    constexpr double kGramTolerance = 64.0 * 2.2204460492503131e-16;

    if (v[2] < 0.0 || v[4] < 0.0 ||
        fabs(v[3]) > sqrt(v[2] + kUnderflowAllowance) * sqrt(v[4] + kUnderflowAllowance) *
                         (1.0 + kGramTolerance))
    {
        return KernelStatus::kRefusedOutOfDomain;
    }

    return KernelStatus::kOk;
}

/// The inputs of one point.
struct PointValues {
    double values[kMostInputs]; ///< The numbers.
    const double* addresses[kMostInputs]; ///< Their addresses.
};

__device__ void ReadPoint(const FunctionalRequest& request,
                          std::size_t index,
                          PointValues& point) noexcept {
    for (int i = 0; i < kMostInputs; ++i)
    {
        point.values[i] = request.inputs[i] != nullptr ? request.inputs[i][index] : 0.0;
        point.addresses[i] = &point.values[i];
    }
}

/// Checks a point and stores the outcome, where one is wanted.
/// \returns Whether the point is evaluated.
__device__ bool AcceptPoint(const FunctionalRequest& request,
                            std::size_t index,
                            const PointValues& point) noexcept {
    if (request.status == nullptr)
    {
        return true;
    }

    const KernelStatus status = CheckPoint(request.mask, point.values);
    request.status[index] = status;
    return status == KernelStatus::kOk;
}

__device__ void WriteZeros(const FunctionalRequest& request, std::size_t index) noexcept {
    for (int i = 0; i < kMostInputs; ++i)
    {
        if (request.zeros[i] != nullptr)
        {
            request.zeros[i][index] = 0.0;
        }
    }
}

/// Evaluates a functional at one point.
template <int kOrder, bool kPolarized, class F>
__device__ void EvaluatePoint(const F& functional,
                              const PointValues& point,
                              double* results) noexcept {
    if constexpr (kPolarized)
    {
        vector::EvaluateOpenShell<kOrder, vector::ScalarPack>(
            functional, point.addresses, vector::Block{results, 1}, 1);
    } else
    {
        vector::EvaluateClosedShell<kOrder, vector::ScalarPack>(
            functional, point.addresses, vector::Block{results, 1}, 1);
    }
}

[[nodiscard]] unsigned int BlockCount(std::size_t points) noexcept {
    return static_cast<unsigned int>((points + kThreads - 1) / kThreads);
}

} // namespace

} // namespace excgrid::device
