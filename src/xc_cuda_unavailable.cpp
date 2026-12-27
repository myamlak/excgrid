// The device functions of a build without CUDA. Each says that CUDA is missing; none
// calls the host code instead.

#include "excgrid/cuda/arrays.hpp"
#include "excgrid/cuda/grid.hpp"
#include "excgrid/cuda/xc_batch.hpp"

namespace excgrid::cuda {

xc::XcStatus EvaluateClosedShellArrays(const XcFunctional&,
                                       std::span<const double* const>,
                                       std::span<double* const>,
                                       std::size_t,
                                       int,
                                       void*) noexcept {
    return xc::XcStatus::kCudaNotBuilt;
}

xc::XcStatus EvaluateOpenShellArrays(const XcFunctional&,
                                     std::span<const double* const>,
                                     std::span<double* const>,
                                     std::size_t,
                                     int,
                                     void*) noexcept {
    return xc::XcStatus::kCudaNotBuilt;
}

Result<void> ApplyPartition(const Geometry&,
                            PartitionKind,
                            std::span<const std::array<double, 3>>,
                            std::span<const std::size_t>,
                            std::span<double>) {
    return std::unexpected(ErrorCode::kDeviceFailure);
}

} // namespace excgrid::cuda

namespace excgrid::xc {

XcStatus EvaluateBatchCuda(const XcFunctional&,
                           const BatchPointInputs&,
                           BatchPointOutputs&) noexcept {
    return XcStatus::kCudaNotBuilt;
}

XcStatus EvaluateBatchCudaSecondDerivatives(const XcFunctional&,
                                            const BatchPointInputs&,
                                            BatchPointOutputs&,
                                            BatchSecondDerivativeOutputs&) noexcept {
    return XcStatus::kCudaNotBuilt;
}

XcStatus EvaluateBatchCudaResident(const XcFunctional&,
                                   const DeviceBatchPointInputs&,
                                   DeviceBatchPointOutputs&,
                                   void*) noexcept {
    return XcStatus::kCudaNotBuilt;
}

XcStatus EvaluateBatchCudaResidentSecondDerivatives(const XcFunctional&,
                                                    const DeviceBatchPointInputs&,
                                                    DeviceBatchPointOutputs&,
                                                    DeviceBatchSecondDerivativeOutputs&,
                                                    void*) noexcept {
    return XcStatus::kCudaNotBuilt;
}

} // namespace excgrid::xc
