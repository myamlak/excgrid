// The named no-CUDA implementation of the device entry points.  A CPU-only
// build links this file so EvaluateBatchCuda is always defined; it never
// silently calls the host evaluator under a device name.

#include "excgrid/cuda/xc_batch.hpp"

namespace excgrid::xc {

XcStatus EvaluateBatchCuda(const XcFunctional&, const BatchPointInputs&,
                           BatchPointOutputs&) noexcept {
    return XcStatus::kCudaNotBuilt;
}

XcStatus EvaluateBatchCudaSecondDerivatives(const XcFunctional&, const BatchPointInputs&,
                                            BatchPointOutputs&,
                                            BatchSecondDerivativeOutputs&) noexcept {
    return XcStatus::kCudaNotBuilt;
}

XcStatus EvaluateBatchCudaResident(const XcFunctional&, const DeviceBatchPointInputs&,
                                   DeviceBatchPointOutputs&, void*) noexcept {
    return XcStatus::kCudaNotBuilt;
}

XcStatus EvaluateBatchCudaResidentSecondDerivatives(
    const XcFunctional&, const DeviceBatchPointInputs&, DeviceBatchPointOutputs&,
    DeviceBatchSecondDerivativeOutputs&, void*) noexcept {
    return XcStatus::kCudaNotBuilt;
}

} // namespace excgrid::xc
