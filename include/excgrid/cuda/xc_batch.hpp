#pragma once

#include "excgrid/xc_device_export.h"

#include <cstdint>
#include <cstddef>

#include "excgrid/kernel.hpp"

namespace excgrid::xc {

/// \defgroup excgrid-xc-device The optional device XC evaluation
///
/// The host batch path is a loop over the scalar evaluator and runs in every
/// build.  The device path is optional (EXCGRID_BUILD_CUDA): a CPU-only build
/// still links the declared entry points and answers kCudaNotBuilt, so a
/// caller never links a declaration without a definition.  The batch
/// vocabulary is the ordinary one, BatchPointInputs and BatchPointOutputs -
/// one SoA view, one mask interpretation; the device implementation receives
/// plain arrays and a mask, never registry objects.

/// The outcome of a batch call.
/// \ingroup excgrid-xc-device
enum class XcStatus : std::uint8_t {
    kSuccess = 0, ///< The call ran; per-point outcomes are in pointStatus.
    kInvalidSpan = 1, ///< An array's length does not match the batch or its mask.
    kInvalidFunctional = 2, ///< The functional has no device implementation.
    kUnsupportedDerivativeOrder = 3, ///< The requested tier is not implemented.
    kCudaNotBuilt = 4, ///< This build has no CUDA backend.
    kNoDevice = 5, ///< The CUDA build found no usable device.
    kAllocationFailure = 6, ///< A device or host allocation failed.
    kLaunchFailure = 7, ///< The kernel launch failed.
    kDeviceRuntimeFailure = 8, ///< A device-side failure was reported after the launch.
};

/// The host batch evaluation: a loop over the scalar evaluator, the semantic
/// reference both the CPU and the device paths follow.  Validation matches
/// the batch contract: every active component array holds the batch's length
/// and the mask carries no unknown component; a structurally invalid batch is
/// refused before any point is written.
/// \param functional The resolved functional.
/// \param inputs The batch's component arrays and mask.
/// \param outputs The batch's output arrays and per-point status.
/// \returns kSuccess for a structurally valid batch (per-point outcomes in
/// pointStatus), or the named structural refusal.
/// \ingroup excgrid-xc-device
EXCGRID_XC_DEVICE_EXPORT XcStatus EvaluateBatchHost(const XcFunctional& functional,
                                              const BatchPointInputs& inputs,
                                              BatchPointOutputs& outputs) noexcept;

/// The device batch evaluation.  A CPU-only build answers kCudaNotBuilt; a
/// CUDA build validates the batch, resolves the functional's stable device
/// identifier, launches the generated dispatch and reports a named failure
/// for span, allocation, launch or runtime errors.  It never silently calls
/// the host evaluator under a device name.
/// \param functional The resolved functional.
/// \param inputs The batch's component arrays and mask.
/// \param outputs The batch's output arrays and per-point status.
/// \returns kSuccess, kCudaNotBuilt in a CPU-only build, or the named failure.
/// \ingroup excgrid-xc-device
EXCGRID_XC_DEVICE_EXPORT XcStatus EvaluateBatchCuda(const XcFunctional& functional,
                                              const BatchPointInputs& inputs,
                                              BatchPointOutputs& outputs) noexcept;

} // namespace excgrid::xc
