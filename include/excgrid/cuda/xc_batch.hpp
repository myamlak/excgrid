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

/// The SoA view of one batch's second-derivative matrices, packed.  Entry k of
/// point i lives at upper[k * count + i]: entry-major, so consecutive device
/// threads write consecutive addresses.  Entry k is the contract's
/// upper-triangle index over the active components of (mask AND the
/// functional's second-derivative tier), in identifier order: (i, j), i <= j,
/// at i*n - i*(i-1)/2 + (j-i).  The call writes mask and entries; the caller
/// supplies upper with entries * count elements and nothing less.
/// \ingroup excgrid-xc-device
struct BatchSecondDerivativeOutputs {
    std::span<double> upper; ///< entries * count values, entry-major.
    ComponentMask mask{};    ///< Written by the call: what the entries are over.
    std::size_t entries = 0; ///< Written by the call: n(n+1)/2.
};

/// The host second-derivative batch evaluation: a loop over the scalar
/// materialising path, the semantic reference the device path follows.  The
/// same call fills the first-derivative outputs, exactly as the scalar
/// materialising entry point fills its result.  A tier-coverage refusal is the
/// scalar's status in every pointStatus and touches no output slot; a
/// structurally invalid batch is refused before any point is written.
/// \param functional The resolved functional.
/// \param inputs The batch's component arrays and mask.
/// \param outputs The batch's first-derivative output arrays and status.
/// \param second The packed second-derivative output block.
/// \returns kSuccess for a structurally valid batch (per-point outcomes in
/// pointStatus), or the named structural refusal.
/// \ingroup excgrid-xc-device
EXCGRID_XC_DEVICE_EXPORT XcStatus EvaluateBatchHostSecondDerivatives(
    const XcFunctional& functional, const BatchPointInputs& inputs,
    BatchPointOutputs& outputs, BatchSecondDerivativeOutputs& second) noexcept;

/// The device second-derivative batch evaluation.  A CPU-only build answers
/// kCudaNotBuilt; a CUDA build validates the batch, answers
/// kUnsupportedDerivativeOrder when the generated dispatch has no
/// second-derivative arm for the functional, and otherwise mirrors the host
/// path: the scalar coverage refusal in every pointStatus, or the launch and
/// its named failure.  It never falls back to the host evaluator.
/// \param functional The resolved functional.
/// \param inputs The batch's component arrays and mask.
/// \param outputs The batch's first-derivative output arrays and status.
/// \param second The packed second-derivative output block.
/// \returns kSuccess, kCudaNotBuilt in a CPU-only build, or the named failure.
/// \ingroup excgrid-xc-device
EXCGRID_XC_DEVICE_EXPORT XcStatus EvaluateBatchCudaSecondDerivatives(
    const XcFunctional& functional, const BatchPointInputs& inputs,
    BatchPointOutputs& outputs, BatchSecondDerivativeOutputs& second) noexcept;

/// The device-resident SoA view of one batch's inputs: raw device pointers for
/// the same seven components and the same mask as BatchPointInputs, plus the
/// point count (a raw pointer carries no length).  The caller owns every
/// buffer; the call never allocates, copies or synchronises.
/// \ingroup excgrid-xc-device
struct DeviceBatchPointInputs {
    const double* rhoA = nullptr;    ///< Device array: alpha-spin density, per point.
    const double* rhoB = nullptr;    ///< Device array: beta-spin density, per point.
    const double* sigmaAa = nullptr; ///< Device array: grad(rhoA) . grad(rhoA), per point.
    const double* sigmaAb = nullptr; ///< Device array: grad(rhoA) . grad(rhoB), per point.
    const double* sigmaBb = nullptr; ///< Device array: grad(rhoB) . grad(rhoB), per point.
    const double* tauA = nullptr;    ///< Device array: alpha kinetic-energy density, per point.
    const double* tauB = nullptr;    ///< Device array: beta kinetic-energy density, per point.
    ComponentMask mask{};            ///< The request's mask, uniform for the batch.
    std::size_t count = 0;           ///< The batch's point count.

    /// \returns The batch's point count.
    [[nodiscard]] std::size_t size() const noexcept { return count; }
};

/// The device-resident SoA view of one batch's outputs: raw device pointers
/// for the eight derivative arrays and the per-point status, each the length
/// of the inputs' count.  The caller owns every buffer.
/// \ingroup excgrid-xc-device
struct DeviceBatchPointOutputs {
    double* exc = nullptr;       ///< Device array: energy density, per point.
    double* vrhoA = nullptr;     ///< Device array: de/d rhoA, per point.
    double* vrhoB = nullptr;     ///< Device array: de/d rhoB, per point.
    double* vsigmaAa = nullptr;  ///< Device array: de/d sigmaAa, per point.
    double* vsigmaAb = nullptr;  ///< Device array: de/d sigmaAb, per point.
    double* vsigmaBb = nullptr;  ///< Device array: de/d sigmaBb, per point.
    double* vtauA = nullptr;     ///< Device array: de/d tauA, per point.
    double* vtauB = nullptr;     ///< Device array: de/d tauB, per point.
    KernelStatus* pointStatus = nullptr; ///< Device array: the per-point outcome.
};

/// The device-resident second-derivative output block: a raw device pointer
/// for the packed entry-major upper triangle (the same layout as
/// BatchSecondDerivativeOutputs::upper) plus the host-side mask and entry
/// count written by the call.  The caller owns the device buffer.
/// \ingroup excgrid-xc-device
struct DeviceBatchSecondDerivativeOutputs {
    double* upper = nullptr; ///< Device array of entries * count values, entry-major.
    ComponentMask mask{};    ///< Written by the call: what the entries are over.
    std::size_t entries = 0; ///< Written by the call: n(n+1)/2.
};

/// The device-resident first-tier batch evaluation.  Every pointer in
/// \p inputs and \p outputs is a caller-owned device pointer (the status
/// array included); \p stream is an opaque cudaStream_t, or null for the
/// default stream.  The call validates the pointers and mask, resolves the
/// functional, launches the same generated kernel as EvaluateBatchCuda on
/// the stream and returns after the launch without copying or synchronising.
/// The per-point device status is written kOk by the kernel.  A missing
/// pointer or a mask missing a required component refuses with kInvalidSpan
/// before any launch; a host-only row refuses with kInvalidFunctional; a
/// CPU-only build answers kCudaNotBuilt; a missing device refuses with
/// kNoDevice; a launch error refuses with kLaunchFailure.  Asynchronous
/// runtime faults surface on the caller's stream.
/// \param functional The resolved functional.
/// \param inputs The device-resident component arrays, mask and point count.
/// \param outputs The device-resident output arrays and status.
/// \param stream Opaque cudaStream_t; null selects the default stream.
/// \returns kSuccess, kCudaNotBuilt in a CPU-only build, or the named failure.
/// \ingroup excgrid-xc-device
EXCGRID_XC_DEVICE_EXPORT XcStatus EvaluateBatchCudaResident(
    const XcFunctional& functional, const DeviceBatchPointInputs& inputs,
    DeviceBatchPointOutputs& outputs, void* stream = nullptr) noexcept;

/// The device-resident second-derivative batch evaluation.  Like
/// EvaluateBatchCudaResident, every pointer is a caller-owned device pointer,
/// \p stream is an opaque cudaStream_t (null for the default stream), and
/// nothing is allocated, copied or synchronised.  The first-derivative
/// outputs and the packed second-derivative entries are produced by one
/// launch of the same kernel EvaluateBatchCudaSecondDerivatives uses; the
/// device status array receives kOk per point.  A tier-coverage refusal is
/// still a per-point outcome (the status array is filled with the refusal on
/// the stream and the call answers kSuccess), the scalar coverage rule is the
/// host path's rule, and every structural, functional, device, order and
/// launch refusal keeps its name (kNoDevice when no device exists, including
/// on the coverage path).
/// \param functional The resolved functional.
/// \param inputs The device-resident component arrays, mask and point count.
/// \param outputs The device-resident first-derivative output arrays and status.
/// \param second The device-resident packed second-derivative output block.
/// \param stream Opaque cudaStream_t; null selects the default stream.
/// \returns kSuccess, kCudaNotBuilt in a CPU-only build, or the named failure.
/// \ingroup excgrid-xc-device
EXCGRID_XC_DEVICE_EXPORT XcStatus EvaluateBatchCudaResidentSecondDerivatives(
    const XcFunctional& functional, const DeviceBatchPointInputs& inputs,
    DeviceBatchPointOutputs& outputs, DeviceBatchSecondDerivativeOutputs& second,
    void* stream = nullptr) noexcept;

} // namespace excgrid::xc
