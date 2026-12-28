#pragma once

#include "excgrid/arrays.hpp"
#include "excgrid/cuda/xc_batch.hpp"
#include "excgrid/xc_device_export.h"

#include <cstddef>
#include <span>

namespace excgrid::cuda {

/// \defgroup excgrid-cuda-arrays Functionals over arrays on a GPU
///
/// EvaluateClosedShellArrays and EvaluateOpenShellArrays for arrays in the memory of
/// the current CUDA device. The results have the same bits as on the host.

/// Evaluates a functional for a density without polarisation.
///
/// The call only starts the kernel: it copies nothing and does not wait. The columns
/// are those of excgrid::EvaluateClosedShellArrays.
/// \param functional A functional of the registry.
/// \param inputs One device array per quantity, as many as the functional reads.
/// \param columns ArrayColumnCount(m, order) device addresses; null skips a column.
/// \param count The number of points.
/// \param order The highest order of derivatives, 1 to 3.
/// \param stream The cudaStream_t of the caller; null is the default stream.
/// \returns kSuccess when the kernel was started, or the reason why not.
/// \ingroup excgrid-cuda-arrays
[[nodiscard]] EXCGRID_XC_DEVICE_EXPORT xc::XcStatus EvaluateClosedShellArrays(
    const XcFunctional& functional,
    std::span<const double* const> inputs,
    std::span<double* const> columns,
    std::size_t count,
    int order,
    void* stream = nullptr) noexcept;

/// Evaluates a functional for a spin-polarised density; see
/// EvaluateClosedShellArrays.
/// \param functional A functional of the registry.
/// \param inputs One device array per component, in the order of Component.
/// \param columns ArrayColumnCount(m, order) device addresses; null skips a column.
/// \param count The number of points.
/// \param order The highest order of derivatives, 1 to 3.
/// \param stream The cudaStream_t of the caller; null is the default stream.
/// \returns kSuccess when the kernel was started, or the reason why not.
/// \ingroup excgrid-cuda-arrays
[[nodiscard]] EXCGRID_XC_DEVICE_EXPORT xc::XcStatus EvaluateOpenShellArrays(
    const XcFunctional& functional,
    std::span<const double* const> inputs,
    std::span<double* const> columns,
    std::size_t count,
    int order,
    void* stream = nullptr) noexcept;

} // namespace excgrid::cuda
