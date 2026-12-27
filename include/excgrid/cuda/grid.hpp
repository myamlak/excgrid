#pragma once

#include "excgrid/grid.hpp"
#include "excgrid/xc_device_export.h"

#include <array>
#include <cstddef>
#include <span>

namespace excgrid::cuda {

/// \defgroup excgrid-cuda-grid Grid weights on a GPU
///
/// The share of every atom in every point, the part of a grid build whose cost grows
/// with the square of the number of atoms, computed on the current CUDA device.

/// Multiplies weights by the shares of the owning atoms, on the GPU.
///
/// The function is a PartitionFunction, so a grid is built with it by
/// `params.partitionFunction = excgrid::cuda::ApplyPartition;`. It copies the points to
/// the device and the weights back. The weights have the same bits as on the host.
/// \param geometry The molecule.
/// \param partition PartitionKind::kDistanceSsf; the other one gives kUnsupported.
/// \param points The points in Bohr.
/// \param owners The atom that owns each point.
/// \param weights The weights to multiply.
/// \returns Nothing, or kInvalidArgument, kUnsupported, kMissingBraggSlaterRadius or
/// kDeviceFailure. The weights are unchanged after an error.
/// \ingroup excgrid-cuda-grid
[[nodiscard]] EXCGRID_XC_DEVICE_EXPORT Result<void> ApplyPartition(
    const Geometry& geometry,
    PartitionKind partition,
    std::span<const std::array<double, 3>> points,
    std::span<const std::size_t> owners,
    std::span<double> weights);

} // namespace excgrid::cuda
