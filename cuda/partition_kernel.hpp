#pragma once

// The connection between the host code of the grid weights and their kernel.

#include "partition_weight.hpp"

#include <cstddef>

namespace excgrid::device {

/// Weights to multiply by the share of the owning atom. All addresses are device addresses.
struct PartitionRequest {
    internal::PartitionView molecule; ///< The molecule.
    const double* points = nullptr; ///< x, y, z of every point, in Bohr.
    const std::size_t* owners = nullptr; ///< The atom each point belongs to.
    double* weights = nullptr; ///< The weights.
    std::size_t count = 0; ///< The number of points.
};

/// Starts the kernel.
/// \returns False when CUDA reports an error.
bool LaunchPartition(const PartitionRequest& request, void* stream);

} // namespace excgrid::device
