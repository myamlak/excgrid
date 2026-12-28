#pragma once

// The arguments of a PartitionFunction as the kernel reads them, prepared on the host.

#include "excgrid/grid.hpp"
#include "partition_tables.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <expected>
#include <span>

namespace excgrid::device {

/// Checks the arguments of a PartitionFunction and collects the tables of the molecule.
[[nodiscard]] inline Result<internal::PartitionTables> MakePartitionData(
    const Geometry& geometry,
    PartitionKind partition,
    std::span<const std::array<double, 3>> points,
    std::span<const std::size_t> owners,
    std::span<const double> weights) {
    if (partition != PartitionKind::kDistanceSsf)
    {
        return std::unexpected(ErrorCode::kUnsupported);
    }

    const std::size_t count = geometry.atoms.size();

    if (count == 0 || owners.size() != points.size() || weights.size() != points.size() ||
        std::any_of(owners.begin(), owners.end(), [&](std::size_t a) { return a >= count; }))
    {
        return std::unexpected(ErrorCode::kInvalidArgument);
    }

    return internal::MakePartitionTables(geometry);
}

} // namespace excgrid::device
