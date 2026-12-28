#pragma once

// The arrays of a PartitionMolecule, built on the host.

#include "bragg_slater.hpp"
#include "excgrid/grid.hpp"
#include "partition_weight.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <expected>
#include <limits>
#include <span>
#include <vector>

namespace excgrid::device {

/// The arrays behind a PartitionMolecule.
struct PartitionData {
    std::vector<double> positions; ///< x, y, z of every atom.
    std::vector<double> radius; ///< The Bragg-Slater radii.
    std::vector<double> sqrtRadius; ///< Their square roots.
    std::vector<double> neighbourDistance; ///< The distance to the nearest other atom.
    double plateau = 0.0; ///< PartitionMolecule::plateau.
    double reach = 0.0; ///< PartitionMolecule::reach.

    /// \returns The molecule with the addresses of these arrays.
    [[nodiscard]] PartitionMolecule View() const noexcept {
        return {positions.data(),
                radius.data(),
                sqrtRadius.data(),
                neighbourDistance.data(),
                radius.size(),
                plateau,
                reach};
    }
};

/// Checks the arguments of a PartitionFunction and collects what the kernel reads.
[[nodiscard]] inline Result<PartitionData> MakePartitionData(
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

    if (owners.size() != points.size() || weights.size() != points.size() ||
        std::any_of(owners.begin(), owners.end(), [&](std::size_t a) { return a >= count; }))
    {
        return std::unexpected(ErrorCode::kInvalidArgument);
    }

    PartitionData data;
    data.neighbourDistance.assign(count, std::numeric_limits<double>::infinity());

    for (const Atom& atom : geometry.atoms)
    {
        const auto radius = internal::BraggSlaterRadius(atom.atomicNumber);

        if (!radius)
        {
            return std::unexpected(ErrorCode::kMissingBraggSlaterRadius);
        }

        data.positions.insert(data.positions.end(), atom.position.begin(), atom.position.end());
        data.radius.push_back(*radius);
        data.sqrtRadius.push_back(std::sqrt(*radius));
    }

    double largestShift = 0.0;

    for (std::size_t a = 0; a < count; ++a)
    {
        for (std::size_t b = a + 1; b < count; ++b)
        {
            const double dx = data.positions[3 * a] - data.positions[3 * b];
            const double dy = data.positions[3 * a + 1] - data.positions[3 * b + 1];
            const double dz = data.positions[3 * a + 2] - data.positions[3 * b + 2];
            const double distance = std::sqrt(dx * dx + dy * dy + dz * dz);
            const double shift =
                (data.radius[b] - data.radius[a]) / (4.0 * data.sqrtRadius[a] * data.sqrtRadius[b]);

            if (!(distance > 0.0))
            {
                return std::unexpected(ErrorCode::kInvalidArgument);
            }

            largestShift = std::max(largestShift, std::abs(std::clamp(shift, -0.5, 0.5)));
            data.neighbourDistance[a] = std::min(data.neighbourDistance[a], distance);
            data.neighbourDistance[b] = std::min(data.neighbourDistance[b], distance);
        }
    }

    // As in src/block_grid.cpp: the |mu| at which every switch has become constant.
    constexpr double kSwitchWindow = 0.64;
    const double sum = kSwitchWindow + largestShift;
    data.plateau = 2.0 * sum / (1.0 + std::sqrt(1.0 + 4.0 * largestShift * sum));
    data.reach = (1.0 + data.plateau) / (1.0 - data.plateau);
    return data;
}

} // namespace excgrid::device
