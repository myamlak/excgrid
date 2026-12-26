// Common input gate for every grid build and derivative-provider factory.

#pragma once

#include "excgrid/error.hpp"
#include "excgrid/grid.hpp"

#include <cmath>

namespace excgrid::internal {

/// Validates the geometry fields the grid build consumes: a non-empty atom
/// list, atomic numbers in the periodic-table range 1..118, and finite nuclear
/// coordinates.
/// \param geometry The molecule.
/// \returns Success, or kInvalidArgument.
[[nodiscard]] inline Result<void> ValidateGridGeometry(const Geometry& geometry) {
    if (geometry.atoms.empty())
    {
        return std::unexpected(ErrorCode::kInvalidArgument);
    }

    for (const Atom& atom : geometry.atoms)
    {
        if (atom.atomicNumber < 1 || atom.atomicNumber > 118)
        {
            return std::unexpected(ErrorCode::kInvalidArgument);
        }

        for (const double coordinate : atom.position)
        {
            if (!std::isfinite(coordinate))
            {
                return std::unexpected(ErrorCode::kInvalidArgument);
            }
        }
    }

    return {};
}

/// Validates the GridParams fields common to every build path: finite
/// non-negative trimWeight, positive blockTarget and a supported partition.
/// Radial and angular counts are checked by the quadrature factories where
/// those fields are actually consumed.
/// \param params The build parameters.
/// \returns Success, or kInvalidArgument.
[[nodiscard]] inline Result<void> ValidateGridParams(const GridParams& params) {
    if (!std::isfinite(params.trimWeight) || params.trimWeight < 0.0 ||
        params.blockTarget == 0 ||
        (params.partition != PartitionKind::kRadiusSumSsf &&
         params.partition != PartitionKind::kDistanceSsf))
    {
        return std::unexpected(ErrorCode::kInvalidArgument);
    }

    return {};
}

/// Validates the geometry and common grid parameters before any quadrature
/// allocation or derivative scratch is built.
/// \param geometry The molecule.
/// \param params The build parameters.
/// \returns Success, or kInvalidArgument.
[[nodiscard]] inline Result<void> ValidateGridInputs(const Geometry& geometry,
                                                     const GridParams& params) {
    const Result<void> geometryValid = ValidateGridGeometry(geometry);
    if (!geometryValid)
    {
        return geometryValid;
    }

    return ValidateGridParams(params);
}

} // namespace excgrid::internal
