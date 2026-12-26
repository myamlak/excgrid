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

/// Validates the geometry and shared grid parameters before any quadrature or
/// derivative scratch is constructed.  MHL-only inputs are checked only when
/// \p usesMhl is true; an M4-only assignment does not consume alpha,
/// exponent or radialPoints.
/// \param geometry The molecule.
/// \param params The build parameters.
/// \param usesMhl Whether any assigned radial grid uses the MHL map.
/// \returns Success, or kInvalidArgument.
[[nodiscard]] inline Result<void> ValidateGridInputs(const Geometry& geometry,
                                                     const GridParams& params,
                                                     bool usesMhl) {
    if (params.blockTarget == 0 || !std::isfinite(params.trimWeight) ||
        params.trimWeight < 0.0 ||
        (params.partition != PartitionKind::kRadiusSumSsf &&
         params.partition != PartitionKind::kDistanceSsf))
    {
        return std::unexpected(ErrorCode::kInvalidArgument);
    }

    if (usesMhl && (params.radialPoints == 0 || params.radialExponent == 0 ||
                    !(params.alpha > 0.0) || !std::isfinite(params.alpha)))
    {
        return std::unexpected(ErrorCode::kInvalidArgument);
    }

    return ValidateGridGeometry(geometry);
}

} // namespace excgrid::internal
