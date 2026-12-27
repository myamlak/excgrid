// The check of atom positions that grids and dispersion corrections share.

#pragma once

#include "excgrid/error.hpp"
#include "excgrid/geometry.hpp"

#include <cmath>
#include <cstddef>
#include <expected>

namespace excgrid::internal {

/// Validates that every coordinate is finite and that every two atoms are a
/// finite distance greater than zero apart.
/// \param geometry The molecule; it may be empty.
/// \returns Success, or kInvalidArgument.
[[nodiscard]] inline Result<void> ValidatePositions(const Geometry& geometry) {
    for (std::size_t a = 0; a < geometry.atoms.size(); ++a)
    {
        const auto& p = geometry.atoms[a].position;

        if (!std::isfinite(p[0]) || !std::isfinite(p[1]) || !std::isfinite(p[2]))
        {
            return std::unexpected(ErrorCode::kInvalidArgument);
        }

        for (std::size_t b = 0; b < a; ++b)
        {
            const auto& q = geometry.atoms[b].position;
            const double dx = p[0] - q[0];
            const double dy = p[1] - q[1];
            const double dz = p[2] - q[2];
            const double squared = dx * dx + dy * dy + dz * dz;

            if (!(squared > 0.0) || !std::isfinite(squared * squared * squared))
            {
                return std::unexpected(ErrorCode::kInvalidArgument);
            }
        }
    }

    return {};
}

} // namespace excgrid::internal
