// The level-set resolver shared by the grid build and the derivative provider,
// so the two cannot drift on assignment validation.

#pragma once

#include "excgrid/error.hpp"
#include "excgrid/geometry.hpp"
#include "excgrid/grid_level.hpp"
#include "excgrid/internal/lebedev_tables.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

namespace excgrid::internal {

/// A validated level set: the catalog (the library's legacy entry first, then
/// the caller's, unique ids) and each atom's index into it.
struct ResolvedLevels {
    std::vector<GridLevelDefinition> catalog;
    std::vector<std::size_t> perAtom;
};

/// Whether \p count is one of the shipped Lebedev angular sizes.
[[nodiscard]] inline bool IsShippedLebedevSize(std::size_t count) noexcept {
    return std::find(kLebedevSizes.begin(), kLebedevSizes.end(), count) != kLebedevSizes.end();
}

/// The SG-1 row group of an element: H-He (Z <= 2), Li-Ne (Z <= 10), heavier.
[[nodiscard]] inline std::uint8_t PruningRowGroup(int atomicNumber) noexcept {
    if (atomicNumber <= 2)
    {
        return kPruningRowHydrogenHelium;
    }
    if (atomicNumber <= 10)
    {
        return kPruningRowLithiumNeon;
    }
    return kPruningRowHeavier;
}

/// Validates a level's pruning schedule: three row groups, each a strictly
/// increasing sequence of positive bounds ending at +infinity, shipped Lebedev
/// sizes not above the level's maximum, and a maximum equal to angularPoints.
[[nodiscard]] inline Result<void> ValidateLevelPruning(const GridLevelDefinition& definition) {
    if (definition.pruning.empty())
    {
        return {};
    }

    std::array<double, 3> lastBound = {0.0, 0.0, 0.0};
    std::array<bool, 3> closed = {false, false, false};
    std::size_t maximum = 0;

    for (const AngularRegion& region : definition.pruning)
    {
        if (region.rowGroup > kPruningRowHeavier)
        {
            return std::unexpected(ErrorCode::kInvalidArgument);
        }

        const std::size_t row = region.rowGroup;

        if (closed[row] || region.angularPoints == 0)
        {
            return std::unexpected(ErrorCode::kInvalidArgument);
        }
        if (!IsShippedLebedevSize(region.angularPoints))
        {
            return std::unexpected(ErrorCode::kAngularSizeUnavailable);
        }
        if (region.angularPoints > definition.angularPoints)
        {
            return std::unexpected(ErrorCode::kInvalidArgument);
        }

        maximum = std::max(maximum, region.angularPoints);

        const double bound = region.upperRadiusRatio;

        if (!(bound > lastBound[row]))
        {
            return std::unexpected(ErrorCode::kInvalidArgument);
        }

        if (std::isinf(bound))
        {
            closed[row] = true;
        }
        else if (!(bound != 0.0 && std::isfinite(bound)))
        {
            return std::unexpected(ErrorCode::kInvalidArgument);
        }

        lastBound[row] = bound;
    }

    for (const bool end : closed)
    {
        if (!end)
        {
            return std::unexpected(ErrorCode::kInvalidArgument);
        }
    }

    if (maximum != definition.angularPoints)
    {
        return std::unexpected(ErrorCode::kInvalidArgument);
    }

    return {};
}

/// The angular count a level gives one radial shell: unpruned levels use
/// angularPoints everywhere; pruned levels select the region from
/// r / R_BS(Z) and the element's SG-1 row group.  The schedule is validated
/// before any build or provider call, so a region always matches.
[[nodiscard]] inline std::size_t ShellAngularPoints(const GridLevelDefinition& level,
                                                    int atomicNumber,
                                                    double radius,
                                                    double braggSlaterRadius) noexcept {
    if (level.pruning.empty())
    {
        return level.angularPoints;
    }

    const std::uint8_t row = PruningRowGroup(atomicNumber);
    const double ratio = radius / braggSlaterRadius;

    for (const AngularRegion& region : level.pruning)
    {
        if (region.rowGroup == row && ratio <= region.upperRadiusRatio)
        {
            return region.angularPoints;
        }
    }

    return level.angularPoints;
}

/// Resolves and validates a level set against a geometry: an empty assignment
/// span means the legacy level everywhere; an explicit assignment must name
/// exactly one entry per atom, with no duplicates and no out-of-range indices
/// and every ID must resolve.
/// \param geometry The molecule the assignments are checked against.
/// \param levels The definitions and the assignments.
/// \returns The resolution, or kUnknownLevel / kInvalidArgument.
[[nodiscard]] inline Result<ResolvedLevels> ResolveLevels(const Geometry& geometry,
                                                          const GridLevelSet& levels) {
    ResolvedLevels resolved;
    resolved.catalog.push_back(kLegacyGridLevelDefinition);

    for (const GridLevelDefinition& definition : levels.definitions)
    {
        for (const GridLevelDefinition& existing : resolved.catalog)
        {
            if (existing.id == definition.id)
            {
                return std::unexpected(ErrorCode::kInvalidArgument);
            }
        }

        if (definition.radialPoints == 0 || definition.angularPoints == 0)
        {
            return std::unexpected(ErrorCode::kInvalidArgument);
        }

        if (definition.radialMap != RadialMap::kMurrayHandyLaming &&
            definition.radialMap != RadialMap::kTreutlerAhlrichsM4)
        {
            return std::unexpected(ErrorCode::kInvalidArgument);
        }

        const Result<void> pruning = ValidateLevelPruning(definition);
        if (!pruning)
        {
            return std::unexpected(pruning.error());
        }

        resolved.catalog.push_back(definition);
    }

    const std::size_t atoms = geometry.atoms.size();

    if (levels.assignments.empty())
    {
        resolved.perAtom.assign(atoms, 0);
        return resolved;
    }

    if (levels.assignments.size() != atoms)
    {
        return std::unexpected(ErrorCode::kInvalidArgument);
    }

    resolved.perAtom.assign(atoms, 0);
    std::vector<bool> seen(atoms, false);

    for (const AtomGridLevel& assignment : levels.assignments)
    {
        if (assignment.atomIndex >= atoms || seen[assignment.atomIndex])
        {
            return std::unexpected(ErrorCode::kInvalidArgument);
        }

        seen[assignment.atomIndex] = true;

        std::size_t index = 0;
        bool found = false;

        for (std::size_t i = 0; i < resolved.catalog.size(); ++i)
        {
            if (resolved.catalog[i].id == assignment.level)
            {
                index = i;
                found = true;
                break;
            }
        }

        if (!found)
        {
            return std::unexpected(ErrorCode::kUnknownLevel);
        }

        resolved.perAtom[assignment.atomIndex] = index;
    }

    return resolved;
}

/// The one radial map shared by a resolved level set's used levels.  A build
/// record carries a single map, so mixed maps among used levels are refused
/// with kInvalidArgument rather than recorded ambiguously.
/// \param resolved The resolved level set.
/// \returns The used radial map, or kInvalidArgument for a mixed assignment.
[[nodiscard]] inline Result<RadialMap> UsedRadialMap(const ResolvedLevels& resolved) {
    if (resolved.perAtom.empty())
    {
        return RadialMap::kMurrayHandyLaming;
    }

    const RadialMap map = resolved.catalog[resolved.perAtom.front()].radialMap;

    for (const std::size_t index : resolved.perAtom)
    {
        if (resolved.catalog[index].radialMap != map)
        {
            return std::unexpected(ErrorCode::kInvalidArgument);
        }
    }

    return map;
}

} // namespace excgrid::internal
