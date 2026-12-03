// The level-set resolver shared by the grid build and the derivative provider,
// so the two cannot drift on assignment validation.

#pragma once

#include "excgrid/error.hpp"
#include "excgrid/geometry.hpp"
#include "excgrid/grid_level.hpp"

#include <cstddef>
#include <vector>

namespace excgrid::internal {

/// A validated level set: the catalog (the library's legacy entry first, then
/// the caller's, unique ids) and each atom's index into it.
struct ResolvedLevels {
    std::vector<GridLevelDefinition> catalog;
    std::vector<std::size_t> perAtom;
};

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

} // namespace excgrid::internal
