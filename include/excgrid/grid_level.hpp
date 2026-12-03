#pragma once

#include <cstddef>
#include <cstdint>
#include <span>
#include <string_view>

namespace excgrid {

/// A grid level's stable identifier.  The number keys the record; the name is
/// diagnostic only.
/// \ingroup excgrid-grid
using GridLevelId = std::uint16_t;

/// The legacy level: 75 radial points by 302 Lebedev angular points — the
/// point grid every consumer has always received.
/// \ingroup excgrid-grid
inline constexpr GridLevelId kLegacyGridLevel = 1;

/// One level's definition: its identity and the actual point counts, recorded
/// together so a later catalog edit cannot make an old run record ambiguous.
/// \ingroup excgrid-grid
struct GridLevelDefinition {
    GridLevelId id = 0;        ///< The stable identifier.
    std::size_t radialPoints = 0;  ///< Radial points per atom.
    std::size_t angularPoints = 0; ///< Angular points (a Lebedev size, or the custom rule's).
    std::string_view name = {};    ///< Diagnostic only.
};

/// One atom's level assignment.
/// \ingroup excgrid-grid
struct AtomGridLevel {
    std::size_t atomIndex = 0;             ///< The atom's index.
    GridLevelId level = kLegacyGridLevel;  ///< Its level.
};

/// A resolved level set: the definitions and the per-atom assignments.  An
/// empty assignments span means the legacy level for every atom; an explicit
/// assignment must name exactly one entry per atom, with no duplicates and no
/// out-of-range indices.
/// \ingroup excgrid-grid
struct GridLevelSet {
    std::span<const GridLevelDefinition> definitions; ///< The catalog, unique ids.
    std::span<const AtomGridLevel> assignments;       ///< Per atom; empty means legacy.
};

/// The legacy level's definition, the one the library supplies without the
/// caller cataloguing it.
/// \ingroup excgrid-grid
inline constexpr GridLevelDefinition kLegacyGridLevelDefinition{1, 75, 302, "legacy"};

/// The fine level: 90 radial points by 434 Lebedev angular points (the largest
/// shipped angular rule, exact to degree 35).  Frozen by the accuracy contract
/// of `tests/grid_budget_test.cpp` on the pre-registered integrand suite over
/// six fixtures: this pair's worst-case smooth-function error does not exceed
/// the legacy level's on any fixture, while every 350-angular pair and the
/// 75-radial pair regress on benzene; the record
/// `docs/records/grid-levels-0.17.0.md` carries the measured matrix.
/// \ingroup excgrid-grid
inline constexpr GridLevelDefinition kFineGridLevelDefinition{2, 90, 434, "fine"};

} // namespace excgrid
