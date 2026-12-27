#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>
#include <string_view>

namespace excgrid {

/// A grid level's stable identifier.  The number keys the record; the name is
/// diagnostic only.
/// \ingroup excgrid-grid
using GridLevelId = std::uint16_t;

/// The radial map a grid level uses to place its radial points.
/// \ingroup excgrid-grid
enum class RadialMap : std::uint8_t {
    kMurrayHandyLaming = 0, ///< The Murray-Handy-Laming map, r = alpha (q/(1-q))^m.
    kTreutlerAhlrichsM4 = 1, ///< The Treutler-Ahlrichs M4 map, unit scale.
};

/// The atom partition used to combine the atomic sub-grids.
/// \ingroup excgrid-grid
enum class PartitionKind : std::uint8_t {
    kRadiusSumSsf =
        0, ///< Cell boundaries from sums of atomic radii; the default before 0.40, less accurate.
    kDistanceSsf = 1, ///< Cell boundaries from the distances between nuclei, adjusted for size
                      ///< (Treutler); the default.
};

/// The legacy level: 75 radial points by 302 Lebedev angular points — the
/// point grid every consumer has always received.
/// \ingroup excgrid-grid
inline constexpr GridLevelId kLegacyGridLevel = 1;

/// The hydrogen-helium row group of a pruning schedule (Z <= 2).
/// \ingroup excgrid-grid
inline constexpr std::uint8_t kPruningRowHydrogenHelium = 0;

/// The lithium-neon row group of a pruning schedule (3 <= Z <= 10).
/// \ingroup excgrid-grid
inline constexpr std::uint8_t kPruningRowLithiumNeon = 1;

/// The heavier-elements row group of a pruning schedule (Z > 10).
/// \ingroup excgrid-grid
inline constexpr std::uint8_t kPruningRowHeavier = 2;

/// One region of an angular pruning schedule: radial shells whose
/// r / R_BS(Z) falls at or below \c upperRadiusRatio (and above the previous
/// region's bound of the same row group) get \c angularPoints nodes.
/// \ingroup excgrid-grid
struct AngularRegion {
    double upperRadiusRatio =
        0.0; ///< Upper bound of r / R_BS(Z); +infinity on a row's last region.
    std::size_t angularPoints = 0; ///< A shipped Lebedev size.
    std::uint8_t rowGroup =
        kPruningRowHydrogenHelium; ///< The SG-1 row group (Z <= 2, <= 10, heavier).
};

/// One level's definition: its identity and the actual point counts, recorded
/// together so a later catalog edit cannot make an old run record ambiguous.
/// \ingroup excgrid-grid
struct GridLevelDefinition {
    GridLevelId id = 0; ///< The stable identifier.
    std::size_t radialPoints = 0; ///< Radial points per atom.
    std::size_t angularPoints =
        0; ///< Maximum angular points (a Lebedev size, or the custom rule's).
    std::string_view name = {}; ///< Diagnostic only.
    /// Shell-wise angular schedule: empty means unpruned (every shell uses
    /// angularPoints).  Non-empty must give each of the three row groups a
    /// strictly increasing sequence of regions ending at +infinity, use shipped
    /// Lebedev sizes, and have angularPoints as its maximum count.  The spans
    /// must outlive the build or provider call that reads them.
    std::span<const AngularRegion> pruning = {};
    /// The radial map for this level's shells.
    RadialMap radialMap = RadialMap::kMurrayHandyLaming;
};

/// One atom's level assignment.
/// \ingroup excgrid-grid
struct AtomGridLevel {
    std::size_t atomIndex = 0; ///< The atom's index.
    GridLevelId level = kLegacyGridLevel; ///< Its level.
};

/// A resolved level set: the definitions and the per-atom assignments.  An
/// empty assignments span means the legacy level for every atom; an explicit
/// assignment must name exactly one entry per atom, with no duplicates and no
/// out-of-range indices.
/// \ingroup excgrid-grid
struct GridLevelSet {
    std::span<const GridLevelDefinition> definitions; ///< The catalog, unique ids.
    std::span<const AtomGridLevel> assignments; ///< Per atom; empty means legacy.
};

/// The legacy level's definition, the one the library supplies without the
/// caller cataloguing it.
/// \ingroup excgrid-grid
inline constexpr GridLevelDefinition kLegacyGridLevelDefinition{1, 75, 302, "legacy"};

/// The fine level: 90 radial and 434 angular points.  In tests/grid_budget_test.cpp its
/// error is smaller than that of the default level for all six molecules.
/// \ingroup excgrid-grid
inline constexpr GridLevelDefinition kFineGridLevelDefinition{2, 90, 434, "fine"};

/// The fine-pruned level: 90 radial points, and fewer angular points near the nucleus,
/// by distance in units of the Bragg-Slater radius: 110, 194, 434, 434, 434 up to neon
/// and 86, 302, 302, 434, 434 for heavier atoms.  Benzene has 43 % fewer points than
/// with the fine level, and in tests/grid_budget_test.cpp no error is larger.
/// \ingroup excgrid-grid
inline constexpr GridLevelId kFinePrunedGridLevel = 3;

/// The shell-wise schedule of kFinePrunedGridLevelDefinition: 15 regions,
/// five per SG-1 row group, ending at +infinity.
/// \ingroup excgrid-grid
inline constexpr std::array<AngularRegion, 15> kFinePrunedAngularSchedule = {{
    // H-He: bounds 0.25 / 0.5 / 1.0 / 4.5 / infinity.
    {0.25, 110, kPruningRowHydrogenHelium},
    {0.5, 194, kPruningRowHydrogenHelium},
    {1.0, 434, kPruningRowHydrogenHelium},
    {4.5, 434, kPruningRowHydrogenHelium},
    {std::numeric_limits<double>::infinity(), 434, kPruningRowHydrogenHelium},
    // Li-Ne: bounds 0.1667 / 0.5 / 0.9 / 3.5 / infinity.
    {0.1667, 110, kPruningRowLithiumNeon},
    {0.5, 194, kPruningRowLithiumNeon},
    {0.9, 434, kPruningRowLithiumNeon},
    {3.5, 434, kPruningRowLithiumNeon},
    {std::numeric_limits<double>::infinity(), 434, kPruningRowLithiumNeon},
    // Heavier: bounds 0.1 / 0.4 / 0.8 / 2.5 / infinity.
    {0.1, 86, kPruningRowHeavier},
    {0.4, 302, kPruningRowHeavier},
    {0.8, 302, kPruningRowHeavier},
    {2.5, 434, kPruningRowHeavier},
    {std::numeric_limits<double>::infinity(), 434, kPruningRowHeavier},
}};

/// The fine-pruned level's definition: 90 radial points, maximum angular
/// count 434 and the measured shell-wise schedule above.
/// \ingroup excgrid-grid
inline constexpr GridLevelDefinition kFinePrunedGridLevelDefinition{
    3, 90, 434, "fine-pruned", kFinePrunedAngularSchedule};

} // namespace excgrid
