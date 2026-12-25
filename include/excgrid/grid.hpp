#pragma once

#include "excgrid/grid_export.h"

#include "excgrid/error.hpp"
#include "excgrid/geometry.hpp"
#include "excgrid/grid_level.hpp"
#include "excgrid/internal/lebedev_tables.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <span>
#include <string>
#include <utility>
#include <vector>

namespace excgrid {

/// \defgroup excgrid-grid Molecular block-grid construction
///
/// The radial and angular quadratures, the Becke fuzzy-cell partition and the
/// re-batched molecular blocks the kernel consumers walk.
/// \{

#if defined(_MSC_VER)
// The exported classes keep their std members private and never touch them from
// client-side inline code, so C4251 is a formality of the DLL boundary, not a
// boundary defect; suppress it around the declarations themselves so consumers
// compiling at /W4 see it suppressed too.
#pragma warning(push)
#pragma warning(disable : 4251)
#endif

/// A radial quadrature for the atomic radial coordinate: either the
/// Murray-Handy-Laming substitution (Mol. Phys. 78 (1993) 997) with
/// Euler-Maclaurin trapezoidal points, r(q) = alpha * (q / (1 - q))^m at
/// q_i = i / (pointCount + 1), or the Treutler-Ahlrichs M4 mapping
/// (J. Chem. Phys. 102 (1995) 346) at unit scale.
/// \ingroup excgrid-grid
class EXCGRID_GRID_EXPORT RadialGrid {
public:
    /// Creates the quadrature.
    /// \param pointCount Radial points.
    /// \param alpha Length scale of the MHL mapping (Bohr); unused by M4.
    /// \param exponent The MHL mapping exponent m; 2 is the standard choice;
    ///        unused by M4.
    /// \param map The radial map.
    /// \returns The grid, or kInvalidArgument for a zero or unrepresentable
    ///          point count, a non-positive or non-finite MHL alpha, a zero MHL
    ///          exponent, or an unknown map, or kNumericalFailure when the MHL
    ///          arithmetic produces non-finite or non-positive nodes or weights.
    ///          The M4 map uses unit scale and ignores alpha and exponent.
    static Result<RadialGrid> Create(std::size_t pointCount,
                                     double alpha,
                                     std::size_t exponent = 2,
                                     RadialMap map = RadialMap::kMurrayHandyLaming);

    /// The radial point count.
    /// \returns The point count.
    [[nodiscard]] std::size_t Size() const noexcept {
        return _points.size();
    }

    /// The radial points, innermost first.
    /// \returns The point span (Bohr).
    [[nodiscard]] std::span<const double> Points() const noexcept {
        return _points;
    }

    /// The radial weights (Jacobian included, no r^2 factor).
    /// \returns The weight span.
    [[nodiscard]] std::span<const double> Weights() const noexcept {
        return _weights;
    }

private:
    RadialGrid(std::vector<double> points, std::vector<double> weights) noexcept;

    std::vector<double> _points;
    std::vector<double> _weights;
};

/// A Lebedev-Laikov angular quadrature on the unit sphere: octahedrally closed,
/// exact for every polynomial of total degree <= Degree().
/// \ingroup excgrid-grid
class EXCGRID_GRID_EXPORT AngularGrid {
public:
    /// The available point counts, smallest first.
    static constexpr std::span<const std::size_t, internal::kLebedevSizeCount> kAvailableSizes =
        internal::kLebedevSizes;

    /// Creates the quadrature with the given point count.
    /// \param pointCount A size from kAvailableSizes.
    /// \returns The grid, or kInvalidArgument for a non-Lebedev count.
    static Result<AngularGrid> Create(std::size_t pointCount);

    /// The number of quadrature nodes.
    /// \returns The node count.
    [[nodiscard]] std::size_t Size() const noexcept {
        return _size;
    }

    /// The algebraic degree of exactness of the quadrature.
    /// \returns The exactness degree.
    [[nodiscard]] std::size_t Degree() const noexcept {
        return _degree;
    }

    /// The unit-sphere node at \p index (Bohr-free unit vector).
    /// \param index The node index in [0, Size()).
    /// \returns The node triple.
    [[nodiscard]] std::array<double, 3> Point(std::size_t index) const noexcept;

    /// The node weight at \p index (weights sum to 4 pi).
    /// \param index The node index in [0, Size()).
    /// \returns The weight.
    [[nodiscard]] double Weight(std::size_t index) const noexcept;

private:
    AngularGrid(std::size_t size, std::size_t degree, std::size_t offset) noexcept;

    std::size_t _size;
    std::size_t _degree;
    std::size_t _offset;
};

/// A caller-supplied angular rule: unit-sphere nodes with one weight each.
///
/// The view is consumed synchronously and exactly as supplied.  The caller
/// must ensure both spans remain alive and unmodified for the entire build or
/// provider call, every node is finite and unit length, every weight is
/// finite, and the total weight is 4*pi within the consumer's chosen
/// normalization tolerance.  Excgrid does not close a rule under a point
/// group, infer an exactness degree, renormalize weights, or require positive
/// weights; negative weights are permitted.  Use ValidateAngularRule for an
/// opt-in diagnostic check.
/// \ingroup excgrid-grid
struct AngularRuleView {
    std::span<const std::array<double, 3>> points; ///< Finite unit-sphere nodes.
    std::span<const double> weights; ///< Finite weights summing to 4*pi.
};

/// Opt-in validation for a custom angular rule: finite unit nodes and finite
/// weights summing to 4*pi within \p normalizationTolerance.  It never changes
/// or renormalizes the view and permits negative weights; it does not certify
/// polynomial exactness or symmetry.
/// \param rule The caller-owned rule view.
/// \param normalizationTolerance Positive tolerance for both node norm and
///        weight-sum checks (the sum allowance is tolerance * max(1, 4*pi)).
/// \returns Success, or kInvalidArgument for a malformed rule or tolerance.
/// \ingroup excgrid-grid
[[nodiscard]] EXCGRID_GRID_EXPORT Result<void> ValidateAngularRule(
    const AngularRuleView& rule, double normalizationTolerance = 1e-12);

/// The molecular grid build parameters.
/// \ingroup excgrid-grid
struct GridParams {
    std::size_t radialPoints = 75; ///< Radial points per atom.
    std::size_t angularPoints = 302; ///< A Lebedev size (AngularGrid::kAvailableSizes).
    double alpha = 0.5; ///< Radial mapping scale, Bohr.
    std::size_t radialExponent = 2; ///< The MHL mapping exponent m.
    double trimWeight = 1e-15; ///< Non-negative finite threshold; points with |weight| below this are dropped.
    std::size_t blockTarget = 1024; ///< Positive spatial re-batching target (points per block).
    PartitionKind partition = PartitionKind::kRadiusSumSsf; ///< The atom partition.
};

/// One spatial block: the parallel and cache unit every consumer walks.  Points
/// are Bohr coordinates; weights include the r^2 volume element and the
/// normalized Becke partition weight.
/// \ingroup excgrid-grid
struct Block {
    std::size_t pointCount = 0; ///< Points in the block.
    std::vector<std::array<double, 3>> points; ///< pointCount positions, Bohr.
    std::vector<double> weights; ///< pointCount quadrature weights.
    std::vector<std::size_t> atomIndex; ///< pointCount owning atoms.
};

/// One atom's row of the build record: its level identity, the actual point
/// counts, and the points before and after the trim.
/// \ingroup excgrid-grid
struct AtomGridRecord {
    std::size_t atomIndex = 0;      ///< The atom's index.
    std::uint16_t level = 0;        ///< Its level ID (kLegacyGridLevel for the legacy path).
    std::size_t radialPoints = 0;   ///< Radial points the level gave it.
    std::size_t angularPoints = 0;  ///< Maximum angular points the level gave it.
    std::size_t rawProductPoints = 0; ///< Radial times the resolved per-shell angular count, before the trim.
    std::size_t retainedPoints = 0; ///< Points of this atom in the final grid.
    /// Per-shell angular count histogram: (angular points, number of shells),
    /// ascending by angular count.  Unpruned levels carry one entry.
    std::vector<std::pair<std::size_t, std::size_t>> shellHistogram;
};

/// One used level's pruning schedule, copied into the build record so a
/// pruned run is reproducible without the catalog source.
/// \ingroup excgrid-grid
struct GridLevelScheduleRecord {
    std::uint16_t level = 0;             ///< The level ID.
    std::vector<AngularRegion> regions;  ///< Its schedule regions, in catalog order.
};

/// What the final grid was built from: the per-atom facts, the common
/// parameters, and whether a caller-supplied angular rule was used.  It
/// states the final grid, never the provisional one a caller may have
/// evaluated before choosing its levels.
/// \ingroup excgrid-grid
struct GridBuildRecord {
    std::vector<AtomGridRecord> atoms; ///< One row per atom, in input order.
    std::vector<GridLevelScheduleRecord> levelSchedules; ///< Pruning schedules of the used pruned levels.
    std::size_t blockCount = 0;        ///< Blocks in the final grid.
    std::size_t totalRawPoints = 0;    ///< Sum of the atoms' raw product points, before the trim.
    std::size_t totalRetainedPoints = 0; ///< Points in the final grid.
    std::size_t blockTarget = 0;         ///< The re-batching target the build used.
    double trimWeight = 0.0;             ///< The weight threshold the build used.
    PartitionKind partition = PartitionKind::kRadiusSumSsf; ///< The atom partition used.
    RadialMap radialMap = RadialMap::kMurrayHandyLaming;    ///< The radial map used.
    bool usedCustomAngularRule = false;  ///< True for the AngularRuleView overloads.
    std::string angularRuleName;         ///< Empty: no stable rule name is supplied.
};

/// The molecular integration grid: per-atom product grids combined, each point
/// Becke-weighted, trimmed and re-batched into compact blocks.
///
/// The integral of f over R^3:  sum over blocks, points: weight_i f(point_i).
///
/// Every Create overload validates the common inputs before allocating a
/// quadrature: a non-empty geometry with finite coordinates and atomic numbers
/// in 1..118, a finite non-negative GridParams::trimWeight, a positive
/// GridParams::blockTarget and a supported GridParams::partition.  Invalid
/// inputs return kInvalidArgument; a valid element outside the Bragg-Slater
/// table returns kMissingBraggSlaterRadius.
/// \ingroup excgrid-grid
class EXCGRID_GRID_EXPORT BlockGrid {
public:
    /// Builds the grid for the geometry.
    /// \param geometry The molecule whose atoms center the sub-grids.
    /// \param params The build parameters.
    /// \returns The grid, or a named Error from input validation or the
    ///          underlying quadratures.
    static Result<BlockGrid> Create(const Geometry& geometry, const GridParams& params = {});

    /// Builds the grid from a caller-supplied angular rule.
    ///
    /// The radial quadrature, the Becke partition, the weight trim and the
    /// spatial re-batching are those of the Lebedev overload; only the
    /// angular source differs, and its own size replaces
    /// GridParams::angularPoints.
    /// \param geometry The molecule whose atoms center the sub-grids.
    /// \param params The build parameters (angularPoints is unused).
    /// \param rule The angular nodes and weights; the spans must outlive
    ///        the call.
    /// \returns The grid, or kInvalidArgument for an invalid radial
    ///          parameter or an empty or size-mismatched rule.
    static Result<BlockGrid> Create(const Geometry& geometry,
                                    const GridParams& params,
                                    const AngularRuleView& rule);

    /// Builds the grid from a resolved level set: each atom's level selects
    /// its radial map and its radial and angular point counts, the common
    /// parameters stay GridParams'.  An empty assignment span means the legacy
    /// level for every atom; the legacy definition is
    /// kLegacyGridLevelDefinition.  An explicit assignment must name exactly
    /// one entry per atom with no duplicates and no out-of-range indices.  All
    /// used levels must share one RadialMap; a mixed map is refused with
    /// kInvalidArgument.
    ///
    /// The existing Create overloads keep their own code path; this one shares
    /// the same per-atom construction, trimming and re-batching, so the point
    /// order and weights agree atom by atom.
    /// \param geometry The molecule whose atoms center the sub-grids.
    /// \param params The common build parameters (radialPoints and
    ///        angularPoints are supplied per level).
    /// \param levels The definitions and the per-atom assignments.
    /// \returns The grid, or kUnknownLevel for an assignment without a
    ///          definition, kAngularSizeUnavailable for a non-Lebedev angular
    ///          count, or an invalid-assignment refusal.
    static Result<BlockGrid> Create(const Geometry& geometry,
                                    const GridParams& params,
                                    const GridLevelSet& levels);

    /// Builds the grid from a caller-supplied angular rule and a resolved level
    /// set: every level's radial count is honoured, the angular rule is the
    /// caller's for every atom, and each level's angularPoints must equal the
    /// rule's size (the rule-to-level relation is explicit, never silent).
    /// \param geometry The molecule whose atoms center the sub-grids.
    /// \param params The common build parameters.
    /// \param rule The angular nodes and weights; the spans must outlive
    ///        the call.
    /// \param levels The definitions and the per-atom assignments.
    /// \returns The grid, or a named refusal.
    static Result<BlockGrid> Create(const Geometry& geometry,
                                    const GridParams& params,
                                    const AngularRuleView& rule,
                                    const GridLevelSet& levels);

    /// Wraps an already ordered point/weight/atom set as a grid, without
    /// rebuilding or reordering it. This is the import side of a shared-grid
    /// contract: the caller supplies the exact points and weights exported by
    /// another implementation (or earlier from Export), and the engine walks
    /// those numbers verbatim. Each block must have matching point, weight and
    /// atom-index counts and finite entries.
    /// \param blocks The blocks in walk order; at least one non-empty block.
    /// \returns The grid, or kInvalidArgument for malformed or empty input.
    static Result<BlockGrid> CreateFromBlocks(std::vector<Block> blocks);

    /// The number of blocks.
    /// \returns The block count.
    [[nodiscard]] std::size_t BlockCount() const noexcept {
        return _blocks.size();
    }

    /// The blocks, in iteration order.
    /// \returns The block span.
    [[nodiscard]] std::span<const Block> Blocks() const noexcept {
        return _blocks;
    }

    /// The total point count across all blocks.
    /// \returns The total point count.
    [[nodiscard]] std::size_t TotalPointCount() const noexcept {
        return _totalPoints;
    }

    /// The build record of the final grid.
    /// \returns The record.
    [[nodiscard]] const GridBuildRecord& BuildRecord() const noexcept {
        return _record;
    }

private:
    BlockGrid(std::vector<Block> blocks, std::size_t totalPoints, GridBuildRecord record);

    // The build loop shared by both factories, so the radial quadrature, the
    // partition and the re-batching cannot drift between them.  The seed
    // record carries each atom's level identity and counts; the build fills
    // in what only the final point set can report.
    /// One angular basis a pruned level can select: its size and its nodes.
    struct AngularBasis {
        std::size_t angularPoints = 0;                 ///< Its Lebedev size.
        std::vector<std::array<double, 3>> nodes;      ///< Unit-sphere nodes.
        std::vector<double> weights;                   ///< One weight per node.
    };

    /// One atom's resolved quadrature: the radial grid, the angular nodes its
    /// level selected (unpruned), or the pruning schedule and the angular bases
    /// it chooses from (pruned).
    struct AtomQuadrature {
        const RadialGrid* radial = nullptr; ///< The atom's radial grid.
        std::span<const std::array<double, 3>> nodes; ///< The single angular basis (unpruned).
        std::span<const double> nodeWeights;          ///< One weight per node.
        const GridLevelDefinition* level = nullptr;   ///< The level definition when a level set is used.
        std::span<const AngularBasis> bases = {};     ///< The level's angular bases (pruned).
        int atomicNumber = 0;                         ///< The element, for the SG-1 row group.
        double braggSlaterRadius = 0.0;               ///< R_BS(Z) in Bohr (pruned levels).
    };

    static Result<BlockGrid> Build(const Geometry& geometry,
                                   const GridParams& params,
                                   std::span<const AtomQuadrature> perAtom,
                                   GridBuildRecord record);

    std::vector<Block> _blocks;
    std::size_t _totalPoints;
    GridBuildRecord _record;
};

#if defined(_MSC_VER)
#pragma warning(pop)
#endif

} // namespace excgrid
