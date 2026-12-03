#pragma once

#include "excgrid/error.hpp"
#include "excgrid/geometry.hpp"
#include "excgrid/grid_level.hpp"
#include "excgrid/internal/lebedev_tables.hpp"

#include <array>
#include <cstddef>
#include <span>
#include <vector>

namespace excgrid {

/// \defgroup excgrid-grid Molecular block-grid construction
///
/// The radial and angular quadratures, the Becke fuzzy-cell partition and the
/// re-batched molecular blocks the kernel consumers walk.
/// \{

/// A radial quadrature for the atomic radial coordinate: the Murray-Handy-Laming
/// substitution (Mol. Phys. 78 (1993) 997) with Euler-Maclaurin trapezoidal
/// points, r(q) = alpha * (q / (1 - q))^m at q_i = i / N, N = pointCount + 1.
/// \ingroup excgrid-grid
class RadialGrid {
public:
    /// Creates the quadrature.
    /// \param pointCount Radial points; the outermost lies at alpha * pointCount^m.
    /// \param alpha Length scale of the mapping (Bohr).
    /// \param exponent The mapping exponent m; 2 is the standard choice.
    /// \returns The grid, or kInvalidArgument for a zero point count or exponent.
    static Result<RadialGrid> Create(std::size_t pointCount,
                                     double alpha,
                                     std::size_t exponent = 2);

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
class AngularGrid {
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
/// The rule is consumed exactly as given - no closure, no degree assumption -
/// so a rule built elsewhere (for example a symmetry-adapted union of
/// point-group orbits) crosses this boundary without excgrid knowing point
/// groups. The spans must outlive the call.
/// \ingroup excgrid-grid
struct AngularRuleView {
    std::span<const std::array<double, 3>> points; ///< Unit-sphere nodes.
    std::span<const double> weights; ///< One weight per node; they sum to 4 pi.
};

/// The molecular grid build parameters.
/// \ingroup excgrid-grid
struct GridParams {
    std::size_t radialPoints = 75; ///< Radial points per atom.
    std::size_t angularPoints = 302; ///< A Lebedev size (AngularGrid::kAvailableSizes).
    double alpha = 0.5; ///< Radial mapping scale, Bohr.
    std::size_t radialExponent = 2; ///< The MHL mapping exponent m.
    double trimWeight = 1e-15; ///< Points with |weight| below this are dropped.
    std::size_t blockTarget = 1024; ///< Spatial re-batching target (points per block).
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

/// The molecular integration grid: per-atom product grids combined, each point
/// Becke-weighted, trimmed and re-batched into compact blocks.
///
/// The integral of f over R^3:  sum over blocks, points: weight_i f(point_i).
/// \ingroup excgrid-grid
class BlockGrid {
public:
    /// Builds the grid for the geometry.
    /// \param geometry The molecule whose atoms center the sub-grids.
    /// \param params The build parameters.
    /// \returns The grid, or an Error from the underlying quadratures.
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
    /// its radial and angular point counts, the common parameters stay
    /// GridParams'.  An empty assignment span means the legacy level for every
    /// atom; the legacy definition is kLegacyGridLevelDefinition.  An explicit
    /// assignment must name exactly one entry per atom with no duplicates and
    /// no out-of-range indices.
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

private:
    BlockGrid(std::vector<Block> blocks, std::size_t totalPoints) noexcept;

    // The build loop shared by both factories, so the radial quadrature, the
    // partition and the re-batching cannot drift between them.
    /// One atom's resolved quadrature: the radial grid and the angular nodes
    /// its level selected.
    struct AtomQuadrature {
        const RadialGrid* radial = nullptr; ///< The atom's radial grid.
        std::span<const std::array<double, 3>> nodes; ///< Its angular nodes.
        std::span<const double> nodeWeights;          ///< One weight per node.
    };

    static Result<BlockGrid> Build(const Geometry& geometry,
                                   const GridParams& params,
                                   std::span<const AtomQuadrature> perAtom);

    std::vector<Block> _blocks;
    std::size_t _totalPoints;
};

} // namespace excgrid
