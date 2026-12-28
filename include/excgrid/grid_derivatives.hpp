#pragma once

#include "excgrid/grid_export.h"

#include <cstddef>
#include <memory>
#include <span>
#include <vector>

#include "excgrid/components.hpp"
#include "excgrid/grid.hpp"

namespace excgrid {

/// \defgroup excgrid-gridderivs The grid's geometric derivative interface
///
/// How the grid points and their weights move when the nuclei move; indexed by
/// nuclear coordinate rather than by density component, and walked block by block.
/// \{

/// How deep a derivative request goes.
/// \ingroup excgrid-gridderivs
enum class DerivativeOrder : std::uint8_t {
    kFirst = 1, ///< The coordinate and weight derivatives.
    kSecond = 2, ///< Additionally their second derivatives.
};

/// Which quantities a request asks for.
/// \ingroup excgrid-gridderivs
enum class DerivativePart : std::uint8_t {
    kCoordinates = 1U << 0U, ///< The derivatives of the point positions.
    kWeights = 1U << 1U, ///< The derivatives of the quadrature weights.
};

/// The derivatives of one block, in the caller's own arrays: points in block
/// order, then the caller's 3N nuclear coordinates.
/// \ingroup excgrid-gridderivs
struct BlockDerivatives {
    /// d(position)/dR, shape {pointCount, 3, 3N}: the derivative of point p's
    /// Cartesian direction c with respect to nuclear coordinate q.
    std::span<double> positionFirst;
    /// d(weight)/dR, shape {pointCount, 3N}, when the weights were asked for.
    std::span<double> weightFirst;
    /// d2(position)/dR2, shape {pointCount, 3, 3N, 3N}, when second order was
    /// asked for.  Symmetric in the last two indices.
    std::span<double> positionSecond;
    /// d2(weight)/dR2, shape {pointCount, 3N, 3N}, when second order was asked
    /// for.  Symmetric.
    std::span<double> weightSecond;
    /// One owning-atom index per point, as the block itself carries.
    std::span<const std::size_t> atomIndex;
};

/// Sparse CSR-like first derivative of the quadrature weights in one block.
///
/// There is one sparse row per point.  `pointOffsets` has pointCount + 1
/// entries, and the entries for point p are [pointOffsets[p],
/// pointOffsets[p + 1]).  Each entry names one atom and carries its three
/// Cartesian derivatives in `values[3 * entry + axis]`, so the corresponding
/// nuclear-coordinate index is 3 * atomIndices[entry] + axis.  The values
/// include the radial and angular quadrature factor, exactly as
/// BlockDerivatives::weightFirst does.  Rows contain every atom with a
/// nonzero derivative component after the normalized-cell quotient rule and
/// the point-owner motion are applied; cells whose contribution is at or below
/// 1e-60 and factors equal to one are omitted.  Atom indices are sorted
/// ascending in each row.  Public aggregate: the fields are the API.
/// \ingroup excgrid-gridderivs
struct BlockSparseWeightDerivatives {
    std::vector<std::size_t> pointOffsets; ///< pointCount + 1 row starts.
    std::vector<std::size_t> atomIndices;  ///< Atom of each nonzero row entry.
    std::vector<double> values;            ///< Three xyz values per entry.
};

/// How a derivative request ended.
/// \ingroup excgrid-gridderivs
enum class DerivativeStatus : std::uint8_t {
    kOk = 0, ///< The values were produced.
    /// Second-order derivatives were asked for and this build does not supply them.
    kRefusedSecondOrderUnavailable = 1,
    /// The caller's buffers are too small for the block.
    kRefusedBufferTooSmall = 2,
    /// The block carries a point this geometry's grid does not produce.
    kRefusedUndifferentiableGrid = 3,
    /// The dense derivative layout cannot be represented in std::size_t.
    kRefusedSizeOverflow = 4,
};

/// One request's parameters.
/// \ingroup excgrid-gridderivs
struct DerivativeRequest {
    DerivativePart parts = DerivativePart::kCoordinates; ///< What to produce.
    DerivativeOrder order = DerivativeOrder::kFirst; ///< How deep.
    std::size_t nuclearCoordinateCount = 0; ///< 3N, the caller's ordering.
};

/// The element counts BlockDerivatives' arrays need.
/// \ingroup excgrid-gridderivs
struct BlockDerivativeSizes {
    std::size_t positionFirst = 0; ///< Elements in positionFirst.
    std::size_t weightFirst = 0; ///< Elements in weightFirst.
    std::size_t positionSecond = 0; ///< Elements in positionSecond.
    std::size_t weightSecond = 0; ///< Elements in weightSecond.
};

/// The size of each buffer a block's derivatives need.
/// \param request The request.
/// \param pointCount The block's point count.
/// \returns The element counts, in the order of BlockDerivatives.
/// \ingroup excgrid-gridderivs
[[nodiscard]] EXCGRID_GRID_EXPORT BlockDerivativeSizes SizeOf(const DerivativeRequest& request,
                                          std::size_t pointCount) noexcept;

/// Checked size computation for a dense BlockDerivatives request.
/// Returns kInvalidArgument if any required element-count product overflows
/// std::size_t.  Unlike SizeOf, this function is safe for untrusted
/// dimensions; SizeOf keeps its unchecked compatibility arithmetic.
/// \param request The request.
/// \param pointCount The block's point count.
/// \returns The element counts, or kInvalidArgument on overflow.
/// \ingroup excgrid-gridderivs
[[nodiscard]] EXCGRID_GRID_EXPORT Result<BlockDerivativeSizes> CheckedSizeOf(
    const DerivativeRequest& request, std::size_t pointCount) noexcept;

/// Produces a block's geometric derivatives, tied to the grid it was made for.
///
/// **Concurrency:** a provider instance is neither thread-safe nor re-entrant.
/// Evaluate and EvaluateSparseWeights reuse mutable per-provider scratch arrays.
/// Do not call them concurrently on the same instance, including through
/// recursive entry.  To evaluate blocks concurrently, create one provider
/// instance per worker; separate providers for the same immutable
/// Geometry/parameters are safe to use concurrently when each call has its own
/// output buffers.
/// \ingroup excgrid-gridderivs
class EXCGRID_GRID_EXPORT GridDerivativeProvider {
public:
    virtual ~GridDerivativeProvider() = default;

    /// The deepest order this provider supplies.
    /// \returns The order.
    [[nodiscard]] virtual DerivativeOrder MaxOrder() const noexcept = 0;

    /// Fills a caller's buffers with one block's derivatives.
    /// \param block The block, from the grid this provider was made for.
    /// \param request What to produce.
    /// \param derivatives The caller's buffers, sized by SizeOf.
    /// \returns kOk, or a named refusal.
    [[nodiscard]] virtual DerivativeStatus Evaluate(const Block& block,
                                                    const DerivativeRequest& request,
                                                    const BlockDerivatives& derivatives) const = 0;

    /// Fills the first derivative of every point weight in CSR-like form.
    ///
    /// This is the sparse counterpart of Evaluate(..., kWeights, kFirst,
    /// ...): it returns the same values and nuclear-coordinate convention
    /// without materialising a pointCount x 3N dense output array.  The caller
    /// owns the output vectors.  Like Evaluate, this method is const only at
    /// the API level; the implementation reuses internal scratch and is not
    /// re-entrant or thread-safe.
    /// \param block A block from the grid this provider was made for.
    /// \param nuclearCoordinateCount Exactly 3N for the provider's geometry.
    /// \param derivatives Receives pointOffsets, atomIndices and xyz values.
    /// \returns kOk, or the same identity/buffer refusals as Evaluate.
    /// \ingroup excgrid-gridderivs
    [[nodiscard]] virtual DerivativeStatus EvaluateSparseWeights(
        const Block& block,
        std::size_t nuclearCoordinateCount,
        BlockSparseWeightDerivatives& derivatives) const = 0;
};

/// Builds the provider for a geometry and a set of grid parameters.
/// \param geometry The molecule the caller's grid was built for.
/// \param params The parameters the caller's grid was built with.
/// \param order The deepest order wanted; a request past it is refused by name,
/// never answered with zeros.
/// \returns The provider, or kInvalidArgument for invalid geometry or common
/// grid parameters, kMissingBraggSlaterRadius for an untabulated element, or
/// another named error when the grid cannot be built for \p params.
/// Each returned provider owns mutable scratch and must not be shared between
/// threads; create one provider per worker.
/// \ingroup excgrid-gridderivs
[[nodiscard]] EXCGRID_GRID_EXPORT Result<std::unique_ptr<GridDerivativeProvider>> CreateGridDerivativeProvider(
    const Geometry& geometry,
    const GridParams& params,
    DerivativeOrder order = DerivativeOrder::kFirst);

/// Builds the provider for a grid built with per-atom levels: the counts come
/// from the level set, the common parameters from \p params.
/// \param geometry The molecule the caller's grid was built for.
/// \param params The common build parameters the caller used.
/// \param levels The level set the caller's grid was built with.
/// \param order The deepest order wanted.
/// \returns The provider, or a named error (kUnknownLevel,
/// kAngularSizeUnavailable, kMissingBraggSlaterRadius, or a quadrature's own).
/// \ingroup excgrid-gridderivs
[[nodiscard]] EXCGRID_GRID_EXPORT Result<std::unique_ptr<GridDerivativeProvider>> CreateGridDerivativeProvider(
    const Geometry& geometry,
    const GridParams& params,
    const GridLevelSet& levels,
    DerivativeOrder order = DerivativeOrder::kFirst);

} // namespace excgrid
