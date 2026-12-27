#include "excgrid/grid_derivatives.hpp"

#include "block_grid_derivatives.hpp"
#include "grid_derivs.hpp"
#include "grid_level_internal.hpp"
#include "grid_symmetry.hpp"
#include "grid_validation.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iterator>
#include <limits>
#include <memory>
#include <optional>
#include <utility>
#include <vector>

namespace excgrid {

namespace {

[[nodiscard]] bool CheckedMultiply(std::size_t left,
                                   std::size_t right,
                                   std::size_t& result) noexcept {
    if (right != 0U && left > std::numeric_limits<std::size_t>::max() / right)
    {
        return false;
    }
    result = left * right;
    return true;
}

[[nodiscard]] bool CheckedProduct(std::span<const std::size_t> factors,
                                  std::size_t& result) noexcept {
    result = 1U;
    for (const std::size_t factor : factors)
    {
        if (!CheckedMultiply(result, factor, result))
        {
            return false;
        }
    }
    return true;
}

} // namespace

BlockDerivativeSizes SizeOf(const DerivativeRequest& request, std::size_t pointCount) noexcept {
    const bool coordinates = (static_cast<std::uint8_t>(request.parts) &
                              static_cast<std::uint8_t>(DerivativePart::kCoordinates)) != 0U;
    const bool weights = (static_cast<std::uint8_t>(request.parts) &
                          static_cast<std::uint8_t>(DerivativePart::kWeights)) != 0U;
    const bool second = request.order == DerivativeOrder::kSecond;
    const std::size_t n = request.nuclearCoordinateCount;

    BlockDerivativeSizes sizes;
    if (coordinates)
    {
        sizes.positionFirst = pointCount * 3U * n;
        if (second)
        {
            sizes.positionSecond = pointCount * 3U * n * n;
        }
    }
    if (weights)
    {
        sizes.weightFirst = pointCount * n;
        if (second)
        {
            sizes.weightSecond = pointCount * n * n;
        }
    }
    return sizes;
}

Result<BlockDerivativeSizes> CheckedSizeOf(const DerivativeRequest& request,
                                           std::size_t pointCount) noexcept {
    const bool coordinates = (static_cast<std::uint8_t>(request.parts) &
                              static_cast<std::uint8_t>(DerivativePart::kCoordinates)) != 0U;
    const bool weights = (static_cast<std::uint8_t>(request.parts) &
                          static_cast<std::uint8_t>(DerivativePart::kWeights)) != 0U;
    const bool second = request.order == DerivativeOrder::kSecond;
    const std::size_t n = request.nuclearCoordinateCount;

    BlockDerivativeSizes sizes;
    const std::array<std::size_t, 3> positionFirstFactors{pointCount, 3U, n};
    const std::array<std::size_t, 4> positionSecondFactors{pointCount, 3U, n, n};
    const std::array<std::size_t, 2> weightFirstFactors{pointCount, n};
    const std::array<std::size_t, 3> weightSecondFactors{pointCount, n, n};

    if (coordinates && !CheckedProduct(positionFirstFactors, sizes.positionFirst))
    {
        return std::unexpected(ErrorCode::kInvalidArgument);
    }
    if (coordinates && second && !CheckedProduct(positionSecondFactors, sizes.positionSecond))
    {
        return std::unexpected(ErrorCode::kInvalidArgument);
    }
    if (weights && !CheckedProduct(weightFirstFactors, sizes.weightFirst))
    {
        return std::unexpected(ErrorCode::kInvalidArgument);
    }
    if (weights && second && !CheckedProduct(weightSecondFactors, sizes.weightSecond))
    {
        return std::unexpected(ErrorCode::kInvalidArgument);
    }
    return sizes;
}

namespace {

/// Whether a request's part mask asks for \p part.
[[nodiscard]] bool AsksFor(DerivativePart parts, DerivativePart part) noexcept {
    return (static_cast<std::uint8_t>(parts) & static_cast<std::uint8_t>(part)) != 0U;
}

/// How far a rebuilt position may sit from the block's before the point is
/// called a different point.  Relative and absolute: separate translation units
/// may contract R + rho*n differently.
constexpr double kIdentityTolerance = 1e-12;

/// How far this pass's weight may sit from the one the block carries before the
/// block is called a different grid's.
constexpr double kWeightTolerance = 1e-10;

/// The number of points for which a point of the block stands.
[[nodiscard]] double Multiplicity(const Block& block, std::size_t index) noexcept {
    return block.multiplicity.empty() ? 1.0 : static_cast<double>(block.multiplicity[index]);
}

/// One atom's angular basis set: a single basis for an unpruned level, or one
/// per distinct angular size of a pruning schedule (ascending by size).
struct AtomBasis {
    std::vector<derivs::GridBasis> bases; ///< The angular bases; radial is the same in each.
    std::vector<std::vector<double>> nodes; ///< Flat angular nodes per basis.
    std::vector<AngularRegion> pruning; ///< Copied schedule; empty for an unpruned level.
    std::uint8_t rowGroup = 0; ///< The atom's SG-1 row group.
    double braggSlaterRadius = 0.0; ///< R_BS(Z) in Bohr.

    /// The basis index for a shell at \p radius.
    [[nodiscard]] std::size_t Select(double radius) const noexcept {
        if (pruning.empty())
        {
            return 0;
        }

        const double ratio = radius / braggSlaterRadius;
        for (const AngularRegion& region : pruning)
        {
            if (region.rowGroup == rowGroup && ratio <= region.upperRadiusRatio)
            {
                for (std::size_t i = 0; i < bases.size(); ++i)
                {
                    if (bases[i].angular.Size() == region.angularPoints)
                    {
                        return i;
                    }
                }
                return 0;
            }
        }
        return 0;
    }
};

[[nodiscard]] std::vector<double> FlatNodes(const AngularGrid& angular) {
    std::vector<double> flat(3U * angular.Size());
    for (std::size_t node = 0; node < angular.Size(); ++node)
    {
        const std::array<double, 3> direction = angular.Point(node);
        std::copy(direction.begin(), direction.end(), flat.begin() + (3U * node));
    }
    return flat;
}

/// Turns the angular rules as the grid of a symmetric molecule has them.
[[nodiscard]] Result<void> OrientBases(const Geometry& geometry,
                                       const GridParams& params,
                                       std::vector<AtomBasis>& perAtom) {
    const Result<std::vector<internal::AtomSymmetry>> symmetry =
        internal::ResolveSymmetry(geometry, params.symmetry, true);

    if (!symmetry)
    {
        return std::unexpected(symmetry.error());
    }

    for (std::size_t a = 0; a < perAtom.size(); ++a)
    {
        if (!(*symmetry)[a].oriented)
        {
            continue;
        }

        for (std::size_t i = 0; i < perAtom[a].bases.size(); ++i)
        {
            AngularGrid& angular = perAtom[a].bases[i].angular;
            angular = angular.Rotated((*symmetry)[a].orientation);
            perAtom[a].nodes[i] = FlatNodes(angular);
        }
    }

    return {};
}

/// Recovers the product-grid identity of a block point from its position; the
/// identity is accepted only when rebuilding the position reproduces the point.
/// \param atomBasis The owner atom's angular bases and pruning schedule.
/// \param out Receives the identity, when there is one.
/// \returns Whether the point is one of this grid's.
[[nodiscard]] bool RecoverIdentity(const Geometry& geometry,
                                   const AtomBasis& atomBasis,
                                   const Block& block,
                                   std::size_t index,
                                   derivs::PointId& out) {
    const std::size_t atom = block.atomIndex[index];
    const std::array<double, 3>& point = block.points[index];
    const std::array<double, 3>& center = geometry.atoms[atom].position;
    const double dx = point[0] - center[0];
    const double dy = point[1] - center[1];
    const double dz = point[2] - center[2];
    const double distance = std::sqrt(dx * dx + dy * dy + dz * dz);
    if (!(distance > 0.0))
    {
        return false;
    }

    const std::span<const double> radii = atomBasis.bases.front().radial.Points();
    const auto above = std::lower_bound(radii.begin(), radii.end(), distance);
    std::size_t radial = 0;
    if (above == radii.begin())
    {
        radial = 0;
    } else if (above == radii.end())
    {
        radial = radii.size() - 1;
    } else
    {
        const std::size_t high = static_cast<std::size_t>(above - radii.begin());
        radial = (distance - radii[high - 1] <= radii[high] - distance) ? high - 1 : high;
    }

    out.atom = atom;
    out.radial = radial;

    const std::size_t basisIndex = atomBasis.Select(radii[radial]);
    const derivs::GridBasis& basis = atomBasis.bases[basisIndex];
    const std::vector<double>& nodes = atomBasis.nodes[basisIndex];

    const auto reproduces = [&](std::size_t angular) {
        out.angular = angular;
        const std::array<double, 3> rebuilt =
            derivs::PointPosition(geometry, basis.radial, basis.angular, out);
        for (std::size_t k = 0; k < 3; ++k)
        {
            if (std::abs(rebuilt[k] - point[k]) > kIdentityTolerance * (1.0 + std::abs(point[k])))
            {
                return false;
            }
        }
        return true;
    };

    const double inverse = 1.0 / distance;
    std::size_t angular = 0;
    double best = -2.0;
    for (std::size_t node = 0; node < basis.angular.Size(); ++node)
    {
        const double* direction = nodes.data() + (3U * node);
        const double alignment =
            (dx * direction[0] + dy * direction[1] + dz * direction[2]) * inverse;
        if (alignment > best)
        {
            best = alignment;
            angular = node;
        }
    }

    return reproduces(angular);
}

} // namespace

/// The geometry, the quadratures, the trim threshold and the work arrays.
struct BlockGridDerivativeProvider::State {
    State(Geometry molecule,
          std::vector<AtomBasis> perAtomBasis,
          double threshold,
          derivs::DerivativeOrder depth,
          derivs::DerivativeScratch work) :
        geometry(std::move(molecule)), basis(std::move(perAtomBasis)), trimWeight(threshold),
        order(depth), scratch(std::move(work)) {}

    Geometry geometry; ///< The molecule, as the grid was built for it.
    std::vector<AtomBasis> basis; ///< One atom's angular bases each.
    double trimWeight = 0.0; ///< The build's threshold for keeping a point.
    derivs::DerivativeOrder order = derivs::DerivativeOrder::kFirst; ///< What to compute.

    derivs::DerivativeScratch scratch; ///< The derivative pass's work arrays.
    derivs::PointWeightDerivatives weight; ///< One point's weight derivatives.
    derivs::PointCoordinateDerivatives coordinates; ///< One point's coordinate derivatives.
    std::vector<derivs::PointId> identity; ///< One recovered identity per block point.
};

Result<BlockGridDerivativeProvider> BlockGridDerivativeProvider::Create(const Geometry& geometry,
                                                                        const GridParams& params,
                                                                        DerivativeOrder order) {
    const Result<void> inputs = internal::ValidateGridInputs(geometry, params, true);
    if (!inputs)
    {
        return std::unexpected(inputs.error());
    }

    Result<derivs::GridBasis> basis = derivs::MakeGridBasis(params);
    if (!basis)
    {
        return std::unexpected(basis.error());
    }

    const derivs::DerivativeOrder depth = order == DerivativeOrder::kSecond
                                              ? derivs::DerivativeOrder::kSecond
                                              : derivs::DerivativeOrder::kFirst;

    Result<derivs::DerivativeScratch> scratch =
        derivs::MakeDerivativeScratch(geometry, depth, params.partition);
    if (!scratch)
    {
        return std::unexpected(scratch.error());
    }

    // Every atom carries the same quadrature half on this path.
    std::vector<AtomBasis> perAtom;
    perAtom.reserve(geometry.atoms.size());

    for (std::size_t a = 0; a < geometry.atoms.size(); ++a)
    {
        AtomBasis atomBasis;
        atomBasis.nodes.push_back(FlatNodes(basis->angular));
        atomBasis.bases.push_back(*basis);
        perAtom.push_back(std::move(atomBasis));
    }

    if (const Result<void> oriented = OrientBases(geometry, params, perAtom); !oriented)
    {
        return std::unexpected(oriented.error());
    }

    return BlockGridDerivativeProvider(std::make_unique<State>(
        geometry, std::move(perAtom), params.trimWeight, depth, std::move(*scratch)));
}

Result<BlockGridDerivativeProvider> BlockGridDerivativeProvider::Create(const Geometry& geometry,
                                                                        const GridParams& params,
                                                                        const GridLevelSet& levels,
                                                                        DerivativeOrder order) {
    const Result<void> inputs = internal::ValidateGridInputs(geometry, params, false);
    if (!inputs)
    {
        return std::unexpected(inputs.error());
    }

    const Result<internal::ResolvedLevels> resolved = internal::ResolveLevels(geometry, levels);

    if (!resolved)
    {
        return std::unexpected(resolved.error());
    }

    const Result<RadialMap> usedMap = internal::UsedRadialMap(*resolved);

    if (!usedMap)
    {
        return std::unexpected(usedMap.error());
    }

    const Result<void> mapInputs =
        internal::ValidateGridInputs(geometry, params, *usedMap == RadialMap::kMurrayHandyLaming);
    if (!mapInputs)
    {
        return std::unexpected(mapInputs.error());
    }

    const derivs::DerivativeOrder depth = order == DerivativeOrder::kSecond
                                              ? derivs::DerivativeOrder::kSecond
                                              : derivs::DerivativeOrder::kFirst;

    Result<derivs::DerivativeScratch> scratch =
        derivs::MakeDerivativeScratch(geometry, depth, params.partition);
    if (!scratch)
    {
        return std::unexpected(scratch.error());
    }

    // One set of angular bases per catalog entry, then one per atom.
    struct LevelBases {
        std::vector<derivs::GridBasis> bases;
        std::vector<std::vector<double>> nodes;
        std::vector<AngularRegion> pruning;
    };

    const std::size_t catalog = resolved->catalog.size();
    std::vector<bool> used(catalog, false);
    for (const std::size_t index : resolved->perAtom)
    {
        used[index] = true;
    }
    std::vector<std::optional<LevelBases>> byLevel(catalog);

    for (std::size_t i = 0; i < catalog; ++i)
    {
        if (!used[i])
        {
            continue;
        }
        const GridLevelDefinition& level = resolved->catalog[i];
        auto radial = RadialGrid::Create(
            level.radialPoints, params.alpha, params.radialExponent, level.radialMap);

        if (!radial)
        {
            return std::unexpected(radial.error());
        }

        LevelBases entry;
        entry.pruning.assign(level.pruning.begin(), level.pruning.end());

        std::vector<std::size_t> sizes;

        if (level.pruning.empty())
        {
            sizes.push_back(level.angularPoints);
        } else
        {
            for (const AngularRegion& region : level.pruning)
            {
                if (std::find(sizes.begin(), sizes.end(), region.angularPoints) == sizes.end())
                {
                    sizes.push_back(region.angularPoints);
                }
            }
            std::sort(sizes.begin(), sizes.end());
        }

        for (const std::size_t size : sizes)
        {
            auto angular = AngularGrid::Create(size);

            if (!angular)
            {
                return std::unexpected(ErrorCode::kAngularSizeUnavailable);
            }

            derivs::GridBasis gridBasis{*radial, std::move(*angular)};
            entry.nodes.push_back(FlatNodes(gridBasis.angular));
            entry.bases.push_back(std::move(gridBasis));
        }

        byLevel[i].emplace(std::move(entry));
    }

    std::vector<AtomBasis> perAtom;
    perAtom.reserve(geometry.atoms.size());

    for (std::size_t a = 0; a < geometry.atoms.size(); ++a)
    {
        const LevelBases& level = *byLevel[resolved->perAtom[a]];
        AtomBasis atomBasis;
        atomBasis.bases = level.bases;
        atomBasis.nodes = level.nodes;
        atomBasis.pruning = level.pruning;
        atomBasis.rowGroup = internal::PruningRowGroup(geometry.atoms[a].atomicNumber);
        atomBasis.braggSlaterRadius = scratch->radius[a];
        perAtom.push_back(std::move(atomBasis));
    }

    if (const Result<void> oriented = OrientBases(geometry, params, perAtom); !oriented)
    {
        return std::unexpected(oriented.error());
    }

    return BlockGridDerivativeProvider(std::make_unique<State>(
        geometry, std::move(perAtom), params.trimWeight, depth, std::move(*scratch)));
}

BlockGridDerivativeProvider::BlockGridDerivativeProvider(std::unique_ptr<State> state) noexcept :
    _state(std::move(state)) {}

BlockGridDerivativeProvider::~BlockGridDerivativeProvider() = default;
BlockGridDerivativeProvider::BlockGridDerivativeProvider(
    BlockGridDerivativeProvider&& other) noexcept = default;
BlockGridDerivativeProvider& BlockGridDerivativeProvider::operator=(
    BlockGridDerivativeProvider&& other) noexcept = default;

DerivativeOrder BlockGridDerivativeProvider::MaxOrder() const noexcept {
    return _state->order == derivs::DerivativeOrder::kSecond ? DerivativeOrder::kSecond
                                                             : DerivativeOrder::kFirst;
}

DerivativeStatus BlockGridDerivativeProvider::Evaluate(const Block& block,
                                                       const DerivativeRequest& request,
                                                       const BlockDerivatives& derivatives) const {
    State& state = *_state;
    const std::size_t atomCount = state.geometry.atoms.size();
    const std::size_t width = 3U * atomCount;

    const bool coordinates = AsksFor(request.parts, DerivativePart::kCoordinates);
    const bool weights = AsksFor(request.parts, DerivativePart::kWeights);
    const bool second = request.order == DerivativeOrder::kSecond;

    // Asking past the built order is a refusal, never a buffer of zeros.
    if (second && (state.order != derivs::DerivativeOrder::kSecond))
    {
        return DerivativeStatus::kRefusedSecondOrderUnavailable;
    }

    // A request for a different 3N cannot be indexed into this geometry's arrays.
    if (request.nuclearCoordinateCount != width)
    {
        return DerivativeStatus::kRefusedBufferTooSmall;
    }

    const Result<BlockDerivativeSizes> checked = CheckedSizeOf(request, block.pointCount);
    if (!checked)
    {
        return DerivativeStatus::kRefusedSizeOverflow;
    }
    const BlockDerivativeSizes& needed = *checked;
    if ((needed.positionFirst > derivatives.positionFirst.size()) ||
        (needed.positionSecond > derivatives.positionSecond.size()) ||
        (needed.weightFirst > derivatives.weightFirst.size()) ||
        (needed.weightSecond > derivatives.weightSecond.size()) ||
        (block.points.size() < block.pointCount) || (block.atomIndex.size() < block.pointCount) ||
        (!block.multiplicity.empty() && block.multiplicity.size() < block.pointCount))
    {
        return DerivativeStatus::kRefusedBufferTooSmall;
    }

    // Every identity first, before a value is written: the buffers hold all of the answer.
    if (weights)
    {
        state.identity.resize(block.pointCount);
        for (std::size_t index = 0; index < block.pointCount; ++index)
        {
            const std::size_t owner = block.atomIndex[index];
            if (!RecoverIdentity(
                    state.geometry, state.basis[owner], block, index, state.identity[index]))
            {
                return DerivativeStatus::kRefusedUndifferentiableGrid;
            }
        }
    }

    for (std::size_t index = 0; index < block.pointCount; ++index)
    {
        const std::size_t owner = block.atomIndex[index];

        if (coordinates)
        {
            // A rigid translate of its owner: the identity block, and a zero second derivative.
            derivs::EvaluatePointCoordinates(
                owner, atomCount, derivs::DerivativeOrder::kFirst, state.coordinates);
            std::copy(state.coordinates.first.begin(),
                      state.coordinates.first.end(),
                      derivatives.positionFirst.data() + index * 3U * width);

            if (second)
            {
                std::fill_n(derivatives.positionSecond.data() + index * 3U * width * width,
                            3U * width * width,
                            0.0);
            }
        }

        if (weights)
        {
            const AtomBasis& atomBasis = state.basis[owner];
            const std::size_t basisIndex = atomBasis.Select(
                atomBasis.bases.front().radial.Points()[state.identity[index].radial]);
            const derivs::GridBasis& basis = atomBasis.bases[basisIndex];
            derivs::EvaluatePointWeight(state.geometry,
                                        basis.radial,
                                        basis.angular,
                                        state.identity[index],
                                        state.scratch,
                                        state.weight);
            const double multiplicity = Multiplicity(block, index);
            const double carried = block.weights[index] / multiplicity;

            // The position check cannot see a partial move of another atom; the weight can.
            if (std::abs(state.weight.value - carried) >
                kWeightTolerance * std::max(std::abs(state.weight.value), std::abs(carried)))
            {
                return DerivativeStatus::kRefusedUndifferentiableGrid;
            }

            // A point this geometry's build would have trimmed comes from a moved grid.
            if (std::abs(state.weight.value) < state.trimWeight)
            {
                return DerivativeStatus::kRefusedUndifferentiableGrid;
            }

            const auto scaled = [multiplicity](double value) { return multiplicity * value; };
            std::transform(state.weight.first.begin(),
                           state.weight.first.end(),
                           derivatives.weightFirst.data() + index * width,
                           scaled);

            if (second)
            {
                std::transform(state.weight.second.begin(),
                               state.weight.second.end(),
                               derivatives.weightSecond.data() + index * width * width,
                               scaled);
            }
        }
    }

    return DerivativeStatus::kOk;
}

DerivativeStatus BlockGridDerivativeProvider::EvaluateSparseWeights(
    const Block& block,
    std::size_t nuclearCoordinateCount,
    BlockSparseWeightDerivatives& derivatives) const {
    State& state = *_state;
    const std::size_t atomCount = state.geometry.atoms.size();
    const std::size_t width = 3U * atomCount;

    if (nuclearCoordinateCount != width)
    {
        return DerivativeStatus::kRefusedBufferTooSmall;
    }

    if ((block.points.size() < block.pointCount) || (block.weights.size() < block.pointCount) ||
        (block.atomIndex.size() < block.pointCount) ||
        (!block.multiplicity.empty() && block.multiplicity.size() < block.pointCount))
    {
        return DerivativeStatus::kRefusedBufferTooSmall;
    }

    // Every identity and weight must agree before the caller's output is replaced.
    state.identity.resize(block.pointCount);
    for (std::size_t index = 0; index < block.pointCount; ++index)
    {
        const std::size_t owner = block.atomIndex[index];
        if ((owner >= atomCount) ||
            !RecoverIdentity(
                state.geometry, state.basis[owner], block, index, state.identity[index]))
        {
            return DerivativeStatus::kRefusedUndifferentiableGrid;
        }
    }

    BlockSparseWeightDerivatives out;
    out.pointOffsets.resize(block.pointCount + 1, 0);

    for (std::size_t index = 0; index < block.pointCount; ++index)
    {
        const std::size_t owner = block.atomIndex[index];
        const AtomBasis& atomBasis = state.basis[owner];
        const std::size_t basisIndex =
            atomBasis.Select(atomBasis.bases.front().radial.Points()[state.identity[index].radial]);
        const derivs::GridBasis& basis = atomBasis.bases[basisIndex];
        derivs::EvaluatePointWeightSparse(state.geometry,
                                          basis.radial,
                                          basis.angular,
                                          state.identity[index],
                                          state.scratch,
                                          state.weight);
        const double multiplicity = Multiplicity(block, index);
        const double carried = block.weights[index] / multiplicity;

        if (std::abs(state.weight.value - carried) >
            kWeightTolerance * std::max(std::abs(state.weight.value), std::abs(carried)))
        {
            return DerivativeStatus::kRefusedUndifferentiableGrid;
        }

        if (std::abs(state.weight.value) < state.trimWeight)
        {
            return DerivativeStatus::kRefusedUndifferentiableGrid;
        }

        out.atomIndices.insert(
            out.atomIndices.end(), state.weight.firstAtoms.begin(), state.weight.firstAtoms.end());
        std::transform(state.weight.firstValues.begin(),
                       state.weight.firstValues.end(),
                       std::back_inserter(out.values),
                       [multiplicity](double value) { return multiplicity * value; });
        out.pointOffsets[index + 1] = out.atomIndices.size();
    }

    derivatives = std::move(out);
    return DerivativeStatus::kOk;
}

Result<std::unique_ptr<GridDerivativeProvider>> CreateGridDerivativeProvider(
    const Geometry& geometry, const GridParams& params, DerivativeOrder order) {
    Result<BlockGridDerivativeProvider> provider =
        BlockGridDerivativeProvider::Create(geometry, params, order);
    if (!provider)
    {
        return std::unexpected(provider.error());
    }

    return std::make_unique<BlockGridDerivativeProvider>(std::move(*provider));
}

Result<std::unique_ptr<GridDerivativeProvider>> CreateGridDerivativeProvider(
    const Geometry& geometry,
    const GridParams& params,
    const GridLevelSet& levels,
    DerivativeOrder order) {
    Result<BlockGridDerivativeProvider> provider =
        BlockGridDerivativeProvider::Create(geometry, params, levels, order);
    if (!provider)
    {
        return std::unexpected(provider.error());
    }

    return std::make_unique<BlockGridDerivativeProvider>(std::move(*provider));
}

} // namespace excgrid
