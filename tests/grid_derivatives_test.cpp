
#include "../src/block_grid_derivatives.hpp"
#include "../src/grid_derivs.hpp"

#include "excgrid/geometry.hpp"
#include "excgrid/grid.hpp"
#include "excgrid/grid_derivatives.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <future>
#include <gtest/gtest.h>
#include <iomanip>
#include <limits>
#include <optional>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace {

using excgrid::Block;
using excgrid::BlockDerivativeSizes;
using excgrid::BlockDerivatives;
using excgrid::BlockGrid;
using excgrid::BlockSparseWeightDerivatives;
using excgrid::BlockGridDerivativeProvider;
using excgrid::DerivativeOrder;
using excgrid::DerivativePart;
using excgrid::DerivativeRequest;
using excgrid::DerivativeStatus;
using excgrid::Geometry;
using excgrid::GridDerivativeProvider;
using excgrid::GridParams;
using excgrid::SizeOf;

using excgrid::derivs::DerivativeScratch;
using excgrid::derivs::EvaluatePointWeight;
using excgrid::derivs::GridBasis;
using excgrid::derivs::MakeDerivativeScratch;
using excgrid::derivs::MakeGridBasis;
using excgrid::derivs::PointId;
using excgrid::derivs::PointPosition;
using excgrid::derivs::PointWeightDerivatives;

// Leaves the product grid's point set unchanged: every switch stays on its plateau.
constexpr double kStep = 1e-5;

// Wide enough to move a point recognisably off this grid.
constexpr double kWideStep = 1e-2;

// Three atoms, no symmetry: the jitter keeps directions and cells from coinciding.
[[nodiscard]] Geometry Triatomic() {
    Geometry geometry;
    geometry.atoms.push_back({8, {0.0, 0.0, 0.0}});
    geometry.atoms.push_back({1, {0.24, 1.43, 1.11}});
    geometry.atoms.push_back({1, {-0.17, -1.35, 1.02}});
    return geometry;
}

// Trim off: two builds carry the same points, so their difference is weights and positions alone.
[[nodiscard]] GridParams BlockParams() {
    GridParams params;
    params.radialPoints = 24;
    params.angularPoints = 26;
    params.alpha = 0.05;
    params.trimWeight = 0.0;
    params.blockTarget = 128;
    return params;
}

[[nodiscard]] GridParams TrimmedParams() {
    GridParams params = BlockParams();
    params.trimWeight = 1e-15;
    return params;
}

[[nodiscard]] Geometry Displaced(const Geometry& geometry,
                                 std::size_t atom,
                                 std::size_t component,
                                 double amount) {
    Geometry moved = geometry;
    moved.atoms[atom].position[component] += amount;
    return moved;
}

[[nodiscard]] DerivativePart BothParts() noexcept {
    return static_cast<DerivativePart>(static_cast<std::uint8_t>(DerivativePart::kCoordinates) |
                                       static_cast<std::uint8_t>(DerivativePart::kWeights));
}

[[nodiscard]] DerivativeRequest MakeRequest(const Geometry& geometry,
                                            DerivativePart parts,
                                            DerivativeOrder order) {
    DerivativeRequest request;
    request.parts = parts;
    request.order = order;
    request.nuclearCoordinateCount = 3U * geometry.atoms.size();
    return request;
}

// Sentinel-filled, so a refusal is told from an answer of zeros by the buffers.
struct Buffers {
    std::vector<double> positionFirst;
    std::vector<double> weightFirst;
    std::vector<double> positionSecond;
    std::vector<double> weightSecond;

    // Spans taken after the object is final: a moved vector would leave them dangling.
    [[nodiscard]] BlockDerivatives View(const Block& block) {
        BlockDerivatives view;
        view.positionFirst = positionFirst;
        view.weightFirst = weightFirst;
        view.positionSecond = positionSecond;
        view.weightSecond = weightSecond;
        view.atomIndex = block.atomIndex;
        return view;
    }

    [[nodiscard]] bool AllHold(double sentinel) const {
        const auto holds = [sentinel](const std::vector<double>& values) {
            return std::all_of(values.begin(), values.end(),
                               [sentinel](double entry) { return entry == sentinel; });
        };

        return holds(positionFirst) && holds(weightFirst) && holds(positionSecond) &&
               holds(weightSecond);
    }
};

[[nodiscard]] Buffers MakeBuffers(const Block& block,
                                  const DerivativeRequest& request,
                                  double sentinel = 0.0) {
    const BlockDerivativeSizes sizes = SizeOf(request, block.pointCount);

    Buffers buffers;
    buffers.positionFirst.assign(sizes.positionFirst, sentinel);
    buffers.weightFirst.assign(sizes.weightFirst, sentinel);
    buffers.positionSecond.assign(sizes.positionSecond, sentinel);
    buffers.weightSecond.assign(sizes.weightSecond, sentinel);
    return buffers;
}

// A block carries no point identity: recover it by nearest radial point and best-aligned node.
[[nodiscard]] PointId Identify(const Geometry& geometry,
                               const GridBasis& basis,
                               const Block& block,
                               std::size_t index) {
    const std::size_t atom = block.atomIndex[index];
    const std::array<double, 3>& point = block.points[index];
    const std::array<double, 3>& center = geometry.atoms[atom].position;
    const double dx = point[0] - center[0];
    const double dy = point[1] - center[1];
    const double dz = point[2] - center[2];
    const double distance = std::sqrt(dx * dx + dy * dy + dz * dz);

    std::size_t radial = 0;
    double bestGap = std::numeric_limits<double>::infinity();
    double secondGap = std::numeric_limits<double>::infinity();
    for (std::size_t r = 0; r < basis.radial.Size(); ++r)
    {
        const double gap = std::abs(basis.radial.Points()[r] - distance);
        if (gap < bestGap)
        {
            secondGap = bestGap;
            bestGap = gap;
            radial = r;
        } else if (gap < secondGap)
        {
            secondGap = gap;
        }
    }

    const double inverse = 1.0 / distance;
    std::size_t angular = 0;
    double bestAlignment = -2.0;
    double secondAlignment = -2.0;
    for (std::size_t t = 0; t < basis.angular.Size(); ++t)
    {
        const std::array<double, 3> node = basis.angular.Point(t);
        const double alignment = (dx * node[0] + dy * node[1] + dz * node[2]) * inverse;
        if (alignment > bestAlignment)
        {
            secondAlignment = bestAlignment;
            bestAlignment = alignment;
            angular = t;
        } else if (alignment > secondAlignment)
        {
            secondAlignment = alignment;
        }
    }

    EXPECT_LT(bestGap, 1e-12) << "radial point " << radial << " of point " << index;
    EXPECT_GT(secondGap, 1e-9) << "radial point " << radial << " of point " << index;
    EXPECT_GT(bestAlignment - secondAlignment, 1e-6) << "angular node " << angular;

    const PointId id{atom, radial, angular};
    const std::array<double, 3> rebuilt = PointPosition(geometry, basis, id);
    for (std::size_t k = 0; k < 3; ++k)
    {
        EXPECT_NEAR(rebuilt[k], point[k], 1e-12 * (1.0 + std::abs(point[k])))
            << "component " << k << " of point " << index;
    }

    return id;
}

[[nodiscard]] std::size_t FlatCount(const Geometry& geometry, const GridBasis& basis) {
    return geometry.atoms.size() * basis.radial.Size() * basis.angular.Size();
}

// The product-grid enumeration order: a point's name independent of its block.
[[nodiscard]] std::size_t FlatIndex(const GridBasis& basis, const PointId& id) {
    return (id.atom * basis.radial.Size() + id.radial) * basis.angular.Size() + id.angular;
}

// Broad enough to reach outer shells, and off-origin so no symmetry cancels the integral.
constexpr double kFieldScale = 0.02;
constexpr std::array<double, 3> kFieldCenter = {0.7, -0.3, 0.4};

[[nodiscard]] double Field(const std::array<double, 3>& point) {
    const double dx = point[0] - kFieldCenter[0];
    const double dy = point[1] - kFieldCenter[1];
    const double dz = point[2] - kFieldCenter[2];

    return std::exp(-kFieldScale * (dx * dx + dy * dy + dz * dz));
}

[[nodiscard]] std::array<double, 3> FieldGradient(const std::array<double, 3>& point) {
    const double value = Field(point);

    return {-2.0 * kFieldScale * (point[0] - kFieldCenter[0]) * value,
            -2.0 * kFieldScale * (point[1] - kFieldCenter[1]) * value,
            -2.0 * kFieldScale * (point[2] - kFieldCenter[2]) * value};
}

[[nodiscard]] double QuadratureTotal(const BlockGrid& grid) {
    double total = 0.0;

    for (const Block& block : grid.Blocks())
    {
        for (std::size_t index = 0; index < block.pointCount; ++index)
        {
            total += block.weights[index] * Field(block.points[index]);
        }
    }

    return total;
}

// Sum of |terms|, not |sum|: weights change sign, so the sum can cancel.
[[nodiscard]] double QuadratureMagnitude(const BlockGrid& grid) {
    double total = 0.0;

    for (const Block& block : grid.Blocks())
    {
        for (std::size_t index = 0; index < block.pointCount; ++index)
        {
            total += std::abs(block.weights[index] * Field(block.points[index]));
        }
    }

    return total;
}

[[nodiscard]] double Magnitude(const std::vector<double>& values) {
    double largest = 0.0;

    for (const double value : values)
    {
        largest = std::max(largest, std::abs(value));
    }

    return largest;
}

[[nodiscard]] std::string Scientific(double value) {
    std::ostringstream text;
    text << std::scientific << std::setprecision(3) << value;

    return text.str();
}

// d(sum w f)/dR = sum (dw/dR f + w grad f . dx/dR).
[[nodiscard]] std::optional<std::vector<double>> InterfaceGradient(
    const Geometry& geometry,
    const GridDerivativeProvider& provider,
    const BlockGrid& grid) {
    const std::size_t width = 3U * geometry.atoms.size();
    const DerivativeRequest request = MakeRequest(geometry, BothParts(), DerivativeOrder::kFirst);

    std::vector<double> gradient(width, 0.0);

    for (const Block& block : grid.Blocks())
    {
        Buffers buffers = MakeBuffers(block, request);
        if (provider.Evaluate(block, request, buffers.View(block)) != DerivativeStatus::kOk)
        {
            return std::nullopt;
        }

        for (std::size_t index = 0; index < block.pointCount; ++index)
        {
            const double value = Field(block.points[index]);
            const std::array<double, 3> fieldGradient = FieldGradient(block.points[index]);
            const double* weightFirst = buffers.weightFirst.data() + index * width;
            const double* positionFirst = buffers.positionFirst.data() + index * 3U * width;

            for (std::size_t q = 0; q < width; ++q)
            {
                double term = weightFirst[q] * value;

                for (std::size_t k = 0; k < 3; ++k)
                {
                    term += block.weights[index] * fieldGradient[k] * positionFirst[k * width + q];
                }

                gradient[q] += term;
            }
        }
    }

    return gradient;
}

} // namespace

// Bit for bit: both sides call the same routine with the same identity.
TEST(GridDerivativeProviderTest, FirstOrderAgreesWithTheDirectComputation) {
    const Geometry geometry = Triatomic();
    const GridParams params = BlockParams();
    const std::size_t width = 3U * geometry.atoms.size();

    const excgrid::Result<GridBasis> basis = MakeGridBasis(params);
    ASSERT_TRUE(basis.has_value());
    const excgrid::Result<BlockGrid> grid = BlockGrid::Create(geometry, params);
    ASSERT_TRUE(grid.has_value());
    const excgrid::Result<BlockGridDerivativeProvider> provider =
        BlockGridDerivativeProvider::Create(geometry, params, DerivativeOrder::kFirst);
    ASSERT_TRUE(provider.has_value());

    EXPECT_EQ(provider->MaxOrder(), DerivativeOrder::kFirst);

    const DerivativeRequest request = MakeRequest(geometry, BothParts(), DerivativeOrder::kFirst);
    auto scratchValue = MakeDerivativeScratch(geometry, excgrid::derivs::DerivativeOrder::kFirst);
    ASSERT_TRUE(scratchValue.has_value());
    DerivativeScratch& scratch = *scratchValue;
    PointWeightDerivatives reference;

    std::size_t visited = 0;
    for (const Block& block : grid->Blocks())
    {
        Buffers buffers = MakeBuffers(block, request);
        ASSERT_EQ(provider->Evaluate(block, request, buffers.View(block)), DerivativeStatus::kOk);

        for (std::size_t index = 0; index < block.pointCount; ++index)
        {
            const PointId id = Identify(geometry, *basis, block, index);
            EvaluatePointWeight(geometry, *basis, id, scratch, reference);

            // A point rigidly translates with its owner: the coordinate derivative is the owner's identity block.
            const std::size_t owner = block.atomIndex[index];
            const double* position = buffers.positionFirst.data() + index * 3U * width;
            for (std::size_t row = 0; row < 3; ++row)
            {
                for (std::size_t column = 0; column < width; ++column)
                {
                    const double expected = (column == 3U * owner + row) ? 1.0 : 0.0;
                    EXPECT_EQ(position[row * width + column], expected)
                        << "point " << index << " of a block";
                }
            }

            const double* weight = buffers.weightFirst.data() + index * width;
            for (std::size_t column = 0; column < width; ++column)
            {
                EXPECT_EQ(weight[column], reference.first[column])
                    << "coordinate " << column << " of point " << index;
            }

            // Same expression in a different translation unit: equal to a rounding, not bit for bit.
            EXPECT_NEAR(reference.value, block.weights[index],
                        1e-12 * (1.0 + std::abs(block.weights[index])))
                << "point " << index;
            ++visited;
        }
    }

    EXPECT_EQ(visited, grid->TotalPointCount());
    EXPECT_EQ(visited, FlatCount(geometry, *basis));
}

TEST(GridDerivativeProviderTest, DistancePartitionAgreesWithTheDirectComputation) {
    const Geometry geometry = Triatomic();
    GridParams params = BlockParams();
    params.partition = excgrid::PartitionKind::kDistanceSsf;
    const std::size_t width = 3U * geometry.atoms.size();

    const excgrid::Result<GridBasis> basis = MakeGridBasis(params);
    ASSERT_TRUE(basis.has_value());
    const excgrid::Result<BlockGrid> grid = BlockGrid::Create(geometry, params);
    ASSERT_TRUE(grid.has_value());
    const excgrid::Result<BlockGridDerivativeProvider> provider =
        BlockGridDerivativeProvider::Create(geometry, params, DerivativeOrder::kSecond);
    ASSERT_TRUE(provider.has_value());

    const DerivativeRequest request = MakeRequest(geometry, BothParts(), DerivativeOrder::kSecond);
    auto scratchValue = MakeDerivativeScratch(geometry, excgrid::derivs::DerivativeOrder::kSecond,
                                              params.partition);
    ASSERT_TRUE(scratchValue.has_value());
    DerivativeScratch& scratch = *scratchValue;
    PointWeightDerivatives reference;

    std::size_t visited = 0;
    for (const Block& block : grid->Blocks())
    {
        Buffers buffers = MakeBuffers(block, request);
        ASSERT_EQ(provider->Evaluate(block, request, buffers.View(block)), DerivativeStatus::kOk);

        for (std::size_t index = 0; index < block.pointCount; ++index)
        {
            const PointId id = Identify(geometry, *basis, block, index);
            EvaluatePointWeight(geometry, *basis, id, scratch, reference);

            const double* weightFirst = buffers.weightFirst.data() + index * width;
            for (std::size_t column = 0; column < width; ++column)
            {
                EXPECT_EQ(weightFirst[column], reference.first[column])
                    << "coordinate " << column << " of point " << index;
            }

            const double* weightSecond = buffers.weightSecond.data() + index * width * width;
            for (std::size_t entry = 0; entry < width * width; ++entry)
            {
                EXPECT_EQ(weightSecond[entry], reference.second[entry])
                    << "point " << index << " entry " << entry;
            }

            EXPECT_NEAR(reference.value, block.weights[index],
                        1e-12 * (1.0 + std::abs(block.weights[index])))
                << "point " << index;
            ++visited;
        }
    }

    EXPECT_EQ(visited, grid->TotalPointCount());
}

// Coordinate half is identically zero; the weight half is the pass's matrix, mirrored.
TEST(GridDerivativeProviderTest, SecondOrderAgreesWithTheDirectComputation) {
    const Geometry geometry = Triatomic();
    const GridParams params = BlockParams();
    const std::size_t width = 3U * geometry.atoms.size();

    const excgrid::Result<GridBasis> basis = MakeGridBasis(params);
    ASSERT_TRUE(basis.has_value());
    const excgrid::Result<BlockGrid> grid = BlockGrid::Create(geometry, params);
    ASSERT_TRUE(grid.has_value());
    const excgrid::Result<BlockGridDerivativeProvider> provider =
        BlockGridDerivativeProvider::Create(geometry, params, DerivativeOrder::kSecond);
    ASSERT_TRUE(provider.has_value());

    EXPECT_EQ(provider->MaxOrder(), DerivativeOrder::kSecond);

    const DerivativeRequest request = MakeRequest(geometry, BothParts(), DerivativeOrder::kSecond);
    auto scratchValue = MakeDerivativeScratch(geometry, excgrid::derivs::DerivativeOrder::kSecond);
    ASSERT_TRUE(scratchValue.has_value());
    DerivativeScratch& scratch = *scratchValue;
    PointWeightDerivatives reference;

    std::size_t visited = 0;
    for (const Block& block : grid->Blocks())
    {
        Buffers buffers = MakeBuffers(block, request);
        ASSERT_EQ(provider->Evaluate(block, request, buffers.View(block)), DerivativeStatus::kOk);

        for (std::size_t index = 0; index < block.pointCount; ++index)
        {
            const PointId id = Identify(geometry, *basis, block, index);
            EvaluatePointWeight(geometry, *basis, id, scratch, reference);

            const double* position = buffers.positionSecond.data() + index * 3U * width * width;
            for (std::size_t entry = 0; entry < 3U * width * width; ++entry)
            {
                EXPECT_EQ(position[entry], 0.0) << "point " << index << " entry " << entry;
            }

            const double* weight = buffers.weightSecond.data() + index * width * width;
            for (std::size_t entry = 0; entry < width * width; ++entry)
            {
                EXPECT_EQ(weight[entry], reference.second[entry])
                    << "point " << index << " entry " << entry;
            }
            ++visited;
        }
    }

    EXPECT_EQ(visited, grid->TotalPointCount());
}

TEST(GridDerivativeProviderTest, ConsumerAssemblesTheTotalDerivative) {
    const Geometry geometry = Triatomic();
    const GridParams params = BlockParams();

    const excgrid::Result<BlockGrid> grid = BlockGrid::Create(geometry, params);
    ASSERT_TRUE(grid.has_value());
    const excgrid::Result<BlockGridDerivativeProvider> provider =
        BlockGridDerivativeProvider::Create(geometry, params, DerivativeOrder::kFirst);
    ASSERT_TRUE(provider.has_value());

    const GridDerivativeProvider& interface = *provider;
    const std::optional<std::vector<double>> analytic = InterfaceGradient(geometry, interface, *grid);
    ASSERT_TRUE(analytic.has_value());

    // A non-zero gradient, or the difference would compare well against anything.
    EXPECT_GT(Magnitude(*analytic), 1e-3);

    // Bound is the difference's rounding: 300 eps * terms / kStep.
    const double terms = QuadratureMagnitude(*grid);
    ASSERT_GT(terms, 1e-3);
    const double resolution = 300.0 * std::numeric_limits<double>::epsilon() * terms / kStep;

    double worst = 0.0;
    for (std::size_t atom = 0; atom < geometry.atoms.size(); ++atom)
    {
        for (std::size_t component = 0; component < 3; ++component)
        {
            const auto sample = [&](double amount) {
                const excgrid::Result<BlockGrid> built =
                    BlockGrid::Create(Displaced(geometry, atom, component, amount), params);
                EXPECT_TRUE(built.has_value());
                return built.has_value() ? QuadratureTotal(*built) : 0.0;
            };

            const double coarse = (sample(kStep) - sample(-kStep)) / (2.0 * kStep);
            const double fine = (sample(0.5 * kStep) - sample(-0.5 * kStep)) / kStep;
            const double extrapolated = (4.0 * coarse - fine) / 3.0;
            const std::size_t coordinate = 3U * atom + component;
            const double error = std::abs((*analytic)[coordinate] - extrapolated);

            worst = std::max(worst, error);
            EXPECT_LE(error, resolution)
                << "coordinate " << coordinate << ": interface " << (*analytic)[coordinate]
                << ", difference " << coarse << " (at half the step: " << fine << ")";
        }
    }
    RecordProperty("worst_error", Scientific(worst));
    RecordProperty("resolution", Scientific(resolution));
    RecordProperty("gradient_magnitude", Scientific(Magnitude(*analytic)));
    RecordProperty("term_magnitude", Scientific(terms));
}

TEST(GridDerivativeProviderTest, TrimmedRebatchedBlocksKeepTheirPoints) {
    const Geometry geometry = Triatomic();
    const GridParams untrimmed = BlockParams();
    const GridParams trimmed = TrimmedParams();

    const excgrid::Result<GridBasis> basis = MakeGridBasis(untrimmed);
    ASSERT_TRUE(basis.has_value());
    const excgrid::Result<BlockGrid> full = BlockGrid::Create(geometry, untrimmed);
    ASSERT_TRUE(full.has_value());
    const excgrid::Result<BlockGrid> kept = BlockGrid::Create(geometry, trimmed);
    ASSERT_TRUE(kept.has_value());

    std::size_t zeroWeighted = 0;
    for (const Block& block : full->Blocks())
    {
        for (std::size_t index = 0; index < block.pointCount; ++index)
        {
            if (block.weights[index] == 0.0)
            {
                ++zeroWeighted;
            }
        }
    }
    EXPECT_GT(zeroWeighted, 0u);
    EXPECT_EQ(zeroWeighted, full->TotalPointCount() - kept->TotalPointCount());

    const excgrid::Result<BlockGridDerivativeProvider> provider =
        BlockGridDerivativeProvider::Create(geometry, trimmed, DerivativeOrder::kFirst);
    ASSERT_TRUE(provider.has_value());

    const DerivativeRequest request = MakeRequest(geometry, BothParts(), DerivativeOrder::kFirst);
    const std::size_t flat = FlatCount(geometry, *basis);
    std::vector<char> seen(flat, 0);
    std::size_t visited = 0;
    std::size_t reordered = 0;

    for (const Block& block : kept->Blocks())
    {
        Buffers buffers = MakeBuffers(block, request);

        ASSERT_EQ(provider->Evaluate(block, request, buffers.View(block)), DerivativeStatus::kOk);

        std::size_t previous = flat;
        bool ascending = true;
        for (std::size_t index = 0; index < block.pointCount; ++index)
        {
            const std::size_t position = FlatIndex(*basis, Identify(geometry, *basis, block, index));

            EXPECT_EQ(seen[position], 0) << "product-grid point " << position << " appears twice";
            seen[position] = 1;

            if (position < previous)
            {
                ascending = false;
            }
            previous = position;
            ++visited;
        }

        if (!ascending)
        {
            ++reordered;
        }
    }

    EXPECT_EQ(visited, kept->TotalPointCount());
    EXPECT_LT(visited, flat);

    // The fixture must actually re-batch, or the identity recovery proves nothing.
    EXPECT_GT(reordered, 0u);
}

TEST(GridDerivativeProviderTest, SecondOrderIsRefusedByNameAndLeavesTheBuffersAlone) {
    const Geometry geometry = Triatomic();
    const GridParams params = BlockParams();

    const excgrid::Result<BlockGrid> grid = BlockGrid::Create(geometry, params);
    ASSERT_TRUE(grid.has_value());
    const excgrid::Result<BlockGridDerivativeProvider> provider =
        BlockGridDerivativeProvider::Create(geometry, params, DerivativeOrder::kFirst);
    ASSERT_TRUE(provider.has_value());
    ASSERT_EQ(provider->MaxOrder(), DerivativeOrder::kFirst);

    const DerivativeRequest request = MakeRequest(geometry, BothParts(), DerivativeOrder::kSecond);
    const double sentinel = -1234.5;

    ASSERT_GT(grid->BlockCount(), 0u);
    for (const Block& block : grid->Blocks())
    {
        Buffers buffers = MakeBuffers(block, request, sentinel);

        EXPECT_EQ(provider->Evaluate(block, request, buffers.View(block)),
                  DerivativeStatus::kRefusedSecondOrderUnavailable);
        EXPECT_TRUE(buffers.AllHold(sentinel));
    }

    const DerivativeRequest first = MakeRequest(geometry, BothParts(), DerivativeOrder::kFirst);
    const Block& block = grid->Blocks().front();
    Buffers buffers = MakeBuffers(block, first, sentinel);
    EXPECT_EQ(provider->Evaluate(block, first, buffers.View(block)), DerivativeStatus::kOk);
    EXPECT_FALSE(buffers.AllHold(sentinel));
}

// A swept coordinate moves its own atom's whole sub-grid, so some block is always refused.
TEST(GridDerivativeProviderTest, MovedGridIsRefusedByName) {
    const Geometry geometry = Triatomic();
    const GridParams params = BlockParams();

    const excgrid::Result<BlockGrid> grid = BlockGrid::Create(geometry, params);
    ASSERT_TRUE(grid.has_value());
    const DerivativeRequest request = MakeRequest(geometry, BothParts(), DerivativeOrder::kFirst);
    const double sentinel = -1234.5;

    std::size_t sweeps = 0;
    std::size_t refusals = 0;
    for (std::size_t atom = 0; atom < geometry.atoms.size(); ++atom)
    {
        for (std::size_t component = 0; component < 3; ++component)
        {
            for (const double amount : {kStep, -kStep, kWideStep, -kWideStep})
            {
                const excgrid::Result<BlockGridDerivativeProvider> provider =
                    BlockGridDerivativeProvider::Create(Displaced(geometry, atom, component, amount),
                                                        params, DerivativeOrder::kFirst);
                ASSERT_TRUE(provider.has_value());
                ++sweeps;

                std::size_t refusedHere = 0;
                for (const Block& block : grid->Blocks())
                {
                    Buffers buffers = MakeBuffers(block, request, sentinel);
                    const DerivativeStatus status =
                        provider->Evaluate(block, request, buffers.View(block));

                    if (status == DerivativeStatus::kRefusedUndifferentiableGrid)
                    {
                        ++refusedHere;
                    } else
                    {
                        // Points far from the moved atom are on both grids unchanged; the moved atom's sub-grid is always somewhere.
                        EXPECT_EQ(status, DerivativeStatus::kOk);
                    }
                }

                EXPECT_GT(refusedHere, 0u)
                    << "atom " << atom << " component " << component << " by " << amount;
                refusals += refusedHere;
            }
        }
    }

    EXPECT_EQ(sweeps, 4U * 3U * geometry.atoms.size());
    EXPECT_GT(refusals, 0u);
}

// Same molecule, same positions; only the point set differs, which is what the refusal names.
TEST(GridDerivativeProviderTest, TrimmedPointIsRefusedByName) {
    const Geometry geometry = Triatomic();

    const excgrid::Result<BlockGrid> loose = BlockGrid::Create(geometry, BlockParams());
    ASSERT_TRUE(loose.has_value());
    const excgrid::Result<BlockGridDerivativeProvider> provider =
        BlockGridDerivativeProvider::Create(geometry, TrimmedParams(), DerivativeOrder::kFirst);
    ASSERT_TRUE(provider.has_value());

    const DerivativeRequest request = MakeRequest(geometry, BothParts(), DerivativeOrder::kFirst);
    const double sentinel = -1234.5;
    const double threshold = TrimmedParams().trimWeight;

    std::size_t refusedBlocks = 0;
    std::size_t refusedPoints = 0;
    std::size_t expectedRefused = 0;
    for (const Block& block : loose->Blocks())
    {
        std::size_t unthresholded = 0;
        for (std::size_t index = 0; index < block.pointCount; ++index)
        {
            if (std::abs(block.weights[index]) < threshold)
            {
                ++unthresholded;
            }
        }

        Buffers buffers = MakeBuffers(block, request, sentinel);
        const DerivativeStatus status = provider->Evaluate(block, request, buffers.View(block));

        if (unthresholded > 0)
        {
            EXPECT_EQ(status, DerivativeStatus::kRefusedUndifferentiableGrid);
            ++refusedBlocks;
            refusedPoints += unthresholded;
        } else
        {
            EXPECT_EQ(status, DerivativeStatus::kOk);
        }

        expectedRefused += unthresholded;
    }

    EXPECT_GT(expectedRefused, 0u);
    EXPECT_EQ(refusedPoints, expectedRefused);
    EXPECT_GT(refusedBlocks, 0u);
}

// Arrays are indexed by nuclear coordinate; the wrong count is not a smaller answer.
TEST(GridDerivativeProviderTest, WrongFrameAndShortBuffersAreRefusedByName) {
    const Geometry geometry = Triatomic();
    const GridParams params = BlockParams();

    const excgrid::Result<BlockGrid> grid = BlockGrid::Create(geometry, params);
    ASSERT_TRUE(grid.has_value());
    const excgrid::Result<BlockGridDerivativeProvider> provider =
        BlockGridDerivativeProvider::Create(geometry, params, DerivativeOrder::kFirst);
    ASSERT_TRUE(provider.has_value());

    const double sentinel = -1234.5;
    const Block& block = grid->Blocks().front();

    DerivativeRequest wrongFrame = MakeRequest(geometry, BothParts(), DerivativeOrder::kFirst);
    --wrongFrame.nuclearCoordinateCount;
    {
        Buffers buffers = MakeBuffers(block, wrongFrame, sentinel);
        EXPECT_EQ(provider->Evaluate(block, wrongFrame, buffers.View(block)),
                  DerivativeStatus::kRefusedBufferTooSmall);
        EXPECT_TRUE(buffers.AllHold(sentinel));
    }

    const DerivativeRequest request = MakeRequest(geometry, BothParts(), DerivativeOrder::kFirst);
    {
        Buffers buffers = MakeBuffers(block, request, sentinel);
        Buffers truncated = buffers;
        truncated.weightFirst.pop_back();
        EXPECT_EQ(provider->Evaluate(block, request, truncated.View(block)),
                  DerivativeStatus::kRefusedBufferTooSmall);
        EXPECT_TRUE(truncated.AllHold(sentinel));
    }
}

// Built the way a consumer would: from the public declaration alone.
TEST(GridDerivativeProviderTest, AConsumerBuildsOneThroughThePublicHeader) {
    const Geometry geometry = Triatomic();
    const GridParams params = BlockParams();

    excgrid::Result<std::unique_ptr<GridDerivativeProvider>> built =
        excgrid::CreateGridDerivativeProvider(geometry, params, DerivativeOrder::kFirst);
    ASSERT_TRUE(built.has_value()) << "a consumer cannot obtain a provider at all";

    const GridDerivativeProvider& provider = **built;
    EXPECT_EQ(provider.MaxOrder(), DerivativeOrder::kFirst);

    excgrid::Result<std::unique_ptr<GridDerivativeProvider>> deeper =
        excgrid::CreateGridDerivativeProvider(geometry, params, DerivativeOrder::kSecond);
    ASSERT_TRUE(deeper.has_value());
    EXPECT_EQ((*deeper)->MaxOrder(), DerivativeOrder::kSecond);
}

// The provider refuses a geometry whose element has no tabulated radius, as
// the grid build itself does: no silent 1.0 A fallback on either path.
TEST(GridDerivativeProviderTest, AnUntabulatedElementIsRefused) {
    Geometry geometry;
    geometry.atoms.push_back({47, {0.0, 0.0, 0.0}});
    geometry.atoms.push_back({1, {0.0, 0.0, 3.0}});

    const excgrid::Result<BlockGridDerivativeProvider> provider =
        BlockGridDerivativeProvider::Create(geometry, GridParams{}, DerivativeOrder::kFirst);
    ASSERT_FALSE(provider.has_value());
    EXPECT_EQ(provider.error(), excgrid::ErrorCode::kMissingBraggSlaterRadius);
}

// A levelled grid's provider holds one quadrature half per atom: the direct
// computation must agree with each point's basis chosen by its atom's level.
TEST(GridDerivativeProviderTest, ProviderWithLevelsAgreesWithTheDirectComputation) {
    const Geometry geometry = Triatomic();
    const GridParams params = BlockParams();
    const std::size_t width = 3U * geometry.atoms.size();

    const excgrid::GridLevelDefinition light{2, 20, 14, "light"};
    const std::array<excgrid::GridLevelDefinition, 1> definitions = {light};
    const std::array<excgrid::AtomGridLevel, 3> assignments = {{{0, 2}, {1, 1}, {2, 1}}};
    const excgrid::GridLevelSet levels{definitions, assignments};

    const excgrid::Result<BlockGrid> grid = BlockGrid::Create(geometry, params, levels);
    ASSERT_TRUE(grid.has_value());

    // The public factory, over the same level set the grid was built with.
    const excgrid::Result<std::unique_ptr<GridDerivativeProvider>> provider =
        excgrid::CreateGridDerivativeProvider(geometry, params, levels, DerivativeOrder::kFirst);
    ASSERT_TRUE(provider.has_value());

    // The level path takes its counts from the catalog, not from params: atoms
    // at the legacy level get kLegacyGridLevelDefinition's 75 x 302.
    GridParams legacyParams = params;
    legacyParams.radialPoints = excgrid::kLegacyGridLevelDefinition.radialPoints;
    legacyParams.angularPoints = excgrid::kLegacyGridLevelDefinition.angularPoints;
    GridParams lightParams = params;
    lightParams.radialPoints = 20;
    lightParams.angularPoints = 14;
    const excgrid::Result<GridBasis> legacyBasis = MakeGridBasis(legacyParams);
    ASSERT_TRUE(legacyBasis.has_value());
    const excgrid::Result<GridBasis> lightBasis = MakeGridBasis(lightParams);
    ASSERT_TRUE(lightBasis.has_value());
    const std::vector<GridBasis> perAtom = {*lightBasis, *legacyBasis, *legacyBasis};

    const DerivativeRequest request = MakeRequest(geometry, BothParts(), DerivativeOrder::kFirst);
    auto scratchValue = MakeDerivativeScratch(geometry, excgrid::derivs::DerivativeOrder::kFirst);
    ASSERT_TRUE(scratchValue.has_value());
    DerivativeScratch& scratch = *scratchValue;
    PointWeightDerivatives reference;

    std::size_t visited = 0;
    for (const Block& block : grid->Blocks())
    {
        Buffers buffers = MakeBuffers(block, request);
        ASSERT_EQ((*provider)->Evaluate(block, request, buffers.View(block)), DerivativeStatus::kOk);

        for (std::size_t index = 0; index < block.pointCount; ++index)
        {
            const std::size_t owner = block.atomIndex[index];
            SCOPED_TRACE(::testing::Message() << "owner " << owner << " index " << index);
            const PointId id = Identify(geometry, perAtom[owner], block, index);
            EvaluatePointWeight(geometry, perAtom[owner], id, scratch, reference);

            const std::size_t atomIndex = block.atomIndex[index];
            const double* position = buffers.positionFirst.data() + index * 3U * width;
            for (std::size_t row = 0; row < 3; ++row)
            {
                for (std::size_t column = 0; column < width; ++column)
                {
                    const double expected = (column == 3U * atomIndex + row) ? 1.0 : 0.0;
                    EXPECT_EQ(position[row * width + column], expected)
                        << "point " << index << " of a block";
                }
            }

            const double* weight = buffers.weightFirst.data() + index * width;
            for (std::size_t column = 0; column < width; ++column)
            {
                EXPECT_EQ(weight[column], reference.first[column])
                    << "coordinate " << column << " of point " << index;
            }

            EXPECT_NEAR(reference.value, block.weights[index],
                        1e-12 * (1.0 + std::abs(block.weights[index])))
                << "point " << index;
            ++visited;
        }
    }

    EXPECT_EQ(visited, grid->TotalPointCount());
}

TEST(GridDerivativeProviderTest, ProviderWithM4LevelAgreesWithTheDirectComputation) {
    const Geometry geometry = Triatomic();
    GridParams params = BlockParams();
    params.partition = excgrid::PartitionKind::kDistanceSsf;
    const std::size_t width = 3U * geometry.atoms.size();

    const std::array<excgrid::GridLevelDefinition, 1> definitions = {
        {excgrid::GridLevelDefinition{2, 20, 14, "m4", {},
                                      excgrid::RadialMap::kTreutlerAhlrichsM4}}};
    const std::array<excgrid::AtomGridLevel, 3> assignments = {{{0, 2}, {1, 2}, {2, 2}}};
    const excgrid::GridLevelSet levels{definitions, assignments};

    const excgrid::Result<BlockGrid> grid = BlockGrid::Create(geometry, params, levels);
    ASSERT_TRUE(grid.has_value());
    const excgrid::Result<BlockGridDerivativeProvider> provider =
        BlockGridDerivativeProvider::Create(geometry, params, levels, DerivativeOrder::kFirst);
    ASSERT_TRUE(provider.has_value());

    auto radial = excgrid::RadialGrid::Create(20, params.alpha, params.radialExponent,
                                              excgrid::RadialMap::kTreutlerAhlrichsM4);
    auto angular = excgrid::AngularGrid::Create(14);
    ASSERT_TRUE(radial.has_value());
    ASSERT_TRUE(angular.has_value());
    const GridBasis basis{*radial, *angular};

    const DerivativeRequest request = MakeRequest(geometry, BothParts(), DerivativeOrder::kFirst);
    auto scratchValue = MakeDerivativeScratch(geometry, excgrid::derivs::DerivativeOrder::kFirst,
                                              params.partition);
    ASSERT_TRUE(scratchValue.has_value());
    DerivativeScratch& scratch = *scratchValue;
    PointWeightDerivatives reference;

    std::size_t visited = 0;
    for (const Block& block : grid->Blocks())
    {
        Buffers buffers = MakeBuffers(block, request);
        ASSERT_EQ(provider->Evaluate(block, request, buffers.View(block)), DerivativeStatus::kOk);

        for (std::size_t index = 0; index < block.pointCount; ++index)
        {
            const PointId id = Identify(geometry, basis, block, index);
            EvaluatePointWeight(geometry, basis, id, scratch, reference);

            const double* weight = buffers.weightFirst.data() + index * width;
            for (std::size_t column = 0; column < width; ++column)
            {
                EXPECT_EQ(weight[column], reference.first[column])
                    << "coordinate " << column << " of point " << index;
            }

            EXPECT_NEAR(reference.value, block.weights[index],
                        1e-12 * (1.0 + std::abs(block.weights[index])))
                << "point " << index;
            ++visited;
        }
    }

    EXPECT_EQ(visited, grid->TotalPointCount());
}

// A provider built from the common parameters alone cannot describe a grid
// built with per-atom levels: the identity recovery fails and blocks are
// refused, never differentiated as if they were the legacy grid.
TEST(GridDerivativeProviderTest, AParamsProviderRefusesALevelledGrid) {
    const Geometry geometry = Triatomic();
    const GridParams params = BlockParams();

    const excgrid::GridLevelDefinition light{2, 20, 14, "light"};
    const std::array<excgrid::GridLevelDefinition, 1> definitions = {light};
    const std::array<excgrid::AtomGridLevel, 3> assignments = {{{0, 2}, {1, 1}, {2, 1}}};
    const excgrid::GridLevelSet levels{definitions, assignments};

    const excgrid::Result<BlockGrid> grid = BlockGrid::Create(geometry, params, levels);
    ASSERT_TRUE(grid.has_value());
    const excgrid::Result<BlockGridDerivativeProvider> provider =
        BlockGridDerivativeProvider::Create(geometry, params, DerivativeOrder::kFirst);
    ASSERT_TRUE(provider.has_value());

    const DerivativeRequest request =
        MakeRequest(geometry, DerivativePart::kWeights, DerivativeOrder::kFirst);
    std::size_t refusals = 0;

    for (const Block& block : grid->Blocks())
    {
        Buffers buffers = MakeBuffers(block, request);

        if (provider->Evaluate(block, request, buffers.View(block)) ==
            DerivativeStatus::kRefusedUndifferentiableGrid)
        {
            ++refusals;
        }
    }

    EXPECT_GT(refusals, 0u);
}

namespace {

// A pruned level with a small schedule, exercising all three SG-1 row groups.
constexpr std::array<excgrid::AngularRegion, 9> kSmallPrunedSchedule = {{
    {0.25, 6, excgrid::kPruningRowHydrogenHelium},
    {0.9, 14, excgrid::kPruningRowHydrogenHelium},
    {std::numeric_limits<double>::infinity(), 26, excgrid::kPruningRowHydrogenHelium},
    {0.1667, 6, excgrid::kPruningRowLithiumNeon},
    {0.9, 14, excgrid::kPruningRowLithiumNeon},
    {std::numeric_limits<double>::infinity(), 26, excgrid::kPruningRowLithiumNeon},
    {0.1, 6, excgrid::kPruningRowHeavier},
    {0.4, 14, excgrid::kPruningRowHeavier},
    {std::numeric_limits<double>::infinity(), 26, excgrid::kPruningRowHeavier},
}};

constexpr excgrid::GridLevelDefinition kSmallPrunedLevel{3, 20, 26, "small-pruned",
                                                         kSmallPrunedSchedule};

// One atom from each SG-1 row group.
[[nodiscard]] Geometry ThreeRows() {
    Geometry geometry;
    geometry.atoms.push_back({1, {0.0, 0.0, 0.0}});
    geometry.atoms.push_back({8, {0.24, 1.43, 1.11}});
    geometry.atoms.push_back({18, {-0.17, -1.35, 2.67}});
    return geometry;
}

struct GradientCheck {
    double worst = 0.0;
    double resolution = 0.0;
    double magnitude = 0.0;
    double terms = 0.0;
};

// Compares the provider's analytic gradient of the Field quadrature against a
// Richardson-extrapolated finite difference of the pruned energy at the 0.18.0
// resolution bound.
void ExpectPrunedGradientMatchesFiniteDifferences(const Geometry& geometry,
                                                  const GridParams& params,
                                                  const excgrid::GridLevelDefinition& definition,
                                                  GradientCheck& check) {
    const std::array<excgrid::GridLevelDefinition, 1> definitions = {definition};
    std::vector<excgrid::AtomGridLevel> assignments;

    for (std::size_t atom = 0; atom < geometry.atoms.size(); ++atom)
    {
        assignments.push_back({atom, definition.id});
    }

    const excgrid::GridLevelSet levels{definitions, assignments};
    const std::size_t width = 3U * geometry.atoms.size();

    const excgrid::Result<BlockGrid> grid = BlockGrid::Create(geometry, params, levels);
    ASSERT_TRUE(grid.has_value());
    const excgrid::Result<std::unique_ptr<GridDerivativeProvider>> provider =
        excgrid::CreateGridDerivativeProvider(geometry, params, levels, DerivativeOrder::kFirst);
    ASSERT_TRUE(provider.has_value());

    const std::optional<std::vector<double>> analytic =
        InterfaceGradient(geometry, **provider, *grid);
    ASSERT_TRUE(analytic.has_value());
    EXPECT_EQ(analytic->size(), width);
    EXPECT_GT(Magnitude(*analytic), 1e-3);

    const double terms = QuadratureMagnitude(*grid);
    ASSERT_GT(terms, 1e-3);
    const double resolution = 300.0 * std::numeric_limits<double>::epsilon() * terms / kStep;

    double worst = 0.0;
    for (std::size_t atom = 0; atom < geometry.atoms.size(); ++atom)
    {
        for (std::size_t component = 0; component < 3; ++component)
        {
            const auto sample = [&](double amount) {
                const excgrid::Result<BlockGrid> built =
                    BlockGrid::Create(Displaced(geometry, atom, component, amount), params, levels);
                EXPECT_TRUE(built.has_value());
                return built.has_value() ? QuadratureTotal(*built) : 0.0;
            };

            const double coarse = (sample(kStep) - sample(-kStep)) / (2.0 * kStep);
            const double fine = (sample(0.5 * kStep) - sample(-0.5 * kStep)) / kStep;
            const double extrapolated = (4.0 * coarse - fine) / 3.0;
            const std::size_t coordinate = 3U * atom + component;
            const double error = std::abs((*analytic)[coordinate] - extrapolated);

            worst = std::max(worst, error);
            EXPECT_LE(error, resolution)
                << "coordinate " << coordinate << ": analytic " << (*analytic)[coordinate]
                << ", finite difference " << extrapolated;
        }
    }
    check = {worst, resolution, Magnitude(*analytic), terms};
}

} // namespace

// The shipped fine-pruned level through the public provider: every point is
// recovered against its shell's angular basis, and the assembled gradient is
// the derivative of the pruned quadrature.
TEST(GridDerivativeProviderTest, ProviderWithShippedPrunedLevelMatchesFiniteDifferences) {
    GradientCheck check;
    ExpectPrunedGradientMatchesFiniteDifferences(Triatomic(), BlockParams(),
                                                 excgrid::kFinePrunedGridLevelDefinition, check);
    RecordProperty("worst_error", Scientific(check.worst));
    RecordProperty("resolution", Scientific(check.resolution));
    RecordProperty("gradient_magnitude", Scientific(check.magnitude));
    RecordProperty("term_magnitude", Scientific(check.terms));
}

// The same check on a small pruned schedule with an atom from each row group.
TEST(GridDerivativeProviderTest, ProviderWithPrunedLevelCoversAllThreeRows) {
    GradientCheck check;
    ExpectPrunedGradientMatchesFiniteDifferences(ThreeRows(), BlockParams(), kSmallPrunedLevel,
                                                 check);
    RecordProperty("worst_error", Scientific(check.worst));
    RecordProperty("resolution", Scientific(check.resolution));
    RecordProperty("gradient_magnitude", Scientific(check.magnitude));
    RecordProperty("term_magnitude", Scientific(check.terms));
}

// A provider built from the common parameters alone refuses a pruned grid.
TEST(GridDerivativeProviderTest, AParamsProviderRefusesAPrunedGrid) {
    const Geometry geometry = Triatomic();
    const std::array<excgrid::GridLevelDefinition, 1> definitions = {
        {excgrid::kFinePrunedGridLevelDefinition}};
    const std::array<excgrid::AtomGridLevel, 3> assignments = {{{0, 3}, {1, 3}, {2, 3}}};
    const excgrid::GridLevelSet levels{definitions, assignments};

    const excgrid::Result<BlockGrid> grid =
        BlockGrid::Create(geometry, GridParams{}, levels);
    ASSERT_TRUE(grid.has_value());
    const excgrid::Result<BlockGridDerivativeProvider> provider =
        BlockGridDerivativeProvider::Create(geometry, GridParams{}, DerivativeOrder::kFirst);
    ASSERT_TRUE(provider.has_value());

    const DerivativeRequest request =
        MakeRequest(geometry, DerivativePart::kWeights, DerivativeOrder::kFirst);
    std::size_t refusals = 0;

    for (const Block& block : grid->Blocks())
    {
        Buffers buffers = MakeBuffers(block, request);

        if (provider->Evaluate(block, request, buffers.View(block)) ==
            DerivativeStatus::kRefusedUndifferentiableGrid)
        {
            ++refusals;
        }
    }

    EXPECT_GT(grid->BlockCount(), 0u);
    EXPECT_EQ(refusals, grid->BlockCount());
}

namespace {

[[nodiscard]] Geometry HydrogenMolecule() {
    Geometry geometry;
    geometry.atoms.push_back({1, {0.0, 0.0, -0.7}});
    geometry.atoms.push_back({1, {0.0, 0.0, 0.7}});
    return geometry;
}

[[nodiscard]] Geometry HydroxylMolecule() {
    Geometry geometry;
    geometry.atoms.push_back({8, {0.0, 0.0, 0.0}});
    geometry.atoms.push_back({1, {0.12, -0.18, 1.73}});
    return geometry;
}

void ExpandSparseRow(const BlockSparseWeightDerivatives& sparse,
                     std::size_t point,
                     std::size_t atomCount,
                     std::vector<double>& expanded) {
    expanded.assign(3U * atomCount, 0.0);
    for (std::size_t entry = sparse.pointOffsets[point];
         entry < sparse.pointOffsets[point + 1]; ++entry)
    {
        const std::size_t atom = sparse.atomIndices[entry];
        ASSERT_LT(atom, atomCount);
        if (entry > sparse.pointOffsets[point])
        {
            EXPECT_LT(sparse.atomIndices[entry - 1], atom);
        }
        bool nonzero = false;
        for (std::size_t axis = 0; axis < 3; ++axis)
        {
            const double value = sparse.values[3U * entry + axis];
            expanded[3U * atom + axis] = value;
            nonzero = nonzero || value != 0.0;
        }
        EXPECT_TRUE(nonzero) << "zero triple at entry=" << entry << " point=" << point;
    }
}

void ExpectSparseMatchesDense(const Geometry& geometry,
                              const GridParams& params,
                              const excgrid::GridLevelSet* levels = nullptr) {
    const auto grid = levels == nullptr ? BlockGrid::Create(geometry, params)
                                        : BlockGrid::Create(geometry, params, *levels);
    ASSERT_TRUE(grid.has_value());
    auto made = levels == nullptr
                    ? excgrid::CreateGridDerivativeProvider(geometry, params,
                                                            DerivativeOrder::kFirst)
                    : excgrid::CreateGridDerivativeProvider(geometry, params, *levels,
                                                            DerivativeOrder::kFirst);
    ASSERT_TRUE(made.has_value());
    const std::size_t width = 3U * geometry.atoms.size();
    DerivativeRequest request;
    request.parts = DerivativePart::kWeights;
    request.order = DerivativeOrder::kFirst;
    request.nuclearCoordinateCount = width;

    for (const Block& block : grid->Blocks())
    {
        std::vector<double> dense(block.pointCount * width, 0.0);
        BlockDerivatives denseView;
        denseView.weightFirst = dense;
        denseView.atomIndex = block.atomIndex;
        ASSERT_EQ((*made)->Evaluate(block, request, denseView), DerivativeStatus::kOk);

        BlockSparseWeightDerivatives sparse;
        ASSERT_EQ((*made)->EvaluateSparseWeights(block, width, sparse), DerivativeStatus::kOk);
        ASSERT_EQ(sparse.pointOffsets.size(), block.pointCount + 1);
        ASSERT_EQ(sparse.atomIndices.size() * 3U, sparse.values.size());
        ASSERT_EQ(sparse.pointOffsets.back(), sparse.atomIndices.size());
        ASSERT_EQ(sparse.pointOffsets.front(), 0U);

        for (std::size_t p = 0; p < block.pointCount; ++p)
        {
            ASSERT_LE(sparse.pointOffsets[p], sparse.pointOffsets[p + 1]);
            std::vector<double> expanded;
            ExpandSparseRow(sparse, p, geometry.atoms.size(), expanded);
            for (std::size_t q = 0; q < width; ++q)
            {
                EXPECT_NEAR(expanded[q], dense[p * width + q],
                            2e-14 * (1.0 + std::abs(dense[p * width + q])))
                    << "point=" << p << " coordinate=" << q;
            }

            std::array<double, 3> sum{};
            double rowMagnitude = 0.0;
            for (std::size_t entry = sparse.pointOffsets[p];
                 entry < sparse.pointOffsets[p + 1]; ++entry)
            {
                for (std::size_t axis = 0; axis < 3; ++axis)
                {
                    sum[axis] += sparse.values[3U * entry + axis];
                    rowMagnitude = std::max(rowMagnitude,
                                            std::abs(sparse.values[3U * entry + axis]));
                }
            }
            for (const double value : sum)
            {
                EXPECT_NEAR(value, 0.0, 5e-13 * (1.0 + rowMagnitude))
                    << "translation sum point=" << p;
            }
        }
    }
}

TEST(GridDerivativeProviderTest, SparseWeightsMatchDenseForBothPartitions) {
    const std::array<Geometry, 3> geometries{HydrogenMolecule(), HydroxylMolecule(),
                                             Triatomic()};
    for (const Geometry& geometry : geometries)
    {
        for (const excgrid::PartitionKind partition :
             {excgrid::PartitionKind::kRadiusSumSsf,
              excgrid::PartitionKind::kDistanceSsf})
        {
            GridParams params = BlockParams();
            params.trimWeight = 0.0;
            params.partition = partition;
            ExpectSparseMatchesDense(geometry, params);
        }
    }
}

TEST(GridDerivativeProviderTest, SparseWeightsMatchDenseForLevelSets) {
    const Geometry geometry = Triatomic();
    GridParams params = BlockParams();
    params.trimWeight = 0.0;
    const excgrid::GridLevelDefinition light{2, 20, 14, "light"};
    const excgrid::GridLevelDefinition medium{3, 24, 26, "medium"};
    const std::array<excgrid::GridLevelDefinition, 2> definitions{light, medium};
    const std::array<excgrid::AtomGridLevel, 3> assignments = {{{0, 2}, {1, 3}, {2, 2}}};
    const excgrid::GridLevelSet levels{definitions, assignments};
    for (const excgrid::PartitionKind partition :
         {excgrid::PartitionKind::kRadiusSumSsf, excgrid::PartitionKind::kDistanceSsf})
    {
        params.partition = partition;
        ExpectSparseMatchesDense(geometry, params, &levels);
    }
}

TEST(GridDerivativeProviderTest, SparseWeightsLeaveSecondOrderDensePathIntact) {
    const Geometry geometry = Triatomic();
    const GridParams params = BlockParams();
    const std::size_t width = 3U * geometry.atoms.size();
    const excgrid::Result<BlockGrid> grid = BlockGrid::Create(geometry, params);
    ASSERT_TRUE(grid.has_value());
    const excgrid::Result<std::unique_ptr<GridDerivativeProvider>> provider =
        excgrid::CreateGridDerivativeProvider(geometry, params, DerivativeOrder::kSecond);
    ASSERT_TRUE(provider.has_value());

    DerivativeRequest request;
    request.parts = DerivativePart::kWeights;
    request.order = DerivativeOrder::kSecond;
    request.nuclearCoordinateCount = width;

    bool hasNonzeroSecond = false;
    for (const Block& block : grid->Blocks())
    {
        Buffers buffers = MakeBuffers(block, request);
        ASSERT_EQ((*provider)->Evaluate(block, request, buffers.View(block)),
                  DerivativeStatus::kOk);
        ASSERT_EQ(buffers.weightSecond.size(), block.pointCount * width * width);

        BlockSparseWeightDerivatives sparse;
        ASSERT_EQ((*provider)->EvaluateSparseWeights(block, width, sparse), DerivativeStatus::kOk);
        ASSERT_EQ(sparse.pointOffsets.size(), block.pointCount + 1);
        ASSERT_EQ(sparse.pointOffsets.back(), sparse.atomIndices.size());
        ASSERT_EQ(sparse.atomIndices.size() * 3U, sparse.values.size());

        for (std::size_t p = 0; p < block.pointCount; ++p)
        {
            std::vector<double> expanded;
            ExpandSparseRow(sparse, p, geometry.atoms.size(), expanded);
            for (std::size_t q = 0; q < width; ++q)
            {
                const double denseValue = buffers.weightFirst[p * width + q];
                EXPECT_NEAR(expanded[q], denseValue,
                            2e-14 * (1.0 + std::abs(denseValue)))
                    << "point=" << p << " coordinate=" << q;
            }
            const double* second = buffers.weightSecond.data() + p * width * width;
            for (std::size_t row = 0; row < width; ++row)
            {
                for (std::size_t column = 0; column < width; ++column)
                {
                    const double value = second[row * width + column];
                    EXPECT_DOUBLE_EQ(value, second[column * width + row])
                        << "point=" << p << " row=" << row << " column=" << column;
                    hasNonzeroSecond = hasNonzeroSecond || value != 0.0;
                }
            }
        }
    }
    EXPECT_TRUE(hasNonzeroSecond);
}

TEST(GridDerivativeProviderTest, SparseWeightsUseTheSameRefusals) {
    const Geometry geometry = Triatomic();
    const GridParams params = BlockParams();
    const std::size_t width = 3U * geometry.atoms.size();
    const excgrid::Result<BlockGrid> grid = BlockGrid::Create(geometry, params);
    ASSERT_TRUE(grid.has_value());
    const excgrid::Result<std::unique_ptr<GridDerivativeProvider>> provider =
        excgrid::CreateGridDerivativeProvider(geometry, params, DerivativeOrder::kFirst);
    ASSERT_TRUE(provider.has_value());
    const Block& block = grid->Blocks().front();

    auto markerOutput = []() {
        BlockSparseWeightDerivatives out;
        out.pointOffsets = {123U};
        out.atomIndices = {7U};
        out.values = {1.0, 2.0, 3.0};
        return out;
    };
    BlockSparseWeightDerivatives out = markerOutput();
    EXPECT_EQ((*provider)->EvaluateSparseWeights(block, width - 1U, out),
              DerivativeStatus::kRefusedBufferTooSmall);
    EXPECT_EQ(out.pointOffsets, markerOutput().pointOffsets);

    Block moved = block;
    ASSERT_FALSE(moved.points.empty());
    moved.points.front()[0] += kWideStep;
    out = markerOutput();
    EXPECT_EQ((*provider)->EvaluateSparseWeights(moved, width, out),
              DerivativeStatus::kRefusedUndifferentiableGrid);
    EXPECT_EQ(out.pointOffsets, markerOutput().pointOffsets);

    Block badOwner = block;
    ASSERT_FALSE(badOwner.atomIndex.empty());
    badOwner.atomIndex.front() = geometry.atoms.size();
    out = markerOutput();
    EXPECT_EQ((*provider)->EvaluateSparseWeights(badOwner, width, out),
              DerivativeStatus::kRefusedUndifferentiableGrid);
    EXPECT_EQ(out.pointOffsets, markerOutput().pointOffsets);

    Block shortPoints = block;
    ++shortPoints.pointCount;
    out = markerOutput();
    EXPECT_EQ((*provider)->EvaluateSparseWeights(shortPoints, width, out),
              DerivativeStatus::kRefusedBufferTooSmall);
    EXPECT_EQ(out.pointOffsets, markerOutput().pointOffsets);

    Block shortWeights = block;
    ASSERT_FALSE(shortWeights.weights.empty());
    shortWeights.weights.pop_back();
    out = markerOutput();
    EXPECT_EQ((*provider)->EvaluateSparseWeights(shortWeights, width, out),
              DerivativeStatus::kRefusedBufferTooSmall);
    EXPECT_EQ(out.pointOffsets, markerOutput().pointOffsets);

    const excgrid::Result<BlockGrid> loose = BlockGrid::Create(geometry, BlockParams());
    ASSERT_TRUE(loose.has_value());
    const excgrid::Result<BlockGridDerivativeProvider> trimmed =
        BlockGridDerivativeProvider::Create(geometry, TrimmedParams(), DerivativeOrder::kFirst);
    ASSERT_TRUE(trimmed.has_value());
    const double threshold = TrimmedParams().trimWeight;
    std::size_t refused = 0;
    for (const Block& candidate : loose->Blocks())
    {
        bool hasBelowThreshold = false;
        for (std::size_t p = 0; p < candidate.pointCount; ++p)
        {
            hasBelowThreshold = hasBelowThreshold ||
                                std::abs(candidate.weights[p]) < threshold;
        }
        if (!hasBelowThreshold)
        {
            continue;
        }
        out = markerOutput();
        EXPECT_EQ(trimmed->EvaluateSparseWeights(candidate, width, out),
                  DerivativeStatus::kRefusedUndifferentiableGrid);
        EXPECT_EQ(out.pointOffsets, markerOutput().pointOffsets);
        ++refused;
    }
    EXPECT_GT(refused, 0u);
}

[[nodiscard]] std::optional<std::vector<double>> SparseInterfaceGradient(
    const Geometry& geometry,
    const GridDerivativeProvider& provider,
    const BlockGrid& grid) {
    const std::size_t width = 3U * geometry.atoms.size();
    std::vector<double> gradient(width, 0.0);
    BlockSparseWeightDerivatives sparse;

    for (const Block& block : grid.Blocks())
    {
        if (provider.EvaluateSparseWeights(block, width, sparse) != DerivativeStatus::kOk)
        {
            return std::nullopt;
        }
        if (sparse.pointOffsets.size() != block.pointCount + 1U ||
            sparse.pointOffsets.back() != sparse.atomIndices.size() ||
            sparse.values.size() != 3U * sparse.atomIndices.size())
        {
            return std::nullopt;
        }
        for (std::size_t index = 0; index < block.pointCount; ++index)
        {
            const double value = Field(block.points[index]);
            const std::array<double, 3> fieldGradient = FieldGradient(block.points[index]);
            const std::size_t owner = block.atomIndex[index];
            if (owner >= geometry.atoms.size())
            {
                return std::nullopt;
            }
            for (std::size_t k = 0; k < 3; ++k)
            {
                gradient[3U * owner + k] += block.weights[index] * fieldGradient[k];
            }
            for (std::size_t entry = sparse.pointOffsets[index];
                 entry < sparse.pointOffsets[index + 1]; ++entry)
            {
                const std::size_t atom = sparse.atomIndices[entry];
                if (atom >= geometry.atoms.size())
                {
                    return std::nullopt;
                }
                for (std::size_t axis = 0; axis < 3; ++axis)
                {
                    gradient[3U * atom + axis] +=
                        value * sparse.values[3U * entry + axis];
                }
            }
        }
    }
    return gradient;
}

void ExpectSparseGradientMatchesFiniteDifferences(const Geometry& geometry,
                                                  const GridParams& params,
                                                  const excgrid::GridLevelSet* levels = nullptr) {
    const std::size_t width = 3U * geometry.atoms.size();
    const auto grid = levels == nullptr ? BlockGrid::Create(geometry, params)
                                        : BlockGrid::Create(geometry, params, *levels);
    ASSERT_TRUE(grid.has_value());
    const auto provider =
        levels == nullptr
            ? excgrid::CreateGridDerivativeProvider(geometry, params, DerivativeOrder::kFirst)
            : excgrid::CreateGridDerivativeProvider(geometry, params, *levels,
                                                    DerivativeOrder::kFirst);
    ASSERT_TRUE(provider.has_value());

    const std::optional<std::vector<double>> analytic =
        SparseInterfaceGradient(geometry, **provider, *grid);
    ASSERT_TRUE(analytic.has_value());
    EXPECT_EQ(analytic->size(), width);
    EXPECT_GT(Magnitude(*analytic), 1e-3);

    const double terms = QuadratureMagnitude(*grid);
    ASSERT_GT(terms, 1e-3);
    const double resolution = 300.0 * std::numeric_limits<double>::epsilon() * terms / kStep;

    for (std::size_t atom = 0; atom < geometry.atoms.size(); ++atom)
    {
        for (std::size_t component = 0; component < 3; ++component)
        {
            const auto sample = [&](double amount) {
                const Geometry moved = Displaced(geometry, atom, component, amount);
                const auto built = levels == nullptr ? BlockGrid::Create(moved, params)
                                                     : BlockGrid::Create(moved, params, *levels);
                EXPECT_TRUE(built.has_value());
                return built.has_value() ? QuadratureTotal(*built) : 0.0;
            };
            const double coarse = (sample(kStep) - sample(-kStep)) / (2.0 * kStep);
            const double fine = (sample(0.5 * kStep) - sample(-0.5 * kStep)) / kStep;
            const double extrapolated = (4.0 * coarse - fine) / 3.0;
            const std::size_t coordinate = 3U * atom + component;
            const double error = std::abs((*analytic)[coordinate] - extrapolated);
            EXPECT_LE(error, resolution)
                << "coordinate " << coordinate << ": sparse analytic "
                << (*analytic)[coordinate] << ", finite difference " << extrapolated;
        }
    }
}

TEST(GridDerivativeProviderTest, SparseGradientMatchesFiniteDifferencesBothPartitions) {
    for (const excgrid::PartitionKind partition :
         {excgrid::PartitionKind::kRadiusSumSsf, excgrid::PartitionKind::kDistanceSsf})
    {
        GridParams params = BlockParams();
        params.trimWeight = 0.0;
        params.partition = partition;
        ExpectSparseGradientMatchesFiniteDifferences(Triatomic(), params);
    }
}

TEST(GridDerivativeProviderTest, SparsePrunedGradientMatchesFiniteDifferences) {
    const std::array<excgrid::GridLevelDefinition, 1> definitions = {kSmallPrunedLevel};
    const std::array<excgrid::AtomGridLevel, 3> assignments = {{{0, 3}, {1, 3}, {2, 3}}};
    const excgrid::GridLevelSet levels{definitions, assignments};
    for (const excgrid::PartitionKind partition :
         {excgrid::PartitionKind::kRadiusSumSsf, excgrid::PartitionKind::kDistanceSsf})
    {
        GridParams params = BlockParams();
        params.trimWeight = 0.0;
        params.partition = partition;
        ExpectSparseGradientMatchesFiniteDifferences(ThreeRows(), params, &levels);
    }
}

TEST(GridDerivativeProviderTest, IndependentProvidersRunConcurrently) {
    const Geometry geometry = Triatomic();
    GridParams params = BlockParams();
    params.trimWeight = 0.0;
    const auto grid = BlockGrid::Create(geometry, params);
    ASSERT_TRUE(grid.has_value());
    const DerivativeRequest request =
        MakeRequest(geometry, BothParts(), DerivativeOrder::kFirst);
    const Block& block = grid->Blocks().front();

    const auto run = [&](GridDerivativeProvider& provider) {
        Buffers buffers = MakeBuffers(block, request);
        const DerivativeStatus status = provider.Evaluate(block, request, buffers.View(block));
        return std::make_pair(status, buffers.weightFirst);
    };

    auto serialProvider =
        excgrid::CreateGridDerivativeProvider(geometry, params, DerivativeOrder::kFirst);
    ASSERT_TRUE(serialProvider.has_value());
    const auto serial = run(**serialProvider);
    ASSERT_EQ(serial.first, DerivativeStatus::kOk);

    auto firstProvider =
        excgrid::CreateGridDerivativeProvider(geometry, params, DerivativeOrder::kFirst);
    auto secondProvider =
        excgrid::CreateGridDerivativeProvider(geometry, params, DerivativeOrder::kFirst);
    ASSERT_TRUE(firstProvider.has_value());
    ASSERT_TRUE(secondProvider.has_value());
    auto first =
        std::async(std::launch::async, [&]() { return run(**firstProvider); });
    auto second =
        std::async(std::launch::async, [&]() { return run(**secondProvider); });
    const auto firstResult = first.get();
    const auto secondResult = second.get();
    EXPECT_EQ(firstResult.first, DerivativeStatus::kOk);
    EXPECT_EQ(secondResult.first, DerivativeStatus::kOk);
    EXPECT_EQ(firstResult.second, serial.second);
    EXPECT_EQ(secondResult.second, serial.second);
}

TEST(GridDerivativeSizeTest, CheckedSizeOfRejectsOverflowWithoutAllocation) {
    DerivativeRequest request;
    request.parts = BothParts();
    request.order = DerivativeOrder::kSecond;
    request.nuclearCoordinateCount = std::numeric_limits<std::size_t>::max() / 2U + 1U;

    const auto checked = excgrid::CheckedSizeOf(request, 1U);
    ASSERT_FALSE(checked.has_value());
    EXPECT_EQ(checked.error(), excgrid::ErrorCode::kInvalidArgument);
}

TEST(GridDerivativeSizeTest, EvaluateRefusesOverflowBeforeAnyWrite) {
    const Geometry geometry{{excgrid::Atom{1, {0.0, 0.0, 0.0}}}};
    const GridParams params = BlockParams();
    auto provider =
        excgrid::BlockGridDerivativeProvider::Create(geometry, params, DerivativeOrder::kSecond);
    ASSERT_TRUE(provider.has_value());

    Block impossible;
    impossible.pointCount = std::numeric_limits<std::size_t>::max();
    DerivativeRequest request;
    request.parts = BothParts();
    request.order = DerivativeOrder::kSecond;
    request.nuclearCoordinateCount = 3U;
    Buffers buffers;
    const BlockDerivatives view = buffers.View(impossible);

    EXPECT_EQ(provider->Evaluate(impossible, request, view),
              DerivativeStatus::kRefusedSizeOverflow);
    EXPECT_TRUE(buffers.AllHold(0.0));
}

TEST(GridDerivativeProviderTest, SparseOutputStorageScalesWithSupportForLargeN) {
    Geometry geometry;
    constexpr std::size_t kAtoms = 32;
    for (std::size_t index = 0; index < kAtoms; ++index)
    {
        const double jitter = 0.013 * static_cast<double>(index % 7U) - 0.05;
        geometry.atoms.push_back(
            {1, {2.4 * static_cast<double>(index), jitter, -0.5 * jitter}});
    }
    GridParams params;
    params.radialPoints = 4;
    params.angularPoints = 6;
    params.alpha = 0.05;
    params.trimWeight = 0.0;
    params.blockTarget = 128;
    const std::size_t width = 3U * geometry.atoms.size();
    const auto grid = BlockGrid::Create(geometry, params);
    ASSERT_TRUE(grid.has_value());
    const auto provider =
        excgrid::CreateGridDerivativeProvider(geometry, params, DerivativeOrder::kFirst);
    ASSERT_TRUE(provider.has_value());

    std::size_t denseBytes = 0;
    std::size_t sparseBytes = 0;
    std::size_t entries = 0;
    std::size_t points = 0;
    BlockSparseWeightDerivatives sparse;
    for (const Block& block : grid->Blocks())
    {
        ASSERT_EQ((*provider)->EvaluateSparseWeights(block, width, sparse), DerivativeStatus::kOk);
        ASSERT_EQ(sparse.pointOffsets.size(), block.pointCount + 1U);
        ASSERT_EQ(sparse.pointOffsets.back(), sparse.atomIndices.size());
        ASSERT_EQ(sparse.values.size(), 3U * sparse.atomIndices.size());
        denseBytes += block.pointCount * width * sizeof(double);
        sparseBytes += sparse.pointOffsets.size() * sizeof(std::size_t) +
                       sparse.atomIndices.size() * sizeof(std::size_t) +
                       sparse.values.size() * sizeof(double);
        entries += sparse.atomIndices.size();
        points += block.pointCount;
    }
    EXPECT_GT(points, 0u);
    EXPECT_GT(entries, 0u);
    EXPECT_LT(sparseBytes, denseBytes);
    RecordProperty("points", std::to_string(points));
    RecordProperty("sparse_entries", std::to_string(entries));
    RecordProperty("dense_weight_bytes", std::to_string(denseBytes));
    RecordProperty("sparse_weight_bytes", std::to_string(sparseBytes));
}

} // namespace
