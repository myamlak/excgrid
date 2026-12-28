
#include "excgrid/grid.hpp"
#include "excgrid/grid_derivatives.hpp"

#include <array>
#include <cmath>
#include <gtest/gtest.h>
#include <limits>
#include <numbers>
#include <vector>

namespace {

constexpr double kPi = 3.14159265358979323846;

excgrid::Geometry TwoAtomGeometry() {
    // H2-like pair: two hydrogens at 1.4 Bohr separation.
    excgrid::Geometry geometry;
    geometry.atoms.push_back({1, {0.0, 0.0, -0.7}});
    geometry.atoms.push_back({1, {0.0, 0.0, 0.7}});

    return geometry;
}

TEST(BlockGridTest, BuildsForPair) {
    auto grid = excgrid::BlockGrid::Create(TwoAtomGeometry());

    ASSERT_TRUE(grid.has_value());
    EXPECT_GT(grid->BlockCount(), 0);
    EXPECT_GT(grid->TotalPointCount(), 0);
}

TEST(BlockGridTest, BlocksWithinTarget) {
    excgrid::GridParams params;
    params.radialPoints = 30;
    params.angularPoints = 110;
    params.blockTarget = 512;

    auto grid = excgrid::BlockGrid::Create(TwoAtomGeometry(), params);

    ASSERT_TRUE(grid.has_value());

    for (const excgrid::Block& block : grid->Blocks())
    {
        EXPECT_LE(block.pointCount, params.blockTarget);
        EXPECT_EQ(block.pointCount, block.points.size());
        EXPECT_EQ(block.pointCount, block.weights.size());
        EXPECT_EQ(block.pointCount, block.atomIndex.size());
    }
}

TEST(BlockGridTest, IntegratesGaussian) {
    // int exp(-a r^2) d^3r = (pi / a)^(3/2), on the one-atom product grid.
    excgrid::Geometry geometry;
    geometry.atoms.push_back({1, {0.0, 0.0, 0.0}});
    excgrid::GridParams params;
    params.radialPoints = 75;
    params.angularPoints = 302;
    params.trimWeight = 0.0;

    auto grid = excgrid::BlockGrid::Create(geometry, params);

    ASSERT_TRUE(grid.has_value());
    const double a = 1.3;
    double sum = 0.0;

    for (const excgrid::Block& block : grid->Blocks())
    {
        for (std::size_t i = 0; i < block.pointCount; ++i)
        {
            const std::array<double, 3>& p = block.points[i];
            const double r2 = p[0] * p[0] + p[1] * p[1] + p[2] * p[2];
            sum += block.weights[i] * std::exp(-a * r2);
        }
    }

    EXPECT_NEAR(sum, std::pow(kPi / a, 1.5), 1e-6);
}

TEST(BlockGridTest, TrimmingDropsOnlyTinyWeights) {
    excgrid::Geometry geometry;
    geometry.atoms.push_back({1, {0.0, 0.0, 0.0}});
    excgrid::GridParams params;
    params.radialPoints = 50;
    params.angularPoints = 194;
    params.trimWeight = 1e-10;

    auto grid = excgrid::BlockGrid::Create(geometry, params);

    ASSERT_TRUE(grid.has_value());

    for (const excgrid::Block& block : grid->Blocks())
    {
        for (std::size_t i = 0; i < block.pointCount; ++i)
        {
            EXPECT_GE(std::abs(block.weights[i]), params.trimWeight);
        }
    }
}

TEST(BlockGridTest, SpatialCompactness) {
    // Re-batching contract: block diameter is a small fraction of the bounding-box diagonal.
    excgrid::GridParams params;
    params.radialPoints = 40;
    params.angularPoints = 194;
    params.blockTarget = 256;

    auto grid = excgrid::BlockGrid::Create(TwoAtomGeometry(), params);

    ASSERT_TRUE(grid.has_value());
    std::array<double, 3> minimum = {1e99, 1e99, 1e99};
    std::array<double, 3> maximum = {-1e99, -1e99, -1e99};
    double maxBlockDiameter = 0.0;

    for (const excgrid::Block& block : grid->Blocks())
    {
        for (std::size_t i = 0; i < block.pointCount; ++i)
        {
            for (int k = 0; k < 3; ++k)
            {
                minimum[k] = std::min(minimum[k], block.points[i][k]);
                maximum[k] = std::max(maximum[k], block.points[i][k]);
            }

            for (std::size_t j = i + 1; j < block.pointCount; ++j)
            {
                const double dx = block.points[i][0] - block.points[j][0];
                const double dy = block.points[i][1] - block.points[j][1];
                const double dz = block.points[i][2] - block.points[j][2];
                maxBlockDiameter =
                    std::max(maxBlockDiameter, std::sqrt(dx * dx + dy * dy + dz * dz));
            }
        }
    }

    const double extent = std::sqrt((maximum[0] - minimum[0]) * (maximum[0] - minimum[0]) +
                                    (maximum[1] - minimum[1]) * (maximum[1] - minimum[1]) +
                                    (maximum[2] - minimum[2]) * (maximum[2] - minimum[2]));

    EXPECT_GT(grid->TotalPointCount(), 0);
    EXPECT_LT(maxBlockDiameter, 0.6 * extent);
}

TEST(BlockGridTest, RejectsInvalidInputsAcrossAllBuildAndProviderOverloads) {
    using excgrid::BlockGrid;
    using excgrid::DerivativeOrder;
    using excgrid::ErrorCode;
    using excgrid::Geometry;
    using excgrid::GridLevelSet;
    using excgrid::GridParams;

    Geometry one;
    one.atoms.push_back({1, {0.0, 0.0, 0.0}});
    Geometry linear;
    linear.atoms.push_back({1, {0.0, 0.0, -0.7}});
    linear.atoms.push_back({1, {0.0, 0.0, 0.7}});

    GridParams valid;
    valid.radialPoints = 8;
    valid.angularPoints = 14;
    valid.alpha = 0.5;
    valid.trimWeight = 0.0;
    valid.blockTarget = 64;

    const auto angular = excgrid::AngularGrid::Create(14);
    ASSERT_TRUE(angular.has_value());
    std::vector<std::array<double, 3>> rulePoints(angular->Size());
    std::vector<double> ruleWeights(angular->Size());
    for (std::size_t i = 0; i < angular->Size(); ++i)
    {
        rulePoints[i] = angular->Point(i);
        ruleWeights[i] = angular->Weight(i);
    }
    const excgrid::AngularRuleView rule{rulePoints, ruleWeights};

    const std::array<excgrid::GridLevelDefinition, 1> definitions = {{2, 8, 14, "small"}};
    const std::array<excgrid::AtomGridLevel, 1> oneAssignments = {{{0, 2}}};
    const GridLevelSet oneLevels{definitions, oneAssignments};
    const std::array<excgrid::AtomGridLevel, 2> linearAssignments = {{{0, 2}, {1, 2}}};
    const GridLevelSet linearLevels{definitions, linearAssignments};

    const auto expectValid = [&](const Geometry& geometry, const GridLevelSet& levels) {
        EXPECT_TRUE(BlockGrid::Create(geometry, valid).has_value());
        EXPECT_TRUE(BlockGrid::Create(geometry, valid, rule).has_value());
        EXPECT_TRUE(BlockGrid::Create(geometry, valid, levels).has_value());
        EXPECT_TRUE(BlockGrid::Create(geometry, valid, rule, levels).has_value());
        EXPECT_TRUE(excgrid::CreateGridDerivativeProvider(geometry, valid, DerivativeOrder::kFirst)
                        .has_value());
        EXPECT_TRUE(
            excgrid::CreateGridDerivativeProvider(geometry, valid, levels, DerivativeOrder::kFirst)
                .has_value());
    };
    expectValid(one, oneLevels);
    expectValid(linear, linearLevels);

    const auto expectRefused = [&](const Geometry& geometry,
                                   const GridParams& params,
                                   const GridLevelSet& levels) {
        EXPECT_EQ(BlockGrid::Create(geometry, params).error(), ErrorCode::kInvalidArgument);
        EXPECT_EQ(BlockGrid::Create(geometry, params, rule).error(), ErrorCode::kInvalidArgument);
        EXPECT_EQ(BlockGrid::Create(geometry, params, levels).error(), ErrorCode::kInvalidArgument);
        EXPECT_EQ(BlockGrid::Create(geometry, params, rule, levels).error(),
                  ErrorCode::kInvalidArgument);
        EXPECT_EQ(excgrid::CreateGridDerivativeProvider(geometry, params, DerivativeOrder::kFirst)
                      .error(),
                  ErrorCode::kInvalidArgument);
        EXPECT_EQ(
            excgrid::CreateGridDerivativeProvider(geometry, params, levels, DerivativeOrder::kFirst)
                .error(),
            ErrorCode::kInvalidArgument);
    };

    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double inf = std::numeric_limits<double>::infinity();
    for (const double trim : {nan, inf, -inf, -1.0})
    {
        GridParams bad = valid;
        bad.trimWeight = trim;
        expectRefused(one, bad, oneLevels);
    }
    {
        GridParams bad = valid;
        bad.blockTarget = 0;
        expectRefused(one, bad, oneLevels);
    }
    {
        GridParams bad = valid;
        bad.partition = static_cast<excgrid::PartitionKind>(7);
        expectRefused(one, bad, oneLevels);
    }
    {
        GridParams bad = valid;
        bad.alpha = 0.0;
        expectRefused(one, bad, oneLevels);
    }
    for (std::size_t axis = 0; axis < 3; ++axis)
    {
        for (const double coordinate : {nan, inf, -inf})
        {
            Geometry bad = one;
            bad.atoms[0].position[axis] = coordinate;
            expectRefused(bad, valid, oneLevels);
        }
    }
    for (const int atomicNumber : {0, -1, 119})
    {
        Geometry bad = one;
        bad.atoms[0].atomicNumber = atomicNumber;
        expectRefused(bad, valid, oneLevels);
    }
    expectRefused(Geometry{}, valid, GridLevelSet{});
}

TEST(BlockGridTest, AllM4LevelSetIgnoresUnusedMhlParameters) {
    using excgrid::BlockGrid;
    using excgrid::DerivativeOrder;
    using excgrid::ErrorCode;
    using excgrid::Geometry;
    using excgrid::GridLevelSet;
    using excgrid::GridParams;

    Geometry one;
    one.atoms.push_back({1, {0.0, 0.0, 0.0}});

    GridParams badMhl;
    badMhl.radialPoints = 8;
    badMhl.angularPoints = 14;
    badMhl.alpha = std::numeric_limits<double>::quiet_NaN();
    badMhl.radialExponent = 0;
    badMhl.trimWeight = 0.0;
    badMhl.blockTarget = 64;

    const std::array<excgrid::GridLevelDefinition, 1> m4Definitions = {
        {2, 8, 14, "m4", {}, excgrid::RadialMap::kTreutlerAhlrichsM4}};
    const std::array<excgrid::AtomGridLevel, 1> assignments = {{{0, 2}}};
    const GridLevelSet m4Levels{m4Definitions, assignments};
    EXPECT_TRUE(BlockGrid::Create(one, badMhl, m4Levels).has_value());
    EXPECT_TRUE(
        excgrid::CreateGridDerivativeProvider(one, badMhl, m4Levels, DerivativeOrder::kFirst)
            .has_value());

    const std::array<excgrid::GridLevelDefinition, 1> mhlDefinitions = {{2, 8, 14, "mhl"}};
    const GridLevelSet mhlLevels{mhlDefinitions, assignments};
    EXPECT_EQ(BlockGrid::Create(one, badMhl, mhlLevels).error(), ErrorCode::kInvalidArgument);
    EXPECT_EQ(excgrid::CreateGridDerivativeProvider(one, badMhl, mhlLevels, DerivativeOrder::kFirst)
                  .error(),
              ErrorCode::kInvalidArgument);
}

TEST(BlockGridTest, ValidateAngularRuleChecksDomainWithoutRenormalising) {
    using excgrid::AngularRuleView;
    using excgrid::ErrorCode;

    const auto angular = excgrid::AngularGrid::Create(14);
    ASSERT_TRUE(angular.has_value());
    std::vector<std::array<double, 3>> points(angular->Size());
    std::vector<double> weights(angular->Size());
    for (std::size_t i = 0; i < angular->Size(); ++i)
    {
        points[i] = angular->Point(i);
        weights[i] = angular->Weight(i);
    }
    const std::vector<std::array<double, 3>> pointsCopy = points;
    const std::vector<double> weightsCopy = weights;
    const AngularRuleView valid{points, weights};
    EXPECT_TRUE(excgrid::ValidateAngularRule(valid).has_value());
    EXPECT_EQ(points, pointsCopy);
    EXPECT_EQ(weights, weightsCopy);

    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double inf = std::numeric_limits<double>::infinity();
    {
        std::vector<std::array<double, 3>> badPoints = points;
        badPoints[0][0] = nan;
        EXPECT_EQ(excgrid::ValidateAngularRule({badPoints, weights}).error(),
                  ErrorCode::kInvalidArgument);
    }
    {
        std::vector<std::array<double, 3>> badPoints = points;
        badPoints[0] = {0.0, 0.0, 0.9};
        EXPECT_EQ(excgrid::ValidateAngularRule({badPoints, weights}).error(),
                  ErrorCode::kInvalidArgument);
    }
    {
        std::vector<double> badWeights = weights;
        badWeights[0] = inf;
        EXPECT_EQ(excgrid::ValidateAngularRule({points, badWeights}).error(),
                  ErrorCode::kInvalidArgument);
    }
    {
        std::vector<double> badWeights = weights;
        badWeights[0] += 0.1;
        EXPECT_EQ(excgrid::ValidateAngularRule({points, badWeights}).error(),
                  ErrorCode::kInvalidArgument);
    }
    {
        const std::array<std::array<double, 3>, 2> negativePoints = {
            {{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}}};
        const std::array<double, 2> negativeWeights = {4.0 * std::numbers::pi + 1.0, -1.0};
        const AngularRuleView rule{negativePoints, negativeWeights};
        EXPECT_TRUE(excgrid::ValidateAngularRule(rule).has_value());
    }
    EXPECT_EQ(excgrid::ValidateAngularRule(valid, nan).error(), ErrorCode::kInvalidArgument);
}

TEST(BlockGridTest, CreateFromBlocksKeepsCallerOrderAndRejectsMalformedBlocks) {
    excgrid::Block first;
    first.pointCount = 2;
    first.points = {{{0.0, 0.0, 0.0}, {1.0, 0.5, -0.25}}};
    first.weights = {0.25, 0.5};
    first.atomIndex = {0, 1};

    excgrid::Block second;
    second.pointCount = 1;
    second.points = {{{2.0, 2.0, 2.0}}};
    second.weights = {0.75};
    second.atomIndex = {1};

    auto grid = excgrid::BlockGrid::CreateFromBlocks({first, second});
    ASSERT_TRUE(grid.has_value());
    EXPECT_EQ(grid->BlockCount(), 2u);
    EXPECT_EQ(grid->TotalPointCount(), 3u);
    ASSERT_EQ(grid->Blocks().size(), 2u);
    EXPECT_EQ(grid->Blocks()[0].weights, first.weights);
    EXPECT_EQ(grid->Blocks()[1].points, second.points);

    auto empty = excgrid::BlockGrid::CreateFromBlocks({});
    ASSERT_FALSE(empty.has_value());
    EXPECT_EQ(empty.error(), excgrid::ErrorCode::kInvalidArgument);

    excgrid::Block malformed = first;
    malformed.weights.pop_back();

    auto bad = excgrid::BlockGrid::CreateFromBlocks({malformed});
    ASSERT_FALSE(bad.has_value());
    EXPECT_EQ(bad.error(), excgrid::ErrorCode::kInvalidArgument);
}

TEST(BlockGridTest, AnImportedGridSaysSo) {
    excgrid::Block block;
    block.pointCount = 1;
    block.points = {{{0.0, 0.0, 0.0}}};
    block.weights = {1.0};
    block.atomIndex = {0};

    const auto imported = excgrid::BlockGrid::CreateFromBlocks({block});
    ASSERT_TRUE(imported.has_value());
    EXPECT_TRUE(imported->BuildRecord().imported);

    const auto built = excgrid::BlockGrid::Create({{{1, {0.0, 0.0, 0.0}}}});
    ASSERT_TRUE(built.has_value());
    EXPECT_FALSE(built->BuildRecord().imported);
}

TEST(BlockGridTest, TwoAtomsAtOnePlaceAndAnEmptyResultAreRefused) {
    const excgrid::Geometry coincident{{{1, {0.0, 0.0, 1.0}}, {8, {0.0, 0.0, 1.0}}}};
    const auto grid = excgrid::BlockGrid::Create(coincident);
    ASSERT_FALSE(grid.has_value());
    EXPECT_EQ(grid.error(), excgrid::ErrorCode::kInvalidArgument);

    excgrid::GridParams params;
    params.trimWeight = 1e30;
    const auto empty = excgrid::BlockGrid::Create({{{1, {0.0, 0.0, 0.0}}}}, params);
    ASSERT_FALSE(empty.has_value());
    EXPECT_EQ(empty.error(), excgrid::ErrorCode::kInvalidArgument);
}

// The default partition counts the electrons of a methane-like density, a sum of one
// normalised Slater function per atom, about a hundred times better than the old one.
TEST(BlockGridTest, TheDefaultPartitionIntegratesAMoleculeAccurately) {
    const double h = 1.1865; // 2.055 Bohr along each C-H bond.
    const excgrid::Geometry methane{{{6, {0.0, 0.0, 0.0}},
                                     {1, {h, h, h}},
                                     {1, {-h, -h, h}},
                                     {1, {-h, h, -h}},
                                     {1, {h, -h, -h}}}};
    const auto countError = [&methane](excgrid::PartitionKind partition) {
        excgrid::GridParams params;
        params.partition = partition;
        const auto grid = excgrid::BlockGrid::Create(methane, params);
        double count = 0.0;

        for (const excgrid::Block& block : grid.value().Blocks())
        {
            for (std::size_t i = 0; i < block.pointCount; ++i)
            {
                for (const excgrid::Atom& atom : methane.atoms)
                {
                    const double dx = block.points[i][0] - atom.position[0];
                    const double dy = block.points[i][1] - atom.position[1];
                    const double dz = block.points[i][2] - atom.position[2];
                    const double r = std::sqrt(dx * dx + dy * dy + dz * dz);
                    const double zeta = atom.atomicNumber == 6 ? 3.2 : 2.4;
                    count += block.weights[i] * zeta * zeta * zeta / (8.0 * std::numbers::pi) *
                             std::exp(-zeta * r);
                }
            }
        }

        return std::abs(count - 5.0);
    };

    EXPECT_EQ(excgrid::GridParams{}.partition, excgrid::PartitionKind::kDistanceSsf);
    const double accurate = countError(excgrid::PartitionKind::kDistanceSsf);
    EXPECT_LT(accurate, 2e-5);
    EXPECT_LT(10.0 * accurate, countError(excgrid::PartitionKind::kRadiusSumSsf));
}

} // namespace
