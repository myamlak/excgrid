// The grid level manifest: the legacy level resolves through the new API, an
// explicit assignment agrees with the legacy path, mixed levels honour each
// atom's counts, and the refusals carry their own names.

#include "excgrid/grid.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <gtest/gtest.h>
#include <limits>
#include <numbers>
#include <span>

namespace {

excgrid::Geometry Water() {
    excgrid::Geometry geometry;
    geometry.atoms.push_back({8, {0.0, 0.0, 0.0}});
    geometry.atoms.push_back({1, {0.0, 0.0, 1.8}});
    geometry.atoms.push_back({1, {1.7, 0.0, -0.5}});
    return geometry;
}

void ExpectSameGrid(const excgrid::BlockGrid& expected, const excgrid::BlockGrid& actual) {
    ASSERT_EQ(actual.BlockCount(), expected.BlockCount());
    ASSERT_EQ(actual.TotalPointCount(), expected.TotalPointCount());

    for (std::size_t i = 0; i < expected.BlockCount(); ++i)
    {
        const excgrid::Block& left = expected.Blocks()[i];
        const excgrid::Block& right = actual.Blocks()[i];
        ASSERT_EQ(right.pointCount, left.pointCount);

        for (std::size_t p = 0; p < left.pointCount; ++p)
        {
            EXPECT_DOUBLE_EQ(right.weights[p], left.weights[p]);
            EXPECT_EQ(right.atomIndex[p], left.atomIndex[p]);
            EXPECT_DOUBLE_EQ(right.points[p][0], left.points[p][0]);
            EXPECT_DOUBLE_EQ(right.points[p][1], left.points[p][1]);
            EXPECT_DOUBLE_EQ(right.points[p][2], left.points[p][2]);
        }
    }
}

constexpr std::span<const excgrid::GridLevelDefinition> kNoDefinitions{};

TEST(GridLevelTest, TheEmptyLevelSetIsTheLegacyGrid) {
    const excgrid::Geometry geometry = Water();
    const auto legacy = excgrid::BlockGrid::Create(geometry);
    ASSERT_TRUE(legacy.has_value());

    const excgrid::GridLevelSet levels{};
    const auto levelled = excgrid::BlockGrid::Create(geometry, excgrid::GridParams{}, levels);
    ASSERT_TRUE(levelled.has_value());

    ExpectSameGrid(*legacy, *levelled);
}

TEST(GridLevelTest, AnExplicitLegacyAssignmentAgrees) {
    const excgrid::Geometry geometry = Water();
    const auto legacy = excgrid::BlockGrid::Create(geometry);
    ASSERT_TRUE(legacy.has_value());

    const std::array<excgrid::AtomGridLevel, 3> assignments = {{{0, excgrid::kLegacyGridLevel},
                                                                {1, excgrid::kLegacyGridLevel},
                                                                {2, excgrid::kLegacyGridLevel}}};
    const excgrid::GridLevelSet levels{kNoDefinitions, assignments};
    const auto levelled = excgrid::BlockGrid::Create(geometry, excgrid::GridParams{}, levels);
    ASSERT_TRUE(levelled.has_value());

    ExpectSameGrid(*legacy, *levelled);
}

TEST(GridLevelTest, AnUnknownLevelIsRefusedByName) {
    const excgrid::Geometry geometry = Water();
    const std::array<excgrid::AtomGridLevel, 3> assignments = {{{0, 7}, {1, 7}, {2, 7}}};
    const excgrid::GridLevelSet levels{kNoDefinitions, assignments};

    const auto grid = excgrid::BlockGrid::Create(geometry, excgrid::GridParams{}, levels);
    ASSERT_FALSE(grid.has_value());
    EXPECT_EQ(grid.error(), excgrid::ErrorCode::kUnknownLevel);
}

TEST(GridLevelTest, AnUnavailableAngularSizeIsRefusedByName) {
    const excgrid::Geometry geometry = Water();
    const std::array<excgrid::GridLevelDefinition, 1> definitions = {{{2, 40, 300, "bad"}}};
    const std::array<excgrid::AtomGridLevel, 3> assignments = {{{0, 2}, {1, 2}, {2, 2}}};
    const excgrid::GridLevelSet levels{definitions, assignments};

    const auto grid = excgrid::BlockGrid::Create(geometry, excgrid::GridParams{}, levels);
    ASSERT_FALSE(grid.has_value());
    EXPECT_EQ(grid.error(), excgrid::ErrorCode::kAngularSizeUnavailable);
}

TEST(GridLevelTest, AMalformedAssignmentIsRefused) {
    const excgrid::Geometry geometry = Water();

    // One entry short.
    const std::array<excgrid::AtomGridLevel, 2> shortAssignments = {{{0, 1}, {1, 1}}};
    const excgrid::GridLevelSet shortSet{kNoDefinitions, shortAssignments};
    const auto shortGrid = excgrid::BlockGrid::Create(geometry, excgrid::GridParams{}, shortSet);
    ASSERT_FALSE(shortGrid.has_value());
    EXPECT_EQ(shortGrid.error(), excgrid::ErrorCode::kInvalidArgument);

    // A duplicate atom index.
    const std::array<excgrid::AtomGridLevel, 3> duplicate = {{{0, 1}, {0, 1}, {2, 1}}};
    const excgrid::GridLevelSet duplicateSet{kNoDefinitions, duplicate};
    const auto duplicateGrid =
        excgrid::BlockGrid::Create(geometry, excgrid::GridParams{}, duplicateSet);
    ASSERT_FALSE(duplicateGrid.has_value());
    EXPECT_EQ(duplicateGrid.error(), excgrid::ErrorCode::kInvalidArgument);

    // An out-of-range atom index.
    const std::array<excgrid::AtomGridLevel, 3> outside = {{{0, 1}, {1, 1}, {9, 1}}};
    const excgrid::GridLevelSet outsideSet{kNoDefinitions, outside};
    const auto outsideGrid =
        excgrid::BlockGrid::Create(geometry, excgrid::GridParams{}, outsideSet);
    ASSERT_FALSE(outsideGrid.has_value());
    EXPECT_EQ(outsideGrid.error(), excgrid::ErrorCode::kInvalidArgument);
}

TEST(GridLevelTest, AMixedLevelHonoursEachAtom) {
    const excgrid::Geometry geometry = Water();
    const std::array<excgrid::GridLevelDefinition, 1> definitions = {{{2, 75, 50, "light"}}};
    const std::array<excgrid::AtomGridLevel, 3> assignments = {{{0, 2}, {1, 2}, {2, 2}}};
    const excgrid::GridLevelSet levels{definitions, assignments};

    const auto legacy = excgrid::BlockGrid::Create(geometry);
    ASSERT_TRUE(legacy.has_value());
    const auto light = excgrid::BlockGrid::Create(geometry, excgrid::GridParams{}, levels);
    ASSERT_TRUE(light.has_value());

    // The light level's angular size is smaller, so the full grid is smaller.
    EXPECT_LT(light->TotalPointCount(), legacy->TotalPointCount());

    std::size_t atom0 = 0;

    for (const excgrid::Block& block : light->Blocks())
    {
        for (std::size_t p = 0; p < block.pointCount; ++p)
        {
            if (block.atomIndex[p] == 0)
            {
                ++atom0;
            }
        }
    }

    EXPECT_GT(atom0, 0u);
    EXPECT_LE(atom0, 75u * 50u);
}

TEST(GridLevelTest, TheBuildRecordCarriesThePartitionAndRadialMap) {
    const excgrid::Geometry geometry = Water();

    const auto legacy = excgrid::BlockGrid::Create(geometry);
    ASSERT_TRUE(legacy.has_value());
    EXPECT_EQ(legacy->BuildRecord().partition, excgrid::PartitionKind::kDistanceSsf);
    EXPECT_EQ(legacy->BuildRecord().radialMap, excgrid::RadialMap::kMurrayHandyLaming);

    excgrid::GridParams params;
    params.partition = excgrid::PartitionKind::kRadiusSumSsf;
    const auto radiusSum = excgrid::BlockGrid::Create(geometry, params);
    ASSERT_TRUE(radiusSum.has_value());
    EXPECT_EQ(radiusSum->BuildRecord().partition, excgrid::PartitionKind::kRadiusSumSsf);
    EXPECT_EQ(radiusSum->BuildRecord().radialMap, excgrid::RadialMap::kMurrayHandyLaming);

    const std::array<excgrid::GridLevelDefinition, 1> definitions = {{excgrid::GridLevelDefinition{
        2, 30, 14, "m4", {}, excgrid::RadialMap::kTreutlerAhlrichsM4}}};
    const std::array<excgrid::AtomGridLevel, 3> assignments = {{{0, 2}, {1, 2}, {2, 2}}};
    const excgrid::GridLevelSet levels{definitions, assignments};
    const auto mapped = excgrid::BlockGrid::Create(geometry, params, levels);
    ASSERT_TRUE(mapped.has_value());
    EXPECT_EQ(mapped->BuildRecord().partition, excgrid::PartitionKind::kRadiusSumSsf);
    EXPECT_EQ(mapped->BuildRecord().radialMap, excgrid::RadialMap::kTreutlerAhlrichsM4);

    // Every retained point of atom 0 lies on one of the M4 radial shells.
    auto radial = excgrid::RadialGrid::Create(30, 0.5, 2, excgrid::RadialMap::kTreutlerAhlrichsM4);
    ASSERT_TRUE(radial.has_value());
    std::size_t atom0Points = 0;

    for (const excgrid::Block& block : mapped->Blocks())
    {
        for (std::size_t p = 0; p < block.pointCount; ++p)
        {
            if (block.atomIndex[p] != 0)
            {
                continue;
            }

            const std::array<double, 3>& center = geometry.atoms[0].position;
            const double dx = block.points[p][0] - center[0];
            const double dy = block.points[p][1] - center[1];
            const double dz = block.points[p][2] - center[2];
            const double distance = std::sqrt(dx * dx + dy * dy + dz * dz);
            double gap = std::numeric_limits<double>::infinity();

            for (const double shell : radial->Points())
            {
                gap = std::min(gap, std::abs(distance - shell));
            }

            EXPECT_LE(gap, 1e-12) << "atom 0 point " << p;
            ++atom0Points;
        }
    }

    EXPECT_GT(atom0Points, 0u);
}

TEST(GridLevelTest, MixedRadialMapsAreRefused) {
    const excgrid::Geometry geometry = Water();
    const std::array<excgrid::GridLevelDefinition, 2> definitions = {
        {excgrid::GridLevelDefinition{2, 30, 14, "mhl", {}, excgrid::RadialMap::kMurrayHandyLaming},
         excgrid::GridLevelDefinition{
             3, 30, 14, "m4", {}, excgrid::RadialMap::kTreutlerAhlrichsM4}}};
    const std::array<excgrid::AtomGridLevel, 3> assignments = {{{0, 2}, {1, 3}, {2, 2}}};
    const excgrid::GridLevelSet levels{definitions, assignments};

    const auto grid = excgrid::BlockGrid::Create(geometry, excgrid::GridParams{}, levels);
    ASSERT_FALSE(grid.has_value());
    EXPECT_EQ(grid.error(), excgrid::ErrorCode::kInvalidArgument);
}

} // namespace

TEST(GridLevelTest, TheBuildRecordDescribesTheFinalGrid) {
    const excgrid::Geometry geometry = Water();
    const auto grid = excgrid::BlockGrid::Create(geometry);
    ASSERT_TRUE(grid.has_value());

    const excgrid::GridBuildRecord& record = grid->BuildRecord();
    ASSERT_EQ(record.atoms.size(), geometry.atoms.size());

    std::size_t retained = 0;

    for (std::size_t a = 0; a < record.atoms.size(); ++a)
    {
        const excgrid::AtomGridRecord& atom = record.atoms[a];
        EXPECT_EQ(atom.atomIndex, a);
        EXPECT_EQ(atom.level, excgrid::kLegacyGridLevel);
        EXPECT_EQ(atom.radialPoints, 75u);
        EXPECT_EQ(atom.angularPoints, 302u);
        EXPECT_EQ(atom.rawProductPoints, 75u * 302u);
        EXPECT_GT(atom.retainedPoints, 0u);
        EXPECT_LE(atom.retainedPoints, atom.rawProductPoints);
        ASSERT_EQ(atom.shellHistogram.size(), 1u);
        EXPECT_EQ(atom.shellHistogram[0].first, 302u);
        EXPECT_EQ(atom.shellHistogram[0].second, 75u);
        retained += atom.retainedPoints;
    }

    EXPECT_TRUE(record.levelSchedules.empty());
    EXPECT_EQ(record.totalRawPoints, 75u * 302u * 3u);
    EXPECT_EQ(retained, grid->TotalPointCount());
    EXPECT_EQ(record.totalRetainedPoints, grid->TotalPointCount());
    EXPECT_EQ(record.blockCount, grid->BlockCount());
    EXPECT_EQ(record.blockTarget, excgrid::GridParams{}.blockTarget);
    EXPECT_DOUBLE_EQ(record.trimWeight, excgrid::GridParams{}.trimWeight);
    EXPECT_FALSE(record.usedCustomAngularRule);
    EXPECT_TRUE(record.angularRuleName.empty());
}

TEST(GridLevelTest, TheBuildRecordCarriesEachAtomsLevel) {
    const excgrid::Geometry geometry = Water();
    const std::array<excgrid::GridLevelDefinition, 1> definitions = {{{2, 60, 50, "light"}}};
    const std::array<excgrid::AtomGridLevel, 3> assignments = {{{0, 2}, {1, 2}, {2, 1}}};
    const excgrid::GridLevelSet levels{definitions, assignments};

    const auto grid = excgrid::BlockGrid::Create(geometry, excgrid::GridParams{}, levels);
    ASSERT_TRUE(grid.has_value());

    const excgrid::GridBuildRecord& record = grid->BuildRecord();
    ASSERT_EQ(record.atoms.size(), 3u);
    EXPECT_EQ(record.atoms[0].level, 2u);
    EXPECT_EQ(record.atoms[0].radialPoints, 60u);
    EXPECT_EQ(record.atoms[0].angularPoints, 50u);
    EXPECT_EQ(record.atoms[0].rawProductPoints, 60u * 50u);
    EXPECT_EQ(record.atoms[1].level, 2u);
    EXPECT_EQ(record.atoms[2].level, excgrid::kLegacyGridLevel);
    EXPECT_EQ(record.atoms[2].radialPoints, 75u);
    EXPECT_EQ(record.atoms[2].angularPoints, 302u);

    std::size_t retained = 0;

    for (const excgrid::AtomGridRecord& atom : record.atoms)
    {
        retained += atom.retainedPoints;
    }

    EXPECT_EQ(retained, grid->TotalPointCount());
}

TEST(GridLevelTest, TheCustomRuleIsRecorded) {
    const excgrid::Geometry geometry = Water();
    const auto ruleGrid = excgrid::AngularGrid::Create(50);
    ASSERT_TRUE(ruleGrid.has_value());

    std::vector<std::array<double, 3>> points(ruleGrid->Size());
    std::vector<double> weights(ruleGrid->Size());

    for (std::size_t i = 0; i < ruleGrid->Size(); ++i)
    {
        points[i] = ruleGrid->Point(i);
        weights[i] = ruleGrid->Weight(i);
    }

    const excgrid::AngularRuleView rule{points, weights};
    const auto grid = excgrid::BlockGrid::Create(geometry, excgrid::GridParams{}, rule);
    ASSERT_TRUE(grid.has_value());

    const excgrid::GridBuildRecord& record = grid->BuildRecord();
    EXPECT_TRUE(record.usedCustomAngularRule);
    EXPECT_TRUE(record.angularRuleName.empty());
    ASSERT_FALSE(record.atoms.empty());
    EXPECT_EQ(record.atoms[0].angularPoints, 50u);
}

TEST(GridLevelTest, AnUntabulatedElementIsRefused) {
    // The table of Bragg-Slater radii ends at Z = 94.
    excgrid::Geometry geometry;
    geometry.atoms.push_back({95, {0.0, 0.0, 0.0}});
    geometry.atoms.push_back({1, {0.0, 0.0, 3.0}});

    const auto legacy = excgrid::BlockGrid::Create(geometry);
    ASSERT_FALSE(legacy.has_value());
    EXPECT_EQ(legacy.error(), excgrid::ErrorCode::kMissingBraggSlaterRadius);

    const std::array<excgrid::GridLevelDefinition, 1> definitions = {
        {excgrid::kFineGridLevelDefinition}};
    const std::array<excgrid::AtomGridLevel, 2> assignments = {{{0, 2}, {1, 2}}};
    const excgrid::GridLevelSet levels{definitions, assignments};
    const auto levelled = excgrid::BlockGrid::Create(geometry, excgrid::GridParams{}, levels);
    ASSERT_FALSE(levelled.has_value());
    EXPECT_EQ(levelled.error(), excgrid::ErrorCode::kMissingBraggSlaterRadius);
}

TEST(GridLevelTest, AHeavyElementHasAGrid) {
    // Four electrons in an exponential density around silver, checked by the integral.
    excgrid::Geometry geometry;
    geometry.atoms.push_back({47, {0.0, 0.0, 0.0}});
    geometry.atoms.push_back({1, {0.0, 0.0, 3.0}});
    const auto grid = excgrid::BlockGrid::Create(geometry);
    ASSERT_TRUE(grid.has_value());

    double sum = 0.0;
    for (const excgrid::Block& block : grid->Blocks())
    {
        for (std::size_t i = 0; i < block.points.size(); ++i)
        {
            const double r = std::hypot(block.points[i][0], block.points[i][1], block.points[i][2]);
            sum += block.weights[i] * 4.0 / std::numbers::pi * std::exp(-2.0 * r);
        }
    }
    EXPECT_NEAR(sum, 4.0, 1e-5);
}

TEST(GridLevelTest, TheCustomRuleOverloadChecksTheRuleSizeExplicitly) {
    const excgrid::Geometry geometry = Water();
    const auto ruleGrid = excgrid::AngularGrid::Create(50);
    ASSERT_TRUE(ruleGrid.has_value());

    std::vector<std::array<double, 3>> points(ruleGrid->Size());
    std::vector<double> weights(ruleGrid->Size());

    for (std::size_t i = 0; i < ruleGrid->Size(); ++i)
    {
        points[i] = ruleGrid->Point(i);
        weights[i] = ruleGrid->Weight(i);
    }

    const excgrid::AngularRuleView rule{points, weights};

    // A level whose angular count matches the rule's size builds.
    const std::array<excgrid::GridLevelDefinition, 1> matching = {{{2, 75, 50, "rule"}}};
    const std::array<excgrid::AtomGridLevel, 3> assignments = {{{0, 2}, {1, 2}, {2, 2}}};
    const excgrid::GridLevelSet matchingSet{matching, assignments};
    const auto built =
        excgrid::BlockGrid::Create(geometry, excgrid::GridParams{}, rule, matchingSet);
    ASSERT_TRUE(built.has_value());
    EXPECT_GT(built->TotalPointCount(), 0u);

    // A level whose angular count disagrees with the rule is refused.
    const std::array<excgrid::GridLevelDefinition, 1> mismatched = {{{3, 75, 86, "rule"}}};
    const std::array<excgrid::AtomGridLevel, 3> mismatchAssignments = {{{0, 3}, {1, 3}, {2, 3}}};
    const excgrid::GridLevelSet mismatchedSet{mismatched, mismatchAssignments};
    const auto refused =
        excgrid::BlockGrid::Create(geometry, excgrid::GridParams{}, rule, mismatchedSet);
    ASSERT_FALSE(refused.has_value());
    EXPECT_EQ(refused.error(), excgrid::ErrorCode::kInvalidArgument);

    // A pruned level is never served through the custom-rule overload, even
    // when its maximum angular count equals the rule's size.
    constexpr std::array<excgrid::AngularRegion, 3> kPrunedFifty = {{
        {std::numeric_limits<double>::infinity(), 50, excgrid::kPruningRowHydrogenHelium},
        {std::numeric_limits<double>::infinity(), 50, excgrid::kPruningRowLithiumNeon},
        {std::numeric_limits<double>::infinity(), 50, excgrid::kPruningRowHeavier},
    }};
    const std::array<excgrid::GridLevelDefinition, 1> pruned = {
        {{2, 75, 50, "pruned-rule", kPrunedFifty}}};
    const excgrid::GridLevelSet prunedSet{pruned, assignments};
    const auto prunedRefused =
        excgrid::BlockGrid::Create(geometry, excgrid::GridParams{}, rule, prunedSet);
    ASSERT_FALSE(prunedRefused.has_value());
    EXPECT_EQ(prunedRefused.error(), excgrid::ErrorCode::kInvalidArgument);
}

TEST(GridLevelTest, TheBuildRecordCarriesThePruningSchedule) {
    const excgrid::Geometry geometry = Water();
    const std::array<excgrid::GridLevelDefinition, 1> definitions = {
        {excgrid::kFinePrunedGridLevelDefinition}};
    const std::array<excgrid::AtomGridLevel, 3> assignments = {{{0, 3}, {1, 3}, {2, 3}}};
    const excgrid::GridLevelSet levels{definitions, assignments};

    const auto grid = excgrid::BlockGrid::Create(geometry, excgrid::GridParams{}, levels);
    ASSERT_TRUE(grid.has_value());

    const excgrid::GridBuildRecord& record = grid->BuildRecord();
    ASSERT_EQ(record.levelSchedules.size(), 1u);
    EXPECT_EQ(record.levelSchedules[0].level, 3u);
    ASSERT_EQ(record.levelSchedules[0].regions.size(), excgrid::kFinePrunedAngularSchedule.size());

    for (std::size_t i = 0; i < excgrid::kFinePrunedAngularSchedule.size(); ++i)
    {
        const excgrid::AngularRegion& actual = record.levelSchedules[0].regions[i];
        const excgrid::AngularRegion& expected = excgrid::kFinePrunedAngularSchedule[i];
        EXPECT_EQ(actual.rowGroup, expected.rowGroup);
        EXPECT_EQ(actual.angularPoints, expected.angularPoints);
        EXPECT_EQ(actual.upperRadiusRatio, expected.upperRadiusRatio);
    }

    std::size_t totalRaw = 0;
    std::size_t totalRetained = 0;

    for (const excgrid::AtomGridRecord& atom : record.atoms)
    {
        EXPECT_EQ(atom.level, 3u);
        EXPECT_EQ(atom.radialPoints, 90u);
        EXPECT_EQ(atom.angularPoints, 434u);
        ASSERT_GT(atom.shellHistogram.size(), 1u);
        EXPECT_LT(atom.shellHistogram.size(), 90u);

        std::size_t shells = 0;
        std::size_t raw = 0;
        std::size_t previous = 0;

        for (const auto& [angular, count] : atom.shellHistogram)
        {
            EXPECT_GE(angular, previous);
            EXPECT_LE(angular, 434u);
            EXPECT_GT(count, 0u);
            previous = angular;
            shells += count;
            raw += angular * count;
        }

        EXPECT_EQ(shells, 90u);
        EXPECT_EQ(raw, atom.rawProductPoints);
        EXPECT_LT(raw, 90u * 434u);
        EXPECT_LE(atom.retainedPoints, atom.rawProductPoints);
        totalRaw += atom.rawProductPoints;
        totalRetained += atom.retainedPoints;
    }

    EXPECT_EQ(record.totalRawPoints, totalRaw);
    EXPECT_EQ(record.totalRetainedPoints, totalRetained);
    EXPECT_EQ(record.totalRetainedPoints, grid->TotalPointCount());
    EXPECT_GT(record.totalRawPoints, record.totalRetainedPoints);

    // A mixed grid records only the pruned level that is actually used; the
    // legacy atom's histogram still has its single angular count.
    const std::array<excgrid::AtomGridLevel, 3> mixedAssignments = {{{0, 3}, {1, 1}, {2, 1}}};
    const excgrid::GridLevelSet mixed{definitions, mixedAssignments};
    const auto mixedGrid = excgrid::BlockGrid::Create(geometry, excgrid::GridParams{}, mixed);
    ASSERT_TRUE(mixedGrid.has_value());
    const excgrid::GridBuildRecord& mixedRecord = mixedGrid->BuildRecord();
    ASSERT_EQ(mixedRecord.levelSchedules.size(), 1u);
    EXPECT_EQ(mixedRecord.levelSchedules[0].level, 3u);
    EXPECT_EQ(mixedRecord.atoms[0].level, 3u);
    EXPECT_EQ(mixedRecord.atoms[1].level, 1u);
    ASSERT_EQ(mixedRecord.atoms[1].shellHistogram.size(), 1u);
    EXPECT_EQ(mixedRecord.atoms[1].shellHistogram[0].first, 302u);
    EXPECT_EQ(mixedRecord.atoms[1].shellHistogram[0].second, 75u);
}

TEST(GridLevelTest, AMalformedPruningScheduleIsRefused) {
    const excgrid::Geometry geometry = Water();
    constexpr double kInf = std::numeric_limits<double>::infinity();

    const auto attempt = [&](std::size_t maximum,
                             std::span<const excgrid::AngularRegion> schedule) {
        const std::array<excgrid::GridLevelDefinition, 1> definitions = {
            {{2, 20, maximum, "bad-pruned", schedule}}};
        const std::array<excgrid::AtomGridLevel, 3> assignments = {{{0, 2}, {1, 2}, {2, 2}}};
        const excgrid::GridLevelSet levels{definitions, assignments};
        return excgrid::BlockGrid::Create(geometry, excgrid::GridParams{}, levels);
    };

    {
        // Only one row group: hydrogen-helium.
        constexpr std::array<excgrid::AngularRegion, 1> schedule = {
            {kInf, 26, excgrid::kPruningRowHydrogenHelium}};
        const auto result = attempt(26, schedule);
        ASSERT_FALSE(result.has_value());
        EXPECT_EQ(result.error(), excgrid::ErrorCode::kInvalidArgument);
    }
    {
        // The hydrogen-helium row never closes at +infinity.
        constexpr std::array<excgrid::AngularRegion, 4> schedule = {{
            {0.25, 6, excgrid::kPruningRowHydrogenHelium},
            {0.5, 26, excgrid::kPruningRowHydrogenHelium},
            {kInf, 26, excgrid::kPruningRowLithiumNeon},
            {kInf, 26, excgrid::kPruningRowHeavier},
        }};
        const auto result = attempt(26, schedule);
        ASSERT_FALSE(result.has_value());
        EXPECT_EQ(result.error(), excgrid::ErrorCode::kInvalidArgument);
    }
    {
        // Bounds must strictly increase within a row.
        constexpr std::array<excgrid::AngularRegion, 5> schedule = {{
            {0.5, 6, excgrid::kPruningRowHydrogenHelium},
            {0.25, 14, excgrid::kPruningRowHydrogenHelium},
            {kInf, 26, excgrid::kPruningRowHydrogenHelium},
            {kInf, 26, excgrid::kPruningRowLithiumNeon},
            {kInf, 26, excgrid::kPruningRowHeavier},
        }};
        const auto result = attempt(26, schedule);
        ASSERT_FALSE(result.has_value());
        EXPECT_EQ(result.error(), excgrid::ErrorCode::kInvalidArgument);
    }
    {
        // A non-Lebedev angular size.
        constexpr std::array<excgrid::AngularRegion, 3> schedule = {{
            {kInf, 300, excgrid::kPruningRowHydrogenHelium},
            {kInf, 434, excgrid::kPruningRowLithiumNeon},
            {kInf, 434, excgrid::kPruningRowHeavier},
        }};
        const auto result = attempt(434, schedule);
        ASSERT_FALSE(result.has_value());
        EXPECT_EQ(result.error(), excgrid::ErrorCode::kAngularSizeUnavailable);
    }
    {
        // A region larger than the level's declared maximum.
        constexpr std::array<excgrid::AngularRegion, 3> schedule = {{
            {kInf, 26, excgrid::kPruningRowHydrogenHelium},
            {kInf, 50, excgrid::kPruningRowLithiumNeon},
            {kInf, 26, excgrid::kPruningRowHeavier},
        }};
        const auto result = attempt(26, schedule);
        ASSERT_FALSE(result.has_value());
        EXPECT_EQ(result.error(), excgrid::ErrorCode::kInvalidArgument);
    }
    {
        // The declared maximum is not attained by any region.
        constexpr std::array<excgrid::AngularRegion, 3> schedule = {{
            {kInf, 26, excgrid::kPruningRowHydrogenHelium},
            {kInf, 26, excgrid::kPruningRowLithiumNeon},
            {kInf, 26, excgrid::kPruningRowHeavier},
        }};
        const auto result = attempt(50, schedule);
        ASSERT_FALSE(result.has_value());
        EXPECT_EQ(result.error(), excgrid::ErrorCode::kInvalidArgument);
    }
    {
        // A zero angular size and an unknown row group.
        constexpr std::array<excgrid::AngularRegion, 3> zero = {{
            {kInf, 0, excgrid::kPruningRowHydrogenHelium},
            {kInf, 26, excgrid::kPruningRowLithiumNeon},
            {kInf, 26, excgrid::kPruningRowHeavier},
        }};
        const auto zeroResult = attempt(26, zero);
        ASSERT_FALSE(zeroResult.has_value());
        EXPECT_EQ(zeroResult.error(), excgrid::ErrorCode::kInvalidArgument);

        constexpr std::array<excgrid::AngularRegion, 3> badRow = {{
            {kInf, 26, 3},
            {kInf, 26, excgrid::kPruningRowLithiumNeon},
            {kInf, 26, excgrid::kPruningRowHeavier},
        }};
        const auto rowResult = attempt(26, badRow);
        ASSERT_FALSE(rowResult.has_value());
        EXPECT_EQ(rowResult.error(), excgrid::ErrorCode::kInvalidArgument);
    }
}
