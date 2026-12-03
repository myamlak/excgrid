// The grid level manifest: the legacy level resolves through the new API, an
// explicit assignment agrees with the legacy path, mixed levels honour each
// atom's counts, and the refusals carry their own names.

#include "excgrid/grid.hpp"

#include <gtest/gtest.h>

#include <array>
#include <cstddef>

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

    const std::array<excgrid::AtomGridLevel, 3> assignments = {
        {{0, excgrid::kLegacyGridLevel},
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
    const auto duplicateGrid = excgrid::BlockGrid::Create(geometry, excgrid::GridParams{}, duplicateSet);
    ASSERT_FALSE(duplicateGrid.has_value());
    EXPECT_EQ(duplicateGrid.error(), excgrid::ErrorCode::kInvalidArgument);

    // An out-of-range atom index.
    const std::array<excgrid::AtomGridLevel, 3> outside = {{{0, 1}, {1, 1}, {9, 1}}};
    const excgrid::GridLevelSet outsideSet{kNoDefinitions, outside};
    const auto outsideGrid = excgrid::BlockGrid::Create(geometry, excgrid::GridParams{}, outsideSet);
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
        retained += atom.retainedPoints;
    }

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
    // Z = 47 has no Bragg-Slater radius in the table; the build must refuse
    // rather than fall back to an invented 1.0 A radius.
    excgrid::Geometry geometry;
    geometry.atoms.push_back({47, {0.0, 0.0, 0.0}});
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
    const auto built = excgrid::BlockGrid::Create(geometry, excgrid::GridParams{}, rule, matchingSet);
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
}
