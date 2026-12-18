// The grid budget contract (Q-655): on a fixed, analytically integrable
// integrand suite the fine level's worst-case quadrature error must not exceed
// the legacy level's on any fixture, and a wrong level assignment must be
// caught.
//
// Suite version 1.  The constants below are pre-registered and copied verbatim
// into docs/records/grid-levels-0.17.0.md; they were not chosen after seeing a
// level-2 error (the original max(1e-12, 1e-8 |I_1|) movement target was
// measured against a converged reference and replaced by this accuracy
// contract through the owner's 2026-12-03 decision, because the legacy grid's
// own error is 1e-5..1e-3 on this suite and no candidate can move integrals by
// less than the baseline's own error).
//
// Every suite member has an exact integral.  A normalized Gaussian integrates
// to its coefficient; a Gaussian envelope multiplied by a harmonic polynomial
// about a frame F integrates to the harmonic evaluated at the Gaussian's
// centre minus F (the mean-value property of harmonic functions).  The
// interstitial member is the documented exception: its error is dominated by
// where the radial shells happen to fall, so it carries a capped bar instead
// of strict non-regression.

#include "excgrid/grid.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <iomanip>
#include <limits>
#include <map>
#include <numbers>
#include <sstream>
#include <span>
#include <string>
#include <utility>
#include <vector>

namespace {

// ---- the fixtures ----------------------------------------------------------

constexpr double kAngstromToBohr = 1.8897261246257702;

struct Fixture {
    std::string name;
    excgrid::Geometry geometry;
};

std::array<double, 3> Rotate(const std::array<double, 3>& p) {
    // Rx(35 degrees), then Rz(50 degrees): no axis aligned with a grid axis.
    constexpr double alpha = 35.0 * std::numbers::pi / 180.0;
    constexpr double beta = 50.0 * std::numbers::pi / 180.0;
    const double y = p[1] * std::cos(alpha) - p[2] * std::sin(alpha);
    const double z = p[1] * std::sin(alpha) + p[2] * std::cos(alpha);
    return {p[0] * std::cos(beta) - y * std::sin(beta), p[0] * std::sin(beta) + y * std::cos(beta),
            z};
}

std::vector<Fixture> Fixtures() {
    std::vector<Fixture> fixtures;

    Fixture water{"water", {}};
    water.geometry.atoms.push_back({8, {0.0, 0.0, 0.0}});
    water.geometry.atoms.push_back({1, {0.0, 0.0, 1.8}});
    water.geometry.atoms.push_back({1, {1.7, 0.0, -0.5}});
    fixtures.push_back(water);

    Fixture rotated{"water_rotated", {}};
    rotated.geometry.atoms.push_back({8, Rotate({0.0, 0.0, 0.0})});
    rotated.geometry.atoms.push_back({1, Rotate({0.0, 0.0, 1.8})});
    rotated.geometry.atoms.push_back({1, Rotate({1.7, 0.0, -0.5})});
    fixtures.push_back(rotated);

    Fixture ammonia{"ammonia", {}};
    ammonia.geometry.atoms.push_back({7, {0.0, 0.0, 0.0}});
    constexpr double sN = 1.012 * kAngstromToBohr / 1.7320508075688772;
    ammonia.geometry.atoms.push_back({1, {sN, sN, sN}});
    ammonia.geometry.atoms.push_back({1, {sN, -sN, -sN}});
    ammonia.geometry.atoms.push_back({1, {-sN, sN, -sN}});
    fixtures.push_back(ammonia);

    Fixture methane{"methane", {}};
    methane.geometry.atoms.push_back({6, {0.0, 0.0, 0.0}});
    constexpr double sC = 1.087 * kAngstromToBohr / 1.7320508075688772;
    methane.geometry.atoms.push_back({1, {sC, sC, sC}});
    methane.geometry.atoms.push_back({1, {sC, -sC, -sC}});
    methane.geometry.atoms.push_back({1, {-sC, sC, -sC}});
    methane.geometry.atoms.push_back({1, {-sC, -sC, sC}});
    fixtures.push_back(methane);

    Fixture benzene{"benzene", {}};
    constexpr double rC = 1.39 * kAngstromToBohr;
    constexpr double rH = rC + 1.09 * kAngstromToBohr;

    for (int k = 0; k < 6; ++k)
    {
        const double angle = std::numbers::pi * static_cast<double>(k) / 3.0;
        benzene.geometry.atoms.push_back({6, {rC * std::cos(angle), rC * std::sin(angle), 0.0}});
    }

    for (int k = 0; k < 6; ++k)
    {
        const double angle = std::numbers::pi * static_cast<double>(k) / 3.0;
        benzene.geometry.atoms.push_back({1, {rH * std::cos(angle), rH * std::sin(angle), 0.0}});
    }

    fixtures.push_back(benzene);

    Fixture palladium{"palladium", {}};
    palladium.geometry.atoms.push_back({46, {0.0, 0.0, 0.0}});
    fixtures.push_back(palladium);

    return fixtures;
}

// ---- the integrand suite (version 1) ---------------------------------------

// 0 none, 2 = 3 z'^2 - r'^2, 3 = x'^2 - y'^2, 4 = x' z'.  The harmonic's
// frame is separate from the Gaussian's centre: a harmonic about the
// Gaussian's own centre integrates to zero, and a relative budget for a zero
// integral measures only noise.
struct Term {
    double zeta = 1.0;
    double coefficient = 1.0;
    std::array<double, 3> center{};
    std::array<double, 3> frame{};
    int harmonic = 0;
};

struct TestFunction {
    std::string name;
    double truth = 0.0;
    bool narrow = false;
    std::vector<Term> terms;
};

double Harmonic(int kind, double x, double y, double z) {
    switch (kind)
    {
    case 2:
        return 2.0 * z * z - x * x - y * y;
    case 3:
        return x * x - y * y;
    default:
        return x * z;
    }
}

double Evaluate(const TestFunction& function, const std::array<double, 3>& point) {
    double value = 0.0;

    for (const Term& term : function.terms)
    {
        const double dx = point[0] - term.center[0];
        const double dy = point[1] - term.center[1];
        const double dz = point[2] - term.center[2];
        const double envelope = std::pow(term.zeta / std::numbers::pi, 1.5) *
                                std::exp(-term.zeta * (dx * dx + dy * dy + dz * dz));
        double shape = 1.0;

        if (term.harmonic != 0)
        {
            shape = Harmonic(term.harmonic, point[0] - term.frame[0], point[1] - term.frame[1],
                             point[2] - term.frame[2]);
        }

        value += term.coefficient * envelope * shape;
    }

    return value;
}

std::vector<TestFunction> Suite(const excgrid::Geometry& geometry) {
    std::vector<TestFunction> suite;
    constexpr std::array<double, 3> kZetas = {0.1, 1.0, 10.0};
    constexpr std::array<const char*, 3> kZetaNames = {"diffuse", "valence", "tight"};
    const std::size_t atomCount = geometry.atoms.size();

    for (std::size_t a = 0; a < atomCount; ++a)
    {
        for (std::size_t z = 0; z < kZetas.size(); ++z)
        {
            TestFunction function;
            char name[64] = {};
            std::snprintf(name, sizeof(name), "atom%zu_%s", a, kZetaNames[z]);
            function.name = name;
            function.truth = 1.0;
            function.terms.push_back({kZetas[z], 1.0, geometry.atoms[a].position,
                                      geometry.atoms[a].position, 0});
            suite.push_back(function);
        }
    }

    if (atomCount >= 2)
    {
        TestFunction positive;
        positive.name = "mixture_positive";
        positive.truth = 1.0;
        positive.terms.push_back(
            {10.0, 0.7, geometry.atoms[0].position, geometry.atoms[0].position, 0});
        positive.terms.push_back(
            {0.1, 0.3, geometry.atoms[1].position, geometry.atoms[1].position, 0});
        suite.push_back(positive);

        TestFunction signedMixture;
        signedMixture.name = "mixture_signed";
        signedMixture.truth = 0.6;
        signedMixture.terms.push_back(
            {1.0, 0.8, geometry.atoms[0].position, geometry.atoms[0].position, 0});
        signedMixture.terms.push_back({1.0, -0.2, geometry.atoms[atomCount - 1].position,
                                       geometry.atoms[atomCount - 1].position, 0});
        suite.push_back(signedMixture);
    }

    const std::array<double, 3> frame =
        atomCount >= 2 ? geometry.atoms[atomCount - 1].position
                       : std::array<double, 3>{0.9, 0.3, 0.4};

    for (const auto& [harmonic, name] : {std::pair{2, "stress_Y20"},
                                         std::pair{3, "stress_Y22"},
                                         std::pair{4, "stress_Y21"}})
    {
        TestFunction function;
        function.name = name;
        const std::array<double, 3> shift = {geometry.atoms[0].position[0] - frame[0],
                                             geometry.atoms[0].position[1] - frame[1],
                                             geometry.atoms[0].position[2] - frame[2]};
        function.truth = Harmonic(harmonic, shift[0], shift[1], shift[2]);
        function.terms.push_back({1.0, 1.0, geometry.atoms[0].position, frame, harmonic});
        suite.push_back(function);
    }

    {
        TestFunction narrow;
        narrow.name = "displaced_narrow";
        narrow.truth = 1.0;
        narrow.narrow = true;
        const std::array<double, 3> center =
            atomCount >= 2
                ? std::array<double, 3>{
                      0.5 * (geometry.atoms[0].position[0] + geometry.atoms[1].position[0]),
                      0.5 * (geometry.atoms[0].position[1] + geometry.atoms[1].position[1]),
                      0.5 * (geometry.atoms[0].position[2] + geometry.atoms[1].position[2])}
                : std::array<double, 3>{0.0, 0.0, 0.9};
        narrow.terms.push_back({50.0, 1.0, center, center, 0});
        suite.push_back(narrow);
    }

    return suite;
}

double Integral(const excgrid::BlockGrid& grid, const TestFunction& function) {
    double sum = 0.0;

    for (const excgrid::Block& block : grid.Blocks())
    {
        for (std::size_t p = 0; p < block.pointCount; ++p)
        {
            sum += block.weights[p] * Evaluate(function, block.points[p]);
        }
    }

    return sum;
}

// The relative error in the dimensionless normalized-function convention: the
// denominator is the analytic integral, floored at 1 because every term's
// envelope integrates to 1 and the coefficients are O(1).
double RelativeError(double value, double truth) {
    return std::abs(value - truth) / std::max(std::abs(truth), 1.0);
}

// Every atom at one level.
excgrid::Result<excgrid::BlockGrid> BuildAt(const excgrid::Geometry& geometry,
                                            const excgrid::GridLevelDefinition& definition) {
    std::vector<excgrid::AtomGridLevel> assignments;

    for (std::size_t a = 0; a < geometry.atoms.size(); ++a)
    {
        assignments.push_back({a, definition.id});
    }

    const excgrid::GridLevelSet levels{
        std::span<const excgrid::GridLevelDefinition>(&definition, 1), assignments};
    return excgrid::BlockGrid::Create(geometry, excgrid::GridParams{}, levels);
}

std::string Scientific(double value) {
    std::ostringstream text;
    text << std::scientific << std::setprecision(3) << value;
    return text.str();
}

struct BudgetErrors {
    double smooth = 0.0;
    double narrow = 0.0;
};

BudgetErrors WorstErrors(const excgrid::BlockGrid& grid,
                         const std::vector<TestFunction>& suite) {
    BudgetErrors errors;

    for (const TestFunction& function : suite)
    {
        const double error = RelativeError(Integral(grid, function), function.truth);

        if (function.narrow)
        {
            errors.narrow = error;
        }
        else
        {
            errors.smooth = std::max(errors.smooth, error);
        }
    }

    return errors;
}

struct PointWeight {
    std::array<double, 3> position{};
    double weight = 0.0;
};

std::vector<PointWeight> CollectPoints(const excgrid::BlockGrid& grid) {
    std::vector<PointWeight> points;
    points.reserve(grid.TotalPointCount());

    for (const excgrid::Block& block : grid.Blocks())
    {
        for (std::size_t p = 0; p < block.pointCount; ++p)
        {
            points.push_back({block.points[p], block.weights[p]});
        }
    }

    return points;
}

using BucketKey = std::array<long long, 3>;

BucketKey Quantize(const std::array<double, 3>& position) {
    constexpr double kScale = 1e7;
    return {std::llround(position[0] * kScale), std::llround(position[1] * kScale),
            std::llround(position[2] * kScale)};
}

std::map<BucketKey, std::vector<PointWeight>> Bucketize(
    const std::vector<PointWeight>& points) {
    std::map<BucketKey, std::vector<PointWeight>> buckets;

    for (const PointWeight& point : points)
    {
        buckets[Quantize(point.position)].push_back(point);
    }

    return buckets;
}

struct SymmetryStats {
    double worstPosition = 0.0;
    double worstWeightRelative = 0.0;
};

// The pruned grid maps onto itself under every signed-axis operation in
// \p group: same point count, same weights to 1e-14, same positions.
void ExpectPointSetInvariant(const excgrid::Geometry& geometry,
                             const excgrid::GridLevelDefinition& definition,
                             std::span<const std::array<int, 3>> group,
                             SymmetryStats* stats = nullptr) {
    const auto grid = BuildAt(geometry, definition);
    ASSERT_TRUE(grid.has_value());
    const std::vector<PointWeight> points = CollectPoints(*grid);
    const auto original = Bucketize(points);
    double worstPosition = 0.0;
    double worstWeightRelative = 0.0;

    for (const std::array<int, 3>& signs : group)
    {
        SCOPED_TRACE(::testing::Message()
                     << "signs " << signs[0] << ' ' << signs[1] << ' ' << signs[2]);
        std::vector<PointWeight> transformed;
        transformed.reserve(points.size());

        for (const PointWeight& point : points)
        {
            PointWeight moved;
            moved.position = {static_cast<double>(signs[0]) * point.position[0],
                              static_cast<double>(signs[1]) * point.position[1],
                              static_cast<double>(signs[2]) * point.position[2]};
            moved.weight = point.weight;
            transformed.push_back(moved);
        }

        const auto image = Bucketize(transformed);
        EXPECT_EQ(image.size(), original.size());

        std::size_t matched = 0;
        for (const auto& [key, leftBucket] : original)
        {
            const auto found = image.find(key);
            ASSERT_NE(found, image.end())
                << "no image bucket for " << key[0] << ' ' << key[1] << ' ' << key[2];
            const std::vector<PointWeight>& rightBucket = found->second;
            ASSERT_EQ(rightBucket.size(), leftBucket.size());
            std::vector<bool> used(rightBucket.size(), false);

            for (const PointWeight& point : leftBucket)
            {
                std::size_t best = rightBucket.size();
                double bestPosition = 1e9;
                for (std::size_t candidate = 0; candidate < rightBucket.size(); ++candidate)
                {
                    if (used[candidate])
                    {
                        continue;
                    }
                    const PointWeight& other = rightBucket[candidate];
                    const double dx = std::abs(point.position[0] - other.position[0]);
                    const double dy = std::abs(point.position[1] - other.position[1]);
                    const double dz = std::abs(point.position[2] - other.position[2]);
                    const double distance = std::max({dx, dy, dz});
                    if (distance < bestPosition)
                    {
                        bestPosition = distance;
                        best = candidate;
                    }
                }
                ASSERT_LT(best, rightBucket.size())
                    << "unmatched point in bucket " << key[0] << ' ' << key[1] << ' ' << key[2];
                used[best] = true;
                const double weightDifference =
                    std::abs(point.weight - rightBucket[best].weight);
                worstPosition = std::max(worstPosition, bestPosition);
                worstWeightRelative = std::max(
                    worstWeightRelative,
                    weightDifference /
                        std::max({1.0, std::abs(point.weight), std::abs(rightBucket[best].weight)}));
                ++matched;
            }
        }

        EXPECT_EQ(matched, points.size());
    }

    if (stats != nullptr)
    {
        stats->worstPosition = worstPosition;
        stats->worstWeightRelative = worstWeightRelative;
    }
    EXPECT_LE(worstPosition, 1e-11);
    EXPECT_LE(worstWeightRelative, 1e-14);
}

excgrid::Geometry AlignedWaterC2v() {
    excgrid::Geometry geometry;
    geometry.atoms.push_back({8, {0.0, 0.0, 0.0}});
    geometry.atoms.push_back({1, {0.0, 1.437, 0.943}});
    geometry.atoms.push_back({1, {0.0, -1.437, 0.943}});
    return geometry;
}

excgrid::Geometry AlignedEthyleneD2h() {
    excgrid::Geometry geometry;
    geometry.atoms.push_back({6, {1.237, 0.0, 0.0}});
    geometry.atoms.push_back({6, {-1.237, 0.0, 0.0}});
    geometry.atoms.push_back({1, {2.043, 0.987, 0.0}});
    geometry.atoms.push_back({1, {2.043, -0.987, 0.0}});
    geometry.atoms.push_back({1, {-2.043, 0.987, 0.0}});
    geometry.atoms.push_back({1, {-2.043, -0.987, 0.0}});
    return geometry;
}

} // namespace

// The contract: on every fixture, the fine level's worst-case smooth-function
// error does not exceed the legacy level's, and the interstitial probe stays
// within its capped bar (twice the legacy error, never below 5%).
TEST(GridBudgetTest, TheFineLevelNeverRegresses) {
    for (const Fixture& fixture : Fixtures())
    {
        SCOPED_TRACE(fixture.name);
        const std::vector<TestFunction> suite = Suite(fixture.geometry);

        const auto legacy = excgrid::BlockGrid::Create(fixture.geometry);
        ASSERT_TRUE(legacy.has_value());

        const auto fine = BuildAt(fixture.geometry, excgrid::kFineGridLevelDefinition);
        ASSERT_TRUE(fine.has_value());

        double legacySmooth = 0.0;
        double fineSmooth = 0.0;
        double legacyNarrow = 0.0;
        double fineNarrow = 0.0;

        for (const TestFunction& function : suite)
        {
            const double legacyError = RelativeError(Integral(*legacy, function), function.truth);
            const double fineError = RelativeError(Integral(*fine, function), function.truth);

            if (function.narrow)
            {
                legacyNarrow = legacyError;
                fineNarrow = fineError;
                continue;
            }

            legacySmooth = std::max(legacySmooth, legacyError);
            fineSmooth = std::max(fineSmooth, fineError);
        }

        EXPECT_LE(fineSmooth, legacySmooth)
            << "fine worst smooth error " << fineSmooth << " exceeds legacy " << legacySmooth;
        EXPECT_LE(fineNarrow, std::max(2.0 * legacyNarrow, 0.05))
            << "fine interstitial error " << fineNarrow << " exceeds its bar (legacy "
            << legacyNarrow << ")";
    }
}

// The wrong-level control (Â§6.3): the pre-registered interstitial integrand on
// the rotated-water fixture.  The correct assignment meets the control budget
// of 1e-4; both wrong assignments -- the legacy level where the fine level is
// required, and 90 x 350 -- exceed it tenfold.
TEST(GridBudgetTest, AWrongLevelAssignmentIsCaught) {
    const Fixture rotated = Fixtures()[1];
    ASSERT_EQ(rotated.name, "water_rotated");

    const std::vector<TestFunction> suite = Suite(rotated.geometry);
    const TestFunction* control = nullptr;

    for (const TestFunction& function : suite)
    {
        if (function.narrow)
        {
            control = &function;
        }
    }

    ASSERT_NE(control, nullptr);
    constexpr double kControlBudget = 1e-4;

    const auto legacy = excgrid::BlockGrid::Create(rotated.geometry);
    ASSERT_TRUE(legacy.has_value());
    const double legacyError = RelativeError(Integral(*legacy, *control), control->truth);
    EXPECT_GE(legacyError, 10.0 * kControlBudget) << "wrong level (legacy) not caught";

    const excgrid::GridLevelDefinition midAngular{3, 90, 350, "wrong-angular"};
    const auto wrongAngular = BuildAt(rotated.geometry, midAngular);
    ASSERT_TRUE(wrongAngular.has_value());
    const double wrongAngularError =
        RelativeError(Integral(*wrongAngular, *control), control->truth);
    EXPECT_GE(wrongAngularError, 10.0 * kControlBudget) << "wrong angular size not caught";

    const auto fine = BuildAt(rotated.geometry, excgrid::kFineGridLevelDefinition);
    ASSERT_TRUE(fine.has_value());
    const double fineError = RelativeError(Integral(*fine, *control), control->truth);
    EXPECT_LE(fineError, kControlBudget) << "the correct assignment misses its own budget";

    // The control's discrimination, in one number: the wrong assignment's
    // error over the correct one's.
    EXPECT_GE(legacyError / fineError, 10.0);
    EXPECT_GE(wrongAngularError / fineError, 10.0);
}

// ---- version 2: the pruned level -------------------------------------------

// The pre-registered version-2 contract: the pruned level's worst smooth error
// does not exceed fine's on every fixture, its interstitial probe stays within
// the same capped bar form, and benzene keeps at least 30% fewer points.
TEST(GridBudgetTest, ThePrunedLevelMeetsTheVersionTwoContract) {
    bool sawBenzene = false;

    for (const Fixture& fixture : Fixtures())
    {
        SCOPED_TRACE(fixture.name);
        const std::vector<TestFunction> suite = Suite(fixture.geometry);

        const auto fine = BuildAt(fixture.geometry, excgrid::kFineGridLevelDefinition);
        ASSERT_TRUE(fine.has_value());
        const auto pruned = BuildAt(fixture.geometry, excgrid::kFinePrunedGridLevelDefinition);
        ASSERT_TRUE(pruned.has_value());

        const BudgetErrors fineErrors = WorstErrors(*fine, suite);
        const BudgetErrors prunedErrors = WorstErrors(*pruned, suite);

        EXPECT_LE(prunedErrors.smooth, fineErrors.smooth)
            << "pruned worst smooth error " << prunedErrors.smooth << " exceeds fine "
            << fineErrors.smooth;
        EXPECT_LE(prunedErrors.narrow, std::max(2.0 * fineErrors.narrow, 0.05))
            << "pruned interstitial error " << prunedErrors.narrow << " exceeds its bar (fine "
            << fineErrors.narrow << ")";
        EXPECT_LT(prunedErrors.smooth, 1e-3)
            << "pruned worst smooth error " << prunedErrors.smooth;

        if (fixture.name == "benzene")
        {
            sawBenzene = true;
            EXPECT_LE(pruned->TotalPointCount() * 10, fine->TotalPointCount() * 7)
                << "benzene reduction below 30%: pruned " << pruned->TotalPointCount()
                << " vs fine " << fine->TotalPointCount();
            RecordProperty("benzene_pruned_points", std::to_string(pruned->TotalPointCount()));
            RecordProperty("benzene_fine_points", std::to_string(fine->TotalPointCount()));
        }
    }

    EXPECT_TRUE(sawBenzene);
}

// Pre-registered negative control: the over-pruned schedule (the literal
// NWChem-shaped low counts with the valence region at 194) must fail the
// version-2 contract on at least one fixture.
TEST(GridBudgetTest, AnOverPrunedScheduleFailsTheContract) {
    constexpr std::array<excgrid::AngularRegion, 15> kOverPrunedSchedule = {{
        {0.25, 50, excgrid::kPruningRowHydrogenHelium},
        {0.5, 86, excgrid::kPruningRowHydrogenHelium},
        {1.0, 350, excgrid::kPruningRowHydrogenHelium},
        {4.5, 194, excgrid::kPruningRowHydrogenHelium},
        {std::numeric_limits<double>::infinity(), 350, excgrid::kPruningRowHydrogenHelium},
        {0.1667, 50, excgrid::kPruningRowLithiumNeon},
        {0.5, 86, excgrid::kPruningRowLithiumNeon},
        {0.9, 350, excgrid::kPruningRowLithiumNeon},
        {3.5, 194, excgrid::kPruningRowLithiumNeon},
        {std::numeric_limits<double>::infinity(), 350, excgrid::kPruningRowLithiumNeon},
        {0.1, 50, excgrid::kPruningRowHeavier},
        {0.4, 86, excgrid::kPruningRowHeavier},
        {0.8, 350, excgrid::kPruningRowHeavier},
        {2.5, 194, excgrid::kPruningRowHeavier},
        {std::numeric_limits<double>::infinity(), 350, excgrid::kPruningRowHeavier},
    }};
    const excgrid::GridLevelDefinition overPruned{3, 90, 350, "over-pruned",
                                                  kOverPrunedSchedule};

    std::size_t failedFixtures = 0;
    for (const Fixture& fixture : Fixtures())
    {
        SCOPED_TRACE(fixture.name);
        const std::vector<TestFunction> suite = Suite(fixture.geometry);
        const auto fine = BuildAt(fixture.geometry, excgrid::kFineGridLevelDefinition);
        ASSERT_TRUE(fine.has_value());
        const auto over = BuildAt(fixture.geometry, overPruned);
        ASSERT_TRUE(over.has_value());

        const BudgetErrors fineErrors = WorstErrors(*fine, suite);
        const BudgetErrors overErrors = WorstErrors(*over, suite);
        const bool fails = overErrors.smooth > fineErrors.smooth ||
                           overErrors.narrow > std::max(2.0 * fineErrors.narrow, 0.05);
        if (fails)
        {
            ++failedFixtures;
        }
        if (fixture.name == "water")
        {
            EXPECT_GT(overErrors.smooth, fineErrors.smooth)
                << "the over-pruned control is not caught on water";
        }
    }

    EXPECT_EQ(failedFixtures, Fixtures().size());
}

// Rotational invariance: on the rotationally covariant members of the suite
// (the stress functions carry a lab-axis harmonic about a moved frame), the
// pruned grid's water-versus-rotated drift stays within the version-1 bar of
// the legacy grid's drift.
TEST(GridBudgetTest, ThePrunedLevelIsRotationallyInvariant) {
    const std::vector<Fixture> fixtures = Fixtures();
    const Fixture& waterFixture = fixtures[0];
    const Fixture& rotatedFixture = fixtures[1];
    ASSERT_EQ(waterFixture.name, "water");
    ASSERT_EQ(rotatedFixture.name, "water_rotated");

    const auto waterLegacy = excgrid::BlockGrid::Create(waterFixture.geometry);
    ASSERT_TRUE(waterLegacy.has_value());
    const auto rotatedLegacy = excgrid::BlockGrid::Create(rotatedFixture.geometry);
    ASSERT_TRUE(rotatedLegacy.has_value());
    const auto waterPruned =
        BuildAt(waterFixture.geometry, excgrid::kFinePrunedGridLevelDefinition);
    ASSERT_TRUE(waterPruned.has_value());
    const auto rotatedPruned =
        BuildAt(rotatedFixture.geometry, excgrid::kFinePrunedGridLevelDefinition);
    ASSERT_TRUE(rotatedPruned.has_value());

    const std::vector<TestFunction> waterSuite = Suite(waterFixture.geometry);
    const std::vector<TestFunction> rotatedSuite = Suite(rotatedFixture.geometry);
    ASSERT_EQ(waterSuite.size(), rotatedSuite.size());

    double legacySmooth = 0.0;
    double legacyNarrow = 0.0;
    double prunedSmooth = 0.0;
    double prunedNarrow = 0.0;

    for (std::size_t f = 0; f < waterSuite.size(); ++f)
    {
        bool covariant = true;
        for (const Term& term : waterSuite[f].terms)
        {
            if (term.harmonic != 0)
            {
                covariant = false;
            }
        }
        if (!covariant)
        {
            continue;
        }

        const double legacyDrift =
            std::abs(Integral(*waterLegacy, waterSuite[f]) -
                     Integral(*rotatedLegacy, rotatedSuite[f])) /
            std::max(std::abs(waterSuite[f].truth), 1.0);
        const double prunedDrift =
            std::abs(Integral(*waterPruned, waterSuite[f]) -
                     Integral(*rotatedPruned, rotatedSuite[f])) /
            std::max(std::abs(waterSuite[f].truth), 1.0);

        if (waterSuite[f].narrow)
        {
            legacyNarrow = legacyDrift;
            prunedNarrow = prunedDrift;
        }
        else
        {
            legacySmooth = std::max(legacySmooth, legacyDrift);
            prunedSmooth = std::max(prunedSmooth, prunedDrift);
        }
    }

    EXPECT_LE(prunedSmooth, legacySmooth)
        << "pruned rotational drift " << prunedSmooth << " exceeds legacy " << legacySmooth;
    EXPECT_LE(prunedNarrow, std::max(2.0 * legacyNarrow, 0.05))
        << "pruned narrow rotational drift " << prunedNarrow << " exceeds its bar (legacy "
        << legacyNarrow << ")";
    RecordProperty("legacy_smooth_drift", Scientific(legacySmooth));
    RecordProperty("pruned_smooth_drift", Scientific(prunedSmooth));
}

// Point-group symmetry: in the aligned frame every operation is a signed axis
// flip, the Lebedev rules are octahedrally invariant and the schedule depends
// only on Z and r/R_BS, so the pruned point set maps onto itself exactly.
TEST(GridBudgetTest, ThePrunedGridIsInvariantUnderItsPointGroup) {
    constexpr std::array<std::array<int, 3>, 4> kC2v = {{
        {{1, 1, 1}},
        {{-1, 1, 1}},
        {{1, -1, 1}},
        {{-1, -1, 1}},
    }};
    SymmetryStats waterStats;
    ExpectPointSetInvariant(AlignedWaterC2v(), excgrid::kFinePrunedGridLevelDefinition, kC2v,
                            &waterStats);

    constexpr std::array<std::array<int, 3>, 8> kD2h = {{
        {{1, 1, 1}},   {{1, 1, -1}},   {{1, -1, 1}},   {{1, -1, -1}},
        {{-1, 1, 1}},  {{-1, 1, -1}},  {{-1, -1, 1}},  {{-1, -1, -1}},
    }};
    SymmetryStats ethyleneStats;
    ExpectPointSetInvariant(AlignedEthyleneD2h(), excgrid::kFinePrunedGridLevelDefinition, kD2h,
                            &ethyleneStats);

    RecordProperty("water_worst_position", Scientific(waterStats.worstPosition));
    RecordProperty("water_worst_weight_relative", Scientific(waterStats.worstWeightRelative));
    RecordProperty("ethylene_worst_position", Scientific(ethyleneStats.worstPosition));
    RecordProperty("ethylene_worst_weight_relative",
                   Scientific(ethyleneStats.worstWeightRelative));
}
