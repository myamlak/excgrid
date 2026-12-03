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

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <numbers>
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

// The wrong-level control (§6.3): the pre-registered interstitial integrand on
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
