// The grid budget probe: quadrature consistency between the legacy level and
// candidate finer levels, over a fixed functional-independent integrand suite.
//
// Every suite member has an exact integral: a normalized Gaussian integrates
// to its coefficient, and a Gaussian envelope multiplied by a harmonic
// polynomial about a frame F integrates to the harmonic evaluated at the
// Gaussian's centre minus F (the mean-value property of harmonic functions).
// The probe therefore reports both the change against level 1, Delta_L[f] =
// |I_L - I_1|, and each grid's error against the analytic truth.
//
// Modes:
//   (default)   the protocol scan on water: Delta against level 1 at the
//               initial max(1e-12, 1e-8 |I_1|) target.
//   --matrix    every fixture x candidate, with truth errors and the count of
//               functions a candidate integrates worse than level 1.
//   --diagnose [radial]  one candidate function by function against the
//               legacy level and against a finer reference grid.
//
// The suite's exponents, coefficients and harmonics are fixed in this source
// and were not chosen after seeing an error; the record copies them verbatim.

#include "excgrid/grid.hpp"
#include "excgrid/grid_level.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <numbers>
#include <string_view>
#include <vector>

namespace {

constexpr std::size_t kMaxName = 64;

// ---- fixtures --------------------------------------------------------------

struct Fixture {
    const char* name;
    excgrid::Geometry geometry;
};

// Angstrom to Bohr; fixture bond lengths below are quoted in Angstrom.
constexpr double kAngstromToBohr = 1.8897261246257702;

std::array<double, 3> Rotate(const std::array<double, 3>& p) {
    // Rx(35 degrees), then Rz(50 degrees): no axis aligned with a grid axis.
    constexpr double alpha = 35.0 * std::numbers::pi / 180.0;
    constexpr double beta = 50.0 * std::numbers::pi / 180.0;
    const double y = p[1] * std::cos(alpha) - p[2] * std::sin(alpha);
    const double z = p[1] * std::sin(alpha) + p[2] * std::cos(alpha);
    return {
        p[0] * std::cos(beta) - y * std::sin(beta), p[0] * std::sin(beta) + y * std::cos(beta), z};
}

void AddAtom(excgrid::Geometry& geometry, int z, std::array<double, 3> position) {
    geometry.atoms.push_back({z, position});
}

std::vector<Fixture> Fixtures() {
    std::vector<Fixture> fixtures;

    {
        Fixture water;
        water.name = "water";
        AddAtom(water.geometry, 8, {0.0, 0.0, 0.0});
        AddAtom(water.geometry, 1, {0.0, 0.0, 1.8});
        AddAtom(water.geometry, 1, {1.7, 0.0, -0.5});
        fixtures.push_back(water);
    }

    {
        Fixture rotated;
        rotated.name = "water_rotated";
        AddAtom(rotated.geometry, 8, Rotate({0.0, 0.0, 0.0}));
        AddAtom(rotated.geometry, 1, Rotate({0.0, 0.0, 1.8}));
        AddAtom(rotated.geometry, 1, Rotate({1.7, 0.0, -0.5}));
        fixtures.push_back(rotated);
    }

    {
        Fixture ammonia;
        ammonia.name = "ammonia";
        AddAtom(ammonia.geometry, 7, {0.0, 0.0, 0.0});
        // N-H 1.012 Angstrom.
        constexpr double s = 1.012 * kAngstromToBohr / 1.7320508075688772;
        AddAtom(ammonia.geometry, 1, {s, s, s});
        AddAtom(ammonia.geometry, 1, {s, -s, -s});
        AddAtom(ammonia.geometry, 1, {-s, s, -s});
        fixtures.push_back(ammonia);
    }

    {
        Fixture methane;
        methane.name = "methane";
        AddAtom(methane.geometry, 6, {0.0, 0.0, 0.0});
        // C-H 1.087 Angstrom.
        constexpr double s = 1.087 * kAngstromToBohr / 1.7320508075688772;
        AddAtom(methane.geometry, 1, {s, s, s});
        AddAtom(methane.geometry, 1, {s, -s, -s});
        AddAtom(methane.geometry, 1, {-s, s, -s});
        AddAtom(methane.geometry, 1, {-s, -s, s});
        fixtures.push_back(methane);
    }

    {
        Fixture benzene;
        benzene.name = "benzene";
        // C-C 1.39 Angstrom (the ring circumradius equals the side), C-H 1.09 Angstrom.
        constexpr double rC = 1.39 * kAngstromToBohr;
        constexpr double rH = rC + 1.09 * kAngstromToBohr;
        constexpr double pi = std::numbers::pi;

        for (int k = 0; k < 6; ++k)
        {
            const double angle = pi * static_cast<double>(k) / 3.0;
            AddAtom(benzene.geometry, 6, {rC * std::cos(angle), rC * std::sin(angle), 0.0});
        }

        for (int k = 0; k < 6; ++k)
        {
            const double angle = pi * static_cast<double>(k) / 3.0;
            AddAtom(benzene.geometry, 1, {rH * std::cos(angle), rH * std::sin(angle), 0.0});
        }

        fixtures.push_back(benzene);
    }

    {
        Fixture palladium;
        palladium.name = "palladium";
        AddAtom(palladium.geometry, 46, {0.0, 0.0, 0.0});
        fixtures.push_back(palladium);
    }

    return fixtures;
}

// ---- the integrand suite ---------------------------------------------------

// One normalized Gaussian term, optionally weighted by a real harmonic about
// a separate frame: 0 none, 2 = 3 z'^2 - r'^2, 3 = x'^2 - y'^2, 4 = x' z'.
// The harmonic frame is not the Gaussian's centre on purpose: a harmonic about
// the Gaussian's own centre integrates to zero, and a consistency budget for a
// zero integral measures only noise.
struct Term {
    double zeta = 1.0;
    double coefficient = 1.0;
    std::array<double, 3> center{};
    std::array<double, 3> frame{};
    int harmonic = 0;
};

struct TestFunction {
    char name[kMaxName] = {};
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
            shape = Harmonic(term.harmonic,
                             point[0] - term.frame[0],
                             point[1] - term.frame[1],
                             point[2] - term.frame[2]);
        }

        value += term.coefficient * envelope * shape;
    }

    return value;
}

const char* ElementSymbol(int atomicNumber) {
    switch (atomicNumber)
    {
    case 1:
        return "H";
    case 6:
        return "C";
    case 7:
        return "N";
    case 8:
        return "O";
    case 46:
        return "Pd";
    default:
        return "X";
    }
}

// The fixed suite, built for any fixture: three Gaussians per atom (diffuse,
// valence-like, tight), two heteronuclear mixtures (positive and sign
// changing), three real-harmonic stress functions on the first atom about the
// last atom's frame, and one narrow Gaussian displaced between the atoms.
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
            std::snprintf(function.name,
                          kMaxName,
                          "%s%zu_%s",
                          ElementSymbol(geometry.atoms[a].atomicNumber),
                          a,
                          kZetaNames[z]);
            function.truth = 1.0;
            function.terms.push_back(
                {kZetas[z], 1.0, geometry.atoms[a].position, geometry.atoms[a].position, 0});
            suite.push_back(function);
        }
    }

    if (atomCount >= 2)
    {
        TestFunction positive;
        std::snprintf(positive.name, kMaxName, "mixture_positive");
        positive.truth = 1.0;
        positive.terms.push_back(
            {10.0, 0.7, geometry.atoms[0].position, geometry.atoms[0].position, 0});
        positive.terms.push_back(
            {0.1, 0.3, geometry.atoms[1].position, geometry.atoms[1].position, 0});
        suite.push_back(positive);

        TestFunction signedMixture;
        std::snprintf(signedMixture.name, kMaxName, "mixture_signed");
        signedMixture.truth = 0.6;
        signedMixture.terms.push_back(
            {1.0, 0.8, geometry.atoms[0].position, geometry.atoms[0].position, 0});
        signedMixture.terms.push_back({1.0,
                                       -0.2,
                                       geometry.atoms[atomCount - 1].position,
                                       geometry.atoms[atomCount - 1].position,
                                       0});
        suite.push_back(signedMixture);
    }

    // The harmonic frame is the last atom for multi-atom fixtures and a fixed
    // off-axis point for a single atom; in both cases the stress integrals
    // carry a non-zero constant term.
    const std::array<double, 3> frame = atomCount >= 2 ? geometry.atoms[atomCount - 1].position
                                                       : std::array<double, 3>{0.9, 0.3, 0.4};

    for (const auto& [harmonic, name] :
         {std::pair{2, "stress_Y20"}, std::pair{3, "stress_Y22"}, std::pair{4, "stress_Y21"}})
    {
        TestFunction function;
        std::snprintf(function.name, kMaxName, "%s", name);
        const std::array<double, 3> shift = {geometry.atoms[0].position[0] - frame[0],
                                             geometry.atoms[0].position[1] - frame[1],
                                             geometry.atoms[0].position[2] - frame[2]};
        function.truth = Harmonic(harmonic, shift[0], shift[1], shift[2]);
        function.terms.push_back({1.0, 1.0, geometry.atoms[0].position, frame, harmonic});
        suite.push_back(function);
    }

    {
        TestFunction narrow;
        std::snprintf(narrow.name, kMaxName, "displaced_narrow");
        narrow.truth = 1.0;
        narrow.narrow = true;
        const std::array<double, 3> center =
            atomCount >= 2 ? std::array<double, 3>{0.5 * (geometry.atoms[0].position[0] +
                                                          geometry.atoms[1].position[0]),
                                                   0.5 * (geometry.atoms[0].position[1] +
                                                          geometry.atoms[1].position[1]),
                                                   0.5 * (geometry.atoms[0].position[2] +
                                                          geometry.atoms[1].position[2])}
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
// envelope integrates to 1 and the coefficients are O(1) - a function whose
// exact integral vanishes is then measured absolutely.
double RelativeError(double value, double truth) {
    return std::abs(value - truth) / std::max(std::abs(truth), 1.0);
}

struct Candidate {
    std::size_t radial;
    std::size_t angular;
};

constexpr std::array<Candidate, 10> kCandidates = {{
    {75u, 350u},
    {75u, 434u},
    {90u, 350u},
    {90u, 434u},
    {100u, 350u},
    {100u, 434u},
    {110u, 350u},
    {110u, 434u},
    {120u, 350u},
    {120u, 434u},
}};

excgrid::GridLevelSet AllAt(const excgrid::GridLevelDefinition& definition,
                            const excgrid::Geometry& geometry,
                            std::vector<excgrid::AtomGridLevel>& assignments) {
    assignments.clear();

    for (std::size_t a = 0; a < geometry.atoms.size(); ++a)
    {
        assignments.push_back({a, definition.id});
    }

    return {std::span<const excgrid::GridLevelDefinition>(&definition, 1), assignments};
}

} // namespace

int main(int argc, char** argv) {
    const std::string_view mode = argc > 1 ? std::string_view(argv[1]) : std::string_view{};
    const std::vector<Fixture> fixtures = Fixtures();

    if (mode == "--matrix")
    {
        // Fixture by fixture: the level-1 truth error, then every candidate's
        // truth error, its change against level 1, and how many smooth
        // functions it integrates worse than level 1 does.
        for (const Fixture& fixture : fixtures)
        {
            const excgrid::Geometry& geometry = fixture.geometry;
            const std::vector<TestFunction> suite = Suite(geometry);
            const auto legacy = excgrid::BlockGrid::Create(geometry);

            if (!legacy)
            {
                std::printf("%s: legacy grid refused\n", fixture.name);
                continue;
            }

            std::vector<double> reference(suite.size());
            std::vector<double> legacyError(suite.size());

            for (std::size_t i = 0; i < suite.size(); ++i)
            {
                reference[i] = Integral(*legacy, suite[i]);
                legacyError[i] = RelativeError(reference[i], suite[i].truth);
            }

            double legacySmooth = 0.0;
            std::size_t legacySmoothAt = 0;
            double legacyNarrow = 0.0;

            for (std::size_t i = 0; i < suite.size(); ++i)
            {
                if (suite[i].narrow)
                {
                    legacyNarrow = legacyError[i];
                } else if (legacyError[i] > legacySmooth)
                {
                    legacySmooth = legacyError[i];
                    legacySmoothAt = i;
                }
            }

            std::printf("\n=== %s (%zu atoms, %zu functions; level 1: %zu points)\n",
                        fixture.name,
                        geometry.atoms.size(),
                        suite.size(),
                        legacy->TotalPointCount());
            std::printf("level 1 truth error: smooth %.3e (%s), narrow %.3e\n",
                        legacySmooth,
                        suite[legacySmoothAt].name,
                        legacyNarrow);
            std::printf("%9s %9s %12s %20s %12s %12s %12s %8s\n",
                        "candidate",
                        "points",
                        "smoothErr",
                        "worst",
                        "narrowErr",
                        "moveRel",
                        "moveAbs",
                        "worse");

            for (const Candidate& candidate : kCandidates)
            {
                excgrid::GridLevelDefinition definition{
                    excgrid::GridLevelId{2}, candidate.radial, candidate.angular, "candidate"};
                std::vector<excgrid::AtomGridLevel> assignments;
                const excgrid::GridLevelSet levels = AllAt(definition, geometry, assignments);
                const auto grid =
                    excgrid::BlockGrid::Create(geometry, excgrid::GridParams{}, levels);

                if (!grid)
                {
                    std::printf("%4zux%-4zu refused\n", candidate.radial, candidate.angular);
                    continue;
                }

                double smooth = 0.0;
                std::size_t smoothAt = 0;
                double narrow = 0.0;
                double move = 0.0;
                double moveAbs = 0.0;
                std::size_t worse = 0;
                std::size_t smoothCount = 0;

                for (std::size_t i = 0; i < suite.size(); ++i)
                {
                    const double current = Integral(*grid, suite[i]);
                    const double error = RelativeError(current, suite[i].truth);

                    // Movement is measured over every function, the interstitial
                    // probe included: the contract reports what an upgrade moves.
                    move = std::max(move, RelativeError(current, reference[i]));
                    moveAbs = std::max(moveAbs, std::abs(current - reference[i]));

                    if (suite[i].narrow)
                    {
                        narrow = error;
                        continue;
                    }

                    ++smoothCount;

                    if (error > smooth)
                    {
                        smooth = error;
                        smoothAt = i;
                    }

                    if (error > legacyError[i])
                    {
                        ++worse;
                    }
                }

                std::printf("%4zux%-4zu %9zu %12.3e %20s %12.3e %12.3e %12.3e %5zu/%-2zu\n",
                            candidate.radial,
                            candidate.angular,
                            grid->TotalPointCount(),
                            smooth,
                            suite[smoothAt].name,
                            narrow,
                            move,
                            moveAbs,
                            worse,
                            smoothCount);
            }

            // The mixed case: atom 0 at the fine level, every other atom at
            // the legacy level -- the shape qcx's block-0 decision produces.
            {
                std::vector<excgrid::AtomGridLevel> mixed;
                mixed.push_back({0, excgrid::kFineGridLevelDefinition.id});

                for (std::size_t a = 1; a < geometry.atoms.size(); ++a)
                {
                    mixed.push_back({a, excgrid::kLegacyGridLevel});
                }

                const excgrid::GridLevelSet mixedLevels{
                    std::span<const excgrid::GridLevelDefinition>(
                        &excgrid::kFineGridLevelDefinition, 1),
                    mixed};
                const auto grid =
                    excgrid::BlockGrid::Create(geometry, excgrid::GridParams{}, mixedLevels);

                if (grid)
                {
                    double move = 0.0;
                    double moveAbs = 0.0;

                    for (std::size_t i = 0; i < suite.size(); ++i)
                    {
                        const double current = Integral(*grid, suite[i]);
                        move = std::max(move, RelativeError(current, reference[i]));
                        moveAbs = std::max(moveAbs, std::abs(current - reference[i]));
                    }

                    std::printf("mixed (atom 0 fine): %zu points, moveRel %.3e, moveAbs %.3e\n",
                                grid->TotalPointCount(),
                                move,
                                moveAbs);
                    std::printf("  atom-wise retained:");
                    for (const excgrid::AtomGridRecord& atom : grid->BuildRecord().atoms)
                    {
                        std::printf(" %zu", atom.retainedPoints);
                    }
                    std::printf("\n");
                }
            }
        }

        return 0;
    }

    if (mode == "--pruned")
    {
        // The version-2 measurement: fine-pruned against fine on every fixture,
        // plus the over-pruned control (the valence region at 194).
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
        excgrid::GridLevelDefinition overPruned{3, 90, 350, "over-pruned", kOverPrunedSchedule};

        std::printf("%-14s %10s %10s %10s %8s %12s %12s %12s %12s %10s\n",
                    "fixture",
                    "legacy",
                    "fine",
                    "pruned",
                    "reduct%",
                    "fineSmooth",
                    "prunedSmooth",
                    "fineNarrow",
                    "prunedNarrow",
                    "worseFine");

        for (const Fixture& fixture : fixtures)
        {
            const excgrid::Geometry& geometry = fixture.geometry;
            const std::vector<TestFunction> suite = Suite(geometry);
            const auto legacy = excgrid::BlockGrid::Create(geometry);
            std::vector<excgrid::AtomGridLevel> assignments;
            const auto fine = excgrid::BlockGrid::Create(
                geometry,
                excgrid::GridParams{},
                AllAt(excgrid::kFineGridLevelDefinition, geometry, assignments));
            const excgrid::GridLevelDefinition prunedDefinition =
                excgrid::kFinePrunedGridLevelDefinition;
            std::vector<excgrid::AtomGridLevel> prunedAssignments;
            const auto pruned =
                excgrid::BlockGrid::Create(geometry,
                                           excgrid::GridParams{},
                                           AllAt(prunedDefinition, geometry, prunedAssignments));

            if (!legacy || !fine || !pruned)
            {
                std::printf("%-14s refused\n", fixture.name);
                continue;
            }

            double fineSmooth = 0.0, prunedSmooth = 0.0, fineNarrow = 0.0, prunedNarrow = 0.0;
            std::size_t worse = 0;
            const char* worstPrunedName = "";

            for (const TestFunction& function : suite)
            {
                const double fineError = RelativeError(Integral(*fine, function), function.truth);
                const double prunedError =
                    RelativeError(Integral(*pruned, function), function.truth);

                if (function.narrow)
                {
                    fineNarrow = fineError;
                    prunedNarrow = prunedError;
                    continue;
                }

                fineSmooth = std::max(fineSmooth, fineError);
                if (prunedError > prunedSmooth)
                {
                    prunedSmooth = prunedError;
                    worstPrunedName = function.name;
                }
                if (prunedError > fineError)
                {
                    ++worse;
                }
            }

            const double reduction =
                100.0 * (1.0 - static_cast<double>(pruned->TotalPointCount()) /
                                   static_cast<double>(fine->TotalPointCount()));
            std::printf("%-14s %10zu %10zu %10zu %8.1f %17.12e %17.12e %12.6e %12.6e %10zu %s\n",
                        fixture.name,
                        legacy->TotalPointCount(),
                        fine->TotalPointCount(),
                        pruned->TotalPointCount(),
                        reduction,
                        fineSmooth,
                        prunedSmooth,
                        fineNarrow,
                        prunedNarrow,
                        worse,
                        worstPrunedName);

            std::vector<excgrid::AtomGridLevel> overAssignments;
            const auto over = excgrid::BlockGrid::Create(
                geometry, excgrid::GridParams{}, AllAt(overPruned, geometry, overAssignments));

            if (over)
            {
                double overSmooth = 0.0, overNarrow = 0.0;
                std::size_t overWorse = 0;

                for (const TestFunction& function : suite)
                {
                    const double error = RelativeError(Integral(*over, function), function.truth);
                    if (function.narrow)
                    {
                        overNarrow = error;
                    } else
                    {
                        overSmooth = std::max(overSmooth, error);
                    }
                }

                std::printf("  over-pruned (valence 194): %zu points, smooth %.3e, narrow %.3e\n",
                            over->TotalPointCount(),
                            overSmooth,
                            overNarrow);
            }
        }

        // Rotational invariance: the same suite on water and on rigidly rotated
        // water, compared index by index (the functions rotate with the geometry).
        const auto drift = [&](const excgrid::GridLevelDefinition& definition, const char* name) {
            std::vector<excgrid::AtomGridLevel> waterAssignments;
            std::vector<excgrid::AtomGridLevel> rotatedAssignments;
            const auto waterGrid =
                definition.id == excgrid::kLegacyGridLevel
                    ? excgrid::BlockGrid::Create(fixtures[0].geometry)
                    : excgrid::BlockGrid::Create(
                          fixtures[0].geometry,
                          excgrid::GridParams{},
                          AllAt(definition, fixtures[0].geometry, waterAssignments));
            const auto rotatedGrid =
                definition.id == excgrid::kLegacyGridLevel
                    ? excgrid::BlockGrid::Create(fixtures[1].geometry)
                    : excgrid::BlockGrid::Create(
                          fixtures[1].geometry,
                          excgrid::GridParams{},
                          AllAt(definition, fixtures[1].geometry, rotatedAssignments));

            if (!waterGrid || !rotatedGrid)
            {
                std::printf("rotation drift %-8s refused\n", name);
                return;
            }

            const std::vector<TestFunction> waterSuite = Suite(fixtures[0].geometry);
            const std::vector<TestFunction> rotatedSuite = Suite(fixtures[1].geometry);
            double smooth = 0.0;
            double narrow = 0.0;

            for (std::size_t f = 0; f < waterSuite.size(); ++f)
            {
                // The suite's stress functions carry a lab-axis harmonic about
                // a moved frame, so they are not rotationally covariant.  The
                // drift uses the functions whose terms all rotate with the
                // geometry.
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
                const double left = Integral(*waterGrid, waterSuite[f]);
                const double right = Integral(*rotatedGrid, rotatedSuite[f]);
                const double difference =
                    std::abs(left - right) / std::max(std::abs(waterSuite[f].truth), 1.0);

                if (waterSuite[f].narrow)
                {
                    narrow = difference;
                } else
                {
                    smooth = std::max(smooth, difference);
                }
            }

            std::printf("rotation drift %-8s smooth %.6e narrow %.6e\n", name, smooth, narrow);
        };

        drift(excgrid::kLegacyGridLevelDefinition, "legacy");
        drift(excgrid::kFineGridLevelDefinition, "fine");
        drift(excgrid::kFinePrunedGridLevelDefinition, "pruned");

        return 0;
    }

    // Both remaining modes run on water.
    const excgrid::Geometry& geometry = fixtures.front().geometry;
    const std::vector<TestFunction> suite = Suite(geometry);
    const auto legacy = excgrid::BlockGrid::Create(geometry);

    if (!legacy)
    {
        std::printf("legacy grid failed\n");
        return 1;
    }

    std::vector<double> reference(suite.size());

    for (std::size_t i = 0; i < suite.size(); ++i)
    {
        reference[i] = Integral(*legacy, suite[i]);
    }

    if (mode == "--diagnose")
    {
        const std::size_t fineRadial =
            argc > 2 ? static_cast<std::size_t>(std::strtoul(argv[2], nullptr, 10)) : 200;
        // One candidate function by function against the legacy level and a
        // finer grid, so the record can cite where a delta sits.
        excgrid::GridLevelDefinition fineDefinition{
            excgrid::GridLevelId{3}, fineRadial, 434, "fine"};
        std::vector<excgrid::AtomGridLevel> fineAssignments;
        const excgrid::GridLevelSet fineLevels = AllAt(fineDefinition, geometry, fineAssignments);
        const auto fine = excgrid::BlockGrid::Create(geometry, excgrid::GridParams{}, fineLevels);

        if (!fine)
        {
            std::printf("fine reference grid failed\n");
            return 1;
        }

        excgrid::GridLevelDefinition candidate{excgrid::GridLevelId{2}, 90, 350, "candidate"};
        std::vector<excgrid::AtomGridLevel> assignments;
        const excgrid::GridLevelSet candidateLevels = AllAt(candidate, geometry, assignments);
        const auto grid =
            excgrid::BlockGrid::Create(geometry, excgrid::GridParams{}, candidateLevels);

        if (!grid)
        {
            std::printf("candidate grid failed\n");
            return 1;
        }

        std::printf("\ndiagnostic: candidate 90 x 350, reference fine %zu x 434\n", fineRadial);
        std::printf("%-18s %12s %12s %12s %12s %12s %12s\n",
                    "function",
                    "I_1",
                    "I_2",
                    "I_fine",
                    "|I_2-I_1|",
                    "target",
                    "|I_1-I_fine|");

        for (std::size_t i = 0; i < suite.size(); ++i)
        {
            const double candidateValue = Integral(*grid, suite[i]);
            const double fineValue = Integral(*fine, suite[i]);
            const double delta = std::abs(candidateValue - reference[i]);
            const double target = std::max(1e-12, 1e-8 * std::abs(reference[i]));
            std::printf("%-18s %12.5e %12.5e %12.5e %12.3e %12.3e %12.3e\n",
                        suite[i].name,
                        reference[i],
                        candidateValue,
                        fineValue,
                        delta,
                        target,
                        std::abs(reference[i] - fineValue));
        }

        return 0;
    }

    // The protocol scan: Delta against level 1 at the initial target.
    std::printf("excgrid grid budget probe (fixed integrand suite, %zu functions)\n", suite.size());
    std::printf("legacy level 1: %zu points\n", legacy->TotalPointCount());
    std::printf("%6s %8s %10s %14s %22s %6s\n",
                "radial",
                "angular",
                "points",
                "worst delta",
                "worst function",
                "pass");

    for (const Candidate& candidate : kCandidates)
    {
        excgrid::GridLevelDefinition definition{
            excgrid::GridLevelId{2}, candidate.radial, candidate.angular, "candidate"};
        std::vector<excgrid::AtomGridLevel> assignments;
        const excgrid::GridLevelSet levels = AllAt(definition, geometry, assignments);
        const auto grid = excgrid::BlockGrid::Create(geometry, excgrid::GridParams{}, levels);

        if (!grid)
        {
            std::printf("candidate %zu x %zu refused\n", candidate.radial, candidate.angular);
            continue;
        }

        double worst = 0.0;
        const char* worstName = "";
        bool pass = true;

        for (std::size_t i = 0; i < suite.size(); ++i)
        {
            const double current = Integral(*grid, suite[i]);
            const double delta = std::abs(current - reference[i]);
            const double target = std::max(1e-12, 1e-8 * std::abs(reference[i]));
            const double ratio = delta / target;

            if (ratio > worst)
            {
                worst = ratio;
                worstName = suite[i].name;
            }

            pass = pass && ratio <= 1.0;
        }

        std::printf("%6zu %8zu %10zu %14.3e %22s %6s\n",
                    candidate.radial,
                    candidate.angular,
                    grid->TotalPointCount(),
                    worst,
                    worstName,
                    pass ? "yes" : "no");
    }

    return 0;
}
