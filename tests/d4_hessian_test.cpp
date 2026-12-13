// The D4 analytic Hessian against the finite difference of the analytic
// gradient, with the symmetry and the invariance sum rules.
//
// The FD steps are the design's (1e-4 and 2e-4 Bohr); the invariants are
// exact because the energy depends on interatomic distances alone.  The
// charged fixtures carry their charge into both orders, so the charge
// response of the second derivative is exercised, and the heavy atoms
// exercise the effective-nuclear-charge path.

#include "dispersion_fd.hpp"
#include "excgrid/d4.hpp"
#include "fixtures/dispersion_fixtures.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

namespace {

excgrid::Geometry Fixture(const char* name) {
    const std::vector<excgrid::test::DispersionFixture> fixtures =
        excgrid::test::DispersionFixtures();

    for (const excgrid::test::DispersionFixture& fixture : fixtures)
    {
        if (fixture.name == name)
        {
            excgrid::Geometry geometry;

            for (const excgrid::test::FixtureAtom& atom : fixture.atoms)
            {
                geometry.atoms.push_back({atom.atomicNumber, atom.position});
            }

            return geometry;
        }
    }

    return {};
}

struct Case {
    const char* fixture;
    int charge;
};

const Case kCases[] = {
    {"h2o", 0},       {"nh3", 0},      {"benzene", 0}, {"csf", 0},
    {"au2", 0},       {"h3o+", 1},     {"acetate-", -1}, {"ar3_equilateral", 0},
};

excgrid::Geometry Rotated(const excgrid::Geometry& geometry,
                          const std::array<std::array<double, 3>, 3>& rotation) {
    excgrid::Geometry rotated = geometry;

    for (excgrid::Atom& atom : rotated.atoms)
    {
        const std::array<double, 3> original = atom.position;

        for (int i = 0; i < 3; ++i)
        {
            atom.position[i] = rotation[i][0] * original[0] + rotation[i][1] * original[1]
                               + rotation[i][2] * original[2];
        }
    }

    return rotated;
}

} // namespace

TEST(D4HessianTest, TheAnalyticHessianMatchesTheGradientFiniteDifference) {
    // The bar is 1e-11; the ladder runs four steps so the agreement is not one
    // step's coincidence, and every step must clear the same bar.  The bar
    // catches a missing term: before the three-body CN-CN curvature term was
    // added, benzene sat at 2.6e-9 (pbe) and 3.5e-9 (b3lyp) at every step.
    constexpr std::array<double, 4> kSteps = {8e-4, 4e-4, 2e-4, 1e-4};

    for (const Case& item : kCases)
    {
        const excgrid::Geometry geometry = Fixture(item.fixture);
        ASSERT_FALSE(geometry.atoms.empty()) << item.fixture;

        for (const char* functional : {"pbe", "b3lyp"})
        {
            const auto parameters = excgrid::D4Preset(functional);
            ASSERT_TRUE(parameters.has_value()) << functional;

            const double charge = static_cast<double>(item.charge);
            const auto analytic = excgrid::D4Evaluate(
                geometry, *parameters, excgrid::D4Request{2, true, charge});
            ASSERT_TRUE(analytic.has_value()) << item.fixture << " " << functional;

            const std::size_t dimension = 3 * geometry.atoms.size();
            ASSERT_EQ(analytic->hessian.size(), dimension * dimension);

            const auto gradient = [&](const excgrid::Geometry& candidate) {
                const auto value = excgrid::D4Evaluate(
                    candidate, *parameters, excgrid::D4Request{1, true, charge});
                return value.has_value()
                           ? excgrid::Result<excgrid::test::Gradient>(value->gradient)
                           : excgrid::Result<excgrid::test::Gradient>(
                                 std::unexpected(value.error()));
            };

            std::array<double, kSteps.size()> differences{};

            for (std::size_t stepIndex = 0; stepIndex < kSteps.size(); ++stepIndex)
            {
                const auto finite =
                    excgrid::test::GradientHessian(geometry, gradient, kSteps[stepIndex]);
                ASSERT_TRUE(finite.has_value()) << item.fixture << " " << functional;

                for (std::size_t i = 0; i < dimension; ++i)
                {
                    for (std::size_t j = 0; j < dimension; ++j)
                    {
                        differences[stepIndex] =
                            std::max(differences[stepIndex],
                                     std::abs(analytic->hessian[i * dimension + j]
                                              - (*finite)[i * dimension + j]));
                    }
                }
            }

            double asymmetry = 0.0;
            double translation = 0.0;

            for (std::size_t i = 0; i < dimension; ++i)
            {
                for (std::size_t j = 0; j < dimension; ++j)
                {
                    asymmetry = std::max(asymmetry,
                                         std::abs(analytic->hessian[i * dimension + j]
                                                  - analytic->hessian[j * dimension + i]));
                }

                for (std::size_t component = 0; component < 3; ++component)
                {
                    double sum = 0.0;

                    for (std::size_t atom = 0; atom < geometry.atoms.size(); ++atom)
                    {
                        sum += analytic->hessian[i * dimension + 3 * atom + component];
                    }

                    translation = std::max(translation, std::abs(sum));
                }
            }

            std::printf("d4-hessian %-16s %-5s fd %.3e %.3e %.3e %.3e asym %.3e trans %.3e\n",
                        item.fixture, functional, differences[0], differences[1], differences[2],
                        differences[3], asymmetry, translation);

            for (const double difference : differences)
            {
                EXPECT_LT(difference, 1e-11) << item.fixture << " " << functional;
            }
            EXPECT_LT(asymmetry, 1e-12) << item.fixture << " " << functional;
            EXPECT_LT(translation, 1e-12) << item.fixture << " " << functional;

            // Rotation invariance: H of the rotated geometry equals the
            // block-rotated H of the original.
            const double angle = 0.7;
            const double c = std::cos(angle);
            const double s = std::sin(angle);
            const std::array<std::array<double, 3>, 3> rotation{
                std::array<double, 3>{c, -s, 0.0}, std::array<double, 3>{s, c, 0.0},
                std::array<double, 3>{0.0, 0.0, 1.0}};
            const excgrid::Geometry rotated = Rotated(geometry, rotation);
            const auto rotatedResult = excgrid::D4Evaluate(
                rotated, *parameters, excgrid::D4Request{2, true, charge});
            ASSERT_TRUE(rotatedResult.has_value());

            double rotationError = 0.0;

            for (std::size_t a = 0; a < geometry.atoms.size(); ++a)
            {
                for (std::size_t b = 0; b < geometry.atoms.size(); ++b)
                {
                    for (int i = 0; i < 3; ++i)
                    {
                        for (int j = 0; j < 3; ++j)
                        {
                            double transformed = 0.0;

                            for (int k = 0; k < 3; ++k)
                            {
                                for (int l = 0; l < 3; ++l)
                                {
                                    transformed +=
                                        rotation[static_cast<std::size_t>(i)]
                                                [static_cast<std::size_t>(k)]
                                        * analytic->hessian[(3 * a
                                                             + static_cast<std::size_t>(k))
                                                                * dimension
                                                            + 3 * b
                                                                  + static_cast<std::size_t>(l)]
                                        * rotation[static_cast<std::size_t>(j)]
                                                  [static_cast<std::size_t>(l)];
                                }
                            }

                            rotationError = std::max(
                                rotationError,
                                std::abs(rotatedResult
                                             ->hessian[(3 * a + static_cast<std::size_t>(i))
                                                           * dimension
                                                       + 3 * b + static_cast<std::size_t>(j)]
                                         - transformed));
                        }
                    }
                }
            }

            EXPECT_LT(rotationError, 1e-12) << item.fixture << " " << functional;
        }
    }
}

TEST(D4HessianTest, TheTwoBodyChainMatchesItsFiniteDifference) {
    constexpr std::array<double, 4> kSteps = {8e-4, 4e-4, 2e-4, 1e-4};

    for (const char* name : {"h2o", "benzene", "csf", "au2"})
    {
        const excgrid::Geometry geometry = Fixture(name);
        ASSERT_FALSE(geometry.atoms.empty()) << name;

        const auto parameters = excgrid::D4Preset("pbe");
        ASSERT_TRUE(parameters.has_value());

        const auto analytic = excgrid::D4Evaluate(geometry, *parameters,
                                                  excgrid::D4Request{2, false, 0.0});
        ASSERT_TRUE(analytic.has_value()) << name;

        const std::size_t dimension = 3 * geometry.atoms.size();
        ASSERT_EQ(analytic->hessian.size(), dimension * dimension);

        const auto gradient = [&](const excgrid::Geometry& candidate) {
            const auto value = excgrid::D4Evaluate(candidate, *parameters,
                                                   excgrid::D4Request{1, false, 0.0});
            return value.has_value()
                       ? excgrid::Result<excgrid::test::Gradient>(value->gradient)
                       : excgrid::Result<excgrid::test::Gradient>(
                             std::unexpected(value.error()));
        };

        std::array<double, kSteps.size()> differences{};

        for (std::size_t stepIndex = 0; stepIndex < kSteps.size(); ++stepIndex)
        {
            const auto finite =
                excgrid::test::GradientHessian(geometry, gradient, kSteps[stepIndex]);
            ASSERT_TRUE(finite.has_value()) << name;

            for (std::size_t i = 0; i < dimension; ++i)
            {
                for (std::size_t j = 0; j < dimension; ++j)
                {
                    differences[stepIndex] =
                        std::max(differences[stepIndex],
                                 std::abs(analytic->hessian[i * dimension + j]
                                          - (*finite)[i * dimension + j]));
                }
            }
        }

        std::printf("d4-two-body-hessian %-8s fd %.3e %.3e %.3e %.3e\n", name, differences[0],
                    differences[1], differences[2], differences[3]);

        for (const double difference : differences)
        {
            EXPECT_LT(difference, 1e-8) << name;
        }
    }
}

TEST(D4HessianTest, TheThreeBodyTermCarriesItsOwnCurvature) {
    const excgrid::Geometry geometry = Fixture("ar3_equilateral");
    ASSERT_FALSE(geometry.atoms.empty());

    const auto parameters = excgrid::D4Preset("pbe");
    ASSERT_TRUE(parameters.has_value());

    const auto total = excgrid::D4Evaluate(geometry, *parameters,
                                           excgrid::D4Request{2, true, 0.0});
    const auto twoBody = excgrid::D4Evaluate(geometry, *parameters,
                                             excgrid::D4Request{2, false, 0.0});
    ASSERT_TRUE(total.has_value());
    ASSERT_TRUE(twoBody.has_value());

    // The three-body term is a curvature of the same order as the two-body
    // term on the argon trimer, so its removal moves the Hessian measurably.
    double difference = 0.0;

    for (std::size_t i = 0; i < total->hessian.size(); ++i)
    {
        difference = std::max(difference, std::abs(total->hessian[i] - twoBody->hessian[i]));
    }

    EXPECT_GT(difference, 1e-10);
}
