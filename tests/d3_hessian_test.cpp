// The D3 analytic Hessian against the finite difference of the analytic
// gradient, with the symmetry and the invariance sum rules.
//
// Both damping forms are covered.  The FD steps are the design's
// (1e-4 and 2e-4 Bohr); the invariants are exact because the energy depends on
// interatomic distances alone.

#include "dispersion_fd.hpp"
#include "excgrid/dispersion.hpp"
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

TEST(D3HessianTest, TheAnalyticHessianMatchesTheGradientFiniteDifference) {
    constexpr double kStep = 1e-4;

    struct Case {
        const char* fixture;
        excgrid::D3Damping damping;
    };

    for (const char* fixture : {"h2o", "nh3", "benzene", "csf"})
    {
        for (const Case& item : {Case{fixture, excgrid::D3Damping::kZero},
                                 Case{fixture, excgrid::D3Damping::kBeckeJohnson}})
        {
            for (const char* functional : {"pbe", "b3lyp"})
            {
                const excgrid::Geometry geometry = Fixture(item.fixture);
                ASSERT_FALSE(geometry.atoms.empty()) << item.fixture;

                const auto parameters = excgrid::D3Preset(functional, item.damping);
                ASSERT_TRUE(parameters.has_value()) << functional;

                const auto analytic = excgrid::D3Evaluate(
                    geometry, *parameters, item.damping, excgrid::D3Request{2});
                ASSERT_TRUE(analytic.has_value()) << item.fixture << " " << functional;

                const std::size_t dimension = 3 * geometry.atoms.size();
                ASSERT_EQ(analytic->hessian.size(), dimension * dimension);

                const auto gradient = [&](const excgrid::Geometry& candidate) {
                    const auto value = excgrid::D3Evaluate(candidate, *parameters, item.damping,
                                                           excgrid::D3Request{0});
                    return value.has_value()
                               ? excgrid::Result<excgrid::test::Gradient>(value->gradient)
                               : excgrid::Result<excgrid::test::Gradient>(
                                     std::unexpected(value.error()));
                };

                const auto finite = excgrid::test::GradientHessian(geometry, gradient, kStep);
                ASSERT_TRUE(finite.has_value()) << item.fixture << " " << functional;

                double difference = 0.0;
                double asymmetry = 0.0;
                double worstRow = 0.0;

                for (std::size_t i = 0; i < dimension; ++i)
                {
                    for (std::size_t j = 0; j < dimension; ++j)
                    {
                        difference = std::max(difference,
                                              std::abs(analytic->hessian[i * dimension + j]
                                                       - (*finite)[i * dimension + j]));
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

                        worstRow = std::max(worstRow, std::abs(sum));
                    }
                }

                std::printf("d3-hessian %-8s %-5s %-4s fd %.3e asym %.3e trans %.3e\n",
                            item.fixture, functional,
                            item.damping == excgrid::D3Damping::kZero ? "zero" : "bj",
                            difference, asymmetry, worstRow);

                EXPECT_LT(difference, 1e-8) << item.fixture << " " << functional;
                EXPECT_LT(asymmetry, 1e-12) << item.fixture << " " << functional;
                EXPECT_LT(worstRow, 1e-12) << item.fixture << " " << functional;

                // Rotation invariance: H of the rotated geometry equals the
                // block-rotated H of the original.
                const double angle = 0.7;
                const double c = std::cos(angle);
                const double s = std::sin(angle);
                const std::array<std::array<double, 3>, 3> rotation{
                    std::array<double, 3>{c, -s, 0.0}, std::array<double, 3>{s, c, 0.0},
                    std::array<double, 3>{0.0, 0.0, 1.0}};
                const excgrid::Geometry rotated = Rotated(geometry, rotation);
                const auto rotatedResult = excgrid::D3Evaluate(
                    rotated, *parameters, item.damping, excgrid::D3Request{2});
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
                                        transformed += rotation[static_cast<std::size_t>(i)]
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

                                rotationError =
                                    std::max(rotationError,
                                             std::abs(rotatedResult
                                                          ->hessian[(3 * a + static_cast<std::size_t>(i))
                                                                        * dimension
                                                                    + 3 * b
                                                                          + static_cast<std::size_t>(j)]
                                                      - transformed));
                            }
                        }
                    }
                }

                EXPECT_LT(rotationError, 1e-12) << item.fixture << " " << functional;
            }
        }
    }
}
