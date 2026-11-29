// The analytic D4 gradient against the finite difference of the D4 energy.
//
// The reference is the Richardson central difference of D4Evaluate's energy,
// with the design's steps (1e-4 and 2e-4 Bohr). The analytic gradient is the
// charge-relaxed derivative: every geometry dependence of the two-body and
// three-body coefficients is differentiated, through the weight CN, the EEQ CN
// and the charges. The frozen-charge tier is kept beside it as the broken case:
// it is not this derivative, and the test says so.

#include "dispersion_fd.hpp"
#include "fixtures/dispersion_fixtures.hpp"

#include "excgrid/d4.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstring>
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
    {"h2o", 0},
    {"nh3", 0},
    {"ch4", 0},
    {"benzene", 0},
    {"c2h6", 0},
    {"ar3_equilateral", 0},
    {"ar3_linear", 0},
    {"csf", 0},
    {"au2", 0},
    {"h3o+", 1},
    {"acetate-", -1},
};

} // namespace

TEST(D4GradientTest, TheAnalyticGradientMatchesTheEnergyFiniteDifference) {
    // The design's steps; the second is twice the first.
    constexpr double kStep = 1e-4;

    for (const Case& item : kCases)
    {
        const excgrid::Geometry geometry = Fixture(item.fixture);
        ASSERT_FALSE(geometry.atoms.empty()) << item.fixture;

        for (const char* functional : {"pbe", "b3lyp"})
        {
            const auto parameters = excgrid::D4Preset(functional);
            ASSERT_TRUE(parameters.has_value()) << functional;

            const excgrid::D4Request analyticRequest{
                1, true, static_cast<double>(item.charge)};
            const excgrid::D4Request energyRequest{
                0, true, static_cast<double>(item.charge)};

            const auto analytic = excgrid::D4Evaluate(geometry, *parameters, analyticRequest);
            ASSERT_TRUE(analytic.has_value()) << item.fixture << " " << functional;

            const auto energy = [&](const excgrid::Geometry& candidate) {
                const auto value = excgrid::D4Evaluate(candidate, *parameters, energyRequest);
                return value.has_value() ? excgrid::Result<double>(value->energy)
                                         : excgrid::Result<double>(
                                               std::unexpected(value.error()));
            };

            const auto finite = excgrid::test::EnergyGradient(geometry, energy, kStep);
            ASSERT_TRUE(finite.has_value()) << item.fixture << " " << functional;

            const double error = excgrid::test::MaxDifference(analytic->gradient, *finite);
            std::printf("gradient %-16s %-5s max|g_analytic - g_FD| = %.3e Eh/Bohr\n",
                        item.fixture, functional, error);

            // The analytic gradient differentiates the same energy the
            // finite difference does, and it does so exactly.
            EXPECT_LT(error, 1e-9) << item.fixture << " " << functional;

            const auto reference = excgrid::D4Evaluate(geometry, *parameters, energyRequest);
            ASSERT_TRUE(reference.has_value());
            EXPECT_DOUBLE_EQ(analytic->energy, reference->energy)
                << item.fixture << " " << functional;
            EXPECT_DOUBLE_EQ(analytic->threeBodyEnergy, reference->threeBodyEnergy)
                << item.fixture << " " << functional;

            // The net force and the torque are identically zero: every
            // contribution is a central pair or triple force.
            const std::array<double, 3> force = excgrid::test::NetForce(analytic->gradient);
            const std::array<double, 3> torque =
                excgrid::test::Torque(geometry, analytic->gradient, {0.0, 0.0, 0.0});
            EXPECT_LT(std::max({std::abs(force[0]), std::abs(force[1]), std::abs(force[2])}),
                      1e-12)
                << item.fixture << " " << functional;
            EXPECT_LT(std::max({std::abs(torque[0]), std::abs(torque[1]),
                                std::abs(torque[2])}),
                      1e-12)
                << item.fixture << " " << functional;
        }
    }
}

TEST(D4GradientTest, TheTwoBodyChainMatchesItsFiniteDifference) {
    constexpr double kStep = 1e-4;

    for (const Case& item : kCases)
    {
        const excgrid::Geometry geometry = Fixture(item.fixture);
        ASSERT_FALSE(geometry.atoms.empty()) << item.fixture;

        const auto parameters = excgrid::D4Preset("pbe");
        ASSERT_TRUE(parameters.has_value());

        const auto analytic = excgrid::D4Evaluate(
            geometry, *parameters, excgrid::D4Request{1, false,
                                                      static_cast<double>(item.charge)});
        ASSERT_TRUE(analytic.has_value()) << item.fixture;

        const auto energy = [&](const excgrid::Geometry& candidate) {
            const auto value = excgrid::D4Evaluate(
                candidate, *parameters,
                excgrid::D4Request{0, false, static_cast<double>(item.charge)});
            return value.has_value() ? excgrid::Result<double>(value->energy)
                                     : excgrid::Result<double>(std::unexpected(value.error()));
        };

        const auto finite = excgrid::test::EnergyGradient(geometry, energy, kStep);
        ASSERT_TRUE(finite.has_value()) << item.fixture;

        std::printf("two-body %-16s max|g_analytic - g_FD| = %.3e Eh/Bohr\n", item.fixture,
                    excgrid::test::MaxDifference(analytic->gradient, *finite));
        EXPECT_LT(excgrid::test::MaxDifference(analytic->gradient, *finite), 1e-9)
            << item.fixture;
    }
}

TEST(D4GradientTest, TheThreeBodyDerivativeMatchesTheDifferenceEnergy) {
    constexpr double kStep = 1e-4;

    for (const char* name : {"h2o", "ar3_equilateral", "ar3_linear"})
    {
        const excgrid::Geometry geometry = Fixture(name);
        ASSERT_FALSE(geometry.atoms.empty()) << name;

        const auto parameters = excgrid::D4Preset("pbe");
        ASSERT_TRUE(parameters.has_value());

        const auto total = excgrid::D4Evaluate(geometry, *parameters,
                                               excgrid::D4Request{1, true, 0.0});
        const auto twoBody = excgrid::D4Evaluate(geometry, *parameters,
                                                 excgrid::D4Request{1, false, 0.0});
        ASSERT_TRUE(total.has_value());
        ASSERT_TRUE(twoBody.has_value());

        const auto differenceEnergy = [&](const excgrid::Geometry& candidate) {
            const auto on = excgrid::D4Evaluate(candidate, *parameters,
                                                excgrid::D4Request{0, true, 0.0});
            const auto off = excgrid::D4Evaluate(candidate, *parameters,
                                                 excgrid::D4Request{0, false, 0.0});
            if (!on.has_value())
            {
                return excgrid::Result<double>(std::unexpected(on.error()));
            }
            if (!off.has_value())
            {
                return excgrid::Result<double>(std::unexpected(off.error()));
            }
            return excgrid::Result<double>(on->threeBodyEnergy);
        };

        const auto finite = excgrid::test::EnergyGradient(geometry, differenceEnergy, kStep);
        ASSERT_TRUE(finite.has_value()) << name;

        excgrid::test::Gradient difference(geometry.atoms.size(), {0.0, 0.0, 0.0});
        for (std::size_t atom = 0; atom < geometry.atoms.size(); ++atom)
        {
            for (int direction = 0; direction < 3; ++direction)
            {
                difference[atom][direction] = total->gradient[atom][direction]
                                              - twoBody->gradient[atom][direction];
            }
        }

        std::printf("three-body %-16s max|g_analytic - g_FD| = %.3e Eh/Bohr\n", name,
                    excgrid::test::MaxDifference(difference, *finite));
        EXPECT_LT(excgrid::test::MaxDifference(difference, *finite), 1e-9) << name;
    }
}

TEST(D4GradientTest, TheFrozenChargeTierIsTheBrokenCase) {
    const excgrid::Geometry geometry = Fixture("h2o");
    ASSERT_FALSE(geometry.atoms.empty());

    const auto parameters = excgrid::D4Preset("pbe");
    ASSERT_TRUE(parameters.has_value());

    const auto analytic = excgrid::D4Evaluate(
        geometry, *parameters, excgrid::D4Request{1, true, 0.0});
    ASSERT_TRUE(analytic.has_value());

    const auto frozen = excgrid::test::FrozenChargeD4Gradient(geometry, *parameters);
    ASSERT_TRUE(frozen.has_value());

    // The frozen tier is not the energy's derivative; on water it misses by
    // the charge and coordination response the chain carries.
    EXPECT_GT(excgrid::test::MaxDifference(*frozen, analytic->gradient), 1e-6);
}

TEST(D4GradientTest, TheHessianOrderCarriesTheSameEnergyAndGradient) {
    const excgrid::Geometry geometry = Fixture("h2o");
    ASSERT_FALSE(geometry.atoms.empty());

    const auto parameters = excgrid::D4Preset("pbe");
    ASSERT_TRUE(parameters.has_value());

    const auto gradient = excgrid::D4Evaluate(geometry, *parameters,
                                              excgrid::D4Request{1, true, 0.0});
    const auto hessian = excgrid::D4Evaluate(geometry, *parameters,
                                             excgrid::D4Request{2, true, 0.0});
    ASSERT_TRUE(gradient.has_value());
    ASSERT_TRUE(hessian.has_value());

    // The higher order refines, never replaces: the energy and the gradient
    // are the order-1 values, entry by entry.
    EXPECT_DOUBLE_EQ(hessian->energy, gradient->energy);
    EXPECT_DOUBLE_EQ(hessian->twoBodyEnergy, gradient->twoBodyEnergy);
    EXPECT_DOUBLE_EQ(hessian->threeBodyEnergy, gradient->threeBodyEnergy);

    for (std::size_t atom = 0; atom < geometry.atoms.size(); ++atom)
    {
        for (int direction = 0; direction < 3; ++direction)
        {
            EXPECT_DOUBLE_EQ(hessian->gradient[atom][direction],
                             gradient->gradient[atom][direction])
                << atom << " " << direction;
        }
    }

    const std::size_t dimension = 3 * geometry.atoms.size();
    EXPECT_EQ(hessian->hessian.size(), dimension * dimension);
}
