// The frozen-charge derivative is not the derivative of the D4 energy.
//
// The shipped consumer tier holds the pair C6, C8 and damping radius at the
// geometry's values and differentiates the interatomic distances alone. The
// energy also depends on the geometry through the coordination numbers and the
// EEQ charges. This test records that difference: the frozen-charge gradient
// fails a finite difference of the energy on every fixture whose atoms carry a
// sizeable charge response, which is why the derivative tier cannot stand in
// for the energy's derivative.

#include "dispersion_fd.hpp"
#include "fixtures/dispersion_fixtures.hpp"

#include "excgrid/d4.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

namespace {

excgrid::Geometry ToGeometry(const excgrid::test::DispersionFixture& fixture) {
    excgrid::Geometry geometry;

    for (const excgrid::test::FixtureAtom& atom : fixture.atoms)
    {
        geometry.atoms.push_back({atom.atomicNumber, atom.position});
    }

    return geometry;
}

// The fixtures whose atoms carry a polar charge response. The argon trimers and
// the homonuclear diatomics are excluded: their frozen and relaxed gradients
// coincide by symmetry, so they cannot distinguish the two tiers.
const char* const kPolarFixtures[] = {
    "h2o", "nh3", "ch4", "ch3f", "ch3cl", "ch3sh", "ch3oh", "c2h6", "c2h4", "c2h2", "co2", "benzene",
};

} // namespace

TEST(D4FrozenChargeTest, TheFrozenChargeGradientIsNotTheEnergyGradient) {
    // The FD reference uses a Richardson central difference; the third decimal
    // of the step is far below the error this test records.
    constexpr double kStep = 1e-3;
    const std::vector<excgrid::test::DispersionFixture> fixtures =
        excgrid::test::DispersionFixtures();

    for (const char* name : kPolarFixtures)
    {
        const excgrid::test::DispersionFixture* fixture = nullptr;

        for (const excgrid::test::DispersionFixture& candidate : fixtures)
        {
            if (candidate.name == name)
            {
                fixture = &candidate;
            }
        }

        ASSERT_NE(fixture, nullptr) << name;
        const excgrid::Geometry geometry = ToGeometry(*fixture);

        for (const char* functional : {"pbe", "b3lyp"})
        {
            const auto parameters = excgrid::D4Preset(functional);
            ASSERT_TRUE(parameters.has_value()) << functional;

            const auto energy = [&](const excgrid::Geometry& candidate) {
                return excgrid::D4TwoBodyEnergy(candidate, *parameters);
            };

            const auto narrow = excgrid::test::EnergyGradient(geometry, energy, kStep);
            const auto wide = excgrid::test::EnergyGradient(geometry, energy, 2.0 * kStep);
            const auto frozen = excgrid::test::FrozenChargeD4Gradient(geometry, *parameters);
            ASSERT_TRUE(narrow.has_value()) << name << " " << functional;
            ASSERT_TRUE(wide.has_value()) << name << " " << functional;
            ASSERT_TRUE(frozen.has_value()) << name << " " << functional;

            // The FD reference is converged: the two step sizes agree far
            // below the error the frozen tier produces.
            EXPECT_LT(excgrid::test::MaxDifference(*narrow, *wide), 1e-10)
                << name << " " << functional;

            const double error = excgrid::test::MaxDifference(*frozen, *narrow);
            std::printf("frozen-charge %-8s %-5s max|g_frozen - g_FD| = %.3e Eh/Bohr\n", name,
                        functional, error);

            EXPECT_GT(error, 1e-6) << name << " " << functional;

            // A central difference of a translation- and rotation-invariant
            // energy sums to zero; the check pins the FD reference itself.
            const std::array<double, 3> force = excgrid::test::NetForce(*narrow);
            const std::array<double, 3> torque =
                excgrid::test::Torque(geometry, *narrow, {0.0, 0.0, 0.0});
            EXPECT_LT(std::max({std::abs(force[0]), std::abs(force[1]), std::abs(force[2])}),
                      1e-10)
                << name << " " << functional;
            EXPECT_LT(std::max({std::abs(torque[0]), std::abs(torque[1]),
                                std::abs(torque[2])}),
                      1e-10)
                << name << " " << functional;
        }
    }
}
