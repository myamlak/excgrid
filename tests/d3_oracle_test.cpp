// The D3 reference records: every shipped family, on the four fixture
// molecules, in both damping forms, against the committed dftd3 1.7.0 oracle
// (an independent program, not a finite difference of this library's own
// energy).  Energies are compared at the recorded bars (1e-10 Eh generally,
// 2e-9 Eh on benzene, where the reference comparison records a systematic
// offset); gradients and Hessian entries at 1e-8 per component, with the
// measured maxima printed so the record can carry them.

#include "excgrid/dispersion.hpp"
#include "fixtures/dispersion_fixtures.hpp"
#include "data/generated/dftd3_oracle.hpp"

#include <gtest/gtest.h>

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

double EnergyBar(const char* fixture) {
    return std::string(fixture) == "benzene" ? 2e-9 : 1e-10;
}

} // namespace

TEST(D3OracleTest, TheEnergiesMatchTheReferenceWithinTheRecordedBars) {
    for (const excgrid::test::Dftd3OracleRow& row : excgrid::test::kDftd3Oracle)
    {
        const excgrid::Geometry geometry = Fixture(std::string(row.fixture).c_str());
        ASSERT_FALSE(geometry.atoms.empty()) << row.fixture;

        const auto zero = excgrid::D3Preset(row.family, excgrid::D3Damping::kZero);
        const auto bj = excgrid::D3Preset(row.family, excgrid::D3Damping::kBeckeJohnson);
        ASSERT_TRUE(zero.has_value()) << row.family;
        ASSERT_TRUE(bj.has_value()) << row.family;

        const auto zeroResult = excgrid::D3Evaluate(geometry, *zero, excgrid::D3Request{0});
        const auto bjResult = excgrid::D3Evaluate(geometry, *bj, excgrid::D3Request{0});
        ASSERT_TRUE(zeroResult.has_value()) << row.family << " " << row.fixture;
        ASSERT_TRUE(bjResult.has_value()) << row.family << " " << row.fixture;

        const double bar = EnergyBar(std::string(row.fixture).c_str());
        EXPECT_NEAR(zeroResult->energy, row.zeroEnergy, bar)
            << row.family << " " << row.fixture << " zero";
        EXPECT_NEAR(bjResult->energy, row.bjEnergy, bar)
            << row.family << " " << row.fixture << " bj";
    }
}

TEST(D3OracleTest, TheGradientsAndHessiansMatchTheReferencePerComponent) {
    double worstGradient = 0.0;
    double worstHessian = 0.0;

    for (const excgrid::test::Dftd3OracleRow& row : excgrid::test::kDftd3Oracle)
    {
        const excgrid::Geometry geometry = Fixture(std::string(row.fixture).c_str());
        ASSERT_FALSE(geometry.atoms.empty()) << row.fixture;
        const std::size_t atoms = geometry.atoms.size();
        const std::size_t dimension = 3 * atoms;

        const auto zero = excgrid::D3Preset(row.family, excgrid::D3Damping::kZero);
        const auto bj = excgrid::D3Preset(row.family, excgrid::D3Damping::kBeckeJohnson);
        ASSERT_TRUE(zero.has_value());
        ASSERT_TRUE(bj.has_value());

        const auto zeroResult = excgrid::D3Evaluate(geometry, *zero, excgrid::D3Request{2});
        const auto bjResult = excgrid::D3Evaluate(geometry, *bj, excgrid::D3Request{2});
        ASSERT_TRUE(zeroResult.has_value());
        ASSERT_TRUE(bjResult.has_value());
        ASSERT_EQ(zeroResult->hessian.size(), dimension * dimension)
            << row.family << " " << row.fixture;
        ASSERT_EQ(bjResult->hessian.size(), dimension * dimension)
            << row.family << " " << row.fixture;

        for (std::size_t atom = 0; atom < atoms; ++atom)
        {
            for (std::size_t direction = 0; direction < 3; ++direction)
            {
                const std::size_t flat = 3 * atom + direction;

                const double zeroDifference =
                    std::abs(zeroResult->gradient[atom][direction] - row.zeroGradient[flat]);
                const double bjDifference =
                    std::abs(bjResult->gradient[atom][direction] - row.bjGradient[flat]);
                worstGradient = std::max(worstGradient, std::max(zeroDifference, bjDifference));
                EXPECT_LT(zeroDifference, 1e-8) << row.family << " " << row.fixture << " zero";
                EXPECT_LT(bjDifference, 1e-8) << row.family << " " << row.fixture << " bj";
            }
        }

        for (std::size_t i = 0; i < dimension * dimension; ++i)
        {
            const double zeroDifference =
                std::abs(zeroResult->hessian[i] - row.zeroHessian[i]);
            const double bjDifference = std::abs(bjResult->hessian[i] - row.bjHessian[i]);
            worstHessian = std::max(worstHessian, std::max(zeroDifference, bjDifference));
            EXPECT_LT(zeroDifference, 1e-8) << row.family << " " << row.fixture << " zero";
            EXPECT_LT(bjDifference, 1e-8) << row.family << " " << row.fixture << " bj";
        }
    }

    std::printf("d3-oracle worst gradient component %.6e, worst Hessian entry %.6e\n",
                worstGradient, worstHessian);
}

TEST(D3OracleTest, TheWrongDampingIsVisibleToTheZeroDampingComparison) {
    // The comparison sees a parameterisation mistake: evaluated with the
    // Becke-Johnson form on the short-range water fixture, the energy departs
    // from the zero-damping table by far more than the zero-damping bar.
    for (const excgrid::test::Dftd3OracleRow& row : excgrid::test::kDftd3Oracle)
    {
        if (std::string(row.fixture) != "h2o" || std::string(row.family) != "b3lyp")
        {
            continue;
        }

        const excgrid::Geometry geometry = Fixture("h2o");
        const auto bj = excgrid::D3Preset("b3lyp", excgrid::D3Damping::kBeckeJohnson);
        ASSERT_TRUE(bj.has_value());
        const auto result = excgrid::D3Evaluate(geometry, *bj, excgrid::D3Request{0});
        ASSERT_TRUE(result.has_value());
        EXPECT_GT(std::abs(result->energy - row.zeroEnergy), 1e-6);
        return;
    }

    FAIL() << "the h2o/b3lyp oracle row is missing";
}
