// The D4 energies and gradients against the committed dftd4 4.3.1 oracle on
// every fixture (three-body term off and on, exact total charge), and the
// analytic Hessian against the oracle's converged numerical Hessian -- a
// Richardson extrapolation of the oracle's own analytic gradient at two
// finite-difference steps, with the step disagreement recorded beside it.

#include "excgrid/d4.hpp"
#include "data/generated/dftd4_derivatives_oracle.hpp"
#include "fixtures/dispersion_fixtures.hpp"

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

} // namespace

TEST(D4OracleDerivativesTest, TheEnergiesMatchAtTheMeasuredRelativeBar) {
    const auto parameters = excgrid::D4Preset("pbe");
    ASSERT_TRUE(parameters.has_value());

    double worst = 0.0;

    for (const excgrid::test::Dftd4DerivativeRow& row : excgrid::test::kDftd4Derivatives)
    {
        const excgrid::Geometry geometry = Fixture(std::string(row.fixture).c_str());
        ASSERT_FALSE(geometry.atoms.empty()) << row.fixture;

        for (int threeBody = 0; threeBody <= 1; ++threeBody)
        {
            excgrid::D4Request request;
            request.derivativeOrder = 0;
            request.threeBody = threeBody != 0;
            request.totalCharge = row.charge;
            const auto result = excgrid::D4Evaluate(geometry, *parameters, request);
            ASSERT_TRUE(result.has_value()) << row.fixture;

            const double reference = threeBody != 0 ? row.atmOnEnergy : row.atmOffEnergy;
            const double relative =
                std::abs(result->energy - reference) / std::max(std::abs(reference), 1e-30);
            worst = std::max(worst, relative);
            EXPECT_LT(relative, 1e-6) << row.fixture << " atm=" << threeBody;
        }
    }

    std::printf("d4-oracle worst energy relative difference %.3e\n", worst);
}

TEST(D4OracleDerivativesTest, TheGradientsMatchPerComponent) {
    const auto parameters = excgrid::D4Preset("pbe");
    ASSERT_TRUE(parameters.has_value());

    double worst = 0.0;

    for (const excgrid::test::Dftd4DerivativeRow& row : excgrid::test::kDftd4Derivatives)
    {
        const excgrid::Geometry geometry = Fixture(std::string(row.fixture).c_str());
        ASSERT_FALSE(geometry.atoms.empty()) << row.fixture;
        ASSERT_EQ(static_cast<int>(geometry.atoms.size()), row.atomCount) << row.fixture;

        for (int threeBody = 0; threeBody <= 1; ++threeBody)
        {
            excgrid::D4Request request;
            request.derivativeOrder = 1;
            request.threeBody = threeBody != 0;
            request.totalCharge = row.charge;
            const auto result = excgrid::D4Evaluate(geometry, *parameters, request);
            ASSERT_TRUE(result.has_value()) << row.fixture;
            const double* reference =
                threeBody != 0 ? row.atmOnGradient : row.atmOffGradient;

            for (std::size_t atom = 0; atom < geometry.atoms.size(); ++atom)
            {
                for (std::size_t direction = 0; direction < 3; ++direction)
                {
                    const double difference =
                        std::abs(result->gradient[atom][direction]
                                 - reference[3 * atom + direction]);
                    worst = std::max(worst, difference);
                    EXPECT_LT(difference, 1e-8)
                        << row.fixture << " atm=" << threeBody << " atom " << atom;
                }
            }
        }
    }

    std::printf("d4-oracle worst gradient component %.3e\n", worst);
}

TEST(D4OracleDerivativesTest, TheHessiansMatchTheConvergedReference) {
    const auto parameters = excgrid::D4Preset("pbe");
    ASSERT_TRUE(parameters.has_value());

    double worst = 0.0;

    for (const excgrid::test::Dftd4HessianRow& row : excgrid::test::kDftd4Hessians)
    {
        const excgrid::Geometry geometry = Fixture(std::string(row.fixture).c_str());
        ASSERT_FALSE(geometry.atoms.empty()) << row.fixture;
        ASSERT_EQ(static_cast<int>(geometry.atoms.size()), row.atomCount) << row.fixture;

        excgrid::D4Request request;
        request.derivativeOrder = 2;
        request.threeBody = true;
        request.totalCharge = row.charge;
        const auto result = excgrid::D4Evaluate(geometry, *parameters, request);
        ASSERT_TRUE(result.has_value()) << row.fixture;

        const std::size_t dimension = 3 * geometry.atoms.size();
        ASSERT_EQ(result->hessian.size(), dimension * dimension) << row.fixture;

        double local = 0.0;

        for (std::size_t i = 0; i < dimension * dimension; ++i)
        {
            local = std::max(local, std::abs(result->hessian[i] - row.hessian[i]));
        }

        worst = std::max(worst, local);
        std::printf("d4-oracle hessian %-12s worst %.3e (step disagreement %.3e)\n",
                    std::string(row.fixture).c_str(), local, row.stepDisagreement);

        // The bar scales with the reference's own finite-difference floor:
        // the extrapolated value's step disagreement bounds what the record
        // can resolve.
        EXPECT_LT(local, std::max(1e-8, 10.0 * row.stepDisagreement)) << row.fixture;
    }
}
