// The D4 per-atom properties against the committed dftd4 4.3.1 oracle: every
// fixture, charged ones included, at the X-T1 bars -- 1e-10 per coordination
// number and 1e-8 e per partial charge -- with the fixture and its total
// charge passed exactly.

#include "excgrid/d4.hpp"
#include "data/generated/dftd4_properties_oracle.hpp"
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

TEST(D4OraclePropertiesTest, TheCoordinationNumbersMatchAtTheXT1Bar) {
    const auto parameters = excgrid::D4Preset("pbe");
    ASSERT_TRUE(parameters.has_value());

    double worst = 0.0;

    for (const excgrid::test::Dftd4PropertiesRow& row : excgrid::test::kDftd4Properties)
    {
        const excgrid::Geometry geometry = Fixture(std::string(row.fixture).c_str());
        ASSERT_FALSE(geometry.atoms.empty()) << row.fixture;
        ASSERT_EQ(static_cast<int>(geometry.atoms.size()), row.atomCount) << row.fixture;

        for (std::size_t atom = 0; atom < geometry.atoms.size(); ++atom)
        {
            EXPECT_EQ(geometry.atoms[atom].atomicNumber, row.atomicNumbers[atom]) << row.fixture;
        }

        excgrid::D4Request request;
        request.derivativeOrder = 0;
        request.threeBody = false;
        request.totalCharge = row.charge;
        const auto result = excgrid::D4Evaluate(geometry, *parameters, request);
        ASSERT_TRUE(result.has_value()) << row.fixture;

        for (std::size_t atom = 0; atom < geometry.atoms.size(); ++atom)
        {
            const double difference =
                std::abs(result->coordinationNumbers[atom] - row.coordinationNumbers[atom]);
            worst = std::max(worst, difference);
            EXPECT_LT(difference, 1e-10) << row.fixture << " atom " << atom;
        }
    }

    std::printf("d4-properties worst CN difference %.3e\n", worst);
}

TEST(D4OraclePropertiesTest, ThePartialChargesMatchAtTheXT1Bar) {
    const auto parameters = excgrid::D4Preset("pbe");
    ASSERT_TRUE(parameters.has_value());

    double worst = 0.0;

    for (const excgrid::test::Dftd4PropertiesRow& row : excgrid::test::kDftd4Properties)
    {
        const excgrid::Geometry geometry = Fixture(std::string(row.fixture).c_str());
        ASSERT_FALSE(geometry.atoms.empty()) << row.fixture;

        excgrid::D4Request request;
        request.derivativeOrder = 0;
        request.threeBody = false;
        request.totalCharge = row.charge;
        const auto result = excgrid::D4Evaluate(geometry, *parameters, request);
        ASSERT_TRUE(result.has_value()) << row.fixture;

        for (std::size_t atom = 0; atom < geometry.atoms.size(); ++atom)
        {
            const double difference =
                std::abs(result->charges[atom] - row.partialCharges[atom]);
            worst = std::max(worst, difference);
            EXPECT_LT(difference, 1e-8) << row.fixture << " atom " << atom;
        }
    }

    std::printf("d4-properties worst charge difference %.3e e\n", worst);
}
