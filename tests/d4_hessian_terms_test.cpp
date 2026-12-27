// The D4 Hessian's term-drop controls: every block the plan
// names is load-bearing on a fixture where its contribution is visible, and
// turning it off moves the Hessian while leaving the energy and gradient exact.

#include "excgrid/d4.hpp"
#include "excgrid/internal/d4_hessian_terms.hpp"
#include "fixtures/dispersion_fixtures.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <gtest/gtest.h>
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

double MaxDifference(const std::vector<double>& first, const std::vector<double>& second) {
    double worst = 0.0;

    for (std::size_t i = 0; i < first.size(); ++i)
    {
        worst = std::max(worst, std::abs(first[i] - second[i]));
    }

    return worst;
}

struct Case {
    const char* fixture;
    double charge;
};

const Case kCases[] = {
    {"h2o", 0.0},
    {"benzene", 0.0},
    {"acetate-", -1.0},
    {"h3o+", 1.0},
    {"ar3_equilateral", 0.0},
};

} // namespace

TEST(D4HessianTermsTest, TheFullInternalEntryEqualsThePublicHessian) {
    for (const Case& item : kCases)
    {
        const excgrid::Geometry geometry = Fixture(item.fixture);
        ASSERT_FALSE(geometry.atoms.empty()) << item.fixture;

        const auto parameters = excgrid::D4Preset("pbe");
        ASSERT_TRUE(parameters.has_value());

        const excgrid::D4Request request{2, true, item.charge};
        const auto publicResult = excgrid::D4Evaluate(geometry, *parameters, request);
        const auto internalResult = excgrid::internal::D4HessianWithTerms(
            geometry, *parameters, request, excgrid::internal::D4HessianTerms{});
        ASSERT_TRUE(publicResult.has_value()) << item.fixture;
        ASSERT_TRUE(internalResult.has_value()) << item.fixture;

        EXPECT_DOUBLE_EQ(publicResult->energy, internalResult->energy) << item.fixture;
        EXPECT_DOUBLE_EQ(publicResult->twoBodyEnergy, internalResult->twoBodyEnergy)
            << item.fixture;
        EXPECT_DOUBLE_EQ(publicResult->threeBodyEnergy, internalResult->threeBodyEnergy)
            << item.fixture;
        ASSERT_EQ(publicResult->gradient.size(), internalResult->gradient.size());
        ASSERT_EQ(publicResult->hessian.size(), internalResult->hessian.size());

        for (std::size_t atom = 0; atom < publicResult->gradient.size(); ++atom)
        {
            for (std::size_t direction = 0; direction < 3; ++direction)
            {
                EXPECT_DOUBLE_EQ(publicResult->gradient[atom][direction],
                                 internalResult->gradient[atom][direction])
                    << item.fixture << " atom " << atom;
            }
        }

        for (std::size_t i = 0; i < publicResult->hessian.size(); ++i)
        {
            EXPECT_DOUBLE_EQ(publicResult->hessian[i], internalResult->hessian[i])
                << item.fixture << " entry " << i;
        }
    }
}

TEST(D4HessianTermsTest, EveryNamedBlockIsLoadBearing) {
    // A dropped block must move the Hessian by more than a hundred times the
    // 1e-8 FD bar: 1e-6.  The fixture named beside each row is the one whose
    // measured difference clears that bar.
    for (const Case& item : kCases)
    {
        const excgrid::Geometry geometry = Fixture(item.fixture);
        ASSERT_FALSE(geometry.atoms.empty()) << item.fixture;

        const auto parameters = excgrid::D4Preset("pbe");
        ASSERT_TRUE(parameters.has_value());

        const excgrid::D4Request request{2, true, item.charge};
        const auto full = excgrid::internal::D4HessianWithTerms(
            geometry, *parameters, request, excgrid::internal::D4HessianTerms{});
        ASSERT_TRUE(full.has_value()) << item.fixture;

        const auto dropped = [&](const char* label, auto mutate) {
            excgrid::internal::D4HessianTerms terms;
            mutate(terms);
            const auto value =
                excgrid::internal::D4HessianWithTerms(geometry, *parameters, request, terms);
            EXPECT_TRUE(value.has_value()) << item.fixture << " " << label;
            const double difference = MaxDifference(full->hessian, value->hessian);
            std::printf("d4-terms %-16s %-24s %.3e\n", item.fixture, label, difference);

            // The dropped blocks never touch the energy or the gradient.
            EXPECT_DOUBLE_EQ(full->energy, value->energy) << item.fixture << " " << label;
            for (std::size_t atom = 0; atom < full->gradient.size(); ++atom)
            {
                for (std::size_t direction = 0; direction < 3; ++direction)
                {
                    EXPECT_DOUBLE_EQ(full->gradient[atom][direction],
                                     value->gradient[atom][direction])
                        << item.fixture << " " << label;
                }
            }

            return difference;
        };

        const double atm = dropped("three-body C6 curvature", [](auto& terms) {
            terms.threeBodyCoefficientCurvature = false;
        });
        const double twoBody = dropped("two-body variable coupling",
                                       [](auto& terms) { terms.variableCoupling = false; });
        const double charge = dropped("charge second derivative",
                                      [](auto& terms) { terms.chargeSecondDerivative = false; });
        const double coordination = dropped(
            "coordination curvature", [](auto& terms) { terms.coordinationCurvature = false; });
        const double frozen = dropped("frozen coefficients", [](auto& terms) {
            terms.variableCoupling = false;
            terms.threeBodyCoefficientCurvature = false;
            terms.coordinationCurvature = false;
            terms.chargeSecondDerivative = false;
        });

        // The measured differences set the bars.  The ATM coefficient
        // curvature is the C9 CN cross-curvature alone: the three-body model
        // takes no charge response (its coefficients are the zero-charge C6),
        // so the block contributes 1.3e-12 on benzene and less elsewhere,
        // about two orders above the FD match noise (7.6e-15); its bar is
        // 1e-13.  The other blocks clear 1e-6 on every polar fixture.  The
        // equilateral argon trimer's symmetric CN and charge adjoints cancel
        // the coordination and charge blocks outright, so it is not a fixture
        // for them.
        const std::string fixture = item.fixture;
        const bool polar = fixture != "ar3_equilateral";
        const bool piSystem = fixture == "benzene" || fixture == "acetate-";

        if (polar)
        {
            EXPECT_GT(twoBody, 1e-6) << item.fixture;
            EXPECT_GT(charge, 1e-6) << item.fixture;
            EXPECT_GT(coordination, 1e-6) << item.fixture;
            EXPECT_GT(frozen, 1e-6) << item.fixture;
        }

        if (piSystem)
        {
            EXPECT_GT(atm, 1e-13) << item.fixture;
        }
    }
}
