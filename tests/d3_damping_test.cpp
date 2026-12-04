// The D3 damping input rules (X-T7): one parameter set belongs to one damping,
// the other form's fields are refused rather than ignored, and the default
// preset leaves every pinned zero-damping value bitwise unchanged.

#include "excgrid/dispersion.hpp"
#include "fixtures/dispersion_fixtures.hpp"

#include <gtest/gtest.h>

#include <array>
#include <bit>
#include <cstdint>
#include <string>
#include <vector>

namespace {

const std::array<const char*, 13> kFamilies = {
    "b3lyp", "pbe",  "pbe0",   "bp86",    "blyp", "revpbe", "pbesol",
    "b97d",  "tpss", "bpbe",   "bhandhlyp", "b3pw91", "hf",
};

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

bool SameBits(double first, double second) {
    return std::bit_cast<std::uint64_t>(first) == std::bit_cast<std::uint64_t>(second);
}

} // namespace

TEST(D3DampingTest, TheDefaultPresetIsTheZeroDampingPresetBitwise) {
    for (const char* name : kFamilies)
    {
        const auto implicit = excgrid::D3Preset(name);
        const auto explicitZero = excgrid::D3Preset(name, excgrid::D3Damping::kZero);
        ASSERT_TRUE(implicit.has_value()) << name;
        ASSERT_TRUE(explicitZero.has_value()) << name;
        ASSERT_TRUE(std::holds_alternative<excgrid::D3ZeroDampingParameters>(*implicit)) << name;
        ASSERT_TRUE(std::holds_alternative<excgrid::D3ZeroDampingParameters>(*explicitZero))
            << name;

        const auto implicitZero = std::get<excgrid::D3ZeroDampingParameters>(*implicit);
        const auto explicitZeroSet = std::get<excgrid::D3ZeroDampingParameters>(*explicitZero);

        EXPECT_TRUE(SameBits(implicitZero.s6, explicitZeroSet.s6)) << name;
        EXPECT_TRUE(SameBits(implicitZero.s8, explicitZeroSet.s8)) << name;
        EXPECT_TRUE(SameBits(implicitZero.rs6, explicitZeroSet.rs6)) << name;
        EXPECT_TRUE(SameBits(implicitZero.alpha6, explicitZeroSet.alpha6)) << name;
        EXPECT_TRUE(SameBits(implicitZero.rs8, explicitZeroSet.rs8)) << name;
        EXPECT_TRUE(SameBits(implicitZero.alpha8, explicitZeroSet.alpha8)) << name;

        EXPECT_TRUE(excgrid::D3DampingMatches(excgrid::AsLegacyD3Parameters(*implicit),
                                             excgrid::D3Damping::kZero))
            << name;
    }
}

TEST(D3DampingTest, TheZeroEntriesAreTheZeroDampingEvaluationBitwise) {
    for (const char* fixture : {"h2o", "benzene", "ar3_equilateral"})
    {
        const excgrid::Geometry geometry = Fixture(fixture);
        ASSERT_FALSE(geometry.atoms.empty()) << fixture;

        const auto parameters = excgrid::D3Preset("b3lyp");
        ASSERT_TRUE(parameters.has_value());
        const excgrid::LegacyD3Parameters legacy = excgrid::AsLegacyD3Parameters(*parameters);

        const auto energy = excgrid::GrimmeD3Energy(geometry, legacy);
        const auto energyGeneral =
            excgrid::D3Evaluate(geometry, legacy, excgrid::D3Damping::kZero, excgrid::D3Request{0});
        ASSERT_TRUE(energy.has_value()) << fixture;
        ASSERT_TRUE(energyGeneral.has_value()) << fixture;
        EXPECT_TRUE(SameBits(*energy, energyGeneral->energy)) << fixture;

        const auto full = excgrid::GrimmeD3(geometry, legacy);
        const auto fullGeneral =
            excgrid::D3Evaluate(geometry, legacy, excgrid::D3Damping::kZero, excgrid::D3Request{1});
        ASSERT_TRUE(full.has_value()) << fixture;
        ASSERT_TRUE(fullGeneral.has_value()) << fixture;
        EXPECT_TRUE(SameBits(full->energy, fullGeneral->energy)) << fixture;
        ASSERT_EQ(full->gradient.size(), fullGeneral->gradient.size()) << fixture;

        for (std::size_t atom = 0; atom < full->gradient.size(); ++atom)
        {
            for (std::size_t direction = 0; direction < 3; ++direction)
            {
                EXPECT_TRUE(SameBits(full->gradient[atom][direction],
                                     fullGeneral->gradient[atom][direction]))
                    << fixture << " atom " << atom;
            }
        }
    }
}

TEST(D3DampingTest, TheOtherDampingsSetIsRefusedByEveryZeroEntry) {
    const auto beckeJohnsonSet = excgrid::D3Preset("b3lyp", excgrid::D3Damping::kBeckeJohnson);
    ASSERT_TRUE(beckeJohnsonSet.has_value());
    const excgrid::LegacyD3Parameters beckeJohnson =
        excgrid::AsLegacyD3Parameters(*beckeJohnsonSet);
    EXPECT_FALSE(excgrid::D3DampingMatches(beckeJohnson, excgrid::D3Damping::kZero));
    EXPECT_TRUE(excgrid::D3DampingMatches(beckeJohnson, excgrid::D3Damping::kBeckeJohnson));

    const excgrid::Geometry geometry = Fixture("h2o");
    ASSERT_FALSE(geometry.atoms.empty());

    const auto energy = excgrid::GrimmeD3Energy(geometry, beckeJohnson);
    ASSERT_FALSE(energy.has_value());
    EXPECT_EQ(energy.error(), excgrid::ErrorCode::kInvalidArgument);

    const auto full = excgrid::GrimmeD3(geometry, beckeJohnson);
    ASSERT_FALSE(full.has_value());
    EXPECT_EQ(full.error(), excgrid::ErrorCode::kInvalidArgument);

    const auto general = excgrid::D3Evaluate(geometry, beckeJohnson, excgrid::D3Damping::kZero,
                                            excgrid::D3Request{0});
    ASSERT_FALSE(general.has_value());
    EXPECT_EQ(general.error(), excgrid::ErrorCode::kInvalidArgument);
}

TEST(D3DampingTest, TheZeroSetIsRefusedByBeckeJohnson) {
    const auto zeroSet = excgrid::D3Preset("b3lyp");
    ASSERT_TRUE(zeroSet.has_value());
    const excgrid::LegacyD3Parameters zero = excgrid::AsLegacyD3Parameters(*zeroSet);
    ASSERT_FALSE(excgrid::D3DampingMatches(zero, excgrid::D3Damping::kBeckeJohnson));

    const excgrid::Geometry geometry = Fixture("h2o");
    ASSERT_FALSE(geometry.atoms.empty());

    const auto energy = excgrid::D3Evaluate(geometry, zero, excgrid::D3Damping::kBeckeJohnson,
                                            excgrid::D3Request{0});
    ASSERT_FALSE(energy.has_value());
    EXPECT_EQ(energy.error(), excgrid::ErrorCode::kInvalidArgument);

    const auto hessian = excgrid::D3Evaluate(geometry, zero, excgrid::D3Damping::kBeckeJohnson,
                                             excgrid::D3Request{2});
    ASSERT_FALSE(hessian.has_value());
    EXPECT_EQ(hessian.error(), excgrid::ErrorCode::kInvalidArgument);
}

TEST(D3DampingTest, AHandSetCarryingTheOtherDampingsFieldIsRefused) {
    auto zero = excgrid::AsLegacyD3Parameters(*excgrid::D3Preset("b3lyp"));
    zero.a1 = 0.5;
    EXPECT_FALSE(excgrid::D3DampingMatches(zero, excgrid::D3Damping::kZero));

    const excgrid::Geometry geometry = Fixture("h2o");
    ASSERT_FALSE(geometry.atoms.empty());
    const auto zeroResult = excgrid::D3Evaluate(geometry, zero, excgrid::D3Damping::kZero,
                                                excgrid::D3Request{0});
    ASSERT_FALSE(zeroResult.has_value());
    EXPECT_EQ(zeroResult.error(), excgrid::ErrorCode::kInvalidArgument);

    auto beckeJohnson =
        excgrid::AsLegacyD3Parameters(*excgrid::D3Preset("b3lyp", excgrid::D3Damping::kBeckeJohnson));
    beckeJohnson.alpha6 = 15.0;
    EXPECT_FALSE(excgrid::D3DampingMatches(beckeJohnson, excgrid::D3Damping::kBeckeJohnson));

    const auto bjResult = excgrid::D3Evaluate(geometry, beckeJohnson,
                                              excgrid::D3Damping::kBeckeJohnson,
                                              excgrid::D3Request{0});
    ASSERT_FALSE(bjResult.has_value());
    EXPECT_EQ(bjResult.error(), excgrid::ErrorCode::kInvalidArgument);

    // A default-constructed set carries neither form's values, so both dampings
    // accept it; a preset of each form passes with its own damping.
    const excgrid::LegacyD3Parameters empty;
    EXPECT_TRUE(excgrid::D3DampingMatches(empty, excgrid::D3Damping::kZero));
    EXPECT_TRUE(excgrid::D3DampingMatches(empty, excgrid::D3Damping::kBeckeJohnson));

    for (const char* name : kFamilies)
    {
        const auto zeroPreset = excgrid::D3Preset(name, excgrid::D3Damping::kZero);
        const auto bjPreset = excgrid::D3Preset(name, excgrid::D3Damping::kBeckeJohnson);
        ASSERT_TRUE(zeroPreset.has_value()) << name;
        ASSERT_TRUE(bjPreset.has_value()) << name;
        EXPECT_TRUE(excgrid::D3DampingMatches(excgrid::AsLegacyD3Parameters(*zeroPreset),
                                             excgrid::D3Damping::kZero))
            << name;
        EXPECT_TRUE(excgrid::D3DampingMatches(excgrid::AsLegacyD3Parameters(*bjPreset),
                                             excgrid::D3Damping::kBeckeJohnson))
            << name;
    }
}
