// The typed D3 parameter families: the legacy defaults are pinned
// bitwise, the adapter refuses the other family's fields, the presets
// reproduce the captured baseline bits, and the typed evaluator is bitwise
// identical to the legacy one on the same view.

#include <array>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <excgrid/dispersion.hpp>
#include <gtest/gtest.h>
#include <string_view>
#include <utility>
#include <variant>

namespace {

using excgrid::D3BeckeJohnsonParameters;
using excgrid::D3Damping;
using excgrid::D3ZeroDampingParameters;
using excgrid::LegacyD3Parameters;

std::uint64_t Bits(double value) {
    return std::bit_cast<std::uint64_t>(value);
}

excgrid::Geometry Water() {
    excgrid::Geometry geometry;
    geometry.atoms.push_back({8, {0.0, 0.0, 0.0}});
    geometry.atoms.push_back({1, {0.0, 0.0, 1.8}});
    geometry.atoms.push_back({1, {1.7, 0.0, -0.5}});
    return geometry;
}

// The preset baseline captured bitwise from the pre-refactor revision: the
// combined struct's eight fields for every family and both dampings.
struct PresetRow {
    std::string_view name;
    int damping;
    std::array<std::uint64_t, 8> bits;
};

constexpr PresetRow kPresetRows[] = {
    {"b3lyp",
     0,
     {0x3ff0000000000000ull,
      0x3ffb3f7ced916873ull,
      0x3ff42d0e56041893ull,
      0x402c000000000000ull,
      0x3ff0000000000000ull,
      0x4030000000000000ull,
      0x0000000000000000ull,
      0x0000000000000000ull}},
    {"b3lyp",
     1,
     {0x3ff0000000000000ull,
      0x3fffd288ce703afbull,
      0x3ff0000000000000ull,
      0x402c000000000000ull,
      0x3ff0000000000000ull,
      0x4030000000000000ull,
      0x3fd97a786c22680aull,
      0x4011af34d6a161e5ull}},
    {"pbe",
     0,
     {0x3ff0000000000000ull,
      0x3fe71a9fbe76c8b4ull,
      0x3ff378d4fdf3b646ull,
      0x402c000000000000ull,
      0x3ff0000000000000ull,
      0x4030000000000000ull,
      0x0000000000000000ull,
      0x0000000000000000ull}},
    {"pbe",
     1,
     {0x3ff0000000000000ull,
      0x3fe9333333333333ull,
      0x3ff0000000000000ull,
      0x402c000000000000ull,
      0x3ff0000000000000ull,
      0x4030000000000000ull,
      0x3fdb7318fc504817ull,
      0x4011c346dc5d6388ull}},
    {"pbe0",
     0,
     {0x3ff0000000000000ull,
      0x3fedb22d0e560419ull,
      0x3ff4978d4fdf3b64ull,
      0x402c000000000000ull,
      0x3ff0000000000000ull,
      0x4030000000000000ull,
      0x0000000000000000ull,
      0x0000000000000000ull}},
    {"pbe0",
     1,
     {0x3ff0000000000000ull,
      0x3ff37bb2fec56d5dull,
      0x3ff0000000000000ull,
      0x402c000000000000ull,
      0x3ff0000000000000ull,
      0x4030000000000000ull,
      0x3fda872b020c49baull,
      0x40136fec56d5cfabull}},
    {"bp86",
     0,
     {0x3ff0000000000000ull,
      0x3ffaed916872b021ull,
      0x3ff2395810624dd3ull,
      0x402c000000000000ull,
      0x3ff0000000000000ull,
      0x4030000000000000ull,
      0x0000000000000000ull,
      0x0000000000000000ull}},
    {"bp86",
     1,
     {0x3ff0000000000000ull,
      0x400a41f212d77319ull,
      0x3ff0000000000000ull,
      0x402c000000000000ull,
      0x3ff0000000000000ull,
      0x4030000000000000ull,
      0x3fd941205bc01a37ull,
      0x40136809d495182bull}},
    {"blyp",
     0,
     {0x3ff0000000000000ull,
      0x3ffae978d4fdf3b6ull,
      0x3ff1810624dd2f1bull,
      0x402c000000000000ull,
      0x3ff0000000000000ull,
      0x4030000000000000ull,
      0x0000000000000000ull,
      0x0000000000000000ull}},
    {"blyp",
     1,
     {0x3ff0000000000000ull,
      0x400598c7e28240b8ull,
      0x3ff0000000000000ull,
      0x402c000000000000ull,
      0x3ff0000000000000ull,
      0x4030000000000000ull,
      0x3fdb81d7dbf487fdull,
      0x4010f18fc504816full}},
    {"revpbe",
     0,
     {0x3ff0000000000000ull,
      0x3ff028f5c28f5c29ull,
      0x3fed89374bc6a7f0ull,
      0x402c000000000000ull,
      0x3ff0000000000000ull,
      0x4030000000000000ull,
      0x0000000000000000ull,
      0x0000000000000000ull}},
    {"revpbe",
     1,
     {0x3ff0000000000000ull,
      0x4002d70a3d70a3d7ull,
      0x3ff0000000000000ull,
      0x402c000000000000ull,
      0x3ff0000000000000ull,
      0x4030000000000000ull,
      0x3fe0c2f837b4a234ull,
      0x400c0346dc5d6388ull}},
    {"pbesol",
     0,
     {0x3ff0000000000000ull,
      0x3fe395810624dd2full,
      0x3ff5851eb851eb85ull,
      0x402c000000000000ull,
      0x3ff0000000000000ull,
      0x4030000000000000ull,
      0x0000000000000000ull,
      0x0000000000000000ull}},
    {"pbesol",
     1,
     {0x3ff0000000000000ull,
      0x400797c1bda5119dull,
      0x3ff0000000000000ull,
      0x402c000000000000ull,
      0x3ff0000000000000ull,
      0x4030000000000000ull,
      0x3fdc95182a9930beull,
      0x4018b2617c1bda51ull}},
    {"b97d",
     0,
     {0x3ff0000000000000ull,
      0x3fed16872b020c4aull,
      0x3fec8b4395810625ull,
      0x402c000000000000ull,
      0x3ff0000000000000ull,
      0x4030000000000000ull,
      0x0000000000000000ull,
      0x0000000000000000ull}},
    {"b97d",
     1,
     {0x3ff0000000000000ull,
      0x40021652bd3c3611ull,
      0x3ff0000000000000ull,
      0x402c000000000000ull,
      0x3ff0000000000000ull,
      0x4030000000000000ull,
      0x3fe1be76c8b43958ull,
      0x4009d66cf41f212dull}},
    {"tpss",
     0,
     {0x3ff0000000000000ull,
      0x3ff1ae147ae147aeull,
      0x3ff2a7ef9db22d0eull,
      0x402c000000000000ull,
      0x3ff0000000000000ull,
      0x4030000000000000ull,
      0x0000000000000000ull,
      0x0000000000000000ull}},
    {"tpss",
     1,
     {0x3ff0000000000000ull,
      0x3fff189374bc6a7full,
      0x3ff0000000000000ull,
      0x402c000000000000ull,
      0x3ff0000000000000ull,
      0x4030000000000000ull,
      0x3fdd0624dd2f1aa0ull,
      0x4011e69ad42c3c9full}},
    {"bpbe",
     0,
     {0x3ff0000000000000ull,
      0x40004395810624ddull,
      0x3ff1645a1cac0831ull,
      0x402c000000000000ull,
      0x3ff0000000000000ull,
      0x4030000000000000ull,
      0x0000000000000000ull,
      0x0000000000000000ull}},
    {"bpbe",
     1,
     {0x3ff0000000000000ull,
      0x40104a8c154c985full,
      0x3ff0000000000000ull,
      0x402c000000000000ull,
      0x3ff0000000000000ull,
      0x4030000000000000ull,
      0x3fdd3a92a3055326ull,
      0x4011902de00d1b71ull}},
    {"bhandhlyp",
     0,
     {0x3ff0000000000000ull,
      0x3ff7126e978d4fdfull,
      0x3ff5eb851eb851ecull,
      0x402c000000000000ull,
      0x3ff0000000000000ull,
      0x4030000000000000ull,
      0x0000000000000000ull,
      0x0000000000000000ull}},
    {"bhandhlyp",
     1,
     {0x3ff0000000000000ull,
      0x3ff090ff97247454ull,
      0x3ff0000000000000ull,
      0x402c000000000000ull,
      0x3ff0000000000000ull,
      0x4030000000000000ull,
      0x3fd1e00d1b71758eull,
      0x4013d89374bc6a7full}},
    {"b3pw91",
     0,
     {0x3ff0000000000000ull,
      0x3ffc666666666666ull,
      0x3ff2d0e560418937ull,
      0x402c000000000000ull,
      0x3ff0000000000000ull,
      0x4030000000000000ull,
      0x0000000000000000ull,
      0x0000000000000000ull}},
    {"b3pw91",
     1,
     {0x3ff0000000000000ull,
      0x4006d1b71758e219ull,
      0x3ff0000000000000ull,
      0x402c000000000000ull,
      0x3ff0000000000000ull,
      0x4030000000000000ull,
      0x3fdb98c7e28240b8ull,
      0x4011e0902de00d1bull}},
    {"hf",
     0,
     {0x3ff0000000000000ull,
      0x3ffbef9db22d0e56ull,
      0x3ff2872b020c49baull,
      0x402c000000000000ull,
      0x3ff0000000000000ull,
      0x4030000000000000ull,
      0x0000000000000000ull,
      0x0000000000000000ull}},
    {"hf",
     1,
     {0x3ff0000000000000ull,
      0x3fed58e219652bd4ull,
      0x3ff0000000000000ull,
      0x402c000000000000ull,
      0x3ff0000000000000ull,
      0x4030000000000000ull,
      0x3fd5a9fbe76c8b44ull,
      0x400710624dd2f1aaull}},
};

} // namespace

TEST(D3TypedTest, TheLegacyDefaultsArePinned) {
    const LegacyD3Parameters defaults;

    EXPECT_EQ(Bits(defaults.s6), Bits(1.0));
    EXPECT_EQ(Bits(defaults.s8), Bits(1.0));
    EXPECT_EQ(Bits(defaults.rs6), Bits(1.0));
    EXPECT_EQ(Bits(defaults.alpha6), Bits(14.0));
    EXPECT_EQ(Bits(defaults.rs8), Bits(1.0));
    EXPECT_EQ(Bits(defaults.alpha8), Bits(16.0));
    EXPECT_EQ(Bits(defaults.a1), Bits(0.0));
    EXPECT_EQ(Bits(defaults.a2), Bits(0.0));
}

TEST(D3TypedTest, TheAdapterRefusesTheOtherFamilysFields) {
    LegacyD3Parameters zeroWithBjField;
    zeroWithBjField.a1 = 0.5;
    EXPECT_FALSE(excgrid::MakeD3ParameterSet(zeroWithBjField, D3Damping::kZero).has_value());

    LegacyD3Parameters zeroWithBjOffset;
    zeroWithBjOffset.a2 = 1.0;
    EXPECT_FALSE(excgrid::MakeD3ParameterSet(zeroWithBjOffset, D3Damping::kZero).has_value());

    LegacyD3Parameters bjWithRs6;
    bjWithRs6.rs6 = 2.0;
    EXPECT_FALSE(excgrid::MakeD3ParameterSet(bjWithRs6, D3Damping::kBeckeJohnson).has_value());

    LegacyD3Parameters bjWithAlpha6;
    bjWithAlpha6.alpha6 = 15.0;
    EXPECT_FALSE(excgrid::MakeD3ParameterSet(bjWithAlpha6, D3Damping::kBeckeJohnson).has_value());

    LegacyD3Parameters bjWithRs8;
    bjWithRs8.rs8 = 2.0;
    EXPECT_FALSE(excgrid::MakeD3ParameterSet(bjWithRs8, D3Damping::kBeckeJohnson).has_value());

    LegacyD3Parameters bjWithAlpha8;
    bjWithAlpha8.alpha8 = 17.0;
    EXPECT_FALSE(excgrid::MakeD3ParameterSet(bjWithAlpha8, D3Damping::kBeckeJohnson).has_value());

    // The inactive defaults convert, in both directions.
    const auto zero = excgrid::MakeD3ParameterSet(LegacyD3Parameters{}, D3Damping::kZero);
    ASSERT_TRUE(zero.has_value());
    EXPECT_TRUE(std::holds_alternative<D3ZeroDampingParameters>(*zero));

    const auto bj = excgrid::MakeD3ParameterSet(LegacyD3Parameters{}, D3Damping::kBeckeJohnson);
    ASSERT_TRUE(bj.has_value());
    EXPECT_TRUE(std::holds_alternative<D3BeckeJohnsonParameters>(*bj));
}

TEST(D3TypedTest, ThePresetsReproduceTheCapturedBits) {
    for (const PresetRow& row : kPresetRows)
    {
        const auto preset = excgrid::D3Preset(row.name, static_cast<D3Damping>(row.damping));
        ASSERT_TRUE(preset.has_value()) << row.name;

        const LegacyD3Parameters view = excgrid::AsLegacyD3Parameters(*preset);
        const std::array<double, 8> fields = {
            view.s6, view.s8, view.rs6, view.alpha6, view.rs8, view.alpha8, view.a1, view.a2};

        for (std::size_t i = 0; i < fields.size(); ++i)
        {
            EXPECT_EQ(Bits(fields[i]), row.bits[i]) << row.name << " field " << i;
        }
    }
}

TEST(D3TypedTest, TheTypedEvaluationIsBitwiseTheLegacyEvaluation) {
    const excgrid::Geometry geometry = Water();

    for (const auto& [name, damping] :
         {std::pair<std::string_view, D3Damping>{"b3lyp", D3Damping::kZero},
          std::pair<std::string_view, D3Damping>{"pbe", D3Damping::kBeckeJohnson}})
    {
        const auto preset = excgrid::D3Preset(name, damping);
        ASSERT_TRUE(preset.has_value());

        for (const int order : {0, 1, 2})
        {
            const excgrid::D3Request request{order};
            const auto typed = excgrid::D3Evaluate(geometry, *preset, request);
            const auto legacy = excgrid::D3Evaluate(
                geometry, excgrid::AsLegacyD3Parameters(*preset), damping, request);
            ASSERT_TRUE(typed.has_value());
            ASSERT_TRUE(legacy.has_value());

            EXPECT_EQ(Bits(typed->energy), Bits(legacy->energy)) << name << " order " << order;
            ASSERT_EQ(typed->gradient.size(), legacy->gradient.size());

            for (std::size_t a = 0; a < typed->gradient.size(); ++a)
            {
                for (std::size_t k = 0; k < 3; ++k)
                {
                    EXPECT_EQ(Bits(typed->gradient[a][k]), Bits(legacy->gradient[a][k]))
                        << name << " atom " << a << " component " << k;
                }
            }

            ASSERT_EQ(typed->hessian.size(), legacy->hessian.size());

            for (std::size_t i = 0; i < typed->hessian.size(); ++i)
            {
                EXPECT_EQ(Bits(typed->hessian[i]), Bits(legacy->hessian[i]))
                    << name << " hessian entry " << i;
            }
        }
    }
}
