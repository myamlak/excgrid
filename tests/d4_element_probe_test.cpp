// The all-element D4 probe against the committed dftd4 4.3.1 oracle: every
// element the reference data supports (Z = 1..85) in five environments each,
// PBE-D4 with the three-body term on and neutral geometries.  The bar is 1e-6
// relative on the energy; the reference conventions the probe covers are the
// count column, the zero clip, the secondary-system index and the secondary
// reference charge, so a convention that drifts shows up for the elements it
// moves long before the 54 fixtures can see it.

#include "excgrid/d4.hpp"

#include "data/generated/d4_element_probe_oracle.hpp"

#include <gtest/gtest.h>

#include <cmath>
#include <cstdio>

namespace {

TEST(D4ElementProbeTest, EveryElementMatchesTheReferenceWithinTheBar) {
    EXPECT_EQ(excgrid::test::kElementProbeCount, 425u);

    const auto parameters = excgrid::D4Preset("pbe");
    ASSERT_TRUE(parameters.has_value());

    double worst = 0.0;
    const char* worstTag = "";
    int worstElement = 0;

    for (std::size_t row = 0; row < excgrid::test::kElementProbeCount; ++row)
    {
        const excgrid::test::ElementProbeRow& probe = excgrid::test::kElementProbe[row];

        excgrid::Geometry geometry;

        for (int atom = 0; atom < probe.atomCount; ++atom)
        {
            geometry.atoms.push_back(
                {probe.atomicNumbers[atom],
                 {probe.positions[3 * atom], probe.positions[3 * atom + 1],
                  probe.positions[3 * atom + 2]}});
        }

        const auto result =
            excgrid::D4Evaluate(geometry, *parameters, excgrid::D4Request{0, true, 0.0});
        ASSERT_TRUE(result.has_value()) << "row " << row << " " << probe.tag;

        const double relative = std::abs(result->energy - probe.energy) / std::abs(probe.energy);

        if (relative > worst)
        {
            worst = relative;
            worstTag = probe.tag;
            worstElement = probe.atomicNumbers[0];
        }

        EXPECT_LT(relative, 1e-6) << "Z = " << probe.atomicNumbers[0] << " " << probe.tag;
    }

    std::printf("d4-element-probe worst %.3e at Z = %d %s\n", worst, worstElement, worstTag);
}

TEST(D4ElementProbeTest, TheProbeCoversEveryElementInEveryEnvironment) {
    int counts[86] = {};

    for (std::size_t row = 0; row < excgrid::test::kElementProbeCount; ++row)
    {
        const excgrid::test::ElementProbeRow& probe = excgrid::test::kElementProbe[row];
        ASSERT_GE(probe.atomicNumbers[0], 1);
        ASSERT_LE(probe.atomicNumbers[0], 85);
        counts[probe.atomicNumbers[0]] += 1;
    }

    for (int element = 1; element <= 85; ++element)
    {
        EXPECT_EQ(counts[element], 5) << "Z = " << element;
    }
}

} // namespace
