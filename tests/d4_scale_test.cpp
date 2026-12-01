// The D4 counted-scale rule (X-T8): the pair count is the unordered-pair
// number, the triple count follows the evaluation's three-pair 40 Bohr cutoff,
// and the result and scratch sizes are the evaluation's own.

#include "excgrid/geometry.hpp"
#include "excgrid/internal/d4_scale.hpp"

#include <gtest/gtest.h>

#include <cmath>
#include <cstddef>

namespace {

excgrid::Geometry LineOfAtoms() {
    excgrid::Geometry geometry;

    for (const double x : {0.0, 10.0, 20.0, 100.0})
    {
        geometry.atoms.push_back({18, {x, 0.0, 0.0}});
    }

    return geometry;
}

std::size_t BruteForceTriples(const excgrid::Geometry& geometry) {
    constexpr double kCutoff = 40.0;
    const std::size_t n = geometry.atoms.size();
    std::size_t count = 0;

    const auto distance = [&](std::size_t first, std::size_t second) {
        const std::array<double, 3>& a = geometry.atoms[first].position;
        const std::array<double, 3>& b = geometry.atoms[second].position;
        const double dx = a[0] - b[0];
        const double dy = a[1] - b[1];
        const double dz = a[2] - b[2];
        return std::sqrt(dx * dx + dy * dy + dz * dz);
    };

    for (std::size_t a = 0; a + 2 < n; ++a)
    {
        for (std::size_t b = a + 1; b + 1 < n; ++b)
        {
            for (std::size_t c = b + 1; c < n; ++c)
            {
                if (distance(a, b) < kCutoff && distance(b, c) < kCutoff
                    && distance(c, a) < kCutoff)
                {
                    ++count;
                }
            }
        }
    }

    return count;
}

} // namespace

TEST(D4ScaleTest, TheCountsFollowTheEvaluationsRules) {
    const excgrid::Geometry geometry = LineOfAtoms();
    const excgrid::internal::D4CountedScale scale =
        excgrid::internal::CountD4Scale(geometry, 1);

    EXPECT_EQ(scale.atoms, 4u);
    EXPECT_EQ(scale.pairs, 6u);
    EXPECT_EQ(scale.countedTriples, BruteForceTriples(geometry));
    EXPECT_EQ(scale.countedTriples, 1u);
    EXPECT_EQ(scale.chargeSystemRows, 5u);
    EXPECT_EQ(scale.factorisations, 1u);
    EXPECT_EQ(scale.triangularSolves, 1u);
    EXPECT_GT(scale.coreBytes, 0u);
    EXPECT_EQ(scale.tripleScratchBytes, 2u * 4u * 4u * sizeof(double));
    EXPECT_EQ(scale.resultBytes, 3u * 4u * sizeof(double));
    EXPECT_EQ(scale.peakBytes, scale.coreBytes + scale.tripleScratchBytes + scale.resultBytes);
}

TEST(D4ScaleTest, TheHessianResultIsNineNSquared) {
    const excgrid::Geometry geometry = LineOfAtoms();
    const excgrid::internal::D4CountedScale scale =
        excgrid::internal::CountD4Scale(geometry, 2);

    EXPECT_EQ(scale.resultBytes, 9u * 4u * 4u * sizeof(double));
    EXPECT_EQ(scale.triangularSolves, 1u + 3u * 4u);
}

TEST(D4ScaleTest, AnEmptyGeometryCountsNothing) {
    const excgrid::internal::D4CountedScale scale =
        excgrid::internal::CountD4Scale(excgrid::Geometry{}, 1);

    EXPECT_EQ(scale.atoms, 0u);
    EXPECT_EQ(scale.pairs, 0u);
    EXPECT_EQ(scale.countedTriples, 0u);
    EXPECT_EQ(scale.peakBytes, 0u);
}

// The triple stream's invariant: one record is alive at a time whatever the
// counted triple count, and the passes equal the counted triples (the same
// cutoff and pair admission, so the record's counts and the stream agree).
TEST(D4ScaleTest, TheTripleStreamIsOneRecordAtATime) {
    const auto parameters = excgrid::D4Preset("pbe");
    ASSERT_TRUE(parameters.has_value());

    const excgrid::Geometry geometry = LineOfAtoms();
    const excgrid::internal::D4CountedScale scale =
        excgrid::internal::CountD4Scale(geometry, 2);
    const excgrid::internal::D4TripleStream stream =
        excgrid::internal::CountD4TripleStream(geometry, *parameters, 0.0);

    EXPECT_GT(scale.countedTriples, 0u);
    EXPECT_EQ(stream.peakLiveRecords, 1u);
    EXPECT_EQ(stream.passes, scale.countedTriples);
}
