// The operation counters observe the evaluation's real loop, factorisation and
// solve sites: a small triangle pins the definitions (candidates, rejects,
// accumulated terms per family, the charge system's factorisation and solves)
// and the structural zeros (D3 has no charge model and no three-body term; a
// three-body-disabled D4 evaluation visits no triple).  A geometry placed
// between the model cutoffs and the counting policy pins that the raised
// cutoff requests move the visited and accumulated work, not only the numbers.

#include <excgrid/d4.hpp>
#include <excgrid/dispersion.hpp>
#include <excgrid/internal/dispersion_counts.hpp>

#include <gtest/gtest.h>

#include <cstdint>

namespace {

excgrid::Geometry Triangle() {
    excgrid::Geometry geometry;
    geometry.atoms.push_back({18, {0.0, 0.0, 0.0}});
    geometry.atoms.push_back({18, {4.0, 0.0, 0.0}});
    geometry.atoms.push_back({18, {2.0, 3.2, 0.0}});
    return geometry;
}

} // namespace

TEST(DispersionCountsTest, TheD4CountersObserveTheRealSites) {
    const excgrid::Geometry geometry = Triangle();
    const auto parameters = excgrid::D4Preset("pbe");
    ASSERT_TRUE(parameters.has_value());

    excgrid::internal::DispersionOperationCounts counts;
    const auto result =
        excgrid::internal::D4EvaluateCounted(geometry, *parameters, excgrid::D4Request{},
                                             counts);
    ASSERT_TRUE(result.has_value());

    // Three unordered pairs, all inside the pair cutoff and all accumulated;
    // one triple, admitted by the three-body cutoff.
    EXPECT_EQ(counts.pairCandidates, 3u);
    EXPECT_EQ(counts.pairCutoffRejects, 0u);
    EXPECT_EQ(counts.pairTermsAccumulated, 3u);
    EXPECT_EQ(counts.d4TwoBodyPairAccumulations, 3u);
    EXPECT_EQ(counts.tripleCandidates, 1u);
    EXPECT_EQ(counts.tripleTermsAccumulated, 1u);
    EXPECT_EQ(counts.d4AtmTripletAccumulations, 1u);

    // The charge model: one factorisation of the n x n kernel (the charge
    // constraint is eliminated against the two solves), all of order n.
    ASSERT_EQ(counts.choleskyOrders.size(), 1u);
    EXPECT_EQ(counts.choleskyOrders[0], 3u);
    EXPECT_EQ(counts.triangularSolveCalls, 2u);
    ASSERT_EQ(counts.solveOrders.size(), 2u);
    EXPECT_EQ(counts.solveOrders[0], 3u);

    // D3 counters sit at zero in a D4 evaluation: the families are per model.
    EXPECT_EQ(counts.d3C6PairAccumulations, 0u);
}

TEST(DispersionCountsTest, TheThreeBodySwitchChangesTheTripleCounters) {
    const excgrid::Geometry geometry = Triangle();
    const auto parameters = excgrid::D4Preset("pbe");
    ASSERT_TRUE(parameters.has_value());

    excgrid::internal::DispersionOperationCounts enabledCounts;
    const auto enabled = excgrid::internal::D4EvaluateCounted(geometry, *parameters,
                                                              excgrid::D4Request{}, enabledCounts);
    ASSERT_TRUE(enabled.has_value());

    excgrid::D4Request request;
    request.threeBody = false;

    excgrid::internal::DispersionOperationCounts counts;
    const auto result =
        excgrid::internal::D4EvaluateCounted(geometry, *parameters, request, counts);
    ASSERT_TRUE(result.has_value());

    EXPECT_EQ(enabledCounts.tripleTermsAccumulated, 1u);
    EXPECT_EQ(counts.tripleCandidates, 0u);
    EXPECT_EQ(counts.tripleTermsAccumulated, 0u);
    EXPECT_EQ(counts.pairTermsAccumulated, 3u);
    // The switch removes a real energy term, not just the counters.
    EXPECT_NE(enabled->energy, result->energy);
}

TEST(DispersionCountsTest, TheD3CountersObserveThePairLoopOnly) {
    const excgrid::Geometry geometry = Triangle();
    const auto parameters = excgrid::D3Preset("pbe");
    ASSERT_TRUE(parameters.has_value());

    excgrid::internal::DispersionOperationCounts counts;
    const auto result =
        excgrid::internal::D3EvaluateCounted(geometry, *parameters, excgrid::D3Request{}, counts);
    ASSERT_TRUE(result.has_value());

    EXPECT_EQ(counts.pairCandidates, 3u);
    EXPECT_EQ(counts.pairCutoffRejects, 0u);
    EXPECT_EQ(counts.pairTermsAccumulated, 3u);
    EXPECT_EQ(counts.d3C6PairAccumulations, 3u);
    EXPECT_EQ(counts.d3C8PairAccumulations, 3u);

    // Structural zeros: D3 has no charge model and no three-body term.
    EXPECT_TRUE(counts.choleskyOrders.empty());
    EXPECT_EQ(counts.triangularSolveCalls, 0u);
    EXPECT_EQ(counts.tripleCandidates, 0u);
}

TEST(DispersionCountsTest, ThePairCutoffRejectsAreCounted) {
    excgrid::Geometry geometry;
    geometry.atoms.push_back({18, {0.0, 0.0, 0.0}});
    geometry.atoms.push_back({18, {2100.0, 0.0, 0.0}});

    const auto parameters = excgrid::D3Preset("pbe");
    ASSERT_TRUE(parameters.has_value());

    excgrid::internal::DispersionOperationCounts counts;
    const auto result =
        excgrid::internal::D3EvaluateCounted(geometry, *parameters, excgrid::D3Request{}, counts);
    ASSERT_TRUE(result.has_value());

    EXPECT_EQ(counts.pairCandidates, 1u);
    EXPECT_EQ(counts.pairCutoffRejects, 1u);
    EXPECT_EQ(counts.pairTermsAccumulated, 0u);
}

TEST(DispersionCountsTest, TheCutoffRequestsMoveTheVisitedWork) {
    // D4: an equilateral argon triangle of side 50 Bohr sits inside the raised
    // counting cutoff (60 angstrom = 113.4 Bohr) but outside the model's 40
    // Bohr default, so the same geometry visits one triple either way and
    // accumulates it only under the raised policy.
    excgrid::Geometry triangle;
    triangle.atoms.push_back({18, {0.0, 0.0, 0.0}});
    triangle.atoms.push_back({18, {50.0, 0.0, 0.0}});
    triangle.atoms.push_back({18, {25.0, 43.3012701892219317, 0.0}});

    const auto d4 = excgrid::D4Preset("pbe");
    ASSERT_TRUE(d4.has_value());

    excgrid::internal::DispersionOperationCounts modelCounts;
    const auto model = excgrid::internal::D4EvaluateCounted(triangle, *d4, excgrid::D4Request{},
                                                            modelCounts);
    ASSERT_TRUE(model.has_value());
    EXPECT_EQ(modelCounts.tripleCandidates, 1u);
    EXPECT_EQ(modelCounts.tripleCutoffRejects, 1u);
    EXPECT_EQ(modelCounts.tripleTermsAccumulated, 0u);

    excgrid::D4Request raised;
    raised.threeBodyCutoffBohr = 60.0 * 1.8897261246257702;

    excgrid::internal::DispersionOperationCounts raisedCounts;
    const auto counted = excgrid::internal::D4EvaluateCounted(triangle, *d4, raised, raisedCounts);
    ASSERT_TRUE(counted.has_value());
    EXPECT_EQ(raisedCounts.tripleCandidates, 1u);
    EXPECT_EQ(raisedCounts.tripleCutoffRejects, 0u);
    EXPECT_EQ(raisedCounts.tripleTermsAccumulated, 1u);
    EXPECT_NE(model->energy, counted->energy);

    // D3: two argon atoms 60 Bohr apart sit outside the model's 2000 Bohr^2
    // pair cutoff and inside the raised counting policy.
    excgrid::Geometry pair;
    pair.atoms.push_back({18, {0.0, 0.0, 0.0}});
    pair.atoms.push_back({18, {60.0, 0.0, 0.0}});

    const auto d3 = excgrid::D3Preset("pbe");
    ASSERT_TRUE(d3.has_value());

    excgrid::internal::DispersionOperationCounts d3ModelCounts;
    const auto d3Model = excgrid::internal::D3EvaluateCounted(pair, *d3, excgrid::D3Request{},
                                                              d3ModelCounts);
    ASSERT_TRUE(d3Model.has_value());
    EXPECT_EQ(d3ModelCounts.pairCandidates, 1u);
    EXPECT_EQ(d3ModelCounts.pairCutoffRejects, 1u);
    EXPECT_EQ(d3ModelCounts.pairTermsAccumulated, 0u);

    excgrid::D3Request raisedPair;
    const double cutoff = 60.0 * 1.8897261246257702;
    raisedPair.pairCutoffSquaredBohr = cutoff * cutoff;

    excgrid::internal::DispersionOperationCounts d3CountedCounts;
    const auto d3Counted = excgrid::internal::D3EvaluateCounted(pair, *d3, raisedPair,
                                                                d3CountedCounts);
    ASSERT_TRUE(d3Counted.has_value());
    EXPECT_EQ(d3CountedCounts.pairCandidates, 1u);
    EXPECT_EQ(d3CountedCounts.pairCutoffRejects, 0u);
    EXPECT_EQ(d3CountedCounts.pairTermsAccumulated, 1u);
    EXPECT_NE(d3Model->energy, d3Counted->energy);
}
