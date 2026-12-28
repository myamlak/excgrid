// Spin-polarised interval-tier point bounds and path remainder routing.

#include "../generated/spin_lda_energy.hpp"
#include "../generated/spin_pbe_correlation.hpp"
#include "excgrid/error.hpp"
#include "excgrid/interval/taylor2.hpp"
#include "excgrid/xc_remainder.hpp"
#include "excgrid/xc_spin_remainder.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <gtest/gtest.h>
#include <limits>
#include <random>
#include <string_view>

namespace {

using excgrid::ErrorCode;
using excgrid::RemainderBound;
using excgrid::RemainderBoundOptions;
using excgrid::SpinEdgeGuard;
using excgrid::SpinRemainderDirection;
using excgrid::XcSpinEdgeRefusalName;
using excgrid::XcSpinEvaluationBounds;
using excgrid::XcSpinPointEvaluationBounds;
using excgrid::XcSpinRemainderLowerBound;
using excgrid::XcSpinRemainderLowerBoundBatch;
using excgrid::XcSpinRemainderReasonName;
using excgrid::XcSpinSigmaBounds;
using excgrid::numeric::Interval;
using excgrid::numeric::Taylor2;

SpinEdgeGuard DefaultGuard() noexcept {
    return SpinEdgeGuard{1, 1, 0.0, 0.0, 0.0};
}

bool Contains(const Interval& interval, double value, double tolerance = 0.0) {
    return interval.lo <= value + tolerance && interval.hi >= value - tolerance;
}

struct DoubleDerivatives {
    double e;
    double vA;
    double vB;
    double vG;
    double fAA;
    double fAB;
    double fBB;
    double fAG;
    double fBG;
    double fGG;
};

template <class Evaluate>
DoubleDerivatives DirectThreePass(Evaluate evaluate, double rhoA, double rhoB, double gamma) {
    using T = Taylor2<double, 2>;
    const T ab = evaluate(T::Variable(rhoA, 0), T::Variable(rhoB, 1), T(gamma));
    const T ag = evaluate(T::Variable(rhoA, 0), T(rhoB), T::Variable(gamma, 1));
    const T bg = evaluate(T(rhoA), T::Variable(rhoB, 0), T::Variable(gamma, 1));
    return {ab.c[0],
            ab.c[T::Index(1, 0)],
            ab.c[T::Index(0, 1)],
            ag.c[T::Index(0, 1)],
            2.0 * ab.c[T::Index(2, 0)],
            ab.c[T::Index(1, 1)],
            2.0 * ab.c[T::Index(0, 2)],
            ag.c[T::Index(1, 1)],
            bg.c[T::Index(1, 1)],
            2.0 * ag.c[T::Index(0, 2)]};
}

TEST(XcSpinPointBounds, FixturesAndDerivativesAreEnclosed) {
    const auto bounds =
        XcSpinPointEvaluationBounds("pbe_c", 0.6, 0.4, 0.025, 0.0, 0.025, DefaultGuard());
    ASSERT_TRUE(bounds.has_value());
    EXPECT_EQ(bounds->spinBranch, excgrid::kXcSpinBranchTwoSpin);
    EXPECT_TRUE(bounds->energyDensity.IsFinite());
    EXPECT_LE(bounds->energyDensity.lo, -0.0700442468596988982);
    EXPECT_GE(bounds->energyDensity.hi, -0.0700442468596988982);
    const DoubleDerivatives direct = DirectThreePass(
        [](auto x, auto y, auto g) {
            return excgrid::generated::PbeCorrelationEnergySpin(x, y, g);
        },
        0.6,
        0.4,
        0.05);
    const double tol = 1e-10;
    EXPECT_TRUE(Contains(bounds->energyDensity, direct.e, tol));
    EXPECT_TRUE(Contains(bounds->vRhoA, direct.vA, tol));
    EXPECT_TRUE(Contains(bounds->vRhoB, direct.vB, tol));
    EXPECT_TRUE(Contains(bounds->vGamma, direct.vG, tol));
    EXPECT_TRUE(Contains(bounds->fRhoARhoA, direct.fAA, tol));
    EXPECT_TRUE(Contains(bounds->fRhoARhoB, direct.fAB, tol));
    EXPECT_TRUE(Contains(bounds->fRhoBRhoB, direct.fBB, tol));
    EXPECT_TRUE(Contains(bounds->fRhoAGamma, direct.fAG, tol));
    EXPECT_TRUE(Contains(bounds->fRhoBGamma, direct.fBG, tol));
    EXPECT_TRUE(Contains(bounds->fGammaGamma, direct.fGG, tol));
}

TEST(XcSpinPointBounds, SigmaMappingRestoresTheFactorTwo) {
    const auto bounds =
        XcSpinPointEvaluationBounds("pbe_c", 0.6, 0.4, 0.25, 0.0, 0.25, DefaultGuard());
    ASSERT_TRUE(bounds.has_value());
    const auto sigma = XcSpinSigmaBounds(*bounds);
    EXPECT_EQ(sigma.vSigmaAA.lo, sigma.vSigmaBB.lo);
    EXPECT_EQ(sigma.vSigmaAA.hi, sigma.vSigmaBB.hi);
    EXPECT_DOUBLE_EQ(sigma.vSigmaAB.lo, (2.0 * bounds->vGamma).lo);
    EXPECT_DOUBLE_EQ(sigma.vSigmaAB.hi, (2.0 * bounds->vGamma).hi);
    EXPECT_DOUBLE_EQ(sigma.fRhoASigmaAB.lo, (2.0 * bounds->fRhoAGamma).lo);
    EXPECT_DOUBLE_EQ(sigma.fSigmaABSigmaAB.lo, (4.0 * bounds->fGammaGamma).lo);
    EXPECT_DOUBLE_EQ(sigma.fSigmaABSigmaAB.hi, (4.0 * bounds->fGammaGamma).hi);
    EXPECT_EQ(sigma.fSigmaAASigmaAB.lo, sigma.fSigmaABSigmaAA.lo);
    EXPECT_EQ(sigma.energyDensity.lo, bounds->energyDensity.lo);
}

TEST(XcSpinPointBounds, SpinSwapIsBitwiseAfterCanonicalisation) {
    const SpinEdgeGuard guard{1, 1, 0.02, 1e-3, 2e-3};
    for (const std::string_view name : {"slater", "vwn5", "vwn3", "pw92", "svwn", "spw92", "pbe_c"})
    {
        const auto original = XcSpinPointEvaluationBounds(name, 0.6, 0.4, 0.25, 0.05, 0.15, guard);
        const auto swapped = XcSpinPointEvaluationBounds(
            name,
            0.4,
            0.6,
            0.15,
            0.05,
            0.25,
            SpinEdgeGuard{
                guard.rankB, guard.rankA, guard.perturbationScale, guard.psiNormB, guard.psiNormA});
        ASSERT_TRUE(original.has_value()) << name;
        ASSERT_TRUE(swapped.has_value()) << name;
        EXPECT_EQ(original->spinBranch, swapped->spinBranch) << name;
        EXPECT_EQ(original->energyDensity.lo, swapped->energyDensity.lo) << name;
        EXPECT_EQ(original->energyDensity.hi, swapped->energyDensity.hi) << name;
        EXPECT_EQ(original->vRhoA.lo, swapped->vRhoB.lo) << name;
        EXPECT_EQ(original->vRhoB.lo, swapped->vRhoA.lo) << name;
        EXPECT_EQ(original->vGamma.lo, swapped->vGamma.lo) << name;
        EXPECT_EQ(original->fRhoARhoA.lo, swapped->fRhoBRhoB.lo) << name;
        EXPECT_EQ(original->fRhoARhoB.lo, swapped->fRhoARhoB.lo) << name;
        EXPECT_EQ(original->fRhoAGamma.lo, swapped->fRhoBGamma.lo) << name;
        EXPECT_EQ(original->fGammaGamma.lo, swapped->fGammaGamma.lo) << name;
    }
}

TEST(XcSpinPointBounds, OneSpinBranchAndFixtures) {
    const auto oneBEmpty = XcSpinPointEvaluationBounds(
        "pbe_c", 1.0, 0.0, 0.05, 0.0, 0.0, SpinEdgeGuard{1, 0, 0, 0, 0});
    const auto oneAEmpty = XcSpinPointEvaluationBounds(
        "pbe_c", 0.0, 1.0, 0.0, 0.0, 0.05, SpinEdgeGuard{0, 1, 0, 0, 0});
    ASSERT_TRUE(oneBEmpty.has_value());
    ASSERT_TRUE(oneAEmpty.has_value());
    EXPECT_EQ(oneBEmpty->spinBranch, excgrid::kXcSpinBranchOneSpinA);
    EXPECT_EQ(oneAEmpty->spinBranch, excgrid::kXcSpinBranchOneSpinB);
    EXPECT_EQ(oneBEmpty->energyDensity.lo, oneAEmpty->energyDensity.lo);
    EXPECT_EQ(oneBEmpty->vRhoA.lo, oneAEmpty->vRhoB.lo);
    EXPECT_EQ(oneBEmpty->vRhoB.lo, 0.0);
    EXPECT_EQ(oneAEmpty->vRhoA.lo, 0.0);
    EXPECT_LE(oneBEmpty->energyDensity.lo, -0.0372611100765838343 + 1e-12);
    EXPECT_GE(oneBEmpty->energyDensity.hi, -0.0372611100765838343 - 1e-12);
    const auto ldaOne =
        XcSpinPointEvaluationBounds("vwn5", 1.0, 0.0, 0.0, 0.0, 0.0, SpinEdgeGuard{1, 0, 0, 0, 0});
    ASSERT_TRUE(ldaOne.has_value());
    EXPECT_LE(ldaOne->energyDensity.lo, -0.0373592113165607127 + 1e-12);
    EXPECT_GE(ldaOne->energyDensity.hi, -0.0373592113165607127 - 1e-12);
}

TEST(XcSpinPointBounds, SpinEdgeRefusalsAndTinyMinority) {
    const auto nodal =
        XcSpinPointEvaluationBounds("pbe_c", 1.0, 0.0, 0.0, 0.0, 0.0, DefaultGuard());
    ASSERT_FALSE(nodal.has_value());
    EXPECT_EQ(nodal.error(), ErrorCode::kSpinEdgeB);
    EXPECT_EQ(XcSpinEdgeRefusalName(nodal.error()), "xc.remainder.spin-edge.B");
    const auto nodalA =
        XcSpinPointEvaluationBounds("pbe_c", 0.0, 1.0, 0.0, 0.0, 0.0, DefaultGuard());
    ASSERT_FALSE(nodalA.has_value());
    EXPECT_EQ(nodalA.error(), ErrorCode::kSpinEdgeA);
    EXPECT_EQ(XcSpinEdgeRefusalName(nodalA.error()), "xc.remainder.spin-edge.A");
    const auto guardB = XcSpinPointEvaluationBounds(
        "pbe_c", 0.6, 0.4, 0.0, 0.0, 0.0, SpinEdgeGuard{1, 1, 1.0, 0.1, 0.7});
    ASSERT_FALSE(guardB.has_value());
    EXPECT_EQ(guardB.error(), ErrorCode::kSpinEdgeB);
    const auto guardA = XcSpinPointEvaluationBounds(
        "pbe_c", 0.6, 0.4, 0.0, 0.0, 0.0, SpinEdgeGuard{1, 1, 1.0, 0.8, 0.1});
    ASSERT_FALSE(guardA.has_value());
    EXPECT_EQ(guardA.error(), ErrorCode::kSpinEdgeA);
    const auto tiny = XcSpinPointEvaluationBounds(
        "pbe_c", 1.0 - 1e-16, 1e-16, 0.125, 0.0, 0.125, SpinEdgeGuard{1, 1, 1e-2, 1e-2, 1e-12});
    ASSERT_TRUE(tiny.has_value());
    EXPECT_EQ(tiny->spinBranch, excgrid::kXcSpinBranchTwoSpin);
    EXPECT_TRUE(tiny->energyDensity.IsFinite());
    EXPECT_TRUE(tiny->fRhoBRhoB.IsFinite());
}

TEST(XcSpinPointBounds, BothEmptyAndInvalidDomains) {
    const auto empty =
        XcSpinPointEvaluationBounds("pbe_c", 0.0, 0.0, 0.0, 0.0, 0.0, SpinEdgeGuard{0, 0, 0, 0, 0});
    ASSERT_TRUE(empty.has_value());
    EXPECT_EQ(empty->spinBranch, excgrid::kXcSpinBranchEmpty);
    EXPECT_EQ(empty->energyDensity.lo, 0.0);
    EXPECT_EQ(empty->fGammaGamma.hi, 0.0);
    const auto unsupported =
        XcSpinPointEvaluationBounds("pbe", 0.5, 0.5, 0.0, 0.0, 0.0, DefaultGuard());
    ASSERT_FALSE(unsupported.has_value());
    EXPECT_EQ(unsupported.error(), ErrorCode::kUnsupported);
    const auto unknown =
        XcSpinPointEvaluationBounds("nope", 0.5, 0.5, 0.0, 0.0, 0.0, DefaultGuard());
    ASSERT_FALSE(unknown.has_value());
    EXPECT_EQ(unknown.error(), ErrorCode::kUnknownFunctional);
    const auto negative =
        XcSpinPointEvaluationBounds("pbe_c", -0.5, 0.5, 0.0, 0.0, 0.0, DefaultGuard());
    ASSERT_FALSE(negative.has_value());
    EXPECT_EQ(negative.error(), ErrorCode::kInvalidArgument);
    const auto badGamma =
        XcSpinPointEvaluationBounds("pbe_c", 0.5, 0.5, 0.1, -0.2, 0.1, DefaultGuard());
    ASSERT_FALSE(badGamma.has_value());
    EXPECT_EQ(badGamma.error(), ErrorCode::kInvalidArgument);
}

TEST(XcSpinPointBounds, Taylor2IsBivariateAndThreePassesFillTheHessian) {
    static_assert(Taylor2<Interval, 2>::kSize == 6);
    const auto bounds =
        XcSpinPointEvaluationBounds("pbe_c", 0.37, 0.41, 0.2, 0.03, 0.15, DefaultGuard());
    ASSERT_TRUE(bounds.has_value());
    const DoubleDerivatives direct = DirectThreePass(
        [](auto x, auto y, auto g) {
            return excgrid::generated::PbeCorrelationEnergySpin(x, y, g);
        },
        0.37,
        0.41,
        0.2 + 2.0 * 0.03 + 0.15);
    EXPECT_TRUE(Contains(bounds->fRhoARhoB, direct.fAB, 1e-10));
    EXPECT_TRUE(Contains(bounds->fRhoAGamma, direct.fAG, 1e-10));
    EXPECT_TRUE(Contains(bounds->fRhoBGamma, direct.fBG, 1e-10));
    EXPECT_TRUE(Contains(bounds->fGammaGamma, direct.fGG, 1e-10));
}

TEST(XcSpinRemainderApi, ValidationBatchAndVersion) {
    SpinRemainderDirection direction{1e-4, 1e-4, 1e-4, 1e-4, 1e-4, 1e-4, std::sqrt(0.5)};
    const auto one = XcSpinRemainderLowerBound("pbe_c", 0.6, 0.4, 0.5, direction, DefaultGuard());
    ASSERT_TRUE(one.has_value());
    EXPECT_EQ(one->route, excgrid::kRemainderRoutePathJet);
    EXPECT_EQ(one->reason, excgrid::kRemainderReasonNone);
    EXPECT_TRUE(std::isfinite(one->lower));
    EXPECT_LE(one->lower, 0.0);

    const double rhoA[2] = {0.6, 0.7};
    const double rhoB[2] = {0.4, 0.3};
    const double gamma[2] = {0.5, 0.4};
    SpinRemainderDirection secondDirection = direction;
    secondDirection.gradNormTotal = std::sqrt(0.4);
    const SpinRemainderDirection directions[2] = {direction, secondDirection};
    const SpinEdgeGuard guards[2] = {DefaultGuard(), DefaultGuard()};
    RemainderBound out[2]{};
    const auto batch =
        XcSpinRemainderLowerBoundBatch("pbe_c", rhoA, rhoB, gamma, directions, guards, {}, out);
    ASSERT_TRUE(batch.has_value());
    const auto second =
        XcSpinRemainderLowerBound("pbe_c", 0.7, 0.3, 0.4, secondDirection, DefaultGuard());
    ASSERT_TRUE(second.has_value());
    EXPECT_EQ(out[0].lower, one->lower);
    EXPECT_EQ(out[1].lower, second->lower);

    RemainderBound small[1]{};
    EXPECT_EQ(XcSpinRemainderLowerBoundBatch("pbe_c",
                                             std::span<const double>(rhoA, 1),
                                             std::span<const double>(rhoB, 2),
                                             gamma,
                                             std::span<const SpinRemainderDirection>(directions, 2),
                                             guards,
                                             {},
                                             small)
                  .error(),
              ErrorCode::kInvalidArgument);
    EXPECT_EQ(XcSpinRemainderLowerBound("pbe", 0.6, 0.4, 0.5, direction, DefaultGuard()).error(),
              ErrorCode::kUnsupported);
    EXPECT_EQ(XcSpinRemainderLowerBound("nope", 0.6, 0.4, 0.5, direction, DefaultGuard()).error(),
              ErrorCode::kUnknownFunctional);
    EXPECT_EQ(XcSpinRemainderReasonName(excgrid::kRemainderReasonSpinEdgeA),
              "xc.remainder.spin-edge.A");
    EXPECT_EQ(XcSpinRemainderReasonName(excgrid::kRemainderReasonSpinEdgeB),
              "xc.remainder.spin-edge.B");
}

TEST(XcSpinRemainderApi, SpinSwapAndOneSpinRouting) {
    SpinRemainderDirection direction{1e-3, 2e-3, 4e-4, 6e-4, 1e-3, 2e-3, std::sqrt(0.5)};
    SpinRemainderDirection swapped{4e-4, 6e-4, 1e-3, 2e-3, 2e-3, 1e-3, std::sqrt(0.5)};
    const auto original =
        XcSpinRemainderLowerBound("pbe_c", 0.6, 0.4, 0.5, direction, DefaultGuard());
    const auto swap = XcSpinRemainderLowerBound("pbe_c", 0.4, 0.6, 0.5, swapped, DefaultGuard());
    ASSERT_TRUE(original.has_value());
    ASSERT_TRUE(swap.has_value());
    EXPECT_EQ(original->lower, swap->lower);
    EXPECT_EQ(original->route, swap->route);
    EXPECT_EQ(original->reason, swap->reason);
    EXPECT_EQ(original->segments, swap->segments);

    const SpinRemainderDirection oneDirection{1e-3, 2e-3, 0.0, 0.0, 1e-3, 0.0, std::sqrt(0.5)};
    const SpinRemainderDirection oneDirectionSwapped{
        0.0, 0.0, 1e-3, 2e-3, 0.0, 1e-3, std::sqrt(0.5)};
    const auto one = XcSpinRemainderLowerBound(
        "pbe_c", 0.6, 0.0, 0.5, oneDirection, SpinEdgeGuard{1, 0, 0.0, 0.0, 0.0});
    const auto oneSwap = XcSpinRemainderLowerBound(
        "pbe_c", 0.0, 0.6, 0.5, oneDirectionSwapped, SpinEdgeGuard{0, 1, 0.0, 0.0, 0.0});
    ASSERT_TRUE(one.has_value());
    ASSERT_TRUE(oneSwap.has_value());
    EXPECT_EQ(one->route, excgrid::kRemainderRoutePathJet);
    EXPECT_EQ(one->lower, oneSwap->lower);
    EXPECT_EQ(one->route, oneSwap->route);
}

TEST(XcSpinRemainderApi, EdgeBoxAndEmptyRefusals) {
    const SpinRemainderDirection direction{1e-3, 1e-3, 1e-3, 1e-3, 1e-3, 1e-3, std::sqrt(0.5)};
    const auto nodal = XcSpinRemainderLowerBound("pbe_c", 0.6, 0.0, 0.5, direction, DefaultGuard());
    ASSERT_TRUE(nodal.has_value());
    EXPECT_EQ(nodal->route, excgrid::kRemainderRouteRefused);
    EXPECT_EQ(nodal->reason, excgrid::kRemainderReasonSpinEdgeB);
    EXPECT_EQ(XcSpinRemainderReasonName(nodal->reason), "xc.remainder.spin-edge.B");
    const auto nodalA =
        XcSpinRemainderLowerBound("pbe_c", 0.0, 0.6, 0.5, direction, DefaultGuard());
    ASSERT_TRUE(nodalA.has_value());
    EXPECT_EQ(nodalA->reason, excgrid::kRemainderReasonSpinEdgeA);

    SpinRemainderDirection boxEdge{0.6, 0.1, 1e-3, 1e-3, 1e-3, 1e-3, std::sqrt(0.5)};
    const auto box = XcSpinRemainderLowerBound("pbe_c", 0.6, 0.4, 0.5, boxEdge, DefaultGuard());
    ASSERT_TRUE(box.has_value());
    EXPECT_EQ(box->reason, excgrid::kRemainderReasonSpinEdgeA);
    SpinRemainderDirection boxEdgeB{1e-3, 1e-3, 0.4, 0.1, 1e-3, 1e-3, std::sqrt(0.5)};
    const auto boxB = XcSpinRemainderLowerBound("pbe_c", 0.6, 0.4, 0.5, boxEdgeB, DefaultGuard());
    ASSERT_TRUE(boxB.has_value());
    EXPECT_EQ(boxB->reason, excgrid::kRemainderReasonSpinEdgeB);

    const auto guardEdge = XcSpinRemainderLowerBound(
        "pbe_c", 0.6, 0.4, 0.5, direction, SpinEdgeGuard{1, 1, 1.0, 0.8, 0.1});
    ASSERT_TRUE(guardEdge.has_value());
    EXPECT_EQ(guardEdge->reason, excgrid::kRemainderReasonSpinEdgeA);

    SpinRemainderDirection badEmpty = direction;
    const auto invalidEmpty = XcSpinRemainderLowerBound(
        "pbe_c", 0.6, 0.0, 0.5, badEmpty, SpinEdgeGuard{1, 0, 0.0, 0.0, 0.0});
    ASSERT_FALSE(invalidEmpty.has_value());
    EXPECT_EQ(invalidEmpty.error(), ErrorCode::kInvalidArgument);

    const SpinRemainderDirection zero{};
    const auto empty =
        XcSpinRemainderLowerBound("pbe_c", 0.0, 0.0, 0.0, zero, SpinEdgeGuard{0, 0, 0.0, 0.0, 0.0});
    ASSERT_TRUE(empty.has_value());
    EXPECT_EQ(empty->lower, 0.0);
    EXPECT_EQ(empty->route, excgrid::kRemainderRoutePathJet);
}

TEST(XcSpinRemainderApi, SegmentsTopOrderAndZeroGammaAreFinite) {
    SpinRemainderDirection direction{1e-4, 2e-4, 1e-4, 3e-4, 1e-4, 2e-4, 0.0};
    const auto gammaZero =
        XcSpinRemainderLowerBound("pbe_c", 0.6, 0.4, 0.0, direction, DefaultGuard());
    ASSERT_TRUE(gammaZero.has_value());
    EXPECT_EQ(gammaZero->route, excgrid::kRemainderRoutePathJet);
    EXPECT_TRUE(std::isfinite(gammaZero->lower));
    double previous = gammaZero->lower;
    for (const int segments : {1, 2, 4, 8})
    {
        RemainderBoundOptions options;
        options.pathSegments = segments;
        options.maxPathSegments = segments;
        const auto bound =
            XcSpinRemainderLowerBound("pbe_c", 0.6, 0.4, 0.0, direction, DefaultGuard(), options);
        ASSERT_TRUE(bound.has_value());
        EXPECT_EQ(bound->route, excgrid::kRemainderRoutePathJet);
        EXPECT_TRUE(std::isfinite(bound->lower));
        EXPECT_LE(bound->lower, 0.0);
        EXPECT_GE(bound->lower + 1e-12, previous);
        previous = bound->lower;
    }
    for (const int order : {3, 4, 5, 6})
    {
        RemainderBoundOptions options;
        options.topOrder = order;
        const auto bound =
            XcSpinRemainderLowerBound("pbe_c", 0.6, 0.4, 0.0, direction, DefaultGuard(), options);
        ASSERT_TRUE(bound.has_value());
        EXPECT_EQ(bound->route, excgrid::kRemainderRoutePathJet);
        EXPECT_TRUE(std::isfinite(bound->lower));
    }
    RemainderBoundOptions centred;
    centred.method = excgrid::kRemainderMethodCentred;
    const auto legacy =
        XcSpinRemainderLowerBound("pbe_c", 0.6, 0.4, 0.0, direction, DefaultGuard(), centred);
    ASSERT_TRUE(legacy.has_value());
    EXPECT_EQ(legacy->route, excgrid::kRemainderRouteCentred);
    EXPECT_TRUE(std::isfinite(legacy->lower));
}

// The remainder of the energy along one path of the box, from its expansion in t.
template <class Evaluate>
double PathRemainder(
    Evaluate evaluate, double rhoA, double rhoB, double gamma, const std::array<double, 4>& step) {
    using T = Taylor2<double, 2>;
    const T t = T::Variable(0.0, 0);
    const auto [rA, rB, x, y] = step;
    const T path =
        evaluate(T(rhoA) + T(rA) * t, T(rhoB) + T(rB) * t, T(gamma) + T(x) * t + T(y) * t * t);
    const T end = evaluate(T(rhoA + rA), T(rhoB + rB), T(gamma + x + y));
    return end.c[0] - path.c[0] - path.c[T::Index(1, 0)] - path.c[T::Index(2, 0)];
}

template <class Evaluate>
void ExpectRemaindersInside(const char* functional, bool gga, Evaluate evaluate) {
    SCOPED_TRACE(functional);
    constexpr double kGamma = 0.5;
    const double gradient = std::sqrt(kGamma);
    const SpinRemainderDirection direction{0.06, 0.05, 0.03, 0.04, 0.02, 0.03, gradient};
    std::mt19937_64 random(11);
    std::uniform_real_distribution<double> uniform(0.0, 1.0);
    double coarse = 0.0;

    for (const int segments : {4, 8, 32})
    {
        RemainderBoundOptions options;
        options.maxPathSegments = segments;
        const auto bound = XcSpinRemainderLowerBound(
            functional, 0.6, 0.4, kGamma, direction, DefaultGuard(), options);
        ASSERT_TRUE(bound.has_value());
        ASSERT_EQ(bound->route, excgrid::kRemainderRoutePathJet);
        EXPECT_LE(bound->segments, segments);

        // Cutting the path into more pieces never makes the bounds wider.
        const double width = bound->upper - bound->lower;
        EXPECT_TRUE(segments == 4 || width <= coarse);
        coarse = width;

        for (int sample = 0; sample < 500; ++sample)
        {
            const double b = direction.bA + direction.bB;
            const double length = b * uniform(random);
            const double cosine = 2.0 * uniform(random) - 1.0;
            const std::array<double, 4> step = {
                -direction.aAminus + (direction.aAminus + direction.aAplus) * uniform(random),
                -direction.aBminus + (direction.aBminus + direction.aBplus) * uniform(random),
                gga ? 2.0 * gradient * length * cosine : 0.0,
                gga ? length * length : 0.0};
            const double remainder = PathRemainder(evaluate, 0.6, 0.4, kGamma, step);
            EXPECT_GE(remainder, bound->lower - 1e-15);
            EXPECT_LE(remainder, bound->upper + 1e-15);
        }
    }
}

TEST(XcSpinRemainderApi, EveryFunctionalStaysInsideItsBounds) {
    namespace generated = excgrid::generated;
    ExpectRemaindersInside("slater", false, [](auto a, auto b, auto) {
        return generated::SlaterExchangeEnergySpin(a, b);
    });
    ExpectRemaindersInside("vwn5", false, [](auto a, auto b, auto) {
        return generated::Vwn5CorrelationEnergySpin(a, b);
    });
    ExpectRemaindersInside("vwn3", false, [](auto a, auto b, auto) {
        return generated::Vwn3CorrelationEnergySpin(a, b);
    });
    ExpectRemaindersInside("pw92", false, [](auto a, auto b, auto) {
        return generated::Pw92CorrelationEnergySpin(a, b);
    });
    ExpectRemaindersInside(
        "svwn", false, [](auto a, auto b, auto) { return generated::SvwnEnergySpin(a, b); });
    ExpectRemaindersInside(
        "spw92", false, [](auto a, auto b, auto) { return generated::Spw92EnergySpin(a, b); });
    ExpectRemaindersInside("pbe_c", true, [](auto a, auto b, auto gamma) {
        return generated::PbeCorrelationEnergySpin(a, b, gamma);
    });
}

TEST(XcSpinRemainderApi, NamesEveryReason) {
    EXPECT_EQ(XcSpinRemainderReasonName(excgrid::kRemainderReasonNone), "xc.remainder.none");
    EXPECT_EQ(XcSpinRemainderReasonName(excgrid::kRemainderReasonDensityBoundary),
              "xc.remainder.density-boundary");
    EXPECT_EQ(XcSpinRemainderReasonName(excgrid::kRemainderReasonNonFinite),
              "xc.remainder.non-finite");
    EXPECT_TRUE(XcSpinRemainderReasonName(200).empty());
    EXPECT_TRUE(XcSpinEdgeRefusalName(ErrorCode::kUnsupported).empty());
}

TEST(XcSpinRemainderApi, SpinEdgeGuardCoversMinimumPathDensity) {
    // Base point passes (1 < sqrt(10)) but the path minimum rho_A - aAminus =
    // 0.5 fails (1 > sqrt(0.5)).
    const auto edgeA = XcSpinRemainderLowerBound(
        "vwn5",
        10.0,
        1.0,
        0.0,
        SpinRemainderDirection{9.5, 0.001, 0.001, 0.001, 0.001, 0.001, 0.0},
        SpinEdgeGuard{1, 1, 1.0, 1.0, 0.2});
    ASSERT_TRUE(edgeA.has_value());
    EXPECT_EQ(edgeA->route, excgrid::kRemainderRouteRefused);
    EXPECT_EQ(edgeA->reason, excgrid::kRemainderReasonSpinEdgeA);

    // The B channel at its minimum density 1 - 0.8 = 0.2 fails although the
    // base point 0.6 < sqrt(1) passes.
    const auto edgeB = XcSpinRemainderLowerBound(
        "vwn5",
        10.0,
        1.0,
        0.0,
        SpinRemainderDirection{0.001, 0.001, 0.8, 0.001, 0.001, 0.001, 0.0},
        SpinEdgeGuard{1, 1, 1.0, 0.1, 0.6});
    ASSERT_TRUE(edgeB.has_value());
    EXPECT_EQ(edgeB->route, excgrid::kRemainderRouteRefused);
    EXPECT_EQ(edgeB->reason, excgrid::kRemainderReasonSpinEdgeB);

    // Swapped densities: canonicalisation moves the failing channel, but the
    // refusal is named for the original spin A.
    const auto swapped = XcSpinRemainderLowerBound(
        "vwn5",
        1.0,
        10.0,
        0.0,
        SpinRemainderDirection{0.8, 0.001, 0.001, 0.001, 0.001, 0.001, 0.0},
        SpinEdgeGuard{1, 1, 1.0, 0.6, 0.1});
    ASSERT_TRUE(swapped.has_value());
    EXPECT_EQ(swapped->route, excgrid::kRemainderRouteRefused);
    EXPECT_EQ(swapped->reason, excgrid::kRemainderReasonSpinEdgeA);

    // One-spin active channels: A populated, then the swapped B-populated case.
    const auto oneA =
        XcSpinRemainderLowerBound("vwn5",
                                  10.0,
                                  0.0,
                                  0.0,
                                  SpinRemainderDirection{9.5, 0.001, 0.0, 0.0, 0.001, 0.0, 0.0},
                                  SpinEdgeGuard{1, 0, 1.0, 1.0, 0.0});
    ASSERT_TRUE(oneA.has_value());
    EXPECT_EQ(oneA->route, excgrid::kRemainderRouteRefused);
    EXPECT_EQ(oneA->reason, excgrid::kRemainderReasonSpinEdgeA);

    const auto oneB =
        XcSpinRemainderLowerBound("vwn5",
                                  0.0,
                                  10.0,
                                  0.0,
                                  SpinRemainderDirection{0.0, 0.0, 9.5, 0.001, 0.0, 0.001, 0.0},
                                  SpinEdgeGuard{0, 1, 1.0, 0.0, 1.0});
    ASSERT_TRUE(oneB.has_value());
    EXPECT_EQ(oneB->route, excgrid::kRemainderRouteRefused);
    EXPECT_EQ(oneB->reason, excgrid::kRemainderReasonSpinEdgeB);
}

TEST(XcSpinRemainderApi, InvalidInputsAndOptions) {
    SpinRemainderDirection direction{1e-4, 1e-4, 1e-4, 1e-4, 1e-4, 1e-4, 0.1};
    EXPECT_EQ(XcSpinRemainderLowerBound("pbe_c", 0.6, 0.4, -0.1, direction, DefaultGuard()).error(),
              ErrorCode::kInvalidArgument);
    SpinRemainderDirection mismatch = direction;
    mismatch.gradNormTotal = 0.1;
    EXPECT_EQ(XcSpinRemainderLowerBound("pbe_c", 0.6, 0.4, 0.5, mismatch, DefaultGuard()).error(),
              ErrorCode::kInvalidArgument);
    SpinRemainderDirection bad = direction;
    bad.aAminus = -1.0;
    EXPECT_EQ(XcSpinRemainderLowerBound("pbe_c", 0.6, 0.4, 0.1, bad, DefaultGuard()).error(),
              ErrorCode::kInvalidArgument);
    RemainderBoundOptions options;
    options.topOrder = 2;
    EXPECT_EQ(XcSpinRemainderLowerBound("pbe_c", 0.6, 0.4, 0.1, direction, DefaultGuard(), options)
                  .error(),
              ErrorCode::kInvalidArgument);
    EXPECT_EQ(XcSpinRemainderLowerBound(
                  "pbe_c", 0.6, 0.4, 0.1, direction, SpinEdgeGuard{1, 1, -1.0, 0.0, 0.0})
                  .error(),
              ErrorCode::kInvalidArgument);
}

} // namespace
