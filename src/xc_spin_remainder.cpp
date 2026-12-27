// Spin-polarised interval-tier point bounds and path-remainder enclosure.
//
// The three-variable correlation energy density f(rhoA, rhoB, gamma) is
// evaluated with three pairwise bivariate Taylor2<Interval, 2> passes for the
// point payload and with a univariate Taylor1<Interval, N> over the path
// (rhoA(t), rhoB(t), gamma(t)) for the remainder.  A structurally empty spin
// channel routes to the explicit fully-polarised one-spin program; a non-empty
// channel whose spin edge is reached is a named refusal.

#include "excgrid/xc_spin_remainder.hpp"

#include "../generated/spin_lda_energy.hpp"
#include "../generated/spin_pbe_correlation.hpp"
#include "excgrid/interval/taylor1.hpp"
#include "excgrid/interval/taylor2.hpp"
#include "excgrid/kernel.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <string_view>
#include <utility>

namespace excgrid {

namespace {

using numeric::Interval;
using numeric::Taylor1;
using numeric::Taylor2;

[[nodiscard]] constexpr RemainderBound MakeBound(double lower,
                                                 double upper,
                                                 std::uint8_t route,
                                                 std::uint8_t reason = kRemainderReasonNone,
                                                 int segments = 0) noexcept {
    return RemainderBound{lower, route, reason, segments, upper};
}

[[nodiscard]] constexpr RemainderBound Refuse(std::uint8_t reason) noexcept {
    return MakeBound(0.0, 0.0, kRemainderRouteRefused, reason);
}

enum class ProgramKind { kPbeC, kSlater, kVwn5, kVwn3, kPw92, kSvwn, kSpw92 };

template <ProgramKind K> struct Program {
    template <class Num>
    [[nodiscard]] static Num Evaluate(const Num& rhoA, const Num& rhoB, const Num& gamma) {
        if constexpr (K == ProgramKind::kPbeC)
        {
            return generated::PbeCorrelationEnergySpin(rhoA, rhoB, gamma);
        } else if constexpr (K == ProgramKind::kSlater)
        {
            return generated::SlaterExchangeEnergySpin(rhoA, rhoB);
        } else if constexpr (K == ProgramKind::kVwn5)
        {
            return generated::Vwn5CorrelationEnergySpin(rhoA, rhoB);
        } else if constexpr (K == ProgramKind::kVwn3)
        {
            return generated::Vwn3CorrelationEnergySpin(rhoA, rhoB);
        } else if constexpr (K == ProgramKind::kPw92)
        {
            return generated::Pw92CorrelationEnergySpin(rhoA, rhoB);
        } else if constexpr (K == ProgramKind::kSvwn)
        {
            return generated::SvwnEnergySpin(rhoA, rhoB);
        } else
        {
            return generated::Spw92EnergySpin(rhoA, rhoB);
        }
    }

    template <class Num>
    [[nodiscard]] static Num EvaluateOneSpin(const Num& rho, const Num& gamma) {
        (void)gamma;
        if constexpr (K == ProgramKind::kPbeC)
        {
            return generated::PbeCorrelationOneSpin(rho, gamma);
        } else if constexpr (K == ProgramKind::kSlater)
        {
            return generated::SlaterExchangeOneSpin(rho);
        } else if constexpr (K == ProgramKind::kVwn5)
        {
            return generated::Vwn5CorrelationOneSpin(rho);
        } else if constexpr (K == ProgramKind::kVwn3)
        {
            return generated::Vwn3CorrelationOneSpin(rho);
        } else if constexpr (K == ProgramKind::kPw92)
        {
            return generated::Pw92CorrelationOneSpin(rho);
        } else if constexpr (K == ProgramKind::kSvwn)
        {
            return generated::SvwnOneSpin(rho);
        } else
        {
            return generated::Spw92OneSpin(rho);
        }
    }
};

[[nodiscard]] bool ProgramFor(std::string_view functional, ProgramKind& kind) noexcept {
    if (functional == "pbe_c")
    {
        kind = ProgramKind::kPbeC;
        return true;
    }
    if (functional == "slater")
    {
        kind = ProgramKind::kSlater;
        return true;
    }
    if (functional == "vwn5")
    {
        kind = ProgramKind::kVwn5;
        return true;
    }
    if (functional == "vwn3")
    {
        kind = ProgramKind::kVwn3;
        return true;
    }
    if (functional == "pw92")
    {
        kind = ProgramKind::kPw92;
        return true;
    }
    if (functional == "svwn")
    {
        kind = ProgramKind::kSvwn;
        return true;
    }
    if (functional == "spw92")
    {
        kind = ProgramKind::kSpw92;
        return true;
    }
    return false;
}

[[nodiscard]] bool KnownFunctional(std::string_view functional) noexcept {
    for (const std::string_view name : FunctionalNames())
    {
        if (name == functional)
        {
            return true;
        }
    }
    return false;
}

[[nodiscard]] bool ValidGuard(const SpinEdgeGuard& guard) noexcept {
    return guard.rankA >= 0 && guard.rankB >= 0 && guard.perturbationScale >= 0.0 &&
           guard.psiNormA >= 0.0 && guard.psiNormB >= 0.0 &&
           std::isfinite(guard.perturbationScale) && std::isfinite(guard.psiNormA) &&
           std::isfinite(guard.psiNormB);
}

[[nodiscard]] bool ValidDirection(const SpinRemainderDirection& direction) noexcept {
    return direction.aAminus >= 0.0 && direction.aAplus >= 0.0 && direction.aBminus >= 0.0 &&
           direction.aBplus >= 0.0 && direction.bA >= 0.0 && direction.bB >= 0.0 &&
           direction.gradNormTotal >= 0.0 && std::isfinite(direction.aAminus) &&
           std::isfinite(direction.aAplus) && std::isfinite(direction.aBminus) &&
           std::isfinite(direction.aBplus) && std::isfinite(direction.bA) &&
           std::isfinite(direction.bB) && std::isfinite(direction.gradNormTotal);
}

[[nodiscard]] bool Intersect(const Interval& a, const Interval& b, Interval& out) noexcept {
    if (!a.IsFinite() || !b.IsFinite())
    {
        return false;
    }
    const double lo = std::max(a.lo, b.lo);
    const double hi = std::min(a.hi, b.hi);
    if (lo > hi)
    {
        return false;
    }
    out = Interval(lo, hi);
    return true;
}

[[nodiscard]] bool Intersect3(const Interval& a,
                              const Interval& b,
                              const Interval& c,
                              Interval& out) noexcept {
    Interval ab;
    return Intersect(a, b, ab) && Intersect(ab, c, out);
}

// S |psi| < sqrt(density), decided with outward rounding so that a case within
// rounding of the edge is refused.
[[nodiscard]] bool BelowSpinEdge(const SpinEdgeGuard& guard,
                                 double psiNorm,
                                 double density) noexcept {
    const Interval amplitude = Interval(guard.perturbationScale) * Interval(psiNorm);
    return numeric::Square(amplitude).hi < density;
}

enum class SpinRoute { kTwoSpin, kOneSpin, kEmpty, kInvalid, kSpinEdgeA, kSpinEdgeB };

// Canonical routing: inputs are already ordered so the larger spin density is
// rhoA; a one-spin route therefore always has the populated channel in slot A.
[[nodiscard]] SpinRoute RoutePoint(const SpinEdgeGuard& guard, double rhoA, double rhoB) noexcept {
    if (!ValidGuard(guard))
    {
        return SpinRoute::kInvalid;
    }
    const bool emptyA = guard.rankA == 0;
    const bool emptyB = guard.rankB == 0;
    if (emptyA && rhoA != 0.0)
    {
        return SpinRoute::kInvalid;
    }
    if (emptyB && rhoB != 0.0)
    {
        return SpinRoute::kInvalid;
    }
    if (!emptyA)
    {
        if (!(rhoA > 0.0) || !BelowSpinEdge(guard, guard.psiNormA, rhoA))
        {
            return SpinRoute::kSpinEdgeA;
        }
    }
    if (!emptyB)
    {
        if (!(rhoB > 0.0) || !BelowSpinEdge(guard, guard.psiNormB, rhoB))
        {
            return SpinRoute::kSpinEdgeB;
        }
    }
    if (emptyA && emptyB)
    {
        return SpinRoute::kEmpty;
    }
    if (emptyA || emptyB)
    {
        return SpinRoute::kOneSpin;
    }
    return SpinRoute::kTwoSpin;
}

struct PointPass {
    Interval c0;
    Interval f1;
    Interval f2;
    Interval f11;
    Interval f12;
    Interval f22;
};

template <ProgramKind K>
[[nodiscard]] PointPass PassRhoARhoB(double rhoA, double rhoB, const Interval& gamma) noexcept {
    using T = Taylor2<Interval, 2>;
    const T x = T::Variable(Interval::Point(rhoA), 0);
    const T y = T::Variable(Interval::Point(rhoB), 1);
    const T g(gamma);
    const T h = Program<K>::Evaluate(x, y, g);
    return {h.c[0],
            h.c[T::Index(1, 0)],
            h.c[T::Index(0, 1)],
            2.0 * h.c[T::Index(2, 0)],
            h.c[T::Index(1, 1)],
            2.0 * h.c[T::Index(0, 2)]};
}

template <ProgramKind K>
[[nodiscard]] PointPass PassRhoAGamma(double rhoA, double rhoB, const Interval& gamma) noexcept {
    using T = Taylor2<Interval, 2>;
    const T x = T::Variable(Interval::Point(rhoA), 0);
    const T y(Interval::Point(rhoB));
    const T g = T::Variable(gamma, 1);
    const T h = Program<K>::Evaluate(x, y, g);
    return {h.c[0],
            h.c[T::Index(1, 0)],
            h.c[T::Index(0, 1)],
            2.0 * h.c[T::Index(2, 0)],
            h.c[T::Index(1, 1)],
            2.0 * h.c[T::Index(0, 2)]};
}

template <ProgramKind K>
[[nodiscard]] PointPass PassRhoBGamma(double rhoA, double rhoB, const Interval& gamma) noexcept {
    using T = Taylor2<Interval, 2>;
    const T x(Interval::Point(rhoA));
    const T y = T::Variable(Interval::Point(rhoB), 0);
    const T g = T::Variable(gamma, 1);
    const T h = Program<K>::Evaluate(x, y, g);
    return {h.c[0],
            h.c[T::Index(1, 0)],
            h.c[T::Index(0, 1)],
            2.0 * h.c[T::Index(2, 0)],
            h.c[T::Index(1, 1)],
            2.0 * h.c[T::Index(0, 2)]};
}

[[nodiscard]] XcSpinEvaluationBounds ZeroBounds() noexcept {
    XcSpinEvaluationBounds out;
    const Interval zero(0.0);
    out.energyDensity = zero;
    out.vRhoA = zero;
    out.vRhoB = zero;
    out.vGamma = zero;
    out.fRhoARhoA = zero;
    out.fRhoARhoB = zero;
    out.fRhoBRhoB = zero;
    out.fRhoAGamma = zero;
    out.fRhoBGamma = zero;
    out.fGammaGamma = zero;
    out.spinBranch = kXcSpinBranchEmpty;
    return out;
}

[[nodiscard]] XcSpinEvaluationBounds NanBounds() noexcept {
    const Interval nan(std::numeric_limits<double>::quiet_NaN());
    XcSpinEvaluationBounds out;
    out.energyDensity = nan;
    out.vRhoA = nan;
    out.vRhoB = nan;
    out.vGamma = nan;
    out.fRhoARhoA = nan;
    out.fRhoARhoB = nan;
    out.fRhoBRhoB = nan;
    out.fRhoAGamma = nan;
    out.fRhoBGamma = nan;
    out.fGammaGamma = nan;
    out.spinBranch = kXcSpinBranchTwoSpin;
    return out;
}

[[nodiscard]] XcSpinEvaluationBounds TwoSpinBounds(const PointPass& ab,
                                                   const PointPass& ag,
                                                   const PointPass& bg) noexcept {
    XcSpinEvaluationBounds out;
    if (!Intersect3(ab.c0, ag.c0, bg.c0, out.energyDensity) ||
        !Intersect(ab.f1, ag.f1, out.vRhoA) || !Intersect(ab.f2, bg.f1, out.vRhoB) ||
        !Intersect(ag.f2, bg.f2, out.vGamma) || !Intersect(ab.f11, ag.f11, out.fRhoARhoA) ||
        !Intersect(ab.f22, bg.f11, out.fRhoBRhoB) || !Intersect(ag.f22, bg.f22, out.fGammaGamma))
    {
        return NanBounds();
    }
    out.fRhoARhoB = ab.f12;
    out.fRhoAGamma = ag.f12;
    out.fRhoBGamma = bg.f12;
    out.spinBranch = kXcSpinBranchTwoSpin;
    return out;
}

[[nodiscard]] bool FiniteBounds(const XcSpinEvaluationBounds& bounds) noexcept {
    return bounds.energyDensity.IsFinite() && bounds.vRhoA.IsFinite() && bounds.vRhoB.IsFinite() &&
           bounds.vGamma.IsFinite() && bounds.fRhoARhoA.IsFinite() && bounds.fRhoARhoB.IsFinite() &&
           bounds.fRhoBRhoB.IsFinite() && bounds.fRhoAGamma.IsFinite() &&
           bounds.fRhoBGamma.IsFinite() && bounds.fGammaGamma.IsFinite();
}

[[nodiscard]] XcSpinEvaluationBounds SwapDensitySlots(XcSpinEvaluationBounds bounds,
                                                      std::uint8_t branch) noexcept {
    std::swap(bounds.vRhoA, bounds.vRhoB);
    std::swap(bounds.fRhoARhoA, bounds.fRhoBRhoB);
    std::swap(bounds.fRhoAGamma, bounds.fRhoBGamma);
    bounds.spinBranch = branch;
    return bounds;
}

template <ProgramKind K>
[[nodiscard]] Result<XcSpinEvaluationBounds> EvaluatePointCanonical(double rhoA,
                                                                    double rhoB,
                                                                    const Interval& gamma,
                                                                    bool swapped) noexcept {
    const PointPass ab = PassRhoARhoB<K>(rhoA, rhoB, gamma);
    const PointPass ag = PassRhoAGamma<K>(rhoA, rhoB, gamma);
    const PointPass bg = PassRhoBGamma<K>(rhoA, rhoB, gamma);
    XcSpinEvaluationBounds out = TwoSpinBounds(ab, ag, bg);
    if (!FiniteBounds(out))
    {
        return std::unexpected(ErrorCode::kInvalidArgument);
    }
    if (rhoA == rhoB)
    {
        // At an exact equal-spin point the energy is symmetric under the
        // exchange of the spin labels, so the two independently computed
        // slots must be intersected and returned bit-identically.
        Interval value;
        if (!Intersect(out.vRhoA, out.vRhoB, value))
        {
            return std::unexpected(ErrorCode::kInvalidArgument);
        }
        out.vRhoA = value;
        out.vRhoB = value;
        if (!Intersect(out.fRhoARhoA, out.fRhoBRhoB, value))
        {
            return std::unexpected(ErrorCode::kInvalidArgument);
        }
        out.fRhoARhoA = value;
        out.fRhoBRhoB = value;
        if (!Intersect(out.fRhoAGamma, out.fRhoBGamma, value))
        {
            return std::unexpected(ErrorCode::kInvalidArgument);
        }
        out.fRhoAGamma = value;
        out.fRhoBGamma = value;
    }
    if (swapped)
    {
        out = SwapDensitySlots(out, kXcSpinBranchTwoSpin);
    }
    return out;
}

template <ProgramKind K>
[[nodiscard]] Result<XcSpinEvaluationBounds> EvaluateOneSpinCanonical(double rhoActive,
                                                                      const Interval& gamma,
                                                                      bool swapped) noexcept {
    using T = Taylor2<Interval, 2>;
    const T x = T::Variable(Interval::Point(rhoActive), 0);
    const T g = T::Variable(gamma, 1);
    const T h = Program<K>::EvaluateOneSpin(x, g);
    XcSpinEvaluationBounds out;
    out.energyDensity = h.c[0];
    out.vRhoA = h.c[T::Index(1, 0)];
    out.vRhoB = Interval(0.0);
    out.vGamma = h.c[T::Index(0, 1)];
    out.fRhoARhoA = 2.0 * h.c[T::Index(2, 0)];
    out.fRhoARhoB = Interval(0.0);
    out.fRhoBRhoB = Interval(0.0);
    out.fRhoAGamma = h.c[T::Index(1, 1)];
    out.fRhoBGamma = Interval(0.0);
    out.fGammaGamma = 2.0 * h.c[T::Index(0, 2)];
    out.spinBranch = swapped ? kXcSpinBranchOneSpinB : kXcSpinBranchOneSpinA;
    if (!FiniteBounds(out))
    {
        return std::unexpected(ErrorCode::kInvalidArgument);
    }
    if (swapped)
    {
        out = SwapDensitySlots(out, kXcSpinBranchOneSpinB);
    }
    return out;
}

[[nodiscard]] Result<XcSpinEvaluationBounds> SpinPointDispatch(
    ProgramKind kind,
    double rhoA,
    double rhoB,
    double sigmaAA,
    double sigmaAB,
    double sigmaBB,
    const SpinEdgeGuard& guard) noexcept {
    if (!(rhoA >= 0.0) || !(rhoB >= 0.0) || !(sigmaAA >= 0.0) || !(sigmaBB >= 0.0) ||
        !std::isfinite(rhoA) || !std::isfinite(rhoB) || !std::isfinite(sigmaAA) ||
        !std::isfinite(sigmaAB) || !std::isfinite(sigmaBB) || !ValidGuard(guard))
    {
        return std::unexpected(ErrorCode::kInvalidArgument);
    }
    if ((guard.rankA == 0 && (rhoA != 0.0 || sigmaAA != 0.0 || sigmaAB != 0.0)) ||
        (guard.rankB == 0 && (rhoB != 0.0 || sigmaBB != 0.0 || sigmaAB != 0.0)))
    {
        return std::unexpected(ErrorCode::kInvalidArgument);
    }
    const bool swapped = (rhoB > rhoA) || (rhoB == rhoA && sigmaBB > sigmaAA);
    const double cRhoA = swapped ? rhoB : rhoA;
    const double cRhoB = swapped ? rhoA : rhoB;
    const double cSigmaAA = swapped ? sigmaBB : sigmaAA;
    const double cSigmaBB = swapped ? sigmaAA : sigmaBB;
    // gamma = |grad rho_A + grad rho_B|^2 cancels for opposite gradients, so its
    // rounding error is carried as an interval; the exact value is never negative.
    Interval gamma = Interval(cSigmaAA) + 2.0 * Interval(sigmaAB) + Interval(cSigmaBB);
    if (!(gamma.hi >= 0.0) || !gamma.IsFinite())
    {
        return std::unexpected(ErrorCode::kInvalidArgument);
    }
    gamma.lo = std::max(gamma.lo, 0.0);
    SpinEdgeGuard cGuard = guard;
    if (swapped)
    {
        std::swap(cGuard.rankA, cGuard.rankB);
        std::swap(cGuard.psiNormA, cGuard.psiNormB);
    }
    switch (RoutePoint(cGuard, cRhoA, cRhoB))
    {
    case SpinRoute::kSpinEdgeA:
        return std::unexpected(swapped ? ErrorCode::kSpinEdgeB : ErrorCode::kSpinEdgeA);
    case SpinRoute::kSpinEdgeB:
        return std::unexpected(swapped ? ErrorCode::kSpinEdgeA : ErrorCode::kSpinEdgeB);
    case SpinRoute::kInvalid:
        return std::unexpected(ErrorCode::kInvalidArgument);
    case SpinRoute::kEmpty:
        return ZeroBounds();
    case SpinRoute::kOneSpin: {
        const auto run = [&]<ProgramKind K>() -> Result<XcSpinEvaluationBounds> {
            return EvaluateOneSpinCanonical<K>(cRhoA, gamma, swapped);
        };
        switch (kind)
        {
        case ProgramKind::kPbeC:
            return run.template operator()<ProgramKind::kPbeC>();
        case ProgramKind::kSlater:
            return run.template operator()<ProgramKind::kSlater>();
        case ProgramKind::kVwn5:
            return run.template operator()<ProgramKind::kVwn5>();
        case ProgramKind::kVwn3:
            return run.template operator()<ProgramKind::kVwn3>();
        case ProgramKind::kPw92:
            return run.template operator()<ProgramKind::kPw92>();
        case ProgramKind::kSvwn:
            return run.template operator()<ProgramKind::kSvwn>();
        default:
            return run.template operator()<ProgramKind::kSpw92>();
        }
    }
    case SpinRoute::kTwoSpin: {
        const auto run = [&]<ProgramKind K>() -> Result<XcSpinEvaluationBounds> {
            return EvaluatePointCanonical<K>(cRhoA, cRhoB, gamma, swapped);
        };
        switch (kind)
        {
        case ProgramKind::kPbeC:
            return run.template operator()<ProgramKind::kPbeC>();
        case ProgramKind::kSlater:
            return run.template operator()<ProgramKind::kSlater>();
        case ProgramKind::kVwn5:
            return run.template operator()<ProgramKind::kVwn5>();
        case ProgramKind::kVwn3:
            return run.template operator()<ProgramKind::kVwn3>();
        case ProgramKind::kPw92:
            return run.template operator()<ProgramKind::kPw92>();
        case ProgramKind::kSvwn:
            return run.template operator()<ProgramKind::kSvwn>();
        default:
            return run.template operator()<ProgramKind::kSpw92>();
        }
    }
    }
    return std::unexpected(ErrorCode::kInvalidArgument);
}

[[nodiscard]] Result<void> ValidateOptions(const RemainderBoundOptions& options) noexcept {
    if (options.topOrder < 3 || options.topOrder > 6 || !(options.densityFloor >= 0.0) ||
        !std::isfinite(options.densityFloor) || options.fallbackPathPieces < 1 ||
        options.fallbackLadderRungs < 1 || options.fallbackPathPieces > 32 ||
        options.fallbackLadderRungs > 32 ||
        (options.method != kRemainderMethodCentred && options.method != kRemainderMethodPathJet) ||
        options.pathSegments < 1 || options.maxPathSegments < options.pathSegments ||
        options.maxPathSegments > 32)
    {
        return std::unexpected(ErrorCode::kInvalidArgument);
    }
    return {};
}

enum class PathBranch { kTwoSpin, kOneSpin, kEmpty, kInvalid, kSpinEdgeA, kSpinEdgeB };

struct SpinPath {
    PathBranch branch = PathBranch::kInvalid;
    double rhoA = 0.0;
    double rhoB = 0.0;
    double gamma = 0.0;
    Interval rA;
    Interval rB;
    Interval x;
    Interval y;
};

[[nodiscard]] SpinPath RoutePath(double rhoA,
                                 double rhoB,
                                 double gamma,
                                 const SpinRemainderDirection& direction,
                                 const SpinEdgeGuard& guard,
                                 bool swapped) noexcept {
    SpinPath path;
    path.rhoA = rhoA;
    path.rhoB = rhoB;
    path.gamma = gamma;
    SpinEdgeGuard cGuard = guard;
    SpinRemainderDirection cDirection = direction;
    if (swapped)
    {
        std::swap(cGuard.rankA, cGuard.rankB);
        std::swap(cGuard.psiNormA, cGuard.psiNormB);
        std::swap(cDirection.aAminus, cDirection.aBminus);
        std::swap(cDirection.aAplus, cDirection.aBplus);
        std::swap(cDirection.bA, cDirection.bB);
    }
    const bool emptyA = cGuard.rankA == 0;
    const bool emptyB = cGuard.rankB == 0;
    if (emptyA && (rhoA != 0.0 || cDirection.aAminus != 0.0 || cDirection.aAplus != 0.0 ||
                   cDirection.bA != 0.0))
    {
        path.branch = PathBranch::kInvalid;
        return path;
    }
    if (emptyB && (rhoB != 0.0 || cDirection.aBminus != 0.0 || cDirection.aBplus != 0.0 ||
                   cDirection.bB != 0.0))
    {
        path.branch = PathBranch::kInvalid;
        return path;
    }
    if (!emptyA)
    {
        const double minRhoA = numeric::detail::RoundDown(rhoA - cDirection.aAminus);
        if (!(rhoA > 0.0) || !(minRhoA > 0.0) || !BelowSpinEdge(cGuard, cGuard.psiNormA, minRhoA))
        {
            path.branch = PathBranch::kSpinEdgeA;
            return path;
        }
    }
    if (!emptyB)
    {
        const double minRhoB = numeric::detail::RoundDown(rhoB - cDirection.aBminus);
        if (!(rhoB > 0.0) || !(minRhoB > 0.0) || !BelowSpinEdge(cGuard, cGuard.psiNormB, minRhoB))
        {
            path.branch = PathBranch::kSpinEdgeB;
            return path;
        }
    }
    if (emptyA && emptyB)
    {
        if (gamma != 0.0 || cDirection.gradNormTotal != 0.0)
        {
            path.branch = PathBranch::kInvalid;
            return path;
        }
        path.branch = PathBranch::kEmpty;
        return path;
    }
    path.branch = (emptyA || emptyB) ? PathBranch::kOneSpin : PathBranch::kTwoSpin;
    path.rA = Interval(-cDirection.aAminus, cDirection.aAplus);
    path.rB = Interval(-cDirection.aBminus, cDirection.aBplus);
    const Interval b = Interval(cDirection.bA) + Interval(cDirection.bB);
    const double xBound = (numeric::sqrt(Interval(gamma)) * b).hi;
    path.x = Interval(-xBound, xBound);
    path.y = Interval(0.0, numeric::Square(b).hi);
    if (!path.rA.IsFinite() || !path.rB.IsFinite() || !path.x.IsFinite() || !path.y.IsFinite())
    {
        path.branch = PathBranch::kInvalid;
    }
    return path;
}

template <ProgramKind K, int N>
[[nodiscard]] bool EvaluatePathJetKind(
    const SpinPath& path,
    const Interval& tRange,
    std::array<Interval, static_cast<std::size_t>(N + 1)>& out) noexcept {
    using Jet = Taylor1<Interval, N>;
    const Jet t = Jet::Variable(tRange);
    const Jet rAInterval(path.rA);
    const Jet rBInterval(path.rB);
    const Jet xInterval(path.x);
    const Jet yInterval(path.y);
    const Jet rhoAPath = Jet(Interval::Point(path.rhoA)) + t * rAInterval;
    const Jet rhoBPath = Jet(Interval::Point(path.rhoB)) + t * rBInterval;
    Jet gammaPath = Jet(Interval::Point(path.gamma)) + 2.0 * (t * xInterval) + (t * t) * yInterval;
    if (!gammaPath.c[0].IsFinite())
    {
        return false;
    }
    gammaPath.c[0].lo = std::max(gammaPath.c[0].lo, 0.0);
    if (!(gammaPath.c[0].hi >= 0.0))
    {
        return false;
    }
    const Jet h = (path.branch == PathBranch::kOneSpin)
                      ? Program<K>::EvaluateOneSpin(rhoAPath, gammaPath)
                      : Program<K>::Evaluate(rhoAPath, rhoBPath, gammaPath);
    for (std::size_t k = 0; k <= static_cast<std::size_t>(N); ++k)
    {
        out[k] = h.c[k];
        if (k >= 3 && !out[k].IsFinite())
        {
            return false;
        }
    }
    return true;
}

template <ProgramKind K, int N>
[[nodiscard]] bool PointSum(const SpinPath& path, Interval& pointSum) noexcept {
    std::array<Interval, static_cast<std::size_t>(N + 1)> coefficients{};
    if (!EvaluatePathJetKind<K, N>(path, Interval::Point(0.0), coefficients))
    {
        return false;
    }
    Interval sum(0.0);
    for (int k = 3; k < N; ++k)
    {
        sum = sum + coefficients[static_cast<std::size_t>(k)];
        if (!sum.IsFinite())
        {
            return false;
        }
    }
    pointSum = sum;
    return true;
}

struct PathPiece {
    double tLow = 0.0;
    double tHigh = 0.0;
    Interval coefficient;
    Interval weight;
};

template <int N>
[[nodiscard]] bool ComputePathTotal(const std::array<PathPiece, 32>& pieces,
                                    int count,
                                    const Interval& pointSum,
                                    Interval& total) noexcept {
    total = pointSum;
    for (int i = 0; i < count; ++i)
    {
        total = total + pieces[static_cast<std::size_t>(i)].weight *
                            pieces[static_cast<std::size_t>(i)].coefficient;
        if (!total.IsFinite())
        {
            return false;
        }
    }
    return true;
}

template <ProgramKind K, int N>
[[nodiscard]] bool EvaluateSegmented(const SpinPath& path,
                                     const RemainderBoundOptions& options,
                                     const Interval& pointSum,
                                     Interval& remainder,
                                     int& segmentsUsed) noexcept {
    std::array<PathPiece, 32> pieces{};
    const int start = options.pathSegments;
    for (int i = 0; i < start; ++i)
    {
        const double tLow = (i == 0) ? 0.0 : static_cast<double>(i) / static_cast<double>(start);
        const double tHigh =
            (i + 1 == start) ? 1.0 : static_cast<double>(i + 1) / static_cast<double>(start);
        std::array<Interval, static_cast<std::size_t>(N + 1)> coefficients{};
        if (!EvaluatePathJetKind<K, N>(path, Interval(tLow, tHigh), coefficients))
        {
            return false;
        }
        const Interval weight = numeric::TaylorLagrangeWeight<N>(tLow, tHigh);
        if (!weight.IsFinite())
        {
            return false;
        }
        pieces[static_cast<std::size_t>(i)] =
            PathPiece{tLow, tHigh, coefficients[static_cast<std::size_t>(N)], weight};
    }
    Interval total;
    if (!ComputePathTotal<N>(pieces, start, pointSum, total))
    {
        return false;
    }
    // Every total encloses the same remainder, so the best of each side is valid.
    remainder = total;
    int count = start;
    while (count < options.maxPathSegments && count < 32)
    {
        int best = -1;
        double bestScore = 0.0;
        for (int i = 0; i < count; ++i)
        {
            const PathPiece& piece = pieces[static_cast<std::size_t>(i)];
            const double width = piece.coefficient.hi - piece.coefficient.lo;
            const double score = std::max(0.0, piece.weight.hi) * width;
            if (score > bestScore)
            {
                bestScore = score;
                best = i;
            }
        }
        if (best < 0 || !(bestScore > 0.0))
        {
            break;
        }
        const PathPiece parent = pieces[static_cast<std::size_t>(best)];
        const double mid = 0.5 * (parent.tLow + parent.tHigh);
        if (!(parent.tLow < mid && mid < parent.tHigh))
        {
            break;
        }
        std::array<Interval, static_cast<std::size_t>(N + 1)> leftCoefficients{};
        std::array<Interval, static_cast<std::size_t>(N + 1)> rightCoefficients{};
        if (!EvaluatePathJetKind<K, N>(path, Interval(parent.tLow, mid), leftCoefficients) ||
            !EvaluatePathJetKind<K, N>(path, Interval(mid, parent.tHigh), rightCoefficients))
        {
            break;
        }
        const Interval leftWeight = numeric::TaylorLagrangeWeight<N>(parent.tLow, mid);
        const Interval rightWeight = numeric::TaylorLagrangeWeight<N>(mid, parent.tHigh);
        if (!leftWeight.IsFinite() || !rightWeight.IsFinite())
        {
            break;
        }
        std::array<PathPiece, 32> next = pieces;
        next[static_cast<std::size_t>(best)] =
            PathPiece{parent.tLow, mid, leftCoefficients[static_cast<std::size_t>(N)], leftWeight};
        next[static_cast<std::size_t>(count)] = PathPiece{
            mid, parent.tHigh, rightCoefficients[static_cast<std::size_t>(N)], rightWeight};
        Interval nextTotal;
        if (!ComputePathTotal<N>(next, count + 1, pointSum, nextTotal))
        {
            break;
        }
        pieces = next;
        ++count;
        remainder.lo = std::max(remainder.lo, nextTotal.lo);
        remainder.hi = std::min(remainder.hi, nextTotal.hi);
    }
    segmentsUsed = count;
    return true;
}

template <ProgramKind K, int N>
[[nodiscard]] bool CentredRemainder(const SpinPath& path,
                                    const Interval& pointSum,
                                    Interval& remainder) noexcept {
    std::array<Interval, static_cast<std::size_t>(N + 1)> coefficients{};
    if (!EvaluatePathJetKind<K, N>(path, Interval(0.0, 1.0), coefficients))
    {
        return false;
    }
    const Interval weight = numeric::TaylorLagrangeWeight<N>(0.0, 1.0);
    remainder = pointSum + weight * coefficients[static_cast<std::size_t>(N)];
    return remainder.IsFinite();
}

template <ProgramKind K, int N>
[[nodiscard]] RemainderBound SpinBoundAtOrder(const SpinPath& path,
                                              const RemainderBoundOptions& options) noexcept {
    Interval pointSum(0.0);
    if (!PointSum<K, N>(path, pointSum))
    {
        return Refuse(kRemainderReasonNonFinite);
    }
    const bool pathJet = options.method == kRemainderMethodPathJet;
    Interval remainder;
    int segments = 0;
    if (pathJet ? !EvaluateSegmented<K, N>(path, options, pointSum, remainder, segments)
                : !CentredRemainder<K, N>(path, pointSum, remainder))
    {
        return Refuse(kRemainderReasonNonFinite);
    }
    return MakeBound(std::min(remainder.lo, 0.0),
                     std::max(remainder.hi, 0.0),
                     pathJet ? kRemainderRoutePathJet : kRemainderRouteCentred,
                     kRemainderReasonNone,
                     segments);
}

[[nodiscard]] Result<RemainderBound> SpinBoundDispatch(
    ProgramKind kind,
    double rhoA,
    double rhoB,
    double gammaGrad,
    const SpinRemainderDirection& direction,
    const SpinEdgeGuard& guard,
    const RemainderBoundOptions& options) noexcept {
    if (!(rhoA >= 0.0) || !(rhoB >= 0.0) || !(gammaGrad >= 0.0) || !std::isfinite(rhoA) ||
        !std::isfinite(rhoB) || !std::isfinite(gammaGrad) || !ValidDirection(direction) ||
        !ValidGuard(guard))
    {
        return std::unexpected(ErrorCode::kInvalidArgument);
    }
    const double gammaNorm = std::sqrt(gammaGrad);
    const double normTolerance =
        64.0 * std::numeric_limits<double>::epsilon() * std::max(1.0, gammaNorm);
    if (std::abs(direction.gradNormTotal - gammaNorm) > normTolerance)
    {
        return std::unexpected(ErrorCode::kInvalidArgument);
    }
    bool swapped = rhoB > rhoA;
    if (!swapped && rhoA == rhoB)
    {
        // Equal densities need an antisymmetric tie-break so a spin-swapped
        // path with the swapped direction ranges uses the same operations.
        swapped = (direction.aBminus > direction.aAminus) ||
                  (direction.aBminus == direction.aAminus && direction.aBplus > direction.aAplus) ||
                  (direction.aBminus == direction.aAminus && direction.aBplus == direction.aAplus &&
                   direction.bB > direction.bA);
    }
    const double cRhoA = swapped ? rhoB : rhoA;
    const double cRhoB = swapped ? rhoA : rhoB;
    SpinPath path = RoutePath(cRhoA, cRhoB, gammaGrad, direction, guard, swapped);
    switch (path.branch)
    {
    case PathBranch::kSpinEdgeA:
        return Refuse(swapped ? kRemainderReasonSpinEdgeB : kRemainderReasonSpinEdgeA);
    case PathBranch::kSpinEdgeB:
        return Refuse(swapped ? kRemainderReasonSpinEdgeA : kRemainderReasonSpinEdgeB);
    case PathBranch::kInvalid:
        return std::unexpected(ErrorCode::kInvalidArgument);
    case PathBranch::kEmpty:
        return MakeBound(0.0,
                         0.0,
                         options.method == kRemainderMethodPathJet ? kRemainderRoutePathJet
                                                                   : kRemainderRouteCentred);
    case PathBranch::kOneSpin:
    case PathBranch::kTwoSpin:
        break;
    }
    const auto run = [&]<ProgramKind K>() -> RemainderBound {
        switch (options.topOrder)
        {
        case 3:
            return SpinBoundAtOrder<K, 3>(path, options);
        case 4:
            return SpinBoundAtOrder<K, 4>(path, options);
        case 5:
            return SpinBoundAtOrder<K, 5>(path, options);
        default:
            return SpinBoundAtOrder<K, 6>(path, options);
        }
    };
    switch (kind)
    {
    case ProgramKind::kPbeC:
        return run.template operator()<ProgramKind::kPbeC>();
    case ProgramKind::kSlater:
        return run.template operator()<ProgramKind::kSlater>();
    case ProgramKind::kVwn5:
        return run.template operator()<ProgramKind::kVwn5>();
    case ProgramKind::kVwn3:
        return run.template operator()<ProgramKind::kVwn3>();
    case ProgramKind::kPw92:
        return run.template operator()<ProgramKind::kPw92>();
    case ProgramKind::kSvwn:
        return run.template operator()<ProgramKind::kSvwn>();
    default:
        return run.template operator()<ProgramKind::kSpw92>();
    }
}

} // namespace

XcSpinSigmaEvaluationBounds XcSpinSigmaBounds(const XcSpinEvaluationBounds& canonical) noexcept {
    XcSpinSigmaEvaluationBounds out;
    out.energyDensity = canonical.energyDensity;
    out.vRhoA = canonical.vRhoA;
    out.vRhoB = canonical.vRhoB;
    out.vSigmaAA = canonical.vGamma;
    out.vSigmaAB = 2.0 * canonical.vGamma;
    out.vSigmaBB = canonical.vGamma;
    out.fRhoARhoA = canonical.fRhoARhoA;
    out.fRhoARhoB = canonical.fRhoARhoB;
    out.fRhoBRhoB = canonical.fRhoBRhoB;
    out.fRhoASigmaAA = canonical.fRhoAGamma;
    out.fRhoASigmaAB = 2.0 * canonical.fRhoAGamma;
    out.fRhoASigmaBB = canonical.fRhoAGamma;
    out.fRhoBSigmaAA = canonical.fRhoBGamma;
    out.fRhoBSigmaAB = 2.0 * canonical.fRhoBGamma;
    out.fRhoBSigmaBB = canonical.fRhoBGamma;
    out.fSigmaAASigmaAA = canonical.fGammaGamma;
    out.fSigmaAASigmaAB = 2.0 * canonical.fGammaGamma;
    out.fSigmaAASigmaBB = canonical.fGammaGamma;
    out.fSigmaABSigmaAA = 2.0 * canonical.fGammaGamma;
    out.fSigmaABSigmaAB = 4.0 * canonical.fGammaGamma;
    out.fSigmaABSigmaBB = 2.0 * canonical.fGammaGamma;
    out.fSigmaBBSigmaAA = canonical.fGammaGamma;
    out.fSigmaBBSigmaAB = 2.0 * canonical.fGammaGamma;
    out.fSigmaBBSigmaBB = canonical.fGammaGamma;
    out.spinBranch = canonical.spinBranch;
    return out;
}

Result<XcSpinEvaluationBounds> XcSpinPointEvaluationBounds(std::string_view functional,
                                                           double rhoA,
                                                           double rhoB,
                                                           double sigmaAA,
                                                           double sigmaAB,
                                                           double sigmaBB,
                                                           const SpinEdgeGuard& guard) noexcept {
    ProgramKind kind = ProgramKind::kPbeC;
    if (!ProgramFor(functional, kind))
    {
        return std::unexpected(KnownFunctional(functional) ? ErrorCode::kUnsupported
                                                           : ErrorCode::kUnknownFunctional);
    }
    return SpinPointDispatch(kind, rhoA, rhoB, sigmaAA, sigmaAB, sigmaBB, guard);
}

Result<RemainderBound> XcSpinRemainderLowerBound(std::string_view functional,
                                                 double rhoA,
                                                 double rhoB,
                                                 double gammaGrad,
                                                 const SpinRemainderDirection& direction,
                                                 const SpinEdgeGuard& guard,
                                                 const RemainderBoundOptions& options) noexcept {
    ProgramKind kind = ProgramKind::kPbeC;
    if (!ProgramFor(functional, kind))
    {
        return std::unexpected(KnownFunctional(functional) ? ErrorCode::kUnsupported
                                                           : ErrorCode::kUnknownFunctional);
    }
    const Result<void> valid = ValidateOptions(options);
    if (!valid)
    {
        return std::unexpected(valid.error());
    }
    return SpinBoundDispatch(kind, rhoA, rhoB, gammaGrad, direction, guard, options);
}

Result<void> XcSpinRemainderLowerBoundBatch(std::string_view functional,
                                            std::span<const double> rhoA,
                                            std::span<const double> rhoB,
                                            std::span<const double> gammaGrad,
                                            std::span<const SpinRemainderDirection> direction,
                                            std::span<const SpinEdgeGuard> guard,
                                            const RemainderBoundOptions& options,
                                            std::span<RemainderBound> out) noexcept {
    ProgramKind kind = ProgramKind::kPbeC;
    if (!ProgramFor(functional, kind))
    {
        return std::unexpected(KnownFunctional(functional) ? ErrorCode::kUnsupported
                                                           : ErrorCode::kUnknownFunctional);
    }
    const Result<void> valid = ValidateOptions(options);
    if (!valid)
    {
        return std::unexpected(valid.error());
    }
    if (rhoA.size() != rhoB.size() || rhoA.size() != gammaGrad.size() ||
        rhoA.size() != direction.size() || rhoA.size() != guard.size() || rhoA.size() != out.size())
    {
        return std::unexpected(ErrorCode::kInvalidArgument);
    }
    for (std::size_t i = 0; i < rhoA.size(); ++i)
    {
        const Result<RemainderBound> bound = SpinBoundDispatch(
            kind, rhoA[i], rhoB[i], gammaGrad[i], direction[i], guard[i], options);
        if (!bound)
        {
            return std::unexpected(bound.error());
        }
        out[i] = *bound;
    }
    return {};
}

std::string_view XcSpinRemainderReasonName(std::uint8_t reason) noexcept {
    switch (reason)
    {
    case kRemainderReasonNone:
        return "xc.remainder.none";
    case kRemainderReasonDensityBoundary:
        return "xc.remainder.density-boundary";
    case kRemainderReasonNonFinite:
        return "xc.remainder.non-finite";
    case kRemainderReasonSpinEdgeA:
        return kXcSpinEdgeRefusalA;
    case kRemainderReasonSpinEdgeB:
        return kXcSpinEdgeRefusalB;
    default:
        return {};
    }
}

std::string_view XcSpinEdgeRefusalName(ErrorCode error) noexcept {
    if (error == ErrorCode::kSpinEdgeA)
    {
        return kXcSpinEdgeRefusalA;
    }
    if (error == ErrorCode::kSpinEdgeB)
    {
        return kXcSpinEdgeRefusalB;
    }
    return {};
}

} // namespace excgrid
