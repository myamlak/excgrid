#pragma once

/// \file
/// The short-range parts of exchange functionals, for range-separated hybrids.

#include "excgrid/vector/gradient_exchange.hpp"

#include <type_traits>

namespace excgrid::vector {
inline namespace EXCGRID_VECTOR_ABI {

namespace detail {

inline constexpr double kSpinFermi = 3.89777708972075; // (6 pi^2)^(1/3)

} // namespace detail

/// The short-range part of an exchange functional for the operator erfc(omega r) / r.
///
/// With kScaled, the momentum of the uniform gas is divided by the root of the enhancement,
/// after Iikura, Tsuneda, Yanai and Hirao, J. Chem. Phys. 115, 3540 (2001). Without it, the
/// attenuation is that of the uniform gas, as in omega-B97.
/// \tparam Exchange The type of the exchange functional.
/// \tparam kScaled Whether the enhancement changes the momentum.
/// \ingroup excgrid-vector
template <class Exchange, bool kScaled = true> struct ShortRangeExchange {
    static constexpr Form kForm = Form::kExchange; ///< The form.
    static constexpr Level kLevel = Exchange::kLevel; ///< What it reads.
    double omega; ///< The range parameter in 1/Bohr; larger than zero.
    Exchange exchange{}; ///< The functional for all distances.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const ShortRangeExchange&,
                                     const ShortRangeExchange&) = default;

    /// \param rho The density of one spin.
    /// \param sigma The square of its gradient.
    /// \param tau Its kinetic energy density.
    /// \returns The energy density of this spin.
    template <class R, class S, class K>
    EXCGRID_VECTOR_INLINE auto Channel(const R& rho, const S& sigma, const K& tau) const noexcept {
        const auto whole = exchange.Channel(rho, sigma, tau);
        const auto inverse = Reciprocal(Cbrt(rho));

        if constexpr (kScaled)
        {
            const auto enhancement =
                (-1.0 / detail::kSpinExchange) * (whole * Square(Square(inverse)));
            // A negative enhancement has no momentum; the limit keeps the root finite.
            const auto root = Sqrt(AtLeast(enhancement, 1e-10));
            return whole * Share((0.5 * omega / detail::kSpinFermi) * (inverse * root));
        } else
        {
            return whole * Share((0.5 * omega / detail::kSpinFermi) * inverse);
        }
    }

    /// \param a omega / (2 k).
    /// \returns The short-range share, between 0 and 1.
    template <class A> static EXCGRID_VECTOR_INLINE auto Share(const A& a) noexcept {
        return Compose(a, ShortRangeAttenuation(a.Value())) / Square(a);
    }
};

/// The short-range part of a gradient functional from the model of the exchange hole of
/// Henderson, Janesko and Scuseria, J. Chem. Phys. 128, 194105 (2008), for the operator
/// erfc(omega r) / r.
/// \ingroup excgrid-vector
struct HoleExchange {
    static constexpr Form kForm = Form::kExchange; ///< The form.
    static constexpr Level kLevel = Level::kGradient; ///< What it reads.
    double omega; ///< The range parameter in 1/Bohr.
    double numerator[6]; ///< The coefficients of s^2 to s^7 in H(s).
    double denominator[9]; ///< The coefficients of s to s^9 in H(s).

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const HoleExchange&, const HoleExchange&) = default;

    /// \param rho The density of one spin.
    /// \param sigma The square of its gradient.
    /// \returns The energy density of this spin.
    template <class R, class S, class K>
    EXCGRID_VECTOR_INLINE auto Channel(const R& rho,
                                       const S& sigma,
                                       const K& /*tau*/) const noexcept {
        constexpr double kA = 0.757211;
        constexpr double kB = -0.106364;
        constexpr double kC = -0.118649;
        constexpr double kD = 0.609650;
        const auto power = detail::FourThirds(rho);
        const auto p = (1.0 / detail::kSpinGradient) * (sigma / Square(power));
        const auto s = detail::RootOf(p);
        const auto nu = (omega / detail::kSpinFermi) * Reciprocal(Cbrt(rho));

        // zeta = s^4 h, where H = s^2 h.
        // The fit for Becke's exchange becomes negative beyond s = 40.
        const auto h = AtLeast(
            detail::Horner(numerator, s) / (1.0 + s * detail::Horner(denominator, s)), 1e-30);
        const auto rootZeta = p * Sqrt(h);
        const auto zeta = Square(p) * h;
        const auto eta = kA + zeta;
        const auto lambda = kD + zeta;
        const auto rootEta = Sqrt(eta);
        const auto rootLambda = Sqrt(lambda);

        const auto f = kC - (1.0 / 27.0) * (p / (1.0 + 0.25 * p)) - 0.5 * zeta;
        constexpr double kRootPi = 1.77245385090551602730;
        const auto g = -0.4 * (f * lambda) - (4.0 / 15.0 * kB) * Square(lambda) -
                       (1.2 * kA) * Cube(lambda) -
                       Cube(lambda) * rootLambda * (0.8 * kRootPi + 2.4 * (rootZeta - rootEta));

        const auto nu2 = Square(nu);
        const auto r = Sqrt(lambda + nu2);
        const auto chi = nu / r;
        // (1 - chi) / lambda, without cancellation.
        const auto t = Reciprocal(r * (r + nu));
        const auto t2 = Square(t);
        const auto zetaRoot = Sqrt(AtLeast(zeta + nu2, 1e-30));
        const auto etaRoot = Sqrt(eta + nu2);
        // ln((nu + sqrt(zeta + nu^2)) / (nu + r)) and the same with eta, as ln(1 + x).
        const auto zetaLog = Log1p((-kD) * Reciprocal((zetaRoot + r) * (nu + r)));
        const auto etaLog = Log1p((kA - kD) * Reciprocal((etaRoot + r) * (nu + r)));
        const auto factor = kA - (4.0 / 9.0 * kB) * t -
                            (4.0 / 9.0) * (f * (t2 * (1.0 + 0.5 * chi))) -
                            (8.0 / 9.0) * (g * (t2 * t * (1.0 + chi * (1.125 + 0.375 * chi)))) -
                            (2.0 * kA) * (nu / (zetaRoot + etaRoot)) + 2.0 * (zeta * zetaLog) -
                            2.0 * (eta * etaLog);
        return -detail::kSpinExchange * (power * factor);
    }
};

} // namespace EXCGRID_VECTOR_ABI
} // namespace excgrid::vector
