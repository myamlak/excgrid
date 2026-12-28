#pragma once

/// \file
/// Exchange-correlation functionals as templates.
///
/// A functional is a small object with its parameters. It has one of three forms:
///
/// - kExchange: `Channel(rho, sigma, tau)` gives the energy density of one spin; the
///   other spin and the spin-unpolarised case follow from it.
/// - kTotal: `Total(point)` depends on the total density, the polarisation, the
///   gradient of the total density and the total kinetic energy density.
/// - kSpin: `Spin(point)` depends on the quantities of both spins.
///
/// The functions are written with jets and return the energy density; derivatives
/// come from the jets. Functionals are combined with `+` and with a factor from the
/// left: `0.75 * PbeExchange{} + PbeCorrelation{}`.

#include "excgrid/vector/jet.hpp"

#include <type_traits>

namespace excgrid::vector {
inline namespace EXCGRID_VECTOR_ABI {

/// How a functional is written.
/// \ingroup excgrid-vector
enum class Form {
    kExchange, ///< One spin at a time.
    kTotal, ///< Total density and polarisation.
    kSpin, ///< All seven quantities.
};

/// What a functional reads.
/// \ingroup excgrid-vector
enum class Level {
    kDensity = 0, ///< The density only (LDA).
    kGradient = 1, ///< Also the density gradient (GGA).
    kKineticEnergy = 2, ///< Also the kinetic energy density (meta-GGA).
};

/// Densities below this value, in 1/Bohr^3, give zero energy and derivatives.
/// \ingroup excgrid-vector
inline constexpr double kSmallestDensity = 1e-15;

/// The point of a kTotal functional.
/// \ingroup excgrid-vector
template <bool kIsPolarized, class N, class P, class Q, class G, class K> struct TotalPoint {
    static constexpr bool kPolarized = kIsPolarized; ///< Whether the two spins may differ.
    N n; ///< The total density.
    P up; ///< 1 + z with the polarisation z; a constant 1 without polarisation.
    Q down; ///< 1 - z.
    G gamma; ///< The square of the gradient of the total density.
    K tau; ///< The total kinetic energy density.
};

/// The point of a kSpin functional.
/// \ingroup excgrid-vector
template <bool kIsPolarized,
          class Ra,
          class Rb,
          class Saa,
          class Sab,
          class Sbb,
          class Ta,
          class Tb>
struct SpinPoint {
    static constexpr bool kPolarized = kIsPolarized; ///< Whether the two spins may differ.
    Ra rhoA; ///< The spin-up density.
    Rb rhoB; ///< The spin-down density.
    Saa sigmaAa; ///< grad(rhoA) . grad(rhoA).
    Sab sigmaAb; ///< grad(rhoA) . grad(rhoB).
    Sbb sigmaBb; ///< grad(rhoB) . grad(rhoB).
    Ta tauA; ///< The spin-up kinetic energy density.
    Tb tauB; ///< The spin-down kinetic energy density.
};

namespace detail {

inline constexpr double kPi = 3.14159265358979323846;
inline constexpr double kCbrt2 = 1.25992104989487316477;
/// (3/4) (6/pi)^(1/3): exchange of one spin is -kSpinExchange rho^(4/3).
inline constexpr double kSpinExchange = 0.93052573634910002500;
/// (3 pi^2)^(1/3).
inline constexpr double kFermi = 3.09366772628013593097;
/// (6 pi^2)^(2/3).
inline constexpr double kSpinFermiSquare = 15.19266624115199045763;
/// (3/(4 pi))^(1/3).
inline constexpr double kWignerSeitz = 0.62035049089940001667;
/// The second derivative of the spin interpolation function f at z = 0.
inline constexpr double kInterpolationCurvature = 1.70992093416136561756;

/// u^4.
template <class U> EXCGRID_VECTOR_INLINE U Fourth(const U& u) noexcept {
    return Square(Square(u));
}

/// rho^(4/3).
template <class U> EXCGRID_VECTOR_INLINE U FourThirds(const U& rho) noexcept {
    return PowerWithValue(rho, rho.Value() * Cbrt(rho.Value()), 4.0 / 3.0);
}

/// rho^(5/3).
template <class U> EXCGRID_VECTOR_INLINE U FiveThirds(const U& rho) noexcept {
    const auto root = Cbrt(rho.Value());
    return PowerWithValue(rho, rho.Value() * (root * root), 5.0 / 3.0);
}

/// arsinh(sqrt(u)) / sqrt(u).
template <class U> EXCGRID_VECTOR_INLINE U ArsinhRatioOf(const U& u) noexcept {
    return Compose(u, ArsinhRatio(u.Value()));
}

/// The spin interpolation function f(z) = [(1+z)^(4/3) + (1-z)^(4/3) - 2] / (2^(4/3) - 2).
template <class P, class Q>
EXCGRID_VECTOR_INLINE auto Interpolation(const P& up, const Q& down) noexcept {
    return (0.5 / (kCbrt2 - 1.0)) * ((FourThirds(up) + FourThirds(down)) - 2.0);
}

/// phi(z) = [(1+z)^(2/3) + (1-z)^(2/3)] / 2.
template <class P, class Q>
EXCGRID_VECTOR_INLINE auto SpinScaling(const P& up, const Q& down) noexcept {
    const auto a = Cbrt(up.Value());
    const auto b = Cbrt(down.Value());
    return 0.5 * (PowerWithValue(up, a * a, 2.0 / 3.0) + PowerWithValue(down, b * b, 2.0 / 3.0));
}

/// The three functions of the density in the uniform-gas correlation of Perdew and
/// Wang, Phys. Rev. B 45, 13244 (1992), with their derivatives by rs if wanted.
struct UniformGasFit {
    double a; ///< The factor A.
    double alpha; ///< alpha_1.
    double beta1; ///< beta_1.
    double beta2; ///< beta_2.
    double beta3; ///< beta_3.
    double beta4; ///< beta_4.

    /// \returns Whether two fits have the same parameters.
    friend constexpr bool operator==(const UniformGasFit&, const UniformGasFit&) = default;
};

/// The published digits.
struct PerdewWangDigits {
    static EXCGRID_VECTOR_INLINE constexpr UniformGasFit Stiffness() noexcept {
        return {0.016887, 0.11125, 10.357, 3.6231, 0.88026, 0.49671};
    }

    static EXCGRID_VECTOR_INLINE constexpr UniformGasFit Unpolarized() noexcept {
        return {0.031091, 0.2137, 7.5957, 3.5876, 1.6382, 0.49294};
    }

    static EXCGRID_VECTOR_INLINE constexpr UniformGasFit Polarized() noexcept {
        return {0.015545, 0.20548, 14.1189, 6.1977, 3.3662, 0.62517};
    }
};

/// A with more digits, as in the PBE and SCAN programs of their authors.
struct PbeDigits {
    static EXCGRID_VECTOR_INLINE constexpr UniformGasFit Stiffness() noexcept {
        return {0.0168869, 0.11125, 10.357, 3.6231, 0.88026, 0.49671};
    }

    static EXCGRID_VECTOR_INLINE constexpr UniformGasFit Unpolarized() noexcept {
        return {0.0310907, 0.2137, 7.5957, 3.5876, 1.6382, 0.49294};
    }

    static EXCGRID_VECTOR_INLINE constexpr UniformGasFit Polarized() noexcept {
        return {0.01554535, 0.20548, 14.1189, 6.1977, 3.3662, 0.62517};
    }
};

/// G(rs) = -2A (1 + alpha rs) ln(1 + 1 / (2A (beta1 rs^(1/2) + ... + beta4 rs^2))).
template <class R>
EXCGRID_VECTOR_INLINE R UniformGas(const UniformGasFit& fit,
                                   const R& rs,
                                   const R& rootRs) noexcept {
    const R series =
        rootRs * (fit.beta1 + rootRs * (fit.beta2 + rootRs * (fit.beta3 + fit.beta4 * rootRs)));
    return (-2.0 * fit.a) * ((1.0 + fit.alpha * rs) * Log1p(Reciprocal((2.0 * fit.a) * series)));
}

/// The derivative of UniformGas by rs, as a function.
template <class R>
EXCGRID_VECTOR_INLINE R UniformGasSlope(const UniformGasFit& fit,
                                        const R& rs,
                                        const R& rootRs) noexcept {
    const R series =
        rootRs * (fit.beta1 + rootRs * (fit.beta2 + rootRs * (fit.beta3 + fit.beta4 * rootRs)));
    const R slope = (0.5 * fit.beta1) * Reciprocal(rootRs) +
                    (fit.beta2 + rootRs * (1.5 * fit.beta3 + (2.0 * fit.beta4) * rootRs));
    return (-2.0 * fit.a * fit.alpha) * Log1p(Reciprocal((2.0 * fit.a) * series)) +
           (2.0 * fit.a) *
               ((1.0 + fit.alpha * rs) * slope / (series * (1.0 + (2.0 * fit.a) * series)));
}

/// The Wigner-Seitz radius.
template <class N> EXCGRID_VECTOR_INLINE N WignerSeitz(const N& n) noexcept {
    return PowerWithValue(n, typename N::Pack(kWignerSeitz) / Cbrt(n.Value()), -1.0 / 3.0);
}

/// Joins the unpolarised, polarised and stiffness parts to the energy per electron:
/// e0 - ac f (1 - z^4) / f''(0) + (e1 - e0) f z^4.
template <class R, class P, class Q>
EXCGRID_VECTOR_INLINE auto JoinSpins(const R& unpolarized,
                                     const R& polarized,
                                     const R& stiffness,
                                     const P& up,
                                     const Q& down) noexcept {
    const auto f = Interpolation(up, down);
    const auto z4 = Fourth(0.5 * (up - down));
    return unpolarized - (1.0 / kInterpolationCurvature) * stiffness * (f * (1.0 - z4)) +
           (polarized - unpolarized) * (f * z4);
}

/// The correlation energy per electron of the uniform gas.
template <class Digits, class Point>
EXCGRID_VECTOR_INLINE auto UniformGasEnergy(const Point& point) noexcept {
    const auto rs = WignerSeitz(point.n);
    const auto rootRs = Sqrt(rs);
    const auto unpolarized = UniformGas(Digits::Unpolarized(), rs, rootRs);

    if constexpr (Point::kPolarized)
    {
        return JoinSpins(unpolarized,
                         UniformGas(Digits::Polarized(), rs, rootRs),
                         UniformGas(Digits::Stiffness(), rs, rootRs),
                         point.up,
                         point.down);
    } else
    {
        return unpolarized;
    }
}

/// phi^3, or the constant 1 without polarisation.
template <class Point> EXCGRID_VECTOR_INLINE auto SpinScalingCube(const Point& point) noexcept {
    return Cube(SpinScaling(point.up, point.down));
}

/// The gradient term of PW91 and PBE correlation,
/// G phi^3 ln(1 + r t^2 (1 + A t^2) / (1 + A t^2 + A^2 t^4)), A = r / (exp(-e/(G phi^3)) - 1).
///
/// With w = exp(-e/(G phi^3)) - 1 and y = r t^2 the logarithm's argument is
/// 1 + y w (w + y) / (w^2 + w y + y^2), which has no overflow and no cancellation.
template <class E, class T2, class Phi3>
EXCGRID_VECTOR_INLINE auto GradientLogarithm(
    const E& energy, const T2& t2, const Phi3& phi3, double g, double ratio) noexcept {
    const auto scale = g * phi3;
    const auto w = Expm1(-(energy / scale));
    const auto y = ratio * t2;
    const auto sum = w + y;
    const auto wSum = w * sum;
    return scale * Log1p(y * wSum / (wSum + Square(y)));
}

/// t^2 = pi gamma / (16 phi^2 kF n^2).
template <class Point, class Phi>
EXCGRID_VECTOR_INLINE auto ReducedGradientSquare(const Point& point, const Phi& phi) noexcept {
    using N = decltype(point.n);
    using T = typename std::remove_cv_t<N>::Pack;
    const T value =
        T(kPi / (16.0 * kFermi)) / (point.n.Value() * point.n.Value() * Cbrt(point.n.Value()));
    return PowerWithValue(point.n, value, -7.0 / 3.0) * point.gamma / Square(phi);
}

inline constexpr double kPbeGamma = 0.03109069086965489503; // (1 - ln 2) / pi^2

/// PBE correlation per electron.
template <class Point>
EXCGRID_VECTOR_INLINE auto PbeEnergyPerElectron(const Point& point, double beta) noexcept {
    const auto energy = UniformGasEnergy<PbeDigits>(point);

    if constexpr (Point::kPolarized)
    {
        const auto phi = SpinScaling(point.up, point.down);
        return energy + GradientLogarithm(energy,
                                          ReducedGradientSquare(point, phi),
                                          Cube(phi),
                                          kPbeGamma,
                                          beta / kPbeGamma);
    } else
    {
        const auto one = point.up;
        return energy +
               GradientLogarithm(
                   energy, ReducedGradientSquare(point, one), one, kPbeGamma, beta / kPbeGamma);
    }
}

/// PBE correlation per electron of a density with one spin only.
template <class R, class S>
EXCGRID_VECTOR_INLINE auto PbeEnergyOneSpin(const R& rho, const S& sigma, double beta) noexcept {
    constexpr double kPhi = 0.79370052598409973738; // 2^(-1/3)
    using T = typename R::Pack;
    const auto rs = WignerSeitz(rho);
    const auto energy = UniformGas(PbeDigits::Polarized(), rs, Sqrt(rs));
    const T value =
        T(kPi / (16.0 * kFermi * kPhi * kPhi)) / (rho.Value() * rho.Value() * Cbrt(rho.Value()));
    const auto t2 = PowerWithValue(rho, value, -7.0 / 3.0) * sigma;
    // phi^3 = 1/2.
    const auto scale = 0.5 * kPbeGamma;
    const auto w = Expm1((-1.0 / scale) * energy);
    const auto y = (beta / kPbeGamma) * t2;
    const auto wSum = w * (w + y);
    return energy + scale * Log1p(y * wSum / (wSum + Square(y)));
}

} // namespace detail

/// Slater exchange.
/// \ingroup excgrid-vector
struct SlaterExchange {
    static constexpr Form kForm = Form::kExchange; ///< The form.
    static constexpr Level kLevel = Level::kDensity; ///< What it reads.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const SlaterExchange&, const SlaterExchange&) = default;

    /// \param rho The density of one spin.
    /// \returns The energy density of this spin.
    template <class R, class S, class K>
    EXCGRID_VECTOR_INLINE auto Channel(const R& rho,
                                       const S& /*sigma*/,
                                       const K& /*tau*/) const noexcept {
        return -detail::kSpinExchange * detail::FourThirds(rho);
    }
};

/// Becke's 1988 exchange functional, Phys. Rev. A 38, 3098.
/// \ingroup excgrid-vector
struct Becke88Exchange {
    static constexpr Form kForm = Form::kExchange; ///< The form.
    static constexpr Level kLevel = Level::kGradient; ///< What it reads.
    double beta = 0.0042; ///< The gradient coefficient.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const Becke88Exchange&, const Becke88Exchange&) = default;

    /// \param rho The density of one spin.
    /// \param sigma The square of its gradient.
    /// \returns The energy density of this spin.
    template <class R, class S, class K>
    EXCGRID_VECTOR_INLINE auto Channel(const R& rho,
                                       const S& sigma,
                                       const K& /*tau*/) const noexcept {
        const auto power = detail::FourThirds(rho);
        const auto u = sigma / Square(power);
        return power * (-detail::kSpinExchange -
                        beta * u / (1.0 + (6.0 * beta) * (u * detail::ArsinhRatioOf(u))));
    }
};

/// The short-range part of Becke's 1988 exchange by the scheme of Iikura, Tsuneda,
/// Yanai and Hirao, J. Chem. Phys. 115, 3540 (2001), for any range parameter.
/// \ingroup excgrid-vector
struct ShortRangeBecke88Exchange {
    static constexpr Form kForm = Form::kExchange; ///< The form.
    static constexpr Level kLevel = Level::kGradient; ///< What it reads.
    double omega = 0.33; ///< The range parameter in 1/Bohr; larger than zero.
    double beta = 0.0042; ///< The gradient coefficient.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const ShortRangeBecke88Exchange&,
                                     const ShortRangeBecke88Exchange&) = default;

    /// \param rho The density of one spin.
    /// \param sigma The square of its gradient.
    /// \returns The energy density of this spin.
    template <class R, class S, class K>
    EXCGRID_VECTOR_INLINE auto Channel(const R& rho,
                                       const S& sigma,
                                       const K& /*tau*/) const noexcept {
        // -(K/2) rho^(4/3) F(a) with a = omega sqrt(K) / (6 sqrt(pi) rho^(1/3)). K is
        // expressed by a, which leaves -(18 pi / omega^2) rho^2 [a^2 F(a)].
        const auto u = sigma / Square(detail::FourThirds(rho));
        const auto k = 2.0 * detail::kSpinExchange +
                       (2.0 * beta) * u / (1.0 + (6.0 * beta) * (u * detail::ArsinhRatioOf(u)));
        constexpr double kSqrtPi = 1.77245385090551602730;
        const auto a = (omega / (6.0 * kSqrtPi)) * (Sqrt(k) / Cbrt(rho));
        return (-18.0 * detail::kPi / (omega * omega)) *
               (Square(rho) * Compose(a, ShortRangeAttenuation(a.Value())));
    }
};

/// Exchange of the PBE form: the enhancement 1 + kappa - kappa / (1 + mu s^2 / kappa)
/// of Perdew, Burke and Ernzerhof, Phys. Rev. Lett. 77, 3865 (1996).
/// \ingroup excgrid-vector
struct PbeExchange {
    static constexpr Form kForm = Form::kExchange; ///< The form.
    static constexpr Level kLevel = Level::kGradient; ///< What it reads.
    double kappa = 0.804; ///< The limit of the enhancement, minus one.
    double mu = 0.2195149727645171; ///< The gradient coefficient.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const PbeExchange&, const PbeExchange&) = default;

    /// \param rho The density of one spin.
    /// \param sigma The square of its gradient.
    /// \returns The energy density of this spin.
    template <class R, class S, class K>
    EXCGRID_VECTOR_INLINE auto Channel(const R& rho,
                                       const S& sigma,
                                       const K& /*tau*/) const noexcept {
        const auto power = detail::FourThirds(rho);
        const auto p = (mu / (4.0 * detail::kSpinFermiSquare)) * (sigma / Square(power));
        // 1 + kappa p / (kappa + p), without the difference of two close numbers.
        return -detail::kSpinExchange * (power * (1.0 + kappa * (p / (kappa + p))));
    }
};

/// Exchange of the RPBE form: the enhancement 1 + kappa (1 - exp(-mu s^2 / kappa)) of
/// Hammer, Hansen and Norskov, Phys. Rev. B 59, 7413 (1999).
/// \ingroup excgrid-vector
struct RpbeExchange {
    static constexpr Form kForm = Form::kExchange; ///< The form.
    static constexpr Level kLevel = Level::kGradient; ///< What it reads.
    double kappa = 0.804; ///< The limit of the enhancement, minus one.
    double mu = 0.2195149727645171; ///< The gradient coefficient.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const RpbeExchange&, const RpbeExchange&) = default;

    /// \param rho The density of one spin.
    /// \param sigma The square of its gradient.
    /// \returns The energy density of this spin.
    template <class R, class S, class K>
    EXCGRID_VECTOR_INLINE auto Channel(const R& rho,
                                       const S& sigma,
                                       const K& /*tau*/) const noexcept {
        const auto power = detail::FourThirds(rho);
        const auto p = (-mu / (4.0 * detail::kSpinFermiSquare * kappa)) * (sigma / Square(power));
        return -detail::kSpinExchange * (power * (1.0 - kappa * Expm1(p)));
    }
};

/// Exchange of Perdew and Wang 1991, Phys. Rev. B 46, 6671 (1992).
/// \ingroup excgrid-vector
struct Pw91Exchange {
    static constexpr Form kForm = Form::kExchange; ///< The form.
    static constexpr Level kLevel = Level::kGradient; ///< What it reads.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const Pw91Exchange&, const Pw91Exchange&) = default;

    /// \param rho The density of one spin.
    /// \param sigma The square of its gradient.
    /// \returns The energy density of this spin.
    template <class R, class S, class K>
    EXCGRID_VECTOR_INLINE auto Channel(const R& rho,
                                       const S& sigma,
                                       const K& /*tau*/) const noexcept {
        constexpr double kB = 7.7956;
        const auto power = detail::FourThirds(rho);
        const auto s2 = (1.0 / (4.0 * detail::kSpinFermiSquare)) * (sigma / Square(power));
        const auto common = (0.19645 * kB) * (s2 * detail::ArsinhRatioOf((kB * kB) * s2));
        const auto numerator = common + (0.2743 - 0.1508 * Exp(-100.0 * s2)) * s2;
        const auto denominator = common + 0.004 * Square(s2);
        return -detail::kSpinExchange * (power * ((1.0 + numerator) / (1.0 + denominator)));
    }
};

/// Exchange of Adamo and Barone (mPW), J. Chem. Phys. 108, 664 (1998).
/// \ingroup excgrid-vector
struct MPw91Exchange {
    static constexpr Form kForm = Form::kExchange; ///< The form.
    static constexpr Level kLevel = Level::kGradient; ///< What it reads.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const MPw91Exchange&, const MPw91Exchange&) = default;

    /// \param rho The density of one spin.
    /// \param sigma The square of its gradient.
    /// \returns The energy density of this spin.
    template <class R, class S, class K>
    EXCGRID_VECTOR_INLINE auto Channel(const R& rho,
                                       const S& sigma,
                                       const K& /*tau*/) const noexcept {
        constexpr double kB = 0.00426;
        constexpr double kC = 1.6455307846;
        constexpr double kFactor = 0.00426 - 0.00189038116669992621; // b - 5 (36 pi)^(-5/3)
        constexpr double kLimit = 1.07466130267764643; // 2 (4 pi)^(1/3) / 3^(4/3)
        const auto power = detail::FourThirds(rho);
        const auto u = sigma / Square(power);
        // x^3.72; its second derivative by u is infinite at u = 0, hence the limit.
        const auto high = 0.000001 * Power(AtLeast(u, 1e-40), 1.86);
        const auto numerator = kB * u - kFactor * (u * Exp(-kC * u)) - high;
        const auto denominator = 1.0 + (6.0 * kB) * (u * detail::ArsinhRatioOf(u)) + kLimit * high;
        return power * (-detail::kSpinExchange - numerator / denominator);
    }
};

namespace detail {

/// The parameters of one VWN fit.
struct VwnFit {
    double a; ///< The factor A.
    double x0; ///< x_0.
    double b; ///< b.
    double c; ///< c.
};

/// The square root of a positive constant, by Newton's method.
[[nodiscard]] EXCGRID_VECTOR_INLINE constexpr double ConstantRoot(double value) noexcept {
    double root = value > 1.0 ? value : 1.0;

    for (int i = 0; i < 64; ++i)
    {
        root = 0.5 * (root + value / root);
    }

    return root;
}

/// The VWN fit function of x = sqrt(rs).
template <class R> EXCGRID_VECTOR_INLINE R Vwn(const VwnFit& fit, double q, const R& x) noexcept {
    const R polynomial = fit.c + x * (fit.b + x);
    const double atZero = fit.c + fit.x0 * (fit.b + fit.x0);
    const R angle = Atan(q * Reciprocal(fit.b + 2.0 * x));
    const double part = fit.b * fit.x0 / atZero;
    const R ratio = Square(x) / polynomial;
    const R shifted = Square(x - fit.x0) / polynomial;
    return fit.a * (Log(ratio) - part * Log(shifted) +
                    (2.0 / q * (fit.b - part * (fit.b + 2.0 * fit.x0))) * angle);
}

template <class R> EXCGRID_VECTOR_INLINE R VwnRoot(const R& n) noexcept {
    using T = typename R::Pack;
    return PowerWithValue(n, Sqrt(T(kWignerSeitz) / Cbrt(n.Value())), -1.0 / 6.0);
}

} // namespace detail

/// Vosko-Wilk-Nusair correlation, Can. J. Phys. 58, 1200 (1980), formula 5.
/// \ingroup excgrid-vector
struct Vwn5Correlation {
    static constexpr Form kForm = Form::kTotal; ///< The form.
    static constexpr Level kLevel = Level::kDensity; ///< What it reads.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const Vwn5Correlation&, const Vwn5Correlation&) = default;

    /// \param point The point.
    /// \returns The energy density.
    template <class Point> EXCGRID_VECTOR_INLINE auto Total(const Point& point) const noexcept {
        constexpr detail::VwnFit kUnpolarized{0.0310907, -0.10498, 3.72744, 12.9352};
        constexpr double kUnpolarizedQ = detail::ConstantRoot(4.0 * 12.9352 - 3.72744 * 3.72744);
        const auto x = detail::VwnRoot(point.n);
        const auto unpolarized = detail::Vwn(kUnpolarized, kUnpolarizedQ, x);

        if constexpr (Point::kPolarized)
        {
            constexpr detail::VwnFit kPolarized{0.01554535, -0.325, 7.06042, 18.0578};
            constexpr double kPolarizedQ = detail::ConstantRoot(4.0 * 18.0578 - 7.06042 * 7.06042);
            constexpr detail::VwnFit kStiffness{
                1.0 / (6.0 * detail::kPi * detail::kPi), -0.0047584, 1.13107, 13.0045};
            constexpr double kStiffnessQ = detail::ConstantRoot(4.0 * 13.0045 - 1.13107 * 1.13107);
            return point.n * detail::JoinSpins(unpolarized,
                                               detail::Vwn(kPolarized, kPolarizedQ, x),
                                               detail::Vwn(kStiffness, kStiffnessQ, x),
                                               point.up,
                                               point.down);
        } else
        {
            return point.n * unpolarized;
        }
    }
};

/// Vosko-Wilk-Nusair correlation, formula 3.
/// \ingroup excgrid-vector
struct Vwn3Correlation {
    static constexpr Form kForm = Form::kTotal; ///< The form.
    static constexpr Level kLevel = Level::kDensity; ///< What it reads.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const Vwn3Correlation&, const Vwn3Correlation&) = default;

    /// \param point The point.
    /// \returns The energy density.
    template <class Point> EXCGRID_VECTOR_INLINE auto Total(const Point& point) const noexcept {
        constexpr detail::VwnFit kUnpolarized{0.0310907, -0.409286, 13.072, 42.7198};
        constexpr double kUnpolarizedQ = detail::ConstantRoot(4.0 * 42.7198 - 13.072 * 13.072);
        const auto x = detail::VwnRoot(point.n);
        const auto unpolarized = detail::Vwn(kUnpolarized, kUnpolarizedQ, x);

        if constexpr (Point::kPolarized)
        {
            constexpr detail::VwnFit kPolarized{0.01554535, -0.743294, 20.1231, 101.578};
            constexpr double kPolarizedQ = detail::ConstantRoot(4.0 * 101.578 - 20.1231 * 20.1231);
            return point.n *
                   (unpolarized + (detail::Vwn(kPolarized, kPolarizedQ, x) - unpolarized) *
                                      detail::Interpolation(point.up, point.down));
        } else
        {
            return point.n * unpolarized;
        }
    }
};

/// Correlation of the uniform electron gas by Perdew and Wang, Phys. Rev. B 45,
/// 13244 (1992).
/// \ingroup excgrid-vector
struct Pw92Correlation {
    static constexpr Form kForm = Form::kTotal; ///< The form.
    static constexpr Level kLevel = Level::kDensity; ///< What it reads.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const Pw92Correlation&, const Pw92Correlation&) = default;

    /// \param point The point.
    /// \returns The energy density.
    template <class Point> EXCGRID_VECTOR_INLINE auto Total(const Point& point) const noexcept {
        return point.n * detail::UniformGasEnergy<detail::PerdewWangDigits>(point);
    }
};

/// Correlation of Perdew, Burke and Ernzerhof, Phys. Rev. Lett. 77, 3865 (1996).
/// \ingroup excgrid-vector
struct PbeCorrelation {
    static constexpr Form kForm = Form::kTotal; ///< The form.
    static constexpr Level kLevel = Level::kGradient; ///< What it reads.
    double beta = 0.06672455060314922; ///< The gradient coefficient.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const PbeCorrelation&, const PbeCorrelation&) = default;

    /// \param point The point.
    /// \returns The energy density.
    template <class Point> EXCGRID_VECTOR_INLINE auto Total(const Point& point) const noexcept {
        return point.n * detail::PbeEnergyPerElectron(point, beta);
    }
};

/// Correlation of Perdew and Wang 1991, Phys. Rev. B 46, 6671 (1992).
/// \ingroup excgrid-vector
struct Pw91Correlation {
    static constexpr Form kForm = Form::kTotal; ///< The form.
    static constexpr Level kLevel = Level::kGradient; ///< What it reads.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const Pw91Correlation&, const Pw91Correlation&) = default;

    /// \param point The point.
    /// \returns The energy density.
    template <class Point> EXCGRID_VECTOR_INLINE auto Total(const Point& point) const noexcept {
        constexpr double kAlpha = 0.09;
        constexpr double kCx = -0.001667;
        constexpr double kCc0 = 0.004235;
        constexpr double kNu = 16.0 * detail::kFermi / detail::kPi;
        constexpr double kBeta = kNu * kCc0;

        const auto energy = detail::UniformGasEnergy<detail::PerdewWangDigits>(point);
        const auto rs = detail::WignerSeitz(point.n);
        const auto coefficient = (2.568 + rs * (23.266 + 0.007389 * rs)) /
                                     (1000.0 * (1.0 + rs * (8.723 + rs * (0.472 + 0.07389 * rs)))) -
                                 (kCx + kCc0 + 3.0 / 7.0 * kCx);
        // ks^2 / kF^2 = 4 / (pi kF), and 1 / kF = rs / (kWignerSeitz (3 pi^2)^(1/3)).
        constexpr double kDecay =
            100.0 * 4.0 / (detail::kPi * detail::kFermi * detail::kWignerSeitz);

        if constexpr (Point::kPolarized)
        {
            const auto phi = detail::SpinScaling(point.up, point.down);
            const auto phi3 = Cube(phi);
            const auto t2 = detail::ReducedGradientSquare(point, phi);
            const auto first = detail::GradientLogarithm(
                energy, t2, phi3, kBeta * kBeta / (2.0 * kAlpha), 2.0 * kAlpha / kBeta);
            const auto second = kNu * (coefficient * (phi3 * t2)) *
                                Exp(-kDecay * (rs * (detail::Fourth(phi) * t2)));
            return point.n * (energy + first + second);
        } else
        {
            const auto t2 = detail::ReducedGradientSquare(point, point.up);
            const auto first = detail::GradientLogarithm(
                energy, t2, point.up, kBeta * kBeta / (2.0 * kAlpha), 2.0 * kAlpha / kBeta);
            const auto second = kNu * (coefficient * t2) * Exp(-kDecay * (rs * t2));
            return point.n * (energy + first + second);
        }
    }
};

/// Correlation of Perdew, Phys. Rev. B 33, 8822 (1986), with the uniform gas of
/// Perdew and Zunger, Phys. Rev. B 23, 5048 (1981).
/// \ingroup excgrid-vector
struct P86Correlation {
    static constexpr Form kForm = Form::kTotal; ///< The form.
    static constexpr Level kLevel = Level::kGradient; ///< What it reads.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const P86Correlation&, const P86Correlation&) = default;

    /// \param point The point.
    /// \returns The energy density.
    template <class Point> EXCGRID_VECTOR_INLINE auto Total(const Point& point) const noexcept {
        using T = typename std::remove_cvref_t<decltype(point.n)>::Pack;
        const auto rs = detail::WignerSeitz(point.n);
        const auto rootRs = Sqrt(rs);
        const auto logRs = Log(rs);
        const auto isDense = rs.Value() < T(1.0);

        const auto unpolarized = Select(isDense,
                                        (0.0311 + 0.0020 * rs) * logRs - (0.048 + 0.0116 * rs),
                                        -0.1423 * Reciprocal(1.0 + 1.0529 * rootRs + 0.3334 * rs));

        constexpr double kLimit = 0.001667 + 0.002568;
        constexpr double kScale = 1.745 * 0.11 * kLimit;
        const auto coefficient = 0.001667 + (0.002568 + rs * (0.023266 + 7.389e-6 * rs)) /
                                                (1.0 + rs * (8.723 + rs * (0.472 + 0.07389 * rs)));
        // The square of the exponent Phi, and Phi^2 exp(-Phi) as its function.
        const T value = T(1.0) / (point.n.Value() * point.n.Value() * Cbrt(point.n.Value()));
        const auto scaled = (1.0 / kScale) * coefficient;
        const auto square = Square(Reciprocal(coefficient)) *
                            ((kScale * kScale) * PowerWithValue(point.n, value, -7.0 / 3.0)) *
                            point.gamma;
        const auto gradient = coefficient * Square(scaled) * DampedSquare(square);

        if constexpr (Point::kPolarized)
        {
            const auto polarized =
                Select(isDense,
                       (0.01555 + 0.0007 * rs) * logRs - (0.0269 + 0.0048 * rs),
                       -0.0843 * Reciprocal(1.0 + 1.3981 * rootRs + 0.2611 * rs));
            const auto spin =
                Sqrt(0.5 * (detail::FiveThirds(point.up) + detail::FiveThirds(point.down)));
            return point.n *
                   (unpolarized +
                    (polarized - unpolarized) * detail::Interpolation(point.up, point.down) +
                    gradient / spin);
        } else
        {
            return point.n * (unpolarized + gradient);
        }
    }

private:
    /// u exp(-sqrt(u)); its second derivative is infinite at u = 0, hence the limit.
    template <class U> static EXCGRID_VECTOR_INLINE U DampedSquare(const U& u) noexcept {
        using T = typename U::Pack;
        const T root = Sqrt(Max(u.Value(), T(1e-40)));
        const T decay = Exp(-root);
        const T inverse = T(1.0) / root;
        return Compose(
            u,
            {u.Value() * decay,
             (T(1.0) - T(0.5) * root) * decay,
             (T(0.25) - T(0.75) * inverse) * decay,
             T(0.125) * inverse * (inverse * (T(3.0) + T(3.0) * inverse) - T(1.0)) * decay});
    }
};

namespace detail {

/// LYP correlation with the parameters a, b, c, d.
template <class Point>
EXCGRID_VECTOR_INLINE auto LypEnergy(
    const Point& point, double a, double b, double c, double d) noexcept {
    // 2^(11/3) (3/10) (3 pi^2)^(2/3).
    constexpr double kKinetic = 36.46239897876477709831;
    const auto n = point.rhoA + point.rhoB;
    using T = typename std::remove_cvref_t<decltype(n)>::Pack;
    const auto radius = PowerWithValue(n, T(1.0) / Cbrt(n.Value()), -1.0 / 3.0);
    const auto screening = Reciprocal(1.0 + d * radius);
    const auto delta = radius * (c + d * screening);
    const auto inverse = Reciprocal(n);
    const auto omega = (a * b) * (Exp(-c * radius) * screening * (Square(radius) * Cube(inverse)));
    const auto product = point.rhoA * point.rhoB;
    const auto uniform = (-4.0 * a) * (screening * (product * inverse));

    if constexpr (Point::kPolarized)
    {
        const auto square = [](const auto& rho) noexcept {
            const T root = Cbrt(rho.Value());
            return PowerWithValue(rho, rho.Value() * rho.Value() * (root * root), 8.0 / 3.0);
        };
        const auto common = 1.0 - 3.0 * delta;
        const auto slope = (delta - 11.0) * inverse;
        const auto ninth = (1.0 / 9.0) * product;
        const auto aa = ninth * (common - slope * point.rhoA) - Square(point.rhoB);
        const auto bb = ninth * (common - slope * point.rhoB) - Square(point.rhoA);
        const auto ab = ninth * (47.0 - 7.0 * delta) - (4.0 / 3.0) * Square(n);
        return uniform - omega * (kKinetic * (product * (square(point.rhoA) + square(point.rhoB))) +
                                  (aa * point.sigmaAa + ab * point.sigmaAb + bb * point.sigmaBb));
    } else
    {
        // With equal spins the three gradient terms join to -(7 delta + 3) / 72 n^2 / 4.
        const T root = Cbrt(n.Value());
        const auto kinetic = PowerWithValue(n, n.Value() * n.Value() * (root * root), 8.0 / 3.0);
        constexpr double kClosed = 2.0 * kKinetic / 6.34960420787279789901; // 2 / 2^(8/3)
        const auto gamma = 4.0 * point.sigmaAb;
        return uniform - omega * (Square(n) * ((0.25 * kClosed) * kinetic -
                                               (1.0 / 72.0) * ((3.0 + 7.0 * delta) * gamma)));
    }
}

} // namespace detail

/// Correlation of Lee, Yang and Parr, Phys. Rev. B 37, 785 (1988), without second
/// derivatives of the density (Miehlich and others, Chem. Phys. Lett. 157, 200, 1989).
/// \ingroup excgrid-vector
struct LypCorrelation {
    static constexpr Form kForm = Form::kSpin; ///< The form.
    static constexpr Level kLevel = Level::kGradient; ///< What it reads.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const LypCorrelation&, const LypCorrelation&) = default;

    /// \param point The point.
    /// \returns The energy density.
    template <class Point> EXCGRID_VECTOR_INLINE auto Spin(const Point& point) const noexcept {
        return detail::LypEnergy(point, 0.04918, 0.132, 0.2533, 0.349);
    }
};

namespace detail {

/// (3/10) (6 pi^2)^(2/3).
inline constexpr double kSpinKinetic = 0.3 * kSpinFermiSquare;

} // namespace detail

/// The kinetic-energy-density correction to Slater exchange that is exact to second
/// order: rho^(4/3) [1 + (1 - tau_P / tau_uniform) / 12].
/// \ingroup excgrid-vector
struct TauXExchange {
    static constexpr Form kForm = Form::kExchange; ///< The form.
    static constexpr Level kLevel = Level::kKineticEnergy; ///< What it reads.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const TauXExchange&, const TauXExchange&) = default;

    /// \param rho The density of one spin.
    /// \param sigma The square of its gradient.
    /// \param tau Its kinetic energy density.
    /// \returns The energy density of this spin.
    template <class R, class S, class K>
    EXCGRID_VECTOR_INLINE auto Channel(const R& rho, const S& sigma, const K& tau) const noexcept {
        const auto alpha =
            (tau - 0.125 * (sigma / rho)) / (detail::kSpinKinetic * detail::FiveThirds(rho));
        return -detail::kSpinExchange *
               (detail::FourThirds(rho) * (1.0 + (1.0 / 12.0) * (1.0 - alpha)));
    }
};

/// Exchange of Tao, Perdew, Staroverov and Scuseria, Phys. Rev. Lett. 91, 146401
/// (2003).
/// \ingroup excgrid-vector
struct TpssExchange {
    static constexpr Form kForm = Form::kExchange; ///< The form.
    static constexpr Level kLevel = Level::kKineticEnergy; ///< What it reads.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const TpssExchange&, const TpssExchange&) = default;

    /// \param rho The density of one spin.
    /// \param sigma The square of its gradient.
    /// \param tau Its kinetic energy density.
    /// \returns The energy density of this spin.
    template <class R, class S, class K>
    EXCGRID_VECTOR_INLINE auto Channel(const R& rho, const S& sigma, const K& tau) const noexcept {
        constexpr double kKappa = 0.804;
        constexpr double kB = 0.40;
        constexpr double kC = 1.59096;
        constexpr double kE = 1.537;
        constexpr double kRootE = 1.23975804090959619797;
        constexpr double kMu = 0.21951;
        constexpr double kTen = 10.0 / 81.0;
        const auto power = detail::FourThirds(rho);
        const auto uniform = detail::kSpinKinetic * detail::FiveThirds(rho);
        const auto weizsaecker = 0.125 * (sigma / rho);
        const auto safeTau = AtLeast(tau, 1e-30);
        const auto p = (1.0 / (4.0 * detail::kSpinFermiSquare)) * (sigma / Square(power));
        const auto z2 = Square(weizsaecker / safeTau);
        const auto alpha = (tau - weizsaecker) / uniform;
        const auto shifted = alpha - 1.0;
        const auto q =
            (9.0 / 20.0) * (shifted / Sqrt(1.0 + kB * (alpha * shifted))) + (2.0 / 3.0) * p;
        const auto root = Sqrt(0.5 * (1.0 + Square(uniform / safeTau)));
        const auto numerator = p * (kTen + kC * (z2 / Square(1.0 + z2)) +
                                    p * (kTen * kTen / kKappa + (kE * kMu) * p)) +
                               q * ((146.0 / 2025.0) * q - (73.0 / 405.0) * (p * root)) +
                               (2.0 * kRootE * kTen * 9.0 / 25.0) * z2;
        const auto x = numerator / Square(1.0 + kRootE * p);
        return -detail::kSpinExchange * (power * (1.0 + kKappa * (x / (kKappa + x))));
    }
};

namespace detail {

/// A derivative that is one by construction.
struct One {};

template <class T> EXCGRID_VECTOR_INLINE T operator*(T a, One /*b*/) noexcept {
    return a;
}

EXCGRID_VECTOR_INLINE Zero operator*(Zero /*a*/, One /*b*/) noexcept {
    return {};
}

/// The first, second and third derivatives of (n, z, gamma, tau), the variables of a
/// kTotal functional, by the quantities of both spins.
template <class T> struct TotalBySpin {
    T zA; ///< dz / d rhoA.
    T zB; ///< dz / d rhoB.
    T zAA; ///< The second derivatives of z.
    T zAB; ///< d^2 z / d rhoA d rhoB.
    T zBB; ///< d^2 z / d rhoB^2.
    T zAAA; ///< The third derivatives of z.
    T zAAB; ///< d^3 z / d rhoA^2 d rhoB.
    T zABB; ///< d^3 z / d rhoA d rhoB^2.
    T zBBB; ///< d^3 z / d rhoB^3.

    /// \param n The total density.
    /// \param up 1 + z.
    /// \param down 1 - z.
    EXCGRID_VECTOR_INLINE TotalBySpin(T n, T up, T down) noexcept {
        const T r = T(1.0) / n;
        const T r2 = r * r;
        const T r3 = r2 * r;
        zA = down * r;
        zB = -(up * r);
        zAA = T(-2.0) * down * r2;
        zAB = (up - down) * r2;
        zBB = T(2.0) * up * r2;
        zAAA = T(6.0) * down * r3;
        zAAB = (T(4.0) * down - T(2.0) * up) * r3;
        zABB = (T(2.0) * down - T(4.0) * up) * r3;
        zBBB = T(-6.0) * up * r3;
    }

    /// The derivative of a total variable by up to three spin variables.
    template <int kTotal, int i, int j = -1, int k = -1>
    [[nodiscard]] EXCGRID_VECTOR_INLINE auto Get() const noexcept {
        if constexpr (kTotal == 1)
        {
            if constexpr (i > 1 || j > 1 || k > 1)
            {
                return Zero{};
            } else if constexpr (j < 0)
            {
                return i == 0 ? zA : zB;
            } else if constexpr (k < 0)
            {
                return i + j == 0 ? zAA : i + j == 1 ? zAB : zBB;
            } else
            {
                return i + j + k == 0 ? zAAA : i + j + k == 1 ? zAAB : i + j + k == 2 ? zABB : zBBB;
            }
        } else if constexpr (j >= 0)
        {
            return Zero{};
        } else if constexpr ((kTotal == 0 && i <= 1) || (kTotal == 2 && (i == 2 || i == 4)) ||
                             (kTotal == 3 && i >= 5))
        {
            return One{};
        } else if constexpr (kTotal == 2 && i == 3)
        {
            return T(2.0);
        } else
        {
            return Zero{};
        }
    }
};

/// The chain rule from (n, z, gamma, tau) to the quantities of both spins.
struct SpinRule {
    template <int i, class R, class F, class U>
    static EXCGRID_VECTOR_INLINE auto First(const R& /*r*/, const F& f, const U& u) noexcept {
        return FirstTerm<0, i>(f, u) + FirstTerm<1, i>(f, u) + FirstTerm<2, i>(f, u) +
               FirstTerm<3, i>(f, u);
    }

    template <int i, int j, class R, class F, class U>
    static EXCGRID_VECTOR_INLINE auto Second(const R& /*r*/, const F& f, const U& u) noexcept {
        return SecondTerm<0, i, j>(f, u) + SecondTerm<1, i, j>(f, u) + SecondTerm<2, i, j>(f, u) +
               SecondTerm<3, i, j>(f, u) + f.template Get<1>() * u.template Get<1, i, j>();
    }

    template <int i, int j, int k, class R, class F, class U>
    static EXCGRID_VECTOR_INLINE auto Third(const R& /*r*/, const F& f, const U& u) noexcept {
        return ThirdTerm<0, i, j, k>(f, u) + ThirdTerm<1, i, j, k>(f, u) +
               ThirdTerm<2, i, j, k>(f, u) + ThirdTerm<3, i, j, k>(f, u) +
               FirstTerm<1, i>(Slope<1>{}, f, u) * u.template Get<1, j, k>() +
               FirstTerm<1, j>(Slope<1>{}, f, u) * u.template Get<1, i, k>() +
               FirstTerm<1, k>(Slope<1>{}, f, u) * u.template Get<1, i, j>() +
               f.template Get<1>() * u.template Get<1, i, j, k>();
    }

private:
    template <int kFixed> struct Slope {};

    template <int a, int i, class F, class U>
    static EXCGRID_VECTOR_INLINE auto FirstTerm(const F& f, const U& u) noexcept {
        return f.template Get<a>() * u.template Get<a, i>();
    }

    /// The derivative by spin variable i of the functional's derivative by kFixed.
    template <int /*unused*/, int i, int kFixed, class F, class U>
    static EXCGRID_VECTOR_INLINE auto FirstTerm(Slope<kFixed> /*s*/,
                                                const F& f,
                                                const U& u) noexcept {
        return f.template Get<kFixed, 0>() * u.template Get<0, i>() +
               f.template Get<kFixed, 1>() * u.template Get<1, i>() +
               f.template Get<kFixed, 2>() * u.template Get<2, i>() +
               f.template Get<kFixed, 3>() * u.template Get<3, i>();
    }

    template <int a, int i, int j, class F, class U>
    static EXCGRID_VECTOR_INLINE auto SecondTerm(const F& f, const U& u) noexcept {
        return (f.template Get<a, 0>() * u.template Get<0, j>() +
                f.template Get<a, 1>() * u.template Get<1, j>() +
                f.template Get<a, 2>() * u.template Get<2, j>() +
                f.template Get<a, 3>() * u.template Get<3, j>()) *
               u.template Get<a, i>();
    }

    template <int a, int b, int j, int k, class F, class U>
    static EXCGRID_VECTOR_INLINE auto InnerTerm(const F& f, const U& u) noexcept {
        return (f.template Get<a, b, 0>() * u.template Get<0, k>() +
                f.template Get<a, b, 1>() * u.template Get<1, k>() +
                f.template Get<a, b, 2>() * u.template Get<2, k>() +
                f.template Get<a, b, 3>() * u.template Get<3, k>()) *
               u.template Get<b, j>();
    }

    template <int a, int i, int j, int k, class F, class U>
    static EXCGRID_VECTOR_INLINE auto ThirdTerm(const F& f, const U& u) noexcept {
        return (InnerTerm<a, 0, j, k>(f, u) + InnerTerm<a, 1, j, k>(f, u) +
                InnerTerm<a, 2, j, k>(f, u) + InnerTerm<a, 3, j, k>(f, u)) *
               u.template Get<a, i>();
    }
};

/// Moves the derivatives of a kTotal functional to the quantities of both spins.
template <class T, int kOrder, unsigned kMask>
EXCGRID_VECTOR_INLINE auto ToSpins(const Jet<T, kOrder, kMask>& f, T n, T up, T down) noexcept {
    constexpr unsigned kOuter =
        3U | ((kMask & 4U) != 0 ? 28U : 0U) | ((kMask & 8U) != 0 ? 96U : 0U);
    Jet<T, kOrder, kOuter> result;
    result.entries[0] = f.Value();
    const TotalBySpin<T> bySpin(n, up, down);
    Fill<SpinRule>(result, f, bySpin);
    return result;
}

/// max(a, b) by value, with the derivatives of the chosen one.
template <class T, int kOrder, unsigned kA, unsigned kB>
EXCGRID_VECTOR_INLINE auto LargerOf(const Jet<T, kOrder, kA>& a,
                                    const Jet<T, kOrder, kB>& b) noexcept {
    return Select(b.Value() < a.Value(), a, b);
}

} // namespace detail

/// Correlation of Tao, Perdew, Staroverov and Scuseria, Phys. Rev. Lett. 91, 146401
/// (2003).
/// \ingroup excgrid-vector
struct TpssCorrelation {
    static constexpr Form kForm = Form::kSpin; ///< The form.
    static constexpr Level kLevel = Level::kKineticEnergy; ///< What it reads.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const TpssCorrelation&, const TpssCorrelation&) = default;

    /// \param point The point.
    /// \returns The energy density.
    template <class Point> EXCGRID_VECTOR_INLINE auto Spin(const Point& point) const noexcept {
        constexpr double kBeta = 0.06672455060314922;
        constexpr double kD = 2.8;
        const auto n = point.rhoA + point.rhoB;
        using N = std::remove_cvref_t<decltype(n)>;
        using T = typename N::Pack;
        constexpr int kOrder = N::kHighestOrder;
        const auto gamma = point.sigmaAa + 2.0 * point.sigmaAb + point.sigmaBb;
        const auto tau = AtLeast(point.tauA + point.tauB, 1e-30);
        const auto z = 0.125 * (gamma / (n * tau));
        const auto z2 = Square(z);

        if constexpr (Point::kPolarized)
        {
            const T inverse = T(2.0) / n.Value();
            const T up = point.rhoA.Value() * inverse + T(1e-16);
            const T down = point.rhoB.Value() * inverse + T(1e-16);
            const auto pointN = Variable<kOrder, 0>(n.Value());
            const auto pointUp = Variable<kOrder, 1>(up);
            const auto pointDown = Variable<kOrder, 1>(down, -1.0);
            const auto pointGamma = Variable<kOrder, 2>(gamma.Value());
            const auto constant = Constant<kOrder>(T(0.0));
            const TotalPoint<true,
                             std::remove_cv_t<decltype(pointN)>,
                             std::remove_cv_t<decltype(pointUp)>,
                             std::remove_cv_t<decltype(pointDown)>,
                             std::remove_cv_t<decltype(pointGamma)>,
                             std::remove_cv_t<decltype(constant)>>
                total{pointN, pointUp, pointDown, pointGamma, constant};
            const auto energy =
                detail::ToSpins(detail::PbeEnergyPerElectron(total, kBeta), n.Value(), up, down);
            const auto oneA = detail::PbeEnergyOneSpin(point.rhoA, point.sigmaAa, kBeta);
            const auto oneB = detail::PbeEnergyOneSpin(point.rhoB, point.sigmaBb, kBeta);
            const auto larger = (point.rhoA * detail::LargerOf(oneA, energy) +
                                 point.rhoB * detail::LargerOf(oneB, energy)) /
                                n;

            // C(z, xi) with xi^2 from the gradient of the polarisation.
            const auto polarization = Square((point.rhoA - point.rhoB) / n);
            const auto difference = Square(point.rhoB) * point.sigmaAa +
                                    Square(point.rhoA) * point.sigmaBb -
                                    2.0 * ((point.rhoA * point.rhoB) * point.sigmaAb);
            const T root = Cbrt(n.Value());
            const T n4 = n.Value() * n.Value() * n.Value() * n.Value();
            const auto xi =
                (1.0 / (detail::kFermi * detail::kFermi)) *
                (difference * PowerWithValue(n, T(1.0) / (n4 * (root * root)), -14.0 / 3.0));
            const auto spins = InverseFourThirds(pointUp) + InverseFourThirds(pointDown);
            const auto outer = detail::ToSpins(spins, n.Value(), up, down);
            const auto c =
                (0.53 + polarization * (0.87 + polarization * (0.50 + 2.26 * polarization))) /
                detail::Fourth(1.0 + 0.5 * (xi * outer));
            return Finish(n, energy, larger, c, z, z2, kD);
        } else
        {
            const auto one = Constant<kOrder>(T(1.0));
            const TotalPoint<false,
                             N,
                             std::remove_cv_t<decltype(one)>,
                             std::remove_cv_t<decltype(one)>,
                             std::remove_cv_t<decltype(gamma)>,
                             std::remove_cv_t<decltype(one)>>
                total{n, one, one, gamma, one};
            const auto energy = detail::PbeEnergyPerElectron(total, kBeta);
            const auto larger = detail::LargerOf(
                detail::PbeEnergyOneSpin(point.rhoA, point.sigmaAa, kBeta), energy);
            return Finish(n, energy, larger, Constant<kOrder>(T(0.53)), z, z2, kD);
        }
    }

private:
    template <class U> static EXCGRID_VECTOR_INLINE U InverseFourThirds(const U& u) noexcept {
        using T = typename U::Pack;
        return PowerWithValue(u, T(1.0) / (u.Value() * Cbrt(u.Value())), -4.0 / 3.0);
    }

    template <class N, class E, class L, class C, class Z, class Z2>
    static EXCGRID_VECTOR_INLINE auto Finish(const N& n,
                                             const E& energy,
                                             const L& larger,
                                             const C& c,
                                             const Z& z,
                                             const Z2& z2,
                                             double d) noexcept {
        const auto revised = energy * (1.0 + c * z2) - (1.0 + c) * (z2 * larger);
        return n * (revised * (1.0 + d * (revised * (z2 * z))));
    }
};

namespace detail {

/// The enhancement 1 - exp(-a1 / s^(1/2)) of SCAN, as a function of p = s^2.
template <class P> EXCGRID_VECTOR_INLINE P ScanDecay(const P& p) noexcept {
    // Below p = 1e-8 the exponential is zero to all digits.
    const P safe = AtLeast(p, 1e-8);
    using T = typename P::Pack;
    return -Expm1(-4.9479 * PowerWithValue(safe, T(1.0) / Sqrt(Sqrt(safe.Value())), -0.25));
}

/// The switching function of SCAN: exp(-left a / (1 - a)) for a < 1 and
/// -size exp(right / (1 - a)) for a > 1.
template <class A>
EXCGRID_VECTOR_INLINE A
ScanSwitch(const A& alpha, double left, double right, double size) noexcept {
    using T = typename A::Pack;
    const auto isLeft = alpha.Value() < T(1.0);
    // Within 0.002 of a = 1 both branches are zero to all digits.
    const T distance = Max(Abs(T(1.0) - alpha.Value()), T(2e-3));
    const T r = T(1.0) / distance;
    // -left a / (1 - a) = left - left / (1 - a); right / (1 - a) = -right / |1 - a|.
    const T factor = Select(isLeft, T(left), T(right));
    const T value = Select(isLeft, T(1.0), T(-size)) *
                    Exp(Select(isLeft, T(left) - T(left) * r, -(T(right) * r)));
    // The exponent's derivatives by a, with the sign of the branch.
    const T sign = Select(isLeft, T(1.0), T(-1.0));
    const T e1 = -(sign * factor * r * r);
    const T e2 = T(-2.0) * factor * r * r * r;
    const T e3 = T(-6.0) * sign * factor * r * r * r * r;
    return Compose(alpha,
                   {value,
                    value * e1,
                    value * (e2 + e1 * e1),
                    value * (e3 + T(3.0) * e1 * e2 + e1 * e1 * e1)});
}

/// The switching function of r2SCAN: that of SCAN with a polynomial for 0 < a <= 2.5.
template <class A>
EXCGRID_VECTOR_INLINE A SmoothSwitch(const A& alpha,
                                     const Coefficients<8>& middle,
                                     double left,
                                     double right,
                                     double size) noexcept {
    using T = typename A::Pack;
    const T a = alpha.Value();
    Derivatives<T> value{T(middle.values[7]), T(0.0), T(0.0), T(0.0)};

    for (int i = 6; i >= 0; --i)
    {
        value.third = value.third * a + value.second;
        value.second = value.second * a + value.first;
        value.first = value.first * a + value.value;
        value.value = value.value * a + T(middle.values[i]);
    }

    const A inside =
        Compose(alpha, {value.value, value.first, T(2.0) * value.second, T(6.0) * value.third});
    const A outside = ScanSwitch(alpha, left, right, size);
    return Select(T(0.0) < a, Select(T(2.5) < a, outside, inside), outside);
}

inline constexpr double kScanGradient = 10.0 / 81.0;
inline constexpr double kScanK1 = 0.065;
inline constexpr double kScanEta = 0.001;
inline constexpr double kScanSmoothing = 0.016983563041; // 0.361^4

/// h0 g(p) + f(alpha) ... : the enhancement of SCAN and r2SCAN exchange.
template <class X, class F, class P>
EXCGRID_VECTOR_INLINE auto ScanEnhancement(const X& x, const F& f, const P& p) noexcept {
    const auto h1 = 1.0 + kScanK1 * (x / (kScanK1 + x));
    return (h1 + f * (1.174 - h1)) * ScanDecay(p);
}

} // namespace detail

/// Exchange of Sun, Ruzsinszky and Perdew (SCAN), Phys. Rev. Lett. 115, 036402
/// (2015).
/// \ingroup excgrid-vector
struct ScanExchange {
    static constexpr Form kForm = Form::kExchange; ///< The form.
    static constexpr Level kLevel = Level::kKineticEnergy; ///< What it reads.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const ScanExchange&, const ScanExchange&) = default;

    /// \param rho The density of one spin.
    /// \param sigma The square of its gradient.
    /// \param tau Its kinetic energy density.
    /// \returns The energy density of this spin.
    template <class R, class S, class K>
    EXCGRID_VECTOR_INLINE auto Channel(const R& rho, const S& sigma, const K& tau) const noexcept {
        constexpr double kB2 = 0.12083045973594572;
        constexpr double kB1 = 511.0 / 13500.0 / (2.0 * kB2);
        constexpr double kB4 = detail::kScanGradient * detail::kScanGradient / detail::kScanK1 -
                               1606.0 / 18225.0 - kB1 * kB1;
        const auto power = detail::FourThirds(rho);
        const auto p = (1.0 / (4.0 * detail::kSpinFermiSquare)) * (sigma / Square(power));
        const auto alpha =
            (tau - 0.125 * (sigma / rho)) / (detail::kSpinKinetic * detail::FiveThirds(rho));
        const auto rest = 1.0 - alpha;
        const auto x =
            p * (detail::kScanGradient + kB4 * (p * Exp((-kB4 / detail::kScanGradient) * p))) +
            Square(kB1 * p + kB2 * (rest * Exp(-0.5 * Square(rest))));
        const auto f = detail::ScanSwitch(alpha, 0.667, 0.8, 1.24);
        return -detail::kSpinExchange * (power * detail::ScanEnhancement(x, f, p));
    }
};

/// Exchange of Furness, Kaplan, Ning, Perdew and Sun (r2SCAN), J. Phys. Chem. Lett.
/// 11, 8208 (2020).
/// \ingroup excgrid-vector
struct R2ScanExchange {
    static constexpr Form kForm = Form::kExchange; ///< The form.
    static constexpr Level kLevel = Level::kKineticEnergy; ///< What it reads.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const R2ScanExchange&, const R2ScanExchange&) = default;

    /// \param rho The density of one spin.
    /// \param sigma The square of its gradient.
    /// \param tau Its kinetic energy density.
    /// \returns The energy density of this spin.
    template <class R, class S, class K>
    EXCGRID_VECTOR_INLINE auto Channel(const R& rho, const S& sigma, const K& tau) const noexcept {
        constexpr detail::Coefficients<8> kMiddle{{1.0,
                                                   -0.667,
                                                   -0.4445555,
                                                   -0.663086601049,
                                                   1.45129704449,
                                                   -0.887998041597,
                                                   0.234528941479,
                                                   -0.023185843322}};
        constexpr double kC2 =
            -(1.0 + 2.0 * -0.667 + 3.0 * -0.4445555 + 4.0 * -0.663086601049 + 5.0 * 1.45129704449 +
              6.0 * -0.887998041597 + 7.0 * 0.234528941479 + 8.0 * -0.023185843322) *
            (1.0 - 1.174);
        constexpr double kSlope = (20.0 / 27.0 + detail::kScanEta * 5.0 / 3.0) * kC2;
        const auto power = detail::FourThirds(rho);
        const auto p = (1.0 / (4.0 * detail::kSpinFermiSquare)) * (sigma / Square(power));
        const auto weizsaecker = 0.125 * (sigma / rho);
        const auto alpha = (tau - weizsaecker) / (detail::kSpinKinetic * detail::FiveThirds(rho) +
                                                  detail::kScanEta * weizsaecker);
        const auto x =
            p * (detail::kScanGradient + kSlope * Exp((-1.0 / detail::kScanSmoothing) * Square(p)));
        const auto f = detail::SmoothSwitch(alpha, kMiddle, 0.667, 0.8, 1.24);
        return -detail::kSpinExchange * (power * detail::ScanEnhancement(x, f, p));
    }
};

/// How a functional of the SCAN family treats alpha.
/// \ingroup excgrid-vector
enum class ScanForm {
    kOriginal, ///< SCAN: (tau - tau_W) / tau_uniform.
    kRegularized, ///< rSCAN: smooth, without the limit of the uniform gas.
    kRestoredUniform, ///< r++SCAN: smooth, with the limit of the uniform gas.
    kRestoredExpansion, ///< r2SCAN: also with the second-order gradient expansion.
};

/// Correlation of the SCAN family: SCAN, rSCAN, Bartok and Yates, J. Chem. Phys. 150, 161101
/// (2019); r++SCAN, Furness and others, J. Chem. Phys. 156, 034109 (2022), and r2SCAN.
/// \tparam kVariant The treatment of alpha.
/// \ingroup excgrid-vector
template <ScanForm kVariant> struct ScanFamilyCorrelation {
    static constexpr Form kForm = Form::kTotal; ///< The form.
    static constexpr Level kLevel = Level::kKineticEnergy; ///< What it reads.
    double eta = detail::kScanEta; ///< The regularization of alpha.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const ScanFamilyCorrelation&,
                                     const ScanFamilyCorrelation&) = default;

    /// \param point The point.
    /// \returns The energy density.
    template <class Point> EXCGRID_VECTOR_INLINE auto Total(const Point& point) const noexcept {
        constexpr double kGamma = detail::kPbeGamma;
        constexpr double kB = 0.0285764;
        using T = typename std::remove_cvref_t<decltype(point.n)>::Pack;
        const auto rs = detail::WignerSeitz(point.n);
        const auto rootRs = Sqrt(rs);
        const auto energy = detail::UniformGasEnergy<detail::PbeDigits>(point);

        const T root = Cbrt(point.n.Value());
        const T eighth = T(1.0) / (point.n.Value() * point.n.Value() * (root * root));
        const auto x2 = PowerWithValue(point.n, eighth, -8.0 / 3.0) * point.gamma;
        const auto s2 = (1.0 / (4.0 * detail::kFermi * detail::kFermi)) * x2;

        const auto phi = Phi(point);
        const auto phi2 = Square(phi);
        const auto scale = kGamma * Cube(phi);
        const auto w1 = Expm1(-(energy / scale));
        const auto beta = 0.066724550603149220 * ((1.0 + 0.1 * rs) / (1.0 + 0.1778 * rs));
        const auto t2 = (1.0 / (16.0 * detail::kCbrt2 * detail::kCbrt2)) * (x2 / rs) / phi2;
        const auto y = beta * t2 / (kGamma * w1);

        // The limit of one or two electrons in one orbital.
        const auto denominator = Reciprocal(1.0 + 0.0889 * rootRs + 0.125541 * rs);
        const auto lowEnergy = -kB * denominator;
        const auto w0 = Expm1(denominator);
        const auto decay = InverseFourthRoot(1.0 + (4.0 * 0.12802585262625815) * s2);
        const auto low = (lowEnergy + kB * Log1p(w0 * (1.0 - decay))) * SpinFactor(point);

        // The kinetic energy density of the uniform gas with this polarisation.
        const auto spinKinetic = SpinKinetic(point);
        const auto uniform =
            (0.3 * detail::kFermi * detail::kFermi) * (detail::FiveThirds(point.n) * spinKinetic);
        const auto weizsaecker = 0.125 * (point.gamma / point.n);

        if constexpr (kVariant != ScanForm::kOriginal)
        {
            constexpr detail::Coefficients<8> kMiddle{{1.0,
                                                       -0.64,
                                                       -0.4352,
                                                       -1.535685604549,
                                                       3.061560252175,
                                                       -1.915710236206,
                                                       0.516884468372,
                                                       -0.051848879792}};
            const auto alpha = [&]() noexcept {
                if constexpr (kVariant == ScanForm::kRegularized)
                {
                    const auto a = (point.tau - weizsaecker) / (1e-4 * spinKinetic + uniform);
                    const auto square = Square(a);
                    return square * a / (1e-3 + square);
                } else
                {
                    return (point.tau - weizsaecker) / (uniform + eta * weizsaecker);
                }
            }();
            const auto f = detail::SmoothSwitch(alpha, kMiddle, 0.64, 1.5, 0.7);

            if constexpr (kVariant == ScanForm::kRestoredExpansion)
            {
                constexpr double kSlope = -0.64 + 2.0 * -0.4352 + 3.0 * -1.535685604549 +
                                          4.0 * 3.061560252175 + 5.0 * -1.915710236206 +
                                          6.0 * 0.516884468372 + 7.0 * -0.051848879792;
                const auto lowSlope =
                    kB * ((0.125541 + 0.04445 * Reciprocal(rootRs)) * Square(denominator));
                const auto difference =
                    20.0 * (rs * (lowSlope * SpinFactor(point) - EnergySlope(point, rs, rootRs))) -
                    (45.0 * eta) * (lowEnergy * SpinFactor(point) - energy);
                const auto correction = (kSlope / 27.0) *
                                        (difference / (spinKinetic * (scale * w1))) *
                                        (s2 * Exp((-1.0 / detail::kScanSmoothing) * Square(s2)));
                return Join(point,
                            energy + scale * Log1p(w1 * (1.0 - InverseFourthRoot(
                                                                   1.0 + 4.0 * (y - correction)))),
                            low,
                            f);
            } else
            {
                return Join(point,
                            energy + scale * Log1p(w1 * (1.0 - InverseFourthRoot(1.0 + 4.0 * y))),
                            low,
                            f);
            }
        } else
        {
            const auto alpha = (point.tau - weizsaecker) / uniform;
            return Join(point,
                        energy + scale * Log1p(w1 * (1.0 - InverseFourthRoot(1.0 + 4.0 * y))),
                        low,
                        detail::ScanSwitch(alpha, 0.64, 1.5, 0.7));
        }
    }

private:
    template <class Point, class High, class Low, class F>
    static EXCGRID_VECTOR_INLINE auto Join(const Point& point,
                                           const High& high,
                                           const Low& low,
                                           const F& f) noexcept {
        return point.n * (high + f * (low - high));
    }

    /// u^(-1/4).
    template <class U> static EXCGRID_VECTOR_INLINE U InverseFourthRoot(const U& u) noexcept {
        using T = typename U::Pack;
        return PowerWithValue(u, T(1.0) / Sqrt(Sqrt(u.Value())), -0.25);
    }

    template <class Point> static EXCGRID_VECTOR_INLINE auto Phi(const Point& point) noexcept {
        if constexpr (Point::kPolarized)
        {
            return detail::SpinScaling(point.up, point.down);
        } else
        {
            return point.up;
        }
    }

    template <class Point>
    static EXCGRID_VECTOR_INLINE auto SpinKinetic(const Point& point) noexcept {
        if constexpr (Point::kPolarized)
        {
            return 0.5 * (detail::FiveThirds(point.up) + detail::FiveThirds(point.down));
        } else
        {
            return point.up;
        }
    }

    template <class Point>
    static EXCGRID_VECTOR_INLINE auto SpinFactor(const Point& point) noexcept {
        if constexpr (Point::kPolarized)
        {
            const auto z4 = detail::Fourth(0.5 * (point.up - point.down));
            return (1.0 - (2.363 * (detail::kCbrt2 - 1.0)) *
                              detail::Interpolation(point.up, point.down)) *
                   (1.0 - Cube(z4));
        } else
        {
            return point.up;
        }
    }

    /// The derivative of the uniform gas energy by rs.
    template <class Point, class R>
    static EXCGRID_VECTOR_INLINE auto EnergySlope(const Point& point,
                                                  const R& rs,
                                                  const R& rootRs) noexcept {
        using Digits = detail::PbeDigits;
        const auto unpolarized = detail::UniformGasSlope(Digits::Unpolarized(), rs, rootRs);

        if constexpr (Point::kPolarized)
        {
            return detail::JoinSpins(unpolarized,
                                     detail::UniformGasSlope(Digits::Polarized(), rs, rootRs),
                                     detail::UniformGasSlope(Digits::Stiffness(), rs, rootRs),
                                     point.up,
                                     point.down);
        } else
        {
            return unpolarized;
        }
    }
};

/// Correlation of SCAN, Phys. Rev. Lett. 115, 036402 (2015).
/// \ingroup excgrid-vector
using ScanCorrelation = ScanFamilyCorrelation<ScanForm::kOriginal>;

/// Correlation of r2SCAN, J. Phys. Chem. Lett. 11, 8208 (2020).
/// \ingroup excgrid-vector
using R2ScanCorrelation = ScanFamilyCorrelation<ScanForm::kRestoredExpansion>;

} // namespace EXCGRID_VECTOR_ABI
} // namespace excgrid::vector
