#pragma once

/// \file
/// Correlation functionals of the density, its gradient and the kinetic energy density.

#include "excgrid/vector/density_fits.hpp"
#include "excgrid/vector/gradient_correlation.hpp"

namespace excgrid::vector {
inline namespace EXCGRID_VECTOR_ABI {

/// How the gradient coefficient of the correlation inside TPSS-like functionals depends on
/// the density.
/// \ingroup excgrid-vector
enum class GradientCoefficient {
    kConstant, ///< That of PBE.
    kScreened, ///< beta (1 + 0.1 rs) / (1 + 0.1778 rs), as in revTPSS.
    kLocalized, ///< 0.0375 + 0.08 t^2 (1 - exp(-rs^2)), as in PBEloc.
};

namespace detail {

/// The gradient coefficient at one point.
template <GradientCoefficient kCoefficient, class R, class T2>
EXCGRID_VECTOR_INLINE auto CoefficientAt(const R& rs, const T2& t2, double beta) noexcept {
    if constexpr (kCoefficient == GradientCoefficient::kConstant)
    {
        return beta + 0.0 * rs;
    } else if constexpr (kCoefficient == GradientCoefficient::kScreened)
    {
        return 0.066724550603149220 * ((1.0 + 0.1 * rs) / (1.0 + 0.1778 * rs));
    } else
    {
        return 0.0375 - 0.08 * (t2 * Expm1(-Square(rs)));
    }
}

/// PBE-like correlation per electron.
template <GradientCoefficient kCoefficient, class Point>
EXCGRID_VECTOR_INLINE auto GradientEnergy(const Point& point, double beta) noexcept {
    const auto energy = UniformGasEnergy<PbeDigits>(point);
    const auto phi = PhiOf(point);
    const auto t2 = ReducedGradientSquare(point, phi);
    const auto y =
        (1.0 / kPbeGamma) * (CoefficientAt<kCoefficient>(WignerSeitz(point.n), t2, beta) * t2);
    return energy + ScaledLogarithm(energy, y, kPbeGamma * Cube(phi), 1.0);
}

/// The same for a density with one spin only.
template <GradientCoefficient kCoefficient, class R, class S>
EXCGRID_VECTOR_INLINE auto GradientEnergyOneSpin(const R& rho,
                                                 const S& sigma,
                                                 double beta) noexcept {
    constexpr double kPhi = 0.79370052598409973738; // 2^(-1/3)
    using T = typename R::Pack;
    const auto rs = WignerSeitz(rho);
    const auto energy = UniformGas(PbeDigits::Polarized(), rs, Sqrt(rs));
    const T value =
        T(kPi / (16.0 * kFermi * kPhi * kPhi)) / (rho.Value() * rho.Value() * Cbrt(rho.Value()));
    const auto t2 = PowerWithValue(rho, value, -7.0 / 3.0) * sigma;
    const auto y = (1.0 / kPbeGamma) * (CoefficientAt<kCoefficient>(rs, t2, beta) * t2);
    const auto scale = Constant<R::kHighestOrder>(T(0.5 * kPbeGamma));
    return energy + ScaledLogarithm(energy, y, scale, 1.0);
}

/// Correlation in the form of TPSS with C(zeta, 0) = c0 + c1 zeta^2 + c2 zeta^4 + c3 zeta^6.
template <GradientCoefficient kCoefficient, class Point>
EXCGRID_VECTOR_INLINE auto RevisedEnergy(const Point& point,
                                         const double (&c)[4],
                                         double d,
                                         double beta) noexcept {
    const auto n = point.rhoA + point.rhoB;
    const auto gamma = point.sigmaAa + 2.0 * point.sigmaAb + point.sigmaBb;
    const auto tau = AtLeast(point.tauA + point.tauB, 1e-30);
    const auto z = 0.125 * (gamma / (n * tau));
    const auto z2 = Square(z);
    const auto energy = OfTotal(point, [&](const auto& total) noexcept {
        return GradientEnergy<kCoefficient>(total, beta);
    });
    const auto oneA = GradientEnergyOneSpin<kCoefficient>(point.rhoA, point.sigmaAa, beta);
    const auto finish = [&](const auto& larger, const auto& share) noexcept {
        const auto revised = energy * (1.0 + share * z2) - (1.0 + share) * (z2 * larger);
        return n * (revised * (1.0 + d * (revised * (z2 * z))));
    };

    if constexpr (Point::kPolarized)
    {
        const auto oneB = GradientEnergyOneSpin<kCoefficient>(point.rhoB, point.sigmaBb, beta);
        const auto larger =
            (point.rhoA * LargerOf(oneA, energy) + point.rhoB * LargerOf(oneB, energy)) / n;
        const auto polarization = Square((point.rhoA - point.rhoB) / n);
        // xi^2 from the gradient of the polarisation.
        const auto difference = Square(point.rhoB) * point.sigmaAa +
                                Square(point.rhoA) * point.sigmaBb -
                                2.0 * ((point.rhoA * point.rhoB) * point.sigmaAb);
        using T = typename std::remove_cvref_t<decltype(n)>::Pack;
        const T root = Cbrt(n.Value());
        const T n4 = n.Value() * n.Value() * n.Value() * n.Value();
        const auto xi =
            (1.0 / (kFermi * kFermi)) *
            (difference * PowerWithValue(n, T(1.0) / (n4 * (root * root)), -14.0 / 3.0));
        const auto spins = OfTotal(point, [](const auto& total) noexcept {
            const auto inverse = [](const auto& u) noexcept {
                return PowerWithValue(u, T(1.0) / (u.Value() * Cbrt(u.Value())), -4.0 / 3.0);
            };
            return inverse(total.up) + inverse(total.down);
        });
        const auto share =
            (c[0] + polarization * (c[1] + polarization * (c[2] + c[3] * polarization))) /
            Fourth(1.0 + 0.5 * (xi * spins));
        return finish(larger, share);
    } else
    {
        using T = typename std::remove_cvref_t<decltype(n)>::Pack;
        return finish(LargerOf(oneA, energy),
                      Constant<std::remove_cvref_t<decltype(n)>::kHighestOrder>(T(c[0])));
    }
}

} // namespace detail

/// Correlation in the form of TPSS: revTPSS, Perdew and others, Phys. Rev. Lett. 103, 026403
/// (2009); TPSSloc, Constantin, Fabiano and Della Sala, Phys. Rev. B 86, 035130 (2012); TM,
/// Tao and Mo, Phys. Rev. Lett. 117, 073001 (2016), and revTM, Jana, Sharma and Samal, J.
/// Phys. Chem. A 123, 6356 (2019).
/// \tparam kCoefficient The gradient coefficient.
/// \ingroup excgrid-vector
template <GradientCoefficient kCoefficient> struct RevisedCorrelation {
    static constexpr Form kForm = Form::kSpin; ///< The form.
    static constexpr Level kLevel = Level::kKineticEnergy; ///< What it reads.
    double c[4]; ///< The coefficients of the powers of the polarization in C(zeta, 0).
    double d = 2.8; ///< The coefficient of the last correction.
    double beta = 0.06672455060314922; ///< The gradient coefficient where it is constant.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const RevisedCorrelation&,
                                     const RevisedCorrelation&) = default;

    /// \param point The point.
    /// \returns The energy density.
    template <class Point> EXCGRID_VECTOR_INLINE auto Spin(const Point& point) const noexcept {
        return detail::RevisedEnergy<kCoefficient>(point, c, d, beta);
    }
};

/// Correlation of PKZB, Perdew, Kurth, Zupan and Blaha, Phys. Rev. Lett. 82, 2544 (1999).
/// \ingroup excgrid-vector
struct PkzbCorrelation {
    static constexpr Form kForm = Form::kSpin; ///< The form.
    static constexpr Level kLevel = Level::kKineticEnergy; ///< What it reads.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const PkzbCorrelation&, const PkzbCorrelation&) = default;

    /// \param point The point.
    /// \returns The energy density.
    template <class Point> EXCGRID_VECTOR_INLINE auto Spin(const Point& point) const noexcept {
        constexpr double kC = 0.53;
        constexpr double kBeta = 0.06672455060314922;
        constexpr auto kPbe = GradientCoefficient::kConstant;
        const auto all = detail::OfTotal(point, [](const auto& total) noexcept {
            return total.n * detail::GradientEnergy<kPbe>(total, kBeta);
        });
        const auto own = [](const auto& rho, const auto& sigma, const auto& tau) noexcept {
            const auto z = 0.125 * (sigma / (rho * AtLeast(tau, 1e-30)));
            return Square(z) * (rho * detail::GradientEnergyOneSpin<kPbe>(rho, sigma, kBeta));
        };
        const auto a = own(point.rhoA, point.sigmaAa, point.tauA);
        const auto weizsaeckerA = 0.125 * (point.sigmaAa / point.rhoA);

        if constexpr (Point::kPolarized)
        {
            const auto z = (weizsaeckerA + 0.125 * (point.sigmaBb / point.rhoB)) /
                           AtLeast(point.tauA + point.tauB, 1e-30);
            return all * (1.0 + kC * Square(z)) -
                   (1.0 + kC) * (a + own(point.rhoB, point.sigmaBb, point.tauB));
        } else
        {
            const auto z = weizsaeckerA / AtLeast(point.tauA, 1e-30);
            return all * (1.0 + kC * Square(z)) - (2.0 * (1.0 + kC)) * a;
        }
    }
};

/// Correlation of Becke, J. Chem. Phys. 104, 1040 (1996), known as B95.
/// \ingroup excgrid-vector
struct Becke95Correlation {
    static constexpr Form kForm = Form::kSpin; ///< The form.
    static constexpr Level kLevel = Level::kKineticEnergy; ///< What it reads.
    double same = 0.038; ///< The gradient coefficient for equal spins.
    double opposite = 0.0031; ///< The gradient coefficient for opposite spins.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const Becke95Correlation&,
                                     const Becke95Correlation&) = default;

    /// \param point The point.
    /// \returns The energy density.
    template <class Point> EXCGRID_VECTOR_INLINE auto Spin(const Point& point) const noexcept {
        return detail::StollEnergy<detail::PbeDigits>(
            point,
            [&](const auto& rho, const auto& sigma, const auto& tau, const auto& uniform) noexcept {
                const auto alpha = (tau - 0.125 * (sigma / rho)) /
                                   (detail::kSpinKinetic * detail::FiveThirds(rho));
                return uniform * alpha *
                       Square(Reciprocal(1.0 + same * detail::SquareOfReduced(rho, sigma)));
            },
            [&](const auto& uniform, const auto& x2) noexcept {
                return uniform / (1.0 + (2.0 * opposite) * x2);
            });
    }
};

/// The uniform gas with the self-interaction of one orbital removed, Schmidt and others, J.
/// Chem. Phys. 140, 18A510 (2014): 1 - zeta^2 tau_W / tau.
/// \ingroup excgrid-vector
struct OneOrbitalCorrelation {
    static constexpr Form kForm = Form::kTotal; ///< The form.
    static constexpr Level kLevel = Level::kKineticEnergy; ///< What it reads.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const OneOrbitalCorrelation&,
                                     const OneOrbitalCorrelation&) = default;

    /// \param point The point.
    /// \returns The energy density.
    template <class Point> EXCGRID_VECTOR_INLINE auto Total(const Point& point) const noexcept {
        const auto uniform = point.n * detail::UniformGasEnergy<detail::PbeDigits>(point);

        if constexpr (Point::kPolarized)
        {
            const auto zeta = 0.5 * (point.up - point.down);
            const auto z = 0.125 * (point.gamma / (point.n * AtLeast(point.tau, 1e-30)));
            return uniform * (1.0 - Square(zeta) * z);
        } else
        {
            return uniform + 0.0 * (point.gamma * point.tau);
        }
    }
};

} // namespace EXCGRID_VECTOR_ABI
} // namespace excgrid::vector
