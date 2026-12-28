#pragma once

/// \file
/// Correlation functionals of the density and its gradient.

#include "excgrid/vector/gradient_exchange.hpp"
#include "excgrid/vector/uniform_gas.hpp"

namespace excgrid::vector {
inline namespace EXCGRID_VECTOR_ABI {

namespace detail {

/// phi(z), or the constant 1 without polarisation.
template <class Point> EXCGRID_VECTOR_INLINE auto PhiOf(const Point& point) noexcept {
    if constexpr (Point::kPolarized)
    {
        return SpinScaling(point.up, point.down);
    } else
    {
        return point.up;
    }
}

/// The gradient term g phi^3 ln(1 + r t^2 (1 + B A t^2) / (1 + A t^2 (1 + B A t^2))) with
/// A = r / (exp(-e / (g phi^3)) - 1). B = 1 gives PBE.
template <class E, class Y, class S>
EXCGRID_VECTOR_INLINE auto ScaledLogarithm(const E& energy,
                                           const Y& y,
                                           const S& scale,
                                           double b) noexcept {
    const auto w = Expm1(-(energy / scale));
    const auto sum = w + b * y;
    return scale * Log1p(y * w * sum / (Square(w) + y * sum));
}

/// Calls a function with the total quantities of a point given by spin, and turns the
/// derivatives of its result back.
template <class Point, class Function>
EXCGRID_VECTOR_INLINE auto OfTotal(const Point& point, const Function& function) noexcept {
    const auto n = point.rhoA + point.rhoB;
    const auto gamma = point.sigmaAa + 2.0 * point.sigmaAb + point.sigmaBb;
    using T = typename std::remove_cvref_t<decltype(n)>::Pack;
    constexpr int kOrder = std::remove_cvref_t<decltype(n)>::kHighestOrder;

    if constexpr (Point::kPolarized)
    {
        const T inverse = T(2.0) / n.Value();
        const T up = point.rhoA.Value() * inverse + T(1e-16);
        const T down = point.rhoB.Value() * inverse + T(1e-16);
        const auto pointN = Variable<kOrder, 0>(n.Value());
        const auto pointUp = Variable<kOrder, 1>(up);
        const auto pointDown = Variable<kOrder, 1>(down, -1.0);
        const auto pointGamma = Variable<kOrder, 2>(Max(gamma.Value(), T(0.0)));
        const auto constant = Constant<kOrder>(T(0.0));
        const TotalPoint<true,
                         std::remove_cv_t<decltype(pointN)>,
                         std::remove_cv_t<decltype(pointUp)>,
                         std::remove_cv_t<decltype(pointDown)>,
                         std::remove_cv_t<decltype(pointGamma)>,
                         std::remove_cv_t<decltype(constant)>>
            total{pointN, pointUp, pointDown, pointGamma, constant};
        return ToSpins(function(total), n.Value(), up, down);
    } else
    {
        const auto one = Constant<kOrder>(T(1.0));
        const TotalPoint<false,
                         std::remove_cv_t<decltype(n)>,
                         std::remove_cv_t<decltype(one)>,
                         std::remove_cv_t<decltype(one)>,
                         std::remove_cv_t<decltype(gamma)>,
                         std::remove_cv_t<decltype(one)>>
            total{n, one, one, gamma, one};
        return function(total);
    }
}

} // namespace detail

/// Correlation of the form of Perdew, Burke and Ernzerhof with free parameters.
/// \ingroup excgrid-vector
struct GeneralPbeCorrelation {
    static constexpr Form kForm = Form::kTotal; ///< The form.
    static constexpr Level kLevel = Level::kGradient; ///< What it reads.
    double beta = 0.06672455060314922; ///< The gradient coefficient.
    double gamma = detail::kPbeGamma; ///< The factor of the logarithm.
    double b = 1.0; ///< The weight of the term A t^4; 0 in the form sPBE.
    double scale = 1.0; ///< A factor of the reduced gradient t.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const GeneralPbeCorrelation&,
                                     const GeneralPbeCorrelation&) = default;

    /// \param point The point.
    /// \returns The energy density.
    template <class Point> EXCGRID_VECTOR_INLINE auto Total(const Point& point) const noexcept {
        const auto energy = detail::UniformGasEnergy<detail::PbeDigits>(point);
        const auto phi = detail::PhiOf(point);
        const auto y = (beta / gamma * scale * scale) * detail::ReducedGradientSquare(point, phi);
        return point.n * (energy + detail::ScaledLogarithm(energy, y, gamma * Cube(phi), b));
    }
};

/// The gradient term of PBE on the uniform gas of Vosko, Wilk and Nusair (formula 5).
/// \ingroup excgrid-vector
struct PbeVwnCorrelation {
    static constexpr Form kForm = Form::kTotal; ///< The form.
    static constexpr Level kLevel = Level::kGradient; ///< What it reads.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const PbeVwnCorrelation&, const PbeVwnCorrelation&) = default;

    /// \param point The point.
    /// \returns The energy density.
    template <class Point> EXCGRID_VECTOR_INLINE auto Total(const Point& point) const noexcept {
        const auto energy = Vwn5Correlation{}.Total(point) / point.n;
        const auto phi = detail::PhiOf(point);
        const auto y =
            (0.06672455060314922 / detail::kPbeGamma) * detail::ReducedGradientSquare(point, phi);
        return point.n *
               (energy + detail::ScaledLogarithm(energy, y, detail::kPbeGamma * Cube(phi), 1.0));
    }
};

/// PBE correlation with a gradient coefficient that depends on the density as in the
/// revised TPSS functional, Phys. Rev. Lett. 103, 026403 (2009).
/// \ingroup excgrid-vector
struct RevTpssGradientCorrelation {
    static constexpr Form kForm = Form::kTotal; ///< The form.
    static constexpr Level kLevel = Level::kGradient; ///< What it reads.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const RevTpssGradientCorrelation&,
                                     const RevTpssGradientCorrelation&) = default;

    /// \param point The point.
    /// \returns The correlation energy per electron.
    template <class Point>
    static EXCGRID_VECTOR_INLINE auto PerElectron(const Point& point) noexcept {
        const auto energy = detail::UniformGasEnergy<detail::PbeDigits>(point);
        const auto rs = detail::WignerSeitz(point.n);
        const auto phi = detail::PhiOf(point);
        const auto ratio =
            (0.06672455060314922 / detail::kPbeGamma) * ((1.0 + 0.1 * rs) / (1.0 + 0.1778 * rs));
        const auto y = ratio * detail::ReducedGradientSquare(point, phi);
        return energy + detail::ScaledLogarithm(energy, y, detail::kPbeGamma * Cube(phi), 1.0);
    }

    /// \param point The point.
    /// \returns The energy density.
    template <class Point> EXCGRID_VECTOR_INLINE auto Total(const Point& point) const noexcept {
        return point.n * PerElectron(point);
    }
};

/// The localised PBE correlation of Constantin, Fabiano and Della Sala, Phys. Rev. B 86,
/// 035130 (2012).
/// \ingroup excgrid-vector
struct LocalizedPbeCorrelation {
    static constexpr Form kForm = Form::kTotal; ///< The form.
    static constexpr Level kLevel = Level::kGradient; ///< What it reads.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const LocalizedPbeCorrelation&,
                                     const LocalizedPbeCorrelation&) = default;

    /// \param point The point.
    /// \returns The correlation energy per electron.
    template <class Point>
    static EXCGRID_VECTOR_INLINE auto PerElectron(const Point& point) noexcept {
        const auto energy = detail::UniformGasEnergy<detail::PbeDigits>(point);
        const auto phi = detail::PhiOf(point);
        const auto t2 = detail::ReducedGradientSquare(point, phi);
        const auto beta = 0.0375 - 0.08 * (t2 * Expm1(-Square(detail::WignerSeitz(point.n))));
        return energy + detail::ScaledLogarithm(energy,
                                                (1.0 / detail::kPbeGamma) * (beta * t2),
                                                detail::kPbeGamma * Cube(phi),
                                                1.0);
    }

    /// \param point The point.
    /// \returns The energy density.
    template <class Point> EXCGRID_VECTOR_INLINE auto Total(const Point& point) const noexcept {
        return point.n * PerElectron(point);
    }
};

/// PBE correlation whose gradient term is reduced where the density is polarised.
/// \tparam kForm2 False: phi^(alpha t^3), Constantin, Fabiano and Della Sala, Phys. Rev. B
/// 84, 233103 (2011). True: exp(-alpha v^3 |z|^4.5), Phys. Rev. B 88, 125112 (2013).
/// \ingroup excgrid-vector
template <bool kForm2> struct SpinDampedPbeCorrelation {
    static constexpr Form kForm = Form::kTotal; ///< The form.
    static constexpr Level kLevel = Level::kGradient; ///< What it reads.
    double beta; ///< The gradient coefficient.
    double alpha; ///< The strength of the reduction.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const SpinDampedPbeCorrelation&,
                                     const SpinDampedPbeCorrelation&) = default;

    /// \param point The point.
    /// \returns The energy density.
    template <class Point> EXCGRID_VECTOR_INLINE auto Total(const Point& point) const noexcept {
        const auto energy = detail::UniformGasEnergy<detail::PbeDigits>(point);
        const auto phi = detail::PhiOf(point);
        const auto t2 = detail::ReducedGradientSquare(point, phi);
        const auto term = detail::ScaledLogarithm(
            energy, (beta / detail::kPbeGamma) * t2, detail::kPbeGamma * Cube(phi), 1.0);

        if constexpr (!Point::kPolarized)
        {
            return point.n * (energy + term);
        } else if constexpr (kForm2)
        {
            return point.n * (energy + term * SpinDecay(point, phi, t2, alpha));
        } else
        {
            const auto t = Sqrt(AtLeast(t2, 1e-24));
            return point.n * (energy + term * Exp(alpha * (t * t2) * Log(phi)));
        }
    }

    /// exp(-alpha v^3 |z|^4.5) with v = t phi (3 / rs)^(1/6).
    template <class Point, class Phi, class T2>
    static EXCGRID_VECTOR_INLINE auto SpinDecay(const Point& point,
                                                const Phi& phi,
                                                const T2& t2,
                                                double alpha) noexcept {
        const auto t = Sqrt(AtLeast(t2, 1e-24));
        const auto z2 = AtLeast(Square(0.5 * (point.up - point.down)), 1e-24);
        const auto density = Sqrt(3.0 * Reciprocal(detail::WignerSeitz(point.n)));
        return Exp(-alpha * (t * t2 * Cube(phi) * density * Power(z2, 2.25)));
    }
};

/// Correlation of Armiento and Mattsson, Phys. Rev. B 72, 085108 (2005).
/// \ingroup excgrid-vector
struct ArmientoMattssonCorrelation {
    static constexpr Form kForm = Form::kSpin; ///< The form.
    static constexpr Level kLevel = Level::kGradient; ///< What it reads.
    double alpha = 2.804; ///< The coefficient of the interpolation.
    double gamma = 0.8098; ///< The factor at a surface.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const ArmientoMattssonCorrelation&,
                                     const ArmientoMattssonCorrelation&) = default;

    /// \param point The point.
    /// \returns The energy density.
    template <class Point> EXCGRID_VECTOR_INLINE auto Spin(const Point& point) const noexcept {
        const auto energy = detail::OfTotal(point, [](const auto& total) noexcept {
            return detail::UniformGasEnergy<detail::PbeDigits>(total);
        });
        const auto part = [&](const auto& rho, const auto& sigma) noexcept {
            const auto u =
                (alpha / detail::kSpinGradient) * (sigma / Square(detail::FourThirds(rho)));
            return rho * ((1.0 + gamma * u) / (1.0 + u));
        };

        if constexpr (Point::kPolarized)
        {
            return energy * (part(point.rhoA, point.sigmaAa) + part(point.rhoB, point.sigmaBb));
        } else
        {
            return energy * (2.0 * part(point.rhoA, point.sigmaAa));
        }
    }
};

/// Correlation of the form of Lee, Yang and Parr with free parameters.
/// \ingroup excgrid-vector
struct GeneralLypCorrelation {
    static constexpr Form kForm = Form::kSpin; ///< The form.
    static constexpr Level kLevel = Level::kGradient; ///< What it reads.
    double a = 0.04918; ///< a.
    double b = 0.132; ///< b.
    double c = 0.2533; ///< c.
    double d = 0.349; ///< d.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const GeneralLypCorrelation&,
                                     const GeneralLypCorrelation&) = default;

    /// \param point The point.
    /// \returns The energy density.
    template <class Point> EXCGRID_VECTOR_INLINE auto Spin(const Point& point) const noexcept {
        return detail::LypEnergy(point, a, b, c, d);
    }
};

/// The enhancement factor of the uniform electron gas, which is one.
/// \ingroup excgrid-vector
struct UniformFactor {
    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const UniformFactor&, const UniformFactor&) = default;

    /// \param s2 The squared reduced gradient.
    /// \returns One, with the variables of s2.
    template <class T> EXCGRID_VECTOR_INLINE auto operator()(const T& s2) const noexcept {
        return 1.0 + 0.0 * s2;
    }
};

/// The one-parameter progressive correlation of Tsuneda, Suzumura and Hirao, J. Chem.
/// Phys. 110, 10664 (1999), for an exchange functional with an enhancement factor.
/// \tparam Factor The type of the enhancement factor of the exchange functional.
/// \ingroup excgrid-vector
template <class Factor> struct ProgressiveCorrelation {
    static constexpr Form kForm = Form::kSpin; ///< The form.
    static constexpr Level kLevel = Level::kGradient; ///< What it reads.
    double q; ///< The parameter.
    Factor factor{}; ///< The enhancement factor.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const ProgressiveCorrelation&,
                                     const ProgressiveCorrelation&) = default;

    /// \param point The point.
    /// \returns The energy density.
    template <class Point> EXCGRID_VECTOR_INLINE auto Spin(const Point& point) const noexcept {
        const auto part = [&](const auto& rho, const auto& sigma) noexcept {
            const auto s2 =
                (1.0 / detail::kSpinGradient) * (sigma / Square(detail::FourThirds(rho)));
            return (2.0 * detail::kSpinExchange) * (Cbrt(rho) * factor(s2));
        };
        const auto a = part(point.rhoA, point.sigmaAa);
        const auto inverse = [&]() noexcept {
            if constexpr (Point::kPolarized)
            {
                const auto b = part(point.rhoB, point.sigmaBb);
                return (1.0 / q) * ((a + b) / (a * b)); // 1 / beta
            } else
            {
                return (2.0 / q) * Reciprocal(a);
            }
        }();
        // (1.5214 beta + 0.5764) / (beta^4 + 1.1284 beta^3 + 0.3183 beta^2).
        return -((point.rhoA * point.rhoB) *
                 (Square(inverse) * inverse *
                  ((1.5214 + 0.5764 * inverse) / (1.0 + inverse * (1.1284 + 0.3183 * inverse)))));
    }
};

/// The correlation of Handy and Cohen, Mol. Phys. 99, 607 (2001): PW91 with different
/// weights for equal and opposite spins.
/// \ingroup excgrid-vector
struct OptcCorrelation {
    static constexpr Form kForm = Form::kSpin; ///< The form.
    static constexpr Level kLevel = Level::kGradient; ///< What it reads.
    double c1 = 1.1015; ///< The weight for opposite spins.
    double c2 = 0.6625; ///< The weight for equal spins.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const OptcCorrelation&, const OptcCorrelation&) = default;

    /// \param point The point.
    /// \returns The energy density.
    template <class Point> EXCGRID_VECTOR_INLINE auto Spin(const Point& point) const noexcept {
        const auto all = detail::OfTotal(
            point, [](const auto& total) noexcept { return Pw91Correlation{}.Total(total); });
        const auto a = OneSpin(point.rhoA, point.sigmaAa);

        if constexpr (Point::kPolarized)
        {
            return c1 * all + (c2 - c1) * (a + OneSpin(point.rhoB, point.sigmaBb));
        } else
        {
            return c1 * all + (2.0 * (c2 - c1)) * a;
        }
    }

private:
    template <class R, class S>
    static EXCGRID_VECTOR_INLINE auto OneSpin(const R& rho, const S& sigma) noexcept {
        constexpr int kOrder = R::kHighestOrder;
        const auto two = Constant<kOrder>(typename R::Pack(2.0));
        const auto zero = Constant<kOrder>(typename R::Pack(1e-30));
        const TotalPoint<true,
                         R,
                         std::remove_cv_t<decltype(two)>,
                         std::remove_cv_t<decltype(zero)>,
                         S,
                         std::remove_cv_t<decltype(zero)>>
            total{rho, two, zero, sigma, zero};
        return Pw91Correlation{}.Total(total);
    }
};

/// Correlation of Wilson and Levy, Phys. Rev. B 41, 12930 (1990).
/// \ingroup excgrid-vector
struct WilsonLevyCorrelation {
    static constexpr Form kForm = Form::kSpin; ///< The form.
    static constexpr Level kLevel = Level::kGradient; ///< What it reads.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const WilsonLevyCorrelation&,
                                     const WilsonLevyCorrelation&) = default;

    /// \param point The point.
    /// \returns The energy density.
    template <class Point> EXCGRID_VECTOR_INLINE auto Spin(const Point& point) const noexcept {
        const auto n = point.rhoA + point.rhoB;
        const auto reduced = [](const auto& rho, const auto& sigma) noexcept {
            return Sqrt(AtLeast(sigma / Square(detail::FourThirds(rho)), 1e-24));
        };
        const auto a = reduced(point.rhoA, point.sigmaAa);

        if constexpr (Point::kPolarized)
        {
            const auto gamma = AtLeast(point.sigmaAa + 2.0 * point.sigmaAb + point.sigmaBb, 0.0);
            const auto spins = Sqrt(point.rhoA * point.rhoB); // n sqrt(1 - z^2) / 2
            return 2.0 * (spins * ((-0.74860 + 0.06001 * reduced(n, gamma)) /
                                   (3.60073 + 0.9 * (a + reduced(point.rhoB, point.sigmaBb)) +
                                    detail::WignerSeitz(n))));
        } else
        {
            return n * ((-0.74860 + 0.06001 * reduced(n, 4.0 * point.sigmaAa)) /
                        (3.60073 + 1.8 * a + detail::WignerSeitz(n)));
        }
    }
};

/// Correlation of Wilson and Ivanov, Int. J. Quantum Chem. 69, 523 (1998).
/// \ingroup excgrid-vector
struct WilsonIvanovCorrelation {
    static constexpr Form kForm = Form::kTotal; ///< The form.
    static constexpr Level kLevel = Level::kGradient; ///< What it reads.
    double a; ///< The constant of the numerator.
    double b; ///< The gradient coefficient of the numerator.
    double c; ///< The constant of the denominator.
    double d; ///< The gradient coefficient of the denominator.
    double k; ///< The factor in the exponential.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const WilsonIvanovCorrelation&,
                                     const WilsonIvanovCorrelation&) = default;

    /// \param point The point.
    /// \returns The energy density.
    template <class Point> EXCGRID_VECTOR_INLINE auto Total(const Point& point) const noexcept {
        const auto x2 = AtLeast(point.gamma / Square(detail::FourThirds(point.n)), 1e-24);
        const auto rs = detail::WignerSeitz(point.n);
        return point.n * ((a + b * (x2 * Exp(-k * x2))) /
                          (c + rs * (1.0 + (d / detail::kWignerSeitz) * Power(x2, 1.75))));
    }
};

/// Correlation of Tognetti, Cortona and Adamo, J. Chem. Phys. 128, 034101 (2008).
/// \ingroup excgrid-vector
struct TognettiCorrelation {
    static constexpr Form kForm = Form::kTotal; ///< The form.
    static constexpr Level kLevel = Level::kGradient; ///< What it reads.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const TognettiCorrelation&,
                                     const TognettiCorrelation&) = default;

    /// \param point The point.
    /// \returns The energy density.
    template <class Point> EXCGRID_VECTOR_INLINE auto Total(const Point& point) const noexcept {
        const auto s2 = (1.0 / (4.0 * detail::kFermi * detail::kFermi)) *
                        (point.gamma / Square(detail::FourThirds(point.n)));
        return point.n * (RagotCortonaCorrelation::PerElectron(point) /
                          (1.0 + 1.43 * Power(AtLeast(s2, 1e-24), 1.15)));
    }
};

/// Correlation of Chachiyo and Chachiyo, Comput. Theor. Chem. 1172, 112669 (2020).
/// \ingroup excgrid-vector
struct ChachiyoGradientCorrelation {
    static constexpr Form kForm = Form::kTotal; ///< The form.
    static constexpr Level kLevel = Level::kGradient; ///< What it reads.
    double h = 0.06672632; ///< The gradient coefficient.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const ChachiyoGradientCorrelation&,
                                     const ChachiyoGradientCorrelation&) = default;

    /// \param point The point.
    /// \returns The energy density.
    template <class Point> EXCGRID_VECTOR_INLINE auto Total(const Point& point) const noexcept {
        const auto energy = ChachiyoCorrelation<true>{}.PerElectron(point);
        const auto one = Constant<std::remove_cvref_t<decltype(point.n)>::kHighestOrder>(
            typename std::remove_cvref_t<decltype(point.n)>::Pack(1.0));
        const auto t2 = detail::ReducedGradientSquare(point, one);
        return point.n * (energy * Exp(h * (Log1p(t2) / energy)));
    }
};

/// Correlation of Margraf, Kunkel and Reuter, J. Chem. Phys. 150, 244116 (2019).
/// \ingroup excgrid-vector
struct MargrafCorrelation {
    static constexpr Form kForm = Form::kTotal; ///< The form.
    static constexpr Level kLevel = Level::kGradient; ///< What it reads.
    double c1 = -0.0468; ///< The factor.
    double c2 = 0.023; ///< The coefficient of n^(-1/3).
    double c3 = 0.544; ///< The size of the gradient term.
    double c4 = 23.401; ///< Its steepness.
    double c5 = 0.479; ///< The reduced gradient at half of the gradient term.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const MargrafCorrelation&,
                                     const MargrafCorrelation&) = default;

    /// \param point The point.
    /// \returns The energy density.
    template <class Point> EXCGRID_VECTOR_INLINE auto Total(const Point& point) const noexcept {
        const auto s = Sqrt(AtLeast((1.0 / (4.0 * detail::kFermi * detail::kFermi)) *
                                        (point.gamma / Square(detail::FourThirds(point.n))),
                                    1e-24));
        return c1 * (point.n / (1.0 + (c2 / detail::kWignerSeitz) * detail::WignerSeitz(point.n)) *
                     (1.0 - c3 * Reciprocal(1.0 + Exp(-c4 * (s - c5)))));
    }
};

/// The correlation of the SOGGA11 functionals, Peverati, Zhao and Truhlar, J. Phys. Chem.
/// Lett. 2, 1991 (2011).
/// \ingroup excgrid-vector
struct Sogga11Correlation {
    static constexpr Form kForm = Form::kTotal; ///< The form.
    static constexpr Level kLevel = Level::kGradient; ///< What it reads.
    double a[6]; ///< The coefficients of the powers of 1 - 1 / (1 + y).
    double b[6]; ///< The coefficients of the powers of 1 - exp(-y).

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const Sogga11Correlation&,
                                     const Sogga11Correlation&) = default;

    /// \param point The point.
    /// \returns The energy density.
    template <class Point> EXCGRID_VECTOR_INLINE auto Total(const Point& point) const noexcept {
        constexpr double kBeta = 16.0 * detail::kFermi / detail::kPi * 0.004235;
        const auto energy = detail::UniformGasEnergy<detail::PbeDigits>(point);
        const auto phi = detail::PhiOf(point);
        const auto y = -kBeta * (Cube(phi) * detail::ReducedGradientSquare(point, phi) / energy);
        return point.n *
               (energy * (detail::Horner(a, y / (1.0 + y)) + detail::Horner(b, -Expm1(-y))));
    }
};

} // namespace EXCGRID_VECTOR_ABI
} // namespace excgrid::vector
