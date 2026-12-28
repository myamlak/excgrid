#pragma once

/// \file
/// Functionals of the density alone: further forms of the exchange and correlation of the
/// uniform electron gas.

#include "excgrid/vector/functionals.hpp"

namespace excgrid::vector {
inline namespace EXCGRID_VECTOR_ABI {

namespace detail {

/// unpolarized + f(z) (polarized - unpolarized), without a call for a density without
/// polarisation.
template <class Point, class U, class PolarizedPart>
EXCGRID_VECTOR_INLINE auto Interpolate(const Point& point,
                                       const U& unpolarized,
                                       const PolarizedPart& polarized) noexcept {
    if constexpr (Point::kPolarized)
    {
        return unpolarized + (polarized() - unpolarized) * Interpolation(point.up, point.down);
    } else
    {
        return unpolarized;
    }
}

/// 1 - z^2, or the constant 1.
template <class Point> EXCGRID_VECTOR_INLINE auto OppositeSpins(const Point& point) noexcept {
    return point.up * point.down;
}

} // namespace detail

/// Exchange of the relativistic uniform electron gas, MacDonald and Vosko, J. Phys. C 12,
/// 2977 (1979).
/// \ingroup excgrid-vector
struct RelativisticSlaterExchange {
    static constexpr Form kForm = Form::kTotal; ///< The form.
    static constexpr Level kLevel = Level::kDensity; ///< What it reads.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const RelativisticSlaterExchange&,
                                     const RelativisticSlaterExchange&) = default;

    /// \param point The point.
    /// \returns The energy density.
    template <class Point> EXCGRID_VECTOR_INLINE auto Total(const Point& point) const noexcept {
        // The Fermi momentum divided by the speed of light.
        constexpr double kLight = 137.0359996287515;
        const auto beta = (detail::kFermi / kLight) * Cbrt(point.n);
        const auto beta2 = Square(beta);
        const auto difference = (Sqrt(1.0 + beta2) - detail::ArsinhRatioOf(beta2)) / beta;
        const auto spins = [&]() noexcept {
            if constexpr (Point::kPolarized)
            {
                return 0.5 * (detail::FourThirds(point.up) + detail::FourThirds(point.down));
            } else
            {
                return point.up;
            }
        }();
        constexpr double kExchange = detail::kSpinExchange / detail::kCbrt2;
        return -kExchange *
               (detail::FourThirds(point.n) * spins * (1.0 - 1.5 * Square(difference)));
    }
};

/// An exchange energy proportional to a power of the density, Finzel and Baranov, Int. J.
/// Quantum Chem. 117, 40 (2017).
/// \ingroup excgrid-vector
struct PowerExchange {
    static constexpr Form kForm = Form::kExchange; ///< The form.
    static constexpr Level kLevel = Level::kDensity; ///< What it reads.
    double a = 1.67; ///< The factor of the potential.
    double b = 0.3; ///< The power of the density in the potential.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const PowerExchange&, const PowerExchange&) = default;

    /// \param rho The density of one spin.
    /// \returns The energy density of this spin.
    template <class R, class S, class K>
    EXCGRID_VECTOR_INLINE auto Channel(const R& rho,
                                       const S& /*sigma*/,
                                       const K& /*tau*/) const noexcept {
        return (-0.5 * a / (b + 1.0)) * Power(2.0 * rho, b + 1.0);
    }
};

/// Correlation of the form of Wigner, a (1 - z^2) / (b + rs), Trans. Faraday Soc. 34, 678
/// (1938).
/// \ingroup excgrid-vector
struct WignerCorrelation {
    static constexpr Form kForm = Form::kTotal; ///< The form.
    static constexpr Level kLevel = Level::kDensity; ///< What it reads.
    double a = -0.44; ///< The numerator.
    double b = 7.8; ///< The addend of the denominator.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const WignerCorrelation&, const WignerCorrelation&) = default;

    /// \param point The point.
    /// \returns The energy density.
    template <class Point> EXCGRID_VECTOR_INLINE auto Total(const Point& point) const noexcept {
        return a * (point.n * detail::OppositeSpins(point) / (b + detail::WignerSeitz(point.n)));
    }
};

/// Correlation in the random phase approximation at high density, Gell-Mann and Brueckner,
/// Phys. Rev. 106, 364 (1957).
/// \ingroup excgrid-vector
struct RpaCorrelation {
    static constexpr Form kForm = Form::kTotal; ///< The form.
    static constexpr Level kLevel = Level::kDensity; ///< What it reads.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const RpaCorrelation&, const RpaCorrelation&) = default;

    /// \param point The point.
    /// \returns The energy density.
    template <class Point> EXCGRID_VECTOR_INLINE auto Total(const Point& point) const noexcept {
        const auto rs = detail::WignerSeitz(point.n);
        return point.n * ((0.0311 + 0.009 * rs) * Log(rs) - (0.048 + 0.018 * rs));
    }
};

/// Correlation of the form of Hedin and Lundqvist, J. Phys. C 4, 2064 (1971).
/// \ingroup excgrid-vector
struct HedinLundqvistCorrelation {
    static constexpr Form kForm = Form::kTotal; ///< The form.
    static constexpr Level kLevel = Level::kDensity; ///< What it reads.
    double radii[2] = {21.0, 21.0}; ///< The radii, without and with full polarisation.
    double factors[2] = {0.0225, 0.0225}; ///< The factors.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const HedinLundqvistCorrelation&,
                                     const HedinLundqvistCorrelation&) = default;

    /// \param point The point.
    /// \returns The energy density.
    template <class Point> EXCGRID_VECTOR_INLINE auto Total(const Point& point) const noexcept {
        const auto rs = detail::WignerSeitz(point.n);
        const auto part = [&](int i) noexcept {
            const auto x = (1.0 / radii[i]) * rs;
            const auto x2 = Square(x);
            return -factors[i] * ((1.0 + x * x2) * Log1p(Reciprocal(x)) + 0.5 * x - x2 - 1.0 / 3.0);
        };
        return point.n * detail::Interpolate(point, part(0), [&]() noexcept { return part(1); });
    }
};

/// Correlation of Gombas, Pseudopotentiale (Springer, 1967).
/// \ingroup excgrid-vector
struct GombasCorrelation {
    static constexpr Form kForm = Form::kTotal; ///< The form.
    static constexpr Level kLevel = Level::kDensity; ///< What it reads.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const GombasCorrelation&, const GombasCorrelation&) = default;

    /// \param point The point.
    /// \returns The energy density.
    template <class Point> EXCGRID_VECTOR_INLINE auto Total(const Point& point) const noexcept {
        const auto root = Cbrt(point.n);
        return point.n * (-0.0357 * (root / (0.0562 + root)) - 0.0311 * Log1p(2.39 * root));
    }
};

/// Correlation of the form of Perdew and Zunger, Phys. Rev. B 23, 5048 (1981). Every
/// parameter has a value without and one with full polarisation.
/// \ingroup excgrid-vector
struct PerdewZungerCorrelation {
    static constexpr Form kForm = Form::kTotal; ///< The form.
    static constexpr Level kLevel = Level::kDensity; ///< What it reads.
    double gamma[2] = {-0.1423, -0.0843}; ///< The factor for rs >= 1.
    double beta1[2] = {1.0529, 1.3981}; ///< The coefficient of rs^(1/2).
    double beta2[2] = {0.3334, 0.2611}; ///< The coefficient of rs.
    double a[2] = {0.0311, 0.01555}; ///< The coefficient of ln rs for rs < 1.
    double b[2] = {-0.048, -0.0269}; ///< The constant.
    double c[2] = {0.0020, 0.0007}; ///< The coefficient of rs ln rs.
    double d[2] = {-0.0116, -0.0048}; ///< The coefficient of rs.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const PerdewZungerCorrelation&,
                                     const PerdewZungerCorrelation&) = default;

    /// \param point The point.
    /// \returns The energy density.
    template <class Point> EXCGRID_VECTOR_INLINE auto Total(const Point& point) const noexcept {
        using T = typename std::remove_cvref_t<decltype(point.n)>::Pack;
        const auto rs = detail::WignerSeitz(point.n);
        const auto rootRs = Sqrt(rs);
        const auto logRs = Log(rs);
        const auto part = [&](int i) noexcept {
            return Select(rs.Value() < T(1.0),
                          (a[i] + c[i] * rs) * logRs + (b[i] + d[i] * rs),
                          gamma[i] * Reciprocal(1.0 + beta1[i] * rootRs + beta2[i] * rs));
        };
        return point.n * detail::Interpolate(point, part(0), [&]() noexcept { return part(1); });
    }
};

/// Correlation of the form of Perdew and Wang, Phys. Rev. B 45, 13244 (1992), with free
/// parameters and p = 1.
/// \ingroup excgrid-vector
struct PerdewWangCorrelation {
    static constexpr Form kForm = Form::kTotal; ///< The form.
    static constexpr Level kLevel = Level::kDensity; ///< What it reads.
    detail::UniformGasFit unpolarized; ///< Without polarisation.
    detail::UniformGasFit polarized; ///< With full polarisation.
    detail::UniformGasFit stiffness; ///< The spin stiffness, with the opposite sign.
    double curvature = detail::kInterpolationCurvature; ///< The second derivative f''(0).

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const PerdewWangCorrelation&,
                                     const PerdewWangCorrelation&) = default;

    /// \param point The point.
    /// \returns The energy density.
    template <class Point> EXCGRID_VECTOR_INLINE auto Total(const Point& point) const noexcept {
        const auto rs = detail::WignerSeitz(point.n);
        const auto rootRs = Sqrt(rs);
        const auto closed = detail::UniformGas(unpolarized, rs, rootRs);

        if constexpr (Point::kPolarized)
        {
            return point.n * detail::JoinSpins(closed,
                                               detail::UniformGas(polarized, rs, rootRs),
                                               (detail::kInterpolationCurvature / curvature) *
                                                   detail::UniformGas(stiffness, rs, rootRs),
                                               point.up,
                                               point.down);
        } else
        {
            return point.n * closed;
        }
    }
};

/// The interpolations 1, 2 and 4 of Vosko, Wilk and Nusair, Can. J. Phys. 58, 1200 (1980),
/// between no and full polarisation. They use the Monte Carlo fit for the energy; 2 and 4
/// take the spin stiffness from the random phase approximation. Interpolation 3 is left
/// out: it divides by a difference that is zero at a density of 9e-9.
/// \ingroup excgrid-vector
template <int kNumber>
    requires(kNumber == 1 || kNumber == 2 || kNumber == 4)
struct VwnInterpolation {
    static constexpr Form kForm = Form::kTotal; ///< The form.
    static constexpr Level kLevel = Level::kDensity; ///< What it reads.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const VwnInterpolation&, const VwnInterpolation&) = default;

    /// \param point The point.
    /// \returns The energy density.
    template <class Point> EXCGRID_VECTOR_INLINE auto Total(const Point& point) const noexcept {
        const auto x = detail::VwnRoot(point.n);
        const auto fit = [&](const detail::VwnFit& parameters) noexcept {
            const double q = detail::ConstantRoot(4.0 * parameters.c - parameters.b * parameters.b);
            return detail::Vwn(parameters, q, x);
        };
        constexpr double kA = 0.0310907;
        constexpr double kStiffness = 1.0 / (6.0 * detail::kPi * detail::kPi);
        const auto closed = fit({kA, -0.10498, 3.72744, 12.9352});

        if constexpr (Point::kPolarized)
        {
            const auto difference = fit({0.5 * kA, -0.325, 7.06042, 18.0578}) - closed;
            const auto f = detail::Interpolation(point.up, point.down);

            if constexpr (kNumber == 1)
            {
                return point.n * (closed + difference * f);
            } else
            {
                const auto z4 = detail::Fourth(0.5 * (point.up - point.down));
                const auto rpaClosed = fit({kA, -0.409286, 13.0720, 42.7198});
                const auto rpaDifference = fit({0.5 * kA, -0.743294, 20.1231, 101.578}) - rpaClosed;
                const auto rpaStiffness = (1.0 / detail::kInterpolationCurvature) *
                                          fit({kStiffness, -0.228344, 1.06835, 11.4813});

                if constexpr (kNumber == 2)
                {
                    return point.n * (closed - rpaStiffness * (f * (1.0 - z4)) +
                                      (difference - rpaDifference) * f + rpaDifference * (f * z4));
                } else
                {
                    return point.n *
                           (closed - rpaStiffness * (f * (1.0 - z4)) + difference * (f * z4));
                }
            }
        } else
        {
            return point.n * closed;
        }
    }
};

/// Correlation of Ragot and Cortona, J. Chem. Phys. 121, 7671 (2004).
/// \ingroup excgrid-vector
struct RagotCortonaCorrelation {
    static constexpr Form kForm = Form::kTotal; ///< The form.
    static constexpr Level kLevel = Level::kDensity; ///< What it reads.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const RagotCortonaCorrelation&,
                                     const RagotCortonaCorrelation&) = default;

    /// \param point The point.
    /// \returns The correlation energy per electron.
    template <class Point>
    static EXCGRID_VECTOR_INLINE auto PerElectron(const Point& point) noexcept {
        const auto rs = detail::WignerSeitz(point.n);
        const auto closed = (0.897889 - 0.655868 * Atan(4.88827 + 3.177037 * rs)) / rs;

        if constexpr (Point::kPolarized)
        {
            return closed * Cube(detail::SpinScaling(point.up, point.down));
        } else
        {
            return closed;
        }
    }

    /// \param point The point.
    /// \returns The energy density.
    template <class Point> EXCGRID_VECTOR_INLINE auto Total(const Point& point) const noexcept {
        return point.n * PerElectron(point);
    }
};

/// Correlation of Chachiyo, J. Chem. Phys. 145, 021101 (2016):
/// a ln(1 + b / rs + c / rs^2), with the parameters of Karasiev, J. Chem. Phys. 145, 157101
/// (2016), as an alternative.
/// \tparam kScaling False: f(z) joins both limits; true: 2 (1 - phi(z)^3) does.
/// \ingroup excgrid-vector
template <bool kScaling> struct ChachiyoCorrelation {
    static constexpr Form kForm = Form::kTotal; ///< The form.
    static constexpr Level kLevel = Level::kDensity; ///< What it reads.
    double a[2] = {-0.01554535, -0.007772675}; ///< The factors.
    double b[2] = {20.4562557, 27.4203609}; ///< The coefficients of 1 / rs.
    double c[2] = {20.4562557, 27.4203609}; ///< The coefficients of 1 / rs^2.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const ChachiyoCorrelation&,
                                     const ChachiyoCorrelation&) = default;

    /// \param point The point.
    /// \returns The correlation energy per electron.
    template <class Point>
    EXCGRID_VECTOR_INLINE auto PerElectron(const Point& point) const noexcept {
        const auto r = Reciprocal(detail::WignerSeitz(point.n));
        const auto part = [&](int i) noexcept { return a[i] * Log1p(r * (b[i] + c[i] * r)); };

        if constexpr (kScaling && Point::kPolarized)
        {
            const auto closed = part(0);
            return closed + (part(1) - closed) *
                                (2.0 - 2.0 * Cube(detail::SpinScaling(point.up, point.down)));
        } else
        {
            return detail::Interpolate(point, part(0), [&]() noexcept { return part(1); });
        }
    }

    /// \param point The point.
    /// \returns The energy density.
    template <class Point> EXCGRID_VECTOR_INLINE auto Total(const Point& point) const noexcept {
        return point.n * PerElectron(point);
    }
};

/// Correlation of Liu and Parr, Phys. Rev. A 53, 2211 (1996), and Phys. Rev. A 55, 1792
/// (1997): a series in n^(-1/3).
/// \ingroup excgrid-vector
struct LiuParrCorrelation {
    static constexpr Form kForm = Form::kTotal; ///< The form.
    static constexpr Level kLevel = Level::kDensity; ///< What it reads.
    double c1; ///< The constant.
    double c2; ///< The coefficient of n^(-1/3).
    double c3; ///< The coefficient of n^(-2/3).

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const LiuParrCorrelation&,
                                     const LiuParrCorrelation&) = default;

    /// \param point The point.
    /// \returns The energy density.
    template <class Point> EXCGRID_VECTOR_INLINE auto Total(const Point& point) const noexcept {
        const auto r = (1.0 / detail::kWignerSeitz) * detail::WignerSeitz(point.n);
        return point.n * (c1 + r * (c2 + c3 * r));
    }
};

/// Exchange and correlation of Goedecker, Teter and Hutter, Phys. Rev. B 54, 1703 (1996).
/// \ingroup excgrid-vector
struct TeterFunctional {
    static constexpr Form kForm = Form::kTotal; ///< The form.
    static constexpr Level kLevel = Level::kDensity; ///< What it reads.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const TeterFunctional&, const TeterFunctional&) = default;

    /// \param point The point.
    /// \returns The energy density.
    template <class Point> EXCGRID_VECTOR_INLINE auto Total(const Point& point) const noexcept {
        const auto rs = detail::WignerSeitz(point.n);
        const auto coefficient = [&](double value, double change) noexcept {
            if constexpr (Point::kPolarized)
            {
                return value + change * detail::Interpolation(point.up, point.down);
            } else
            {
                return (value + 0.0 * change) * point.up;
            }
        };
        const auto a0 = coefficient(0.4581652932831429, 0.119086804055547);
        const auto a1 = coefficient(2.217058676663745, 0.6157402568883345);
        const auto a2 = coefficient(0.7405551735357053, 0.1574201515892867);
        const auto a3 = coefficient(0.01968227878617998, 0.003532336663397157);
        const auto b2 = coefficient(4.504130959426697, 0.2673612973836267);
        const auto b3 = coefficient(1.110667363742916, 0.2052004607777787);
        const auto b4 = coefficient(0.02359291751427506, 0.004200005045691381);
        return -(point.n * ((a0 + rs * (a1 + rs * (a2 + rs * a3))) /
                            (rs * (1.0 + rs * (b2 + rs * (b3 + rs * b4))))));
    }
};

/// Exchange and correlation of Zhao, Levy and Parr, Phys. Rev. A 47, 918 (1993).
/// \ingroup excgrid-vector
struct ZhaoLevyParrFunctional {
    static constexpr Form kForm = Form::kTotal; ///< The form.
    static constexpr Level kLevel = Level::kDensity; ///< What it reads.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const ZhaoLevyParrFunctional&,
                                     const ZhaoLevyParrFunctional&) = default;

    /// \param point The point.
    /// \returns The energy density.
    template <class Point> EXCGRID_VECTOR_INLINE auto Total(const Point& point) const noexcept {
        const auto root = Cbrt(point.n);
        const auto k = 9.47362e-3 * root;
        return -0.93222 * (point.n * (root * (1.0 - k * Log1p(Reciprocal(k)))));
    }
};

} // namespace EXCGRID_VECTOR_ABI
} // namespace excgrid::vector
