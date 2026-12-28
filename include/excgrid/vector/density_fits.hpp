#pragma once

/// \file
/// Functionals with many fitted coefficients: the families of B97, HCTH, M05, M06, M08, M11,
/// MN12 and MN15.
///
/// Correlation is split into the parts of equal and of opposite spins by the method of
/// Stoll, Pavlidou and Preuss, Theor. Chim. Acta 49, 143 (1978).

#include "excgrid/vector/gradient_correlation.hpp"
#include "excgrid/vector/range_separated.hpp"

namespace excgrid::vector {
inline namespace EXCGRID_VECTOR_ABI {

namespace detail {

/// The correlation energy density of the uniform gas of one spin alone.
template <class Digits, class R> EXCGRID_VECTOR_INLINE R OneSpinUniformGas(const R& rho) noexcept {
    const R rs = WignerSeitz(rho);
    return rho * UniformGas(Digits::Polarized(), rs, Sqrt(rs));
}

/// g u / (1 + g u) with the reduced gradient square u of one spin.
template <class R, class S>
EXCGRID_VECTOR_INLINE auto SquareOfReduced(const R& rho, const S& sigma) noexcept {
    return sigma / Square(FourThirds(rho));
}

template <class U> EXCGRID_VECTOR_INLINE U Saturate(double gamma, const U& u) noexcept {
    return gamma * (u / (1.0 + gamma * u));
}

/// The uniform gas correlation split by spins, and the average of a quantity of both.
/// `same(rho, sigma, tau, energy)` gives the energy density of one spin from its part of
/// the uniform gas, `opposite(energy, x2)` that of opposite spins from its part and the
/// mean of x^2 = |grad rho|^2 / rho^(8/3).
template <class Digits, class Point, class Same, class Opposite>
EXCGRID_VECTOR_INLINE auto StollEnergy(const Point& point,
                                       const Same& same,
                                       const Opposite& opposite) noexcept {
    const auto all = OfTotal(point, [](const auto& total) noexcept {
        return total.n * UniformGasEnergy<Digits>(total);
    });
    const auto uniformA = OneSpinUniformGas<Digits>(point.rhoA);
    const auto a = same(point.rhoA, point.sigmaAa, point.tauA, uniformA);
    const auto u = SquareOfReduced(point.rhoA, point.sigmaAa);

    if constexpr (Point::kPolarized)
    {
        const auto uniformB = OneSpinUniformGas<Digits>(point.rhoB);
        return a + same(point.rhoB, point.sigmaBb, point.tauB, uniformB) +
               opposite(all - uniformA - uniformB,
                        0.5 * (u + SquareOfReduced(point.rhoB, point.sigmaBb)));
    } else
    {
        return 2.0 * a + opposite(all - 2.0 * uniformA, u);
    }
}

/// The kinetic energy density of the uniform gas divided by that of a density.
template <class R, class K>
EXCGRID_VECTOR_INLINE auto KineticRatio(const R& rho, const K& tau) noexcept {
    return kSpinKinetic * FiveThirds(rho) / AtLeast(tau, 1e-30);
}

/// w = (t - 1) / (t + 1) with t = tau of the uniform gas / tau.
template <class R, class K>
EXCGRID_VECTOR_INLINE auto KineticFinite(const R& rho, const K& tau) noexcept {
    const auto uniform = kSpinKinetic * FiveThirds(rho);
    return (uniform - tau) / (uniform + tau);
}

} // namespace detail

/// Slater exchange times a series in g x^2 / (1 + g x^2), as in B97, Becke, J. Chem. Phys.
/// 107, 8554 (1997).
/// \ingroup excgrid-vector
struct SeriesFactor {
    double coefficients[5]; ///< The coefficients.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const SeriesFactor&, const SeriesFactor&) = default;

    /// \param s2 The square of the reduced gradient.
    /// \returns The enhancement.
    template <class P> EXCGRID_VECTOR_INLINE auto operator()(const P& s2) const noexcept {
        return detail::Horner(coefficients, detail::Saturate(0.004 * detail::kSpinGradient, s2));
    }
};

/// Exchange of the B97 family.
/// \ingroup excgrid-vector
using SeriesExchange = GradientExchange<SeriesFactor>;

/// Correlation of the B97 family, Becke, J. Chem. Phys. 107, 8554 (1997).
/// \ingroup excgrid-vector
struct SeriesCorrelation {
    static constexpr Form kForm = Form::kSpin; ///< The form.
    static constexpr Level kLevel = Level::kGradient; ///< What it reads.
    double same[5]; ///< The coefficients for equal spins.
    double opposite[5]; ///< The coefficients for opposite spins.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const SeriesCorrelation&, const SeriesCorrelation&) = default;

    /// \param point The point.
    /// \returns The energy density.
    template <class Point> EXCGRID_VECTOR_INLINE auto Spin(const Point& point) const noexcept {
        return detail::StollEnergy<detail::PerdewWangDigits>(
            point,
            [&](const auto& rho,
                const auto& sigma,
                const auto& /*tau*/,
                const auto& uniform) noexcept {
                return uniform *
                       detail::Horner(same,
                                      detail::Saturate(0.2, detail::SquareOfReduced(rho, sigma)));
            },
            [&](const auto& uniform, const auto& x2) noexcept {
                return uniform * detail::Horner(opposite, detail::Saturate(0.006, x2));
            });
    }
};

/// Correlation of the M05 functionals, Zhao, Schultz and Truhlar, J. Chem. Phys. 123, 161103
/// (2005): the B97 form with the factor of Becke for equal spins that vanishes in a density
/// of one electron.
/// \ingroup excgrid-vector
struct SeriesKineticCorrelation {
    static constexpr Form kForm = Form::kSpin; ///< The form.
    static constexpr Level kLevel = Level::kKineticEnergy; ///< What it reads.
    double gammaSame = 0.06; ///< The gradient coefficient for equal spins.
    double gammaOpposite = 0.0031; ///< The gradient coefficient for opposite spins.
    double same[5]; ///< The coefficients for equal spins.
    double opposite[5]; ///< The coefficients for opposite spins.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const SeriesKineticCorrelation&,
                                     const SeriesKineticCorrelation&) = default;

    /// \param point The point.
    /// \returns The energy density.
    template <class Point> EXCGRID_VECTOR_INLINE auto Spin(const Point& point) const noexcept {
        return detail::StollEnergy<detail::PbeDigits>(
            point,
            [&](const auto& rho, const auto& sigma, const auto& tau, const auto& uniform) noexcept {
                const auto share = 1.0 - 0.125 * (sigma / (rho * AtLeast(tau, 1e-30)));
                return uniform * share *
                       detail::Horner(
                           same, detail::Saturate(gammaSame, detail::SquareOfReduced(rho, sigma)));
            },
            [&](const auto& uniform, const auto& x2) noexcept {
                return uniform *
                       detail::Horner(opposite, detail::Saturate(2.0 * gammaOpposite, x2));
            });
    }
};

namespace detail {

/// The function h(x^2, z) of Van Voorhis and Scuseria, J. Chem. Phys. 109, 400 (1998).
template <class X, class Z>
EXCGRID_VECTOR_INLINE auto VoorhisScuseria(const double (&d)[6],
                                           double alpha,
                                           const X& x2,
                                           const Z& z) noexcept {
    const auto r = Reciprocal(1.0 + alpha * (x2 + z));
    return r * (d[0] +
                r * (d[1] * x2 + d[2] * z + r * (d[3] * Square(x2) + z * (d[4] * x2 + d[5] * z))));
}

/// 2 (tau - tau of the uniform gas) / rho^(5/3).
template <class R, class K>
EXCGRID_VECTOR_INLINE auto KineticExcess(const R& rho, const K& tau) noexcept {
    return 2.0 * (tau / FiveThirds(rho)) - 2.0 * kSpinKinetic;
}

} // namespace detail

/// Correlation of Van Voorhis and Scuseria, J. Chem. Phys. 109, 400 (1998).
/// \ingroup excgrid-vector
struct VoorhisScuseriaCorrelation {
    static constexpr Form kForm = Form::kSpin; ///< The form.
    static constexpr Level kLevel = Level::kKineticEnergy; ///< What it reads.
    double alphaSame = 0.00515088; ///< The coefficient for equal spins.
    double alphaOpposite = 0.00304966; ///< The coefficient for opposite spins.
    double same[6]; ///< The coefficients for equal spins.
    double opposite[6]; ///< The coefficients for opposite spins.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const VoorhisScuseriaCorrelation&,
                                     const VoorhisScuseriaCorrelation&) = default;

    /// \param point The point.
    /// \returns The energy density.
    template <class Point> EXCGRID_VECTOR_INLINE auto Spin(const Point& point) const noexcept {
        const auto z = [&]() noexcept {
            const auto a = detail::KineticExcess(point.rhoA, point.tauA);

            if constexpr (Point::kPolarized)
            {
                return a + detail::KineticExcess(point.rhoB, point.tauB);
            } else
            {
                return 2.0 * a;
            }
        }();
        return detail::StollEnergy<detail::PbeDigits>(
            point,
            [&](const auto& rho, const auto& sigma, const auto& tau, const auto& uniform) noexcept {
                const auto share = 1.0 - 0.125 * (sigma / (rho * AtLeast(tau, 1e-30)));
                return uniform * share *
                       detail::VoorhisScuseria(same,
                                               alphaSame,
                                               detail::SquareOfReduced(rho, sigma),
                                               detail::KineticExcess(rho, tau));
            },
            [&](const auto& uniform, const auto& x2) noexcept {
                return uniform * detail::VoorhisScuseria(opposite, alphaOpposite, 2.0 * x2, z);
            });
    }
};

/// The exchange GVT4 of Van Voorhis and Scuseria, J. Chem. Phys. 109, 400 (1998).
/// \ingroup excgrid-vector
struct VoorhisScuseriaExchange {
    static constexpr Form kForm = Form::kExchange; ///< The form.
    static constexpr Level kLevel = Level::kKineticEnergy; ///< What it reads.
    double alpha = 0.00186726; ///< The coefficient of the denominator.
    /// The coefficients.
    double d[6] = {
        -9.800683e-01, -3.556788e-03, 6.250326e-03, -2.354518e-05, -1.282732e-04, 3.574822e-04};

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const VoorhisScuseriaExchange&,
                                     const VoorhisScuseriaExchange&) = default;

    /// \param rho The density of one spin.
    /// \param sigma The square of its gradient.
    /// \param tau Its kinetic energy density.
    /// \returns The energy density of this spin.
    template <class R, class S, class K>
    EXCGRID_VECTOR_INLINE auto Channel(const R& rho, const S& sigma, const K& tau) const noexcept {
        return detail::FourThirds(rho) *
               detail::VoorhisScuseria(
                   d, alpha, detail::SquareOfReduced(rho, sigma), detail::KineticExcess(rho, tau));
    }
};

/// The exchange of the M05 and M06 functionals: PBE exchange times a series in w.
/// \ingroup excgrid-vector
struct KineticSeriesExchange {
    static constexpr Form kForm = Form::kExchange; ///< The form.
    static constexpr Level kLevel = Level::kKineticEnergy; ///< What it reads.
    double coefficients[12]; ///< The coefficients of the powers of w.
    PbeExchange gradient{}; ///< The gradient part.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const KineticSeriesExchange&,
                                     const KineticSeriesExchange&) = default;

    /// \param rho The density of one spin.
    /// \param sigma The square of its gradient.
    /// \param tau Its kinetic energy density.
    /// \returns The energy density of this spin.
    template <class R, class S, class K>
    EXCGRID_VECTOR_INLINE auto Channel(const R& rho, const S& sigma, const K& tau) const noexcept {
        return gradient.Channel(rho, sigma, tau) *
               detail::Horner(coefficients, detail::KineticFinite(rho, tau));
    }
};

/// The exchange of the M08, M11-L and MN12 generation, Zhao and Truhlar, J. Chem. Theory
/// Comput. 4, 1849 (2008): PBE and RPBE exchange, each times a series in w.
/// \ingroup excgrid-vector
struct DoubleSeriesExchange {
    static constexpr Form kForm = Form::kExchange; ///< The form.
    static constexpr Level kLevel = Level::kKineticEnergy; ///< What it reads.
    double a[12]; ///< The coefficients that multiply PBE exchange.
    double b[12]; ///< The coefficients that multiply RPBE exchange.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const DoubleSeriesExchange&,
                                     const DoubleSeriesExchange&) = default;

    /// \param rho The density of one spin.
    /// \param sigma The square of its gradient.
    /// \param tau Its kinetic energy density.
    /// \returns The energy density of this spin.
    template <class R, class S, class K>
    EXCGRID_VECTOR_INLINE auto Channel(const R& rho, const S& sigma, const K& tau) const noexcept {
        const auto w = detail::KineticFinite(rho, tau);
        return PbeExchange{0.804, 0.21951}.Channel(rho, sigma, tau) * detail::Horner(a, w) +
               RpbeExchange{0.552, detail::kExpansion}.Channel(rho, sigma, tau) *
                   detail::Horner(b, w);
    }
};

/// The correlation of the M08, M11, MN12 and MN15 functionals: the uniform gas and the
/// gradient term of PBE, each times a series in w.
/// \ingroup excgrid-vector
struct DoubleSeriesCorrelation {
    static constexpr Form kForm = Form::kTotal; ///< The form.
    static constexpr Level kLevel = Level::kKineticEnergy; ///< What it reads.
    double a[12]; ///< The coefficients that multiply the uniform gas.
    double b[12]; ///< The coefficients that multiply the gradient term.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const DoubleSeriesCorrelation&,
                                     const DoubleSeriesCorrelation&) = default;

    /// \param point The point.
    /// \returns The energy density.
    template <class Point> EXCGRID_VECTOR_INLINE auto Total(const Point& point) const noexcept {
        const auto energy = detail::UniformGasEnergy<detail::PbeDigits>(point);
        const auto phi = detail::PhiOf(point);
        const auto y =
            (0.06672455060314922 / detail::kPbeGamma) * detail::ReducedGradientSquare(point, phi);
        const auto gradient =
            detail::ScaledLogarithm(energy, y, detail::kPbeGamma * Cube(phi), 1.0);
        const auto uniform = (0.3 * detail::kFermi * detail::kFermi) * detail::FiveThirds(point.n);
        const auto w = (uniform - point.tau) / (uniform + point.tau);
        return point.n * (energy * detail::Horner(a, w) + gradient * detail::Horner(b, w));
    }
};

/// The nonseparable exchange of MN12, Peverati and Truhlar, Phys. Chem. Chem. Phys. 14,
/// 13171 (2012), and MN15: Slater exchange times a triple series in the density, x^2 and w.
/// \ingroup excgrid-vector
struct TripleSeriesExchange {
    static constexpr Form kForm = Form::kExchange; ///< The form.
    static constexpr Level kLevel = Level::kKineticEnergy; ///< What it reads.
    /// The coefficients c(i, j, k) with i + j <= 3, i the power of the density part, j that
    /// of the gradient part and k < 6 - i - j that of w, in this order.
    double coefficients[40];

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const TripleSeriesExchange&,
                                     const TripleSeriesExchange&) = default;

    /// \param rho The density of one spin.
    /// \param sigma The square of its gradient.
    /// \param tau Its kinetic energy density.
    /// \returns The energy density of this spin.
    template <class R, class S, class K>
    EXCGRID_VECTOR_INLINE auto Channel(const R& rho, const S& sigma, const K& tau) const noexcept {
        const auto w = detail::KineticFinite(rho, tau);
        const auto u = detail::Saturate(0.004, detail::SquareOfReduced(rho, sigma));
        const auto v = detail::Saturate(2.5, Cbrt(rho));
        const auto part = [&](const double* c, int count) noexcept {
            auto sum = c[count - 1] + 0.0 * w;

            for (int k = count - 2; k >= 0; --k)
            {
                sum = c[k] + w * sum;
            }

            return sum;
        };
        const double* const c = coefficients;
        // One power of v: highest powers of w without u, one less with each power of u.
        const auto row = [&](const double* first, int highest) noexcept {
            const double* last = first + (highest * (highest + 1)) / 2 - 6;
            auto sum = part(last, 3) + 0.0 * u;

            for (int count = 4; count <= highest; ++count)
            {
                last -= count;
                sum = part(last, count) + u * sum;
            }

            return sum;
        };
        const auto series =
            row(c, 6) + v * (row(c + 18, 5) + v * (row(c + 30, 4) + v * part(c + 37, 3)));
        return -detail::kSpinExchange * (detail::FourThirds(rho) * series);
    }
};

/// The local parts of the exchange of tau-HCTH, Boese and Handy, J. Chem. Phys. 116, 9559
/// (2002), and BMK, Boese and Martin, J. Chem. Phys. 121, 3405 (2004).
/// \ingroup excgrid-vector
struct BoeseExchange {
    static constexpr Form kForm = Form::kExchange; ///< The form.
    static constexpr Level kLevel = Level::kKineticEnergy; ///< What it reads.
    double local[4]; ///< The coefficients without the kinetic energy density.
    double kinetic[4]; ///< The coefficients of the series times w - 2 w^3 + w^5.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const BoeseExchange&, const BoeseExchange&) = default;

    /// \param rho The density of one spin.
    /// \param sigma The square of its gradient.
    /// \param tau Its kinetic energy density.
    /// \returns The energy density of this spin.
    template <class R, class S, class K>
    EXCGRID_VECTOR_INLINE auto Channel(const R& rho, const S& sigma, const K& tau) const noexcept {
        const auto u = detail::Saturate(0.004, detail::SquareOfReduced(rho, sigma));
        const auto w = detail::KineticFinite(rho, tau);
        return -detail::kSpinExchange *
               (detail::FourThirds(rho) *
                (detail::Horner(local, u) +
                 detail::Horner(kinetic, u) * (w * Square(1.0 - Square(w)))));
    }
};

/// The exchange of M11-L, Peverati and Truhlar, J. Phys. Chem. Lett. 3, 117 (2012): one
/// form at short and another one at long range.
/// \ingroup excgrid-vector
struct DualRangeExchange {
    static constexpr Form kForm = Form::kExchange; ///< The form.
    static constexpr Level kLevel = Level::kKineticEnergy; ///< What it reads.
    double omega = 0.25; ///< The range parameter in 1/Bohr.
    DoubleSeriesExchange shortRange; ///< The form at short range.
    DoubleSeriesExchange longRange; ///< The form at long range.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const DualRangeExchange&, const DualRangeExchange&) = default;

    /// \param rho The density of one spin.
    /// \param sigma The square of its gradient.
    /// \param tau Its kinetic energy density.
    /// \returns The energy density of this spin.
    template <class R, class S, class K>
    EXCGRID_VECTOR_INLINE auto Channel(const R& rho, const S& sigma, const K& tau) const noexcept {
        const auto share = ShortRangeExchange<DoubleSeriesExchange, false>::Share(
            (0.5 * omega / detail::kSpinFermi) * Reciprocal(Cbrt(rho)));
        return share * shortRange.Channel(rho, sigma, tau) +
               (1.0 - share) * longRange.Channel(rho, sigma, tau);
    }
};

/// The powers of w and u in the terms of B97M-V, Mardirossian and Head-Gordon, J. Chem.
/// Phys. 142, 074111 (2015).
/// \ingroup excgrid-vector
struct B97mTerms {
    static constexpr int kExchange[5][2] = {{0, 0}, {0, 1}, {0, 2}, {1, 0}, {1, 1}}; ///< Exchange.
    static constexpr int kSame[5][2] = {{0, 0}, {0, 2}, {1, 0}, {3, 2}, {4, 2}}; ///< Equal spins.
    /// Opposite spins.
    static constexpr int kOpposite[5][2] = {{0, 0}, {0, 1}, {0, 3}, {1, 0}, {3, 2}};
};

/// The powers of w and u in the terms of omega-B97M-V, Mardirossian and Head-Gordon, J.
/// Chem. Phys. 144, 214110 (2016).
/// \ingroup excgrid-vector
struct Wb97mTerms {
    static constexpr int kExchange[3][2] = {{0, 0}, {0, 1}, {1, 0}}; ///< Exchange.
    static constexpr int kSame[5][2] = {{0, 0}, {0, 4}, {1, 0}, {2, 0}, {4, 3}}; ///< Equal spins.
    /// Opposite spins.
    static constexpr int kOpposite[6][2] = {{0, 0}, {1, 0}, {2, 0}, {2, 1}, {6, 0}, {6, 1}};
};

namespace detail {

/// u^k for a constant k.
template <int kPower, class U> EXCGRID_VECTOR_INLINE auto IntegerPower(const U& u) noexcept {
    if constexpr (kPower == 1)
    {
        return u;
    } else if constexpr (kPower == 2)
    {
        return Square(u);
    } else if constexpr (kPower == 3)
    {
        return Cube(u);
    } else if constexpr (kPower % 2 == 0)
    {
        return Square(IntegerPower<kPower / 2>(u));
    } else
    {
        return u * Square(IntegerPower<kPower / 2>(u));
    }
}

template <int kFirst, int kSecond, class W, class U>
EXCGRID_VECTOR_INLINE auto Product(double coefficient, const W& w, const U& u) noexcept {
    if constexpr (kFirst == 0 && kSecond == 0)
    {
        return coefficient + 0.0 * w;
    } else if constexpr (kSecond == 0)
    {
        return coefficient * IntegerPower<kFirst>(w);
    } else if constexpr (kFirst == 0)
    {
        return coefficient * IntegerPower<kSecond>(u);
    } else
    {
        return coefficient * (IntegerPower<kFirst>(w) * IntegerPower<kSecond>(u));
    }
}

/// The sum of c w^i u^j over a table of (i, j).
template <const auto& kTerms, std::size_t kIndex = 0, std::size_t kCount, class W, class U>
EXCGRID_VECTOR_INLINE auto SparseSeries(const double (&c)[kCount],
                                        const W& w,
                                        const U& u) noexcept {
    const auto term = Product<kTerms[kIndex][0], kTerms[kIndex][1]>(c[kIndex], w, u);

    if constexpr (kIndex + 1 < kCount)
    {
        return term + SparseSeries<kTerms, kIndex + 1>(c, w, u);
    } else
    {
        return term;
    }
}

} // namespace detail

/// Slater exchange times a sparse series in w and u.
/// \tparam Terms B97mTerms or Wb97mTerms.
/// \ingroup excgrid-vector
template <class Terms> struct SparseSeriesExchange {
    static constexpr Form kForm = Form::kExchange; ///< The form.
    static constexpr Level kLevel = Level::kKineticEnergy; ///< What it reads.
    double coefficients[std::extent_v<decltype(Terms::kExchange)>]; ///< The coefficients.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const SparseSeriesExchange&,
                                     const SparseSeriesExchange&) = default;

    /// \param rho The density of one spin.
    /// \param sigma The square of its gradient.
    /// \param tau Its kinetic energy density.
    /// \returns The energy density of this spin.
    template <class R, class S, class K>
    EXCGRID_VECTOR_INLINE auto Channel(const R& rho, const S& sigma, const K& tau) const noexcept {
        return -detail::kSpinExchange *
               (detail::FourThirds(rho) *
                detail::SparseSeries<Terms::kExchange>(
                    coefficients,
                    detail::KineticFinite(rho, tau),
                    detail::Saturate(0.004, detail::SquareOfReduced(rho, sigma))));
    }
};

/// Correlation with a sparse series in w and u for equal and for opposite spins.
/// \tparam Terms B97mTerms or Wb97mTerms.
/// \ingroup excgrid-vector
template <class Terms> struct SparseSeriesCorrelation {
    static constexpr Form kForm = Form::kSpin; ///< The form.
    static constexpr Level kLevel = Level::kKineticEnergy; ///< What it reads.
    double same[std::extent_v<decltype(Terms::kSame)>]; ///< The coefficients for equal spins.
    /// The coefficients for opposite spins.
    double opposite[std::extent_v<decltype(Terms::kOpposite)>];

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const SparseSeriesCorrelation&,
                                     const SparseSeriesCorrelation&) = default;

    /// \param point The point.
    /// \returns The energy density.
    template <class Point> EXCGRID_VECTOR_INLINE auto Spin(const Point& point) const noexcept {
        const auto mean = [&]() noexcept {
            const auto a = detail::KineticRatio(point.rhoA, point.tauA);

            if constexpr (Point::kPolarized)
            {
                return 0.5 * (a + detail::KineticRatio(point.rhoB, point.tauB));
            } else
            {
                return a;
            }
        }();
        return detail::StollEnergy<detail::PbeDigits>(
            point,
            [&](const auto& rho, const auto& sigma, const auto& tau, const auto& uniform) noexcept {
                return uniform * detail::SparseSeries<Terms::kSame>(
                                     same,
                                     detail::KineticFinite(rho, tau),
                                     detail::Saturate(0.2, detail::SquareOfReduced(rho, sigma)));
            },
            [&](const auto& uniform, const auto& x2) noexcept {
                return uniform *
                       detail::SparseSeries<Terms::kOpposite>(opposite,
                                                              1.0 - 2.0 * Reciprocal(1.0 + mean),
                                                              detail::Saturate(0.006, x2));
            });
    }
};

} // namespace EXCGRID_VECTOR_ABI
} // namespace excgrid::vector
