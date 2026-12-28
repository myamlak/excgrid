#pragma once

/// \file
/// Exchange functionals of the density and its gradient, by their enhancement factors.
///
/// `GradientExchange{factor}` is the functional -K rho^(4/3) F(s^2) of each spin. A
/// factor is a small object with `operator()`: it gets s^2, the square of the reduced
/// gradient |grad n| / (2 (3 pi^2)^(1/3) n^(4/3)) of the spin-unpolarised density with
/// this spin density, and returns F.

#include "excgrid/vector/functionals.hpp"

namespace excgrid::vector {
inline namespace EXCGRID_VECTOR_ABI {

/// Exchange with an enhancement factor of s^2.
/// \tparam Factor The type of the enhancement factor.
/// \ingroup excgrid-vector
template <class Factor> struct GradientExchange {
    static constexpr Form kForm = Form::kExchange; ///< The form.
    static constexpr Level kLevel = Level::kGradient; ///< What it reads.
    Factor factor{}; ///< The enhancement factor.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const GradientExchange&, const GradientExchange&) = default;

    /// \param rho The density of one spin.
    /// \param sigma The square of its gradient.
    /// \returns The energy density of this spin.
    template <class R, class S, class K>
    EXCGRID_VECTOR_INLINE auto Channel(const R& rho,
                                       const S& sigma,
                                       const K& /*tau*/) const noexcept {
        const auto power = detail::FourThirds(rho);
        const auto s2 = (1.0 / (4.0 * detail::kSpinFermiSquare)) * (sigma / Square(power));
        return -detail::kSpinExchange * (power * factor(s2));
    }
};

template <class Factor> GradientExchange(Factor) -> GradientExchange<Factor>;

namespace detail {

/// x^2 / s^2, where x = |grad rho| / rho^(4/3) belongs to one spin.
inline constexpr double kSpinGradient = 4.0 * kSpinFermiSquare;
/// 10/81, the second-order coefficient of the gradient expansion of exchange.
inline constexpr double kExpansion = 10.0 / 81.0;
/// The gradient coefficient of PBE exchange.
inline constexpr double kPbeMu = 0.2195149727645171;

/// s from s^2; the derivatives by s^2 are infinite at zero, hence the limit.
template <class P> EXCGRID_VECTOR_INLINE P RootOf(const P& s2) noexcept {
    return Sqrt(AtLeast(s2, 1e-24));
}

/// W with W exp(W) = z, for z >= 0.
template <class T> EXCGRID_VECTOR_INLINE Derivatives<T> LambertW(T z) noexcept {
    const T first = Log1p(z);
    T w = first * (T(1.0) - Log1p(first) / (T(2.0) + first));

    // Halley's method triples the digits in each step.
    for (int i = 0; i < 4; ++i)
    {
        const T decay = Exp(-w);
        const T residual = w - z * decay;
        const T sum = T(1.0) + w;
        w = w - residual / (sum - (T(1.0) + sum) * residual / (T(2.0) * sum));
    }

    const T decay = Exp(-w);
    const T inverse = T(1.0) / (T(1.0) + w);
    const T slope = decay * inverse;
    return {w,
            slope,
            -(slope * slope * inverse * (T(2.0) + w)),
            slope * slope * slope * inverse * inverse * (T(9.0) + w * (T(8.0) + T(2.0) * w))};
}

/// A polynomial with run-time coefficients, from the constant upwards.
template <std::size_t kCount, class U>
EXCGRID_VECTOR_INLINE U Horner(const double (&coefficients)[kCount], const U& u) noexcept {
    U sum = coefficients[kCount - 2] + coefficients[kCount - 1] * u;

    for (std::size_t i = kCount - 2; i-- > 0;)
    {
        sum = coefficients[i] + u * sum;
    }

    return sum;
}

/// A sum of Legendre polynomials, by Clenshaw's method.
template <std::size_t kCount, class U>
EXCGRID_VECTOR_INLINE U LegendreSeries(const double (&coefficients)[kCount], const U& t) noexcept {
    // b_k = c_k + (2k + 1) / (k + 1) t b_(k+1) - (k + 1) / (k + 2) b_(k+2).
    U next = 0.0 * t;
    U current = coefficients[kCount - 1] + 0.0 * t;

    for (std::size_t k = kCount - 1; k-- > 0;)
    {
        const double n = static_cast<double>(k);
        const U sum = coefficients[k] + (((2.0 * n + 1.0) / (n + 1.0)) * (t * current) -
                                         ((n + 1.0) / (n + 2.0)) * next);
        next = current;
        current = sum;
    }

    return current;
}

} // namespace detail

/// Becke's forms of 1986, J. Chem. Phys. 84, 4524 and 85, 7184:
/// 1 + mu s^2 / (1 + scale s^2)^power.
/// \ingroup excgrid-vector
struct Becke86Factor {
    double beta; ///< The coefficient of x^2 of one spin.
    double gamma; ///< The coefficient of x^2 in the denominator.
    double power; ///< The exponent of the denominator.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const Becke86Factor&, const Becke86Factor&) = default;

    /// \param s2 The square of the reduced gradient.
    /// \returns The enhancement.
    template <class P> EXCGRID_VECTOR_INLINE auto operator()(const P& s2) const noexcept {
        const auto x2 = detail::kSpinGradient * s2;
        return 1.0 + beta * (x2 * Power(1.0 + gamma * x2, -power));
    }
};

/// Becke's form of 1988 with free parameters, Phys. Rev. A 38, 3098:
/// 1 + beta x^2 / (K (1 + gamma beta x arsinh x)).
/// \ingroup excgrid-vector
struct Becke88Factor {
    double beta = 0.0042; ///< The gradient coefficient.
    double gamma = 6.0; ///< The coefficient of the denominator.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const Becke88Factor&, const Becke88Factor&) = default;

    /// \param s2 The square of the reduced gradient.
    /// \returns The enhancement.
    template <class P> EXCGRID_VECTOR_INLINE auto operator()(const P& s2) const noexcept {
        const auto x2 = detail::kSpinGradient * s2;
        return 1.0 + (beta / detail::kSpinExchange) *
                         (x2 / (1.0 + (gamma * beta) * (x2 * detail::ArsinhRatioOf(x2))));
    }
};

/// The Bayesian fit of Mortensen and others, Phys. Rev. Lett. 95, 216401 (2005).
/// \ingroup excgrid-vector
struct BayesianFactor {
    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const BayesianFactor&, const BayesianFactor&) = default;

    /// \param s2 The square of the reduced gradient.
    /// \returns The enhancement.
    template <class P> EXCGRID_VECTOR_INLINE auto operator()(const P& s2) const noexcept {
        const auto u = s2 / Square(1.0 + detail::RootOf(s2));
        return 1.0008 + u * (0.1926 + 1.8962 * u);
    }
};

/// Exchange of Cooper for van der Waals functionals, Phys. Rev. B 81, 161104 (2010).
/// \ingroup excgrid-vector
struct CooperFactor {
    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const CooperFactor&, const CooperFactor&) = default;

    /// \param s2 The square of the reduced gradient.
    /// \returns The enhancement.
    template <class P> EXCGRID_VECTOR_INLINE auto operator()(const P& s2) const noexcept {
        return 1.0 + 0.0617 * (s2 * Exp(-0.0483 * s2)) - 1.245 * Expm1((-0.0483 / 2.0) * s2);
    }
};

/// The correct asymptotic potential of Carmona-Espindola and others, J. Chem. Phys. 142,
/// 054105 (2015).
/// \ingroup excgrid-vector
struct CapFactor {
    double alpha = detail::kPbeMu; ///< The gradient coefficient.
    double c = 0.05240533950570443; ///< The coefficient of the denominator.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const CapFactor&, const CapFactor&) = default;

    /// \param s2 The square of the reduced gradient.
    /// \returns The enhancement.
    template <class P> EXCGRID_VECTOR_INLINE auto operator()(const P& s2) const noexcept {
        const auto s = detail::RootOf(s2);
        const auto logarithm = Log1p(s);
        return 1.0 + alpha * (s * logarithm / (1.0 + c * logarithm));
    }
};

/// Exchange of Chachiyo and Chachiyo, Molecules 25, 3485 (2020).
/// \ingroup excgrid-vector
struct ChachiyoFactor {
    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const ChachiyoFactor&, const ChachiyoFactor&) = default;

    /// \param s2 The square of the reduced gradient.
    /// \returns The enhancement.
    template <class P> EXCGRID_VECTOR_INLINE auto operator()(const P& s2) const noexcept {
        constexpr double kPi2 = detail::kPi * detail::kPi;
        const auto x = (4.0 * detail::kPi / 9.0) * Sqrt(AtLeast(s2, 1e-20));
        const auto logarithm = Log1p(x);
        return (3.0 * Square(x) + kPi2 * logarithm) / ((kPi2 + 3.0 * x) * logarithm);
    }
};

/// Exchange of DePristo and Kress, J. Chem. Phys. 86, 1425 (1987).
/// \ingroup excgrid-vector
struct DePristoKressFactor {
    double a; ///< The coefficient of the numerator.
    double b; ///< The coefficient of the denominator.
    double power; ///< The exponent of x in the numerator.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const DePristoKressFactor&,
                                     const DePristoKressFactor&) = default;

    /// \param s2 The square of the reduced gradient.
    /// \returns The enhancement.
    template <class P> EXCGRID_VECTOR_INLINE auto operator()(const P& s2) const noexcept {
        // 7 / (432 pi (6 pi^2)^(1/3)).
        constexpr double kBeta = 7.0 / (432.0 * detail::kPi * 3.89777708972075);
        const auto x2 = detail::kSpinGradient * s2;
        return 1.0 + (kBeta / detail::kSpinExchange) *
                         (x2 * (1.0 + a * Power(AtLeast(x2, 1e-24), 0.5 * power)) / (1.0 + b * x2));
    }
};

/// A quotient of two polynomials of the third degree in s^2, as in the exchange of Engel
/// and Vosko, Phys. Rev. B 47, 13164 (1993).
/// \ingroup excgrid-vector
struct RationalFactor {
    double a1; ///< The coefficient of s^2 above.
    double a2; ///< The coefficient of s^4 above.
    double a3; ///< The coefficient of s^6 above.
    double b1; ///< The coefficient of s^2 below.
    double b2; ///< The coefficient of s^4 below.
    double b3; ///< The coefficient of s^6 below.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const RationalFactor&, const RationalFactor&) = default;

    /// \param s2 The square of the reduced gradient.
    /// \returns The enhancement.
    template <class P> EXCGRID_VECTOR_INLINE auto operator()(const P& s2) const noexcept {
        return (1.0 + s2 * (a1 + s2 * (a2 + a3 * s2))) / (1.0 + s2 * (b1 + s2 * (b2 + b3 * s2)));
    }
};

/// Exchange of Gill, Mol. Phys. 89, 433 (1996): 1 + x^(3/2) / (137 K).
/// \ingroup excgrid-vector
struct Gill96Factor {
    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const Gill96Factor&, const Gill96Factor&) = default;

    /// \param s2 The square of the reduced gradient.
    /// \returns The enhancement.
    template <class P> EXCGRID_VECTOR_INLINE auto operator()(const P& s2) const noexcept {
        const auto x2 = AtLeast(detail::kSpinGradient * s2, 1e-24);
        using T = typename P::Pack;
        const T root = Sqrt(Sqrt(x2.Value()));
        return 1.0 + (1.0 / (137.0 * detail::kSpinExchange)) *
                         PowerWithValue(x2, root * root * root, 0.75);
    }
};

/// The exchange part A of Hamprecht, Cohen, Tozer and Handy, J. Chem. Phys. 109, 6264
/// (1998): Slater and Becke's exchange with an additional derivative term.
/// \ingroup excgrid-vector
struct HamprechtFactor {
    double beta = 0.0042; ///< The gradient coefficient.
    double gamma = 6.0; ///< The coefficient of the denominator.
    double c0 = 1.09878; ///< The weight of Slater exchange.
    double c1 = -2.51173; ///< The weight of the Becke term.
    double c2 = 0.0156233; ///< The weight of the squared term.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const HamprechtFactor&, const HamprechtFactor&) = default;

    /// \param s2 The square of the reduced gradient.
    /// \returns The enhancement.
    template <class P> EXCGRID_VECTOR_INLINE auto operator()(const P& s2) const noexcept {
        const auto x2 = detail::kSpinGradient * s2;
        const auto r = Reciprocal(1.0 + (gamma * beta) * (x2 * detail::ArsinhRatioOf(x2)));
        return c0 - (1.0 / detail::kSpinExchange) * (x2 * (beta * c1 * r + c2 * Square(r)));
    }
};

/// Exchange of Haas, Tran, Blaha and Schwarz, Phys. Rev. B 83, 205117 (2011): Wu and
/// Cohen's form for small gradients and the RPBE form for large ones.
/// \ingroup excgrid-vector
struct HaasFactor {
    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const HaasFactor&, const HaasFactor&) = default;

    /// \param s2 The square of the reduced gradient.
    /// \returns The enhancement.
    template <class P> EXCGRID_VECTOR_INLINE auto operator()(const P& s2) const noexcept;
};

/// Exchange of Lacks and Gordon, Phys. Rev. A 47, 4681 (1993).
/// \ingroup excgrid-vector
struct LacksGordonFactor {
    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const LacksGordonFactor&, const LacksGordonFactor&) = default;

    /// \param s2 The square of the reduced gradient.
    /// \returns The enhancement.
    template <class P> EXCGRID_VECTOR_INLINE auto operator()(const P& s2) const noexcept {
        constexpr double kB = 0.024974;
        constexpr double kD = 1e-8;
        const auto series =
            1.0 +
            s2 * ((kD + 0.1234) / kB +
                  s2 * (29.790 + s2 * (22.417 + s2 * (12.119 + s2 * (1570.1 + 55.944 * s2)))));
        return Power(series, kB) / (1.0 + kD * s2);
    }
};

/// The PBE or RPBE form with a term that lowers the enhancement for large gradients,
/// Pacheco-Kato and others, Chem. Phys. Lett. 651, 268 (2016).
/// \tparam kExponential False for the PBE form, true for the RPBE form.
/// \ingroup excgrid-vector
template <bool kExponential> struct LoweredFactor {
    double kappa = 0.804; ///< The limit of the enhancement of the original form, minus one.
    double mu = detail::kPbeMu; ///< The gradient coefficient.
    double alpha; ///< The coefficient of the additional term.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const LoweredFactor&, const LoweredFactor&) = default;

    /// \param s2 The square of the reduced gradient.
    /// \returns The enhancement.
    template <class P> EXCGRID_VECTOR_INLINE auto operator()(const P& s2) const noexcept {
        // The additional term does not change the coefficient of s^2.
        const double slope = mu + alpha * (kappa + 1.0);
        const auto extra = 1.0 + (kappa + 1.0) * Expm1(-alpha * s2);

        if constexpr (kExponential)
        {
            return extra - kappa * Expm1((-slope / kappa) * s2);
        } else
        {
            return extra + kappa * (slope * s2 / (kappa + slope * s2));
        }
    }
};

/// The exponent 1/15 form of Perdew and Wang, Phys. Rev. B 33, 8800 (1986), with the
/// parameters of the revised version by Murray, Lee and Langreth, J. Chem. Theory Comput.
/// 5, 2754 (2009), as default.
/// \ingroup excgrid-vector
struct PerdewWang86Factor {
    double a = 1.851; ///< The coefficient of s^2.
    double b = 17.33; ///< The coefficient of s^4.
    double c = 0.163; ///< The coefficient of s^6.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const PerdewWang86Factor&,
                                     const PerdewWang86Factor&) = default;

    /// \param s2 The square of the reduced gradient.
    /// \returns The enhancement.
    template <class P> EXCGRID_VECTOR_INLINE auto operator()(const P& s2) const noexcept {
        return Power(1.0 + s2 * (a + s2 * (b + c * s2)), 1.0 / 15.0);
    }
};

/// Exchange of Berland and Hyldgaard for van der Waals functionals, Phys. Rev. B 89,
/// 035412 (2014).
/// \ingroup excgrid-vector
struct BerlandFactor {
    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const BerlandFactor&, const BerlandFactor&) = default;

    /// \param s2 The square of the reduced gradient.
    /// \returns The enhancement.
    template <class P> EXCGRID_VECTOR_INLINE auto operator()(const P& s2) const noexcept {
        constexpr double kAlpha = 0.02178;
        constexpr double kBeta = 1.15;
        const auto s6 = kAlpha * Cube(s2);
        return (1.0 + (0.8491 / 9.0) * s2) / (1.0 + s6) +
               s6 / (kBeta + s6) * PerdewWang86Factor{}(s2);
    }
};

/// The modified PBE form of Adamo and Barone, J. Chem. Phys. 116, 5933 (2002).
/// \ingroup excgrid-vector
struct ModifiedPbeFactor {
    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const ModifiedPbeFactor&, const ModifiedPbeFactor&) = default;

    /// \param s2 The square of the reduced gradient.
    /// \returns The enhancement.
    template <class P> EXCGRID_VECTOR_INLINE auto operator()(const P& s2) const noexcept {
        const auto u = s2 / (1.0 + 0.157 * s2);
        return 1.0 + u * (0.21951 - 0.015 * u);
    }
};

/// The nearly correct asymptotic potential of Carmona-Espindola and others, J. Chem.
/// Theory Comput. 15, 303 (2019), and its revision.
/// \ingroup excgrid-vector
struct NcapFactor {
    double alpha; ///< The coefficient of the numerator.
    double beta; ///< The coefficient of the denominator.
    double mu = detail::kPbeMu; ///< The gradient coefficient.
    double zeta; ///< The share of the linear term.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const NcapFactor&, const NcapFactor&) = default;

    /// \param s2 The square of the reduced gradient.
    /// \returns The enhancement.
    template <class P> EXCGRID_VECTOR_INLINE auto operator()(const P& s2) const noexcept {
        const auto s = detail::RootOf(s2);
        // tanh(s) arsinh(s); tanh(s) = -expm1(-2s) / (1 + exp(-2s)).
        const auto decay = Expm1(-2.0 * s);
        const auto product = (-(decay / (2.0 + decay))) * (s * detail::ArsinhRatioOf(s2));
        return 1.0 + mu * (product * (1.0 + alpha * (s * (zeta + (1.0 - zeta) * Log1p(s)))) /
                           (1.0 + beta * product));
    }
};

/// Exchange of Handy and Cohen (OPTX), Mol. Phys. 99, 403 (2001).
/// \ingroup excgrid-vector
struct OptxFactor {
    double a = 1.05151; ///< The constant part.
    double b = 1.43169 / 0.93052573634910002500; ///< The factor of the gradient part.
    double gamma = 0.006; ///< The coefficient of x^2.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const OptxFactor&, const OptxFactor&) = default;

    /// \param s2 The square of the reduced gradient.
    /// \returns The enhancement.
    template <class P> EXCGRID_VECTOR_INLINE auto operator()(const P& s2) const noexcept {
        const auto u = (gamma * detail::kSpinGradient) * s2;
        return a + b * Square(u / (1.0 + u));
    }
};

/// The generalised form of Madsen, Phys. Rev. B 75, 195108 (2007), between PBE and RPBE:
/// 1 + kappa (1 - (1 + mu s^2 / (alpha kappa))^(-alpha)).
/// \ingroup excgrid-vector
struct MadsenFactor {
    double kappa = 0.804; ///< The limit of the enhancement, minus one.
    double mu = 0.2195149727645171; ///< The gradient coefficient.
    double alpha = 0.52; ///< 1 gives PBE; RPBE is the limit of large values.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const MadsenFactor&, const MadsenFactor&) = default;

    /// \param s2 The square of the reduced gradient.
    /// \returns The enhancement.
    template <class P> EXCGRID_VECTOR_INLINE auto operator()(const P& s2) const noexcept {
        return 1.0 - kappa * Expm1(-alpha * Log1p((mu / (alpha * kappa)) * s2));
    }
};

/// The PBE form whose gradient coefficient changes from the gradient expansion's to that
/// of PBE, Fabiano, Constantin and Della Sala, Phys. Rev. B 82, 113104 (2010).
/// \ingroup excgrid-vector
struct PbeIntFactor {
    double kappa = 0.804; ///< The limit of the enhancement, minus one.
    double alpha = 0.197; ///< The speed of the change.
    double muLarge = detail::kPbeMu; ///< The gradient coefficient for large gradients.
    double muSmall = detail::kExpansion; ///< The gradient coefficient for small gradients.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const PbeIntFactor&, const PbeIntFactor&) = default;

    /// \param s2 The square of the reduced gradient.
    /// \returns The enhancement.
    template <class P> EXCGRID_VECTOR_INLINE auto operator()(const P& s2) const noexcept {
        const auto u = alpha * s2;
        const auto x = s2 * (muSmall + (muLarge - muSmall) * (u / (1.0 + u)));
        return 1.0 + kappa * (x / (kappa + x));
    }
};

/// The PBE form whose limit changes with s, Bremond, Ciofini and Adamo, Mol. Phys. 114,
/// 1059 (2016).
/// \ingroup excgrid-vector
struct TransferablePbeFactor {
    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const TransferablePbeFactor&,
                                     const TransferablePbeFactor&) = default;

    /// \param s2 The square of the reduced gradient.
    /// \returns The enhancement.
    template <class P> EXCGRID_VECTOR_INLINE auto operator()(const P& s2) const noexcept {
        const auto s = detail::RootOf(s2);
        const auto share = Reciprocal(1.0 + Exp((-2.0 * detail::kFermi) * (s - 3.0)));
        const auto kappa = 1.227 - (1.227 - 0.814) * share;
        const auto x = 0.219 * s2;
        return 1.0 + kappa * (x / (kappa + x));
    }
};

/// The exchange form of Perdew and Wang of 1991 with free parameters.
/// \ingroup excgrid-vector
struct PerdewWang91Factor {
    double a; ///< The factor of s arsinh(b s).
    double b; ///< The factor of s inside arsinh.
    double c; ///< The coefficient of s^2.
    double d; ///< The coefficient of the exponential.
    double f; ///< The coefficient of the high power below.
    double alpha; ///< The factor of s^2 in the exponential.
    double power; ///< The high power.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const PerdewWang91Factor&,
                                     const PerdewWang91Factor&) = default;

    /// \param s2 The square of the reduced gradient.
    /// \returns The enhancement.
    template <class P> EXCGRID_VECTOR_INLINE auto operator()(const P& s2) const noexcept {
        const auto common = (a * b) * (s2 * detail::ArsinhRatioOf((b * b) * s2));
        const auto high = f * Power(AtLeast(s2, 1e-24), 0.5 * power);
        return (1.0 + common + s2 * (c + d * Exp(-alpha * s2))) / (1.0 + common + high);
    }
};

/// The regularised gradient expansion of Ruzsinszky, Csonka and Scuseria, J. Chem.
/// Theory Comput. 5, 763 (2009).
/// \ingroup excgrid-vector
struct Rge2Factor {
    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const Rge2Factor&, const Rge2Factor&) = default;

    /// \param s2 The square of the reduced gradient.
    /// \returns The enhancement.
    template <class P> EXCGRID_VECTOR_INLINE auto operator()(const P& s2) const noexcept {
        constexpr double kKappa = 0.804;
        const auto y = (detail::kExpansion / kKappa) * s2;
        const auto series = y * (1.0 + y);
        return 1.0 + kKappa * (series / (1.0 + series));
    }
};

/// Exchange of Swart, Chem. Phys. Lett. 580, 166 (2013).
/// \ingroup excgrid-vector
struct SwartFactor {
    double a; ///< The constant part.
    double b; ///< The factor of the gradient part.
    double c; ///< The coefficient of x^2 in the first quotient.
    double d; ///< The coefficient of x^4 in the first quotient.
    double e; ///< The coefficient of x^2 in the second quotient.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const SwartFactor&, const SwartFactor&) = default;

    /// \param s2 The square of the reduced gradient.
    /// \returns The enhancement.
    template <class P> EXCGRID_VECTOR_INLINE auto operator()(const P& s2) const noexcept {
        const auto x2 = detail::kSpinGradient * s2;
        const auto u = x2 * (c + d * x2);
        const auto v = e * x2;
        return a + b * ((u / (1.0 + u)) * (v / (1.0 + v)));
    }
};

/// The solid and surface exchange of Constantin, Terentjevs, Della Sala, Cortona and
/// Fabiano (SG4), Phys. Rev. B 93, 045126 (2016).
/// \ingroup excgrid-vector
struct Sg4Factor {
    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const Sg4Factor&, const Sg4Factor&) = default;

    /// \param s2 The square of the reduced gradient.
    /// \returns The enhancement.
    template <class P> EXCGRID_VECTOR_INLINE auto operator()(const P& s2) const noexcept {
        constexpr double kMu1 = 0.042;
        constexpr double kMu2 = 0.26 - kMu1;
        constexpr double kKappa2 = kMu2 * kMu2 / 0.195;
        constexpr double kKappa1 = 0.804 - kKappa2;
        // (1 - y) / (1 - y^5) = 1 / (1 + y + y^2 + y^3 + y^4).
        const auto y = (kMu1 / kKappa1) * s2;
        const auto series = y * (1.0 + y * (1.0 + y * (1.0 + y)));
        const auto x = kMu2 * s2;
        return 1.0 + kKappa1 * (series / (1.0 + series)) + kKappa2 * (x / (kKappa2 + x));
    }
};

/// The exchange of the SOGGA11 functionals, Peverati, Zhao and Truhlar, J. Phys. Chem.
/// Lett. 2, 1991 (2011).
/// \ingroup excgrid-vector
struct Sogga11Factor {
    double kappa = 0.552; ///< The limit parameter.
    double mu = detail::kExpansion; ///< The gradient coefficient.
    double a[6]; ///< The coefficients of the powers of 1 - 1 / (1 + mu s^2 / kappa).
    double b[6]; ///< The coefficients of the powers of 1 - exp(-mu s^2 / kappa).

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const Sogga11Factor&, const Sogga11Factor&) = default;

    /// \param s2 The square of the reduced gradient.
    /// \returns The enhancement.
    template <class P> EXCGRID_VECTOR_INLINE auto operator()(const P& s2) const noexcept {
        const auto y = (mu / kappa) * s2;
        return detail::Horner(a, y / (1.0 + y)) + detail::Horner(b, -Expm1(-y));
    }
};

/// The exchange of Swart, Sola and Bickelhaupt, J. Comput. Methods Sci. Eng. 9, 69
/// (2009).
/// \ingroup excgrid-vector
struct SwartSwitchFactor {
    double a = 1.05151; ///< The constant part.
    double b = 0.191458; ///< The coefficient of s^2.
    double c = 0.254433; ///< The coefficient of s^2 in the first denominator.
    double d = 0.180708; ///< The coefficient of s^2 in the second term.
    double e = 4.036674; ///< The coefficient of s^4 in the second denominator.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const SwartSwitchFactor&, const SwartSwitchFactor&) = default;

    /// \param s2 The square of the reduced gradient.
    /// \returns The enhancement.
    template <class P> EXCGRID_VECTOR_INLINE auto operator()(const P& s2) const noexcept {
        return a + s2 * (b * Reciprocal(1.0 + c * s2) - d * Reciprocal(1.0 + e * Square(s2)));
    }
};

/// The exchange of Vela, Medel and Trickey, J. Chem. Phys. 130, 244103 (2009), and the
/// form with the limit for large gradients, J. Chem. Phys. 136, 144115 (2012).
/// \tparam kLimited Whether the term for large gradients is included.
/// \ingroup excgrid-vector
template <bool kLimited> struct VelaFactor {
    double mu; ///< The gradient coefficient.
    double alpha; ///< The coefficient of the exponential.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const VelaFactor&, const VelaFactor&) = default;

    /// \param s2 The square of the reduced gradient.
    /// \returns The enhancement.
    template <class P> EXCGRID_VECTOR_INLINE auto operator()(const P& s2) const noexcept {
        const auto x = mu * s2;
        const auto first = 1.0 + x * Exp(-alpha * s2) / (1.0 + x);

        if constexpr (kLimited)
        {
            // (1 - exp(-a s^4)) (1 / s^2 - 1).
            const auto safe = AtLeast(s2, 1e-24);
            return first - Expm1(-alpha * Square(safe)) * (Reciprocal(safe) - 1.0);
        } else
        {
            return first;
        }
    }
};

/// Exchange of Wu and Cohen, Phys. Rev. B 73, 235116 (2006).
/// \ingroup excgrid-vector
struct WuCohenFactor {
    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const WuCohenFactor&, const WuCohenFactor&) = default;

    /// \param s2 The square of the reduced gradient.
    /// \returns The enhancement.
    template <class P> EXCGRID_VECTOR_INLINE auto operator()(const P& s2) const noexcept {
        constexpr double kKappa = 0.804;
        const auto x =
            s2 * (detail::kExpansion + (detail::kPbeMu - detail::kExpansion) * Exp(-s2)) +
            Log1p(0.00793746933516 * Square(s2));
        return 1.0 + kKappa * (x / (kKappa + x));
    }
};

template <class P> EXCGRID_VECTOR_INLINE auto HaasFactor::operator()(const P& s2) const noexcept {
    using T = typename P::Pack;
    constexpr double kKappa = 0.804;
    const auto small = WuCohenFactor{}(s2);
    const auto large = 1.0 - kKappa * Expm1((-detail::kPbeMu / kKappa) * s2);
    const auto s = detail::RootOf(s2);
    const auto t = 0.5 * (s - 0.6);
    // 10 t^3 - 15 t^4 + 6 t^5 joins both with two continuous derivatives.
    const auto share = Cube(t) * (10.0 - t * (15.0 - 6.0 * t));
    const auto middle = small + share * (large - small);
    return Select(s.Value() < T(0.6), small, Select(T(2.6) < s.Value(), large, middle));
}

/// The form of Vitos, Johansson, Kollar and Skriver, Phys. Rev. B 62, 10046 (2000), for
/// the Airy gas, multiplied by one of the form of LAG; exchange of Constantin, Ruzsinszky
/// and Perdew, Phys. Rev. B 80, 035125 (2009).
/// \ingroup excgrid-vector
struct AiryFactor {
    double a1; ///< The factor of the first term.
    double a2; ///< Its power of s.
    double a3; ///< The coefficient of its denominator.
    double a4; ///< The power of its denominator.
    double a5; ///< The first coefficient of the numerator of the second term.
    double a6; ///< Its power of s.
    double a7; ///< The second coefficient of the numerator.
    double a8; ///< Its power of s.
    double a9; ///< The coefficient of the denominator.
    double a10; ///< Its power of s.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const AiryFactor&, const AiryFactor&) = default;

    /// \param s2 The square of the reduced gradient.
    /// \returns The enhancement.
    template <class P> EXCGRID_VECTOR_INLINE auto operator()(const P& s2) const noexcept {
        const auto safe = AtLeast(s2, 1e-24);
        const auto first = Power(safe, 0.5 * a2);
        return a1 * (first * Power(1.0 + a3 * first, -a4)) +
               (1.0 - a5 * Power(safe, 0.5 * a6) + a7 * Power(safe, 0.5 * a8)) /
                   (1.0 + a9 * Power(safe, 0.5 * a10));
    }
};

/// Exchange of Armiento and Kuemmel, Phys. Rev. Lett. 111, 036402 (2013).
/// \ingroup excgrid-vector
struct ArmientoKuemmelFactor {
    double b1 = 1.74959015598863046792; ///< The first coefficient.
    double b2 = -1.62613336586517367779; ///< The second coefficient.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const ArmientoKuemmelFactor&,
                                     const ArmientoKuemmelFactor&) = default;

    /// \param s2 The square of the reduced gradient.
    /// \returns The enhancement.
    template <class P> EXCGRID_VECTOR_INLINE auto operator()(const P& s2) const noexcept {
        const auto s = detail::RootOf(s2);
        const auto logarithm = Log1p(s);
        return 1.0 + s * (b1 * logarithm + b2 * Log1p(logarithm));
    }
};

/// Exchange of Armiento and Mattsson, Phys. Rev. B 72, 085108 (2005).
/// \ingroup excgrid-vector
struct ArmientoMattssonFactor {
    double alpha = 2.804; ///< The coefficient of the interpolation.
    double c = 0.7168; ///< The coefficient of the surface part.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const ArmientoMattssonFactor&,
                                     const ArmientoMattssonFactor&) = default;

    /// \param s2 The square of the reduced gradient.
    /// \returns The enhancement.
    template <class P> EXCGRID_VECTOR_INLINE auto operator()(const P& s2) const noexcept {
        using T = typename P::Pack;
        const auto safe = AtLeast(s2, 1e-24);
        const T root = Sqrt(Sqrt(safe.Value()));
        const auto z = (1.0 / 4.89897948556635619639) *
                       PowerWithValue(safe, root * root * root, 0.75); // 2 sqrt(6)
        const auto w = Compose(z, detail::LambertW(z.Value()));
        const auto zeta = Power(1.5 * w, 2.0 / 3.0);
        const auto airy = (detail::kPi / 3.0) *
                          (Sqrt(safe) / (zeta * Power(28.23705740248932 + Square(zeta), 0.25)));
        const auto surface = (1.0 + c * s2) / (1.0 + c * (s2 / airy));
        const auto u = alpha * s2;
        return (1.0 + u * surface) / (1.0 + u);
    }
};

/// Exchange in Legendre polynomials of a transformed gradient, as in BEEF-vdW, Wellendorff
/// and others, Phys. Rev. B 85, 235149 (2012).
/// \ingroup excgrid-vector
struct LegendreFactor {
    double coefficients[30]; ///< The coefficients of the polynomials.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const LegendreFactor&, const LegendreFactor&) = default;

    /// \param s2 The square of the reduced gradient.
    /// \returns The enhancement.
    template <class P> EXCGRID_VECTOR_INLINE auto operator()(const P& s2) const noexcept {
        const auto t = 2.0 * (s2 / (4.0 + s2)) - 1.0;
        return detail::LegendreSeries(coefficients, t);
    }
};

/// The exchange whose potential shifts by a constant, Keal and Tozer, J. Chem. Phys. 119,
/// 3015 (2003): Slater exchange plus gamma |grad rho|^2 / (rho^(4/3) + delta).
/// \ingroup excgrid-vector
struct KealTozerExchange {
    static constexpr Form kForm = Form::kExchange; ///< The form.
    static constexpr Level kLevel = Level::kGradient; ///< What it reads.
    double gamma = -0.006; ///< The gradient coefficient.
    double delta = 0.1; ///< The addend of the denominator.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const KealTozerExchange&, const KealTozerExchange&) = default;

    /// \param rho The density of one spin.
    /// \param sigma The square of its gradient.
    /// \returns The energy density of this spin.
    template <class R, class S, class K>
    EXCGRID_VECTOR_INLINE auto Channel(const R& rho,
                                       const S& sigma,
                                       const K& /*tau*/) const noexcept {
        const auto power = detail::FourThirds(rho);
        return gamma * (sigma / (delta + power)) - detail::kSpinExchange * power;
    }
};

/// Exchange of Filatov and Thiel, Mol. Phys. 91, 847 (1997).
/// \ingroup excgrid-vector
struct FilatovThielExchange {
    static constexpr Form kForm = Form::kExchange; ///< The form.
    static constexpr Level kLevel = Level::kGradient; ///< What it reads.
    double beta0; ///< The constant part of the gradient coefficient.
    double beta1; ///< Its part that depends on the gradient.
    double beta2; ///< The gradient square at half of this part.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const FilatovThielExchange&,
                                     const FilatovThielExchange&) = default;

    /// \param rho The density of one spin.
    /// \param sigma The square of its gradient.
    /// \returns The energy density of this spin.
    template <class R, class S, class K>
    EXCGRID_VECTOR_INLINE auto Channel(const R& rho,
                                       const S& sigma,
                                       const K& /*tau*/) const noexcept {
        const auto power = detail::FourThirds(rho);
        const auto x2 = sigma / Square(power);
        const auto beta = beta0 + beta1 * (sigma / (beta2 + sigma));
        const auto arsinh = x2 * detail::ArsinhRatioOf(Square(x2));
        return -(power * (detail::kSpinExchange +
                          beta * x2 / Sqrt(1.0 + 9.0 * (x2 * Square(beta * arsinh)))));
    }
};

/// The nonseparable exchange of N12, Peverati and Truhlar, J. Chem. Theory Comput. 8, 2310
/// (2012), and GAM: Slater exchange times a double series in the density and x^2.
/// \ingroup excgrid-vector
struct NonseparableExchange {
    static constexpr Form kForm = Form::kExchange; ///< The form.
    static constexpr Level kLevel = Level::kGradient; ///< What it reads.
    double coefficients[16]; ///< By powers of the gradient part, then of the density part.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const NonseparableExchange&,
                                     const NonseparableExchange&) = default;

    /// \param rho The density of one spin.
    /// \param sigma The square of its gradient.
    /// \returns The energy density of this spin.
    template <class R, class S, class K>
    EXCGRID_VECTOR_INLINE auto Channel(const R& rho,
                                       const S& sigma,
                                       const K& /*tau*/) const noexcept {
        const auto power = detail::FourThirds(rho);
        const auto x2 = 0.004 * (sigma / Square(power));
        const auto u = x2 / (1.0 + x2);
        const auto root = 2.5 * Cbrt(rho);
        const auto v = root / (1.0 + root);
        const auto row = [&](int i) noexcept {
            const double* const c = coefficients + i;
            return c[0] + v * (c[4] + v * (c[8] + c[12] * v));
        };
        return -detail::kSpinExchange *
               (power * (row(0) + u * (row(1) + u * (row(2) + u * row(3)))));
    }
};

} // namespace EXCGRID_VECTOR_ABI
} // namespace excgrid::vector
