#pragma once

/// \file
/// Exchange functionals of the density, its gradient and the kinetic energy density.

#include "excgrid/vector/gradient_exchange.hpp"

#include <cstddef>

namespace excgrid::vector {
inline namespace EXCGRID_VECTOR_ABI {

/// The dimensionless variables of meta-GGA exchange, for one spin.
/// \ingroup excgrid-vector
template <class P, class V, class U> struct ReducedVariables {
    P p; ///< s^2, the square of the reduced gradient.
    V alpha; ///< (tau - tau_W) / tau_uniform.
    U t; ///< tau / tau_uniform.
    V weizsaecker; ///< tau_W / tau, between 0 and 1.
    U inverse; ///< tau_uniform / tau.
};

/// Exchange with an enhancement factor that also depends on the kinetic energy density.
/// \tparam Factor The type of the enhancement factor.
/// \ingroup excgrid-vector
template <class Factor> struct KineticExchange {
    static constexpr Form kForm = Form::kExchange; ///< The form.
    static constexpr Level kLevel = Level::kKineticEnergy; ///< What it reads.
    Factor factor{}; ///< The enhancement factor.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const KineticExchange&, const KineticExchange&) = default;

    /// \param rho The density of one spin.
    /// \param sigma The square of its gradient.
    /// \param tau Its kinetic energy density.
    /// \returns The energy density of this spin.
    template <class R, class S, class K>
    EXCGRID_VECTOR_INLINE auto Channel(const R& rho, const S& sigma, const K& tau) const noexcept {
        const auto power = detail::FourThirds(rho);
        const auto uniform = detail::kSpinKinetic * detail::FiveThirds(rho);
        const auto weizsaecker = 0.125 * (sigma / rho);
        const auto safeTau = AtLeast(tau, 1e-30);
        const auto alpha = (tau - weizsaecker) / uniform;
        const auto p = (1.0 / (4.0 * detail::kSpinFermiSquare)) * (sigma / Square(power));
        const auto t = tau / uniform;
        const ReducedVariables<std::remove_cv_t<decltype(p)>,
                               std::remove_cv_t<decltype(alpha)>,
                               std::remove_cv_t<decltype(t)>>
            reduced{p, alpha, t, weizsaecker / safeTau, uniform / safeTau};
        return -detail::kSpinExchange * (power * factor(reduced));
    }
};

template <class Factor> KineticExchange(Factor) -> KineticExchange<Factor>;

namespace detail {

/// u^(1/8) and other small powers of a positive number: exp(exponent log u).
template <class U> EXCGRID_VECTOR_INLINE U SmoothPower(const U& u, double exponent) noexcept {
    return PowerWithValue(u, Exp(typename U::Pack(exponent) * Log(u.Value())), exponent);
}

/// The square root of a parameter, by Newton's method: std::sqrt is not usable in kernels
/// that have to give the same bits everywhere.
EXCGRID_VECTOR_INLINE constexpr double Root(double value) noexcept {
    double root = 0.5 * (1.0 + value);

    for (int i = 0; i < 8; ++i)
    {
        root = 0.5 * (root + value / root);
    }

    return root;
}

/// (9/20) (alpha - 1) / [1 + b alpha (alpha - 1)]^(1/2) + 2 p / 3.
template <class V> EXCGRID_VECTOR_INLINE auto ReducedLaplacian(const V& v, double b) noexcept {
    const auto shifted = v.alpha - 1.0;
    return (9.0 / 20.0) * (shifted / Sqrt(1.0 + b * (v.alpha * shifted))) + (2.0 / 3.0) * v.p;
}

/// (1 - a^2)^3 / (1 + a^3 + b a^6), the switching function of the MS functionals.
template <class A> EXCGRID_VECTOR_INLINE A MadeSimpleSwitch(const A& a, double b) noexcept {
    const A cube = Cube(a);
    return Cube(1.0 - Square(a)) / (1.0 + cube + b * Square(cube));
}

/// Chebyshev polynomials of (u - 1) / (u + 1), by Clenshaw's method.
template <std::size_t kCount, class U>
EXCGRID_VECTOR_INLINE U RationalChebyshevSeries(const double (&c)[kCount], const U& u) noexcept {
    const U x = 1.0 - 2.0 * Reciprocal(1.0 + u);
    U next = 0.0 * x;
    U current = c[kCount - 1] + 0.0 * x;

    for (std::size_t k = kCount - 1; k-- > 1;)
    {
        const U sum = c[k] + (2.0 * (x * current) - next);
        next = current;
        current = sum;
    }

    return c[0] + (x * current - next);
}

} // namespace detail

/// How the term of TPSS exchange that corrects for one-orbital regions depends on
/// z = tau_W / tau.
enum class OrbitalTerm {
    kSquare, ///< z^2, as in TPSS.
    kCube, ///< z^3, as in revTPSS.
    kVariable, ///< z^(4 - 3.3 z), as in BLOC.
};

/// The factor of TPSS, Tao and others, Phys. Rev. Lett. 91, 146401 (2003); revTPSS, Perdew
/// and others, Phys. Rev. Lett. 103, 026403 (2009); BLOC, Constantin and others, J. Chem.
/// Theory Comput. 9, 2256 (2013); RTPSS, Garza and others, J. Chem. Theory Comput. 14, 3083
/// (2018), and of functionals with other parameters.
/// \tparam kTerm The dependence on tau_W / tau.
/// \tparam kExponential Whether the bound is approached exponentially, as in RPBE.
/// \ingroup excgrid-vector
template <OrbitalTerm kTerm, bool kExponential = false> struct TpssFactor {
    double c = 1.59096; ///< The coefficient of the one-orbital term.
    double e = 1.537; ///< The coefficient of the term for large gradients.
    double mu = 0.21951; ///< The gradient coefficient for large gradients.
    double kappa = 0.804; ///< The bound minus one.
    double b = 0.40; ///< The coefficient in the reduced Laplacian.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const TpssFactor&, const TpssFactor&) = default;

    /// \param v The reduced variables.
    /// \returns The enhancement.
    template <class V> EXCGRID_VECTOR_INLINE auto operator()(const V& v) const noexcept {
        constexpr double kTen = detail::kExpansion;
        const double rootE = detail::Root(e);
        const auto& p = v.p;
        const auto z = v.weizsaecker;
        const auto z2 = Square(z);
        const auto q = detail::ReducedLaplacian(v, b);
        const auto root = Sqrt(0.5 * (1.0 + Square(v.inverse)));
        const auto orbital = [&]() noexcept {
            if constexpr (kTerm == OrbitalTerm::kSquare)
            {
                return z2;
            } else if constexpr (kTerm == OrbitalTerm::kCube)
            {
                return z2 * z;
            } else
            {
                const auto safe = AtLeast(z, 1e-30);
                return Exp(Log(safe) * (4.0 - 3.3 * safe));
            }
        }();
        const auto numerator = p * (kTen + c * (orbital / Square(1.0 + z2)) +
                                    p * (kTen * kTen / kappa + (e * mu) * p)) +
                               q * ((146.0 / 2025.0) * q - (73.0 / 405.0) * (p * root)) +
                               (2.0 * rootE * kTen * 9.0 / 25.0) * z2;
        const auto x = numerator / Square(1.0 + rootE * p);

        if constexpr (kExponential)
        {
            return 1.0 - kappa * Expm1((-1.0 / kappa) * x);
        } else
        {
            return 1.0 + kappa * (x / (kappa + x));
        }
    }
};

/// The factor of PKZB, Perdew, Kurth, Zupan and Blaha, Phys. Rev. Lett. 82, 2544 (1999).
/// \ingroup excgrid-vector
struct PkzbFactor {
    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const PkzbFactor&, const PkzbFactor&) = default;

    /// \param v The reduced variables.
    /// \returns The enhancement.
    template <class V> EXCGRID_VECTOR_INLINE auto operator()(const V& v) const noexcept {
        constexpr double kKappa = 0.804;
        constexpr double kTen = detail::kExpansion;
        const auto q = (9.0 / 20.0) * (v.t - 1.0) - (1.0 / 12.0) * v.p;
        const auto x = v.p * (kTen + (0.113 + kTen * kTen / kKappa) * v.p) +
                       q * ((146.0 / 2025.0) * q - (73.0 / 405.0) * v.p);
        return 1.0 + kKappa * (x / (kKappa + x));
    }
};

/// The gradient dependence of a functional of the MS family.
enum class MadeSimpleForm {
    kPbe, ///< 1 + kappa - kappa / (1 + x / kappa).
    kRpbe, ///< 1 + kappa (1 - exp(-x / kappa)).
    kBecke86, ///< 1 + x / (1 + x / kappa)^(4/5).
};

/// The factor of the "made simple" meta-GGAs: MS0, Sun, Xiao and Ruzsinszky, J. Chem. Phys.
/// 137, 051101 (2012); MS1 and MS2, Sun and others, J. Chem. Phys. 138, 044113 (2013);
/// MS-PBEl, MS-RPBEl and MS-B86bl, Smeets, Voss and Kroes, J. Phys. Chem. A 123, 5395 (2019),
/// and their regularized versions, Cai and others, J. Phys. Chem. C 128, 8611 (2024).
/// \tparam kGradientForm The dependence on the gradient.
/// \ingroup excgrid-vector
template <MadeSimpleForm kGradientForm = MadeSimpleForm::kPbe> struct MadeSimpleFactor {
    double kappa; ///< The bound minus one.
    double c; ///< The shift of the argument for one orbital.
    double b; ///< The coefficient of alpha^6 in the switching function.
    double eta = 0.0; ///< The regularization of alpha.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const MadeSimpleFactor&, const MadeSimpleFactor&) = default;

    /// \param v The reduced variables.
    /// \returns The enhancement.
    template <class V> EXCGRID_VECTOR_INLINE auto operator()(const V& v) const noexcept {
        const auto x = detail::kExpansion * v.p;
        const auto many = Gradient(x);
        const auto alpha = v.alpha / (1.0 + (eta * 5.0 / 3.0) * v.p);
        return many + detail::MadeSimpleSwitch(alpha, b) * (Gradient(c + x) - many);
    }

private:
    template <class X> EXCGRID_VECTOR_INLINE X Gradient(const X& x) const noexcept {
        if constexpr (kGradientForm == MadeSimpleForm::kPbe)
        {
            return 1.0 + kappa * (x / (kappa + x));
        } else if constexpr (kGradientForm == MadeSimpleForm::kRpbe)
        {
            return 1.0 - kappa * Expm1((-1.0 / kappa) * x);
        } else
        {
            return 1.0 + x * detail::SmoothPower(1.0 + (1.0 / kappa) * x, -0.8);
        }
    }
};

/// The factor of MS2 with beta = (tau - tau_W) / (tau + tau_uniform) instead of alpha,
/// Furness and Sun, Phys. Rev. B 99, 041119 (2019).
/// \ingroup excgrid-vector
struct MadeSimpleBetaFactor {
    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const MadeSimpleBetaFactor&,
                                     const MadeSimpleBetaFactor&) = default;

    /// \param v The reduced variables.
    /// \returns The enhancement.
    template <class V> EXCGRID_VECTOR_INLINE auto operator()(const V& v) const noexcept {
        constexpr double kKappa = 0.504;
        constexpr double kC = 0.14607;
        const auto x = detail::kExpansion * v.p;
        const auto many = 1.0 + kKappa * (x / (kKappa + x));
        const auto one = 1.0 + kKappa * ((kC + x) / (kKappa + kC + x));
        return many +
               detail::MadeSimpleSwitch(2.0 * (v.alpha / (1.0 + v.t)), 99.0 / 64.0) * (one - many);
    }
};

/// The factor of MVS, Sun, Perdew and Ruzsinszky, Proc. Natl. Acad. Sci. 112, 685 (2015).
/// \ingroup excgrid-vector
struct MadeVerySimpleFactor {
    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const MadeVerySimpleFactor&,
                                     const MadeVerySimpleFactor&) = default;

    /// \param v The reduced variables.
    /// \returns The enhancement.
    template <class V> EXCGRID_VECTOR_INLINE auto operator()(const V& v) const noexcept {
        const auto square = Square(v.alpha);
        const auto f =
            (1.0 - v.alpha) *
            detail::SmoothPower(Square(1.0 - 1.6665 * square) + 0.7438 * Square(square), -0.25);
        return (1.0 + 0.174 * f) * detail::SmoothPower(1.0 + 0.0233 * Square(v.p), -0.125);
    }
};

/// Which regularization of the variables a functional of the TM family uses.
enum class TaoMoForm {
    kOriginal, ///< TM.
    kRevised, ///< revTM: another reduced Laplacian.
    kRegularized, ///< regTM: another z = tau_W / tau in the weight.
};

/// The factor of TM, Tao and Mo, Phys. Rev. Lett. 117, 073001 (2016); revTM, Jana, Sharma
/// and Samal, J. Phys. Chem. A 123, 6356 (2019), and regTM, Patra, Jana and Samal, J. Chem.
/// Phys. 153, 184112 (2020).
/// \tparam kVariant The variant.
/// \ingroup excgrid-vector
template <TaoMoForm kVariant = TaoMoForm::kOriginal> struct TaoMoFactor {
    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const TaoMoFactor&, const TaoMoFactor&) = default;

    /// \param v The reduced variables.
    /// \returns The enhancement.
    template <class V> EXCGRID_VECTOR_INLINE auto operator()(const V& v) const noexcept {
        constexpr double kLambda = 0.6866;
        constexpr double kBeta = 79.873;
        constexpr double kShift = (2.0 * kLambda - 1.0) * (2.0 * kLambda - 1.0);
        constexpr double kCurvature = kLambda * kLambda - kLambda + 0.5;
        const auto& p = v.p;

        // The expansion of the density matrix.
        const auto y = kShift * p;
        const auto f = 1.0 + (700.0 / 27.0) * y + kBeta * Square(y);
        // |grad rho|^2 / (72 rho tau_uniform) = 5 p / 27.
        const auto r =
            1.0 + (595.0 / 54.0) * y - (v.t - (3.0 * kCurvature) * (v.t - 1.0 - (5.0 / 27.0) * p));
        const auto matrix =
            detail::SmoothPower(f, -0.2) + (7.0 / 9.0) * (r * detail::SmoothPower(f, -0.4));

        // The slowly varying density.
        const auto q = [&]() noexcept {
            if constexpr (kVariant != TaoMoForm::kRevised)
            {
                return (9.0 / 20.0) * (v.alpha - 1.0) + (2.0 / 3.0) * p;
            } else
            {
                return detail::ReducedLaplacian(v, 0.40);
            }
        }();
        const auto z = v.weizsaecker;
        const auto slow = detail::SmoothPower(
            1.0 + 10.0 * (p * (detail::kExpansion + (50.0 / 729.0) * p) +
                          q * ((146.0 / 2025.0) * q - (73.0 / 675.0) * (z * (1.0 - z)))),
            0.1);

        const auto weightVariable = [&]() noexcept {
            if constexpr (kVariant == TaoMoForm::kRegularized)
            {
                const auto rest = 1.0 - v.alpha;
                const auto wide = Reciprocal(1.0 + (1.475 * 1.475) * Square(v.alpha));
                const auto shift = Cube(rest) * (wide * Sqrt(wide)) * Exp(-3.0 * p);
                const auto sum = p + shift;
                return sum / (sum + 0.6 * v.alpha);
            } else
            {
                return z;
            }
        }();
        const auto cube = Cube(weightVariable);
        const auto weight = (Square(weightVariable) + 3.0 * cube) / Square(1.0 + cube);
        return slow + weight * (matrix - slow);
    }
};

/// The factor of TASK, Aschebrock and Kuemmel, Phys. Rev. Research 1, 033082 (2019), and of
/// mTASK, Neupane and others, Phys. Rev. Materials 5, 063803 (2021).
/// \ingroup excgrid-vector
struct TaskFactor {
    double one = 1.174; ///< The enhancement for one orbital.
    double gradient[3] = {0.938719, -0.076371, -0.0150899}; ///< The series in s^2.
    /// The series in alpha.
    double kinetic[5] = {-0.628591, -2.10315, -0.5, 0.103153, 0.128591};

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const TaskFactor&, const TaskFactor&) = default;

    /// \param v The reduced variables.
    /// \returns The enhancement.
    template <class V> EXCGRID_VECTOR_INLINE auto operator()(const V& v) const noexcept {
        const auto decay = detail::ScanDecay(v.p);
        const auto square = Square(decay);
        const auto tenth = Square(Square(square) * decay);
        return one * decay + (1.0 - detail::RationalChebyshevSeries(kinetic, v.alpha)) *
                                 ((detail::RationalChebyshevSeries(gradient, v.p) - one) * tenth);
    }
};

/// Exchange in Legendre polynomials of transformed s^2 and alpha: mBEEF, Wellendorff and
/// others, J. Chem. Phys. 140, 144107 (2014); mBEEF-vdW, Lundgaard and others, Phys. Rev. B
/// 93, 235162 (2016); MCML, Brown and others, J. Comput. Chem. 42, 2004 (2021), and VCML,
/// Trepte and Voss, J. Comput. Chem. 43, 1104 (2022).
/// \tparam kGradient The number of polynomials in s^2.
/// \tparam kKinetic The number of polynomials in alpha.
/// \ingroup excgrid-vector
template <std::size_t kGradient, std::size_t kKinetic> struct DoubleLegendreFactor {
    double coefficients[kKinetic][kGradient]; ///< The coefficients.
    double switching = 1.0; ///< The coefficient of alpha^6 in the switching function.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const DoubleLegendreFactor&,
                                     const DoubleLegendreFactor&) = default;

    /// \param v The reduced variables.
    /// \returns The enhancement.
    template <class V> EXCGRID_VECTOR_INLINE auto operator()(const V& v) const noexcept {
        constexpr double kWidth = 0.804 / detail::kExpansion;
        const auto x = 2.0 * (v.p / (kWidth + v.p)) - 1.0;
        const auto y = detail::MadeSimpleSwitch(v.alpha, switching);
        auto next = 0.0 * (x * y);
        auto current = detail::LegendreSeries(coefficients[kKinetic - 1], x) + 0.0 * y;

        for (std::size_t k = kKinetic - 1; k-- > 0;)
        {
            const double n = static_cast<double>(k);
            const auto sum =
                detail::LegendreSeries(coefficients[k], x) +
                (((2.0 * n + 1.0) / (n + 1.0)) * (y * current) - ((n + 1.0) / (n + 2.0)) * next);
            next = current;
            current = sum;
        }

        return current;
    }
};

/// The local tau approximation, Ernzerhof and Scuseria, J. Chem. Phys. 111, 911 (1999), and
/// its mixtures with the uniform gas: (tau / tau_uniform)^(4 share / 5).
/// \ingroup excgrid-vector
struct LocalTauFactor {
    double share = 1.0; ///< 1 for LTA, 1/2 for HLTA, 1/4 for tLDA.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const LocalTauFactor&, const LocalTauFactor&) = default;

    /// \param v The reduced variables.
    /// \returns The enhancement.
    template <class V> EXCGRID_VECTOR_INLINE auto operator()(const V& v) const noexcept {
        return detail::SmoothPower(AtLeast(v.t, 1e-30), 0.8 * share);
    }
};

/// Exchange of the SCAN family: revSCAN, Mezei, Csonka and Kallay, J. Chem. Theory Comput. 14,
/// 2469 (2018); rSCAN, Bartok and Yates, J. Chem. Phys. 150, 161101 (2019); r++SCAN, Furness
/// and others, J. Chem. Phys. 156, 034109 (2022); r2SCAN with another regularization.
/// \tparam kVariant The treatment of alpha.
/// \ingroup excgrid-vector
template <ScanForm kVariant> struct ScanFamilyExchange {
    static constexpr Form kForm = Form::kExchange; ///< The form.
    static constexpr Level kLevel = Level::kKineticEnergy; ///< What it reads.
    double c1 = 0.667; ///< The exponent of the switching function below 1.
    double c2 = 0.8; ///< The exponent above 1.
    double d = 1.24; ///< The size above 1.
    double eta = 0.001; ///< The regularization of alpha.

    /// \returns Whether two objects have the same parameters.
    friend constexpr bool operator==(const ScanFamilyExchange&,
                                     const ScanFamilyExchange&) = default;

    /// \param rho The density of one spin.
    /// \param sigma The square of its gradient.
    /// \param tau Its kinetic energy density.
    /// \returns The energy density of this spin.
    template <class R, class S, class K>
    EXCGRID_VECTOR_INLINE auto Channel(const R& rho, const S& sigma, const K& tau) const noexcept {
        const auto power = detail::FourThirds(rho);
        const auto uniform = detail::kSpinKinetic * detail::FiveThirds(rho);
        const auto weizsaecker = 0.125 * (sigma / rho);
        const auto p = (1.0 / (4.0 * detail::kSpinFermiSquare)) * (sigma / Square(power));
        const auto alpha = [&]() noexcept {
            if constexpr (kVariant == ScanForm::kOriginal)
            {
                return (tau - weizsaecker) / uniform;
            } else if constexpr (kVariant == ScanForm::kRegularized)
            {
                // tau_r = 1e-4 belongs to the total density: 2^(5/3) for one spin of two.
                constexpr double kTau = 0.5e-4;
                const auto a = (tau - weizsaecker) / (kTau + uniform);
                const auto square = Square(a);
                return square * a / (1e-3 + square);
            } else
            {
                return (tau - weizsaecker) / (uniform + eta * weizsaecker);
            }
        }();
        const auto f = [&]() noexcept {
            if constexpr (kVariant == ScanForm::kOriginal)
            {
                return detail::ScanSwitch(alpha, c1, c2, d);
            } else
            {
                constexpr detail::Coefficients<8> kMiddle{{1.0,
                                                           -0.667,
                                                           -0.4445555,
                                                           -0.663086601049,
                                                           1.45129704449,
                                                           -0.887998041597,
                                                           0.234528941479,
                                                           -0.023185843322}};
                return detail::SmoothSwitch(alpha, kMiddle, c1, c2, d);
            }
        }();

        if constexpr (kVariant == ScanForm::kRestoredExpansion)
        {
            constexpr double kC2 = -(1.0 + 2.0 * -0.667 + 3.0 * -0.4445555 + 4.0 * -0.663086601049 +
                                     5.0 * 1.45129704449 + 6.0 * -0.887998041597 +
                                     7.0 * 0.234528941479 + 8.0 * -0.023185843322) *
                                   (1.0 - 1.174);
            const double slope = (20.0 / 27.0 + eta * 5.0 / 3.0) * kC2;
            const auto x = p * (detail::kScanGradient +
                                slope * Exp((-1.0 / detail::kScanSmoothing) * Square(p)));
            return -detail::kSpinExchange * (power * detail::ScanEnhancement(x, f, p));
        } else
        {
            constexpr double kB2 = 0.12083045973594572;
            constexpr double kB1 = 511.0 / 13500.0 / (2.0 * kB2);
            constexpr double kB4 = detail::kScanGradient * detail::kScanGradient / detail::kScanK1 -
                                   1606.0 / 18225.0 - kB1 * kB1;
            const auto rest = 1.0 - alpha;
            const auto x =
                p * (detail::kScanGradient + kB4 * (p * Exp((-kB4 / detail::kScanGradient) * p))) +
                Square(kB1 * p + kB2 * (rest * Exp(-0.5 * Square(rest))));
            return -detail::kSpinExchange * (power * detail::ScanEnhancement(x, f, p));
        }
    }
};

} // namespace EXCGRID_VECTOR_ABI
} // namespace excgrid::vector
