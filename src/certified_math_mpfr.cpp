// Directed-rounding MPFR transcendental backend for strict interval evaluation.

#if defined(__FAST_MATH__)
#error "excgrid strict interval evaluation requires IEEE floating-point semantics"
#endif

#include "excgrid/interval/certified_math.hpp"

#include <cmath>
#include <cstdint>
#include <limits>

#ifndef EXCGRID_HAS_MPFR
#define EXCGRID_HAS_MPFR 0
#endif

#if EXCGRID_HAS_MPFR
// MPFR's intmax_t setter declarations need the standard intmax_t typedefs
// visible before mpfr.h.
#include <inttypes.h>
#include <mpfr.h>

namespace excgrid::numeric::detail {
namespace {

constexpr mpfr_prec_t kPrecision = 128;

struct MpfrValue {
    mpfr_t x;
    MpfrValue() { mpfr_init2(x, kPrecision); }
    ~MpfrValue() { mpfr_clear(x); }
    MpfrValue(const MpfrValue&) = delete;
    MpfrValue& operator=(const MpfrValue&) = delete;
};

bool GetBounds(const mpfr_t valueDown, const mpfr_t valueUp, double& lower,
               double& upper) noexcept {
    lower = mpfr_get_d(valueDown, MPFR_RNDD);
    upper = mpfr_get_d(valueUp, MPFR_RNDU);
    return !std::isnan(lower) && !std::isnan(upper) && lower <= upper;
}

bool UnaryBounds(UnaryOp op, double x, double& lower, double& upper) noexcept {
    if (!std::isfinite(x))
    {
        return false;
    }
    MpfrValue in;
    MpfrValue down;
    MpfrValue up;
    mpfr_set_d(in.x, x, MPFR_RNDN); // exact for binary64 at 128-bit precision
    switch (op)
    {
    case UnaryOp::kExp:
        mpfr_exp(down.x, in.x, MPFR_RNDD);
        mpfr_exp(up.x, in.x, MPFR_RNDU);
        break;
    case UnaryOp::kExpm1:
        mpfr_expm1(down.x, in.x, MPFR_RNDD);
        mpfr_expm1(up.x, in.x, MPFR_RNDU);
        break;
    case UnaryOp::kLog:
        if (!(x > 0.0))
        {
            return false;
        }
        mpfr_log(down.x, in.x, MPFR_RNDD);
        mpfr_log(up.x, in.x, MPFR_RNDU);
        break;
    case UnaryOp::kLog1p:
        if (!(x > -1.0))
        {
            return false;
        }
        mpfr_log1p(down.x, in.x, MPFR_RNDD);
        mpfr_log1p(up.x, in.x, MPFR_RNDU);
        break;
    case UnaryOp::kAtan:
        mpfr_atan(down.x, in.x, MPFR_RNDD);
        mpfr_atan(up.x, in.x, MPFR_RNDU);
        break;
    case UnaryOp::kSqrt:
        if (!(x >= 0.0))
        {
            return false;
        }
        mpfr_sqrt(down.x, in.x, MPFR_RNDD);
        mpfr_sqrt(up.x, in.x, MPFR_RNDU);
        break;
    }
    return GetBounds(down.x, up.x, lower, upper);
}

bool RationalBounds(std::int64_t numerator, std::int64_t denominator, double& lower,
                    double& upper) noexcept {
    if (denominator == 0)
    {
        return false;
    }
    if (denominator < 0)
    {
        if (denominator == std::numeric_limits<std::int64_t>::min() ||
            numerator == std::numeric_limits<std::int64_t>::min())
        {
            return false;
        }
        denominator = -denominator;
        numerator = -numerator;
    }
    MpfrValue p;
    MpfrValue q;
    MpfrValue down;
    MpfrValue up;
    mpfr_set_sj(p.x, static_cast<intmax_t>(numerator), MPFR_RNDN);
    mpfr_set_sj(q.x, static_cast<intmax_t>(denominator), MPFR_RNDN);
    mpfr_div(down.x, p.x, q.x, MPFR_RNDD);
    mpfr_div(up.x, p.x, q.x, MPFR_RNDU);
    return GetBounds(down.x, up.x, lower, upper);
}

bool RationalPowerBounds(double x, std::int64_t numerator, std::int64_t denominator,
                         double& lower, double& upper) noexcept {
    if (!(x > 0.0) || !std::isfinite(x) || denominator == 0)
    {
        return false;
    }
    if (denominator < 0)
    {
        if (denominator == std::numeric_limits<std::int64_t>::min() ||
            numerator == std::numeric_limits<std::int64_t>::min())
        {
            return false;
        }
        denominator = -denominator;
        numerator = -numerator;
    }
    if (numerator == 0)
    {
        lower = 1.0;
        upper = 1.0;
        return true;
    }
    if (x == 1.0)
    {
        lower = 1.0;
        upper = 1.0;
        return true;
    }
    MpfrValue base;
    MpfrValue p;
    MpfrValue q;
    MpfrValue exponentDown;
    MpfrValue exponentUp;
    MpfrValue valueDown;
    MpfrValue valueUp;
    mpfr_set_d(base.x, x, MPFR_RNDN);
    mpfr_set_sj(p.x, static_cast<intmax_t>(numerator), MPFR_RNDN);
    mpfr_set_sj(q.x, static_cast<intmax_t>(denominator), MPFR_RNDN);
    mpfr_div(exponentDown.x, p.x, q.x, MPFR_RNDD);
    mpfr_div(exponentUp.x, p.x, q.x, MPFR_RNDU);
    // x^e increases in e for x>1 and decreases in e for 0<x<1.
    if (x > 1.0)
    {
        mpfr_pow(valueDown.x, base.x, exponentDown.x, MPFR_RNDD);
        mpfr_pow(valueUp.x, base.x, exponentUp.x, MPFR_RNDU);
    } else
    {
        mpfr_pow(valueDown.x, base.x, exponentUp.x, MPFR_RNDD);
        mpfr_pow(valueUp.x, base.x, exponentDown.x, MPFR_RNDU);
    }
    return GetBounds(valueDown.x, valueUp.x, lower, upper);
}

bool RealPowerBounds(double x, double exponent, double& lower, double& upper) noexcept {
    if (!(x > 0.0) || !std::isfinite(x) || !std::isfinite(exponent))
    {
        return false;
    }
    MpfrValue base;
    MpfrValue power;
    MpfrValue down;
    MpfrValue up;
    mpfr_set_d(base.x, x, MPFR_RNDN);
    mpfr_set_d(power.x, exponent, MPFR_RNDN);
    mpfr_pow(down.x, base.x, power.x, MPFR_RNDD);
    mpfr_pow(up.x, base.x, power.x, MPFR_RNDU);
    return GetBounds(down.x, up.x, lower, upper);
}

const CertifiedMathBackend kBackend{
    "mpfr-directed-v1", mpfr_get_version(), static_cast<std::uint32_t>(kPrecision), true,
    &UnaryBounds, &RationalPowerBounds, &RealPowerBounds, &RationalBounds};

} // namespace

const CertifiedMathBackend* MpfrDirectedBackend() noexcept { return &kBackend; }

} // namespace excgrid::numeric::detail
#else
namespace excgrid::numeric::detail {
const CertifiedMathBackend* MpfrDirectedBackend() noexcept { return nullptr; }
} // namespace excgrid::numeric::detail
#endif
