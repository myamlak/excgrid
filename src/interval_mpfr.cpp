// Directed MPFR transcendental backend for CertifiedInterval.
// Compiled only when EXCGRID_WITH_MPFR is enabled.

#include "interval_mpfr.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <mpfr.h>
#include <string>
#include <string_view>

namespace excgrid::numeric::directed_mpfr {

namespace {

constexpr mpfr_prec_t kPrecision = 128;

class MpfrValue {
public:
    MpfrValue() noexcept {
        mpfr_init2(value_, kPrecision);
    }

    ~MpfrValue() noexcept {
        mpfr_clear(value_);
    }

    MpfrValue(const MpfrValue&) = delete;
    MpfrValue& operator=(const MpfrValue&) = delete;

    [[nodiscard]] mpfr_ptr Get() noexcept {
        return value_;
    }

    [[nodiscard]] mpfr_srcptr Get() const noexcept {
        return value_;
    }

private:
    mpfr_t value_{};
};

[[nodiscard]] bool IsOrderedFinite(double lower, double upper) noexcept {
    return std::isfinite(lower) && std::isfinite(upper) && lower <= upper;
}

[[nodiscard]] Interval NaNInterval() noexcept {
    const double nan = std::numeric_limits<double>::quiet_NaN();
    return Interval(nan, nan);
}

template <class Function>
[[nodiscard]] Interval MapMonotone(double lower, double upper, Function&& function) noexcept {
    if (!IsOrderedFinite(lower, upper))
    {
        return NaNInterval();
    }
    MpfrValue lowInput;
    MpfrValue highInput;
    MpfrValue lowOutput;
    MpfrValue highOutput;
    mpfr_set_d(lowInput.Get(), lower, MPFR_RNDN);
    mpfr_set_d(highInput.Get(), upper, MPFR_RNDN);
    function(lowOutput.Get(), lowInput.Get(), MPFR_RNDD);
    function(highOutput.Get(), highInput.Get(), MPFR_RNDU);
    return Interval(mpfr_get_d(lowOutput.Get(), MPFR_RNDD),
                    mpfr_get_d(highOutput.Get(), MPFR_RNDU));
}

[[nodiscard]] Interval PowerCorner(double base, double exponent) noexcept {
    if (base == 0.0)
    {
        if (exponent < 0.0)
        {
            const double inf = std::numeric_limits<double>::infinity();
            return Interval(inf, inf);
        }
        if (exponent == 0.0)
        {
            return Interval(1.0, 1.0);
        }
        return Interval(0.0, 0.0);
    }
    MpfrValue baseValue;
    MpfrValue exponentValue;
    MpfrValue lowOutput;
    MpfrValue highOutput;
    mpfr_set_d(baseValue.Get(), base, MPFR_RNDN);
    mpfr_set_d(exponentValue.Get(), exponent, MPFR_RNDN);
    mpfr_pow(lowOutput.Get(), baseValue.Get(), exponentValue.Get(), MPFR_RNDD);
    mpfr_pow(highOutput.Get(), baseValue.Get(), exponentValue.Get(), MPFR_RNDU);
    return Interval(mpfr_get_d(lowOutput.Get(), MPFR_RNDD),
                    mpfr_get_d(highOutput.Get(), MPFR_RNDU));
}

} // namespace

bool Available() noexcept {
    return true;
}

std::string_view Version() noexcept {
    static const std::string version = [] {
        return std::string("mpfr-") + mpfr_get_version() + "-directed";
    }();
    return version;
}

Interval Exp(double lower, double upper) noexcept {
    return MapMonotone(lower, upper, mpfr_exp);
}

Interval Log(double lower, double upper) noexcept {
    if (!(lower > 0.0))
    {
        return NaNInterval();
    }
    return MapMonotone(lower, upper, mpfr_log);
}

Interval Log1p(double lower, double upper) noexcept {
    if (!(lower > -1.0))
    {
        return NaNInterval();
    }
    return MapMonotone(lower, upper, mpfr_log1p);
}

Interval Expm1(double lower, double upper) noexcept {
    return MapMonotone(lower, upper, mpfr_expm1);
}

Interval Atan(double lower, double upper) noexcept {
    return MapMonotone(lower, upper, mpfr_atan);
}

Interval Sqrt(double lower, double upper) noexcept {
    if (lower < 0.0)
    {
        return NaNInterval();
    }
    return MapMonotone(lower, upper, mpfr_sqrt);
}

Interval Pow(double baseLow, double baseHigh, double exponentLow, double exponentHigh) noexcept {
    if (!IsOrderedFinite(baseLow, baseHigh) || !IsOrderedFinite(exponentLow, exponentHigh) ||
        baseHigh < 0.0)
    {
        return NaNInterval();
    }
    const double lowBase = std::max(baseLow, 0.0);
    const double bases[2] = {lowBase, baseHigh};
    const double exponents[2] = {exponentLow, exponentHigh};
    double low = std::numeric_limits<double>::infinity();
    double high = -std::numeric_limits<double>::infinity();
    for (const double base : bases)
    {
        for (const double exponent : exponents)
        {
            const Interval corner = PowerCorner(base, exponent);
            if (!corner.IsFinite())
            {
                return NaNInterval();
            }
            low = std::min(low, corner.lo);
            high = std::max(high, corner.hi);
        }
    }
    return Interval(low, high);
}

} // namespace excgrid::numeric::directed_mpfr
