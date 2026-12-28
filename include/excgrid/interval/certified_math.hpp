#pragma once

// Scoped transcendental-backend hook for the strict interval evaluation path.
// The provider interface has no MPFR types in public headers; the MPFR adapter
// lives in src/certified_math_mpfr.cpp.

#include <cstdint>

namespace excgrid::numeric::detail {

/// Unary operations covered by a certified math backend.
enum class UnaryOp : std::uint8_t {
    kExp,
    kExpm1,
    kLog,
    kLog1p,
    kAtan,
    kSqrt,
};

/// Host-side transcendental provider used by Interval operations when a strict
/// evaluation scope is active.
struct CertifiedMathBackend {
    const char* id; ///< Backend identifier, for example mpfr-directed-v1.
    const char* version; ///< Backend library version string.
    std::uint32_t precisionBits; ///< Precision used for directed endpoint evaluation.
    bool correctlyRounded; ///< Whether every operation is requested with directed rounding.
    /// Enclose a unary operation of an exactly represented binary64 input.
    bool (*unaryBounds)(UnaryOp op, double x, double& lower, double& upper) noexcept;
    /// Enclose x^(numerator/denominator) for positive x and an exact integer ratio.
    bool (*rationalPowerBounds)(double x, std::int64_t numerator, std::int64_t denominator,
                                double& lower, double& upper) noexcept;
    /// Enclose x^exponent for positive x and a represented binary64 exponent.
    bool (*realPowerBounds)(double x, double exponent, double& lower,
                            double& upper) noexcept;
    /// Enclose the exact rational numerator/denominator as a binary64 interval.
    bool (*rationalBounds)(std::int64_t numerator, std::int64_t denominator, double& lower,
                           double& upper) noexcept;
};

/// Sticky failure flags for one synchronous strict evaluation.
struct MathBackendState {
    const CertifiedMathBackend* backend = nullptr; ///< Active provider, null for legacy route.
    bool outOfDomain = false; ///< A domain precondition or intermediate domain failed.
    bool nonFinite = false; ///< An indeterminate or non-finite interval was produced.
};

inline thread_local MathBackendState* gActiveMathState = nullptr; ///< Current scope state.

/// Installs a math backend state for the duration of a synchronous evaluation.
class ScopedMathBackend {
  public:
    explicit ScopedMathBackend(MathBackendState& state) noexcept
        : previous_(gActiveMathState) {
        gActiveMathState = &state;
    }
    ~ScopedMathBackend() { gActiveMathState = previous_; }
    ScopedMathBackend(const ScopedMathBackend&) = delete;
    ScopedMathBackend& operator=(const ScopedMathBackend&) = delete;

  private:
    MathBackendState* previous_;
};

/// \returns The active backend for this thread, or null on the legacy route.
[[nodiscard]] inline const CertifiedMathBackend* ActiveBackend() noexcept {
    return gActiveMathState ? gActiveMathState->backend : nullptr;
}

/// Marks the current strict scope as having failed a domain condition.
inline void MarkOutOfDomain() noexcept {
    if (gActiveMathState)
    {
        gActiveMathState->outOfDomain = true;
    }
}

/// Marks the current strict scope as having produced an indeterminate result.
inline void MarkNonFinite() noexcept {
    if (gActiveMathState)
    {
        gActiveMathState->nonFinite = true;
    }
}

/// \returns The MPFR directed backend, or null when the build has no MPFR.
[[nodiscard]] const CertifiedMathBackend* MpfrDirectedBackend() noexcept;

} // namespace excgrid::numeric::detail
