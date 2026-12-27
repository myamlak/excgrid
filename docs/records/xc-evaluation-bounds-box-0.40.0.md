# Box evaluation bounds with directed transcendental backend (0.40.0)

This release adds a nonzero-input-box interval evaluator for the shipped
closed-shell interval-tier programs, together with a directed-rounding MPFR
transcendental backend, exact rational powers, and explicit provenance.  A
consumer can bound the energy density, its first derivatives and its second
derivatives over density and gradient-invariant boxes rather than only at a
zero-width point.

## What changed

- `XcEvaluationBoundsBox(functional, numeric::Interval rho,
  numeric::Interval sigma, const XcEvaluationBoundsOptions& options = {})`
  returns `XcEvaluationBoxBounds` (an alias of `XcEvaluationBounds`).  The six
  aggregate fields `energyDensity`, `vRho`, `vSigma`, `fRhoRho`, `fRhoSigma`
  and `fSigmaSigma` remain first; `provenance` is appended with a default.
- `XcEvaluationBoundsProvenance` records `intervalProgramVersion`,
  `transcendentalBackend`, `transcendentalLibraryVersion`, `precisionBits`,
  `correctlyRoundedTranscendentals`, `ieeeArithmeticContractVerified` and
  `certificateCapable`.  The strict route records `mpfr-directed-v1`, the MPFR
  library version, 128 precision bits and true for the correctness fields; the
  explicit legacy route records `libm-8ulp-empirical`, zero precision bits and
  false for the certification fields.
- `XcMathBackend` selects `kRequireMpfrDirected` (the default) or
  `kLibmPlatformContract`; `XcEvaluationBoundsOptions` carries the choice.
  `XcEvaluationBoundsBox` defaults to the strict MPFR route and never falls back
  to libm.  Without MPFR or with a failed IEEE binary64 gate it returns
  `kMathBackendUnverified`.  The three-argument legacy `XcPointEvaluationBounds`
  overload keeps the platform-libm route and records a non-certified
  provenance; an options overload selects the strict backend for point bounds.
- Refusals are distinct `ErrorCode` values: `kInvalidBox` (non-finite,
  reversed or malformed box), `kOutOfDomain` (non-positive lower density,
  negative sigma or intermediate domain failure), `kNonFiniteResult`
  (non-finite intermediate or result), `kUnknownFunctional`, `kUnsupported`
  (including `pbe_x` in the closed-shell box API), `kInvalidArgument` (invalid
  backend option) and `kMathBackendUnverified`.  Points are never clamped or
  silently dropped.
- The supported closed-shell box names are `slater`, `vwn5`, `vwn3`, `pw92`,
  `svwn`, `spw92`, `pbe` and `pbe_c`.  `pbe_x` and spin-resolved/total-spin
  PBE remain outside this `(rho, sigma)` box API; `pbe_x` returns
  `kUnsupported` from the box call.
- `include/excgrid/interval/certified_math.hpp` defines the private scoped
  backend hook used by `Interval`; `src/certified_math_mpfr.cpp` implements the
  MPFR directed backend for `exp`, `expm1`, `log`, `log1p`, `atan`, `sqrt`,
  exact rational powers and arbitrary represented binary64 exponents.
  `Interval` arithmetic and `Taylor2` continue to be reused.  A strict scope
  poisons NaN products in `Interval::operator*` and marks denominator intervals
  that cross zero out of domain instead of masking them.
- `powr` and `PowTaylorRational` carry exact `std::int64_t`
  numerator/denominator ratios; strict rational powers and derivative
  coefficients use directed MPFR rational division (`mpfr_set_sj`/`mpfr_div`)
  rather than a half-ULP bracket around a rounded double exponent.  `sqrt` of a
  `Taylor2<Interval, N>` routes through the rational `1/2` path.
- The TierInterval generator wraps every emitted transcendental argument in
  `Num(...)` in `xc_defs/excgrid_interval_generate.ys` and
  `xc_defs/excgrid_interval_spin_generate.ys`; `generated/lda_energy.hpp`,
  `generated/pbe_energy.hpp`, `generated/spin_lda_energy.hpp` and
  `generated/spin_pbe_correlation.hpp` were regenerated.  `tools/regenerate.py`
  rejects generated interval headers containing an unwrapped transcendental
  call or missing the `numeric::sqrt(Num(0.378469910464e2))` wrapper.
- The strict route checks the runtime binary64 arithmetic contract (IEEE
  binary64, round-to-nearest, gradual underflow), rejects compilation under
  `__FAST_MATH__`, and builds with source-level `-fno-fast-math
  -frounding-math` on GCC/Clang alongside the existing contraction policy.
  CMake option `EXCGRID_ENABLE_MPFR_CERTIFIED_MATH` enables the MPFR/GMP link
  and exposes `EXCGRID_HAS_MPFR=1`; the Linux GCC Release CI leg installs
  `libmpfr-dev` and enables it.  Default builds keep the standard-library
  baseline and exercise the `kMathBackendUnverified` refusal.

## Evidence

- `tests/xc_remainder_test.cpp` covers point and box enclosures for all
  supported names, degenerate strict box/point equality slot by slot, the
  VWN3/VWN5 scalar-constant wrapper regression against the long-double oracle,
  deterministic random strict boxes against the high-precision oracle, distinct
  domain/interval/name refusals, strict-default provenance, the explicit
  non-certified libm route, low-density/subnormal refusal and NaN-product
  poisoning in a strict scope.
- `tests/xc_math_backend_test.cpp` tests the MPFR backend special values,
  invalid domains, exact rational bounds including `-8/5`, `-1/6` and `-19/5`,
  exact rational powers, checked integer derivative arithmetic, and the
  generated-header `Num(...)` wrapper freshness check.
- Local targeted run on Linux GCC 15.2.0 (C++23, `NDEBUG`, `-O0`,
  `-ffp-contract=off`):
  - with MPFR 4.2.2 (`EXCGRID_ENABLE_MPFR_CERTIFIED_MATH=ON`):
    `tests/xc_remainder_test.cpp` plus `tests/xc_math_backend_test.cpp` pass
    (48 tests from 17 suites);
  - without MPFR (`EXCGRID_HAS_MPFR=0`): the same suites pass (48 tests from
    17 suites) and strict boxes return `kMathBackendUnverified`;
  - `tests/xc_spin_interval_test.cpp` (12 tests) and
    `tests/xc_spin_remainder_test.cpp` (13 tests) pass;
  - `python tools/regenerate.py --check --only
    lda_interval,pbe_interval,spin_lda_interval,spin_pbe_correlation` matches
    the generator sources and validates the `Num(...)` wrappers;
  - `python tools/check_freshness.py` reports the updated manifest current,
    `python tools/gen_cuda_dispatch.py --check` matches its table and Doxygen
    1.18.0 reports zero warnings.
