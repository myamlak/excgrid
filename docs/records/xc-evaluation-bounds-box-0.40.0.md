# Box evaluation bounds with certified transcendental backends (0.40.0)

This release adds a nonzero-input-box interval evaluator for the shipped
closed-shell interval-tier programs, together with a directed-rounding MPFR
transcendental backend and explicit provenance.  A consumer can bound the
energy density, its first derivatives and its second derivatives over density
and gradient-invariant boxes rather than only at a zero-width point.

## What changed

- `XcEvaluationBoundsBox(functional, numeric::Interval rho,
  numeric::Interval sigma)` returns `XcEvaluationBoxBounds`, a struct derived
  from the six-interval `XcEvaluationBounds` (`energyDensity`, `vRho`, `vSigma`,
  `fRhoRho`, `fRhoSigma`, `fSigmaSigma`) and carrying `provenance` with
  `intervalProgramVersion`, `transcendentalBackend` and
  `transcendentalBackendVersion`.
- The input intervals must be finite and ordered with `rho.lo > 0` and
  `sigma.lo >= 0`; a reversed interval, a box reaching or crossing zero
  density, a negative sigma, an unresolved low-density tail, a non-finite
  input or a non-finite result returns `kInvalidArgument`.  Points are never
  clamped or silently dropped.  Unknown names return `kUnknownFunctional`,
  known names without a closed-shell interval program return `kUnsupported`,
  and an unknown or unbuilt transcendental backend returns the new
  `kMathBackendUnavailable`, as documented in `docs/kernel-api.md`.
- `XcTranscendentalBackend` selects the backend:
  - `kPlatformLibm` (the three-argument default) keeps the existing platform
    contract: host libm values widened by 8 ulps for `exp`, `log`, `log1p`,
    `expm1`, `atan` and real `pow`, and by 2 ulps for `sqrt`.  It is a tested
    platform contract, not a universal theorem, and remains the backend of
    `XcPointEvaluationBounds`.
  - `kDirectedMpfr` evaluates every transcendental operation with MPFR
    directed rounding at 128-bit precision and converts each endpoint to
    binary64 in the matching outward direction.  A
    `CertifiedInterval` coefficient type (`src/interval_mpfr.hpp`) reuses the
    existing generated interval programs and `Taylor2` derivative machinery
    through `Taylor2IntervalTraits`, without touching generated kernels or
    codegen inputs.  Basic arithmetic uses the existing outward-rounded
    binary64 operations.  The backend is compiled when CMake option
    `EXCGRID_WITH_MPFR=ON` (linking the system MPFR library); when it is not
    built, requests return `kMathBackendUnavailable`, and
    `XcTranscendentalBackendAvailable`/`XcTranscendentalBackendVersion`
    report availability and version (for example `mpfr-4.2.2-directed`).
- A four-argument `XcEvaluationBoundsBox` overload selects the backend
  explicitly; `XcTranscendentalBackendAvailable` and
  `XcTranscendentalBackendVersion` expose the query surface.  A zero-width
  box with `kPlatformLibm` equals `XcPointEvaluationBounds`; with
  `kDirectedMpfr` the result is hulled with the platform point enclosure so it
  also contains the zero-width oracle.
- Supported names are the existing closed-shell interval tier: `slater`,
  `vwn5`, `vwn3`, `pw92`, `svwn`, `spw92`, `pbe`, `pbe_x` and `pbe_c`.
  The evaluator bounds the functional on caller-supplied boxes only;
  certified AO and density input boxes and overlap/transform enclosures remain
  the consumer's responsibility.
- The Linux GCC Release CI leg installs `libmpfr-dev` and configures
  `EXCGRID_WITH_MPFR=ON`; the existing default legs continue to build without
  MPFR and exercise the unavailable-backend refusal path.

## Evidence

- `tests/xc_remainder_test.cpp` adds box provenance and directed-backend
  tests: all nine functionals and six slots over deterministic boxes, nested
  boxes, fp32-style midpoint-radius boxes, zero-width equality/containment,
  sampled containment across 16 deterministic random boxes for all nine
  functionals, malformed domains/names, and the unavailable-backend refusal
  (`kMathBackendUnavailable`) when MPFR is not compiled.
- Local targeted run on Linux GCC 15.2.0 (C++23, `NDEBUG`, `-O0`,
  `-ffp-contract=off`):
  - without MPFR: `tests/xc_remainder_test.cpp` passes 38/38 tests;
  - with MPFR 4.2.2 (`EXCGRID_WITH_MPFR=ON`): `tests/xc_remainder_test.cpp`
    passes 38/38 tests; `tests/xc_spin_interval_test.cpp` passes 12/12 and
    `tests/xc_spin_remainder_test.cpp` passes 13/13;
  - `python tools/check_freshness.py` reports 39 inputs current and
    `python tools/gen_cuda_dispatch.py --check` matches its table;
  - Doxygen 1.18.0 builds the API reference with zero warnings.
