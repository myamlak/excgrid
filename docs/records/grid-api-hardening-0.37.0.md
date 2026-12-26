# Grid and XC public-contract hardening

This release adds the append-only public-contract items identified in the
v0.35.0 review.  It builds on the focused grid-input validation patch 0.36.1
and does not change the dense `BlockDerivatives` layout or the unchecked
`SizeOf` arithmetic.

## What changed

- **Provider concurrency contract (M-01).**  `GridDerivativeProvider` and
  both `CreateGridDerivativeProvider` factories document that one provider
  instance owns mutable scratch and is neither thread-safe nor re-entrant;
  independent providers over the same immutable geometry and parameters may run
  concurrently with independent output buffers.  A test runs two independent
  providers through `std::async` and compares both results with a serial run.
- **Checked XC input domain (M-02).**  `KernelStatus` appends
  `kRefusedOutOfDomain = 8`.  `ValidatePointDomain(inputs, required)` checks
  required-mask coverage, finite active inputs, non-negative spin densities
  and diagonal gradient invariants, and the normalized positive-semidefinite
  Gram condition `|sigmaAb| <= sqrt(sigmaAa) sqrt(sigmaBb)` with a 64-epsilon
  relative allowance; negative `sigmaAb` is accepted when the matrix is PSD.
  `XcFunctional::EvaluatePointChecked` calls the validator before the virtual
  `EvaluatePoint`, preserving capability refusals unchanged.  The legacy
  positional `XcFunctional::Evaluate` is marked deprecated.  Host batch
  evaluation records `kRefusedOutOfDomain` per point without writing that
  point's slots.  The CUDA batch kernels apply the same domain predicate,
  propagate per-point device statuses to non-resident callers and skip
  writing refused points.
- **Checked derivative sizes (M-03).**  `DerivativeStatus` appends
  `kRefusedSizeOverflow = 4` and `CheckedSizeOf(request, pointCount)` returns
  `kInvalidArgument` when a dense element-count product overflows
  `std::size_t`.  `BlockGridDerivativeProvider::Evaluate` uses the checked
  computation before indexing or writing and returns `kRefusedSizeOverflow`
  on overflow.  `SizeOf` keeps its existing unchecked body and contract.
- **Opt-in custom angular-rule validation (M-04).**  `AngularRuleView`
  documents caller-owned lifetime and validity; `ValidateAngularRule` checks
  finite unit nodes and finite weights summing to `4*pi` within a supplied
  tolerance, permits negative weights and never mutates or renormalizes the
  view.
- **Reproducibility map (M-05).**  `docs/reproducibility.md` maps each claim
  family to exact commands, oracle/tool pins, fixtures, expected result class
  and gate type; `README.md` links it and its quick-start example uses
  `ResolveFunctional` and `EvaluatePointChecked`.

**Binary ABI note.**  The new enum values are append-only, but the shared
library export surface gains `ValidatePointDomain`, `EvaluatePointChecked`,
`CheckedSizeOf` and `ValidateAngularRule`, and the CUDA batch launch wrappers
carry a status argument.  Pre-compiled consumers must rebuild against 0.37.0.

## Evidence

Local targeted runs (Linux GCC 15.2, C++23, strict warnings):

- `RadialGridTest`: 8/8; `BlockGridTest`: 8/8 including invalid-input
  equivalence, all-M4 unused-MHL control and `ValidateAngularRule`.
- `GridDerivativeProviderTest` plus `GridDerivativeSizeTest`: 27/27 including
  independent-provider concurrency and overflow refusal before writes.
- `GridLevelTest` / `GridDeriv*`: 40/40.
- `KernelTest` domain control and `ContractTest`: 15/15; host batch domain
  test passes.
- CUDA source changes were compile-checked locally with nvcc 13.3 (target
  sm_75, relocatable device compilation) and the host wrapper with g++; the CI
  `cuda-build` job performs compile/device-link validation only.  No GPU runtime
  execution is claimed.
