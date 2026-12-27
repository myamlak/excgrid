# Box evaluation bounds for fp32 XC input propagation (0.40.0)

This release adds a nonzero-input-box interval evaluator for the shipped
closed-shell interval-tier programs, so a consumer can bound the energy
density, its first derivatives and its second derivatives over density and
gradient-invariant boxes rather than only at a zero-width point.

## What changed

- `XcEvaluationBoundsBox(functional, numeric::Interval rho,
  numeric::Interval sigma)` returns `XcEvaluationBoxBounds`, an alias of the
  existing six-interval `XcEvaluationBounds`: `energyDensity`, `vRho`,
  `vSigma`, `fRhoRho`, `fRhoSigma` and `fSigmaSigma`.
- The input intervals must be finite and ordered with `rho.lo > 0` and
  `sigma.lo >= 0`; a reversed interval, a box reaching or crossing zero
  density, a negative sigma, a non-finite input or a non-finite result returns
  `kInvalidArgument`.  Unknown names return `kUnknownFunctional` and known
  names without a closed-shell interval program return `kUnsupported`, as in
  `XcPointEvaluationBounds`.
- The implementation feeds interval-valued `rho` and `sigma` into the existing
  generated interval programs through `Taylor2<Interval, 2>`, so every
  derivative coefficient is an outward-rounded enclosure over the whole box.
  A zero-width box returns the same values as `XcPointEvaluationBounds`; the
  point API is unchanged.  No generated kernel or codegen input changes.
- Supported names are the existing closed-shell interval tier: `slater`,
  `vwn5`, `vwn3`, `pw92`, `svwn`, `spw92`, `pbe`, `pbe_x` and `pbe_c`.
  The evaluator bounds the functional on caller-supplied boxes only;
  certified AO and density input boxes and overlap/transform enclosures remain
  the consumer's responsibility.

## Evidence

- `tests/xc_remainder_test.cpp` gains box containment and refusal tests:
  every sampled point evaluation in a box is enclosed slot by slot for all nine
  functionals and six slots, nested boxes remain nested, an fp32-style
  midpoint-radius box encloses its midpoint, zero-width boxes equal the point
  API, and malformed intervals, domains and names return the documented
  refusals.
- Local targeted run on Linux GCC 15.2.0 (C++23, `NDEBUG`, `-O0`,
  `-ffp-contract=off`): `tests/xc_remainder_test.cpp` passes 35/35 tests,
  including the existing 33 closed-shell interval and remainder tests;
  `python tools/check_freshness.py` reports 39 inputs current and
  `python tools/gen_cuda_dispatch.py --check` matches its table.
