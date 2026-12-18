# The svwn third-derivative tier (0.28.2)

This record carries the registry fix that unlocks the third-derivative tier
for the `svwn` composite (Slater exchange plus VWN5 correlation).

## What changed

`kSvwnTerms` in `src/kernels_registry.cpp` passed `nullptr` in both terms'
third-derivative slots even though `SlaterExchangeThirdDerivatives` and
`Vwn5CorrelationThirdDerivatives` already exist.  `ThirdTierIsComplete()` in
`HybridFunctional` therefore returned false and `svwn` refused a third-tier
request through its empty `ThirdDerivativeMask` by name.

The two terms now carry their existing third-derivative kernels.  No new
kernel code or mathematics is added: `svwn`'s third tier is the same weighted
sum of its two term tensors as its first and second tiers, with the existing
packing width (two LDA components).  Its `ThirdDerivativeMask` becomes the
two-component density mask, equal to its `RequiredMask`.

## Evidence

`tests/third_derivative_test.cpp`:

- `kEveryThirdTieredName` gains `svwn` (12 names: the seven covered kernels
  slater, vwn5, becke88, sr_becke88_w033, pbe_x, pbe_c, lyp and the five
  composites svwn, pbe, pbe0, b3lyp, cam_b3lyp).  The derivative-of-second-tier
  contraction, materialised-tensor sum, second-difference-of-first-tier and
  zero-gradient corner tests now iterate over `svwn` as well.
- The coverage report test asserts `svwn`'s mask is two components wide and
  equals its required mask, and that the other uncovered names still refuse.

`tools/verify_third_derivatives.py` moves `svwn` from the refused-name list to
the Libxc oracle rows as the two-component LDA combination `LDA_X+VWN5`; every
other uncovered registry name remains in the refused list.  The numeric
contract covers tiers 1 and 2 only and its reference is unchanged.

Local runs: Windows MSVC Release ctest 257/257 on the v0.28.0 base; WSL gcc 15.2.0
`ThirdDerivativeTest` 11/11, including the now twelve-name loops with `svwn`;
`tools/verify_third_derivatives.py` passes with `svwn` 72 entries compared, 0
zero-gradient corners, worst 2.50e-14, and the refused tranche 23/23.  The CI
legs are the same full-suite and Libxc point checks as for every release.

## What remains

- The rest of tranche 2 (pw91_x/pw91_c, revpbe_x, rpbe_x, mpw91_x, pbesol_x,
  p86, vwn3, pw92) still needs its generated third-derivative kernels before
  its recipes become eligible; the mask rule needs no change.
- The consumer's TDDFT-gradient gate remains its own acceptance.
