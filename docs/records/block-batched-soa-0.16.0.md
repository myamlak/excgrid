# The block-batched SoA route

This record carries the block-batched SoA interface of Q-652 and its evidence.
It ships with 0.16.0; the point API remains the semantic reference.

## The contract

`EvaluateBatch(const BatchPointInputs&, BatchPointOutputs&)` is one virtual
call over a uniform-mask SoA view:

- Seven fixed input arrays — rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb, tauA,
  tauB — of equal length; the mask applies to every point and must contain the
  functional's `RequiredMask()`; empty batches are valid no-ops.
- Eight output arrays and `pointStatus`, each of the batch's length.
- A successful point has all eight values written (unread derivatives as
  exact zero); a refused point's slots are untouched and its status carries
  the refusal — the point API's "a refusal is not a zero answer", per point.
- Structural failures (span lengths that disagree, or an uncovered mask)
  refuse the whole batch with `kRefusedUnsupportedCombination` before any
  output is written.
- Inside the one virtual call, the registry loops over the functional's static
  kernel pointers, so no virtual call sits in the point loop. Hybrid recipes
  accumulate their terms in registry order into per-point scratch and commit a
  point only when every term succeeded.
- The tau tier refuses the batch route with `kRefusedUnsupportedCapability`
  until its generator/adapter lands; it is never routed through a five-input
  shape.

## Parity

`tests/batch_test.cpp` asserts the two routes against each other **bitwise**
(`EXPECT_DOUBLE_EQ`): they call the same kernel functions on the same inputs,
so any difference is a routing or packing defect. It covers ten functionals —
`slater`, `vwn5`, `pw92`, `becke88`, `pbe_x`, `lyp`, `pbe_c` and the `pbe`,
`pbe0`, `b3lyp` recipes — at five points from closed shell to dilute, the
structural refusals (which must write nothing), the empty batch, and the tau
tier's named refusal.

## Benchmark

`tools/batch_bench.cpp` measures medians per point, packing included, at sizes
1…1024 for `slater` (LDA), `pbe_x` (GGA) and `pbe` (recipe). The acceptance is
"not slower": a ratio (point ns per point / batch ns per point) at or above one.

| Functional | Points | Batch ns/pt | Point ns/pt | Ratio |
|---|---:|---:|---:|---:|
| slater | 1 | 200.00 | 200.00 | 1.00 |
| slater | 4 | 150.00 | 175.00 | 1.17 |
| slater | 16 | 225.00 | 275.00 | 1.22 |
| slater | 64 | 231.25 | 281.25 | 1.22 |
| slater | 256 | 237.89 | 289.45 | 1.22 |
| slater | 1024 | 232.71 | 280.27 | 1.20 |
| pbe_x | 1 | 400.00 | 400.00 | 1.00 |
| pbe_x | 4 | 325.00 | 400.00 | 1.23 |
| pbe_x | 16 | 337.50 | 393.75 | 1.17 |
| pbe_x | 64 | 298.44 | 350.00 | 1.17 |
| pbe_x | 256 | 292.58 | 344.14 | 1.18 |
| pbe_x | 1024 | 296.19 | 341.70 | 1.15 |
| pbe | 1 | 1900.00 | 1600.00 | 0.84 |
| pbe | 4 | 1650.00 | 1575.00 | 0.95 |
| pbe | 16 | 1625.00 | 1625.00 | 1.00 |
| pbe | 64 | 1648.44 | 1679.69 | 1.02 |
| pbe | 256 | 1664.84 | 1726.17 | 1.04 |
| pbe | 1024 | 1656.15 | 1666.11 | 1.01 |

Measured 2026-12-03 on the development machine (MSVC Release x64, quiet
machine, medians of at least seven walks after a warm-up walk per arm).  The
LDA and simple-GGA kernels beat the point route at every size from four up
(1.15-1.23).  The `pbe` hybrid recipe is at parity from 16 points (1.00-1.04)
and below it for one and four points (0.84, 0.95): the batch route's fixed
per-call costs � the status array, the mask and length checks, the dispatch �
dominate when the walk is only one or four points of a three-term recipe.
The measured reading stands: "not slower" holds for the LDA/GGA step and for
hybrid recipes from 16 points up; the point route remains the better route at
tiny batch sizes.

## What remains

- The generator-emitted batch loops (the shared expression helper plus one
  scalar and one batch function per LDA/GGA kernel, with the freshness gate
  covering both) are the follow-up patch; this release's batch route already
  removes the per-point virtual call and the per-point AoS packing.
- The tau tier's batch route and the device seam (the same SoA field order as
  POD views) are later Q-652 increments.
