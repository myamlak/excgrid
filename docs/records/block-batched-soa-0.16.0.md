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
| (filled by the measured run) | | | | |

## What remains

- The generator-emitted batch loops (the shared expression helper plus one
  scalar and one batch function per LDA/GGA kernel, with the freshness gate
  covering both) are the follow-up patch; this release's batch route already
  removes the per-point virtual call and the per-point AoS packing.
- The tau tier's batch route and the device seam (the same SoA field order as
  POD views) are later Q-652 increments.
