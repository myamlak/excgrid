# Sparse block-local quadrature weight derivatives

This record carries the sparse first-order weight-derivative API for grid
consumers that contract per-point adjoints without materialising a dense
`pointCount x 3N` motion array.

## What changed

- `include/excgrid/grid_derivatives.hpp` adds the public aggregate
  `BlockSparseWeightDerivatives` (`pointOffsets`, `atomIndices`, `values`) and
  the virtual method `GridDerivativeProvider::EvaluateSparseWeights(block,
  nuclearCoordinateCount, derivatives)`.
- Each sparse row is CSR-like: `pointOffsets` has `pointCount + 1` entries,
  `atomIndices` lists every atom with a nonzero derivative component after the
  normalized-cell quotient rule and owner point motion, sorted ascending, and
  `values` holds three Cartesian derivatives per entry (nuclear-coordinate
  index `3 * atomIndices[e] + axis`).  Values include the radial and angular
  quadrature factor exactly as `BlockDerivatives::weightFirst` does.
- `src/grid_derivs.cpp` adds the internal sparse point path
  `EvaluatePointWeightSparse` and sparse first-order storage in
  `PointWeightDerivatives::firstAtoms` / `firstValues`, for both the
  radius-sum and distance-SSF partitions.  The dense second-order path is
  unchanged and still populates `weightSecond`.
- `src/grid_derivatives.cpp` implements
  `BlockGridDerivativeProvider::EvaluateSparseWeights` for grids built from
  params and from per-atom level sets, with the same buffer and identity
  refusals as `Evaluate`.  The caller owns the `BlockSparseWeightDerivatives`
  vectors; a provider reuses internal scratch behind its const interface and
  must not be shared concurrently.

**Binary ABI note.**  `GridDerivativeProvider` is an exported virtual
interface; adding the pure virtual `EvaluateSparseWeights` changes its vtable
and is not binary-compatible with already compiled providers or consumers.
Pre-compiled binaries must rebuild against 0.36.0.  `Evaluate` and `SizeOf`
are unchanged.

## Evidence

`tests/grid_derivatives_test.cpp` (49 tests in the grid derivative suites
passing locally):

- `SparseWeightsMatchDenseForBothPartitions` compares sparse and dense weight
  derivatives point by point on H2, asymmetric OH and jittered O/H/H
  geometries with `trimWeight = 0`, for both `kRadiusSumSsf` and
  `kDistanceSsf`, checks atom-index sorting, no zero sparse triples, the
  rigid-translation row sum per point and axis, and the exact zero pattern
  after expansion.
- `SparseWeightsMatchDenseForLevelSets` runs the same comparison on a
  two-level per-atom grid.
- `SparseWeightsLeaveSecondOrderDensePathIntact` creates a
  `DerivativeOrder::kSecond` provider, verifies the dense second derivative is
  populated and symmetric, and compares the sparse first derivative with the
  dense first derivative.
- `SparseWeightsUseTheSameRefusals` checks wrong-frame buffer, moved grid,
  out-of-range owner, short point/weight and trimmed-point refusals leave the
  caller output untouched.
- `SparseGradientMatchesFiniteDifferencesBothPartitions` and
  `SparsePrunedGradientMatchesFiniteDifferences` reconstruct the quadrature
  gradient from sparse rows and compare it with Richardson-extrapolated finite
  differences on both partitions, including a small pruned level.
- `SparseOutputStorageScalesWithSupportForLargeN` evaluates a 32-atom chain
  and checks the sparse output storage is smaller than the dense `3N` storage.
- `tests/package-consumer/grid.cpp` calls `EvaluateSparseWeights` through the
  installed public headers.

Peak-memory comparison on a 256-atom hydrogen chain (6144 points, width 768,
`4 x 6` quadrature, `tools/grid_sparse_memory_probe.cpp`):

| mode | dense values | sparse entries | peak RSS |
|---|---:|---:|---:|
| dense `Evaluate` | 4,718,592 | - | 41,800 kB |
| sparse `EvaluateSparseWeights` | 4,718,592 (not allocated) | 1,020 | 5,100 kB |

Commands: `/usr/bin/time -v ./grid_sparse_memory_probe dense 256 4 6` and
`/usr/bin/time -v ./grid_sparse_memory_probe sparse 256 4 6`; checksums
agree.  The CI sanitizer job covers the new sparse path under ASan/UBSan.

## What remains

The sparse API is first order only; second-order consumers continue to use
`Evaluate` with dense buffers.  Both atom partitions are supported, with no
change to the existing grid catalogue defaults.
