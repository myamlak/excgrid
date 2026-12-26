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
  refusals as `Evaluate`.

**Binary ABI note.**  `GridDerivativeProvider` is an exported virtual
interface; adding the pure virtual `EvaluateSparseWeights` changes its vtable
and is not binary-compatible with already compiled providers or consumers.
Pre-compiled binaries must rebuild against 0.36.0.  `Evaluate` and `SizeOf`
are unchanged.

## Evidence

`tests/grid_derivatives_test.cpp` (46 tests in the grid derivative suites
passing locally):

- `SparseWeightsMatchDenseForBothPartitions` compares sparse and dense weight
  derivatives point by point on H2, asymmetric OH and jittered O/H/H
  geometries with `trimWeight = 0`, for both `kRadiusSumSsf` and
  `kDistanceSsf`, and checks the rigid-translation row sum per point and axis.
- `SparseWeightsMatchDenseForLevelSets` runs the same comparison on a
  two-level per-atom grid.
- `SparseWeightsLeaveSecondOrderDensePathIntact` creates a
  `DerivativeOrder::kSecond` provider, verifies the dense second derivative is
  populated and symmetric, and compares the sparse first derivative with the
  dense first derivative.
- `SparseWeightsUseTheSameRefusals` checks wrong-frame buffer refusal, moved
  grid refusal and trimmed-point refusal leave the caller output untouched.

## What remains

The sparse API is first order only; second-order consumers continue to use
`Evaluate` with dense buffers.  Both atom partitions are supported, with no
change to the existing grid catalogue defaults.
