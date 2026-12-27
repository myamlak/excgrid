# Grid input validation and MHL radial scale checks

This patch closes the two malformed-input gaps found in the release review of
the grid construction path.  It adds no public API shape change.

## What changed

- `RadialGrid::Create` validates the Murray-Handy-Laming scale and exponent
  before evaluating the quadrature: `alpha` must be finite and strictly
  positive and `exponent` positive, and a point count whose `+ 1` would wrap
  is refused with `kInvalidArgument`.  After MHL evaluation, every generated
  node and weight must be finite and strictly positive; an arithmetic
  overflow or underflow returns the appended `ErrorCode::kNumericalFailure`
  without publishing a partial grid.  The unit-scale Treutler-Ahlrichs M4 map
  continues to ignore `alpha` and `exponent`.
- A shared `ValidateGridInputs(geometry, params, usesMhl)` gate runs before
  quadrature allocation in all four `BlockGrid::Create` overloads and both
  `CreateGridDerivativeProvider` factories.  It refuses a non-empty geometry
  requirement violation (empty geometry is now an explicit
  `kInvalidArgument`), atomic numbers outside 1..118, non-finite nuclear
  coordinates, non-finite or negative `trimWeight`, zero `blockTarget` and an
  unsupported partition.  MHL-only parameters are checked only when an assigned
  radial grid uses MHL, and unassigned catalog levels are no longer built, so
  an all-M4 level-set assignment with unused invalid MHL parameters remains
  valid.  `trimWeight = 0` remains valid.
- A valid element outside the 46-entry Bragg-Slater table still returns
  `kMissingBraggSlaterRadius` from the build and provider paths.
- `include/excgrid/grid.hpp`, `include/excgrid/geometry.hpp` and
  `docs/kernel-api.md` document the input contract and the radial output
  postcondition.

## Evidence

- `tests/radial_grid_test.cpp`: 8 tests pass, including zero, negative, NaN and
  positive/negative infinity MHL `alpha` (`kInvalidArgument`), finite-input
  overflow/underflow producing `kNumericalFailure`, and the M4 map with
  ignored non-finite `alpha` and zero exponent.
- `tests/block_grid_test.cpp`: 7 tests pass, including NaN/positive/negative
  infinity/negative `trimWeight`, `blockTarget = 0`, unsupported partition,
  non-finite coordinate on each axis, invalid atomic numbers, empty geometry,
  valid one-atom and linear geometries, valid `trimWeight = 0`, the same
  invalid inputs across all four `BlockGrid::Create` overloads and both
  provider factories, and an all-M4 level set with unused invalid MHL
  parameters accepted while the same assignment on MHL is refused.
- Existing radial, grid-level, grid-derivative and provider tests remain green;
  targeted local runs: 24/24 `GridDerivativeProviderTest`, 40/40
  `GridLevelTest`/`GridDeriv*`, and the unchanged reference radial grids.
