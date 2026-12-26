# Grid input validation and MHL radial scale checks

This patch closes the two malformed-input gaps found in the release review of
the grid construction path.  It adds no public API shape change.

## What changed

- `RadialGrid::Create` validates the Murray-Handy-Laming scale and exponent
  before evaluating the quadrature: `alpha` must be finite and strictly
  positive and `exponent` positive.  After either radial map is evaluated,
  every generated node and weight must be finite and strictly positive;
  failures return `kInvalidArgument` without publishing a partial grid.  The
  unit-scale Treutler-Ahlrichs M4 map continues to ignore `alpha`.
- A shared `ValidateGridInputs(geometry, params)` gate runs before quadrature
  allocation in all four `BlockGrid::Create` overloads and both
  `CreateGridDerivativeProvider` factories.  It refuses a non-empty geometry
  requirement violation (empty geometry is now an explicit
  `kInvalidArgument`), atomic numbers outside 1..118, non-finite nuclear
  coordinates, non-finite or negative `trimWeight`, zero `blockTarget` and an
  unsupported partition.  `trimWeight = 0` remains valid.
- A valid element outside the 46-entry Bragg-Slater table still returns
  `kMissingBraggSlaterRadius` from the build and provider paths.
- `include/excgrid/grid.hpp`, `include/excgrid/geometry.hpp` and
  `docs/kernel-api.md` document the input contract and the radial output
  postcondition.

## Evidence

- `tests/radial_grid_test.cpp`: 6 tests pass, including zero, negative, NaN and
  positive/negative infinity MHL `alpha`, an overflow-scale exponent, and the
  M4 map with an ignored non-finite `alpha`.
- `tests/block_grid_test.cpp`: 6 tests pass, including NaN/positive/negative
  infinity/negative `trimWeight`, `blockTarget = 0`, unsupported partition,
  non-finite coordinate on each axis, invalid atomic numbers, empty geometry,
  valid one-atom and linear geometries, valid `trimWeight = 0`, and the same
  invalid inputs across all four `BlockGrid::Create` overloads and both
  provider factories.
- Existing radial, grid-level, grid-derivative and provider tests remain green;
  targeted local runs: 24/24 `GridDerivativeProviderTest`, 40/40
  `GridLevelTest`/`GridDeriv*`, and the unchanged reference radial grids.
