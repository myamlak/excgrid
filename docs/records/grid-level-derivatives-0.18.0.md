# The level-aware derivative provider

This record carries the 0.18.0 addition that lets the geometric derivative
provider differentiate a grid built with per-atom levels — the seam the
gradient path needs once a run's energy is evaluated on a levelled grid. The
gradient must use the same per-atom levels as the reported energy; qcx's
energy-reconstruction gate rejects a record whose energy and gradient describe
different quadratures.

## What changed

- `BlockGridDerivativeProvider::Create(geometry, params, levels, order)` and
  the public factory overload
  `CreateGridDerivativeProvider(geometry, params, levels, order)`: the counts
  come from the level set (an empty assignment span means the legacy level),
  the common parameters supply alpha, the radial exponent and the trim
  threshold.
- The provider holds one quadrature half per atom and recovers each block
  point's product-grid identity — radial index from the distance, angular node
  by alignment, accepted only when the position reproduces within 1e-12 —
  against its own atom's level. The legacy `Create(geometry, params, order)`
  path is unchanged in behaviour: every atom carries the same basis.
- The level-set resolver moved to one shared implementation
  (`src/grid_level_internal.hpp`) used by both `BlockGrid::Create` and the
  provider, so assignment validation (unique IDs, one entry per atom, no
  duplicates, no out-of-range indices, `kUnknownLevel`,
  `kAngularSizeUnavailable`) cannot drift between the two.

The level path takes its counts from the catalog, not from `GridParams`: an
atom assigned the legacy level gets `kLegacyGridLevelDefinition`'s 75 x 302
even when `params.radialPoints` differ, exactly as `BlockGrid::Create`'s level
overload builds it.

## Evidence

`tests/grid_derivatives_test.cpp`:

- `ProviderWithLevelsAgreesWithTheDirectComputation`: a mixed grid (atom 0 at
  a 20 x 14 level, the others at the catalog's legacy level); the provider's
  coordinates and weight derivatives agree with the direct per-atom
  computation for every point of every block.
- `AParamsProviderRefusesALevelledGrid`: a provider built from the common
  parameters alone cannot describe the levelled grid; its blocks are refused
  with `kRefusedUndifferentiableGrid` — never a wrong derivative.
- `AnUntabulatedElementIsRefused` (shared with 0.17.0): the provider refuses
  Z = 47 by name.

Full local suite: 212/212 Release; zero-warning Doxygen gate.

## What remains

- The provider is Lebedev-only (`GridBasis` carries an `AngularGrid`); a
  caller-supplied angular rule has no derivative provider yet. qcx's
  symmetry-adapted rule path will drive that overload when it is consumed.
- qcx's end-to-end energy-reconstruction gate remains the consumer acceptance.
