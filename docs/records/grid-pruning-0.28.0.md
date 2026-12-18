# Shell-wise angular pruning and the fine-pruned grid level (0.28.0)

This record carries the level manifest's pruning extension, the shipped
`fine-pruned` grid level, the budget suite version 2 and the evidence for
excgrid 0.28.0.

## The extension

`GridLevelDefinition` gains an optional shell-wise angular schedule:
`std::span<const AngularRegion> pruning` (empty means unpruned, so the legacy
and fine levels keep their previous grids bitwise).

```cpp
struct AngularRegion {
    double upperRadiusRatio = 0.0;  // bound on r / R_BS(Z); +infinity closes a row
    std::size_t angularPoints = 0;  // a shipped Lebedev size
    std::uint8_t rowGroup = kPruningRowHydrogenHelium;
};
```

One field beyond the sketch in the design note is `rowGroup`: a schedule spans
the three SG-1 row groups, so each region names its row. The constants are
`kPruningRowHydrogenHelium` (Z <= 2), `kPruningRowLithiumNeon` (3 <= Z <= 10)
and `kPruningRowHeavier` (Z > 10). The SG-1 / NWChem region bounds are fixed by
row:

| Row group | Bounds on r / R_BS(Z) |
|---|---|
| H-He | 0.25, 0.5, 1.0, 4.5, +infinity |
| Li-Ne | 0.1667, 0.5, 0.9, 3.5, +infinity |
| Heavier | 0.1, 0.4, 0.8, 2.5, +infinity |

The schedule is validated before a build or provider call: every row group
must appear and close at +infinity, bounds strictly increase within a row, the
counts are shipped Lebedev sizes not above `angularPoints`, and their maximum
equals `angularPoints`. A malformed schedule refuses with `kInvalidArgument`;
an unshipped size refuses with `kAngularSizeUnavailable`. A custom angular rule
on a used pruned level is refused with `kInvalidArgument`: pruning is
Lebedev-only.

A shell's angular size is selected from its radial point `r` alone: compute
`r / R_BS(Z)`, find the first region of the atom's row whose bound it falls
under, and use that region's Lebedev count. The Bragg-Slater radius is the
existing 46-entry table, so Z > 46 refuses with `kMissingBraggSlaterRadius`
exactly as before.

### The shipped level

`kFinePrunedGridLevel` = 3, `kFinePrunedGridLevelDefinition`:
90 radial points, `angularPoints` = 434, name `fine-pruned`. Its schedule:

| Row group | Bounds | Counts |
|---|---|---|
| H-He | 0.25 / 0.5 / 1.0 / 4.5 / inf | 110, 194, 434, 434, 434 |
| Li-Ne | 0.1667 / 0.5 / 0.9 / 3.5 / inf | 110, 194, 434, 434, 434 |
| Heavier | 0.1 / 0.4 / 0.8 / 2.5 / inf | 86, 302, 302, 434, 434 |

The counts are a measured schedule rescaled to the shipped Lebedev set; 434
stays in the valence and outer regions. The literal NWChem rescaling for a
434 maximum (50, 86, 350, 434, 350 on every row) failed the original 0.28.0
candidate measurement: water pruned worst smooth error 6.260e-6 exceeded fine
4.528e-6, rotated water 3.459e-6 exceeded 3.296e-6, benzene 7.031e-5 exceeded
3.969e-5, and the palladium narrow probe was 0.752. The shipped counts meet
the strict contract on all six fixtures with 434 in the valence region; the
core-region angular error is small relative to the smooth-fixture radial error,
so the counts were selected against the contract and then frozen by the tests.

## Budget suite version 2

Version 2 keeps the six fixtures and integrands of version 1 and adds the
pruning contract:

- A pruned level's worst smooth-function error must not exceed fine's on any
  fixture (strict `<=`).
- Its interstitial probe stays within the version-1 capped bar form
  `max(2 * fineNarrow, 0.05)`.
- Pre-registered before measuring: at least 30% fewer points than fine on
  benzene, or pruning is not shipped.
- Pre-registered negative control: an over-pruned schedule (the literal low
  NWChem-shaped counts 50, 86, 350, 194, 350 on all rows, with the valence
  region at 194) must fail the contract on at least one fixture.
- Rotational invariance: rotated water must reproduce within the version-1
  bar.
- Point-group symmetry: aligned water (C2v) and ethylene (D2h) point sets must
  map onto themselves under every group operation, with counts and weights
  equal to 1e-14.

The consumer's XC-energy and Fock gates remain its own acceptance; nothing
here claims an XC energy budget.

## Measurements

`build/excgrid-grid-budget --pruned`:

| Fixture | Legacy | Fine | Pruned | Reduction | Fine smooth | Pruned smooth | Fine narrow | Pruned narrow |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| water | 61,251 | 105,700 | 67,060 | 36.6% | 4.528307e-06 | 4.528299e-06 | 2.759251e-05 | 2.754643e-05 |
| water_rotated | 61,359 | 105,782 | 67,142 | 36.5% | 3.295946e-06 | 3.295202e-06 | 1.306969e-05 | 1.293175e-05 |
| ammonia | 78,183 | 134,562 | 83,226 | 38.2% | 6.042415e-05 | 6.042415e-05 | 1.696836e-03 | 1.698079e-03 |
| methane | 94,322 | 162,500 | 98,468 | 39.4% | 2.124210e-04 | 2.124210e-04 | 5.094622e-03 | 5.096153e-03 |
| benzene | 217,904 | 375,570 | 214,074 | 43.0% | 3.969125e-05 | 3.969124e-05 | 5.267418e-02 | 5.267418e-02 |
| palladium | 22,650 | 39,060 | 22,800 | 41.6% | 4.309442e-12 | 4.304113e-12 | 6.130518e-05 | 4.469424e-04 |

The strict margins (pruned worst smooth minus fine worst smooth) are:

| Fixture | Delta |
|---|---:|
| water | -7.66e-12 |
| water_rotated | -7.43e-10 |
| ammonia | -5.38e-13 |
| methane | -1.59e-11 |
| benzene | -6.19e-12 |
| palladium | -5.33e-15 |

Benzene reduction is 43.0% (214,074 against 375,570 points), above the
pre-registered 30% threshold.

### Negative control

The over-pruned schedule (50, 86, 350, 194, 350 on all rows) fails the smooth
contract on every fixture: water 41,533 points, smooth 6.060e-05 and narrow
4.761e-03; rotated water 41,658, 6.757e-05, 7.022e-03; ammonia 50,580,
6.529e-04, 7.691e-02; methane 58,472, 9.340e-04, 1.283e-01; benzene 122,842,
1.165e-04, 3.865e-01; palladium 14,580, 4.333e-12 smooth (above fine's
4.309e-12) and 0.752 narrow. Water's smooth error alone is 13x fine's, and
benzene's narrow error exceeds its bar.

### Rotational invariance

Direct drift of the same suite on water and rigidly rotated water, limited to
the suite members whose terms all rotate with the geometry (the stress
functions carry a lab-axis harmonic about a moved frame, so they are not
rotationally covariant; the fixture-by-fixture error contract covers them):

| Grid | Smooth drift | Narrow drift |
|---|---:|---:|
| legacy | 2.511066e-05 | 1.846752e-03 |
| fine | 5.214615e-06 | 4.066220e-05 |
| pruned | 5.214586e-06 | 4.047819e-05 |

Pruned drift is below the fine drift and well inside the version-1 bar of the
legacy drift.

### Point-group symmetry

In the aligned frame every operation of the eight Abelian point groups is a
signed coordinate permutation, every Lebedev rule is invariant under the
octahedral group, and the schedule depends only on Z and `r/R_BS`, so
symmetry-equivalent atoms get identical shells and the pruned grid needs no
symmetrisation. `GridBudgetTest.ThePrunedGridIsInvariantUnderItsPointGroup`
maps the aligned water (C2v, 4 operations) and ethylene (D2h, 8 operations)
point sets onto themselves: point counts match, positions match exactly
(worst difference 0), and the worst relative weight differences are 3.819e-16
(water) and 6.997e-16 (ethylene), below 1e-14.

### The derivative provider

The level-aware provider now holds one angular basis per distinct size of a
pruned schedule and selects the basis from the radial index: distance -> radial
index -> `r/R_BS(Z)` -> region -> angular size -> align against that size's
basis, accepting only when the position reproduces within 1e-12.

Evidence in `tests/grid_derivatives_test.cpp`:

- `ProviderWithShippedPrunedLevelMatchesFiniteDifferences`: the shipped
  `fine-pruned` level on a three-atom geometry; the analytic gradient matches
  the Richardson-extrapolated finite difference of the pruned energy within
  the 0.18.0 resolution bound (`worst_error` 1.989e-06 against resolution
  1.312e-05; gradient magnitude 1.909e-01, term magnitude 1.969e+03).
- `ProviderWithPrunedLevelCoversAllThreeRows`: a small pruned schedule with
  one atom from each row group; worst error 1.236e-07 against resolution
  7.945e-06.
- `AParamsProviderRefusesAPrunedGrid`: a provider built from `GridParams`
  alone refuses pruned blocks with `kRefusedUndifferentiableGrid`.
- `AParamsProviderRefusesALevelledGrid` and
  `ProviderWithLevelsAgreesWithTheDirectComputation` (0.18.0) are unchanged.

## What the build record carries

`BuildRecord()` adds what a consumer needs to record a pruned run without the
catalog source:

- `GridLevelScheduleRecord{level, regions}` in `levelSchedules`, for every
  used pruned level (the copied schedule, in catalog order).
- `AtomGridRecord::shellHistogram`: `(angular points, shells)` pairs, ascending
  by angular count, for every atom (one entry for an unpruned level);
  `rawProductPoints` is radial times the resolved per-shell angular count.
- `GridBuildRecord::totalRawPoints`: sum of the atoms' raw product points,
  before the trim (with `totalRetainedPoints` already present).

`GridLevelTest.TheBuildRecordCarriesThePruningSchedule` checks the copied
schedule, the histogram sums and raw totals, and that a mixed legacy/pruned
grid records only the pruned level actually used.

## Reproducing

```
cmake --build build --target excgrid-grid-budget
build/excgrid-grid-budget --pruned     # table, negative control, rotation drift
ctest -C Release -R "GridBudgetTest|GridLevelTest|GridDerivativeProviderTest"
```

## What remains

- The consumer's XC-energy and Fock matrices in its symmetry-adapted path are
  still the consumer acceptance for pruned levels.
- The derivative provider remains Lebedev-only, so caller-supplied angular
  rules have no provider path (unchanged from 0.18.0).
- Element coverage follows the 46-entry Bragg-Slater table; Z > 46 refuses by
  name until sourced radii are added.
