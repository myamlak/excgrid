# The grid level manifest and the level-2 budget

This record carries the grid level manifest of Q-636/Q-655, the frozen fine
level, the build record, the Bragg-Slater refusal, and the budget experiment
that selected the fine level's counts. It ships with 0.17.0.

## The API

`GridLevelId` (stable, `uint16_t`), `GridLevelDefinition{id, radialPoints,
angularPoints, name}`, `AtomGridLevel{atomIndex, level}`, `GridLevelSet` — and
two level-aware `BlockGrid::Create` overloads, one over Lebedev sizes and one
over a caller's angular rule. An empty assignment span means the legacy level
for every atom; an explicit assignment must name exactly one entry per atom,
with no duplicates and no out-of-range indices. The level's `name` is
diagnostic; the ID is the record key and the actual counts are recorded
alongside it, so a later catalog edit cannot make an old run ambiguous.

The legacy path (`Create(geometry, params)`) keeps its own code path and its
output is unchanged; the level overloads share the per-atom construction,
trimming and re-batching, and `tests/grid_level_test.cpp` compares the empty
level set and an explicit legacy assignment against the legacy grid point for
point and weight for weight.

`BlockGrid::BuildRecord()` states the final grid: per atom the level ID, both
point counts, the raw radial x angular product and the retained points, plus
the block count, total retained points, re-batching target, trim threshold and
whether a caller-supplied angular rule was used.

The refusals, each by name:

| Condition | Code |
|---|---|
| Assignment names no definition | `kUnknownLevel` |
| Angular count not a shipped Lebedev size | `kAngularSizeUnavailable` |
| Malformed assignment (short, duplicate, out of range) | `kInvalidArgument` |
| Custom rule's size disagrees with a used level's angular count | `kInvalidArgument` |
| Element has no tabulated Bragg-Slater radius | `kMissingBraggSlaterRadius` |

The Bragg-Slater radius lookup now returns `std::optional`; there is no silent
1.0 A fallback. The refusal covers both the grid build and
`BlockGridDerivativeProvider::Create`. The table is Z = 1-46; CsF therefore
cannot build until sourced radii for Z > 46 land, which is the designed state
(the Q-655 answer asks for the refusal, not for invented entries).

## The budget contract

The Q-655 answer proposed an initial movement target,
`Delta_2[f] = |I_2[f] - I_1[f]| <= max(1e-12, 1e-8 |I_1[f]|)`, on a fixed
functional-independent suite, and required the first measurement to decide
whether the target is meaningful. It is not: the legacy level's own quadrature
error on the suite is 1e-5..1e-3 (below), so no candidate can move integrals by
less than the baseline's own error. The answer routes any change of target or
counts through an explicit owner decision; the owner decided on 2026-12-03,
after the six-fixture measurement below, for an **accuracy-first contract**:

- Per fixture, the fine level's worst-case smooth-function error against the
  analytic truth must not exceed the legacy level's. The factor is one — no
  threshold chosen after the fact.
- The interstitial probe (`displaced_narrow`) carries a capped bar instead:
  its fine-level error must not exceed max(2x the legacy error, 5%). Its error
  is dominated by where the radial shells happen to fall — the legacy error
  alone swings from 6.2e-5 to 1.9e-2 across the fixtures below — so strict
  non-regression is not a property any grid has on it. The cap still rejects
  catastrophic assignments.
- The movement `Delta_2` against level 1 is recorded, over every suite member,
  as information; it is not the gate.

`tests/grid_budget_test.cpp` asserts the contract on all six fixtures and the
wrong-level control; it runs in the routine suite in about 9 seconds.

## Suite version 1

Fixtures (Bohr; bond lengths from Angstrom with 1 A = 1.8897261 Bohr): water
O(0,0,0) H(0,0,1.8) H(1.7,0,-0.5); water_rotated, the same rotated by Rx(35) then
Rz(50); ammonia N-H 1.012 A tetrahedral; methane C-H 1.087 A tetrahedral;
benzene C-C 1.39 A, C-H 1.09 A, planar; palladium, one Pd atom.

Functions, per fixture: normalized Gaussians `(zeta/pi)^(3/2)
exp(-zeta |r - R_A|^2)` with zeta in {0.1, 1.0, 10.0} on every atom; the
positive mixture 0.7 g(zeta=10, R_0) + 0.3 g(zeta=0.1, R_1); the sign-changing
mixture 0.8 g(zeta=1, R_0) - 0.2 g(zeta=1, R_last); the three real harmonics
about the last atom's frame, `2z'^2 - x'^2 - y'^2`, `x'^2 - y'^2`, `x' z'`,
times the zeta = 1 envelope on atom 0; and the narrow Gaussian zeta = 50 at the
midpoint of atoms 0 and 1.

Every member has an exact integral: a normalized Gaussian to its coefficient,
and a Gaussian envelope times a harmonic polynomial about a frame F to the
harmonic evaluated at the Gaussian's centre minus F (the mean-value property of
harmonic functions). The harmonic frames sit off-axis deliberately: about the
Gaussian's own centre, or about a symmetry axis, a harmonic integrates to
zero, and a relative budget on a zero integral measures only noise.

## The measurement

All-level-fine row for the frozen fine level, `90 x 434` (the full matrix, all
ten candidate pairs, is `excgrid-grid-budget --matrix`):

| Fixture | Level-1 points | Fine points | Legacy smooth | Fine smooth | Fine/legacy | Legacy narrow | Fine narrow | Movement (all) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| water | 61,251 | 105,700 | 1.84e-5 | 4.53e-6 | 0.25 | 6.19e-5 | 2.76e-5 | 8.95e-5 |
| water_rotated | 61,359 | 105,782 | 1.54e-5 | 3.30e-6 | 0.21 | 1.91e-3 | 1.31e-5 | 1.90e-3 |
| ammonia | 78,183 | 134,562 | 1.88e-4 | 6.04e-5 | 0.32 | 1.91e-2 | 1.70e-3 | 1.71e-2 |
| methane | 94,322 | 162,500 | 6.27e-4 | 2.12e-4 | 0.34 | 4.15e-2 | 5.10e-3 | 3.50e-2 |
| benzene | 217,904 | 375,570 | 4.64e-5 | 3.97e-5 | 0.86 | 2.89e-2 | 5.27e-2 | 8.16e-2 |
| palladium | 22,650 | 39,060 | 5.87e-10 | 4.31e-12 | 0.007 | 4.47e-4 | 6.13e-5 | 5.08e-4 |

Three findings drove the outcome:

1. **The product quadrature is essentially exact; the molecular error is the
   Becke partition.** Single-atom palladium has no fuzzy-cell competition:
   its smooth-suite error is 5.9e-10 at the legacy counts, and changing the
   angular size alone moves its integrals by 1e-14. The multi-atom fixtures'
   1e-5..1e-3 errors are partition sampling of the diffuse functions.
2. **Angular 434 is the lever; radial 75-120 is flat.** At fixed radial, 434
   reduces the worst smooth error 2-3x against 350 on water, ammonia and
   benzene; at fixed angular, radial counts from 75 to 120 change the worst
   error by tens of percent at most. The contract rejects every 350 pair and
   the 75-radial pair on benzene (worst-case 1.5x to 3.2x the legacy error);
   `90 x 434` is the only tested pair that does not regress on any fixture.
3. **The narrow interstitial probe is point-placement luck, not convergence.**
   Its legacy-level error swings 30x with a rigid rotation of water and reaches
   4% on methane. It stays in the suite as a recorded movement and a capped
   non-catastrophe bar, never as strict non-regression.

## The wrong-level control

Pre-registered: the interstitial probe on water_rotated. The correct
assignment (fine everywhere) has error 1.3e-5 against a control budget of
1e-4. The wrong assignments both exceed the correct error tenfold: the legacy
level where the fine level is required is 1.9e-3 (146x), and `90 x 350` is
1.1e-3 (85x). `GridBudgetTest.AWrongLevelAssignmentIsCaught` asserts both
directions.

## Point reduction and the mixed case

The shape qcx's block-0 decision produces: atom 0 at the fine level, every
other atom at the legacy level.

| Fixture | Level-1 points | Mixed points | Mixed/level-1 | Mixed movement (all) |
|---|---:|---:|---:|---:|
| water | 61,251 | 76,051 | 1.24 | 4.47e-5 |
| water_rotated | 61,359 | 76,186 | 1.24 | 9.48e-4 |
| ammonia | 78,183 | 92,157 | 1.18 | 8.55e-3 |
| methane | 94,322 | 107,564 | 1.14 | 1.75e-2 |
| benzene | 217,904 | 230,583 | 1.06 | 4.08e-2 |
| palladium | 22,650 | 39,060 | 1.72 | 5.08e-4 |

Atom-wise retained points, water, all-fine: 35,212 / 20,424 / 20,415 (O, H1,
H2); every fixture's record is in the probe's matrix output, and each grid's
`BuildRecord()` reports its own counts.

## Reproducing

```
build/excgrid-grid-budget --matrix      # the full fixture x candidate matrix
build/excgrid-grid-budget --diagnose    # one candidate function by function
ctest -C Release -R GridBudgetTest      # the contract itself
```

## What remains

- qcx's end-to-end XC energy gate (the Q-655 answer's §6.7) is the consumer
  acceptance; nothing here claims an XC energy budget.
- The level-aware derivative provider shipped in 0.18.0:
  `CreateGridDerivativeProvider(geometry, params, levels, order)` recovers each
  block point's product-grid identity against its own atom's level quadrature,
  so the gradient path differentiates the same grid the energy was reported on
  (`docs/records/grid-level-derivatives-0.18.0.md`). A provider built from
  `params` alone still refuses a levelled block with
  `kRefusedUndifferentiableGrid`, never a wrong derivative.
- Sourced Bragg-Slater radii for Z > 46 are needed before CsF and the heavier
  fixtures can be added; the refusal is the designed state until then.
- The fine level was selected on this suite; a future suite revision is a new
  version with its own measurement, not an edit of this one.
