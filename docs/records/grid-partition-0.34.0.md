# Distance atom partition, Treutler-Ahlrichs radial map, and partition derivatives

This record carries three grid additions: an explicit atom-partition selector
with the internuclear-distance denominator and Treutler-Ahlrichs radius
adjustment, the Treutler-Ahlrichs M4 radial map, and the derivative-provider
terms that depend on the internuclear distance.  The legacy partition and radial
map stay the defaults, so existing calls produce the same grids.

## What changed

### Partition selector

`include/excgrid/grid_level.hpp` adds two public enums:

```cpp
enum class RadialMap : std::uint8_t {
    kMurrayHandyLaming = 0,
    kTreutlerAhlrichsM4 = 1,
};
enum class PartitionKind : std::uint8_t {
    kRadiusSumSsf = 0,
    kDistanceSsf = 1,
};
```

`GridParams::partition` selects the partition; its default is the old
`kRadiusSumSsf`.  `GridLevelDefinition::radialMap` selects a level's radial map;
its default is the old `kMurrayHandyLaming`.  `GridBuildRecord` now carries both
the used `partition` and the used `radialMap`.  A level-set build refuses with
`kInvalidArgument` if its used levels do not share one radial map, because the
record has one `radialMap` field.

The distance partition evaluates, for atom `a` and another atom `b`,

```
mu   = (r_a - r_b) / R_ab
k_ab = clamp((R_b - R_a) / (4 sqrt(R_a R_b)), -1/2, 1/2)
nu   = mu + k_ab (1 - mu^2)
s_ab = SSF degree-7 switch of nu / 0.64
w_a  = prod_{b != a} s_ab,   W_a = w_a / sum_c w_c
```

Its locality pruning is exact.  The maximum plateau threshold `m` over the
directed pairs present in the molecule is `o(+|k|max)`, where
`o(k) = 2 (0.64 + |k|) / (1 + sqrt(1 + 4 |k| (0.64 + |k|)))`.  With
`f = (1 + m) / (1 - m)`, an atom `d` has no effect on cell `c` when
`r_d >= f r_c`, cell `c` is exactly zero when `r_c >= f r_nearest`, a shell of
radius `r` needs only atoms with `R_ad <= (1 + f^2) r`, and the near-nucleus
shortcut applies only when `r_nearest <= (1 - m) R_nn / 2`, with `R_nn` the
nearest nuclear-neighbour distance.  For hydrocarbons `m = 0.724`,
`f = 6.25`, and the shell bound is `40 r`.

### Treutler-Ahlrichs M4 radial map

`RadialGrid::Create(pointCount, alpha, exponent, map)` accepts the map selector.
The M4 map is evaluated at unit scale with `theta_i = i pi / (N + 1)` and the
half-angle forms `1 + x = 2 cos^2(theta/2)`, `1 - x = 2 sin^2(theta/2)` to avoid
cancellation at both ends.  Points are returned innermost first, matching the
existing Murray-Handy-Laming order.

### Derivative provider

`MakeDerivativeScratch` takes the partition; the provider passes
`GridParams::partition` and each level's radial map.  For the distance
partition, every directed switch depends on `r_c`, `r_d`, and `R_cd`.  Its first
and second derivatives with respect to `(r_c, r_d, R_cd)` are accumulated in a
local three-slot frame and chained to the nuclear coordinates, including the
`R_cd` terms absent from the radius-sum partition.  The radius-sum evaluation
path and its scratch footprint are unchanged.

## Evidence

`tests/block_grid_partition_test.cpp`:

- `DistanceOwnerWeightMatchesDirectAllAtomEvaluation` builds methane, butane and
  a 50-atom chain with `kDistanceSsf` and compares every retained point's owner
  weight with an unrestricted all-atom reference (no locality pruning, no
  near-nucleus shortcut).  All checked points agree to `1e-15` relative; on the
  methane probe the maximum relative gap is `1.35e-16`.
- The existing radius-sum comparison and its fixtures are unchanged.

`tests/grid_derivs_test.cpp` and `tests/grid_derivatives_test.cpp`:

- Distance-partition partition weights sum to one over all owners at sampled
  points.
- First and second derivatives of the weight agree with central differences on
  hydrogen, hetero and jittered pairs; the first derivatives sum to zero over
  atoms under translation; one-atom and two-atom cases are covered, and the
  two-atom difference sees the internuclear-distance terms.
- The derivative provider with `kDistanceSsf` and with an M4 level agrees bit
  for bit with the direct evaluation, for first and second order as applicable.

`tests/radial_grid_test.cpp`:

- M4 points are positive, strictly increasing, innermost first, and match the
  closed form at both ends.
- One-centre Gaussian integrals over exponents 0.15, 0.3, 1, 10, 100, 300,
  903.17 and 1200 agree with `(pi/a)^(3/2)` to `1e-10` relative; the measured
  worst case on the 75-point grid is `1.0e-12`.

`tests/grid_level_test.cpp`:

- The build record carries the selected partition and radial map; an M4 level's
  retained atom-0 points lie on the M4 radial shells; mixed radial maps among
  used levels are refused with `kInvalidArgument`.

Local grid subset run: 49/49 tests passed.  A local PySCF 2.14 check on methane
with the def2-SVP basis, RHF density, and a 150 x 974 reference grid gave, for
the legacy 75 x 302 grid, electron-count error `+1.303e-3` and PBE energy error
`-3.144e-4 Eh`; for the distance partition with Treutler adjustment on the same
75 x 302 shells, `+9.011e-6` and `+2.028e-6 Eh`.  The maximum overlap matrix
error of the same grid fell from `7.220e-4` to `3.273e-5`.

## What remains

- The legacy partition and Murray-Handy-Laming map stay the defaults, and no
  shipped level definition selects M4 yet; callers opt in explicitly.
- The derivative provider remains Lebedev-only and uses the same four build
  overloads; custom angular rules still have no derivative provider.
