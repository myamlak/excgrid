# The XC third-derivative tier, 0.15.0

This record carries the interface contract, the generation plan and the evidence
for the third-derivative tier released in excgrid 0.15.0. The commands and
their exit codes are listed after the result tables; the contract itself is
`docs/kernel-api.md` §3, whose header of record is
`include/excgrid/kernel.hpp`.

## Interface contract

1. **Value.** For a point with m active components (the caller's mask
   intersected with `ThirdDerivativeMask()`, in identifier order) and K
   right-hand-side pairs (u_k, v_k),
   `contracted[k*m + i] = sum_{j,l} (d^3 e / dq_i dq_j dq_l) u_k[j] v_k[l]`,
   one value per active component per pair. TDDFT uses u = v; quadratic
   response uses u != v.
2. **Layout.** `rightHandSide` holds the pairs back to back,
   `[u_0(m), v_0(m), ...]`, size `2*K*m`; `contracted.size()` must be at least
   `K*m`. Anything else is `kRefusedUnsupportedCombination`. The pair form is
   the contract: the consumer evaluates the third-derivative expressions once
   per point per response pair and dots the resulting length-m vector with each
   nuclear direction. A one-direction form that returns the packed matrix
   `M_ij = sum_k T_ijk v_k` was considered and not adopted, because it would
   evaluate the same expressions once per direction; it is recoverable from
   the pair form with basis-vector pairs.
3. **Coverage.** `ThirdDerivativeMask()` is appended after the third entry
   point; its default is empty, which means no tier and an
   `kRefusedUnsupportedCapability` refusal. A component the functional reads but
   the tier does not cover is `kRefusedThirdDerivativeCoverage`.
   `UnspannedRequestComponents` serves unchanged.
4. **The first tier is unchanged.** `result` is filled exactly as
   `EvaluatePoint` fills it.
5. **Division of labour.** The sigma-curvature terms, the density chain rule and
   the spin coupling stay with the consumer; excgrid differentiates with respect
   to the components.
6. **Materialised tensor.** The generated tier fills the symmetric upper
   simplex: entry (i, j, k), i <= j <= k, over the active components in
   identifier order, at `k(k+1)(k+2)/6 + j(j+1)/2 + i`. The shape carries 4
   (LDA), 35 (GGA) and 84 (meta-GGA) entries; this release ships the 4- and
   35-entry tiers. The contracted entry point is taken from this tensor, so the
   two cannot disagree. The materialising entry point is evidence and debug
   only, outside the consumer guarantee surface: the hot path is the contracted
   entry, `ThirdDerivativeMask()` reports that contracted tier, and the
   materialising twin is served for the same components.
7. **Coverage is a per-functional tranche.** The 0.15.0 masks are nonempty for
   exactly `slater`, `vwn5`, `becke88`, `pbe_x`, `pbe_c`, `lyp` and the
   composites `pbe`, `pbe0` and `b3lyp` (every term covered). Every other
   registry name publishes an empty mask and is refused with
   `kRefusedUnsupportedCapability`: `svwn`, `spw92`, `vwn3`, `pw92`, the PW91
   and PBE-variant exchange kernels (`pw91_x`, `revpbe_x`, `rpbe_x`, `mpw91_x`,
   `pbesol_x`) and their one-term recipes (`pw91`, `revpbe`, `rpbe`, `mpw91`,
   `pbesol`), `pw91_c`, `p86` and the recipes built on them (`b3pw91`,
   `mpw1pw91`, `b3p86`), `bhandhlyp`, `tau_x`, `tpss_x`, `tpss_c` and `tpss`.
   Two of those are complete recipes — `svwn` (slater + vwn5) and `bhandhlyp`
   (becke88 + lyp) — and need only their evidence rows, not generator work, to
   join a later tranche. A later tranche adds a name only with its own
   finite-difference and Libxc rows, plus a SymPy row once the planned
   derivative probe exists. The second tier is unaffected and remains shipped
   for every functional.
8. **Version.** The schema stays major 1 and goes to minor 1.1; the library
   release is 0.15.0.

## Generation

The tier is emitted from the same `xc_defs/*.ey` definitions as orders 1 and 2.
`ExThirdDerivativeEntries` in `xc_defs/excgrid_generate.ys` plans one entry per
triple through a cached second-derivative program per ordered variable pair and
one mapped symbolic differentiation, ordering radical-carrying variables first.
The third differentiation composes two chain maps — the first direction's
derivative tags and the second direction's both appear in the second program —
and either map alone silently drops the mixed terms that depend on the third
variable; `tests/third_derivative_test.cpp` checks the contraction against a
second difference of the order-1 kernel as well as against the analytic second
tier, which is how that omission was caught.
`ExThirdTensorIndex` places the entry in the packing above; because the index
depends only on the three components, a narrow tier's tensor is a prefix of a
wider one's.

A triple that contains a hand-supplied second pair is one derivative of that
closed form, not a third differentiation of the raw energy, so the corner
behaviour the second tier was repaired for is preserved. The closed forms use
the stable `asinh` ratios; yacas carries no derivative rule for those opaque
symbols, so `ExRewriteHelperDerivs` supplies the chain rule and
`AsinhOverXDeriv2X2` (with an exact series below z = 1e-2) is the one new
helper. The closed form writes `x asinh(x)` as `x^2 AsinhOverX(x)`, because the
third derivative divides `asinh(x)` by `sqrt(sigma)` and the raw form prints as
`log(1+x)`, which rounds to 0 below x = 1e-16 — a finite error at the corner;
the differentiated closed form then goes through the same radical guard walk as
the generated programs.

The third function carries its own sigma guard. The generator shifts a
vanishing sigma radicand by `SigmaGuard = 1e-300`, invisible above sigma =
1e-284; the third differentiation produces `s^4` chains of the guarded radical
(`s = sqrt(sigma + guard)`), and `s^4 = 1e-600` underflows to 0/0. The third
function therefore declares `SigmaGuard = 1e-45` (invisible above sigma =
1e-29); the second tier keeps 1e-300, on which its documented corner holes
depend. With both, every served third tier is finite at an exactly zero
gradient, and the σ-derivative ladder is flat from sigma = 0 through 1e-30.

The third differentiation does not run on the expanded second expression. The
generator's chain rule is one partial derivative of the whole expression per
mapped atom, so an expanded second expression costs atoms x size to
differentiate: VWN5's third function first grew to 5.5 MB in eight statements of
560-807 KB, and clang-format 22.1.3 exhausted memory on that file alone (20.9 GB
peak, reproduced with nothing else running). `ExThreeAddress` therefore rewrites
a pair's second-derivative reduced expression into a size-bounded three-address
form — a subexpression whose printed C++ form would exceed `athreeAddressBound`
(a small printed-length bound set in `excgrid_generate.ys`) becomes a named
temporary, everything smaller stays inline — once per ordered pair, and the
cached program is differentiated instead; each declaration then costs one small
derivative. **The second tier is emitted from
the same form**, so its largest statement (63 KB in VWN5 before) is now small
too; a compact kernel keeps its statements and only the over-bound
subexpressions gain tags, and tag numbering may shift when they do (cosmetic).
The rewrite preserves the order of every operation, but it does not leave
every value bit-identical: a pin-migration audit measured 3,573 of the 12,512
materialised second-derivative entries moving, by at most 1.44e-12 relative,
and three `tau_x` entries at guard points halving from values around 4e34.
Those guard values sit where the analytic second derivative is zero; they are
a property of the guard's own cancellation and are recorded as such. The
program lists are Push-built and the tag sets are associations, because with
thousands of declarations the bookkeeping itself had been quadratic (a 929 s CPU
VWN5 run that produced nothing). `tools/regenerate.py` refuses a file holding a
single statement over 64 KiB, so a regression of the normal form fails by name
at generation time instead of as a formatter out-of-memory. Measured on the
development machine, serial: VWN5 85.2 s through the driver before the second
tier was normalized (raw third-tier output 5.80 MB -> 2.44 MB, every statement
at most 712 characters); PBE correlation completed in 179 s at 2.2 GB peak
Yacas memory where the pre-fix pipeline held 13 GB without finishing. The final
serial numbers for both normalised tiers are in `docs/maintainer-guide.md`.

## Evidence

### Libxc `eval_xc(deriv=3)`

`tools/verify_third_derivatives.py` compares every served third-tier
functional (the six kernels and the `pbe`, `pbe0`, `b3lyp` composites) entry by
entry at the verification points, with a tolerance of 1e-8 — relative where the
reference exceeds 1e-12, absolute below — and asserts that every functional
outside the tranche is refused by name. At an exactly zero gradient the
sigma-derivative entries are not comparable: Libxc's own kxc formulas are
singular there and answer artefacts (a 1e40 scale, or a finite value that is
not the limit), so those entries are counted as corners and never as passes.
The kernel's corner value is the true limit — it is the same from sigma = 0
through 1e-30, and it matches Libxc's gamma -> 0+ values — and the continuity
test pins it. Before using Libxc as an oracle the script checks its own
partial-array assembly against a directional difference of Libxc's analytic
second tensor, so a green run cannot be an artefact of two identically wrong
layouts. The tranche has no named variant: every served entry is an oracle
match. Every other registry name — 24 in all, the entries and recipes listed
in the coverage item included — has no third-tier oracle row because it
refuses the tier by name, and the refusal check asserts that all 24 do.

| Functional | Entries compared | Worst error | Corner entries |
|---|---|---|---|
| slater | 72 | 7.4e-14 | 0 |
| vwn5 | 72 | 2.6e-15 | 0 |
| becke88 | 444 | 1.9e-13 | 186 |
| pbe_x | 444 | 4.0e-12 | 186 |
| pbe_c | 444 | 8.5e-13 | 186 |
| lyp | 444 | 1.0e-13 | 186 |
| pbe | 444 | 2.5e-12 | 186 |
| pbe0 | 444 | 1.8e-12 | 186 |
| b3lyp | 444 | 1.6e-13 | 186 |
| 24 other names | — | refused by name | — |

Worst error is the script's rule (relative above a reference of 1e-12,
absolute below); the 186 corner entries per GGA functional are the six
zero-gradient points times the 31 sigma-involving entries, and 1,302 corner
entries are reported in total.

### Central difference of the analytic second tier

`tests/third_derivative_test.cpp` checks every served functional's third
contraction against
`[second(q + h v) u - second(q - h v) u] / (2h)` with three direction pairs,
u != v, at a generic point. The same file checks the contraction against the
materialised tensor, the back-to-back pair layout, the refusal paths, the
coverage reports, the b3lyp composition, and the Slater closed form.

| Check | Parameters | Result |
|---|---|---|
| `TheContractionIsTheDerivativeOfTheSecondTier` | K=3 pairs, u != v, h=1e-4, tolerance 1e-5 max(1, |difference|) | every served name passes |
| `TheContractionIsTheSecondDifferenceOfTheFirstTier` | h=1e-3, tolerance 1e-4 max(1, |second difference|) | every served name passes |

### Finiteness

At an exactly zero gradient every served third tier is finite. The two
families whose second tier diverges there — `mpw91_x`'s sigma-sigma curvature
and `p86`'s total-gradient curvature, with their recipes — are outside the
0.15.0 third-tier tranche and refuse by name, so there is no third-tier corner
hole to report in this release. The second tier keeps its documented holes.

| Check | Result |
|---|---|
| `TheZeroGradientCornerIsAnOrdinaryPointOfTheTier` (nine served names, finite at sigma = 0 and equal to the sigma = 1e-30 neighbour) | passes |
| becke88 corner ladder, rho = 0.05: (rhoA,sigmaAa,sigmaAa) = -2709.504 and (sigmaAa,sigmaAa,sigmaAa) = -5.7456e4 from sigma = 0 through 1e-30 | flat; equals Libxc's gamma -> 0+ values |

## Acceptance before the tag

- Release and Debug full suite green, with the new tier covered by
  `tests/third_derivative_test.cpp` and `tests/asinh_over_x_test.cpp`.
- `python tools/check_freshness.py` green; `python tools/regenerate.py --check`
  green; `python tools/regenerate_test.py` green.
- The zero-warning Doxygen gate green.
- `python tools/verify_third_derivatives.py` green on the Linux oracle leg.
- The generated per-kernel times recorded in `docs/maintainer-guide.md`, and
  the CI freshness job's timeout and invocation adjusted from them without
  weakening the gate.
- One public pull request, squash-merged with the version bump in its tree,
  then tag `v0.15.0` on the merge commit.
