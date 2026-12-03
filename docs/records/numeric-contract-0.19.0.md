# The numeric contract and the differential harness

This record carries Q-657: the cross-compiler numeric contract, the fixed
differential harness that measures it, and the floating-point contraction
policy the numerical targets compile under. It ships with 0.19.0.

## The contract

No bitwise identity is promised across MSVC, GCC, Clang, x86-64 or arm64: the
kernels call `pow`, `exp`, `log`, `sqrt`, `atan` and `erf` tens of thousands of
times, and those implementations are not one shared correctly-rounded library.
The contract is a per-quantity hybrid relative-plus-absolute bound against one
pinned reference leg:

| Quantity | Bound |
|---|---|
| XC point values (`exc`) and first derivatives | `max(1e-12 * abs(reference), 1e-14)` |
| XC second derivatives | `max(1e-10 * abs(reference), 1e-12)` |
| XC integrated energy | `max(1e-12 * abs(reference), 1e-10 Eh)` (with the integrated fixtures, below) |
| XC integrated gradient | `max(1e-11 * abs(reference), 1e-9 Eh/Bohr)` (with the integrated fixtures) |
| XC integrated Hessian | `max(1e-10 * abs(reference), 1e-8 Eh/Bohr^2)` (with the integrated fixtures) |
| D3/D4 dispersion energies | `max(1e-12 * abs(reference), 1e-10 Eh)` |
| D3/D4 dispersion gradients | `max(1e-10 * abs(reference), 1e-9 Eh/Bohr)` |
| D3/D4 dispersion Hessians | `max(1e-9 * abs(reference), 1e-8 Eh/Bohr^2)` |

ULP distances are computed and reported for every scalar as a diagnostic;
they are never a pass criterion (a global ULP ceiling is meaningless near
zero). A refusal on one leg and a value on another is a violation; two
refusals must carry the same name. Model-oracle offsets (the D4 CsF record,
say) are a different evidence class and never excuse compiler drift.

The first release of the harness covers the XC point tiers. The integrated
quantities and D3/D4 sections in the table are the harness's next version;
until they land they impose nothing, and this record says so rather than
implying coverage.

## The harness

`tools/numeric_contract.cpp` evaluates every registered functional
(`FunctionalNames()`) on the fixture at both derivative tiers and writes one
JSON document with exact hexfloat (`%a`) values:

- `fixture` — every point's seven components as hexfloats;
- `results` — one record per functional, tier and point: the status name, and
  on `kOk` either `exc` plus the seven first derivatives or the second
  derivative matrix's `components` and packed `upper` triangle.

The fixture is committed as exact values in
`tests/numeric_contract/fixture.txt` (one point per line, C99 hexfloats). It is
generated once by `--emit-fixture` from the version-1 generator in the harness
source and read, never re-generated, by every leg: constructing values with
`pow` per leg would leak libm differences into the fixture itself. The
document carries `fixture_sha256` (SHA-256 of the file's bytes), and the
comparison refuses a mismatch.

Fixture version 2: the five points of the SymPy second-derivative
cross-check (unchanged); boundary points at, below and above the generated
kernels' input guards (`rho + 1e-16` on each channel, the exact zero the guards
exist for, and `|grad|^2` at `SigmaGuard = 1e-300`); six log-spaced densities
with a consistent reduced gradient; spin-balanced, strongly polarized and
minority-channel sets; and an eight-point SplitMix64 extension with the fixed
seed `0x65786367726964`.

Two physical-consistency rules hold for every generated point, because a
comparison at unphysical inputs measures conditioning, not the compiler:

- sigma is built from gradient vectors and their dot products, so each point's
  sigma block is positive semidefinite;
- tau sits above the Pauli bound: `tau = tau_uniform_guess + sigma_channel /
  (8 (rho_channel + 1e-16))`, and the generated points' reduced gradients stay
  in [0.1, 1].

Version 1 violated both: its tau ignored `sigma/(8 rho)` and its random
extension drew gradient magnitudes independently of the density.  At the
unphysical corners the tau-tier outputs reached 1e50 and beyond, and the
first CI run caught it: the macOS arm64 leg disagreed with the x86-64
reference by 4% to 108% at exactly those points (the other thirteen legs
agreed).  The fix was the physical rule above — not a widened bar.  Fixture
version 2 keeps the boundary and log sets' guards and re-seeds only the
generated tau and gradient magnitudes.

## The reference leg

`tests/numeric_contract/reference/linux-gcc-release.json` is the reference:
linux-x86_64, GCC, Release, contraction off. It is regenerated only by an
explicit PR that explains the numerical movement. Until the CI leg on the
pinned image produces it, the committed file was generated locally on
Ubuntu (WSL, gcc 15.2.0) and its `compiler`/`revision` fields say so; the
first CI run of the harness on `linux-x86 gcc Release` is the check that the
committed reference matches that leg within the bars, and a mismatch is
resolved by regenerating and reviewing, not by widening a bar.

`tools/numeric_contract_compare.py --reference R --candidate C --fixture F`
implements the table above, verifies the fixture hashes, and exits non-zero on
any violation; `--summary` writes the per-functional JSON summary (count,
max absolute, max relative, max ULP, violations).

## The contraction policy

`excgrid-xc` and `excgrid-dispersion` compile with contraction off, per
target; the harness records the policy. This removes one
compiler/architecture-dependent source of expression-level variation; it does
not make `pow`, `exp` or `log` identical across legs.

The first policy was `/fp:strict` on MSVC. Measured with a one-off cross-build
probe (one fixed point evaluated 1e6 times through `FindFunctional`, the two
builds run interleaved) against the same tree with the policy calls removed,
it costs 1.90-1.96x per call on the hybrid recipe (`pbe`: 1.14-1.28e3 ->
0.60-0.65e3 ns/point), 1.34-1.40x on `pbe_x`, and is unresolved on `slater`
(the LDA kernel is dominated by dispatch overhead). Compile time was neutral
(5.80 s vs 5.77 s on one kernel TU). The batch benchmark's cross-build
medians were too noisy to certify (repeated sequences varied by 2-3x); its
numbers are sequence-internal ratios, not cross-build times, and the first
reading of the strict pair through it (2.05x on `pbe`) is superseded by the
probe's numbers. The owner decided on 2026-12-03 for the explicit MSVC
default instead: `/fp:precise` emits `vmulsd` + `vaddsd` (no contraction) under
`/arch:AVX2`, against `vfmadd213sd` under `/fp:contract` — verified by
disassembly of the generated code — and it keeps the per-call speed the
runtime-effectiveness rule protects. GCC and Clang keep `-ffp-contract=off`,
the leg where contraction is a real default: measured on x86-64 it costs
nothing (the two builds run interleaved at 1.0x on all three kernels — the
x86-64 baseline ISA has no FMA instructions to contract, so the flag takes
effect on the legs where contraction exists, arm64 and `/arch:AVX2`). The
harness gate is unchanged: whatever the policy, every leg must land within
the bars of the pinned reference.

## Measurements

The first two-leg run — MSVC x64 Release against the GCC x86-64 Release
reference, fixture version 2, 33 functionals x 33 points, contraction off on
both (24,387 compared values):

| leg | compiler | tier 1 max rel | tier 1 max ULP | tier 2 max rel | tier 2 max ULP | violations |
|---|---|---:|---:|---:|---:|---:|
| windows-msvc Release x64 | msvc 1951 | 2.73e-15 | 18 | 1.51e-15 | 8 | 0 |

The largest absolute second-derivative difference was 1.79e-7 on an entry
whose reference magnitude is ~1e3 (inside the relative bar); the hybrid bar
does the work it exists for — a 1.8e-7 relative difference on a ~1e-19 entry
is absorbed by the absolute floor and is not a finding. The worst entries sit
in `vwn5`, whose expression is built from `log` and rational powers, matching
the expected math-library ranking.

Costs, measured on the development machine (MSVC 19.51 x64, gcc 15.2.0
x86-64, quiet machine; the probe binaries' and both trees' flags verified in
their ninja files):

| Policy | Kernel | Per-call cost vs default |
|---|---|---:|
| MSVC `/fp:strict` | pbe | 1.90-1.96x |
| MSVC `/fp:strict` | pbe_x | 1.34-1.40x |
| MSVC `/fp:strict` | slater | ~1.0 (dispatch-dominated) |
| MSVC `/fp:precise` (adopted) | any | 1.0 by construction (the default flags) |
| GCC/Clang `-ffp-contract=off` | any (x86-64) | 1.0 (no FMA in the baseline ISA) |

Compile time: neutral (5.80 s vs 5.77 s per kernel TU).

## CI

Every leg job runs the harness after its tests and compares against the
committed reference; every leg is release-blocking, and each leg uploads its
JSON artifact. There is no per-leg exemption: a failure is a finding with the
functional, tier, point, component, hex values and ULP distance in the log,
not a flaky test to rerun.

## What remains

- The integrated energy/gradient/Hessian fixtures and the D3/D4 sections of
  the contract (harness version 2, with the dispersion geometries).
- The pinned CI image: the matrix currently runs `ubuntu-latest`; the
  reference's provenance lives in its metadata until the image is pinned by
  digest.
- The conversion-warning expansion from the Q-657 answer (§5): the warning
  sets are proposed there and are a separate measurable pass, not part of this
  landing.
