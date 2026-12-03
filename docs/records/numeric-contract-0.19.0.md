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

Fixture version 1: the five points of the SymPy second-derivative cross-check
(unchanged); boundary points at, below and above the generated kernels' input
guards (`rho + 1e-16` on each channel, the exact zero the guards exist for, and
`|grad|^2` at `SigmaGuard = 1e-300`); six log-spaced densities with a
consistent reduced gradient; spin-balanced, strongly polarized and
minority-channel sets; and an eight-point SplitMix64 extension with the fixed
seed `0x65786367726964`. Sigma entries are built from gradient vectors and
their dot products, so every point's sigma block is physically consistent
(positive semidefinite).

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

The first policy was `/fp:strict` on MSVC. Measured against the identical tree
with the policy calls removed, it cost up to 2.05x per call on the hybrid
recipe (`pbe` at 1024 points: 1.79e3 -> 3.67e3 ns/point), 1.53x on `pbe_x`,
and was neutral on `slater`; compile time was neutral (5.80 s vs 5.77 s on one
kernel TU). The owner decided on 2026-12-03 for the explicit MSVC default
instead: `/fp:precise` emits `vmulsd` + `vaddsd` (no contraction) under
`/arch:AVX2`, against `vfmadd213sd` under `/fp:contract` � verified by
disassembly of the generated code � and it keeps the per-call speed the
runtime-effectiveness rule protects. GCC and Clang keep `-ffp-contract=off`,
the leg where contraction is a real default. The harness gate is unchanged:
whatever the policy, every leg must land within the bars of the pinned
reference.

## Measurements

The first two-leg run — MSVC x64 Release against the GCC x86-64 Release
reference, harness version 1, 33 functionals x 33 points, contraction off on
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

Compile-time cost of the policy, measured on one kernel translation unit
(`vwn5_correlation.cpp`, `/O2`): 5.80 s with `/fp:strict`, 5.77 s without —
neutral. The per-call runtime cost of the policy is measured with the batch
benchmark against the same tree with the policy calls removed (the A/B
baseline); the result is recorded here when that run completes.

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
