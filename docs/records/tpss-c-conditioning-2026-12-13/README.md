# tpss_c conditioning: a public deposit

This is the raw measurement bundle behind a conditioning finding about the TPSS correlation
functional: **the host kernel's own derivatives are ill-conditioned in part of the physical input
space, so that one or two units in the last place (ulp) of math-library noise move the sigma
derivatives by O(1) relative there.** It is deposited so that the finding can be checked and
regenerated independently, and it is intended as the first control of a per-functional conditioning
harness.

The bundle is a deposit, not a library release. The scripts reproduce the host experiments at the
excgrid revision named below; the results are that revision's measured record.

## Provenance

- Measured 2026-12-13, on Linux, GCC 13, x86-64 with FMA, against the generated exchange–correlation
  kernels of excgrid `39322cb` (version 0.24.0).
- The kernel outputs are the generated C++ sources (`generated/*.cpp`) built from that revision. The
  scripts instrument the elementary calls in those sources with a noise injector; they do not
  change any arithmetic of the kernels themselves.
- The measurement is host-side. No GPU was involved.

## Method

`scripts/src/noise.hpp` routes every `exp`, `log`, `pow`, `atan` and `sqrt` call in the generated
kernels through an injector that moves the result by a random amount in `[0, ±k]` ulp. The `k`
values are CUDA's documented maxima for those functions: `exp` 2, `log` 1, `pow` 2, `atan` 2,
`sqrt` 0. Eight noisy repeats per point give the **libm-noise envelope**: the spread of an output
under that input perturbation.

Samples (20,000 points each):

- **narrow**: per-channel density `rho` log-uniform in `[1e-10, 1e2]`, reduced gradient
  `s = |grad rho| / rho^(4/3)` uniform in `[0, 3]`, `tau = sigma/(8 rho) +` a log-uniform fraction
  of the uniform-gas `tau`;
- **wide**: the same, with `s` log-uniform in `[1e-3, 1e4]` (the density tails).

Reported per (functional, tier, component): worst relative spread, the 99.9th percentile, the median,
and the worst absolute spread. Relative values are measured where `|h|` is above the contract
floor (tier 1 `1e-14`, tier 2 `1e-12`) so that a cancellation-scale denominator is not reported as
a relative quantity.

The FMA experiment compares the same kernels built with contraction off (`-ffp-contract=off`)
against `-ffp-contract=fast -mfma`, same machine, no noise, and counts the points that exceed the
project's cross-compiler contract bars (tier 1 `max(1e-12|h|, 1e-14)`, tier 2
`max(1e-10|h|, 1e-12)`).

`scripts/run.sh <excgrid-checkout>` rebuilds and reruns every experiment (about five minutes on four
cores; tested at `39322cb`). The results in `results/` were produced by that script.

## The finding

Representative rows, quoted from `results/noise_narrow.txt` and `results/noise_wide.txt`
(envelope spread over eight noisy repeats; 20,000 points):

| functional, component | sample | median | p99.9 | worst |
| --- | --- | --- | --- | --- |
| becke88 vrhoB | narrow | 1.068e-15 | 3.478e-15 | 4.149e-15 |
| lyp vrhoB | narrow | 8.344e-16 | 4.113e-13 | 1.307e-11 |
| pbe_c vrhoB | narrow | 1.173e-14 | 3.817e-12 | 1.798e-10 |
| tpss_c vrhoB | narrow | 8.078e-14 | 4.475e-10 | 1.053e-08 |
| tpss_c vsigmaAa | narrow | 1.639e-14 | 1.333e+00 | 7.000e+00 |
| becke88 vrhoB | wide | 2.011e-15 | 4.963e-14 | 6.946e-14 |
| tpss_c vrhoB | wide | 6.843e-13 | 5.233e+04 | 6.053e+07 |
| tpss_c exc | wide | 7.104e-15 | 5.176e-02 | 5.568e-01 |

In plain terms: **1–2 ulp of math-library noise is enough to make tpss_c's sigma derivatives O(1)
wrong on about 8 % of the narrow sample**, and makes its `vrho` and `exc` relative values meaningless
in the large-gradient tail. The large spreads have integer-like ratios (5.000, 7.000 in
`results/tpss_c_switch_and_polarisation.txt`), which means the host value itself is a few ulp of a
cancelled sum and carries no correct digits there.

Two mechanisms are visible in the data:

- In the tail, `tau` approaches the von Weizsäcker limit `tau_W`, so `z = tau_W/tau` approaches 1.
  The TPSS correlation energy is constructed to vanish there for one-electron densities, so the
  energy is a cancellation.
- In the narrow sample the worst points are strongly spin-polarised. Excluding points with
  minority/majority density ratio below `1e-2` removes the `vsigmaAa` cases entirely: 1,565 points
  to 0 (`results/tpss_c_switch_and_polarisation.txt`).

The PKZB `max()` switch was tested as a candidate mechanism: of the 28 points within `1e-8` of the
switch, **none** shows a large spread (`results/tpss_c_switch_and_polarisation.txt`). The switch is
not the mechanism on this sample.

FMA contraction alone, with no injected noise, moves tpss_c's sigma derivatives by O(1) at 892 of
20,000 points and breaks the cross-compiler contract bar on `vrhoA` at 31 points
(`results/fma_narrow.txt`); becke88 moves by at most 8e-16 there. Contraction policy is
therefore load-bearing for tpss_c, and the arithmetic configuration belongs in any record that
quotes the kernel's numbers.

## What this deposit does not establish

- It is **one functional in one library revision on one machine**. It is not a field statement
  about density functionals; it is the seed of a survey.
- The point sample is this study's own generator, not a molecular ensemble. The envelope is a
  statement about sensitivity at sampled points, not a bound on any molecular calculation.
- Consequently **any relative bound on tpss_c is a statement about the sample, not about the
  kernel.** A contract bar that tpss_c passes on a small fixture does not generalise to these
  regions.
- The numbers say nothing about the second- and third-derivative tiers except that the envelope
  grows with the derivative order; the tier-2 rows in `results/` are reported for completeness.

## Files

- `scripts/run.sh` — rebuilds and reruns every experiment; takes the excgrid checkout as its
  argument.
- `scripts/src/noise.hpp` — the libm-noise injector.
- `scripts/src/driver.cpp`, `driver_wide.cpp` — the envelope at tiers 1 and 2 on the narrow and
  wide samples.
- `scripts/src/dump.cpp`, `dump_wide.cpp`, `scripts/compare_dumps.py` — the contraction-off against
  FMA comparison.
- `scripts/src/switch3.cpp` — the tpss_c `max()` switch and spin-polarisation breakdown.
- `scripts/src/tiers.cpp` — the second-derivative tier coverage listing.
- `results/*.txt` — the raw outputs quoted above.

## Digests (SHA-256)

```
7c12314b10c09a48f3c4928647ce1c99e82cbc862f9fb0fca3dc407d226805af  results/fma_narrow.txt
679b03295bdf48687d3383904a7b10851cd404ffb621b871c794b9c8c1b3079e  results/fma_wide.txt
f44c37b0df9386f2df4af97f70fca55a977bc17c69fe8f32f7720cc95ca8f4de  results/noise_narrow.txt
e999011324d56ff1dfec54ef2d507f508e6baf257d21f5f6f97cb1a13776b042  results/noise_wide.txt
1904014e270d5a31102783d62a0bb3725da78d39535ce0211f873ad89ab80cbe  results/second_tier_coverage.txt
74410a4443a5a5eb8a38e61e58982215656906b655abd34fa6dc6e4d664be58a  results/tpss_c_switch_and_polarisation.txt
b6da75cc6d0f78fd20ab1c661823acdc7d3ce0683a7b833ba7161050829e1926  scripts/compare_dumps.py
78b3967abbaf0f448f544141c740c6e4ea9e6f0e8ae6c32d9a16304170315286  scripts/run.sh
baf2fd67769fc6b41aba98b7923dc793c9fbd96182dcd844022efe4dff8278e4  scripts/src/driver.cpp
77ea2acd83c9a2f2e99e3d710219836c9d45aea5e793b7b05c345aad9176fa2d  scripts/src/driver_wide.cpp
3ba61b7960094dea9df14f5cee11969f49d64ae62526e149afc6716bf10e34dc  scripts/src/dump.cpp
98dee9c2d6f2ba77a185820f4d5cb160523834feca7b50b9648627272f3a58d7  scripts/src/dump_wide.cpp
029a4897372f73cedeebd94cf6f5c992684523335563fb187388180ea9fdf602  scripts/src/noise.hpp
61b9ef29094ee223912989a33eef9cd9b0d979c84561ba9fb718687f5a66034d  scripts/src/switch3.cpp
77a7e2178c2fd46958c8a5a6011a0f784216f1cb63f0b3fb707f9c20a42f7c4c  scripts/src/tiers.cpp
```

The script comments were re-worded for this deposit (internal labels removed); the code and the
measured outputs are unchanged.
