# The CUDA parity records

These JSON files are the parity harness's own records of the 0.25.0 acceptance
run.  They are evidence, not fixtures: the generating tests do not read them.
`cuda/tests/parity_bounds.txt` is the gate consumers use.

- `parity-primary-2026-12-13.json` — the gated primary run:
  100,000 points per functional, seed `0x5843475249445834`, both batch masks,
  both derivative tiers, gated against the committed bounds.
- `parity-held-out-2026-12-13.json` — a held-out sample, seed `0x51373034`,
  gated against the same bounds; it sets no ceiling.
- `parity-no-contraction-2026-12-13.json` — the contraction experiment: the
  device targets rebuilt with `--fmad=false -prec-div=true -prec-sqrt=true`,
  run with the gate off.  It is not the shipped configuration.
- `condition-probe-2026-12-13.json` — the one-ULP input response of the host
  evaluator at every named exception row's worst point, produced by
  `tools/cuda_condition_probe.cpp` from a target list generated from the
  primary record.  It is the attribution evidence for the exception paragraphs.

Machine facts, as the records state them: NVIDIA Quadro T1000 (compute 7.5),
NVCC 13.3.73, Visual Studio 2026 host compiler, a driver reporting CUDA 13.2,
SASS built for `sm_75`, CUDA translation units at C++20.

The held-out record legitimately exceeds two ceilings (see the record); it
sets no ceiling.  A record is regenerated only on the same class of machine
and only in a pull request that states what moved.  The bounds that govern the gate are
regenerated from a fresh measurement by `tools/gen_cuda_parity_bounds.py`;
see the CUDA section of `docs/maintainer-guide.md`.
