# D4 dispersion specification: test, records and scripts (2026-12-14)

This deposit holds the specification test and the measurement records behind the
accompanying D4 dispersion specification manuscript. It is a record deposit, not a
library release. The library is excgrid at version 0.26.7 (tag `v0.26.7`).

## Contents

- `specd4/` — the specification test: an implementation written from the model
  equations and the specification appendix only, with its inputs
  (`d4_element_probe.json`, `dispersion_fixtures.json`,
  `dftd4_4.3.1_derivatives.json`) and its recorded outputs `spec_test.json` and
  `grad_test.json`. `fetch_data.sh` downloads the dftd4 v4.3.1 and multicharge
  tables it reads.
- `measurement/` — measurement scripts and records: the excgrid D4 probe driver,
  the frequency and Hessian scripts, the high-coordination stress record and the
  Hessian timing driver.
- `measurements/` — the timing record, the PR #410 and tad-dftd4 comparison
  records, the realistic-chemistry energy record and the v0.26.1 test log.
- `methane/` — the methane-dimer frequency records and the grid-check records and
  scripts.
- `figures/` — the data and scripts behind the element figure and the
  realistic-chemistry table.
- `supplement/` — the stationary-point water- and methane-dimer frequency records,
  their scripts and the standalone timing table.
- `tools/` — the timing, realistic-chemistry, tad-dftd4 comparison and
  claims-check drivers.

Every record names the tool versions and inputs it was measured with; the main
record-level provenance is excgrid 0.26.3 (tag `v0.26.3`); the 0.26.4, 0.26.5,
0.26.6 and 0.26.7 releases change only this deposit's paper-side scripts and the
version string, not the library code. The measurements also used dftd4 v4.3.1
and multicharge at the commit pinned in `specd4/fetch_data.sh`.

## Running the specification test

From `specd4/`:

```
sh fetch_data.sh
python3 -I check_spec.py --data data --probe d4_element_probe.json \
    --fixtures dispersion_fixtures.json --oracle dftd4_4.3.1_derivatives.json \
    --out spec_test.json
```

The output is `spec_test.json`; the recorded values are the ones in this deposit.
The gradient test is:

```
python3 -I grad_spec.py --specd4 . --fixtures dispersion_fixtures.json \
    --oracle dftd4_4.3.1_derivatives.json --out grad_test.json
```

`specd4/README.md` describes both tests. `specd4/verify_record.py` compares a
fresh run with the recorded `spec_test.json`.

## Digests

`SHA256SUMS` lists the SHA-256 digest of every file in this deposit. The digest of
`spec_test.json` and `grad_test.json` covers the LF bytes, as recorded by
`.gitattributes`.
