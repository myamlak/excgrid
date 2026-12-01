# The D4 Hessian reconciled against Q-650

This record reconciles the formula-level findings of the Q-650 review against
the implementation, and records the evidence that the shipped D4 Hessian is
trustworthy for the consumer's derivative records. It ships with 0.15.1; the
reconciliation itself needed no formula change, so the two changes in this
release are evidence: the triple stream's observed accounting and the FD step
ladder.

## The three findings

The review read the design's prose, not the repository, and flagged three
expressions as inconsistent. Each is measured here against the source.

| Finding | Source evidence | Verdict |
|---|---|---|
| The ATM angular factor `0.375 N/P^5 + P^-3` with unsquared distances is dimensionally wrong | `src/d4.cpp:1085`: the numerator is built from `squaredAB`, `squaredBC`, `squaredCA`; the factor is the standard `1 + 3 cosθa cosθb cosθc` in its squared-distance form | Prose-only; the implementation carries the correct factor |
| The EEQ transverse block `A'' uuᵀ + (A'/r) T` double-divides by r under `T = (I − uuᵀ)/r` | `src/d4.cpp:2098-2110`: the block is `(f'' − f'/r) uuᵀ + (f'/r) I` = `f'' uuᵀ + (f'/r)(I − uuᵀ)`, and the caller passes `pairFirst/r` as the tangent (`src/d4.cpp:2149-2151`) | Prose-only; the implementation uses the correct form under the unscaled tangent `(I − uuᵀ)` |
| The triple coefficient block is six variables `(CN, q)` per atom, not a 4×4 | Pairs contribute their own four-variable block (`src/d4.cpp:2408-2429`); the triple block is assembled over the three pairs' variables by `AddTripleVariableSecond` (`src/d4.cpp:1969`), whose positions are the six atomwise `(CN, q)` and whose cross terms carry `E3/(4 C6_p C6_q)` | Prose-only; the 4×4 is the per-pair sub-block, and the triple block is the full six-variable one |

## Controls and bars

`tests/d4_hessian_terms_test.cpp` drops each named block in turn and requires
the Hessian to move by more than a hundred times the 1e-8 FD bar (1e-6) on the
fixture named for that block, with the energy and gradient bit-identical under
the drop. `tests/d4_hessian_test.cpp` asserts, on every case:

| Check | Bar | Measured worst |
|---|---|---|
| Analytic Hessian against the gradient FD, four-step ladder (8e-4, 4e-4, 2e-4, 1e-4 Bohr) | 1e-8 each | 7.6e-15 |
| Two-body chain against the same ladder | 1e-8 each | 2.9e-15 |
| Symmetry, `H = Hᵀ` | 1e-12 | 2.7e-20 |
| Translation invariance | 1e-12 | 1.3e-19 |
| Rotation invariance (0.7 rad about z) | 1e-12 (the review's bar is 1e-11) | below the printed resolution |

The ladder is the new evidence in this release: every case clears the same bar
at all four steps, so the agreement is not one step's coincidence.

## The triple stream

The evaluation materialises one triple record per pass and stores none. The
counter added here observes it: `D4TripleStream` reports the passes and the
peak number of live records, `tests/d4_scale_test.cpp` asserts a peak of one
and passes equal to the counted triples, and `tools/scale_record.cpp` prints
both for the X-T8 rows.

The X-T8 scale record (counted work, not timing; `excgrid-scale-record` at this
release):

| geometry | atoms | pairs | triples | rows | factors | solves | multiplies | coreB | scratchB | resultB | peakB | passes | peakLive |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| argon1000-gradient | 1000 | 499500 | 152004776 | 1001 | 1 | 1 | 334334333 | 127944000 | 16000000 | 24000 | 143968000 | — | — |
| argon300-hessian | 300 | 44850 | 4455100 | 301 | 1 | 901 | 9090300 | 11503200 | 1440000 | 6480000 | 19423200 | 4455100 | 1 |

The Hessian row's 901 solves are the adjoint plus three n charge solves, the
accounting the record was required to carry; the passes equal the counted
triples exactly, and the peak live record count is one.

## What a consumer can rely on

The shipped Hessian is the analytic derivative of the analytic gradient,
charge-relaxed through the constrained charge solve, with every named block
load-bearing under the drop controls and with the symmetry and invariance sum
rules at the bars above. The three Q-650 findings are resolved as prose-level;
no formula changed, and the release is a patch adding the evidence above.
