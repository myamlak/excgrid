# The dispersion operation-count records

This record carries the third stage of Q-659: the X-T8 operation counters,
threaded through the dispersion implementation at its real loop, factorisation
and solve sites, and the two committed scale records for the fixed argon
fixtures. It ships with 0.22.0 from revision `52033be`; the two records under
`tests/data/dispersion_counts/` were generated from that revision with MSVC
14.51.36231.0 in a Release build (`/O2`, `/fp:precise`).

The records are counts, not timings. No wall-clock, throughput, speedup or
cost-per-atom figure appears in the JSON or in this record (Q-659 §5): the
regression signal is an unexpected change in visited work, in a
factorisation's order, in a solve's order, or in peak bytes for the same
revision, model and fixture.

## The counter contract

`internal::DispersionOperationCounts` (in
`include/excgrid/internal/dispersion_counts.hpp`) is a per-evaluation counter
object. The counters are incremented where the work happens, never
reconstructed after the fact:

- `pairCandidates`, `pairCutoffRejects`, `pairTermsAccumulated`: the pair
  loops. A candidate is a pair the loop visited; a reject is a pair a
  distance check dropped; a term is an admitted pair whose contribution
  entered a sum. Every staged pass counts its own candidates; the D3
  Hessian's pair pass and D4's staged triple passes count their admitted
  pairs/triples as accumulated terms, uniformly.
- `tripleCandidates`, `tripleCutoffRejects`, `tripleTermsAccumulated`: the
  three-body loops, with the same definitions.
- `choleskyOrders`: one entry per factorisation entered and completed, holding
  the matrix order. `solveOrders` and `triangularSolveCalls`: one entry per
  triangular-solve call with its order. The implementation performs one
  forward and one backward sweep inside a single `CholeskySolve` call, so the
  answer's forward/backward order lists and RHS tallies are recorded as one
  call record each; a split would duplicate a single routine's invocation.
  Each call solves one right-hand side.
- The per-family counters (`d3C6PairAccumulations`, `d3C8PairAccumulations`,
  `d3AtmTripletAccumulations`, `d4TwoBodyPairAccumulations`,
  `d4AtmTripletAccumulations`) count the named energy-term families. D3's
  three-body family is structurally zero because the shipped D3 model is
  two-body; D4's three-body family is zero when the request disables the term.
- Allocation figures (`allocationCount`, `totalAllocatedBytes`,
  `peakLiveBytes`, `largestSingleAllocationBytes`) are measured by the
  harness's scoped replacement of the global `operator new`/`operator delete`,
  active only around one evaluated model. The dispersion implementation
  allocates through `std::vector` only, which uses these operators; no other
  runtime that allocates outside the tracker is linked into the tool. The
  report starts immediately before the library call and covers exactly it.

The counted entry points `internal::D3EvaluateCounted` and
`internal::D4EvaluateCounted` run the production path with a non-null counter;
the production entries pass none and pay one null test per loop site.

## The fixtures

Neutral argon, nonperiodic, atom order lexicographic in `(i, j, k)`:

- N=1000, derivative order 1: `3.0 * (i, j, k)` angstrom for
  `i, j, k = 0..9`, centred by subtracting `(13.5, 13.5, 13.5)` angstrom.
  Coordinate digest `b1d8888dea7523721635c452fdc86d0991046bd907e1f370bd41a54ddbe697c0`.
- N=300, derivative order 2: `3.0 * (i, j, k)` angstrom for `i = 0..4`,
  `j = 0..5`, `k = 0..9`, centred by subtracting the lattice centroid
  `(6.0, 7.5, 13.5)` angstrom. Coordinate digest
  `53ff239ea10dd943047246e1c2a52b9c9769cffdde2fcc52577f0387ffde7505`.

The digest is the SHA-256 of one line per atom, `<Z> <x> <y> <z>\n`, with the
angstrom coordinates at 17 significant digits. The values are exact multiples
of 1.5 angstrom, so the text is platform-independent.

The counting run sets the pair and three-body cutoffs to 60 angstrom, above
every fixture's diameter (46.77 angstrom at N=1000, 33.14 angstrom at N=300),
so no visited candidate is pruned by a cutoff and the records show the full
combinatorial work. The policy travels through two new request fields:

- `D4Request::threeBodyCutoffBohr`, default 40.0 (the reference program's
  default, still reproduced at 39.9 Bohr summed and 40.1 Bohr excluded); the
  records set 113.38356747754621.
- `D3Request::pairCutoffSquaredBohr`, default 2000.0 Bohr^2 (a radius of
  44.72 Bohr, 23.67 angstrom); the records set 12855.833373935275. The field
  is the squared distance because the model's predicate is `r^2 > 2000`, and
  keeping the comparison in squared form reproduces the default bitwise.

A default-constructed request reproduces the model exactly; a test places a
geometry between the model cutoffs and the counting policy and pins that the
raised requests move the visited and accumulated counts and the energy, not
only a number in a struct.

## The records

`tests/data/dispersion_counts/argon_10x10x10_3A.json` (N=1000, order 1):

| model | pair visits | pair terms | triple visits | triple terms | factorisations | solve calls | peak live | largest single |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| d3_zero | 499,500 | 499,500 | 0 | 0 | none | 0 | 16.2 MB | 0.02 MB |
| d3_bj | 499,500 | 499,500 | 0 | 0 | none | 0 | 16.2 MB | 0.02 MB |
| d4_atm_on | 499,500 | 499,500 | 166,167,000 | 166,167,000 | 1 × order 1000 | 3 | 188.6 MB | 55.94 MB |
| d4_atm_off | 499,500 | 499,500 | 0 | 0 | 1 × order 1000 | 3 | 172.7 MB | 55.94 MB |

`tests/data/dispersion_counts/argon_5x6x10_3A.json` (N=300, order 2):

| model | pair visits | pair terms | triple visits | triple terms | factorisations | solve calls | peak live | largest single |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| d3_zero | 89,700 | 89,700 | 0 | 0 | none | 0 | 15.1 MB | 6.48 MB |
| d3_bj | 89,700 | 89,700 | 0 | 0 | none | 0 | 15.1 MB | 6.48 MB |
| d4_atm_on | 44,850 | 44,850 | 17,820,400 | 17,820,400 | 1 × order 300 | 903 | 55.4 MB | 6.48 MB |
| d4_atm_off | 44,850 | 44,850 | 0 | 0 | 1 × order 300 | 903 | 55.4 MB | 6.48 MB |

Each record also carries the allocation counts and totals: 2,007 allocations
and 16.2 MB in total for each D3 run at N=1000; 8,067 / 8,065 and 244.7 /
228.7 MB for D4 with and without the three-body term; 1,218 and 16.6 MB for
each D3 run at N=300; 4,294 / 4,286 and 68.3 / 62.5 MB for D4.

## What the numbers show

- The pair visits are the combinatorial identity N(N-1)/2: 499,500 at N=1000
  and 44,850 at N=300, for every model. Rejects are zero under the counting
  policy, and the record's rejects are counted at the real checks, so a
  cutoff change that prunes work shows up here.
- The D4 triple visits at N=1000 are 166,167,000 = N(N-1)(N-2)/6, all
  accumulated: the full ATM path with no cutoff pruning, the number the answer
  names as the first to inspect. At N=300 the Hessian runs four staged triple
  passes, so 17,820,400 = 4 × 4,455,100 visits, all accumulated, matching the
  answer's warning that the record can differ from the geometric count when a
  routine stages its loops.
- The factorisation is one Cholesky of order N per evaluation; the solve
  calls are the two right-hand sides of the constrained charge solve, one
  adjoint solve in the gradient route, and, at order 2, one constrained solve
  per coordinate direction (3N = 900 at N=300): 3 + 900 = 903 calls.
- The triples stream: nothing per-triple is stored, and the ATM-on peak
  exceeds the ATM-off peak by about 16 MB at N=1000 (the coefficient and
  distance matrices), not by a per-triple record. The largest single
  allocation at both sizes is a distance-scale matrix.
- The development history shows the counters doing their job: the first N=300
  Hessian run reported 16,304,428 accumulated triples and 1,515,972 rejects.
  The identity 3 × 4,455,100 + 2,939,128 = 16,304,428, with 2,939,128 the
  triples passing a 40 Bohr cutoff and 1,515,972 the triples failing it,
  located one of the four staged passes still using the compiled 40 Bohr
  constant while the other three honoured the counting policy. The missed
  call site was fixed before the committed records were generated; the
  committed records show zero rejects.

## Deviations from the answer

- The solve counters record one entry per `CholeskySolve` call with its order,
  instead of separate forward/backward order lists and RHS tallies: the
  implementation performs both sweeps in one routine on one right-hand side.
- The allocation counters live in the harness's scoped allocator rather than
  in the counter struct; the struct's header says so.
- The answer's sketch shows one model per record file; each committed record
  holds the four-run matrix for one fixture as a `runs` array, with the same
  fields per run.
- The charge-relaxed D4 route is the only D4 route the library ships: every
  D4 run solves the EEQ charges and differentiates the relaxed response, and
  the records' factorisation and solve counts include that work. The charged
  oracle comparison (H3O+, acetate) belongs to Q-658.
- The D3 pair and coordination-number passes share one cutoff, so the answer's
  "pair, three-body and CN" policy maps to one D3 field and one D4 field; D4's
  pair loop applies no distance cutoff and visits every pair unconditionally.

## Evidence

221/221 local tests (five counter tests: the real-site definitions on a small
triangle, the three-body switch changing both the counters and the energy,
the D3 structural zeros, the counted pair cutoff, and the raised-cutoff
policy moving the visited work); the zero-warning Doxygen gate. The records
regenerate with the pinned configuration documented in
`tests/data/dispersion_counts/README.md`.

## What remains

Q-658 (the oracle records, including the charged D4 rows) and Q-656 (the CUDA
backend) are the lane's remaining queue items.
