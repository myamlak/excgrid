# The excgrid maintainer guide

## Why this is a codegen project

Adding a new functional stays tractable because the hard, bug-prone step — the
partial derivatives — is symbolic differentiation rather than hand work. Yacas
expands a small `.ey` script into a C++ kernel, and the output is committed.

## The add-a-functional procedure

### 1. Get the definition

For a literature functional, take the energy-density formula from the published
paper. For a novel functional, the researcher's own derivation.

Never take a formula from another program's source. Another implementation is
evidence that a formula can be evaluated, never a statement of what the formula
is — and it carries its own licence. Where a published paper is genuinely
unreachable, say so in the commit message and carry the numeric evidence
instead; do not substitute a reader of someone else's code.

The **source** of the formula and the **numeric oracle** you check it against
are two separate channels, and they can be reachable independently. Say in the
commit message which channel supplied the definition and which supplied the
evidence. An oracle-less addition is allowed; a silent one is not.

- **Both reachable** — read the source for the formula, then confirm it
  numerically in step 4. Nothing replaces the numeric check.
- **Source unreachable, oracle reachable** — take the formula from the
  published paper or the derivation, and let step 4's point check carry the
  numeric evidence. This is the stronger of the two: the source states what the
  formula is, while the oracle states whether your kernel reproduces it.
- **Neither reachable** — fall back to step 4's finite-difference channel, and
  say in the commit message that no external oracle was consulted.

### 2. Add the rule to `xc_defs/excgrid_defs.ys` FIRST

Write the functional's own rule as an `X'<Name>(args) := ...` line beside the
existing kernel definitions, and only then write the thin `.ey` driver that
calls it.

This order is load-bearing. The `.ey` is nothing but `e := X'<Name>(...)` plus
`ExKernelGenerate`, so a `.ey` written before its rule is added does not fail
loudly: it reaches Yacas with the call still unevaluated, and you get a broken
`.cpp`. Yacas reports expansion errors on **stdout** and still exits `0`, so a
zero exit is not evidence the step worked.

`tools/regenerate.py` refuses to write when the child's output carries one of
Yacas' own error banners (`Error in file`, `File not found`, `bad argument
number`, ...) or lacks the kernel shape (an `excgrid` namespace line plus a
`result.` assignment), and it aborts before blessing the manifest.
`tools/regenerate_test.py` drives both reproduced exit-0 failures and the
seven-variable-through-five-variable arity refusal through it.

Before assuming a functional's form fits, check which skeleton it needs. There
are five: the LDA and GGA shapes; `xc_defs/excgrid_gga_piecewise_skeleton.ey`
for a GGA with one branch; `xc_defs/excgrid_gga_spin_piecewise_skeleton.ey` for
a spin-separable GGA whose two spin channels branch independently (each channel
fills only its own rows, and the cross-spin entries are exact zeros); and — for
a functional that reads the reserved tau slots —
`xc_defs/excgrid_meta_gga_skeleton.ey`, which emits the seven-argument order-1
kernel where the others emit a narrower one. All five emit the functional's
second-derivative matrix from the same expression.
The tau tier's own example is `xc_defs/tau_x.ey`, and it is four lines: the rule
is in `excgrid_defs.ys`, the `.ey` is the call plus `ExKernelGenerate` with its
seven named components. The r2SCAN and SCAN drivers (`r2scan_*.ey`, `scan_*.ey`)
additionally register one-variable piecewise helpers with `ExHelperDefine`: the
emitted kernel carries an inline `ExHelper2` value/d1/d2 function for each
helper, yacas differentiates each region's one-variable expression, and the
SCAN switch and `g_x` guards are derived in `excgrid_generate.ys` as the
largest argument at which the value and first two derivatives fall below
1e-30. The GGA skeleton refuses a definition that still carries `tauA` or
`tauB`, so a meta-GGA rule cannot slip through its five-name call.

### 3. Run `tools/regenerate.py` once

One invocation per addition, never per build, never in the ordinary build path.
The vendored Yacas lives in `tools/yacas/`; see
[YACAS_PROVENANCE.md](../tools/yacas/YACAS_PROVENANCE.md) for its version and
trim.

**Check the artifact anyway**, whatever the exit status said: `grep -c 'Error
in file\|bad argument'` on the new `generated/<name>.cpp` must be 0, the file
must be non-trivial in size against its neighbours, and `python
tools/regenerate.py --check` must be green before you commit — which is also
what proves the other kernels were left alone.

The same invocation also stages every `.ey` with `ExCppDevice := 1` and writes
the device target of the same source and printer to
`cuda/generated/<name>.cu` (a device-only namespace, `EXCGRID_HD` qualifiers,
and a width-sized `double (&upper)[3|15|28]` second-derivative signature). The
host outputs stay byte-identical — the device branches are gated in the
skeletons — and `--check` diffs both trees. A device output is a codegen
artifact and is never hand-edited.

Two guards make an interrupted run safe and a hanging one loud. Generation
builds into a sibling `<name>.cpp.partial` and renames it into place only once
it is complete, pruned of its unreachable declarations, and formatted, so an interrupted generation cannot
leave a truncated file where a committed kernel used to be. And the child is
killed at the per-kernel bound — `KERNEL_TIMEOUT_SECONDS` (3600) unless
`--kernel-timeout SECONDS` says otherwise, and `0` means no bound at all. The
default is deliberately far above the slowest healthy ORDER-1 kernel:
`pbe_correlation` legitimately takes **about 12.5 minutes**, `vwn5_correlation`
about 3, and most kernels under one. The bound exists to stop a
non-terminating expansion, not to police the pace — do not "fix" a slow kernel
by lowering it.

The second-derivative tier is a second full symbolic differentiation, and it
can cost far more than that default (the measured table is under
[The measured cost of the tiers](#the-measured-cost-of-the-tiers)). A run that
needs more time passes `--kernel-timeout 0` and is a deliberate long run: the
driver prints each kernel's wall time as it goes, on the failure path too,
because a timed-out kernel's actual cost is the number the next bound has to
rest on. Long tier generations are such runs, and the table records their
measured costs.

### 4. Verify before committing

Three independent channels, and they cover different things:

- **The Libxc point check** (`tools/verify_pyscf.py`) for literature functionals.
  It compares each kernel against pyscf/Libxc at sampled points, and it does
  **not** currently report a clean sweep: 16 of the 18 compared kernels
  reproduce Libxc to 8.24e-09 or better, while `p86` and `pw91_c` do not, each
  for a cause its own docstring names and each kept by decision. Run it, read
  its per-slot summary, and put the new kernel's numbers in the commit message
  rather than implying a pass. A new kernel does not inherit coverage: add it
  to the script's `FUNCTIONALS` table or it is silently uncompared.
  `tools/verify_scan.py` runs the same check for the r2SCAN and SCAN entries
  over a ten-thousand-point grid.
- **The open-shell interval geometry reference**
  (`tools/verify_open_shell_gram.py`) checks the four-vector Gram lift, exact
  support endpoints, rank-two Schur relation, sharp cross-channel optimizer,
  the gate-1 radius families 1-6 and negative controls N1-N5 and N8 for the
  spin-resolved interval tier.  It labels the product-ball model as a proved
  outer model (`direction_set=product_balls_outer`,
  `direction_set_exact=false`) and changes no production API.
- **The finite-difference tests** for novel functionals — no external
  reference needed. They enumerate their kernels explicitly
  ([`tests/kernel_test.cpp`](../tests/kernel_test.cpp)), so a new kernel is
  silently uncovered until you add it to the matching list.
- **The numeric-contract harness** (`tools/numeric_contract.cpp`, compared by
  `tools/numeric_contract_compare.py` against the committed reference): every
  registered functional is evaluated on a fixed point set at both derivative
  tiers, and every CI leg must land within the contract bars of the pinned
  linux-x86_64/GCC reference. It enumerates `FunctionalNames()`, so a new
  kernel is covered the moment it is registered — but the reference must be
  regenerated (by an explicit PR that explains the numerical movement) or the
  new functional's records will be missing.
- **The dispersion oracle records** (`tools/oracle/run_dftd3_oracles.py`,
  `run_dftd4_properties.py`, `run_dftd4_derivatives.py`, with the
  `build_*_header.py` pair for each): independent data from the pinned
  reference programs, consumed offline by `tests/d3_oracle_test.cpp` and the
  two D4 oracle tests through `tests/data/generated/`. Regenerate only in a
  controlled environment with the pinned programs installed, and change a
  record only in a PR that states what moved; the dispersion oracle record is
  under `docs/records/`.
- **The operation-count records** (`tools/dispersion_operation_counts.cpp`,
  regenerating `tests/data/dispersion_counts/`): the D3/D4 counters are
  observed at the real loop, factorisation and solve sites, and the two argon
  records pin the full-combinatorial counts under the raised 60 angstrom
  counting cutoffs. Regenerate them only with the pinned Release configuration
  the data folder's README states, and read a change in visited work, solve
  orders or peak bytes as the regression signal — never elapsed time. The
  operation-count record is under `docs/records/`.
- **The exact-condition identities.** Note that the UEG exact-condition and
  `VxcIntegratesToExc` identities are Slater-exchange identities only — their
  own comments say why — so they are not a channel that covers a new GGA
  kernel.

A kernel whose constants were transcribed from a paper at fewer digits than the
oracle carries will disagree with the oracle in the last digits by
construction. That is a decision about which constants ship, not a wiring
fault. A kernel whose form deliberately differs from Libxc's keeps that
deviation — do not "fix" it to match.

### 5. Commit the `.ey` source and the freshly generated `.cpp` together

In the same commit. Two checks then keep them in sync, and they prove different
things:

- `tools/check_freshness.py` is fast and needs no Yacas. It reads
  `xc_defs/freshness.json`, the hash manifest `regenerate.py` rewrites on a
  successful run, and fails when a codegen input has moved since the blessing.
  Run it before every commit that touches codegen inputs.
- `python tools/regenerate.py --check` re-expands every kernel — about half an
  hour, `pbe_correlation` alone being most of it — and diffs the result against
  the committed bytes. That is the deliberate run, not a hook. CI runs it on the
  Windows leg.

### The complete list of what an addition touches

Skipping any of the first three leaves the tree visibly broken rather than
merely untidy:

1. `tools/regenerate.py` — the `FUNCTIONALS` table. Without the entry the new
   `.ey` is never expanded, so step 3 reports success and produces nothing.
2. `tests/registry_test.cpp` — **two edits, not one.** `RegistryTest.ShippedSurface`
   pins the registry count and the name list. And if the addition is a new
   *kernel* rather than a composition of existing ones, `kKernelUniverse` /
   `kKernelCount` too: the folding guard
   (`RegistryFoldingGuard.EveryExchangePartitionCloses`) recovers each entry as
   a weighted sum over that universe, so a kernel missing from it is fitted by
   a spurious ill-conditioned combination and fails the folding rule. Note that
   the guard's own header comment claims an added functional "is checked
   without touching this test" — true for a hybrid, not for a new kernel.
   A kernel that reads tau is the exception to that second edit: it is exempted
   by `RequiredMask` before the fit, and the exemption is paid for with the
   response check beside it, so do not add it to the universe.
3. `CMakeLists.txt` — the `generated/<name>.cpp` entry in the library sources.
   Miss it and the kernel is never compiled, so the probe reports
   `unknown functional`. Add it **after** step 3 has produced the file, not
   with the `.ey`: CMake validates the source list at configure time, so an
   entry whose file does not exist yet fails the next configure hard with
   `Cannot find source file`, which reads like a broken tree rather than a step
   done out of order.
4. `include/excgrid/kernels.hpp` — the declarations, documented like their
   neighbours: the order-1 kernel, the second-derivative tier and the
   third-derivative tier. A tau-tier kernel has none here: it is wider than the
   kernel-pointer types the header's functions return, so the registry names it
   where it is built (`src/kernels_registry.cpp`) and consumers reach it through
   the registry name like any other functional. The header publishes the
   per-point contract, not the tier's internals.
5. `src/kernels_registry.cpp` — for a pure functional, three edits: the
   `PureFunctional` object (it carries the kernel, the second-derivative pointer
   and the third-derivative pointer), the `kRegistry` array (whose size template
   argument is written out), and `kNames`. A hybrid adds one edit before its
   object: the terms go in a named `constexpr` array with a `TermRole` on every
   term, the second- and third-tier pointers on every term, and a
   `static_assert(FoldingRuleHolds(...))` directly above the construction — the
   shape every shipped hybrid has. The roles are what the folding rule reads:
   the published LSDA coefficient against a full GGA kernel double counts the
   LSDA exchange, so the LSDA weight is the published coefficient minus the
   GGA-exchange coefficient, and the two exchange roles must sum to
   `1 - exchangeFraction`. A violation is a build failure. A tau-tier kernel is
   the third shape: the registry declares the generated kernel and both of its
   derivative tiers at namespace scope (an anonymous-namespace declaration would
   give the definitions in `generated/tau_x.cpp` internal linkage and fail at
   link time) and one class over them supplies the derivative entry points,
   re-packing the generated matrix and tensor onto the caller's mask.
6. `tests/kernel_test.cpp` and `tests/third_derivative_test.cpp` — **two edits,
   not one, in the first**: the finite-difference list (step 4), and, for a new
   kernel, the size-pinned `std::array<NamedGgaKernel, 6>`
   (`kGgaExchangeKernels`) or `std::array<NamedGgaKernel, 3>`
   (`kGgaCorrelationKernels`) that the list iterates. Leave it and MSVC reports
   C2078 at the added entry. The third-derivative test pins the shipped name
   list in `kEveryShippedName`; a kernel missing there has no third-tier FD,
   coverage or corner check.
7. `tools/verify_pyscf.py` and `tools/verify_third_derivatives.py` — their
   `FUNCTIONALS` tables, one entry per compared kernel. **A literature addition
   missing here has no point-check coverage and nothing says so**: the run stays
   green for the kernels it does compare. A novel functional has no Libxc id to
   compare against and is covered by the finite-difference channel instead,
   which is why this item is on the literature path.
8. `docs/kernel-api.md` §4 — the name list in the shipped set.
9. `xc_defs/freshness.json` — rewritten by step 3; commit it.
10. `docs/maintainer-guide.md` — this list, if the addition taught you
    something it does not already say.
11. Then the closing checks: `python tools/check_freshness.py` fast and green,
    `python tools/regenerate.py --check` slow and green,
    `python tools/regenerate_test.py` green (5 seconds, and the only check that
    would notice the driver silently accepting a failed expansion again), and
    the test suite passing.

## The derivative tiers

Every kernel skeleton emits the order-1 kernel, and every source carries the
**materialised second derivatives** beside it; a source that leaves
`athirdTierEnabled` at its default also carries the **symmetric third tensor**.
`xc_defs/excgrid_lda_skeleton.ey`, `xc_defs/excgrid_gga_skeleton.ey`,
`xc_defs/excgrid_gga_piecewise_skeleton.ey`,
`xc_defs/excgrid_gga_spin_piecewise_skeleton.ey` and
`xc_defs/excgrid_meta_gga_skeleton.ey` expand one expression into all three
tiers, because the contract crosses them (`PointSecondDerivativeMatrix` is what
an analytic gradient reaches for, `PointThirdDerivativeTensor` what a TDDFT
gradient reaches for). The order-1 tier (energy density + first derivatives) is
what plain Vxc assembly consumes.

**The third tier is per functional, not per skeleton.** A driver leaves
`athirdTierEnabled` at its default `True` only when its third tier is served;
every other driver sets it `False`. A source that disables the flag emits no
third function at all; the registry leaves its `ThirdDerivativeMask()` empty
and the functional refuses the third tier by name. To add a functional, leave
the flag at its default, add its declaration, its registry pointer and its
tests; the second tier is untouched. The composites follow the mask: a
composite serves the third tier when every term it contains is covered.

**A source can decline the tiers.** Each derivative is taken symbolically, in
full, once per upper-triangle or upper-simplex entry; it costs seconds for the
exchange forms and minutes for the correlation forms; the measured per-kernel
times are under [The measured cost of the tiers](#the-measured-cost-of-the-tiers). A driver
that passes `False` as the last argument of `ExKernelGenerate` — or as the last
element of the argument list `ExPiecewiseKernelGenerate` takes — emits its
order-1 kernel alone. The skeletons wrap their tier functions in
`ExTierEmissionGuard`, so a declined tier produces **no functions at all**
rather than ones that would answer zeros; the cost of declining is that callers
get the tier's own refusal, not a silently empty matrix. No shipped source
declines the second tier. The third tier has its own coverage switch,
`athirdTierEnabled`, separate from this affordability mechanism; sources whose
third tier is not served set `athirdTierEnabled := False`, and the
affordability mechanism stays for a source whose differentiation is genuinely
unaffordable.

**The tier mode chooses which repair the differentiation needs.** The last
element of `ExKernelGenerate`'s argument list is the mode:

- `True` leaves the entry as the differentiation produced it, with only the
  top-level shared-radical cancellation every tier gets. The LDA tiers, the tau
  tier and the kernels whose expressions carry no vanishing radical stay
  byte-identical under it.
- `TierGuard` shifts every applicable radical by `SigmaGuard` in the radicand —
  the same `ExGuardSigmaRadical` the order-1 derivatives carry, applied to the
  first derivative before the second differentiation — and leaves the
  arithmetic above it bit-identical. The correlation forms (`pbe_c`, `pw91_c`,
  `p86`) use it for their total-gradient edge, whose radicand is not a factor
  the cancellation can reach. `becke88` and `pw91` also pass it for their
  entries other than the two hand-derived ones.
- `TierCancelSum` cancels the nested quotients of the numerator sum
  (`ExCancelSumQuotients`). `pbesol` is the one source that needs it: its `mu`
  crosses as the exact division `10/81` rather than as one decimal, so the
  singularity sits at the sum's level and a per-factor cancellation cannot
  reach it.
- `False` declines the tiers altogether, above.

**Some entries are supplied rather than differentiated.** A source may write an
entry's expression in the driver through the global `ahandDerivedEntries`, a
list of `{variable, variable, expression}`. A matching pair — in either order —
is taken verbatim: no differentiation and none of the automatic repairs,
because the expression is the derivative already. It then reaches CSE and the
printer like any other entry. `becke88` and `pw91` use this for their two
sigma-sigma entries: the plain second derivative cancels two terms of order
`1/sigma`, and no guard is simultaneously representable in double and invisible
in the answer. The closed forms are written in the drivers against
`AsinhOverX` and `AsinhOverXDerivX2`
(`include/excgrid/internal/asinh_over_x.hpp`), which answer their exact values
at zero and a series below `z = 1e-4`. The emitted second tier is finite at the
corner and agrees with the true limit — `0.0229209731018569` and
`0.0903626801447989` for the two channels at `rhoA = 0.31`, `rhoB = 0.22`.
`mpw91` is not on this path and does not get a guard: its `x^3.72` term makes
the sigma-sigma curvature diverge as `sigma^(-0.14)`, so the truth there is an
infinity and a shifted radicand would report a large finite number where the
truth is infinite. That leaves the one kernel with a corner hole, measured as
four non-finite second-tier entries: the two divergent diagonals and the two
`(rho, sigma)` channel entries, whose limits are finite but whose only repair
here is that same shift; because the mode guards every differentiated entry of
the kernel, the whole tier stays unguarded. `p86`'s total-gradient form has its
own genuine divergence in the six sigma-sigma second entries. The recipes that
contain those kernels inherit the holes through the weighted sum, so
`tests/second_derivative_test.cpp` and `tests/third_derivative_test.cpp` pin
the names rather than the entries.

**A hand-supplied pair seeds the third tier too.** A triple that contains a
hand-derived second pair is one derivative of that pair's expression, not a
third differentiation of the raw energy: differentiating the closed form keeps
the corner behaviour the pair was written for. `becke88`, `pw91` and `p86` all
take this path for the triples that contain their hand-derived pairs. The
closed forms use `AsinhOverX` (whose derivative is `2 x AsinhOverXDerivX2`) and
`pw91` additionally uses `AsinhOverXDerivX2` (whose derivative is
`2 x AsinhOverXDeriv2X2`); yacas has no derivative rule for the opaque helper
symbols, so `ExRewriteHelperDerivs` supplies the chain rule after the
differentiation, and `AsinhOverXDeriv2X2` carries its own exact series below
`z = 1e-2`. The closed form writes `x asinh(x)` as `x^2 AsinhOverX(x)`: the
third derivative divides `asinh(x)` by `sqrt(sigma)`, and the raw form prints as
`log(x + sqrt(1+x^2))`, which rounds to 0 below `x = 1e-16` — a finite error at
the corner. The differentiated closed form then goes through the same
`ExGuardSigmaRadical` walk as the generated programs.

Two passes in `xc_defs/excgrid_generate.ys` close the ORDER-1 holes this tree
has measured; both are invoked on the first-derivative expressions, and the
first is also the function the tier's `TierGuard` mode calls:

- `ExGuardSigmaRadical` shifts the radicand of a vanishing gradient radical by
  a constant chosen so the shift rounds out of every sigma above about
  `1e-284`: the arithmetic is bit-identical there, and at the corner the
  expression answers the limit (the changed region is sigma below that scale).
  The third function declares its own, larger constant (`1e-45`, invisible
  above sigma ~ `1e-29`): its expressions square the guarded radical, and
  `s^4` underflows `1e-300` to 0/0. It covers the `asinh` exchanges' channel
  radicals (`becke88`, `pw91`, `mpw91`) and the correlation forms' total
  gradient (`pbe_c`, `pw91_c`, `p86`); `ExSigmaRadicalScale` states the test
  that keeps the wider scope safe;
- `ExCancelDensityPower` cancels the removable `rho * (k rho)^(-2/3)` the chain
  rule leaves in a spin-density derivative (`pbe`, `revpbe`, `rpbe`, `pbesol`,
  `pw91`), by the exponent identity rather than by a guard.

Each carries its own measurements in its comment, including the repairs that
were built and rejected on measurement. Neither pass touches the energy
expression, so the tiers the modes above do not repair regenerate byte for
byte. The tier's own singularities are closed by its own mode — the guard, the
sum-level cancellation, or a hand-derived entry. `TierGuard` applies
`ExGuardSigmaRadical` to the first derivative and then differentiates that, so
the tier is the derivative of exactly the guarded expression the order-1
kernel emits. Guarding the finished second derivative instead was measured and
rejected: the walk recursed over `pbe_correlation`'s `(rhoA,rhoA)` entry —
6,447 `Sqrt` nodes at depth 74 — and exhausted Yacas' evaluation stack, while
`d(Sqrt(u + c SigmaGuard))` already carries its shifted `1/Sqrt` before the
differentiation duplicates the radical.

Declining a tier means the declaration must go with it, and the second fact is
not in the source: the tier functions are declared by hand — in
`include/excgrid/kernels.hpp`, or for the tau tier where the registry builds
it, `src/kernels_registry.cpp` — while their definitions are generated, and a
declaration without a definition compiles and then fails at link time on the
registry. `regenerate.py` therefore reads both sides and refuses — in `--check`
as well as on the regenerating path — when the declared set and the defined set
differ, and it does not rewrite the blessing manifest when they do.

Two pieces of the generator carry the second derivatives, both in
`xc_defs/excgrid_generate.ys`: `ExSecondDerivativeEntries` differentiates the
expression over its arguments and folds the entries that are identically zero,
and `ExUpperTriangleIndex` places each survivor in the contract's upper
triangle over the active components in identifier order.
`ExThirdDerivativeEntries` does the same for the upper simplex: one entry per
triple (i, j, k), i <= j <= k, planned through a cached second-derivative
program per ordered variable pair and one more mapped differentiation, with
`ExThirdTensorIndex` placing it at
`k(k+1)(k+2)/6 + j(j+1)/2 + i`. The third tensor's index depends only on the
three components, which is why an LDA term's four entries occupy the same
prefix of a GGA recipe's packing and no re-packing arithmetic differs between
widths. **The third differentiation composes two chain maps.** The second
program's expressions carry the first direction's derivative tags as value
factors and the second direction's as substituted derivatives, so the third
direction needs the derivatives of *both* tag sets, each obtained by
differentiating its own program in that direction; `ExThirdDerivativeEntries`
merges the two maps. Supplying either alone silently drops every mixed term
whose other set's tag depends on the third variable — the pure triples still
come out right, so only a contraction, where mixed entries contribute, exposes
it, and the finite difference of the first tier in
`tests/third_derivative_test.cpp` is what catches it. `tools/regenerate.py` prunes per emitted assignment before it formats, so a
`matrix.upper[<k>] = ...` or `tensor.upper[<k>] = ...` line is a root exactly as
a `result.<field> = ...` line is. Pruning first matters on an expanded form: the
first VWN5 third tier was 5.8 MB raw in eight statements of over half a
megabyte; under the normal form below there is almost nothing left for the
prune to drop, and it stays as a guard. When a third expression's
top-level sum exceeds 32 terms, `ExEmitThirdDeclaration` and
`ExEmitThirdAssignment` emit a chain of named `<tag>_<k>` chunk temporaries,
each adding the next 32-term chunk to the previous one, and the final tag (or
the tensor assignment) references the last link. With the three-address normal
form below, the chunker is a bound rather than the main mechanism — the
expressions it sees are already small — but it stays as the last line of defence
against a long sum reaching the printer.

The third differentiation nests deeper than the second, and the default yacas
evaluation stack is too shallow for the correlation forms; `excgrid_generate.ys`
raises it with `MaxEvalDepth(10000)`. That bound guards recursion depth, not
time or memory: the per-kernel timeout in `tools/regenerate.py` (3600 s unless
`--kernel-timeout` says otherwise) remains what stops a runaway expansion.

**Both derivative tiers are emitted from a size-bounded three-address form.**
The chain rule the generator implements is one partial derivative of the whole
expression per mapped atom, so differentiating an expanded expression costs
atoms x size: the VWN5 third function grew to 5.5 MB in eight statements of over
half a megabyte, and clang-format 22.1.3 exhausted memory on it (20.9 GB peak,
reproduced with nothing else running). `ExThreeAddress` rewrites a pair's
second-derivative reduced expression: any subexpression whose printed C++ form
would exceed `athreeAddressBound` (a small printed-length bound set in
`excgrid_generate.ys`) is named as a temporary, and everything smaller stays
inline. The second tier is emitted from the same form, and the third tier
differentiates the cached normal form of the pair's program.
A compact kernel keeps its statements as they were — only the tags of
subexpressions over the bound appear — while an expression expanded by the
chain rule is split until every statement is small (VWN5's largest statement
was 63 KB before; it is now small). Tag numbering may shift when the normal
form introduces temporaries; that is cosmetic. The rewrite preserves the order
of every operation, so no value moves. With thousands of declarations the
generator's own bookkeeping had to become linear too: the program lists are
Push-built and the tag sets are associations.
`tools/regenerate.py` refuses any emitted file holding a single statement over
`MAX_STATEMENT_CHARS` (64 KiB), so a regression of this property fails by name
at generation time rather than as a formatter out-of-memory hours later. The
third-tier records under `docs/records/` include the measured generation
costs.

A GGA skeleton passes its three sigma arguments as radical-carrying variables, and
that is what the third parameter of `ExSecondDerivativeEntries` and
`ExThirdDerivativeEntries` is for. A gradient invariant enters the expression
through `Sqrt`, and the expansion squares it back —
`pow(sqrt(sigma)/(2 kF rho), 2)` — so by the time the enhancement is written the
radical is no longer a free factor and no factor cancellation reaches it. Each
differentiation with respect to a radical-carrying variable therefore produces a
quotient with a shared `sqrt` at the top of the tree, and the generator applies
the same top-level cancellation the order-1 path applies to `vsigma` after every
derivative. Without it the tiers' sigma entries are `NaN` at an exactly zero
gradient. The mixed partials commute, so a mixed pair is differentiated with
respect to the radical-carrying variable first, and a triple orders all of its
radical-carrying variables before the rest; a pair or triple with no radical
variable is differentiated exactly as before. A kernel whose expression carries
no sigma radical keeps its values: `tau_x` regenerates with its kernel values
bit-identical and every second-tier entry within 1.4e-17.

Three things to know when reading that output. The skeleton emits the entries in
the order of the components its kernel takes; which of them a caller's matrix or
tensor is actually over is the caller's mask, and `src/kernels_registry.cpp`
re-packs the two — an input outside the mask has no row, column or coordinate
rather than a zero one. The contracted tiers are computed from the materialised
matrix and tensor rather than emitted beside them, so each tier's two entry
points cannot disagree. And the third tensor's entries come from the same
program representation as the second tier's, not from a numeric differentiation
of the emitted C++.

A recipe takes a tier only when every one of its terms has one, so a hybrid
built on a declined correlation refuses as a whole rather than returning the sum
of the terms it happens to have. Every shipped recipe's terms all carry the
second tier; every composite whose terms are covered carries the third
pointers, and `tests/second_derivative_test.cpp` and
`tests/third_derivative_test.cpp` check b3lyp's materialised matrix and tensor
against the weighted sum of its four terms rather than trusting the
composition.

### The measured cost of the tiers

The times below are one serial run of each kernel's `.ey` through
`tools/regenerate.py` on the development machine (vendored Yacas 1.8.0,
clang-format 22.1.3; the nine third-tier kernels measured 2026-12-20 with
concurrent development jobs running; the r2SCAN and SCAN kernels measured
2026-12-21; the other kernels measured 2026-12-01 and 2026-12-17), after both
tiers were put in the size-bounded normal form and the third tier under the
merged chain map. They are the number a `--kernel-timeout` bound has to rest
on: the default is 3600 s because the slowest healthy kernel is
p86_correlation at 1774.3 s, and the whole serial host run is about 115
minutes (about twice that in the `--check` mode the CI gate uses, which
regenerates into a temp directory); the codegen-freshness job timeout is 300
minutes to cover that run.

| Kernel | Seconds | Third tier |
|---|---|---|
| p86_correlation | 1774.3 | yes |
| sr_becke88_exchange_w033 | 1125.8 | yes |
| tpss_correlation | 888.6 | no |
| pw91_exchange | 814.0 | yes |
| pw91_correlation | 595.0 | yes |
| r2scan_correlation | 330.7 | no |
| mpw91_exchange | 276.4 | yes |
| pbe_correlation | 231.5 | yes |
| pw92_correlation | 183.9 | yes |
| scan_correlation | 172.0 | no |
| vwn5_correlation | 123.9 | yes |
| vwn3_correlation | 67.6 | yes |
| scan_exchange | 58.0 | no |
| r2scan_exchange | 47.3 | no |
| becke88_exchange | 43.7 | yes |
| pbesol_exchange | 39.8 | yes |
| revpbe_exchange | 37.4 | yes |
| tpss_exchange | 34.1 | no |
| rpbe_exchange | 30.6 | yes |
| lyp_correlation | 24.7 | yes |
| pbe_exchange | 10.3 | yes |
| tau_x | 0.9 | no |
| slater_exchange | 0.3 | yes |

tpss_correlation is the one kernel with no third tier over ten minutes: its
tau-tier second-derivative expressions are the largest in the tree, and the
normal form splits them into thousands of declarations. It is a candidate for
a hand-derived or further-factored tier in a later change. p86_correlation is
slower still and carries a third tier: its piecewise total-gradient form is
differentiated symbolically across its branches.


## Regenerating the angular tables

`tools/gen_lebedev.py` re-derives the Lebedev-Laikov tables in
`include/excgrid/internal/lebedev_tables.hpp` from the moment conditions
(octahedral symmetry + polynomial exactness). The published orbit structure and
the values seeding the solve are carried in the script itself, so it needs no
input beyond a checkout. The solve runs in 80-digit arithmetic (mpmath) and
prints a per-size certificate — max |moment residual| at the published
positions — which is a statement about the *solve*, not about the shipped
table: the committed values are the double-precision rounding of a
high-precision result, so their own moment residuals sit at double precision.
Regenerate and re-certify only when a new size is added.

## Regenerating the D3 tables

`tools/gen_d3_tables.py` transcribes the committed DFT-D3 parameter data
(`tools/data/`, provenance in `D3_DATA_PROVENANCE.md`) into
`src/d3_tables.inc` — a one-time transcription step per data change, never per
build.

## Regenerating the D4 tables

`tools/gen_d4_reference.py` rebuilds `src/d4_reference.inc` from the reference
program's 4.3.1 tag (its `reference.inc`): the weighting and binning
coordination numbers, the charge, the secondary-system index used as an
atomic number and the zero secondary reference charge, with the CN and charge
values at full precision. It also writes `src/d4_reference_variants.inc`, the
per-row values of the four reverted conventions that the internal
`EXCGRID_D4_CONVENTIONS` measurement option selects; a normal build reads none
of them. `tools/gen_d4_reference_counts.py` rebuilds
`src/d4_reference_counts.inc` from that table with the program's own
`set_refgw_num` rule (`nint` of the binning CN, a bin of n states giving each
member n(n+1)/2 functions); it writes the alternative weighting-CN counts as
the second array beside it. Both generators have `--check` modes and fetch their
source; they are run per data change, never per build.

`tools/gen_d4_element_probe.py` rebuilds the all-element oracle,
`tests/data/d4_element_probe.json` and the generated header
`tests/data/generated/d4_element_probe_oracle.hpp`: every element Z = 1..85 in
five environments, PBE-D4 with the three-body term, the energies from the
dftd4 4.3.1 Python interface and the geometries from the mctc-lib v0.7.0
`covalent_rad_2009` table. Run it where dftd4 4.3.1 is installed;
`tests/d4_element_probe_test.cpp` holds the implementation to 1e-6 relative on
all 425 rows.

## The CUDA backend

The optional backend is configured with `-DEXCGRID_BUILD_CUDA=ON` and an
explicit `-DEXCGRID_CUDA_ARCHITECTURES` (for example `75`); without the option
the same public header answers the named `kCudaNotBuilt`. The CUDA translation
units compile as C++20: NVCC 13.3 does not support C++23 with an MSVC host
compiler, so the CUDA side is pinned below the host side's C++23. Because
`std::expected` is C++23, `kernel.hpp` omits the `Result`-returning
`ResolveFunctional` declaration (and `error.hpp`) from the `__CUDACC__` pass;
the device path uses the generated dispatch table and never resolves names at
runtime. The tested pair is the record's; the CI job `cuda-build` compiles and
device-links on a pinned `nvidia/cuda:13.3.1-devel-ubuntu24.04` image with no
GPU and executes nothing.

The acceptance is the parity harness (`excgrid-cuda-parity`, built only in a
CUDA top-level build). On a real GPU it evaluates every registered functional
on 100,000 deterministic points under two masks and both derivative tiers, and
it gates against `cuda/tests/parity_bounds.txt`: one row per (functional,
tier, channel), the gate `|d - h| <= max(rel_ceiling |h|, abs_ceiling)`, with
the ceilings measured and rounded up to two significant figures. The bounds
are generated, never hand-edited:

```text
excgrid-cuda-parity --json measurement.json          # a gated run
excgrid-cuda-parity --no-gate --json measurement.json  # a fresh measurement
python tools/gen_cuda_parity_bounds.py --json measurement.json \
    --record <record.md>
```

The generator refuses a row outside the cross-compiler bar unless it is
a listed named exception, refuses a stale exception, and rewrites the record's
generated section between its markers, so the prose cannot drift from the
table. The record's `--check` mode verifies both outputs. The bounds ratchet
(`tools/check_cuda_bounds_ratchet.py`, run by the CUDA job on pull requests)
refuses a raised ceiling or a removed row unless the pull request's record diff
names the row as `functional/tier/channel` with its old value, new value and
cause; lowering a ceiling and adding a row are free.

A row outside the cross-compiler bar is a named exception; the
condition probe (`tools/cuda_condition_probe.cpp`) is how the record attributes
one: it reads `functional tier entry point` targets, reproduces the harness's
point, and reports how far a one-ULP input perturbation moves the host value.
A difference no larger than that response is amplification of last-digit
arithmetic at an ill-conditioned point, not a composition defect.

The compile-only job also runs the planted host-only-call control
(`tools/check_cuda_negative_control.py`): a positive control compiles, a
translation unit identical except one call to a non-constexpr host function
must fail, and the failure must be the front end's host/device diagnostic
naming the planted symbol with no other error line.

## Packaging

One CMake package named `excgrid`, three component libraries behind the
compatibility umbrella:

| Imported target | Library | Public headers that carry its symbols |
|---|---|---|
| `excgrid::grid` | `excgrid-grid` | `grid.hpp`, `grid_derivatives.hpp`, `grid_level.hpp` |
| `excgrid::xc-device` | `excgrid-xc-device` | `cuda/xc_batch.hpp` (the host batch runs in every build; a CPU-only build answers `kCudaNotBuilt`) |
| `excgrid::xc` | `excgrid-xc` | `kernel.hpp`, `kernels.hpp`, `components.hpp` |
| `excgrid::dispersion` | `excgrid-dispersion` | `dispersion.hpp`, `d4.hpp`, `internal/d4_scale.hpp` |
| `excgrid::excgrid` | umbrella | links all three, in that order |

`geometry.hpp` and `error.hpp` are shared aggregates and inline definitions
with no component symbol. All headers are installed under one include root
(`#include <excgrid/...>` unchanged); a component target is the authority for
which implementation symbols a caller receives.

Each component is one export domain: its generated `excgrid/<component>_export.h`
annotates every out-of-line public declaration and is installed with the
headers. A static consumer receives the component's `*_STATIC_DEFINE` through
the exported target, which makes the macro expand to nothing. Shared MSVC
builds produce one DLL and import library per component; `tests/package-consumer`
is the out-of-tree consumer project, and CI runs it in static and shared builds
(`package-linux`, `package-windows-msvc-shared`), including the refusal of an
unknown required component and the per-DLL export-domain check.

The version file uses `SameMinorVersion` for the 0.x series: a 0.20 consumer
accepts 0.20.x and not 0.21. All components, the optional-backend
`excgrid::xc-device` included, are always installed; `find_package(excgrid
COMPONENTS ...)` selects what the caller requires, never a partial
installation.
