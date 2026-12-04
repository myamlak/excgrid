# The typed D3 parameter families

This record carries the first stage of Q-659: the typed D3 parameter API, the
legacy adapter, and the bitwise default-unchanged proof. It ships with 0.21.0;
the charge-aware D4 work and the operation-count instrumentation are the later
stages.

## The API

The damping identity is the type, never a second tag on an evaluation:

- `D3ZeroDampingParameters{s6, s8, rs6, alpha6, rs8, alpha8}` and
  `D3BeckeJohnsonParameters{s6, s8, a1, a2}` — compiled defaults identical to
  the combined struct's fields (pinned by test).
- `D3ParameterSet = std::variant<...>`; `D3Preset(name, damping)` returns the
  alternative for the selected damping, and the new
  `D3Evaluate(geometry, D3ParameterSet, request)` has no damping argument to
  contradict it. Internally the typed set is viewed as the combined struct and
  routed through the unchanged evaluation; the math loops and accumulation
  order are untouched.
- The combined struct is renamed `LegacyD3Parameters`; `D3Parameters` remains
  as a deprecated alias. `MakeD3ParameterSet(legacy, damping)` converts with
  the cross-family rule: a non-default inactive field (`a1`/`a2` for zero
  damping; `rs6 = 1`, `alpha6 = 14`, `rs8 = 1`, `alpha8 = 16` for
  Becke-Johnson) is refused with `kInvalidArgument`, never silently dropped.
  `AsLegacyD3Parameters(set)` is the reverse view, used by the legacy entry
  points and the tests.
- The legacy entries (`GrimmeD3Energy`, `GrimmeD3`, the four-argument
  `D3Evaluate`, `D3DampingMatches`) keep their behaviour over
  `LegacyD3Parameters`; their runtime refusal of a cross-family set is
  unchanged and is exercised through the view.

The canonical adapter diagnostics (one per direction, naming only the
offending fields in stable order) are specified for the consuming parser
layer; excgrid's `Result` carries the error code, not a message string, and
the record states that rather than pretending the text crosses this boundary.

## The bitwise proof

The preset baseline was captured before the refactor: a small program resolved
every family and both dampings through the pre-refactor library and printed the
combined struct's eight fields as bit patterns (26 rows). The typed test pins
that table and asserts:

- the legacy struct's compiled defaults, bitwise (`s6 = s8 = rs6 = rs8 = 1`,
  `alpha6 = 14`, `alpha8 = 16`, `a1 = a2 = 0`);
- every preset and damping reproduces the captured bits (typed set through the
  legacy view);
- the typed evaluation is bitwise identical to the legacy evaluation on the
  same view — energy, every gradient component and every Hessian entry — for a
  zero preset at orders 0/1/2 and a Becke-Johnson preset at orders 0/1/2.

The damping-refusal tests that used to pass one family's set to the other's
entry now exercise the same refusal through `AsLegacyD3Parameters`, which is
exactly the path a migrating consumer takes.

## Evidence

216/216 local tests (four new typed tests); zero-warning Doxygen gate; the
out-of-tree consumer matrix on the installed package passes, with the
dispersion consumer migrated to the typed evaluator and reproducing the same
Hartree value.

## What remains

- The charge-aware D4 request and the relaxed derivative route (Q-659's second
  stage).
- The operation counters and the N=1000/N=300 count records (the third stage).
