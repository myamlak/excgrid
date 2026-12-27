#!/usr/bin/env python3
"""The excgrid codegen driver: Yacas -> committed generated kernels.

Each xc_defs/<name>.ey is expanded by the vendored Yacas, inspected (yacas
exits 0 on an expansion error, so its exit status is not evidence), normalized
to LF and clang-format, and written to generated/<name>.cpp.

Usage:
    python tools/regenerate.py             # regenerate all committed outputs,
                                           # then rewrite xc_defs/freshness.json
    python tools/regenerate.py --check     # regenerate to a temp dir, diff
                                           # against the committed files (the
                                           # deliberate freshness gate)
    python tools/regenerate.py --check --kernel-timeout 0
                                           # the same gate for a tree whose
                                           # committed tiers cost more than the
                                           # default 3600 s per kernel
    python tools/regenerate.py --check --only pbe_correlation,tpss_exchange
                                           # one slice of the gate, for a tree
                                           # whose full run exceeds a job bound;
                                           # every kernel must be covered by some
                                           # slice, and the declaration
                                           # cross-check still reads the whole set

Yacas discovery order: --yacas, $EXCGRID_YACAS, tools/yacas/bin/yacas.exe,
then PATH.  clang-format discovery: --clang-format, $EXCGRID_CLANG_FORMAT,
then PATH.
"""

import argparse
import concurrent.futures
import difflib
import os
import re
import shutil
import subprocess
import sys
import tempfile
import threading
import time
from pathlib import Path

import check_freshness

# (xc_defs source, generated output); a new functional also adds its output to the library sources.
FUNCTIONALS = [
    ("slater_exchange.ey", "slater_exchange.cpp"),
    ("sr_becke88_exchange_w033.ey", "sr_becke88_exchange_w033.cpp"),
    ("vwn5_correlation.ey", "vwn5_correlation.cpp"),
    ("vwn3_correlation.ey", "vwn3_correlation.cpp"),
    ("pw92_correlation.ey", "pw92_correlation.cpp"),
    ("becke88_exchange.ey", "becke88_exchange.cpp"),
    ("pw91_exchange.ey", "pw91_exchange.cpp"),
    ("pbe_exchange.ey", "pbe_exchange.cpp"),
    ("revpbe_exchange.ey", "revpbe_exchange.cpp"),
    ("rpbe_exchange.ey", "rpbe_exchange.cpp"),
    ("mpw91_exchange.ey", "mpw91_exchange.cpp"),
    ("pbesol_exchange.ey", "pbesol_exchange.cpp"),
    ("lyp_correlation.ey", "lyp_correlation.cpp"),
    ("pbe_correlation.ey", "pbe_correlation.cpp"),
    ("pw91_correlation.ey", "pw91_correlation.cpp"),
    ("p86_correlation.ey", "p86_correlation.cpp"),
    ("tau_x.ey", "tau_x.cpp"),
    ("tpss_exchange.ey", "tpss_exchange.cpp"),
    ("tpss_correlation.ey", "tpss_correlation.cpp"),
    ("r2scan_exchange.ey", "r2scan_exchange.cpp"),
    ("r2scan_correlation.ey", "r2scan_correlation.cpp"),
    ("scan_exchange.ey", "scan_exchange.cpp"),
    ("scan_correlation.ey", "scan_correlation.cpp"),
]

ROOT = Path(__file__).resolve().parent.parent

#: The interval-tier programs emitted by the TierInterval pass (same .ey defs, header outputs).
INTERVAL_FUNCTIONALS = [
    ("pbe_interval.ey", "pbe_energy.hpp"),
    ("lda_interval.ey", "lda_energy.hpp"),
    ("spin_lda_interval.ey", "spin_lda_energy.hpp"),
    ("spin_pbe_correlation.ey", "spin_pbe_correlation.hpp"),
]
DEFS_DIR = ROOT / "xc_defs"
GENERATED_DIR = ROOT / "generated"
DEVICE_GENERATED_DIR = ROOT / "cuda" / "generated"
YACAS_CANDIDATES = [
    ROOT / "tools" / "yacas" / "bin" / "yacas.exe",
    ROOT / "tools" / "yacas" / "bin" / "yacas",
]

CLANG_FORMAT_CANDIDATES = [
    r"C:\Program Files\Microsoft Visual Studio\18\Community\VC\Tools\Llvm\x64\bin\clang-format.exe",
]

#: Both places tier functions are declared; the tau tier is named in the registry, not the header.
TIER_DECLARATION_SITES = (
    ROOT / "include" / "excgrid" / "kernels.hpp",
    ROOT / "src" / "kernels_registry.cpp",
)
TIER_SUFFIXES = ("SecondDerivatives", "ThirdDerivatives")

# Stops a NON-TERMINATING expansion, not a slow healthy one; --kernel-timeout opts a long run in.
# Measured 2026-12-01 (serial, both tiers normalised, third tier under the merged chain map):
# the slowest healthy kernel was tpss_correlation at 889 s.  Measured 2026-12-17:
# sr_becke88_exchange_w033 expanded in 1125.8 s (host) and 1117.7 s (device pass); it
# is the slowest healthy kernel, so 3600 s keeps a 3.2x margin.
KERNEL_TIMEOUT_SECONDS = 3600


def find_tool(args_path, env_var, candidates, path_name):
    if args_path:
        if not Path(args_path).exists():
            raise SystemExit(f"tool not found: {args_path}")
        return args_path
    if env_var:
        if not Path(env_var).exists():
            raise SystemExit(f"tool not found (env): {env_var}")
        return env_var
    for candidate in candidates:
        if Path(candidate).exists():
            return str(candidate)
    found = shutil.which(path_name)
    if found:
        return found
    raise SystemExit(
        f"{path_name} not found (arguments, environment, {candidates[0]}, or PATH)")


def yacas_scripts_dir(yacas):
    """The yacas standard-library path (`yacas -d`)."""
    out = subprocess.run(
        [yacas, "-d"], check=True, capture_output=True, text=True, encoding="utf-8", errors="replace"
    ).stdout.strip()
    return out


#: Yacas' own error banners, literals in the pinned binary's message table; yacas exits 0 on these.
YACAS_ERROR_MARKERS = (
    "Error in file",
    "Error reading file",
    "File not found",
    "bad argument number",
    "Invalid argument",
    "Wrong number of arguments",
    "Unknown exception",
)

#: What a captured expansion must carry to be a kernel; it cannot see an error spliced into one value.
#: The spin-piecewise skeleton accumulates each spin channel into the result
#: (`result.exc += ...`) instead of assigning it, so an accumulating assignment counts too.
KERNEL_SHAPE = (
    re.compile(r"^namespace excgrid", re.MULTILINE),
    re.compile(r"^[ \t]*result\.[A-Za-z]+ [+-]?=", re.MULTILINE),
)


#: What a TierInterval header must carry; an error string cannot match it.
INTERVAL_SHAPE = (
    re.compile(r"^namespace excgrid", re.MULTILINE),
    re.compile(r"^template <class Num>", re.MULTILINE),
    re.compile(r"^\[\[nodiscard\]\] inline Num \w+\(", re.MULTILINE),
)


#: Generated interval-tier calls must pass their argument through Num(...) so a
#: scalar literal cannot select the scalar double overload and bypass the
#: interval or certified backend.
INTERVAL_CALL = re.compile(r"numeric::(?:sqrt|log|log1p|exp|expm1|atan|powr)\(")


def inspect_interval_wrappers(text, header_name):
    """Reasons a TierInterval header bypasses the templated number type."""
    problems = []
    for match in INTERVAL_CALL.finditer(text):
        if not text.startswith("Num(", match.end()):
            snippet = text[match.start():match.start() + 80].splitlines()[0]
            problems.append(f"unwrapped interval call: {snippet!r}")
    if header_name in ("lda_energy.hpp", "spin_lda_energy.hpp"):
        for expected in ("numeric::sqrt(Num(0.378469910464e2))",
                         "numeric::sqrt(Num(0.00002016e2))"):
            if expected not in text:
                problems.append(f"missing expected generated wrapper {expected}")
    return problems


def inspect_expansion(stdout_text, stderr_text, shape=KERNEL_SHAPE):
    """The reasons a captured expansion is not a kernel; an empty list means it is.

    The child's EXIT STATUS is not evidence: yacas reports an expansion error on
    STDOUT and still exits 0.
    """
    problems = []
    for marker in YACAS_ERROR_MARKERS:
        for stream_name, stream in (("stdout", stdout_text), ("stderr", stderr_text)):
            for line in stream.splitlines():
                if marker in line:
                    problems.append(
                        f"yacas wrote {marker!r} to {stream_name}: {line.strip()}")
                    break
    for pattern in shape:
        if not pattern.search(stdout_text):
            problems.append(
                f"the captured output has no line matching {pattern.pattern!r}, "
                f"so it is not a kernel")
    return problems


def error_digest(stdout_text, stderr_text, limit=400):
    """The error lines of a failed child, or the tail of its output when it printed none.

    Bounded: a half-expanded kernel can be megabytes of text.
    """
    lines = [line.strip()
             for line in (stdout_text + "\n" + stderr_text).splitlines()
             if any(marker in line for marker in YACAS_ERROR_MARKERS)]
    if lines:
        return "yacas wrote: " + " | ".join(lines[:3])[:limit]
    tail = (stderr_text.strip() or stdout_text.strip())
    return f"stdout/stderr tail: {tail[-limit:]!r}"


def generate_one(yacas, scripts_root, ey_path, out_path, clang_format=None,
                 timeout=KERNEL_TIMEOUT_SECONDS, shape=KERNEL_SHAPE):
    """One yacas invocation: the `-pc --patchload` console-expansion pattern.

    The kernel is built beside `out_path` and renamed into place only once it is
    complete, inspected, formatted and pruned, so `out_path` is never observable
    half-written and never receives an error string.
    """
    # Yacas mangles backslashes in arguments; forward slashes are the smoke-tested form.
    yacas_ey = str(ey_path).replace("\\", "/")
    temporary = out_path.with_name(out_path.name + ".partial")
    try:
        completed = subprocess.run(
            [yacas, "--rootdir", scripts_root, "-pc", "--patchload", yacas_ey],
            capture_output=True,
            text=True,
            encoding="utf-8",
            errors="replace",
            timeout=timeout,
        )
        if completed.returncode != 0:
            # A nonzero exit does not say which stream holds the reason; error_digest reads both.
            raise SystemExit(
                f"{ey_path.name}: yacas exited {completed.returncode}, so {out_path.name} "
                f"was NOT rewritten and the freshness manifest has NOT been blessed. "
                f"{error_digest(completed.stdout, completed.stderr)}")
        problems = inspect_expansion(completed.stdout, completed.stderr, shape)
        if out_path.suffix == ".hpp":
            problems.extend(inspect_interval_wrappers(completed.stdout, out_path.name))
        if problems:
            raise SystemExit(
                f"{ey_path.name}: yacas exited 0 but produced no kernel, so {out_path.name} "
                f"was NOT rewritten and the freshness manifest has NOT been blessed "
                f"({len(problems)} finding(s)):\n  " + "\n  ".join(problems))
        if completed.stderr.strip():
            print(f"  note: {ey_path.name}: yacas wrote {len(completed.stderr)} bytes to "
                  f"stderr while producing a kernel: "
                  f"{completed.stderr.strip().splitlines()[0]}")
        temporary.write_text(completed.stdout, encoding="utf-8", newline="\n")
        # Prune the unreachable CSE declarations BEFORE formatting: the prune is
        # line-based and removes whole declarations, the formatted bytes of the
        # survivors are the same either way (checked over a committed kernel),
        # and on a raw third-tier file the formatter would otherwise see an
        # order of magnitude more text than the kernel needs.
        prune_in_place(temporary)
        check_statement_size(temporary, ey_path)
        normalize_and_format(temporary, clang_format)
    except subprocess.TimeoutExpired:
        temporary.unlink(missing_ok=True)
        raise SystemExit(
            f"{ey_path.name}: yacas did not finish within {timeout}s and was killed. "
            f"The committed {out_path.name} is untouched. A slower kernel may be "
            f"healthy, but a larger bound needs a measurement, not a guess; pass "
            f"--kernel-timeout SECONDS (0 = no bound) only for a deliberate long run.")
    except BaseException:
        temporary.unlink(missing_ok=True)
        raise
    os.replace(temporary, out_path)


def normalize_and_format(path, clang_format):
    """LF line endings, then the repository clang-format on the output.

    The config is named explicitly because on the --check path the file lives in
    a temporary directory, where clang-format's directory search would not find it.
    """
    text = path.read_text(encoding="utf-8").replace("\r\n", "\n")
    path.write_text(text, encoding="utf-8", newline="\n")
    if clang_format:
        style = f"file:{ROOT / '.clang-format'}"
        subprocess.run([clang_format, "--style", style, "-i", str(path)], check=True)


# One emitted CSE temporary: `const double C17 = <expr>;`, or a third-tier
# chunk temporary (`C17_3`, `T4_0`) whose name is a tag plus a chunk index.
DECLARATION = re.compile(
    r"^(?P<indent>[ \t]*)const double (?P<tag>[CT]\d+(?:_\d+)?) =(?P<rest>.*)$")
# The output assignment a group's declarations feed: a field or an indexed member of an output
# object.  A spin-piecewise channel accumulates (`result.exc += ...`), so a compound assignment
# is a root too.
ASSIGNMENT_START = re.compile(
    r"^[ \t]*[A-Za-z_][A-Za-z0-9_]*(?:\.[A-Za-z_][A-Za-z0-9_]*|\[[0-9]+\])* [+-]?=")
TAG = re.compile(r"\b[CT]\d+(?:_\d+)?\b")


def prune_unreachable_temporaries(text):
    """Drop CSE temporaries that nothing printed in their own C++ scope reaches.

    Reachability starts at every output assignment in the SAME C++ scope, because
    that is what the declarations are visible to.  Survivors keep emission order.
    """
    lines = text.split("\n")
    kept = [True] * len(lines)

    # One entry per open brace scope, innermost last; the file itself is scope 0.
    scopes = [{"declarations": [], "roots": []}]
    pending_root = None
    pending_decl = None

    index = 0
    while index < len(lines):
        line = lines[index]

        if pending_decl is not None:
            pending_decl[3].append(line)
            if ";" in line:
                scopes[-1]["declarations"].append(
                    (pending_decl[0], index, pending_decl[1],
                     "\n".join(pending_decl[3]))
                )
                pending_decl = None
        elif pending_root is not None:
            pending_root[1].append(index)
            if ";" in line:
                scopes[-1]["roots"].append("\n".join(lines[i] for i in pending_root[1]))
                pending_root = None
        else:
            declaration = DECLARATION.match(line)
            if declaration is not None:
                if ";" in declaration.group("rest"):
                    scopes[-1]["declarations"].append(
                        (index, index, declaration.group("tag"), declaration.group("rest"))
                    )
                else:
                    # The declaration wraps; it ends at the first line with ';'.
                    pending_decl = (index, declaration.group("tag"), None, [line])
            elif ASSIGNMENT_START.match(line):
                # The assignment may wrap; it ends at the first line with ';'.
                pending_root = (index, [index])
                if ";" in line:
                    scopes[-1]["roots"].append(line)
                    pending_root = None

        for _ in range(line.count("}")):
            if len(scopes) > 1:
                _prune_scope(scopes.pop(), kept, lines)

        for _ in range(line.count("{")):
            scopes.append({"declarations": [], "roots": []})

        index += 1

    for scope in reversed(scopes):
        _prune_scope(scope, kept, lines)

    return "\n".join(line for line, keep in zip(lines, kept) if keep)


def _prune_scope(scope, kept, lines):
    """Mark a scope's unreachable declarations for removal."""
    if not scope["declarations"]:
        return

    live = set()
    for root in scope["roots"]:
        live.update(TAG.findall(root))

    # Reachability runs down the chain: a live value makes the values its own right-hand side uses live.
    entries = {tag: rhs for _, _, tag, rhs in scope["declarations"]}
    changed = True
    while changed:
        changed = False
        for tag, rhs in entries.items():
            if tag not in live:
                continue
            for used in TAG.findall(rhs):
                if used not in live:
                    live.add(used)
                    changed = True

    for start, end, tag, _ in scope["declarations"]:
        if tag not in live:
            for line_index in range(start, end + 1):
                kept[line_index] = False


def prune_in_place(path):
    """Apply the reachability prune to a generated file, if it changes anything."""
    text = path.read_text(encoding="utf-8")
    pruned = prune_unreachable_temporaries(text)
    if pruned != text:
        path.write_text(pruned, encoding="utf-8", newline="\n")


#: No single emitted statement may exceed this many characters.  The generator's
#: chain rule is one partial derivative of the whole expression per mapped atom,
#: so an expression that is expanded before differentiation produces statements
#: quadratic in its size; a statement of hundreds of kilobytes makes
#: clang-format consume tens of gigabytes (the first VWN5 third tier reached
#: 20.9 GB).  The three-address normal form keeps statements small; this bound
#: turns a regression of that property into a named failure at generation time
#: instead of an out-of-memory kill hours later.
MAX_STATEMENT_CHARS = 65536


def check_statement_size(path, ey_path):
    """Refuse a generated file holding one statement over MAX_STATEMENT_CHARS."""
    text = path.read_text(encoding="utf-8")
    longest = max((len(line) for line in text.splitlines()), default=0)
    if longest > MAX_STATEMENT_CHARS:
        raise SystemExit(
            f"{ey_path.name}: a single emitted statement is {longest} characters "
            f"(limit {MAX_STATEMENT_CHARS}). The expression was expanded before "
            "differentiation instead of being put in the three-address normal form; "
            "see 'The derivative tiers' in docs/maintainer-guide.md. The committed "
            "kernel is untouched.")


def check_tier_declarations(generated_dir, functionals=FUNCTIONALS):
    """Cross-check every derivative tier's declarations against its definitions.

    A declaration is hand-written while its definition is generated, so a
    disagreement would otherwise reach link time on the registry.  In a partial
    run (`--only`), a kernel outside the selection is read from the committed
    generated directory, so the cross-check still reads the whole set.

    Returns a list of complaint strings; empty means the two sides agree.
    """
    declared = set()
    for suffix in TIER_SUFFIXES:
        # The public headers annotate the tier declarations with the export
        # macro; the generated definitions carry no macro, so the two sides
        # need different patterns.
        declaration = re.compile(
            rf"^(?:EXCGRID_XC_EXPORT\s+)?void\s+(\w+{suffix})\s*\(",
            re.MULTILINE)
        for site in TIER_DECLARATION_SITES:
            declared.update(declaration.findall(site.read_text(encoding="utf-8")))

    selected = {cpp_name for _, cpp_name in functionals}
    defined = set()
    for _, cpp_name in FUNCTIONALS:
        if cpp_name in selected:
            text = (generated_dir / cpp_name).read_text(encoding="utf-8")
        else:
            text = (GENERATED_DIR / cpp_name).read_text(encoding="utf-8")
        for suffix in TIER_SUFFIXES:
            declaration = re.compile(rf"^void\s+(\w+{suffix})\s*\(", re.MULTILINE)
            defined.update(declaration.findall(text))

    where = " or ".join(site.relative_to(ROOT).as_posix() for site in TIER_DECLARATION_SITES)
    complaints = []
    for name in sorted(declared - defined):
        complaints.append(
            f"{name} is declared in {where} but no generated kernel defines it - "
            "either its .ey asks for a tier or the declaration goes")
    for name in sorted(defined - declared):
        complaints.append(
            f"{name} is defined by a generated kernel but not declared in {where}")
    return complaints


def regenerate(output_dir, yacas_arg=None, clang_format_arg=None,
               kernel_timeout=KERNEL_TIMEOUT_SECONDS, functionals=FUNCTIONALS, jobs=1,
               device_output_dir=None, interval_functionals=INTERVAL_FUNCTIONALS):
    yacas = find_tool(yacas_arg, os.environ.get("EXCGRID_YACAS"),
                      [str(p) for p in YACAS_CANDIDATES], "yacas")
    clang_format = find_tool(clang_format_arg, os.environ.get("EXCGRID_CLANG_FORMAT"),
                             [str(p) for p in CLANG_FORMAT_CANDIDATES], "clang-format")

    # Forward slashes throughout (yacas mangles backslashes in paths).
    scripts_root = os.pathsep.join(
        [str(DEFS_DIR).replace("\\", "/"), yacas_scripts_dir(yacas)])
    print_lock = threading.Lock()

    def one(ey_name, cpp_name):
        ey_path = DEFS_DIR / ey_name
        out_path = output_dir / cpp_name
        with print_lock:
            print(f"generating {cpp_name}", flush=True)
        started = time.monotonic()
        try:
            generate_one(yacas, scripts_root, ey_path, out_path, clang_format,
                         kernel_timeout)
        finally:
            # Printed on the failure path too: a timed-out kernel's cost is what the next bound needs.
            with print_lock:
                print(f"  {cpp_name}: {time.monotonic() - started:.1f}s", flush=True)

    if jobs <= 1:
        for ey_name, cpp_name in functionals:
            one(ey_name, cpp_name)
    else:
        # Each kernel is an independent yacas process writing its own output
        # file; the byte comparison after this call is unchanged.  jobs is a
        # scheduling knob, never a change to what is generated.
        with concurrent.futures.ThreadPoolExecutor(max_workers=jobs) as pool:
            futures = [pool.submit(one, ey_name, cpp_name)
                       for ey_name, cpp_name in functionals]
            for future in concurrent.futures.as_completed(futures):
                future.result()

    # The interval-tier programs: straight-line templated headers from the same defs.
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    for ey_name, header_name in interval_functionals:
        ey_path = DEFS_DIR / ey_name
        out_path = output_dir / header_name
        with print_lock:
            print(f"generating {header_name}", flush=True)
        started = time.monotonic()
        try:
            generate_one(yacas, scripts_root, ey_path, out_path, clang_format,
                         kernel_timeout, INTERVAL_SHAPE)
        finally:
            with print_lock:
                print(f"  {header_name}: {time.monotonic() - started:.1f}s", flush=True)

    # The device pass: the same sources, staged with the device target set, so
    # the host and device outputs share one formula source and one printer.
    if device_output_dir is not None:
        device_output_dir = Path(device_output_dir)
        device_output_dir.mkdir(parents=True, exist_ok=True)

        with tempfile.TemporaryDirectory(prefix="excgrid-codegen-device-") as staging:

            def one_device(ey_name, cpp_name):
                staged = Path(staging) / ey_name
                staged.write_text(
                    "<? ExCppDevice := 1; ?>\n"
                    + (DEFS_DIR / ey_name).read_text(encoding="utf-8"),
                    encoding="utf-8", newline="\n")
                with print_lock:
                    print(f"generating cuda/{Path(cpp_name).stem}.cu", flush=True)
                generate_one(yacas, scripts_root, staged,
                             device_output_dir / (Path(cpp_name).stem + ".cu"),
                             clang_format, kernel_timeout)

            if jobs <= 1:
                for ey_name, cpp_name in functionals:
                    one_device(ey_name, cpp_name)
            else:
                with concurrent.futures.ThreadPoolExecutor(max_workers=jobs) as pool:
                    futures = [pool.submit(one_device, ey_name, cpp_name)
                               for ey_name, cpp_name in functionals]
                    for future in concurrent.futures.as_completed(futures):
                        future.result()


def select_functionals(only):
    """The `--only` selection, by .ey or .cpp stem; the whole table when absent."""
    if not only:
        return FUNCTIONALS

    wanted = {item.strip() for item in only.split(",") if item.strip()}
    known = {ey_name[:-3] for ey_name, _ in FUNCTIONALS}
    known |= {cpp_name[:-4] for _, cpp_name in FUNCTIONALS}
    interval_known = {ey_name[:-3] for ey_name, _ in INTERVAL_FUNCTIONALS}
    interval_known |= {Path(name).stem for _, name in INTERVAL_FUNCTIONALS}
    unknown = wanted - known - interval_known

    if unknown:
        raise SystemExit(f"--only names unknown functional(s): {', '.join(sorted(unknown))}")

    selected = [
        (ey_name, cpp_name)
        for ey_name, cpp_name in FUNCTIONALS
        if ey_name[:-3] in wanted or cpp_name[:-4] in wanted
    ]

    if not selected and not (wanted & interval_known):
        raise SystemExit("--only selected no functional")

    return selected


def select_interval(only):
    """The interval-tier selection for --only; the whole table when absent."""
    if not only:
        return INTERVAL_FUNCTIONALS
    wanted = {item.strip() for item in only.split(",") if item.strip()}
    return [
        (ey_name, header_name)
        for ey_name, header_name in INTERVAL_FUNCTIONALS
        if ey_name[:-3] in wanted or Path(header_name).stem in wanted
    ]


def main():
    parser = argparse.ArgumentParser(description="excgrid Yacas codegen driver")
    parser.add_argument("--check", action="store_true",
                        help="regenerate to a temp dir and diff against the committed outputs")
    parser.add_argument("--only", metavar="NAMES",
                        help="restrict to comma-separated functional names (development "
                             "and parallel-gate use; the full run is the release gate)")
    parser.add_argument("--yacas", help="path to the yacas binary")
    parser.add_argument("--clang-format", help="path to clang-format")
    parser.add_argument("--kernel-timeout", type=float, default=KERNEL_TIMEOUT_SECONDS,
                        metavar="SECONDS",
                        help="per-kernel yacas bound; 0 means no bound (default: %(default)s)")
    parser.add_argument("--jobs", type=int, default=1, metavar="N",
                        help="concurrent yacas processes (scheduling only; every selected "
                             "kernel is still regenerated and compared; default: 1)")
    args = parser.parse_args()

    if args.jobs < 1:
        raise SystemExit("--jobs must be at least 1")

    # subprocess treats timeout=0 as "kill immediately", not "no bound".
    kernel_timeout = None if args.kernel_timeout == 0 else args.kernel_timeout
    functionals = select_functionals(args.only)
    interval_functionals = select_interval(args.only)

    if args.check:
        with tempfile.TemporaryDirectory(prefix="excgrid-codegen-") as tmp:
            tmp_dir = Path(tmp)
            regenerate(tmp_dir, args.yacas, args.clang_format, kernel_timeout, functionals,
                       args.jobs, device_output_dir=tmp_dir / "device",
                       interval_functionals=interval_functionals)
            mismatches = []
            comparisons = [(GENERATED_DIR / cpp_name, tmp_dir / cpp_name)
                           for _, cpp_name in functionals]
            comparisons += [(GENERATED_DIR / header_name, tmp_dir / header_name)
                            for _, header_name in interval_functionals]
            comparisons += [
                (DEVICE_GENERATED_DIR / (Path(cpp_name).stem + ".cu"),
                 tmp_dir / "device" / (Path(cpp_name).stem + ".cu"))
                for _, cpp_name in functionals]
            for committed_path, fresh_path in comparisons:
                committed = (committed_path.read_text(encoding="utf-8")
                             if committed_path.exists() else "")
                fresh = fresh_path.read_text(encoding="utf-8")
                if committed != fresh:
                    label = (str(committed_path.relative_to(ROOT))
                             if committed_path.is_relative_to(ROOT)
                             else str(committed_path))
                    mismatches.append(label)
                    diff = "\n".join(difflib.unified_diff(
                        committed.splitlines(), fresh.splitlines(),
                        fromfile=label, tofile="regenerated", lineterm=""))
                    print(diff)
            tier_complaints = check_tier_declarations(tmp_dir, functionals)
            for complaint in tier_complaints:
                print(complaint)
            if mismatches or tier_complaints:
                print(f"freshness check FAILED: {len(mismatches)} generated file(s) out of sync, "
                      f"{len(tier_complaints)} tier declaration(s) unaccounted for")
                return 1
            scope = (f"{len(functionals) + len(interval_functionals)} selected output(s)"
                     if args.only else "every generated file")
            print(f"freshness check OK: {scope} matches its .ey source, and every "
                  "declared tier has a definition")
            return 0

    regenerate(GENERATED_DIR, args.yacas, args.clang_format, kernel_timeout, functionals,
               args.jobs, device_output_dir=DEVICE_GENERATED_DIR,
               interval_functionals=interval_functionals)

    # Before the manifest: a tree whose tiers do not link has not earned a blessing.
    tier_complaints = check_tier_declarations(GENERATED_DIR, functionals)
    for complaint in tier_complaints:
        print(complaint)
    if tier_complaints:
        print(f"regeneration wrote generated/, but {len(tier_complaints)} tier declaration(s) "
              "are unaccounted for; the manifest is NOT rewritten")
        return 1

    if args.only:
        print("partial regeneration (--only): the freshness manifest is NOT rewritten; "
              "run the full driver to bless the tree")
        return 0

    # Only the path that regenerated may bless; check_freshness.py reads this at commit time.
    blessed = check_freshness.write_manifest()
    print(f"freshness manifest rewritten: {blessed} source(s)")

    return 0


if __name__ == "__main__":
    sys.exit(main())
