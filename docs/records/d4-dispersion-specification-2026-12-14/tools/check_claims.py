#!/usr/bin/env python3
"""Claims-to-records check for the D4 dispersion specification manuscript.

The claims bind to public sources only:

* the excgrid oracle record at tag v0.24.0 for the numbers that release
  governs (the CsF offset and its closure, the caffeine two-body ratio, the
  partial charges and the coordination numbers);
* the excgrid fix-release record, `d4-conventions-and-hessian-0.26.0.md`, at
  tag v0.26.0 for the numbers that release moves: the 108-row and 425-row
  agreement, the gradient, the Hessian ladder and the cross-checks, the
  twelve-element ranges, the missing-term errors and the reference-weight
  counts.  Before the tag is cut the record is read from origin/main and the
  checker says so; after it, the tag is used;
* the paper's own supplement and prototype records, which ship with it: the
  two frequency JSONs, the methane grid-check records (`methane/gridcheck/`),
  and the specification-test record (`specd4/spec_test.json`, regenerated
  from the v0.26.4 inputs; its inputs are checked against the tag below).
  The tag v0.26.4 directory `docs/records/d4-dispersion-specification-2026-12-14/`
  holds the same inputs and recorded outputs as a public deposit.

Run from the paper directory:

    python -I tools/check_claims.py --excgrid /path/to/excgrid

Exit status 0 when every claim resolves.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import re
import subprocess
import sys
from pathlib import Path

TAG_ORACLE = "v0.24.0"
ORACLE = "docs/records/dispersion-oracle-records-0.23.0.md"
TAG_RELEASE = "v0.26.0"
TAG_RELEASE_D = "v0.26.4"
RELEASE = "docs/records/d4-conventions-and-hessian-0.26.0.md"

# (label, manuscript token, oracle-record token)
ORACLE_CLAIMS = [
    ("CsF relative difference before", r"3\% for CsF", "3.08e-2"),
    ("charge difference", r"6.4\times10^{-13}", "6.4e-13"),
    ("coordination-number difference", r"1.9\times10^{-11}", "1.9e-11"),
]

# (label, manuscript token, release-record token)
RELEASE_CLAIMS = [
    ("108-row worst difference", r"3.04\times10^{-8}", "3.04e-8"),
    
    ("425-row worst difference", r"5.7\times10^{-8}", "5.7e-8"),
    ("gradient difference", r"7.1\times10^{-11}", "7.1e-11"),
    ("Hessian vs dftd4 FD", r"3.9\times10^{-11}", "3.9e-11"),
    ("reference step disagreement", r"2.9\times10^{-10}", "2.9e-10"),
    
    ("twelve-element range, Nb", r"6.6\times10^{-2}", "Nb 6.6e-2"),
    ("twelve-element range, Ba", r"1.6\times10^{-1}", "Ba 1.6e-1"),
    ("missing-term error, PBE", r"2.6\times10^{-9}", "2.60e-9"),
    
]


def git_show(clone: str, ref: str, path: str) -> str | None:
    result = subprocess.run(
        ["git", "-C", clone, "show", f"{ref}:{path}"],
        capture_output=True, text=True, encoding="utf-8", errors="replace",
    )
    return result.stdout if result.returncode == 0 else None


def release_record(clone: str) -> tuple[str | None, str | None]:
    text = git_show(clone, TAG_RELEASE, RELEASE)
    if text is not None:
        return text, TAG_RELEASE
    text = git_show(clone, "origin/main", RELEASE)
    if text is not None:
        return text, "origin/main"
    return None, None


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--excgrid", required=True, help="excgrid clone path")
    parser.add_argument("--paper", default=".", help="paper directory")
    args = parser.parse_args(argv)

    paper = Path(args.paper)
    tex = " ".join((paper / "main.tex").read_text(encoding="utf-8").split())
    resolved = 0
    unresolved: list[str] = []

    oracle_text = git_show(args.excgrid, TAG_ORACLE, ORACLE)
    for label, tex_token, rec_token in ORACLE_CLAIMS:
        ok_tex = tex_token in tex
        ok_rec = oracle_text is not None and rec_token in oracle_text
        if ok_tex and ok_rec:
            resolved += 1
        else:
            unresolved.append(
                f"{label}: manuscript={'yes' if ok_tex else 'MISSING'}, "
                f"record={'yes' if ok_rec else 'MISSING'} ({ORACLE} at {TAG_ORACLE})")

    release_text, release_ref = release_record(args.excgrid)
    if release_ref != TAG_RELEASE:
        print(f"NOTE release record read from {release_ref}, not {TAG_RELEASE}")
    for label, tex_token, rec_token in RELEASE_CLAIMS:
        ok_tex = tex_token in tex
        ok_rec = release_text is not None and rec_token in release_text
        if ok_tex and ok_rec:
            resolved += 1
        else:
            unresolved.append(
                f"{label}: manuscript={'yes' if ok_tex else 'MISSING'}, "
                f"record={'yes' if ok_rec else 'MISSING'} ({RELEASE})")

    element_ok = (
        "85" in tex and "425" in tex
        and release_text is not None
        and "Z = 1..85" in release_text and "425" in release_text
        and "5.7e-8" in release_text
    )
    if element_ok:
        resolved += 1
    else:
        unresolved.append("425-row element probe over Z = 1..85")

    test_text = git_show(args.excgrid, TAG_RELEASE, "tests/d4_test.cpp")
    caffeine_ok = (test_text is not None
                   and "1.0000000019465933" in test_text
                   and "0.99758" in tex and "to $2\\times10^{-9}$" in tex)
    if caffeine_ok:
        resolved += 1
    else:
        unresolved.append("caffeine two-body ratio (the v0.26.0 test pin "
                          "1.0000000019465933)")

    counts_ok = (
        all(token in tex for token in ("169 receive one", "92 receive three"))
        and release_text is not None
        and all(token in release_text for token in
                ("169 states at one Gaussian", "92 at three",
                 "84 in the", "CN-0 bin"))
    )
    if counts_ok:
        resolved += 1
    else:
        unresolved.append("reference-weight counts on the binning column "
                          "(169 x 1, 92 x 3, 84 in the zero bin)")

    freq_path = paper / "supplement" / "frequency_stationary_def2tzvp.json"
    pbe_path = paper / "supplement" / "frequency_pbe_only_def2tzvp.json"
    try:
        rec = json.loads(freq_path.read_text(encoding="utf-8"))["B_stationary"]
        pbe = json.loads(pbe_path.read_text(encoding="utf-8"))
        f = [float(x) for x in rec["freq"]]
        direct = [float(x) for x in rec["shift_first_order_excgrid_fixed"]]
        exact = [float(x) for x in rec["shift_exact_excgrid_fixed"]]
        total = [float(x) for x in pbe["total_d4_effect"]]
        freq_tokens = all(f"{v:.1f}" in tex for v in f)
        rows = [f"{f[i]:.1f} & ${direct[i]:+.2f}$ & ${exact[i]:+.2f}$ & ${total[i]:+.2f}$"
                for i in range(len(f))]
        rows_ok = all(r in tex for r in rows)
        ok = (freq_tokens and rows_ok and len(f) == 12
              and int(rec["n_imaginary"]) == 0
              and abs(min(direct) + 0.83) < 1e-2 and abs(max(direct) - 0.13) < 1e-2
              and abs(min(total) + 2.71) < 1e-2 and abs(max(total) - 3.43) < 1e-2
              and abs(float(rec["max_fixed_minus_pr410"]) - 1.1e-7) < 1e-8
              and abs(float(rec["R_OO_angstrom"]) - 2.886) < 1e-3
              and abs(float(pbe["R_OO_angstrom"]) - 2.894) < 1e-3)
        detail = (f"direct {min(direct):.2f}..{max(direct):.2f}, "
                  f"total {min(total):.2f}..{max(total):.2f}, "
                  f"rows {'ok' if rows_ok else 'missing'}")
    except (OSError, ValueError, KeyError):
        ok, detail = False, "files missing"
    if ok:
        resolved += 1
    else:
        unresolved.append(f"stationary-point frequency table ({detail})")

    timing_ok = False
    try:
        timing = json.loads((paper / "measurements" / "hessian_timing.json")
                            .read_text(encoding="utf-8"))
        # The recorded digest is over the LF file; a zip exported on Windows
        # can carry CRLF, so normalise before hashing.
        source = (paper / "measurement" / "hessian_timing.cpp").read_bytes()
        source = source.replace(b"\r\n", b"\n")
        recorded = timing["build"]["driver_source_sha256"]
        si = (paper / "supplement" / "table-hessian-timing.tex").read_text(
            encoding="utf-8")
        table_ratios = []
        for line in si.splitlines():
            if line.count("&") == 4 and line.rstrip().endswith("\\\\"):
                try:
                    table_ratios.append(float(line.split("&")[-1]
                                              .rstrip().rstrip("\\\\").strip()))
                except ValueError:
                    pass
        record_ratios = [s["fd"]["0.001"]["ratio_to_analytic"]
                         for s in timing["systems"]]
        ratios_match = (len(table_ratios) == len(record_ratios) == 6
                        and all(abs(t - r) / r < 0.05
                                for t, r in zip(table_ratios, record_ratios)))
        timing_ok = (hashlib.sha256(source).hexdigest() == recorded
                     and len(timing["systems"]) == 6
                     and all(s.get("charge") is not None
                             for s in timing["systems"])
                     and ("Table~S1" in tex or "Table~\\ref{tab:timing}" in tex)
                     and ratios_match)
    except (OSError, ValueError, KeyError):
        timing_ok = False
    if timing_ok:
        resolved += 1
    else:
        unresolved.append("Hessian timing record (driver digest, six "
                          "systems, SI table)")

    table_ok = False
    try:
        sys.path.insert(0, str(paper / "tools"))
        import realistic_errors
        record = json.loads((paper / "measurements" / "realistic_errors.json")
                            .read_text(encoding="utf-8"))
        emitted = realistic_errors.latex_table(record)
        shipped = (paper / "figures" / "realistic-table.tex").read_text(
            encoding="utf-8")
        table_ok = (emitted.strip() == shipped.strip()
                    and "\\input{figures/realistic-table}" in tex)
    except (OSError, ValueError, KeyError, ImportError):
        table_ok = False
    if table_ok:
        resolved += 1
    else:
        unresolved.append("realistic-chemistry table (record -> generator -> "
                          "figures/realistic-table.tex)")


    realistic_ok = False
    try:
        r = subprocess.run(
            ["git", "-C", args.excgrid, "show",
             f"{TAG_RELEASE_D}:docs/records/d4-realistic-chemistry-0.26.1/"
             "records/d4_variant_energies.json"],
            capture_output=True)
        energies_doc = json.loads(r.stdout)
        e_var = energies_doc["energies"]
        worst = max(abs(rec["energy"] - e_var["dftd4-4.3.1"][coll][name]["energy"])
                    for coll, recs in e_var["papers"].items()
                    for name, rec in recs.items())
        kcal = worst * 627.5094740631
        ref_all = e_var["dftd4-4.3.1"]
        worst_all = max(abs(rec["energy"] - ref_all[coll][name]["energy"])
                        for var, bycoll in e_var.items()
                        if var not in ("fixed", "dftd4-4.3.1")
                        for coll, recs in bycoll.items()
                        for name, rec in recs.items()) * 627.5094740631
        realistic_ok = (abs(kcal - 0.082) < 5e-4
                        and worst_all < 0.1
                        and energies_doc["counts"]["total"] == 400
                        and r"0.08\,kcal/mol" in tex
                        and "LaCl" in tex
                        and "400 structures" in tex
                        and "factor of 3.4" in tex
                        and "metal hydrides and fluorides" in tex
                        and release_text is not None and "Cr 2.4" in release_text)
    except (OSError, ValueError, KeyError, TypeError):
        realistic_ok = False
    if realistic_ok:
        resolved += 1
    else:
        unresolved.append("realistic-chemistry paragraph numbers")

    evidence_ok = False
    try:
        digests = {
            "docs/records/d4-realistic-chemistry-0.26.1/records/"
            "d4_variant_energies.json":
                "02b4b1d8f39bb8740686bb2a221dc4f3b87ee075427510d7c59fab4f921e6fd9",
            "docs/records/d4-realistic-chemistry-0.26.1/records/"
            "dftd4_reference_energies.json":
                "bfd5cd3ea571e5732e9f42ec06a73f617a218fd064e3de40114c9975e4211eff",
        }
        evidence_ok = "d4-dispersion-specification-2026-12-14" in tex
        for path, want in digests.items():
            r = subprocess.run(
                ["git", "-C", args.excgrid, "show", f"{TAG_RELEASE_D}:{path}"],
                capture_output=True)
            evidence_ok = evidence_ok and r.returncode == 0 \
                and hashlib.sha256(r.stdout).hexdigest() == want
    except (OSError, ValueError, KeyError):
        evidence_ok = False
    if evidence_ok:
        resolved += 1
    else:
        unresolved.append("realistic-chemistry evidence digests at v0.26.4")

    # v0.26.1 release evidence shipped with the package: the test log (ladder,
    # symmetry, CsF) and the PR #410 run.
    release_ok = 0
    try:
        log = (paper / "measurements" / "excgrid-v0.26.1-d4-tests.log").read_text(
            encoding="utf-8")
        pairs = re.findall(r"asym ([0-9.e+-]+) trans ([0-9.e+-]+)", log)
        asym = max(float(a) for a, _ in pairs)
        trans = max(float(t) for _, t in pairs)
        ladder = 0.0
        for line in log.splitlines():
            if line.startswith("d4-hessian "):
                nums = re.findall(r"([0-9]+\.[0-9]+e[+-][0-9]+)", line)
                if len(nums) >= 4:
                    ladder = max(ladder, max(float(x) for x in nums[:4]))
        csf = re.search(r"x-t0 csf\s+charge\s+0\s+rel\s+([0-9.e+-]+)", log)
        hess_ok = (ladder < 5e-14 and "agrees to $5\\times10^{-14}$" in tex
                   and abs(asym - 2.711e-20) < 1e-22
                   
                   and abs(trans - 2.448e-19) < 1e-21
                   )
        csf_ok = (csf is not None
                  and abs(float(csf.group(1)) - 1.626e-9) < 1e-11)
        pr410 = json.loads((paper / "measurements" /
                            "pr410_compare_v0261.json").read_text(encoding="utf-8"))
        worst_pr = max(row["max_abs_excgrid_minus_pr410"] for row in pr410)
        pr_ok = (abs(worst_pr - 3.949e-11) < 1e-13
                 and "4.0\\times10^{-11}" in tex)
        tad = json.loads((paper / "measurements" /
                          "tad_hessian_compare.json").read_text(encoding="utf-8"))
        tad_worst = tad["summary"]["max_abs_H_tad_minus_excgrid"]
        tad_ok = (abs(tad_worst - 4.926e-11) < 1e-13
                  and "4.9\\times10^{-11}" in tex)
        release_ok = int(hess_ok) + int(csf_ok) + int(pr_ok) + int(tad_ok)
    except (OSError, ValueError, KeyError):
        release_ok = 0
    resolved += release_ok
    if release_ok != 4:
        unresolved.append(f"v0.26.1 release evidence ({release_ok} of 4: "
                          "ladder/symmetry, CsF, PR #410, tad-dftd4)")

    spec_ok = False
    try:
        spec_src = (paper / "specd4" / "specd4.py").read_text(encoding="utf-8")
        spec = json.loads((paper / "specd4" / "spec_test.json").read_text(
            encoding="utf-8"))
        s54, s85 = "54 molecules (108 energies)", "85 elements (425 energies)"

        def sci(v):
            m, e = f"{v:.1e}".split("e")
            return m + "\\times10^{" + str(int(e)) + "}"

        w = spec["as specified"]
        ok = (
            all(w[s]["above_1e6"] == 0 for s in (s54, s85))
            and w[s54]["at"] == "rbh/two" and w[s85]["at"] == "XH*1.5/Z58"
            and sci(w[s54]["worst"]) == "8.6\\times10^{-13}"
            and sci(w[s85]["worst"]) == "5.0\\times10^{-12}"
            and "8.6\\times10^{-13}" in tex and "5.0\\times10^{-12}" in tex
            and "CeH" in tex
        )
        ablations = ["no cap", "one Gaussian per state", "bin on refcovcn",
                     "no zero clip", "secondary by own element",
                     "use tabulated secq", "charged three-body C6"]
        for v in ablations:
            worst = max(spec[v][s54]["worst"], spec[v][s85]["worst"])
            ok = ok and worst > 1e-4 and sci(worst) in tex
        ok = ok and (
            spec["no cap"][s85]["at"] == "XF6/Z85"
            and spec["one Gaussian per state"][s54]["at"] == "csf/two"
            and spec["one Gaussian per state"][s85]["at"] == "XH*1.5/Z19"
            and spec["bin on refcovcn"][s85]["at"] == "X2/Z56"
            and spec["no zero clip"][s85]["at"] == "XH/Z3"
            and spec["secondary by own element"][s85]["at"] == "XF6/Z41"
            and spec["use tabulated secq"][s85]["at"] == "XF6/Z24"
            and spec["charged three-body C6"][s54]["at"]
                == "s22_benzene_dimer_parallel/atm"
            and all(name in tex for name in
                    ("AtF$_6$", "CsF, KH", "Ba$_2$", "LiH", "NbF$_6$",
                     "CrF$_6$", "benzene dimer"))
        )
        ok = ok and all(tok in spec_src for tok in
                        ("BETA1, GAMMA, BETA2 = 3.0, 2.0, 6.0", "K0 = 7.5",
                         "CAP = 8.0", "NBIN_MAX = 19", "sys.float_info.min"))
        ok = ok and all(tok in tex for tok in
                        ("\\beta_1=3", "\\gamma=2", "\\beta_2=6", "k_0=7.5",
                         "e^{8-\\mCN}", "1.5\\times10^{-154}"))
        ok = ok and 200 <= len(spec_src.splitlines()) <= 300
    except (OSError, ValueError, KeyError):
        ok = False
    if ok:
        resolved += 1
    else:
        unresolved.append("specification test (Table II) and the appendix "
                          "constants")

    inputs_ok = False
    try:
        inputs_ok = True
        for local, repo in [
            ("dftd4_4.3.1_derivatives.json",
             "tests/data/oracles/dftd4_4.3.1_derivatives.json"),
            ("dispersion_fixtures.json", "tests/data/dispersion_fixtures.json"),
            ("d4_element_probe.json", "tests/data/d4_element_probe.json"),
        ]:
            r = subprocess.run(
                ["git", "-C", args.excgrid, "show", f"{TAG_RELEASE_D}:{repo}"],
                capture_output=True)
            # The recorded files are LF; a zip exported on Windows can
            # carry CRLF, so normalise both sides before hashing.
            data = (paper / "specd4" / local).read_bytes().replace(b"\r\n", b"\n")
            have = hashlib.sha256(data).hexdigest()
            blob = r.stdout.replace(b"\r\n", b"\n")
            inputs_ok = (inputs_ok and r.returncode == 0
                         and hashlib.sha256(blob).hexdigest() == have)
    except (OSError, ValueError, KeyError):
        inputs_ok = False
    if inputs_ok:
        resolved += 1
    else:
        unresolved.append("specification-test inputs match excgrid v0.26.4")

    methane_ok = False
    try:
        mb = json.loads((paper / "methane" / "frequency_methane_dimer_def2tzvp.json")
                        .read_text(encoding="utf-8"))["B_stationary"]
        mp = json.loads((paper / "methane" /
                         "frequency_methane_pbe_only_def2tzvp.json")
                        .read_text(encoding="utf-8"))
        f = [float(x) for x in mb["freq"]]
        first = [float(x) for x in mb["shift_first_order_excgrid_fixed"]]
        exact = [float(x) for x in mb["shift_exact_excgrid_fixed"]]
        npb = [float(x) for x in mp["freq_pbe"]]
        tot = [float(x) for x in mp["total_d4_effect"]]
        rows = [f"{f[i]:.1f} & ${first[i]:+.2f}$ & ${exact[i]:+.2f}$ & ${tot[i]:+.1f}$"
                for i in range(6)]
        intra_first = first[6:]
        intra_tot = tot[6:]
        pct = [abs(first[i]) / f[i] * 100.0 for i in range(1, 6)]
        methane_ok = (
            len(f) == 24 and len(npb) == 24 and int(mb["n_imaginary"]) == 0
            and all(r in tex for r in rows)
            and abs(float(mp["R_CC_angstrom"]) - 4.015) < 1e-3
            and "4.015" in tex
            and abs(float(mp["R_CC_angstrom"]) - float(mb["R_OO_angstrom"]) - 0.2695) < 1e-3
            and "0.27" in tex
            and abs(float(mp["binding_kcal_no_cp"]) + 0.190) < 5e-3
            and "0.19\\,kcal/mol" in tex
            and abs(min(npb[:6]) - 16.1) < 0.1 and abs(max(npb[:6]) - 47.0) < 0.1
            and "16 and 47" in tex
            and abs(min(tot[:6]) - 11.9) < 0.1 and abs(max(tot[:6]) - 31.9) < 0.1
            and "12 to 32" in tex
            and f"${min(intra_tot):+.1f}$ to ${max(intra_tot):+.1f}$" in tex
            and f"${min(intra_first):+.2f}$ to ${max(intra_first):+.2f}$" in tex
            and f"{f[6]:.0f} to {f[-1]:.0f}" in tex
            and "2.6 to 5.2" in tex and "4 to 12\\%" in tex
            and abs(max(pct) - 12.4) < 1.0 and abs(min(pct) - 3.8) < 0.5
            and abs(float(mb["max_gradient_total"]) - 8.2e-7) < 1e-8
            
            and abs(float(mp["max_gradient"]) - 1.32e-6) < 1e-8
            and "below $4\\times10^{-6}$" in tex
            and abs(max(abs(first[i] - exact[i]) for i in range(6)) - 0.29) < 0.01
            and "0.3\\,\\wn" in tex
            
        )
    except (OSError, ValueError, KeyError):
        methane_ok = False
    if methane_ok:
        resolved += 1
    else:
        unresolved.append("methane dimer table (Table VII) and the PBE-only "
                          "record")

    eeq_ok = False
    try:
        spec_rec = json.loads((paper / "specd4" / "spec_test.json").read_text(
            encoding="utf-8"))
        fix = json.loads((paper / "specd4" / "dispersion_fixtures.json").read_text(
            encoding="utf-8"))
        probe = json.loads((paper / "specd4" / "d4_element_probe.json").read_text(
            encoding="utf-8"))
        cs_src = (paper / "specd4" / "check_spec.py").read_text(encoding="utf-8")
        eeq = spec_rec["eeq hardness in zeta"]["85 elements (425 energies)"]
        n_energies = 2 * len(fix["molecules"]) + len(probe["rows"])
        eeq_ok = (
            eeq["above_1e6"] == 417 and eeq["rows"] == 425
            and abs(eeq["worst"] - 2.018) < 5e-4 and eeq["at"] == "X2/Z55"
            and abs(1.0 + eeq["worst"] - 3.018) < 5e-4
            and "417 of the 425" in tex and "factor of 3.02" in tex
            and "\\texttt{chemical\\_hardness}" in tex and "EEQ hardness" in tex
            and "eeq hardness in zeta" in cs_src
            and n_energies == 533 and len(fix["molecules"]) == 54
            and len(probe["rows"]) == 425
            and "533 energies" in tex and "533 structures" not in tex
            and ("SEC_ELEMENT = {1: 1, 6: 6, 7: 7, 8: 6, 9: 8, 10: 7, "
                 "11: 9, 17: 17}") in cs_src
            and "(F$_2$ with those of Na)" in tex
        )
    except (OSError, ValueError, KeyError):
        eeq_ok = False
    if eeq_ok:
        resolved += 1
    else:
        unresolved.append("EEQ-hardness-in-zeta ablation (417 of 425 probes, "
                          "factor 3.02), 533 energies, Table I caption")

    grid_ok = False
    try:
        gc = json.loads((paper / "methane" / "gridcheck" / "grid_check.json")
                        .read_text(encoding="utf-8"))
        dg = json.loads((paper / "methane" / "gridcheck" / "direct_grid.json")
                        .read_text(encoding="utf-8"))
        cp = json.loads((paper / "methane" / "gridcheck" / "cp.json").read_text(
            encoding="utf-8"))
        mb = json.loads((paper / "methane" / "frequency_methane_dimer_def2tzvp.json")
                        .read_text(encoding="utf-8"))["B_stationary"]
        mp = json.loads((paper / "methane" /
                         "frequency_methane_pbe_only_def2tzvp.json")
                        .read_text(encoding="utf-8"))
        g3, g5 = gc["grid3"], gc["grid5"]
        same3 = (max(abs(a - b) for a, b in zip(g3["freq_pbe_d4"], mb["freq"][:6])) < 1e-6
                 and max(abs(a - b) for a, b in zip(g3["freq_pbe"], mp["freq_pbe"][:6])) < 1e-6
                 and max(abs(a - b) for a, b in zip(g3["total"],
                                                     mp["total_d4_effect"][:6])) < 1e-6)
        move = max(max(abs(a - b) for a, b in zip(g3["freq_pbe_d4"], g5["freq_pbe_d4"])),
                   max(abs(a - b) for a, b in zip(g3["freq_pbe"], g5["freq_pbe"])))

        def paired(g):
            ov = g["overlap_inter"]
            pairs = [max(range(6), key=lambda j: ov[i][j]) for i in range(6)]
            return pairs, [g["freq_pbe_d4"][i] - g["freq_pbe"][pairs[i]] for i in range(6)]

        p3, t3 = paired(g3)
        p5, t5 = paired(g5)
        diag3 = [g3["overlap_inter"][i][i] for i in range(6)]
        d45 = max(abs(a - b) for a, b in zip(dg["grid3"]["exact_shift"],
                                              dg["grid5"]["exact_shift"]))
        grid_ok = (
            same3 and len(g3["freq_pbe_d4"]) == 6 and len(g5["freq_pbe_d4"]) == 6
            and abs(move - 7.04) < 0.05 and "by up to 7\\,\\wn" in tex
            and len(set(p3)) == 6 and len(set(p5)) == 6
            and abs(min(t3) - 11.93) < 0.05 and abs(max(t3) - 31.89) < 0.05
            and "12 to 32" in tex
            and abs(min(t5) - 9.70) < 0.05 and abs(max(t5) - 31.13) < 0.05
            and "10 to 31\\,\\wn" in tex
            and all(diag3[i] >= 0.978 for i in (0, 3, 4, 5))
            and all(diag3[i] < 0.01 for i in (1, 2))
            and g3["overlap_inter"][1][2] >= 0.99
            and g3["overlap_inter"][2][1] >= 0.99
            and abs(g3["freq_pbe"][2] - g3["freq_pbe"][1] - 0.06) < 0.005
            and p5[:3] != [0, 1, 2]
            and all(g5["overlap_inter"][i][p5[i]] >= 0.999 for i in range(3))
            and "0.978" in tex and "0.06\\,\\wn" in tex and "same geometries" in tex
            and max(abs(a - b) for a, b in zip(dg["grid3"]["exact_shift"],
                                               mb["shift_exact_excgrid_fixed"][:6])) < 1e-6
            and d45 < 0.2 and abs(d45 - 0.172) < 0.002
            and "less than 0.2\\,\\wn" in tex
            and abs(cp["binding_cp_kcal"] + 0.1647) < 1e-3
            and "0.16\\,kcal/mol" in tex
        )
    except (OSError, ValueError, KeyError):
        grid_ok = False
    if grid_ok:
        resolved += 1
    else:
        unresolved.append("methane grid check (grid 5 frequencies, overlap "
                          "pairing, direct shifts, counterpoise binding)")

    grad_ok = False
    try:
        grad = json.loads((paper / "specd4" / "grad_test.json").read_text(
            encoding="utf-8"))
        rows = grad["rows"]
        gs_src = (paper / "specd4" / "grad_spec.py").read_text(encoding="utf-8")
        worst = float(grad["worst"])
        mant, expn = f"{worst:.1e}".split("e")
        tok = mant + "\\times10^{" + str(int(expn)) + "}"
        grad_ok = (
            len(rows) == 108 and len({r["fixture"] for r in rows}) == 54
            and sum(1 for r in rows if r["atm"]) == 54
            and all(r["max_abs_err"] <= worst for r in rows)
            and worst < 3e-13 and abs(worst - 2.861e-13) < 5e-16
            and grad["at"] == "s22_adenine_thymine_wc/two"
            and tok == "2.9\\times10^{-13}" and tok in tex
            and "gradients of 54 molecules" in tex
            and "Richardson-extrapolated finite differences" in tex
            and "(4 * fd(5e-4) - fd(1e-3)) / 3" in gs_src
        )
    except (OSError, ValueError, KeyError):
        grad_ok = False
    if grad_ok:
        resolved += 1
    else:
        unresolved.append("gradient specification test (grad_test.json: 108 "
                          "rows over 54 molecules, worst 2.9e-13)")

    stress_ok = False
    try:
        st = json.loads((paper / "measurement" / "high_cn_stress.json").read_text(
            encoding="utf-8"))
        c8, c14 = st["cases"]["CH8"], st["cases"]["CH14"]
        ss_src = (paper / "measurement" / "high_cn_stress.py").read_text(encoding="utf-8")
        stress_ok = (
            abs(c8["central_mcn_formula"] - 8.0) < 0.1
            and abs(c8["central_cn_formula"] - c8["central_cn_probe"]) < 1e-12
            and c8["guard_below_threshold"] is False
            and abs(c8["max_abs_diff_richardson"] - 5.14e-15) < 0.2e-15
            and abs(c14["central_mcn_formula"] - 14.0) < 0.1
            and c14["guard_below_threshold"] is True
            and c14["carbon_weight_sum"] < 1e-200
            and abs(c14["max_abs_diff_richardson"] - 5.58e-14) < 0.2e-14
            and "5.6\\times10^{-14}" in tex and "CH$_{14}$" in tex
            and "falls below the guard" in tex
            and "1e-3" in ss_src and "5e-4" in ss_src
        )
    except (OSError, ValueError, KeyError):
        stress_ok = False
    if stress_ok:
        resolved += 1
    else:
        unresolved.append("high-coordination stress case (high_cn_stress.json)")

    total_claims = resolved + len(unresolved)
    print(f"Checked {total_claims} claims ({resolved} resolved, "
          f"{len(unresolved)} unresolved).")
    for item in unresolved:
        print(f"UNRESOLVED {item}")
    return 0 if not unresolved else 1


if __name__ == "__main__":
    sys.exit(main())
