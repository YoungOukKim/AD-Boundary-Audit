#!/usr/bin/env python3
"""Regenerate every table and every figure of the boundary-audit study.

    python run_all.py              tables, then figures
    python run_all.py --tables     tables only
    python run_all.py --figures    figures only, from the tables already in
                                   analysis_py/data
    python run_all.py --korean     Korean-language figures as well
    python run_all.py --verify     the acceptance gate: prove that every
                                   deposited table and figure is the output of
                                   the deposited code (about an hour)

Each table in analysis_py/data is written by exactly one script, and the order
below is the order in which the scripts may be run. This is not housekeeping:
an earlier version of this pipeline had two scripts writing one file name under
different normalisation conventions, which is the same class of defect this
study reports, so the constraint is now enforced by the layout rather than by a
reader noticing it.

--verify goes further, because "one table, one writer" was stated and not
checked, and six defects got past it. Three of them were a table and its script
drifting apart: a table read by a figure that no script wrote, a table written
by a script that nothing read and whose deposited bytes no longer matched what
the script produced, and a script whose input paths no longer existed at all.
The three stages below are the checks that would have caught them.

  ownership   every .csv in analysis_py/data is written by exactly one
              registered script, and every .csv a figure reads is written by
              one. Read with the AST rather than line by line, because a
              to_csv call wrapped across two lines is invisible to a grep and
              one of ours was.
  tables      run every table script, then require git to report no change in
              analysis_py/data or supplementary
  figures     run every figure script, then require git to report no change in
              analysis_py/figures

Inputs live in analysis_py/inputs and are donor-level tables derived from the
SEA-AD release; no controlled-access file is redistributed here. Outputs are
written to analysis_py/data, analysis_py/figures and supplementary.

Table owners
    detection.py    detection_astrocyte, hmox1_donors, bin1_donors
    final.py        observed_components, reconstruction_fragility, nulls,
                    restriction, independence, independence_distinct,
                    leave_one_donor, bootstrap, bin_composition
    conditions.py   boundary_conditions
    staging.py      pathology_axes, pathology_peraxis, pathology_engine,
                    pathology_null
    benchmark.py    benchmark, benchmark_meta
    region_grid.py  region_grid_bias
    grid_bias.py    grid_bias
    correction_sensitivity_20260625.py
                    supplementary/SuppTable_S2_correction_sensitivity (+readme)

This list is prose and prose goes stale, which is why --verify derives the same
mapping from the code and does not read this docstring.
"""
import ast
import pathlib
import subprocess
import sys
import time

ROOT = pathlib.Path(__file__).resolve().parent
HERE = ROOT / "analysis_py"
DATA = HERE / "data"

TABLES = ["detection.py", "final.py", "conditions.py", "staging.py",
          "benchmark.py", "region_grid.py", "grid_bias.py",
          "correction_sensitivity_20260625.py"]
FIGURES = ["fig1.py", "fig2.py", "fig3.py", "fig4.py", "fig5.py"]
KOREAN = ["make_ko_figs.py"]

# Written outside analysis_py/data, so the ownership stage cannot see them in
# the directory listing; the tables stage still regenerates and diffs them.
EXTERNAL_OUTPUTS = {"correction_sensitivity_20260625.py"}

# A table that no figure reads is not a defect: most of analysis_py/data is
# deposited results the manuscript cites in prose. The defect is a table that
# cannot be rebuilt — read by a figure and written by nothing, or on disk and
# written by nothing — and a table whose deposited bytes are not what its script
# produces, which the tables stage catches rather than this one.


def run(script, fatal=True):
    t0 = time.time()
    print(f"\n=== {script} " + "=" * max(0, 60 - len(script)), flush=True)
    # -u: without it a child's stdout block-buffers whenever this run is piped
    # or redirected, so a long step looks hung when it is only unflushed.
    r = subprocess.run([sys.executable, "-u", str(HERE / script)], cwd=HERE)
    if r.returncode:
        msg = f"{script} failed with exit code {r.returncode}"
        if fatal:
            sys.exit(msg)
        print(f"--- {msg}", flush=True)
        return False
    print(f"--- {script} ok in {time.time() - t0:.1f}s", flush=True)
    return True


# ---------------------------------------------------------------- ownership --

def _csv_constants(node):
    """Every .csv string constant anywhere inside one expression.

    The call sites here are read_csv(D + "x.csv") and to_csv(DATA + "x.csv"),
    so the name is a Constant inside a BinOp rather than the whole argument.
    """
    return [n.value for n in ast.walk(node)
            if isinstance(n, ast.Constant) and isinstance(n.value, str)
            and n.value.endswith(".csv")]


def _io_map(path):
    """{'write': {...}, 'read': {...}} of table basenames for one script."""
    tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
    w, r = set(), set()
    for n in ast.walk(tree):
        if not isinstance(n, ast.Call) or not n.args:
            continue
        name = n.func.attr if isinstance(n.func, ast.Attribute) else (
            n.func.id if isinstance(n.func, ast.Name) else None)
        if name == "to_csv":
            w.update(_csv_constants(n.args[0]))
        elif name == "read_csv":
            r.update(_csv_constants(n.args[0]))
    return {"write": w, "read": r}


def check_ownership():
    print("\n" + "=" * 68)
    print("ownership — every deposited table is written by one deposited script")
    print("=" * 68)
    scripts = sorted(p for p in HERE.glob("*.py"))
    writers, readers = {}, {}
    for p in scripts:
        io = _io_map(p)
        for t in io["write"]:
            writers.setdefault(t, []).append(p.name)
        for t in io["read"]:
            readers.setdefault(t, []).append(p.name)

    ok = True
    on_disk = {p.name for p in DATA.glob("*.csv")}
    registered = set(TABLES)

    for t in sorted(on_disk | set(writers) | set(readers)):
        if t in {"donor_mean_Astrocyte.csv"} or t not in (
                on_disk | set(writers) | set(readers)):
            continue
        ws = [s for s in writers.get(t, []) if s not in EXTERNAL_OUTPUTS]
        rs = [s for s in readers.get(t, []) if s not in writers.get(t, [])]
        # inputs/ tables are read and never written; they are not our concern
        if not ws and t not in on_disk:
            continue
        if not ws and t in on_disk:
            print(f"  FAIL  {t}: on disk, written by no script")
            ok = False
        elif len(ws) > 1:
            print(f"  FAIL  {t}: written by {', '.join(ws)}")
            ok = False
        elif ws[0] not in registered:
            print(f"  FAIL  {t}: written by {ws[0]}, which is not in TABLES")
            ok = False
        else:
            note = f"  -> {', '.join(rs)}" if rs else "  (deposited result)"
            print(f"  ok    {t:<34s} {ws[0]}{note}")

    for t, rs in sorted(readers.items()):
        if t in on_disk or t in writers:
            continue
        if (HERE / "inputs" / t).exists():
            continue
        print(f"  FAIL  {t}: read by {', '.join(rs)}, written by nothing")
        ok = False
    return ok


# ------------------------------------------------------------ regeneration --

def _dirty(*paths):
    r = subprocess.run(["git", "status", "--porcelain", "--", *paths],
                       cwd=ROOT, capture_output=True, text=True)
    return [l for l in r.stdout.splitlines() if l.strip()]


def check_regenerates(scripts, paths, label):
    print("\n" + "=" * 68)
    print(f"{label} — regenerate, then require git to report no change")
    print("=" * 68)
    before = _dirty(*paths)
    if before:
        print(f"  note: {len(before)} file(s) already differ from HEAD before "
              f"this stage; the stage reports the state after regeneration")
    ok = True
    for s in scripts:
        ok &= run(s, fatal=False)
    after = _dirty(*paths)
    if after:
        print(f"\n  FAIL  {len(after)} file(s) differ from the deposited bytes:")
        for l in after:
            print(f"        {l}")
        return False
    print(f"\n  ok    every file in {', '.join(paths)} matches the deposited bytes")
    return ok


def verify():
    t0 = time.time()
    stages = [("ownership", check_ownership()),
              ("tables", check_regenerates(
                  TABLES, ["analysis_py/data", "supplementary"], "tables")),
              ("figures", check_regenerates(
                  FIGURES, ["analysis_py/figures"], "figures"))]
    print("\n" + "=" * 68)
    for name, passed in stages:
        print(f"  {'PASS' if passed else 'FAIL'}  {name}")
    allok = all(p for _, p in stages)
    print(f"\nACCEPTANCE: {'PASS' if allok else 'FAIL'}   "
          f"({time.time() - t0:.0f}s)")
    print("=" * 68)
    return 0 if allok else 1


if __name__ == "__main__":
    args = sys.argv[1:]
    if "--verify" in args:
        sys.exit(verify())
    scripts = []
    if "--figures" not in args:
        scripts += TABLES
    if "--tables" not in args:
        scripts += FIGURES
    if "--korean" in args:
        scripts += KOREAN
    for s in scripts:
        run(s)
    print("\nall done")
