"""pmmd regression testbench runner.

    python tb/run_tb.py                    # smoke tests (seconds)
    python tb/run_tb.py --tag regression   # full regression (several minutes)
    python tb/run_tb.py --tag all -j 4     # everything, 4 cases in parallel
    python tb/run_tb.py --case extract_L100
    python tb/run_tb.py --list

Each case runs the real command (`python -m pmmd.cli ...`) in tb-results/<run>/<case>/,
then its checks are applied to the exit code, stdout/stderr and the files it wrote.
Outputs (ignored by git):
    tb-results/<run>/tb.log          full log of every case and check
    tb-results/<run>/junit.xml       JUnit report (CI, IDEs)
    tb-results/<run>/report.md       summary table (CI job summary)
    tb-results/<run>/<case>/         the case's outputs, stdout.txt, stderr.txt
Exit code: 0 if every case passes, 1 otherwise.
"""
from __future__ import annotations

import argparse
import concurrent.futures as cf
import csv
import datetime
import logging
import os
import pathlib
import subprocess
import sys
import time
import xml.etree.ElementTree as ET

import numpy as np
import yaml

ROOT = pathlib.Path(__file__).resolve().parents[1]
LOG = logging.getLogger("tb")


# ------------------------------------------------------------------ checks
def _csv(path):
    with open(path, encoding="utf-8") as f:
        rows = list(csv.reader(f))
    return rows[0], rows[1:]


def _column(path, name):
    hdr, rows = _csv(path)
    if name not in hdr:
        raise KeyError(f"column {name!r} not in {path.name}: {hdr}")
    k = hdr.index(name)
    return np.array([float(r[k]) for r in rows])


def _compare(measured, spec):
    """Tolerance compare; returns (ok, description)."""
    if "min" in spec or "max" in spec:
        lo, hi = spec.get("min", -np.inf), spec.get("max", np.inf)
        return lo <= measured <= hi, f"{measured:.6g} in [{lo:g}, {hi:g}]"
    exp = spec["expected"]
    if "rel" in spec:
        err = abs(measured - exp) / abs(exp)
        return err <= spec["rel"], f"{measured:.6g} vs {exp:g} (err {err * 100:.2f} %, tol {spec['rel'] * 100:g} %)"
    tol = spec.get("abs", 0.0)
    return abs(measured - exp) <= tol, f"{measured:.6g} vs {exp:g} (diff {measured - exp:+.3g}, tol ±{tol:g})"


def _value(ref: dict, run_dir: pathlib.Path, here: pathlib.Path) -> float:
    """Resolve {case?, fom} or {case?, file, column, row} to a number."""
    d = run_dir / ref["case"] if "case" in ref else here
    if not d.is_dir():
        raise LookupError(f"case {ref['case']!r} was not run")
    if "fom" in ref:
        _, rows = _csv(d / "figures_of_merit.csv")
        return {r[0]: float(r[1]) for r in rows}[ref["fom"]]
    return float(_column(d / ref["file"], ref["column"])[ref.get("row", -1)])


def _label(ref: dict) -> str:
    where = ref.get("case", "this")
    what = ref["fom"] if "fom" in ref else f"{ref['file']}:{ref['column']}[{ref.get('row', -1)}]"
    return f"{where}.{what}"


CROSS_CASE = ("compare",)


def run_check(check: dict, res: dict, d: pathlib.Path):
    (kind, spec), = check.items()
    if kind == "exit_code":
        return res["rc"] == spec, f"exit code {res['rc']} (expected {spec})"
    if kind in ("stdout_contains", "stderr_contains"):
        text = res["stdout" if kind == "stdout_contains" else "stderr"]
        return spec in text, f"{kind.split('_')[0]} contains {spec!r}"
    if kind == "files":
        missing = [f for f in spec if not (d / f).is_file()]
        return not missing, "all files present" if not missing else f"missing {missing}"
    if kind == "file_not_contains":
        text = (d / spec["file"]).read_text(encoding="utf-8")
        return spec["text"] not in text, f"{spec['file']} free of {spec['text']!r}"
    if kind == "file_contains":
        f = d / spec["file"]
        text = f.read_text(encoding="utf-8") if f.is_file() else ""
        return spec["text"] in text, f"{spec['file']} contains {spec['text']!r}"
    if kind == "files_absent":
        present = [f for f in spec if (d / f).exists()]
        return not present, "absent as expected" if not present else f"unexpected {present}"
    if kind == "csv_rows":
        n = len(_csv(d / spec["file"])[1])
        return n == spec["rows"], f"{spec['file']}: {n} rows (expected {spec['rows']})"
    if kind == "csv_monotonic":
        y = _column(d / spec["file"], spec["column"])
        dy = np.diff(y)
        ok = np.all(dy > 0) if spec["direction"] == "increasing" else np.all(dy < 0)
        return bool(ok), f"{spec['column']} {spec['direction']}"
    if kind == "csv_value":
        y = _column(d / spec["file"], spec["column"])
        ok, desc = _compare(float(y[spec["row"]]), spec)
        return ok, f"{spec['column']}[{spec['row']}] = {desc}"
    if kind == "fom":
        _, rows = _csv(d / "figures_of_merit.csv")
        vals = {r[0]: float(r[1]) for r in rows}
        ok, desc = _compare(vals[spec["quantity"]], spec)
        return ok, f"{spec['quantity']} = {desc}"
    if kind == "csv_trend":
        x = _column(d / spec["file"], spec["x"]); y = _column(d / spec["file"], spec["y"])
        k = np.argsort(x); dy = np.diff(y[k])
        ok = np.all(dy > 0) if spec["direction"] == "increasing" else np.all(dy < 0)
        return bool(ok), f"{spec['y']} {spec['direction']} with {spec['x']}: {np.round(y[k], 4).tolist()}"
    if kind == "csv_range":
        y = _column(d / spec["file"], spec["column"])
        lo, hi = spec.get("min", -np.inf), spec.get("max", np.inf)
        ok = bool(np.all((y >= lo) & (y <= hi)))
        return ok, f"{spec['column']} all in [{lo:g}, {hi:g}]: {np.round(y, 4).tolist()}"
    if kind == "csv_columns_order":
        hdr, rows = _csv(d / spec["file"])
        row = rows[spec.get("row", -1)]
        vals = [float(row[hdr.index(c)]) for c in spec["columns"]]
        ok = all(b > a for a, b in zip(vals, vals[1:], strict=False))
        return ok, f"increasing across {len(vals)} columns at row {spec.get('row', -1)}: {np.round(vals, 4).tolist()}"
    if kind == "compare":
        a = _value(spec["a"], d.parent, d)
        b = _value(spec["b"], d.parent, d)
        op = spec.get("op", "ratio")
        m = a / b if op == "ratio" else a - b
        ok, desc = _compare(m, spec)
        return ok, f"{op}({_label(spec['a'])}, {_label(spec['b'])}) = {desc}"
    if kind == "npz_keys":
        with np.load(d / spec["file"]) as z:
            missing = [k for k in spec["keys"] if k not in z.files]
        return not missing, "all arrays present" if not missing else f"missing {missing}"
    raise ValueError(f"unknown check type {kind!r}")


# ------------------------------------------------------------------ run one case
OUT_COMMANDS = ("aging", "rdf", "mismatch", "heat", "leakage", "ig", "quantum", "idvg", "idvd", "bands", "extract",
                "sweep", "maps", "profile", "mueff", "ade", "rsd", "vsfit", "ac", "doping", "batch", "compare", "plot",
                "inverter", "cv")


def run_case(case: dict, run_dir: str) -> dict:
    d = pathlib.Path(run_dir) / case["id"]
    d.mkdir(parents=True, exist_ok=True)
    args = [a.replace("{root}", str(ROOT)) for a in map(str, case["args"])]    # {root}: repository folder
    if args and args[0] in OUT_COMMANDS and "--out" not in args:
        args += ["--out", str(d)]
    cmd = [sys.executable, "-m", "pmmd.cli", *args]
    t0 = time.perf_counter()
    env = dict(os.environ, MPLBACKEND="Agg")
    env["PYTHONPATH"] = os.pathsep.join(filter(None, [str(ROOT / "src"), env.get("PYTHONPATH", "")]))
    p = subprocess.run(cmd, cwd=d, capture_output=True, text=True, env=env, timeout=case.get("timeout", 1800))
    res = dict(id=case["id"], cmd=" ".join(["pmmd", *args]), rc=p.returncode,
               stdout=p.stdout, stderr=p.stderr, time=time.perf_counter() - t0, checks=[])
    (d / "stdout.txt").write_text(p.stdout, encoding="utf-8")
    (d / "stderr.txt").write_text(p.stderr, encoding="utf-8")
    for chk in case.get("checks", []):
        if next(iter(chk)) in CROSS_CASE:
            continue                      # evaluated after all cases have run
        try:
            ok, desc = run_check(chk, res, d)
        except Exception as exc:  # noqa: BLE001 - a broken check is a failed check
            ok, desc = False, f"check error: {type(exc).__name__}: {exc}"
        res["checks"].append(dict(kind=next(iter(chk)), ok=bool(ok), desc=desc, status="PASS" if ok else "FAIL"))
    res["ok"] = all(c["ok"] for c in res["checks"])
    return res


def run_cross_checks(case: dict, res: dict, run_dir: pathlib.Path) -> None:
    d = run_dir / case["id"]
    for chk in case.get("checks", []):
        if next(iter(chk)) not in CROSS_CASE:
            continue
        try:
            ok, desc = run_check(chk, res, d)
            status = "PASS" if ok else "FAIL"
        except LookupError as exc:          # the other case was not selected in this run
            ok, desc, status = True, f"skipped: {exc}", "SKIP"
        except Exception as exc:  # noqa: BLE001
            ok, desc, status = False, f"check error: {type(exc).__name__}: {exc}", "FAIL"
        res["checks"].append(dict(kind=next(iter(chk)), ok=bool(ok), desc=desc, status=status))
    res["ok"] = all(c["ok"] for c in res["checks"])


# ------------------------------------------------------------------ reports
def write_junit(results, path):
    suite = ET.Element("testsuite", name="pmmd-tb", tests=str(len(results)),
                       failures=str(sum(not r["ok"] for r in results)),
                       time=f"{sum(r['time'] for r in results):.2f}")
    for r in results:
        tc = ET.SubElement(suite, "testcase", classname="pmmd", name=r["id"], time=f"{r['time']:.2f}")
        if not r["ok"]:
            failed = [c for c in r["checks"] if not c["ok"]]
            f = ET.SubElement(tc, "failure", message="; ".join(c["desc"] for c in failed)[:500])
            f.text = f"command: {r['cmd']}\n" + "\n".join(f"{c['kind']}: {c['desc']}" for c in r["checks"])
        so = ET.SubElement(tc, "system-out")
        so.text = f"$ {r['cmd']}\n" + "\n".join(
            f"[{c['status']}] {c['kind']}: {c['desc']}" for c in r["checks"])
    ET.ElementTree(suite).write(path, encoding="utf-8", xml_declaration=True)


def write_markdown(results, path, tag, elapsed):
    npass = sum(r["ok"] for r in results)
    icon = "✅" if npass == len(results) else "❌"
    nchk = sum(len(r["checks"]) for r in results)
    nok = sum(c["status"] == "PASS" for r in results for c in r["checks"])
    nskip = sum(c["status"] == "SKIP" for r in results for c in r["checks"])
    lines = [f"## {icon} pmmd testbench ({tag})", "",
             f"**{npass}/{len(results)} cases passed**, {nok}/{nchk} checks passed"
             + (f" ({nskip} skipped)" if nskip else "") + f", {elapsed:.0f} s", "",
             "| Case | Result | Checks | Time | Command |", "|---|:---:|---:|---:|---|"]
    for r in results:
        n = sum(c["status"] == "PASS" for c in r["checks"])
        lines.append(f"| `{r['id']}` | {'✅' if r['ok'] else '❌'} | {n}/{len(r['checks'])} | "
                     f"{r['time']:.1f} s | `{r['cmd']}` |")
    failed = [r for r in results if not r["ok"]]
    if failed:
        lines += ["", "### Failures", ""]
        for r in failed:
            lines.append(f"**{r['id']}**: `{r['cmd']}`")
            lines += [f"- ❌ {c['kind']}: {c['desc']}" for c in r["checks"] if not c["ok"]]
            if r["stderr"].strip():
                lines += ["", "```", r["stderr"].strip()[-800:], "```"]
            lines.append("")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


# ------------------------------------------------------------------ main
def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description="pmmd regression testbench")
    ap.add_argument("--tag", default="smoke",
                    help="smoke | regression | all, or a comma list of tags, e.g. device,physics (default smoke)")
    ap.add_argument("--case", action="append", help="run only this case id (repeatable)")
    ap.add_argument("-j", "--jobs", type=int, default=1, help="cases run in parallel (default 1)")
    ap.add_argument("--cases", type=pathlib.Path, default=ROOT / "tb" / "cases.yaml")
    ap.add_argument("--out", type=pathlib.Path, default=ROOT / "tb-results")
    ap.add_argument("--list", action="store_true", help="list cases and exit")
    a = ap.parse_args(argv)

    cases = yaml.safe_load(a.cases.read_text(encoding="utf-8"))["cases"]
    if a.case:
        cases = [c for c in cases if c["id"] in a.case]
    elif a.tag != "all":
        want = set(a.tag.split(","))
        cases = [c for c in cases if want & set(c.get("tags", []))]
    if a.list:
        for c in cases:
            print(f"{c['id']:34} {','.join(c.get('tags', [])):11} {c.get('description', '')}")
        return 0
    if not cases:
        print("no cases selected", file=sys.stderr)
        return 1

    run = a.out / f"{a.tag if not a.case else 'cases'}_{datetime.datetime.now():%Y%m%d_%H%M%S}"
    run.mkdir(parents=True, exist_ok=True)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)-5s %(message)s", datefmt="%H:%M:%S",
                        handlers=[logging.FileHandler(run / "tb.log", encoding="utf-8"), logging.StreamHandler()])
    LOG.info("pmmd testbench: %d case(s), tag=%s, jobs=%d, results in %s", len(cases), a.tag, a.jobs, run)

    t0 = time.perf_counter()
    results = []
    with cf.ThreadPoolExecutor(max_workers=max(1, a.jobs)) as ex:
        futs = {ex.submit(run_case, c, str(run)): c for c in cases}
        for f in cf.as_completed(futs):
            r = f.result()
            results.append(r)
            LOG.info("done  %-34s %6.1f s  (%d/%d)  %s", r["id"], r["time"], len(results), len(cases), r["cmd"])
    by_id = {c["id"]: c for c in cases}
    for r in results:
        run_cross_checks(by_id[r["id"]], r, run)
    LOG.info("-" * 60)
    for r in sorted(results, key=lambda r: [c["id"] for c in cases].index(r["id"])):
        LOG.info("%-5s %-34s %6.1f s  %s", "PASS" if r["ok"] else "FAIL", r["id"], r["time"], r["cmd"])
        for c in r["checks"]:
            (LOG.info if c["ok"] else LOG.error)("        [%s] %-17s %s", c["status"], c["kind"], c["desc"])
    order = {c["id"]: i for i, c in enumerate(cases)}
    results.sort(key=lambda r: order[r["id"]])
    elapsed = time.perf_counter() - t0

    write_junit(results, run / "junit.xml")
    write_markdown(results, run / "report.md", a.tag if not a.case else "selected cases", elapsed)
    npass = sum(r["ok"] for r in results)
    print("\n" + "=" * 78)
    print(f"{'CASE':34} {'RESULT':6} {'CHECKS':>7} {'TIME':>8}")
    print("-" * 78)
    for r in results:
        n = sum(c["status"] == "PASS" for c in r["checks"])
        print(f"{r['id']:34} {'PASS' if r['ok'] else 'FAIL':6} {n:>3}/{len(r['checks']):<3} {r['time']:7.1f}s")
    print("-" * 78)
    nchk = sum(len(r["checks"]) for r in results)
    nok = sum(c["status"] == "PASS" for r in results for c in r["checks"])
    print(f"{npass}/{len(results)} cases passed, {nok}/{nchk} checks passed, {elapsed:.0f} s   ->   {run}")
    print("=" * 78)
    return 0 if npass == len(results) else 1


if __name__ == "__main__":
    sys.exit(main())
