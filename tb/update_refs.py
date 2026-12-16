#!/usr/bin/env python3
"""Update the expected values of failing numeric checks in tb/cases.yaml from a testbench
report, after a deliberate change of the physics or the numerics moved the results.

    python tb/run_tb.py --tag all -j 2 --out /tmp/tb
    python tb/update_refs.py /tmp/tb/all_*/report.md [--max-change 0.2] [--dry-run]

Only `csv_value` and `fom` checks with an `expected:` value are changed, and only when the
relative change is below --max-change (default 20 %); every other failure (exit codes, trends,
ranges, larger changes) is listed for a human to look at, never edited. The tolerances stay as
they are. Review the diff before committing.
"""
from __future__ import annotations

import argparse
import pathlib
import re

FAIL = re.compile(r"^- ❌ (csv_value|fom): (?P<what>.+?) = (?P<meas>[-+0-9.eE]+|nan) vs (?P<exp>[-+0-9.eE]+)")
CASE = re.compile(r"^\*\*(?P<id>[A-Za-z0-9_]+)\*\*:")


def yaml_float(v: float) -> str:
    """A float YAML 1.1 reads as a float (needs a dot in the mantissa: 1.0e-05, not 1e-05)."""
    s = f"{v:.5g}"
    if "e" in s:
        m, e = s.split("e")
        if "." not in m:
            m += ".0"
        s = f"{m}e{e}"
    elif "." not in s:
        s += ".0"
    return s


def failures(report: pathlib.Path):
    case = None
    for line in report.read_text(encoding="utf-8").splitlines():
        m = CASE.match(line)
        if m:
            case = m["id"]
            continue
        if line.startswith("- ❌"):
            f = FAIL.match(line)
            yield case, line, f


def update(cases: pathlib.Path, report: pathlib.Path, max_change: float, dry: bool) -> int:
    text = cases.read_text(encoding="utf-8").split("\n")
    starts = {re.match(r"^- id: (\S+)", ln)[1]: k for k, ln in enumerate(text) if re.match(r"^- id: \S+", ln)}
    order = sorted(starts.values())
    changed, manual = 0, []
    for case, line, f in failures(report):
        if f is None or f["meas"] == "nan":
            manual.append(f"{case}: {line[4:]}")
            continue
        meas, exp = float(f["meas"]), float(f["exp"])
        if exp != 0 and abs(meas - exp) / abs(exp) > max_change:
            manual.append(f"{case}: {line[4:]}  (change > {max_change:.0%})")
            continue
        a = starts[case]
        b = next((k for k in order if k > a), len(text))
        what = f["what"]
        if f.group(1) == "fom":
            key = re.escape(what.strip())
            pat = re.compile(rf"quantity:\s*['\"]?{key}['\"]?\b")
        else:
            col, row = re.match(r"(.+)\[(-?\d+)\]$", what.strip()).groups()
            col = col.split(":", 1)[-1] if ":" in col and not col.startswith("I_") else col
            pat = re.compile(rf"column:\s*['\"]?{re.escape(col)}['\"]?\s*[,}}\n]")
            rowpat = re.compile(rf"row:\s*{re.escape(row)}\b")
        done = False
        for k in range(a, b):
            seg_end = next((j for j in range(k + 1, b) if re.match(r"^\s*- ", text[j])), b)
            seg = "\n".join(text[k:seg_end])
            if not re.match(r"^\s*- (csv_value|fom)", text[k]) or not pat.search(seg + "\n"):
                continue
            if f.group(1) == "csv_value" and not rowpat.search(seg):
                continue
            m = re.search(r"expected:\s*([-+0-9.eE]+)", seg)
            if not m or abs(float(m[1]) - exp) > 1e-12 * max(1.0, abs(exp)) and f"{float(m[1]):.4g}" != f"{exp:.4g}":
                continue
            new = seg[:m.start(1)] + yaml_float(meas) + seg[m.end(1):]
            text[k:seg_end] = new.split("\n")
            print(f"{case}: {what} {m[1]} -> {yaml_float(meas)}")
            changed += 1
            done = True
            break
        if not done:
            manual.append(f"{case}: {line[4:]}  (check not found)")
    if not dry:
        cases.write_text("\n".join(text), encoding="utf-8")
    print(f"\n{changed} expected value(s) {'would be ' if dry else ''}updated")
    if manual:
        print(f"{len(manual)} failure(s) for a human to look at:")
        for m in manual:
            print("  " + m)
    return 0


def main() -> int:
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("report", type=pathlib.Path)
    p.add_argument("--cases", type=pathlib.Path, default=pathlib.Path(__file__).with_name("cases.yaml"))
    p.add_argument("--max-change", type=float, default=0.2)
    p.add_argument("--dry-run", action="store_true")
    a = p.parse_args()
    return update(a.cases, a.report, a.max_change, a.dry_run)


if __name__ == "__main__":
    raise SystemExit(main())
