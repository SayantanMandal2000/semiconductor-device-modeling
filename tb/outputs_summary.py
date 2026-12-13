"""Markdown summary of the outputs of testbench cases: the command, every CSV as a table and
the list of plots. Also collects the plots into one folder for publishing.

    python tb/outputs_summary.py                       # latest tb-results run, cases tagged workflow
    python tb/outputs_summary.py --plots tb-plots >> "$GITHUB_STEP_SUMMARY"

Used by CI (.github/workflows/tb.yml) to show the workflow cases' CSV results in the job
summary; the plots go to the ci-plots branch through scripts/publish_ci_plots.sh.
"""
from __future__ import annotations

import argparse
import csv
import pathlib
import shutil

import yaml

ROOT = pathlib.Path(__file__).resolve().parents[1]
MAX_ROWS, MAX_COLS = 13, 8


def fmt(cell: str) -> str:
    try:
        return f"{float(cell):.4g}"
    except ValueError:
        return cell


def csv_table(path: pathlib.Path) -> str:
    with open(path, encoding="utf-8") as f:
        rows = list(csv.reader(f))
    if not rows:
        return "_empty_\n"
    hdr, body = rows[0], rows[1:]
    ncol = min(len(hdr), MAX_COLS)
    lines = ["| " + " | ".join(hdr[:ncol]) + " |", "|" + "---|" * ncol]
    lines += ["| " + " | ".join(fmt(c) for c in r[:ncol]) + " |" for r in body[:MAX_ROWS]]
    more = []
    if len(body) > MAX_ROWS:
        more.append(f"{len(body) - MAX_ROWS} more rows")
    if len(hdr) > MAX_COLS:
        more.append(f"{len(hdr) - MAX_COLS} more columns")
    note = f"\n_... {', '.join(more)} (full file in the artifact)_\n" if more else ""
    return "\n".join(lines) + "\n" + note


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--run", type=pathlib.Path, default=None, help="tb-results/<run> folder (default: newest)")
    ap.add_argument("--tag", default="workflow", help="cases to summarise: a tag or a comma list (default workflow)")
    ap.add_argument("--plots", type=pathlib.Path, default=None, help="copy the plots here as <case>__<plot>.png")
    ap.add_argument("--cases", type=pathlib.Path, default=ROOT / "tb" / "cases.yaml")
    a = ap.parse_args()

    run = a.run
    if run is None:
        runs = sorted((p for p in (ROOT / "tb-results").glob("*") if p.is_dir()), key=lambda p: p.stat().st_mtime)
        if not runs:
            print("No testbench results.")
            return 0
        run = runs[-1]
    tags = {t.strip() for t in a.tag.split(",") if t.strip()}
    cases = [c for c in yaml.safe_load(open(a.cases, encoding="utf-8"))["cases"] if tags & set(c.get("tags", []))]
    cases = [c for c in cases if (run / c["id"]).is_dir()]
    if not cases:
        print(f"No `{a.tag}` cases in {run.name}.")
        return 0
    if a.plots:
        a.plots.mkdir(parents=True, exist_ok=True)

    print(f"## Simulation outputs ({', '.join(sorted(tags))} cases)\n")
    for c in cases:
        d = run / c["id"]
        print(f"### {c['id']}\n\n{c.get('description', '')}\n")
        print("```\npmmd-sim " + " ".join(c["args"]) + "\n```\n")
        for f in sorted(p for p in d.glob("*.csv") if p.name != "doping.csv"):
            print(f"**{f.name}**\n\n{csv_table(f)}")
        pngs = sorted(d.glob("*.png"))
        if pngs:
            print("Plots: " + ", ".join(f"`{p.name}`" for p in pngs) + "\n")
            if a.plots:
                for p in pngs:
                    shutil.copy(p, a.plots / f"{c['id']}__{p.stem}.png")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
