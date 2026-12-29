"""Batch runs from a YAML deck: one pmmd command over several named device variants
(typically different doping), with comparison tables and plots.

Deck format::

    command: extract                 # any pmmd device command (default: extract)
    common:                          # options shared by every variant
      L: 100nm
      grid: fast
    variants:                        # name -> options of that variant (merged over common)
      baseline: {}
      vt_implant:
        dope: uniform:p:5e17:surface:15nm
      graded_sd:
        sd_sigma: 6nm
      extensions:
        xj: 30nm
        dope:
          - box:n:2e19:-inf,48nm,0,10nm:2nm
          - box:n:2e19:132nm,inf,0,10nm:2nm

Values are passed as written (write ranges like ``vgs: 0:1.2:0.05`` without quotes);
``true`` gives a bare option without a value, ``false`` leaves it out.
Keys are pmmd option names without the dashes (``sd_sigma`` -> ``--sd-sigma``,
``phi_m`` -> ``--phi-m``); ``dope`` takes one profile or a list; a variant's ``dope`` is
added to the common ``dope``. Every variant is checked before anything runs.

Output folder::

    <out>/<variant>/            the normal results of each run (CSV, PNG, run.json, run.log)
    <out>/summary.csv           one row per variant: status, time, L_gate, L_met and the
                                figures of merit (extract) or end-point currents (idvg/idvd)
    <out>/doping_compare.png    net doping of all variants: vertical cut, lateral cuts at the surface
                                and at a depth, junctions marked (see pmmd.doping_plots)
    <out>/doping_maps.png       2D net-doping map of each variant (up to 8 variants)
    <out>/<curve>_compare.png   I-V curves of all variants (idvg, idvd and extract)
    <out>/fom_compare.png       bar chart of the figures of merit (extract, design)
    <out>/design_compare.png    every design curve of all variants (design)
    <out>/sweep_compare.csv/png every figure of merit against the swept parameter, one line
                                per variant (sweep)
    <out>/batch.log             commands, exit codes and times

A variant may name a doping type from the library (``doping_type: vt_implant``, see
pmmd.doping_lib); ``pmmd compare`` builds such a deck from the library by itself.
"""
from __future__ import annotations

import csv
import os
import math
import pathlib
import re
import subprocess
import sys
import time
from .plotting.save import save as save_fig

COMMANDS = ("doping", "idvg", "idvd", "extract", "design", "sweep", "profile", "maps", "mueff", "ac", "cv")
CV_COLUMNS = (("EOT / CET", "CET (nm)"), ("doping N in depletion (Mott-Schottky)", "N (cm^-3)"),
              ("V_FB (flat-band capacitance)", "V_FB (V)"), ("Q_f from V_FB", "Q_f (cm^-2)"),
              ("V_t (psi_s = 2 phi_F)", "V_t (V)"), ("D_it (high-low, mid-depletion)", "D_it (cm^-2 eV^-1)"),
              ("T_inv (inversion CET, V_t + 1 V)", "T_inv (nm)"))
RESERVED = {"out", "show", "no_plot", "log_dir"}           # set by batch itself
FOM_COLUMNS = [("vt_lin", "V_t,lin (V)"), ("vt_sat", "V_t,sat (V)"), ("vt_maxgm", "V_t,max-gm (V)"),
               ("ss_lin", "SS (mV/dec)"), ("ss_sat", "SS,sat (mV/dec)"), ("dibl", "DIBL (mV/V)"),
               ("i_on", "I_on (uA/um)"), ("i_off", "I_off (uA/um)"), ("on_off", "I_on/I_off"),
               ("gm_max", "g_m,max (uS/um)"), ("gm_id_max", "g_m/I_D max (1/V)"),
               ("cgg_on", "C_gg (fF/um)"), ("ft_on", "f_T (GHz)"), ("gds_sat", "g_ds (uS/um)"),
               ("ro", "r_o (V um/uA)"), ("intrinsic_gain", "gain g_m/g_ds (V/V)"), ("cgd_sat", "C_gd (fF/um)"),
               ("i_on_iso", "I_on,iso (uA/um)"), ("dv_iso", "dV_iso (V)"), ("phi_m", "phi_m (eV)"),
               ("eot", "EOT (nm)"), ("qf", "Q_f (cm^-2)"), ("dit", "D_it (cm^-2/eV)"), ("y_leak", "y_leak (nm)"),
               ("lmet_leak", "L_met,leak (nm)")]
BAR_PANELS = ["V_t,lin (V)", "V_t,sat (V)", "SS (mV/dec)", "DIBL (mV/V)", "I_on (uA/um)", "I_off (uA/um)",
              "g_m,max (uS/um)", "f_T (GHz)", "g_m/I_D max (1/V)", "C_gg (fF/um)", "g_ds (uS/um)",
              "gain g_m/g_ds (V/V)"]


def load(path) -> dict:
    import yaml

    from .doping_lib import deck_path
    path = deck_path(path)            # decks/doping_variants.yaml also works outside the repository
    if not pathlib.Path(path).is_file():
        raise ValueError(f"deck {path} not found (write the YAML file first; see the example decks: "
                         "pmmd decks, or pmmd decks --copy DIR)")
    with open(path, encoding="utf-8") as f:
        # every scalar stays text, exactly as written: YAML 1.1 would read 0:1:0.5 as the
        # base-60 number 60.5 and some exponents as text; pmmd parses the values itself
        deck = yaml.load(f, Loader=yaml.BaseLoader) or {}
    if not isinstance(deck, dict) or not isinstance(deck.get("variants"), dict) or not deck["variants"]:
        raise ValueError(f"{path}: the deck needs a 'variants:' mapping with at least one variant")
    deck.setdefault("command", "extract")
    deck.setdefault("common", {})
    if deck["command"] not in COMMANDS:
        raise ValueError(f"{path}: command must be one of {', '.join(COMMANDS)}, got {deck['command']!r}")
    for name in deck["variants"]:
        if not re.fullmatch(r"[A-Za-z0-9_.-]+", str(name)):
            raise ValueError(f"variant name {name!r}: use letters, digits, '_', '-' or '.' (it names a folder)")
    return deck


def _as_list(v) -> list:
    if v is None:
        return []
    return [str(x) for x in v] if isinstance(v, (list, tuple)) else [str(v)]


def variant_args(deck: dict, name: str) -> list[str]:
    """pmmd arguments (after the command) of one variant: common options, overridden by
    the variant's, with the two ``dope`` lists concatenated."""
    common, own = dict(deck.get("common") or {}), dict(deck["variants"][name] or {})
    for src in (common, own):
        bad = RESERVED & set(src)
        if bad:
            raise ValueError(f"variant {name!r}: {', '.join(sorted(bad))} is set by the batch command itself")
    dope = _as_list(common.pop("dope", None)) + _as_list(own.pop("dope", None))
    opts = {**common, **own}
    argv = []
    for k, v in opts.items():
        flag = "--" + str(k).replace("_", "-") if k not in ("L", "Na", "Nsd") else f"--{k}"
        text = str(v).strip()
        if text.lower() in ("", "false", "no", "off", "null", "~"):
            continue
        argv += [flag] if text.lower() in ("true", "yes", "on") else [f"{flag}={text}"]
    return argv + [f"--dope={d}" for d in dope]


def check(deck: dict) -> dict[str, list[str]]:
    """Arguments of every variant, each parsed by pmmd's own parser (errors name the variant)."""
    from .cli import build_parser
    parser, out = build_parser(), {}
    for name in deck["variants"]:
        argv = [deck["command"], *variant_args(deck, name)]
        try:
            import contextlib
            import io
            with contextlib.redirect_stderr(io.StringIO()) as err:
                ns = parser.parse_args(argv)
        except SystemExit:
            msg = err.getvalue().strip().splitlines()[-1] if err.getvalue().strip() else "invalid options"
            raise ValueError(f"variant {name!r}: {msg.split('error: ', 1)[-1]}") from None
        if getattr(ns, "doping_type", None):
            from .doping_lib import apply
            try:
                apply(ns, argv, parser)
            except ValueError as exc:
                raise ValueError(f"variant {name!r}: {exc}") from None
        out[name] = argv
    return out


TIMED_OUT = 124                 # exit code given to a run stopped by its timeout


def _run_one(name: str, argv: list[str], out: pathlib.Path, log_dir, no_plot: bool, timeout=None) -> dict:
    d = out / name
    d.mkdir(parents=True, exist_ok=True)
    cmd = [sys.executable, "-m", "pmmd.cli", *argv, f"--out={d}"]
    if log_dir:
        cmd.append(f"--log-dir={log_dir}")
    if no_plot:
        cmd.append("--no-plot")
    env = dict(os.environ, PMMD_SHOW="0")
    t0 = time.perf_counter()
    try:
        p = subprocess.run(cmd, capture_output=True, text=True, env=env, timeout=timeout)
    except subprocess.TimeoutExpired as exc:          # the run is killed; keep what it printed
        out_txt = exc.stdout.decode(errors="replace") if isinstance(exc.stdout, bytes) else (exc.stdout or "")
        (d / "stdout.txt").write_text(out_txt, encoding="utf-8")
        (d / "stderr.txt").write_text(f"timed out after {timeout:g} s\n", encoding="utf-8")
        return {"variant": name, "rc": TIMED_OUT, "time_s": time.perf_counter() - t0, "cmd": cmd,
                "error": f"timed out after {timeout:g} s"}
    (d / "stdout.txt").write_text(p.stdout, encoding="utf-8")
    (d / "stderr.txt").write_text(p.stderr, encoding="utf-8")
    return {"variant": name, "rc": p.returncode, "time_s": time.perf_counter() - t0, "cmd": cmd,
            "error": (p.stderr.strip().splitlines() or [""])[-1]}


def _read_csv(path: pathlib.Path):
    with open(path, encoding="utf-8") as f:
        rows = list(csv.reader(f))
    return rows[0], rows[1:]


def _status(rc: int) -> str:
    """ok, no off-state (exit 3: results written, V_t/SS/DIBL nan) or FAIL (rc)."""
    return ("ok" if rc == 0 else "no off-state" if rc == 3 else "timed out" if rc == TIMED_OUT
            else f"FAIL ({rc})")


def _doping_log(d: pathlib.Path) -> dict[str, float]:
    """Numbers of the `doping` event in a variant's run.log: L_gate, L_met, x_j (nm), doses (cm^-2)."""
    try:
        text = (d / "run.log").read_text(encoding="utf-8")
    except OSError:
        text = ""
    out = {}
    for key in ("L_gate_nm", "L_met_nm", "xj_nm", "dose_p_cm2", "dose_n_cm2"):
        m = re.search(rf"\b{key}=([-0-9.eE+naN]+)", text)
        out[key] = float(m[1]) if m else float("nan")
    return out


def _lengths(d: pathlib.Path) -> tuple[float, float]:
    q = _doping_log(d)
    return q["L_gate_nm"], q["L_met_nm"]


def summarize(results: list[dict], out: pathlib.Path) -> tuple[list[str], list[list]]:
    header = ["variant", "status", "time (s)", "L_gate (nm)", "L_met (nm)"]
    extra: list[str] = []
    rows = []
    for r in results:
        d = out / r["variant"]
        q = _doping_log(d)
        lg, lm = q["L_gate_nm"], q["L_met_nm"]
        vals: dict[str, float] = {}
        if math.isfinite(q["dose_p_cm2"]):       # doses at the channel centre, beyond the body doping
            vals = {"extra p dose (cm^-2)": q["dose_p_cm2"], "n dose (cm^-2)": q["dose_n_cm2"]}
        if (d / "sweep.csv").exists():
            h, data = _read_csv(d / "sweep.csv")
            if data:
                vals[f"{h[0]} values"] = float(len(data))
                for j, col in enumerate(h[1:], 1):
                    vals[f"{col} @ {h[0].split(' ')[0]} = {data[-1][0]}"] = float(data[-1][j])
        elif (d / "cv_extract.csv").exists():            # pmmd cv: values read from the simulated C-V
            _, fr = _read_csv(d / "cv_extract.csv")
            fq = {row[0]: row[3] for row in fr if len(row) > 3}
            for k, label in CV_COLUMNS:
                try:
                    vals[label] = float(fq[k])
                except (KeyError, ValueError):
                    pass
        elif (d / "figures_of_merit.csv").exists():
            _, fr = _read_csv(d / "figures_of_merit.csv")
            fq = {row[0]: float(row[1]) for row in fr if len(row) > 1 and row[1]}
            vals.update({label: fq[k] for k, label in FOM_COLUMNS if k in fq})
        else:
            for f in ("idvg.csv", "idvd.csv"):
                if (d / f).exists():
                    h, data = _read_csv(d / f)
                    if data:
                        x = h[0].split("_")[0]
                        for j, col in enumerate(h[1:], 1):
                            vals[f"{col} at {x} = {data[-1][0]}"] = float(data[-1][j])
                    break
        for k in vals:
            if k not in extra:
                extra.append(k)
        rows.append((r, lg, lm, vals))
    header += extra
    table = [[r["variant"], _status(r["rc"]), r["time_s"], lg, lm]
             + [vals.get(k, float("nan")) for k in extra] for r, lg, lm, vals in rows]
    with open(out / "summary.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(header)
        for row in table:
            w.writerow([f"{v:.6g}" if isinstance(v, float) else v for v in row])
    return header, table


def fair_table(results: list[dict], out: pathlib.Path, ref: str) -> tuple[list[str], list[list], str]:
    """I_on of every variant against the reference's, raw and in three fair ways, all read from
    the variants' trade-off curves (ion_ioff.csv: the saturation curve shifted along V_GS, as a
    work-function change would): at equal V_t,lin, at equal V_t,sat (curve read at V_on + dV with
    dV = V_t(variant) - V_t(reference)) and at equal I_off (the reference's I_off). nan where the
    curve does not reach (compare --fair extends it 0.4 V above V_on)."""
    import numpy as np
    data = {}
    for r in results:
        d = out / r["variant"]
        if r["rc"] not in (0, 3) or not (d / "ion_ioff.csv").exists() or not (d / "figures_of_merit.csv").exists():
            continue
        _, rows = _read_csv(d / "ion_ioff.csv")
        c = np.array([[float(v) for v in row] for row in rows])
        _, fr = _read_csv(d / "figures_of_merit.csv")
        fq = {row[0]: float(row[1]) for row in fr if len(row) > 1 and row[1]}
        data[r["variant"]] = (c, fq)
    if ref not in data:
        raise ValueError(f"fair comparison: the reference {ref!r} has no results")
    c0, f0 = data[ref]
    base = f0["i_on"]

    def at_shift(c, dv):
        return float(np.interp(dv, c[:, 0], c[:, 2], left=np.nan, right=np.nan))

    def at_ioff(c, ioff):
        lo, lon = np.log10(np.maximum(c[:, 1], 1e-300)), np.log10(np.maximum(c[:, 2], 1e-300))
        x = np.log10(ioff)
        if not lo.min() <= x <= lo.max():
            return float("nan")
        return float(10 ** np.interp(x, lo, lon))

    header = ["variant", "V_t,lin (V)", "V_t,sat (V)", "I_off (uA/um)", "I_on raw (%)", "equal V_t,lin (%)",
              "equal V_t,sat (%)", "equal I_off (%)"]
    rows = []
    for name, (c, fq) in data.items():
        pct = [100 * (fq["i_on"] / base - 1),
               100 * (at_shift(c, fq["vt_lin"] - f0["vt_lin"]) / base - 1),
               100 * (at_shift(c, fq["vt_sat"] - f0["vt_sat"]) / base - 1),
               100 * (at_ioff(c, f0["i_off"]) / base - 1)]
        rows.append([name, fq["vt_lin"], fq["vt_sat"], fq["i_off"], *pct])
    note = f"reference I_on {base:.4g} uA/um, I_off {f0['i_off']:.3g} uA/um"
    return header, rows, note


def _tradeoff_plot(results: list[dict], out: pathlib.Path, keep_open: bool) -> list[pathlib.Path]:
    """ion_ioff.png: the I_on-I_off trade-off line of every variant (its transfer curve shifted
    along V_GS, as a work-function change would), the simulated device as a dot, I_on,iso as a
    star on the --iso-ioff line. Higher at the same I_off = the better device."""
    import numpy as np

    from .cli import figure
    from .doping_plots import STYLES
    curves = []
    for r in results:
        d = out / r["variant"]
        if r["rc"] not in (0, 3) or not (d / "ion_ioff.csv").exists():
            continue
        _, rows = _read_csv(d / "ion_ioff.csv")
        if len(rows) < 2:
            continue
        a = np.array([[float(v) for v in row] for row in rows])
        fq = {}
        if (d / "figures_of_merit.csv").exists():
            _, fr = _read_csv(d / "figures_of_merit.csv")
            fq = {row[0]: float(row[1]) for row in fr if len(row) > 1 and row[1]}
        curves.append((r["variant"], a, fq))
    if len(curves) < 1:
        return []
    plt, ieee = figure()
    fig, ax = plt.subplots(figsize=ieee.figsize(1.3, 0.85))
    target = None
    for k, (name, a, fq) in enumerate(curves):
        color, ls = plt.get_cmap("tab10")(k % 10), STYLES[(k // 10) % 4]
        ax.semilogx(a[:, 1], a[:, 2], color=color, ls=ls, lw=0.9, label=name)
        if "i_off" in fq and "i_on" in fq:
            ax.plot(fq["i_off"], fq["i_on"], "o", color=color, ms=3)
        if np.isfinite(fq.get("i_on_iso", np.nan)):
            target = fq.get("iso_ioff", target)
            ax.plot(target, fq["i_on_iso"], "*", color=color, ms=6)
    if target:
        ax.axvline(target, color="0.5", lw=0.6, ls=":")
    ax.set_xlabel(r"$I_{off}$ at $V_{GS}$ = 0 ($\mu$A/$\mu$m)")
    ax.set_ylabel(r"$I_{on}$ ($\mu$A/$\mu$m)")
    ax.set_title("I$_{on}$-I$_{off}$ trade-off (line: V$_t$ shifted; dot: as simulated"
                 + ("; star: --iso-ioff" if target else "") + ")", fontsize=6)
    ax.legend(fontsize=5, ncol=1 if len(curves) <= 12 else 2, loc="upper left", bbox_to_anchor=(1.01, 1.0),
              frameon=False)
    fig.tight_layout()
    save_fig(fig, out / "ion_ioff.png", bbox_inches="tight")
    if not keep_open:
        plt.close(fig)
    return [out / "ion_ioff.png"]


def plots(results: list[dict], out: pathlib.Path, keep_open: bool, view=None) -> list[pathlib.Path]:
    """Doping comparison (doping_plots), I-V, design and figure-of-merit comparisons; files written."""
    from . import doping_plots
    from .cli import above_floor, figure, mark_floor
    import numpy as np
    plt, ieee = figure()
    cmap = plt.get_cmap("tab10")
    color = lambda k: cmap(k % 10)                       # noqa: E731 - one colour per variant
    ok = [r["variant"] for r in results if r["rc"] in (0, 3) and (out / r["variant"] / "doping.csv").exists()]
    files = []
    variants = []
    for name in ok:
        q = _doping_log(out / name)
        v = doping_plots.load(out / name, name, q["L_met_nm"], q["xj_nm"])
        if v is not None:
            variants.append(v)
    if variants:
        files += doping_plots.draw(variants, out, view or doping_plots.View(), keep_open)
    files += _tradeoff_plot(results, out, keep_open)
    for f, xl in (("idvg.csv", r"$V_{GS}$ (V)"), ("idvd.csv", r"$V_{DS}$ (V)")):
        have = [n for n in ok if (out / n / f).exists()]
        if not have:
            continue
        log = f == "idvg.csv"
        floored: list = []
        fig, ax = plt.subplots(figsize=ieee.figsize(1, 0.8))
        styles = ["-", "--", ":", "-."]
        pms = {}
        for name in have:                                   # gate work function of each variant
            fp = out / name / "figures_of_merit.csv"
            if fp.exists():
                _, fr = _read_csv(fp)
                for row in fr:
                    if row and row[0] == "phi_m" and len(row) > 1:
                        pms[name] = float(row[1])
        show_pm = len({round(v, 4) for v in pms.values()}) > 1
        for k, name in enumerate(have):
            h, rows = _read_csv(out / name / f)
            data = np.array([[float(v) for v in r] for r in rows])
            for j, col in enumerate(h[1:], 1):
                lab = f"{name}, {col.rsplit('_', 1)[-1]}" + (
                    f" ($\\phi_m$ {pms[name]:.2f} eV)" if show_pm and name in pms else "")
                y = above_floor(data[:, j]) if log else data[:, j]
                ax.plot(data[:, 0], y, color=color(k), ls=styles[(j - 1) % 4], label=lab)
                if log:
                    floored.append(data[:, j])
        if log:
            ax.set_yscale("log")
            mark_floor(ax, *floored)
        ax.set(xlabel=xl, ylabel=r"$I_D$ ($\mu$A/$\mu$m)")
        ax.legend(fontsize=4)
        fig.tight_layout()
        name = f.replace(".csv", "_compare.png")
        save_fig(fig, out / name); files.append(out / name)
        if not keep_open:
            plt.close(fig)
    have = [n for n in ok if (out / n / "idvd.csv").exists() and (out / n / "small_signal.csv").exists()]
    if have:
        from .design_plots import design_figure
        fig = design_figure(out, [(out / n, n, color(k)) for k, n in enumerate(have)],
                            "design curves of all variants")
        save_fig(fig, out / "design_compare.png"); files.append(out / "design_compare.png")
        if not keep_open:
            plt.close(fig)
    files += _fom_bars(plt, ieee, ok, out, color, keep_open)
    files += _sweep_overlay(plt, ieee, ok, out, color, keep_open)
    files += _cv_overlay(plt, ieee, ok, out, color, keep_open)
    return files


def _cv_overlay(plt, ieee, ok, out, color, keep_open) -> list[pathlib.Path]:
    """pmmd cv decks: the QS and HF C-V of every variant in one figure (cv_compare.png)."""
    import numpy as np
    from .cli import save_fig
    have = [n for n in ok if (out / n / "cv.csv").exists()]
    if not have:
        return []
    fig, ax = plt.subplots(1, 2, figsize=ieee.figsize(2, 0.36))
    unit = "fF/um2"
    for k, name in enumerate(have):
        h, rows = _read_csv(out / name / "cv.csv")
        data = np.array([[float(v) for v in r] for r in rows])
        unit = "uF/cm2" if "uF_per_cm2" in h[1] else "fF/um2"
        ax[0].plot(data[:, 0], data[:, 1], color=color(k), label=name)
        ax[1].plot(data[:, 0], data[:, 2], color=color(k))
    lab = r"$C$ (fF/$\mu$m$^2$)" if unit == "fF/um2" else r"$C$ ($\mu$F/cm$^2$)"
    for a_, t in zip(ax, ("(a) quasi-static", "(b) high frequency"), strict=True):
        a_.set(xlabel="$V_G$ (V)", ylabel=lab)
        a_.set_title(t, fontsize=6)
    ax[0].legend(fontsize=5)
    fig.tight_layout()
    save_fig(fig, out / "cv_compare.png")
    if not keep_open:
        plt.close(fig)
    return [out / "cv_compare.png"]


def _fom_bars(plt, ieee, ok, out, color, keep_open) -> list[pathlib.Path]:
    """fom_compare.png: one bar panel per figure of merit, one bar per variant."""
    import numpy as np
    have = [n for n in ok if (out / n / "figures_of_merit.csv").exists()]
    if not have:
        return []
    labels = dict(FOM_COLUMNS)
    vals = {}
    for n in have:
        _, rows = _read_csv(out / n / "figures_of_merit.csv")
        q = {r[0]: float(r[1]) for r in rows if len(r) > 1 and r[1]}
        vals[n] = {labels[k]: q[k] for k in labels if k in q}
    panels = [p for p in BAR_PANELS if any(p in v for v in vals.values())]
    nr = (len(panels) + 3) // 4
    fig, axs = plt.subplots(nr, 4, figsize=ieee.figsize(2, 0.28 * nr))
    axs = np.atleast_2d(axs)
    for ax, p in zip(axs.ravel(), panels, strict=False):
        y = [vals[n].get(p, float("nan")) for n in have]
        ax.bar(range(len(have)), y, color=[color(k) for k in range(len(have))])
        if p.startswith("I_off"):
            ax.set_yscale("log")
        ax.set_title(p, fontsize=6)
        ax.set_xticks(range(len(have)))
        ax.set_xticklabels(have, rotation=60, ha="right", fontsize=4)
        ax.tick_params(axis="y", labelsize=5)
    for ax in axs.ravel()[len(panels):]:
        ax.axis("off")
    fig.tight_layout()
    save_fig(fig, out / "fom_compare.png")
    if not keep_open:
        plt.close(fig)
    return [out / "fom_compare.png"]


def _sweep_overlay(plt, ieee, ok, out, color, keep_open) -> list[pathlib.Path]:
    """sweep_compare.csv (all variants, long format) and sweep_compare.png (each figure of
    merit against the swept parameter, one line per variant)."""
    import numpy as np
    have = [n for n in ok if (out / n / "sweep.csv").exists()]
    if not have:
        return []
    header, table = None, []
    data = {}
    for n in have:
        h, rows = _read_csv(out / n / "sweep.csv")
        header = h
        data[n] = np.array([[float(v) for v in r] for r in rows])
        table += [[n, *r] for r in rows]
    with open(out / "sweep_compare.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["variant", *header])
        w.writerows(table)
    cols = list(range(1, len(header)))
    nc = 4
    nr = (len(cols) + nc - 1) // nc
    fig, axs = plt.subplots(nr, nc, figsize=ieee.figsize(2, 0.36 * nr))
    axs = np.atleast_2d(axs)
    xlog = header[0].split(" ")[0] in ("L", "Na")
    for ax, j in zip(axs.ravel(), cols, strict=False):
        for k, n in enumerate(have):
            ax.plot(data[n][:, 0], data[n][:, j], "o-", color=color(k), ms=2, label=n)
        if header[j].startswith(("I_off", "I_on/I_off")):
            ax.set_yscale("log")
        if xlog:
            ax.set_xscale("log")
        ax.set_title(header[j], fontsize=6)
        ax.set_xlabel(header[0], fontsize=5)
        ax.tick_params(labelsize=5)
    for ax in axs.ravel()[len(cols):]:
        ax.axis("off")
    axs.ravel()[0].legend(fontsize=4)
    fig.tight_layout(h_pad=1.2)                          # keep the x labels clear of the next row
    save_fig(fig, out / "sweep_compare.png")
    if not keep_open:
        plt.close(fig)
    return [out / "sweep_compare.csv", out / "sweep_compare.png"]
