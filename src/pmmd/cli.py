"""pmmd-sim: command-line front end for the 2D drift-diffusion MOSFET simulator.

    pmmd-sim idvg    --L 100nm --vds 0.05,1.0 --vgs -0.2:1.2:0.05
    pmmd-sim idvd    --L 100nm --vgs 0.6,0.8,1.0 --vds 0:1.2:0.05
    pmmd-sim extract --L 60nm
    pmmd-sim sweep   --param L --values 400nm,200nm,100nm,60nm
    pmmd-sim maps    --L 50nm --vgs 0 --vds 1.0

    pmmd-sim profile --L 100nm --vgs 1.0 --vds 0.05,0.5,1.0 --show
    pmmd-sim mueff   --L 400nm --mobility field --vbs -1
    pmmd-sim ade init && pmmd-sim ade set L=60nm && pmmd-sim ade run      # ADE-style session
    pmmd-sim sweep   --param vbs --values 0,-0.5,-1,-2 --L 400nm     # body effect, gamma

Every command prints a table and writes CSV, PNG and a log to
sim-results/<command>_<timestamp>/ (or --out DIR). --show (or PMMD_SHOW=1) opens the
plots in matplotlib windows after the run (see pmmd.plotting.show).
"""
from __future__ import annotations

import argparse
import csv
import datetime
import logging
import pathlib
import re
import sys
import time

import numpy as np

from . import __version__

UA_PER_UM = 1e2           # A/cm -> uA/um
Q_E = 1.602176634e-19     # C
GRIDS = {"fast": 2e-7, "normal": 1e-7, "fine": 0.5e-7}
UNITS = {"nm": 1e-7, "um": 1e-4, "cm": 1.0, "m": 100.0}
LOG = logging.getLogger("pmmd.cli")


# ------------------------------------------------------------------ argument parsing helpers
def length(text: str) -> float:
    """'100nm', '0.1um', '1e-5' (cm) -> cm."""
    m = re.fullmatch(r"\s*([0-9.eE+-]+)\s*(nm|um|cm|m)?\s*", str(text))
    if not m:
        raise argparse.ArgumentTypeError(f"not a length: {text!r} (use e.g. 100nm, 0.1um)")
    return float(m.group(1)) * UNITS[m.group(2) or "cm"]


def voltages(text: str) -> np.ndarray:
    """'0.05,1.0' -> [0.05, 1.0];  '-0.2:1.2:0.05' -> start:stop:step (stop included)."""
    text = str(text).strip()
    if ":" in text:
        parts = [float(p) for p in text.split(":")]
        if len(parts) != 3 or parts[2] == 0:
            raise argparse.ArgumentTypeError(f"range must be start:stop:step, got {text!r}")
        a, b, s = parts
        n = int(np.floor((b - a) / s + 1e-9)) + 1
        return np.round(a + s * np.arange(n), 12)
    try:
        return np.array([float(v) for v in text.split(",")])
    except ValueError as exc:
        raise argparse.ArgumentTypeError(f"not a voltage list: {text!r}") from exc


def positive(text: str) -> float:
    v = float(text)
    if v <= 0:
        raise argparse.ArgumentTypeError(f"must be positive, got {text}")
    return v


def vsat_arg(text: str):
    return None if str(text).lower() in ("none", "off", "0") else float(text)


def add_device_args(p: argparse.ArgumentParser) -> None:
    g = p.add_argument_group("device")
    g.add_argument("--L", type=length, default=length("100nm"), help="gate length (default 100nm)")
    g.add_argument("--tox", type=length, default=length("2nm"), help="oxide thickness (default 2nm)")
    g.add_argument("--Na", type=float, default=1e18, help="body doping, cm^-3 (default 1e18)")
    g.add_argument("--xj", type=length, default=length("20nm"), help="junction depth (default 20nm)")
    g.add_argument("--Nsd", type=float, default=1e20, help="source/drain doping, cm^-3 (default 1e20)")
    g.add_argument("--phi-m", type=float, default=None,
                   help="gate work function, eV (default: n+ poly, 4.05; +0.1 eV raises V_t by 0.1 V)")
    g.add_argument("--T", type=positive, default=300.0, help="temperature, K (default 300)")
    g.add_argument("--vbs", type=float, default=0.0,
                   help="body-source voltage V_BS, V (default 0; negative = reverse body bias, raises V_t)")
    m = p.add_argument_group("model")
    m.add_argument("--mu0", type=float, default=300.0, help="low-field mobility, cm^2/Vs (default 300)")
    m.add_argument("--vsat", type=vsat_arg, default=1e7, help="saturation velocity cm/s, or 'none' (default 1e7)")
    m.add_argument("--mobility", choices=("constant", "doping", "field", "full"), default="constant",
                   help="mobility model: constant mu0 | doping (Caughey-Thomas) | field (vertical-field "
                        "degradation) | full (both) (default constant)")
    m.add_argument("--ecrit", type=float, default=1.5e6,
                   help="critical vertical field of the surface degradation, V/cm (default 1.5e6)")
    m.add_argument("--grid", choices=GRIDS, default="fast",
                   help="channel grid: fast 2 nm, normal 1 nm, fine 0.5 nm (default fast)")
    o = p.add_argument_group("output")
    o.add_argument("--out", type=pathlib.Path, default=None, help="output folder (default sim-results/<cmd>_<time>)")
    o.add_argument("--no-plot", action="store_true", help="skip the PNG plot")
    o.add_argument("--show", action=argparse.BooleanOptionalAction, default=None,
                   help="open the plots in matplotlib windows after the run (zoom, pan, save); falls back "
                        "to the system image viewer (default: $PMMD_SHOW, else off)")
    o.add_argument("--log-dir", default=None,
                   help="folder for run logs (default: $PMMD_LOG_DIR or ./logs; not tracked by git)")
    o.add_argument("--log-level", choices=("INFO", "DEBUG"), default="INFO",
                   help="INFO: one line per bias point; DEBUG: also every Gummel iteration (default INFO)")


def make_device(a, **override):
    from .solvers import DD2D
    kw = dict(L=a.L, tox=a.tox, Na=a.Na, xj=a.xj, Nsd=a.Nsd, mu0=a.mu0, vsat=a.vsat, hc=GRIDS[a.grid],
              mobility=a.mobility, ecrit=a.ecrit, T=a.T, phi_m=a.phi_m)
    vbs = override.pop("vbs", a.vbs)
    kw.update(override)
    d = DD2D(**kw)
    d.vb = float(vbs)                 # body bias held for every point of the run
    return d


def describe(a) -> str:
    vs = "none" if a.vsat is None else f"{a.vsat:g} cm/s"
    extra = ((f", T = {a.T:g} K" if a.T != 300 else "") + (f", phi_m = {a.phi_m:g} eV" if a.phi_m is not None else "")
             + (f", V_BS = {a.vbs:g} V" if a.vbs else ""))
    return (f"L = {a.L * 1e7:g} nm, t_ox = {a.tox * 1e7:g} nm, N_a = {a.Na:.2g} cm^-3, x_j = {a.xj * 1e7:g} nm{extra}, "
            f"mu0 = {a.mu0:g} cm^2/Vs, v_sat = {vs}, mobility = {a.mobility}"
            + (f" (E_c = {a.ecrit:.3g} V/cm)" if a.mobility in ("field", "full") else "") + f", grid = {a.grid}")


# ------------------------------------------------------------------ output helpers
def out_dir(a, cmd: str) -> pathlib.Path:
    d = a.out or pathlib.Path("sim-results") / f"{cmd}_{datetime.datetime.now():%Y%m%d_%H%M%S}"
    d.mkdir(parents=True, exist_ok=True)
    return d


RUN = {}
ARGV: list[str] = []


def start_log(d: pathlib.Path, cmd: str, a) -> None:
    """Start the run log: logs/pmmd-sim/<cmd>_<time>_<id>.log (+ .jsonl) and <results>/run.log."""
    from . import logs
    details = {"device": describe(a), "output": str(d)}
    path = logs.enable(cmd.replace(" ", "_"), level=a.log_level, base=a.log_dir, subdir="pmmd-sim",
                       command="pmmd-sim " + " ".join(ARGV), details=details)
    logs.add_file(d / "run.log")
    logs.set_output(d)
    RUN.update(log=path, out=d)


def write_csv(path: pathlib.Path, header: list[str], rows) -> None:
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(header)
        for r in rows:
            w.writerow([f"{v:.6g}" if isinstance(v, (float, np.floating)) else v for v in r])


def table(header: list[str], rows, fmt: list[str]) -> str:
    cells = [[f.format(v) if isinstance(v, (int, float, np.floating)) else str(v) for v, f in zip(r, fmt, strict=True)]
             for r in rows]
    w = [max(len(h), *(len(c[i]) for c in cells)) for i, h in enumerate(header)]
    line = "  ".join(h.rjust(w[i]) for i, h in enumerate(header))
    return "\n".join([line, "-" * len(line)] + ["  ".join(c[i].rjust(w[i]) for i in range(len(w))) for c in cells])


def say(text: str = "") -> None:
    print(text, flush=True)


def solve_point(d, vg, vd):
    d.solve_dd(vg, vd)                       # the solver logs the bias_point event
    if not d.converged:
        say(f"  warning: not converged at V_GS = {vg:.3f} V, V_DS = {vd:.3f} V; use smaller voltage steps")
    return d.drain_current() * UA_PER_UM


FC_PER_UM = 1e11            # C/cm (charge per cm of width) -> fC/um


def transfer(a, vgs, vds, qg: list | None = None, ok: list | None = None):
    """I_D (uA/um) along V_GS; appends the gate charge (fC/um) at each point to ``qg`` and whether
    the point is above the numerical current floor (continuity error below CONT_ERR_WARN) to ``ok``."""
    d = make_device(a)
    out = []
    for v in vgs:
        out.append(solve_point(d, v, vds))
        if qg is not None:
            qg.append(d.gate_charge() * FC_PER_UM)
        if ok is not None:
            ok.append(d.continuity_error() <= d.CONT_ERR_WARN)
    return np.array(out)


def output(a, vds, vg, qg: list | None = None):
    """I_D (uA/um) along V_DS; appends the gate charge (fC/um) at each point to ``qg`` if given."""
    d = make_device(a)
    out = []
    for v in vds:
        out.append(solve_point(d, vg, v))
        if qg is not None:
            qg.append(d.gate_charge() * FC_PER_UM)
    return np.array(out)


SHOW: dict = {}             # {"backend": str | None, "reason": str} when --show is active


def figure():
    import matplotlib
    if not SHOW.get("backend"):
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from .plotting import ieee
    ieee.use()
    return plt, ieee


def small_signal_table(vgs, id_, qg, vds):
    """(header, rows) of g_m, g_m/I_D, Q_G, C_gg and f_T versus V_GS at one V_DS."""
    from .extract import gate_capacitance, gm_over_id, transconductance, transit_frequency
    k = np.argsort(vgs)
    vgs, id_ = np.asarray(vgs)[k], np.asarray(id_)[k]
    qg = None if qg is None or not len(qg) else np.asarray(qg)[k]
    gm, eff = transconductance(vgs, id_), gm_over_id(vgs, id_)
    hdr = ["VGS_V", f"ID_uA_per_um_VDS_{vds:g}V", "gm_uS_per_um", "gm_over_ID_per_V"]
    cols = [vgs, id_, gm, eff]
    if qg is not None:
        cgg = gate_capacitance(vgs, qg)
        hdr += ["QG_fC_per_um", "Cgg_fF_per_um", "fT_GHz"]
        cols += [qg, cgg, transit_frequency(gm * 1e-6, cgg * 1e-15) / 1e9]
    return hdr, list(zip(*cols, strict=True))


# ------------------------------------------------------------------ commands
def cmd_idvg(a) -> int:
    d = out_dir(a, "idvg"); start_log(d, "idvg", a)
    say(f"I_D-V_GS  |  {describe(a)}")
    curves, charges = {}, {}
    for vd in a.vds:
        t0 = time.perf_counter()
        charges[vd] = []
        curves[vd] = transfer(a, a.vgs, vd, charges[vd])
        say(f"  V_DS = {vd:g} V: {len(a.vgs)} points in {time.perf_counter() - t0:.1f} s")
    rows = [[v] + [curves[vd][k] for vd in a.vds] for k, v in enumerate(a.vgs)]
    hdr = ["VGS_V"] + [f"ID_uA_per_um_VDS_{vd:g}V" for vd in a.vds]
    write_csv(d / "idvg.csv", hdr, rows)
    if len(a.vgs) >= 2:
        for vd in a.vds:
            write_csv(d / f"small_signal_VDS_{vd:g}V.csv",
                      *small_signal_table(a.vgs, curves[vd], np.array(charges[vd]), vd))
    say(); say(table(["V_GS (V)"] + [f"I_D @ {vd:g} V (uA/um)" for vd in a.vds], rows,
                     ["{:.3f}"] + ["{:.4g}"] * len(a.vds)))
    if not a.no_plot:
        plt, ieee = figure()
        fig, ax = plt.subplots(1, 2, figsize=ieee.figsize(2, 0.38))
        for vd in a.vds:
            ax[0].semilogy(a.vgs, curves[vd], label=f"$V_{{DS}}$ = {vd:g} V")
            ax[1].plot(a.vgs, curves[vd], label=f"$V_{{DS}}$ = {vd:g} V")
        for x in ax:
            x.set_xlabel("$V_{GS}$ (V)"); x.set_ylabel(r"$I_D$ ($\mu$A/$\mu$m)"); x.legend()
        fig.suptitle(f"L = {a.L * 1e7:g} nm, $t_{{ox}}$ = {a.tox * 1e7:g} nm", fontsize=8)
        fig.tight_layout(); fig.savefig(d / "idvg.png")
    say(); say(f"results: {d}")
    return 0


def cmd_idvd(a) -> int:
    d = out_dir(a, "idvd"); start_log(d, "idvd", a)
    say(f"I_D-V_DS  |  {describe(a)}")
    curves = {}
    for vg in a.vgs:
        t0 = time.perf_counter()
        curves[vg] = output(a, a.vds, vg)
        say(f"  V_GS = {vg:g} V: {len(a.vds)} points in {time.perf_counter() - t0:.1f} s")
    rows = [[v] + [curves[vg][k] for vg in a.vgs] for k, v in enumerate(a.vds)]
    write_csv(d / "idvd.csv", ["VDS_V"] + [f"ID_uA_per_um_VGS_{vg:g}V" for vg in a.vgs], rows)
    if len(a.vds) >= 2:
        from .extract import output_conductance
        g = {vg: output_conductance(a.vds, curves[vg]) for vg in a.vgs}
        write_csv(d / "gds.csv", ["VDS_V"] + [f"gds_uS_per_um_VGS_{vg:g}V" for vg in a.vgs],
                  [[v] + [g[vg][k] for vg in a.vgs] for k, v in enumerate(np.sort(a.vds))])
    say(); say(table(["V_DS (V)"] + [f"I_D @ {vg:g} V (uA/um)" for vg in a.vgs], rows,
                     ["{:.3f}"] + ["{:.4g}"] * len(a.vgs)))
    if not a.no_plot:
        plt, ieee = figure()
        fig, ax = plt.subplots(figsize=ieee.figsize(1, 0.8))
        for vg in a.vgs:
            ax.plot(a.vds, curves[vg], label=f"{vg:g} V")
        ax.set_xlabel("$V_{DS}$ (V)"); ax.set_ylabel(r"$I_D$ ($\mu$A/$\mu$m)"); ax.legend(title="$V_{GS}$")
        ax.set_title(f"L = {a.L * 1e7:g} nm", fontsize=8)
        fig.tight_layout(); fig.savefig(d / "idvd.png")
    say(); say(f"results: {d}")
    return 0


def figures_of_merit(a, verbose: bool = True) -> tuple[dict, dict]:
    from .extract import figures_of_merit as fom
    vgs = voltages(f"{a.vg_min}:{a.von}:{a.vg_step}")
    qg_sat, qg_out, ok_lin, ok_sat = [], [], [], []
    lin = transfer(a, vgs, a.vds_lin, ok=ok_lin)
    sat = transfer(a, vgs, a.vds_sat, qg_sat, ok=ok_sat)
    vds = voltages(f"0.05:{a.vds_sat}:0.05")
    out = output(a, vds, a.von, qg_out) if a.output else None
    # leave points below the numerical current floor (deep off-state) out of the fits
    keep = np.array(ok_lin) & np.array(ok_sat)
    if not keep.all():
        say(f"  {int((~keep).sum())} deep-off point(s) below the numerical current floor "
            f"(V_GS <= {vgs[~keep].max():g} V) left out of the extraction")
    res = fom(vgs[keep], lin[keep], sat[keep], a.vds_lin, a.vds_sat, a.icrit, a.von,
              vds=vds if out is not None else None, id_out=out, qg_sat=np.array(qg_sat)[keep],
              qg_out=np.array(qg_out) if out is not None else None)
    from .logs import event
    event(LOG, logging.INFO, "figures_of_merit", **{k: float(f"{v:.6g}") for k, v in res.items()})
    return res, dict(vgs=vgs, lin=lin, sat=sat, vds=vds, out=out, qg_sat=np.array(qg_sat))


FOM_ROWS = [("vt_lin", "V_t,lin (constant current)", "V", "{:.3f}", 1),
            ("vt_sat", "V_t,sat (constant current)", "V", "{:.3f}", 1),
            ("vt_maxgm", "V_t (max g_m, linear)", "V", "{:.3f}", 1),
            ("ss_lin", "SS (linear)", "mV/dec", "{:.1f}", 1e3),
            ("ss_sat", "SS (saturation)", "mV/dec", "{:.1f}", 1e3),
            ("dibl", "DIBL", "mV/V", "{:.1f}", 1e3),
            ("i_on", "I_on", "uA/um", "{:.4g}", 1),
            ("i_off", "I_off", "uA/um", "{:.3g}", 1),
            ("on_off", "I_on / I_off", "", "{:.3g}", 1),
            ("gm_max", "g_m,max (saturation)", "uS/um", "{:.4g}", 1),
            ("gm_id_max", "g_m/I_D max (saturation)", "1/V", "{:.3g}", 1),
            ("cgg_on", "C_gg at V_on (saturation)", "fF/um", "{:.4g}", 1),
            ("ft_on", "f_T at V_on", "GHz", "{:.4g}", 1),
            ("ft_max", "f_T,max", "GHz", "{:.4g}", 1),
            ("gds_sat", "g_ds (saturation)", "uS/um", "{:.4g}", 1),
            ("ro", "r_o", "V*um/uA", "{:.4g}", 1),
            ("intrinsic_gain", "intrinsic gain g_m/g_ds", "V/V", "{:.3g}", 1),
            ("cgd_sat", "C_gd (saturation)", "fF/um", "{:.4g}", 1)]


def cmd_extract(a) -> int:
    d = out_dir(a, "extract"); start_log(d, "extract", a)
    say(f"figures of merit  |  {describe(a)}")
    say(f"  I_crit = {a.icrit:g} uA/um, V_DS,lin = {a.vds_lin:g} V, V_DS,sat = {a.vds_sat:g} V, "
        f"V_on = {a.von:g} V (running...)")
    t0 = time.perf_counter()
    res, data = figures_of_merit(a)
    rows = [(label, f.format(res[k] * s), unit) for k, label, unit, f, s in FOM_ROWS if k in res]
    write_csv(d / "figures_of_merit.csv", ["quantity", "value", "unit"],
              [(k, res[k] * s, unit) for k, _, unit, _, s in FOM_ROWS if k in res])
    write_csv(d / "idvg.csv", ["VGS_V", f"ID_uA_per_um_VDS_{a.vds_lin:g}V", f"ID_uA_per_um_VDS_{a.vds_sat:g}V"],
              zip(data["vgs"], data["lin"], data["sat"], strict=True))
    write_csv(d / "small_signal.csv", *small_signal_table(data["vgs"], data["sat"], data["qg_sat"], a.vds_sat))
    say(); say(table(["quantity", "value", "unit"], rows, ["{}", "{}", "{}"]))
    say(f"\n  ({time.perf_counter() - t0:.0f} s)")
    if not a.no_plot:
        plt, ieee = figure()
        fig, ax = plt.subplots(figsize=ieee.figsize(1, 0.8))
        ax.semilogy(data["vgs"], data["lin"], label=f"$V_{{DS}}$ = {a.vds_lin:g} V")
        ax.semilogy(data["vgs"], data["sat"], label=f"$V_{{DS}}$ = {a.vds_sat:g} V")
        ax.axhline(a.icrit, color="0.5", lw=0.6)
        for v in (res["vt_lin"], res["vt_sat"]):
            ax.axvline(v, color="0.5", lw=0.6, ls=":")
        ax.set_xlabel("$V_{GS}$ (V)"); ax.set_ylabel(r"$I_D$ ($\mu$A/$\mu$m)"); ax.legend()
        ax.set_title(f"L = {a.L * 1e7:g} nm: SS = {res['ss_lin'] * 1e3:.0f} mV/dec, "
                     f"DIBL = {res['dibl'] * 1e3:.0f} mV/V", fontsize=7)
        fig.tight_layout(); fig.savefig(d / "extract.png")
    say(f"results: {d}")
    return 0


PROFILE_COLS = [("psi_s", "psi_s_V", 1), ("Ec_eV", "Ec_eV", 1), ("Ex", "Ex_V_per_cm", 1),
                ("N", "N_cm2", 1), ("v", "v_cm_per_s", 1), ("mu_s", "mu_s_cm2_per_Vs", 1),
                ("yc_nm", "y_centroid_nm", 1)]


def cmd_profile(a) -> int:
    d = out_dir(a, "profile"); start_log(d, "profile", a)
    say(f"channel profile at V_GS = {a.vgs:g} V, V_DS = {', '.join(f'{v:g}' for v in a.vds)} V  |  {describe(a)}")
    dev = make_device(a)
    targets = sorted(set(float(v) for v in a.vds))
    ramp = sorted(set(targets) | {float(v) for v in voltages(f"0.05:{max(targets)}:0.25")})
    prof = {}
    for v in ramp:                                   # ramp the drain for robust convergence
        solve_point(dev, a.vgs, v)
        if any(abs(v - t) < 1e-12 for t in targets):
            prof[v] = dev.channel_profile()
    x = dev.x * 1e7
    hdr = ["x_nm"] + [f"{name}_VDS_{v:g}V" for v in targets for _, name, _ in PROFILE_COLS]
    rows = [[x[i]] + [prof[v][key][i] * sc for v in targets for key, _, sc in PROFILE_COLS] for i in range(len(x))]
    write_csv(d / "profile.csv", hdr, rows)
    shdr = ["VDS_V", "ID_uA_per_um", "QG_fC_per_um", "x_top_nm", "Ec_top_eV", "N_top_cm2", "v_inj_cm_per_s",
            "v_max_cm_per_s", "Ex_peak_V_per_cm", "x_peak_nm"]
    srows = [[v, prof[v]["id_A_cm"] * UA_PER_UM, prof[v]["qg"], prof[v]["x_top_nm"], prof[v]["Ec_top_eV"],
              prof[v]["N_top"], prof[v]["v_inj"], prof[v]["v_max"], prof[v]["Ex_peak"], prof[v]["x_peak_nm"]]
             for v in targets]
    write_csv(d / "profile_summary.csv", shdr, srows)
    from .logs import event
    for r in srows:
        event(LOG, logging.INFO, "channel_profile", **{k: float(f"{v:.6g}") for k, v in zip(shdr, r, strict=True)})
    say(); say(table(["V_DS (V)", "I_D (uA/um)", "barrier E_c (eV)", "at x (nm)", "v_inj (cm/s)",
                      "v_max (cm/s)", "peak |E_x| (V/cm)", "at x (nm)"],
                     [[r[0], r[1], r[4], r[3], r[6], r[7], r[8], r[9]] for r in srows],
                     ["{:.3g}", "{:.4g}", "{:.4f}", "{:.1f}", "{:.3g}", "{:.3g}", "{:.3g}", "{:.1f}"]))
    say(f"  source/drain junctions at x = {dev.xs * 1e7:g} and {dev.xd * 1e7:g} nm")
    if not a.no_plot:
        plt, ieee = figure()
        fig, ax = plt.subplots(2, 2, figsize=ieee.figsize(2, 0.62), sharex=True)
        m = (x >= dev.xs * 1e7 - 15) & (x <= dev.xd * 1e7 + 15)
        for v in targets:
            p, lab = prof[v], f"{v:g} V"
            ax[0, 0].plot(x[m], p["Ec_eV"][m], label=lab)
            ax[0, 1].semilogy(x[m], p["N"][m], label=lab)
            ax[1, 0].semilogy(x[m], p["v"][m], label=lab)
            ax[1, 1].plot(x[m], np.abs(p["Ex"][m]) / 1e3, label=lab)
        if a.vsat is not None:
            ax[1, 0].axhline(a.vsat, color="0.5", lw=0.6, ls="--")
        titles = [("(a) conduction band at the surface", "$E_c - E_{F,s}$ (eV)"),
                  ("(b) electron sheet density", "$N$ (cm$^{-2}$)"),
                  ("(c) average velocity $I_D/qN$", "$v$ (cm/s)"),
                  ("(d) lateral field at the surface", r"$|E_x|$ (kV/cm)")]
        for k, (t, yl) in zip(ax.ravel(), titles, strict=True):
            k.set_title(t, fontsize=7); k.set_ylabel(yl)
            for xj in (dev.xs * 1e7, dev.xd * 1e7):
                k.axvline(xj, color="0.7", lw=0.5, ls=":")
        for k in ax[1]:
            k.set_xlabel("x (nm)")
        ax[0, 0].legend(title="$V_{DS}$", fontsize=6)
        fig.suptitle(f"L = {a.L * 1e7:g} nm, $V_{{GS}}$ = {a.vgs:g} V", fontsize=8)
        fig.tight_layout(); fig.savefig(d / "profile.png")
    say(); say(f"results: {d}")
    return 0


def cmd_mueff(a) -> int:
    d = out_dir(a, "mueff"); start_log(d, "mueff", a)
    say(f"effective mobility at V_DS = {a.vds:g} V  |  {describe(a)}")
    dev = make_device(a)
    rows = []
    for vg in a.vgs:
        solve_point(dev, float(vg), a.vds)
        r = dev.effective_mobility()
        rows.append([float(vg), dev.drain_current() * UA_PER_UM, r["n_inv"], r["e_eff"] / 1e6, r["mu_eff"],
                     r["q_dep"] / Q_E])
    hdr = ["VGS_V", "ID_uA_per_um", "N_inv_cm2", "E_eff_MV_per_cm", "mu_eff_cm2_per_Vs", "N_dep_cm2"]
    write_csv(d / "mueff.csv", hdr, rows)
    say(); say(table(["V_GS (V)", "I_D (uA/um)", "N_inv (cm^-2)", "E_eff (MV/cm)", "mu_eff (cm^2/Vs)"],
                     [r[:5] for r in rows], ["{:.3g}", "{:.4g}", "{:.3g}", "{:.3f}", "{:.1f}"]))
    say("  mu_eff = I_D L / (q N_inv V_DS) and E_eff = (Q_dep + Q_inv/2)/eps_Si at mid-channel; "
        "use a long channel and a small V_DS")
    if not a.no_plot:
        plt, ieee = figure()
        fig, ax = plt.subplots(1, 2, figsize=ieee.figsize(2, 0.36))
        ok = [r for r in rows if r[2] > 1e11]                      # strong inversion only
        ax[0].plot([r[3] for r in ok], [r[4] for r in ok], "o-")
        ax[0].set_xlabel("$E_{eff}$ (MV/cm)"); ax[0].set_ylabel(r"$\mu_{eff}$ (cm$^2$/V s)")
        ax[0].set_title(r"(a) effective mobility", fontsize=7)
        ax[1].semilogy([r[0] for r in rows], [r[2] for r in rows], "o-")
        ax[1].set_xlabel("$V_{GS}$ (V)"); ax[1].set_ylabel("$N_{inv}$ (cm$^{-2}$)")
        ax[1].set_title("(b) inversion charge (mid-channel)", fontsize=7)
        fig.tight_layout(); fig.savefig(d / "mueff.png")
    say(); say(f"results: {d}")
    return 0


def ltable(header: list[str], rows) -> str:
    """Left-aligned text table (ADE-style panels)."""
    cells = [[str(c) for c in r] for r in rows]
    w = [max(len(h), *(len(c[i]) for c in cells)) if cells else len(h) for i, h in enumerate(header)]
    line = lambda r: "  ".join(c.ljust(w[i]) for i, c in enumerate(r)).rstrip()
    return "\n".join([line(header), "  ".join("-" * x for x in w)] + [line(r) for r in cells])


def _ade_panel(st: dict, path) -> None:
    """The ADE-style session window: design variables, analyses and outputs."""
    dv, an = st["design_variables"], st["analyses"]
    bar = "=" * 78
    say(bar); say(f" pmmd ADE  |  nmos  |  state: {path}"); say(bar)
    say(" Design Variables")
    say(ltable(["#", "Name", "Value"], [[k + 1, n, v] for k, (n, v) in enumerate(dv.items())]))
    say(); say(" Analyses")
    rows = []
    for k, (name, spec) in enumerate(an.items()):
        args = " ".join(f"{a}={b}" for a, b in spec.items() if a != "enable")
        rows.append([k + 1, name, "on" if spec.get("enable", True) else "off", args or "-"])
    say(ltable(["#", "Type", "Enable", "Arguments"], rows))
    say(); say(" Outputs")
    say(ltable(["#", "Name", "Expression", "Unit", "Spec"],
               [[k + 1, o.get("name", ""), o["expr"], o.get("unit", ""), o.get("spec", "")]
                for k, o in enumerate(st["outputs"])]))
    say(bar)


def _ade_results(rows: list[dict]) -> str:
    from .ade import fmt_value
    return ltable(["#", "Name", "Expression", "Value", "Unit", "Spec", "Pass/Fail"],
                  [[k + 1, r["name"], r["expr"], fmt_value(r["value"]), r["unit"], r["spec"],
                    r["status"] + (f"  {r['note']}" if r["note"] else "")] for k, r in enumerate(rows)])


def cmd_ade(a) -> int:
    from . import ade
    path = pathlib.Path(a.state)
    if a.action == "init":
        if path.exists() and not a.force:
            raise ValueError(f"{path} exists; use --force to overwrite")
        ade.save_state(ade.DEFAULT_STATE, path)
        say(f"wrote {path}: edit it or use 'pmmd-sim ade set NAME=VALUE', then 'pmmd-sim ade run'")
        return 0
    st = ade.load_state(path)
    if a.action == "set":
        if not a.assignments:
            raise ValueError("give NAME=VALUE pairs, e.g. pmmd-sim ade set L=60nm vds=0.8")
        for c in ade.set_vars(st, a.assignments):
            say(f"  {c}")
        ade.save_state(st, path)
        say(f"saved {path}")
        return 0
    if a.action == "show":
        _ade_panel(st, path)
        return 0
    # run
    dv, an = st["design_variables"], st["analyses"]
    on = {k: v for k, v in an.items() if v.get("enable", True)}
    if not on:
        raise ValueError("no analysis enabled in the state file")
    ns = ade.namespace(dv)
    for k in ("out", "log_dir", "log_level", "no_plot", "show"):
        setattr(ns, k, getattr(a, k))
    d = out_dir(ns, "ade"); start_log(d, "ade run", ns)
    _ade_panel(st, path)
    say(f"Running: {', '.join(on)}  |  {describe(ns)}  |  V_GS = {dv.get('vgs')} V, V_DS = {dv.get('vds')} V, "
        f"V_BS = {dv.get('vbs', 0)} V")
    from .logs import event
    if "param" in on:
        p = on["param"]
        var, values = p["var"], [str(v) for v in p["values"]]
        if var not in ade.DEVICE_VARS and var not in ade.BIAS_VARS:
            raise ValueError(f"parametric variable must be a design variable, got {var!r}")
        results, curves = [], []
        for v in values:
            t0 = time.perf_counter()
            dvk = {**dv, var: v}
            op = ade.operating_point(dvk) if "op" in on else None
            dc = ade.dc_sweep(dvk, on["dc"]) if "dc" in on else None
            rows = ade.evaluate_outputs(st["outputs"], op, dc)
            results.append((v, rows)); curves.append((v, dc))
            say(f"  {var} = {v}: done in {time.perf_counter() - t0:.0f} s")
        names = [r["name"] for r in results[0][1]]
        prow = [[v] + [ade.fmt_value(r["value"]) + (" *" if r["status"] == "fail" else "") for r in rows]
                for v, rows in results]
        say(); say(" Parametric results  (* = fails its spec, - = not evaluated)")
        say(ltable([var] + names, prow))
        write_csv(d / "outputs_param.csv", [var] + names, [[v] + [r["value"] for r in rows] for v, rows in results])
        n_fail = sum(r["status"] == "fail" for _, rows in results for r in rows)
        n_na = sum(r["status"] == "n/a" for _, rows in results for r in rows)
        dc_list = [(f"{var} = {v}", c) for v, c in curves if c]
        last_op = None
    else:
        op = ade.operating_point(dv) if "op" in on else None
        dc = ade.dc_sweep(dv, on["dc"]) if "dc" in on else None
        rows = ade.evaluate_outputs(st["outputs"], op, dc)
        say(); say(" Results"); say(_ade_results(rows))
        write_csv(d / "outputs.csv", ["name", "expression", "value", "unit", "spec", "status"],
                  [[r["name"], r["expr"], r["value"], r["unit"], r["spec"], r["status"]] for r in rows])
        for r in rows:
            event(LOG, logging.INFO, "ade_output", output=r["name"], value=ade.fmt_value(r["value"]),
                  spec=r["spec"] or "-", status=r["status"] or "-")
        n_fail = sum(r["status"] == "fail" for r in rows)
        n_na = sum(r["status"] == "n/a" for r in rows)
        dc_list = [("", dc)] if dc else []
        last_op = op
    if last_op:
        units = dict(id="uA_per_um", gm="uS_per_um", gds="uS_per_um", gm_id="per_V", gain="V_per_V", vth="V",
                     vov="V", qg="fC_per_um", cgg="fF_per_um", ft="GHz")
        write_csv(d / "op.csv", [f"{k}_{units[k]}" if k in units else k for k in last_op], [list(last_op.values())])
    for label, dc in dc_list:
        names = list(dc["waves"])
        suffix = re.sub(r"[^0-9A-Za-z.]+", "_", label).strip("_")
        write_csv(d / (f"dc_{suffix}.csv" if suffix else "dc.csv"), [dc["var"].upper() + "_V"] + names,
                  [[x] + [dc["waves"][n].y[i] for n in names] for i, x in enumerate(dc["x"])])
    if dc_list and not a.no_plot:
        plt, ieee = figure()
        first = dc_list[0][1]
        second = "GM" if first["var"] == "vgs" else "GDS"
        fig, ax = plt.subplots(2, 1, figsize=ieee.figsize(1, 1.1), sharex=True)
        for label, dc in dc_list:
            kw = {"label": label} if label else {}
            plot_id = ax[0].semilogy if dc["var"] == "vgs" else ax[0].plot
            plot_id(dc["x"], np.maximum(dc["waves"]["ID"].y, 1e-12), **kw)
            ax[1].plot(dc["x"], dc["waves"][second].y, **kw)
        ax[0].set_ylabel("$I_D$ ($\\mu$A/$\\mu$m)")
        ax[1].set_ylabel(("$g_m$" if second == "GM" else "$g_{ds}$") + " ($\\mu$S/$\\mu$m)")
        ax[1].set_xlabel(f"${'V_{GS}' if first['var'] == 'vgs' else 'V_{DS}'}$ (V)")
        if dc_list[0][0]:
            ax[0].legend(fontsize=6)
        ax[0].set_title("pmmd ADE: DC waveforms", fontsize=8)
        fig.tight_layout(); fig.savefig(d / "waveforms.png")
    say(); say(f"results: {d}")
    say(f"specs:   {'all pass' if n_fail == 0 else f'{n_fail} fail'}"
        + (f" ({n_na} not evaluated: enable the analysis they need)" if n_na else ""))
    return 0


SWEEPABLE = {"L": length, "tox": length, "xj": length, "Na": float, "mu0": float, "vsat": vsat_arg,
             "ecrit": float, "T": positive, "phi_m": float, "vbs": float}


def body_effect(a, vbs, vt) -> dict:
    """Fit V_t = V_t0 + gamma (sqrt(2 phi_F + V_SB) - sqrt(2 phi_F)) to a V_BS sweep.

    Returns gamma (V^1/2), V_t0 and the long-channel theory gamma = sqrt(2 q eps_Si N_a) / C_ox
    with 2 phi_F = 2 V_T ln(N_a / n_i); short channels give a smaller gamma (charge sharing).
    """
    from .constants import EPS0, EPS_SI, Q
    dev = make_device(a)
    two_phif = 2 * dev.vt * np.log(a.Na / dev.ni)
    x = np.sqrt(two_phif - np.asarray(vbs, dtype=float))         # V_SB = -V_BS
    gamma, intercept = np.polyfit(x, np.asarray(vt, dtype=float), 1)
    theory = np.sqrt(2 * Q * EPS_SI * a.Na) / (dev.kd * EPS0 / a.tox)
    return dict(gamma=float(gamma), vt0=float(intercept + gamma * np.sqrt(two_phif)), gamma_theory=float(theory),
                two_phi_f=float(two_phif))


def cmd_sweep(a) -> int:
    conv = SWEEPABLE[a.param]
    values = [conv(v) for v in a.values.split(",")]
    d = out_dir(a, f"sweep_{a.param}"); start_log(d, f"sweep {a.param}", a)
    say(f"sweep of {a.param} over {len(values)} values  |  base device: {describe(a)}")
    rows, results = [], []
    for v in values:
        setattr(a, a.param, v)
        t0 = time.perf_counter()
        res, _ = figures_of_merit(a)
        results.append(res)
        shown = v * 1e7 if a.param in ("L", "tox", "xj") else v
        rows.append([shown, res["vt_lin"], res["vt_sat"], res["ss_lin"] * 1e3, res["dibl"] * 1e3,
                     res["i_on"], res["i_off"], res["on_off"]])
        say(f"  {a.param} = {shown:g}: done in {time.perf_counter() - t0:.0f} s")
    unit = " (nm)" if a.param in ("L", "tox", "xj") else (" (V)" if a.param == "vbs" else "")
    hdr = [f"{a.param}{unit}", "V_t,lin (V)", "V_t,sat (V)", "SS (mV/dec)", "DIBL (mV/V)",
           "I_on (uA/um)", "I_off (uA/um)", "I_on/I_off"]
    write_csv(d / "sweep.csv", hdr, rows)
    say(); say(table(hdr, rows, ["{:g}", "{:.3f}", "{:.3f}", "{:.1f}", "{:.1f}", "{:.4g}", "{:.3g}", "{:.3g}"]))
    if a.param == "vbs" and len(values) >= 2:
        be = body_effect(a, values, [r[1] for r in rows])
        write_csv(d / "body_effect.csv", ["quantity", "value", "unit"],
                  [["gamma", be["gamma"], "V^0.5"], ["gamma_theory_long_channel", be["gamma_theory"], "V^0.5"],
                   ["vt0_lin", be["vt0"], "V"], ["two_phi_F", be["two_phi_f"], "V"]])
        from .logs import event
        event(LOG, logging.INFO, "body_effect", **{k: round(v, 5) for k, v in be.items()})
        say(f"  body-effect coefficient gamma = {be['gamma']:.3f} V^1/2 from V_t,lin  (long-channel theory "
            f"sqrt(2 q eps_Si N_a)/C_ox = {be['gamma_theory']:.3f}, 2 phi_F = {be['two_phi_f']:.3f} V)")
    if not a.no_plot:
        plt, ieee = figure()
        x = np.array([r[0] for r in rows])
        fig, ax = plt.subplots(1, 3, figsize=ieee.figsize(2, 0.34))
        ax[0].plot(x, [r[1] for r in rows], "o-", label="lin"); ax[0].plot(x, [r[2] for r in rows], "s--", label="sat")
        ax[0].set_ylabel("$V_t$ (V)"); ax[0].legend(); ax[0].set_title("(a) threshold voltage", fontsize=7)
        ax[1].plot(x, [r[3] for r in rows], "o-"); ax[1].set_ylabel("SS (mV/dec)")
        ax[1].set_title("(b) subthreshold swing", fontsize=7)
        ax[2].plot(x, [r[4] for r in rows], "o-"); ax[2].set_ylabel("DIBL (mV/V)")
        ax[2].set_title("(c) DIBL", fontsize=7)
        for k in ax:
            k.set_xlabel(f"{a.param}{unit}")
            if a.param in ("L", "Na") and min(x) > 0:
                k.set_xscale("log")
        fig.tight_layout(); fig.savefig(d / "sweep.png")
    say(); say(f"results: {d}")
    return 0


def cmd_maps(a) -> int:
    d = out_dir(a, "maps"); start_log(d, "maps", a)
    say(f"device maps at V_GS = {a.vgs:g} V, V_DS = {a.vds:g} V  |  {describe(a)}")
    dev = make_device(a)
    steps = voltages(f"0:{a.vds}:{max(a.vds / 10, 0.05)}") if a.vds > 0 else np.array([0.0])
    for v in steps:                                  # ramp the drain for robust convergence
        solve_point(dev, a.vgs, float(v))
    if steps[-1] != a.vds:
        solve_point(dev, a.vgs, a.vds)
    i = dev.drain_current() * UA_PER_UM
    x, ps = dev.surface()
    xb, pmin, _ = dev.barrier()
    write_csv(d / "surface_potential.csv", ["x_nm", "psi_s_V"], zip(x * 1e7, ps, strict=True))
    np.savez_compressed(d / "fields.npz", x_cm=dev.x, y_cm=dev.y, psi_V=dev.psi, n_cm3=dev.n, phin_V=dev.phin)
    say(); say(table(["quantity", "value"], [("I_D (uA/um)", f"{i:.4g}"),
                                             ("barrier height psi_min (V)", f"{pmin:.4f}"),
                                             ("barrier position (nm)", f"{xb * 1e7:.1f}"),
                                             ("Gummel iterations (last)", f"{dev.history[-1]}")], ["{}", "{}"]))
    if not a.no_plot:
        plt, ieee = figure()
        fig, ax = plt.subplots(1, 3, figsize=(10, 3.0), layout="constrained")
        X, Y = dev.X * 1e7, dev.Y * 1e7
        c0 = ax[0].contourf(X, Y, dev.psi, 40, cmap="viridis"); fig.colorbar(c0, ax=ax[0], label=r"$\psi$ (V)")
        j = dev.j0
        c1 = ax[1].contourf(X[:, j:], Y[:, j:], np.log10(np.maximum(dev.n, 1))[:, j:], 40, cmap="magma")
        fig.colorbar(c1, ax=ax[1], label=r"log$_{10}$ n (cm$^{-3}$)")
        for k, t in zip(ax[:2], ["potential", "electron density"], strict=True):
            k.set_ylim(min(60, dev.y.max() * 1e7), -dev.tox * 1e7)
            k.set_xlabel("x (nm)"); k.set_ylabel("y (nm)"); k.set_title(t, fontsize=8)
        ax[2].plot(x * 1e7, ps); ax[2].axvline(xb * 1e7, color="0.5", ls=":")
        ax[2].set_xlabel("x (nm)"); ax[2].set_ylabel(r"$\psi_s$ (V)"); ax[2].set_title("surface potential", fontsize=8)
        fig.suptitle(f"L = {a.L * 1e7:g} nm, $V_{{GS}}$ = {a.vgs:g} V, $V_{{DS}}$ = {a.vds:g} V", fontsize=9)
        fig.savefig(d / "maps.png", dpi=200)
    say(); say(f"results: {d}")
    return 0


# ------------------------------------------------------------------ parser
def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="pmmd-sim",
        description="2D drift-diffusion simulator for planar bulk n-MOSFETs (pmmd.solvers.DD2D).",
        epilog="Lengths accept units (100nm, 0.1um); voltage lists are '0.05,1.0' or ranges "
               "'start:stop:step'. Results go to sim-results/<command>_<time>/.")
    p.add_argument("--version", action="version", version=f"pmmd-sim {__version__}")
    sub = p.add_subparsers(dest="command", required=True, metavar="COMMAND")

    s = sub.add_parser("idvg", help="transfer characteristics I_D-V_GS")
    add_device_args(s)
    s.add_argument("--vgs", type=voltages, default=voltages("-0.2:1.2:0.05"),
                   help="V_GS values (default -0.2:1.2:0.05)")
    s.add_argument("--vds", type=voltages, default=voltages("0.05,1.0"), help="V_DS values (default 0.05,1.0)")
    s.set_defaults(func=cmd_idvg)

    s = sub.add_parser("idvd", help="output characteristics I_D-V_DS")
    add_device_args(s)
    s.add_argument("--vds", type=voltages, default=voltages("0.05:1.2:0.05"),
                   help="V_DS values (default 0.05:1.2:0.05)")
    s.add_argument("--vgs", type=voltages, default=voltages("0.6,0.8,1.0,1.2"),
                   help="V_GS values (default 0.6,0.8,1.0,1.2)")
    s.set_defaults(func=cmd_idvd)

    def fom_args(s):
        g = s.add_argument_group("extraction")
        g.add_argument("--vds-lin", type=float, default=0.05, help="linear-region V_DS (default 0.05)")
        g.add_argument("--vds-sat", type=float, default=1.0, help="saturation V_DS (default 1.0)")
        g.add_argument("--von", type=float, default=1.0, help="on-state V_GS for I_on (default 1.0)")
        g.add_argument("--vg-min", type=float, default=-0.3, help="lowest V_GS (default -0.3)")
        g.add_argument("--vg-step", type=float, default=0.05, help="V_GS step (default 0.05)")
        g.add_argument("--icrit", type=float, default=0.1, help="constant-current V_t criterion, uA/um (default 0.1)")
        g.add_argument("--output", action="store_true", help="also simulate the output curve for g_ds, r_o and gain")

    s = sub.add_parser("extract", help="figures of merit: V_t, SS, DIBL, I_on, I_off, g_m (and g_ds, gain)")
    add_device_args(s); fom_args(s)
    s.set_defaults(func=cmd_extract)

    s = sub.add_parser("sweep", help="figures of merit versus one device parameter")
    add_device_args(s); fom_args(s)
    s.add_argument("--param", choices=SWEEPABLE, required=True, help="parameter to sweep")
    s.add_argument("--values", required=True, help="comma-separated values, e.g. 400nm,200nm,100nm")
    s.set_defaults(func=cmd_sweep)

    s = sub.add_parser("maps", help="2D potential and electron density, surface potential at one bias")
    add_device_args(s)
    s.add_argument("--vgs", type=float, default=0.0, help="V_GS (default 0)")
    s.add_argument("--vds", type=float, default=1.0, help="V_DS (default 1.0)")
    s.set_defaults(func=cmd_maps)

    s = sub.add_parser("ade", help="ADE-style analog session: design variables, analyses, outputs with specs")
    s.add_argument("action", choices=("init", "set", "show", "run"), help="init | set NAME=VALUE ... | show | run")
    s.add_argument("assignments", nargs="*", help="for set: design variables as NAME=VALUE (e.g. L=60nm vds=0.8)")
    s.add_argument("--state", default="ade_state.yaml", help="session state file (default ade_state.yaml)")
    s.add_argument("--force", action="store_true", help="init: overwrite an existing state file")
    o = s.add_argument_group("output (run)")
    o.add_argument("--out", type=pathlib.Path, default=None, help="output folder (default sim-results/ade_<time>)")
    o.add_argument("--no-plot", action="store_true", help="skip the waveform plot")
    o.add_argument("--show", action=argparse.BooleanOptionalAction, default=None,
                   help="open the waveform plot in a window after the run (default: $PMMD_SHOW, else off)")
    o.add_argument("--log-dir", default=None, help="folder for run logs (default: $PMMD_LOG_DIR or ./logs)")
    o.add_argument("--log-level", choices=("INFO", "DEBUG"), default="INFO")
    s.set_defaults(func=cmd_ade)

    s = sub.add_parser("mueff", help="effective mobility versus effective field (linear region)")
    add_device_args(s)
    s.add_argument("--vgs", type=voltages, default=voltages("0.5:1.5:0.1"), help="V_GS values (default 0.5:1.5:0.1)")
    s.add_argument("--vds", type=float, default=0.02, help="small V_DS for the linear region (default 0.02)")
    s.set_defaults(func=cmd_mueff)

    s = sub.add_parser("profile", help="along the channel: band edge, charge, velocity, field; injection velocity")
    add_device_args(s)
    s.add_argument("--vgs", type=float, default=1.0, help="V_GS (default 1.0)")
    s.add_argument("--vds", type=voltages, default=voltages("0.05,0.5,1.0"),
                   help="V_DS values (default 0.05,0.5,1.0)")
    s.set_defaults(func=cmd_profile)
    return p


VALUE_OPTIONS = {"--vgs", "--vds", "--values", "--vg-min", "--von", "--vds-lin", "--vds-sat", "--vbs"}


def _join_negative_values(argv: list[str]) -> list[str]:
    """Let option values start with '-' (e.g. --vgs -0.2:1.2:0.05) by rewriting them as --vgs=-0.2:1.2:0.05.

    argparse only accepts a leading '-' when the value is a plain number; ranges and lists
    such as '-0.2:1.2:0.05' or '-0.5,0,0.5' would otherwise be taken for an option.
    """
    out, i = [], 0
    while i < len(argv):
        tok = argv[i]
        nxt = argv[i + 1] if i + 1 < len(argv) else ""
        if tok in VALUE_OPTIONS and re.match(r"-\.?\d", nxt):
            out.append(f"{tok}={nxt}")
            i += 2
        else:
            out.append(tok)
            i += 1
    return out


def main(argv: list[str] | None = None) -> int:
    from . import logs
    argv = sys.argv[1:] if argv is None else list(argv)
    args = build_parser().parse_args(_join_negative_values(argv))
    RUN.clear()
    SHOW.clear()
    ARGV[:] = argv
    from .plotting import show as display
    if getattr(args, "no_plot", True) is False and display.wanted(args.show):
        SHOW["backend"], SHOW["reason"] = display.pick_backend()
    elif getattr(args, "show", None) and getattr(args, "no_plot", False):
        build_parser().error("--show cannot be used with --no-plot")
    status, rc = "ok", 0
    try:
        rc = args.func(args)
    except ValueError as exc:
        print(f"pmmd-sim: error: {exc}", file=sys.stderr)
        logs.event(LOG, logging.ERROR, "error", type=type(exc).__name__, message=str(exc))
        status, rc = f"error: {exc}", 2
    except BrokenPipeError:              # output piped into e.g. `head`, which closed early
        import os
        os.dup2(os.open(os.devnull, os.O_WRONLY), sys.stdout.fileno())
    except BaseException as exc:
        LOG.exception("crash")
        status, rc = f"crash: {type(exc).__name__}", 1
        raise
    finally:
        if RUN:
            if SHOW:
                logs.event(LOG, logging.INFO, "display", backend=SHOW["backend"] or "none",
                           **({"reason": SHOW["reason"]} if SHOW["reason"] else {}))
            logs.finish(status, rc)
            if rc == 0:
                say(f"log:     {RUN['log']}")
    if SHOW and rc == 0 and RUN.get("out"):
        if not SHOW["backend"]:
            say(f"plots:   {SHOW['reason']}")
        display.show(sorted(pathlib.Path(RUN["out"]).glob("*.png")), SHOW["backend"], say)
    return rc


if __name__ == "__main__":
    sys.exit(main())
