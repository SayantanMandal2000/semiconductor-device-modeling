"""``pmmd quantum``: every characteristic and specification of one MOSFET with and without the
quantum correction (and, with --poly-doping, with poly depletion on top), side by side.

Each variant gets its own folder with the files of a ``pmmd design`` run, plus the carriers
against depth, the channel profile and the gate C-V; quantum_compare.csv has the full table.
"""
from __future__ import annotations

import contextlib
import copy
import io
import multiprocessing
import os
import time

import numpy as np

# (key, label, unit, decimals or None for 4 significant digits, "abs" | "pct": how the change is given)
SPECS = [
    ("DC", None),
    ("vt_lin", "V_t (linear)", "V", 3, "mV"),
    ("vt_sat", "V_t (saturation)", "V", 3, "mV"),
    ("ss_lin", "SS (linear)", "mV/dec", 1, "abs"),
    ("ss_sat", "SS (saturation)", "mV/dec", 1, "abs"),
    ("dibl", "DIBL", "mV/V", 1, "abs"),
    ("i_on", "I_on", "uA/um", None, "pct"),
    ("i_off", "I_off", "uA/um", None, "pct"),
    ("on_off", "I_on / I_off", "", None, "ratio"),
    ("Analog", None),
    ("gm_max", "g_m,max", "uS/um", None, "pct"),
    ("gm_id_max", "g_m/I_D max", "1/V", 2, "pct"),
    ("gds_sat", "g_ds", "uS/um", None, "pct"),
    ("intrinsic_gain", "gain g_m/g_ds", "V/V", 2, "pct"),
    ("gmb", "g_mb (body)", "uS/um", None, "pct"),
    ("Capacitance and speed", None),
    ("cgg", "C_gg", "fF/um", None, "pct"),
    ("cgs", "C_gs", "fF/um", None, "pct"),
    ("cgd", "C_gd", "fF/um", None, "pct"),
    ("ft_on", "f_T at V_on", "GHz", None, "pct"),
    ("ft_max", "f_T,max", "GHz", None, "pct"),
    ("Channel at V_on, linear", None),
    ("n_inv", "inversion density", "cm^-2", None, "pct"),
    ("yc", "charge depth (centroid)", "nm", 2, "abs"),
    ("e_eff", "effective field", "MV/cm", 3, "pct"),
    ("mu_eff", "effective mobility", "cm^2/Vs", 1, "pct"),
    ("v_mid", "velocity, mid-channel (sat)", "cm/s", None, "pct"),
    ("Leakage", None),
    ("jg_on", "J_G at V_on, mid-channel", "A/cm^2", None, "ratio"),
    ("ig_on", "I_G at V_on (linear)", "uA/um", None, "ratio"),
    ("ig_off", "I_G off", "uA/um", None, "ratio"),
    ("igidl_off", "GIDL off", "uA/um", None, "ratio"),
    ("isrh_off", "SRH off", "uA/um", None, "ratio"),
    ("ioff_total", "I_off with leakage", "uA/um", None, "pct"),
    ("Gate C-V (1D)", None),
    ("v_fb", "V_FB", "V", 3, "mV"),
    ("cet", "CET (accumulation)", "nm", 3, "abs"),
    ("tinv", "T_inv (inversion)", "nm", 3, "abs"),
]


def variants(a) -> list[tuple[str, str, object]]:
    """[(label, folder, args)]: classical, quantum, and quantum + poly when --poly-doping is given."""
    def v(quantum, poly):
        b = copy.copy(a)
        b.quantum, b.poly_doping, b.output = quantum, poly, True
        return b
    out = [("classical", "classical", v(False, None)), ("quantum", "quantum", v(True, None))]
    if a.poly_doping:
        out.append((f"quantum + poly {a.poly_doping:.3g}", "quantum_poly", v(True, a.poly_doping)))
    return out


def _job(x):
    k, b, folder = x
    return k, run_variant(b, folder)


def run_variant(b, folder) -> dict:
    """All simulations of one variant; writes its CSV files and returns the numbers and curves."""
    from . import cli
    from .extract import output_conductance
    text = io.StringIO()                                    # two variants run at once: keep the console readable
    t0 = time.perf_counter()
    with contextlib.redirect_stdout(text):
        folder.mkdir(parents=True, exist_ok=True)
        res, data = cli.figures_of_merit(b)
        cli.write_csv(folder / "figures_of_merit.csv", ["quantity", "value", "unit"],
                      [(k, res[k] * s, unit) for k, _, unit, _, s in cli.FOM_ROWS if k in res])
        cli.write_csv(folder / "idvg.csv",
                      ["VGS_V"] + [f"ID_uA_per_um_VDS_{v:g}V" for v in (b.vds_lin, b.vds_sat)],
                      zip(data["vgs"], data["lin"], data["sat"], strict=True))
        cli.write_csv(folder / "small_signal.csv",
                      *cli.small_signal_table(data["vgs"], data["sat"], data["qg_sat"], b.vds_sat))
        vds = cli.voltages(f"0:{b.vds_sat}:{b.vds_step}")
        # the curve at V_on is already there (every 0.05 V, for g_ds)
        have = np.concatenate([[0.0], data["vds"]]), np.concatenate([[0.0], data["out"]])
        reuse = np.all(np.min(np.abs(vds[:, None] - have[0][None, :]), axis=1) < 1e-9)
        curves = [np.interp(vds, *have) if reuse and abs(vg - b.von) < 1e-9 else cli.output(b, vds, vg)
                  for vg in b.vgs_out]
        for name, unit, cols in (("idvd", "ID_uA_per_um", curves),
                                 ("gds", "gds_uS_per_um", [output_conductance(vds, c) for c in curves])):
            cli.write_csv(folder / f"{name}.csv", ["VDS_V"] + [f"{unit}_VGS_{vg:g}V" for vg in b.vgs_out],
                          zip(vds, *cols, strict=True))
        spec = {k: v * (1e3 if k in ("ss_lin", "ss_sat", "dibl") else 1.0) for k, v in res.items()
                if isinstance(v, float)}
        out = dict(spec=spec, warning=res.get("warning"), vgs=data["vgs"], lin=data["lin"], sat=data["sat"])
        if data["ig_sat"]:
            out.update(ig_lin=data["ig_lin"], ig_sat=data["ig_sat"])
            for v, i, q in ((b.vds_lin, data["lin"], data["ig_lin"]), (b.vds_sat, data["sat"], data["ig_sat"])):
                cli.write_gate_current(folder, f"gate_current_VDS_{v:g}V.csv", data["vgs"], i, q)
        channel(b, folder, out)
        gate_cv(b, folder, out)
    out["log"], out["time"] = text.getvalue(), time.perf_counter() - t0
    return out


def channel(b, folder, out) -> None:
    """Linear region: carriers and band against depth at mid-channel, mobility. Saturation:
    small-signal matrix and the profile along the channel."""
    from . import ac, cli
    dev = cli.make_device(b)
    cli.solve_point(dev, b.von, b.vds_lin)
    i = int(np.argmin(np.abs(dev.x - 0.5 * (dev.xs + dev.xd))))
    y, n = dev.y[dev.j0:], dev.n[i, dev.j0:]
    weight = dev.vol[i, dev.j0:] / dev.wx[i]
    m = dev.effective_mobility()
    spec = out["spec"]
    spec.update(n_inv=float(np.sum(n * weight)), yc=float(np.sum(n * y * weight) / np.sum(n * weight)) * 1e7,
                e_eff=m["e_eff"] / 1e6, mu_eff=m["mu_eff"])
    out.update(y=y * 1e7, n=n, ec=dev.eg / 2 - dev.psi[i, dev.j0:])
    cli.write_csv(folder / "depth.csv", ["depth_nm", "carriers_cm3", "band_edge_eV"],
                  zip(out["y"], n, out["ec"], strict=True))
    for v in np.arange(b.vds_lin + 0.25, b.vds_sat, 0.25):
        cli.solve_point(dev, b.von, float(v))
    cli.solve_point(dev, b.von, b.vds_sat)
    p = dev.channel_profile()
    ss = ac.in_units(dev.small_signal())
    spec.update({k: ss[k] for k in ("cgg", "cgs", "cgd", "gmb")}, v_mid=float(p["v"][i]))
    out.update(x=(dev.x - dev.xs) * 1e7, L=dev.L * 1e7, N=p["N"], v=p["v"])
    cli.write_csv(folder / "channel.csv", ["x_from_source_nm", "N_cm2", "v_cm_per_s"],
                  zip(out["x"], p["N"], p["v"], strict=True))


def gate_cv(b, folder, out) -> None:
    """The 1D C-V of the same gate stack, V_FB -/+ 1 V beyond flat band and threshold."""
    from . import cli, cv
    from .solvers import MOS2D
    pn, pt = cli.poly_gate(b)
    cap = cv.MOSCap.from_device(MOS2D(**cli.device_kwargs(b), hc=cli.GRIDS[b.grid]),
                                poly_n=pn, poly_type=pt, quantum=b.quantum)
    vfb, vt = cap.v_fb(), cap.v_t()
    s = 1.0 if vt > vfb else -1.0
    r = cap.sweep(np.linspace(vfb - s, vt + s, 121))
    out["spec"].update(v_fb=vfb, cet=cap.cet() * 1e7, tinv=cap.tinv(vt) * 1e7)
    out.update(cv_v=s * r["vg"], cv_c=r["c_qs"] / cap.cox)     # source-referenced for a p-MOSFET
    cli.write_csv(folder / "gate_cv.csv", ["VG_V", "C_QS_over_Cox", "C_HF_over_Cox"],
                  zip(r["vg"], r["c_qs"] / cap.cox, r["c_hf"] / cap.cox, strict=True))


# ------------------------------------------------------------------ table
def fmt(v, dec) -> str:
    if v is None or not np.isfinite(v):
        return "nan"
    return f"{v:.4g}" if dec is None else f"{v:.{dec}f}"


def change(ref, v, kind, dec) -> str:
    if ref is None or v is None or not (np.isfinite(ref) and np.isfinite(v)):
        return "nan"
    if kind == "mV":
        return f"{1e3 * (v - ref) + 0.0:+.0f} mV"
    if kind == "abs":
        return f"{v - ref:+.{dec}f}"
    if kind == "ratio" or (kind == "pct" and ref and v / ref > 3):
        return f"x {v / ref:.3g}"
    return f"{100 * (v / ref - 1):+.1f} %" if ref else "-"


def spec_rows(runs):
    """(rows of the printed table, rows of the CSV) from [(label, result)]; the first is the reference."""
    ref = runs[0][1]["spec"]
    shown, raw = [], []
    for k, item in enumerate(SPECS):
        if item[1] is None:
            keys = [q[0] for q in SPECS[k + 1:next((j for j in range(k + 1, len(SPECS)) if SPECS[j][1] is None),
                                                   len(SPECS))]]
            if not any(q in ref for q in keys):                         # an empty section (no leakage option)
                continue
            shown.append([f"-- {item[0]}"] + [""] * (2 * len(runs)))
            continue
        key, label, unit, dec, kind = item
        vals = [r["spec"].get(key) for _, r in runs]
        if vals[0] is None:
            continue
        shown.append([label, unit, fmt(vals[0], dec)] + [c for v in vals[1:]
                                                        for c in (fmt(v, dec), change(ref[key], v, kind, dec))])
        raw.append([label, unit, *vals] + [v - vals[0] for v in vals[1:]])
    return shown, raw


# ------------------------------------------------------------------ figure
def channel_figure(runs, title: str, von: float, vlin: float, vsat: float):
    from .cli import figure
    plt, ieee = figure()
    fig, axs = plt.subplots(2, 3, figsize=ieee.figsize(2, 0.62))
    ax = axs.ravel()
    ref = runs[0][1]
    for k, (label, r) in enumerate(runs):
        kw = dict(color=f"C{k}", ls=("-", "--", "-.")[k], label=label)
        ax[0].plot(r["y"], r["n"] / 1e19, **kw)
        ax[1].plot(r["y"], r["ec"], **kw)
        ax[2].plot(r["cv_v"], r["cv_c"], **kw)
        m = (r["x"] >= -10) & (r["x"] <= r["L"] + 10)
        ax[3].semilogy(r["x"][m], r["N"][m], **kw)
        ax[4].semilogy(r["x"][m], r["v"][m], **kw)
        if k:
            lo, hi = max(ref["vgs"][0], r["vgs"][0]), min(ref["vgs"][-1], r["vgs"][-1])
            vg = ref["vgs"][(ref["vgs"] >= lo) & (ref["vgs"] <= hi)]
            for y, ls, v in (("lin", "-", vlin), ("sat", "--", vsat)):
                a_, b_ = (np.interp(vg, q["vgs"], np.log(np.maximum(q[y], 1e-30))) for q in (ref, r))
                on = np.exp(a_) > 1e-6
                ax[5].plot(vg[on], 100 * (np.exp(b_ - a_)[on] - 1), color=f"C{k}", ls=ls,
                           label=f"{label}, {v:g} V")
    top = max(r["n"].max() for _, r in runs[1:]) / 1e19
    ax[0].set_xlim(0, 6); ax[0].set_ylim(0, 3 * top)
    ax[1].set_xlim(0, 15)
    ax[5].axhline(0, color="0.6", lw=0.5)
    txt = [("(a) carriers at mid-channel", "depth below the oxide (nm)", "n (10$^{19}$ cm$^{-3}$)"),
           ("(b) band edge at mid-channel", "depth below the oxide (nm)", "$E$ - $E_{F,s}$ (eV)"),
           ("(c) gate C-V, quasi-static (1D)", "$V_{GS}$ (V)", "$C/C_{ox}$"),
           ("(d) carriers along the channel", "x from the source (nm)", "$N$ (cm$^{-2}$)"),
           ("(e) average velocity", "x from the source (nm)", "$v$ (cm/s)"),
           ("(f) change of $I_D$ against classical", "$V_{GS}$ (V)", "change (%)")]
    for q, (t, xl, yl) in zip(ax, txt, strict=True):
        q.set_title(t, fontsize=6)
        q.set_xlabel(xl, fontsize=5); q.set_ylabel(yl, fontsize=5)
        q.tick_params(labelsize=4.5)
    ax[0].legend(fontsize=4); ax[5].legend(fontsize=4, title="$V_{DS}$", title_fontsize=4)
    fig.suptitle(f"{title}\n(a), (b): $V_{{GS}}$ = {von:g} V, $V_{{DS}}$ = {vlin:g} V;  "
                 f"(d), (e): $V_{{DS}}$ = {vsat:g} V", fontsize=6)
    fig.tight_layout()
    return fig


def leakage_figure(runs, title: str, vlin: float, vsat: float):
    """Gate leakage of every variant (--gate-leakage): J_G at mid-channel, and I_G against I_D."""
    from .cli import figure
    plt, ieee = figure()
    fig, ax = plt.subplots(1, 2, figsize=ieee.figsize(2, 0.42))
    for k, (label, r) in enumerate(runs):
        c = f"C{k}"
        ax[0].semilogy(r["vgs"], np.abs([q["j_mid"] for q in r["ig_lin"]]), color=c, ls=("-", "--", "-.")[k],
                       label=label)
        ax[1].semilogy(r["vgs"], np.abs(r["sat"]), color=c, ls="-", label=f"$I_D$, {label}")
        ax[1].semilogy(r["vgs"], np.abs([q["ig"] for q in r["ig_sat"]]), color=c, ls=":", label=f"$|I_G|$, {label}")
    ax[0].set_title(f"(a) mid-channel, $V_{{DS}}$ = {vlin:g} V", fontsize=6)
    ax[1].set_title(f"(b) against $I_D$, $V_{{DS}}$ = {vsat:g} V", fontsize=6)
    ax[0].set_ylabel("$|J_G|$ (A/cm$^2$)"); ax[1].set_ylabel(r"current ($\mu$A/$\mu$m)")
    for q in ax:
        q.set_xlabel("$V_{GS}$ (V)"); q.legend(fontsize=5)
    fig.suptitle(f"gate leakage  |  {title}", fontsize=7)
    fig.tight_layout()
    return fig


def cmd_quantum(a) -> int:
    from . import cli
    if a.quantum:
        cli.say("  note: --quantum is not needed here, both cases are always run")
    cli.poly_gate(a)                                        # a metal gate with --poly-doping: stop first
    todo = variants(a)
    d = cli.out_dir(a, "quantum"); cli.start_log(d, "quantum", a, doping=False)
    cli.write_doping(d, a, show=False)                      # saved, not opened by --show
    base = copy.copy(a); base.quantum, base.poly_doping = False, None
    cli.say(f"with and without quantum confinement  |  {cli.describe(base)}")
    jobs = min(a.jobs or os.cpu_count() or 1, len(todo))
    par = jobs > 1 and "fork" in multiprocessing.get_all_start_methods()
    cli.say(f"  {len(todo)} variants: {', '.join(t[0] for t in todo)}"
            + (f" ({jobs} at a time)" if par else "") + "; this takes several minutes ...")
    t0 = time.perf_counter()
    args = [(k, b, d / f) for k, (_, f, b) in enumerate(todo)]
    res = {}
    with (multiprocessing.get_context("fork").Pool(jobs) if par else contextlib.nullcontext()) as pool:
        for k, r in (pool.imap_unordered(_job, args) if par else map(_job, args)):
            res[k] = r
            cli.say(f"  {todo[k][0]}: done in {r['time']:.0f} s")
    runs = [(t[0], res[k]) for k, t in enumerate(todo)]
    for (label, r), (_, f, _) in zip(runs, todo, strict=True):
        (d / f / "console.txt").write_text(r["log"], encoding="utf-8")
        bad = [ln.strip() for ln in r["log"].splitlines() if "not converged" in ln]
        if bad:
            cli.say(f"  warning ({label}): {len(bad)} point(s) not converged, see {f}/console.txt")
        if r["warning"]:
            cli.say(f"  warning ({label}): {r['warning']}")
    shown, raw = spec_rows(runs)
    names = [n for n, _ in runs]
    cli.write_csv(d / "quantum_compare.csv", ["quantity", "unit", *names] + [f"change_{n}" for n in names[1:]], raw)
    hdr = ["quantity", "unit", names[0]] + [c for n in names[1:] for c in (n, "change")]
    cli.say(); cli.say(cli.table(hdr, shown, ["{}"] * len(hdr)))
    cli.say(f"  V_on = {a.von:g} V, V_DS = {a.vds_lin:g} V (linear) and {a.vds_sat:g} V (saturation); V_t at "
            f"I_D = {a.icrit:g} uA/um; same mobility model in every variant")
    cli.say(f"\n  ({time.perf_counter() - t0:.0f} s)")
    if not a.no_plot:
        from .design_plots import design_figure
        title = cli.describe(base).split(", mu0")[0]
        plt = cli.figure()[0]
        figs = [
                ("characteristics.png", design_figure(d, [(d / f, n, f"C{k}") for k, (n, f, _) in enumerate(todo)],
                                                      f"with and without quantum  |  {title}")),
                ("channel.png", channel_figure(runs, title, a.von, a.vds_lin, a.vds_sat))]
        if a.gate_leakage:
            figs.append(("gate_leakage.png", leakage_figure(runs, title, a.vds_lin, a.vds_sat)))
        for name, fig in figs:
            cli.save_fig(fig, d / name)
            if not cli.SHOW.get("backend"):
                plt.close(fig)
    cli.say(f"results: {d}")
    return 0
