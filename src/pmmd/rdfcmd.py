"""``pmmd rdf``: the spread of V_t, I_on and I_off from random dopants, which dopants matter, and the scaling with
the gate area."""
from __future__ import annotations

import contextlib
import copy
import multiprocessing
import os
import time

import numpy as np

from .leakcmd import FLOOR, subthreshold


def find_vt(a, vt: float, vd: float):
    """The device solved at V_GS = V_t (I_D = I_crit), searched from the start value vt: (device, sensitivity, V_t,
    linearized device)."""
    from . import cli
    from .rdf import Linearized
    d = cli.make_device(a)
    for v in np.linspace(0.05, vd, max(1, int(np.ceil(vd / 0.25)))):         # ramp the drain near V_t
        cli.solve_point(d, float(vt), float(v))
    for _ in range(20):
        i_t = cli.solve_point(d, float(vt), vd)
        lin = Linearized(d)
        q = lin.sensitivity()
        step = np.log(a.icrit / i_t) * q["i"] / q["gm"]
        if abs(step) < 1e-4:
            return d, q, float(vt), lin
        vt += float(np.clip(step, -0.1, 0.1))
    raise ValueError(f"L = {a.L * 1e7:g} nm, V_DS = {vd:g} V: no V_GS found where I_D = I_crit = {a.icrit:g} "
                     "uA/um (the device may not turn off)")


def _curve(a, vd, width):
    """One I_D-V_GS curve with d(ln I_D)/d(atom) of every silicon cell at every V_GS, and the V_t point."""
    from . import cli
    from .extract import _vt_or_nan
    from .rdf import Linearized, vt_shift
    d = cli.make_device(a)
    i, s, ok = [], [], []
    for v in a.vgs:
        i.append(cli.solve_point(d, v, vd))
        ok.append(i[-1] > FLOOR and d.converged)
        s.append(None)
        if ok[-1]:
            q = Linearized(d).sensitivity()
            s[-1] = q["donor"] / width / q["i"]
    i, ok = np.array(i), np.array(ok)
    if not ok.any():
        raise ValueError(f"rdf: every current at V_DS = {vd:g} V is below {FLOOR:g} uA/um; raise --vgs")
    good = a.vgs[ok]
    vt = _vt_or_nan(good, i[ok], a.icrit) if ok.sum() > 1 else float("nan")
    if not np.isfinite(vt):                                  # outside the sweep: search on from its nearer end
        vt = good[0] if i[ok][0] > a.icrit else good[-1]
    d, q, vt, _ = find_vt(a, float(vt), vd)
    shift = vt_shift(q, width)
    for m in np.flatnonzero(~ok):                            # below the floor: the same shift along V_GS
        s[m] = -shift * q["gm"] / q["i"]
    return dict(d=d, i=subthreshold(a.vgs, i), s=np.array(s), vt=float(vt), shift=shift, sens=q,
                ss=float(np.log(10) * q["i"] / q["gm"]))


def _direct(a, r, width, atoms):
    """V_t shifts of random devices solved in full at the nominal V_t."""
    d = r["d"]
    net, psi, phin, i0 = d.net.copy(), d.psi.copy(), d.phin.copy(), d.drain_current()
    vol = d.vol[:, d.j0:] * width
    inner = np.zeros(vol.shape, bool)
    inner[1:-1, :-1] = True                                  # contacts keep their doping
    out = []
    for n in atoms:
        d.net = net.copy()
        d.net[:, d.j0:] += np.where(inner & (vol > 0), n / np.where(vol > 0, vol, 1.0), 0.0)
        d._recent, d.psi, d.phin = [], psi.copy(), phin.copy()
        d.solve_dd(d.VG, d.VDS)
        out.append(-np.log(d.drain_current() / i0) * r["sens"]["i"] / r["sens"]["gm"] if d.converged else np.nan)
    d.net, d.psi, d.phin = net, psi, phin
    return np.array(out)


def _job(job):
    from .rdf import closed_form, counts, draw, sigma_vt
    a, n = job
    t0 = time.perf_counter()
    w = a.W or a.L
    c = {k: _curve(a, vd, w) for k, vd in (("lin", a.vds_lin), ("sat", a.vds_sat))}
    out = dict(L=a.L, W=w, time=0.0)
    for k, r in c.items():
        q = sigma_vt(r["sens"], r["d"], w)
        out[k] = dict(vt=r["vt"], ss=r["ss"], i=r["i"], shift=r["shift"], **q)
    d = c["sat"]["d"]
    out["form"], out["fit"] = closed_form(d, w)
    out["l_met"] = d.metallurgical_length()
    nd, na = counts(d, w)
    out["x"], out["y"] = (d.x - d.xs) * 1e7, (d.y[d.j0:] - d.y[d.j0]) * 1e7
    chan = (d.x > d.xs) & (d.x < d.xd)
    phi_f = d.vt * np.log(max(float(d.na[:, d.j0:][chan].max()), 10 * d.ni) / d.ni)
    from .constants import EPS_SI, Q
    wd = np.sqrt(4 * EPS_SI * phi_f / (Q * float(np.median(d.na[:, d.j0:][chan]))))
    out["atoms"] = float(na[chan][:, out["y"] <= wd * 1e7].sum())
    var = {k: (r["s"] ** 2 * (nd + na)).sum(axis=(1, 2)) for k, r in c.items()}      # of ln I_D, every V_GS
    out["sigma_ln"] = {k: np.sqrt(v) for k, v in var.items()}
    if n:
        atoms = draw(d, w, n, a.seed)
        out["curves"] = {k: r["i"] * np.exp(np.tensordot(atoms, r["s"], axes=([1, 2], [1, 2]))) for k, r in c.items()}
        out["dvt"] = {k: (atoms * r["shift"]).sum(axis=(1, 2)) for k, r in c.items()}
        if a.direct:
            out["direct"] = _direct(a, c["sat"], w, atoms[: a.direct])
    out["time"] = time.perf_counter() - t0
    return out


def cmd_rdf(a) -> int:
    from . import cli
    a.vgs = np.unique(a.vgs)
    if len(a.vgs) < 4:
        raise ValueError("rdf: --vgs needs at least 4 values")
    if a.samples < 2 or a.direct < 0 or a.direct > a.samples:
        raise ValueError("rdf: -n must be at least 2, and --direct between 0 and -n")
    if not 0 < a.vds_lin < a.vds_sat:
        raise ValueError("rdf: --vds-lin must be above 0 and below --vds-sat")
    cli.make_device(a)                                       # options valid? before the simulation
    d = cli.out_dir(a, "rdf"); cli.start_log(d, "rdf", a, doping=False)
    cli.write_doping(d, a, show=False)
    desc = cli.describe(a)
    cli.say(f"random dopant fluctuation  |  {desc}")
    todo = [(a, a.samples)]
    for length in a.lengths or []:
        if abs(length - a.L) > 1e-10:
            b = copy.copy(a)
            b.L = length
            todo.append((b, 0))
    jobs = min(a.jobs or os.cpu_count() or 1, len(todo))
    par = jobs > 1 and "fork" in multiprocessing.get_all_start_methods()
    with (multiprocessing.get_context("fork").Pool(jobs) if par else contextlib.nullcontext()) as pool:
        res = []
        for r in (pool.imap(_job, todo) if par else map(_job, todo)):
            res.append(r)
            cli.say(f"  L = {r['L'] * 1e7:g} nm, W = {r['W'] * 1e7:g} nm: done in {r['time']:.0f} s")
    r = res[0]
    off = int(np.argmin(np.abs(a.vgs)))
    dec = {k: r["sigma_ln"][k] / np.log(10) for k in ("lin", "sat")}
    rows = [["dopants under the gate, depletion layer (mean)", f"{r['atoms']:.0f}", ""],
            ["sigma V_t,lin", f"{1e3 * r['lin']['sigma']:.2f}", "mV"],
            ["sigma V_t,sat", f"{1e3 * r['sat']['sigma']:.2f}", "mV"],
            ["A_VT = sigma sqrt(W L), one device (sat)", f"{1e3 * r['sat']['sigma'] * _um(r):.3g}", "mV um"],
            ["A_VT of a matched pair (x sqrt 2)", f"{1e3 * np.sqrt(2) * r['sat']['sigma'] * _um(r):.3g}", "mV um"]]
    if abs(a.vgs[off]) < 1e-9:
        rows.append(["I_off spread, 1 sigma", f"x/÷ {10 ** dec['sat'][off]:.2f}", ""])
    rows += [[f"I_D spread at V_GS = {a.vgs[-1]:g} V, 1 sigma", f"{100 * r['sigma_ln']['sat'][-1]:.2f}", "%"],
             ["half of the V_t variance comes from above", f"{r['sat']['y_half'] * 1e7:.1f}", "nm"],
             ["share of the source/drain-type dopants", f"{100 * (1 - r['sat']['body_share']):.1f}", "%"],
             ["long uniform channel, q/C_ox sqrt(N W_d / 3 W L)", f"{1e3 * r['form']:.2f}", "mV"],
             ["fit to 3D simulations (Asenov 1998)", f"{1e3 * r['fit']:.2f}", "mV"]]
    if "direct" in r:
        g = np.isfinite(r["direct"])
        lin = r["dvt"]["sat"][: a.direct]
        rows.append([f"{int(g.sum())} devices solved in full: sigma V_t,sat", f"{1e3 * r['direct'][g].std(ddof=1):.2f}",
                     "mV"])
        rows.append(["the same devices, linear", f"{1e3 * lin[g].std(ddof=1):.2f}", "mV"])
        cli.write_csv(d / "rdf_direct.csv", ["sample", "dVt_full_mV", "dVt_linear_mV"],
                      [[k + 1, 1e3 * x, 1e3 * y] for k, (x, y) in enumerate(zip(r["direct"], lin, strict=True))])
    hdr = ["quantity", "value", "unit"]
    cli.say(); cli.say(cli.table(hdr, rows, ["{}"] * 3))
    cli.write_csv(d / "rdf_summary.csv", hdr, rows)
    if len(res) > 1:
        rl = sorted(res, key=lambda q: -q["L"])
        hl = ["L_nm", "W_nm", "sigma_Vt_lin_mV", "sigma_Vt_sat_mV", "A_VT_mV_um", "closed_form_mV"]
        tab = [[f"{q['L'] * 1e7:g}", f"{q['W'] * 1e7:g}", f"{1e3 * q['lin']['sigma']:.2f}",
                f"{1e3 * q['sat']['sigma']:.2f}", f"{1e3 * q['sat']['sigma'] * _um(q):.3g}", f"{1e3 * q['form']:.2f}"]
               for q in rl]
        cli.write_csv(d / "rdf_lengths.csv", hl, tab)
        cli.say(); cli.say(cli.table(hl, tab, ["{}"] * len(hl)))
    cur = r["curves"]
    cli.write_csv(d / "rdf_samples.csv",
                  ["sample", "dVt_lin_mV", "dVt_sat_mV", *(f"ID_uA_per_um_VGS_{a.vgs[k]:g}V" for k in (off, -1))],
                  [[k + 1, 1e3 * r["dvt"]["lin"][k], 1e3 * r["dvt"]["sat"][k], cur["sat"][k, off], cur["sat"][k, -1]]
                   for k in range(a.samples)])
    cli.write_csv(d / "rdf_idvg.csv", ["VGS_V", "ID_lin_uA_per_um", "sigma_log10_ID_lin", "ID_sat_uA_per_um",
                                       "sigma_log10_ID_sat"],
                  [[v, r["lin"]["i"][k], dec["lin"][k], r["sat"]["i"][k], dec["sat"][k]] for k, v in enumerate(a.vgs)])
    np.savez(d / "rdf_map.npz", x_nm=r["x"], y_nm=r["y"], shift_V=r["sat"]["shift"], variance_V2=r["sat"]["var"])
    if not a.no_plot:
        cli.save_fig(_figure(a, res, desc.split(", mu0")[0]), d / "rdf.png")
    cli.say(); cli.say(f"results: {d}")
    return 0


def _um(r) -> float:
    return float(np.sqrt(r["W"] * r["L"]) * 1e4)


def _figure(a, res, title):
    from . import cli
    plt, ieee = cli.figure()
    fig, axs = plt.subplots(2, 2, figsize=ieee.figsize(2, 0.75))
    ax = axs.ravel()
    r = res[0]
    for c in r["curves"]["sat"][:100]:
        ax[0].semilogy(a.vgs, c, color="C2", ls="-", lw=0.4, alpha=0.35)
    ax[0].semilogy(a.vgs, r["sat"]["i"], color="k", ls="-", lw=1.4, label="average device")
    ax[0].plot([], [], color="C2", ls="-", lw=0.8, label=f"{min(100, a.samples)} random devices")
    ax[0].axhline(a.icrit, color="0.5", lw=0.6, ls=":")
    shift = -1e3 * r["sat"]["shift"]                                   # of one more body-type dopant
    near = r["y"] <= 50
    top = float(np.max(np.abs(shift)))
    im = ax[1].pcolormesh(r["x"], r["y"][near], shift[:, near].T, cmap="RdBu_r", shading="nearest", vmin=-top, vmax=top,
                          rasterized=True)
    ax[1].invert_yaxis()
    ax[1].plot([0, a.L * 1e7], [0, 0], color="k", lw=2.5, clip_on=False)
    fig.colorbar(im, ax=ax[1]).set_label("$V_t$ shift per atom (mV)", fontsize=6)
    dv = 1e3 * r["dvt"]["sat"]
    s = 1e3 * r["sat"]["sigma"]
    ax[2].hist(dv, bins=max(8, int(np.sqrt(len(dv)))), density=True, color="C0", alpha=0.5,
               label=f"{len(dv)} random devices")
    u = np.linspace(-4 * s, 4 * s, 200)
    ax[2].plot(u, np.exp(-u ** 2 / (2 * s ** 2)) / (s * np.sqrt(2 * np.pi)), color="k", label=f"$\\sigma$ = {s:.1f} mV")
    if "direct" in r:
        ax[2].plot(1e3 * r["direct"], np.full(len(r["direct"]), 0.02 / s), "|", color="C2", ms=6,
                   label="solved in full")
    w = np.geomspace(0.3 * r["W"], 100 * r["W"], 50)
    p = 1 / np.sqrt(w * r["L"] * 1e8)
    f = np.sqrt(r["W"] / w)
    ax[3].plot(p, s * f, color="k", label=f"pmmd, L = {r['L'] * 1e7:g} nm, any W")
    ax[3].plot(p, 1e3 * r["form"] * f, color="0.5", ls="--", label="long uniform channel")
    ax[3].plot(p, 1e3 * r["fit"] * f, color="C1", ls=":", label="fit to 3D (Asenov)")
    ax[3].plot([1 / _um(r)], [s], "o", ms=4, color="k")
    for k, q in enumerate(res[1:]):
        ax[3].plot([1 / _um(q)], [1e3 * q["sat"]["sigma"]], "s", ms=4, color=f"C{k + 2}",
                   label=f"L = {q['L'] * 1e7:g}, W = {q['W'] * 1e7:g} nm")
    ax[3].set_xlim(0, None); ax[3].set_ylim(0, None)
    vd = f"$V_{{DS}}$ = {a.vds_sat:g} V"
    for q, (t, xl, yl) in zip(ax, [
            (f"(a) random devices, W = {r['W'] * 1e7:g} nm, {vd}", "$V_{GS}$ (V)", r"$I_D$ ($\mu$A/$\mu$m)"),
            (f"(b) $V_t$ shift by one more body-type atom, {vd}", "x from the source junction (nm)", "depth (nm)"),
            (f"(c) spread of $V_t$, {vd}", r"$\Delta V_t$ (mV)", "probability (1/mV)"),
            ("(d) gate area (Pelgrom)", r"$1/\sqrt{WL}$ (1/$\mu$m)", r"$\sigma(V_t)$ (mV)")], strict=True):
        q.set_title(t, fontsize=6); q.set_xlabel(xl); q.set_ylabel(yl)
    for q in (ax[0], ax[2], ax[3]):
        q.legend(fontsize=5)
    fig.suptitle(f"random dopant fluctuation  |  {title}", fontsize=7)
    fig.tight_layout()
    return fig
