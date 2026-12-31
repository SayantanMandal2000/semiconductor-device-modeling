"""``pmmd aging``: traps by BTI and hot carriers after years of operation, the aged characteristics, V_t shift and
current loss against time, and the lifetime against the supply voltage."""
from __future__ import annotations

import contextlib
import multiprocessing
import os
import time

import numpy as np

from . import aging as ag

LOW = 0.05                  # V_DS of V_t and I_D,lin

def _ramp(d, vg, vd):
    from . import cli
    for v in np.linspace(0.05, vd, max(2, int(np.ceil(vd / 0.25)) + 1)):
        cli.solve_point(d, vg, float(v))
    return d


KINDS = (("BTI", lambda b, h: b), ("HCI", lambda b, h: h), ("both", lambda b, h: b + h))
_CTX: dict = {}             # the fresh device and its stress, inherited by the worker processes


def _aged_at(times):
    """The aged device solved in full: [t, V_t shift (mV), I_D,lin loss (%), I_on loss (%)] at every time."""
    from . import cli
    a, st, vt, q_on = (_CTX[k] for k in ("a", "st", "vt", "q_on"))
    on = _ramp(cli.make_device(a), a.vdd, a.vdd)
    ion = on.drain_current() * cli.UA_PER_UM
    dev = cli.make_device(a), cli.make_device(a), on
    v, out = vt, []
    for t in times:
        for q in dev:
            ag.apply(q, sum(st.traps(t, a.duty)), alpha=a.alpha_it)
            q._recent = []
        v, _, _ = ag.find_vt(dev[0], v, LOW, a.icrit / cli.UA_PER_UM)
        out.append([t, 1e3 * (v - vt),
                    100 * (1 - cli.solve_point(dev[1], a.vdd, LOW) / (q_on["i"] * cli.UA_PER_UM)),
                    100 * (1 - cli.solve_point(dev[2], a.vdd, a.vdd) / ion)])
    return np.array(out)


def _transfer(vd, aged):
    from . import cli
    a = _CTX["a"]
    q = cli.make_device(a)
    ag.apply(q, sum(_CTX["st"].traps(a.years * ag.YEAR, a.duty)) if aged else None, alpha=a.alpha_it)
    return np.array([cli.solve_point(q, float(u), vd) for u in a.vgs])


def _lifetimes(vs):
    """[V_DD, lifetime by BTI, HCI, both (s)] for every supply voltage of the stress; the read-out stays."""
    from . import cli
    a, l_vt, q_vt, l_on, q_on, ds = (_CTX[k] for k in ("a", "l_vt", "q_vt", "l_on", "q_on", "ds"))
    dev, tab = cli.make_device(a), []
    _ramp(dev, float(vs[0]), float(vs[0]) * ds)
    for u in vs:
        cli.solve_point(dev, float(u), float(u) * ds)
        st = ag.Stress(dev, a.bti_scale, a.hci_scale)
        row = [float(u)]
        for _, pick in KINDS:
            def traps(t, p=pick, s=st):
                return p(*s.traps(t, a.duty))
            by_vt = ag.lifetime(lambda t, n=traps: ag.linear_shift(l_vt, q_vt, n(t), a.alpha_it), 1e-3 * a.dvt_max)
            by_id = ag.lifetime(lambda t, n=traps: ag.linear_loss(l_on, q_on, n(t), a.alpha_it), 1e-2 * a.loss_max)
            row.append(min(by_vt, by_id))
        tab.append(row)
    return np.array(tab)


def _work(job):
    kind, *args = job
    return {"aged": _aged_at, "curve": _transfer, "life": _lifetimes}[kind](*args)


def _age_text(t: float) -> str:
    if t == float("inf"):
        return "> 1e6 years"
    y = t / ag.YEAR
    return f"{y:.3g} years" if y >= 1 else f"{t / 86400:.3g} days" if t > 86400 else f"{t:.3g} s"


def cmd_aging(a) -> int:
    from . import cli
    a.vgs = np.unique(a.vgs)
    if not a.vdd > 0.2 or a.vds_stress is not None and a.vds_stress < 0:
        raise ValueError("aging: --vdd must be above 0.2 V and --stress-vds not negative")
    if not (0 < a.duty <= 1 and 0 < a.loss_max < 100):
        raise ValueError("aging: --duty must be above 0 and at most 1, --loss-max between 0 and 100 %")
    if len(a.vgs) < 4:
        raise ValueError("aging: --vgs needs at least 4 values")
    if a.bti_scale < 0 or a.hci_scale < 0:
        raise ValueError("aging: --bti-scale and --hci-scale must be >= 0")
    ds = 1.0 if a.vds_stress is None else a.vds_stress / a.vdd            # drain / gate voltage of the stress
    vds_s = a.vdd * ds
    d = cli.out_dir(a, "aging"); cli.start_log(d, "aging", a, doping=False)
    cli.write_doping(d, a, show=False)
    desc = cli.describe(a)
    cli.say(f"aging by BTI and hot carriers  |  {desc}")
    cli.say(f"  stress: V_GS = {a.vdd:g} V, V_DS = {vds_s:g} V, {a.T:g} K, {100 * a.duty:g} % of {a.years:g} years")
    t0 = time.perf_counter()
    life = a.years * ag.YEAR
    # fresh device linearized at V_t and at the linear on-current: fast results for every trap profile
    f = cli.make_device(a)
    vt, l_vt, q_vt = ag.find_vt(f, 0.3, LOW, a.icrit / cli.UA_PER_UM)
    g = cli.make_device(a)
    cli.solve_point(g, a.vdd, LOW)
    l_on = ag.Linearized(g)
    q_on = l_on.sensitivity()
    sd = _ramp(cli.make_device(a), a.vdd, vds_s)
    st = ag.Stress(sd, a.bti_scale, a.hci_scale)
    kinds = KINDS
    ts = np.geomspace(100.0, life, 25)
    dvt, loss = ({k: [] for k, _ in kinds} for _ in range(2))
    for t in ts:
        b, h = st.traps(t, a.duty)
        for k, pick in kinds:
            n = pick(b, h)
            dvt[k].append(1e3 * ag.linear_shift(l_vt, q_vt, n, a.alpha_it))
            loss[k].append(100 * ag.linear_loss(l_on, q_on, n, a.alpha_it))
    x = (sd.x - sd.xs) * 1e7
    # the rest in parallel: aged device in full at four times, the curves, the lifetime against the supply voltage
    vs = np.unique(np.round(np.append(a.vdd * np.linspace(0.8, 1.6, 7), a.vdd), 4))
    _CTX.update(a=a, st=st, vt=vt, l_vt=l_vt, q_vt=q_vt, l_on=l_on, q_on=q_on, ds=ds)
    todo = [("life", vs[:4]), ("life", vs[4:]), ("aged", np.geomspace(life / 1e6, life, 4)),
            *(("curve", vd, n) for vd in (LOW, a.vdd) for n in (False, True))]
    jobs = min(a.jobs or os.cpu_count() or 1, len(todo))
    par = jobs > 1 and "fork" in multiprocessing.get_all_start_methods()
    with (multiprocessing.get_context("fork").Pool(jobs) if par else contextlib.nullcontext()) as pool:
        done = list(pool.imap(_work, todo) if par else map(_work, todo))
    tab, full = np.vstack(done[:2]), done[2]
    curves = {(vd, "aged" if n else "fresh"): c for (_, vd, n), c in zip(todo[3:], done[3:], strict=True)}
    lt = np.log(np.minimum(tab[:, 3], 1e6 * ag.YEAR))
    v_max = float(np.interp(-np.log(life), -lt, tab[:, 0], left=np.nan, right=np.nan))
    here = tab[int(np.argmin(np.abs(vs - a.vdd)))]
    b, h = st.traps(life, a.duty)
    cli.say(f"  done in {time.perf_counter() - t0:.0f} s")
    rows = [["traps by BTI, mid-channel", f"{b[len(b) // 2]:.2e}", "cm^-2"],
            ["traps by HCI, highest", f"{h.max():.2e}", f"cm^-2 at x = {x[int(np.argmax(h))]:.0f} nm"],
            ["V_t,lin fresh", f"{vt:.3f}", "V"],
            ["V_t shift: BTI / HCI / both", " / ".join(f"{dvt[k][-1]:.1f}" for k, _ in kinds), "mV"],
            ["V_t shift, aged device solved in full", f"{full[-1, 1]:.1f}", "mV"],
            [f"I_D,lin loss at V_GS = {a.vdd:g} V: BTI / HCI / both",
             " / ".join(f"{loss[k][-1]:.1f}" for k, _ in kinds), "%"],
            ["I_D,lin loss, solved in full", f"{full[-1, 2]:.1f}", "%"],
            ["I_on loss (V_DS = V_DD), solved in full", f"{full[-1, 3]:.1f}", "%"]]
    rows += [[f"lifetime ({k})", _age_text(here[1 + i]), ""] for i, (k, _) in enumerate(kinds)]
    rows.append([f"highest V_DD for {a.years:g} years", f"{v_max:.2f}" if np.isfinite(v_max) else
                 f"outside {vs[0]:g}-{vs[-1]:g}", "V"])
    hdr = ["quantity", "value", "unit"]
    cli.say(); cli.say(f"after {a.years:g} years:"); cli.say(cli.table(hdr, rows, ["{}"] * 3))
    cli.say(f"  lifetime: V_t shift of {a.dvt_max:g} mV or {a.loss_max:g} % less I_D,lin, whichever comes first")
    cli.say("  typical constants: calibrate to stress data of the process (--bti-scale, --hci-scale) before using "
            "absolute lifetimes")
    cli.write_csv(d / "aging_summary.csv", hdr, rows)
    cli.write_csv(d / "aging_time.csv", ["time_s", *(f"dVt_{k}_mV" for k, _ in kinds),
                                        *(f"IDlin_loss_{k}_pct" for k, _ in kinds)],
                  [[t, *(dvt[k][i] for k, _ in kinds), *(loss[k][i] for k, _ in kinds)] for i, t in enumerate(ts)])
    cli.write_csv(d / "aging_full.csv", ["time_s", "dVt_mV", "IDlin_loss_pct", "Ion_loss_pct"], full.tolist())
    cli.write_csv(d / "aging_traps.csv", ["x_nm", "Eox_MV_per_cm", "Fe_V_per_cm", "N_BTI_cm2", "N_HCI_cm2"],
                  [[x[i], st.e_ox[i], st.f_e[i], b[i], h[i]] for i in range(len(x)) if st.e_ox[i] > 0])
    cli.write_csv(d / "aging_idvg.csv", ["VGS_V", *(f"ID_{n}_uA_per_um_VDS_{vd:g}V" for vd, n in curves)],
                  [[u, *(c[i] for c in curves.values())] for i, u in enumerate(a.vgs)])
    cli.write_csv(d / "aging_lifetime.csv", ["VDD_V", *(f"lifetime_{k}_years" for k, _ in kinds)],
                  [[r[0], *(r[1:] / ag.YEAR)] for r in tab])
    if not a.no_plot:
        cli.save_fig(_figure(a, x, st, (b, h), curves, ts, dvt, loss, full, tab, v_max, desc.split(", mu0")[0]),
                     d / "aging.png")
    cli.say(); cli.say(f"results: {d}")
    return 0


STYLE = {"BTI": ("C1", "--"), "HCI": ("C2", "-."), "both": ("k", "-")}


def _figure(a, x, st, traps, curves, ts, dvt, loss, full, tab, v_max, title):
    from . import cli
    plt, ieee = cli.figure()
    fig, axs = plt.subplots(2, 3, figsize=ieee.figsize(2, 0.62))
    ax = axs.ravel()
    on = st.e_ox > 0
    yr = f"{a.years:g} years"
    for n, k in zip(traps, ("BTI", "HCI"), strict=True):
        ax[0].semilogy(x[on], np.maximum(n[on], 1e6), color=STYLE[k][0], ls=STYLE[k][1], label=k)
    top = max(float(np.max(n)) for n in traps)
    ax[0].set_ylim(max(top * 1e-4, 1e6), 3 * max(top, 1e7))
    lin = ax[1].twinx()
    for (vd, n), c in curves.items():
        if vd == a.vdd:
            s = dict(color="k" if n == "fresh" else "C2", ls="-" if n == "fresh" else "--")
            ax[1].semilogy(a.vgs, np.maximum(c, 1e-14), label=n, **s)
            lin.plot(a.vgs, c, lw=0.8, **s)
    ax[1].set_ylim(max(1e-6, 0.3 * min(np.min(c) for c in curves.values())), None)
    lin.tick_params(labelsize=5); lin.set_ylim(0, None)
    years = ts / ag.YEAR
    for q, data, col, lim in ((ax[2], dvt, 1, a.dvt_max), (ax[3], loss, 2, a.loss_max)):
        hi = max(max(max(v) for v in data.values()), lim)
        for k, v in data.items():
            q.loglog(years, np.maximum(v, 1e-9), color=STYLE[k][0], ls=STYLE[k][1], label=k)
        q.loglog(full[:, 0] / ag.YEAR, np.maximum(full[:, col], 1e-9), "o", ms=3, color="k", label="solved in full")
        q.axhline(lim, color="0.5", lw=0.7, ls=":")
        q.set_ylim(hi * 1e-3, 2 * hi)
    for i, k in enumerate(("BTI", "HCI", "both")):
        ax[4].semilogy(tab[:, 0], np.where(np.isfinite(tab[:, 1 + i]), tab[:, 1 + i], np.nan) / ag.YEAR,
                       color=STYLE[k][0], ls=STYLE[k][1], label=k)
    ax[4].axhline(a.years, color="0.5", lw=0.7, ls=":")
    if np.isfinite(v_max):
        ax[4].plot([v_max], [a.years], "o", ms=4, mfc="none", color="k", label=f"{yr}: {v_max:.2f} V")
    ax[5].plot(x[on], st.e_ox[on], color="C1", ls="--", label="oxide field (BTI)")
    ax[5].plot(x[on], st.f_e[on] / 1e5, color="C2", ls="-.", label=r"$F_e$ (HCI)")
    ax[5].set_ylim(0, None)
    vd = f"$V_{{DS}}$ = {a.vdd:g} V"
    xl = "x from the source junction (nm)"
    for q, (t, xx, yl) in zip(ax, [
            (f"(a) traps after {yr}", xl, "traps (cm$^{-2}$)"),
            (f"(b) fresh and aged, {vd}", "$V_{GS}$ (V)", r"$I_D$ ($\mu$A/$\mu$m)"),
            ("(c) threshold shift", "time (years)", r"$\Delta V_t$ (mV)"),
            (f"(d) loss of $I_{{D,lin}}$, $V_{{GS}}$ = {a.vdd:g} V", "time (years)", "loss (%)"),
            ("(e) lifetime", "supply voltage (V)", "lifetime (years)"),
            ("(f) what drives it", xl, "MV/cm (BTI), 0.1 MV/cm (HCI)")], strict=True):
        q.set_title(t, fontsize=6); q.set_xlabel(xx, fontsize=6); q.set_ylabel(yl, fontsize=6)
        q.tick_params(labelsize=5); q.legend(fontsize=4.5)
    fig.suptitle(f"aging, {a.vdd:g} V, {a.T:g} K  |  {title}", fontsize=7)
    fig.tight_layout()
    return fig
