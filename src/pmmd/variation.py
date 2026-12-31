"""Process variation: Monte Carlo over device parameters, statistics and sensitivities.

    pmmd variation --L 60nm --gate TiN --vary L=3%,tox=2%,Na=5%,phi_m=20mV -n 100 -j 4

Each Monte Carlo sample is a ``pmmd extract`` run of the device with the varied parameters
drawn from Gaussians (truncated at +-3 sigma, fixed seed: repeatable). Besides the samples it
runs the nominal device and, for every varied parameter, the device at +1 sigma and -1 sigma
(one parameter at a time): the half difference is that parameter's linear contribution to the
spread, and the squares give each parameter's share of the variance.

A sigma is relative (``3%``) or absolute in the parameter's unit (``L=2nm``, ``phi_m=20mV``,
``Na=5e16``). Currents are summarised on a log scale as well (sigma of log10 I in decades),
because they vary exponentially.

``--local rdf,grains,ler`` adds the local variation of a device of width W (pmmd.local): random
dopants and metal grains as a spread of phi_m (V_t follows it one to one), edge roughness as a
spread of L, each on top of the global --vary of the same parameter.
"""
from __future__ import annotations

import csv
import math
import pathlib
import re
from dataclasses import dataclass

import numpy as np

# parameter: (command-line option, kind of value)
PARAMS = {"L": ("--L", "length"), "tox": ("--tox", "length"), "eot": ("--eot", "length"),
          "xj": ("--xj", "length"), "Na": ("--Na", "number"), "phi_m": ("--phi-m", "volt"),
          "mu0": ("--mu0", "number"), "qf": ("--qf", "number"), "dit": ("--dit", "number"),
          "T": ("--T", "number")}
POSITIVE = {"L", "tox", "eot", "xj", "Na", "mu0", "T"}

# figures of merit summarised: (FOM row, label, unit, log too)
FOMS = [("vt_lin", "V_t,lin", "V", False), ("vt_sat", "V_t,sat", "V", False), ("ss_lin", "SS", "mV/dec", False),
        ("dibl", "DIBL", "mV/V", False), ("i_on", "I_on", "uA/um", True), ("i_off", "I_off", "uA/um", True)]


@dataclass
class Spec:
    name: str
    sigma: float          # relative (fraction) or absolute, in the parameter's base unit (cm, V, ...)
    relative: bool
    target: str = ""      # the parameter a local source acts on; "" = name itself

    @property
    def param(self) -> str:
        return self.target or self.name

    def text(self) -> str:
        if self.target:
            from .local import SOURCES
            s = f"{self.sigma * 1e7:.3g} nm" if self.target == "L" else f"{self.sigma * 1e3:.3g} mV"
            return f"{SOURCES[self.name]} ({self.target}) {s}"
        if self.relative:
            return f"{self.name} {self.sigma * 100:g}%"
        kind = PARAMS[self.name][1]
        if kind == "length":
            return f"{self.name} {self.sigma * 1e7:g} nm"
        if kind == "volt":
            return f"{self.name} {self.sigma * 1e3:g} mV"
        return f"{self.name} {self.sigma:g}"


def parse_vary(text: str) -> list[Spec]:
    """'L=3%,tox=2%,Na=5%,phi_m=20mV' -> [Spec, ...]; checked."""
    from .cli import length
    specs, seen = [], set()
    for item in [u.strip() for u in str(text).split(",") if u.strip()]:
        name, sep, val = item.partition("=")
        name, val = name.strip(), val.strip()
        if not sep or not val:
            raise ValueError(f"--vary item {item!r}: use PARAM=SIGMA, e.g. L=3% or phi_m=20mV")
        if name not in PARAMS:
            raise ValueError(f"--vary: cannot vary {name!r}; use {', '.join(PARAMS)}")
        if name in seen:
            raise ValueError(f"--vary: {name} given twice")
        seen.add(name)
        if val.endswith("%"):
            s, rel = float(val[:-1]) / 100, True
        else:
            kind = PARAMS[name][1]
            if kind == "length":
                s = length(val)
            elif kind == "volt":
                m = re.fullmatch(r"([-+0-9.eE]+)\s*(m?e?V)?", val)
                if not m:
                    raise ValueError(f"--vary {name}={val}: use volts, e.g. 0.02 or 20mV")
                s = float(m.group(1)) * (1e-3 if (m.group(2) or "").startswith("m") else 1.0)
            else:
                s = float(val)
            rel = False
        if not s > 0:
            raise ValueError(f"--vary {name}: sigma must be > 0")
        specs.append(Spec(name, s, rel))
    if not specs:
        raise ValueError("--vary needs at least one parameter, e.g. --vary L=3%,Na=5%")
    if {"tox", "eot"} <= seen:
        raise ValueError("--vary: give tox or eot, not both (they set the same oxide)")
    return specs


def sigma_abs(spec: Spec, base: float) -> float:
    return spec.sigma * abs(base) if spec.relative else spec.sigma


def check(specs, base: dict) -> None:
    """A positive parameter must stay positive over +-3 sigma."""
    for sp in specs:
        b = base[sp.param]
        if b is None:
            raise ValueError(f"--vary {sp.name}: the device has no {sp.name} to vary")
        if sp.relative and b == 0:
            raise ValueError(f"--vary {sp.name}: a relative sigma needs a nonzero nominal value (it is 0); "
                             "give an absolute sigma")
        if sp.param in POSITIVE and b - 3 * sigma_abs(sp, b) <= 0:
            raise ValueError(f"--vary {sp.text()}: 3 sigma reaches zero or below; use a smaller sigma")


def draw(specs, base: dict, n: int, seed: int) -> list[dict]:
    """n samples {param: value}: Gaussian, truncated at +-3 sigma (redrawn), repeatable with seed."""
    rng = np.random.default_rng(seed)
    z = rng.standard_normal((n, len(specs)))
    bad = np.abs(z) > 3
    while bad.any():
        z[bad] = rng.standard_normal(int(bad.sum()))
        bad = np.abs(z) > 3
    return [{sp.name: base[sp.param] + z[i, k] * sigma_abs(sp, base[sp.param]) for k, sp in enumerate(specs)}
            for i in range(n)]


def combine(specs, base: dict, values: dict) -> dict:
    """{parameter: value} of one sample: the deviations of all sources of a parameter added."""
    out = {}
    for sp in specs:
        if sp.name in values:
            out[sp.param] = out.get(sp.param, base[sp.param]) + values[sp.name] - base[sp.param]
    return out


def split_variance(specs, sens, label: str) -> tuple[float, float]:
    """(global, local) linear sigma of one figure of merit from the sensitivity rows."""
    d = {r[2]: r[3] for r in sens if r[0] == label}
    parts = [math.sqrt(sum(d[sp.text()] ** 2 for sp in specs if bool(sp.target) is loc)) for loc in (False, True)]
    return parts[0], parts[1]


def overrides(values: dict) -> list[str]:
    """Command-line options that set the varied parameters (appended: the last one wins)."""
    out = []
    for name, v in values.items():
        opt, kind = PARAMS[name]
        if kind == "length":
            out.append(f"{opt}={v * 1e7:.8g}nm")
        else:
            out.append(f"{opt}={v:.10g}")
    return out


def strip_options(argv: list[str], parser, own: set[str], drop_gate: bool) -> list[str]:
    """argv of the variation command without its own options (and without --gate when phi_m is
    varied, as the sample sets --phi-m), ready to be passed to extract."""
    takes = {}
    for act in parser._actions:                                  # which options take a value
        for s in act.option_strings:
            takes[s] = "?" if act.nargs == "?" else act.nargs != 0
    drop = set(own) | ({"--gate"} if drop_gate else set())
    out, k = [], 0
    while k < len(argv):
        tok = argv[k]
        key = tok.split("=", 1)[0]
        if key in drop:
            t = takes.get(key, False)
            if t == "?":                                         # an optional value: there unless an option follows
                t = k + 1 < len(argv) and not argv[k + 1].startswith("-")
            k += 1 if ("=" in tok or not t) else 2
            continue
        out.append(tok)
        k += 1
    return out


# ------------------------------------------------------------------ reading and statistics
def read_fom(run_dir: pathlib.Path) -> dict[str, float]:
    f = run_dir / "figures_of_merit.csv"
    if not f.exists():
        return {}
    with open(f, encoding="utf-8") as fh:
        out = {}
        for r in csv.DictReader(fh):
            try:
                out[r["quantity"]] = float(r["value"])
            except (TypeError, ValueError):
                out[r["quantity"]] = math.nan
        return out


def stats(rows: list[dict], nominal: dict) -> list[list]:
    """[label, unit, nominal, mean, sigma, sigma/|mean| %, min, max, n] per FOM, then log10 rows."""
    out = []
    for key, lab, unit, logged in FOMS:
        v = np.array([r.get(key, math.nan) for r in rows], dtype=float)
        v = v[np.isfinite(v)]
        if v.size == 0:
            continue
        sd = float(v.std(ddof=1)) if v.size > 1 else math.nan
        mean = float(v.mean())
        out.append([lab, unit, nominal.get(key, math.nan), mean, sd,
                    100 * sd / abs(mean) if mean else math.nan, float(v.min()), float(v.max()), int(v.size)])
        if logged:
            lv = np.log10(v[v > 0])
            if lv.size:
                lsd = float(lv.std(ddof=1)) if lv.size > 1 else math.nan
                nom = nominal.get(key, math.nan)
                out.append([f"log10 {lab}", "dec", math.log10(nom) if nom and nom > 0 else math.nan,
                            float(lv.mean()), lsd, math.nan, float(lv.min()), float(lv.max()), int(lv.size)])
    return out


def sensitivities(specs, plus: dict, minus: dict) -> list[list]:
    """Per FOM and parameter: change per +1 sigma ((F+ - F-)/2) and share of the linear variance."""
    out = []
    for key, lab, unit, logged in FOMS:
        tr = (lambda x: math.log10(x) if x and x > 0 else math.nan) if logged else (lambda x: x)
        u = "dec" if logged else unit
        name = f"log10 {lab}" if logged else lab
        s = {sp.name: (tr(plus[sp.name].get(key, math.nan)) - tr(minus[sp.name].get(key, math.nan))) / 2
             for sp in specs}
        tot = sum(v * v for v in s.values() if math.isfinite(v))
        for sp in specs:
            d = s[sp.name]
            share = 100 * d * d / tot if tot > 0 and math.isfinite(d) else math.nan
            out.append([name, u, sp.text(), d, share])
        rss = math.sqrt(tot) if tot > 0 else math.nan
        out.append([name, u, "all (linear RSS)", rss, 100.0 if tot > 0 else math.nan])
    return out


# ------------------------------------------------------------------ plots
def plots(out: pathlib.Path, rows, nominal, specs, sens, title, keep_open, save_fig) -> list[pathlib.Path]:
    from .cli import figure
    plt, ieee = figure()
    files = []
    hist = [(k, lab, u, lg) for k, lab, u, lg in FOMS if any(math.isfinite(r.get(k, math.nan)) for r in rows)]
    nc = 3; nr = -(-len(hist) // nc)
    fig, axs = plt.subplots(nr, nc, figsize=(9.6, 2.6 * nr), layout="constrained", squeeze=False)
    for i, (k, lab, u, lg) in enumerate(hist):
        ax = axs.flat[i]
        v = np.array([r.get(k, math.nan) for r in rows], float)
        v = v[np.isfinite(v)]
        nom = nominal.get(k, math.nan)
        if lg:
            v = np.log10(v[v > 0]); nom = math.log10(nom) if nom and nom > 0 else math.nan
            ax.set_xlabel(f"log$_{{10}}$ {lab} ({u})")
        else:
            ax.set_xlabel(f"{lab} ({u})")
        ax.hist(v, bins=max(5, min(30, int(np.sqrt(v.size)) + 2)), color="0.6", edgecolor="0.3", lw=0.4)
        if math.isfinite(nom):
            ax.axvline(nom, color="k", ls="--", lw=0.8, label="nominal")
        if v.size > 1:
            m, s = v.mean(), v.std(ddof=1)
            ax.axvline(m, color="C1", ls="-", lw=0.8, label="mean")
            ax.axvspan(m - s, m + s, color="C1", alpha=0.12, lw=0)
            ax.set_title(f"σ = {s:.3g} {'dec' if lg else u}" + (f" ({100 * s / abs(m):.2g}%)" if not lg and m else ""),
                         fontsize=7)
        ax.set_ylabel("samples")
    for i in range(len(hist), nr * nc):
        axs.flat[i].set_visible(False)
    axs.flat[0].legend(fontsize=5)
    fig.suptitle(title, fontsize=8)
    files += save_fig(fig, out / "variation.png")
    if not keep_open:
        plt.close(fig)

    ion = np.array([r.get("i_on", math.nan) for r in rows], float)
    ioff = np.array([r.get("i_off", math.nan) for r in rows], float)
    ok = np.isfinite(ion) & np.isfinite(ioff) & (ioff > 0)
    if ok.sum() > 1:
        fig, ax = plt.subplots(figsize=ieee.figsize(1, 0.8))
        c = np.array([r.get("_" + specs[0].name, math.nan) for r in rows], float)[ok]
        scale = 1e7 if PARAMS[specs[0].param][1] == "length" else 1.0
        sc = ax.scatter(ioff[ok], ion[ok], c=c * scale, s=8, cmap="viridis", lw=0)
        unit = " (nm)" if scale != 1 else ""
        fig.colorbar(sc, ax=ax, label=f"{specs[0].name}{unit}")
        if nominal.get("i_off", 0) > 0:
            ax.plot(nominal["i_off"], nominal["i_on"], marker="*", color="r", ms=9, ls="none", label="nominal")
            ax.legend(fontsize=6)
        ax.set_xscale("log")
        ax.set_xlabel(r"$I_{off}$ ($\mu$A/$\mu$m)"); ax.set_ylabel(r"$I_{on}$ ($\mu$A/$\mu$m)")
        ax.set_title("on/off spread", fontsize=7)
        fig.tight_layout()
        files += save_fig(fig, out / "ion_ioff_cloud.png")
        if not keep_open:
            plt.close(fig)

    if sens:
        show = [n for n in ("V_t,sat", "log10 I_on", "log10 I_off") if any(r[0] == n for r in sens)]
        fig, axs = plt.subplots(1, len(show), figsize=(3.2 * len(show), 0.45 * len(specs) + 1.4),
                                layout="constrained", squeeze=False)
        for i, n in enumerate(show):
            ax = axs[0, i]
            rr = [r for r in sens if r[0] == n and not r[2].startswith("all")]
            labels = [r[2] for r in rr]
            ax.barh(range(len(rr)), [r[4] if math.isfinite(r[4]) else 0 for r in rr], color="C0")
            ax.set_yticks(range(len(rr)), labels, fontsize=6)
            ax.invert_yaxis()
            ax.set_xlim(0, 100); ax.set_xlabel("share of variance (%)")
            ax.set_title(n, fontsize=7)
        fig.suptitle("which parameter matters (one at a time, ±1σ)", fontsize=8)
        files += save_fig(fig, out / "sensitivity.png")
        if not keep_open:
            plt.close(fig)
    return files
