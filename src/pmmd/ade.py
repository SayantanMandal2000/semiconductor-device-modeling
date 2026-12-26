"""ADE-style analog session for the MOS solver (a light flavour of Cadence ADE L).

A session is one state file (like ADE "Save State"), ``ade_state.yaml`` by default, with

    design_variables   device (L, tox, Na, ...) and bias (vgs, vds, vbs)
    analyses           op (operating point), dc (sweep of vgs or vds), param (parametric
                       sweep of one design variable); each can be enabled or disabled
    outputs            calculator expressions with optional specs

    pmmd ade init                 # write a starting state file
    pmmd ade set L=60nm vds=0.8   # change design variables
    pmmd ade show                 # the session panel
    pmmd ade run --show           # run; Outputs table with pass/fail, waveform plot

Output expressions use the operating-point names

    id (uA/um)  gm gds gmb (uS/um)  gm_id (1/V)  gain (V/V)  vth vov (V)  qg (fC/um)
    cgg cgs cgd cgb cdg cdd (fF/um)  ft (GHz, g_m/2 pi C_gg)  ft_h21 (GHz, |h21| = 1)  region

the DC waveforms ``ID`` (uA/um), ``GM`` or ``GDS`` (uS/um) and ``GMID`` (1/V) against the sweep
variable, the AC waveforms ``H21`` (|h21|), ``Y11`` and ``Y21`` (|Y|, uS/um) against frequency (Hz),
and calculator functions in the ADE spirit:

    value(w, x)  ymax(w)  ymin(w)  cross(w, level)  deriv(w)  xmax(w)  log10(v)  abs(v)

Specs: ``"> 500"``, ``">= 20"``, ``"< 0.3"``, ``"range 0.1 0.3"``.
"""
from __future__ import annotations

import math
import pathlib
import re

import numpy as np
import yaml

STATE = pathlib.Path("ade_state.yaml")
I_CRIT = 0.1                                  # uA/um, constant-current threshold
DV = 0.01                                     # V, step for the small-signal derivatives

DEVICE_VARS = {                               # design variable -> pmmd option
    "type": "--type", "L": "--L", "tox": "--tox", "gate_stack": "--gate-stack", "eot": "--eot",
    "Na": "--Na", "xj": "--xj", "Nsd": "--Nsd", "T": "--T",
    "phi_m": "--phi-m", "gate": "--gate", "qf": "--qf", "dit": "--dit",
    "mu0": "--mu0", "vsat": "--vsat", "mobility": "--mobility",
    "ecrit": "--ecrit", "grid": "--grid", "body_type": "--body-type", "depth": "--depth",
    "lsd": "--lsd", "ov": "--ov", "sd_sigma": "--sd-sigma",
    "dope": "--dope",           # extra doping profiles, several separated by ';'
    "doping_type": "--doping-type",   # named type from the doping-type library
    "doping_lib": "--doping-lib",
}
BIAS_VARS = ("vgs", "vds", "vbs")

DEFAULT_STATE = {
    "design_variables": {"L": "100nm", "tox": "2nm", "Na": "1e18", "xj": "20nm", "mobility": "constant",
                         "vsat": "1e7", "T": "300", "vgs": "1.0", "vds": "1.0", "vbs": "0"},
    "analyses": {
        "op": {"enable": True},
        "dc": {"enable": True, "sweep": "vgs", "from": 0.0, "to": 1.2, "step": 0.1},
        "ac": {"enable": True, "fmin": 1e8, "fmax": 1e13, "ppd": 10},
        "param": {"enable": False, "var": "L", "values": ["200nm", "100nm", "60nm"]},
    },
    "outputs": [
        {"name": "Id", "expr": "id", "unit": "uA/um", "spec": "> 500"},
        {"name": "gm", "expr": "gm", "unit": "uS/um"},
        {"name": "gds", "expr": "gds", "unit": "uS/um"},
        {"name": "gm/Id", "expr": "gm_id", "unit": "1/V"},
        {"name": "Av", "expr": "gain", "unit": "V/V", "spec": "> 20"},
        {"name": "Vth", "expr": "vth", "unit": "V", "spec": "range 0.05 0.3"},
        {"name": "region", "expr": "region"},
        {"name": "Cgg", "expr": "cgg", "unit": "fF/um"},
        {"name": "fT", "expr": "ft", "unit": "GHz", "spec": "> 100"},
        {"name": "Cgd", "expr": "cgd", "unit": "fF/um"},
        {"name": "fT_h21", "expr": "cross(H21, 1) / 1e9", "unit": "GHz"},
        {"name": "gm_max", "expr": "ymax(GM)", "unit": "uS/um"},
        {"name": "Vt_cc", "expr": "cross(ID, 0.1)", "unit": "V"},
        {"name": "Ion/Ioff", "expr": "value(ID, 1.2) / value(ID, 0)", "unit": ""},
    ],
}


# ------------------------------------------------------------------ state file
def render_state(st: dict) -> str:
    """The state file text: block style for design variables, one line per analysis and output."""
    flow = lambda o: yaml.safe_dump(o, default_flow_style=True, width=10000, sort_keys=False).strip()
    lines = ["# pmmd ADE state (like a Cadence ADE L saved state). Edit it, or use",
             "#   pmmd ade set NAME=VALUE ...    then    pmmd ade run",
             "design_variables:"]
    lines += [f"  {k}: {flow(v) if not isinstance(v, str) else v}" for k, v in st["design_variables"].items()]
    lines.append("analyses:")
    lines += [f"  {k}: {flow(v)}" for k, v in st["analyses"].items()]
    lines.append("outputs:")
    lines += [f"  - {flow(o)}" for o in st["outputs"]]
    return "\n".join(lines) + "\n"


def load_state(path: pathlib.Path) -> dict:
    if not path.exists():
        raise ValueError(f"no ADE state {path}; create one with: pmmd ade init")
    st = yaml.safe_load(path.read_text(encoding="utf-8")) or {}
    for key in ("design_variables", "analyses", "outputs"):
        if key not in st:
            raise ValueError(f"{path}: missing section {key!r}")
    st["design_variables"] = {k: str(v) for k, v in st["design_variables"].items()}
    return st


def save_state(st: dict, path: pathlib.Path) -> None:
    path.write_text(render_state(st), encoding="utf-8")


def set_vars(st: dict, assignments: list[str]) -> list[str]:
    """Apply NAME=VALUE assignments to the design variables (validated); returns the changes."""
    changes = []
    for a in assignments:
        if "=" not in a:
            raise ValueError(f"expected NAME=VALUE, got {a!r}")
        k, v = (t.strip() for t in a.split("=", 1))
        if k not in DEVICE_VARS and k not in BIAS_VARS:
            raise ValueError(f"unknown design variable {k!r}; known: {', '.join([*DEVICE_VARS, *BIAS_VARS])}")
        old = st["design_variables"].get(k, "-")
        st["design_variables"][k] = v
        namespace(st["design_variables"])          # validates the value
        changes.append(f"{k}: {old} -> {v}")
    return changes


# ------------------------------------------------------------------ device from design variables
def namespace(dv: dict):
    """argparse namespace of pmmd (device, model and output options) from the design variables."""
    from .cli import build_parser
    argv = ["idvg"]
    stacked = any(str(dv.get(k, "")) not in ("None", "") for k in ("gate_stack", "eot"))
    for k, opt in DEVICE_VARS.items():
        if k == "tox" and stacked:
            continue                  # gate_stack / eot define the dielectric; tox is the plain-SiO2 option
        if k in dv and str(dv[k]) not in ("None", ""):
            vals = [v.strip() for v in str(dv[k]).split(";")] if k == "dope" else [dv[k]]
            argv += [f"{opt}={v}" for v in vals if v]
    if "vbs" in dv:
        argv.append(f"--vbs={dv['vbs']}")
    parser = build_parser()
    try:
        a = parser.parse_args(argv)
    except SystemExit as exc:
        raise ValueError(f"invalid design variable value in {dv}") from exc
    if getattr(a, "doping_type", None):
        from .doping_lib import apply
        apply(a, argv, parser)
    return a


def bias(dv: dict) -> tuple[float, float, float]:
    return float(dv.get("vgs", 1.0)), float(dv.get("vds", 1.0)), float(dv.get("vbs", 0.0))


# ------------------------------------------------------------------ analyses
def operating_point(dv: dict) -> dict:
    """DC operating point at (vgs, vds, vbs) with small-signal parameters, like a Spectre OP.
    The raw small-signal values (S/cm, F/cm) for the AC analysis are under ``_ss``."""
    from .ac import in_units, transit_frequency
    from .cli import UA_PER_UM, make_device
    a = namespace(dv)
    vgs, vds, _ = bias(dv)
    d = make_device(a)
    for v in sorted({min(vds, 0.05), *np.arange(0.05, vds, 0.25), vds}):      # ramp the drain
        d.solve_dd(vgs, float(v))
    ss = d.small_signal(DV)
    u = in_units(ss)
    # threshold: constant current I_CRIT on a coarse transfer curve at this V_DS
    t = make_device(a)
    vg = np.round(np.arange(-0.2, max(vgs, 0.4) + 1e-9, 0.1), 6)
    it = []
    for v in vg:
        t.solve_dd(float(v), vds)
        it.append(t.drain_current() * UA_PER_UM)
    vth = cross(Wave(vg, np.array(it)), I_CRIT)
    vov = vgs - vth if not math.isnan(vth) else float("nan")
    region = ("subthreshold" if vov <= 0 else "triode" if vds < vov else "saturation") if not math.isnan(vov) else "?"
    gm, gds, cgg = u["gm"], u["gds"], u["cgg"]
    return dict(id=u["id"], gm=gm, gds=gds, gmb=u["gmb"], gm_id=gm / u["id"] if u["id"] > 0 else float("nan"),
                gain=gm / gds if gds > 0 else float("inf"), vth=vth, vov=vov, qg=u["qg"], cgg=cgg, cgs=u["cgs"],
                cgd=u["cgd"], cgb=u["cgb"], cdg=u["cdg"], cdd=u["cdd"],
                ft=gm * 1e-6 / (2 * math.pi * cgg * 1e-15) / 1e9 if cgg > 0 else float("nan"),
                ft_h21=transit_frequency(ss) / 1e9, region=region, _ss=ss)


def ac_sweep(op: dict, spec: dict) -> dict:
    """AC waveforms at the operating point: H21 = |h21|, Y11 and Y21 (|Y|, uS/um) versus f (Hz)."""
    from .ac import US, frequencies, y_parameters
    f = frequencies(float(spec.get("fmin", 1e8)), float(spec.get("fmax", 1e13)), int(spec.get("ppd", 10)))
    y = y_parameters(op["_ss"], f)
    return dict(var="freq", x=f, waves={"H21": Wave(f, np.abs(y["h21"])), "Y11": Wave(f, np.abs(y["y11"]) * US),
                                        "Y21": Wave(f, np.abs(y["y21"]) * US)})


def dc_sweep(dv: dict, spec: dict) -> dict:
    """DC sweep of vgs or vds (other biases at their design values): waveforms ID, GM or GDS, GMID."""
    from .cli import UA_PER_UM, make_device
    var = spec.get("sweep", "vgs")
    if var not in ("vgs", "vds"):
        raise ValueError(f"dc sweep variable must be vgs or vds, got {var!r}")
    x = np.round(np.arange(float(spec["from"]), float(spec["to"]) + 1e-9, float(spec["step"])), 9)
    if len(x) < 2:
        raise ValueError("dc sweep needs at least two points")
    vgs, vds, _ = bias(dv)
    d = make_device(namespace(dv))
    y = []
    for v in x:
        d.solve_dd(float(v), vds) if var == "vgs" else d.solve_dd(vgs, float(v))
        y.append(d.drain_current() * UA_PER_UM)
    y = np.array(y)
    waves = {"ID": Wave(x, y)}
    if var == "vgs":
        waves["GM"] = Wave(x, np.gradient(y, x))
        waves["GMID"] = Wave(x, np.gradient(np.log(np.maximum(y, 1e-300)), x))
    else:
        waves["GDS"] = Wave(x, np.gradient(y, x))
    return dict(var=var, x=x, waves=waves)


# ------------------------------------------------------------------ calculator
class Wave:
    """A waveform y(x), as in the ADE calculator."""

    def __init__(self, x, y):
        self.x, self.y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)

    def __repr__(self):
        return f"Wave({len(self.x)} points)"


def value(w: Wave, x0: float) -> float:
    if not w.x.min() - 1e-12 <= x0 <= w.x.max() + 1e-12:
        raise ValueError(f"value(): x = {x0:g} outside the sweep [{w.x.min():g}, {w.x.max():g}]")
    return float(np.interp(x0, w.x, w.y))


def ymax(w: Wave) -> float:
    return float(np.max(w.y))


def ymin(w: Wave) -> float:
    return float(np.min(w.y))


def xmax(w: Wave) -> float:
    return float(w.x[int(np.argmax(w.y))])


def deriv(w: Wave) -> Wave:
    return Wave(w.x, np.gradient(w.y, w.x))


def cross(w: Wave, level: float) -> float:
    """First x where w crosses level (log interpolation for positive data, as for currents)."""
    y = w.y
    for k in range(len(y) - 1):
        if (y[k] - level) * (y[k + 1] - level) <= 0 and y[k] != y[k + 1]:
            if y[k] > 0 and y[k + 1] > 0 and level > 0:
                f = (math.log(level) - math.log(y[k])) / (math.log(y[k + 1]) - math.log(y[k]))
            else:
                f = (level - y[k]) / (y[k + 1] - y[k])
            return float(w.x[k] + f * (w.x[k + 1] - w.x[k]))
    return float("nan")


CALC = dict(value=value, ymax=ymax, ymin=ymin, xmax=xmax, deriv=deriv, cross=cross,
            log10=math.log10, abs=abs, sqrt=math.sqrt, min=min, max=max)


def evaluate(expr: str, names: dict):
    """Evaluate an output expression with the operating-point names, waveforms and calculator."""
    if re.search(r"__|\bimport\b|\blambda\b", expr):
        raise ValueError(f"not allowed in an expression: {expr!r}")
    return eval(expr, {"__builtins__": {}}, {**CALC, **names})  # noqa: S307 - user's own state file


def check_spec(val, spec: str | None) -> str:
    """'pass', 'fail' or '' (no spec); outputs that could not be evaluated get 'n/a' instead."""
    if not spec:
        return ""
    if not isinstance(val, (int, float)) or math.isnan(val):
        return "fail"
    s = spec.strip()
    m = re.fullmatch(r"range\s+(\S+)\s+(\S+)", s)
    if m:
        return "pass" if float(m[1]) <= val <= float(m[2]) else "fail"
    m = re.fullmatch(r"(>=|<=|>|<)\s*(\S+)", s)
    if not m:
        raise ValueError(f"spec must be '> x', '>= x', '< x', '<= x' or 'range a b', got {spec!r}")
    op, lim = m[1], float(m[2])
    ok = {">": val > lim, ">=": val >= lim, "<": val < lim, "<=": val <= lim}[op]
    return "pass" if ok else "fail"


def evaluate_outputs(outputs: list[dict], op: dict | None, dc: dict | None, acw: dict | None = None) -> list[dict]:
    names = {k: v for k, v in (op or {}).items() if not k.startswith("_")}
    for sweep in (dc, acw):
        if sweep:
            names.update(sweep["waves"])
    rows = []
    for o in outputs:
        try:
            v = evaluate(str(o["expr"]), names)
            v = float(v) if isinstance(v, (int, float, np.floating)) else v
            err = ""
        except NameError as exc:
            v, err = None, f"needs {str(exc).split(chr(39))[1]!r} (enable its analysis)"
        except Exception as exc:  # noqa: BLE001 - shown in the table, not fatal
            v, err = None, f"error: {exc}"
        status = (check_spec(v, o.get("spec")) if v is not None else "n/a" if o.get("spec") else "")
        rows.append(dict(name=o.get("name", o["expr"]), expr=str(o["expr"]), value=v, unit=o.get("unit", ""),
                         spec=o.get("spec", ""), status=status, note=err))
    return rows


def fmt_value(v) -> str:
    if v is None:
        return "-"
    if isinstance(v, str):
        return v
    if isinstance(v, float) and (math.isnan(v) or math.isinf(v)):
        return str(v)
    return f"{v:.4g}"
