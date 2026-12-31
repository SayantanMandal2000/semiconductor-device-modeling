"""pmmd: command-line front end for the 2D drift-diffusion MOSFET simulator.

    pmmd idvg    --L 100nm --vds 0.05,1.0 --vgs -0.2:1.2:0.05
    pmmd idvd    --L 100nm --vgs 0.6,0.8,1.0 --vds 0:1.2:0.05
    pmmd extract --L 60nm
    pmmd sweep   --param L --values 400nm,200nm,100nm,60nm
    pmmd maps    --L 50nm --vgs 0 --vds 1.0

    pmmd profile --L 100nm --vgs 1.0 --vds 0.05,0.5,1.0 --show
    pmmd doping --dope uniform:p:5e17:surface:15nm --show
    pmmd batch decks/doping_variants.yaml -j 2 --show   # compare doping variants
    pmmd compare --types all -j 2                       # compare the library's doping types
    pmmd compare --types baseline,punch_stop --sweep L --values 200nm,100nm,60nm
    pmmd mueff   --L 400nm --mobility field --vbs -1
    pmmd ade init && pmmd ade set L=60nm && pmmd ade run      # ADE-style session
    pmmd rsd --mobility doping            # series resistance (L-array)
    pmmd vsfit --rs 3.3                   # virtual-source compact-model fit
    pmmd ac --vgs 0.2:1.2:0.2 --vds 1.0   # capacitances, Y-parameters, f_T
    pmmd sweep   --param vbs --values 0,-0.5,-1,-2 --L 400nm     # body effect, gamma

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
from .plotting.save import save as save_fig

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


def lengths(text: str) -> np.ndarray:
    """'60,80,100nm' or '60nm,0.1um' -> lengths in cm; a bare number takes the unit of the last item."""
    items = [t.strip() for t in str(text).split(",") if t.strip()]
    m = re.search(r"(nm|um|cm|m)\s*$", items[-1]) if items else None
    unit = m.group(1) if m else "cm"
    out = [length(t if re.search(r"[a-z]\s*$", t) else t + unit) for t in items]
    if len(out) < 3:
        raise argparse.ArgumentTypeError("give at least three lengths, e.g. 60,80,100,150,200nm")
    return np.array(sorted(out))


def sweep_lengths(items: list[str]) -> list[float]:
    """Sweep values of a length, in the order given: '200nm,100nm,60nm', or '0.7,1.0,1.4nm' where a
    bare number takes the unit of the last item (as in --L lists); with no unit anywhere, cm."""
    m = re.search(r"(nm|um|cm|m)\s*$", items[-1]) if items else None
    unit = m.group(1) if m else ""
    return [length(v if re.search(r"[a-z]\s*$", v) else v + unit) for v in items]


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


class DopeTemplate(str):
    """A --dope spec with a {v} placeholder, filled in by `sweep --param dope --values ...`."""

    def fill(self, value: str):
        from .doping import parse
        return parse(self.replace("{v}", str(value)))


def doping_spec(text: str):
    from .doping import parse
    if "{v}" in text:
        try:
            parse(text.replace("{v}", "1"))            # the rest of the spec must be valid
        except ValueError:
            pass                                      # {v} may stand for a length; checked when filled
        return DopeTemplate(text)
    try:
        return parse(text)
    except ValueError as exc:
        raise argparse.ArgumentTypeError(str(exc)) from exc


def _dope_text(p) -> str:
    if isinstance(p, DopeTemplate):
        return str(p)
    src = getattr(p, "source", None)
    return f"{src} (= {p.describe()})" if src else p.describe()


def _no_templates(a) -> None:
    if any(isinstance(p, DopeTemplate) for p in (getattr(a, "dope", None) or [])):
        raise ValueError("a --dope with {v} needs `sweep --param dope --values ...` (or compare --sweep dope)")


def sweep_value_number(text: str) -> tuple[float, str]:
    """A swept --dope value as a number for tables and plots: (value, unit)."""
    s = text.strip().lower()
    if s.endswith("kev"):
        return float(s[:-3]), "keV"
    import re as _re
    m = _re.fullmatch(r"([0-9.eE+-]+)\s*(ms|s|min|h)", s)
    if m:                                             # anneal time, shown in seconds
        return float(m[1]) * {"ms": 1e-3, "s": 1.0, "min": 60.0, "h": 3600.0}[m[2]], "s"
    m = _re.fullmatch(r"([0-9.eE+-]+)\s*(c|k)", s)
    if m:                                             # anneal temperature, shown in C
        return float(m[1]) - (273.15 if m[2] == "k" else 0.0), "C"
    try:
        return float(s), ""
    except ValueError:
        return length(text) * 1e7, "nm"


def vsat_arg(text: str):
    if str(text).lower() == "auto":
        return "auto"                      # the default of the device type (resolve_type)
    return None if str(text).lower() in ("none", "off", "0") else float(text)


def add_doping_view_args(p: argparse.ArgumentParser, groups: bool) -> None:
    """Options of the doping comparison figures (compare, batch)."""
    g = p.add_argument_group("doping comparison plot")
    g.add_argument("--cut-depth", type=length, default=None, metavar="DEPTH",
                   help="depth of the lateral cut (c), e.g. 45nm for a punch-through stopper (default x_j)")
    g.add_argument("--ymax", type=length, default=None, metavar="DEPTH",
                   help="depth axis limit (default: the usual device depth of the variants)")
    g.add_argument("--highlight", default=None, metavar="NAME", help="draw this variant bold, the rest faded")
    g.add_argument("--relative-to", default=None, metavar="NAME",
                   help="draw net - net(NAME): only what each variant adds to NAME (e.g. baseline)")
    g.add_argument("--abs", dest="abs_doping", action="store_true",
                   help="draw |net| on a log axis instead of signed doping (n up, p down)")
    if groups:
        g.add_argument("--group", action="store_true",
                       help="also one figure per group of the library (body, vt, punch, sd, halo, combo); "
                            "reference types (baseline) appear in every group")


def figure_format(text: str) -> str:
    from .plotting.save import parse_formats
    try:
        parse_formats(text)
    except ValueError as exc:
        raise argparse.ArgumentTypeError(str(exc)) from None
    return text


def add_figure_args(o) -> None:
    """--format / --dpi on an output argument group (every command that draws)."""
    o.add_argument("--format", type=figure_format, default=None, metavar="FMT",
                   help="also save every figure as pdf, svg, eps and/or tiff next to the PNG, e.g. --format pdf,svg "
                        "(default: $PMMD_FORMAT, else PNG only)")
    o.add_argument("--dpi", type=positive, default=None,
                   help="resolution of the PNG figures (default: $PMMD_DPI, else the style's)")
    o.add_argument("--plot-style", choices=("origin", "ieee"), default=None,
                   help="look of the figures: origin (like OriginLab Origin) or ieee (default: $PMMD_STYLE, "
                        "else origin)")


def add_animate_args(s) -> None:
    s.add_argument("--animate", action="store_true",
                   help="also write a GIF stepping through the bias points (one frame each; use --vgs 0:1:0.05)")
    s.add_argument("--fps", type=positive, default=4.0, help="frames per second of the GIF (default 4)")


def add_device_args(p: argparse.ArgumentParser) -> None:
    g = p.add_argument_group("device")
    g.add_argument("--type", dest="polarity", choices=("n", "p"), default="n",
                   help="device type: n-MOSFET (default) or p-MOSFET (n body, p+ source/drain, holes; "
                        "default gate p+ poly). A p run takes and reports source-referenced values, "
                        "V_SG, V_SD, V_SB and I_SD, all positive when on")
    g.add_argument("--L", type=length, default=length("100nm"), help="gate length (default 100nm)")
    g.add_argument("--tox", type=length, default=None, help="SiO2 gate oxide thickness (default 2nm)")
    g.add_argument("--gate-stack", type=gate_stack_spec, default=None, metavar="LAYERS",
                   help="layered gate dielectric from the silicon up, MATERIAL:THICKNESS,...  e.g. "
                        "SiO2:0.5nm,HfO2:2nm. Materials: " + ", ".join(f"{k} (k {v:g})" for k, v in DIELECTRICS.items())
                        + ", or k22 for any k")
    g.add_argument("--eot", type=length, default=None,
                   help="equivalent oxide thickness: alone = SiO2 of that thickness; with --gate-stack the "
                        "top layer is sized to reach it")
    g.add_argument("--Na", "--body-doping", dest="Na", type=float, default=1e18,
                   help="body doping, cm^-3 (default 1e18)")
    g.add_argument("--body-type", choices=("p", "n"), default=None,
                   help="body dopant type (default p for --type n, n for --type p)")
    g.add_argument("--dope", action="append", type=doping_spec, default=None, metavar="SPEC",
                   help="extra doping, repeatable: uniform:TYPE:CONC[:REGION], REGION = body | surface:15nm | "
                        "layer:20nm-50nm | box:X1,X2,Y1,Y2 (e.g. uniform:p:5e17:surface:15nm)")
    g.add_argument("--doping-type", default=None, metavar="NAME",
                   help="named doping type from the library (decks/doping_types.yaml): its profiles and "
                        "options; command-line options win, --dope adds to it")
    g.add_argument("--doping-lib", default=None, metavar="FILE",
                   help="doping-type library (default: $PMMD_DOPING_LIB, ./decks/doping_types.yaml, else shipped)")
    g.add_argument("--depth", type=length, default=length("120nm"),
                   help="simulated silicon depth (default 120nm); deepen it for light body doping")
    g.add_argument("--xj", type=length, default=length("20nm"), help="junction depth (default 20nm)")
    g.add_argument("--Nsd", type=float, default=1e20, help="source/drain doping, cm^-3 (default 1e20)")
    g.add_argument("--lsd", type=length, default=length("40nm"),
                   help="source/drain length from the side contact to the channel edge (default 40nm)")
    g.add_argument("--ov", type=length, default=length("3nm"),
                   help="gate overlap of each source/drain edge (default 3nm); negative = underlap")
    g.add_argument("--sd-sigma", type=length, default=length("3nm"),
                   help="width of the error-function source/drain edges, lateral and vertical "
                        "(default 3nm; larger = more graded junction)")
    g.add_argument("--phi-m", type=float, default=None,
                   help="gate work function, eV (default: n+ poly 4.05 for --type n, p+ poly 5.17 for --type p; "
                        "+0.1 eV raises V_t of an n-MOSFET by 0.1 V and lowers |V_t| of a p-MOSFET by 0.1 V)")
    g.add_argument("--gate", type=gate_material, default=None, metavar="MATERIAL",
                   help="gate material instead of --phi-m: " + ", ".join(f"{k} ({v:g} eV)" for k, v in GATES.items()))
    g.add_argument("--qf", type=float, default=0.0,
                   help="fixed oxide charge at the interface, cm^-2 (positive charge; default 0). "
                        "Shifts V_t by -q Qf / C_ox")
    g.add_argument("--dit", type=nonneg, default=0.0,
                   help="interface-trap density, cm^-2 eV^-1 (uniform, neutral at midgap; default 0). "
                        "Raises SS by about q Dit / C_ox and V_t by about q Dit phi_F / C_ox")
    g.add_argument("--quantum", action=argparse.BooleanOptionalAction, default=False,
                   help="quantum confinement of the carriers (density gradient): the charge peaks ~1 nm below the "
                        "oxide, so |V_t| rises and C and I_D fall; default: classical. 'pmmd quantum' compares both")
    g.add_argument("--poly-doping", type=float, default=None, metavar="N",
                   help="poly-silicon gate doping, cm^-3 (e.g. 1e20): the n+ or p+ poly gate depletes; without it "
                        "every gate is an ideal metal (default). Needs an n+poly / p+poly gate (the default gate "
                        "is one)")
    g.add_argument("--gate-leakage", action=argparse.BooleanOptionalAction, default=False,
                   help="also compute the tunnelling current through the gate dielectric (idvg, idvd, extract, "
                        "design, quantum); 'pmmd ig' shows it in detail")
    g.add_argument("--ig-layer", action="append", type=ig_layer, default=None, metavar="NAME:PHI:M",
                   help="tunnelling barrier (eV) and mass (m0) of a dielectric, repeatable, e.g. HfO2:1.4:0.2 "
                        "(built-in values for the named materials; needed for k22 and the like)")
    g.add_argument("--ig-scale", type=positive, default=1.0,
                   help="factor on the gate leakage, to calibrate it to measured data (default 1)")
    g.add_argument("--gidl", action=argparse.BooleanOptionalAction, default=False,
                   help="also compute the leakage generated at the drain: GIDL (band-to-band tunnelling) and SRH "
                        "(idvg, extract, design, quantum); 'pmmd leakage' shows every mechanism")
    g.add_argument("--gidl-a", type=positive, default=4e14, metavar="A",
                   help="GIDL prefactor A of G = A F^2.5 exp(-B/F), cm^-3 s^-1 (default 4e14); scales GIDL")
    g.add_argument("--gidl-b", type=positive, default=1.9e7, metavar="B",
                   help="GIDL exponent B, V/cm (default 1.9e7): sets the steepness")
    g.add_argument("--srh-tau", type=positive, default=None, metavar="S",
                   help="SRH lifetime of electrons and holes in light doping, s (default 1e-5 and 3e-6)")
    g.add_argument("--tat", action=argparse.BooleanOptionalAction, default=True,
                   help="field-enhanced SRH by trap-assisted tunnelling (default on)")
    g.add_argument("--T", type=positive, default=300.0,
                   help="temperature, K (default 300); with --self-heating that of the ambient")
    g.add_argument("--self-heating", action=argparse.BooleanOptionalAction, default=False,
                   help="the current heats the device: 2D heat equation solved together with the current "
                        "(every command that solves the 2D device); 'pmmd heat' compares with and without")
    g.add_argument("--rth", type=positive, default=None, metavar="R",
                   help="self-heating: thermal resistance from the channel to the ambient, K um/mW (a measured "
                        "value); default: heat spreading into a bulk wafer")
    g.add_argument("--box", type=length, default=None, metavar="T",
                   help="self-heating: buried oxide of this thickness under the simulated silicon (heat only, the "
                        "device stays electrically bulk), e.g. 145nm")
    g.add_argument("--heat-width", type=length, default=length("1um"), metavar="W",
                   help="self-heating: device width that sets the spreading in the wafer (default 1um; wider = hotter)")
    g.add_argument("--k-si", type=positive, default=1.48, metavar="K",
                   help="self-heating: thermal conductivity of the silicon at 300 K, W/(cm K) (default 1.48)")
    g.add_argument("--vbs", type=float, default=0.0,
                   help="body-source voltage V_BS, V (default 0; negative = reverse body bias, raises V_t)")
    m = p.add_argument_group("model")
    m.add_argument("--mu0", type=float, default=None,
                   help="low-field mobility, cm^2/Vs (default 300 electrons, 125 holes)")
    m.add_argument("--vsat", type=vsat_arg, default="auto",
                   help="saturation velocity cm/s, or 'none' (default 1e7 electrons, 8e6 holes)")
    m.add_argument("--mobility", choices=("constant", "doping", "field", "full"), default="constant",
                   help="mobility model: constant mu0 | doping (Caughey-Thomas) | field (vertical-field "
                        "degradation) | full (both) (default constant)")
    m.add_argument("--ecrit", type=float, default=None,
                   help="critical vertical field of the surface degradation, V/cm (default 1.5e6 electrons, "
                        "0.85e6 holes)")
    m.add_argument("--grid", choices=GRIDS, default="fast",
                   help="channel grid: fast 2 nm, normal 1 nm, fine 0.5 nm (default fast)")
    m.add_argument("--no-refine", action="store_true",
                   help="do not refine the grid for the extra doping profiles (by default grid lines are added "
                        "where they vary faster than the grid resolves, and on both sides of every step)")
    o = p.add_argument_group("output")
    o.add_argument("--out", type=pathlib.Path, default=None, help="output folder (default sim-results/<cmd>_<time>)")
    o.add_argument("--no-plot", action="store_true", help="skip the PNG plot")
    o.add_argument("--show", action=argparse.BooleanOptionalAction, default=None,
                   help="open the plots in matplotlib windows after the run (zoom, pan, save); falls back "
                        "to the system image viewer (default: $PMMD_SHOW, else off)")
    add_figure_args(o)
    o.add_argument("--log-dir", default=None,
                   help="folder for run logs (default: $PMMD_LOG_DIR or ./logs; not tracked by git)")
    o.add_argument("--log-level", choices=("INFO", "DEBUG"), default="INFO",
                   help="INFO: one line per bias point; DEBUG: also every Gummel iteration (default INFO)")


_WARNED: set = set()


def _warn_once(key, text: str) -> None:
    if key not in _WARNED:
        _WARNED.add(key)
        say(f"  warning: {text}")
        LOG.warning("warning  %s", text)


# gate work functions (eV), typical values: they depend on the deposition and the dielectric
GATES = {"n+poly": 4.05, "Al": 4.28, "Ti": 4.33, "TaN": 4.40, "W": 4.55, "Mo": 4.60, "HfN": 4.60,
         "midgap": 4.61, "TiN": 4.65, "Au": 5.10, "Ni": 5.15, "p+poly": 5.17, "Pt": 5.65}


def nearest_gate(phi: float) -> str:
    """The listed gate material closest to a work function, e.g. 'TaN (4.40 eV)'."""
    k = min(GATES, key=lambda g: abs(GATES[g] - phi))
    return f"{k} ({GATES[k]:.2f} eV)"


def gate_note(a, phi_m: float | None = None) -> str:
    """Short text of a non-default gate stack for plot titles ('' for the ideal n+ poly gate);
    ``phi_m`` overrides the work function (e.g. the one --vt-target found)."""
    pm, qf, dit = gate_phi_m(a) if phi_m is None else phi_m, getattr(a, "qf", 0.0), getattr(a, "dit", 0.0)
    parts = ([f"$\\phi_m$ = {pm:.2f} eV"] if pm is not None and abs(pm - default_phi_m(a)) > 1e-9 else []) + \
            ([f"$Q_f$ = {qf:.2g}"] if qf else []) + ([f"$D_{{it}}$ = {dit:.2g}"] if dit else [])
    return ", ".join(parts)


def gate_material(text: str) -> float:
    """Work function (eV) of a gate material name (case-insensitive) or a number with eV."""
    key = {k.lower(): k for k in GATES}.get(text.strip().lower())
    if key:
        return GATES[key]
    s = text.strip().lower().removesuffix("ev")
    try:
        return float(s)
    except ValueError:
        raise argparse.ArgumentTypeError(f"unknown gate {text!r}: use one of {', '.join(GATES)} or a work "
                                         "function like 4.6eV") from None


# gate dielectrics: relative permittivity k, typical values (they depend on the deposition, phase and
# anneal; amorphous HfO2 is about 18-25). EOT is measured against SiO2.
DIELECTRICS = {"SiO2": 3.9, "Si3N4": 7.5, "Al2O3": 9.0, "HfSiO": 11.0, "Y2O3": 15.0, "HfO2": 22.0,
               "ZrO2": 25.0, "La2O3": 27.0, "TiO2": 80.0}
K_SIO2 = 3.9


def dielectric_k(text: str) -> tuple[str, float]:
    """(name, k) of a dielectric name (case-insensitive) or a number such as 22 or k22."""
    key = {k.lower(): k for k in DIELECTRICS}.get(text.strip().lower())
    if key:
        return key, DIELECTRICS[key]
    s = text.strip().lower().removeprefix("k").removeprefix("=")
    try:
        k = float(s)
    except ValueError:
        raise argparse.ArgumentTypeError(f"unknown dielectric {text!r}: use one of {', '.join(DIELECTRICS)} "
                                         "or a dielectric constant like k22") from None
    if not k >= 1:
        raise argparse.ArgumentTypeError(f"dielectric constant must be >= 1, got {text}")
    return f"k{k:g}", k


def ig_layer(text: str) -> tuple[str, float, float]:
    """'HfO2:1.4:0.2' -> (name, tunnelling barrier eV, tunnelling mass m0)."""
    try:
        name, b, m = str(text).split(":")
        b, m = float(b), float(m)
        if not (0 < b < 10 and 0 < m < 5) or not name.strip():
            raise ValueError
    except ValueError:
        raise argparse.ArgumentTypeError(f"{text!r}: use NAME:BARRIER_eV:MASS, e.g. HfO2:1.4:0.2") from None
    return name.strip(), b, m


def tunnel_layers(a):
    """The dielectric of the run with its tunnelling barriers and masses, for pmmd.tunnel."""
    from .tunnel import layer_params
    lay = gate_layers(a)
    over = {n.lower(): (b, m) for n, b, m in (getattr(a, "ig_layer", None) or [])}
    extra = set(over) - {n.lower() for n, _, _ in lay}
    if extra:
        raise ValueError(f"--ig-layer {', '.join(sorted(extra))}: not a layer of this gate stack "
                         f"({', '.join(n for n, _, _ in lay)})")
    return layer_params(lay, polarity_of(a), over)


def gate_leak(d, a) -> dict:
    """Gate current of the solved device d (uA/um; J in A/cm^2; x in nm from the source junction)."""
    from .tunnel import gate_current
    q = gate_current(d, tunnel_layers(a), getattr(a, "ig_scale", 1.0))
    out = {k: q[k] * UA_PER_UM for k in ("ig", "igs", "igc", "igd", "igcd")}
    return dict(out, j_mid=q["j_mid"], xg=(q["xg"] - d.xs) * 1e7, jg=q["jg"])


def drain_leak(d, a) -> dict:
    """GIDL and SRH of the solved device d (uA/um into the drain; rates in cm^-3 s^-1; x, y in nm)."""
    from .generation import leakage
    q = leakage(d, a.gidl_a, a.gidl_b, a.srh_tau, a.tat)
    return dict(i_gidl=q["i_gidl"] * UA_PER_UM, i_srh=q["i_srh"] * UA_PER_UM, g_gidl=q["g_gidl"], g_srh=q["g_srh"],
                x=(q["x"] - d.xs) * 1e7, y=q["y"] * 1e7)


def gate_stack_spec(text: str) -> list[tuple[str, float, float]]:
    """'SiO2:0.5nm,HfO2:2nm' (from the silicon up) -> [(name, k, thickness cm), ...]."""
    layers = []
    for item in [u.strip() for u in str(text).split(",") if u.strip()]:
        name, sep, th = item.partition(":")
        if not sep:
            raise argparse.ArgumentTypeError(f"gate-stack layer {item!r}: use MATERIAL:THICKNESS, e.g. HfO2:2nm")
        nm, k = dielectric_k(name)
        thick = length(th)
        if not thick > 0:
            raise argparse.ArgumentTypeError(f"gate-stack layer {item!r}: thickness must be > 0")
        layers.append((nm, k, thick))
    if not layers:
        raise argparse.ArgumentTypeError("empty gate stack: e.g. --gate-stack SiO2:0.5nm,HfO2:2nm")
    return layers


def gate_layers(a) -> list[tuple[str, float, float]]:
    """The gate dielectric of the run, [(name, k, thickness cm), ...] from the silicon up.

    --tox T          one SiO2 layer of thickness T (the default, 2 nm)
    --gate-stack S   the layers of S
    --eot E          alone: SiO2 of thickness E; with --gate-stack: the top (gate-side) layer is
                     made as thick as needed for EOT = E, the layers under it kept
    """
    spec, eot, tox = getattr(a, "gate_stack", None), getattr(a, "eot", None), getattr(a, "tox", None)
    if tox is not None and (spec or eot is not None):
        raise ValueError("--tox sets a plain SiO2 oxide: with --gate-stack give each layer's thickness, "
                         "and use --eot (not --tox) for the equivalent thickness")
    if not spec:
        return [("SiO2", K_SIO2, eot if eot is not None else (tox if tox is not None else 2e-7))]
    layers = [tuple(u) for u in spec]
    if eot is not None:
        below = sum(th * K_SIO2 / k for _, k, th in layers[:-1])
        if not eot > below * (1 + 1e-9):
            raise ValueError(f"--eot {eot * 1e7:g} nm is not above the EOT of the layers under the top one "
                             f"({below * 1e7:.3g} nm): thin them or raise --eot")
        nm, k, _ = layers[-1]
        layers[-1] = (nm, k, (eot - below) * k / K_SIO2)
    return layers


def eot_of(layers) -> float:
    return sum(th * K_SIO2 / k for _, k, th in layers)


def stack_text(layers) -> str:
    """'HfO2 2 nm / SiO2 0.5 nm (EOT 0.855 nm)' (gate side first) or 't_ox = 2 nm' for plain SiO2."""
    if len(layers) == 1 and layers[0][0] == "SiO2":
        return f"t_ox = {layers[0][2] * 1e7:g} nm"
    return ("gate stack " + " / ".join(f"{nm} {th * 1e7:.3g} nm" for nm, _, th in layers[::-1])
            + f" (EOT {eot_of(layers) * 1e7:.3g} nm)")


def nonneg(text: str) -> float:
    v = float(text)
    if v < 0:
        raise argparse.ArgumentTypeError(f"must be >= 0, got {text}")
    return v


def polarity_of(a) -> str:
    return getattr(a, "polarity", "n") or "n"


def default_phi_m(a) -> float:
    """Work function of the default gate: n+ poly (n-MOSFET) or p+ poly (p-MOSFET)."""
    return GATES["n+poly"] if polarity_of(a) == "n" else GATES["p+poly"]


def phi_m_of(a) -> float:
    pm = gate_phi_m(a)
    return default_phi_m(a) if pm is None else float(pm)


def vt_sign(a) -> float:
    """dV_t / dphi_m: +1 for an n-MOSFET, -1 for the |V_t| of a p-MOSFET."""
    return 1.0 if polarity_of(a) == "n" else -1.0


def resolve_type(a):
    """Fill the model options left at their defaults with the values of the device type (electrons
    or holes). Idempotent; returns ``a``."""
    if not hasattr(a, "mobility"):
        return a
    from . import polarity as pol
    dflt = pol.ELECTRON if polarity_of(a) == "n" else pol.HOLE
    if getattr(a, "mu0", None) is None:
        a.mu0 = dflt["mu0"]
    if getattr(a, "vsat", "auto") == "auto":
        a.vsat = dflt["vsat"]
    if getattr(a, "ecrit", None) is None:
        a.ecrit = dflt["ecrit"]
    if getattr(a, "body_type", None) is None:
        a.body_type = pol.default_body(polarity_of(a))
    return a


def gate_phi_m(a):
    """phi_m from --gate or --phi-m (not both)."""
    g, p = getattr(a, "gate", None), getattr(a, "phi_m", None)
    if g is not None and p is not None and abs(g - p) > 1e-12:
        raise ValueError("give the gate work function once: --gate or --phi-m, not both")
    return g if g is not None else p


def heat_kwargs(a) -> dict:
    """DD2D arguments of --self-heating."""
    rth, box = getattr(a, "rth", None), getattr(a, "box", None)
    if not getattr(a, "self_heating", False):
        if rth is not None or box is not None:
            raise ValueError("--rth and --box describe the self-heating: add --self-heating")
        return {}
    return dict(self_heating=True, heat_options=dict(width=getattr(a, "heat_width", 1e-4),
                                                     k_si=getattr(a, "k_si", 1.48), box=box, rth=rth))


def heat_point(d) -> dict:
    """pmmd.heat.report of the present solution, with the map (x from the source junction and depth in nm) and
    the heat released per nm along x."""
    from .heat import report
    th = d.thermal
    return dict(report(d), T=d.T_map.copy(), x=(th.x - d.xs) * 1e7, y=th.y * 1e7,
                line=0.1 * d.heat.sum(axis=1) / (th.wx * 1e7))


def device_kwargs(a) -> dict:
    """MOS2D/DD2D keyword arguments for the device and doping options."""
    _no_templates(a)
    layers = gate_layers(a)
    # cv --variant may set a metal gate under a common --poly-doping; everywhere else that is an error
    pn, pt = poly_gate(a, strict=getattr(a, "command", None) != "cv")
    return dict(quantum=getattr(a, "quantum", False), poly_n=pn, poly_type=pt if pn else None,
                L=a.L, stack=[(k, th) for _, k, th in layers], Na=a.Na, xj=a.xj, Nsd=a.Nsd, T=a.T,
                phi_m=gate_phi_m(a),
                qf=getattr(a, "qf", 0.0), dit=getattr(a, "dit", 0.0),
                body_type=getattr(a, "body_type", None), doping=list(getattr(a, "dope", None) or []),
                polarity=polarity_of(a),
                refine=not getattr(a, "no_refine", False),
                depth=getattr(a, "depth", 120e-7), lsd=getattr(a, "lsd", 40e-7), ov=getattr(a, "ov", 3e-7),
                sig=getattr(a, "sd_sigma", 3e-7))


def make_device(a, **override):
    from .doping import depletion_width_max
    from .solvers import DD2D
    resolve_type(a)
    kw = dict(device_kwargs(a), mu0=a.mu0, vsat=a.vsat, hc=GRIDS[a.grid], mobility=a.mobility, ecrit=a.ecrit,
              **heat_kwargs(a))
    vbs = override.pop("vbs", a.vbs)
    kw.update(override)
    d = DD2D(**kw)
    d.vb = float(vbs)                 # body bias held for every point of the run
    if d.body_type == "n":           # the body of the (mirrored) device has the source/drain type
        sd, other = ("n+", "n") if d.polarity == "n" else ("p+", "p")
        _warn_once("ntype", f"{other}-type body under {sd} source and drain: they are not isolated by a "
                            f"junction (for a {'p' if d.polarity == 'n' else 'n'}-MOSFET use --type "
                            f"{'p' if d.polarity == 'n' else 'n'}); use the results with care")
    if d.grid_unresolved:
        ax, lo, hi, err = max(d.grid_unresolved, key=lambda u: u[3])
        _warn_once(("grid", len(d.grid_unresolved)), f"the grid cannot resolve a doping profile at {ax} = "
                   f"{lo * 1e7:.2f}-{hi * 1e7:.2f} nm (error {err:.2f} decades, {len(d.grid_unresolved)} interval(s)); "
                   "the profile is narrower than the finest refinement spacing (0.25 nm): widen it")
    ic = int(np.argmin(np.abs(d.x - 0.5 * (d.xs + d.xd))))
    na_min = float(d.na[ic, d.j0:].min())             # lightest acceptor doping under the channel
    if d.body_type != "n" and na_min > 0:
        w = depletion_width_max(na_min, d.vt, d.ni, max(-float(vbs), 0.0))
        if w > 0.8 * d.depth:
            _warn_once(("depth", na_min, d.depth), f"maximum depletion width {w * 1e7:.0f} nm is close to the "
                       "simulated "
                       f"depth {d.depth * 1e7:.0f} nm (bottom contact distorts the result); use --depth "
                       f"{max(2 * w, 1.5 * d.depth) * 1e7:.0f}nm")
    return d


def no_p_type(a, cmd: str) -> None:
    if polarity_of(a) == "p":
        raise ValueError(f"'{cmd}' is not available for --type p yet (its fields and band edges are drawn "
                         "for electrons); use idvg, idvd, extract, sweep, compare or variation")


def _heat_text(a) -> str:
    if getattr(a, "rth", None) is not None:
        return f", self-heating (R_th = {a.rth:g} K um/mW)"
    return ", self-heating" + (f" ({a.box * 1e7:g} nm buried oxide)" if getattr(a, "box", None) else "")


def describe(a) -> str:
    resolve_type(a)
    vs = "none" if a.vsat is None else f"{a.vsat:g} cm/s"
    pm = gate_phi_m(a)
    extra = ((f", T = {a.T:g} K" if a.T != 300 else "") + (f", phi_m = {pm:g} eV" if pm is not None else "")
             + (f", Q_f = {a.qf:g} cm^-2" if getattr(a, "qf", 0) else "")
             + (f", D_it = {a.dit:g} cm^-2 eV^-1" if getattr(a, "dit", 0) else "")
             + (f", poly gate {a.poly_doping:g} cm^-3" if getattr(a, "poly_doping", None) else "")
             + (", quantum" if getattr(a, "quantum", False) else "")
             + (_heat_text(a) if getattr(a, "self_heating", False) else "")
             + (f", V_BS = {a.vbs:g} V" if a.vbs else "")
             + (f", depth = {a.depth * 1e7:g} nm" if abs(getattr(a, "depth", 120e-7) - 120e-7) > 1e-12 else "")
             + "".join(f", {lab} = {getattr(a, k) * 1e7:g} nm" for k, lab, dflt in
                       (("lsd", "l_sd", 40e-7), ("ov", "overlap", 3e-7), ("sd_sigma", "sigma_sd", 3e-7))
                       if abs(getattr(a, k, dflt) - dflt) > 1e-12)
             + (f", doping type = {a.doping_type}" if getattr(a, "doping_type", None) else "")
             + "".join(f", + {_dope_text(p)}" for p in (getattr(a, "dope", None) or [])))
    p_type = polarity_of(a) == "p"
    bt = getattr(a, "body_type", None) or ("n" if p_type else "p")
    body = ("N_a" if bt == "p" else "N_d") + ("" if (bt == "p") != p_type else f" ({bt}-type body)")
    return ("p-MOSFET, " if p_type else "") + (
            f"L = {a.L * 1e7:g} nm, {stack_text(gate_layers(a))}, {body} = {a.Na:.2g} cm^-3, "
            f"x_j = {a.xj * 1e7:g} nm{extra}, "
            f"mu0 = {a.mu0:g} cm^2/Vs, v_sat = {vs}, mobility = {a.mobility}"
            + (f" (E_c = {a.ecrit:.3g} V/cm)" if a.mobility in ("field", "full") else "") + f", grid = {a.grid}")


# ------------------------------------------------------------------ output helpers
def out_dir(a, cmd: str) -> pathlib.Path:
    d = a.out or pathlib.Path("sim-results") / f"{cmd}_{datetime.datetime.now():%Y%m%d_%H%M%S}"
    d.mkdir(parents=True, exist_ok=True)
    return d


RUN = {}
ARGV: list[str] = []


def write_doping(d: pathlib.Path, a, show: bool = True) -> None:
    """doping.csv (vertical cut at the channel centre, lateral cut at the surface) and doping.png;
    with ``show`` False the plot is saved but never opened by --show."""
    from .solvers.poisson2d_bulk import MOS2D
    try:
        m = MOS2D(**device_kwargs(a), hc=GRIDS[a.grid])
    except Exception as exc:  # noqa: BLE001 - the run itself will report a bad device
        LOG.warning("warning  doping output skipped: %s", exc)
        return
    ly, lm = m.metallurgical_length_profile()                 # junction distance at every depth
    lmet = m.metallurgical_length()
    if m.polarity == "p":            # the stored doping is the mirror image: show the real device
        m.nd, m.na, m.net = m.na, m.nd, -m.net
    i = int(np.argmin(np.abs(m.x - 0.5 * (m.xs + m.xd))))
    j0 = m.j0
    rows = [["vertical", (m.y[j] * 1e7), m.nd[i, j], m.na[i, j], m.net[i, j]] for j in range(j0, m.ny)]
    rows += [["lateral", (m.x[k] * 1e7), m.nd[k, j0], m.na[k, j0], m.net[k, j0]] for k in range(m.nx)]
    write_csv(d / "doping.csv", ["cut", "position_nm", "ND_cm3", "NA_cm3", "net_cm3"], rows)
    # the 2D doping of the silicon, for comparison plots (maps, cuts at any depth)
    write_csv(d / "lmet_depth.csv", ["depth_nm", "L_met_nm"],
              [(a_ * 1e7, b_ * 1e7) for a_, b_ in zip(ly, lm, strict=True) if np.isfinite(b_)])
    np.savez_compressed(d / "doping_map.npz", x_nm=m.x * 1e7, y_nm=(m.y[j0:] - m.y[j0]) * 1e7,
                        nd_cm3=m.nd[:, j0:], na_cm3=m.na[:, j0:])
    from .logs import event
    ys = m.y[j0:] - m.y[j0]                           # doses in the channel centre, above the body doping
    body_p = m.body_type_real != "n"
    dose_p = float(np.trapezoid(m.na[i, j0:] - (a.Na if body_p else 0.0), ys))
    dose_n = float(np.trapezoid(m.nd[i, j0:] - (0.0 if body_p else a.Na), ys))
    dose_p, dose_n = (0.0 if abs(v) < 1e8 else v for v in (dose_p, dose_n))   # round-off -> 0
    event(LOG, logging.INFO, "doping", profiles=" + ".join(p.describe() for p in m.doping),
          net_centre_surface=float(f"{m.net[i, j0]:.4g}"), L_gate_nm=round(m.gate_length * 1e7, 3),
          L_met_nm=round(lmet * 1e7, 3), xj_nm=round(a.xj * 1e7, 3),
          dose_p_cm2=float(f"{dose_p:.4g}"), dose_n_cm2=float(f"{dose_n:.4g}"))
    if a.no_plot:
        return
    plt, ieee = figure()
    fig, ax = plt.subplots(1, 4, figsize=ieee.figsize(2, 0.34), gridspec_kw=dict(width_ratios=[1.3, 1.3, 1, 1]))
    ax = [ax[0], ax[2], ax[3], ax[1]]                 # (a) net, (d) N_A next to it, then the cuts
    X, Y = m.X[:, j0:] * 1e7, m.Y[:, j0:] * 1e7
    net = m.net[:, j0:]
    sl = np.sign(net) * np.log10(np.maximum(np.abs(net), 1e10) / 1e10)
    lim = max(np.abs(sl).max(), 1)
    pc = ax[0].pcolormesh(X, Y, sl, cmap="RdBu_r", vmin=-lim, vmax=lim, shading="auto", rasterized=True)
    ax[0].contour(X, Y, net, levels=[0], colors="k", linewidths=0.6)
    ax[0].invert_yaxis(); ax[0].set_xlabel("x (nm)"); ax[0].set_ylabel("depth y (nm)")
    ax[0].set_title("(a) net doping (red n, blue p); line = junction", fontsize=6)
    cb = fig.colorbar(pc, ax=ax[0], pad=0.02)
    cb.set_label(r"sign $\cdot$ log$_{10}$(|net| / $10^{10}$ cm$^{-3}$)", fontsize=5)
    pt = m.polarity == "p"           # the body dopant alone (acceptors, donors for a p-MOSFET): implants show up
    na = np.log10(np.maximum((m.nd if pt else m.na)[:, j0:], 1e15))
    lo, hi = np.percentile(na, 1), max(na.max(), np.percentile(na, 1) + 0.5)
    pa = ax[3].pcolormesh(X, Y, na, cmap="viridis", vmin=lo, vmax=hi, shading="auto", rasterized=True)
    ax[3].contour(X, Y, net, levels=[0], colors="w", linewidths=0.5)
    ax[3].invert_yaxis(); ax[3].set_xlabel("x (nm)")
    ax[3].set_title(f"(b) {'donors $N_D$' if pt else 'acceptors $N_A$'} (implants, pockets)", fontsize=6)
    cb = fig.colorbar(pa, ax=ax[3], pad=0.02)
    cb.set_label(f"log$_{{10}}$ {'$N_D$' if pt else '$N_A$'} (cm$^{{-3}}$)", fontsize=5)
    for k, (pos, cut, lab) in enumerate((((m.y[j0:]) * 1e7, (m.nd[i, j0:], m.na[i, j0:]), "depth y (nm)"),
                                          (m.x * 1e7, (m.nd[:, j0], m.na[:, j0]), "x (nm)")), start=1):
        ax[k].semilogy(pos, np.maximum(cut[0], 1e10), label="$N_D$")
        ax[k].semilogy(pos, np.maximum(cut[1], 1e10), label="$N_A$")
        ax[k].set_ylim(1e14, 1e21); ax[k].set_xlabel(lab); ax[k].legend(fontsize=5)
    ax[1].set_ylabel(r"concentration (cm$^{-3}$)")
    ax[1].set_title(f"(c) mid-channel, x = {m.x[i] * 1e7:.0f} nm", fontsize=6)
    ax[2].axvspan((m.xs - m.ov) * 1e7, (m.xd + m.ov) * 1e7, color="0.85", lw=0, zorder=0, label="gate")
    ax[2].legend(fontsize=5)
    ax[2].set_title(f"(d) surface: $L_{{gate}}$ {m.gate_length * 1e7:.0f} nm,\n"
                    f"$L_{{met}}$ = {lmet * 1e7:.1f} nm", fontsize=6)
    fig.tight_layout(); save_fig(fig, d / "doping.png")
    if not show or not SHOW.get("backend"):      # with --show the figure stays open in its own window
        plt.close(fig)


def start_log(d: pathlib.Path, cmd: str, a, doping: bool = True) -> None:
    """Start the run log: logs/pmmd/<cmd>_<time>_<id>.log (+ .jsonl) and <results>/run.log;
    with ``doping``, doping.csv and doping.png of the device."""
    from . import logs
    details = {"device": describe(a), "output": str(d)}
    path = logs.enable(cmd.replace(" ", "_"), level=a.log_level, base=a.log_dir, subdir="pmmd",
                       command="pmmd " + " ".join(ARGV), details=details)
    logs.add_file(d / "run.log")
    logs.set_output(d)
    RUN.update(log=path, out=d)
    if doping:
        write_doping(d, a)


def write_csv(path: pathlib.Path, header: list[str], rows) -> None:
    from .polarity import csv_header
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(csv_header(header))
        for r in rows:
            w.writerow([f"{v:.6g}" if isinstance(v, (float, np.floating)) else v for v in r])


I_FLOOR = 1e-9         # uA/um: below this a simulated current is numerical noise (not drawn)


def above_floor(i):
    """Currents with the values at or below I_FLOOR (noise, zero, negative) as nan, so a log
    plot does not draw a false plateau there."""
    i = np.asarray(i, dtype=float)
    return np.where(i > I_FLOOR, i, np.nan)


def mark_floor(ax, *curves) -> None:
    """A dotted line at I_FLOOR when some point of the curves was hidden by above_floor."""
    if any(np.any(np.asarray(c, dtype=float) <= I_FLOOR) for c in curves):
        ax.axhline(I_FLOOR, color="0.6", lw=0.5, ls=":")
        ax.annotate("numerical floor", (0.02, I_FLOOR), xycoords=("axes fraction", "data"), fontsize=5,
                    color="0.5", va="bottom")


def table(header: list[str], rows, fmt: list[str]) -> str:
    cells = [[f.format(v) if isinstance(v, (int, float, np.floating)) else str(v) for v, f in zip(r, fmt, strict=True)]
             for r in rows]
    w = [max(len(h), *(len(c[i]) for c in cells)) for i, h in enumerate(header)]
    line = "  ".join(h.rjust(w[i]) for i, h in enumerate(header))
    return "\n".join([line, "-" * len(line)] + ["  ".join(c[i].rjust(w[i]) for i in range(len(w))) for c in cells])


SUMMARY_KEY = ["variant", "status", "time (s)", "L_met (nm)", "V_t,lin (V)", "SS (mV/dec)", "DIBL (mV/V)",
               "I_on (uA/um)", "I_off (uA/um)", "I_on,iso (uA/um)", "phi_m (eV)", "g_m,max (uS/um)",
               "gain g_m/g_ds (V/V)", "f_T (GHz)"]


def fitted_table(header: list[str], rows, fmt: list[str], wide: bool = False) -> str:
    """table() limited to the terminal width: the key columns (SUMMARY_KEY) first, then the others
    while they fit, in their original order; all of them with ``wide``. A note says how many
    columns were left out (they are all in the CSV)."""
    import shutil
    width = shutil.get_terminal_size((160, 24)).columns
    full = table(header, rows, fmt)
    if wide or max(len(ln) for ln in full.split("\n")) <= width:
        return full
    cells = [[f.format(v) if isinstance(v, (int, float, np.floating)) else str(v) for v, f in zip(r, fmt, strict=True)]
             for r in rows]
    w = [max(len(h), *(len(c[i]) for c in cells)) + 2 for i, h in enumerate(header)]
    order = [header.index(h) for h in SUMMARY_KEY if h in header]
    order += [i for i in range(len(header)) if i not in order]
    keep, used = [], 0
    for i in order:
        if used + w[i] <= width or len(keep) < 2:
            keep.append(i); used += w[i]
    keep.sort()
    out = table([header[i] for i in keep], [[r[i] for i in keep] for r in rows], [fmt[i] for i in keep])
    left = len(header) - len(keep)
    return out + (f"\n({left} more column(s) in summary.csv; --wide prints them all)" if left else "")


def say(text: str = "") -> None:
    from .polarity import text as relabel
    print(relabel(text), flush=True)


def solve_point(d, vg, vd):
    d.solve_dd(vg, vd)                       # the solver logs the bias_point event
    if not d.converged:
        say(f"  warning: not converged at V_GS = {vg:.3f} V, V_DS = {vd:.3f} V; use smaller voltage steps")
    return d.drain_current() * UA_PER_UM


FC_PER_UM = 1e11            # C/cm (charge per cm of width) -> fC/um


def transfer(a, vgs, vds, qg: list | None = None, ok: list | None = None, probe: dict | None = None,
             ig: list | None = None, gen: list | None = None, heat: list | None = None):
    """I_D (uA/um) along V_GS; appends the gate charge (fC/um) at each point to ``qg`` and whether
    the point is above the numerical current floor (continuity error below CONT_ERR_WARN) to ``ok``.
    With ``probe``, the depth profile of the current at V_GS = 0 (the off-state leakage path,
    DD2D.current_depth) and the L_met at its mean depth are stored in it. ``ig`` collects the gate
    leakage of each point (gate_leak) when --gate-leakage is on, ``gen`` GIDL and SRH (drain_leak)
    when --gidl is on, ``heat`` the temperatures (heat_point) when --self-heating is on."""
    leak = ig is not None and getattr(a, "gate_leakage", False)
    d = make_device(a)
    out = []
    for v in vgs:
        out.append(solve_point(d, v, vds))
        if probe is not None and abs(v) < 1e-9:
            c = d.current_depth()
            probe.update(c, lmet_leak=d.metallurgical_length_at(c["y_mean"]))
        if qg is not None:
            qg.append(d.gate_charge() * FC_PER_UM)
        if ok is not None:
            ok.append(d.continuity_error() <= d.CONT_ERR_WARN)
        if leak:
            ig.append(gate_leak(d, a))
        if gen is not None and getattr(a, "gidl", False):
            gen.append(drain_leak(d, a))
        if heat is not None and d.thermal is not None:
            heat.append(heat_point(d))
    return np.array(out)


def output(a, vds, vg, qg: list | None = None, ig: list | None = None, heat: list | None = None):
    """I_D (uA/um) along V_DS; appends the gate charge (fC/um) at each point to ``qg`` if given."""
    d = make_device(a)
    out = []
    for v in vds:
        out.append(solve_point(d, vg, v))
        if qg is not None:
            qg.append(d.gate_charge() * FC_PER_UM)
        if ig is not None and getattr(a, "gate_leakage", False):
            ig.append(gate_leak(d, a))
        if heat is not None and d.thermal is not None:
            heat.append(heat_point(d))
    return np.array(out)


def write_gate_current(d, name: str, x, i_d, ig, xname: str = "VGS_V") -> None:
    """CSV of the gate leakage along one curve."""
    from .igcmd import HEADER, rows_of
    write_csv(d / name, [xname] + HEADER[1:], rows_of(x, i_d, ig))


SHOW: dict = {}             # {"backend": str | None, "reason": str} when --show is active


def figure():
    import matplotlib
    if not SHOW.get("backend"):
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from . import plotting
    plotting.use()
    return plt, plotting.ieee                        # ieee: the column widths, for both styles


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
def _hot_text(heat) -> str:
    if not heat:
        return ""
    q = max(heat, key=lambda u: u["t_peak"])
    return f"; hottest bias: channel {q['t_channel']:.1f} K, peak {q['t_peak']:.1f} K, {q['power']:.3g} mW/um"


def cmd_idvg(a) -> int:
    d = out_dir(a, "idvg"); start_log(d, "idvg", a)
    say(f"I_D-V_GS  |  {describe(a)}")
    curves, charges, leak, born, hot = {}, {}, {}, {}, {}
    if a.gate_leakage:
        tunnel_layers(a)                                # barriers known? before the simulation
    for vd in a.vds:
        t0 = time.perf_counter()
        charges[vd], leak[vd], born[vd], hot[vd] = [], [], [], []
        curves[vd] = transfer(a, a.vgs, vd, charges[vd], ig=leak[vd], gen=born[vd], heat=hot[vd])
        if a.gidl:
            write_csv(d / f"gidl_VDS_{vd:g}V.csv", ["VGS_V", "GIDL_uA_per_um", "SRH_uA_per_um"],
                      [[v, q["i_gidl"], q["i_srh"]] for v, q in zip(a.vgs, born[vd], strict=True)])
        if a.gate_leakage:
            write_gate_current(d, f"gate_current_VDS_{vd:g}V.csv", a.vgs, curves[vd], leak[vd])
        say(f"  V_DS = {vd:g} V: {len(a.vgs)} points in {time.perf_counter() - t0:.1f} s" + _hot_text(hot[vd]))
    rows = [[v] + [curves[vd][k] for vd in a.vds] for k, v in enumerate(a.vgs)]
    hdr = ["VGS_V"] + [f"ID_uA_per_um_VDS_{vd:g}V" for vd in a.vds]
    write_csv(d / "idvg.csv", hdr, rows)
    if len(a.vgs) >= 2:
        for vd in a.vds:
            write_csv(d / f"small_signal_VDS_{vd:g}V.csv",
                      *small_signal_table(a.vgs, curves[vd], np.array(charges[vd]), vd))
    if a.gate_leakage:                                  # shown in the console table; its own CSV files
        rows = [r + [leak[vd][k]["ig"] for vd in a.vds] for k, r in enumerate(rows)]
    if a.gidl:
        rows = [r + [born[vd][k]["i_gidl"] + born[vd][k]["i_srh"] for vd in a.vds] for k, r in enumerate(rows)]
    say(); say(table(["V_GS (V)"] + [f"I_D @ {vd:g} V (uA/um)" for vd in a.vds]
                     + [f"I_G @ {vd:g} V (uA/um)" for vd in a.vds if a.gate_leakage]
                     + [f"GIDL + SRH @ {vd:g} V" for vd in a.vds if a.gidl], rows,
                     ["{:.3f}"] + ["{:.4g}"] * (len(rows[0]) - 1)))
    if not a.no_plot:
        plt, ieee = figure()
        fig, ax = plt.subplots(1, 2, figsize=ieee.figsize(2, 0.38))
        for vd in a.vds:
            ln, = ax[0].semilogy(a.vgs, curves[vd], label=f"$V_{{DS}}$ = {vd:g} V")
            if a.gate_leakage:
                ax[0].semilogy(a.vgs, np.abs([q["ig"] for q in leak[vd]]), ls=":", color=ln.get_color(),
                               label="$|I_G|$")
            if a.gidl:
                ax[0].semilogy(a.vgs, np.maximum([q["i_gidl"] + q["i_srh"] for q in born[vd]], 1e-14), ls="-.",
                               color=ln.get_color(), label="GIDL + SRH")
            ax[1].plot(a.vgs, curves[vd], label=f"$V_{{DS}}$ = {vd:g} V")
        for x in ax:
            x.set_xlabel("$V_{GS}$ (V)"); x.set_ylabel(r"$I_D$ ($\mu$A/$\mu$m)"); x.legend()
        lay = gate_layers(a)
        ox = (f"$t_{{ox}}$ = {lay[0][2] * 1e7:g} nm" if len(lay) == 1 and lay[0][0] == "SiO2"
              else f"EOT = {eot_of(lay) * 1e7:.3g} nm")
        fig.suptitle(f"L = {a.L * 1e7:g} nm, {ox}", fontsize=8)
        fig.tight_layout(); save_fig(fig, d / "idvg.png")
    say(); say(f"results: {d}")
    return 0


def cmd_idvd(a) -> int:
    d = out_dir(a, "idvd"); start_log(d, "idvd", a)
    say(f"I_D-V_DS  |  {describe(a)}")
    curves = {}
    for vg in a.vgs:
        t0 = time.perf_counter()
        leak, hot = [], []
        curves[vg] = output(a, a.vds, vg, ig=leak, heat=hot)
        if a.gate_leakage:
            write_gate_current(d, f"gate_current_VGS_{vg:g}V.csv", a.vds, curves[vg], leak, "VDS_V")
        say(f"  V_GS = {vg:g} V: {len(a.vds)} points in {time.perf_counter() - t0:.1f} s"
            + (f"; I_G = {leak[-1]['ig']:.3g} uA/um at V_DS = {a.vds[-1]:g} V" if a.gate_leakage else "")
            + _hot_text(hot))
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
        fig.tight_layout(); save_fig(fig, d / "idvd.png")
    say(); say(f"results: {d}")
    return 0


def _grid(vdd: float, step: float) -> np.ndarray:
    """0 .. V_DD in steps of ``step`` (V_DD always included)."""
    v = voltages(f"0:{vdd}:{step}")
    return v if abs(v[-1] - vdd) < 1e-9 else np.append(v, vdd)


def iv_table(a, vg, vd) -> np.ndarray:
    """I (uA/um) on the grid vg x vd with one device, walked in a zig-zag (V_D up at one V_G, down
    at the next), so every bias step is small and starts from the last solution."""
    d = make_device(a)
    i = np.empty((len(vg), len(vd)))
    for k, g in enumerate(vg):
        for j in (range(len(vd)) if k % 2 == 0 else range(len(vd) - 1, -1, -1)):
            i[k, j] = solve_point(d, g, vd[j])
    return i


INVERTER_FIXED = ("--type", "--gate", "--phi-m", "--mu0", "--vsat", "--ecrit", "--body-type")


def cmd_inverter(a) -> int:
    """CMOS inverter: I-V tables of the n- and p-MOSFET, then V_out(V_in) from I_n = I_p."""
    import copy
    from . import inverter as inv
    given = [o for o in INVERTER_FIXED if any(t == o or t.startswith(o + "=") for t in ARGV)]
    if given:
        raise ValueError(f"inverter: {', '.join(given)} cannot be used; each device takes the defaults of its "
                         "type (electrons / holes, n+ / p+ poly) and the gates are set by --vt-target "
                         "(default 0.3 V for both) or --default-gates")
    ratios = inv.parse_ratios(a.wp_wn)
    spread = inv.parse_sigma(a.sigma_vt) if a.sigma_vt else None
    if spread and a.samples < 2:
        raise ValueError("inverter: -n must be at least 2")
    vdd = a.vdd
    if not 0.1 <= vdd <= 3.0:
        raise ValueError(f"--vdd must be within 0.1..3 V, got {vdd:g}")
    d = out_dir(a, "inverter"); start_log(d, "inverter", a, doping=False)
    devs = {}
    for t in ("n", "p"):
        b = copy.copy(a)
        b.polarity, b.mu0, b.vsat, b.ecrit, b.body_type = t, None, "auto", None, None
        b.von, b.vds_sat = vdd, vdd
        resolve_type(b)
        devs[t] = b
    say(f"CMOS inverter  |  V_DD = {vdd:g} V  |  {describe(devs['n'])}")
    if a.tables:
        src = pathlib.Path(a.tables)
        tabs = {t: inv.read_table(src / f"{'n' if t == 'n' else 'p'}mos_table.csv") for t in ("n", "p")}
        say(f"  I-V tables from {src} (no new simulation; device options are not used)")
        gates = {t: None for t in ("n", "p")}
    else:
        gates = {}
        for t in ("n", "p"):
            name = "n-MOSFET" if t == "n" else "p-MOSFET"
            if not a.default_gates:
                say(f"  {name}: V_t matching")
                devs[t] = tune_work_function(devs[t], a.vt_target)
            gates[t] = phi_m_of(devs[t])
            (d / f"{t}mos").mkdir(exist_ok=True)
            write_doping(d / f"{t}mos", devs[t], show=False)      # saved, not opened by --show
        vg, vd = _grid(vdd, a.table_vg_step), _grid(vdd, a.table_vd_step)
        t0 = time.perf_counter()
        par = a.jobs > 1 and "fork" in __import__("multiprocessing").get_all_start_methods()
        say(f"  I-V tables: {len(vg)} x {len(vd)} points per device"
            + (", both devices at once (2 processes)" if par else "") + " ...")
        if par:
            import multiprocessing
            with multiprocessing.get_context("fork").Pool(2) as pool:
                arrays = pool.starmap(iv_table, [(devs[t], vg, vd) for t in ("n", "p")])
        else:
            arrays = [iv_table(devs[t], vg, vd) for t in ("n", "p")]
        tabs = {}
        for t, i in zip(("n", "p"), arrays, strict=True):
            i[:, 0] = 0.0                                   # V_D = 0: no current (round-off)
            tabs[t] = inv.Table(vg, vd, np.maximum(i, 0.0))
            inv.write_table(d / f"{t}mos_table.csv", tabs[t], p_type=t == "p")
        say(f"  tables done in {time.perf_counter() - t0:.0f} s (saved: reuse them with --tables {d})")
    tn, tp = tabs["n"], tabs["p"]
    r_sym = inv.symmetric_ratio(tn, tp, vdd)
    vin = _grid(vdd, a.vin_step)
    results = []
    for r in ratios:
        rr = r_sym if r == "auto" else float(r)
        vi, vo, isc = inv.vtc(tn, tp, vdd, rr, vin)
        m = inv.metrics(vi, vo, isc, vdd, vm=inv.switching_point(tn, tp, vdd, rr))
        m.update(wp_wn=rr, auto=r == "auto", vout=vo, gain=np.gradient(vo, vi), isc=isc * a.wn)
        m["isc_max"] *= a.wn
        results.append(m)
    from .logs import event
    for m in results:
        event(LOG, logging.INFO, "inverter", vdd=vdd, wp_wn=round(m["wp_wn"], 4), vm=round(m["vm"], 4),
              vil=m["vil"], vih=m["vih"], nml=m["nml"], nmh=m["nmh"], gain_max=round(m["gain_max"], 3),
              isc_max_uA=float(f"{m['isc_max']:.4g}"))
    hdr = ["VIN_V"]
    cols = [vin]
    for m in results:
        tag = "auto" if m["auto"] else f"{m['wp_wn']:.3g}"
        hdr += [f"VOUT_V_wpwn_{tag}", f"gain_wpwn_{tag}", f"ISC_uA_wpwn_{tag}"]
        cols += [m["vout"], m["gain"], m["isc"]]
    write_csv(d / "inverter.csv", hdr, list(zip(*cols, strict=True)))
    keys = [("wp_wn", "W_p/W_n", ""), ("vm", "V_M", "V"), ("vil", "V_IL", "V"), ("vih", "V_IH", "V"),
            ("voh", "V_OH", "V"), ("vol", "V_OL", "V"), ("nml", "NM_L", "V"), ("nmh", "NM_H", "V"),
            ("gain_max", "peak gain |dV_out/dV_in|", ""), ("isc_max", "peak short-circuit current", "uA")]
    write_csv(d / "inverter_summary.csv",
              ["quantity", "unit"] + ["wpwn_auto" if m["auto"] else f"wpwn_{m['wp_wn']:.4g}" for m in results],
              [[k, u] + [m[k] for m in results] for k, _, u in keys])
    say()
    if gates["n"] is not None:
        say(f"  gates: n-MOSFET phi_m = {gates['n']:.3f} eV, p-MOSFET phi_m = {gates['p']:.3f} eV"
            + ("" if a.default_gates else f" (|V_t,lin| = {a.vt_target:g} V for both)"))
    say(f"  W_p/W_n for V_M = V_DD/2: {r_sym:.3f}   (W_n = {a.wn:g} um)")
    say()
    say(table(["quantity"] + [f"W_p/W_n = {m['wp_wn']:.3g}" + (" (auto)" if m["auto"] else "") for m in results],
              [[f"{lab} ({u})" if u else lab] + [m[k] for m in results] for k, lab, u in keys[1:]],
              ["{}"] + ["{:.4g}"] * len(results)))
    if spread:
        _inverter_spread(a, d, tn, tp, vdd, results[0]["wp_wn"], spread)
    if any(not np.isfinite(m["nml"]) for m in results):
        say("  warning: the gain never reaches 1 for some W_p/W_n: no regenerative region, no noise margins "
            "(V_DD too low against V_t?)")
    if not a.no_plot:
        plt, ieee = figure()
        fig, ax = plt.subplots(1, 3, figsize=ieee.figsize(2, 0.36))
        for m in results:
            lab = f"{m['wp_wn']:.3g}" + (" (auto)" if m["auto"] else "")
            ln, = ax[0].plot(vin, m["vout"], label=lab)
            ax[0].plot([m["vm"]], [m["vm"]], "o", ms=3, color=ln.get_color())
            if np.isfinite(m["vil"]):
                ax[0].plot([m["vil"], m["vih"]], [m["voh"], m["vol"]], "x", ms=4, color=ln.get_color())
            ax[1].plot(vin, -m["gain"], color=ln.get_color())
            ax[2].plot(vin, m["isc"], color=ln.get_color())
        ax[0].plot([0, vdd], [0, vdd], color="0.6", lw=0.5, ls=":")
        ax[0].set_xlabel("$V_{in}$ (V)"); ax[0].set_ylabel("$V_{out}$ (V)")
        ax[0].legend(title="$W_p/W_n$", fontsize=5, title_fontsize=5)
        ax[0].set_title("(a) VTC: o $V_M$, x $V_{IL}$ / $V_{IH}$", fontsize=6)
        ax[1].set_xlabel("$V_{in}$ (V)"); ax[1].set_ylabel(r"$-dV_{out}/dV_{in}$")
        ax[1].axhline(1, color="0.6", lw=0.5, ls=":"); ax[1].set_title("(b) gain", fontsize=6)
        ax[2].set_xlabel("$V_{in}$ (V)"); ax[2].set_ylabel(r"$I_{sc}$ ($\mu$A)")
        ax[2].set_title(f"(c) short-circuit current, $W_n$ = {a.wn:g} $\\mu$m", fontsize=6)
        for x in ax:
            x.set_xlim(0, vdd)
        fig.suptitle(f"CMOS inverter, L = {a.L * 1e7:g} nm, $V_{{DD}}$ = {vdd:g} V", fontsize=8)
        fig.tight_layout(); save_fig(fig, d / "inverter.png")
    say(); say(f"results: {d}")
    return 0


def _inverter_spread(a, d, tn, tp, vdd, ratio, spread):
    """Random V_t of both transistors: spread of V_M, noise margins and drive."""
    from . import inverter as inv
    r = inv.spread(tn, tp, vdd, ratio, *spread, a.samples, a.seed)
    lab = [("vm", "V_M", "V", 1), ("nml", "NM_L", "V", 1), ("nmh", "NM_H", "V", 1),
           ("t_fall", "falling delay / nominal", "", 1), ("t_rise", "rising delay / nominal", "", 1)]
    rows = [[f"{n} ({u})" if u else n, r["nominal"][k], np.nanmean(r[k]), np.nanstd(r[k], ddof=1), np.nanmin(r[k]),
             np.nanmax(r[k])] for k, n, u, _ in lab]
    hdr = ["quantity", "nominal", "mean", "sigma", "min", "max"]
    say(); say(f"random V_t, sigma = {1e3 * spread[0]:g} mV (n), {1e3 * spread[1]:g} mV (p), {a.samples} inverters, "
               f"W_p/W_n = {ratio:.3g}:")
    say(table(hdr, rows, ["{}"] + ["{:.4g}"] * 5))
    say(f"  sigma V_M from the formula sqrt(s_n^2 + s_p^2) / 2: "
        f"{1e3 * np.hypot(*spread) / 2:.2f} mV (equal strengths)")
    if r["failed"]:
        say(f"  {r['failed']} of {a.samples} inverters have no noise margin (the gain never reaches 1)")
    write_csv(d / "inverter_spread.csv", hdr, rows)
    keys = ["dvt_n", "dvt_p", *(k for k, *_ in lab)]
    write_csv(d / "inverter_samples.csv", keys, list(zip(*(r[k] for k in keys), strict=True)))
    if a.no_plot:
        return
    plt, ieee = figure()
    fig, ax = plt.subplots(1, 3, figsize=ieee.figsize(2, 0.38))
    for o in r["vout"]:
        ax[0].plot(r["vin"], o, "-", color="C2", lw=0.4, alpha=0.35)
    ax[0].plot(r["vin"], r["nominal"]["vout"], "--", color="k", lw=1.2, label="nominal")
    ax[0].plot([], [], "--", color="C2", label=f"{len(r['vout'])} random")
    ax[0].legend(fontsize=5); ax[0].set_xlabel("$V_{in}$ (V)"); ax[0].set_ylabel("$V_{out}$ (V)")
    ax[0].set_title("(a) transfer curves", fontsize=7)
    ax[1].hist(1e3 * r["vm"], bins=25, color="C2", alpha=0.5, edgecolor="k", lw=0.4)
    ax[1].set_xlabel("$V_M$ (mV)"); ax[1].set_ylabel("inverters")
    ax[1].set_title(f"(b) $\\sigma(V_M)$ = {1e3 * np.std(r['vm'], ddof=1):.1f} mV", fontsize=7)
    ax[2].plot(1e3 * r["nml"], 1e3 * r["nmh"], "o", ms=2, ls="none", color="C1")
    ax[2].set_xlabel("$NM_L$ (mV)"); ax[2].set_ylabel("$NM_H$ (mV)"); ax[2].set_title("(c) noise margins", fontsize=7)
    fig.tight_layout(); save_fig(fig, d / "inverter_spread.png")


def tune_work_function(a, target: float, verbose: bool = True):
    """A copy of ``a`` with the gate work function that gives V_t,lin = target. The work function
    slides the transfer curve one-for-one along V_GS (also with Q_f and D_it, whose charge depends
    on the surface potential, not on V_G), so one extraction gives the shift needed."""
    import copy
    b = copy.copy(a)
    b.vt_target, b.iso_ioff = None, None
    pm0 = phi_m_of(a)
    r0, _ = figures_of_merit(b, verbose=False)
    at = getattr(a, "vt_at", "lin") or "lin"
    key = f"vt_{at}"
    if not np.isfinite(r0[key]):
        raise ValueError(f"--vt-target {target:g}: V_t,{at} of the untuned device was not found "
                         f"({r0.get('warning', 'no crossing of I_crit')})")
    pm = pm0 - vt_sign(a) * (r0[key] - target)          # p-MOSFET: |V_t| falls as phi_m rises
    b = copy.copy(a)
    b.phi_m, b.gate, b.vt_target = pm, None, None
    b.tuned_from = (pm0, r0[key])
    msg = (f"  --vt-target {target:g} V (V_t,{at}): it was {r0[key]:.4f} V with phi_m = {pm0:.3f} eV; "
           f"phi_m = {pm:.3f} eV gives the target (nearest gate: {nearest_gate(pm)})")
    if getattr(a, "snap_gate", False):                  # use the nearest real material instead
        name = min(GATES, key=lambda g: abs(GATES[g] - pm))
        b.phi_m = GATES[name]
        msg += (f"\n  --snap-gate: using {name} ({GATES[name]:.2f} eV): expected V_t,{at} = "
                f"{target + vt_sign(a) * (GATES[name] - pm):.3f} V")
    if verbose:
        say(msg)
    from .logs import event
    event(LOG, logging.INFO, "vt_target", target=target, at=at, phi_m_before=pm0, vt_before=float(r0[key]),
          phi_m=float(pm), phi_m_used=float(b.phi_m), nearest=nearest_gate(pm))
    return b


VT_MAX_FRACTION = 0.5       # a V_t,lin above this fraction of V_on gets a warning (little on-current)
PUNCH_DIBL = 0.3            # V/V: above this (or I_on/I_off below PUNCH_ON_OFF) a punch-through warning
PUNCH_ON_OFF = 100.0


def figures_of_merit(a, verbose: bool = True) -> tuple[dict, dict]:
    from .extract import figures_of_merit as fom
    target = getattr(a, "vt_target", None)
    if target is not None:
        a = tune_work_function(a, target, verbose)
    vgs = voltages(f"{a.vg_min}:{a.von}:{a.vg_step}") if a.von > a.vg_min else np.array([])
    if len(vgs) < 3:
        raise ValueError(f"the V_GS sweep --vg-min {a.vg_min:g} .. --von {a.von:g} in steps of {a.vg_step:g} V "
                         "has fewer than 3 points (--von must be above --vg-min)")
    qg_sat, qg_out, ok_lin, ok_sat, probe = [], [], [], [], {}
    leaking = getattr(a, "gate_leakage", False)
    if leaking:
        tunnel_layers(a)                                # barriers known? before the simulation
    ig_lin, ig_sat, gen_sat, hot = [], [], [], []
    lin = transfer(a, vgs, a.vds_lin, ok=ok_lin, ig=ig_lin)
    sat = transfer(a, vgs, a.vds_sat, qg_sat, ok=ok_sat, probe=probe, ig=ig_sat, gen=gen_sat, heat=hot)
    # a device that is still on at the lowest V_GS: extend the sweep down (0.1 V steps) until
    # both curves are below I_crit, or until --vg-floor
    floor = getattr(a, "vg_floor", -1.5)
    low = min(a.icrit, getattr(a, "iso_ioff", None) or a.icrit)     # both I_crit and the iso target
    while (lin[0] > a.icrit or sat[0] > low) and vgs[0] > floor + 1e-9:
        lo = max(vgs[0] - 0.3, floor)
        ext = np.round(np.arange(lo, vgs[0] - 1e-6, 0.1), 6)
        if verbose:
            what = "I_crit" if max(lin[0], sat[0]) > a.icrit else "the --iso-ioff target"
            say(f"  not off at V_GS = {vgs[0]:g} V (I_D = {max(lin[0], sat[0]):.3g} uA/um > {what}): "
                f"extending V_GS down to {ext[0]:g} V")
        ol, os_, q, gl, gs, gn = [], [], [], [], [], []
        lin = np.concatenate([transfer(a, ext, a.vds_lin, ok=ol, ig=gl), lin])
        sat = np.concatenate([transfer(a, ext, a.vds_sat, q, ok=os_, ig=gs, gen=gn), sat])
        ig_lin, ig_sat, gen_sat = gl + ig_lin, gs + ig_sat, gn + gen_sat
        vgs, ok_lin, ok_sat, qg_sat = np.concatenate([ext, vgs]), ol + ok_lin, os_ + ok_sat, q + qg_sat
    iso = iso_ioff(a, vgs, sat, np.array(ok_sat), verbose)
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
    res.update({k: v for k, v in iso.items() if k in ("i_on_iso", "dv_iso", "iso_ioff")})
    if "ioff_extrap_from" in res and verbose:
        say(f"  I_off at V_GS = 0 is below the current floor: extrapolated along the subthreshold slope "
            f"from V_GS = {res['ioff_extrap_from']:g} V")
    if leaking:
        ig = {k: np.array([q[k] for q in ig_sat]) for k in ("ig", "igd", "igcd")}
        res.update(ig_on=ig_lin[-1]["ig"], jg_on=ig_lin[-1]["j_mid"])
        if vgs[0] <= 1e-9 and "i_off" in res:
            res["ig_off"] = float(np.interp(0.0, vgs, ig["ig"]))
            res["ioff_total"] = float(res["i_off"] - np.interp(0.0, vgs, ig["igd"] + ig["igcd"]))
    if gen_sat and vgs[0] <= 1e-9 and "i_off" in res:
        gen = [float(np.interp(0.0, vgs, [q[k] for q in gen_sat])) for k in ("i_gidl", "i_srh")]
        res.update(igidl_off=gen[0], isrh_off=gen[1], ib_off=sum(gen),
                   ioff_total=res.get("ioff_total", float(res["i_off"])) + sum(gen))
    if hot:                                             # at V_on, saturation
        res.update(p_on=hot[-1]["power"], t_channel=hot[-1]["t_channel"], t_peak=hot[-1]["t_peak"])
    res["phi_m"] = phi_m_of(a)                                         # the gate stack used
    for k in ("qf", "dit"):
        if getattr(a, k, 0.0):
            res[k] = float(getattr(a, k))
    lay = gate_layers(a)
    if not (len(lay) == 1 and lay[0][0] == "SiO2"):
        res["eot"] = eot_of(lay) * 1e7                                 # nm, high-k or --eot runs
    if (np.isfinite(res["vt_lin"]) and res["vt_lin"] > VT_MAX_FRACTION * a.von
            and getattr(a, "tuned_from", None) is None):
        want = res["phi_m"] - vt_sign(a) * (res["vt_lin"] - 0.3)
        msg = (f"V_t,lin {res['vt_lin']:.3f} V leaves only {a.von - res['vt_lin']:.2f} V of overdrive at V_on = "
               f"{a.von:g} V: I_on will be low. For V_t = 0.3 V use phi_m = {want:.2f} eV (nearest: "
               f"{nearest_gate(want)}), --vt-target 0.3, or a lighter body")
        if verbose:
            say(f"  warning: {msg}")
        from .logs import event as _event
        _event(LOG, logging.WARNING, "low_overdrive", message=msg)
    if "y_mean" in probe:
        res.update(y_leak=probe["y_mean"] * 1e7, lmet_leak=probe["lmet_leak"] * 1e7)
    from .logs import event
    if not (np.isfinite(res["vt_lin"]) and np.isfinite(res["vt_sat"])):
        which = "linear" if not np.isfinite(res["vt_lin"]) else "saturation"
        if max(lin[0], sat[0]) > a.icrit:
            res["no_off_state"] = 1.0
            msg = (f"the device does not turn off: on the {which} curve I_D at V_GS = {vgs[0]:g} V is still "
                   f"{(lin if which == 'linear' else sat)[0]:.3g} uA/um > I_crit = {a.icrit:g} "
                   "(punch-through: body too light or channel too short); V_t, SS and DIBL are nan")
        else:
            res["no_on_state"] = 1.0
            msg = (f"the {which} curve never reaches I_crit = {a.icrit:g} uA/um up to V_GS = {vgs[-1]:g} V "
                   "(V_t above the sweep: raise --von); V_t, SS and DIBL are nan")
        res["warning"] = msg
        if verbose:
            say(f"  warning: {msg}")
        event(LOG, logging.WARNING, "no_off_state" if "no_off_state" in res else "no_on_state", message=msg,
              vg_min=float(vgs[0]), id_lin_min=float(lin[0]), id_sat_min=float(sat[0]))
    elif res["dibl"] > PUNCH_DIBL or res["on_off"] < PUNCH_ON_OFF:
        msg = (f"punch-through signature: DIBL {res['dibl'] * 1e3:.0f} mV/V, I_on/I_off {res['on_off']:.3g} "
               "(the drain controls the channel; body too light or channel too short)")
        if verbose:
            say(f"  warning: {msg}")
        event(LOG, logging.WARNING, "punch_through", message=msg)
    event(LOG, logging.INFO, "figures_of_merit",
          **{k: float(f"{v:.6g}") for k, v in res.items() if isinstance(v, float)})
    return res, dict(vgs=vgs, lin=lin, sat=sat, vds=vds, out=out, qg_sat=np.array(qg_sat),
                     ion_ioff=iso["curve"], probe=probe, ig_lin=ig_lin, ig_sat=ig_sat)


ISO_REACH = 1.0             # V: the furthest the saturation sweep is extended above --von for --iso-ioff


def _log_interp(x, xs, ys):
    return 10 ** np.interp(x, xs, np.log10(np.maximum(ys, 1e-300)))


def iso_ioff(a, vgs, sat, ok, verbose: bool = True) -> dict:
    """I_on at a fixed I_off (``--iso-ioff``, uA/um), as if the gate work function were shifted
    by dV so that I_D(V_GS = 0) = target: dV = V_GS where I_D,sat = target, I_on,iso =
    I_D,sat(V_on + dV). The saturation curve is extended above V_on when needed. Also the
    trade-off curve of the device, (dV, I_off(dV) = I(dV), I_on(dV) = I(V_on + dV)), over the
    simulated range ("curve")."""
    v, i = vgs[ok], sat[ok]
    target = getattr(a, "iso_ioff", None)
    out: dict = {}
    if target:
        nan = float("nan")
        out.update(iso_ioff=float(target), i_on_iso=nan, dv_iso=nan)
        if not (i.min() <= target <= i.max()):
            if verbose:
                say(f"  --iso-ioff {target:g} uA/um is outside the simulated off-state range "
                    f"[{i.min():.3g}, {i.max():.3g}]: I_on,iso is nan (lower --vg-min or change the target)")
        else:
            dv = float(np.interp(np.log10(target), np.maximum.accumulate(np.log10(np.maximum(i, 1e-300))), v))
            need = dv + a.von
            if need > a.von + ISO_REACH:
                if verbose:
                    say(f"  --iso-ioff {target:g} needs V_GS up to {need:.2f} V (more than {ISO_REACH:g} V above "
                        "V_on): I_on,iso is nan")
            else:
                need_top = max(need, a.von + (getattr(a, "span_up", 0.0) or 0.0))
                if need_top > v[-1] + 1e-9:
                    up = np.round(np.arange(v[-1] + a.vg_step, need_top + a.vg_step + 1e-9, a.vg_step), 6)
                    if verbose:
                        say(f"  --iso-ioff {target:g} uA/um: shift dV = {dv:+.3f} V, extending the saturation "
                            f"sweep up to {up[-1]:g} V")
                    v, i = np.concatenate([v, up]), np.concatenate([i, transfer(a, up, a.vds_sat)])
                out.update(dv_iso=dv, i_on_iso=float(_log_interp(need, v, i)))
    span = getattr(a, "span_up", 0.0) or 0.0
    if span > 0 and v[-1] < a.von + span - 1e-9:        # a longer trade-off curve (compare --fair)
        up = np.round(np.arange(v[-1] + a.vg_step, a.von + span + 1e-9, a.vg_step), 6)
        v, i = np.concatenate([v, up]), np.concatenate([i, transfer(a, up, a.vds_sat)])
    dvs = np.round(np.arange(v[0], v[-1] - a.von + 1e-9, a.vg_step), 6)
    out["curve"] = (dvs, _log_interp(dvs, v, i), _log_interp(dvs + a.von, v, i)) if len(dvs) else None
    return out


def write_tradeoff(d: pathlib.Path, data: dict, res: dict) -> None:
    """ion_ioff.csv (the device's I_on-I_off trade-off) and leakage_depth.csv (off-state current
    against depth at mid-channel)."""
    if data.get("ion_ioff") is not None:
        dv, ioff, ion = data["ion_ioff"]
        write_csv(d / "ion_ioff.csv", ["dV_V", "I_off_uA_per_um", "I_on_uA_per_um"],
                  zip(dv, ioff, ion, strict=True))
    p = data.get("probe") or {}
    if "y" in p:
        write_csv(d / "leakage_depth.csv", ["depth_nm", "current_uA_per_um_per_row"],
                  zip(p["y"] * 1e7, p["current"] * 1e2, strict=True))


FOM_ROWS = [("vt_lin", "V_t,lin (constant current)", "V", "{:.3f}", 1),
            ("vt_sat", "V_t,sat (constant current)", "V", "{:.3f}", 1),
            ("vt_maxgm", "V_t (max g_m, linear)", "V", "{:.3f}", 1),
            ("ss_lin", "SS (linear)", "mV/dec", "{:.1f}", 1e3),
            ("ss_sat", "SS (saturation)", "mV/dec", "{:.1f}", 1e3),
            ("dibl", "DIBL", "mV/V", "{:.1f}", 1e3),
            ("i_on", "I_on", "uA/um", "{:.4g}", 1),
            ("i_off", "I_off", "uA/um", "{:.3g}", 1),
            ("ioff_extrap_from", "I_off extrapolated along SS from V_GS", "V", "{:g}", 1),
            ("on_off", "I_on / I_off", "", "{:.3g}", 1),
            ("gm_max", "g_m,max (saturation)", "uS/um", "{:.4g}", 1),
            ("gm_id_max", "g_m/I_D max (saturation)", "1/V", "{:.3g}", 1),
            ("cgg_on", "C_gg at V_on (saturation)", "fF/um", "{:.4g}", 1),
            ("ft_on", "f_T at V_on", "GHz", "{:.4g}", 1),
            ("ft_max", "f_T,max", "GHz", "{:.4g}", 1),
            ("gds_sat", "g_ds (saturation)", "uS/um", "{:.4g}", 1),
            ("ro", "r_o", "V*um/uA", "{:.4g}", 1),
            ("intrinsic_gain", "intrinsic gain g_m/g_ds", "V/V", "{:.3g}", 1),
            ("cgd_sat", "C_gd (saturation)", "fF/um", "{:.4g}", 1),
            ("iso_ioff", "I_off target (--iso-ioff)", "uA/um", "{:.3g}", 1),
            ("i_on_iso", "I_on at the I_off target", "uA/um", "{:.4g}", 1),
            ("dv_iso", "V_GS where I_D,sat = target (V_t shift = -this)", "V", "{:+.3f}", 1),
            ("jg_on", "J_G at V_on, mid-channel (linear)", "A/cm^2", "{:.3g}", 1),
            ("ig_on", "I_G at V_on (linear)", "uA/um", "{:.3g}", 1),
            ("ig_off", "I_G off (V_GS = 0, saturation)", "uA/um", "{:.3g}", 1),
            ("igidl_off", "GIDL off (V_GS = 0, saturation)", "uA/um", "{:.3g}", 1),
            ("isrh_off", "SRH off (V_GS = 0, saturation)", "uA/um", "{:.3g}", 1),
            ("ib_off", "body current off (GIDL + SRH)", "uA/um", "{:.3g}", 1),
            ("ioff_total", "I_off with the leakage added (drain)", "uA/um", "{:.3g}", 1),
            ("p_on", "power at V_on (saturation)", "mW/um", "{:.3g}", 1),
            ("t_channel", "channel temperature at V_on (saturation)", "K", "{:.1f}", 1),
            ("t_peak", "peak temperature at V_on (saturation)", "K", "{:.1f}", 1),
            ("phi_m", "gate work function", "eV", "{:.3f}", 1),
            ("eot", "equivalent oxide thickness EOT", "nm", "{:.4g}", 1),
            ("qf", "fixed oxide charge Q_f", "cm^-2", "{:.3g}", 1),
            ("dit", "interface-trap density D_it", "cm^-2 eV^-1", "{:.3g}", 1),
            ("y_leak", "leakage depth (off state, mid-channel)", "nm", "{:.2f}", 1),
            ("lmet_leak", "L_met at the leakage depth", "nm", "{:.2f}", 1)]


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
    write_tradeoff(d, data, res)
    for v, i, q in ((a.vds_lin, data["lin"], data["ig_lin"]), (a.vds_sat, data["sat"], data["ig_sat"])):
        if q:
            write_gate_current(d, f"gate_current_VDS_{v:g}V.csv", data["vgs"], i, q)
    say(); say(table(["quantity", "value", "unit"], rows, ["{}", "{}", "{}"]))
    say(f"\n  ({time.perf_counter() - t0:.0f} s)")
    if not a.no_plot:
        plt, ieee = figure()
        fig, ax = plt.subplots(figsize=ieee.figsize(1, 0.8))
        ax.semilogy(data["vgs"], above_floor(data["lin"]), label=f"$V_{{DS}}$ = {a.vds_lin:g} V")
        ax.semilogy(data["vgs"], above_floor(data["sat"]), label=f"$V_{{DS}}$ = {a.vds_sat:g} V")
        mark_floor(ax, data["lin"], data["sat"])
        ax.axhline(a.icrit, color="0.5", lw=0.6)
        for v in (res["vt_lin"], res["vt_sat"]):
            if np.isfinite(v):
                ax.axvline(v, color="0.5", lw=0.6, ls=":")
        ax.set_xlabel("$V_{GS}$ (V)"); ax.set_ylabel(r"$I_D$ ($\mu$A/$\mu$m)"); ax.legend()
        note = gate_note(a, res.get("phi_m"))
        ax.set_title(f"L = {a.L * 1e7:g} nm: SS = {res['ss_lin'] * 1e3:.0f} mV/dec, "
                     f"DIBL = {res['dibl'] * 1e3:.0f} mV/V" + (f"\n{note}" if note else ""), fontsize=7)
        fig.tight_layout(); save_fig(fig, d / "extract.png")
    say(f"results: {d}")
    return _fom_status(res)


def cmd_design(a) -> int:
    """All the curves used in analog/digital design for one device: transfer (linear and
    log, two V_DS), output family, g_m, g_m/I_D, g_ds, C_gg, f_T, plus the figures of merit."""
    d = out_dir(a, "design"); start_log(d, "design", a)
    say(f"design curves  |  {describe(a)}")
    a.output = True                                  # g_ds, r_o and intrinsic gain at V_on
    t0 = time.perf_counter()
    res, data = figures_of_merit(a)
    write_csv(d / "figures_of_merit.csv", ["quantity", "value", "unit"],
              [(k, res[k] * s, unit) for k, _, unit, _, s in FOM_ROWS if k in res])
    write_csv(d / "idvg.csv", ["VGS_V", f"ID_uA_per_um_VDS_{a.vds_lin:g}V", f"ID_uA_per_um_VDS_{a.vds_sat:g}V"],
              zip(data["vgs"], data["lin"], data["sat"], strict=True))
    write_csv(d / "small_signal.csv", *small_signal_table(data["vgs"], data["sat"], data["qg_sat"], a.vds_sat))
    write_tradeoff(d, data, res)
    for v, i, q in ((a.vds_lin, data["lin"], data["ig_lin"]), (a.vds_sat, data["sat"], data["ig_sat"])):
        if q:
            write_gate_current(d, f"gate_current_VDS_{v:g}V.csv", data["vgs"], i, q)
    say(f"  transfer curves and small-signal done in {time.perf_counter() - t0:.0f} s")
    vds = voltages(f"0:{a.vds_sat}:{a.vds_step}")
    curves = {}
    for vg in a.vgs_out:
        t1 = time.perf_counter()
        curves[vg] = output(a, vds, vg)
        say(f"  output curve V_GS = {vg:g} V: {len(vds)} points in {time.perf_counter() - t1:.0f} s")
    write_csv(d / "idvd.csv", ["VDS_V"] + [f"ID_uA_per_um_VGS_{vg:g}V" for vg in a.vgs_out],
              [[v] + [curves[vg][k] for vg in a.vgs_out] for k, v in enumerate(vds)])
    from .extract import output_conductance
    g = {vg: output_conductance(vds, curves[vg]) for vg in a.vgs_out}
    write_csv(d / "gds.csv", ["VDS_V"] + [f"gds_uS_per_um_VGS_{vg:g}V" for vg in a.vgs_out],
              [[v] + [g[vg][k] for vg in a.vgs_out] for k, v in enumerate(vds)])
    rows = [(label, f.format(res[k] * s), unit) for k, label, unit, f, s in FOM_ROWS if k in res]
    say(); say(table(["quantity", "value", "unit"], rows, ["{}", "{}", "{}"]))
    say(f"\n  ({time.perf_counter() - t0:.0f} s)")
    if not a.no_plot:
        from .design_plots import design_figure
        fig = design_figure(d, [(d, "", "C0")], f"design curves  |  {describe(a).split(', mu0')[0]}")
        save_fig(fig, d / "design.png")
        if not SHOW.get("backend"):
            figure()[0].close(fig)
    say(f"results: {d}")
    return _fom_status(res)


NO_OFF_STATE = 3            # exit code: results written, but the device has no off-state (or no on-state)


def _fom_status(res: dict) -> int:
    if "warning" in res:
        print(f"pmmd: warning: {res['warning']}", file=sys.stderr)
        return NO_OFF_STATE
    return 0


PROFILE_COLS = [("psi_s", "psi_s_V", 1), ("Ec_eV", "Ec_eV", 1), ("Ex", "Ex_V_per_cm", 1),
                ("N", "N_cm2", 1), ("v", "v_cm_per_s", 1), ("mu_s", "mu_s_cm2_per_Vs", 1),
                ("yc_nm", "y_centroid_nm", 1)]


def cmd_profile(a) -> int:
    no_p_type(a, "profile")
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
        fig.tight_layout(); save_fig(fig, d / "profile.png")
    say(); say(f"results: {d}")
    return 0


def _fmt_si(v, unit):
    """A C-V table value; charges and trap densities below 1e9 are numerically zero."""
    if v is None or not np.isfinite(v):
        return "-"
    if unit in ("cm^-2", "cm^-2 eV^-1") and abs(v) < 1e9:
        return "0" if v == 0 else "< 1e9"
    return f"{v:.4g}"


def cmd_cv(a) -> int:
    """C-V of the MOS gate (1D cut at the channel centre): QS and HF curves, extraction, calibration."""
    from . import cv
    from .solvers import MOS2D
    resolve_type(a)
    if a.fit and not a.measured:
        raise ValueError("--fit needs a measured curve (--measured FILE)")
    if a.measured_qs and not a.measured:
        raise ValueError("--measured-qs goes with an HF --measured curve")
    for f in (a.measured, a.measured_qs):
        if f is not None and not f.is_file():
            raise ValueError(f"measured C-V file not found: {f}")
    if a.variant or a.sweep:
        return _cv_compare(a)
    poly_gate(a)                                       # a metal gate with --poly-doping: stop before any output
    uf, ul, utex, ucol = cv_unit(a)
    d = out_dir(a, "cv"); start_log(d, "cv", a, doping=False)
    write_doping(d, a, show=False)                 # saved; --show opens only the C-V figure
    m = MOS2D(**device_kwargs(a), hc=GRIDS[a.grid])
    pn, pt = poly_gate(a)
    cap = cv.MOSCap.from_device(m, poly_n=pn, poly_type=pt, quantum=a.quantum)
    vg = voltages(a.vg)
    if len(vg) < 20:
        raise ValueError("--vg needs at least 20 points for the C-V extraction")
    r = cap.sweep(vg)
    p_body = cap.p_body
    say(f"C-V  |  {describe(a)}")
    say(f"  gate: {pt}+ poly, {pn:.3g} cm^-3, solved with poly depletion" if pn else
        f"  gate: metal (ideal conductor, phi_m = {cap.phi_m:.3f} eV)"
        + ("; --poly-doping N for a depleting n+/p+ poly gate" if abs(cap.phi_m - GATES['n+poly']) < 1e-6
           or abs(cap.phi_m - GATES['p+poly']) < 1e-6 else ""))
    if cap.quantum:
        say("  carriers: quantum correction (density gradient) for electrons and holes in the silicon")
    say(f"  {'p' if p_body else 'n'}-type body under the gate (MOS capacitor: V_G against the body, "
        f"accumulation at {'negative' if p_body else 'positive'} V_G); {len(cap.y)} nodes to "
        f"{cap.y[-1] * 1e7:.0f} nm")
    ext = cv.extract(vg, r["c_hf"], r["c_qs"], cox=cap.cox, phi_m=cap.phi_m, p_body=p_body,
                     vt=cap.vt, ni=cap.ni, eg=cap.eg, poly_n=cap.poly_n, qm=cap.qm_terms())
    ext["cet"] = cap.cet()                       # at V_FB -/+ 2 V: independent of the V_G range
    # exact reference values of the model
    psi_t = -cap.psi_b                                     # threshold: psi_s = 2 phi_F (mirror of the body)
    o = np.argsort(r["psi_s"])                             # psi_s rises with V_G for both body types
    inside = r["psi_s"].min() <= psi_t <= r["psi_s"].max()
    vt_exact = float(np.interp(psi_t, r["psi_s"][o], vg[o])) if inside else float("nan")
    if cap.quantum:                                        # same inversion charge as classical at 2 phi_F
        vt_exact = cap.v_t()
    w0, w1 = ext["ms_w"]                                   # the depth the Mott-Schottky fit sees
    sel = (cap.y >= w0) & (cap.y <= w1)
    n_dep_model = float(np.mean(np.abs(cap.net[sel]))) if sel.any() else cap.n_body
    w_full = cap.y <= max(w1, 1e-7)
    nonuniform = np.ptp(np.abs(cap.net[w_full])) > 0.05 * cap.n_body
    model = dict(c_ox=cap.cox, eot=cap.eot, n_body=n_dep_model, v_fb=cap.v_fb(), qf=cap.qf, dit=cap.dit,
                 v_t=vt_exact, phi_ms=cap.phi_ms())
    ext["tinv"] = cap.tinv(vt_exact) if np.isfinite(vt_exact) else float("nan")
    metal = cv.replace(cap, poly_n=0.0) if pn else None
    qm = None
    if cap.quantum:                              # the same device without the correction, V_t + 1 V each
        cl = cv.replace(cap, quantum=False)
        sg = 1.0 if p_body else -1.0
        vtc = cl.v_t()
        xq, xc = cap.solve(vt_exact + sg), cl.solve(vtc + sg)
        k = 0 if p_body else 1
        qm = dict(cl=cl, vt=vtc, tinv=cl.tinv(vtc), cet=cl.cet(), yq=cap.centroid(xq), yc=cl.centroid(xc),
                  nq=cap.densities(xq)[k], nc=cl.densities(xc)[k])
    meas = None
    fitres = None
    if a.measured:
        vm, cm = cv.read_measured(a.measured, a.c_unit, a.area)
        o = np.argsort(vm)
        vm, cm = vm[o], cm[o]
        cq = None
        if a.measured_qs:
            vq, cq_raw = cv.read_measured(a.measured_qs, a.c_unit, a.area)
            cq = np.interp(vm, *_sorted(vq, cq_raw))
        mex = cv.extract(vm, cm if a.measured_freq == "hf" else cm, cq if a.measured_freq == "hf" else None,
                         cox=None, phi_m=cap.phi_m, p_body=p_body, vt=cap.vt, ni=cap.ni, eg=cap.eg,
                         poly_n=cap.poly_n, qm=cap.qm_terms())
        meas = dict(v=vm, c=cm, cq=cq, ext=mex)
        say(f"  measured: {a.measured} ({len(vm)} points, {a.measured_freq.upper()}"
            + (f"; QS from {a.measured_qs}" if a.measured_qs else "") + ")")
        if a.fit:
            params = [x.strip() for x in a.fit.split(",") if x.strip()]
            t0 = time.perf_counter()
            fcap, vals, rms = cv.fit(cap, vm, cm, params, freq=a.measured_freq)
            fr = fcap.sweep(vg)
            fitres = dict(cap=fcap, vals=vals, rms=rms, r=fr)
            say(f"  calibration ({', '.join(params)}): RMS error {100 * rms:.2f} % of C_max "
                f"in {time.perf_counter() - t0:.1f} s")
    # ------------------------------------------------------------------ files
    write_csv(d / "cv.csv", ["VG_V", f"C_QS_{ucol}", f"C_HF_{ucol}", "C_QS_over_Cox", "C_HF_over_Cox",
                             "psi_s_V", "QG_uC_per_cm2"],
              [[v, cq / uf, ch / uf, cq / cap.cox, ch / cap.cox, ps, qg * 1e6]
               for v, cq, ch, ps, qg in zip(vg, r["c_qs"], r["c_hf"], r["psi_s"], r["q_g"], strict=True)])
    write_csv(d / "cv_doping_profile.csv", ["W_nm", "N_from_CV_cm3", "N_model_cm3"],
              [[w * 1e7, n, float(np.interp(w, cap.y, np.abs(cap.net)))]
               for w, n in zip(ext["profile_w"], ext["profile_n"], strict=True)])
    if "dit" in ext:
        write_csv(d / "cv_dit.csv", ["VG_V", "psi_s_V", "Dit_cm2_per_eV"],
                  list(zip(ext["dit_v"], ext["dit_psi_s"], ext["dit"], strict=True)))
    if qm:
        c = "n" if p_body else "p"
        write_csv(d / "cv_quantum.csv", ["depth_nm", f"{c}_quantum_cm3", f"{c}_classical_cm3"],
                  [[y * 1e7, u, w] for y, u, w in zip(cap.y, qm["nq"], qm["nc"], strict=True) if y <= 20e-7])
    rows = [
        ("C_ox (gate stack)", ul, model["c_ox"] / uf, None, None),
        ("C_max", ul, None, ext["c_max"] / uf, meas and meas["ext"]["c_max"] / uf),
        ("EOT / CET", "nm", model["eot"] * 1e7, ext["cet"] * 1e7, meas and meas["ext"]["cet"] * 1e7),
        ("C_min (HF)", ul, None, ext["c_min_hf"] / uf,
         meas and meas["ext"]["c_min_hf"] / uf),
        ("doping N in depletion (Mott-Schottky)", "cm^-3", model["n_body"], ext["n_dep"],
         meas and meas["ext"]["n_dep"]),
        ("V_FB (flat-band capacitance)", "V", model["v_fb"], ext["v_fb"], meas and meas["ext"]["v_fb"]),
        ("Q_f from V_FB", "cm^-2", model["qf"], ext.get("qf"), meas and meas["ext"].get("qf")),
        ("V_t (psi_s = 2 phi_F)", "V", model["v_t"], ext["v_t"], meas and meas["ext"]["v_t"]),
        ("D_it (high-low, mid-depletion)", "cm^-2 eV^-1", model["dit"], ext.get("dit_mid"),
         meas and meas["ext"].get("dit_mid")),
        ("T_inv (inversion CET, V_t + 1 V)", "nm", None, ext["tinv"] * 1e7, None),
    ]
    write_csv(d / "cv_extract.csv", ["quantity", "unit", "model", "from_simulated_CV", "from_measured_CV"],
              [[q, u, *("nan" if v is None else v for v in (x, y, z))] for q, u, x, y, z in rows])
    if fitres:
        write_csv(d / "cv_fit.csv", ["parameter", "start", "fitted", "unit"],
                  [[k, {"eot": cap.eot * 1e7, "phi_m": cap.phi_m, "qf": cap.qf, "dit": cap.dit, "na": cap.n_body,
                       "poly": cap.poly_n}[k],
                    {"eot": v * 1e7 if k == "eot" else v, "na": (v or 1) * cap.n_body}.get(k, v),
                    {"eot": "nm", "phi_m": "eV", "qf": "cm^-2", "dit": "cm^-2 eV^-1", "na": "cm^-3",
                     "poly": "cm^-3"}[k]]
                   for k, v in fitres["vals"].items()]
                  + [["rms_error_of_Cmax", "", fitres["rms"], ""]])
        write_csv(d / "cv_fit_curve.csv", ["VG_V", f"C_QS_{ucol}", f"C_HF_{ucol}"],
                  [[v, cq / uf, ch / uf]
                   for v, cq, ch in zip(vg, fitres["r"]["c_qs"], fitres["r"]["c_hf"], strict=True)])
    from .logs import event
    event(LOG, logging.INFO, "cv", cox_fF_um2=round(cap.cox / uf, 5), cet_nm=round(ext["cet"] * 1e7, 4),
          n_dep=float(f"{ext['n_dep']:.4g}"), v_fb=round(ext["v_fb"], 4), v_t=round(ext["v_t"], 4),
          fitted=None if not fitres else {k: float(f"{v:.5g}") for k, v in fitres["vals"].items()})
    # ------------------------------------------------------------------ console
    say()
    say(table(["quantity", "unit", "model (input)", "from simulated C-V"] + (["from measured C-V"] if meas else []),
              [[q, u, _fmt_si(x, u), _fmt_si(y, u)] + ([_fmt_si(z, u)] if meas else []) for q, u, x, y, z in rows],
              ["{}"] * (4 + bool(meas))))
    if pn and np.isfinite(vt_exact):
        tm = metal.tinv(vt_exact)
        vinv = vt_exact + (1.0 if p_body else -1.0)
        rv = cap.sweep(np.array([vinv]))
        say(f"  poly depletion: T_inv {ext['tinv'] * 1e7:.3f} nm against {tm * 1e7:.3f} nm for a metal gate "
            f"(+{(ext['tinv'] - tm) * 1e7:.2f} nm; C in inversion {100 * (1 - tm / ext['tinv']):.1f} % lower), "
            f"{1e3 * abs(rv['v_poly'][0]):.0f} mV lost in the poly at V_t + 1 V")
    if qm:
        say(f"  quantum correction: T_inv {ext['tinv'] * 1e7:.3f} nm against {qm['tinv'] * 1e7:.3f} nm classical "
            f"({(ext['tinv'] - qm['tinv']) * 1e7:+.2f} nm), CET {(ext['cet'] - qm['cet']) * 1e7:+.2f} nm, "
            f"V_t {1e3 * (vt_exact - qm['vt']):+.0f} mV; inversion charge centred {qm['yq'] * 1e7:.2f} nm below "
            f"the oxide (classical {qm['yc'] * 1e7:.2f} nm)")
        say("  V_t here: the V_G with the same inversion charge as the classical device at psi_s = 2 phi_F")
    if cap.dit > 0:
        say(f"  note: with D_it the V_FB method gives Q_f + the trap charge at flat band "
            f"({-cap.dit * cap.psi_b:.3g} cm^-2 here); Mott-Schottky N is raised by the stretch-out")
    if nonuniform:
        say(f"  note: non-uniform doping: Mott-Schottky gives the average over {w0 * 1e7:.0f}-{w1 * 1e7:.0f} nm "
            "(the model column is that average); N(W) in cv_doping_profile.csv")
    if cap.eot < 2e-7:
        say(f"  note: at EOT {cap.eot * 1e7:.2f} nm, 1 mV of V_FB is {cap.cox * 1e-3 / 1.602176634e-19:.2g} cm^-2 "
            "of Q_f: Q_f from V_FB needs an accurate phi_m and doping")
    if not cap.quantum:
        say("  note: classical model (no quantum confinement): real CET is ~0.3-0.5 nm above EOT; "
            "--quantum adds it")
    if fitres:
        say()
        say(table(["fitted parameter", "start", "fitted"],
                  [[k, _fit_show(k, {"eot": cap.eot, "phi_m": cap.phi_m, "qf": cap.qf, "dit": cap.dit,
                                     "na": 1.0, "poly": cap.poly_n}[k], cap), _fit_show(k, v, cap)]
                   for k, v in fitres["vals"].items()], ["{}", "{}", "{}"]))
    # ------------------------------------------------------------------ plot
    if not a.no_plot:
        plt, ieee = figure()
        fig, ax = plt.subplots(2, 2, figsize=ieee.figsize(2, 0.75))
        ax = ax.ravel()
        cox = cap.cox
        ax[0].plot(vg, r["c_qs"] / cox, label="QS (low frequency)")
        ax[0].plot(vg, r["c_hf"] / cox, label="HF")
        if meas:
            ax[0].plot(meas["v"], meas["c"] / cox, "o", ms=2, mfc="none", label=f"measured ({a.measured_freq.upper()})")
        if fitres:
            key = "c_hf" if a.measured_freq == "hf" else "c_qs"
            ax[0].plot(vg, fitres["r"][key] / cox, "--", lw=0.8, label="fitted model")
        for v, lab in ((ext["v_fb"], "$V_{FB}$"), (ext["v_t"], "$V_t$")):
            ax[0].axvline(v, color="0.6", lw=0.5, ls=":")
            ax[0].text(v, 1.02, lab, fontsize=5, ha="center")
        ax[0].set_xlabel("$V_G$ (V)"); ax[0].set_ylabel("$C / C_{ox}$"); ax[0].set_ylim(0, 1.1)
        ax[0].legend(fontsize=5); ax[0].set_title("(a) C-V", fontsize=6)
        ax[1].plot(vg, 1 / (r["c_hf"] / uf) ** 2, label="HF")
        fv = np.linspace(ext["ms_v"].min() - 0.3, ext["ms_v"].max() + 0.3, 20)
        ax[1].plot(fv, np.polyval(ext["ms_fit"], fv) * uf ** 2, "--", lw=0.8,
                   label=f"fit: N = {ext['n_dep']:.3g} cm$^{{-3}}$")
        if meas:
            ax[1].plot(meas["v"], 1 / (meas["c"] / uf) ** 2, "o", ms=2, mfc="none", label="measured")
        ax[1].set_xlabel("$V_G$ (V)"); ax[1].set_ylabel(f"$1/C^2$ (1/({utex})$^2$)")
        ax[1].legend(fontsize=5); ax[1].set_title("(b) Mott-Schottky", fontsize=6)
        ax[2].semilogy(cap.y * 1e7, np.abs(cap.net), color="0.5", lw=0.8, label="device doping")
        ax[2].semilogy(ext["profile_w"] * 1e7, ext["profile_n"], "o", ms=2, label="from C-V")
        if meas:
            ax[2].semilogy(meas["ext"]["profile_w"] * 1e7, meas["ext"]["profile_n"], "s", ms=2, mfc="none",
                           label="from measured C-V")
        wmax = max(ext["profile_w"].max() * 1e7 * 1.5, 5)
        ax[2].set_xlim(0, wmax); ax[2].set_xlabel("depth W (nm)"); ax[2].set_ylabel("N (cm$^{-3}$)")
        ax[2].legend(fontsize=5); ax[2].set_title("(c) doping profile", fontsize=6)
        if "dit" in ext and (cap.dit > 0 or (meas and meas["cq"] is not None)):
            ax[3].plot(ext["dit_psi_s"], ext["dit"], "o", ms=2, label="high-low")
            if cap.dit > 0:
                ax[3].axhline(cap.dit, color="0.5", lw=0.8, label="device $D_{it}$")
            if meas and "dit" in meas["ext"]:
                ax[3].plot(meas["ext"]["dit_psi_s"], meas["ext"]["dit"], "s", ms=2, mfc="none", label="measured")
            ax[3].set_xlabel(r"$\psi_s$ = $E_F - E_i$ at the surface (eV)")
            ax[3].set_ylabel(r"$D_{it}$ (cm$^{-2}$eV$^{-1}$)"); ax[3].legend(fontsize=5)
            ax[3].set_ylim(0, 2 * max(cap.dit, float(np.nanmedian(ext["dit"])), 1e10))
            ax[3].ticklabel_format(axis="y", style="sci", scilimits=(0, 0))
            ax[3].set_title("(d) interface traps", fontsize=6)
        elif qm:
            ax[3].plot(cap.y * 1e7, qm["nq"] / 1e19, label="quantum")
            ax[3].plot(cap.y * 1e7, qm["nc"] / 1e19, "--", lw=0.8, label="classical")
            ax[3].set_xlim(0, 6); ax[3].set_ylim(0, 2.5 * qm["nq"].max() / 1e19)
            ax[3].set_xlabel("depth below the oxide (nm)")
            ax[3].set_ylabel(f"{'n' if p_body else 'p'} (10$^{{19}}$ cm$^{{-3}}$)")
            ax[3].legend(fontsize=5); ax[3].set_title("(d) inversion carriers at $V_t$ + 1 V", fontsize=6)
        else:
            ax[3].plot(vg, r["psi_s"])
            for lv in (cap.psi_b, -cap.psi_b):
                ax[3].axhline(lv, color="0.6", lw=0.5, ls=":")
            ax[3].set_xlabel("$V_G$ (V)"); ax[3].set_ylabel(r"$\psi_s$ (V)")
            ax[3].set_title(r"(d) surface potential (dotted: flat band, 2$\phi_F$)", fontsize=6)
        fig.suptitle(f"MOS C-V, {stack_text(gate_layers(a))}, T = {a.T:g} K", fontsize=8)
        fig.tight_layout(); save_fig(fig, d / "cv.png")
    say(); say(f"results: {d}")
    return 0


CV_UNITS = {"fF/um2": (1e-7, "fF/um2", r"fF/$\mu$m$^2$", "fF_per_um2"),
            "uF/cm2": (1e-6, "uF/cm2", r"$\mu$F/cm$^2$", "uF_per_cm2")}


def cv_unit(a):
    """(F/cm^2 per unit, unit text, TeX label, CSV column suffix) of --unit."""
    return CV_UNITS[getattr(a, "unit", "fF/um2")]


CV_VARIANT_OPTS = ("--variant", "--sweep")


def _cv_variants(a) -> list[tuple[str, list[str]]]:
    """(label, extra option tokens) of every --variant "label: options" and --sweep name=v1,v2,..."""
    import shlex
    out = []
    for text in a.variant or []:
        label, sep, rest = text.partition(":")
        if not sep or label.strip().startswith("-"):
            label, rest = text.strip(), text
        toks = shlex.split(rest)
        if not toks:
            raise ValueError(f"--variant '{text}': no options (e.g. --variant \"thick: --tox 4nm\")")
        out.append((label.strip(), toks))
    for text in a.sweep or []:
        name, sep, values = text.partition("=")
        if not sep or not values.strip():
            raise ValueError(f"--sweep '{text}': use NAME=V1,V2,... (e.g. --sweep tox=2nm,3nm,4nm)")
        opt = "--" + name.strip().lstrip("-").replace("_", "-")
        for v in values.split(","):
            out.append((f"{name.strip()} = {v.strip()}", [opt, v.strip()]))
    if len(out) < 1:
        raise ValueError("no variants")
    return out


def poly_gate(a, strict: bool = True) -> tuple[float, str]:
    """(poly doping, "n" or "p") for --poly-doping with an n+ poly (4.05 eV) or p+ poly (5.17 eV)
    gate; (0, "n") for a metal gate. strict: a metal gate with --poly-doping is an error (else it
    is ignored: a variant that sets a metal gate under a common --poly-doping)."""
    n = getattr(a, "poly_doping", None)
    if not n:
        return 0.0, "n"
    pm = phi_m_of(a)
    metal = any(abs(pm - v) < 1e-6 for k, v in GATES.items() if not k.endswith("poly"))
    for name, t in (("n+poly", "n"), ("p+poly", "p")):
        if abs(pm - GATES[name]) < 1e-6 or (abs(pm - GATES[name]) <= 0.1 and not metal):  # variation of phi_m
            return float(n), t
    if strict:
        raise ValueError(f"--poly-doping needs a poly gate (n+poly 4.05 eV or p+poly 5.17 eV); this gate is a "
                         f"metal ({pm:.2f} eV), which does not deplete: leave --poly-doping out")
    return 0.0, "n"


def _cv_core(b):
    """(cap, sweep result, extraction, exact V_t) of one device's C-V."""
    from . import cv
    from .solvers import MOS2D
    m = MOS2D(**device_kwargs(b), hc=GRIDS[b.grid])
    pn, pt = poly_gate(b, strict=False)
    cap = cv.MOSCap.from_device(m, poly_n=pn, poly_type=pt, quantum=b.quantum)
    vg = voltages(b.vg)
    r = cap.sweep(vg)
    ext = cv.extract(vg, r["c_hf"], r["c_qs"], cox=cap.cox, phi_m=cap.phi_m, p_body=cap.p_body,
                     vt=cap.vt, ni=cap.ni, eg=cap.eg, poly_n=cap.poly_n, qm=cap.qm_terms())
    o = np.argsort(r["psi_s"])
    inside = r["psi_s"].min() <= -cap.psi_b <= r["psi_s"].max()
    vt_exact = float(np.interp(-cap.psi_b, r["psi_s"][o], vg[o])) if inside else float("nan")
    if cap.quantum:                              # psi_s = 2 phi_F no longer marks threshold: same charge
        vt_exact = cap.v_t()
    ext["cet"] = cap.cet()                       # at V_FB -/+ 2 V: independent of the V_G range
    ext["tinv"] = cap.tinv(vt_exact) if np.isfinite(vt_exact) else float("nan")
    w1 = ext["ms_w"][1]
    ext["nonuniform"] = bool(np.ptp(np.abs(cap.net[cap.y <= max(w1, 1e-7)])) > 0.05 * cap.n_body)
    return cap, r, ext, vt_exact


def _cv_compare(a) -> int:
    """Several C-V variants in one run: every curve overlaid, one comparison table."""
    import copy
    from . import doping_lib
    if a.measured or a.fit:
        raise ValueError("--variant / --sweep compare simulated C-V; use --measured / --fit without them")
    variants = _cv_variants(a)
    uf, ul, utex, ucol = cv_unit(a)
    base = []                                      # the command line without the variant options
    skip = False
    for t in ARGV:
        if skip:
            skip = False
            continue
        if t in CV_VARIANT_OPTS:
            skip = True
            continue
        if any(t.startswith(o + "=") for o in CV_VARIANT_OPTS):
            continue
        base.append(t)
    parser = build_parser()
    d = out_dir(a, "cv"); start_log(d, "cv", a, doping=False)
    say(f"C-V of {len(variants)} variants  |  common: {describe(a)}")
    devs = []
    for label, toks in variants:
        joined = _join_negative_values(base + toks)
        try:
            b = parser.parse_args(joined)
        except SystemExit:
            raise ValueError(f"variant '{label}': cannot read its options {' '.join(toks)}") from None
        if getattr(b, "doping_type", None):
            doping_lib.apply(b, joined, parser)
        resolve_type(b)
        devs.append(b)
    vg_given = any(t == "--vg" or t.startswith("--vg=") for t in base + [x for _, tk in variants for x in tk])
    if not vg_given:                        # automatic range: V_FB - 1 V .. V_t + 1 V over all variants
        marks = []
        for b in devs:
            c = copy.copy(b)
            c.vg = "-3:3:0.05"
            _, _, e0, vt0 = _cv_core(c)
            marks += [v for v in (e0["v_fb"], vt0) if np.isfinite(v)]
        lo = max(-5.0, np.floor((min(marks) - 1.0) * 10) / 10)
        hi = min(5.0, np.ceil((max(marks) + 1.0) * 10) / 10)
        for b in devs:
            b.vg = f"{lo:g}:{hi:g}:0.01"
        say(f"  V_G range {lo:g} .. {hi:g} V (V_FB - 1 V to V_t + 1 V of all variants; --vg sets another)")
    runs = []
    for k, ((label, toks), b) in enumerate(zip(variants, devs, strict=True)):
        cap, r, ext, vt_exact = _cv_core(b)
        runs.append(dict(label=label, cap=cap, r=r, ext=ext, vt=vt_exact, args=b))
        sub = d / f"variant_{k + 1:02d}"
        sub.mkdir(exist_ok=True)
        write_csv(sub / "cv.csv", ["VG_V", f"C_QS_{ucol}", f"C_HF_{ucol}", "psi_s_V"],
                  [[v, q / uf, h / uf, ps]
                   for v, q, h, ps in zip(r["vg"], r["c_qs"], r["c_hf"], r["psi_s"], strict=True)])
        (sub / "variant.txt").write_text(f"{label}\n{' '.join(toks)}\n", encoding="utf-8")
    ref = runs[0]
    keys = [("C_ox", ul, lambda x: x["cap"].cox / uf),
            ("CET", "nm", lambda x: x["ext"]["cet"] * 1e7),
            ("C_min HF", ul, lambda x: x["ext"]["c_min_hf"] / uf),
            ("N (M-S)", "cm^-3", lambda x: x["ext"]["n_dep"]),
            ("V_FB", "V", lambda x: x["ext"]["v_fb"]),
            ("Q_f", "cm^-2", lambda x: x["ext"].get("qf", float("nan"))),
            ("V_t", "V", lambda x: x["vt"]),
            ("D_it", "cm^-2 eV^-1", lambda x: x["ext"].get("dit_mid", float("nan"))),
            ("T_inv", "nm", lambda x: x["ext"]["tinv"] * 1e7),
            ("dCET", "nm", lambda x: (x["ext"]["cet"] - ref["ext"]["cet"]) * 1e7),
            ("dV_FB", "V", lambda x: x["ext"]["v_fb"] - ref["ext"]["v_fb"]),
            ("dV_t", "V", lambda x: x["vt"] - ref["vt"]),
            ("dT_inv", "nm", lambda x: (x["ext"]["tinv"] - ref["ext"]["tinv"]) * 1e7)]
    # T_inv is a key column when a gate depletes or a variant is quantum-corrected
    poly = any(x["cap"].poly_n or x["cap"].quantum for x in runs)

    def qf_note(x) -> str:
        """Why the V_FB method's Q_f of a variant is not (only) a fixed oxide charge."""
        why = []
        if x["cap"].dit > 0:
            why.append("trap charge at flat band")
        if x["ext"]["nonuniform"]:
            why.append("non-uniform doping")
        return ", ".join(why)

    def cell(x, k, u, f) -> str:
        v = _fmt_si(f(x), u)
        if k in ("dCET", "dV_FB", "dV_t", "dT_inv"):             # to 1 mV / 1 pm: below that is numerical noise
            v = "0" if x is ref or abs(f(x)) < 5e-4 else f"{f(x):+.3f}"
        return v + ("*" if k == "Q_f" and qf_note(x) else "")
    write_csv(d / "cv_compare.csv", ["variant", "options"] + [f"{k} ({u})" for k, u, _ in keys] + ["Q_f_note"],
              [[x["label"], " ".join(variants[i][1])] + [f(x) for _, _, f in keys] + [qf_note(x)]
               for i, x in enumerate(runs)])
    key_cols = ("CET", "V_FB", "V_t", "Q_f", "D_it", "dCET", "dV_FB", "dV_t") \
        + (("T_inv", "dT_inv") if poly else ())
    shown = keys if a.wide else [kk for kk in keys if kk[0] in key_cols]
    say()
    say(table(["variant"] + [f"{k} ({u})" for k, u, _ in shown],
              [[x["label"]] + [cell(x, k, u, f) for k, u, f in shown] for x in runs], ["{}"] * (1 + len(shown))))
    if not a.wide:
        say("  key columns; --wide adds C_ox, C_min, N" + ("" if poly else " and T_inv")
            + " (all are in cv_compare.csv)")
    say(f"  from the simulated C-V by the standard methods; V_t from psi_s = 2 phi_F (quantum: the same "
        f"inversion charge as classical there); d = change against "
        f"'{ref['label']}'")
    if any(qf_note(x) for x in runs):
        say("  * not a fixed oxide charge: " + "; ".join(f"{x['label']}: {qf_note(x)}" for x in runs if qf_note(x))
            + " (the V_FB method assumes neither)")
    if not a.no_plot:
        plt, ieee = figure()
        fig, ax = plt.subplots(2, 2, figsize=ieee.figsize(2, 0.75))
        ax = ax.ravel()
        from .plotting import colour as cmap
        rr = ref["r"]
        for k, x in enumerate(runs):                # a colour per variant; solid QS, dashed HF everywhere
            r, col = x["r"], cmap(k)
            is_ref = k == 0
            st = dict(color=col, ls="-", lw=1.8 if is_ref else 0.9, zorder=5 if is_ref else 3)  # reference on top
            ax[0].plot(r["vg"], r["c_qs"] / uf, label=x["label"] + (" (reference)" if is_ref else ""), **st)
            ax[1].plot(r["vg"], r["c_hf"] / uf, **dict(st, ls="--"))
            ax[2].plot(r["vg"], r["c_qs"] / x["cap"].cox, color=col, ls="-", lw=st["lw"], zorder=st["zorder"])
            ax[2].plot(r["vg"], r["c_hf"] / x["cap"].cox, color=col, ls="--", lw=0.6, zorder=st["zorder"])
            if not is_ref:                          # what changes against the reference
                same = len(r["vg"]) == len(rr["vg"]) and np.allclose(r["vg"], rr["vg"])
                cq = r["c_qs"] if same else np.interp(rr["vg"], r["vg"], r["c_qs"])
                # normalized: a thinner or high-k oxide does not swamp the small shifts (Q_f, D_it)
                ax[3].plot(rr["vg"], cq / x["cap"].cox - rr["c_qs"] / ref["cap"].cox, **st)
            cn = r["c_qs"] / x["cap"].cox
            for v, mk in ((x["ext"]["v_fb"], "o"), (x["vt"], "s")):
                if np.isfinite(v) and r["vg"][0] <= v <= r["vg"][-1]:
                    ax[2].plot([v], [np.interp(v, r["vg"], cn)], mk, ms=3, mfc="none", color=col)
        ax[0].set_title("(a) quasi-static C-V", fontsize=6); ax[1].set_title("(b) high-frequency C-V", fontsize=6)
        ax[2].set_title(r"(c) normalized: QS solid, HF dashed; circles $V_{FB}$, squares $V_t$", fontsize=6)
        ax[3].plot(rr["vg"][[0, -1]], [0, 0], color=cmap(0), lw=1.8, zorder=5)
        ax[3].set_title(f"(d) change of $C/C_{{ox}}$ (QS) against '{ref['label']}'", fontsize=6)
        for i in (0, 1):
            ax[i].set_ylabel(f"$C$ ({utex})")
        ax[2].set_ylabel("$C / C_{ox}$"); ax[2].set_ylim(0, 1.05)
        ax[3].set_ylabel(r"$\Delta (C / C_{ox})$")
        for x_ in ax:
            x_.set_xlabel("$V_G$ (V)")
        h, lab = ax[0].get_legend_handles_labels()
        pt = polarity_of(a) == "p"
        qms = {x["cap"].quantum for x in runs}
        common = (f"common: {stack_text(gate_layers(a))}, {'n' if pt else 'p'} body {a.Na:.2g} cm$^{{-3}}$, "
                  f"$\\phi_m$ = {phi_m_of(a):.2f} eV"
                  + (f", poly gate {a.poly_doping:.2g} cm$^{{-3}}$" if getattr(a, "poly_doping", None) else "")
                  + (", quantum" if qms == {True} else "") + f", T = {a.T:g} K (unless a variant changes them)")
        fig.suptitle(f"MOS C-V, {len(runs)} variants\n{common}", fontsize=8)
        fig.tight_layout(rect=(0, 0.07 + 0.025 * ((len(runs) - 1) // 4), 1, 1))
        fig.legend(h, lab, loc="lower center", ncol=min(len(runs), 4), fontsize=6, frameon=False)
        save_fig(fig, d / "cv_compare.png")
    say(); say(f"results: {d}")
    return 0


def _sorted(x, y):
    o = np.argsort(x)
    return np.asarray(x)[o], np.asarray(y)[o]


def _fit_show(k, v, cap) -> str:
    if k == "eot":
        return f"{v * 1e7:.4g} nm"
    if k == "na":
        return f"{v * cap.n_body:.4g} cm^-3 (x{v:.3g})"
    if k == "phi_m":
        return f"{v:.4g} eV"
    if k == "poly":
        return f"{v:.4g} cm^-3"
    return f"{v:.4g} " + ("cm^-2" if k == "qf" else "cm^-2 eV^-1")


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
    say(f"  mu_eff = I_D L / (q N_inv V_DS) and E_eff = (Q_dep + Q_inv/{2 if polarity_of(a) == 'n' else 3})"
        "/eps_Si at mid-channel; "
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
        fig.tight_layout(); save_fig(fig, d / "mueff.png")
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
        say(f"wrote {path}: edit it or use 'pmmd ade set NAME=VALUE', then 'pmmd ade run'")
        return 0
    st = ade.load_state(path)
    if a.action == "set":
        if not a.assignments:
            raise ValueError("give NAME=VALUE pairs, e.g. pmmd ade set L=60nm vds=0.8")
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
            op = ade.operating_point(dvk) if ("op" in on or "ac" in on) else None
            dc = ade.dc_sweep(dvk, on["dc"]) if "dc" in on else None
            acw = ade.ac_sweep(op, on["ac"]) if "ac" in on else None
            rows = ade.evaluate_outputs(st["outputs"], op if "op" in on else None, dc, acw)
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
        op = ade.operating_point(dv) if ("op" in on or "ac" in on) else None
        dc = ade.dc_sweep(dv, on["dc"]) if "dc" in on else None
        acw = ade.ac_sweep(op, on["ac"]) if "ac" in on else None
        if acw:
            names = list(acw["waves"])
            write_csv(d / "ac.csv", ["f_Hz"] + [f"{n}" for n in names],
                      [[x] + [acw["waves"][n].y[i] for n in names] for i, x in enumerate(acw["x"])])
        rows = ade.evaluate_outputs(st["outputs"], op if "op" in on else None, dc, acw)
        if acw and not a.no_plot:
            plt, ieee = figure()
            fig, ax = plt.subplots(figsize=ieee.figsize(1, 0.7))
            ax.loglog(acw["x"], acw["waves"]["H21"].y)
            ax.axhline(1, color="0.5", lw=0.6, ls="--")
            ax.set_xlabel("$f$ (Hz)"); ax.set_ylabel(r"$|h_{21}|$")
            ax.set_title(f"pmmd ADE: AC at V_GS = {dv.get('vgs')} V, V_DS = {dv.get('vds')} V", fontsize=7)
            fig.tight_layout(); save_fig(fig, d / "ac.png")
        say(); say(" Results"); say(_ade_results(rows))
        write_csv(d / "outputs.csv", ["name", "expression", "value", "unit", "spec", "status"],
                  [[r["name"], r["expr"], r["value"], r["unit"], r["spec"], r["status"]] for r in rows])
        for r in rows:
            event(LOG, logging.INFO, "ade_output", output=r["name"], value=ade.fmt_value(r["value"]),
                  spec=r["spec"] or "-", status=r["status"] or "-")
        n_fail = sum(r["status"] == "fail" for r in rows)
        n_na = sum(r["status"] == "n/a" for r in rows)
        dc_list = [("", dc)] if dc else []
        last_op = op if "op" in on else None
    if last_op:
        units = dict(id="uA_per_um", gm="uS_per_um", gds="uS_per_um", gmb="uS_per_um", gm_id="per_V",
                     gain="V_per_V", vth="V", vov="V", qg="fC_per_um", ft="GHz", ft_h21="GHz",
                     **{c: "fF_per_um" for c in ("cgg", "cgs", "cgd", "cgb", "cdg", "cdd")})
        keys = [k for k in last_op if not k.startswith("_")]
        write_csv(d / "op.csv", [f"{k}_{units[k]}" if k in units else k for k in keys], [[last_op[k] for k in keys]])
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
        fig.tight_layout(); save_fig(fig, d / "waveforms.png")
    say(); say(f"results: {d}")
    say(f"specs:   {'all pass' if n_fail == 0 else f'{n_fail} fail'}"
        + (f" ({n_na} not evaluated: enable the analysis they need)" if n_na else ""))
    return 0


def cmd_rsd(a) -> int:
    from .compact import l_array_rsd
    from .extract import vt_max_gm
    d = out_dir(a, "rsd"); start_log(d, "rsd", a)
    Ls = a.lengths
    say(f"series resistance (L-array) at V_DS = {a.vds:g} V, L = {', '.join(f'{x * 1e7:g}' for x in Ls)} nm  |  "
        f"{describe(a)}")
    vg = voltages(f"{a.vg_min}:{a.vg_max}:{a.vg_step}")
    vov = np.asarray(a.vov, dtype=float)
    rows, R = [], []
    for L in Ls:
        t0 = time.perf_counter()
        dev = make_device(a, L=float(L))
        i = np.array([solve_point(dev, float(v), a.vds) for v in vg])
        vt = vt_max_gm(vg, i, a.vds)
        if vt + vov.max() > vg.max():
            raise ValueError(f"V_t + V_ov = {vt + vov.max():.2f} V is above --vg-max {vg.max():g} V at L = "
                             f"{L * 1e7:g} nm; raise --vg-max or lower --vov")
        r = a.vds / np.interp(vt + vov, vg, i) * 1e6                    # ohm um
        R.append(r)
        rows.append([L * 1e7, vt, *r])
        say(f"  L = {L * 1e7:g} nm: V_t = {vt:.3f} V, R_tot = " + ", ".join(f"{x:.4g}" for x in r)
            + f" ohm um  ({time.perf_counter() - t0:.0f} s)")
    fit = l_array_rsd(Ls * 1e7, vov, np.array(R))
    hdr = ["L_nm", "Vt_V"] + [f"Rtot_ohm_um_Vov_{v:g}V" for v in vov]
    write_csv(d / "rsd.csv", hdr, rows)
    write_csv(d / "rsd_fit.csv", ["quantity", "value", "unit"],
              [["R_SD", fit["rsd"], "ohm um"], ["R_S_per_side", fit["rsd"] / 2, "ohm um"], ["dL", fit["dl_nm"], "nm"],
               ["crossing_spread", fit["spread"], "ohm um"], ["linearity_r2_min", fit["r2_min"], ""]]
              + [[f"r_ch_Vov_{v:g}V", b, "ohm um / nm"] for v, b in zip(vov, fit["slopes"], strict=True)])
    from .logs import event
    event(LOG, logging.INFO, "rsd", rsd_ohm_um=round(fit["rsd"], 3), dl_nm=round(fit["dl_nm"], 3),
          spread=round(fit["spread"], 3), r2_min=round(fit["r2_min"], 6))
    say(); say(table(["V_ov (V)", "r_ch (ohm um/nm)", "R(L=0) (ohm um)"],
                     [[v, b, ai] for v, b, ai in zip(vov, fit["slopes"], fit["intercepts"], strict=True)],
                     ["{:.2f}", "{:.4g}", "{:.4g}"]))
    say(f"  R_SD = {fit['rsd']:.4g} ohm um  (R_S = R_D = {fit['rsd'] / 2:.4g} ohm um),  dL = {fit['dl_nm']:+.2f} nm;"
        f"  lines cross within {fit['spread']:.2g} ohm um, linearity r^2 >= {fit['r2_min']:.5f}")
    say(f"  for the virtual-source fit: pmmd vsfit --rs {fit['rsd'] / 2:.4g} ...")
    if not a.no_plot:
        plt, ieee = figure()
        fig, ax = plt.subplots(figsize=ieee.figsize(1, 0.8))
        Lp = np.linspace(min(fit["dl_nm"], 0) - 5, Ls.max() * 1e7 * 1.05, 50)
        for k, v in enumerate(vov):
            line, = ax.plot(Ls * 1e7, np.array(R)[:, k], "o", label=f"$V_{{ov}}$ = {v:g} V")
            ax.plot(Lp, fit["intercepts"][k] + fit["slopes"][k] * Lp, "-", lw=0.7, color=line.get_color())
        ax.plot([fit["dl_nm"]], [fit["rsd"]], "k*", ms=8, label=f"$R_{{SD}}$ = {fit['rsd']:.3g} $\\Omega\\mu$m")
        ax.set_xlabel("$L$ (nm)"); ax.set_ylabel(r"$R_{tot} = V_{DS}/I_D$ ($\Omega\mu$m)")
        ax.set_xlim(left=Lp[0]); ax.set_ylim(bottom=0); ax.legend(fontsize=6)
        ax.set_title("L-array series resistance", fontsize=8)
        fig.tight_layout(); save_fig(fig, d / "rsd.png")
    say(); say(f"results: {d}")
    return 0


def cmd_vsfit(a) -> int:
    from . import compact
    from .constants import Q
    from .extract import _ss_near_threshold, dibl, vt_constant_current
    d = out_dir(a, "vsfit"); start_log(d, "vsfit", a)
    say(f"virtual-source (MVS) model fit  |  {describe(a)}")
    vg = voltages(f"{a.vg_min}:{a.vg_max}:{a.vg_step}")
    vdo = voltages(f"0.05:{a.vds_sat}:0.05")
    curves, qinv = [], []
    for vd in (a.vds_lin, a.vds_sat):
        dev, i = make_device(a), []
        for v in vg:
            i.append(solve_point(dev, float(v), vd))
            if vd == a.vds_lin and v >= vg.max() - 0.4 - 1e-9:
                qinv.append((float(v), dev.effective_mobility()["n_inv"] * Q))
        curves.append((vg, np.full_like(vg, vd), np.array(i)))
        say(f"  transfer at V_DS = {vd:g} V: {len(vg)} points")
    for vgo in a.vgs_out:
        dev = make_device(a)
        curves.append((np.full_like(vdo, vgo), vdo, np.array([solve_point(dev, float(vgo), float(v)) for v in vdo])))
        say(f"  output at V_GS = {vgo:g} V: {len(vdo)} points")
    q = np.array(qinv)
    cinv = a.cinv if a.cinv else compact.cinv_from_charge(q[:, 0], q[:, 1])
    fit = compact.fit_mvs(curves, a.L, cinv, a.T, fix_rs=a.rs)
    p = fit["params"]
    # reference values from the simulated curves
    lin, sat = curves[0][2], curves[1][2]
    ss = _ss_near_threshold(vg, lin, a.icrit)   # falls back to a wider window on a coarse V_GS step
    phit = make_device(a).vt
    ref = dict(n_ss=ss / (np.log(10) * phit),
               dibl=dibl(vt_constant_current(vg, lin, a.icrit), vt_constant_current(vg, sat, a.icrit),
                         a.vds_lin, a.vds_sat))
    rows = [["vt0", p["vt0"], "V", "threshold at V_DS = 0", ""],
            ["n0", p["n0"], "", "subthreshold factor", f"SS / (ln10 V_T) = {ref['n_ss']:.3f}"],
            ["delta", p["delta"], "V/V", "DIBL", f"DIBL = {ref['dibl']:.4f}"],
            ["vx0", p["vx0"], "cm/s", "virtual-source velocity",
             f"v_sat = {a.vsat:.3g}" if a.vsat else "no v_sat"],
            ["mu", p["mu"], "cm^2/V s", "apparent mobility", f"mu0 = {a.mu0:g} ({a.mobility})"],
            ["rs", p["rs"], "ohm um", "series resistance per side", "fixed (--rs)" if a.rs is not None else "fitted"],
            ["beta", fit["beta"], "", "saturation transition", ""],
            ["cinv", cinv, "F/cm^2", "inversion capacitance", "--cinv" if a.cinv else "dQ_inv/dV_GS (solver)"]]
    write_csv(d / "mvs_params.csv", ["parameter", "value", "unit", "meaning", "reference"], rows)
    write_csv(d / "vsfit.csv", ["VGS_V", "VDS_V", "ID_sim_uA_per_um", "ID_mvs_uA_per_um", "error_pct"],
              [[x, y, s_, m_, 100 * (m_ / s_ - 1)] for x, y, s_, m_ in
               zip(fit["vgs"], fit["vds"], fit["id"], fit["model"], strict=True)])
    say(); say(ltable(["parameter", "value", "unit", "meaning", "compare with"],
                      [[r[0], f"{r[1]:.4g}", r[2], r[3], r[4]] for r in rows]))
    say(f"  fit error (rms): all {fit['rms_pct']:.1f} %, subthreshold {fit['rms_sub_pct']:.1f} %, "
        f"linear {fit['rms_lin_pct']:.1f} %, saturation {fit['rms_sat_pct']:.1f} %; "
        f"worst above threshold {fit['max_on_pct']:.0f} %  ({fit['n_points']} points)")
    if a.rs is None:
        say("  tip: R_s trades off against mu in a free fit; pin it from the L-array: pmmd rsd, then --rs R_SD/2")
    from .logs import event
    event(LOG, logging.INFO, "mvs_fit", **{k: float(f"{v:.5g}") for k, v in p.items()}, beta=round(fit["beta"], 3),
          cinv=float(f"{cinv:.4g}"), rms_pct=round(fit["rms_pct"], 2), max_on_pct=round(fit["max_on_pct"], 1))
    if not a.no_plot:
        plt, ieee = figure()
        fig, ax = plt.subplots(1, 3, figsize=ieee.figsize(2, 0.36))
        for (x, y, i), lab in zip(curves[:2], (f"{a.vds_lin:g} V", f"{a.vds_sat:g} V"), strict=True):
            mdl = compact.mvs_current(x, y, p, a.L, cinv, a.T, beta=fit["beta"])
            for k in (0, 1):
                (ax[k].semilogy if k == 0 else ax[k].plot)(x, i, "o", ms=2.5, label=f"DD2D, $V_{{DS}}$ = {lab}")
                (ax[k].semilogy if k == 0 else ax[k].plot)(x, mdl, "-", lw=0.8, color=ax[k].lines[-1].get_color())
        for x, y, i in curves[2:]:
            mdl = compact.mvs_current(x, y, p, a.L, cinv, a.T, beta=fit["beta"])
            ax[2].plot(y, i, "o", ms=2.5); ax[2].plot(y, mdl, "-", lw=0.8, color=ax[2].lines[-1].get_color(),
                                                     label=f"$V_{{GS}}$ = {x[0]:g} V")
        ax[0].set_ylim(bottom=1e-4)
        for k, (xl, t) in enumerate([("$V_{GS}$ (V)", "(a) transfer, log"), ("$V_{GS}$ (V)", "(b) transfer"),
                                     ("$V_{DS}$ (V)", "(c) output")]):
            ax[k].set_xlabel(xl); ax[k].set_title(t, fontsize=7)
        ax[0].set_ylabel(r"$I_D$ ($\mu$A/$\mu$m)"); ax[1].legend(fontsize=5); ax[2].legend(fontsize=5)
        fig.suptitle("symbols: drift-diffusion, lines: MVS model", fontsize=7)
        fig.tight_layout(); save_fig(fig, d / "vsfit.png")
    say(); say(f"results: {d}")
    return 0


def cmd_ac(a) -> int:
    from . import ac
    d = out_dir(a, "ac"); start_log(d, "ac", a)
    vgs = np.sort(np.asarray(a.vgs, dtype=float))
    f = ac.frequencies(a.fmin, a.fmax, a.ppd)
    say(f"AC small-signal (quasi-static) at V_DS = {a.vds:g} V, V_GS = {', '.join(f'{v:g}' for v in vgs)} V, "
        f"f = {a.fmin:.3g} to {a.fmax:.3g} Hz  |  {describe(a)}")
    dev = make_device(a)
    if dev.thermal is not None:
        say("  note: with --self-heating these are the low-frequency values: g_m and g_ds include the slow heating, "
            "which cannot follow above ~1-10 MHz; f_T is better taken without it")
    for v in sorted({min(a.vds, 0.05), *np.arange(0.05, a.vds, 0.25), a.vds}):     # ramp the drain
        solve_point(dev, float(vgs[0]), float(v))
    rows, yrows, curves = [], [], []
    from .logs import event
    for vg in vgs:
        solve_point(dev, float(vg), a.vds)
        ss = dev.small_signal(a.dv)
        u, ft = ac.in_units(ss), ac.transit_frequency(ss)
        y = ac.y_parameters(ss, f)
        curves.append((vg, y))
        rows.append([vg, u["id"], u["gm"], u["gds"], u["gmb"], u["cgg"], u["cgs"], u["cgd"], u["cgb"], u["cdg"],
                     u["cdd"], u["cdb"], ft / 1e9])
        for k, fk in enumerate(f):
            yrows.append([vg, fk] + [comp(y[n][k]) * ac.US for n in ("y11", "y12", "y21", "y22")
                                     for comp in (np.real, np.imag)] + [abs(y["h21"][k])])
        event(LOG, logging.INFO, "ac_point", vgs=round(float(vg), 6), vds=a.vds, gm_uS_um=round(u["gm"], 4),
              cgg_fF_um=round(u["cgg"], 5), cgd_fF_um=round(u["cgd"], 5), cdg_fF_um=round(u["cdg"], 5),
              ft_GHz=round(ft / 1e9, 4))
    hdr = ["VGS_V", "ID_uA_per_um", "gm_uS_per_um", "gds_uS_per_um", "gmb_uS_per_um", "Cgg_fF_per_um",
           "Cgs_fF_per_um", "Cgd_fF_per_um", "Cgb_fF_per_um", "Cdg_fF_per_um", "Cdd_fF_per_um", "Cdb_fF_per_um",
           "fT_GHz"]
    write_csv(d / "cv.csv", hdr, rows)
    write_csv(d / "y_params.csv", ["VGS_V", "f_Hz"] + [f"{p}{n}_uS_per_um" for n in ("Y11", "Y12", "Y21", "Y22")
                                                       for p in ("Re", "Im")] + ["abs_h21"], yrows)
    say(); say(table(["V_GS (V)", "g_m (uS/um)", "g_ds (uS/um)", "C_gg", "C_gs", "C_gd", "C_dg (fF/um)", "f_T (GHz)"],
                     [[r[0], r[2], r[3], r[5], r[6], r[7], r[9], r[12]] for r in rows],
                     ["{:.3g}", "{:.4g}", "{:.4g}", "{:.4g}", "{:.4g}", "{:.4g}", "{:.4g}", "{:.4g}"]))
    say("  Y11 = jwC_gg, Y12 = -jwC_gd, Y21 = g_m - jwC_dg, Y22 = g_ds + jwC_dd;  f_T where |h21| = 1  "
        "(quasi-static: indicative only above f_T)")
    if not a.no_plot:
        plt, ieee = figure()
        fig, ax = plt.subplots(1, 2, figsize=ieee.figsize(2, 0.4))
        R = np.array(rows)
        for col, lab in ((5, "$C_{gg}$"), (6, "$C_{gs}$"), (7, "$C_{gd}$"), (9, "$C_{dg}$")):
            ax[0].plot(R[:, 0], R[:, col], "o-", ms=3, label=lab)
        ax[0].set_xlabel("$V_{GS}$ (V)"); ax[0].set_ylabel(r"$C$ (fF/$\mu$m)"); ax[0].legend(fontsize=6)
        ax[0].set_title(f"(a) capacitances, $V_{{DS}}$ = {a.vds:g} V", fontsize=7)
        for vg, y in curves:
            ax[1].loglog(y["f"], np.abs(y["h21"]), label=f"{vg:g} V")
        ax[1].axhline(1, color="0.5", lw=0.6, ls="--")
        ax[1].set_xlabel("$f$ (Hz)"); ax[1].set_ylabel(r"$|h_{21}|$"); ax[1].legend(title="$V_{GS}$", fontsize=5)
        ax[1].set_title("(b) current gain", fontsize=7)
        fig.tight_layout(); save_fig(fig, d / "ac.png")
    say(); say(f"results: {d}")
    return 0


SWEEPABLE = {"L": length, "tox": length, "eot": length, "xj": length, "Na": float, "depth": length,
             "lsd": length, "ov": length, "sd_sigma": length, "dope": str, "mu0": float, "vsat": vsat_arg,
             "ecrit": float, "T": positive, "phi_m": float, "vbs": float, "qf": float, "dit": float}
NM_PARAMS = ("L", "tox", "eot", "xj", "depth", "lsd", "ov", "sd_sigma")


SWEEP_EXTRA = [("y_leak", "y_leak (nm)"), ("lmet_leak", "L_met,leak (nm)")]


def sweep_tradeoff_plot(d, x, ion, ioff, xlabel: str, target=None) -> None:
    """ion_ioff.png of a sweep: I_on against I_off of every point, joined in sweep order."""
    plt, ieee = figure()
    fig, ax = plt.subplots(figsize=ieee.figsize(1, 0.8))
    ax.semilogx(ioff, ion, "o-", color="C0")
    for xv, a_, b_ in zip(x, ioff, ion, strict=True):
        ax.annotate(f"{xv:g}", (a_, b_), textcoords="offset points", xytext=(4, 3), fontsize=6)
    if target:
        ax.axvline(target, color="0.5", lw=0.6, ls=":")
    ax.set_xlabel(r"$I_{off}$ ($\mu$A/$\mu$m)"); ax.set_ylabel(r"$I_{on}$ ($\mu$A/$\mu$m)")
    ax.set_title(f"I$_{{on}}$-I$_{{off}}$ along the sweep (labels: {xlabel})", fontsize=7)
    fig.tight_layout(); save_fig(fig, d / "ion_ioff.png")
    if not SHOW.get("backend"):
        plt.close(fig)


def body_effect(a, vbs, vt) -> dict:
    """Fit V_t = V_t0 + gamma (sqrt(2 phi_F + V_SB) - sqrt(2 phi_F)) to a V_BS sweep.

    Returns gamma (V^1/2), V_t0 and the long-channel theory gamma = sqrt(2 q eps_Si N_a) / C_ox
    with 2 phi_F = 2 V_T ln(N_a / n_i); short channels give a smaller gamma (charge sharing).
    """
    from .constants import EPS_SI, Q
    dev = make_device(a)
    two_phif = 2 * dev.vt * np.log(a.Na / dev.ni)
    x = np.sqrt(two_phif - np.asarray(vbs, dtype=float))         # V_SB = -V_BS
    gamma, intercept = np.polyfit(x, np.asarray(vt, dtype=float), 1)
    theory = np.sqrt(2 * Q * EPS_SI * a.Na) / dev.cox
    return dict(gamma=float(gamma), vt0=float(intercept + gamma * np.sqrt(two_phif)), gamma_theory=float(theory),
                two_phi_f=float(two_phif))


def cmd_sweep(a) -> int:
    conv = SWEEPABLE[a.param]
    raw = [v.strip() for v in a.values.split(",") if v.strip()]
    templates = [p for p in (a.dope or []) if isinstance(p, DopeTemplate)]
    if a.param == "dope":
        if not templates:
            raise ValueError("--param dope needs a --dope spec with {v}, e.g. --dope gauss:p:{v}:10nm:4nm")
        fixed = [p for p in a.dope if not isinstance(p, DopeTemplate)]
        try:
            filled = [[*fixed, *(t.fill(v) for t in templates)] for v in raw]
        except ValueError as exc:
            raise ValueError(f"--dope with {{v}}: {exc}") from None
        values = raw
        a.dope = filled[0]                               # the doping picture of the first value
    elif conv is length:
        values = sweep_lengths(raw)                        # '0.7,1,1.4nm': bare numbers take the last unit
    else:
        values = [conv(v) for v in raw]
    d = out_dir(a, f"sweep_{a.param}"); start_log(d, f"sweep {a.param}", a)
    say(f"sweep of {a.param} over {len(values)} values  |  base device: {describe(a)}")
    if a.param == "dope":
        say("  swept profile(s): " + ", ".join(templates))
        nums = [sweep_value_number(v) for v in raw]
        dope_unit = nums[0][1]
        _sweep_doping_plot(a, d, raw, filled)
    rows, results, no_off = [], [], []
    sweep_extra = SWEEP_EXTRA + ([("i_on_iso", "I_on,iso (uA/um)")] if getattr(a, "iso_ioff", None) else []) \
        + ([("phi_m", "phi_m (eV)")] if getattr(a, "vt_target", None) is not None else [])
    if getattr(a, "vt_target", None) is not None and a.param in ("phi_m", "gate"):
        raise ValueError("--vt-target sets the work function: it cannot be combined with a sweep of phi_m")
    for k, v in enumerate(values):
        if a.param == "dope":
            a.dope = filled[k]
        else:
            setattr(a, a.param, v)
        t0 = time.perf_counter()
        res, _ = figures_of_merit(a)
        results.append(res)
        if "warning" in res:
            no_off.append(k)
        shown = (nums[k][0] if a.param == "dope" else
                 v * 1e7 if a.param in NM_PARAMS else v)
        rows.append([shown, res["vt_lin"], res["vt_sat"], res["ss_lin"] * 1e3, res["dibl"] * 1e3,
                     res["i_on"], res["i_off"], res["on_off"]]
                    + [res.get(k, float("nan")) for k, _ in sweep_extra])
        say(f"  {a.param} = {shown:g}: done in {time.perf_counter() - t0:.0f} s")
    unit = (" (nm)" if a.param in NM_PARAMS else " (V)" if a.param == "vbs" else
            (f" ({dope_unit})" if dope_unit else "") if a.param == "dope" else "")
    hdr = [f"{a.param}{unit}", "V_t,lin (V)", "V_t,sat (V)", "SS (mV/dec)", "DIBL (mV/V)",
           "I_on (uA/um)", "I_off (uA/um)", "I_on/I_off"] + [h for _, h in sweep_extra]
    write_csv(d / "sweep.csv", hdr, rows)
    say(); say(table(hdr, rows, ["{:g}", "{:.3f}", "{:.3f}", "{:.1f}", "{:.1f}", "{:.4g}", "{:.3g}", "{:.3g}"]
                     + ["{:.4g}"] * len(sweep_extra)))
    if not a.no_plot:
        sweep_tradeoff_plot(d, [r[0] for r in rows], [r[5] for r in rows], [r[6] for r in rows],
                            f"{a.param}{unit}", getattr(a, "iso_ioff", None))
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
            if (a.param in ("L", "Na") or (a.param == "dope" and dope_unit == "")) and min(x) > 0:
                k.set_xscale("log")
        fig.tight_layout(); save_fig(fig, d / "sweep.png")
    say(); say(f"results: {d}")
    if no_off:
        bad = ", ".join(f"{rows[k][0]:g}" for k in no_off)
        print(f"pmmd: warning: no off-state (or no on-state) at {a.param} = {bad}: V_t, SS and DIBL are "
              "nan there (see run.log)", file=sys.stderr)
    return 0


def _sweep_doping_plot(a, d, raw, filled) -> None:
    """sweep_doping.png / .csv: the vertical and lateral doping cuts for every swept value."""
    from .solvers.poisson2d_bulk import MOS2D
    kw = {k: v for k, v in device_kwargs(a).items() if k != "doping"}
    rows = []
    plt, ieee = figure()
    fig, ax = plt.subplots(1, 2, figsize=ieee.figsize(2, 0.34))
    for k, (v, prof) in enumerate(zip(raw, filled, strict=True)):
        m = MOS2D(hc=GRIDS[a.grid], doping=prof, **kw)
        i, j0 = int(np.argmin(np.abs(m.x - 0.5 * (m.xs + m.xd)))), m.j0
        y, x = m.y[j0:] * 1e7, m.x * 1e7
        ax[0].semilogy(y, np.maximum(m.na[i, j0:], 1e14), color=f"C{k % 10}", label=f"{{v}} = {v}")
        ax[1].semilogy(x, np.maximum(np.abs(m.net[:, j0 + 1]), 1e14), color=f"C{k % 10}")
        rows += [[v, "vertical", yy, nd, na] for yy, nd, na in zip(y, m.nd[i, j0:], m.na[i, j0:], strict=True)]
    write_csv(d / "sweep_doping.csv", ["value", "cut", "position_nm", "ND_cm3", "NA_cm3"], rows)
    ax[0].set(xlabel="depth y (nm)", ylabel=r"$N_A$ (cm$^{-3}$)", ylim=(1e15, None))
    ax[0].set_title("(a) acceptors, channel centre", fontsize=7); ax[0].legend(fontsize=5)
    ax[1].set(xlabel="x (nm)", ylabel=r"|net| (cm$^{-3}$)")
    ax[1].set_title("(b) |net doping| along the surface", fontsize=7)
    fig.tight_layout()
    if not a.no_plot:
        save_fig(fig, d / "sweep_doping.png")
    plt.close(fig)


def cmd_doping(a) -> int:
    """Doping profile only (no bias solve): doping.csv and doping.png; --show opens it."""
    d = out_dir(a, "doping"); start_log(d, "doping", a)
    say(f"doping profile  |  {describe(a)}")
    m = make_device(a)                               # depletion-depth and body-type warnings
    say(f"  channel: gate length {m.gate_length * 1e7:.4g} nm (L + 2 x overlap), S/D edges {m.L * 1e7:.4g} nm "
        f"apart (L), metallurgical length {m.metallurgical_length() * 1e7:.4g} nm")
    added = f" ({m.grid_added:+d} lines for the doping profiles)" if m.grid_added else ""
    say(f"  grid: {m.nx} x {m.ny} nodes{added}")
    rows = list(csv.reader(open(d / "doping.csv", encoding="utf-8")))[1:]
    for cut in ("vertical", "lateral"):
        v = [r for r in rows if r[0] == cut]
        na = [float(r[3]) if float(r[3]) >= 1 else 0.0 for r in v]
        nd = [float(r[2]) if float(r[2]) >= 1 else 0.0 for r in v]
        say(f"  {cut:8s} cut: N_A {min(na):.3g} .. {max(na):.3g}, N_D {min(nd):.3g} .. {max(nd):.3g} cm^-3")
    say(); say(f"results: {d}")
    return 0


def cmd_batch(a) -> int:
    """Run one command over the variants of a YAML deck and compare them (see pmmd.batch)."""
    from . import batch
    return _run_deck(batch.load(a.deck), a, f"batch {a.deck}")


def cmd_compare(a) -> int:
    """Compare doping types from the library: one run each, or a sweep for each."""
    from . import doping_lib
    lib_path = doping_lib.find(a.doping_lib)
    types = doping_lib.load(lib_path)
    if a.list:
        say(f"doping types in {lib_path}:")
        w = max(len(n) for n in types)
        for n, t in types.items():
            say(f"  {n:{w}s}  {t['description']}")
        return 0
    names = list(types) if a.types in (None, "all") else [s.strip() for s in a.types.split(",") if s.strip()]
    for extra in (a.relative_to, a.highlight):           # the reference must be run too
        if extra and extra not in names:
            names.insert(0, extra)
    unknown = [n for n in names if n not in types]
    if unknown:
        raise ValueError(f"unknown doping type(s) {', '.join(unknown)}; the library has: {', '.join(types)}")
    a.view_groups = {n: types[n]["group"] for n in names} if a.group else {}
    common: dict = {"doping_lib": str(lib_path.resolve())}
    for item in a.set or []:
        if "=" not in item:
            raise ValueError(f"--set needs KEY=VALUE, got {item!r}")
        k, v = (s.strip() for s in item.split("=", 1))
        if k == "dope":
            common.setdefault("dope", []).append(v)
        else:
            common[k] = v
    command = a.run_command
    if str(common.get("iso_ioff", "")).lower() == "auto":   # equal I_off = the reference's own I_off
        del common["iso_ioff"]
        a.fair = True
    if a.fair:
        if a.sweep or command not in ("extract", "design"):
            raise ValueError("--fair (and --set iso_ioff=auto) needs --command extract or design, without --sweep")
        a.fair_ref = a.relative_to or ("baseline" if "baseline" in names else names[0])
        if a.fair_ref not in names:
            names.insert(0, a.fair_ref)
        common.setdefault("span_up", "0.4")
    if a.sweep:
        if not a.values:
            raise ValueError("--sweep needs --values, e.g. --sweep L --values 200nm,100nm,60nm")
        command = "sweep"
        common.update(param=a.sweep, values=a.values)
    deck = {"command": command, "common": common, "variants": {n: {"doping_type": n} for n in names}}
    what = f"sweep of {a.sweep}" if a.sweep else command
    return _run_deck(deck, a, f"compare doping types ({what})")


def _run_deck(deck: dict, a, title: str) -> int:
    import concurrent.futures as cf

    from . import batch
    argvs = batch.check(deck)                      # every variant parsed before anything runs
    for opt in ("highlight", "relative_to"):
        if getattr(a, opt, None) and getattr(a, opt) not in argvs:
            raise ValueError(f"--{opt.replace('_', '-')} {getattr(a, opt)}: not a variant "
                             f"(variants: {', '.join(argvs)})")
    say(f"{title}: pmmd {deck['command']} over {len(argvs)} variant(s)")
    w = max(16, *(len(n) for n in argvs))
    for name, argv in argvs.items():
        shown = [x for x in argv[1:] if not x.startswith("--doping-lib=")]
        say(f"  {name:{w}s} " + (" ".join(shown) or "(defaults)"))
    if a.check:
        say("deck OK (--check: nothing run)")
        return 0
    stem = "compare" if a.command_name == "compare" else "batch"
    out = a.out or pathlib.Path("sim-results") / f"{stem}_{datetime.datetime.now():%Y%m%d_%H%M%S}"
    out.mkdir(parents=True, exist_ok=True)
    jobs = max(1, min(a.jobs, len(argvs)))
    say(f"running with {jobs} job(s) -> {out}")
    results = []
    with cf.ThreadPoolExecutor(jobs) as ex:
        futs = {ex.submit(batch._run_one, n, v, out, a.log_dir, a.no_plot): n for n, v in argvs.items()}
        for f in cf.as_completed(futs):
            r = f.result()
            results.append(r)
            say(f"  {r['variant']:{w}s} " + ("done" if r["rc"] == 0 else "done, but the device does not turn "
                                              "off (V_t, SS, DIBL nan)" if r["rc"] == NO_OFF_STATE
                                              else f"FAILED: {r['error']}") + f" in {r['time_s']:.0f} s")
    order = list(argvs)
    results.sort(key=lambda r: order.index(r["variant"]))
    with open(out / "batch.log", "w", encoding="utf-8") as f:
        f.write(f"{title}\ncommand: {deck['command']}\n")
        for r in results:
            f.write(f"{r['variant']}: rc={r['rc']} time_s={r['time_s']:.1f} cmd={' '.join(r['cmd'][1:])}\n")
    header, rows = batch.summarize(results, out)
    say()
    say(fitted_table(header, rows, ["{}", "{}", "{:.0f}", "{:.4g}", "{:.4g}"] + ["{:.4g}"] * (len(header) - 5),
                     wide=getattr(a, "wide", False)))
    if getattr(a, "fair", False):
        fh, frows, note = batch.fair_table(results, out, a.fair_ref)
        say(); say(f"fair comparison against {a.fair_ref} (I_on change; {note}):")
        say(table(fh, frows, ["{}", "{:.4g}", "{:.4g}", "{:.3g}", "{:+.1f}", "{:+.1f}", "{:+.1f}", "{:+.1f}"]))
        write_csv(out / "fair.csv", fh, frows)
    from .doping_plots import View
    view = View(cut_depth_nm=a.cut_depth * 1e7 if a.cut_depth else None, ymax_nm=a.ymax * 1e7 if a.ymax else None,
                highlight=a.highlight, relative_to=a.relative_to, absolute=a.abs_doping,
                groups=getattr(a, "view_groups", {}))
    files = [] if a.no_plot else batch.plots(results, out, keep_open=bool(SHOW.get("backend")), view=view)
    if (out / "sweep_compare.csv").exists():
        h, data = batch._read_csv(out / "sweep_compare.csv")
        say(); say(table(h, [[r[0]] + [float(v) for v in r[1:]] for r in data],
                         ["{}", "{:g}"] + ["{:.4g}"] * (len(h) - 2)))
    say(); say(f"results: {out}")
    failed = sum(r["rc"] not in (0, NO_OFF_STATE) for r in results)
    no_off = [r["variant"] for r in results if r["rc"] == NO_OFF_STATE]
    if no_off:
        say(f"no off-state (punch-through) in: {', '.join(no_off)}; their V_t, SS and DIBL are nan")
    if failed:
        say(f"{failed} variant(s) failed: see <variant>/stderr.txt")
    pngs = [f for f in files if f.suffix == ".png"]
    if SHOW and pngs:
        from .plotting import show as display
        if not SHOW["backend"]:
            say(f"plots:   {SHOW['reason']}")
        display.show(pngs, SHOW["backend"], say)
    return 1 if failed else 0


def parse_cut(text: str) -> tuple[str, float]:
    """'x=20nm' (vertical line, from the source junction) or 'y=1nm' (horizontal line, depth below
    the Si surface; negative = in the dielectric) -> (axis, length cm)."""
    axis, sep, val = str(text).partition("=")
    axis = axis.strip().lower()
    if not sep or axis not in ("x", "y"):
        raise argparse.ArgumentTypeError(f"cutline {text!r}: use x=POSITION (from the source junction) "
                                         "or y=DEPTH (below the Si surface), e.g. x=20nm or y=1nm")
    return axis, length(val)


def cmd_maps(a) -> int:
    no_p_type(a, "maps")
    from . import fields
    names = list(a.fields) if a.fields else []
    for nm in names:
        if nm not in fields.FIELDS:
            raise ValueError(f"unknown field {nm!r} in --fields: use {', '.join(fields.FIELDS)}")
    vgs = list(a.vgs)
    if len(vgs) > 1 and not a.animate:
        raise ValueError("maps takes one --vgs value; give a list or range (e.g. 0:1:0.1) with --animate")
    vg = vgs[-1]
    d = out_dir(a, "maps"); start_log(d, "maps", a)
    say(f"device maps at V_GS = {', '.join(f'{v:g}' for v in vgs)} V, V_DS = {a.vds:g} V  |  {describe(a)}")
    dev = make_device(a)
    frames = ([s for *_, s in solve_biases(dev, vgs, [a.vds], lambda m, g, v: fields.Snapshot(m))]
              if a.animate else None)
    if not a.animate:
        steps = voltages(f"0:{a.vds}:{max(a.vds / 10, 0.05)}") if a.vds > 0 else np.array([0.0])
        for v in steps:                                  # ramp the drain for robust convergence
            solve_point(dev, vg, float(v))
        if steps[-1] != a.vds:
            solve_point(dev, vg, a.vds)
    i = dev.drain_current() * UA_PER_UM
    x, ps = dev.surface()
    xb, pmin, _ = dev.barrier()
    write_csv(d / "surface_potential.csv", ["x_nm", "psi_s_V"], zip(x * 1e7, ps, strict=True))
    ex, ey = fields.electric_field(dev)
    jx, jy = dev.current_density()
    np.savez_compressed(d / "fields.npz", x_cm=dev.x, y_cm=dev.y, psi_V=dev.psi, n_cm3=dev.n, phin_V=dev.phin,
                        p_cm3=dev.hole_density(), Ex_V_cm=ex, Ey_V_cm=ey, Jx_A_cm2=jx, Jy_A_cm2=jy,
                        net_doping_cm3=dev.net)
    say(); say(table(["quantity", "value"], [("I_D (uA/um)", f"{i:.4g}"),
                                             ("barrier height psi_min (V)", f"{pmin:.4f}"),
                                             ("barrier position (nm)", f"{xb * 1e7:.1f}"),
                                             ("Gummel iterations (last)", f"{dev.history[-1]}")], ["{}", "{}"]))
    cuts = []
    for axis, at in a.cut or []:
        pos = dev.xs + at if axis == "x" else at
        lim = (dev.x[0], dev.x[-1]) if axis == "x" else (dev.y[0], dev.y[-1])
        if not lim[0] <= pos <= lim[1]:
            raise ValueError(f"--cut {axis}={at * 1e7:g}nm is outside the device")
        coord, vals = fields.cutline(dev, axis, pos, list(fields.FIELDS))
        tag = f"{axis}_{at * 1e7:g}nm"
        cname = "y_nm" if axis == "x" else "x_nm"
        write_csv(d / f"cut_{tag}.csv", [cname] + [f"{k}_{fields.RAW_UNITS[k].replace('/', '_per_')}" for k in vals],
                  zip(coord * 1e7, *vals.values(), strict=True))
        cuts.append((axis, at, pos, coord, vals, tag))
        say(f"  cutline {axis} = {at * 1e7:g} nm{' from the source junction' if axis == 'x' else ' depth'}: "
            f"cut_{tag}.csv ({len(coord)} points, {len(vals)} fields)")
    if not a.no_plot:
        plt, ieee = figure()
        ymax = min(a.ymax * 1e7, dev.y.max() * 1e7)
        title = f"L = {a.L * 1e7:g} nm, $V_{{GS}}$ = {vg:g} V, $V_{{DS}}$ = {a.vds:g} V"
        if not names:                                  # the classic three panels
            fig, ax = plt.subplots(1, 3, figsize=(10, 3.0), layout="constrained")
            X, Y = dev.X * 1e7, dev.Y * 1e7
            c0 = ax[0].contourf(X, Y, dev.psi, 40, cmap="viridis"); fig.colorbar(c0, ax=ax[0], label=r"$\psi$ (V)")
            j = dev.j0
            c1 = ax[1].contourf(X[:, j:], Y[:, j:], np.log10(np.maximum(dev.n, 1))[:, j:], 40, cmap="magma")
            fig.colorbar(c1, ax=ax[1], label=r"log$_{10}$ n (cm$^{-3}$)")
            for k, tt in zip(ax[:2], ["potential", "electron density"], strict=True):
                k.set_ylim(ymax, -dev.tox * 1e7)
                k.set_xlabel("x (nm)"); k.set_ylabel("y (nm)"); k.set_title(tt, fontsize=8)
            ax[2].plot(x * 1e7, ps); ax[2].axvline(xb * 1e7, color="0.5", ls=":")
            ax[2].set_xlabel("x (nm)"); ax[2].set_ylabel(r"$\psi_s$ (V)")
            ax[2].set_title("surface potential", fontsize=8)
            map_axes = list(ax[:2])
        else:
            nc = min(3, len(names)); nr = -(-len(names) // nc)
            fig, ax = plt.subplots(nr, nc, figsize=(3.5 * nc, 2.7 * nr), layout="constrained", squeeze=False)
            for k, nm in enumerate(names):
                fields.draw_map(fig, ax.flat[k], dev, nm, ymax)
            for k in range(len(names), nr * nc):
                ax.flat[k].set_visible(False)
            map_axes = list(ax.flat[:len(names)])
        for k in map_axes:                             # where the cutlines are
            for axis, _, pos, *_ in cuts:
                (k.axvline if axis == "x" else k.axhline)(pos * 1e7, color="c", lw=0.7, ls=":")
        fig.suptitle(title, fontsize=9)
        save_fig(fig, d / "maps.png", dpi=200)
        if cuts:
            show = names or ["psi", "n", "E", "J"]
            nc = min(4, len(show)); per = -(-len(show) // nc)            # rows of panels per cutline
            fig, ax = plt.subplots(len(cuts) * per, nc, figsize=(2.7 * nc, 2.1 * len(cuts) * per),
                                   layout="constrained", squeeze=False)
            for r, (axis, at, _, coord, vals, _) in enumerate(cuts):
                for m in range(len(show), per * nc):
                    ax[r * per + m // nc, m % nc].set_visible(False)
                for c, nm in enumerate(show):
                    k, val = ax[r * per + c // nc, c % nc], vals[nm]
                    if nm == "E":
                        val = val / 1e6
                    if nm in ("n", "p", "J"):
                        k.semilogy(coord * 1e7, np.where(val > 0, val, np.nan), ls="-")
                    elif nm == "doping":
                        k.semilogy(coord * 1e7, np.abs(np.where(val != 0, val, np.nan)), ls="-")
                    else:
                        k.plot(coord * 1e7, val, ls="-")
                    if axis == "x":
                        k.axvline(0, color="0.5", lw=0.5)
                        for _, _, ytop in fields.layer_bounds(dev):
                            k.axvline(ytop * 1e7, color="0.8", lw=0.5)
                        k.set_xlim(-dev.tox * 1e7 * 1.1, ymax)
                    else:
                        for xj in (dev.xs * 1e7, dev.xd * 1e7):
                            k.axvline(xj, color="0.7", lw=0.5, ls=":")
                    k.set_xlabel("y (nm)" if axis == "x" else "x (nm)")
                    k.set_ylabel(f"{nm} ({'MV/cm' if nm == 'E' else fields.RAW_UNITS[nm]})", fontsize=6)
                    where = f"x = {at * 1e7:g} nm" if axis == "x" else f"depth {at * 1e7:g} nm"
                    k.set_title(f"{fields.FIELDS[nm][0]}, {where}", fontsize=6)
            fig.suptitle(title, fontsize=8)
            save_fig(fig, d / "cuts.png")
        if a.animate:
            show = names or ["psi", "n"]
            q = {nm: np.array([fields.quantity(s, nm) for s in frames]) for nm in show}
            vlim = {nm: (float(np.nanmin(v)), float(np.nanmax(v))) for nm, v in q.items()}
            nc = min(3, len(show)); nr = -(-len(show) // nc)
            fig = plt.figure(figsize=(3.5 * nc, 2.7 * nr), layout="constrained")

            def draw(k):
                fig.clf()
                axs = fig.subplots(nr, nc, squeeze=False)
                for m, nm in enumerate(show):
                    fields.draw_map(fig, axs.flat[m], frames[k], nm, ymax, vlim=vlim[nm])
                for m in range(len(show), nr * nc):
                    axs.flat[m].set_visible(False)
                fig.suptitle(f"L = {a.L * 1e7:g} nm, $V_{{GS}}$ = {frames[k].VG:.2f} V, "
                             f"$V_{{DS}}$ = {a.vds:g} V", fontsize=9)
            gif = save_gif(fig, draw, len(frames), d / "maps.gif", a.fps)
            say(f"  animation: {gif.name} ({len(frames)} frames, {a.fps:g} frames/s; "
                "same colour scale in every frame)")
    say(); say(f"results: {d}")
    return 0


def solve_biases(dev, vgs, vds, grab):
    """Solve every (V_GS, V_DS) pair with continuation (drain ramped, gate stepped upwards) and
    call grab(dev, vg, vd) at each; returns [(vg, vd, grab result), ...] in the order solved."""
    out, vd_now = [], 0.0
    vgs = sorted(float(v) for v in vgs)
    for vd in sorted(float(v) for v in vds):
        if vd != vd_now:                              # ramp the drain at the first gate voltage
            step = max(abs(vd - vd_now) / 10, 0.05)
            for v in np.arange(vd_now, vd, step if vd > vd_now else -step)[1:]:
                solve_point(dev, vgs[0], float(v))
            vd_now = vd
        for vg in vgs:
            solve_point(dev, vg, vd)
            out.append((vg, vd, grab(dev, vg, vd)))
    return out


def bias_label(vg, vd, vgs, vds) -> str:
    parts = (([f"$V_{{GS}}$={vg:g}"] if len(set(vgs)) > 1 else [])
             + ([f"$V_{{DS}}$={vd:g}"] if len(set(vds)) > 1 else []))
    return ", ".join(parts) or f"$V_{{GS}}$={vg:g}, $V_{{DS}}$={vd:g}"


ANIMATIONS: list = []        # animations kept alive so that --show plays them in their window


def save_gif(fig, draw, n, path, fps) -> pathlib.Path:
    """Animate draw(k) over n frames into a GIF (Pillow). With --show in a window the same
    animation also plays (in a loop) in its figure window."""
    from matplotlib.animation import FuncAnimation, PillowWriter
    anim = FuncAnimation(fig, draw, frames=n, interval=1000.0 / fps, blit=False, repeat=True)
    anim.save(path, writer=PillowWriter(fps=fps))
    if SHOW.get("backend"):
        ANIMATIONS.append(anim)
    return pathlib.Path(path)


def cut_position(a, dev):
    """--x (nm from the source junction, default the channel centre) as a device x (cm)."""
    return dev.xs + (a.x if a.x is not None else 0.5 * (dev.xd - dev.xs))


def cmd_bands(a) -> int:
    no_p_type(a, "bands")
    """Band diagrams: vertical through the gate stack at one x, lateral along the channel at one depth."""
    from . import fields
    vgs, vds = list(a.vgs), list(a.vds)
    n = len(vgs) * len(vds)
    if n > 8 and not a.animate:
        raise ValueError(f"{n} bias points: overlaying more than 8 is unreadable; "
                         "use fewer, or --animate for a GIF")
    d = out_dir(a, "bands"); start_log(d, "bands", a)
    layers = gate_layers(a)
    names = [nm for nm, _, _ in layers]
    say(f"band diagrams at V_GS = {', '.join(f'{v:g}' for v in vgs)} V, V_DS = {', '.join(f'{v:g}' for v in vds)} V"
        f"  |  {describe(a)}")
    dev = make_device(a)
    xcut = cut_position(a, dev)
    if not dev.x[0] <= xcut <= dev.x[-1]:
        raise ValueError(f"--x {a.x * 1e7:g} nm is outside the device "
                         f"(source junction at 0, drain at {a.L * 1e7:g} nm)")
    def grab(m, vg, vd):
        """Vertical and lateral bands, the field in each dielectric layer (V/cm), I_D."""
        col = m.psi[int(np.argmin(np.abs(m.x - xcut)))]
        at = lambda yy: col[int(np.argmin(np.abs(m.y - yy)))]
        eox = [float(-(at(ybot) - at(ytop)) / (ybot - ytop))             # E_y = -d psi / dy, + into Si
               for _, ybot, ytop in fields.layer_bounds(m)]
        return (fields.bands_vertical(m, xcut, names), fields.bands_lateral(m, a.cut_depth), eox,
                m.drain_current() * UA_PER_UM)

    res = solve_biases(dev, vgs, vds, grab)
    y = dev.y * 1e7
    hdr, cols = ["y_nm"], [y]
    for vg, vd, (v, _, _, _) in res:
        for key in ("Ec", "Ev", "EFn", "Ec_ox", "Ev_ox"):
            hdr.append(f"{key}_eV_VGS_{vg:g}_VDS_{vd:g}"); cols.append(v[key])
    write_csv(d / "bands_vertical.csv", hdr, zip(*cols, strict=True))
    hdr, cols = ["x_nm"], [dev.x * 1e7]
    for vg, vd, (_, lat, _, _) in res:
        for key in ("Ec", "Ev", "EFn"):
            hdr.append(f"{key}_eV_VGS_{vg:g}_VDS_{vd:g}"); cols.append(lat[key])
    write_csv(d / "bands_lateral.csv", hdr, zip(*cols, strict=True))
    ch = (dev.x >= dev.xs) & (dev.x <= dev.xd)
    rows = []
    for vg, vd, (v, lat, eox, i_d) in res:
        k0 = int(np.argmin(np.abs(dev.y)))
        rows.append([vg, vd, i_d, float(v["Ec"][k0] - v["EFn"][k0]), float(np.max(lat["Ec"][ch])),
                     " / ".join(f"{e / 1e6:.3g}" for e in eox[::-1])])
    say(); say(table(["V_GS (V)", "V_DS (V)", "I_D (uA/um)", "E_c - E_Fn at surface (eV)", "barrier top E_c (eV)",
                      "E_ox per layer, gate side first (MV/cm)"], rows,
                     ["{:g}", "{:g}", "{:.4g}", "{:.3f}", "{:.3f}", "{}"]))
    say(f"  vertical cut at x = {(xcut - dev.xs) * 1e7:g} nm from the source junction; lateral at depth "
        f"{res[0][2][1]['depth'] * 1e7:g} nm; energies from the source Fermi level")
    if len(layers) > 1:
        say("  E_ox: k_i E_i is the same in every layer (displacement continuity): "
            "the high-k layer has the low field")
    if not a.no_plot:
        plt, ieee = figure()
        ymax = min(a.ymax * 1e7, y[-1])

        tox_nm = dev.tox * 1e7

        def frame(sel, axz, axv, axl):
            for ax_ in (axz, axv, axl):
                ax_.clear()
            rs = [(bias_label(vg, vd, vgs, vds), r[0], r[1]) for vg, vd, r in sel]
            for ax_, xl in ((axz, (-1.6 * tox_nm - 0.4, max(3.0, 0.6 * tox_nm))), (axv, (-1.6 * tox_nm - 0.4, ymax))):
                fields.shade_layers(ax_, dev, names)
                fields.draw_vertical(ax_, rs)
                ax_.set_xlim(*xl); ax_.set_xlabel("y (nm)"); ax_.set_ylabel("E (eV)")
            fields.draw_lateral(axl, rs)
            axz.set_title("(a) gate stack (zoom): gate | dielectric | Si", fontsize=7)
            axv.set_title(f"(b) vertical, x = {(xcut - dev.xs) * 1e7:g} nm from the source", fontsize=7)
            xm = dev.x * 1e7
            axl.set_xlim(xm[0], xm[-1])
            for xj in (dev.xs * 1e7, dev.xd * 1e7):
                axl.axvline(xj, color="0.7", lw=0.5, ls=":")
            axl.set_xlabel("x (nm)"); axl.set_ylabel("E (eV)")
            axl.set_title(f"(c) along the channel, depth {res[0][2][1]['depth'] * 1e7:g} nm", fontsize=7)
            axv.legend(fontsize=5, loc="best")
            if lims:
                axz.set_ylim(*lims[0]); axv.set_ylim(*lims[1]); axl.set_ylim(*lims[1])

        size = ieee.figsize(2, 0.36)
        fig, (axz, axv, axl) = plt.subplots(1, 3, figsize=size, gridspec_kw=dict(width_ratios=[0.8, 1, 1.2]))
        show = res if len(res) <= 8 else [res[0], res[len(res) // 2], res[-1]]
        lims = None
        frame(show, axz, axv, axl)
        fig.suptitle(f"L = {a.L * 1e7:g} nm, {stack_text(layers)}   solid: $E_c$, $E_v$ (thin: dielectric); "
                     "dashed: $E_{Fn}$; thick: gate $E_F$; dotted: $E_{Fp}$", fontsize=6)
        fig.tight_layout(); fig.pmmd_plain = True; save_fig(fig, d / "bands.png")
        if a.animate:
            allz = np.concatenate([np.r_[r[0]["Ec"], r[0]["Ev"], r[0]["Ec_ox"], r[0]["Ev_ox"], r[0]["EFgate"]]
                                   for _, _, r in res])
            alll = np.concatenate([np.r_[r[0]["Ec"], r[0]["Ev"], r[1]["Ec"], r[1]["Ev"], r[0]["EFgate"]]
                                   for _, _, r in res])
            pad = lambda z: (np.nanmin(z) - 0.2, np.nanmax(z) + 0.2)
            lims = (pad(allz), pad(alll))
            fig2, axs = plt.subplots(1, 3, figsize=size, gridspec_kw=dict(width_ratios=[0.8, 1, 1.2]))

            def draw(k):
                frame([res[k]], *axs)
                fig2.suptitle(f"L = {a.L * 1e7:g} nm   $V_{{GS}}$ = {res[k][0]:.2f} V, "
                              f"$V_{{DS}}$ = {res[k][1]:.2f} V", fontsize=7)
                fig2.tight_layout()
            gif = save_gif(fig2, draw, len(res), d / "bands.gif", a.fps)
            say(f"  animation: {gif.name} ({len(res)} frames, {a.fps:g} frames/s)")
    say(); say(f"results: {d}")
    return 0


def cmd_plot(a) -> int:
    """Redraw or overlay saved runs from their CSV files (no simulation)."""
    from . import replot
    runs = [pathlib.Path(r) for r in a.runs]
    for r in runs:
        if not r.is_dir():
            raise ValueError(f"run folder not found: {r}")
    labels = [u.strip() for u in a.labels.split(",")] if a.labels else [r.name for r in runs]
    if len(labels) != len(runs):
        raise ValueError(f"--labels has {len(labels)} names for {len(runs)} runs")
    avail = replot.available(runs)
    common = [n for n, rs in avail.items() if len(rs) == len(runs)]
    if a.list:
        say(f"plots for {len(runs)} run(s) (* = in every run; pmmd plot RUN... --what NAME):")
        for n, rs in avail.items():
            say(f"  {'*' if len(rs) == len(runs) else ' '} {n:24s} {', '.join(r.name for r in rs)}")
        return 0
    want = [u.strip() for u in a.what.split(",")] if a.what else common
    if not want:
        raise ValueError("no plot is common to all these runs: see --list, and pick with --what")
    for n in want:
        if n not in avail:
            raise ValueError(f"no {n}.csv (or {n} data) in the runs: see pmmd plot {' '.join(a.runs)} --list")
        missing = [r.name for r in runs if r not in avail[n]]
        if missing:
            raise ValueError(f"{n}: missing in {', '.join(missing)}")
    d = out_dir(a, "plot")
    say(f"plotting {', '.join(want)} from {len(runs)} run(s): {', '.join(labels)}")
    plt, _ = figure()
    files = []
    for n in want:
        if n == "design":
            from .design_plots import design_figure
            colors = plt.rcParams["axes.prop_cycle"].by_key()["color"]
            fig = design_figure(d, [(r, lab, colors[k % len(colors)]) for k, (r, lab) in
                                    enumerate(zip(runs, labels, strict=True))], a.title or "")
        elif n == "fom":
            fig, qs = replot.fom_figure(runs, labels, a.title or "")
            if not qs:
                say("  fom: no figure of merit is in every run; skipped")
                continue
        else:
            fig = replot.curves_figure(n, runs, labels, a.log, a.title or n)
        files += save_fig(fig, d / f"plot_{n}.png")
        if not SHOW.get("backend"):
            plt.close(fig)
        say(f"  plot_{n}.png")
    pngs = [f for f in files if f.suffix == ".png"]
    if SHOW and pngs:
        from .plotting import show as display
        if not SHOW["backend"]:
            say(f"plots:   {SHOW['reason']}")
        display.show(pngs, SHOW["backend"], say)
    say(); say(f"results: {d}")
    return 0


VARIATION_OWN = {"--vary", "--local", "--W", "--grain", "--sigma-phi", "--ler", "--ler-corr",
                 "-n", "--samples", "--seed", "-j", "--jobs", "--no-sensitivity", "--timeout", "--out",
                 "--log-dir", "--no-plot", "--show", "--no-show", "--format", "--dpi", "--keep-going"}


def cmd_variation(a) -> int:
    """Monte Carlo process variation: extract over random devices, statistics, sensitivities."""
    import concurrent.futures as cf
    import math

    from . import batch, local, variation as var
    if not a.vary and not a.local:
        raise ValueError("variation: give --vary (global spread), --local (random dopants, grains, edges) or both")
    specs = var.parse_vary(a.vary) if a.vary else []
    if a.local:
        from .localcmd import check as check_local, pick_sources
        check_local(a)
        src = pick_sources(a, None if a.local == "all" else a.local)
        width = a.W or a.L
        say(f"local spread of a device of W = {width * 1e7:g} nm ({', '.join(local.SOURCES[s] for s in src)}) ...")
        level = LOG.level
        LOG.setLevel(logging.WARNING)                             # no bias-point lines: there is no run log yet
        try:
            loc = local.device(a, src, a.vds_sat, width)
        finally:
            LOG.setLevel(level)
        for s in src:
            on_l = s == "ler"
            specs.append(var.Spec(s, loc["sigma_l"] if on_l else loc["sigma"][s], False, "L" if on_l else "phi_m"))
    names = {sp.param for sp in specs}
    if "tox" in names and (a.gate_stack or a.eot is not None):
        raise ValueError("--vary tox: the oxide is set by --gate-stack / --eot; vary eot instead")
    if "eot" in names and a.tox is not None:
        raise ValueError("--vary eot: the oxide is set by --tox; vary tox instead")
    if a.samples < 2:
        raise ValueError("-n must be at least 2 samples")
    layers = gate_layers(a)
    base = {"L": a.L, "tox": a.tox if a.tox is not None else (None if (a.gate_stack or a.eot is not None)
                                                              else layers[0][2]),
            "eot": eot_of(layers), "xj": a.xj, "Na": a.Na,
            "phi_m": phi_m_of(a),                                                 # the default gate
            "mu0": a.mu0,
            "qf": getattr(a, "qf", 0.0), "dit": getattr(a, "dit", 0.0), "T": a.T}
    var.check(specs, base)
    dev_argv = var.strip_options(ARGV[1:], a._parser, VARIATION_OWN, drop_gate="phi_m" in names)
    if "phi_m" in names and a.gate is not None:
        dev_argv.append(f"--phi-m={base['phi_m']:.10g}")        # the gate material, as a number to vary
    samples = var.draw(specs, base, a.samples, a.seed)
    runs = {"nominal": []}
    if not a.no_sensitivity:
        for sp in specs:
            s = var.sigma_abs(sp, base[sp.param])
            runs[f"plus_{sp.name}"] = var.overrides({sp.param: base[sp.param] + s})
            runs[f"minus_{sp.name}"] = var.overrides({sp.param: base[sp.param] - s})
    width = len(str(a.samples))
    for i, sv in enumerate(samples, 1):
        runs[f"mc_{i:0{width}d}"] = var.overrides(var.combine(specs, base, sv))
    out = a.out or pathlib.Path("sim-results") / f"variation_{datetime.datetime.now():%Y%m%d_%H%M%S}"
    (out / "runs").mkdir(parents=True, exist_ok=True)
    jobs = max(1, min(a.jobs, len(runs)))
    say(f"process variation: {', '.join(sp.text() for sp in specs)} (1 sigma, Gaussian cut at 3 sigma, "
        f"seed {a.seed})  |  {describe(a)}")
    say(f"{a.samples} Monte Carlo samples + nominal" + ("" if a.no_sensitivity else f" + {2 * len(specs)} "
        "sensitivity runs (+-1 sigma)") + f" = {len(runs)} extract runs, {jobs} job(s) -> {out}")
    # the nominal device first: it must work, and its time sets the timeout of the others
    nom = batch._run_one("nominal", ["extract", *dev_argv], out / "runs", a.log_dir, True)
    if nom["rc"] not in (0, NO_OFF_STATE):
        raise ValueError(f"the nominal device failed: {nom['error']} (see {out / 'runs' / 'nominal'})")
    timeout = None if a.timeout == 0 else (a.timeout or max(60.0, 5 * nom["time_s"]))
    say(f"  nominal done in {nom['time_s']:.0f} s" + (f"; a run taking more than {timeout:.0f} s is stopped and "
                                                       "left out (--timeout)" if timeout else ""))
    res, done, step = {"nominal": nom}, 1, max(1, len(runs) // 10)
    with cf.ThreadPoolExecutor(jobs) as ex:
        futs = {ex.submit(batch._run_one, n, ["extract", *dev_argv, *ov], out / "runs", a.log_dir, True, timeout): n
                for n, ov in runs.items() if n != "nominal"}
        for f in cf.as_completed(futs):
            r = f.result(); res[r["variant"]] = r; done += 1
            if done % step == 0 or done == len(runs):
                say(f"  {done}/{len(runs)} runs done")
    fom = {n: var.read_fom(out / "runs" / n) for n in runs}
    failed = [n for n in runs if res[n]["rc"] not in (0, NO_OFF_STATE) or not fom[n]]
    if "nominal" in failed:
        raise ValueError(f"the nominal device failed: {res['nominal']['error']} (see {out / 'runs' / 'nominal'})")
    rows = []
    for i, sv in enumerate(samples, 1):
        n = f"mc_{i:0{width}d}"
        if n in failed:
            continue
        rows.append({**fom[n], **{"_" + k: v for k, v in sv.items()}})
    if failed:
        more = " ..." if len(failed) > 8 else ""
        slow = sum(res[n]["rc"] == batch.TIMED_OUT for n in failed)
        why = f" ({slow} timed out)" if slow else ""
        say(f"  {len(failed)} run(s) failed{why} and are left out: {', '.join(failed[:8])}{more}")
    no_sens = [sp.name for sp in specs if not a.no_sensitivity
               and ({f"plus_{sp.name}", f"minus_{sp.name}"} & set(failed))]
    if no_sens:
        say(f"  no sensitivity for {', '.join(no_sens)}: its +-1 sigma run failed (the statistics are not affected)")
    if len(rows) < 2:
        raise ValueError("fewer than 2 Monte Carlo samples succeeded: no statistics")
    hdr = ["sample"] + [f"{sp.name}" + (f": {sp.target}" if sp.target else "")
                        + (" (nm)" if var.PARAMS[sp.param][1] == "length" else "") for sp in specs] \
        + [f"{k} ({u})" for k, _, u, _ in var.FOMS] + ["status"]
    body = []
    for i, sv in enumerate(samples, 1):
        n = f"mc_{i:0{width}d}"
        body.append([n] + [sv[sp.name] * (1e7 if var.PARAMS[sp.param][1] == "length" else 1) for sp in specs]
                    + [fom[n].get(k, math.nan) for k, *_ in var.FOMS]
                    + ["FAIL" if n in failed else batch._status(res[n]["rc"])])
    write_csv(out / "samples.csv", hdr, body)
    st = var.stats(rows, fom["nominal"])
    sh = ["quantity", "unit", "nominal", "mean", "sigma", "sigma/|mean| (%)", "min", "max", "n"]
    write_csv(out / "variation_summary.csv", sh, st)
    say(); say(f"statistics over {len(rows)} samples:")
    blank = lambda v, f: "" if isinstance(v, float) and not math.isfinite(v) else f.format(v)
    fm = ["{}", "{}", "{:.4g}", "{:.4g}", "{:.3g}", "{:.3g}", "{:.4g}", "{:.4g}", "{}"]
    say(table(sh, [[blank(v, f) for v, f in zip(r, fm, strict=True)] for r in st], ["{}"] * len(sh)))
    say(f"  a sigma from {len(rows)} samples is itself uncertain by about +-{100 / math.sqrt(2 * (len(rows) - 1)):.0f}%"
        " (1 sigma); more samples (-n) narrow it")
    sens = []
    if not a.no_sensitivity:
        plus = {sp.name: ({} if sp.name in no_sens else fom[f"plus_{sp.name}"]) for sp in specs}
        minus = {sp.name: ({} if sp.name in no_sens else fom[f"minus_{sp.name}"]) for sp in specs}
        sens = var.sensitivities(specs, plus, minus)
        mc_sigma = {r[0]: r[4] for r in st}
        for r in sens:
            r.append(mc_sigma.get(r[0], math.nan) if r[2].startswith("all") else math.nan)
        sh2 = ["quantity", "unit", "parameter (1 sigma)", "change per +1 sigma", "share of variance (%)",
               "Monte Carlo sigma"]
        write_csv(out / "sensitivity.csv", sh2, sens)
        say(); say("sensitivity, one parameter at a time (change per +1 sigma; linear RSS vs Monte Carlo sigma):")
        keep = [r for r in sens if r[0] in ("V_t,lin", "V_t,sat", "SS", "DIBL", "log10 I_on", "log10 I_off")]
        fm2 = ["{}", "{}", "{}", "{:+.3g}", "{:.0f}", "{:.3g}"]
        say(table(sh2, [[blank(v, f) for v, f in zip(r, fm2, strict=True)] for r in keep], ["{}"] * len(sh2)))
        top = max((r for r in sens if r[0] == "V_t,sat" and not r[2].startswith("all") and math.isfinite(r[4])),
                  key=lambda r: r[4], default=None)
        if top:
            say(f"  V_t,sat spread is dominated by {top[2]} ({top[4]:.0f}% of the variance)")
        if a.local and not no_sens:
            glob, loc_ = var.split_variance(specs, sens, "V_t,sat")
            say(f"  sigma V_t,sat: global (chip to chip) {1e3 * glob:.1f} mV, local (neighbours) {1e3 * loc_:.1f} mV; "
                f"a matched pair differs by {1e3 * math.sqrt(2) * loc_:.1f} mV (1 sigma)")
    if not a.no_plot:
        title = f"{describe(a).split(',')[0]}: {', '.join(sp.text() for sp in specs)}, {len(rows)} samples"
        files = var.plots(out, rows, fom["nominal"], specs, sens, title, bool(SHOW.get("backend")), save_fig)
        say(); say("plots:   " + ", ".join(f.name for f in files if f.suffix == ".png"))
        if SHOW and files:
            from .plotting import show as display
            if not SHOW["backend"]:
                say(f"plots:   {SHOW['reason']}")
            display.show([f for f in files if f.suffix == ".png"], SHOW["backend"], say)
    say(); say(f"results: {out}")
    return 0


def cmd_decks(a) -> int:
    """List the example decks shipped with the package, or copy them to a folder to edit."""
    import shutil

    from . import doping_lib
    root = doping_lib.PACKAGE_DECKS
    files = doping_lib.shipped_decks()
    if not a.copy:
        print(f"example decks shipped with pmmd {__version__} ({root}):")
        for f in files:
            print(f"  {f.relative_to(root).as_posix()}")
        print("use one directly:  pmmd batch decks/doping_variants.yaml   "
              "(a ./decks/ copy wins over the shipped one)")
        print("edit your own:     pmmd decks --copy decks")
        return 0
    dest = pathlib.Path(a.copy)
    clash = [f for f in files if (dest / f.relative_to(root)).exists()]
    if clash and not a.force:
        raise ValueError(f"{len(clash)} file(s) already in {dest} (e.g. {clash[0].relative_to(root).as_posix()}); "
                         "use --force to overwrite")
    for f in files:
        out = dest / f.relative_to(root)
        out.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(f, out)
    print(f"copied {len(files)} file(s) to {dest}/")
    if dest.resolve() == pathlib.Path("decks").resolve():
        print("./decks/doping_types.yaml is now the library pmmd uses from this folder")
    else:
        print(f"use it with --doping-lib {dest / doping_lib.FILE.name} or $PMMD_DOPING_LIB")
    return 0


# ------------------------------------------------------------------ parser
def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="pmmd",
        description="2D drift-diffusion simulator for planar bulk n-MOSFETs (pmmd.solvers.DD2D).",
        epilog="Lengths accept units (100nm, 0.1um); voltage lists are '0.05,1.0' or ranges "
               "'start:stop:step'. Results go to sim-results/<command>_<time>/.")
    p.add_argument("--version", action="version", version=f"pmmd {__version__}")
    sub = p.add_subparsers(dest="command", required=True, metavar="COMMAND")

    s = sub.add_parser("doping", help="doping profile only (no solve): 2D net map, vertical and lateral cuts")
    add_device_args(s)
    s.set_defaults(func=cmd_doping)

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
        g.add_argument("--vg-floor", type=float, default=-1.5,
                       help="a device still on at --vg-min is swept further down, to this V_GS at most "
                            "(default -1.5)")
        g.add_argument("--vg-step", type=float, default=0.05, help="V_GS step (default 0.05)")
        g.add_argument("--icrit", type=float, default=0.1, help="constant-current V_t criterion, uA/um (default 0.1)")
        g.add_argument("--vt-target", type=float, default=None, metavar="V",
                       help="tune the gate work function so that V_t,lin = V (prints the phi_m needed and the "
                            "nearest gate material): equal-V_t comparison of devices")
        g.add_argument("--vt-at", choices=("lin", "sat"), default="lin",
                       help="which V_t --vt-target sets: lin (V_DS = --vds-lin, default) or sat (V_DS = --vds-sat)")
        g.add_argument("--snap-gate", action="store_true",
                       help="with --vt-target: use the nearest listed gate material instead of the exact phi_m")
        g.add_argument("--span-up", type=float, default=0.0, metavar="V",
                       help="extend the saturation sweep V above --von for the I_on-I_off trade-off curve "
                            "(ion_ioff.csv; figures of merit unchanged). compare --fair sets 0.4")
        g.add_argument("--iso-ioff", type=float, default=None, metavar="I_OFF",
                       help="also I_on at this I_off (uA/um, e.g. 1e-3), as if V_t were tuned to it by a "
                            "work-function shift: the fair comparison of devices with different V_t")
        g.add_argument("--output", action="store_true", help="also simulate the output curve for g_ds, r_o and gain")

    s = sub.add_parser("extract", help="figures of merit: V_t, SS, DIBL, I_on, I_off, g_m (and g_ds, gain)")
    add_device_args(s); fom_args(s)
    s.set_defaults(func=cmd_extract)

    s = sub.add_parser("design", help="all design curves: I_D-V_GS (lin/log), I_D-V_DS family, g_m, g_m/I_D, "
                                      "g_ds, C_gg, f_T, and the figures of merit")
    add_device_args(s); fom_args(s)
    s.add_argument("--vgs-out", type=voltages, default=voltages("0.6,0.8,1.0"),
                   help="V_GS of the output curves (default 0.6,0.8,1.0)")
    s.add_argument("--vds-step", type=float, default=0.05, help="V_DS step of the output curves (default 0.05)")
    s.set_defaults(func=cmd_design)

    from .agecmd import cmd_aging
    s = sub.add_parser("aging", help="aging by BTI and hot carriers: traps along the channel, V_t shift and "
                                     "current loss over the years, aged curves, lifetime against V_DD (default 398 K)")
    add_device_args(s)
    s.set_defaults(T=398.0)
    s.add_argument("--vdd", type=float, default=1.2, help="supply voltage: V_GS (and V_DS) of the stress (default 1.2)")
    s.add_argument("--stress-vds", dest="vds_stress", type=float, default=None, metavar="V",
                   help="V_DS of the stress (default: V_DD; 0 = BTI alone, a gate that stays on)")
    s.add_argument("--years", type=positive, default=10.0, help="operating time (default 10)")
    s.add_argument("--duty", type=float, default=1.0, help="fraction of the time under stress (default 1)")
    s.add_argument("--dvt-max", type=positive, default=50.0, help="lifetime criterion: V_t shift, mV (default 50)")
    s.add_argument("--loss-max", type=positive, default=10.0,
                   help="lifetime criterion: loss of I_D in the linear region, %% (default 10)")
    s.add_argument("--bti-scale", type=float, default=1.0,
                   help="factor on the BTI traps, to calibrate to stress data (default 1; 0 = off)")
    s.add_argument("--hci-scale", type=float, default=1.0, help="factor on the hot-carrier traps (default 1; 0 = off)")
    s.add_argument("--alpha-it", type=float, default=2e-13,
                   help="mobility loss by traps, mu / (1 + alpha N), cm^2 (default 2e-13)")
    s.add_argument("--vgs", type=voltages, default=voltages("-0.2:1.2:0.1"),
                   help="V_GS of the fresh and aged curves (default -0.2:1.2:0.1)")
    s.add_argument("--icrit", type=positive, default=0.1,
                   help="constant-current V_t criterion, uA/um (default 0.1)")
    s.add_argument("-j", "--jobs", type=int, default=None,
                   help="parts simulated at the same time (default: one per processor core)")
    s.set_defaults(func=cmd_aging)

    from .rdfcmd import cmd_rdf
    s = sub.add_parser("rdf", help="random dopant fluctuation: sigma of V_t, I_on, I_off from the dopants being atoms, "
                                   "which dopants matter, A_VT, scaling with the gate area")
    add_device_args(s)
    s.add_argument("--W", type=length, default=None, help="device width (default: the gate length, a square gate)")
    s.add_argument("--vgs", type=voltages, default=voltages("0:1.0:0.1"), help="V_GS values (default 0:1.0:0.1)")
    s.add_argument("--vds-lin", type=float, default=0.05, help="linear-region V_DS (default 0.05)")
    s.add_argument("--vds-sat", type=float, default=1.0, help="saturation V_DS (default 1.0)")
    s.add_argument("--icrit", type=positive, default=0.1,
                   help="constant-current V_t criterion, uA/um (default 0.1)")
    s.add_argument("-n", "--samples", type=int, default=200, help="random devices drawn (default 200)")
    s.add_argument("--seed", type=int, default=1, help="random seed (default 1)")
    s.add_argument("--direct", type=int, default=0, metavar="N",
                   help="also solve the first N random devices in full, to check the linear method (1-2 s each)")
    s.add_argument("--lengths", type=lambda t: [length(u) for u in t.split(",")], default=None, metavar="L1,L2,..",
                   help="also run these gate lengths (square gates unless --W), e.g. 30nm,60nm,200nm")
    s.add_argument("-j", "--jobs", type=int, default=None,
                   help="gate lengths simulated at the same time (default: one per processor core)")
    s.set_defaults(func=cmd_rdf)

    from .heatcmd import cmd_heat
    s = sub.add_parser("heat", help="self-heating: I_D-V_DS with and without, temperature against power, temperature "
                                    "map, thermal resistance")
    add_device_args(s)
    s.add_argument("--vds", type=voltages, default=voltages("0:1.2:0.1"),
                   help="V_DS values (default 0:1.2:0.1)")
    s.add_argument("--vgs", type=voltages, default=voltages("0.8,1.0,1.2"), help="V_GS values (default 0.8,1.0,1.2)")
    s.add_argument("-j", "--jobs", type=int, default=None,
                   help="curves simulated at the same time (default: one per processor core)")
    s.set_defaults(func=cmd_heat)

    from .leakcmd import cmd_leakage
    s = sub.add_parser("leakage", help="off-state drain current by mechanism: subthreshold, gate tunnelling, GIDL, "
                                       "SRH; V_GS of least leakage, body current")
    add_device_args(s)
    s.add_argument("--vgs", type=voltages, default=voltages("-1.0:0.4:0.1"),
                   help="V_GS values (default -1.0:0.4:0.1)")
    s.add_argument("--vds", type=voltages, default=voltages("0.5,1.0"), help="V_DS values (default 0.5,1.0)")
    s.set_defaults(func=cmd_leakage)

    from .igcmd import cmd_ig
    s = sub.add_parser("ig", help="gate leakage (tunnelling) I_G-V_GS: source / channel / drain parts, off-state, "
                                  "oxide thicknesses, high-k against SiO2")
    add_device_args(s)
    s.add_argument("--vgs", type=voltages, default=voltages("-0.4:1.2:0.1"),
                   help="V_GS values (default -0.4:1.2:0.1)")
    s.add_argument("--vds", type=voltages, default=voltages("0.05,1.0"), help="V_DS values (default 0.05,1.0)")
    s.add_argument("--eot-list", type=lambda t: [length(u) for u in t.split(",")], default=None, metavar="T1,T2,..",
                   help="run several thicknesses, e.g. 1.2nm,1.5nm,2nm (SiO2, or the EOT of --gate-stack)")
    s.add_argument("--vs-sio2", action="store_true",
                   help="also run SiO2 of the same EOT as the --gate-stack, for comparison")
    s.add_argument("-j", "--jobs", type=int, default=None,
                   help="gate stacks simulated at the same time (default: one per processor core)")
    s.set_defaults(func=cmd_ig)

    from .qcompare import cmd_quantum
    s = sub.add_parser("quantum", help="all characteristics and specs with and without quantum confinement, side "
                                       "by side: I-V, g_m, g_ds, C, f_T, V_t, SS, DIBL, I_on, I_off, channel, C-V")
    add_device_args(s); fom_args(s)
    s.add_argument("--vgs-out", type=voltages, default=voltages("0.6,0.8,1.0"),
                   help="V_GS of the output curves (default 0.6,0.8,1.0)")
    s.add_argument("--vds-step", type=float, default=0.05, help="V_DS step of the output curves (default 0.05)")
    s.add_argument("-j", "--jobs", type=int, default=None,
                   help="variants simulated at the same time (default: one per processor core)")
    s.set_defaults(func=cmd_quantum)

    s = sub.add_parser("sweep", help="figures of merit versus one device parameter")
    add_device_args(s); fom_args(s)
    s.add_argument("--param", choices=SWEEPABLE, required=True, help="parameter to sweep")
    s.add_argument("--values", required=True, help="comma-separated values, e.g. 400nm,200nm,100nm")
    s.set_defaults(func=cmd_sweep)

    s = sub.add_parser("maps", help="2D maps (potential, densities, field, current, ...) at one bias; cutlines")
    add_device_args(s)
    s.add_argument("--vgs", type=voltages, default=voltages("0"),
                   help="V_GS (default 0); with --animate a list or range, e.g. 0:1:0.1")
    s.add_argument("--vds", type=float, default=1.0, help="V_DS (default 1.0)")
    s.add_argument("--fields", type=lambda v: [u.strip() for u in v.split(",") if u.strip()], default=None,
                   metavar="LIST", help="maps to draw, from psi, n, p, E (|field|), J (current density with flow "
                                        "lines), phin, Ec, doping (default: psi, n and the surface potential)")
    s.add_argument("--cut", type=parse_cut, action="append", metavar="x=POS|y=DEPTH",
                   help="cutline, repeatable: x=20nm (vertical, from the source junction) or y=1nm (horizontal, "
                        "depth below the Si surface): every field along it in cut_*.csv, plotted in cuts.png")
    s.add_argument("--ymax", type=length, default=length("60nm"), help="depth shown in the maps (default 60nm)")
    add_animate_args(s)
    s.set_defaults(func=cmd_maps)

    s = sub.add_parser("bands", help="band diagrams: vertically through the gate stack and along the channel, "
                                     "at several biases (--animate: GIF)")
    add_device_args(s)
    s.add_argument("--vgs", type=voltages, default=voltages("0,0.5,1.0"),
                   help="gate voltages, e.g. 0,0.5,1 or 0:1:0.1 (default 0,0.5,1.0)")
    s.add_argument("--vds", type=voltages, default=voltages("0.05"), help="drain voltages (default 0.05)")
    s.add_argument("--x", type=length, default=None,
                   help="position of the vertical cut, from the source junction (default: channel centre)")
    s.add_argument("--cut-depth", type=length, default=0.0,
                   help="depth of the lateral cut below the Si surface (default 0 = surface)")
    s.add_argument("--ymax", type=length, default=length("40nm"), help="depth shown in the vertical cut (default 40nm)")
    add_animate_args(s)
    s.set_defaults(func=cmd_bands)

    s = sub.add_parser("ac", help="AC small-signal: capacitance matrix (C-V), Y-parameters, |h21| and f_T")
    add_device_args(s)
    s.add_argument("--vgs", type=voltages, default=voltages("0.2:1.2:0.2"), help="V_GS values (default 0.2:1.2:0.2)")
    s.add_argument("--vds", type=float, default=1.0, help="V_DS (default 1.0)")
    s.add_argument("--fmin", type=float, default=1e8); s.add_argument("--fmax", type=float, default=1e13)
    s.add_argument("--ppd", type=int, default=10, help="frequency points per decade (default 10)")
    s.add_argument("--dv", type=float, default=0.01, help="voltage step for the derivatives (default 0.01 V)")
    s.set_defaults(func=cmd_ac)

    s = sub.add_parser("rsd", help="source/drain series resistance by the L-array method")
    add_device_args(s)
    s.add_argument("--lengths", type=lengths, default=lengths("60,80,100,150,200nm"),
                   help="gate lengths (default 60,80,100,150,200nm); --L is not used")
    s.add_argument("--vov", type=voltages, default=voltages("0.4,0.6,0.8,1.0"),
                   help="gate overdrives V_GS - V_t (default 0.4,0.6,0.8,1.0)")
    s.add_argument("--vds", type=float, default=0.05, help="small V_DS (default 0.05)")
    s.add_argument("--vg-min", type=float, default=-0.1); s.add_argument("--vg-max", type=float, default=1.4)
    s.add_argument("--vg-step", type=float, default=0.05)
    s.set_defaults(func=cmd_rsd)

    s = sub.add_parser("vsfit", help="fit the MIT virtual-source (MVS) compact model to the simulated curves")
    add_device_args(s)
    s.add_argument("--rs", type=float, default=None,
                   help="series resistance per side, ohm um (e.g. half the rsd result); default: fitted")
    s.add_argument("--cinv", type=float, default=None, help="inversion capacitance, F/cm^2 (default: from the solver)")
    s.add_argument("--vds-lin", type=float, default=0.05); s.add_argument("--vds-sat", type=float, default=1.0)
    s.add_argument("--vgs-out", type=voltages, default=voltages("0.6,0.8,1.0"), help="V_GS of the output curves")
    s.add_argument("--vg-min", type=float, default=-0.1); s.add_argument("--vg-max", type=float, default=1.2)
    s.add_argument("--vg-step", type=float, default=0.05)
    s.add_argument("--icrit", type=float, default=0.1, help="constant-current threshold for SS and DIBL, uA/um")
    s.set_defaults(func=cmd_vsfit)

    s = sub.add_parser("compare", help="compare doping types from the library: one run each, or a sweep for each")
    s.add_argument("--types", default=None,
                   help="comma-separated doping types, or 'all' (default all); see --list")
    s.add_argument("--doping-lib", default=None, metavar="FILE",
                   help="doping-type library (default: $PMMD_DOPING_LIB, ./decks/doping_types.yaml, else shipped)")
    s.add_argument("--list", action="store_true", help="list the doping types of the library and exit")
    s.add_argument("--command", dest="run_command", default="extract",
                   choices=("doping", "idvg", "idvd", "extract", "design", "profile", "maps", "mueff", "ac"),
                   help="command run for each type (default extract: every figure of merit; "
                        "design: also every design curve, overlaid in design_compare.png)")
    s.add_argument("--sweep", default=None, choices=SWEEPABLE, metavar="PARAM",
                   help=f"run a sweep of PARAM for each type instead ({', '.join(SWEEPABLE)})")
    s.add_argument("--values", default=None, help="values of the sweep, e.g. 200nm,100nm,60nm")
    s.add_argument("--set", action="append", metavar="KEY=VALUE",
                   help="option for every run, repeatable: --set L=60nm --set mobility=full "
                        "--set dope=uniform:p:5e17:surface:15nm (custom profile on top of each type)")
    s.add_argument("-j", "--jobs", type=int, default=1, help="types run in parallel (default 1)")
    s.add_argument("--check", action="store_true", help="only check and list the runs")
    o = s.add_argument_group("output")
    o.add_argument("--out", type=pathlib.Path, default=None, help="output folder (default sim-results/compare_<time>)")
    o.add_argument("--no-plot", action="store_true", help="skip all plots")
    o.add_argument("--show", action=argparse.BooleanOptionalAction, default=None,
                   help="open the comparison plots in matplotlib windows (default: $PMMD_SHOW, else off)")
    add_figure_args(o)
    o.add_argument("--log-dir", default=None, help="folder for the run logs of each type")
    o.add_argument("--wide", action="store_true", help="print every column of the summary (default: what fits)")
    s.add_argument("--fair", action="store_true",
                   help="also a fair comparison against the reference (--relative-to, else baseline): I_on at equal "
                        "V_t,lin, at equal V_t,sat and at the reference's I_off (fair.csv). Same as "
                        "--set iso_ioff=auto")
    add_doping_view_args(s, groups=True)
    s.set_defaults(func=cmd_compare, command_name="compare")

    s = sub.add_parser("batch", help="run one command over the variants of a YAML deck (e.g. doping) and compare")
    s.add_argument("deck", type=pathlib.Path, help="YAML deck: command, common options, variants")
    s.add_argument("-j", "--jobs", type=int, default=1, help="variants run in parallel (default 1)")
    s.add_argument("--check", action="store_true", help="only check the deck and list the runs")
    o = s.add_argument_group("output")
    o.add_argument("--out", type=pathlib.Path, default=None, help="output folder (default sim-results/batch_<time>)")
    o.add_argument("--no-plot", action="store_true", help="skip all plots")
    o.add_argument("--show", action=argparse.BooleanOptionalAction, default=None,
                   help="open the comparison plots in matplotlib windows (default: $PMMD_SHOW, else off)")
    add_figure_args(o)
    o.add_argument("--log-dir", default=None, help="folder for the run logs of each variant")
    o.add_argument("--wide", action="store_true", help="print every column of the summary (default: what fits)")
    add_doping_view_args(s, groups=False)
    s.set_defaults(func=cmd_batch, command_name="batch")

    from .variation import PARAMS as VARY_PARAMS
    s = sub.add_parser("variation", aliases=["mc"],
                       help="process variation: Monte Carlo over L, t_ox/EOT, N_A, phi_m, ...; sigma of V_t, I_on, "
                            "I_off and which parameter matters")
    add_device_args(s); fom_args(s)                     # every sample is an extract run: same options
    s.add_argument("--vary", default=None, metavar="LIST",
                   help="parameters and their 1-sigma spread: L=3%%,tox=2%%,Na=5%%,phi_m=20mV (relative %% or "
                        "absolute: L=2nm, Na=5e16); can vary " + ", ".join(VARY_PARAMS))
    from .localcmd import add_args as add_local_args, cmd_mismatch
    g = s.add_argument_group("local variation")
    g.add_argument("--local", nargs="?", const="all", default=None, metavar="LIST",
                   help="add the local spread, calculated from the device: rdf (random dopants), grains (metal gate), "
                        "ler (edge roughness); without a list all that apply")
    add_local_args(g, sys.modules[__name__])
    s.add_argument("-n", "--samples", type=int, default=50, help="Monte Carlo samples (default 50)")
    s.add_argument("--seed", type=int, default=1, help="random seed: the same seed gives the same samples (default 1)")
    s.add_argument("-j", "--jobs", type=int, default=1, help="runs in parallel (default 1)")
    s.add_argument("--no-sensitivity", action="store_true",
                   help="skip the +-1 sigma runs per parameter (no sensitivity table)")
    s.add_argument("--timeout", type=float, default=None,
                   help="stop a run after this many seconds and leave it out (default: 5x the nominal run, at "
                        "least 60 s; 0 = never)")
    s.set_defaults(func=cmd_variation, _parser=s)

    s = sub.add_parser("mismatch", help="local variation of V_t: random dopants, metal grains, line-edge roughness; "
                                        "A_VT, which source matters, Pelgrom's law")
    add_device_args(s)
    g = s.add_argument_group("local variation")
    g.add_argument("--sources", default=None, metavar="LIST",
                   help="comma list of rdf, grains, ler (default: all; grains only with a metal gate)")
    add_local_args(g, sys.modules[__name__])
    s.add_argument("--vds-lin", type=float, default=0.05, help="linear-region V_DS (default 0.05)")
    s.add_argument("--vds-sat", type=float, default=1.0, help="saturation V_DS (default 1.0)")
    s.add_argument("--icrit", type=positive, default=0.1,
                   help="constant-current V_t criterion, uA/um (default 0.1)")
    s.add_argument("--direct", type=int, default=0, metavar="N",
                   help="also solve N random grain patterns along the channel in full, to check the weight")
    s.add_argument("--seed", type=int, default=1, help="random seed of --direct (default 1)")
    s.set_defaults(func=cmd_mismatch)

    s = sub.add_parser("plot", help="redraw or overlay saved runs from their CSV files (no simulation)")
    s.add_argument("runs", nargs="+", help="result folders of earlier runs (sim-results/...)")
    s.add_argument("--what", default=None, metavar="LIST",
                   help="plots to draw: CSV names (idvg, idvd, sweep, profile, bands_vertical, cut_x_30nm, ...), "
                        "design, fom (default: every plot all runs have; see --list)")
    s.add_argument("--list", action="store_true", help="list what can be plotted from these runs and exit")
    s.add_argument("--labels", default=None, help="legend names of the runs, comma-separated (default: folder names)")
    s.add_argument("--log", choices=("auto", "y", "none"), default="auto",
                   help="log y axis: auto (positive data spanning > 3 decades), y (always), none")
    s.add_argument("--title", default=None, help="figure title")
    o = s.add_argument_group("output")
    o.add_argument("--out", type=pathlib.Path, default=None, help="output folder (default sim-results/plot_<time>)")
    o.add_argument("--show", action=argparse.BooleanOptionalAction, default=None,
                   help="open the plots in matplotlib windows (default: $PMMD_SHOW, else off)")
    add_figure_args(o)
    s.set_defaults(func=cmd_plot, no_plot=False)

    s = sub.add_parser("decks", help="list the example decks shipped with pmmd, or copy them to edit")
    s.add_argument("--copy", metavar="DIR", help="copy every example deck (and profile file) to DIR")
    s.add_argument("--force", action="store_true", help="overwrite files that already exist in DIR")
    s.set_defaults(func=cmd_decks)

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
    add_figure_args(o)
    o.add_argument("--log-dir", default=None, help="folder for run logs (default: $PMMD_LOG_DIR or ./logs)")
    o.add_argument("--log-level", choices=("INFO", "DEBUG"), default="INFO")
    s.set_defaults(func=cmd_ade)

    s = sub.add_parser("inverter", help="CMOS inverter from an n- and a p-MOSFET: VTC, V_M, gain, noise margins, "
                                        "short-circuit current, W_p/W_n sizing")
    add_device_args(s); fom_args(s)
    g = s.add_argument_group("inverter")
    g.add_argument("--vdd", type=float, default=1.0, help="supply voltage V_DD (default 1.0)")
    g.add_argument("--wp-wn", default="auto",
                   help="W_p/W_n: one value, a comma list (one curve each), or 'auto' for V_M = V_DD/2 "
                        "(default auto); e.g. auto,1,3")
    g.add_argument("--wn", type=positive, default=1.0, help="n-MOSFET width W_n in um, for the current (default 1)")
    g.add_argument("--default-gates", action="store_true",
                   help="n+ poly and p+ poly gates as they are, without V_t matching")
    g.add_argument("--table-vg-step", type=positive, default=0.05,
                   help="gate-voltage step of the I-V tables (default 0.05; the gate step matters most)")
    g.add_argument("--table-vd-step", type=positive, default=0.1,
                   help="drain-voltage step of the I-V tables (default 0.1)")
    g.add_argument("--vin-step", type=positive, default=0.005, help="V_in step of the VTC (default 0.005)")
    g.add_argument("-j", "--jobs", type=int, default=2,
                   help="processes for the two I-V tables: 2 (default) builds them at the same time, 1 one "
                        "after the other")
    g.add_argument("--tables", type=pathlib.Path, default=None, metavar="DIR",
                   help="reuse nmos_table.csv and pmos_table.csv of an earlier inverter run (no simulation): "
                        "fast W_p/W_n or V_DD studies")
    g.add_argument("--sigma-vt", default=None, metavar="N[,P]",
                   help="local spread of V_t (V or mV) of the n- and the p-MOSFET, e.g. 20mV or 20mV,15mV (from pmmd "
                        "mismatch): spread of V_M, noise margins and delay")
    g.add_argument("-n", "--samples", type=int, default=500, help="random inverters with --sigma-vt (default 500)")
    g.add_argument("--seed", type=int, default=1, help="random seed (default 1)")
    s.set_defaults(func=cmd_inverter, vt_target=0.3)

    s = sub.add_parser("cv", help="C-V of the MOS gate: QS and HF curves, CET/EOT, V_FB, Q_f, doping profile, "
                                  "D_it (high-low), V_t; calibration to measured C-V")
    add_device_args(s)
    g = s.add_argument_group("C-V")
    g.add_argument("--vg", default="-3:3:0.02", help="gate voltages V_G against the body (default -3:3:0.02)")
    g.add_argument("--measured", type=pathlib.Path, default=None, metavar="FILE",
                   help="measured C-V: two columns V_G, C (CSV or spaces; header optional)")
    g.add_argument("--measured-freq", choices=("hf", "qs"), default="hf",
                   help="what the measured curve is: hf (100 kHz - 1 MHz, default) or qs (quasi-static)")
    g.add_argument("--measured-qs", type=pathlib.Path, default=None, metavar="FILE",
                   help="also a measured quasi-static curve (with an HF --measured): D_it by the high-low method")
    g.add_argument("--c-unit", default="fF/um2",
                   help="unit of the measured C: fF/um2 (default), uF/cm2, F/cm2, F or pF (F, pF need --area)")
    g.add_argument("--area", type=positive, default=None, help="gate area of the measured capacitor, um^2")
    g.add_argument("--wide", action="store_true",
                   help="with --variant / --sweep: print every column of the comparison (default: key columns)")
    g.add_argument("--unit", choices=tuple(CV_UNITS), default="fF/um2",
                   help="unit of C in the tables, CSV files and plots: fF/um2 (default) or uF/cm2 "
                        "(1 fF/um2 = 0.1 uF/cm2)")
    g.add_argument("--variant", action="append", default=None, metavar='"LABEL: OPTIONS"',
                   help="compare variants in one run, repeatable: each is a label and the options that change, "
                        "e.g. --variant \"HfO2: --gate-stack SiO2:0.5nm,HfO2:2nm\" --variant \"Q_f: --qf 5e11\"; "
                        "the other options on the command line apply to every variant")
    g.add_argument("--sweep", action="append", default=None, metavar="NAME=V1,V2,...",
                   help="one option over several values, repeatable: e.g. --sweep tox=2nm,3nm,4nm "
                        "(NAME is the option without --)")
    g.add_argument("--fit", default=None, metavar="LIST",
                   help="calibrate the model to --measured: comma list of eot, phi_m, qf, na, dit, poly "
                        "(phi_m and qf exclude each other; poly needs --poly-doping as the start), e.g. eot,phi_m,na")
    s.set_defaults(func=cmd_cv, real_voltages=True)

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


VALUE_OPTIONS = {"--vgs", "--vds", "--values", "--vg-min", "--von", "--vds-lin", "--vds-sat", "--vbs", "--vov",
                 "--vgs-out", "--vg-max", "--ov", "--phi-m", "--qf", "--vg"}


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
    parser = build_parser()
    joined = _join_negative_values(argv)
    args = parser.parse_args(joined)
    RUN.clear()
    SHOW.clear()
    ARGV[:] = argv
    import os
    env_before = {k: os.environ.get(k) for k in ("PMMD_FORMAT", "PMMD_DPI", "PMMD_STYLE")}
    from .plotting import save as figsave
    figsave.configure(getattr(args, "format", None), getattr(args, "dpi", None),
                      getattr(args, "plot_style", None))
    from .plotting import show as display
    if getattr(args, "no_plot", True) is False and display.wanted(args.show):
        SHOW["backend"], SHOW["reason"] = display.pick_backend()
    elif getattr(args, "show", None) and getattr(args, "no_plot", False):
        build_parser().error("--show cannot be used with --no-plot")
    status, rc = "ok", 0
    try:
        if getattr(args, "doping_type", None):
            from . import doping_lib
            doping_lib.apply(args, joined, parser)
        resolve_type(args)
        from . import polarity as pol
        pol.ACTIVE["p"] = (hasattr(args, "mobility") and polarity_of(args) == "p"
                           and not getattr(args, "real_voltages", False))   # cv: real V_G
        if pol.ACTIVE["p"]:
            print(pol.NOTE, flush=True)
        rc = args.func(args)
        if rc == NO_OFF_STATE:
            status = "warning: no off-state or no on-state (V_t, SS, DIBL nan)"
    except ValueError as exc:
        print(f"pmmd: error: {exc}", file=sys.stderr)
        if RUN:                                   # a run log is open: record the error there too
            logs.event(LOG, logging.ERROR, "error", type=type(exc).__name__, message=str(exc))
        status, rc = f"error: {exc}", 2
    except (FileNotFoundError, IsADirectoryError, PermissionError) as exc:   # an input file (deck, state, ...)
        print(f"pmmd: error: cannot read {exc.filename}: {exc.strerror}", file=sys.stderr)
        if RUN:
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
        from . import polarity as pol
        pol.ACTIVE["p"] = False
        for k, v in env_before.items():          # --format / --dpi hold for this run only
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v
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
        out = pathlib.Path(RUN["out"])
        display.show(sorted(out.glob("*.png")) + sorted(out.glob("*.gif")), SHOW["backend"], say)
        ANIMATIONS.clear()
    return rc


def legacy_main(argv: list[str] | None = None) -> int:
    """The old command name ``pmmd-sim``: runs ``pmmd`` after a notice (removed in a later release)."""
    print("pmmd-sim: this command is now called 'pmmd'; 'pmmd-sim' will be removed in a later release",
          file=sys.stderr)
    return main(argv)


if __name__ == "__main__":
    sys.exit(main())
