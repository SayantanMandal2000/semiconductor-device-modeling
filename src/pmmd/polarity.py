"""p-MOSFET support: the device polarity and the source-referenced labels of a p-channel run.

A p-MOSFET (n-type body, p+ source/drain, holes in the channel) is solved as the mirror image
of an n-MOSFET. Flipping the sign of every charge and potential,

    psi' = -psi,  phi' = -phi,  N_D' = N_A,  N_A' = N_D,  V' = -V,

turns the hole equations into the electron equations the solver already has, with

    gate work function   phi_m' = 2 chi + E_g - phi_m      (p+ poly 5.17 eV <-> n+ poly 4.05 eV)
    fixed oxide charge   Q_f'   = -Q_f
    interface traps      D_it'  =  D_it   (neutral level at midgap: the trap charge flips with psi)

and the hole transport parameters (mobility, saturation velocity) in place of the electron
ones. The mirrored device is solved at V' = (V_SG, V_SD, V_SB), all positive in normal
operation, and gives I' = I_SD = -I_D. The run reports exactly these source-referenced
quantities, so every table, CSV file and plot of a p-channel run reads V_SG, V_SD, V_SB and
I_SD instead of V_GS, V_DS, V_BS and I_D, V_t is |V_t,p| (V_t,p = -V_t) and the gate charge is
-Q_G (capacitances, conductances and SS keep their sign).
"""
from __future__ import annotations

from .constants import CHI_SI

# hole transport defaults for a p-channel run (electrons: mu0 300, v_sat 1e7, beta 2, E_c 1.5 MV/cm)
HOLE_MU0 = 125.0          # cm^2/Vs: low-field channel mobility (with HOLE_ECRIT, fitted to the universal curve)
HOLE_VSAT = 8.0e6         # cm/s, saturation velocity of holes in silicon at 300 K
HOLE_BETA = 1.0           # velocity-field sharpness (1 for holes, 2 for electrons)
HOLE_ECRIT = 0.85e6       # V/cm: mueff --type p --mobility field (L = 1 um, N_d = 1e17) is then within 5 % of the
#                           Lombardi hole model (delta 2.05e14 V/s, mu2 8.84e5, alpha 0.0317, + Caughey-Thomas)
#                           from 0.3 to 1.2 MV/cm: mu_eff ~ 86 at 0.5, ~ 58 at 1 MV/cm
ELECTRON = dict(mu0=300.0, vsat=1e7, ecrit=1.5e6)
HOLE = dict(mu0=HOLE_MU0, vsat=HOLE_VSAT, ecrit=HOLE_ECRIT)


def check(polarity: str) -> str:
    if polarity not in ("n", "p"):
        raise ValueError(f"device type must be 'n' (n-MOSFET) or 'p' (p-MOSFET), got {polarity!r}")
    return polarity


def default_body(polarity: str) -> str:
    """Body dopant type of a normal device: p for an n-MOSFET, n for a p-MOSFET."""
    return "p" if check(polarity) == "n" else "n"


def default_phi_m(polarity: str, eg: float = 1.12) -> float:
    """Gate work function of the default gate: n+ poly (chi) for n, p+ poly (chi + E_g) for p."""
    return CHI_SI if check(polarity) == "n" else CHI_SI + eg


def mirror_phi_m(phi_m: float, eg: float) -> float:
    """Work function of the mirrored gate: phi_m - chi - E_g/2 changes sign."""
    return 2 * CHI_SI + eg - phi_m


def swap(species: str) -> str:
    return {"n": "p", "p": "n"}[species]


# ------------------------------------------------------------------ labels of a p-channel run
ACTIVE = {"p": False}     # set for the duration of a p-channel CLI run

_TEXT = (("V_GS", "V_SG"), ("V_DS", "V_SD"), ("V_BS", "V_SB"), ("I_D", "I_SD"), ("Q_G", "-Q_G"),
         ("electron", "hole"), ("Electron", "Hole"))
_TEX = (("V_{GS}", "V_{SG}"), ("V_{DS}", "V_{SD}"), ("V_{BS}", "V_{SB}"), ("I_{D,", "I_{SD,"),
        ("I_{D}", "I_{SD}"), ("I_D", "I_{SD}"), ("Q_G", "-Q_G"), ("electron", "hole"), ("Electron", "Hole"))
_CSV = (("VGS", "VSG"), ("VDS", "VSD"), ("VBS", "VSB"), ("ID_", "ISD_"), ("QG_", "minusQG_"))


def _sub(s: str, pairs) -> str:
    for a, b in pairs:
        s = s.replace(a, b)
    return s


def text(s: str) -> str:
    """A console or log line with the p-channel (source-referenced) names, when a p run is active."""
    return _sub(s, _TEXT) if ACTIVE["p"] and isinstance(s, str) else s


def csv_header(cols):
    return [_sub(c, _CSV) for c in cols] if ACTIVE["p"] else cols


def relabel_figure(fig) -> None:
    """Every axis label, title, legend entry and text of ``fig`` with the p-channel names."""
    if not ACTIVE["p"]:
        return
    for t in fig.findobj(lambda o: hasattr(o, "get_text") and hasattr(o, "set_text")):
        s = t.get_text()
        if isinstance(s, str) and s:
            n = _sub(s, _TEX if "$" in s else _TEXT)
            if n != s:
                t.set_text(n)


NOTE = ("p-MOSFET: voltages and currents are source-referenced, V_SG = -V_GS, V_SD = -V_DS, "
        "V_SB = -V_BS, I_SD = -I_D (all positive when on); V_t is |V_t,p|; gate charge -Q_G")
