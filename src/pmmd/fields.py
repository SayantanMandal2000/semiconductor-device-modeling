"""Band diagrams, 2D field maps, cutlines and bias animations of a solved DD2D device.

Energies are in eV relative to the source Fermi level (E = 0), the usual TCAD convention:

    E_i  = -q psi                    intrinsic level (psi is measured from the intrinsic level)
    E_c  = E_i + E_g/2,  E_v = E_i - E_g/2
    E_Fn = -q phi_n                  electron quasi-Fermi level
    E_Fp = -q V_B                    holes are in equilibrium with the body contact
    E_F,gate = -q V_G                the gate (metal) Fermi level

In a gate dielectric the bands follow the same potential, shifted by the band offset to silicon:
E_c,ox = E_c,Si(psi) + CBO and E_v,ox = E_c,ox - E_g,ox (BANDS: typical values from
J. Robertson, J. Vac. Sci. Technol. B 18, 1785 (2000); they depend on the process).
"""
from __future__ import annotations

import numpy as np

# gate dielectric: band gap E_g (eV), conduction-band offset to Si (eV); typical values (Robertson 2000)
BANDS = {"SiO2": (9.0, 3.2), "Si3N4": (5.3, 2.4), "Al2O3": (8.8, 2.8), "HfSiO": (6.5, 1.8),
         "Y2O3": (6.0, 2.3), "HfO2": (5.8, 1.5), "ZrO2": (5.8, 1.4), "La2O3": (6.0, 2.3), "TiO2": (3.05, 0.0)}

FIELDS = {          # name: (title, colour-bar label, colour map, log scale, silicon only)
    "psi": ("potential", r"$\psi$ (V)", "viridis", False, False),
    "n": ("electron density", r"log$_{10}$ n (cm$^{-3}$)", "magma", True, True),
    "p": ("hole density", r"log$_{10}$ p (cm$^{-3}$)", "cividis", True, True),
    "E": ("electric field |E|", r"|E| (MV/cm)", "inferno", False, False),
    "J": ("electron current density |J|", r"log$_{10}$ |J| (A/cm$^2$)", "plasma", True, True),
    "phin": ("electron quasi-Fermi potential", r"$\phi_n$ (V)", "viridis", False, True),
    "Ec": ("conduction-band edge", r"$E_c$ (eV)", "coolwarm", False, True),
    "doping": ("net doping", r"sign $\cdot$ log$_{10}$ |N$_D$-N$_A$|", "RdBu_r", False, True),
}


class Snapshot:
    """The solved state of a device at one bias, detached from the solver (for animation frames
    and for drawing after the device has moved on to the next bias). Has what the functions of
    this module read from a device."""

    COPY = ("x", "y", "X", "Y", "si", "net", "eg", "tox", "layers", "xs", "xd", "j0", "psi", "n", "phin",
            "VG", "VDS", "VB", "ni", "vt", "vb")

    def __init__(self, dev):
        for k in self.COPY:
            v = getattr(dev, k, None)
            setattr(self, k, v.copy() if isinstance(v, np.ndarray) else v)
        self._p = dev.hole_density()
        self._j = dev.current_density()

    def hole_density(self):
        return self._p

    def current_density(self):
        return self._j


# ------------------------------------------------------------------ quantities
def electric_field(dev) -> tuple[np.ndarray, np.ndarray]:
    """(E_x, E_y) = -grad psi at the nodes (V/cm), oxide included."""
    gx, gy = np.gradient(dev.psi, dev.x, dev.y)
    return -gx, -gy


def quantity(dev, name: str) -> np.ndarray:
    """A field on the device grid (nx, ny), in the units of FIELDS (log10 where marked)."""
    si = dev.si
    if name == "psi":
        return dev.psi
    if name == "n":
        return np.where(si, np.log10(np.maximum(dev.n, 1.0)), np.nan)
    if name == "p":
        return np.where(si, np.log10(np.maximum(dev.hole_density(), 1.0)), np.nan)
    if name == "E":
        ex, ey = electric_field(dev)
        return np.hypot(ex, ey) / 1e6
    if name == "J":
        jx, jy = dev.current_density()
        return np.where(si, np.log10(np.maximum(np.hypot(jx, jy), 1e-6)), np.nan)
    if name == "phin":
        return np.where(si, dev.phin, np.nan)
    if name == "Ec":
        return np.where(si, dev.eg / 2 - dev.psi, np.nan)
    if name == "doping":
        net = dev.net
        return np.where(si, np.sign(net) * np.log10(np.maximum(np.abs(net), 1.0)), np.nan)
    raise ValueError(f"unknown field {name!r}: use {', '.join(FIELDS)}")


def raw(dev, name: str) -> np.ndarray:
    """A field in plain units (no log), for cutlines and data files."""
    if name == "n":
        return np.where(dev.si, dev.n, np.nan)
    if name == "p":
        return np.where(dev.si, dev.hole_density(), np.nan)
    if name == "E":
        return quantity(dev, "E") * 1e6                                  # V/cm
    if name == "J":
        jx, jy = dev.current_density()
        return np.where(dev.si, np.hypot(jx, jy), np.nan)
    if name == "doping":
        return np.where(dev.si, dev.net, np.nan)
    return quantity(dev, name)


RAW_UNITS = {"psi": "V", "n": "cm^-3", "p": "cm^-3", "E": "V/cm", "J": "A/cm^2", "phin": "V",
             "Ec": "eV", "doping": "cm^-3"}


def layer_bounds(dev) -> list[tuple[float, float, float]]:
    """[(k, y_bottom, y_top), ...] of the gate dielectric layers, from the silicon up (cm)."""
    out, top = [], 0.0
    for k, th in dev.layers:
        out.append((k, -top, -(top + th)))
        top += th
    return out


# ------------------------------------------------------------------ band diagrams
def bands_vertical(dev, x=None, names=None) -> dict:
    """Bands along y at x (default: the channel centre), from the gate through the dielectric
    into the silicon. ``names``: dielectric names from the silicon up, for the oxide bands."""
    x = 0.5 * (dev.xs + dev.xd) if x is None else x
    i = int(np.argmin(np.abs(dev.x - x)))
    y, psi = dev.y, dev.psi[i]
    ec = dev.eg / 2 - psi
    si = y >= -1e-12
    out = dict(x=float(dev.x[i]), y=y, si=si, Ec=np.where(si, ec, np.nan), Ev=np.where(si, ec - dev.eg, np.nan),
               Ei=np.where(si, -psi, np.nan), EFn=np.where(si, -dev.phin[i], np.nan),
               EFp=np.where(si, -(dev.VB or 0.0), np.nan), EFgate=-(dev.VG or 0.0),
               Ec_ox=np.full_like(y, np.nan), Ev_ox=np.full_like(y, np.nan), ox_segments=[])
    names = list(names) if names else [None] * len(dev.layers)
    for (_, ybot, ytop), nm in zip(layer_bounds(dev), names, strict=True):
        if nm not in BANDS:
            continue
        eg_ox, cbo = BANDS[nm]
        m = (y <= ybot + 1e-15) & (y >= ytop - 1e-15)
        out["Ec_ox"][m] = ec[m] + cbo
        out["Ev_ox"][m] = ec[m] + cbo - eg_ox
        out["ox_segments"].append((y[m], ec[m] + cbo, ec[m] + cbo - eg_ox))     # one per layer: steps between
    return out


def bands_lateral(dev, depth=0.0) -> dict:
    """Bands along x at a depth below the Si surface (cm; default the surface row)."""
    j = int(np.argmin(np.abs(dev.y - depth)))
    j = max(j, dev.j0)
    ec = dev.eg / 2 - dev.psi[:, j]
    return dict(depth=float(dev.y[j]), x=dev.x, Ec=ec, Ev=ec - dev.eg, Ei=-dev.psi[:, j],
                EFn=-dev.phin[:, j], EFp=np.full_like(ec, -(dev.VB or 0.0)))


def cutline(dev, axis: str, at: float, names) -> tuple[np.ndarray, dict]:
    """Values along a line: axis 'x' = the vertical line x = at (values along y), 'y' = the
    horizontal line y = at (values along x). Returns (coordinate cm, {field: values})."""
    if axis == "x":
        i = int(np.argmin(np.abs(dev.x - at)))
        return dev.y, {nm: raw(dev, nm)[i, :] for nm in names}
    j = int(np.argmin(np.abs(dev.y - at)))
    return dev.x, {nm: raw(dev, nm)[:, j] for nm in names}


# ------------------------------------------------------------------ drawing
def _outline(ax, dev, junction=True):
    """Dielectric layer boundaries, the Si surface and the metallurgical junctions."""
    xs = dev.x * 1e7
    for _, _, ytop in layer_bounds(dev):
        ax.axhline(ytop * 1e7, color="w", lw=0.4, alpha=0.7)
    ax.axhline(0, color="w", lw=0.6)
    if junction:
        try:
            ax.contour(dev.X * 1e7, dev.Y * 1e7, np.where(dev.si, dev.net, np.nan), levels=[0],
                       colors="w", linewidths=0.5, linestyles="--")
        except (ValueError, TypeError):            # no junction in view
            pass
    ax.set_xlim(xs[0], xs[-1])


def draw_map(fig, ax, dev, name, ymax_nm, vlim=None, levels=40):
    """One field map on ax, with a colour bar; J also gets current streamlines."""
    title, label, cmap, _, _ = FIELDS[name]
    q = quantity(dev, name)
    X, Y = dev.X * 1e7, dev.Y * 1e7
    kw = {}
    if vlim is not None:
        kw = dict(vmin=vlim[0], vmax=vlim[1], levels=np.linspace(vlim[0], vlim[1], levels))
    if name == "doping":
        v = np.nanmax(np.abs(q)) if vlim is None else max(abs(vlim[0]), abs(vlim[1]))
        kw = dict(levels=np.linspace(-v, v, levels), vmin=-v, vmax=v)
    c = ax.contourf(X, Y, np.ma.masked_invalid(q), levels=kw.pop("levels", levels), cmap=cmap, **kw)
    fig.colorbar(c, ax=ax, label=label)
    if name == "J":
        _streamlines(ax, dev, ymax_nm)
    _outline(ax, dev)
    ax.set_ylim(ymax_nm, -dev.tox * 1e7 * 1.05)
    ax.set_xlabel("x (nm)"); ax.set_ylabel("y (nm)"); ax.set_title(title, fontsize=8)
    return c


def _streamlines(ax, dev, ymax_nm, n=160):
    """Current flow lines (conventional current) on a regular grid over the silicon."""
    from scipy.interpolate import RegularGridInterpolator
    jx, jy = dev.current_density()
    xs = np.linspace(dev.x[0], dev.x[-1], n)
    ys = np.linspace(0.0, min(ymax_nm * 1e-7, dev.y[-1]), n // 2)
    XX, YY = np.meshgrid(xs, ys, indexing="xy")
    pts = np.column_stack([XX.ravel(), YY.ravel()])
    u = RegularGridInterpolator((dev.x, dev.y), jx)(pts).reshape(XX.shape)
    v = RegularGridInterpolator((dev.x, dev.y), jy)(pts).reshape(XX.shape)
    mag = np.hypot(u, v)
    if not np.any(mag > 0):
        return
    weak = mag < 1e-4 * mag.max()                  # no flow lines through regions with ~no current
    u, v = np.ma.masked_where(weak, u), np.ma.masked_where(weak, v)
    lw = 0.3 + 1.2 * np.sqrt(np.where(weak, 0.0, mag) / mag.max())
    ax.streamplot(xs * 1e7, ys * 1e7, u, v, color="w", linewidth=lw, density=1.1, arrowsize=0.5)


def draw_vertical(ax, results, show_oxide=True):
    """Vertical band diagram on ax for [(label, vertical, lateral), ...]: E_c, E_v solid, E_Fn
    dashed, dielectric bands thin, gate Fermi level thick."""
    import matplotlib.pyplot as plt
    colors = plt.rcParams["axes.prop_cycle"].by_key()["color"]
    for k, (lab, v, _) in enumerate(results):
        c = colors[k % len(colors)]
        y = v["y"] * 1e7
        ax.plot(y, v["Ec"], color=c, lw=1.0, ls="-", label=lab)
        ax.plot(y, v["Ev"], color=c, lw=1.0, ls="-")
        ax.plot(y, v["EFn"], color=c, lw=0.8, ls="--")
        if show_oxide:
            for ys, ecs, evs in v["ox_segments"]:
                ax.plot(ys * 1e7, ecs, color=c, lw=0.8, ls="-")
                ax.plot(ys * 1e7, evs, color=c, lw=0.8, ls="-")
        ytop = y[0]
        ax.plot([ytop - 10.0, ytop], [v["EFgate"]] * 2, color=c, lw=2.0, ls="-", solid_capstyle="butt")
    ax.axhline(results[0][1]["EFp"][-1], color="0.5", lw=0.5, ls=":")
    ax.axvline(0, color="0.3", lw=0.5, ls="-")


def draw_lateral(ax, results):
    """Lateral band diagram (E_c, E_v solid, E_Fn dashed) on ax."""
    import matplotlib.pyplot as plt
    colors = plt.rcParams["axes.prop_cycle"].by_key()["color"]
    for k, (lab, _, lat) in enumerate(results):
        c = colors[k % len(colors)]
        xl = lat["x"] * 1e7
        ax.plot(xl, lat["Ec"], color=c, lw=1.0, ls="-", label=lab)
        ax.plot(xl, lat["Ev"], color=c, lw=1.0, ls="-")
        ax.plot(xl, lat["EFn"], color=c, lw=0.8, ls="--")


def shade_layers(ax, dev, names):
    """Grey bands for the dielectric layers on a vertical band diagram, labelled."""
    shades = ("0.92", "0.84", "0.76")
    for k, ((_, ybot, ytop), nm) in enumerate(zip(layer_bounds(dev), names, strict=True)):
        ax.axvspan(ytop * 1e7, ybot * 1e7, color=shades[k % 3], zorder=0, lw=0)
        ax.text(0.5 * (ytop + ybot) * 1e7, 0.99, nm, rotation=90, ha="center", va="top", fontsize=5,
                transform=ax.get_xaxis_transform(), clip_on=True)
