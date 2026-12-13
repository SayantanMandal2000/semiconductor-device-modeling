"""Doping system (Stage 0/1): regions, species sums, spec parser, uniform profiles in the solver."""
from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np
import pytest

from pmmd import doping
from pmmd.constants import CHI_SI, EPS0, EPS_SI, Q
from pmmd.doping import Region, SourceDrain, Uniform, sum_species
from pmmd.solvers import DD2D
from pmmd.solvers.poisson2d_bulk import MOS2D

NM = 1e-7

# ------------------------------------------------------------------------------------ units


def _grid():
    x = np.linspace(0, 100 * NM, 11)
    y = np.linspace(-2 * NM, 100 * NM, 52)
    return np.meshgrid(x, y, indexing="ij")


def test_regions_mask_silicon_only():
    X, Y = _grid()
    assert not Region.body().mask(X, Y)[Y < 0].any()
    assert Region.body().mask(X, Y)[Y > 0].all()
    m = Region.surface(15 * NM).mask(X, Y)
    assert m[(Y > 0) & (Y < 14 * NM)].all() and not m[Y > 16 * NM].any()
    m = Region.layer(30 * NM, 60 * NM).mask(X, Y)
    assert m[(Y > 31 * NM) & (Y < 59 * NM)].all() and not m[(Y < 29 * NM) | (Y > 61 * NM)].any()
    m = Region.box(20 * NM, 40 * NM, 0, 10 * NM).mask(X, Y)
    assert m[(X == 30 * NM) & (Y > 0) & (Y < 9 * NM)].all() and not m[X > 41 * NM].any()


def test_species_sum_adds_same_type(check):
    X, Y = _grid()
    nd, na = sum_species([Uniform("p", 1e18), Uniform("p", 5e17, Region.surface(15 * NM)),
                          Uniform("n", 2e17, Region.layer(40 * NM, 50 * NM))], X, Y)
    i = np.argmin(np.abs(Y[0] - 5 * NM))
    check("N_A in surface layer", na[0, i], 1.5e18, rel=1e-12, unit="cm^-3")
    k = np.argmin(np.abs(Y[0] - 45 * NM))
    check("N_D in buried n layer", nd[0, k], 2e17, rel=1e-12, unit="cm^-3")
    assert (nd[Y < 0] == 0).all() and (na[Y < 0] == 0).all()


def test_source_drain_matches_legacy_formula():
    from scipy.special import erfc
    X, Y = _grid()
    sd = SourceDrain("n", 1e20, 20 * NM, 80 * NM, 20 * NM, 2 * NM)
    nd, _ = sum_species([sd], X, Y)
    s = 2 * NM
    old = 1e20 * 0.25 * (erfc((X - 20 * NM) / s) * erfc((Y - 20 * NM) / s)
                         + erfc((80 * NM - X) / s) * erfc((Y - 20 * NM) / s))
    si = Y > 0
    assert np.array_equal(nd[si], old[si])


@pytest.mark.parametrize("spec, species, conc, kind", [
    ("uniform:p:1e18", "p", 1e18, "body"),
    ("uniform:n:3e17:body", "n", 3e17, "body"),
    ("uniform:p:5e17:surface:15nm", "p", 5e17, "surface"),
    ("uniform:p:3e18:layer:30nm-60nm", "p", 3e18, "layer"),
    ("uniform:n:1e19:box:10nm,20nm,0,5nm", "n", 1e19, "box"),
])
def test_parse_valid(spec, species, conc, kind):
    p = doping.parse(spec)
    assert (p.species, p.conc, p.region.kind) == (species, conc, kind)


def test_parse_units():
    assert doping.parse("uniform:p:1e18:surface:0.015um").region.y2 == pytest.approx(15 * NM)
    assert doping.parse("uniform:p:1e18:surface:1.5e-6").region.y2 == pytest.approx(15 * NM)


@pytest.mark.parametrize("spec", [
    "gauss:p:1e18", "uniform:x:1e18", "uniform:p:-1", "uniform:p:abc",
    "uniform:p:1e18:surface", "uniform:p:1e18:layer:60nm-30nm", "uniform:p:1e18:moon",
])
def test_parse_errors(spec):
    with pytest.raises(ValueError):
        doping.parse(spec)


# --------------------------------------------------------------------------- solver physics


def _vt_surface(d, vgs):
    """V_GS where the band bending at the channel centre reaches 2 phi_F (V_DS = 0)."""
    ic = int(np.argmin(np.abs(d.x - d.x.mean())))
    bb = []
    for v in vgs:
        d.solve_dd(v, 0.0)
        bb.append(d.psi[ic, d.j0] - d.psi[ic, -1])
    return np.array(bb)


def _vt_theory(d, na):
    phif = d.vt * np.log(na / d.ni)
    cox = d.kd * EPS0 / d.tox
    vfb = d.phi_m - (CHI_SI + d.eg / 2 + phif)
    return vfb + 2 * phif + np.sqrt(2 * Q * EPS_SI * na * 2 * phif) / cox, phif


def test_body_doping_default_unchanged(check):
    """The default device is the same with the new doping list as before (golden net doping)."""
    d = MOS2D(L=60 * NM, hc=2 * NM)
    ic = int(np.argmin(np.abs(d.x - d.x.mean())))
    check("body N_A at channel centre", d.na[ic, d.j0 + 5], 1e18, rel=1e-9, unit="cm^-3")
    assert np.allclose(d.dtot, d.nd + d.na)


@pytest.mark.slow
@pytest.mark.parametrize("na, depth", [(1e17, 250 * NM), (1e18, 120 * NM)])
def test_long_channel_vt_uniform_body(na, depth, check, plot):
    d = DD2D(L=1000 * NM, hc=5 * NM, Na=na, depth=depth)
    vth, phif = _vt_theory(d, na)
    vgs = np.round(np.arange(vth - 0.15, vth + 0.151, 0.05), 4)
    bb = _vt_surface(d, vgs)
    vt = float(np.interp(2 * phif, bb, vgs))
    fig, ax = plt.subplots(figsize=(4.5, 3.4))
    ax.plot(vgs, bb, "o-", label="DD2D")
    ax.axhline(2 * phif, ls="--", c="k", lw=0.8, label=r"$2\phi_F$")
    ax.axvline(vth, ls=":", c="r", lw=0.8, label="theory $V_t$")
    ax.set(xlabel=r"$V_{GS}$ (V)", ylabel=r"band bending $\psi_s$ (V)", title=f"N_A = {na:.0e}")
    ax.legend()
    plot(fig, f"vt_uniform_{na:.0e}")
    check(f"V_t (psi_s = 2 phi_F), N_A = {na:.0e}", vt, vth, abs=0.03, unit="V")


@pytest.mark.slow
def test_surface_layer_raises_vt(check_range):
    vgs = np.round(np.arange(0.1, 0.51, 0.05), 4)
    base = DD2D(L=1000 * NM, hc=5 * NM)
    layer = DD2D(L=1000 * NM, hc=5 * NM, doping=[Uniform("p", 5e17, Region.surface(15 * NM))])
    _, phif = _vt_theory(base, 1e18)
    vt0 = float(np.interp(2 * phif, _vt_surface(base, vgs), vgs))
    vt1 = float(np.interp(2 * phif, _vt_surface(layer, vgs), vgs))
    check_range("V_t shift from +5e17 surface layer", vt1 - vt0, 0.01, 0.15, unit="V")


# --------------------------------------------------------------------------------- CLI side


def test_cli_alias_and_dope_parsing():
    from pmmd.cli import build_parser, device_kwargs
    p = build_parser()
    a = p.parse_args(["idvg", "--body-doping", "2e17"])
    b = p.parse_args(["idvg", "--Na", "2e17"])
    assert a.Na == b.Na == 2e17
    c = p.parse_args(["idvg", "--dope", "uniform:p:5e17:surface:15nm", "--dope",
                      "uniform:n:1e17:layer:30nm-40nm", "--depth", "200nm", "--body-type", "p"])
    kw = device_kwargs(c)
    assert len(kw["doping"]) == 2 and kw["depth"] == pytest.approx(200 * NM)


def test_cli_rejects_bad_dope():
    from pmmd.cli import build_parser
    with pytest.raises(SystemExit):
        build_parser().parse_args(["idvg", "--dope", "uniform:q:1e18"])


def test_depletion_width_helper(check):
    w = doping.depletion_width_max(1e17, 0.025852, 9.65e9, 0.0)
    check("W_dep,max at 1e17", w * 1e7, 104, rel=0.03, unit="nm")
