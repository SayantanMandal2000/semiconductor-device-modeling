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


# ------------------------------------------------------------------- stage 2: graded boxes

from pmmd.doping import Box  # noqa: E402


def _fine_grid():
    x = np.linspace(-50 * NM, 150 * NM, 801)
    y = np.linspace(-50 * NM, 150 * NM, 801)
    return np.meshgrid(x, y, indexing="ij")


def test_box_sharp_equals_uniform_box():
    X, Y = _grid()
    a = Box("n", 1e19, 20 * NM, 60 * NM, 0, 30 * NM).concentration(X, Y)
    b = Uniform("n", 1e19, Region.box(20 * NM, 60 * NM, 0, 30 * NM)).concentration(X, Y)
    inside = (X > 21 * NM) & (X < 59 * NM) & (Y > 1 * NM) & (Y < 29 * NM)
    outside = (X < 19 * NM) | (X > 61 * NM) | (Y > 31 * NM)
    assert np.all(a[inside] == 1e19) and np.all(a[outside] == 0) and np.all(b[inside] == a[inside])


def test_box_graded_edges_and_dose(check):
    X, Y = _fine_grid()
    s = 3 * NM
    c = Box("n", 1e19, 20 * NM, 80 * NM, 10 * NM, 60 * NM, sig=s).concentration(X, Y)
    at = lambda x, y: c[np.argmin(np.abs(X[:, 0] - x)), np.argmin(np.abs(Y[0] - y))]     # noqa: E731
    check("centre of the box", at(50 * NM, 35 * NM), 1e19, rel=1e-9, unit="cm^-3")
    check("on an edge (half)", at(20 * NM, 35 * NM), 5e18, rel=1e-6, unit="cm^-3")
    check("at a corner (quarter)", at(20 * NM, 10 * NM), 2.5e18, rel=1e-6, unit="cm^-3")
    dose = np.trapezoid(np.trapezoid(c, Y[0], axis=1), X[:, 0])
    check("dose = conc x area", dose, 1e19 * 60 * NM * 50 * NM, rel=1e-3, unit="cm^-1")


def test_box_open_edges():
    X, Y = _grid()
    c = Box("p", 3e18, y1=30 * NM, y2=60 * NM, sig=0.0).concentration(X, Y)
    assert np.all(c[(Y > 31 * NM) & (Y < 59 * NM)] == 3e18) and np.all(c[(Y < 29 * NM) | (Y > 61 * NM)] == 0)


@pytest.mark.parametrize("spec, x1, x2, sig", [
    ("box:n:1e19:30nm,60nm,0,10nm", 30 * NM, 60 * NM, 0.0),
    ("box:n:1e19:30nm,60nm,0,10nm:2nm", 30 * NM, 60 * NM, 2 * NM),
    ("box:p:3e18:-inf,inf,30nm,60nm:sigma=3nm", -np.inf, np.inf, 3 * NM),
])
def test_parse_box(spec, x1, x2, sig):
    p = doping.parse(spec)
    assert isinstance(p, Box) and (p.x1, p.x2) == (x1, x2) and p.sig == pytest.approx(sig)
    assert doping.parse(p.describe()).describe() == p.describe()          # round trip


@pytest.mark.parametrize("spec", [
    "box:n:1e19:60nm,30nm,0,10nm", "box:n:1e19:30nm,60nm,0", "box:n:1e19:30nm,60nm,0,10nm:-2nm",
    "box:n:1e19", "uniform:p:1e18:layer:inf-60nm",
])
def test_parse_box_errors(spec):
    with pytest.raises(ValueError):
        doping.parse(spec)


@pytest.mark.parametrize("sig", [1 * NM, 3 * NM, 6 * NM])
def test_metallurgical_length_theory(sig, check):
    """L_met = L - 2 sigma erfcinv(2 N_A / N_sd) for the error-function source/drain edges."""
    from scipy.special import erfcinv
    m = MOS2D(L=100 * NM, hc=1 * NM, sig=sig)
    check(f"L_met at sigma = {sig / NM:g} nm", m.metallurgical_length() / NM,
          100 - 2 * sig / NM * erfcinv(2 * 1e18 / 1e20), abs=0.8, unit="nm")


def test_gate_length_and_validation():
    assert MOS2D(L=100 * NM, ov=-5 * NM).gate_length == pytest.approx(90 * NM)
    for kw in (dict(sig=0.0), dict(lsd=10 * NM), dict(ov=-60 * NM), dict(ov=50 * NM)):
        with pytest.raises(ValueError):
            MOS2D(L=100 * NM, **kw)


def test_sd_geometry_defaults_unchanged():
    """--lsd 40nm --ov 3nm --sd-sigma 3nm are the old fixed values: same doping, bit for bit."""
    a = MOS2D(L=60 * NM, hc=2 * NM)
    b = MOS2D(L=60 * NM, hc=2 * NM, lsd=40 * NM, ov=3 * NM, sig=3 * NM)
    assert np.array_equal(a.net, b.net) and np.array_equal(a.x, b.x)


@pytest.mark.slow
def test_overlap_and_grading_trends(check_range):
    """Linear-region current at V_GS = 1 V: underlap lowers it, a more graded junction
    (shorter metallurgical channel) raises it."""
    def ilin(**kw):
        d = DD2D(L=100 * NM, hc=2 * NM, vsat=1e7, **kw)
        d.solve_dd(1.0, 0.05)
        return d.drain_current() * 100
    base = ilin()
    check_range("I_lin(underlap -6 nm) / I_lin(default)", ilin(ov=-6 * NM) / base, 0.3, 0.99)
    check_range("I_lin(sigma 6 nm) / I_lin(default)", ilin(sig=6 * NM) / base, 1.01, 1.5)


def test_cli_sd_geometry_options():
    from pmmd.cli import _join_negative_values, build_parser, device_kwargs
    a = build_parser().parse_args(_join_negative_values(
        ["idvg", "--lsd", "50nm", "--ov", "-4nm", "--sd-sigma", "5nm"]))
    kw = device_kwargs(a)
    assert kw["lsd"] == pytest.approx(50 * NM) and kw["ov"] == pytest.approx(-4 * NM)
    assert kw["sig"] == pytest.approx(5 * NM)


def test_ade_geometry_and_dope_variables():
    from pmmd.ade import namespace
    from pmmd.cli import device_kwargs
    a = namespace({"L": "100nm", "lsd": "50nm", "ov": "-6nm", "sd_sigma": "6nm",
                   "dope": "uniform:p:5e17:surface:15nm; box:n:2e19:-inf,48nm,0,10nm:2nm"})
    kw = device_kwargs(a)
    assert kw["lsd"] == pytest.approx(50 * NM) and kw["ov"] == pytest.approx(-6 * NM)
    assert kw["sig"] == pytest.approx(6 * NM)
    assert [p.describe() for p in kw["doping"]] == ["uniform:p:5e+17:surface:15nm",
                                                    "box:n:2e+19:-inf,48nm,0nm,10nm:sigma=2nm"]
    with pytest.raises(ValueError):
        namespace({"dope": "box:n:1e19:60nm,30nm,0,10nm"})


# ------------------------------------------------------------------- stage 3: Gaussian implants

from pmmd.doping import Gaussian  # noqa: E402


def test_gaussian_peak_and_dose(check):
    g = Gaussian("p", 9e12, 45 * NM, 10 * NM)
    y = np.linspace(-50 * NM, 200 * NM, 5001)
    c = g.concentration(np.zeros_like(y), y)
    check("peak = dose / (sqrt(2 pi) straggle)", c.max(), 9e12 / (np.sqrt(2 * np.pi) * 10 * NM), rel=1e-9,
          unit="cm^-3")
    check("peak depth = R_p", y[np.argmax(c)] / NM, 45, abs=0.06, unit="nm")
    check("integral = dose", np.trapezoid(c, y), 9e12, rel=1e-6, unit="cm^-2")


def test_gaussian_dose_in_silicon():
    """A shallow implant loses the part above the surface (in the oxide)."""
    assert Gaussian("p", 1e12, 0.0, 5 * NM).dose_in_silicon() == pytest.approx(5e11)
    assert Gaussian("p", 1e12, 45 * NM, 10 * NM).dose_in_silicon() == pytest.approx(1e12, rel=1e-5)
    X, Y = _fine_grid()
    nd, na = sum_species([Gaussian("p", 1e12, 0.0, 5 * NM)], X, Y)
    dose = np.trapezoid(na[400], Y[400])                    # one column; oxide part removed
    assert dose == pytest.approx(5e11, rel=0.02)


def test_gaussian_mask_window():
    """Through a window x1..x2 with lateral straggle: full inside, half on the mask edge."""
    g = Gaussian("p", 3e12, 20 * NM, 6 * NM, 40 * NM, 60 * NM, sig_x=3 * NM)
    x = np.array([30, 40, 50, 60, 70]) * NM
    c = g.concentration(x, np.full_like(x, 20 * NM)) / g.peak
    assert c[2] == pytest.approx(1, abs=1e-3) and c[1] == pytest.approx(0.5, abs=1e-3)
    assert c[3] == pytest.approx(0.5, abs=1e-3) and c[0] < 0.01 and c[4] < 0.01


@pytest.mark.parametrize("spec", [
    "gauss:p:7.5e11:10nm:4nm", "gauss:p:9e12:45nm:10nm", "gauss:n:1e15:0nm:5nm:-inf,xs+5nm:4nm",
    "gauss:p:3e12:20nm:6nm:xs-5nm,xs+15nm:3nm", "gaussian:p:1e13:0.03um:0.01um",
])
def test_parse_gauss_round_trip(spec):
    p = doping.parse(spec)
    assert isinstance(p, Gaussian) and doping.parse(p.describe()).describe() == p.describe()


@pytest.mark.parametrize("spec", [
    "gauss:p:0:10nm:4nm", "gauss:p:1e12:10nm:0", "gauss:p:1e12:10nm", "gauss:p:1e12:10nm:4nm:60nm,30nm",
    "gauss:p:1e12:10nm:4nm:30nm", "gauss:p:1e12:10nm:4nm:30nm,60nm:-1nm", "gauss:x:1e12:10nm:4nm",
])
def test_parse_gauss_errors(spec):
    with pytest.raises(ValueError):
        doping.parse(spec)


def test_gaussian_bind_follows_device():
    g = doping.parse("gauss:p:3e12:20nm:6nm:xd-15nm,xd+5nm:3nm")
    b = g.bind(40 * NM, 140 * NM)
    assert (b.x1, b.x2) == pytest.approx((125 * NM, 145 * NM))
    m = MOS2D(L=100 * NM, hc=2 * NM, doping=[g])
    assert m.na.max() > 2.9e18                                 # 1e18 body + ~2e18 pocket peak


@pytest.mark.slow
def test_implant_vt_shift_theory(check):
    """Shallow implant in a long channel: dV_t = q D (1 - y_mean / W_dep) / C_ox."""
    g = Gaussian("p", 3e11, 8 * NM, 3 * NM)
    vgs = np.round(np.arange(-0.25, 0.31, 0.05), 4)
    base = DD2D(L=1000 * NM, hc=5 * NM, Na=1e17, depth=250 * NM)
    imp = DD2D(L=1000 * NM, hc=5 * NM, Na=1e17, depth=250 * NM, doping=[g])
    _, phif = _vt_theory(base, 1e17)
    vt0 = float(np.interp(2 * phif, _vt_surface(base, vgs), vgs))
    vt1 = float(np.interp(2 * phif, _vt_surface(imp, vgs), vgs))
    wdep = np.sqrt(2 * EPS_SI * 2 * phif / (Q * 1e17))
    theory = Q * g.dose_in_silicon() * (1 - 8 * NM / wdep) / (base.kd * EPS0 / base.tox)
    check("V_t shift of a 3e11 cm^-2 implant", (vt1 - vt0) * 1e3, theory * 1e3, rel=0.12, unit="mV")


@pytest.mark.slow
def test_stalled_gummel_point_is_accepted(check):
    """An update that never falls below the tolerance while the drain current is constant is accepted as
    converged (stalled). Punch-through stopper, V_GS = 1 V, V_DS = 0.9 V: this point used to stall by
    itself (a ~1 mV wobble at the drain junction) and now converges, so the stall is forced with a
    tolerance below the round-off; the current must be the same."""
    d = DD2D(L=100 * NM, hc=2 * NM, vsat=1e7, doping=[doping.parse("gauss:p:9e12:45nm:10nm")])
    for v in np.arange(0, 0.851, 0.05):
        d.solve_dd(1.0, round(float(v), 3))
    i85 = d.drain_current() * 100
    d.solve_dd(1.0, 0.9)
    assert d.converged and not d.stalled and d.splits == 0
    full = d.drain_current() * 100
    d.solve_dd(1.0, 0.9, tol=1e-30)
    assert d.converged and d.stalled and d.splits == 0
    i90 = d.drain_current() * 100
    check("I_D of the stalled point", i90, full, rel=2e-5, unit="uA/um")
    d.solve_dd(1.0, 0.95)
    assert d.converged and not d.stalled
    check("I_D at the stalled point lies between its neighbours", i90, (i85 + d.drain_current() * 100) / 2,
          rel=1e-3, unit="uA/um")
    assert d.continuity_error() < 1e-9


# ------------------------------------------- Pearson IV, process-style implants, implant sweeps

from pmmd.doping import Pearson, implant, implant_range  # noqa: E402


@pytest.mark.parametrize("gamma", [-0.8, -0.4, 0.0, 0.5])
def test_pearson_moments(gamma, check):
    """The Pearson IV profile has exactly the requested dose, mean, straggle and skewness."""
    p = Pearson("p", 1e13, 50 * NM, 15 * NM, gamma=gamma)
    y = np.linspace(-200 * NM, 400 * NM, 60001)
    c = p.depth_profile(y)
    dose = np.trapezoid(c, y)
    mean = np.trapezoid(c * y, y) / dose
    std = np.sqrt(np.trapezoid(c * (y - mean) ** 2, y) / dose)
    skew = np.trapezoid(c * (y - mean) ** 3, y) / dose / std ** 3
    check("dose", dose, 1e13, rel=1e-4, unit="cm^-2")
    check("mean = R_p", mean / NM, 50, abs=0.05, unit="nm")
    check("std = dR_p", std / NM, 15, abs=0.05, unit="nm")
    check("skewness", skew, gamma, abs=0.01)


def test_pearson_negative_skew_peaks_deeper():
    """Boron-like negative skewness: the peak is deeper than R_p and the tail points to the surface."""
    p = Pearson("p", 1e13, 50 * NM, 15 * NM, gamma=-0.8)
    y = np.linspace(0, 150 * NM, 3001)
    assert y[np.argmax(p.depth_profile(y))] > 52 * NM
    with pytest.raises(ValueError):
        Pearson("p", 1e13, 50 * NM, 15 * NM, gamma=-0.8, beta=3.0)        # not a Pearson IV pair


@pytest.mark.parametrize("species, kev, rp, drp", [
    ("B", 100, 299, 71), ("P", 100, 124, 46), ("As", 100, 58, 21), ("B", 10, 33, 17),
    ("BF2", 45, 33.3, 17.1),                                     # BF2: 11/49 of the energy to the boron
])
def test_implant_range_table(species, kev, rp, drp):
    r, s = implant_range(species, kev)
    assert r / NM == pytest.approx(rp, rel=0.01) and s / NM == pytest.approx(drp, rel=0.01)


def test_implant_range_errors():
    for sp, e in (("Sb", 50), ("As", 3), ("B", 300), ("BF2", 20)):
        with pytest.raises(ValueError):
            implant_range(sp, e)


def test_screen_oxide_and_tilt():
    plain = implant("B", 10, 1e13)
    screen = implant("B", 10, 1e13, screen=5 * NM)
    assert screen.rp == pytest.approx(plain.rp - 5 * NM) and screen.dose_in_silicon() < plain.dose_in_silicon()
    tilt = implant("B", 10, 4e12, tilt_deg=30, window=(0.0, 20 * NM))
    rp0, drp0 = implant_range("B", 10)
    assert tilt.rp == pytest.approx(rp0 * np.cos(np.radians(30)))
    assert tilt.x1 == pytest.approx(rp0 * 0.5) and tilt.x2 == pytest.approx(20 * NM + rp0 * 0.5)


@pytest.mark.parametrize("spec", [
    "implant:B:10keV:1e13", "implant:BF2:25keV:8e11:screen=2nm", "implant:B:15keV:9e12:gamma=-0.5",
    "implant:B:10keV:4e12:tilt=30:window=xs-20nm,xs", "implant:As:5keV:4e11",
    "pearson:p:1e13:50nm:15nm:-0.5", "pearson:p:1e13:50nm:15nm:-0.5:4:xs,xd:5nm",
])
def test_parse_implant_and_pearson(spec):
    p = doping.parse(spec)
    assert p.dose_in_silicon() > 0
    assert doping.parse(p.describe()).describe() == p.describe()


@pytest.mark.parametrize("spec", [
    "implant:B:10:1e13:tilt", "implant:B:10keV:1e13:angle=7", "implant:Sb:10keV:1e13", "implant:B:10MeV:1e13",
    "implant:B:5keV:1e13:screen=60nm", "pearson:p:1e13:50nm:15nm", "pearson:p:1e13:50nm:15nm:3.5",
])
def test_parse_implant_errors(spec):
    with pytest.raises(ValueError):
        doping.parse(spec)


def test_dope_template_needs_a_sweep():
    from pmmd.cli import DopeTemplate, build_parser, device_kwargs
    a = build_parser().parse_args(["idvg", "--dope", "gauss:p:{v}:10nm:4nm"])
    assert isinstance(a.dope[0], DopeTemplate)
    assert a.dope[0].fill("1e12").describe() == "gauss:p:1e+12:10nm:4nm"
    with pytest.raises(ValueError, match="sweep"):
        device_kwargs(a)


def test_sweep_value_number():
    from pmmd.cli import sweep_value_number
    assert sweep_value_number("1e12") == (1e12, "") and sweep_value_number("25nm") == (pytest.approx(25), "nm")
    assert sweep_value_number("15keV") == (15, "keV")
