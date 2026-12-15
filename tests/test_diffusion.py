"""Stage 4: diffusion profiles (erfc, drive-in) and anneals of implanted profiles."""
import math

import numpy as np
import pytest
from scipy.special import erfcinv

from pmmd import doping as d

NM = 1e-7
Y = np.linspace(0.0, 600 * NM, 120001)


def test_boron_diffusivity_at_1000c():
    assert d.diffusivity("B", 1273.15) == pytest.approx(1.5e-14, rel=0.05)
    assert d.diffusivity("As", 1273.15) < d.diffusivity("P", 1273.15) < d.diffusivity("B", 1273.15)
    with pytest.raises(ValueError):
        d.diffusivity("B", 300.0)


@pytest.mark.parametrize("text,value", [("1000C", 1273.15), ("1273.15K", 1273.15)])
def test_temperature_units(text, value):
    assert d._temperature(text) == pytest.approx(value)


@pytest.mark.parametrize("text,value", [("30s", 30.0), ("500ms", 0.5), ("2min", 120.0), ("1h", 3600.0)])
def test_duration_units(text, value):
    assert d._duration(text) == pytest.approx(value)


def test_diffusion_length_from_process():
    ld = d.diffusion_length("1000C/60s", "B")
    assert ld == pytest.approx(math.sqrt(d.diffusivity("B", 1273.15) * 60.0))
    assert d.diffusion_length("8nm", "B") == pytest.approx(8 * NM)


def test_erfc_dose_and_junction():
    p = d.parse("erfc:p:1e20:20nm")
    assert np.trapezoid(p.depth_profile(Y), Y) == pytest.approx(2 * 1e20 * 20 * NM / math.sqrt(math.pi), rel=1e-6)
    assert p.junction_depth(1e16) == pytest.approx(2 * 20 * NM * erfcinv(1e16 / 1e20), rel=1e-9)


def test_drive_in_keeps_dose():
    p = d.parse("drive:p:1e13:30nm")
    c = p.depth_profile(Y)
    assert np.trapezoid(c, Y) == pytest.approx(1e13, rel=1e-6)
    assert c[0] == pytest.approx(1e13 / (math.sqrt(math.pi) * 30 * NM), rel=1e-9)
    assert p.junction_depth(1e16) == pytest.approx(2 * 30 * NM * math.sqrt(math.log(c[0] / 1e16)), rel=1e-9)


def test_anneal_gauss_keeps_peak_position_and_broadens():
    g = d.parse("gauss:p:9e12:45nm:10nm:anneal=8nm")
    assert g.rp == pytest.approx(45 * NM)
    assert g.drp == pytest.approx(math.sqrt(10**2 + 2 * 8**2) * NM)


def test_anneal_pearson_cumulants():
    raw = d.parse("implant:B:15keV:9e12:gamma=-0.5")
    ann = d.parse("implant:B:15keV:9e12:gamma=-0.5:anneal=10nm")
    s0, s1 = raw.drp, ann.drp
    assert s1 ** 2 == pytest.approx(s0 ** 2 + 2 * (10 * NM) ** 2)
    assert ann.gamma == pytest.approx(raw.gamma * (s0 / s1) ** 3)
    assert ann.beta >= d.pearson4_beta(ann.gamma) - 1e-9
    assert ann.rp == pytest.approx(raw.rp)


def test_anneal_keeps_dose_far_from_surface():
    raw = d.parse("gauss:p:5e12:120nm:10nm")
    ann = d.parse("gauss:p:5e12:120nm:10nm:anneal=1000C/60s")
    assert ann.dose_in_silicon() == pytest.approx(raw.dose_in_silicon(), rel=1e-6)


def test_window_edge_broadens_with_anneal():
    g = d.parse("gauss:p:4e12:20nm:8nm:xs-20nm,xs:anneal=5nm")
    assert g.sig_x == pytest.approx(math.sqrt(2) * 5 * NM)


@pytest.mark.parametrize("spec", ["erfc:p:1e20:20nm", "drive:n:1e13:30nm", "erfc:n:1e20:7nm:window=-inf,xs"])
def test_describe_round_trip(spec):
    p = d.parse(spec)
    q = d.parse(p.describe())
    assert q.describe() == p.describe()


@pytest.mark.parametrize("spec", ["erfc:p:1e20", "erfc:x:1e20:20nm", "drive:p:1e13:20nm:bogus=1",
                                  "gauss:p:1e12:20nm:5nm:anneal=300C/1s", "erfc:p:1e20:1000C/10q"])
def test_bad_specs(spec):
    with pytest.raises(ValueError):
        d.parse(spec)
