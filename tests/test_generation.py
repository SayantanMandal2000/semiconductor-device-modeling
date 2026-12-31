"""GIDL and SRH (pmmd.generation) and the split of the off current (pmmd leakage)."""
import csv

import numpy as np
import pytest

from pmmd import cli, generation, leakcmd
from pmmd.solvers import DD2D

KW = dict(L=60e-7, tox=2e-7, Na=1e18, hc=2e-7, mu0=300, vsat=1e7)


def test_tunnel_length_in_a_uniform_field():
    """Bands tilted by F: the path is E_g / F along the field; none where the total bending is under E_g."""
    x, y = np.linspace(0, 20e-7, 21), np.linspace(0, 40e-7, 161)
    psi = np.tile(1e6 * y, (len(x), 1))                          # 1 MV/cm downwards, 4 V in all
    lt, xe, ye = generation.tunnel_length(x, y, psi, 1.12)
    assert lt[10, 0] == pytest.approx(1.12e-6, rel=1e-6)
    assert xe[10, 0] == pytest.approx(x[10]) and ye[10, 0] == pytest.approx(1.12e-6, rel=1e-6)
    assert np.isinf(lt[10, -1])
    assert np.all(np.isinf(generation.tunnel_length(x, y, 0.2 * psi, 1.12)[0]))


def test_kane_and_tat_limits():
    assert generation.kane(1e6) == pytest.approx(4e14 * 1e15 * np.exp(-19), rel=1e-12)
    g = generation.tat_factor(np.array([1e3, 3e5, 1e6]), 0.02585, np.full(3, 0.56))
    assert g[0] < 0.1 and g[0] < g[1] < g[2]                     # no enhancement in a weak field
    assert generation.tat_factor(np.array([1e6]), 0.02585, np.array([0.0]))[0] == 0.0


@pytest.mark.parametrize("quantum", [False, True])
def test_no_generation_in_equilibrium(quantum):
    d = DD2D(quantum=quantum, **KW)
    d.solve_dd(0.0, 0.0)
    r = generation.leakage(d)
    d.solve_dd(0.0, 1.0)
    assert r["i_gidl"] == pytest.approx(0.0, abs=1e-25) and r["i_srh"] < 1e-6 * generation.leakage(d)["i_srh"]


def test_bias_dependence_and_location():
    """GIDL and SRH grow for more negative V_GS and higher V_DS; the strongest GIDL at -0.9 V is at the
    surface near the drain. A shorter lifetime raises SRH in proportion without the field enhancement."""
    d = DD2D(**KW)
    r = {}
    for vg, vd in ((0.0, 0.5), (0.0, 1.0), (-0.3, 1.0), (-0.6, 1.0), (-0.9, 1.0)):
        d.solve_dd(vg, vd)
        r[vg, vd] = generation.leakage(d)
    for k in ("i_gidl", "i_srh"):
        s = [r[v][k] for v in r]
        assert np.all(np.diff(s) > 0), (k, s)
    q = r[-0.9, 1.0]
    i, j = np.unravel_index(np.argmax(q["g_gidl"]), q["g_gidl"].shape)
    assert q["y"][j] < 3e-7 and abs(q["x"][i] - d.xd) < 12e-7
    a, b = (generation.leakage(d, tau=t, tat=False)["i_srh"] for t in (1e-6, 1e-7))
    assert b == pytest.approx(10 * a, rel=1e-6)
    assert generation.leakage(d, a=8e14)["i_gidl"] == pytest.approx(2 * q["i_gidl"], rel=1e-9)


def test_srh_grows_with_temperature():
    out = []
    for t in (300.0, 400.0):
        d = DD2D(T=t, **KW)
        d.solve_dd(0.0, 1.0)
        out.append(generation.leakage(d, tat=False)["i_srh"])
    assert out[1] / out[0] > 100


def test_subthreshold_extrapolation():
    vg = np.arange(-0.6, 0.21, 0.1)
    true = 1e-3 * 10 ** (vg / 0.08)
    noisy = np.where(true < 1e-7, -2e-9, true)
    assert np.allclose(leakcmd.subthreshold(vg, noisy), true, rtol=1e-6)


def test_cli_leakage(tmp_path, capsys):
    out = tmp_path / "l"
    assert cli.main(["leakage", "--L", "100nm", "--gate-stack", "SiO2:0.5nm,HfO2:8nm", "--vgs=-0.9:0.3:0.3",
                     "--vds", "1", "--out", str(out)]) == 0
    text = capsys.readouterr().out
    assert "least leakage" in text and (out / "leakage.png").exists()
    r = list(csv.DictReader(open(out / "leakage_VDS_1V.csv", encoding="utf-8")))
    tot = [float(x["total_uA_per_um"]) for x in r]
    assert 0 < int(np.argmin(tot)) < len(tot) - 1                # a minimum inside the sweep
    assert r[-1]["dominant"] == "subthreshold" and r[0]["dominant"] in ("GIDL", "SRH")
    parts = sum(float(r[0][k]) for k in ("subthreshold_uA_per_um", "gate_uA_per_um", "GIDL_uA_per_um", "SRH_uA_per_um"))
    assert parts == pytest.approx(tot[0], rel=1e-4)
