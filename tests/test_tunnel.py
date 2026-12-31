"""Gate leakage (pmmd.tunnel, pmmd ig): magnitude against BSIM4, limits, stacks, parts, CLI."""
import csv

import numpy as np
import pytest

from pmmd import cli, cv, tunnel
from pmmd.constants import EPS0
from pmmd.solvers import DD2D


def mos_j(tox_nm, quantum=False, vg=1.0):
    """(J_G of the 1D MOS capacitor with n+ poly at V_G, V_ox)."""
    m = cv.MOSCap.from_profile([0, 1e-5], [-1e18] * 2, cox=3.9 * EPS0 / (tox_nm * 1e-7), phi_m=4.05, quantum=quantum)
    x = m.solve(vg)
    psi = x[0] if quantum else x
    ps = psi[m.s]
    vox = psi[m.s - 1] - ps
    f = None
    if quantum:
        fs = vox / (tox_nm * 1e-7) * 3.9 / 11.7
        f = np.array([max(fs / 2, fs - tunnel.Q * m.n_inv(x) / (2 * tunnel.EPS_SI))])
    lay = tunnel.layer_params([("SiO2", 3.9, tox_nm * 1e-7)])
    return tunnel.current_density([0.56 - ps], [0.0], [-vg], [vox], lay, ec_g=np.array([-vg]), field=f)[0], vox


@pytest.mark.parametrize("tox", [1.2, 1.5, 2.0, 2.5, 3.0])
def test_magnitude_against_bsim4(tox):
    """SiO2, V_G = 1 V, no fitting: within a factor 1.5 (classical) and 4 (quantum) of BSIM4 over 9 decades."""
    j, vox = mos_j(tox)
    ref = tunnel.bsim_igc(1.0, 0.8, vox, tox * 1e-7)
    assert 1 / 1.5 < j / ref < 1.5
    jq, vox = mos_j(tox, quantum=True)
    assert 1 / 4 < jq / tunnel.bsim_igc(1.0, 0.8, vox, tox * 1e-7) < 1.5


def test_no_current_in_equilibrium_and_sign():
    lay = tunnel.layer_params([("SiO2", 3.9, 1.5e-7)])
    kw = dict(ec_s=[-0.1], v_ox=[0.5], layers=lay)
    assert tunnel.current_density(ef_s=[0.0], ef_g=[0.0], **kw)[0] == 0.0
    assert tunnel.current_density(ef_s=[0.0], ef_g=[-0.5], **kw)[0] > 0
    assert tunnel.current_density(ef_s=[0.0], ef_g=[0.5], **kw)[0] < 0


def test_transmission_rectangular_and_split_layer():
    """Flat barrier: exp(-2 kappa t); one layer cut in two gives the same T."""
    m, b, t = 0.4, 3.15, 1.5e-7
    e = np.array([[0.0]])
    one = tunnel.transmission(e, e, 0 * e, [(3.9, t, b, m)])[0, 0]
    assert one == pytest.approx(np.exp(-2 * np.sqrt(m * b / tunnel.HB2_2M0) * t), rel=1e-9)
    v = 0 * e + 0.8
    a = tunnel.transmission(e, e, v, [(3.9, t, b, m)])[0, 0]
    c = tunnel.transmission(e, e, v, [(3.9, 0.4 * t, b, m), (3.9, 0.6 * t, b, m)])[0, 0]
    assert c == pytest.approx(a, rel=1e-9) and a > one


def test_layer_parameters():
    assert tunnel.layer_params([("HfO2", 22.0, 1e-7)])[0] == (22.0, 1e-7, 1.5, 0.18)
    assert tunnel.layer_params([("HfO2", 22.0, 1e-7)], "p")[0][2] == 3.3
    assert tunnel.layer_params([("HfO2", 22.0, 1e-7)], "n", {"hfo2": (1.3, 0.2)})[0][2:] == (1.3, 0.2)
    with pytest.raises(ValueError, match="no tunnelling barrier known"):
        tunnel.layer_params([("k22", 22.0, 1e-7)])


def test_device_parts():
    """On: channel to gate, spread over the gate. Off at high V_DS: gate to drain, at the drain end."""
    d = DD2D(L=60e-7, tox=1.5e-7, Na=1e18, hc=2e-7, mu0=300, vsat=1e7)
    lay = tunnel.layer_params([("SiO2", 3.9, 1.5e-7)])
    d.solve_dd(1.0, 0.05)
    on = tunnel.gate_current(d, lay)
    assert on["ig"] == pytest.approx(on["igs"] + on["igc"] + on["igd"]) and on["igc"] > 0.7 * on["ig"] > 0
    assert 0.3 < on["igcd"] / on["igc"] < 0.6
    d.solve_dd(0.0, 1.0)
    off = tunnel.gate_current(d, lay)
    assert off["ig"] < 0 and abs(off["igs"]) < 0.01 * abs(off["ig"])
    assert np.argmax(np.abs(off["jg"])) > len(off["jg"]) / 2
    assert tunnel.gate_current(d, lay, scale=3.0)["ig"] == pytest.approx(3 * off["ig"])


def test_cli_ig_high_k(tmp_path, capsys):
    out = tmp_path / "ig"
    assert cli.main(["ig", "--L", "60nm", "--gate-stack", "SiO2:0.5nm,HfO2:4nm", "--vs-sio2", "--vgs", "0,0.5,1",
                     "--out", str(out)]) == 0
    assert "I_D off + I_G" in capsys.readouterr().out
    r = list(csv.DictReader(open(out / "ig_summary.csv", encoding="utf-8")))
    hk, ox = (float(x["JG_on_A_per_cm2"]) for x in r)
    assert 0 < hk < 1e-3 * ox and (out / "ig.png").exists()
    assert cli.main(["ig", "--gate-stack", "k22:5nm", "--out", str(tmp_path / "x")]) == 2
    assert "--ig-layer k22" in capsys.readouterr().err and not (tmp_path / "x").exists()


def test_cli_extract_with_gate_leakage(tmp_path):
    out = tmp_path / "e"
    assert cli.main(["extract", "--L", "60nm", "--gate-leakage", "--vg-min", "0", "--vg-step", "0.1",
                     "--vds-sat", "0.5", "--out", str(out), "--no-plot"]) in (0, 3)
    r = {x["quantity"]: float(x["value"]) for x in csv.DictReader(open(out / "figures_of_merit.csv", encoding="utf-8"))}
    assert r["ig_on"] > 0 > r["ig_off"] and r["ioff_total"] >= r["i_off"]
    assert (out / "gate_current_VDS_0.5V.csv").exists()


def test_quantum_source_overlap_is_not_above_classical():
    """The n+ source holds bulk electrons: the quantum correction must not raise its leakage (a dip of the band
    at the oxide was once counted as a well: 4 times too much), and I_G changes sign once along V_G."""
    lay = tunnel.layer_params([("SiO2", 3.9, 2e-7)])
    ig = {}
    for q in (False, True):
        d = DD2D(L=60e-7, tox=2e-7, Na=1e18, hc=2e-7, mu0=300, vsat=1e7, quantum=q)
        ig[q] = []
        for vg in (0.1, 0.2, 0.3, 0.4):
            d.solve_dd(vg, 0.5)
            ig[q].append(tunnel.gate_current(d, lay))
    for c, q in zip(ig[False], ig[True], strict=True):
        assert 0 < q["igs"] < 1.6 * c["igs"]
    tot = np.array([q["ig"] for q in ig[True]])
    assert np.all(np.diff(tot) > 0)
