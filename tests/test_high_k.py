"""High-k gate stacks: layered gate dielectric in MOS2D, EOT, --gate-stack / --eot."""
import argparse

import numpy as np
import pytest
from scipy.optimize import brentq

from pmmd import ade, cli
from pmmd.constants import EPS0, Q
from pmmd.solvers.poisson2d_bulk import MOS2D, _oxide_mesh

NM = 1e-7
HFO2 = 22.0
T_HK_1NM = (1.0 - 0.5) * HFO2 / 3.9 * NM        # HfO2 on 0.5 nm SiO2 for EOT = 1 nm (2.82 nm)
STACK_1NM = [(3.9, 0.5 * NM), (HFO2, T_HK_1NM)]


def _psi_s(m, vg):
    m.solve(vg, 0.0)
    i = int(np.argmin(np.abs(m.x - 0.5 * (m.xs + m.xd))))
    return m.psi[i, m.j0]


def _vg_at(m, psi_target):
    return brentq(lambda v: _psi_s(m, v) - psi_target, -1.5, 2.0, xtol=1e-6)


# ------------------------------------------------------------------ mesh and permittivity
def test_one_layer_mesh_is_unchanged():
    y, k = _oxide_mesh([(3.9, 2 * NM)], 6)
    assert np.array_equal(y, np.linspace(-2 * NM, 0, 6))
    assert np.all(k == 3.9)


def test_layered_mesh_has_nodes_on_boundaries():
    y, k = _oxide_mesh([(3.9, 0.5 * NM), (22.0, 2 * NM), (9.0, 1 * NM)], 6)
    assert y[0] == pytest.approx(-3.5 * NM) and y[-1] == 0 and np.all(np.diff(y) > 0)
    for b in (-0.5 * NM, -2.5 * NM):
        assert np.min(np.abs(y - b)) < 1e-15
    for kk, lo, hi in ((3.9, -0.5, 0), (22.0, -2.5, -0.5), (9.0, -3.5, -2.5)):
        cells = np.where(k == kk)[0]
        assert len(cells) >= 2                                      # at least two cells per layer
        assert y[cells[0]] == pytest.approx(lo * NM) and y[cells[-1] + 1] == pytest.approx(hi * NM)


def test_default_device_equals_one_layer_stack():
    a, b = MOS2D(L=100 * NM), MOS2D(L=100 * NM, stack=[(3.9, 2 * NM)])
    assert np.array_equal(a.y, b.y) and (a.A != b.A).nnz == 0
    assert a.tox == b.tox == pytest.approx(2 * NM) and a.eot == pytest.approx(2 * NM)


def test_stack_attributes_and_series_capacitance():
    m = MOS2D(L=100 * NM, stack=STACK_1NM)
    assert m.tox == pytest.approx(0.5 * NM + T_HK_1NM)
    assert m.eot == pytest.approx(1 * NM)
    assert m.cox == pytest.approx(EPS0 / (0.5 * NM / 3.9 + T_HK_1NM / HFO2))      # series capacitors
    assert m.kd == 3.9                                                             # layer on the silicon
    assert m.layers == [(3.9, 0.5 * NM), (HFO2, T_HK_1NM)]


def test_node_permittivity_at_the_layer_boundary():
    m = MOS2D(L=100 * NM, stack=STACK_1NM)
    j = int(np.argmin(np.abs(m.y + 0.5 * NM)))                     # SiO2 / HfO2 boundary row
    h1, h2 = m.y[j] - m.y[j - 1], m.y[j + 1] - m.y[j]
    want = (HFO2 * h1 + 3.9 * h2) / (h1 + h2) * EPS0
    assert m.eps[0, j] == pytest.approx(want)
    assert m.eps[0, j - 1] == pytest.approx(HFO2 * EPS0) and m.eps[0, j + 1] == pytest.approx(3.9 * EPS0)


@pytest.mark.parametrize("stack,msg", [([], "at least one"), ([(0.5, NM)], ">= 1"), ([(3.9, 0.0)], "> 0")])
def test_bad_stack(stack, msg):
    with pytest.raises(ValueError, match=msg):
        MOS2D(L=100 * NM, stack=stack)


# ------------------------------------------------------------------ physics: EOT sets the electrostatics
def test_same_eot_same_long_channel_electrostatics():
    """Long channel: the gate voltage for threshold-level surface potential depends on C_ox only,
    so 1 nm SiO2 and 0.5 nm SiO2 + 2.82 nm HfO2 (EOT 1 nm) need the same V_G."""
    sio2 = MOS2D(L=1000 * NM, tox=1 * NM)
    psi = _psi_s(sio2, 0.2)
    assert _vg_at(MOS2D(L=1000 * NM, stack=STACK_1NM), psi) == pytest.approx(0.2, abs=2e-3)


@pytest.mark.slow
def test_physical_thickness_alone_is_not_what_counts():
    """The same 2.82 nm of HfO2 alone is a much thinner EOT than 2.82 nm of SiO2: less V_G needed."""
    psi = _psi_s(MOS2D(L=1000 * NM, tox=1 * NM), 0.2)
    v_hk = _vg_at(MOS2D(L=1000 * NM, stack=[(HFO2, T_HK_1NM)]), psi)
    v_ox = _vg_at(MOS2D(L=1000 * NM, tox=T_HK_1NM), psi)
    assert v_hk < 0.2 < v_ox


def test_fixed_charge_shift_uses_eot():
    """Q_f at the Si interface shifts V_G by -q Q_f / C_ox, with C_ox = 3.9 eps_0 / EOT."""
    base, hk = MOS2D(L=1000 * NM, stack=STACK_1NM), MOS2D(L=1000 * NM, stack=STACK_1NM, qf=1e12)
    psi = _psi_s(base, 0.2)
    dv = _vg_at(hk, psi) - 0.2
    assert dv == pytest.approx(-Q * 1e12 / (3.9 * EPS0 / (1 * NM)), rel=0.02)


# ------------------------------------------------------------------ command line
@pytest.mark.parametrize("text,want", [
    ("SiO2:0.5nm,HfO2:2nm", [("SiO2", 3.9, 0.5 * NM), ("HfO2", 22.0, 2 * NM)]),
    ("hfo2:1.5nm", [("HfO2", 22.0, 1.5 * NM)]),
    ("SiO2:0.6nm, k18:2nm", [("SiO2", 3.9, 0.6 * NM), ("k18", 18.0, 2 * NM)]),
    ("al2o3:1nm,ZrO2:1nm,La2O3:1nm", [("Al2O3", 9.0, NM), ("ZrO2", 25.0, NM), ("La2O3", 27.0, NM)]),
])
def test_gate_stack_spec(text, want):
    got = cli.gate_stack_spec(text)
    assert [(n, k) for n, k, _ in got] == [(n, k) for n, k, _ in want]
    assert [t for *_, t in got] == pytest.approx([t for *_, t in want])


@pytest.mark.parametrize("text,msg", [("HfO2", "MATERIAL:THICKNESS"), ("Unobtainium:1nm", "unknown dielectric"),
                                      ("k0.5:1nm", ">= 1"), ("HfO2:0nm", "> 0"), ("HfO2:abc", "not a length"),
                                      (",", "empty")])
def test_bad_gate_stack_spec(text, msg):
    with pytest.raises(argparse.ArgumentTypeError, match=msg):
        cli.gate_stack_spec(text)


def _args(*argv):
    return cli.build_parser().parse_args(["extract", *argv])


def test_gate_layers_resolution():
    assert cli.gate_layers(_args()) == [("SiO2", 3.9, 2 * NM)]                      # default
    assert cli.gate_layers(_args("--tox", "1.2nm"))[0][2] == pytest.approx(1.2 * NM)
    assert cli.gate_layers(_args("--eot", "0.9nm")) == [("SiO2", 3.9, pytest.approx(0.9 * NM))]
    lay = cli.gate_layers(_args("--gate-stack", "SiO2:0.5nm,HfO2:9nm", "--eot", "1nm"))
    assert lay[0][2] == pytest.approx(0.5 * NM)                                      # interlayer kept
    assert lay[1][2] == pytest.approx(T_HK_1NM)                                      # top layer sized
    assert cli.eot_of(lay) == pytest.approx(1 * NM)


@pytest.mark.parametrize("argv,msg", [
    (["--tox", "1nm", "--gate-stack", "HfO2:2nm"], "--tox sets a plain SiO2"),
    (["--tox", "1nm", "--eot", "1nm"], "--tox sets a plain SiO2"),
    (["--gate-stack", "SiO2:1nm,HfO2:2nm", "--eot", "0.8nm"], "not above the EOT"),
])
def test_conflicting_oxide_options(argv, msg):
    with pytest.raises(ValueError, match=msg):
        cli.gate_layers(_args(*argv))


def test_conflict_is_a_clean_cli_error(tmp_path, capsys):
    rc = cli.main(["idvg", "--tox", "1nm", "--gate-stack", "HfO2:2nm", "--out", str(tmp_path)])
    assert rc == 2 and "--tox sets a plain SiO2" in capsys.readouterr().err


def test_description_names_the_stack():
    assert "t_ox = 2 nm" in cli.describe(_args())
    d = cli.describe(_args("--gate-stack", "SiO2:0.5nm,HfO2:2nm"))
    assert "gate stack HfO2 2 nm / SiO2 0.5 nm (EOT 0.855 nm)" in d


def test_device_gets_the_stack():
    kw = cli.device_kwargs(_args("--gate-stack", "SiO2:0.5nm,HfO2:2nm"))
    assert kw["stack"] == [(3.9, pytest.approx(0.5 * NM)), (22.0, pytest.approx(2 * NM))]
    assert "tox" not in kw


def test_eot_is_sweepable():
    assert "eot" in cli.SWEEPABLE and "eot" in cli.NM_PARAMS


def test_ade_stack_drops_default_tox():
    a = ade.namespace({**ade.DEFAULT_STATE["design_variables"], "gate_stack": "SiO2:0.5nm,HfO2:2nm"})
    assert a.tox is None and cli.eot_of(cli.gate_layers(a)) == pytest.approx(0.5 * NM + 2 * NM * 3.9 / 22)
    b = ade.namespace(dict(ade.DEFAULT_STATE["design_variables"]))
    assert b.tox == pytest.approx(2 * NM)


def test_idvg_runs_with_a_stack(tmp_path, capsys):
    rc = cli.main(["idvg", "--L", "1um", "--grid", "fast", "--gate-stack", "SiO2:0.5nm,HfO2:2nm",
                   "--vgs", "0,1", "--vds", "0.05", "--no-plot", "--out", str(tmp_path)])
    out = capsys.readouterr().out
    assert rc == 0 and "gate stack HfO2 2 nm / SiO2 0.5 nm (EOT 0.855 nm)" in out


@pytest.mark.slow
def test_extract_reports_eot_and_matches_sio2(tmp_path):
    """Extract: the stack run has an EOT row; V_t and SS equal the SiO2 device of the same EOT."""
    import csv

    def fom(*argv, out):
        assert cli.main(["extract", "--L", "1um", "--no-plot", "--out", str(out), *argv]) in (0, 1)
        with open(out / "figures_of_merit.csv") as f:
            return {r["quantity"]: float(r["value"]) for r in csv.DictReader(f)}
    a = fom("--tox", "1nm", out=tmp_path / "a")
    b = fom("--gate-stack", "SiO2:0.5nm,HfO2:2nm", "--eot", "1nm", out=tmp_path / "b")
    assert "eot" not in a and b["eot"] == pytest.approx(1.0)
    assert b["vt_lin"] == pytest.approx(a["vt_lin"], abs=3e-3)
    assert b["ss_lin"] == pytest.approx(a["ss_lin"], rel=0.01)


@pytest.mark.parametrize("items,want_nm", [(["0.7", "1.0", "1.4nm"], [0.7, 1.0, 1.4]),
                                           (["200nm", "100nm", "60nm"], [200, 100, 60]),     # order kept
                                           (["-6nm", "0", "3nm"], [-6, 0, 3]),
                                           (["1nm", "2nm"], [1, 2]),                          # two values
                                           (["0.1um", "50nm"], [100, 50])])
def test_sweep_lengths_take_the_last_unit(items, want_nm):
    assert [v * 1e7 for v in cli.sweep_lengths(items)] == pytest.approx(want_nm)
