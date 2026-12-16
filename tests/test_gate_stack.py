"""Gate stack: work function (--gate / --phi-m), fixed oxide charge Q_f, interface traps D_it."""
import argparse

import numpy as np
import pytest
from scipy.optimize import brentq

from pmmd import cli
from pmmd.constants import EPS0, Q
from pmmd.solvers.poisson2d_bulk import MOS2D

NM = 1e-7
COX = 3.9 * EPS0 / (2 * NM)


def _psi_s(m, vg):
    m.solve(vg, 0.0)
    i = int(np.argmin(np.abs(m.x - 0.5 * (m.xs + m.xd))))
    return m.psi[i, m.j0]


def _vg_at(m, psi_target):
    return brentq(lambda v: _psi_s(m, v) - psi_target, -1.5, 2.0, xtol=1e-6)


@pytest.fixture(scope="module")
def ref():
    base = MOS2D(L=1000 * NM)
    psi = _psi_s(base, 0.25)                      # ~2 phi_F: threshold
    return psi, 0.25


@pytest.mark.parametrize("qf", [1e12, -5e11])
def test_fixed_charge_shifts_vg_by_q_qf_over_cox(ref, qf):
    psi, vg0 = ref
    dv = _vg_at(MOS2D(L=1000 * NM, qf=qf), psi) - vg0
    assert dv == pytest.approx(-Q * qf / COX, rel=0.01)


def test_interface_traps_shift_vg_by_their_charge(ref):
    """At a fixed surface potential psi_s (from the intrinsic level, phi_n = 0) the traps hold
    -q D_it psi_s, so the gate needs q D_it psi_s / C_ox more."""
    psi, vg0 = ref
    dv = _vg_at(MOS2D(L=1000 * NM, dit=1e12), psi) - vg0
    assert dv == pytest.approx(Q * 1e12 * psi / COX, rel=0.01)


def test_work_function_shift_is_one_to_one(ref):
    psi, vg0 = ref
    dv = _vg_at(MOS2D(L=1000 * NM, phi_m=4.65), psi) - vg0
    assert dv == pytest.approx(0.60, abs=1e-4)


@pytest.mark.parametrize("text,value", [("TiN", 4.65), ("tin", 4.65), ("p+poly", 5.17), ("n+poly", 4.05),
                                        ("4.6eV", 4.6), ("4.72", 4.72)])
def test_gate_materials(text, value):
    assert cli.gate_material(text) == pytest.approx(value)


def test_unknown_gate_and_negative_dit():
    with pytest.raises(argparse.ArgumentTypeError):
        cli.gate_material("unobtainium")
    with pytest.raises(argparse.ArgumentTypeError):
        cli.nonneg("-1e11")
    with pytest.raises(ValueError):
        MOS2D(L=100 * NM, dit=-1.0)


def test_gate_and_phi_m_together_is_an_error(tmp_path, capsys):
    rc = cli.main(["doping", "--gate", "TiN", "--phi-m", "4.2", "--no-plot", "--out", str(tmp_path / "d")])
    assert rc == 2 and "not both" in capsys.readouterr().err


def test_gate_stack_is_described(tmp_path, capsys):
    assert cli.main(["doping", "--gate", "TiN", "--qf", "5e10", "--dit", "1e11", "--no-plot",
                     "--out", str(tmp_path / "d")]) == 0
    out = capsys.readouterr().out
    assert "phi_m = 4.65 eV" in out and "Q_f = 5e+10" in out and "D_it = 1e+11" in out
