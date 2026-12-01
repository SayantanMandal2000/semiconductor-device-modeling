import numpy as np
import pytest

from pmmd import mos
from pmmd.constants import EPS_SI
from pmmd.scaling import natural_length
from pmmd.solvers import DG2D, Poisson1D


def test_poisson1d_second_order_convergence():
    errs, hs = [], []
    exact = abs(mos.qs_exact(0.5, 1e17)) / EPS_SI
    for n in (100, 200, 400, 800):
        p = Poisson1D(1e17, n_points=n)
        p.solve(0.5)
        errs.append(abs(p.surface_field() - exact) / exact)
        hs.append(p.h)
    slope = np.polyfit(np.log(hs), np.log(errs), 1)[0]
    assert slope == pytest.approx(2.0, abs=0.15)


@pytest.mark.slow
def test_dg2d_decay_length_matches_frank_taur():
    d = DG2D(160e-7)
    assert d.decay_length() == pytest.approx(natural_length("frank_taur", 9e-7, 1.5e-7), rel=0.01)


@pytest.mark.slow
def test_dg2d_ss_dibl_book_values():
    ss, dibl = DG2D(20e-7).ss_dibl()
    assert ss * 1e3 == pytest.approx(89.3, abs=0.5)
    assert dibl * 1e3 == pytest.approx(196, abs=2)
