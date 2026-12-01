import numpy as np
import pytest

from pmmd import mos
from pmmd.constants import EPS_SI
from pmmd.solvers import Poisson1D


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
