import numpy as np
import pytest

from pmmd import junctions as j
from pmmd import transport as t
from pmmd.constants import phi_t


def test_einstein_relation():
    assert t.einstein_D(1000.0) == pytest.approx(1000 * phi_t())


def test_decay_length_limits():
    Ln = 16e-4
    assert t.decay_length_with_field(0.0, Ln) == pytest.approx(Ln)
    F = 1e4
    assert t.decay_length_with_field(F, 1.0) == pytest.approx(phi_t() / F, rel=1e-6)


def test_graded_junction_self_consistent():
    pbi, W, Fm = j.graded_junction(1e22)
    from pmmd.constants import EPS_SI, Q
    assert pbi == pytest.approx(Q * 1e22 * W**3 / (12 * EPS_SI), rel=1e-9)
    assert Fm == pytest.approx(Q * 1e22 * W**2 / (8 * EPS_SI))


def test_wkb_rectangular_barrier_exponent():
    from pmmd.constants import HBAR, M0, Q
    a, U0, E, m = 1e-9, 1.0, 0.5, 0.26
    T = j.wkb_transmission(lambda x: U0, E, 0.0, a, m)
    kappa = np.sqrt(2 * m * M0 * (U0 - E) * Q) / HBAR
    assert T == pytest.approx(np.exp(-2 * kappa * a), rel=1e-9)
