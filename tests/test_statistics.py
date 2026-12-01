import numpy as np
import pytest

from pmmd import statistics as st
from pmmd.constants import phi_t


def test_fd_integral_boltzmann_limit():
    assert st.fd_integral(0.5, -10) == pytest.approx(np.exp(-10), rel=2e-5)


def test_fd_integral_degenerate_limit():
    eta = 40.0
    assert st.fd_integral(0.5, eta) == pytest.approx(4 / (3 * np.sqrt(np.pi)) * eta**1.5, rel=2e-3)


def test_mean_kinetic_energy_limits():
    kT = phi_t()
    assert st.mean_kinetic_energy(-10) == pytest.approx(1.5 * kT, rel=1e-4)
    sommerfeld = 0.6 * 40 * (1 + 5 * np.pi**2 / (12 * 40**2))
    assert st.mean_kinetic_energy(40) / kT == pytest.approx(sommerfeld, rel=2e-3)


def test_fermi_dirac_symmetry():
    d = np.linspace(-0.3, 0.3, 11)
    for T in (10, 300, 1000):
        assert np.allclose(st.fermi_dirac(d, 0, T) + st.fermi_dirac(-d, 0, T), 1.0)


def test_joyce_dixon_inverts_fd_integral():
    for r in (0.01, 0.5, 1.0, 2.0):   # JD is accurate to a few % for r <~ 5
        assert st.fd_integral(0.5, st.joyce_dixon(r)) == pytest.approx(r, rel=0.03)


def test_infinite_well_exam_value():
    # 2021 mid-sem Q9(a): 1 A cubic dot, ground state 3 h^2/(8 m L^2) = 112 eV (exam constants)
    E111 = 3 * 6.6e-34**2 / (8 * 9.1e-31 * 1e-20) / 1.6e-19
    assert E111 == pytest.approx(112.19, rel=1e-3)
    lam_nm = 6.6e-34 * 3e8 / (E111 * 1.6e-19) * 1e9
    assert lam_nm == pytest.approx(11.0, rel=0.01)     # official 110 nm is a typo carry-over
