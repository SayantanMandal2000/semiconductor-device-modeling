"""Physical constants and unit conventions.

Units: lengths in cm, energies in eV, potentials in V, temperature in K.
Values are CODATA 2018 (q, k, h exact in SI since 2019).

The examination papers print rounded constants; ``EXAM_2020``, ``EXAM_2021`` and
``EXAM_2022`` reproduce them so exam answers can be checked with the numbers the
examiner used (book, Part V).
"""
from __future__ import annotations

Q = 1.602176634e-19          # elementary charge, C
KB = 1.380649e-23            # Boltzmann constant, J/K
KB_EV = 8.617333262e-5       # Boltzmann constant, eV/K
H = 6.62607015e-34           # Planck constant, J s
HBAR = 1.054571817e-34       # reduced Planck constant, J s
M0 = 9.1093837015e-31        # free-electron mass, kg
EPS0 = 8.8541878128e-14      # vacuum permittivity, F/cm
C_LIGHT = 2.99792458e8       # speed of light, m/s

EPS_SI = 11.7 * EPS0         # silicon
EPS_OX = 3.9 * EPS0          # SiO2
EPS_HFO2 = 22.0 * EPS0       # HfO2

NI_SI_300 = 1.0e10           # Si intrinsic density at 300 K used in Parts I-IV, cm^-3
EG_SI_300 = 1.12             # Si band gap at 300 K, eV
CHI_SI = 4.05                # Si electron affinity, eV


def phi_t(T: float = 300.0) -> float:
    """Thermal voltage kT/q in volts (25.85 mV at 300 K)."""
    return KB * T / Q


EXAM_2020 = dict(q=1.6e-19, k=1.38e-23, eps0=8.85e-14, phi_t=0.026, ni=1.4e10,
                 h=6.6e-34, m0=9.1e-31)
EXAM_2021 = dict(EXAM_2020, ni=1.45e10)
EXAM_2022 = dict(EXAM_2020, phi_t=0.0259, ni=1.0e10)
