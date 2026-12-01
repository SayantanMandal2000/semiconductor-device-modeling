"""Numerical device solvers (finite-volume / finite-difference Poisson).

- :class:`Poisson1D` - nonlinear 1D MOS Poisson equation (damped Newton)
- :class:`MOS2D`     - 2D nonlinear Poisson for a bulk n-MOSFET (short-channel effects)
- :class:`DG2D`      - 2D subthreshold Poisson for a symmetric double gate / FinFET

Book: Appendix G (numerical methods).
"""
from .poisson1d import Poisson1D  # noqa: F401
from .poisson2d_bulk import MOS2D  # noqa: F401
from .poisson2d_dg import DG2D  # noqa: F401
