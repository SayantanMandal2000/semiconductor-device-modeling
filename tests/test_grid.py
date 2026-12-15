"""Grid: doping-aware refinement for the extra profiles and the graded grid of long channels."""
from __future__ import annotations

import numpy as np
import pytest

import pmmd.solvers.poisson2d_bulk as pb
from pmmd.doping import parse, sum_species
from pmmd.solvers import DD2D
from pmmd.solvers.poisson2d_bulk import MOS2D

NM = 1e-7


def _cells(v):
    h = np.diff(v)
    c = np.zeros(len(v))
    c[:-1] += h / 2
    c[1:] += h / 2
    return c


def _dose_error(spec, refine=True):
    """Relative error of the extra profile's dose as the solver stores it (finite-volume cells)."""
    p = parse(spec)
    m = MOS2D(L=100 * NM, hc=2 * NM, doping=[p], refine=refine)
    bnd, bna = sum_species(m.doping[:2], m.X, m.Y)
    extra = (m.nd + m.na - bnd - bna)[:, m.j0:]
    fv = np.sum(extra * _cells(m.x)[:, None] * _cells(m.y[m.j0:])[None, :])
    Xf, Yf = np.meshgrid(np.linspace(0, m.x[-1], 4001), np.linspace(0, m.y[-1], 6001), indexing="ij")
    nd, na = sum_species([p.bind(m.xs, m.xd) if hasattr(p, "bind") else p], Xf, Yf)
    true = np.trapezoid(np.trapezoid(nd + na, Yf[0], axis=1), Xf[:, 0])
    return fv / true - 1, m


def test_default_device_grid_unchanged():
    """Without extra profiles the grid is the fixed one (no refinement, no lines added)."""
    m = MOS2D(L=100 * NM, hc=2 * NM)
    assert (m.nx, m.ny, m.grid_added) == (91, 73, 0)


@pytest.mark.parametrize("spec, old_bad", [
    ("box:p:5e18:-inf,inf,60nm,62nm", True),         # 2 nm sharp layer: missed by the 4 nm grid
    ("gauss:p:1e12:50nm:0.3nm", True),               # very narrow implant
    ("uniform:p:2e18:box:60nm,80nm,40nm,44nm", True),
    ("gauss:p:3e11:50nm:1.5nm", True),
    ("uniform:p:3e18:layer:30nm-60nm", False),
    ("uniform:p:2.7e18:layer:25nm-120nm", False),
    ("gauss:p:9e12:45nm:10nm", False),
    ("implant:B:10keV:4e12:tilt=30:window=xs-20nm,xs", False),
    ("implant:B:15keV:9e12:gamma=-0.5", False),
])
def test_refined_grid_keeps_the_dose(spec, old_bad, check):
    err, m = _dose_error(spec)
    check(f"dose error on the refined grid: {spec}", err * 100, 0, abs=2.5, unit="%")
    hy = np.diff(m.y[m.j0:])
    assert hy.min() >= 0.25 * NM - 1e-15
    assert not m.grid_unresolved
    if old_bad:
        assert abs(_dose_error(spec, refine=False)[0]) > 0.08      # the old grid was clearly wrong


def test_steps_are_cell_averaged():
    """A step profile is averaged over each node's cell: its dose is exact even on a coarse grid,
    and no cell is smaller than 0.25 nm or more than 4.5 times its neighbour."""
    from pmmd.solvers.poisson2d_bulk import MAX_RATIO, cell_averaged_species
    p = parse("box:p:5e18:-inf,inf,61nm,63nm")
    x = np.linspace(0, 100 * NM, 11)
    y = np.array([0, 20, 40, 58, 62, 66, 80]) * NM                  # step faces fall inside cells
    nd, na = cell_averaged_species([p], x, y)
    assert np.sum(na[5] * _cells(y)) == pytest.approx(5e18 * 2 * NM, rel=1e-12)
    m = MOS2D(L=100 * NM, hc=2 * NM, doping=[parse("box:p:5e18:-inf,inf,60nm,62nm")])
    for v in (m.x, m.y[m.j0:]):
        h = np.diff(v)
        assert h.min() >= 0.25 * NM - 1e-15 and max((h[1:] / h[:-1]).max(), (h[:-1] / h[1:]).max()) <= MAX_RATIO + 1e-9


def test_refinement_ignores_the_source_drain():
    """A uniform-in-x surface layer must not refine the S/D edges (baseline and type meshed alike in x)."""
    base = MOS2D(L=100 * NM, hc=2 * NM)
    m = MOS2D(L=100 * NM, hc=2 * NM, doping=[parse("gauss:p:7.5e11:10nm:4nm")])
    assert np.array_equal(base.x, m.x)


def test_unresolvable_profile_is_reported():
    m = MOS2D(L=100 * NM, hc=2 * NM, doping=[parse("gauss:p:1e12:50nm:0.05nm")])
    assert m.grid_unresolved and m.grid_unresolved[0][0] == "y"


def test_no_refine_keeps_the_fixed_grid():
    m = MOS2D(L=100 * NM, hc=2 * NM, doping=[parse("box:p:5e18:-inf,inf,60nm,62nm")], refine=False)
    assert (m.nx, m.ny, m.grid_added) == (91, 73, 0)


def test_long_channel_grid_is_graded():
    short = MOS2D(L=400 * NM, hc=2 * NM)
    long_ = MOS2D(L=1000 * NM, hc=2 * NM)
    assert short.nx == 241                                    # 400 nm and shorter: unchanged
    h = np.diff(long_.x)
    assert long_.nx < 200 and h.max() == pytest.approx(10 * NM, rel=0.05)
    assert np.all(h[1:] / h[:-1] < 1.31 + 1e-9)              # smooth growth
    near = (long_.x > long_.xs - 10 * NM) & (long_.x < long_.xs + 60 * NM)
    assert np.allclose(np.diff(long_.x[near]), 2 * NM)       # fine near the junctions


@pytest.mark.slow
@pytest.mark.parametrize("spec", ["uniform:p:3e18:layer:30nm-60nm", "box:p:5e18:-inf,inf,30nm,32nm",
                                  "gauss:p:1e12:40nm:0.3nm"])
def test_refined_grids_converge(spec):
    """Refined grids (steps, very narrow implants) converge at every bias without splitting."""
    d = DD2D(L=60 * NM, hc=2 * NM, vsat=1e7, doping=[parse(spec)])
    for vg in np.arange(-0.3, 1.01, 0.1):
        d.solve_dd(round(float(vg), 3), 0.05)
        assert d.converged
    for vd in np.arange(0.1, 1.01, 0.1):
        d.solve_dd(1.0, round(float(vd), 3))
        assert d.converged
    assert d.splits == 0


@pytest.mark.slow
def test_long_channel_graded_grid_accuracy(monkeypatch, check):
    """L = 1 um: the graded grid changes I_D by < 0.1 % and runs about 3x faster."""
    def run(limit):
        monkeypatch.setattr(pb, "LONG_CHANNEL", limit)
        d = DD2D(L=1000 * NM, hc=2 * NM, vsat=1e7)
        out = []
        for vg, vd in ((0.3, 0.05), (1.0, 0.05), (1.0, 1.0)):
            d.solve_dd(vg, vd)
            out.append(d.drain_current())
        return np.array(out), d.nx
    old, nx_old = run(1.0)
    new, nx_new = run(400e-7)
    assert nx_new < nx_old / 2.5
    check("largest I_D change from the graded grid", np.max(np.abs(new / old - 1)) * 100, 0, abs=0.1, unit="%")
