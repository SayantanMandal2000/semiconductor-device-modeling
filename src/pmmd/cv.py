"""C-V of the MOS gate: a 1D MOS-capacitor solver, standard extraction, and calibration to data.

Structure: the vertical cut of the device at the channel centre (gate stack -> silicon -> body
contact), with the same doping (implants, anneals, SIMS files), work function, fixed charge Q_f,
interface traps D_it and temperature as the 2D simulator. The silicon is solved in 1D in
equilibrium (body grounded, no current) with Boltzmann statistics:

    d/dy (eps_Si dpsi/dy) = -q (p - n + N_D - N_A),   n = n_i e^(psi/V_T),  p = n_i e^(-psi/V_T)
    surface:  -eps_Si psi'(0) = C_ox (psi_G - psi_s) + q Q_f - q D_it psi_s     (D_it neutral at midgap)
    gate:     psi_G = V_G - (phi_m - chi - E_g/2);   body: psi = V_T asinh(N/2 n_i) (neutral)

Capacitance C = dQ_G/dV_G from the linearized equations at each bias (exact small signal, no
finite differences):
    quasi-static (QS, "low frequency"): every charge follows: majority, minority and traps
    high frequency (HF):  the minority carriers and the traps are frozen, the majority carriers
                          and the depletion edge follow (the 100 kHz - 1 MHz measurement)

Extraction (industry-standard, applied to simulated and to measured curves alike):
    CET = eps_SiO2 / C_max            capacitance-equivalent thickness (accumulation)
    N(W) from Mott-Schottky           N = 2 / (q eps_Si |d(1/C_HF^2)/dV|),  W = eps_Si (1/C - 1/C_ox)
    V_FB  flat-band capacitance       C_FB = (1/C_ox + L_D / eps_Si)^-1, L_D = sqrt(eps_Si V_T / q N)
                                      (a poly gate adds its own L_D in series)
    Q_f = C_ox (phi_ms - V_FB) / q
    V_t = V_FB + 2 phi_F + sqrt(4 q eps_Si N phi_F) / C_ox            (p body; signs flip for n)
    D_it, high-low method:  q D_it = [1/C_QS - 1/C_ox]^-1 - [1/C_HF - 1/C_ox]^-1
                            psi_s(V) by the Berglund integral  int (1 - C_QS / C_ox) dV

Calibration: least-squares fit of EOT, phi_m, Q_f, a doping scale and D_it to a measured curve.

Options: poly-gate depletion (poly_n) and quantum confinement (quantum=True, density gradient
with carrier penetration into the oxide; checked against Schroedinger-Poisson).

Not included: gate leakage, deep depletion, Fermi-Dirac statistics.
"""
from __future__ import annotations

from dataclasses import dataclass, field, replace

import numpy as np

from .constants import CHI_SI, EPS0, EPS_SI, Q

K_SIO2 = 3.9
FF_PER_UM2 = 1e-7            # 1 fF/um^2 = 1e-7 F/cm^2

# density gradient: hbar^2 / (2 m0 q) in V cm^2, masses normal to the (100) surface, and the decay
# length of the carriers into SiO2 (mass 0.4 m0; barriers 3.1 eV electrons, 4.5 eV holes). The two
# masses are set once against self-consistent Schroedinger-Poisson (all valleys / hole bands)
HB2_2M0 = 0.0380998e-14
DG_MN, DG_MP = 0.70, 0.25
M_OX, PHI_BN, PHI_BP = 0.4, 3.1, 4.5


@dataclass
class MOSCap:
    """1D MOS capacitor. y (cm, from the silicon surface down), net = N_D - N_A (cm^-3) on y;
    cox F/cm^2, phi_m eV, qf cm^-2, dit cm^-2 eV^-1, vt V, ni cm^-3, eg eV.

    Gate: a metal contact (poly_n = 0, the default) or a poly-silicon gate of doping poly_n
    (cm^-3) and type poly_type ("n" for n+ poly, "p" for p+ poly), t_poly thick, solved with the
    same Poisson equation, so that it depletes in inversion (poly depletion). phi_m is the work
    function of the neutral gate in both cases (n+ poly 4.05, p+ poly 5.17 eV): poly depletion
    changes C, not the flat band.

    quantum: density-gradient correction of electrons and holes in the silicon (off: classical),
    with the masses dg_mn, dg_mp (units of m0) normal to the oxide."""
    y: np.ndarray
    net: np.ndarray
    cox: float
    phi_m: float
    qf: float = 0.0
    dit: float = 0.0
    vt: float = 0.025852
    ni: float = 1e10
    eg: float = 1.12
    eot: float = field(default=None)
    poly_n: float = 0.0
    poly_type: str = "n"
    t_poly: float = 20e-7
    quantum: bool = False
    dg_mn: float = DG_MN
    dg_mp: float = DG_MP

    def __post_init__(self):
        self.y, self.net = np.asarray(self.y, float), np.asarray(self.net, float)
        if self.eot is None:
            self.eot = K_SIO2 * EPS0 / self.cox
        if not self.cox > 0 or not self.dit >= 0:
            raise ValueError("C_ox must be > 0 and D_it >= 0")
        if self.poly_n and not self.poly_n >= 1e17:
            raise ValueError(f"poly-gate doping must be >= 1e17 cm^-3 (degenerate poly ~1e20), got {self.poly_n:g}")
        if self.poly_type not in ("n", "p"):
            raise ValueError("poly_type must be 'n' or 'p'")
        nb = self.net[-1]
        if abs(nb) < 10 * self.ni:
            raise ValueError(f"the body doping at the bottom of the cut ({nb:.3g} cm^-3) is too low for a C-V")
        self.p_body = nb < 0                                   # p-type body: holes are the majority
        self.psi_b = self.vt * np.arcsinh(nb / (2 * self.ni))
        self.phi_gate = self.phi_m - CHI_SI - self.eg / 2      # psi_G = V_G - phi_gate
        # nodes from the gate contact down: [gate contact, poly nodes..., silicon nodes...]
        hs = np.diff(self.y)
        if self.poly_n:
            d = _grid(self.t_poly)                             # distance from the poly/oxide interface
            ypoly = -d[::-1]                                   # gate contact at -t_poly .. interface at 0
            hp = np.diff(ypoly)
            npoly = len(ypoly)
        else:
            hp, npoly = np.array([]), 1                        # a metal gate: one contact node
        self.s = npoly                                         # index of the silicon surface node
        self.n_nodes = npoly + len(self.y)
        g = np.concatenate([EPS_SI / hp, [self.cox], EPS_SI / hs])     # link conductance i -- i+1
        self.g = g
        dv = np.zeros(self.n_nodes)
        if self.poly_n:
            dv[1:npoly - 1] = (hp[:-1] + hp[1:]) / 2
            dv[npoly - 1] = hp[-1] / 2                         # poly half cell at the oxide
        dv[self.s] = hs[0] / 2
        dv[self.s + 1:-1] = (hs[:-1] + hs[1:]) / 2
        self.dv = dv
        self.is_poly = np.zeros(self.n_nodes, bool)
        self.is_poly[1:npoly] = bool(self.poly_n)

    @classmethod
    def from_device(cls, m, depth: float | None = None, poly_n: float = 0.0, poly_type: str = "n",
                    quantum: bool = False) -> MOSCap:
        """The vertical cut at the channel centre of a MOS2D device (real, not mirrored, values),
        extended with the bottom doping down to ``depth`` (default: 4 maximum depletion widths)."""
        i = int(np.argmin(np.abs(m.x - 0.5 * (m.xs + m.xd))))
        j0 = m.j0
        y0 = m.y[j0:] - m.y[j0]
        net = m.net[i, j0:] * (-1.0 if getattr(m, "polarity", "n") == "p" else 1.0)
        return cls.from_profile(y0, net, cox=m.cox, phi_m=m.phi_m_real, qf=m.qf_real, dit=m.dit,
                                vt=m.vt, ni=m.ni, eg=m.eg, eot=m.eot, depth=depth,
                                poly_n=poly_n, poly_type=poly_type, quantum=quantum)

    @classmethod
    def from_profile(cls, y0, net0, cox, phi_m, qf=0.0, dit=0.0, vt=0.025852, ni=1e10, eg=1.12,
                     eot=None, depth=None, poly_n=0.0, poly_type="n", quantum=False) -> MOSCap:
        y0, net0 = np.asarray(y0, float), np.asarray(net0, float)
        nb = abs(net0[-1])
        wmax = np.sqrt(4 * EPS_SI * vt * np.log(max(nb, 10 * ni) / ni) / (Q * max(nb, 10 * ni)))
        depth = max(y0[-1], 4 * wmax, 30e-7) if depth is None else depth
        y = _grid(depth)
        net = np.interp(y, y0, net0, right=net0[-1])
        return cls(y, net, cox, phi_m, qf, dit, vt, ni, eg, eot, poly_n=poly_n, poly_type=poly_type,
                   quantum=quantum)

    # ---------------------------------------------------------------- equilibrium solution
    def _carriers(self, psi):
        """Silicon (body) electrons and holes at the potentials psi."""
        u = np.clip(psi / self.vt, -80, 80)
        return self.ni * np.exp(u), self.ni * np.exp(-u)           # n, p

    def _charge(self, psi, vg, carriers: bool = True):
        """rho (cm^-3), its QS derivative and its HF (majority only) derivative at every node.
        carriers=False: only the doping in the silicon (the quantum system adds its own n, p)."""
        n, p = np.zeros(self.n_nodes), np.zeros(self.n_nodes)
        sl = slice(self.s, None)
        if carriers:
            n[sl], p[sl] = self._carriers(psi[sl])
        rho = np.zeros(self.n_nodes)
        rho[sl] = p[sl] - n[sl] + self.net
        hf = np.zeros(self.n_nodes)
        hf[sl] = -(p[sl] if self.p_body else n[sl]) / self.vt
        if self.poly_n:                       # poly: neutral at the gate contact potential
            k = self.is_poly
            u = np.clip((psi[k] - (vg - self.phi_gate)) / self.vt, -80, 80)
            maj, mino = self.poly_n * np.exp(u if self.poly_type == "n" else -u), \
                self.ni ** 2 / self.poly_n * np.exp(-u if self.poly_type == "n" else u)
            if self.poly_type == "n":
                n[k], p[k] = maj, mino
                rho[k] = p[k] - n[k] + self.poly_n
                hf[k] = -n[k] / self.vt
            else:
                p[k], n[k] = maj, mino
                rho[k] = p[k] - n[k] - self.poly_n
                hf[k] = -p[k] / self.vt
        qs = -(p + n) / self.vt
        return rho, qs, hf, n, p

    def _system(self, psi, vg, frozen: bool = False, carriers: bool = True):
        """Residual F and the bands of the Jacobian (solve_banded layout) on every node; the gate
        contact (node 0) and the body contact (last node) are Dirichlet rows."""
        rho, qs, hf, _, _ = self._charge(psi, vg, carriers)
        drho = hf if frozen else qs
        g, dv, s = self.g, self.dv, self.s
        F = np.zeros(self.n_nodes)
        F[1:-1] = (g[:-1] * (psi[1:-1] - psi[:-2]) + g[1:] * (psi[1:-1] - psi[2:]) - Q * rho[1:-1] * dv[1:-1])
        F[s] -= Q * (self.qf - self.dit * psi[s])
        F[0] = psi[0] - (vg - self.phi_gate)
        F[-1] = psi[-1] - self.psi_b
        main = np.ones(self.n_nodes)
        main[1:-1] = g[:-1] + g[1:] - Q * dv[1:-1] * drho[1:-1]
        main[s] += 0.0 if frozen else Q * self.dit
        ab = np.zeros((3, self.n_nodes))
        ab[1] = main
        ab[0, 2:] = -g[1:]                    # dF_i/dpsi_{i+1}, rows 1..N-2
        ab[2, :-2] = -g[:-1]                  # dF_i/dpsi_{i-1}, rows 1..N-2
        return F, ab, drho

    # ---------------------------------------------------------------- density gradient (quantum)
    # State: 3 x n_nodes array [psi, w_n, w_p] with n = n_i e^(w_n/V_T), p = n_i e^(w_p/V_T).
    #   electrons:  psi - w_n + b_n (sqrt n)'' / sqrt n = 0,   b = hbar^2 / (2 m q)
    #   holes:     -psi - w_p + b_p (sqrt p)'' / sqrt p = 0
    #   at the oxide  (sqrt n)' = sqrt n / lam,  lam = x_p m_ox / m,  x_p = hbar / sqrt(2 m_ox Phi_B)
    # Classical limit b -> 0: w_n = psi, w_p = -psi. The poly gate stays classical.
    def _dg(self, mass, barrier):
        lam = np.sqrt(HB2_2M0 / (M_OX * barrier)) * M_OX / mass
        return HB2_2M0 / mass, lam

    def _system_q(self, X, vg, frozen: bool = False):
        """Residual (n_nodes x 3) and the Jacobian bands (solve_banded (3, 3)) of the coupled
        Poisson + density-gradient equations, unknowns ordered node by node."""
        psi, N, s, vt = X[0], self.n_nodes, self.s, self.vt
        F = np.zeros((N, 3))
        ab = np.zeros((7, 3 * N))                          # ab[3 + row - col, col]
        F[:, 0], tri, drho = self._system(psi, vg, frozen=frozen, carriers=False)
        # Poisson: the silicon carriers come from w_n, w_p instead of psi
        sl = np.arange(s, N - 1)
        n, p = self.ni * np.exp(np.clip(X[1:, sl] / vt, -90, 90))
        qdv = Q * self.dv[sl]
        F[sl, 0] -= qdv * (p - n)
        ab[3, 0::3] = tri[1]
        ab[0, 3::3] = tri[0, 1:]
        ab[6, :-3:3] = tri[2, :-1]
        ab[2, 3 * sl + 1] = qdv * n / vt                   # dF_psi / dw_n
        ab[1, 3 * sl + 2] = -qdv * p / vt                  # dF_psi / dw_p
        h = np.diff(self.y)
        for c, sg, mass, bar in ((1, 1.0, self.dg_mn, PHI_BN), (2, -1.0, self.dg_mp, PHI_BP)):
            w = X[c]
            ab[3, c::3] = 1.0                              # gate, poly and body contact rows
            F[-1, c] = w[-1] - sg * self.psi_b
            if frozen and (c == 1) == self.p_body:
                continue                                   # HF: the minority carriers do not move
            b, lam = self._dg(mass, bar)
            dv = self.dv[sl]
            r = np.exp(np.clip((w[sl + 1] - w[sl]) / (2 * vt), -60, 60)) / h      # S_{i+1} / S_i
            lft = np.zeros(len(sl))
            lft[1:] = np.exp(np.clip((w[sl[1:] - 1] - w[sl[1:]]) / (2 * vt), -60, 60)) / h[:-1]
            const = np.zeros(len(sl))
            const[0] = 1.0 / h[0] + 1.0 / lam
            const[1:] = 1.0 / h[1:] + 1.0 / h[:-1]
            k = b / dv
            F[sl, c] = w[sl] - sg * psi[sl] - k * (r + lft - const)
            ab[3, 3 * sl + c] = 1.0 + k * (r + lft) / (2 * vt)
            ab[3 + c, 3 * sl] = -sg                                            # d / dpsi
            ab[0, 3 * (sl + 1) + c] = -k * r / (2 * vt)                        # d / dw_{i+1}
            ab[6, 3 * (sl[1:] - 1) + c] = -k[1:] * lft[1:] / (2 * vt)          # d / dw_{i-1}
        return F, ab, drho

    def _newton_q(self, vg, X, tol: float = 1e-10, max_iter: int = 60):
        """Damped Newton from the state X; None if it does not converge."""
        from scipy.linalg import LinAlgError, solve_banded
        X = np.array(X, float)
        X[0, 0] = vg - self.phi_gate
        X[:, -1] = self.psi_b, self.psi_b, -self.psi_b
        X[1:, :self.s] = 0.0
        for _ in range(max_iter):
            F, ab, _ = self._system_q(X, vg)
            try:
                d = -solve_banded((3, 3), ab, F.ravel()).reshape(-1, 3).T
            except (LinAlgError, ValueError):
                return None
            big = np.max(np.abs(d))
            if not big < 1e3:
                return None
            X += d * min(1.0, 0.25 / big) if big > 0 else 0.0
            if big < tol:
                return X
        return None

    def _solve_q(self, vg, X=None) -> np.ndarray:
        """Newton from X (a state at a nearby bias); without X, or if that fails, V_G is ramped
        from flat band with steps that halve on failure."""
        if X is not None:
            out = self._newton_q(vg, X)
            if out is not None:
                return out
        v = self.v_fb()
        psi = replace(self, quantum=False).solve(v)
        X = self._newton_q(v, np.array([psi, psi, -psi]))
        step = 0.4
        while X is not None and abs(vg - v) > 0:
            new = v + np.clip(vg - v, -step, step)
            start = X.copy()
            start[0, :self.s] += new - v
            out = self._newton_q(new, start)
            if out is not None:
                X, v = out, new
                step = min(0.4, 1.5 * step)
            elif step > 1e-3:
                step /= 2
            else:
                X = None
        if X is None:
            raise RuntimeError(f"C-V: Poisson + density gradient did not converge at V_G = {vg:g} V")
        return X

    def densities(self, sol) -> tuple[np.ndarray, np.ndarray]:
        """n, p (cm^-3) on self.y of a solution of solve()."""
        if self.quantum:
            return tuple(self.ni * np.exp(np.clip(sol[1:, self.s:] / self.vt, -90, 90)))
        return self._carriers(sol[self.s:])

    def n_inv(self, sol) -> float:
        """Inversion sheet density (cm^-2): the minority carriers in the silicon."""
        n, p = self.densities(sol)
        return float(np.sum((n if self.p_body else p) * self.dv[self.s:]))

    def centroid(self, sol) -> float:
        """Mean depth of the inversion charge below the oxide (cm)."""
        n, p = self.densities(sol)
        c = (n if self.p_body else p) * self.dv[self.s:]
        return float(np.sum(c * self.y) / np.sum(c))

    def v_t(self) -> float:
        """Threshold: V_G at which the inversion charge equals the classical one at psi_s = 2 phi_F
        (so exactly psi_s = 2 phi_F without the quantum correction, metal or poly gate)."""
        from scipy.optimize import brentq
        cl = replace(self, quantum=False)
        s, sg = self.s, 1.0 if self.p_body else -1.0
        v0 = self.v_fb()
        hi = v0 + sg * 0.5
        while sg * (cl.solve(hi)[s] + self.psi_b) < 0:
            hi += sg * 0.5
        vc = brentq(lambda v: cl.solve(v)[s] + self.psi_b, *sorted((v0, hi)), xtol=1e-7)
        if not self.quantum:
            return vc
        target = np.log(cl.n_inv(cl.solve(vc)))
        f = lambda v: np.log(self.n_inv(self.solve(v))) - target      # noqa: E731
        return brentq(f, *sorted((vc - sg * 0.1, vc + sg * 0.8)), xtol=1e-6)

    def qm_terms(self) -> tuple[float, float]:
        """(1/C_HF quantum - classical at flat band, V_t quantum - classical) for extract();
        (0, 0) for a classical device."""
        if not self.quantum:
            return 0.0, 0.0
        cl, v = replace(self, quantum=False), self.v_fb()
        return 1 / self.c_at(v)[1] - 1 / cl.c_at(v)[1], self.v_t() - cl.v_t()

    def _guess(self, vg):
        psi = np.full(self.n_nodes, self.psi_b)
        psi[:self.s] = vg - self.phi_gate
        return psi

    def solve(self, vg: float, psi=None, tol: float = 1e-11, max_iter: int = 200) -> np.ndarray:
        """Potentials at every node (gate contact, poly, silicon); psi[self.s] is the surface.
        With quantum: the 3 x n_nodes state [psi, w_n, w_p] (see _system_q)."""
        from scipy.linalg import solve_banded
        if self.quantum:
            return self._solve_q(vg, psi)
        psi = self._guess(vg) if psi is None else np.array(psi, float)
        psi[0], psi[-1] = vg - self.phi_gate, self.psi_b          # the two contacts, exactly
        for _ in range(max_iter):
            F, ab, _ = self._system(psi, vg)
            d = -solve_banded((1, 1), ab, F)
            big = np.max(np.abs(d[1:-1])) if self.n_nodes > 2 else 0.0
            if big > 0.25:
                d *= 0.25 / big
            psi += d
            if big < tol:
                return psi
        raise RuntimeError(f"C-V: Poisson did not converge at V_G = {vg:g} V")

    def capacitance(self, psi, vg: float) -> tuple[float, float]:
        """(C_QS, C_HF) in F/cm^2 at the solution psi: J dpsi = -dF/dV_G dV_G (the gate contact
        moves with V_G and the poly carriers with it), C = C_ox (dpsi_gate-side - dpsi_s)."""
        from scipy.linalg import solve_banded
        out = []
        s = self.s
        for frozen in (False, True):
            _, ab, drho = (self._system_q if self.quantum else self._system)(psi, vg, frozen=frozen)
            dfdv = np.zeros(self.n_nodes)
            dfdv[0] = -1.0
            if self.poly_n:
                k = self.is_poly
                dfdv[k] = Q * self.dv[k] * drho[k]
            if self.quantum:
                rhs = np.zeros(3 * self.n_nodes)
                rhs[0::3] = -dfdv
                x = solve_banded((3, 3), ab, rhs)[0::3]
            else:
                x = solve_banded((1, 1), ab, -dfdv)
            out.append(self.cox * (x[s - 1] - x[s]))
        return out[0], out[1]

    def sweep(self, vg) -> dict:
        """C-V along vg (any order; solved from the flat-band end outwards for robustness)."""
        vg = np.asarray(vg, float)
        order = np.argsort(np.abs(vg - self.v_fb()))
        res = {k: np.empty(len(vg)) for k in ("c_qs", "c_hf", "psi_s", "q_g", "n_s", "p_s", "v_poly")}
        sol: dict[int, np.ndarray] = {}
        s = self.s
        for k in order:
            # start from the solved bias nearest to this one
            near = min(sol, key=lambda j: abs(vg[j] - vg[k])) if sol else None
            start = None
            if near is not None:                  # the gate side moves with V_G
                start = sol[near].copy()
                (start[0] if self.quantum else start)[:s] += vg[k] - vg[near]
            psi = self.solve(vg[k], start)
            sol[k] = psi
            res["c_qs"][k], res["c_hf"][k] = self.capacitance(psi, vg[k])
            n, p = self.densities(psi)
            if self.quantum:
                psi = psi[0]
            res["psi_s"][k], res["n_s"][k], res["p_s"][k] = psi[s], n[0], p[0]
            res["q_g"][k] = self.cox * (psi[s - 1] - psi[s])
            res["v_poly"][k] = (vg[k] - self.phi_gate) - psi[s - 1]       # voltage lost in the poly
        res["vg"] = vg
        return res

    # ---------------------------------------------------------------- exact reference values
    def v_fb(self) -> float:
        """Flat band (psi_s = psi_b): V_G = phi_gate + psi_b - q (Q_f - D_it psi_b) / C_ox."""
        return self.phi_gate + self.psi_b - Q * (self.qf - self.dit * self.psi_b) / self.cox

    @property
    def n_body(self) -> float:
        return abs(self.net[-1])

    def phi_f(self) -> float:
        return self.vt * np.log(self.n_body / self.ni)

    def phi_ms(self) -> float:
        """phi_m - phi_s (V), phi_s the silicon work function of the body."""
        phis = CHI_SI + self.eg / 2 + (self.phi_f() if self.p_body else -self.phi_f())
        return self.phi_m - phis

    CET_OVERDRIVE = 2.0          # V into accumulation past flat band, where CET is read

    def cet(self) -> float:
        """Capacitance-equivalent thickness eps_SiO2 / C at V_FB -/+ 2 V (accumulation), so that it
        does not depend on the V_G range of a sweep (cm)."""
        vg = self.v_fb() + (-1.0 if self.p_body else 1.0) * self.CET_OVERDRIVE
        psi = None
        for v in np.linspace(self.v_fb(), vg, 9):       # a short ramp from flat band for the solver
            psi = self.solve(v, psi)
        return K_SIO2 * EPS0 / self.capacitance(psi, vg)[0]

    def c_at(self, vg: float) -> tuple[float, float]:
        """(C_QS, C_HF) at one V_G, ramped from flat band for the solver."""
        psi = None
        for v in np.linspace(self.v_fb(), vg, 9):
            psi = self.solve(v, psi)
        return self.capacitance(psi, vg)

    def tinv(self, vt: float, overdrive: float = 1.0) -> float:
        """Inversion CET (T_inv) eps_SiO2 / C_QS at V_t +/- 1 V (inversion), cm: what industry quotes
        for the gate, including poly depletion."""
        vg = vt + (1.0 if self.p_body else -1.0) * overdrive
        return K_SIO2 * EPS0 / self.c_at(vg)[0]

    def scaled(self, eot=None, phi_m=None, qf=None, dit=None, n_scale=None, poly_n=None) -> MOSCap:
        """A copy with new EOT (C_ox), phi_m, Q_f, D_it, poly doping or doping scaled by n_scale
        (calibration)."""
        kw = {} if poly_n is None else {"poly_n": poly_n}
        if eot is not None:
            kw.update(cox=K_SIO2 * EPS0 / eot, eot=eot)
        if phi_m is not None:
            kw["phi_m"] = phi_m
        if qf is not None:
            kw["qf"] = qf
        if dit is not None:
            kw["dit"] = max(dit, 0.0)
        if n_scale is not None:
            kw["net"] = self.net * n_scale
        return replace(self, **kw)


def _grid(depth: float) -> np.ndarray:
    """Geometric grid from 0.01 nm at the surface, at most 2 nm per step (and depth/150)."""
    hmax = min(2e-7, depth / 150)
    y, h = [0.0], 1e-9
    while y[-1] < depth:
        y.append(y[-1] + h)
        h = min(h * 1.06, hmax)
    y[-1] = depth
    return np.array(y)


# ==================================================================== extraction from curves
def extract(vg, c_hf, c_qs=None, cox: float | None = None, phi_m: float | None = None,
            p_body: bool = True, vt: float = 0.025852, ni: float = 1e10, eg: float = 1.12,
            poly_n: float = 0.0, qm: tuple[float, float] = (0.0, 0.0)) -> dict:
    """Standard parameters from C-V curves (F/cm^2). Works for simulated and measured data.

    cox: if None, C_max is used as C_ox (as on a measurement without a known stack).
    phi_m: gate work function, for Q_f; p_body: the body type (accumulation at negative V_G).
    poly_n: poly-gate doping (0: metal gate): the poly Debye length is added to C_FB and the poly
    depletion voltage Q_dep^2 / (2 q eps N_poly) to V_t.
    qm: MOSCap.qm_terms(), the quantum dark space (cm^2/F, in series at flat band) and V_t shift (V)."""
    vg, c = np.asarray(vg, float), np.asarray(c_hf, float)
    o = np.argsort(vg)
    vg, c = vg[o], c[o]
    cq = None if c_qs is None else np.asarray(c_qs, float)[o]
    s = 1.0 if p_body else -1.0                        # depletion grows with s * V_G
    c_max = float(c.max())
    c_ox = c_max if cox is None else float(cox)
    out = dict(c_max=c_max, cet=K_SIO2 * EPS0 / c_max, c_ox=c_ox)
    # depletion: the accumulation side of the HF minimum, from 3 % to 30 % of the drop above C_min
    # (closer to flat band the Debye tail and closer to inversion the minority charge bend 1/C^2)
    c_min = float(c.min())
    out["c_min_hf"] = c_min
    lo, hi = c_min + 0.03 * (c_max - c_min), c_min + 0.30 * (c_max - c_min)
    k_min = int(np.argmin(c))
    side = np.arange(len(vg))
    side = side[side <= k_min] if p_body else side[side >= k_min]
    dep = side[(c[side] > lo) & (c[side] < hi)]
    if len(dep) < 4:
        raise ValueError("C-V: too few points in depletion for the extraction (use a finer --vg step "
                         "or a wider range)")
    # doping profile N(W) over the wider depletion range (3 % .. 60 % of the drop)
    prof = side[(c[side] > lo) & (c[side] < c_min + 0.60 * (c_max - c_min))]
    slope = _slope(vg[prof], 1.0 / c[prof] ** 2)
    n_prof = 2.0 / (Q * EPS_SI * np.abs(slope))
    w_prof = EPS_SI * (1.0 / c[prof] - 1.0 / c_ox)
    mid = dep[len(dep) // 4: max(len(dep) // 4 + 2, 3 * len(dep) // 4)]
    fit = np.polyfit(vg[mid], 1.0 / c[mid] ** 2, 1)
    n_dep = float(2.0 / (Q * EPS_SI * abs(fit[0])))
    # within ~2 Debye lengths of the surface the depletion approximation fails: no profile there
    keep = w_prof >= 2 * np.sqrt(EPS_SI * vt / (Q * n_dep))
    out.update(n_dep=n_dep, profile_w=w_prof[keep], profile_n=n_prof[keep], ms_fit=fit, ms_v=vg[mid])
    w_mid = EPS_SI * (1.0 / c[mid] - 1.0 / c_ox)
    out["ms_w"] = (float(w_mid.min()), float(w_mid.max()))           # depth range of the fit
    # flat band by the flat-band capacitance
    ld = np.sqrt(EPS_SI * vt / (Q * n_dep))
    ld_poly = np.sqrt(EPS_SI * vt / (Q * poly_n)) if poly_n else 0.0
    c_fb = 1.0 / (1.0 / c_ox + (ld + ld_poly) / EPS_SI + qm[0])
    k = side[np.argmin(np.abs(c[side] - c_fb))]
    j = min(max(k, 1), len(vg) - 2)
    seg = np.array([j - 1, j, j + 1])
    v_fb = float(np.interp(c_fb, *(_monotone(c[seg], vg[seg]))))
    phi_f = vt * np.log(n_dep / ni)
    q_dep = np.sqrt(4 * Q * EPS_SI * n_dep * phi_f)
    v_poly = q_dep ** 2 / (2 * Q * EPS_SI * poly_n) if poly_n else 0.0
    v_t = v_fb + s * (2 * phi_f + q_dep / c_ox + v_poly) + qm[1]
    out.update(c_fb=c_fb, v_fb=v_fb, phi_f=phi_f, v_t=float(v_t))
    if phi_m is not None:
        phis = CHI_SI + eg / 2 + s * phi_f
        out["phi_ms"] = phi_m - phis
        out["qf"] = float(c_ox * (out["phi_ms"] - v_fb) / Q)
    if cq is not None:
        dep_q = dep
        with np.errstate(divide="ignore", invalid="ignore"):
            c_it = 1.0 / (1.0 / cq[dep_q] - 1.0 / c_ox) - 1.0 / (1.0 / c[dep_q] - 1.0 / c_ox)
        # surface potential by the Berglund integral, referred to flat band
        integ = np.concatenate([[0.0], np.cumsum(0.5 * (2 - (cq[1:] + cq[:-1]) / c_ox) * np.diff(vg))])
        psi_rel = integ - np.interp(v_fb, vg, integ)
        psi_b = -s * phi_f
        out.update(dit_v=vg[dep_q], dit=c_it / Q, dit_psi_s=psi_b + psi_rel[dep_q],
                   dit_mid=float(np.median(c_it[len(dep_q) // 4: max(len(dep_q) // 4 + 1, 3 * len(dep_q) // 4)]) / Q))
    return out


def _slope(x, y, window: int = 9):
    """dy/dx, smoothed by a Savitzky-Golay fit (quadratic over ``window`` points) when the spacing
    is uniform and there are enough points: measured curves are noisy, and a derivative amplifies
    noise. Otherwise central differences."""
    from scipy.signal import savgol_filter
    dx = np.diff(x)
    if len(x) >= window + 2 and np.allclose(dx, dx[0], rtol=1e-3):
        return savgol_filter(y, window, 2, deriv=1, delta=float(dx[0]))
    return np.gradient(y, x)


def _monotone(x, y):
    """(x, y) sorted by x for np.interp."""
    o = np.argsort(x)
    return x[o], y[o]


# ==================================================================== calibration
FIT_PARAMS = ("eot", "phi_m", "qf", "na", "dit", "poly")


def fit(cap: MOSCap, vg_meas, c_meas, params, freq: str = "hf"):
    """Least-squares fit of the listed parameters so that the model C-V matches the measured one.
    Returns (fitted MOSCap, dict of values, relative RMS error)."""
    from scipy.optimize import least_squares
    params = list(params)
    bad = [p for p in params if p not in FIT_PARAMS]
    if bad:
        raise ValueError(f"--fit: unknown parameter(s) {', '.join(bad)}; choose from {', '.join(FIT_PARAMS)}")
    if "poly" in params and not cap.poly_n:
        raise ValueError("--fit poly: needs a poly gate with a starting --poly-doping (e.g. 1e20)")
    if "phi_m" in params and "qf" in params:
        raise ValueError("--fit: phi_m and qf both only shift V_FB; fit one of them")
    vg_meas, c_meas = np.asarray(vg_meas, float), np.asarray(c_meas, float)
    scale = float(np.max(c_meas))
    x0, lo, hi = [], [], []
    for p in params:
        if p == "eot":
            x0.append(np.log(cap.eot)); lo.append(np.log(cap.eot / 5)); hi.append(np.log(cap.eot * 5))
        elif p == "phi_m":
            x0.append(cap.phi_m); lo.append(3.0); hi.append(6.0)
        elif p == "qf":
            x0.append(cap.qf / 1e11); lo.append(-1e3); hi.append(1e3)
        elif p == "na":
            x0.append(0.0); lo.append(np.log(1e-2)); hi.append(np.log(1e2))
        elif p == "dit":
            x0.append(max(cap.dit, 1e9) / 1e11); lo.append(0.0); hi.append(1e3)
        elif p == "poly":
            x0.append(np.log10(cap.poly_n)); lo.append(18.0); hi.append(21.5)

    def build(x):
        kw = {}
        for p, v in zip(params, x, strict=True):
            if p == "eot":
                kw["eot"] = float(np.exp(v))
            elif p == "phi_m":
                kw["phi_m"] = float(v)
            elif p == "qf":
                kw["qf"] = float(v) * 1e11
            elif p == "na":
                kw["n_scale"] = float(np.exp(v))
            elif p == "dit":
                kw["dit"] = float(v) * 1e11
            elif p == "poly":
                kw["poly_n"] = float(10 ** v)
        return cap.scaled(**kw), kw

    def resid(x):
        m, _ = build(x)
        r = m.sweep(vg_meas)
        return (r["c_hf" if freq == "hf" else "c_qs"] - c_meas) / scale

    def jac(x):
        """Forward differences with absolute steps: the coupled quantum system has more round-off than
        the 1.5e-8 default step allows, and a relative step vanishes for a parameter near 0 (na)."""
        r0, J = resid(x), np.empty((len(vg_meas), len(params)))
        for k, p in enumerate(params):
            h = 1e-2 if p in ("qf", "dit") else 1e-3
            h = -h if x[k] + h > hi[k] else h
            J[:, k] = (resid(x + h * (np.arange(len(x)) == k)) - r0) / h
        return J

    sol = least_squares(resid, np.array(x0, float), bounds=(lo, hi), x_scale="jac", xtol=1e-10, ftol=1e-10,
                        jac=jac if cap.quantum else "2-point")
    m, kw = build(sol.x)
    vals = {}
    for p in params:
        vals[p] = {"eot": m.eot, "phi_m": m.phi_m, "qf": m.qf, "dit": m.dit, "poly": m.poly_n,
                   "na": float(np.exp(sol.x[params.index("na")])) if p == "na" else None}[p]
    rms = float(np.sqrt(np.mean(sol.fun ** 2)))
    return m, vals, rms


def read_measured(path, unit: str = "fF/um2", area_um2: float | None = None):
    """(V_G, C in F/cm^2) from a CSV/TXT with two columns (header optional). unit: fF/um2,
    uF/cm2, F/cm2, F, pF (F and pF need area_um2)."""
    import csv
    rows = []
    with open(path, encoding="utf-8") as f:
        sample = f.read(2048)
        f.seek(0)
        delim = "," if "," in sample else None
        for r in (csv.reader(f) if delim else (line.split() for line in f)):
            if len(r) < 2:
                continue
            try:
                rows.append((float(r[0]), float(r[1])))
            except ValueError:
                continue                                   # header or comment
    if len(rows) < 5:
        raise ValueError(f"{path}: need at least 5 rows of V, C")
    v, c = np.array(rows).T
    factor = {"ff/um2": FF_PER_UM2, "uf/cm2": 1e-6, "f/cm2": 1.0}
    u = unit.lower()
    if u in factor:
        c = c * factor[u]
    elif u in ("f", "pf"):
        if not area_um2:
            raise ValueError(f"--c-unit {unit} needs --area (gate area in um^2)")
        c = c * (1.0 if u == "f" else 1e-12) / (area_um2 * 1e-8)
    else:
        raise ValueError(f"--c-unit must be fF/um2, uF/cm2, F/cm2, F or pF, got {unit}")
    return v, c
