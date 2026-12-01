"""Figures for Part VI (mathematical methods). Run: python appendix_figs.py"""
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.integrate import quad
from scipy.optimize import brentq
import scipy.sparse as sp, scipy.sparse.linalg as spla

import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import ieee_style
from _paths import FIGURES; ieee_style.install(); ieee_style.install_thin()
OUT = FIGURES + "/"

# 1. Series approximations and their errors
x = np.linspace(-0.9, 3, 400)
fig, ax = plt.subplots(1, 2, figsize=(11, 3.9))
ax[0].plot(x, np.sqrt(1 + x), "k", lw=2.5, label=r"$\sqrt{1+x}$")
ax[0].plot(x, 1 + x/2, "--", lw=1.8, label=r"$1+x/2$")
ax[0].plot(x, 1 + x/2 - x**2/8, ":", lw=1.8, label=r"$1+x/2-x^2/8$")
ax[0].set_xlabel("x"); ax[0].set_title(r"(a) Binomial expansion of $\sqrt{1+x}$"); ax[0].legend()
xs = np.logspace(-3, 1, 300)
ax[1].loglog(xs, np.abs(1 + xs/2 - np.sqrt(1 + xs))/np.sqrt(1 + xs), lw=2, label=r"$\sqrt{1+x}$, 1st order")
ax[1].loglog(xs, np.abs(1 + xs - np.exp(xs))/np.exp(xs), lw=2, label=r"$e^{x}$, 1st order")
ax[1].loglog(xs, np.abs(xs - np.log1p(xs))/np.log1p(xs), lw=2, label=r"$\ln(1+x)$, 1st order")
ax[1].axhline(0.01, color="k", ls="--", lw=0.8); ax[1].text(1.2e-3, 0.013, "1 % error", fontsize=8)
ax[1].set_xlabel("x"); ax[1].set_ylabel("relative error"); ax[1].set_title("(b) Relative error of first-order truncation"); ax[1].legend()
plt.tight_layout(); plt.savefig(OUT + "app_series.png"); plt.close()

# 2. Fermi-Dirac integral and its limits
def F12(eta):
    return quad(lambda u: np.sqrt(u)/(1 + np.exp(u - eta)), 0, max(eta, 0) + 60, limit=200)[0]*2/np.sqrt(np.pi)
eta = np.linspace(-6, 12, 200)
F = np.array([F12(e) for e in eta])
fig, ax = plt.subplots(1, 2, figsize=(11, 3.9))
ax[0].semilogy(eta, F, "k", lw=2.5, label=r"$\mathcal{F}_{1/2}(\eta)$ exact")
ax[0].semilogy(eta, np.exp(eta), "--", lw=1.8, label=r"Boltzmann $e^{\eta}$")
ax[0].semilogy(eta[eta > 0], 4/(3*np.sqrt(np.pi))*eta[eta > 0]**1.5, ":", lw=1.8, label=r"degenerate $\frac{4}{3\sqrt{\pi}}\eta^{3/2}$")
ax[0].set_xlabel(r"$\eta=(E_F-E_c)/kT$"); ax[0].set_title(r"(a) Normalised Fermi–Dirac integral $\mathcal{F}_{1/2}$"); ax[0].legend()
r = np.logspace(-3, 1.5, 200)                 # n/Nc
eta_jd = np.log(r) + r/np.sqrt(8) - (3/16 - np.sqrt(3)/9)*r**2
eta_ex = np.array([brentq(lambda e: F12(e) - rr, -20, 60) for rr in r])
ax[1].semilogx(r, eta_ex, "k", lw=2.5, label="exact inverse")
ax[1].semilogx(r, np.log(r), "--", lw=1.8, label=r"Boltzmann $\ln(n/N_c)$")
ax[1].semilogx(r, eta_jd, ":", lw=2, label="Joyce–Dixon (2 terms)")
ax[1].set_xlabel(r"$n/N_c$"); ax[1].set_ylabel(r"$\eta$"); ax[1].set_ylim(-8, 15)
ax[1].set_title(r"(b) Inverting $n=N_c\mathcal{F}_{1/2}(\eta)$"); ax[1].legend()
plt.tight_layout(); plt.savefig(OUT + "app_fermi.png"); plt.close()

# 3. Frank-Taur graphical solution and mode shapes
eps_si, eps_ox, tsi, tox = 11.7, 3.9, 9.0, 1.5
lam = np.linspace(tsi*1.0001, 60, 2000)
lhs = eps_si*np.tan(np.pi*tox/lam)*np.tan(np.pi*tsi/(2*lam))
lamFT = brentq(lambda l: eps_si*np.tan(np.pi*tox/l)*np.tan(np.pi*tsi/(2*l)) - eps_ox, tsi*1.0001, 200)
fig, ax = plt.subplots(1, 2, figsize=(11, 3.9))
ax[0].semilogy(lam, lhs, lw=2, label=r"$\varepsilon_{si}\tan(\pi t_{ox}/\ell)\tan(\pi t_{si}/2\ell)$")
ax[0].axhline(eps_ox, color="C3", ls="--", label=r"$\varepsilon_{ox}$")
ax[0].axvline(lamFT, color="k", ls=":"); ax[0].text(lamFT + 0.5, 30, rf"$\ell$ = {lamFT:.2f} nm" + "\n" + rf"$\lambda=\ell/\pi$ = {lamFT/np.pi:.2f} nm", fontsize=8)
ax[0].set_ylim(0.3, 300); ax[0].set_xlabel(r"$\ell$ (nm)"); ax[0].set_title("(a) Graphical solution, double gate (9 nm fin, 1.5 nm SiO$_2$)"); ax[0].legend(fontsize=8)
k = np.pi/lamFT
y_si = np.linspace(-tsi/2, tsi/2, 200); y_ox = np.linspace(tsi/2, tsi/2 + tox, 50)
A = 1.0; phi_si = A*np.cos(k*y_si)
B = A*np.cos(k*tsi/2)/np.sinh(k*tox)*0 + A*np.cos(k*tsi/2)
# oxide: phi = C sinh(k (tsi/2+tox - y)) with continuity of phi at tsi/2
Cc = A*np.cos(k*tsi/2)/np.sin(k*tox)
phi_ox = Cc*np.sin(k*(tsi/2 + tox - y_ox))
print("D-continuity check:", 11.7*A*k*np.sin(k*tsi/2), 3.9*Cc*k*np.cos(k*tox))
ax[1].plot(y_si, phi_si, lw=2, label="silicon: $\\cos(ky)$")
ax[1].plot(y_ox, phi_ox, lw=2, label="oxide: $\\sin(k(t_{si}/2+t_{ox}-y))$")
ax[1].plot(-y_ox, phi_ox, lw=2, color="C1")
ax[1].axvspan(tsi/2, tsi/2 + tox, color="#f4d58d", alpha=0.5); ax[1].axvspan(-tsi/2 - tox, -tsi/2, color="#f4d58d", alpha=0.5)
ax[1].set_xlabel("y (nm)"); ax[1].set_ylabel("mode amplitude"); ax[1].set_title("(b) Lowest symmetric mode across fin and oxides"); ax[1].legend(fontsize=8)
plt.tight_layout(); plt.savefig(OUT + "app_franktaur.png"); plt.close()

# 4. Newton iteration on 1D nonlinear Poisson (MOS, accumulation->inversion) + FV stencil convergence
q, e0, kT = 1.602e-19, 8.854e-14, 0.02585
Na, ni = 1e17, 1e10; es = 11.7*e0
LD = np.sqrt(es*kT/(q*Na)); L = 30*LD; N = 400
xg = np.linspace(0, L, N); h = xg[1] - xg[0]
pf = kT*np.log(Na/ni)
def resid_jac(phi, phis):
    p = Na*np.exp(-phi/kT); n = ni**2/Na*np.exp(phi/kT)
    rho = q*(p - n - Na + ni**2/Na)
    F = np.zeros(N); main = np.zeros(N); off = np.ones(N - 1)*es/h**2
    F[1:-1] = es*(phi[2:] - 2*phi[1:-1] + phi[:-2])/h**2 + rho[1:-1]
    main[1:-1] = -2*es/h**2 - q*(p[1:-1] + n[1:-1])/kT
    F[0] = phi[0] - phis; F[-1] = phi[-1]
    main[0] = main[-1] = 1.0
    lo = off.copy(); up = off.copy(); up[0] = 0; lo[-1] = 0
    J = sp.diags([lo, main, up], [-1, 0, 1], format="csc")
    return F, J
fig, ax = plt.subplots(1, 2, figsize=(11, 3.9))
for phis, c in [(-0.15, "C0"), (0.4, "C1"), (2*pf + 0.1, "C2")]:
    phi = phis*np.exp(-xg/(3*LD)); res = []
    for it in range(40):
        F, J = resid_jac(phi, phis)
        res.append(np.max(np.abs(F[1:-1]))/(q*Na))
        dphi = spla.spsolve(J, -F)
        dphi = np.clip(dphi, -kT*5, kT*5)               # damped (limited) update
        phi += dphi
        if np.max(np.abs(dphi)) < 1e-12: break
    ax[0].semilogy(np.arange(len(res)), np.maximum(res, 1e-16), "o-", color=c, ms=3, label=rf"$\phi_s$ = {phis:.2f} V")
ax[0].set_xlabel("Newton iteration"); ax[0].set_ylabel(r"max residual / $qN_a$"); ax[0].set_title("(a) Damped Newton on 1D nonlinear Poisson"); ax[0].legend()
# grid convergence of surface field vs exact first-integral result
def Fs_exact(phis):
    s = (np.exp(-phis/kT) + phis/kT - 1) + (ni/Na)**2*(np.exp(phis/kT) - phis/kT - 1)
    return np.sqrt(2*q*Na*kT/es*s)
errs, hs = [], []
for Nn in [50, 100, 200, 400, 800, 1600]:
    N = Nn; xg = np.linspace(0, L, N); h = xg[1] - xg[0]
    phis = 0.5; phi = phis*np.exp(-xg/(3*LD))
    for it in range(60):
        F, J = resid_jac(phi, phis); dphi = np.clip(spla.spsolve(J, -F), -5*kT, 5*kT); phi += dphi
        if np.max(np.abs(dphi)) < 1e-13: break
    # second-order one-sided derivative at the surface
    Fs_num = -(-3*phi[0] + 4*phi[1] - phi[2])/(2*h)
    errs.append(abs(Fs_num - Fs_exact(phis))/Fs_exact(phis)); hs.append(h)
hs = np.array(hs); errs = np.array(errs)
ax[1].loglog(hs/LD, errs, "ko-", label="finite-difference surface field")
ax[1].loglog(hs/LD, errs[0]*(hs/hs[0])**2, "--", label=r"$\propto h^2$")
ax[1].minorticks_off(); ax[1].set_xticks([0.02, 0.05, 0.1, 0.2, 0.5]); ax[1].set_xticklabels(["0.02", "0.05", "0.1", "0.2", "0.5"])
ax[1].set_xlabel(r"grid spacing $h/L_D$"); ax[1].set_ylabel("relative error in $F_s$")
ax[1].set_title("(b) Grid convergence against the exact first integral"); ax[1].legend()
plt.tight_layout(); plt.savefig(OUT + "app_newton.png"); plt.close()
print("slope of error:", np.polyfit(np.log(hs), np.log(errs), 1)[0])

# 5. WKB vs exact transmission through a rectangular barrier
hbar, m0 = 1.0546e-34, 9.109e-31
U0, a = 1.0, 1e-9; m = 0.26*m0
E = np.linspace(0.02, 0.98, 200)
kap = np.sqrt(2*m*(U0 - E)*q)/hbar; kk = np.sqrt(2*m*E*q)/hbar
T_ex = 1/(1 + (U0**2*np.sinh(kap*a)**2)/(4*E*(U0 - E)))
T_wkb = np.exp(-2*kap*a)
fig, ax = plt.subplots(figsize=(6.2, 3.9))
ax.semilogy(E, T_ex, "k", lw=2.5, label="exact (rectangular barrier)")
ax.semilogy(E, T_wkb, "--", lw=2, label=r"WKB $e^{-2\kappa a}$")
ax.semilogy(E, 16*E*(U0 - E)/U0**2*np.exp(-2*kap*a), ":", lw=2, label=r"thick-barrier limit $\frac{16E(U_0-E)}{U_0^2}e^{-2\kappa a}$")
ax.set_xlabel("E (eV), barrier $U_0$ = 1 eV, a = 1 nm, $m^*$ = 0.26 $m_0$"); ax.set_ylabel("transmission T")
ax.set_title("WKB tunnelling: exponent exact, prefactor approximate"); ax.legend(fontsize=8)
plt.tight_layout(); plt.savefig(OUT + "app_wkb.png"); plt.close()

# 6. hyperbolic boundary-value solution and the 2 sqrt(ab) e^{-L/2l} barrier formula
lam_ = 1.0
fig, ax = plt.subplots(1, 2, figsize=(11, 3.9))
for Lr, c in [(2, "C0"), (4, "C1"), (8, "C2")]:
    xx = np.linspace(0, Lr, 300); a_, b_ = 1.0, 1.6
    u = (b_*np.sinh(xx/lam_) + a_*np.sinh((Lr - xx)/lam_))/np.sinh(Lr/lam_)
    ax[0].plot(xx/Lr, u, color=c, lw=2, label=f"L = {Lr}λ")
ax[0].set_xlabel("x / L"); ax[0].set_ylabel(r"$u(x)$, $u(0)=1$, $u(L)=1.6$"); ax[0].set_title(r"(a) $u''=u/\lambda^2$: sinh solution"); ax[0].legend()
Ls = np.linspace(1, 12, 100)
umin = []
for Lr in Ls:
    xx = np.linspace(0, Lr, 4000); u = (1.6*np.sinh(xx) + 1.0*np.sinh(Lr - xx))/np.sinh(Lr); umin.append(u.min())
ax[1].semilogy(Ls, umin, "k", lw=2.5, label="exact minimum")
ax[1].semilogy(Ls, 2*np.sqrt(1.6)*np.exp(-Ls/2), "--", lw=2, label=r"$2\sqrt{ab}\,e^{-L/2\lambda}$")
ax[1].set_xlabel(r"$L/\lambda$"); ax[1].set_ylabel(r"$u_{min}$"); ax[1].set_title("(b) Minimum (barrier) vs channel length"); ax[1].legend()
plt.tight_layout(); plt.savefig(OUT + "app_sinh.png"); plt.close()
print("appendix figures written")
