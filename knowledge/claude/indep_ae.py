"""Independent check for batch AE. Imports none of this batch's code (nor ocore/vcore).
Route: 14x14 xxpp covariance from symplectic matrices, generic Gaussian conditioning on two measured quadratures
z1 = x_F - a x_R + n1, z2 = p_F + b p_R + n2 (noise var sx, sp, sx*sp >= (1-ab)^2), conditional (Q, S') covariance,
decoupling measure c2 = (V_c[xQ,xS])^2 + (V_c[pQ,pS])^2 minimised by differential evolution over (x, a, b, sx-split, nu),
plus I(Q:S') from symplectic eigenvalues |eig(i Omega V)|."""
import math, time, sys
import numpy as np
from scipy.optimize import differential_evolution, minimize

M = 7  # modes: 0 Q, 1 S, 2 F, 3 E2, 4 R, 5 R2, 6 vac
def tms(n, i, j, c, s):
    S = np.eye(2 * n)
    # xxpp ordering; two-mode squeezer with cosh/sinh entries producing <x_i x_j> = +s, <p_i p_j> = -s on vacuum
    return S
def cov(eta, x, y, nb, r):
    V = np.eye(2 * M)
    def setpair(i, j, c, s):
        V[i, i] = V[j, j] = V[M + i, M + i] = V[M + j, M + j] = c
        V[i, j] = V[j, i] = s; V[M + i, M + j] = V[M + j, M + i] = -s
    setpair(0, 1, math.cosh(2 * r), math.sinh(2 * r))
    al = 2 * nb + 1; sa = math.sqrt(al * al - 1)
    setpair(2, 4, al, sa); setpair(3, 5, al, sa)
    def bs(i, j, tau):
        S = np.eye(2 * M); ct, st = math.sqrt(tau), math.sqrt(1 - tau)
        for off in (0, M):
            S[off + i, off + i] = ct; S[off + j, off + j] = ct; S[off + i, off + j] = st; S[off + j, off + i] = -st
        return S
    t1 = eta + x * (1 - eta)
    for (i, j, tau) in ((1, 3, t1), (1, 2, eta / t1), (4, 6, y)):
        S = bs(i, j, tau); V = S @ V @ S.T
    return V

def cond(V, a, b, sx, sp):
    keep = [0, 1, M + 0, M + 1]
    m = np.zeros((2, 2 * M)); m[0, 2] = 1; m[0, 4] = -a; m[1, M + 2] = 1; m[1, M + 4] = b
    Vkk = V[np.ix_(keep, keep)]; Vkm = V[keep] @ m.T; Vmm = m @ V @ m.T + np.diag([sx, sp])
    return Vkk - Vkm @ np.linalg.solve(Vmm, Vkm.T)

def hS(V):
    n = V.shape[0] // 2; Om = np.block([[np.zeros((n, n)), np.eye(n)], [-np.eye(n), np.zeros((n, n))]])
    nu = np.sort(np.abs(np.linalg.eigvals(1j * Om @ V)))[::2]
    f = lambda v: 0.0 if v <= 1 + 1e-12 else ((v + 1) / 2) * math.log2((v + 1) / 2) - ((v - 1) / 2) * math.log2((v - 1) / 2)
    return sum(f(v) for v in nu)
def mi(Vc):
    return hS(Vc[np.ix_([0, 2], [0, 2])]) + hS(Vc[np.ix_([1, 3], [1, 3])]) - hS(Vc)

def best(eta, y, nb, r, seed=7):
    def obj(z):
        x, a, b, ls, lnu = z
        c = abs(1 - a * b); nu = math.exp(lnu)
        sx, sp = nu * c * math.exp(ls) + 1e-300, nu * c * math.exp(-ls) + 1e-300
        if c < 1e-9: sx = sp = 0.0
        Vc = cond(cov(eta, x, y, nb, r), a, b, sx, sp)
        return Vc[0, 1] ** 2 + Vc[2, 3] ** 2
    res = differential_evolution(obj, [(0.5, 1), (-0.5, 3), (-0.5, 3), (-6, 6), (0, 4)], seed=seed, tol=1e-14, maxiter=600, polish=True)
    x, a, b, ls, lnu = res.x
    # also exact zero-noise pair at b = 1/a (covers the ab = 1 surface DE cannot hit)
    r2 = minimize(lambda z: (lambda Vc: Vc[0, 1] ** 2 + Vc[2, 3] ** 2)(cond(cov(eta, min(max(z[0], 0), 1), y, nb, r), z[1], 1 / z[1], 0, 0)),
                  [1.0, 1.2], method="Nelder-Mead", options=dict(xatol=1e-12, fatol=1e-30))
    if r2.fun < res.fun:
        xx = min(max(r2.x[0], 0), 1); Vc = cond(cov(eta, xx, y, nb, r), r2.x[1], 1 / r2.x[1], 0, 0)
        return r2.fun, mi(Vc), (xx, r2.x[1], 1 / r2.x[1], "pair")
    c = abs(1 - a * b); nu = math.exp(lnu)
    Vc = cond(cov(eta, x, y, nb, r), a, b, nu * c * math.exp(ls), nu * c * math.exp(-ls))
    return res.fun, mi(Vc), (x, a, b, "J")

def P(*a): print(*a, flush=True)
P(f"indep_ae.py start {time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime())} UTC")
t = time.time()
P("(i) y = 1 signs, threshold nb/(nb+1):")
for (nb, r) in ((0.05, 0.5), (1.0, 1.0)):
    eD = nb / (nb + 1)
    for fac in (0.98, 1.05):
        c2, d, rec = best(eD * fac, 1.0, nb, r)
        P(f"   nb={nb} r={r} eta={fac}*{eD:.6f}: min offdiag^2 = {c2:.3e}  I(Q:S'|rec) = {d:.3e}  rec {rec}")
P("(ii) AE2 point (3, 0.3), r = 0.5:")
for eta in (0.98 * 0.2445729009, 0.28):
    c2, d, rec = best(eta, 0.3, 3.0, 0.5)
    P(f"   eta={eta:.6f}: min offdiag^2 = {c2:.3e}  I = {d:.3e}  rec {rec}")
P("(iii) thresholds by bisection on min offdiag^2 < 1e-16:")
for (nb, y) in ((1.0, 1.0), (3.0, 0.3), (1.0, 0.5)):
    lo, hi = 0.01, 0.9
    for _ in range(22):
        m = 0.5 * (lo + hi)
        if best(m, y, nb, 0.5)[0] < 1e-16: lo = m
        else: hi = m
    P(f"   nb={nb} y={y}: eta_D(numerical) in [{lo:.6f}, {hi:.6f}]")
P(f"done in {time.time() - t:.1f} s")
