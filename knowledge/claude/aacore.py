"""Batch AA core: the invariant of the y = 1 plateau (the rank-one update w), its fibre, and its ends.
Predictions: claude/predictions_gauss_aa.md (sha256 72c3814998de1660..., frozen 2026-12-03 03:51:40 UTC).
Imports ocore.py (O), vcore.py (V), zcore.py (Z) unchanged.

EPR-heterodyne line (closure included): record x_F - k x_R + n1, p_F + k p_R + n2, equal noise sig >= |1 - k^2|.
X block of (Q, S') after the record: X_c = X_A - w w^T,  w = C_x v / sqrt(v^T X_B v + sig),  v = (1, -k).
P block: P_c = D X_c D,  D = diag(-1, 1)   (P = D X D for the whole I model; checked in AA0a).
So delta depends on (x, k, sig) only through w in R^2.
"""
import math
import numpy as np
from scipy.optimize import minimize, fsolve
import ocore as o
import vcore as v
import zcore as z

DA = np.diag([-1.0, 1.0])


def wvec(st, k, sig):
    vv = np.array([1.0, -k])
    c = st.Cx @ vv
    den = vv @ st.XB @ vv + sig
    return c / math.sqrt(den)


def Xc_of(XA, w):
    return XA - np.outer(w, w)


def d_w(XA, w):
    Xc = Xc_of(XA, np.asarray(w))
    Pc = DA @ Xc @ DA
    return o.mi2(Xc.tolist(), Pc.tolist())


class Point:
    """(eta, y, nb, r) with the x-independent (Q, S') block and a cache of States."""
    def __init__(self, eta, y, nb, r):
        self.eta, self.y, self.nb, self.r = eta, y, nb, r
        self.cache = {}
        self.XA = self.st(0.5).XA.copy()

    def st(self, x):
        key = round(x, 15)
        if key not in self.cache:
            self.cache[key] = o.State(self.eta, x, self.y, self.nb, self.r)
        return self.cache[key]

    def w(self, x, k, sig):
        return wvec(self.st(x), k, sig)

    def delta(self, x, k, sig):
        return d_w(self.XA, self.w(x, k, sig))


def physical(XA, w):
    """the conditional (Q, S') state is a valid covariance: X_c > 0 and both symplectic eigenvalues >= 1."""
    Xc = Xc_of(XA, np.asarray(w))
    if Xc[0, 0] <= 0 or np.linalg.det(Xc) <= 0: return False
    ev = np.linalg.eigvals(Xc @ (DA @ Xc @ DA)).real
    return bool(np.min(ev) >= 1.0 - 1e-12)


def d_w_guard(XA, w):
    return d_w(XA, w) if physical(XA, w) else 1e3


def wstar(pt, w0):
    """local minimum of delta(w) over physical w near w0 (Nelder-Mead, small simplices). Returns (delta_min, w*)."""
    f = lambda w: d_w_guard(pt.XA, w)
    best = (f(w0), np.array(w0, float))
    for scale in (1e-3, 1e-5):
        sim = [best[1], best[1] + [scale, 0], best[1] + [0, scale]]
        res = minimize(f, best[1], method="Nelder-Mead",
                       options=dict(initial_simplex=sim, xatol=1e-13, fatol=1e-17, maxfev=20000))
        if res.fun <= best[0]: best = (res.fun, np.array(res.x))
    return best


def grad_w(pt, w, h=1e-6):
    f = lambda q: d_w(pt.XA, q)
    gx = (f(w + [h, 0]) - f(w - [h, 0])) / (2 * h)
    gy = (f(w + [0, h]) - f(w - [0, h])) / (2 * h)
    return np.array([gx, gy])


def _polish(fun, z0, it=8):
    zz = np.array(z0, float)
    for _ in range(it):
        F = fun(zz)
        J = np.zeros((2, 2)); hh = 1e-7
        for j in range(2):
            e = np.zeros(2); e[j] = hh
            J[:, j] = (fun(zz + e) - fun(zz - e)) / (2 * hh)
        try: step = np.linalg.solve(J, F)
        except np.linalg.LinAlgError: break
        zz = zz - step
        if np.max(np.abs(step)) < 1e-15: break
    return zz


def fibre_at_x(pt, ws, x, guess):
    """solve w(x, k, sig) = w* for (k, sig). Returns (k, sig, residual)."""
    fun = lambda q: pt.w(x, q[0], q[1]) - ws
    sol, info, ier, msg = fsolve(fun, guess, full_output=True, xtol=1e-14)
    sol = _polish(fun, sol)
    res = float(np.max(np.abs(fun(sol))))
    return float(sol[0]), float(sol[1]), res


def fibre_at_k(pt, ws, k, guess):
    """solve w(x, k, sig) = w* for (x, sig), x unconstrained in (0, 1]. Returns (x, sig, residual)."""
    def fun(q):
        x = q[0]
        if x <= 0 or x > 1: return np.array([1e3, 1e3])
        return pt.w(x, k, q[1]) - ws
    sol, info, ier, msg = fsolve(fun, guess, full_output=True, xtol=1e-14)
    if 0 < sol[0] <= 1:
        sol = _polish(fun, sol)
    res = float(np.max(np.abs(fun(sol))))
    return float(sol[0]), float(sol[1]), res


def slack(k, sig):
    """feasibility of the EPR-heterodyne noise: sig - |1 - k^2| (>= 0 feasible)."""
    return sig - abs(1.0 - k * k)


def j_optimum(pt):
    """the full J search of batch V at this point; returns (delta, describe(z))."""
    val, zz = v.m_J(pt.eta, pt.y, pt.nb, pt.r)
    return val, v.describe(zz)
