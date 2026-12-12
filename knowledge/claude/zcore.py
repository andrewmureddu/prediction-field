"""Batch Z core: the kink at kappa = 1, the kappa-minimum's shape, kappa*(r), and Bell + classical noise.
Predictions: claude/predictions_gauss_z.md (sha256 8d347efbb60e3a5f..., frozen 2026-12-02 07:53:04 UTC).
Imports ocore.py (O) and vcore.py (V) unchanged.

d_Jt: V's J conditional with arbitrary record noise (sx, sp) instead of nu|1 - ab| e^(-/+2s).
EPR heterodyne line: a = b = k, sx = sp = |1 - k^2| (nu = 1, s = 0).
Bell + tau: a = b = 1, sx = tau_x, sp = tau_p (in the closure of J, not in J).
"""
import math
import numpy as np
from scipy.optimize import minimize
import ocore as o
import vcore as v

# the three y = 1 roots of batch Y (r, n_x^J, x at the J optimum), from y_output.txt / ydiag.py
ROOTS = {0.25: (0.0064719476, 0.762548), 0.5: (0.003421, 0.892283), 1.0: (0.0020691338, 0.939956)}


def d_Jt(st, a, b, sx, sp):
    va = np.array([1.0, -a]); ub = np.array([1.0, b])
    cx = st.Cx @ va; cp = st.Cp @ ub
    Xc = st.XA - np.outer(cx, cx) / (va @ st.XB @ va + sx)
    Pc = st.PA - np.outer(cp, cp) / (ub @ st.PB @ ub + sp)
    return o.mi2(Xc.tolist(), Pc.tolist())


def dk(st, k):
    """EPR heterodyne with minimal noise (nu = 1, s = 0)."""
    n = abs(1.0 - k * k)
    return d_Jt(st, k, k, n, n)


def one_sided(st, h):
    d1 = dk(st, 1.0)
    Dp = (dk(st, 1.0 + h) - d1) / h
    Dm = -(dk(st, 1.0 - h) - d1) / h
    return Dp, Dm, Dp - Dm


def root_state(r):
    nb, x = ROOTS[r]
    es = o.gain("q", 1.0, nb, r)["es"]
    return o.State(es, x, 1.0, nb, r), es


def kappa_star(r, nb=0.005, y=1.0):
    es = o.gain("q", y, nb, r)["es"]
    val, z = v.m_J(es, y, nb, r)
    d = v.describe(z)
    return 0.5 * (d["a"] + d["b"]), d, val, es


def bell_tau(eta, y, nb, r, starts=None):
    """min over (x, tau_x, tau_p >= 0) of delta for Bell + classical noise. chart: x = sin^2 z0, tau = z^2."""
    cache = {}
    def f(z):
        x = math.sin(z[0]) ** 2
        key = round(x, 12)
        if key not in cache: cache[key] = o.State(eta, x, y, nb, r)
        return d_Jt(cache[key], 1.0, 1.0, z[1] ** 2, z[2] ** 2)
    if starts is None:
        starts = [[math.asin(math.sqrt(x0)), math.sqrt(t0), math.sqrt(t0)]
                  for x0 in (0.76, 0.9, 1.0, 0.5) for t0 in (0.0, 0.02, 0.06, 0.12, 0.25, 0.5)]
    best = (float("inf"), None)
    for z0 in starts:
        res = minimize(f, z0, method="Nelder-Mead", options=dict(maxfev=4000, xatol=1e-10, fatol=1e-15, adaptive=True))
        if res.fun < best[0]: best = (res.fun, list(res.x))
    z = best[1]
    return best[0], dict(x=math.sin(z[0]) ** 2, tx=z[1] ** 2, tp=z[2] ** 2)
