"""Batch AG core: the large-noise limit model L of the key's threshold.
Predictions: claude/predictions_gauss_ag.md (sha256 9e56ea99f84c6c82..., frozen 2026-12-06 03:50:19 UTC).
Imports ocore.py (O) unchanged. Order Q, S', k1, k2; P = D' X D', D' = diag(-1, 1, 1, -1)."""
import math
import numpy as np
import ocore as o

DP = np.diag([-1.0, 1.0, 1.0, -1.0])


def XL(r, x, rho):
    c, s = math.cosh(2 * r), math.sinh(2 * r)
    q = math.sqrt(x * rho); D = rho * rho * x * (2 - 1.5 * x)
    X = np.array([[c, s, -q * s, q * s],
                  [s, c + 2 * rho, q * (1 - c - rho * (2 - x)), q * (1 + c + rho * (2 - x))],
                  [0, 0, 1 + x * rho * (c - 1) + D, -(x * rho * c + D)],
                  [0, 0, 0, 1 + x * rho * (c + 1) + D]])
    return np.triu(X) + np.triu(X, 1).T


def exact_transformed(r, x, rho, nb):
    """exact I-model blocks at eta = 1 - rho/(nb+1), modes (Q, S', F', R), key unsqueezed."""
    lam = rho / (nb + 1); X7, P7 = o.I_XP(1 - lam, x, 1.0, nb, r)
    ix = [0, 1, 2, 4]; X = X7[np.ix_(ix, ix)].copy(); P = P7[np.ix_(ix, ix)].copy()
    ch, sh = math.sqrt(nb + 1), math.sqrt(nb)
    Mx = np.eye(4); Mx[2:, 2:] = [[ch, -sh], [-sh, ch]]
    Mp = np.eye(4); Mp[2:, 2:] = [[ch, sh], [sh, ch]]
    return Mx @ X @ Mx.T, Mp @ P @ Mp.T


def delta_XP(X, P):
    e = lambda m: o.ent(X[np.ix_(m, m)], P[np.ix_(m, m)])
    return e([0, 2, 3]) + e([1, 2, 3]) - e([2, 3]) - e([0, 1, 2, 3])


def delta_L(r, x, rho):
    X = XL(r, x, rho)
    if x == 0:
        return o.mi2(X[:2, :2].tolist(), (DP @ X @ DP)[:2, :2].tolist())
    return delta_XP(X, DP @ X @ DP)


def min_x(r, rho, tol=1e-10):
    grid = [i / 40 for i in range(1, 41)]
    vals = [delta_L(r, x, rho) for x in grid]
    i = int(np.argmin(vals))
    v, xm = o.golden(lambda x: delta_L(r, x, rho), grid[max(i - 1, 0)], grid[min(i + 1, 39)], tol)
    return (v, xm) if v <= vals[i] else (vals[i], grid[i])


def rho_inf(r, eps=o.EPS, lo=1e-4, hi=None):
    """inf{rho: min_x delta_L <= eps}: min delta falls with rho; bisect in ln rho."""
    f = lambda rho: min_x(r, rho)[0] - eps
    if hi is None:
        hi = 1.0
        while f(hi) > 0: hi *= 2
    while f(lo) <= 0: lo /= 2
    a, b = math.log(lo), math.log(hi)
    while b - a > 1e-12:
        m = 0.5 * (a + b)
        if f(math.exp(m)) > 0: a = m
        else: b = m
    return math.exp(0.5 * (a + b))
