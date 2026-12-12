"""Batch R core: the bound's ends in r, the weak-homodyne limit, general pure-seed two-mode records.
Predictions: claude/predictions_gauss_r.md (sha256 44ece5b7b6563ad5..., frozen 2026-11-27 07:51:21 UTC).
Imports ocore.py (batch O) and qcore.py (batch Q) unchanged.

h(n)       = (n+1)log2(n+1) - n log2 n;  r_min solves 2 h(sinh^2 r) = EPS.
slope_q    one-sided x-slope of delta_q at eta*_empty, x -> 0, y = 0 (Richardson, two steps).
weak       lim_{y->0} G_hom / y from delta = I0(eta) + y s,  s(u) = -z^T M z,  z = u w_F - w_R.
gen        general Gaussian measurement of (F, R^y), pure seed sigma = O D O^T (xxpp), 6 parameters.
"""
import math
import numpy as np
from scipy.optimize import brentq, minimize
import ocore as o
import qcore as q


# ---------------------------------------------------------------- small-r end
def h(n):
    if n <= 0: return 0.0
    return ((n + 1) * math.log2(n + 1) - n * math.log2(n))


def r_min(eps=o.EPS):
    return brentq(lambda r: 2 * h(math.sinh(r) ** 2) - eps, 1e-4, 1.0, xtol=1e-15)


# ---------------------------------------------------------------- slope route to n_q0
def dq(eta, x, nb, r):
    return o.d_kind("q", eta, x, 0.0, nb, r)[0]


def slope_q(nb, r, hstep=1e-5):
    e0 = o.eta_empty(nb, r)
    f0 = o.I0(e0, nb, r)
    D = lambda hh: (dq(e0, hh, nb, r) - f0) / hh
    return 2 * D(hstep) - D(2 * hstep)


def nq0_slope(r, lo, hi):
    return math.exp(brentq(lambda l: slope_q(math.exp(l), r), math.log(lo), math.log(hi), xtol=1e-10))


# ---------------------------------------------------------------- weak-homodyne limit
def _gradM(XA, PA, dstep=1e-6):
    """symmetric gradient M with dI = tr(M dX) of mi2 w.r.t. X_A at P_A fixed (central differences)."""
    M = np.zeros((2, 2))
    for (i, j) in ((0, 0), (1, 1), (0, 1)):
        E = np.zeros((2, 2)); E[i, j] = 1.0; E[j, i] = 1.0
        fp = o.mi2((XA + dstep * E).tolist(), PA.tolist())
        fm = o.mi2((XA - dstep * E).tolist(), PA.tolist())
        d = (fp - fm) / (2 * dstep)
        if i == j: M[i, i] = d
        else: M[0, 1] = M[1, 0] = d / 2
    return M


def weak_s(eta, x, nb, r):
    """returns (s*, u*, a, b, c): s(u) = -(a u^2 - 2 b u + c), best u (= 1/kappa)."""
    st = o.State(eta, x, 1.0, nb, r)      # y = 1: R^y = R
    wF, wR = st.Cx[:, 0], st.Cx[:, 1]
    M = _gradM(st.XA, st.PA)
    a = wF @ M @ wF; b = wF @ M @ wR; c = wR @ M @ wR
    if a < 0:
        u = b / a; sv = -(c - b * b / a)
    else:
        u = float("inf"); sv = -float("inf")
    return sv, u, a, b, c


def weak_limit(nb, r=0.5):
    e0 = o.eta_empty(nb, r)
    dI = (o.I0(e0 * (1 + 1e-6), nb, r) - o.I0(e0 * (1 - 1e-6), nb, r)) / (2e-6 * e0)
    xs = [0.05 * i for i in range(1, 21)]
    vals = [weak_s(e0, xx, nb, r)[0] for xx in xs]
    i = min(range(len(xs)), key=lambda j: vals[j])
    if 0 < i < len(xs) - 1:
        v, xm = o.golden(lambda t: weak_s(e0, t, nb, r)[0], xs[i - 1], xs[i + 1], 1e-9)
    else:
        v, xm = vals[i], xs[i]
    sv, u, a, b, c = weak_s(e0, xm, nb, r)
    return dict(lim=-sv / (e0 * dI), x=xm, kappa=1.0 / u, s=sv, e0=e0, dI=dI, a=a, b=b, c=c)


# ---------------------------------------------------------------- general pure-seed record
OM4 = np.block([[np.zeros((2, 2)), np.eye(2)], [-np.eye(2), np.zeros((2, 2))]])


def seed(p):
    t, al, be, ph, s1, s2 = p
    U = np.array([[np.exp(1j * (ph + al)) * math.cos(t), np.exp(1j * (ph + be)) * math.sin(t)],
                  [-np.exp(1j * (ph - be)) * math.sin(t), np.exp(1j * (ph - al)) * math.cos(t)]])
    O = np.block([[U.real, -U.imag], [U.imag, U.real]])
    D = np.diag([math.exp(-2 * s1), math.exp(-2 * s2), math.exp(2 * s1), math.exp(2 * s2)])
    return O @ D @ O.T


def gnu(V2):
    return o.g(math.sqrt(max(np.linalg.det(V2), 1.0)))


def mi_full(V):
    """I(Q:S') from a 4x4 xxpp covariance (Q, S')."""
    VQ = V[np.ix_([0, 2], [0, 2])]; VS = V[np.ix_([1, 3], [1, 3])]
    ev = np.sort(np.abs(np.linalg.eigvals(OM4 @ V)))
    nus = [ev[0], ev[2]]
    return gnu(VQ) + gnu(VS) - sum(o.g(max(n, 1.0)) for n in nus)


class Full:
    def __init__(self, eta, x, y, nb, r):
        st = o.State(eta, x, y, nb, r)
        Z = np.zeros((2, 2))
        self.VA = np.block([[st.XA, Z], [Z, st.PA]])
        self.VB = np.block([[st.XB, Z], [Z, st.PB]])
        self.C = np.block([[st.Cx, Z], [Z, st.Cp]])

    def d_gen(self, p):
        S = seed(p)
        Vc = self.VA - self.C @ np.linalg.solve(self.VB + S, self.C.T)
        Vc = (Vc + Vc.T) / 2
        return mi_full(Vc)


SMAX = 6.0


def _unpack(z):
    x = math.sin(z[0]) ** 2
    p = list(z[1:5]) + [SMAX * math.tanh(z[5] / SMAX), SMAX * math.tanh(z[6] / SMAX)]
    return x, p


def _pack(x, p):
    x = min(max(x, 1e-12), 1.0)
    at = lambda s: SMAX * math.atanh(max(min(s / SMAX, 0.999999), -0.999999))
    return [math.asin(math.sqrt(x))] + list(p[:4]) + [at(p[4]), at(p[5])]


def starts():
    S = []
    for s in (0.0, 1.0, 2.0, 3.0, 4.5):
        for c in (0.5, 1.0, 2.0):
            S.append([1.0, math.atan(c), 0.0, 0.0, 0.0, s, -s])
    rng = np.random.default_rng(12345)
    for _ in range(8):
        S.append([rng.uniform(0.3, 1.5)] + list(rng.uniform(-math.pi, math.pi, 4)) + list(rng.uniform(-3, 3, 2)))
    return S


def m_gen(eta, y, nb, r, extra=(), nstart=None, maxfev=3000):
    """multistart Nelder-Mead over (x, 6 seed params). Returns (delta_min, x*, p*)."""
    cache = {}
    def f(z):
        x, p = _unpack(z)
        key = round(x, 10)
        if key not in cache: cache[key] = Full(eta, x, y, nb, r)
        return cache[key].d_gen(p)
    best = (float("inf"), None)
    sts = [list(e) for e in extra] + starts()
    if nstart: sts = sts[:nstart]
    for z0 in sts:
        res = minimize(f, z0, method="Nelder-Mead",
                       options=dict(maxfev=maxfev, xatol=1e-7, fatol=1e-12, adaptive=True))
        if res.fun < best[0]: best = (res.fun, res.x)
    x, p = _unpack(best[1])
    return best[0], x, p, best[1]


def gain_gen(y, nb, r=0.5, rtol=1e-7, eta_hint=None):
    e0 = o.eta_empty(nb, r)
    warm = []
    def mf(e):
        v, x, p, z = m_gen(e, y, nb, r, extra=warm[-1:], nstart=None if not warm else 6)
        warm.append(z)
        return v
    a = e0
    b = eta_hint if eta_hint else e0 + (1 - e0) / 3
    while mf(b) <= o.EPS and b < 1 - 1e-9:
        a = b; b = b + (1 - b) / 3
    # warm start each bisection step from the last optimum
    es = o.bisect(lambda e: mf(e) - o.EPS, a, b, rtol * e0)
    v, x, p, z = m_gen(es * (1 - 1e-7), y, nb, r, extra=warm[-1:])
    return dict(G=es / e0 - 1, e0=e0, es=es, x=x, p=p, z=z, d=v)
