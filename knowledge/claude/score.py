"""Batch S core (mpmath): the y = 0 I model in extended precision, for the two ends of the bound n_q0(r).
Predictions: claude/predictions_gauss_s.md (sha256 422195f06bee6651..., frozen 2026-11-28 03:50:40 UTC).

Modes (y = 0, so R^y is vacuum and drops out): 0 Q, 1 S, 2 F (env 1), 3 env 2.
TMSV(r) on (0, 1); env modes thermal, variance a = 2 nb + 1. Beam splitters exactly as ocore.I_XP:
(1, 3; t1 = 1 - (1 - x)(1 - eta)), then (1, 2; eta / t1). Phase-insensitive: X and P blocks.
delta_q = I(Q:S'|F);  delta_het = I(Q:S' | heterodyne of F);  I0 = I(Q:S') at x = 0.
slope(kind) = one-sided Richardson x-derivative of delta at x = 0 and eta = eta*_empty.
n_q0 (n_c for het) = root in ln nb of that slope.
Classical limit (derived in the predictions file): I_cl(x) in bits, slope_cl, rho_c = 1/(1 + 2^(eps/2)).
"""
import mpmath as mp

mp.mp.dps = 60


def EPS():
    return mp.mpf("0.05")


def g(nu):
    t = (nu - 1) / 2
    if t <= mp.mpf(10) ** (-(mp.mp.dps + 20)): return mp.mpf(0)
    return ((1 + t) * mp.log1p(t) - t * mp.log(t)) / mp.log(2)


def h2(n):
    """h(n) = (n+1)log2(n+1) - n log2 n = g(2n+1)."""
    return g(2 * n + 1)


def ent(X, P, idx):
    k = len(idx)
    Xs = mp.matrix(k, k); Ps = mp.matrix(k, k)
    for a, i in enumerate(idx):
        for b, j in enumerate(idx):
            Xs[a, b] = X[i, j]; Ps[a, b] = P[i, j]
    if k == 1: return g(mp.sqrt(Xs[0, 0] * Ps[0, 0]))
    L = mp.cholesky(Xs)
    M = L.T * Ps * L
    M = (M + M.T) / 2
    ev = mp.eigsy(M, eigvals_only=True)
    return mp.fsum(g(mp.sqrt(max(e, mp.mpf(1)))) for e in ev)


def _bs(X, P, i, j, tau):
    n = X.rows
    M = mp.eye(n)
    tau = min(max(tau, mp.mpf(0)), mp.mpf(1))
    a, b = mp.sqrt(tau), mp.sqrt(1 - tau)
    M[i, i] = a; M[j, j] = a; M[i, j] = b; M[j, i] = -b
    return M * X * M.T, M * P * M.T


def XP(eta, x, nb, r):
    eta, x, nb, r = mp.mpf(eta), mp.mpf(x), mp.mpf(nb), mp.mpf(r)
    c = mp.cosh(2 * r); s = mp.sinh(2 * r)
    a = 2 * nb + 1
    X = mp.eye(4); P = mp.eye(4)
    X[0, 0] = X[1, 1] = P[0, 0] = P[1, 1] = c
    X[0, 1] = X[1, 0] = s; P[0, 1] = P[1, 0] = -s
    X[2, 2] = X[3, 3] = P[2, 2] = P[3, 3] = a
    t1 = 1 - (1 - x) * (1 - eta)
    X, P = _bs(X, P, 1, 3, t1)
    X, P = _bs(X, P, 1, 2, eta / t1)
    return X, P


def mi2(XA, PA):
    """I(Q:S') from 2x2 X, P blocks (mp matrices)."""
    nQ = mp.sqrt(XA[0, 0] * PA[0, 0]); nS = mp.sqrt(XA[1, 1] * PA[1, 1])
    M = XA * PA
    tr = M[0, 0] + M[1, 1]; det = M[0, 0] * M[1, 1] - M[0, 1] * M[1, 0]
    disc = mp.sqrt(max(tr * tr / 4 - det, mp.mpf(0)))
    l1, l2 = tr / 2 + disc, tr / 2 - disc
    return g(nQ) + g(nS) - g(mp.sqrt(max(l1, mp.mpf(1)))) - g(mp.sqrt(max(l2, mp.mpf(1))))


def I0(eta, nb, r):
    X, P = XP(eta, 0, nb, r)
    return ent(X, P, [0]) + ent(X, P, [1]) - ent(X, P, [0, 1])


def d_q(eta, x, nb, r):
    X, P = XP(eta, x, nb, r)
    return ent(X, P, [0, 2]) + ent(X, P, [1, 2]) - ent(X, P, [2]) - ent(X, P, [0, 1, 2])


def d_het(eta, x, nb, r):
    X, P = XP(eta, x, nb, r)
    XA = mp.matrix([[X[0, 0], X[0, 1]], [X[1, 0], X[1, 1]]])
    PA = mp.matrix([[P[0, 0], P[0, 1]], [P[1, 0], P[1, 1]]])
    cx = mp.matrix([X[0, 2], X[1, 2]]); cp = mp.matrix([P[0, 2], P[1, 2]])
    XA = XA - (cx * cx.T) / (X[2, 2] + 1)
    PA = PA - (cp * cp.T) / (P[2, 2] + 1)
    return mi2(XA, PA)


def bisect(fn, a, b, rel=None, it=400):
    a, b = mp.mpf(a), mp.mpf(b)
    fa = fn(a)
    tol = rel if rel is not None else mp.mpf(10) ** (-(mp.mp.dps - 5))
    for _ in range(it):
        if b - a < tol * max(abs(a), abs(b), mp.mpf(10) ** (-mp.mp.dps)): break
        m = (a + b) / 2; fm = fn(m)
        if (fm <= 0) == (fa <= 0): a, fa = m, fm
        else: b = m
    return (a + b) / 2


def eta_empty(nb, r):
    return bisect(lambda e: I0(e, nb, r) - EPS(), mp.mpf(10) ** -12, 1 - mp.mpf(10) ** -(mp.mp.dps - 10))


def slope(kind, nb, r, hstep=None, e0=None):
    """one-sided Richardson x-slope of delta at x = 0, eta = eta*_empty (bits per unit x)."""
    if hstep is None: hstep = mp.mpf(10) ** (-(mp.mp.dps // 3))
    if e0 is None: e0 = eta_empty(nb, r)
    f0 = I0(e0, nb, r)
    d = d_q if kind == "q" else d_het
    D = lambda hh: (d(e0, hh, nb, r) - f0) / hh
    return 2 * D(hstep) - D(2 * hstep)


def threshold(kind, r, lo, hi, rel=mp.mpf("1e-12")):
    """root in ln nb of slope(kind); lo must give slope < 0 and hi slope > 0."""
    f = lambda l: slope(kind, mp.exp(l), r)
    sl, sh = f(mp.log(lo)), f(mp.log(hi))
    if not (sl < 0 < sh):
        raise ValueError(f"no bracket: slope({lo}) = {mp.nstr(sl, 6)}, slope({hi}) = {mp.nstr(sh, 6)}")
    l = bisect(f, mp.log(lo), mp.log(hi), rel=rel, it=200)
    return mp.exp(l)


def r_min():
    return bisect(lambda r: 2 * h2(mp.sinh(r) ** 2) - EPS(), mp.mpf("1e-4"), mp.mpf(1))


# ---------------------------------------------------------------- classical limit (derived on paper)
def I_cl(x, eta, rho):
    x, eta, rho = mp.mpf(x), mp.mpf(eta), mp.mpf(rho)
    k, be = 1 - eta, 1 - rho
    num = (1 - x * k) * (rho + (eta + x * k) * be)
    den = (1 - x) * k * (rho + x * k * be)
    return mp.log(num / den) / mp.log(2)


def slope_cl(eta, rho):
    eta, rho = mp.mpf(eta), mp.mpf(rho)
    return eta * (1 - (1 - eta) * (1 - rho) ** 2 / (rho * (rho + eta * (1 - rho)))) / mp.log(2)


def rho_c():
    return 1 / (1 + mp.power(2, EPS() / 2))


def eta_c():
    return 1 - mp.power(2, -EPS() / 2)
