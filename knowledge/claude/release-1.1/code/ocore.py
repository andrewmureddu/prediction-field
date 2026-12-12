"""
Batch O core: the Bell readout's limits (I model, numpy double precision).
Predictions: claude/predictions_gauss_o.md (sha256 8673762777f2701f..., frozen 2026-11-23 07:50:34 UTC).

I model exactly as kcore.I_XP: modes 0 Q, 1 S, 2 F (env 1), 3 env 2, 4 R (purifier of env 1), 5 purifier of env 2,
6 vacuum. TMSV(r) on (0,1); thermal TMSV(a = 2n+1) on (2,4), (3,5); beam splitters (1,3; t1 = 1-(1-x)(1-eta)),
(1,2; eta/t1), (4,6; y). Phase-insensitive: X and P blocks only.
Readouts of the key (F, R) = modes (2, 4):
  q    holding the key: I(Q:S'|F R)
  pair joint homodyne of x_F - c x_R and p_F + p_R / c (c = 1: N's Bell readout)
  het  heterodyne of both modes
G = eta*/eta*_empty - 1, eta* = sup{eta : min_x delta(eta, x) <= eps}.
"""
import math
import numpy as np

EPS = 0.05
LN2 = math.log(2.0)


def g(nu):
    t = (nu - 1.0) / 2.0
    if t <= 1e-300: return 0.0
    return ((1 + t) * math.log1p(t) - t * math.log(t)) / LN2


def ent(X, P):
    n = X.shape[0]
    if n == 1: return g(math.sqrt(X[0, 0] * P[0, 0]))
    L = np.linalg.cholesky(X)
    ev = np.linalg.eigvalsh(L.T @ P @ L)
    return sum(g(math.sqrt(max(e, 1.0))) for e in ev)


def _bs(n, i, j, tau):
    M = np.eye(n)
    tau = min(max(tau, 0.0), 1.0)
    a, b = math.sqrt(tau), math.sqrt(1 - tau)
    M[i, i] = a; M[j, j] = a; M[i, j] = b; M[j, i] = -b
    return M


def I_XP(eta, x, y, nb, r=0.5):
    c = math.cosh(2 * r); s = math.sqrt(c * c - 1)
    a = 2 * nb + 1; sa = math.sqrt(max(a * a - 1, 0.0))
    X = np.eye(7); P = np.eye(7)
    X[0, 0] = X[1, 1] = P[0, 0] = P[1, 1] = c
    X[0, 1] = X[1, 0] = s; P[0, 1] = P[1, 0] = -s
    for e, rr in ((2, 4), (3, 5)):
        X[e, e] = X[rr, rr] = P[e, e] = P[rr, rr] = a
        X[e, rr] = X[rr, e] = sa; P[e, rr] = P[rr, e] = -sa
    t1 = 1 - (1 - x) * (1 - eta)
    for (i, j, tau) in ((1, 3, t1), (1, 2, eta / t1), (4, 6, y)):
        M = _bs(7, i, j, tau)
        X = M @ X @ M.T; P = M @ P @ M.T
    return X, P


def mi2(X, P):
    """I(Q:S') of a phase-insensitive two-mode state given 2x2 X, P."""
    nQ = math.sqrt(X[0][0] * P[0][0]); nS = math.sqrt(X[1][1] * P[1][1])
    # symplectic eigenvalues^2 = eigenvalues of X P
    a = X[0][0] * P[0][0] + X[0][1] * P[1][0]; b = X[0][0] * P[0][1] + X[0][1] * P[1][1]
    cc = X[1][0] * P[0][0] + X[1][1] * P[1][0]; d = X[1][0] * P[0][1] + X[1][1] * P[1][1]
    tr = a + d; det = a * d - b * cc
    disc = math.sqrt(max(tr * tr / 4 - det, 0.0))
    l1, l2 = tr / 2 + disc, tr / 2 - disc
    return g(nQ) + g(nS) - g(math.sqrt(max(l1, 1.0))) - g(math.sqrt(max(l2, 1.0)))


A_ = [0, 1]; B_ = [2, 4]


class State:
    """blocks of the 7-mode state at (eta, x) needed for every readout."""
    def __init__(self, eta, x, y, nb, r):
        X, P = I_XP(eta, x, y, nb, r)
        self.X, self.P = X, P
        ix = np.ix_
        self.XA, self.PA = X[ix(A_, A_)], P[ix(A_, A_)]
        self.XB, self.PB = X[ix(B_, B_)], P[ix(B_, B_)]
        self.Cx, self.Cp = X[ix(A_, B_)], P[ix(A_, B_)]

    def d_pair(self, c):
        v = np.array([1.0, -c]); u = np.array([1.0, 1.0 / c])
        cx = self.Cx @ v; cp = self.Cp @ u
        Xc = self.XA - np.outer(cx, cx) / (v @ self.XB @ v)
        Pc = self.PA - np.outer(cp, cp) / (u @ self.PB @ u)
        return mi2(Xc.tolist(), Pc.tolist())

    def d_het(self):
        I2 = np.eye(2)
        Xc = self.XA - self.Cx @ np.linalg.solve(self.XB + I2, self.Cx.T)
        Pc = self.PA - self.Cp @ np.linalg.solve(self.PB + I2, self.Cp.T)
        return mi2(Xc.tolist(), Pc.tolist())

    def d_q(self):
        X, P = self.X, self.P
        e = lambda m: ent(X[np.ix_(m, m)], P[np.ix_(m, m)])
        return e([0, 2, 4]) + e([1, 2, 4]) - e([2, 4]) - e([0, 1, 2, 4])


def I0(eta, nb, r=0.5):
    X, P = I_XP(eta, 0.0, 0.0, nb, r)
    return mi2(X[:2, :2].tolist(), P[:2, :2].tolist())


def golden(fn, a, b, tol, it=200):
    gr = (math.sqrt(5) - 1) / 2
    c, d = b - gr * (b - a), a + gr * (b - a)
    fc, fd = fn(c), fn(d)
    for _ in range(it):
        if b - a < tol: break
        if fc < fd: b, d, fd = d, c, fc; c = b - gr * (b - a); fc = fn(c)
        else: a, c, fc = c, d, fd; d = a + gr * (b - a); fd = fn(d)
    xm = (a + b) / 2
    return fn(xm), xm


def bisect(fn, a, b, tol):
    fa = fn(a)
    for _ in range(300):
        if b - a < tol: break
        m = (a + b) / 2; fm = fn(m)
        if (fm <= 0) == (fa <= 0): a, fa = m, fm
        else: b = m
    return (a + b) / 2


XG = [0.0, 1e-6, 1e-5, 1e-4, 1e-3, 3e-3, 0.01, 0.03] + [i / 20 for i in range(1, 21)]
LCG = [-4 + 8 * i / 32 for i in range(33)]


def gridmin(fn, grid, tol):
    vals = [fn(t) for t in grid]
    i = min(range(len(grid)), key=lambda j: vals[j])
    lo, hi = grid[max(i - 1, 0)], grid[min(i + 1, len(grid) - 1)]
    v, tm = golden(fn, lo, hi, tol * max(hi - lo, 1e-12))
    if vals[i] <= v: v, tm = vals[i], grid[i]
    return v, tm


def d_kind(kind, eta, x, y, nb, r, c=None):
    st = State(eta, x, y, nb, r)
    if kind == "q": return st.d_q() if x > 0 else I0(eta, nb, r), None
    if kind == "het": return st.d_het(), None
    if kind == "bell": return st.d_pair(1.0), 1.0
    if kind == "pair":
        if c is not None: return st.d_pair(c), c
        v, lc = gridmin(lambda t: st.d_pair(math.exp(t)), LCG, 1e-6)
        return v, math.exp(lc)
    raise ValueError(kind)


def m_kind(kind, eta, y, nb, r):
    """min over x (and c for pair). Returns (delta_min, x*, c*)."""
    memo = {}
    def f(x):
        if x not in memo: memo[x] = d_kind(kind, eta, x, y, nb, r)
        return memo[x][0]
    v, xm = gridmin(f, XG, 1e-7)
    return v, xm, (memo[xm][1] if xm in memo else d_kind(kind, eta, xm, y, nb, r)[1])


def eta_empty(nb, r=0.5):
    return bisect(lambda e: I0(e, nb, r) - EPS, 1e-6, 1 - 1e-12, 1e-14)


def gain(kind, y, nb, r=0.5, rtol=1e-8):
    e0 = eta_empty(nb, r)
    m0 = m_kind(kind, e0, y, nb, r)
    if m0[0] >= EPS - 1e-11:
        return dict(G=0.0, e0=e0, es=e0, x=m0[1], c=m0[2], m0=m0[0])
    a = e0; b = e0
    mf = lambda e: m_kind(kind, e, y, nb, r)[0]
    while True:
        b = b + (1 - b) / 3
        if mf(b) > EPS or b > 1 - 1e-9: break
        a = b
    es = bisect(lambda e: mf(e) - EPS, a, b, rtol * e0)
    mm = m_kind(kind, es * (1 - 1e-7), y, nb, r)
    return dict(G=es / e0 - 1, e0=e0, es=es, x=mm[1], c=mm[2], m0=m0[0])
