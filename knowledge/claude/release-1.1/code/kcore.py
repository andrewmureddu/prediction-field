"""
Addendum K core: the H model (S'-only noise) with the fragment F replaced by a Gaussian measurement record of it,
and the I model with (F, R_F^y) heterodyned. Predictions: claude/predictions_gauss_k.md (sha256 536fe7b82a23faad...,
frozen 2026-11-21 07:50 UTC).

Every state here is phase-insensitive: x block X, p block P, no x-p cross terms. A Gaussian measurement of modes B
with seed covariance diag(zx, zp) per mode (heterodyne zx = zp = 1; general-dyne zx = z, zp = 1/z; x-homodyne z -> 0)
leaves A in the Gaussian state X_A - C_x (X_B + zx)^-1 C_x^T, P_A - C_p (P_B + zp)^-1 C_p^T, whatever the outcome.
delta_M = I(Q:S') of that conditional state. mpmath throughout (dps set by caller).
"""
import mpmath as mp

mp.mp.dps = 40
EPS = mp.mpf("0.05")
R0 = mp.mpf("0.5")


def g(lam):
    lam = mp.re(lam)
    t = (lam - 1) / 2
    if t <= 0: return mp.mpf(0)
    return ((1 + t) * mp.log(1 + t) - t * mp.log(t)) / mp.log(2)


def sub(M, rows, cols=None):
    cols = rows if cols is None else cols
    return mp.matrix([[M[i, j] for j in cols] for i in rows])


def spec(Xa, Pa):
    n = Xa.rows
    if n == 1: return [mp.sqrt(Xa[0, 0] * Pa[0, 0])]
    L = mp.cholesky(Xa)
    ev = mp.eigsy(L.T * Pa * L, eigvals_only=True)
    return sorted(mp.sqrt(max(e, mp.mpf(0))) for e in ev)


def ent(Xa, Pa): return mp.fsum(g(l) for l in spec(Xa, Pa))


def mi(Xa, Pa, A, B):
    """I(A:B) for index lists into the (already reduced) matrices."""
    AB = A + B
    return ent(sub(Xa, A), sub(Pa, A)) + ent(sub(Xa, B), sub(Pa, B)) - ent(sub(Xa, AB), sub(Pa, AB))


def condition(X, P, A, B, zx, zp):
    XA, PA = sub(X, A), sub(P, A)
    Cx, Cp = sub(X, A, B), sub(P, A, B)
    XB, PB = sub(X, B), sub(P, B)
    n = len(B)
    XB = XB + mp.eye(n) * zx; PB = PB + mp.eye(n) * zp
    return XA - Cx * mp.inverse(XB) * Cx.T, PA - Cp * mp.inverse(PB) * Cp.T


# ------------------------------------------------------------------ H model
def H_XP(eta, x, nb, r=R0, nu=None):
    eta, x, nb = mp.mpf(eta), mp.mpf(x), mp.mpf(nb)
    c = mp.cosh(2 * r); s = mp.sqrt(c * c - 1)
    w = x * (1 - eta)
    if nu is None: nu = 2 * nb * (1 - eta)
    sf = mp.sqrt(eta * w) * (c - 1)
    X = mp.matrix([[c, mp.sqrt(eta) * s, mp.sqrt(w) * s],
                   [mp.sqrt(eta) * s, 1 + eta * (c - 1) + nu, sf],
                   [mp.sqrt(w) * s, sf, 1 + w * (c - 1)]])
    D = mp.diag([-1, 1, 1])
    return X, D * X * D


def H_I0(eta, nb, r=R0):
    X, P = H_XP(eta, 0, nb, r)
    return mi(X, P, [0], [1])


def H_delta_q(eta, x, nb, r=R0):
    """quantum CMI I(Q:S'|F) (H's delta)."""
    X, P = H_XP(eta, x, nb, r)
    if x == 0: return mi(X, P, [0], [1])
    e = lambda m: ent(sub(X, m), sub(P, m))
    return e([0, 2]) + e([1, 2]) - e([2]) - e([0, 1, 2])


def H_delta_M(eta, x, nb, zx=1, zp=1, r=R0):
    """I(Q:S'|record of F), record = Gaussian measurement with seed diag(zx, zp)."""
    X, P = H_XP(eta, x, nb, r)
    Xc, Pc = condition(X, P, [0, 1], [2], mp.mpf(zx), mp.mpf(zp))
    return mi(Xc, Pc, [0], [1])


def H_cond_spec(eta, x, nb, zx=1, zp=1, r=R0):
    X, P = H_XP(eta, x, nb, r)
    Xc, Pc = condition(X, P, [0, 1], [2], mp.mpf(zx), mp.mpf(zp))
    return spec(Xc, Pc)


# ------------------------------------------------------------------ minimisers and thresholds
def golden(fn, a, b, tol, it=400):
    gr = (mp.sqrt(5) - 1) / 2
    c, d = b - gr * (b - a), a + gr * (b - a)
    fc, fd = fn(c), fn(d)
    for _ in range(it):
        if b - a < tol: break
        if fc < fd: b, d, fd = d, c, fc; c = b - gr * (b - a); fc = fn(c)
        else: a, c, fc = c, d, fd; d = a + gr * (b - a); fd = fn(d)
    xm = (a + b) / 2
    return fn(xm), xm


def minx(fn, ngrid=41, tol=None):
    """global min over x in [0, 1]: grid, then golden in the bracketing cell; endpoints compared."""
    tol = tol or mp.mpf(10) ** (-(mp.mp.dps // 2) + 2)
    xs = [mp.mpf(i) / (ngrid - 1) for i in range(ngrid)]
    vals = [fn(x) for x in xs]
    i = min(range(ngrid), key=lambda k: vals[k])
    lo, hi = xs[max(i - 1, 0)], xs[min(i + 1, ngrid - 1)]
    v, xm = golden(fn, lo, hi, tol)
    for xe, ve in ((xs[0], vals[0]), (xs[-1], vals[-1])):
        if ve <= v: v, xm = ve, xe
    return v, xm


def root_bisect(fn, a, b, tol):
    fa = fn(a)
    for _ in range(400):
        if b - a < tol: break
        mid = (a + b) / 2
        fm = fn(mid)
        if (fm <= 0) == (fa <= 0): a, fa = mid, fm
        else: b = mid
    return (a + b) / 2


def H_eta_empty(nb, r=R0, tol=None):
    tol = tol or mp.mpf(10) ** (-mp.mp.dps + 6)
    return root_bisect(lambda e: H_I0(e, nb, r) - EPS, mp.mpf("1e-6"), mp.mpf(1) - mp.mpf("1e-12"), tol)


def H_eta_star(mfun, e_lo, tol):
    """sup{eta : mfun(eta) <= eps}, assuming the screened set is an interval [0, eta*]; e_lo screened."""
    a = mp.mpf(e_lo)
    assert mfun(a) <= EPS
    b = a
    while True:
        b = b + (1 - b) / 3
        if mfun(b) > EPS or b > 1 - mp.mpf("1e-9"): break
        a = b
    return root_bisect(lambda e: mfun(e) - EPS, a, b, tol)


# ------------------------------------------------------------------ I model (F-last order), as onset_core.I_XP
def _bs(n, i, j, tau):
    M = mp.eye(n)
    tau = min(max(mp.re(tau), mp.mpf(0)), mp.mpf(1))
    a, b = mp.sqrt(tau), mp.sqrt(1 - tau)
    M[i, i] = a; M[j, j] = a; M[i, j] = b; M[j, i] = -b
    return M


def I_XP(eta, x, y, nb, r=R0):
    eta, x, y, nb = mp.mpf(eta), mp.mpf(x), mp.mpf(y), mp.mpf(nb)
    c = mp.cosh(2 * r); s = mp.sqrt(c * c - 1)
    a = 2 * nb + 1; sa = mp.sqrt(a * a - 1)
    X = mp.eye(7); P = mp.eye(7)
    X[0, 0] = X[1, 1] = P[0, 0] = P[1, 1] = c
    X[0, 1] = X[1, 0] = s; P[0, 1] = P[1, 0] = -s
    for e, rr in ((2, 4), (3, 5)):
        X[e, e] = X[rr, rr] = P[e, e] = P[rr, rr] = a
        X[e, rr] = X[rr, e] = sa; P[e, rr] = P[rr, e] = -sa
    wFb = (1 - x) * (1 - eta)
    t1 = 1 - wFb
    for (i, j, tau) in ((1, 3, t1), (1, 2, eta / t1), (4, 6, y)):
        M = _bs(7, i, j, tau)
        X = M * X * M.T; P = M * P * M.T
    return X, P


def I_I0(eta, nb, r=R0):
    X, P = I_XP(eta, 0, 0, nb, r)
    return mi(X, P, [0], [1])


def I_delta_het(eta, x, y, nb, r=R0):
    X, P = I_XP(eta, x, y, nb, r)
    Xc, Pc = condition(X, P, [0, 1], [2, 4], 1, 1)
    return mi(Xc, Pc, [0], [1])


def I_delta_q(eta, x, y, nb, r=R0):
    X, P = I_XP(eta, x, y, nb, r)
    e = lambda m: ent(sub(X, m), sub(P, m))
    return e([0, 2, 4]) + e([1, 2, 4]) - e([2, 4]) - e([0, 1, 2, 4])
