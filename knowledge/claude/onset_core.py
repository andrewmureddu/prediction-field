"""
Addendum J: high-precision (mpmath) versions of the H model (S'-only noise) and the I model (light plus a share y of
the fragment's own purifier, F-last order). Entropies in bits. Symplectic eigenvalues from eig(X_A P_A).
"""
import mpmath as mp

mp.mp.dps = 50
EPS = mp.mpf("0.05")


def g(lam):
    lam = mp.re(lam)
    t = (lam - 1) / 2
    if t <= 0: return mp.mpf(0)
    return ((1 + t) * mp.log(1 + t) - t * mp.log(t)) / mp.log(2)


def spec(X, P, modes):
    """symplectic eigenvalues of the subset (phase-insensitive covariance: x block X, p block P)."""
    Xa = mp.matrix([[X[i, j] for j in modes] for i in modes])
    Pa = mp.matrix([[P[i, j] for j in modes] for i in modes])
    if len(modes) == 1:
        return [mp.sqrt(Xa[0, 0] * Pa[0, 0])]
    L = mp.cholesky(Xa)
    ev = mp.eigsy(L.T * Pa * L, eigvals_only=True)   # symmetric similar of X_A P_A
    return sorted(mp.sqrt(max(e, mp.mpf(0))) for e in ev)


def ent(X, P, modes): return mp.fsum(g(l) for l in spec(X, P, modes))


# ------------------------------------------------------------------ H model
def H_XP(eta, x, nb, r=mp.mpf("0.5"), nu=None):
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


def H_delta(eta, x, nb, r=mp.mpf("0.5"), nu=None):
    X, P = H_XP(eta, x, nb, r, nu)
    if x == 0:
        return ent(X, P, [0]) + ent(X, P, [1]) - ent(X, P, [0, 1])
    return ent(X, P, [0, 2]) + ent(X, P, [1, 2]) - ent(X, P, [2]) - ent(X, P, [0, 1, 2])


def H_I0(eta, nb, r=mp.mpf("0.5")): return H_delta(eta, 0, nb, r)


def golden(fn, a, b, tol=mp.mpf("1e-22"), it=200):
    gr = (mp.sqrt(5) - 1) / 2
    c, d = b - gr * (b - a), a + gr * (b - a)
    fc, fd = fn(c), fn(d)
    for _ in range(it):
        if b - a < tol: break
        if fc < fd: b, d, fd = d, c, fc; c = b - gr * (b - a); fc = fn(c)
        else: a, c, fc = c, d, fd; d = a + gr * (b - a); fd = fn(d)
    xm = (a + b) / 2
    return fn(xm), xm


def H_best(eta, nb, r=mp.mpf("0.5"), x0=None, half=mp.mpf("0.02")):
    """min over x in [0, 1]; x0 a double-precision seed of the minimiser."""
    fn = lambda x: H_delta(eta, x, nb, r)
    lo, hi = max(mp.mpf(x0) - half, mp.mpf("1e-30")), min(mp.mpf(x0) + half, mp.mpf(1))
    v, xm = golden(fn, lo, hi)
    for xe in (mp.mpf(1),):
        ve = fn(xe)
        if ve < v: v, xm = ve, xe
    return v, xm


def H_eta_empty(nb, r=mp.mpf("0.5"), e0=0.03):
    return mp.findroot(lambda e: H_I0(e, nb, r) - EPS, mp.mpf(e0), tol=mp.mpf(10) ** (-mp.mp.dps + 8))


def H_eta_any(nb, r, e_seed, x_seed, tol=None):
    """secant on m(eta) - eps; the minimiser is re-located each step (golden around the previous one)."""
    state = {"x": mp.mpf(x_seed)}

    def fn(e):
        v, xm = H_best(e, nb, r, state["x"], half=mp.mpf("0.01"))
        state["x"] = xm
        return v - EPS
    root = mp.findroot(fn, (mp.mpf(e_seed), mp.mpf(e_seed) * (1 + mp.mpf("1e-6"))), solver="secant",
                       tol=tol or mp.mpf(10) ** (-mp.mp.dps + 12), maxsteps=60)
    return root, state["x"]


# ------------------------------------------------------------------ I model
def _bs(n, i, j, tau):
    M = mp.eye(n)
    tau = min(max(mp.re(tau), mp.mpf(0)), mp.mpf(1))   # x = 0 gives eta/t1 a rounding error above 1
    a, b = mp.sqrt(tau), mp.sqrt(1 - tau)
    M[i, i] = a; M[j, j] = a; M[i, j] = b; M[j, i] = -b
    return M


def I_XP(eta, x, y, nb, r=mp.mpf("0.5")):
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


def I_delta(eta, x, y, nb, r=mp.mpf("0.5")):
    X, P = I_XP(eta, x, y, nb, r)
    return ent(X, P, [0, 2, 4]) + ent(X, P, [1, 2, 4]) - ent(X, P, [2, 4]) - ent(X, P, [0, 1, 2, 4])


def I_I0(eta, nb, r=mp.mpf("0.5")):
    X, P = I_XP(eta, 0, 0, nb, r)
    return ent(X, P, [0]) + ent(X, P, [1]) - ent(X, P, [0, 1])


def I_eta_empty(nb, e0=0.09):
    e0 = mp.mpf(e0)
    return mp.findroot(lambda e: I_I0(e, nb) - EPS, (e0 * mp.mpf("0.9"), e0 * mp.mpf("1.1")), solver="anderson",
                       tol=mp.mpf(10) ** (-mp.mp.dps + 8))
