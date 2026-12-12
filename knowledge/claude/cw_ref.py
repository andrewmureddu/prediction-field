"""Verbatim functions g, X_of, ent, delta, I0, best, eta_empty, eta_any from the project file claude/copy_worth.py
(addendum H), so that check J0b compares against the registered implementation."""
import numpy as np
from scipy.optimize import minimize_scalar, brentq

EPS = 0.05


def g(nu):
    nu = max(nu, 1.0)
    t = (nu - 1) / 2
    return (1 + t) * np.log2(1 + t) - (t * np.log2(t) if t > 0 else 0.0)


def X_of(eta, x, r, nb, cov="bs"):
    c = np.cosh(2 * r); s = np.sqrt(c * c - 1)
    w = x * (1 - eta); nu = 2 * nb * (1 - eta)
    sf = np.sqrt(eta * w) * ((c - 1) if cov == "bs" else c)
    return np.array([[c, np.sqrt(eta) * s, np.sqrt(w) * s],
                     [np.sqrt(eta) * s, 1 + eta * (c - 1) + nu, sf],
                     [np.sqrt(w) * s, sf, 1 + w * (c - 1)]])


def ent(X, modes, third_is_one=False):
    W = X[np.ix_(modes, modes)]
    D = np.diag([-1.0 if m == 0 else 1.0 for m in modes])
    K = W @ D @ W @ D
    if len(modes) == 1:
        return g(W[0, 0])
    t, d = np.trace(K), np.linalg.det(K)
    if len(modes) == 3:
        if not third_is_one: raise ValueError
        t -= 1.0
    disc = max(t * t - 4 * d, 0.0)
    l1, l2 = (t + np.sqrt(disc)) / 2, (t - np.sqrt(disc)) / 2
    return g(np.sqrt(max(l1, 1))) + g(np.sqrt(max(l2, 1)))


def delta(eta, x, r=0.5, nb=0.0, cov="bs"):
    X = X_of(eta, x, r, nb, cov)
    if x <= 0:
        return ent(X, [0]) + ent(X, [1]) - ent(X, [0, 1])
    return ent(X, [0, 2]) + ent(X, [1, 2]) - ent(X, [2]) - ent(X, [0, 1, 2], third_is_one=True)


def I0(eta, r, nb): return delta(eta, 0.0, r, nb)


XS = np.linspace(0, 1, 201)


def best(eta, r, nb, cov="bs"):
    fn = lambda x: delta(eta, x, r, nb, cov)
    vals = np.array([fn(x) for x in XS])
    i = int(np.argmin(vals))
    lo, hi = XS[max(i - 1, 0)], XS[min(i + 1, len(XS) - 1)]
    res = minimize_scalar(fn, bounds=(lo, hi), method="bounded", options={"xatol": 1e-12})
    return (res.fun, res.x) if res.fun < vals[i] else (vals[i], XS[i])


def eta_empty(r, nb):
    return brentq(lambda e: I0(e, r, nb) - EPS, 1e-6, 1 - 1e-9, xtol=1e-14)


def eta_any(r, nb):
    e0 = eta_empty(r, nb)
    a, b = e0, min(1 - 1e-9, e0 * 3)
    while best(b, r, nb)[0] <= EPS and b < 1 - 1e-6:
        a, b = b, min(1 - 1e-9, b + (1 - b) / 2)
    root = brentq(lambda e: best(e, r, nb)[0] - EPS, a, b, xtol=1e-13) if best(a, r, nb)[0] <= EPS < best(b, r, nb)[0] else a
    return e0, root, best(root, r, nb)[1]
