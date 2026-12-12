"""
Addendum I independent spot-check. Imports none of own_purifier.py, own_purifier_diag.py or gauss_core.py.
Route: separate x and p covariance blocks (every map here is a real passive transformation, so x and p never mix);
squared symplectic eigenvalues of a subset are the eigenvalues of X_A P_A; natural-log entropies converted to bits;
thresholds by brentq in eta; the minimum over the light share by a hand-written golden-section search after a
201-point scan.
python3 indep_i.py
"""
import numpy as np
from scipy.optimize import brentq

R, EPS = 0.5, 0.05
NM = 7   # Q S EF EFb RF RFb A


def g(nu):
    nu = np.maximum(nu, 1.0)
    p, m = (nu + 1) / 2, (nu - 1) / 2
    out = p * np.log(p)
    nz = m > 1e-300
    out[nz] -= m[nz] * np.log(m[nz])
    return out / np.log(2)


def blocks(eta, x, y, nb, order):
    c = np.cosh(2 * R); s = np.sinh(2 * R); a = 2 * nb + 1; b = np.sqrt(a * a - 1)
    X = np.eye(NM); P = np.eye(NM)
    X[0, 0] = X[1, 1] = P[0, 0] = P[1, 1] = c
    X[0, 1] = X[1, 0] = s; P[0, 1] = P[1, 0] = -s
    for e, rr in ((2, 4), (3, 5)):
        X[e, e] = X[rr, rr] = P[e, e] = P[rr, rr] = a
        X[e, rr] = X[rr, e] = b; P[e, rr] = P[rr, e] = -b
    wF, wFb = x * (1 - eta), (1 - x) * (1 - eta)
    seq = [(3, 1 - wFb), (2, None)] if order == "last" else [(2, 1 - wF), (3, None)]
    t1 = seq[0][1]
    taus = [(seq[0][0], t1), (seq[1][0], eta / t1 if t1 > 0 else 1.0)]
    for env, t in taus:
        t = min(max(t, 0.0), 1.0)
        B = np.eye(NM); B[1, 1] = B[env, env] = np.sqrt(t); B[1, env] = np.sqrt(1 - t); B[env, 1] = -np.sqrt(1 - t)
        X = B @ X @ B.T; P = B @ P @ B.T
    B = np.eye(NM); B[4, 4] = B[6, 6] = np.sqrt(y); B[4, 6] = np.sqrt(1 - y); B[6, 4] = -np.sqrt(1 - y)
    return B @ X @ B.T, B @ P @ B.T


def H(XP, modes):
    X, P = XP
    if not modes: return 0.0
    ix = np.ix_(modes, modes)
    ev = np.linalg.eigvals(X[ix] @ P[ix]).real
    return float(g(np.sqrt(np.maximum(ev, 1.0))).sum())


def cmi(XP, A, B, C):
    return H(XP, A + C) + H(XP, B + C) - H(XP, C) - H(XP, A + B + C)


def dl(eta, x, y, nb, order="last"): return cmi(blocks(eta, x, y, nb, order), [0], [1], [2, 4])


def mn(eta, y, nb, order="last"):
    xs = np.linspace(0, 1, 201)
    v = np.array([dl(eta, x, y, nb, order) for x in xs])
    i = int(v.argmin()); lo, hi = xs[max(i - 1, 0)], xs[min(i + 1, 200)]
    gr = (np.sqrt(5) - 1) / 2
    for _ in range(60):
        c1, c2 = hi - gr * (hi - lo), lo + gr * (hi - lo)
        if dl(eta, c1, y, nb, order) < dl(eta, c2, y, nb, order): hi = c2
        else: lo = c1
    xm = (lo + hi) / 2; vm = dl(eta, xm, y, nb, order)
    return (vm, xm) if vm < v[i] else (v[i], xs[i])


def i0(eta, nb): return H(blocks(eta, 0, 0, nb, "last"), [0]) + H(blocks(eta, 0, 0, nb, "last"), [1]) - H(blocks(eta, 0, 0, nb, "last"), [0, 1])


def eany(y, nb, order="last", lo=0.01, hi=0.9):
    return brentq(lambda e: mn(e, y, nb, order)[0] - EPS, lo, hi, xtol=1e-7)


print("light only, eta 0.03, nbar 0.5, x = 0, 0.5, 1:", " ".join(f"{dl(0.03, x, 0.0, 0.5):.4f}" for x in (0, .5, 1)))
print("purifier only x = 1, y = 1, eta 0.03, nbar 0.5:", f"{cmi(blocks(0.03, 1, 1, 0.5, 'last'), [0], [1], [4]):.4f}")
EE = {}
for nb in (0.5, 1.0, 2.0):
    EE[nb] = brentq(lambda e: i0(e, nb) - EPS, 1e-3, 0.9, xtol=1e-12)
    a_l = eany(1.0, nb); a_f = eany(1.0, nb, "first")
    e1 = 1.01 * EE[nb]
    yc = brentq(lambda y: mn(e1, y, nb)[0] - EPS, 1e-3, 0.5, xtol=1e-6)
    print(f"nbar {nb}: eta*_empty {EE[nb]:.4f}; y = 1: F last {a_l:.4f} (share {mn(a_l, 1.0, nb)[1]:.3f}), "
          f"F first {a_f:.4f} (share {mn(a_f, 1.0, nb, 'first')[1]:.3f}); y_c (F last) {yc:.4f}")
for nb, y in ((0.5, 0.5), (1.0, 0.5), (0.5, 0.3)):
    print(f"E1 spot: nbar {nb}, y {y}: ratio F last {eany(y, nb) / EE[nb]:.3f}, F first {eany(y, nb, 'first') / EE[nb]:.3f}")
rng = np.random.default_rng(3); w = np.inf
for _ in range(300):
    nb, eta, x, y = rng.uniform(0.05, 3), rng.uniform(0.01, 0.5), rng.uniform(0, 1), rng.uniform(0, 1)
    XP = blocks(eta, x, y, nb, "last")
    w = min(w, cmi(XP, [0], [1], [4]) - (H(XP, [0]) + H(XP, [1]) - H(XP, [0, 1])))
print(f"I3 spot: 300 random points, min(deltaR - I0) = {w:+.1e}")
