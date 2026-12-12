"""
Independent spot-check of addendum G. Imports nothing from the addendum's code.
Route: separate x and p covariance blocks (no x-p correlations anywhere), symplectic eigenvalues from eig(X_sub P_sub).
The private-noise model is built from the vacuum-loss state plus noise variances written out by formula:
(1 - eta) on S' and x*eta + (1 - x) on F, times 2 nbar. Modes: 0 Q, 1 S', 2 F, 3 Fbar.
"""
import numpy as np
from scipy.optimize import brentq

def h(nu):
    nu = max(nu, 1.0)
    if nu - 1 < 1e-13: return 0.0
    a, b = (nu + 1) / 2, (nu - 1) / 2
    return a * np.log2(a) - b * np.log2(b)

def ent(X, P, m):
    if not m: return 0.0
    ev = np.linalg.eigvals(X[np.ix_(m, m)] @ P[np.ix_(m, m)]).real
    return sum(h(np.sqrt(max(e, 1.0))) for e in ev)

def cmi(X, P, C):
    return ent(X, P, [0] + C) + ent(X, P, [1] + C) - ent(X, P, C) - ent(X, P, [0, 1] + C)

def lossy(r, eta, x, env_var):
    c, s = np.cosh(2 * r), np.sinh(2 * r)
    X = env_var * np.eye(4); P = env_var * np.eye(4)
    X[:2, :2] = [[c, s], [s, c]]; P[:2, :2] = [[c, -s], [-s, c]]
    wF = x * (1 - eta); wFb = 1 - eta - wF
    for j, tau in ((3, 1 - wFb), (2, eta / (1 - wFb) if wFb < 1 else 1.0)):
        tau = min(max(tau, 0.0), 1.0)
        B = np.eye(4); a, b = np.sqrt(tau), np.sqrt(1 - tau)
        B[1, 1] = a; B[j, j] = a; B[1, j] = b; B[j, 1] = -b
        X = B @ X @ B.T; P = B @ P @ B.T
    return X, P

def shared(r, eta, x, nb): return lossy(r, eta, x, 2 * nb + 1)

def private(r, eta, x, nb, on_S=True, on_F=True):
    X, P = lossy(r, eta, x, 1.0)
    X, P = X.copy(), P.copy()
    if on_S: X[1, 1] += 2 * nb * (1 - eta); P[1, 1] += 2 * nb * (1 - eta)
    if on_F: X[2, 2] += 2 * nb * (x * eta + 1 - x); P[2, 2] += 2 * nb * (x * eta + 1 - x)
    return X, P

r = 0.5
print("defect at eta = 0.03 (noise_key.py table: shared 0.0419, 0.2142 / private 0.0228, 0.0400 at nbar 0.5; private 0.0093, 0.0152 at nbar 2)")
for nb in (0.5, 2.0):
    print(f"  nbar {nb}: shared x = 0.5, 1: {cmi(*shared(r, 0.03, 0.5, nb), [2]):.4f}, {cmi(*shared(r, 0.03, 1.0, nb), [2]):.4f}   "
          f"private x = 0.5, 1: {cmi(*private(r, 0.03, 0.5, nb), [2]):.4f}, {cmi(*private(r, 0.03, 1.0, nb), [2]):.4f}")
i0 = cmi(*shared(r, 0.03, 0.0, 0.5), [])
jp = cmi(*private(r, 0.03, 1.0, 0.5), [2]) - i0; js = cmi(*shared(r, 0.03, 1.0, 0.5), [2]) - i0
print(f"K5, nbar 0.5: J_pr(1) = {jp:+.4f}, J_sh(1) = {js:+.4f}, share due to sharing {1 - jp / js:.1%}   (noise_key.py: 91.0%)")
jp_s = cmi(*private(r, 0.03, 1.0, 0.5, on_F=False), [2]) - i0
print(f"E3, noise on S' only, x = 1: J = {jp_s:+.4f}   (noise_key_diag.py: +0.0217)")

print("K2, nbar 0.5: private-noise threshold (noise_key_diag.py: eta*_empty 0.065051, eta*_any 0.065396, ratio 1.00531, share 0.237)")
ee = brentq(lambda e: cmi(*shared(r, e, 0.0, 0.5), []) - 0.05, 1e-3, 0.5, xtol=1e-13)
xs = np.linspace(0, 1, 2001)
mmin = lambda e: min((cmi(*private(r, e, x, 0.5), [2]), x) for x in xs)
ea = brentq(lambda e: mmin(e)[0] - 0.05, ee * 0.999, ee * 1.05, xtol=1e-9)
print(f"  eta*_empty = {ee:.6f}   eta*_any,private = {ea:.6f}   ratio {ea / ee:.5f}   best share {mmin(ea)[1]:.3f}")
for nb in (1.0, 2.0):
    ee = brentq(lambda e: cmi(*shared(r, e, 0.0, nb), []) - 0.05, 1e-3, 0.5, xtol=1e-13)
    best = min(cmi(*private(r, ee * 1.001, x, nb), [2]) for x in np.linspace(0, 1, 401))
    print(f"  nbar {nb}: 0.1% above eta*_empty = {ee:.6f}, smallest private-noise defect over 401 shares = {best:.5f} "
          f"({'screens' if best <= 0.05 else 'nothing screens'})")

print("K3 spot check, D = shared - private >= 0 on 2,000 random (r, eta, nbar, x):")
rng = np.random.default_rng(3); worst = np.inf
for _ in range(2000):
    rr, e, nb, x = rng.uniform(0.1, 1.5), rng.uniform(0.005, 0.99), rng.uniform(0, 3), rng.uniform(0, 1)
    worst = min(worst, cmi(*shared(rr, e, x, nb), [2]) - cmi(*private(rr, e, x, nb), [2]))
print(f"  smallest D = {worst:+.2e} bits")
