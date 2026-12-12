"""
Independent spot-check of addendum F's headline numbers. Imports nothing from the addendum's code.
Different route: none of these states has x-p correlations, so each is a pair (X, P) of n x n covariance blocks,
beam splitters act as the same rotation on both, and symplectic eigenvalues of a subset are sqrt(eig(X_sub P_sub)).
Modes: 0 Q, 1 S, 2 F, 3 Fbar, 4 R_F, 5 R_Fbar (R = purifiers of the thermal modes).
"""
import numpy as np
from scipy.optimize import brentq, minimize_scalar

def h(nu):
    nu = max(nu, 1.0)
    if nu - 1 < 1e-13: return 0.0
    a, b = (nu + 1) / 2, (nu - 1) / 2
    return a * np.log2(a) - b * np.log2(b)

def ent(X, P, m):
    if not m: return 0.0
    m = list(m)
    ev = np.linalg.eigvals(X[np.ix_(m, m)] @ P[np.ix_(m, m)]).real
    return sum(h(np.sqrt(max(e, 1.0))) for e in ev)

def cmi(X, P, C):
    C = list(C)
    return ent(X, P, [0] + C) + ent(X, P, [1] + C) - ent(X, P, C) - ent(X, P, [0, 1] + C)

def build(r, eta, wF, nb):
    c = np.cosh(2 * r); s = np.sinh(2 * r); t = 2 * nb + 1; u = np.sqrt(t * t - 1)
    X = np.eye(6); P = np.eye(6)
    for (i, j, cc, ss) in ((0, 1, c, s), (2, 4, t, u), (3, 5, t, u)):
        X[i, i] = X[j, j] = P[i, i] = P[j, j] = cc
        X[i, j] = X[j, i] = ss; P[i, j] = P[j, i] = -ss
    wFb = 1 - eta - wF
    for (j, tau) in ((3, 1 - wFb), (2, eta / (1 - wFb) if wFb < 1 else 1.0)):
        tau = min(max(tau, 0.0), 1.0)
        B = np.eye(6); a, b = np.sqrt(tau), np.sqrt(1 - tau)
        B[1, 1] = a; B[j, j] = a; B[1, j] = b; B[j, 1] = -b
        X = B @ X @ B.T; P = B @ P @ B.T
    return X, P

r = 0.5
print("defect vs share of lost light held by F (eta = 0.03); addendum D3 rows:")
for nb, ref in ((0.0, "0.0866 0.0499 0.0866"), (0.5, "0.0226 0.0419 0.2142"), (2.0, "0.0091 0.0248 0.4379")):
    vals = [cmi(*build(r, 0.03, x * 0.97, nb), [2]) for x in (0, 0.5, 1.0)]
    print(f"  nbar {nb}: share 0, 0.5, 1 -> " + " ".join(f"{v:.4f}" for v in vals) + f"   (addendum: {ref})")

print("eta*_empty (I(Q:S') = 0.05) and whether any share beats holding nothing there:")
for nb, ref in ((0.0, 0.0160), (0.5, 0.0651), (1.0, 0.0954), (2.0, 0.1486)):
    ee = brentq(lambda e: cmi(*build(r, e, 0.0, nb), []) - 0.05, 1e-4, 0.9)
    eta_t = ee * 1.02          # just above: does any division screen?
    best = min(cmi(*build(r, eta_t, x * (1 - eta_t), nb), [2]) for x in np.linspace(0, 1, 401))
    print(f"  nbar {nb}: eta*_empty = {ee:.4f} (addendum {ref});  2% above it, smallest defect over 401 shares = {best:.4f} "
          f"({'a fragment screens' if best <= 0.05 else 'nothing screens'})")

print("fragments holding their purifiers (addendum D4: 0.1732, 0.3012, 0.4795):")
for nb, ep in ((0.5, 0.1732), (1.0, 0.3012), (2.0, 0.4795)):
    fn = lambda x: cmi(*build(r, ep, x * (1 - ep), nb), [2, 4])
    res = minimize_scalar(fn, bounds=(0.01, 0.99), method="bounded", options={"xatol": 1e-9})
    print(f"  nbar {nb}: at eta = {ep}, smallest delta(F R_F) = {res.fun:.4f} at share {res.x:.3f}")

print("F4: p readout on the whole QND environment restores 2 f(c). X/P route, N = 3, g = (0.4, 1.1, 2.0):")
c = np.cosh(1.0); s = np.sinh(1.0); gs = np.array([0.4, 1.1, 2.0])
X = np.eye(5); P = np.eye(5); X[:2, :2] = [[c, s], [s, c]]; P[:2, :2] = [[c, -s], [-s, c]]
Mx = np.eye(5); Mp = np.eye(5)
for j, g in enumerate(gs): Mx[2 + j, 1] = g; Mp[1, 2 + j] = -g
X = Mx @ X @ Mx.T; P = Mp @ P @ Mp.T
E = [2, 3, 4]
Pc = P[:2, :2] - P[:2, E] @ np.linalg.solve(P[np.ix_(E, E)], P[E, :2])     # condition p-block on p_E
Xc = X[:2, :2]      # no x-p correlations, so a p readout leaves the Q-S x-block at its marginal value
S_Q = h(np.sqrt(Xc[0, 0] * Pc[0, 0])); S_S = h(np.sqrt(Xc[1, 1] * Pc[1, 1]))
S_QS = sum(h(np.sqrt(max(e, 1.0))) for e in np.linalg.eigvals(Xc @ Pc).real)
print(f"  T_p(all) = {S_Q + S_S - S_QS:.10f}   2 f(c) = {2 * h(c):.10f}")
