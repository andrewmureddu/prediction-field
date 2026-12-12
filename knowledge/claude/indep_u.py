"""Independent check for batch U. Imports nothing from batches K-U (no ocore, qcore, rcore, ucore).
Full 14x14 xxpp covariance of the 7-mode I model built from explicit symplectic matrices; entropies from
|eig(i Omega V)|; scipy minimisers. A seed sigma = S N S^T is realised physically: the symplectic S^-1 acts on
(F, R^y) inside the 7-mode state, then each output mode gets a noisy heterodyne (seed nu I) or is traced out
(nu = inf), in sequence. Usage: python3 indep_u.py <a|b>
 a: delta_mix at the saved U1/U2 optima (eta*_q), and a Powell re-optimisation from there
 b: the saved U3/U4/U5 optima: delta just below and just above the reported eta*_mix, and Powell from there
    just above (it should not get below eps if the reported threshold is right)
"""
import sys, math, time
import numpy as np
from scipy.optimize import minimize

EPS = 0.05
NM = 7
SMAX = 8.0
pr = lambda *a: print(*a, flush=True)


def gfun(nu):
    if nu <= 1 + 1e-13: return 0.0
    a, b = (nu + 1) / 2, (nu - 1) / 2
    return a * math.log2(a) - b * math.log2(b)


def Omega(n):
    return np.block([[np.zeros((n, n)), np.eye(n)], [-np.eye(n), np.zeros((n, n))]])


def entropy(V):
    n = V.shape[0] // 2
    ev = np.abs(np.linalg.eigvals(1j * Omega(n) @ V))
    ev = np.sort(ev)[::2]
    return sum(gfun(v) for v in ev)


def sub(V, modes):
    idx = list(modes) + [m + NM for m in modes]
    return V[np.ix_(idx, idx)]


def S_tms(i, j, r):
    S = np.eye(2 * NM); ch, sh = math.cosh(r), math.sinh(r)
    for (a, b, sg) in ((i, j, 1), (i + NM, j + NM, -1)):
        S[a, a] = S[b, b] = ch; S[a, b] = S[b, a] = sg * sh
    return S


def S_bs(i, j, tau):
    S = np.eye(2 * NM); t = math.sqrt(min(max(tau, 0), 1)); s = math.sqrt(1 - min(max(tau, 0), 1))
    for (a, b) in ((i, j), (i + NM, j + NM)):
        S[a, a] = S[b, b] = t; S[a, b] = s; S[b, a] = -s
    return S


def state(eta, x, y, nb, r):
    V = np.eye(2 * NM)
    ra = 0.5 * math.acosh(2 * nb + 1)
    for S in (S_tms(0, 1, r), S_tms(2, 4, ra), S_tms(3, 5, ra)):
        V = S @ V @ S.T
    t1 = 1 - (1 - x) * (1 - eta)
    for S in (S_bs(1, 3, t1), S_bs(1, 2, eta / t1), S_bs(4, 6, y)):
        V = S @ V @ S.T
    return V


def MI(V, A, B):
    return entropy(sub(V, A)) + entropy(sub(V, B)) - entropy(sub(V, A + B))


def cond_het(V, mode, nu):
    """noisy heterodyne of one mode (seed nu * I); nu = inf traces it out (no conditioning)."""
    idx = [mode, mode + NM]
    if math.isinf(nu): return V
    rest = [k for k in range(2 * NM) if k not in idx]
    VB = V[np.ix_(idx, idx)]; C = V[np.ix_(rest, idx)]
    W = V.copy()
    W[np.ix_(rest, rest)] = V[np.ix_(rest, rest)] - C @ np.linalg.solve(VB + nu * np.eye(2), C.T)
    W[np.ix_(rest, idx)] = 0; W[np.ix_(idx, rest)] = 0; W[np.ix_(idx, idx)] = np.eye(2)
    return W


# ---- the seed chart, re-implemented here (same convention as the batch's z vector) ----
def Ou(t, al, be, ph):
    U = np.array([[np.exp(1j * (ph + al)) * math.cos(t), np.exp(1j * (ph + be)) * math.sin(t)],
                  [-np.exp(1j * (ph - be)) * math.sin(t), np.exp(1j * (ph - al)) * math.cos(t)]])
    return np.block([[U.real, -U.imag], [U.imag, U.real]])


def S_of(z):
    k = z[5:11]
    A = np.array([[k[0], k[2]], [k[2], k[1]]]); B = np.array([[k[3], k[5]], [k[5], k[4]]])
    K = np.block([[A, B], [B, -A]])
    w, Q = np.linalg.eigh(K)
    lam = np.max(np.abs(w))
    if lam > SMAX: w = w * SMAX / lam
    return Ou(*z[1:5]) @ ((Q * np.exp(w)) @ Q.T)


def d_phys(z, eta, y, nb, r):
    x = math.sin(z[0]) ** 2
    V = state(eta, x, y, nb, r)
    Si = np.linalg.inv(S_of(z))           # numerical inverse, not the symplectic formula
    m = [2, 4]; idx = m + [k + NM for k in m]
    E = np.eye(2 * NM); E[np.ix_(idx, idx)] = Si
    V = E @ V @ E.T
    for mode, tau in ((2, z[11]), (4, z[12])):
        om = math.cos(tau) ** 2
        V = cond_het(V, mode, 1 / om if om > 1e-300 else math.inf)
    return MI(V, [0], [1])


sec = sys.argv[1]; T0 = time.time(); r = 0.5
pr(f"=== indep_u {sec} start {time.strftime('%H:%M:%S', time.gmtime())} UTC ===")

if sec == "a":
    for (nb, y) in ((0.03, 0.01), (0.06, 0.001)):
        a = np.load(f"u_opt_{nb}_{y}.npy"); z, eq, vrep = a[:-2], a[-2], a[-1]
        d0 = d_phys(z, eq, y, nb, r)
        pr(f"(n, y) = ({nb}, {y}): eta*_q = {eq:.10f}  delta_mix reported = {vrep:.10f}  physical route = {d0:.10f}  diff = {d0 - vrep:.2e}  margin = {d0 - EPS:+.4e}")
        res = minimize(lambda zz: d_phys(zz, eq, y, nb, r), z, method="Powell", options=dict(xtol=1e-9, ftol=1e-14, maxfev=6000))
        pr(f"   Powell from there: min delta = {res.fun:.10f}  margin = {res.fun - EPS:+.4e}  x = {math.sin(res.x[0]) ** 2:.5f}  omega = ({math.cos(res.x[11]) ** 2:.5f}, {math.cos(res.x[12]) ** 2:.5f})")

elif sec == "b":
    for (name, nb, y) in (("u3", 1.0, 0.005), ("u4", 0.06, 0.001), ("u5", 1.0, 1.0)):
        try:
            a = np.load(f"u_sup_{name}.npy"); src = "sup scan"
        except FileNotFoundError:
            try:
                a = np.load(f"u_gopt_{name}.npy"); src = "bisection"
            except FileNotFoundError:
                pr(f"{name}: no saved optimum"); continue
        pr(f"{name}: using the {src} optimum")
        z, es, G = a[:-2], a[-2], a[-1]
        lo, hi = d_phys(z, es * (1 - 1e-6), y, nb, r), d_phys(z, es * (1 + 1e-6), y, nb, r)
        pr(f"{name} (n, y) = ({nb}, {y}): reported G_mix = {G:.6e}, eta* = {es:.12f}; physical delta at eta*(1 -+ 1e-6) = {lo:.10f}, {hi:.10f}")
        res = minimize(lambda zz: d_phys(zz, es * (1 + 1e-6), y, nb, r), z, method="Powell", options=dict(xtol=1e-9, ftol=1e-14, maxfev=6000))
        pr(f"   Powell at eta*(1 + 1e-6) from the optimum: min delta = {res.fun:.10f}  ({'above' if res.fun > EPS else 'BELOW'} eps by {res.fun - EPS:+.2e})")

pr(f"=== indep_u {sec} done in {time.time() - T0:.1f} s ===")
