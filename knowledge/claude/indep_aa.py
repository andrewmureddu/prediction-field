"""Independent check for batch AA. Imports nothing from batches K-AA (numpy/scipy only).
Z's independent route (indep_z.py), model code unchanged: 14x14 covariance in xpxp order from explicit symplectics;
entropies from |eig(i Omega V)|; eta*_q by its own bisection; the record as a linear map M on (x_F, p_F, x_R, p_R)
plus noise diag(sx, sp) with a generic Schur complement.
New here: the kappa-profile route to the plateau's ends. P(k) = min over (x, sig >= |1 - k^2|) of delta on the
EPR-heterodyne line a = b = k, sx = sp = sig (bounded Powell, several starts, min with the start values);
the plateau value P* = min over (x, k, sig); an end is where P(k) - P* first exceeds 1e-9 (bisection in k).
Usage: python3 indep_aa.py [ends|bell|y01]"""
import math, sys, time
import numpy as np
from scipy.optimize import minimize, minimize_scalar, brentq

EPS = 0.05
NM = 7
T0 = time.time()
def log(s): print(s, flush=True)


def tms(i, j, rho):
    S = np.eye(2 * NM); c, s = math.cosh(rho), math.sinh(rho)
    xi, pi, xj, pj = 2 * i, 2 * i + 1, 2 * j, 2 * j + 1
    S[xi, xi] = c; S[xi, xj] = s; S[xj, xj] = c; S[xj, xi] = s
    S[pi, pi] = c; S[pi, pj] = -s; S[pj, pj] = c; S[pj, pi] = -s
    return S


def bs(i, j, tau):
    tau = min(max(tau, 0.0), 1.0)
    S = np.eye(2 * NM); a, b = math.sqrt(tau), math.sqrt(1 - tau)
    for k in (0, 1):
        ii, jj = 2 * i + k, 2 * j + k
        S[ii, ii] = a; S[ii, jj] = b; S[jj, ii] = -b; S[jj, jj] = a
    return S


def state(eta, x, y, nb, r):
    V = np.eye(2 * NM)
    rho = 0.5 * math.acosh(2 * nb + 1)
    for S in (tms(0, 1, r), tms(2, 4, rho), tms(3, 5, rho)):
        V = S @ V @ S.T
    t1 = 1 - (1 - x) * (1 - eta)
    for S in (bs(1, 3, t1), bs(1, 2, eta / t1), bs(4, 6, y)):
        V = S @ V @ S.T
    return V


def idx(modes):
    return [2 * m + k for m in modes for k in (0, 1)]


def gfun(nu):
    if nu <= 1 + 1e-13: return 0.0
    a, b = (nu + 1) / 2, (nu - 1) / 2
    return a * math.log2(a) - b * math.log2(b)


def entropy(V):
    n = V.shape[0] // 2
    Om = np.kron(np.eye(n), np.array([[0, 1], [-1, 0]]))
    ev = np.sort(np.abs(np.linalg.eigvals(1j * Om @ V)))
    return sum(gfun(ev[2 * k]) for k in range(n))


def sub(V, modes):
    ii = idx(modes); return V[np.ix_(ii, ii)]


def mi(V2):
    return entropy(V2[:2, :2]) + entropy(V2[2:, 2:]) - entropy(V2)


def I0(eta, nb, r):
    return mi(sub(state(eta, 0.0, 0.0, nb, r), [0, 1]))


def dq(eta, x, y, nb, r):
    V = state(eta, x, y, nb, r)
    S = lambda m: entropy(sub(V, m))
    return S([0, 2, 4]) + S([1, 2, 4]) - S([2, 4]) - S([0, 1, 2, 4])


def drec(eta, x, y, nb, a, b, sx, sp, r):
    V = state(eta, x, y, nb, r)
    A = idx([0, 1]); B = idx([2, 4])
    VA = V[np.ix_(A, A)]; VB = V[np.ix_(B, B)]; C = V[np.ix_(A, B)]
    M = np.array([[1.0, 0.0, -a, 0.0], [0.0, 1.0, 0.0, b]])
    K = C @ M.T
    Vc = VA - K @ np.linalg.solve(M @ VB @ M.T + np.diag([sx, sp]), K.T)
    return mi((Vc + Vc.T) / 2)


def eta_empty(nb, r):
    return brentq(lambda e: I0(e, nb, r) - EPS, 1e-6, 1 - 1e-12, xtol=1e-15)


def min_q(eta, y, nb, r):
    xs = [1e-4, 1e-3, 0.01] + [0.05 * k for k in range(1, 21)]
    v = [dq(eta, xx, y, nb, r) for xx in xs]
    i = int(np.argmin(v))
    lo, hi = xs[max(i - 1, 0)], xs[min(i + 1, len(xs) - 1)]
    res = minimize_scalar(lambda t: dq(eta, t, y, nb, r), bounds=(lo, hi), method="bounded", options=dict(xatol=1e-9))
    return min(res.fun, v[i])


def eta_q(y, nb, r):
    e0 = eta_empty(nb, r)
    a, b = e0, e0 + (1 - e0) / 3
    while min_q(b, y, nb, r) <= EPS: a, b = b, b + (1 - b) / 3
    for _ in range(60):
        m = (a + b) / 2
        if min_q(m, y, nb, r) <= EPS: a = m
        else: b = m
        if b - a < 1e-10 * e0: break
    return (a + b) / 2, e0


# ---------------- profile route (new) ----------------
def dline(es, x, y, nb, r, k, sig):
    return drec(es, x, y, nb, k, k, sig, sig, r)


def profile(es, y, nb, r, k, xs=(0.6, 0.75, 0.85, 0.95, 1.0), sm=(1.0, 1.5, 3.0)):
    """min over (x, sig >= |1 - k^2|) at fixed k; sig = floor + q^2, floor = |1 - k^2|."""
    fl = abs(1 - k * k)
    f = lambda p: dline(es, min(max(p[0], 1e-6), 1.0), y, nb, r, k, fl + p[1] ** 2)
    best = (float("inf"), None)
    for x0 in xs:
        for m in sm:
            s0 = math.sqrt(max(fl * (m - 1), 0.0) + (0.02 if m > 1 else 0.0))
            p0 = [x0, s0]
            v0 = f(p0)
            res = minimize(f, p0, method="Powell", bounds=[(1e-6, 1.0), (0.0, 3.0)], options=dict(xtol=1e-11, ftol=1e-16))
            for val, p in ((v0, p0), (res.fun, list(res.x))):
                if val < best[0]: best = (val, (p[0], fl + p[1] ** 2))
    return best


def plateau_value(es, y, nb, r, k0s=(0.94, 1.0, 1.03, 1.06)):
    best = float("inf")
    for k0 in k0s:
        P, _ = profile(es, y, nb, r, k0)
        best = min(best, P)
    return best


def end_bisect(es, y, nb, r, Pstar, kin, kout, tol=1e-9):
    for _ in range(40):
        km = 0.5 * (kin + kout)
        P, _ = profile(es, y, nb, r, km)
        if P - Pstar > tol: kout = km
        else: kin = km
        if abs(kout - kin) < 2e-6: break
    return 0.5 * (kin + kout)


ROOTS = {0.25: 0.0064719476, 0.5: 0.003421, 1.0: 0.0020691338}
which = sys.argv[1]
log(f"indep_aa.py {which}  start {time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime())} UTC")

if which == "ends":
    # (r, side, inside k, outside k)
    jobs = [(0.25, "right", 1.00, 1.15), (0.5, "right", 1.02, 1.15), (1.0, "left", 1.03, 0.98)]
    for r, side, kin, kout in jobs:
        nb = ROOTS[r]
        es, e0 = eta_q(1.0, nb, r)
        Ps = plateau_value(es, 1.0, nb, r)
        Pin, _ = profile(es, 1.0, nb, r, kin); Pout, _ = profile(es, 1.0, nb, r, kout)
        log(f"  r = {r}: eta*_q = {es:.12f}; plateau P* - eps = {Ps - EPS:+.10e}; P({kin}) - P* = {Pin - Ps:+.2e}; "
            f"P({kout}) - P* = {Pout - Ps:+.2e}")
        ke = end_bisect(es, 1.0, nb, r, Ps, kin, kout)
        log(f"     {side} end (excess > 1e-9): kappa = {ke:.6f}")
elif which == "bell":
    # Bell + tau against the plateau: nb = 0.003 at r = 0.5 and 1.0 (AA4's grid ends), and the r = 1 root
    for r, nb in ((0.5, 0.003), (1.0, 0.003), (1.0, ROOTS[1.0])):
        es, e0 = eta_q(1.0, nb, r)
        Ps = plateau_value(es, 1.0, nb, r)
        Pb, (xb, sb) = profile(es, 1.0, nb, r, 1.0)
        log(f"  r = {r}, nb = {nb}: eta*_q = {es:.12f}; plateau P* - eps = {Ps - EPS:+.10e}; "
            f"Bell + tau min - eps = {Pb - EPS:+.10e} (x = {xb:.6f}, tau = {sb:.6e}); excess = {Pb - Ps:+.2e} "
            f"-> {'Bell + tau on the plateau' if Pb - Ps < 1e-9 else 'Bell + tau off the plateau'}")
elif which == "y01":
    r, nb, y = 0.5, 0.034121, 0.01
    es, e0 = eta_q(y, nb, r)
    kJ = 1.461684
    PJ, (xJ, sJ) = profile(es, y, nb, r, kJ)
    log(f"  y = 0.01 root: eta*_q = {es:.12f}; P(kJ = {kJ}) - eps = {PJ - EPS:+.10e} at x = {xJ:.6f}, sig = {sJ:.6e} "
        f"(floor {kJ ** 2 - 1:.6e})")
    for dk in (-0.01, -0.001, 0.001, 0.01):
        P, (xx, ss) = profile(es, y, nb, r, kJ + dk)
        log(f"     k = {kJ + dk:.6f}: P - P(kJ) = {P - PJ:+.3e} at x = {xx:.6f}, sig = {ss:.6e} (floor {abs(1 - (kJ + dk) ** 2):.6e})"
            f"  {'strictly above' if P - PJ > 1e-10 else 'NOT above'}")
log(f"done in {time.time() - T0:.1f} s")
