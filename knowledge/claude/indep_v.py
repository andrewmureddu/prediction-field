"""Independent check for batch V. Imports nothing from batches K-V (numpy/scipy only).
Full 14x14 covariance in xpxp order from explicit symplectics; entropies from |eig(i Omega V)|;
thresholds by its own bisection; the J record realised as a linear map M on (x_F, p_F, x_R, p_R) plus
noise diag(sx, sp), conditional covariance by the generic Schur complement (no X/P block split).
Usage: python3 indep_v.py [v1|v2|v3|v4|v5]"""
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


def state(eta, x, y, nb, r=0.5):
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


def mi(V2):           # V2: 4x4 of (Q, S')
    return entropy(V2[:2, :2]) + entropy(V2[2:, 2:]) - entropy(V2)


def I0(eta, nb, r=0.5):
    return mi(sub(state(eta, 0.0, 0.0, nb, r), [0, 1]))


def dq(eta, x, y, nb, r=0.5):
    V = state(eta, x, y, nb, r)
    S = lambda m: entropy(sub(V, m))
    return S([0, 2, 4]) + S([1, 2, 4]) - S([2, 4]) - S([0, 1, 2, 4])


def dJ(eta, x, y, nb, a, b, s, nu, r=0.5):
    V = state(eta, x, y, nb, r)
    A = idx([0, 1]); B = idx([2, 4])           # B order: x_F, p_F, x_R, p_R
    VA = V[np.ix_(A, A)]; VB = V[np.ix_(B, B)]; C = V[np.ix_(A, B)]
    M = np.array([[1.0, 0.0, -a, 0.0], [0.0, 1.0, 0.0, b]])
    c = abs(1 - a * b)
    Sig = np.diag([nu * c * math.exp(-2 * s), nu * c * math.exp(2 * s)])
    K = C @ M.T
    Vc = VA - K @ np.linalg.solve(M @ VB @ M.T + Sig, K.T)
    return mi((Vc + Vc.T) / 2)


def eta_empty(nb, r=0.5):
    return brentq(lambda e: I0(e, nb, r) - EPS, 1e-6, 1 - 1e-12, xtol=1e-15)


def min_q(eta, y, nb):
    xs = [1e-4, 1e-3, 0.01] + [0.05 * k for k in range(1, 21)]
    v = [dq(eta, xx, y, nb) for xx in xs]
    i = int(np.argmin(v))
    lo, hi = xs[max(i - 1, 0)], xs[min(i + 1, len(xs) - 1)]
    res = minimize_scalar(lambda t: dq(eta, t, y, nb), bounds=(lo, hi), method="bounded",
                          options=dict(xatol=1e-9))
    return min(res.fun, v[i])


def eta_q(y, nb):
    e0 = eta_empty(nb)
    a, b = e0, e0 + (1 - e0) / 3
    while min_q(b, y, nb) <= EPS: a, b = b, b + (1 - b) / 3
    for _ in range(60):
        m = (a + b) / 2
        if min_q(m, y, nb) <= EPS: a = m
        else: b = m
        if b - a < 1e-10 * e0: break
    return (a + b) / 2, e0


def powell_J(eta, y, nb, p0):
    f = lambda p: dJ(eta, p[0], y, nb, p[1], p[2], p[3], p[4])
    res = minimize(f, p0, method="Powell", bounds=[(1e-9, 1.0), (-20, 50), (-20, 50), (-8, 8), (1.0, 1e3)],
                   options=dict(xtol=1e-10, ftol=1e-15, maxfev=20000))
    return res.fun, list(res.x)


# batch-reported optima at the roots (from vscore.py output), as (n_x, y, x, a, b, s, nu)
ROOTS = dict(v1=(0.003421, 1.0, 0.892283, 1.015102, 1.015102, 0.0, 2.171060),
             v2=(0.034121, 0.01, 1.0, 1.461683, 1.461683, 0.0, 1.0),
             v3=(0.062661, 0.001, 1.0, 2.573732, 2.573732, 0.0, 1.0),
             v4=(0.078685, 1e-4, 1.0, 7.573926, 7.573924, 0.0, 1.0))

which = sys.argv[1]
log(f"indep_v.py {which}  start {time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime())} UTC")
if which in ROOTS:
    nx, y, *p = ROOTS[which]
    for f in (0.99, 1.0, 1.01):
        nb = nx * f
        es, e0 = eta_q(y, nb)
        d0 = dJ(es, *([p[0], y, nb] + p[1:]))
        dpow, pp = powell_J(es, y, nb, p)
        dmin = min(d0, dpow)      # run 1: bounded Powell sometimes returned a point worse than its start
        log(f"  {which} nb = {nb:.7f} ({f:.2f} n_x): eta*_empty = {e0:.12f} eta*_q = {es:.12f} Gq = {es/e0-1:.6e}")
        log(f"     delta_J at batch params = {d0:.12f}; Powell = {dpow:.12f}; min = {dmin:.12f}; margin = {dmin-EPS:+.4e}"
            f"  -> {'quantum key wins' if dmin > EPS else 'record wins'}")
        log(f"     Powell optimum: x={pp[0]:.6f} a={pp[1]:.6f} b={pp[2]:.6f} s={pp[3]:+.4f} nu={pp[4]:.6f}")
elif which == "v5":
    nb, y = 10.0, 1.0
    e0 = eta_empty(nb)
    p = [0.991496, 0.999531, 0.999531, 0.0, 1.000005]
    es_J = 0.927329846792
    for f in (-1e-6, 1e-6):
        d = dJ(es_J * (1 + f), *([p[0], y, nb] + p[1:]))
        dmin, pp = powell_J(es_J * (1 + f), y, nb, p)
        log(f"  J at eta*_J(1{f:+g}): delta(batch params) = {d:.12f}, Powell min = {dmin:.12f} ({'<=' if dmin <= EPS else '>'} eps)")
    # Bell threshold, own bisection over x
    def mb(e):
        res = minimize_scalar(lambda t: dJ(e, t, y, nb, 1.0, 1.0, 0.0, 1.0), bounds=(0.5, 1.0), method="bounded",
                              options=dict(xatol=1e-10))
        return res.fun
    a, b = e0, 0.99
    for _ in range(60):
        m = (a + b) / 2
        if mb(m) <= EPS: a = m
        else: b = m
    es_b = (a + b) / 2
    log(f"  eta*_empty(10) = {e0:.12f}; Bell eta* = {es_b:.12f}, G_bell = {es_b/e0-1:.8f}; G_J = {es_J/e0-1:.8f};"
        f" ratio = {(es_J/e0-1)/(es_b/e0-1):.6f}")
log(f"done in {time.time()-T0:.1f} s")
