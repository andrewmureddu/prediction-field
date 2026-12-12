"""Independent check for batch Z. Imports nothing from batches K-Z (numpy/scipy only).
Y's independent route (indep_y.py): 14x14 covariance in xpxp order from explicit symplectics; entropies from
|eig(i Omega V)|; eta*_q by its own bisection; the record as a linear map M on (x_F, p_F, x_R, p_R) plus noise
diag(sx, sp) with a generic Schur complement -- here with arbitrary record noise.
Usage: python3 indep_z.py [k1|k34|k5]"""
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


ROOTS = {0.25: (0.0064719476, 0.762548), 0.5: (0.003421, 0.892283), 1.0: (0.0020691338, 0.939956)}
which = sys.argv[1]
log(f"indep_z.py {which}  start {time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime())} UTC")

if which == "k1":     # one-sided derivatives at kappa = 1 on the EPR-heterodyne line (noise |1 - k^2|)
    for r, (nb, x) in ROOTS.items():
        es, e0 = eta_q(1.0, nb, r)
        dk = lambda k: drec(es, x, 1.0, nb, k, k, abs(1 - k * k), abs(1 - k * k), r)
        h = 1e-5
        d1 = dk(1.0); Dp = (dk(1 + h) - d1) / h; Dm = -(dk(1 - h) - d1) / h
        log(f"  r = {r}: eta*_q = {es:.12f}  D+ = {Dp:+.6e}  D- = {Dm:+.6e}  Delta = {Dp - Dm:+.6e} "
            f"({'concave' if Dp < Dm else 'not concave'})")
elif which == "k34":  # kappa* at n = 0.005, y = 1: is any kappa >= 1 record better than the batch optimum? r = 0.35, 0.5
    batch = {0.35: (0.835333, 0.981300, 2.178164), 0.5: (0.891668, 0.994544, 3.239058), 0.25: (0.728394, 0.937571, 1.000011)}
    nb = 0.005
    for r, (x, k, nu) in batch.items():
        es, e0 = eta_q(1.0, nb, r)
        db = drec(es, x, 1.0, nb, k, k, nu * abs(1 - k * k), nu * abs(1 - k * k), r)
        # best record with a = b = kappa >= 1, x and noise free (Powell, bounded), several starts
        f = lambda p: drec(es, p[0], 1.0, nb, p[1], p[1], max(p[2], 1) * abs(1 - p[1] ** 2), max(p[2], 1) * abs(1 - p[1] ** 2), r)
        best = min((minimize(f, [x0, k0, 1.0], method="Powell", bounds=[(1e-6, 1), (1.0, 4.0), (1.0, 50.0)],
                             options=dict(xtol=1e-10, ftol=1e-15)) for x0 in (0.7, 0.9, 1.0) for k0 in (1.001, 1.02, 1.1, 1.5)),
                   key=lambda res: res.fun)
        # Bell + tau at the same point
        g = lambda p: drec(es, p[0], 1.0, nb, 1.0, 1.0, p[1] ** 2, p[1] ** 2, r)
        bt = min((minimize(g, [x0, t0], method="Powell", bounds=[(1e-6, 1), (0, 3)], options=dict(xtol=1e-10, ftol=1e-15))
                  for x0 in (0.7, 0.9, 1.0) for t0 in (0.05, 0.2, 0.5)), key=lambda res: res.fun)
        log(f"  r = {r}, n = {nb}: eta*_q = {es:.12f}; batch optimum (k = {k}, nu = {nu}, x = {x}): delta - eps = {db - EPS:+.6e}")
        log(f"     best kappa >= 1 (Powell): delta - eps = {best.fun - EPS:+.6e} at x = {best.x[0]:.6f}, k = {best.x[1]:.6f}, nu = {max(best.x[2], 1):.4f}"
            f"  -> {'kappa* < 1 confirmed' if best.fun >= db - 1e-10 else 'a kappa >= 1 record is better'}")
        log(f"     Bell + tau (Powell): delta - eps = {bt.fun - EPS:+.6e} at x = {bt.x[0]:.6f}, tau = {bt.x[1] ** 2:.6e}")
elif which == "k5":
    r = 0.25; nb, x = ROOTS[r]
    es, e0 = eta_q(1.0, nb, r)
    dJ = drec(es, 0.762554, 1.0, nb, 0.939603, 0.939603, 1.1715e-01 * 1.0, 1.1715e-01, r)
    g = lambda p: drec(es, p[0], 1.0, nb, 1.0, 1.0, p[1] ** 2, p[2] ** 2, r)
    d0 = g([0.876461, math.sqrt(0.285731), math.sqrt(0.285731)])
    res = minimize(g, [0.876461, math.sqrt(0.285731), math.sqrt(0.285731)], method="Powell",
                   bounds=[(1e-6, 1), (0, 3), (0, 3)], options=dict(xtol=1e-11, ftol=1e-16))
    log(f"  r = 0.25 root: eta*_q = {es:.12f}; J at batch optimum: delta - eps = {dJ - EPS:+.8e}")
    log(f"     Bell + tau at batch optimum: {d0 - EPS:+.8e}; Powell: {res.fun - EPS:+.8e} (x = {res.x[0]:.6f}, "
        f"tau_x = {res.x[1] ** 2:.6e}, tau_p = {res.x[2] ** 2:.6e}); min = {min(d0, res.fun) - EPS:+.8e}")
log(f"done in {time.time() - T0:.1f} s")
