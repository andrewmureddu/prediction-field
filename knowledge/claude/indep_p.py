"""Batch P independent check. Imports nothing from batches K-P.
Full 14x14 covariance (xxpp order) from explicit symplectics on vacuum; entropies from |eig(i Omega V)|;
the pair readout as a physical circuit (beam splitter of transmissivity c^2/(1+c^2) on F and R, then x-homodyne
of one port and p-homodyne of the other); scipy minimisers and root finders.
Recomputes: n_q0 (y = 0 quantum threshold), G_bell(1, 0.01), and the sign of G_pair - G_q on either side of
n_x(0.01) (G_het is 0 there since n > 0.0335)."""
import sys, math, time
import numpy as np
from scipy.optimize import minimize_scalar, brentq

N = 7; EPS = 0.05; R = 0.5
Om = np.block([[np.zeros((N, N)), np.eye(N)], [-np.eye(N), np.zeros((N, N))]])


def S_tms(i, j, r):
    S = np.eye(2 * N); c, s = math.cosh(r), math.sinh(r)
    for (a, b) in ((i, j), (j, i)):
        S[a, a] = c; S[a, b] = s            # x_a -> c x_a + s x_b
        S[N + a, N + a] = c; S[N + a, N + b] = -s
    return S


def S_bs(i, j, tau):
    tau = min(max(tau, 0.0), 1.0)
    S = np.eye(2 * N); a, b = math.sqrt(tau), math.sqrt(1 - tau)
    for off in (0, N):
        S[off + i, off + i] = a; S[off + i, off + j] = b
        S[off + j, off + i] = -b; S[off + j, off + j] = a
    return S


def V_state(eta, x, y, nb):
    V = np.eye(2 * N)
    rth = 0.5 * math.acosh(2 * nb + 1) if nb > 0 else 0.0
    t1 = 1 - (1 - x) * (1 - eta)
    for S in (S_tms(0, 1, R), S_tms(2, 4, rth), S_tms(3, 5, rth),
              S_bs(1, 3, t1), S_bs(1, 2, eta / t1), S_bs(4, 6, y)):
        V = S @ V @ S.T
    return V


def sub(V, m):
    idx = list(m) + [N + k for k in m]
    return V[np.ix_(idx, idx)]


def H(V):
    n = V.shape[0] // 2
    O = np.block([[np.zeros((n, n)), np.eye(n)], [-np.eye(n), np.zeros((n, n))]])
    nu = np.abs(np.linalg.eigvals(1j * O @ V)).real
    nu = np.sort(nu)[::2]
    s = 0.0
    for v in nu:
        if v > 1 + 1e-13:
            p, m = (v + 1) / 2, (v - 1) / 2
            s += p * math.log2(p) - m * math.log2(m)
    return s


def mi(V2):  # V2: 4x4 for (Q, S') in xxpp
    s1 = V2[np.ix_([0, 2], [0, 2])]; s2 = V2[np.ix_([1, 3], [1, 3])]
    return H(s1) + H(s2) - H(V2)


def dq(eta, x, y, nb):
    V = V_state(eta, x, y, nb)
    return H(sub(V, [0, 2, 4])) + H(sub(V, [1, 2, 4])) - H(sub(V, [2, 4])) - H(sub(V, [0, 1, 2, 4]))


def I0(eta, nb):
    return mi(sub(V_state(eta, 0.0, 0.0, nb), [0, 1]))


def dpair(eta, x, y, nb, c=1.0):
    V = V_state(eta, x, y, nb)
    Sb = S_bs(2, 4, c * c / (1 + c * c)); V = Sb @ V @ Sb.T
    # after the BS: x of port 4 ~ x_F - c x_R ; p of port 2 ~ p_F + p_R / c  (they commute; homodyne both)
    keep = [0, 1, N + 0, N + 1]; meas = [4, N + 2]
    A = V[np.ix_(keep, keep)]; C = V[np.ix_(keep, meas)]; B = V[np.ix_(meas, meas)]
    # x_2 and p_4 commute: joint homodyne -> Schur complement with the 2x2 block of measured quadratures
    Vc = A - C @ np.linalg.solve(B, C.T)
    return mi(Vc)


def mmin(fn):
    xs = [0.0, 1e-4, 1e-3, 0.01, 0.03] + [i / 20 for i in range(1, 21)]
    vals = [fn(t) for t in xs]
    i = int(np.argmin(vals)); lo, hi = xs[max(i - 1, 0)], xs[min(i + 1, len(xs) - 1)]
    rr = minimize_scalar(fn, bounds=(lo, hi), method="bounded", options={"xatol": 1e-9})
    return min(vals[i], rr.fun)


def eta0(nb):
    return brentq(lambda e: I0(e, nb) - EPS, 1e-6, 1 - 1e-12, xtol=1e-15)


def Gfun(dfun, y, nb):
    e0 = eta0(nb)
    f = lambda e: mmin(lambda x: dfun(e, x, y, nb) if (x > 0 or dfun is not dq) else I0(e, nb)) - EPS
    if f(e0 * (1 + 1e-9)) >= -1e-11: return 0.0
    b = e0
    while True:
        b2 = b + (1 - b) / 3
        if f(b2) > 0: break
        b = b2
    es = brentq(f, b, b2, xtol=1e-9 * e0)
    return es / e0 - 1


T = time.time()
nq_sign = lambda l: mmin(lambda x: dq(eta0(math.exp(l)) * (1 + 1e-6), x, 0.0, math.exp(l)) if x > 0 else I0(eta0(math.exp(l)) * (1 + 1e-6), math.exp(l))) - EPS
nq0 = math.exp(brentq(nq_sign, math.log(0.03), math.log(0.3), xtol=1e-7))
print(f"indep: n_q0 = {nq0:.6f}   ({time.time()-T:.0f}s)", flush=True)

gb = Gfun(dpair, 0.01, 1.0)
print(f"indep: G_bell(1, 0.01) = {gb:.6e}   ({time.time()-T:.0f}s)", flush=True)

nx = float(sys.argv[1]) if len(sys.argv) > 1 else None
if nx:
    for fac in (0.8, 1.25):
        nb = nx * fac
        best = 0.0
        for c in (0.5, 0.75, 1.0, 1.33, 2.0):
            best = max(best, Gfun(lambda e, x, y, n: dpair(e, x, y, n, c), 0.01, nb))
        gq = Gfun(dq, 0.01, nb)
        print(f"indep: y=0.01 n={nb:.5g}: G_pair(best of 5 c) = {best:.6e}  G_q = {gq:.6e}  sign {'+' if best > gq else '-'}   ({time.time()-T:.0f}s)", flush=True)
