"""
Batch O independent check. Imports nothing from batches K-O.
Full 14x14 covariance in (x1..x7, p1..p7) order built from explicit symplectic matrices acting on vacuum.
Entropies from |eig(i Omega V)|. Bell readout as a physical circuit: 50:50 beam splitter on (F, R), then
x-homodyne of port (F - R)/sqrt2 and p-homodyne of port (F + R)/sqrt2. Own minimisers (scipy) and root finder.
Recomputes G_q and G_bell at n = 0.003 and 0.01 (y = 1, r = 0.5: the O1 crossover's neighbours), at n = 1, y = 0.02
(O2) and at r = 0.25, (1, 1) (O4); and G_bell at n = 1e-12 (onset check, D1).
"""
import numpy as np, math, time
from scipy.optimize import minimize_scalar, brentq

N = 7
EPS = 0.05


def sym_tms(i, j, r):
    S = np.eye(2 * N); ch, sh = math.cosh(r), math.sinh(r)
    for (a, b, sg) in ((i, j, 1), (N + i, N + j, -1)):
        S[a, a] = S[b, b] = ch; S[a, b] = S[b, a] = sg * sh
    return S


def sym_bs(i, j, tau):
    tau = min(max(tau, 0.0), 1.0)
    S = np.eye(2 * N); a, b = math.sqrt(tau), math.sqrt(1 - tau)
    for off in (0, N):
        S[off + i, off + i] = a; S[off + j, off + j] = a; S[off + i, off + j] = b; S[off + j, off + i] = -b
    return S


def state(eta, x, y, nb, r):
    ra = 0.5 * math.acosh(2 * nb + 1)
    V = np.eye(2 * N)
    for S in (sym_tms(0, 1, r), sym_tms(2, 4, ra), sym_tms(3, 5, ra)):
        V = S @ V @ S.T
    t1 = 1 - (1 - x) * (1 - eta)
    for S in (sym_bs(1, 3, t1), sym_bs(1, 2, eta / t1), sym_bs(4, 6, y)):
        V = S @ V @ S.T
    return V


def idx(modes, n=N): return [m for m in modes] + [n + m for m in modes]


def entropy(V):
    k = V.shape[0] // 2
    Om = np.block([[np.zeros((k, k)), np.eye(k)], [-np.eye(k), np.zeros((k, k))]])
    nu = np.sort(np.abs(np.linalg.eigvals(1j * Om @ V)))[::2]
    s = 0.0
    for v in nu:
        if v > 1 + 1e-13:
            p, m = (v + 1) / 2, (v - 1) / 2
            s += p * math.log2(p) - m * math.log2(m)
    return s


def S_of(V, modes):
    ii = idx(modes); return entropy(V[np.ix_(ii, ii)])


def d_q(eta, x, y, nb, r):
    V = state(eta, x, y, nb, r)
    return S_of(V, [0, 2, 4]) + S_of(V, [1, 2, 4]) - S_of(V, [2, 4]) - S_of(V, [0, 1, 2, 4])


def d_bell(eta, x, y, nb, r):
    V = state(eta, x, y, nb, r)
    S = sym_bs(2, 4, 0.5)          # port 2 -> (F + R)/sqrt2, port 4 -> (-F + R)/sqrt2 (signs irrelevant)
    V = S @ V @ S.T
    # measure x of port 4 (prop. to x_F - x_R) and p of port 2 (prop. to p_F + p_R)
    meas = [4, N + 2]
    keep = idx([0, 1])
    VA = V[np.ix_(keep, keep)]; C = V[np.ix_(keep, meas)]; VB = V[np.ix_(meas, meas)]
    Vc = VA - C @ np.linalg.solve(VB, C.T)
    # I(Q:S') of the 2-mode conditional state, Vc in (xQ, xS, pQ, pS)
    VQ = Vc[np.ix_([0, 2], [0, 2])]; VS = Vc[np.ix_([1, 3], [1, 3])]
    return entropy(VQ) + entropy(VS) - entropy(Vc)


def I0(eta, nb, r):
    V = state(eta, 0.0, 0.0, nb, r)
    return S_of(V, [0]) + S_of(V, [1]) - S_of(V, [0, 1])


XS = sorted(set([0.0, 1e-5, 1e-4, 1e-3, 1e-2, 0.02, 0.04] + list(np.linspace(0, 1, 26))))


def minx(f):
    vals = [f(x) for x in XS]
    i = int(np.argmin(vals))
    lo, hi = XS[max(i - 1, 0)], XS[min(i + 1, len(XS) - 1)]
    res = minimize_scalar(f, bounds=(lo, hi), method="bounded", options=dict(xatol=1e-9))
    return min(vals[i], res.fun)


def gain(kind, y, nb, r):
    d = d_q if kind == "q" else d_bell
    e0 = brentq(lambda e: I0(e, nb, r) - EPS, 1e-6, 1 - 1e-12, xtol=1e-15)
    m = lambda e: minx(lambda x: d(e, x, y, nb, r) if x > 0 else I0(e, nb, r))
    if m(e0) >= EPS - 1e-11: return 0.0, e0
    a, b = e0, e0
    while True:
        b = b + (1 - b) / 3
        if m(b) > EPS: break
        a = b
    es = brentq(lambda e: m(e) - EPS, a, b, xtol=1e-9 * e0)
    return es / e0 - 1, e0


if __name__ == "__main__":
    T = time.time()
    pts = [(1, 0.003, 0.5), (1, 0.01, 0.5), (0.02, 1.0, 0.5), (1, 1.0, 0.25)]
    for (y, nb, r) in pts:
        gq, e0 = gain("q", y, nb, r); gb, _ = gain("bell", y, nb, r)
        print(f"y={y} n={nb} r={r}: eta0={e0:.10f}  G_q={gq:.6f}  G_bell={gb:.6f}  bell-q={gb-gq:+.6f}", flush=True)
    for nb in (1e-12, 1e-8):
        gb, e0 = gain("bell", 1, nb, 0.5)
        print(f"onset: n={nb:g} G_bell={gb:.6f}  (G_bell - 0.033350)/sqrt(n) = {(gb-0.033350)/math.sqrt(nb):.4f}", flush=True)
    print(f"total {time.time()-T:.1f}s")
