"""Independent check for batch Q. Imports nothing from batches K-Q.
Full 14x14 xxpp covariance of the 7-mode I model from explicit symplectics; entropies from |eig(i Omega V)|;
single homodyne as a physical circuit (beam splitter cos^2 th on F, R, then x-homodyne of one output port);
scipy brentq and bounded minimisers.
Recomputes: n_q0 at r = 0.25 and r = 1 (y = 0), and G_hom(n = 1, y = 0.005, r = 0.5)."""
import numpy as np, math, time
from scipy.optimize import brentq, minimize_scalar

t0 = time.time()
N = 7; EPS = 0.05
Om = np.block([[np.zeros((N, N)), np.eye(N)], [-np.eye(N), np.zeros((N, N))]])


def idx(modes):
    return list(modes) + [m + N for m in modes]


def h(nu):
    if nu <= 1 + 1e-12: return 0.0
    a, b = (nu + 1) / 2, (nu - 1) / 2
    return (a * math.log2(a) - b * math.log2(b))


def S(V, modes):
    ii = idx(modes); W = V[np.ix_(ii, ii)]
    n = len(modes)
    Omn = np.block([[np.zeros((n, n)), np.eye(n)], [-np.eye(n), np.zeros((n, n))]])
    ev = np.sort(np.abs(np.linalg.eigvals(1j * Omn @ W)))[::2]
    return sum(h(v) for v in ev)


def tmsv_sym(i, j, r):
    Sm = np.eye(2 * N); c, s = math.cosh(r), math.sinh(r)
    for (u, v, sg) in ((i, j, 1), (i + N, j + N, -1)):
        Sm[u, u] = c; Sm[v, v] = c; Sm[u, v] = sg * s; Sm[v, u] = sg * s
    return Sm


def bs_sym(i, j, tau):
    tau = min(max(tau, 0.0), 1.0)
    Sm = np.eye(2 * N); a, b = math.sqrt(tau), math.sqrt(1 - tau)
    for (u, v) in ((i, j), (i + N, j + N)):
        Sm[u, u] = a; Sm[v, v] = a; Sm[u, v] = b; Sm[v, u] = -b
    return Sm


def state(eta, x, y, nb, r):
    V = np.eye(2 * N)
    rt = math.acosh(math.sqrt(nb + 1))  # thermal n as reduced state of TMSV with sinh^2 = nb
    for Sm in (tmsv_sym(0, 1, r), tmsv_sym(2, 4, rt), tmsv_sym(3, 5, rt)):
        V = Sm @ V @ Sm.T
    t1 = 1 - (1 - x) * (1 - eta)
    for Sm in (bs_sym(1, 3, t1), bs_sym(1, 2, eta / t1), bs_sym(4, 6, y)):
        V = Sm @ V @ Sm.T
    return V


def MI(V, a, b):
    return S(V, [a]) + S(V, [b]) - S(V, [a, b])


def I0(eta, nb, r):
    return MI(state(eta, 0.0, 0.0, nb, r), 0, 1)


def dq(eta, x, y, nb, r):
    V = state(eta, x, y, nb, r)
    return S(V, [0, 2, 4]) + S(V, [1, 2, 4]) - S(V, [2, 4]) - S(V, [0, 1, 2, 4])


def dhom(eta, x, y, nb, r, th):
    V = state(eta, x, y, nb, r)
    # measure cos th x_F - sin th x_R (up to sign): th < 0 -> port 2 after tau = cos^2 th (cos th x_F + |sin th| x_R);
    # th >= 0 -> port 4 after tau = sin^2 th (-cos th x_F + sin th x_R)
    if th < 0: Sm = bs_sym(2, 4, math.cos(th) ** 2); k = 2
    else: Sm = bs_sym(2, 4, math.sin(th) ** 2); k = 4
    V = Sm @ V @ Sm.T
    A = idx([0, 1])  # x quadrature of mode k is row k
    VA = V[np.ix_(A, A)]; c = V[A, k]
    Vc = VA - np.outer(c, c) / V[k, k]
    Om2 = np.block([[np.zeros((2, 2)), np.eye(2)], [-np.eye(2), np.zeros((2, 2))]])
    sQ = h(math.sqrt(Vc[0, 0] * Vc[2, 2] - Vc[0, 2] ** 2)); sS = h(math.sqrt(Vc[1, 1] * Vc[3, 3] - Vc[1, 3] ** 2))
    ev = np.sort(np.abs(np.linalg.eigvals(1j * Om2 @ Vc)))[::2]
    return sQ + sS - sum(h(v) for v in ev)


def eta0(nb, r):
    return brentq(lambda e: I0(e, nb, r) - EPS, 1e-6, 1 - 1e-12, xtol=1e-15)


XS = [1e-4, 1e-3, 0.01, 0.03, 0.1, 0.2, 0.3, 0.5, 0.7, 0.9, 1.0]


def minq(eta, y, nb, r):
    v = min(dq(eta, x, y, nb, r) for x in XS)
    res = minimize_scalar(lambda x: dq(eta, x, y, nb, r), bounds=(1e-6, 1.0), method="bounded", options={"xatol": 1e-7})
    return min(v, res.fun, I0(eta, nb, r))


def minhom(eta, y, nb, r):
    best = I0(eta, nb, r)
    for x in XS:
        ths = np.linspace(-math.pi / 2, math.pi / 2, 61)
        vals = [dhom(eta, x, y, nb, r, t) for t in ths]
        i = int(np.argmin(vals))
        res = minimize_scalar(lambda t: dhom(eta, x, y, nb, r, t), bounds=(ths[max(i - 1, 0)], ths[min(i + 1, 60)]), method="bounded",
                              options={"xatol": 1e-9})
        best = min(best, vals[i], res.fun)
    return best


def qs(nb, r):
    e0 = eta0(nb, r)
    return minq(e0 * (1 + 1e-6), 0.0, nb, r) - EPS


print("== n_q0 (y = 0) ==")
for r, (lo, hi) in ((0.25, (0.01, 0.03)), (1.0, (0.3, 0.7))):
    print(f"  r={r}: qs({lo})={qs(lo, r):+.3e}, qs({hi})={qs(hi, r):+.3e}")
    root = math.exp(brentq(lambda t: qs(math.exp(t), r), math.log(lo), math.log(hi), xtol=1e-7))
    print(f"  n_q0({r}) = {root:.6f}   ({time.time()-t0:.0f}s)", flush=True)

print("== G_hom(n=1, y=0.005, r=0.5) ==")
nb, y, r = 1.0, 0.005, 0.5
e0 = eta0(nb, r)
f = lambda e: minhom(e, y, nb, r) - EPS
print(f"  eta*_empty = {e0:.10f}; depth at eta*_empty = {f(e0):+.4e}")
hi = e0 * 1.1
while f(hi) < 0: hi = min(1 - 1e-9, e0 + (hi - e0) * 2)
es = brentq(f, e0 * (1 + 1e-9), hi, xtol=1e-13)
print(f"  G_hom = {es / e0 - 1:.6e}   ({time.time()-t0:.0f}s)")
