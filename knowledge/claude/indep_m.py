"""
Batch M independent check. Imports none of kcore / lcore / mcore. numpy double precision, full interleaved covariances
(x1, p1, x2, p2, ...) built from a TMSV and explicit beam-splitter symplectics; thermal modes as explicit purifications;
heterodyne as a Schur complement with + I; homodyne of a generalized quadrature as a rank-one Schur complement;
entropies from symplectic eigenvalues (eigvals of i Omega V).
Recomputes: r_lo, r_hi (proxy n = 1e5, finite differences), R(1) and R(1.5) (scipy minimisation), and the best joint
homodyne slope of the key at n = 0.1, y = 0.5 (scan over directions), against the registered-batch numbers.
"""
import time
import numpy as np
from scipy.optimize import brentq, minimize_scalar

T0 = time.time()
EPS = 0.05


def g(nu):
    t = (nu - 1) / 2
    if t <= 1e-15: return 0.0
    return (1 + t) * np.log2(1 + t) - t * np.log2(t)


def omega(n): return np.kron(np.eye(n), np.array([[0, 1], [-1, 0]]))


def S(V):
    n = V.shape[0] // 2
    ev = np.abs(np.linalg.eigvals(1j * omega(n) @ V).real)
    return sum(g(v) for v in np.sort(ev)[::2])


def idx(ms): return [2 * m + q for m in ms for q in (0, 1)]


def red(V, ms): i = idx(ms); return V[np.ix_(i, i)]


def MI(V, A, B): return S(red(V, A)) + S(red(V, B)) - S(red(V, A + B))


def tmsv(r):
    c, s = np.cosh(2 * r), np.sinh(2 * r)
    Z = np.diag([1, -1])
    return np.block([[c * np.eye(2), s * Z], [s * Z, c * np.eye(2)]])


def bs(n, i, j, tau):
    T = np.eye(2 * n)
    tau = min(max(tau, 0.0), 1.0)
    a, b = np.sqrt(tau), np.sqrt(1 - tau)
    for q in (0, 1):
        T[2 * i + q, 2 * i + q] = a; T[2 * j + q, 2 * j + q] = a
        T[2 * i + q, 2 * j + q] = b; T[2 * j + q, 2 * i + q] = -b
    return T


def embed(Vs, n):
    V = np.eye(2 * n); k = 0
    for B in Vs:
        m = B.shape[0]; V[k:k + m, k:k + m] = B; k += m
    return V


def cond(V, keep, meas, sig):
    a, b = idx(keep), idx(meas)
    C = V[np.ix_(a, b)]
    return V[np.ix_(a, a)] - C @ np.linalg.solve(V[np.ix_(b, b)] + sig, C.T)


# ------------------------------------------------------------------ H model: Q, S', F, E (vacuum splits), noise nu on S'
def H(r, eta, w, nb):
    V = embed([tmsv(r)], 4)                       # Q, S, F(vac), E(vac)
    t1 = 1 - w                                    # S -> (S'E, F)
    V = bs(4, 1, 2, t1) @ V @ bs(4, 1, 2, t1).T
    V = bs(4, 1, 3, eta / t1) @ V @ bs(4, 1, 3, eta / t1).T
    nu = 2 * nb * (1 - eta)
    V[2:4, 2:4] += nu * np.eye(2)
    return V


def I0(r, eta, nb): return MI(H(r, eta, 0.0, nb), [0], [1])
def dhet(r, eta, w, nb): return MI(cond(H(r, eta, w, nb), [0, 1], [2], np.eye(2)), [0], [1])


def dq(r, eta, w, nb):
    V = H(r, eta, w, nb)
    return S(red(V, [0, 2])) + S(red(V, [1, 2])) - S(red(V, [2])) - S(red(V, [0, 1, 2]))


def eta0(r, nb): return brentq(lambda e: I0(r, e, nb) - EPS, 1e-9, 1 - 1e-9, xtol=1e-15)


def slope(r, nb, hh=1e-6):
    e = eta0(r, nb)
    f = lambda w: dhet(r, e, w, nb) - I0(r, e, nb)
    return (4 * f(hh) - f(2 * hh)) / (2 * hh) * 1.0 if False else (2 * f(hh) - f(2 * hh) / 2) / hh  # Richardson


print("indep_m: numpy double precision")
rlo = brentq(lambda r: slope(r, 0.0), 0.3, 0.4, xtol=1e-12)
print(f"  r_lo = {rlo:.9f}   (batch M: 0.355813182)   diff {rlo - 0.355813182:.1e}   [{time.time() - T0:.1f}s]")
rhi = brentq(lambda r: slope(r, 1e5, 1e-8), 0.55, 0.65, xtol=1e-12)
print(f"  r at a_het(1e5) = 0: {rhi:.7f}   (batch M a_inf root 0.601353970; expected proxy offset ~ +6e-7)   [{time.time() - T0:.1f}s]")


def mmin(fun, e):
    xs = np.linspace(0, 1, 41)
    v = [fun(e, x * (1 - e)) for x in xs]
    i = int(np.argmin(v))
    res = minimize_scalar(lambda x: fun(e, x * (1 - e)), bounds=(xs[max(i - 1, 0)], xs[min(i + 1, 40)]), method="bounded",
                          options={"xatol": 1e-10})
    return min(res.fun, v[0], v[-1])


def G(r, kind):
    fun = (lambda e, w: dq(r, e, w, 0.0)) if kind == "q" else (lambda e, w: dhet(r, e, w, 0.0))
    e0 = eta0(r, 0.0)
    b = e0 * 1.01
    while mmin(fun, b) <= EPS: b *= 1.2
    es = brentq(lambda e: mmin(fun, e) - EPS, b / 1.2 if b > e0 * 1.01 else e0, b, xtol=1e-14)
    return es / e0 - 1


for r, ref in ((1.0, 0.232282), (1.5, 0.335631)):
    Gq, Gh = G(r, "q"), G(r, "het")
    print(f"  r {r}: G(0) {Gq:.6f}  G_het(0) {Gh:.6f}  R {Gh / Gq:.6f}   (batch M: {ref})   [{time.time() - T0:.1f}s]")


# ------------------------------------------------------------------ I model (F-last order), r = 0.5
def Imodel(eta, x, y, nb, r=0.5):
    a = 2 * nb + 1
    th = np.block([[a * np.eye(2), np.sqrt(a * a - 1) * np.diag([1, -1])], [np.sqrt(a * a - 1) * np.diag([1, -1]), a * np.eye(2)]])
    # modes: 0 Q, 1 S, 2 Ea, 3 Eb, 4 Ra, 5 Rb, 6 vac ; thermal pairs (Ea, Ra), (Eb, Rb)
    V = embed([tmsv(r)], 7)
    for e_, r_ in ((2, 4), (3, 5)):
        ii = idx([e_, r_]); V[np.ix_(ii, ii)] = th
    t1 = 1 - (1 - x) * (1 - eta)
    for (i, j, tau) in ((1, 3, t1), (1, 2, eta / t1), (4, 6, y)):
        T = bs(7, i, j, tau); V = T @ V @ T.T
    return V


nb, y = 0.1, 0.5
e0 = brentq(lambda e: MI(Imodel(e, 0, 0, nb), [0], [1]) - EPS, 1e-5, 1 - 1e-9, xtol=1e-15)
I0i = MI(Imodel(e0, 0, 0, nb), [0], [1])


def bq(th, phi=0.0, hh=1e-6):
    out = []
    for w in (hh, 2 * hh):
        V = Imodel(e0, w / (1 - e0), y, nb)
        a, b = idx([0, 1]), idx([2, 4])
        v = np.array([np.cos(th), np.sin(th) * np.sin(phi), -np.sin(th) * np.cos(phi), 0.0])  # (xF, pF, xR, pR)
        C = V[np.ix_(a, b)] @ v
        Vc = V[np.ix_(a, a)] - np.outer(C, C) / (v @ V[np.ix_(b, b)] @ v)
        out.append(MI(Vc, [0], [1]) - I0i)
    return (2 * out[0] - out[1] / 2) / hh


ths = np.linspace(0, np.pi, 181)
vals = [bq(t) for t in ths]
i = int(np.argmin(vals))
res = minimize_scalar(bq, bounds=(ths[max(i - 1, 0)], ths[min(i + 1, 180)]), method="bounded", options={"xatol": 1e-9})
V = Imodel(e0, 1e-6 / (1 - e0), y, nb)
Vc = cond(V, [0, 1], [2, 4], np.eye(4))
bh = (MI(Vc, [0], [1]) - I0i) / 1e-6
print(f"  I model n 0.1 y 0.5: eta*_empty {e0:.8f}; best joint-homodyne slope {res.fun:.6f} at th {res.x:.5f} "
      f"(batch M quad_form: -0.322487);  heterodyne slope {bh:.6f} (batch M: 0.10216)   [{time.time() - T0:.1f}s]")
print(f"[indep done in {time.time() - T0:.1f}s]")
