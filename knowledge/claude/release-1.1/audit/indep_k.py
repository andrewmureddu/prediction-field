"""
Addendum K, independent spot-check. Imports none of kcore.py, kscore.py, kdiag.py, gauss_core.py.
Route: full interleaved (x, p) covariances of every mode (vacuum = identity), explicit symplectic beam splitters,
heterodyne done physically as a 50:50 beam splitter with a vacuum ancilla followed by x-homodyne on one port and
p-homodyne on the other (Moore-Penrose Schur complement), entropies from |eig(i Omega V)| in nats converted to bits,
bisection thresholds, dense-grid + ternary minimisation over x.
python3 indep_k.py
"""
import numpy as np, time

T0 = time.time()
EPS = 0.05
LN2 = np.log(2.0)


def Om(n): return np.kron(np.eye(n), np.array([[0.0, 1.0], [-1.0, 0.0]]))
def ix(ms): return [2 * m + q for m in ms for q in (0, 1)]


def H(V, ms):
    W = V[np.ix_(ix(ms), ix(ms))]
    ev = np.sort(np.abs(np.linalg.eigvals(1j * Om(len(ms)) @ W)).real)[::2]
    out = 0.0
    for l in ev:
        if l > 1 + 1e-15:
            a, b = (l + 1) / 2, (l - 1) / 2
            out += a * np.log(a) - b * np.log(b)
    return out / LN2


def MI(V, A, B): return H(V, A) + H(V, B) - H(V, A + B)


def BS(n, i, j, T):
    T = min(max(T, 0.0), 1.0)
    M = np.eye(2 * n); a, b = np.sqrt(T), np.sqrt(1 - T)
    for q in (0, 1):
        M[2 * i + q, 2 * i + q] = a; M[2 * j + q, 2 * j + q] = a
        M[2 * i + q, 2 * j + q] = b; M[2 * j + q, 2 * i + q] = -b
    return M


def TMS(c):
    s = np.sqrt(c * c - 1)
    return np.array([[c, 0, s, 0], [0, c, 0, -s], [s, 0, c, 0], [0, -s, 0, c]])


def homodyne(V, keep, quads):
    """condition on homodyne of the listed quadrature indices (global); return covariance of `keep` (global idx)."""
    A, Bq = V[np.ix_(keep, keep)], V[np.ix_(quads, quads)]
    C = V[np.ix_(keep, quads)]
    return A - C @ np.linalg.pinv(Bq) @ C.T


def het_read(V, n, keep_modes, meas_modes):
    """heterodyne each mode in meas_modes via BS(50:50) with a fresh vacuum ancilla, then x on one port, p on the other."""
    m = len(meas_modes)
    W = np.eye(2 * (n + m)); W[:2 * n, :2 * n] = V
    quads = []
    for j, mm in enumerate(meas_modes):
        anc = n + j
        M = BS(n + m, mm, anc, 0.5); W = M @ W @ M.T
        quads += [2 * mm, 2 * anc + 1]
    keep = ix(keep_modes)
    return homodyne(W, keep, quads)


# ------------------------------------------------------------------ H model: modes Q S' F Fbar
def Hstate(eta, x, nb, r=0.5):
    V = np.eye(8); V[:4, :4] = TMS(np.cosh(2 * r))
    wF, wFb = x * (1 - eta), (1 - x) * (1 - eta)
    t1 = 1 - wFb
    M = BS(4, 1, 3, t1); V = M @ V @ M.T
    M = BS(4, 1, 2, eta / t1 if t1 > 0 else 1.0); V = M @ V @ M.T
    V[np.ix_(ix([1]), ix([1]))] += 2 * nb * (1 - eta) * np.eye(2)
    return V


def I0(eta, nb): return MI(Hstate(eta, 0.0, nb), [0], [1])


def dhet(eta, x, nb):
    Vc = het_read(Hstate(eta, x, nb), 4, [0, 1], [2])
    return MI(Vc, [0], [1])


def bisect(fn, a, b, tol=1e-13):
    fa = fn(a)
    while b - a > tol:
        mid = 0.5 * (a + b); fm = fn(mid)
        if (fm <= 0) == (fa <= 0): a, fa = mid, fm
        else: b = mid
    return 0.5 * (a + b)


def tern(fn, a, b, it=90):
    for _ in range(it):
        m1, m2 = a + (b - a) / 3, b - (b - a) / 3
        if fn(m1) < fn(m2): b = m2
        else: a = m1
    xm = 0.5 * (a + b); return fn(xm), xm


def mnx(fn, n=101):
    xs = np.concatenate([[0, 1e-4, 1e-3, 3e-3], np.linspace(0.01, 1, n)])
    v = np.array([fn(x) for x in xs]); i = int(v.argmin())
    best = tern(fn, xs[max(i - 1, 0)], xs[min(i + 1, len(xs) - 1)])
    for j in (0, len(xs) - 1):
        if v[j] <= best[0]: best = (v[j], xs[j])
    return best


def Ghet(nb):
    e0 = bisect(lambda e: I0(e, nb) - EPS, 1e-5, 0.999)
    mf = lambda e: mnx(lambda x: dhet(e, x, nb))[0] - EPS
    a = e0 * (1 - 1e-9); b = a
    while True:
        b = b + (1 - b) / 3
        if mf(b) > 0: break
        a = b
    es = bisect(mf, a, b, 1e-12)
    return es / e0 - 1, mnx(lambda x: dhet(es, x, nb))[1], e0


print("== H model (heterodyne via BS + two homodynes)")
J = dhet(0.03, 0.5, 0) - I0(0.03, 0)
print(f"  J_het(0.03, 0.5, nbar 0) = {J:.7f}   (kscore: -0.0017574)")
for nb, ref in ((0.0, "0.0333544 x* 0.4614"), (0.01, "0.0182535 x* 0.3503"), (0.3, "0 (x* 0)")):
    G, xs, e0 = Ghet(nb)
    print(f"  nbar {nb}: G_het {G:.7f}  x* {xs:.4f}   (kscore: {ref})   [{time.time() - T0:.0f}s]", flush=True)
h = 1e-7
sl = lambda nb: (dhet(bisect(lambda e: I0(e, nb) - EPS, 1e-5, 0.999), h, nb) - I0(bisect(lambda e: I0(e, nb) - EPS, 1e-5, 0.999), nb)) / h
nbc = bisect(sl, 0.05, 0.3, 1e-9)
print(f"  slope zero (finite difference h = 1e-7 in x) at nbar_c = {nbc:.6f}   (kdiag E1: 0.2092282)")


# ------------------------------------------------------------------ I model: Q S E_F E_Fb R_F R_Fb A, F-last order
def Istate(eta, x, y, nb, r=0.5):
    V = np.eye(14); V[:4, :4] = TMS(np.cosh(2 * r))
    for e, rr in ((2, 4), (3, 5)):
        T = TMS(2 * nb + 1); ii = ix([e]) + ix([rr])
        V[np.ix_(ii, ii)] = T
    wFb = (1 - x) * (1 - eta); t1 = 1 - wFb
    for (i, j, T) in ((1, 3, t1), (1, 2, eta / t1), (4, 6, y)):
        M = BS(7, i, j, T); V = M @ V @ M.T
    return V


def Idhet(eta, x, y, nb):
    Vc = het_read(Istate(eta, x, y, nb), 7, [0, 1], [2, 4])
    return MI(Vc, [0], [1])


print("== I model (heterodyne of F and R_F^y)")
nb = 1.0
e0 = bisect(lambda e: MI(Istate(e, 0, 0, nb), [0], [1]) - EPS, 1e-4, 0.99)
v1 = mnx(lambda x: Idhet(e0, x, 1.0, nb))
print(f"  nbar 1: eta*_empty {e0:.8f}; m_het(y = 1) - eps = {v1[0] - EPS:.6f} at x* {v1[1]:.4f}   (kscore K6: -0.004373, x* 0.0545)")
hh = 1e-7
b = lambda y: (Idhet(e0, hh / (1 - e0), y, nb) - EPS) / hh
y0 = bisect(b, 0.001, 0.5, 1e-9)
print(f"  heterodyne-key threshold y0 (finite difference) = {y0:.6f}   (kdiag E2: 0.1658563)")
mf = lambda e: mnx(lambda x: Idhet(e, x, 1.0, nb), 41)[0] - EPS
a = e0; bb = e0 * 1.02
while mf(bb) <= 0: a, bb = bb, bb * 1.02
es = bisect(mf, a, bb, 1e-10)
print(f"  heterodyne key y = 1: eta*_any/eta*_empty = {es / e0:.5f}   (kdiag E3: 1.08304)   [{time.time() - T0:.0f}s]")
