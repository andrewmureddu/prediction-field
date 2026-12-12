"""
Batch L, independent spot-check. Imports none of kcore.py, lcore.py, lscore.py, ldiag.py.
Route: numpy double precision, full interleaved (x, p) covariances, explicit symplectic beam splitters and thermal
modes as two-mode squeezed purifications; heterodyne done physically (50:50 beam splitter with a fresh vacuum
ancilla, x-homodyne on one port, p-homodyne on the other, Moore-Penrose Schur complement); homodyne by the same
pinv route; entropies from |eig(i Omega V)|; slopes by finite difference at w = 1e-7; y0 by bisection on the slope
(not by the linear formula); thresholds by bisection.
python3 indep_l.py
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


def cond(V, keep, quads):
    A, B, C = V[np.ix_(keep, keep)], V[np.ix_(quads, quads)], V[np.ix_(keep, quads)]
    return A - C @ np.linalg.pinv(B) @ C.T


def het(V, n, keep_modes, meas):
    m = len(meas)
    W = np.eye(2 * (n + m)); W[:2 * n, :2 * n] = V
    quads = []
    for j, mm in enumerate(meas):
        M = BS(n + m, mm, n + j, 0.5); W = M @ W @ M.T
        quads += [2 * mm, 2 * (n + j) + 1]
    return cond(W, ix(keep_modes), quads)


def bisect(fn, a, b, tol=1e-12):
    fa = fn(a)
    while b - a > tol:
        mid = 0.5 * (a + b); fm = fn(mid)
        if (fm <= 0) == (fa <= 0): a, fa = mid, fm
        else: b = mid
    return 0.5 * (a + b)


# H model: Q S F Fbar, S' noise added directly
def Hs(eta, x, nb, r):
    V = np.eye(8); V[:4, :4] = TMS(np.cosh(2 * r))
    wFb = (1 - x) * (1 - eta); t1 = 1 - wFb
    M = BS(4, 1, 3, t1); V = M @ V @ M.T
    M = BS(4, 1, 2, eta / t1); V = M @ V @ M.T
    V[np.ix_(ix([1]), ix([1]))] += 2 * nb * (1 - eta) * np.eye(2)
    return V


def HI0(eta, nb, r): return MI(Hs(eta, 0.0, nb, r), [0], [1])
def He0(nb, r): return bisect(lambda e: HI0(e, nb, r) - EPS, 1e-6, 0.999999)


def Hslope(nb, r, mode="het", h=1e-7):
    e0 = He0(nb, r); V = Hs(e0, h / (1 - e0), nb, r)
    Vc = het(V, 4, [0, 1], [2]) if mode == "het" else cond(V, ix([0, 1]), [4])  # x-homodyne of F
    return (MI(Vc, [0], [1]) - EPS) / h


# I model: Q S E_F E_Fb R_F R_Fb A
def Is(eta, x, y, nb, r):
    V = np.eye(14); V[:4, :4] = TMS(np.cosh(2 * r))
    for e, rr in ((2, 4), (3, 5)):
        ii = ix([e]) + ix([rr]); V[np.ix_(ii, ii)] = TMS(2 * nb + 1)
    wFb = (1 - x) * (1 - eta); t1 = 1 - wFb
    for (i, j, T) in ((1, 3, t1), (1, 2, eta / t1), (4, 6, y)):
        M = BS(7, i, j, T); V = M @ V @ M.T
    return V


def Ie0(nb, r=0.5): return bisect(lambda e: MI(Is(e, 0, 0, nb, r), [0], [1]) - EPS, 1e-5, 0.9999)


def Islope(nb, y, r=0.5, h=1e-7, e0=None):
    e0 = e0 if e0 is not None else Ie0(nb, r)
    Vc = het(Is(e0, h / (1 - e0), y, nb, r), 7, [0, 1], [2, 4])
    return (MI(Vc, [0], [1]) - EPS) / h


print("== H model")
nbc = bisect(lambda nb: Hslope(nb, 0.5), 0.05, 0.3, 1e-8)
print(f"  nbar_c(r 0.5) = {nbc:.6f}   (lscore: 0.2092282)")
print(f"  x-homodyne slope / heterodyne slope at nbar 1, r 0.5: {Hslope(1, 0.5, 'hom') / Hslope(1, 0.5):.6f}   (L0a: 1)")
for nb in (0, 1, 10, 100):
    print(f"  r 1, nbar {nb:>3}: slope {Hslope(nb, 1.0):.6f}   (lscore: -0.0516 / -0.0480 / -0.0457 / -0.0453)")
print(f"  r 0.25, nbar 0: slope {Hslope(0, 0.25):.6f}   (lscore: +0.002595)")
rlo = bisect(lambda r: Hslope(0, r), 0.25, 0.5, 1e-7)
print(f"  r_lo = {rlo:.5f}   (ldiag E2: 0.3558132)   [{time.time() - T0:.0f}s]", flush=True)

print("== I model")
nci = bisect(lambda nb: Islope(nb, 0.0), 0.01, 0.1, 1e-8)
print(f"  nbar_c^I = {nci:.6f}   (lscore: 0.0337495)")
n1 = bisect(lambda nb: Islope(nb, 1.0), 0.25, 0.4, 1e-7)
print(f"  nbar_1 (b(1) = 0) = {n1:.6f}   (ldiag E3: 0.3178467)")
e10 = Ie0(10.0)
y0 = bisect(lambda y: Islope(10.0, y, e0=e10), 0.01, 0.9, 1e-8)
print(f"  y0(nbar 10) by bisection on the slope = {y0:.6f}   (lscore: 0.1744795)")
print(f"  b(0.5)/((b(0)+b(1))/2) at nbar 10: {Islope(10.0, 0.5, e0=e10) / ((Islope(10.0, 0, e0=e10) + Islope(10.0, 1, e0=e10)) / 2):.6f}   (L0b: 1)")
print(f"[indep done in {time.time() - T0:.1f}s]")
