"""
Addendum H independent spot-check. Imports neither copy_worth.py nor gauss_core.py.
Different route: the full pure state of (Q, S, e1, e2) is built as a 4-mode covariance, beam splitters applied as
explicit symplectic matrices (F taken directly, Fbar implicit), noise added to S', symplectic spectra by a direct
eigen-decomposition of i·Omega·V; thresholds found by a dense eta grid and plain bisection, the best share by a
golden-section search.
python3 indep_h.py   (about a minute)
"""
import numpy as np

EPS = 0.05


def h(nu):
    nu = np.maximum(nu, 1.0); t = (nu - 1) / 2
    return float(np.sum((t + 1) * np.log2(t + 1) - np.where(t > 0, t * np.log2(np.where(t > 0, t, 1)), 0)))


def spec(V):
    n = V.shape[0] // 2
    Om = np.kron(np.eye(n), [[0, 1], [-1, 0]])
    ev = np.abs(np.linalg.eigvals(1j * Om @ V))
    return np.sort(ev)[::2]


def ent(V, modes):
    ii = [2 * m + q for m in modes for q in (0, 1)]
    return h(spec(V[np.ix_(ii, ii)]))


def build(eta, x, r, nb):
    c = np.cosh(2 * r); s = np.sinh(2 * r)
    V = np.eye(8)
    V[0, 0] = V[1, 1] = V[2, 2] = V[3, 3] = c
    V[0, 2] = V[2, 0] = s; V[1, 3] = V[3, 1] = -s
    def BS(i, j, T):
        T = min(max(T, 0.0), 1.0); M = np.eye(8); a, b = np.sqrt(T), np.sqrt(1 - T)
        for q in (0, 1):
            M[2 * i + q, 2 * i + q] = a; M[2 * j + q, 2 * j + q] = a
            M[2 * i + q, 2 * j + q] = -b; M[2 * j + q, 2 * i + q] = b
        return M
    w = x * (1 - eta)
    # first send w to mode 2 (F), then of the remainder keep eta/(1-w) in S, rest to mode 3 (Fbar)
    M1 = BS(1, 2, 1 - w); V = M1 @ V @ M1.T
    M2 = BS(1, 3, eta / (1 - w) if w < 1 else 1.0); V = M2 @ V @ M2.T
    V[2, 2] += 2 * nb * (1 - eta); V[3, 3] += 2 * nb * (1 - eta)
    return V


def dlt(eta, x, r, nb):
    V = build(eta, x, r, nb)
    if x == 0: return ent(V, [0]) + ent(V, [1]) - ent(V, [0, 1])
    return ent(V, [0, 2]) + ent(V, [1, 2]) - ent(V, [2]) - ent(V, [0, 1, 2])


def golden(fn, a=0.0, b=1.0, it=60):
    gr = (np.sqrt(5) - 1) / 2
    c1, c2 = b - gr * (b - a), a + gr * (b - a)
    f1, f2 = fn(c1), fn(c2)
    for _ in range(it):
        if f1 < f2: b, c2, f2 = c2, c1, f1; c1 = b - gr * (b - a); f1 = fn(c1)
        else: a, c1, f1 = c1, c2, f2; c2 = a + gr * (b - a); f2 = fn(c2)
    xm = (a + b) / 2
    return min((fn(xm), xm), (fn(0.0), 0.0), (fn(1.0), 1.0))


def bisect(fn, a, b, it=50):
    for _ in range(it):
        m = (a + b) / 2
        if fn(m): a = m
        else: b = m
    return a


def thresholds(r, nb):
    grid = np.linspace(1e-3, 0.995, 400)
    e0i = max(i for i, e in enumerate(grid) if dlt(e, 0, r, nb) <= EPS)
    e0 = bisect(lambda e: dlt(e, 0, r, nb) <= EPS, grid[e0i], grid[e0i + 1])
    ok = lambda e: golden(lambda x: dlt(e, x, r, nb))[0] <= EPS
    lo = e0
    step = (1 - e0) / 40
    hi = lo + step
    while hi < 0.999 and ok(hi): lo, hi = hi, hi + step
    ea = bisect(ok, lo, min(hi, 0.999))
    return e0, ea, golden(lambda x: dlt(ea, x, r, nb))[1]


print("independent recomputation (r = 0.5 unless stated)")
for nb in (0.0, 0.01, 0.5, 2.0, 100.0):
    e0, ea, x = thresholds(0.5, nb)
    print(f"  nbar {nb:6}: eta*_empty {e0:.5f}  eta*_any {ea:.5f}  ratio {ea / e0:.4f}  best share {x:.3f}")
for r in (0.25, 1.0):
    e0, ea, x = thresholds(r, 0.0)
    print(f"  r {r}, nbar 0: ratio {ea / e0:.4f}")
print(f"  J(0.5) at eta 0.03: nbar 0 {dlt(0.03, .5, .5, 0) - dlt(0.03, 0, .5, 0):+.5f},  nbar 0.5 {dlt(0.03, .5, .5, .5) - dlt(0.03, 0, .5, .5):+.5f}")
