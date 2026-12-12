"""
Batch N core: the best Gaussian readout of the two-mode key (F, R^y) in the I model, and K7 across r.
Predictions: claude/predictions_gauss_n.md (sha256 cbb4b9ee059e6125..., frozen 2026-11-23 03:50:14 UTC).

First order (eta = eta*_empty, w -> 0): slope of a readout = Tr[A W] (mcore.key_A).
  gen_eig: A v = lam V_K v (Cholesky reduction); lam_1 is the best homodyne slope.
  bstar:   inf over pure two-mode seeds sigma = O diag(e^s1, e^-s1, e^s2, e^-s2) O^T (O passive, from U(2)) of
           Tr[A (V_K + sigma)^-1]; numpy double, many starts. Optionally sigma + B B^T (mixed seeds, unregistered).
  bell:    joint homodyne of commuting (x_F - x_R, p_F + p_R): W = Q (Q^T V_K Q)^-1 Q^T.
Finite w: delta for hom (x_F cos th - x_R sin th), bell, het, q; gains G = eta*/eta*_empty - 1.
"""
import numpy as np
from scipy.optimize import minimize
from scipy.linalg import expm
import mpmath as mp
import kcore as k, lcore as L, mcore as M


# ------------------------------------------------------------------ first order
def gen_eig(A, VK):
    Lc = mp.cholesky(VK)
    Li = mp.inverse(Lc)
    Mm = Li * A * Li.T
    ev, U = mp.eigsy(Mm)
    vecs = Li.T * U
    order = sorted(range(4), key=lambda i: ev[i])
    return [ev[i] for i in order], [vecs[:, i] for i in order]


def to_np(Mx): return np.array([[float(Mx[i, j]) for j in range(Mx.cols)] for i in range(Mx.rows)])


def _passive(params):
    """real orthogonal symplectic in (x1, p1, x2, p2) order from a 2x2 Hermitian generator (4 params)."""
    a, b, c, d = params
    H = np.array([[a, c + 1j * d], [c - 1j * d, b]])
    U = expm(1j * H)
    Re, Im = U.real, U.imag
    O = np.block([[Re, -Im], [Im, Re]])          # (x1, x2, p1, p2)
    P = np.zeros((4, 4)); P[0, 0] = P[1, 2] = P[2, 1] = P[3, 3] = 1   # -> (x1, p1, x2, p2)
    return P @ O @ P.T


SMAX = 10.0


def sigma_pure(p):
    O = _passive(p[:4])
    s1, s2 = SMAX * np.tanh(p[4]), SMAX * np.tanh(p[5])
    D = np.diag([np.exp(s1), np.exp(-s1), np.exp(s2), np.exp(-s2)])
    return O @ D @ O.T


def slope_sigma(An, VKn, sig): return float(np.trace(An @ np.linalg.inv(VKn + sig)))


def bstar(An, VKn, nstart=200, mixed=False, seed=1):
    rng = np.random.default_rng(seed)
    npar = 6 + (10 if mixed else 0)
    def f(p):
        sig = sigma_pure(p)
        if mixed:
            B = np.zeros((4, 4)); B[np.tril_indices(4)] = p[6:]
            sig = sig + B @ B.T
        return slope_sigma(An, VKn, sig)
    best = (np.inf, None)
    for i in range(nstart):
        p0 = rng.normal(size=npar) * np.r_[[2, 2, 2, 2, 1.5, 1.5], [0.3] * (npar - 6)]
        r = minimize(f, p0, method="Nelder-Mead", options=dict(maxiter=4000, xatol=1e-10, fatol=1e-13))
        r = minimize(f, r.x, method="BFGS")
        if r.fun < best[0]: best = (r.fun, r.x)
    return best


def W_quads(VKn, Q):
    return Q @ np.linalg.inv(Q.T @ VKn @ Q) @ Q.T


def bell_slope(An, VKn, c=1.0):
    Q = np.array([[1, 0], [0, 1], [-c, 0], [0, 1 / c]], float)
    return float(np.trace(An @ W_quads(VKn, Q)))


# ------------------------------------------------------------------ finite w readouts (I model)
def d_hom(e, x, y, nb, th):
    V = M.I_full(e, x, y, nb)
    return M.I_delta_quad(V, [mp.cos(th), 0, -mp.sin(th), 0])[0]


def d_bell(e, x, y, nb, c=1):
    V = M.I_full(e, x, y, nb)
    VA = L.subm(V, M.QS); VB = L.subm(V, M.KEY)
    C = mp.matrix([[V[i, j] for j in M.KEY] for i in M.QS])
    c = mp.mpf(c)
    Q = mp.matrix([[1, 0], [0, 1], [-c, 0], [0, 1 / c]])
    G = Q.T * VB * Q
    Vc = VA - C * Q * mp.inverse(G) * Q.T * C.T
    return L.mi_full(Vc, [0], [1])


XGN = [mp.mpf(0)] + [mp.mpf(10) ** (-p) for p in (6, 5, 4)] + [mp.mpf(v) for v in ("1e-3", "3e-3", "0.01", "0.03")] \
      + [mp.mpf(i) / 20 for i in range(1, 21)]


def minx(fn, tol=None):
    tol = tol or mp.mpf("1e-7")
    vals = [fn(x) for x in XGN]
    i = min(range(len(XGN)), key=lambda j: vals[j])
    lo, hi = XGN[max(i - 1, 0)], XGN[min(i + 1, len(XGN) - 1)]
    v, xm = k.golden(fn, lo, hi, tol * max(hi, mp.mpf(10) ** -6))
    for j in range(len(XGN)):
        if vals[j] <= v: v, xm = vals[j], XGN[j]
    return v, xm


THG = [mp.pi * (i - 6) / 12 for i in range(13)]


def m_hom(e, y, nb):
    """min over (x, th) of delta_hom; th grid of 13 on [-pi/2, pi/2] plus golden in the bracket."""
    vals = [minx(lambda x: d_hom(e, x, y, nb, th))[0] for th in THG]
    i = min(range(13), key=lambda j: vals[j])
    lo, hi = THG[max(i - 1, 0)], THG[min(i + 1, 12)]
    v, thm = k.golden(lambda th: minx(lambda x: d_hom(e, x, y, nb, th))[0], lo, hi, mp.mpf("1e-5"))
    if vals[i] < v: v, thm = vals[i], THG[i]
    return v, thm


def m_kind(kind, e, y, nb):
    if kind == "hom": return m_hom(e, y, nb)
    if kind == "bell": return minx(lambda x: d_bell(e, x, y, nb))
    if kind == "het": return minx(lambda x: k.I_delta_het(e, x, y, nb))
    if kind == "q": return minx(lambda x: k.I_delta_q(e, x, y, nb))
    raise ValueError(kind)


def gain_I(kind, y, nb, etol=mp.mpf("1e-7")):
    y, nb = mp.mpf(y), mp.mpf(nb)
    e0 = L.I_eta_empty(nb)
    m0 = m_kind(kind, e0, y, nb)
    if m0[0] >= k.EPS:
        return mp.mpf(0), e0, e0, m0
    es = k.H_eta_star(lambda e: m_kind(kind, e, y, nb)[0], e0, etol * e0)
    return es / e0 - 1, e0, es, m_kind(kind, es * (1 - mp.mpf("1e-6")), y, nb)


# ------------------------------------------------------------------ N5: one-mode records of F at n = 0 (H model)
def gain_H0_z(r, z):
    r = mp.mpf(r); z = mp.mpf(z)
    e0 = M.eta_empty_pl(r)
    d = lambda e, x: k.H_delta_M(e, x, 0, z, 1 / z, r)
    m = lambda e: M.minx(lambda x: d(e, x))
    m0, _ = m(e0)
    if m0 >= k.EPS - mp.mpf(10) ** (-mp.mp.dps + 10):
        return mp.mpf(0), mp.mpf(0), e0
    es = k.H_eta_star(lambda e: m(e)[0], e0 * (1 - mp.mpf(10) ** (-mp.mp.dps // 2)), mp.mpf(10) ** (-mp.mp.dps + 8) * e0)
    return es / e0 - 1, m(es)[1], e0
