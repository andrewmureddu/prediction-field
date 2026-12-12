"""
Batch M core: the r-window in closed form, the quantum fraction across r, the key's dead zone, J's r_c.
Predictions: claude/predictions_gauss_m.md (sha256 b5093c4a47589226..., frozen 2026-11-22 07:51:54 UTC).

n = 0 (pure loss), N = sinh^2 r, h(n) = (n+1)log2(n+1) - n log2 n:
  I0(eta)        = h(N) + h(eta N) - h((1-eta) N)
  delta_q(eta,w) = h((1-w)N) + h((eta+w)N) - h(wN) - h((1-eta-w)N)
  delta_het      = I_TL(N', eta/(1-w)),  N' = lam^2(1-w)/(1-lam^2(1-w)), lam = tanh r
  a_het(0)       = -N(N+1)h'(N) - eta N^2 h'(eta N) + (N(N+1) - eta N^2) h'((1-eta)N)
n -> infinity: eta -> 1 with nu = 2 n (1-eta) -> 2m fixed; a_inf = L's closed-form slope at eta = 1 and that nu.
I model key: homodyne of a generalized quadrature v of (F, R^y) gives slope b(v) = v^T A v / (v^T V_K v).
"""
import mpmath as mp
import kcore as k
import lcore as L

LN2 = mp.log(2)


def h(n):
    n = mp.mpf(n)
    if n <= 0: return mp.mpf(0)
    return ((n + 1) * mp.log(n + 1) - n * mp.log(n)) / LN2


def hp(n): return mp.log((n + 1) / n) / LN2


def Nof(r): return mp.sinh(mp.mpf(r)) ** 2


def I_TL(N, eta): return h(N) + h(eta * N) - h((1 - eta) * N)


def I0_pl(eta, r): return I_TL(Nof(r), mp.mpf(eta))


def dq_pl(eta, w, r):
    N = Nof(r); eta, w = mp.mpf(eta), mp.mpf(w)
    return h((1 - w) * N) + h((eta + w) * N) - h(w * N) - h((1 - eta - w) * N)


def dhet_pl(eta, w, r):
    lam2 = mp.tanh(mp.mpf(r)) ** 2; eta, w = mp.mpf(eta), mp.mpf(w)
    Np = lam2 * (1 - w) / (1 - lam2 * (1 - w))
    return I_TL(Np, eta / (1 - w))


def a_pl(eta, r):
    N = Nof(r); eta = mp.mpf(eta)
    return -N * (N + 1) * hp(N) - eta * N * N * hp(eta * N) + (N * (N + 1) - eta * N * N) * hp((1 - eta) * N)


def eta_empty_pl(r, tol=None):
    tol = tol or mp.mpf(10) ** (-mp.mp.dps + 6)
    return k.root_bisect(lambda e: I0_pl(e, r) - k.EPS, mp.mpf(10) ** (-mp.mp.dps // 2), mp.mpf(1) - mp.mpf("1e-12"), tol)


def a0_cf(r): return a_pl(eta_empty_pl(r), r)


# ---------------------------------------------------------------- gains at n = 0 from the closed forms
XG = [mp.mpf(0)] + [mp.mpf(10) ** (-p) for p in (8, 7, 6, 5, 4)] + [mp.mpf(v) for v in ("3e-4", "1e-3", "3e-3", "0.01", "0.02")] \
     + [mp.mpf(i) / 40 for i in range(1, 41)]


def minx(fn, tol=None):
    tol = tol or mp.mpf(10) ** (-(mp.mp.dps // 2))
    vals = [fn(x) for x in XG]
    i = min(range(len(XG)), key=lambda j: vals[j])
    lo, hi = XG[max(i - 1, 0)], XG[min(i + 1, len(XG) - 1)]
    v, xm = k.golden(fn, lo, hi, tol * max(hi, mp.mpf(10) ** -8))
    for j in (0, len(XG) - 1):
        if vals[j] <= v: v, xm = vals[j], XG[j]
    return v, xm


def gain_pl(r, kind, etol=None):
    """G = eta*_M / eta*_empty - 1 at n = 0 (kind 'q' or 'het'); returns (G, x*, eta0, eta*)."""
    etol = etol or mp.mpf(10) ** (-mp.mp.dps + 8)
    d = dq_pl if kind == "q" else dhet_pl
    e0 = eta_empty_pl(r)
    m = lambda e: minx(lambda x: d(e, x * (1 - e), r))
    m0, _ = m(e0)
    if m0 >= k.EPS - mp.mpf(10) ** (-mp.mp.dps + 10):
        return mp.mpf(0), mp.mpf(0), e0, e0
    es = k.H_eta_star(lambda e: m(e)[0], e0 * (1 - mp.mpf(10) ** (-mp.mp.dps // 2)), etol * e0)
    return es / e0 - 1, m(es)[1], e0, es


# ---------------------------------------------------------------- n -> infinity limit of the heterodyne slope
def slope_cf_nu(eta, nu, r):
    """lcore.H_slope_cf with the noise nu on S' given directly (eta may be 1)."""
    eta, nu, r = mp.mpf(eta), mp.mpf(nu), mp.mpf(r)
    c = mp.cosh(2 * r); s = mp.sqrt(c * c - 1)
    x1 = c; x2 = 1 + eta * (c - 1) + nu; kk = mp.sqrt(eta) * s
    p1, p2, m = x1, x2, -kk
    u = (s, mp.sqrt(eta) * (c - 1)); up = (-s, mp.sqrt(eta) * (c - 1))
    dx1, dx2, dk = -u[0] ** 2 / 2, -u[1] ** 2 / 2, -u[0] * u[1] / 2
    dp1, dp2, dm = -up[0] ** 2 / 2, -up[1] ** 2 / 2, -up[0] * up[1] / 2
    nQ, nS = mp.sqrt(x1 * p1), mp.sqrt(x2 * p2)
    dnQ = (dx1 * p1 + x1 * dp1) / (2 * nQ)
    dnS = (dx2 * p2 + x2 * dp2) / (2 * nS)
    Dl = x1 * p1 + x2 * p2 + 2 * kk * m
    dDl = dx1 * p1 + x1 * dp1 + dx2 * p2 + x2 * dp2 + 2 * (dk * m + kk * dm)
    dX, dP = x1 * x2 - kk * kk, p1 * p2 - m * m
    Det = dX * dP
    ddX = dx1 * x2 + x1 * dx2 - 2 * kk * dk
    ddP = dp1 * p2 + p1 * dp2 - 2 * m * dm
    dDet = ddX * dP + dX * ddP
    R = mp.sqrt(Dl * Dl - 4 * Det)
    dR = (Dl * dDl - 2 * dDet) / R
    out = L.gp(nQ) * dnQ + L.gp(nS) * dnS
    for sg in (1, -1):
        nn = mp.sqrt((Dl + sg * R) / 2)
        dn = (dDl + sg * dR) / 4 / nn
        if nn - 1 > mp.mpf(10) ** (-mp.mp.dps // 2):
            out -= L.gp(nn) * dn
    return out


def I0_nu(nu, r):
    X, P = k.H_XP(1, 0, 0, mp.mpf(r), nu=mp.mpf(nu))
    return k.mi(X, P, [0], [1])


def nu_inf(r):
    """nu with I(Q:S') = eps at eta = 1 (S' = S plus classical noise nu)."""
    lo, hi = mp.mpf("1e-6"), mp.mpf(10)
    while I0_nu(hi, r) > k.EPS: hi *= 10
    return k.root_bisect(lambda v: k.EPS - I0_nu(v, r), lo, hi, mp.mpf(10) ** (-mp.mp.dps + 8))


def a_inf(r): return slope_cf_nu(1, nu_inf(r), r)


def nbar_c(r, lo, hi):
    return k.root_bisect(lambda nb: L.H_a_cf(nb, r)[0], mp.mpf(lo), mp.mpf(hi), mp.mpf(10) ** (-12) * mp.mpf(hi))


# ---------------------------------------------------------------- I model: generalized-quadrature readout of the key
def I_full(eta, x, y, nb, r=k.R0):
    X, P = k.I_XP(eta, x, y, nb, r)
    return L.full_from_XP(X, P)


KEY = [4, 5, 8, 9]          # x_F, p_F, x_R, p_R (modes 2 and 4)
QS = [0, 1, 2, 3]


def I_delta_quad(V, v):
    """I(Q:S') after homodyning generalized quadrature v (4-vector over KEY)."""
    VA = L.subm(V, QS)
    VB = L.subm(V, KEY)
    C = mp.matrix([[V[i, j] for j in KEY] for i in QS])
    vv = mp.matrix(v)
    Cv = C * vv
    den = (vv.T * VB * vv)[0, 0]
    Vc = VA - Cv * Cv.T / den
    return L.mi_full(Vc, [0], [1]), den


def I_delta_sig(V, sig):
    VA = L.subm(V, QS); VB = L.subm(V, KEY) + sig
    C = mp.matrix([[V[i, j] for j in KEY] for i in QS])
    return L.mi_full(VA - C * mp.inverse(VB) * C.T, [0], [1])


def key_A(eta, y, nb, r=k.R0, h=None):
    """A (4x4) with b(v) = v^T A v / (v^T V_K v); fitted exactly from 10 directions. Returns A, V_K, V, I0, h."""
    h = h or mp.mpf("1e-12")
    eta = mp.mpf(eta)
    V = I_full(eta, h / (1 - eta), y, nb, r)
    I0 = k.I_I0(eta, nb, r)
    VK = L.subm(V, KEY)
    q = {}
    def qv(v):
        d, den = I_delta_quad(V, v)
        return (d - I0) / h * den
    A = mp.zeros(4)
    for i in range(4):
        e = [0] * 4; e[i] = 1
        A[i, i] = qv(e)
    for i in range(4):
        for j in range(i + 1, 4):
            e = [0] * 4; e[i] = 1; e[j] = 1
            A[i, j] = A[j, i] = (qv(e) - A[i, i] - A[j, j]) / 2
    return A, VK, V, I0, h


def quad_form_pred(A, VK, v):
    vv = mp.matrix(v)
    return (vv.T * A * vv)[0, 0] / (vv.T * VK * vv)[0, 0]
