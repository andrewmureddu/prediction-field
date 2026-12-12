"""
Batch L core: analytic slopes at w -> 0 behind addendum K's thresholds.
Predictions: claude/predictions_gauss_l.md (sha256 37fc11734cad519f..., frozen 2026-11-22 03:50 UTC).

- H_slope_fd / I_slope_fd: finite-difference slope d(delta_M - I0)/dw at w = h (kcore conditioning).
- H_slope_cf: closed-form slope for a heterodyne record in the H model. At w -> 0 the QS' marginal does not
  depend on w, and conditioning on F's heterodyne gives dX = -(w/2) u u^T, dP = -(w/2) up up^T with
  u = (s, sqrt(eta)(c-1)), up = (-s, sqrt(eta)(c-1)). The slope is the directional derivative of
  I(Q:S') = g(nuQ) + g(nuS) - g(nu+) - g(nu-) along that perturbation, with the explicit two-mode formulas
  Delta = x1 p1 + x2 p2 + 2 k m, Det = det X det P, nu+-^2 = (Delta +- sqrt(Delta^2 - 4 Det))/2, and
  g'(nu) = (1/2) log2((nu + 1)/(nu - 1)).
- full-covariance general Gaussian measurement with an arbitrary 2x2 seed sigma (rotated squeezing, noise), for L0a.
"""
import mpmath as mp
import kcore as k

LN2 = mp.log(2)


def gp(nu):
    """g'(nu) in bits."""
    return mp.log((nu + 1) / (nu - 1)) / (2 * LN2)


# ------------------------------------------------------------------ closed-form H slope
def H_slope_cf(eta, nb, r=k.R0):
    eta, nb, r = mp.mpf(eta), mp.mpf(nb), mp.mpf(r)
    c = mp.cosh(2 * r); s = mp.sqrt(c * c - 1)
    nu = 2 * nb * (1 - eta)
    x1 = c; x2 = 1 + eta * (c - 1) + nu; kk = mp.sqrt(eta) * s
    p1, p2, m = x1, x2, -kk
    u = (s, mp.sqrt(eta) * (c - 1)); up = (-s, mp.sqrt(eta) * (c - 1))
    # perturbation per unit w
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
    out = gp(nQ) * dnQ + gp(nS) * dnS
    for sg in (1, -1):
        n2 = (Dl + sg * R) / 2
        nn = mp.sqrt(n2)
        dn = (dDl + sg * dR) / 4 / nn
        if nn - 1 > mp.mpf(10) ** (-mp.mp.dps // 2):
            out -= gp(nn) * dn
    return out


def H_slope_fd(eta, nb, r=k.R0, h=None, zx=1, zp=1):
    h = h or mp.mpf("1e-12")
    eta = mp.mpf(eta)
    x = h / (1 - eta)
    return (k.H_delta_M(eta, x, nb, zx, zp, r) - k.H_I0(eta, nb, r)) / h


def H_eta_empty(nb, r=k.R0):
    return k.root_bisect(lambda e: k.H_I0(e, nb, r) - k.EPS, mp.mpf("1e-6"), mp.mpf(1) - mp.mpf("1e-12"),
                         mp.mpf(10) ** (-mp.mp.dps + 8))


def H_a_cf(nb, r=k.R0):
    e0 = H_eta_empty(nb, r)
    return H_slope_cf(e0, nb, r), e0


# ------------------------------------------------------------------ full-covariance general measurement (L0a)
def full_from_XP(X, P):
    n = X.rows
    V = mp.zeros(2 * n)
    for i in range(n):
        for j in range(n):
            V[2 * i, 2 * j] = X[i, j]; V[2 * i + 1, 2 * j + 1] = P[i, j]
    return V


def Omega(n):
    O = mp.zeros(2 * n)
    for i in range(n):
        O[2 * i, 2 * i + 1] = 1; O[2 * i + 1, 2 * i] = -1
    return O


def ent_full(V):
    n = V.rows // 2
    L = mp.cholesky(V)
    Hm = (L.T * Omega(n) * L) * mp.mpc(0, 1)
    ev = mp.eighe(Hm, eigvals_only=True)
    nus = sorted(abs(mp.re(e)) for e in ev)[::2]
    return mp.fsum(k.g(v) for v in nus)


def subm(V, idx): return mp.matrix([[V[i, j] for j in idx] for i in idx])


def mi_full(V, A, B):
    ix = lambda ms: [2 * m + q for m in ms for q in (0, 1)]
    return ent_full(subm(V, ix(A))) + ent_full(subm(V, ix(B))) - ent_full(subm(V, ix(A + B)))


def seed(z, theta, tau=0):
    ct, st = mp.cos(theta), mp.sin(theta)
    Rm = mp.matrix([[ct, -st], [st, ct]])
    return Rm * mp.diag([mp.mpf(z) * (1 + tau), (1 + tau) / mp.mpf(z)]) * Rm.T


def H_delta_sigma(eta, x, nb, sig, r=k.R0):
    X, P = k.H_XP(eta, x, nb, r)
    V = full_from_XP(X, P)
    A = [0, 1, 2, 3]; B = [4, 5]
    VA = subm(V, A); VB = subm(V, B) + sig
    C = mp.matrix([[V[i, j] for j in B] for i in A])
    Vc = VA - C * mp.inverse(VB) * C.T
    return mi_full(Vc, [0], [1])


def H_slope_sigma(eta, nb, sig, r=k.R0, h=None):
    h = h or mp.mpf("1e-12")
    eta = mp.mpf(eta)
    return (H_delta_sigma(eta, h / (1 - eta), nb, sig, r) - k.H_I0(eta, nb, r)) / h


# ------------------------------------------------------------------ I model slope (heterodyne key)
def I_eta_empty(nb, r=k.R0):
    return k.root_bisect(lambda e: k.I_I0(e, nb, r) - k.EPS, mp.mpf("1e-5"), mp.mpf(1) - mp.mpf("1e-9"),
                         mp.mpf(10) ** (-mp.mp.dps + 8))


def I_slope_fd(eta, y, nb, r=k.R0, h=None):
    h = h or mp.mpf("1e-12")
    eta = mp.mpf(eta)
    return (k.I_delta_het(eta, h / (1 - eta), y, nb, r) - k.I_I0(eta, nb, r)) / h
