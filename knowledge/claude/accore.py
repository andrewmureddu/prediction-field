"""Batch AC core (mpmath): c2 = -c1/2 by parity in lambda = 1/(2N'), N' = N + 1/2; kappa_1.
Predictions: claude/predictions_gauss_ac.md (sha256 13f7d74865051308..., frozen 2026-12-04 03:50:11 UTC).

Imports xcore (batch X) and wcore (batch W) unchanged. Convention (as tscore/xcore):
  n = rho_c (N + 1/2) - 1/2 - c1/N - c2/N^2 - ...,  c1(N) = N (rho_c N - n - offset),  c2(N) = N (c1(N) - c1_inf).
"""
import mpmath as mp
import wcore as W
import xcore as X

mp.mp.dps = 80

MODELS = {"Q": ("q", "Q", "c_q"), "SC": ("q", "SC", "c_sc"), "het": ("het", "Q", "c_het")}


def c1_inf(eps, model):
    return X.formulas(eps)[MODELS[model][2]]


def c2_formula(eps, model):
    """registered: c2 = -c1/2 in every model."""
    return -c1_inf(eps, model) / 2


def kappa1_formula(eps):
    """registered: kappa_1 = kappa_inf (u - 1)/2 = (1 + u)^2 (u - 1)/48, u = 2^(eps/2)."""
    u = mp.power(2, mp.mpf(eps) / 2)
    return (1 + u) ** 2 * (u - 1) / 48


def thr(model, r, eps):
    kind, ent, _ = MODELS[model]
    return X.threshold(kind, r, eps, model=ent)


def c1_N(model, r, eps, n=None):
    if n is None: n = thr(model, r, eps)
    return X.c1_of(n, r, eps), n


def c2_N(model, r, eps, n=None):
    c1, n = c1_N(model, r, eps, n)
    N = X.N_of(r)
    return N * (c1 - c1_inf(eps, model)), c1, n


def e_resid(n, r, eps, model):
    """registered AC4 quantity: e(N') = N'^2 [n + 1/2 - rho_c N' + c1_inf/N']."""
    Np = X.N_of(r) + mp.mpf(1) / 2
    return Np ** 2 * (n + mp.mpf(1) / 2 - X.rho_c(eps) * Np + c1_inf(eps, model) / Np), Np


def kappa_N(r, eps, nq=None, nh=None):
    if nq is None: nq = thr("Q", r, eps)
    if nh is None: nh = thr("het", r, eps)
    N = X.N_of(r)
    return N ** 2 * (1 - nh / nq), nq, nh


# ---------------------------------------------------------------- parity check (AC0d)
def fixed_rho_funcs(Np, rho, k):
    """I0, slope_q, lambda*het_bracket, slope_q_sc at fixed (rho, k), written through N' (exact model)."""
    Np = mp.mpf(Np)
    N = Np - mp.mpf(1) / 2
    nb = rho * Np - mp.mpf(1) / 2
    r = mp.asinh(mp.sqrt(N))
    lam = 1 / (2 * Np)
    I0 = W.I0(k, nb, r)
    sq = W.slope_cf(k, nb, r)
    _, B = X.het_bracket(k, nb, r)
    _, f1, _ = X.sc_form(k, nb, r)
    sqsc = X.slope_q_sc(k, nb, r)
    return dict(I0=I0, slope_q=sq, het_br=2 * lam * B, sc_f1=2 * lam * f1, slope_q_sc=sqsc)


def poly_coeffs(fvals, lams):
    """exact interpolation coefficients c_0..c_{m-1} of sum c_j lam^j through (lams, fvals)."""
    m = len(lams)
    A = mp.matrix(m, m)
    for i, l in enumerate(lams):
        for j in range(m):
            A[i, j] = l ** j
    return mp.lu_solve(A, mp.matrix(fvals))


def R2_closed(k, rho, Np):
    eta = 1 - k
    return eta + 4 * k * rho * Np ** 2 + k ** 2 * (1 - rho) ** 2 * Np ** 2
