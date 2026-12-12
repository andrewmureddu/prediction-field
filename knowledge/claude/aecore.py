"""Batch AE core: complete decoupling in closed form.
Predictions: claude/predictions_gauss_ae.md (sha256 b53c0c717a258748..., frozen 2026-12-05 03:52:47 UTC).
Imports ocore.py (O) and vcore.py (V) unchanged.

g(t) = -C t^2 + B t - A,  A = alpha, C = 1 + y(alpha - 1), B = s_a sqrt(y/t1)(2 eta + w)/sqrt(eta),
w = x(1 - eta), t1 = eta + w, alpha = 2 nb + 1.  (X_c)_12 = 0 for record (1, -t) iff noise = g(t).
Decoupling in J iff Delta > 0 and Delta >= 2 nb (1 - y) - 1, Delta = B^2/4 - AC at x = 1.
"""
import math
import numpy as np
import ocore as o
import vcore as v


def coeffs(eta, x, y, nb):
    al = 2 * nb + 1; sa = math.sqrt(al * al - 1)
    w = x * (1 - eta); t1 = eta + w
    A = al; C = 1 + y * (al - 1)
    B = sa * math.sqrt(y / t1) * (2 * eta + w) / math.sqrt(eta)
    return A, B, C


def g(t, A, B, C):
    return -C * t * t + B * t - A


def Delta(eta, y, nb):
    return nb * (nb + 1) * y * (1 + eta) ** 2 / eta - (2 * nb + 1) * (1 + 2 * nb * y)


def eta_D(nb, y):
    K = nb * (nb + 1) * y
    T = (2 * nb + 1) * (1 + 2 * nb * y) + max(0.0, 2 * nb * (1 - y) - 1)
    q = T / K - 2
    return (q - math.sqrt(q * q - 4)) / 2


def record(eta, y, nb):
    """closed-form decoupling record at x = 1: returns (a, b, sx, sp) or None.
    y = 1 (or g(1) > 0 route): zero-noise pair at the roots of g.
    else: a maximises -(DC + A)a^2 + B(D + 1)a - (DA + C); b maximises g(b)/(1 - ab)^2 ... chosen as the
    stationary point of v^T N v on the line u^T J v = 1, i.e. v ∝ N^{-1} J u."""
    A, B, C = coeffs(eta, 1.0, y, nb)
    D = B * B / 4 - A * C
    if D <= 0: return None
    if abs(y - 1) < 1e-15:
        r = math.sqrt(D) / C
        a = (B / 2) / C + r; b = (B / 2) / C - r
        return a, b, 0.0, 0.0
    a = B * (D + 1) / (2 * (D * C + A))
    N = np.array([[-C, B / 2], [B / 2, -A]]); J = np.diag([-1.0, 1.0])
    u = np.array([a, 1.0]); vv = np.linalg.solve(N, J @ u)
    b = vv[0] / vv[1]
    return a, b, g(a, A, B, C), g(b, A, B, C)


def d_record(eta, y, nb, r, rec):
    a, b, sx, sp = rec
    if sx < 0 or sp < 0 or sx * sp < (1 - a * b) ** 2 - 1e-15:
        return float("nan"), float("nan"), float("nan")   # unphysical closed-form record (bring-up guard)
    st = o.State(eta, 1.0, y, nb, r)
    vv = np.array([1.0, -a]); u = np.array([1.0, b])
    cx = st.Cx @ vv; cp = st.Cp @ u
    Xc = st.XA - np.outer(cx, cx) / (vv @ st.XB @ vv + sx)
    Pc = st.PA - np.outer(cp, cp) / (u @ st.PB @ u + sp)
    return o.mi2(Xc.tolist(), Pc.tolist()), Xc[0, 1], Pc[0, 1]


def minJ(eta, y, nb, r, extra=()):
    return v.m_J(eta, y, nb, r, extra=extra)


def pack_rec(rec):
    a, b, sx, sp = rec
    if sx < 0 or sp < 0: return None
    c = abs(1 - a * b)
    if c < 1e-14: return v.pack(1.0, a, b, 0.0, 1.0)
    nu = max(math.sqrt(max(sx * sp, 0.0)) / c, 1.0)
    s = 0.25 * math.log(max(sp, 1e-300) / max(sx, 1e-300)) if sx > 0 and sp > 0 else 0.0
    return v.pack(1.0, a, b, s, nu)
