"""Batch U core: mixed-seed two-mode Gaussian records of the key (F, R^y).
Predictions: claude/predictions_gauss_u.md (sha256 a77d7f0a57c82168..., frozen 2026-11-29 07:50:28 UTC).
Imports ocore.py (batch O), qcore.py (batch Q) and rcore.py (batch R) unchanged.

mix: seed sigma = S N S^T (Williamson form), S = O(U) expm(K) a general symplectic in polar form
     (O(U): orthogonal symplectic of a U(2) matrix, 4 angles as in rcore.seed; K = [[A, B], [B, -A]] with
     A, B symmetric 2x2, 6 numbers, scaled so that its largest |eigenvalue| (the squeezing s) is <= SMAX = 8).
     N = diag(nu1, nu2, nu1, nu2), parametrised by omega_i = 1/nu_i = cos^2(tau_i) in [0, 1]:
     omega = 1 is a pure seed, omega = 0 discards that mode exactly.
     Conditional covariance, computed stably:
        (V_B + S N S^T)^-1 = S^-T W (W S^-1 V_B S^-T W + I)^-1 W S^-1,   W = N^(-1/2) = diag(sqrt(omega)).
     This chart is the same seed family as the registered Bloch-Messiah form O1 D O2 N O2^T D O1^T
     (polar instead of Bloch-Messiah decomposition of S); omega = 0 extends nu <= 1.2e8 to nu = inf.
Starts are built from target (S, omega) pairs by polar decomposition: pure rcore starts, hom-type (one mode
squeezed at the cap, the other discarded), one-mode heterodynes, noisy Bell (rcore's Bell-type starts with
omega_2 < 1), TMS-type weak pairs (measured mode with quadratures ~ x_F - k x_R, p_F + k p_R), random.
"""
import math
import numpy as np
from scipy.optimize import minimize
import ocore as o
import qcore as q
import rcore as R

SMAX = 8.0
OM = np.block([[np.zeros((2, 2)), np.eye(2)], [-np.eye(2), np.zeros((2, 2))]])


def Ou(t, al, be, ph):
    U = np.array([[np.exp(1j * (ph + al)) * math.cos(t), np.exp(1j * (ph + be)) * math.sin(t)],
                  [-np.exp(1j * (ph - be)) * math.sin(t), np.exp(1j * (ph - al)) * math.cos(t)]])
    return np.block([[U.real, -U.imag], [U.imag, U.real]])


def Kmat(k):
    A = np.array([[k[0], k[2]], [k[2], k[1]]]); B = np.array([[k[3], k[5]], [k[5], k[4]]])
    K = np.block([[A, B], [B, -A]])
    lam = np.max(np.abs(np.linalg.eigvalsh(K)))
    if lam > SMAX: K = K * (SMAX / lam)
    return K


def expK(K):
    w, Q = np.linalg.eigh(K)
    return (Q * np.exp(w)) @ Q.T, (Q * np.exp(-w)) @ Q.T


def unpack(z):
    """z = (zx, t, al, be, ph, k1..k6, tau1, tau2) -> x, S, S^-1, omega."""
    x = math.sin(z[0]) ** 2
    O = Ou(*z[1:5])
    P, Pi = expK(Kmat(z[5:11]))
    S = O @ P; Si = Pi @ O.T
    om = (math.cos(z[11]) ** 2, math.cos(z[12]) ** 2)
    return x, S, Si, om


def sigma_of(S, om):
    nu = [1 / w if w > 0 else 1e300 for w in om]
    N = np.diag([nu[0], nu[1], nu[0], nu[1]])
    return S @ N @ S.T


class Mix(R.Full):
    def d_mix_S(self, S, Si, om):
        W = np.diag([math.sqrt(om[0]), math.sqrt(om[1]), math.sqrt(om[0]), math.sqrt(om[1])])
        L = self.C @ Si.T @ W
        M = W @ Si @ self.VB @ Si.T @ W + np.eye(4)
        Vc = self.VA - L @ np.linalg.solve(M, L.T)
        Vc = (Vc + Vc.T) / 2
        return R.mi_full(Vc)


def polar_params(S):
    """S symplectic -> (t, al, be, ph, k1..k6) with S = Ou(...) expm(K)."""
    w, Q = np.linalg.eigh(S.T @ S)
    K = (Q * (0.5 * np.log(w))) @ Q.T
    P = (Q * np.sqrt(w)) @ Q.T
    O = S @ np.linalg.inv(P)
    U = O[:2, :2] + 1j * O[2:, :2]
    ph = np.angle(np.linalg.det(U)) / 2
    V = U * np.exp(-1j * ph)
    t = math.atan2(abs(V[0, 1]), abs(V[0, 0]))
    al = float(np.angle(V[0, 0])); be = float(np.angle(V[0, 1]))
    if abs(Ou(t, al, be, ph) - O).max() > 1e-8:          # SU(2) sign ambiguity
        ph = ph + math.pi / 2; V = U * np.exp(-1j * ph)
        t = math.atan2(abs(V[0, 1]), abs(V[0, 0])); al = float(np.angle(V[0, 0])); be = float(np.angle(V[0, 1]))
    k = [K[0, 0], K[1, 1], K[0, 1], K[0, 2], K[1, 3], K[0, 3]]
    return [t, al, be, ph] + k


def tau_of(om):
    return math.acos(math.sqrt(min(max(om, 0.0), 1.0)))


def zpack(x, S, om):
    x = min(max(x, 1e-12), 1.0)
    return [math.asin(math.sqrt(x))] + polar_params(S) + [tau_of(om[0]), tau_of(om[1])]


def Dh(s1, s2):
    return np.diag([math.exp(-s1), math.exp(-s2), math.exp(s1), math.exp(s2)])


def T_tms(phi):
    c, sh = math.cosh(phi), math.sinh(phi)
    return np.array([[sh, c, 0, 0], [c, sh, 0, 0], [0, 0, -sh, c], [0, 0, c, -sh]])


def S_hom(t, s0):
    """one mode measured (x of cos t F - sin t R, general-dyne squeeze s0), the other discarded: omega = (1, 0)."""
    return Ou(t, 0.0, 0.0, 0.0) @ Dh(s0, 0.0)


def S_tmspair(phi, s0):
    """measured mode X1 = ch x_R + sh x_F, P1 = ch p_R - sh p_F with seed squeeze s0; other discarded."""
    return np.linalg.inv(T_tms(phi)) @ Dh(s0, 0.0)


def start_targets(x0=1.0, hom_t=(), tms_phi=()):
    T = []
    for p in R.starts():                                   # rcore pure starts, mapped
        xx, pp = R._unpack(p)
        S = Ou(*pp[:4]) @ Dh(pp[4], pp[5])
        T.append((xx, S, (1.0, 1.0)))
        if abs(pp[4]) >= 2.9:                              # noisy-Bell versions of the squeezed ones
            for w2 in (0.5, 0.05):
                T.append((xx, S, (1.0, w2)))
    for t in list(hom_t) + [0.3, 0.7, 1.0, 1.3, 1.45, -0.7, -1.3]:
        for s0 in (7.5, 1.0):
            T.append((x0, S_hom(t, s0), (1.0, 0.0)))
    T.append((x0, np.eye(4), (1.0, 0.0)))                  # heterodyne of F alone
    T.append((x0, np.eye(4), (1.0, 1.0)))                  # heterodyne of both
    for ph in list(tms_phi):
        for s0 in (0.0, 7.5):
            T.append((x0, S_tmspair(ph, s0), (1.0, 0.0)))
    return [zpack(*t) for t in T]


def random_starts(n, seed=2029):
    rng = np.random.default_rng(seed)
    out = []
    for _ in range(n):
        out.append([rng.uniform(0.3, 1.5)] + list(rng.uniform(-math.pi, math.pi, 4)) +
                   list(rng.uniform(-1.5, 1.5, 6)) + list(rng.uniform(0, math.pi / 2, 2)))
    return out


def m_mix(eta, y, nb, r, starts, maxfev=6000):
    cache = {}
    def f(z):
        x, S, Si, om = unpack(z)
        key = round(x, 10)
        if key not in cache: cache[key] = Mix(eta, x, y, nb, r)
        return cache[key].d_mix_S(S, Si, om)
    best = (float("inf"), None)
    for z0 in starts:
        res = minimize(f, z0, method="Nelder-Mead",
                       options=dict(maxfev=maxfev, xatol=1e-8, fatol=1e-13, adaptive=True))
        if res.fun < best[0]: best = (res.fun, res.x)
    return best[0], best[1]


def describe(z):
    x, S, Si, om = unpack(z)
    sv = np.linalg.svd(S, compute_uv=False)
    s = 0.5 * math.log(sv.max() / sv.min())
    return dict(x=x, omega=om, s_max=s)


def gain_mix(y, nb, r, starts, warm_n=4, rtol=1e-7, b0=None, log=None):
    e0 = o.eta_empty(nb, r)
    warm = []
    def mf(e, full=False):
        sts = (warm[-1:] + starts) if full or not warm else (warm[-1:] + starts[:warm_n])
        v, z = m_mix(e, y, nb, r, sts)
        warm.append(list(z))
        if log: log(f"      eta = {e:.12f}  min delta = {v:.12f}  ({'full' if full or len(warm) == 1 else 'warm'})")
        return v
    a = e0
    b = b0 if b0 else e0 + (1 - e0) / 3
    while mf(b, full=True) <= o.EPS and b < 1 - 1e-9:
        a = b; b = b + (1 - b) / 3
    es = o.bisect(lambda e: mf(e) - o.EPS, a, b, rtol * e0)
    v, z = m_mix(es * (1 - 1e-7), y, nb, r, warm[-1:] + starts)
    return dict(G=es / e0 - 1, e0=e0, es=es, d=v, z=list(z))
