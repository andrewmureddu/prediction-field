"""Batch V core: two-quadrature aligned EPR records J of the key (F, R^y), and the margin route to n_x(y).
Predictions: claude/predictions_gauss_v.md (sha256 5aa10e2d9116979a..., frozen 2026-11-30 07:51:35 UTC).
Imports ocore.py (batch O) unchanged.

J record: z1 = x_F - a x_R + n1, z2 = p_F + b p_R + n2, independent noises with
   sx = nu |1 - a b| e^(-2s),  sp = nu |1 - a b| e^(2s),  nu >= 1   (Arthurs-Kelly: sx sp >= (1 - ab)^2).
   z1 is a rank-1 update of the X block of (Q, S'), z2 of the P block.
Contains: pair (b = 1/a, zero noise), Bell (a = b = 1), EPR heterodyne (a = b = k, nu = 1, s = 0),
   single homodyne (s -> cap, a = tan th), general-dynes of F (a = b = 0).
Search chart z = (zx, a, b, zs, zn): x = sin^2 zx, s = SCAP tanh(zs/SCAP), nu = 1 + zn^2.
"""
import math
import numpy as np
from scipy.optimize import minimize
import ocore as o

SCAP = 8.0


def noise(a, b, s, nu):
    c = abs(1.0 - a * b)
    return nu * c * math.exp(-2 * s), nu * c * math.exp(2 * s)


def d_J(st, a, b, s, nu):
    sx, sp = noise(a, b, s, nu)
    v = np.array([1.0, -a]); u = np.array([1.0, b])
    cx = st.Cx @ v; cp = st.Cp @ u
    Xc = st.XA - np.outer(cx, cx) / (v @ st.XB @ v + sx)
    Pc = st.PA - np.outer(cp, cp) / (u @ st.PB @ u + sp)
    return o.mi2(Xc.tolist(), Pc.tolist())


def unpack(z):
    x = math.sin(z[0]) ** 2
    s = SCAP * math.tanh(z[3] / SCAP)
    nu = 1.0 + z[4] ** 2
    return x, z[1], z[2], s, nu


def pack(x, a, b, s, nu):
    x = min(max(x, 1e-12), 1.0)
    zs = SCAP * math.atanh(max(min(s / SCAP, 0.9999999), -0.9999999))
    return [math.asin(math.sqrt(x)), a, b, zs, math.sqrt(max(nu - 1.0, 0.0))]


def starts(xs=(1.0, 0.5, 0.1), nrand=6, seed=2030):
    S = []
    for x0 in xs:
        S.append(pack(x0, 1.0, 1.0, 0.0, 1.0))                       # Bell
        S.append(pack(x0, 0.5, 2.0, 0.0, 1.0))                       # pair c = 0.5
        S.append(pack(x0, 2.0, 0.5, 0.0, 1.0))                       # pair c = 2
        for k in (0.5, 1.5, 2.5, 4.0, 7.0):                          # EPR heterodynes
            S.append(pack(x0, k, k, 0.0, 1.0))
        for a in (0.4, 1.0, 3.0, 7.0):                               # homodyne-like
            S.append(pack(x0, a, a, 7.0, 1.0))
        S.append(pack(x0, 0.0, 0.0, 0.0, 1.0))                       # heterodyne of F
        S.append(pack(x0, 0.997, 0.997, 0.0, 1.27))                  # U5's noisy Bell
    rng = np.random.default_rng(seed)
    for _ in range(nrand):
        S.append([rng.uniform(0.4, 1.5), rng.uniform(-1, 8), rng.uniform(-1, 8),
                  rng.uniform(-3, 3), rng.uniform(0, 1.5)])
    return S


START = starts()


def m_J(eta, y, nb, r, extra=(), sts=None, maxfev=3000):
    """multistart Nelder-Mead over (x, a, b, s, nu). Returns (delta_min, z*)."""
    cache = {}
    def f(z):
        x, a, b, s, nu = unpack(z)
        key = round(x, 10)
        if key not in cache: cache[key] = o.State(eta, x, y, nb, r)
        return d_J(cache[key], a, b, s, nu)
    best = (float("inf"), None)
    for z0 in [list(e) for e in extra] + (START if sts is None else sts):
        res = minimize(f, z0, method="Nelder-Mead",
                       options=dict(maxfev=maxfev, xatol=1e-9, fatol=1e-14, adaptive=True))
        if res.fun < best[0]: best = (res.fun, list(res.x))
    return best


def describe(z):
    x, a, b, s, nu = unpack(z)
    sx, sp = noise(a, b, s, nu)
    return dict(x=x, a=a, b=b, s=s, nu=nu, sx=sx, sp=sp)


def margin(y, nb, r=0.5, extra=()):
    """min_J delta at eta*_q(nb, y) minus eps (> 0: the quantum key wins). Returns (margin, z*, Gq, eta*_q)."""
    gq = o.gain("q", y, nb, r)
    v, z = m_J(gq["es"], y, nb, r, extra=extra)
    return v - o.EPS, z, gq["G"], gq["es"]


def nx_J(y, grid, r=0.5, rtol=1e-4, log=print):
    """scan margin on grid (ascending), bisect in ln n at the first + -> - change."""
    prev = None; zs = []
    for n in grid:
        m, z, G, es = margin(y, n, r, extra=zs[-1:])
        zs.append(z)
        log(f"    scan n = {n:.6g}: margin = {m:+.6e}  Gq = {G:.6e}  {fmt(z)}")
        if prev is not None and prev[1] > 0 and m <= 0:
            lo, hi = math.log(prev[0]), math.log(n)
            while hi - lo > rtol:
                mid = (lo + hi) / 2
                mm, zz, GG, _ = margin(y, math.exp(mid), r, extra=zs[-1:])
                zs.append(zz)
                log(f"      bisect n = {math.exp(mid):.8f}: margin = {mm:+.6e}")
                if mm > 0: lo = mid
                else: hi = mid
            return math.exp((lo + hi) / 2), zs[-1]
        prev = (n, m)
    return None, zs[-1]


def fmt(z):
    d = describe(z)
    return (f"x = {d['x']:.6f} a = {d['a']:.6f} b = {d['b']:.6f} s = {d['s']:+.4f} nu = {d['nu']:.6f} "
            f"(sx = {d['sx']:.4e}, sp = {d['sp']:.4e})")


def gain_J(y, nb, r=0.5, rtol=1e-7, lo=None, log=print):
    """eta* = sup{eta: min_J delta <= eps}, bisection with a full multistart search at every step."""
    e0 = o.eta_empty(nb, r)
    warm = []
    def mf(e):
        v, z = m_J(e, y, nb, r, extra=warm[-1:])
        warm.append(z)
        log(f"      eta = {e:.12f}  min delta = {v:.12f}")
        return v
    a = lo if lo else e0
    b = a + (1 - a) / 20
    while mf(b) <= o.EPS and b < 1 - 1e-9:
        a = b; b = b + (1 - b) / 20
    es = o.bisect(lambda e: mf(e) - o.EPS, a, b, rtol * e0)
    v, z = m_J(es * (1 - 1e-7), y, nb, r, extra=warm[-1:])
    above = [(f, m_J(es * (1 + f), y, nb, r, extra=warm[-1:])[0]) for f in (1e-6, 1e-4, 1e-3, 1e-2, 5e-2)]
    return dict(G=es / e0 - 1, e0=e0, es=es, d=v, z=z, above=above)
