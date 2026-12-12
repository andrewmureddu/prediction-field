"""Batch W core (mpmath): closed-form x-slope of delta_q at x = 0 in the y = 0 I model, and the near-r_min law.
Predictions: claude/predictions_gauss_w.md (sha256 296c0fbb1762abd6..., frozen 2026-12-01 03:54:20 UTC).

Notation (vacuum units): c = 2N + 1, s^2 = c^2 - 1, a = 2 nb + 1, eta = 1 - k, D = c - a, b = c - k D.
(Q, S') is two-mode squeezed thermal with symplectic eigenvalues nu1,2 = R +- k(N - nb).
F couples actively to mode 1 (Z1) and passively to mode 2 (Z2); see the predictions file.
slope (bits per unit x) = k/(2 ln 2) * { Z1[G(nu1)+G(a)]/(nu1+a) + Z2[G(a)-G(nu2)]/(nu2-a)
                                        - D[G(a)-G(b)] - s^2[G(c)+G(a)]/(c+a) },  G(nu) = ln((nu+1)/(nu-1)).
"""
import mpmath as mp

mp.mp.dps = 80
LN2 = None


def ln2():
    return mp.log(2)


def g(nu):
    t = (nu - 1) / 2
    if t <= 0: return mp.mpf(0)
    return ((1 + t) * mp.log1p(t) - t * mp.log(t)) / mp.log(2)


def h2(n):
    return g(2 * n + 1)


def G(nu):
    t = (nu - 1) / 2          # occupation
    return mp.log1p(1 / t)     # ln((1+t)/t)


def Gp(nu):
    return -2 / (nu * nu - 1)


def parts(k, nb, r):
    """returns dict of the (Q,S') normal-mode data at loss k (eta = 1 - k), thermal nb, squeezing r."""
    k, nb, r = mp.mpf(k), mp.mpf(nb), mp.mpf(r)
    N = mp.sinh(r) ** 2
    c = 1 + 2 * N
    s2 = 4 * N * (N + 1)
    s = mp.sqrt(s2)
    a = 1 + 2 * nb
    eta = 1 - k
    D = c - a
    b = c - k * D
    R = mp.sqrt(1 + 2 * k * (N + nb * (1 + 2 * N)) + k * k * (N - nb) ** 2)
    nu1 = R + k * (N - nb)
    nu2 = R - k * (N - nb)
    E = (c - k * D / 2) / R            # cosh 2 theta
    F = s * mp.sqrt(eta) / R           # sinh 2 theta
    sq = mp.sqrt(eta) * D
    Z1 = (E * (s2 + sq * sq) + (s2 - sq * sq)) / 2 - F * s * sq
    Z2 = (E * (s2 + sq * sq) - (s2 - sq * sq)) / 2 - F * s * sq
    return dict(N=N, c=c, s2=s2, a=a, eta=eta, D=D, b=b, R=R, nu1=nu1, nu2=nu2, Z1=Z1, Z2=Z2, k=k, nb=nb)


def _passive(nu, a):
    """[G(a) - G(nu)]/(nu - a) with its limit -G'(a) as nu -> a."""
    d = nu - a
    if abs(d) < mp.mpf(10) ** (-(mp.mp.dps // 2)) * abs(a - 1):
        return -Gp(a)  # limit as nu -> a
    return (G(a) - G(nu)) / d


def bracket_terms(k, nb, r):
    p = parts(k, nb, r)
    a, c = p["a"], p["c"]
    T1 = p["Z1"] * (G(p["nu1"]) + G(a)) / (p["nu1"] + a)
    T2 = p["Z2"] * _passive(p["nu2"], a)
    T3 = p["D"] * (G(a) - G(p["b"]))
    T4 = p["s2"] * (G(c) + G(a)) / (c + a)
    return p, T1, T2, T3, T4


def slope_cf(k, nb, r):
    """closed-form one-sided x-slope of delta_q at x = 0, in bits per unit x."""
    p, T1, T2, T3, T4 = bracket_terms(k, nb, r)
    return p["k"] * (T1 + T2 - T3 - T4) / (2 * mp.log(2))


def I0(k, nb, r):
    p = parts(k, nb, r)
    return g(p["c"]) + g(p["b"]) - g(p["nu1"]) - g(p["nu2"])


def illinois(f, lo, hi, rel, it=400):
    """root of f on [lo, hi] (f(lo), f(hi) of opposite sign), Illinois regula falsi, then bisection guard."""
    lo, hi = mp.mpf(lo), mp.mpf(hi)
    flo, fhi = f(lo), f(hi)
    if flo == 0: return lo
    if fhi == 0: return hi
    if (flo > 0) == (fhi > 0):
        raise ValueError(f"no bracket: f({mp.nstr(lo, 8)}) = {mp.nstr(flo, 6)}, f({mp.nstr(hi, 8)}) = {mp.nstr(fhi, 6)}")
    side = 0
    for i in range(it):
        if abs(hi - lo) <= rel * max(abs(lo), abs(hi), mp.mpf(1)):
            break
        if i % 4 == 3:
            m = (lo + hi) / 2
        else:
            m = (lo * fhi - hi * flo) / (fhi - flo)
        fm = f(m)
        if fm == 0: return m
        if (fm > 0) == (fhi > 0):
            hi, fhi = m, fm
            if side == -1: flo /= 2
            side = -1
        else:
            lo, flo = m, fm
            if side == 1: fhi /= 2
            side = 1
    return (lo * fhi - hi * flo) / (fhi - flo) if fhi != flo else (lo + hi) / 2


def k_empty(nb, r, eps):
    """k = 1 - eta*_empty: I0(k) = eps, solved in ln k (I0 falls as k grows)."""
    eps = mp.mpf(eps)
    f = lambda lk: I0(mp.exp(lk), nb, r) - eps
    lo = mp.log(mp.mpf(10) ** (-(mp.mp.dps - 10)))
    return mp.exp(illinois(f, lo, mp.mpf(0) - mp.mpf(10) ** -30, rel=mp.mpf(10) ** (-(mp.mp.dps - 15))))


def slope_at(nb, r, eps):
    k = k_empty(nb, r, eps)
    return slope_cf(k, nb, r), k


def nq0(r, eps, lo=None, hi=None, rel=None):
    """n_q0 as root in ln nb of the closed-form slope at eta*_empty; returns (nb, k)."""
    r = mp.mpf(r)
    N = mp.sinh(r) ** 2
    if rel is None: rel = mp.mpf(10) ** (-(mp.mp.dps // 2 - 5))
    f = lambda l: slope_at(mp.exp(l), r, eps)[0]
    if lo is None or hi is None:
        # bracket from the leading-order guess nb ~ N k0, k0 at nb ~ 0
        k0 = k_empty(mp.mpf(10) ** (-(mp.mp.dps // 2)), r, eps)
        guess = N * k0 / (1 + k0)
        lo, hi = guess / 50, guess * 4
    l = illinois(f, mp.log(lo), mp.log(hi), rel=rel)
    nb = mp.exp(l)
    return nb, k_empty(nb, r, eps)


def r_min(eps):
    eps = mp.mpf(eps)
    f = lambda r: 2 * h2(mp.sinh(r) ** 2) - eps
    return illinois(f, mp.mpf("1e-6"), mp.mpf(5), rel=mp.mpf(10) ** (-(mp.mp.dps - 10)))


def alpha(N):
    return 2 + 3 * N + N / (1 + N)


def beta(N):
    return (2 * N * (2 + N) / (1 + N)) * mp.log(1 / N) - ((1 + N) + 1 / (1 + N)) * mp.log1p(N) + 1 / (1 + N) - N


def law_point(eps, delta):
    """returns dict at r = r_min(eps)(1 + delta)."""
    rm = r_min(eps)
    r = rm * (1 + mp.mpf(delta))
    nb, k = nq0(r, eps)
    N = mp.sinh(r) ** 2
    C = nb / (N * k)
    y = (1 - C) / k
    L = mp.log(1 / k)
    return dict(r=r, rmin=rm, N=N, nb=nb, k=k, C=C, y=y, alpha=alpha(N), beta=beta(N),
                R=y - (alpha(N) * L + beta(N)), slope_root=slope_at(nb, r, eps)[0])


def dip(r, eps):
    nb, k = nq0(r, eps)
    N = mp.sinh(r) ** 2
    eta = 1 - k
    return (nb / N) / ((1 - eta) / (2 - eta)), nb, k
