"""Batch X core (mpmath): heterodyne closed-form slope, semi-classical slopes, large-r thresholds,
the n = 0 record function f and r_lo, and the registered c1 formulas.
Predictions: claude/predictions_gauss_x.md (sha256 2203329cb3e5b31c..., frozen 2026-12-01 07:57:24 UTC).

Imports wcore (batch W) for the (Q,S') normal-mode data, G, g, I0 and the Illinois root-finder.
Convention (as tscore.py): c1 = N*(N*gap - (1-rho_c)/2), gap = rho_c - n/N, i.e. n = rho_c(N+1/2) - 1/2 - c1/N.
"""
import mpmath as mp
import wcore as W

mp.mp.dps = 80
LN2 = lambda: mp.log(2)


# ---------------------------------------------------------------- slopes (bits per unit x) at x = 0
def slope_q(k, nb, r):
    return W.slope_cf(k, nb, r)


def het_bracket(k, nb, r):
    p = W.parts(k, nb, r)
    a, c, b = p["a"], p["c"], p["b"]
    t2 = p["Z2"] * W.G(p["nu2"]) if p["Z2"] != 0 else mp.mpf(0)
    return p, p["Z1"] * W.G(p["nu1"]) + t2 - p["eta"] * p["D"] ** 2 * W.G(b) - p["s2"] * W.G(c)


def slope_het(k, nb, r):
    """registered heterodyne closed form: k/(2 ln2 (a+1)) [Z1 G(nu1) + Z2 G(nu2) - eta D^2 G(b) - s^2 G(c)]."""
    p, B = het_bracket(k, nb, r)
    return p["k"] * B / (2 * LN2() * (p["a"] + 1))


def sc_form(k, nb, r):
    """[Z1/nu1 + Z2/nu2 - eta D^2/b - s^2/c] and its classical reduction eta[(ac-1)^2/(c Delta) - D^2/b]."""
    p = W.parts(k, nb, r)
    a, c, b, eta, D = p["a"], p["c"], p["b"], p["eta"], p["D"]
    f1 = p["Z1"] / p["nu1"] + p["Z2"] / p["nu2"] - eta * D ** 2 / b - p["s2"] / c
    Delta = p["k"] * (a * c - 1) + 1
    f2 = eta * ((a * c - 1) ** 2 / (c * Delta) - D ** 2 / b)
    return p, f1, f2


def slope_q_sc(k, nb, r):
    p, f1, _ = sc_form(k, nb, r)
    return p["k"] * (2 / p["a"]) * f1 / (2 * LN2())


def slope_het_sc(k, nb, r):
    p, f1, _ = sc_form(k, nb, r)
    return p["k"] * 2 * f1 / (2 * LN2() * (p["a"] + 1))


def I0_sc(k, nb, r):
    p = W.parts(k, nb, r)
    Delta = p["nu1"] * p["nu2"]
    return mp.log(p["c"] * p["b"] / Delta) / LN2()


# ---------------------------------------------------------------- empty threshold and thresholds
def k_empty(nb, r, eps, model="Q"):
    eps = mp.mpf(eps)
    I = W.I0 if model == "Q" else I0_sc
    f = lambda lk: I(mp.exp(lk), nb, r) - eps
    lo = mp.log(mp.mpf(10) ** (-(mp.mp.dps - 10)))
    return mp.exp(W.illinois(f, lo, mp.mpf(0) - mp.mpf(10) ** -30, rel=mp.mpf(10) ** (-(mp.mp.dps - 15))))


SLOPES = {("q", "Q"): slope_q, ("het", "Q"): slope_het, ("q", "SC"): slope_q_sc, ("het", "SC"): slope_het_sc}


def slope_at(kind, nb, r, eps, model="Q"):
    k = k_empty(nb, r, eps, model)
    return SLOPES[(kind, model)](k, nb, r), k


def rho_c(eps):
    return 1 / (1 + mp.power(2, mp.mpf(eps) / 2))


def offset(eps):
    return (1 - rho_c(eps)) / 2


def N_of(r):
    return mp.sinh(mp.mpf(r)) ** 2


def wigner_guess(r, eps):
    return rho_c(eps) * N_of(r) - offset(eps)


def threshold(kind, r, eps, model="Q", lo=None, hi=None, width="1e-3", rel=None):
    """root in ln nb of the slope at eta*_empty(nb); default bracket = Wigner guess (1 -+ width)."""
    r = mp.mpf(r)
    if rel is None: rel = mp.mpf(10) ** (-(mp.mp.dps // 2 - 5))
    if lo is None or hi is None:
        g0 = wigner_guess(r, eps); w = mp.mpf(width)
        lo, hi = g0 * (1 - w), g0 * (1 + w)
    f = lambda l: slope_at(kind, mp.exp(l), r, eps, model)[0]
    l = W.illinois(f, mp.log(lo), mp.log(hi), rel=rel)
    return mp.exp(l)


def c1_of(n, r, eps):
    N = N_of(r)
    return N * (rho_c(eps) * N - n - offset(eps))


def richardson(Na, ca, Nb, cb):
    """c(N) = cinf + c2/N from two points."""
    return (Nb * cb - Na * ca) / (Nb - Na)


# ---------------------------------------------------------------- registered c1 formulas
def formulas(eps):
    eps = mp.mpf(eps)
    k = mp.power(2, -eps / 2); t = 1 + k; eta = 1 - k
    KI = 1 + t ** 2 - (3 + 2 * k) / k ** 2
    c_sc = -1 / (4 * t)
    c_q = c_sc - t / 24 + k * KI / (48 * t ** 2)
    c_het = c_sc + eta * t / (24 * k) + k * KI / (48 * t ** 2)
    kappa = (1 + mp.power(2, eps / 2)) ** 2 / 24
    return dict(k=k, t=t, KI=KI, c_sc=c_sc, c_q=c_q, c_het=c_het, kappa=kappa,
                kappa_from_c=(c_het - c_q) / rho_c(eps))


# ---------------------------------------------------------------- n = 0: pure loss, the record function f
def phi(n):
    n = mp.mpf(n)
    if n == 0: return mp.mpf(0)
    return (n + 1) * mp.log1p(n) - n * mp.log(n)


def k_pure(r, eps):
    """pure-loss empty threshold: phi(N) + phi(eta N) - phi(k N) = eps ln 2, solved in ln k."""
    N = N_of(r); target = mp.mpf(eps) * LN2()
    f = lambda lk: phi(N) + phi((1 - mp.exp(lk)) * N) - phi(mp.exp(lk) * N) - target
    lo = mp.log(mp.mpf(10) ** (-(mp.mp.dps - 10)))
    return mp.exp(W.illinois(f, lo, mp.mpf(0) - mp.mpf(10) ** -30, rel=mp.mpf(10) ** (-(mp.mp.dps - 15))))


def f0(r, eps):
    """registered n = 0 record function (heterodyne bracket / 4N); a record helps at n = 0 iff f0 < 0."""
    N = N_of(r); k = k_pure(r, eps); eta = 1 - k
    u, v = k * N, eta * N
    return (1 + u) * mp.log1p(1 / u) - v * mp.log1p(1 / v) - (1 + N) * mp.log1p(1 / N)


def r_lo(eps, lo="0.2", hi="1.2"):
    return W.illinois(lambda r: f0(r, eps), mp.mpf(lo), mp.mpf(hi), rel=mp.mpf(10) ** (-(mp.mp.dps // 2)))


def het_threshold_small(r, eps, lo, hi):
    """n_c^het near r_lo: root in ln nb of slope_het(eta*_empty(nb))."""
    f = lambda l: slope_at("het", mp.exp(l), r, eps)[0]
    return mp.exp(W.illinois(f, mp.log(mp.mpf(lo)), mp.log(mp.mpf(hi)), rel=mp.mpf(10) ** (-(mp.mp.dps // 2 - 5))))
