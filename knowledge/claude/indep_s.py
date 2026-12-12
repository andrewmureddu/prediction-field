"""Batch S independent check. Imports nothing from batches K-S (no ocore, qcore, rcore, score).
Route: full xpxp covariance of (Q, S, F, E2) built from explicit symplectic matrices in mpmath;
entropies from |eig(i Omega V)|; eta*_empty by mp.findroot (Anderson); thresholds by the SCAN route:
bisection in ln nb on the sign of min_x delta(eta, x) - eps at eta = eta*_empty (1 + 1e-20) over a small-x grid.
Recomputes the S1 (r = 8 ratio), S3 (het/q at r = 3) and S5 (C at delta = 1e-5) headline numbers.
"""
import sys, time
import mpmath as mp

T0 = time.time()
# run 2: after run 1 failed to bracket S5 (x grid too small for the eta offset; eta*_empty start points above 1).
# S5 now uses x in {1e-12, 1e-10, 1e-8}, offset 1e-30, and start points 1 - 1.2k, 1 - 0.8k. S1 and S3 unchanged.
print(f"=== indep_s start {time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime())} UTC; mpmath {mp.__version__} ===", flush=True)
EPS = None


def setp(d):
    global EPS
    mp.mp.dps = d
    EPS = mp.mpf(5) / 100


def gfun(nu):
    if nu <= 1: return mp.mpf(0)
    a, b = (nu + 1) / 2, (nu - 1) / 2
    return (a * mp.log(a) - b * mp.log(b)) / mp.log(2)


def omega(k):
    W = mp.zeros(2 * k, 2 * k)
    for i in range(k):
        W[2 * i, 2 * i + 1] = 1; W[2 * i + 1, 2 * i] = -1
    return W


def entropy(V):
    k = V.rows // 2
    M = (mp.mpc(0, 1) * omega(k)) * V
    ev = sorted(abs(e) for e in mp.eig(M, left=False, right=False))
    return mp.fsum(gfun(ev[2 * i + 1]) for i in range(k))


def sub(V, modes):
    idx = [2 * m + t for m in modes for t in (0, 1)]
    W = mp.zeros(len(idx), len(idx))
    for a, i in enumerate(idx):
        for b, j in enumerate(idx):
            W[a, b] = V[i, j]
    return W


def bs_sym(nm, i, j, tau):
    Sm = mp.eye(2 * nm)
    a, b = mp.sqrt(tau), mp.sqrt(1 - tau)
    for t in (0, 1):
        Sm[2 * i + t, 2 * i + t] = a; Sm[2 * j + t, 2 * j + t] = a
        Sm[2 * i + t, 2 * j + t] = b; Sm[2 * j + t, 2 * i + t] = -b
    return Sm


def tms_sym(nm, i, j, r):
    Sm = mp.eye(2 * nm)
    c, s = mp.cosh(r), mp.sinh(r)
    for t, sg in ((0, 1), (1, -1)):
        Sm[2 * i + t, 2 * i + t] = c; Sm[2 * j + t, 2 * j + t] = c
        Sm[2 * i + t, 2 * j + t] = sg * s; Sm[2 * j + t, 2 * i + t] = sg * s
    return Sm


def cov(eta, x, nb, r):
    V = mp.eye(8)
    for m in (2, 3):
        V[2 * m, 2 * m] = V[2 * m + 1, 2 * m + 1] = 2 * nb + 1
    Sq = tms_sym(4, 0, 1, r)
    t1 = 1 - (1 - x) * (1 - eta)
    St = bs_sym(4, 1, 2, eta / t1) * bs_sym(4, 1, 3, t1) * Sq
    return St * V * St.T


def mi(V2):  # I(Q:S') of a two-mode xpxp covariance
    return entropy(sub(V2, [0])) + entropy(sub(V2, [1])) - entropy(V2)


def I0(eta, nb, r):
    return mi(sub(cov(eta, 0, nb, r), [0, 1]))


def dq(eta, x, nb, r):
    V = cov(eta, x, nb, r)
    return entropy(sub(V, [0, 2])) + entropy(sub(V, [1, 2])) - entropy(sub(V, [2])) - entropy(sub(V, [0, 1, 2]))


def dhet(eta, x, nb, r):
    V = cov(eta, x, nb, r)
    A = sub(V, [0, 1]); B = sub(V, [2])
    C = mp.zeros(4, 2)
    for a, i in enumerate((0, 1, 2, 3)):
        for b, j in enumerate((4, 5)):
            C[a, b] = V[i, j]
    Vc = A - C * mp.inverse(B + mp.eye(2)) * C.T
    return mi((Vc + Vc.T) / 2)


def eta0(nb, r, guess):
    """guess: a number g (start points 0.9 g, 1.1 g) or a pair of start points."""
    pts = guess if isinstance(guess, tuple) else (guess * mp.mpf("0.9"), guess * mp.mpf("1.1"))
    return mp.findroot(lambda e: I0(e, nb, r) - EPS, pts, solver="anderson")


XS = None
OFF = mp.mpf(10) ** -20


def helps(kind, nb, r, guess):
    """True if some small x brings delta below eps just above eta*_empty."""
    e = eta0(nb, r, guess) * (1 + OFF)
    d = dq if kind == "q" else dhet
    return min(d(e, x, nb, r) for x in XS) < EPS, e


def thresh(kind, r, lo, hi, guess, rel=mp.mpf("1e-10")):
    a, b = mp.log(lo), mp.log(hi)
    ha, _ = helps(kind, mp.exp(a), r, guess); hb, _ = helps(kind, mp.exp(b), r, guess)
    assert ha and not hb, "no bracket"
    while b - a > rel:
        m = (a + b) / 2
        hm, _ = helps(kind, mp.exp(m), r, guess)
        if hm: a = m
        else: b = m
    nbv = mp.exp((a + b) / 2)
    return nbv, eta0(nbv, r, guess)


# ---- S1: r = 8
setp(60)
XS = [mp.mpf(10) ** -k for k in (14, 12, 10)]
r = mp.mpf(8); N = mp.sinh(r) ** 2
rho_c = 1 / (1 + mp.power(2, EPS / 2))
nq, e = thresh("q", r, mp.mpf("0.49") * N, mp.mpf("0.50") * N, mp.mpf("0.0172"))
print(f"S1 r = 8: N = {mp.nstr(N, 12)}  n_q0 (scan) = {mp.nstr(nq, 12)}  ratio = {mp.nstr(nq / N, 12)}  "
      f"rho_c - ratio = {mp.nstr(rho_c - nq / N, 4)}  eta*_0 = {mp.nstr(e, 10)}", flush=True)

# ---- S3: r = 3
r = mp.mpf(3); N = mp.sinh(r) ** 2
nq, _ = thresh("q", r, mp.mpf("0.48") * N, mp.mpf("0.50") * N, mp.mpf("0.0172"))
nh, _ = thresh("het", r, mp.mpf("0.48") * N, mp.mpf("0.50") * N, mp.mpf("0.0172"))
print(f"S3 r = 3: n_q0 (scan) = {mp.nstr(nq, 12)}  n_c^het (scan) = {mp.nstr(nh, 12)}  ratio = {mp.nstr(nh / nq, 12)}", flush=True)

# ---- S5: delta = 1e-5
setp(80)
XS = [mp.mpf(10) ** -k for k in (12, 10, 8)]
OFF = mp.mpf(10) ** -30
h = lambda n_: ((n_ + 1) * mp.log(n_ + 1) - n_ * mp.log(n_)) / mp.log(2)
rm = mp.findroot(lambda t: 2 * h(mp.sinh(t) ** 2) - EPS, mp.mpf("0.05"))
r = rm * (1 + mp.mpf("1e-5")); N = mp.sinh(r) ** 2
print(f"r_min (findroot) = {mp.nstr(rm, 15)}", flush=True)
k_guess = mp.mpf("9.8e-6")
nq, e = thresh("q", r, mp.mpf("0.5") * N * k_guess, mp.mpf("2") * N * k_guess, (1 - mp.mpf("1.2") * k_guess, 1 - mp.mpf("0.8") * k_guess))
print(f"S5 delta = 1e-5: n_q0 (scan) = {mp.nstr(nq, 12)}  1 - eta*_0 = {mp.nstr(1 - e, 12)}  C = {mp.nstr(nq / (N * (1 - e)), 10)}", flush=True)
print(f"=== indep_s done in {time.time() - T0:.1f} s ===")
