"""Independent check for batch W. Imports nothing from batches K-W.
Route: 8x8 xpxp covariance of (Q, S, F_in, E2) from explicit symplectic matrices; entropies from |eig(i Omega V)|;
x-slope of delta_q(x) - I0 by a three-point one-sided Richardson at x = h, 2h, 4h (not the closed form);
eta*_empty by mp.findroot (illinois, bracketed in ln k); threshold by mp.findroot (secant in ln nb).
Recomputes C and (1 - C)/k at eps = 1 and 3 bits, delta = 1e-6, and the dip D at W4's and W5's minima.
Usage: python3 indep_w.py [law|dip]
"""
import sys, time
import mpmath as mp

mp.mp.dps = 90
T0 = time.time()


def gfun(nu):
    if nu <= 1: return mp.mpf(0)
    return ((nu + 1) / 2) * mp.log((nu + 1) / 2, 2) - ((nu - 1) / 2) * mp.log((nu - 1) / 2, 2)


def sub(V, modes):
    idx = [2 * m + q for m in modes for q in (0, 1)]
    return mp.matrix([[V[i, j] for j in idx] for i in idx])


def S_vn(V, modes):
    Vs = sub(V, modes); n = len(modes)
    Om = mp.zeros(2 * n, 2 * n)
    for i in range(n):
        Om[2 * i, 2 * i + 1] = 1; Om[2 * i + 1, 2 * i] = -1
    ev = mp.eig(mp.mpc(0, 1) * Om * Vs, left=False, right=False)
    nus = sorted([abs(e) for e in ev])
    return mp.fsum(gfun(nus[2 * i + 1]) for i in range(n))   # each nu appears twice


def bs(n, i, j, tau):
    M = mp.eye(2 * n); ct, st = mp.sqrt(tau), mp.sqrt(1 - tau)
    for q in (0, 1):
        M[2 * i + q, 2 * i + q] = ct; M[2 * j + q, 2 * j + q] = ct
        M[2 * i + q, 2 * j + q] = st; M[2 * j + q, 2 * i + q] = -st
    return M


def tms(n, i, j, r):
    M = mp.eye(2 * n); ch, sh = mp.cosh(r), mp.sinh(r)
    for q, sg in ((0, 1), (1, -1)):
        M[2 * i + q, 2 * i + q] = ch; M[2 * j + q, 2 * j + q] = ch
        M[2 * i + q, 2 * j + q] = sg * sh; M[2 * j + q, 2 * i + q] = sg * sh
    return M


def cov(eta, x, nb, r):
    # modes 0 Q, 1 S, 2 F (env 1), 3 env 2
    V = mp.eye(8)
    for m in (2, 3):
        V[2 * m, 2 * m] = V[2 * m + 1, 2 * m + 1] = 2 * nb + 1
    T = tms(4, 0, 1, r); V = T * V * T.T
    t1 = 1 - (1 - x) * (1 - eta)
    B = bs(4, 1, 3, t1); V = B * V * B.T
    B = bs(4, 1, 2, eta / t1); V = B * V * B.T
    return V


def I0(eta, nb, r):
    V = cov(eta, 0, nb, r)
    return S_vn(V, [0]) + S_vn(V, [1]) - S_vn(V, [0, 1])


def dq(eta, x, nb, r):
    V = cov(eta, x, nb, r)
    return S_vn(V, [0, 2]) + S_vn(V, [1, 2]) - S_vn(V, [2]) - S_vn(V, [0, 1, 2])


def slope(eta, nb, r, h):
    f0 = I0(eta, nb, r)
    D = [(dq(eta, m * h, nb, r) - f0) / (m * h) for m in (1, 2, 4)]
    # Richardson for D(h) = s + c1 h + c2 h^2
    R1 = [2 * D[0] - D[1], 2 * D[1] - D[2]]
    return (4 * R1[0] - R1[1]) / 3


def k_empty(nb, r, eps, guess):
    f = lambda lk: I0(1 - mp.exp(lk), nb, r) - eps
    return mp.exp(mp.findroot(f, (mp.log(guess) - 1, mp.log(guess) + 1), solver="illinois"))


def threshold(r, eps, kguess):
    N = mp.sinh(r) ** 2
    state = {"k": kguess}

    def f(l):
        k = k_empty(mp.exp(l), r, eps, state["k"]); state["k"] = k
        return slope(1 - k, mp.exp(l), r, mp.mpf(10) ** -30) / k
    l0 = mp.log(N * kguess)
    l = mp.findroot(f, (l0 - mp.mpf("1e-3"), l0 + mp.mpf("1e-3")), solver="secant", tol=mp.mpf(10) ** -40)
    nb = mp.exp(l)
    return nb, k_empty(nb, r, eps, state["k"])


def rmin(eps):
    def h(n): return (n + 1) * mp.log(n + 1, 2) - n * mp.log(n, 2)
    return mp.findroot(lambda r: 2 * h(mp.sinh(r) ** 2) - eps, mp.mpf("0.3"))


sec = sys.argv[1]
if sec == "law":
    for eps, kg in [(mp.mpf(1), mp.mpf("3.9e-7")), (mp.mpf(3), mp.mpf("2.1e-7"))]:
        rm = rmin(eps); r = rm * (1 + mp.mpf("1e-6")); N = mp.sinh(r) ** 2
        k0 = k_empty(N * kg, r, eps, kg)
        nb, k = threshold(r, eps, k0)
        C = nb / (N * k); y = (1 - C) / k
        al = 2 + 3 * N + N / (1 + N)
        be = (2 * N * (2 + N) / (1 + N)) * mp.log(1 / N) - ((1 + N) + 1 / (1 + N)) * mp.log(1 + N) + 1 / (1 + N) - N
        law = al * mp.log(1 / k) + be
        print(f"eps={mp.nstr(eps,3)} r_min={mp.nstr(rm,16)} delta=1e-6: k={mp.nstr(k,14)} nb_q0={mp.nstr(nb,14)} C={mp.nstr(C,16)}")
        print(f"   (1-C)/k={mp.nstr(y,12)} law={mp.nstr(law,12)} diff={mp.nstr(y-law,4)} (O(k ln^2 k) ~ {mp.nstr(k*mp.log(k)**2,3)})")
elif sec == "dip":
    for eps, r, kg in [(mp.mpf("0.05"), mp.mpf("0.077028505"), mp.mpf("0.4")), (mp.mpf(1), mp.mpf("0.48114157"), mp.mpf("0.5"))]:
        mp.mp.dps = 50
        N = mp.sinh(r) ** 2
        # coarse start: scan nb for slope sign change
        k0 = k_empty(N * kg / 2, r, eps, kg)
        nb, k = threshold(r, eps, k0)
        D = (nb / N) / (k / (1 + k))
        print(f"eps={mp.nstr(eps,3)} r={mp.nstr(r,10)}: nb_q0={mp.nstr(nb,14)} k={mp.nstr(k,14)} D={mp.nstr(D,12)}")
print(f"[{sec}] {time.time() - T0:.1f} s")
