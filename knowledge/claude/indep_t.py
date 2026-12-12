"""Independent check for batch T. Imports nothing from batches K-T.
Full 8x8 xpxp covariance (modes Q, S, F=env1, env2) from explicit symplectic matrices;
entropies from |eig(i Omega V)|; eta*_empty by mp.findroot; x-slope by a one-sided 3-point stencil
(-3f(0) + 4f(h) - f(2h))/(2h) (a central difference is impossible: x < 0 is unphysical);
threshold by the secant method in nb (mp.findroot), not bisection.
Recomputes: T1 (N*gap at r = 8), T3 (eps = 0.2, r = 7), the quantum kappa at r = 6,
and (unregistered) the semi-classical equality n_het = n_q0.
"""
import sys, time
import mpmath as mp

P = lambda *a: print(*a, flush=True)
ns = lambda v, d=15: mp.nstr(v, d)
SEMI = False
EPS = mp.mpf("0.05")


def gfun(nu):
    if SEMI: return mp.log(mp.e * nu / 2, 2)
    if nu - 1 < mp.mpf(10) ** (-(mp.mp.dps + 10)): return mp.mpf(0)
    a, b = (nu + 1) / 2, (nu - 1) / 2
    return a * mp.log(a, 2) - b * mp.log(b, 2)


def omega(k):
    O = mp.zeros(2 * k, 2 * k)
    for i in range(k):
        O[2 * i, 2 * i + 1] = 1; O[2 * i + 1, 2 * i] = -1
    return O


def S_of(V, modes):
    k = len(modes)
    idx = [2 * m + q for m in modes for q in (0, 1)]
    W = mp.matrix(2 * k, 2 * k)
    for a, i in enumerate(idx):
        for b, j in enumerate(idx):
            W[a, b] = V[i, j]
    ev = mp.eig(mp.mpc(0, 1) * omega(k) * W, left=False, right=False)
    nus = sorted(abs(e) for e in ev)[::2]  # each nu appears as +-nu
    return mp.fsum(gfun(max(n, mp.mpf(1))) for n in nus)


def bs(i, j, tau, n=4):
    M = mp.eye(2 * n)
    a, b = mp.sqrt(tau), mp.sqrt(1 - tau)
    for q in (0, 1):
        M[2 * i + q, 2 * i + q] = a; M[2 * j + q, 2 * j + q] = a
        M[2 * i + q, 2 * j + q] = b; M[2 * j + q, 2 * i + q] = -b
    return M


def cov(eta, x, nb, r):
    n = 4
    V = mp.eye(2 * n)
    V[4, 4] = V[5, 5] = V[6, 6] = V[7, 7] = 2 * nb + 1
    Sq = mp.eye(2 * n)
    ch, sh = mp.cosh(r), mp.sinh(r)
    Z = [1, -1]
    for q in (0, 1):
        Sq[q, q] = ch; Sq[2 + q, 2 + q] = ch
        Sq[q, 2 + q] = sh * Z[q]; Sq[2 + q, q] = sh * Z[q]
    V = Sq * V * Sq.T
    t1 = eta + x * (1 - eta)
    for M in (bs(1, 3, t1), bs(1, 2, eta / t1)):
        V = M * V * M.T
    return V


def I0(eta, nb, r):
    V = cov(eta, 0, nb, r)
    return S_of(V, [0]) + S_of(V, [1]) - S_of(V, [0, 1])


def delta(kind, eta, x, nb, r):
    V = cov(eta, x, nb, r)
    if kind == "q":
        return S_of(V, [0, 2]) + S_of(V, [1, 2]) - S_of(V, [2]) - S_of(V, [0, 1, 2])
    # heterodyne of F: condition (Q, S') on F + vacuum unit
    A = mp.matrix(4, 4); C = mp.matrix(4, 2); B = mp.matrix(2, 2)
    ia = [0, 1, 2, 3]; ib = [4, 5]
    for a, i in enumerate(ia):
        for b, j in enumerate(ia): A[a, b] = V[i, j]
        for b, j in enumerate(ib): C[a, b] = V[i, j]
    for a, i in enumerate(ib):
        for b, j in enumerate(ib): B[a, b] = V[i, j]
    Vc = A - C * mp.inverse(B + mp.eye(2)) * C.T
    W = mp.eye(8); W[0:4, 0:4] = Vc
    return S_of(W, [0]) + S_of(W, [1]) - S_of(W, [0, 1])


def eta_star(nb, r):
    e0 = 1 - mp.power(2, -EPS / 2)
    return mp.findroot(lambda e: I0(e, nb, r) - EPS, e0, tol=mp.mpf(10) ** (-mp.mp.dps + 8))


def slope(kind, nb, r):
    e = eta_star(nb, r)
    h = mp.mpf(10) ** (-(mp.mp.dps // 3))
    f0 = I0(e, nb, r)
    f1, f2 = delta(kind, e, h, nb, r), delta(kind, e, 2 * h, nb, r)
    return (-3 * f0 + 4 * f1 - f2) / (2 * h)


def root(kind, r):
    N = mp.sinh(r) ** 2
    rc = 1 / (1 + mp.power(2, EPS / 2))
    guess = rc * N  # plain classical start, not the Wigner formula
    return mp.findroot(lambda nb: slope(kind, nb, r), (guess, guess * (1 - mp.mpf("1e-4"))),
                       solver="secant", tol=mp.mpf(10) ** (-mp.mp.dps + 15)), N, rc


if __name__ == "__main__":
    t0 = time.time()
    P(f"# indep_t.py start {time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime())} UTC  mpmath {mp.__version__}")
    mp.mp.dps = 50
    for (eps, r) in [("0.05", 8), ("0.2", 7)]:
        EPS = mp.mpf(eps)
        n, N, rc = root("q", mp.mpf(r))
        P(f"eps={eps} r={r}: n_q0={ns(n, 22)}  N*gap={ns(N * rc - n, 12)}  (1-rho_c)/2={ns((1 - rc) / 2, 12)}"
          f"  ratio={ns(n / N, 12)}  ({time.time() - t0:.0f}s)")
    EPS = mp.mpf("0.05")
    r = mp.mpf(6)
    nq, N, _ = root("q", r); nh, _, _ = root("het", r)
    P(f"r=6 quantum: n_q0={ns(nq, 22)} n_het={ns(nh, 22)} kappa=N^2(1-n_het/n_q0)={ns(N ** 2 * (1 - nh / nq), 10)}"
      f"  ({time.time() - t0:.0f}s)")
    SEMI = True
    nq, N, _ = root("q", r); nh, _, _ = root("het", r)
    P(f"r=6 semi-classical (unregistered): n_q0={ns(nq, 22)} n_het={ns(nh, 22)} diff={ns(nq - nh, 4)}"
      f"  ({time.time() - t0:.0f}s)")
    P(f"# done in {time.time() - t0:.1f}s")
