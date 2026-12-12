"""Independent check for batch R. Imports nothing from batches K-R (no ocore, qcore, rcore).
Full 14x14 xxpp covariance of the 7-mode I model built from explicit symplectic matrices; entropies from
|eig(i Omega V)|; scipy root finders and bounded minimisers. Usage: python3 indep_r.py <a|b|c>
 a: r_min, n_q0 at r = 0.06 and r = 3 (min over x by bounded scalar minimisation, not a grid)
 b: G_hom / y at n = 1, y = 1e-4, by a physical circuit (beam splitter on F, R^y, then x-homodyne of one port)
 c: delta_gen at the saved R5 optima, by a physical route (inverse passive circuit on (F, R^y),
    then two single-mode general-dyne measurements in sequence), plus a Powell re-optimisation from there
"""
import sys, math, time
import numpy as np
from scipy.optimize import brentq, minimize_scalar, minimize

EPS = 0.05
NM = 7
pr = lambda *a: print(*a, flush=True)


def gfun(nu):
    if nu <= 1 + 1e-13: return 0.0
    a, b = (nu + 1) / 2, (nu - 1) / 2
    return a * math.log2(a) - b * math.log2(b)


def Omega(n):
    return np.block([[np.zeros((n, n)), np.eye(n)], [-np.eye(n), np.zeros((n, n))]])


def entropy(V):
    n = V.shape[0] // 2
    ev = np.abs(np.linalg.eigvals(1j * Omega(n) @ V))
    ev = np.sort(ev)[::2]
    return sum(gfun(v) for v in ev)


def sub(V, modes):
    idx = list(modes) + [m + NM for m in modes]
    return V[np.ix_(idx, idx)]


def S_tms(i, j, r):
    S = np.eye(2 * NM); ch, sh = math.cosh(r), math.sinh(r)
    for (a, b, sg) in ((i, j, 1), (i + NM, j + NM, -1)):
        S[a, a] = S[b, b] = ch; S[a, b] = S[b, a] = sg * sh
    return S


def S_bs(i, j, tau):
    S = np.eye(2 * NM); t = math.sqrt(min(max(tau, 0), 1)); s = math.sqrt(1 - min(max(tau, 0), 1))
    for (a, b) in ((i, j), (i + NM, j + NM)):
        S[a, a] = S[b, b] = t; S[a, b] = s; S[b, a] = -s
    return S


def state(eta, x, y, nb, r):
    V = np.eye(2 * NM)
    ra = 0.5 * math.acosh(2 * nb + 1)
    for S in (S_tms(0, 1, r), S_tms(2, 4, ra), S_tms(3, 5, ra)):
        V = S @ V @ S.T
    t1 = 1 - (1 - x) * (1 - eta)
    for S in (S_bs(1, 3, t1), S_bs(1, 2, eta / t1), S_bs(4, 6, y)):
        V = S @ V @ S.T
    return V


def MI(V, A, B):
    return entropy(sub(V, A)) + entropy(sub(V, B)) - entropy(sub(V, A + B))


def CMI(V, A, B, C):
    return entropy(sub(V, A + C)) + entropy(sub(V, B + C)) - entropy(sub(V, C)) - entropy(sub(V, A + B + C))


def I0(eta, nb, r):
    return MI(state(eta, 0.0, 0.0, nb, r), [0], [1])


def eta0(nb, r):
    return brentq(lambda e: I0(e, nb, r) - EPS, 1e-7, 1 - 1e-13, xtol=1e-15)


def dq(eta, x, nb, r, y=0.0):
    return CMI(state(eta, x, y, nb, r), [0], [1], [2, 4])


def qsign(nb, r):
    e = eta0(nb, r) * (1 + 1e-6)
    best = I0(e, nb, r)
    for (lo, hi) in ((1e-9, 1e-3), (1e-3, 0.1), (0.1, 1.0)):
        res = minimize_scalar(lambda x: dq(e, x, nb, r), bounds=(lo, hi), method="bounded", options=dict(xatol=1e-10))
        best = min(best, res.fun, dq(e, hi, nb, r))
    return best - EPS


def h(n):
    return (n + 1) * math.log2(n + 1) - n * math.log2(n)


def cond_measure(V, modes, sig):
    """condition the rest on a general-dyne of `modes` (xxpp sub-block) with seed sig; returns the full matrix
    with those modes' rows/cols left in place (they are traced afterwards by the caller)."""
    idx = list(modes) + [m + NM for m in modes]
    rest = [k for k in range(2 * NM) if k not in idx]
    VB = V[np.ix_(idx, idx)]; C = V[np.ix_(rest, idx)]
    Vr = V[np.ix_(rest, rest)] - C @ np.linalg.solve(VB + sig, C.T)
    W = V.copy(); W[np.ix_(rest, rest)] = Vr
    W[np.ix_(rest, idx)] = 0; W[np.ix_(idx, rest)] = 0; W[np.ix_(idx, idx)] = np.eye(len(idx))
    return W


sec = sys.argv[1]; T0 = time.time()
pr(f"=== indep_r {sec} start {time.strftime('%H:%M:%S', time.gmtime())} UTC ===")

if sec == "a":
    rm = brentq(lambda r: 2 * h(math.sinh(r) ** 2) - EPS, 1e-3, 1.0, xtol=1e-15)
    pr(f"r_min = {rm:.10f}")
    for r, lo, hi in ((0.06, 1e-4, 2e-3), (3.0, 20.0, 80.0)):
        sl, sh = qsign(lo, r), qsign(hi, r)
        root = math.exp(brentq(lambda l: qsign(math.exp(l), r), math.log(lo), math.log(hi), xtol=1e-7))
        pr(f"r = {r}: qsign({lo}) = {sl:+.3e}, qsign({hi}) = {sh:+.3e}; n_q0 = {root:.6g}; ratio = {root / math.sinh(r) ** 2:.5f}")

elif sec == "b":
    nb, r, y = 1.0, 0.5, 1e-4
    e0 = eta0(nb, r)

    def d_hom(eta, x, th):
        V = state(eta, x, y, nb, r)
        # physical circuit: beam splitter mixing F (2) and R^y (4), output port 2 = cos(th) F - sin(th) R
        S = np.eye(2 * NM); c, s = math.cos(th), math.sin(th)
        for (a, b) in ((2, 4), (2 + NM, 4 + NM)):
            S[a, a] = c; S[a, b] = -s; S[b, a] = s; S[b, b] = c
        V = S @ V @ S.T
        W = cond_measure(V, [2], np.diag([1e-14, 1e14]))  # x-homodyne of port 2 (seed squeezed to 1e-14)
        return MI(W, [0], [1])

    def mdel(eta):
        best = I0(eta, nb, r)
        for th0 in np.linspace(1.40, 1.5707, 8):
            res = minimize(lambda z: d_hom(eta, min(max(z[0], 0.0), 1.0), z[1]), [0.99, th0], method="Nelder-Mead",
                           options=dict(xatol=1e-9, fatol=1e-14, maxfev=600))
            best = min(best, res.fun)
        return best

    es = brentq(lambda e: mdel(e) - EPS, e0, e0 * 1.01, xtol=1e-15)
    G = es / e0 - 1
    pr(f"n = 1, y = 1e-4: eta*_empty = {e0:.12f}  eta*_hom = {es:.12f}  G_hom/y = {G / y:.6f}")
    res = minimize_scalar(lambda th: d_hom(es, 1.0, th), bounds=(1.45, math.pi / 2), method="bounded", options=dict(xatol=1e-12))
    pr(f"   at x = 1: theta* = {res.x:.8f}, kappa* = tan(theta*) sqrt(y) = {math.tan(res.x) * math.sqrt(y):.5f}")

elif sec == "c":
    r = 0.5
    for (nb, y) in ((0.03, 0.01), (0.06, 0.001)):
        z = np.load(f"r5_opt_{nb}_{y}.npy"); es, vrep = z[-2], z[-1]; z = z[:-2]
        x = math.sin(z[0]) ** 2; t, al, be, ph = z[1:5]; s1, s2 = 6 * math.tanh(z[5] / 6), 6 * math.tanh(z[6] / 6)

        def d_phys(x, t, al, be, ph, s1, s2):
            V = state(es, x, y, nb, r)
            U = np.array([[np.exp(1j * (ph + al)) * math.cos(t), np.exp(1j * (ph + be)) * math.sin(t)],
                          [-np.exp(1j * (ph - be)) * math.sin(t), np.exp(1j * (ph - al)) * math.cos(t)]])
            Ui = U.conj().T  # undo the seed's passive circuit on (F, R^y)
            S = np.eye(2 * NM); m = [2, 4]
            for a in range(2):
                for b in range(2):
                    S[m[a], m[b]] = Ui[a, b].real; S[m[a], m[b] + NM] = -Ui[a, b].imag
                    S[m[a] + NM, m[b]] = Ui[a, b].imag; S[m[a] + NM, m[b] + NM] = Ui[a, b].real
            V = S @ V @ S.T
            V = cond_measure(V, [2], np.diag([math.exp(-2 * s1), math.exp(2 * s1)]))
            V = cond_measure(V, [4], np.diag([math.exp(-2 * s2), math.exp(2 * s2)]))
            return MI(V, [0], [1])

        d0 = d_phys(x, t, al, be, ph, s1, s2)
        pr(f"(n, y) = ({nb}, {y}): eta*_q = {es:.10f}  delta_gen reported = {vrep:.10f}  physical route = {d0:.10f}  diff = {d0 - vrep:.2e}  margin = {d0 - EPS:+.4e}")
        f = lambda p: d_phys(min(max(p[0], 0), 1), p[1], p[2], p[3], p[4], max(min(p[5], 12), -12), max(min(p[6], 12), -12))
        res = minimize(f, [x, t, al, be, ph, s1, s2], method="Powell", options=dict(xtol=1e-8, ftol=1e-13, maxfev=4000))
        pr(f"   Powell from there with |s| <= 12: min delta = {res.fun:.10f}  margin = {res.fun - EPS:+.4e}  x = {min(max(res.x[0],0),1):.5f}  s = ({res.x[5]:.3f}, {res.x[6]:.3f})")
        # exact Bell limit (infinite squeezing), x optimised: joint homodyne x_F - x_R, p_F + p_R
        def d_bell(x):
            V = state(es, x, y, nb, r)
            S = np.eye(2 * NM); c = 1 / math.sqrt(2)
            for (a, b) in ((2, 4), (2 + NM, 4 + NM)):
                S[a, a] = c; S[a, b] = -c; S[b, a] = c; S[b, b] = c
            V = S @ V @ S.T   # port 2 = (F - R)/sqrt2, port 4 = (F + R)/sqrt2
            V = cond_measure(V, [2], np.diag([1e-14, 1e14]))
            V = cond_measure(V, [4], np.diag([1e14, 1e-14]))
            return MI(V, [0], [1])
        rb = minimize_scalar(d_bell, bounds=(0.01, 1.0), method="bounded", options=dict(xatol=1e-10))
        pr(f"   exact Bell limit, x optimised: min delta = {rb.fun:.10f}  margin = {rb.fun - EPS:+.4e}  x = {rb.x:.5f}")

pr(f"=== indep_r {sec} done in {time.time() - T0:.1f} s ===")
