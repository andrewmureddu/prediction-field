"""
Batch N independent check. Imports nothing from kcore/lcore/mcore/ncore. numpy double precision.
I model rebuilt from scratch: 7 modes in xxpp order (Q, S, eF, eR, pF, pR, v); TMSV(Q,S; r = 0.5); the two
environment modes are thermal, purified by TMSV(eF, pF) and TMSV(eR, pR) with cosh 2s = 2n+1; S hits eR first
(it loses (1-x)(1-eta) of the light), then eF (the fragment F takes x(1-eta)); the key's purifier share is
pF mixed with vacuum v at transmissivity y. Entropies from |eig(i Omega V)|. Readouts by Schur complement.
Recomputes: lam_1 (best homodyne slope, by direct search over a single quadrature angle and Richardson finite
differences) at (n, y) = (0.1, 0.5) and (10, 0.5); b*_G at (1, 1) by direct optimisation over pure seeds with
finite-difference slopes; G_hom at (1, 1) with a coarse search.
"""
import numpy as np
from scipy.optimize import brentq, minimize, minimize_scalar
from scipy.linalg import expm
import time

T0 = time.time()
EPS = 0.05
NM = 7
Q, S, EF, ER, PF, PR, VV = range(7)


def tmsv(ch):
    sh = np.sqrt(ch * ch - 1)
    return ch, sh


def bs(i, j, tau, n=NM):
    tau = min(max(tau, 0.0), 1.0)
    a, b = np.sqrt(tau), np.sqrt(1 - tau)
    Mx = np.eye(n); Mx[i, i] = Mx[j, j] = a; Mx[i, j] = b; Mx[j, i] = -b
    Z = np.zeros((n, n))
    return np.block([[Mx, Z], [Z, Mx]])


def cov(eta, x, y, nb, r=0.5):
    V = np.eye(2 * NM)
    def put_tmsv(i, j, ch, sign):
        c, s = tmsv(ch)
        V[i, i] = V[j, j] = V[NM + i, NM + i] = V[NM + j, NM + j] = c
        V[i, j] = V[j, i] = s; V[NM + i, NM + j] = V[NM + j, NM + i] = -s
    put_tmsv(Q, S, np.cosh(2 * r), 1)
    put_tmsv(EF, PF, 2 * nb + 1, 1)
    put_tmsv(ER, PR, 2 * nb + 1, 1)
    wR = (1 - x) * (1 - eta)
    t1 = 1 - wR
    for (i, j, tau) in ((S, ER, t1), (S, EF, eta / t1), (PF, VV, y)):
        B = bs(i, j, tau)
        V = B @ V @ B.T
    return V


def idx(modes): return list(modes) + [NM + m for m in modes]


def sub(V, modes):
    ii = idx(modes)
    return V[np.ix_(ii, ii)]


def entropy(Vs):
    n = Vs.shape[0] // 2
    Om = np.block([[np.zeros((n, n)), np.eye(n)], [-np.eye(n), np.zeros((n, n))]])
    nus = np.sort(np.abs(np.linalg.eigvals(1j * Om @ Vs)).real)[::2]
    out = 0.0
    for nu in nus:
        t = (nu - 1) / 2
        if t > 1e-15: out += (1 + t) * np.log2(1 + t) - t * np.log2(t)
    return out


def mi_QS(VQS):
    # VQS in xxpp order over (Q, S')
    return entropy(VQS[np.ix_([0, 2], [0, 2])]) + entropy(VQS[np.ix_([1, 3], [1, 3])]) - entropy(VQS)


def cond_on(V, Wfun):
    """condition QS' on a measurement of the key (EF, PF); Wfun(VK) returns the gain matrix G, Vc = VA - C G C^T."""
    a, b = idx([Q, S]), idx([EF, PF])
    VA, VK, C = V[np.ix_(a, a)], V[np.ix_(b, b)], V[np.ix_(a, b)]
    return VA - C @ Wfun(VK) @ C.T


def I0(eta, nb): return mi_QS(sub(cov(eta, 0, 0, nb), [Q, S]))


def eta_empty(nb): return brentq(lambda e: I0(e, nb) - EPS, 1e-4, 1 - 1e-9, xtol=1e-15)


# key ordering in xxpp over (EF, PF): (x_F, x_R, p_F, p_R)
def W_hom(th):
    v = np.array([np.cos(th), -np.sin(th), 0, 0])
    return lambda VK: np.outer(v, v) / (v @ VK @ v)


def W_sig(sig): return lambda VK: np.linalg.inv(VK + sig)


def delta(eta, x, y, nb, Wf): return mi_QS(cond_on(cov(eta, x, y, nb), Wf))


def slope(e0, y, nb, Wf, h=2e-6):
    i0 = I0(e0, nb)
    f = lambda hh: (delta(e0, hh / (1 - e0), y, nb, Wf) - i0) / hh
    return 2 * f(h) - f(2 * h)          # Richardson


def passive(p):
    a, b, c, d = p
    H = np.array([[a, c + 1j * d], [c - 1j * d, b]])
    U = expm(1j * H)
    return np.block([[U.real, -U.imag], [U.imag, U.real]])   # already xxpp


def sig_pure(p):
    O = passive(p[:4]); s1, s2 = 8 * np.tanh(p[4]), 8 * np.tanh(p[5])
    return O @ np.diag([np.exp(s1), np.exp(s2), np.exp(-s1), np.exp(-s2)]) @ O.T


print("independent check, batch N (numpy double)")
for nb, y in ((0.1, 0.5), (10, 0.5)):
    e0 = eta_empty(nb)
    r = minimize_scalar(lambda th: slope(e0, y, nb, W_hom(th)), bounds=(-np.pi / 2, np.pi / 2), method="bounded",
                        options=dict(xatol=1e-7))
    print(f"  n {nb} y {y}: eta*_empty {e0:.8f}  best single-quadrature slope {r.fun:.6f} at tan th {np.tan(r.x):.5f}  [{time.time() - T0:.0f}s]", flush=True)

nb, y = 1.0, 1.0
e0 = eta_empty(nb)
rh = minimize_scalar(lambda th: slope(e0, y, nb, W_hom(th)), bounds=(-np.pi / 2, np.pi / 2), method="bounded")
print(f"  n 1 y 1: best single-quadrature slope {rh.fun:.6f} (tan th {np.tan(rh.x):.5f})", flush=True)
rng = np.random.default_rng(3)
best = np.inf
for i in range(12):
    p0 = rng.normal(size=6) * np.array([2, 2, 2, 2, 1, 1])
    rr = minimize(lambda p: slope(e0, y, nb, W_sig(sig_pure(p))), p0, method="Nelder-Mead",
                  options=dict(maxiter=1500, xatol=1e-7, fatol=1e-9))
    best = min(best, rr.fun)
print(f"  n 1 y 1: b*_G over pure seeds by direct finite differences (12 starts) {best:.6f}  rho {best / rh.fun:.5f}  [{time.time() - T0:.0f}s]", flush=True)


def m_hom(e):
    best = np.inf
    for th in np.linspace(-np.pi / 2, np.pi / 2, 13):
        for x0 in (0.05, 0.3, 0.7, 1.0):
            v = delta(e, x0, y, nb, W_hom(th))
            best = min(best, v)
    # refine from the best few
    f = lambda p: delta(e, min(max(p[0], 0.0), 1.0), y, nb, W_hom(p[1]))
    cands = [(delta(e, xx, y, nb, W_hom(th)), xx, th) for th in np.linspace(-np.pi / 2, np.pi / 2, 13) for xx in (0.05, 0.3, 0.7, 1.0)]
    cands.sort()
    for v, xx, th in cands[:3]:
        rr = minimize(f, [xx, th], method="Nelder-Mead", options=dict(xatol=1e-8, fatol=1e-12))
        best = min(best, rr.fun)
    return best


es = brentq(lambda e: m_hom(e) - EPS, e0, min(0.999, 4 * e0), xtol=1e-9)
print(f"  n 1 y 1: G_hom {es / e0 - 1:.5f}  (eta* {es:.7f})  [{time.time() - T0:.0f}s]")


# ---- Bell readout as a physical circuit: 50:50 beam splitter on (F, R^y), then x-homodyne on one port and
# p-homodyne on the other (no Schur formula for commuting pairs is reused).
def delta_bell_circuit(eta, x, y, nb):
    V = cov(eta, x, y, nb)
    B = bs(EF, PF, 0.5)
    V = B @ V @ B.T
    # after the BS, out1 = (F + R)/sqrt2 (mode EF), out2 = (R - F)/sqrt2 (mode PF) in this convention:
    # measure x on out2 (∝ x_R - x_F) and p on out1 (∝ p_F + p_R)
    a = idx([Q, S])
    meas = [PF, NM + EF]                 # x of mode PF, p of mode EF
    VA, VB, C = V[np.ix_(a, a)], V[np.ix_(meas, meas)], V[np.ix_(a, meas)]
    return mi_QS(VA - C @ np.linalg.inv(VB) @ C.T)


def delta_q(eta, x, y, nb):
    V = cov(eta, x, y, nb)
    e = lambda ms: entropy(sub(V, ms))
    return e([Q, EF, PF]) + e([S, EF, PF]) - e([EF, PF]) - e([Q, S, EF, PF])


def m_x(fun, e):
    xs = np.r_[0, np.logspace(-6, -2, 5), np.linspace(0.025, 1, 40)]
    v = [fun(e, xx) for xx in xs]
    i = int(np.argmin(v))
    lo, hi = xs[max(i - 1, 0)], xs[min(i + 1, len(xs) - 1)]
    r = minimize_scalar(lambda xx: fun(e, xx), bounds=(lo, hi), method="bounded", options=dict(xatol=1e-9))
    return min(r.fun, min(v))


for nb, y in ((1.0, 1.0), (0.1, 1.0), (1.0, 0.25)):
    e0 = eta_empty(nb)
    fb = lambda e, xx: delta_bell_circuit(e, xx, y, nb)
    fq = lambda e, xx: delta_q(e, xx, y, nb)
    eb = brentq(lambda e: m_x(fb, e) - EPS, e0, 0.999, xtol=1e-10)
    eq = brentq(lambda e: m_x(fq, e) - EPS, e0, 0.999, xtol=1e-10)
    print(f"  n {nb} y {y}: G_bell (circuit) {eb / e0 - 1:.5f}   G_q {eq / e0 - 1:.5f}  [{time.time() - T0:.0f}s]", flush=True)
