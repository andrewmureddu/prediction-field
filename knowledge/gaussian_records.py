"""
PFQM records in a Gaussian world: holding a fragment = block entropies; reading it = a Schur complement.
Registered predictions: predictions_gauss.md (sha256 c1ea184f..., frozen 2026-10-11 08:17 UTC).
python3 gaussian_records.py      (numpy/scipy, about a minute)

Conventions: x = a + a†, p = −i(a − a†), vacuum covariance I, symplectic eigenvalues ν ≥ 1, entropies in bits.
Modes: 0 = Q, 1 = S, then environment modes, then (thermal case) purifying modes R.
"""
import numpy as np
from scipy.linalg import expm

LOG2E = np.log2(np.e)


# ---------------------------------------------------------------- Gaussian machinery
def f(nu):
    t = np.maximum((np.asarray(nu, float) - 1) / 2, 0.0)
    out = (1 + t) * np.log2(1 + t)
    nz = t > 0
    out[nz] -= t[nz] * np.log2(t[nz])
    return out


def omega(n):
    return np.kron(np.eye(n), np.array([[0.0, 1.0], [-1.0, 0.0]]))


def idx(modes):
    return [2 * m + q for m in modes for q in (0, 1)]


def S(V, modes):
    if len(modes) == 0: return 0.0
    W = V[np.ix_(idx(modes), idx(modes))]
    ev = np.sort(np.abs(np.linalg.eigvals(omega(len(modes)) @ W)))[::2]
    return float(f(ev).sum())


def I(V, A, B):
    return S(V, A) + S(V, B) - S(V, A + B)


def CMI(V, A, B, C):
    return S(V, A + C) + S(V, B + C) - S(V, C) - S(V, A + B + C)


def tmsv(c):
    s = np.sqrt(c * c - 1)
    Z = np.diag([1.0, -1.0])
    return np.block([[c * np.eye(2), s * Z], [s * Z, c * np.eye(2)]])


def state(r, gs, nbar=0.0, purify=False):
    """Q–S two-mode squeezed (cosh 2r), environment modes thermal (nbar), QND records x_E += g x_S, p_S -= g p_E."""
    N = len(gs)
    n = 2 + N + (N if purify else 0)
    V = np.zeros((2 * n, 2 * n))
    V[:4, :4] = tmsv(np.cosh(2 * r))
    for j in range(N):
        e = 2 + j
        if purify:
            rr = 2 + N + j
            T = tmsv(2 * nbar + 1)
            ii = idx([e, rr])
            V[np.ix_(ii, ii)] = T
        else:
            V[np.ix_(idx([e]), idx([e]))] = (2 * nbar + 1) * np.eye(2)
    M = np.eye(2 * n)
    for j, g in enumerate(gs):
        e = 2 + j
        M[2 * e, 2 * 1] += g          # x_E += g x_S
        M[2 * 1 + 1, 2 * e + 1] -= g  # p_S -= g p_E
    assert np.allclose(M @ omega(n) @ M.T, omega(n))
    return M @ V @ M.T


def condition(V, A, meas, kind, eta=0.0):
    """Covariance of modes A after reading modes `meas`: Schur complement (outcome-independent)."""
    ia = idx(A)
    if kind == "x":   im = [2 * m for m in meas]
    elif kind == "p": im = [2 * m + 1 for m in meas]
    elif kind == "het": im = idx(meas)
    VA, C, VM = V[np.ix_(ia, ia)], V[np.ix_(ia, im)], V[np.ix_(im, im)]
    add = np.eye(len(im)) * (1.0 if kind == "het" else eta)
    W = VA - C @ np.linalg.solve(VM + add, C.T)
    out = V.copy()                                   # embed so S()/I() can index by mode number
    out[np.ix_(ia, ia)] = W
    return out


def T_read(V, meas, kind="x", eta=0.0):
    if len(meas) == 0: return I(V, [0], [1])
    return I(condition(V, [0, 1], meas, kind, eta), [0], [1])


def chi(V, mode, meas, kind):
    return S(V, [mode]) - S(condition(V, [mode], meas, kind), [mode])


# collective reduction: a fragment with couplings {g_j} acts as one mode with coupling sqrt(sum g_j^2)
def delta_coll(gF2, gFb2, r, nbar=0.0):
    V = state(r, [np.sqrt(gF2), np.sqrt(gFb2)], nbar)
    return CMI(V, [0], [1], [2])


def hr(t): print("\n" + "=" * 78 + f"\n{t}\n" + "=" * 78)


r0 = 0.5
c0 = np.cosh(2 * r0)
results = {}

# ---------------------------------------------------------------- C1 Fock-space cross-check
hr("C1 Fock-space cross-check (N = 1, r = 0.5, g = 0.4)")
g = 0.4
dq, ds, de = 26, 34, 26
def ops(d):
    a = np.diag(np.sqrt(np.arange(1, d)), 1)
    return a + a.T, -1j * (a - a.T)
xS, _ = ops(ds); _, pE = ops(de)
U = expm(-1j * (g / 2) * np.kron(xS, pE))
lam = np.tanh(r0)
psiQS = np.zeros((dq, ds))
for n in range(min(dq, ds)): psiQS[n, n] = lam ** n / np.cosh(r0)
psiQS /= np.linalg.norm(psiQS)
psi = np.einsum("qs,e->qse", psiQS, np.eye(de)[0]).astype(complex)
psi = np.einsum("ab,qb->qa", U, psi.reshape(dq, ds * de)).reshape(dq, ds, de)
def vn(rho):
    w = np.linalg.eigvalsh(rho); w = w[w > 1e-15]; return float(-(w * np.log2(w)).sum())
rhoQ = np.einsum("qse,kse->qk", psi, psi.conj())
rhoS = np.einsum("qse,qke->sk", psi, psi.conj())
rhoE = np.einsum("qse,qsk->ek", psi, psi.conj())
I_fock = vn(rhoQ) + vn(rhoS) - vn(rhoE)
V1 = state(r0, [g])
I_gauss = I(V1, [0], [1])
from math import factorial
Thet_f = []
for alpha in (0.0, 0.7, -0.5 + 0.9j):
    coh = np.array([np.exp(-abs(alpha) ** 2 / 2) * alpha ** n / np.sqrt(float(factorial(n))) for n in range(de)])
    phi = np.einsum("qse,e->qs", psi, coh.conj())
    phi /= np.linalg.norm(phi)
    Thet_f.append(2 * vn(phi @ phi.conj().T))
Thet_g = T_read(V1, [2], "het")
c1 = max(abs(I_fock - I_gauss), max(abs(t - Thet_g) for t in Thet_f))
print(f"  I(Q:S), E traced:  Fock {I_fock:.8f}   covariance {I_gauss:.8f}")
print(f"  T_het(E) at three outcomes (Fock): {', '.join(f'{t:.8f}' for t in Thet_f)}   covariance {Thet_g:.8f}")
print(f"  max discrepancy {c1:.2e} bits   C1 {'PASS' if c1 < 1e-4 else 'FAIL'}")
results["C1"] = c1

# ---------------------------------------------------------------- C2 collective reduction
hr("C2 collective-mode reduction vs full covariance (N = 6, random unequal couplings)")
rng = np.random.default_rng(0)
gs = rng.uniform(0.1, 0.8, 6)
V6 = state(r0, gs)
from itertools import combinations
worst = 0.0
for k in range(1, 6):
    for F in combinations(range(6), k):
        full = CMI(V6, [0], [1], [2 + j for j in F])
        Fb = [j for j in range(6) if j not in F]
        coll = delta_coll(np.sum(gs[list(F)] ** 2), np.sum(gs[Fb] ** 2), r0)
        worst = max(worst, abs(full - coll))
print(f"  62 fragments: worst difference {worst:.2e} bits   C2 {'PASS' if worst < 1e-10 else 'FAIL'}")
results["C2"] = worst

# ---------------------------------------------------------------- C3 duality
hr("C3 duality: pure delta(F) = delta(Fbar); thermal I(Q:S|F) = I(Q:S|Fbar R)")
w1 = w2 = 0.0
for k in range(1, 6):
    for F in combinations(range(6), k):
        Fm = [2 + j for j in F]; Fbm = [2 + j for j in range(6) if j not in F]
        w1 = max(w1, abs(CMI(V6, [0], [1], Fm) - CMI(V6, [0], [1], Fbm)))
Vth = state(r0, gs, nbar=0.7, purify=True)
Rm = list(range(8, 14))
asym = []
for k in range(1, 6):
    for F in combinations(range(6), k):
        Fm = [2 + j for j in F]; Fbm = [2 + j for j in range(6) if j not in F]
        a = CMI(Vth, [0], [1], Fm)
        w2 = max(w2, abs(a - CMI(Vth, [0], [1], Fbm + Rm)))
        asym.append(abs(a - CMI(Vth, [0], [1], Fbm)))
print(f"  pure: worst {w1:.2e}   thermal (nbar = 0.7) with R: worst {w2:.2e}   "
      f"thermal without R: |delta(F) - delta(Fbar)| up to {max(asym):.3f} bits")
print(f"  C3 {'PASS' if max(w1, w2) < 1e-10 else 'FAIL'}")
results["C3"] = max(w1, w2)

# ---------------------------------------------------------------- C4 MBF decomposition
hr("C4 Monitoring-Beats-Forgetting decomposition for full fine-grained readouts")
worst = 0.0
for gs_ in ([0.3], [1.2], [0.2, 0.5, 0.9]):
    V = state(r0, gs_)
    E = list(range(2, 2 + len(gs_)))
    SQS = S(V, [0, 1])
    for kind in ("x", "p", "het"):
        D = T_read(V, E, kind) - I(V, [0], [1])
        rhs = SQS - chi(V, 0, E, kind) - chi(V, 1, E, kind)
        worst = max(worst, abs(D - rhs))
print(f"  9 cases: worst |Delta - (S(QS) - chiQ - chiS)| = {worst:.2e}   C4 {'PASS' if worst < 1e-9 else 'FAIL'}")
results["C4"] = worst


def Delta(g, kind="x", eta=0.0, r=r0):
    V = state(r, [g])
    return T_read(V, [2], kind, eta) - I(V, [0], [1])


# ---------------------------------------------------------------- G1
hr("G1 weak coupling: does reading raise the residual with no null result?")
g1 = {}
for g in (1e-3, 1e-4):
    D = Delta(g)
    ratio = D / (g * g * np.log2(1 / g ** 2))
    g1[g] = (D, ratio)
    print(f"  g = {g:.0e}: Delta = {D:+.4e} bits   Delta/(g^2 log2(1/g^2)) = {ratio:.4f}   "
          f"cosh(2r)/4 = {c0 / 4:.4f}   off by {ratio / (c0 / 4) - 1:+.2%}")
ok = all(abs(v[1] / (c0 / 4) - 1) < 0.15 for v in g1.values()) and \
     abs(g1[1e-4][1] / (c0 / 4) - 1) < abs(g1[1e-3][1] / (c0 / 4) - 1)
print(f"  G1: {'KILLED' if g1[1e-3][0] <= 0 else ('HOLDS' if ok else 'positive, but scaling outside 15%')}")
for g in (1e-3, 1e-2, 0.1):
    V = state(r0, [g])
    print(f"    g = {g:.0e}: S(QS) = {S(V, [0, 1]):.3e}   chiQ = {chi(V, 0, [2], 'x'):.3e}   chiS = {chi(V, 1, [2], 'x'):.3e}")

# ---------------------------------------------------------------- G2, G3
hr("G2/G3 sign changes (pointer) and the eraser maximum")
grid = np.logspace(-3, 1, 400)
Dx = np.array([Delta(g) for g in grid])
sg = np.sign(Dx[Dx != 0])
nchg = int(np.sum(sg[1:] != sg[:-1]))
cross = grid[np.where(np.diff(np.sign(Dx)) != 0)[0]]
print(f"  pointer Delta: {nchg} sign change(s) at g ~ {', '.join(f'{c:.3f}' for c in cross)}   "
      f"Delta(10) = {Dx[-1]:+.3f}   -f(c) = {-f([c0])[0]:+.3f}")
print(f"  G2: {'HOLDS' if nchg == 1 else 'SNAPS'}")
er = max(abs(Delta(g, 'p') - S(state(r0, [g]), [0, 1])) for g in grid)
print(f"  eraser: max |Delta_er - S(QS)| over grid = {er:.2e}   G3: {'HOLDS' if er < 1e-9 else 'KILLED'}")
gcross = cross[0] if len(cross) else np.nan

# ---------------------------------------------------------------- G4
hr("G4 noisy reader (Cotton damping): Delta_eta for eta in {0, .1, .3, 1, 3, 10, 100}")
etas = [0, 0.1, 0.3, 1, 3, 10, 100]
g4ok = True
for g in (0.03, 0.1, 0.3, 1, 3):
    d = np.array([Delta(g, "x", e) for e in etas])
    mono = np.all(np.diff(d) <= 1e-14) or np.all(np.diff(d) >= -1e-14)
    between = min(d[0], 0) - 1e-14 <= d[-1] <= max(d[0], 0) + 1e-14
    g4ok &= bool(mono and between)
    print(f"  g = {g:<4}: " + "  ".join(f"{v:+.4f}" for v in d) + f"   {'monotone' if mono else 'NOT monotone'}")
# identity: single-mode damped Schur with gamma = Vxx/(Vxx+eta)
V = state(r0, [0.6]); eta = 0.8
C = V[np.ix_(idx([0, 1]), [4])]; vxx = V[4, 4]
gam = vxx / (vxx + eta)
lhs = condition(V, [0, 1], [2], "x", eta)[np.ix_(idx([0, 1]), idx([0, 1]))]
rhs = V[np.ix_(idx([0, 1]), idx([0, 1]))] - gam * (C @ C.T) / vxx
print(f"  identity (reported): damped Schur with gamma = Vxx/(Vxx+eta) = {gam:.4f}: max error {np.abs(lhs - rhs).max():.1e}")
het = [Delta(g, "het") for g in (0.03, 0.1, 0.3, 1, 3)]
print("  heterodyne Delta (diagnostic):   " + "  ".join(f"{v:+.4f}" for v in het))
print(f"  G4: {'HOLDS' if g4ok else 'SNAPS'}")


# ---------------------------------------------------------------- G5, G6 screening windows
def dprofile(N, g, r, nbar):
    ks = np.arange(1, N)
    return ks, np.array([delta_coll(g * g * k, g * g * (N - k), r, nbar) for k in ks])


def window_min(N, g, r, nbar, eps=0.05):
    if N < 2: return np.inf
    if nbar == 0:   # symmetric: minimum at the balanced split (checked in G5a)
        return min(delta_coll(g * g * k, g * g * (N - k), r) for k in {N // 2, (N + 1) // 2})
    # thermal: golden-section on continuous k, then nearby integers (unimodality checked in G6)
    lo, hi = 1.0, N - 1.0
    fn = lambda k: delta_coll(g * g * k, g * g * (N - k), r, nbar)
    for _ in range(80):
        m1, m2 = lo + (hi - lo) * 0.382, lo + (hi - lo) * 0.618
        if fn(m1) < fn(m2): hi = m2
        else: lo = m1
    kc = int(round((lo + hi) / 2))
    return min(fn(k) for k in range(max(1, kc - 2), min(N - 1, kc + 2) + 1))


def Nstar(g, r, nbar=0.0, eps=0.05):
    hi = 2
    while window_min(hi, g, r, nbar) > eps: hi *= 2
    lo = hi // 2
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if window_min(mid, g, r, nbar) <= eps: hi = mid
        else: lo = mid
    # local monotonicity check just below N*
    below = [window_min(n, g, r, nbar) > eps for n in range(max(2, hi - 15), hi)]
    return hi, all(below)


hr("G5 screening windows, pure Gaussian environment (eps = 0.05 bits)")
N1, okb1 = Nstar(0.1, r0); N2, okb2 = Nstar(0.05, r0)
ks, prof = dprofile(N1, 0.1, r0, 0.0)
sym = np.max(np.abs(prof - prof[::-1]))
am = ks[np.argmin(prof)]
d1 = np.diff(prof[: len(prof) // 2 + 1]); d2 = np.diff(prof[len(prof) // 2:])
unimodal = np.all(d1 <= 1e-12) and np.all(d2 >= -1e-12)
win = ks[prof <= 0.05]
print(f"  r = 0.5, g = 0.1: N* = {N1} (monotone below: {okb1})   window k = {win.min()}–{win.max()}   "
      f"symmetry error {sym:.1e}   argmin k = {am}   unimodal {unimodal}")
print(f"  delta at k = 1, N/4, N/2: {prof[0]:.3f}, {prof[N1 // 4 - 1]:.3f}, {prof[N1 // 2 - 1]:.4f} bits")
print(f"  N* g^2: g = 0.1 -> {N1 * 0.01:.2f}   g = 0.05 -> {N2 * 0.0025:.2f} (N* = {N2}, monotone below: {okb2})   "
      f"ratio {N2 * 0.0025 / (N1 * 0.01):.3f}")
Nr = {}
for r in (0.25, 0.5, 1.0):
    Nr[r], _ = Nstar(0.1, r)
print(f"  N* vs r (g = 0.1): " + "   ".join(f"r = {r}: {n} (cosh 2r = {np.cosh(2 * r):.2f})" for r, n in Nr.items()))
ra = abs(N2 * 0.0025 / (N1 * 0.01) - 1)
g5a = sym < 1e-10 and unimodal and am in (N1 // 2, (N1 + 1) // 2)
g5c = Nr[0.25] < Nr[0.5] < Nr[1.0]
print(f"  G5a {'HOLDS' if g5a else 'SNAPS'}   G5b {'HOLDS' if ra < 0.10 else ('KILLED' if ra > 0.25 else 'DRAGS')} "
      f"({ra:.1%})   G5c {'HOLDS' if g5c else 'SNAPS'}")

hr("G6 thermal environments (r = 0.5, g = 0.1)")
Nth = {}
for nb in (0.0, 0.5, 1.0, 2.0):
    Nth[nb], okm = Nstar(0.1, r0, nb)
    ks, prof = dprofile(Nth[nb], 0.1, r0, nb)
    win = ks[prof <= 0.05]
    dpr = np.diff(prof); uni = np.sum(np.diff(np.sign(dpr[np.abs(dpr) > 1e-13])) != 0) <= 1
    h = ((2 * nb + 1) + 1 / (2 * nb + 1)) / 2
    rat = Nth[nb] / Nth[0.0]
    Nth[(nb, "win")] = (win.min(), win.max(), Nth[nb] / 2, rat, h)
    print(f"  nbar = {nb}: N* = {Nth[nb]:5d} (monotone below: {okm}, profile unimodal: {uni})   window k = {win.min()}–{win.max()} "
          f"(N/2 = {Nth[nb] / 2:.1f})   N*/N*(0) = {rat:.3f}   h = {h:.3f}   2nbar+1 = {2 * nb + 1:.0f}")
g6a = Nth[0.0] < Nth[0.5] < Nth[1.0] < Nth[2.0]
g6a_kill = any(Nth[b] < Nth[a] for a, b in ((0.0, 0.5), (0.5, 1.0), (1.0, 2.0)))
g6b = all(Nth[(nb, "win")][0] > Nth[(nb, "win")][2] for nb in (0.5, 1.0, 2.0))
g6c = all(abs(Nth[(nb, "win")][3] / Nth[(nb, "win")][4] - 1) < 0.30 and
          abs(Nth[(nb, "win")][3] - Nth[(nb, "win")][4]) < abs(Nth[(nb, "win")][3] - (2 * nb + 1))
          for nb in (0.5, 1.0, 2.0))
print(f"  G6a {'HOLDS' if g6a else ('KILLED' if g6a_kill else 'DRAGS')}   G6b {'HOLDS' if g6b else 'SNAPS'}   "
      f"G6c {'HOLDS' if g6c else 'SNAPS'}")

# ---------------------------------------------------------------- G7 nested readout
hr("G7 nested pointer readout: where does reading one more mode raise T?")
gg = np.logspace(-2, np.log10(3), 60)
rise = np.zeros((20, 60), bool)
for N in range(1, 21):
    for j, g in enumerate(gg):
        V = state(r0, [g] * N)
        T = [T_read(V, list(range(2, 2 + k)), "x") for k in range(N + 1)]
        rise[N - 1, j] = np.any(np.diff(T) > 1e-10)
prefix = all(not np.any(~row[:-1] & row[1:]) for row in rise)     # no non-rise followed by a rise along g
bounds = [gg[int(row.sum())] if int(row.sum()) < len(gg) else np.inf for row in rise]
print(f"  cells with a rise: {rise.sum()} of {rise.size}   N with any rise: {int(rise.any(1).sum())} of 20")
print("  boundary g*(N) (first non-rising g), N = 1..20: " + ", ".join(f"{b:.3f}" for b in bounds))
g7 = rise[1:].any(1).all() and prefix
print(f"  rises form a low-coupling interval at every N: {prefix}   G7: {'HOLDS' if g7 else 'SNAPS'}")
