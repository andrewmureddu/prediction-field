"""
PFQM records under photon loss (beam-splitter environment) — addendum B to gaussian_records.py.
Registered predictions: predictions_gauss_b.md (sha256 e6667fa8..., frozen 2026-10-11 08:48 UTC).
python3 loss_records.py   (needs gaussian_records.py alongside; about a minute)
"""
import io, contextlib
from itertools import combinations
import numpy as np
from scipy.optimize import minimize_scalar
with contextlib.redirect_stdout(io.StringIO()):          # shared machinery only, not the registered QND lines
    exec(open("gaussian_records.py").read().split("r0 = 0.5")[0])

r0, EPS = 0.5, 0.05


def bs(n, i, j, tau):
    M = np.eye(2 * n)
    tau = min(max(tau, 0.0), 1.0)                         # guard against 1 + 1e-16 from rounding
    a, b = np.sqrt(tau), np.sqrt(1 - tau)
    ii, jj = idx([i]), idx([j])
    M[np.ix_(ii, ii)] = a * np.eye(2); M[np.ix_(jj, jj)] = a * np.eye(2)
    M[np.ix_(ii, jj)] = b * np.eye(2); M[np.ix_(jj, ii)] = -b * np.eye(2)
    return M


def loss_state(r, taus, nbar=0.0, purify=False):
    V = state(r, [0.0] * len(taus), nbar, purify)          # g = 0: no QND record, just the initial modes
    n = V.shape[0] // 2
    for j, t in enumerate(taus):
        M = bs(n, 1, 2 + j, t)
        V = M @ V @ M.T
    return V


def loss_coll(eta, wF, wFb, r, nbar=0.0):
    """Q, S', F, Fbar with S keeping eta of its light, F getting wF, Fbar getting wFb (eta + wF + wFb = 1)."""
    V = state(r, [0.0, 0.0], nbar)
    t1 = 1 - wFb
    M = bs(4, 1, 3, t1); V = M @ V @ M.T
    t2 = eta / t1 if t1 > 0 else 1.0
    M = bs(4, 1, 2, t2); V = M @ V @ M.T
    return V


def shares(taus):
    w, keep = [], 1.0
    for t in taus:
        w.append(keep * (1 - t)); keep *= t
    return np.array(w), keep


def Ic(V):
    sqs = S(V, [0, 1])
    return max(S(V, [1]) - sqs, S(V, [0]) - sqs, 0.0)


def hr(t): print("\n" + "=" * 78 + f"\n{t}\n" + "=" * 78)


# ---------------------------------------------------------------- B0
hr("B0 collective reduction for sequential beam splitters (N = 6, random transmissivities)")
rng = np.random.default_rng(1)
taus = rng.uniform(0.5, 0.95, 6)
w, eta = shares(taus)
worst = 0.0
for nb in (0.0, 0.7):
    V6 = loss_state(r0, taus, nb)
    for k in range(1, 6):
        for F in combinations(range(6), k):
            Fb = [j for j in range(6) if j not in F]
            full = CMI(V6, [0], [1], [2 + j for j in F])
            coll = CMI(loss_coll(eta, w[list(F)].sum(), w[Fb].sum(), r0, nb), [0], [1], [2])
            worst = max(worst, abs(full - coll))
print(f"  eta = {eta:.4f}; 62 fragments x (vacuum, nbar = 0.7): worst difference {worst:.2e}   "
      f"B0 {'PASS' if worst < 1e-10 else 'FAIL'}")

# ---------------------------------------------------------------- B1
hr("B1 theorem check: delta(F) >= 2 max(I(Q>S), I(S>Q), 0) on every fragment")
viol, gaps, cases, tight = 0, [], 0, None
for model in ("QND", "loss"):
    for nb in (0.0, 0.7):
        for r in (0.25, 0.5, 1.0):
            for scale in (0.5, 1.0, 2.0):
                if model == "QND":
                    V = state(r, rng.uniform(0.1, 0.8, 6) * scale, nb)
                else:
                    V = loss_state(r, 1 - rng.uniform(0.02, 0.5, 6) * min(scale, 1.9) / 2, nb)
                b = 2 * Ic(V)
                for k in range(0, 7):
                    for F in combinations(range(6), k):
                        d = CMI(V, [0], [1], [2 + j for j in F])
                        cases += 1
                        if d < b - 1e-10: viol += 1
                        if b > 0:
                            gaps.append(d - b)
                            if tight is None or d - b < tight[0]: tight = (d - b, model, nb, r, scale, k, d, b)
print(f"  {cases} fragment evaluations (incl. empty and full), violations: {viol}   B1 {'HOLDS' if viol == 0 else 'KILLED'}")
print(f"  cases with a positive bound: {len(gaps)}   smallest gap {tight[0]:.4f} bits "
      f"({tight[1]}, nbar {tight[2]}, r {tight[3]}, scale {tight[4]}, |F| = {tight[5]}: delta {tight[6]:.4f} vs bound {tight[7]:.4f})")
print(f"  median gap {np.median(gaps):.3f} bits")

# ---------------------------------------------------------------- B2
hr("B2 can loss screen while S keeps at least half its light?")
def dsplit(eta, wF, r=r0, nb=0.0):
    return CMI(loss_coll(eta, wF, 1 - eta - wF, r, nb), [0], [1], [2])
def m_eta(eta, r=r0, nb=0.0):
    lost = 1 - eta
    if lost <= 0: return CMI(loss_coll(1.0, 0.0, 0.0, r, nb), [0], [1], [2]), 0.0
    grid = np.linspace(0, lost, 201)
    vals = [dsplit(eta, x, r, nb) for x in grid]
    i = int(np.argmin(vals))
    lo, hi = grid[max(i - 1, 0)], grid[min(i + 1, 200)]
    res = minimize_scalar(lambda x: dsplit(eta, x, r, nb), bounds=(lo, hi), method="bounded", options={"xatol": 1e-9})
    return min(vals[i], res.fun), (res.x if res.fun < vals[i] else grid[i]) / lost
etas = np.linspace(0.5, 1.0, 41)
ms = [m_eta(e) for e in etas]
mins = np.array([m for m, _ in ms])
print(f"  min over eta in [0.5, 1] of m(eta) = {mins.min():.4f} bits at eta = {etas[mins.argmin()]:.3f}   "
      f"(m(0.5) = {mins[0]:.4f}, minimizing share of lost light in F = {ms[0][1]:.3f})")
for e in (0.5, 0.6, 0.75, 0.9, 1.0):
    i = int(np.argmin(abs(etas - e)))
    print(f"    eta = {etas[i]:.3f}: m = {mins[i]:.4f}   at F-share {ms[i][1]:.3f}   I(Q:S') = {dsplit(etas[i], 0.0):.4f}   "
          f"2 Ic = {2 * Ic(loss_coll(etas[i], 0.0, 1 - etas[i], r0)):.4f}")
print(f"  B2 {'HOLDS' if mins.min() > EPS else 'KILLED'}")

# ---------------------------------------------------------------- B3
hr("B3 is loss screening record-free?  eta*_any vs eta*_empty")
coarse = np.linspace(0.0005, 0.5, 200)
m_c = np.array([m_eta(e)[0] for e in coarse])
i_c = np.array([dsplit(e, 0.0) for e in coarse])
def last_below(vals):
    ok = np.where(vals <= EPS)[0]
    return ok.max() if len(ok) else None
def refine(fn, a, b):
    for _ in range(60):
        mid = (a + b) / 2
        if fn(mid) <= EPS: a = mid
        else: b = mid
    return a
ia, ie = last_below(m_c), last_below(i_c)
mono_any = np.all(np.diff((m_c <= EPS).astype(int)) <= 0)
mono_emp = np.all(np.diff((i_c <= EPS).astype(int)) <= 0)
ea = refine(lambda e: m_eta(e)[0], coarse[ia], coarse[ia + 1])
ee = refine(lambda e: dsplit(e, 0.0), coarse[ie], coarse[ie + 1])
print(f"  eta*_any = {ea:.4f} (screened set is an interval from 0: {mono_any})   "
      f"eta*_empty = {ee:.4f} (interval: {mono_emp})   ratio {ea / ee:.3f}")
_, sh = m_eta(ea)
print(f"  at eta*_any the best split gives F a share {sh:.3f} of the lost light")
print(f"  B3 {'HOLDS' if 1 <= ea / ee <= 1.25 else ('SNAPS' if ea / ee > 1.25 else 'below 1 (impossible: check)')}")
# QND contrast at the G5 window (g = 0.1, N = 4990, balanced)
Vq = state(r0, [np.sqrt(0.01 * 2495), np.sqrt(0.01 * 2495)])
print(f"  contrast, QND at its window (g = 0.1, N = 4990, k = 2495): delta = {CMI(Vq, [0], [1], [2]):.4f}   "
      f"I(Q:S) with E traced = {I(Vq, [0], [1]):.4f}   2 Ic = {2 * Ic(Vq):.4f}")
for e in (0.05, 0.02):
    print(f"  loss at eta = {e}: I(Q:S') = {dsplit(e, 0):.4f}   m = {m_eta(e)[0]:.4f}")

# ---------------------------------------------------------------- B4
hr("B4 readout under loss (N = 1)")
def rot(V, phi, mode=2):
    R = np.eye(V.shape[0]); c, s = np.cos(phi), np.sin(phi)
    R[np.ix_(idx([mode]), idx([mode]))] = [[c, s], [-s, c]]
    return R @ V @ R.T
phis = np.linspace(0, np.pi, 37)
spread, attains = 0.0, False
for eL in (1e-4, 1e-3, 0.01, 0.1, 0.5):
    V = loss_state(r0, [1 - eL])
    base = I(V, [0], [1]); sqs = S(V, [0, 1])
    dphi = [T_read(rot(V, p), [2], "x") - base for p in phis]
    dh = T_read(V, [2], "het") - base
    spread = max(spread, max(dphi) - min(dphi))
    line = f"  eps_L = {eL:<6}: Delta_hom = {dphi[0]:+.4e}  Delta_het = {dh:+.4e}  S(QS) = {sqs:.4e}  " \
           f"chiQ(hom) = {chi(V, 0, [2], 'x'):.3e}"
    if eL in (1e-3, 1e-4):
        line += f"  Delta_hom/(eps log2 1/eps) = {dphi[0] / (eL * np.log2(1 / eL)):.4f} (sinh^2 r = {np.sinh(r0) ** 2:.4f})"
    if eL in (0.01, 0.1, 0.5):
        attains |= min(abs(max(dphi) - sqs), abs(dh - sqs)) < 1e-9
    print(line)
ra = {eL: (T_read(loss_state(r0, [1 - eL]), [2], "x") - I(loss_state(r0, [1 - eL]), [0], [1])) / (eL * np.log2(1 / eL))
      for eL in (1e-3, 1e-4)}
sh2 = np.sinh(r0) ** 2
dev = {k: abs(v / sh2 - 1) for k, v in ra.items()}
pos = all(T_read(loss_state(r0, [1 - e]), [2], k) - I(loss_state(r0, [1 - e]), [0], [1]) > 0
          for e in (1e-3, 1e-4) for k in ("x", "het"))
print(f"  (a) phase covariance: max spread over angle {spread:.1e}   {'HOLDS' if spread < 1e-10 else 'SNAPS'}")
print(f"  (b) positive: {pos}; deviations {dev[1e-3]:.1%} (1e-3), {dev[1e-4]:.1%} (1e-4)   "
      f"{'HOLDS' if pos and max(dev.values()) < 0.15 and dev[1e-4] < dev[1e-3] else ('KILLED' if not pos else 'SNAPS')}")
print(f"  (c) some readout attains S(QS): {attains}   {'KILLED' if attains else 'HOLDS'}")
