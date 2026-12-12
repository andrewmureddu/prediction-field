"""
Addendum F, part 2: thermal loss. Lines T1–T4 of predictions_gauss_f.md (sha256 e91de22b..., frozen 2026-11-11 05:19 UTC).
python3 thermal_loss.py   (needs gauss_core.py; about a minute)
"""
import numpy as np
from itertools import combinations
from scipy.optimize import minimize_scalar
from gauss_core import *

r0, EPS = 0.5, 0.05
NB = [0.0, 0.5, 1.0, 2.0]


def dsplit(eta, wF, nb):
    return CMI(loss_coll(eta, wF, 1 - eta - wF, r0, nb), [0], [1], [2])


def m_eta(eta, nb):
    """Smallest defect over every division of the lost light, and the minimising share of it held by F."""
    lost = 1 - eta
    grid = np.linspace(0, lost, 201)
    vals = [dsplit(eta, x, nb) for x in grid]
    i = int(np.argmin(vals))
    lo, hi = grid[max(i - 1, 0)], grid[min(i + 1, 200)]
    res = minimize_scalar(lambda x: dsplit(eta, x, nb), bounds=(lo, hi), method="bounded", options={"xatol": 1e-10})
    return (res.fun, res.x / lost) if res.fun < vals[i] else (vals[i], grid[i] / lost)


def threshold(fn):
    coarse = np.linspace(0.001, 0.999, 250)
    ok = np.array([fn(e) <= EPS for e in coarse])
    interval = bool(np.all(np.diff(ok.astype(int)) <= 0))
    i = np.where(ok)[0].max()
    a, b = coarse[i], coarse[i + 1]
    for _ in range(50):
        mid = (a + b) / 2
        if fn(mid) <= EPS: a = mid
        else: b = mid
    return a, interval


# ---------------------------------------------------------------- T0 check
hr("T0 check: three-mode reduction against a full six-mode thermal loss environment")
rng = np.random.default_rng(1)
taus = rng.uniform(0.5, 0.95, 6)
w, keep = [], 1.0
for t in taus:
    w.append(keep * (1 - t)); keep *= t
w = np.array(w); worst = 0.0
for nb in (0.5, 2.0):
    V6 = loss_state(r0, taus, nb)
    for k in range(1, 6):
        for F in combinations(range(6), k):
            Fb = [j for j in range(6) if j not in F]
            worst = max(worst, abs(CMI(V6, [0], [1], [2 + j for j in F])
                                   - CMI(loss_coll(keep, w[list(F)].sum(), w[Fb].sum(), r0, nb), [0], [1], [2])))
print(f"  62 fragments x nbar in (0.5, 2): worst difference {worst:.1e} bits   T0 {'PASS' if worst < 1e-10 else 'FAIL'}")

# ---------------------------------------------------------------- thresholds
hr("Thresholds (r = 0.5, eps = 0.05 bits)")
pred_empty = {0.5: 0.066, 1.0: 0.097, 2.0: 0.152}
res = {}
for nb in NB:
    ee, int_e = threshold(lambda e: dsplit(e, 0.0, nb))
    ea, int_a = threshold(lambda e: m_eta(e, nb)[0])
    m_star, share = m_eta(ea, nb)
    m_half, share_half = m_eta(0.5, nb)
    eb = nb / (1 + nb)
    m_eb = m_eta(eb, nb)[0] if nb > 0 else np.nan
    res[nb] = dict(ee=ee, ea=ea, share=share, m_half=m_half, eb=eb, m_eb=m_eb)
    print(f"  nbar = {nb}: eta*_empty = {ee:.4f}   eta*_any = {ea:.4f}   ratio {ea / ee:.3f}   "
          f"best F share of lost light at eta*_any = {share:.3f}   (screened sets are intervals from 0: {int_e and int_a})")
    print(f"             m(0.5) = {m_half:.4f} bits (best share {share_half:.3f})   "
          + (f"entanglement-breaking below eta = {eb:.3f}, where m = {m_eb:.4f} bits   " if nb > 0 else "")
          + f"I(Q:S') at eta*_any with nothing held = {dsplit(ea, 0.0, nb):.4f}")

# ---------------------------------------------------------------- scoring
hr("Scoring")
ees = [res[nb]["ee"] for nb in NB]; eas = [res[nb]["ea"] for nb in NB]
dev = {nb: res[nb]["ee"] / pred_empty[nb] - 1 for nb in pred_empty}
mono_e = all(b > a for a, b in zip(ees, ees[1:]))
print("  T1 eta*_empty vs first-order estimate: " + ", ".join(f"nbar {nb}: {res[nb]['ee']:.4f} vs {p} ({dev[nb]:+.1%})"
      for nb, p in pred_empty.items()) + f"   monotone {mono_e}   "
      f"{'KILLED' if not mono_e else ('HOLDS' if max(abs(d) for d in dev.values()) < 0.10 else 'SNAPS')}")
mono_a = all(b > a for a, b in zip(eas, eas[1:]))
print(f"  T2 eta*_any over nbar = 0, 0.5, 1, 2: {', '.join(f'{e:.4f}' for e in eas)}   {'HOLDS' if mono_a else 'KILLED'}")
ratios = [res[nb]["ea"] / res[nb]["ee"] for nb in NB[1:]]
shares = [res[nb]["share"] for nb in NB]
tilt = all(s > 0.5 for s in shares[1:]) and all(b > a for a, b in zip(shares, shares[1:]))
t3 = "KILLED" if min(ratios) < 1.1 else ("HOLDS" if all(1.3 <= x <= 2.2 for x in ratios) and tilt else "SNAPS")
print(f"  T3 ratios at nbar = 0.5, 1, 2: {', '.join(f'{x:.3f}' for x in ratios)} (vacuum {eas[0] / ees[0]:.3f});  "
      f"best shares over nbar = 0, 0.5, 1, 2: {', '.join(f'{s:.3f}' for s in shares)}  tilt {tilt}   {t3}")
t4a = all(res[nb]["ea"] < res[nb]["eb"] for nb in NB[1:])
t4b = all(res[nb]["m_half"] > EPS for nb in NB)
print(f"  T4 eta*_any below the entanglement-breaking point at every nbar: {t4a};  no screening at eta = 0.5 for nbar <= 2: {t4b}   "
      f"{'HOLDS' if t4a and t4b else 'SNAPS'}")
