"""
Addendum F, part 3: is §8's fragment family good enough? Lines H1–H2 of predictions_gauss_f.md
(sha256 e91de22b..., frozen 2026-11-11 05:19 UTC). Exhaustive search over every fragment at small N.
python3 exhaustive_fragments.py   (needs gauss_core.py; about ten seconds)
"""
import numpy as np
from gauss_core import *

r0 = 0.5
LAMS = [0, 0.01, 0.02, 0.03, 0.05, 0.07, 0.1, 0.15, 0.2, 0.3, 0.5, 1]


def family(N):                         # exactly the family of mixed_records.py
    fam = {"odd": list(range(2, 2 + N, 2)), "even": list(range(3, 2 + N, 2))}
    for frac in np.linspace(0.04, 0.96, 25):
        k = int(round(frac * N))
        if 1 <= k <= N - 1: fam[f"first {k}"] = list(range(2, 2 + k))
    return fam


def run(g, N):
    gaps = {}
    for lam in LAMS:
        V = mixed_state(r0, N, lam, g)
        fam = {name: CMI(V, [0], [1], F) for name, F in family(N).items()}
        fname = min(fam, key=fam.get)
        best, bestF = np.inf, None
        for mask in range(1, 2 ** (N - 1)):          # duality: F and its complement tie, so fix mode N out of F
            F = [2 + j for j in range(N) if mask >> j & 1]
            d = CMI(V, [0], [1], F)
            if d < best: best, bestF = d, F
        gap = fam[fname] / best - 1
        gaps[lam] = gap
        print(f"  lambda {lam:<5}: family min {fam[fname]:.6f} ({fname:<8})   exhaustive min {best:.6f} "
              f"(collisions {[m - 1 for m in bestF]})   gap {gap:+.3%}")
    return gaps


hr("H1 fine collisions: g = 0.3, N = 12 (4,094 fragments per lambda)")
g1 = run(0.3, 12)
w1 = max(g1.values())
print(f"  largest gap {w1:.3%}   H1: {'HOLDS' if w1 < 0.01 else ('KILLED' if w1 > 0.05 else 'DRAGS')}")

hr("H2 coarse collisions: g = 0.7, N = 10 (1,022 fragments per lambda)")
g2 = run(0.7, 10)
w2 = max(g2.values())
print(f"  largest gap {w2:.3%}; gap at lambda = 1: {g2[1]:.3%}   H2: {'HOLDS' if w2 <= 0.10 and g2[1] > 0.01 else 'SNAPS'}")
