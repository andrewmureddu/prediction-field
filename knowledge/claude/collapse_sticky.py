"""
Part XIV, E4: does darkness need recombination?  Self-training sweeps with and without a recombination onset.
Registered predictions: predictions_xiv.md (sha256 d0e7887c...).   python3 collapse_sticky.py  (a few minutes)
"""
import numpy as np

KTOK, C, NSAMP, GENS = 50, 0.01, 20000, 300
w0 = 1.0 / np.arange(1, KTOK + 1); w0 /= w0.sum()
LAMS_DOWN = np.round(np.arange(0.30, -1e-9, -0.01), 2)
LAMS_UP = LAMS_DOWN[::-1]

def G(p, kind):
    if kind == "PLAIN":
        g = p ** (4 / 3)
    elif kind == "RECOMB-A":
        g = p * p * p / (p * p + C * C)
    elif kind == "RECOMB-B":
        g = p ** (4 / 3) * p * p / (p * p + C * C)
    s = g.sum()
    return g / s if s > 0 else g

def H(p):
    q = p[p > 0]
    return float(-(q * np.log(q)).sum())

def sweep(kind, rng=None):
    p = w0.copy()
    out = {"down": [], "up": []}
    for leg, lams in (("down", LAMS_DOWN), ("up", LAMS_UP)):
        for lam in lams:
            for _ in range(GENS):
                m = lam * w0 + (1 - lam) * G(p, kind)
                m /= m.sum()
                p = m if rng is None else rng.multinomial(NSAMP, m) / NSAMP
            out[leg].append(H(p))
    d = np.array(out["down"]); u = np.array(out["up"])[::-1]      # both indexed by LAMS_DOWN
    gap = float(np.max(np.abs(d - u)))
    allH = np.concatenate([d, u]); Hmid = 0.5 * (allH.min() + allH.max())
    below = [lam for lam, h in zip(LAMS_DOWN, d) if h <= Hmid]
    lam_down = max(below) if below else np.nan
    above = [lam for lam, h in zip(LAMS_UP, out["up"]) if h >= Hmid]
    lam_up = min(above) if above else np.nan
    return gap, lam_down, lam_up, d, u

print(f"H(w0) = {H(w0):.4f} nats;  tokens with w0 < c: {(w0 < C).sum()}")
print("=" * 78)
print("Deterministic sweeps")
print("=" * 78)
det = {}
for kind in ("PLAIN", "RECOMB-A", "RECOMB-B"):
    gap, ld, lu, d, u = sweep(kind)
    det[kind] = gap
    print(f"  {kind:9}: gap = {gap:.5f}  lam_down = {ld}  lam_up = {lu}  sep = {lu - ld:+.2f}  "
          f"H range [{min(d.min(), u.min()):.3f}, {max(d.max(), u.max()):.3f}]")
    print("     lam : " + " ".join(f"{l:5.2f}" for l in LAMS_DOWN[::3]))
    print("     down: " + " ".join(f"{h:5.2f}" for h in d[::3]))
    print("     up  : " + " ".join(f"{h:5.2f}" for h in u[::3]))

print("\n" + "=" * 78)
print(f"Sampled sweeps (N = {NSAMP} per generation), 4 seeds")
print("=" * 78)
for kind in ("PLAIN", "RECOMB-A", "RECOMB-B"):
    gaps, seps = [], []
    for seed in range(4):
        gap, ld, lu, _, _ = sweep(kind, np.random.default_rng(1400 + seed))
        gaps.append(gap); seps.append(lu - ld)
    print(f"  {kind:9}: gap per seed {np.round(gaps, 4)}  mean {np.mean(gaps):.4f}  sep {np.round(seps, 2)}")
