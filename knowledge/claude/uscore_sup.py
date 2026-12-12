"""Batch U, scoring repair for G_mix (written after uscore.py u3/u4/u5 ran; criteria unchanged).
uscore.gain_mix bisects in eta with warm-started searches and so assumes min delta_mix(eta) - eps changes sign
once. In u5 the final full search at its eta* found delta = 0.0458 < eps, so that bisection is invalid there.
This script computes the registered quantity, eta* = sup{eta : min_x,seed delta <= eps}, by a scan of full
multistart searches on an eta grid above the bisection's value, then bisects (full searches) at the top crossing.
Usage: python3 uscore_sup.py <u3|u4|u5> <eta_hi> <n_grid>
"""
import sys, math, time
import numpy as np
import ocore as o, qcore as q, ucore as U

pr = lambda *a: print(*a, flush=True)
name = sys.argv[1]; eta_hi = float(sys.argv[2]); ng = int(sys.argv[3]); r = 0.5
T0 = time.time()
pr(f"=== uscore_sup {name} start {time.strftime('%H:%M:%S', time.gmtime())} UTC ===")
nb, y = {"u3": (1.0, 0.005), "u4": (0.06, 0.001), "u5": (1.0, 1.0)}[name]
a = np.load(f"u_gopt_{name}.npy"); z0 = list(a[:-2]); es0 = a[-2]
e0 = o.eta_empty(nb, r)
if name == "u3":
    Gref = q.gain_hom(y, nb, r)["G"]; th = q.gain_hom(y, nb, r)["th"]
    base = U.start_targets(x0=1.0, hom_t=(th,), tms_phi=(math.atanh(-1 / math.tan(th)),))
elif name == "u4":
    gp = o.gain("pair", y, nb, r); gh = q.gain_hom(y, nb, r); Gref = max(gp["G"], gh["G"]); th = gh["th"]
    base = U.start_targets(x0=1.0, hom_t=(th,), tms_phi=(math.atanh(-1 / math.tan(th)),))
else:
    gb = o.gain("bell", y, nb, r); Gref = gb["G"]
    base = U.start_targets(x0=gb["x"])
rand = U.random_starts(10, seed=77)
best_z = [z0]


def full(e):
    v, z = U.m_mix(e, y, nb, r, best_z[-1:] + [z0] + base + rand)
    best_z.append(list(z))
    return v, z


pr(f"{name}: bisection value eta* = {es0:.12f} (G = {es0 / e0 - 1:.6e}); reference G = {Gref:.6e}; eta*_empty = {e0:.12f}")
grid = [es0 + (eta_hi - es0) * i / ng for i in range(ng + 1)]
vals = []
for e in grid:
    v, z = full(e)
    d = U.describe(z)
    vals.append(v)
    pr(f"   eta = {e:.8f}  min delta_mix = {v:.10f}  ({'<=' if v <= o.EPS else '> '} eps)  x = {d['x']:.4f} omega = ({d['omega'][0]:.4f}, {d['omega'][1]:.4f}) s_max = {d['s_max']:.3f}")
below = [i for i, v in enumerate(vals) if v <= o.EPS]
if not below:
    pr(f"{name}: no grid point at or below eps (the bisection's own eta* is not confirmed by a full search)")
else:
    i = below[-1]
    if i == len(grid) - 1:
        pr(f"{name}: still <= eps at eta_hi = {eta_hi}; extend the scan")
    else:
        lo, hi = grid[i], grid[i + 1]
        for _ in range(26):
            m = (lo + hi) / 2
            v, z = full(m)
            if v <= o.EPS: lo = m
            else: hi = m
            if hi - lo < 1e-7 * e0: break
        G = lo / e0 - 1
        v, z = full(lo); d = U.describe(z)
        ratio = G / Gref
        if name == "u4":
            verdict = "HOLD" if 1.0 <= ratio <= 1.03 else ("SNAP" if ratio <= 1.10 else "KILL")
        else:
            verdict = "HOLD" if 1.0 <= ratio <= 1.01 else ("SNAP" if ratio <= 1.05 else "KILL")
        pr(f"{name.upper()} (sup scan) eta*_mix = {lo:.10f}  G_mix = {G:.6e}  G_mix/G_ref = {ratio:.6f}  -> {verdict}")
        pr(f"{name.upper()}   at eta*: min delta = {v:.10f}  x = {d['x']:.5f}  omega = ({d['omega'][0]:.6f}, {d['omega'][1]:.6f})  s_max = {d['s_max']:.3f}")
        pr(f"{name.upper()}   z* = {[round(float(c), 6) for c in z]}")
        np.save(f"u_sup_{name}.npy", np.array(list(z) + [lo, G]))
pr(f"=== uscore_sup {name} done in {time.time() - T0:.1f} s ===")
