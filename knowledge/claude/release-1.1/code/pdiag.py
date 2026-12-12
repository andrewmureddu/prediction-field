"""Batch P diagnostics, UNREGISTERED (written after P1-P5 were scored)."""
import math, time
import ocore as o
from pscore_lib import Gcl, Gq, nx, R
T = time.time()
print("=== D1: y = 0, all readouts ===")
for nb in (0.01, 0.02, 0.03, 0.04, 0.05, 0.07, 0.08):
    gp = o.gain("pair", 0.0, nb, R); gh = o.gain("het", 0.0, nb, R)["G"]; gq = Gq(0.0, nb)
    print(f"  n={nb}: G_pair={gp['G']:.5e} (c*={gp['c']:.3g}, x*={gp['x']:.3g})  G_het={gh:.5e}  G_q={gq:.5e}", flush=True)
print("=== D2: crossovers at smaller y ===")
prev = 0.02
for y in (0.005, 0.002, 0.001):
    t = time.time(); v = nx(y, prev, 0.0863)
    print(f"  y={y}: n_x = {v:.5g}  gap to n_q0 = {0.086268 - v:.4g}  ({time.time()-t:.0f}s)", flush=True); prev = v
print("=== D3: local exponent of G_bell in y ===")
for nb in (1.0, 0.1):
    ys = (0.0025, 0.005, 0.01, 0.02, 0.05); G = [o.gain("bell", y, nb, R)["G"] for y in ys]
    print(f"  n={nb}: " + "  ".join(f"G({y})={g:.4e}" for y, g in zip(ys, G)))
    print("     exponents: " + "  ".join(f"{math.log(G[i+1]/G[i])/math.log(ys[i+1]/ys[i]):.3f}" for i in range(len(ys)-1)), flush=True)
print("=== D4: best pair c* at the y = 0.01 crossover ===")
gp = o.gain("pair", 0.01, 0.034731, R); print(f"  c* = {gp['c']:.4g}, x* = {gp['x']:.4g}, G_pair = {gp['G']:.5e}, G_bell = {o.gain('bell', 0.01, 0.034731, R)['G']:.5e}")
print(f"total {time.time()-T:.1f}s")
