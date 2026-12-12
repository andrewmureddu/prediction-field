"""Batch P diagnostics, part 2, UNREGISTERED (rerun of D3 after a divide-by-zero; adds G_pair and c*)."""
import math, time
import ocore as o
R = 0.5; T = time.time()
print("=== D3: G_bell and G_pair vs y ===")
for nb in (1.0, 0.1):
    ys = (0.0025, 0.005, 0.01, 0.02, 0.05)
    for y in ys:
        gb = o.gain("bell", y, nb, R)["G"]; gp = o.gain("pair", y, nb, R)
        print(f"  n={nb} y={y}: G_bell={gb:.4e}  G_pair={gp['G']:.4e} (c*={gp['c']:.3g}, 1/sqrt(y)={1/math.sqrt(y):.3g})", flush=True)
print("=== D4: best pair c* at the y = 0.01 crossover ===")
gp = o.gain("pair", 0.01, 0.034731, R); print(f"  c* = {gp['c']:.4g}, x* = {gp['x']:.4g}, G_pair = {gp['G']:.5e}, G_bell = {o.gain('bell', 0.01, 0.034731, R)['G']:.5e}")
print(f"total {time.time()-T:.1f}s")
