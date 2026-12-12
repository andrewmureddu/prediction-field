"""Batch AF diagnostics (UNREGISTERED; written after AF1-AF5 were scored)."""
import math, time, ocore as o
def rho(n, r): return (1 - o.gain("q", 1.0, n, r)["es"]) * (n + 1)
t = time.time()
print("D1: rho(1000; r) and rho(3000; r) across r")
for r in (0.1, 0.2, 0.2467, 0.3, 0.35, 0.4, 0.5, 0.75, 1.0, 1.5, 2.0):
    print(f"   r = {r}: rho(1000) = {rho(1000.0, r):.6f}  rho(3000) = {rho(3000.0, r):.6f}", flush=True)
print("D2: rho(nb) near r_* (two crossings?)")
for r in (0.2460, 0.2467, 0.2475, 0.26, 0.28):
    row = [(n, rho(n, r)) for n in (0.3, 1, 3, 10, 30, 100, 1000)]
    print(f"   r = {r}: " + "  ".join(f"{n}:{v:.5f}" for n, v in row), flush=True)
print("D3: nb_0(r) just above r_* (first crossing, ln-bisection)")
for r in (0.26, 0.27, 0.28, 0.35, 0.4):
    lo, hi = math.log(0.005), math.log(1000.0)
    if rho(math.exp(hi), r) < 1 or rho(math.exp(lo), r) > 1: print(f"   r = {r}: no bracket"); continue
    while hi - lo > 1e-6:
        m = 0.5 * (lo + hi)
        if rho(math.exp(m), r) < 1: lo = m
        else: hi = m
    print(f"   r = {r}: nb_0 = {math.exp(0.5*(lo+hi)):.6f}", flush=True)
print(f"done in {time.time()-t:.1f} s")
