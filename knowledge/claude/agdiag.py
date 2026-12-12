"""Batch AG diagnostics (UNREGISTERED; written after AG1-AG5 were scored)."""
import math, time, agcore as A
t = time.time()
print("D1: large-r saturation of rho_inf and x*")
for eps in (0.05, 0.01, 0.2):
    row = []
    for r in (4.0, 6.0, 7.0, 8.0):
        v = A.rho_inf(r, eps); row.append(f"r={r}: {v:.7f} (x*={A.min_x(r, v)[1]:.5f})")
    print(f"   eps={eps}: " + "  ".join(row), flush=True)
print("D2: r* across eps")
for eps in (0.01, 0.02, 0.05, 0.1, 0.2):
    f = lambda r: A.rho_inf(r, eps) - 1
    lo, hi = 0.02, 2.0
    if f(lo) > 0 or f(hi) < 0: print(f"   eps={eps}: no bracket"); continue
    while hi - lo > 1e-8:
        m = 0.5*(lo+hi)
        if f(m) < 0: lo = m
        else: hi = m
    r = 0.5*(lo+hi); print(f"   eps={eps}: r* = {r:.8f}  sinh^2 r* = {math.sinh(r)**2:.8f}  eps/sinh^2 = {eps/math.sinh(r)**2:.5f}", flush=True)
print(f"done in {time.time()-t:.1f} s")
