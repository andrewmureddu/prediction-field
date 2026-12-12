"""Addendum D diagnostic (found after D1-D3 were scored): G*delta_bal(G,r) -> log2(e) * sinh^2(2r)/cosh(2r)?"""
import io, contextlib
import numpy as np
with contextlib.redirect_stdout(io.StringIO()):
    exec(open("gaussian_records.py").read().split("r0 = 0.5")[0])
print("ratio  G*delta_bal / [log2(e) s^2/c]   (s = sinh 2r, c = cosh 2r)")
for r in (0.05, 0.125, 0.25, 0.5, 1.0, 1.5, 2.0, 2.5):
    c, s = np.cosh(2 * r), np.sinh(2 * r)
    A = np.log2(np.e) * s * s / c
    row = [G * delta_coll(G, G, r) / A for G in (1e2, 1e3, 1e4, 1e5)]
    corr = [(1 - x) * G for x, G in zip(row, (1e2, 1e3, 1e4, 1e5))]
    print(f"  r = {r:<5}: " + "  ".join(f"{x:.6f}" for x in row) + "   (1-ratio)*G: " + "  ".join(f"{v:7.3f}" for v in corr))
print("\nUnbalanced check: delta(GF, GFb) vs log2(e)*(s^2/c)*(1/(2GF) + 1/(2GFb)) at large strengths")
for r in (0.5, 1.0):
    c, s = np.cosh(2 * r), np.sinh(2 * r)
    for GF, GFb in ((1e4, 1e5), (3e4, 3e3), (1e5, 2e5)):
        pred = np.log2(np.e) * s * s / c * (0.5 / GF + 0.5 / GFb)
        print(f"  r = {r}: GF = {GF:.0e}, GFb = {GFb:.0e}: delta/pred = {delta_coll(GF, GFb, r) / pred:.5f}")
