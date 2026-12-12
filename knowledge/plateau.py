"""Addendum D: the balanced QND defect at large record strength, and where the 200 r^2 plateau breaks.
Registered: predictions_gauss_d.md (sha256 12f0e66d..., 2026-10-11 11:17 UTC).  python3 plateau.py"""
import io, contextlib
import numpy as np
with contextlib.redirect_stdout(io.StringIO()):
    exec(open("gaussian_records.py").read().split("r0 = 0.5")[0])

RS = [0.125, 0.25, 0.5, 1.0, 1.5, 2.0]
Gs = [1e2, 1e3, 1e4, 1e5, 1e6]
print("D1-D3  G * delta_bal(G, r)  (bits)")
A = {}
for r in RS:
    vals = [G * delta_coll(G, G, r) for G in Gs]
    A[r] = vals[-1]
    ch = abs(vals[-1] / vals[-2] - 1)
    print(f"  r = {r:<5}: " + "  ".join(f"{v:9.5f}" for v in vals) + f"   change 1e5->1e6 {ch:.2e}   A/r^2 = {vals[-1] / r ** 2:.4f}")
conv = {r: abs(1e6 * delta_coll(1e6, 1e6, r) / (1e5 * delta_coll(1e5, 1e5, r)) - 1) for r in RS}
K = np.array([A[r] / r ** 2 for r in RS])
print(f"  D1 convergence: max change {max(conv.values()):.2e}   {'HOLDS' if max(conv.values()) < 0.01 else 'SNAPS'}")
spread = K.max() / K.min() - 1
print(f"  D2 A(r)/r^2 spread {spread:.2%}   {'HOLDS' if spread <= 0.02 else ('KILLED' if spread > 0.10 else 'DRAGS')}")
Km = K.mean()
print(f"  D3 K = {Km:.4f} bits (mean)   vs 5.0: {Km / 5 - 1:+.2%}   {'HOLDS' if abs(Km / 5 - 1) < 0.05 else 'SNAPS'}")
print(f"     candidates: 4/ln2 = {4 / np.log(2):.4f}   2/ln2 = {2 / np.log(2):.4f}   log2(e)*... K*ln2 = {Km * np.log(2):.4f}")


def Gstar(r, eps=0.05):
    lo, hi = 1e-4, 1e7
    for _ in range(200):
        mid = np.sqrt(lo * hi)
        if delta_coll(mid, mid, r) <= eps: hi = mid
        else: lo = mid
    return hi


print("\nD4 plateau rule: within 5% of 200 r^2 iff G*/cosh^2(2r) >= 4  (new r only)")
ok = True
for r in (0.375, 0.75, 1.25, 1.75):
    Gs_ = Gstar(r); ratio = 2 * Gs_ / r ** 2; x = Gs_ / np.cosh(2 * r) ** 2
    within = abs(ratio / 200 - 1) <= 0.05
    pred = x >= 4
    ok &= within == pred
    print(f"  r = {r:<5}: N*g^2 = {2 * Gs_:9.2f}   /r^2 = {ratio:7.2f} ({ratio / 200 - 1:+.1%})   G*/cosh^2 = {x:6.2f}   "
          f"rule says {'within' if pred else 'outside'}, actual {'within' if within else 'outside'}")
print(f"  D4 {'HOLDS' if ok else 'SNAPS'}")
print("\nDiagnostic: same table for the six known r, plus 2K/0.05 as the asymptotic plateau value")
for r in RS:
    Gs_ = Gstar(r)
    print(f"  r = {r:<5}: N*g^2/r^2 = {2 * Gs_ / r ** 2:7.2f}   G*/cosh^2 = {Gs_ / np.cosh(2 * r) ** 2:6.2f}   "
          f"G* * delta-law predicts {2 * A[r] / 0.05 / r ** 2:7.2f}")
