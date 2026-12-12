"""
Loose ends for §8 (not registered; explanatory checks on results already scored).
The N* values and eta* below are copied from mixed_records.py and loss_records.py output (and the audit), not recomputed.
1. Why dephasing and loss combine sub-additively: each collision shrinks S's x-signal by cos(g√λ), so later records are
   weaker and the total record strength a mixed environment can ever write is capped at exactly 1/λ.
2. The fragment family is exact at both ends of the λ continuum.
python3 loose_ends.py   (needs gaussian_records.py, loss_records.py, mixed_records.py; seconds)
"""
import io, contextlib
import numpy as np
with contextlib.redirect_stdout(io.StringIO()):
    exec(open("mixed_records.py").read().split("# ---------------------------------------------------------------- X0")[0])

g = G1
print("1. Per-collision map (order x_S, p_S, x_E, p_E) and the record capacity")
for lam in (0.01, 0.03, 0.1, 0.3, 1.0):
    M = gate(lam, g)
    amp, rec = M[0, 0], M[2, 0]
    print(f"  lambda {lam:<4}: x_S -> {amp:.6f} x_S + ... (cos(g sqrt lambda) = {np.cos(g * np.sqrt(lam)):.6f});  "
          f"x_E gains {rec:.6f} x_S (sin(g sqrt lambda)/sqrt lambda = {np.sin(g * np.sqrt(lam)) / np.sqrt(lam):.6f})")
print("  So collision j writes a record of strength rec^2 * amp^(2(j-1)), and the total over all collisions is")
print("  rec^2 / (1 - amp^2) = 1/lambda exactly.  Total record strength written by the first N* collisions:")
measured = {0: 555, 0.01: 534, 0.02: 487, 0.03: 438, 0.05: 358, 0.07: 303, 0.1: 246, 0.15: 189, 0.2: 154, 0.3: 114,
            0.5: 74, 1: 39}
for lam, N in measured.items():
    M = gate(lam, g); amp, rec = M[0, 0], M[2, 0]
    total = rec ** 2 * N if lam == 0 else rec ** 2 * (1 - amp ** (2 * N)) / (1 - amp ** 2)
    cap = np.inf if lam == 0 else rec ** 2 / (1 - amp ** 2)
    harm = 1 / (1 / 49.95 + lam / 3.51)
    print(f"  lambda {lam:<5}: N* g^2 = {N * g * g:6.2f}  vs harmonic {harm:6.2f} ({N * g * g / harm - 1:+.1%})   "
          f"record written by N* = {total:6.2f}   capacity = {cap:7.2f}   written/capacity = "
          f"{(total / cap if np.isfinite(cap) else 0):.2f}")
print("  The excess over the harmonic heuristic is largest (+12.6-12.7%) at lambda = 0.02-0.03, where the capacity")
print("  (about 50 and 33) is comparable to the pure-record requirement N* g^2 = 49.95.")
print("  Note the heuristic does not even reproduce its own lambda = 1 endpoint (3.28 vs the exact 3.51), so the")
print("  7-13% figure measures the heuristic's shortcoming as much as any interaction.")

print("\n2. Fragment family exact at the endpoints")
print(f"  lambda = 0: collective QND threshold N* g^2 = 49.90 (G5), family gives {555 * g * g:.2f} at g = 0.3 (N* = 555;"
      f" 49.90/0.09 = {49.90 / 0.09:.1f}, so 555 is the exact integer threshold)")
eta_star = 0.03004
print(f"  lambda = 1: loss threshold eta* = {eta_star} (B3, audited); cos^2(0.3)^N <= eta* first at N = "
      f"{int(np.ceil(np.log(eta_star) / np.log(np.cos(g) ** 2)))}; family gives 39")
