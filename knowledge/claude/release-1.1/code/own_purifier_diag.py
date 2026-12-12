"""
Addendum I diagnostics (NOT registered; written after lines I1–I4 were scored).
E1. eta*_any(y) / eta*_empty against y, both orders, with best light shares.
E2. I4's equality: size of the order difference at y = 1 (min over x), and at y < 1.
E3. Where the gain starts: slope of m(eta*_empty, y) at y -> 0, and the light share that achieves it.
E4. Synergy at eta = 0.03, nbar = 0.5, x = 0.5: J of light only, purifier share only, both.
python3 own_purifier_diag.py   (needs gauss_core.py and own_purifier.py's functions)
"""
import io, contextlib
import numpy as np
with contextlib.redirect_stdout(io.StringIO()):
    exec(open("own_purifier.py").read().split("rng = np.random.default_rng(11)")[0])

EE = {nb: eta_empty(nb) for nb in (0.5, 1.0, 2.0)}

hr("E1 eta*_any(y)/eta*_empty (best light share), r = 0.5")
YL = (0.0, 0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 0.9, 1.0)
print("   nbar  order   " + "  ".join(f"y={y:<4}        " for y in YL))
import sys
NBS_E1 = [] if (len(sys.argv) > 1 and sys.argv[1] == "none") else ([float(a) for a in sys.argv[1].split(",")] if len(sys.argv) > 1 else [0.5, 1.0, 2.0])
RUN_REST = len(sys.argv) < 3 or sys.argv[2] == "rest"
for nb in NBS_E1:
    for order in ("last", "first"):
        row = []
        for y in YL:
            a, s, iv = eta_any(y, nb, order)
            row.append(f"{a / EE[nb]:.3f} ({s:.3f}){'' if iv else '*'}")
        print(f"  {nb:4}  {order:5}   " + "  ".join(row))
print("  (* = screened set not an interval from the left edge of the grid)")

if not RUN_REST: raise SystemExit
hr("E2 order difference of m(eta, y) at eta = eta*_empty")
for nb in (0.5, 1.0, 2.0):
    line = f"  nbar {nb}:"
    for y in (0.1, 0.5, 0.9, 1.0):
        ml, mf = m(EE[nb], y, nb, "last")[0], m(EE[nb], y, nb, "first")[0]
        line += f"   y={y}: last {ml:.5f}, first {mf:.5f}, diff {mf - ml:+.1e}"
    print(line)
x, eta, nb = 0.3, 0.1, 1.0
print(f"  pointwise at y = 1 (eta {eta}, nbar {nb}): delta_last(x={x}) {delta(eta, x, 1.0, nb):.6f}, "
      f"delta_first(x={1 - x}) {delta(eta, 1 - x, 1.0, nb, order='first'):.6f}")

hr("E3 onset in y at eta = eta*_empty: m(y) and best share for small y")
for nb in (0.5, 1.0, 2.0):
    line = f"  nbar {nb}:"
    for y in (1e-4, 1e-3, 1e-2, 0.03):
        mv, s = m(EE[nb], y, nb)
        line += f"  y={y:g}: (0.05 - m)/y = {(EPS - mv) / y:.4f}, share {s:.4f};"
    print(line)

hr("E4 synergy, eta = 0.03, nbar = 0.5, x = 0.5: J = defect - I0")
i0 = I0(0.03, 0.5)
for y in (0.1, 0.5, 1.0):
    jl = delta(0.03, 0.5, 0.0, 0.5) - i0; jr = deltaR(0.03, 0.5, y, 0.5) - i0; jb = delta(0.03, 0.5, y, 0.5) - i0
    print(f"  y = {y}: light only {jl:+.4f}, purifier share only {jr:+.4f}, both {jb:+.4f}, both - (sum) {jb - jl - jr:+.4f}")
