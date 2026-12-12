"""Batch P scoring: the vacuum sliver's edges as y -> 0 (I model, r = 0.5).
Predictions: claude/predictions_gauss_p.md (sha256 c3918494a41eb3fe..., frozen 2026-11-24 03:50:22 UTC).
Uses ocore.py (batch O) unchanged."""
import math, time
import ocore as o

T = time.time()
R = 0.5


def Gcl(y, nb):
    return max(o.gain("pair", y, nb, R)["G"], o.gain("het", y, nb, R)["G"])


def Gq(y, nb):
    return o.gain("q", y, nb, R)["G"]


def Fdiff(y, nb):
    return Gcl(y, nb) - Gq(y, nb)


def nx(y, lo, hi):
    F = lambda l: Fdiff(y, math.exp(l))
    return math.exp(o.bisect(F, math.log(lo), math.log(hi), 1e-4))


def qsign(nb, y=0.0):
    e0 = o.eta_empty(nb, R)
    return o.m_kind("q", e0 * (1 + 1e-6), y, nb, R)[0] - o.EPS


def hsign(nb):
    e0 = o.eta_empty(nb, R)
    return o.m_kind("het", e0 * (1 + 1e-6), 0.0, nb, R)[0] - o.EPS


print("=== P0a: reproduce O ===")
g1 = Gq(0.02, 1.0); b1 = o.gain("bell", 0.02, 1.0, R)["G"]
print(f"  (1, 0.02): G_q = {g1:.6f} (O 0.004156)  G_bell = {b1:.6f} (O 0.044543)")
v = nx(0.1, 0.003, 0.03)
print(f"  n_x(0.1) = {v:.5g} (O 0.0118)   rel {v/0.0118-1:+.4f}", flush=True)

print("=== P0b: heterodyne threshold of F alone (y = 0) ===")
nch = math.exp(o.bisect(lambda l: hsign(math.exp(l)), math.log(0.01), math.log(0.1), 1e-7))
print(f"  n_c^het = {nch:.5f} (L3 0.0337)   sign at 0.01: {hsign(0.01):+.3e}, at 0.1: {hsign(0.1):+.3e}", flush=True)

print("=== P0c: y = 0 quantum gain at n = 0 and 0.5 ===")
print(f"  G_q(0, y=0) = {Gq(0.0, 0.0):.6f}   G_q(0.5, y=0) = {Gq(0.0, 0.5):.3e}", flush=True)

print("=== P1: y = 0 quantum threshold n_q0 ===")
for nb in (0.01, 0.03, 0.05, 0.1, 0.2, 0.3, 0.5):
    print(f"  n={nb}: min_x delta_q - eps at 1.000001 eta_empty = {qsign(nb):+.4e}   G_q(y=0) = {Gq(0.0, nb):.4e}", flush=True)
nq0 = math.exp(o.bisect(lambda l: qsign(math.exp(l)), math.log(1e-3), math.log(0.5), 1e-7))
print(f"  n_q0 = {nq0:.6f}   band [0.03, 0.25]", flush=True)

print("=== P2: crossovers at y = 0.05, 0.02, 0.01 ===")
GRID = [1e-7, 1e-5, 1e-3, 0.003, 0.01, 0.02, 0.03, 0.05, 0.1, 0.2, 0.5]
NX = {0.1: v}
for y in (0.05, 0.02, 0.01):
    t = time.time()
    rows = []
    for nb in GRID:
        gc = Gcl(y, nb); gq = Gq(y, nb); rows.append((nb, gc, gq, gc - gq))
    for nb, gc, gq, d in rows:
        print(f"  y={y} n={nb:.0e}: G_cl={gc:.6e} G_q={gq:.6e} diff={d:+.4e}")
    sg = [r[3] > 0 for r in rows]
    ch = [i for i in range(len(sg) - 1) if sg[i] != sg[i + 1]]
    print(f"  y={y}: sign changes on grid between indices {ch}", flush=True)
    if len(ch) >= 1:
        i = ch[0]
        NX[y] = nx(y, GRID[i], GRID[i + 1])
        print(f"  y={y}: n_x = {NX[y]:.5g}   ({time.time()-t:.0f}s)", flush=True)
mono = all(NX.get(a, 0) < NX.get(b, 0) for a, b in ((0.1, 0.05), (0.05, 0.02), (0.02, 0.01)))
print(f"  n_x: {NX}   monotone: {mono}")

print("=== P3: rho = n_x(0.01)/n_q0 ===")
if 0.01 in NX: print(f"  rho = {NX[0.01]/nq0:.4f}   band [0.5, 1)")

print("=== P4: Bell record exponent in y at n = 1 ===")
ba = o.gain("bell", 0.01, 1.0, R)["G"]; bb = o.gain("bell", 0.02, 1.0, R)["G"]
print(f"  G_bell(1, 0.01) = {ba:.6e}  G_bell(1, 0.02) = {bb:.6e}   p = {math.log(bb/ba)/math.log(2):.4f}   band [1.8, 2.2]", flush=True)

print("=== P5: switch-off exponent of G_q(n, 0) at n_q0 ===")
q90 = Gq(0.0, nq0 * 0.9); q95 = Gq(0.0, nq0 * 0.95)
print(f"  G_q(0.9 n_q0) = {q90:.6e}  G_q(0.95 n_q0) = {q95:.6e}   q = {math.log(q90/q95)/math.log(2) if q95 > 0 else float('nan'):.4f}   band [1.7, 2.3]")
print(f"total {time.time()-T:.1f}s")
