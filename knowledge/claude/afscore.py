"""Batch AF scoring. Predictions: claude/predictions_gauss_af.md (sha256 45689d02a0a0c0a0..., frozen 2026-12-05 07:49:07 UTC).
Imports ocore.py (O) unchanged. rho(nb; r) = (1 - eta*_q)(nb + 1), y = 1.
Usage: python afscore.py c0|af1|af2|af3|af4|af5"""
import sys, math, time
import numpy as np
import ocore as o
def P(*a): print(*a, flush=True)
T0 = time.time()


def rho(nb, r):
    g = o.gain("q", 1.0, nb, r)
    return (1 - g["es"]) * (nb + 1), g


def c0():
    P("AF0a: purity identity d_q(x = 1, y = 1) = I0(eta)")
    for (eta, nb, r) in ((0.3, 1.0, 0.5), (0.9, 10.0, 0.25), (0.05, 0.05, 1.0)):
        st = o.State(eta, 1.0, 1.0, nb, r); a, b = st.d_q(), o.I0(eta, nb, r)
        P(f"   eta={eta} nb={nb} r={r}: d_q = {a:.15f}  I0 = {b:.15f}  diff {a-b:+.2e} -> {'PASS' if abs(a-b) < 1e-9 else 'FAIL'}")
    P("AF0b: eta*_q(10; 0.25) vs AE4's 0.907745527")
    es = o.gain("q", 1.0, 10.0, 0.25)["es"]
    P(f"   {es:.12f} diff {es-0.907745527:+.2e} -> {'PASS' if abs(es-0.907745527) < 1e-8 else 'FAIL'}")
    P("AF0c: x* at nb = 1000")
    for r in (0.25, 0.5):
        rr, g = rho(1000.0, r)
        P(f"   r={r}: eta*_q = {g['es']:.12f} x* = {g['x']:.6e} G = {g['G']:.6f} -> {'PASS' if 1e-6 < g['x'] < 1 - 1e-9 else 'FAIL'}")
    P("AF0d: convergence of rho(nb; 0.25)")
    vals = [rho(n, 0.25)[0] for n in (300.0, 1000.0, 3000.0)]
    P(f"   rho(300, 1000, 3000) = {vals[0]:.8f}, {vals[1]:.8f}, {vals[2]:.8f}; steps {vals[1]-vals[0]:+.2e}, {vals[2]-vals[1]:+.2e} -> "
      f"{'PASS' if abs(vals[1]-vals[0]) < 1e-3 and abs(vals[2]-vals[1]) < 1e-3 else 'FAIL'}")


def af1():
    v, g = rho(1000.0, 0.25)
    P(f"AF1: rho(1000; 0.25) = {v:.8f} (eta*_q = {g['es']:.12f}, x* = {g['x']:.4e})")
    P(f"   AF1 -> {'HOLD' if 1.013 <= v <= 1.020 else 'SNAP' if 1.008 <= v <= 1.025 else 'KILL'}")
    for n in (2.0, 10.0, 30.0, 100.0, 300.0, 3000.0):
        P(f"   table nb = {n}: rho = {rho(n, 0.25)[0]:.8f}")


def af2():
    v, g = rho(1000.0, 0.5)
    P(f"AF2: rho(1000; 0.5) = {v:.8f} (eta*_q = {g['es']:.12f}, x* = {g['x']:.4e})")
    P(f"   AF2 -> {'HOLD' if 1.45 <= v <= 1.70 else 'SNAP' if 1.40 <= v <= 1.85 else 'KILL'}")
    for n in (1.0, 10.0, 100.0, 3000.0):
        P(f"   table nb = {n}: rho = {rho(n, 0.5)[0]:.8f}")


def af3():
    P("AF3: r_* = root of rho(1000; r) = 1 on [0.1, 0.25]")
    grid = (0.1, 0.15, 0.2, 0.22, 0.24, 0.25)
    vals = []
    for r in grid:
        vals.append(rho(1000.0, r)[0] - 1); P(f"   r = {r}: rho - 1 = {vals[-1]:+.6e}")
    ch = [i for i in range(len(grid) - 1) if (vals[i] > 0) != (vals[i + 1] > 0)]
    P(f"   sign changes on grid: {len(ch)}")
    if not ch:
        P("   no root on [0.1, 0.25] -> AF3 KILL"); return
    lo, hi = grid[ch[0]], grid[ch[0] + 1]; flo = vals[ch[0]]
    while hi - lo > 1e-6:
        m = 0.5 * (lo + hi); fm = rho(1000.0, m)[0] - 1
        if (fm > 0) == (flo > 0): lo = m
        else: hi = m
    rs = 0.5 * (lo + hi)
    P(f"   r_* = {rs:.6f}")
    P(f"   AF3 -> {'HOLD' if 0.23 <= rs <= 0.249 else 'SNAP' if 0.20 <= rs < 0.25 else 'KILL'}")


def af4():
    P("AF4: rho(nb; 0.2) < 1 on the grid")
    bad = 0
    for n in (0.1, 0.3, 1.0, 3.0, 10.0, 30.0, 100.0, 300.0, 1000.0):
        v = rho(n, 0.2)[0]; bad += v >= 1
        P(f"   nb = {n}: rho = {v:.8f} {'(>= 1)' if v >= 1 else ''}")
    P(f"   at or above 1: {bad} -> AF4 {'HOLD' if bad == 0 else 'SNAP' if bad <= 2 else 'KILL'}")


def af5():
    P("AF5: nb_0(r = 0.3)")
    grid = (0.01, 0.03, 0.1, 0.2, 0.3, 0.5, 0.7, 1.0, 1.5, 2.0, 5.0, 10.0, 100.0, 1000.0)
    vals = []
    for n in grid:
        vals.append(rho(n, 0.3)[0] - 1); P(f"   nb = {n}: rho - 1 = {vals[-1]:+.6e}")
    ch = [i for i in range(len(grid) - 1) if (vals[i] > 0) != (vals[i + 1] > 0)]
    P(f"   crossings on grid: {len(ch)}")
    if not ch:
        P("   no crossing -> AF5 KILL"); return
    lo, hi = math.log(grid[ch[0]]), math.log(grid[ch[0] + 1]); flo = vals[ch[0]]
    while hi - lo > 1e-7:
        m = 0.5 * (lo + hi); fm = rho(math.exp(m), 0.3)[0] - 1
        if (fm > 0) == (flo > 0): lo = m
        else: hi = m
    n0 = math.exp(0.5 * (lo + hi))
    P(f"   nb_0(0.3) = {n0:.6f}")
    one = len(ch) == 1
    P(f"   AF5 -> {'HOLD' if (0.35 <= n0 <= 0.80 and one) else 'SNAP' if (0.25 <= n0 <= 1.2 and one) else 'KILL'}")


if __name__ == "__main__":
    P(f"afscore.py {sys.argv[1]} start {time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime())} UTC")
    globals()[sys.argv[1]]()
    P(f"done in {time.time() - T0:.1f} s")
