"""Batch Y diagnostics (UNREGISTERED; written after Y1-Y5 were scored).
Usage: python3 ydiag.py <d>   d in: d1a d1b d1c d2a d2b d3a d3b d4
"""
import sys, time, math
import ocore as o, qcore as q, vcore as v

T0 = time.time()
def say(*a):
    print(*a, f"[{time.time() - T0:.0f}s]", flush=True)

d = sys.argv[1]
print(f"######## {d} (UNREGISTERED)  start {time.strftime('%H:%M:%S', time.gmtime())} UTC", flush=True)

if d == "d1a":      # old set at r = 0.25, y = 0.01, without and with hom
    for wh in (False, True):
        lo, hi = 0.012, 0.0185
        say(f"  with_hom={wh}: Fdiff(lo) = {q.Fdiff(0.01, lo, 0.25, wh):+.6e}  Fdiff(hi) = {q.Fdiff(0.01, hi, 0.25, wh):+.6e}")
        say(f"D1a old-set n_x(0.01; r = 0.25; hom={wh}) = {q.nx(0.01, 0.25, lo, hi, wh):.6f}")
elif d == "d1b":    # old set with hom at r = 1, y = 0.01
    say(f"D1b old-set+hom n_x(0.01; r = 1) = {q.nx(0.01, 1.0, 0.040, 0.053, True):.6f}")
elif d == "d1c":    # J and old+hom at r = 0.25, y = 0.001
    n, z = v.nx_J(0.001, [0.0150, 0.0160, 0.0170, 0.0180, 0.0188, 0.0191], 0.25, log=say)
    say(f"D1c n_x^J(0.001; r = 0.25) = {n}   {v.fmt(z)}")
    if n:
        lo, hi = n * 0.97, min(n * 1.06, 0.01915)
        say(f"   old+hom Fdiff(lo={lo:.6f}) = {q.Fdiff(0.001, lo, 0.25, True):+.4e}  Fdiff(hi={hi:.6f}) = {q.Fdiff(0.001, hi, 0.25, True):+.4e}")
        say(f"D1c old-set+hom n_x(0.001; r = 0.25) = {q.nx(0.001, 0.25, lo, hi, True):.6f}")
elif d == "d2a":    # J edge at r = 1, y = 0.001
    n, z = v.nx_J(0.001, [0.08, 0.12, 0.18, 0.25, 0.35, 0.45, 0.52], 1.0, log=say)
    say(f"D2a n_x^J(0.001; r = 1) = {n}   {v.fmt(z)}")
    if n:
        lo, hi = n * 0.96, n * 1.08
        say(f"   old+hom Fdiff(lo={lo:.6f}) = {q.Fdiff(0.001, lo, 1.0, True):+.4e}  Fdiff(hi={hi:.6f}) = {q.Fdiff(0.001, hi, 1.0, True):+.4e}")
        say(f"D2a old-set+hom n_x(0.001; r = 1) = {q.nx(0.001, 1.0, lo, hi, True):.6f}")
elif d in ("d2b", "d3a", "d3b"):   # G_J / G_bell at y = 1 across n
    pts = {"d2b": [(0.25, 0.1), (0.25, 1.0)], "d3a": [(0.25, 0.0065), (0.25, 0.03)], "d3b": [(1.0, 0.01), (1.0, 0.1)]}[d]
    for r, nb in pts:
        gb = o.gain("bell", 1.0, nb, r)["G"]
        gj = v.gain_J(1.0, nb, r, log=lambda *a: None)
        ok = all(dd > o.EPS for _, dd in gj["above"])
        say(f"{d.upper()} r = {r} n = {nb}: G_bell = {gb:.6f}  G_J = {gj['G']:.6f}  ratio = {gj['G']/gb:.5f}  sup {'ok' if ok else 'FAIL'}  {v.fmt(gj['z'])}")
elif d == "d4":     # delta along kappa (a = b = k, nu = 1, s = 0) at the Y3 root, x fixed at the J optimum, and at n = 0
    for r, nb, x in ((0.25, 0.0064719476, 0.762548), (0.5, 0.003421, 0.892283), (1.0, 0.0020691338, 0.939956)):
        es = o.gain("q", 1.0, nb, r)["es"]
        st = o.State(es, x, 1.0, nb, r)
        ks = (0.0, 0.5, 0.8, 0.9, 0.94, 0.97, 1.0, 1.02, 1.05, 1.1, 1.3)
        say(f"D4 r = {r} n = {nb} x = {x}: delta(k) - eps:")
        say("    " + "  ".join(f"k={k}: {v.d_J(st, k, k, 0.0, 1.0) - o.EPS:+.3e}" for k in ks))
