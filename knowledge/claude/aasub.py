"""Excerpt of batch AA's aascore.py (helper functions only: root_point, seed, plateau, trace, end_bisect, ends, sigB),
transcribed unchanged from claude/aascore.py; the section functions and __main__ are omitted. Used by batch AB.
"""
import sys, time, math, datetime
import numpy as np
import ocore as o
import vcore as v
import zcore as z
import aacore as A

T0 = time.time()
PLATEAU_Z = {0.25: -1.8257444e-7, 0.5: 3.3685784e-7, 1.0: 6.8608046e-7}


def root_point(r):
    nb = z.ROOTS[r][0]
    es = o.gain("q", 1.0, nb, r)["es"]
    return A.Point(es, 1.0, nb, r)


def seed(pt):
    val, d = A.j_optimum(pt)
    k = 0.5 * (d["a"] + d["b"]); sig = 0.5 * (d["sx"] + d["sp"])
    print(f"   J optimum: delta - eps = {val - o.EPS:+.10e}  x = {d['x']:.6f} a = {d['a']:.6f} b = {d['b']:.6f} "
          f"s = {d['s']:+.2e} nu = {d['nu']:.6f} sx = {d['sx']:.6e} sp = {d['sp']:.6e}")
    return val, d, k, sig


def plateau(pt):
    val, d, k, sig = seed(pt)
    w0 = pt.w(d["x"], k, sig)
    dm, ws = A.wstar(pt, w0)
    g = A.grad_w(pt, ws)
    print(f"   w(J optimum) = [{w0[0]:.10f}, {w0[1]:.10f}];  delta(w0) - eps = {A.d_w(pt.XA, w0) - o.EPS:+.10e}")
    print(f"   w* = [{ws[0]:.12f}, {ws[1]:.12f}];  min_w delta - eps = {dm - o.EPS:+.10e};  |grad_w| = {np.linalg.norm(g):.2e}")
    return dm, ws, d["x"], k, sig


def trace(pt, ws, x0, k0, s0, xlo=0.3, step=0.005):
    """follow the fibre from (x0, k0, s0) up to x = 1 and down to xlo; returns sorted list of (x, k, sig, slack, res)."""
    pts = []
    k, s = k0, s0
    xs_up = list(np.arange(x0, 1.0, step)) + [1.0]
    for x in xs_up:
        k, s, res = A.fibre_at_x(pt, ws, x, (k, s))
        pts.append((x, k, s, A.slack(k, s), res))
    k, s = k0, s0
    x = x0 - step
    while x >= xlo:
        k, s, res = A.fibre_at_x(pt, ws, x, (k, s))
        pts.append((x, k, s, A.slack(k, s), res))
        if res > 1e-9: break
        x -= step
    pts.sort()
    return pts


def end_bisect(pt, ws, xa, ka, sa, xb, kb, sb):
    """bisect in x for slack = 0 between a feasible (a) and an infeasible (b) fibre point."""
    for _ in range(60):
        xm = 0.5 * (xa + xb)
        km, sm, res = A.fibre_at_x(pt, ws, xm, (ka, sa))
        if A.slack(km, sm) >= 0: xa, ka, sa = xm, km, sm
        else: xb, kb, sb = xm, km, sm
        if abs(xb - xa) < 1e-12: break
    return xa, ka, sa


def ends(pt, ws, x0, k0, s0):
    pts = trace(pt, ws, x0, k0, s0)
    ok = [p for p in pts if p[4] < 1e-9]
    print(f"   fibre traced at {len(ok)} x values in [{ok[0][0]:.3f}, {ok[-1][0]:.3f}] (max residual {max(p[4] for p in ok):.1e})")
    for p in ok[:: max(1, len(ok) // 8)] + [ok[-1]]:
        print(f"      x = {p[0]:.4f}  k = {p[1]:.6f}  sig = {p[2]:.6e}  slack = {p[3]:+.4e}")
    # left end: lowest-x feasible point adjacent to an infeasible one
    feas = [p[3] >= 0 for p in ok]
    L = R = None
    for i in range(1, len(ok)):
        if feas[i] and not feas[i - 1]:
            a, b = ok[i], ok[i - 1]
            L = end_bisect(pt, ws, a[0], a[1], a[2], b[0], b[1], b[2]) + ("nu = 1",)
        if feas[i - 1] and not feas[i]:
            a, b = ok[i - 1], ok[i]
            R = end_bisect(pt, ws, a[0], a[1], a[2], b[0], b[1], b[2]) + ("nu = 1",)
    if R is None and feas[-1] and abs(ok[-1][0] - 1.0) < 1e-15:
        R = (1.0, ok[-1][1], ok[-1][2], "x = 1")
    if L is None and feas[0]:
        L = (ok[0][0], ok[0][1], ok[0][2], "trace limit")
    for name, e in (("left", L), ("right", R)):
        if e: print(f"   {name} end: x = {e[0]:.10f}  k = {e[1]:.8f}  sig = {e[2]:.6e}  ({e[3]})")
        else: print(f"   {name} end: none found")
    return L, R, ok


def sigB(r, nb=0.003, log=True):
    es = o.gain("q", 1.0, nb, r)["es"]
    pt = A.Point(es, 1.0, nb, r)
    val, d = A.j_optimum(pt)
    k = 0.5 * (d["a"] + d["b"]); sig = 0.5 * (d["sx"] + d["sp"])
    w0 = pt.w(d["x"], k, sig)
    dm, ws = A.wstar(pt, w0)
    x, s, res = A.fibre_at_k(pt, ws, 1.0, (d["x"], sig))
    if log:
        print(f"   r = {r:.6f}: eta*_q = {es:.10f}  J: x = {d['x']:.5f} k = {k:.5f} nu = {d['nu']:.4f} "
              f"(delta-eps {val - o.EPS:+.4e});  min_w - eps = {dm - o.EPS:+.4e} (J excess {val - dm:+.1e});  "
              f"fibre at k = 1: x = {x:.6f} sig = {s:+.6e} res = {res:.1e}")
    return s, x, res
