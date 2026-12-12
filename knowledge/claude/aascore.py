"""Batch AA scoring: checks AA0a-AA0d and forecasts AA1-AA5. One section per process: python aascore.py <section>.
Predictions: claude/predictions_gauss_aa.md (sha256 72c3814998de1660..., frozen 2026-12-03 03:51:40 UTC).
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


def section_checks():
    rng = np.random.default_rng(7)
    print("== AA0a: P = D X D symmetry and d_w = zcore.d_Jt (tol 1e-12)")
    for (eta, x, y, nb, r) in ((0.03, 0.8, 1.0, 0.003, 0.5), (0.031, 0.95, 0.01, 0.034, 0.5), (0.2, 0.4, 0.3, 1.0, 1.0)):
        st = o.State(eta, x, y, nb, r)
        k = float(rng.uniform(0.3, 2.5)); sig = abs(1 - k * k) * float(rng.uniform(1, 3))
        vv = np.array([1.0, -k]); uu = np.array([1.0, k])
        e1 = np.max(np.abs(st.PA - A.DA @ st.XA @ A.DA))
        e2 = np.max(np.abs(st.Cp @ uu - A.DA @ (st.Cx @ vv)))
        e3 = abs(uu @ st.PB @ uu - vv @ st.XB @ vv)
        e4 = abs(A.d_w(st.XA, A.wvec(st, k, sig)) - z.d_Jt(st, k, k, sig, sig))
        print(f"   eta={eta} x={x} y={y} nb={nb} r={r} k={k:.4f} sig={sig:.4f}: |PA-DXAD|={e1:.1e} |Cp u - D Cx v|={e2:.1e} "
              f"|uPBu-vXBv|={e3:.1e} |d_w-d_Jt|={e4:.1e}  {'PASS' if max(e1, e2, e3, e4) < 1e-12 else 'FAIL'}")
        x2 = 0.3; st2 = o.State(eta, x2, y, nb, r)
        print(f"      (Q,S') block x-independent: |XA(x)-XA(0.3)| = {np.max(np.abs(st.XA - st2.XA)):.1e}")


def section_root(r):
    print(f"== plateau at the r = {r} root (nb = {z.ROOTS[r][0]}, y = 1)")
    pt = root_point(r)
    print(f"   eta*_q = {pt.eta:.12f}")
    dm, ws, x0, k0, s0 = plateau(pt)
    print(f"   AA0b: min_w delta - eps vs Z D1 {PLATEAU_Z[r]:+.7e}: diff = {dm - o.EPS - PLATEAU_Z[r]:+.2e}  "
          f"{'PASS' if abs(dm - o.EPS - PLATEAU_Z[r]) < 2e-9 else 'FAIL'};  "
          f"grad {'PASS' if np.linalg.norm(A.grad_w(pt, ws)) < 1e-5 else 'FAIL'}")
    # start the trace from the J optimum's x (projected onto the fibre of w*)
    k1, s1, res = A.fibre_at_x(pt, ws, x0, (k0, s0))
    print(f"   fibre point at x_J = {x0:.6f}: k = {k1:.8f} sig = {s1:.6e} (res {res:.1e}); J had k = {k0:.6f} sig = {s0:.6e}")
    L, R, ok = ends(pt, ws, x0, k1, s1)
    return pt, dm, ws, L, R, ok


def section_aa1():
    pt, dm, ws, L, R, ok = section_root(0.25)
    # AA0c: five interior fibre points
    print("== AA0c: delta and X_c along the fibre (r = 0.25)")
    xs = np.linspace(L[0], R[0], 7)[1:-1]
    worst_d = worst_x = 0.0
    for x in xs:
        p = min(ok, key=lambda q: abs(q[0] - x))
        k, s, res = A.fibre_at_x(pt, ws, x, (p[1], p[2]))
        st = pt.st(x)
        vv = np.array([1.0, -k]); c = st.Cx @ vv
        Xc = st.XA - np.outer(c, c) / (vv @ st.XB @ vv + s)
        dd = z.d_Jt(st, k, k, s, s) - dm
        dx = np.max(np.abs(Xc - (pt.XA - np.outer(ws, ws))))
        worst_d = max(worst_d, abs(dd)); worst_x = max(worst_x, dx)
        print(f"   x = {x:.6f} k = {k:.8f} sig = {s:.6e}: d_Jt - min = {dd:+.2e}  |X_c - (X_A - w*w*^T)| = {dx:.1e}")
    print(f"   AA0c: {'PASS' if worst_d < 1e-12 and worst_x < 1e-12 else 'FAIL'} (max {worst_d:.1e}, {worst_x:.1e})")
    print("== AA0d: Jacobian of w wrt (x, k, sig) at the plateau midpoint (r = 0.25)")
    xm = 0.5 * (L[0] + R[0]); p = min(ok, key=lambda q: abs(q[0] - xm))
    k, s, _ = A.fibre_at_x(pt, ws, xm, (p[1], p[2]))
    h = 1e-6
    Jm = np.zeros((2, 3))
    base = [xm, k, s]
    for j in range(3):
        up = list(base); dn = list(base); up[j] += h; dn[j] -= h
        Jm[:, j] = (pt.w(*up) - pt.w(*dn)) / (2 * h)
    sv = np.linalg.svd(Jm, compute_uv=False)
    print(f"   x = {xm:.6f} k = {k:.6f} sig = {s:.6e}; singular values {sv[0]:.4e}, {sv[1]:.4e}  "
          f"{'PASS' if sv[1] > 1e-4 else 'FAIL'}")
    print("== AA1: kappa_R(0.25) in [1.060, 1.080], x = 1 end")
    kR = R[1]; kind = R[3]
    if kind == "x = 1" and 1.060 <= kR <= 1.080: verdict = "HOLD"
    elif (1.045 <= kR < 1.060 or 1.080 < kR <= 1.12): verdict = "SNAP"
    else: verdict = "KILL"
    print(f"   kappa_R = {kR:.6f} ({kind}); kappa_L = {L[1]:.6f} ({L[3]})   AA1: {verdict}")


def section_aa2():
    pt, dm, ws, L, R, ok = section_root(0.5)
    print("== AA2: kappa_R(0.5) in [1.060, 1.090], x = 1 end")
    kR = R[1]; kind = R[3]
    if kind == "x = 1" and 1.060 <= kR <= 1.090: verdict = "HOLD"
    elif (1.045 <= kR < 1.060 or 1.090 < kR <= 1.13): verdict = "SNAP"
    else: verdict = "KILL"
    print(f"   kappa_R = {kR:.6f} ({kind}); kappa_L = {L[1]:.6f} ({L[3]})   AA2: {verdict}")


def section_aa3():
    pt, dm, ws, L, R, ok = section_root(1.0)
    print("== AA3: kappa_L(1) in [1.005, 1.016], nu = 1 end")
    kL = L[1]
    if L[3] == "nu = 1" and 1.005 <= kL <= 1.016: verdict = "HOLD"
    elif 1.000 <= kL < 1.005 or 1.016 < kL <= 1.025: verdict = "SNAP"
    else: verdict = "KILL"
    print(f"   kappa_L = {kL:.6f} ({L[3]}); kappa_R = {R[1]:.6f} ({R[3]})   AA3: {verdict}")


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


def section_aa4():
    print("== AA4: r_B at nb = 0.003, y = 1: root of sig_fibre(k = 1; r)")
    grid = [0.5, 0.6, 0.7, 0.8, 0.9, 1.0]
    vals = []
    for r in grid:
        s, x, res = sigB(r)
        vals.append((r, s, x, res))
    signs = [(rr, s) for (rr, s, x, res) in vals if res < 1e-9 and x <= 1]
    changes = [i for i in range(1, len(signs)) if (signs[i][1] >= 0) != (signs[i - 1][1] >= 0)]
    print(f"   sign changes on the grid: {len(changes)}  (valid points {len(signs)}/{len(grid)})")
    if len(changes) != 1:
        print("   AA4: KILL (no single sign change)"); return
    i = changes[0]
    lo, hi = signs[i - 1][0], signs[i][0]; slo = signs[i - 1][1]
    while hi - lo > 0.002:
        mid = 0.5 * (lo + hi)
        s, x, res = sigB(mid)
        if (s >= 0) == (slo >= 0): lo = mid
        else: hi = mid
    rB = 0.5 * (lo + hi)
    if 0.58 <= rB <= 0.80: verdict = "HOLD"
    elif 0.52 <= rB < 0.58 or 0.80 < rB <= 0.95: verdict = "SNAP"
    else: verdict = "KILL"
    print(f"   r_B = {rB:.4f}  (bracket [{lo:.4f}, {hi:.4f}])   AA4: {verdict}")


def section_aa5():
    print("== AA5: no plateau at the y = 0.01 root (r = 0.5, nb = 0.034121)")
    nb, r, y = 0.034121, 0.5, 0.01
    es = o.gain("q", y, nb, r)["es"]
    pt = A.Point(es, y, nb, r)
    print(f"   eta*_q = {es:.12f}")
    val, d, k, sig = seed(pt)
    wJ = pt.w(d["x"], k, sig)
    print(f"   w_J = [{wJ[0]:.12f}, {wJ[1]:.12f}];  d_w(w_J) - eps = {A.d_w(pt.XA, wJ) - o.EPS:+.10e};  "
          f"|grad_w| at w_J = {np.linalg.norm(A.grad_w(pt, wJ)):.3e}")
    xs = list(np.linspace(1 - 1e-4, 0.90, 25))
    kk, ss = k, sig
    nfeas = 0; feas_x = []
    for x in xs:
        kk, ss, res = A.fibre_at_x(pt, wJ, x, (kk, ss))
        sl = A.slack(kk, ss)
        ok = res < 1e-9
        f = ok and sl >= 0
        nfeas += f
        if f: feas_x.append(x)
        print(f"      x = {x:.6f}: k = {kk:.8f} sig = {ss:.8e} slack = {sl:+.4e} res = {res:.1e}  {'FEASIBLE' if f else ''}")
    length = (max(feas_x) - min(feas_x) + (0.1 / 24)) if feas_x else 0.0
    if nfeas == 0: verdict = "HOLD"
    elif length < 0.01 and max(feas_x) > 0.995: verdict = "SNAP"
    else: verdict = "KILL"
    print(f"   feasible points: {nfeas}/25 (x-length ~ {length:.4f})   AA5: {verdict}")


if __name__ == "__main__":
    sec = sys.argv[1]
    print(f"aascore.py {sec}  start {datetime.datetime.now(datetime.UTC).strftime('%Y-%m-%d %H:%M:%S')} UTC")
    dict(checks=section_checks, aa1=section_aa1, aa2=section_aa2, aa3=section_aa3, aa4=section_aa4, aa5=section_aa5)[sec]()
    print(f"done in {time.time() - T0:.1f} s")
