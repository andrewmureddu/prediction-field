"""Batch AB scoring: checks AB0a-AB0d and forecasts AB1-AB5. One section per process: python abscore.py <section> [arg].
Predictions: claude/predictions_gauss_ab.md (sha256 3b8e8422a68d261d..., frozen 2026-12-03 07:51:20 UTC).
"""
import sys, time, math, datetime
import numpy as np
import ocore as o
import vcore as v
import zcore as z
import aacore as A
import abcore as C

T0 = time.time()
AA_ENDS = {0.25: (0.939603, 1.061627), 0.5: (0.991885, 1.072594), 1.0: (1.017884, 1.049570)}
D4_SLOPES = (1.48003, 1.02843)   # d sig/dx, d k^2/dx at the r = 0.25 root (AA D4, printed digits)


def at(y, nb, r, log=print):
    es = o.gain("q", y, nb, r)["es"]
    if log: log(f"-- (r, nb, y) = ({r}, {nb}, {y}): eta*_q = {es:.12f}")
    pt, val, d, dm, ws = C.point_and_wstar(es, y, nb, r, log=log)
    return pt, C.CF(es, y, nb, r, ws), val, dm, ws


def section_checks():
    print("== AB0a: closed-form fibre satisfies w(x, k(x), sig(x)) = w* (tol 1e-10)")
    worst = 0.0; cfs = {}
    for (r, nb, y) in [(rr, z.ROOTS[rr][0], 1.0) for rr in (0.25, 0.5, 1.0)] + [(0.5, 0.005, 0.99)]:
        pt, cf, val, dm, ws = at(y, nb, r)
        cfs[(r, y)] = (pt, cf, ws)
        e = cf.ends()
        lo, hi = (e["xL"], e["xR"]) if e else (0.6, 1.0)
        for x in np.linspace(lo, hi, 5):
            k, s = cf.kappa(x), cf.sig(x)
            res = float(np.max(np.abs(pt.w(x, k, s) - ws)))
            worst = max(worst, res)
            print(f"      x = {x:.6f}  k = {k:.10f}  sig = {s:+.10e}  |w - w*| = {res:.1e}")
        print(f"   q = {cf.q:.10f}  S = {cf.S:.10f}  dsig/dx = {cf.B1:.10f}  dk2/dx = {cf.A1:.10f}")
    print(f"   AB0a: {'PASS' if worst < 1e-10 else 'FAIL'} (max {worst:.1e})")

    print("== AB0b: slopes at the r = 0.25 root vs AA D4 (1.48003, 1.02843; tol 5e-6)")
    pt, cf, ws = cfs[(0.25, 1.0)]
    b1, a1 = cf.slopes()
    e1, e2 = abs(b1 - D4_SLOPES[0]), abs(a1 - D4_SLOPES[1])
    # second route: AA's numerical fibre solver at x = 0.8, 0.9
    k8, s8, _ = A.fibre_at_x(pt, ws, 0.8, (cf.kappa(0.8), cf.sig(0.8)))
    k9, s9, _ = A.fibre_at_x(pt, ws, 0.9, (cf.kappa(0.9), cf.sig(0.9)))
    print(f"   closed form: dsig/dx = {b1:.10f}  dk2/dx = {a1:.10f};  fsolve chord (0.8-0.9): {(s9 - s8) / 0.1:.10f}, "
          f"{(k9 * k9 - k8 * k8) / 0.1:.10f};  |diff vs D4| = {e1:.1e}, {e2:.1e}  {'PASS' if max(e1, e2) < 5e-6 else 'FAIL'}")

    print("== AB0c: ends vs AA (tol 1e-5)")
    worst = 0.0
    for r in (0.25, 0.5, 1.0):
        pt, cf, ws = cfs[(r, 1.0)]
        e = cf.ends()
        dl, dr = abs(e["kL"] - AA_ENDS[r][0]), abs(e["kR"] - AA_ENDS[r][1])
        worst = max(worst, dl, dr)
        print(f"   r = {r}: left x = {e['xL']:.8f} k = {e['kL']:.8f} ({e['tL']})  right x = {e['xR']:.8f} k = {e['kR']:.8f} "
              f"({e['tR']}); q/sqrt(y) = {cf.k_right():.8f};  AA: {AA_ENDS[r]};  diffs {dl:.1e}, {dr:.1e}")
    print(f"   AB0c: {'PASS' if worst < 1e-5 else 'FAIL'} (max {worst:.1e})")

    print("== AB0d: sig_B closed form vs AA's fibre_at_k (same w*; nb = 0.003, y = 1; tol 1e-8)")
    worst = 0.0
    for r in (0.5, 1.0):
        pt, cf, val, dm, ws = at(1.0, 0.003, r)
        xB, sB = cf.bell()
        xn, sn, res = A.fibre_at_k(pt, ws, 1.0, (xB, max(sB, 1e-3)))
        worst = max(worst, abs(sB - sn), abs(xB - xn))
        print(f"   r = {r}: closed form x_B = {xB:.10f} sig_B = {sB:+.10e};  fibre_at_k x = {xn:.10f} sig = {sn:+.10e} "
              f"(res {res:.1e});  AA4 printed sig = {dict([(0.5, 2.82e-2), (1.0, 1.95e-3)])[r]:+.2e}")
    print(f"   AB0d: {'PASS' if worst < 1e-8 else 'FAIL'} (max {worst:.1e})")


def bell_status(r, nb, log=True):
    pt, cf, val, dm, ws = at(1.0, nb, r, log=print if log else None)
    xB, sB = cf.bell()
    e = cf.ends()
    on = (sB >= 0) and (0 <= xB <= 1)
    if log:
        print(f"   nb = {nb:.6g}: q = {cf.q:.8f}  x_B = {xB:.8f}  sig_B = {sB:+.6e}  Bell+tau on plateau: {on};  plateau "
              + (f"x in [{e['xL']:.5f}, {e['xR']:.5f}] k in [{e['kL']:.6f}, {e['kR']:.6f}]" if e else "EMPTY"))
    return on, sB, xB, e


def find_nB(r, grid):
    rows = [(nb,) + bell_status(r, nb) for nb in grid]
    exits = [i for i in range(1, len(rows)) if rows[i][1] and not rows[i - 1][1]]   # off below, on above
    entries = [i for i in range(1, len(rows)) if rows[i - 1][1] and not rows[i][1]]
    print(f"   off->on transitions (rising nb): {len(exits)}; on->off: {len(entries)}")
    if not exits: return None, rows
    i = exits[-1]
    lo, hi = rows[i - 1][0], rows[i][0]; lo_row = rows[i - 1]
    while hi / lo - 1 > 1e-3:
        mid = math.sqrt(lo * hi)
        st = bell_status(r, mid)
        if st[0]: hi = mid
        else: lo, lo_row = mid, (mid,) + st
    nB = math.sqrt(lo * hi)
    why = "sig_B < 0" if lo_row[2] < 0 else ("x_B < 0" if lo_row[3] < 0 else ("x_B > 1" if lo_row[3] > 1 else "?"))
    print(f"   n_B({r}) = {nB:.6e}  (bracket [{lo:.6e}, {hi:.6e}]); just below: sig_B = {lo_row[2]:+.3e}, x_B = {lo_row[3]:.6f} -> exit via {why}")
    return (nB, why), rows


def section_ab1():
    print("== AB1: n_B(0.5) in [0.00110, 0.00148], exit through sig_B = 0")
    grid = [1e-4, 1.5e-4, 2e-4, 3e-4, 4e-4, 5e-4, 6e-4, 7e-4, 8e-4, 9e-4, 1e-3, 1.1e-3, 1.2e-3, 1.3e-3, 1.4e-3, 1.5e-3]
    res, rows = find_nB(0.5, grid)
    if res is None:
        print("   AB1: KILL (no exit in [1e-4, 0.0015))"); return
    nB, why = res
    if why == "sig_B < 0" and 0.00110 <= nB <= 0.00148: verdict = "HOLD"
    elif (why == "sig_B < 0" and (0.0008 <= nB < 0.00110 or 0.00148 < nB < 0.0015)) or (why != "sig_B < 0" and 0.0008 <= nB < 0.0015): verdict = "SNAP"
    else: verdict = "KILL"
    print(f"   AB1: n_B(0.5) = {nB:.6e} via {why}   {verdict}")


def section_ab2():
    print("== AB2: n_B(0.25) in [0.0002, 0.0010], exit through sig_B = 0")
    grid = [5e-5, 7e-5, 1e-4, 1.5e-4, 2e-4, 3e-4, 4e-4, 5e-4, 6e-4, 8e-4, 1e-3, 1.3e-3, 1.6e-3, 2e-3, 2.5e-3, 3e-3, 4e-3, 5e-3, 6.5e-3]
    res, rows = find_nB(0.25, grid)
    if res is None:
        print("   AB2: KILL (no exit on [5e-5, 0.0065])"); return
    nB, why = res
    if why == "sig_B < 0" and 0.0002 <= nB <= 0.0010: verdict = "HOLD"
    elif 0.0001 <= nB <= 0.0016: verdict = "SNAP"
    else: verdict = "KILL"
    print(f"   AB2: n_B(0.25) = {nB:.6e} via {why}   {verdict}")


NXGRID = [0.0012, 0.0015, 0.002, 0.0025, 0.003, 0.0035, 0.004, 0.005]


def root_status(r, log=print):
    nx, zz = v.nx_J(1.0, NXGRID, r=r, log=lambda s: None)
    if nx is None:
        print(f"   r = {r}: no root on the grid"); return None
    on, sB, xB, e = bell_status(r, nx, log=False)
    print(f"   r = {r:.5f}: n_x^J = {nx:.8f}  sig_B at root = {sB:+.6e}  x_B = {xB:.6f}  Bell+tau on plateau: {on}  "
          + (f"plateau k in [{e['kL']:.6f}, {e['kR']:.6f}]" if e else "plateau EMPTY"), flush=True)
    return nx, sB, xB, on


def section_ab3r(r):
    root_status(float(r))


def section_ab3(grid_out):
    """aggregate: read the grid results (from ab3r runs) and bisect between the sign change."""
    print("== AB3: r_c in [0.85, 0.95] (sig_B = 0 at the y = 1 root), one sign change on r = 0.5..1.0")
    rows = []
    for line in open(grid_out):
        if "n_x^J =" in line and "sig_B at root" in line:
            r = float(line.split("r = ")[1].split(":")[0]); nx = float(line.split("n_x^J = ")[1].split()[0])
            sB = float(line.split("sig_B at root = ")[1].split()[0]); xB = float(line.split("x_B = ")[1].split()[0])
            on = line.split("on plateau: ")[1].split()[0] == "True"
            rows.append((r, nx, sB, xB, on))
    rows.sort()
    for rw in rows: print(f"   grid r = {rw[0]}: n_x = {rw[1]:.8f} sig_B = {rw[2]:+.6e} x_B = {rw[3]:.6f} on = {rw[4]}")
    ch = [i for i in range(1, len(rows)) if rows[i][4] != rows[i - 1][4]]
    print(f"   sign changes on the grid: {len(ch)}")
    if len(ch) != 1:
        print("   AB3: KILL (not exactly one sign change)"); return
    i = ch[0]; lo, hi = rows[i - 1][0], rows[i][0]; on_lo = rows[i - 1][4]
    while hi - lo > 0.005:
        mid = 0.5 * (lo + hi)
        st = root_status(mid)
        if st[3] == on_lo: lo = mid
        else: hi = mid
    rc = 0.5 * (lo + hi)
    if 0.85 <= rc <= 0.95: verdict = "HOLD"
    elif 0.80 <= rc < 0.85 or 0.95 < rc <= 1.00: verdict = "SNAP"
    else: verdict = "KILL"
    print(f"   r_c = {rc:.4f} (bracket [{lo:.4f}, {hi:.4f}]; on the plateau below: {on_lo})   AB3: {verdict}")


def plat_y(y, nb=0.005, r=0.5):
    pt, cf, val, dm, ws = at(y, nb, r)
    e = cf.ends()
    g = np.linalg.norm(A.grad_w(pt, ws))
    phys = A.physical(pt.XA, ws)
    ok = e is not None and e["xlen"] > 1e-9
    print(f"   y = {y:.6f}: |grad_w| at w_f = {g:.2e} physical = {phys};  "
          + (f"plateau x in [{e['xL']:.6f}, {e['xR']:.6f}] ({e['tL']} / {e['tR']}), k in [{e['kL']:.6f}, {e['kR']:.6f}], L = {e['L']:.6f}"
             if ok else "fibre of w_f infeasible") + f";  J - delta(w_f) = {val - dm:+.3e}", flush=True)
    return ok, (e["L"] if ok else 0.0), g, phys


def section_ab45():
    print("== AB4: y_p(0.5, 0.005) in [0.960, 0.985]  /  AB5: continuous collapse at the corner")
    grid = [0.95, 0.96, 0.97, 0.98, 0.99]
    rows = [(y,) + plat_y(y) for y in grid]
    bad = [rw for rw in rows if (not rw[4]) or rw[3] > 1e-4]
    feas = [rw[1] for rw in rows]
    mono = all(feas[i] <= feas[i + 1] for i in range(len(feas) - 1))
    print(f"   feasibility on grid: {feas}; monotone: {mono}; points with no interior critical point (|grad| > 1e-4 or unphysical): {len(bad)}")
    if not mono or bad or not feas[-1] or feas[0]:
        print("   AB4: KILL (non-monotone, no free critical point, or no opening in [0.95, 0.99])"); verdict4 = "KILL"
        if not feas[-1] or feas[0] or not mono: return
    i = feas.index(True); lo, hi = grid[i - 1], grid[i]
    while hi - lo > 5e-4:
        mid = 0.5 * (lo + hi)
        if plat_y(mid)[0]: hi = mid
        else: lo = mid
    yp = 0.5 * (lo + hi)
    if 0.960 <= yp <= 0.985: verdict4 = "HOLD"
    elif 0.950 <= yp < 0.960 or 0.985 < yp <= 0.990: verdict4 = "SNAP"
    else: verdict4 = "KILL"
    if bad: verdict4 = "KILL"
    print(f"   y_p = {yp:.5f} (bracket [{lo:.5f}, {hi:.5f}])   AB4: {verdict4}")
    print("-- AB5 grid (L = k_R - k_L)")
    ys = [yp + d for d in (0.0005, 0.001, 0.002, 0.005, 0.01)] + [0.99, 1.0]
    ys = sorted(set(round(t, 6) for t in ys if t <= 1.0))
    Ls = [(y, plat_y(y)[1]) for y in ys]
    mono5 = all(Ls[i][1] <= Ls[i + 1][1] + 1e-12 for i in range(len(Ls) - 1))
    L05 = dict(Ls).get(round(yp + 0.0005, 6))
    if L05 is None: L05 = plat_y(yp + 0.0005)[1]
    print(f"   L(y_p + 0.0005) = {L05:.6f}; L monotone in y: {mono5};  table: " + ", ".join(f"{y:.5f}: {L:.5f}" for y, L in Ls))
    if mono5 and L05 < 0.01: verdict5 = "HOLD"
    elif mono5 and L05 < 0.03: verdict5 = "SNAP"
    else: verdict5 = "KILL"
    print(f"   AB5: {verdict5}")


if __name__ == "__main__":
    sec = sys.argv[1]
    print(f"abscore.py {' '.join(sys.argv[1:])}  start {datetime.datetime.now(datetime.UTC).strftime('%Y-%m-%d %H:%M:%S')} UTC")
    if sec == "ab3r": section_ab3r(sys.argv[2])
    elif sec == "ab3": section_ab3(sys.argv[2])
    else: dict(checks=section_checks, ab1=section_ab1, ab2=section_ab2, ab45=section_ab45)[sec]()
    print(f"done in {time.time() - T0:.1f} s")
