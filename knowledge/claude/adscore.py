"""Batch AD scoring. python adscore.py <checks|ad1|ad2|ad3|ad4|ad5>
Predictions: claude/predictions_gauss_ad.md (sha256 483f429184c77d3a..., frozen 2026-12-04 07:52:45 UTC)."""
import sys, time, math, datetime
import numpy as np
import ocore as o, vcore as v, aacore as A, abcore as C, adcore as D
T0 = time.time()
YGRID = [1.0, 0.995, 0.99, 0.98, 0.97, 0.95, 0.9, 0.8, 0.7, 0.6, 0.5, 0.4, 0.3, 0.2, 0.1, 0.05, 0.02]


def jcheck(y, nb, r, w0, tag):
    wf = D.WF(y, nb, r, w0=w0, jsearch=True)
    ok = (abs(wf.J - wf.dm) < 1e-9) if wf.G > 0 else (wf.J - wf.dm > 0)
    print(f"   AD0c [{tag}] Gamma = {wf.G:+.4e} J - delta(w_f) = {wf.J - wf.dm:+.3e} -> {'pass' if ok else 'FAIL'}")
    return wf


def checks():
    print("AD0a: Gamma's sign at AB's corner events")
    yp = 0.97566470
    for dy in (-2e-6, 2e-6):
        wf = D.WF(yp + dy, 0.005, 0.5)
        print("  ", wf.line())
    for r, nbp in ((0.5, 1.00437e-4), (1.0, 3.94303e-4)):
        for f in (1 - 2e-3, 1 + 2e-3):
            wf = D.WF(1.0, nbp * f, r)
            print("  ", wf.line())
    print("AD0b: opening slope at (r = 0.5, nb = 0.005)")
    w0 = D.WF(yp, 0.005, 0.5).ws
    lo, hi = yp - 2e-5, yp + 2e-5
    glo = D.WF(lo, 0.005, 0.5, w0=w0).G; ghi = D.WF(hi, 0.005, 0.5, w0=w0).G
    print(f"   Gamma({lo:.8f}) = {glo:+.4e}, Gamma({hi:.8f}) = {ghi:+.4e}")
    for _ in range(40):
        m = 0.5 * (lo + hi); gm = D.WF(m, 0.005, 0.5, w0=w0).G
        if (gm >= 0) == (ghi >= 0): hi = m
        else: lo = m
        if hi - lo < 1e-10: break
    y0 = 0.5 * (lo + hi)
    wp = D.WF(y0 + 1e-5, 0.005, 0.5, w0=w0); wm = D.WF(y0 - 1e-5, 0.005, 0.5, w0=w0); w00 = D.WF(y0, 0.005, 0.5, w0=w0)
    Gy = (wp.G - wm.G) / 2e-5
    cf = w00.cf
    slope = cf.A1 * Gy / (2 * cf.k_right() * (cf.B1 - cf.A1))
    print(f"   Gamma = 0 at y_p = {y0:.10f} (AB D1: 0.97566470)")
    print(f"   at y_p: A1 = {cf.A1:.6f} B1 = {cf.B1:.6f} B1 - A1 = {cf.B1 - cf.A1:.6f} k_R = {cf.k_right():.6f} Gamma_y = {Gy:.6f}")
    print(f"   formula dL/dy = A1 Gamma_y / (2 k_R (B1 - A1)) = {slope:.4f}   (AB D1: 40.3; |rel| = {abs(slope / 40.3 - 1):.4f})")
    w1 = D.WF(y0 + 1e-4, 0.005, 0.5, w0=w0)
    Ld = w1.e["L"] / 1e-4 if w1.on else float("nan")
    print(f"   direct L(y_p + 1e-4)/1e-4 = {Ld:.4f}  (formula vs direct |rel| = {abs(Ld / slope - 1):.4f})")


def ad1():
    r = 0.5
    print("AD1: Gamma along the root curve n_x^J(y), r = 0.5")
    res = {}
    def at(y):
        nx = D.root_nx(y, r, 0.0025, 0.006, log=print)
        wf = D.WF(y, nx, r, jsearch=True)
        print(f"   y = {y:.6f}: n_x^J = {nx:.8f}  " + wf.line())
        print(f"   AD0c [y = {y:.6f}] J - delta(w_f) = {wf.J - wf.dm:+.3e}")
        res[y] = (nx, wf.on, wf.G)
        return wf.on
    grid = [1.0, 0.99, 0.98, 0.97, 0.96, 0.95]
    ons = [at(y) for y in grid]
    ch = [i for i in range(1, len(grid)) if ons[i] != ons[i - 1]]
    print(f"   grid verdicts: {list(zip(grid, ons))}; sign changes: {len(ch)}")
    if len(ch) >= 1:
        i = ch[0]; hi, lo = grid[i - 1], grid[i]
        while hi - lo > 1e-3:
            m = 0.5 * (lo + hi)
            if at(m) == ons[i - 1]: hi = m
            else: lo = m
        ye = 0.5 * (lo + hi)
        print(f"   y_e = {ye:.5f} (bracket [{lo:.5f}, {hi:.5f}])")
        print(f"   AD1 verdict inputs: y_e = {ye:.5f}, sign changes on grid = {len(ch)}, plateau at y = 1: {ons[0]}")


def ad2():
    print("AD2: y_p(nb) at r = 0.5")
    out = []
    w0 = None
    for nb in (2e-4, 5e-4, 1e-3, 2e-3, 5e-3, 0.01, 0.03, 0.1):
        print(f" nb = {nb}")
        yp, rows, wf1, reapp = D.yp_scan(nb, 0.5, YGRID, w0=w0)
        w0 = wf1.ws
        out.append((nb, yp, rows[0][1], reapp))
    print("   summary:")
    for nb, yp, on1, reapp in out:
        print(f"   nb = {nb:<7g} plateau at y = 1: {on1}  y_p = {yp if yp is None else f'{yp:.5f}'}  reappearance: {reapp if reapp else 'none'}")
    yps = [t[1] for t in out]
    dec = all(yps[i] is not None and yps[i + 1] is not None and yps[i + 1] < yps[i] for i in range(len(yps) - 1))
    viol = [(out[i][0], out[i + 1][0], yps[i + 1] - yps[i]) for i in range(len(yps) - 1)
            if yps[i] is not None and yps[i + 1] is not None and yps[i + 1] >= yps[i]]
    print(f"   AD2 verdict inputs: y_p(0.03) = {yps[6]}, strictly decreasing: {dec}, violations: {viol}")


def ad3():
    print("AD3: y_p(nb = 1) at r = 0.5")
    yp, rows, wf1, reapp = D.yp_scan(1.0, 0.5, YGRID)
    print(f"   AD3 verdict inputs: y_p(1) = {yp}, plateau at y = 1: {rows[0][1]}, reappearance: {reapp if reapp else 'none'}")
    if yp is not None:
        jcheck(yp - 2e-4, 1.0, 0.5, wf1.ws, "y_p(1) - 2e-4"); jcheck(yp + 2e-4, 1.0, 0.5, wf1.ws, "y_p(1) + 2e-4")


def ad4():
    print("AD4: nb_p(0.75), y = 1")
    nbp, wl, wh = D.nbp(0.75, 5e-5, 1e-3)
    if nbp:
        wa = D.WF(1.0, nbp * (1 - 1e-3), 0.75, w0=wl.ws); wb = D.WF(1.0, nbp * (1 + 1e-3), 0.75, w0=wh.ws)
        print("   below " + wa.line()); print("   above " + wb.line())
        print(f"   AD4 verdict inputs: nb_p(0.75) = {nbp:.6e}; at the exit k_R = {wb.cf.k_right():.6f} B1 - A1 = {wb.cf.B1 - wb.cf.A1:+.6f} "
              f"Gamma below/above = {wa.G:+.3e}/{wb.G:+.3e}")
        jcheck(1.0, nbp * 0.99, 0.75, wl.ws, "nb_p(0.75)*0.99"); jcheck(1.0, nbp * 1.01, 0.75, wh.ws, "nb_p(0.75)*1.01")
    # single sign change: coarse scan
    print("   coarse scan of existence on [5e-5, 1e-3]:")
    for nb in (5e-5, 7e-5, 1e-4, 1.5e-4, 2e-4, 3e-4, 5e-4, 7e-4, 1e-3):
        wf = D.WF(1.0, nb, 0.75); print("    " + wf.line())


def ad5():
    print("AD5: r = 0.25, y = 1, small nb")
    for nb in (5e-5, 1e-5, 3e-6):
        wf = D.WF(1.0, nb, 0.25, jsearch=True)
        print("  ", wf.line())
        phys = A.physical(wf.pt.XA, wf.ws)
        print(f"   nb = {nb:.0e}: plateau {'EXISTS' if wf.on else 'absent'}; w_f physical: {phys}, |w_f| = {np.linalg.norm(wf.ws):.4e}")


if __name__ == "__main__":
    sec = sys.argv[1]
    print(f"adscore.py {sec}  start {datetime.datetime.now(datetime.UTC).strftime('%Y-%m-%d %H:%M:%S')} UTC")
    dict(checks=checks, ad1=ad1, ad2=ad2, ad3=ad3, ad4=ad4, ad5=ad5)[sec]()
    print(f"done in {time.time() - T0:.1f} s")
