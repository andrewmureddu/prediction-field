"""Batch AB diagnostics (UNREGISTERED; written after AB1-AB5 were scored). python abdiag.py <d1|d2|d3>"""
import sys, time, math, datetime
import numpy as np
import ocore as o, aacore as A, abcore as C
T0 = time.time()

def cf_at(y, nb, r):
    es = o.gain("q", y, nb, r)["es"]
    pt, val, d, dm, ws = C.point_and_wstar(es, y, nb, r, log=None)
    return C.CF(es, y, nb, r, ws), val, dm

def d1():
    """the opening at r = 0.5, nb = 0.005: y_p to 1e-7, L(y) just above it, and where the left end crosses k = 1."""
    lo, hi = 0.975625, 0.975938
    while hi - lo > 1e-7:
        m = 0.5 * (lo + hi); e = cf_at(m, 0.005, 0.5)[0].ends()
        if e and e["xlen"] > 1e-9: hi = m
        else: lo = m
    yp = 0.5 * (lo + hi); print(f"   y_p = {yp:.8f} (bracket [{lo:.8f}, {hi:.8f}])")
    for dy in (1e-6, 3e-6, 1e-5, 3e-5, 1e-4, 3e-4, 1e-3, 1.5e-3, 1.7e-3, 2e-3, 3e-3, 0.01, 1 - yp):
        cf, val, dm = cf_at(yp + dy, 0.005, 0.5); e = cf.ends()
        print(f"   y_p + {dy:.1e}: L = {e['L']:.7f}  L/dy = {e['L'] / dy:.3f}  left: x = {e['xL']:.6f} k = {e['kL']:.6f} ({e['tL']})  right k = {e['kR']:.6f}  "
              f"slopes dsig/dx = {cf.B1:.5f} dk2/dx = {cf.A1:.5f}")

def d2():
    """does the y = 1 plateau collapse at small nb? (r = 0.5 and 1)"""
    for r, lo, hi in ((0.5, 1e-4, 1.5e-4), (1.0, 2e-5, 2e-3)):
        for nb in (lo, hi):
            e = cf_at(1.0, nb, r)[0].ends(); print(f"   r = {r} nb = {nb:.2e}: " + (f"plateau x in [{e['xL']:.6f}, 1], k in [{e['kL']:.6f}, {e['kR']:.6f}]" if e else "EMPTY"))
        el = cf_at(1.0, lo, r)[0].ends(); eh = cf_at(1.0, hi, r)[0].ends()
        if (el is None) != (eh is None):
            while hi / lo - 1 > 1e-3:
                m = math.sqrt(lo * hi); e = cf_at(1.0, m, r)[0].ends()
                if (e is None) == (el is None): lo = m
                else: hi = m
            print(f"   r = {r}: y = 1 plateau opens at nb_p = {math.sqrt(lo * hi):.5e}")

def d3():
    """n_B(r) by the closed form at r = 0.75, 1.0 (AA D2: 0.002018, 0.002276) and 0.375, 0.625, 0.875."""
    for r, lo, hi in ((0.375, 1e-4, 3e-3), (0.625, 5e-4, 3e-3), (0.75, 1e-3, 3e-3), (0.875, 1e-3, 3e-3), (1.0, 1e-3, 3e-3)):
        f = lambda nb: (lambda b: b[1] >= 0 and 0 <= b[0] <= 1)(cf_at(1.0, nb, r)[0].bell())
        if f(lo) == f(hi): print(f"   r = {r}: no change on [{lo}, {hi}]"); continue
        flo = f(lo)
        while hi / lo - 1 > 1e-4:
            m = math.sqrt(lo * hi)
            if f(m) == flo: lo = m
            else: hi = m
        print(f"   r = {r}: n_B = {math.sqrt(lo * hi):.6e}")

if __name__ == "__main__":
    sec = sys.argv[1]
    print(f"abdiag.py {sec} (UNREGISTERED)  start {datetime.datetime.now(datetime.UTC).strftime('%Y-%m-%d %H:%M:%S')} UTC")
    dict(d1=d1, d2=d2, d3=d3)[sec]()
    print(f"done in {time.time() - T0:.1f} s")
