"""
Batch L, unregistered diagnostics E1-E3 (written after L1-L5 were scored).
python3 ldiag.py <part>   part in: E1, E2, E3
E1  direct heterodyne gains where the slope sign is the whole story: r = 1 (no threshold found) and r = 0.25 (positive slope in vacuum)
E2  the r-window of the threshold: r_lo where a_het(nbar = 0) = 0, r_hi where a_het(nbar -> infinity) = 0, and nbar_c(r) between
E3  I model: b(1) = 0 at nbar_1; region map of b(y) < 0 in (nbar, y); y0 at large nbar
"""
import sys, time
import mpmath as mp
import kcore as k
import lcore as L

PART = sys.argv[1]
T0 = time.time()
mp.mp.dps = 30
N = lambda v, d=8: mp.nstr(v, d)
def tm(): return f"[{time.time() - T0:.0f}s]"
def hr(t): print("\n" + "=" * 78 + f"\n{t}\n" + "=" * 78, flush=True)

XG = [mp.mpf(v) for v in ("0", "1e-4", "1e-3", "3e-3", "0.01")] + [mp.mpf(i) / 40 for i in range(1, 41)]


def minx(fn, tol=mp.mpf("1e-10")):
    vals = [fn(x) for x in XG]
    i = min(range(len(XG)), key=lambda j: vals[j])
    v, xm = k.golden(fn, XG[max(i - 1, 0)], XG[min(i + 1, len(XG) - 1)], tol)
    for j in (0, len(XG) - 1):
        if vals[j] <= v: v, xm = vals[j], XG[j]
    return v, xm


def Ghet(nb, r):
    e0 = L.H_eta_empty(nb, r)
    m0, x0 = minx(lambda x: k.H_delta_M(e0, x, nb, r=r))
    if m0 >= k.EPS - mp.mpf("1e-25"):
        return mp.mpf(0), x0, e0, m0
    es = k.H_eta_star(lambda e: minx(lambda x: k.H_delta_M(e, x, nb, r=r))[0], e0 * (1 - mp.mpf("1e-9")), mp.mpf("1e-14"))
    return es / e0 - 1, minx(lambda x: k.H_delta_M(es, x, nb, r=r))[1], e0, m0


if PART == "E1":
    hr("E1 direct G_het (H model)")
    for r, nbs in (("1", ("0", "1", "10", "100")), ("0.25", ("0", "0.1")), ("0.5", ("0",))):
        rm = mp.mpf(r)
        for nb in nbs:
            G, xs, e0, m0 = Ghet(mp.mpf(nb), rm)
            print(f"  r {r:>4} nbar {nb:>4}: eta*_empty {N(e0)}  min_x delta_het at eta*_empty - eps {N(m0 - k.EPS, 4)}  G_het {N(G, 6)}  x* {N(xs, 4)}  {tm()}", flush=True)
    hr("E1b quantum G at r = 1, nbar = 10, for scale")
    rm = mp.mpf(1); nb = mp.mpf(10); e0 = L.H_eta_empty(nb, rm)
    es = k.H_eta_star(lambda e: minx(lambda x: k.H_delta_q(e, x, nb, rm))[0], e0 * (1 - mp.mpf("1e-9")), mp.mpf("1e-12"))
    print(f"  quantum G(r 1, nbar 10) = {N(es / e0 - 1, 6)}  {tm()}")

if PART == "E2":
    hr("E2 the r-window: a_het at nbar = 0 and at nbar = 1e4 against r; nbar_c(r)")
    big = mp.mpf("1e4")
    for r in ("0.25", "0.3", "0.35", "0.4", "0.45", "0.5", "0.6", "0.7", "0.8", "0.9", "1"):
        rm = mp.mpf(r)
        a0 = L.H_a_cf(mp.mpf(0), rm)[0]; ab = L.H_a_cf(big, rm)[0]
        print(f"  r {r:>4}: a_het(0) {N(a0)}  a_het(1e4) {N(ab)}", flush=True)
    r_lo = k.root_bisect(lambda r: L.H_a_cf(mp.mpf(0), r)[0], mp.mpf("0.25"), mp.mpf("0.5"), mp.mpf("1e-10"))
    r_hi = k.root_bisect(lambda r: L.H_a_cf(big, r)[0], mp.mpf("0.5"), mp.mpf("1"), mp.mpf("1e-10"))
    print(f"  r_lo (a_het(0) = 0) = {N(r_lo, 10)}   r_hi (a_het(1e4) = 0) = {N(r_hi, 10)}  {tm()}", flush=True)
    grid = [mp.mpf(v) for v in ("0", "1e-3", "0.01", "0.03", "0.1", "0.3", "1", "3", "10", "30", "100", "1e3", "1e4")]
    for r in ("0.3", "0.4", "0.45", "0.5", "0.55", "0.6", "0.65"):
        rm = mp.mpf(r)
        vals = [(g_, L.H_a_cf(g_, rm)[0]) for g_ in grid]
        roots = [k.root_bisect(lambda nb: L.H_a_cf(nb, rm)[0], g1, g2, mp.mpf("1e-10"))
                 for (g1, v1), (g2, v2) in zip(vals, vals[1:]) if (v1 < 0) != (v2 < 0)]
        print(f"  r {r:>4}: nbar_c roots {[N(x, 8) for x in roots]}  {tm()}", flush=True)

if PART == "E3":
    hr("E3 I model: b(1) = 0 at nbar_1; sign map of the heterodyne-key slope; y0 at large nbar")
    b = lambda nb, y: L.I_slope_fd(L.I_eta_empty(nb), y, nb)
    n1 = k.root_bisect(lambda nb: b(nb, 1), mp.mpf("0.25"), mp.mpf("0.4"), mp.mpf("1e-10"))
    print(f"  b(1) = 0 at nbar_1 = {N(n1, 10)}", flush=True)
    for nb in ("0.005", "0.01", "0.02", "0.03"):
        nbm = mp.mpf(nb)
        print(f"  nbar {nb}: b(0) {N(b(nbm, 0))}  b(1) {N(b(nbm, 1))}", flush=True)
    for nb in ("2", "3", "5", "10", "30", "100", "1000"):
        nbm = mp.mpf(nb); e0 = L.I_eta_empty(nbm)
        b0, b1 = L.I_slope_fd(e0, 0, nbm), L.I_slope_fd(e0, 1, nbm)
        print(f"  nbar {nb:>5}: eta*_empty {N(e0)}  y0 {N(b0 / (b0 - b1))}  {tm()}", flush=True)
    yf = lambda nb: (lambda e0: (lambda b0, b1: b0 / (b0 - b1))(L.I_slope_fd(e0, 0, nb), L.I_slope_fd(e0, 1, nb)))(L.I_eta_empty(nb))
    v, xm = k.golden(yf, mp.mpf(1), mp.mpf(10), mp.mpf("1e-5"))
    print(f"  minimum of y0 on [1, 10]: y0 = {N(v)} at nbar = {N(xm, 6)}  {tm()}")

print(f"\n[{PART} done in {time.time() - T0:.1f}s]")

if PART == "E3b":
    hr("E3b I model: upper end of the heterodyne-key window, b(1) = 0 at large nbar (nbar_2)")
    b = lambda nb, y: L.I_slope_fd(L.I_eta_empty(nb), y, nb)
    for nb in ("100", "150", "200", "300"):
        print(f"  nbar {nb}: b(1) {N(b(mp.mpf(nb), 1))}", flush=True)
    n2 = k.root_bisect(lambda nb: b(nb, 1), mp.mpf(100), mp.mpf(1000), mp.mpf("1e-6"))
    print(f"  b(1) = 0 at nbar_2 = {N(n2, 8)}  {tm()}")
    print(f"\n[{PART} done in {time.time() - T0:.1f}s]")
