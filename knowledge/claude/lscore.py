"""
Batch L: checks L0a-L0c and lines L1-L5. Predictions: claude/predictions_gauss_l.md
(sha256 37fc11734cad519f..., frozen 2026-11-22 03:50 UTC).
python3 lscore.py <part>   part in: checks, L12, L345
"""
import sys, time
import mpmath as mp
import kcore as k
import lcore as L

PART = sys.argv[1]
T0 = time.time()
mp.mp.dps = 40
N = lambda v, d=10: mp.nstr(v, d)


def hr(t): print("\n" + "=" * 78 + f"\n{t}\n" + "=" * 78, flush=True)


def tm(): return f"[{time.time() - T0:.0f}s]"


def scan_root(fn, grid):
    vals = [(g, fn(g)) for g in grid]
    roots = []
    for (g1, v1), (g2, v2) in zip(vals, vals[1:]):
        if (v1 < 0) != (v2 < 0):
            roots.append(k.root_bisect(fn, g1, g2, mp.mpf("1e-12")))
    return vals, roots


if PART == "checks":
    hr("L0a H model: slope of any Gaussian record of F against heterodyne (finite difference, w = 1e-12)")
    for nb in ("0.1", "1"):
        nbm = mp.mpf(nb); e0 = L.H_eta_empty(nbm)
        ah = L.H_slope_fd(e0, nbm)
        print(f"  nbar {nb}: eta*_empty {N(e0)}  a_het {N(ah, 14)}")
        worst = mp.mpf(0)
        for z in ("1e-3", "0.1", "1", "10", "1e3"):
            for th in ("0", "0.3", "1.1"):
                a = L.H_slope_sigma(e0, nbm, L.seed(mp.mpf(z), mp.mpf(th)))
                rel = abs(a / ah - 1); worst = max(worst, rel)
                print(f"    pure seed z {z:>5} theta {th:>3}: a {N(a, 14)}  rel diff {N(rel, 3)}")
        print(f"    worst relative difference over 15 pure seeds: {N(worst, 3)}  (registered: <= 1e-8)")
        for tau in ("1", "3"):
            a = L.H_slope_sigma(e0, nbm, L.seed(1, 0, mp.mpf(tau)))
            print(f"    noisy heterodyne tau {tau}: a/a_het {N(a / ah, 12)}  expected 2/(2+tau) = {N(2 / (2 + mp.mpf(tau)), 12)}")
        print(f"    {tm()}", flush=True)

    hr("L0b I model: b(y) linear in y; y0 = b(0)/(b(0) - b(1))")
    Kref = {"0.5": "0.2537", "1": "0.1658563", "2": "0.1500"}
    for nb in ("0.5", "1", "2"):
        nbm = mp.mpf(nb); e0 = L.I_eta_empty(nbm)
        b0, bh, b1 = (L.I_slope_fd(e0, mp.mpf(y), nbm) for y in ("0", "0.5", "1"))
        bq = L.I_slope_fd(e0, mp.mpf("0.25"), nbm)
        y0 = b0 / (b0 - b1)
        print(f"  nbar {nb}: eta*_empty {N(e0)}  b0 {N(b0, 12)}  b(1/2) {N(bh, 12)}  b1 {N(b1, 12)}")
        print(f"     b(1/2) - (b0+b1)/2 = {N(bh - (b0 + b1) / 2, 3)}   b(1/4) - (3b0+b1)/4 = {N(bq - (3 * b0 + b1) / 4, 3)}")
        print(f"     y0 formula {N(y0, 10)}   (K E2 root: {Kref[nb]})   b(y0) direct {N(L.I_slope_fd(e0, y0, nbm), 3)}  {tm()}", flush=True)

    hr("L0c closed-form a_het against finite difference (H model, r = 0.5); root n_c")
    for nb in ("0", "0.01", "0.05", "0.1", "0.15", "0.2", "0.3", "1"):
        nbm = mp.mpf(nb); e0 = L.H_eta_empty(nbm)
        cf, fd = L.H_slope_cf(e0, nbm), L.H_slope_fd(e0, nbm)
        print(f"  nbar {nb:>5}: closed form {N(cf, 12)}  finite diff {N(fd, 12)}  diff {N(cf - fd, 3)}")
    nbc = k.root_bisect(lambda nb: L.H_a_cf(nb)[0], mp.mpf("0.05"), mp.mpf("0.3"), mp.mpf("1e-14"))
    print(f"  closed-form root nbar_c = {N(nbc, 12)}   (K E1: 0.2092282)   {tm()}")

if PART == "L12":
    grid = [mp.mpf(v) for v in ("0", "0.01", "0.03", "0.1", "0.2", "0.3", "0.5", "0.8", "1", "1.5", "2", "3", "5", "10", "30", "100")]
    for r in ("0.5", "1", "0.25"):
        rm = mp.mpf(r)
        hr(f"r = {r}: closed-form a_het(nbar) at eta*_empty(nbar)")
        vals, roots = scan_root(lambda nb: L.H_a_cf(nb, rm)[0], grid)
        for g_, v in vals: print(f"  nbar {N(g_, 4):>6}: a_het {N(v, 10)}")
        print(f"  sign changes (roots) on the grid: {[N(x, 10) for x in roots]}")
        if roots:
            nc = roots[0]; e0 = L.H_eta_empty(nc, rm)
            print(f"  finite-difference slope at the root: {N(L.H_slope_fd(e0, nc, rm), 3)}  eta*_empty there {N(e0)}")
        print(f"  {tm()}", flush=True)

if PART == "L345":
    hr("L3 I model, record of F alone: b(0) against nbar; root nbar_c^I")
    grid = [mp.mpf(v) for v in ("0", "0.01", "0.02", "0.05", "0.1", "0.15", "0.2", "0.3", "0.4", "0.5")]
    b0f = lambda nb: L.I_slope_fd(L.I_eta_empty(nb), 0, nb)
    vals, roots = scan_root(b0f, grid)
    for g_, v in vals: print(f"  nbar {N(g_, 4):>5}: b(0) {N(v, 10)}")
    print(f"  roots: {[N(x, 10) for x in roots]}   (H model b at nbar 0: -0.00557631)  {tm()}", flush=True)
    nci = roots[0]

    hr("L4 y0(nbar) = b(0)/(b(0) - b(1)) between nbar_c^I and 1")

    def y0f(nb):
        e0 = L.I_eta_empty(nb)
        b0, b1 = L.I_slope_fd(e0, 0, nb), L.I_slope_fd(e0, 1, nb)
        return b0 / (b0 - b1), b0, b1
    ng = [nci * (1 + mp.mpf(f)) for f in ("0.01", "0.1", "0.3")] + [mp.mpf(v) for v in ("0.15", "0.2", "0.25", "0.3", "0.35", "0.4", "0.45", "0.5", "0.6", "0.7", "0.8", "1")]
    ng = sorted(set(x for x in ng if x > nci))
    rows = []
    for nb in ng:
        y0, b0, b1 = y0f(nb); rows.append((nb, y0, b1))
        print(f"  nbar {N(nb, 6):>8}: y0 {N(y0, 8)}  b0 {N(b0, 6)}  b1 {N(b1, 6)}")
    print(f"  b(1) < 0 at every grid point: {all(b1 < 0 for _, _, b1 in rows)}")
    i = max(range(len(rows)), key=lambda j: rows[j][1])
    lo, hi = rows[max(i - 1, 0)][0], rows[min(i + 1, len(rows) - 1)][0]
    v, xm = k.golden(lambda nb: -y0f(nb)[0], lo, hi, mp.mpf("1e-7"))
    print(f"  peak: y0_max = {N(-v, 8)} at nbar = {N(xm, 6)}   {tm()}", flush=True)

    hr("L5 y0 at nbar = 10")
    y0, b0, b1 = y0f(mp.mpf(10))
    print(f"  nbar 10: eta*_empty {N(L.I_eta_empty(mp.mpf(10)))}  b0 {N(b0, 8)}  b1 {N(b1, 8)}  y0 {N(y0, 8)}   {tm()}")

print(f"\n[{PART} done in {time.time() - T0:.1f}s]")
