"""
Addendum K, unregistered diagnostics E1-E4 (written after K1-K7 were scored).
python3 kdiag.py <part>   part in: E1, E2, E3
E1  the heterodyne gain's noise threshold nbar_c (H model) and the linear coefficient of delta_het - I0 at x -> 0
E2  the heterodyne key's y-threshold y0 (I model, eta*_empty) from the same linear coefficient; gain just above y0
E3  heterodyne key vs quantum key: threshold gains at y = 0.03, 0.3, 1 (I model, nbar = 1)
"""
import sys, time
import mpmath as mp
import kcore as k

PART = sys.argv[1]
T0 = time.time()
mp.mp.dps = 30


def hr(t): print("\n" + "=" * 78 + f"\n{t}\n" + "=" * 78, flush=True)


XG = [mp.mpf(v) for v in ("0", "1e-4", "1e-3", "3e-3", "0.01")] + [mp.mpf(i) / 40 for i in range(1, 41)]


def minx(fn, tol=mp.mpf("1e-10")):
    vals = [fn(x) for x in XG]
    i = min(range(len(XG)), key=lambda j: vals[j])
    v, xm = k.golden(fn, XG[max(i - 1, 0)], XG[min(i + 1, len(XG) - 1)], tol)
    for j in (0, len(XG) - 1):
        if vals[j] <= v: v, xm = vals[j], XG[j]
    return v, xm


if PART == "E1":
    hr("E1 H model: slope a_het = d(delta_het - I0)/dw at w -> 0, eta = eta*_empty(nbar)")
    h = mp.mpf("1e-12")

    def slope(nb):
        e0 = k.H_eta_empty(nb)
        x = h / (1 - e0)
        return (k.H_delta_M(e0, x, nb) - k.H_I0(e0, nb)) / h, e0
    for nb in ("0", "0.01", "0.05", "0.1", "0.15", "0.2", "0.3", "1"):
        a, e0 = slope(mp.mpf(nb))
        print(f"  nbar {nb:>5}: eta*_empty {mp.nstr(e0, 8)}  a_het {mp.nstr(a, 8)}")
    nbc = k.root_bisect(lambda nb: slope(nb)[0], mp.mpf("0.05"), mp.mpf("0.3"), mp.mpf("1e-12"))
    print(f"  a_het = 0 at nbar_c = {mp.nstr(nbc, 10)}")
    print("  G_het near nbar_c (direct thresholds):")
    for f in ("0.8", "0.9", "0.95", "0.99", "1.01", "1.05"):
        nb = nbc * mp.mpf(f)
        e0 = k.H_eta_empty(nb)
        es = k.H_eta_star(lambda e: minx(lambda x: k.H_delta_M(e, x, nb))[0], e0 * (1 - mp.mpf("1e-9")), mp.mpf("1e-16"))
        print(f"    nbar = {f} nbar_c: G_het {mp.nstr(es / e0 - 1, 6)}  x* {mp.nstr(minx(lambda x: k.H_delta_M(es, x, nb))[1], 5)}"
              f"   [{time.time() - T0:.0f}s]", flush=True)

if PART == "E2":
    hr("E2 I model: heterodyne-key slope b(y) = d(delta_het - I0)/dw at w -> 0, eta = eta*_empty; y0 where b = 0")
    h = mp.mpf("1e-12")
    for nb in ("0.5", "1", "2"):
        nbm = mp.mpf(nb)
        e0 = k.root_bisect(lambda e: k.I_I0(e, nbm) - k.EPS, mp.mpf("1e-4"), mp.mpf("0.99"), mp.mpf("1e-22"))
        b = lambda y: (k.I_delta_het(e0, h / (1 - e0), y, nbm) - k.I_I0(e0, nbm)) / h
        y0 = k.root_bisect(b, mp.mpf("0.001"), mp.mpf("0.5"), mp.mpf("1e-12"))
        print(f"  nbar {nb}: b(0) = {mp.nstr(b(0), 7)}  b(1) = {mp.nstr(b(1), 7)}  y0 = {mp.nstr(y0, 8)}")
        for dy in ("0.01", "0.02", "0.04", "0.08"):
            y = y0 + mp.mpf(dy)
            v, xm = minx(lambda x: k.I_delta_het(e0, x, y, nbm), mp.mpf("1e-12"))
            print(f"     y0 + {dy}: gain eps - m_het = {mp.nstr(k.EPS - v, 6)}  x* {mp.nstr(xm, 5)}")
        v, xm = minx(lambda x: k.I_delta_het(e0, x, y0 - mp.mpf("0.01"), nbm), mp.mpf("1e-12"))
        print(f"     y0 - 0.01: gain {mp.nstr(k.EPS - v, 4)}  x* {mp.nstr(xm, 4)}   [{time.time() - T0:.0f}s]", flush=True)

if PART == "E3":
    hr("E3 I model, nbar = 1: threshold ratio eta*_any/eta*_empty with a heterodyne key vs the quantum key")
    nbm = mp.mpf(1)
    e0 = k.root_bisect(lambda e: k.I_I0(e, nbm) - k.EPS, mp.mpf("1e-4"), mp.mpf("0.99"), mp.mpf("1e-20"))
    for y in ("0.03", "0.3", "1"):
        ym = mp.mpf(y)
        row = []
        for name, fn in (("het", k.I_delta_het), ("quantum", k.I_delta_q)):
            mf = lambda e: minx(lambda x: fn(e, x, ym, nbm), mp.mpf("1e-8"))[0]
            es = k.H_eta_star(mf, e0 * (1 - mp.mpf("1e-9")), mp.mpf("1e-10"))
            row.append(f"{name} {mp.nstr(es / e0, 6)} (x* {mp.nstr(minx(lambda x: fn(es, x, ym, nbm))[1], 4)})")
        print(f"  y {y}: " + "   ".join(row) + f"   [{time.time() - T0:.0f}s]", flush=True)
    print("  (I, I0a: quantum y = 1 at nbar 1 gave eta*_any 0.3012, ratio 3.156)")

print(f"\n[{PART} done in {time.time() - T0:.1f}s]")
