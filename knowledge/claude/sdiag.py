"""Batch S diagnostics (UNREGISTERED, written after S1-S5 were scored).
D1: is n_q0 = N (1 - eta*)/(2 - eta*) at every r, not just at large r?  (eta* = eta*_empty at n_q0)
D2: the approach C -> 1 near r_min.
D3: heterodyne threshold against the quantum one across r.
Usage: python3 sdiag.py [d1|d2|d3]
"""
import sys, time
import mpmath as mp
import score as S

T0 = time.time()
sec = sys.argv[1] if len(sys.argv) > 1 else "d1"
print(f"=== sdiag {sec} (unregistered) start {time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime())} UTC ===", flush=True)
n = lambda v, d=10: mp.nstr(v, d)


def bracket(kind, r, lo, hi, fac=10):
    a = mp.mpf(lo); sa = S.slope(kind, a, r)
    if sa >= 0: raise ValueError(f"slope at lo = {n(sa)} >= 0")
    while a < hi:
        b = a * fac; sb = S.slope(kind, b, r)
        if sb > 0: return a, b
        a, sa = b, sb
    raise ValueError("no sign change")


if sec == "d1":
    mp.mp.dps = 50
    print("r | N | n_q0 | eta*_0 | n_q0/N | F = (1-eta*)/(2-eta*) | (n_q0/N)/F | N (F - n_q0/N)")
    for r in ("0.0505", "0.055", "0.06", "0.08", "0.1", "0.15", "0.25", "0.5", "0.75", "1", "1.5", "2", "3", "4"):
        r = mp.mpf(r); N = mp.sinh(r) ** 2
        lo, hi = bracket("q", r, N * mp.mpf(10) ** -8, 2 * N, fac=2)
        nq = S.threshold("q", r, lo, hi)
        e0 = S.eta_empty(nq, r)
        F = (1 - e0) / (2 - e0)
        print(f"{n(r, 4)} | {n(N, 6)} | {n(nq)} | {n(e0)} | {n(nq / N)} | {n(F)} | {n(nq / N / F)} | {n(N * (F - nq / N), 6)}", flush=True)

elif sec == "d2":
    print("delta | C | 1 - C | (1 - C)/delta | 1 - eta*_0 | (1 - C)/(1 - eta*_0)")
    for d, dps in (("1e-2", 50), ("1e-3", 60), ("1e-4", 80), ("1e-5", 80), ("1e-6", 100), ("1e-7", 100)):
        mp.mp.dps = dps
        rm = S.r_min(); r = rm * (1 + mp.mpf(d)); N = mp.sinh(r) ** 2
        lo, hi = bracket("q", r, N * mp.mpf(10) ** -14, N)
        nq = S.threshold("q", r, lo, hi)
        e0 = S.eta_empty(nq, r); k = 1 - e0
        C = nq / (N * k)
        print(f"{d} | {n(C, 12)} | {n(1 - C, 6)} | {n((1 - C) / mp.mpf(d), 6)} | {n(k, 6)} | {n((1 - C) / k, 6)}", flush=True)

elif sec == "d3":
    mp.mp.dps = 50
    print("r | N | n_q0 | n_c^het | n_c^het/n_q0 | N (1 - ratio)")
    for r in ("0.5", "0.75", "1", "1.5", "2", "3", "4", "5"):
        r = mp.mpf(r); N = mp.sinh(r) ** 2
        lo, hi = bracket("q", r, N * mp.mpf(10) ** -6, 2 * N, fac=2)
        nq = S.threshold("q", r, lo, hi)
        try:
            lo, hi = bracket("het", r, N * mp.mpf(10) ** -6, 2 * N, fac=2)
            nh = S.threshold("het", r, lo, hi)
            print(f"{n(r, 3)} | {n(N, 6)} | {n(nq)} | {n(nh)} | {n(nh / nq)} | {n(N * (1 - nh / nq), 6)}", flush=True)
        except ValueError as e:
            print(f"{n(r, 3)} | {n(N, 6)} | {n(nq)} | het: {e}", flush=True)

print(f"=== {sec} done in {time.time() - T0:.1f} s ===")
