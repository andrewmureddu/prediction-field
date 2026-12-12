"""Batch W diagnostics (unregistered; written after W1-W5 were scored).
D1: wcore at the independent check's points (eps = 1, 3; delta = 1e-6), for a digit-by-digit comparison.
D2: the residual R(k) against k ln^2(1/k) across delta = 1e-4 ... 1e-12 at eps = 0.05, 1, 3 (next-order coefficient).
D3: fine scan of the dip D(r) at eps = 0.05 and 1: both local minima and the local maximum between them.
D4: where the four slope terms put the ln(1/k): T1 - T3 - T4 vs T2 at the root (eps = 0.05, delta = 1e-9).
"""
import sys, time
import mpmath as mp
import wcore as W
T0 = time.time(); sec = sys.argv[1]; ns = mp.nstr

if sec == "d1":
    mp.mp.dps = 90
    for eps in ["1", "3"]:
        p = W.law_point(eps, "1e-6")
        print(f"D1 eps={eps} delta=1e-6: k={ns(p['k'],14)} nb_q0={ns(p['nb'],14)} C={ns(p['C'],16)} (1-C)/k={ns(p['y'],12)} R={ns(p['R'],4)}")
elif sec == "d2":
    mp.mp.dps = 150
    for eps in ["0.05", "1", "3"]:
        for e in [4, 5, 6, 8, 10, 12]:
            p = W.law_point(eps, mp.mpf(10) ** -e)
            L = mp.log(1 / p["k"])
            print(f"D2 eps={eps} delta=1e-{e}: k={ns(p['k'],6)} R={ns(p['R'],6)} R/(k L^2)={ns(p['R']/(p['k']*L*L),6)} R/(k L)={ns(p['R']/(p['k']*L),6)}")
elif sec == "d3":
    mp.mp.dps = 30
    for eps, a, b in [("0.05", "0.0505", "0.6"), ("1", "0.325", "1.6")]:
        a, b = mp.mpf(a), mp.mpf(b)
        n = 110
        vals = [(a + (b - a) * i / n) for i in range(n + 1)]
        Ds = [W.dip(r, eps)[0] for r in vals]
        for i in range(1, n):
            if Ds[i] < Ds[i - 1] and Ds[i] < Ds[i + 1]: print(f"D3 eps={eps}: local min near r={ns(vals[i],5)} D={ns(Ds[i],7)}")
            if Ds[i] > Ds[i - 1] and Ds[i] > Ds[i + 1]: print(f"D3 eps={eps}: local max near r={ns(vals[i],5)} D={ns(Ds[i],7)}")
        print(f"D3 eps={eps}: D at ends {ns(Ds[0],6)} (r={ns(a,4)}), {ns(Ds[-1],6)} (r={ns(b,4)})")
elif sec == "d4":
    mp.mp.dps = 150
    rm = W.r_min("0.05")
    for e in [7, 9, 11]:
        r = rm * (1 + mp.mpf(10) ** -e)
        nb, k = W.nq0(r, "0.05")
        p, T1, T2, T3, T4 = W.bracket_terms(k, nb, r)
        N = p["N"]; L = mp.log(1 / k)
        print(f"D4 delta=1e-{e}: (T1-T3-T4)/(2Nk) = {ns((T1-T3-T4)/(2*N*k),10)}  T2/(2Nk) = {ns(T2/(2*N*k),10)}  "
              f"pred T2/(2Nk) = (1+N)^2/N... ; T2/(2 k N (1+N) ln(1/(k(1+N)))) = {ns(T2/(2*k*N*(1+N)*mp.log(1/(k*(1+N)))),10)}")
print(f"[{sec}] {time.time()-T0:.1f} s")
