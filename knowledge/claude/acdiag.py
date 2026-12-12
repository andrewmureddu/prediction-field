"""Batch AC diagnostics (unregistered, written after AC1-AC5 were scored).
D1: d3 = lim N'^3 [n + 1/2 - rho_c N' + c1/N'] for Q, SC, het across eps; rational identification at eps = 2.
D2: the approach of N'e (is the next term 1/N'^5, i.e. no 1/N'^4?).
D3: the parity-reduced small-r question: how large is the even series' radius? (N'e at r = 2, 3, 4 vs the asymptote)
"""
import time
import mpmath as mp
import xcore as X
import accore as A

mp.mp.dps = 80
t0 = time.time()

print("== D1: d3 = lim N'*e(N') (Richardson over r = 7, 8 in 1/N'^2)")
for eps in ("1e-8", "0.05", "1", "2", "3", "5"):
    line = f"  eps={eps:5s}:"
    for model in ("Q", "SC", "het"):
        v = {}
        for r in (7, 8):
            n = A.thr(model, r, eps)
            e, Np = A.e_resid(n, r, eps, model)
            v[r] = (Np, Np * e)
        (Na, a), (Nb, b) = v[7], v[8]
        d3 = (Nb ** 2 * b - Na ** 2 * a) / (Nb ** 2 - Na ** 2)
        line += f"  {model}: {mp.nstr(d3, 14)}"
        if eps == "2":
            ident = mp.identify(d3, tol=mp.mpf(10) ** -14)
            line += f" [{ident}]"
    print(line)

print("== D2: approach of N'e (Q, eps = 1): (N'e - d3) * N'^2")
d = {}
for r in (5, 6, 7, 8):
    n = A.thr("Q", r, 1)
    e, Np = A.e_resid(n, r, 1, "Q")
    d[r] = (Np, Np * e)
d3 = (d[8][0] ** 2 * d[8][1] - d[7][0] ** 2 * d[7][1]) / (d[8][0] ** 2 - d[7][0] ** 2)
for r in (5, 6, 7):
    Np, v = d[r]
    print(f"  r={r}: N' = {mp.nstr(Np, 10)}  N'e = {mp.nstr(v, 16)}  (N'e - d3) N'^2 = {mp.nstr((v - d3) * Np ** 2, 10)}")

print("== D3: the series at small r (Q, eps = 0.05): exact n_q0 vs rho_c N' - 1/2 - c1/N' + d3/N'^3")
c1 = A.c1_inf("0.05", "Q")
v = {}
for r in (7, 8):
    n = A.thr("Q", r, "0.05"); e, Np = A.e_resid(n, r, "0.05", "Q"); v[r] = (Np, Np * e)
(Na, a), (Nb, b) = v[7], v[8]
d3 = (Nb ** 2 * b - Na ** 2 * a) / (Nb ** 2 - Na ** 2)
import wcore as W
for r in ("0.5", "1", "1.5", "2", "3", "4"):
    nb, k = W.nq0(mp.mpf(r), "0.05")
    Np = X.N_of(r) + mp.mpf(1) / 2
    s1 = X.rho_c("0.05") * Np - mp.mpf(1) / 2
    s2 = s1 - c1 / Np
    s3 = s2 + d3 / Np ** 3
    print(f"  r={r}: n_q0 = {mp.nstr(nb, 14)}  lead = {mp.nstr(s1, 10)}  +1/N' = {mp.nstr(s2, 12)}  +1/N'^3 = {mp.nstr(s3, 14)}  rel err = {mp.nstr((s3 - nb) / nb, 3)}")

print(f"[diag] time {time.time() - t0:.1f} s")
