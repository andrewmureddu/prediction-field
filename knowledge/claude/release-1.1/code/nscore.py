"""
Batch N scoring. python3 nscore.py <part> [args]
  N0      checks N0a-N0c
  N1      first-order grid: lam_1..lam_4, heterodyne b, bell slope, at 55 (n, y) points
  N2      b*_G (pure seeds, registered) and mixed seeds (unregistered), rho = b*_G/lam_1, bounds N0b
  G <kind> <n> <y>   finite-w gain for kind in q, hom, bell, het
  N5 <r>  one-mode records of F at n = 0: G_z for z in {1, 2, 4, 10, 100, 1e4, 1e-10 (x-homodyne)}
"""
import sys, time
import numpy as np
import mpmath as mp
import kcore as k, lcore as L, mcore as M, ncore as N

PART = sys.argv[1]
T0 = time.time()
S = lambda v, d=8: mp.nstr(v, d)
def tm(): return f"[{time.time() - T0:.0f}s]"
def hr(t): print("\n" + "=" * 78 + f"\n{t}\n" + "=" * 78, flush=True)

NB = ["0.01", "0.03", "0.1", "0.3", "1", "3", "10", "30", "100", "300", "1000"]
YS = ["0.05", "0.1", "0.25", "0.5", "1"]


def first_order(nb, y):
    nbm, ym = mp.mpf(nb), mp.mpf(y)
    e0 = L.I_eta_empty(nbm)
    A, VK, V, I0, h = M.key_A(e0, ym, nbm)
    ev, vec = N.gen_eig(A, VK)
    bhet = (k.I_delta_het(e0, h / (1 - e0), ym, nbm) - I0) / h
    return e0, A, VK, ev, vec, bhet


if PART == "N0":
    mp.mp.dps = 30
    hr("N0a lam_1 vs direct theta search of the finite-differenced homodyne slope, n = 0.1, y = 0.5")
    e0, A, VK, ev, vec, bhet = first_order("0.1", "0.5")
    hh = mp.mpf("1e-12"); nbm, ym = mp.mpf("0.1"), mp.mpf("0.5")
    V = M.I_full(e0, hh / (1 - e0), ym, nbm); I0 = k.I_I0(e0, nbm)
    sl = lambda th: (M.I_delta_quad(V, [mp.cos(th), 0, -mp.sin(th), 0])[0] - I0) / hh
    bmin, thb = k.golden(sl, mp.mpf(0), mp.pi / 2, mp.mpf("1e-10"))
    print(f"  lam = {[S(e) for e in ev]}")
    print(f"  direct min over th: {S(bmin, 10)} at tan th = {S(mp.tan(thb), 8)};  |lam_1 - direct| = {S(abs(ev[0] - bmin), 3)} (tol 1e-4; M E1 -0.328382)")
    for i in (0, 1):
        v = vec[i]; nv = mp.sqrt(sum(v[j] ** 2 for j in range(4)))
        xs = mp.sqrt(v[0] ** 2 + v[2] ** 2) / nv; ps = mp.sqrt(v[1] ** 2 + v[3] ** 2) / nv
        print(f"  eigvec {i + 1}: (x_F, p_F, x_R, p_R) = {[S(v[j] / nv, 6) for j in range(4)]}  min(x-part, p-part) = {S(min(xs, ps), 3)} (tol 1e-8)"
              f"  c = -v_R/v_F = {S(-(v[2] if xs > ps else v[3]) / (v[0] if xs > ps else v[1]), 6)}")
    print(f"  {tm()}")
    hr("N0c y = 0: x_F homodyne slope vs heterodyne b(0)")
    for nb in ("0.01", "0.1", "1"):
        e0, A, VK, ev, vec, bhet = first_order(nb, "0")
        bx = A[0, 0] / VK[0, 0]
        print(f"  n {nb}: x_F homodyne {S(bx, 12)}  heterodyne {S(bhet, 12)}  diff {S(abs(bx - bhet), 3)} (tol 1e-8)  R-block max|A| {S(max(abs(A[i, j]) for i in (2, 3) for j in range(4)), 3)}  {tm()}")

if PART == "N1":
    mp.mp.dps = 30
    nbs = sys.argv[2].split(",") if len(sys.argv) > 2 else NB
    hr("N1 first-order map: generalized eigenvalues of (A, V_K), heterodyne slope, bell slope")
    for nb in nbs:
        for y in YS:
            e0, A, VK, ev, vec, bhet = first_order(nb, y)
            An, VKn = N.to_np(A), N.to_np(VK)
            bb = N.bell_slope(An, VKn)
            v = vec[0]; c = -(v[2] / v[0]) if abs(v[0]) > abs(v[1]) else -(v[3] / v[1])
            print(f"  n {nb:>5} y {y:>4}: eta0 {S(e0, 6)}  lam {', '.join(S(e, 6) for e in ev)}  c {S(c, 5)}  "
                  f"het {S(bhet, 6)}  bell {bb:.6f}  lam1<0 {'YES' if ev[0] < 0 else 'NO'}  {tm()}", flush=True)

if PART == "N2":
    mp.mp.dps = 30
    hr("N2 best Gaussian readout at first order: b*_G over pure seeds; rho = b*_G/lam_1")
    for nb, y in (("0.1", "1"), ("1", "1"), ("1", "0.5"), ("10", "1")):
        e0, A, VK, ev, vec, bhet = first_order(nb, y)
        An, VKn = N.to_np(A), N.to_np(VK)
        bp, pp = N.bstar(An, VKn, nstart=120)
        bm, pm = N.bstar(An, VKn, nstart=40, mixed=True, seed=7)
        neg = sum(e for e in ev if e < 0)
        bb = N.bell_slope(An, VKn)
        # best commuting pair (x_F - c x_R, p_F + p_R / c)
        from scipy.optimize import minimize_scalar
        rc = minimize_scalar(lambda lc: N.bell_slope(An, VKn, np.exp(lc)), bounds=(-3, 3), method="bounded")
        sp = N.sigma_pure(pp); sq = np.linalg.eigvalsh(sp)
        print(f"  n {nb} y {y}: lam_1 {S(ev[0], 8)}  sum neg lam {S(neg, 8)}  b*_G(pure) {bp:.8f}  rho {bp / float(ev[0]):.5f}  "
              f"in [sum neg, lam_1]: {float(neg) - 1e-9 <= bp <= float(ev[0]) + 1e-9}", flush=True)
        print(f"      bell(c=1) {bb:.8f} (rho {bb / float(ev[0]):.5f});  best commuting pair c = {np.exp(rc.x):.5f}: {rc.fun:.8f} (rho {rc.fun / float(ev[0]):.5f})")
        print(f"      optimal pure seed eigenvalues {np.round(sq, 6)}  [unregistered] mixed seeds b* {bm:.8f} (rho {bm / float(ev[0]):.5f})  {tm()}", flush=True)

if PART == "G":
    mp.mp.dps = 25
    kind, nb, y = sys.argv[2], sys.argv[3], sys.argv[4]
    G, e0, es, mm = N.gain_I(kind, y, nb)
    print(f"  G {kind:>4} n {nb:>4} y {y:>4}: eta*_empty {S(e0, 8)}  eta* {S(es, 8)}  G {S(G, 7)}  argmin at eta* (x or x,th) {S(mm[1], 5)}  {tm()}", flush=True)

if PART == "N5":
    mp.mp.dps = 30
    r = sys.argv[2]
    hr(f"N5 one-mode Gaussian records of F at n = 0, r = {r}: seed diag(z, 1/z)")
    out = []
    for z in ("1", "2", "4", "10", "100", "1e4", "1e-10"):
        G, x, e0 = N.gain_H0_z(r, z)
        out.append((z, G))
        print(f"  r {r} z {z:>5}: G_z {S(G, 10)}  x* {S(x, 6)}  {tm()}", flush=True)
    Gh = out[0][1]
    worst = max((G - Gh) / Gh for z, G in out[1:])
    print(f"  r {r}: max_z (G_z - G_het)/G_het = {S(worst, 4)}  (HOLD needs <= 1e-4)")

print(f"\n[{PART} {' '.join(sys.argv[2:])} done in {time.time() - T0:.1f}s]")
