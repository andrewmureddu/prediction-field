"""
Batch N, unregistered diagnostics (written after N1-N5 were scored).
python3 ndiag.py <part>
D1  commuting-pair c scan at (1, 0.5) and (0.1, 1): is c = 1 the global best pair?
D2  delta_q vs delta_bell vs delta_hom along x at eta = eta*_empty, (n, y) = (1, 1): where does the record overtake?
D3  G_bell and G_q against y at n = 1 (y = 0.05, 0.1, 0.25, 0.5)
D4  the large-n law lam_1 (1 - y)/y at n = 1e3, 1e4; and N0c's ratio het/hom = 2a/(a+1), a = 2n + 1
"""
import sys, time
import numpy as np
import mpmath as mp
import kcore as k, lcore as L, mcore as M, ncore as N

PART = sys.argv[1]; T0 = time.time()
S = lambda v, d=8: mp.nstr(v, d)
def tm(): return f"[{time.time() - T0:.0f}s]"
def hr(t): print("\n" + "=" * 78 + f"\n{t}\n" + "=" * 78, flush=True)

if PART == "D1":
    mp.mp.dps = 30
    hr("D1 commuting pair (x_F - c x_R, p_F + p_R/c): slope against c")
    for nb, y in (("1", "0.5"), ("0.1", "1"), ("10", "0.25")):
        e0 = L.I_eta_empty(mp.mpf(nb)); A, VK, *_ = M.key_A(e0, mp.mpf(y), mp.mpf(nb))
        An, VKn = N.to_np(A), N.to_np(VK)
        cs = np.exp(np.linspace(-2, 2, 81)); v = [N.bell_slope(An, VKn, c) for c in cs]
        i = int(np.argmin(v))
        print(f"  n {nb} y {y}: grid best c {cs[i]:.4f} slope {v[i]:.8f};  c = 1: {N.bell_slope(An, VKn, 1):.8f};  "
              f"c = 0.5, 2: {N.bell_slope(An, VKn, .5):.6f}, {N.bell_slope(An, VKn, 2):.6f}  {tm()}", flush=True)

if PART == "D2":
    mp.mp.dps = 25
    hr("D2 n = 1, y = 1, eta = eta*_empty: delta - eps along x for q, bell, het, hom (theta optimised)")
    nb, y = mp.mpf(1), mp.mpf(1); e0 = L.I_eta_empty(nb)
    for xs in ("1e-6", "1e-4", "1e-3", "0.01", "0.03", "0.1", "0.2", "0.4", "0.7", "1"):
        x = mp.mpf(xs)
        dq = k.I_delta_q(e0, x, y, nb); db = N.d_bell(e0, x, y, nb); dh = k.I_delta_het(e0, x, y, nb)
        dm, th = k.golden(lambda t: N.d_hom(e0, x, y, nb, t), -mp.pi / 2, mp.pi / 2, mp.mpf("1e-6"))
        print(f"  x {xs:>5}: q {S(dq - k.EPS, 6)}  bell {S(db - k.EPS, 6)}  hom {S(dm - k.EPS, 6)}  het {S(dh - k.EPS, 6)}  "
              f"{'bell<q' if db < dq else 'q<bell'}  {tm()}", flush=True)

if PART == "D3":
    mp.mp.dps = 25
    hr("D3 n = 1: G_bell and G_q against y")
    for y in ("0.05", "0.1", "0.25", "0.5"):
        Gb = N.gain_I("bell", y, "1")[0]; Gq = N.gain_I("q", y, "1")[0]
        print(f"  y {y}: G_bell {S(Gb, 6)}  G_q {S(Gq, 6)}  {tm()}", flush=True)

if PART == "D4":
    mp.mp.dps = 30
    hr("D4 large-n law: lam_1 (1 - y)/y")
    for nb in ("1000", "10000"):
        for y in ("0.05", "0.25", "0.5", "0.75"):
            e0 = L.I_eta_empty(mp.mpf(nb)); A, VK, *_ = M.key_A(e0, mp.mpf(y), mp.mpf(nb))
            ev, _ = N.gen_eig(A, VK); ym = mp.mpf(y)
            print(f"  n {nb} y {y}: lam_1 {S(ev[0], 8)}  lam_1 (1-y)/y {S(ev[0] * (1 - ym) / ym, 8)}  {tm()}", flush=True)
    hr("D4b N0c ratio: heterodyne/x-homodyne slope at y = 0 vs 2a/(a+1)")
    for nb in ("0.01", "0.1", "1"):
        nbm = mp.mpf(nb); e0 = L.I_eta_empty(nbm); A, VK, V, I0, h = M.key_A(e0, 0, nbm)
        bhet = (k.I_delta_het(e0, h / (1 - e0), 0, nbm) - I0) / h; a = 2 * nbm + 1
        print(f"  n {nb}: ratio {S(bhet / (A[0, 0] / VK[0, 0]), 12)}  2a/(a+1) {S(2 * a / (a + 1), 12)}")

print(f"\n[{PART} done in {time.time() - T0:.1f}s]")
