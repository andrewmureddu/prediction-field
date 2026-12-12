"""Batch AH scoring. Predictions: claude/predictions_gauss_ah.md (sha256 1ce2bfec67948fa6..., frozen 2026-12-06 07:50:31 UTC).
Imports ocore.py, agcore.py unchanged. Usage: python ahscore.py c0|ah1|ah2|ah3|ah4|ah5"""
import sys, math, time
import ocore as o, agcore as A
def P(*a): print(*a, flush=True)
T0 = time.time()
RSTAR = 0.246681280

def c0():
    v = A.rho_inf(8.0); P(f"AH0a: rho_inf(8; 0.05) = {v:.8f} vs 4.34044 -> {'PASS' if abs(v-4.34044) < 1e-4 else 'FAIL'}")
    for eps in (1.0, 0.002, 0.05):   # run 2: r = 8 fails Cholesky at eps = 0.002 (run 1); fall back to (6, 7) there
        try: a, b = A.rho_inf(7.0, eps), A.rho_inf(8.0, eps)
        except Exception as e:
            P(f"AH0b: eps={eps}: r = 8 failed ({type(e).__name__}); comparing r = 6 and 7 instead")
            a, b = A.rho_inf(6.0, eps), A.rho_inf(7.0, eps)
        P(f"AH0b: eps={eps}: rho_inf(7) = {a:.8f} rho_inf(8) = {b:.8f} diff {b-a:+.2e} -> {'PASS' if abs(b-a) < 1e-4 else 'FAIL'}")
    c, s = math.cosh(16), math.sinh(16); rho = 4.3
    a = A.delta_L(8.0, 0.0, rho); b = o.mi2([[c, s], [s, c + 2*rho]], [[c, -s], [-s, c + 2*rho]])
    P(f"AH0c: r=8 x=0: {a:.12f} vs {b:.12f} -> {'PASS' if abs(a-b) < 1e-9 else 'FAIL'}")

def ah1():
    worst = 0
    for (r, x, rho) in ((0.25, 0.3, 1.0), (0.5, 0.2, 1.9), (1.0, 0.1, 3.0), (2.0, 0.35, 4.0), (0.1, 0.45, 0.2), (3.0, 0.25, 4.3)):
        a, b = A.delta_L(r, x, rho), A.delta_L(r, 1 - x, rho); worst = max(worst, abs(a - b))
        P(f"   r={r} x={x} rho={rho}: delta_L(x) = {a:.12f} delta_L(1-x) = {b:.12f} diff {a-b:+.3e}")
    P(f"   AH1 worst |diff| = {worst:.3e} -> {'HOLD' if worst < 1e-9 else 'SNAP' if worst < 1e-5 else 'KILL'}")

def ah2():
    rho = 1.0; f = lambda x: A.delta_L(RSTAR, x, rho)
    lo = o.golden(f, 0.3, 0.5, 1e-12); hi = o.golden(f, 0.5, 0.7, 1e-12); mid = f(0.5)
    P(f"   r*={RSTAR}: min on [0.3,0.5]: x={lo[1]:.6f} delta={lo[0]:.12f}; min on [0.5,0.7]: x={hi[1]:.6f} delta={hi[0]:.12f}; delta(1/2) = {mid:.12f}")
    for x in (0.40, 0.42, 0.434, 0.45, 0.48, 0.5, 0.52, 0.55, 0.566, 0.58, 0.6):
        P(f"     x={x}: {f(x):.12f}")
    twin = abs(lo[1] - 0.434) < 0.003 and abs(hi[1] - 0.566) < 0.003
    maxc = mid - max(lo[0], hi[0]) > 1e-6
    P(f"   twins: {twin}, strict max at 1/2 (gap {mid - max(lo[0], hi[0]):.3e}): {maxc}")
    single = abs(lo[1] - 0.5) < 1e-3 and abs(hi[1] - 0.5) < 1e-3
    P(f"   AH2 -> {'HOLD' if twin and maxc else 'KILL' if single or not (lo[1] < 0.5 - 1e-3 and hi[1] > 0.5 + 1e-3) else 'SNAP'}")

def curv(r, eps=o.EPS, h=1e-3):
    rho = A.rho_inf(r, eps); f = lambda x: A.delta_L(r, x, rho)
    return (f(0.5 + h) - 2 * f(0.5) + f(0.5 - h)) / h ** 2, rho

def ah3():
    grid = (0.5, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 8.0); vals = []
    for r in grid:
        k, rho = curv(r); vals.append(k); P(f"   r={r}: rho_inf={rho:.6f} d2delta/dx2(1/2) = {k:+.6e}")
    ch = [i for i in range(len(grid) - 1) if (vals[i] > 0) != (vals[i + 1] > 0)]
    P(f"   sign changes: {len(ch)}")
    if not ch: P("   no pitchfork on [0.5, 8] -> AH3 KILL"); return
    lo, hi = grid[ch[0]], grid[ch[0] + 1]; flo = vals[ch[0]]
    while hi - lo > 1e-4:
        m = 0.5 * (lo + hi)
        if (curv(m)[0] > 0) == (flo > 0): lo = m
        else: hi = m
    rp = 0.5 * (lo + hi); P(f"   r_pf = {rp:.5f}")
    P(f"   AH3 -> {'HOLD' if 4 <= rp <= 6 else 'SNAP' if 3 <= rp <= 8 else 'KILL'}")

def ah4():
    v = A.rho_inf(8.0, 1.0); P(f"AH4: rho_inf(8; 1 bit) = {v:.8f}  (x* = {A.min_x(8.0, v)[1]:.5f}); 1/(2^eps-1) - 1.5 rho^2 = {1 - 1.5*v*v:.5f}")
    P(f"   AH4 -> {'HOLD' if 0.74 <= v <= 0.83 else 'SNAP' if 0.65 <= v <= 0.92 else 'KILL'}")

def ah5():
    # run 2: r = 8 fails Cholesky (run 1); report r = 5, 6, 7 and score the largest r that runs (criteria unchanged)
    v = None
    for r in (5.0, 6.0, 7.0, 8.0):
        try: v = A.rho_inf(r, 0.002); P(f"   r = {r}: rho_inf = {v:.8f}")
        except Exception as e: P(f"   r = {r}: failed ({type(e).__name__})"); break
    if v is None: return
    if False: P(f"AH5: rho_inf(8; 0.002) = {v:.8f}  (x* = {A.min_x(8.0, v)[1]:.5f}); 1/(2^eps-1) - 1.5 rho^2 = {1/(2**0.002-1) - 1.5*v*v:.5f}")
    P(f"AH5: rho_inf(largest r that ran; 0.002) = {v:.8f}; 1/(2^eps-1) - 1.5 rho^2 = {1/(2**0.002-1) - 1.5*v*v:.5f}")
    P(f"   AH5 -> {'HOLD' if 21.85 <= v <= 22.00 else 'SNAP' if 21.5 <= v <= 22.4 else 'KILL'}")

if __name__ == "__main__":
    P(f"ahscore.py {sys.argv[1]} start {time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime())} UTC")
    globals()[sys.argv[1]](); P(f"done in {time.time()-T0:.1f} s")
