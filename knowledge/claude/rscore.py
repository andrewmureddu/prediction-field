"""Batch R scoring: R0a-R0e and R1-R5. Usage: python3 rscore.py <section>  (checks | r1 | r2 | r3 | r45)
Predictions: claude/predictions_gauss_r.md (sha256 44ece5b7b6563ad5..., frozen 2026-11-27 07:51:21 UTC).
"""
import sys, time, math
import numpy as np
import ocore as o
import qcore as q
import rcore as R

sec = sys.argv[1]
T0 = time.time()
pr = lambda *a: print(*a, flush=True)
pr(f"=== rscore section {sec}  start {time.strftime('%H:%M:%S', time.gmtime())} UTC ===")


def loggrid(a, b, n):
    return [math.exp(math.log(a) + (math.log(b) - math.log(a)) * i / (n - 1)) for i in range(n)]


if sec == "checks":
    # R0a
    s, roots = q.nq0(0.5, loggrid(0.01, 1.0, 9))
    pr(f"R0a n_q0(0.5) roots = {roots}  (target 0.08627 +- 0.0003)")
    gh = q.gain_hom(0.005, 1.0, 0.5)
    pr(f"R0a G_hom(1, 0.005) = {gh['G']:.6e}  x* = {gh['x']}  c* = {math.tan(gh['th']):.4f}  (target 3.9404e-2 +- 1e-5)")
    # R0b
    rm = R.r_min()
    pr(f"R0b r_min = {rm:.10f}  sinh^2 r_min = {math.sinh(rm)**2:.8f}")
    for r in (0.06, 0.1):
        for nb in (0.001, 0.1):
            pr(f"R0b r = {r}, nb = {nb}: I0(1) = {o.I0(1.0, nb, r):.15f}  2h(sinh^2 r) = {2*R.h(math.sinh(r)**2):.15f}  diff = {o.I0(1.0, nb, r) - 2*R.h(math.sinh(r)**2):.2e}")
    for r in (0.045, 0.049):
        pr(f"R0b r = {r} (< r_min): I0(1 - 1e-12, nb=0.01) - eps = {o.I0(1 - 1e-12, 0.01, r) - o.EPS:.6f}  (negative: no root)")
    # R0c
    for r, lo, hi in ((0.5, 0.03, 0.3), (1.0, 0.2, 2.0)):
        s, roots = q.nq0(r, loggrid(lo, hi, 7))
        ns = R.nq0_slope(r, lo, hi)
        pr(f"R0c r = {r}: n_q0 (scan) = {roots}  n_q0 (slope zero) = {ns:.6f}  rel diff = {(ns - roots[0]) / roots[0]:.2e}")
    # R0e
    st = o.State(0.37, 0.8, 0.01, 1.0, 0.5); F = R.Full(0.37, 0.8, 0.01, 1.0, 0.5)
    pr(f"R0e het: d_het = {st.d_het():.15f}  d_gen(s=0) = {F.d_gen([0.7, 0.3, -0.2, 1.1, 0.0, 0.0]):.15f}")
    gb = o.gain("bell", 0.01, 1.0, 0.5)
    st = o.State(gb['es'], 1.0, 0.01, 1.0, 0.5); F = R.Full(gb['es'], 1.0, 0.01, 1.0, 0.5)
    a, b = st.d_pair(1.0), F.d_gen([math.pi / 4, 0, 0, 0, 6.0, -6.0])
    pr(f"R0e bell at eta*_bell = {gb['es']:.10f}: d_pair(1) = {a:.12f}  d_gen(Bell seed, s=6) = {b:.12f}  rel diff = {(b - a) / a:.2e}")

elif sec == "r1":
    r = 0.06
    grid = loggrid(1e-6, 1.0, 25)
    s, roots = q.nq0(r, grid)
    pr("R1 signs (qsign < 0 means holding F helps):")
    for n, v in zip(grid, s): pr(f"   nb = {n:.3e}  qsign = {v:+.4e}")
    pr(f"R1 r = {r}: sign changes = {len(roots)}, roots = {roots}")
    for rt in roots: pr(f"R1 n_q0/sinh^2 r = {rt / math.sinh(r)**2:.5f}  (sinh^2 r = {math.sinh(r)**2:.6f}, eta*_empty = {o.eta_empty(rt, r):.6f})")

elif sec == "r2":
    r = 3.0
    grid = loggrid(1e-3, 1e4, 22)
    s, roots = q.nq0(r, grid)
    pr("R2 signs:")
    for n, v in zip(grid, s): pr(f"   nb = {n:.3e}  qsign = {v:+.4e}")
    pr(f"R2 r = {r}: sign changes = {len(roots)}, roots = {roots}")
    for rt in roots: pr(f"R2 n_q0/sinh^2 r = {rt / math.sinh(r)**2:.5f}  (sinh^2 r = {math.sinh(r)**2:.4f}, eta*_empty = {o.eta_empty(rt, r):.6e})")

elif sec == "r3":
    w = R.weak_limit(1.0, 0.5)
    pr(f"R3 lim G_hom/y = {w['lim']:.6f}  kappa* = {w['kappa']:.6f}  x* = {w['x']:.6f}")
    pr(f"R3 details: s* = {w['s']:.6e}  eta*_empty = {w['e0']:.12f}  I0' = {w['dI']:.8f}  a = {w['a']:.6e}  b = {w['b']:.6e}  c = {w['c']:.6e}")
    for x in (0.5, 0.8, 0.9, 0.95, 1.0):
        sv, u, a, b, c = R.weak_s(w['e0'], x, 1.0, 0.5)
        pr(f"   x = {x}: s* = {sv:.6e}  kappa = {1/u:.5f}")
    # R0d
    for y in (1e-3, 1e-4):
        gh = q.gain_hom(y, 1.0, 0.5)
        c = math.tan(gh['th'])
        pr(f"R0d y = {y:g}: G_hom/y = {gh['G']/y:.6f}  kappa = c*sqrt(y) = {c*math.sqrt(y):.5f}  x* = {gh['x']}  rel diff to lim = {(gh['G']/y - w['lim'])/w['lim']:.2e}")

elif sec == "r45":
    r = 0.5
    # R4
    y, nb = 0.01, 0.03
    gp = o.gain("pair", y, nb, r); gt = o.gain("het", y, nb, r); gm = q.gain_hom(y, nb, r); gqq = o.gain("q", y, nb, r)
    Gcl = max(gp['G'], gt['G'], gm['G'])
    pr(f"R4 (nb, y) = ({nb}, {y}): G_pair = {gp['G']:.6f} (c* = {gp['c']:.4f}, x* = {gp['x']:.4f})  G_het = {gt['G']:.6f}  G_hom = {gm['G']:.6f}  G_q = {gqq['G']:.6f}")
    t = time.time()
    gg = R.gain_gen(y, nb, r, eta_hint=gp['e0'] * (1 + 1.05 * Gcl))
    pr(f"R4 G_gen = {gg['G']:.6f}  G_gen/G_cl = {gg['G']/Gcl:.5f}  x* = {gg['x']:.5f}  seed p* = {[round(v, 5) for v in gg['p']]}  ({time.time()-t:.0f} s)")
    # R5
    for (nb, y, extra) in ((0.03, 0.01, [gg['z']]), (0.06, 0.001, [gg['z']])):
        gqq = o.gain("q", y, nb, r)
        es = gqq['es']
        t = time.time()
        v, x, p, z = R.m_gen(es, y, nb, r, extra=extra)
        pr(f"R5 (nb, y) = ({nb}, {y}): G_q = {gqq['G']:.6f}  eta*_q = {es:.10f}  min delta_gen(eta*_q) = {v:.10f}  margin (delta - eps) = {v - o.EPS:+.4e}  x* = {x:.5f}  p* = {[round(t_, 5) for t_ in p]}  ({time.time()-t:.0f} s)")
        if nb == 0.06:
            gp = o.gain("pair", y, nb, r); gm = q.gain_hom(y, nb, r); gt = o.gain("het", y, nb, r)
            pr(f"R5 context ({nb}, {y}): G_pair = {gp['G']:.6f}  G_het = {gt['G']:.6f}  G_hom = {gm['G']:.6f}")
        np.save(f"r5_opt_{nb}_{y}.npy", np.array(list(z) + [es, v]))
    np.save("r4_opt.npy", np.array(list(gg['z']) + [gg['es'], gg['d']]))

pr(f"=== section {sec} done in {time.time() - T0:.1f} s ===")
