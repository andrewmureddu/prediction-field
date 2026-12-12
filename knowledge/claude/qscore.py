"""Batch Q scoring. Usage: python3 qscore.py <section>  (sections: checks, q12, q3, q45)
Predictions: claude/predictions_gauss_q.md (sha256 6eb5fb778e47966c..., frozen 2026-11-24 07:50:31 UTC)."""
import sys, math, time
import ocore as o
import qcore as q

t0 = time.time()
sec = sys.argv[1]
NGRID = [1e-4, 3e-4, 1e-3, 3e-3, 0.01, 0.02, 0.03, 0.05, 0.07, 0.1, 0.15, 0.2, 0.3, 0.5, 0.7, 1, 1.5, 2, 3, 5, 10, 20, 50, 100]

if sec == "checks":
    print("== Q0a: reproduce P ==")
    s, roots = q.nq0(0.5, NGRID)
    print("  qsign(r=0.5) on grid:", " ".join(f"{n:g}:{'-' if v < 0 else '+'}" for n, v in zip(NGRID, s)))
    print(f"  n_q0(0.5) roots = {roots}")
    gb = o.gain("bell", 0.01, 1.0, 0.5)
    print(f"  G_bell(1, 0.01) = {gb['G']:.9e}  (P: 8.729618e-03)")
    print("== Q0b: reproduce N's homodyne ==")
    for y in (1.0, 0.25):
        r_ = q.gain_hom(y, 1.0, 0.5)
        print(f"  G_hom(1, {y}) = {r_['G']:.6f}  x*={r_['x']:.4f} th*={r_['th']:.4f} c*=tan(th)={math.tan(r_['th']):.4f}")
    print("== Q0c: y = 0 homodyne of F alone above n_c^het ==")
    r_ = q.gain_hom(0.0, 0.05, 0.5)
    print(f"  G_hom(0.05, y=0) = {r_['G']:.3e}, depth m0 - eps = {r_['m0'] - o.EPS:.3e}")

elif sec == "q12":
    for r in (0.25, 1.0, 1.5):
        s, roots = q.nq0(r, NGRID)
        print(f"== n_q0 at r = {r} ==")
        print("  qsign on grid:", " ".join(f"{n:g}:{'-' if v < 0 else '+'}" for n, v in zip(NGRID, s)))
        print(f"  sign changes (roots) = {[f'{x:.6g}' for x in roots]}")
        print(f"  qsign at n=100: {s[-1]:.4e}   ({time.time() - t0:.0f}s)")

elif sec == "q3":
    r = 1.0; y = 0.01
    G3 = [1e-7, 1e-5, 1e-3, 0.003, 0.01, 0.02, 0.03, 0.05, 0.1, 0.2, 0.5, 1]
    print(f"== Q3: r = {r}, y = {y} ==")
    vals = []
    for n in G3:
        gc = q.Gcl(y, n, r); gq = q.Gq(y, n, r)
        vals.append(gc - gq)
        print(f"  n={n:g}: G_cl={gc:.6g}  G_q={gq:.6g}  diff={gc - gq:+.4e}   ({time.time() - t0:.0f}s)", flush=True)
    ch = [i for i in range(len(G3) - 1) if (vals[i] > 0) != (vals[i + 1] > 0)]
    print(f"  sign changes between grid indices: {ch}")
    for i in ch:
        print(f"  n_x in ({G3[i]}, {G3[i+1]}): {q.nx(y, r, G3[i], G3[i + 1]):.6g}   ({time.time() - t0:.0f}s)")

elif sec == "q45":
    print("== Q4/Q5: single homodyne at n = 1, r = 0.5 ==")
    for y in (0.005, 0.0025, 0.001):
        r_ = q.gain_hom(y, 1.0, 0.5, rtol=1e-12)
        print(f"  y={y}: G_hom={r_['G']:.6e}  depth m0-eps={r_['m0'] - o.EPS:+.4e}  x*={r_['x']:.5f} th*={r_['th']:.5f} "
              f"c*=tan={math.tan(r_['th']):.4f} (1/sqrt y={1/math.sqrt(y):.3f})   ({time.time() - t0:.0f}s)", flush=True)

print(f"[{sec} done in {time.time() - t0:.1f}s]")
