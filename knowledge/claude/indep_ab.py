"""Independent check for batch AB. Imports nothing from batch AB (no abcore, no abscore).
Route: AA's numerical fibre solvers (fsolve + Newton polish: fibre_at_x, fibre_at_k, trace) instead of the closed form,
V's margin route for the roots. python indep_ab.py <slopes|nb05|nb025|rc <r_lo> <r_hi> <nx_lo> <nx_hi>|yp <y_p>>
Predictions: claude/predictions_gauss_ab.md (sha256 3b8e8422a68d261d..., frozen 2026-12-03 07:51:20 UTC).
"""
import sys, time, math, datetime
import numpy as np
import ocore as o
import vcore as v
import zcore as z
import aacore as A
import aasub as S

T0 = time.time()


def bell_num(r, nb):
    """sig at k = 1 on the fibre of w*, by fibre_at_k; also the J-optimum's x as the guess."""
    s, x, res = S.sigB(r, nb, log=False)
    on = (s >= 0) and (0 < x <= 1) and res < 1e-9
    print(f"   r = {r}: nb = {nb:.8e}: fibre_at_k: x = {x:.8f} sig = {s:+.6e} res = {res:.1e}  on plateau: {on}", flush=True)
    return on, s, x


def slopes():
    print("== slopes at the r = 0.25 root by fsolve chords over x = 0.78..1.0 (closed form not used)")
    pt = S.root_point(0.25)
    dm, ws, x0, k0, s0 = S.plateau(pt)
    xs = np.linspace(0.78, 1.0, 12); k, s = k0, s0; rows = []
    for x in xs[::-1]:
        k, s, res = A.fibre_at_x(pt, ws, x, (k, s)); rows.append((x, k, s, res))
    rows.sort()
    X = np.array([r[0] for r in rows]); K2 = np.array([r[1] ** 2 for r in rows]); SG = np.array([r[2] for r in rows])
    ps = np.polyfit(X, SG, 1); pk = np.polyfit(X, K2, 1)
    print(f"   least-squares: dsig/dx = {ps[0]:.10f}  dk2/dx = {pk[0]:.10f}  (max residual {max(r[3] for r in rows):.1e}); "
          f"k at x = 1: {rows[-1][1]:.8f}")


def nb_check(r, nB):
    print(f"== n_B({r}) = {nB:.6e} (batch value): fibre_at_k sign at nB (1 -+ 0.3%)")
    a = bell_num(r, nB * 0.997); b = bell_num(r, nB * 1.003)
    print(f"   off below, on above: {(not a[0]) and b[0]}")


def rc(r_lo, r_hi, nx_lo, nx_hi):
    print(f"== r_c bracket [{r_lo}, {r_hi}]: margin signs at the batch roots (1 -+ 0.2%) by V's route; Bell+tau status by fibre_at_k")
    for r, nx in ((r_lo, nx_lo), (r_hi, nx_hi)):
        m1 = v.margin(1.0, nx * 0.998, r)[0]; m2 = v.margin(1.0, nx * 1.002, r)[0]
        print(f"   r = {r}: margin at 0.998 n_x = {m1:+.3e}, at 1.002 n_x = {m2:+.3e}  (root confirmed: {m1 > 0 >= m2})", flush=True)
        bell_num(r, nx)


def yp(y_p):
    print(f"== y_p = {y_p} (batch value): numerical fibre trace of w_f at y_p -+ 0.001 (r = 0.5, nb = 0.005)")
    for y in (y_p - 0.001, y_p + 0.001):
        es = o.gain("q", y, 0.005, 0.5)["es"]
        pt = A.Point(es, y, 0.005, 0.5)
        val, d, k, sig = S.seed(pt)
        w0 = pt.w(d["x"], k, sig)
        dm, ws = A.wstar(pt, w0)
        k1, s1, res = A.fibre_at_x(pt, ws, d["x"], (k, sig))
        pts = S.trace(pt, ws, d["x"], k1, s1, xlo=0.5, step=0.001)
        feas = [p for p in pts if p[3] >= -1e-12 and p[4] < 1e-9]
        print(f"   y = {y:.5f}: J - min_w delta = {val - dm:+.3e};  feasible fibre points {len(feas)}/{len(pts)}"
              + (f", x in [{feas[0][0]:.4f}, {feas[-1][0]:.4f}], k in [{feas[0][1]:.5f}, {feas[-1][1]:.5f}]" if feas else ""), flush=True)


if __name__ == "__main__":
    sec = sys.argv[1]
    print(f"indep_ab.py {' '.join(sys.argv[1:])}  start {datetime.datetime.now(datetime.UTC).strftime('%Y-%m-%d %H:%M:%S')} UTC")
    if sec == "slopes": slopes()
    elif sec == "nb05": nb_check(0.5, float(sys.argv[2]))
    elif sec == "nb025": nb_check(0.25, float(sys.argv[2]))
    elif sec == "rc": rc(*[float(t) for t in sys.argv[2:6]])
    elif sec == "yp": yp(float(sys.argv[2]))
    print(f"done in {time.time() - T0:.1f} s")
