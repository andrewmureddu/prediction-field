"""Batch AA diagnostics (UNREGISTERED; written after AA1-AA5 were scored). python aadiag.py <d1|d2|d3|d4>"""
import sys, time, math, datetime
import numpy as np
from scipy.optimize import minimize
import ocore as o
import vcore as v
import zcore as z
import aacore as A
import aascore as S

T0 = time.time()


def d1():
    """r = 1 root: why |grad_w| at w* was 3.6e-4 (AA0b's gradient clause)."""
    pt = S.root_point(1.0)
    dm, ws, x0, k0, s0 = S.plateau(pt)
    Xc = A.Xc_of(pt.XA, ws); Pc = A.DA @ Xc @ A.DA
    ev = np.sqrt(np.linalg.eigvals(Xc @ Pc).real)
    print(f"   symplectic eigenvalues of the conditional (Q, S') at w*: {sorted(ev)}")
    for h in (1e-4, 1e-5, 1e-6, 1e-7, 1e-8):
        g = A.grad_w(pt, ws, h)
        print(f"   h = {h:.0e}: grad_w = [{g[0]:+.4e}, {g[1]:+.4e}]")
    # polish with BFGS from w*
    f = lambda w: A.d_w_guard(pt.XA, w)
    res = minimize(f, ws, method="BFGS", options=dict(gtol=1e-12))
    print(f"   BFGS from w*: delta - eps = {res.fun - o.EPS:+.12e} (w* gave {dm - o.EPS:+.12e}); |dw| = {np.linalg.norm(res.x - ws):.2e}; "
          f"grad after = {np.linalg.norm(A.grad_w(pt, res.x, 1e-6)):.2e}")
    # directional scan along -grad
    g = A.grad_w(pt, ws, 1e-6); u = -g / np.linalg.norm(g)
    for t in (1e-6, 1e-5, 1e-4, 1e-3):
        w = ws + t * u
        print(f"   step {t:.0e} along -grad: delta change = {A.d_w(pt.XA, w) - dm:+.3e} physical = {A.physical(pt.XA, w)}")


def d2():
    """sig_fibre(k = 1) against nb at fixed r: where Bell + tau leaves the plateau, n_B(r)."""
    for r in (1.0, 0.75, 0.5):
        out = []
        for nb in (0.0015, 0.002, 0.0025, 0.003, 0.004, 0.006):
            s, x, res = S.sigB(r, nb, log=False)
            out.append((nb, s, x))
            print(f"   r = {r}: nb = {nb}: fibre at k = 1: sig = {s:+.6e} x = {x:.6f} res = {res:.1e}")
        for i in range(1, len(out)):
            if (out[i][1] >= 0) != (out[i - 1][1] >= 0):
                lo, hi = out[i - 1][0], out[i][0]; slo = out[i - 1][1]
                while hi / lo - 1 > 1e-3:
                    mid = math.sqrt(lo * hi)
                    s, x, res = S.sigB(r, mid, log=False)
                    if (s >= 0) == (slo >= 0): lo = mid
                    else: hi = mid
                print(f"   r = {r}: n_B = {math.sqrt(lo * hi):.6f} (Bell + tau on the plateau above it)")


def d3():
    """plateau survival against y at r = 0.5, nb = 0.005 (eta = eta*_q at each y)."""
    for y in (1.0, 0.7, 0.5, 0.3, 0.2, 0.1):
        es = o.gain("q", y, 0.005, 0.5)["es"]
        pt = A.Point(es, y, 0.005, 0.5)
        print(f"-- y = {y}: eta*_q = {es:.10f}")
        val, d, k, sig = S.seed(pt)
        w0 = pt.w(d["x"], k, sig)
        g = A.grad_w(pt, w0)
        k1, s1, res = A.fibre_at_x(pt, w0, d["x"], (k, sig))
        L, R, ok = S.ends(pt, w0, d["x"], k1, s1)
        print(f"   |grad_w| at w_J = {np.linalg.norm(g):.3e};  plateau kappa-length = "
              f"{(R[1] - L[1]) if (L and R) else float('nan'):.6f}")


def d5():
    """where between y = 0.7 and 1 the plateau opens (r = 0.5, nb = 0.005)."""
    for y in (0.99, 0.95, 0.9, 0.8):
        es = o.gain("q", y, 0.005, 0.5)["es"]
        pt = A.Point(es, y, 0.005, 0.5)
        val, d = A.j_optimum(pt)
        k = 0.5 * (d["a"] + d["b"]); sig = 0.5 * (d["sx"] + d["sp"])
        w0 = pt.w(d["x"], k, sig)
        k1, s1, res = A.fibre_at_x(pt, w0, d["x"], (k, sig))
        pts = S.trace(pt, w0, d["x"], k1, s1, xlo=0.5, step=0.002)
        feas = [p for p in pts if p[3] >= -1e-10 and p[4] < 1e-9]
        print(f"   y = {y}: J x = {d['x']:.6f} k = {k:.6f} nu = {d['nu']:.6f} (delta-eps {val - o.EPS:+.4e}); |grad_w| = "
              f"{np.linalg.norm(A.grad_w(pt, w0)):.2e}; feasible fibre points {len(feas)}"
              + (f", x in [{feas[0][0]:.4f}, {feas[-1][0]:.4f}], k in [{feas[0][1]:.5f}, {feas[-1][1]:.5f}]" if feas else ""))


def d4():
    """shape of the fibre: second differences of k(x) and sig(x) at the r = 0.25 root."""
    pt = S.root_point(0.25)
    dm, ws, x0, k0, s0 = S.plateau(pt)
    xs = np.linspace(0.4, 1.0, 13); k, s = k0, s0; rows = []
    for x in sorted(xs, key=lambda t: abs(t - x0)):
        pass
    k, s = k0, s0
    for x in xs[::-1]:
        k, s, res = A.fibre_at_x(pt, ws, x, (k, s)); rows.append((x, k, s))
    rows.sort()
    sig = np.array([q[2] for q in rows]); kap = np.array([q[1] for q in rows])
    print(f"   x step {xs[1] - xs[0]:.3f}: second differences of sig: max {np.max(np.abs(np.diff(sig, 2))):.2e}; "
          f"slope dsig/dx = {np.mean(np.diff(sig)) / (xs[1] - xs[0]):.10f}")
    print(f"   second differences of k^2: max {np.max(np.abs(np.diff(kap ** 2, 2))):.2e}; of k: max {np.max(np.abs(np.diff(kap, 2))):.2e}")
    for x, k, s in rows:
        print(f"      x = {x:.3f}  k = {k:.8f}  k^2 = {k * k:.8f}  sig = {s:.8f}  sig - k^2 = {s - k * k:.8f}")


if __name__ == "__main__":
    sec = sys.argv[1]
    print(f"aadiag.py {sec} (UNREGISTERED)  start {datetime.datetime.now(datetime.UTC).strftime('%Y-%m-%d %H:%M:%S')} UTC")
    dict(d1=d1, d2=d2, d3=d3, d4=d4, d5=d5)[sec]()
    print(f"done in {time.time() - T0:.1f} s")
