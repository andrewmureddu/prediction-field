"""Batch AD diagnostics (UNREGISTERED; written after AD0a's n_p clause failed, before AD1-AD5 were scored).
python addiag.py d1   : Gamma, |grad|, physicality margin of w_f across nb at y = 1 (r = 0.5, 1.0).
python addiag.py d2   : (written after AD2/AD3 were scored) min_J delta at eta*_q: where it reaches 0 (complete decoupling).
python addiag.py d3   : fit Gamma = A (nb - nb_p)^p above the y = 1 closure (points with Gamma > 1e-7), r = 0.5, 0.75, 1.
python addiag.py d4   : q (= k_R at y = 1) and y_p across nb in [0.01, 0.05] at r = 0.5: where the corner changes branch."""
import sys, time, math, datetime
import numpy as np
import ocore as o, vcore as v, aacore as A, adcore as D
T0 = time.time()

def minsymp(XA, w):
    Xc = A.Xc_of(XA, np.asarray(w)); ev = np.linalg.eigvals(Xc @ (A.DA @ Xc @ A.DA)).real
    return math.sqrt(max(np.min(ev), 0))

def d1():
    for r in (0.5, 1.0):
        for nb in (3e-5, 6e-5, 9e-5, 1.0e-4, 1.1e-4, 1.3e-4, 2e-4, 3e-4, 4e-4, 5e-4, 7e-4, 1e-3, 2e-3):
            wf = D.WF(1.0, nb, r)
            print(f"   r = {r} nb = {nb:.1e}: Gamma = {wf.G:+.3e} |grad| = {np.linalg.norm(wf.grad):.2e} min symp. eig = {minsymp(wf.pt.XA, wf.ws):.10f} "
                  f"J - delta(w_f) = {wf.J - wf.dm:+.1e} plateau {'YES L = %.5f' % wf.e['L'] if wf.on else 'no'}", flush=True)

def d2():
    for nb in (0.03, 0.04, 0.05, 0.06, 0.07, 0.08, 0.1, 0.3, 1.0):
        es = o.gain("q", 1.0, nb, 0.5)["es"]
        val, z = v.m_J(es, 1.0, nb, 0.5)
        print(f"   y = 1, nb = {nb}: eta*_q = {es:.10f}  min_J delta = {val:.3e}  {v.fmt(z)}", flush=True)
    for y in (0.5, 0.1):
        es = o.gain("q", y, 1.0, 0.5)["es"]; val, z = v.m_J(es, y, 1.0, 0.5)
        print(f"   y = {y}, nb = 1: min_J delta = {val:.3e}", flush=True)
    # where it reaches zero at y = 1 (bisection on min delta < 1e-9)
    lo, hi = 0.03, 0.1
    for _ in range(12):
        m = math.sqrt(lo * hi); es = o.gain("q", 1.0, m, 0.5)["es"]; val = v.m_J(es, 1.0, m, 0.5)[0]
        if val < 1e-9: hi = m
        else: lo = m
    print(f"   decoupling threshold at y = 1, r = 0.5: nb_0 in [{lo:.5f}, {hi:.5f}]")

def d3():
    for r, grid in ((0.5, (1.4e-4, 1.6e-4, 2e-4, 2.5e-4, 3e-4, 4e-4, 5e-4)), (0.75, (3e-4, 3.5e-4, 4e-4, 5e-4, 6e-4, 7e-4, 1e-3)),
                    (1.0, (4.5e-4, 5e-4, 6e-4, 7e-4, 8e-4, 1e-3, 1.3e-3))):
        pts = []
        for nb in grid:
            wf = D.WF(1.0, nb, r); pts.append((nb, wf.G))
            print(f"   r = {r} nb = {nb:.2e}: Gamma = {wf.G:+.4e}", flush=True)
        P = [(n, G) for n, G in pts if G > 1e-7]
        from scipy.optimize import least_squares
        f = lambda p: [math.log(G) - (p[0] + p[2] * math.log(max(n - p[1], 1e-12))) for n, G in P]
        best = None
        for n0 in (0.3 * P[0][0], 0.6 * P[0][0], 0.9 * P[0][0]):
            res = least_squares(f, [math.log(P[-1][1]), n0, 3.0], bounds=([-50, 0, 0.5], [50, P[0][0] * 0.999, 10]))
            if best is None or res.cost < best.cost: best = res
        print(f"   r = {r}: fit Gamma = exp({best.x[0]:.3f}) (nb - {best.x[1]:.4e})^{best.x[2]:.3f}, rms log-residual {math.sqrt(2 * best.cost / len(P)):.3e}")

def d4():
    for nb in (0.01, 0.015, 0.02, 0.025, 0.03, 0.035, 0.04, 0.05):
        wf = D.WF(1.0, nb, 0.5)
        print(f"   nb = {nb}: at y = 1 q = k_R = {wf.cf.q:.6f}, min delta = {wf.dm:.3e}, plateau k in "
              + (f"[{wf.e['kL']:.6f}, {wf.e['kR']:.6f}] (left {wf.e['tL']}, right {wf.e['tR']})" if wf.on else "EMPTY"), flush=True)
        yp, rows, w1, reapp = D.yp_scan(nb, 0.5, [1.0, 0.995, 0.99, 0.985, 0.98, 0.975, 0.97, 0.96, 0.95, 0.9], log=lambda s: None, w0=wf.ws)
        print(f"     y_p = {yp}", flush=True)

if __name__ == "__main__":
    sec = sys.argv[1]
    print(f"addiag.py {sec} (UNREGISTERED)  start {datetime.datetime.now(datetime.UTC).strftime('%Y-%m-%d %H:%M:%S')} UTC")
    dict(d1=d1, d2=d2, d3=d3, d4=d4)[sec]()
    print(f"done in {time.time() - T0:.1f} s")
