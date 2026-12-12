"""Batch AD independent check: imports nothing from batch AD (no adcore, no abcore).
AA's numerical fibre (fsolve + Newton, aacore.fibre_at_x) on 201 x points replaces the closed form and Gamma;
feasibility by aacore.slack. w_f by aacore.wstar seeded by V's J search. python indep_ad.py "y,nb,r" ..."""
import sys, time, math, datetime
import numpy as np
import ocore as o, vcore as v, aacore as A
from scipy.optimize import fsolve
T0 = time.time()


def fibre_x(pt, ws, x, guess):
    """solve w(x, k, sig) = w* for (k, sig) with a guard on v^T X_B v + sig > 0 (run 2: run 1 crashed in aacore.fibre_at_x
    on a negative denominator before printing anything)."""
    st = pt.st(x)
    def fun(q):
        vv = np.array([1.0, -q[0]]); den = vv @ st.XB @ vv + q[1]
        if den <= 0: return np.array([1e3, 1e3])
        return st.Cx @ vv / math.sqrt(den) - ws
    sol = fsolve(fun, guess, xtol=1e-14)
    for _ in range(8):
        F = fun(sol); J = np.zeros((2, 2))
        for j in range(2):
            e = np.zeros(2); e[j] = 1e-7; J[:, j] = (fun(sol + e) - fun(sol - e)) / 2e-7
        try: st_ = np.linalg.solve(J, F)
        except np.linalg.LinAlgError: break
        sol = sol - st_
        if np.max(np.abs(st_)) < 1e-15: break
    return float(sol[0]), float(sol[1]), float(np.max(np.abs(fun(sol))))


def verdict(y, nb, r):
    es = o.gain("q", y, nb, r)["es"]
    pt = A.Point(es, y, nb, r)
    val, d = A.j_optimum(pt)
    k0 = 0.5 * (d["a"] + d["b"]); s0 = 0.5 * (d["sx"] + d["sp"])
    dm, ws = A.wstar(pt, pt.w(d["x"], k0, s0))
    xs = np.linspace(1.0, 0.005, 200).tolist() + [1e-3]
    guess = None
    # start at x = 1 from a small grid of guesses
    best = None
    for kg in (k0, 0.8, 1.0, 1.2, 1.5, 2.0, 3.0):
        for sg in (s0, 0.0, 0.1, 0.5, 1.0, 3.0):
            k, s, res = fibre_x(pt, ws, 1.0, [kg, sg])
            if best is None or res < best[2]: best = (k, s, res)
    guess = [best[0], best[1]]
    nfeas = 0; ks = []; bad = 0
    for x in xs:
        k, s, res = fibre_x(pt, ws, x, guess)
        if res > 1e-9: bad += 1; continue
        guess = [k, s]
        if A.slack(k, s) >= 0:
            nfeas += 1; ks.append(k)
    rng = f"k in [{min(ks):.5f}, {max(ks):.5f}]" if ks else ""
    print(f"   (y = {y:.6f}, nb = {nb:.6e}, r = {r}): eta* = {es:.10f}  J - delta(w_f) = {val - dm:+.2e}  "
          f"feasible fibre points {nfeas}/201 {rng}  (unsolved {bad})", flush=True)
    return nfeas


if __name__ == "__main__":
    print(f"indep_ad.py start {datetime.datetime.now(datetime.UTC).strftime('%Y-%m-%d %H:%M:%S')} UTC")
    for arg in sys.argv[1:]:
        y, nb, r = map(float, arg.split(","))
        verdict(y, nb, r)
    print(f"done in {time.time() - T0:.1f} s")
