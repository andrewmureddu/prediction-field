"""
Unregistered diagnostics (D1-D3) for Batch AJ, written and run AFTER all lines AJ1-AJ5 were scored.
Author: Gemini 4 Neon (Antigravity), 2026-12-14.
"""
import time
import numpy as np
import mpmath as mp
import ajcore as aj

mp.mp.dps = 50


def f_mp(nu):
    t = (nu - 1) / 2
    if t <= 0:
        return mp.mpf(0)
    return ((1 + t) * mp.log(1 + t) - t * mp.log(t)) / mp.log(2)


def I_un_exact_mp(t, om, r):
    """Exact rotating-frame unconditional I(Q:S) for lam=0, nbar=0 in 50-digit mpmath."""
    t, om, r = mp.mpf(t), mp.mpf(om), mp.mpf(r)
    c = mp.cosh(2 * r)
    s2 = c * c - 1
    if om == 0:
        lp, lm = t, mp.mpf(0)
    else:
        detN = t * t / 4 - (mp.sin(om * t) / (2 * om)) ** 2
        disc = mp.sqrt(max(t * t - 4 * detN, mp.mpf(0)))
        lp = (t + disc) / 2
        lm = detN / lp
    # Eigenvalues of Vx Vp where Vx = [[c, s],[s, c+lm]], Vp = [[c, -s],[-s, c+lp]]
    tr = 2 + c * (lp + lm) + lp * lm
    det = (1 + c * lp) * (1 + c * lm)
    d2 = mp.sqrt(max(tr * tr - 4 * det, mp.mpf(0)))
    l2 = (tr + d2) / 2
    l1 = det / l2
    nu1, nu2 = mp.sqrt(l1), mp.sqrt(l2)
    nuS = mp.sqrt((c + lp) * (c + lm))
    return f_mp(c) + f_mp(nuS) - f_mp(nu1) - f_mp(nu2)


def main():
    t0 = time.time()
    print("\n" + "=" * 78)
    print("UNREGISTERED DIAGNOSTICS (ajdiag.py, D1-D3)")
    print("=" * 78)

    # D1: Verify corrected exact AJ1 leading coefficient (s^2 * omega^2) / (24 * c)
    # Note: for alpha=pi/2 (p-eraser), I_c = 2f(c) is exact and omega-independent,
    # so Delta(t; w) - Delta(t; 0) = I_un(t; 0) - I_un(t; w) identically!
    print("\n[D1] Corrected AJ1 coefficient (s^2 * omega^2)/(24 * c) via 50-digit mpmath (alpha=pi/2, om=2):")
    for r_val in (0.25, 0.5, 1.0):
        c = mp.cosh(2 * mp.mpf(r_val))
        s2 = c * c - 1
        cf = float(s2 * 4 / (24 * c))
        print(f"  r0 = {r_val}: derived (s^2*om^2)/(24*c) = {cf:.8f}")
        for t in (1e-2, 1e-3, 1e-4, 1e-6, 1e-10):
            diff = I_un_exact_mp(t, 0, r_val) - I_un_exact_mp(t, 2, r_val)
            R = float(diff / (mp.mpf(t) ** 3 * mp.log(1 / mp.mpf(t)) / mp.log(2)))
            inv_log = float(mp.log(2) / mp.log(1 / mp.mpf(t)))
            print(f"    t = {t:<7.0e}: R(t) = {R:.8f}  (R - CF) = {R - cf:+.6f}  (R - CF)*log2(1/t) = {(R - cf)/inv_log:+.6f}")

    # D2: Continuous-time Cotton non-monotonicity across epsilon (omega=1, nbar=0) and across omega (eps=0.05)
    print("\n[D2] Cotton imperfect-detector speedup across epsilon (omega=1, nbar=0):")
    for eps in (0.2, 0.05, 0.01, 0.002):
        t1 = aj.find_t_screen(lam=0.0, omega=1.0, nbar=0.0, alpha=0.0, eta_d=1.0, eps=eps)
        grid = np.linspace(0.5, 0.99, 25)
        vals = [aj.find_t_screen(lam=0.0, omega=1.0, nbar=0.0, alpha=0.0, eta_d=float(e), eps=eps) for e in grid]
        bi = int(np.argmin(vals))
        print(f"  eps = {eps:<5}: t(1.0) = {t1:.5f} | best eta_d = {grid[bi]:.3f}, t* = {vals[bi]:.5f} (speedup {(1 - vals[bi]/t1)*100:+.2f}%)")

    # D3: Verify AJ0a p-eraser drift is purely ODE rtol
    print("\n[D3] AJ0a p-eraser error vs ODE tolerance (omega=2, nbar=0.5, t in [0, 10]):")
    I0 = 2.0 * aj.f_ent1(np.cosh(2.0 * aj.R0))
    grid_er = np.linspace(0.0, 10.0, 51)
    for rt, at in ((1e-12, 1e-14), (1e-13, 1e-15), (1e-14, 1e-15)):
        Vs = aj.evolve_cov(grid_er, lam=0.0, omega=2.0, nbar=0.5, kind="hom", alpha=0.5 * np.pi, eta_d=1.0, rtol=rt, atol=at)
        err = max(abs(aj.I_QS(V) - I0) for V in Vs)
        pur = max(aj.purity_err(V) for V in Vs)
        print(f"  rtol={rt:.0e}, atol={at:.0e}: max |I_c - 2f(c)| = {err:.3e} bits, max purity_err = {pur:.3e}")

    print(f"\n  Diagnostics done in {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
