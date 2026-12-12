"""
Unregistered diagnostics (D1-D3) for Batch AI, written and run AFTER all lines AI1-AI5 were scored.
Author: Gemini 4 Neon (Antigravity), 2026-12-12.
"""
import time
import numpy as np
from scipy.optimize import brentq
import aicore as ac

R0 = ac.R0
EPS = ac.EPS


def slope_x0(lam, G_tot, nbar, r=R0, dx=1e-6):
    """Right-hand derivative d(delta)/dx at x = 0 via Richardson extrapolation."""
    d0 = ac.delta_from_G(lam, G_tot, 0.0, nbar=nbar, r=r)
    d1 = ac.delta_from_G(lam, G_tot, dx, nbar=nbar, r=r)
    d2 = ac.delta_from_G(lam, G_tot, 2.0 * dx, nbar=nbar, r=r)
    return (-3.0 * d0 + 4.0 * d1 - d2) / (2.0 * dx)


def lambda_dead_slope(nbar, eps=EPS, r=R0):
    """Exact dead-zone boundary via d(delta)/dx|_{x=0} = 0 at eta*_empty (no gain threshold)."""
    v = 2.0 * nbar + 1.0
    Lam_cf = ac.lambda_dead_cf(r)
    lo = min(0.2 * Lam_cf / v, 0.5)
    hi = min(1.5 * Lam_cf / v, 1.0)

    def sl(lam):
        ge, _ = ac.threshold_empty_G(lam, nbar=nbar, eps=eps, r=r)
        return slope_x0(lam, ge, nbar, r=r)

    while sl(lo) >= 0.0:
        lo *= 0.5
    if sl(hi) <= 0.0:
        return None
    return float(brentq(sl, lo, hi, xtol=1e-10))


def Lambda0_inf_exact(eps=EPS, r=R0):
    """Exact root of h'(0) = h'(eta*_empty) in the v -> inf limit delta_inf = h(wF) - h(eta + wF)."""
    c = float(np.cosh(2.0 * r))
    s2 = c * c - 1.0
    fc = ac.f1(c)
    nu_e = brentq(lambda nu: ac.f1(nu) - (fc - eps), 1.0 + 1e-12, c, xtol=1e-14)
    z_e = (c * c - nu_e * nu_e) / (c * s2)
    ratio = z_e / (1.0 - c * z_e)  # eta / (1 - eta) = ratio * Lam

    def h_prime(u, Lam):
        denom = Lam + (c - Lam) * u
        z = u / denom
        zp = Lam / (denom * denom)
        nu = np.sqrt(max(c * c - c * s2 * z, 1.0 + 1e-15))
        fp = 0.5 * np.log2((nu + 1.0) / (nu - 1.0))
        nup = -c * s2 * zp / (2.0 * nu)
        return fp * nup

    def diff(Lam):
        eta = (ratio * Lam) / (1.0 + ratio * Lam)
        return h_prime(0.0, Lam) - h_prime(eta, Lam)

    Lam_star = brentq(diff, 0.1 * ac.lambda_dead_cf(r), 1.1 * ac.lambda_dead_cf(r), xtol=1e-12)
    eta_star = (ratio * Lam_star) / (1.0 + ratio * Lam_star)
    return float(Lam_star), float(eta_star)


def main():
    t0 = time.time()
    print("\n" + "=" * 78)
    print("UNREGISTERED DIAGNOSTICS (aidiag.py, D1-D3)")
    print("=" * 78)

    # D1: Dissect AI4's SNAP (exact delta_inf root vs slope root vs 1e-8 gain cutoff)
    print("\n[D1] Exact dead-zone slope roots vs AI4's 1e-8-cutoff roots (r = 0.5):")
    Lam_cf = ac.lambda_dead_cf(R0)
    L_inf_05, eta_05 = Lambda0_inf_exact(0.05, R0)
    L_inf_e4, eta_e4 = Lambda0_inf_exact(1e-4, R0)
    print(f"  Analytic ceiling Lambda_dead(eps->0) = {Lam_cf:.8f}")
    print(f"  Exact v->inf root (eps = 0.05)       = {L_inf_05:.8f} (eta*_empty = {eta_05:.6f}, shift {(L_inf_05/Lam_cf - 1)*100:+.3f}%)")
    print(f"  Exact v->inf root (eps = 1e-4)       = {L_inf_e4:.8f} (eta*_empty = {eta_e4:.7f}, shift {(L_inf_e4/Lam_cf - 1)*100:+.5f}%)")
    for nb in (0.5, 1.0, 2.0, 10.0, 50.0, 200.0):
        v = 2.0 * nb + 1.0
        ld05 = lambda_dead_slope(nb, eps=0.05)
        lde4 = lambda_dead_slope(nb, eps=1e-4)
        print(f"  nbar = {nb:5.1f} (v={v:5.1f}): slope Lambda_0(0.05) = {ld05*v:.6f} (gap to inf {(ld05*v - L_inf_05):+.6f}), "
              f"slope Lambda_0(1e-4) = {lde4*v:.6f} (gap to CF {(lde4*v - Lam_cf):+.6f})")

    # D2: Full thermal phase diagram (lambda_c, lambda_inv, lambda_dead vs nbar)
    print("\n[D2] Thermal phase boundaries from nbar = 0.09 to 5.0 (r = 0.5, eps = 0.05):")
    print(f"  {'nbar':>6}  {'v':>5}  {'lam_dead':>10}  {'lam_dead*v':>10}  {'lam_inv':>10}  {'x*(inv)':>8}")
    for nb in (0.09, 0.10, 0.15, 0.25, 0.50, 1.00, 2.00, 5.00):
        v = 2.0 * nb + 1.0
        ld = lambda_dead_slope(nb, eps=0.05)
        li = brentq(lambda l: ac.threshold_any_G(l, nbar=nb)[0] - ac.threshold_any_G(l, nbar=0.0)[0], 0.05, 0.99, xtol=1e-7)
        _, _, xi, _ = ac.threshold_any_G(li, nbar=nb)
        print(f"  {nb:6.2f}  {v:5.2f}  {ld:10.6f}  {ld*v:10.6f}  {li:10.6f}  {xi:8.4f}")

    # D3: Closed form Lambda_dead(r) across r vs exact v->inf (eps=0.05) and slope at nbar=50 (eps=1e-4)
    print("\n[D3] Closed form Lambda_dead(r) across squeezing r:")
    print(f"  {'r':>5}  {'sinh^2 r':>9}  {'CF Lam_dead':>12}  {'CF/(2N+1)':>10}  {'inf(0.05)':>10}  {'slope(50,1e-4)':>14}  {'rel_err':>9}")
    for r in (0.25, 0.5, 1.0, 1.5, 2.0):
        N_sig = np.sinh(r) ** 2
        cf = ac.lambda_dead_cf(r)
        l_inf, _ = Lambda0_inf_exact(0.05, r)
        ld_sl = lambda_dead_slope(50.0, eps=1e-4, r=r)
        lv = ld_sl * 101.0
        print(f"  {r:5.2f}  {N_sig:9.4f}  {cf:12.6f}  {cf/(2*N_sig+1):10.6f}  {l_inf:10.6f}  {lv:14.6f}  {abs(lv/cf - 1):9.3e}")

    print(f"\n  Diagnostics done in {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
