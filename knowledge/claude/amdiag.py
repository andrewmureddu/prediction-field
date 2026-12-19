"""Unregistered post-scoring diagnostics D1-D4 for Batch AM (§44).

Written strictly AFTER `amscore.py` and `indep_am.py` were executed and recorded.
Explores:
  D1: Exact arch-onset threshold y_arch(nbar) and continuous arch optimum u*(nbar, y=1).
  D2: Mechanism of AM3's kill — full iso-theta U-curve delta_q(w | theta=0.25), exact
      N=4 crossover y_arch(N=4) = 0.2983 (0.0017 below registered y=0.30!), and equal-loss
      bath scaling across N = 3..32.
  D3: Two multi-mode reversals of Release 1.1 outside the vacuum sliver:
      (a) Early-collision (k=1, N=4) quantum vs Family-J across hot baths nbar = 0.1..10.0;
      (b) Last-collision (k=N) exact integer crossover N_x(nbar) across nbar = 0.005..0.20.
  D4: Verification of the general-position small-share master formula A*(eta, u; nbar, r)
      across u in {0.0, 0.25, 0.50, 0.75, 1.0}.
"""

from __future__ import annotations

import math
import time
import numpy as np

import amcore as am


def run_D1() -> None:
    print("=" * 78)
    print("DIAGNOSTIC D1: Exact Arch-Onset Boundary y_arch(nbar) & Continuous Peak u*(nbar)")
    print("=" * 78)
    nbars = [0.1, 0.5, 1.0, 2.0, 5.0]
    print("  nbar |  D4 (u=0,1) | cont u*(y=1) | eta*_max(y=1) | gain vs D4 | y_arch(free-x)")
    print("  -----+-------------+--------------+---------------+------------+---------------")
    for nb in nbars:
        e_d4, _ = am.eta_star_free_x(nb, 1.0, 1.0, r=0.5)
        # Golden-section maximize eta*_q(y=1, u) over u in [0.40, 0.99]
        u_opt, neg_e_max = am.golden_min(
            lambda uv: -am.eta_star_free_x(nb, 1.0, uv, r=0.5)[0],
            0.40,
            0.99,
            tol=1e-3,
            max_iter=18,
        )
        e_max = -neg_e_max
        gain_d4 = e_max / e_d4 - 1.0

        # Bisect y_arch(nb): smallest y in (0.02, 1.0) where inward step u = 1 - 0.01 beats u = 1.0
        lo, hi = 0.05, 1.0
        for _ in range(22):
            mid = 0.5 * (lo + hi)
            e_last, x_last = am.eta_star_free_x(nb, mid, 1.0, r=0.5)
            # Check if min_x delta at eta = e_last and u = 0.98 is strictly below eps = 0.05
            d_in, _ = am.min_delta_free_x(e_last, nb, mid, 0.98, r=0.5)
            if d_in < 0.05 - 1e-9:
                hi = mid
            else:
                lo = mid
        y_arch = 0.5 * (lo + hi)
        print(f"  {nb:4.1f} |   {e_d4:.6f}  |    {u_opt:.4f}    |    {e_max:.6f}   |  +{100*gain_d4:5.2f}%   |    {y_arch:.5f}")
    print()


def run_D2() -> None:
    print("=" * 78)
    print("DIAGNOSTIC D2: Why AM3 Killed — Iso-Theta U-Curve & Fixed-Bath y_arch(N=4)")
    print("=" * 78)
    # D2a: Full iso-theta curve at theta = 0.25, eta = 0.15, nbar = 1.0, r = 0.5, y = 0.50
    eta = 0.15
    th = 0.25
    ft = th * (1.0 - eta)
    w_min = eta * ft / (1.0 - ft)
    w_max = ft / (eta + ft)
    ws = np.linspace(w_min, w_max, 9)
    print(f"  D2a: Iso-theta = 0.25 curve (eta=0.15, nbar=1.0, y=0.50), w in [{w_min:.4f}, {w_max:.4f}]")
    print("     w    |  alpha  |  tau_k  | delta_q(w | th=0.25)")
    print("  --------+---------+---------+---------------------")
    for w in ws:
        wf = float(w)
        alp = min(1.0, max(eta + wf, 0.5 * (wf + math.sqrt(wf * wf + 4.0 * eta * wf / ft))))
        _, _, tauk, _ = am.state_4mode(eta, wf, alp, 1.0, r=0.5, y=0.50)
        dq = am.delta_4mode(eta, wf, alp, 1.0, r=0.5, y=0.50)
        print(f"  {wf:7.4f} | {alp:7.4f} | {tauk:7.4f} |       {dq:.6f}")

    w_opt, d_opt = am.golden_min(
        lambda wf: am.delta_4mode(
            eta,
            wf,
            min(1.0, max(eta + wf, 0.5 * (wf + math.sqrt(wf * wf + 4.0 * eta * wf / ft)))),
            1.0,
            r=0.5,
            y=0.50,
        ),
        w_min,
        w_max,
        tol=1e-6,
    )
    print(f"  -> Optimal iso-theta=0.25 point: w* = {w_opt:.5f}, min delta_q = {d_opt:.6f} bits (vs F-last {am.delta_4mode(eta, w_min, eta+w_min, 1.0, 0.5, 0.5):.6f})")

    # D2b: Exact y crossover on N = 4 equal-loss bath (nbar = 0.5, r = 0.5) where k=3 overtakes k=4
    lo_y, hi_y = 0.15, 0.40
    for _ in range(26):
        my = 0.5 * (lo_y + hi_y)
        e3 = am.eta_star_fixed_q(0.5, my, 3, 4, r=0.5)
        e4 = am.eta_star_fixed_q(0.5, my, 4, 4, r=0.5)
        if e3 > e4:
            hi_y = my
        else:
            lo_y = my
    y_cross_N4 = 0.5 * (lo_y + hi_y)
    print(f"\n  D2b: Exact N=4 (nbar=0.5) crossover where k=3 overtakes k=4: y_cross(N=4) = {y_cross_N4:.6f}")
    for yv in (0.15, 0.20, 0.25, 0.29, 0.30, 0.50, 1.00):
        row = [am.eta_star_fixed_q(0.5, yv, k, 4, r=0.5) for k in range(1, 5)]
        k_st = int(np.argmax(row)) + 1
        print(f"    y={yv:4.2f}: " + ", ".join(f"k={k}:{row[k-1]:.6f}" for k in range(1, 5)) + f" -> k*_q={k_st}")

    # D2c: Equal-loss bath scaling across N = 3..32 at y = 1.0, nbar = 0.5, r = 0.5
    print("\n  D2c: Equal-loss bath interior peak scaling across N (y=1.0, nbar=0.5, r=0.5)")
    print("    N  | k*_q | k*_q / N | alpha_{k*} | eta*(k*_q) | eta*(k=N)  | int_lead_bps")
    print("  -----+------+----------+------------+------------+------------+-------------")
    for N in (3, 4, 6, 8, 12, 16, 24, 32):
        vals = [am.eta_star_fixed_q(0.5, 1.0, k, N, r=0.5) for k in range(1, N + 1)]
        ks = int(np.argmax(vals)) + 1
        e_best = vals[ks - 1]
        e_last = vals[-1]
        _, alp_s = am.equal_loss_params(e_best, ks, N)
        lead_pct = 100.0 * (e_best / e_last - 1.0)
        print(f"  {N:4d} | {ks:4d} |  {ks/N:6.4f}  |   {alp_s:6.4f}   |  {e_best:.6f}  |  {e_last:.6f}  |   +{lead_pct:6.3f}%")
    print()


def run_D3() -> None:
    print("=" * 78)
    print("DIAGNOSTIC D3: Two Multi-Mode Reversals of Release 1.1 Outside the Vacuum Sliver")
    print("=" * 78)
    # D3a: Early collision k=1 on N=4 across hot temperatures nbar = 0.1..10.0 (y=1, r=0.5)
    print("  D3a: First collision (k=1 of N=4 equal-loss) Quantum vs Family-J across temperature")
    print("  nbar | eta*_empty | eta*_{q,1} (G_q)       | eta*_{J,1} (G_J)       | G_q / G_J | winner")
    print("  -----+------------+------------------------+------------------------+-----------+---------")
    for nb in (0.1, 0.5, 1.0, 2.0, 5.0, 10.0):
        e0 = am.eta_star_empty(nb, r=0.5)
        eq1 = am.eta_star_fixed_q(nb, 1.0, 1, 4, r=0.5)
        ej1, _ = am.eta_star_fixed_J(nb, 1.0, 1, 4, r=0.5)
        gq = eq1 / e0 - 1.0
        gj = ej1 / e0 - 1.0
        win = "QUANTUM" if gq > gj else "CLASS-J"
        print(
            f"  {nb:4.1f} |  {e0:.6f}  | {eq1:.6f} (+{100*gq:6.2f}%) | {ej1:.6f} (+{100*gj:6.2f}%) |  {gq/gj:7.4f}  | {win}"
        )

    # D3b: Exact integer bath-size crossover N_x(nbar) at last collision k=N (y=1, r=0.5)
    print("\n  D3b: Exact integer bath-size crossover N_x(nbar) at k=N where Quantum overtakes Family-J")
    print("   nbar  | nbar / nbar_sliver | exact N_x | G_q(N_x)     | G_J(N_x)     | G_q(1024)/G_J(1024)")
    print("  -------+--------------------+-----------+--------------+--------------+--------------------")
    for nb in (0.005, 0.01, 0.02, 0.05, 0.10, 0.15):
        e0 = am.eta_star_empty(nb, r=0.5)

        def q_beats_j(N_val: int) -> tuple[bool, float, float]:
            eq = am.eta_star_fixed_q(nb, 1.0, N_val, N_val, r=0.5)
            ej, _ = am.eta_star_fixed_J(nb, 1.0, N_val, N_val, r=0.5)
            return (eq > ej), (eq / e0 - 1.0), (ej / e0 - 1.0)

        # Exponential bracket then integer binary search
        lo_n = 1
        hi_n = 2
        while hi_n < 16384:
            ok, _, _ = q_beats_j(hi_n)
            if ok:
                break
            lo_n = hi_n
            hi_n *= 2

        while hi_n - lo_n > 1:
            mid_n = (lo_n + hi_n) // 2
            ok, _, _ = q_beats_j(mid_n)
            if ok:
                hi_n = mid_n
            else:
                lo_n = mid_n

        _, gq_x, gj_x = q_beats_j(hi_n)
        eq_1k = am.eta_star_fixed_q(nb, 1.0, 1024, 1024, r=0.5)
        ej_1k, _ = am.eta_star_fixed_J(nb, 1.0, 1024, 1024, r=0.5)
        r_1k = (eq_1k / e0 - 1.0) / (ej_1k / e0 - 1.0)
        print(
            f"  {nb:6.3f} |      {nb/0.003421:7.2f}x      |   {hi_n:5d}   | {gq_x:12.5e} | {gj_x:12.5e} |       {r_1k:7.4f}"
        )
    print()


def run_D4() -> None:
    print("=" * 78)
    print("DIAGNOSTIC D4: General-Position Small-Share Master Formula A*(eta, u; nbar, r)")
    print("=" * 78)
    nb = 1.0
    rv = 0.5
    et = 0.25
    c = math.cosh(2.0 * rv)
    a = 2.0 * nb + 1.0
    m_minus = et * (c - 1.0) + (1.0 - et) * (a - 1.0)
    m_plus = et * (c + 1.0) + (1.0 - et) * (a + 1.0)
    w0, w1 = 1e-5, 1e-6

    print(f"  Testing (nbar={nb}, r={rv}, eta={et}) across position u in [0, 1]:")
    print("    u   | alpha_0 |   A*_master  |  A_hat(1e-5) |  rel_err ")
    print("  ------+---------+--------------+--------------+----------")
    i0 = am.I0_empty(et, nb, r=rv)
    for u in (0.0, 0.25, 0.50, 0.75, 1.0):
        alp0 = 1.0 - u * (1.0 - et)
        b_minus = 1.0 - ((a - 1.0) * ((alp0 - et) ** 2)) / ((1.0 - et) * m_minus * (alp0 ** 2))
        b_plus = 1.0 - ((a + 1.0) * ((alp0 - et) ** 2)) / ((1.0 - et) * m_plus * (alp0 ** 2))
        a_mast = ((nb + 1.0) * (math.sinh(rv) ** 2) * b_minus + nb * (math.cosh(rv) ** 2) * b_plus) / math.log(2.0)

        alp_w0 = 1.0 - u * (1.0 - et - w0)
        alp_w1 = 1.0 - u * (1.0 - et - w1)
        d0 = am.delta_4mode(et, w0, alp_w0, nb, r=rv, y=1.0)
        d1 = am.delta_4mode(et, w1, alp_w1, nb, r=rv, y=1.0)
        ahat = (((i0 - d1) / w1) - ((i0 - d0) / w0)) / math.log(10.0)
        print(f"  {u:5.2f} | {alp0:7.4f} | {a_mast:12.6f} | {ahat:12.6f} | {abs(ahat - a_mast)/a_mast:.3e}")
    print()


def main() -> None:
    t0 = time.perf_counter()
    run_D1()
    run_D2()
    run_D3()
    run_D4()
    print(f"Diagnostics D1-D4 completed in {time.perf_counter() - t0:.2f} s")


if __name__ == "__main__":
    main()
