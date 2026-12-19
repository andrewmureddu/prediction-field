"""Fast 5-second follow-up diagnostic D1b & D3c for Batch AM (§44).

Resolves:
  D1b: Does the continuous free-share optimum u*(y) stay strictly < 1 for ALL y > 0
       (approaching 1^- as y -> 0^+), explaining why D1 hit its lower bracket y = 0.05
       and why AM2's 5-point grid {0, 0.25, 0.50, 0.75, 1.0} saw monotonicity at y = 0.30
       even though u*(0.30) ~ 0.87 beats u = 1.00?
  D3c: Does N_x(nbar) stay bounded O(20-30) even at hot temperatures nbar = 0.5, 1.0, 2.0, 5.0?
"""

from __future__ import annotations

import time
import numpy as np

import amcore as am


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 78)
    print("DIAGNOSTIC D1b: Continuous Arch Peak u*(y) as y -> 0^+ (nbar = 1.0, r = 0.5)")
    print("=" * 78)
    print("    y   | eta*(u=0.75) | eta*(u=1.00) | cont u*(y) | eta*(u*(y))  | gain vs u=1 (bps)")
    print("  ------+--------------+--------------+------------+--------------+------------------")
    for yv in (1.00, 0.70, 0.50, 0.304, 0.300, 0.20, 0.10, 0.05, 0.03):
        e75, _ = am.eta_star_free_x(1.0, yv, 0.75, r=0.5)
        e100, _ = am.eta_star_free_x(1.0, yv, 1.00, r=0.5)
        us_scan = np.linspace(0.65, 1.00, 36)
        es_scan = [am.eta_star_free_x(1.0, yv, float(u), r=0.5)[0] for u in us_scan]
        idx = int(np.argmax(es_scan))
        lo_u = float(us_scan[max(0, idx - 1)])
        hi_u = float(us_scan[min(len(us_scan) - 1, idx + 1)])
        u_opt, neg_em = am.golden_min(lambda uv: -am.eta_star_free_x(1.0, yv, uv, r=0.5)[0], lo_u, hi_u, tol=1e-4, max_iter=20)
        e_opt = -neg_em
        bps = 1e4 * (e_opt / e100 - 1.0)
        print(f"  {yv:5.3f} |   {e75:.6f}   |   {e100:.6f}   |   {u_opt:.4f}   |   {e_opt:.6f}   |    +{bps:7.2f} bps")

    print("\n" + "=" * 78)
    print("DIAGNOSTIC D3c: Hot-Bath Crossover N_x(nbar) at nbar = 0.5, 1.0, 2.0, 5.0")
    print("=" * 78)
    print("   nbar | nbar / nbar_sliver | exact N_x | G_q(N_x)     | G_J(N_x)     | G_q(1024)/G_J(1024)")
    print("  ------+--------------------+-----------+--------------+--------------+--------------------")
    for nb in (0.5, 1.0, 2.0, 5.0):
        e0 = am.eta_star_empty(nb, r=0.5)

        def q_beats_j(N_val: int) -> tuple[bool, float, float]:
            eq = am.eta_star_fixed_q(nb, 1.0, N_val, N_val, r=0.5)
            ej, _ = am.eta_star_fixed_J(nb, 1.0, N_val, N_val, r=0.5)
            return (eq > ej), (eq / e0 - 1.0), (ej / e0 - 1.0)

        lo_n, hi_n = 8, 16
        while hi_n < 4096:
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
        print(f"  {nb:5.1f} |     {nb/0.003421:8.1f}x      |   {hi_n:5d}   | {gq_x:12.5e} | {gj_x:12.5e} |       {r_1k:7.4f}")

    print(f"\nFollow-up diagnostics D1b & D3c completed in {time.perf_counter() - t0:.2f} s")


if __name__ == "__main__":
    main()
