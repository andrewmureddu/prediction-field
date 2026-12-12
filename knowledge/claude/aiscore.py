"""
Scoring script for Batch AI: mixed collisions in a thermal environment.
Author: Gemini 4 Neon (Antigravity), 2026-12-12.
Predictions: predictions_gauss_ai.md (SHA-256 dea4290bd2e3b57c..., frozen 2026-12-12 09:43:23 UTC, commit 0aba838).
"""
import sys, time
from itertools import combinations
import numpy as np
from scipy.optimize import brentq
import gauss_core as gc
import aicore as ac

R0 = ac.R0
EPS = ac.EPS


def hr(t):
    print("\n" + "=" * 78 + f"\n{t}\n" + "=" * 78)


def full_mixed_state_thermal(r, N, lam, g, nbar):
    """Full 2(N+2)x2(N+2) covariance using gauss_core.gate with thermal environment modes."""
    n = N + 2
    V = (2.0 * nbar + 1.0) * np.eye(2 * n)
    V[:4, :4] = gc.tmsv(np.cosh(2.0 * r))
    M = gc.gate(lam, g)
    for j in range(N):
        ii = gc.idx([1, 2 + j])
        V[ii, :] = M @ V[ii, :]
        V[:, ii] = V[:, ii] @ M.T
    return V


bound_viol = 0
bound_evals = 0


def check_b1(lam, G_tot, d_val, nbar):
    global bound_viol, bound_evals
    b = ac.Ic2_from_G(lam, G_tot, nbar=nbar, r=R0)
    bound_evals += 1
    if d_val < b - 1e-10:
        bound_viol += 1
    return b


def solve_lambda_c(nbar, eps=EPS, I_target=0.5):
    """Find continuum root lambda_c where I_tr(eta*_any(lambda_c, nbar)) == I_target."""
    v = 2.0 * nbar + 1.0
    # Bracket in lambda using rough scaling ~ 0.13 / v
    lo = min(0.01 / v, 1e-4)
    hi = min(0.5 / v, 0.8)
    while ac.threshold_any_G(lo, nbar=nbar, eps=eps)[3] < I_target:
        lo *= 0.5
    while ac.threshold_any_G(hi, nbar=nbar, eps=eps)[3] > I_target:
        hi = min(hi * 2.0, 1.0)
        if hi == 1.0:
            break

    def fn(lam):
        G_s, eta_s, x_s, Itr = ac.threshold_any_G(lam, nbar=nbar, eps=eps)
        check_b1(lam, G_s, eps, nbar)
        return Itr - I_target

    lam_c = brentq(fn, lo, hi, xtol=1e-9, rtol=1e-9)
    G_s, eta_s, x_s, Itr = ac.threshold_any_G(lam_c, nbar=nbar, eps=eps)
    return float(lam_c), float(G_s), float(eta_s), float(x_s), float(Itr)


def fragment_gain_at_empty(lam, nbar, eps=EPS):
    """Return eps - min_x delta(lam, G_emp, x) (> 0 means a fragment helps)."""
    G_emp, _ = ac.threshold_empty_G(lam, nbar=nbar, eps=eps)
    m, x_star = ac.min_delta_G(lam, G_emp, nbar=nbar, r=R0)
    check_b1(lam, G_emp, m, nbar)
    return float(eps - m), float(x_star), float(G_emp)


def solve_lambda_dead(nbar, eps=EPS, grid_lams=None):
    """Find lambda_dead where fragments stop helping at eta*_empty."""
    v = 2.0 * nbar + 1.0
    if grid_lams is None:
        grid_lams = np.linspace(0.02, 1.0, 40)
    helps = []
    for lam in grid_lams:
        g, xs, _ = fragment_gain_at_empty(float(lam), nbar, eps=eps)
        helps.append((float(lam), g > 1e-8, g, xs))
    # Count sign transitions (True -> False or False -> True)
    flags = [h[1] for h in helps]
    transitions = [(helps[i][0], helps[i + 1][0], flags[i], flags[i + 1])
                   for i in range(len(flags) - 1) if flags[i] != flags[i + 1]]
    if len(transitions) == 1 and transitions[0][2] and not transitions[0][3]:
        lo, hi = transitions[0][0], transitions[0][1]
        for _ in range(45):
            mid = 0.5 * (lo + hi)
            g, _, _ = fragment_gain_at_empty(mid, nbar, eps=eps)
            if g > 1e-8:
                lo = mid
            else:
                hi = mid
        return float(0.5 * (lo + hi)), transitions, helps
    return None, transitions, helps


def main():
    t0 = time.time()
    print(f"Python {sys.version.split()[0]} | numpy {np.__version__}")

    # ---------------------------------------------------------------- AI0a
    hr("AI0a check: exact 3-mode reduction vs full N=6 thermal mixed collisions")
    g0 = 0.3
    N6 = 6
    worst_ai0a = 0.0
    worst_case = None
    count_ai0a = 0
    for lam in (0.05, 0.2, 0.5, 1.0):
        theta = g0 * np.sqrt(lam)
        c2 = np.cos(theta) ** 2
        s2 = np.sin(theta) ** 2
        weights = np.array([c2 ** j * s2 for j in range(N6)])
        eta = float(c2 ** N6)
        G_tot = float(-np.log(eta) / lam)
        for nb in (0.0, 0.5, 2.0):
            V6 = full_mixed_state_thermal(R0, N6, lam, g0, nb)
            for mask in range(1 << N6):
                F_idx = [j for j in range(N6) if (mask >> j) & 1]
                F_modes = [2 + j for j in F_idx]
                d_full = gc.CMI(V6, [0], [1], F_modes)
                x = float(weights[F_idx].sum() / (1.0 - eta)) if F_idx else 0.0
                d_red = ac.delta_from_G(lam, G_tot, x, nbar=nb, r=R0)
                err = abs(d_full - d_red)
                count_ai0a += 1
                if err > worst_ai0a:
                    worst_ai0a = err
                    worst_case = (lam, nb, F_idx, d_full, d_red)
    print(f"  {count_ai0a} evaluations; worst |full - 3mode| = {worst_ai0a:.3e} bits at {worst_case[:3]}")
    print(f"  AI0a: {'PASS' if worst_ai0a < 1e-11 else 'FAIL'}  [{time.time()-t0:.1f}s]")

    # ---------------------------------------------------------------- AI0b
    hr("AI0b check: reproduce Batch C (nbar=0) and Addendum F (lam=1)")
    G0, _, x0, Itr0 = ac.threshold_any_G(0.0, nbar=0.0)
    print(f"  lam=0, nbar=0: G_tot* = {G0:.4f} (ref 49.90), x* = {x0:.4f}, I_tr = {Itr0:.4f} (ref 0.964)")
    batch_c_ref = {0.01: 534, 0.05: 358, 0.1: 246, 0.3: 114, 1.0: 39}
    ok_c = True
    for lam, nref in batch_c_ref.items():
        G_s, eta_s, x_s, Itr_s = ac.threshold_any_G(lam, nbar=0.0)
        tau = np.cos(0.3 * np.sqrt(lam)) ** 2
        N_cont = int(np.ceil(np.log(eta_s) / np.log(tau)))
        diff_n = N_cont - nref
        print(f"  Batch C lam={lam:<4}: N*_cont = {N_cont:4d} vs ref {nref:4d} (diff {diff_n:+d}), "
              f"G_tot* = {G_s:.3f}, I_tr = {Itr_s:.4f}, x* = {x_s:.4f}")
        if not (-1 <= diff_n <= 0):
            ok_c = False
    ref_f = {0.0: (0.0160, 0.0300), 0.5: (0.0651, 0.0651), 1.0: (0.0954, 0.0954), 2.0: (0.1486, 0.1486)}
    ok_f = True
    for nb, (ee_ref, ea_ref) in ref_f.items():
        _, ee = ac.threshold_empty_G(1.0, nbar=nb)
        _, ea, xs, _ = ac.threshold_any_G(1.0, nbar=nb)
        print(f"  Add F lam=1, nbar={nb}: eta*_empty = {ee:.5f} (ref {ee_ref:.4f}), "
              f"eta*_any = {ea:.5f} (ref {ea_ref:.4f}), x* = {xs:.4f}")
        if abs(ee - ee_ref) > 1e-4 or abs(ea - ea_ref) > 1e-4:
            ok_f = False
    ok_0b = abs(G0 - 49.90) < 0.05 and abs(Itr0 - 0.964) < 1e-3 and ok_c and ok_f
    print(f"  AI0b: {'PASS' if ok_0b else 'FAIL'}  [{time.time()-t0:.1f}s]")

    # ---------------------------------------------------------------- AI0c
    hr("AI0c check: reproduce Release 1.0 G6 (lam=0, thermal QND)")
    ref_g6 = {0.1: (71.73, 0.606), 0.5: (117.26, 0.753), 1.0: (160.95, 0.825), 2.0: (241.95, 0.888)}
    ok_0c = True
    for nb, (gref, xref) in ref_g6.items():
        Gs, _, xs, Itrs = ac.threshold_any_G(0.0, nbar=nb)
        rel_g = abs(Gs / gref - 1.0)
        dx = abs(xs - xref)
        print(f"  G6 nbar={nb:<4}: G_tot* = {Gs:8.4f} (ref {gref:6.2f}, rel {rel_g:.2e}), "
              f"x* = {xs:.4f} (ref {xref:.3f}, diff {dx:.4f}), I_tr = {Itrs:.4f}")
        if rel_g > 1e-3 or dx > 0.005:
            ok_0c = False
    print(f"  AI0c: {'PASS' if ok_0c else 'FAIL'}  [{time.time()-t0:.1f}s]")

    # ---------------------------------------------------------------- AI1
    hr("AI1: thermal shrinkage of record-type crossover lambda_c(nbar)")
    nbs_1 = [0.0, 0.1, 0.5, 1.0, 2.0]
    lc_map = {}
    for nb in nbs_1:
        lc, Gs, etas, xs, Itrs = solve_lambda_c(nb)
        v = 2.0 * nb + 1.0
        lc_map[nb] = lc
        print(f"  nbar = {nb:<4} (v={v:<4}): lambda_c = {lc:.6f}  lambda_c*v = {lc*v:.6f}  "
              f"G_tot* = {Gs:7.3f}  eta* = {etas:.5f}  x* = {xs:.4f}  I_tr = {Itrs:.6f}")
    lcs = [lc_map[nb] for nb in nbs_1]
    dec_1 = all(b < a for a, b in zip(lcs, lcs[1:]))
    l05, l20 = lc_map[0.5], lc_map[2.0]
    if dec_1 and (0.042 <= l05 <= 0.065) and (0.018 <= l20 <= 0.028):
        v_ai1 = "HOLD"
    elif dec_1 and (0.030 <= l05 <= 0.080) and (0.013 <= l20 <= 0.035):
        v_ai1 = "SNAP"
    else:
        v_ai1 = "KILL"
    print(f"  strictly decreasing: {dec_1} | lc(0.5)={l05:.6f}, lc(2.0)={l20:.6f} -> AI1: {v_ai1}  [{time.time()-t0:.1f}s]")

    # ---------------------------------------------------------------- AI2
    hr("AI2: high-temperature scaling law Lambda_c(nbar) -> Lambda_c(inf)")
    Lam_inf, eta_inf, x_inf, m_inf = ac.lambda_c_inf()
    print(f"  Exact v->inf limit: Lambda_c(inf) = {Lam_inf:.8f}  eta* = {eta_inf:.6f}  x* = {x_inf:.5f}  delta = {m_inf:.6f}")
    lam_scaled = {}
    for nb in (10.0, 50.0):
        lc, Gs, etas, xs, Itrs = solve_lambda_c(nb)
        v = 2.0 * nb + 1.0
        Lv = lc * v
        lam_scaled[nb] = Lv
        rel = abs(Lv - Lam_inf) / Lam_inf
        print(f"  nbar = {nb:<4} (v={v:<5}): lambda_c = {lc:.8f}  Lambda_c = {Lv:.8f}  rel_gap = {rel:.4%}  "
              f"eta* = {etas:.6f}  x* = {xs:.5f}")
    L50 = lam_scaled[50.0]
    rel50 = abs(L50 - Lam_inf) / Lam_inf
    rel10 = abs(lam_scaled[10.0] - Lam_inf) / Lam_inf
    conv_ok = rel50 < rel10
    if (0.115 <= L50 <= 0.145) and rel50 < 0.05 and conv_ok:
        v_ai2 = "HOLD"
    elif (0.090 <= L50 <= 0.170) and rel50 <= 0.15 and conv_ok:
        v_ai2 = "SNAP"
    else:
        v_ai2 = "KILL"
    print(f"  L50={L50:.6f}, rel50={rel50:.4%}, converging={conv_ok} -> AI2: {v_ai2}  [{time.time()-t0:.1f}s]")

    # ---------------------------------------------------------------- AI3
    hr("AI3: fragment dead-zone boundary lambda_dead(nbar) at nbar = 0.5, 1.0, 2.0")
    grid_ai3 = np.linspace(0.02, 1.0, 40)
    ld_map = {}
    single_ok = True
    for nb in (0.5, 1.0, 2.0):
        v = 2.0 * nb + 1.0
        ld, trans, helps = solve_lambda_dead(nb, eps=EPS, grid_lams=grid_ai3)
        ld_map[nb] = ld
        n_help = sum(1 for h in helps if h[1])
        print(f"  nbar = {nb:<4} (v={v:<3}): {n_help}/40 grid points help; transitions = {[(round(a,4), round(b,4)) for a,b,_,_ in trans]}")
        if ld is not None:
            print(f"    lambda_dead = {ld:.6f}   lambda_dead * v = {ld*v:.6f}")
        else:
            single_ok = False
            print(f"    NO single clean transition (transitions={trans})")
    if single_ok and all(ld_map[nb] is not None for nb in (0.5, 1.0, 2.0)):
        dec_3 = ld_map[0.5] > ld_map[1.0] > ld_map[2.0]
        d05, d20 = ld_map[0.5], ld_map[2.0]
        if dec_3 and (0.28 <= d05 <= 0.50) and (0.14 <= d20 <= 0.21):
            v_ai3 = "HOLD"
        elif dec_3 and (0.18 <= d05 <= 0.65) and (0.10 <= d20 <= 0.28):
            v_ai3 = "SNAP"
        else:
            v_ai3 = "KILL"
    else:
        dec_3 = False
        v_ai3 = "KILL"
    print(f"  single={single_ok}, dec={dec_3}, ld(0.5)={ld_map[0.5]}, ld(2.0)={ld_map[2.0]} -> AI3: {v_ai3}  [{time.time()-t0:.1f}s]")

    # ---------------------------------------------------------------- AI4
    hr("AI4: closed-form dead-zone ceiling Lambda_dead(0.5) = 0.995463 at nbar = 50")
    Lam_cf = ac.lambda_dead_cf(R0)
    print(f"  Closed-form Lambda_dead(r=0.5) = {Lam_cf:.8f}")
    nb50 = 50.0
    v50 = 2.0 * nb50 + 1.0
    grid_50 = np.linspace(0.2 / v50, 1.5 / v50, 40)
    ld50_05, tr05, _ = solve_lambda_dead(nb50, eps=0.05, grid_lams=grid_50)
    ld50_e4, tre4, _ = solve_lambda_dead(nb50, eps=1e-4, grid_lams=grid_50)
    L0_05 = ld50_05 * v50 if ld50_05 is not None else np.nan
    L0_e4 = ld50_e4 * v50 if ld50_e4 is not None else np.nan
    rel_e4 = abs(L0_e4 / Lam_cf - 1.0)
    print(f"  eps = 0.05: lambda_dead(50) = {ld50_05:.8f}   Lambda_0(50; 0.05) = {L0_05:.6f}")
    print(f"  eps = 1e-4: lambda_dead(50) = {ld50_e4:.8f}   Lambda_0(50; 1e-4) = {L0_e4:.6f}   rel_err vs CF = {rel_e4:.4%}")
    if (0.82 <= L0_05 <= 0.97) and rel_e4 < 0.02:
        v_ai4 = "HOLD"
    elif (0.70 <= L0_05 <= 1.05) and rel_e4 < 0.05:
        v_ai4 = "SNAP"
    else:
        v_ai4 = "KILL"
    print(f"  AI4: {v_ai4}  [{time.time()-t0:.1f}s]")

    # ---------------------------------------------------------------- AI5
    hr("AI5: thermal inversion lambda_inv and monotonicity of G_tot*(lam; 0.5)")
    grid_ai5 = np.geomspace(0.01, 1.0, 25)
    G_vac = []
    G_th = []
    G_th_0, _, x_th_0, I_th_0 = ac.threshold_any_G(0.0, nbar=0.5)
    G_vac_0, _, _, _ = ac.threshold_any_G(0.0, nbar=0.0)
    print(f"  {'lam':>8}  {'G_tot*(0)':>10}  {'G_tot*(0.5)':>11}  {'diff':>10}  {'x*(0.5)':>8}  {'Itr(0.5)':>8}")
    print(f"  {0.0:8.5f}  {G_vac_0:10.4f}  {G_th_0:11.4f}  {G_th_0 - G_vac_0:+10.4f}  {x_th_0:8.4f}  {I_th_0:8.4f}")
    for lam in grid_ai5:
        gv, _, _, _ = ac.threshold_any_G(float(lam), nbar=0.0)
        gt, _, xt, it = ac.threshold_any_G(float(lam), nbar=0.5)
        check_b1(float(lam), gt, EPS, 0.5)
        G_vac.append(gv)
        G_th.append(gt)
        print(f"  {lam:8.5f}  {gv:10.4f}  {gt:11.4f}  {gt - gv:+10.4f}  {xt:8.4f}  {it:8.4f}")
    all_G_th = [G_th_0] + G_th
    max_rise_rel = max((b - a) / a for a, b in zip(all_G_th, all_G_th[1:]))
    mono_5 = max_rise_rel < 0.0
    diffs = [gt - gv for gt, gv in zip(G_th, G_vac)]
    crossings = [(grid_ai5[i], grid_ai5[i + 1]) for i in range(len(diffs) - 1) if diffs[i] * diffs[i + 1] <= 0.0]
    lam_inv = None
    if len(crossings) == 1:
        a, b = crossings[0]
        lam_inv = brentq(
            lambda l: ac.threshold_any_G(l, nbar=0.5)[0] - ac.threshold_any_G(l, nbar=0.0)[0],
            float(a), float(b), xtol=1e-9,
        )
        gv_i, ev_i, xv_i, iv_i = ac.threshold_any_G(lam_inv, nbar=0.0)
        gt_i, et_i, xt_i, it_i = ac.threshold_any_G(lam_inv, nbar=0.5)
        print(f"  Single crossing: lambda_inv = {lam_inv:.6f}  G_tot* = {gt_i:.4f} (vac {gv_i:.4f})  x*(0.5) = {xt_i:.4f}  Itr(0.5) = {it_i:.4f}")
    else:
        print(f"  Crossings found: {crossings}")
    print(f"  G_tot*(lam; 0.5) strictly decreasing: {mono_5} (max relative step = {max_rise_rel:+.3e})")
    if len(crossings) == 1 and (0.22 <= lam_inv <= 0.42) and mono_5:
        v_ai5 = "HOLD"
    elif len(crossings) == 1 and ((0.12 <= lam_inv <= 0.60 and mono_5) or (0.22 <= lam_inv <= 0.42 and max_rise_rel < 0.02)):
        v_ai5 = "SNAP"
    else:
        v_ai5 = "KILL"
    print(f"  AI5: {v_ai5}  [{time.time()-t0:.1f}s]")

    # ---------------------------------------------------------------- AI0d
    hr("AI0d check: B1 bound across all scored evaluations")
    print(f"  {bound_evals} evaluations, {bound_viol} violations -> AI0d: {'PASS' if bound_viol == 0 else 'FAIL'}")

    hr("Summary scorecard")
    print(f"  Checks: AI0a={'PASS' if worst_ai0a < 1e-11 else 'FAIL'}  "
          f"AI0b={'PASS' if ok_0b else 'FAIL'}  AI0c={'PASS' if ok_0c else 'FAIL'}  "
          f"AI0d={'PASS' if bound_viol == 0 else 'FAIL'}")
    print(f"  AI1: {v_ai1} | AI2: {v_ai2} | AI3: {v_ai3} | AI4: {v_ai4} | AI5: {v_ai5}")
    print(f"  Total elapsed: {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
