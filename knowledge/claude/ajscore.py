"""
Scoring script for Batch AJ: continuous diffusive monitoring, Riccati screening, and the rate form of MBF.
Author: Gemini 4 Neon (Antigravity), 2026-12-14.
Predictions: predictions_gauss_aj.md (SHA-256 58f220718973c9b8..., frozen 2026-12-14 09:18:09 UTC, commit 80b8e3f).
"""
import sys, time
import numpy as np
import ajcore as aj

R0 = aj.R0
EPS = aj.EPS


def hr(t):
    print("\n" + "=" * 78 + f"\n{t}\n" + "=" * 78)


def find_crossings_delta(t_max, n_grid=401, **kwargs):
    """Evaluate Delta(t) on a dense grid in [1e-3, t_max] and return refined sign-change roots."""
    grid = np.unique(np.concatenate([
        np.geomspace(1e-3, min(1.0, t_max), 120),
        np.linspace(min(1.0, t_max), t_max, n_grid),
    ]))
    Vu = aj.evolve_cov(grid, lam=kwargs["lam"], omega=kwargs["omega"], nbar=kwargs.get("nbar", 0.0),
                       kind="un", r=kwargs.get("r", R0), rtol=1e-12, atol=1e-14)
    Vc = aj.evolve_cov(grid, lam=kwargs["lam"], omega=kwargs["omega"], nbar=kwargs.get("nbar", 0.0),
                       kind=kwargs.get("kind", "hom"), alpha=kwargs.get("alpha", 0.0),
                       eta_d=kwargs.get("eta_d", 1.0), r=kwargs.get("r", R0), rtol=1e-12, atol=1e-14)
    ds = np.array([aj.I_QS(c) - aj.I_QS(u) for c, u in zip(Vc, Vu)])
    roots = []
    for i in range(len(ds) - 1):
        if ds[i] == 0.0:
            roots.append(float(grid[i]))
        elif ds[i] * ds[i + 1] < 0.0:
            a, b = float(grid[i]), float(grid[i + 1])
            Vu_a, Vc_a = Vu[i], Vc[i]
            rhs_u = aj._make_rhs(kwargs["lam"], kwargs["omega"], kwargs.get("nbar", 0.0), "un", 0.0, 1.0)
            rhs_c = aj._make_rhs(kwargs["lam"], kwargs["omega"], kwargs.get("nbar", 0.0),
                                 kwargs.get("kind", "hom"), kwargs.get("alpha", 0.0), kwargs.get("eta_d", 1.0))
            ms = 0.2 / max(kwargs["omega"], 0.5)

            def d_loc(t):
                if t <= a:
                    return aj.I_QS(Vc_a) - aj.I_QS(Vu_a)
                dt_l = t - a
                vu = aj.dopri5_integrate(rhs_u, Vu_a.ravel(), [dt_l], rtol=1e-12, atol=1e-14, max_step=min(ms, dt_l))[0].reshape(4, 4)
                vc = aj.dopri5_integrate(rhs_c, Vc_a.ravel(), [dt_l], rtol=1e-12, atol=1e-14, max_step=min(ms, dt_l))[0].reshape(4, 4)
                return aj.I_QS(0.5 * (vc + vc.T)) - aj.I_QS(0.5 * (vu + vu.T))

            root = aj.bisect_root(d_loc, a, b, xtol=1e-10)
            roots.append(float(root))
    return roots, float(np.min(ds)), float(grid[int(np.argmin(ds))]), float(ds[-1])


def main():
    t0 = time.time()
    print(f"Python {sys.version.split()[0]} | numpy {np.__version__}")

    # ---------------------------------------------------------------- AJ0a
    hr("AJ0a check: static QND (omega=0) vs Addendum F closed form & p-eraser survival")
    worst_static = 0.0
    for t in (1e-3, 0.1, 0.27375, 1.0, 10.0):
        d_ode, ic_ode, iu_ode = aj.delta_at(t, lam=0.0, omega=0.0, alpha=0.0)
        d_cf, ic_cf, iu_cf = aj.static_qnd_delta_cf(t, R0)
        worst_static = max(worst_static, abs(d_ode - d_cf))
    t_cross_0 = aj.bisect_root(lambda t: aj.delta_at(t, lam=0.0, omega=0.0, alpha=0.0)[0], 0.1, 0.5, xtol=1e-10)
    # p-eraser at omega=2.0, nbar=0.5, eta_d=1.0
    grid_er = np.linspace(0.0, 10.0, 51)
    V_er = aj.evolve_cov(grid_er, lam=0.0, omega=2.0, nbar=0.5, kind="hom", alpha=0.5 * np.pi, eta_d=1.0)
    I0 = 2.0 * aj.f_ent1(np.cosh(2.0 * R0))
    worst_er = max(abs(aj.I_QS(V) - I0) for V in V_er)
    ok_0a = (worst_static < 1e-9) and (abs(t_cross_0 - 0.27375) < 1e-5) and (worst_er < 1e-10)
    print(f"  static QND worst |ODE - CF| = {worst_static:.3e} bits | t_x(0) = {t_cross_0:.6f} (ref 0.27375)")
    print(f"  p-eraser (omega=2, nbar=0.5) worst |I_c - 2f(c)| = {worst_er:.3e} bits")
    print(f"  AJ0a: {'PASS' if ok_0a else 'FAIL'}  [{time.time()-t0:.2f}s]")

    # ---------------------------------------------------------------- AJ0b
    hr("AJ0b check: purity conservation at eta_d=1, nbar=0 across (lam, omega, alpha)")
    worst_pur = 0.0
    worst_2e = 0.0
    ts_p = np.linspace(0.0, 10.0, 41)
    for lam, om, al in ((0.0, 1.0, 0.0), (0.0, 2.0, 0.7), (1.0, 0.0, 0.0), (1.0, 1.5, 0.4)):
        Vs = aj.evolve_cov(ts_p, lam=lam, omega=om, nbar=0.0, kind="hom", alpha=al, eta_d=1.0)
        for V in Vs:
            worst_pur = max(worst_pur, aj.purity_err(V))
            worst_2e = max(worst_2e, abs(aj.I_QS(V) - 2.0 * aj.S_mode(V, 0)))
    ok_0b = (worst_pur < 1e-8) and (worst_2e < 1e-9)
    print(f"  worst ||V Omega V - Omega||_inf = {worst_pur:.3e} | worst |I_c - 2 S(Q)| = {worst_2e:.3e} bits")
    print(f"  AJ0b: {'PASS' if ok_0b else 'FAIL'}  [{time.time()-t0:.2f}s]")

    # ---------------------------------------------------------------- AJ0c
    hr("AJ0c check: steady-state Riccati fixed point V_SS*(40) vs closed form")
    worst_ss = 0.0
    worst_nu = 0.0
    for om, nb, etad in ((0.5, 0.0, 1.0), (1.0, 0.0, 1.0), (1.0, 0.0, 0.5), (1.0, 0.5, 1.0), (1.0, 0.5, 0.5)):
        V40 = aj.evolve_single(40.0, lam=0.0, omega=om, nbar=nb, kind="hom", alpha=0.0, eta_d=etad)
        Vss_ode = V40[2:, 2:]
        Vss_cf, nu_cf, gI_cf = aj.steady_state_cf(om, nb, etad)
        err_v = float(np.max(np.abs(Vss_ode - Vss_cf)))
        nu_ode = np.sqrt(max(np.linalg.det(Vss_ode), 1.0))
        err_nu = abs(nu_ode - nu_cf)
        worst_ss = max(worst_ss, err_v)
        worst_nu = max(worst_nu, err_nu)
        print(f"  (om={om:<3}, nb={nb:<3}, eta_d={etad:<3}): err_V={err_v:.2e}, nu_S={nu_ode:.7f} vs {nu_cf:.7f}, gamma_I={gI_cf:.5f}")
    ok_0c = (worst_ss < 1e-7) and (worst_nu < 1e-7)
    print(f"  AJ0c: {'PASS' if ok_0c else 'FAIL'}  [{time.time()-t0:.2f}s]")

    # ---------------------------------------------------------------- AJ0d
    hr("AJ0d check: pure-loss (lam=1, omega=0) Riccati vs closed forms")
    worst_loss = 0.0
    for t in (0.5, 2.0, 5.0):
        V_het = aj.evolve_single(t, lam=1.0, omega=0.0, nbar=0.0, kind="het", eta_d=1.0)
        V_hom = aj.evolve_single(t, lam=1.0, omega=0.0, nbar=0.0, kind="hom", alpha=0.0, eta_d=1.0)
        Iu_cf, Ih_cf, Ihm_cf, n_het, ax_cf, ap_cf = aj.pure_loss_closed_forms(t, R0)
        err_het = abs((V_het[2, 2] - 1.0) * 0.5 - n_het)
        err_hom = max(abs(V_hom[2, 2] - ax_cf), abs(V_hom[3, 3] - ap_cf))
        worst_loss = max(worst_loss, err_het, err_hom)
    ok_0d = worst_loss < 1e-8
    print(f"  worst |ODE - CF| across t in (0.5, 2, 5) = {worst_loss:.3e}")
    print(f"  AJ0d: {'PASS' if ok_0d else 'FAIL'}  [{time.time()-t0:.2f}s]")

    # ---------------------------------------------------------------- AJ1
    hr("AJ1: short-time MBF rate form and universal +(c*omega^2/16) t^3 log2(1/t) shift")
    c0 = float(np.cosh(2.0 * R0))
    om1 = 2.0
    target_coeff = c0 * (om1 ** 2) / 16.0
    print(f"  Derived leading coefficient c*omega^2/16 = {target_coeff:.8f} (omega={om1}, r0={R0})")
    univ_ok = True
    pos_ok = True
    R_vals = {}
    for label, al in (("x (alpha=0)", 0.0), ("p (alpha=pi/2)", 0.5 * np.pi)):
        R_vals[label] = {}
        for t in (1e-2, 1e-3):
            d_w, _, _ = aj.delta_at(t, lam=0.0, omega=om1, alpha=al)
            d_0, _, _ = aj.delta_at(t, lam=0.0, omega=0.0, alpha=al)
            diff = d_w - d_0
            rel = abs(diff) / abs(d_0)
            R_t = diff / (t ** 3 * np.log2(1.0 / t))
            R_vals[label][t] = (R_t, rel, diff)
            if t == 1e-3 and rel >= 1e-4:
                univ_ok = False
            if diff <= 0.0:
                pos_ok = False
            print(f"  {label:<15} t={t:<6}: d(w)-d(0) = {diff:+.4e} (rel {rel:.2e}) | R(t) = {R_t:.6f}")
    r3_vals = [R_vals[k][1e-3][0] for k in R_vals]
    r2_vals = [R_vals[k][1e-2][0] for k in R_vals]
    shrink_ok = all(abs(r3 - target_coeff) < abs(r2 - target_coeff) for r3, r2 in zip(r3_vals, r2_vals))
    if univ_ok and pos_ok and all(0.25 <= r <= 0.52 for r in r3_vals) and shrink_ok:
        v_aj1 = "HOLD"
    elif univ_ok and pos_ok and all(0.15 <= r <= 0.70 for r in r3_vals):
        v_aj1 = "SNAP"
    else:
        v_aj1 = "KILL"
    print(f"  univ={univ_ok}, pos={pos_ok}, shrink={shrink_ok} -> AJ1: {v_aj1}  [{time.time()-t0:.2f}s]")

    # ---------------------------------------------------------------- AJ2
    hr("AJ2: oscillator-accelerated exponential screening & RWA saturation")
    t_rwa_cf = aj.rwa_screen_cf(R0, EPS)
    print(f"  Closed-form RWA limit t_screen(inf) = {t_rwa_cf:.6f}")
    ts_map = {}
    for om in (0.0, 0.2, 0.5, 1.0, 2.0, 5.0, 20.0):
        ts = aj.find_t_screen(lam=0.0, omega=om, nbar=0.0, kind="hom", alpha=0.0, eta_d=1.0, r=R0, eps=EPS)
        ts_map[om] = ts
        a_s = aj.steady_state_cf(om)[2] if om > 0 else 0.0
        print(f"  omega = {om:5.1f}: t_screen = {ts:8.5f}  (speedup {ts_map[0.0]/ts:6.2f}x)  a*(om) = {a_s:.5f}")
    # Late-time exponential decay rate on [14, 18]
    g_ratios = {}
    for om in (0.5, 1.0):
        V14, V18 = aj.evolve_cov([14.0, 18.0], lam=0.0, omega=om, nbar=0.0, kind="hom", alpha=0.0, eta_d=1.0)
        I14, I18 = aj.I_QS(V14), aj.I_QS(V18)
        g_eff = -np.log(I18 / I14) / 4.0
        a_s = aj.steady_state_cf(om)[2]
        g_ratios[om] = g_eff / a_s
        print(f"  decay [14,18] omega={om}: I(14)={I14:.3e}, I(18)={I18:.3e}, gamma_eff={g_eff:.5f} vs a*={a_s:.5f} (ratio {g_ratios[om]:.4f})")
    ts1 = ts_map[1.0]
    ts20 = ts_map[20.0]
    rel20 = abs(ts20 / t_rwa_cf - 1.0)
    if (4.5 <= ts1 <= 6.2) and (rel20 < 0.02) and all(0.85 <= g_ratios[om] <= 1.05 for om in (0.5, 1.0)):
        v_aj2 = "HOLD"
    elif (3.5 <= ts1 <= 8.0) and (rel20 < 0.06) and all(0.75 <= g_ratios[om] <= 1.15 for om in (0.5, 1.0)):
        v_aj2 = "SNAP"
    else:
        v_aj2 = "KILL"
    print(f"  t_screen(1)={ts1:.5f}, rel20={rel20:.4%}, g_ratios={g_ratios} -> AJ2: {v_aj2}  [{time.time()-t0:.2f}s]")

    # ---------------------------------------------------------------- AJ3
    hr("AJ3: Monitoring-Beats-Forgetting crossing t_x(omega) rises with omega")
    tx_map = {}
    single_ok_3 = True
    for om in (0.0, 0.5, 1.0, 2.0, 5.0, 20.0):
        roots, dmin, tmin, d_end = find_crossings_delta(10.0, lam=0.0, omega=om, nbar=0.0, kind="hom", alpha=0.0, eta_d=1.0)
        tx = roots[0] if len(roots) >= 1 else None
        tx_map[om] = tx
        if len(roots) != 1 or d_end >= 0.0:
            single_ok_3 = False
        print(f"  omega = {om:5.1f}: crossings = {[round(x, 6) for x in roots]}  min_Delta = {dmin:+.5f} at t={tmin:.2f}  Delta(10)={d_end:+.5f}")
    tx0, tx20 = tx_map[0.0], tx_map[20.0]
    if single_ok_3 and (tx20 > tx0) and (0.38 <= tx20 <= 0.48):
        v_aj3 = "HOLD"
    elif single_ok_3 and (tx20 > tx0) and (0.31 <= tx20 <= 0.58):
        v_aj3 = "SNAP"
    else:
        v_aj3 = "KILL"
    print(f"  single={single_ok_3}, tx(0)={tx0:.6f}, tx(20)={tx20:.6f} -> AJ3: {v_aj3}  [{time.time()-t0:.2f}s]")

    # ---------------------------------------------------------------- AJ4
    hr("AJ4: pure photon-loss (lam=1, omega=0) critical squeezing r_crit = arsinh(1)")
    r_crit_cf = float(np.arcsinh(1.0))
    print(f"  Derived r_crit = arsinh(1) = {r_crit_cf:.7f}")
    het_cross = {}
    hom_pos = {}
    for r_val in (0.5, 0.85, 1.0, 1.5, 2.0):
        r_het, dmin_h, tmin_h, dend_h = find_crossings_delta(12.0, lam=1.0, omega=0.0, nbar=0.0, kind="het", eta_d=1.0, r=r_val)
        r_hom, dmin_m, tmin_m, dend_m = find_crossings_delta(12.0, lam=1.0, omega=0.0, nbar=0.0, kind="hom", alpha=0.0, eta_d=1.0, r=r_val)
        het_cross[r_val] = len(r_het) > 0
        hom_pos[r_val] = (dmin_m > 0.0)
        print(f"  r0 = {r_val:4.2f}: HET roots={[round(x,4) for x in r_het]} min={dmin_h:+.3e} | "
              f"HOM roots={[round(x,4) for x in r_hom]} min={dmin_m:+.3e} (at t={tmin_m:.2f})")
    # Bisect r_crit on t in [1e-3, 12] directly via ODE grid minimum
    grid_rc = np.unique(np.concatenate([np.geomspace(1e-3, 1.0, 80), np.linspace(1.0, 12.0, 180)]))

    def min_delta_het(rv):
        Vu = aj.evolve_cov(grid_rc, lam=1.0, omega=0.0, nbar=0.0, kind="un", r=rv, rtol=1e-12, atol=1e-14)
        Vc = aj.evolve_cov(grid_rc, lam=1.0, omega=0.0, nbar=0.0, kind="het", eta_d=1.0, r=rv, rtol=1e-12, atol=1e-14)
        return float(min(aj.I_QS(c) - aj.I_QS(u) for c, u in zip(Vc, Vu)))
    r_lo, r_hi = 0.85, 1.0
    for _ in range(20):
        mid = 0.5 * (r_lo + r_hi)
        if min_delta_het(mid) <= 0.0:
            r_hi = mid
        else:
            r_lo = mid
    r_crit_meas = 0.5 * (r_lo + r_hi)
    print(f"  Measured heterodyne r_crit on t<=12: {r_crit_meas:.6f} (CF arsinh(1) = {r_crit_cf:.6f})")
    het_signs_ok = (not het_cross[0.5]) and (not het_cross[0.85]) and het_cross[1.0] and het_cross[1.5] and het_cross[2.0]
    hom_all_pos = all(hom_pos[rv] for rv in (0.5, 0.85, 1.0, 1.5, 2.0))
    hom_up15_pos = all(hom_pos[rv] for rv in (0.5, 0.85, 1.0, 1.5))
    if het_signs_ok and (0.875 <= r_crit_meas <= 0.915) and hom_all_pos:
        v_aj4 = "HOLD"
    elif (not het_cross[0.5]) and het_cross[1.5] and (0.80 <= r_crit_meas <= 0.98) and hom_up15_pos:
        v_aj4 = "SNAP"
    else:
        v_aj4 = "KILL"
    print(f"  het_signs={het_signs_ok}, r_crit={r_crit_meas:.6f}, hom_all_pos={hom_all_pos} -> AJ4: {v_aj4}  [{time.time()-t0:.2f}s]")

    # ---------------------------------------------------------------- AJ5
    hr("AJ5: continuous-time Cotton non-monotonicity (eta_d) & thermal speedup (nbar) at omega=1")
    etas_5 = [0.05, 0.1, 0.2, 0.35, 0.5, 0.65, 0.8, 0.9, 1.0]
    ts_eta = {}
    print("  (a) Varying detector efficiency eta_d (nbar=0, omega=1):")
    for etad in etas_5:
        ts = aj.find_t_screen(lam=0.0, omega=1.0, nbar=0.0, kind="hom", alpha=0.0, eta_d=etad)
        ts_eta[etad] = ts
        _, nus, gI = aj.steady_state_cf(1.0, 0.0, etad)
        print(f"    eta_d = {etad:4.2f}: t_screen = {ts:8.5f}  (ratio vs 1.0: {ts / (ts_eta[1.0] if 1.0 in ts_eta else ts):.4f})  nu_S*={nus:.4f}  gamma_I={gI:.4f}")
    # Print ratio vs eta_d=1 cleanly and refine minimum
    t_ideal = ts_eta[1.0]
    best_grid_eta = min(etas_5, key=lambda e: ts_eta[e])
    # Fine grid around best_grid_eta
    idx_b = etas_5.index(best_grid_eta)
    e_lo = etas_5[max(idx_b - 1, 0)]
    e_hi = etas_5[min(idx_b + 1, len(etas_5) - 1)]
    fine_etas = np.linspace(e_lo, e_hi, 25)
    fine_ts = [aj.find_t_screen(lam=0.0, omega=1.0, nbar=0.0, kind="hom", alpha=0.0, eta_d=float(e)) for e in fine_etas]
    bi = int(np.argmin(fine_ts))
    eta_star = float(fine_etas[bi])
    t_star = float(fine_ts[bi])
    ratio_star = t_star / t_ideal
    print(f"    Best imperfect detector: eta_d* = {eta_star:.4f}, t_screen = {t_star:.5f} vs ideal {t_ideal:.5f} (ratio {ratio_star:.4f})")
    print(f"    Low efficiency check: t_screen(0.05) = {ts_eta[0.05]:.5f} > ideal {t_ideal:.5f}: {ts_eta[0.05] > t_ideal}")

    nbs_5 = [0.0, 0.1, 0.5, 1.0, 2.0]
    ts_nb = {}
    print("  (b) Varying thermal occupation nbar (eta_d=1, omega=1):")
    for nb in nbs_5:
        ts = aj.find_t_screen(lam=0.0, omega=1.0, nbar=nb, kind="hom", alpha=0.0, eta_d=1.0)
        ts_nb[nb] = ts
        _, nus, gI = aj.steady_state_cf(1.0, nb, 1.0)
        print(f"    nbar = {nb:4.1f}: t_screen = {ts:8.5f}  (ratio vs 0: {ts / ts_nb[0.0]:.4f})  nu_S*={nus:.4f}  gamma_I={gI:.4f}")
    dec_nb = all(ts_nb[b] < ts_nb[a] for a, b in zip(nbs_5, nbs_5[1:]))
    rat_nb2 = ts_nb[2.0] / ts_nb[0.0]

    part_a_hold = (0.25 <= eta_star <= 0.90) and (ratio_star <= 0.90) and (ts_eta[0.05] > t_ideal)
    part_a_snap = (t_star < t_ideal) and (ts_eta[0.05] > t_ideal)
    part_b_hold = dec_nb and (0.30 <= rat_nb2 <= 0.70)
    part_b_snap = dec_nb and (0.20 <= rat_nb2 <= 0.85)
    if part_a_hold and part_b_hold:
        v_aj5 = "HOLD"
    elif part_a_snap and part_b_snap:
        v_aj5 = "SNAP"
    else:
        v_aj5 = "KILL"
    print(f"  part_a_hold={part_a_hold} (eta*={eta_star:.4f}, rat={ratio_star:.4f}), part_b_hold={part_b_hold} (dec={dec_nb}, rat2={rat_nb2:.4f}) -> AJ5: {v_aj5}  [{time.time()-t0:.2f}s]")

    hr("Summary scorecard")
    print(f"  Checks: AJ0a={'PASS' if ok_0a else 'FAIL'}  AJ0b={'PASS' if ok_0b else 'FAIL'}  "
          f"AJ0c={'PASS' if ok_0c else 'FAIL'}  AJ0d={'PASS' if ok_0d else 'FAIL'}")
    print(f"  AJ1: {v_aj1} | AJ2: {v_aj2} | AJ3: {v_aj3} | AJ4: {v_aj4} | AJ5: {v_aj5}")
    print(f"  Total elapsed: {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
