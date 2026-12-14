"""
Scoring script for Batch AK: checks AK0a-AK0d and registered forecasts AK1-AK5.
Frozen predictions: knowledge/claude/predictions_gauss_ak.md
  SHA-256: 096e67f7d82faada359bc2600dc378da75974cb287e874f22bc9f2687b20f942
  Registration commit: ba868a9d8f3b324b283ae6d44278b5a349098e36
Author: Gemini 4 Neon (Antigravity), 2026-12-14.
"""
import sys
import time
import numpy as np
import mpmath as mp

import akcore as ak


def run_checks():
    print("=" * 72)
    print("CHECKS AK0a-AK0d (derivable, not counted)")
    print("=" * 72)

    # AK0a: Static QND & pure-loss omega-invariance
    V_qnd = ak.build_chain_cov(4.0, 32, lam=0.0, omega=0.0, nbar=0.0)
    frags = ak.half_fragments(32)
    cf_qnd = ak.delta_static_qnd_cf(4.0, 0.5)
    vals_qnd = {k: ak.delta_fragment(V_qnd, frags[k]) for k in ("early", "late", "mid", "odd")}
    err_qnd = max(abs(v - cf_qnd) for v in vals_qnd.values())

    V_loss0 = ak.build_chain_cov(2.0, 32, lam=1.0, omega=0.0, nbar=0.0)
    V_loss2 = ak.build_chain_cov(2.0, 32, lam=1.0, omega=2.0, nbar=0.0)
    ref_loss = ak.delta_fragment(V_loss0, frags["early"])
    vals_loss = {k: ak.delta_fragment(V_loss2, frags[k]) for k in ("early", "late", "odd")}
    err_loss = max(abs(v - ref_loss) for v in vals_loss.values())
    pass_0a = (err_qnd < 1e-11) and (err_loss < 1e-11)
    print(f"AK0a: static QND cf={cf_qnd:.12f}, max_err={err_qnd:.3e}; "
          f"loss(w=2 vs w=0) ref={ref_loss:.12f}, max_err={err_loss:.3e} -> {'PASS' if pass_0a else 'FAIL'}")

    # AK0b: Global purity duality & causal identity at nbar=0
    T0, N0, w0 = 4.0, 32, 1.5
    V_p = ak.build_chain_cov(T0, N0, lam=0.0, omega=w0, nbar=0.0)
    env = list(range(2, N0 + 2))
    SQ = ak.S_modes(V_p, [0])
    test_sets = {
        "early": env[: N0 // 2],
        "odd": env[0::2],
        "q1": env[: N0 // 4],
        "q3": env[: 3 * N0 // 4],
    }
    max_dual = 0.0
    max_sum = 0.0
    for name, F in test_sets.items():
        Fbar = [m for m in env if m not in F]
        dF = ak.delta_fragment(V_p, F)
        dFb = ak.delta_fragment(V_p, Fbar)
        rhs = 2.0 * SQ - ak.I_pair(V_p, [0], F) - ak.I_pair(V_p, [0], Fbar)
        max_dual = max(max_dual, abs(dF - dFb))
        max_sum = max(max_sum, abs(dF - rhs))

    max_causal = 0.0
    for k_frac, name in [(N0 // 4, "q1"), (N0 // 2, "early"), (3 * N0 // 4, "q3")]:
        F1 = env[:k_frac]
        F2 = env[k_frac:]
        t1 = T0 * k_frac / N0
        V_t1 = ak.build_chain_cov(t1, k_frac, lam=0.0, omega=w0, nbar=0.0)
        d_direct = ak.delta_fragment(V_p, F1)
        d_causal = ak.I_un(V_t1) - ak.I_pair(V_p, [0], F2)
        max_causal = max(max_causal, abs(d_direct - d_causal))

    pass_0b = (max_dual < 1e-11) and (max_sum < 1e-11) and (max_causal < 1e-11)
    print(f"AK0b: max|d(F)-d(Fb)|={max_dual:.3e}, max|d-(2SQ-IF-IFb)|={max_sum:.3e}, "
          f"max|causal|={max_causal:.3e} -> {'PASS' if pass_0b else 'FAIL'}")

    # AK0c: 6-mode Stinespring continuum reduction
    d_stine = ak.delta_stinespring_contiguous(4.0, 2.0, 1.0)
    V64 = ak.build_chain_cov(4.0, 64, lam=0.0, omega=1.0, nbar=0.0)
    V128 = ak.build_chain_cov(4.0, 128, lam=0.0, omega=1.0, nbar=0.0)
    d64 = ak.delta_fragment(V64, ak.half_fragments(64)["early"])
    d128 = ak.delta_fragment(V128, ak.half_fragments(128)["early"])
    e64 = abs(d64 - d_stine)
    e128 = abs(d128 - d_stine)
    ratio_conv = e64 / e128 if e128 > 0 else np.inf
    pass_0c = (e128 < 5e-4) and (ratio_conv > 3.5)
    print(f"AK0c: Stinespring={d_stine:.10f}, N=64 err={e64:.3e}, N=128 err={e128:.3e}, "
          f"e64/e128={ratio_conv:.3f} -> {'PASS' if pass_0c else 'FAIL'}")

    # AK0d: Thermal commutativity at omega=0
    V_th0 = ak.build_chain_cov(4.0, 32, lam=0.0, omega=0.0, nbar=1.0)
    vals_th0 = [ak.delta_fragment(V_th0, frags[k]) for k in ("early", "late", "mid", "odd")]
    spread_th0 = max(vals_th0) - min(vals_th0)
    pass_0d = spread_th0 < 1e-11
    print(f"AK0d: thermal w=0 nbar=1 delta={vals_th0[0]:.10f}, spread={spread_th0:.3e} "
          f"-> {'PASS' if pass_0d else 'FAIL'}")


def run_ak1():
    print("\n" + "=" * 72)
    print("AK1: Orthogonal-quadrature blinding peak & contiguous vs interleaved (T=4, nbar=0)")
    print("=" * 72)
    T = 4.0
    N = 128
    frags = ak.half_fragments(N)
    omegas = [
        ("0", 0.0),
        ("pi/16", np.pi / 16.0),
        ("pi/8", np.pi / 8.0),
        ("pi/4", np.pi / 4.0),
        ("pi/2", np.pi / 2.0),
        ("pi", np.pi),
    ]
    print(f"{'omega':>8s} {'wT/pi':>7s} {'I_un':>10s} {'early':>10s} {'mid':>10s} {'odd':>10s} {'odd/early':>10s} {'Stine(e)':>10s}")
    res = {}
    for label, w in omegas:
        V = ak.build_chain_cov(T, N, lam=0.0, omega=w, nbar=0.0)
        Iu = ak.I_un(V)
        de = ak.delta_fragment(V, frags["early"])
        dm = ak.delta_fragment(V, frags["mid"])
        do = ak.delta_fragment(V, frags["odd"])
        ds = ak.delta_stinespring_contiguous(T, T / 2.0, w)
        res[label] = (Iu, de, dm, do, ds)
        print(f"{label:>8s} {w*T/np.pi:7.3f} {Iu:10.6f} {de:10.6f} {dm:10.6f} {do:10.6f} {do/de:10.6f} {ds:10.6f}")

    # N=256 convergence check at omega = pi
    V256 = ak.build_chain_cov(T, 256, lam=0.0, omega=np.pi, nbar=0.0)
    f256 = ak.half_fragments(256)
    de256 = ak.delta_fragment(V256, f256["early"])
    do256 = ak.delta_fragment(V256, f256["odd"])
    print(f"  Convergence check at omega=pi, N=256: early={de256:.6f}, odd={do256:.6f}, odd/early={do256/de256:.6f}")

    d0 = res["0"][1]
    de_pk = res["pi/8"][1]
    do_pk = res["pi/8"][3]
    de_2pi = res["pi/2"][1]
    de_4pi = res["pi"][1]
    r_pk = do_pk / de_pk

    hold = (
        (de_pk > d0)
        and (0.47 <= de_pk <= 0.62)
        and (abs(de_2pi - 0.1710) < 0.005)
        and (abs(de_4pi - 0.1710) < 0.005)
        and (r_pk <= 0.85)
    )
    snap = (
        (de_pk > d0)
        and (abs(de_2pi - 0.1710) < 0.01)
        and (abs(de_4pi - 0.1710) < 0.01)
        and (do_pk < de_pk)
    )
    verdict = "HOLD" if hold else ("SNAP" if snap else "KILL")
    print(f"AK1 summary: d0={d0:.6f}, early(pi/8)={de_pk:.6f}, odd(pi/8)={do_pk:.6f}, "
          f"odd/early={r_pk:.4f}, early(pi/2)={de_2pi:.6f}, early(pi)={de_4pi:.6f} -> {verdict}")


def run_ak2():
    print("\n" + "=" * 72)
    print("AK2: Exact O(1/T^3) contiguous law vs interleaved scaling (nbar=0)")
    print("=" * 72)
    C3 = ak.C3_rwa_cf()
    print(f"Paper exact C3 = {C3:.6f}")
    print("\n(a) High-precision RWA contiguous delta_RWA(T):")
    print(f"{'T':>8s} {'delta_RWA':>14s} {'T^3 * delta':>14s} {'rel vs C3':>12s}")
    t3_2000 = None
    for T in [4, 8, 12, 20, 40, 400, 2000]:
        d = ak.delta_rwa_mp(T, dps=70)
        t3d = (T ** 3) * d
        rel = t3d / C3 - 1.0
        if T == 2000:
            t3_2000 = t3d
        print(f"{T:8d} {d:14.8e} {t3d:14.6f} {rel:+12.6%}")

    # Bisect T_screen_early at omega = pi/2 (continuum Stinespring)
    w = np.pi / 2.0
    T_scr = ak.bisect_root(lambda t: ak.delta_stinespring_contiguous(t, 0.5 * t, w) - ak.EPS, 4.0, 12.0, tol=1e-7)
    T_scr_0 = ak.bisect_root(lambda t: ak.delta_static_qnd_cf(t, 0.5) - ak.EPS, 10.0, 100.0, tol=1e-7)
    V_chk = ak.build_chain_cov(T_scr, 128, lam=0.0, omega=w, nbar=0.0)
    d_chk = ak.delta_fragment(V_chk, ak.half_fragments(128)["early"])
    print(f"\nT_screen_early(omega=pi/2) = {T_scr:.6f} (N=128 check: delta={d_chk:.6f}); "
          f"static QND T_screen(0) = {T_scr_0:.6f} (speedup {T_scr_0/T_scr:.2f}x)")

    print("\n(b) Full multi-slice chain at omega = pi/2, nbar = 0:")
    print(f"{'T':>6s} {'N':>5s} {'I_un':>10s} {'early':>12s} {'odd':>12s} {'odd/early':>10s}")
    ratios = {}
    early_vals = {}
    odd_vals = {}
    for T in [4.0, 8.0, 12.0]:
        for N in [128, 256]:
            V = ak.build_chain_cov(T, N, lam=0.0, omega=w, nbar=0.0)
            fr = ak.half_fragments(N)
            Iu = ak.I_un(V)
            de = ak.delta_fragment(V, fr["early"])
            do = ak.delta_fragment(V, fr["odd"])
            print(f"{T:6.1f} {N:5d} {Iu:10.6f} {de:12.6e} {do:12.6e} {do/de:10.6f}")
            if N == 256:
                ratios[T] = do / de
                early_vals[T] = de
                odd_vals[T] = do

    rel_2000 = abs(t3_2000 / C3 - 1.0)
    hold = (
        (rel_2000 < 0.015)
        and (5.8 <= T_scr <= 7.6)
        and (odd_vals[8.0] < early_vals[8.0])
        and (odd_vals[12.0] < early_vals[12.0])
        and (ratios[4.0] > ratios[8.0] > ratios[12.0])
    )
    snap = (
        (rel_2000 < 0.03)
        and (5.0 <= T_scr <= 9.0)
        and (odd_vals[12.0] < early_vals[12.0])
    )
    verdict = "HOLD" if hold else ("SNAP" if snap else "KILL")
    print(f"AK2 summary: rel_2000={rel_2000:.5f}, T_scr={T_scr:.5f}, "
          f"odd/early(4,8,12)=({ratios[4.0]:.4f}, {ratios[8.0]:.4f}, {ratios[12.0]:.4f}) -> {verdict}")


def run_ak3():
    print("\n" + "=" * 72)
    print("AK3: Vacuum reversal — holding F_[0,T/2] vs reading R_[0,T/2] (omega=1, nbar=0)")
    print("=" * 72)
    w = 1.0
    Ts = [0.5, 1.0, 2.0, 4.0, 6.0, 8.0, 10.0, 12.0, 16.0]
    print(f"{'T':>6s} {'hold_Stine':>12s} {'hold_N128':>12s} {'read_early':>12s} {'read/hold':>10s} {'diff(R-H)':>12s}")
    holds = {}
    reads = {}
    for T in Ts:
        dh = ak.delta_stinespring_contiguous(T, 0.5 * T, w)
        dr = ak.delta_read_window(T, 0.0, 0.5 * T, omega=w, nbar=0.0, alpha=0.0, eta_d=1.0)
        holds[T] = dh
        reads[T] = dr
        if T in (4.0, 8.0, 12.0):
            V = ak.build_chain_cov(T, 128, lam=0.0, omega=w, nbar=0.0)
            dh128 = ak.delta_fragment(V, ak.half_fragments(128)["early"])
            h128_str = f"{dh128:12.6e}"
        else:
            h128_str = f"{'---':>12s}"
        print(f"{T:6.1f} {dh:12.6e} {h128_str} {dr:12.6e} {dr/dh:10.5f} {dr - dh:+12.5e}")

    # Late-half readout at T = 12
    dr_late12 = ak.delta_read_window(12.0, 6.0, 12.0, omega=w, nbar=0.0, alpha=0.0, eta_d=1.0)
    print(f"\nAt T=12: late-half readout R_[6,12] = {dr_late12:.6e} vs hold F_[0,6] = {holds[12.0]:.6e} "
          f"(ratio {dr_late12/holds[12.0]:.5f})")

    # Count sign changes on fine grid & bisect T_RH
    t_grid = np.linspace(0.5, 16.0, 63)
    diffs = [
        ak.delta_read_window(t, 0.0, 0.5 * t, omega=w, nbar=0.0, alpha=0.0, eta_d=1.0)
        - ak.delta_stinespring_contiguous(t, 0.5 * t, w)
        for t in t_grid
    ]
    crossings = []
    for i in range(len(t_grid) - 1):
        if diffs[i] * diffs[i + 1] <= 0:
            root = ak.bisect_root(
                lambda t: ak.delta_read_window(t, 0.0, 0.5 * t, omega=w, nbar=0.0, alpha=0.0, eta_d=1.0)
                - ak.delta_stinespring_contiguous(t, 0.5 * t, w),
                t_grid[i],
                t_grid[i + 1],
                tol=1e-6,
            )
            crossings.append(root)
    print(f"Crossings on [0.5, 16]: {crossings}")

    unique = len(crossings) == 1
    T_RH = crossings[0] if unique else np.nan
    ratio16 = reads[16.0] / holds[16.0]
    early_hold_wins = (holds[0.5] < reads[0.5]) and (holds[1.0] < reads[1.0])
    late12_wins = dr_late12 < holds[12.0]

    hold = early_hold_wins and unique and (4.5 <= T_RH <= 11.0) and (ratio16 < 0.10) and late12_wins
    snap = early_hold_wins and unique and (reads[16.0] < holds[16.0]) and (2.0 <= T_RH <= 15.0) and (ratio16 < 0.50)
    verdict = "HOLD" if hold else ("SNAP" if snap else "KILL")
    print(f"AK3 summary: T_RH={T_RH:.6f}, read/hold(16)={ratio16:.6f}, late_read(12)<hold={late12_wins} -> {verdict}")


def run_ak4():
    print("\n" + "=" * 72)
    print("AK4: Thermal time-asymmetry — late beats early at nbar > 0, omega > 0")
    print("=" * 72)
    w = np.pi / 2.0
    T = 8.0
    N = 128
    fr = ak.half_fragments(N)
    nbars = [0.1, 0.5, 1.0, 2.0, 5.0, 20.0]
    print("(a) omega = pi/2, T = 8 (a = 2), N = 128:")
    print(f"{'nbar':>6s} {'I_un':>12s} {'early':>12s} {'late':>12s} {'early/Iun':>10s} {'late/Iun':>10s} {'late/early':>11s}")
    res_a = {}
    for nb in nbars:
        V = ak.build_chain_cov(T, N, lam=0.0, omega=w, nbar=nb)
        Iu = ak.I_un(V)
        de = ak.delta_fragment(V, fr["early"])
        dl = ak.delta_fragment(V, fr["late"])
        res_a[nb] = (Iu, de, dl)
        print(f"{nb:6.1f} {Iu:12.6e} {de:12.6e} {dl:12.6e} {de/Iu:10.5f} {dl/Iu:10.5f} {dl/de:11.5f}")

    # N=256 check at nbar=20
    V256 = ak.build_chain_cov(T, 256, lam=0.0, omega=w, nbar=20.0)
    f256 = ak.half_fragments(256)
    Iu256 = ak.I_un(V256)
    de256 = ak.delta_fragment(V256, f256["early"])
    dl256 = ak.delta_fragment(V256, f256["late"])
    print(f"  Convergence check (nbar=20, N=256): early/Iun={de256/Iu256:.5f}, late/Iun={dl256/Iu256:.5f}, late/early={dl256/de256:.5f}")

    print("\n(b) omega = pi, nbar = 20, N = 128 (T = 2 vs T = 8):")
    res_b = {}
    for Tb in [2.0, 8.0]:
        V = ak.build_chain_cov(Tb, N, lam=0.0, omega=np.pi, nbar=20.0)
        Iu = ak.I_un(V)
        de = ak.delta_fragment(V, fr["early"])
        dl = ak.delta_fragment(V, fr["late"])
        res_b[Tb] = (Iu, de, dl)
        print(f"  T={Tb:4.1f}: I_un={Iu:.6e}, early={de:.6e} ({de/Iu:.5f}x), late={dl:.6e} ({dl/Iu:.5f}x), late/early={dl/de:.5f}")

    all_late_beats = all(res_a[nb][2] < res_a[nb][1] for nb in nbars)
    r_e20 = res_a[20.0][1] / res_a[20.0][0]
    r_l20 = res_a[20.0][2] / res_a[20.0][0]
    r_le20 = res_a[20.0][2] / res_a[20.0][1]
    r_l_t2 = res_b[2.0][2] / res_b[2.0][0]

    hold = (
        all_late_beats
        and (1.65 <= r_e20 <= 2.05)
        and (0.35 <= r_l20 <= 0.45)
        and (0.19 <= r_le20 <= 0.25)
        and (1.35 <= r_l_t2 <= 1.70)
    )
    snap = (
        all_late_beats
        and (r_e20 > 1.0)
        and (r_l20 < 1.0)
        and (r_l_t2 > 1.0)
        and (abs(r_e20 / 1.80 - 1.0) <= 0.20)
        and (abs(r_l20 / 0.393 - 1.0) <= 0.20)
        and (abs(r_le20 / 0.218 - 1.0) <= 0.20)
        and (abs(r_l_t2 / 1.552 - 1.0) <= 0.20)
    )
    verdict = "HOLD" if hold else ("SNAP" if snap else "KILL")
    print(f"AK4 summary: all_late<early={all_late_beats}, e/Iu(20)={r_e20:.4f}, l/Iu(20)={r_l20:.4f}, "
          f"l/e(20)={r_le20:.4f}, l/Iu(T=2)={r_l_t2:.4f} -> {verdict}")


def run_ak5():
    print("\n" + "=" * 72)
    print("AK5: Thermal geometry hierarchy & interleaved quantum vs classical rates (nbar=1, w=pi/2)")
    print("=" * 72)
    w = np.pi / 2.0
    nb = 1.0
    Ts = [4.0, 8.0, 12.0]
    print(f"{'T':>5s} {'N':>4s} {'I_un':>11s} {'early':>11s} {'mid':>11s} {'late':>11s} {'odd':>11s} {'R_odd(0.5)':>11s} {'R_odd_time*':>11s}")
    data = {}
    for T in Ts:
        Ns = [128, 256] if T == 12.0 else [128]
        for N in Ns:
            V = ak.build_chain_cov(T, N, lam=0.0, omega=w, nbar=nb)
            fr = ak.half_fragments(N)
            Iu = ak.I_un(V)
            de = ak.delta_fragment(V, fr["early"])
            dm = ak.delta_fragment(V, fr["mid"])
            dl = ak.delta_fragment(V, fr["late"])
            do = ak.delta_fragment(V, fr["odd"])
            dro = ak.delta_read_window(T, 0.0, T, omega=w, nbar=nb, alpha=0.0, eta_d=0.5)
            drot = ak.delta_read_time_interleaved(T, N, omega=w, nbar=nb, alpha=0.0)
            print(f"{T:5.1f} {N:4d} {Iu:11.5e} {de:11.5e} {dm:11.5e} {dl:11.5e} {do:11.5e} {dro:11.5e} {drot:11.5e}")
            if (T != 12.0 and N == 128) or (T == 12.0 and N == 256):
                data[T] = {
                    "Iu": Iu, "early": de, "mid": dm, "late": dl,
                    "odd": do, "R_odd": dro, "R_odd_time": drot,
                }

    print("* Note: R_odd(0.5) is the registered eta_d=0.5 vacuum-BS homodyne readout; "
          "R_odd_time is the exact discrete odd-slice thermal-discard readout (diagnostic comparison).")

    g_hold = -0.25 * np.log(data[12.0]["odd"] / data[8.0]["odd"])
    g_read = -0.25 * np.log(data[12.0]["R_odd"] / data[8.0]["R_odd"])
    g_read_time = -0.25 * np.log(data[12.0]["R_odd_time"] / data[8.0]["R_odd_time"])
    print(f"\nEffective decay rates on [8, 12]: hold_odd={g_hold:.5f}, read_odd(eta_d=0.5)={g_read:.5f}, "
          f"read_odd_time={g_read_time:.5f}")

    d8 = data[8.0]
    d12 = data[12.0]
    hier8 = (
        d8["R_odd"] < d8["odd"] < d8["late"] < d8["mid"] < d8["early"] < d8["Iu"]
    )
    contig8 = d8["late"] < d8["mid"] < d8["early"]
    hold = (
        hier8
        and (0.35 <= g_hold <= 0.65)
        and (d8["R_odd"] < d8["odd"])
        and (d12["R_odd"] < d12["odd"])
        and (g_read > g_hold)
        and (0.72 <= g_read <= 0.92)
    )
    snap = (
        contig8
        and (d12["odd"] < d12["late"])
        and (d12["R_odd"] < d12["odd"])
        and (g_read > g_hold)
    )
    verdict = "HOLD" if hold else ("SNAP" if snap else "KILL")
    print(f"AK5 summary: full_hier_T8={hier8}, contig_order_T8={contig8}, "
          f"g_hold={g_hold:.4f}, g_read={g_read:.4f} -> {verdict}")


if __name__ == "__main__":
    t0 = time.time()
    print(f"Batch AK scoring run | Python {sys.version.split()[0]}, numpy {np.__version__}, mpmath {mp.__version__}")
    run_checks()
    run_ak1()
    run_ak2()
    run_ak3()
    run_ak4()
    run_ak5()
    print(f"\nTotal runtime: {time.time() - t0:.2f} s")
