"""
qc1diag.py — Unregistered post-scoring diagnostics (D1..D4) for Batch QC1.

Run strictly AFTER scoring qc1score.py and indep_qc1.py. Clearly labeled as
unregistered exploration.

D1: Why SACR destroys I(Q:S) — blind RELEASE reset hurts EVEN AT ZERO GATE/READOUT
    ERROR (p2q=0, p_ro=0) via erasure-flag destruction (Knill-Laflamme violation);
    comparison with heralded non-resetting SENSE and post-selection across p2q.
D2: 1-ancilla parity (Phi_1anc) exact stationary state vs worst-case q*_1anc=0.9536
    (slow leakage into the odd-parity |111> trap vs T1 drainage).
D3: Orthogonal quadrature splitting scaling for K_a=1..4, large-sigma Y-only
    pi-phi ambiguity ceiling, and crossover sigma_x(rho) across imperfect correlation.
D4: QC1-5 oracle recovery fraction, quantum-MI vs coherence Jensen shift (gamma*_I
    vs gamma*_C), and Cotton damping on 2X+2Y orthogonal calibration at sigma=1.5.

Authors: Gemini 4 Neon (Antigravity), curated by Andrew Mureddu. CC0 1.0.
"""

import time
import numpy as np
import qc1core as qc


def apply_heralded_d0_cycle(rho_QS, T1, T2, tau, rho_corr, p2q, p_ro, postselect_pass=False):
    """
    One cycle of noisy D0 SENSE WITHOUT blind reset:
      - If postselect_pass=True: returns unnormalized surviving (pass-branch) rho_QS.
      - If postselect_pass=False: measures D0 syndrome with readout error p_ro and
        discards the classical flag WITHOUT resetting data (pure back-action + measurement
        dephasing of pass/fail sectors, keeping |000> orthogonal instead of overwriting).
    """
    rho1 = qc.apply_idle_3q(rho_QS, T1, T2, tau, rho_corr, has_ref_Q=True)
    sigma = np.kron(rho1, qc.P0)
    for j in range(3):
        sigma = qc.apply_noisy_cnot(sigma, 1 + j, 4, p2q, 5)

    M_pass_32 = np.kron(qc.I2, np.kron(qc.I8 - qc.E77, qc.P1))
    M_fail_32 = np.eye(32, dtype=np.complex128) - M_pass_32
    s_p = M_pass_32 @ sigma @ M_pass_32
    s_f = M_fail_32 @ sigma @ M_fail_32

    if postselect_pass:
        sig_out = (1.0 - p_ro) * s_p + p_ro * s_f
        return sig_out[0::2, 0::2] + sig_out[1::2, 1::2]
    else:
        # Both outcomes kept, ancilla traced out, NO reset to |+_L>
        sig_out = s_p + s_f
        return sig_out[0::2, 0::2] + sig_out[1::2, 1::2]


def diag_d1():
    print("=" * 72)
    print("UNREGISTERED D1: BLIND RESET vs NO-RESET vs POST-SELECTION ACROSS p2q")
    print("=" * 72)
    ket_qs = np.zeros(16, dtype=np.complex128)
    ket_qs[4] = 1.0 / np.sqrt(2.0)
    ket_qs[8 + 2] = 1.0 / np.sqrt(2.0)
    rho0 = np.outer(ket_qs, ket_qs.conj())

    # Passive DFS baseline at 100 cycles (40 us)
    rho_dfs = rho0.copy()
    for _ in range(100):
        rho_dfs = qc.apply_idle_3q(rho_dfs, 100.0, 75.0, 0.4, 0.99, has_ref_Q=True)
    I_dfs = qc.mutual_info_QS(rho_dfs, 2, 8)
    print(f"Passive DFS baseline (100 cycles, 40 us): I_DFS = {I_dfs:.6f} bits\n")

    print("  p2q     | p_ro | 1-V_SACR | I_SACR(rst) | I_no_reset | I_ps(pass) | P_all_pass")
    configs = [
        (0.0, 0.0),
        (0.0, 0.02),
        (0.0003, 0.0),
        (0.001, 0.005),
        (0.003, 0.01),
        (0.01, 0.02),
    ]
    for p2q, p_ro in configs:
        r_sacr = rho0.copy()
        r_nr = rho0.copy()
        r_ps = rho0.copy()
        for _ in range(100):
            r_sacr = qc.apply_sacr_cycle(r_sacr, 100.0, 75.0, 0.4, 0.99, p2q, p_ro, mode="D0", has_ref_Q=True)
            r_nr = apply_heralded_d0_cycle(r_nr, 100.0, 75.0, 0.4, 0.99, p2q, p_ro, postselect_pass=False)
            r_ps = apply_heralded_d0_cycle(r_ps, 100.0, 75.0, 0.4, 0.99, p2q, p_ro, postselect_pass=True)
        rho_S = qc.partial_trace(r_sacr, (2, 8), keep=[1])
        al = 1.0 - qc.misalignment_V(rho_S)
        I_s = qc.mutual_info_QS(r_sacr, 2, 8)
        I_nr = qc.mutual_info_QS(r_nr, 2, 8)
        p_pass = float(np.real(np.trace(r_ps)))
        I_ps = qc.mutual_info_QS(r_ps / p_pass, 2, 8) if p_pass > 1e-15 else 0.0
        print(
            f"  {p2q:7.4f} | {p_ro:4.2f} | {al:8.6f} | {I_s:11.6f} | "
            f"{I_nr:10.6f} | {I_ps:10.6f} | {p_pass:10.4e}"
        )


def diag_d2():
    print("\n" + "=" * 72)
    print("UNREGISTERED D2: 1-ANCILLA PARITY (Phi_1anc) TRAJECTORIES & STATIONARY STATE")
    print("=" * 72)
    rho_k = qc.RHO_RESET.copy()
    rho_111 = qc.E77.copy()
    print("  cyc  | V_1anc(from |+_L>) | P_111(from |+_L>) | V_1anc(from |111>) | P_111(from |111>)")
    marks = {0, 1, 10, 50, 100, 250, 500, 1000}
    for c in range(1001):
        if c in marks:
            vk = qc.misalignment_V(rho_k)
            pk7 = float(np.real(rho_k[7, 7]))
            v7 = qc.misalignment_V(rho_111)
            p77 = float(np.real(rho_111[7, 7]))
            print(f"  {c:4d} | {vk:18.6f} | {pk7:17.6f} | {v7:18.6f} | {p77:17.6f}")
        if c < 1000:
            rho_k = qc.apply_sacr_cycle(rho_k, **qc.SHERBROOKE, mode="1anc")
            rho_111 = qc.apply_sacr_cycle(rho_111, **qc.SHERBROOKE, mode="1anc")
    print(f"  Stationary residual ||rho_k(1000) - rho_111(1000)||_1 = {np.sum(np.linalg.svd(rho_k - rho_111, compute_uv=False)):.3e}")


def diag_d3():
    print("\n" + "=" * 72)
    print("UNREGISTERED D3: ORTHOGONAL SPLITTING (K_a=1..4), Y-ONLY CEILING & sigma_x(rho)")
    print("=" * 72)
    print("(a) Bayes coherence across sigma at rho = 1.0, p_ro = 0.02:")
    print("  sigma | C0     | 1Y     | 2Y     | 1X+1Y  | 4Y     | 2X+2Y  | 1X+3Y")
    for s in (0.3, 0.6, 1.0, 1.2, 1.5, 2.0, 2.5, 3.0):
        c0 = np.exp(-0.5 * s ** 2)
        c1y = qc.spectator_bayes_coherence(s, 1.0, ("Y",), n_gh=80)
        c2y = qc.spectator_bayes_coherence(s, 1.0, ("Y", "Y"), n_gh=80)
        cxy = qc.spectator_bayes_coherence(s, 1.0, ("X", "Y"), n_gh=80)
        c4y = qc.spectator_bayes_coherence(s, 1.0, ("Y", "Y", "Y", "Y"), n_gh=80)
        c2x2y = qc.spectator_bayes_coherence(s, 1.0, ("X", "X", "Y", "Y"), n_gh=80)
        c1x3y = qc.spectator_bayes_coherence(s, 1.0, ("X", "Y", "Y", "Y"), n_gh=80)
        print(
            f"  {s:5.2f} | {c0:6.4f} | {c1y:6.4f} | {c2y:6.4f} | {cxy:6.4f} | "
            f"{c4y:6.4f} | {c2x2y:6.4f} | {c1x3y:6.4f}"
        )

    # Analytical large-sigma uniform-phase limit (phi ~ Uniform[0, 2pi]):
    # For 1Y: E[|(1+eta*sin phi)/2 * exp(-i phi)|] -> |E[eta/2 * sin(phi) * (-i sin phi)]| * 2 = eta / 2 = 0.48
    # For 2Y: outcomes (++, --) give |E[(1 + eta^2 sin^2 phi)/4 * cos phi - i*2*eta sin^2 phi/4]| = eta/2 = 0.48!
    # Wait: compute exact uniform-circle integral (1000-pt midpoint) for 1Y, 2Y, 1X+1Y, 4Y, 2X+2Y!
    phi_u = np.linspace(0.0, 2.0 * np.pi, 1024, endpoint=False)
    eta = 0.96
    print("\n  Exact uniform-phase (sigma -> inf) coherence ceilings (eta_ro = 0.96):")
    for name, bases in [
        ("1Y", ("Y",)),
        ("2Y", ("Y", "Y")),
        ("1X+1Y", ("X", "Y")),
        ("4Y", ("Y", "Y", "Y", "Y")),
        ("2X+2Y", ("X", "X", "Y", "Y")),
    ]:
        Ka = len(bases)
        n_out = 1 << Ka
        c_inf = 0.0
        for idx in range(n_out):
            p = np.ones_like(phi_u)
            for j, b in enumerate(bases):
                sgn = 1.0 if ((idx >> (Ka - 1 - j)) & 1) else -1.0
                trig = np.sin(phi_u) if b == "Y" else np.cos(phi_u)
                p *= 0.5 * (1.0 + sgn * eta * trig)
            z = np.mean(p * np.exp(-1j * phi_u))
            c_inf += abs(z)
        print(f"    {name:6s}: C_inf = {c_inf:.6f}  (exact eta/2 = {eta/2:.6f}, eta/sqrt(2) = {eta/np.sqrt(2):.6f})")

    print("\n(b) Crossover sigma_x(rho) where C_{XY}(sigma) == C_{YY}(sigma):")
    print("  rho  | sigma_x   | C_YY(1.5) | C_XY(1.5) | C_XY-C_YY(1.5)")
    for r in (0.50, 0.70, 0.85, 0.95, 1.00):
        c_yy_15 = qc.spectator_bayes_coherence(1.5, r, ("Y", "Y"), n_gh=80)
        c_xy_15 = qc.spectator_bayes_coherence(1.5, r, ("X", "Y"), n_gh=80)
        try:
            sx = qc.bisect_sigma_crossover(rho=r, p_ro=0.02, lo=0.4, hi=2.8)
            sx_s = f"{sx:9.6f}"
        except RuntimeError:
            sx_s = "  no cross"
        print(f"  {r:4.2f} | {sx_s} | {c_yy_15:9.6f} | {c_xy_15:9.6f} | {c_xy_15 - c_yy_15:+14.6f}")


def diag_d4():
    print("\n" + "=" * 72)
    print("UNREGISTERED D4: QC1-5 ORACLE RECOVERY & QUANTUM-MI vs COHERENCE SHIFT")
    print("=" * 72)
    I0 = float(qc.bell_mi_from_coherence(np.exp(-0.5)))
    C0 = float(np.exp(-0.5))
    gammas = np.linspace(0.0, 1.2, 241)

    print("  rho  |  M  | dI_oracle | dI_Cotton | recovery | g*_MI  | g*_Coh | shift")
    for rho, M, seed in [(0.35, 16, 15001), (0.35, 32, 15002), (0.35, 100, 15003), (0.70, 16, 15004), (0.95, 16, 15005)]:
        # Oracle Bayes-optimal 4Y gain
        C_ora = qc.spectator_bayes_coherence(1.0, rho, ("Y", "Y", "Y", "Y"))
        dI_ora = float(qc.bell_mi_from_coherence(C_ora) - I0)

        # Evaluate both mean_dI and mean_dC on same training draws
        eta_ro = 0.96
        rng = np.random.default_rng(seed)
        S_mc = 2500
        Ka = 4
        phi_S = rng.normal(0.0, 1.0, size=(S_mc, M))
        zeta = rng.normal(0.0, 1.0, size=(S_mc, M, Ka))
        phi_A = rho * phi_S[:, :, None] + np.sqrt(1.0 - rho ** 2) * zeta
        m_S = np.where(rng.random((S_mc, M)) < 0.5 * (1.0 + eta_ro * np.sin(phi_S)), 1.0, -1.0)
        M_A = np.where(rng.random((S_mc, M, Ka)) < 0.5 * (1.0 + eta_ro * np.sin(phi_A)), 1.0, -1.0)
        G = np.einsum("smi,smj->sij", M_A, M_A) + 1e-6 * np.eye(Ka)[None, :, :]
        rhs = np.einsum("smi,sm->si", M_A, m_S)
        w_hat = np.linalg.solve(G, rhs[:, :, None])[:, :, 0]
        M_out, Z_out = qc.spectator_phasors_1d(1.0, rho, ("Y",) * Ka, p_ro=0.02, n_gh=64)
        raw_ang = w_hat @ M_out.T

        m_dI = np.empty(len(gammas))
        m_dC = np.empty(len(gammas))
        for i, g in enumerate(gammas):
            zt = np.exp(1j * g * raw_ang) @ Z_out
            c = np.abs(zt)
            m_dC[i] = float(np.mean(c) - C0)
            m_dI[i] = float(np.mean(qc.bell_mi_from_coherence(c)) - I0)

        i_mi = int(np.argmax(m_dI))
        i_c = int(np.argmax(m_dC))
        g_mi = gammas[i_mi]
        g_c = gammas[i_c]
        rec = 100.0 * m_dI[i_mi] / dI_ora
        print(
            f"  {rho:4.2f} | {M:3d} | {dI_ora:+9.5f} | {m_dI[i_mi]:+9.5f} | "
            f"{rec:7.1f}% | {g_mi:6.3f} | {g_c:6.3f} | {g_mi - g_c:+6.3f}"
        )


def main():
    t0 = time.perf_counter()
    diag_d1()
    diag_d2()
    diag_d3()
    diag_d4()
    print(f"\nUNREGISTERED DIAGNOSTICS COMPLETE | elapsed = {time.perf_counter() - t0:.2f} s")


if __name__ == "__main__":
    main()
