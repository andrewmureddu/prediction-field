"""
Unregistered diagnostics D1-D4 for Batch AK (written and run after AK1-AK5 were scored).
  D1: Diagnose AK0a pure-loss omega=2 vs omega=0 discrepancy (9.32e-3).
  D2: Sliding half-time window [t0, t0 + T/2] optimum t0*(nbar) across nbar = 0..20.
  D3: Exponential decay rate of interleaved quantum fragment F_odd across T and nbar.
  D4: Vacuum reversal crossover T_RH(omega) across omega = 0.2..5 and RWA.
Author: Gemini 4 Neon (Antigravity), 2026-12-14.
"""
import time
import numpy as np
import akcore as ak


def run_d1():
    print("=" * 72)
    print("D1: Diagnose AK0a pure-loss (lam=1) omega=2 vs omega=0")
    print("=" * 72)
    T, N = 2.0, 32
    fr = ak.half_fragments(N)
    V0 = ak.build_chain_cov(T, N, lam=1.0, omega=0.0, nbar=0.0)
    V2 = ak.build_chain_cov(T, N, lam=1.0, omega=2.0, nbar=0.0)
    for k in ("early", "late", "mid", "odd"):
        d0 = ak.delta_fragment(V0, fr[k])
        d2 = ak.delta_fragment(V2, fr[k])
        print(f"  {k:>5s}: w=0 -> {d0:.10f}, w=2 -> {d2:.10f}, diff={d2-d0:+.6e}")
    print(f"  I_un: w=0 -> {ak.I_un(V0):.10f}, w=2 -> {ak.I_un(V2):.10f}")
    # Check purity and symplectic check on M4(lam=1)
    g = np.sqrt(T / N)
    M4 = ak.mixed_gate(1.0, g)
    Om2 = ak.omega_mat(2)
    print(f"  ||M4 Om M4^T - Om|| = {np.max(np.abs(M4 @ Om2 @ M4.T - Om2)):.3e}")
    th = 0.1
    R2 = np.array([[np.cos(th), np.sin(th)], [-np.sin(th), np.cos(th)]])
    RR = np.block([[R2, np.zeros((2, 2))], [np.zeros((2, 2)), R2]])
    print(f"  ||(R+R) M4 - M4 (R+R)|| = {np.max(np.abs(RR @ M4 - M4 @ RR)):.3e}")
    # Inspect M4 directly!
    print("  M4(lam=1, g=0.25):")
    print(M4)
    # Check V2[0:4, 0:4] vs V0[0:4, 0:4]
    print("  V0_QS:\n", V0[:4, :4])
    print("  V2_QS:\n", V2[:4, :4])
    # Check full purity of V0 and V2
    Om_all = ak.omega_mat(N + 2)
    print(f"  ||V0 Om V0 - Om|| = {np.max(np.abs(V0 @ Om_all @ V0 - Om_all)):.3e}")
    print(f"  ||V2 Om V2 - Om|| = {np.max(np.abs(V2 @ Om_all @ V2 - Om_all)):.3e}")


def run_d2():
    print("\n" + "=" * 72)
    print("D2: Sliding half-time window [t0, t0 + T/2] at T=8, w=pi/2, N=128")
    print("=" * 72)
    T, N, w = 8.0, 128, np.pi / 2.0
    env = list(range(2, N + 2))
    shifts = list(range(0, N // 2 + 1, 4))  # k = 0, 4, 8, ..., 64 (t0/T = 0 .. 0.5)
    for nb in [0.0, 0.5, 1.0, 5.0, 20.0]:
        V = ak.build_chain_cov(T, N, lam=0.0, omega=w, nbar=nb)
        Iu = ak.I_un(V)
        vals = []
        for k in shifts:
            F = env[k : k + N // 2]
            vals.append((k / N, ak.delta_fragment(V, F)))
        best_f, best_d = min(vals, key=lambda x: x[1])
        d_early = vals[0][1]
        d_mid = vals[len(vals) // 2][1]
        d_late = vals[-1][1]
        print(f"  nbar={nb:4.1f} (Iu={Iu:.5e}): early={d_early:.5e}, mid={d_mid:.5e}, late={d_late:.5e} | "
              f"best t0/T={best_f:.4f} (delta={best_d:.5e}, {best_d/d_late:.4f}x late)")
        # Print profile for nbar = 0, 1, 20
        if nb in (0.0, 1.0, 20.0):
            prof = " ".join(f"{f:.3f}:{d:.4e}" for f, d in vals[::2])
            print(f"    profile: {prof}")


def run_d3():
    print("\n" + "=" * 72)
    print("D3: Interleaved F_odd exponential decay across T (nbar=0) and nbar (T=8,12)")
    print("=" * 72)
    w = np.pi / 2.0
    print("(a) Vacuum nbar=0, w=pi/2, N=256:")
    prev = None
    for T in [4.0, 6.0, 8.0, 10.0, 12.0, 16.0]:
        V = ak.build_chain_cov(T, 256, lam=0.0, omega=w, nbar=0.0)
        fr = ak.half_fragments(256)
        de = ak.delta_fragment(V, fr["early"])
        do = ak.delta_fragment(V, fr["odd"])
        dro = ak.delta_read_window(T, 0.0, T, omega=w, nbar=0.0, alpha=0.0, eta_d=0.5)
        rate_str = f"{-np.log(do/prev[1])/(T-prev[0]):.5f}" if prev else "   ---  "
        print(f"  T={T:4.1f}: early={de:.5e}, odd={do:.5e} (rate={rate_str}), R_odd(0.5)={dro:.5e}, R_odd/odd={dro/do:.4f}")
        prev = (T, do)

    print("\n(b) Thermal sweep at w=pi/2, N=128 (T=8 -> 12):")
    for nb in [0.0, 0.25, 0.5, 1.0, 2.0, 5.0, 20.0]:
        V8 = ak.build_chain_cov(8.0, 128, lam=0.0, omega=w, nbar=nb)
        V12 = ak.build_chain_cov(12.0, 128, lam=0.0, omega=w, nbar=nb)
        fr = ak.half_fragments(128)
        o8 = ak.delta_fragment(V8, fr["odd"])
        o12 = ak.delta_fragment(V12, fr["odd"])
        r8 = ak.delta_read_window(8.0, 0.0, 8.0, omega=w, nbar=nb, alpha=0.0, eta_d=0.5)
        r12 = ak.delta_read_window(12.0, 0.0, 12.0, omega=w, nbar=nb, alpha=0.0, eta_d=0.5)
        gh = -0.25 * np.log(o12 / o8)
        gr = -0.25 * np.log(r12 / r8)
        print(f"  nbar={nb:5.2f}: odd(8)={o8:.5e}, odd(12)={o12:.5e}, g_hold={gh:.5f} | g_read(0.5)={gr:.5f}")


def run_d4():
    print("\n" + "=" * 72)
    print("D4: Vacuum reversal crossover T_RH(omega) across omega (nbar=0)")
    print("=" * 72)
    for w, tmax in [(0.2, 6.0), (0.5, 6.0), (1.0, 6.0), (2.0, 5.0), (5.0, 4.5)]:
        def diff(t):
            return (
                ak.delta_read_window(t, 0.0, 0.5 * t, omega=w, nbar=0.0, alpha=0.0, eta_d=1.0)
                - ak.delta_stinespring_contiguous(t, 0.5 * t, w)
            )
        ts = np.linspace(0.2, tmax, 49)
        ds = [diff(t) for t in ts]
        roots = []
        for i in range(len(ts) - 1):
            if ds[i] * ds[i + 1] <= 0:
                roots.append(ak.bisect_root(diff, ts[i], ts[i + 1], tol=1e-6))
        r_str = ", ".join(f"{r:.5f} (wT={w*r:.3f})" for r in roots)
        print(f"  omega={w:5.2f}: T_RH = [{r_str}]")

    # Exact RWA (omega -> inf) vacuum reversal:
    # Read on [0, T/2] gives pure V_c(T/2) with a(T/2) = (1 + th^2 e^{-T/2})/(1 - th^2 e^{-T/2}) (isotropic TMSV!),
    # then forgetting on [T/2, T] adds isotropic N = (T/4) I_2 to S!
    def diff_rwa(t):
        th2 = np.tanh(ak.R0) ** 2
        u = th2 * np.exp(-0.5 * t)
        a_c = (1.0 + u) / (1.0 - u)
        s_c = np.sqrt(a_c * a_c - 1.0)
        V = np.array([
            [a_c, 0, s_c, 0],
            [0, a_c, 0, -s_c],
            [s_c, 0, a_c + 0.25 * t, 0],
            [0, -s_c, 0, a_c + 0.25 * t],
        ], dtype=float)
        dr = ak.I_un(V)
        dh = ak.delta_rwa_mp(t, dps=40)
        return dr - dh

    ts = np.linspace(0.2, 8.0, 79)
    ds = [diff_rwa(t) for t in ts]
    roots = []
    for i in range(len(ts) - 1):
        if ds[i] * ds[i + 1] <= 0:
            roots.append(ak.bisect_root(diff_rwa, ts[i], ts[i + 1], tol=1e-6))
    print(f"  omega=  RWA: T_RH = [{', '.join(f'{r:.5f}' for r in roots)}]")


if __name__ == "__main__":
    t0 = time.time()
    run_d1()
    run_d2()
    run_d3()
    run_d4()
    print(f"\nDiagnostics runtime: {time.time() - t0:.2f} s")
