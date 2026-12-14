"""
Independent discrete-slice audit for Batch AJ: imports NONE of ajcore, ajscore, gauss_core, or aicore.
Constructs explicit discrete-time collision + Schur-complement sequences (expm gates, finite dt,
refined dt -> dt/2) and computes entropies from |eigvals(1j * Omega @ V)|.
Author: Gemini 4 Neon (Antigravity), 2026-12-14.
"""
import time
import numpy as np

R0 = 0.5
EPS = 0.05


def expm_taylor(A, order=24):
    """Pure-NumPy matrix exponential via Taylor series (exact to 1e-16 for ||A|| <= 1)."""
    out = np.eye(A.shape[0], dtype=float)
    term = np.eye(A.shape[0], dtype=float)
    for k in range(1, order + 1):
        term = (term @ A) / k
        out = out + term
    return out


def ent_g(nu):
    t = np.maximum(0.5 * (np.asarray(nu, float) - 1.0), 0.0)
    out = (1.0 + t) * np.log1p(t) / np.log(2.0)
    m = t > 0.0
    out[m] -= t[m] * np.log2(t[m])
    return float(out.sum())


def omega_mat(n):
    return np.kron(np.eye(n), np.array([[0.0, 1.0], [-1.0, 0.0]]))


def S_eig(V, modes):
    ix = [2 * m + q for m in modes for q in (0, 1)]
    W = V[np.ix_(ix, ix)]
    ev = np.linalg.eigvals(1j * omega_mat(len(modes)) @ W)
    nu = np.sort(np.abs(ev.real))[::2]
    return ent_g(nu)


def I_eig(V):
    return S_eig(V, [0]) + S_eig(V, [1]) - S_eig(V, [0, 1])


def init_tmsv(r=R0):
    c, s = np.cosh(2.0 * r), np.sinh(2.0 * r)
    return np.array([
        [c, 0, s, 0],
        [0, c, 0, -s],
        [s, 0, c, 0],
        [0, -s, 0, c],
    ], dtype=float)


def discrete_run(T, dt, lam=0.0, omega=0.0, nbar=0.0, kind="hom", alpha=0.0, eta_d=1.0, r=R0, track=False):
    """
    Explicit Strang-split discrete-time collision + Gaussian Schur-complement stepper:
      half rotation -> mixed collision gate M(lam, sqrt(dt)) -> readout/trace -> half rotation.
    Strang splitting gives O(dt^2) global accuracy!
    """
    nsteps = int(round(T / dt))
    dt = T / nsteps
    v = 2.0 * nbar + 1.0
    g = np.sqrt(dt)

    # Half-step rotation on S (4x4 on Q,S)
    th = 0.5 * omega * dt
    Rhalf = np.eye(4)
    Rhalf[2:, 2:] = [[np.cos(th), np.sin(th)], [-np.sin(th), np.cos(th)]]

    # Exact mixed collision gate on (S, E) via expm (4x4 -> embed into 6x6 on Q, S, E)
    Ag = np.array([
        [0.0, 0.0, -lam * g, 0.0],
        [0.0, 0.0, 0.0, -g],
        [g, 0.0, 0.0, 0.0],
        [0.0, lam * g, 0.0, 0.0],
    ])
    M4 = expm_taylor(Ag)
    M6 = np.eye(6)
    M6[2:, 2:] = M4

    # Readout rotation on E for homodyne at angle alpha
    ca, sa = np.cos(alpha), np.sin(alpha)
    Re = np.eye(6)
    Re[4:, 4:] = [[ca, sa], [-sa, ca]]
    sig_hom = (1.0 - eta_d) / eta_d
    sig_het = (2.0 - eta_d) / eta_d

    V_un = init_tmsv(r)
    V_c = init_tmsv(r)
    hist_t, hist_Ic, hist_Iu = [0.0], [I_eig(V_c)], [I_eig(V_un)]

    for k in range(1, nsteps + 1):
        # 1. Half-step rotation on Q,S
        V_un = Rhalf @ V_un @ Rhalf.T
        V_c = Rhalf @ V_c @ Rhalf.T

        # 2. Unconditional collision + trace E
        W6_u = np.zeros((6, 6))
        W6_u[:4, :4] = V_un
        W6_u[4:, 4:] = v * np.eye(2)
        W6_u = M6 @ W6_u @ M6.T
        V_un = W6_u[:4, :4]

        # 3. Conditional collision + Schur complement readout on E
        W6_c = np.zeros((6, 6))
        W6_c[:4, :4] = V_c
        W6_c[4:, 4:] = v * np.eye(2)
        W6_c = M6 @ W6_c @ M6.T
        if kind == "hom":
            W6_c = Re @ W6_c @ Re.T
            C = W6_c[:4, 4:5]
            denom = W6_c[4, 4] + sig_hom
            V_c = W6_c[:4, :4] - (C @ C.T) / denom
        elif kind == "het":
            C = W6_c[:4, 4:6]
            VM = W6_c[4:6, 4:6] + sig_het * np.eye(2)
            V_c = W6_c[:4, :4] - C @ np.linalg.solve(VM, C.T)
        else:
            raise ValueError(kind)

        # 4. Second half-step rotation on Q,S
        V_un = Rhalf @ V_un @ Rhalf.T
        V_c = Rhalf @ V_c @ Rhalf.T
        V_un = 0.5 * (V_un + V_un.T)
        V_c = 0.5 * (V_c + V_c.T)

        if track:
            hist_t.append(k * dt)
            hist_Ic.append(I_eig(V_c))
            hist_Iu.append(I_eig(V_un))

    if track:
        return V_c, V_un, np.array(hist_t), np.array(hist_Ic), np.array(hist_Iu)
    return V_c, V_un


def first_below(ts, vals, thresh):
    idx = np.where(vals <= thresh)[0]
    if len(idx) == 0:
        return None
    i = int(idx[0])
    if i == 0:
        return float(ts[0])
    # Linear interpolation between i-1 and i
    f = (vals[i - 1] - thresh) / (vals[i - 1] - vals[i])
    return float(ts[i - 1] + f * (ts[i] - ts[i - 1]))


def main():
    t0 = time.time()
    print("=" * 78)
    print("Independent audit (indep_aj.py): explicit discrete-slice expm + Schur stepper")
    print("=" * 78)

    # 1. AJ1 short-time shift at t = 1e-2 (dt = 1e-4 -> 100 slices, and dt = 5e-5 -> 200 slices)
    for label, al in (("x", 0.0), ("p", 0.5 * np.pi)):
        for dt in (1e-4, 5e-5):
            Vc_w, Vu_w = discrete_run(1e-2, dt, lam=0.0, omega=2.0, alpha=al)
            Vc_0, Vu_0 = discrete_run(1e-2, dt, lam=0.0, omega=0.0, alpha=al)
            dw = I_eig(Vc_w) - I_eig(Vu_w)
            d0 = I_eig(Vc_0) - I_eig(Vu_0)
            R = (dw - d0) / (1e-6 * np.log2(100.0))
            print(f"  1. AJ1 ({label}, t=1e-2, dt={dt:.0e}): d(w)-d(0)={dw-d0:+.4e}, R(1e-2)={R:.6f}")

    # 2. AJ2 & AJ0c: t_screen(omega=1) and steady-state V_SS(15) with dt = 0.01 and 0.005
    for dt in (0.01, 0.005):
        Vc, Vu, ts, Ics, Ius = discrete_run(15.0, dt, lam=0.0, omega=1.0, alpha=0.0, track=True)
        t_scr = first_below(ts, Ics, EPS)
        tx = first_below(ts[1:], (Ics - Ius)[1:], 0.0)
        pur = float(np.max(np.abs(Vc @ omega_mat(2) @ Vc - omega_mat(2))))
        print(f"  2. AJ2/AJ3 (om=1, dt={dt}): t_screen={t_scr:.5f}, t_x={tx:.5f}, V_SS(15)=[{Vc[2,2]:.6f},{Vc[2,3]:.6f},{Vc[3,3]:.6f}], pur_err={pur:.2e}")

    # 3. AJ3: t_x at omega=5.0
    _, _, ts, Ics, Ius = discrete_run(2.0, 0.002, lam=0.0, omega=5.0, alpha=0.0, track=True)
    tx5 = first_below(ts[1:], (Ics - Ius)[1:], 0.0)
    print(f"  3. AJ3 (om=5, dt=0.002): t_x(5.0) = {tx5:.5f}")

    # 4. AJ4: Pure photon loss (lam=1, omega=0) heterodyne r0=0.5, 1.0 and homodyne r0=1.5
    for kind, rv in (("het", 0.5), ("het", 1.0), ("hom", 1.5)):
        _, _, ts, Ics, Ius = discrete_run(10.0, 0.01, lam=1.0, omega=0.0, kind=kind, alpha=0.0, r=rv, track=True)
        ds = Ics - Ius
        tx = first_below(ts[1:], ds[1:], 0.0)
        print(f"  4. AJ4 (lam=1, {kind}, r0={rv}): crossing={tx}, min_Delta={np.min(ds[1:]):+.4e}")

    # 5. AJ5: Imperfect detector (eta_d=0.90, 0.5) & thermal (nbar=2.0) at omega=1
    for tag, nb, etad in (("ideal", 0.0, 1.0), ("eta_d=0.9", 0.0, 0.9), ("eta_d=0.5", 0.0, 0.5), ("nbar=2.0", 2.0, 1.0)):
        Vc, _, ts, Ics, _ = discrete_run(8.0, 0.005, lam=0.0, omega=1.0, nbar=nb, kind="hom", alpha=0.0, eta_d=etad, track=True)
        t_scr = first_below(ts, Ics, EPS)
        nu_s = np.sqrt(max(np.linalg.det(Vc[2:, 2:]), 1.0))
        print(f"  5. AJ5 ({tag:<9}, om=1, dt=0.005): t_screen={t_scr:.5f}, nu_S(8)={nu_s:.5f}")

    print(f"  Done in {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
