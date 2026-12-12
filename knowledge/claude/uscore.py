"""Batch U scoring: U0a-U0d checks and U1-U5. Usage: python3 uscore.py <checks|u12|u3|u4|u5>
Predictions: claude/predictions_gauss_u.md (sha256 a77d7f0a57c82168..., frozen 2026-11-29 07:50:28 UTC).
"""
import sys, math, time
import numpy as np
import ocore as o, qcore as q, rcore as R, ucore as U

pr = lambda *a: print(*a, flush=True)
sec = sys.argv[1]; T0 = time.time(); r = 0.5
pr(f"=== uscore section {sec}  start {time.strftime('%H:%M:%S', time.gmtime())} UTC ===")


def tms_phi(th):
    return math.atanh(-1.0 / math.tan(th))


if sec == "checks":
    rng = np.random.default_rng(7)
    # U0a: pure seeds equal rcore.d_gen
    for i in range(3):
        nb, y, eta, x = rng.uniform(0.01, 2), rng.uniform(0.001, 1), rng.uniform(0.05, 0.5), rng.uniform(0.05, 1)
        p = list(rng.uniform(-math.pi, math.pi, 4)) + list(rng.uniform(-4, 4, 2))
        F = U.Mix(eta, x, y, nb, r)
        S = U.Ou(*p[:4]) @ U.Dh(p[4], p[5]); Si = np.linalg.inv(S)
        a, b = F.d_gen(p), F.d_mix_S(S, Si, (1.0, 1.0))
        z = U.zpack(x, S, (1.0, 1.0)); x2, S2, Si2, om2 = U.unpack(z)
        c = U.Mix(eta, x2, y, nb, r).d_mix_S(S2, Si2, om2)
        pr(f"U0a point {i}: d_gen = {a:.15f}  d_mix(direct) = {b:.15f}  d_mix(packed z) = {c:.15f}  diffs {b - a:.1e} {c - a:.1e}")
    # U0b: hom limit at (1, 0.005)
    nb, y = 1.0, 0.005
    gh = q.gain_hom(y, nb, r)
    es, th = gh["es"], gh["th"]
    st = o.State(es, 1.0, y, nb, r)
    dh = q.d_hom_th(st, th)
    F = U.Mix(es, 1.0, y, nb, r)
    S = U.S_hom(th, 8.0)
    dm = F.d_mix_S(S, np.linalg.inv(S), (1.0, 0.0))
    pr(f"U0b (1, 0.005): G_hom = {gh['G']:.6e}  eta*_hom = {es:.12f}  theta* = {th:.8f}  c* = {math.tan(th):.4f}")
    pr(f"U0b d_hom_th = {dh:.12f}  d_mix(hom seed, s = 8, omega = (1, 0)) = {dm:.12f}  diff = {dm - dh:.2e}")
    # U0c: both discarded
    for x in (0.2, 1.0):
        F = U.Mix(es, x, y, nb, r)
        dm = F.d_mix_S(np.eye(4), np.eye(4), (0.0, 0.0))
        pr(f"U0c x = {x}: d_mix(both discarded) = {dm:.12f}  I0(eta) = {o.I0(es, nb, r):.12f}  diff = {dm - o.I0(es, nb, r):.2e}")
    # U0d: first-order flatness at y = 1e-4
    y = 1e-4
    gh = q.gain_hom(y, nb, r)
    es, th = gh["es"], gh["th"]
    I0 = o.I0(es, nb, r)
    st = o.State(es, 1.0, y, nb, r)
    dh = q.d_hom_th(st, th) - I0
    F = U.Mix(es, 1.0, y, nb, r)
    pr(f"U0d y = 1e-4: eta*_hom = {es:.12f}  theta* = {th:.8f}  G_hom/y = {gh['G'] / y:.6f}  delta_hom - I0 = {dh:.6e}")
    for s0 in (0.0, 0.5, 1.0, 8.0):
        S = U.S_hom(th, s0)
        v = F.d_mix_S(S, np.linalg.inv(S), (1.0, 0.0)) - I0
        pr(f"U0d   passive mode (x and p of cos th F - sin th R), s0 = {s0}: delta - I0 = {v:.6e}  ratio to hom = {v / dh:.5f}")
    ph = tms_phi(th)
    for s0 in (0.0, 0.5, 1.0, 8.0):
        S = U.S_tmspair(ph, s0)
        v = F.d_mix_S(S, np.linalg.inv(S), (1.0, 0.0)) - I0
        pr(f"U0d   TMS mode (x_F - k x_R, p_F + k p_R), phi = {ph:.6f}, s0 = {s0}: delta - I0 = {v:.6e}  ratio to hom = {v / dh:.5f}")

elif sec == "u12":
    pts = [(0.03, 0.01, 0.0298713098, 0.48701, 1.4058e-3, (1.30e-3, 1.4058e-3)),
           (0.06, 0.001, 0.0311876773, 0.17522, 3.7937e-4, (2.0e-4, 3.7937e-4))]
    for (nb, y, eq, xb, mR, band) in pts:
        t = time.time()
        gq = o.gain("q", y, nb, r)
        mh = q.m_hom(eq, y, nb, r)
        th = mh[2]
        sts = U.start_targets(x0=xb, hom_t=(th,), tms_phi=((tms_phi(th),) if abs(math.tan(th)) > 1 else ()))
        # R's Bell-limit optimum (printed in r_output.txt), as a pure target
        pR = [2.35619, 54.33535, 55.90615, -2.35619, -6.0, -6.0]
        sts = [U.zpack(xb, U.Ou(*pR[:4]) @ U.Dh(pR[4], pR[5]), (1.0, 1.0))] + sts + U.random_starts(12)
        v, z = U.m_mix(eq, y, nb, r, sts)
        d = U.describe(z)
        line = "U1" if nb == 0.03 else "U2"
        verdict = "HOLD" if band[0] <= v - o.EPS <= band[1] else ("SNAP" if v - o.EPS > 0 else "KILL")
        pr(f"{line} (nb, y) = ({nb}, {y}): G_q recomputed = {gq['G']:.6f}  eta*_q recomputed = {gq['es']:.10f} (registered {eq})")
        pr(f"{line}   min delta_hom(eta*_q) = {mh[0]:.10f} (x* = {mh[1]:.4f}, theta* = {th:.5f})")
        pr(f"{line}   min delta_mix(eta*_q) = {v:.10f}  margin = {v - o.EPS:+.4e}  (R pure-seed margin {mR:+.4e}; band [{band[0]:.3e}, {band[1]:.4e}])  -> {verdict}")
        pr(f"{line}   optimum: x = {d['x']:.5f}  omega = ({d['omega'][0]:.6f}, {d['omega'][1]:.6f})  s_max = {d['s_max']:.3f}  ({len(sts)} starts, {time.time() - t:.0f} s)")
        pr(f"{line}   z* = {[round(float(c), 6) for c in z]}")
        np.save(f"u_opt_{nb}_{y}.npy", np.array(list(z) + [eq, v]))

elif sec in ("u3", "u4", "u5"):
    if sec == "u3":
        nb, y = 1.0, 0.005
        ref = q.gain_hom(y, nb, r); Gref = ref["G"]; th = ref["th"]
        pr(f"U3 G_hom(1, 0.005) recomputed = {Gref:.6e}  theta* = {th:.6f}  x* = {ref['x']}")
        sts = U.start_targets(x0=1.0, hom_t=(th,), tms_phi=(tms_phi(th), tms_phi(th) * 0.8, tms_phi(th) * 1.25)) + U.random_starts(8)
        band, snap = (1.000, 1.010), 1.05
    elif sec == "u4":
        nb, y = 0.06, 0.001
        gp = o.gain("pair", y, nb, r); gh = q.gain_hom(y, nb, r)
        Gref = max(gp["G"], gh["G"]); th = gh["th"]
        pr(f"U4 G_pair = {gp['G']:.6f} (c* = {gp['c']:.4f}, x* = {gp['x']:.4f})  G_hom = {gh['G']:.6f} (theta* = {th:.5f}, x* = {gh['x']:.4f})  max = {Gref:.6f}")
        pR = [2.35619, 54.17817, 55.74896, -2.35619, -6.0, -6.0]
        sts = [U.zpack(gp["x"], U.Ou(*pR[:4]) @ U.Dh(pR[4], pR[5]), (1.0, 1.0))]
        sts += U.start_targets(x0=gh["x"], hom_t=(th,), tms_phi=((tms_phi(th),) if abs(math.tan(th)) > 1 else ())) + U.random_starts(8)
        band, snap = (1.000, 1.03), 1.10
    else:
        nb, y = 1.0, 1.0
        gb = o.gain("bell", y, nb, r); Gref = gb["G"]
        pr(f"U5 G_bell(1, 1) recomputed = {Gref:.6f}  x* = {gb['x']}")
        pB = [2.35619, 54.33535, 55.90615, -2.35619, -6.0, -6.0]
        sts = [U.zpack(gb["x"], U.Ou(*pB[:4]) @ U.Dh(pB[4], pB[5]), (1.0, 1.0))] + U.start_targets(x0=gb["x"]) + U.random_starts(8)
        band, snap = (1.000, 1.010), 1.05
    t = time.time()
    e0 = o.eta_empty(nb, r)
    res = U.gain_mix(y, nb, r, sts, b0=e0 * (1 + 1.6 * Gref) if Gref > 0 else None, log=pr)
    ratio = res["G"] / Gref
    lo_kill = 0.99999 if sec == "u4" else -1
    if ratio < lo_kill: verdict = "KILL (search failed to contain the reference)"
    elif band[0] <= ratio <= band[1]: verdict = "HOLD"
    elif band[1] < ratio <= snap: verdict = "SNAP"
    elif ratio > snap: verdict = "KILL"
    else: verdict = f"below band (ratio < {band[0]})"
    d = U.describe(res["z"])
    name = sec.upper()
    pr(f"{name} G_mix = {res['G']:.6e}  eta*_mix = {res['es']:.12f}  G_mix/G_ref = {ratio:.6f}  band [{band[0]}, {band[1]}]  -> {verdict}")
    pr(f"{name}   optimum: x = {d['x']:.5f}  omega = ({d['omega'][0]:.6f}, {d['omega'][1]:.6f})  s_max = {d['s_max']:.3f}  delta at 0.9999999 eta* = {res['d']:.10f}  ({len(sts)} starts, {time.time() - t:.0f} s)")
    pr(f"{name}   z* = {[round(float(c), 6) for c in res['z']]}")
    np.save(f"u_gopt_{sec}.npy", np.array(list(res["z"]) + [res["es"], res["G"]]))

pr(f"=== section {sec} done in {time.time() - T0:.1f} s ===")
