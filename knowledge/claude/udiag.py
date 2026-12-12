"""Batch U diagnostics (UNREGISTERED; written after U1-U3 were scored). Usage: python3 udiag.py <d1|d2|d3|d4>
 d1: what the optimal mixed records measure (rows of S^-1 for the measured internal mode, omega, x)
 d2: G_mix at (0.03, 0.01) against G_pair, G_hom, G_q
 d3: G_mix / G_hom at n = 1 for y = 0.001 and 0.02 (U3's O(y) correction)
 d4: the margin min delta_mix(eta*_q) - eps at n between the R5 points and n_x(y), y = 0.01 and 0.001,
     and a linear-interpolation estimate of n_x with mixed records
 d5: robustness of U1/U2: the same single-eta search at eta*_q with 40 further random starts and the U3/U4/U5
     optima transplanted as starts
"""
import sys, math, time, glob
import numpy as np
import ocore as o, qcore as q, rcore as R, ucore as U

pr = lambda *a: print(*a, flush=True)
sec = sys.argv[1]; T0 = time.time(); r = 0.5
pr(f"=== udiag {sec} (unregistered) start {time.strftime('%H:%M:%S', time.gmtime())} UTC ===")
names = ["x_F", "x_R", "p_F", "p_R"]


def tms_phi(th):
    return math.atanh(-1.0 / math.tan(th))


def rows(z):
    x, S, Si, om = U.unpack(z)
    meas = [i for i in range(2) if om[i] > 1e-12]
    out = []
    for i in meas:
        X, P = Si[i], Si[i + 2]
        out.append((i, om[i], X, P))
    return x, om, out


def fmt(v):
    v = v / np.max(np.abs(v))
    return " ".join(f"{c:+.4f} {n}" for c, n in zip(v, names))


if sec == "d1":
    files = sorted(glob.glob("u_opt_*.npy")) + sorted(glob.glob("u_gopt_*.npy")) + sorted(glob.glob("u_sup_*.npy"))
    for f in files:
        a = np.load(f); z = a[:-2]
        x, om, out = rows(z)
        pr(f"{f}: x = {x:.5f}  omega = ({om[0]:.6f}, {om[1]:.6f})")
        for (i, w, X, P) in out:
            nx, np_ = np.linalg.norm(X), np.linalg.norm(P)
            pr(f"   measured internal mode {i} (seed nu = {1 / w:.4f}):  X ~ {fmt(X)}   |X| = {nx:.4f}")
            pr(f"   {'':36s}P ~ {fmt(P)}   |P| = {np_:.4f}")
            # ratios of the two dominant entries
            pr(f"   X: x_R/x_F = {X[1] / X[0]:+.5f} (p-part {np.linalg.norm(X[2:]) / np.linalg.norm(X[:2]):.2e});  P: p_R/p_F = {P[3] / P[2]:+.5f} (x-part {np.linalg.norm(P[:2]) / np.linalg.norm(P[2:]):.2e});  |X|/|P| = {nx / np_:.4f}")

elif sec == "d2":
    nb, y = 0.03, 0.01
    gp = o.gain("pair", y, nb, r); gh = q.gain_hom(y, nb, r); gq = o.gain("q", y, nb, r)
    a = np.load(f"u_opt_{nb}_{y}.npy"); z = list(a[:-2])
    sts = [z] + U.start_targets(x0=1.0, hom_t=(gh["th"],)) + U.random_starts(6)
    e0 = o.eta_empty(nb, r)
    res = U.gain_mix(y, nb, r, sts, b0=e0 * (1 + 1.6 * gq["G"]))
    pr(f"(0.03, 0.01): G_mix = {res['G']:.6f}  G_pair = {gp['G']:.6f}  G_hom = {gh['G']:.6f}  G_q = {gq['G']:.6f}  G_mix/G_pair = {res['G'] / gp['G']:.5f}  G_mix/G_q = {res['G'] / gq['G']:.5f}")
    d = U.describe(res["z"]); pr(f"   optimum x = {d['x']:.5f} omega = {d['omega']} s_max = {d['s_max']:.3f}")

elif sec == "d3":
    nb = 1.0
    a = np.load("u_gopt_u3.npy"); z3 = list(a[:-2])
    for y in (0.001, 0.02):
        gh = q.gain_hom(y, nb, r); th = gh["th"]
        sts = [z3] + U.start_targets(x0=1.0, hom_t=(th,), tms_phi=(tms_phi(th),)) + U.random_starts(4)
        e0 = o.eta_empty(nb, r)
        res = U.gain_mix(y, nb, r, sts, b0=e0 * (1 + 1.6 * gh["G"]))
        rat = res["G"] / gh["G"]
        pr(f"n = 1, y = {y}: G_hom = {gh['G']:.6e} (G/y = {gh['G'] / y:.4f})  G_mix = {res['G']:.6e} (G/y = {res['G'] / y:.4f})  ratio = {rat:.5f}  (ratio - 1)/y = {(rat - 1) / y:.3f}")

elif sec == "d4":
    for (y, ns) in ((0.01, (0.032, 0.0335)), (0.001, (0.0625, 0.0645))):
        out = []
        for nb in ns:
            gq = o.gain("q", y, nb, r); eq = gq["es"]
            gp = o.gain("pair", y, nb, r)
            mh = q.m_hom(eq, y, nb, r); th = mh[2]
            sts = U.start_targets(x0=1.0, hom_t=(th,), tms_phi=((tms_phi(th),) if abs(math.tan(th)) > 1 else ()))
            for f in glob.glob("u_opt_*.npy"):
                sts = [list(np.load(f)[:-2])] + sts
            sts += U.random_starts(6)
            v, z = U.m_mix(eq, y, nb, r, sts)
            out.append((nb, v - o.EPS))
            pr(f"y = {y}, n = {nb}: G_q = {gq['G']:.6f}  G_pair = {gp['G']:.6f}  margin_mix = {v - o.EPS:+.4e}  x = {U.describe(z)['x']:.4f}")
        (n1, m1), (n2, m2) = out
        if (m1 > 0) != (m2 > 0):
            pr(f"   sign change between {n1} and {n2}; linear estimate n_x(mix) = {n1 + (n2 - n1) * m1 / (m1 - m2):.5f}")
        else:
            pr(f"   no sign change on ({n1}, {n2})")

if sec == "d5":
    for (nb, y, eq) in ((0.03, 0.01, 0.0298713098), (0.06, 0.001, 0.0311876773)):
        sts = [list(np.load(f)[:-2]) for f in sorted(glob.glob("u_gopt_*.npy")) + sorted(glob.glob("u_sup_*.npy"))]
        sts = [list(np.load(f"u_opt_{nb}_{y}.npy")[:-2])] + sts + U.random_starts(40, seed=4242)
        t = time.time()
        v, z = U.m_mix(eq, y, nb, r, sts)
        d = U.describe(z)
        pr(f"(n, y) = ({nb}, {y}): {len(sts)} starts: min delta_mix(eta*_q) = {v:.10f}  margin = {v - o.EPS:+.4e}  x = {d['x']:.4f} omega = ({d['omega'][0]:.4f}, {d['omega'][1]:.4f}) s_max = {d['s_max']:.3f}  ({time.time() - t:.0f} s)")

pr(f"=== udiag {sec} done in {time.time() - T0:.1f} s ===")
