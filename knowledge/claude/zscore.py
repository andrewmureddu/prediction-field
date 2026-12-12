"""Batch Z scoring. Usage: python3 zscore.py <section>   section in z0a z0b z0c z0d z1 z2 z34 z5
Predictions: claude/predictions_gauss_z.md (sha256 8d347efbb60e3a5f..., frozen 2026-12-02 07:53:04 UTC).
Every number scored is printed."""
import sys, time, math
import numpy as np
from scipy.optimize import curve_fit
import ocore as o, vcore as v, zcore as zc

T0 = time.time()
def say(*a): print(*a, f"[{time.time() - T0:.0f}s]", flush=True)

sec = sys.argv[1]
print(f"######## {sec}  start {time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime())} UTC", flush=True)

if sec == "z0a":
    m, z, G, es = v.margin(1.0, 0.0064719476, 0.25)
    d = v.describe(z)
    say(f"Z0a margin(1, 0.0064719476, r = 0.25) = {m:+.4e}  (|m| <= 2e-6: {'PASS' if abs(m) <= 2e-6 else 'FAIL'}); "
        f"kappa = {(d['a'] + d['b']) / 2:.6f}  {v.fmt(z)}")

elif sec == "z0b":
    st, es = zc.root_state(0.25)
    d1 = zc.dk(st, 1.0) - o.EPS; d9 = zc.dk(st, 0.9) - o.EPS
    ok = abs(d1 - 6.7e-4) <= 0.05e-4 and abs(d9 - 1.3e-4) <= 0.05e-4
    say(f"Z0b r = 0.25 root, eta*_q = {es:.12f}: delta(1) - eps = {d1:+.4e} (D4 +6.7e-4); delta(0.9) - eps = {d9:+.4e} (D4 +1.3e-4)  "
        f"{'PASS' if ok else 'FAIL'}")

elif sec == "z0c":
    for r in (0.25, 1.0):
        e0 = o.eta_empty(0.0, r)
        st = o.State(e0, 1.0, 1.0, 0.0, r)
        for h in (1e-4, 1e-5):
            Dp, Dm, J = zc.one_sided(st, h)
            say(f"Z0c n = 0, r = {r}, h = {h:g}: D- = {Dm:+.3e} (|D-| <= 1e-9: {'PASS' if abs(Dm) <= 1e-9 else 'FAIL'}); D+ = {Dp:+.6e}")

elif sec == "z0d":
    rng = np.random.default_rng(7)
    worst = 0.0
    for _ in range(3):
        eta, x, nb, r = rng.uniform(0.3, 0.9), rng.uniform(0.1, 1), rng.uniform(0, 0.5), rng.uniform(0.2, 1)
        a, b, s, nu = rng.uniform(-1, 3), rng.uniform(-1, 3), rng.uniform(-1, 1), rng.uniform(1, 2)
        st = o.State(eta, x, 1.0, nb, r)
        sx, sp = v.noise(a, b, s, nu)
        d1, d2 = v.d_J(st, a, b, s, nu), zc.d_Jt(st, a, b, sx, sp)
        worst = max(worst, abs(d1 - d2))
        say(f"  d_J = {d1:.15f}  d_Jt = {d2:.15f}")
    st = o.State(0.6, 0.8, 1.0, 0.01, 0.5)
    e2 = abs(zc.d_Jt(st, 1.0, 1.0, 0.0, 0.0) - st.d_pair(1.0))
    say(f"Z0d max |d_J - d_Jt| = {worst:.2e}; |d_Jt(Bell, tau = 0) - d_pair(1)| = {e2:.2e}  "
        f"{'PASS' if worst <= 1e-12 and e2 <= 1e-12 else 'FAIL'}")

elif sec == "z1":
    neg = 0
    for r in (0.25, 0.5, 1.0):
        st, es = zc.root_state(r)
        res = {}
        for h in (1e-4, 1e-5):
            res[h] = zc.one_sided(st, h)
            Dp, Dm, J = res[h]
            say(f"  r = {r} (n = {zc.ROOTS[r][0]}, x = {zc.ROOTS[r][1]}, eta*_q = {es:.12f}) h = {h:g}: "
                f"D+ = {Dp:+.6e}  D- = {Dm:+.6e}  Delta = D+ - D- = {J:+.6e}")
        concave = res[1e-5][2] < 0 and res[1e-4][2] < 0
        neg += concave
        say(f"  r = {r}: kink {'CONCAVE (Delta < 0)' if concave else 'not concave'}; smooth slope s1 = (D+ + D-)/2 = "
            f"{(res[1e-5][0] + res[1e-5][1]) / 2:+.6e}")
    say(f"Z1 concave at {neg} of 3 -> {'HOLD' if neg == 3 else 'SNAP' if neg == 2 else 'KILL'}")

elif sec == "z2":
    st, es = zc.root_state(0.25)
    ks = np.round(np.arange(0.895, 0.98501, 0.0025), 6)
    ds = np.array([zc.dk(st, k) - o.EPS for k in ks])
    for k, d in zip(ks, ds): say(f"  k = {k:.4f}: delta - eps = {d:+.6e}")
    i = np.argsort(ds)[:5]
    c2, c1, c0 = np.polyfit(ks[i], ds[i], 2)
    k0 = -c1 / (2 * c2)
    say(f"  first quadratic fit (5 lowest): k0 = {k0:.6f}, curvature = {c2:.6e}")
    sel = np.abs(ks - k0) <= 0.04
    f = lambda k, d0, A, kk, p: d0 + A * np.abs(k - kk) ** p
    popt, pcov = curve_fit(f, ks[sel], ds[sel], p0=[ds.min(), c2, k0, 2.0], maxfev=20000)
    perr = np.sqrt(np.diag(pcov))
    say(f"  fit on {sel.sum()} points: d0 = {popt[0]:+.6e}  A = {popt[1]:.6e}  k0 = {popt[2]:.6f}  p = {popt[3]:.4f} (+/- {perr[3]:.4f})")
    p = popt[3]
    verdict = "HOLD" if 1.8 <= p <= 2.2 else "SNAP" if (1.4 <= p < 1.8 or 2.2 < p <= 3.0) else "KILL"
    say(f"Z2 p = {p:.4f} -> {verdict}")

elif sec == "z34":
    rs = [0.25, 0.30, 0.35, 0.40, 0.45, 0.50]
    rec = {}
    for r in rs:
        k, d, val, es = zc.kappa_star(r)
        rec[r] = (k, d)
        say(f"  r = {r:.4f}: kappa* = {k:.6f}  (a = {d['a']:.6f}, b = {d['b']:.6f}, x = {d['x']:.6f}, s = {d['s']:+.4f}, "
            f"nu = {d['nu']:.6f})  min delta - eps = {val - o.EPS:+.4e}  eta*_q = {es:.12f}")
    sg = [np.sign(rec[r][0] - 1) for r in rs]
    ch = [i for i in range(len(rs) - 1) if sg[i] != sg[i + 1]]
    say(f"  sign changes of kappa* - 1 on the grid: {len(ch)} at intervals {[(rs[i], rs[i + 1]) for i in ch]}")
    if len(ch) >= 1:
        lo, hi = rs[ch[0]], rs[ch[0] + 1]
        slo = sg[ch[0]]
        while hi - lo > 0.005:
            mid = round((lo + hi) / 2, 6)
            k, d, val, es = zc.kappa_star(mid)
            rec[mid] = (k, d)
            say(f"  bisect r = {mid:.6f}: kappa* = {k:.6f}  (a = {d['a']:.6f}, b = {d['b']:.6f}, x = {d['x']:.6f}, "
                f"s = {d['s']:+.4f}, nu = {d['nu']:.6f})  min delta - eps = {val - o.EPS:+.4e}")
            if np.sign(k - 1) == slo: lo = mid
            else: hi = mid
        rk = (lo + hi) / 2
        jump = abs(rec[hi][0] - rec[lo][0])
        v3 = ("KILL" if len(ch) != 1 or rk < 0.30 else "HOLD" if 0.37 <= rk <= 0.47 else "SNAP")
        v4 = "HOLD" if jump >= 0.02 else "SNAP" if jump >= 0.005 else "KILL"
        say(f"Z3 r_kappa = {rk:.5f} (bracket [{lo:.5f}, {hi:.5f}]; {len(ch)} sign change(s)) -> {v3}")
        say(f"Z4 kappa*(r_lo) = {rec[lo][0]:.6f}, kappa*(r_hi) = {rec[hi][0]:.6f}, |jump| = {jump:.6f} -> {v4}")
    else:
        say("Z3 no sign change on [0.25, 0.50] -> KILL"); say("Z4 not defined (no crossing) -> KILL")

elif sec == "z5":
    nb, r = zc.ROOTS[0.25][0], 0.25
    es = o.gain("q", 1.0, nb, r)["es"]
    val, d = zc.bell_tau(es, 1.0, nb, r)
    vj, zj = v.m_J(es, 1.0, nb, r)
    st = o.State(es, zc.ROOTS[0.25][1], 1.0, nb, r)
    say(f"  eta*_q = {es:.12f}; sharp Bell at x = 0.762548: delta - eps = {st.d_pair(1.0) - o.EPS:+.4e}")
    say(f"  J min at the same eta: delta - eps = {vj - o.EPS:+.4e}  {v.fmt(zj)}")
    say(f"  Bell + tau optimum: x = {d['x']:.6f}  tau_x = {d['tx']:.6e}  tau_p = {d['tp']:.6e}")
    m = val - o.EPS
    verdict = ("HOLD" if 0 < m <= 3.35e-4 else "SNAP" if (3.35e-4 < m <= 6.7e-4 or -5e-5 <= m <= 0) else "KILL")
    say(f"Z5 margin_Bell+tau = {m:+.6e} -> {verdict}")
say("done")
