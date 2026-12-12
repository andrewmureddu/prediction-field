"""Batch V scoring. Predictions: claude/predictions_gauss_v.md (sha256 5aa10e2d9116979a..., frozen
2026-11-30 07:51:35 UTC). Usage: python3 vscore.py [checks|v1|v2|v3|v4|v5]"""
import math, sys, time
import numpy as np
import ocore as o
import qcore as q
import ucore as U
import vcore as V

R0 = 0.5
T0 = time.time()
def log(s): print(s, flush=True)
def verdict(val, hold, snaps):
    if hold[0] <= val <= hold[1]: return "HOLD"
    for lo, hi in snaps:
        if lo <= val <= hi: return "SNAP"
    return "KILL"


def checks():
    log("== V0a: J with b = 1/a equals ocore d_pair (tol 1e-12)")
    for (eta, x, y, nb, c) in ((0.03, 1.0, 1.0, 0.003, 1.0), (0.031, 0.7, 0.01, 0.03, 0.6), (0.2, 0.4, 0.3, 1.0, 1.7)):
        st = o.State(eta, x, y, nb, R0)
        for nu, s in ((1.0, 0.0), (3.0, 2.0)):
            dj = V.d_J(st, c, 1 / c, s, nu); dp = st.d_pair(c)
            log(f"   eta={eta} x={x} y={y} nb={nb} c={c} nu={nu} s={s}: dJ={dj:.15f} dpair={dp:.15f} diff={abs(dj-dp):.2e}")
    log("== V0b: J (a = b = k, nu = 1, s = 0) equals ucore Mix.d_mix_S, TMS mode (tol 1e-10)")
    for (eta, x, y, nb, k) in ((0.0298713098, 1.0, 0.01, 0.03, 1.454), (0.0311876773, 1.0, 0.001, 0.06, 2.518)):
        st = o.State(eta, x, y, nb, R0); mx = U.Mix(eta, x, y, nb, R0)
        dj = V.d_J(st, k, k, 0.0, 1.0)
        best = None
        for sg in (+1, -1):
            phi = sg * math.atanh(1 / k)
            S = U.S_tmspair(phi, 0.0); Si = np.linalg.inv(S)
            dm = mx.d_mix_S(S, Si, (1.0, 0.0))
            log(f"   k={k} phi={phi:+.6f}: dJ={dj:.15f} dmix={dm:.15f} diff={abs(dj-dm):.2e}")
    log("== V0c: J at s = cap reproduces qcore d_hom_th (tol 1e-6); a = b = 0 equals heterodyne of F")
    nb, y = 1.0, 0.005
    gh = q.gain_hom(y, nb, R0)
    st = o.State(gh["es"], 1.0, y, nb, R0)
    th = gh["th"]
    dh = q.d_hom_th(st, th)
    for b in (math.tan(th), 0.0, 1.0):
        dj = V.d_J(st, math.tan(th), b, V.SCAP, 1.0)
        log(f"   eta*_hom={gh['es']:.12f} th={th:.6f} b={b:.4f}: dJ={dj:.12f} dhom={dh:.12f} diff={abs(dj-dh):.2e}")
    # heterodyne of F alone: conditional update with XB_FF + 1
    for (eta, x, y, nb) in ((0.03, 1.0, 1.0, 0.003), (0.2, 0.5, 0.3, 1.0)):
        st = o.State(eta, x, y, nb, R0)
        cx = st.Cx[:, 0]; cp = st.Cp[:, 0]
        Xc = st.XA - np.outer(cx, cx) / (st.XB[0, 0] + 1); Pc = st.PA - np.outer(cp, cp) / (st.PB[0, 0] + 1)
        dF = o.mi2(Xc.tolist(), Pc.tolist()); dj = V.d_J(st, 0.0, 0.0, 0.0, 1.0)
        log(f"   hetF eta={eta} x={x} y={y} nb={nb}: dJ={dj:.15f} dhetF={dF:.15f} diff={abs(dj-dF):.2e}")
    log("== V0d: at nb = 0, y = 1, x = 1, eta = eta*_empty(0): J(a=b=k<=1, nu=1, s=0) independent of k (tol 1e-12)")
    e0 = o.eta_empty(0.0, R0)
    st = o.State(e0, 1.0, 1.0, 0.0, R0)
    vals = [V.d_J(st, k, k, 0.0, 1.0) for k in (0.0, 0.3, 0.7, 1.0)]
    log(f"   eta*_empty(0) = {e0:.14f}; delta = " + ", ".join(f"{v:.15f}" for v in vals) +
        f"; spread = {max(vals)-min(vals):.2e}")
    log(f"   (for contrast k = 1.5: {V.d_J(st, 1.5, 1.5, 0.0, 1.0):.15f})")


def nxline(name, y, grid, hold, snaps, prior):
    log(f"== {name}: n_x^J(y = {y})   [prior record set: {prior}]")
    t = time.time()
    nx, z = V.nx_J(y, grid, R0, log=log)
    if nx is None:
        log(f"   NO ROOT on grid  -> KILL  ({time.time()-t:.0f} s)"); return
    m, z2, G, es = V.margin(y, nx, R0, extra=[z])
    log(f"   n_x^J({y}) = {nx:.6f}   (margin at root {m:+.3e}, Gq = {G:.6e}, eta*_q = {es:.10f})")
    log(f"   optimum at root: {V.fmt(z2)}")
    log(f"   ratio to prior: {nx/prior:.5f}")
    log(f"   {name}: {verdict(nx, hold, snaps)}   ({time.time()-t:.0f} s)")
    return nx


def v5():
    log("== V5: G_J / G_bell at (nb, y) = (10, 1)")
    t = time.time()
    gb = o.gain("bell", 1.0, 10.0, R0)
    log(f"   G_bell = {gb['G']:.8f} (eta*_bell = {gb['es']:.12f}, x* = {gb['x']:.6f}); also G_q = {o.gain('q', 1.0, 10.0, R0)['G']:.6f}")
    gj = V.gain_J(1.0, 10.0, R0, lo=gb["es"] * (1 - 1e-7), log=log)
    log(f"   G_J = {gj['G']:.8f} (eta*_J = {gj['es']:.12f}); delta just below = {gj['d']:.12f}")
    log(f"   optimum: {V.fmt(gj['z'])}")
    for f, d in gj["above"]:
        log(f"   check above: eta*(1+{f:g}): min delta = {d:.12f} ({'> eps' if d > o.EPS else '<= eps  !! not a sup'})")
    ratio = gj["G"] / gb["G"]
    log(f"   G_J/G_bell = {ratio:.6f}")
    v = "KILL" if ratio < 0.9999 else verdict(ratio, (1.0, 1.005), [(1.005, 1.02)])
    log(f"   V5: {v}   ({time.time()-t:.0f} s)")


if __name__ == "__main__":
    which = sys.argv[1] if len(sys.argv) > 1 else "checks"
    log(f"vscore.py {which}  start {time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime())} UTC")
    if which == "checks": checks()
    elif which == "v1":
        nxline("V1", 1.0, [0.0025, 0.0030, 0.0033, 0.00343, 0.0036, 0.0040], (0.00335, 0.00343),
               [(0.00310, 0.00335)], 0.00343)
    elif which == "v2":
        nxline("V2", 0.01, [0.0320, 0.0330, 0.0335, 0.0340, 0.0347, 0.0360], (0.0336, 0.0346),
               [(0.0325, 0.0336), (0.0346, 0.0347)], 0.0347)
    elif which == "v3":
        nxline("V3", 0.001, [0.0600, 0.0610, 0.0620, 0.0625, 0.0632, 0.0645, 0.0660], (0.0618, 0.0632),
               [(0.0600, 0.0618), (0.0632, 0.0649)], 0.0649)
    elif which == "v4":
        nxline("V4", 1e-4, [0.0740, 0.0760, 0.0780, 0.0795, 0.0815, 0.0830, 0.0850, 0.0862], (0.0780, 0.0815),
               [(0.0750, 0.0780), (0.0815, 0.0830)], 0.0863)
    elif which == "v5": v5()
    log(f"done in {time.time()-T0:.1f} s")
