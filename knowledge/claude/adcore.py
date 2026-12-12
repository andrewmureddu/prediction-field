"""Batch AD core: the plateau's corner condition Gamma = 0 and its region in (nb, y).
Predictions: claude/predictions_gauss_ad.md (sha256 483f429184c77d3a..., frozen 2026-12-04 07:52:45 UTC).
Imports ocore.py (O), vcore.py (V), aacore.py (AA), abcore.py (AB) unchanged.

Gamma = g+(1) = sig(1) - (k_R^2 - 1) = (1 - eta) S - q^2 (b_y + 1)/y - a + 1 + 2 al sa q   (closed form, AB notation).
Where k_R > 1 and B1 > A1, the plateau (feasible part of the fibre of w_f) is non-empty iff Gamma >= 0.
Opening slope: dL/dy = A1 Gamma_y / (2 k_R (B1 - A1)).
"""
import math
import numpy as np
import ocore as o
import vcore as v
import aacore as A
import abcore as C


def gamma(cf):
    return (1 - cf.eta) * cf.S - cf.q ** 2 * (cf.by + 1) / cf.y - cf.a + 1 + 2 * cf.al * cf.sa * cf.q


def gamma_minus(cf):
    """the kappa < 1 corner: g-(1) = sig(1) + k_R^2 - 1."""
    return cf.sig(1.0) + cf.k2(1.0) - 1.0


def exists(cf):
    e = cf.ends()
    return bool(e and e["xlen"] > 1e-9), e


class WF:
    """w_f at (y, nb, r): eta*_q, the free local minimiser (seeded by V's J search, or by a given w0)."""
    def __init__(self, y, nb, r, w0=None, jsearch=False):
        self.y, self.nb, self.r = y, nb, r
        self.es = o.gain("q", y, nb, r)["es"]
        self.pt = A.Point(self.es, y, nb, r)
        self.J = None
        if w0 is None or jsearch:
            val, d = A.j_optimum(self.pt)
            self.J, self.Jd = val, d
            k = 0.5 * (d["a"] + d["b"]); sig = 0.5 * (d["sx"] + d["sp"])
            wJ = self.pt.w(d["x"], k, sig)
            seeds = [wJ] + ([np.array(w0, float)] if w0 is not None else [])
        else:
            seeds = [np.array(w0, float)]
        best = None
        for s in seeds:
            dm, ws = A.wstar(self.pt, s)
            if best is None or dm < best[0]: best = (dm, ws)
        self.dm, self.ws = best
        self.cf = C.CF(self.es, y, nb, r, self.ws)
        self.G = gamma(self.cf)
        self.on, self.e = exists(self.cf)
        self.grad = A.grad_w(self.pt, self.ws)

    def line(self):
        cf = self.cf
        s = (f"y = {self.y:.8f} nb = {self.nb:.6e} r = {self.r}: eta* = {self.es:.12f} w_f = [{self.ws[0]:.10f}, {self.ws[1]:.10f}] "
             f"delta(w_f)-eps = {self.dm - o.EPS:+.6e} |grad| = {np.linalg.norm(self.grad):.1e}  q = {cf.q:.6f} k_R = {cf.k_right():.6f} "
             f"B1-A1 = {cf.B1 - cf.A1:+.6f}  Gamma = {self.G:+.6e}  plateau: {'YES' if self.on else 'no'}")
        if self.on:
            s += f" (x in [{self.e['xL']:.6f}, {self.e['xR']:.6f}], k in [{self.e['kL']:.6f}, {self.e['kR']:.6f}], L = {self.e['L']:.6f}, left {self.e['tL']})"
        if self.J is not None:
            s += f"  J-eps = {self.J - o.EPS:+.6e} J - delta(w_f) = {self.J - self.dm:+.2e}"
        return s


def yp_scan(nb, r, grid, log=print, tol=1e-4, w0=None):
    """scan y downward on grid from 1; first empty point -> bisection to tol between it and the previous non-empty point.
    Returns (y_p or None, list of (y, on), first WF). Also reports any reappearance below the first empty point."""
    rows = []; prev = None; wlast = w0; first_empty = None; yp = None; wf_first = None
    for i, y in enumerate(grid):
        wf = WF(y, nb, r, w0=wlast, jsearch=(i == 0))
        if i == 0: wf_first = wf
        wlast = wf.ws
        rows.append((y, wf.on, wf.G))
        log("   scan " + wf.line())
        if not wf.on and first_empty is None and prev is not None and prev[1]:
            first_empty = y
            lo, hi = y, prev[0]; wlo = wf.ws
            while hi - lo > tol:
                m = 0.5 * (lo + hi)
                wm = WF(m, nb, r, w0=wlo)
                log("     bisect " + wm.line())
                if wm.on: hi = m
                else: lo = m
                wlo = wm.ws
            yp = 0.5 * (lo + hi)
            log(f"   -> y_p(nb = {nb:.4g}, r = {r}) = {yp:.6f}  (bracket [{lo:.6f}, {hi:.6f}])")
        prev = (y, wf.on)
    reapp = [y for (y, on, G) in rows if first_empty is not None and y < first_empty and on]
    if first_empty is not None:
        log(f"   reappearance below first empty point {first_empty}: {reapp if reapp else 'none'}")
    return yp, rows, wf_first, reapp


def nbp(r, lo, hi, y=1.0, rtol=1e-3, log=print):
    """bisection in ln nb on plateau existence at y; returns (nb_p, lo-WF, hi-WF)."""
    wl = WF(y, lo, r); wh = WF(y, hi, r)
    log("   lo " + wl.line()); log("   hi " + wh.line())
    if wl.on == wh.on:
        log("   no sign change"); return None, wl, wh
    a, b = math.log(lo), math.log(hi); fa = wl.on; wa = wl.ws
    while b - a > rtol:
        m = 0.5 * (a + b)
        wm = WF(y, math.exp(m), r, w0=wa)
        log("     bisect " + wm.line())
        if wm.on == fa: a, wa = m, wm.ws
        else: b = m
    return math.exp(0.5 * (a + b)), wl, wh


def root_nx(y, r, lo, hi, rtol=1e-4, log=print):
    """n_x^J(y): margin sign change in ln nb on [lo, hi] (margin > 0 at lo)."""
    ml = v.margin(y, lo, r)[0]; mh = v.margin(y, hi, r)[0]
    log(f"     root bracket y = {y}: margin({lo}) = {ml:+.4e}, margin({hi}) = {mh:+.4e}")
    if not (ml > 0 and mh <= 0): return None
    a, b = math.log(lo), math.log(hi)
    while b - a > rtol:
        m = 0.5 * (a + b)
        if v.margin(y, math.exp(m), r)[0] > 0: a = m
        else: b = m
    return math.exp(0.5 * (a + b))
