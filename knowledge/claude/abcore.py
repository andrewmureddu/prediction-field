"""Batch AB core: the plateau's straight fibre in closed form.
Predictions: claude/predictions_gauss_ab.md (sha256 3b8e8422a68d261d..., frozen 2026-12-03 07:51:20 UTC).
Imports ocore.py (O), vcore.py (V), aacore.py (AA) unchanged.

On the fibre {w(x, k, sig) = w}, with c = cosh 2r, s = sinh 2r, a = 2 nb + 1, sa = sqrt(a^2 - 1), al = sqrt(eta),
b_y = y a + 1 - y:
   q      = (s w2/w1 + al (a - c)) / sa         (= k sqrt(y) / sqrt(t1), t1 = eta + x (1 - eta))
   k^2(x) = q^2 (eta + x (1 - eta)) / y
   S      = s^2 / w1^2 - (c - a)
   sig(x) = x (1 - eta) [S - q^2 b_y / y] - a + 2 al sa q - eta q^2 b_y / y
Right end (x = 1): k_R = q / sqrt(y).  Bell (k = 1): (1 - eta) x_B = y/q^2 - eta,
   sig_B = (y/q^2 - eta) S - (a + b_y) + 2 al sa q.
Feasible set: {x in (0, 1]: sig(x) >= |1 - k(x)^2|} = {min(g+, g-) >= 0}, g+- = sig -+ (k^2 - 1): an interval.
"""
import math
import numpy as np
import ocore as o
import vcore as v
import aacore as A


class CF:
    """closed-form fibre through w at (eta, y, nb, r)."""
    def __init__(self, eta, y, nb, r, w):
        self.eta, self.y, self.nb, self.r = eta, y, nb, r
        c = math.cosh(2 * r); s = math.sinh(2 * r)
        a = 2 * nb + 1; sa = math.sqrt(a * a - 1)
        al = math.sqrt(eta); by = y * a + 1 - y
        w1, w2 = float(w[0]), float(w[1])
        self.c, self.s, self.a, self.sa, self.al, self.by = c, s, a, sa, al, by
        self.q = (s * w2 / w1 + al * (a - c)) / sa
        self.S = s * s / (w1 * w1) - (c - a)
        q2 = self.q ** 2
        # k^2 = A0 + A1 x ; sig = B0 + B1 x
        self.A1 = q2 * (1 - eta) / y
        self.A0 = q2 * eta / y
        self.B1 = (1 - eta) * (self.S - q2 * by / y)
        self.B0 = -a + 2 * al * sa * self.q - eta * q2 * by / y

    def k2(self, x): return self.A0 + self.A1 * x
    def kappa(self, x): return math.copysign(math.sqrt(max(self.k2(x), 0.0)), self.q)
    def sig(self, x): return self.B0 + self.B1 * x
    def slack(self, x): return self.sig(x) - abs(1.0 - self.k2(x))
    def slopes(self): return self.B1, self.A1        # d sig/dx, d k^2/dx

    def k_right(self): return self.q / math.sqrt(self.y)

    def bell(self):
        """x_B, sig_B at k = 1 (closed form)."""
        xB = (self.y / self.q ** 2 - self.eta) / (1 - self.eta)
        sB = (self.y / self.q ** 2 - self.eta) * self.S - (self.a + self.by) + 2 * self.al * self.sa * self.q
        return xB, sB

    def interval(self):
        """feasible x-interval [xL, xR] within (0, 1] and the active constraint at each end; None if empty."""
        # g+ = sig - (k^2 - 1) = (B0 - A0 + 1) + (B1 - A1) x ; g- = sig + (k^2 - 1) = (B0 + A0 - 1) + (B1 + A1) x
        lo, hi = 0.0, 1.0; tlo, thi = "x = 0", "x = 1"
        for (c0, c1, name) in ((self.B0 - self.A0 + 1, self.B1 - self.A1, "nu = 1 (k > 1)"),
                               (self.B0 + self.A0 - 1, self.B1 + self.A1, "nu = 1 (k < 1)")):
            if abs(c1) < 1e-300:
                if c0 < 0: return None
                continue
            root = -c0 / c1
            if c1 > 0:                      # feasible for x >= root
                if root > lo: lo, tlo = root, name
            else:                           # feasible for x <= root
                if root < hi: hi, thi = root, name
        if lo > hi: return None
        return lo, hi, tlo, thi

    def ends(self):
        iv = self.interval()
        if iv is None: return None
        xL, xR, tL, tR = iv
        return dict(xL=xL, kL=self.kappa(xL), sL=self.sig(xL), tL=tL,
                    xR=xR, kR=self.kappa(xR), sR=self.sig(xR), tR=tR,
                    L=self.kappa(xR) - self.kappa(xL), xlen=xR - xL)


def point_and_wstar(eta, y, nb, r, log=print):
    """J optimum (V's search) seeds the free local minimiser w_f of delta(w) (AA's guarded Nelder-Mead)."""
    pt = A.Point(eta, y, nb, r)
    val, d = A.j_optimum(pt)
    k = 0.5 * (d["a"] + d["b"]); sig = 0.5 * (d["sx"] + d["sp"])
    w0 = pt.w(d["x"], k, sig)
    dm, ws = A.wstar(pt, w0)
    if log:
        log(f"   J: delta-eps = {val - o.EPS:+.10e} x = {d['x']:.6f} a = {d['a']:.6f} b = {d['b']:.6f} s = {d['s']:+.1e} "
            f"nu = {d['nu']:.6f};  w_f = [{ws[0]:.12f}, {ws[1]:.12f}] delta(w_f)-eps = {dm - o.EPS:+.10e} "
            f"(J - w_f = {val - dm:+.2e})")
    return pt, val, d, dm, ws
