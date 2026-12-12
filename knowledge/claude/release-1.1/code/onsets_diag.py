"""
Addendum J, UNREGISTERED diagnostics E1-E3, written after lines J1-J6 were scored.
E1  I-model onset from first-order lifts: kappa(y) = sum of +-alpha/ln2 over the sets containing F R_F^y, and a
    two-point small-w fit of delta - I0 = a_eff w + kappa w ln(1/w); predicted w* = exp(-1 - a_eff/|kappa|) and
    gain = |kappa| w*, against onsets.py's direct minimisation.
E2  H-model onset coefficient A: split into the eta*_empty and eta*_any shifts; A at r = 0.25 and r = 1.
E3  r = 0.25 at large nbar: delta - I0 profile in x at eta*_any (the copy helps only at small shares).
"""
import time
import numpy as np
import mpmath as mp
import onset_core as oc
import cw_ref
from gauss_core import hr

T0 = time.time()
LN2 = mp.log(2)


def lift_sum(X, P, modes, scale):
    sp = oc.spec(X, P, modes)
    return mp.fsum(l - 1 for l in sp if abs(l - 1) < mp.mpf("1e-6")) / (2 * scale)


# ---------------------------------------------------------------- E1
mp.mp.dps = 80
hr("E1 (unregistered) I-model onset from first-order lifts, nbar = 1, eta = eta*_empty")
nb = mp.mpf(1)
e = oc.I_eta_empty(nb, 0.095)
i0 = oc.I_I0(e, nb)
meas = {"0.002": (6.1782079e-19, 3.71948e-16), "0.005": (4.0621178e-9, 9.7662e-7), "0.01": (7.201992e-6, 0.000823975),
        "0.02": (0.00022411888, 0.0106277)}
for ys, (gm, xm) in meas.items():
    y = mp.mpf(ys)
    xt = mp.mpf("1e-40"); w = xt * (1 - e)
    X, P = oc.I_XP(e, xt, y, nb)
    al = {nm: lift_sum(X, P, md, w) for nm, md in (("QFR", [0, 2, 4]), ("S'FR", [1, 2, 4]), ("FR", [2, 4]), ("QS'FR", [0, 1, 2, 4]))}
    kap = (al["QFR"] + al["S'FR"] - al["FR"] - al["QS'FR"]) / LN2
    # two-point fit of delta - I0 = a w + k w ln(1/w) at tiny w
    w1, w2 = mp.mpf("1e-30") * (1 - e), mp.mpf("1e-34") * (1 - e)
    f1 = oc.I_delta(e, w1 / (1 - e), y, nb) - i0; f2 = oc.I_delta(e, w2 / (1 - e), y, nb) - i0
    k2 = (f1 / w1 - f2 / w2) / (mp.log(1 / w1) - mp.log(1 / w2)); a2 = f1 / w1 - k2 * mp.log(1 / w1)
    wstar = mp.e ** (-1 - a2 / abs(k2)); gain = abs(k2) * wstar
    print(f"  y {ys}: alphas " + ", ".join(f"{k} {mp.nstr(v, 6)}" for k, v in al.items()) +
          f";  kappa {mp.nstr(kap, 8)} (two-point {mp.nstr(k2, 8)}), kappa/y {mp.nstr(kap / y, 6)}, a_eff {mp.nstr(a2, 6)}")
    print(f"         predicted x* {mp.nstr(wstar / (1 - e), 6)} (direct {xm:.6g}),  gain {mp.nstr(gain, 6)} (direct {gm:.6g})")
a0 = mp.diff(lambda x: oc.I_delta(e, x, 0, nb) - i0, mp.mpf("1e-30")) / (1 - e)
print(f"  y = 0 linear harm a(0) = d(delta - I0)/dw at w -> 0: {mp.nstr(a0, 8)} bits;  a(0)/0.918 = {mp.nstr(a0 / mp.mpf('0.918'), 6)} "
      f"(fitted k = 0.0748)   [{time.time() - T0:.0f}s]")

# ---------------------------------------------------------------- E2
mp.mp.dps = 50
hr("E2 (unregistered) H-model onset coefficient: decomposition and dependence on r")
for rr in ("0.25", "0.5", "1"):
    r = mp.mpf(rr)
    s0 = cw_ref.eta_any(float(r), 0.0)
    e00 = oc.H_eta_empty(0, r, s0[0])
    ea0, x0 = oc.H_eta_any(0, r, s0[1], s0[2])
    nu = mp.mpf("1e-30")
    Xe, Pe = oc.H_XP(e00, 0, 0, r, nu=nu); a_QS = lift_sum(Xe, Pe, [0, 1], nu)
    Xa, Pa = oc.H_XP(ea0, x0, 0, r, nu=nu)
    a_SF = lift_sum(Xa, Pa, [1, 2], nu); a_QSF = lift_sum(Xa, Pa, [0, 1, 2], nu)
    kI = -a_QS / LN2; kd = (a_SF - a_QSF) / LN2
    dI0 = mp.diff(lambda e_: oc.H_I0(e_, 0, r), e00)
    dm = mp.diff(lambda e_: oc.H_delta(e_, x0, 0, r), ea0)
    c_e = -kI * 2 * (1 - e00) / dI0; c_a = -kd * 2 * (1 - ea0) / dm
    part_e = ea0 * c_e / e00 ** 2; part_a = -c_a / e00
    A = part_e + part_a
    G0 = ea0 / e00 - 1
    print(f"  r {rr}: eta*_empty(0) {mp.nstr(e00, 8)}, eta*_any(0) {mp.nstr(ea0, 8)}, x* {mp.nstr(x0, 6)}, G(0) {mp.nstr(G0, 6)};  "
          f"A = {mp.nstr(A, 7)} = {mp.nstr(part_e, 7)} (empty threshold rises) + {mp.nstr(part_a, 7)} (fragment threshold);  "
          f"A/G(0) {mp.nstr(A / G0, 6)}")

# ---------------------------------------------------------------- E3
mp.mp.dps = 40
hr("E3 (unregistered) r = 0.25, large nbar: delta - I0 against x at eta*_any")
r = mp.mpf("0.25")
for nbv, ea in ((1000, mp.mpf("0.9951013559238")), (10000, mp.mpf("0.99950766040086"))):
    nbm = mp.mpf(nbv); i0 = oc.H_I0(ea, nbm, r)
    xs = [mp.mpf(v) for v in ("1e-6", "1e-4", "0.001", "0.005", "0.01", "0.03", "0.05", "0.1", "0.2", "0.5", "1")]
    print(f"  nbar {nbv}: " + "  ".join(f"{mp.nstr(x, 2)}: {mp.nstr(oc.H_delta(ea, x, nbm, r) - i0, 3)}" for x in xs))
print(f"\n[total {time.time() - T0:.0f}s]")
