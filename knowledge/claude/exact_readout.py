"""
Addendum F, part 1: exact readout. Lines F1–F4 of predictions_gauss_f.md (sha256 e91de22b..., frozen 2026-11-11 05:19 UTC).
python3 exact_readout.py   (needs gauss_core.py; seconds)
"""
import numpy as np
from scipy.optimize import brentq
from gauss_core import *

rng = np.random.default_rng(11)
E = np.e


def phi(x, c): return f1(np.sqrt(c * (c + x))) - f1(np.sqrt(1 + c * x))
def Dx_exact(G, c): return 2 * f1(np.sqrt(c * (c + G) / (1 + c * G))) - f1(c) - phi(G, c)
def Lc(c): return np.log2((c + 1) / (c - 1))
def Delta_num(V, kind): return T_read(V, [2], kind) - I(V, [0], [1])


# ---------------------------------------------------------------- F1
hr("F1 exact pointer gain Delta_x(G) = 2 f(sqrt(c(c+G)/(1+cG))) - f(c) - phi(G)")
worst = 0.0
for _ in range(200):
    r = rng.uniform(0.1, 1.5); g = np.exp(rng.uniform(np.log(0.01), np.log(5)))
    worst = max(worst, abs(Delta_num(state(r, [g]), "x") - Dx_exact(g * g, np.cosh(2 * r))))
c05 = np.cosh(1.0)
gg = np.logspace(-3, 1.5, 2000)
vals = np.array([Dx_exact(g * g, c05) for g in gg])
nchg = int(np.sum(np.sign(vals[1:]) != np.sign(vals[:-1])))
root = brentq(lambda g: Dx_exact(g * g, c05), 0.3, 0.8, xtol=1e-13)
print(f"  200 random (r, g): worst |covariance - closed form| = {worst:.2e} bits")
print(f"  r = 0.5: sign changes on g in [1e-3, 31.6]: {nchg};  root g = {root:.6f}  (audit: 0.5232)")
print("  roots at other r: " + ", ".join(
    f"r = {r}: {brentq(lambda g: Dx_exact(g * g, np.cosh(2 * r)), 0.05, 3, xtol=1e-12):.4f}" for r in (0.25, 1.0, 1.5)))
print(f"  F1: {'HOLDS' if worst < 1e-10 and nchg == 1 and abs(root - 0.5232) < 5e-5 else ('KILLED' if worst > 1e-8 else 'DRAGS')}")

# ---------------------------------------------------------------- F2
hr("F2 weak-coupling coefficients, QND record (g = 1e-3): chi/g^2 against the closed forms")
worst2 = 0.0
print("     r    readout     chi_Q/g^2  formula     chi_S/g^2  formula     worst rel. error")
for r in (0.25, 0.5, 1.0, 1.5):
    c = np.cosh(2 * r); s2 = c * c - 1; Lr = Lc(c); g = 1e-3
    V = state(r, [g])
    rows = [(f"hom {a:>2}°", rot(V, np.radians(a), 2), "x",
             s2 * np.cos(np.radians(a)) ** 2 / 4 * Lr,
             (c * c * np.cos(np.radians(a)) ** 2 + np.sin(np.radians(a)) ** 2) / 4 * Lr) for a in (0, 30, 60, 90)]
    rows.append(("het    ", V, "het", s2 / 8 * Lr, (c * c + 1) / 8 * Lr))
    for name, W, kind, fq, fs in rows:
        cq, cs = chi(W, 0, [2], kind) / g ** 2, chi(W, 1, [2], kind) / g ** 2
        eq = abs(cq / fq - 1) if fq > 1e-12 else abs(cq)
        es = abs(cs / fs - 1)
        worst2 = max(worst2, eq, es)
        print(f"  {r:5}  {name}   {cq:10.6f} {fq:10.6f}   {cs:10.6f} {fs:10.6f}   {max(eq, es):.1e}")
print(f"  worst relative error over 20 cases: {worst2:.1e}")
print("  Full law Delta = (c/4) g^2 [log2(1/g^2) + log2(4e/c)] - K L g^2:")
worstD = {}
for r in (0.25, 0.5, 1.0, 1.5):
    c = np.cosh(2 * r); Lr = Lc(c)
    for kind, K in (("x", (2 * c * c - 1) / 4), ("het", c * c / 4)):
        errs = []
        for g in (1e-3, 1e-4):
            form = c / 4 * g * g * (np.log2(1 / g ** 2) + np.log2(4 * E / c)) - K * Lr * g * g
            num = Delta_num(state(r, [g]), kind)
            errs.append(abs(num / form - 1))
        worstD[(r, kind)] = errs
        print(f"    r = {r:<4} {'pointer' if kind == 'x' else 'heterodyne':<10}: K L = {K * Lr:.6f}   rel. error "
              f"{errs[0]:.1e} (g = 1e-3), {errs[1]:.1e} (g = 1e-4)")
okD = all(e[0] < 1e-4 and e[1] < e[0] for e in worstD.values())
c = c05
print(f"  r = 0.5: chi'_Q + chi'_S = (cosh 4r / 4) L = {(2 * c * c - 1) / 4 * Lc(c):.6f};  second-order coefficient "
      f"(c/4) log2(4e/c) - that = {c / 4 * np.log2(4 * E / c) - (2 * c * c - 1) / 4 * Lc(c):+.6f}  (fitted in G1: -1.0082)")
print(f"  F2: {'HOLDS' if worst2 < 1e-4 and okD else ('SNAPS' if worst2 > 1e-3 else 'DRAGS')}")

# ---------------------------------------------------------------- F3
hr("F3 weak loss (loss fraction e = 1e-3): chi/e against the closed forms, and the full law")
worst3 = 0.0
okL = True
for r in (0.25, 0.5, 1.0, 1.5):
    c = np.cosh(2 * r); s2 = c * c - 1; Lr = Lc(c); sh2 = np.sinh(r) ** 2
    e = 1e-3
    V = loss_state(r, [1 - e])
    line = f"  r = {r:<4}:"
    for a in (0, 45, 90):
        W = rot(V, np.radians(a), 2)
        cq, cs = chi(W, 0, [2], "x") / e, chi(W, 1, [2], "x") / e
        worst3 = max(worst3, abs(cq / (s2 / 4 * Lr) - 1), abs(cs / ((c - 1) ** 2 / 4 * Lr) - 1))
        if a == 0: line += f" chi_Q/e = {cq:.6f} (formula {s2 / 4 * Lr:.6f})  chi_S/e = {cs:.6f} (formula {(c - 1) ** 2 / 4 * Lr:.6f})"
    errs = []
    for e in (1e-3, 1e-4):
        form = sh2 * e * (np.log2(1 / e) + np.log2(E / sh2) - 2 * c * np.log2(1 / np.tanh(r)))
        errs.append(abs(Delta_num(loss_state(r, [1 - e]), "x") / form - 1))
    okL &= errs[0] < 1e-4 * 50 and errs[1] < errs[0]
    qnd = chi(state(r, [1e-3]), 0, [2], "x") / 1e-6
    print(line + f"   QND chi_Q/g^2 = {qnd:.6f}   Delta law rel. error {errs[0]:.1e}, {errs[1]:.1e}")
    worstL = max(errs[0], locals().get("worstL", 0.0))
print(f"  worst relative coefficient error (4 r x 3 angles): {worst3:.1e};  worst Delta-law error at e = 1e-3: {worstL:.1e}")
print(f"  F3: {'HOLDS' if worst3 < 1e-4 and worstL < 1e-4 and okL else ('SNAPS' if worst3 > 1e-3 else 'DRAGS')}")

# ---------------------------------------------------------------- F4
hr("F4 the conjugate (p) readout is exact removal")
w4 = w4b = w4c = 0.0
for trial in range(100):
    N = int(rng.integers(1, 7)); r = rng.uniform(0.1, 1.5)
    gs = np.exp(rng.uniform(np.log(0.05), np.log(3), N))
    nb = 0.0 if trial % 2 == 0 else rng.uniform(0.1, 2.0)
    k = int(rng.integers(1, N + 1))
    F = sorted(rng.choice(N, k, replace=False).tolist())
    V = state(r, gs, nb)
    read = T_read(V, [2 + j for j in F], "p")
    gs0 = gs.copy(); gs0[F] = 0.0
    never = I(state(r, gs0, nb), [0], [1])
    w4 = max(w4, abs(read - never))
    if nb == 0.0:                       # full p readout restores 2 f(c); and Delta_er identity
        c = np.cosh(2 * r); G = float(np.sum(gs ** 2))
        full = T_read(V, list(range(2, 2 + N)), "p")
        w4b = max(w4b, abs(full - 2 * f1(c)))
        der = full - I(V, [0], [1])
        w4c = max(w4c, abs(der - (f1(np.sqrt(1 + c * G)) - (f1(np.sqrt(c * (c + G))) - f1(c)))))
print(f"  100 random cases (N <= 6, unequal couplings, vacuum and thermal): worst |T_p(F read) - I(F never coupled)| = {w4:.2e}")
print(f"  vacuum cases: worst |T_p(all) - 2 f(c)| = {w4b:.2e};  worst |Delta_er - (S(QS) - [f(sqrt(c(c+G))) - f(c)])| = {w4c:.2e}")
print(f"  F4: {'HOLDS' if max(w4, w4b, w4c) < 1e-10 else ('KILLED' if max(w4, w4b, w4c) > 1e-8 else 'DRAGS')}")
