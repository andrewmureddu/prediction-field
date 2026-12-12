"""
Part XV, X3 check (not registered): is Theta robust to the table interpolation, and do direct simulations agree?
(1) recompute Theta from quantum_commons_table.npz with three spline settings;
(2) re-simulate the n = 2 best response at the table's Nash point and the symmetric social optimum on fresh seeds.
python3 quantum_commons_check.py   (about 10 minutes)
"""
import numpy as np, sys
from scipy.interpolate import RectBivariateSpline
from scipy.optimize import minimize_scalar, brentq
sys.argv = ["x", "none"]
sys.path.insert(0, __file__.rsplit("/", 1)[0] if "/" in __file__ else ".")
from quantum_commons import harvest

d = np.load("quantum_commons_table.npz")
gs, Go, Ht = d["gs"], d["Go"], d["H"]
print("(1) Theta under different interpolations")
for G0, sm in ((0.05, 0.0), (0.05, len(gs) * len(Go) * 4e-4), (0.2, 0.0), (0.02, len(gs) * len(Go) * 1e-4)):
    spl = RectBivariateSpline(np.log(gs), np.log(Go + G0), np.log(Ht), kx=3, ky=3, s=sm)
    h = lambda g, Gm: float(np.exp(spl(np.log(g), np.log(Gm + G0))[0, 0]))
    lo, hi = gs[0], gs[-1]
    br = lambda Gm: np.exp(minimize_scalar(lambda lg: -h(np.exp(lg), Gm), bounds=(np.log(lo), np.log(hi)),
                                           method="bounded").x)
    row = []
    for n in (2, 3):
        Gs = np.exp(minimize_scalar(lambda lG: -n * h(np.exp(lG) / n, (n - 1) * np.exp(lG) / n),
                                    bounds=(np.log(n * lo), np.log(n * hi / 1.5)), method="bounded").x)
        f = lambda lg: np.log(br((n - 1) * np.exp(lg))) - lg
        gN = np.exp(brentq(f, np.log(0.3), np.log(3.0)))
        row.append(f"n={n}: G_soc={Gs:.3f} G_Nash={n * gN:.3f} Theta={n * gN / Gs:.3f}")
    print(f"  G0={G0}, smoothing={sm:.3f}: " + " | ".join(row))

print("\n(2) direct simulation, n = 2, fresh seeds")
gN = 1.032
own = np.linspace(0.6, 1.6, 11)
hv = [harvest(g, gN, seed=7000 + k)[0] for k, g in enumerate(own)]
c2 = np.polyfit(own, hv, 2)
print("  own g : " + " ".join(f"{g:.2f}" for g in own))
print("  H     : " + " ".join(f"{v:.4f}" for v in hv))
print(f"  best response to g_other = {gN}: quadratic-fit argmax = {-c2[1] / (2 * c2[0]):.3f}")
Gsym = np.linspace(0.8, 2.0, 13)
tot = [2 * harvest(G / 2, G / 2, seed=8000 + k)[0] for k, G in enumerate(Gsym)]
c3 = np.polyfit(Gsym, tot, 2)
print("  G     : " + " ".join(f"{G:.2f}" for G in Gsym))
print("  total : " + " ".join(f"{v:.4f}" for v in tot))
Gsoc = -c3[1] / (2 * c3[0])
print(f"  social optimum (quadratic fit) G = {Gsoc:.3f}  ->  Theta(2) = {2 * gN / Gsoc:.3f}")
