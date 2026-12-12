"""X1.3 diagnostic (not registered): where does (a) fail?  For q <= p, find the association share at which F = I."""
import numpy as np
exec(open("omen_region.py").read().split("A = lambda")[0])
for p in (0.02, 0.05, 0.1, 0.2, 0.3):
    out = []
    for r in (0.2, 0.5, 0.8, 0.9, 0.95, 0.99, 1.0):
        qv = r * p
        cm = min(p, qv) - p * qv
        cs = np.linspace(cm / 2000, cm, 2000)
        I, L, F = ILF(tables(p, qv, cs))
        bad = F > I
        out.append(f"q/p={r:.2f}: " + (f"F>I above {cs[bad].min() / cm:.3f} of c_max" if bad.any() else "omen at all c"))
    print(f"p={p}: " + " | ".join(out))
