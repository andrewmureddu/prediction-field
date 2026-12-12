"""E4 diagnostic (not registered): is RECOMB-A's gap true bistability or slow convergence?
Re-run the down and up sweeps to lambda, then relax each state for many more generations at fixed lambda."""
import numpy as np, sys
sys.argv = ["x"]
src = open("collapse_sticky.py").read().split('print(f"H(w0)')[0]
exec(src)
def state_at(kind, lam_target, leg):
    p = w0.copy()
    for lg, lams in (("down", LAMS_DOWN), ("up", LAMS_UP)):
        for lam in lams:
            for _ in range(GENS):
                m = lam * w0 + (1 - lam) * G(p, kind); p = m / m.sum()
            if lg == leg and abs(lam - lam_target) < 1e-9:
                return p
def relax(p, lam, kind, gens):
    for _ in range(gens):
        m = lam * w0 + (1 - lam) * G(p, kind); p = m / m.sum()
    return p
for lam in (0.03, 0.06, 0.09, 0.12):
    pd, pu = state_at("RECOMB-A", lam, "down"), state_at("RECOMB-A", lam, "up")
    line = f"lam={lam:.2f}: H after sweep down {H(pd):.4f} up {H(pu):.4f}"
    for extra in (3000, 30000, 300000):
        pd, pu = relax(pd, lam, "RECOMB-A", extra if extra == 3000 else extra - (3000 if extra == 30000 else 30000)), \
                 relax(pu, lam, "RECOMB-A", extra if extra == 3000 else extra - (3000 if extra == 30000 else 30000))
        line += f" | +{extra} gens: {H(pd):.4f} / {H(pu):.4f}"
    print(line, flush=True)
