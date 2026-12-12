"""
Prediction field, Part VII: the October white paper, integrated.

1. Arithmetic check of the paper's reported improvements and sample counts.
2. Reconciliation under R3: a selection weight that depends on an UNREACHABLE
   variable h, which is merely correlated with a reachable access observable D
   in the natural course of evolution.  Compare with a REACHABLE weight that
   depends on D itself.  Observational prediction (the paper's sections 5-6)
   versus intervention on D (the paper's section 9, "the decisive obligation").
"""
import numpy as np

print("=" * 72)
print("1. Reported numbers")
print("=" * 72)
auc0, auc1 = 0.547109, 0.622653
pr0, pr1 = 0.092519, 0.120919
ll0, ll1 = 0.293222, 0.286185
nll0, nll1 = 1.196772, 0.842205
acc0, acc1 = 0.466757, 0.644505
print(f"  ROC AUC gain           {auc1-auc0:.6f}   (paper 0.075544)")
print(f"  PR AUC relative gain   {100*(pr1/pr0-1):.4f}%  (paper 30.6964%)")
print(f"  timing log-loss drop   {100*(1-ll1/ll0):.4f}%   (paper 2.3999%)")
print(f"  location NLL drop      {100*(1-nll1/nll0):.4f}%  (paper 29.6269%)")
print(f"  accuracy gain          {100*(acc1-acc0):.4f} pp (paper 17.7748)")
n_test = 900   # 30% of 3,000 trajectories
for name, f, obs in [("control", 0.8207, 732), ("candidate", 0.8107, 737)]:
    mu, sd = n_test * f, np.sqrt(n_test * f * (1 - f))
    print(f"  {name:9s} held-out collapses {obs}, expected {mu:.1f} +/- {sd:.1f}  (z = {(obs-mu)/sd:+.2f})")
print(f"  uniform 4-branch NLL = ln 4 = {np.log(4):.4f}")

print("\n" + "=" * 72)
print("2. Prediction reads it; intervention cannot pull it (R3)")
print("=" * 72)
rng = np.random.default_rng(7)
N, b, c = 400_000, 1.2, 0.8          # weight strength b, shadow fidelity c
h = rng.normal(0, 1, N)               # unreachable selection variable
D_nat = c * h + np.sqrt(1 - c * c) * rng.normal(0, 1, N)   # reachable shadow, natural course
D_do = rng.normal(0, 1, N)            # Bob sets the shadow himself: do(D)

def outcome(drive):                   # two branches, Born 1/2 each; weight ratio e^{b*drive}
    p1 = 1 / (1 + np.exp(-b * drive))
    return (rng.random(N) < p1).astype(int)

def nll(y, p): return -np.mean(y * np.log(p) + (1 - y) * np.log(1 - p))

def fit_logit(x, y, iters=60):        # 1-feature logistic regression by Newton
    w = np.zeros(2); X = np.c_[np.ones_like(x), x]
    for _ in range(iters):
        p = 1 / (1 + np.exp(-X @ w)); g = X.T @ (y - p)
        H = (X * (p * (1 - p))[:, None]).T @ X; w += np.linalg.solve(H, g)
    return w

print(f"{'rule':<22}{'regime':<16}{'Born NLL':>9}{'with D':>9}{'gain':>8}{'P(1) if D=+1':>14}{'P(1) if D=-1':>14}")
for rule in ["unreachable (R3)", "reachable W(D)"]:
    for regime, D in [("natural", D_nat), ("Bob sets D", D_do)]:
        drive = h if rule.startswith("unreach") else D
        y = outcome(drive)
        tr, te = slice(0, N // 2), slice(N // 2, N)
        w = fit_logit(D[tr], y[tr])
        p = 1 / (1 + np.exp(-(w[0] + w[1] * D[te])))
        nb, na = nll(y[te], np.full(N // 2, 0.5)), nll(y[te], p)
        hi = y[D > 0.8].mean(); lo = y[D < -0.8].mean()
        print(f"{rule:<22}{regime:<16}{nb:9.4f}{na:9.4f}{100*(1-na/nb):7.2f}%{hi:14.4f}{lo:14.4f}")
print("  Under R3 the shadow predicts in the natural course and loses all power under")
print("  intervention: Bob's setting of D moves nothing.  A reachable W keeps its power")
print("  under intervention, which is exactly Theorem 5's signaling channel.")
