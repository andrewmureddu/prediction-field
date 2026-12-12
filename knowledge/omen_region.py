"""
Part XV, X1: the omen region of a binary flag D on a binary outcome Y.
Registered predictions: predictions_xv.md (sha256 a3a45e11...).   python3 omen_region.py  (about a minute)
"""
import numpy as np

def tables(p, q, c):
    """Joint P[y, d] for y, d in {0, 1}; arrays broadcast."""
    p11 = p * q + c
    p10 = p - p11            # y=1, d=0
    p01 = q - p11            # y=0, d=1
    p00 = 1 - p - q + p11
    return np.stack([np.stack([p00, p01], -1), np.stack([p10, p11], -1)], -2)   # [..., y, d]

def ILF(J):
    J = np.clip(J, 1e-300, None)
    PY = J.sum(-1)                                  # [..., y]
    PD = J.sum(-2)                                  # [..., d]
    cond = J / PD[..., None, :]                     # P(y | d)
    i_d = (cond * np.log(cond / PY[..., :, None])).sum(-2)
    l_d = (PY[..., :, None] * np.log(PY[..., :, None] / cond)).sum(-2)
    I = (PD * i_d).sum(-1)
    L = (PD * l_d).sum(-1)
    F = -np.log((PD * np.exp(-l_d)).sum(-1))
    return I, L, F

A = lambda t: 1 / t ** 2 - 1 / (1 - t) ** 2
rng = np.random.default_rng(1500)

print("=" * 78)
print("X1.1 leading-order rule: sign(I - L) = sign(c (1-2p)(1-2q)) for weak association")
print("=" * 78)
def side(n):
    u = rng.uniform(0.02, 0.35, n)
    return np.where(rng.random(n) < 0.5, u, 1 - u)
n = 200_000
p, q = side(n * 25), side(n * 25)
cmax = np.minimum(p, q) - p * q
cmin = np.maximum(0, p + q - 1) - p * q
c = rng.uniform(cmin, cmax)
J = tables(p, q, c)
x = J / (J.sum(-1)[..., :, None] * J.sum(-2)[..., None, :]) - 1
keep = np.abs(x).max((-1, -2)) <= 0.1
p, q, c, J = p[keep][:n], q[keep][:n], c[keep][:n], J[keep][:n]
I, L, F = ILF(J)
third = c ** 3 * A(p) * A(q) / 6
sign_ok = np.sign(I - L) == np.sign(c * (1 - 2 * p) * (1 - 2 * q))
rel = np.abs((I - L) - third) / np.abs(I - L)
print(f"  tables: {len(p)}   sign rule correct: {sign_ok.mean():.5f}   "
      f"third order within 25% of exact: {(rel <= 0.25).mean():.4f}   median rel. error {np.median(rel):.4f}")
bad = ~sign_ok
if bad.any():
    print(f"  sign failures: median |p-1/2| {np.median(np.abs(p[bad] - .5)):.3f}, median |q-1/2| "
          f"{np.median(np.abs(q[bad] - .5)):.3f}, median max|x| {np.median(np.abs(x[keep][:n][bad]).max((-1, -2))):.3f}")

print("\n" + "=" * 78)
print("X1.2 F <= L for every table (Jensen)")
print("=" * 78)
m = 1_000_000
p, q = rng.uniform(0.001, 0.999, m), rng.uniform(0.001, 0.999, m)
c = rng.uniform(np.maximum(0, p + q - 1) - p * q, np.minimum(p, q) - p * q)
I, L, F = ILF(tables(p, q, c))
ok = np.isfinite(L)
print(f"  max (F - L) over {m} tables: {np.max(F[ok] - L[ok]):.2e}   violations > 1e-12: {(F[ok] - L[ok] > 1e-12).sum()}")

print("\n" + "=" * 78)
print("X1.3 strong association, rare outcome, c > 0")
print("=" * 78)
viol_a, worst_a, fails_b = 0, -np.inf, []
for p in (0.02, 0.05, 0.1, 0.2, 0.3):
    qs = np.linspace(0.005, 0.495, 60)
    row = []
    for qv in qs:
        cm = min(p, qv) - p * qv
        cs = np.linspace(cm / 400, cm, 400)
        I, L, F = ILF(tables(p, qv, cs))
        d = F - I
        if qv <= p:
            viol_a += (d > 1e-12).sum(); worst_a = max(worst_a, d.max())
        elif qv >= 1.1 * p:
            if not (d[0] < 0 and d[-1] > 0):
                fails_b.append((p, round(qv, 3), d[0], d[-1]))
        # where does the F-omen end?
        row.append((qv, (d < 0).mean()))
    frac = " ".join(f"{fr:4.2f}" for qv, fr in row[::6])
    print(f"  p={p:4.2f}: share of association range that is F-omen, q = {', '.join(f'{v:.2f}' for v, _ in row[::6])}")
    print(f"           {frac}")
print(f"  (a) q <= p: violations {viol_a}, worst F - I = {worst_a:.3e}")
print(f"  (b) q >= 1.1p: failures {len(fails_b)}" + (f"  first: {fails_b[:4]}" if fails_b else ""))

# a few named tables for the write-up
print("\n  examples (p = 0.10):")
for qv, frac_c in ((0.05, 1.0), (0.10, 1.0), (0.12, 0.5), (0.12, 1.0), (0.30, 0.2), (0.30, 1.0)):
    cm = min(0.10, qv) - 0.10 * qv
    I, L, F = ILF(tables(0.10, qv, frac_c * cm))
    print(f"    q={qv:.2f}, c={frac_c:.0%} of max: L/I={L / I:.3f}  F/I={F / I:.3f}")
