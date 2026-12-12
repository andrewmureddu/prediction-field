"""
Part XVIII independent check.  Imports nothing from xviii.py.
Different routes: the Kalman prior variance by bisection on the steady-state Riccati equation (not the
closed form); optima by
golden-section search; Nash points by damped best-response iteration (not root-finding); floor thresholds by
bisection on phi with a scan over R (not over x = R^k); one dynamic programme on a different grid and step.
A check by the same author, not a blind audit.
python3 indep_xviii.py
"""
import math
import numpy as np

def prior_var(r, a2, q):
    """Steady-state prior variance: the root of F(P) = a2*P/(1 + r*P) + q - P, found by bisection in log P
    (vectorised). F(q) >= 0 and F(hi) < 0 with hi = min(q/(1 - a2), q + a2/r) (+ margin)."""
    r, a2, q = np.broadcast_arrays(np.asarray(r, float), np.asarray(a2, float), np.asarray(q, float))
    lo = np.log(np.maximum(q, 1e-300))
    with np.errstate(divide="ignore"):
        cap1 = np.where(a2 < 1, q / np.maximum(1 - a2, 1e-300), np.inf)
    cap2 = q + a2 / np.maximum(r, 1e-300)
    hi = np.log(np.minimum(cap1, cap2) * 1.000001 + 1e-300)
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        P = np.exp(mid)
        F = a2 * P / (1 + r * P) + q - P
        lo = np.where(F > 0, mid, lo)
        hi = np.where(F > 0, hi, mid)
    return np.exp(0.5 * (lo + hi))

def harvest(r, R, world):
    q = np.exp(-2.0 * np.asarray(R, float))
    a2 = 0.0 * q if world == "A" else 1.0 - q
    return 0.5 * np.log1p(np.asarray(r, float) * prior_var(r, a2, q))

def golden(fun, lo, hi, it=70):
    g = (math.sqrt(5) - 1) / 2
    a, b = lo, hi
    c, d = b - g * (b - a), a + g * (b - a)
    fc, fd = fun(c), fun(d)
    for _ in range(it):
        if fc > fd:
            b, d, fd = d, c, fc
            c = b - g * (b - a)
            fc = fun(c)
        else:
            a, c, fc = c, d, fd
            d = a + g * (b - a)
            fd = fun(d)
    return 0.5 * (a + b)

def argmax_pos(fun, lo=1e-4, hi=30.0):
    xs = np.logspace(math.log10(lo), math.log10(hi), 300)
    v = fun(xs)
    j = int(np.argmax(v))
    a, b = math.log(xs[max(j - 1, 0)]), math.log(xs[min(j + 1, len(xs) - 1)])
    return math.exp(golden(lambda lx: float(fun(np.array([math.exp(lx)]))[0]), a, b))

def social(n, world):
    return argmax_pos(lambda R: n * harvest(R / n, R, world))

def nash(n, world, r0=0.5, damp=0.7, it=200):
    r = r0
    for _ in range(it):
        br = argmax_pos(lambda x: harvest(x, x + (n - 1) * r, world))
        rn = (1 - damp) * r + damp * br
        if abs(rn - r) < 1e-10:
            break
        r = rn
    return n * r

print("=" * 80)
print("Floors: phi_c(n) by bisection on phi, max of eps over an R scan (EXP and GAU)")
print("=" * 80)
for name, g, eg in (("EXP", lambda R: np.exp(-2 * R), lambda R: 2 * R),
                    ("GAU", lambda R: np.exp(-R * R), lambda R: 2 * R * R)):
    Rs = np.logspace(-3, 2, 400001)
    for n in (1, 2, 3, 5):
        lo, hi = 1e-12, 0.9
        for _ in range(80):
            phi = math.sqrt(lo * hi)
            gv = g(Rs)
            e = (1 - phi) * gv * eg(Rs) / (phi + (1 - phi) * gv)
            if e.max() > n: lo = phi
            else: hi = phi
        print(f"  {name} n={n}: phi_c = {math.sqrt(lo * hi):.7f}")

print("\n" + "=" * 80)
print("World A and B (EXP): Riccati bisection, golden section, damped best-response Nash")
print("=" * 80)
RB = argmax_pos(lambda r: harvest(r, r, "B"))
PB = float(prior_var(np.array([RB]), np.array([1 - math.exp(-2 * RB)]), np.array([math.exp(-2 * RB)]))[0])
print(f"  single watcher: A R* = {argmax_pos(lambda r: harvest(r, r, 'A')):.6f}   B R* = {RB:.6f}, u* = {RB * PB:.6f}")
soc = {}
for n in (1, 2, 3, 5):
    sA, sB = social(n, "A"), social(n, "B")
    soc[n] = sB
    if n == 1:
        print(f"  n=1: A R_soc = {sA:.5f}   B R_soc = {sB:.5f}")
        continue
    nA, nB = nash(n, "A"), nash(n, "B")
    print(f"  n={n}: A R_soc={sA:.5f} R_nash={nA:.5f} Theta_A={nA / sA:.4f} | "
          f"B R_soc={sB:.5f} R_nash={nB:.5f} Theta_B={nB / sB:.4f}")
print(f"  R_soc,B(3)/R_soc,B(1) = {soc[3] / soc[1]:.4f}")

d = 1e-4
def lh(r, R, w):
    return math.log(float(harvest(np.array([r]), np.array([R]), w)[0]))
for share in (0.25, 1.0):
    r = share * RB
    al = (lh(r * math.exp(d), RB, "B") - lh(r * math.exp(-d), RB, "B")) / (2 * d)
    b = -(lh(r, RB * math.exp(d), "B") - lh(r, RB * math.exp(-d), "B")) / (2 * d)
    print(f"  kappa_B at share {share}: {b / al:.5f}   (alpha {al:.5f}, b {b:.5f})")

print("\n" + "=" * 80)
print("Lag with impatience, one watcher, EXP, rho T = 2 (predicted m* = 1.5): different grid and step")
print("=" * 80)
M, Nm, Nr, dt, rho = 3.0, 601, 1201, 0.0025, 2.0
m = np.linspace(0, M, Nm); r = np.linspace(0, M, Nr)
mm, rr = np.meshgrid(m, r, indexing="ij")
mp = np.clip(mm + dt * (rr - mm), 0, M)
pos = mp / (M / (Nm - 1)); i0 = np.minimum(np.floor(pos).astype(int), Nm - 2); w = pos - i0
rew = 0.5 * np.log1p(rr * np.exp(-2 * mm)) * dt
beta = math.exp(-rho * dt)
V = np.zeros(Nm)
for it in range(400000):
    Q = rew + beta * (V[i0] * (1 - w) + V[i0 + 1] * w)
    Vn = Q.max(axis=1)
    if np.max(np.abs(Vn - V)) < 1e-12:
        V = Vn; break
    V = Vn
pol = r[np.argmax(Q, axis=1)]
cross = np.where(np.diff(np.sign(pol - m)) != 0)[0]
print(f"  policy fixed point r*(m) = m near m = {m[cross[0]]:.4f}..{m[cross[0] + 1]:.4f}  (grid step {M / (Nm - 1):.4f})")
