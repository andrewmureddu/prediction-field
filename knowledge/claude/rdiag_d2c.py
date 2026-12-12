"""Batch R diagnostic D2c (UNREGISTERED): slope-route n_q0/sinh^2 r at r = 6-8, and step-size sensitivity."""
import math, time
import rcore as R
T0 = time.time()
print(f"=== rdiag D2c (unregistered) start {time.strftime('%H:%M:%S', time.gmtime())} UTC ===", flush=True)
for r in (5.0, 6.0, 7.0, 8.0):
    N = math.sinh(r) ** 2
    for hs in (1e-5, 1e-6):
        ns = R.math.exp(R.brentq(lambda l: R.slope_q(math.exp(l), r, hs), math.log(0.3 * N), math.log(0.7 * N), xtol=1e-12))
        print(f"r = {r}: N = {N:.6e}  step = {hs:g}  n_q0 (slope zero) = {ns:.6e}  ratio = {ns / N:.6f}", flush=True)
print(f"=== D2c done in {time.time() - T0:.1f} s ===")
