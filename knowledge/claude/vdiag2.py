"""Batch V diagnostics, part 2 (UNREGISTERED; after scoring). n_q0 to more digits, and the old record set
(pair, het, hom) at y = 1e-5, to see whether J's shift over the homodyne vanishes as y -> 0."""
import math, time
import ocore as o
import qcore as q
T0 = time.time()
print(f"vdiag2.py start {time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime())} UTC", flush=True)
s, roots = q.nq0(0.5, [0.080, 0.085, 0.088, 0.092])
print(f"D4 n_q0(r = 0.5) = {roots}  (signs {['%+.2e' % v for v in s]})", flush=True)
for nb in (0.0835, 0.0840, 0.0845):
    print(f"   y = 1e-5, nb = {nb}: Fdiff(pair/het/hom) = {q.Fdiff(1e-5, nb, 0.5, with_hom=True):+.6e}", flush=True)
nx = q.nx(1e-5, 0.5, 0.0835, 0.0850, with_hom=True)
print(f"D5 n_x(1e-5) with pair, het, hom = {nx:.6f}", flush=True)
print(f"done in {time.time()-T0:.1f} s")
