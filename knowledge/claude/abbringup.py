"""Batch AB bring-up at an unscored point (r = 0.75, nb = 0.004, y = 1): closed form vs AA's fibre solver."""
import time, datetime, numpy as np, ocore as o, aacore as A, abcore as C
print(f"abbringup.py start {datetime.datetime.now(datetime.UTC).strftime('%H:%M:%S')} UTC")
t=time.time(); r, nb, y = 0.75, 0.004, 1.0
es = o.gain("q", y, nb, r)["es"]; print(f"   eta*_q = {es:.12f}")
pt, val, d, dm, ws = C.point_and_wstar(es, y, nb, r)
cf = C.CF(es, y, nb, r, ws)
print(f"   q = {cf.q:.10f} S = {cf.S:.10f} slopes dsig/dx = {cf.B1:.10f} dk2/dx = {cf.A1:.10f}")
for x in (0.6, 0.8, 0.95, 1.0):
    k, s = cf.kappa(x), cf.sig(x)
    res = np.max(np.abs(pt.w(x, k, s) - ws))
    print(f"   x = {x}: k = {k:.10f} sig = {s:.10e}  |w - w_f| = {res:.1e}")
print("   ends:", cf.ends()); print("   bell:", cf.bell())
print(f"done in {time.time()-t:.1f} s")
