"""Bring-up at an unscored point (r = 0.25, nb = 0.005, y = 1): exercises wstar, fibre and trace. Not a registered number."""
import time, numpy as np, ocore as o, aacore as A, aascore as S
t=time.time()
es = o.gain("q", 1.0, 0.005, 0.25)["es"]
pt = A.Point(es, 1.0, 0.005, 0.25)
dm, ws, x0, k0, s0 = S.plateau(pt)
k1, s1, res = A.fibre_at_x(pt, ws, x0, (k0, s0)); print("fibre at xJ", k1, s1, res)
L, R, ok = S.ends(pt, ws, x0, k1, s1)
print("time", time.time()-t)
