"""Batch X bring-up (unscored point r = 1, nb = 0.3, eps = 0.05): closed-form het slope vs tcore numerical; timing."""
import time, mpmath as mp
import xcore as X, tcore as T
mp.mp.dps = 60; T.set_eps("0.05"); T.set_model("Q")
t0 = time.time()
r, nb = mp.mpf(1), mp.mpf("0.3")
e = T.eta_empty(nb, r); k = 1 - e
kx = X.k_empty(nb, r, "0.05")
print("k tcore", mp.nstr(k, 30), " k xcore", mp.nstr(kx, 30))
a = X.slope_het(kx, nb, r); b = T.slope("het", nb, r, e0=e)
print("het slope closed", mp.nstr(a, 30), " numerical", mp.nstr(b, 30), " rel", mp.nstr((a - b) / b, 3))
a = X.slope_q(kx, nb, r); b = T.slope("q", nb, r, e0=e)
print("q slope closed", mp.nstr(a, 30), " numerical", mp.nstr(b, 30), " rel", mp.nstr((a - b) / b, 3))
print(f"{time.time()-t0:.1f}s")
