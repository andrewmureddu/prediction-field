# bring-up at an unscored point (r = 0.7, nb = 0.2): closed form vs score.slope
import mpmath as mp, time
import wcore as W, score as S
mp.mp.dps = 60
t=time.time()
r, nb = mp.mpf("0.7"), mp.mpf("0.2")
k = W.k_empty(nb, r, "0.05")
e0 = S.eta_empty(nb, r)
print("k_empty(W) =", mp.nstr(k, 20), " 1-eta_empty(S) =", mp.nstr(1-e0, 20))
print("I0 W vs S:", mp.nstr(W.I0(k, nb, r), 20), mp.nstr(S.I0(1-k, nb, r), 20))
print("slope W:", mp.nstr(W.slope_cf(k, nb, r), 25))
print("slope S:", mp.nstr(S.slope("q", nb, r, e0=1-k), 25))
print("time", time.time()-t)
