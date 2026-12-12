import onset_core as oc, mpmath as mp, time
mp.mp.dps = 60
e = oc.I_eta_empty(1.0)
i0 = oc.I_I0(e, 1.0)
print("eta*_empty(1) =", mp.nstr(e, 12), " I0-eps", mp.nstr(i0 - oc.EPS, 3))
for y in (0.03, 0.01, 0.005):
    t = time.time()
    best = None
    for s in range(-60, 1, 2):
        x = mp.e ** s
        d = oc.I_delta(e, x, y, 1.0) - i0
        if best is None or d < best[0]: best = (d, s)
    print(y, mp.nstr(best[0], 5), best[1], f"{time.time()-t:.1f}s")
