import onset_core as oc, mpmath as mp, cw_ref, numpy as np
mp.mp.dps = 40
r = mp.mpf("0.25")
for nb, ea in ((1000, mp.mpf("0.9951013559238")), (10000, mp.mpf("0.99950766040086"))):
    nbm = mp.mpf(nb)
    i0 = oc.H_I0(ea, nbm, r)
    xs = [mp.mpf(v) for v in ("1e-6", "1e-4", "0.001", "0.005", "0.01", "0.03", "0.05", "0.1", "0.2", "0.5", "0.8", "0.95", "1")]
    print(nb, "I0-eps", mp.nstr(i0 - oc.EPS, 4))
    print("   ", "  ".join(f"{mp.nstr(x,2)}:{mp.nstr(oc.H_delta(ea, x, nbm, r) - i0, 4)}" for x in xs))
    dd = [cw_ref.delta(float(ea), x, 0.25, nb) - cw_ref.delta(float(ea), 0.0, 0.25, nb) for x in np.linspace(0,1,11)]
    print("    double:", np.array2string(np.array(dd), precision=2))
