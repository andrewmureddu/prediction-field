import time, math, numpy as np
import ocore as o, rcore as R, ucore as U
rng=np.random.default_rng(1)
# polar roundtrip on random symplectic
for i in range(3):
    S = U.Ou(*rng.uniform(-3,3,4)) @ U.expK(U.Kmat(rng.uniform(-1,1,6)))[0]
    z = U.zpack(0.5, S, (1.0,0.3))
    x,S2,Si2,om = U.unpack(z)
    print("roundtrip", abs(S2-S).max(), abs(S2@Si2-np.eye(4)).max(), om)
# timing at an unscored point
m = U.Mix(0.1, 0.7, 0.3, 0.5, 0.5)
z = U.random_starts(1)[0]
x,S,Si,om = U.unpack(z)
t=time.time()
for _ in range(2000): m.d_mix_S(S,Si,om)
print("per eval us", (time.time()-t)/2000*1e6)
sts = U.start_targets(hom_t=(1.0,), tms_phi=(-0.3,))
print("n starts", len(sts))
t=time.time(); v,zz = U.m_mix(0.1, 0.3, 0.5, 0.5, sts[:3]); print("3 starts", time.time()-t, "s")
