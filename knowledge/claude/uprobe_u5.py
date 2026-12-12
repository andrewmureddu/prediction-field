# bring-up probe (unregistered): is U5's optimum a numerical artefact?
import math, numpy as np, ocore as o, rcore as R, ucore as U, subprocess
a=np.load("u_gopt_u5.npy"); z=a[:-2]; es=a[-2]
x,S,Si,om=U.unpack(z)
print("x",x,"om",om,"svd S",np.linalg.svd(S,compute_uv=False), "cond", np.linalg.cond(S))
print("S Om S^T - Om max", abs(S@U.OM@S.T-U.OM).max(), " S Si - I", abs(S@Si-np.eye(4)).max())
for e in (es*(1-1e-7), 0.5, 0.3):
    F=U.Mix(e,x,1.0,1.0,0.5)
    W=np.diag([math.sqrt(om[0]),math.sqrt(om[1])]*2)
    L=F.C@Si.T@W; M=W@Si@F.VB@Si.T@W+np.eye(4)
    Vc=F.VA-L@np.linalg.solve(M,L.T); Vc=(Vc+Vc.T)/2
    ev=np.sort(np.abs(np.linalg.eigvals(R.OM4@Vc)))
    print(f"eta={e:.6f} d_mix={F.d_mix_S(S,Si,om):.10f}  symplectic eigs of Vc={ev[::2]}  min eig(Vc+iOm)={np.linalg.eigvalsh(Vc+1j*R.OM4).min():.3e}")
