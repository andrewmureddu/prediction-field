"""AE bring-up at an unscored point (nb = 0.5, y = 0.7, r = 0.6)."""
import aecore as E, time
nb, y, r = 0.5, 0.7, 0.6
eD = E.eta_D(nb, y); rec = E.record(eD*0.999, y, nb)
print("eta_D", eD, "rec", rec, "delta", E.d_record(eD*0.999, y, nb, r, rec))
t=time.time(); print("minJ at 0.98", E.minJ(eD*0.98, y, nb, r, extra=[])[0], time.time()-t)
