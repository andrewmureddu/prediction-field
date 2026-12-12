"""AF bring-up at an unscored point (r = 0.35, nb = 500): timing and x* only."""
import time, ocore as o
t = time.time(); g = o.gain("q", 1.0, 500.0, 0.35)
print("r=0.35 nb=500:", g["es"], "rho", (1 - g["es"]) * 501, "x*", g["x"], f"{time.time()-t:.1f} s")
