"""Batch AD bring-up at an unscored point (r = 0.5, nb = 0.004, y = 0.985): timing and consistency only."""
import time, datetime
import numpy as np
import ocore as o, vcore as v, adcore as D
print(f"adbringup.py start {datetime.datetime.now(datetime.UTC).strftime('%Y-%m-%d %H:%M:%S')} UTC")
t = time.time(); wf = D.WF(0.985, 0.004, 0.5); print("  ", wf.line(), f"[{time.time()-t:.1f} s]")
t = time.time(); wg = D.WF(0.984, 0.004, 0.5, w0=wf.ws); print("  ", wg.line(), f"[{time.time()-t:.1f} s, warm]")
t = time.time(); m = v.margin(0.985, 0.004, 0.5); print(f"   margin(0.985, 0.004) = {m[0]:+.6e} [{time.time()-t:.1f} s]")
