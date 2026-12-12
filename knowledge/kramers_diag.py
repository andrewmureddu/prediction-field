"""
Part XV, X2.4 diagnostic (not registered): where the stationary P(alive) = 1/2 for several noise levels.
It converges to the Maxwell point S_M as noise -> 0 and stays above the one-seizer edge 1.1903.
python3 kramers_diag.py   (needs kramers_clock.py in the same folder; about 30 s)
"""
import numpy as np
from scipy.optimize import brentq
src = open(__file__.replace("kramers_diag.py", "kramers_clock.py")).read()
exec(src.split('print("\\n" + "=" * 78)\nprint("X2.3')[0])
exec("def p_alive" + src.split("def p_alive")[1].split("for S in")[0])
sdT, slT = roots(SM); dVM = V(sdT, SM) - V(slT, SM)
for ratio in (5, 10, 20, 40):
    D = dVM / ratio
    Sh = brentq(lambda S: p_alive(S, D) - 0.5, Ssn + 1e-3, SM + 0.05, xtol=1e-7)
    print(f"barrier/D at S_M = {ratio:3d}: P(alive) = 1/2 at S = {Sh:.5f}  (S_M = {SM:.5f}, one-seizer edge 1.1903)")
