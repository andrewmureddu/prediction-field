"""AC bring-up at an unscored point: reproduce X's printed c1,Q(N) and c1,het(N) at eps = 2, r = 6."""
import time
import mpmath as mp
import accore as A

t0 = time.time()
c1q, nq = A.c1_N("Q", 6, 2)
c1h, nh = A.c1_N("het", 6, 2)
print("bring-up eps = 2, r = 6")
print("  n_q0   =", mp.nstr(nq, 25), " (X table: 13562.39929251192)")
print("  c1,Q(N)  =", mp.nstr(c1q, 12), " (X table: -0.288190903)")
print("  n_c^het =", mp.nstr(nh, 25), " (X table: 13562.39928943982)")
print("  c1,het(N)=", mp.nstr(c1h, 12), " (X table: -0.163192439)")
print(f"  time {time.time() - t0:.1f} s")
