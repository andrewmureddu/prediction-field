"""Batch AH diagnostic D1 (UNREGISTERED; written after AH1-AH5 were scored): x*(r) at rho_inf(r), eps = 0.05."""
import agcore as A, ocore as o
for r in (0.2467, 0.3, 0.5, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0):
    rho = A.rho_inf(r); v, x = A.min_x(r, rho, 1e-12)
    print(f"   r={r}: rho_inf={rho:.6f} x*={x:.6f} x*-1/2={x-0.5:+.2e}", flush=True)
