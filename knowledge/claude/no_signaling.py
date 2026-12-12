"""
Prediction field, Part VI, section 29: access weights signal.

S = Alice's qubit; E1, E2 = environment fragments; A = blank ancilla in Bob's lab.
Initial branch-recording state:  |Psi> = c0|0>_S|0>_E1|0>_E2|0>_A + c1|1>_S|1>_E1|1>_E2|0>_A
Bob holds E1 and A.  He can, locally:
  (i)   do nothing                                  -> fragments E1, E2 each carry the record
  (ii)  copy E1 into A        (CNOT E1->A)          -> E1, E2, A each carry it   (redundancy up)
  (iii) hide E1 in a parity   (H on A, CNOT A->E1)  -> only E2 carries it        (redundancy down)
Redundancy R = number of single-qubit environment fragments F with I(S:F) >= (1-delta) H(S).
Rule under test (access-weighted Born):  P(i) = |c_i|^2 W_i / sum_j |c_j|^2 W_j,
illustrative weight W_1/W_0 = 1 + kappa*R.  Any W whose ratio depends on R behaves alike.
"""
import numpy as np
from itertools import product

n = 4  # qubit order: S, E1, E2, A
def ket(bits):
    v = np.zeros(2**n, complex); v[int("".join(map(str, bits)), 2)] = 1; return v

def op1(U, k):
    mats = [np.eye(2)] * n; mats[k] = U
    out = mats[0]
    for m in mats[1:]: out = np.kron(out, m)
    return out

def cnot(c, t):
    M = np.zeros((2**n, 2**n))
    for b in product([0, 1], repeat=n):
        b2 = list(b)
        if b[c]: b2[t] ^= 1
        M[int("".join(map(str, b2)), 2), int("".join(map(str, b)), 2)] = 1
    return M

def rho_of(psi, keep):
    T = psi.reshape([2] * n)
    rest = [k for k in range(n) if k not in keep]
    T = np.transpose(T, keep + rest).reshape(2**len(keep), -1)
    return T @ T.conj().T

def S_vn(r):
    w = np.linalg.eigvalsh(r); w = w[w > 1e-12]; return float(-(w * np.log2(w)).sum())

def MI(psi, a, b):
    return S_vn(rho_of(psi, a)) + S_vn(rho_of(psi, b)) - S_vn(rho_of(psi, sorted(a + b)))

def redundancy(psi, delta=0.05):
    HS = S_vn(rho_of(psi, [0]))
    return sum(MI(psi, [0], [k]) >= (1 - delta) * HS for k in (1, 2, 3))

Had = np.array([[1, 1], [1, -1]]) / np.sqrt(2)
c0, c1 = np.sqrt(0.5), np.sqrt(0.5)
psi0 = c0 * ket([0, 0, 0, 0]) + c1 * ket([1, 1, 1, 0])
moves = {
    "(i)   nothing":         psi0,
    "(ii)  copy E1 -> A":    cnot(1, 3) @ psi0,
    "(iii) hide E1 in parity": cnot(3, 1) @ op1(Had, 3) @ psi0,
}
kappa = 0.2
print(f"{'Bob does':<26}{'rho_S unchanged?':>17}{'R':>4}{'Born P(1)':>11}{'access P(1)':>13}")
rhoS0 = rho_of(psi0, [0])
for name, psi in moves.items():
    rS = rho_of(psi, [0])
    R = redundancy(psi)
    p = np.real(np.diag(rS))
    W = np.array([1.0, 1 + kappa * R])
    P1 = p[1] * W[1] / (p @ W)
    print(f"{name:<26}{str(np.allclose(rS, rhoS0)):>17}{R:>4}{p[1]:11.4f}{P1:13.4f}")
# (iv) Bob measures E1 in the record basis: S is left in |j> w.p. p_j; eigenstate rule -> P(1|j) = delta
P1_meas = sum(np.real(rhoS0[j, j]) * (1.0 if j == 1 else 0.0) for j in (0, 1))
print(f"{'(iv)  measures E1':<26}{'True':>17}{'-':>4}{np.real(rhoS0[1,1]):11.4f}{P1_meas:13.4f}")
print("Bob's move is local; Alice's reduced state is identical in all four rows.")
print("Born statistics cannot tell the rows apart.  Access-weighted statistics can: a channel.")

# Capacity of the channel per measured copy (Bob chooses (ii) or (iii), Alice reads one outcome)
def h2(p): return 0 if p in (0, 1) else -(p*np.log2(p) + (1-p)*np.log2(1-p))
Pa = [ (0.5*(1+kappa*R))/(0.5+0.5*(1+kappa*R)) for R in (3, 1)]
cap = max(h2(0.5*Pa[0]+0.5*Pa[1]) - 0.5*h2(Pa[0]) - 0.5*h2(Pa[1]) for _ in [0])
print(f"\nBits per shot with equiprobable inputs (kappa={kappa}): {cap:.4f}"
      f"   -> N shots signal ~N*{cap:.4f} bits faster than light")

print("\nTiming-only variant: collapse hazard depends on R, outcome weights stay Born.")
print("If the hazard fires while coherence K>0, it removes K from rho_S; Alice's")
print("interference visibility then depends on Bob's choice:")
for K in [0.0, 0.01, 0.1]:
    for R in (3, 1):                  # hazard gamma(R) = gamma0 * R, gamma0 = 1, t = 1
        t = 1.0
        vis = K * np.exp(-1.0 * R * t)
        print(f"   residual K={K:4.2f}  R={R}: visibility at t=1 = {vis:.4f}")
print("   -> safe only if K=0 at collapse, i.e. when collapse adds nothing to decoherence.")
