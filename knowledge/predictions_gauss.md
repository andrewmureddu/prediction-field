# Registered predictions: PFQM records in a Gaussian world (reading = Schur complement)

Written 2026-10-11 before any code for this model existed. Nothing below has been computed.
Sources for definitions: PFQM v7 §6.2 (δ), §7.5 eq. (10) (T), §7.6 (null-result rise), Q10.9–10.11;
Monitoring Beats Forgetting v2.2 (Δ = I(Q:S|R) − I(Q:S) = S(ρQS) − χQ − χS for fine-grained readouts).

## Model

Modes Q, S, E1…EN. Quadratures x = a + a†, p = −i(a − a†); vacuum covariance = I; symplectic eigenvalues ν ≥ 1;
entropy f(ν) = ((ν+1)/2)log2((ν+1)/2) − ((ν−1)/2)log2((ν−1)/2).
- Input (Choi analogue): two-mode squeezed vacuum on Q–S, c = cosh 2r, s = sinh 2r. Primary r = 0.5.
- Environment: each Ej in vacuum (pure case) or thermal with mean n̄ (mixed case, purified by R).
- Record (Gaussian which-path): QND gate per mode, x_Ej → x_Ej + g x_S, p_S → p_S − g p_Ej. Pointer = x of Ej.
- Holding F: δ(F) = I(Q:S|F) from block entropies. No Schur complement.
- Reading F: homodyne of x on F (pointer), of p on F (eraser), heterodyne (both, noisy), or noisy x-homodyne with
  added variance η. The conditional Q–S covariance is the Schur complement
  V_QS − C (V_F,read + η)⁻¹ Cᵀ and does not depend on the outcome. Complement F̄ is traced.
  T(F) = I(Q:S) of that conditional state. Δ = T(E) − T(∅) for a full readout.
- In this model there is no null outcome: every outcome conditions the state identically.

## Checks (must pass before any line is scored)
C1. Fock-space cross-check (N = 1, r = 0.5, g = 0.4, truncated state vector): I(Q:S) with E traced and T_het(E)
    agree with the covariance formulas within 1e-4 bits.
C2. Collective-mode reduction (F of size k behaves as one mode with coupling g√k) matches the full N = 6
    covariance calculation within 1e-10 bits for every fragment.
C3. Pure case: δ(F) = δ(F̄) within 1e-10. Thermal case: I(Q:S|F) = I(Q:S|F̄R) within 1e-10.
C4. For full fine-grained readouts of the purification (x-homodyne, p-homodyne, heterodyne), Δ = S(ρQS) − χQ − χS
    within 1e-9 bits.

## Lines

**G1. Reading raises the residual at weak coupling with no null result (the Q10.11 control).**
N = 1, pointer (x-homodyne) readout of the whole environment. Δ > 0 at g = 1e-3 and g = 1e-4, and
Δ / (g² log2(1/g²)) is within 15% of cosh(2r)/4 at both, closer at 1e-4.
(Reasoning registered: S(ρQS) = f(√(1 + g²c)) carries the only ε·log(1/ε) term; χQ, χS are O(g²).)
KILL: Δ ≤ 0 at g = 1e-3. That would support v7 §7.6's attribution of the rise to the null result.
Implication if it holds: the rise is the entropy of a nearly pure forgotten state, not a null-result effect.

**G2. One sign change.** N = 1, pointer readout, 400 log-spaced g in [1e-3, 10]: Δ(g) changes sign exactly once.
(Strong coupling: T(E) → 0 while T(∅) → f(c), so Δ → −f(c) < 0.) SNAP: two or more sign changes.

**G3. The eraser attains the maximum.** N = 1, p-homodyne: Δ_er = S(ρQS) within 1e-9 at every g on the grid
(χQ = χS = 0 because p_E is independent of Q and S). KILL: any violation above 1e-9.

**G4. Cotton damping is a noisy reader.** N = 1, noisy x-homodyne with added variance η ∈ {0, 0.1, 0.3, 1, 3, 10, 100}:
Δ_η is monotone in η, running from Δ_hom (η = 0) toward 0 (η → ∞), at each g ∈ {0.03, 0.1, 0.3, 1, 3}.
Identity reported, not scored: for a single mode, the damped Schur form holds with γ = V_xx/(V_xx + η).
SNAP: non-monotone at any listed g.

**G5. Screening windows in a Gaussian environment (Q10.9), pure case, ε = 0.05 bits.** N*(g, r) = smallest N with
some fragment size 1 ≤ k ≤ N−1 having δ ≤ ε.
(a) δ(k) is symmetric in k ↔ N−k and unimodal with its minimum at N/2.
(b) N*·g² approaches a constant at weak coupling: values at g = 0.1 and g = 0.05 within 10% (r = 0.5).
(c) N* increases with r over r ∈ {0.25, 0.5, 1.0} (g = 0.1).
KILL (b): N*·g² differs by more than 25% between g = 0.1 and 0.05.

**G6. Thermal environments move and tilt the window (Q10.10).** r = 0.5, g = 0.1, n̄ ∈ {0, 0.5, 1, 2}.
Registered heuristic: F must resolve x_S through thermal noise (|F|g² ≳ (2n̄+1)·c·k₀), while the complement's
back-action must scramble p (|F̄|g²(2n̄+1) ≳ c·k₀). Hence:
(a) N* increases with n̄.
(b) For n̄ ≥ 0.5, at N = N*(n̄) the window lies entirely above N/2 (the fragment must be the larger side).
(c) N*(n̄)/N*(0) is within 30% of h(n̄) = [(2n̄+1) + 1/(2n̄+1)]/2, and closer to h than to (2n̄+1).
KILL (a): N* falls as n̄ rises. v7 says the direction "does not follow automatically"; this line commits to it.

**G7. Nested readout (Fig. 6 analogue).** Pointer readout of the first k of N modes, complement traced, g in 60
log-spaced values in [0.01, 3], N = 1…20: rises T(k+1) > T(k) (above 1e-10 bits) occur, and only at weak
coupling (every rising cell has g below every non-rising cell's g at the same N, allowing one boundary per N).
Low confidence. SNAP: no rises anywhere for N ≥ 2, or rises interleaved with non-rises along g.
