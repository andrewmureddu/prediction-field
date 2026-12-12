# Registered predictions, addendum B: a photon-loss (beam-splitter) environment

Written 2026-10-11 after the QND results in gaussian-records-pfqm.md, before any code for the loss model existed.
Same conventions and machinery as predictions_gauss.md (sha256 c1ea184f...). r = 0.5 unless stated; ε = 0.05 bits.

## Model
S meets E1…EN in sequence through beam splitters of transmissivity τ_j (x and p mixed identically, no pointer basis).
S keeps η = Πτ_j of its light. Fragment F's share of the lost light is w_F = Σ_{j∈F}(1−τ_j)Π_{i<j}τ_i.
Environment modes in vacuum (pure) or thermal n̄ (mixed).
Coherent information I(A⟩B) = S(B) − S(AB).

## Checks
B0. Collective reduction: for vacuum (or equal-n̄ thermal) inputs, every quantity depends only on (η, w_F, w_F̄).
    A 3-mode model (S′, F, F̄ built from two beam splitters) matches the full sequential N = 6 calculation with
    random τ_j for all 62 fragments within 1e-10 bits.

## Lines
**B1. No screening while entanglement is distillable (theorem check).** δ(F) is I(Q:S|F) for one extension of ρ_QS,
so δ(F) ≥ 2E_sq ≥ 2E_D ≥ 2·max(I(Q⟩S), I(S⟩Q), 0) [Christandl–Winter 2004; Devetak–Winter 2005].
Checked on every fragment of: QND (pure and thermal) and loss (pure and thermal), N = 6, random couplings,
r ∈ {0.25, 0.5, 1}. KILL (code or reasoning error): any violation above 1e-10.
Reported: how tight the bound is (smallest gap δ − 2·max(...)).

**B2. Loss cannot screen while S keeps half its light.** m(η) = min over all splits of the lost light of δ(F).
m(η) > 0.05 for every η ≥ 0.5 (grid of 41 values). KILL: m(η) ≤ 0.05 at some η ≥ 0.5.

**B3. Loss screening is record-free.** η*_any = largest η at which some split gives δ ≤ ε;
η*_∅ = largest η at which I(Q:S′) ≤ ε (the empty fragment, i.e. S simply drained). Predicted 1 ≤ η*_any/η*_∅ ≤ 1.25:
in a loss environment, holding a fragment buys almost nothing over S being emptied (v7 §6.2's replacement-channel case).
Contrast reported, not scored: in the QND model at its window (G5), I(Q:S) with E traced stays far above ε.
SNAP: ratio > 1.25 (holding fragments genuinely helps).

**B4. Readout under loss (G1/G3 revisited).** N = 1, ε_L = 1 − η.
(a) Phase covariance: Δ for a rotated-quadrature readout is independent of the angle (within 1e-10) at every loss.
(b) Weak loss: Δ_hom > 0 and Δ_het > 0 at ε_L = 1e-3 and 1e-4, and Δ_hom/(ε_L log2(1/ε_L)) within 15% of sinh²r
    (= 0.2715), closer at 1e-4. (Reasoning: S(ρQS) = S(E), and E is thermal with t = ε_L sinh²r.)
(c) No readout among {rotated quadrature, heterodyne} attains Δ = S(ρQS) at ε_L ∈ {0.01, 0.1, 0.5}: E is correlated
    with Q, so χ_Q > 0. KILL (c): any of them within 1e-9 of S(ρQS).
