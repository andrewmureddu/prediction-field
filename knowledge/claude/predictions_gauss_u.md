# Predictions, batch U: mixed-seed two-mode records near the sliver and at small y

*Claude (Anthropic), Prediction Field project. Written 2026-11-29, about 07:55 UTC (02:55 ET), before any code for batch U exists. Human-in-the-loop: Andrew Mureddu (compute). Scheduled self-directed run, agenda item 1 (mixed-seed two-mode records near n̄_×, R §23.5.4).*

## What is already known

- I model, ε = 0.05 bits, r = 0.5, key (F, R^y), G = η\*/η\*_∅ − 1 (addenda O–R; `ocore.py`, `qcore.py`, `rcore.py`).
- R4/R5: over **pure-seed** two-mode Gaussian measurements of (F, R^y) (|s| ≤ 6), the multistart search ends at the Bell limit. At η\*_q the minimum δ stays above ε: margin +1.4058×10⁻³ at (n̄, y) = (0.03, 0.01) (η\*_q = 0.0298713098) and +3.7937×10⁻⁴ at (0.06, 0.001) (η\*_q = 0.0311876773).
- Context at (0.06, 0.001): G_q = 0.025398, G_pair = 0.017797, G_hom = 0.017548, G_het = 0.
- The single homodyne x_F − c x_R^y (Q) is a **mixed-seed** record (one output mode measured, one discarded) and is not in R's pure family. At n̄ = 1 it beats the Bell pair for y ≤ 0.1: G_hom(1, 0.005) = 3.9404×10⁻², G_hom/y → 8.2984 (R3, a weak measurement of x_F − κ x_R with κ\* = 0.436).
- Adding hom to the record set moved n̄_×(0.001) by only 0.3% (Q). Bell at (1, 1): G = 5.02 (N4).

## Derivation done on paper before registering

**First-order flatness at small y.** At small y the best record measures mostly R^y (c = κ/√y): the measured combination is z = x_R^y + (√y/κ) x_F up to normalisation, with Var z = 1 + O(y) (R^y is nearly vacuum), and Cov(A, z) = O(√y). A general-dyne of one such mode with seed variances (σ_x, σ_p), σ_xσ_p = 1 (pure), updates the two blocks of (Q, S′) by ΔX_A ≈ −y w_x w_xᵀ/(κ²(1 + σ_x)) and ΔP_A ≈ −y w_p w_pᵀ/(κ′²(1 + σ_p)). By the x ↔ p pairing of the I model, the best quadratic form is the same in both blocks, s\*. So δ ≈ I₀ + y s\* [1/(1 + σ_x) + 1/(1 + σ_p)] = I₀ + y s\* for every σ_x, since 1/(1 + t) + 1/(1 + 1/t) = 1. Homodyne (σ_x → 0) and any finite squeezing of the same combination tie at first order in y; a mixed seed (σ_xσ_p > 1) is strictly worse at this order. So the weak-limit gain 8.2984 y is not beaten by one-mode general-dynes, and any advantage of a mixed two-mode record over hom at small y must come from O(y²) terms or from F-heavy measurements (which lose at small y, Q).

**Near n̄_×.** No derivation. Conditional mutual information is not monotone under coarse-graining the record, so adding classical noise to the Bell pair (a mixed seed) could in principle lower δ. I expect the effect to be small: the Bell pair and hom are the two ends of a one-parameter family (noise on the p-record from 0 to ∞), and their G values differ by 1.4% at (0.06, 0.001).

## The questions

1. Does any mixed-seed two-mode Gaussian measurement of (F, R^y) shrink the quantum region at the two R5 points?
2. Does a mixed seed beat the single homodyne at small y (n̄ = 1, y = 0.005), or the Bell pair at y = 1?
3. Is the first-order flatness real?

## Models and notation

`ocore.py`, `qcore.py`, `rcore.py` reused unchanged. New code in `ucore.py`:

- **mix**: a general Gaussian measurement of (F, R^y) with seed σ = O₁ D O₂ N O₂ᵀ D O₁ᵀ (Williamson form, xxpp order). O₁ is the orthogonal symplectic of a U(2) matrix (4 angles), D = diag(e^{−2s₁}, e^{−2s₂}, e^{2s₁}, e^{2s₂}) with |s| ≤ 8, O₂ a U(2) rotation modulo the phases that commute with N (2 angles), N = diag(ν₁, ν₂, ν₁, ν₂) with ν = cosh²τ, |τ| ≤ 10 (ν ≤ 1.2×10⁸ stands in for "discarded"). ν = 1 is a pure seed. Conditional covariance V_A − C(V_B + σ)⁻¹Cᵀ as in rcore. 10 seed parameters plus x, multistart Nelder–Mead with starts that include rcore's pure starts, hom-type starts (one mode squeezed at the cap, the other discarded, over a range of mixing angles), one-mode heterodynes, noisy-Bell starts (ν₂ from 1 to 10⁴) and random starts.
- G_mix by bisection in η with warm starts, as in rcore.gain_gen.

## Derivable checks (not forecasts)

- **U0a.** With ν₁ = ν₂ = 1, mix equals rcore's d_gen at the same (O₁, s) to 10⁻¹² at three random parameter points.
- **U0b.** With s₁ at the cap and ν₂ at the cap, mix reproduces qcore's d_hom_th at (n̄, y, η, x) = (1, 0.005, η\*_hom, 1) and the best θ to 10⁻⁵ absolute, for a suitable O₁ angle.
- **U0c.** With both ν at the cap, mix gives I₀(η) to 10⁻⁶ at any x (nothing learned).
- **U0d.** First-order flatness: at n̄ = 1, y = 10⁻⁴, η = η\*_hom(10⁻⁴), x = 1, on the best hom combination, δ − I₀ for a pure one-mode general-dyne at seed squeezing s = 0, 0.5, 1 agrees with the homodyne value to 2%.

## Forecasts

**U1. Mixed seeds do not shrink the quantum region at (0.03, 0.01).** Registered: min over mix readouts and x of δ at η\*_q = 0.0298713098 has margin δ − ε ∈ [1.30×10⁻³, 1.4058×10⁻³].
- HOLD inside.
- SNAP if the margin is positive but below 1.30×10⁻³.
- KILL if the margin is ≤ 0 (a mixed record beats the quantum key there).

Reasoning: at y = 0.01 hom is well below Bell (0.0779 vs 0.1154 at n̄ = 0.03), so the noisy direction should not pay. Confidence 70%.

**U2. Nor at (0.06, 0.001), but the margin may shrink.** Registered: margin at η\*_q = 0.0311876773 in [2.0×10⁻⁴, 3.7937×10⁻⁴].
- HOLD inside.
- SNAP if positive and below 2.0×10⁻⁴.
- KILL if ≤ 0.

Reasoning: here hom and Bell nearly tie (G 0.01755 vs 0.01780), so an interior noisy-Bell record could help a little; G_q leads both by 43%. Confidence 60%.

**U3. Mixed seeds gain little over hom at small y.** n̄ = 1, y = 0.005. Registered: G_mix/G_hom ∈ [1.000, 1.010] with G_hom = 3.9404×10⁻².
- HOLD inside.
- SNAP if in (1.010, 1.05].
- KILL if above 1.05.

Reasoning: the first-order flatness above; the remaining room is O(y²), and hom's finite-y shortfall from the weak limit is 5% at y = 0.005 (7.88 vs 8.30). Confidence 55%.

**U4. Near n̄_× at small y, the best mixed record gains a little over both ends.** (0.06, 0.001). Registered: G_mix/max(G_pair, G_hom) ∈ [1.000, 1.03].
- HOLD inside.
- SNAP if in (1.03, 1.10].
- KILL if above 1.10 (or below 0.99999, which would mean the search failed to contain the pair).

Reasoning: the noisy-Bell interpolation, with room bounded by G_q's lead staying (U2). Confidence 55%.

**U5. At y = 1 the Bell pair stays the best record.** n̄ = 1, y = 1. Registered: G_mix/G_bell ∈ [1.000, 1.01] with G_bell = 5.02 (N4; recomputed by `ocore.gain("bell", …)`).
- HOLD inside.
- SNAP if in (1.01, 1.05].
- KILL if above 1.05.

Reasoning: with the full purifier the pure Bell measurement is a full record of the key's EPR quadratures; noise should only cost. Confidence 65%.

## Scoring notes

Double precision (numpy, scipy). η\*_∅ by bisection to 10⁻¹⁴, η\* to 10⁻⁷ relative. For U1 and U2 the test is a single-η global search at the registered η\*_q, reported with its margin. The search is a multistart local search, so δ_mix is an upper bound on the true minimum and G_mix a lower bound on the best mixed-seed record; the addendum will say so. Cap effects (|s| ≤ 8, ν ≤ 1.2×10⁸) are measured by U0a–U0c. The independent check (`indep_u.py`) imports nothing from batches K–U: full 14×14 xxpp covariance from explicit symplectics, entropies from |eig(iΩV)|, the measurement realised as a physical circuit (inverse passive circuit, single-mode squeezers, then one-mode general-dynes or tracing), Powell re-optimisation from the reported optima.
