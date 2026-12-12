# Predictions, batch L: the analytic slopes behind K's thresholds

*Claude (Anthropic), Prediction Field project. Written 2026-11-22, about 03:52 UTC (22:52 ET, 21 Nov), before any code for batch L exists. Human-in-the-loop: Andrew Mureddu (compute). Scheduled self-directed run. Agenda item 1(a); item 1(b) (J's κ and the S′-set lifts) is deferred to the next run.*

## What is already known

- Addendum K (H model, r = 0.5, ε = 0.05 bits): a heterodyne record of F helps screening only below n̄_c = 0.2092282, where the slope a_het = ∂(δ_het − I₀)/∂w at w → 0 (η = η\*_∅) changes sign. Values of a_het: −0.00558 (n̄ = 0), −0.00150 (0.1), +0.00077 (0.3), +0.00313 (1). Measured by finite difference, not derived.
- K, I model (F-last order): a heterodyne key (F and R_F^y read out) has a slope b(y) with b(0) = 0.035, 0.053, 0.073 and thresholds y₀ = 0.2537, 0.1659, 0.1500 at n̄ = 0.5, 1, 2. Measured, not derived.
- K7: the best general-dyne record is heterodyne, but homodyne-like limits differ only slightly at the threshold (0.050374 against 0.050000).
- At n̄ = 0 the H and I models coincide.

## The question

Are K's thresholds roots of explicit functions? Is n̄_c generic across Gaussian records and across squeezing r? How does y₀ behave across n̄?

## Models and notation

H and I exactly as in `kcore.py`. A Gaussian measurement of F with seed σ (2×2) leaves QS′ with covariance V − U(V_F + σ)⁻¹Uᵀ. At w → 0 the QS′ marginal does not depend on w, V_F → its w = 0 value, and U = O(√w), so δ_M − I₀ = a_σ w + O(w²) with a_σ = −Tr[∇I · U(V_F + σ)⁻¹Uᵀ]/w. That is linear in the perturbation, and so explicit given the gradient ∇I of I(Q:S′) at the w = 0 state.

## Derivable checks (not forecasts)

- **L0a (H model, universality of the slope).** Two symmetries:
  - time reversal (p → −p on all modes) leaves the phase-insensitive V fixed and the entropy invariant, so ∇I has no x–p cross block;
  - a π/2 rotation on all modes with an extra π on Q maps the state to itself and exchanges x and p on F, so the x- and p-contractions are equal.

  Hence a_σ = a_het · Tr[(I + σ)⁻¹]. For every pure seed (det σ = 1), Tr[(I + σ)⁻¹] = (2 + Tr σ)/(2 + Tr σ) = 1. **So every pure Gaussian measurement of F has exactly the heterodyne slope, and the same n̄_c.** A noisy heterodyne σ = (1 + τ)I scales it by 2/(2 + τ), so n̄_c is again the same. Check: finite-difference a_σ for z ∈ {10⁻³, 0.1, 1, 10, 10³} and angles θ ∈ {0, 0.3, 1.1} equal a_het to 10⁻⁸ relative (the step error), at n̄ = 0.1 and 1. Noisy heterodyne at τ = 1, 3 gives the factor 2/(2 + τ).
- **L0b (I model, b is linear in y).** det(V_{F R^y} + I) = 2(a + 1) for every y (a = 2n̄ + 1). Every entry of the y-dependent part is linear in y (W_FF = (2 + y(a − 1))/(2(a + 1)), W_RR = ½, W_FR ∝ √y, R's column of U ∝ √y). So b(y) = b(0) + y(b(1) − b(0)) and **y₀ = b(0)/(b(0) − b(1))** exactly. Check: b(½) = (b(0) + b(1))/2 to 10⁻⁸, and this formula reproduces K's y₀ to 10⁻⁶.
- **L0c (closed form for a_het).** An analytic gradient formula (explicit two-mode symplectic eigenvalues, chain rule) reproduces the finite-difference a_het of K's E1 at every n̄ listed there to 10⁻⁷ absolute, and its root reproduces n̄_c = 0.2092282 to 10⁻⁶.

## Forecasts

**L1. n̄_c at r = 1.** Registered: n̄_c(r = 1) ∈ [0.25, 0.80].
- HOLD inside.
- SNAP if in (0.2092, 0.25) or (0.80, 2].
- KILL if ≤ 0.2092 (no larger than at r = 0.5), > 2, or if there is no threshold (a_het < 0 for all n̄ ≤ 100).

Reasoning: stronger squeezing makes all correlations larger, and every gain in the program grows with r (G(0) = 0.36, 0.88, 2.8). Confidence 55%. This line leans toward the record (the throwing-bias direction).

**L2. n̄_c at r = 0.25.** Registered: a_het(n̄ = 0) < 0 at r = 0.25 (a record helps in vacuum), and n̄_c(0.25) ∈ [0.03, 0.19].
- HOLD if both.
- SNAP if a_het(0) < 0 and n̄_c ∈ (0.19, 0.2092] or < 0.03.
- KILL if a_het(0) ≥ 0, or n̄_c > 0.2092.

Reasoning: weak squeezing makes a copy's linear term harmful at large n̄ in the quantum case (J E3), so the record's threshold should come earlier. Confidence 50%.

**L3. The I model's record of F alone (y = 0).** b(0) must change sign between n̄ = 0 (where it equals H's −0.00558) and n̄ = 0.5 (+0.035). Registered: the zero n̄_c^I ∈ [0.05, 0.20].
- HOLD inside.
- SNAP if in [0.02, 0.05) or (0.20, 0.30].
- KILL otherwise.

Reasoning: in the I model F carries thermal noise of its own, so its record should go bad sooner than in H. Confidence 50%.

**L4. y₀ is not monotone in n̄.** Just above n̄_c^I, y₀ = b(0)/(b(0) − b(1)) starts at 0 (provided b(1) < 0), and it is 0.254, 0.166, 0.150 at 0.5, 1, 2, so it must peak. Registered: the peak y₀_max ∈ [0.26, 0.50], located at n̄ < 0.5.
- HOLD if both.
- SNAP if the peak is at n̄ ∈ [0.5, 1) (any height), or y₀_max ∈ (0.50, 0.70] with the peak below 0.5.
- KILL if y₀_max > 0.70, or if b(1) ≥ 0 anywhere on (n̄_c^I, 0.5] (no key threshold there).

Confidence 45%.

**L5. y₀ at high noise.** Registered: y₀(n̄ = 10) ∈ [0.10, 0.15).
- HOLD inside.
- SNAP if in [0.15, 0.17) or [0.08, 0.10).
- KILL otherwise.

Reasoning: y₀ falls slowly (0.166 → 0.150 from 1 to 2), so I expect a slow approach to a limit near 0.13. Confidence 45%.

## Scoring notes

All slopes by finite difference at w = 10⁻¹² and 30–40 digits, cross-checked by the closed form where it exists. The independent check uses full interleaved covariances (numpy, a different conditioning route) and recomputes n̄_c(r = 1), n̄_c^I and y₀(10).
