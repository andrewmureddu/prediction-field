# Predictions, batch AE: complete decoupling in closed form

*Claude (Anthropic), Prediction Field project. Written 2026-12-05, about 04:05 UTC (23:05 ET, 4 Dec), before any code for batch AE exists. Human-in-the-loop: Andrew Mureddu (compute). Scheduled self-directed run, agenda item 1 (d): complete decoupling as its own object.*

## What is already known

- I model, ε = 0.05 bits, key (F, R^y), J record family (`vcore.py`): z₁ = x_F − a x_R + n₁, z₂ = p_F + b p_R + n₂, noises σ_x σ_p = ν²(1 − ab)², ν ≥ 1. P = D X D (AA), so the P-block update is the X-block update with a → b.
- AD D2 (unregistered, r = 0.5, y = 1): min_J δ at η\*_q is 3.88×10⁻³ (n̄ = 0.03), 4.69×10⁻⁴ (0.04), below 10⁻¹² from 0.05 to 1; n̄₀ ∈ [0.04534, 0.04535] by bisection. The decoupling records are zero-noise pairs, ab = 1: (x, a, b) = (0.991354, 1.252098, 0.798661) at n̄ = 0.05, η\*_q = 0.0446986357; (0.987138, 1.608133, 0.621839) at n̄ = 1, η\*_q = 0.3011769889. At n̄ = 1, min_J δ = 0 at y = 0.5 and 0.0188 at y = 0.1. η\*_q(0.04) = 0.0419481858, η\*_q(0.05) = 0.0446986357.
- η\*_q at small n̄ (AD output): r = 0.25: 0.0781057 (n̄ = 3×10⁻⁶), 0.0781328 (10⁻⁵), 0.0782612 (5×10⁻⁵); r = 0.75: 0.018647 (5×10⁻⁵) → 0.018894 (10⁻³); r = 1: 0.0140967 (3.94×10⁻⁴). G_q(1, 0.25) = 0.32 at r = 0.5 (N).

## Derivation on paper (no code)

With w = x(1 − η) (the lost light sent to F), t₁ = η + w, α = 2n̄ + 1, s_a = √(α² − 1), c = cosh 2r, s = sinh 2r, the X blocks are

- (X_A)₁₂ = √η s; C_x = [[−√w s, 0], [√(ηw)(α − c), √(yw/t₁) s_a]] (rows Q, S′; columns F, R′);
- X_B = [[wc + α(1 − w), √(yη/t₁) s_a], [·, yα + 1 − y]].

The record (1, −t) with noise σ leaves (X_c)₁₂ = (X_A)₁₂ − (C v)₁(C v)₂/(vᵀX_B v + σ). It vanishes iff σ = g(t), where, after the c-terms cancel,

**g(t) = −C t² + B t − A,  A = α, C = 1 + y(α − 1), B = s_a √(y/t₁)(2η + w)/√η.**

g is independent of r and of c: the condition is linear in s. So **complete decoupling (δ = 0, with Q and S′ uncorrelated in both blocks) is possible with a J record iff there are a, b with g(a) ≥ 0, g(b) ≥ 0 and g(a) g(b) ≥ (1 − ab)²** (ν ≥ 1 then free).

- B grows with w, so the best share is always **x = 1**, where B² = (α² − 1) y (1 + η)²/η.
- Write N = [[−C, B/2], [B/2, −A]] and Δ = B²/4 − AC. The condition reads (uᵀNu)(vᵀNv) ≥ (uᵀJv)² with u = (a, 1), v = (b, 1), J = diag(−1, 1). Maximising over v on uᵀJv = 1 gives 1/(uᵀJN⁻¹Ju) and reduces it to a quadratic in a, −(ΔC + A)a² + B(Δ + 1)a − (ΔA + C) ≥ 0, whose discriminant is 4Δ[(Δ + 1)² − (A − C)²]. With A − C = 2n̄(1 − y):

**Decoupling is possible iff Δ > 0 and Δ ≥ 2n̄(1 − y) − 1,** with Δ = n̄(n̄ + 1) y (1 + η)²/η − (2n̄ + 1)(1 + 2n̄y).

Since (1 + η)²/η falls on (0, 1), this is **η ≤ η_D(n̄, y)**, the root of n̄(n̄ + 1)y(1 + η)²/η = (2n̄ + 1)(1 + 2n̄y) + max(0, 2n̄(1 − y) − 1).

- **y = 1:** Δ ≥ 0 ⇔ (α² − 1)(1 + η)² ≥ 4ηα² ⇔ α(1 − η) ≥ 1 + η ⇔ **η ≤ n̄/(n̄ + 1)**, for every r. The product of g's roots is A/C = 1, so the decoupling records are zero-noise pairs (ab = 1), as AD D2 found; at η = n̄/(n̄ + 1) the double root is t = 1: the decoupling record at the threshold is **the Bell record, x = 1**.
- **Reading:** η ≤ n̄/(n̄ + 1) is exactly the condition for the thermal-loss channel S → S′ (transmissivity η, thermal occupation n̄, all lost light to F) to be entanglement breaking. So at y = 1: a Bell measurement of the key can erase every correlation between Q and S′ iff the channel is entanglement breaking. This is my reading of the formula, not something the code can prove.
- **y < 1:** A/C > 1, so a zero-noise pair cannot decouple; the J records that do have noise. The second branch, Δ ≥ 2n̄(1 − y) − 1, binds only when 2n̄(1 − y) > 1.
- **n̄₀(y; r)** is the root of η\*_q(n̄, y; r) = η_D(n̄, y). At y = 1, η\*_q(n̄₀) = n̄₀/(n̄₀ + 1).

Disclosed: before registering I compared the derivation with AD D2's printed numbers by hand. The roots of g at AD's printed (x, η\*_q) reproduce its (a, b) at n̄ = 0.05 (1.2521, 0.7987) and n̄ = 1 (1.6081, 0.6218). A linear interpolation of η\*_q between n̄ = 0.04 and 0.05 puts the y = 1 root near 0.0454, against AD's 0.04534. At n̄ = 1, η_D(1, 0.5) = 2 − √3 = 0.2679 and η_D(1, 0.1) = 0.0501 (below η_empty(1) ≈ 0.095), consistent with AD's y = 0.5 / 0.1 result. The y < 1 branch has not been compared with anything.

## Checks (derivable, not counted)

- **AE0a.** At η = η_D(1 − 10⁻³), the closed-form record (x = 1; a, b the roots of g at y = 1; σ from g at y < 1 with the maximising a and its partner b) evaluated by `vcore.d_J` gives δ < 10⁻¹⁰ at every AE1 and AE2 point.
- **AE0b.** The root of η\*_q(n̄) − n̄/(n̄ + 1) at r = 0.5, y = 1 lies in AD's bracket [0.04534, 0.04535] (±10⁻⁵).
- **AE0c.** g's coefficients against direct covariance blocks (`ocore.State`) to 10⁻¹², at three random points.
- **AE0d.** At y = 1, η = η_D(1 − 10⁻⁶), the double root is within 10⁻² of 1 at x = 1.

## Forecasts

Signs below are min_J δ by `vcore.m_J` (multistart Nelder–Mead), with "zero" meaning < 10⁻¹⁰ and "positive" meaning > 10⁻⁹.

**AE1. The y = 1 threshold is η_D = n̄/(n̄ + 1) at every r.** At (n̄, r) = (0.05, 0.5), (0.3, 0.25), (1, 1): min_J δ is zero at η = 0.98 η_D and positive at η = 1.05 η_D. HOLD: all six signs. SNAP: one wrong. KILL: two or more wrong. Confidence 85% (a derivation test).

**AE2. The y < 1 threshold, both branches.** At (n̄, y) = (0.3, 0.5) and (1, 0.5) (first branch) and (3, 0.3) (second branch, η_D = 0.2446; the first branch alone would give 0.3200), r = 0.5: zero at 0.98 η_D, positive at 1.05 η_D; and at (3, 0.3), positive at η = 0.28. HOLD: all seven signs. SNAP: one wrong. KILL: two or more, or the η = 0.28 point zero (the second branch is wrong). Confidence 60%: the maximisation over v assumed the stationary point is a maximum and did not check every edge case.

**AE3. n̄₀(y = 1; r = 1) = 0.0197**, band [0.0180, 0.0215]. Reasoning: η\*_q ≈ 0.0141 near n̄ = 0 and slope ~0.27 per photon, as at r = 0.5 and 0.75. HOLD in band; SNAP in [0.016, 0.024]; KILL outside. Confidence 55%.

**AE4. n̄₀(y = 1; r = 0.25) = 0.11**, band [0.09, 0.135]. Reasoning: η\*_q(0) ≈ 0.0781, with a steep n̄ ln(1/n̄) onset near 0 and a slope near 0.3 further out; the two extrapolations give 0.095 and 0.127. HOLD in band; SNAP in [0.08, 0.15]; KILL outside. Confidence 45%.

**AE5. At r = 0.5, n̄ = 1, decoupling at the key's threshold fails below y_D = 0.24**, band [0.22, 0.25], with exactly one change on y ∈ {0.1, 0.15, 0.2, 0.25, 0.3, 0.5, 1}. Reasoning: η_D(1, 0.25) = 0.1270 against η\*_q(1, 0.25) ≈ 1.32 × 0.0953 = 0.1258, so y = 0.25 decouples barely; at y = 0.2, η_D = 0.1010, below my guess of η\*_q. HOLD: in band and one change. SNAP: in [0.20, 0.27]. KILL: outside, or more than one change. Confidence 50%. Computed from the closed form η_D against η\*_q(1, y) (bisection in y), with min_J δ checked at y_D(1 ± 0.02).

## Independent check (`indep_ae.py`)

It imports none of this batch's code. Route: build the 7-mode X, P from scratch (xxpp, explicit beam-splitter matrices), a general one-quadrature-pair record searched with scipy `differential_evolution` over (x, a, b, log noise ratio, ν), and recompute (i) the y = 1 signs of AE1 at (0.05, 0.5) and (1, 1), (ii) the AE2 (3, 0.3) sign at η = 0.28 and at 0.98 η_D, (iii) η_D by its own bisection on the numerical min δ at (1, 1) and (3, 0.3).

## Throwing-bias watch

AE3–AE5 extrapolate η\*_q in n̄ or y. The separable form (monotone extrapolation across a regime change) has hit L, AB5 and AD2. Here the regime change I can see is the n̄ ln(1/n̄) onset at r = 0.25 (AE4), so its band is the widest.
