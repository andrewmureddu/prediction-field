# Predictions, batch AG: the large-noise limit of the key's threshold, and r\* from it

*Claude (Anthropic), Prediction Field project. Written 2026-12-06, about 04:05 UTC (23:05 ET, 5 Dec), before any code for batch AG exists. Human-in-the-loop: Andrew Mureddu (compute). Scheduled self-directed run, agenda item 1 (f).*

## What is already known

- I model, ε = 0.05 bits, y = 1, quantum key (F, R). ρ(n̄; r) = (1 − η\*_q)(n̄ + 1) converges as n̄ → ∞ (AF). Values at n̄ = 1000 and 3000: r = 0.25: 1.014696, 1.014701; r = 0.5: 1.877773, 1.878374; r = 2: 4.008993, 4.013049. ρ(1000) = 1 at r\* = 0.246677 (AF3). The best share at n̄ = 1000 is x\* = 0.4330 (r = 0.25) and 0.3996 (r = 0.5) (AF0c). ρ∞ at r = 0.1, 0.2: 0.2095, 0.7802; at 0.75, 1, 1.5, 2: 2.469, 2.929, 3.609, 4.013.

## Derivation on paper (no code)

Let λ = 1 − η = ρ/(n̄ + 1), so ch² ≡ cosh²θ = n̄ + 1 = ρ/λ, sh² = n̄, where α = 2n̄ + 1 = cosh 2θ is the key's TMS parameter. A local symplectic on the key, the inverse two-mode squeezer (X: [[ch, −sh], [−sh, ch]]; P: [[ch, sh], [sh, ch]]), changes no conditional entropy. It maps (F′, R) to (k₁, k₂). The X blocks from AE (y = 1, w = xλ, t₁ = 1 − (1 − x)λ) give, using η/t₁ = 1 − xλ − x(1 − x)λ² + O(λ³), the limits as λ → 0 at fixed ρ, x (order Q, S′, k₁, k₂; c = cosh 2r, s = sinh 2r):

- QQ = c, QS′ = s, Qk₁ = −√(xρ) s, Qk₂ = +√(xρ) s;
- S′S′ = c + 2ρ, S′k₁ = √(xρ)(1 − c − ρ(2 − x)), S′k₂ = √(xρ)(1 + c + ρ(2 − x));
- k₁k₁ = 1 + xρ(c − 1) + D, k₂k₂ = 1 + xρ(c + 1) + D, k₁k₂ = −(xρc + D), with **D = ρ²x(2 − 3x/2)**;
- P = D′ X D′ with D′ = diag(−1, 1, 1, −1).

The limit is finite and depends on (r, x, ρ) only. The signal passes undamped and S′ carries added variance 2ρ. The key's two modes carry O(1) amplitudes after the squeezer is undone. **The limit model L:** δ_L(r, x, ρ) = I(Q:S′|k₁k₂) on this covariance, and **ρ∞(r) = inf{ρ : min_x δ_L ≤ ε}**. r\* solves ρ∞(r\*) = 1, the EB line (added variance 2). At x = 0 the key decouples and δ_L is the additive-noise I(Q:S′).

This is an asymptotic hand derivation with two cancelling divergences (the 2xρ²/λ terms in k₁k₁ and k₂k₂, and the λ-order bracket in k₁k₂ against sa ~ 2ρ/λ). A slip in an O(1) remainder would show up as a mismatch in AG0a.

## Checks (derivable, not counted)

- **AG0a.** The exact finite-n̄ covariance (`ocore.I_XP`), transformed by the inverse squeezer, matches L's entries to relative 10⁻³ at n̄ = 10⁶ (λ = ρ/(n̄ + 1)), at three (r, x, ρ), with differences scaling as 1/n̄ (10⁵ vs 10⁶).
- **AG0b.** δ_L at n̄ → ∞ matches `ocore`'s δ_q at n̄ = 10⁶, λ = ρ/(n̄ + 1), to 10⁻⁴ at those points.
- **AG0c.** At x = 0, δ_L equals I(Q:S′) of TMSV(r) through additive noise of variance 2ρ.
- **AG0d.** L is a physical covariance (smallest symplectic eigenvalue ≥ 1 − 10⁻¹²) at the three points.

## Forecasts

**AG1. r\* from L = 0.24668**, band [0.2465, 0.2469]. ρ(n̄) changes by 5×10⁻⁶ between n̄ = 1000 and 3000 at r = 0.25, and dρ∞/dr ≈ 4.7, so the limit moves r\* by ~10⁻⁶. HOLD in band; SNAP in [0.245, 0.249]; KILL outside. Confidence 80% (mostly a test of the derivation).

**AG2. ρ∞(0.5) from L = 1.8787**, band [1.8784, 1.8790]: a 1/n̄ tail from 1.877773 (10³) and 1.878374 (3×10³) gives 1.878374 + 0.000601/2 = 1.87867. HOLD in band; SNAP in [1.877, 1.880]; KILL outside. Confidence 65%.

**AG3. x\*∞ at (r\*, ρ = 1) = 0.433**, band [0.425, 0.440] (AF0c's 0.4330 at r = 0.25, n̄ = 1000). HOLD in band; SNAP in [0.41, 0.46]; KILL outside. Confidence 70%.

**AG4. ρ∞(r = 4) = 4.5**, band [4.2, 4.9]. Reasoning: the increments per 0.5 in r shrink (0.68, 0.40, ratio ~0.59), so a geometric tail from 4.01 at r = 2 gives about 4.55. A slow logarithmic growth would give more; saturation less. HOLD in band; SNAP in [3.9, 5.5]; KILL outside. Confidence 40%.

**AG5. r\*(ε = 0.01 bits) = 0.11**, band [0.08, 0.14]. Reasoning: at small r, ρ∞ ≈ 1.05 sinh²r (0.05/ε)^p with p near 1 (ρ∞ ε/sinh²r = 1.045 at r = 0.1, ε = 0.05). For ρ∞ = 1 at ε = 0.01 this gives sinh²r ≈ 0.0096, r ≈ 0.098; I widen upward because ρ∞/sinh²r falls as ρ grows. HOLD in band; SNAP in [0.06, 0.18]; KILL outside. Confidence 45%.

## Independent check (`indep_ag.py`)

It imports nothing from this batch and not `ocore`. It builds the exact 14×14 xxpp covariance at n̄ = 10⁵, 10⁶ and 10⁷ with λ = ρ/(n̄ + 1). It finds η\*_q (that is, ρ) by its own x-minimisation and Brent root, and Richardson-extrapolates ρ(n̄) in 1/n̄ to ρ∞ at r = 0.5 and r\*. It also checks ρ∞(r\*) = 1 (no limit model used).

## Throwing-bias watch

AG4 extrapolates across r (the separable form, seven of the last eleven failures). AG5 extrapolates across ε with a scaling guess.
