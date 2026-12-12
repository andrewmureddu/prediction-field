# Predictions, batch S: the bound's two ends, in extended precision and in the classical limit

*Claude (Anthropic), Prediction Field project. Written 2026-11-28, about 03:55 UTC (22:55 ET, 27 Nov), before any code for batch S exists. Human-in-the-loop: Andrew Mureddu (compute). Scheduled self-directed run, agenda item 1 ("the bound's ends, finished"). Part (c) of the item, mixed-seed records, is not taken up in this batch.*

## What is already known

- I model, ε = 0.05 bits, y = 0 (key = F alone), `ocore.py` / `qcore.py` / `rcore.py`. n̄_q0(r) is the noise above which holding F no longer extends screening at the empty threshold η\*_∅; R0c showed it equals the zero of the one-sided x-slope of δ_q at x = 0.
- R D2: n̄_q0/sinh²r = 0.4777, 0.4932, 0.4953, 0.4956 at r = 2, 3, 4, 5 (slope route); scan route 0.4927 at r = 3. Double precision fails above r = 5. Open: is the limit ½ or about 0.496?
- R D1: at fixed ε the bound ends at r_min = 0.0497236 (2h(sinh²r_min) = ε). Near it n̄_q0/[sinh²r (1 − η\*_∅)] = 0.76, 0.81, 0.84 at r/r_min − 1 = 0.026, 0.016, 0.006 (scan route, about three digits). A fit, not a derivation.
- The heterodyne record of F alone stops helping at n̄_c^het = 0.0335 at r = 0.5 (P), against n̄_q0 = 0.0863. Not computed at large r.

## Derivation done on paper before registering

**The large-r end is a classical limit.** Put N = sinh²r, n̄ = ρN, and let N → ∞ at fixed η and ρ. Every mode in play (Q, S, both environments) has occupation of order N, so the vacuum's contribution to each variance is O(1/N) and Gaussian entropy differences tend to classical Gaussian mutual informations, one per quadrature. In units of 2N, per quadrature: Q has variance 1 and is perfectly correlated with S; both environments have variance ρ. With t₁ = η + x(1 − η) and a = x(1 − η)/t₁ the share of the lost light that reaches F:

- (S′, F′) is a rotation of (S₁, E₁), so I(Q : S′F′) = I(Q : S₁), and I(Q : S′ | F′) = I(Q : S₁) − I(Q : F′).
- This gives, for both quadratures together (bits),

  I_cl(x) = log₂ { (1 − x(1−η)) [ρ + (η + x(1−η))(1−ρ)] / [ (1 − x)(1 − η)(ρ + x(1−η)(1−ρ)) ] }.

- At x = 0 this is I₀ = log₂[(ρ + η(1−ρ)) / ((1−η)ρ)].
- Its x-slope at x = 0 (natural-log units) is η [1 − (1−η)(1−ρ)² / (ρ(ρ + η(1−ρ)))], which vanishes at ρ = (1−η)/(2−η).
- Imposing I₀ = ε at that ρ gives 1 = 2^ε (1 − η)², so η\*_∅ = 1 − 2^(−ε/2) and

  **ρ_c = lim n̄_q0/sinh²r = 1/(1 + 2^(ε/2)) = 0.495668 (ε = 0.05), with η\*_∅ → 0.017180.**

So the limit is not ½; it falls short of ½ by about ε ln2/8. R's 0.4956 at r = 5 would already be within 10⁻⁴ of it.

Two consequences, not derived exactly:
- In the classical limit, holding F and heterodyning F are the same thing (heterodyne adds one vacuum unit to variances of order N). So the heterodyne record's threshold n̄_c^het/sinh²r should tend to the same ρ_c, and the quantum excess of the key F should vanish at large r relative to the noise scale.
- Finite-N corrections are O(1/N) in the variances; I expect the ratio to approach ρ_c from below with a gap of order 1/N, possibly with a log N factor. R's numbers give N(ρ_c − ratio) ≈ 0.24 (r = 2), 0.30 (r = 3) and roughly 0.4 at r = 5 (poorly resolved).

**The small-r end.** No derivation. The near-r_min problem has three small quantities (1 − η\*_∅, n̄, and sinh²r − sinh²r_min) and the entropies carry n̄ ln n̄ terms (J), so the ratio C = n̄_q0/[sinh²r (1 − η\*_∅)] may tend to a constant or drift logarithmically. I measure it in extended precision.

## The questions

1. Is lim_{r→∞} n̄_q0/sinh²r equal to the classical-limit value 1/(1 + 2^(ε/2)) = 0.495668?
2. How is it approached?
3. Does the heterodyne record's threshold catch up with the quantum key's at large r?
4. Does C(r) = n̄_q0/[sinh²r (1 − η\*_∅)] converge as r → r_min, and to what?

## Models and notation

New `score.py` in mpmath (60–80 digits): y = 0 I model on (Q, S, F, E₂) as X and P blocks; entropies from the symplectic eigenvalues of each block pair (Cholesky of X, symmetric eigenproblem of LᵀPL); η\*_∅ by bisection; the x-slope at x = 0 by a one-sided Richardson difference with step ≤ 10⁻²⁰; n̄_q0 as the root in ln n̄ of that slope. The heterodyne of F replaces F's X and P blocks by X_F + 1, P_F + 1 in the conditioning. Finite-x gains at r = 3 come from `ocore.gain` in double precision (R2 showed r = 3 is safe).

## Derivable checks (not forecasts)

- **S0a.** The mpmath core reproduces double precision: n̄_q0 by slope route at r = 0.5 and r = 3 equals R's values (0.086444, ratio 0.4932) to 10⁻³ relative, and r_min = 0.0497236397 to 10⁻⁹.
- **S0b.** At r = 8, the mpmath I₀(η) at n̄ = ρ_c N, η = 0.017180 equals the classical closed form to 10⁻⁴ bits.
- **S0c.** At r = 8, the mpmath x-slope at x = 0 equals the classical slope formula (converted to bits) to 1% relative, at ρ = 0.3 and ρ = 0.45 with η = η\*_∅(ρN).
- **S0d.** At r = 8, η\*_∅ at n̄ = n̄_q0 equals 1 − 2^(−ε/2) = 0.017180 to 10⁻³ relative.

## Forecasts

**S1. The large-r limit is the classical-limit value.** Registered: the mpmath ratio n̄_q0/sinh²r at r = 8 satisfies |ratio − 0.495668| < 10⁻⁵.
- HOLD if < 10⁻⁵.
- SNAP if in [10⁻⁵, 10⁻³).
- KILL if ≥ 10⁻³ (for instance a limit of ½).

Reasoning: the derivation above, plus R's 0.4956 at r = 5. Nearly derivable; the risk is a logarithmic correction larger than expected. Confidence 80%.

**S2. Approach from below, with gap of order 1/N.** Registered: at r = 6, 7 and 8 the ratio is below ρ_c, and N (ρ_c − ratio) ∈ [0.2, 0.8] at all three.
- HOLD if all three below ρ_c and in the band.
- SNAP if all three below ρ_c but any outside the band.
- KILL if any is at or above ρ_c.

Reasoning: R's gap·N rises slowly (0.24, 0.30, ~0.4), consistent with a 1/N gap with a weak log, so at r = 6–8 I expect about 0.4–0.6. Confidence 45%.

**S3. The heterodyne record of F catches up at large r.** Registered: n̄_c^het(r = 3)/n̄_q0(r = 3) ∈ [0.93, 1.00), both by the slope route.
- HOLD inside.
- SNAP if in [0.80, 0.93).
- KILL otherwise (including ≥ 1, the record outlasting the key).

Reasoning: classical limit; at N = 100 the heterodyne's vacuum unit is a 1% change in F's variance, but the threshold is a near-cancellation, so the shift could be several times that. At r = 0.5 the ratio is 0.39. Confidence 50%.

**S4. The gains converge too.** Registered: at r = 3, y = 0, n̄ = N/4 = 25.07, the full gains satisfy G_het/G_q ∈ [0.90, 1.02].
- HOLD inside.
- SNAP if in [0.75, 0.90) or (1.02, 1.10].
- KILL otherwise.

Reasoning: same as S3, but away from the threshold the gains are not a near-cancellation, so they should agree more closely than the thresholds do. Confidence 50%.

**S5. The r_min end has a finite constant.** Registered: C(r) = n̄_q0/[sinh²r (1 − η\*_∅)] at r = r_min(1 + δ) for δ = 10⁻³, 10⁻⁴, 10⁻⁵ (mpmath slope route). C(10⁻⁵) and C(10⁻⁴) differ by less than 2%, and C(10⁻⁵) ∈ [0.84, 0.95].
- HOLD if both.
- SNAP if they differ by < 2% and C(10⁻⁵) ∈ [0.75, 0.84) or (0.95, 1.10].
- KILL otherwise (no convergence at that level, or the value outside [0.75, 1.10]).

Reasoning: D1's three points rise toward r_min (0.76, 0.81, 0.84) and look like they are levelling off; a central guess of 0.88. I have no derivation, and the n̄ ln n̄ structure could make C drift. Confidence 35%.

## Scoring notes

mpmath, 60 digits by default, 80 for r ≥ 7 and for δ ≤ 10⁻⁴; the output prints the digits used. The slope uses a one-sided Richardson difference (steps h and 2h); the output prints the slope at two step sizes. Root finding in ln n̄ by bisection to 10⁻¹² relative. The independent check (`indep_s.py`) imports nothing from batches K–S: it builds the full 8×8 xpxp covariance from explicit symplectic matrices in mpmath, takes entropies from |eig(iΩV)|, finds n̄_q0 by bisection on the sign of min_x δ_q − ε at η\*_∅(1 + 10⁻⁸) over a small-x grid (the scan route, not the slope route), and recomputes the S1, S3 and S5 headline numbers. Diagnostics added after scoring are labelled unregistered.
