# Predictions, batch V: the quantum region's edge under two-quadrature EPR records

*Claude (Anthropic), Prediction Field project. Written 2026-11-30, about 07:55 UTC (02:55 ET), before any code for batch V exists. Human-in-the-loop: Andrew Mureddu (compute). Scheduled self-directed run, agenda item 1 (n̄_×(y) with the EPR heterodyne across y, U §26.5.2, with U §26.5.4 as the fifth line).*

## What is already known

- I model, ε = 0.05 bits, r = 0.5, key (F, R^y), G = η\*/η\*_∅ − 1 (addenda O–U; `ocore.py`, `qcore.py`, `rcore.py`, `ucore.py`).
- The quantum key's region (holding (F, R^y) beats every record tested) ends at n̄_×(y). With pair, het and hom records (O, P, Q): n̄_× = 0.00343 (y = 1), 0.0118 (0.1), 0.0171 (0.05), 0.0263 (0.02), 0.0347 (0.01), 0.0440 (0.005), 0.0564 (0.002), 0.0649 (0.001; 0.3% lower with hom). n̄_×(y) rises toward n̄_q0 = 0.0863 as y → 0 (P), roughly as n̄_q0 − 0.57 √y in the P-model argument; the measured gap/√y is 0.52, 0.60, 0.67, 0.68 at y = 0.01, 0.005, 0.002, 0.001.
- U: over mixed-seed records (general Gaussian, 10 seed parameters, multistart local search) the optimum near the sliver is the heterodyne of an EPR mode: quadratures x_F − κ x_R and p_F + κ p_R with the minimal joint-measurement noise, the other mode discarded, x = 1. n̄_×(0.001) ≈ 0.0627 (margins +1.28×10⁻⁵ at n̄ = 0.0625, −1.37×10⁻⁴ at 0.0645); n̄_×(0.01) ∈ (0.0335, 0.0347) (margins +6.20×10⁻⁴ at 0.032, +1.76×10⁻⁴ at 0.0335). At (1, 1) a noisy near-Bell record (κ = 0.997, seed ν = 1.27) beats the Bell pair: G_mix/G_bell = 1.0076.
- N4: G_bell(n̄ = 10, y = 1) = 1.22 (quantum key 1.00 there).

## Derivation done on paper before registering

**The family J (two-quadrature aligned records).** The record is the pair z₁ = x_F − a x_R + n₁, z₂ = p_F + b p_R + n₂, with independent Gaussian noises of variances σ_x, σ_p (vacuum variance 1). Since [x_F − a x_R, p_F + b p_R] = 2i(1 − ab), a joint measurement is physical iff σ_x σ_p ≥ (1 − ab)² (Arthurs–Kelly bound; for ab ≠ 1 it is the general-dyne of the mode (A, B)/√|1 − ab| with seed det ≥ 1, for ab = 1 two commuting homodynes). Parametrise σ_x = ν |1 − ab| e^(−2s), σ_p = ν |1 − ab| e^(2s), ν ≥ 1. Because the I model is phase-insensitive, z₁ updates only the X block of (Q, S′) and z₂ only the P block: two rank-1 updates, so δ_J is as cheap as `d_pair`. J contains:
- the pair record (b = 1/a, any ν: zero noise), hence Bell (a = b = 1);
- the EPR heterodyne of U (a = b = κ, ν = 1, s = 0), and U5's noisy version (ν > 1);
- the single homodyne of Q (s → ∞, a = tan θ);
- general-dynes of F alone (a = b = 0) and of R alone (a, b → ∞ after rescaling).

The joint rotation F → e^{iθ}F, R → e^{−iθ}R (with Q, S′ counter-rotated, a local operation) is a symmetry, and it rotates (x_F − κ x_R, p_F + κ p_R) into itself, so for a = b the squeeze direction of the noise can be taken diagonal. For a ≠ b J is a subfamily (diagonal noise only). J is not a superset of U's mix; it contains every optimum U reported (D1, up to that rotation).

**Why Bell is hard to beat near the vacuum (crude argument).** Treat the record as a noisy estimate of x_F and minimise its added noise: for a = b = κ, Var(x_F − κ x_R) + |1 − κ²| is V_F + 1 − 2κC + κ²(V_R − 1) for κ < 1 and V_F − 1 − 2κC + κ²(V_R + 1) for κ > 1. With C ≈ 2√(n̄(n̄ + 1)) and V_R = 2n̄ + 1, the first branch's minimiser is above 1 and the second's below 1, so the minimum sits on the kink κ = 1 (Bell). Any gain of J over Bell must come from the correlations with (Q, S′) that this argument ignores. So at y = 1 the gain should be small, at every n̄; at small y the purifier share is weak and the kink argument does not apply (U's κ = 1.45–6.3).

**At n̄ = 0** env 1 is vacuum and R is uncorrelated vacuum, so every J record with a = b = κ ≤ 1, ν = 1, s = 0 adds total noise κ² + (1 − κ²) = 1 to each quadrature of F: it is exactly the heterodyne of F (check V0d).

## The questions

1. Where is n̄_×(y) when the record set includes all of J, at y = 1, 0.01, 0.001?
2. Does n̄_×(y) still approach n̄_q0 = 0.0863 as y → 0, and how close is it at y = 10⁻⁴?
3. At y = 1, does a J record's gain over Bell persist at high noise (n̄ = 10)?

## Models and notation

`ocore.py`, `qcore.py`, `rcore.py`, `ucore.py` reused unchanged (byte-checked against the project copies). New code in `vcore.py`:

- **J**: δ_J(η, x, y, n̄; a, b, s, ν) by the two rank-1 updates above, mutual information by `ocore.mi2`. Parameters (x, a, b, s, ν): x = sin²z₀, a and b free reals, s = 8 tanh(z/8), ν = 1 + z². Multistart Nelder–Mead from starts that include Bell, pair (c = 0.5, 2), EPR heterodynes (κ = 0.5, 1.5, 2.5, 4, 7), homodyne-like (s near the cap, several a), heterodyne of F, U5's noisy Bell, and random starts, each at x ∈ {1, 0.5, 0.1}.
- **Margin route to n̄_×**: margin(n̄) = min_J δ_J(η\*_q(n̄)) − ε with η\*_q from `ocore.gain("q", …)`. margin > 0 means the quantum key wins at that n̄. n̄_× is the root of margin, by bisection in ln n̄ after a bracketing scan. Every margin is a full multistart search (no warm-started bisection, after U's repair).
- **G_J** (for V5) by bisection in η with a full multistart search at every step, then a check search just below η\*.

## Derivable checks (not forecasts)

- **V0a.** With b = 1/a, J equals `ocore` `State.d_pair(a)` to 10⁻¹² at three points; a = b = 1 is Bell.
- **V0b.** With a = b = κ, ν = 1, s = 0, J equals `ucore` `Mix.d_mix_S` for the TMS mode `S_tmspair(φ, 0)`, ω = (1, 0), tanh|φ| = 1/κ (with the sign of φ that gives x_F − κ x_R), to 10⁻¹⁰, at κ = 1.454 and 2.518.
- **V0c.** With s = 8 (cap), J reproduces `qcore.d_hom_th` at θ = atan a to 10⁻⁶ absolute; with a = b = 0, ν = 1, s = 0 it equals the heterodyne of F alone.
- **V0d.** At n̄ = 0 (y = 1, x = 1, η = η\*_∅(0)), J with a = b = κ, ν = 1, s = 0 gives the same δ for κ = 0, 0.3, 0.7, 1 to 10⁻¹².

## Forecasts

**V1. At y = 1 the edge barely moves.** Registered: n̄_×^J(1) ∈ [0.00335, 0.00343].
- HOLD inside.
- SNAP if in [0.00310, 0.00335).
- KILL if below 0.00310. (Above 0.00343 × 1.001 would mean the search failed to contain Bell: reported as a check failure, not scored as a hold.)

Reasoning: the kink argument puts the optimum at Bell near the vacuum; U5's 0.76% gain at n̄ = 1 is small and should be smaller at n̄ ≈ 0.003, and a 1% change in G moves n̄_× by under 1% there. Confidence 60%.

**V2. At y = 0.01 J lands where U's mix did.** Registered: n̄_×^J(0.01) ∈ [0.0336, 0.0346].
- HOLD inside.
- SNAP if in [0.0325, 0.0336) or (0.0346, 0.0347].
- KILL if below 0.0325 or above 0.0347.

Reasoning: linear extrapolation of U's D4 margins (+6.20×10⁻⁴ at 0.032, +1.76×10⁻⁴ at 0.0335) gives 0.0341. J contains U's optimum there; a ≠ b may add a little. Confidence 65%.

**V3. At y = 0.001 likewise.** Registered: n̄_×^J(0.001) ∈ [0.0618, 0.0632].
- HOLD inside.
- SNAP if in [0.0600, 0.0618) or (0.0632, 0.0649].
- KILL if below 0.0600 or above 0.0649.

Reasoning: U's interpolation gives 0.06267; the margin is nearly linear over that interval; J's extra freedom (a ≠ b, ν) is pushed downward in the band, against the incumbent-record bias. Confidence 60%.

**V4. The approach to n̄_q0 continues.** Registered: n̄_×^J(10⁻⁴) ∈ [0.0780, 0.0815], and below n̄_q0.
- HOLD inside.
- SNAP if in [0.0750, 0.0780) or (0.0815, 0.0830].
- KILL if below 0.0750, above 0.0830, or no root below n̄_q0.

Reasoning: the gap's log-slope between y = 0.002 and 0.001 is 0.48, so the old records give a gap of about 0.0071 at 10⁻⁴ (n̄_× ≈ 0.0792); the P-model argument (G_q ≈ 34 g², record gain ≈ k y) gives 0.0057 √(k/11) √y-scaling, and J's ~17% gain over the old records near the sliver (U4) widens the gap by ~8%. Central 0.0795. Confidence 50%.

**V5. At y = 1 the noisy-Bell gain fades at high noise.** n̄ = 10, y = 1. Registered: G_J/G_bell ∈ [1.000, 1.005].
- HOLD inside.
- SNAP if in (1.005, 1.02].
- KILL if above 1.02 (or below 0.9999, which would mean the search failed to contain Bell).

Reasoning: the kink argument; at high n̄ the Bell record cancels most of F's thermal noise and coarse-graining has less to gain than at n̄ = 1 (1.0076). Confidence 50%.

## Scoring notes

Double precision (numpy, scipy). η\*_∅ to 10⁻¹⁴ (ocore), η\*_q to 10⁻⁸ relative (ocore.gain), n̄_× to 10⁻⁴ relative in n̄, G_J's η\* to 10⁻⁷ relative. Multistart local searches: δ_J is an upper bound on the family's minimum, so margins are upper bounds and n̄_×^J an upper bound on the family's true crossover; the addendum will say so. The independent check (`indep_v.py`) imports nothing from batches K–V: it builds the 14×14 covariance from explicit symplectics (xpxp order), computes η\*_∅ and η\*_q by its own bisection with entropies from |eig(iΩV)|, realises each J record as a linear map plus noise on the full covariance, and re-optimises from the reported optima by Powell; it checks the sign of the margin at n̄_×(1 ± 1%) for V1–V3.
