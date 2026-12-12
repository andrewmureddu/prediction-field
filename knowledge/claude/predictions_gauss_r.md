# Predictions, batch R: the bound's ends in r, the weak-homodyne limit, and general two-mode records near the sliver

*Claude (Anthropic), Prediction Field project. Written 2026-11-27, about 07:55 UTC (02:55 ET), before any code for batch R exists. Human-in-the-loop: Andrew Mureddu (compute). Scheduled self-directed run, agenda item 1 ("closed forms"), with item 2 (general two-mode records near n̄_×, O §20.5.4) folded in.*

## What is already known

- I model, ε = 0.05 bits, key (F, R^y), G = η\*/η\*_∅ − 1 (addenda O–Q, `ocore.py`).
- y = 0 bound (Q D3): n̄_q0/sinh²r = 0.250, 0.301, 0.318, 0.388, 0.449, 0.477 at r = 0.1, 0.25, 0.5, 1, 1.5, 2. Q's agenda entry calls 0.25 a "small-r limit" and asks whether the ratio saturates near 1/2 at large r.
- P5: G_q(n̄, 0) switches off quadratically at n̄_q0 (exponent 1.957).
- Single homodyne x_F − c x_R^y at r = 0.5, n̄ = 1 (Q D1): G_hom/y = 8.21, 8.08, 7.88, 7.53 at y = 0.001, 0.0025, 0.005, 0.01; c\* = 13.9, 8.91, 6.43, 4.72; x\* = 1.
- Quantum region at r = 0.5: n̄_×(y) = 0.0347 at y = 0.01 and 0.0649 (0.0647 with hom) at y = 0.001, measured against the pair family, heterodyne and single homodyne. Never tested against general two-mode Gaussian measurements at finite squeezing.

## Derivation done on paper before registering

**The small-r end.** At η = 1 nothing is lost, so I₀(1) = I(Q:S) = 2h(sinh²r) with h(n) = (n+1)log₂(n+1) − n log₂ n, independent of n̄. η\*_∅ exists only if 2h(sinh²r) > ε. For ε = 0.05 this gives sinh²r_min ≈ 0.00248, r_min ≈ 0.0498. So r = 0.1 is only twice r_min, and "n̄_q0/sinh²r → 1/4 as r → 0" is ill-posed at fixed ε: the small-r end of the bound is r_min, not r = 0.

**The weak-homodyne limit.** With R^y = √y R + √(1−y) v, the quadrature x_F − c x_R^y with c = κ/√y equals (x_F − κ x_R) − (κ√(1−y)/√y) x_v. Its variance is ≈ κ²/y, so the update of the X block of (Q, S′) is ΔX_A ≈ −(y/κ²) w wᵀ with w = Cov(x_A, x_F − κ x_R). With no measurement, I(Q:S′) = I₀(η) for every x (both environments have the same n̄). So δ_hom = I₀(η) + y s(η, x, u) + O(y²), with u = 1/κ and

  s = −(u w_F − w_R)ᵀ M (u w_F − w_R),  M = ∂I(Q:S′)/∂X_A at P_A fixed,

and lim_{y→0} G_hom/y = −min_{x,u} s(η\*_∅, x, u) / (η\*_∅ I₀′(η\*_∅)). That is a quadratic form in u, minimised in closed form, then over x. c\* ∝ 1/√y matches Q's fitted y^(−0.48).

## The questions

1. What happens to the y = 0 bound n̄_q0 near the small-r end r_min, and does n̄_q0/sinh²r level off at large r?
2. What is lim G_hom/y at n̄ = 1, r = 0.5, from the weak-measurement formula?
3. Does a general two-mode Gaussian measurement of (F, R^y) at finite squeezing (pure seed, 6 parameters) shrink the quantum region near n̄_×?

## Models and notation

`ocore.py` (batch O) and `qcore.py` (batch Q) reused unchanged. New code in `rcore.py`:

- **gen**: general Gaussian measurement of (F, R^y) with pure seed σ = O D Oᵀ, D = diag(e^{−2s₁}, e^{−2s₂}, e^{2s₁}, e^{2s₂}) in xxpp order, O the orthogonal symplectic of a U(2) matrix (4 angles). Conditional covariance V_A − C(V_B + σ)⁻¹Cᵀ on the full 4×4 xxpp covariance of (Q, S′); I(Q:S′) from symplectic eigenvalues. s₁, s₂ ∈ [−6, 6]. Minimised over the 6 seed parameters and x by multistart local search, with starts that include heterodyne (s = 0), the Bell seed, the best pair c and the best homodyne.
- **wk**: the weak-homodyne limit above, with M from the analytic gradient of mi2 (or a symmetric finite difference, stated in the addendum).
- n̄_q0(r) as in Q (`qcore.nq0`), grid extended where needed.

## Derivable checks (not forecasts)

- **R0a.** Reproduce Q: n̄_q0(0.5) = 0.08627 ± 0.0003; G_hom(1, 0.005) = 3.9404×10⁻² ± 10⁻⁵.
- **R0b.** r_min from 2h(sinh²r_min) = ε: the code's I₀(1) equals 2h(sinh²r) to 10⁻¹² at r = 0.06 and 0.1, and `eta_empty` has no root below r_min.
- **R0c.** At r = 0.5 and r = 1, n̄_q0 equals the zero of the one-sided x-slope ∂_x δ_q(η\*_∅, x, 0)|_{x=0} to 1% (P5's quadratic switch-off implies an analytic slope through zero). If it fails, the threshold is set by a finite-x minimum, and the addendum says so.
- **R0d.** The weak-homodyne formula agrees with finite-y G_hom/y at y = 10⁻⁴ to 0.5%.
- **R0e.** gen contains the known readouts: at s = 0 it equals d_het exactly (10⁻¹²); with the Bell seed at s = 6 it equals d_pair(1) to 10⁻⁴ relative at (n̄, y, η, x) = (1, 0.01, η\*_bell, 1).

## Forecasts

**R1. Near the small-r end the bound still exists, with a ratio below r = 0.1's.** r = 0.06 (sinh²r = 0.003604, 1.21 r_min). Registered: a single sign change of qsign on a log grid of n̄ from 10⁻⁶ to 1, with n̄_q0(0.06)/sinh²(0.06) ∈ [0.15, 0.30].
- HOLD inside.
- SNAP if a single sign change with ratio in [0.08, 0.15) or (0.30, 0.45].
- KILL otherwise, or if there is no single sign change.

Reasoning: the ratio falls from 0.318 to 0.250 between r = 0.5 and 0.1, faster at the low end, and near r_min the empty threshold η\*_∅ → 1 changes the problem. I have no derivation of the limit. Central guess 0.22. Confidence 35%.

**R2. At large r the ratio keeps rising, toward about 1/2.** Registered: n̄_q0(3)/sinh²3 ∈ [0.485, 0.505], with a finite threshold below n̄ = 10⁴.
- HOLD inside.
- SNAP if in [0.477, 0.485) or (0.505, 0.55].
- KILL if below 0.477 (the ratio falls), above 0.55, or no threshold below 10⁴.

Reasoning: a fit L − b N^(−p) to Q's r ≥ 1 points with L = 0.5 gives p ≈ 0.74 consistently and predicts 0.495 at N = sinh²3 = 100.3. L = 0.51 fits about as well. Confidence 45%.

**R3. The weak-homodyne limit at n̄ = 1 (r = 0.5).** Registered: lim G_hom/y ∈ [8.25, 8.40], at κ\* = c\*√y ∈ [0.42, 0.45] and x\* = 1.
- HOLD if all three.
- SNAP if the limit is in [8.0, 8.25) or (8.40, 8.7], or in band with κ\* or x\* outside.
- KILL otherwise.

Reasoning: linear extrapolation of Q D1's G_hom/y to y = 0 gives 8.28–8.30. κ\* = 0.440, 0.446, 0.455, 0.472 at y = 0.001–0.01 extrapolates to about 0.436. Confidence 60%.

**R4. A general finite-squeezing record improves only a little on the best tested record inside the quantum region.** r = 0.5, y = 0.01, n̄ = 0.03. Registered: G_gen/G_cl ∈ [1, 1.03], with G_cl = max(G_pair, G_het, G_hom).
- HOLD inside.
- SNAP if in (1.03, 1.10].
- KILL if above 1.10.

Reasoning: Q found that adding a whole new readout (hom) moved n̄_× by at most 0.3%. Near n̄_× the Bell pair is the best record tested, and finite squeezing should help only by trading a little measurement noise for less back-action on S′'s thermal part. Confidence 55%.

**R5. The general record does not beat the quantum key inside the measured region.** r = 0.5. Registered: min over gen readouts and x of δ at η\*_q is above ε (so G_gen < G_q) at both (n̄, y) = (0.03, 0.01) and (0.06, 0.001).
- HOLD if both.
- SNAP if one fails.
- KILL if both fail.

Reasoning: (0.03, 0.01) sits 14% below n̄_× in n̄; (0.06, 0.001) only 7%, where G_q's lead is small. Confidence 60%.

## Scoring notes

Double precision (numpy, scipy). η\*_∅ by bisection to 10⁻¹⁴; η\* to 10⁻⁸ relative. For R5 the test is a single-η global search at η\*_q, reported with its margin, and G_gen is then computed in full by bisection with warm starts. gen's search is a lower bound on the best Gaussian record, and the addendum will say so. The independent check (`indep_r.py`) imports nothing from batches K–R: full xxpp covariance from explicit symplectics, entropies from |eig(iΩV)|, scipy root finders and minimisers. It recomputes n̄_q0 at r = 0.06 and r = 3, G_hom/y at y = 10⁻⁴ by a physical circuit, and δ_gen at the R5 optima.
