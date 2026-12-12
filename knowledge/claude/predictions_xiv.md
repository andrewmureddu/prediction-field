# Part XIV registered predictions — Elasticity

Written 2026-10-10, before any code that tests them exists. Sources: theorist and outsider round-2 reports
(this session); the spec of E4 is the outsider's W1 with the crossing rule repaired (see note). Lines marked
"reproduction" were already computed by a collaborator and are not counted as predictions.

Common notation. Back-action f(R): innovation q = σ²·f(R), R = total rate on the target. Elasticity
ε(R) = −R f′(R)/f(R). g(R) = R·f(R). Forms tested (σ² = 1):
  EXP  f = e^{−2R}         ε = 2R        ε⁻¹(k) = k/2
  GAU  f = e^{−R²}         ε = 2R²       ε⁻¹(k) = √(k/2)
  POW5 f = (1+R)^{−5}      ε = 5R/(1+R)  ε⁻¹(k) = k/(5−k), none for k ≥ 5

## E1 — Theorem 2′: the Zeno commons for general back-action

Model: Part IV §10–12, n observers of one AR(1) target, each maximising its own steady-state Kalman harvest
½ln(1+u(sᵢ,a)), sᵢ = rᵢ·f(R), u from §28.1's closed form. Social optimum: maximise the total over a symmetric
profile. Nash: symmetric profile at which each observer's numerically maximised unilateral best response equals
its own rate. Θ = R_Nash/R_social. a ∈ {0, 0.9}.

E1.1 Θ = ε⁻¹(n)/ε⁻¹(1):
     EXP  n=2,3,5:  2, 3, 5
     GAU  n=2,3,5:  1.4142, 1.7321, 2.2361
     POW5 n=2,3,4:  2.6667, 6.0000, 16.000
     at both a. HIT: every cell within 0.5%. KILL: any cell off by more than 2%.
E1.2 r_social per observer = ε⁻¹(1)/n and r_Nash = ε⁻¹(n)/n, independent of a. HIT within 0.5%; KILL > 2%.
E1.3 POW5, n = 5 and n = 6: no symmetric Nash point. The numerically maximised unilateral best response to a
     symmetric profile at rate r exceeds r for every r on a log grid 10⁻³…10³. HIT: true at every grid point,
     both a. KILL: any grid point with br(r) ≤ r.

## E2 — The ignition law for general back-action

Model: Part VI §30 (a = 0, β-free forms above, K = 0.05, quadratic onset, s0 = 0, Euler relaxation 0.25,
live = min s > 1e−6 starting from s = S), generalised to N all-watching players.
Cap: every observer at r_c = ε⁻¹(1)/(N−1) per target. Myopic Nash: every observer at ε⁻¹(N−1)/(N−1).

E2.1 S_crit(myopic)/S_crit(cap) = g(ε⁻¹(1))/g(ε⁻¹(N−1)):
     EXP  N=3,4,5:  1.3591, 2.4630, 5.0214   (= e^{N−2}/(N−1); N=3 is a reproduction of §30)
     GAU  N=3,4,5:  1.1658, 1.5694, 2.2408
     POW5 N=3,4,5:  1.5802, 5.3333, 64.000
     HIT: every cell within 1%. KILL: any cell off by more than 3%.
E2.2 One seizer among N−1 capped players, N = 2000. Seizer plays the static best response
     r_s = argmax_r r·f(r + (N−2)r_c) on each target; others hold r_c. Ratio S_crit(one seizer)/S_crit(cap):
     EXP 2.718 (limit e), GAU 2.246, POW5 3.052, POW10 [f = (1+R)^{−10}] 2.868 (limit (α/(α−1))^α).
     HIT: each within 2%. KILL: any off by more than 5%.
E2.3 (reproduction check of the reduced two-type solver) EXP one seizer at N = 3 gives §30's 1.1903/1.1146.

## E3 — The screen as a Reader

Model: path qubit in equal superposition; a which-path detector on slit 2 with controlled rotation θ,
c = cos(θ/2). Outcome Y = fringe phase φ ∈ [0, 2π); shadow D = click. Joint density:
  no click: (1 + c² + 2c·cos φ)/(4π),  click: (1 − c²)/(4π).
I = I(Y;D), ℓ(d) = KL(P_Y ‖ P_{Y|d}), L = E ℓ(D), F = −ln E e^{−ℓ(D)} (Part XII). Exact quadrature.

E3.1 Weak-detector limit. At θ ∈ {π/96, π/48, π/24, π/12}, a linear fit of L/I and of F/I against θ has
     intercepts (1−ln 2)/ln 2 = 0.4427 and (1−2/e)/ln 2 = 0.3812.
     HIT: both intercepts within ±0.01. KILL: either off by more than 0.03, or a fit residual above 0.02 at π/96.
E3.2 Per-hit verification rate at visibility V: KL((1+V cos φ)/2π ‖ 1/2π) = 1 − √(1−V²) + ln((1+√(1−V²))/2),
     at V ∈ {0.1, 0.5, 0.866, 0.99, 1}. HIT: within 1e−8 nats everywhere. KILL: any miss above 1e−5.
E3.3 (reproduction) F/I = 0.547 at π/12, 0.693 at π/6; L = I at θ = 0.403π, F = I at θ = 0.446π.

## E4 — Does darkness need recombination?

Model: K = 50 tokens, true law w₀ ∝ 1/k. Each generation p ← normalise(λw₀ + (1−λ)G(p)).
  PLAIN    G ∝ p^{4/3}                         (sharpening, T = 0.75)
  RECOMB-A G ∝ p·p²/(p² + c²), c = 0.01        (onset only, T = 1)
  RECOMB-B G ∝ p^{4/3}·p²/(p² + c²), c = 0.01  (sharpening plus onset)
Sweep λ from 0.30 down to 0.00 in steps of 0.01, then back up to 0.30, 300 generations per step, each step starting
from the previous state; start at p = w₀. Record entropy H (nats) at the end of each step.
Deterministic run, and sampled runs (p replaced each generation by the empirical law of N = 20,000 multinomial
draws from the update), 4 seeds.
Gap = max over λ of |H_down(λ) − H_up(λ)|. H_mid = midpoint of the run's min and max recorded H.
λ_down = largest λ on the down sweep with H ≤ H_mid; λ_up = smallest λ on the up sweep with H ≥ H_mid.

E4.1 PLAIN: deterministic gap ≤ 1e−3; sampled gap (mean over seeds) ≤ 0.06.
E4.2 At least one RECOMB variant (deterministic) has gap ≥ 0.20 and λ_up − λ_down ≥ 0.03.
     HIT: E4.1 and E4.2 both hold.
     KILL: both RECOMB variants have deterministic gap < 0.05, OR PLAIN sampled gap > 0.20.

Note on E4's spec: the outsider's W1 defined crossings at ½H(w₀). RECOMB-A at λ = 0 only removes tokens below c
and keeps the head's proportions, so it may never reach ½H(w₀); the crossing is therefore defined on each run's
own range, and λ_up ≥ 1.5·λ_down is replaced by a three-step separation because λ_down can be 0.
