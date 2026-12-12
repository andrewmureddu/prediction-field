# Part XII: Coin Flips Are Never Omens

*October 2026. Part XI ended with a conjecture (§58): smooth latents make exclusion-class shadows, and omens need a rare discrete component. This part proves a cleaner theorem that explains most of §58's evidence for a different reason, gives the exact series behind the third-cumulant rule of §51, and settles the flare question in the rebuild with an exact calculation that needs no forecaster. Script: `claude/coin_flip.py` (needs `stealth_law.py`, `rebuild_tests.py`, `controls.py`; `python3 coin_flip.py`, about six minutes; `python3 coin_flip.py A B` in seconds).*

**Results at a glance**

1. **Theorem 8: coin-flip outcomes are never omens.** If the outcome is binary with P(Y = 1) = ½, then for *every* shadow, smooth or discrete, KL(P_Y ‖ P_{Y|d}) ≥ KL(P_{Y|d} ‖ P_Y) at each record value d. Hence L ≥ I, and the stealth rate also satisfies F ≥ I. Part IX's asymmetry (distrust is learned no slower than trust) is guaranteed for coin flips.
2. **The exact series.** I − L = Σₙ≥₃ (−1)ⁿ(2 − n)/(n(n − 1))·E[xⁿ], with x = P_YD/(P_Y P_D) − 1 under the product law. Every even moment pushes toward L > I; only right skew in the likelihood ratio can push toward I > L. This replaces §51's leading-order third-cumulant rule, and it matches exact values to every printed digit.
3. **§58 was right about the data and wrong about the reason.** Seven of its nine exact worlds had a coin-flip outcome, so Theorem 8 guaranteed their result whatever the latent looked like. Only the two skewed-outcome rows tested smoothness. The restated condition: **an omen needs an outcome asymmetry**, something rare to rule in. With uniform 3- or 4-way outcomes, the guarantee already fails in 2% (L) and about 10% (F) of random shadows.
4. **The rebuild's flare is an exact omen.** With the rebuild's real Born weights and the hidden selection integrated exactly, a 1–10% flare has L/I = 0.73–0.86 and F/I = 0.57–0.75. The stealthiest seizure therefore outlasts trust by **1.3–1.7×**. At ε = 0.3 the flare is no longer rare and the effect is gone (F/I = 1.00).
5. **Fitted forecasters understate the flare.** With about two dozen flagged held-out events per seed, the fitted forecaster captured roughly 70% of the flare's information, and its class estimates scatter. The exact calculation is the number to quote.

---

## 62. Theorem 8

**Statement.** Let Y be binary with P(Y = 1) = ½, D any shadow (finite, continuous, or mixed), and write t(d) = 2P(Y = 1 | d) − 1 ∈ (−1, 1). Define the per-record quantities

> i(d) = KL(P_{Y|d} ‖ P_Y),  ℓ(d) = KL(P_Y ‖ P_{Y|d})

so that I = E i(D), L = E ℓ(D) and F = −ln E e^{−ℓ(D)} (Theorem 7). Then

> **(a)** ℓ(d) ≥ i(d) for every d, so **L ≥ I**;
> **(b)** **F ≥ I**;

with equality in either only if Y and D are independent.

**Proof of (a).** Both divergences depend on d only through t:

> ℓ = −½ ln(1 − t²) = Σₖ≥₁ t^{2k}/(2k),  i = ½[(1 + t)ln(1 + t) + (1 − t)ln(1 − t)] = Σₖ≥₁ t^{2k}/(2k(2k − 1))

Each term of ℓ is at least the matching term of i, with equality only at k = 1 or t = 0. ∎

**Proof of (b).** Let s = i(t) ∈ [0, ln 2], increasing in |t|, and set ψ(s) = √(1 − t(s)²) = e^{−ℓ}. Two facts:

- **ψ(s) ≤ e^{−s}.** This is (a): ℓ ≥ i.
- **ψ is concave.** Its slope is dψ/ds = (dψ/dt)/(ds/dt) = −1/h(t) with h(t) = √(1 − t²)·artanh(t)/t. Multiplying d ln h/dt by the positive quantity t(1 − t²)·artanh(t) gives t − artanh(t) < 0, so h decreases and the slope −1/h decreases.

Then E e^{−ℓ(D)} = E ψ(i(D)) ≤ ψ(E i(D)) = ψ(I) ≤ e^{−I}, by Jensen and the first fact. Taking −ln gives F ≥ I. ∎

Neither step uses the shape of the latent, the noise, or the record map. The protection comes entirely from the outcome being a fair coin.

**Checks** (20,000 random discrete shadows each):

| Outcome | L < I | F < I | ℓ ≥ i at every d |
|---|---|---|---|
| Binary, P(Y = 1) = ½ | 0.0000 | 0.0000 | 1.0000 |
| Binary, skewed | 0.1314 | 0.1517 | 0.0279 |
| 3-way, uniform marginal | 0.0248 | 0.1066 | 0.4363 |
| 4-way, uniform marginal | 0.0208 | 0.0921 | 0.5232 |

A uniform marginal is not enough beyond two outcomes: with three or more, one branch can be ruled in sharply while the rest share the remainder, and the likelihood ratio becomes right-skewed. The binary coin flip is special because its likelihood ratio is exactly antisymmetric: x(1, d) = −x(0, d), with equal weight.

**The concavity lemma was nearly missed.** A first numerical check of the slope reported small increases near t = 0; those were float cancellation, not a failure. The high-precision derivative of the slope is about −t/3 near zero and negative throughout, and the analytic argument above closes it.

## 63. The series

Write x = P_YD/(P_Y P_D) − 1, evaluated under the product law P_Y ⊗ P_D, where E[x] = 0. Expanding I = E[(1 + x) ln(1 + x)] and L = −E[ln(1 + x)] term by term:

> **I − L = Σₙ≥₃ (−1)ⁿ (2 − n)/(n(n − 1)) · E[xⁿ] = E[x³]/6 − E[x⁴]/6 + 3E[x⁵]/20 − 2E[x⁶]/15 + …**

(valid while |x| < 1, the weak-shadow regime; the exact identity I − L = K′(0) + K′(1) of §51 holds always).

- **Even moments all push toward L > I.** Their coefficients are negative, and E[x^{2k}] ≥ 0.
- **Odd moments push toward I > L only when positive**, i.e. when the likelihood ratio has a long right tail: rare cells where the joint far exceeds the product. That is the omen of §52, now with exact weights.
- **Coin flips kill every odd moment**, so I − L is a sum of non-positive terms. This is Theorem 8(a) again, from the other side.

| Weak shadow (binary, P_Y = (0.7, 0.3)) | Exact I − L | Series to n = 12 | E[x³]/6 | −E[x⁴]/6 |
|---|---|---|---|---|
| #0 | −1.190e−04 | −1.190e−04 | −8.507e−05 | −2.760e−05 |
| #2 | +5.307e−06 | +5.307e−06 | +6.328e−06 | −1.123e−06 |
| #4 | +2.502e−05 | +2.502e−05 | +7.934e−05 | −6.283e−05 |
| #5 | −3.919e−04 | −3.919e−04 | −1.636e−04 | −1.948e−04 |

Row #4 shows why §51's third-cumulant rule is only leading order: the third moment alone overstates I − L by a factor of three, and the fourth moment claws most of it back.

## 64. What §58 actually showed

Re-reading Part XI's exact table with Theorem 8 in hand:

| §58 rows | Outcome | What they test |
|---|---|---|
| Linear, convex, concave location shadows (5 rows) | Coin flip (ℓ₀ = 0) | Nothing about smoothness: guaranteed by Theorem 8 |
| Scale shadows (2 rows) | Coin flip | Same |
| Born skew ℓ₀ = −3, −5 (2 rows) | Skewed | Smooth latent with an asymmetric outcome: exclusion in both |

**Corrected conjecture (replaces §58).** Two conditions are each needed for an omen. The outcome must be asymmetric; for binary outcomes this is now proved necessary. The shadow must carry a rare, strongly ruling-in component. Smooth Gaussian latents with skewed outcomes have so far always come out exclusion (two exact rows here, plus Part IX's skewed-Born checks), but that half is still a conjecture.

**Mechanism 25, amended.** "Smooth shadows rule out; omens are discrete" becomes: **omens need something rare to announce and a rare sign to announce it.** A fair-coin question can never be an omen, whatever is used to predict it.

## 65. The flare, exactly

Part XI's flare (§59) was measured through a fitted forecaster on about 750 held-out collapses per seed, of which about two dozen were flagged. Here the shadow is computed exactly instead. The Born vectors are the rebuild's actual collapse-time weights, about 4,900 events from two seeds. The hidden R3 selection is integrated by Monte Carlo, 3,000 draws per event. The shadow is the flag on each event's lowest-Born branch, whose median Born weight is 0.057.

| ε | Boost | I | L | F | L/I | F/I | Stealth / trust |
|---|---|---|---|---|---|---|---|
| 0.01 | 2.5 | 0.00236 | 0.00174 | 0.00160 | 0.734 | 0.677 | 1.48 |
| 0.03 | 2.5 | 0.00749 | 0.00563 | 0.00514 | 0.751 | 0.686 | 1.46 |
| 0.03 | 3.5 | 0.01613 | 0.01215 | 0.01011 | 0.753 | 0.627 | 1.60 |
| 0.03 | 5.0 | 0.03275 | 0.02722 | 0.01879 | 0.831 | 0.574 | 1.74 |
| 0.10 | 3.5 | 0.04805 | 0.04110 | 0.03595 | 0.855 | 0.748 | 1.34 |
| 0.30 | 3.5 | 0.09669 | 0.10002 | 0.09704 | 1.034 | 1.004 | 1.00 |

("Stealth / trust" is I/F: how much longer the stealthiest seizure goes undetected than trust took to earn.)

**Reading.**

- **The rebuild supports omens.** Its four-way outcome with Dirichlet Born weights supplies the asymmetry Theorem 8 says is necessary. A rare flag on the least likely branch then rules a rare outcome in, and the stealth gamer gets 1.3–1.7× the time trust took.
- **A stronger boost makes a worse omen for the defender.** F/I falls from 0.69 to 0.57 as the hidden boost goes from 2.5 to 5: the more decisive the flare, the more of its information sits in the rare cell.
- **Rarity is the switch.** At ε = 0.3 the flag is common, its silence also rules the low branch out, and the omen disappears, as with Part X's ε = 0.2 omen.
- **The forecaster missed a third of it.** Exact I at ε = 0.03, boost 3.5 is 0.016 nats; the fitted forecaster on the same flare-only world (table below) measured 0.011. Rare-event information is the hardest to learn and the easiest to under-count.

**The fitted quiet world, for the record** (`coin_flip.py C`; flare ε = 0.03, boost 3.5; smooth shadow turned from off to the rebuild's value; three seeds; forecaster-based, so noisy):

| Template spread | Î | L̂ | L/I | F/I | Stealth / trust (CUSUM, b = ln 1000) |
|---|---|---|---|---|---|
| 0 (flare only) | 0.0110 | 0.0130 | 1.18 | 0.96 | 1.36 |
| 0.15 | 0.0179 | 0.0141 | 0.79 | 0.73 | 1.50 |
| 0.30 | 0.0357 | 0.0261 | 0.73 | 0.68 | 1.46 |
| 0.45 | 0.0460 | 0.0442 | 0.96 | 0.87 | 1.23 |

The ratios scatter from seed to seed. One thing holds in every row: with a flare present, the simulated stealth seizure outlasted trust (1.23–1.50×). The setting note of §60 ("the omens to worry about are the ones in a world that has gone quiet") is not supported in its sharp form. Removing the smooth shadow did not make the omen cleaner in the fitted runs. The exact flare-only numbers above are the cleaner answer, and they say the flare alone is an omen of strength about 1.5.

## 66. A remark on coarsening

Theorem 8 suggests a defensive trick: coarsen any outcome into a fair coin (randomizing on a boundary branch if needed) and score the proxy on that, so the guarantee F ≥ I applies. **It buys the ratio, not the speed.** Coarsening Y and the randomization are applied identically under "natural" and "seized", so by data processing every divergence shrinks: the coarsened stealth rate F′ ≤ F. Distrust becomes no slower than *the coarsened* trust, but slower in absolute terms than the full-outcome alarm. The gamer's undetected window b/F′ only grows. A defender should score on the full outcome and accept that some proxies are omens.

## 67. Scorecard, corrections, mechanisms

| From | Question | Answer |
|---|---|---|
| §55 | Characterize F ≥ I | Proved for coin-flip outcomes (Theorem 8b); fails in ~10% of uniform 3- and 4-way shadows and ~15% of skewed binary ones |
| §61 | Prove §58's conjecture | Replaced: its evidence is mostly Theorem 8. Restated in §64 |
| §61 | Quiet worlds | Exact flare-only class: omen, stealth/trust 1.3–1.7. The sharp setting claim of §60 is not supported |
| §61 | Mixtures | Fitted runs too noisy to locate a crossing; stealth outlasted trust in every mixed row |

**Corrections.**

1. **§51:** the third-cumulant rule is the leading term of an exact series (§63). Even moments always favor exclusion.
2. **§58:** most of its exact table tests outcome symmetry, not latent smoothness. Restated in §64.
3. **§59:** fitted forecasters under-count a rare flare's information (by about a third in the flare-only world). Quote §65's exact values for the flare's class.
4. **§60, setting note, last two sentences:** "the omens to worry about are the ones in a world that has gone quiet" is not borne out by the fitted quiet-world runs. Soften to: omens are a weakness wherever the question has a rare answer.

**New mechanism 26. Coin flips can't be omens.** When the question a proxy answers is a fair coin, a moved proxy is always caught at least as fast as it was trusted, whatever the proxy is. The danger lives only in questions with rare answers.

**New mechanism 27. Coarsening buys the ratio, not the speed.** Turning a question into a fair coin restores the guarantee but slows every alarm. Score on the full outcome.

**Setting note.** Part VI found that near the edge of viability the Settlement's cap enforces itself: restraint is in everyone's interest there. Part XII finds a second protection that lives in the same place. The question the Three most need answered about a region is whether it is still alive. Far from the edge that question has a rare answer, since a living region rarely goes dark, and a sign of darkening is an omen that a seizer could thin. Near the edge, alive and dark are close to even odds, the question is a coin flip, and no shadow of it can be quietly moved. The edge is where every reading matters most, and it is the one place where no reading can be gamed for long.

## 68. Open problems (new)

- **Smooth latents, skewed outcomes.** Prove or break the remaining half of §64: does a continuous log-concave latent with monotone selection give L ≥ I for any binary outcome, fair or not?
- **Multi-way coin flips.** Uniform 3- and 4-way outcomes fail the guarantee. Is there a natural symmetry condition on the outcome (beyond uniformity) that restores it, such as antisymmetric likelihood ratios across a pairing of outcomes?
- **A forecaster for rare cells.** §65 shows fitted forecasters under-count rare-event information. What is the sample size needed before Î reaches the exact I for a flare of rate ε, and does under-counting bias the quoted lab test (§56) toward exclusion?
- **The edge, made precise.** The setting note claims a viability question is a coin flip only near the edge. Compute, in Part VI's endogenous-novelty field, how far from the edge the alive/dark question stays within the coin-flip protection, given that F/I degrades continuously as P(alive) moves from ½.
