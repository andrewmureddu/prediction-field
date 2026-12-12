# Part XI: Back to the Rebuild

*October 2026. Parts IX and X were derived on idealized shadows: Gaussian, binary-logistic, discrete toys. This part takes them back to the white-paper rebuild of Part VIII and asks three things. Can the lab result be quoted in advance from wild data alone, as §48 promised? Which class (exclusion or omen, §51) is the rebuild's shadow in? And what does it take to put an omen into a record-based world? Script: `claude/rebuild_tests.py` (needs `claude/controls.py`; `python3 rebuild_tests.py`, about seven minutes; sections A, C, D) prints every number here.*

**Results at a glance**

1. **The lab score can be quoted in advance, and the quote holds.** From natural data alone we estimated the lautum information L of the fitted destination forecaster, and wrote down −L as the R3 do(D) score before running any intervention. Across three fidelities and eight seeds, the actual do(D) score lands within 1.3σ of the quote every time. Under the paper's reachable weight it lands on +I instead, as Theorem 6 says.
2. **The quote separates the hypotheses by the swing.** R3 and reachable predictions differ by I + L: 0.057 nats per event at the rebuild's own fidelity, about 19 pooled standard errors. One seed (~750 test events) is enough to tell them apart at about 6σ.
3. **The rebuild sits on the class boundary.** Its R3 shadow has I − L consistent with zero at every fidelity (L/I = 0.92, 1.07, 1.07) and F ≈ I. Part IX's "distrust is learned faster than trust" gives no margin there: in the rebuild, distrust takes about as long as trust.
4. **Smooth shadows rule out; omens are made of rare discrete events.** Every exact world tested with a smooth Gaussian latent is exclusion-class: linear, convex and concave record maps, scale shadows (latent in the variance), and heavily skewed Born weights. Two mechanisms proposed here for the rebuild's faint omen lean (curvature, then scale) were tested and failed.
5. **A flare fragment pushes the rebuild toward omens, but only slightly.** A rare record flagging a hidden boost to the lowest-Born branch raises the forecaster's third cumulant at every setting and pulls F/I to 0.89–0.95. The stealthiest seizure then outlasts trust by about 10%. The flare's omen character is diluted by the smooth shadow beside it.

---

## 56. The quote

**What was promised.** §48: "L(Y ; D | C) is a functional of the *natural* joint law. It can therefore be estimated from the wild data before any lab test is run. Under R3, the lab score of the transferred forecaster should come in at minus that estimate. Under the paper's rule it should come in at plus the wild gain."

**Estimator.** Fit the Part VIII destination forecaster (conditional logit on log Born, Dᵢ, Rᵢ) and a calibrated Born baseline on natural training histories. On natural held-out events:

- **Î** = mean of ln q(y | d) − ln p_cal(y) over the events as they occurred.
- **L̂** = mean over events of KL(p_cal(· | c) ‖ q(· | d′, c)), where d′ is the record vector of another held-out event. Each event gets 64 partners collapsing within ±4 steps of it (event time correlates with records through the hazard), and partners are **rank-aligned**: the partner's record for its k-th most Born-likely branch is assigned to this event's k-th most Born-likely branch. Rank alignment draws d′ from P(d | c) whenever records depend on Born weights only through rank (true for the flare of §59), and is harmless when records are exchangeable across branches and independent of Born (true for Dᵢ, Rᵢ).

No interventional data enter either number.

**Result** (means over seeds; nats per event; "actual" is the forecaster's score on held-out do(D) histories):

| World | Template spread | Î | L̂ | Quoted | Actual do(D) | Actual − quoted | z |
|---|---|---|---|---|---|---|---|
| R3 (8 seeds) | 0.45 | 0.0295 | 0.0273 | −0.0273 | −0.0263 | +0.0010 | +0.32 |
| R3 (8 seeds) | 0.90 | 0.0787 | 0.0840 | −0.0840 | −0.0876 | −0.0036 | −0.70 |
| R3 (8 seeds) | 1.50 | 0.1221 | 0.1308 | −0.1308 | −0.1391 | −0.0082 | −1.27 |
| Reachable (3 seeds) | 0.45 | 0.3029 | 0.3414 | +0.3029 | +0.2990 | −0.0040 | −0.26 |
| Reachable (3 seeds) | 0.90 | 0.3340 | 0.3519 | +0.3340 | +0.2964 | −0.0376 | −2.48 |
| Reachable (3 seeds) | 1.50 | 0.2801 | 0.3614 | +0.2801 | +0.2977 | +0.0176 | +1.14 |

Five of six rows sit within 1.3σ; the sixth (reachable, spread 0.9) is driven by one seed whose do(D) score came in 0.13 nats under its Î. Over all six rows, Σz² = 9.7 on six degrees of freedom.

**Discrimination.** The wrong hypothesis misses by about I + L: 0.057 nats at spread 0.45 under R3, 0.16 at 0.9, 0.25 at 1.5, and about 0.65 in the reachable world. At the rebuild's own fidelity the per-seed standard error of the do(D) score is about 0.008, so a single seed separates the hypotheses at roughly 6σ, and eight seeds at roughly 19σ. **The white paper's decisive obligation can be run as a quoted-number test, and the number can be computed from data the paper already has.**

**A methodological catch.** The first version of the estimator paired events with raw partner records. For the Dᵢ, Rᵢ shadow that is harmless. For the flare of §59, whose flag sits on each event's lowest-Born branch, it misplaced the flag onto random branches and over-predicted the lab loss by a factor of nearly two at the highest flare rate (−0.136 quoted against −0.073 actual). The correct product law is P_Y|C ⊗ P_D|C, not P_Y ⊗ P_D. **When records depend on the Born weights, the shuffle has to respect that dependence.**

## 57. Which class is the rebuild?

The same natural-data pass gives F̂ (the stealth rate of Theorem 7) and the midpoint third cumulant K‴(½)/6 of the forecaster's log-likelihood ratio.

| R3, template spread | L/I | F/I | I − L | K‴(½)/6 > 0 |
|---|---|---|---|---|
| 0.45 | 0.92 | 0.91 | +0.0023 ± 0.0039 | 8 of 8 seeds |
| 0.90 | 1.07 | 1.03 | −0.0053 ± 0.0052 | 8 of 8 seeds |
| 1.50 | 1.07 | 1.02 | −0.0087 ± 0.0053 | 2 of 8 seeds |

The reachable world is clearly exclusion-class (L/I 1.05–1.29, cumulant negative in every seed), but the class question matters only under R3, where seizure is possible without a channel.

**Reading.**

- **Boundary, not class.** I − L is within 1.7σ of zero at every fidelity. The forecaster's log-likelihood ratio is faintly right-skewed at low fidelity, but the predicted effect (K‴/6 ≈ 0.001) is far below what three to eight seeds can resolve.
- **Part IX's advantage does not survive contact.** F/I between 0.91 and 1.03 means the stealthiest seizure is detected in about the time it took to earn trust. Mechanism 20 (the score is the alarm) still works; mechanism 20's corollary (distrust is faster) is worth roughly nothing in this world.
- **The cumulant is the forecaster's, not the world's.** K‴ here is computed from the fitted model's own ratio. A misspecified forecaster of an exclusion world can carry an omen-like skew. §58 suggests that is what is happening.

## 58. Smooth shadows rule out

If the rebuild leans omen-side at low fidelity, something in its generator must create rare, strongly ruling-in records. Three candidates were tested by exact quadrature (binary outcome, P(Y = 1 | h) = σ(ℓ₀ + κh), h ~ N(0, 1)), each a structural feature the rebuild has and Part IX's toys did not:

| World | I | L | L/I | F/I |
|---|---|---|---|---|
| Location, linear h, ρ 0.44 | 0.02150 | 0.02245 | 1.044 | 1.022 |
| Location, linear h, ρ 0.9 | 0.09693 | 0.11789 | 1.216 | 1.106 |
| Location, convex e^{0.9h}, ρ 0.44 | 0.01381 | 0.01568 | 1.135 | 1.037 |
| Location, convex e^{1.5h}, ρ 0.9 | 0.03393 | 0.04342 | 1.280 | 1.080 |
| Location, concave tanh h, ρ 0.9 | 0.09572 | 0.10835 | 1.132 | 1.086 |
| Scale \|e^{0.45h} ε\| + noise | 0.02256 | 0.02500 | 1.108 | 1.037 |
| Scale \|e^{1.5h} ε\| + noise | 0.06681 | 0.07615 | 1.140 | 1.069 |
| Born skew ℓ₀ = −3, κ = 3, ρ 0.7 (P(Y=1) = 0.19) | 0.09739 | 0.13115 | 1.347 | 1.212 |
| Born skew ℓ₀ = −5, κ = 3, ρ 0.7 (P(Y=1) = 0.08) | 0.05560 | 0.07442 | 1.338 | 1.262 |

- **Curvature (hypothesis 1, failed).** The rebuild's record spread is exponential in the latent, so a few branches carry very spread-out records. Convex record maps do not produce omens; they make shadows *more* exclusion-like (L/I up to 1.28), and concave maps behave the same way.
- **Scale (hypothesis 2, failed).** In the rebuild the latent sets the *variance* of a branch's record, not its mean. A shadow carried in the variance is still exclusion-class.
- **Rare outcomes (failed).** Making the selected outcome rare under Born does not do it either, at least with a smooth latent.

**Conjecture.** With a continuous, log-concave latent and monotone selection, L ≥ I and F ≥ I. Omens require a **rare discrete component** in the latent, a spike or mixture, so that one rare record value carries most of the information and little of the probability. Every omen in Part X was discrete; every smooth world in Parts IX–XI is an exclusion.

## 59. A flare in the rebuild

**Construction.** Take the R3 rebuild and add a flare: with probability ε per trajectory, the lowest-Born branch at the collapse gets a hidden log-weight boost; a flare fragment flags it with probability 0.9, and flags each branch falsely with probability 0.002. Under do(D), Bob sets the flags from their natural marginal (on each event's lowest-Born branch, at rate ε), independently of the hidden boost. The destination is redrawn post hoc; under R3 that is the same generator, since destinations depend only on Born-at-event and the hidden variables. The forecaster gains a flag feature.

| ε | Boost | Î | L̂ | F̂ | L/I | F/I | K‴(½)/6 | Quoted | Actual do(D) |
|---|---|---|---|---|---|---|---|---|---|
| 0 | 0 | 0.0328 | 0.0251 | 0.0249 | 0.767 | 0.759 | +0.00084 | −0.0251 | −0.0243 ± 0.0047 |
| 0.03 | 2.5 | 0.0331 | 0.0321 | 0.0310 | 0.968 | 0.935 | +0.00181 | −0.0321 | −0.0341 ± 0.0053 |
| 0.03 | 3.5 | 0.0395 | 0.0375 | 0.0350 | 0.950 | 0.886 | +0.00244 | −0.0375 | −0.0400 ± 0.0057 |
| 0.08 | 2.5 | 0.0435 | 0.0425 | 0.0401 | 0.977 | 0.920 | +0.00395 | −0.0425 | −0.0456 ± 0.0058 |
| 0.30 | 2.5 | 0.0880 | 0.0887 | 0.0835 | 1.008 | 0.949 | +0.00759 | −0.0887 | −0.0728 ± 0.0089 |

(Three seeds per row. The ε = 0 row is the plain R3 rebuild on a different seed set from §57; its L/I of 0.77 against §57's 0.92 is a measure of how noisy Î is at three seeds.)

**Detection race** (ε = 0.03, boost 3.5, one seed, resampling the held-out events; b = ln 1000, 400 runs):

| | Rate | b/rate | Mean events |
|---|---|---|---|
| Earn trust | I = 0.0441 | 157 | 143 |
| Detect scramble (score only) | L = 0.0430 | 160 | 152 |
| Detect stealth tilt (two ears) | F = 0.0398 | 174 | 157 |

The stealth gamer thins the flare from 3.3% of events to 2.3%. It does not silence it.

**Reading.**

- **The flare moves the cumulant the right way.** K‴(½) rises with every increase in the flare's rate, and F/I falls below 1 in every flare row. The discrete component does what §58's conjecture says it should.
- **But the smooth shadow dilutes it.** L/I stays between 0.95 and 1.01 because the Dᵢ, Rᵢ shadow carries comparable information and is exclusion-like. A world's class is set by the mix of its shadows, weighted by how much each one informs.
- **The quote still holds with a flare.** Quoted and actual do(D) scores agree within 1σ at the four lower flare rates and differ by 1.8σ at ε = 0.3.
- **Even a strong omen buys a gamer little here.** The stealth seizure outlasts trust by 10%, not by the factor of 2.7 of Part X's pure omen. In the rebuild, a flare is a weakness, not a hole.

## 60. Scorecard, corrections, mechanisms

**Against open problems:**

| From | Question | Answer |
|---|---|---|
| §49, §55 | Run it on the rebuild | Done. Quoted −L̂ matches do(D) within 1.3σ at every fidelity (§56) |
| §55 | Omens in the rebuild | Not natively; the rebuild is at the boundary. A flare fragment pushes it omen-ward, diluted by the smooth shadow (§59) |
| §55 | Characterize F ≥ I | Partial: no smooth Gaussian-latent world tested violates it. Conjecture in §58 |

**Corrections.**

1. **§48, the quoted-in-advance test:** specify the product law as P_Y|C ⊗ P_D|C, and estimate it with partners matched in collapse time and aligned by Born rank. Raw shuffling misestimates L whenever records depend on Born weights.
2. **§47 and §52, as applied to the white paper's world:** the advantage "distrust is learned at least as fast as trust" is roughly a tie in the rebuild (F/I 0.91–1.03), not a margin. It is real in idealized Gaussian and logistic shadows.
3. **§57's own first guess.** The rebuild's faint omen lean is not explained by curvature or by scale; both were tested and both give exclusions (§58).

**For the white paper's next edition.** Quote the R3 do(D) score in advance: compute L̂ from the natural histories already in hand, with the §56 pairing, and publish it before running the intervention. With the rebuild's parameters the quote is about −0.027 nats per event (−0.084 and −0.131 at higher fidelity), against +0.30 if the weight is reachable.

**New mechanism 24. Quote the lab before you enter it.** The cost of trusting a correlate under intervention is computable from observational data alone, provided the shuffle respects whatever the correlate legitimately depends on. A quoted number is a stronger test than a sign.

**New mechanism 25. Smooth shadows rule out; omens are discrete.** A correlate that varies smoothly with a smooth hidden cause is safe in the sense of Part X: distrust comes at least as fast as trust did. The dangerous correlates are rare, discrete flags, and their danger is diluted by whatever smooth correlates sit beside them.

**Setting note.** Part X worried that the Three could be fooled by a seizer who thinned our omens. Part XI narrows the worry. Almost everything they read off us is smooth: how alive a region is, how much structure it makes, how fast it learns. Smooth shadows rule things out, and a moved smooth shadow is caught as fast as it was trusted. The vulnerable readings are the discrete ones: a flare, a first, a single event that announces a rare branch. Even those are diluted by everything smooth around them. A seizer who thins the omens of a world that also hums buys only a little time. The omens to worry about are the ones in a world that has gone quiet, where the flare is all there is left to read.

## 61. Open problems (new)

- **Prove §58's conjecture.** Continuous log-concave latent plus monotone selection implies L ≥ I and F ≥ I? The third-cumulant expansion of §51 suggests the route: show the log-likelihood ratio is left-skewed at the Chernoff midpoint under those conditions.
- **A better forecaster.** Refit the rebuild's destination model with nonlinear features (or the true z-scored latent structure) and check whether the faint positive K‴ at low fidelity disappears. If it does, the boundary in §57 is the model's, not the world's.
- **Mixtures.** For a shadow made of a smooth part and a flare, find the information-weighted rule that sets the class, and the flare share at which F crosses I.
- **Quiet worlds.** The setting note's last sentence is checkable: remove the smooth shadow (template spread 0) and keep the flare. Does the rebuild then show Part X's full reversal?
- **Timing under do(D) with system coherence** and the **unitary-only adversary** (carried from §43).
