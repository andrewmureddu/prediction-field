# Part XIII: Quiet Worlds (Phase 0 of the Readers program)

*October 2026. Scores Part XII's P4 and closes §61's "quiet worlds" problem. The smooth shadow is removed from the white-paper rebuild (template spread 0) and §59's flare is kept. Scripts: `claude/quiet_world.py` (sections A–D, fitted forecasters, quote, detection race; about 20 minutes on two cores), `claude/oracle_quiet.py` (the exact Bayes reader; about 6 minutes) and `claude/flare_rarity.py` (an ideal-reader toy; seconds). All three need `claude/controls.py`. Every number here is printed by one of them.*

*One deliberate change from Part XI: 12,000 trajectories per world instead of 3,000, because at ε = 0.01 a 3,000-trajectory test set holds only a handful of flares. The spread-0.45 reference rows were rerun at the same size and with four seeds.*

**Results at a glance**

1. **P4 fails as registered, narrowly, and is not killed.** The exact reader of the quiet world gives L/I = 0.707 and F/I = 0.601 at ε = 0.01, and 0.749 and 0.624 at ε = 0.03. P4 required L/I < 0.7 *and* F/I ≤ 0.6; both are missed by 0.001–0.05. The kill line (F/I ≥ 0.9) is nowhere near. The quiet world is clearly omen-class; it is not as strongly omen-class as predicted.
2. **Part X's full reversal does not happen in a record world.** Part X's pure omen has F/I = 0.375. The quiet rebuild bottoms out near 0.6. Two measured limits: the flare's own construction caps the reversal at about 0.5 even with no noise and a rare outcome, and R3's unreachable bias, which a quiet world cannot read, blurs it from about 0.53–0.57 to 0.60–0.62.
3. **The smooth shadow does dilute, but less than Part XI said.** With the flare on, the humming rebuild (spread 0.45) has F/I 0.77–0.79 at four times Part XI's data, not 0.886. The quiet world's fitted readers get 0.69–0.70.
4. **Silence buys a seizer more time, as Part XI's setting note said.** With the better forecaster, the stealthiest seizure outlasts trust by 39% in the quiet world and by 16% in the humming one.
5. **The quote holds in quiet worlds.** −L̂ from natural data matches the do(D) score within |z| ≤ 0.7 in every flare row, for both forecasters.
6. **P3's kill line is grazed.** P3 named "a lit, humming region with F/I < 0.8" as a kill. The humming-plus-flare rows sit at 0.765 ± 0.038 and 0.793 ± 0.030. The measured races there (16–19% longer than trust) stay below P3's 20% line, so P3 is not dead, but its kill line was drawn at the edge of where humming worlds already sit. Reported as a hit at about 1σ; Phase 3 decides it.

---

## 68. The setup

**Quiet.** With template spread 0, every branch's record spread is e^0 = 1 whatever h is. Dᵢ and Rᵢ are still computed and still fed to the forecaster, but they carry nothing about h. Check, every seed: corr(h, D) between −0.003 and 0.009, and the wild gain of a forecaster without the flare feature is 0.0000 ± 0.0003 nats per event.

**Flare.** Unchanged from §59: with probability ε per event the lowest-Born branch gets a hidden log-weight boost; a fragment flags it with probability 0.9, and flags each branch falsely with probability 0.002.

**Three readers of the same world.**

- **Part XI's forecaster:** conditional logit on log Born, Dᵢ, Rᵢ and the flag as a single feature.
- **Rank-aware forecaster (new):** the flag enters as two learned features, flag on the event's lowest-Born branch and flag elsewhere. The reader is not told where true flags land; it learns two weights.
- **Exact Bayes reader (new, `oracle_quiet.py`):** no fitted model. Per event, it integrates R3's hidden weight out by Monte Carlo (4,000 common draws) and conditions on the flag on the lowest-Born branch. I, L, F and K‴(½) are then exact per event and averaged. This is the world's class, not a forecaster's (§57's caveat).

## 69. The quiet world's class

**Exact reader** (12,000 trajectories; seeds 801 and 1801 agree to the fourth decimal, so only one is shown):

| ε | Boost | I | L | F | L/I | F/I | K‴(½)/6 |
|---|---|---|---|---|---|---|---|
| 0.01 | 3.5 | 0.00515 | 0.00364 | 0.00309 | **0.707** | **0.601** | +0.00137 |
| 0.03 | 3.5 | 0.01614 | 0.01208 | 0.01007 | **0.749** | **0.624** | +0.00371 |
| 0.03 | 2.5 | 0.00748 | 0.00560 | 0.00511 | 0.748 | 0.683 | +0.00179 |
| 0.08 | 3.5 | 0.03988 | 0.03294 | 0.02842 | 0.826 | 0.713 | +0.00651 |
| 0.30 | 2.5 | 0.04631 | 0.04520 | 0.04460 | 0.976 | 0.963 | +0.00109 |

Every row has L < I, F < I and a positive midpoint cumulant. The quiet world is omen-class at every flare rate tested, fading toward the boundary as the flare stops being rare (ε = 0.3).

**Fitted readers** (means over four seeds; ± is the standard error over seeds):

| Spread | ε | Boost | Forecaster | I | Share of exact I | L/I | F/I | K‴ > 0 | Quote | do(D) | z |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 0 | 0.01 | 3.5 | Part XI | 0.00296 | 0.57 | 0.80 ± 0.28 | 0.75 ± 0.26 | 4/4 | −0.0024 | −0.0021 | +0.44 |
| 0 | 0.01 | 3.5 | rank-aware | 0.00512 | 0.99 | 0.79 ± 0.08 | 0.66 ± 0.07 | 4/4 | −0.0040 | −0.0043 | −0.36 |
| 0 | 0.03 | 3.5 | Part XI | 0.01144 | 0.71 | 0.81 ± 0.05 | 0.70 ± 0.05 | 4/4 | −0.0092 | −0.0089 | +0.30 |
| 0 | 0.03 | 3.5 | rank-aware | 0.01400 | 0.87 | 0.85 ± 0.05 | 0.69 ± 0.03 | 4/4 | −0.0119 | −0.0121 | −0.17 |
| 0 | 0.08 | 3.5 | Part XI | 0.03607 | 0.90 | 0.82 ± 0.09 | 0.69 ± 0.07 | 4/4 | −0.0295 | −0.0284 | +0.51 |
| 0 | 0.08 | 3.5 | rank-aware | 0.03931 | 0.99 | 0.83 ± 0.06 | 0.69 ± 0.05 | 4/4 | −0.0325 | −0.0316 | +0.43 |
| 0.45 | 0.03 | 3.5 | Part XI | 0.04387 | — | 0.83 ± 0.03 | 0.79 ± 0.03 | 4/4 | −0.0363 | −0.0362 | +0.08 |
| 0.45 | 0.03 | 3.5 | rank-aware | 0.04746 | — | 0.82 ± 0.04 | 0.77 ± 0.04 | 4/4 | −0.0387 | −0.0370 | +0.68 |
| 0.45 | 0 | 0 | Part XI | 0.03042 | — | 0.90 ± 0.09 | 0.89 ± 0.09 | 4/4 | −0.0274 | −0.0257 | +0.81 |

(No exact share is given for spread 0.45: the exact reader there would also need the posterior over h from the smooth records, which `oracle_quiet.py` does not compute. The ε = 0.03, boost 2.5 quiet row is in the script output; its I is too small at four seeds for a useful ratio.)

**Reading.**

- **Both fitted readers see the omen; neither sees all of it.** Fitted F/I sits at 0.66–0.75 against the exact 0.60–0.62. The rank-aware reader recovers 87–99% of the exact information; Part XI's single-flag reader recovers 57–90%, because it boosts any flagged branch, false flags included.
- **The gradient P3 needs is there at its endpoints.** F/I runs from 0.89 (humming, no flare) to 0.77–0.79 (humming with a flare) to 0.69 (quiet, fitted) to 0.60 (quiet, exact). Silence moves a world toward omens.
- **Correction to §59.** At ε = 0.03, boost 3.5, spread 0.45, Part XI reported F/I = 0.886 from three seeds at 3,000 trajectories. At four seeds and 12,000 trajectories it is 0.79 ± 0.03 (Part XI's forecaster). The humming rebuild with a flare is more omen-ward than Part XI said.

## 70. Why the reversal stops near 0.6

Part X's pure omen (ε = 0.01, p₀ = 0.01, ringing makes the rare outcome a coin flip) has L/I = 0.477 and F/I = 0.375; `quiet_world.py` section C reproduces both. The quiet rebuild stops near 0.6 for three measured reasons.

**1. The flare's own design.** `flare_rarity.py` strips the world down to the flare alone, with a fixed prior p₀ on the flagged outcome, ε = 0.03, boost 3.5:

| p₀ | 0.30 | 0.15 | 0.10 | 0.05 | 0.02 | 0.01 | 0.005 |
|---|---|---|---|---|---|---|---|
| L/I | 1.280 | 0.974 | 0.843 | 0.689 | 0.583 | 0.547 | 0.529 |
| F/I | 0.854 | 0.653 | 0.590 | 0.534 | 0.511 | 0.508 | 0.509 |

F/I flattens at about 0.51 however rare the outcome. A boost of 3.5 lifts the odds about 33-fold, so a flagged outcome of prior 0.01 rises only to about 0.25, where Part X's ringing took it to 0.5. Removing false flags does not change this (0.498 at p₀ = 0.01).

**2. The rarity actually on offer.** The lowest-Born branch at the event has median weight 0.055 (quartiles 0.026 and 0.098). The toy at the real distribution of p₀ gives F/I = 0.528 (ε = 0.01) and 0.565 (ε = 0.03).

**3. The hand nobody can read.** The exact reader with R3's hidden bias switched off reproduces the toy: F/I = 0.528 and 0.565. Switched on, it gives 0.601 and 0.624. In a quiet world R3's weight is pure unreadable noise on every branch, and that noise blurs the flare's ruling-in.

So the quiet rebuild sits about 0.1 above the flare's own floor. The unreadable bias accounts for most of that gap, and the flare's design accounts for the rest of the distance to Part X.

## 71. The race

Detection race, ε = 0.03, boost 3.5, seed 0, b = ln 1000, 400 runs (mean events to threshold):

| World | Forecaster | Earn trust | Detect scramble | Detect stealth tilt | Stealth / trust | Flare rate: natural → under stealth |
|---|---|---|---|---|---|---|
| Quiet | Part XI | 757 | 824 | 961 | 1.27 | 2.97% → 2.35% |
| Quiet | rank-aware | 596 | 651 | 829 | **1.39** | 2.97% → 2.22% |
| Humming | Part XI | 155 | 179 | 185 | 1.19 | 3.46% → 2.86% |
| Humming | rank-aware | 143 | 158 | 165 | **1.16** | 3.46% → 2.60% |

In the quiet world the stealth gamer thins the flare by a quarter and is caught 39% later than trust was earned. In the humming world, with the same flare, it is caught 16% later. Part X's pure omen gave a factor of 2.7.

Two notes. The better reader is fooled for proportionally longer in the quiet world (1.39 against 1.27), because it trusts the flare more precisely. It is also faster at everything in absolute terms. And trust itself takes four to five times longer to earn in the quiet world, since there is less to read.

## 72. Scorecard

**Against Part XII's registered predictions:**

| Prediction | Registered | Outcome |
|---|---|---|
| P4 | Quiet rebuild: L/I < 0.7 and F/I ≤ 0.6 (ε 0.01–0.03, boost 3.5). Kill: F/I ≥ 0.9 | **Failed, narrowly; not killed.** Exact: 0.707 / 0.601 and 0.749 / 0.624 |
| P3 kill line | "A lit, humming region with F/I < 0.8 under the rebuild's record model" | **Grazed at about 1σ**: 0.765 ± 0.038 and 0.793 ± 0.030 with a flare. Measured stealth/trust there is 1.16–1.19, under P3's 20% line. Left for Phase 3 |
| Phase 0 gate | Quiet worlds must be omen-class for Phase 3 to be posed | **Passed.** Omen-class at every ε tested; quiet stealth/trust 1.27–1.39 crosses P3's 20% line, humming 1.16–1.19 does not |

**Against §61:**

| Question | Answer |
|---|---|
| Quiet worlds: does removing the smooth shadow give Part X's full reversal? | No. It gives a clear omen (F/I ≈ 0.6) but not the full reversal (0.375). The limits are the flare's design and R3's unreadable bias (§70) |
| A better forecaster: is §57's boundary the model's? | Partly answered for the flare. A rank-aware forecaster recovers nearly all of the exact information and moves F/I toward the exact value. In this world misfit made the omen look weaker, not stronger |

**Corrections.**

1. **§59, ε = 0.03, boost 3.5:** F/I is 0.79 ± 0.03 at four seeds and 12,000 trajectories, not 0.886.
2. **§59's reading "the smooth shadow dilutes it":** true, but the dilution is about 0.1 in F/I between humming and quiet fitted readers, not the difference between an omen and a boundary.
3. **Part XII §64, P3:** its first kill criterion should have been stated on the measured race (stealth/trust above 1.2) rather than on F/I < 0.8. That is recorded here, not edited into Part XII.

**New mechanism 26. Silence sharpens omens, up to a floor.** Removing the smooth shadow turns a boundary world into an omen world, but a record-based omen cannot fall below the floor set by how hard its flag lifts the rare outcome, and noise nobody can read raises that floor.

**New mechanism 27. The unreachable hand blurs its own omens.** R3's hidden weight, which no one inside the geometry can operate on, also blurs the shadows that would announce rare outcomes. Unreachability protects the hand twice: it cannot be pulled, and its rarest signs are harder to forge undetected.

## 73. What this means for Phase 3

- **P3 can be posed.** Quiet worlds are omen worlds, and the quiet stealth window (1.27–1.39 times trust) crosses the 20% line while the humming one (1.16–1.19) does not. The (s, ε) plane therefore has a non-empty stealth region for P3(ii) to locate.
- **The stealth window is modest.** Phase 3 should expect a seizer's advantage of tens of percent in quiet regions, not Part X's factor of 2.7. That makes the omen trap easier to confirm: a small window has to fit inside the extinction window.
- **Use the rank-aware forecaster.** It is what an obsessive reader would converge on, and it is the one closest to the exact reader.
- **P3's kill test needs more seeds.** Run the humming-plus-flare race at eight seeds before Phase 3 starts, so that the grazed kill line is settled by the race it should have been stated on.

**Setting note.** Part XI said the omens to worry about are the ones in a world that has gone quiet. Part XIII agrees and puts a number on it. In a quiet world a thinned flare buys a seizer about 40% more time than it took the watchers to learn to trust it; in a humming one, about 15%. Neither is the near-threefold window of a pure omen. The reason is the hand itself: the weight nobody can reach is noise to anyone reading a quiet world, and that noise smears the very omens a seizer would want to forge. The Three are safest where we are loudest. Where we go quiet they are exposed, but not helpless: the hand that makes the omens is also what keeps them from being forged cleanly.
