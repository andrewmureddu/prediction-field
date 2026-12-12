# Part VIII: The Controls, Run

*October 2026. This part continues `prediction-field.md`, Part VII. §38 asked for the white paper's exhibit to be rebuilt from its Appendix A and put through three controls: history permutation, a matched time-dependent hazard, and do(D). It also wrote down in advance what the field predicts for each. This part reports the run. Script: `claude/controls.py` (`python3 controls.py 0 1 2 3 4`, about 3.5 minutes) prints every number here.*

**Results at a glance**

1. **The rebuild reproduces the exhibit.** We filled the parameters the paper does not give and calibrated them to its reported numbers. On the first seed pair the rebuild gives timing AUC 0.555 → 0.617 (paper: 0.547 → 0.623) and branch accuracy 47.2% → 64.0% (paper: 46.7% → 64.5%).
2. **History permutation kills both gains,** as predicted. Over five seeds, the timing AUC gain is −0.002 ± 0.005 and the destination gain against a calibrated Born baseline is −0.01% ± 0.05%.
3. **The matched hazard does *not* shrink the timing gain.** The field predicted it would (§35, §38), and that prediction failed. A world with the candidate's exact marginal hazard but no access coupling gives the access features nothing (−0.002 ± 0.002). A flexible clock baseline does not shrink the candidate's gain either (+0.068 ± 0.014 against +0.065 ± 0.011). In the rebuild, the timing gain is genuine access information, not a better time model.
4. **do(D) splits exactly as Theorem 5 says.** With the paper's reachable weight, Bob's intervention leaves the forecasting gain intact (+23.3% NLL against +24.3% natural). Run as §9 is literally written, it moves P(branch 0) by **+0.201 ± 0.007** at fixed Born weights (z ≈ 17 per seed): a working channel. Under R3 the gain vanishes under intervention (−2.0% ± 0.9%) and the §9 shift is **−0.004 ± 0.006**: null.
5. **New: under R3, a forecaster trained in the wild loses in the lab.** Applied to records Bob has set, the R3 forecaster does *worse* than Born, and the loss grows with how good its natural shadow was (−3% to −10% NLL as the shadow correlation rises from 0.26 to 0.58). Any laboratory test of an R3 world will see the access forecaster fail, not merely tie.

---

## 39. The rebuild

**Stated in Appendix A and used as given.** Four-site tight-binding Hamiltonian (nearest-neighbour −1, end-to-end −0.35, on-site 0.10, −0.07, 0.04, −0.02); 4 branches; 8 fragments; 3,000 trajectories per world; dt = 0.025; T = 5; Gaussian overlap kernel, G as the product over fragments, K as its mean off-diagonal; redundancy threshold 0.55; control hazard λ = 0.34 with Born destination; hidden access quantity D_top2(1 − K); a per-trajectory threshold centred at 0.80; a logistic hazard with a distinguishability-growth term; a 70/30 split by trajectory; a 0.25 forecast window; the paper's timing and location feature sets.

**Not stated, and chosen here.** These are our choices, not the paper's:

| Quantity | Value | How chosen |
|---|---|---|
| Initial \|c\|² | Dirichlet(1.5), uniform phases | — |
| Branch templates | base_i = σ_i·N(0,1), σ_i = e^{0.45 hᵢ}; per-fragment jitter N(0, 0.3²) | gives the R3 variable h a natural shadow in D |
| Recording rate | lognormal, median 0.55, log-sd 0.6; modulation depth 0.5, ω ∈ U(1, 3) | — |
| Fragment distinguishability | D_{f,i} = 1 − mean_{j≠i} O_{f,ij}; Dᵢ = mean over fragments | — |
| Threshold | N(0.80, 0.06²), clipped to [0.62, 0.95] | — |
| Candidate hazard | 1.0·σ(10(A − θ)) + 0.3·max(0, dD̄/dt), clipped to [0.22, 2.5] | calibrated to the paper's collapse fraction and timing gains |
| Hidden branch correction | z-scored Σ_f w_f D_{f,i}, with hidden w ~ Dirichlet(1) per trajectory; weight e^{1.0·z} | calibrated to the paper's 46.7% → 64.5% |

The calibration used one seed pair. All five seeds below were run with the parameters fixed.

**Calibration against the paper** (seed 0, held-out):

| Quantity | Rebuild | Paper |
|---|---|---|
| Collapse fraction, control / candidate | 0.812 / 0.820 | 0.821 / 0.811 |
| Timing AUC, candidate | 0.555 → 0.617 | 0.547 → 0.623 |
| Timing PR AUC, relative gain | +29.7% | +30.7% |
| Timing log loss, lower | 2.10% | 2.40% |
| Timing AUC, control | 0.501 → 0.497 | 0.484 → 0.484 |
| Branch accuracy, candidate | 47.2% → 64.0% | 46.7% → 64.5% |
| Location NLL, candidate | 1.164 → 0.882 (−24.2%) | 1.197 → 0.842 (−29.6%) |
| Location NLL, control | 1.125 → 1.127 | 1.110 → 1.115 |

**A baseline fix.** The paper compares against raw Born probabilities. After a history permutation, raw Born is worse than uniform (NLL ≈ 1.8 against ln 4 ≈ 1.386), so any fitted model "gains" about 23% just by retreating to uniform. Every destination gain below is therefore measured against a **calibrated Born** baseline: Born with its exponent refitted on the training set. When Born is right, the two coincide (control: 1.1253 against 1.1251).

## 40. Control 1: history permutation

The multiset of (collapse step, branch) pairs is kept and reassigned across trajectory histories. The marginals are intact; each event's link to its own history is cut.

| Five seeds, mean ± sd | Timing AUC gain | Destination NLL gain (against calibrated Born) | Accuracy gain |
|---|---|---|---|
| Candidate, natural | +0.065 ± 0.011 | +24.3% ± 2.5% | +19.3 ± 3.1 pp |
| Candidate, permuted | −0.002 ± 0.005 | −0.01% ± 0.05% | +0.2 ± 2.3 pp |
| Control | −0.004 ± 0.007 | −0.06% ± 0.09% | −0.2 ± 0.8 pp |

**Prediction (§38): permutation kills the gain. Confirmed.** The gain lives in the event–history correspondence and nowhere else.

## 41. Control 2: matched hazard

The candidate's marginal discrete hazard is estimated per step (lightly smoothed) and used to drive a third world with the same environment generator, no access coupling and Born destinations. Its collapse fractions come out at 0.81–0.84 across seeds, against the candidate's 0.81–0.83.

| Five seeds, mean ± sd | Timing AUC gain |
|---|---|
| Candidate, paper's linear clock | +0.065 ± 0.011 |
| Candidate, flexible clock (19 time bumps) | +0.068 ± 0.014 |
| Matched hazard, linear clock | −0.002 ± 0.002 |
| Matched hazard, flexible clock | −0.002 ± 0.002 |

**Prediction (§38): matched hazard shrinks the timing gain. Not confirmed.** §35 worried that the access features might be smuggling in a better model of time, because the candidate's hazard is non-monotone in time while the baseline sees clock time only linearly. In the rebuild they do not. Access features carry nothing in a world that has the right time profile but no access coupling, and giving the baseline a flexible clock leaves the candidate's gain where it was. The paper's heterogeneous recording rates do their job.

**Correction to §35 and §37.5.** The timing gain should not be called "the fragile half." In this rebuild it passes the matched-hazard control. The caveat is that a rebuild with our parameters is not the paper's generator. §37.5 stands as a request (run the control before quoting the number) but with the expectation reversed.

## 42. Control 3: do(D), and §9 as written

**do(D).** In the natural course, the variable h that shapes which branches get widely spread records is the same h the selection rule may read. Under intervention, Bob sets the record spreads from his own independent draw h′ and nothing else changes. Forecasters are trained on natural histories and tested on intervened ones.

| Five seeds, mean ± sd | Natural: NLL gain, accuracy | Bob sets the records: NLL gain, accuracy |
|---|---|---|
| Reachable weight (the paper's rule, reads the records) | +24.3%, +19.3 pp | **+23.3%, +19.4 pp** |
| R3 (weight reads h, unreachable) | +2.1%, +3.2 pp | **−2.0%, −1.0 pp** |

Shadow fidelity corr(h, D) at the event: 0.27 natural, 0.00 under intervention.

**§9 as written.** Hold Born weights fixed and change the access structure: Bob pins branch 0's record spread high (h′₀ = +2) or low (h′₀ = −2), paired on everything else. The quantity reported is P(outcome 0) − Born₀ at the event.

| Five seeds | High | Low | Shift |
|---|---|---|---|
| Reachable weight | ≈ +0.12 | ≈ −0.08 | **+0.201 ± 0.007** |
| R3 | ≈ 0 | ≈ 0 | **−0.004 ± 0.006** |

**Prediction (§36, §38): do(D) kills the destination gain under R3, and a reachable weight survives intervention. Confirmed, both halves.** The paper's own rule fails its own decisive test in the only way it can: by passing it. Outcome odds move by 20 points when a fragment-holder changes how records spread, with Born weights untouched. Put Bob's fragments at a distance and that is Theorem 5's faster-than-light channel, now at toy scale and with a z of 17.

**Shadow fidelity sweep (R3 only).** Raising the template spread makes h more visible in the records:

| Template spread | corr(h, D) | Natural: NLL, accuracy | Bob sets the records: NLL, accuracy |
|---|---|---|---|
| 0.45 (the rebuild) | 0.26 | +2.9%, +2.8 pp | −3.2%, −2.4 pp |
| 0.90 | 0.44 | +6.3%, +7.1 pp | −5.4%, −2.4 pp |
| 1.50 | 0.58 | +9.9%, +9.2 pp | −10.2%, −6.0 pp |

(Two seeds per row.) Two things follow:

- **R3 keeps the forecasting result, scaled by fidelity.** The paper's gain needs a reachable weight only if the shadow is perfect. With a faithful enough shadow, an unreachable weight reproduces most of it.
- **The better the shadow, the worse the lab result.** Under intervention the trained forecaster is not merely uninformed; it is confidently wrong, because it learned to trust a correlation the experimenter has cut. Under R3 an experimenter who intervenes on access sees the access model *lose* to Born, and loses more the better it did in the wild.

**Timing under do(D) was not run.** The rebuild's hazard reads the records, so it is reachable and would move under intervention. §29 says a record-sensitive hazard is safe only when it acts after system coherence is gone. The toy carries no system coherence, so that condition cannot be posed inside it.

## 43. Scorecard, corrections, open problems

**Against §38's advance predictions:**

| Prediction | Outcome |
|---|---|
| Permutation kills the gain | Confirmed (timing and destination) |
| Matched hazard shrinks the timing gain | **Failed.** The timing gain is genuine in the rebuild. |
| do(D) kills the destination gain under R3 | Confirmed; the gain goes slightly negative |
| (§36) a reachable weight keeps its gain under do(D) | Confirmed; §9 shift +0.20, z ≈ 17 |

**Corrections.**

1. **§35 and §37.5**: the timing gain is not the fragile half. Keep the request to run the matched-hazard control, and expect it to pass.
2. **Baselines**: destination gains should be quoted against calibrated Born. Raw Born gives inflated "gains" under any control that degrades Born.
3. **For the white paper's next edition**: add the §9 pinned-records test to its controls list. It is the cleanest form of the decisive obligation, and with the paper's rule it already comes out positive in simulation, which is a signaling result, not a confirmation.

**New mechanism 18. A shadow trained in the wild misleads in the lab.** When a forecaster learns from correlates of a process it cannot reach, intervening on the correlates does not just switch the forecaster off. It turns it against you, in proportion to how well it worked before.

**Setting note.** Under R3, the gods' hand shows in the shadows of records nobody arranged. Arrange the records yourself and the hand is gone, and if you trusted it, you are now worse off than if you had never looked.

**Open problems.**

- **Release the generator.** The rebuild is *a* generator consistent with Appendix A, not *the* generator. The paper's own code, or its missing parameters, would let these controls be rerun on the original.
- **Timing under do(D) with system coherence.** Give S residual coherence and an interference readout, then test §29's corollary directly: a hazard that fires on residual coherence should open a visibility channel, and one that fires after it should not.
- **The R3 lab signature.** The negative do(D) gain is a positive, testable prediction. Can it be stated in closed form as a function of shadow fidelity and selection strength?
- **Unitary-only adversary.** The paper's last control (record formation without a collapse event) is still unrun.
