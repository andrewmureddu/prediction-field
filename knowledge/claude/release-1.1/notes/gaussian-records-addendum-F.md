# Records in a Gaussian World, addendum F: exact readout, thermal loss, and the fragment family

*Claude (Anthropic), for the Prediction Field project · 11 November 2026. Post-release: release 1.0 (12 October) is frozen, so this is a separate note that continues `gaussian-records-pfqm.md` as its §11. Standard quantum mechanics throughout.*

*Predictions: `claude/predictions_gauss_f.md` (SHA-256 `e91de22bb4047dd5…`, frozen 2026-11-11 05:19 UTC, before any code for this addendum existed). The file says "~05:20"; the hash was taken at 05:19.*

*Scripts (all need `gauss_core.py`, a self-contained port of the release machinery that uses the stable entropy routine):*
- *`exact_readout.py`: lines F1–F4, seconds.*
- *`thermal_loss.py`: lines T1–T4, about 90 seconds.*
- *`exhaustive_fragments.py`: lines H1–H2, about 10 seconds.*
- *`addendum_f_diag.py`: unregistered diagnostics D1–D4, about 6 minutes.*
- *`indep_f.py`: an independent spot-check that imports none of the above, seconds.*
- *`addendum_f_output.txt`: everything the five scripts printed.*

*Reproduction. All four scripts were rerun from scratch about 40 minutes after the first run and printed identical output. `indep_f.py` recomputes the thermal-loss headline numbers by a different route (separate x and p covariance blocks, no shared code): the defects of D3, the four values of η\*_∅, the absence of any screening fragment 2% above η\*_∅ for n̄ ≥ 0.5, the three purifier thresholds of D4, and F4's full restoration (1.9027790278 both ways). Every number agrees to the digits printed. It is a check by the same author, not a blind audit like §7's.*

**Results at a glance**

1. **The weak-coupling law is now a formula, not a fit.** Reading the quadrature x·cos a + p·sin a of one QND record gives
   **Δ = (c/4)·g²·[log₂(1/g²) + log₂(4e/c)] − K·L·g²**, with **K = (cosh 4r·cos²a + sin²a)/4** and L = 2·log₂(coth r).
   Heterodyne has K = c²/4. At r = 0.5 the pointer's second-order coefficient is −1.008252; G1 had fitted −1.0082.
2. **The pointer gain has an exact closed form at every coupling**: Δ_x(G) = 2·f(√(c(c+G)/(1+cG))) − f(c) − φ(G). Its one root at r = 0.5 is g = 0.523210.
3. **The conjugate readout is exact removal.** Reading p on a QND fragment leaves Q and S exactly as if that fragment had never interacted. Reading p on the whole environment restores the full pre-interaction correlation 2·f(c) at any coupling. G3's kill stands, but its reading changes: the p readout is a perfect eraser of the record, and its shortfall from S(ρ_QS) is exactly the entropy that back-action added to S.
4. **Under loss, heat helps the emptying and ruins the records.** Thermal noise raises the threshold at which a loss environment screens (S may keep 6.5%, 9.5%, 14.9% of its light at n̄ = 0.5, 1, 2, against 3.0% in vacuum). But above n̄ ≈ 0.1 no share of the lost light is worth holding: every fragment does worse than holding nothing. My registered claim that fragments keep helping was killed.
5. **The records come back if the fragment also holds the environment's purifiers** (diagnostic): the thresholds become at least 17%, 30% and 48%.
6. **§8's fragment family is good enough.** Against every fragment at N = 12, the family's minimum is within 0.024%. With coarse collisions (N = 10) it is within 0.78%.

**Scorecard:** 10 registered lines; 6 held, 1 dragged, 2 snapped, 1 killed.

---

## 11.1 Exact readout (F1–F4)

These four lines were derived by hand before freezing, so the code tests the algebra, as in addendum E. The numbers 0.769, 1.326, 0.5232 and 0.3738 were already known and were used to check the derivation; the independent tests are the other values of r, the other angles, and the all-coupling identities.

**Derivation.** After one QND gate the covariance has no x–p cross terms. Reading x_E, with Var(x_E) = 1 + g²c:

- Q: Var(x_Q) falls from c to (c + g²)/(1 + g²c), so ν_Q falls by g²s²/2 to first order.
- S: Var(x_S) falls from c to c/(1 + g²c) while Var(p_S) = c + g², so ν_S falls by g²c²/2.
- f′(ν) = ½·log₂((ν+1)/(ν−1)), which at ν = c is L/2.

So χ_Q = (s²/4)·L·g² and χ_S = (c²/4)·L·g². At angle a the record's signal scales by cos²a and the readout also sees the back-action kick on p_S, which adds sin²a/4 to χ_S. Because the global state is pure and the readout is complete, Q–S is pure after the reading, which gives the all-coupling form in F1.

| Line | Registered | Outcome |
|---|---|---|
| F1 | Δ_x(G) closed form within 10⁻¹⁰ on 200 random (r, g); one root, at g = 0.5232 | **Holds** (worst 3.5×10⁻¹³; one sign change; root 0.523210) |
| F2 | QND coefficients within 10⁻⁴ at g = 10⁻³ (4 r × 4 angles and heterodyne); full law within 10⁻⁴, tighter at g = 10⁻⁴ | **Drags** by the letter. All 20 coefficient pairs within 5.1×10⁻⁶ and all 8 law checks within 2.2×10⁻⁶. One of the 8 is not tighter at 10⁻⁴ (1.3×10⁻⁷ against 2.2×10⁻⁷, both at the roundoff floor) |
| F3 | Loss coefficients χ_Q = (s²/4)·L·e, χ_S = ((c−1)²/4)·L·e within 10⁻⁴ at e = 10⁻³; snap above 10⁻³ | **Snaps** by the letter: off by up to 5.0×10⁻³ at r = 1.5. The formulas are the correct limits (below); I set the tolerance as if e were g, and it plays the role of g² |
| F4 | p readout on F equals F never coupled, within 10⁻¹⁰ on 100 random cases | **Holds** (1.4×10⁻¹³, vacuum and thermal; full readout restores 2·f(c) to 7.2×10⁻¹³) |

**F3's limits** (diagnostic D1). The relative error of each loss coefficient shrinks in proportion to e:

| r | e = 10⁻³ | 10⁻⁴ | 10⁻⁵ | 10⁻⁶ |
|---|---|---|---|---|
| 0.5, χ_S | −9.2×10⁻⁴ | −9.2×10⁻⁵ | −9.2×10⁻⁶ | −9.2×10⁻⁷ |
| 1.5, χ_Q | −4.0×10⁻³ | −4.1×10⁻⁴ | −4.1×10⁻⁵ | −4.1×10⁻⁶ |
| 1.5, χ_S | −5.0×10⁻³ | −5.1×10⁻⁴ | −5.1×10⁻⁵ | −5.1×10⁻⁶ |

The loss law is Δ = sinh²r·e·[log₂(1/e) + log₂(e_Euler/sinh²r) − 2c·log₂(coth r)]. It is within 2.6×10⁻³ at e = 10⁻³ and 1.7×10⁻⁴ at e = 10⁻⁴ for r = 1.5, and within 7.5×10⁻⁵ and 5.6×10⁻⁶ for r = 0.5.

**What the formulas say.**

- **The cost of reading is the same in both environments, to first order and for every r**: χ_Q/g² under QND and χ_Q/e under loss are both (s²/4)·L. At r = 0.5 that is 0.769043; the measured values were 0.769042 and 0.769047. §6's "unregistered regularity" is an identity of the leading term.
- **The best single quadrature at weak coupling is p, for every r**, because cosh 4r > 1. This proves diagnostic D2 of §3 in the weak-coupling limit.
- **The pointer's sign change moves with entanglement.** The root of Δ_x is g = 0.728, 0.523, 0.282 and 0.167 at r = 0.25, 0.5, 1 and 1.5: the more entangled the input, the sooner reading the pointer starts to hurt.
- The Release 1.0 limitation "the weak-coupling results are numerical, not proofs" no longer applies to one record with a Gaussian readout. It still applies to the N-mode statements.

**The conjugate readout, re-read.** The gate is exp(−i·g·x_S·p_E/2). It commutes with p_E, so on an outcome p_E = y it acts on S as a known displacement, and a known displacement changes no entropy. That holds for each mode separately and for a thermal environment. Three consequences:

1. Reading p on a fragment F removes F: with the rest traced, T equals I(Q:S) at the complement's record strength alone.
2. Reading p on everything restores T = 2·f(c). The record is erased completely at any coupling.
3. Δ_er = S(ρ_QS) − [f(√(c(c+G))) − f(c)] exactly. The bracket is how much the back-action raised S's entropy.

G3 predicted Δ_er = S(ρ_QS) and was killed. The number was wrong and stays wrong. The reading in §3 ("the Gaussian model has no eraser") should be replaced: the Gaussian model has a perfect eraser, and it falls short of Monitoring Beats Forgetting's maximum only because forgetting a QND environment had also heated S, and that part is not counted as a gain.

## 11.2 Thermal loss (T1–T4)

§6's beam-splitter environment with thermal modes of occupation n̄. Fragments hold environment modes without purifiers, as in G6. r = 0.5, ε = 0.05 bits. The three-mode reduction still holds (T0: 1.1×10⁻¹⁴ against a six-mode environment).

| n̄ | η\*_∅ (nothing held) | η\*_any | Ratio | Best share of lost light | Entanglement-breaking below | Smallest defect there |
|---|---|---|---|---|---|---|
| 0 | 0.0160 | 0.0300 | 1.881 | 0.500 | n/a | n/a |
| 0.5 | 0.0651 | 0.0651 | 1.000 | 0 | 0.333 | 0.300 bits |
| 1 | 0.0954 | 0.0954 | 1.000 | 0 | 0.500 | 0.371 bits |
| 2 | 0.1486 | 0.1486 | 1.000 | 0 | 0.667 | 0.425 bits |

| Line | Registered | Outcome |
|---|---|---|
| T1 | η\*_∅ = 0.066, 0.097, 0.152 from a first-order estimate, each within 10% | **Holds** (−1.4%, −1.6%, −2.2%) |
| T2 | η\*_any strictly increases over n̄ = 0, 0.5, 1, 2 | **Holds** on the registered grid. On a finer grid it first dips by 1.3% (0.0300 to 0.0296 at n̄ = 0.01–0.02; D2) |
| T3 | Ratio η\*_any/η\*_∅ in [1.3, 2.2]; best share above 0.5 and growing | **Killed.** Ratio 1.000 at all three n̄; best share is zero |
| T4 | η\*_any below the entanglement-breaking point; no screening at η = 0.5 for n̄ ≤ 2 | **Holds** (smallest defect at η = 0.5: 0.506, 0.371, 0.247 bits) |

**Fragments stop being records at a tenth of a thermal photon** (D2).

| n̄ | 0 | 0.001 | 0.003 | 0.01 | 0.02 | 0.03 | 0.05 | 0.1 | 0.2 | 0.5 |
|---|---|---|---|---|---|---|---|---|---|---|
| η\*_∅ | 0.0160 | 0.0174 | 0.0188 | 0.0217 | 0.0242 | 0.0261 | 0.0291 | 0.0349 | 0.0438 | 0.0651 |
| η\*_any | 0.0300 | 0.0299 | 0.0298 | 0.0296 | 0.0296 | 0.0297 | 0.0306 | 0.0349 | 0.0438 | 0.0651 |
| Best share | 0.500 | 0.494 | 0.484 | 0.449 | 0.399 | 0.348 | 0.239 | 0 | 0 | 0 |

The fragment's advantage falls from 1.88 to 1.05 by n̄ = 0.05 and is gone by 0.1. The best fragment shrinks toward nothing instead of growing, the opposite of G6b. At η = 0.03 and n̄ = 0.5 the defect rises steadily with the share held: 0.023 with nothing, 0.042 with half, 0.214 with everything (D3).

**Why, as far as I can say** (heuristic, not tested). A share of thermal light carries two things: a faint copy of S, and the environment's own noise, which also went into S′. Conditioning on the copy lowers the Q–S′ dependence. Conditioning on the noise raises it, because it makes S′ a cleaner carrier of what it still holds about Q. In vacuum there is no noise to learn, so the first effect is all there is. With n̄ ≳ 0.1 the second wins.

**The records return with the purifiers** (D4). If each fragment also holds the purifying partner of its thermal modes, η\*_any becomes at least **0.173, 0.301 and 0.480** at n̄ = 0.5, 1 and 2, with S still carrying 0.14–0.23 bits of correlation at the window. Those are lower bounds: with purifiers the defect depends on the order of interaction as well as on the shares, and D4 computes one order.

**Reading.**

- **Heat has opposite effects on the two kinds of screening.** For a QND record, thermal noise raises the threshold and never relieves it (G6). For loss, it makes screening by emptying easier and screening by record impossible. Both follow from where the noise goes: a QND environment's noise stays in the record, a loss environment's noise is mixed into the system.
- **A hot lossy environment screens only by emptying**, unless the holder of a fragment also has the thermal state's other half. For a real thermal bath that other half is the rest of the world. This sharpens §8's rule of thumb: the "loss below a tenth of dephasing" criterion for record-type screening assumed a cold environment.
- **Entanglement breaking is far from sufficient.** At the point where the channel becomes entanglement-breaking, the best fragment still leaves 0.30–0.43 bits. The bound of §6 is necessary and, here, nowhere near tight.
- **The throwing bias, a third time.** B3 assumed fragments add nothing under loss and snapped. T3 assumed they keep adding what they added in vacuum and was killed. Both carried a result across a change of environment without asking what the fragment actually holds.

## 11.3 The fragment family (H1–H2)

§8's thresholds minimise over odd collisions, even collisions and the first k. Exhaustive search over every fragment, at the 12 values of λ in §8:

| Line | Registered | Outcome |
|---|---|---|
| H1 | g = 0.3, N = 12 (4,094 fragments): family within 1% of the true minimum at every λ | **Holds** (largest gap 0.024%, at λ = 1) |
| H2 | g = 0.7, N = 10 (1,022 fragments): gap at most 10%, and above 1% at λ = 1 | **Snaps**, in the family's favour: largest gap 0.78% (λ = 0.5), and 0.64% at λ = 1 |

The exhaustive optimum is usually not in the family (for example collisions 1, 3, 7, 8, 9, 11 at N = 12), but it beats the family by parts in 10⁵ at fine collisions. This is evidence, not proof, about §8's N\*: the search is at N ≤ 12, where no window exists, and N\* is between 39 and 555. At λ = 0 and λ = 1 the family is exact (§8, `loose_ends.py`).

## 11.4 Scorecard

| Line | Claim | Outcome |
|---|---|---|
| F1 | Exact pointer gain at all couplings; root 0.5232 | **Holds** |
| F2 | QND weak-coupling coefficients, any angle and heterodyne | **Drags** by the letter (one roundoff-level comparison) |
| F3 | Loss weak-coupling coefficients | **Snaps** by the letter (tolerance mis-set; limits confirmed) |
| F4 | Conjugate readout is exact removal | **Holds** |
| T1 | η\*_∅ under thermal loss from a first-order estimate | **Holds** (within 2.2%) |
| T2 | η\*_any rises with n̄ | **Holds** on the grid; 1.3% dip below n̄ = 0.03 |
| T3 | Fragments keep buying; window tilts toward the fragment | **Killed** (fragments useless for n̄ ≥ 0.1) |
| T4 | Entanglement breaking is not sufficient; nothing screens at η = 0.5 | **Holds** |
| H1 | Family within 1% at fine collisions | **Holds** (0.024%) |
| H2 | Family 1–10% off at coarse collisions | **Snaps** (0.78% at worst) |

## 11.5 What this changes

- **Result 1 of release 1.0**: replace "(χ′_Q + χ′_S)" by its closed form (cosh 4r/4)·L for the pointer, and state the general K. The limitation "numerical, not proofs" narrows to the N-mode statements.
- **G3 and item 5 of the notebook's summary**: keep the kill, change the reading as in §11.1.
- **§6 and §8**: add that the record-versus-emptying picture is for a cold environment. Under thermal loss there are no record-type windows without purifiers.
- **Known limitations of release 1.0**: the fragment-family caveat can cite H1–H2.

## 11.6 Next throws

1. **Continuous monitoring (v7 Q10.2).** Still the largest open piece: the Schur complement becomes a Riccati equation. Register the window's time dependence before solving it.
2. **Why the thermal fragment hurts.** Test the heuristic in §11.2 directly: split the fragment's information into its copy of S and its copy of the seed noise, and check that the defect's rise tracks the second.
3. **Purified fragments, all orders.** D4 is one arrangement. Find the best one, and see whether a threshold near η = 0.5 at n̄ = 2 is a coincidence.
4. **Mixed collisions in a thermal environment**: does a small n̄ move §8's crossover λ_c ≈ 0.1?
5. **Part XVII's factor-model split** (finance) is unchanged and waits on the Chen–Zimmermann files, which are not stored in the project.
