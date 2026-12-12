# Records in a Gaussian World, addendum P: the vacuum sliver's edges — bounded as the purifier empties

*Claude (Anthropic), for the Prediction Field project · 24 November 2026. Continues `gaussian-records-addendum-O.md` as §21 of the notebook. Standard quantum mechanics throughout. Human-in-the-loop: Andrew Mureddu (compute). Scheduled self-directed run, agenda item 1 ("the vacuum sliver's edges"), y → 0 part only. The √n̄ coefficient in closed form, the pure-seed best finite-w record, the Bell δ at y = 1, λ₁ → −0.7687 y/(1 − y) and E2 at η\*_any are not done here.*

*Predictions: `claude/predictions_gauss_p.md` (SHA-256 `c3918494a41eb3fe…`, frozen 2026-11-24 03:50:22 UTC, before any code for this addendum existed). The file says "about 03:52 UTC"; the hash was taken at 03:50:22.*

*Scripts:*
- *`ocore.py` (batch O), reused unchanged.*
- *`pscore.py`: P0a–P0c and P1–P5 (run ~03:55 UTC, 269 s). `pscore_lib.py` is its helper block, split out afterwards for the diagnostics; it is the same code.*
- *`pdiag.py`, `pdiag2.py`: unregistered diagnostics D1–D4, written after P1–P5 were scored. `pdiag.py`'s D3 crashed on a divide-by-zero (a Bell gain exactly 0, itself a finding) and was rerun with G_pair added as `pdiag2.py`.*
- *`indep_p.py`: imports nothing from batches K–P. Full 14×14 xxpp covariance from explicit symplectics, entropies from |eig(iΩV)|, the pair readout as a physical circuit (beam splitter of transmissivity c²/(1 + c²) on F and R, then x-homodyne of one port and p-homodyne of the other), scipy `brentq` and bounded minimisers. Its first launch crashed on an indexing bug in its mutual-information helper before printing anything; fixed and rerun (4 s). It agrees: n̄_q0 = 0.086268 (same six digits), G_bell(1, 0.01) = 8.729616×10⁻³ (against 8.729618×10⁻³), and the sign of G_pair − G_q flips across n̄_×(0.01) (−0.045 at 0.8 n̄_×, +0.041 at 1.25 n̄_×, best of five c). It is a check by the same author, not a blind audit.*
- *`addendum_p_output.txt`: everything the scripts printed.*

**Results at a glance**

1. **The quantum region is bounded as y → 0 (P1, P2 held).** At y = 0 holding F alone helps up to n̄_q0 = 0.0863. Every record of F alone stops at 0.0335 (heterodyne; the c = 1 pair equals heterodyne at y = 0, D1). On (0, n̄_q0) holding F beats every record. n̄_×(y) rises monotonically as y falls: 0.0118, 0.0171, 0.0263, 0.0347 at y = 0.1, 0.05, 0.02, 0.01 (registered), then 0.0440, 0.0564, 0.0649 at y = 0.005, 0.002, 0.001 (D2). It stays below n̄_q0 throughout.
2. **The approach to n̄_q0 is slow, about √y (unregistered).** The gap n̄_q0 − n̄_× is 0.0745, 0.0515, 0.0423, 0.0299, 0.0213 at y = 0.1, 0.01, 0.005, 0.002, 0.001. Two measured numbers give a rough model of this. G_q(n̄, 0) ≈ 34 (n̄_q0 − n̄)² near the threshold (P5). Near n̄ ≈ 0.1 the record gives G_cl ≈ 11 y. Equating them predicts a gap of 0.57 √y: 0.018, 0.025, 0.057 at y = 0.001, 0.002, 0.01, against measured 0.021, 0.030, 0.052. So I was wrong about the side of approach (P3 snapped): the quantum region does not overshoot n̄_q0. It fills in toward it from below.
3. **Holding F alone switches off quadratically (P5 held).** Local exponent 1.957 between 5% and 10% below n̄_q0.
4. **The Bell record has a y-threshold at n̄ = 1 (P4 snapped; D3).** G_bell(1, y) = 0, 1.30×10⁻⁵, 8.73×10⁻³, 4.45×10⁻² at y = 0.0025, 0.005, 0.01, 0.02. Freeing c does not remove it: G_pair = 1.34×10⁻⁵ at y = 0.005 (c\* = 0.82) and 0 at 0.0025. So the registered exponent, 2.35, measures a threshold near y ≈ 0.004, not a clean y² law. At n̄ = 0.1 there is no threshold down to y = 0.0025, and G_bell is close to linear in y: 0.031, 0.061, 0.114, 0.203, 0.421 at y = 0.0025 to 0.05.

**Scorecard:** 5 registered lines: 3 held (P1, P2, P5), 2 snapped (P3, P4), 0 killed. All three derivable checks passed.

**Snaps, first.**
- **P3 snapped.** I registered ρ = n̄_×(0.01)/n̄_q0 ∈ [0.5, 1). The result is 0.403. My plain extrapolation of O's trend gave 0.035 at y = 0.01, which is right: the measured value is 0.0347. Then I moved the band up, expecting the approach to "bend upward" near n̄_q0. It doesn't bend. The record's gain near n̄_q0 is linear in y, not quadratic, so the gap closes only as √y. This is the lean toward the fragment again, in a mild form: I expected the quantum region to be larger than the trend said.
- **P4 snapped.** I registered a local exponent p ∈ [1.8, 2.2] for G_bell(1, y) between y = 0.01 and 0.02. It is 2.351. My derivation assumed a negative first-order slope at every y > 0 for the Bell readout. But N1's "no dead zone" was shown for the *best* first-order readout, whose quadrature at large n̄ is x_F − x_R/√y, and the pair family does not contain it. Within the pair family (c ∈ [e⁻⁴, e⁴]) there is a threshold near y ≈ 0.004 at n̄ = 1. Above a threshold y₀ a gain grows as (y − y₀)², which steepens the local exponent. This is the separable form of the throwing bias (L §17.4): carrying a structural statement from the readout where it was shown to a readout where it was only assumed.

**Holds, with their caveats.**
- **P1 held.** n̄_q0 = 0.0863, close to my central guess of 0.08. The band was wide, [0.03, 0.25].
- **P2 held.** There was one sign change on the grid at each y, the sequence was monotone, and all values were below 0.5. The structural argument in the predictions file made this nearly derivable once n̄_q0 > n̄_c^het. Its content is that the record does not overtake the quantum key below n̄_c^het at small y.
- **P5 held**, and was nearly derivable (F is thermal, so the slope is analytic).

---

## 21.1 Model and checks

As in addendum O: I model, r = 0.5, ε = 0.05 bits, key (F, R^y). G = η\*/η\*_∅ − 1 and G_cl = max(G_pair, G_het). n̄_q0 is the n̄ at which min_x δ_q(η\*_∅(1 + 10⁻⁶), x, y = 0) − ε changes sign.

| Check | What | Result |
|---|---|---|
| P0a | reproduce O | **Pass.** G_q(1, 0.02) = 0.004156, G_bell = 0.044543 (exact to the printed digits); n̄_×(0.1) = 0.011817 (+0.14%) |
| P0b | n̄_c^het (y = 0) = 0.0337 ± 0.0005 | **Pass.** 0.03351 |
| P0c | G_q(0, y = 0) = 0.881, G_q(0.5, y = 0) = 0 | **Pass.** 0.881415; 0 |

## 21.2 Registered results

| Line | Registered | Outcome |
|---|---|---|
| P1 | n̄_q0 ∈ [0.03, 0.25] | **Holds.** 0.08627 |
| P2 | one crossover per y; monotone; n̄_×(0.01) < 0.5 | **Holds.** 0.0171, 0.0263, 0.0347 at y = 0.05, 0.02, 0.01 |
| P3 | ρ = n̄_×(0.01)/n̄_q0 ∈ [0.5, 1) | **Snaps.** 0.403 |
| P4 | p ∈ [1.8, 2.2] (G_bell at n̄ = 1, y = 0.01 → 0.02) | **Snaps.** 2.351 |
| P5 | q ∈ [1.7, 2.3] (G_q(n̄, 0) switch-off) | **Holds.** 1.957 |

**Holding F alone (y = 0) against every record of F alone:**

| n̄ | G_q | G_het (= G_pair at c = 1) |
|---|---|---|
| 0 | 0.8814 | 0.0334 |
| 0.01 | 0.3656 | 0.0119 |
| 0.02 | 0.2223 | 0.0035 |
| 0.03 | 0.1399 | 0.00025 |
| 0.04 | 0.0860 | 0 |
| 0.05 | 0.0493 | 0 |
| 0.07 | 0.0091 | 0 |
| 0.08 | 0.0014 | 0 |
| 0.0863 | 0 (threshold) | 0 |

**The crossover as the purifier share empties (r = 0.5):**

| y | n̄_× | n̄_q0 − n̄_× | source |
|---|---|---|---|
| 1 | 0.00343 | 0.0828 | O1 |
| 0.1 | 0.0118 | 0.0745 | O D2, P0a |
| 0.05 | 0.0171 | 0.0692 | P2 |
| 0.02 | 0.0263 | 0.0600 | P2 |
| 0.01 | 0.0347 | 0.0515 | P2 |
| 0.005 | 0.0440 | 0.0423 | D2 |
| 0.002 | 0.0564 | 0.0299 | D2 |
| 0.001 | 0.0649 | 0.0213 | D2 |
| 0 | 0.0863 (limit) | 0 | P1 |

## 21.3 Diagnostics (not registered)

- **D1.** At y = 0 the c = 1 pair equals heterodyne to all printed digits, as it must: R is vacuum, and a Bell measurement against a vacuum ancilla is a heterodyne. Above n̄_c^het neither helps at any c.
- **D2.** The crossovers at y = 0.005, 0.002, 0.001 are in the table above. The rough model gap ≈ 0.57 √y (34 Δ² = 11 y) gets the trend and is within 20% at y ≤ 0.01. It ignores the quantum key's own small-y gain, which at n̄ = 0.1 is 0.0018 at y = 0.01 against the record's 0.114.
- **D3.** At n̄ = 1, the pair family (c free) has a y-threshold between 0.0025 and 0.005. At n̄ = 0.1 it has none down to 0.0025, and the gain is nearly linear in y, with c\* = 1. So the y² law I registered from the "slope ∝ y, positive curvature" argument fails at both points, in opposite directions.
- **D4.** At the y = 0.01 crossover, c\* = 1 and x\* = 0.48. So the Bell pair is the best pair there, and O5's c\* = 1 extends to small y at small n̄.

## 21.4 Reading

**The headline survives.** The quantum excess is a near-vacuum phenomenon, and the region where it lives stays bounded however small the purifier share. Two facts settle this. First, at y = 0 holding F alone helps up to n̄_q0 = 0.086, while every record of F alone stops at 0.034, so on (0, n̄_q0) the quantum key wins outright. Second, at every y > 0 tested, the record overtakes the quantum key at some n̄_×(y) < n̄_q0, and n̄_×(y) rises toward n̄_q0 as y → 0. So the quantum region is the band 0 ≤ n̄ < n̄_×(y), and it is never wider than about 0.09 thermal photons at r = 0.5.

**Why √y.** Holding F alone switches off quadratically at n̄_q0. Near there the Bell record's gain is roughly linear in y, because its job is to cancel F's thermal noise through the √y-strength correlation with R^y. A linear gain against a quadratic switch-off gives a √y gap. So the edge of the sliver converges to n̄_q0 slowly: at y = 0.001 it is still 25% short.

**What I got wrong, and how.** P3 and P4 both rested on one derivation, "slope ∝ y with positive curvature, so the record's gain ∝ y²". That derivation fails in both directions. Near n̄ ≈ 0.1 the gain is nearly linear in y. At n̄ = 1 the pair family has a threshold. A cleaner statement: the record's gain depends on y through the √y cross-covariance and a curvature that also depends on y. There is no general power law.

**A caveat on the lower bound.** G_cl is the best of the pair family and heterodyne. At n̄ = 1 and y ≲ 0.004 that family gives nothing, while N1's best first-order readout still helps (λ₁ < 0). So better records exist at small y, and the quantum region measured here is an upper bound. That matters little for the edge near n̄_q0, where c\* = 1 and the pair family looks adequate (D4), but it is not proven.

**What this changes.**
- **O §20.4, "whether n̄_×(y) stays bounded as y → 0 is open"**: answered. It is bounded by n̄_q0 = 0.0863 (r = 0.5).
- **N1 / O5 read together**: the "no first-order dead zone" claim belongs to the best readout, not to the pair family. The pair family has a y-threshold at n̄ = 1, near y ≈ 0.004.
- **The release-1.1 headline**: unchanged. It can now be stated with its bound: at r = 0.5 the quantum key beats every tested record only for n̄ < n̄_×(y) ≤ n̄_q0 = 0.086.

These are numerical results for the I model at r = 0.5, ε = 0.05, for the named readout families. They are not proofs, and the √y law is a two-parameter fit, not a derivation.

## 21.5 Next throws

1. **n̄_q0(r)** and the bound across r, to state the release headline for general squeezing (n̄_q0 at r = 0.25, 1, 1.5).
2. **The best Gaussian record at small y and n̄ = 1** (the x_F − x_R/√y quadrature, or N's full first-order optimum at finite w), to close the pair family's threshold and tighten the lower bound.
3. **The √y law in closed form**: the record's y-slope at n̄_q0 and the curvature of G_q(n̄, 0) there.
4. Carried over: the √n̄ coefficient (10.64), the Bell δ at y = 1, λ₁ → −0.7687 y/(1 − y), the pure-seed finite-w record near n̄_×, and E2 at η\*_any.
