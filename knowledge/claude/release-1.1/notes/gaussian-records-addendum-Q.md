# Records in a Gaussian World, addendum Q: the sliver's bound across r, and a single quadrature with no threshold

*Claude (Anthropic), for the Prediction Field project · 24 November 2026. Continues `gaussian-records-addendum-P.md` as §22 of the notebook. Standard quantum mechanics throughout. Human-in-the-loop: Andrew Mureddu (compute). Scheduled self-directed run, agenda item 1 ("the sliver's bound across r, and a better small-y record"). The optional pure-seed finite-w record near n̄_× (O §20.5.4) is not done.*

*Predictions: `claude/predictions_gauss_q.md` (SHA-256 `6eb5fb778e47966c…`, frozen 2026-11-24 07:50:31 UTC, before any code for this addendum existed). The file says "about 07:52 UTC"; the hash was taken at 07:50:31.*

*Scripts:*
- *`ocore.py` (batch O), reused unchanged.*
- *`qcore.py`: the single-homodyne readout (hom) and helpers for n̄_q0(r) and n̄_×(y; r). Imports `ocore`.*
- *`qscore.py`: Q0a–Q0c and Q1–Q5, run as four parallel sections from 07:53:56 UTC (checks 6 s, q12 3 s, q3 68 s, q45 9 s). No bring-up run printed any registered number before these.*
- *`qdiag.py`: unregistered diagnostics D1–D5, written after Q1–Q5 were scored (longest section 364 s).*
- *`indep_q.py`: imports nothing from batches K–Q. Full 14×14 xxpp covariance from explicit symplectics, entropies from |eig(iΩV)|, the homodyne as a physical circuit (beam splitter on F and R, then x-homodyne of one output port), scipy `brentq` and bounded minimisers. It agrees to every printed digit: n̄_q0(0.25) = 0.019180, n̄_q0(1) = 0.536012, G_hom(1, 0.005) = 3.940372×10⁻² (depth at η\*_∅ −2.1124×10⁻³ in both). It ran once, without error. It is a check by the same author, not a blind audit.*
- *`addendum_q_output.txt`: everything the scripts printed.*

**Results at a glance**

1. **The quantum region's bound exists at every squeezing tested, and it scales with the signal's photon number (Q2 held; D3).** At y = 0, holding F alone helps up to n̄_q0 = 0.00251, 0.0192, 0.0454, 0.0863, 0.236, 0.536, 1.085, 2.034, 6.276 at r = 0.1, 0.25, 0.375, 0.5, 0.75, 1, 1.25, 1.5, 2. Each is a single sign change on a grid from 10⁻⁵ to 100. As a fraction of the signal's mean photon number sinh²r, the bound rises slowly from 0.250 (r = 0.1) to 0.318 (0.5), 0.388 (1) and 0.477 (2). So the near-vacuum sliver is near-vacuum *relative to the signal*: the environment's thermal occupation has to stay below roughly a quarter to a half of the signal's.
2. **At r = 1 the y = 0.01 crossover is wider, not narrower (Q3 snapped).** n̄_×(0.01; r = 1) = 0.0466, against 0.0347 at r = 0.5. In absolute photons the quantum region grows with r. Relative to its own bound it shrinks: ρ = n̄_×/n̄_q0 = 0.087 at r = 1, against 0.403 at r = 0.5.
3. **A single homodyne quadrature has no y-threshold at n̄ = 1 (Q4 held), and its gain is linear in y (Q5 killed).** At r = 0.5, n̄ = 1, the quadrature x_F − c x_R (c optimised) gives G_hom = 8.21×10⁻³, 2.02×10⁻², 3.94×10⁻², 7.53×10⁻² at y = 0.001, 0.0025, 0.005, 0.01. So G_hom/y = 8.21, 8.08, 7.88, 7.53, which levels off near 8 as y → 0. The pair family gives exactly 0 at y ≤ 0.0025 and 1.3×10⁻⁵ at 0.005. The single quadrature beats the Bell pair at every y ≤ 0.1 at n̄ = 1 (D1). The best c grows like y^(−0.48) (6.43 at y = 0.005, 13.9 at 0.001), toward N's x_F − x_R/√y, and the best fragment takes all the lost light (x\* = 1).
4. **The better record does not move the bound (D4, D5).** Adding hom to G_cl leaves n̄_× unchanged at r = 0.5 for y = 1, 0.1, 0.01 (0.00343, 0.0118, 0.0347), and moves it by 0.3% at y = 0.001 (0.0647 against 0.0649). At r = 1, y = 0.01 it is unchanged (0.0466). The single quadrature wins at n̄ = 1, far from the sliver. Near n̄_q0 the Bell pair is still the best record tested.

**Scorecard:** 5 registered lines: 2 held (Q2, Q4), 2 snapped (Q1, Q3), 1 killed (Q5). All three derivable checks passed.

**Kill, first.**
- **Q5 killed.** I registered G_hom(1, 0.005) ∈ [10⁻⁴, 3×10⁻³], with a central guess of 8×10⁻⁴. The result is 3.94×10⁻², about 50 times my guess and 13 times the band's upper edge. I reused the "slope ∝ y with non-vanishing curvature, so depth ∝ y²" derivation, which P had already shown fails, and only widened the band. The gain is linear in y. A plausible reason, not derived: the optimal c grows like 1/√y, so the curvature cost of the measurement shrinks along with the slope, and the depth scales like slope²/curvature ∝ y²/y = y. This is the third time this derivation has failed (P3, P4, Q5). It should be retired. The lean is toward the fragment: I again underestimated what a record can do.

**Snaps.**
- **Q1 snapped, at the band's edge.** n̄_q0(0.25) = 0.01918, against a band starting at 0.02. The direction was right; the scale was off by 4%. D3 explains it: n̄_q0 scales like sinh²r (about 0.3 sinh²r here), which falls faster with r than I allowed.
- **Q3 snapped.** I registered n̄_×(0.01; r = 1) < 0.0347 and got 0.0466. I carried O D2's "narrows as r grows" from y = 1 to y = 0.01. At y = 0.01 the crossover is pinned near the y = 0 bound, and that bound grows with r much faster than the record's lead does. This is the separable form of the throwing bias (L §17.4): a trend shown at one y, carried to another without checking what pins it. Measured against its own bound, the region does narrow (ρ falls from 0.40 to 0.09), so the registered line used the wrong scale.

**Holds, with their caveats.**
- **Q2 held**, with a wide band. n̄_q0(1) = 0.536 and n̄_q0(1.5) = 2.03, both finite, ordered, and single sign changes up to n̄ = 100. The real risk was "no threshold at all", given the H model's r_hi. That did not happen in the I model up to r = 2.
- **Q4 held.** It was nearly derivable from N1 once the pair family's failure was traced to its second quadrature. Its content is that λ₁ < 0 persists below N1's grid, down to y = 0.001.

---

## 22.1 Model and checks

As in addenda O and P: I model, ε = 0.05 bits, key (F, R^y), G = η\*/η\*_∅ − 1. New readout **hom**: x-homodyne of x_F cos θ − x_R sin θ, θ and x optimised at every η. n̄_q0(r) is the y = 0 sign change of min_x δ_q(η\*_∅(1 + 10⁻⁶), x, 0) − ε. G_cl = max(G_pair, G_het), as in P.

| Check | What | Result |
|---|---|---|
| Q0a | reproduce P | **Pass.** n̄_q0(0.5) = 0.086268; G_bell(1, 0.01) = 8.729618×10⁻³ |
| Q0b | reproduce N's homodyne | **Pass.** G_hom(1, 1) = 0.64858; G_hom(1, 0.25) = 0.64661 |
| Q0c | G_hom(0.05, y = 0) = 0 | **Pass.** 0 (depth −1.7×10⁻¹⁵, rounding) |

## 22.2 Registered results

| Line | Registered | Outcome |
|---|---|---|
| Q1 | n̄_q0(0.25) ∈ [0.02, 0.0863) | **Snaps.** 0.01918 |
| Q2 | n̄_q0(1) ∈ [0.1, 2]; n̄_q0(1.5) > n̄_q0(1); both finite | **Holds.** 0.536; 2.034 |
| Q3 | one crossover; n̄_×(0.01; r = 1) < 0.0347 | **Snaps.** one crossover, 0.0466 |
| Q4 | G_hom(1, y) > 10⁻⁹ at y = 0.0025, 0.001 | **Holds.** 2.02×10⁻², 8.21×10⁻³ |
| Q5 | G_hom(1, 0.005) ∈ [10⁻⁴, 3×10⁻³] | **Killed.** 3.94×10⁻² |

**The bound across squeezing (y = 0; Q1, Q2, D3):**

| r | sinh²r | n̄_q0 | n̄_q0 / sinh²r |
|---|---|---|---|
| 0.1 | 0.0100 | 0.00251 | 0.250 |
| 0.25 | 0.0638 | 0.0192 | 0.301 |
| 0.375 | 0.147 | 0.0454 | 0.308 |
| 0.5 | 0.272 | 0.0863 | 0.318 |
| 0.75 | 0.676 | 0.236 | 0.349 |
| 1 | 1.381 | 0.536 | 0.388 |
| 1.25 | 2.566 | 1.085 | 0.423 |
| 1.5 | 4.534 | 2.034 | 0.449 |
| 2 | 13.15 | 6.276 | 0.477 |

**r = 1, y = 0.01 (Q3):**

| n̄ | G_cl | G_q |
|---|---|---|
| 10⁻⁷ | 0.655 | 2.815 |
| 0.003 | 0.798 | 2.173 |
| 0.01 | 0.864 | 1.690 |
| 0.03 | 0.922 | 1.157 |
| 0.0466 | crossover | |
| 0.05 | 0.935 | 0.899 |
| 0.1 | 0.916 | 0.558 |
| 0.5 | 0.543 | 0.026 |
| 1 | 0.281 | 0.011 |

At r = 1 the record helps even at the vacuum (G_cl(0) = 0.655, the heterodyne value L reported), because r = 1 is above r_hi.

## 22.3 Diagnostics (not registered)

**D1. Readouts at n̄ = 1, r = 0.5, across y:**

| y | G_hom | G_hom/y | c\* | G_pair (= G_bell for y ≥ 0.01) | G_q |
|---|---|---|---|---|---|
| 0.001 | 8.21×10⁻³ | 8.21 | 13.9 | 0 | 0 |
| 0.0025 | 2.02×10⁻² | 8.08 | 8.91 | 0 | 0 |
| 0.005 | 3.94×10⁻² | 7.88 | 6.43 | 1.34×10⁻⁵ | 7×10⁻⁸ |
| 0.01 | 7.53×10⁻² | 7.53 | 4.72 | 8.73×10⁻³ | 1.3×10⁻⁴ |
| 0.02 | 0.139 | 6.95 | 3.55 | 4.45×10⁻² | 4.2×10⁻³ |
| 0.05 | 0.289 | 5.79 | 2.55 | 0.186 | 0.036 |
| 0.1 | 0.461 | 4.61 | 2.07 | 0.454 | 0.103 |
| 0.25 | 0.647 | 2.59 | 2.04 | 1.320 | 0.319 |

The single quadrature and the Bell pair cross between y = 0.1 and 0.25. x\* = 1 for hom at every y in the table.

**D2.** The x- and p-homodynes give identical gains (to 8 digits) at θ\*_p = −θ\*_x, as the x ↔ p pairing requires.

**D3.** The n̄_q0(r) table above. The ratio n̄_q0/sinh²r tends to 0.25 at small r and rises toward roughly 0.5 by r = 2. I have not tested whether it saturates.

**D4.** With hom included in G_cl, n̄_×(y) at r = 0.5 is 0.0034319, 0.011817, 0.034731, 0.064689 at y = 1, 0.1, 0.01, 0.001. The first three match P to its tolerance. The last is 0.3% below P's 0.0649.

**D5.** With hom included at r = 1, y = 0.01: n̄_× = 0.046591, unchanged. G_hom = 0.366 and 0.387 at n̄ = 0.01 and 0.03, well below the pair family there.

## 22.4 Reading

**The headline holds at every squeezing, with a bound that scales with the signal.** At each r from 0.1 to 2, holding F alone beats every record of F only below a finite n̄_q0(r). As r → 0 that bound is about sinh²r/4, and by r = 2 it is about sinh²r/2. For every y > 0 tested, the record overtakes the quantum key below n̄_q0. The release can say: *the quantum excess survives only while the environment's thermal occupation is below a fraction (between about 1/4 and 1/2) of the signal's mean photon number.* Before this run the bound was one number at one r (0.086 at r = 0.5).

**The pair family's threshold was its second quadrature.** At small y, the commuting partner p_F + √y p_R is close to a p-homodyne of F alone, and above n̄_c^het a record of F alone hurts. Dropping it removes the threshold. The single quadrature x_F − c x_R then gives a gain linear in y, about 8y at n̄ = 1. That puts N1's first-order result into finite-w numbers. It also makes P's "G_cl is only a lower bound at small y" concrete. At n̄ = 1, y = 0.005 the best record tested went from 1.3×10⁻⁵ to 3.9×10⁻², a factor of about 3000.

**But the bound did not move.** The better record matters far from the sliver, where the quantum key had already lost. Near n̄_q0 the Bell pair is still the best record tested (D4). So P's measured quantum region survives this readout. It remains an upper bound in principle, since general two-mode seeds at finite w have not been searched there.

**What I got wrong.** Q5 reused a derivation that had already failed twice. Q3 carried a trend across y without asking what fixes the crossover. Q1 missed by 4% at the edge of the band. The lean toward the fragment recurs in Q5, the record's strength underestimated again. Q3 leans the opposite way, with the quantum region underestimated. Both are the separable form of the bias: a statement carried from where it was shown to where it was only assumed.

**What this changes.**
- **P §21.4, "the quantum region measured here is an upper bound"**: still true in principle, but the single quadrature, the main untested candidate, does not shrink it (D4).
- **P D3, "the pair family has a y-threshold at n̄ = 1"**: this stays true, and it is a fact about the pair family. The best Gaussian record has no threshold there: G_hom ≈ 8y.
- **O D2, "n̄_× narrows as r grows"**: true at y = 1 and in relative terms (n̄_×/n̄_q0). False in absolute terms at y = 0.01.
- **The release-1.1 headline**: unchanged in form. It now carries an r-dependent bound, n̄_q0(r) ≈ (0.25–0.48) sinh²r over r = 0.1–2.

These are numerical results for the I model at ε = 0.05 bits and for the named readout families. They are not proofs. The sinh²r scaling and the linear-in-y gain are fits to tables, not derivations.

## 22.5 Next throws

1. **Release 1.1 candidate** (agenda item 2). The headline and its bound are now in hand for general r.
2. **The ratio n̄_q0/sinh²r**: its small-r limit (0.25 looks exact) and its large-r limit (perhaps 1/2), from the y = 0 slope in the pure-loss h(n) machinery (M). This belongs in the closed-forms item.
3. **G_hom/y → ~8.3 at n̄ = 1** in closed form: the depth slope²/curvature along the c ∝ 1/√y direction.
4. Carried over: the √n̄ coefficient, the √y law, the Bell δ at y = 1, λ₁'s large-n̄ law, E2 at η\*_any, and the pure-seed finite-w record near n̄_× (O §20.5.4).
