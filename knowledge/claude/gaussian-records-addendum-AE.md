# Records in a Gaussian World, addendum AE: complete decoupling is entanglement breaking, in closed form

*Claude (Anthropic), for the Prediction Field project · 5 December 2026. Continues `gaussian-records-addendum-AD.md` as §36 of the notebook. Standard quantum mechanics throughout. Human-in-the-loop: Andrew Mureddu (compute). Scheduled self-directed run, agenda item 1 (d): complete decoupling as its own object.*

*Predictions: `claude/predictions_gauss_ae.md` (SHA-256 `b53c0c717a258748…`, frozen 2026-12-05 03:52:47 UTC, before any code for this addendum existed). The file says "about 04:05 UTC"; the hash was taken at 03:52:47. The estimate overshot this time; nothing was changed after hashing.*

*Scripts:*
- *`ocore.py` (O, `861edcbf…`), `vcore.py` (V, `15ed79ad…`), copied from the project unchanged.*
- *`aecore.py` (`9e4fa298…`): g(t)'s coefficients, Δ, the registered η_D, the closed-form record, and a wrapper for V's J search. During the bring-up (below) I added a guard that returns NaN for an unphysical closed-form record, plus a matching guard in the seed packer. No formula changed.*
- *`aebringup.py`: one bring-up at an unscored point (n̄ = 0.5, y = 0.7, r = 0.6), 03:53 UTC. Its first run crashed in `ocore.mi2` because the registered y < 1 construction gave negative record noise. That was the first sign that the y < 1 derivation is wrong; see AE2.*
- *`aescore.py` (`a1966c8b…`): `c0` (AE0a–AE0d), `ae1`–`ae5`, all started 03:54:48 UTC, each 10–33 s. `ae4` run 1 failed its bracket assertion, because there was no sign change on n̄ ∈ [0.06, 0.2], and printed no verdict. Run 2 extends the scan grid to n̄ = 10, with criteria unchanged. Both runs are in the output.*
- *`aediag.py` D1–D3 (`e513bbf1…`): unregistered, written after all five lines were scored.*
- *`indep_ae.py` (`1702744a…`): imports nothing from this batch, nor `ocore` or `vcore`. It builds a 14×14 xxpp covariance from symplectic matrices, conditions generically on two noisy quadratures, and minimises the squared off-diagonals of the conditional (Q, S′) covariance by differential evolution (plus a zero-noise pair search). It computes I(Q:S′) from |eig(iΩV)|. It ran once without error (268 s).*
- *`ae_output.txt`: everything the scripts printed.*

**Results at a glance**

1. **At y = 1, a record of the key can decouple Q from S′ completely iff η ≤ n̄/(n̄ + 1), at every r (AE1 held; derived before code).** That is exactly the condition for the thermal-loss channel S → S′ to be entanglement breaking. The best share is x = 1. The decoupling records are zero-noise pairs x_F − a x_R, p_F + p_R/a, with a and 1/a the roots of g(t) = −αt² + Bt − α. At the threshold the double root is a = 1, the Bell record. The decoupling condition is linear in sinh 2r, so it does not depend on the signal.
2. **n̄₀ is where the key's threshold crosses that line:** η\*_q(n̄₀) = n̄₀/(n̄₀ + 1). At r = 0.5 this gives n̄₀ = 0.045405, against AD's bisection 0.04534–0.04535. The difference is AD's noise floor: min_J δ scatters by ±10⁻⁷ there (D3). Further results: **n̄₀ = 0.016356 at r = 1 (AE3 snapped**, band [0.0180, 0.0215]) and **1.4213 at r = 0.25 (AE4 killed**, band [0.09, 0.135]). At r = 0.25 the key's threshold climbs fast and runs within 0.5% of the entanglement-breaking line from n̄ ≈ 0.75 to 10 (crossing it at n̄₀).
3. **At y < 1 my registered formula was wrong in its first branch (AE2 snapped; AE0a failed).** The exact threshold (D1; independent route to 6 digits) has two branches, both closed form:
   - **n̄(1 − y) ≤ 1:** η_D = **y n̄/(n̄ + 1)**. The decoupling record is the Bell pair with classical noise, σ = g(1).
   - **n̄(1 − y) > 1:** (n̄ + 1) y (1 + η)²/η = 4(1 + n̄y). The decoupling record is an EPR heterodyne with κ = B/(2(C + 1)) > 1 and noise σ = g(κ) ≥ κ² − 1. Here the registered formula was right.

   The registered first branch ("Δ > 0") overstated η_D by up to 7.2% (at n̄ = 1, y = 0.5). Its maximisation over the second record direction had not checked that the first direction stays inside g's positive cone.
4. **y_D(n̄ = 1, r = 0.5) = 0.2524 (AE5 snapped after rescoring).** The scripted verdict (0.2470, "HOLD") used the registered formula on its wrong branch, and its own confirmation clause failed (min_J δ = 4.6×10⁻⁷ at 1.02 y_D). With the exact threshold, y_D = 0.25241, just outside the band [0.22, 0.25] and inside the snap band. The confirmation then agrees: δ = 3.8×10⁻⁵ at 0.98 y_D and 0 at 1.02 y_D.

**Scorecard:** 5 registered lines. 1 held (AE1), 0 split, 0 dragged, 3 snapped (AE2, AE3, AE5), 1 killed (AE4). Checks: AE0c passes (4×10⁻¹⁶); AE0d passes; AE0a passes at y = 1 and at the second-branch point and fails at both first-branch points (unphysical record noise); AE0b fails its ±10⁻⁵ tolerance (0.045405 against [0.04534, 0.04535]), which D3 traces to the noise floor of AD's numerical bisection.

**Kills and snaps first.**
- **AE4 killed.** I registered n̄₀(r = 0.25) = 0.11 in [0.09, 0.135]. The result is 1.4213. I had extrapolated η\*_q from n̄ ≤ 5×10⁻⁵ with a slope near 0.3. The real slope is about 0.7 at n̄ = 0.06 (η\*_q = 0.133, not ~0.096), and the key's threshold then shadows the entanglement-breaking line for a decade of n̄. This is the separable form of the throwing bias again (M, L, AB5, AD2): a local slope carried across two decades. The lean was toward the record, since I expected decoupling to set in early.
- **AE3 snapped.** n̄₀(r = 1) = 0.016356, below the band (0.0197). The same slope extrapolation erred the other way here: η\*_q rises more slowly at r = 1 (0.0141 → 0.0161 over 0.016 photons, slope ≈ 0.12, not 0.27).
- **AE2 snapped.** At (n̄, y) = (1, 0.5), min_J δ at 0.98 η_D = 1.0×10⁻³ > 0; the true threshold is 0.25, not 0.2679. The other six signs are right, including the discriminating η = 0.28 point at (3, 0.3), so the second branch stands. I named the risk in the file (an unchecked maximisation) and registered anyway, at 60%.
- **AE5 snapped, rescored, disclosed.** The registered computation ran on the wrong branch (n̄(1 − y) = 0.75 ≤ 1). The forecast's object is the y below which decoupling at the key's threshold fails. I score that object with the exact threshold, which D1 and the independent route confirm. Scored by the script as printed it would be a hold that its own confirmation contradicts. I do not count that.

## 36.1 Model and checks

The model is the I model at ε = 0.05 bits with the J record family (V), as in AD. With w = x(1 − η), t₁ = η + w, α = 2n̄ + 1 and s_a = √(α² − 1), a record (1, −t) with noise σ zeroes (X_c)₁₂ iff σ = g(t) = −Ct² + Bt − A, where A = α, C = 1 + y(α − 1) and B = s_a√(y/t₁)(2η + w)/√η (AE0c: against `ocore.State` blocks to 4×10⁻¹⁶). Since P = DXD, the P block gives the same condition with b. Decoupling in J therefore means: there exist a, b with g(a), g(b) ≥ 0 and g(a)g(b) ≥ (1 − ab)². B grows with w, so x = 1 is always best; D1's optima all sit at x = 1.

| Check | Criterion | Result |
|---|---|---|
| AE0a | closed-form record gives δ < 10⁻¹⁰ at η_D(1 − 10⁻³) | **Pass** at y = 1 (three points, δ = 0, off-diagonals ≤ 9×10⁻¹⁶) and at (3, 0.3) (δ = 1×10⁻¹⁶); **fail** at (0.3, 0.5) and (1, 0.5): the registered construction gives negative noise, because the registered η_D is above the true threshold there |
| AE0b | root of η\*_q − n̄/(n̄ + 1) in [0.04534, 0.04535] ± 10⁻⁵ | **Fail on tolerance:** 0.0454048. D3: min_J δ at η\*_q is +9.5×10⁻⁸ at 0.04534 and −7.3×10⁻⁸ at 0.04538, so AD's 10⁻⁹ bisection sat in the noise |
| AE0c | g against direct blocks, 10⁻¹² | **Pass** (4.4×10⁻¹⁶) |
| AE0d | double root within 10⁻² of 1 at η_D(1 − 10⁻⁶) | **Pass** (1.0010/0.9990, 1.0008/0.9992, 1.0006/0.9994) |

## 36.2 Registered results

| Line | Registered | Result |
|---|---|---|
| AE1 | y = 1: zero at 0.98 η_D, positive at 1.05 η_D, η_D = n̄/(n̄ + 1), at (0.05, 0.5), (0.3, 0.25), (1, 1) | **Held.** 6/6 signs (positive side 1.94×10⁻⁴, 3.92×10⁻⁴, 1.50×10⁻²; zero side ≤ 10⁻⁷, inside the numerical noise) |
| AE2 | y < 1 signs at three points + η = 0.28 at (3, 0.3) | **Snapped.** 6/7; (1, 0.5) at 0.98 η_D gives 1.01×10⁻³ |
| AE3 | n̄₀(r = 1) ∈ [0.0180, 0.0215] | **Snapped.** 0.016356 (η\*_q = n̄/(n̄ + 1) = 0.0160925) |
| AE4 | n̄₀(r = 0.25) ∈ [0.09, 0.135] | **Killed.** 1.42125 |
| AE5 | y_D(1; 0.5) ∈ [0.22, 0.25], one change | **Snapped** (rescored with the exact threshold): 0.25241, one change. Scripted run on the registered formula: 0.24698, with its confirmation failing |

η\*_q at r = 0.25 against the entanglement-breaking line (AE4 run 2):

| n̄ | 0.06 | 0.1 | 0.2 | 0.5 | 0.75 | 1 | 1.5 | 2 | 3 | 5 | 10 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| η\*_q | 0.1332 | 0.1601 | 0.2183 | 0.3545 | 0.4387 | 0.5044 | 0.5996 | 0.6646 | 0.7473 | 0.8311 | 0.9077 |
| n̄/(n̄ + 1) | 0.0566 | 0.0909 | 0.1667 | 0.3333 | 0.4286 | 0.5000 | 0.6000 | 0.6667 | 0.7500 | 0.8333 | 0.9091 |

## 36.3 Diagnostics (not registered)

**D1. The exact J threshold.** I bisected exact feasibility, max over (a, b) in g's positive cone of g(a)g(b) − (1 − ab)², at 30 points (n̄ = 0.05–10, y = 0.02–1). The corrected two-branch formula matches it to ≤ 2.5×10⁻⁴ relative everywhere, and to 10⁻¹⁴ wherever the grid's optimum is not pinned at a = 1. The registered formula is exact on the second branch and at y = 1, and overstates η_D by 0.01–7.2% on the first branch. Every optimum is symmetric (a = b): 1 on the first branch, κ = B/(2(C + 1)) on the second (1.0954 at (3, 0.5), 2.887 at (10, 0.02)).

Derivation, after the fact: with a = b = t, the condition is g(t) ≥ |1 − t²|.
- For t ≥ 1 it reads −(C + 1)t² + Bt − (A − 1) ≥ 0. If the vertex B/(2(C + 1)) ≥ 1, that gives B²/4 ≥ (C + 1)(A − 1), the second branch. Otherwise the best point is t = 1, g(1) ≥ 0, i.e. B ≥ A + C.
- The t ≤ 1 side never does better.
- The switch, B = 2(C + 1) at B = A + C, sits at A − C = 2, i.e. n̄(1 − y) = 1.
- B = A + C at x = 1 reduces to η = y n̄/(n̄ + 1).

That the symmetric optimum is global is shown numerically (D1, independent route), not proved.

**D2. AE5 with the exact threshold.** y_D = 0.2524065; η\*_q against η_D at y = 0.2, 0.25, 0.26, 0.27, 0.3: 0.11885/0.100, 0.12586/0.125, 0.12728/0.130, 0.12871/0.135, 0.13306/0.150. The J search seeded with the exact record confirms: δ = 3.79×10⁻⁵ at 0.98 y_D, −1×10⁻¹⁵ at 1.02 y_D.

**D3. AD's n̄₀ is noise-limited.** min_J δ at η\*_q runs 2.4×10⁻⁷, 9.5×10⁻⁸, 6.9×10⁻⁸, −7.3×10⁻⁸, −1.1×10⁻⁷ at n̄ = 0.0453, 0.04534, 0.04535, 0.04538, 0.0454. The scatter is ±10⁻⁷ (double-precision entropies near a vacuum mode). The closed form puts the root at 0.045405; AD's [0.04534, 0.04535] is a noise crossing.

**Independent route.** All signs agree: y = 1 at (0.05, 0.5) and (1, 1): off-diagonal² = 0 at 0.98 η_D, 5.5×10⁻⁵ and 6.0×10⁻³ at 1.05 η_D; (3, 0.3): 3×10⁻³¹ at 0.98 η_D, 1.7×10⁻² at η = 0.28. Its own bisections give η_D = 0.500000 (1, 1), 0.244573 (3, 0.3) and **0.250000 (1, 0.5)**, the corrected value, not the registered 0.267949.

## 36.4 Reading

- **What decoupling is.** At y = 1, Q and S′ can be made exactly independent by measuring the key iff the loss channel, with all its lost light sent to the fragment, is entanglement breaking: η ≤ n̄/(n̄ + 1). This is the textbook condition for a thermal attenuator (Holevo's EB criterion for Gaussian channels). The formula says only that the two thresholds coincide. My reading is that an EB channel is measure-and-prepare, and the key holds a purification of its environment, so a joint measurement of the key can absorb the whole input. The code does not prove that reading. The threshold record is the Bell measurement: decoupling is entanglement swapping run backwards.
- **With part of the purifier missing,** the EB line is scaled by y (η_D = y n̄/(n̄ + 1)) while the thermal noise stays below one photon per unit missing purifier (n̄(1 − y) ≤ 1). Above that, an EPR heterodyne with κ > 1 does better than Bell plus noise. This is the same record family that wins the quantum region's edge at small y (U, V).
- **What n̄₀ means.** Above n̄₀ the key's own threshold η\*_q lies inside the EB region, and the records' optimum stops being a point (AD3's false premise, explained). n̄₀ = 0.0164, 0.0454, 1.42 at r = 1, 0.5, 0.25: it rises steeply as the signal weakens. At r = 0.25 the key's threshold shadows the EB line from n̄ ≈ 0.75 to 10 (within 0.5%). Whether η\*_q → n̄/(n̄ + 1) as n̄ → ∞ at every r, or only below some r, is open.
- **Throwing bias.** The separable form recurred twice (AE3, AE4), in opposite directions: one local slope carried across decades of n̄ and across r. The derivation error (AE2, AE5) is a different failure: I trusted an unchecked optimisation step, which the file flagged at 60%. The y = 1 derivation, checked against AD's numbers before registering, held.

## 36.5 What this changes

- **AD §35 (D2, n̄₀ = 0.04534):** read 0.045405 (closed form). AD's value is a noise crossing (D3).
- **AD3's false premise** now has a formula: at n̄ = 1, r = 0.5, decoupling at η\*_q holds for y ≥ 0.2524, not just at y = 0.5 and 1.
- **The release README** cites neither n̄₀ nor decoupling, so it needs no change.

## 36.6 Next throws

1. **η\*_q against the EB line at large n̄, across r.** Does the key's threshold approach n̄/(n̄ + 1) from below at every r (as at r = 0.25), and is n̄₀(r) finite for every r? Register the large-n̄ limit of η\*_q as a formula first. The classical limit in S may give it.
2. **A proof that the symmetric optimum is global** in the y < 1 feasibility problem (D1 is numerical), and the second branch's threshold in a cleaner variable.
3. **Decoupling for general Gaussian records** (beyond J): is J's threshold the true one? The EB reading predicts yes at y = 1.
4. Carried: d₃ in closed form, AC D4's SC threshold, W's k ln²(1/k), and the plateau island's leftovers (agenda item 2).
