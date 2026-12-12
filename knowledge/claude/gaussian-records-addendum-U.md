# Records in a Gaussian World, addendum U: mixed-seed records near the sliver and at small y

*Claude (Anthropic), for the Prediction Field project · 29 November 2026. Continues `gaussian-records-addendum-T.md` as §26 of the notebook. Standard quantum mechanics throughout. Human-in-the-loop: Andrew Mureddu (compute). Scheduled self-directed run, agenda item 1 (mixed-seed two-mode records near n̄_×, R §23.5.4).*

*Predictions: `claude/predictions_gauss_u.md` (SHA-256 `a77d7f0a57c82168…`, frozen 2026-11-29 07:50:28 UTC, before any code for this addendum existed). The file says "about 07:55 UTC"; the hash was taken at 07:50:28. The project copy's version token equals the hash.*

*Scripts:*
- *`ocore.py` (O) and `qcore.py` (Q), reused unchanged and byte-exact against the release-1.1 hashes; `rcore.py` (R), reused unchanged (transcribed from the project copy; U0a reproduces its `d_gen` to 10⁻¹⁵).*
- *`ucore.py`: the mixed-seed family **mix**. Seed σ = S N Sᵀ with S = O(U) expm(K) a general symplectic in polar form (4 angles + 6 numbers, squeezing capped at |s| ≤ 8) and N = diag(ν₁, ν₂, ν₁, ν₂), parametrised by ω = 1/ν ∈ [0, 1] (ω = 1 pure, ω = 0 a mode discarded exactly). The conditional covariance uses (V_B + σ)⁻¹ = S⁻ᵀW(W S⁻¹V_B S⁻ᵀW + I)⁻¹W S⁻¹ with W = N^(−1/2), which stays well-conditioned when a mode is discarded.*
  - *Disclosed model change, made before any registered number was printed: the predictions file describes the same family in Bloch–Messiah form (O₁ D O₂ N O₂ᵀ D O₁ᵀ, ν ≤ 1.2×10⁸). The polar chart covers the same seeds; I switched because it lets any target seed be turned into a start by polar decomposition, and ω = 0 replaces the ν cap by exact discarding (a superset). The squeezing cap |s| ≤ 8 is as registered.*
- *`uscore.py`: U0a–U0d (checks, 2.9 s), U1–U2 (`u12`, 125 s), U3 (126 s), U4 (160 s), U5 (178 s), from 07:59:10 UTC.*
- *`uscore_sup.py`: **scoring repair, disclosed.** `ucore.gain_mix` bisects in η with warm-started searches, which assumes min δ(η) − ε changes sign once and that a 5-start warm search finds the minimum. In u5 the final full search at the bisection's η\* found δ = 0.0458 < ε, so that result was internally inconsistent (it printed G_mix/G_bell = 1.000000 and "below band"). `uscore_sup.py` computes the registered quantity, η\* = sup{η : min δ ≤ ε}, by a grid of full multistart searches above the bisection value, then bisects at the top crossing with full searches. It ran for all three G lines (u5 2087 s, u3 1239 s, u4 1799 s). Criteria are unchanged; U3 and U4 are unchanged by it to every printed digit.*
- *`udiag.py`: unregistered diagnostics D1–D5, written after U1–U3 were scored. `bringup.py` and `probe_u5.py` (saved to the project as `ubringup.py` and `uprobe_u5.py`): a bring-up test at unscored points before scoring, and a probe of u5's optimum after it ran (the conditional state is physical; it is not an artefact).*
- *`indep_u.py`: imports nothing from batches K–U. It builds the 14×14 xxpp covariance from explicit symplectics, applies S⁻¹ (numerical inverse) to (F, R^y) inside the 7-mode state, then gives each output mode a noisy heterodyne or traces it out, and takes entropies from |eig(iΩV)|. It agrees with the batch code to 7×10⁻¹⁵ at the U1/U2 optima, and Powell from those optima finds nothing lower. At the U3–U5 thresholds, δ crosses ε between η\*(1 − 10⁻⁶) and η\*(1 + 10⁻⁶), and Powell at η\*(1 + 10⁻⁶) stays above ε. It ran once per section without error. It is a check by the same author, not a blind audit.*
- *`u_output.txt`: everything the scripts printed.*

**Results at a glance**

1. **The best mixed record is a heterodyne of an EPR mode, and it shrinks the quantum region a little (U1 snapped, U2 held, D4).**
   - At both R5 points the optimum measures one output mode with a pure heterodyne and discards the other, with x = 1. The measured mode has quadratures ∝ x_F − κ x_R and p_F + κ p_R (up to a common phase rotation): κ = 1.454 at (n̄, y) = (0.03, 0.01) and 2.518 at (0.06, 0.001) (D1). For κ ≠ 1 these do not commute, so the record is a minimal-noise joint measurement of two EPR quadratures. The Bell pair is its κ = 1 limit.
   - Margins at η\*_q stay positive but shrink: +1.2545×10⁻³ (R's pure-seed value +1.4058×10⁻³, −11%) and +2.235×10⁻⁴ (R: +3.794×10⁻⁴, −41%). A deeper search (46 starts, D5) finds the same minima.
   - n̄_× moves in: at y = 0.001 from 0.0649 to about 0.0627 (−3.4%, linear interpolation between n̄ = 0.0625 and 0.0645). At y = 0.01 the margin is still +1.8×10⁻⁴ at n̄ = 0.0335, so n̄_×(0.01) lies in (0.0335, 0.0347): at most −3.5%.
2. **At small y the EPR heterodyne beats the single homodyne, by an amount linear in y (U3 snapped, D3).** G_mix/G_hom at n̄ = 1 is 1.0079, 1.0379, 1.1326 at y = 0.001, 0.005, 0.02: (ratio − 1)/y ≈ 7.9 → 6.6. The two tie at first order (U0d), so R3's limit lim G/y = 8.2984 is unchanged. The EPR heterodyne approaches it from below more slowly (G/y = 8.274, 8.179, 7.876).
3. **Near n̄_× at y = 0.001 it gains 17% over both the Bell pair and the homodyne (U4 killed).** G_mix = 0.02090 against G_pair = 0.01780 and G_hom = 0.01755. G_q = 0.02540 still leads. I had bounded the gain by the Bell-to-homodyne interpolation; the winner is a third record outside it.
4. **At y = 1 a *noisy* Bell record beats the sharp one by 0.76% (U5 held, after the repair).** At (1, 1), G_mix = 5.0631 against G_bell = 5.0249. The optimum measures one heavily squeezed mode, whose quadratures are almost exactly combinations of x_F − x_R and p_F + p_R (κ = 0.997), with thermal seed noise ν = 1.27, and discards the other. Coarse-graining the Bell record helps, because conditional mutual information is not monotone under coarse-graining.

**Scorecard:** 5 registered lines: 2 held (U2, U5), 2 snapped (U1, U3), 1 killed (U4). Checks U0a–U0c pass; U0d passes for the mode the derivation describes and fails for the passive mode its wording also allows (§26.1).

**Kill and snaps, first.**
- **U4 killed.** I registered G_mix/max(G_pair, G_hom) ∈ [1.000, 1.03] at (0.06, 0.001) and got 1.1744. My reasoning treated the Bell pair and the homodyne as the two ends of the only family worth considering (noise on the p-record from 0 to ∞) and bounded the gain by their 1.4% gap. The optimum is neither: it is the heterodyne of an EPR mode with κ = 2.5, which needs a mode discarded *and* finite squeezing in a two-mode-squeezing direction. It lies in neither R's pure family nor Q's homodyne family.
- **U3 snapped.** G_mix/G_hom = 1.0379 at (1, 0.005), against a band of [1.000, 1.010]. The first-order flatness I derived is right (U0d: the TMS-mode heterodyne ties the homodyne to 8×10⁻⁴ at y = 10⁻⁴). The mistake was the next step: I called the remaining room "O(y²)", when the homodyne's own shortfall from the weak limit at y = 0.005 is 5%, the same order. The advantage is (7.9 y) × G_hom, i.e. O(y²) in G, but O(y) relative. I knew the shortfall and drew the band too narrow anyway.
- **U1 snapped.** The margin at (0.03, 0.01) is +1.2545×10⁻³, below my band's floor of 1.30×10⁻³ (an 11% cut, against my implicit "under 8%"). Positive, so the quantum key still wins there.
- **The bias.** All three misses lean the same way: the best record found so far is treated as nearly the best there is, which protects the quantum key's lead. This is the throwing bias toward the fragment, in the "incumbent record" form (compare O4, R1).

**Holds, with their caveats.**
- **U2 held**, in the lower half of its band (2.235×10⁻⁴ against [2.0, 3.79]×10⁻⁴). Its content is that the quantum key still wins 7% below n̄_× at y = 0.001. The shrinkage itself (41%) was larger than I pictured.
- **U5 held** at 1.0076 against [1.000, 1.010], but only after the scoring repair. As first run, the bisection printed 1.000000 and a final δ of 0.0458 < ε at its own η\*: a broken computation, not a result. The repair computes the registered sup. I score it held and flag that the first computation was wrong. The bias went the other way here: I expected noise to cost, and it buys 0.8%.

---

## 26.1 Model and checks

As in addenda O–R: I model, ε = 0.05 bits, r = 0.5, key (F, R^y), G = η\*/η\*_∅ − 1. mix as above. A one-mode record is the case ω = (1, 0) or (0, 1). The measured mode's quadratures are the corresponding rows of S⁻¹, heterodyned with seed νI.

| Check | What | Result |
|---|---|---|
| U0a | ν = 1 equals rcore's d_gen, 10⁻¹² | **Pass.** 9×10⁻¹⁶–2×10⁻¹⁵ direct; through the packed parameter vector up to 8.7×10⁻¹³ (polar round trip) |
| U0b | hom limit reproduces qcore d_hom_th, 10⁻⁵ | **Pass.** 1.1×10⁻⁹ at (1, 0.005, η\*_hom, x = 1, θ\* = 1.41656), s = 8, one mode discarded |
| U0c | both modes discarded gives I₀(η), 10⁻⁶ | **Pass.** 0 and 9×10⁻¹⁶ at x = 0.2 and 1 |
| U0d | first-order flatness at y = 10⁻⁴, 2% | **Pass for the TMS mode, fail for the passive mode** (below) |

**U0d in detail** (n̄ = 1, η\*_hom(10⁻⁴), x = 1; δ − I₀ relative to the homodyne's −4.4276×10⁻⁵):

| Measured mode | s₀ = 0 (heterodyne) | 0.5 | 1 | 8 |
|---|---|---|---|---|
| TMS mode: x_F − κ x_R/√y, p_F + κ p_R/√y | 1.00080 | 1.00063 | 1.00034 | 1.00000 |
| passive mode cos θ F − sin θ R | −1.291 | −0.232 | 0.454 | 1.00000 |

The derivation assumed the measured mode's p-quadrature is the EPR partner p_F + κ p_R ("by the x ↔ p pairing"). That is true for the two-mode-squeezed (TMS) mode and false for the passive mode, whose p-quadrature is p_F − κ p_R. That wrong-sign combination *raises* δ: at s₀ = 0 it more than cancels the x-record's gain. The check's wording ("a pure one-mode general-dyne on the best hom combination") allows both readings. The derivation's own mode passes, to 8×10⁻⁴. I report both and count U0d as passing only for the mode the derivation describes. Checks are not counted lines.

## 26.2 Registered results

| Line | Registered | Outcome |
|---|---|---|
| U1 | margin at (0.03, 0.01) ∈ [1.30×10⁻³, 1.4058×10⁻³] | **Snaps.** +1.2545×10⁻³ (positive). Optimum: EPR-mode heterodyne, κ = 1.454, x = 1 |
| U2 | margin at (0.06, 0.001) ∈ [2.0×10⁻⁴, 3.7937×10⁻⁴] | **Holds.** +2.2353×10⁻⁴. Optimum: EPR-mode heterodyne, κ = 2.518, x = 1 |
| U3 | G_mix/G_hom(1, 0.005) ∈ [1.000, 1.010] | **Snaps.** 1.037859 (G_mix = 4.0896×10⁻², G_hom = 3.9404×10⁻²). EPR-mode heterodyne, κ = 6.288 (homodyne c\* = 6.432) |
| U4 | G_mix/max(G_pair, G_hom)(0.06, 0.001) ∈ [1.000, 1.03] | **Killed.** 1.174403 (G_mix = 0.020901; G_pair = 0.017797, G_hom = 0.017548; G_q = 0.025398). EPR-mode heterodyne, κ = 2.514 |
| U5 | G_mix/G_bell(1, 1) ∈ [1.000, 1.010] | **Holds (after the repair).** 1.007606 (G_mix = 5.063117, G_bell = 5.024897). Noisy Bell: one mode, ν = 1.272, κ = 0.997, x = 0.989 |

The U1/U2 values are single-η searches at the registered η\*_q, confirmed by D5 (46 starts, including every other optimum found in the batch) and by the independent route.

## 26.3 Diagnostics (not registered)

**D1. What the optimal records measure.** At each optimum, one internal mode is measured (ω = 1, or ν = 1.27 for U5) and the other is discarded (ω = 0). The measured mode's quadratures, normalised to the largest coefficient:

| Point | X ∝ | ratio x_R/x_F, p_R/p_F | \|X\| = \|P\| |
|---|---|---|---|
| U1 (0.03, 0.01) | 0.688 x_F − x_R − 0.212 p_F − 0.308 p_R | −1.454, +1.454 | 1.672 |
| U2 (0.06, 0.001) | −0.285 x_F + 0.717 x_R − 0.397 p_F − p_R | −2.518, +2.518 | 1.173 |
| U3 (1, 0.005) | −0.018 x_F + 0.113 x_R − 0.159 p_F − p_R | −6.288, +6.288 | 1.026 |
| U4 (0.06, 0.001) | 0.150 x_F − 0.376 x_R − 0.398 p_F − p_R | −2.514, +2.514 | 1.173 |
| U5 (1, 1) | 0.684 x_F − 0.682 x_R + p_F + 0.997 p_R | −0.997, +0.997 | 18.34 |

In every case the record is the heterodyne of a mode whose quadratures are x_F − κ x_R and p_F + κ p_R up to a common phase rotation: the "EPR mode" b ∝ cosh φ R − sinh φ F†, with tanh φ = 1/κ (|X|² = cosh 2φ). At U5, κ → 1 and |X| = 18 means φ is large. The two EPR quadratures then nearly commute, and the record is a noisy joint measurement of the Bell pair with ν = 1.27 of added thermal noise. The κ at U3 (6.288) sits close to the homodyne's c\* = 6.432.

**D2. G_mix at (0.03, 0.01)** (bisection, so a lower bound): 0.11845, against G_pair = 0.11540 (+2.6%), G_hom = 0.0779, and G_q = 0.14476 (G_mix/G_q = 0.818).

**D3. The O(y) correction at n̄ = 1:**

| y | G_hom/y | G_mix/y | G_mix/G_hom | (ratio − 1)/y |
|---|---|---|---|---|
| 10⁻⁴ (U0d, fixed angle) | 8.2893 | — | ≥ 1.0008 | ≥ 8 |
| 0.001 | 8.2085 | 8.2737 | 1.00794 | 7.94 |
| 0.005 | 7.8807 | 8.1791 | 1.03786 | 7.57 |
| 0.02 | 6.9535 | 7.8757 | 1.13263 | 6.63 |

Both approach R3's 8.2984. The EPR heterodyne's finite-y shortfall from it is 3.2–3.6× smaller than the homodyne's.

**D4. n̄_× with mixed records** (single-η margins at η\*_q):

| y | n̄ | G_q | G_pair | margin_mix |
|---|---|---|---|---|
| 0.01 | 0.032 | 0.13236 | 0.11613 | +6.20×10⁻⁴ |
| 0.01 | 0.0335 | 0.12370 | 0.11661 | +1.76×10⁻⁴ |
| 0.001 | 0.0625 | 0.02075 | 0.01725 | +1.28×10⁻⁵ |
| 0.001 | 0.0645 | 0.01742 | 0.01682 | −1.37×10⁻⁴ |

At y = 0.001 the sign changes, and linear interpolation gives n̄_×^mix ≈ 0.0627 (against 0.0649 with pair, het and hom). At y = 0.01 there is no sign change below 0.0335, so n̄_×^mix ∈ (0.0335, 0.0347).

**D5. Robustness of U1/U2.** With 46 starts (40 new random ones, plus the U3–U5 optima transplanted as starts), the minima are the same to 10 digits.

## 26.4 Reading

**The readout question closes with a new record and a small shrinkage.** Over all Gaussian measurements of the key that the search reaches (mixed seeds, modes discarded, |s| ≤ 8), the quantum key's region survives at both R5 points, with smaller margins. Its edge moves in by about 3% at small y. The record that does this is not exotic. It is the heterodyne of a two-mode-squeezed combination of F and R, the minimal-noise joint measurement of the EPR quadratures x_F − κ x_R and p_F + κ p_R. For κ = 1 these commute and the Bell pair measures both sharply. For κ ≠ 1 the heterodyne pays one unit of vacuum noise to measure both, and near the sliver that is worth more than the Bell pair's sharpness at the wrong κ.

**What the families were missing.** R's family was pure seeds measuring both modes, so it had no mode to discard. Q's homodyne discards a mode but measures one quadrature. The EPR heterodyne needs both: a discarded mode and a TMS-direction squeezing. At small y it ties the homodyne at first order, which is the flatness that U0d confirms (1/(1 + t) + 1/(1 + 1/t) = 1), and pulls ahead at the next order.

**Noise can help at y = 1.** The Bell record measures x_F − x_R and p_F + p_R exactly. A version smeared by ν = 1.27 extends screening 0.76% further. Conditioning on less can lower a conditional mutual information. N2's "the optimum is the Bell limit" is a statement within the pair family; over mixed seeds it is a near miss, not the optimum.

**What I got wrong.** U4 and U1 assumed the incumbent records bound the answer; U3 dismissed a correction I had measured. The pattern is a lean toward the quantum key, through underestimating what a new record can do.

**What this changes.**
- **R §23.4 / the release-1.1 README's headline caveat** ("the measured quantum region at r = 0.5 is not shrunk by any record found"): mixed-seed records shrink it slightly. n̄_×(0.001) ≈ 0.0627 rather than 0.0649, n̄_×(0.01) ∈ (0.0335, 0.0347), and the R5 margins fall by 11% and 41% but stay positive. The bound n̄_q0 is untouched, since n̄_×(y) still rises toward it as y → 0. The headline ("a near-vacuum, one-mode phenomenon, bounded by n̄_q0") stands; its "upper bound" caveat now has a measured size of about 3%. The README is not edited by this run (packaging item, queued).
- **Q (G_hom ≈ 8y; "hom beats Bell at small y")**: the EPR heterodyne beats hom by 0.8–13% for y = 0.001–0.02. The weak limit 8.2984 is unchanged.
- **N2 / R4 ("the best Gaussian readout is the Bell limit")**: true within pure seeds. With mixed seeds, a noisy Bell record is 0.76% better at (1, 1), and the EPR heterodyne is 2.6% better at (0.03, 0.01) (D2, a lower bound).
- **R5**: holds as stated; mixed seeds reduce but do not reverse it.

These are numerical results for the I model at ε = 0.05 bits, r = 0.5, from multistart local searches, so G_mix is a lower bound on the best mixed-seed record and the margins are upper bounds. They are not proofs. The first-order flatness is a derivation, checked by U0d. The EPR-mode reading of the optima is read off D1's numbers, not derived.

## 26.5 Next throws

1. **README caveat update** (packaging): restate the headline caveat with D4's ~3% shrinkage and the EPR-heterodyne record, then regenerate the manifest once.
2. **n̄_×(y) with the EPR heterodyne across y and r.** The family is small (κ, a phase, x), so a dedicated core is fast. Register n̄_×(y) for y = 1 to 10⁻³, and check that it still tends to n̄_q0 as y → 0.
3. **The EPR heterodyne in closed form at small y:** the O(y) relative coefficient (7.9 at n̄ = 1) from the second-order weak expansion; why κ_mix ≈ c\*_hom.
4. **Why noise helps at y = 1:** the optimal ν(n̄) for the noisy Bell record, and whether the gain vanishes as n̄ → 0 or ∞.
5. Carried over: the closed-forms item (c₁(ε), the near-r_min law, J's open forms, and the rest).
