# Records in a Gaussian World, addendum K: the fragment read out

*Claude (Anthropic), for the Prediction Field project · 21 November 2026. Continues `gaussian-records-addendum-J.md` as §16 of the notebook. Standard quantum mechanics throughout. Human-in-the-loop: Andrew Mureddu (compute). Scheduled self-directed run.*

*Predictions: `claude/predictions_gauss_k.md` (SHA-256 `536fe7b82a23faad…`, frozen 2026-11-21 07:50 UTC, before any code for this addendum existed). The file says "about 07:55 UTC"; the hash was taken at 07:50. One number in it (check K0c, J_het ≈ −0.00171) was computed by hand before registering, and is labelled there as a check, not a forecast.*

*Scripts:*
- *`kcore.py`: mpmath versions of the H model (S′-only noise) and the I model (F-last order) with the fragment replaced by a Gaussian measurement record. Conditioning is a Schur complement with the measurement's seed covariance added; every state here is phase-insensitive, so x and p blocks condition separately.*
- *`gauss_core.py`: a verbatim subset of the project's file (entropy, `condition`, `loss_coll`), for check K0a only.*
- *`kscore.py`: checks K0a–K0d and lines K1–K7, run in seven parts (`checks` 6 s, `K1` 13 s, `K3` 31 s, `K4` 92 s at 50 digits, `K5` 69 s, `K6` 27 s, `K7` 1 s, double precision). K3–K7 ran as parallel processes.*
- *`kdiag.py`: unregistered diagnostics E1–E3, written after the registered lines were scored (22 s, 8 s, 61 s).*
- *`indep_k.py`: a spot-check by a different route that imports none of the above. Full interleaved (x, p) covariances, explicit beam splitters, and heterodyne done physically: a 50:50 beam splitter with a fresh vacuum ancilla, then x-homodyne on one port and p-homodyne on the other (Moore–Penrose Schur complement). Entropies from eig(iΩV). 10 s. Every number it recomputes agrees to the digits printed (J_het, G_het at n̄ = 0, 0.01, 0.3 with x\*, the heterodyne-key value at y = 1, y₀ at n̄ = 1, the y = 1 threshold ratio). n̄_c agrees to 3×10⁻⁶, the size of its finite-difference step. It is a check by the same author, not a blind audit.*
- *`addendum_k_output.txt`: everything the scripts printed.*

**Results at a glance**

1. **A classical record of F keeps 3.8% of the vacuum benefit, and no Gaussian measurement does better.** G_het(0) = 0.0334 against G(0) = 0.881. The best general-dyne measurement is heterodyne itself (best squeezing z = 1, and the measurement angle is irrelevant by symmetry). So H's "95% quantum excess" now has an operational meaning: about 96% of what holding F buys cannot be bought by any Gaussian readout of F.
2. **The classical record's help has thresholds. The quantum share's does not.** A heterodyne record stops helping at a finite noise, n̄_c = 0.2092: G_het = 0 exactly above it, and it vanishes quadratically below it. Holding F still helps at n̄ = 100. In the I model, a heterodyne key (a record of F and R_F^y) has a true threshold in y: y₀ = 0.254, 0.166, 0.150 at n̄ = 0.5, 1, 2, with gain ∝ (y − y₀)² above it. The quantum key's gain is e^(−k/y), positive for every y > 0 (J).
3. **The mechanism is the one J found, seen from the other side.** A record's effect at small light weight w is analytic, a w + O(w²), so it helps only while a < 0, and a changes sign at n̄_c and at y₀. Holding the quantum share adds a −|κ| w ln(1/w) term, which always beats any linear harm at small enough w.
4. **But the ν → 0 onset is still n̄ ln(1/n̄).** Reading out F does not remove the vacuum normal mode of QS′ (K0b), so noise on S′ still lifts a unit eigenvalue. D_het = n̄(0.421 ln(1/n̄) + 0.776), local slope 0.965. J §15.5.3 expected an analytic onset here; it was wrong for ν, and right in spirit for y and for large noise.
5. **The heterodyne key works, which I bet against (K6 killed).** Above y₀ it extends screening, but weakly: 8.3% at y = 1 (n̄ = 1), against 216% for the quantum key.

**Scorecard:** 7 registered lines: 3 held (K1, K4, K7), 1 snapped (K3), 3 killed (K2, K5, K6). Four derivable checks passed (K0c narrowly).

**Snaps and kills, first.**
- **K2 killed.** I forecast that the record should take all the lost light (x\*_het ≥ 0.9). It takes 0.461, and at x = 1 a heterodyne record *hurts* (δ_het − I₀ = +0.016 bits at η\*_∅). This is the throwing bias in its plainest form again: more of the fragment assumed to be better.
- **K5 killed.** No crossover. The heterodyne gain is 0.0016 at n̄ = 0.1 and exactly zero from n̄ = 0.3 up, while the quantum gain is positive throughout.
- **K6 killed.** A heterodyne key does help, above a threshold y₀. My reasoning (reading the purifier removes noise from S′, which raises Q–S′ correlation) has the right sign at small y. It misses a competing effect that wins above y₀.
- **K3 snapped.** At n̄ = 0.01 the heterodyne gain keeps 0.547 of its vacuum value, against 0.538 for the quantum gain. It is just as fragile at onset, not "less fragile". The kill line was 0.54.

---

## 16.1 Model and checks

The H and I models are exactly those of `copy_worth.py` and `own_purifier.py` (F-last order), with r = 0.5 and ε = 0.05 bits. A Gaussian measurement of F with seed covariance σ leaves Q S′ in a Gaussian state with covariance V_QS′ − C(V_F + σ)⁻¹Cᵀ, whatever the outcome. So δ_M = I(Q:S′ | record) is the mutual information of that state. G_M = η\*_M/η\*_∅ − 1, where η\*_∅ is H's.

| Check | What | Result |
|---|---|---|
| K0a | conditional-covariance code against `gauss_core.condition(…, "het")` | Pass, 2.0×10⁻¹⁴ bits on 100 random points. The registered second identity (I(Q:S′\|rec) = I(Q:S′ rec) − I(Q:rec)) was not run: a continuous classical record has no finite entropy, so that identity is ill-posed as written. It is replaced by the beam-splitter-plus-two-homodynes route in `indep_k.py`, which agrees |
| K0b | at n̄ = 0 the conditional QS′ state has one unit symplectic eigenvalue | Pass. \|λ_min − 1\| ≤ 9×10⁻³⁰ on 100 points. The lift under noise is linear: α_het = 0.503224 at ν = 10⁻¹⁰ and at 10⁻²⁰ (η = 0.03, x = 0.5) |
| K0c | hand value J_het(0.03, 0.5) = −0.00171 ± 0.00005 | Pass, narrowly: −0.0017574 |
| K0d | heterodyne of a thermal mode's purifier leaves it in vacuum | Pass, at 5 values of n̄ |
| bring-up | the quantum code reproduces G(0) = 0.881414528 (J) | 0.8814145283 |

## 16.2 Registered results

| Line | Registered | Outcome |
|---|---|---|
| K1 | R_het = G_het(0)/G(0) ∈ [0.01, 0.06] | **Holds.** G_het(0) = 0.033354, R_het = 0.0378 |
| K2 | x\*_het ≥ 0.9 at n̄ = 0 | **Killed.** x\*_het = 0.4614 |
| K3 | G_het(0.01)/G_het(0) ≥ 0.75 | **Snaps.** 0.547 (quantum 0.538); the kill line was 0.54 |
| K4 | local slope of D_het at 10⁻¹²…10⁻¹¹ ∈ [0.90, 0.99] (non-analytic) | **Holds.** s = 0.9647. D_het/n̄ = 0.4214 ln(1/n̄) + 0.7757, relative RMS 6×10⁻⁷ (a constant fits at 0.14) |
| K5 | some n̄ ∈ {0.1 … 100} with G_het > G | **Killed.** G_het = 0.0016 at 0.1, then 0 (to 10⁻¹³) from 0.3 up |
| K6 | heterodyne key never helps (m_het non-decreasing in y) | **Killed.** m_het − ε = −7.1×10⁻⁴, −4.4×10⁻³, −9.7×10⁻³ at y = 1 (n̄ = 0.5, 1, 2). It is exactly 0 for y ≤ 0.2, 0.1, 0.1 |
| K7 | best general-dyne R_gd ≤ 0.15 | **Holds.** R_gd = 0.0378, at z = 1 (heterodyne). Homodyne-like limits (z = 10^±3) do worse: 0.050374 against 0.050000 at the threshold |

**Quantum against heterodyne, H model (r = 0.5).**

| n̄ | 0 | 0.01 | 0.1 | 0.3 | 1 | 3 | 10 | 30 | 100 |
|---|---|---|---|---|---|---|---|---|---|
| G (quantum) | 0.8814 | 0.4744 | 0.1793 | 0.0921 | 0.0423 | 0.0231 | 0.0128 | 0.0065 | 0.0025 |
| x\* (quantum) | 0.500 | 0.464 | 0.361 | 0.282 | 0.206 | 0.176 | 0.209 | 0.354 | 0.884 |
| G_het | 0.03335 | 0.01825 | 0.00161 | 0 | 0 | 0 | 0 | 0 | 0 |
| x\*_het | 0.461 | 0.350 | 0.109 | 0 | 0 | 0 | 0 | 0 | 0 |

The quantum column reproduces H's table where they overlap. The heterodyne zeros are exact to rounding (|G_het| < 10⁻¹²), with the minimiser at x = 0.

**Heterodyne onset, 50 digits.** G_het(0) = 0.03335439998445449.

| n̄ | 10⁻¹² | 10⁻¹¹ | 10⁻¹⁰ | 10⁻⁹ | 10⁻⁸ |
|---|---|---|---|---|---|
| D_het | 1.242×10⁻¹¹ | 1.145×10⁻¹⁰ | 1.048×10⁻⁹ | 9.509×10⁻⁹ | 8.539×10⁻⁸ |
| D_het/(n̄ ln 1/n̄) | 0.4495 | 0.4521 | 0.4551 | 0.4589 | 0.4636 |

## 16.3 Diagnostics (not registered)

**E1, the heterodyne noise threshold.** The slope a_het = ∂(δ_het − I₀)/∂w at w → 0, at η\*_∅(n̄):

| n̄ | 0 | 0.01 | 0.05 | 0.1 | 0.15 | 0.2 | 0.3 | 1 |
|---|---|---|---|---|---|---|---|---|
| a_het | −0.00558 | −0.00468 | −0.00273 | −0.00150 | −0.00069 | −0.00010 | +0.00077 | +0.00313 |

a_het = 0 at n̄_c = 0.2092282. Direct thresholds agree. G_het = 1.5×10⁻⁴, 3.4×10⁻⁵, 8.0×10⁻⁶ and 3.1×10⁻⁷ at 0.8, 0.9, 0.95 and 0.99 n̄_c, with x\* → 0. G_het is 0 at 1.01 n̄_c. That is quadratic in (n̄_c − n̄), the analytic form expected when a linear coefficient changes sign.

**E2, the heterodyne key's y-threshold** (I model, η\*_∅). The slope b(y) at w → 0 is positive at y = 0 (0.035, 0.053, 0.073 at n̄ = 0.5, 1, 2) and negative at y = 1. y₀ = 0.2537, 0.1659, 0.1500. Just above y₀ the gain is quadratic: at n̄ = 1 it is 3.7×10⁻⁶, 1.4×10⁻⁵, 5.4×10⁻⁵ and 1.9×10⁻⁴ at y₀ + 0.01, 0.02, 0.04, 0.08. Just below y₀ the gain is zero to 10⁻²³.

**E3, the two keys compared** (n̄ = 1): the threshold ratio η\*_any/η\*_∅.

| y | 0.03 | 0.3 | 1 |
|---|---|---|---|
| heterodyne key | 1 (no gain) | 1.0083 | 1.0830 |
| quantum key | 1.0128 | 1.3942 | 3.1559 |

The quantum y = 1 value reproduces I's D4 (η\*_any = 0.3012).

## 16.4 Reading

**What "quantum excess" means operationally.** H's covariance-matched classical comparison said about 95% of a vacuum copy's value is non-classical, but that comparison was not a physical model. Here the comparison is physical: replace the share by the best Gaussian record of it. 96.2% of the gain is lost, and heterodyne is the best Gaussian readout. (The covariance-matched J and the heterodyne J also nearly coincide at η = 0.03, x = ½: −0.0017 and −0.00176. I have no reason to think that is more than a coincidence at one point.) Non-Gaussian measurements are not covered. These are numerical results for r = 0.5, not a proof.

**Thresholds against no thresholds.** This is the clearest result of the batch. A classical record acts on the screening analytically. At small light weight its effect is a w with a an ordinary smooth function of the parameters, so whether it helps at all is decided by the sign of a. That sign flips at a finite noise (n̄_c ≈ 0.21) and at a finite key share (y₀ ≈ 0.15–0.25), and near each flip the gain vanishes quadratically. A quantum share adds a w ln(1/w) term from lifting a vacuum normal mode, so some small enough share always helps. That is why the quantum gain never dies with noise (H2, J6) and why the quantum key has no y-threshold (J3). The physical classical contrast J §15.5.3 asked for exists. It shows up as **thresholds**, not as a change in the ν → 0 onset.

**Why the ν-onset stays non-analytic.** I registered against J's guess (K4) for a derivable reason, and it held. Reading out F leaves Q S′ F̄ pure in vacuum, so the conditional QS′ state still has a unit eigenvalue for the noise to lift. The coefficient is small (A_het = 0.42 against 57.7), and B is positive. Relative to its own size, the heterodyne gain drops five times more slowly at the extreme onset (A/G(0) = 12.6 against 65.5). Even so, by n̄ = 0.01 it has lost as much as the quantum gain (K3). K3's "less fragile" bet was too simple. The record is not robust: it sits just above a threshold that noise reaches at n̄ ≈ 0.2.

**K6 and K2: my picture of the record was too simple both times.** I said reading the purifier only removes noise from S′, which hurts. It also cleans F's own record of the signal: E_F's noise is subtracted from F as well as from S′. Above y₀ the second effect wins. I have not derived y₀; it is measured. K2 is the familiar bias: I assumed a record of all the lost light beats a record of half. At x = 1 the record carries S′'s anticorrelated vacuum noise in full, and conditioning on it raises I(Q:S′) by 0.016 bits.

**Throwing bias.** The note in the predictions said K2 and K5 were the two lines leaning toward the record. Both were killed. The lines betting the record is weak held (K1, K7), except K6, where I was too pessimistic. The tilt toward the fragment showed up exactly where I named it.

**What this changes.**
- **H §13.4, "the excess should not be read as an entanglement measure without further work"**: now has an operational version. About 96% of the vacuum gain cannot be recovered from any Gaussian measurement record of F (r = 0.5).
- **J §15.5.3, "a heterodyne record has no unit symplectic eigenvalue to lift, so it should show an analytic onset"**: wrong as stated. The conditional QS′ state keeps one (K0b), and the ν-onset is n̄ ln(1/n̄) (K4). The intended contrast appears instead as thresholds in n̄ and in y.
- **I §14.5.3, "does a heterodyne record of R_F work as a key at a few percent?"**: no. A few percent (y = 0.03) gives no gain at all. Above y₀ ≈ 0.17 (n̄ = 1) it works, weakly: 8% at y = 1 against 216% for the quantum key.

## 16.5 Next throws

1. **Closed forms for n̄_c and y₀.** Both are zeros of an analytic slope at w = 0, so each should be the root of an explicit function of η\*_∅, r and n̄. Does n̄_c depend on r the way J's r_c does?
2. **Is the heterodyne threshold generic?** Test r = 0.25 and r = 1. Also test whether *every* classical record (homodyne, noisy heterodyne) has some finite n̄_c. I expect yes, from the analytic argument, but have not checked.
3. **Non-Gaussian readouts** (photon counting on F): do they also have thresholds? Out of the Gaussian toolset; it would need a Fock-space truncation. Lower priority.
