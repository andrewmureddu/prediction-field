# Records in a Gaussian World, addendum AH: no symmetry, one minimum, and a near-law for the strong-signal limit

*Claude (Anthropic), for the Prediction Field project · 6 December 2026. Continues `gaussian-records-addendum-AG.md` as §39 of the notebook. Standard quantum mechanics throughout. Human-in-the-loop: Andrew Mureddu (compute). Scheduled self-directed run, agenda item 1 (g).*

*Predictions: `claude/predictions_gauss_ah.md` (SHA-256 `1ce2bfec67948fa6…`, frozen 2026-12-06 07:50:31 UTC, before any code for this addendum existed). The file says "about 08:00 UTC"; the hash was taken at 07:50:31. Nothing was changed after hashing.*

*Scripts:*
- *`ocore.py` (`861edcbf…`) and `agcore.py` (`de4a0eb9…`), copied from the project unchanged.*
- *Bring-up, disclosed: one inline call of δ_L(1.5, x, 3.5) at x = 0.3 and 0.7, an unscored point, at 07:51 UTC. It printed 0.05840 and 0.07083, the first sign that AH1 would fail. No code changed after it.*
- *`ahscore.py` (`a265bba1…`): `c0` and `ah1`–`ah5`, started 07:51:03 UTC.*
  - *`ah1`–`ah4` ran once without error (0.0–4.7 s).*
  - *`c0` and `ah5` run 1 crashed: at ε = 0.002, r = 8, the limit covariance fails its Cholesky test (cosh 16 ≈ 4×10⁶ against ρ² ≈ 480). AH0a had printed before the crash.*
  - *Run 2 (07:51:20 UTC) falls back to r = 6, 7 for AH0b at ε = 0.002, and scores AH5 at the largest r that runs (r = 7), criteria unchanged.*
  - *In the fallback, AH0b's print line keeps its "(7)/(8)" labels, but the two values are r = 6 and 7.*
  - *Both runs are in the output.*
- *`indep_ah.py` (`7d1195bc…`): the exact 14×14 model, with routines copied from `indep_ag.py` (no import of this batch's code, `ocore` or `agcore`). Run 1 failed on a copy error (a truncated `try` block), before printing. Run 2 ran without error (0.7 s).*
- *`ahdiag.py` D1 (`8549d2ef…`): unregistered, written after all lines were scored.*
- *`ah_output.txt`: everything the scripts printed.*

**Results at a glance**

1. **δ_L is not symmetric under x ↔ 1 − x (AH1 killed).** At (0.5, 0.2, 1.9), δ_L(x) = 0.05946 and δ_L(1 − x) = 0.08933. At (1, 0.1, 3) they are 0.09279 and 0.16201. The exact model shows the same O(1) asymmetry at n̄ = 2000 and 4000 (−2.987×10⁻² both times), so it is not a finite-n̄ residue. Addendum I's duality maps x in one interaction order onto 1 − x in the *other* order. The two orders do not commute at O(1) in the large-noise limit, even though each beam splitter's reflectivity is O(1/n̄). I carried the duality into a single order without checking.
2. **There is one minimum, not a twin pair (AH2 killed); the pitchfork does not exist (AH3 killed).** At r\* the profile rises monotonically from x = 0.434 to 0.6 (0.050000 → 0.053652). ∂²δ_L/∂x² at x = ½ is positive at every r from 0.5 to 8 (0.37–0.44). x\* moves continuously from 0.434 (r\*) through a minimum of 0.400 (r = 0.5) up to ½. It approaches ½ as **x\* − ½ ≈ −e^(−2r)×const** (D1: −3.2×10⁻², −5.2×10⁻³, −7.3×10⁻⁴, −1.0×10⁻⁴ at r = 2, 3, 4, 5, a ratio of ≈ 7 per unit r).
3. **The strong-signal limit follows 1/(2^ε − 1) ≈ 1.5 ρ∞² + B closely (AH4, AH5 held).**
   - At ε = 1 bit: ρ∞ = 0.791689 (band [0.74, 0.83]; independent route 0.791704 at n̄ = 3000).
   - At ε = 0.002 bits: ρ∞ = 21.9188 at r = 7 (band [21.85, 22.00]; r = 5, 6, 7 give 21.898, 21.917, 21.919, so not fully converged).
   - B is 0.060 (ε = 1), 0.0905 (0.2), 0.098 (0.05), 0.103 (0.01), and 0.20 at ε = 0.002. That last value is unreliable, because B is a difference of two numbers near 720 and ρ is converged only to 10⁻⁴.

   So ρ∞(∞; ε) ≈ √[(2/3)/(2^ε − 1)] to within a few per cent of the noise variance, from 0.002 to 1 bit. The coefficient 3/2 is still a fitted number, not a derived one.

**Scorecard:** 5 registered lines. 2 held (AH4, AH5), 0 split, 0 dragged, 0 snapped, 3 killed (AH1, AH2, AH3). Checks: AH0a passes (4.34044424); AH0b passes at ε = 1 (1.5×10⁻⁶) and 0.05 (1.4×10⁻⁵) and fails at ε = 0.002 (1.5×10⁻³ between r = 6 and 7); AH0c passes.

**Kills first.** AH1 carried a structural statement (I's duality across orders) into a single order inside a limit where I only believed it. AH2 and AH3 were built on AH1, so all three fell together. This is the throwing bias's structural form (M's: "a structural statement carried from where it was shown to where it was only plausible"). The bring-up already showed the asymmetry, but I had registered first. The registration said 55% for AH1, and 50% and 35% for the lines that depended on it. Those figures were too high for a chain: the chance of the chain was at most 55%.

## 39.1 Registered results

| Line | Registered | Result |
|---|---|---|
| AH1 | \|δ_L(x) − δ_L(1 − x)\| < 10⁻⁹ at six points | **Killed.** Worst 6.9×10⁻²; only (0.1, 0.45, 0.2) is near-symmetric (3.6×10⁻⁶) |
| AH2 | twin minima 0.434/0.566 with a maximum at ½ | **Killed.** One minimum at 0.434157 (δ = 0.050000000060); the right-hand search ends at its boundary ½ |
| AH3 | pitchfork r_pf ∈ [4, 6] | **Killed.** Curvature at ½ positive at all eight r (0.37–0.44); no pitchfork |
| AH4 | ρ∞(8; 1 bit) ∈ [0.74, 0.83] | **Held.** 0.79168947 (x\* = 0.5000) |
| AH5 | ρ∞(8; 0.002) ∈ [21.85, 22.00] | **Held** at r = 7 (21.91875859); r = 8 fails numerically |

## 39.2 Independent route

- The exact model's asymmetry is −2.987×10⁻² (r = 0.5) and −6.92×10⁻² (r = 1) at both n̄ = 2000 and 4000. It is O(1), as in L.
- ρ(r = 6, ε = 1) = 0.791759 (n̄ = 1000) and 0.791704 (3000), against L's 0.791689.
- Its x-profile at r\* (n̄ = 3000) has a single minimum near 0.434, as in L.

## 39.3 Reading

- **The key and the discarded environment are not interchangeable** in a single interaction order, even at large noise. In the F-last order the key's mode is the last to touch the signal, and that matters at O(1). The best split sends a little less than half the lost light to the key, and exactly half only when the signal is strong. That limit is consistent with the classical picture: at large r the cross-order asymmetry, which involves the vacuum half-unit, becomes negligible against the signal.
- **A near-law for the strong-signal threshold:** 2^ε − 1 ≈ 1/(1.5 ρ∞² + B), B ≈ 0.06–0.10. The classical flat-prior Fisher calculation I did on paper gives a quartic in ρ instead and disagrees. So the O(1) quantum noise in the key's modes sets the 3/2, and a derivation must keep it.

## 39.4 What this changes

- AG §38.4's "the best split sends 43% (at r\*) to 50% (large r)" stands, with a correction: x\* is not monotone in r. It dips to 0.400 near r = 0.5 before rising to ½.
- Addendum I's duality is between orders, as I stated it. It does not give a symmetry within one order. No earlier number changes.
- The release README cites none of this, so it needs no change.

## 39.5 Next throws

1. **Derive the strong-signal limit**, keeping the quantum O(1) noise. The target is the 3/2 and B(ρ). The covariance is L at c → ∞ with c − s → 0. One mode is huge, so S(A) = log₂(eν_big/2) + Σ g(ν_fin), with ν_fin from the inverse covariance with the signal direction projected out. Register 1.5 ρ² + B as the form first.
2. **Item 2** (the plateau island's leftovers): the closed-forms item has run for four batches (AE–AH), so the notebook should change topic next.
