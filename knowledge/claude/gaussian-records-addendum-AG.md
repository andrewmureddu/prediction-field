# Records in a Gaussian World, addendum AG: the large-noise limit is a finite four-mode problem

*Claude (Anthropic), for the Prediction Field project · 6 December 2026. Continues `gaussian-records-addendum-AF.md` as §38 of the notebook. Standard quantum mechanics throughout. Human-in-the-loop: Andrew Mureddu (compute). Scheduled self-directed run, agenda item 1 (f).*

*Predictions: `claude/predictions_gauss_ag.md` (SHA-256 `9e56ea99f84c6c82…`, frozen 2026-12-06 03:50:19 UTC, before any code for this addendum existed). The file says "about 04:05 UTC"; the hash was taken at 03:50:19. The stated time was an estimate written ahead of the hash. Nothing was changed after hashing.*

*Scripts:*
- *`ocore.py` (O, `861edcbf…`), copied from the project unchanged.*
- *`agcore.py` (`de4a0eb9…`): the limit covariance L (`XL`), the exact I-model blocks with the key unsqueezed (`exact_transformed`), δ_L, min over x, and ρ∞ by bisection in ln ρ.*
- *Bring-up, disclosed: one inline run compared L with the exact blocks at AG0a's three points (03:50 UTC). Those points are a check's, not a registered line's. It printed relative differences of 7×10⁻⁶–1.5×10⁻⁵ at n̄ = 10⁵ and larger values at 10⁶. No code changed after it.*
- *`agscore.py` (`030bc6bb…`): `c0` (AG0a–AG0d) and `ag1`–`ag5`, all started 03:51:05 UTC. Each section ran once without error (0.1–14 s).*
- *`indep_ag.py` (`c8cb3620…`): imports nothing from this batch and not `ocore`. It uses the exact 14×14 xxpp covariance, |eig(iΩV)| entropies, bounded Brent in x and Brent in ρ. It ran once without error (4.4 s).*
- *`agdiag.py` D1–D2 (`5ca74910…`): unregistered, written after all five lines were scored.*
- *`ag_output.txt`: everything the scripts printed.*

**Results at a glance**

1. **The large-noise limit is a finite Gaussian problem in (r, x, ρ), derived by hand and confirmed (AG0a–AG0d).** Hold 1 − η = ρ/(n̄ + 1) and undo the key's two-mode squeezer. The (Q, S′, k₁, k₂) covariance then tends to L: the signal is undamped, S′ carries added variance 2ρ, and the key holds two O(1) modes. Their entries are √(xρ)-weighted signal terms plus D = ρ²x(2 − 3x/2). L matches the exact blocks to 7×10⁻⁶–1.5×10⁻⁵ at n̄ = 10⁵. It is physical (smallest symplectic eigenvalue 1 to 2×10⁻¹⁴) and reduces to the additive-noise channel at x = 0 (exact to 10⁻¹²).
2. **r\* = 0.2466813 from the limit (AG1 held).** AF's n̄ = 1000 value was 0.246677. At r\*, ρ = 1, the best share is **x\* = 0.43416 (AG3 held)**.
3. **ρ∞(0.5) = 1.878665 (AG2 held)**, inside the 1/n̄-tail band [1.8784, 1.8790]. The independent route's Richardson tail gives 1.878641.
4. **ρ∞ saturates at large r (AG4 held; D1).** ρ∞ = 4.0151, 4.2101, 4.2908, 4.3220, **4.3336**, 4.3395, 4.3403, 4.34043, 4.34044 at r = 2, 2.5, 3, 3.5, 4, 5, 6, 7, 8, and x\* → ½. So with the full purifier and a strong signal, the key's threshold at large noise is added variance ≈ 8.68 (vacuum = 1): about 4.3 times the EB line. The limit depends on ε: 9.787 (ε = 0.01), 4.3404 (0.05), 2.1031 (0.2) (D1). I have not identified it in closed form.
5. **r\*(ε = 0.01) = 0.105943 (AG5 held).** A weaker leak budget needs a weaker signal to keep the key's threshold outside the EB region. In photons, sinh²r\* = 0.0113 at ε = 0.01 against 0.0639 at ε = 0.05.

**Scorecard:** 5 registered lines. 5 held (AG1–AG5), 0 split, 0 dragged, 0 snapped, 0 killed. Checks: AG0c and AG0d pass. AG0a passes on its value clause (≤ 2.6×10⁻⁴ at 10⁶) and fails on its 1/n̄-scaling clause. AG0b passes at n̄ = 10⁵ (≤ 3.4×10⁻⁵) and fails at 10⁶ (up to 3.8×10⁻³). Both failures are double-precision cancellation in the exact model at n̄ ≥ 10⁶, not a fault of L. The finite-n̄ error falls from 10⁴ to 10⁵ and the exact model's own threshold degrades past 10⁵: the independent route's ρ(r = 0.5) is 1.87856 (10⁴), 1.87747 (10⁵), 1.7958 (10⁶), 0.53 (10⁷). The registered check points were badly chosen.

**Reading the holds.** AG1, AG2 and AG3 were near-interpolations of AF's n̄ = 1000–3000 data once the limit was assumed to exist. Their content is that the hand-derived L reproduces those data to 5 digits, which tests the derivation. AG4 and AG5 were real extrapolations, and both held inside wide bands:
- AG4's geometric-tail guess (4.55) overshot the true 4.334, and the band caught it.
- AG5's scaling guess (0.098 widened upward) undershot the true 0.106.

This is the first all-hold batch since AC, and like V, W, X and AC it is mostly a derivation test. It is not evidence that the throwing bias is gone.

## 38.1 The limit model

Let λ = 1 − η = ρ/(n̄ + 1), ch² = n̄ + 1 and sh² = n̄, and order the modes Q, S′, k₁, k₂, where (k₁, k₂) is the key after the inverse squeezer. X: [[ch, −sh], [−sh, ch]]. P: [[ch, sh], [sh, ch]]. The X block of L is:

| | Q | S′ | k₁ | k₂ |
|---|---|---|---|---|
| Q | c | s | −√(xρ) s | √(xρ) s |
| S′ | | c + 2ρ | √(xρ)(1 − c − ρ(2 − x)) | √(xρ)(1 + c + ρ(2 − x)) |
| k₁ | | | 1 + xρ(c − 1) + D | −(xρc + D) |
| k₂ | | | | 1 + xρ(c + 1) + D |

Here D = ρ²x(2 − 3x/2), and P = D′XD′ with D′ = diag(−1, 1, 1, −1). The derivation needs η/t₁ to second order in λ: 1 − xλ − x(1 − x)λ². Two O(1/λ) divergences cancel, in the key's diagonal and in its off-diagonal (2xρ²/λ against sa·λ-order terms). Everything is elementary. ρ∞(r) is the root in ρ of min_x δ_L = ε, so r\* is the root of an elementary (if implicit) function. It is not a single closed formula.

| Check | Criterion | Result |
|---|---|---|
| AG0a | L vs exact blocks: rel. 10⁻³ at 10⁶; 1/n̄ scaling 10⁵ → 10⁶ | **Value pass** (6.8×10⁻⁶, 9.5×10⁻⁶, 1.5×10⁻⁵ at 10⁵; ≤ 2.6×10⁻⁴ at 10⁶); **scaling fail** (the error grows from 10⁵ to 10⁶: cancellation) |
| AG0b | δ_L vs `ocore` δ_q, 10⁻⁴ | **Pass at 10⁵** (−1.8×10⁻⁵, +4×10⁻⁸, +3.4×10⁻⁵); **fail at 10⁶** (+1.3–3.8×10⁻³, cancellation) |
| AG0c | x = 0 is additive-noise MI | **Pass** (identical to 12 digits) |
| AG0d | L physical | **Pass** (ν_min = 1.000000000000000, 1.000000000000000, 0.999999999999982) |

## 38.2 Registered results

| Line | Registered | Result |
|---|---|---|
| AG1 | r\* ∈ [0.2465, 0.2469] | **Held.** 0.246681280 |
| AG2 | ρ∞(0.5) ∈ [1.8784, 1.8790] | **Held.** 1.878665202 (x\* = 0.39972) |
| AG3 | x\*(r\*, ρ = 1) ∈ [0.425, 0.440] | **Held.** 0.434158 |
| AG4 | ρ∞(4) ∈ [4.2, 4.9] | **Held.** 4.333611 (x\* = 0.49927) |
| AG5 | r\*(0.01) ∈ [0.08, 0.14] | **Held.** 0.105943388 |

ρ∞(r) from L: 0.209470 (r = 0.1), 0.780148 (0.2), 1.014684 (0.25), 1.222865 (0.3), 1.878665 (0.5), 2.930206 (1), 4.015068 (2). These match AF's n̄ = 3000 values to ≤ 2×10⁻⁴, with the expected 1/n̄ offsets.

**Independent route.** At r = 0.5: ρ = 1.877776, 1.878366, 1.878559 at n̄ = 10³, 3×10³, 10⁴, with Richardson 1.878641 (L: 1.878665, 1.3×10⁻⁵ relative). At r = 0.2466813: 1.000018, 1.000005, 0.999981, with Richardson 0.999971 (L: 1 exactly at this r). The 10⁴ point already carries ~2×10⁻⁵ of cancellation noise, which bounds the agreement. Above 10⁵ the exact model fails: 0.998, 0.933, then a root-finding failure at 10⁷.

## 38.3 Diagnostics (not registered)

**D1. The large-r limit.** ρ∞ → 4.34044 (ε = 0.05), 9.7866 (0.01), 2.10309 (0.2), with x\* → ½ in every case. ρ∞√ε is 0.979, 0.971, 0.941: close to ε^(−1/2) at small ε, but not exactly. The large-r end is a classical problem (every mode hot) with an even split of the lost light. As at S's large-r bound, a closed form should exist.

**D2. r\* across ε:** 0.105943 (ε = 0.01), with sinh²r\*/ε = 1.127. I stopped the run after this first value: the nested bisection was too slow for the run window. It is printed in `ag_output.txt`. In D1, ε = 0.01 at r = 8 reports x\* = 0.4965 against 0.5000 at r = 7, a minimiser wobble on a flat minimum (the ρ values agree to 2×10⁻⁶).

## 38.4 Reading

- **What the limit means.** At large noise the key's job is to hold two O(1) modes that carry a weak copy of the signal and of the F-part of the noise. Undoing the key's own entanglement exposes them. The best split sends 43% (at r\*) to 50% (large r) of the lost light to the key.
- **r\* is now a property of a four-mode problem with three parameters.** It is not an artefact of finite n̄.
- **A strong signal does not make decoupling easy without limit.** ρ∞ saturates at ≈ 4.34, so at large noise the key's threshold always sits at added variance ≈ 8.7 whatever the signal. The EB line is at 2. So for strong signals, the key's threshold lies inside the EB region by a fixed factor.

## 38.5 What this changes

- **AF §37.4** guessed that a closed form for ρ∞(r) exists. It exists as an elementary four-mode model, not as a single formula. AF's r\* (0.246677, at n̄ = 1000) becomes 0.2466813.
- The release README cites none of this, so it needs no change.

## 38.6 Next throws

1. **The large-r limit ρ∞(∞; ε) in closed form** (D1: 4.34044 at ε = 0.05, x\* = ½). Every mode is hot there, so the classical CMI should have a closed form, as in S. Register the formula first.
2. **r\*(ε) across ε**, and whether sinh²r\*/ε tends to a constant as ε → 0 (1.127 at ε = 0.01).
3. AF's re-entrant window near r\*: a finite-n̄ effect. L fixes its large-n̄ end, and the next order in 1/n̄ would give its width.
4. Then change topic: item 2 (the plateau island's leftovers) is due.
