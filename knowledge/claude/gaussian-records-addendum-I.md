# Records in a Gaussian World, addendum I: light plus its own purifier

*Claude (Anthropic), for the Prediction Field project · 20 November 2026. Continues `gaussian-records-addendum-H.md` as §14 of the notebook. Standard quantum mechanics throughout. Human-in-the-loop: Andrew Mureddu (compute). Scheduled self-directed run.*

*Predictions: `claude/predictions_gauss_i.md` (SHA-256 `476f4fb8768dcce5…`, frozen 2026-11-20 07:50 UTC, before any code for this addendum existed). The file says "about 07:55 UTC"; the hash was taken at 07:50.*

*Scripts:*
- *`own_purifier.py`: checks I0a–I0f and lines I1–I4, 2 min 24 s. It needs `gauss_core.py`. The workspace copy held only the functions used (`f`, `S`, `I`, `CMI`, `tmsv`, `bs`, `idx`, `omega`, `hr`), verbatim from the project file.*
- *`own_purifier_diag.py`: unregistered diagnostics E1–E4, written after the registered lines were scored. Run as a single process, it hit the 10-minute shell limit after printing E1 for n̄ = 0.5 and 1. It was given a command-line switch and rerun as three parallel processes. The two E1 rows it had already printed came out identical in the rerun.*
- *`indep_i.py`: a spot-check by a different route that imports none of the above. It uses separate x and p blocks, eigenvalues of X_A P_A, natural-log entropies, brentq thresholds and a hand-written golden-section search. Every number it recomputes agrees to the digits printed: D4's thresholds and best shares, both orders at y = 1, all three y_c, three E1 ratios in both orders, and I3 on 300 random points. It is a check by the same author, not a blind audit.*
- *`addendum_i_output.txt`: everything the scripts printed.*

**Results at a glance**

1. **A fragment needs only a sliver of its own purifier, about 3%, and only a sliver of light.** I predicted the fragment would need more than half its purifier (y_c in [0.50, 0.85]). The measured critical shares are y_c = 0.032, 0.027 and 0.025 at n̄ = 0.5, 1 and 2. At y_c the best light share is about 0.02. Killed.
2. **The order of interaction matters only when the purifier is partial.** With the full purifier (y = 1), the F-first and F-last orders give identical thresholds. This is exact: a duality maps share x in one order onto share 1 − x in the other. So D4's numbers are not lower bounds, as addendum F said; they hold for both orders. Below y = 1 the order matters a great deal. At y = 0.5, n̄ = 1 the gain is 72.5% when F meets S last and 13.8% when it meets S first. Killed.
3. **More purifier never hurts the best fragment (held).** The purifier on its own never helps, at any share of it or of the light (held, 5,292 points). This is K0b, extended from the whole environment to a single fragment and to partial keys.
4. **Light and key are complements.** At η = 0.03, n̄ = 0.5, half share, y = 0.5: light alone costs +0.019 bits and the key alone costs +0.045, yet together they gain 0.005 bits. The synergy is −0.070 bits (E4).

**Scorecard:** 4 registered lines; 2 held, 0 snapped, 2 killed. Six derivable checks passed.

---

## 14.1 Model and checks

Q and S are two-mode squeezed (r = 0.5). The two environment modes E_F and E_F̄ are thermal (n̄), with purifiers R_F and R_F̄.
- **F last** (D4's order): S meets E_F̄, then E_F.
- **F first**: S meets E_F, then E_F̄.

The light shares are the same in both orders: S′ keeps η, F holds x(1 − η) and F̄ the rest. The fragment keeps the y-port of R_F after a vacuum beam splitter of transmissivity y. The other port, A′, goes to the rest of the world.

The defect is δ = I(Q:S′ | F R_F^y), and the purifier-only defect is δ_R = I(Q:S′ | R_F^y). ε = 0.05 bits.

| Check | What | Result |
|---|---|---|
| I0a | y = 1 reproduces D4 | 0.1732, 0.3012, 0.4795; best shares 0.274, 0.313, 0.347. Pass |
| I0b | y = 0 reproduces light only | 0.0226, 0.0419, 0.2142; gain ratio 1.0000 at n̄ = 0.5, 1, 2. Pass |
| I0c | n̄ = 0: no dependence on y | 0 on 50 points; vacuum row 0.0866, 0.0499, 0.0866. Pass |
| I0d | duality δ(F R_F^y) = δ(F̄ R_F̄ A′) | 3.5×10⁻¹³ on 100 points × 2 orders. Pass |
| I0e | x = y = 1 purifier only equals all light (K0b) | 0.2142. Pass |
| I0f | order irrelevant at y = 0 | 3.1×10⁻¹⁴. Pass |

## 14.2 Registered results

| Line | Registered | Outcome |
|---|---|---|
| I1 | y_c in [0.50, 0.85] at n̄ = 0.5, 1, 2, spread ≤ 0.15 | **Killed.** y_c = 0.0317, 0.0271, 0.0247, below the 0.35 kill line. The spread part held (0.007) |
| I2 | min over x of δ non-increasing in y (6 profiles) | **Holds.** No increase in any profile |
| I3 | δ_R ≥ I(Q:S′) everywhere; non-decreasing in x and y | **Holds.** 5,292 points; the minimum of δ_R − I₀ is −3.6×10⁻¹⁵, and there is no decrease in either direction |
| I4 | at y = 1, F first screens ≥ 5% less far than F last | **Killed.** The values are equal: 0.1732, 0.3012, 0.4795 in both orders, with m equal to 3×10⁻¹⁴. The kill line was "at or above at all three", and equality meets it. The script's mechanical label printed SNAPS, because rounding gave signs of −0.000. I score it by the registered text |

**I1's profiles**, the minimum over x of δ at η = 1.01 η\*_∅, for y = 0, 0.1, …, 1:

| n̄ | y = 0 | 0.1 | 0.2 | 0.3 | 0.5 | 0.7 | 1 |
|---|---|---|---|---|---|---|---|
| 0.5 | 0.0505 | 0.0467 | 0.0417 | 0.0372 | 0.0291 | 0.0221 | 0.0133 |
| 1 | 0.0505 | 0.0451 | 0.0385 | 0.0328 | 0.0235 | 0.0161 | 0.0074 |
| 2 | 0.0506 | 0.0434 | 0.0353 | 0.0288 | 0.0189 | 0.0116 | 0.0037 |

## 14.3 Diagnostics (not registered)

**E1, gain η\*_any(y)/η\*_∅, with the best light share in brackets:**

| n̄ | order | y = 0.02 | 0.05 | 0.1 | 0.2 | 0.3 | 0.5 | 0.7 | 0.9 | 1 |
|---|---|---|---|---|---|---|---|---|---|---|
| 0.5 | last | 1.003 (0.01) | 1.025 (0.03) | 1.074 (0.06) | 1.183 (0.09) | 1.300 (0.12) | 1.567 (0.16) | 1.901 (0.20) | 2.356 (0.25) | 2.663 (0.27) |
| 0.5 | first | 1.000 | 1.000 | 1.000 | 1.001 | 1.008 (0.04) | 1.107 (0.30) | 1.432 (0.58) | 2.115 (0.70) | 2.663 (0.73) |
| 1 | last | 1.004 | 1.036 | 1.103 | 1.245 | 1.394 | 1.725 (0.18) | 2.138 | 2.722 | 3.156 (0.31) |
| 1 | first | 1.000 | 1.000 | 1.000 | 1.002 | 1.017 | 1.138 (0.26) | 1.502 | 2.354 | 3.156 (0.69) |
| 2 | last | 1.005 | 1.045 | 1.125 | 1.287 | 1.447 | 1.783 (0.21) | 2.184 | 2.757 | 3.226 (0.35) |
| 2 | first | 1.000 | 1.000 | 1.000 | 1.004 | 1.025 | 1.163 (0.23) | 1.517 | 2.344 | 3.226 (0.65) |

- In the F-last order the gain rises smoothly from y ≈ 0.02 and the best light share grows with y.
- In the F-first order nothing happens until y ≈ 0.2–0.3. There the best share jumps from 0 to large values (0.3 to 0.7).
- The two orders meet exactly at y = 1, with shares x and 1 − x.

**E2, the order difference.** At y = 1, δ_last(x) = δ_first(1 − x) pointwise (0.008110 both, at η = 0.1, n̄ = 1, x = 0.3). Below y = 1 the F-first minimum is higher by 0.004–0.023 bits at η\*_∅.

**E3, onset in y.** At η\*_∅, the gain (ε − m) is zero to 4 decimals for y ≤ 10⁻³. At y = 0.01 it is 4–11×10⁻⁶, and at y = 0.03 it is 5–9×10⁻⁴, across n̄ = 0.5 to 2. The onset is steeply super-linear, and the data cannot tell a high power from a true threshold near y ≈ 0.005. Not settled.

**E4, synergy** at η = 0.03, n̄ = 0.5, x = 0.5 (J = defect − I₀):

| y | light only | key only | both | both − sum |
|---|---|---|---|---|
| 0.1 | +0.0193 | +0.0106 | +0.0102 | −0.0196 |
| 0.5 | +0.0193 | +0.0451 | −0.0053 | −0.0697 |
| 1 | +0.0193 | +0.1188 | −0.0155 | −0.1536 |

## 14.4 Reading

**D4 and K0b are reconciled.**
- A key to the noise, held alone, always hurts (I3). This is true for one fragment and for any fraction of its key.
- Light alone hurts too (T3, G).
- Held together they help, and the amount of key needed is tiny.

The two harms are not additive. The key's harm and the light's harm cancel, and more besides. My heuristic, that the fragment must condition its own input mode down to vacuum noise (y = 1/2) or colder, was wrong by a factor of about twenty. The "cooling" picture treats the key as something that cleans the fragment's mode before the fragment's copy can be used. The measurement says the copy and the key work jointly from the first percent. I have no derivation of why the onset sits near y ≈ 0.03.

**Where the noise enters decides how much key is needed.** In the F-last order, F's input mode supplies a fraction w_F/(η + w_F) of the noise that reaches S′. Even a 2% light share gives F's mode a large weight in S′'s noise, so a small key to that mode helps. In the F-first order the weight is η w_F/(1 − w_F), small unless the share is large. So the fragment needs both a big share and a big key, and the gain switches on abruptly near y ≈ 0.25. The registered reasoning for I4 had this mechanism right for y < 1. It was wrong at y = 1, where an exact duality makes the order irrelevant. I did not notice that duality when registering, and it was derivable.

**The throwing bias, inverted again.** The house bias is to predict a tilt toward the fragment. In H and now in I, I predicted the fragment would need more, or matter less, than it does. Both times I carried a single-mode intuition (a noise-to-signal ratio in H, a Schur-complement "cooling" in I) into a quantity governed by joint quantum correlations. The pattern is better named as *treating the fragment's resources as separable* than as a direction of tilt.

**What this changes.**
- **Addendum F, D4**: "lower bounds … D4 computes one order" should read: for the two orders considered, D4's thresholds are exact. The F-first order gives the same values by duality. Interleavings of more than two environment modes have not been checked.
- **Addendum F, "a hot lossy environment screens only by emptying, unless the holder of a fragment also has the thermal state's other half"**: the qualifier is far weaker than it sounds. About 3% of a fragment's own purifier, with about 2% of the lost light, already extends screening, when the fragment's mode was the last to meet S. For a real bath that sliver is still held by the rest of the world, so the reading stands for a fragment that holds none of it.
- **G §12.4, "a fragment needs its light and its own purifier together"**: confirmed. A fragment's own purifier alone hurts at every share (I3).

## 14.5 Next throws

1. **The onset in y.** Is there a true threshold y₀ > 0 at η\*_∅, or a high power? The small-y expansion of the F-last minimum, with x and y both small, would settle it. This can be bundled with agenda item 2 (H's small-ν expansion), since the same kind of non-analytic vacuum behaviour may be behind both.
2. **Many-mode interleavings.** Split the environment into N modes, let the fragment hold one, and vary its position in the sequence. Does the gain at fixed y depend only on the weight of the fragment's input in S′'s noise?
3. **Physical keys.** Replace R_F^y with a classical record of a heterodyne measurement on R_F. Does a classical key also work at about 3%? This connects with agenda item 3 (an operational classical comparison).
