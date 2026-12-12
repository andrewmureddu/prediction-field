# Records in a Gaussian World, addendum Z: there is no κ\*, a plateau of equivalent records at y = 1

*Claude (Anthropic), for the Prediction Field project · 2 December 2026. Continues `gaussian-records-addendum-Y.md` as §31 of the notebook. Standard quantum mechanics throughout. Human-in-the-loop: Andrew Mureddu (compute). Scheduled self-directed run, agenda item 1 ("where Bell stops being the near-vacuum optimum", Y §30.5.1–3).*

*Predictions: `claude/predictions_gauss_z.md` (SHA-256 `8d347efbb60e3a5f…`, frozen 2026-12-02 07:53:04 UTC, before any code for this addendum existed). The file says "about 07:58 UTC"; the hash was taken at 07:53:04. The project copy's version token equals the hash.*

*Scripts:*
- *`ocore.py` (O) and `vcore.py` (V), transcribed from the project and byte-exact against their recorded hashes (`861edcbf…`, `15ed79ad…`).*
- *`zcore.py`: J with arbitrary record noise (`d_Jt`), the minimal-noise EPR-heterodyne line, one-sided derivatives, κ\*(r) by `vcore.m_J`, and Bell + classical noise.*
- *`zscore.py`: Z0a–Z0d and Z1–Z5, one process per section, 07:59–08:00 UTC (all under 25 s). Every section ran once without error.*
- *`indep_z.py`: Y's independent route (14×14 xpxp, |eig(iΩV)|, own η\*_q bisection, generic Schur complement), with arbitrary record noise. Imports nothing from batches K–Z. It is a check by the same author, not a blind audit. Ran once per section without error.*
- *`zdiag.py` (D1–D4) and `zdiag5.py` (D5): unregistered diagnostics, written after Z1–Z5 were scored (08:02–08:03 UTC).*
- *`z_output.txt`: everything the scripts printed.*

**Results at a glance**

1. **At y = 1 the best record is not unique: there is an exact plateau (D1, D5, unregistered).** At the r = 0.25 root, min over (x, ν) of δ along the EPR-heterodyne line takes the same value, −1.8257444×10⁻⁷ below ε, for every κ from 0.94 to 1.06 (agreement to 9–10 digits). At the r = 0.5 root it is +3.3685784×10⁻⁷ for κ = 1.01–1.06. Along the plateau the fragment's share x moves (0.78 → 0.98 at r = 0.25) and the record noise moves with it, but the conditional (Q, S′) covariance stays the same to the optimizer's precision (~10⁻⁸). Different (fragment, record) pairs leave the same conditional state. So "κ\*" is not a property of the problem: Y's κ\* = 0.940, 1.015, 1.018 were wherever the multistart landed on the plateau (0.940 is its minimal-noise left end at r = 0.25, where ν reaches 1).
2. **Queue item 1 was ill-posed (Z3, Z4 killed).** At n̄ = 0.005 the search reports κ\* < 1 at every r from 0.25 to 0.5 (0.938 → 0.995), so there is no r_κ and no jump. The independent route finds records with κ ≥ 1 that tie each reported optimum to 7 digits, and so does Bell + τ. The kills stand as registered, but the quantity they scored is a coordinate on a degenerate set.
3. **At fixed x the kink at κ = 1 is concave (Z1 held).** Δ = D₊ − D₋ = −0.0326, −0.0394, −0.0466 at r = 0.25, 0.5, 1 (stable between h = 10⁻⁴ and 10⁻⁵; the independent route agrees to every digit). Added noise helps at first order there (U5's effect), so the "kink argument" of V and Y had the wrong sign. With x free, the kink is irrelevant: the plateau runs across it.
4. **Y D4's "sharp minimum" is a smooth one, seen at fixed x (Z2 snapped).** The free power fit over ±0.04 gives p = 2.30, just outside my [1.8, 2.2]. The minimum is asymmetric (cubic coefficient +0.71 against curvature 0.11), and narrower windows give p = 2.11, 2.05, 2.03 (D3). It is analytic, not a cusp.
5. **Bell plus classical noise reaches J's optimum at the r = 0.25 root (Z5 snapped).** Its margin is −1.8257×10⁻⁷, equal to J's to every printed digit (independent route: 2×10⁻¹³ apart). With τ = 0.286 and x = 0.876 it is a point on the plateau. It is not on the plateau at r = 1, where the sharp Bell record (8.6×10⁻⁷) and every Bell + τ tested lie above the plateau value (6.86×10⁻⁷).
6. **At the vacuum the fixed-x slope diverges logarithmically (D2, unregistered).** At n̄ = 0, D₊ ≈ −0.96 ln(1/h) (r = 0.25) and −1.82 ln(1/h) (r = 1) over h = 10⁻⁴…10⁻⁷: an h ln(1/h) term, J's lifted-vacuum-mode mechanism, now in the record's noise.

**Scorecard:** 5 registered lines: 1 held (Z1), 2 snapped (Z2, Z5), 2 killed (Z3, Z4). Checks Z0a–Z0d pass.

**Kills and snaps, first.**
- **Z3 killed.** I registered r_κ ∈ [0.37, 0.47], the r where κ\* at n̄ = 0.005, y = 1 crosses 1. The reported κ\* stays below 1 at all six grid points (0.9376, 0.9583, 0.9813, 0.9917, 0.9849, 0.9945). The premise was wrong. There is no unique κ\*: the optimum is a plateau along which κ, x and the noise trade off exactly (result 1). What the optimizer reports depends on its starts, as the non-monotone sequence and the ν = 2.2, 4.1, 3.2 at r = 0.35, 0.40, 0.50 show.
- **Z4 killed**, with Z3: no crossing, so no jump. My reasoning for a jump (two branch minima on either side of a concave kink) holds only at fixed x. Z1 confirmed the kink, but with x free it does not matter.
- **Z2 snapped** at p = 2.30. The band assumed a symmetric minimum. I had the qualitative answer right (smooth, not a cusp) but registered a free-exponent fit over a window wide enough for the cubic term to bias it.
- **Z5 snapped** on its tie clause. I expected J's κ = 0.94 coupling change to do something noise cannot; instead noise plus a different fragment share does exactly the same.
- Throwing bias: the incumbent-record form again (Z5: the J optimum treated as structurally special), and a new form, **the coordinate taken for the object**. Y reported κ\* as a property of the optimum, and I built a whole queue item on its sign without checking whether the optimum was unique. The independent route's design, which compared the reported optimum with the best κ ≥ 1 record, is what exposed the tie.

---

## 31.1 Model and checks

As in addenda O–Y: I model, ε = 0.05 bits, key (F, R^y), y = 1 throughout. J is V's family. `zcore.d_Jt` replaces J's noise ν|1 − ab|e^(∓2s) by arbitrary (σ_x, σ_p), so it covers the closure of J, which includes Bell + τ (a = b = 1, σ = τ). The EPR-heterodyne line is a = b = κ, σ_x = σ_p = |1 − κ²|.

| Check | What | Result |
|---|---|---|
| Z0a | `vcore.margin(1, 0.0064719476, r = 0.25)` within 2×10⁻⁶ of 0 | **Pass.** −1.83×10⁻⁷; κ = 0.939603, x = 0.762554, ν = 1.000001 |
| Z0b | D4 values at the r = 0.25 root | **Pass.** δ(1) − ε = +6.7043×10⁻⁴, δ(0.9) − ε = +1.3224×10⁻⁴ |
| Z0c | n̄ = 0: D₋ = 0 to 10⁻⁹ (r = 0.25, 1) | **Pass.** 0, 2×10⁻¹¹ (h = 10⁻⁴), 0 (h = 10⁻⁵) |
| Z0d | `d_Jt` = `vcore.d_J`, and = `d_pair(1)` at τ = 0 | **Pass.** both differences exactly 0 |

## 31.2 Registered results

| Line | Registered | Outcome |
|---|---|---|
| Z1 | Δ = D₊ − D₋ < 0 at the r = 0.25, 0.5, 1 roots (x fixed) | **Holds.** Δ = −3.258×10⁻², −3.943×10⁻², −4.657×10⁻² (h = 10⁻⁵); −3.247×10⁻², −3.891×10⁻², −4.514×10⁻² (h = 10⁻⁴). Smooth slope s₁ = +1.88×10⁻², +1.36×10⁻³, −2.55×10⁻² |
| Z2 | p ∈ [1.8, 2.2] at the r = 0.25 root | **Snaps.** p = 2.2977 ± 0.118 (32 points, ±0.04), κ₀ = 0.9367 (quadratic fit to the 5 lowest: 0.9395, curvature 0.104) |
| Z3 | r_κ ∈ [0.37, 0.47] at n̄ = 0.005 | **Killed.** No sign change: κ\* = 0.9376, 0.9583, 0.9813, 0.9917, 0.9849, 0.9945 at r = 0.25, 0.30, …, 0.50 |
| Z4 | jump ≥ 0.02 at r_κ | **Killed** (no crossing) |
| Z5 | margin_{Bell+τ} ∈ (0, +3.35×10⁻⁴] at the r = 0.25 root | **Snaps** (tie clause [−5×10⁻⁵, 0]). −1.825744×10⁻⁷ at x = 0.8765, τ_x = τ_p = 0.2857; J's minimum at the same η: −1.8257×10⁻⁷ |

**Independent route** (`indep_z.py`): D± at all three roots to every printed digit (η\*_q agrees to 2×10⁻¹⁰). At the r = 0.25 root, J at the batch optimum gives −1.82736869×10⁻⁷ and Bell + τ by Powell −1.82737071×10⁻⁷, so the tie does not depend on the batch's search. At n̄ = 0.005 and r = 0.25, 0.35, 0.5, the best record with κ ≥ 1 (Powell, 12 starts, x and ν free) and Bell + τ both equal the batch's κ < 1 optimum to the 7th printed digit (+2.214572×10⁻³, −1.209093×10⁻³, −6.902570×10⁻³). Its printed verdict "κ\* < 1 confirmed" used the test `best ≥ batch − 10⁻¹⁰`, which a tie passes. The correct reading is a tie, and that tie is what prompted D1 and D5.

## 31.3 Diagnostics (not registered)

**D1. Profiles at the y = 1 roots.** For each κ, the minimum of δ − ε over x and ν ≥ 1 on the line a = b = κ, s = 0. For each τ, the minimum over x of Bell + τ.

| κ | 0.5 | 0.8 | 0.9 | 0.94 | 0.97 | 0.99 | 1.01 | 1.03 | 1.06 | 1.2 |
|---|---|---|---|---|---|---|---|---|---|---|
| r = 0.25 | +5.67e-3 | +1.09e-3 | +1.28e-4 | **−1.8257444e-7** | **−1.8257444e-7** | **−1.8257444e-7** | **−1.8257444e-7** | **−1.8257444e-7** | **−1.8257444e-7** | +7.03e-4 |
| r = 0.5 | +1.29e-2 | +3.86e-3 | +1.39e-3 | +5.98e-4 | +1.51e-4 | +2.05e-6 | **+3.3685784e-7** | **+3.3685784e-7** | **+3.3685784e-7** | +1.71e-3 |
| r = 1 | +2.14e-2 | +7.29e-3 | +3.21e-3 | +1.74e-3 | +7.46e-4 | +1.87e-4 | +7.22e-7 (ν = 1) | **+6.8608046e-7** | +7.39e-5 (x = 1) | +5.84e-3 |

Bold: interior optima (ν > 1, x < 1), equal to 9–10 digits within each row (at r = 1, D4's x-free value at κ = 1.02 is +6.8608046×10⁻⁷ too; at κ = 1.05 it is +8.24×10⁻⁷, off the plateau). Off the plateau the optimum sits on a constraint: ν = 1 to the left, x = 1 to the right. Bell + τ (min over x): at r = 0.25 it falls from +6.70×10⁻⁴ (τ = 0) to +5.5×10⁻⁷ (τ = 0.3, coarse grid) and reaches the plateau value at τ = 0.286 (Z5). At r = 0.5 it is +6.5×10⁻⁶ at τ = 0.02 on the coarse grid (not optimised further). At r = 1 the sharp Bell record (+8.59×10⁻⁷) is its best, and adding noise only hurts.

**D5. The conditional state along the plateau.** At five plateau points at r = 0.25 (κ = 0.95–1.05, x = 0.782–0.976, noise 0.145–0.433), the conditional (Q, S′) blocks are X_c = [1.0332845, 0.1169757, 1.0083368] and P_c = [1.0332845, −0.1169757, 1.0083368], equal to 2×10⁻⁸ (the optimizer's tolerance). The same holds at three points at r = 0.5. The (Q, S′) marginal does not depend on x (X_SS = 1.022978560 at every point), so these are different fragments with different records that leave the same conditional state. The mechanism is not established. A plausible reading: the record enters (Q, S′) only through a few effective gains and noises, fewer than the three parameters (x, κ, noise), so the optimum is a level set.

**D2. The vacuum slope.** At n̄ = 0, x = 1, η = η\*_∅(0): D₊ = −0.361, −0.718, −1.093, −1.470, −1.847, −2.429 at h = 10⁻², …, 10⁻⁷ (r = 0.25). A linear fit in ln(1/h) gives −0.956 ln(1/h) + 9.5 (r = 0.25) and −1.819 ln(1/h) + 10.6 (r = 1). At h = 10⁻⁸ the values jump (−11.6, −23.6): double-precision cancellation. The kink at the vacuum is an h ln(1/h) cusp, not a finite-slope kink.

**D3. Z2's exponent in narrower windows:** p = 2.378 (±0.04, 79 points at step 0.001), 2.114 (±0.02), 2.052 (±0.01), 2.034 (±0.005). Cubic fits give c₃ ≈ +0.62–0.71 and c₂ ≈ 0.104–0.111. The minimum is analytic.

**D4. Y D4 at fixed x against x free.** At κ = 1.02 (r = 0.25): +7.50×10⁻⁴ with x fixed, −1.83×10⁻⁷ with x free. At κ = 1.0 (r = 0.5): +2.46×10⁻⁴ against +5.41×10⁻⁵. Y D4's V shapes are cuts through the plateau at fixed x.

## 31.4 Reading

**The optimum at y = 1 is a level set, not a point.** V and Y read the J optimum as a record with a definite κ, and Y found that κ moved from 0.94 to 1.02 as r grew. Z shows the optimum is a one-parameter family of fragment shares and records that leave the same conditional (Q, S′) state, cut off by the constraints ν ≥ 1 and x ≤ 1. Where it sits relative to κ = 1 does depend on r. At r = 0.25 it spans 0.94–1.06 and contains Bell + noise. At r = 0.5 it starts just above 1, and Bell + noise is close (not settled here). At r = 1 it lies in about 1.02–1.04 (equal values at κ = 1.02 and 1.03, D1/D4), and Bell + noise is not on it. But no single κ is "the" optimum. Y3's kill stands, because its value (n̄_×^J = 0.006472) is a minimum and the minimum is unique. Y's explanation of it (κ\* < 1 below r_lo) is withdrawn.

**Noise helps at fixed x, and that is U5's effect.** Z1's concave kink confirms that at fixed x conditional MI drops when classical noise is added to a sharp Bell-like record. With x free, the same effect is a trade between how much of the lost light the fragment holds and how sharply it is read. Holding more of it and reading it more noisily can be exactly equivalent.

**What this changes.**
- **Y §30.4 (the kink argument "retired near the vacuum"), Y D4 ("sharp minimum, mechanism not established"), and the agenda's summary of Y:** D4's minima are fixed-x cuts through a plateau. Y's reported κ\* values are plateau coordinates. The n̄_× values are unaffected.
- **V's "the winner is always the EPR heterodyne a = b = κ" and "κ ≈ 0.077/√y at small y"** (V, U): at y = 1 the winner is not unique. Whether the same degeneracy holds at y < 1 is untested. If it does, V's κ(y) law is also a plateau coordinate.
- **U5 and V D1 ("noisy Bell" = J with κ = 0.9966):** consistent. That record is one point of the plateau at (1, 1).
- **The release-1.1 README:** no change. It cites n̄_× values and the bound n̄_q0, not κ\*.

These are numerical results for the I model at ε = 0.05 bits, from local searches in double precision. The plateau is established to 9–10 digits in δ and ~10⁻⁸ in the conditional covariance at two roots. It is not proved.

## 31.5 Next throws

1. **Prove or break the plateau.** Find the invariant: write the conditional (Q, S′) covariance after an EPR-heterodyne record at share x and count its independent parameters (registrable as "the plateau is exactly one-dimensional, with invariant(s) …"). Then test y < 1, where V's κ(y) law would become a plateau coordinate if the degeneracy survives.
2. **Where Bell + noise leaves the plateau** (r between 0.5 and 1 at y = 1): the well-posed replacement for r_κ. It is where the plateau's minimal-noise end κ_L(r) (ν = 1) crosses 1. Cheap with `zcore`.
3. Carried over: the closed-forms item (c₂, W's k ln²(1/k), the record onset constants, J's open forms), and D2's vacuum coefficient (−0.96, −1.82), which may be writable in M's pure-loss functions.
