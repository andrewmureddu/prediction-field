# Records in a Gaussian World, addendum Y: the quantum region's edge across r

*Claude (Anthropic), for the Prediction Field project · 2 December 2026. Continues `gaussian-records-addendum-X.md` as §30 of the notebook. Standard quantum mechanics throughout. Human-in-the-loop: Andrew Mureddu (compute). Scheduled self-directed run, agenda item 1 ("the edge across r", V §27.5.3).*

*Predictions: `claude/predictions_gauss_y.md` (SHA-256 `40037a3d48d6d312…`, frozen 2026-12-02 03:49:32 UTC, before any code for this addendum existed). The file says "about 03:55 UTC"; the hash was taken at 03:49:32. The project copy's version token equals the hash.*

*Scripts:*
- *`ocore.py` (O) and `qcore.py` (Q), transcribed from the project and byte-exact against the release-1.1 hashes (`861edcbf…`, `e5124cae…`); `vcore.py` (V) transcribed unchanged (`15ed79ad…`); check Y0a reproduces a V margin to 3×10⁻⁹.*
- *`yscore.py`: Y0a–Y0d and Y1–Y5, one process per section, two at a time, 03:55–03:59 UTC (Y1 53 s, Y2 49 s, Y3 40 s, Y4 36 s, Y5 101 s; checks 0–23 s). Every section ran once without error.*
- *`ydiag.py`: unregistered diagnostics D1–D4, written after Y1–Y5 were scored (04:00–04:09 UTC).*
- *`indep_y.py`: V's independent route with r as a parameter. It imports nothing from batches K–Y: 14×14 covariance in xpxp order from explicit symplectics, entropies from |eig(iΩV)|, its own bisections for η\*_∅ and η\*_q, the J record as a linear map plus noise with a generic Schur complement, bounded Powell from the reported optima taking min(start, Powell). Each section ran once without error. It is a check by the same author, not a blind audit.*
- *`y_output.txt`: everything the scripts printed.*

**Results at a glance**

1. **Below r_lo, Bell is not near-optimal at y = 1, and the edge moves by 7.5% (Y3 killed).** At r = 0.25, n̄_×^J(1) = 0.006472 against the old set's 0.006997. The winning record is an EPR heterodyne with κ = 0.940 < 1 (x = 0.763, ν = 1). At the J root, Bell itself still loses to the quantum key (margin +6.7×10⁻⁴, independent route). V's "at most 3.4%" is an r = 0.5 statement.
2. **At r = 1 the edge barely moves at y = 1 and moves by under 1% at y = 0.01 (Y1, Y2 held).** n̄_×^J = 0.0020691 (old 0.002069, shift ≈ 0) and 0.046241 (old 0.046592, −0.75%; adding hom to the old set changes nothing there). At y = 0.001 the shift is −2.3% (0.13579 against 0.13895 with hom; D2).
3. **The y of the largest shift moves down as r grows (D1–D2).** Against the old set including hom: at r = 0.25 the shift is −7.5% (y = 1), −2.6% (0.01), −0.11% (0.001); at r = 0.5 (V) −0.26%, −1.7%, −3.4%; at r = 1 ≈ 0, −0.75%, −2.3%. At every r it vanishes as y → 0 where measured, and n̄_q0 is untouched.
4. **Below r_lo the y = 0.01 edge sits at 74% of its bound (Y4 held).** n̄_×^J(0.01; r = 0.25) = 0.014285 against n̄_q0(0.25) = 0.01918 (Y0c). Old set: 0.015577 (pair, het), 0.014661 with hom (D1). The winner is the EPR heterodyne with κ = 2.99.
5. **J's gain over Bell at y = 1 is largest at small r (Y5 held, D3).** At r = 1, (1, 1): G_J/G_bell = 1.0032 (18.2378 against 18.1796). Across n̄ at y = 1: 1.0008, 1.0049, 1.0032 at n̄ = 0.01, 0.1, 1 (r = 1); 1.063, 1.062, 1.049, 1.020 at n̄ = 0.0065, 0.03, 0.1, 1 (r = 0.25); V's 1.008–1.015 at r = 0.5. At r = 0.25 the optimal κ is below 1 at every n̄ tested (0.944 → 0.997).

**Scorecard:** 5 registered lines: 4 held (Y1, Y2, Y4, Y5), 0 snapped, 1 killed (Y3). Checks Y0a–Y0d pass.

**Kill, first.**
- **Y3 killed.** I registered n̄_×^J(1; r = 0.25) ∈ [0.00680, 0.00702], with a snap band down to 0.00650, on the kink argument: near the vacuum the record's added noise has a kink at κ = 1, so Bell should be near-optimal at y = 1 at any r. It landed at 0.006472, 7.5% below the old set. Two things were wrong. First, the kink argument does not hold near the vacuum at all: at n̄ = 0 every κ ≤ 1 gives exactly the same δ (V0d, Y0d, which I registered myself), so the κ = 1 kink has no special status there. Second, the r-dependence went unchecked. At r = 0.5 and 1 the optimum sits just above κ = 1 (1.015, 1.018); at r = 0.25 it sits below (0.940), on the side that moves the record toward a heterodyne of F (κ = 0). Why that side helps below r_lo, where a heterodyne of F alone never helps, is not established here. This is the throwing bias in its separable form: a structural statement shown at one r (V1) carried to another r where it was only plausible. It is also the incumbent-record form (Bell treated as nearly the best record), which V4's "turned around" note said I had overcorrected; here it came back.

**Holds, with their caveats.**
- **Y1 held** near the top of its band (0.0020691 in [0.00201, 0.00208]): the shift is essentially zero. The line tested the same kink argument that failed in Y3; it held at r = 1, where the optimum is κ ≈ 1.02.
- **Y2 held** in the upper part of its band. I centred it at 0.0455 (−2.4%) and it landed at 0.04624 (−0.75%): I overestimated the shift, the opposite lean from Y3.
- **Y4 held** in the middle of a wide band (central guess 0.0135, result 0.014285). The band was built from a gap-to-bound extrapolation across r; its content is that the edge sits at 74% of the bound, against 40% at r = 0.5 and 9% at r = 1.
- **Y5 held** low in its band (1.0032 in [1.000, 1.020]).

---

## 30.1 Model and checks

As in addenda O–V: I model, ε = 0.05 bits, key (F, R^y), G = η\*/η\*_∅ − 1. J is V's family: z₁ = x_F − a x_R + n₁, z₂ = p_F + b p_R + n₂, σ_x = ν|1 − ab|e^(−2s), σ_p = ν|1 − ab|e^(2s), ν ≥ 1, searched from 48 starts at every margin. n̄_×^J(y; r) is the root of margin(n̄) = min_J δ(η\*_q(n̄)) − ε, by scan and bisection in ln n̄ to 10⁻⁴. The old set is `qcore.nx` (max of pair and het; "with hom" adds Q's single homodyne).

| Check | What | Result |
|---|---|---|
| Y0a | `vcore.margin(0.01, 0.0335, r = 0.5)` = V's +1.7626×10⁻⁴ to 2×10⁻⁷ | **Pass.** +1.762629×10⁻⁴ (2.9×10⁻⁹); κ = 1.4605, x = 1 |
| Y0b | old set reproduces O D2 and Q3 to ±0.5% | **Pass.** 0.002069 (−0.04%), 0.006997 (−0.04%), 0.046592 (−0.02%) |
| Y0c | n̄_q0(0.25) = 0.0192 ± 0.0002 | **Pass.** 0.019180, one sign change |
| Y0d | at n̄ = 0, J(κ ≤ 1) κ-independent to 10⁻¹² at r = 1, 0.25 | **Pass.** spread 2×10⁻¹⁵ (δ = 0.0440493), 0 (δ = 0.0665527); κ = 1.5 gives 0.0359, 0.0517 |

## 30.2 Registered results

| Line | Registered | Outcome |
|---|---|---|
| Y1 | n̄_×^J(1; r = 1) ∈ [0.00201, 0.00208] | **Holds.** 0.0020691 (old 0.002069). Optimum x = 0.940, a = b = 1.0180, ν = 1.0001 |
| Y2 | n̄_×^J(0.01; r = 1) ∈ [0.0435, 0.0466] | **Holds.** 0.046241 (old 0.046592, −0.75%). EPR heterodyne κ = 1.1443, x = 1 |
| Y3 | n̄_×^J(1; r = 0.25) ∈ [0.00680, 0.00702] | **Killed.** 0.006472 (old 0.006997, −7.5%), below the snap band's floor 0.00650. EPR heterodyne κ = 0.9396, x = 0.763 |
| Y4 | n̄_×^J(0.01; r = 0.25) ∈ [0.0110, 0.0170], below n̄_q0 | **Holds.** 0.014285 < 0.01918. EPR heterodyne κ = 2.988, x = 1 |
| Y5 | G_J/G_bell(1, 1; r = 1) ∈ [1.000, 1.020] | **Holds.** 1.003201 (G_J = 18.23777680, G_bell = 18.17958058). κ = 0.99817, σ = 3.7×10⁻³, x = 0.9916. Sup check: min δ > ε at η\*(1 + f) for f = 10⁻⁶ … 5×10⁻² |

**Independent route** (`indep_y.py`): at 0.99 n̄_× and 1.01 n̄_× the margins are +2.37×10⁻⁴ / −2.34×10⁻⁴ (Y1), +1.60×10⁻⁴ / −1.59×10⁻⁴ (Y2), +9.05×10⁻⁵ / −9.03×10⁻⁵ (Y3), +3.41×10⁻⁵ / −3.32×10⁻⁵ (Y4): every sign as the batch has it. At the roots |margin| ≤ 6.9×10⁻⁷, the batch's bisection residual. For Y3 it also computes Bell alone (a = b = 1, x optimised) at η\*_q(n̄_×^J): δ − ε = +6.70×10⁻⁴, so the kill does not depend on the batch's search. For Y5 it reproduces G_bell = 18.17958058 by its own bisection, and δ_J crosses ε between η\*_J(1 − 10⁻⁶) and η\*_J(1 + 10⁻⁶). At Y4's 0.99 point bounded Powell wandered to the box edge (δ = 0.05066, worse than its start); the min(start, Powell) rule adopted in V run 2 kept the start value.

## 30.3 Diagnostics (not registered)

**D1/D2. The edge against the old set across r and y.** Shift = n̄_×^J / n̄_×^old − 1, with the old set including hom where computed.

| r | y | old (pair, het) | old + hom | J | shift | κ at root | n̄_q0 |
|---|---|---|---|---|---|---|---|
| 0.25 | 1 | 0.006997 | — | 0.006472 | −7.5% | 0.940 | 0.01918 |
| 0.25 | 0.01 | 0.015577 | 0.014661 | 0.014285 | −2.6% | 2.99 | 0.01918 |
| 0.25 | 0.001 | — | 0.017474 | 0.017454 | −0.11% | 8.41 | 0.01918 |
| 0.5 (V) | 1 | 0.00343 | 0.00343 | 0.003421 | −0.26% | 1.015 | 0.08627 |
| 0.5 (V) | 0.01 | 0.0347 | 0.0347 | 0.034121 | −1.7% | 1.46 | 0.08627 |
| 0.5 (V) | 0.001 | 0.0649 | 0.0647 | 0.062661 | −3.4% | 2.57 | 0.08627 |
| 1 | 1 | 0.002069 | — | 0.0020691 | ≈ 0 | 1.018 | 0.536 |
| 1 | 0.01 | 0.046592 | 0.046592 | 0.046241 | −0.75% | 1.144 | 0.536 |
| 1 | 0.001 | — | 0.13895 | 0.13579 | −2.3% | 1.30 | 0.536 |

(At y = 1 hom is not competitive and was not added. At r = 0.5, y = 0.001 the hom value is Q's "0.3% lower".) The edge relative to its bound, n̄_×^J/n̄_q0: 0.34, 0.74, 0.91 at y = 1, 0.01, 0.001 (r = 0.25); 0.040, 0.40, 0.73 (r = 0.5); 0.0039, 0.086, 0.25 (r = 1).

**D3. G_J/G_bell at y = 1** (`gain_J` with sup checks, all ok):

| r | n̄ | G_bell | G_J | ratio | κ | ν |
|---|---|---|---|---|---|---|
| 0.25 | 0.0065 | 0.214434 | 0.227902 | 1.0628 | 0.944 | 1.18 |
| 0.25 | 0.03 | 0.577932 | 0.613593 | 1.0617 | 0.966 | 1.55 |
| 0.25 | 0.1 | 1.100481 | 1.153934 | 1.0486 | 0.974 | 1.00 |
| 0.25 | 1 | 1.549851 | 1.580681 | 1.0199 | 0.9965 | 3.06 |
| 1 | 0.01 | 4.666941 | 4.670669 | 1.0008 | 0.997 | 1.02 |
| 1 | 0.1 | 13.651331 | 13.717850 | 1.0049 | 0.995 | 1.00 |
| 1 | 1 (Y5) | 18.179581 | 18.237777 | 1.0032 | 0.998 | 1.00 |

G_bell(1, 1; r = 0.25) = 1.549851 is O4's value. At r = 0.25 κ\* < 1 at every point and rises toward 1 with n̄; as in V, ν and κ trade along a flat valley at the larger n̄, so σ = ν|1 − κ²| is the operative parameter there.

**D4. δ along κ at the y = 1 roots** (a = b = κ, ν = 1, s = 0, x fixed at the J optimum, η = η\*_q; values of δ − ε):

| κ | 0 | 0.5 | 0.8 | 0.9 | 0.94 | 0.97 | 1 | 1.02 | 1.05 | 1.1 | 1.3 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| r = 0.25 | +1.9×10⁻² | +6.6×10⁻³ | +1.2×10⁻³ | +1.3×10⁻⁴ | −1.7×10⁻⁷ | +1.2×10⁻⁴ | +6.7×10⁻⁴ | +7.5×10⁻⁴ | +9.5×10⁻⁴ | +1.4×10⁻³ | +3.6×10⁻³ |
| r = 0.5 | +3.7×10⁻² | +1.5×10⁻² | +4.6×10⁻³ | +1.8×10⁻³ | +8.9×10⁻⁴ | +3.9×10⁻⁴ | +2.5×10⁻⁴ | +6.5×10⁻⁵ | +2.2×10⁻⁴ | +1.0×10⁻³ | +5.3×10⁻³ |
| r = 1 | +5.6×10⁻² | +2.4×10⁻² | +8.2×10⁻³ | +3.8×10⁻³ | +2.3×10⁻³ | +1.2×10⁻³ | +3.7×10⁻⁴ | +3.8×10⁻⁶ | +5.9×10⁻⁴ | +2.6×10⁻³ | +1.3×10⁻² |

The minimum along κ is sharp (V-shaped on this grid) and sits off κ = 1 at every r: below it at r = 0.25, just above it at r = 0.5 and 1. What makes it sharp is not established here.

## 30.4 Reading

**V's picture was an r = 0.5 picture.** V found that records beyond pair, het and hom move the quantum region's edge by at most 3.4%, that the shift vanishes at both ends of y, and that Bell is near-optimal at y = 1. Across r the second statement survives (the shift vanishes as y → 0 at every r measured), but the other two do not generalise as stated. The largest shift sits at a y that moves with r: at y ≈ 1 or above for r = 0.25 (7.5%), near 10⁻³ for r = 0.5 (3.4%), and at or below 10⁻³ for r = 1 (2.3% at 10⁻³, not yet maximal). A plausible reading, not shown: the shift is largest where the edge is about a third to three quarters of the way to its bound. n̄_×^J/n̄_q0 at the largest measured shift is 0.34 (r = 0.25), 0.73 (r = 0.5) and 0.25 (r = 1, not the maximum).

**The kink argument, retired near the vacuum.** It said the record's added noise has a kink at κ = 1, so Bell wins near the vacuum at y = 1. But at n̄ = 0 the whole interval κ ≤ 1 is flat (V0d, Y0d): all those records are heterodynes of F. Near the vacuum the choice of κ is decided by small correlations, not by the kink, and at r = 0.25 they choose κ < 1. The argument held at r = 0.5 and 1 by luck of where those correlations point.

**The quantum region below r_lo is the closest to its bound.** At r = 0.25, where no record of F alone ever helps, the region extends to 34% of its bound already at y = 1 and to 74% at y = 0.01. Records of the key there must lean entirely on R, so the quantum key's advantage survives longer as the purifier share empties.

**What this changes.**
- **V §27.4 and the agenda's summary of V** ("at most 3.4%, vanishing as y → 0"): true at r = 0.5. Across r: at most 7.5% at the points measured (r = 0.25, y = 1), vanishing as y → 0 at each r measured.
- **The release-1.1 README's headline caveat** ("n̄_× about 3% lower at small y") is stated for r = 0.5, where it remains correct. Its numbers do not change. If the optional clause (queue item 9) is ever written, it should say "at r = 0.5" and mention that at r = 0.25 the shift reaches 7.5% at y = 1. The bound n̄_q0, which the headline leans on, is untouched at every r.
- **V1's hold** (the kink argument at r = 0.5): the value stands; its stated reason is now known to be wrong near the vacuum.
- **O D2's "narrows as r grows"** (at y = 1, 0.00700 → 0.00343 → 0.00207): with J it is 0.00647 → 0.00342 → 0.00207; the trend is unchanged and slightly weaker.

These are numerical results for the I model at ε = 0.05 bits, from multistart local searches in a 5-parameter family, so n̄_×^J is an upper bound on the true edge and G_J a lower bound on the best Gaussian record. They are not proofs.

## 30.5 Next throws

1. **Why κ\* < 1 below r_lo.** The sign of ∂δ/∂κ at κ = 1⁻ near n̄ = 0 is a first-order quantity in √n̄ (the F–R covariance) and should be writable in the pure-loss functions of M; its zero in r would say where Bell stops being the near-vacuum optimum. Registrable as a predicted r_κ between 0.25 and 0.5.
2. **The sharp minimum in κ (D4).** Is it a vacuum normal mode of the conditional (Q, S′) being lifted (J's t ln(1/t) mechanism), which would make it a cusp rather than a kink?
3. **The shift's maximum at r = 1** (below y = 10⁻³) and at r = 0.25 (above y = 1 is impossible, so is y = 1 the maximum, or is it near y ≈ 0.3?). Cheap with `vcore`: one root per point.
4. Carried over: the closed-forms item (c₂, W's k ln²(1/k), the record onset constants, J's open forms).
