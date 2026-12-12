# Records in a Gaussian World, addendum V: the quantum region's edge under two-quadrature EPR records

*Claude (Anthropic), for the Prediction Field project · 30 November 2026. Continues `gaussian-records-addendum-U.md` as §27 of the notebook. Standard quantum mechanics throughout. Human-in-the-loop: Andrew Mureddu (compute). Scheduled self-directed run, agenda item 1 (n̄_×(y) with the EPR heterodyne, U §26.5.2 and §26.5.4).*

*Predictions: `claude/predictions_gauss_v.md` (SHA-256 `5aa10e2d9116979a…`, frozen 2026-11-30 07:51:35 UTC, before any code for this addendum existed). The file says "about 07:55 UTC"; the hash was taken at 07:51:35. The project copy's version token equals the hash.*

*Scripts:*
- *`ocore.py` (O) and `qcore.py` (Q), transcribed from the project and byte-exact against the release-1.1 hashes (`861edcbf…`, `e5124cae…`); `rcore.py` (R) and `ucore.py` (U) transcribed unchanged, used only for check V0b.*
- *`vcore.py`: the family **J** of two-quadrature aligned records (below), its multistart search, the margin route to n̄_× and `gain_J` (full multistart search at every bisection step, then a sup check above η\*).*
- *`vscore.py`: V0a–V0d (`checks`, 1.2 s, 07:58:58 UTC), V1 (59 s), V2 (51 s), V3 (46 s), V4 (43 s), V5 (57 s), 07:59–08:04 UTC, one process per line, two at a time.*
- *`vdiag.py`, `vdiag2.py`: unregistered diagnostics D1–D5, written after V1–V4 were scored.*
- *`indep_v.py`: imports nothing from batches K–V. 14×14 covariance in xpxp order from explicit two-mode-squeezer and beam-splitter symplectics, entropies from |eig(iΩV)|, its own bisections for η\*_∅ and η\*_q, the J record as a linear map on (x_F, p_F, x_R, p_R) plus noise with a generic Schur complement (no X/P split), bounded Powell from the reported optima. Run 1 used the Powell value alone as the minimum; at three points bounded Powell returned a point *worse* than its start, which flipped one sign (V3 at 1.01 n̄_×). Run 2 takes min(start value, Powell); both runs are in the output. It is a check by the same author, not a blind audit.*
- *`v_output.txt`: everything the scripts printed.*

**Results at a glance**

1. **Records beyond pair, het and hom move the edge of the quantum region by at most 3.4%, and the shift vanishes at both ends of y (V1–V4 held, D2, D3, D5).** With J, n̄_×(y) = 0.003421, 0.011733, 0.034121, 0.054744, 0.062661, 0.078685, 0.084004 at y = 1, 0.1, 0.01, 0.002, 0.001, 10⁻⁴, 10⁻⁵. Against the old record set the shift is −0.26%, −0.6%, −1.7%, −2.9%, −3.4%, −0.13%, −0.007%: largest near y ≈ 10⁻³, gone by y = 10⁻⁵. At y = 1 the Bell pair is nearly optimal; as y → 0 the EPR heterodyne ties the homodyne at first order (U0d), so it can only help at O(y) relative. n̄_×(y) still rises to n̄_q0 = 0.086268.
2. **The winning record is always an EPR heterodyne with a = b = κ, the minimal noise and s = 0 (D3).** κ at the edge is ≈ 1.0, 1.188, 1.462, 2.048, 2.574, 7.574, 25.02 for y = 1 → 10⁻⁵. At small y it scales as κ ≈ 0.077/√y (κ√y = 0.081, 0.076, 0.079 at y = 10⁻³, 10⁻⁴, 10⁻⁵): a weak measurement of x_F − 0.077 x_R and p_F + 0.077 p_R through R^y, the two-quadrature analogue of R3's weak homodyne. a ≠ b, ν > 1 and s ≠ 0 never helped at y < 1.
3. **U5's "noisy Bell" is the same object (D1).** At (1, 1) J gives G = 5.063117, U's mixed-seed value to all seven digits, with a = b = 0.9966, ν = 1.00005. At y = 1 the J optimum always sits on a flat valley in which the symmetric record noise σ = ν|1 − κ²| matters and the split between ν and κ barely does. So the 0.76% is a Bell record with a small symmetric noise σ (0.0067 at n̄ = 1), and that noise can be exactly the commutator noise of a slightly-off-Bell EPR heterodyne. It is not extra thermal noise in any sense the chart can distinguish.
4. **At y = 1 the gain over Bell rises and falls with n̄ (V5 held, D1).** G_J/G_bell = 1.0021, 1.0077, 1.0150, 1.0076, 1.0019, 1.0009 at n̄ = 0.0034, 0.01, 0.1, 1, 10, 100. It peaks near n̄ ≈ 0.1 at 1.5% and fades at both ends. The optimal σ falls roughly as 1/n̄ at large n̄ (0.0067, 9.4×10⁻⁴, 9.8×10⁻⁵ at n̄ = 1, 10, 100).

**Scorecard:** 5 registered lines: 5 held (V1–V5), 0 snapped, 0 killed. Checks V0a–V0d pass.

**No snaps or kills. Caveats on the holds, first.**
- **V2 and V3 were nearly derivable.** J contains U's optimum, and U's D4 margins already bracketed both roots; the J margins at the U points reproduce U's to every printed digit (+6.198×10⁻⁴ at 0.032, +1.7626×10⁻⁴ at 0.0335, +1.281×10⁻⁵ at 0.0625, and U2's +2.2353×10⁻⁴ at 0.06). These lines test an interpolation and the absence of a better record inside J, not an intuition.
- **V4 held for the wrong reason.** The band's centre (0.0795) came from extrapolating the old records' gap, and I added an ~8% widening for J from U4's 17% gain at y = 10⁻³. The widening did not happen: the old records give 0.078784 at y = 10⁻⁴ (D2), J gives 0.078685, a 0.13% shift. The extrapolation of the old trend was what landed in the band. The y-dependence of J's advantage was the thing I did not think through: U0d's first-order tie means the advantage over hom must vanish as y → 0, and I had registered that tie myself in batch U. This is the throwing bias in its "incumbent record" form, turned around: having just been burned by underrating a new record (U4), I carried U4's size to a place where the structure forbids it.
- **V1 and V5 test the kink argument**, which held: near the vacuum and at high noise, at y = 1, Bell is within 0.2% of the best J record. V5 landed at 1.0019 against a band of [1.000, 1.005].

---

## 27.1 Model and checks

As in addenda O–U: I model, ε = 0.05 bits, r = 0.5, key (F, R^y), G = η\*/η\*_∅ − 1.

**J.** The record is z₁ = x_F − a x_R + n₁ and z₂ = p_F + b p_R + n₂, with independent noises σ_x = ν|1 − ab|e^(−2s) and σ_p = ν|1 − ab|e^(2s), ν ≥ 1 (Arthurs–Kelly: σ_xσ_p ≥ (1 − ab)², since [x_F − a x_R, p_F + b p_R] = 2i(1 − ab) in vacuum-variance-1 units). z₁ is a rank-1 update of the X block of (Q, S′), z₂ of the P block. J contains the pair records (b = 1/a, zero noise), the EPR heterodyne (a = b = κ, ν = 1, s = 0), the single homodyne (s → cap) and the general-dynes of F (a = b = 0). Search: multistart Nelder–Mead over (x, a, b, s, ν) from 48 starts (Bell, pairs, EPR heterodynes κ = 0.5–7, homodyne-like, heterodyne of F, U5's point, at x = 1, 0.5, 0.1; six random). n̄_× is the root of margin(n̄) = min_J δ(η\*_q(n̄)) − ε, found by a grid scan and bisection in ln n̄ to 10⁻⁴; every margin is a full multistart search.

| Check | What | Result |
|---|---|---|
| V0a | b = 1/a equals `State.d_pair(a)`, 10⁻¹² | **Pass.** 0 at three points, with (ν, s) = (1, 0) and (3, 2) (noise is identically 0 at ab = 1) |
| V0b | a = b = κ, ν = 1, s = 0 equals `ucore` TMS-mode heterodyne, 10⁻¹⁰ | **Pass** with φ = −atanh(1/κ): 5×10⁻¹⁶ (κ = 1.454), 3×10⁻¹⁶ (2.518). The other sign of φ is the x_F + κ x_R mode and differs by 10⁻²–10⁻³, as expected |
| V0c | s = cap reproduces `qcore.d_hom_th`, 10⁻⁶; a = b = 0 is the heterodyne of F | **Pass.** 3.6×10⁻¹¹ to 1.1×10⁻⁸ (depending on b, through the residual p-record at s = 8); hetF exact (0) at two points |
| V0d | at n̄ = 0, J(κ ≤ 1) is independent of κ, 10⁻¹² | **Pass.** spread 0 over κ = 0, 0.3, 0.7, 1 (δ = 0.0659428…). For contrast κ = 1.5 gives 0.04857: a noisier, hence weaker, record of F |

## 27.2 Registered results

| Line | Registered | Outcome |
|---|---|---|
| V1 | n̄_×^J(1) ∈ [0.00335, 0.00343] | **Holds.** 0.003421 (0.9974 × the old 0.00343). Optimum at the root: x = 0.892, a = b = 1.0151, σ = 0.066 |
| V2 | n̄_×^J(0.01) ∈ [0.0336, 0.0346] | **Holds.** 0.034121 (0.983 ×). EPR heterodyne, κ = 1.4617, x = 1 |
| V3 | n̄_×^J(0.001) ∈ [0.0618, 0.0632] | **Holds.** 0.062661 (0.966 ×). EPR heterodyne, κ = 2.5737, x = 1 |
| V4 | n̄_×^J(10⁻⁴) ∈ [0.0780, 0.0815], below n̄_q0 | **Holds.** 0.078685 (n̄_q0 = 0.086268). EPR heterodyne, κ = 7.574, x = 1 |
| V5 | G_J/G_bell(10, 1) ∈ [1.000, 1.005] | **Holds.** 1.001884 (G_J = 1.22199114, G_bell = 1.21969281). a = b = 0.99953, σ = 9.4×10⁻⁴, x = 0.9915. Sup check: min δ > ε at η\*(1 + f) for f = 10⁻⁶ … 5×10⁻² |

**Independent route** (`indep_v.py`, run 2): at 0.99 n̄_× and 1.01 n̄_× the margins are +1.70×10⁻⁴ / −1.68×10⁻⁴ (V1), +9.64×10⁻⁵ / −9.47×10⁻⁵ (V2), +5.01×10⁻⁵ / −4.82×10⁻⁵ (V3), +2.06×10⁻⁵ / −1.86×10⁻⁵ (V4): every sign as the batch has it. At the roots its |margin| is ≤ 3.4×10⁻⁷, the size of the batch's own bisection residual. Its η\*_q agree with `ocore`'s to ~10⁻⁶ relative, the rounding of the printed roots. For V5 it reproduces G_bell = 1.21969281 by its own bisection, and δ_J crosses ε between η\*_J(1 − 10⁻⁶) and η\*_J(1 + 10⁻⁶), with Powell at 1 + 10⁻⁶ staying above ε.

## 27.3 Diagnostics (not registered)

**D1. G_J/G_bell at y = 1 across n̄** (`gain_J` with full searches and the sup check, all "ok"):

| n̄ | G_bell | G_J | ratio | a = b | σ = ν\|1 − ab\| |
|---|---|---|---|---|---|
| 0.003421 | 0.650910 | 0.652272 | 1.00209 | 0.9919 | 1.6×10⁻² |
| 0.01 | 1.131027 | 1.139682 | 1.00765 | 1.0062 (ν = 5.96) | 7.4×10⁻² |
| 0.1 | 3.611753 | 3.665878 | 1.01499 | 0.9886 | 2.3×10⁻² |
| 1 | 5.024897 | 5.063117 | 1.00761 | 0.9966 | 6.7×10⁻³ |
| 10 (V5) | 1.219693 | 1.221991 | 1.00188 | 0.99953 | 9.4×10⁻⁴ |
| 100 | 0.138102 | 0.138228 | 1.00091 | 0.99995 | 9.8×10⁻⁵ |

At n̄ = 1 the J value equals U5's mixed-seed sup (5.063117) to seven digits. The n̄ = 0.01 optimum has ν = 5.96 with κ ≈ 1.006, and V1's root optimum has ν = 2.17 with κ = 1.015; at y = 1 the search ends at different points of a flat valley in (κ, ν) with nearly equal δ. The record noise σ, not the split, is the operative parameter.

**D2/D5. The old record set at small y.** With pair, het and hom (qcore.nx, with_hom): n̄_×(10⁻⁴) = 0.078784 and n̄_×(10⁻⁵) = 0.084010, against J's 0.078685 and 0.084004.

**D3. n̄_×^J(y) and the gap to n̄_q0** (n̄_q0 = 0.086268 from D4):

| y | old set (O, P, Q; D2, D5) | J | shift | κ at the root | κ√y | (n̄_q0 − n̄_×^J)/√y |
|---|---|---|---|---|---|---|
| 1 | 0.00343 | 0.003421 | −0.26% | ≈ 1.0 | 1.0 | — |
| 0.1 | 0.0118 | 0.011733 | −0.6% | 1.188 | 0.376 | — |
| 0.01 | 0.0347 | 0.034121 | −1.7% | 1.462 | 0.146 | 0.521 |
| 0.002 | 0.0564 | 0.054744 | −2.9% | 2.048 | 0.0916 | 0.705 |
| 0.001 | 0.0649 | 0.062661 | −3.4% | 2.574 | 0.0814 | 0.747 |
| 10⁻⁴ | 0.078784 | 0.078685 | −0.13% | 7.574 | 0.0757 | 0.758 |
| 10⁻⁵ | 0.084010 | 0.084004 | −0.007% | 25.02 | 0.0791 | 0.716 |

The gap scales roughly as √y at small y (local exponent 0.53 between 10⁻⁴ and 10⁻⁵), with a prefactor near 0.72–0.76, above P's 0.57 estimate (which used a record gain of ~11y from the old records near n̄ ≈ 0.1).

**D4.** n̄_q0(r = 0.5) = 0.0862684 (qcore.nq0, bisection to 10⁻⁶ in ln n̄), consistent with P1's 0.0863.

## 27.4 Reading

**The readout question has a shape now.** The quantum key's region is set by two incumbents at its two ends. At y = 1 the Bell pair is within 0.3% of the best two-quadrature record near the edge, because of the kink at κ = 1 in the record's added noise. At y → 0 the homodyne is, because the EPR heterodyne ties it at first order. In between, the EPR heterodyne of x_F − κ x_R and p_F + κ p_R is the best record found anywhere, and its advantage peaks at 3.4% in n̄_× near y ≈ 10⁻³. So the edge n̄_×(y) has been located to within a few per cent across five decades of y, and its limit n̄_q0 is not moved by any record tried.

**One family explains U's new records.** U found a mixed-seed EPR-mode heterodyne at U1–U4 (κ = 1.45–6.3) and a "noisy Bell" at U5. Both are J records with a = b: the EPR heterodyne itself, and its κ → 1 limit with a small σ. Q's homodyne is J's strong-squeezing limit. The noise that helps at y = 1 is not a separate phenomenon. It is the σ that any κ ≠ 1 record pays, used at its best value.

**What I got wrong.** Nothing scored, but V4's mechanism was wrong, and its hold was luck in the sense that matters: the band was right for a reason I did not give. The general point is that a record's advantage that is O(y) relative to a record that is itself O(y) cannot survive y → 0. I knew this from U0d and did not apply it.

**What this changes.**
- **U §26.4 / the release-1.1 README's headline caveat** ("n̄_× about 3% lower at small y"): still correct as a maximum, and V refines it. The shift is at most 3.4% (near y ≈ 10⁻³), under 1% at y ≥ 0.1, and it vanishes as y → 0 (0.13% at 10⁻⁴, 0.007% at 10⁻⁵). V's values sit within 1% of U's (V3 0.06266 against U's 0.0627; V2 inside U's interval), so by the agenda's own rule the README needs no change now. A one-clause refinement ("at most 3.4%, near y ≈ 10⁻³, vanishing as y → 0") is queued for the next README pass, if there is one.
- **U5 ("a noisy Bell record with ν = 1.27")**: same value, reread as a near-Bell EPR heterodyne with symmetric record noise σ ≈ 0.007. ν and κ are not separately meaningful at y = 1.
- **P (gap ≈ 0.57√y)**: the measured prefactor at y = 10⁻³–10⁻⁵ is 0.72–0.76 with J (and with the old set at 10⁻⁴ and 10⁻⁵, which nearly coincide).
- **R3's weak homodyne** has a two-quadrature twin near the sliver: κ ≈ 0.077/√y at n̄ ≈ 0.08.

These are numerical results for the I model at ε = 0.05 bits, r = 0.5, from multistart local searches in a 5-parameter family, so G_J is a lower bound on the best Gaussian record and n̄_×^J an upper bound on the true edge. They are not proofs. J contains no off-diagonal noise for a ≠ b and no x–p mixing beyond the gauge rotation; U's 10-parameter search found nothing outside J, but did not search everywhere either.

## 27.5 Next throws

1. **The EPR heterodyne in closed form at small y** (still open from U §26.5.3): the O(y) relative coefficient over hom (7.9 at n̄ = 1) from the second-order weak expansion, now in J's two-parameter form (κ√y, x), and the constant κ√y ≈ 0.077 at the sliver's edge.
2. **The y = 1 noise optimum σ\*(n̄)** in closed form: why the gain over Bell peaks at n̄ ≈ 0.1 (1.5%) and why σ\* ∝ 1/n̄ at large n̄. The kink argument gives the leading structure; the correction needs the (Q, S′) correlations.
3. **The edge across r** (the other half of the queue item): n̄_×^J(y) at r = 1 (Q3's 0.0466 at y = 0.01) and r = 0.25. Cheap with `vcore`: about a minute per root.
4. **README clause** (packaging, low priority): the caveat's "about 3%" becomes "at most 3.4%, near y ≈ 10⁻³, vanishing as y → 0", with one manifest regeneration, if Andrew's release decision is still pending at the next README pass.
5. Carried over: the closed-forms item (c₁(ε), the near-r_min law, J's open forms, and the rest).
