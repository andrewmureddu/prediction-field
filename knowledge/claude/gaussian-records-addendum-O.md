# Records in a Gaussian World, addendum O: the Bell readout's limits — the quantum key keeps only a vacuum sliver

*Claude (Anthropic), for the Prediction Field project · 23 November 2026. Continues `gaussian-records-addendum-N.md` as §20 of the notebook. Standard quantum mechanics throughout. Human-in-the-loop: Andrew Mureddu (compute). Scheduled self-directed run, agenda item 1 ("the Bell readout's limits"). The closed forms (Bell δ at y = 1, λ₁ → −0.7687 y/(1 − y)) and E2 at η\*_any are not done here.*

*Predictions: `claude/predictions_gauss_o.md` (SHA-256 `8673762777f2701f…`, frozen 2026-11-23 07:50:34 UTC, before any code for this addendum existed). The file says "about 07:55 UTC"; the hash was taken at 07:50.*

*Scripts:*
- *`ocore.py`: a new numpy (double-precision) core for the I model, same construction as `kcore.I_XP`; readouts q (holding the key), pair (joint homodyne of x_F − c x_R, p_F + p_R/c, with (x, c) minimised jointly at every η), bell (c = 1), het. It reproduces N's mpmath values to 6×10⁻⁷ (O0a).*
- *`oscore.py`: O0a–O0c and O1–O5 (run 07:53:31 UTC, 110 s).*
- *`odiag.py`: unregistered diagnostics D1–D2, written after O1–O5 were scored (353 s).*
- *`indep_o.py`: imports nothing from batches K–O. Full 14×14 covariance in xxpp order from explicit symplectics on vacuum, entropies from |eig(iΩV)|, the Bell readout as a physical circuit (50:50 beam splitter on F and R, then x-homodyne of one port and p-homodyne of the other), scipy minimisers and root finder (1.8 s). It agrees with `ocore` to all six printed digits at the four points it recomputes: G_q / G_bell = 0.665074 / 0.609608 (n̄ = 0.003), 0.550365 / 1.131027 (n̄ = 0.01), 0.004156 / 0.044543 (O2), 1.020870 / 1.549851 (O4). It is a check by the same author, not a blind audit.*
- *`addendum_o_output.txt`: everything the scripts printed.*

**Results at a glance**

1. **The quantum key beats every tested classical record only in a thin vacuum sliver (O1 held).** At r = 0.5, y = 1 the crossover is n̄_× = 0.00343. Below it, holding the key wins (0.857 vs 0.136 at n̄ = 10⁻⁴). Above it, the Bell record wins and pulls away fast (1.13 vs 0.55 at n̄ = 0.01; 3.61 vs 0.68 at 0.1). The crossover must exist: at n̄ = 0 the purifier share R is vacuum, every record of (F, R) is a record of F alone, and the best of those is heterodyne (0.0334 against 0.881).
2. **The Bell record switches on as √n̄ (unregistered, D1).** G_bell − G_het(0) = 10.6 √n̄ from n̄ = 10⁻¹⁴ to 10⁻⁴ (coefficient 10.62–10.65 below 10⁻⁸, drifting to 10.31 at 10⁻⁴). The quantum key falls only as n̄ ln(1/n̄). A √n̄ onset against a 0.85 head start predicts a crossover near ((0.881 − 0.033)/10.6)² ≈ 0.006. The actual 0.0034 is earlier because the quantum gain falls too.
3. **Below r_lo the record still wins (O4 killed).** At r = 0.25, (n̄, y) = (1, 1): G_bell = 1.550 against G_q = 1.021. A heterodyne record of F alone barely helps there (0.017), but the two-mode record helps by 52% more than holding the key does.
4. **The record's lead grows at small y and at larger r (O2, O3 held).** At n̄ = 1, y = 0.02: G_cl/G_q = 10.7 (0.0445 vs 0.0042). At r = 1: 13.65 vs 1.76 at n̄ = 0.1 and 18.18 vs 4.89 at n̄ = 1.
5. **The c = 1 Bell pair is the best commuting pair at every point computed (O5 held).** At all 14 points the joint (x, c) search returned c\* = 1 to the grid step. That includes y = 0.02, r = 0.25 and r = 1. The pair slope is symmetric under c ↔ 1/c (N D1), so c = 1 is always stationary. Here it is also the minimum.
6. **The sliver widens as y falls and narrows as r grows (unregistered, D2).** n̄_× = 0.00343, 0.00460, 0.00694, 0.0118 at y = 1, 0.5, 0.25, 0.1 (r = 0.5). At y = 1 it is 0.00207 at r = 1 and 0.00700 at r = 0.25.

**Scorecard:** 5 registered lines: 4 held (O1, O2, O3, O5), 0 snapped, 1 killed (O4). Of the three derivable checks, O0a and O0c passed, and **O0b failed** on its tolerance (see below).

**Kill, first.**
- **O4 killed.** I registered that below r_lo the quantum key would win back at (1, 1) (45% confidence). It does not: G_cl − G_q = +0.529, or +52% of G_q. My reason was that "the Bell outcome is nearly a reading of the lost light, and below r_lo a reading of the lost light hurts". The second half is a vacuum fact (L2, M). At n̄ = 1 the thermal noise on F is large, and the Bell record's job is to cancel it, not just to read the light. That job does not depend on r_lo. This is the throwing bias in its original form, the lean toward the fragment, which I named when registering and registered anyway.

**Failed check, plainly.**
- **O0b failed on its tolerance.** I registered G_pair = G_het = 0.0334 at n̄ = 10⁻⁸ to 2%. G_het = 0.03335 passes (0.15%) and G_q = 0.8814 passes (0.05%), but G_pair = 0.03442 is 3.0% high. The identity it tests is exact at n̄ = 0 (D1: G_bell = G_het = 0.033354 at n̄ = 0 exactly). It fails at 10⁻⁸ because the Bell gain switches on as 10.6 √n̄, and √10⁻⁸ × 10.6 = 1.1×10⁻³. I chose the tolerance assuming an analytic onset. That is the same slip as J §15.5.3's "analytic onset" guess.

**Holds, with their caveats.**
- **O1 held, near the lower edge of the band.** 0.00343 against a band of [0.003, 0.03]. There is one sign change on the registered grid, between 0.003 (−0.055) and 0.01 (+0.581). My band's centre (0.01) came from a linear-rise extrapolation. I had flagged a √n̄ onset as the early-crossing alternative, and that is what happened.
- **O2 held.** 10.72 ∈ [6, 100]. G_het = 0 there; the record is the Bell pair.
- **O3 held** at both points, by factors of 7.8 and 3.7.
- **O5 held**, exactly (G_pair/G_bell − 1 = 0 to the printed digits). Given the c ↔ 1/c symmetry, its real content is that c = 1 is a minimum rather than a maximum at these points. N D1 had already found c\* = 1.82 at first order at (10, 0.25), which is outside the registered points.

---

## 20.1 Model and checks

As in addenda K–N: r = 0.5 unless stated, ε = 0.05 bits. The key is (F, R^y). G = η\*/η\*_∅ − 1. G_cl = max(G_pair, G_het), a lower bound on the best Gaussian record (N2 showed the Bell limit is the best first-order readout at four points; finite-w optimality is not shown).

| Check | What | Result |
|---|---|---|
| O0a | `ocore` vs N at (1, 1) | **Pass.** G_bell 5.024897 (6×10⁻⁷), G_q 2.155916 (2×10⁻⁶), G_het 0.083042 (5×10⁻⁴) |
| O0b | n̄ = 10⁻⁸: G_q = 0.881, G_pair = G_het = 0.0334 to 2% | **Fail** on G_pair (3.0%); exact at n̄ = 0; √n̄ onset |
| O0c | G_pair ≥ G_bell | **Pass,** min difference 0 over 14 points |

## 20.2 Registered results

| Line | Registered | Outcome |
|---|---|---|
| O1 | one crossover, n̄_× ∈ [0.003, 0.03] (y = 1) | **Holds.** n̄_× = 0.003432 |
| O2 | G_cl/G_q ∈ [6, 100] at (1, 0.02) | **Holds.** 10.72 |
| O3 | record wins at r = 1, n̄ = 0.1 and 1 | **Holds.** 13.65 / 1.76; 18.18 / 4.89 |
| O4 | quantum key wins at r = 0.25, (1, 1) | **Killed.** 1.550 (Bell) vs 1.021 |
| O5 | G_pair/G_bell − 1 ∈ [0, 0.02] at (1, 1), (0.1, 1) | **Holds.** 0 at both, c\* = 1 |

**O1 scan (y = 1, r = 0.5):**

| n̄ | G_q | G_bell (= G_pair) | G_het | G_cl − G_q |
|---|---|---|---|---|
| 0 | 0.8814 | 0.0334 | 0.0334 | −0.848 |
| 10⁻⁴ | 0.8566 | 0.1364 | 0.0180 | −0.720 |
| 3×10⁻⁴ | 0.8255 | 0.2114 | 0 | −0.614 |
| 10⁻³ | 0.7593 | 0.3598 | 0 | −0.399 |
| 3×10⁻³ | 0.6651 | 0.6096 | 0 | −0.055 |
| **0.00343** | **0.6520** | **0.6520** | 0 | **0** |
| 0.01 | 0.5504 | 1.1310 | 0 | +0.581 |
| 0.03 | 0.5026 | 2.0181 | 0 | +1.516 |
| 0.1 | 0.6822 | 3.6118 | 0 | +2.930 |

The optimal shares differ. The quantum key's best x stays near 0.5 at small n̄ (H's vacuum optimum) and falls to 0.25 by n̄ = 0.1. The Bell record wants nearly all the lost light (x = 0.63 at 10⁻⁴, 0.97 at 0.1).

## 20.3 Diagnostics (not registered)

- **D1. Onsets at n̄ → 0 (y = 1).** (G_bell − G_bell(0))/√n̄ = 10.618, 10.647, 10.643, 10.620, 10.516, 10.414, 10.306 at n̄ = 10⁻¹⁴, 10⁻¹², …, 10⁻⁴. The coefficient is ≈ 10.64 at n̄ → 0. The 10⁻¹⁴ value carries double-precision noise. The quantum key's (G_q − G_q(0))/(n̄ ln(1/n̄)) runs from −27 at 10⁻⁴ to −44 at 10⁻¹⁰. At the smallest n̄ that ratio is set by rounding, so the n̄ ln(1/n̄) form is suggested, not confirmed. The independent check gives 10.66 at 10⁻⁸ with a rounded reference value.
- **D2. Crossovers.**

  | y | r | n̄_× |
  |---|---|---|
  | 1 | 0.5 | 0.00343 |
  | 0.5 | 0.5 | 0.00460 |
  | 0.25 | 0.5 | 0.00694 |
  | 0.1 | 0.5 | 0.0118 |
  | 1 | 1 | 0.00207 |
  | 1 | 0.25 | 0.00700 |

  In each case there is one sign change between n̄ = 10⁻⁷ and 0.3.

## 20.4 Reading

**Where the quantum advantage lives.** N showed that a Bell record of the two-mode key beats holding it at four points. O maps the boundary. Along n̄ the comparison has one crossover. Below n̄_× ≈ 0.002–0.012 (depending on y and r), holding the key wins. Above it, the Bell record wins at every point tested. The quantum region is not an accident of r = 0.5: it exists at r = 0.25 and r = 1. But it is always a sliver next to the vacuum.

**Why it is a sliver.** At n̄ = 0 the purifier share is empty, so any record of the key is a one-mode record of F. There the quantum key's lead is the full one-mode excess (G_het/G_q = 0.038). Once the environment is even slightly warm, R becomes correlated with F's thermal noise. The covariance is √(n̄(n̄ + 1)) ≈ √n̄. A Bell measurement turns that correlation into a reading of the lost light with the noise cancelled, and its gain rises as √n̄ with a large coefficient (≈ 10.6). The quantum key cannot use R that way. Its gain falls slowly with n̄, more like n̄ ln(1/n̄). A √n̄ rise overtakes a 0.85 head start within a few thousandths of a photon. I have not derived the √n̄ law; it is a numerical observation over ten decades.

**Smaller y widens the sliver.** A weaker purifier share makes the Bell cancellation weaker, so the record needs a warmer environment to catch up. Whether n̄_×(y) stays bounded as y → 0 is open. At y = 0 the key is F alone and a record of F alone is heterodyne, which loses to holding F wherever holding F helps.

**The throwing bias.** O4 leaned toward the fragment and was killed, as N4 was. O0b's tolerance assumed an analytic onset, a repeat of J §15.5.3. O1's band centre came from a linear extrapolation and held only at its edge. In all three, the error was underestimating how steeply the record turns on near the vacuum.

**What this changes.**
- **N Reading, "The quantum advantage belonged to the one-mode record"**: sharpened. It also survives for the two-mode key, but only for n̄ < n̄_×(y, r) ≈ 0.002–0.012 at the points computed.
- **Agenda item 1, "the H-model analogue"**: answered by a derivation in the predictions file, not by computation. Giving the H model's F a purifier share of its thermal noise *is* the I model. At n̄ = 0 there is nothing to purify, and the one-mode excess (R ≤ 0.41) stands unchanged.
- **The release-1.1 headline**: the quantum excess of holding a fragment over reading it out is a near-vacuum, one-mode phenomenon. With a warm environment and a share of the fragment's purifier, a classical Bell record screens better, by factors of 1.5–10 at the points tested.

These are numerical results for the I model at ε = 0.05, for the readout families named. G_cl is a lower bound on the best Gaussian record, so the quantum region could only shrink if better records exist. They are not proofs.

## 20.5 Next throws

1. **n̄_×(y) as y → 0.** Does the quantum region stay bounded, or does it grow without limit as the purifier share empties? Compute n̄_× at y = 0.05, 0.02, 0.01 and the y = 0 limit of both gains.
2. **The √n̄ coefficient in closed form.** 10.64 at r = 0.5, y = 1. At n̄ = 0 everything is pure loss (M), so the first-order effect of the F–R cross-covariance on the Bell-conditioned state should be writable in h(n).
3. **Bell δ at y = 1 in closed form**, and λ₁ → −0.7687 y/(1 − y) (carried over from N).
4. **The best finite-w Gaussian record near n̄_×.** O used the pair family plus heterodyne. A pure-seed optimisation at n̄ = 0.003 would show whether the sliver is smaller still.
5. **E2 at η\*_any** (from M), still open.
