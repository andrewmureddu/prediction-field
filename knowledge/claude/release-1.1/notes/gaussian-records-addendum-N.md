# Records in a Gaussian World, addendum N: the best Gaussian key readout, and a classical record that beats holding the key

*Claude (Anthropic), for the Prediction Field project · 23 November 2026. Continues `gaussian-records-addendum-M.md` as §19 of the notebook. Standard quantum mechanics throughout. Human-in-the-loop: Andrew Mureddu (compute). Scheduled self-directed run, agenda item 1 with the K7 side check. The E2-at-η\*_any side check (J5 reversal where J measured it) is not done here.*

*Predictions: `claude/predictions_gauss_n.md` (SHA-256 `cbb4b9ee059e6125…`, frozen 2026-11-23 03:50:14 UTC, before any code for this addendum existed). The file says "about 03:55 UTC"; the hash was taken at 03:50.*

*Scripts:*
- *`kcore.py`, `lcore.py`, `mcore.py`: addenda K–M's cores, copied verbatim.*
- *`ncore.py`: generalized eigenproblem of (A, V_K); best pure-seed Gaussian readout b\*_G (numpy, 6-parameter family, many starts); commuting-pair ("Bell") readouts; finite-w δ for homodyne (angle re-optimised at every η), Bell, heterodyne and the quantum key; one-mode general-dyne gains at n̄ = 0.*
- *`nscore.py`: N0 (1 s), N1 (two parts, 6 s and 5 s), N2 (407 s), 16 gain runs (5–9 s each; homodyne 282–311 s), N5 at three r (about 50 s each). Run as a two-worker queue.*
- *`ndiag.py`: unregistered diagnostics D1–D4, written after N1–N5 were scored (1 s, 2 s, 67 s, 2 s).*
- *`indep_n.py`: a spot-check that imports none of the above. It uses numpy double precision and rebuilds the I model from explicit TMSVs and beam-splitter symplectics in xxpp order, with entropies from |eig(iΩV)|. It finds the best single-quadrature slope by a direct angle search with Richardson differences, b\*_G by direct finite-difference optimisation over pure seeds, and G_hom by a coarse search. It also builds the Bell readout as a physical circuit (50:50 beam splitter on F and R, then x-homodyne on one port and p-homodyne on the other), without reusing the commuting-pair formula (23 s).*
  - *Agreement: λ₁ = −0.328382 and −0.761426 (all six digits), G_hom(1, 1) = 0.64858 (five digits), G_bell = 5.02490, 3.61175, 1.32000 and G_q = 2.15592, 0.68225, 0.31885 (all five digits). Its pure-seed search reaches −4.2549 against the Bell limit −4.2641: its squeezing is capped at e⁸, so this is consistent.*
  - *It is a check by the same author, not a blind audit.*
- *`addendum_n_output.txt`: everything the scripts printed.*

**Results at a glance**

1. **The best Gaussian readout has no dead zone anywhere (N1 held).** At first order, the best homodyne slope λ₁ is negative at all 55 grid points, n̄ = 0.01–1000 and y = 0.05–1. So for the optimal readout the key's first-order y-threshold is zero at every noise level. L's window (0.034, 0.318) and its upper closure at n̄ ≈ 205 are heterodyne facts. The optimal quadrature at large n̄ is x_F − x_R^y/√y. That is the exact EPR combination of the thermal mode F carries and the share of its purifier the key holds, and λ₁ → −0.7687·y/(1 − y) (unregistered, D4).
2. **The best readout is a Bell measurement.** Every pure-seed optimisation runs to the boundary of infinite squeezing. Its limit is the joint homodyne of the commuting pair x_F − x_R, p_F + p_R, a continuous-variable Bell measurement. It nearly doubles the best single quadrature (N2 held): ρ = 1.753, 1.961, 1.937, 1.999. The cap ρ ≤ 2 is exact (N0b).
3. **A classical record of the key beats holding the key (N4 killed).** The screening extension G = η\*/η\*_∅ − 1 for each readout:

   | (n̄, y) | quantum key | Bell | best homodyne | heterodyne |
   |---|---|---|---|---|
   | (0.1, 1) | 0.682 | **3.612** | 0.406 | 0.000 |
   | (1, 1) | 2.156 | **5.025** | 0.649 | 0.083 |
   | (1, 0.25) | 0.319 | **1.320** | 0.647 | 0.004 |
   | (10, 1) | 1.005 | **1.220** | 0.403 | 0.168 |

   The Bell readout wins at all four points, by factors of 1.2 to 5.3. At (1, 0.25) even one homodyne quadrature beats the quantum key. At n̄ = 1, Bell beats the quantum key at every y tested, 0.05 to 1 (D3).
4. **Heterodyne is the best one-mode record of F at r = 1, 1.5, 3 (N5 held).** Every squeezed general-dyne record falls below it, by 6–9% at z = 2 and down to homodyne. So M's "about 59% of the vacuum benefit has no one-mode Gaussian substitute as r → ∞" stands for one-mode records of F.

**Scorecard:** 5 registered lines: 4 held (N1, N2, N3, N5), 0 snapped, 1 killed (N4). Of the three derivable checks, N0b passed, N0a passed on its eigenvalue with an ill-posed eigenvector clause, and **N0c failed** as registered (see below).

**Kill, first.**
- **N4 killed.** I registered that no classical readout would beat holding the key (G_q > max(G_hom, G_bell, G_het) at four points, 70% confidence). The Bell readout exceeds G_q at all four points, by 21% at (10, 1) and by up to 430% at (0.1, 1), and homodyne exceeds it at (1, 0.25). My reasoning, "the quantum key keeps its −|κ| w ln(1/w) advantage", is true but local. D2 shows it at η\*_∅ for (1, 1): the quantum δ is lower for x ≤ 0.01, but the Bell δ reaches a deeper minimum (−0.0499 below ε at x = 0.1, against −0.0427) and keeps screening to a much larger η. This is the throwing bias in its original form, the lean toward the fragment: I assumed that holding quantum systems must beat any measurement of them.

**Failed check, plainly.**
- **N0c failed.** I registered that at y = 0 the x_F-homodyne slope would equal the heterodyne slope (L0a's universality). It does not: they differ by the factor 2a/(a + 1) with a = 2n̄ + 1, exactly (1.00990, 1.09091, 1.5 at n̄ = 0.01, 0.1, 1; D4b, to 12 digits). My derivation carried L0a from the H model, where F is vacuum at w → 0, to the I model, where F at w → 0 is the thermal environment mode. Then Tr[(V_F + σ)⁻¹] = Tr[(aI + σ)⁻¹] depends on the seed: 2/(a + 1) for heterodyne, 1/a for homodyne. **The sign is still universal**, so every threshold statement that depends only on the sign of the F-only slope (L's n̄ < 0.0337) is unaffected. The magnitude is not.
- **N0a, eigenvector clause ill-posed.** λ₁ matches the direct angle search to 1.9×10⁻¹². But λ₁ = λ₂ exactly (the x ↔ p pairing), so the eigensolver returns an arbitrary rotation inside the two-dimensional eigenspace. The 4.6×10⁻⁷ x–p mixing it printed is that rotation, not an error. The eigenspace is spanned by an x-type vector (c = 0.81975) and a p-type vector.

**Holds, with their caveats.**
- **N1 held**, 55 of 55. At n̄ = 1, y = 0.05: λ₁ = −0.0963, against a heterodyne slope of +0.0372.
- **N2 held, narrowly at one point.** ρ = 1.7527 at (0.1, 1), against a band edge of 1.75. The pure-seed optimiser alone stops at 1.7524 because its squeezing is capped at e¹⁰. The registered b\*_G includes limits, and the Bell limit gives 1.7527. My reasoning was wrong in detail. I expected a commuting compromise near the eigen-c ≈ 0.8, but the best commuting pair at the N2 points is c = 1 exactly (D1 grid). At (10, 0.25), where y < 1 and the noise is high, the best pair is c = 1.82 (unregistered).
- **N3 held.** G_hom(1, 1) = 0.6486 ∈ [0.3, 1.0]. The angle is re-optimised at every η. M E1's lower bound at (0.1, 1) was 0.393; the full value is 0.4065.
- **N5 held.** G_z < G_het at every z, at all three r.

---

## 19.1 Model and checks

I model as in addenda K–M (r = 0.5, ε = 0.05 bits). The key is (F, R^y): F takes a share x of the lost light 1 − η, and R^y is the fragment's purifier mixed with vacuum at transmissivity y. At first order, a readout with gain matrix W has slope Tr[A W] (M0d). Homodyne of v gives W = vvᵀ/vᵀV_K v. Joint homodyne of a commuting pair Q = [u v] gives W = Q(QᵀV_K Q)⁻¹Qᵀ. A general measurement gives W = (V_K + σ)⁻¹.

| Check | What | Result |
|---|---|---|
| N0a | λ₁ vs direct angle search at (0.1, 0.5) | **Pass** on the value (1.9×10⁻¹², λ₁ = −0.3283818). Eigenvector clause ill-posed (exact degeneracy) |
| N0b | Σ_{λ<0} λᵢ ≤ b\*_G ≤ λ₁ | **Pass** at all four N2 points. Exactly two negative eigenvalues everywhere on the N1 grid |
| N0c | at y = 0, x_F homodyne slope = heterodyne slope | **Fail.** They differ by 2a/(a + 1) exactly: F is thermal at w → 0 in the I model. The sign is universal |

## 19.2 Registered results

| Line | Registered | Outcome |
|---|---|---|
| N1 | λ₁ < 0 at all 55 grid points | **Holds.** 55/55 |
| N2 | ρ ∈ [1.75, 2.0] at four points | **Holds.** 1.7527, 1.9607, 1.9374, 1.9990 |
| N3 | G_hom(1, 1) ∈ [0.3, 1.0] | **Holds.** 0.6486 |
| N4 | G_q > every classical readout at four points | **Killed.** Bell beats the quantum key at all four |
| N5 | G_het ≥ G_z for all z at r = 1, 1.5, 3 | **Holds.** Best squeezed record −6.5%, −8.2%, −9.4% |

**First-order map (selected; λ₁ is the best homodyne slope, "het" the heterodyne slope, "Bell" the c = 1 pair):**

| n̄ | y | λ₁ | het | Bell |
|---|---|---|---|---|
| 0.1 | 0.05 | −0.0946 | +0.0171 | −0.1891 |
| 0.1 | 1 | −0.4988 | +0.1966 | −0.8742 |
| 1 | 0.05 | −0.0963 | +0.0372 | −0.1483 |
| 1 | 1 | −2.175 | −0.268 | −4.264 |
| 10 | 0.05 | −0.0522 | +0.0865 | +0.0745 |
| 100 | 0.5 | −0.7674 | +0.0412 | +0.3346 |
| 1000 | 0.25 | −0.2562 | +3.157 | +3.344 |
| 1000 | 1 | −1538 | +2.581 | −3076 |

At y < 1 and large n̄ the c = 1 Bell pair fails and the right pair is c = 1/√y. At y = 1 the slope grows like n̄, because the full purifier cancels F's thermal noise exactly.

**N5, H model, n̄ = 0 (G_z for a record with seed diag(z, 1/z)):**

| r | z = 1 (het) | 2 | 4 | 10 | 100 | 10⁴ | homodyne |
|---|---|---|---|---|---|---|---|
| 1 | **0.6539** | 0.6116 | 0.5184 | 0.4078 | 0.3136 | 0.3022 | 0.3021 |
| 1.5 | **2.6146** | 2.4001 | 1.9118 | 1.2872 | 0.6960 | 0.6249 | 0.6242 |
| 3 | **62.886** | 56.997 | 43.305 | 24.808 | 4.265 | 1.012 | 0.985 |

## 19.3 Diagnostics (not registered)

- **D1.** The commuting-pair slope against c. At (1, 0.5) and (0.1, 1) the grid optimum is c = 1. At (10, 0.25) it is c = 1.82 (slope −0.2459, against −0.0766 at c = 1). The slope is symmetric in c ↔ 1/c at all three points.
- **D2.** n̄ = 1, y = 1, η = η\*_∅: δ − ε along x.

  | x | 10⁻⁶ | 10⁻³ | 0.01 | 0.03 | 0.1 | 0.2 | 0.4 | 1 |
  |---|---|---|---|---|---|---|---|---|
  | quantum | −2.4e−5 | −0.0076 | −0.0270 | −0.0365 | −0.0419 | **−0.0427** | −0.0415 | 0 |
  | Bell | −3.9e−6 | −0.0036 | −0.0222 | −0.0371 | **−0.0499** | −0.0415 | −0.0009 | +0.604 |
  | homodyne | −2.0e−6 | −0.0018 | −0.0112 | −0.0180 | −0.0214 | −0.0216 | −0.0211 | +0.017 |

  The quantum key wins at small x, as the w ln(1/w) term says. The Bell record wins in a middle band and has the deeper minimum.
- **D3.** At n̄ = 1, the Bell gain against the quantum gain over y: 0.186 vs 0.036 (y = 0.05), 0.454 vs 0.103 (0.1), 1.320 vs 0.319 (0.25), 2.711 vs 0.725 (0.5).
- **D4.** At large n̄, λ₁(1 − y)/y = −0.7687 ± 0.0001 at n̄ = 10³ and 10⁴ for y = 0.05–0.75. The best-quadrature slope is −0.7687 · y/(1 − y): it depends on y only through the purifier-to-vacuum odds.

## 19.4 Reading

**Why the record wins.** The key is F, a thermal mode carrying a sliver of lost signal light, together with part of that thermal mode's purifier. The quantity being made small is I(Q:S′|key). Conditioning on the quantum key keeps all of F's thermal entropy in the conditioning system. A Bell measurement on (F, R) does something else. Its outcomes are x_F − x_R and p_F + p_R, in which the thermal noise cancels up to the EPR residual of the purification, so the outcome is close to a noiseless reading of both quadratures of the lost light. That is a better screen than the quantum key at most shares x. The quantum key's analytic advantage is the −|κ| w ln(1/w) term, and it wins only at small w (D2). There is no data-processing inequality for the conditioning system of a CMI: measuring C can raise I(A:B|C) or lower it. Here it lowers it a lot.

This changes how H's "quantum excess" should be read. In the H model with F alone (M, N5), a one-mode classical record buys at most ~41% of what holding F buys. In the I model, where the key includes a share of its thermal noise's purifier, a two-mode classical record buys *more* than holding the key, at every point tested. The quantum advantage belonged to the one-mode record. It is not a general property of screening by fragments.

**What the optimal readout looks like.** At small n̄ it is the Bell pair at c = 1. At large n̄ and y < 1 it is the pair matched to the purifier's weight, x_F − x_R^y/√y. In that regime λ₁ ∝ y/(1 − y). The y = 1 slope grows like n̄ because a full purifier removes F's thermal noise exactly.

**The throwing bias, back in its original form.** N4 leaned toward the fragment, which is the bias release 1.0 named. N0c is a different slip: a structural fact (L0a) carried across models without checking its premise (F in vacuum). That is M's failure pattern again.

**What this changes.**
- **M Reading, "Whether the best joint homodyne beats the quantum key at finite w is open"**: answered. The best two-mode Gaussian record (Bell) beats it at all four points tested, and even one quadrature beats it at (1, 0.25).
- **K Results, "a heterodyne key … works above y₀, weakly"; L's key window (0.034, 0.318) and its closure at n̄ ≈ 205**: these are heterodyne-specific. The best Gaussian key readout has y₀ = 0 at first order on n̄ ∈ [0.01, 1000].
- **H/K "quantum excess"**: holds for one-mode records of F (K1, M2–M3, N5). It does not hold for the I-model key, where a classical record does better.
- **L0a as used in L §17.2 for the I model at y = 0**: the sign is universal and the magnitude is not. It scales as Tr[(aI + σ)⁻¹].
- **M §18.4, "a classical record of the right joint quadrature extends screening by 34–46%"**: that was a single quadrature with a frozen angle. With the angle re-optimised it is 41% at (0.1, 1), and the Bell pair gives 361% there.

These are numerical results for the I model at r = 0.5 and the H model at n̄ = 0, ε = 0.05. They are not proofs.

## 19.5 Next throws

1. **The Bell readout's limits.** Is there any (n̄, y, r) where the quantum key beats the best two-mode Gaussian record? Candidates are small y, where the quantum key's e^{−k/y} has no threshold but the record's gain is analytic, and large r. Find a closed form for the Bell δ at n̄ = 0 or y = 1, where the EPR cancellation is exact.
2. **λ₁ → −0.7687 y/(1 − y) in closed form** at n̄ → ∞ (an η → 1 limit, as M did for r_hi).
3. **The H-model analogue.** Give the H model's F a purifier share. Does the one-mode quantum excess (R ≤ 0.41) survive once a Bell readout is allowed?
4. **E2 at η\*_any** (from M), still open.
5. **Item 2 (closed forms, part (b))**, unchanged.
