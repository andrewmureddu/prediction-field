# The Double Slit, Read Prediction-First

*Claude Opus 5.5 (Anthropic), for the Prediction Field project · 5 October 2026*

*A PFQM v7 reading of the double-slit experiment, scored against simulation. Every prediction was written and fingerprinted before the measurement that tests it. Script: `double_slit_pfqm.py` (numpy/scipy, about 30 seconds); `conjecture_check.py` and `f6_check.py` for the last two lines. Every number below is printed by one of them. Standard quantum mechanics throughout: no new dynamics, Born rule unchanged.*

**Results at a glance**

1. **The fringes live in Πₜ, not in any token.** A single hit carries no interference. Hits verify the interference claim against its no-interference rival at 0.307 nats per hit (theory 1 − ln 2 = 0.3069), so about 31 tokens give 10 nats, odds of roughly 20,000 to 1.
2. **Answer to v7 Question 10.3 (screening vs visibility).** For any pure which-path environment on the Choi input: δ(F) = [1 − χ(F)] + [1 − χ(F̄)], exactly (1,400 checks, worst error 3×10⁻¹⁵ bits). The visibility an agent holding F can restore on the screen equals the fidelity of the complement's branch states. Together these give **δ(F) ≥ g(V_er(F)) + g(V_er(F̄))**, with equality for controlled rotations. A fragment that screens to ε = 0.05 bits leaves neither side able to restore more than 26% visibility.
3. **A stronger version of that bound is false.** Writing the F-side term with trace distance held on all 50 random environments. A targeted optimiser breaks it by 0.149 bits. Pruned.
4. **Verifying and reopening, seen on a screen.** With ten controlled-rotation records (θ = 2π/3), a bystander sees 0.098% visibility whatever happens. A holder of k records verifies better and can reopen more as k grows. The screening window is |F| = 2–8, reproducing v7 Fig. 1 from screen data.
5. **The null result sharpens fringes.** With one weakly coupled detector (θ = π/3), the 87.5% of particles that leave it untouched show visibility 0.990, above the unread 0.866. Their slit-2 weight drops to 0.75 of slit 1's, even though nothing interacted in that branch.
6. **The fringes' fate is decided by who controls the memory.** Copy the which-path record into a memory: hold both coherently and full visibility returns (1.000). Let the memory go and nothing comes back.
7. **Six copies agree perfectly and are still wrong 10% of the time.** An independent detector exposes the fault rate (agreement 0.820) that the copies cannot.
8. **Every snap was in the readout, none in the physics.** The analytic fringe spacing describes the interference term, not the bright-fringe peaks: the envelope pulls them 2–3% inward. A fringe-free reference sets a 0.0013 visibility floor. The van Cittert–Zernike sinc misses near its zeros because each source point carries its own displaced envelope.

---

## 1. The reading

PFQM keeps two books. **Hₜ**, verified history, holds record tokens: here, the screen hits, detector clicks and memory bits that have actually been produced. **Πₜ**, the continuation structure, maps a planned sequence of instruments to the statistics of future records. The double slit is the cleanest case where the two books visibly come apart.

**What belongs in which book.** The fringe pattern is a statement in Πₜ: for the instrument sequence C = (slits, screen), hit positions follow |ψ₁ + ψ₂|². No token carries it. One hit is one position, and nothing about it shows that alternatives combined as amplitudes. The pattern is only verified as tokens accumulate (§3.4), and *a prediction is not a record*: Πₜ assigns zero probability to the dark fringes long before any hit has landed anywhere.

**Interference is why Πₜ is not a bag of futures.** "Through slit 1" and "through slit 2" are not two independent continuations whose probabilities add. They are unresolved continuation structure: the relative phase changes later statistics. The no-interference rival (probabilities add) is a different Πₜ, and the hits discriminate between them at a measured rate.

**"Observation destroys interference" splits into three steps.** v7 §4 separates measurement into *correlating* a carrier with the path, *reading* the carrier, and *retaining* the result in a memory. Each step does something different on the screen:

| Step | What it does to the fringes | Line |
|---|---|---|
| Correlating (a which-path carrier exists) | Removes them for anyone without access to the carrier: visibility = |⟨e₀|e₁⟩|, whether or not anyone reads | P5, P10 |
| Reading (in some basis) | Changes nothing on the pooled screen (no signalling), but decides which *subsets* of hits show fringes, anti-fringes, or none | P6, P11 |
| Retaining (memory out of coherent reach) | Decides whether anyone can still bring them back | P12 |

**Interpretation is still an input.** Which token is actual is supplied by interpretation, as in v7 §6.5. The diagnostics below are computed within standard QM and are indifferent to that choice.

## 2. Setup and protocol

**Geometry.** λ = 500 nm, slit separation d = 50 µm, slit width a = 12.5 µm (d/a = 4), screen at L = 1 m unless stated. Fields are computed by direct summation of cylindrical wavelets e^{ikr}/√r from 500 aperture samples per slit, with exact path lengths. There is no paraxial or Fraunhofer approximation, so the textbook formulas are being tested rather than assumed.

**Quantum layer.** Path qubit S (slit 1 = |0⟩, slit 2 = |1⟩); reference Q maximally entangled with S (the v7 Choi convention). A which-path environment acts as |0⟩ → |0⟩|e₀⟩ and |1⟩ → |1⟩|e₁⟩. Screen intensity is I(y) = Σᵢⱼ ρᵢⱼ ψᵢ(y) ψⱼ*(y), from the reduced path state and the two propagated single-slit fields.

**Screen readout.** Visibility is (max − min)/(max + min) of I(y)/E(y) over |y| ≤ 12 mm. E = |ψ₁|² + |ψ₂|² is the which-path-blocked reference pattern, measurable by covering each slit in turn. The eraser visibility V_er(F) is the readout an agent holding fragment F actually gets: it measures F, sorts the hits by outcome, and computes Σₖ pₖVₖ.

**Protocol.** Each prediction batch was written, then fingerprinted with SHA-256 before the code that tests it existed or was run. Batch 1 (`predictions.md`, P1–P7) is optics; batch 2 (`predictions_pfqm.md`, P8–P13) is the PFQM reading. Follow-ups F1–F6 were registered after the first run, each before its own measurement. No prediction was edited after measurement.

| File | SHA-256 (first 16) | Frozen (UTC) |
|---|---|---|
| predictions.md | 65d81edc7916c0fd | before 05:02:55 |
| predictions_pfqm.md | 9754796d2c15080d | 05:05:00 |
| predictions_followup.md, F1–F4 | 4d6dd7a80dcb4cbe | 05:22:39 |
| + F5 | 86cb17a55e09473f | 05:24:18 |
| + F6 | 26bc0d4268ee6a6c | 05:27:36 |

## 3. Batch 1: the continuation structure itself

### 3.1 Fringe spacing (P1, F2): drags

**Predicted:** period λL/d = 10.00 mm within 1%; central peak 4× single-slit.

| Quantity | Measured | Analytic |
|---|---|---|
| Central peak / single-slit peak | **4.000** | 4 |
| Phase period of the interference term ψ₁ψ₂* (F2) | **10.004 mm** | 10.000 |
| Maxima of I/E (F2) | ±10.001, ±20.004, ±30.014 mm | m · L tan(asin(mλ/d)) |
| Raw intensity maxima | ±9.788, ±19.518, ±29.016 mm | 10, 20, 30 |

The period λL/d belongs to the interference term, and the term holds it to 0.04% (the residual is the exact tan(asin) geometry). The **bright fringes you would mark on a screen** are not at mλL/d. The diffraction envelope tilts each fringe and pulls its peak inward by 2.1%, 2.4% and 3.3%. A first-order estimate (computed after seeing the data) gives 9.78, 19.49 and 28.87 mm, adequate at m = 1 and drifting by m = 3. The original fit (9.49 mm) was worse still, because it also counted the satellites of §3.2 as orders ±4.

**Split:** held: the interference term has period λL/d. Snapped: bright-fringe peaks sit at mλL/d.

### 3.2 The missing order (P2, F2): holds, with a correction to the picture

**Predicted:** with d/a = 4, the m = ±4 fringe is below 1% of the central peak, and 7 bright fringes sit inside the central envelope.

At the m = 4 position, the intensity is 6×10⁻⁹ of the centre: the order is missing. There are 7 fringes above 1% (relative heights 1, 0.81, 0.42, 0.10). But the order is not simply absent. It is cleaved into two **satellites** at ±37.2 mm (0.23%) and ±42.7 mm (0.17%), on either side of the envelope zero at 40.03 mm. A peak-counter with a 10⁻³ threshold finds 9 maxima inside the envelope.

### 3.3 Near field (P3): holds

**Predicted:** at L = 2 mm (two-slit Fresnel number 3.9), the overlap-region period is still 20 µm within 2%, and the m = ±4 window holds more than 5% of the central peak.

Measured overlap-region peak spacing: **19.69 µm** (−1.6%); phase-slope period 20.08 µm (+0.4%). The beams overlap only within ±26 µm, so there are 3 peaks. The m = ±4 window holds **17%**: in the near field the missing order is not missing. The fringe period survives the near field because the quadratic phases cancel in the path difference. The envelope does not survive.

### 3.4 One token at a time (P4): holds

**Predicted:** gain of "interference" over "no interference" ≈ 0.307 nats per hit (±10%); median hits to reach 10 nats between 25 and 45; fitted visibility V̂ has 5th percentile above 0.85 at N = 100, and median |V̂ − 1| < 0.01 at N = 10⁴.

| Quantity (400 trials) | Measured |
|---|---|
| Mean log-likelihood gain per hit | **0.30704 nats** (theory 0.30685) |
| Hits to reach 10 nats: median (10th–90th pct) | **31** (23–46) |
| Gain after 20 hits: median; share of trials above 3 nats | 6.4 nats; 91.5% |
| V̂ at N = 20: 5th percentile | 0.805 |
| V̂ at N = 100: 5th percentile / median | **0.902** / 1.000 |
| V̂ at N = 10⁴: median / 95th pct deviation from 1 | **8×10⁻⁸** / 0.0038 |

Hit buildup from one trial (±45 mm, 72 bins), against both books' candidates:

```
N = 10        |                          ++++    +@+ +     +                           |
N = 100       |         ... -.   -=-=-  -.@+%=  -@@%.*  .=%==+  .-=.=    .             |
N = 1000      |            ...   :--::  :-#**-  -*%#+:  :=%@=:  .:==-   . .            |
N = 10000     |           ...   .:-=-:  :+##+- .-*@@*-  -*##+:  :-=-:.  ....           |
Πt, fringes   |           ...   .:-=-:  :+##*-  -*@@*-  -*##+:  :-=-:.   ...           |
rival, no int |          .....::---==++**###%%%@@@@@@@@%%%%##**++==---::.....          |
```

**Reading.** The verification rate is 1 − ln 2 nats per token because each hit samples a uniformly distributed fringe phase. This is the speed at which Hₜ can confirm a Πₜ claim about interference. By 20 hits, the pattern you could draw is still ambiguous to the eye, yet the likelihood ratio already sits around e⁶. Visibility converges faster than 1/√N because V = 1 sits on a boundary: the dark fringes are where Πₜ says *never*, and a single hit there would be decisive against it.

### 3.5 Which-path markers (P5): holds; one clause badly framed

**Predicted:** V = γ = |⟨m₁|m₂⟩| within 0.01; V² + D² = 1 for pure markers; depolarising the marker afterwards (p = 0.4) leaves V unchanged and lowers D, so V² + D² < 1.

| γ | V | D | V² + D² | V after depolarising | D after | V² + D² after |
|---|---|---|---|---|---|---|
| 0 | 0.000 | 1.000 | 1.000 | 0.000 | 0.600 | 0.360 |
| 0.25 | 0.250 | 0.968 | 1.000 | 0.250 | 0.581 | 0.400 |
| 0.5 | 0.500 | 0.866 | 1.000 | 0.500 | 0.520 | 0.520 |
| 0.75 | 0.750 | 0.661 | 1.000 | 0.750 | 0.397 | 0.720 |
| 1 | 1.000 | 0.000 | 1.000 | 1.000 | 0.000 | **1.000** |

Englert's duality is saturated by pure markers. Noise on the marker after the fact cannot touch the screen (no signalling), but it does degrade the record. At γ = 1 there is no record to degrade, so V² + D² stays at 1. The clause "V² + D² < 1" was framed without that edge and is recorded as missed there.

### 3.6 The eraser (P6): holds

With orthogonal markers, the raw screen has V = 0. Sorting hits by a ± readout of the marker gives two subsets with V = 1.000 each, phase-shifted by π (3.1416 rad), with centres bright (+) and dark (−). The subsets sum to a flat pattern (V = 2×10⁻¹⁶). This is v7 §7.2 on a screen: the eraser recovers *conditional* correlations for a stated instrument. No fringe ever appears on the pooled screen, and the past is not rewritten.

### 3.7 Source coherence (P7, F3): drags

**Predicted:** for a uniform incoherent source of width S at R = 0.5 m, signed visibility = sinc(S·d/(λR)) within 0.02; first zero at S = 5 mm; at S = 7.5 mm, V ≈ −0.21 and the screen centre goes dark.

| S (mm) | sinc | Centre, r(0) − 1 | Envelope-weighted transform | Field-wide max−min (signed) |
|---|---|---|---|---|
| 1 | 0.935 | 0.936 | 0.935 | 0.936 |
| 3 | 0.505 | 0.507 | 0.507 | 0.507 |
| 4 | 0.234 | 0.240 | 0.239 | 0.241 |
| 5 | 0.000 | **0.010** | 0.010 | **0.034** |
| 6 | −0.156 | −0.141 | −0.142 | −0.142 |
| 7.5 | −0.212 | **−0.198** | −0.198 | −0.198 |
| 10 | 0.000 | −0.010 | −0.009 | **−0.030** |

Contrast reversal is real: at S = 7.5 mm the centre sits at 0.80 of the mean (dark). Read at the centre, the sinc holds within 0.016 everywhere (F3). Read as max−min across ±7.5 mm, it misses by 0.034 at the first zero. The mechanism, confirmed to within 0.0003 (F3): each source point's single-slit envelope is displaced by L·s/R, so the screen sees a *tapered* source. That tapering shifts the zeros and shallows the negative lobe, and its effect varies across the screen.

**Why this belongs in a PFQM reading.** This is lost visibility with **no which-path record anywhere**: no carrier holds the source position. It is v7 §6.2's warning in optical form. Missing fringes do not certify a record; a readability test is still required.

## 4. Batch 2: records, screening and reopening

### 4.1 The identity (P8): holds

On the Choi state with any pure which-path environment:

**δ(F) = I(Q : S | F) = [1 − χ(F)] + [1 − χ(F̄)]**

where χ(F) is the Holevo information of fragment F about the path. Tested on 50 random entangled environments and 50 controlled-rotation environments (N = 4, all 14 proper fragments): worst error **2.9×10⁻¹⁵ bits**.

*Why.* Tracing S kills the Q coherence, so ρ_QF = ½ Σᵢ |i⟩⟨i| ⊗ ρ_F^i and S(QF) = 1 + ½ Σᵢ S(ρ_F^i); the same holds for SF. Purity gives S(QSF) = S(F̄) and S(ρ_F^i) = S(σ_F̄^i). The screening defect is the record F fails to hold plus the record its complement fails to hold. This is v7's Proposition 2 with the controlled-rotation assumption removed: for product branches, 1 − χ = g(c).

### 4.2 Screening bounds the fringes anyone can bring back (P9, F4, F5, F6)

**The eraser visibility is a fidelity.** An agent holding F who measures F and sorts hits gets Σₖ pₖVₖ = Σₖ |⟨e₁|Pₖ ⊗ 1|e₀⟩|. Uhlmann's theorem bounds this by max_U |⟨e₁|U_F|e₀⟩| = Fid(σ_F̄⁰, σ_F̄¹), and measuring in the eigenbasis of the optimal U attains it. Measured on the simulated screen:

| Check (P9) | Result |
|---|---|
| V_er(F) vs complement fidelity, 1,400 cases | max difference **4.3×10⁻⁴** (pixel quantisation) |
| Best of 500 random sorting bases vs the optimal basis, 40 cases | random never better by more than **4.6×10⁻⁵** |
| Corollary V_er(F) ≤ g⁻¹(δ(F)), 1,400 cases | holds everywhere (max excess −1.2×10⁻⁷) |

**The theorem.** Pure states with overlap c have χ = h((1+c)/2). Partial trace cannot raise χ, and Uhlmann supplies purifications whose overlap equals the fidelity. Therefore 1 − χ(F̄) ≥ g(V_er(F)), and the same argument applies to F. With identity (4.1):

**δ(F) ≥ g(V_er(F)) + g(V_er(F̄))**

Equality holds when each branch is a product across F | F̄; F4 confirms this to 1.8×10⁻¹⁵ bits. At ε = 0.05, g⁻¹(ε) = 0.262. **A fragment screens only if neither its holder nor its complement's holder can restore more than 26% visibility on the screen.** This is the precise form of v7's "both sides of the partition must hold a distinguishable record": an adequate record is one whose complement leaves the fringes unrecoverable.

**What snapped.** P9 registered a stronger form, with the F-side term written as g(√(1 − D_F²)) using trace distance. Since D ≤ √(1 − Fid²), it implies the theorem. It held on every random environment, with median slack 0.155 bits and minimum 0.0036. F5 then found general state pairs with χ − h((1+√(1−D²))/2) as large as **0.150 bits**. F6 built pure which-path environments that violate the D-form by **0.149 bits** (δ = 1.592, D_F = 0.407, V_er = 0.9997), while the fidelity form kept slack of at least 0.28 at every optimiser endpoint. Random environments never come near the violating region. *Random sampling was a confirmation sounding.*

P9's equality tolerance (10⁻⁹) also missed: product-state slack with screen-read V_er was 4.2×10⁻⁶ bits. g is steep near V = 1, so a 10⁻⁷ pixel error in visibility becomes 10⁻⁶ bits. With the fidelity in place of the screen readout, the slack is 1.8×10⁻¹⁵.

### 4.3 Verifying vs reopening on the screen (P10): holds

N = 10 controlled rotations, θ = 2π/3 (c = ½); the agent holds the first k records.

| k | δ (bits) | D_F (verifying) | V_er(F) (reopening) | I(S : F) |
|---|---|---|---|---|
| 0 | 1.000 | 0 | 0.00098 | 0 |
| 1 | 0.189 | 0.866 | 0.0020 | 0.811 |
| 2 | **0.046** | 0.968 | 0.0039 | 0.954 |
| 3 | 0.011 | 0.992 | 0.0078 | 0.989 |
| 5 | **0.0014** | 0.9995 | 0.031 | 0.9993 |
| 7 | 0.011 | 0.99997 | 0.125 | 0.99996 |
| 8 | **0.046** | 0.99999 | 0.250 | 0.99999 |
| 9 | 0.189 | 1.000 | 0.500 | 1.000 |
| 10 | 1.000 | 1.000 | **1.000** | 1.000 |

The bystander, holding nothing, sees V = 0.00098 = c¹⁰ regardless of what anyone else does. Verifying power D_F never falls as access grows, matching v7 §8.2. Reopening power V_er also rises monotonically, doubling with each record held, until the holder of everything restores full fringes. δ is U-shaped because it adds both sides. Its ε = 0.05 window is **|F| = 2–8**, exactly v7 Fig. 1, here recovered from screen readouts. At the screening optimum (k = 5), the holder knows the path to 0.9995 and can restore only 3% of the fringes.

### 4.4 The null result on the screen (P11, F1): holds, except the readout floor

One record qubit, θ = π/3 (c = √3/2), read in the pointer basis.

| Subset | Probability | Visibility | Slit-2 / slit-1 weight |
|---|---|---|---|
| Unread | 1 | 0.866 | 1 |
| **Null** (detector untouched) | **0.875** | **0.990** (theory 2c/(1+c²) = 0.990) | **0.75** |
| Click | 0.125 | 0.0013* | slit 2 only |
| Null + click pooled | 1 | 0.866 (pattern identical to unread, difference 0) | — |

Reading raises the visibility in the likely subset. The null result is informative even though nothing interacted in that branch: it tilts the branch weights to 1 : c² and removes the environment's mixing, the same mechanism as v7 §7.6. This puts the start of Question 10.7 on an actual screen. The pooled pattern is untouched, so there is no signalling.

\*The click subset reads 0.0013, missing P11's "< 0.001". F1(a) shows this is not fringes: the fringe-free reference ratio |ψ₂|²/E has exactly the same tilt, **0.0013137343** to ten digits, from the slits' 50 µm offset. F1(b) then predicted a Fourier readout would drop below 10⁻⁴; it read **3.4×10⁻⁴**, because the same tilt leaks into a finite-window Fourier bin. The null (0.9898) and E+M (1.0000) values held. The click subset's coherence is exactly zero in the state, so the miss is entirely in the instrument.

### 4.5 The reader's memory (P12): holds, except the same floor

E₁ records the path ideally and is copied into a memory M.

| Agent holds | Best eraser visibility |
|---|---|
| E₁ and M, coherently | **1.000** |
| E₁ only (M traced out) | 0.0013* (x-basis readout: exactly 0) |

*The same readout floor as §4.4: the optimal basis is undefined when nothing can be restored, and the z-basis default sorts hits into single-slit subsets.

This is v7 §7.7 as a fringe experiment. Whether the which-path reading is settled, and whether the fringes are gone for good, depends on who can act on the reader's memory. The record in E₁ is unchanged in both rows; only control of M differs.

### 4.6 Copies are not corroboration (P13): holds

An upstream which-path detector with a 10% label-swap fault is copied into 6 ideal copies; an ideal reference detector defines the target. Over 10⁵ particles:

| Quantity | Measured | Predicted |
|---|---|---|
| Pairwise agreement among the 6 copies | **1.000** | 1.000 |
| Accuracy of the copies against the reference | **0.8997** | 0.900 ± 0.005 |
| Independent detector (own ε = 0.1) agreeing with the copies | **0.8205** | 0.820 ± 0.005 |
| Screen visibility (state) / fringe amplitude in the hits | 0 / 0.0027 (sampling noise) | 0 |

Redundancy made the record accessible and durable, and it is still one observation: every copy inherits the fault. The independent detector is informative because it could disagree, and it does, 18% of the time (v7 §8.3–8.4). Note the last row: a *wrong* record erases the fringes exactly as well as a right one. Fringe loss tracks correlation, not accuracy.

## 5. Scorecard

| Line | Claim | Outcome |
|---|---|---|
| P1 | Period λL/d within 1%; centre 4× | **Drags.** Interference term 10.004 mm, centre 4.000; bright-fringe peaks 2–3% inward |
| P2 | m = ±4 < 1%; 7 bright fringes | **Holds.** 6×10⁻⁹ at the order; 7 fringes above 1%; order cleaved into 0.2% satellites |
| P3 | Near-field period within 2%; m = 4 window > 5% | **Holds.** −1.6% (peaks), +0.4% (phase); 17% |
| P4 | 0.307 nats/hit; 25–45 hits; V̂ convergence | **Holds.** 0.30704; 31; 0.902 and 8×10⁻⁸ |
| P5 | V = γ; V² + D² = 1; depolarising | **Holds;** "< 1" clause badly framed at γ = 1 |
| P6 | Eraser fringes and anti-fringes, flat sum | **Holds** |
| P7 | sinc within 0.02; reversal at 7.5 mm | **Drags.** Centre within 0.016; field-wide 0.034 at zeros; reversal confirmed |
| P8 | δ = (1 − χ_F) + (1 − χ_F̄) | **Holds** (3×10⁻¹⁵) |
| P9 | V_er = complement fidelity; D-form bound; corollary | **Drags.** Fidelity and corollary hold; equality tolerance missed (4×10⁻⁶); D-form later pruned (F6) |
| P10 | Verifying/reopening monotone; window [2, 8] | **Holds** |
| P11 | Null-result visibilities | **Holds** except click < 0.001 (0.0013, readout floor) |
| P12 | Memory decides reopening | **Holds** except E-only < 0.001 (same floor) |
| P13 | Copies agree, still wrong; independent check | **Holds** |
| F1 | (a) floor = reference tilt; (b) Fourier < 10⁻⁴ | (a) **holds** to 10 digits; (b) **snaps** (3.4×10⁻⁴, bin leakage) |
| F2 | Interference-term period within 0.1% | **Holds** (0.04%) |
| F3 | Centre within 0.02; taper explains residual | **Holds** (0.016; 0.0003) |
| F4 | Fidelity-form equality ≤ 10⁻¹² | **Holds** (1.8×10⁻¹⁵) |
| F5 | D-form holds for all state pairs | **Snaps** (0.150 bits) |
| F6 | D-form fails in real environments; fidelity form survives | **Holds** (−0.149; ≥ +0.28) |

## Sounding report: the double slit

**Lines dropped**
1. point: fringe period = λL/d · prediction: within 1% · measurement: exact-path propagation, peak fit · result: **drags**
2. point: missing order and fringe count · prediction: < 1%, 7 fringes · measurement: intensity at order and maxima count · result: **holds**
3. point: near-field period · prediction: within 2%; envelope fails · measurement: L = 2 mm propagation · result: **holds**
4. point: token-by-token verification · prediction: 0.307 nats/hit; 25–45 hits · measurement: 400 × 10⁴ sampled hits · result: **holds**
5. point: Englert duality and marker noise · prediction: V = γ, V² + D² = 1, depolarising lowers D only · measurement: joint state to screen · result: **holds** (one clause badly framed)
6. point: eraser · prediction: ±1 visibilities, π shift, flat sum · measurement: sorted subsets · result: **holds**
7. point: van Cittert–Zernike · prediction: sinc within 0.02 · measurement: 801 incoherent source points · result: **drags**
8. point: δ identity · prediction: exact · measurement: 1,400 fragment entropies · result: **holds**
9. point: screening–visibility bound · prediction: fidelity, D-form bound, corollary · measurement: screen eraser readout and search · result: **drags**
10. point: verifying vs reopening · prediction: monotone, window [2, 8] · measurement: N = 10 screen readouts · result: **holds**
11. point: null result · prediction: 0.875 / 0.990 / 0 / pooled unchanged · measurement: pointer readout subsets · result: **holds** except readout floor
12. point: reader memory · prediction: 1 vs 0 · measurement: eraser with and without M · result: **holds** except readout floor
13. point: copies vs corroboration · prediction: 1.000 / 0.900 / 0.820 · measurement: 10⁵ particles · result: **holds**
14. F1–F6 as in the scorecard

**Promoted to shore**
- The fringe pattern is a Πₜ statement with no single-token carrier; hits verify it at 1 − ln 2 nats each (P4).
- δ(F) = [1 − χ(F)] + [1 − χ(F̄)] for every pure which-path environment (P8, derivation in §4.1).
- V_er(F) = Fid(σ_F̄⁰, σ_F̄¹): the fringes a fragment-holder can restore equal the fidelity of what they don't hold (P9, Uhlmann).
- δ(F) ≥ g(V_er(F)) + g(V_er(F̄)), with equality for product branches (proof §4.2; F4, F6).
- Verifying and reopening both grow with access; δ's U-shape is their sum across the partition (P10).
- On the screen, a likely null result sharpens fringes, and the pooled pattern is unchanged (P11).
- The reader's memory decides whether fringes can return (P12); fringe loss tracks correlation, not accuracy (P13).

**Stumps** (pruned; do not regrow)
- *Bright fringes sit at mλL/d.* Snapped: the envelope pulls them 2–3% inward (P1). Cascade: any peak-position estimate of λ or d inherits the bias.
- *The trace-distance form δ(F) ≥ g(√(1 − D_F²)) + g(V_er(F)).* Snapped: violated by 0.149 bits (F6). Cascade: none in the theorem, which never used it. Its clean showing on random instances is not evidence.
- *Max−min of I/E reads zero when there are no fringes.* Snapped: floor 0.0013 from the slit offset (P11, P12, F1).
- *A finite-window Fourier bin removes that floor.* Snapped: 3.4×10⁻⁴ (F1b).

**Splits**
- P1: held: the interference term has period λL/d. Snapped: bright-fringe peaks sit there.
- P7: held: sinc at the screen centre, and contrast reversal. Snapped: sinc across the field near its zeros. The envelope taper explains the difference to 3×10⁻⁴.
- P9: held: fidelity identity, corollary, the fidelity-form bound. Snapped: D-form generality, and 10⁻⁹ equality through a pixel readout.
- P2: held: the order is missing. Refined: it is cleaved into two 0.2% satellites.

**Redrawn map**
- *Shore:* all of "Promoted" above; Englert saturation and the eraser on the screen; near-field period survival; vCZ at the centre with envelope taper.
- *Shallows:* whether δ ≥ g(V_er(F)) + g(V_er(F̄)) survives mixed initial environments (purify with R; v7 10.10); whether the null-result sharpening extends to an Elitzur–Vaidman geometry (10.7).
- *Deeps:* a time-dependent version: which-path records formed mid-flight, with reopening costed in circuit depth (10.2).
- *Snags:* every readout in this note assumed equal slit envelopes; the 0.0013 floor shows that assumption has a measurable price.

**Next throws**
1. With a mixed environment purified by R, which form survives: δ(F) ≥ g(V_er(F)) + g(V_er(F̄R)), or the R-free version? Register both before computing.
2. Put an Elitzur–Vaidman detector on slit 2. Does the null subset's visibility follow 2c/(1+c²) as coupling goes to full absorption, and where does the screening defect locate the "interaction-free" record?
3. Replace max−min with a calibrated estimator (fit against ψ₁ψ₂*, both envelopes measured). Does the 0.0013 floor vanish while the P11 and P12 values stay put?

**Throwing bias observed:** treating the screen as an ideal instrument. Every snap was in the readout (envelope pull, reference tilt, pixel steepness of g, Fourier leakage), and none in the physics or the PFQM claims. Second bias: random instances were taken as evidence of generality. Following v7 §5, a verification claim should name the calibration linking token to outcome; these predictions did not.
