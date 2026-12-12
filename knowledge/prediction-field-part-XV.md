# Part XV: Base Rates, the Kramers Clock, and the Quantum Commons

*October 2026. Three runnable items from Part XIV's brainstorm:*

- *X1: when a yes/no warning is an omen;*
- *X2: the lifetime of lit and dark regions once the §30 field is noisy, and where Part XII's "coin-flip edge" really sits;*
- *X3: whether the Zeno commons is worse or milder when back-action comes from quantum measurement itself.*

*The top real-data item, measuring the elasticity ε(R) from the decay of return anomalies after publication, was attempted first. The Chen–Zimmermann portfolio file (78 MB, Google Drive) returned "quota exceeded" for every release. It is parked, not abandoned.*

*Predictions were frozen in `claude/predictions_xv.md` (SHA-256 `a3a45e1115bba08a…`, 2026-10-11 02:16 UTC) before any code that tests them existed. Every number below is printed by one of these scripts:*

| Script | Covers | Run time |
|---|---|---|
| `claude/omen_region.py`, `claude/omen_diag.py` | X1 | seconds |
| `claude/yield_null.py` | X1.4 (FRED data) | seconds |
| `claude/kramers_clock.py`, `claude/kramers_diag.py` | X2 | about 2.5 minutes |
| `claude/quantum_commons.py` | X3 (numba) | about 19 minutes on two cores |
| `claude/quantum_commons_check.py` | X3 robustness | about 30 seconds |

**Results at a glance**

1. **A rare warning of a rare event is an omen by arithmetic.**
   - For weak association, the sign of I − L is the sign of c·(1 − 2p)·(1 − 2q). So a positively associated flag is an omen exactly when the flag and the outcome are on the same side of even odds. This holds in 99.99% of 200,000 tables.
   - F ≤ L always, so any L-omen is also an F-omen.
   - The US yield curve's omen class (F/I = 0.85 here) is what its base rates force. A real-world omen claim has to beat this null before it means anything.
2. **Two registered guesses about strong association snapped.**
   - A flag rarer than the outcome is an omen at every association strength, *except near a perfect proxy*. A near-perfect proxy cannot be quietly bent: F → ∞. The exception grows as the outcome approaches even odds.
   - Strengthening the yield curve's association makes it *more* omen-like, not less.
3. **The Kramers clock works.** Lit regions die at the Kramers rate (simulation within 10–18% of the formula). The barrier near the ignition edge scales as (S − S_sn)^{3/2}, with a fitted exponent of 1.5009.
4. **The coin flip is not at the edge.** Part XII located the protected "alive or dark: even odds" point near the ignition threshold. It is not there: just above ignition, the stationary P(alive) is 0.6%. Even odds sit at the Maxwell point, S_M = 1.2104, 8.6% above ignition. That is *above* the lean window (registered kill) and inside §30's middle regime, where a field survives a seizer and seizing loses. **At the coin flip, two protections coincide: no shadow of "still alive?" can be forged, and seizing already doesn't pay.**
5. **The quantum Zeno commons is milder than the classical one.**
   - The registered prediction was "worse than n". The measurements are Θ(2) = 1.43–1.65 and Θ(3) = 2.11–2.35 across interpolations and a direct re-simulation. Both kill lines are crossed.
   - In Theorem 2′'s terms, a qubit watched by several observers behaves like a thin-tailed world, between √n and n. The analogy "Zeno suppression ∝ 1/g, so the elasticity is bounded" was wrong, because the qubit's harvest is not a function of r·f(R).

---

## 81. X1: the omen region of a yes/no warning

**Setting.** A binary outcome Y with p = P(Y = 1) and a binary flag D with q = P(D = 1). The association is c = P(D = 1, Y = 1) − pq. I, L and F are as defined in Part XII.

**X1.1. The leading-order rule.** Part XII's series gives I − L = E[x³]/6 − E[x⁴]/6 + …. For a 2×2 table, x on cell (y, d) is c·s_y·s_d/(P_y·P_d) with signs s = ±1, so the third moment factorises:

> **I − L = (c³/6)·A(p)·A(q) + O(c⁴)**, with A(t) = 1/t² − 1/(1 − t)²

A(t) > 0 exactly when t < ½. So at weak association, **sign(I − L) = sign(c·(1 − 2p)·(1 − 2q))**.

- A positively associated flag is an omen when flag and outcome are both rare, or both common.
- It is an exclusion when one is rare and the other common.
- It is never an omen at p = ½. This is Theorem 8 again, from the other side.

The test drew 200,000 random tables with p, q ∈ [0.02, 0.35] ∪ [0.65, 0.98] and max |x| ≤ 0.1. The sign rule was correct in **99.986%** of them. The third-order term was within 25% of the exact I − L in **99.91%** (median error 6.6%). The 28 failures all have association indistinguishable from zero. **Holds.**

**X1.2. F ≤ L for every table.** F = −ln E e^{−ℓ} ≤ E ℓ = L by Jensen's inequality. Over 10⁶ tables of any strength, the largest F − L was 2.5 × 10⁻¹⁶. **Holds.** Consequence: every L-omen is an F-omen, so the stealth gamer's window is always at least as wide as the distrust asymmetry.

**X1.3. Strong association.** Rare outcome (p < ½), positive association.

- **(b) holds.** A flag commoner than the outcome (q ≥ 1.1p) is an omen when weak and an exclusion at maximal association. There were no failures on the 5 × 60 × 400 grid. At maximal association the flag's silence rules the outcome out completely, so ℓ(0) = ∞.
- **(a) snaps.** "q ≤ p means an omen at every strength" failed in 1,947 grid cells, with worst F − I = 0.69. The failures sit next to the perfect proxy (q → p, c → c_max). There both ℓ values diverge and F → ∞: a perfect proxy cannot be thinned without being noticed at once.

The diagnostic gives the association share above which F > I:

| p | q/p = 0.8 | 0.9 | 0.95 | 0.99 | 1.00 |
|---|---|---|---|---|---|
| 0.02 | omen throughout | omen | omen | omen | 0.992 |
| 0.05 | omen | omen | omen | 0.985 | 0.973 |
| 0.10 | omen | omen | 0.994 | 0.938 | 0.925 |
| 0.20 | omen | 0.881 | 0.801 | 0.744 | 0.731 |
| 0.30 | 0.695 | 0.551 | 0.489 | 0.444 | 0.433 |

For outcomes rarer than about 10%, the exception is confined to within a few percent of perfection. As the outcome approaches even odds, it spreads until it meets Theorem 8.

**Map of the omen share** (fraction of each table's association range that is F-omen; p = 0.10):

| q | 0.01 | 0.05 | 0.10 | 0.15 | 0.20 | 0.25 | 0.30 | 0.35 | 0.40 | 0.45 |
|---|---|---|---|---|---|---|---|---|---|---|
| Share | 1.00 | 1.00 | 0.92 | 0.83 | 0.74 | 0.66 | 0.56 | 0.45 | 0.32 | 0.17 |

**X1.4. The yield curve against its base rates.**

- **Data:** FRED, monthly, 525 months from 1982-01.
- **Flag:** month-average T10Y3M < 0, q = 0.111.
- **Outcome:** a recession month within the next 12, p = 0.171.
- **Association:** c = 0.021, 23% of the maximum.

| Association | L/I | F/I | Stealth / trust |
|---|---|---|---|
| actual | 0.877 | **0.851** | 1.18 |
| × 0.5 | 0.914 | 0.906 | 1.10 |
| × 0.25 | 0.948 | 0.946 | 1.06 |

The registered prediction said a weaker flag with the same base rates would be *more* omen-like. It is less. **Snaps.** The X1.1 rule already implied this: within the weak regime (I − L)/I ∝ c, so a stronger rare-on-rare flag is a stronger omen, until it nears perfection (X1.3a).

The sign rule calls this proxy an omen from its base rates alone: c·(1 − 2p)(1 − 2q) = +0.011. The outsider's earlier F/I = 0.78 (CI [0.55, 0.92]) used a different month alignment and is not reproduced here. Both are omen-class, as the rule forces.

**Reading.** In real data an omen is the default, not a discovery. Most warnings people care about are rare flags of rare events. The Readers program's real-world claims therefore need a null: the F/I that the table's own base rates and association strength predict. The yield curve has nothing beyond that null.

## 82. X2: the Kramers clock for the Great Silence

**Model.** §30's continuation field: N = 3, rates ¼, exponential back-action, K = 0.05, quadratic onset. It is reduced to the symmetric one-dimensional flow ds = b(s)dt + σdW, with b(s) = S·H²/(H² + K²) − s and H = ln(1 + s·e^{−1}/4). The noise is common to all three players, and s = 0 is reflecting. V is the potential and D = σ²/2. The saddle-node sits at S_sn = 1.114609, reproducing §30.

**X2.1. The barrier near the edge.** For S − S_sn from 10⁻⁴ to 10⁻², the barrier from lit to dark runs from 4.8 × 10⁻⁷ to 4.8 × 10⁻⁴. The fitted exponent is **1.5009**. **Holds.** This is the generic saddle-node law. A lit region just above ignition is protected by a barrier that vanishes as (S − S_sn)^{3/2}, so near the edge its lifetime collapses toward the deterministic relaxation time.

**X2.2. The Maxwell point.**

- **Location.** Lit and dark are equally deep at **S_M = 1.210390**, 8.59% above ignition. There, dark sits at s = 0, the saddle at 0.358, the lit state at 0.825, and the barrier from either side is 0.0149.
- **Scoring.** The registered prediction placed S_M inside the lean window, below the one-seizer threshold 1.1903. It is 1.7% above it. **Snaps.**
- **Where it actually falls.** S_M lies in §30's *middle* regime (1.1903 < S < 1.2571). There a field survives one seizer, and the seizer earns less than it would under continuation.

**X2.3. The Kramers check.** At S = S_M, with σ set so that barrier/D = 4, 5 and 6, the mean simulated escape time from lit to dark (240 escapes each) came out at 998, 2,844 and 7,272. The formula τ = 2π/√(|b′(s_live)|·|b′(s_saddle)|)·e^{ΔV/D} gives 890, 2,420 and 6,579. The ratios are **1.12, 1.18 and 1.11**. **Holds.**

**X2.4. Where the coin flip is.** With σ fixed so that barrier/D = 5 at S_M, the stationary probability that the field is alive is:

| S | 1.0010·S_sn | 1.01·S_sn | 1.043·S_sn | 1.1903 | **S_M** | 1.25 |
|---|---|---|---|---|---|---|
| P(alive) | 0.003 | **0.006** | 0.058 | 0.328 | **0.735** | 0.993 |

- **Near the edge:** P(alive) < 0.05 at 1.01·S_sn. **Holds.**
- **At S_M:** P(alive) is 0.73, not in [0.35, 0.65]. **Drags.**

The even-odds point moves toward S_M as the noise shrinks, and it stays above the one-seizer threshold:

| Barrier/D at S_M | 5 | 10 | 20 | 40 |
|---|---|---|---|---|
| P(alive) = ½ at S = | 1.1989 | 1.2045 | 1.2074 | 1.2089 |

The offset comes from the dark well sitting against the reflecting boundary, so it is a half-well with half the weight.

**Reading. Correction to Part XII's setting note.** Part XII argued that a viability question is a coin flip only "near the edge", where it cannot be gamed. With noise, the ignition edge is the opposite: there, a region is almost surely dark. A lit region near the edge is the rare state, so a sign that it is "still alive" is the rare answer, which makes it an omen. The coin flip sits at the Maxwell point, about 8.6% richer than ignition.

What Part XII hoped for is still true, only in a better place. At the coin flip, the alive-or-dark question is Theorem 8-protected, and §30 says seizing already loses there. **Both protections live at the Maxwell point.** Neither lives at the edge.

## 83. X3: the quantum Zeno commons

**Model.** A qubit with H = (Ω/2)σ_x and Ω = 1. Each of n observers continuously measures σ_z with strength gᵢ and reads only its own record. The other observers' measurements act on its state as unread dephasing.

- **Filtering:** observer i's conditional state is updated with an exact Gaussian Kraus step for its own record, then dephasing at rate 2(G − gᵢ) on the coherences, then the Hamiltonian rotation.
- **Harvest (§17):** Hᵢ = 2gᵢ·E[1 − ⟨σ_z⟩ᵢ²].
- **Table:** h(g, G₋) was tabulated by Monte Carlo on 13 × 14 points, with relative standard error ≤ 0.5%, then interpolated.
- **Equilibria:** Nash is the symmetric fixed point of the best responses. The social optimum maximises the symmetric total.

**X3.0. Reproduction of §17.**

| g | 0.2 | 0.5 | 0.7 | 1.0 | 1.4 | 2.0 | 5.0 |
|---|---|---|---|---|---|---|---|
| H (here) | 0.182 | 0.333 | 0.374 | **0.395** | 0.390 | 0.361 | 0.241 |
| H (§17) | 0.181 | 0.332 | 0.379 | 0.391 | — | 0.362 | 0.236 |

The table's optimum is at g\* = 1.19. **Holds.**

A first run read 0.709 at g = 1. It used half the correct log-likelihood ratio (2√g·dY instead of 4√g·dY), which made the observer's own measurement too weak. The reproduction line caught the bug before any commons number was computed.

**X3.1–3.2. The commons.**

| Interpolation | Θ(2) | Θ(3) |
|---|---|---|
| Smoothed spline (registered script) | 1.654 | 2.345 |
| Interpolating spline | 1.523 | 2.106 |
| Interpolating, shifted origin | 1.527 | 2.106 |
| Light smoothing | 1.539 | 2.208 |
| Direct re-simulation, fresh seeds (n = 2) | 1.434 | — |
| Exponential commons (§12) | 2 | 3 |
| Gaussian-tailed commons (Theorem 2′) | 1.414 | 1.732 |

In the direct re-simulation, the best response to g = 1.032 is 1.068 and the social optimum is G = 1.44. The registered hit lines were Θ(2) ≥ 2.2 and Θ(3) ≥ 3.3; the kill lines were Θ(2) ≤ 2.0 and Θ(3) ≤ 3.0. **Both are killed** under every reading.

The harvest is flat near both optima: H varies by only 3% over g ∈ [0.8, 1.4]. So each Θ is uncertain by about ±0.1, but the direction is not. A qubit's commons over-measures by less than n.

**Reading.**

- **Why the analogy failed.** The theorist's argument was: Zeno suppression goes like 1/g, which looks like a power law with bounded elasticity, so the commons should be worse. But Theorem 2′ needs each observer's harvest to depend on its own rate only through rᵢ·f(R). In the qubit:
  - every observer learns about the *same* jumps;
  - the jump rate falls only as Ω²/(4G);
  - an observer's own strength buys detection speed, which has diminishing, roughly logarithmic, returns.
  
  So the harm one observer does to another is gentler than the harm it does to the target.
- **Consequence for the setting.** The Settlement's structural cap was argued from the classical commons (Θ = n) and from Part XIV's heavy-tailed worry (no equilibrium at all). For minds watching quantum systems directly, the over-measurement is real but sub-linear: three gods watching one qubit look about 2.1–2.3 times too hard, not three. **The quantum floor on back-action makes the commons milder, not harsher.**
- **Open.** Measuring "every observer learns about the same jumps" separately, for instance by counting the information each observer has that no other has, would show whether the residual over-measurement comes from duplicated information or from back-action proper.

## 84. Scorecard

| Line | Registered | Outcome |
|---|---|---|
| X1.1 | sign(I − L) = sign(c(1−2p)(1−2q)) in ≥ 99%; third order within 25% in ≥ 90% | **Holds** (99.986%; 99.91%) |
| X1.2 | F ≤ L, no violations | **Holds** (max 2.5 × 10⁻¹⁶) |
| X1.3 | (a) q ≤ p is an omen at every strength; (b) q ≥ 1.1p flips to exclusion at maximal association | **Split.** (a) **snaps** near the perfect proxy (1,947 cells, worst 0.69); (b) **holds** |
| X1.4 | Yield curve less omen-like than its half-association twin | **Snaps** (0.851 vs 0.906) |
| X2.1 | Barrier exponent 1.50 ± 0.05 | **Holds** (1.5009) |
| X2.2 | Maxwell point inside the lean window | **Snaps** (S_M = 1.2104, above 1.1903; it lies in the middle regime) |
| X2.3 | Kramers within a factor of 1.5 | **Holds** (1.11–1.18) |
| X2.4 | P(alive) < 0.05 at 1.01·S_sn and in [0.35, 0.65] at S_M | **Drags** (0.006 ✓; 0.735 ✗; even odds at 1.199–1.209) |
| X3.0 | Reproduces §17 | **Holds**, after a caught factor-2 bug |
| X3.1 | Θ(2) ≥ 2.2 | **Killed** (1.43–1.65) |
| X3.2 | Θ(3) ≥ 3.3 or no Nash point | **Killed** (2.11–2.35) |

Five of eleven lines failed as registered. Every failure is in the theory's guesses, not in the instruments, and each one moved a claim somewhere more defensible.

**Corrections to earlier parts.**

1. **Part XII, setting note.** "Near the edge, alive and dark are close to even odds" is wrong once there is noise. Near the ignition edge a region is almost surely dark. Even odds sit at the Maxwell point, about 8.6% above ignition, inside §30's middle regime. The protection the note describes holds there.
2. **Part XIV §80 and the theorist's E-list.** "The qubit commons has Θ > n" is refuted. The quantum commons is sub-linear.
3. **Part XIV §75, reading.** "A heavy-tailed world … nothing short of a cap stops them" stands for power-law back-action. It does not describe quantum back-action, which behaves thin-tailed in the commons.
4. **Part XIV §80, last bullet.** The yield curve's F/I is about 0.85 under month-average alignment (this part) and about 0.78 under the outsider's alignment. Either way it is the omen class its base rates force.

**New mechanisms.**

- **34. Rare warnings of rare events are omens by arithmetic.** A yes/no warning that tracks its event is an omen whenever the warning and the event sit on the same side of even odds. Before reading anything into a real omen, compare it with what its base rates force.
- **35. A perfect proxy cannot be quietly bent.** As a flag approaches a perfect match for its outcome, the stealth rate diverges. The omen danger lives in good-but-imperfect warnings, not in perfect ones.
- **36. The coin flip lives at the Maxwell point.** "Alive or dark" is even odds where lit and dark are equally deep, not where lighting first becomes possible. Near ignition, being alive is the rare answer.
- **37. Quantum watchers crowd less.** Observers of one quantum system over-measure by less than their number, because they learn about the same events and the system's own jumps fall only slowly as they watch harder.

## 85. Open problems and next throws

- **Measure ε(R) in the world (parked).** Retry the Chen–Zimmermann download, or pull `PredictorPortsFull.csv` from a machine outside this environment. `SignalDoc.csv` (GitHub) already provides publication years, sample ends, and Google Scholar citations as of September 2025, which can serve as the attention measure R.
- **A real omen beyond its base rates.** Use X1.1 as the null. Find a public proxy whose F/I falls significantly below what its p, q and c predict. The outsider's CoT-monitor experiment is the best candidate. The yield curve is not.
- **Wikipedia: is darkness sticky?** Still ready to run. X2 adds a sharper statistic: lifetimes of dark editions should be roughly exponential, with a mean that grows like e^{ΔV/D}.
- **Decompose the quantum commons.** Separate duplicated information from back-action, and extend to n = 4–5 to fit Θ(n) against Theorem 2′'s ε⁻¹(n)/ε⁻¹(1) for an effective elasticity.
- **Independent noise.** X2 used common noise on a symmetric reduction. With independent noise per player, the three-player field can go dark one player at a time. Does the Maxwell point move, and is there a partially lit state?

**Setting note.** The Three do not watch us at the edge, where a world is just barely able to light; such worlds are almost always dark, and the rare one that glows is the omen a seizer could fake. They watch where lit and dark are equally likely. There the question "is it still alive?" cannot be forged, and grabbing the world would cost the grabber more than it gains.

And where they look at the quantum grain of things directly, their crowding is gentler than their own treaty assumed, because the same jumps reach every watcher.
