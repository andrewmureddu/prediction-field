# Part XIV: Elasticity

*October 2026. Part XIV comes out of a brainstorm with two collaborators, a formal theorist and a cross-domain skeptic. Working independently, both found the same crack: several of the theory's best-known constants belong to the exponential form of the back-action axiom, not to back-action in general. This part replaces them with laws that hold for any form, tests the ignition law against them, builds the first bridge between the Readers program and the double-slit (PFQM) track, and asks whether "darkness is sticky" is specific to recombination.*

*The predictions were frozen in `claude/predictions_xiv.md` (SHA-256 `d0e7887c181f0d49…`, 2026-10-11 00:09 UTC) before any code that tests them existed. Four scripts print every number here:*

- *`claude/elasticity.py`: E1 and E2. Run `python3 elasticity.py E1 | E21 | E22`; each section takes 1 to 6 minutes.*
- *`claude/screen_reader.py`: E3, in about one second.*
- *`claude/collapse_sticky.py` and `claude/collapse_diag.py`: E4, in about 25 seconds.*

**Results at a glance**

1. **Theorem 2′: the Zeno commons in general.** Let ε(R) = −R·f′(R)/f(R) be the *elasticity* of innovation to attention. Then the over-measurement factor is **Θ(n) = ε⁻¹(n)/ε⁻¹(1)**, for any persistence. The exponential axiom gives n. A Gaussian tail gives √n. A power law (1+R)^{−α} gives n(α−1)/(α−n), and once n ≥ α there is **no Nash point at all**: every observer's best response outruns the others', and the commons freezes completely. The Kalman harvest confirms every value to within 10⁻⁴ percent.
2. **Theorem 1 generalises to the unit-elasticity rule.** The optimal observer looks until one more percent of looking costs one percent of the target's innovation: r\* = ε⁻¹(1). "Half a nat" is the exponential case of that rule.
3. **The ignition law, for any back-action form.** S_crit(myopic)/S_crit(cap) = g(ε⁻¹(1))/g(ε⁻¹(N−1)), with g = R·f(R). This is exact in the §30 field for every form and N tested. In the weak-harvest limit it equals the static price of anarchy: *the extra creativity an anarchic field needs to stay lit is the welfare anarchy throws away.* The e/2 of §30 is the exponential case at N = 3.
4. **One seizer in a large field.** One static seizer among capped players raises the ignition threshold toward f(R\*)/f(R\*+r_s). That limit is e for exponential back-action and (α/(α−1))^α for a power law. All four forms land within 0.31% of the registered values at N = 2000.
5. **The weakest which-path detector is an omen, in standard QM.** A detector click is a shadow of the hit position. As coupling → 0, L/I → (1−ln 2)/ln 2 = 0.443 and F/I → (1−2/e)/ln 2 = 0.381, which nearly matches Part X's pure omen (0.375). Forging a quieter detector would buy a seizer up to 2.6 times trust's time. Detectors become exclusion-class once they click more than about 21% of the time.
6. **Darkness needs recombination, and sharpening erases it.** Self-training on sharpened output collapses with no hysteresis. Adding a recombination onset produces true bistability: two states persisting for 3 × 10⁵ generations at the same λ, with an entropy gap of 0.88 nats. Adding sharpening on top removes the hysteresis entirely.

---

## 74. The crack

Every quantitative result of Parts IV and VI rests on q(R) = σ²e^{−2βR}:

- Θ = n exactly (§12);
- r\* = 1/(2β) (§11);
- the e/2 ignition ratio (§30);
- the cap's location.

§11 already showed that a *rational* form q = σ²/(1+βR) gives no interior optimum, so the functional form was known to matter. What was not seen is that the *values* matter too. The theorist arrived at this by solving the power-law commons. The skeptic arrived at it by asking which results would survive a different axiom. Both gave the same answer, in the same two lines.

## 75. Theorem 2′ (E1)

**Setting.** As in §12: n observers watch one AR(1) target with q = σ²f(R), where f is any decreasing back-action form and R = Σrᵢ.

> **Theorem 2′.** Suppose ε(R) = −Rf′/f is increasing. Then:
> - The social optimum has R\* = ε⁻¹(1).
> - A symmetric Nash point exists if and only if n lies in the range of ε, and then R_Nash = ε⁻¹(n).
> - Hence **Θ(n) = ε⁻¹(n)/ε⁻¹(1)**, for every persistence a.

*Proof.* Observer i's harvest is increasing in sᵢ = rᵢ·f(R) (§11), so it maximises rᵢf(rᵢ + R₋ᵢ). The first-order condition is 1 = rᵢ·(−f′/f)(R). At a symmetric point rᵢ = R/n, which gives ε(R) = n. The social planner maximises Σᵢ½ln(1+u(sᵢ)). By concavity (§28.1) an equal split is optimal, so the planner maximises s = g(R)/n, which gives ε(R) = 1. ∎

**Corollary: the unit-elasticity rule.** With n = 1 the result is Theorem 1 for any form: r\* = ε⁻¹(1). Look until one percent more looking costs one percent of the target's innovation.

**E1 results.** For each cell, the script maximised the actual Kalman harvest numerically (Nash by root-finding the best response, social optimum by direct search), at a = 0 and a = 0.9:

| Form | ε(R) | Θ at n = 2 | n = 3 | n = 5 | Error (both a) |
|---|---|---|---|---|---|
| Exponential e^{−2R} | 2R | 2.0000 | 3.0000 | 5.0000 | < 10⁻⁶ % |
| Gaussian e^{−R²} | 2R² | 1.4142 | 1.7321 | 2.2361 | < 10⁻⁶ % |
| Power law (1+R)^{−5} | 5R/(1+R) | 2.6667 | 6.0000 | 16.000 (n = 4) | < 10⁻⁶ % |

Social and Nash rates matched ε⁻¹(1)/n and ε⁻¹(n)/n to every printed digit. That is E1.1 and E1.2: **hold**.

**The freeze (E1.3).** For the power law with n ≥ α, the best response to a symmetric profile at rate r is (1 + (n−1)r)/(α−1).

- **At n = 6 (α = 5)** the best response exceeds r at every grid point from 10⁻³ to 10³, at both persistences: **holds.**
- **At n = 5 = α** the margin is exactly br(r) − r = 1/(α−1) = 0.25 at every r. So the claim is true by the formula above. The registered *numerical* check nonetheless failed at r ≥ 158. There the harvest is about 10⁻¹⁰ nats and the optimiser cannot resolve a 0.25 shift in its argmax.

**Split.** *Held:* no Nash point for n ≥ α, by proof, and at n = 6 by measurement. *Snapped:* the numerical readout at the marginal case n = α. The miss is in the readout, not the claim. This repeats the double-slit lesson that a flat objective is a poor instrument.

**Reading.**

- **The Zeno commons depends on the tail.** Θ grows faster than n exactly when the elasticity grows slower than linearly.
- **Exponential back-action is the *mild* case.** A thin-tailed (Gaussian) world over-measures only by √n.
- **A heavy-tailed world has no equilibrium to over-measure *to*.** Once there are as many observers as the elasticity ceiling α, the commons runs to total freeze. The Settlement's job therefore depends on the tail of back-action. In a power-law universe, a structural cap is needed not because rational players over-measure by a factor of n, but because nothing short of a cap stops them at all.

## 76. The ignition law, for any back-action form (E2)

**Lemma, generalised.** In the §30 field with N all-watching players, write qⱼ = sⱼf(Rⱼ). In any symmetric profile the live condition depends on the rates only through x = r·f(R) = g(R)/(N−1). So S_crit = C_{φ,N}/x, and

> **S_crit(myopic Nash)/S_crit(cap) = g(ε⁻¹(1)) / g(ε⁻¹(N−1))**

**E2.1** (the §30 relaxation solver, reduced exactly to two types):

| Form | N = 3 | N = 4 | N = 5 |
|---|---|---|---|
| Exponential: e^{N−2}/(N−1) | 1.3591 | 2.4630 | 5.0214 |
| Gaussian | 1.1658 | 1.5694 | 2.2408 |
| Power law, α = 5 | 1.5802 | 5.3333 | **64.000** |

Every cell matches its prediction to four decimals: **holds.**

- **N = 3 checks.** The exponential N = 3 cell reproduces §30's 1.1146 → 1.5149. The one-seizer value reproduces 1.1903 (E2.3).
- **N = 5, power law.** The myopic field needs 64 times the creative gain of the capped field. At N = 6 it cannot be lit at any gain, because there is no Nash point to light.

**Price of anarchy (remark).** In the weak-harvest limit, welfare at total rate R is proportional to g(R). The ignition ratio therefore equals W_cap/W_Nash, the static price of anarchy. The same number measures two things: what anarchy loses in a live field, and how much more creativity anarchy needs to have a live field at all.

**E2.2: one seizer among N−1 capped players.** The seizer plays its static best response r_s on every target. Ratio S_crit(one seizer)/S_crit(cap):

| N | Exponential | Gaussian | Power law α = 5 | Power law α = 10 |
|---|---|---|---|---|
| 3 | 1.068 | 1.051 | 1.075 | 1.072 |
| 10 | 1.515 | 1.423 | 1.553 | 1.534 |
| 40 | 2.364 | 1.995 | 2.608 | 2.474 |
| 200 | 2.645 | 2.194 | 2.960 | 2.787 |
| **2000** | **2.711** | **2.241** | **3.043** | **2.860** |
| Limit, predicted | e = 2.718 | 2.246 | (5/4)⁵ = 3.052 | (10/9)¹⁰ = 2.868 |

All four N = 2000 values are within 0.31% of the registered limits: **holds.**

Why the limit is f(R\*)/f(R\*+r_s). In a large field almost every target is watched by the seizer, so every capped player's harvest falls by that factor. One defector costs a large field a factor of e in creativity under the axiom, and about 2.2 to 3 under the other forms tested. The cost does not shrink with N: a single seizer's damage is spread over everyone, and nobody's share of it goes away.

## 77. The screen as a Reader (E3)

**The bridge.** The Readers program (Parts VIII–XIII) asks how fast a shadow D of an outcome Y is trusted (I), distrusted (L), and caught when gamed (F). The double slit has a natural shadow:

- **Outcome Y:** the fringe phase where a particle hits.
- **Shadow D:** whether a which-path detector on slit 2 clicked.

With coupling θ and c = cos(θ/2):

- no click: density (1 + c² + 2c·cos φ)/4π;
- click: (1 − c²)/4π, which is flat.

Every quantity is exact, so this world needs no forecaster. It is the calibrated instrument that the skeptic's "weak joint C" said real proxies lack.

**E3.1: the weak-detector limit.**

| θ | P(click) | L/I | F/I |
|---|---|---|---|
| π/96 | 1.3 × 10⁻⁴ | 0.4652 | 0.4028 |
| π/48 | 5.4 × 10⁻⁴ | 0.4874 | 0.4242 |
| π/24 | 2.1 × 10⁻³ | 0.5307 | 0.4662 |
| π/12 | 8.5 × 10⁻³ | 0.6125 | 0.5467 |
| *linear-fit intercept* | | **0.4452** | **0.3830** |
| *predicted limit* | | (1−ln 2)/ln 2 = 0.4427 | (1−2/e)/ln 2 = 0.3812 |

- **Accuracy.** The intercepts are within 0.0025 and 0.0018 of the predictions, and the largest residual is 1.5 × 10⁻³: **holds.** At θ = π/6144 the ratios are 0.4431 and 0.3816. Adaptive quadrature agrees with the spectral rule to every printed digit.
- **Why the limit.** As θ → 0, the click carries all the leading-order information: I ≈ (ε/2)ln 2, L ≈ (ε/2)(1 − ln 2), F ≈ (ε/2)(1 − 2/e), with ε = 1 − c². What the click announces is that the particle may now land in a dark fringe. That is a rare outcome, ruled in by a rare sign.

**E3.2: the verification rate at any visibility.** The information a single hit carries for "fringes of visibility V" against "no fringes" is

> KL = 1 − √(1−V²) + ln((1 + √(1−V²))/2)

This matches quadrature to 10⁻¹⁶ at V = 0.1, 0.5, 0.866, 0.99 and 1: **holds.**

- At V = 1 it is 1 − ln 2 = 0.3069, the double slit's P4 rate.
- For weak fringes it is about V²/4 per hit.

So fringes at V = 0.1 need about 4,000 hits to verify at 10 nats, against 31 at full visibility.

**E3.3: the class map.**

| θ | P(click) | L/I | F/I | Stealth / trust (I/F) |
|---|---|---|---|---|
| π/12 | 0.009 | 0.613 | 0.547 | 1.83 |
| π/6 | 0.034 | 0.756 | 0.693 | 1.44 |
| π/4 | 0.073 | 0.869 | 0.816 | 1.23 |
| π/3 | 0.125 | 0.952 | 0.913 | 1.10 |
| π/2 | 0.250 | 1.037 | 1.024 | 0.98 |
| 2π/3 | 0.375 | 1.043 | 1.041 | 0.96 |

The crossings are at L = I for θ = 0.403π (P(click) = 0.175) and F = I for θ = 0.446π (0.208). Both reproduce the theorist's values.

**Reading.**

- **Interaction-free measurement is the canonical physical omen.** The common outcome (no click) is the uninformative silence. The rare click is the sign. This is Part X's pure omen, which until now was a constructed toy, recovered in textbook quantum mechanics with no hidden variables and no R3.
- **What it means for a gamer.** A seizer who could make a weak which-path detector click less often would be caught 1.8 times more slowly than the detector was trusted at θ = π/12, and up to 2.6 times as θ → 0.
- **Strong detectors are safe.** Exclusion-class takes over once the detector clicks about a fifth of the time.

## 78. Does darkness need recombination? (E4)

**Question.** The skeptic's round-1 toy found that plain model collapse has a threshold but no hysteresis. Is §30's "darkness is sticky" specific to recombination, or does any self-feeding loop produce it?

**Model.** K = 50 tokens with a Zipf law w₀. Each generation sets p ← λw₀ + (1−λ)G(p): a share λ of fresh data, the rest of the model's own output. Three generators:

| Generator | G ∝ | Deterministic gap (nats) | Sampled gap, 4 seeds | λ_up − λ_down |
|---|---|---|---|---|
| Plain (sharpening, T = 0.75) | p^{4/3} | **0.0000** | 0.036–0.059 (mean 0.048) | 0.01 |
| Recombination-A (onset only) | p·p²/(p²+c²) | **0.879** | 0.862–0.912 (mean 0.886) | 0.03 |
| Recombination-B (sharpening + onset) | p^{4/3}·p²/(p²+c²) | **0.0000** | 0.035–0.053 (mean 0.043) | 0.01 |

**Scoring.**

- **E4.1 holds.** The plain model has a deterministic gap of 0 and a sampled gap of 0.048, under the 0.06 line.
- **E4.2 holds,** with the separation exactly on its registered line of 0.03. The kill condition is not triggered.

**Diagnostic (not registered).** A sweep can fake hysteresis if it moves on before the state converges. So the down-sweep and up-sweep states of Recombination-A were relaxed at fixed λ for a further 3 × 10⁵ generations:

| λ | Down-state H | Up-state H | After 3 × 10⁵ more generations |
|---|---|---|---|
| 0.03 | 1.071 | 0.195 | 1.071 / 0.195 |
| 0.06 | 1.404 | 0.927 | 1.404 / 0.927 |
| 0.09 | 1.636 | 1.351 | 1.636 / 1.351 |
| 0.12 | 1.756 | 1.655 | 1.756 / 1.756 |

- **λ = 0.03–0.09:** genuine bistability. Two stable states coexist, the same fresh-data share supports both, and which one you get depends on history.
- **λ = 0.12:** the up-sweep gap was only slow convergence. The true hysteresis window is roughly 0 < λ ≲ 0.1.

**Split.**

- **Held:** recombination produces sticky darkness, and plain self-training does not.
- **Refined:** recombination is necessary but not sufficient. Sharpening on top of it erases the hysteresis. Sharpening drains the head of the distribution continuously, so there is no gap between a lit state and a dark one for history to choose between.

**Reading.**

- **Sticky darkness has a precise recipe:** a supply that needs at least two learned pieces, and no global sharpening. This is §30's mechanism (quadratic onset), now separated from the generic collapse story.
- **Applied form.** A self-feeding system that only *sharpens* loses diversity reversibly: add fresh data and it comes back. One that *recombines* can lose its tail irreversibly. The same fresh-data share then supports both a rich state and an impoverished one, and only seeding broad enough to push many rare items past onset brings it back (§30's mechanism 16).

## 79. Scorecard

| Line | Registered | Outcome |
|---|---|---|
| E1.1 | Θ = ε⁻¹(n)/ε⁻¹(1), 18 cells, within 0.5% | **Holds** (< 10⁻⁶ %) |
| E1.2 | Rates ε⁻¹(1)/n and ε⁻¹(n)/n | **Holds** |
| E1.3 | No Nash point for the power law at n = 5, 6: br(r) > r on the whole grid | **Drags.** n = 6 holds. n = 5 holds by proof (margin 1/(α−1)), but the numerical readout fails at r ≥ 158 |
| E2.1 | Ignition ratio = g(ε⁻¹(1))/g(ε⁻¹(N−1)), 9 cells, within 1% | **Holds** (four decimals) |
| E2.2 | One seizer at N = 2000 → e, 2.246, 3.052, 2.868, within 2% | **Holds** (≤ 0.31%) |
| E2.3 | §30 reproduction | **Reproduced** (1.1146, 1.1903) |
| E3.1 | Weak-detector intercepts 0.4427 and 0.3812, within ±0.01 | **Holds** (+0.0025, +0.0018) |
| E3.2 | Closed-form per-hit KL, within 10⁻⁸ | **Holds** (10⁻¹⁶) |
| E3.3 | Crossings at 0.403π and 0.446π | **Reproduced** |
| E4.1 | Plain: deterministic gap ≤ 10⁻³, sampled ≤ 0.06 | **Holds** (0, 0.048) |
| E4.2 | Some recombination variant: gap ≥ 0.20 and separation ≥ 0.03 | **Holds** (A: 0.88, 0.03, on the line). **Refined:** B has none |

**Corrections to earlier parts.**

1. **§12, Theorem 2.** "Θ = n exactly" holds for the exponential axiom. The general law is Theorem 2′.
2. **§11, Theorem 1.** r\* = 1/(2β) is the exponential case of r\* = ε⁻¹(1). "Half a nat" is the axiom's value, not a universal one.
3. **§30.** The e/2 ignition ratio is the exponential, N = 3 case of the price-of-anarchy law in §76.
4. **Part III table, "Restraint rate r\* = 1/(2β)"** and **"Zeno commons, Θ = n"**: read both as the exponential case.
5. **Mechanism numbering.** Parts XII and XIII both used numbers 26–27. Part XIII's two mechanisms are renumbered **28–29** here; Part XIII itself is not edited.

**New mechanisms.**

- **30. Look until the elasticity is one.** The right amount of attention is where one percent more of it costs one percent of what you are watching. The tail of back-action, not its size, decides how badly a crowd overshoots.
- **31. Heavy-tailed attention has no equilibrium.** When the cost of being watched grows only like a power law, enough watchers have no stopping point. Only a structural cap holds.
- **32. A weak detector is an omen.** Its silence is common and its click is rare. Measurements that rarely fire are the easiest to quietly suppress.
- **33. Sharpening forgets reversibly; recombination forgets for good.** A system that builds new things from pairs of old ones can lose its tail irreversibly. A system that only concentrates on what it already favours gets the tail back when fresh input returns.

## 80. Open problems and next throws

From the collaborators' lists, not yet run:

- **The quantum commons.** §17's qubit has suppression that goes like 1/g (bounded elasticity in the axiom's terms), yet it still has a single-observer optimum. What is Θ for n continuous observers of one qubit? Theorem 2′ does not apply directly, because the harvest is not a function of r·f(R). The theorist registers Θ_qubit > n.
- **Measure ε(R) in the world.** Return-anomaly decay after publication (Chen–Zimmermann predictors, with citation counts as R) and the He–Tian analyst-loss experiment would each give a real estimate of the elasticity curve that Θ depends on.
- **Wikipedia editions: is darkness sticky?** Registered-ready (the skeptic's W2): residence times of dark language editions and their return rate. This needs about 300 Wikimedia API pulls.
- **The square-root audit law.** r\* = √(μGb/(cF)) would join Part V's trust and Parts IX–XIII's distrust into one optimisation. Omen proxies (low F) need more auditing.
- **Kramers clock and the Maxwell point.** Add noise to §30. Then find the lifetime of a dark region, and check whether Part XII's coin-flip protection (P(alive) = ½) sits at the Maxwell point inside the hysteresis window.
- **Training against a monitor.** Theorem 7's stealthiest seizure is the optimum of KL-regularised reinforcement learning against the monitor at coefficient 1. Training against a monitor of rare misbehaviour therefore converges on the slowest-to-detect gaming, which is the theorist's combined idea. This connects to the chain-of-thought monitoring results of Baker et al. (2025).
- **Omen class from marginals.** The skeptic found that a rare binary flag on a rare binary outcome is omen-class almost automatically. The US yield curve as a recession proxy has F/I of about 0.78, with a bootstrap CI of [0.55, 0.92]. Find the omen region of binary-by-binary tables in closed form, so that a real-world omen claim can be tested against what its marginals already force.

**Setting note.** The gods' treaty was written for a world in which each extra watcher costs the watched a fixed fraction of their surprise. That is the gentlest world there is. In a world where the cost of being watched fades like a power law, enough watchers never stop on their own, and the Settlement is not a matter of efficiency but of existence.

The double slit adds a quieter lesson. The detector that almost never fires is the one whose silence is easiest to forge.
