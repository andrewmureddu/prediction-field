# Part XVIII: Looking Is Pricing

*Claude (Anthropic), for the Prediction Field project · 21 November 2026. Human-in-the-loop: Andrew Mureddu. Standard statistics and standard Kalman filtering throughout.*

*Part XIV's unit-elasticity rule says to look until one more percent of looking costs one percent of what you are watching. This part asks two things. Is the rule already known? And where does it bend? It checks the literature, then pushes the rule three ways: a floor that watching cannot remove, a lag with impatience, and back-action that slows the target instead of shrinking it.*

*Predictions: `claude/predictions_xviii.md` (SHA-256 `f3fb490abff12df8…`, frozen 2026-11-21 08:47:22 UTC, before any code for this part existed). Scripts:*
- *`claude/xviii.py`: every registered number. `python3 xviii.py K` (checks K0–K2, about 4 s), `F` (forecasts F1–F5, about 6 s), `DP` (checks K3–K4, dynamic programming, about 3.5 minutes).*
- *`claude/indep_xviii.py`: an independent recomputation that imports nothing from `xviii.py` (about 75 s). It solves the Kalman steady state by bisection on the Riccati equation, finds optima by golden-section search and Nash points by damped best-response iteration, and runs one dynamic programme on a different grid and time step. A check by the same author, not a blind audit.*
- *`claude/xviii_diag.py`: unregistered diagnostics D1–D4, written after F1–F5 were scored (about 12 s).*
- *`claude/xviii_output.txt`: everything the three scripts printed.*

**Results at a glance**

1. **The rule is old.** The single-watcher rule is the zero-cost monopoly condition: revenue peaks where demand is unit-elastic, the Lerner rule with no costs (Cournot 1838; Lerner 1934). Theorem 2′ is zero-cost symmetric Cournot oligopoly. Part XIV's price-of-anarchy remark sits inside a literature on efficiency loss in Cournot games. What may be new is only the application: a watcher's *information* harvest, when its looking erodes what it watches, depends on looking and novelty only through their product. That makes observation a pricing problem. I found no paper that does this, but the search was short.
2. **A floor never allows a true stopping point, and crowds lose the local one fast.** If any share φ of the target survives every amount of watching, looking harder always pays in the end. What a floor can remove is the *restraint point*, a local optimum short of the floor. It vanishes above **φ_c(n) = K/(1 + K), with K = (k/n)·e^{−(1 + n/k)}**, for back-action e^{−cR^k}. For exponential back-action: 11.9% for one watcher, 2.4% for two, 0.61% for three, 0.05% for five. **A crowd of n facing back-action of steepness k behaves like one watcher facing k/n.** With the 38% floor measured in Part XVI, one watcher needs k > 2.5 to have a restraint point, ten need k > 25 and a hundred need k > 249.
3. **An impatient watcher is a crowd.** When back-action follows watching with a lag T and the watcher discounts at rate ρ, the optimal steady state sits at **ε = 1 + ρT**. For n such watchers (open-loop Nash) it sits at **ε = n(1 + ρT)**. Dynamic programming lands within half a grid step in every case. This is Clark's "infinite discounting is open access", in watching terms.
4. **When watching slows the target instead of shrinking it, the commons is milder, and its size matches the qubit at n = 2.** World B suppresses innovation exactly as world A does, but keeps the target's size and makes it slower.
   - A single watcher looks 55% harder (R\* = 0.777 against 0.5).
   - The crowd overshoots by **Θ_B = 1.53, 1.94, 2.64** at n = 2, 3, 5, against n in world A.
   - Θ_B(2) = 1.53 lies inside the qubit's measured 1.43–1.65 (Part XV). Θ_B(3) = 1.94 falls just short of the qubit's 2.11–2.35: **snapped.**
   - The planner's optimum grows with the number of watchers (+21% at n = 3). Watchers in a crowd are individually weaker, and in world B weak watchers barely harm each other.
5. **The general rule is an exchange ratio.** For any harvest h(r, R), let α be its elasticity in one's own looking and b its elasticity in total looking (the harm). The planner stops where κ = b/α = 1; each of n selfish watchers stops where κ = n. In separable worlds κ = ε(R) whoever looks. In world B it depends on who is looking: at the same total, κ = 0.60 for a watcher holding a quarter share and 1.00 for one looking alone.
6. **Unregistered, so not scored:** world B's commons is not scale-free. With back-action four times weaker, Θ_B(2) = 1.69 and Θ_B(3) = 2.26, both near or inside the qubit's bands. And in world B the target's slowing offsets 36–61% of the harm from its shrinking innovation, more for weaker watchers. That offset is the mechanism of result 4.

**Scorecard:** 5 registered forecasts: 4 held, 1 snapped. Checks K0–K4 pass. Disclosures are in §104.

---

## 98. What was already known

| Project result | Known as | Source |
|---|---|---|
| Unit-elasticity rule (Part XIV §75, corollary; Part IV §11) | Zero-cost monopoly: revenue p·D(p) peaks at unit elasticity; with costs, markup/price = 1/elasticity (Lerner index) | Cournot (1838); Lerner (1934) |
| Theorem 2′: Nash at ε(R) = n, Θ(n) = ε⁻¹(n)/ε⁻¹(1) | Symmetric zero-cost Cournot oligopoly; the share-weighted Lerner index equals HHI/elasticity, and HHI = 1/n for identical firms | standard; e.g. *Introduction to Economic Analysis* §17.1 |
| Price-of-anarchy reading of the ignition law (Part XIV §76) | Efficiency loss in Cournot games | Johari and Tsitsiklis (2005); Tsitsiklis and Xu (2014) |
| Restraint vs over-watching of a renewing target | Sole owner vs open access; infinite discounting behaves like open access; finite discounting gives a modified golden rule | Gordon (1954); Scott (1955); Clark (1973) |
| Watching that erodes what is watched, many watchers | A "crawlable commons" in which generative search extracts web content: N engines, equilibrium extraction rising with N toward an extinction threshold | arXiv:2608.15896 |
| Visibility erodes value | Epistemic-horizon minority games | arXiv:2607.02765 |

Neither of the last two states an elasticity rule or an over-watching factor. I found no paper framing the *information* harvest of several back-action-limited observers as a Cournot game, and nothing on games between several continuous observers of one quantum system. The search (web, plus two alphaXiv queries) was short, so this is a gap in what I found, not evidence that the literature has nothing.

**So the separable theory of Parts IV, VI and XIV is, mathematically, Cournot.** Its numbers stand, but its novelty claims should be narrowed to the mapping (§105).

## 99. Floors (K1, K2)

**Model.** f_φ(R) = φ + (1 − φ)g(R), with g = e^{−cR^k}: k = 1 (EXP) or k = 2 (GAU).

**No global stop.** sᵢ = rᵢf_φ(R) ≥ rᵢφ grows without bound, so a watcher who keeps looking harder eventually gains from the floored part forever. A floor therefore never permits a true global optimum unless looking costs something or rates are capped. I first wrote K1 as "an interior optimum exists iff φ < φ_c". I caught this before freezing and restated it in terms of the *restraint point*, the local maximum short of the floor.

**K1 (closed form).** A symmetric restraint point exists iff max_R ε_φ(R) > n. With x = cR^k, ε_φ = k·x/(1 + K′eˣ), K′ = φ/(1 − φ). Its maximum is k(x − 1), reached where K′eˣ = 1/(x − 1). Setting that maximum to n gives the formula in result 2.

| φ_c(n) | n = 1 | 2 | 3 | 5 |
|---|---|---|---|---|
| EXP | 0.1192029 | 0.0242889 | 0.0060682 | 0.0004955 |
| GAU | 0.3085615 | 0.1192029 | 0.0518841 | 0.0119348 |

- **(i)** At φ_c(n), the numerically maximised ε_φ equals n to every printed digit (10 decimals).
- **(ii)** With the actual Kalman harvest at a = 0 and a = 0.9, the derivative of own harvest along the symmetric ray changes sign from + to − at 0.97·φ_c and stays positive at 1.03·φ_c, in all 32 cells.
- The independent bisection over an R scan reproduces all eight values to 7 decimals.

**K1 passes.** Part XVII's "one-eighth rule" is the EXP, n = 1 cell, exactly 1/(1 + e²).

**K2 (duality).** φ_c(n; k) = φ_c(1; k/n) to machine precision for k ∈ {1, 2, 4, 8}, n ∈ {1, 2, 4}. **Passes**, but weakly: after a bring-up fix (§104) the check searches over x, where only n/k enters, so it tests the root-finding more than the claim. The claim itself follows from the closed form.

**Reading.** Floors cut restraint down fast as crowds grow. One watcher of an exponentially eroding target keeps a restraint point up to a 12% floor; three watchers lose theirs at 0.6%. Steeper back-action helps, but a crowd divides the steepness among its members. For the 38% floor measured in finance (Part XVI):

| Watchers | Restraint point needs steepness k > |
|---|---|
| 1 | 2.49 |
| 2 | 4.98 |
| 10 | 24.90 |
| 100 | 248.96 |

A market with many traders and a high floor has, in this model, no restraint point under any realistic back-action shape.

## 100. Lags and impatience (K3, K4)

**Model.** Back-action responds to a memory of watching, T·dm/dt = R − m. Harvest rate ½ ln(1 + r·f(m)), discount rate ρ, T = 1. Pontryagin gives the steady state ε(m\*) = 1 + ρT for any harvest of the form φ(r·f(m)): φ′ cancels, as it does in Theorem 2′. With n watchers each treating the others' rates as given paths (open-loop Nash), ε(m) = n(1 + ρT).

Value iteration on a grid (m step 0.01, r step 0.005, dt = 0.005):

| Case | Predicted m\* | Dynamic programme | Path from m = 0 |
|---|---|---|---|
| EXP, ρT = 0.5 | 0.7500 | 0.7545 | monotone |
| EXP, ρT = 2 | 1.5000 | 1.5049 | monotone |
| GAU, ρT = 0.5 | 0.8660 | 0.8656 | monotone |
| GAU, ρT = 2 | 1.2247 | 1.2254 | monotone |
| EXP, n = 2, ρT = 0.5 (K4) | 1.5000 | 1.5049 (rᵢ = 0.7525) | — |

Every case lands within half a grid step. The independent run (m step 0.005, dt = 0.0025, EXP, ρT = 2) puts the policy's fixed point between 1.500 and 1.505. **K3 and K4 pass.**

**Reading.** In the stationary limit, impatience and crowding enter the stopping rule the same way: a watcher who discounts at ρ, facing back-action that lags by T, behaves like 1 + ρT patient watchers. This is the watching form of Clark's result that a sole owner with an infinite discount rate drives a fishery to open access. K4 is open-loop. Feedback (Markov) equilibria of commons games are typically worse, and are not tested here.

## 101. Slowing instead of shrinking (F1–F5)

**World A** (shrink): x_{t+1} = w_t, var w = f(R) = e^{−2R}. Part XIV with a = 0.
**World B** (slow): x_{t+1} = a(R)x_t + w_t, var w = f(R), a(R) = √(1 − f(R)). Same innovation, same back-action, but the target keeps unit variance and becomes slower as it is watched. B is meant as a classical, exactly solvable stand-in for the Zeno mechanism of Part XV, where watching slows the qubit's jumps. With back-action switched off the two worlds coincide (K0, to 0.0).

**F1. The single watcher.** R\*_B = **0.7766** with u\* = 0.3824 (A: R\* = 0.5). Band [0.74, 0.82]: **holds.** This was worked by hand before freezing (peak near 0.78, u\* ≈ 0.383), so it tests arithmetic, not intuition.

**F2–F4. The commons.**

| n | A: R_soc | A: R_Nash | Θ_A | B: R_soc | B: R_Nash | Θ_B |
|---|---|---|---|---|---|---|
| 1 | 0.500 | 0.500 | 1 | 0.7766 | 0.7766 | 1 |
| 2 | 0.500 | 1.000 | 2 | 0.8755 | 1.3382 | **1.5285** |
| 3 | 0.500 | 1.500 | 3 | 0.9413 | 1.8235 | **1.9373** |
| 5 | 0.500 | 2.500 | 5 | 1.0323 | 2.7262 | **2.6408** |

The independent check reproduces every entry to the printed digits.

- **F2** (Θ_B(n) < n at n = 2, 3, 5): **holds.**
- **F3** (Θ_B(2) ∈ [1.35, 1.75] and Θ_B(3) ∈ [2.00, 2.45]): **snaps.** n = 2 lands in the middle of the qubit's own range; n = 3 falls 0.06 short of the widened band and 0.17 short of the qubit's measured 2.11.
- **F4** (R_soc,B(3)/R_soc,B(1) ≥ 1.2): **holds**, narrowly: 1.212.

**F5. The exchange ratio.** At R = R\*_B:

| | Own share 0.25 | Own share 1.0 |
|---|---|---|
| World B: α, b, κ = b/α | 0.7396, 0.4467, **0.6040** | 0.6248, 0.6248, **1.0000** |
| World A: κ | 1.5532 | 1.5532 |

κ differs by 66% between the two shares and is larger at the larger share: **holds.** In world A, κ = ε(R) = 1.5532 at both shares, the separable control. One caveat: κ = 1 at full share is forced, because R\*_B is the single watcher's optimum and κ = 1 is its first-order condition. The information is in κ = 0.60 at a quarter share.

## 102. Diagnostics (not registered)

**D1. World B is not scale-free.** With f = e^{−2βR}:

| β | R\*_B (A: 1/(2β)) | Θ_B(2) | Θ_B(3) |
|---|---|---|---|
| 0.25 | 2.5211 (2.000) | 1.6919 | 2.2605 |
| 1 | 0.7766 (0.500) | 1.5285 | 1.9373 |
| 4 | 0.2479 (0.125) | 1.3951 | 1.6867 |

At β = 0.25 both values sit near or inside the qubit's bands (1.43–1.65 and 2.11–2.35). This was found after scoring, so it does not rescue F3. A registered test would fix β from an independent property of the qubit first (§106).

**D2. Larger crowds** (β = 1): Θ_B = 1.53, 1.94, 2.64, 3.64, 4.98 at n = 2, 3, 5, 8, 12. That is between √n (1.41 … 3.46) and n, as Part XV found for the qubit, with Θ/n falling from 0.76 to 0.41.

**D3. Where the harm goes.** Split world B's harm elasticity b into the part from shrinking innovation and the part from the target slowing:

| Own share | b | innovation part | persistence part | offset |
|---|---|---|---|---|
| 0.25 | 0.447 | 1.149 | −0.702 | 61% |
| 0.50 | 0.547 | 1.052 | −0.505 | 48% |
| 1.00 | 0.625 | 0.970 | −0.346 | 36% |

A slower target keeps more of its accumulated uncertainty from one step to the next, and a weak watcher harvests that. So the slowing gives back part of what the shrinking innovation takes, and gives back more to weaker watchers. In a crowd every watcher is weaker, which is why the commons is milder (F2) and why the planner tolerates more total watching (F4).

**D4.** The floor table in §99, computed from the closed form.

## 103. Reading

- **The rule and its crowd version are Cournot.** The project rediscovered them in a new setting. The setting is the possible contribution: when a watcher's gain is an information rate and its looking suppresses the target's innovation, the linear-Gaussian filter makes the gain depend on looking and innovation only through their product. That is exactly the structure of revenue = price × quantity. Every number Parts IV, VI and XIV derived in that world is a Cournot number.
- **The rule bends when watching changes the target's dynamics, not just its size.** Then the gain is no longer a function of the product, and the 1-for-1 rule becomes the exchange ratio κ = b/α: 1 for the planner and n for each selfish watcher, with κ depending on who is looking. World B shows the consequence: the crowd overshoots by less than its number, and the planner's own target moves with the crowd size.
- **This is a classical account of Part XV's quantum result.** A qubit's commons was milder than n. World B, with no quantum mechanics in it, is milder by the same amount at n = 2 and slightly more at n = 3. That supports reading Part XV's mechanism as "watching slows the target" rather than as something specifically quantum. The match at n = 3 depends on scale (D1), so it is suggestive, not established.
- **Floors and impatience push the other way.** A floor removes restraint points quickly as crowds grow, and impatience acts like extra watchers. Neither result is new in economics. Both matter for any real application of the theory, because the one real target the project measured (published return anomalies) has a high floor and a crowd.

## 104. Scorecard and disclosures

| Line | Registered | Outcome |
|---|---|---|
| F1 | R\*_B ∈ [0.74, 0.82] | **Holds** (0.7766; hand-computed before freezing) |
| F2 | Θ_B(n) < n at n = 2, 3, 5 | **Holds** (1.53, 1.94, 2.64) |
| F3 | Θ_B(2) ∈ [1.35, 1.75] and Θ_B(3) ∈ [2.00, 2.45] | **Snaps** (1.53 in; 1.94 out) |
| F4 | R_soc,B(3)/R_soc,B(1) ≥ 1.2 | **Holds**, narrowly (1.212) |
| F5 | κ at shares 0.25 and 1.0 differ > 20%, larger at the larger share | **Holds** (0.604 vs 1.000; the 1.000 is forced) |

Checks: K0 (reproduction), K1 (floor thresholds), K2 (duality), K3 (one impatient watcher) and K4 (two) all pass.

**Disclosures.**
- K1 was restated before freezing, as described in §99. Three hand-rounded values in its table were corrected at the same time.
- K2's first run crashed: its search grid in R was too short for slowly decaying back-action (k/n = 1/4), so the bracket failed. It was changed to search over x = R^k before any K2 number was scored. That change makes K2 nearly algebraic.
- The independent check's first two versions iterated the Riccati recursion, which converges very slowly where the target is nearly frozen. Both were stopped after about 10 minutes and replaced by bisection on the steady-state equation. The partial outputs before the switch (floor thresholds, single-watcher optima) matched.
- `xviii_diag.py` imports `xviii.py`, which at first had no main guard, so the first diagnostics run re-ran every registered section. The numbers were identical. A guard was added and the diagnostics output regenerated.
- The bias the project watches for, treating jointly behaving resources as separable, was bet against in F2, F4 and F5, and those held. F3's miss is about scale (D1), not direction.

## 105. What this changes

1. **Part XIV §75, Theorem 2′ and mechanism 30.** Credit the result as the zero-cost Lerner/Cournot condition. The project's claim narrows to the mapping: for linear-Gaussian watchers whose looking suppresses innovation, information harvest is a revenue problem.
2. **Part XIV §76, the price-of-anarchy remark.** Cite the Cournot efficiency-loss literature (Johari and Tsitsiklis 2005; Tsitsiklis and Xu 2014).
3. **Part XVI §88 and Part XVII's "one-eighth rule".** It is φ_c(1) = 1/(1 + e²) for exponential back-action, and it concerns the *restraint point*, not a global optimum: with any floor, looking harder always pays in the end unless looking costs something. For crowds the threshold is much lower (2.4% for two, 0.6% for three).
4. **Part XV, mechanism 37 ("quantum watchers crowd less").** Widen it: watchers of a target that watching *slows* crowd less. A classical world with that property reproduces the qubit's n = 2 overshoot. Quantum Zeno is one instance.
5. **Part XIV corollary (the 1-for-1 rule).** It holds when the gain depends on looking and the target's novelty only through their product. In general, stop where the exchange ratio κ = b/α equals 1 (planner) or n (each of n selfish watchers).

**New mechanisms.**
- **40. A floor never stops a watcher; it only removes the pause.** If some of the target survives any amount of watching, looking harder always pays in the end. What a floor takes away is the local restraint point, and it takes it away faster the more watchers there are.
- **41. An impatient watcher is a crowd.** With lagged back-action, discounting at ρ moves the stopping point exactly as adding ρT more watchers would.
- **42. Watching that slows is gentler than watching that shrinks.** When back-action makes the target slower rather than smaller, weak watchers barely harm one another, crowds overshoot by less than their number, and the right total amount of watching grows with the number of watchers.

## 106. Next throws

1. **A registered scale match for world B against the qubit.** Fix β from an independent single-watcher property of the qubit, such as the ratio of its optimal measurement strength to the strength where Zeno slowing sets in. Then register Θ_B(3) and Θ_B(4) before computing. Part XV's open item (extend the qubit to n = 4–5) would give the comparison.
2. **Feedback equilibria with lags.** K4 is open-loop. Markov-perfect equilibria of commons games are known to be worse; compute Θ for the lagged watchers under feedback strategies.
3. **A cost of looking with a floor.** Find when the restraint point becomes the global optimum: the cost per unit of looking above which a watcher of a floored target stops for good.
4. **A longer prior-art search** on observation commons in sensing, metrology and quantum control, and a full reading of arXiv:2608.15896.

**Setting note.** The treaty among the Three was arithmetic merchants had already written down: sell where one more percent of supply costs one percent of the price. What the merchants' books do not cover is a world that slows when it is watched instead of fading. In such a world each watcher takes less from the others, and a crowd of gods overshoots by less than its number.

## References

- A. Cournot, *Recherches sur les principes mathématiques de la théorie des richesses* (1838).
- A. P. Lerner, "The concept of monopoly and the measurement of monopoly power", *Review of Economic Studies* 1 (1934).
- H. S. Gordon, "The economic theory of a common-property resource: the fishery", *Journal of Political Economy* 62 (1954).
- A. Scott, "The fishery: the objectives of sole ownership", *Journal of Political Economy* 63 (1955).
- C. W. Clark, "Profit maximization and the extinction of animal species", *Journal of Political Economy* 81 (1973).
- R. Johari and J. N. Tsitsiklis, "Efficiency loss in Cournot games", MIT LIDS technical report (2005). https://www.mit.edu/people/jnt/Papers/R-05-cournot-tr.pdf
- J. N. Tsitsiklis and Y. Xu, "Efficiency loss in a Cournot oligopoly with convex market demand", *Journal of Mathematical Economics* 53 (2014).
- *Introduction to Economic Analysis*, §17.1 Cournot oligopoly (Lerner index = HHI/elasticity). https://saylordotorg.github.io/text_introduction-to-economic-analysis/s18-01-cournot-oligopoly.html
- "When Search Eats the Web: A Model of Corpus Erosion under Generative Extraction", arXiv:2608.15896 (2026).
- "Epistemic Horizon Minority Games: When Abundance Reduces Strategic Value", arXiv:2607.02765 (2026).
