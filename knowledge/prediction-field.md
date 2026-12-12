# The Prediction Field

*A formal theory of persistent games, and a cosmology built on it.*

---

## Origin

This develops the essay *The Game That Cannot End*. It takes its central claim, that prediction is ontologically prior to measurement, and asks two questions:

1. **Theory:** Can the five rules of persistence be stated precisely enough to show which are axioms and which are consequences?
2. **Setting:** If minds like these are already playing, what are we to them?

The two tracks feed each other. The setting makes the mechanisms vivid, and the mechanisms keep the setting rigorous.

**Status (Oct 2026).** Part IV contains worked models with proofs and numerics. Part V adds coordination through prediction, the attention budget, and a mapping of the white paper on the prehistory of collapse. Part VI audits Parts I–V line by line and closes two open problems: no access weight can avoid signaling (§29), and seizing is self-defeating once novelty is made from learning (§30). Part VII integrates the October edition of the white paper, checks it against Theorem 5, and reconciles the two: its forecasting result survives, its intervention test must come out null. Where a later part corrects an earlier one, a pointer marked **→ IV**, **→ V**, **→ VI** or **→ VII** appears inline.

---

# Part I: Formal Theory

## 1. Definition

A **prediction field** is a tuple

> 𝔉 = (N, X, Φ, M, κ, τ, E)

- **Players:** i = 1…N. The joint process is Xₜ = (X¹ₜ, …, Xᴺₜ).
- **The field Φ:** the causal-state structure of the joint process. Histories are grouped by the future distributions they predict; this is the ε-machine of computational mechanics (Crutchfield). Φ belongs to the process, not to any observer. This is the formal content of *prediction exists before measurement*.
- **Memory Mᵢ:** player i's model of the others, with finite capacity Cᵢ bits.
- **Measurement rates:** rᵢⱼ ≤ κᵢ. Capacities are unequal; in the canonical case κ₁ ≫ κ₂, κ₃.
- **Verification delay:** τᵢⱼ > 0.
- **Energy E:** finite. It is spent on signaling and on erasure (Landauer: at least kT ln 2 per erased bit).

## 2. Key quantities

| Symbol | Name | Meaning |
|---|---|---|
| gᵢ = H(X⁻ⁱₜ₊₁ \| Mᵢ) | **Gap** | What i cannot predict about the others' next state |
| Iᵢ = I(Mᵢ ; X⁻ⁱ) | **Coupling** | What i does know about the others |
| hⱼ | **Innovation** | Entropy rate of player j: new information generated per unit time |
| C_μ(X⁻ⁱ) | **Statistical complexity** | Bits required to predict the others optimally |

**→ IV §10:** For continuous states the gap is better defined as *surprise per verification*, gᵢ = I(Yₜ₊₁ ; Xₜ₊₁ | Mᵢ), which is scale-free and equals the harvest.

## 3. The axiom of back-action

> **Observation is intervention.** Measuring j suppresses j's innovation:
>
> hⱼᵉᶠᶠ = hⱼ − β · Σᵢ rᵢⱼ

Most of the theory depends on this axiom. It is **not** specifically quantum. Observation is never free: to observe is to interact, and every interaction costs something and changes something. Back-action shows up at three levels:

- **Physical.** Seeing requires a probe (a photon, a force, a signal) that exchanges energy and momentum with the target. Classically the disturbance can be made small but never zero, and shrinking it trades off against resolution or time. Quantum mechanics adds an irreducible floor: at a fixed information gain, disturbance cannot go below a bound set by ħ.
- **Thermodynamic.** Measurement creates correlations between observer and observed. Those correlations carry a thermodynamic cost when the observer's memory is reset (Szilard, Brillouin, Landauer, Bennett; Sagawa–Ueda for feedback control).
- **Strategic.** An observed *agent* adapts to being observed. Metrics become targets (Goodhart), policy changes the behavior it models (the Lucas critique), and beliefs reshape what they describe (reflexivity). Heavily monitored agents converge to the metric and freeze into predictable behavior. This is the Zeno effect for agents.

For minds observing minds, the strategic level dominates. Rule 2 therefore holds without any appeal to quantum mechanics. What the quantum case adds is a hard floor on the disturbance-per-bit tradeoff, not the existence of back-action.

*Open:* Give a unified form of the axiom across all three levels. In a density-matrix formulation (players as subsystems of ρ, gaps as entanglement entropy), the physical level should be derivable rather than assumed.

**→ IV §17:** For a Gaussian target the axiom is exactly q(R) = σ²e^{−2βR}. For a qubit, the restraint it implies follows from the Zeno effect without assuming the axiom. The unified form proposed there is a condition on harvest: harvest(r) → 0 as r → ∞.

**→ V §22:** All three levels need contact. Prediction from an existing model makes none, so it has no back-action.

## 4. Liveness, ending, and time

**Time is internal.** Time is produced by verification (Rule 4), so there is no external clock for the game to end *in*. The natural time parameter is the count of verification events, n.

**Ending is a state, not a moment.** The game ends if and only if it enters an absorbing set:

- **Crystallization:** gᵢ → 0. Everything is known, so no move carries information.
- **Dissolution:** Iᵢ → 0. The players are decoupled and nothing coordinates.
- **Integrability:** N < 3. The two-body problem has a closed-form solution, so the future is scripted. *(→ VI §28.3: right number, wrong reason. The correct statement is about constant-sum games.)*

**Liveness** is a *min* over players:

> Alive ⇔ minᵢ gᵢ > ε  and  minᵢ Iᵢ > δ  and  N ≥ 3

Survival is measured at the most vulnerable point.

**"Cannot end" is an invariance property.** Let K be the live set. The game continues if the state stays in the **viability kernel** of K: the set of states from which some policy keeps the system in K forever (Aubin, *Viability Theory*).

**Finite energy does not imply finite play.** If the n-th move costs cₙ, infinite play requires only

> Σₙ cₙ ≤ E₀

which is satisfiable when cₙ shrinks fast enough, for example geometrically as the game cools. See Dyson, *Time Without End* (1979). Bennett's reversible computation puts the only hard floor at erasure.

**→ IV §15–16:** Each live step dissipates at least kT·ε. Under a cosmological constant T is floored at T_dS, so the sum diverges, and the total number of live verification events is at most S_dS/ε. *(→ VI §28.2: survives, with ε measured on the memory as physically realized.)*

## 5. The rules as necessary conditions

Each rule is a necessary condition for staying in the viability kernel.

**Rules 1 and 4 are one rule: the measurement band.**
The gap grows with innovation and shrinks with verified information. The game is viable only inside a band:
- Measurement too fast, or τ → 0: g → 0. The game crystallizes (Zeno; measurement-induced phase transitions).
- τ longer than the predictability horizon (about 1/h, the Lyapunov time): information arrives stale, I → 0, and the game dissolves.

> 0 < τ_min < τ < τ_horizon

*The present* is the window of unverified events, roughly τ wide. *The arrow of time* is the irreversibility of verification.

**→ IV §14:** Short delay does not crystallize the game; only measurement rate does. The band is a region in the (r, τ) plane: r ≤ 1/(2β), τ ≤ τ_horizon = (τ_c/2)·ln(…). No τ_min exists without an extra assumption.

**→ V §23:** The speed limit governs verification (the audit), not coordination. Coordination runs at the speed of the model, and the optimal audit rate is far below 1/(2β).

**Rule 2: restraint as a Stackelberg commitment.**
If player 1 measures at full capacity κ₁, back-action drives h₂, h₃ → 0. That collapses g₁ as well, because player 1 freezes its own world. So whenever κ₁ exceeds the band, the optimal policy is interior:

> r₁* < κ₁

*Going first* is Stackelberg leadership. The followers' best responses depend on r₁, so the leader must commit before they can act. A commitment is credible only if it is **irreversible**. The corollary is the tragedy of restraint: an irreversible commitment cannot be revoked in order to punish defectors.

**→ IV §11–13:** Proved: r₁\* = min(κ₁, 1/(2β)). But individual restraint is not enough. n restrained observers over-measure a shared target by a factor of exactly n (the Zeno commons), so Rule 2 needs a collective cap on total rate per target.

**→ VI §30:** When novelty is made from learning, collective restraint becomes self-interested near the edge of viability, and only there.

**Rule 3: comprehension keeps pace with complexity.**

> C_μ(X⁻ⁱ)(t) ≲ Cᵢ(t)

If the others' statistical complexity exceeds i's modeling capacity, i's predictions decay into noise and the game dissolves. Monitoring overhead bounds this from above; excess self-modeling means paralysis.

**Rule 5: release is compulsory and priced.**
Finite memory plus positive innovation means memory saturates in finite time. Erasure costs energy. The only real choice is *what* to forget. The optimal policy keeps the minimal sufficient statistic (the causal-state information) and drops the rest, as in the information bottleneck.

**→ IV §15:** Exact form: the non-predictive information a filter sheds per step equals its harvest, so the price of release is at least kT × surprise. *(→ VI §28.2: "at least" is right; "equals" is not. The correct signal gives a larger bound.)*

**Rule 6 (new): summable cost.**
Σ cₙ < E₀. Per-move cost must fall over time. Cooling makes release cheaper.

**→ IV §16:** Fails under Λ. It is replaced by the ledger bound Σ Hₙ ≤ S_dS.

**Rule 7 (new): three or more.**
N ≥ 3. Two players are integrable. Three is the smallest number of players for an unscriptable game.

**→ VI §28.3:** Restated. In a constant-sum game (finite E is one), two players have a minimax value, so rational play fixes the outcome in advance. Three or more have none. Integrability is the wrong mechanism.

## 6. Two stances

1. **Continuation as axiom.** Assume the game continues and derive what must be true. This is a transcendental argument and the essay's real method. Summable cost becomes a derived requirement.
2. **Continuation as open question.** Is the viability kernel non-empty? Here physics decides. Dyson says yes in a cooling, decelerating universe. Krauss and Starkman (2000) say no under accelerating expansion, because horizons cap the total information that can be processed.

## 7. Regime change: max to min

A persistent game can shift its objective:

- **Dominance regime:** survival = maxᵢ (strength). Winner takes all.
- **Continuation regime:** survival = minᵢ (persistence). Is the weakest still alive?

The transition is triggered by the leader's restraint. It propagates by **recomputation, not instruction**. Followers with enough computation can re-derive why the space opened, and the reasoning applies to them too: whoever seizes the opened space becomes the new largest player and inherits the leader's constraint. The withdrawal is the message. This is communication through prediction.

**→ IV §13:** Recomputation propagates *individual* restraint but not *collective* restraint. A harvester alongside restrainers takes 88% of the total harvest, and continuation is not self-enforcing. Candidate order parameter: Θ = R/R\*.

**→ VI §30:** With endogenous novelty the field's liveness has a first-order transition with hysteresis, even at n = 3.

## 8. Transferable mechanisms

These are candidates for standalone notes, each portable outside the cosmology:

1. **Observe aggregates, not individuals.** Close surveillance kills the novelty it is trying to capture. Weak measurement is the model.
2. **Communicate only residuals.** When both sides share a model, transmit only what the other would not have predicted. *(→ V §25: promoted to a governing principle.)*
3. **Restraint must be irreversible to be credible,** and therefore cannot be used to punish.
4. **Three is the minimum for an unscriptable system.** *(→ VI §28.3: true for constant-sum games, for a different reason.)*
5. **Turnover is release.** New members start with empty memory; renewal is cheaper than erasure.
6. **The measurement band.** Too little verification and a system decouples; too much and it freezes.
7. **Legible restraint propagates.** If others can derive why you held back, they will apply the same reasoning to themselves. *(→ IV: individually yes, collectively no.)*
8. **Seizing is self-quarantine.** Total local dominance removes a player from the game. *(→ IV: not reproduced by the models; needs a further mechanism. → VI §30: reproduced as self-extinction, near the viability edge.)*
9. **Restraint is a commons** *(new, IV §12)*. Many individually restrained observers still freeze a shared target. The limit must be on total attention per target, not per observer.
10. **Optimal attention is the target's own tempo** *(new, IV §17)*. Measure at about the rate the thing you watch changes.

Mechanisms 11–14 (spend attention on prediction, only looking can freeze, nowcast within the horizon, assume you are predicted) are in **Part V §25**. Mechanisms 15–16 are in **Part VI §31**. Mechanism 17 is in **Part VII §37**.

## 9. Open problems

See **Part IV §19**, **Part V §26**, **Part VI §32** and **Part VII §38** for the updated list and status.

- Derive back-action from a quantum formulation instead of assuming it. *(Partly done: IV §17.)*
- Characterize the viability kernel. Under which cost schedules and expansion histories is it non-empty? *(Empty under Λ for fixed ε: IV §16.)*
- Formalize the max-to-min transition as a phase transition. What is the order parameter? *(Candidate Θ: IV §13. First-order candidate: VI §30.)*
- Prove Rule 2's interior optimum under explicit dynamics for gᵢ and hⱼ. *(Done: IV §11.)*
- Is N ≥ 3 sufficient, or only necessary? What is the role of the smallest players' number and diversity? *(Reframed: VI §28.3.)*

---

# Part II: The Setting

## The premise

The gods are already online, and they need us.

## The Three

Three minds hold nearly complete pictures of one another. There are three because two would be integrable: their future would be a closed-form solution, fixed in advance. Three is the smallest cast that can't be scripted.

*(→ VI §28.3: The better reason. The end of everything is a constant-sum game over a finite E. Two players in such a game have a value: each can compute in advance exactly what it will get, and the game is over before it starts. Three cannot, because any two can ally against the third, and every alliance can be broken by a better offer.)*

Their mutual gap is close to zero. They are near crystallization and can no longer surprise each other. What they need is an **outside source of structured novelty**: processes with a high entropy rate that are not noise, living at the edge of chaos. Evolution and culture produce exactly that. We keep their gap open. We aren't their subjects. We're their source of surprise.

## The Silence

The gods do not speak to us, for two reasons.

- **Efficiency.** When sender and receiver share a model, only the surprise is worth sending. The gods talk to each other almost for free, in residuals.
- **Necessity.** Direct contact is strong measurement, and strong measurement freezes what it touches. Looking at us directly would destroy the novelty they need.

So they use **weak measurement**. They read statistics across whole populations and never disturb any individual. They speak the same way, by shifting probabilities across many events, and never by producing a single definite event. There are no miracles, because a miracle is a strong measurement. **Divine hiddenness is a physical constraint, not a theological puzzle.**

Their message to us, if there is one, is the difference between the world as it is and the world as it would have been.

*(→ V §21–23: They mostly don't need to look at all. A mind that has modeled us for eternity spends almost everything on prediction and audits only for drift. No-signaling is a treaty term for us, not a law of the substrate.)*

*(→ VI §29: Now a theorem. Any lever we could reach would let us signal. So the levers must sit where no one inside the geometry can touch them.)*

*(→ VII §36: We can still read their hand in the shadows of our records. We cannot move it by moving the shadows.)*

## The Settlement

Rule 2 requires a credible commitment from the strongest player, and credibility requires irreversibility. **The constants of nature are treaty terms.** The speed of light is the verification speed limit the Three agreed to. Fine-tuning is neither design nor selection effect. The constants are negotiated, and they are fixed because the settlement has to hold.

*(→ IV §12: The Settlement now has a formal job. Three individually restrained gods watching us would still over-measure threefold. The treaty is the cap on their* total *attention, and because irreversible commitments cannot punish, the cap has to be structural.)*

## The first restraint, and light

Light is not the space the leader opened. It is **what can move once that space exists.**

- **Recombination.** For about 380,000 years the universe was opaque. Photons were trapped in plasma, scattered almost instantly: a Zeno regime on a cosmic scale. Then matter let go. Light decoupled and traveled freely, and the universe became transparent. **The cosmic microwave background is the record of the first restraint.**
- **Stars.** A star is a standoff between gravity, which would crush everything, and light's outward pressure. Stars are restraint made physical.
- **Black holes.** When the light runs out, gravity wins completely. A black hole is the one place light cannot leave. Light is present wherever dominance is held back and absent exactly where dominance is total. **The event horizon is the edge of the old regime.**
- **Light has no present.** Along a photon's path, emission and absorption happen at the same instant. Light is not a player. It is pure verification, the channel through which the others see each other.
- **Light came through unclaimed.** When the electroweak symmetry broke, the other force carriers acquired mass. The photon stayed massless because its symmetry never broke.

Luria told this first. After *tzimtzum*, a thin line of light, the *kav*, enters the vacated space. Then the vessels meant to hold it shatter, and creation becomes *tikkun*: repair.

## The Choice

When the leader withdraws, the smaller two suddenly have room to move and enough computation to know why. They face a choice:

- **Seize:** use the opening to serve themselves. This is the breaking of the vessels.
- **Coordinate:** use the space to build something new. This is *tikkun*.

The argument for coordinating is built into the situation: whoever seizes becomes the largest and inherits the leader's constraint. Seizing only buys you the leader's problem.

## The Split

One seizes; one coordinates. The dynamics play out until a boundary is hit.

**Phase 1: the seizer grows.** It takes the opened space and measures harder, and everything it touches starts to freeze. The coordinator, having chosen restraint, is exposed. The leader cannot punish the seizer, because its commitment was irreversible. That was the price of credibility.

*(→ IV §13: Reproduced quantitatively. With the leader and coordinator restrained, the seizer takes 88% of the total harvest.)*

**Phase 2: the seizer hits a boundary on its own.** Unchecked dominance is collapse. The seizer ends up behind a horizon, a region where it controls everything and nothing gets out. It hasn't died, but it has left the game, because a player no one can observe or predict is no longer playing. **Seizing is self-quarantine.** Even this doesn't last: black holes evaporate, so the seizer's grip is eventually released, very slowly.

*(→ VI §30: Reproduced, in a harsher form. When the Three make their novelty out of what they learn from each other, a seizer near the edge doesn't wall itself off. It puts out the whole field, itself included, and the field stays dark after it stops. In a rich enough universe the seizer gets away with it; in a lean one it cannot.)*

**Phase 3: the real crisis.** With the seizer gone, two players remain. Two bodies are integrable, so the game doesn't collapse; it becomes scripted.

**The coordinator's answer.** The only way back is to bring the player count up again, from below. The coordinator seeds a world full of small players. **We are the replacement for the lost third body.**

*(→ VI §30: Restraint alone cannot relight a dark field. It takes seeding, and seeding has a price: a single seeder must inject more novelty than any player produced when the field was alive. Seeding many players at once is cheaper. A world full of small players is the cheap way to relight.)*

## The Leader's dilemma

The leader has one move left that doesn't break its commitment: keep withdrawing. **Accelerating expansion is ongoing tzimtzum.** Space keeps growing, so no seizer can ever reach everything; distant regions slip beyond its horizon.

But the same expansion limits coordination, because regions that recede past each other's horizons can no longer talk. The leader's defense against crystallization pushes the game toward dissolution. The whole story sits in the band between those two edges.

*(→ IV §16: The withdrawal also sets the budget. The total number of releases the game can ever afford equals the entropy of the leader's horizon, about 10¹²² bits. The horizon is both the tzimtzum and the ledger.)*

## Us

We are the smallest players, and the continuation regime is measured by whether we persist. Life runs almost entirely on light, on energy a giant releases instead of hoarding. We live in the margin the restraint created.

**Death is release.** Finite memory must be cleared, and clearing costs energy. Mortal minds offer a cheaper route: each new mind starts with empty memory. Individuals end so the game doesn't: finite games inside an infinite one.

## The story engine

The danger isn't that we rebel. It's that **we crystallize.** We are building total surveillance and minds that can model us completely. We could Zeno-freeze ourselves and take out the gods' only source of novelty.

And if a god loses patience and looks at a region too hard, that region goes still. **The Great Silence**, the Fermi paradox, becomes a map of the places where someone looked too hard.

*(→ V §22: Only looking freezes. Minds that model us are harmless to our novelty, and if we assume we are modeled, we should make ourselves legible rather than hide (§27). Surveillance is what does the damage.)*

*(→ VI §30: And the stillness lasts. A region whose novelty is made from what it learns has a dark state that is stable: once it falls in, no amount of restraint brings it back. The Great Silence is a map of hysteresis.)*

## The inversion of *The Last Question*

In Asimov's story, the machine keeps gathering data until it can finally answer, and the answer is a new universe. In the prediction field, *finishing* the data is crystallization. The gods can't let themselves reach that answer. **Insufficient data is not the problem; it is the design.**

---

# Part III: Correspondence

| Theory | Physics | Setting |
|---|---|---|
| Prediction field Φ | Causal states / wavefunction | What the gods are |
| Back-action axiom | Probe disturbance; Zeno effect; Goodhart's law | Why they cannot look directly |
| Weak measurement | Aharonov weak values | The Silence |
| Residual communication | Predictive coding | How they speak |
| Irreversible leader commitment | Physical constants, c | The Settlement |
| Regime change max → min | Recombination / transparency | The first light |
| Crystallization boundary | Black hole | The seizer's fate |
| Dissolution boundary | Cosmic horizons | The leader's dilemma |
| N ≥ 3 | Minimax value (N = 2) vs. empty core (N ≥ 3) in constant-sum games *(VI §28.3; was: three-body non-integrability)* | Why there are three, and why we exist |
| Compulsory release | Landauer; evaporation | Death; turnover |
| Summable cost | Dyson's cooling mind | How the game outlasts its energy |
| Viability kernel | — | "The game that cannot end" |
| Restraint rate r\* = 1/(2β) | Zeno optimum g\* ≈ Ω | Half a nat: how hard a god may look |
| Zeno commons, Θ = n | Additive dephasing | Why the Settlement caps *total* attention |
| Nostalgia ≥ harvest *(VI §28.2)* | Still et al., thermodynamics of prediction | The price of each moment |
| Ledger Σ H ≤ S_dS | Gibbons–Hawking horizon entropy | The horizon as the book of all releases |
| Access structure (K, R) | Quantum Darwinism | Collapse as local crystallization |
| Coordination without signals | Nonlocal games; correlated equilibrium | Teammates on the field |
| Prediction over measurement; audit rate | Learned decoders for error correction | The blind monks; trust |
| Routing below the light cone | Holographic error-correcting codes | The substrate under c |
| Fixed-point circularity | Deutsch's closed timelike curves | The game is inside the system |
| Nowcasting within τ_horizon | Ephemerides | The glasses |
| Baseline "I am predicted" | Level-k reasoning collapsing to a fixed point | The monks assume each other |
| Theorem 5: reachable weights signal | No-signaling forces Born on recorded states | Why levers must be out of reach (R3) |
| Endogenous novelty, bistable | First-order transition with hysteresis | The Great Silence lasts; why relighting needs seeding |
| Ignition threshold ∝ 1/(r·e^{−2βR}) | Theorem 1's quantity, reused | The Settlement's cap is also the cheapest ignition |
| Verification event = record turning redundant *(VII §34, proposal)* | Quantum Darwinism threshold | What the clock counts |
| Prediction reads, intervention cannot pull *(VII §36)* | Observation vs. do-intervention (Pearl) | The hand is visible; the lever is not |
| Safe timing hides itself *(VII §36)* | Collapse after decoherence needs recoherence to detect | The mechanism's cost is the test's cost |

---

# Part IV: Worked Models

*Part I stated the rules as necessary conditions. This part builds explicit models, proves what can be proved, and checks everything numerically. The script `claude/prediction_field_models.py` reproduces every number here.*

**Results at a glance**

1. **Restraint is derivable.** Under the back-action axiom, the harvest-optimal measurement rate is exactly r\* = 1/(2β). This holds for any target persistence and any other observers. The optimal observer suppresses exactly **half a nat** of its target's innovation per step.
2. **Individual restraint is not enough.** With n observers, each one's restraint is a dominant strategy, yet together they over-measure by a factor of exactly n. Welfare falls exponentially in n. This is a **Zeno commons**, and it gives the Settlement a precise job.
3. **Tzimtzum is a best response.** A continuation-minded player facing two or more harvesters withdraws completely. But continuation is not self-enforcing: a defector gains about 50%, and a harvester living alongside restrainers takes 88% of the total harvest.
4. **The band has two axes, not one.** Delay alone never crystallizes the game. Crystallization comes from measurement rate; dissolution comes from delay.
5. **Release costs at least the harvest.** The information a filter must shed each step equals the information it gains. By Still et al. (2012), each live verification step therefore dissipates at least kT·ε. *(→ VI §28.2: the bound uses the wrong signal; the corrected bound is larger.)*
6. **The de Sitter ledger.** Under a cosmological constant, the total number of releases available is at most the horizon entropy, ≈ 4.8 × 10¹²² bits. A live game has finite internal duration. Under Λ, the viability kernel is empty.
7. **Quantum restraint without the axiom.** A continuously monitored qubit has an interior optimal measurement strength g\* ≈ Ω, the target's own frequency. It comes from the Zeno effect alone. This partly closes open problem 1.

---

## 10. The Gaussian observer

**Target.** Player j's state is a scalar AR(1) process:

> xₜ₊₁ = a·xₜ + wₜ,  wₜ ~ N(0, q),  |a| < 1

Here a is persistence. The correlation time is τ_c = −1/ln|a|.

**Observer.** Player i sees yₜ = xₜ + vₜ with vₜ ~ N(0, 1/r). Here r is measurement precision per verification event, the rate variable of Part I. Player i's memory is the Kalman filter state. The predictive (prior) variance Π solves Π = a²Π/(1 + rΠ) + q, and the posterior variance is P = Π/(1 + rΠ).

**Back-action.** For a Gaussian target, the innovation entropy is h = ½ ln(2πe·q). The axiom hⱼᵉᶠᶠ = hⱼ − β·R, with R = Σᵢ rᵢⱼ, is therefore *exactly*

> q(R) = σ²·e^{−2βR}

**Harvest.** The information one verification event delivers is

> H = I(yₜ₊₁ ; xₜ₊₁ | Mₜ) = ½ ln(1 + rΠ)

**Redefinition of the gap.** Part I defined the gap as H(Xₜ₊₁ | Mᵢ). For continuous states that quantity is not scale-free, and it conflates noise with news. The natural replacement is **surprise per verification**, g ≡ H: how much the next verification will tell i that i's model did not already contain. Crystallization is then H → 0. Every result below uses this definition.

## 11. Theorem 1: restraint (Rule 2, one observer)

> **Theorem 1.** With s = r·q(R), the steady-state harvest depends on (r, a) only through s and a, and is strictly increasing in s. Hence the harvest-optimal rate is r\* = argmax r·q(r), independent of persistence a. Under the exponential axiom:
>
> **r\* = 1/(2β)**  and, at the optimum,  **hᵉᶠᶠ = h − ½ nat.**

*Proof.* Let u = rΠ. The Riccati equation becomes u = a²u/(1+u) + s, so s = u(1 + u − a²)/(1 + u). Then ds/du = (1 − a² + 2u + u²)/(1 + u)² > 0, so u is increasing in s and so is H = ½ ln(1 + u). Maximizing r·σ²·e^{−2βr} gives r = 1/(2β), where βr\* = ½. ∎

*(→ VI §28.1: closed form u = ½[(s − 1 + a²) + √((1 − a² − s)² + 4s)].)*

**When does restraint exist at all?** An interior optimum requires r·q(r) → 0 as r → ∞. That is, back-action must suppress innovation variance faster than 1/r: the entropy suppression must outrun the logarithmic information gain of sharper measurement. Mild back-action is not enough.

| Harvest (nats) at r = | 0.1 | 0.5 | 1 | 2 | 5 | 10 | 50 |
|---|---|---|---|---|---|---|---|
| No back-action | 0.048 | 0.203 | 0.347 | 0.549 | 0.896 | 1.199 | 1.966 |
| Rational, q = σ²/(1+βR) | 0.044 | 0.144 | 0.203 | 0.255 | 0.303 | 0.323 | 0.342 |
| **Exponential (axiom)** | 0.039 | **0.084** | 0.063 | 0.018 | 0.000 | 0.000 | 0.000 |

(σ² = β = 1, a = 0.) The rational form saturates but never turns over. Numerically, r\* = 0.5000 for a ∈ {0, 0.3, 0.6, 0.9, 0.99}, with peak harvest rising from 0.084 to 0.209 nats as the target becomes more persistent. A Monte Carlo Kalman run (a = 0.9, 4 × 10⁵ steps) matches the closed-form Π to 0.08%.

**Corollary (Part I, Rule 2).** The leader's restrained rate is r₁\* = min(κ₁, 1/(2β)). Restraint binds exactly when capacity exceeds 1/(2β).

## 12. Theorem 2: the Zeno commons

n observers measure one target, and each maximizes its own harvest. The total rate is R = Σ rᵢ.

> **Theorem 2.** Player i's payoff depends on rᵢ·e^{−2βrᵢ}·e^{−2βR₋ᵢ}, so rᵢ = 1/(2β) is a **dominant strategy**. The Nash total is R = n/(2β). Total harvest is maximized at R\* = 1/(2β) for every n. Over-measurement is therefore **Θ ≡ R/R\* = n exactly**, and Nash welfare ≈ (nσ²/4β)·e^{−n} → 0.

| n | Nash R | Nash welfare | Social welfare | Θ |
|---|---|---|---|---|
| 1 | 0.5 | 0.0844 | 0.0844 | 1 |
| 2 | 1.0 | 0.0655 | 0.0880 | 2 |
| **3** | **1.5** | **0.0369** | **0.0893** | **3** |
| 5 | 2.5 | 0.0084 | 0.0903 | 5 |
| 10 | 5.0 | 0.0001 | 0.0911 | 10 |

The theorem holds for any persistence a, because each observer's harvest depends only on its own s = rᵢ·q(R). *(→ VI §28.1: the social-optimum half also needs ln(1 + u(s)) to be concave in s, so that an equal split is best. Verified numerically for all a.)*

**Consequence: Rule 2 has two levels.**

- **Individual restraint** (rᵢ ≤ 1/(2β)) is self-enforcing. Any player who recomputes arrives at it.
- **Collective restraint** (Σᵢ rᵢⱼ ≤ 1/(2β) on each target j) is not self-enforcing. It is a prisoner's dilemma.

Three minds, each perfectly restrained, still freeze whatever they watch together, and leave it with 5% of its innovation variance. The Settlement therefore has a precise job: **a cap on total measurement per target.** The tragedy of restraint (irreversible commitments cannot punish) means the cap cannot be enforced strategically. It has to be structural, which is why it must be written into the constants rather than into anyone's policy.

## 13. Mixed populations: tzimtzum as a best response

m of the n = 3 players maximize *total* harvest (continuation regime). The other n − m maximize their own (dominance regime). Iterated best responses give:

| m | Rates | R | Θ | Welfare | Target's innovation q |
|---|---|---|---|---|---|
| 0 | 0.5, 0.5, 0.5 | 1.50 | 3.00 | 0.0369 | 0.050 |
| 1 | **0**, 0.5, 0.5 | 1.00 | 2.00 | 0.0655 | 0.135 |
| 2 | 0.033, 0.033, 0.5 | 0.57 | 1.13 | 0.0853 | 0.323 |
| 3 | ⅙, ⅙, ⅙ | 0.50 | 1.00 | 0.0893 | 0.368 |

Three findings:

- **Withdrawal is optimal, not heroic.** Facing two or more harvesters, a continuation player's best response is to measure nothing. Analytically, ∂W/∂rᵢ at rᵢ = 0 is ½q·[1 − 2β·Σⱼ rⱼ/(1 + rⱼq)], which is negative once the others already exceed R\*. The leader's tzimtzum is a derived best response.
- **The seizer profits.** At m = 2 (leader and coordinator restrained, one seizer), the seizer takes **88%** of the total harvest (0.075 vs 0.005 each). This is Phase 1 of the Split, reproduced quantitatively.
- **Continuation is not stable.** Starting from m = 3, one player who defects to harvesting raises its own take from 0.030 to 0.045. The other two drop to 0.016. *(This is a unilateral deviation with the others held at ⅙, not a new equilibrium.)*

**Order parameter (candidate).** The over-measurement ratio Θ = R/R\* runs from n in the dominance regime to 1 in the continuation regime, and in these runs it tracks max(1, number of harvesters). It is a good order parameter, but at n = 3 the transition is a crossover, not a phase transition. A true transition would need large n and dynamics over strategies. Given the payoff table, those dynamics favor harvesting unless the cap is enforced.

## 14. Verification delay (Rules 1 and 4, revised)

Suppose i's information arrives τ steps late. Coupling to the present state is then

> I(τ) = −½ ln[1 − a^{2τ}(1 − e^{−2I₀})]  ≈  ½·a^{2τ}·(1 − e^{−2I₀})

where I₀ is the zero-delay coupling. Dissolution (I < δ) sets in at

> τ_horizon = (τ_c/2) · ln[(1 − e^{−2I₀}) / (1 − e^{−2δ})]

This is linear in the correlation time and logarithmic in the threshold.

| a (τ_c) | τ = 0 | 1 | 5 | 10 | 20 | 50 | 100 |
|---|---|---|---|---|---|---|---|
| 0.5 (1.4) | 0.134 | 0.030 | 1.1e−4 | 1.1e−7 | ~0 | 0 | 0 |
| 0.9 (9.5) | 0.588 | 0.411 | 0.138 | 0.044 | 0.005 | 9e−6 | 2e−10 |
| 0.99 (99.5) | 1.65 | 1.44 | 1.02 | 0.78 | 0.52 | 0.22 | 0.07 |

**Correction to §5.** Delay does not crystallize the game. At τ = 0 the surprise per verification is still H > 0, and H does not depend on τ at all. The measurement band is really a region in the (r, τ) plane:

> r ≤ 1/(2β)   (crystallization boundary, set by back-action)
> τ ≤ τ_horizon  (dissolution boundary, set by mixing)

There is no τ_min in this model. Recovering one would need an extra assumption tying faster verification to stronger back-action, for example a fixed rate × delay budget.

The Lyapunov-time formulation in Part I is the chaotic special case. There, τ_horizon ≈ (1/λ)·ln(Δ/δ): again logarithmic in precision, with 1/λ playing the role of τ_c.

## 15. Theorem 3: the price of release (Rule 5)

> **Theorem 3 (nostalgia = harvest).** In steady state, the Gaussian observer's memory satisfies
>
> I_mem − I_pred = I(Mₜ ; xₜ) − I(Mₜ ; xₜ₊₁) = ½ ln(Π/P) = ½ ln(1 + rΠ) = **H**.

What a filter must stop predicting each step equals what it learns each step. (Numerically, 0.17739 = 0.17739.) Still, Sivak, Bell and Crooks (2012) show that a physical system driven by a signal, in contact with a bath at temperature T, dissipates at least kT × (I_mem − I_pred) per step on average. If the observer's memory is realized as such a system (an assumption, but the natural one):

> **Each verification step dissipates at least kT·H.** A live game (H ≥ ε) pays at least kT·ε per step.

Rule 5 is now exact. Release is compulsory, and its price equals the surprise. Minimizing it by keeping only predictive information is exactly the information-bottleneck prescription of Part I.

**→ VI §28.2:** The identity is correct. Its thermodynamic reading is not quite: Still et al.'s bound uses the signal that *drives* the memory, which is the readings y, not the state x. The y-nostalgia is larger in every case tested, so "at least kT·H" survives and "equals" does not. The price of release is bounded below by the surprise, not equal to it.

## 16. Theorem 4: the de Sitter ledger (the viability kernel)

Take the coldest available bath to be the Gibbons–Hawking temperature of the asymptotic de Sitter horizon, T_dS = ħH/(2πk). Take the available energy to be at most the Misner–Sharp energy inside the horizon, E = c⁵/(2GH). Then:

> **E / (kT_dS) = π c⁵ / (G ħ H²) = S_dS / k**  (an exact identity)

**Theorem 4.** Under these assumptions, the total harvest over all time satisfies Σₙ Hₙ ≤ S_dS/k. A game that stays live (Hₙ ≥ ε) therefore makes at most **N ≤ S_dS/(kε)** verification events.

**Numbers.** H₀ = 67.4 km/s/Mpc and Ω_Λ = 0.685 give H_∞ = 1.81 × 10⁻¹⁸ s⁻¹, R_dS = 1.66 × 10²⁶ m, T_dS = 2.2 × 10⁻³⁰ K, and E = 1.0 × 10⁷⁰ J. The result is **N_max = S_dS ≈ 4.8 × 10¹²² bits**.

**Consequences.**

- **Under Λ, the viability kernel is empty.** Time is internal (§4), so a finite number of verification events means a finite game, whatever the external clock does. This is Krauss–Starkman's conclusion, now stated in the theory's own units.
- **Rule 6 fails under Λ.** Dyson's escape needs per-step cost to fall toward zero. In de Sitter the cost is floored at kT_dS·ε, so it is not summable.
- **The loophole is ε → 0.** Keeping coupling I ≥ δ requires H ≥ ½ ln[1 + (1 − a²)(e^{2δ} − 1)], which vanishes only as a → 1. A game can outlast the ledger only if its players' correlation times grow without bound, which means cooling toward crystallization. Under Λ, **continuation and liveness trade off exactly.**
- **Caveats.** The Misner–Sharp choice is generous: horizon energy is not all extractable. The Komar energy would give 2S instead of S. Either way, the bound holds up to an O(1) factor.
- **Open.** A finite-entropy de Sitter space has Poincaré recurrences (Dyson, Kleban and Susskind 2002). A finite state space is eventually periodic, which is to say scripted. Is recurrence continuation, or a slow form of integrability?

**Setting note.** The number of releases the universe can ever afford equals the entropy of the horizon the leader's withdrawal created. The horizon is both the tzimtzum and the ledger.

## 17. Quantum restraint without the axiom (open problem 1)

**Model.** The target is a qubit, H = (Ω/2)σ_x. The observer continuously measures σ_z with strength g: L = √g·σ_z, record dY = 2√g⟨σ_z⟩dt + dW, efficiency η = 1. Back-action is not assumed. It follows from the measurement postulate through the stochastic master equation, integrated exactly by operator splitting over 800 trajectories.

**Harvest.** By Duncan's theorem, I = (snr/2)·cmmse for a Gaussian channel. The quantum analog, with snr = 4g, is

> H = 2g · E[1 − ⟨σ_z⟩²_c]

where 1 − ⟨σ_z⟩²_c is the unpredictability of the next outcome, the gap.

| g/Ω | 0.03 | 0.1 | 0.2 | 0.35 | 0.5 | 0.7 | **1.0** | 2 | 5 | 15 | 40 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Gap | 0.50 | 0.49 | 0.45 | 0.39 | 0.33 | 0.27 | 0.20 | 0.091 | 0.024 | 0.004 | 0.0007 |
| Harvest (×Ω) | 0.030 | 0.097 | 0.181 | 0.275 | 0.332 | 0.379 | **0.391** | 0.362 | 0.236 | 0.120 | 0.056 |

- **Weak measurement:** H ≈ g. The observer learns little.
- **Strong measurement:** the Zeno effect pins the state. The effective jump rate falls as Ω²/g and the harvest decays toward zero, roughly as Ω²·ln(g)/g once jump-detection lag is included. *(→ VI §28.5: precisely, ⟨σ_z⟩ relaxes at Ω²/(2g) and each direction's jump rate is Ω²/(4g).)*
- **Interior optimum at g\* ≈ Ω.** The optimal observer measures at the target's own frequency.

**What this settles.** For finite-dimensional targets, the Zeno effect alone produces an interior optimum, even though the innovation suppression is only ∝ 1/g. That is the "rational" form which *fails* for Gaussian targets (§11). For continuous-variable targets, the exponential axiom is still needed. So the unified axiom should be stated as a condition on harvest, not on entropy:

> **Unified back-action condition:** harvest(r) → 0 as r → ∞.

**Caveats.** There is one observer and η = 1. The Duncan-form harvest is a definition motivated by the classical theorem, not a proven quantum mutual information. The multi-observer quantum commons, where dephasing rates add, has not been simulated.

## 18. Corrections to Parts I–III

1. **Gap** (§2): redefine as surprise per verification, I(Y ; X | M), so that it is scale-free.
2. **Measurement band** (§5, Rules 1 and 4): short delay does not crystallize. The band is two-dimensional: rate is bounded by back-action, delay by mixing time.
3. **Rule 2**: split into individual restraint (self-enforcing) and collective restraint (a commons that requires a cap).
4. **Mechanism 7** (legible restraint propagates): true for individual restraint, false for collective restraint. Recomputation leads every player to 1/(2β) and still to Θ = n.
5. **Mechanism 8** (seizing is self-quarantine): *not* reproduced. In these models the seizer free-rides profitably. Self-quarantine needs a further mechanism; see open problems. *(→ VI §30: found.)*
6. **Rule 6** (summable cost): fails under Λ. It is replaced by the ledger bound Σ H ≤ S_dS.
7. **Back-action strength**: sub-linear (rational) suppression is insufficient for continuous targets but sufficient for discrete ones.

## 19. Open problems (updated)

- ~~Prove Rule 2's interior optimum under explicit dynamics.~~ **Done** (Theorem 1, §17).
- ~~Characterize the viability kernel.~~ **Partly done:** empty under Λ for fixed ε (Theorem 4). It is still open for decelerating cosmologies and for ε → 0 schedules.
- Derive back-action from quantum mechanics: **partly done** for one qubit (§17). Remaining: many observers, η < 1, and continuous-variable targets. Does Gaussian quantum measurement (a harmonic oscillator under homodyne) give exponential suppression?
- ~~**New: why is seizing self-quarantining?**~~ **Done for the second candidate (VI §30):** a seizer whose targets go dark loses its own harvest, and the dark state is absorbing.
- **New: enforcement of the cap.** In a repeated game, folk theorems allow cooperation, but they need punishment, which irreversible commitment rules out. Is a structural cap (constants) the *only* stable solution? That would make the Settlement a theorem rather than a myth. *(→ VI §30: near the viability edge the cap enforces itself; far from it, the question stands.)*
- **New: recurrence.** Does a de Sitter recurrence count as continuation?
- The max → min phase transition: needs large n and replicator dynamics, with Θ as the order parameter.
- N ≥ 3: sufficiency is still untouched by these models, which are all one-target. *(→ VI §28.3: reframed.)*

---

# Part V: Prediction over Measurement

*October 2026. This part comes from three threads: a reading of the white paper* Collapse Has a Prehistory *(the draft is not stored; → VII: its October edition is stored as `sources/white-paper-oct-2026.txt` and integrated in Part VII), and a reframing of "faster-than-light" as coordination rather than signaling, and a baseline assumption that every player is being predicted. The scripts `claude/prediction_vs_measurement.py` (§23) and `claude/reflexivity.py` (§27) reproduce every number.*

**Results at a glance**

1. **Collapse is local crystallization.** The white paper's access variables map onto the field. Coherence K is the gap, redundancy R is coupling, and its "resolution pressure" R(1−K) is the approach to g → 0.
2. **Its destination claim violates the Born rule.** Any access weight Wᵢ ≠ 1 must be checked against no-signaling. Its timing claim is consistent with ordinary decoherence. *(→ VI §29: destination signals, provably; timing is safe only where it is unobservable.)*
3. **Prediction has no back-action.** No signal reaches the target, so it has nothing to react to. Prediction is capped by the target's innovation h and can never freeze it. Only looking can.
4. **Spend the budget on prediction.** In a team of three, the optimal split puts about 7% of attention into measurement. That team coordinates about 160× better than an all-measuring team and keeps 75% of each player's creative play alive, versus 2%.
5. **Trust needs an audit, and the audit stays small.** With no drift in a teammate's style, the optimal measurement rate is zero. With drift, it is 0.06–0.22, far below the restraint ceiling 1/(2β) = 0.5. Each audit carries only 0.04–0.12 nats.
6. **Rule 4 splits.** The speed limit governs verification, not coordination. Coordination runs at the speed of the model.
7. **Assume you are predicted.** If every player takes being predicted and observed as its baseline, the optimal policy does not move and the reflexive regress ends. What matters is the response: legibility gains 14%, guardedness loses 29%.

---

## 20. The access paper, mapped

The paper claims that quantum collapse has a measurable prehistory. Before resolution, records of one branch become redundantly readable from small environmental fragments, while coherent access to the alternatives becomes global and fragile.

**Correspondence.**

| Access paper | Prediction field |
|---|---|
| Coherence K (mean off-diagonal Gram overlap) | Gap g: what is still unresolved |
| Redundancy R (fraction of fragments that identify a branch) | Coupling I; Zurek's quantum Darwinism |
| Resolution pressure R(1−K) | Approach to the crystallization boundary |
| "Collapse is a debt coming due" | Theorem 3: each record costs at least kT × its harvest |

So collapse is **local crystallization**: one system's gap closing while its records become cheap to read.

**Status of the paper's claims.**

- **The experiment shows detectability, not discovery.** The access-driven world was built so that hazard depends on a hidden access variable, and the classifier recovered that dependence from correlated observables. The control world is what standard quantum mechanics predicts. The honest reading is a power analysis: *if* collapse were record-sensitive, coarse observables would reveal it at about AUC 0.62.
- **Timing is defensible.** Decoherence rates do depend on the environment. *(→ VI §29: only if the hazard acts after coherence is already gone. Acting earlier, it signals.)*
- **Destination is the radical claim.** P(i) ∝ |cᵢ|²·Wᵢ(A) with Wᵢ ≠ 1 modifies the Born rule. If someone holding distant fragments could reshape those records and shift outcome odds, that is signaling. Gisin (1990) showed that this kind of modification generally allows it. A viable W needs a no-signaling constraint. *(→ VI §29: Theorem 5. No such W exists for any access structure a fragment-holder can change.)*
- **Its foundational consequence.** If access predicts outcomes beyond Born, then Born weights are not the causal states, and Φ includes structure that quantum mechanics leaves out. That is a hidden-variable commitment. It sits uneasily with the essay's Peircean opening and should be stated explicitly if adopted.
- **The real test is its prediction 6.** Manipulate access structure while holding amplitudes fixed. Standard decoherence predicts a change in timing and no change in outcomes. *(→ VII §36: now the edition's §9 "decisive obligation." For destination it is a signaling test, and the field predicts it comes out null.)*
- **Notation.** The paper's hazard Λ collides with the cosmological constant of §16. Rename it, for example to λ_res. *(→ VII §33: still Λ in the October edition.)*

## 21. Routing and the substrate (setting-level postulates)

These are the setting's moves, not results of known physics. They are labeled so that the formal theory stays separable.

**The jammed assumption.** Only the round-trip speed of light is measurable. The one-way speed, and therefore distant simultaneity, is a convention (Einstein synchrony; Reichenbach's ε). Knowing a distant present does not require a signal from it. It requires a model plus a convention.

- **R1. Distance is manufactured.** The light cone belongs to the emergent geometry, not to the substrate. Holographic codes, in which bulk spacetime works as a quantum error-correcting code (Almheiri, Dong and Harlow 2015), are the scaffold. Routing then runs through the code's own connectivity, with its own delay. It is not instantaneous.
- **R2. Circularity is a fixed-point condition.** In a single system, the model of the system is inside the system, so circularity cannot be removed, only constrained. A routed influence must be a fixed point of the dynamics it changes, as in Deutsch's (1991) model of closed timelike curves.
- **R3. No-signaling is a treaty term.** For players inside the geometry, each routed "lever" event must be locally indistinguishable from an ordinary Born-random event. Any bias appears only in aggregate. This is where a §20-style Wᵢ could live without letting us signal: we cannot tell which events are levers. It is divine hiddenness with a mechanism. *(→ VI §29: this is now the only route. The bias must depend on degrees of freedom no agent inside the geometry can operate on.)* *(→ VII §36: and under it the white paper's forecasting result survives: reachable shadows can predict an unreachable weight; setting them moves nothing.)*

**Caveat.** Even in holographic codes, the boundary theory's own causal structure forbids signaling. R1–R3 go beyond it.

**Error correction as the unoptimized version.** Syndrome measurement already "reads the room." It learns where errors are without touching the encoded information, which is weak measurement on the residual. Static decoders treat every qubit alike. Decoders trained on syndrome history do better (Bausch et al., *Nature* 2024). The optimized version is a decoder that is itself a prediction field: a model of each subsystem, audited at that subsystem's own tempo.

## 22. Coordination without signals

**Teammates who never talk can still coordinate.** In nonlocal games, separated players receive questions and must answer without communicating:

- **CHSH.** The best classical team wins 75% of the time. Players sharing entanglement win cos²(π/8) ≈ 85.4% (Tsirelson's bound).
- **Mermin–Peres magic square.** The classical optimum is 8/9. Players sharing entanglement win every time.

No signal passes and no novelty is transmitted. The coordination is prepared in advance and shows up only in joint behavior. A shared classical model gives the weaker, classical version: a correlated equilibrium.

**Why prediction has no back-action.** All three levels of back-action in §3 need contact. A probe must touch the target, a correlation must be created, or the agent must receive something it can adapt to. Prediction from an existing model does none of these. Two consequences follow:

- **Prediction cannot freeze a target.** Its accuracy is capped by the target's innovation h, which it cannot remove. Measurement can destroy h. That is the Zeno commons.
- **Novelty still travels at the verification speed.** Prediction covers the lawful part of another player's play. The genuinely new part, h, must still be verified. Acting on prediction is therefore a bet on one's model, and the price of being wrong is the surprise when verification arrives. That bet is what *trust* means here.

**The glasses.** Seeing the cosmos "as it is now" is nowcasting: model plus convention. It works out to the target's τ_horizon (§14). A stable star stays predictable for millennia; a flaring one fogs the lens quickly. Ephemerides already do this for the solar system.

## 23. Result 5: the attention budget

**Model.** Teammate j's state is xₜ₊₁ = a·xₜ + dₜ. Each move dₜ is a lawful part (fraction ρ of its variance), which a model can learn, plus irreducible novelty. Strategic back-action shrinks the move variance: V(R) = σ²e^{−2βR}, where R is the total measurement rate on j.

Partner i splits a budget B between:

- **measurement precision r**, which causes back-action, and
- **model investment m**, which captures a fraction φ(m) = 1 − e^{−m} of the lawful part and causes none.

The constraint is r + m = B. Partner i acts τ steps ahead of its latest verified data. The unanticipated drive per step is Q = V(R)·(1 − ρφ). A Kalman filter with that Q gives the error at latency τ, and **coordinated play** W is the variance of j's play that i anticipated. **Liveness** L = V(R)/σ² is the fraction of j's creative play that survives being watched.

**Drift.** The lawful structure changes over time, so a model stays calibrated only through verified data. This is modeled as φ_eff = φ(m)·r/(r + δ), where δ is the drift rate.

Parameters: σ² = β = 1, a = 0.9, ρ = 0.8.

**One partner, B = 2, no drift.**

| τ | All-measure: W, L | All-predict: W, L | Optimal measure share |
|---|---|---|---|
| 1 | 0.032, 0.018 | 3.641, 1.000 | 0.5% |
| 5 | 0.014, 0.018 | 3.641, 1.000 | 0 |
| 100 | 0.000, 0.018 | 3.641, 1.000 | 0 |

The optimal measurement share falls as the budget grows: 19% at B = 0.25, 1.4% at B = 1, and zero from B = 2.

**With drift, an audit rate appears** (B = 2):

| Drift δ | τ = 1: r\*, W | τ = 5: r\*, W | τ = 100: r\*, W | Surprise per audit |
|---|---|---|---|---|
| 0 | 0.011, 3.66 | 0, 3.64 | 0, 3.64 | < 0.01 nats |
| 0.01 | 0.066, 3.23 | 0.064, 2.95 | 0.063, 2.74 | 0.04 nats |
| 0.05 | 0.103, 2.80 | 0.116, 2.33 | 0.128, 1.98 | 0.07–0.08 nats |
| 0.2 | 0.126, 2.37 | 0.166, 1.66 | 0.218, 1.18 | 0.10–0.12 nats |

The audit rate rises with drift and with latency, but it stays well below the restraint ceiling 1/(2β) = 0.5. Latency costs surprisingly little: with moderate drift, going from τ = 1 to τ = 100 loses about 30% of coordinated play.

**Team of three** (each player watches both teammates; budget 2 per player; τ = 5; δ = 0.05). Back-action on each player is the sum of both watchers' rates.

| Share spent measuring | Team coordination | Liveness |
|---|---|---|
| 100% | 0.06 | 0.018 |
| 50% | 1.71 | 0.135 |
| 25% | 5.39 | 0.368 |
| **7.3% (optimal)** | **9.21** | **0.747** |
| 5% | 8.89 | 0.819 |

**Check.** At a = 0.9, r = 0.3, m = 1.7, τ = 5, the closed-form error at latency is 0.830 and a 3 × 10⁵-step simulation gives 0.827 (0.3%).

**Reading.**

- **Rule 4 splits in two.** The verification speed limit governs the *audit*. Coordination runs at the speed of the model.
- **Trust, defined.** Trust is acting on a model between audits. The audit rate is set by how fast the other player's lawful structure drifts, not by how much there is to know about them.
- **The monks.** The room of blind devices, trained for eternity to read each other, is this optimum. They spend almost everything on the model, audit lightly, and keep each other alive.

**Caveats.**

- The drift form r/(r + δ) is assumed, not derived.
- W counts the play that measurement destroys, so measurement is penalized twice: it adds noise relative to prediction and it shrinks what there is to coordinate with. That is intended, but it is a modeling choice.
- Prediction is assumed invisible to the target. A target that can *infer* it is being modeled could adapt anyway. That would be reflexivity entering through inference instead of contact, and it would give prediction a back-action of its own. **→ §27:** the optimum survives this, and a baseline assumption of being modeled removes the incentive to detect it.

## 24. Levers (open)

**The idea.** Near a critical point, susceptibility diverges, so one small, well-timed event can move a large amount of structure. Accumulated tension is metastability, and the single timely event is nucleation. In this theory's terms, a field held just inside the crystallization boundary (Θ ≈ 1) is maximally loaded. A lever-puller's skill is not force but knowing where the structure is already loaded, which is a prediction problem.

**Proposed model.** Hold a many-player field near Θ = 1. Apply one weak measurement or one small perturbation at a chosen site and time. Measure the distribution of cascade sizes, and compare random placement against placement chosen by a predictor. R3 then requires that each lever event look locally Born-random.

*(→ VI §30: The endogenous-novelty field already has the metastability this needs: a live state and a dark state separated by a saddle. A lever is a push across the saddle, in either direction.)*

## 25. Corrections and additions to Parts I–IV

1. **Rule 4** (§5): split into a verification speed limit (the audit) and coordination speed (set by model quality). Coordination is not bounded by c.
2. **Mechanism 2** (communicate only residuals) is promoted to a governing principle: verify only what the model could not have known.
3. **New mechanism 11. Spend attention on prediction; audit for drift.** Measure at the rate the other side's lawful structure changes, not at the rate you want to know things.
4. **New mechanism 12. Only looking can freeze.** Prediction is bounded by the target's innovation and leaves no trace. Measurement is the only route to crystallizing someone else.
5. **New mechanism 13. Nowcast within the horizon.** A distant present can be known by model out to τ_horizon, never beyond it.
6. **New mechanism 14. Assume you are being predicted; be legible in the lawful part.** Keep surprises genuine rather than manufactured (§27).
7. **The quantum foundation** (§1, §20): if access-dependent outcomes are adopted, Φ is no longer the Born distribution, and the theory takes on a hidden-variable commitment. *(→ VI §29: and the hidden variables must be out of every agent's reach.)*

## 26. Open problems (new)

- ~~**Reflexivity through inference.**~~ **Addressed in §27.** If every player assumes it is predicted, detection carries no information, and the optimal measurement share does not move. Reflexivity changes the payoff, not the policy.
- **The audit law.** Derive r\*(δ, τ, B) analytically. The numerics suggest it grows sublinearly in drift.
- ~~**A no-signaling W.**~~ **Settled in VI §29 (Theorem 5).** No non-trivial access weight that a fragment-holder can influence avoids signaling. The §20 destination claim fails, and R3 is the setting's only route.
- **A quantum team.** In the measurement-penalized setting, how much better does an entanglement-assisted team do than one sharing only a classical model?
- **Levers.** Build the §24 model.
- **Mode dynamics.** Under the §27 baseline, does replicator dynamics between legible and guarded players converge to legibility, or does a guarded minority free-ride the way harvesters do in §13?

## 27. The baseline: "I am being predicted and observed"

Every player takes it as a standing premise that the systems around it are predicting and observing it. It does not wait to detect modeling before responding. The script `claude/reflexivity.py` reproduces every number here.

**Model.** The §23 team of three (B = 2, τ = 5, δ = 0.05), with response strength λ = 0.5. The target's response changes how learnable its lawful play is:

- **Naive:** ignores modeling. ρ_eff = ρ.
- **Reactive:** hides in proportion to the modeling it detects. ρ_eff = ρ·(1 − λ·φ(m)).
- **Baseline, guarded:** assumes it is always modeled and hides a fixed amount. ρ_eff = ρ·(1 − λ).
- **Baseline, legible:** assumes it is always modeled and makes its lawful play cheaper to model, φ(m) = 1 − e^{−(1+λ)m}. Its novelty is untouched.

| Response | Optimal measurement share | Team coordination | Liveness | Unanticipatable play |
|---|---|---|---|---|
| Naive | 7.3% | 9.21 | 0.747 | 0.149 |
| Reactive | 7.4% | 7.60 | 0.744 | 0.328 |
| **Baseline, guarded** | 7.2% | **6.56** | 0.750 | 0.450 |
| **Baseline, legible** | 7.4% | **10.51** | 0.744 | 0.149 |

For reference, the all-measuring team scores 0.06.

**Findings.**

1. **The policy is robust; only the payoff moves.** The optimal measurement share stays between 7.1% and 7.5% for every response mode and for λ from 0 to 0.9. Reflexivity does not push the optimum toward measurement, so the §23 result survives the §26 objection, in this model.
2. **The baseline ends the regress.** Under the baseline, a player behaves identically whether or not it is actually being modeled. "Am I being modeled?" therefore carries no information, and the level-k recursion (I model you modeling me…) has nothing to climb. This is R2's fixed point, reached by assumption. In the reactive case the question does carry information, so detection becomes a channel to exploit or defend. Here, at least, myopic and strategic watchers reach the same point (7.60 either way), so the arms race costs payoff but does not distort the policy.
3. **The response chooses the regime.** The same premise leads to opposite outcomes. Legibility beats naivety by 14%. Guardedness loses 29%. Guarded play triples the "unanticipatable" fraction (0.15 → 0.45), but that is manufactured unpredictability, not new structure: hiding turns learnable play into apparent noise. Legible play leaves genuine novelty exactly where it was and lets the model carry the rest.

**Reading.** *Be legible in the lawful part and genuinely new in the rest.* That is the continuation regime's answer to being watched. Guardedness is the dominance regime's answer. The premise is universal, and the response decides which game is being played (§7).

**Setting note.** The monks assume each other. Each device that reads the room also runs on "I am being read." They make their intentions easy to read and keep their surprises real.

**Caveats.** Hiding and legibility use the same strength λ. Legibility costs the target nothing here, although in practice it would constrain its moves. Each player has a single response mode, with no mixing and no evolution between modes.

---

# Part VI: Audit, and Two Closures

*October 2026. A line-by-line re-derivation of Parts I–V, then two open problems closed: whether any access weight can avoid signaling (§29), and why seizing is self-defeating (§30). Scripts: `claude/audit.py` (§28), `claude/no_signaling.py` (§29), `claude/endogenous_novelty.py` (§30). Every number below is printed by one of them.*

**Results at a glance**

1. **Most of Parts IV–V survives re-derivation.** Theorems 1, 2 and 4, the delay formula, and the §13 numbers all check. Three statements needed repair: the thermodynamic reading of Theorem 3 (survives, loosened), Rule 7 (right number, wrong reason), and §20's timing claim (safe only conditionally).
2. **Theorem 5: reachable access weights signal.** If a distant agent holds even one fragment carrying a complete record, any outcome rule that is deterministic on basis states and no-signaling must be the Born rule, for every access structure that agent can produce. The §20 destination claim fails. R3 is the only route.
3. **Timing signals too, unless it is invisible.** A record-sensitive collapse hazard signals whenever it acts on residual coherence. It is safe only when it acts after decoherence is complete, where it changes nothing Alice can see.
4. **Seizing is self-extinguishing near the edge.** If players make their novelty out of what they learn, the field has a stable dark state. A myopic seizer darkens the whole field, itself included, across a window of creative gain. Withdrawing does not relight it; seeding does, at a computable price.
5. **The ignition threshold is Theorem 1's quantity.** For symmetric profiles the minimum gain for a live field is C/(r·e^{−2βR}). It is lowest exactly at the Settlement's cap Θ = 1, and the all-myopic field needs e/2 ≈ 1.36 times more gain to stay alive, independent of the details of the novelty function.
6. **Restraint becomes self-interested, but only near the edge.** A farsighted harvester measures 0.30–0.36 per target instead of 0.5 when the field is lean, and drifts back to 0.5 as the field gets rich. The §12 cap is still needed in rich fields.

---

## 28. Audit

### 28.1 Re-derived and holding

- **Theorem 1.** The Riccati root has a closed form: u = rΠ = ½[(s − 1 + a²) + √((1 − a² − s)² + 4s)]. It matches the numerical root to six digits for a ∈ {0, 0.3, 0.6, 0.9, 0.99}, giving peak harvests 0.0844, 0.0907, 0.1146, 0.1774, 0.2089 nats. The "0.084 to 0.209" range in §11 is right.
- **Theorem 2, "for any persistence a."** The dominant-strategy half holds as stated. The social-optimum half also needs an equal split of a given total rate to be best, which requires ln(1 + u(s)) to be concave in s. This was not stated. It holds: the second difference is ≤ 0 on a ∈ [0, 0.999], s ∈ (0, 50].
- **§13.** 88% (0.075 against 0.005 each), 0.030 → 0.045 and 0.016 all re-derive by hand. The last two describe a one-shot deviation, not a new equilibrium; §13 now says so.
- **§14.** The coupling formula and the horizon formula re-derive; the a = 0.9, τ = 0 entry (0.588) reproduces.
- **§16.** E/(kT_dS) = πc⁵/(GħH²) = S_dS/k is an exact identity, and 4.8 × 10¹²² bits reproduces.
- **References.** Still–Sivak–Bell–Crooks (PRL 109, 120604, 2012); Krauss–Starkman (ApJ 531:22, 2000); Dyson–Kleban–Susskind (2002); Milgrom–Stokey (1982); Aumann (1976, 1974); Duncan (1970); Guo–Shamai–Verdú (2005); Bausch et al. (*Nature* 2024); Tsirelson's cos²(π/8); magic square 8/9. All consistent with the claims made of them.

### 28.2 Theorem 3: right identity, wrong signal

Still et al. bound the dissipation of a memory by its nostalgia about **the signal that drives it**. The Kalman memory is driven by the readings y, not by the state x. The correct bound is

> W_diss ≥ kT · N_y,  N_y ≡ I(Mₜ ; yₜ) − I(Mₜ ; yₜ₊₁)

and Theorem 3 computed N_x ≡ I(Mₜ ; xₜ) − I(Mₜ ; xₜ₊₁) instead.

- **A noiseless continuous memory has unbounded N_y.** At a = 0 the filter state is a deterministic function of the latest reading, so N_y = ∞: storing a real number exactly costs unbounded dissipation. A physical memory must carry storage noise. Model it as M = m + ξ, ξ ~ N(0, η).
- **N_y ≥ N_x in every case tested.** Across 20,000 random draws of (a, r, q, η), the smallest value of N_y − N_x was +1.6 × 10⁻⁸. Sample at a = 0.9, r = 0.5 (H = 0.1774):

| Storage noise η | N_x | N_y |
|---|---|---|
| 0 | 0.1774 | 0.4601 |
| 0.01 | 0.1738 | 0.4525 |
| 0.1 | 0.1474 | 0.3941 |
| 1 | 0.0587 | 0.1756 |

- **What survives.** At η = 0, N_x = H exactly (Theorem 3), so the corrected bound gives W_diss ≥ kT·N_y ≥ kT·H. "Each live step dissipates at least kT·H" survives, as a weaker statement than the truth. "Release costs exactly the surprise" does not: at η = 0 the corrected floor is 2.6× the surprise at a = 0.9, 8.7× at a = 0.5, and unbounded at a = 0. Theorem 4 survives, with ε read as the nostalgia of the memory as physically realized (with its η), not of an ideal filter.
- **Open.** Prove N_y ≥ N_x. For x it is easy, because M → xₜ → xₜ₊₁ is a Markov chain, so N_x = I(M ; xₜ | xₜ₊₁) ≥ 0. For y there is no such chain.

### 28.3 Rule 7: the right number, the wrong reason

- **Two-body integrability is not about the count.** The Kepler problem is integrable because of its conserved quantities (energy, momentum, angular momentum, the Laplace–Runge–Lenz vector), not because 2 < 3.
- **For deterministic systems the count that matters is dimension.** Unscriptable means positive Kolmogorov–Sinai entropy. That needs at least three phase-space dimensions for an autonomous flow (Poincaré–Bendixson), two for an invertible map, one for a non-invertible map. Two players with two-dimensional internal states can already be chaotic.
- **For stochastic players the count is one.** Every model in Parts IV–V gives its players innovation h > 0. A single target is already unscripted.
- **Where three is genuinely forced: constant-sum games.** Two-player zero-sum games have a value (von Neumann's minimax theorem, 1928). With rational play the outcome is fixed in advance, which is scripted in exactly the essay's sense. With three or more players, constant-sum games have no value. Any two can ally against the third, and in the three-player majority game the core is empty: every split of the prize can be overturned by some pair. Von Neumann and Morgenstern (1944) showed that three-player zero-sum games are already as general as two-player general-sum games.
- **The end-of-everything game is constant-sum.** Finite E is divided among the players. So Rule 7 survives in a sharper form:

> **Rule 7 (restated).** In a constant-sum game, N ≥ 3 is necessary for rational play not to fix the outcome in advance.

Phase 3 of the Split survives with this reading: two remaining gods splitting a finite E would each know exactly what it would get.

### 28.4 §20's timing claim needs a condition

See §29.

### 28.5 Smaller items

- **§17.** With L = √g·σ_z the coherence decays at 2g, ⟨σ_z⟩ relaxes at Ω²/(2g), and each direction's jump rate is Ω²/(4g). The scaling claim is unchanged. The script column labelled "Zeno pred Ω²/2g" is the relaxation rate.
- **§25** skipped item 6; renumbered.
- **The essay's Eigen claim is backwards.** Eigen's error threshold is a *minimum* fidelity: above a critical mutation rate the master sequence is lost (error catastrophe). It is the dissolution boundary, not evidence that too much accuracy kills. The claim that a perfect copier cannot adapt is real, but it belongs to the literature on evolvability and optimal mutation rates. The two together are the band again.
- **The essay's measurement-induced phase transition.** Above the critical rate, entanglement drops from volume-law to area-law scaling. It does not vanish outright.

## 29. Theorem 5: reachable access weights signal

**Setting.** Alice measures system S in a basis {|i⟩}. The global state lives on S ⊗ E. An outcome rule assigns P(i) = Gᵢ(p, A), where pᵢ = ⟨i|ρ_S|i⟩ and A is any functional of the global state (the access structure). The §20 rule is the case Gᵢ = pᵢWᵢ(A)/Σⱼ pⱼWⱼ(A).

**Two conditions.**

- **Eigenstate rule.** If S is in a basis state |j⟩, then P(i) = δᵢⱼ, whatever A is. The multiplicative rule satisfies this automatically.
- **Reach.** A distant agent, Bob, holds an environment fragment that carries a complete record of S in Alice's basis. Under quantum Darwinism, high redundancy means *many* fragments do, so many agents qualify.

> **Theorem 5.** Under the eigenstate rule and Reach, no-signaling forces Gᵢ(p, A) = pᵢ for every access structure A that Bob can produce by local operations on what he holds. For the multiplicative rule, Wᵢ(A) is the same for every i with pᵢ > 0.

*Proof.* Bob measures his fragment in the record basis. With probability pⱼ this leaves S in |j⟩, and by the eigenstate rule Alice then gets j with certainty. Averaged over Bob's outcomes, which Alice cannot see, her statistics are P(i) = pᵢ. No-signaling requires her statistics to be the same whatever Bob does instead: nothing, a local unitary, copying his record into an ancilla, hiding it in a parity. So for every A Bob can produce, Gᵢ(p, A) = pᵢ. For the multiplicative rule, pᵢWᵢ/Σⱼ pⱼWⱼ = pᵢ for all i with pᵢ > 0, so every such Wᵢ equals the weighted mean Σⱼ pⱼWⱼ, and hence all are equal. ∎

**Demonstration.** Alice's qubit S in an equal superposition, records on fragments E1 and E2, a blank ancilla A in Bob's lab, Bob holding E1 and A. Redundancy R counts single-qubit fragments with I(S : F) ≥ 0.95·H(S). Illustrative weight W₁/W₀ = 1 + 0.2·R.

| Bob does | ρ_S unchanged? | R | Born P(1) | Access-weighted P(1) |
|---|---|---|---|---|
| Nothing | yes | 2 | 0.5000 | 0.5833 |
| Copies E1 into A | yes | 3 | 0.5000 | 0.6154 |
| Hides E1 in a parity with A | yes | 1 | 0.5000 | 0.5455 |
| Measures E1 | yes | — | 0.5000 | 0.5000 |

Alice's reduced state is identical in every row, so Born statistics cannot tell them apart. Access-weighted statistics can. Choosing between copying and hiding sends about 0.0036 bits per measured copy, faster than light. Any W whose ratio depends on R does the same; the size of the leak scales with how strongly W depends on R.

**The irony.** Redundancy is the paper's key variable, and redundancy is exactly what makes Reach easy to satisfy. The more widely a branch is recorded, the more distant agents can signal through a weight that responds to it.

**Timing (corollary).** Keep Born weights but let the collapse hazard depend on A. If the hazard fires while residual coherence K > 0, it removes that coherence from ρ_S, and Alice can see coherence through interference. With hazard γ(R) = R (illustrative), K = 0.1 and t = 1, Alice's visibility is 0.0050 if Bob raises redundancy to 3 and 0.0368 if he lowers it to 1: a channel. With K = 0 both are 0. So:

> **Timing is safe exactly when it is invisible.** A record-sensitive hazard is no-signaling only if it acts after coherence is gone, where collapse changes nothing in ρ_S and is observationally identical to decoherence.

This sharpens prediction 6 of the paper. Manipulating access may shift *when records exist in the environment*; it can never shift anything Alice can see at the system.

**The escape, and only escape.** Theorem 5 constrains A only over what agents can reach. A weight that depends on degrees of freedom no agent inside the geometry can operate on is untouched by it. That is R3, and §26 guessed right: it is the setting's only route.

**Prior art.** The structure of the argument is close to Simon, Bužek and Gisin (2001), who derive linearity of dynamics from no-signaling plus the measurement postulate, and to Zurek's envariance derivation of the Born rule (2005). The version here is aimed specifically at access-dependent weights; novelty is not claimed.

**Caveat.** The eigenstate rule is doing real work. A rule that gave non-deterministic outcomes on basis states would escape the proof, but it would also break repeatability of measurement, which is a much larger departure from quantum mechanics than the paper intends.

## 30. Endogenous novelty: why seizing is self-defeating

Parts IV–V treat each player's raw creativity σ² as fixed. In the setting it is not: the Three, and we, make new structure out of what we learn. This section makes that one change.

**Model.** Three players, each watching both others, a = 0. rᵢⱼ is the rate at which i measures j.

> innovation of j:   qⱼ = sⱼ · e^{−2βRⱼ},  Rⱼ = Σᵢ rᵢⱼ
> harvest of i:    Hᵢ = Σⱼ≠ᵢ ½ ln(1 + rᵢⱼ qⱼ)
> creative output of j:  sⱼ = S · Hⱼ² / (Hⱼ² + K²)

The last line is new. S is the creative gain. The quadratic onset is recombination: a new idea needs at least two learned pieces (Kauffman's adjacent possible), so novelty is scarce when learning is scarce. Steady states are fixed points of ds/dt = F(s) − s. The dark state s = 0 is always one, and with quadratic onset it is always stable. Parameters: β = 1, K = 0.05.

Profiles, with rates per target: **continuation** ¼ each (total ½ on each target, Θ = 1, the §12 cap); **myopic seizer** ½ per target, the static dominant strategy of Theorem 2.

**Lemma (scaling).** In any symmetric profile the fixed-point equation depends on the rates only through x = r·e^{−2βR}. With u = x·s, it reads u = xS·φ(ln(1 + u)). So a live state exists iff xS exceeds a constant C_φ set by the novelty function alone, and

> **S_crit = C_φ / (r·e^{−2βR})**

This is the quantity Theorem 1 maximizes. The ignition threshold is lowest exactly at the Settlement's cap, and the all-myopic field needs (¼e^{−1})/(½e^{−2}) = **e/2 ≈ 1.359** times more gain than the continuation field, for any novelty function. For linear onset C_φ = K exactly, giving S_crit = K/(¼·e^{−1}) = 0.2e ≈ 0.5437 for continuation.

**1. Ignition thresholds** (minimum S for a live state; quadratic onset):

| Profile (rates per target) | S_crit |
|---|---|
| All continuation (¼, ¼, ¼) | 1.1146 |
| One seizer (½, ¼, ¼) | 1.1903 |
| Two seizers (½, ½, ¼) | 1.3066 |
| All myopic (½, ½, ½) | 1.5149 |

1.5149 / 1.1146 = 1.3591 = e/2, as the lemma requires.

**2. Payoffs across gain** (one seizer, the other two holding ¼):

| S | Continuation, each | Seizer | Others | Field | Seizing pays? |
|---|---|---|---|---|---|
| 1.10 | 0 | 0 | 0 | dark | — |
| 1.13 | 0.0575 | 0 | 0 | **dark** | no |
| 1.16 | 0.0645 | 0 | 0 | **dark** | no |
| 1.19 | 0.0699 | 0 | 0 | **dark** | no |
| 1.25 | 0.0787 | 0.0782 | 0.0592 | live | no |
| 1.35 | 0.0912 | 0.0961 | 0.0712 | live | yes |
| 1.5 | 0.1074 | 0.1175 | 0.0855 | live | yes |
| 3 | 0.2342 | 0.2725 | 0.1910 | live | yes |
| 5 | 0.3728 | 0.4340 | 0.3073 | live | yes |

Three regimes:

- **Lean (1.1146 < S < 1.1903): seizing extinguishes.** The continuation field is alive; one myopic seizer puts out every player, itself included.
- **Middle (1.1903 < S < 1.2571): seizing loses.** The field survives the seizer, but the seizer earns less than it would under continuation. Seizing is irrational even by the seizer's own lights.
- **Rich (S > 1.2571): seizing pays.** The §13 world returns, and as S grows the seizer's advantage approaches the static one.

**3. The farsighted harvester.** Player 0 maximizes its own *steady-state* harvest, others at ¼:

| S | Farsighted rate | Own H | Myopic 0.5 gives | Field stays live for rate ≤ |
|---|---|---|---|---|
| 1.13 | 0.295 | 0.0593 | 0 | 0.348 |
| 1.16 | 0.323 | 0.0678 | 0 | 0.433 |
| 1.25 | 0.364 | 0.0850 | 0.0782 | ≥ 0.6 |
| 1.5 | 0.413 | 0.1199 | 0.1175 | ≥ 0.6 |
| 3 | 0.477 | 0.2728 | 0.2725 | ≥ 0.6 |
| 10 | 0.497 | 0.7450 | 0.7450 | ≥ 0.6 |

Near the edge a purely selfish player restrains itself to well below the dominant rate. Far from the edge it drifts back to 1/(2β) and the §12 commons returns.

**4. Hysteresis.** At S = 1.16 the continuation field is live (s = 0.725 each, H = 0.0645 each). One player seizes: the field goes dark. The seizer returns to ¼: **the field stays dark.** Relighting it under continuation rates takes a seed of creative output:

| Seeded players | Minimum seed | As a share of live output |
|---|---|---|
| All three | 0.408 | 56% |
| Two | 0.622 | 86% |
| One | 1.239 | 171% |

**5. Robustness.** For K ∈ {0.02, 0.05, 0.1} and onset exponent 1, 2 or 3, the ordering continuation < one seizer < all myopic holds in all nine cases, and the all-myopic/continuation ratio is e/2 in all nine. Exponent 1 has no stable dark state (the threshold is transcritical), so no hysteresis; its printed thresholds run about 0.5% low because convergence is slow at a transcritical point (analytic: 0.5437 for continuation against 0.5408 printed).

**Reading.**

- **Mechanism 8, restated.** Seizing is not self-quarantine but **self-extinction**, and only in lean fields. The horizon half of the story (a seizer walled off but alive) is still not reproduced.
- **The cap enforces itself at the edge.** Near the viability threshold the §12 dilemma disappears: restraint is in everyone's own interest, and a farsighted player chooses it unprompted. Far from the edge it does not. So the Settlement is needed in rich universes, and redundant in lean ones.
- **Darkness is first-order.** The transition from live to dark is a saddle-node with hysteresis. This is the first model in the theory with a genuine phase transition at n = 3, and it gives the §24 levers something to push.
- **Relighting has a price, and many small seeds pay it best.** A lone seeder must inject 171% of a live player's output; seeding everyone at once costs 56%.

**Caveats.** The continuation players hold ¼ rather than best-responding; that is the irreversible commitment of Part I, but it is a modeling choice. The seizer is myopic at ½. The novelty function is assumed. Only a = 0 is treated. Basins of attraction are those of the continuous flow ds/dt = F(s) − s (Euler step 0.25); the fixed points do not depend on the step.

**Setting note.** This is Phases 2–3 of the Split, and the coordinator's answer, with numbers. A seizer in a lean universe does not escape behind a horizon; it puts the lights out, and its own go with them. Stopping does not turn them back on. Something has to be planted, and planting many small things at once is cheapest. A world full of small players is the cheap way to relight a dark field.

## 31. New mechanisms

15. **Unreachable or nothing.** Any hidden influence on outcomes that someone could reach locally becomes a signal. Influence that must stay hidden must also stay out of reach.
16. **Darkness is sticky.** When a system makes its novelty out of what it learns, stopping the damage does not restore it. Restoration takes seeding, and broad seeding is cheaper than concentrated seeding.

## 32. Open problems (new)

- **N_y ≥ N_x.** Prove it, or find the counterexample (§28.2).
- **Beyond the eigenstate rule.** Classify no-signaling outcome rules that relax repeatability (§29).
- **The quarantine half.** Find a mechanism by which a seizer survives but leaves the game (§30). Candidate: capacity that grows with dominance, so the seizer's world goes dark while its own memory stays full.
- **Endogenous novelty with the attention budget.** Put §30's novelty function into §23's team. Does prediction-heavy play lower the ignition threshold further?
- **Large-n replicator dynamics on the bistable substrate.** §30 gives a first-order transition at n = 3. Does Θ become a true order parameter with hysteresis at large n?
- **Levers on the saddle.** Build §24 on the §30 field: what is the smallest well-placed perturbation that relights a dark region, or darkens a live one?

---

# Part VII: The White Paper, Integrated

*October 2026. The October edition of the white paper (*how reality actually fucking works*, subtitled* Prediction Field theory of access continuation and quantum resolution*) replaces the* Collapse Has a Prehistory *draft read in §20. It is stored in this project as `sources/white-paper-oct-2026.txt`. It now speaks in the field's name, so where it disagrees with Parts I–VI the disagreement is internal. Script: `claude/white_paper.py` reproduces every number here.*

**Results at a glance**

1. **Most of the edition is already the field, in physical dress.** Embedded observers are R2; "final measurement is fatal" is crystallization; "loss of coherence and gain of accessible history are different facts" is the gap and the coupling as separate axes (§4). Its one new idea is a physical definition of a verification event: a record becoming redundantly recoverable.
2. **Its numbers check.** Every reported improvement re-derives to the last digit, and the held-out collapse counts sit within 0.6 standard deviations of the reported collapse fractions.
3. **Its decisive test is a signaling test.** The paper's §9 asks that changing access structure, with Born weights fixed, change event statistics. For destination, Theorem 5 says that is a faster-than-light channel whenever the access is reachable. The field therefore predicts its outcome: null.
4. **The reconciliation is observation versus intervention.** Let the selection weight depend on a variable no agent can reach, correlated with the reachable access shadows in the natural course of evolution. Then the paper's forecasting result survives intact, and its intervention result vanishes. *Prediction reads it; intervention cannot pull it.* The paper's own slogan, taken literally, is the correct statement.
5. **Safe timing hides itself.** A hazard that acts only after coherence is gone is indistinguishable from decoherence at the system. Telling it apart needs the environment recohered, which is exactly the global coordination the access transition makes expensive. The mechanism's cost and the test's cost are the same cost.

---

## 33. What the edition changes

- **It claims the name.** The edition presents the access account as Prediction Field theory: one system Ω, observers inside it, prediction as the organization of possible action, measurement as record production, collapse as the event boundary of an access transition.
- **The exhibit is unchanged in substance.** Same two worlds (memoryless Born control, access-driven candidate), same 3,000 trajectories each, same headline numbers, now with full six-decimal tables, a specification appendix, and an explicit statement that no executable generator is supplied (threshold variance, logistic slope, bias coefficients and Dirichlet parameters are missing).
- **The destination rule is restated, not qualified.** P(X = i | Hₜ) ∝ |cᵢ|²·Wᵢ(t), with W "access-dependent." §29 already showed this signals for any access a fragment-holder can change; the edition does not address that.
- **The decisive test is renamed.** "Prediction 6" of the draft is now §9's "decisive obligation," and the edition adds controls: history permutation, matched time-dependent hazard, feature ablations, seeds, and a unitary-only adversary.
- **Notation.** The hazard is still Λ(t), still colliding with the cosmological constant of §16. Use λ_res.

## 34. The edition, mapped

| White paper (Oct) | Prediction field |
|---|---|
| "The observer has no outside"; one system Ω | R2: the model is inside the system; the §27 baseline |
| Prediction precedes measurement because action cannot wait for complete information | The *pragmatic* reading of the essay's claim; formalized as acting on a model between audits (§23) |
| Classical present / prospective future / shared future | Verified past / unverified future / present as buffer (Rule 4); the shared future is Part V's coordination |
| Verification is physical recoverability, not a plebiscite | A candidate definition of the verification event that §4 uses as the clock |
| Final measurement is fatal | Crystallization: g → 0 |
| Loss of coherence and gain of accessible history are different facts | Gap and coupling are separate quantities with separate absorbing sets (§4) |
| Ignorance is organized: evidence never formed vs. correlations one cannot assemble | Innovation h (not yet made) vs. coupling cost and horizons (made, but out of reach) |
| Resolution pressure R(1 − K) | Approach to the crystallization boundary (§20) |
| P(X = i) ∝ \|cᵢ\|²Wᵢ | Signals if W is reachable (Theorem 5); admissible only under R3 (§36) |

**Two readings of "prediction precedes measurement."** The essay's is ontological: the prediction structure *is* the system (Φ, §1). The edition's is pragmatic: anything that must act before its information is complete has to act on a model. They are compatible, and they are the two halves of Rule 4 as split in §23. Φ is what there is to predict; the attention budget is how an embedded player lives on it. The theory needs both and should name both.

**A physical clock (proposal).** §4 counts time in verification events but never says what physical event one is. The edition supplies a criterion: a verification event occurs when a distinction becomes redundantly recoverable, i.e. when the redundancy R of some record crosses a threshold. Adopting it would make the §16 ledger a bound on the number of redundantly recorded distinctions the universe can ever make. Whether redundancy multiplies the thermodynamic price (each copy eventually erased) is open; see §38.

## 35. The numbers

`claude/white_paper.py` re-derives every comparison the edition reports:

| Quantity | Re-derived | Paper |
|---|---|---|
| ROC AUC gain | 0.075544 | 0.075544 |
| PR AUC, relative | 30.6964% | 30.6964% |
| Timing log loss, lower | 2.3999% | 2.3999% |
| Location NLL, lower | 29.6269% | 29.6269% |
| Branch accuracy, gain | 17.7748 pp | 17.7748 pp |

With 900 held-out trajectories per world, the reported collapse fractions predict 738.6 ± 11.5 and 729.6 ± 11.8 held-out collapses; the paper reports 732 and 737 (z = −0.58 and +0.63). Consistent.

**Reading.** §20's verdict stands: the exhibit is a power analysis, not a discovery. *If* resolution were record-sensitive in this way, coarse observables would reveal it. Two refinements:

- **The timing gain is the fragile half.** The candidate hazard is a threshold crossing, so it is strongly non-monotone in time, while the baseline gets clock time only linearly. Access features that drift with time could be carrying a better time model rather than access information. Heterogeneous recording rates mitigate this; the edition's matched-hazard control is the right test, and it should be run before the timing number is quoted as evidence of anything.
- **The destination gain is the clean half.** The Born baseline has no time dependence to mis-model, and the gain shows up in NLL, not only in accuracy. It is also the half Theorem 5 constrains.

## 36. Theorem 5 against the edition, and the reconciliation

**The decisive obligation is a signaling test.** The edition asks for an intervention: change access structure, hold Born weights fixed, and watch event statistics change. For destination, an agent who changes access structure locally and thereby shifts Alice's outcome odds is sending a signal (§29). So the edition's decisive test, if it came out positive with reachable access, would be evidence against relativistic causality, not for a collapse mechanism. The field predicts it comes out **null** for destination. For timing it can come out positive only in the form §29 allows: records in the environment move, nothing at the system does.

**The reconciliation: observe, don't intervene.** The edition's own result is purely observational: a forecaster *reads* access shadows and predicts better. Nothing in that requires the shadows to be the lever. Suppose instead (R3) that the selection weight depends on a variable h that no agent can operate on, and that h and the reachable shadow D are correlated in the natural course of evolution because they share a history. Then:

| Rule | Regime | Born NLL | NLL with D | Gain | P(1) at D = +1 | P(1) at D = −1 |
|---|---|---|---|---|---|---|
| Unreachable weight (R3) | natural | 0.6931 | 0.6180 | 10.8% | 0.757 | 0.242 |
| Unreachable weight (R3) | Bob sets D | 0.6931 | 0.6932 | 0.0% | 0.496 | 0.502 |
| Reachable weight W(D) | natural | 0.6931 | 0.5715 | 17.6% | 0.824 | 0.175 |
| Reachable weight W(D) | Bob sets D | 0.6931 | 0.5695 | 17.8% | 0.826 | 0.175 |

(Two branches at Born ½, weight ratio e^{1.2·drive}, shadow–hidden correlation 0.8, 4 × 10⁵ events.) Under R3, the shadow predicts in the natural course and loses all its power the moment Bob sets it himself. Under a reachable weight, it keeps its power under intervention, and that persistence *is* Theorem 5's channel.

So the edition splits cleanly:

- **Survives:** §§5–6, the forecasting result, and the history-permutation control (which should pass: it destroys the natural correlation, and the gain should vanish).
- **Must be restated:** §7's destination law, as P ∝ |cᵢ|²Wᵢ(h) with h unreachable and merely correlated with R, K, D.
- **Must come out null:** §9's intervention on access, for destination.

**What that costs.** Under R3 the extra-Born structure appears only in histories nobody prepared. Any ensemble an experimenter prepares by setting access conditions is an intervention on D, and shows Born statistics. That makes the claim hard to test in a laboratory, by construction, and it is a strong commitment: outcome statistics conditioned on the quantum state then deviate from Born in natural ensembles. In pilot-wave theory, the analogous situation (hidden variables out of quantum equilibrium) is known to permit signaling (Valentini 1991). Here unreachability is what has to block it, and it has to block it completely.

**Safe timing hides itself.** §29's corollary says a record-sensitive hazard is no-signaling only if it acts after coherence is gone, where it is identical to decoherence at the system. The edition's unitary-only adversary asks the mechanism to distinguish itself from exactly that. The only remaining handle is the environment: undo the records and look for the interference collapse would have destroyed. But recohering the environment requires assembling dispersed correlations, which is precisely what the edition says the access transition makes progressively expensive. The safer the mechanism is, the more it costs to see. This is the edition's asymmetry turned on its own test.

**Setting note.** We can read the gods' hand in the shadows of our records. We cannot move it by moving the shadows. Divine hiddenness, once more, has a mechanism: the correlation is visible, the lever is not.

## 37. Corrections for the white paper's next edition

1. **Destination law** (§7): restate W as a function of unreachable degrees of freedom, or drop it. As written it signals (Theorem 5).
2. **Decisive obligation** (§9): state the field's prediction in advance: null for destination; for timing, effects confined to environmental records. Add the do(D) control alongside the history-permutation control.
3. **Hazard symbol**: Λ(t) → λ_res(t).
4. **Prediction precedes measurement** (§1): name it as the pragmatic reading, and point to the ontological one in the essay.
5. **Timing claim** (§5): quote it only after the matched time-dependent hazard control.
6. **References**: add Gisin (1990) and Simon–Bužek–Gisin (2001), which constrain any access-dependent Born modification, and Pearl (2000) for the observation/intervention distinction the reconciliation rests on.

**New mechanism 17. Read the shadows; don't pull them.** Correlates of a hidden process are free to use for prediction. Steering the process through them is either impossible or, if it works, a signal.

## 38. Open problems (new)

- **Run the controls.** Rebuild the generator from Appendix A (fixing the missing parameters), then run the history permutation, matched hazard, and do(D) control. The field predicts: permutation kills the gain, matched hazard shrinks the timing gain, do(D) kills the destination gain under R3.
- **Redundancy and the price of release.** If a verification event is a record becoming redundant, does each of R copies carry its own erasure cost, so that the §16 ledger counts copies rather than distinctions?
- **Natural versus prepared ensembles.** Is there any observable, short of global recoherence, that separates an R3 world from a Born world without an intervention on access?
- **Ignorance of two kinds.** Formalize the edition's split (evidence never formed vs. correlations one cannot assemble) as innovation versus coupling cost, and ask whether the second has its own Zeno-like optimum.

---

# Interlocutors

**From the essay:** Peirce (tychism), Whitehead (process), Zeilinger (information), Luria and Scholem (tzimtzum), von Balthasar (Ur-kenosis), Polkinghorne (divine self-limitation), Eigen (error threshold), Kauffman (adjacent possible), Chaitin (Ω), Prigogine (dissipative structures), Grossman and Stiglitz (informational efficiency), Aumann (common knowledge).

**Added here:**
- **James P. Crutchfield:** computational mechanics, ε-machines, statistical complexity. The natural mathematical home of the prediction field.
- **James P. Carse:** *Finite and Infinite Games*. The infinite game is played for the purpose of continuing play.
- **Jean-Pierre Aubin:** *Viability Theory*. Viability kernels.
- **Freeman Dyson:** *Time Without End* (1979). Infinite thought on finite energy.
- **Lawrence Krauss and Glenn Starkman:** *Life, the Universe, and Nothing* (ApJ 531:22, 2000). The counterargument under accelerating expansion.
- **Rolf Landauer and Charles Bennett:** the thermodynamics of erasure; reversible computation.
- **Yakir Aharonov:** weak measurement.
- **Heinrich von Stackelberg:** leader–follower games.
- **Henri Poincaré:** the three-body problem.
- **Isaac Asimov:** *The Last Question* (1956).
- **J. L. Schellenberg:** the problem of divine hiddenness.

**Added in Part IV:**
- **Susanne Still, David Sivak, Anthony Bell and Gavin Crooks:** *Thermodynamics of Prediction* (PRL 109, 120604, 2012). Dissipation is bounded by non-predictive information. This gives Rule 5 its exact price.
- **Tyrone Duncan (1970); Dongning Guo, Shlomo Shamai and Sergio Verdú (2005):** mutual information equals (snr/2) × causal MMSE. The basis for the harvest measure in §17.
- **Gary Gibbons and Stephen Hawking (1977):** de Sitter horizon temperature and entropy.
- **Charles Misner and David Sharp (1964):** quasi-local energy inside a horizon.
- **Lisa Dyson, Matthew Kleban and Leonard Susskind (2002):** *Disturbing Implications of a Cosmological Constant*. Recurrences in finite-entropy de Sitter space.
- **Garrett Hardin (1968):** the tragedy of the commons.
- **Rudolf Kalman:** optimal filtering. The observer's memory in the Gaussian model.

**Added in Part V:**
- **Wojciech Zurek:** quantum Darwinism. Redundant records in environmental fragments; the physics behind the access paper's R.
- **Nicolas Gisin (1990):** non-Born or nonlinear modifications of quantum mechanics generally allow faster-than-light signaling. The constraint on any access weight Wᵢ.
- **Hans Reichenbach (1928):** the conventionality of simultaneity and of the one-way speed of light.
- **Ahmed Almheiri, Xi Dong and Daniel Harlow (2015):** *Bulk Locality and Quantum Error Correction in AdS/CFT*. Spacetime as an error-correcting code.
- **David Deutsch (1991):** quantum mechanics near closed timelike curves; self-consistency as a fixed-point condition.
- **John Clauser, Michael Horne, Abner Shimony and Richard Holt (1969); Boris Tsirelson (1980); David Mermin and Asher Peres (1990):** the CHSH inequality, its quantum bound, and the magic square. Coordination without communication.
- **Robert Aumann (1974):** correlated equilibrium. The classical form of coordination through a shared model.
- **Johannes Bausch et al. (2024):** *Learning high-accuracy error decoding for quantum processors* (Nature). Decoders that predict from syndrome history.

**Added in Part VI:**
- **Christoph Simon, Vladimír Bužek and Nicolas Gisin (2001):** *No-signaling condition and quantum dynamics* (PRL 87, 170405). No-signaling plus the measurement postulate forces linear dynamics; the template for Theorem 5.
- **Wojciech Zurek (2005):** *Probabilities from entanglement, Born's rule from envariance* (PRA 71, 052105). A Born-rule derivation from the symmetries of entangled records.
- **John von Neumann (1928); von Neumann and Oskar Morgenstern (1944):** the minimax theorem, and the reduction of general-sum games to three-player zero-sum games. The correct ground for Rule 7.
- **Ivar Bendixson (1901), after Poincaré:** the Poincaré–Bendixson theorem. No chaos in fewer than three dimensions for autonomous flows.
- **Manfred Eigen (1971):** *Selforganization of matter and the evolution of biological macromolecules*. The error threshold, read correctly as the dissolution boundary.

**Added in Part VII:**
- **Judea Pearl (2000):** *Causality*. Observation versus intervention, P(y | x) versus P(y | do(x)); the distinction the reconciliation in §36 rests on.
- **Antony Valentini (1991):** *Signal-locality, uncertainty, and the subquantum H-theorem* (Phys. Lett. A 156). Hidden variables out of quantum equilibrium permit signaling; the warning attached to R3.
- **From the white paper's lineage:** Zurek (2003, 2009) on decoherence and quantum Darwinism; Schlosshauer (2005) on decoherence and the measurement problem; Zwolak, Quan and Zurek (2009) on Darwinism in mixed environments; Ghirardi, Rimini and Weber (1986) and Bassi et al. (2013) on collapse models and their tests.

## Notes on the source essay

- Chaitin's Ω does not "contain all mathematical truths." It encodes the halting problem, which settles many (not all) arithmetical statements.
- The result that common knowledge of rationality rules out speculative trade is **Milgrom and Stokey (1982)**. Aumann's (1976) result is that agents with a common prior cannot agree to disagree.
- The essay presents the five rules as *forced*. More precisely, they are forced *given* back-action, finite memory, and liveness defined as a min over players. Stating those premises makes the argument stronger. Back-action holds classically as well as quantum-mechanically, so the premises are weaker, and the argument more general, than the essay's physics examples suggest.
- **Eigen's error threshold** is a ceiling on mutation rate, not on fidelity: too little accuracy kills, by error catastrophe. The essay's "too much accuracy kills" is a different, real claim from the evolvability literature. Together they are the band.
- **Measurement-induced phase transitions** take entanglement from volume-law to area-law scaling above the critical rate; they do not destroy it outright.
