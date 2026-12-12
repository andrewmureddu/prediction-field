# Part X: Omens and Exclusions

*October 2026. This part continues Part IX, whose §49 left two open problems at the top of its list: is L ≥ I a theorem, and what does a gamer do who wants to stay undetected? Both are answered here, and the answers break one of Part IX's headline claims in a specific, nameable class of proxies. Script: `claude/stealth_law.py` (`python3 stealth_law.py`, about two seconds; sections A–F) prints every number here.*

**Results at a glance**

1. **Part IX's alarm was half an alarm.** A seizure that changes the proxy's own distribution is detectable at rate **J(Q) = KL(Q ‖ P_D) + E_Q KL(P_Y ‖ P_{Y|D})**. The forecaster's score sees only the second term. The full alarm listens with two ears: the score, and the proxy's own marginal.
2. **The stealthiest seizure is a Gibbs tilt.** Q\* ∝ P_D·e^{−ℓ(d)}, with ℓ(d) = KL(P_Y ‖ P_{Y|d}), detectable at the free energy **F = −ln E_{P_D} e^{−ℓ(D)}** ≤ L. For Gaussian shadows, exactly: **F = (I + L)/2**, and the stealth gamer shrinks the proxy to standard deviation √(1 − r²). It does not scramble or push; it makes the proxy look ordinary.
3. **L ≥ I is not a theorem.** Exactly, I − L = K′(0) + K′(1), where K is the cumulant generating function of the log-likelihood ratio under the product law. To leading order, I − L = K‴(½)/6: the sign of a third cumulant, as §49 guessed. The sign predicts the inequality in 99.9% of 20,000 random joints. **L < I in 11.6% of them.**
4. **Exclusions and omens.** Shadows that *rule outcomes out* (the Gaussian family, the logistic world of Parts VIII–IX, symmetric channels) have L > I and F > I: Part IX's asymmetry holds. Shadows that *rarely rule a rare outcome in* (omens) can have L and F well below I. For an omen ringing 1% of the time, the stealthiest seizure takes **2.7×** as long to detect as trust took to earn.
5. **Goodhart's haul is capped by the alarm.** A gamer who pushes the proxy for reward while evading an honest scorekeeper does best pushing by exactly **m\* = r** standard deviations, is caught at rate I + L, and collects at most **b(1 − r²)** before the alarm (b = alarm threshold). Faithful proxies can barely be gamed at all.

---

## 50. The detection-rate law

**Setting.** As in §44: a shadow D of an unreachable selection variable, outcome Y, a forecaster holding the natural P(y | d). A seizure replaces the natural joint P_YD by P_Y ⊗ Q: under R3 the outcome no longer cares about the proxy, and the gamer draws the proxy from a policy Q of its choosing.

**Part IX's alarm** (§47) used the forecaster's score, ln P(y|d) − ln P(y), as the per-event log-likelihood ratio between "natural" and "seized." That is exact only when Q = P_D, the scrambling gamer of Theorem 6. When the gamer changes the proxy's distribution, the proxy's own values carry evidence too. The optimal per-event statistic is ln[P_Y(y)Q(d) / P_YD(y, d)], and its mean under seizure is

> **J(Q) = KL(P_Y ⊗ Q ‖ P_YD) = KL(Q ‖ P_D) + E_Q KL(P_Y ‖ P_{Y|D})**

The first term is what the proxy's marginal betrays; the second is §46's Goodhart's price, which the score sees. By Lorden's asymptotics, a CUSUM tuned to Q detects at delay ≈ b/J(Q).

**Theorem 7 (stealth).** Over all lab policies Q, J is minimized by the Gibbs tilt

> Q\*(d) ∝ P_D(d)·e^{−ℓ(d)},  ℓ(d) = KL(P_Y ‖ P_{Y|d})

at the value **F = −ln E_{P_D} e^{−ℓ(D)}**, and F ≤ L.

*Proof.* J(Q) = KL(Q ‖ P_D) + E_Q ℓ is the Gibbs variational functional; its minimum over Q is −ln E_{P_D} e^{−ℓ}, attained at the tilt (Donsker–Varadhan). F ≤ E_{P_D} ℓ = L by Jensen, with equality only if ℓ is constant. ∎

So the scrambler of Part IX is never the stealthiest gamer, except in the degenerate case.

**Gaussian closed form.** With Y | d ~ N(rd, 1 − r²), ℓ(d) = ½[k(1 + d²) + ln(1 − r²)] with k = r²/(1 − r²). The Gaussian integral gives

> **F = k/2 = (I + L)/2,  Q\* = N(0, 1 − r²)**

The stealth rate is exactly half the Jeffreys swing. The stealth gamer keeps the proxy centred and shrinks its spread to the latent's own residual variance.

| r | I | L | F | (I + L)/2 | Score-only drift under Q\* | Q\* sd |
|---|---|---|---|---|---|---|
| 0.26 | 0.0350 | 0.0375 | 0.0363 | 0.0363 | 0.0351 | 0.966 |
| 0.44 | 0.1076 | 0.1325 | 0.1200 | 0.1200 | 0.1093 | 0.898 |
| 0.58 | 0.2050 | 0.3019 | 0.2535 | 0.2535 | 0.2166 | 0.815 |
| 0.80 | 0.5108 | 1.2670 | 0.8889 | 0.8889 | 0.6981 | 0.600 |
| 0.90 | 0.8304 | 3.4328 | 2.1316 | 2.1316 | 1.7062 | 0.436 |

**Simulation** (r = 0.58, b = ln 1000, 300 runs): the full alarm catches the stealth gamer in 28.4 events (b/F = 27.3); Part IX's score-only alarm takes 33.0 (theory 31.9); trust took b/I = 33.7 to earn. Against the stealth gamer, the score alone is barely faster than trust was. The second ear is what keeps the asymmetry.

**Since F = (I + L)/2**, the Gaussian stealth rate exceeds I exactly when L does. Part IX's asymmetry survives the stealthiest gamer in the Gaussian family, but only through the proxy-marginal term.

## 51. L ≥ I is not a theorem

**The exact criterion.** Let λ = ln[P_YD / (P_Y P_D)] and K(t) = ln E_{P_Y P_D} e^{tλ}. Then K(0) = K(1) = 0, K is convex, I = K′(1) and L = −K′(0). So

> **I − L = K′(0) + K′(1)**

Taylor-expanding about t = ½ and using K(0) = K(1) gives K′(½) = −K‴(½)/24 + …, hence

> **I − L = K‴(½)/6 + (fifth-order terms)**

K‴(½) is the third cumulant of λ under the Chernoff midpoint law ∝ √(P_YD · P_Y P_D). If the log-likelihood ratio is **left-skewed** there (its tail is cells where the joint is much smaller than the product: the shadow rules outcomes *out*), L > I. If it is **right-skewed** (cells where the joint is much larger than the product: the shadow rules a rare outcome *in*), L < I. This confirms §49's guess about a third-cumulant sign condition.

| Case | I | L | L/I | I − L | K‴(½)/6 |
|---|---|---|---|---|---|
| Omen, ε = 0.01, p₀ = 0.01 | 0.01509 | 0.00720 | **0.477** | +0.00789 | +0.00577 |
| Omen, ε = 0.01, p₀ = 0.05 | 0.00810 | 0.00502 | 0.620 | +0.00308 | +0.00270 |
| Omen, ε = 0.05, p₀ = 0.01 | 0.06219 | 0.04476 | 0.720 | +0.01744 | +0.01403 |
| Omen, ε = 0.2, p₀ = 0.05 | 0.10752 | 0.10448 | 0.972 | +0.00304 | +0.00279 |
| Omen, ε = 0.2, p₀ = 0.01 | 0.15888 | 0.20137 | 1.267 | −0.04249 | −0.03853 |
| Exclusion, ε = 0.05 | 0.03066 | 0.07630 | 2.489 | −0.04564 | −0.03223 |
| Binary symmetric, p = 0.1 | 0.36806 | 0.51083 | 1.388 | −0.14276 | −0.16575 |
| Gaussian, r = 0.58 | 0.2050 | 0.3019 | 1.473 | −0.09686 | −0.07571 |

(*Omen:* the shadow rings with probability ε; when silent, the rare outcome has probability p₀; when it rings, the outcome is a coin flip. *Exclusion:* the shadow fires with probability ε and then rules the otherwise even outcome nearly out.)

**Survey.** Over 20,000 random discrete joints (2–4 values each, Dirichlet draws), the sign of K‴(½) matches the sign of I − L in **99.88%**. Where it misleads, |I − L| is a median 1.2% of I. L < I in **11.6%** of joints, so Part IX's "L ≥ I in every case computed" reflected the families computed, not the general law.

**The omen at ε = 0.2, p₀ = 0.01 has L > I.** An alarm that rings a fifth of the time is no longer rare, and its silence now rules the rare outcome out strongly enough to flip the skew. Omen-ness is a property of skew, not of the story told about the shadow.

## 52. Omens reverse the asymmetry

§47's headline was that distrust is learned at least as fast as trust: ln(1/ε)/L ≤ ln(1/ε)/I. With §50 in hand, the right comparison is against the stealth rate F, and the asymmetry holds iff **F ≥ I**.

**The omen** (ε = 0.01, p₀ = 0.01):

| | Rate | Theory b/rate | Simulated delay (400 runs, b = ln 1000) |
|---|---|---|---|
| Earn trust | I = 0.01509 | 458 | 486 |
| Detect scramble (Part IX alarm) | L = 0.00720 | 959 | 940 |
| Detect stealth tilt (full alarm) | F = 0.00566 | 1,221 | 1,219 |

The stealth gamer does not silence the omen; it makes it ring about half as often (0.0054 against 0.01). Full silence would be caught faster (J = 0.0111 = 0.74 × I) because an omen that never rings betrays itself. Detection of the best seizure takes **2.7×** longer than earning trust.

**Partial seizure.** §49 noted that seizing a fraction f of events goes undetected below f\* = I/(I + L), and that L ≥ I put f\* ≤ ½. For the omen, f\* = **0.677**: a gamer can scramble two events in three before the score's drift turns negative.

**How common is the reversal?** In the survey, **F < I in 21.3%** of random joints, including 9.7% where L ≥ I. The stealth asymmetry fails roughly twice as often as the mirror asymmetry. Gibbs tilting exploits any heterogeneity in ℓ(d), and an omen is the extreme case: one rare value of d carries almost all the information and almost none of the probability.

**The safe class.** For the binary logistic world of Parts VIII–IX, F ≥ I in all twelve cases computed (κ ∈ {1.2, 3, 8}, ρ ∈ {0.26, 0.58, 0.8, 0.95}; F/I from 1.007 to 1.81). Logistic selection sharpens symmetrically. The white paper's world is an exclusion world, and Part IX's results stand there.

## 53. Goodhart's haul

§49's second open problem: a gamer who wants something (not just to blind the forecaster) and wants to stay undetected. Let the trusting side pay the posterior mean E[Y | D′] = rD′ per event, and let the gamer play D′ ~ N(m, 1 − r²): the stealth shape, shifted. From §50,

> **J(m) = (I + L)/2 + m² / (2(1 − r²))**

The gamer is caught after about b/J(m) events and collects r·m per event, so its haul is r·m·b/J(m). Maximizing:

> **m\* = r,  J(m\*) = I + L,  haul\* = b(1 − r²)**

The optimal push is the proxy's own fidelity, in standard deviations. At the optimum the gamer is caught at the full Jeffreys rate, and its total take before the alarm is the alarm threshold times the share of the latent the proxy *doesn't* explain.

| r | m | J(m) | Delay (sim) | b/J | Haul (sim) | r·m·b/J |
|---|---|---|---|---|---|---|
| 0.44 | 0.22 | 0.150 | 45.0 | 46.0 | 4.40 | 4.46 |
| 0.44 | **0.44** | 0.240 | 28.6 | 28.8 | **5.45** | **5.57** |
| 0.44 | 0.88 | 0.600 | 12.5 | 11.5 | 4.80 | 4.46 |
| 0.80 | 0.40 | 1.111 | 8.1 | 6.2 | 2.52 | 1.99 |
| 0.80 | **0.80** | 1.778 | 5.2 | 3.9 | **3.36** | **2.49** |
| 0.80 | 1.60 | 4.444 | 2.5 | 1.6 | 3.26 | 1.99 |

(b = ln 1000, 300 runs. At r = 0.8 detection takes only a few events, so CUSUM overshoot inflates the simulated haul; the maximum is still at m = r.)

**Reading.**

- **The most useful proxies are the hardest to game for profit.** §46 found that a seized proxy costs the trusting side more the more informative it was. §53 finds the complement: the gamer's total take shrinks as 1 − r². A faithful proxy under an honest scorekeeper is nearly ungameable.
- **The defender sets the price with b.** The haul is linear in the alarm threshold, and false alarms come no more often than about once per e^b events. Halving b halves the haul, at the price of false alarms about once per e^{b/2} events instead of once per e^b.
- **Caveat.** These numbers assume a defender whose CUSUM is tuned to the gamer's policy. A defender who does not know m must run a generalized likelihood ratio or a mixture test, which costs a factor of order ln b in delay (Lorden 1971). The scaling survives; the constant does not.

## 54. Scorecard, corrections, mechanisms

**Against §49's open problems:**

| Question | Answer |
|---|---|
| Is L ≥ I a theorem? | No. I − L = K′(0) + K′(1) exactly; ≈ K‴(½)/6. Fails in 11.6% of random joints; holds for exclusion shadows |
| The adversarial push | Stealth: Gibbs tilt, rate F = −ln E e^{−ℓ}; Gaussian F = (I + L)/2. Profit: m\* = r, haul ≤ b(1 − r²) |
| Partial seizure | f\* = I/(I + L) can exceed ½ (0.677 for the omen) |
| Run on the rebuild | Not done; still open |
| Back to the gods | See setting note |

**Corrections.**

1. **§47, "the score is the alarm":** true only for marginal-preserving seizures. The full alarm is the score plus ln[Q(d)/P_D(d)]. Against the stealthiest Gaussian gamer, the score alone detects at about the rate trust was earned; the proxy-marginal term is what restores the advantage.
2. **§47, "seizure is detected at least as fast as trust was earned":** holds iff F ≥ I. True for Gaussian and logistic (exclusion) shadows; false for omens, and false in about one random joint in five.
3. **§44, "in every case computed, L ≥ I":** add that the computed cases were all exclusion shadows. The general criterion is the sign of K′(0) + K′(1).
4. **§49, partial seizure:** "that threshold is at most ½" holds only when L ≥ I.

**New mechanism 21. Listen with two ears.** A forecaster watching for seizure should score its predictions *and* watch the proxy's own distribution. A clever gamer moves the proxy so that each ear alone hears little; together they hear F.

**New mechanism 22. Omens are slow to distrust.** A proxy whose value lies in rarely flagging a rare outcome can be quietly seized for longer than it took to learn to trust it. Proxies that rule things out are safe to trust in this sense; proxies that rule rare things in are not. The test is the skew of the log-likelihood ratio.

**New mechanism 23. Goodhart's haul is b(1 − r²).** Against an honest scorekeeper, the total a gamer can extract from a proxy before the alarm is the alarm threshold times what the proxy leaves unexplained. Informative proxies protect themselves.

**Setting note.** The Three read us through shadows they cannot reach, and Part IX promised that a watcher who keeps honest score cannot be fooled for long by a moved shadow. That promise has a clause. Most of what the Three read off us rules things out: this region is still alive, that one is still novel, nothing here has frozen. Those shadows are safe. But some of what they read are omens, rare signs that something rare is coming: a sudden flare of structure, a culture tipping, a mind waking up. Those are the shadows a seizer would move. It would not silence them, because silence is conspicuous; it would make them ring half as often, and the Three would take longer to notice than it took them to learn to listen. The Great Silence (Part II, §30) was read as a map of places where someone looked too hard. Part X adds a second reading for some of its dark patches: places where the omens were thinned, and nobody noticed in time.

## 55. Open problems (new)

- **Characterize F ≥ I.** The Gaussian case gives F = (I + L)/2. In general F ≥ I fails twice as often as L ≥ I. Is there a cumulant condition for it, as K‴(½) is for L ≥ I?
- **Omens in the rebuild.** Give the Part VIII generator a rare, high-information record feature (a "flare" fragment) and check whether its destination shadow crosses into the omen class.
- **The unknown-policy game.** Solve the minimax quickest-detection game where the defender does not know the gamer's (m, s): the ln b penalty and the gamer's best response to a GLR alarm.
- **Run it on the rebuild** (carried from §49).
- **Omens and the Settlement.** §30's seizer extinguishes a lean field. Does a seizer that thins omens, rather than freezing targets, darken a field more slowly and so escape the self-extinction that keeps the cap self-enforcing near the edge?

---

## Interlocutors added in Part X

- **Monroe Donsker and S. R. Srinivasa Varadhan (1975):** the variational formula −ln E e^{−f} = min_Q [KL(Q ‖ P) + E_Q f]; the stealth law is this formula applied to Goodhart's price.
- **Herman Chernoff (1952):** the geometric-mixture path between two distributions; K‴(½) is evaluated at its midpoint.
- **Gary Lorden (1971):** asymptotic optimality of CUSUM and the cost of an unknown post-change law (already cited in Part IX for the false-alarm bound).
