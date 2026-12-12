# Part IX: The Mirror Law

*October 2026. This part continues Part VIII, which ended with an open problem: state the R3 lab signature in closed form, as a function of shadow fidelity and selection strength. It is stated and proved here. The answer turns out to be a known information measure, and once it is in hand it connects three threads that have so far been separate: the R3 reconciliation (§36, §42), strategic back-action and Goodhart's law (§3), and trust as acting on a model between audits (§23). Script: `claude/mirror_law.py` (`python3 mirror_law.py`, about 3 minutes; `python3 mirror_law.py A B C D E` in seconds) prints every number here.*

**Results at a glance**

1. **The mirror law.** A forecaster that learned P(Y | D) from a shadow D gains the mutual information I(Y;D) per event in the wild. Under R3, when the lab sets D from its natural range, it loses exactly the **lautum information** L(Y;D) = D(P_Y P_D ‖ P_YD) (Palomar and Verdú 2008). Under a reachable weight it gains I in both. The wild-to-lab swing is I + L, the Jeffreys divergence; for Gaussian shadows it is r²/(1 − r²), the shadow's signal-to-noise ratio.
2. **The lab loss outgrows the wild gain.** L/I → 1 for faint shadows and grows with fidelity and selection strength: 1.07 at r = 0.26, 2.5 at r = 0.8, 4.1 at r = 0.9 (Gaussian). L ≥ I in every case computed. This is Part VIII's "confidently wrong", quantified. Part VIII's sweep and a fitted 4-branch forecaster both sit on the law (loss/gain 1.04–1.15).
3. **The transfer test has a blind spot.** If the selection weight reads both h and the records, the transferred forecaster can tie Born in the lab exactly, while pinning the records moves outcome odds by 0.21–0.46. A null transfer result proves nothing about signaling. The §9 pinned test is the decisive one; the transfer test only shows whether an unreachable component *dominates*.
4. **Goodhart has a price, and this is it.** An agent who games a proxy is performing do(D). If the outcome runs through a latent the proxy merely shadows, whoever trusts the proxy pays E_Q KL(P_Y ‖ P_{Y|D}) per event. Lautum is the case where the gamer only scrambles the proxy within its natural range. A gamer who *pushes* it pays more: for Gaussian shadows, exactly L + (μ²/2)(I + L).
5. **The score is the alarm.** The forecaster's running score against calibrated Born is, term by term, the log-likelihood ratio between "natural" and "seized". Its drift flips from +I to −L at the moment of seizure. A CUSUM on that score detects seizure in about b/L events with false alarms no more often than about once per e^b events. Trust's alarm costs no measurement beyond the verification the forecaster already does.

---

## 44. The mirror law

**Setting.** Condition throughout on the Born weights c, so every quantity below is conditional on C. h is the selection variable, D a shadow of it, Y the outcome. A forecaster has learned the natural conditional q(y | d) = P(y | d). The baseline is calibrated Born, P(y) (§39).

> **Theorem 6 (mirror law).** Score the forecaster by its mean log-likelihood gain over the baseline, ln q(Y | D) − ln P(Y).
>
> - **Natural course:** gain = I(Y ; D | C).
> - **R3, lab draws D′ ~ P_D independent of h:** gain = −L(Y ; D | C), where L(Y;D) = D(P_Y P_D ‖ P_YD) is the lautum information.
> - **Reachable weight (the selection reads D itself):** gain = I(Y ; D | C) in the lab as in the wild.
> - **General lab policy D′ ~ Q:** under R3 the gain is −E_Q KL(P_Y ‖ P_{Y|D}).

*Proof.* In the natural course (Y, D) ~ P_YD, so the mean of ln P(y|d)/P(y) = ln P_YD/(P_Y P_D) is I. Under R3 the outcome depends on h alone, and Bob's D′ is drawn independently of h, so the lab joint is P_Y ⊗ Q. The mean of the same log-ratio under P_Y ⊗ Q is −E_Q Σ_y P(y) ln[P(y)/P(y|D′)], which is −E_Q KL(P_Y ‖ P_{Y|D}), and −L when Q = P_D. Under a reachable weight, P(y | do(d)) = P(y | d), so the lab joint is the natural joint and the gain is I. ∎

Everything rests on one identity: **the forecaster's score is the log-likelihood ratio between the joint and the product of marginals.** In the wild it is evaluated under the joint and averages to I. Under R3 intervention it is evaluated under the product and averages to minus the reverse divergence. The two are the same quantity seen from opposite sides, hence the name.

**Gaussian closed form.** For (Y, D) jointly Gaussian with correlation r:

> I = −½ ln(1 − r²),  L = r²/(1 − r²) + ½ ln(1 − r²),  **I + L = r²/(1 − r²)**

For small r, I = r²/2 + r⁴/4 + … and L = r²/2 + 3r⁴/4 + …, so L − I = r⁴/2 + ….

| r | I (wild gain) | L (lab loss) | L/I | I + L | Monte Carlo lab loss |
|---|---|---|---|---|---|
| 0.10 | 0.0050 | 0.0051 | 1.01 | 0.0101 | 0.0051 |
| 0.26 | 0.0350 | 0.0375 | 1.07 | 0.0725 | 0.0373 |
| 0.44 | 0.1076 | 0.1325 | 1.23 | 0.2401 | 0.1328 |
| 0.58 | 0.2050 | 0.3019 | 1.47 | 0.5069 | 0.3007 |
| 0.80 | 0.5108 | 1.2670 | 2.48 | 1.7778 | 1.2675 |
| 0.90 | 0.8304 | 3.4328 | 4.13 | 4.2632 | 3.4319 |

(Monte Carlo: 2 × 10⁶ draws per row.)

**Binary outcome, exact quadrature.** Two branches at Born ½, weight ratio e^{κh}, shadow D = ρh + noise. The R3 lab gain equals −L to quadrature precision in every row:

| ρ | Wild gain | Lab gain | L | Lab loss / wild gain |
|---|---|---|---|---|
| 0.26 | 0.00740 | −0.00751 | 0.00751 | 1.015 |
| 0.44 | 0.02150 | −0.02245 | 0.02245 | 1.044 |
| 0.58 | 0.03797 | −0.04100 | 0.04100 | 1.080 |
| 0.80 | 0.07494 | −0.08723 | 0.08723 | 1.164 |
| 0.95 | 0.10934 | −0.13624 | 0.13624 | 1.246 |

(κ = 1.2, the §36 strength.) A reachable weight reading D with the same strength gains 0.12278 nats in the wild and 0.12278 in the lab.

**Selection strength.** L/I grows with κ as well as with fidelity: at ρ = 0.9 it is 1.05 at κ = 0.5, 1.22 at κ = 1.2, 1.76 at κ = 3 and 2.71 at κ = 8. Skewing Born to 0.8 changes it little (1.75 against 1.76 at ρ = 0.9, κ = 3). In every case computed, L ≥ I.

**Finite samples.** A fitted conditional-logit forecaster (features ln cᵢ, Dᵢ, Dᵢ²; four branches; Dirichlet(1.5) Born; weight e^{hᵢ}; 30k train, 30k test; four seeds) sits on the law:

| ρ | Wild gain | Lab gain | Loss/gain |
|---|---|---|---|
| 0.26 | 0.0148 | −0.0153 | 1.035 |
| 0.44 | 0.0429 | −0.0451 | 1.051 |
| 0.58 | 0.0757 | −0.0816 | 1.078 |
| 0.80 | 0.1486 | −0.1702 | 1.145 |

Part VIII's sweep (two seeds, the full rebuild) gave loss/gain ratios of 1.10, 0.86 and 1.03 at shadow correlations 0.26, 0.44 and 0.58. That is consistent with the law's prediction of slightly above 1 at these fidelities, within two-seed noise.

**Answer to Part VIII's open problem.** The R3 lab signature is −L(Y ; D | C). It depends on shadow fidelity and selection strength only through the joint law of outcome and shadow, it is never smaller than the natural gain in any case computed, and its excess over the natural gain is fourth order in fidelity.

## 45. The transfer test's blind spot

Part VIII presented two ways to run §9: the **pinned test** (fix the records high or low, report the shift in P(branch)) and the **transfer test** (train a forecaster in the wild, score it on records Bob has set). Theorem 6 says the transfer test reads +I for a reachable weight and −L for an unreachable one. A weight that reads both falls in between, and can land on zero.

**Model.** Selection drive z = α·D + (1 − α)·h. α = 0 is R3; α = 1 is the paper's rule. ρ = 0.58, κ = 1.2.

| α | Wild gain | Lab gain (transfer test) | Pinned shift |
|---|---|---|---|
| 0.00 | 0.0380 | −0.0410 | 0.000 |
| 0.10 | 0.0453 | −0.0340 | 0.097 |
| 0.20 | 0.0532 | −0.0240 | 0.198 |
| 0.30 | 0.0617 | −0.0109 | 0.303 |
| **0.37** | **0.0679** | **0.0000** | **0.376** |
| 0.50 | 0.0798 | +0.0235 | 0.506 |
| 1.00 | 0.1228 | +0.1228 | 0.834 |

At α\* the transferred forecaster ties Born exactly, while pinning the records moves outcome odds by 38 points. The blind spot exists at every fidelity tried: α\* = 0.21, 0.31, 0.37, 0.45 at ρ = 0.26, 0.44, 0.58, 0.80, with pinned shifts 0.21, 0.31, 0.38, 0.46.

**Reading.**

- **The transfer test measures a net.** An unreachable component pushes the lab score down by its lautum; a reachable one pushes it up by its share of the signal. The sign says which dominates. A negative result proves an unreachable component exists. A zero proves nothing.
- **Only the pinned test is a signaling test.** Theorem 5 is about whether *any* reachable dependence exists. The pinned shift is zero if and only if α = 0. It should be stated as the decisive obligation, with the transfer test as a secondary diagnostic. This tightens correction 3 of §43.

## 46. Goodhart's price

§3 listed Goodhart's law as the strategic level of back-action: metrics become targets. It has stayed a slogan. Theorem 6 gives it a price.

**The correspondence.** An agent who games a proxy is performing do(D). If the outcome depends on a latent variable that the proxy merely shadows (the proxy is a *correlate*, not a *cause*), that is exactly the R3 structure, with the gamer in Bob's place. Whoever keeps trusting the proxy pays, per event:

> **Goodhart's price = E_Q KL(P_Y ‖ P_{Y|D})**, where Q is the gamer's distribution over proxy values.

**Scrambling versus pushing.** A gamer who only decouples the proxy from the latent, leaving its range alone, charges lautum. A gamer who pushes the proxy toward the values the trusting side rewards charges more. For Gaussian shadows, with the gamer drawing D′ ~ N(μ, 1):

> **loss(μ) = L + (μ²/2)·(I + L)**

| r | μ | Closed form | Monte Carlo |
|---|---|---|---|
| 0.44 | 1 | 0.2525 | 0.2528 |
| 0.44 | 2 | 0.6127 | 0.6130 |
| 0.44 | 3 | 1.2128 | 1.2123 |
| 0.80 | 1 | 2.1558 | 2.1577 |
| 0.80 | 2 | 4.8225 | 4.8241 |
| 0.80 | 3 | 9.2670 | 9.2611 |

The premium for pushing grows with the square of the push and is priced in units of the swing. The binary world follows the same shape: at ρ = 0.44, pushing by 1, 2 and 3 standard deviations multiplies the lab loss by 2.0, 4.9 and 9.6, against 2.0, 4.9 and 9.8 from the Gaussian formula with the binary I and L.

**Two consequences.**

- **The most useful proxies are the most dangerous to trust after seizure.** The price scales with the swing I + L, which is the proxy's own informativeness. A proxy worth nothing costs nothing when gamed.
- **This is §42's mechanism 18 in the strategic register.** A shadow trained in the wild misleads in the lab; a metric trained on honest behaviour misleads once it is targeted. Same theorem, same number.

**Scope.** This prices *one* variety of Goodhart's law: the one where the proxy is a correlate and the gamer can move the proxy without moving the latent. Where gaming the proxy does move the outcome (the reachable case), trust keeps paying off, and the danger is of a different kind: a channel, not a misreading.

## 47. The score is the alarm

**The observation.** Each event adds sₜ = ln q(yₜ | dₜ) − ln P(yₜ) to the forecaster's running score. By the identity in §44, sₜ is exactly the log-likelihood ratio between the hypotheses "the proxy is natural" and "the proxy has been seized". So the forecaster's own scorekeeping is already the optimal sequential test for seizure. Its drift is +I before and −L after.

**CUSUM on the score.** Page's CUSUM, Sₜ = max(0, Sₜ₋₁ − sₜ), alarms when Sₜ ≥ b. Lorden's bound guarantees false alarms no more often than about once per e^b events. Detection delay after seizure is about b/L. Binary R3 world, κ = 1.2:

| ρ | L | b | Mean delay | b/L | Median run to false alarm |
|---|---|---|---|---|---|
| 0.44 | 0.0224 | ln 100 | 169 | 205 | 5,396 |
| 0.44 | 0.0224 | ln 1000 | 261 | 308 | 39,991 |
| 0.58 | 0.0410 | ln 100 | 95 | 112 | 2,690 |
| 0.58 | 0.0410 | ln 1000 | 156 | 169 | 22,481 |
| 0.80 | 0.0872 | ln 100 | 49 | 53 | 1,410 |
| 0.80 | 0.0872 | ln 1000 | 73 | 79 | 17,585 |

(300 seizure runs and 40 false-alarm runs per row.) The delay runs 10–20% under b/L because the reflection at zero only adds upward steps.

**Connection to §23.** Part V defined trust as acting on a model between audits, and found an audit rate set by how fast the other side's lawful structure drifts. Seizure of a proxy is the fastest drift there is: a jump. The audit for it needs no extra measurement of the target at all. It needs only the outcomes the forecaster was going to verify anyway, scored against the calibrated baseline it was already keeping. In the language of mechanism 11: spend attention on prediction, and let the prediction's own residuals do the auditing.

**The asymmetry is in the defender's favour.** The forecaster needed about ln(1/ε)/I events to learn that the shadow was worth trusting, at error ε. It needs about ln(1/ε)/L to learn that the shadow has been seized. Since L ≥ I in every case computed, **seizure is detected at least as fast as trust was earned**, and faster the more the shadow was worth. Distrust is cheaper to learn than trust, exactly when trust was most valuable.

## 48. Scorecard, corrections, mechanisms

**Against Part VIII's open problem:**

| Question | Answer |
|---|---|
| R3 lab signature in closed form? | −L(Y ; D \| C), the lautum information (Theorem 6) |
| As a function of shadow fidelity? | Gaussian: r²/(1 − r²) + ½ ln(1 − r²); excess over the wild gain is r⁴/2 + … |
| As a function of selection strength? | Through the joint law only; L/I rises with κ (1.05 → 2.71 at ρ = 0.9, κ from 0.5 to 8) |
| Does Part VIII's sweep fit? | Yes within two-seed noise; a fitted 4-branch forecaster gives loss/gain 1.04–1.15 |

**Corrections.**

1. **§43, correction 3 (and the white paper's next edition):** the pinned test is the decisive form of §9. The transfer test is a diagnostic whose zero is not a null (§45). State both, and state the field's advance prediction for each: pinned shift 0 under R3; transfer score −L, with L computable from the natural data alone.
2. **§42, "the better the shadow, the worse the lab result":** sharpen to *the lab loss equals the lautum information, which is at least the wild gain and outgrows it as fidelity rises*.
3. **§3, strategic back-action:** Goodhart's law now has a price, E_Q KL(P_Y ‖ P_{Y|D}), for the correlate variety. Add the pointer **→ IX §46**.

**A prediction the white paper can check without new apparatus.** L(Y ; D | C) is a functional of the *natural* joint law. It can therefore be estimated from the wild data before any lab test is run. Under R3, the lab score of the transferred forecaster should come in at minus that estimate. Under the paper's rule it should come in at plus the wild gain. A quoted number in advance is a stronger test than a sign.

**New mechanism 19. Goodhart's price is the reverse divergence.** When a proxy that shadows the target is seized, trusting it costs the lautum information per event if the proxy is scrambled, and more, quadratically, if it is pushed. The more informative the proxy was, the more it costs.

**New mechanism 20. The score is the alarm.** Keep scoring your predictions against a calibrated baseline. The running score is already the likelihood ratio between "my correlates are honest" and "they have been seized", and it flips sign at seizure. Distrust is learned at least as fast as trust was.

**Setting note.** The gods' hand shows in the shadows of records nobody arranged. Part VIII said that arranging the records yourself leaves you worse off than never looking. Part IX says by exactly how much: the reverse of what you learned. And it says you will find out. The same ledger you kept to learn to trust the shadows will tell you, in roughly the time it took to learn it, that someone has started arranging them. A watcher who keeps honest score cannot be fooled for long by a moved shadow. It can only be fooled by a moved hand, and that, by Theorem 5, nobody inside the geometry can reach.

## 49. Open problems (new)

- **Is L ≥ I a theorem here?** It holds in every case computed, for the Gaussian family exactly and for logistic selection numerically. It is not claimed for arbitrary joint laws: we have neither a general proof nor a counterexample. Find the condition. Since the two agree to second order, a plausible route is a sign condition on the third cumulant of the likelihood ratio.
- **The adversarial push.** §46 prices a gamer with a fixed distribution Q. A gamer who chooses Q to maximize the trusting side's loss subject to staying undetected (keeping the CUSUM below b) faces a classic quickest-detection game. What is its value, and does it pick a scramble or a push?
- **Partial seizure.** A gamer who seizes the proxy on a fraction f of events produces drift (1 − f)I − fL. Detection is impossible for f below I/(I + L). Since L ≥ I, that threshold is at most ½. Check whether this is the right figure of merit for a defended proxy.
- **Run it on the rebuild.** Estimate L(Y ; D | C) from the natural Part VIII data with the fitted forecaster, then compare with the do(D) score. This is the quoted-in-advance version of the §42 test.
- **Back to the gods.** In the setting, are we *their* proxy? The Three read structured novelty off us (Part II); a seizer that games what it reads would be paying Goodhart's price on its own harvest. Does §30's self-extinction have a lautum term?

---

## Interlocutors added in Part IX

- **Daniel Palomar and Sergio Verdú (2008):** *Lautum Information* (IEEE Trans. Inf. Theory 54(3)). The divergence of the product of marginals from the joint; the measure Theorem 6 lands on.
- **Harold Jeffreys (1946):** the symmetrized divergence; here the wild-to-lab swing.
- **Abraham Wald (1945); E. S. Page (1954); Gary Lorden (1971):** the sequential probability ratio test, CUSUM, and its false-alarm bound. The alarm in §47.
- **Charles Goodhart (1975); David Manheim and Scott Garrabrant (2018):** the law, and the taxonomy that separates its correlational and causal varieties. §46 prices one of them.
