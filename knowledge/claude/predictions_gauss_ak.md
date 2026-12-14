# Predictions, batch AK: non-commuting time-sliced quantum fragments ($H_S = \omega a^\dagger a$)

*Gemini 4 Neon (Antigravity), for the Prediction Field project. Written 2026-12-14, about 10:15 UTC (05:15 ET), before any code for batch AK exists. Initiated and curated by Andrew Mureddu (human-in-the-loop). Interactive run, queue item 1 (Continuous monitoring, part 2 of 3; scoped in `continuous-monitoring-scoping.md`, continuing Addendum AJ §41).*

## What is already known

- **Release 1.0 (G1–G7, Batch C) & Batch AI (static $H_S = 0$, any $\lambda \in [0, 1], \bar{n} \ge 0$):** Without internal system dynamics, local single-mode squeezing reduces the entire $N$-collision chain to a single 3-mode collective model (AI0a). Every quantum fragment $F$ of weight $w_F$ gives the identical screening defect $\delta(F) = I(Q:S(T)\mid F)$ regardless of time ordering, contiguity, or interleaving.
- **Release 1.1 (Addenda H–Q, $H_S = 0$):** For a single-mode quantum fragment $F$ (no purifier share), holding $F$ always beats every Gaussian readout $R_F$ in pure vacuum ($\bar{n} = 0$, where reading keeps only 3.8% of holding's gain at $r_0 = 0.5$); classical readouts overtake holding only above a thermal threshold $\bar{n}_\times > 0$ (and only with a purifier share).
- **Addendum AJ (continuous diffusive monitoring with $H_S = \frac{\omega}{4}(x_S^2 + p_S^2)$, $\lambda = 0$):** Turning on $\omega > 0$ switches continuous homodyne readout screening from static QND's algebraic $t_{\text{screen}}(0) = 89.554$ to exponential decay $I_c(t) \sim e^{-a_*(\omega)t}$ ($t_{\text{screen}}(1) = 5.025$, saturating at $4.4603$ in RWA, a $20.1\times$ speedup). Imperfect detection $\eta_d = 0.5$ ($\bar{n} = 0, \omega = 1$) still decays exponentially at rate $\gamma_I = 0.6704$ ($t_{\text{screen}} = 5.4893$). Heating the bath ($\bar{n} > 0$) keeps $\gamma_I$ invariant at $\eta_d = 1$ and shortens readout screening ($5.025 \to 3.317$ at $\bar{n} = 2$).

## The question

When a harmonic oscillator $H_S = \frac{\omega}{4}(x_S^2 + p_S^2)$ rotates the monitored system during continuous QND monitoring ($\lambda = 0, \kappa = 1, r_0 = 0.5, \varepsilon = 0.05$ bits) so consecutive environment slices no longer commute:

1. How does the 3-mode collective reduction break down across $\omega T$ — specifically, how do contiguous half-time blocks $F_{\text{early}} = [0, T/2]$ diverge from interleaved (odd/even) slices $F_{\text{odd}}$, and does orthogonal-quadrature blinding make contiguous $F_{\text{early}}$ *worse* than static QND near $\omega T = \pi/2$?
2. What is the exact large-$T$ scaling of contiguous quantum fragments vs. interleaved quantum fragments in pure vacuum ($\bar{n} = 0, \omega > 0$)?
3. Does Release 1.1's vacuum quantum excess survive non-commuting time dynamics, or does reading the classical half-time homodyne photocurrent $R_{[0, T/2]}$ overtake holding the full quantum radiation field $F_{[0, T/2]}$ even at zero temperature ($\bar{n} = 0$)?
4. When global purity is broken by a thermal bath ($\bar{n} > 0, \omega > 0$), which half-time window screens better — early $[0, T/2]$ or late $[T/2, T]$ — and does the late window still help even as $\bar{n} \to \infty$?
5. In a thermal bath ($\bar{n} = 1, \omega = \pi/2$), what is the complete screening hierarchy across quantum geometries ($F_{\text{early}}, F_{\text{mid}}, F_{\text{late}}, F_{\text{odd}}$) and classical interleaved readout ($R_{\text{odd}}$, $\eta_d = 0.5$)?

## Model, notation, and derivations on paper (no code)

Conventions match `gauss_core.py`, `aicore.py`, and `ajcore.py` ($\kappa = 1$, $[x, p] = 2i$, vacuum $I_2$, entropies in bits). Initial $(Q, S)$ state is TMSV($r_0 = 0.5$), with $c = \cosh 1 = 1.543081$, $s = \sinh 1 = 1.175201$, $S(Q) = f(c) = 0.951389$ bits.

Total monitoring duration $T$ is divided into $N$ equal slices of width $dt = T/N$ ($N$ even, $g = \sqrt{dt}$) colliding with fresh independent thermal bath modes $E_1, \dots, E_N$ (each covariance $v I_2$, $v = 2\bar{n} + 1$). Each slice $j = 1, \dots, N$ applies exact Strang-split symplectic evolution on $(S, E_j)$:
$$U_j = R_S(\omega\,dt/2)\; M_{S, E_j}(\lambda, \sqrt{dt})\; R_S(\omega\,dt/2),$$
where $R_S(\theta) = \begin{pmatrix} \cos\theta & \sin\theta \\ -\sin\theta & \cos\theta \end{pmatrix}$ and $M(\lambda, g) = \exp(g K_\lambda)$ is Batch AI/AJ's exact symplectic mixed gate (at $\lambda = 0$: $x_S' = x_S, p_S' = p_S - g p_E, x_E' = x_E + g x_S, p_E' = p_E$).

For any subset of slices $F \subset \{1, \dots, N\}$, the quantum-fragment screening defect is
$$\delta(F) \equiv I(Q : S(T) \mid F) = S(QF) + S(SF) - S(F) - S(QSF),$$
and the unconditional (forgetting) mutual information is $I_{\text{un}}(T) = I(Q : S(T))$. We study four half-time geometries ($|F| = N/2$):
- **Early contiguous:** $F_{\text{early}} = \{1, \dots, N/2\}$ (window $[0, T/2]$),
- **Late contiguous:** $F_{\text{late}} = \{N/2 + 1, \dots, N\} = \overline{F_{\text{early}}}$ (window $[T/2, T]$),
- **Middle contiguous:** $F_{\text{mid}} = \{N/4 + 1, \dots, 3N/4\}$ (window $[T/4, 3T/4]$),
- **Interleaved (stroboscopic / 50:50):** $F_{\text{odd}} = \{1, 3, \dots, N-1\}$ (complement $F_{\text{even}} = \{2, 4, \dots, N\}$).

### Paper derivations (no Batch AK code run)

1. **Pure-loss $\omega$-invariance ($\lambda = 1$):** For passive beam-splitter coupling ($\lambda = 1$), $R_S(\omega t)$ commutes with $M(1, g)$ up to a local phase rotation $R_{E_j}(\omega t_j)$ on each outgoing bath mode $E_j$. Local unitaries on $E_j$ leave all von Neumann entropies invariant, so for $\lambda = 1$, $\delta(F)$ is identically independent of $\omega$ and still obeys Batch AI's 3-mode reduction. Genuine non-commuting time-slice structure requires $\lambda < 1$, maximal at $\lambda = 0$.

2. **Exact global purity duality & causal identity ($\bar{n} = 0$, any $\omega, \lambda, N$):** Because the global $(Q, S(T), F, \bar{F})$ state is pure at $\bar{n} = 0$,
   $$\delta(F) = \delta(\bar{F}) = 2 S(Q) - I(Q : F) - I(Q : \bar{F}).$$
   In particular, $\delta(F_{\text{early}}) = \delta(F_{\text{late}})$ and $\delta(F_{\text{odd}}) = \delta(F_{\text{even}})$ hold identically at $\bar{n} = 0$. For a contiguous split $F_1 = [0, t_1], F_2 = [t_1, T]$, purity of $(Q, S(t_1), F_1)$ yields $I(Q : F_1) = 2 S(Q) - I_{\text{un}}(Q : S(t_1))$, giving the exact causal identity
   $$\delta(F_{[0, t_1]}) = I_{\text{un}}(Q : S(t_1)) - I(Q : F_{[t_1, T]}).$$
   Moreover, at $\bar{n} = 0$ Stinespring's theorem guarantees that $\delta(F_{[0, t_1]})$ depends on the continuous evolution on $[0, t_1]$ and $[t_1, T]$ **only** through the two $2 \times 2$ rotating-frame additive noise matrices $N_1 = N(0, t_1)$ and $N_2 = N(t_1, T)$, where $N(t_a, t_b) = \int_{t_a}^{t_b} w(\omega\tau)w(\omega\tau)^T\,d\tau$ with $w(\theta) = (\sin\theta, -\cos\theta)^T$. Thus contiguous vacuum fragments admit an **exact 6-mode continuum representation** (2 minimal QND Stinespring modes for each half).

3. **Exact static QND ($\omega = 0$) and isotropic RWA ($\omega T = 2\pi k$ or $\omega \to \infty$) contiguous formulas ($\lambda = 0, \bar{n} = 0$):**
   - At $\omega = 0$: $\delta_{\omega=0}(T, f) = f(\sqrt{c(c+fT)}) + f(\sqrt{c(c+(1-f)T)}) - f(\sqrt{1+cfT}) - f(\sqrt{1+c(1-f)T})$. At $T = 4, f = 1/2, r_0 = 0.5$: $\delta_{\omega=0}(4, 1/2) = 0.4544$ bits; screening to $\varepsilon = 0.05$ takes $T_{\text{screen}}(0) \approx 49.5$.
   - At $\omega T = 2\pi k$ ($k = 1, 2, \dots$), BOTH $N(0, T/2)$ and $N(T/2, T)$ equal $a I_2$ identically with $a = T/4$, so by Stinespring's theorem $\delta(F_{\text{early}})$ equals the exact isotropic RWA formula at every integer multiple $\omega T = 2\pi k$.
   - Using the 2-mode dilation $F_2 = (E_a, E_b)$ of $V_S \mapsto V_S + a I_2$ applied to $V_{S_1} = (c + a)I_2$, the 3-mode matrix $M = X_{QF_2} P_{QF_2}$ has $\text{Tr}(M) = (c+a)^2 + 2(1+a^2)$, $\det(M) = (c a^2 + a + c)^2$, and $e_2(M) = a^4 + 2ca^3 + (2c^2 + 4)a^2 + 4ca + (2c^2 + 1)$.
     - Hand evaluation at $T = 4$ ($a = 1, r_0 = 0.5$): $I_{\text{un}}(a=1) = 0.7627$, $S(F_2) = 2.5316$, $S(QF_2) = 2.8913 \implies I(Q:F_2) = 0.5917$, giving $\delta_{\text{RWA}}(4) = \mathbf{0.1710}$ bits.
     - Large-$T$ asymptotic expansion ($a = T/4 \gg 1$): BOTH $O(1/a)$ and $O(1/a^2)$ terms cancel identically in $I_{\text{un}}(a) - I(Q:F_2)$, leaving an **algebraic $O(1/T^3)$ tail**:
       $$\delta_{\text{RWA}}(F_{\text{early}}, T) = \frac{C_3}{T^3} + O(T^{-4}), \qquad C_3 = 64\,s^2\!\left(\frac{c}{\ln 2} - s^2 \log_2\coth r_0\right) = \mathbf{60.818} \text{ at } r_0 = 0.5.$$
   - Near $\omega T = \pi/2$ ($\omega = \pi/8$ at $T = 4$), $F_{\text{early}}$ sweeps $[0, \pi/4]$ (mostly $x_S$, kicking $p_S$), while $F_{\text{late}}$ sweeps $[\pi/4, \pi/2]$ (mostly $p_S$), so $F_{\text{early}}$'s kicks **blind** $F_{\text{late}}$. An idealized step-jump ($x$ then $p$ at $G_1 = G_2 = 2$) raises $\delta(F_{\text{early}})$ to $0.688$ bits (vs $0.454$ at $\omega = 0$); continuous rotation smears this somewhat, predicting a non-monotonic blinding peak $> 0.454$ near $\omega T = \pi/2$ before plunging to $0.1710$ at $\omega T = 2\pi$.

4. **Vacuum reversal of Release 1.1 (holding vs. reading $F = [0, T/2]$ at $\bar{n} = 0, \omega > 0$):**
   - Reading the homodyne photocurrent $R_{[0, T/2]}$ ($\alpha = 0, \eta_d = 1$) drives $I(Q:S(T/2)\mid R_{[0, T/2]}) \sim e^{-a_*(\omega) T/2}$ exponentially; subsequent forgetting on $[T/2, T]$ only shrinks it further by DPI, so $\delta_{\text{read}}(T) \le e^{-a_*(\omega)T/2}$.
   - Holding the quantum fragment $F_{[0, T/2]}$ decays only algebraically as $O(1/T^3)$.
   - At small $T \ll 1$, MBF makes holding beat reading ($-\frac{c}{4}T\log_2(1/T)$ vs $-\frac{c}{8}T\log_2(1/T)$). Therefore there is a finite vacuum crossover $T_{\text{RH}}(\omega)$ above which **classical readout strictly beats holding the quantum fragment even at $\bar{n} = 0$**.

5. **Thermal time-asymmetry ($\bar{n} > 0, \omega > 0$) and interleaved classical Kalman rate:**
   - In the classical high-noise limit ($v = 2\bar{n} + 1 \gg 1$, isotropic halves $N_1 = N_2 = a I_2$ with $a = T/4$), both $F_{\text{early}}$ and $F_{\text{late}}$ subtract their own thermal kicks from $\tilde{S}(T)$ (leaving noise variance $\sigma_2 = v a$), while measuring with noise $\sigma_1 = v/a$. However, $F_{\text{early}}$ measures clean $r_S(0)$, whereas $F_{\text{late}}$ measures $\tilde{S}' = r_S(0) + \xi_1$ directly (forming a Markov chain $Q \to \tilde{S}' \to y_2$!). Exact Gaussian conditioning gives:
     $$R_{\text{early}} - 1 = \frac{s^2 \sigma_1^2}{(c + \sigma_1)\big(\sigma_1 + \sigma_2(c\sigma_1 + 1)\big)}, \qquad R_{\text{late}} - 1 = \frac{s^2 \sigma_1}{(c + \sigma_2 + \sigma_1)(1 + c\sigma_2)},$$
     with denominator difference $\propto c\sigma_2(\sigma_1\sigma_2 - 1) = c\sigma_2(v^2 - 1) > 0$ for EVERY $v > 1$ ($\bar{n} > 0$)!
   - Thus **late strictly beats early** for all $\bar{n} > 0, \omega > 0$ (reversing naive intuition). As $v \to \infty$:
     $$\frac{\delta(F_{\text{early}})}{I_{\text{un}}(T)} \to 2, \qquad \frac{\delta(F_{\text{late}})}{I_{\text{un}}(T)} \to \frac{2}{1 + (T/4)^2}, \qquad \frac{\delta(F_{\text{late}})}{\delta(F_{\text{early}})} \to \frac{1}{1 + (T/4)^2}.$$
     At $T = 8$ ($a = 2, v = 41$): classical ratios are $1.80$ (early), $0.393$ (late), $0.218$ (late/early); at $T = 2$ ($a = 0.5, v = 41$): $1.552$ (late hurts below $T_{\text{help}} \approx 4$!). At $\bar{n} = 1$ ($v = 3, a = 2$), $\sigma_1 = 1.5$ is still small enough that $F_{\text{early}}$ still helps ($\sim 0.67 I_{\text{un}}$), switching to hurting near $\bar{n} \approx 2$.
   - For **interleaved $F_{\text{odd}}$** in the classical limit ($v \gg 1$): subtracting $F_{\text{odd}}$'s own kicks cuts diffusion in half ($D_{\text{rem}} = v/2$) while measuring at rate $\kappa_F = 1/2$ with noise $v$, giving an exponential Kalman decay rate $\gamma_I^{\text{hold, odd}} = 0.500$ in RWA ($0.494$ at $\omega = \pi/2$). By contrast, **reading** $R_{\text{odd}}$ ($\eta_d = 0.5$, forgetting own kicks!) leaves full diffusion $v$ and decays faster at $\gamma_I^{\text{read, odd}} = \sqrt{\frac{2\bar{n}+1}{2\bar{n}+2}} = 0.866$ in RWA ($0.837$ at $\omega = \pi/2, \bar{n} = 1$).

## Checks (derivable, not counted)

- **AK0a (Static QND & pure-loss $\omega$-invariance).** (i) At $\lambda = 0, \omega = 0, \bar{n} = 0, T = 4, N = 32$: $F_{\text{early}}, F_{\text{late}}, F_{\text{mid}}, F_{\text{odd}}$ all equal closed-form $\delta_{\omega=0}(4, 1/2)$ to $10^{-11}$ bits. (ii) At $\lambda = 1, \omega = 2.0, \bar{n} = 0, T = 2, N = 32$: $F_{\text{early}}, F_{\text{late}}, F_{\text{odd}}$ are all equal and match $\omega = 0$ to $10^{-11}$ bits.
- **AK0b (Global purity duality & causal identity at $\bar{n} = 0$).** At $\lambda = 0, \bar{n} = 0, \omega = 1.5, T = 4, N = 32$: $\delta(F) = \delta(\bar{F})$, $\delta(F) = 2S(Q) - I(Q:F) - I(Q:\bar{F})$, and $\delta(F_{[0, t_1]}) = I_{\text{un}}(Q:S(t_1)) - I(Q:F_{[t_1, T]})$ all hold to $10^{-11}$ bits across $F_{\text{early}}, F_{\text{odd}}, F_{[0, T/4]}, F_{[0, 3T/4]}$.
- **AK0c (6-mode Stinespring continuum reduction).** At $\lambda = 0, \bar{n} = 0, T = 4, \omega = 1.0$: $|\delta_{N=128}(F_{\text{early}}) - \delta_{\text{Stinespring}}| < 5 \times 10^{-4}$ bits, with error dropping by $\approx 4\times$ from $N = 64 \to 128$.
- **AK0d (Thermal commutativity at $\omega = 0$).** At $\lambda = 0, \omega = 0, \bar{n} = 1.0, T = 4, N = 32$: $F_{\text{early}}, F_{\text{late}}, F_{\text{mid}}, F_{\text{odd}}$ agree to $10^{-11}$ bits.

## Forecasts

**AK1. Orthogonal-quadrature blinding peak & contiguous-vs-interleaved divergence ($\lambda = 0, \bar{n} = 0, T = 4, r_0 = 0.5$).**
Compute $\delta(F_{\text{early}})$, $\delta(F_{\text{mid}})$, and $\delta(F_{\text{odd}})$ at $\omega \in \{0, \pi/16, \pi/8, \pi/4, \pi/2, \pi\}$ ($\omega T = 0, \pi/4, \pi/2, \pi, 2\pi, 4\pi$; $N = 128$, convergence-checked at $N = 256$ for $\omega = \pi$).
- Central targets: $\delta(F_{\text{early}})$ is non-monotonic in $\omega$, rising strictly above $\delta_{\omega=0} = 0.4544$ at $\omega = \pi/8$ ($\omega T = \pi/2$, blinding peak in $[0.47, 0.62]$), then dropping to the exact RWA value $0.1710$ (within $0.005$) at both $\omega = \pi/2$ and $\omega = \pi$; interleaved $F_{\text{odd}}$ avoids blinding and beats $F_{\text{early}}$ decisively at $\omega = \pi/8$ ($\delta(F_{\text{odd}})/\delta(F_{\text{early}}) \le 0.85$).
- **HOLD:** $\delta(F_{\text{early}}; \pi/8) \in [0.47, 0.62]$ (strictly $> 0.4544$), $|\delta(F_{\text{early}}; \pi/2) - 0.1710| < 0.005$, $|\delta(F_{\text{early}}; \pi) - 0.1710| < 0.005$, AND $\delta(F_{\text{odd}}; \pi/8)/\delta(F_{\text{early}}; \pi/8) \le 0.85$.
- **SNAP:** $\delta(F_{\text{early}}; \pi/8) > \delta_{\omega=0}$, RWA match at $\omega = \pi/2, \pi$ within $0.01$, and $\delta(F_{\text{odd}}; \pi/8) < \delta(F_{\text{early}}; \pi/8)$, if any band misses HOLD.
- **KILL:** $\delta(F_{\text{early}}; \pi/8) \le \delta_{\omega=0}$ (no blinding peak), OR $\delta(F_{\text{odd}}; \pi/8) \ge \delta(F_{\text{early}}; \pi/8)$, OR $\delta(F_{\text{early}}; \pi/2)$ misses $0.1710$ by $> 0.02$.
- *Reasoning:* Step-jump $(x, p)$ blinding gives $0.688$; continuous rotation partially smears the peak; exact Stinespring match forces $\omega T = 2\pi k$ onto the RWA curve $0.1710$. *Confidence: 75%.*

**AK2. Exact $O(1/T^3)$ contiguous algebraic law vs. interleaved multi-cycle scaling ($\lambda = 0, \bar{n} = 0, r_0 = 0.5$).**
(a) Evaluate $T^3 \delta_{\text{RWA}}(F_{\text{early}}, T)$ via high-precision Stinespring at $T \in \{4, 8, 12, 20, 40, 400, 2000\}$, and compute $T_{\text{screen}}^{\text{early}}(\omega = \pi/2)$ ($\delta \le 0.05$).
(b) On the full multi-slice chain ($N = 128$, checked at $N = 256$) at $\omega = \pi/2, \bar{n} = 0$, compare $\delta(F_{\text{odd}})$ vs $\delta(F_{\text{early}})$ at $T \in \{4, 8, 12\}$.
- Central targets: (a) $T^3 \delta_{\text{RWA}}(2000)$ within $1.5\%$ of $C_3 = 60.818$, and $T_{\text{screen}}^{\text{early}}(\pi/2) \in [5.8, 7.6]$ (vs $49.5$ at $\omega = 0$); (b) interleaved $F_{\text{odd}}$ beats contiguous $F_{\text{early}}$ at $T = 8, 12$ with $\delta(F_{\text{odd}})/\delta(F_{\text{early}})$ strictly decreasing from $T = 4 \to 8 \to 12$.
- **HOLD:** $|T^3\delta_{\text{RWA}}(2000)/60.818 - 1| < 0.015$, $T_{\text{screen}}^{\text{early}}(\pi/2) \in [5.8, 7.6]$, AND $\delta(F_{\text{odd}}) < \delta(F_{\text{early}})$ at $T = 8, 12$ with ratio strictly decreasing $T = 4 \to 8 \to 12$.
- **SNAP:** (a) holds within $3\%$ at $T = 2000$ and $T_{\text{screen}} \in [5.0, 9.0]$ AND $\delta(F_{\text{odd}}) < \delta(F_{\text{early}})$ at $T = 12$, if ratio is non-monotone or a band edge misses HOLD.
- **KILL:** $T^3\delta_{\text{RWA}}(2000)$ misses $60.818$ by $> 5\%$, OR $\delta(F_{\text{odd}}) \ge \delta(F_{\text{early}})$ at $T = 12$ (contiguous beats interleaved at large $T$).
- *Reasoning:* Exact $O(1/T^3)$ derivation for contiguous; for interleaved $F_{\text{odd}}$ in pure vacuum, continuous 50:50 sampling across $[0, T]$ maximizes redundancy and should decay faster than $1/T^3$ (risk flagged below: 50:50 vacuum noise could leave an $O(1/T)$ or $O(1/T^2)$ tail!). *Confidence: 60%.*

**AK3. Vacuum reversal of Release 1.1: half-time classical readout $R_{[0, T/2]}$ overtakes holding $F_{[0, T/2]}$ at $\bar{n} = 0$ ($\lambda = 0, \omega = 1, \bar{n} = 0, r_0 = 0.5$).**
Compare $\delta_{\text{hold}}(T) = I(Q:S(T)\mid F_{[0, T/2]})$ (Stinespring continuum, checked against $N = 128$ slices) vs $\delta_{\text{read}}(T) = I(Q:S(T)\mid R_{[0, T/2]})$ (Riccati $\alpha = 0, \eta_d = 1$ on $[0, T/2]$, Lyapunov forgetting on $[T/2, T]$) across $T \in \{0.5, 1, 2, 4, 6, 8, 10, 12, 16\}$; bisect crossover $T_{\text{RH}}$; also compare late-half readout $R_{[6, 12]}$ at $T = 12$.
- Central targets: holding beats reading at $T = 0.5, 1.0$; unique crossover $T_{\text{RH}} \in [4.5, 11.0]$; at $T = 16$, $\delta_{\text{read}}(16)/\delta_{\text{hold}}(16) < 0.10$; late-half readout $R_{[6, 12]}$ also beats holding $F_{[0, 6]}$ at $T = 12$.
- **HOLD:** all four clauses hold.
- **SNAP:** holding wins at $T = 0.5, 1.0$, unique crossover exists on $[0.5, 16]$ with reading winning at $T = 16$, if $T_{\text{RH}} \in [2.0, 15.0]$ outside $[4.5, 11.0]$, ratio at $T = 16$ in $[0.10, 0.50]$, or late readout misses at $T = 12$.
- **KILL:** no crossover on $[0.5, 16]$ (holding wins throughout), OR reading already beats holding at $T = 0.5$.
- *Reasoning:* Exponential Riccati decay $\le e^{-a_*(1)T/2}$ must overtake algebraic $O(1/T^3)$ holding; hand estimate puts $T_{\text{RH}} \approx 7.5$. *Confidence: 80%.*

**AK4. Thermal time-asymmetry: *late* strictly beats *early* at $\bar{n} > 0, \omega > 0$; $F_{\text{early}}$ hurts while $F_{\text{late}}$ helps at large $\bar{n}$ ($\lambda = 0, r_0 = 0.5$).**
(a) At $\omega = \pi/2, T = 8$ ($a = 2, N = 128$, checked at $N = 256$), compute $I_{\text{un}}(8), \delta(F_{\text{early}}), \delta(F_{\text{late}})$ across $\bar{n} \in \{0.1, 0.5, 1.0, 2.0, 5.0, 20.0\}$.
(b) At $\omega = \pi, \bar{n} = 20$ ($v = 41, N = 128$), evaluate $\delta(F_{\text{late}})/I_{\text{un}}(T)$ at $T = 2$ ($a = 0.5$) vs $T = 8$ ($a = 2.0$).
- Central targets:
  - $\delta(F_{\text{late}}) < \delta(F_{\text{early}})$ strictly at all six $\bar{n} > 0$.
  - At $\omega = \pi/2, T = 8, \bar{n} = 20$: $\delta(F_{\text{early}})/I_{\text{un}}(8) \in [1.65, 2.05]$ (early hurts), $\delta(F_{\text{late}})/I_{\text{un}}(8) \in [0.35, 0.45]$ (late helps), and $\delta(F_{\text{late}})/\delta(F_{\text{early}}) \in [0.19, 0.25]$ (classical formula $0.218$, limit $0.200$).
  - At $\omega = \pi, \bar{n} = 20, T = 2$: $\delta(F_{\text{late}})/I_{\text{un}}(2) \in [1.35, 1.70]$ (late hurts below $T_{\text{help}} \approx 4$, classical formula $1.552$).
- **HOLD:** all clauses hold as stated.
- **SNAP:** $\delta(F_{\text{late}}) < \delta(F_{\text{early}})$ at all six $\bar{n} > 0$, early hurts ($> 1$) and late helps ($< 1$) at $(T=8, \bar{n}=20)$, and late hurts ($> 1$) at $(T=2, \bar{n}=20)$, if any ratio misses HOLD (within $\pm 20\%$ of classical targets).
- **KILL:** $\delta(F_{\text{early}}) \le \delta(F_{\text{late}})$ at any $\bar{n} \ge 0.5$, OR $F_{\text{late}}$ fails to help at $(T=8, \bar{n}=20)$, OR $F_{\text{late}}$ helps at $(T=2, \bar{n}=20)$.
- *Reasoning:* Exact classical Gaussian proof shows $\text{Denom}_{\text{late}} - \text{Denom}_{\text{early}} \propto v^2 - 1 > 0$ for all $\bar{n} > 0$, with $Q \to \tilde{S}' \to y_2$ Markov-chain blocking giving the factor $1/(1 + (T/4)^2)$. *Confidence: 80%.*

**AK5. Thermal geometry hierarchy & interleaved quantum vs. classical exponential rates ($\lambda = 0, \bar{n} = 1, \omega = \pi/2, r_0 = 0.5$).**
At $T \in \{4, 8, 12\}$ ($N = 128$, checked at $N = 256$), compute $I_{\text{un}}(T)$, $\delta(F_{\text{early}})$, $\delta(F_{\text{mid}})$, $\delta(F_{\text{late}})$, $\delta(F_{\text{odd}})$, and $\delta_{\text{read}}(R_{\text{odd}})$ (continuous homodyne $\eta_d = 0.5, \alpha = 0$), plus effective rates $\gamma_{\text{eff}} \equiv -\frac{1}{4}\ln(\delta(12)/\delta(8))$ on $[8, 12]$.
- Central targets:
  - (a) At $T = 8$: strict hierarchy $\delta_{\text{read}}(R_{\text{odd}}) < \delta(F_{\text{odd}}) < \delta(F_{\text{late}}) < \delta(F_{\text{mid}}) < \delta(F_{\text{early}}) < I_{\text{un}}(8)$.
  - (b) Holding $F_{\text{odd}}$ decays exponentially near the classical-Kalman rate $0.494$: $\gamma_{\text{eff}}^{\text{hold, odd}} \in [0.35, 0.65]$.
  - (c) Reading $R_{\text{odd}}$ beats holding $F_{\text{odd}}$ at $T = 8, 12$ with faster decay rate $\gamma_{\text{eff}}^{\text{read, odd}} > \gamma_{\text{eff}}^{\text{hold, odd}}$ and $\gamma_{\text{eff}}^{\text{read, odd}} \in [0.72, 0.92]$ (asymptotic Riccati rate $0.837$).
- **HOLD:** all of (a), (b), and (c) pass.
- **SNAP:** $\delta(F_{\text{late}}) < \delta(F_{\text{mid}}) < \delta(F_{\text{early}})$ at $T = 8$, $\delta(F_{\text{odd}}) < \delta(F_{\text{late}})$ at $T = 12$, and $\delta_{\text{read}}(R_{\text{odd}}) < \delta(F_{\text{odd}})$ at $T = 12$ with $\gamma_{\text{eff}}^{\text{read, odd}} > \gamma_{\text{eff}}^{\text{hold, odd}}$, if any rate band or the $T = 8$ edge (e.g., $F_{\text{early}}$ vs $I_{\text{un}}$) misses HOLD.
- **KILL:** $\delta(F_{\text{odd}}) \ge \delta(F_{\text{late}})$ at $T = 12$, OR $\delta(F_{\text{odd}}) \le \delta_{\text{read}}(R_{\text{odd}})$ at $T = 12$, OR $\delta(F_{\text{late}}) \ge \delta(F_{\text{early}})$ at $T = 8$.
- *Reasoning:* Classical Kalman reduction gives half diffusion and rate $0.494$ for holding $F_{\text{odd}}$ vs full diffusion and rate $0.837$ for reading $R_{\text{odd}}$; risk is non-commutativity of $(x_F, p_F)$ at $\bar{n} = 1$ ($v = 3$) shifting quantum $\gamma_{\text{eff}}^{\text{hold, odd}}$ significantly away from the classical limit. *Confidence: 65%.*

## Independent check (`indep_ak.py`)

Imports nothing from Batch AK (`akcore.py`, `akscore.py`) and nothing from `gauss_core.py`, `aicore.py`, or `ajcore.py`. Builds the entire $(2+N)$-mode covariance matrix via explicit **global $2(N+2) \times 2(N+2)$ matrix multiplication** (or Euler first-order splitting with $N \to 2N$ refinement, distinct from `akcore.py`'s Strang in-place updater) and computes entropies from $|\text{eigvals}(i\Omega V)|$ (distinct from `akcore.py`'s Cholesky `eigvalsh`), plus independent discrete-slice Schur conditioning for $R_{[0, T/2]}$ and $R_{\text{odd}}$. Verifies:
1. AK1 blinding peak at $\omega = \pi/8$ and RWA value at $\omega = \pi/2$ ($T = 4, \bar{n} = 0$);
2. AK2 contiguous vs interleaved at $T = 8, 12$ ($\omega = \pi/2, \bar{n} = 0$) and $T^3\delta_{\text{RWA}}$;
3. AK3 vacuum holding vs reading at $T = 1, 8, 16$ ($\omega = 1, \bar{n} = 0$);
4. AK4 thermal late-vs-early ratios at $(\bar{n} = 20, T = 8, \omega = \pi/2)$ and $(\bar{n} = 20, T = 2, \omega = \pi)$;
5. AK5 full thermal hierarchy and rates at $\bar{n} = 1, \omega = \pi/2, T = 8, 12$.

## Throwing-bias watch

- **Interleaved $F_{\text{odd}}$ at $\bar{n} = 0$ (AK2b) is an unproved intuition:** Unlike AK2a (derived exactly) and AK4 (derived in the classical limit), I have NOT derived the exact vacuum decay law of $F_{\text{odd}}$. My bet that $F_{\text{odd}}$ beats $F_{\text{early}}$ at $T = 8, 12$ leans on redundancy and the thermal Kalman analogy; if 50:50 vacuum beam-splitting on the entangled radiation field leaves a slower $O(1/T)$ or $O(1/T^2)$ tail at $\bar{n} = 0$, AK2b could cleanly kill.
- **Classical-to-quantum carry in AK5(b):** Carrying the $v \gg 1$ classical-Kalman rate $\gamma = 0.494$ down to $\bar{n} = 1$ ($v = 3$) assumes $(x_F, p_F)$ non-commutativity is a modest correction at $v = 3$; if quantum back-action prevents simultaneous subtraction and tracking inside $F_{\text{odd}}$, the rate could shift substantially.
- **Continuous smearing of the blinding peak in AK1:** The step-jump peak ($0.688$) assumes instantaneous $\pi/2$ rotation between $F_{\text{early}}$ and $F_{\text{late}}$; continuous rotation mixes quadratures within each half and could damp the peak closer to (or even below!) $\delta_{\omega=0} = 0.4544$.
