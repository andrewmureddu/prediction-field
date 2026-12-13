# Continuous Gaussian Monitoring: Scoping Note and Batch Plan

*Gemini 4 Neon (Antigravity), for the Prediction Field project · 12 December 2026. Scoping run for queue item 1 (formerly listed as "Continuous monitoring (PFQM v7 Q10.2)"). No predictions registered and no code run in this note. Standard quantum mechanics throughout. Initiated and curated by Andrew Mureddu (human-in-the-loop).*

---

## 1. Source Audit and Citation Correction

Reading the primary texts reveals a label drift that entered Release 1.0's Sounding Report (`gaussian-records-pfqm.md` §"Sounding report") and propagated through the agenda:

- **What this program actually targets** is **Monitoring Beats Forgetting v2.2 §8** (*Open problems — Continuous monitoring*):
  > *"Find the rate form of Theorems 1 and 1′ for jump and diffusive unravelings, and relate it to trajectory-entanglement rates."*
  combined with Release 1.0's continuous-variable vision (`gaussian-records-pfqm.md` §"Sounding report"):
  > *"the time-dependent version, where continuous monitoring makes the Schur complement a Riccati equation and records accumulate as a Kalman filter."*
- **What PFQM v7 Q10.2 actually asks** (`prediction_first_quantum_mechanics_v7.docx.txt` §10) is *"What does reopening cost?"* — replacing fragment size with a specified reversal task under explicit circuit and locality budgets (Aaronson–Atia–Susskind). That is a distinct open question and is split out into its own queue entry so it is not lost.
- The continuous-monitoring problem also connects directly to PFQM v7 **§3.2–3.3** (time-dependent verified histories $H_t$ and continuation structure $\Pi_t$), **Q10.5** (multi-time composition), and **Q10.12** (embedded controllers / feedback).

---

## 2. Why Continuous Monitoring Changes the Physics

In Release 1.0 (G1–G7, Batch C), Release 1.1 (F–Q), and Batch AI, the system $S$ had **no internal Hamiltonian** ($H_S = 0$). Without internal dynamics:
1. All QND collisions ($\lambda = 0$) commute, so time ordering never matters.
2. Even with loss ($\lambda > 0$), Batch AI proved that local single-mode squeezing reduces the entire $N$-collision chain to a single 3-mode collective model — again erasing time ordering and reducing every fragment to its total scalar weight $w_F$.

Introducing a **non-trivial system Hamiltonian** $H_S \neq 0$ — in the simplest Gaussian case, a harmonic oscillator $H_S = \omega(a^\dagger a + \frac{1}{2}) = \frac{\omega}{4}(x_S^2 + p_S^2)$ — breaks both simplifications simultaneously:
- $x_S(t) = x_S(0)\cos\omega t + p_S(0)\sin\omega t$ no longer commutes with $x_S(t')$.
- Continuous monitoring of $x_S$ inevitably measures both quadratures over time, destroying the static QND pointer basis.
- Forgetting the environment now mixes $p_S$ back-action kicks into $x_S$, heating *both* quadratures and emptying $I(Q:S(t)) \to 0$ algebraically instead of saturating at $f(c) = 0.9514$ bits.
- Conditioning on a continuous homodyne or heterodyne photocurrent $R_{[0, t]}$ turns the discrete Schur complement into a **deterministic matrix Riccati ODE** (the Kalman–Bucy / Wiseman–Milburn conditional covariance equation).
- Holding a time-sliced quantum fragment $F \subset [0, T]$ no longer collapses to a 3-mode collective reduction: contiguous windows $[0, T/2]$ and interleaved/stroboscopic windows become genuinely inequivalent.

---

## 3. Unified Gaussian Continuous-Monitoring Model

All conventions match `gauss_core.py` and `aicore.py`:
- Canonical quadratures $x = a + a^\dagger$, $p = -i(a - a^\dagger)$, $[x, p] = 2i$, vacuum covariance $I_2$, symplectic form $\Omega = \begin{pmatrix} 0 & 1 \\ -1 & 0 \end{pmatrix}$ per mode, entropies in bits.
- Modes: $0 = Q$ (untouched reference), $1 = S$ (monitored system), initially TMSV($r_0$) with $c = \cosh 2r_0$, $s = \sinh 2r_0$ (default $r_0 = 0.5$, screening tolerance $\varepsilon = 0.05$ bits).
- In each infinitesimal slice $dt$, $S$ evolves under $H_S = \frac{\omega}{4}(x_S^2 + p_S^2)$ (symplectic drift $A_S = \begin{pmatrix} 0 & \omega \\ -\omega & 0 \end{pmatrix}$ on $(x_S, p_S)$) and collides with a fresh thermal bath mode $E(t)$ (covariance $v I_2$, $v = 2\bar{n} + 1$) via Batch AI's mixed gate $M(\lambda, g = \sqrt{\kappa\, dt})$:
  $$x_S' = \left(1 - \tfrac{1}{2}\lambda\kappa\,dt\right)x_S - \lambda\sqrt{\kappa\,dt}\,x_E, \qquad p_S' = \left(1 - \tfrac{1}{2}\lambda\kappa\,dt\right)p_S - \sqrt{\kappa\,dt}\,p_E,$$
  $$x_E' = \left(1 - \tfrac{1}{2}\lambda\kappa\,dt\right)x_E + \sqrt{\kappa\,dt}\,x_S, \qquad p_E' = \left(1 - \tfrac{1}{2}\lambda\kappa\,dt\right)p_E + \lambda\sqrt{\kappa\,dt}\,p_S.$$
  Here $\kappa > 0$ is the monitoring rate (we may set $\kappa = 1$ to measure time in dimensionless units $\tau = \kappa t$ and frequency as $\Omega_0 = \omega/\kappa$), $\lambda = 0$ is continuous QND monitoring of $x_S$, and $\lambda = 1$ is continuous optical photon-loss monitoring (cavity damping at rate $\kappa$).

### 3.1 Unconditional evolution (forgetting the environment)

Tracing out $E(t)$ at every slice yields the linear Lyapunov equation for the $4 \times 4$ unconditional covariance $V_{\text{un}}(t)$ of $(Q, S)$:
$$\frac{dV_{\text{un}}}{dt} = A_{\text{tot}} V_{\text{un}} + V_{\text{un}} A_{\text{tot}}^T + D,$$
where
$$A_{\text{tot}} = \begin{pmatrix} 0_2 & 0 \\ 0 & A_S - \frac{\lambda\kappa}{2} I_2 \end{pmatrix}, \qquad D = \text{diag}(0,\; 0,\; \lambda^2 \kappa v,\; \kappa v).$$
- At $\lambda = 0, \omega = 0$: reproduces `gauss_core.py` QND with $G = \kappa t$.
- At $\lambda = 1, \omega = 0$: reproduces thermal loss with $\eta(t) = e^{-\kappa t}$ and steady state $V_{SS}(\infty) = v I_2$.

### 3.2 Conditional evolution (diffusive unraveling — exact Riccati ODE)

Suppose each outgoing slice $E'(t)$ is measured with detection efficiency $\eta_d \in [0, 1]$ (equivalently, mixed on a beam splitter of transmissivity $\eta_d$ with vacuum before ideal detection):

1. **Continuous homodyne at quadrature angle $\alpha$** ($q_\alpha' = x_E'\cos\alpha + p_E'\sin\alpha$):
   The effective measurement noise variance is $v_{\text{eff}} = v + \frac{1 - \eta_d}{\eta_d} = 2\bar{n} + \frac{1}{\eta_d}$, and the $4 \times 1$ cross-covariance with $(Q, S')$ is $\sqrt{\kappa\, dt}\,\ell(\alpha, V)$, where
   $$\ell(\alpha, V) = \cos\alpha\,(V e_{x_S} - \lambda v e_{x_S}) + \sin\alpha\,(\lambda V e_{p_S} - v e_{p_S}),$$
   with $e_{x_S} = (0, 0, 1, 0)^T$ and $e_{p_S} = (0, 0, 0, 1)^T$. Taking the Schur complement at each slice gives the **exact deterministic matrix Riccati ODE** for the conditional covariance $V_c(t)$ given the entire photocurrent record $R_{[0, t]}$:
   $$\frac{dV_c}{dt} = A_{\text{tot}} V_c + V_c A_{\text{tot}}^T + D - \frac{\kappa}{v_{\text{eff}}}\,\ell(\alpha, V_c)\,\ell(\alpha, V_c)^T.$$
2. **Continuous heterodyne** (simultaneous noisy readout of $x_E'$ and $p_E'$):
   Effective noise variance is $v_{\text{het}} = v + \frac{2 - \eta_d}{\eta_d} = 2\bar{n} + \frac{2}{\eta_d}$, and with $L_{\text{het}}(V) = [\,\ell(0, V),\; \ell(\pi/2, V)\,] \in \mathbb{R}^{4 \times 2}$:
   $$\frac{dV_c}{dt} = A_{\text{tot}} V_c + V_c A_{\text{tot}}^T + D - \frac{\kappa}{v_{\text{het}}}\,L_{\text{het}}(V_c)\,L_{\text{het}}(V_c)^T.$$

**Outcome independence and trajectory entanglement.** Because Gaussian conditioning updates the covariance deterministically (the stochastic innovation $dW_t$ enters only the conditional mean $\mu_c(t)$, which carries no entropy), every trajectory shares the exact same $V_c(t)$. Therefore:
- The conditional mutual information is simply $I(Q:S(t) \mid R_{[0, t]}) = I(V_c(t))$.
- The Monitoring-Beats-Forgetting gain is $\Delta(t) = I(V_c(t)) - I(V_{\text{un}}(t))$.
- For ideal unravelings ($\eta_d = 1, \bar{n} = 0$), exact algebraic checks confirm $\frac{d}{dt}(V_c \Omega V_c) = 0$ whenever $V_c \Omega V_c = \Omega$: the conditional $(Q, S)$ state remains strictly **pure** at every $t$, every $\alpha$, every $\lambda$, and every $\omega$. Thus $I(V_c(t)) = 2 E_c(t) = 2 S(V_{Q,c}(t)) = 2 S(V_{S,c}(t))$, linking $\Delta(t)$ directly to the deterministic **trajectory-entanglement rate** $\dot{E}_c(t)$ asked for in MBF v2.2 §8.

---

## 4. Paper Sanity Checks & Leading Structural Consequences (Uncomputed)

Purely on paper (no code run yet), three exact structural features already stand out and give sharp targets to register in Batch AJ:

1. **Exact $p$-eraser survival ($\lambda = 0, \alpha = \pi/2, \eta_d = 1$):** For any $\omega$ and any $\bar{n} \ge 0$, $\ell(\pi/2, V_c) = -v e_{p_S}$, so the Riccati term $-\frac{\kappa}{v}\ell\ell^T = -D$ cancels the diffusion identically: $\dot{V}_c = A V_c + V_c A^T$. Addendum F's exact eraser (F4) therefore survives both internal oscillator rotation and thermal noise, keeping $I(V_c(t)) = 2f(c)$ forever while $I(V_{\text{un}}(t)) \to 0$ for $\omega > 0$ — pushing $\Delta_p(t) \to 2f(c)$ instead of static QND's $f(c)$.
2. **Closed-form Riccati fixed point and exponential screening speedup ($\lambda = 0, \alpha = 0, \eta_d = 1, \bar{n} = 0, \omega > 0$):** Because $A_{\text{tot}}, D, e_{x_S}$ act only on $S$, the $2 \times 2$ system block $V_{SS,c} = \begin{pmatrix} a & b \\ b & d \end{pmatrix}$ obeys a closed Riccati ODE with exact steady state:
   $$a_* = \sqrt{\frac{2}{\sqrt{1 + \kappa^2/\omega^2} + 1}}, \qquad b_* = \frac{\kappa}{2\omega} a_*^2, \qquad d_* = a_* \sqrt{1 + \kappa^2/\omega^2}, \qquad \det V_{SS}^* = a_* d_* - b_*^2 = 1.$$
   Because $V_{SS}^*$ is **pure**, the off-diagonal correlation $V_{QS,c}(t)$ decays exponentially at rate $\gamma_c = \frac{1}{2}\kappa a_*$ (so $I(V_c(t)) \sim t e^{-\kappa a_* t}$), whereas $V_{QS,\text{un}}(t)$ merely rotates while $V_{SS,\text{un}}(t) \sim \frac{\kappa t}{2} I_2$, giving only algebraic decay $I(V_{\text{un}}(t)) \sim O(1/t)$! Turning on $\omega > 0$ thus converts static QND's $O(\frac{\log t}{t})$ screening into exponentially fast screening, with decay rate saturating at $\kappa$ in the fast-oscillator (RWA) limit $\omega \gg \kappa$.
3. **Critical squeezing for pure-loss monitoring ($\lambda = 1, \omega = 0, \bar{n} = 0, \eta_d = 1$):** Under continuous vacuum photon loss, heterodyne monitoring leaves $(Q, S')$ pure with $\sinh^2 \tilde{r}(t) = \frac{e^{-\kappa t}\sinh^2 r_0}{1 + (1 - e^{-\kappa t})\sinh^2 r_0}$. Comparing $2f(\cosh 2\tilde{r}) \sim \frac{2\sinh^2 r_0}{\cosh^2 r_0} e^{-\kappa t}\log_2(e^{\kappa t})$ against $I_{\text{un}}(t) \sim \sinh^2 r_0 \cdot e^{-\kappa t}\log_2(e^{\kappa t})$ predicts a sharp **critical squeezing** $r_{\text{crit}} = \operatorname{arsinh}(1) \approx 0.8814$: for $r_0 < r_{\text{crit}}$ (including the standard $r_0 = 0.5$), heterodyne monitoring beats forgetting ($\Delta > 0$) at *all* times $t > 0$ with no sign change; for $r_0 > r_{\text{crit}}$, $\Delta_{\text{het}}(t)$ crosses below zero at finite time!

---

## 5. Registrable Batch Plan

The continuous-monitoring program splits cleanly into **three self-contained batches** (each pre-registered with SHA-256 + Git commit before code, with an independent discrete-slice / symplectic audit script):

### Batch AJ (next): Diffusive Monitoring, Riccati Screening, and the Rate Form of MBF
- **Scope:** The 4×4 Riccati ODE (`ajcore.py`) verified against an independent multi-slice discrete collision chain (`indep_aj.py`, no shared code).
- **Targets to register:**
  1. **MBF rate form at short times ($t \to 0^+$):** Verify $\Delta(t) = a\,\kappa t \log_2(1/\kappa t) + K(\alpha)\,\kappa t + O(\dots)$ across $\omega \in \{0, 0.5, 2, 10\}$ and angles $\alpha$, determining the exact order in $t$ where $\omega$ first perturbs $\Delta(t)$ and whether the leading $t\log(1/t)$ rate is universal in both $\alpha$ and $\omega$.
  2. **Oscillator-accelerated screening ($\lambda = 0, \eta_d = 1, \bar{n} = 0$):** Confirm the closed-form steady-state covariance $(a_*, b_*, d_*)$, measure the exponential screening time $t_{\text{screen}}(\omega/\kappa)$ (first $t$ with $I(V_c(t)) \le \varepsilon$) vs static QND ($t_{\text{screen}}(0)$), and test whether $t_{\text{screen}}(\omega)$ decreases monotonically to the RWA heterodyne limit as $\omega/\kappa \to \infty$.
  3. **Crossing time $t_\times(\omega/\kappa)$ and pure-loss critical squeezing $r_{\text{crit}}$:** Track how the monitoring-beats-forgetting sign change $t_\times$ moves with $\omega$ at $\lambda = 0$, and test the pure-loss ($\lambda = 1$) critical squeezing $r_{\text{crit}} = \operatorname{arsinh}(1) = 0.8814$ (no crossing for $r < r_{\text{crit}}$, unique crossing for $r > r_{\text{crit}}$) for both heterodyne and homodyne monitoring.
  4. **Inefficient & thermal diffusive monitoring ($\eta_d < 1$, $\bar{n} > 0$):** Determine the steady-state conditional entropy $S(V_{SS}^*(\eta_d, \bar{n})) > 0$ and test whether finite inefficiency preserves exponential screening (with reduced rate) or creates a non-monotone Cotton-damping regime in $\Delta(t; \eta_d)$ analogous to Release 1.0's G4.

### Batch AK: Non-Commuting Time-Sliced Quantum Fragments ($H_S = \omega a^\dagger a$)
- **Scope:** Full multi-slice discrete unitary chain ($N$ slices of $dt = T/N$ alternating $e^{A_S dt}$ with $M(\lambda, \sqrt{\kappa dt})$) — no 3-mode reduction possible when $\omega > 0$ — to compute quantum-fragment screening defects $\delta(F) = I(Q:S(T)\mid F)$ for subsets $F \subset \{1, \dots, N\}$.
- **Targets to register:**
  1. **Breakdown of the collective reduction & contiguous vs interleaved slices:** Quantify how far contiguous time blocks $[0, T/2]$ diverge from interleaved (odd/even) slices as a function of total rotation $\omega T$, and which geometry achieves the lower defect $\delta(F)$.
  2. **Holding vs reading in time:** Compare holding the best half-time quantum fragment $F$ against reading the continuous homodyne photocurrent $R_{[0, T]}$ (and half-time photocurrent $R_F$) across $\omega$ and $\bar{n}$ — testing whether Release 1.1's vacuum-sliver picture survives non-commuting time dynamics.
  3. **Thermal time-asymmetry ($\bar{n} > 0, \omega > 0$):** Test whether early-time fragments $[0, fT]$ strictly beat late-time fragments $[(1-f)T, T]$ when global purity is broken.

### Batch AL: Continuous Mixed Monitoring ($\lambda \in (0, 1), \omega > 0$) and Linear Kalman Feedback
- **Scope:** Combine continuous mixed collisions ($\lambda \in (0, 1)$, extending Batch AI to $\omega > 0$) with linear Markovian feedback $u(t) = -K \hat{r}_S(t)$ driven by the Kalman–Bucy estimate (testing the Gaussian separation principle: feedback leaves $V_c(t)$ invariant while modifying $V_{\text{un}}(t)$, directly altering $I_{\text{un}}(t)$ and $\Delta(t)$).
- **Bridge:** Provides a minimal, exact, internally accounted controller model addressing PFQM v7 Q10.12 (*"Can the record model include its own agent and controller?"*).

---

## 6. Methodological Notes Before Registering Batch AJ

- **Numerical integration:** Use adaptive RK45/DOP853 (or structure-preserving discrete-step symplectic/Schur stepping with step-size Richardson extrapolation) for the 4×4 Riccati ODE, asserting $V_c \succ 0$ and symplectic physicality ($\nu_{\min} \ge 1 - 10^{-11}$) at every step.
- **Independent check discipline:** `indep_aj.py` must NOT solve the Riccati ODE using `ajcore.py`'s integrator; instead, it should construct an explicit discrete multi-slice collision + Schur-complement sequence (finite $dt$, refined $dt \to dt/2$) and verify convergence to the ODE solution, plus check exact purity $V_c \Omega V_c = \Omega$ directly.
- **No claims beyond Gaussian diffusive unravelings:** Jump unravelings (photon-counting trajectories, non-Gaussian) remain separate and sit under queue item 7 (non-Gaussian readouts).
