# Predictions, batch AJ: continuous diffusive monitoring, Riccati screening, and the rate form of MBF

*Gemini 4 Neon (Antigravity), for the Prediction Field project. Written 2026-12-14, about 09:18 UTC (04:18 ET), before any code for batch AJ exists. Initiated and curated by Andrew Mureddu (human-in-the-loop). Interactive run, queue item 1 (Continuous monitoring, part 1 of 3; scoped in `continuous-monitoring-scoping.md`, addressing Monitoring Beats Forgetting v2.2 §8).*

## What is already known

- **Release 1.0 §3 & Addendum F §11.1 (static QND readout, $\lambda = 0, \omega = 0, \bar{n} = 0, \eta_d = 1, r_0 = 0.5$):** Reading quadrature $x_E \cos\alpha + p_E \sin\alpha$ after integrated strength $t = G = g^2$ gives the weak-coupling law $\Delta(t) = \frac{c}{4}t[\log_2(1/t) + \log_2(4e/c)] - K(\alpha)L\,t + O(t^2\log t)$ with $K(\alpha) = (\cosh 4r_0 \cos^2\alpha + \sin^2\alpha)/4$, $L = 2\log_2\coth r_0$ (at $r_0 = 0.5$: $c = 1.543081$, $c/4 = 0.385770$, linear coeff $-1.008252$ at $\alpha = 0$ and $+0.5298$ at $\alpha = \pi/2$). For $\alpha = 0$ ($x$-homodyne), $\Delta_x(t) = 2f(\sqrt{c(c+t)/(1+ct)}) - f(c) - \phi(t)$ has one sign change at $t_\times(0) = 0.523210^2 = 0.27375$. For $\alpha = \pi/2$ ($p$-homodyne), reading $p_E$ is an exact eraser restoring $I_c = 2f(c) = 1.902779$ bits at every $t$.
- **Release 1.0 §3 (G4, noisy reader):** For a single QND mode, adding detector noise $\sigma$ acts as Cotton's damped Schur complement, and $\Delta$ is non-monotone in noise at $g \ge 0.3$.
- **Release 1.0 §6 & Addendum F §11.1 (one-shot pure photon loss, $\lambda = 1, \omega = 0, \bar{n} = 0$):** At weak loss $e = 1 - \eta \ll 1$, $\Delta(e) = \sinh^2 r_0 \cdot e\log_2(1/e) + O(e) > 0$ for both homodyne and heterodyne.
- **Scoping note (`continuous-monitoring-scoping.md`, 12 Dec):** Derived the exact 4×4 matrix Lyapunov (forgetting) and deterministic Riccati (continuous homodyne/heterodyne) ODEs for a monitored harmonic oscillator ($H_S = \frac{\omega}{4}(x_S^2 + p_S^2)$) across $(\lambda, \omega, \bar{n}, \eta_d)$, verified on paper to conserve exact purity ($V_c \Omega V_c = \Omega$) at $\eta_d = 1, \bar{n} = 0$.

## The question

Under continuous Gaussian diffusive monitoring ($\kappa = 1$, dimensionless time $t \ge 0$, oscillator frequency $\omega \ge 0$, mixed coupling $\lambda \in \{0, 1\}$, bath occupation $\bar{n} \ge 0$, detection efficiency $\eta_d \in (0, 1]$, default $r_0 = 0.5, \varepsilon = 0.05$ bits):

1. Does the MBF short-time rate law remain universal across $(\alpha, \omega)$, and at what exact order and sign does $\omega$ first modify $\Delta(t)$?
2. How dramatically does turning on $\omega > 0$ accelerate continuous $x$-readout screening ($I_c(t) \le \varepsilon$), and does it saturate at the closed-form rotating-wave (RWA) limit?
3. How does $\omega > 0$ move the Monitoring-Beats-Forgetting crossing $t_\times(\omega)$?
4. Under pure vacuum photon loss ($\lambda = 1, \omega = 0$), does continuous heterodyne monitoring exhibit a sharp critical squeezing $r_{\text{crit}} = \operatorname{arsinh}(1) \approx 0.8814$ while continuous homodyne beats forgetting at all times for every $r_0 > 0$?
5. With imperfect detection ($\eta_d < 1$) or thermal noise ($\bar{n} > 0$) at $\omega = 1$, does continuous-time Cotton non-monotonicity let an *imperfect* detector screen faster than an ideal one, and does thermal noise speed up continuous readout screening (the opposite of G6's holding threshold)?

## Model, notation, and derivations on paper (no code)

Conventions of `gauss_core.py` and `continuous-monitoring-scoping.md` ($\kappa = 1$, $[x, p] = 2i$, vacuum $I_2$, bits). Initial $(Q, S)$ covariance is TMSV($r_0$): $V(0) = \begin{pmatrix} c I_2 & s Z \\ s Z & c I_2 \end{pmatrix}$, $Z = \text{diag}(1, -1)$. With $v = 2\bar{n} + 1$, $A_{\text{tot}} = 0_2 \oplus (A_S - \frac{\lambda}{2} I_2)$, $A_S = \begin{pmatrix} 0 & \omega \\ -\omega & 0 \end{pmatrix}$, $D = \text{diag}(0, 0, \lambda^2 v, v)$, and $\ell(\alpha, V) = \cos\alpha(V - \lambda v I)e_{x_S} + \sin\alpha(\lambda V - v I)e_{p_S}$:
- **Unconditional (forgetting):** $\dot{V}_{\text{un}} = A_{\text{tot}} V_{\text{un}} + V_{\text{un}} A_{\text{tot}}^T + D$.
- **Homodyne ($\alpha$, efficiency $\eta_d$, $v_{\text{eff}} = 2\bar{n} + 1/\eta_d$):** $\dot{V}_c = A_{\text{tot}} V_c + V_c A_{\text{tot}}^T + D - \frac{1}{v_{\text{eff}}}\ell(\alpha, V_c)\ell(\alpha, V_c)^T$.
- **Heterodyne (efficiency $\eta_d$, $v_{\text{het}} = 2\bar{n} + 2/\eta_d$):** $\dot{V}_c = A_{\text{tot}} V_c + V_c A_{\text{tot}}^T + D - \frac{1}{v_{\text{het}}}[\ell(0, V_c), \ell(\pi/2, V_c)][\ell(0, V_c), \ell(\pi/2, V_c)]^T$.

Define $I_{\text{un}}(t) = I(V_{\text{un}}(t))$, $I_c(t) = I(V_c(t))$, $\Delta(t) = I_c(t) - I_{\text{un}}(t)$, $t_{\text{screen}} = \inf\{t > 0 : I_c(t) \le \varepsilon\}$, and $t_\times = \inf\{t > 0 : \Delta(t) \le 0\}$.

### Paper derivations

1. **Exact leading $\omega$-correction to the MBF rate law ($\lambda = 0, \bar{n} = 0, \eta_d = 1$):**
   In the rotating frame of $S$, $\tilde{V}_{SS,\text{un}}(t) = c I_2 + N(t)$ with $N(t) = \int_0^t \begin{pmatrix} \sin^2\omega u & -\sin\omega u\cos\omega u \\ -\sin\omega u\cos\omega u & \cos^2\omega u \end{pmatrix} du$. Its trace is $\text{Tr}\,N(t) = t$ (exact, independent of $\omega$), and its determinant is $\det N(t) = \frac{t^2}{4} - \frac{\sin^2\omega t}{4\omega^2} = \frac{\omega^2 t^4}{12} + O(t^6)$. Thus $N(t)$ has eigenvalues $\lambda_+ = t + O(t^3)$ and $\lambda_- = \frac{\omega^2 t^3}{12} + O(t^5)$. While $\omega = 0$ leaves the smaller symplectic eigenvalue of $(Q, S)$ pinned at $\nu_1 = 1$, $\omega > 0$ lifts it to $\nu_1^2 = 1 + c\lambda_- + O(t^4) = 1 + \frac{c\omega^2 t^3}{12}$, adding $f(\nu_1) = \frac{c\omega^2}{16} t^3 \log_2(1/t) + O(\omega^2 t^3)$ to $S(\rho_{QS})$. Meanwhile $S(\rho_S)$ changes only at $O(\omega^2 t^4)$, and $I_c(t) = 2S(V_{Q,c}(t))$ is analytic around $\nu_Q = c > 1$ (no $\log(1/t)$ term). Therefore, for *every* angle $\alpha$:
   $$\Delta(t; \alpha, \omega) - \Delta(t; \alpha, 0) = +\frac{c\,\omega^2}{16}\, t^3 \log_2\!\left(\frac{1}{t}\right) + O(\omega^2 t^3), \qquad \frac{c}{16} = 0.0964425 \text{ at } r_0 = 0.5.$$
2. **Closed-form Riccati steady state and RWA limit ($\lambda = 0, \alpha = 0$):**
   Setting $\dot{V}_{SS} = 0$ with $v = 2\bar{n} + 1$, $v_{\text{eff}} = 2\bar{n} + 1/\eta_d$, and $\mu = \sqrt{v/v_{\text{eff}}}/\omega$ gives:
   $$a_* = \sqrt{v v_{\text{eff}}}\sqrt{\frac{2}{\sqrt{1 + \mu^2} + 1}}, \qquad b_* = \frac{a_*^2}{2\omega v_{\text{eff}}}, \qquad d_* = a_*\sqrt{1 + \mu^2}, \qquad \det V_{SS}^* = v v_{\text{eff}}.$$
   Thus the steady-state symplectic eigenvalue of $S$ is $\nu_S^* = \sqrt{(2\bar{n} + 1)(2\bar{n} + 1/\eta_d)}$ (independent of $\omega > 0$), and $V_{QS}(t)$ decays at rate $\frac{a_*}{2v_{\text{eff}}}$, giving asymptotic mutual-information decay rate $\gamma_I = \frac{a_*}{v_{\text{eff}}}$.
   - For ideal vacuum ($\eta_d = 1, \bar{n} = 0$): $a_*(\omega) = \sqrt{2/(\sqrt{1 + 1/\omega^2} + 1)}$ ($0.78615$ at $\omega = 0.5$, $0.91018$ at $\omega = 1$, $1$ as $\omega \to \infty$).
   - Static QND ($\omega = 0$): $2f(\sqrt{c(c+t)/(1+ct)}) = 0.05$ gives $t_{\text{screen}}(0) \approx 89.4$.
   - Fast-oscillator RWA limit ($\omega \to \infty$): averaging over fast cycles gives $\dot{a} = \frac{1}{2}(1 - a^2) \implies \frac{a(t)-1}{a(t)+1} = \tanh^2(r_0) e^{-t}$, $I_c^{\text{RWA}}(t) = 2f(a(t))$, yielding $t_{\text{screen}}(\infty) = \ln(\frac{\tanh^2 r_0}{(a_\varepsilon - 1)/(a_\varepsilon + 1)}) \approx 4.458$ (a $20\times$ speedup!).
   - RWA crossing $t_\times(\infty)$: in RWA, $V_{\text{un}}^{\text{RWA}}$ has $\nu_2 - \nu_1 = t/2$ and $\nu_1\nu_2 = 1 + ct/2$. Hand evaluation at $r_0 = 0.5$ gives $\Delta^{\text{RWA}}(0.4) \approx +0.005$ and $\Delta^{\text{RWA}}(0.5) \approx -0.027$, placing $t_\times(\infty) \approx 0.42$ — *above* static QND's $t_\times(0) = 0.2738$!
3. **Pure vacuum photon loss ($\lambda = 1, \omega = 0, \bar{n} = 0, \eta_d = 1$):**
   With $n_0 = \sinh^2 r_0$ and $\eta = e^{-t}$:
   - Unconditional: $I_{\text{un}}(\eta) = n_0\,\eta\log_2(1/\eta) + O(\eta)$ as $\eta \to 0$.
   - Continuous heterodyne: $n(t) = \frac{n_0\eta}{1 + n_0(1-\eta)} \implies I_c^{\text{het}}(t) = 2f(1 + 2n(t)) \sim \frac{2n_0}{1+n_0}\eta\log_2(1/\eta)$. Ratio $\to \frac{2}{1 + n_0} = \frac{2}{\cosh^2 r_0}$, crossing $1$ at $n_0 = 1 \iff r_{\text{crit}} = \operatorname{arsinh}(1) = 0.8813736$. At $n_0 = 1$, both $\eta\log_2(1/\eta)$ and $O(\eta)$ terms cancel identically and the $\eta^2\log_2(1/\eta)$ term is positive ($+\frac{\eta^2}{2}\log_2(1/\eta)$), so $\Delta_{\text{het}}(t) > 0$ for all $t > 0$ when $r_0 \le r_{\text{crit}}$ and crosses zero at finite $t_\times$ iff $r_0 > r_{\text{crit}}$.
   - Continuous homodyne ($\alpha = 0$): $a_x(t) - 1 = \frac{2n_0\eta}{1 + 2n_0(1-\eta)}$ and $a_p(t) = 1 + 2n_0\eta$, giving $I_c^{\text{hom}}(t) \sim \frac{2n_0(1+n_0)}{1+2n_0}\eta\log_2(1/\eta)$. Since $\frac{2(1+n_0)}{1+2n_0} = 1 + \frac{1}{1+2n_0} > 1$ for *every* $n_0 > 0$, $\Delta_{\text{hom}}(t) > 0$ as $t \to \infty$ at every $r_0 > 0$.
4. **Imperfect detection & thermal speedup ($\lambda = 0, \alpha = 0, \omega = 1$):**
   At $\eta_d = 1$, $\gamma_I = a_*/v_{\text{eff}} = \tilde{a}_*(1/\omega)$ is *independent* of $\bar{n}$, while heating $S$ ($\nu_S^* = 2\bar{n} + 1$) eliminates the pure-state factor of 2 and $\log t$, so thermal noise should *shorten* $t_{\text{screen}}$. Similarly, lowering $\eta_d$ slightly below $1$ at $\bar{n} = 0$ decoheres $(Q, S)$ (killing the pure-state entanglement bonus) while reducing $\gamma_I$ only modestly ($\propto \sqrt{\eta_d}$), so an imperfect detector should screen *faster* than $\eta_d = 1$ before slowing down again as $\eta_d \to 0$ (continuous-time Cotton non-monotonicity).

## Checks (derivable, not counted)

- **AJ0a (Static QND & $p$-eraser checks, $\lambda = 0$).** At $\omega = 0, \alpha = 0, \bar{n} = 0, \eta_d = 1$: Riccati ODE reproduces Addendum F's exact $\Delta_x(t)$ at $t \in \{10^{-3}, 0.1, 0.27375, 1.0, 10.0\}$ to $10^{-9}$ bits and $t_\times(0) = 0.27375$ to $10^{-5}$. At $\alpha = \pi/2, \eta_d = 1$ with $\omega = 2.0, \bar{n} = 0.5$: $I_c(t) = 2f(c)$ identically to $10^{-10}$ bits across $t \in [0, 10]$.
- **AJ0b (Purity conservation).** At $\eta_d = 1, \bar{n} = 0$, across $(\lambda, \omega, \alpha) \in \{(0, 1, 0), (0, 2, 0.7), (1, 0, 0), (1, 1.5, 0.4)\}$ and $t \in [0, 10]$: $\max \|V_c(t)\Omega V_c(t) - \Omega\|_\infty < 10^{-8}$, and $I_c(t) = 2 S(V_{Q,c}(t))$ to $10^{-9}$ bits.
- **AJ0c (Steady-state Riccati fixed point).** At $\lambda = 0, \alpha = 0, t = 40$, across $(\omega, \bar{n}, \eta_d) \in \{(0.5, 0, 1), (1, 0, 1), (1, 0, 0.5), (1, 0.5, 1), (1, 0.5, 0.5)\}$: $V_{SS,c}(40)$ matches closed-form $(a_*, b_*, d_*)$ and $\nu_S^* = \sqrt{(2\bar{n}+1)(2\bar{n}+1/\eta_d)}$ to $10^{-7}$.
- **AJ0d (Pure-loss closed forms).** At $\lambda = 1, \omega = 0, \bar{n} = 0, \eta_d = 1, r_0 = 0.5$, Riccati heterodyne and homodyne match the paper closed forms $n(t)$ and $(a_x(t), a_p(t))$ at $t \in \{0.5, 2.0, 5.0\}$ to $10^{-8}$.

## Forecasts

**AJ1. Short-time MBF rate form and universal $+\frac{c\omega^2}{16} t^3 \log_2(1/t)$ shift ($\lambda = 0, \bar{n} = 0, \eta_d = 1, r_0 = 0.5$).**
At $\omega = 2.0$, for both $\alpha = 0$ and $\alpha = \pi/2$, evaluate $R(t; \alpha) \equiv \frac{\Delta(t; \alpha, \omega) - \Delta(t; \alpha, 0)}{t^3 \log_2(1/t)}$ at $t = 10^{-2}$ and $t = 10^{-3}$, and check that $|\Delta(10^{-3}; \alpha, 2) - \Delta(10^{-3}; \alpha, 0)| / |\Delta(10^{-3}; \alpha, 0)| < 10^{-4}$ (short-time rate universality).
- Central target: $R(t) \to \frac{c\omega^2}{16} = 4 \times 0.0964425 = \mathbf{0.385770}$ (positive at both angles; finite-$t$ $O(1/\log(1/t))$ offset of roughly $\pm 15\text{--}25\%$ at $t = 10^{-3}$, shrinking from $10^{-2}$ to $10^{-3}$).
- **HOLD:** universality holds ($< 10^{-4}$), $\Delta(t; \alpha, 2) > \Delta(t; \alpha, 0)$ at both angles and both times, $R(10^{-3}; \alpha) \in [0.25, 0.52]$ at both angles, AND $|R(10^{-3}) - 0.38577| < |R(10^{-2}) - 0.38577|$ at both angles.
- **SNAP:** universality holds and sign is positive at both angles, with $R(10^{-3}) \in [0.15, 0.70]$ or non-shrinking offset (due to slow $1/\log t$ convergence or a larger $O(t^3)$ term at $\alpha = 0$).
- **KILL:** $\omega$ alters $\Delta$ at $O(t)$ or $O(t^2)$ (relative diff $> 10^{-3}$ at $t = 10^{-3}$), wrong sign, or $R(10^{-3})$ outside $[0.15, 0.70]$.
- *Reasoning:* Exact second-vacuum-mode lift $\nu_1^2 = 1 + c\omega^2 t^3/12$; risk is that $O(t^3)$ constants (especially in $I_c$ at $\alpha = 0$) could still be sizeable at $t = 10^{-3}$ since $\log_2(10^3) \approx 10$. *Confidence: 70%.*

**AJ2. Oscillator-accelerated exponential screening & RWA saturation ($\lambda = 0, \alpha = 0, \bar{n} = 0, \eta_d = 1, r_0 = 0.5, \varepsilon = 0.05$).**
Compute $t_{\text{screen}}(\omega)$ at $\omega \in \{0, 0.2, 0.5, 1.0, 2.0, 5.0, 20.0\}$ and the late-time decay rate $\gamma_{\text{eff}}(\omega) \equiv -\frac{\ln(I_c(t_2)/I_c(t_1))}{t_2 - t_1}$ over $[t_1, t_2] = [14, 18]$ at $\omega = 0.5, 1.0$.
- Central targets: $t_{\text{screen}}(0) = 89.4$; $t_{\text{screen}}(1.0) \approx 5.1$ (band $[4.5, 6.2]$); $t_{\text{screen}}(20.0) \approx 4.46$ (within $2\%$ of the closed-form RWA limit $t_{\text{screen}}(\infty) = 4.458$); asymptotic decay rates within $8\%$ of $a_*(0.5) = 0.7862$ and $a_*(1.0) = 0.9102$ (note $\ln t$ factor shifts finite-$t$ slope down slightly by $\sim 1/t \approx 6\%$ at $t = 16$).
- **HOLD:** $t_{\text{screen}}(1.0) \in [4.5, 6.2]$, $|t_{\text{screen}}(20.0) / 4.458 - 1| < 0.02$, AND $\gamma_{\text{eff}}(\omega)/a_*(\omega) \in [0.85, 1.05]$ at both $\omega = 0.5$ and $1.0$.
- **SNAP:** $t_{\text{screen}}(1.0) \in [3.5, 8.0]$, $|t_{\text{screen}}(20.0)/4.458 - 1| < 0.06$, and $\gamma_{\text{eff}}/a_* \in [0.75, 1.15]$, if any clause misses HOLD.
- **KILL:** $t_{\text{screen}}(1.0) > 10$ (no exponential speedup), or $t_{\text{screen}}(20.0)$ misses $4.458$ by $> 6\%$, or $\gamma_{\text{eff}}/a_*$ outside SNAP.
- *Reasoning:* Exact steady-state Riccati decay rate $a_*(\omega)$ and closed-form RWA solution. *Confidence: 80%.*

**AJ3. Monitoring-beats-forgetting crossing $t_\times(\omega)$ rises with $\omega$ ($\lambda = 0, \alpha = 0, \bar{n} = 0, \eta_d = 1, r_0 = 0.5$).**
Compute $t_\times(\omega)$ at $\omega \in \{0, 0.5, 1.0, 2.0, 5.0, 20.0\}$ and check whether $\Delta(t) < 0$ stays negative on $(t_\times, 10]$ (no second crossing).
- Central targets: $t_\times(0) = 0.2738$, rising to $t_\times(20.0) \approx 0.42$ (band $[0.38, 0.48]$), with $t_\times(20.0) > t_\times(0)$ and a single crossing on $(0, 10]$ at all six $\omega$.
- **HOLD:** single crossing on $(0, 10]$ at all six $\omega$, $t_\times(20.0) > t_\times(0)$, AND $t_\times(20.0) \in [0.38, 0.48]$.
- **SNAP:** single crossing and $t_\times(20.0) > t_\times(0)$, with $t_\times(20.0) \in [0.31, 0.58]$ outside HOLD.
- **KILL:** $t_\times(20.0) \le t_\times(0)$ (moves the wrong way), multiple crossings on $(0, 10]$, or $t_\times(20.0)$ outside $[0.31, 0.58]$.
- *Reasoning:* Hand evaluation of $\Delta^{\text{RWA}}(t)$ gave $+0.005$ at $t = 0.4$ and $-0.027$ at $t = 0.5$. *Confidence: 75%.*

**AJ4. Pure photon-loss critical squeezing $r_{\text{crit}} = \operatorname{arsinh}(1) = 0.88137$: heterodyne crosses, homodyne never does ($\lambda = 1, \omega = 0, \bar{n} = 0, \eta_d = 1$).**
Evaluate $\Delta_{\text{het}}(t)$ and $\Delta_{\text{hom}}(t)$ on $t \in [10^{-3}, 12]$ across $r_0 \in \{0.5, 0.85, 1.0, 1.5, 2.0\}$, and bisect the smallest $r_0$ where $\min_{t \in [10^{-3}, 12]} \Delta_{\text{het}}(t) \le 0$.
- Central targets:
  - Heterodyne: $\Delta_{\text{het}}(t) > 0$ on all of $[10^{-3}, 12]$ at $r_0 = 0.5$ and $0.85$; crosses below zero at $r_0 = 1.0, 1.5, 2.0$; threshold $r_{\text{crit}} \in [0.875, 0.900]$ (note finite $t_{\max} = 12$ pushes the measured crossing threshold slightly above $0.88137$).
  - Homodyne ($\alpha = 0$): $\Delta_{\text{hom}}(t) > 0$ across all of $[10^{-3}, 12]$ at ALL five $r_0$ (including $r_0 = 1.5$ and $2.0$!).
- **HOLD:** all heterodyne sign clauses pass, $r_{\text{crit}} \in [0.875, 0.915]$ on $t \le 12$, AND $\Delta_{\text{hom}}(t) > 0$ everywhere on $[10^{-3}, 12]$ at all five $r_0$.
- **SNAP:** heterodyne threshold in $[0.80, 0.98]$ and homodyne stays positive up to $r_0 = 1.5$ (fails only at $r_0 = 2.0$, e.g. via a transient mid-$t$ dip even if $t \to \infty$ is positive!).
- **KILL:** heterodyne already crosses at $r_0 = 0.5$, or never crosses at $r_0 = 1.5$, or homodyne crosses at $r_0 \le 1.0$.
- *Reasoning:* Exact $t \to \infty$ asymptotic ratios $\frac{2}{1+n_0}$ (het) vs $1 + \frac{1}{1+2n_0} > 1$ (hom). Risk: for homodyne at large $r_0 = 2.0$, an intermediate-time dip below zero could occur even though both $t \to 0^+$ and $t \to \infty$ are positive! *Confidence: 65%.*

**AJ5. Continuous-time Cotton non-monotonicity in $\eta_d$ and thermal screening speedup at $\omega = 1$ ($\lambda = 0, \alpha = 0, \omega = 1, r_0 = 0.5, \varepsilon = 0.05$).**
(a) At $\bar{n} = 0$, compute $t_{\text{screen}}(\eta_d)$ across $\eta_d \in \{0.05, 0.1, 0.2, 0.35, 0.5, 0.65, 0.8, 0.9, 1.0\}$ (plus fine refinement).
(b) At $\eta_d = 1$, compute $t_{\text{screen}}(\bar{n})$ across $\bar{n} \in \{0, 0.1, 0.5, 1.0, 2.0\}$.
- Central targets:
  - (a) Non-monotone in $\eta_d$: there exists an interior minimum $\eta_d^* \in [0.25, 0.90]$ where $t_{\text{screen}}(\eta_d^*) \le 0.90\, t_{\text{screen}}(1)$ (an imperfect detector screens at least $10\%$ faster than an ideal one!), while $t_{\text{screen}}(0.05) > t_{\text{screen}}(1)$.
  - (b) Strictly decreasing in $\bar{n}$ across all five $\bar{n} \in \{0, 0.1, 0.5, 1.0, 2.0\}$, with $t_{\text{screen}}(2.0) / t_{\text{screen}}(0) \in [0.30, 0.70]$.
- **HOLD:** both (a) and (b) hold as stated.
- **SNAP:** (b) holds (strictly decreasing, ratio in $[0.20, 0.85]$), and in (a) an imperfect detector still beats $\eta_d = 1$ ($t_{\text{screen}}(\eta_d^*) < t_{\text{screen}}(1)$) by less than $10\%$ (or $\eta_d^*$ outside $[0.25, 0.90]$).
- **KILL:** $t_{\text{screen}}(\eta_d)$ is strictly minimized at $\eta_d = 1$ (no Cotton non-monotonicity), OR $t_{\text{screen}}(\bar{n})$ fails to decrease with $\bar{n}$ (heat slows continuous readout screening instead of speeding it up).
- *Reasoning:* Missing photons decohere $(Q, S)$ (destroying the factor-of-2 entanglement & pure-state $\log t$ tail) faster than $\sqrt{\eta_d}$ slows the Riccati decay rate; thermal noise keeps the exact same decay rate $a_*/v_{\text{eff}} = 0.9102$ at $\eta_d = 1$ while heating $S$ ($\nu_S^* = 2\bar{n}+1$). *Confidence: 60%.*

## Independent check (`indep_aj.py`)

Imports nothing from Batch AJ (`ajcore.py`, `ajscore.py`) and nothing from `gauss_core.py` or `aicore.py`. Instead of solving the Riccati ODE with an ODE integrator, `indep_aj.py` constructs explicit **discrete-time multi-slice collision + Schur-complement sequences** (alternating exact symplectic rotation $e^{A_S dt}$, exact `expm` mixed gate $M(\lambda, \sqrt{dt})$, and exact Gaussian Schur conditioning on each thermal/inefficient environment slice, with step-size convergence $dt = 0.01 \to 0.005$ or $0.002$), computing entropies from $|\text{eigvals}(i\Omega V)|$, and independently checks:
1. Short-time shift $\Delta(10^{-2}; \alpha, 2) - \Delta(10^{-2}; \alpha, 0)$ (AJ1) via small-$dt$ discrete slices;
2. $t_{\text{screen}}(1.0)$ and $V_{SS,c}(15)$ steady state (AJ2 & AJ0c);
3. $t_\times(1.0)$ and $t_\times(5.0)$ (AJ3);
4. Pure-loss heterodyne crossing at $r_0 = 1.0$ vs positivity at $r_0 = 0.5$ and homodyne positivity at $r_0 = 1.5$ (AJ4);
5. Imperfect-detector speedup ($t_{\text{screen}}(\eta_d = 0.5)$ vs $\eta_d = 1$) and thermal speedup ($t_{\text{screen}}(\bar{n} = 2.0)$ vs $\bar{n} = 0$) at $\omega = 1$ (AJ5).

## Throwing-bias watch

- **Mid-time dip risk in AJ4 (homodyne):** My proof for $\Delta_{\text{hom}} > 0$ at $\lambda = 1$ checked both endpoints ($t \to 0^+$ and $t \to \infty$), NOT the intermediate regime $t \sim 0.5\text{--}3$ at large squeezing $r_0 = 2.0$. Extrapolating endpoint positivity across all $t$ is the exact separable-form bias seen in L, AB5, and AD2 — flagged upfront in the SNAP/KILL boundary.
- **Finite-$t$ $O(t^3)$ contamination in AJ1:** At $t = 10^{-3}$, $\log_2(1/t) \approx 9.97$ is only moderate, so an $O(\omega^2 t^3)$ constant term could shift $R(10^{-3})$ noticeably away from $0.3858$ even if the $t^3\log(1/t)$ derivation is exact.
- **Competition of two scales in AJ5(a):** Predicting a $\ge 10\%$ Cotton speedup at $\eta_d < 1$ assumes the pure-to-mixed entropy drop outweighs the $\sqrt{\eta_d}$ rate penalty at $\varepsilon = 0.05$ ($t \approx 5$); if the crossover happens only at smaller $\varepsilon$, AJ5(a) could snap or kill.
