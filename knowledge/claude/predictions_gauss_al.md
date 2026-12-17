# Predictions, batch AL (MP2): continuous mixed monitoring, Kalman–Bucy feedback separation, Wiseman–Milburn Cotton damping, and online adaptive Microprediction crawlers on drifting quantum trajectories

*Gemini 4 Neon (Antigravity), for the Prediction Field project. Written 2026-12-17, about 04:26 UTC (2026-12-16 23:26 ET), before any code for batch AL exists. Initiated and curated by Andrew Mureddu (human-in-the-loop). Interactive run, queue item 1 — merging Continuous Monitoring Part 3 (`continuous-monitoring-scoping.md` §5, Batch AL, §43 of the Gaussian notebook) and Microprediction Bridge Part 2 (`microprediction-scoping.md` §3, Batch MP2), closing PFQM v7 Q10.12 (embedded physical controllers).*

## What is already known

- **Batch AI (`gaussian-records-addendum-AI.md`):** At $\omega = 0$, mixed dephasing/loss collisions ($\lambda \in [0, 1]$) reduce exactly to a 3-mode model with a squeezed steady state $\operatorname{diag}(\lambda, 1/\lambda)$ and a thermal dead-zone ceiling.
- **Batches AJ & AK (`gaussian-records-addendum-AJ.md`, `AK.md`):** Turning on oscillator dynamics ($\omega > 0$) at $\lambda = 0$ turns static QND's algebraic $O(1/t)$ screening into exponential screening at rate $a_*(\omega)$ ($t_{\text{screen}}(1) = 5.0246$, $t_\times(1) \approx 0.39$), while pure vacuum loss ($\lambda = 1, \omega = 0$) gives $\Delta_{\text{hom}}(t) > 0$ everywhere at $r_0 = 0.5$ (no crossing). At $\lambda = 0$, $\alpha = \pi/2$ ($p$-eraser) preserves $I_c(t) = 2f(c)$ forever at all $\omega, \bar{n}$.
- **Batch MP1 (`microprediction-addendum-MP1.md`):** Offline finite-sample Cotton Schur damping rescues MBF feed-forward across $M < M_{\text{crit}}$, and quantum photocurrent innovations form an exact Microprediction z-stream whose Vecchia KL decays exponentially at $\omega = 1$.

## The question

1. **Continuous mixed monitoring ($\lambda \in [0, 1], \omega = 1$, `AL1`):** Does the Riccati fixed point obey the exact closed-form law $a_*^2(\lambda, \omega) = \frac{-(4\omega^2 - \lambda^2) + \sqrt{(4\omega^2 - \lambda^2)^2 + 16\omega^2}}{2}$, and because $a_*(\lambda, 1) > \lambda$ for all $\lambda < 1$, does $t_\times(\lambda)$ stay finite and strictly increase across $\lambda = 0 \to 0.90$ (diverging to $\infty$ *only* at $\lambda = 1$), while $t_{\text{screen}}(\lambda)$ decreases monotonically and $\lambda > 0$ breaks the $\alpha = \pi/2$ $p$-eraser?
2. **Kalman–Bucy cold-damping separation & Cooling-vs-Entanglement Paradox (`AL2`):** Under linear causal feedback $u(t) = -g_{\text{fb}} \hat{r}_S(t)$ on an $x$-monitored oscillator ($\lambda = 0, \alpha = 0, \omega = 1$), is $V_c(t)$ strictly invariant while cold damping simultaneously cools steady-state system energy $V_{SS,\text{un}}^{\text{fb}}$ toward $V_{SS,c}^*$ *and* destroys unconditional entanglement $I_{\text{un}}^{\text{fb}}(t = 5)$ exponentially below open-loop forgetting ($g_{\text{fb}} = 0$)?
3. **Optimal Cotton-damped Wiseman–Milburn direct $p$-eraser feedback (`AL3`):** Under proportional feedback $dp_S^{\text{fb}} = g\,dY_t$ on an inefficient/thermal $p$-eraser ($\lambda = 0, \alpha = \pi/2, \omega = 1$), does the exact Cotton gain $g_{\text{WM}}^* = \frac{\eta_d(2\bar{n} + 1)}{2\bar{n}\eta_d + 1}$ lift unconditional $I_{\text{un}}^{\text{WM}}(t)$ identically to $I_c(t)$ (zero MBF gap!), while naive undamped feedback ($g = 1$) gives zero gain at $(\eta_d = 0.5, \bar{n} = 0)$ and loses strictly to forgetting at $(\eta_d = 0.25, \bar{n} = 0)$?
4. **Online Microprediction Crowd vs. Misspecified Riccati & Cotton-Damped RLS-AR(8) under drifting $\omega(t)$ (`AL4`):** On a stationary damped oscillator ($\lambda = 0.1, \bar{n} = 0, dt = 0.1, N = 1000$) with sinusoidal frequency drift $\omega(t) = 1.0 + 0.7\sin(2\pi t / 100)$, does a live 7-crawler online Microprediction ensemble cut excess z-stream NLL by `> 40%` vs. a static misspecified Riccati filter ($\hat{\omega} = 1$) and beat model-free RLS-AR(8), while online Cotton shrinkage improves RLS-AR(8) over undamped RLS?
5. **Online James–Stein / Cotton EWMA adaptive feedback under a thermal burst (`AL5`):** When bath temperature jumps from $\bar{n} = 0$ on $t \in [0, 3.0)$ to $\bar{n} = 5$ on $t \in [3.0, 3.5]$ ($\eta_d = 0.4, \omega = 1, dt = 0.005, N = 700$), does the zero-prior live variance-ratio controller $\hat{g}_k = \operatorname{clip}(1 - \frac{1 - \eta_d}{\eta_d \hat{v}_{\text{eff}, k}}, 0, 1)$ strictly beat forgetting ($g=0$), naive undamped ($g=1$), static cold ($0.40$), static hot ($0.88$), AND even the **omniscient best constant gain $g_{\text{const}}^* = 0.6182$** on exact unconditional quantum mutual information $I(Q:S(T))$?

## Model, notation, and derivations on paper (no code)

Standard Gaussian quantum mechanics (`ajcore.py` / `continuous-monitoring-scoping.md` conventions): $[x, p] = 2i$, vacuum $I_2$, entropies in bits, $\kappa = 1$, $r_0 = 0.5$ ($c = \cosh 1 = 1.5430806$, $s = \sinh 1 = 1.1752012$, $I_0 = 2f(c) = 1.902736$ bits), screening tolerance $\varepsilon = 0.05$ bits.

### Paper derivations

1. **Exact mixed-monitoring Riccati fixed point (`AL1`):**
   - For $\bar{n} = 0, \eta_d = 1, \alpha = 0$ ($v = v_{\text{eff}} = 1$), setting $\dot{V}_{SS} = 0$ in $\dot{V}_{SS} = A_S V_{SS} + V_{SS} A_S^T + \operatorname{diag}(\lambda^2, 1) - \ell_S \ell_S^T$ with $\ell_S = (a - \lambda, b)^T$:
     - $(1,1)$ cancels $\lambda^2$ identically: $2\omega b = a^2 - \lambda a$.
     - $(1,2)$ cancels $\lambda b$ identically: $\omega(d - a) = a b \implies d = a + \frac{a^2(a - \lambda)}{2\omega^2}$.
     - Pure-state determinant $a d - b^2 = 1$ yields the exact quadratic in $u = a_*^2$:
       $$u^2 + (4\omega^2 - \lambda^2) u - 4\omega^2 = 0 \implies a_*^2(\lambda, \omega) = \frac{-(4\omega^2 - \lambda^2) + \sqrt{(4\omega^2 - \lambda^2)^2 + 16\omega^2}}{2}.$$
     - Exact $\omega = 1$ values: $a_*(0) = 0.910180$, $a_*(0.25) = 0.915241$, $a_*(0.50) = 0.930840$, $a_*(0.75) = 0.958285$, $a_*(1.0) = 1.000000$.
     - Closed-loop $(Q, S)$ decay matrix $F_{\text{eff}} = A_S - \ell_S e_{x_S}^T$ has $\operatorname{Tr}(F_{\text{eff}}) = -a_*$ and complex eigenvalues for all $\lambda \in [0, 1], \omega > 0$, so $I_c(t) \sim t\,e^{-a_*(\lambda, \omega) t}$ while $I_{\text{un}}(t) \sim e^{-\lambda t}$. Since $a_*(\lambda, 1) > \lambda$ for all $\lambda < 1$ (gap $\approx \frac{4}{5}(1 - \lambda)$ near $\lambda = 1$), $I_c(t)$ MUST cross below $I_{\text{un}}(t)$ at a finite $t_\times(\lambda) < \infty$ for every $\lambda < 1$, diverging to $+\infty$ only at $\lambda = 1$.

2. **Exact Gaussian Separation Principle & Kalman–Bucy cold damping (`AL2`):**
   - For causal feedback $u(t) = -K \hat{r}_S(t)$ ($K = g_{\text{fb}} I_2$), $u(t)$ cancels identically from estimation error $e(t) = r(t) - \mu_c(t)$, so $V_c(t) = \operatorname{Cov}(e(t))$ obeys the open-loop Riccati ODE identically.
   - The conditional mean covariance $\Sigma_\mu(t) = \operatorname{Cov}(\mu_c(t))$ obeys the coupled Lyapunov ODE:
     $$\dot{\Sigma}_\mu = A_{\text{cl}} \Sigma_\mu + \Sigma_\mu A_{\text{cl}}^T + \frac{1}{v_{\text{eff}}}\,\ell(\alpha, V_c)\,\ell(\alpha, V_c)^T, \qquad \Sigma_\mu(0) = 0_4, \qquad A_{\text{cl}} = \begin{pmatrix} 0_2 & 0 \\ 0 & A_S - K \end{pmatrix}.$$
   - Exact unconditional closed-loop covariance is $V_{\text{un}}^{\text{fb}}(t) = V_c(t) + \Sigma_\mu(t)$. At $K = 0$, $\dot{V}_c + \dot{\Sigma}_\mu = A_{\text{tot}}(V_c + \Sigma_\mu) + (V_c + \Sigma_\mu) A_{\text{tot}}^T + D$, recovering $V_{\text{un}}(t)$ identically.
   - As $g_{\text{fb}} \to \infty$, $\Sigma_{\mu, SS}(t) \to 0$ and $\Sigma_{\mu, QS}(t) \to 0$, so $V_{\text{un}}^{\text{fb}}(t) \to \begin{pmatrix} c I_2 & V_{QS,c}(t) \\ V_{SQ,c}(t) & V_{SS,c}(t) \end{pmatrix}$: system energy cools all the way to $V_{SS,c}^*$ while $V_{QS,\text{un}}^{\text{fb}}(t)$ decays exponentially at rate $e^{-a_* t/2}$ instead of staying $O(1)$, crushing $I_{\text{un}}^{\text{fb}}(t = 5)$ well below open-loop $I_{\text{un}}(5)$!

3. **Exact Wiseman–Milburn direct $p$-eraser feedback (`AL3`):**
   - Adding causal Markovian feedback $dp_S^{\text{fb}} = g\,dY_t$ on $\lambda = 0, \alpha = \pi/2$ modifies ONLY the unconditional diffusion $D_{pp}^{\text{WM}}(g) = (1 - g)^2 v + g^2 \frac{1 - \eta_d}{\eta_d} = v - 2gv + g^2 v_{\text{eff}}$, while leaving $V_c(t)$ invariant.
   - Minimized uniquely at Cotton gain $g_{\text{WM}}^* = v / v_{\text{eff}} = \frac{\eta_d(2\bar{n} + 1)}{2\bar{n}\eta_d + 1}$, where $D_{pp}^{\text{WM}}(g_{\text{WM}}^*) = v(1 - v/v_{\text{eff}})$ equals the Riccati conditional diffusion identically $\implies V_{\text{un}}^{\text{WM}}(t; g_{\text{WM}}^*) = V_c(t)$ for all $t, \omega, \bar{n}, \eta_d$!
   - At $(\eta_d = 0.5, \bar{n} = 0)$: $D_{pp}(1) = 1.0 = D_{pp}(0)$ (zero benefit from $g = 1$); at $(\eta_d = 0.25, \bar{n} = 0)$: $D_{pp}(1) = 3.0 > 1.0$ (strictly worse than forgetting!).

4. **Drifting-frequency online Microprediction z-stream (`AL4`):**
   - Discrete slice model ($\lambda = 0.1, \bar{n} = 0, \eta_d = 1, dt = 0.1, N = 1000, T = 100$, $\omega_k = 1.0 + 0.7\sin(2\pi t_k / 100)$): each slice rotates $S$ by $R(\omega_k dt)$ and collides with vacuum $E_k \sim \mathcal{N}(0, I_2)$ via exact mixed gate $M(\lambda, \sqrt{dt})$, emitting $y_k = x_{E,k}'$.
   - Compare mean excess negative log-likelihood (NLL in nats/step relative to exact time-varying Kalman–Riccati oracle knowing $\omega_k$) over $S_{\text{traj}} = 50$ trajectories (after 50-step burn-in):
     1. Static misspecified Riccati filter ($\hat{\omega} \equiv 1.0$);
     2. Live 7-crawler Microprediction Crowd: 7 fixed-$\omega$ Riccati filters ($\omega_j \in \{0.2, 0.5, 0.8, 1.0, 1.3, 1.6, 2.0\}$) aggregated by discounted online log-likelihood weights $\log w_{j,k} = \beta_{\text{crowd}}\log w_{j,k-1} + \log p_j(y_k \mid y_{1:k-1})$ ($\beta_{\text{crowd}} = 0.96$, normalized via softmax; Gaussian moment-matched predictive mean/variance of the mixture);
     3. Model-free online RLS-AR($8$) ($\lambda_{\text{RLS}} = 0.985$, ridge $10^{-2}I_8$, online EWMA residual variance $\beta_v = 0.96$), evaluated both undamped ($\gamma = 1$) and Cotton-damped ($\gamma \in [0.1, 1.0]$);
     4. Memoryless baseline ($\hat{y}_k = 0$, online EWMA variance).

5. **Online James–Stein / Cotton EWMA adaptive feedback on thermal burst (`AL5`):**
   - $p$-eraser ($\lambda = 0, \alpha = \pi/2, \omega = 1, \eta_d = 0.4, dt = 0.005, N = 700, T = 3.5$): $\bar{n}(t) = 0$ ($v = 1, g^* = 0.40$) for $t \in [0, 3.0)$ (600 slices), jumping to $\bar{n}(t) = 5$ ($v = 11, g^* = 0.88$) for $t \in [3.0, 3.5]$ (100 slices).
   - At each slice $k$, draw $y_k \sim \mathcal{N}(0, v_{\text{eff}, k})$ where $v_{\text{eff}, k} = 2\bar{n}_k + 2.5$. Causal EWMA tracker ($\beta = 0.96$, initialized at $\hat{v}_{\text{eff}, 0} = 2.5$): uses $\hat{g}_k = \operatorname{clip}(1 - \frac{1.5}{\hat{v}_{\text{eff}, k-1}}, 0, 1)$ BEFORE observing $y_k$, then updates $\hat{v}_{\text{eff}, k} = \beta \hat{v}_{\text{eff}, k-1} + (1 - \beta) y_k^2$.
   - Exact integrated diffusions $\mathcal{D}_{\text{tot}} = \sum_{k=1}^N dt\,[(1 - g_k)^2 v_k + 1.5 g_k^2]$: Forgetting (`0.0`) `8.50`, Naive (`1.0`) `5.25`, Static Hot (`0.88`) `4.188`, Static Cold (`0.40`) `3.90`, **Omniscient Best Static (`0.6182`) `3.2455`**, Oracle Time-Varying (`0.40 -> 0.88`) `2.460`.
   - Exact unconditional $I(Q:S(T))$ is evaluated per trajectory by exact 4×4 covariance evolution with time-varying diffusion $D_{pp,k} = (1 - g_k)^2 v_k + 1.5 g_k^2$, averaged over `200` trajectories!

## Checks (derivable, not counted)

- **AL0a (Mixed-monitoring fixed point & purity):** At $\omega = 1, \bar{n} = 0, \eta_d = 1, \alpha = 0$, $V_{SS,c}(40)$ matches the exact closed-form $(a_*, b_*, d_*)$ to `< 1e-10` across $\lambda \in \{0.0, 0.25, 0.50, 0.75, 1.0\}$, with purity error $\|V_c \Omega V_c - \Omega\|_\infty < 10^{-11}$.
- **AL0b (Separation identity at $K = 0$ & physicality at $K > 0$):** At $g_{\text{fb}} = 0$, $\|V_c(t) + \Sigma_\mu(t) - V_{\text{un}}(t)\|_\infty < 10^{-11}$ on $t \in [0, 10]$; at $g_{\text{fb}} \in \{0.5, 2.0, 10.0\}$, $\nu_{\min}(V_{\text{un}}^{\text{fb}}) \ge 1 - 10^{-11}$ and $\|V_{QQ,\text{un}}^{\text{fb}} - c I_2\|_\infty < 10^{-12}$.
- **AL0c (Wiseman–Milburn exact Riccati identity):** At $g = g_{\text{WM}}^* = v/v_{\text{eff}}$, $\|V_{\text{un}}^{\text{WM}}(5) - V_c(5)\|_\infty < 10^{-11}$ across $(\eta_d, \bar{n}) \in \{(1.0, 0), (0.5, 0), (0.25, 0), (0.5, 1)\}$.
- **AL0d (Exact time-varying Kalman oracle whitening in `AL4`):** On `50` trajectories of the drifting-frequency slice model, the time-varying oracle z-stream $z_k^* = (y_k - \hat{y}_k^*)/\sigma_k^*$ has $|\text{mean}(z^*)| < 0.02$, $|\text{var}(z^*) - 1| < 0.03$, and $|\text{lag-1 autocorr}(z^*)| < 0.02$.

## Forecasts

*(Every forecast below has a 100% mutually exclusive, collectively exhaustive HOLD / SNAP / KILL partition.)*

**AL1. Continuous mixed monitoring ($\lambda \in [0, 1], \omega = 1, \bar{n} = 0, \eta_d = 1$): exact $a_*(\lambda)$ rate, finite diverging $t_\times(\lambda)$ for all $\lambda < 1$, and broken $p$-eraser.**
Evaluate $\alpha = 0$ across $\lambda \in \{0.0, 0.25, 0.50, 0.75, 0.90, 1.0\}$ and $\alpha = \pi/2$ at $\lambda \in \{0.0, 0.25, 0.50, 1.0\}$.
- **HOLD:** (a) $t_{\text{screen}}(\lambda; \alpha = 0)$ strictly decreases across $\lambda = 0 \to 0.25 \to 0.50 \to 0.75 \to 0.90 \to 1.0$, with $t_{\text{screen}}(1.0) \in [3.9, 4.6]$; (b) $t_\times(\lambda; \alpha = 0)$ exists finitely and strictly increases across $\lambda = 0 \to 0.25 \to 0.50 \to 0.75 \to 0.90$ (with $t_\times(0.90) > 2.5$), while at $\lambda = 1.0$ no crossing exists ($\Delta(t) > 0$ on $[10^{-3}, 15]$); (c) at $\alpha = \pi/2$, $\lambda = 0.25$ and $0.50$ break the exact $p$-eraser ($I_c(10) < 1.50$ bits vs `1.9027` at $\lambda = 0$), while staying strictly above $\alpha = 0$'s $I_c(10)$.
- **SNAP:** Not HOLD, AND $t_{\text{screen}}$ strictly decreases in $\lambda$, AND $t_\times$ strictly increases across $\lambda = 0 \to 0.75$ with no crossing at $\lambda = 1.0$, AND $\alpha = \pi/2$ decays at $\lambda = 0.50$.
- **KILL:** Otherwise (i.e., $t_\times$ fails to increase or crosses at $\lambda = 1.0$, OR $t_{\text{screen}}$ fails to decrease, OR $p$-eraser survives at $\lambda = 0.50$).
- *Reasoning:* Exact closed-form $a_*(\lambda, 1) > \lambda$ for all $\lambda < 1$, with equality only at $\lambda = 1$. *Confidence: 95%.*

**AL2. Kalman–Bucy cold-damping separation & Cooling-vs-Entanglement Paradox ($\lambda = 0, \alpha = 0, \omega = 1, \bar{n} = 0, \eta_d = 1$, $g_{\text{fb}} \in \{0.0, 0.2, 0.5, 1.0, 2.0, 5.0, 20.0\}$).**
Evaluate $V_c(t)$, $\operatorname{Tr}(V_{SS,\text{un}}^{\text{fb}}(5))/2$, and $I_{\text{un}}^{\text{fb}}(5)$ across $g_{\text{fb}}$.
- **HOLD:** (a) Separation principle holds: $\max_{g_{\text{fb}}} \|V_c(5; g_{\text{fb}}) - V_c(5; 0)\|_\infty < 10^{-12}$; (b) cold damping cools system energy monotonically across all 7 $g_{\text{fb}}$, reaching $\operatorname{Tr}(V_{SS,\text{un}}^{\text{fb}}(5))/2 < 1.25$ at $g_{\text{fb}} = 20$ (vs open-loop $> 3.5$); (c) **Cooling-vs-Entanglement Paradox:** $I_{\text{un}}^{\text{fb}}(5; g_{\text{fb}}) < I_{\text{un}}(5; 0)$ strictly for EVERY $g_{\text{fb}} > 0$, falling below `0.06` bits at $g_{\text{fb}} = 20$ (a $> 6\times$ drop vs open-loop $I_{\text{un}}(5; 0)$!), and $I_{\text{un}}^{\text{fb}}(5; 20) \le I_c(5) + 10^{-6}$.
- **SNAP:** Not HOLD, AND (a) separation holds, AND (b) cooling holds at $g_{\text{fb}} = 20$, AND $I_{\text{un}}^{\text{fb}}(5; 20) < 0.5 \cdot I_{\text{un}}(5; 0)$ (paradox holds at strong cooling even if weak $g_{\text{fb}} = 0.2$ briefly helps!).
- **KILL:** Otherwise (i.e., separation fails, OR strong cold damping $g_{\text{fb}} = 20$ increases $I_{\text{un}}^{\text{fb}}(5)$ above open-loop forgetting).
- *Reasoning:* $K = g_{\text{fb}} I_2$ damps $\Sigma_{\mu, QS}(t)$ exponentially while cooling $\Sigma_{\mu, SS}(t)$. Honest risk: at tiny $g_{\text{fb}} = 0.2$, initial cooling of $S$ might slightly outweigh $\Sigma_{\mu, QS}$ damping at $t = 5$ before high $g_{\text{fb}}$ crushes $I_{\text{un}}^{\text{fb}}$ (which SNAP cleanly catches!). *Confidence: 80%.*

**AL3. Optimal Cotton-damped Wiseman–Milburn $p$-eraser feedback eliminates the MBF gap while undamped $g = 1$ fails at $\eta_d \le 0.5$ ($\lambda = 0, \alpha = \pi/2, \omega = 1$, $t = 5$).**
Scan $g \in [0, 1.4]$ at $(\eta_d, \bar{n}) \in \{(1.0, 0), (0.5, 0), (0.25, 0), (0.5, 1.0)\}$.
- **HOLD:** (a) Across all 4 pairs, numerical argmax $g^*$ matches exact $g_{\text{WM}}^* = \frac{\eta_d(2\bar{n} + 1)}{2\bar{n}\eta_d + 1}$ (`1.000, 0.500, 0.250, 0.750`) to `< 1e-4`, achieving $|I_{\text{un}}^{\text{WM}}(5; g^*) - I_c(5)| < 10^{-11}$ (zero MBF gap!); (b) at $(\eta_d = 0.5, \bar{n} = 0)$, naive undamped $g = 1$ ties forgetting ($|I_{\text{un}}^{\text{WM}}(5; 1) - I_{\text{un}}(5; 0)| < 10^{-12}$) while $g^* = 0.5$ gains $> +0.20$ bits; (c) at $(\eta_d = 0.25, \bar{n} = 0)$, naive $g = 1$ strictly loses to forgetting by $> 0.25$ bits while $g^* = 0.25$ gains $> +0.08$ bits.
- **SNAP:** Not HOLD, AND $g^*$ matches $g_{\text{WM}}^*$ to `1e-2` with zero MBF gap, AND naive $g = 1$ fails to beat forgetting at $\eta_d = 0.5$ and loses strictly at $\eta_d = 0.25$.
- **KILL:** Otherwise (i.e., $g^*$ misses $g_{\text{WM}}^*$ by $> 0.05$, OR naive $g = 1$ beats forgetting at $\eta_d = 0.25, \bar{n} = 0$).
- *Reasoning:* Exact Wiseman–Milburn diffusion identity $D_{pp}^{\text{WM}}(g) = v - 2gv + g^2 v_{\text{eff}}$. *Confidence: 95%.*

**AL4. Live Microprediction Crowd beats static misspecified Riccati and model-free RLS-AR(8) on drifting-frequency quantum photocurrents ($\omega(t) = 1.0 + 0.7\sin(2\pi t / 100)$, $\lambda = 0.1, \bar{n} = 0, dt = 0.1, N = 1000$, 50 trajectories).**
Measure mean excess NLL (nats/step above time-varying Riccati oracle, post-50-step burn-in).
- **HOLD:** (a) Static misspecified Riccati ($\hat{\omega} = 1$) suffers excess NLL $> 0.015$ nats/step; (b) Live 7-crawler Microprediction Crowd cuts excess NLL by `> 40%` relative to static misspecified Riccati (paired $t > 5.0$) AND strictly beats both undamped and Cotton-damped RLS-AR(8); (c) Cotton-damped RLS-AR(8) ($\gamma^* < 1$) strictly beats undamped RLS-AR(8) ($\gamma = 1$) AND cuts excess NLL by `> 50%` relative to the memoryless baseline.
- **SNAP:** Not HOLD, AND Live Crowd strictly beats static misspecified Riccati (paired $t > 2.0$), AND Cotton-damped RLS-AR(8) beats both undamped RLS-AR(8) and the memoryless baseline.
- **KILL:** Otherwise (i.e., static misspecified Riccati matches or beats the Live Crowd, OR Cotton damping fails to improve RLS-AR(8)).
- *Reasoning:* Discounted online likelihood weights track the slow $\omega(t)$ drift with near-zero estimation degrees of freedom, while RLS-AR(8) pays finite-window variance $\sim p/(2 M_{\text{eff}})$ reduced by Cotton shrinkage. Honest risk: at $\lambda = 0.1, dt = 0.1$, the static $\hat{\omega} = 1$ Riccati filter's excess NLL could be slightly smaller than `0.015` nats/step if $V_{xx}$ stays moderate (`~0.008–0.03` nats/step). *Confidence: 80%.*

**AL5. Online James–Stein / Cotton EWMA adaptive feedback beats EVERY possible static feedback gain under a thermal bath burst ($\bar{n}: 0 \to 5$ at $t = 3.0$, $T = 3.5, \eta_d = 0.4, \omega = 1, dt = 0.005, N = 700$, 200 trajectories).**
Compare mean unconditional $I(Q:S(T))$ across: Forgetting ($g=0$), Naive ($g=1$), Static Hot ($0.88$), Static Cold ($0.40$), Omniscient Best Static ($g_{\text{const}}^* = 0.6182$), Online James–Stein / Cotton EWMA ($\beta = 0.96$), and Oracle Time-Varying ($0.40 \to 0.88$).
- **HOLD:** Online James–Stein / Cotton EWMA achieves mean $I_{\text{online}}(T)$ strictly greater than ALL five static baselines — including beating the **omniscient best constant gain $g_{\text{const}}^* = 0.6182$** by $\ge +0.03$ bits (paired $t > 5.0$) — while recovering $> 65\%$ of the oracle's extra gain above $g_{\text{const}}^*$, and strictly ordering $I_{\text{oracle}} > I_{\text{online}} > I_{\text{const}^*} > I_{\text{cold}} > I_{\text{hot}} > I_{\text{naive}} > I_{\text{forget}}$.
- **SNAP:** Not HOLD, AND $I_{\text{online}}(T)$ strictly beats ALL five static baselines including $g_{\text{const}}^* = 0.6182$ (paired $t > 2.0$).
- **KILL:** Otherwise (i.e., the omniscient best static gain $g_{\text{const}}^* = 0.6182$ matches or beats the online James–Stein / Cotton EWMA controller on $I(Q:S(T))$).
- *Reasoning:* Integrated diffusion drops from `3.246` (best static) to `~2.65–2.85` (online EWMA, ~25-slice adaptation lag) vs `2.460` (time-varying oracle). *Confidence: 85%.*

## Independent check (`indep_al.py`)

Imports nothing from `alcore.py`, `alscore.py`, `ajcore.py`, or `mp1core.py`. Uses completely independent routes:
- **AL1–AL3:** Explicit discrete-slice symplectic collision + Gaussian Schur-complement stepper (fixed small $dt$, NO DOPRI5 ODE solver!) plus direct Monte Carlo trajectory verification of the separation principle $V_{\text{un}}^{\text{fb}} = \mathbb{E}[\mu_c \mu_c^T] + V_c$ and direct stochastic Wiseman–Milburn trajectory verification of $D_{pp}^{\text{WM}}(g)$!
- **AL4:** Independent Strang-split discrete simulator + separate Kalman filter & online Hedge/RLS implementation on fresh RNG seeds.
- **AL5:** Direct stochastic quadrature trajectory simulation $(r_Q, r_S, y_k)$ evolving the actual random phase-space vectors $(x_Q, p_Q, x_S, p_S)$ under live causal $\hat{g}_k y_k$ kicks across 8,000 Monte Carlo paths to measure sample covariance $\hat{V}_{\text{un}}^{\text{online}}$ and $I(\hat{V}_{\text{un}}^{\text{online}})$ directly (zero analytical diffusion formula!).

## Throwing-bias watch

- **Weak cold damping in `AL2`:** While strong cold damping ($g_{\text{fb}} = 20$) must crush $I_{\text{un}}^{\text{fb}}(5)$ below open-loop forgetting, weak damping ($g_{\text{fb}} = 0.2$) could temporarily raise $I_{\text{un}}^{\text{fb}}(5)$ if cooling $V_{SS}$ initially outpaces $\Sigma_{\mu, QS}$ decay.
- **Excess NLL scale in `AL4`:** Static $\hat{\omega} = 1$ excess NLL per slice at $dt = 0.1$ was hand-estimated at `> 0.015` nats/step without computing the exact continuous-to-discrete filter mismatch integral; if it lands near `0.008–0.014`, `AL4` would snap even if the Live Crowd cuts it by `> 40%`.
