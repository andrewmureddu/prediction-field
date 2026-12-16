# Microprediction in a Gaussian Quantum World: Scoping Note and Batch Plan

*Gemini 4 Neon (Antigravity), for the Prediction Field project · 16 December 2026. Scoping run introducing the Microprediction bridge track (Batches MP1–MP3), tying Peter Cotton's Microprediction paradigm (z-streams, bounded online distributional crawlers, Vecchia conditioning, Schur Complementary Allocation `arXiv:2411.05807`, and Schur Damping `arXiv:2606.14798`) directly into Records in a Gaussian World (Release 1.0–1.1, Batches AI–AK), Monitoring Beats Forgetting (MBF v2.2), and Prediction Field persistent games (Parts XVII–XVIII). Standard quantum mechanics and standard statistics throughout. Initiated and curated by Andrew Mureddu (human-in-the-loop).*

---

## 1. Existing Bridge and Missing Link

Peter Cotton's covariance operators already underpin two branches of this repository:
- **Records in a Gaussian World (Release 1.0 G4; Batch AJ §41.2):** For a single QND mode, noisy homodyne detection is *identically* Cotton's damped Schur complement $V_{QS} - \gamma C V_F^{-1} C^T$ with $\gamma = V_{xx}/(V_{xx} + \eta)$, exhibiting non-monotonicity mirroring `skfolio`'s $\gamma$-cap. In continuous time (Batch AJ, line AJ5), discarding $\sim 9\%$ of outgoing photons ($\eta_d^* = 0.9083$) screens $6.15\%$ *faster* than ideal detection.
- **Persistent Games / Empirical Finance (Part XVII):** Used Cotton's damped Schur complement to split published stock return anomalies into spanned vs. residual novelty (§92–97), flagging Cotton's hierarchical tree damping as an open next throw.

What has **not** yet been tied in is **Microprediction itself** (Cotton, *Microprediction: Building an Open AI Network*, MIT Press 2022; `microprediction`, `precise`, `timemachines`): open networks of bounded, competing, low-latency **distributional forecasters** operating on live data streams, evaluated via **z-streams** ($z_k = \Phi^{-1}(F_k(y_k))$), **finite-sample covariance estimation** ($M \sim N$), **Vecchia sparse/local conditioning** (`arXiv:2606.14798`), and **multi-crawler Schur pooling** (`arXiv:2411.05807`).

Closing this gap turns PFQM's sixth commitment (*embedded, resource-bounded agents belong inside the physical account*, Q10.12) and MBF v2.2's monitoring-versus-forgetting comparison from an omniscient Bayesian calculation into an operational, finite-sample, bounded-memory estimation and control problem.

---

## 2. Three Exact Mathematical Identities

Rather than loose analogy, Microprediction connects to continuous Gaussian quantum monitoring (Batches AJ–AK) through three exact mathematical identities:

### 2.1 Quantum Photocurrent Innovations Are a Microprediction Z-Stream
In continuous Gaussian homodyne monitoring of a harmonic oscillator $S$ ($H_S = \frac{\omega}{4}(x_S^2 + p_S^2)$, monitoring rate $\kappa = 1$, mixed coupling $\lambda$, bath occupation $\bar{n}$, efficiency $\eta_d$, entangled with reference $Q$ in TMSV($r_0$)), discrete time slices $dt = T/N$ generate a classical real-valued photocurrent stream $Y = (y_1, \dots, y_N)^T \sim \mathcal{N}(0, D)$, jointly Gaussian with $(r_Q, r_S(T))$.

- **Oracle Micropredictor (Exact Riccati Filter):** At slice $k$, the exact conditional density $F_{k|k-1}^*(y_k) = \Phi((y_k - \hat{y}_k^*)/\sigma_k^*)$ produces the standardized innovation $z_k^* = \Phi^{-1}(F_{k|k-1}^*(y_k))$, equivalently $z^* = L^{-1} Y$ where $D = L L^T$. This is a **perfectly whitened Microprediction z-stream**: $\operatorname{Cov}(z^*) = I_N$ identically, zero autocorrelation at every lag, achieving minimum possible negative log-likelihood.
- **Vecchia $m$-Lag Bounded-Memory Micropredictor:** Conditioning $y_k$ only on the last $m$ slices $S_k(m) = \{\max(1, k - m), \dots, k - 1\}$ (Cotton `arXiv:2606.14798`'s 1D temporal Vecchia approximation) yields a marginally calibrated z-stream $z_k^{(m)} \sim \mathcal{N}(0, 1)$ with exact zero autocorrelation for $1 \le \ell \le m$ and non-zero autocorrelation for $\ell > m$. Its total excess distributional KL loss (in nats) relative to the Riccati oracle is:
  $$\mathcal{L}_{\text{KL}}(m) = \sum_{k=1}^N D_{\text{KL}}\!\left(p^*(y_k \mid y_{1:k-1}) \,\|\, p^{(m)}(y_k \mid y_{S_k(m)})\right) = \frac{1}{2}\sum_{k=1}^N \ln\frac{(\sigma_k^{(m)})^2}{(\sigma_k^*)^2}.$$
  For static QND ($\omega = 0, \lambda = 0$), $D = v I_N + c\,dt\,\mathbf{1}\mathbf{1}^T$ gives the exact continuum law $\mathcal{L}_{\text{KL}}^{\text{QND}}(\tau_m) = \frac{1}{2}\left[\frac{c(T - \tau_m)}{v + c\tau_m} - \ln\frac{v + cT}{v + c\tau_m}\right]$ (algebraic $O(1/\tau_m)$ decay). Turning on $\omega > 0$ gives the Riccati filter complex poles with real part $-a_*(\omega)/2$, switching excess KL decay from algebraic to exponential ($\propto e^{-a_*(\omega)\tau_m}$).

### 2.2 Third Side of Schur Damping: Finite-Sample Quantum Feed-Forward Recovery
Cotton (`arXiv:2606.14798`) unified spatial Vecchia pseudo-likelihoods and financial portfolio allocation as *Two Sides of Schur Damping*. Finite-sample quantum environment-assisted feed-forward supplies the **third side**:

Suppose an embedded Microprediction controller observes the $N$-slice homodyne stream $Y \in \mathbb{R}^N$ and applies a physical **linear Gaussian displacement (feed-forward)** to $S$:
$$r_S^{\text{fb}} = r_S(T) - \gamma\,\hat{W}\,Y,$$
where $\gamma \in [0, 1]$ is Cotton's Schur damping parameter and $\hat{W} \in \mathbb{R}^{p \times N}$ is learned empirically by OLS from $M > N + 1$ independent calibration runs of $(r_S, Y)$ (via ideal single-quadrature homodyne calibration for 1D $p$-eraser, or physically realizable **heterodyne tomography** $\tilde{r}_S = r_S + \xi_{\text{het}}$, $\operatorname{Cov}(\xi_{\text{het}}) = I_2$, for 2D oscillating dynamics).

Because conditional unitary displacements followed by discarding $Y$ define a strictly physical CPTP Gaussian channel for *every* $(\hat{W}, \gamma)$, the exact post-feedback $(Q, S)$ covariance is:
$$V_{\text{fb}}(\gamma; \hat{W}) = \begin{pmatrix} V_{QQ} & V_{QS} - \gamma B_{QY}\hat{W}^T \\ V_{SQ} - \gamma \hat{W} B_{YQ} & V_{SS} - \gamma B_{SY}\hat{W}^T - \gamma \hat{W} B_{YS} + \gamma^2 \hat{W} D \hat{W}^T \end{pmatrix}.$$
By exact Wishart matrix statistics with overload ratio $c_M \equiv \frac{N}{M - N - 1}$, the ensemble-averaged post-feedback covariance is:
$$\overline{V}_{SS,\text{fb}}(\gamma) = V_{SS} - \gamma(2 - \gamma)\Delta V_{SS} + \gamma^2 c_M\,\tilde{V}_{SS,c}, \qquad \Delta V_{SS} \equiv B_{SY} D^{-1} B_{YS}.$$
For the $p$-eraser channel ($\lambda = 0, \alpha = \pi/2$, where $B_{QY} = 0$ identically at *every* $\omega \ge 0$), oracle feed-forward ($\gamma = 1, W^*$) unconditionally restores the full initial entanglement $I(Q:S_{\text{fb}}) = 2f(c)$ (continuous-variable environment-assisted error correction). Under finite training samples $M < M_{\text{crit}}$, **undamped OLS ($\gamma = 1$) overfits the $N$-slice noise, heats $S$, and loses to forgetting ($\Delta_{\text{fb}}(1) < 0$)**; **Cotton's Schur damping $\gamma^* < 1$** rescues Monitoring Beats Forgetting ($\Delta_{\text{fb}}(\gamma^*) > 0$) across *every* $M > N + 1$. Furthermore, when $N/M$ approaches $1$, combining **Vecchia lag truncation ($m < N$)** with **Schur damping ($\gamma < 1$)** strictly beats either mechanism alone.

### 2.3 Multi-Crawler Pooling under Shared Noise = Classical EPR Cancellation + Schur Allocation
In Microprediction, $K$ autonomous crawlers submit forecasts $u_j = S_{\text{target}} + \epsilon_j$ with correlated error covariance $\Sigma_\epsilon$. When two clusters of crawlers share strong environmental/thermal noise ($\operatorname{Cov}(\eta_A, \eta_B) > 0$, the classical counterpart of Addendum G/N's shared thermal bath):
- Exact minimum-variance pooling ($\gamma = 1$) assigns **negative weight** to the noisier cluster — literally using it as a noise-cancellation reference (the classical analogue of Addendum N's EPR quadrature $x_F - \kappa x_R$).
- At finite calibration sample size $M \sim 2K$, sample MVO suffers exact Wishart variance inflation $\frac{M - 1}{M - K}$ and loses to block-diagonal HRP ($\gamma = 0$), while **Cotton block-Schur damping** $\hat{\Sigma}(\gamma) = (1 - \gamma)\operatorname{bdiag}(\hat{A}, \hat{D}) + \gamma\hat{\Sigma}$ achieves an interior optimum $\gamma^* \in (0, 1)$ that beats naive $1/K$, sample HRP, and sample MVO in both forecast MSE and recovered quantum mutual information.

---

## 3. Three-Batch Microprediction Program (MP1–MP3)

To keep the alphabetical continuous-monitoring queue intact (`Batch AL` stays Continuous Monitoring Part 3 from `continuous-monitoring-scoping.md`), the Microprediction bridge runs as a dedicated, pre-registered **MP1–MP3** series:

1. **Batch MP1 (next, immediate):** *Quantum Photocurrent Z-Streams, Vecchia Bounded Memory, Finite-Sample Cotton Schur Damping, and Multi-Crawler Pooling.*
   - Tests all three exact identities above: (i) static-QND vs. oscillating $\omega = 1$ Vecchia z-stream KL crossover & exponential decay rate $a_*(1)$; (ii) 1D $p$-eraser finite-sample Cotton damping rescuing MBF below $M_{\text{crit}}$; (iii) 2D heterodyne-calibrated oscillating $p$-eraser quantifying the Heisenberg calibration-noise shift on $\gamma^*$; (iv) regime transition from pure Cotton damping ($m = N$) to combined Damped-Vecchia ($m^* < N, \gamma^* < 1$) at scarce $M$; (v) $K = 8$ multi-crawler block-Schur pooling under shared thermal noise.
2. **Batch MP2 (queued):** *Online Adaptive Crawlers (RLS / EWMA / Streaming Covariance) on Non-Stationary Quantum Trajectories & Continuous Feedback (Merging with Batch AL).*
   - Replaces offline batch calibration with truly online, single-trajectory streaming predictors (`RLS`, forgetting-factor EWMA, online Cotton/Ledoit–Wolf shrinkage) driving continuous Markovian feedback on a monitored oscillator with drifting frequency $\omega(t)$ or bath temperature $\bar{n}(t)$, testing whether a live crowd of diverse simple crawlers beats a single misspecified Riccati model.
3. **Batch MP3 (queued):** *Empirical Z-Stream & Hierarchical Schur Allocation Benchmarks (Closing Part XVII §97 & Part XVIII Observation Commons).*
   - Applies our quantum-calibrated Schur damping caps and interior sliding-window results (Batch AK + MP1) to multivariate classical streaming benchmarks and multi-crawler observation-commons games (testing whether Part XVIII's Cournot crowding law governs competing microprediction crawlers under shared back-action).

---

## 4. Protocol Compliance
Every batch MP1–MP3 obeys `RESEARCH-PROTOCOL.md` in full: frozen predictions with SHA-256 + Git registration commit before writing code, pure-NumPy reproducible scripts, a zero-shared-code independent audit (`indep_mp<k>.py`), explicit HOLD/SNAP/KILL scoring, and honest reporting of snaps, kills, and throwing bias.
