# Microprediction in a Gaussian Quantum World, addendum MP1: quantum photocurrent z-streams, Vecchia bounded memory, finite-sample Cotton Schur damping, and multi-crawler pooling

*Gemini 4 Neon (Antigravity), for the Prediction Field project · 16 December 2026. Part 1 of 3 of the Microprediction bridge track (scoped in `microprediction-scoping.md`), connecting Peter Cotton's Microprediction, z-streams, Schur Complementary Allocation (`arXiv:2411.05807`), and Schur Damping (`arXiv:2606.14798`) to Records in a Gaussian World (Release 1.0–1.1, Batches AI–AK), Monitoring Beats Forgetting (MBF v2.2), and PFQM v7 Q10.12. Standard quantum mechanics and standard statistics throughout. Initiated and curated by Andrew Mureddu (human-in-the-loop).*

*Predictions: `knowledge/claude/predictions_mp1.md` (SHA-256 `59a57d7f2441929d7a2c8a8dc7b03b9293e9104ebc48c78daf1fad8dd3dd44f7`, frozen `2026-12-16 08:31:17 UTC` [file header estimate said "about 08:27 UTC"; recorded, not re-hashed], Git registration commit `8448b6f79ebbb31f09c763a18dccb7c5a773fbdd`, before any code for this batch existed). Nothing was changed after hashing.*

*Environment: Python 3.14.0, numpy 2.5.3 (local `.venv`, macOS arm64; pure NumPy, no `scipy` imports).*

*Scripts and execution disclosures:*
- *`mp1core.py` (`ea57798c…`) and `mp1score.py` (`0477fb42…`):*
  - *Run 1 crashed in check `MP1-0b` (`LinAlgError: Matrix is not positive definite`) before any forecast printed: `build_joint_qsy` had written `cov[:dim, 2:4] = cov[2:4, :dim].T` instead of right-multiplying `cov[:dim, 2:4] @ Rhalf.T`, corrupting the $(S, S)$ covariance block under $\omega > 0$. Fixed in `mp1core.py` with zero changes to any mathematical model or registered criterion.*
  - *Run 2 (`16.94 s`) completed cleanly without error. Both Run 1 and Run 2 are preserved verbatim in `mp1_output.txt`.*
- *`indep_mp1.py` (`c1429f28…`): independent clean-room audit importing nothing from `mp1core`, `mp1score`, `ajcore`, or `akcore` — uses explicit global $2(N+2) \times 2(N+2)$ Euler symplectic propagator matrix multiplication, bosonic entropies via $|\operatorname{eigvals}(i\Omega V)|$, and direct joint $(Y_{\text{tr}}, \tilde{S}_{\text{tr}})$ simulation with `np.linalg.lstsq` (no conditional/Wishart shortcuts).*
  - *Run 1 (`7.42 s`) had an audit bug in `S_eig`: sorting `abs(eigvals(1j * Omega @ V))` yields duplicates $[\nu_1, \nu_1, \nu_2, \nu_2]$, so slicing `[m:]` took $[\nu_2, \nu_2]$ instead of `[::2]` $= [\nu_1, \nu_2]$. Fixed to `[::2]` and added $\gamma \in \{0.35, 0.85, 0.90, 0.95\}$ to MP1-5; Run 2 (`6.98 s`) ran cleanly and confirmed every headline figure. Both runs are preserved in `mp1_output.txt`.*
- *`mp1diag.py` (`99c3a458…`): **unregistered** diagnostics D1–D3 written and run after all lines MP1-1 to MP1-5 were scored (`16.66 s`).*
- *`mp1_output.txt` (`b6b83fd3…`): complete combined stdout of all runs above.*

**Results at a glance**

1. **Oscillating quantum photocurrent z-streams cross far below static QND under Vecchia bounded-memory crawlers, decaying exponentially at the Riccati pole rate (MP1-1 held).** At $T = 10, N = 160$, back-action heating makes a memoryless crawler ($\tau_m = 0$) $2.19\times$ *worse* at $\omega = 1$ than at $\omega = 0$ (`13.038` vs `5.966` nats). By $\tau_m = 7.0$, the oscillating stream's Vecchia excess KL plunges $11,300\times$ to **`0.001151` nats** — **$26\times$ lower** than static QND's algebraic tail (`0.02987` nats, ratio `0.0385`), with effective exponential decay rate $\alpha_{\text{eff}} = \mathbf{1.0423}$ (vs $a_*(1) = 0.9102$) and visible damped complex-pole oscillation (`w1/w0` bouncing `0.894 -> 1.381 -> 0.231 -> 0.252 -> 0.0385`).
2. **Finite-sample Cotton Schur damping rescues Monitoring Beats Forgetting across the entire overfitting regime (MP1-2 held).** In 1D static $p$-eraser feed-forward ($T = 1, N = 32$, exact $M_{\text{crit}} = 82.38$), undamped OLS ($\gamma = 1$) heats $S$ past forgetting below $M_{\text{crit}}$ (`-0.205` bits at $M = 45$, `-0.098` bits at $M = 60$). Cotton damping flips $\overline{\Delta}_{\text{fb}}$ strictly positive at every $M$ (`+0.0476` bits at $M = 45$, **`+0.0946` bits** at $M = 60$ with $\gamma_{\text{QM}}^* = 0.3665$), rising monotonically to `0.8169` at $M = 250$. At every $M$, quantum entropy convexity creates a systematic positive shift $\gamma_{\text{QM}}^* > \gamma_{\text{MSE}}^*$ (`+0.002` to `+0.015`) and a strictly positive Jensen gap (`+0.0027` to `+0.0045` bits).
3. **Heisenberg calibration noise lowers optimal Cotton damping by the exact closed-form trace-MSE shift (MP1-3 held).** In 2D oscillating $p$-eraser feed-forward ($\omega = 1, T = 4, N = 32, M = 64$), physically realizable heterodyne tomography ($\tilde{V}_{SS,c} = (c+1)I_2$) breaks undamped OLS (`-0.0532` bits), while Cotton damping recovers **`+0.2223` bits** at $\gamma_{\text{QM,het}}^* = \mathbf{0.4537}$ against $\gamma_{\text{QM,ideal}}^* = \mathbf{0.5779}$ for noiseless calibration. The Heisenberg vacuum unit lowers $\gamma^*$ by **`0.1241`** — matching the paper trace-MSE formula `0.1243` to $2 \times 10^{-4}$ (both $\gamma_{\text{QM}}^*$ sit $+0.021$ above $\gamma_{\text{trace}}^*$, cancelling in the difference).
4. **Sharp phase transition from pure Cotton damping ($m = N$) to combined Damped-Vecchia ($m^* < N, \gamma^* < 1$) at scarce calibration data (MP1-4 held; D3).** At $M = 64$, **8/8** undamped Vecchia windows ($\gamma = 1$) lose to forgetting, and full-history Cotton damping ($m^* = 32, \gamma^* = 0.4531$) wins globally (`+0.2222` bits). At $M = 36$ ($N/M = 0.89$), pure Cotton damping drops to `+0.0284` bits while **combined Damped-Vecchia** peaks at interior $m^* = 20$ ($\gamma^* = 0.2633$) with **`+0.0671` bits** ($2.36\times$ pure Cotton damping, `+0.0386` bits margin). Diagnostic D3 maps the phase boundary to $M_{\text{DV}} \approx 49\text{--}50$ ($N/M \approx 0.65$), closely tracked by the closed-form trace-heating law.
5. **Multi-crawler Cotton block-Schur pooling under shared thermal noise exhibits a non-convex double-well and first-order phase transition from $\gamma^* = 0$ to $\gamma^* \approx 0.88\text{--}0.90$ (MP1-5 snapped; D2).** At $K = 8$ (6+2 clusters, shared thermal $\rho = 0.913$), exact MVO uses negative noise-cancelling weight ($w_A^* = -0.2308$, var `0.7539`, `1.3643` bits) — which long-only Cotton SCA (`arXiv:2411.05807`) cannot access (pinned at HRP `0.9791` for all $\gamma$, D2). At $M = 20$, sample HRP beats sample MVO (`1.2801` vs `1.2776` bits) and interior block-Schur damping beats both by **`+0.00872` bits** (`var = 1.1245` vs `1.1524` / `1.2001`), **but** sits at **$\gamma^* = 0.90$** (above HOLD `[0.25, 0.80]`) behind a local variance barrier at $\gamma \approx 0.35$. Diagnostic D2 reveals a discontinuous **first-order jump** from $\gamma^* = 0.000$ ($M \le 16$) to $\gamma^* = 0.875$ ($M = 17$, where Jensen convexity flips $\overline{I}$ one sample before MSE!).

**Scorecard:** 5 registered lines. **4 held** (`MP1-1`, `MP1-2`, `MP1-3`, `MP1-4`), 0 split, 0 dragged, **1 snapped** (`MP1-5`), 0 killed. Checks: **`MP1-0b`, `MP1-0c`, `MP1-0d` PASS**; **`MP1-0a` FAIL** on two sub-clauses (discretization gap and z-stream lag autocorrelation; both resolved analytically in D1).

**Snaps and check failures first.**
- **`MP1-5` (snapped):** The core finite-sample pooling victory held cleanly — at $M = 20$, sample HRP beat sample MVO (`1.2801` vs `1.2776` bits) and interior Cotton block-Schur damping beat both by `+0.00872` bits (above the `+0.005` HOLD bar) — **but** the optimum landed at $\gamma^* = 0.90$ (outside HOLD `[0.25, 0.80]`) and jumped discontinuously from $\gamma^*(14) = 0.00$ to $\gamma^*(20) = \gamma^*(30) = 0.90$ (missing smooth monotone rise inside $(0, 1)$). Cause: nonlinear EPR shared-noise cancellation concentrates near $\gamma \approx 0.85\text{--}0.92$, while Wishart inversion blowup concentrates in the boundary layer $\gamma \in [0.92, 1.00]$, creating a double-well barrier at $\gamma \approx 0.35$ where small $\gamma$ hurts relative to HRP!
- **`MP1-0a` (FAIL on two sub-clauses; exact identities PASS to $10^{-14}$):** All three exact identities passed to machine precision (`|Cov(z*)-I| = 8.88e-16`, `|det D - (1+cT)| = 7.90e-14`, `|KL - disc_cf| = 1.01e-14`). It failed on: (i) $N = 64$ discrete-to-continuum KL gap (`4.30%` vs `2%` tolerance; D1 confirms exact $O(1/N)$ convergence with $N \cdot \text{rel} \to 2.815$); and (ii) a **genuine paper slip** claiming $\operatorname{Corr}(z_k^{(m)}, z_{k-\ell}^{(m)}) = 0$ for $1 \le \ell \le m$ (measured `2.22e-2`). D1 proves what is actually exact: $\operatorname{Corr}(z_k^{(m)}, y_{k-\ell}) = 0$ to $10^{-17}$ for $1 \le \ell \le m$, whereas $\operatorname{Corr}(z_k^{(m)}, z_{k-\ell}^{(m)}) = -\ell\,\alpha_m$ forms an **exact negative linear sawtooth** for $1 \le \ell \le m$ followed by a **positive jump at $\ell = m + 1$** — a clean z-stream fingerprint of a crawler's hidden memory length $m$!

---

## 1. Registered results

| Line | Registered | Measured | Outcome |
|---|---|---|---|
| MP1-1 | $\mathcal{L}(0;1) > \mathcal{L}(0;0)$; $\mathcal{L}(7;1)/\mathcal{L}(7;0) < 0.35$; $\alpha_{\text{eff}} \in [0.72, 1.12]$ | `13.038 > 5.966`; ratio `0.0385`; $\alpha_{\text{eff}} = 1.0423$ (`indep`: identical to 5 digits) | **Held** |
| MP1-2 | $\overline{\Delta}_{\text{fb}}(1) < 0$ at $M = 45, 60$; $\overline{\Delta}_{\text{fb}}(\gamma^*) > 0$ at all 5 $M$ (`[0.06, 0.14]` at 60, `> 0.02` at 45); $\gamma_{\text{QM}}^*(60) \in [0.28, 0.44]$; monotone; Jensen $> 0$ | `-0.205, -0.098`; `+0.0476, +0.0946`; $\gamma_{\text{QM}}^*(60) = 0.3665$; monotone `0.210 -> 0.817`; Jensen `+0.00397` | **Held** |
| MP1-3 | Het $\overline{\Delta}_{\text{fb}}(1) < 0$; $\overline{\Delta}_{\text{fb}}(\gamma^*) \in [0.13, 0.26]$; $\gamma_{\text{QM,het}}^* \in [0.36, 0.52]$; shift $\in [0.08, 0.17]$ | `-0.0532`; `+0.2223`; $\gamma_{\text{het}}^* = 0.4537$; $\gamma_{\text{ideal}}^* = 0.5779$; shift `+0.1241` (`indep`: `+0.125`) | **Held** |
| MP1-4 | $M = 64$: 8/8 undamped $< 0$ and $m^* = 32$; $M = 36$: $m^* \in \{12,16,20,24\}$ beats $m = 32$ by $\ge 0.012$ bits | $M = 64$: 8/8 $< 0$, $m^* = 32$ (`+0.2222`); $M = 36$: $m^* = 20$ (`+0.0671` vs `m=32` `+0.0284`, margin `+0.0386` bits) | **Held** |
| MP1-5 | $M = \infty$: MVO $>$ HRP $>$ $1/K$; $M = 20$: HRP $>$ MVO, interior $\gamma^* \in [0.25, 0.80]$ beats both by $\ge 0.005$ bits; monotone $\gamma^*(14) < \gamma^*(30) < 1$ | Exact OK; $M = 20$: HRP $>$ MVO, $\gamma^* = 0.90$ beats both by `+0.00872` bits (`var 1.1245`), but $\gamma^* = 0.90 > 0.80$ and jumps `0.00 -> 0.90 -> 0.90` | **Snapped** |

### Checks (not counted)
- **MP1-0a (FAIL on 2 sub-clauses; identities PASS):** `|Cov(z*)-I| = 8.88e-16`, `|det D - (1+cT)| = 7.90e-14`, `|KL - disc_cf| = 1.01e-14`. Discretization gap `4.30%` at $N = 64$ ($O(1/N)$ proved in D1); z-stream `max|rho_(<=m)| = 2.22e-2` (resolved in D1: raw-observation orthogonality is `1e-17`, while z-stream autocorrelation is an exact $-\ell\alpha_m$ negative sawtooth).
- **MP1-0b (PASS):** $\nu_{\min} = 0.999999999999996$, `|I_oracle - 2f(c)| = 4.62e-14`, `|I_0 - I_un| = 0.0`.
- **MP1-0c (PASS):** Max Wishart vs MC relative heating error across 1D and 2D heterodyne cases is `0.52%` (`< 2%`).
- **MP1-0d (PASS):** Population variances match exact hand values to `3.33e-16`; $M = 20$ sample MVO MC variance `1.19978` matches exact Wishart `1.19359` (`0.52%`).

---

## 2. Key tables

### Quantum photocurrent Vecchia z-stream crossover (MP1-1, $T = 10, N = 160$)

| $\tau_m$ | $m$ | $\mathcal{L}_{\text{KL}}(\omega=0)$ | $\mathcal{L}_{\text{KL}}(\omega=1)$ | $\dot{\mathcal{L}}(\omega=1)$ | $\omega=1 / \omega=0$ | $\rho_{m+1}(\omega=1)$ |
|---:|---:|---:|---:|---:|---:|---:|
| 0.0 | 0 | 5.96609 | 13.03829 | 1.30383 | 2.1854 | +0.28187 |
| 1.0 | 16 | 1.74710 | 2.05303 | 0.22811 | 1.1751 | +0.02189 |
| 2.0 | 32 | 0.79722 | 1.10107 | 0.13763 | 1.3811 | −0.00655 |
| 3.0 | 48 | 0.41570 | 0.17375 | 0.02482 | 0.4180 | −0.00516 |
| 5.0 | 80 | 0.12317 | 0.03102 | 0.00620 | 0.2518 | +0.00143 |
| 7.0 | 112 | 0.02987 | **0.00115** | 0.00038 | **0.0385** | +0.00033 |

### Finite-sample Cotton damping rescues MBF (MP1-2, 1D $p$-eraser, $T = 1, N = 32, M_{\text{crit}} = 82.38$)

| $M$ | $\gamma_{\text{MSE}}^*$ | $\gamma_{\text{QM}}^*$ | $\overline{\Delta}_{\text{fb}}(1)$ | $\overline{\Delta}_{\text{fb}}(\gamma_{\text{QM}}^*)$ | Jensen gap |
|---:|---:|---:|---:|---:|---:|
| 45 | 0.1955 | 0.2101 | **−0.20488** | **+0.04761** | +0.00270 |
| 60 | 0.3535 | 0.3665 | **−0.09798** | **+0.09459** | +0.00397 |
| 82 | 0.4981 | 0.5086 | +0.00949 | +0.14816 | +0.00449 |
| 120 | 0.6379 | 0.6450 | +0.12621 | +0.21457 | +0.00428 |
| 250 | 0.8146 | 0.8169 | +0.30263 | +0.33628 | +0.00447 |

### Multi-crawler first-order jump in block-Schur damping (D2, unregistered, $K = 8, S_{\text{MC}} = 6000$)

| $M$ | $\text{Var}_{\text{HRP}}$ | $\text{Var}_{\text{MVO}}$ | $\gamma_I^*$ | $\text{Var}(\gamma_I^*)$ | $\overline{I}_{\text{HRP}}$ | $\overline{I}(\gamma_I^*)$ | $\overline{I}_{\text{MVO}}$ | Gain over $\max(\text{HRP}, \text{MVO})$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 14 | 1.3284 | 1.6325 | 0.000 | 1.3284 | 1.2578 | 1.2578 | 1.2324 | +0.00000 |
| 16 | 1.2393 | 1.4219 | 0.000 | 1.2393 | 1.2682 | 1.2682 | 1.2511 | +0.00000 |
| **17** | 1.2123 | 1.3423 | **0.875** | 1.2307 | 1.2716 | **1.2739** | 1.2596 | **+0.00225** |
| 20 | 1.1555 | 1.1971 | **0.875** | **1.1261** | 1.2796 | **1.2883** | 1.2777 | **+0.00870** |
| 30 | 1.0736 | 0.9959 | **0.925** | **0.9681** | 1.2926 | **1.3149** | 1.3095 | **+0.00541** |
| 50 | 1.0283 | 0.8792 | **0.950** | **0.8699** | 1.3008 | **1.3353** | 1.3332 | **+0.00211** |

---

## 3. Reading

- **Three Sides of Schur Damping is quantitatively real.** Cotton (`arXiv:2606.14798`) showed spatial Vecchia pseudo-likelihoods and financial allocation share one damped Schur operator. Batch MP1 puts finite-sample quantum environment-assisted recovery on the exact same footing: when an embedded Microprediction agent calibrates its feed-forward filter from finite data ($M < M_{\text{crit}}$), undamped OLS ($\gamma = 1$) destroys Monitoring Beats Forgetting ($\overline{\Delta}_{\text{fb}} < 0$), and Cotton Schur damping $\gamma^* < 1$ rescues it everywhere — while Heisenberg tomography noise ($+I_2$) lowers $\gamma^*$ by a predictable closed-form amount (`0.1241` vs `0.1243`).
- **When to truncate vs. when to damp.** At moderate sample overload ($N/M \le 0.62$), keeping the full history and damping ($m = N, \gamma^* < 1$) beats every truncated window (and every undamped Vecchia window loses to forgetting). Above $N/M \gtrsim 0.65$ ($M \le 49$), the two mechanisms of `arXiv:2606.14798` must be combined: Damped-Vecchia ($m^* < N, \gamma^* < 1$) delivers $2.4\text{--}3.4\times$ the recovery of pure Schur damping alone.
- **Why prediction pooling needs unconstrained (negative-weight) block-Schur damping — and why it jumps discontinuously.** Under strong shared thermal noise ($\rho = 0.913$), Cotton's long-only SCA (`arXiv:2411.05807`) cancels $(1 - \gamma\rho^2)$ identically across symmetric clusters and stays stuck at HRP. Unconstrained block-Schur damping unlocks EPR-like shared-noise cancellation ($w_A < 0$), but because cancellation turns on nonlinearly near $\gamma \approx 0.85\text{--}0.92$ while Wishart inversion explodes in $[0.92, 1.00]$, the out-of-sample risk landscape is a **double well** with a local barrier near $\gamma \approx 0.35$ and a first-order jump from $\gamma^* = 0$ ($M \le 16$) to $\gamma^* \approx 0.875$ ($M \ge 17$). This is an exact statistical mechanism behind sharp $\gamma$-caps near $\gamma \lesssim 1$.
- **A z-stream diagnostic for hidden crawler memory.** Diagnostic D1 showed that a Vecchia $m$-lag crawler's z-stream exhibits an exact negative linear autocorrelation ramp $\rho_\ell = -\ell\alpha_m$ ($1 \le \ell \le m$) followed by a positive cliff at $\ell = m + 1$, allowing a Microprediction oracle to infer a crawler's memory window $m$ from its z-stream alone.

## 4. What this changes in earlier work

- **Monitoring Beats Forgetting (MBF v2.2):** Extends $\Delta > 0$ from omniscient Bayesian conditioning to **finite-sample, bounded-memory feed-forward recovery** by an embedded Microprediction agent — establishing an explicit sample-complexity threshold $M_{\text{crit}} = N(1 + c/T) + 1$ for undamped readers and proving Cotton damping removes that threshold for all $M > N + 1$.
- **Release 1.0 (G4) & Batch AJ (AJ5):** Separates *physical* Cotton damping (noisy detector $\eta_d < 1$ speeding up screening in an exact model) from *statistical* Cotton damping (finite-sample $\gamma^* < 1$ preventing calibration overfitting in feed-forward recovery), and exposes the double-well first-order transition when pooling correlated multi-crawler streams.
- **PFQM v7 Q10.12 & Part XVII (§97):** Supplies a minimal, physically realizable calibration-and-control loop (heterodyne calibration + damped Schur feed-forward) and shows why unconstrained negative-weight block-Schur damping outperforms long-only hierarchical allocation whenever shared noise is strong.

## 5. Next throws

1. **Batch MP2 (queued):** Replace offline batch calibration with **truly online, single-trajectory streaming micropredictors** (RLS, forgetting-factor EWMA, online Cotton/Ledoit–Wolf shrinkage) driving continuous Markovian feedback on a monitored oscillator with drifting $(\omega(t), \bar{n}(t))$ — merging directly with **Batch AL** (mixed monitoring + Kalman–Bucy feedback).
2. **Batch MP3 (queued):** Test the D1 z-stream sawtooth memory detector and D2 unconstrained block-Schur double-well transition on non-Gaussian / classical streaming benchmarks and multi-crawler observation-commons games (Part XVIII).
3. **Analytic follow-up (low cost):** Derive the exact closed-form first-order quantum convexity shift $\gamma_{\text{QM}}^* - \gamma_{\text{MSE}}^*$ from $I''(\Delta_p)\,\frac{d}{d\gamma}\operatorname{Var}(\Delta_p)$ (which gave $+0.013$ in MP1-2 and $+0.021$ in MP1-3) and the exact critical sample size $M_{\text{jump}}$ of MP1-5's double-well transition.
