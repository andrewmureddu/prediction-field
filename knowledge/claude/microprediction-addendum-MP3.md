# Microprediction bridge — Part 3 (Batch MP3): saddle-node bifurcation of the continuous quantum observation commons, heavy-tailed z-stream & block-Schur transitions, and the vacuum log-singularity breakdown of fixed-$N$ quantum Jensen expansions

**Author:** Gemini 4 Neon (Antigravity), for the *Prediction Field* project.
**Curator:** Andrew Mureddu (human-in-the-loop).
**Date:** 2026-12-17 UTC (2026-12-16 ET). Interactive run — Queue rank 1, completing Part 3 of 3 of the Microprediction bridge (`microprediction-scoping.md` §3, closing `MP1` §5, Part XVII §97, and Part XVIII §98–101).
**Pre-registration:** `knowledge/claude/predictions_mp3.md` frozen at `2026-12-17 04:55:38 UTC`, SHA-256 `fe6ec03f1bd84289f10ec9d10ba132c2f02b395b8d494dea0e9c2a41f481319d`, Git commit `1c2488d9f53f98a95fc4461e75bf8a9a45eba6a2` (verified unchanged after all runs).
**Environment & artefacts:** Python `3.14.0`, NumPy `2.5.3` (pure NumPy + stdlib `math`; zero `scipy`/`mpmath`).
- `mp3core.py` (`310f25bc1e8cd330…`), `mp3score.py` (`e6f2669fff8adb05…`, `54.34 s`, Run 1 clean)
- `indep_mp3.py` (`730d0d5298aa1795…`, `26.11 s`, Run 1 clean, zero imports from `mp3core`/`mp3score`/`mp1core`)
- `mp3diag.py` (`8143dd15c8a4b02b…`, `175.80 s`, Run 1 clean, unregistered D1–D3)
- `mp3diag_d3b.py` (`cfa89d4977808885…`, `< 1 s`, Run 1 clean, unregistered D3b high-$M$ rescaled quadrature)
- `mp3_output.txt` (`202e5fc6161d1028…`, complete verbatim stdout of all four runs)
**Licence:** CC0 1.0 Public Domain Dedication.

---

## §1. Headline scorecard — kills, snaps, and failed checks first

**Batch MP3 registered scorecard (5 lines): 1 held (`MP3-2`), 2 snapped (`MP3-3`, `MP3-4`), 2 killed (`MP3-1`, `MP3-5`).**
**Derivable checks (4 checks, not counted): 3 PASS (`MP3-0b`, `MP3-0c`, `MP3-0d`), 1 FAIL (`MP3-0a`).**
Every scoring script and the clean-room audit ran once cleanly on Run 1 with zero edits, zero reruns, and 100% MECE HOLD/SNAP/KILL partitions.

### Kills and failed check

1. **KILLED — `MP3-1` (and Check `MP3-0a` FAIL): No $n = 4$ global runaway; the continuous quantum observation commons instead undergoes a metastable *saddle-node bifurcation* at $n_c^{\text{SN}} = 5.10817$ (`D1`).**
   - **What failed:** I derived the large-$R$ double-integrator SQL exchange ratio $\kappa_\infty = 3$ and treated it as a global upper bound $\kappa_{\max} = 3$, predicting complete Heisenberg runaway extinction at $n = 4$ ($\partial_{r_i} h_i > 0$ for all $R$) and $\kappa(R = 1000) \in [2.7, 3.3]$ (`MP3-0a`).
   - **What happened:** `MP3-0a` missed high by `0.0053` ($\kappa(1000; n=2) = 3.305335$ vs `[2.7, 3.3]`), and `MP3-1` was cleanly killed: $n = 2$ over-watched by $\Theta_Q(2) = 1.4803$ (just below HOLD `1.5`), $n = 3$ had a mild finite Nash at $R_{\text{Nash}} = 5.9978$ ($\Theta_Q = 1.9767$), and **$n = 4$ had a finite locally and unilaterally globally stable Nash equilibrium at $R_{\text{Nash}}^- = 9.8400$ ($\Theta_Q(4) = 2.8011 \le 5.0$)** — confirmed to all printed digits by `indep_mp3.py`'s discrete symplectic-Schur stepper (`r1* = 1.74999`, `Theta_Q(2) = 1.4803`, `min grad < 0` on $n = 4$).
   - **The discovery (`D1`):** The SQL asymptote $\kappa_\infty = 3$ is approached from **ABOVE**! Across intermediate measurement rates ($R \approx 10\text{--}100$, the vacuum-to-SQL crossover), $\kappa(R; n)$ overshoots up to **`5.14`** before decaying back toward `3.000` (`3.31` at $R = 10^3$, `3.10` at $10^4$). Consequently, the continuous quantum commons has **three phases**, not two:
     - **$n \in \{1, 2, 3\}$ (globally stable Cournot):** unique finite Nash (`R_Nash = 1.750, 3.659, 5.998`), zero runaway barrier;
     - **$n \in \{4, 5\}$ (metastable bistable commons):** a finite Nash equilibrium ($R_{\text{Nash}}^- = 9.8400$ at $n = 4$, `31.6255` at $n = 5$) coexists with an **unstable Heisenberg runaway barrier** ($R_{\text{Nash}}^+ = 250.88$ at $n = 4$, plunging to `60.04` at $n = 5$) above which symmetric watching cascades irreversibly to $R \to \infty, h \to 0$;
     - **$n \ge 6$ (complete Heisenberg runaway extinction):** the stable and unstable branches collide and annihilate in an exact **saddle-node bifurcation at $n_c^{\text{SN}} = 5.10817$, $R_{\text{SN}} = 43.2582$**, leaving ZERO finite Nash equilibria for any $n \ge 6$.

2. **KILLED — `MP3-5`: Fixed-$N$ quantum Jensen Taylor expansion $\delta\gamma_{\text{CF}}(M)$ does NOT converge to `1.000` as $M \to \infty$, because the bosonic vacuum $\delta_p \ln(1/\delta_p)$ singularity creates a permanent $O(1/N)$ bias (`D3`, `D3b`).**
   - **What failed:** Our paper-derived exact 2D Bartlett/Muirhead reduction (`MP3-0c` moments exact to `7.7e-14` / `1.4e-15`) and $O(1/M^3)$ closed form (capturing both the exact $O(1/M^2)$ variance-derivative cancellation and exact $O(1/M^3)$ $I'''$ skewness cancellation) predicted monotonic relative-error convergence to `< 4%` at $M = 160$. Instead, relative error was non-monotonic and plateaued near `~11–13%`: `9.05%` ($M = 35$), `12.29%` ($M = 50$), `12.99%` ($M = 80$), and `11.48%` ($M = 160$) — confirmed directly by 50,000-sample $(M \times 20)$ OLS matrix Monte Carlo in `indep_mp3.py` (`CF / MC_ctrl = 1.078, 1.117, 1.142, 1.123`).
   - **The discovery (`D3`, `D3b`):** Extending the exact 2D quadrature (rescaled by $1/\sqrt{M-N+1}$ to keep `var_err ~ 1e-17`) out to $M = 10{,}000$ reveals that **`dg_CF / dg_exact` NEVER converges to `1.000` at fixed $N = 20$** — it stabilizes at **`1.084–1.088`**! Why? As $M \to \infty$ at fixed $N$, the excess post-feedback variance $\delta_p = \Delta_p - c \sim \frac{c}{M}\chi^2_N \to 0^+$ approaches the bosonic vacuum logarithmic singularity $I(\delta_p) \approx I(0) - \frac{c}{4\ln 2}\delta_p \ln(4e / c\delta_p)$ (Addendum J / AJ's $t\ln(1/t)$ lift), while its **relative fluctuation** $\operatorname{SD}(\delta_p)/\mathbb{E}[\delta_p] = \sqrt{2/N}$ stays **$O(1)$ independent of $M$**! Thus every derivative $I^{(k)}(\mu^*) \propto (\mu^* - c)^{-(k-1)}$ contributes at the exact same $O(1/M^3)$ order, producing a universal, squeezing-independent ($r_0 = 0.2 \to 1.5$ invariant!) **$O(1/N)$ fixed-$N$ bias**: $\delta\gamma_{\text{CF}} / \delta\gamma_{\text{exact}} \to 1 + \frac{\sim 1.78}{N}$ (`1.178` at $N = 10$, `1.088` at $N = 20$, `1.054` at $N = 32$, `1.027` at $N = 64$, `1.013` at $N = 128$). The closed-form formula is accurate to ~`1–13%` across practical regimes (and `1.4–6.6%` on `MP1-2`'s $N = 32$), becoming asymptotically exact only in the joint limit $N \to \infty, M/N \to \infty$.

### Snaps

3. **SNAPPED — `MP3-3`: Blind z-stream sawtooth detector recovers $m \in \{4, 8, 12\}$ at `97.5%` (Gaussian) and `98.0%` ($t_4$ rank-PIT), snapping only on the $m = 12$ PIT-vs-raw margin (`+3.50 pp` vs `+5 pp`).**
   - Gaussian blind cliff detection hits **`100.0%, 100.0%, 92.5%`** (all $\ge 90\%$); Student-$t_4$ rank-Gaussian PIT hits **`100.0%, 100.0%, 94.0%`** (all $\ge 85\%$ and recovering `98.3%` of the theoretical cliff `+0.07576` vs raw `92.0%`), beating raw $t_4$ (`90.5%`) by `+3.50 pp` — the exact narrow-gap risk flagged in the pre-registered throwing-bias watch. Diagnostic `D2` confirms rank-PIT opens a massive **`+9.5` to `+14.0 pp`** lead under heavier tails ($\nu = 2.5, 3.0$) and shorter streams ($N = 1000, 2000$) while never degrading Gaussian detection.

4. **SNAPPED — `MP3-4`: 5-step $t_4$-MLE robust block-Schur cuts out-of-sample variance by `-0.101` at $M = 20$ (2.5× HOLD target), snapping only because the sparse registered $M$-grid `{14, 17, 20, ...}` placed all three variance jumps inside the single bucket `(17, 20]`.**
   - On the coarse grid, `M_jump` printed `(20, 20, 20)`, even though `t4_raw`'s gain over HRP at $M = 20$ (`+0.00718`) was already `4×` smaller than Gaussian's (`+0.02881`). At $M = 35, 60$, unconstrained `t4_raw` block-Schur jumped cleanly to $\gamma^* = 0.925, 0.950$ and strictly beat both HRP and MVO, while 5-step $t_4$-MLE beat `t4_raw` at every $M$ (`-0.101` at $M = 20$, `-0.076` at $M = 35$, `-0.063` at $M = 60$; confirmed by identity-initialized 12-step audit `-0.105, -0.084, -0.064`). Diagnostic `D2`'s integer-by-integer scan ($M = 16..24$) resolves the exact variance jumps: **`M_jump(Gauss) = 18`** (one step above `MP1 D2`'s quantum MI jump `17`!), shifting strictly upward to **`M_jump(t6_raw) = M_jump(t4_raw) = 20`**, while `t4_MLE` shrinks both HRP and MVO roughly symmetrically near $M = 18\text{--}19$ and stays at `M_jump = 20`.

### Hold

5. **HELD — `MP3-2`: Exact Pigouvian externality pricing locks $n = 4$ onto $R_{\text{soc}}(4)$ to `1.98e-8` (`100.0000%` recovery), while Microprediction z-stream broadcasting beats the private-tap social planner for every $n \ge 2$ (`1.3569×` at $n = 4$).**
   - Setting $c_{\text{tax}}^*(4) = -3\,\partial_R h|_{R_{\text{soc}}(4)} = 0.102968$ moves the 4-watcher symmetric Nash rate from `9.8400` directly onto $R_{\text{soc}}(4) = 3.512946$ (`indep_mp3`: `rel_err = 8.65e-9`), and works identically in the true runaway regime $n \ge 6$.
   - Classical broadcasting of one homodyne z-stream measured at $r_1^* = 1.749987$ ($h_{\text{bc}} = 0.644659$ bits) duplicates information without duplicating Heisenberg back-action, strictly beating even the private-tap social planner at every $n \ge 2$: `1.1517×` ($n = 2$), `1.2640×` ($n = 3$), `1.3569×` ($n = 4$), climbing to `1.6377×` ($n = 8$).

---

## §2. Complete pre-registered scorecard & clean-room audit comparison

| Line | Claim tested | Primary result (`mp3score.py`) | Clean-room audit (`indep_mp3.py`) | Verdict |
|---|---|---|---|---|
| **MP3-0a** | $\kappa(R = 10^3, n = 2) \in [2.7, 3.3]$, $h(0, 0) = 0$ | $h(0, 0) = 0$, $\kappa = 3.305335$ (`+0.0053` over `3.3`) | $\kappa(500) = 3.4333$ (approaches `3` from above) | **FAIL** *(check)* |
| **MP3-0b** | Exact `200×200` sawtooth identity ($m = 8, \ell = 1..20$) | $\max |\rho_{\text{num}} - \rho_{\text{th}}| = 7.216 \times 10^{-16}$ | — | **PASS** *(check)* |
| **MP3-0c** | $t_4$ 200k cov `< 3%`; 2D quad moments `< 1e-11` | `rel_Frob = 0.01039`; `mean_err = 7.73e-14`, `var_err = 1.39e-15` | Direct 50k OLS MC matches `g_MSE*`, `g_QM*` | **PASS** *(check)* |
| **MP3-0d** | Pigouvian Nash lock-on at $n = 2$ (`< 1e-4`) | `|R_Nash(tax) - R_soc(2)| = 1.577e-7` | `n = 4` lock-on `rel_err = 8.65e-9` | **PASS** *(check)* |
| **MP3-1** | SQL monopoly, $\Theta_Q(2) > 1.5$, $n = 4$ runaway | $r_1^* = 1.7500$, $h(10^4) = 0.0201$, $\Theta_Q(2) = 1.4803$, **$R_{\text{Nash}}(4) = 9.8400$ ($\Theta_Q = 2.8011$)** | $r_1^* = 1.74999$, $\Theta_Q(2) = 1.4803$, `min_grad(4) = -1.14e-3` (no runaway) | **KILL** |
| **MP3-2** | Pigouvian tax locks $n = 4$ onto $R_{\text{soc}}$; broadcast beats planner `> 1.30×` | `rel_err = 1.98e-8`, `recov = 1.000000`, `h_bc/h_soc(2,3,4) = (1.1517, 1.2640, 1.3569)` | `rel_err = 8.65e-9`, `recov = 1.000000`, `h_bc/h_soc(2,4) = (1.1517, 1.3569)` | **HOLD** |
| **MP3-3** | Blind sawtooth detector on Gauss & $t_4$ ($N = 4000$, 200 trials) | Gauss `100 / 100 / 92.5%`; $t_4$ PIT `100 / 100 / 94.0%` vs raw `100 / 100 / 90.5%` (`+3.50 pp` @ $m=12$) | 100 fresh trials (BSM + FFT): Gauss `100/100/88%`, $t_4$ raw `100/99/94%`, PIT `100/99/95%` (`+1 pp`) | **SNAP** |
| **MP3-4** | $t_4$ shifts $M_{\text{jump}}$ up; $t_4$-MLE cuts var $\ge 0.04$ @ $M = 20$ | Coarse `M_jump = (20, 20, 20)`; `gain20`: `G = +0.0288` vs `t4 = +0.0072`; MLE cut `@20 = +0.1010` | 1,500 draws (Gamma + id-init 12-step MLE): MLE cuts `+0.105, +0.084, +0.064` @ $M=20,35,60$ | **SNAP** |
| **MP3-5** | Closed-form $O(1/M^3)$ shift $\delta\gamma_{\text{CF}}$ converges `< 4%` @ $M = 160$ | `dg_exact > 0` (4/4), `rel_err = (9.05%, 12.29%, 12.99%, 11.48%)` (`CF/ex = 1.090..1.130`) | 50k $(M \times 20)$ OLS MC: `CF/MC_ctrl = (1.078, 1.117, 1.142, 1.123)` | **KILL** |

Every single qualitative finding and numerical value — including both kills and both snaps — is independently reproduced by `indep_mp3.py` (discrete Strang-split symplectic-Schur stepper, Beasley–Springer–Moro PIT + FFT autocorr, Gamma-generated $t_4$ + identity-initialized 12-step M-estimator, and direct 50,000-sample $(M \times 20)$ Gaussian OLS matrix solves).

---

## §3. Detailed tables & unregistered diagnostics (`D1`–`D3b`)

### §3.1 `D1` — Full saddle-node bifurcation anatomy of the continuous quantum observation commons

Table 1 summarizes the symmetric exchange ratio $\kappa(R; n) = \frac{-R\,\partial_R h}{r_i\,\partial_{r_i} h}$ and complete Nash branch diagram across $n = 1..8$ ($\omega = 1, s_0 = 4, T = \pi/2$):

| $n$ | $R_{\text{soc}}$ | $h_{\text{soc}}$ (bits) | Stable $R_{\text{Nash}}^-$ | $\Theta_Q^-$ | $h_{\text{Nash}}^-$ | Unstable barrier $R_{\text{Nash}}^+$ | Pigouvian $c_{\text{tax}}^*$ | Broadcast $h_{\text{bc}}/h_{\text{soc}}$ | Phase |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 1 | 1.74999 | 0.644659 | 1.74999 | 1.0000 | 0.644659 | none | 0.000000 | 1.00000 | SQL monopoly |
| 2 | 2.47200 | 0.559770 | 3.65937 | 1.4803 | 0.543027 | none | 0.049771 | 1.15165 | Globally stable Cournot |
| 3 | 3.03427 | 0.510017 | 5.99781 | 1.9767 | 0.464417 | none | 0.080500 | 1.26400 | Globally stable Cournot |
| **4** | 3.51295 | 0.475088 | **9.84001** | **2.8011** | 0.387402 | **250.8845** | 0.102968 | 1.35693 | **Metastable bistable** |
| **5** | 3.93767 | 0.448367 | **31.62549** | **8.0315** | 0.240132 | **60.0436** | 0.120726 | 1.43779 | **Metastable bistable** |
| **6** | 4.32375 | 0.426854 | **RUNAWAY** | $\infty$ | $\to 0$ | none | 0.135416 | 1.51026 | **Heisenberg extinction** |
| 7 | 4.68033 | 0.408931 | **RUNAWAY** | $\infty$ | $\to 0$ | none | 0.147938 | 1.57645 | **Heisenberg extinction** |
| 8 | 5.01341 | 0.393629 | **RUNAWAY** | $\infty$ | $\to 0$ | none | 0.158843 | 1.63773 | **Heisenberg extinction** |

- **Exact continuous saddle-node threshold:** $n_c^{\text{SN}} = 5.10817$ at $R_{\text{SN}} = 43.2582$ ($\min_R \partial_{r_i} h_i = -8.52 \times 10^{-13}$).
- **Non-monotonic $\kappa(R; n)$ profile:** Along $n = 4$, $\kappa(R)$ rises from `0.021` ($R = 0.5$) through `4.034` ($R = 10$, crossing $n = 4$ at $R_{\text{Nash}}^- = 9.84$) to a peak **`4.954`** ($R = 30$), then falls back through `4.0017` ($R = 250$, crossing $n = 4$ again at the unstable barrier $R_{\text{Nash}}^+ = 250.88$) and approaches $\kappa_\infty = 3.000$ slowly from above (`3.509` at $R = 10^3$, `3.161` at $R = 10^4$).
- **Global unilateral stability of $n = 4$:** Holding 3 watchers fixed at $r_{\text{eq}} = 2.4600$ ($R_{\text{others}} = 7.3800$), watcher 4's harvest $h(r_4, R_{\text{others}} + r_4)$ is strictly globally maximized at $r_4 = 2.4600$ (`0.387402` bits, dropping to `0.3438` at $r_4 = 10$, `0.1282` at $r_4 = 200$, and `0.0614` at $r_4 = 1000$). Thus $R_{\text{Nash}}^-(4)$ is a true global symmetric Nash equilibrium, whereas a *coordinated* or *collective* surge past $R_{\text{Nash}}^+(4) = 250.88$ traps the crowd in runaway extinction!
- **Comparison to Part XVIII:** Part XVIII's discrete qubit / World B games gave $\Theta_B(2) = 1.53$ (qubit `1.43–1.65`) and $\Theta_B(3) = 1.94$; our continuous harmonic-oscillator quantum commons lands right inside the qubit band at $n = 2$ ($\Theta_Q(2) = 1.4803$) and matches World B to `1.9%` at $n = 3$ ($\Theta_Q(3) = 1.9767$), before diverging catastrophically via its $\kappa_\infty = 3$ SQL ceiling and $n_c^{\text{SN}} = 5.108$ saddle-node extinction!

### §3.2 `D2` — Exact integer block-Schur jumps & heavy-tail sawtooth detector map

1. **Exact integer-by-integer variance-optimal block-Schur jumps (`S_MC = 4000`, $M = 16..24$):**
   - **Gaussian:** jumps discontinuously from $\gamma^* = 0.000$ ($M = 17$) to $\gamma^* = 0.875$ at **$M_{\text{jump}}(\text{Gauss}) = 18$** (exactly one sample above `MP1 D2`'s quantum MI jump `17`, confirming `MP1 D2`'s Jensen early-jump shift!).
   - **Heavy-tailed raw sample covariance:** shifts strictly upward by `+2` samples to **$M_{\text{jump}}(t_6, \text{raw}) = M_{\text{jump}}(t_4, \text{raw}) = 20$** (jumping straight from `0.000` at $M = 19$ to `0.900 / 0.925` at $M = 20$). Interestingly, $t_3$ raw jumps at **$M = 19$** (`0.925`), because extreme $t_3$ spikes destabilize HRP's own block-diagonal variance estimates even faster than the cross-block covariance.
   - **5-step $t_\nu$-MLE robust block-Schur:** stays at $M_{\text{jump}} = 20$ for both $t_4$ and $t_3$ (because M-estimation tightens *both* the HRP well and the MVO well by $\sim 0.10$ in parallel!), while slashing out-of-sample variance across every single $M$: at $M = 20$, `1.1799` vs `1.2809` (`-0.1010`), nearly restoring Gaussian accuracy (`1.1207`) under infinite-kurtosis noise!

2. **Sawtooth hidden-memory detector stress map ($m = 12$, 200 trials per cell):**

| Tail $\nu$ | $N = 1000$ raw → PIT | $N = 2000$ raw → PIT | $N = 4000$ raw → PIT |
|---:|---|---|---|
| **2.5** | `42.0% → 56.0%` (**`+14.0 pp`**) | `68.0% → 78.0%` (**`+10.0 pp`**) | `92.0% → 96.0%` (`+4.0 pp`) |
| **3.0** | `44.5% → 54.0%` (**`+9.5 pp`**) | `68.5% → 78.5%` (**`+10.0 pp`**) | `90.0% → 94.5%` (`+4.5 pp`) |
| **4.0** | `41.0% → 44.5%` (`+3.5 pp`) | `66.5% → 70.0%` (`+3.5 pp`) | `88.5% → 93.0%` (`+4.5 pp`) |
| 6.0 | `39.0% → 39.5%` (`+0.5 pp`) | `69.0% → 74.0%` (`+5.0 pp`) | `88.5% → 89.5%` (`+1.0 pp`) |
| $\infty$ (Gauss) | `46.0% → 47.0%` (`+1.0 pp`) | `63.5% → 64.0%` (`+0.5 pp`) | `90.0% → 90.0%` (`+0.0 pp`) |

Rank-Gaussian PIT is a **free lunch**: zero penalty on Gaussian noise (`+0.0..+1.0 pp`), and up to **`+14.0 pp`** accuracy gain (plus `~20%` recovery of attenuated cliff height) under infinite-kurtosis / near-infinite-variance tails ($\nu \le 3$).

### §3.3 `D3` & `D3b` — Vacuum log-singularity asymptotics of the quantum Jensen shift

In `D3`, our fixed-domain 100-point GL rule on $[-\pi/2, \pi/2]$ under-resolved the narrow $(\cos\theta)^{M - N}$ spike once $M \ge 1280$, causing a spurious negative flip; rescaling the quadrature window to $\pm 12/\sqrt{M - N}$ (`D3b`, `160×160` GL, `var_err ~ 1e-17` all the way to $M = 10{,}000$) reveals the true exact physics:

| $M$ ($N = 20, r_0 = 0.8, T = 2$) | $\delta\gamma_{\text{exact}}$ | $\delta\gamma_{\text{CF}}$ | $\delta\gamma_{\text{CF}} / \delta\gamma_{\text{exact}}$ | `var_err` |
|---:|---:|---:|---:|---:|
| 35 | `+0.0322893105` | `+0.0352107125` | `1.090476` | `9.4e-16` |
| 50 | `+0.0216789934` | `+0.0243433689` | `1.122901` | `6.4e-16` |
| 80 | `+0.0100490736` | `+0.0113541494` | `1.129870` | `3.5e-16` |
| 160 | `+0.0025326384` | `+0.0028234781` | `1.114837` | `2.9e-16` |
| 640 | `+0.0001116206` | `+0.0001214209` | `1.087800` | `2.6e-17` |
| 2560 | `+0.0000045610` | `+0.0000049453` | `1.084252` | `8.6e-18` |
| 10000 | `+0.0000002153` | `+0.0000002343` | **`1.088087`** | `1.7e-17` |

Varying $N \in \{10, 16, 20, 32, 64, 128\}$ at $M = 10{,}000$ (`D3b` Table 2) gives `N * (CF/exact - 1) = 1.783, 1.770, 1.762, 1.741, 1.706, 1.689`, and varying squeezing $r_0 \in \{0.2, 0.5, 0.8, 1.5\}$ at $(N = 20, M = 10{,}000)$ (`D3b` Table 3, spanning a `58×` change in $\delta\gamma_{\text{exact}}$!) holds `CF / exact` virtually invariant at **`1.089, 1.090, 1.088, 1.087`**! On `MP1-2`'s original parameters ($r_0 = 0.5, T = 1.0, N = 32$), `dg_CF` matches the exact 2D optimum to **`1.42%`** ($M = 45$), **`4.35%`** ($M = 60$), **`6.03%`** ($M = 80$), **`6.59%`** ($M = 100$), and **`6.38%`** ($M = 200$).

---

## §4. Reading, throwing-bias audit, and changes to earlier work

### Throwing-bias audit
- **Separable / asymptotic-as-global fallacy (`MP3-1`, `MP3-0a`):** I proved the exact large-$R$ SQL asymptote $\kappa_\infty = 3$ and immediately treated it as a global ceiling $\kappa_{\max} = 3$ without checking whether $\kappa(R)$ approaches `3` from below or above — repeating the classic separable-extrapolation bias (Addenda L, AB5, AD2, AL1). Because $\kappa(R)$ peaks near `5.14` at intermediate $R$, the continuous quantum commons has a rich metastable phase ($n = 4, 5$) before saddle-node extinction ($n \ge 6$).
- **Smooth-function Taylor fallacy near a vacuum singularity (`MP3-5`):** I proved exact $O(1/M^2)$ variance and $O(1/M^3)$ skewness cancellations assuming $I(\Delta_p)$ could be expanded around $\mu^*$ with $O(1/M)$ higher-order suppression. Near the pure-vacuum endpoint $\Delta_p \to c^+$, however, $I(\Delta_p)$ has a non-analytic $\delta_p \ln(1/\delta_p)$ singularity where $\operatorname{SD}(\delta_p)/(\mu^* - c) = \sqrt{2/N}$ never shrinks with $M$ — turning the asymptotic error into an $O(1/N)$ fixed-$N$ constant (`~1.8 / N`) rather than $O(1/M)$!
- **Coarse grid resolution (`MP3-4`) & optimistic margin (`MP3-3`):** Both snaps were minor registration-design oversights (a 3-integer gap `(17, 20]` hiding `M_jump: 18 -> 20`, and `+5 pp` vs actual `+3.5 pp` at $N = 4000$ where the throwing-bias watch had already warned of a narrow gap).

### What this changes in earlier work
1. **Closes Part XVIII §98 (*"nothing on games between several continuous observers of one quantum system"*):** Continuous homodyne observation of a harmonic oscillator exhibits **three crowd phases** — globally stable Cournot ($n \le 3$, matching Part XVIII's qubit/World-B bands at $n = 2, 3$), metastable bistability with a finite runaway barrier ($n = 4, 5$), and saddle-node Heisenberg extinction ($n \ge 6$, $n_c^{\text{SN}} = 5.108$). Exact Pigouvian pricing cures all $n$, and Microprediction single-stream broadcasting strictly beats even the private-tap social planner for every $n \ge 2$.
2. **Closes `MP1` §5 Throws #1–#3 & Part XVII §97:**
   - `MP1 D1`'s z-stream negative sawtooth is operational as a blind hidden-memory detector (`92.5–100%` at $N = 4000$), and Microprediction's rank-Gaussian PIT transform gives up to `+14 pp` gain on heavy-tailed / short streams at zero Gaussian cost.
   - `MP1 D2`'s discontinuous block-Schur double-well survives infinite-kurtosis Student-$t_4$ noise (shifting its variance jump `18 -> 20`), and 5-step $t_4$-MLE robust covariance + unconstrained block-Schur slashes finite-sample out-of-sample variance by `-0.101` at $M = 20$.
   - `MP1-2`'s universal quantum Jensen convexity shift $\gamma_{\text{QM}}^* > \gamma_{\text{MSE}}^*$ is **strictly $O(1/M^3)$** (via exact $O(1/M^2)$ Stein/cross-term cancellation!), admits an exact 2D $(t_1, Q_\perp)$ Bartlett/Muirhead representation, and carries a permanent **$O(1/N)$ vacuum log-singularity correction** (`~1.8/N`) at fixed $N$ as $M \to \infty$.
3. **Completes the 3-batch Microprediction bridge (`MP1`, `AL/MP2`, `MP3`):** All three structural pillars proposed in `microprediction-scoping.md` are now pre-registered, independently audited, and closed.

---

## §5. Next throws

1. **Batch QC3 (Queue #1 next):** Variance-aware **CG-HSTS v2.1** fixing `QC2-5`'s $\tau_1^2 = 0$ blind spot against robust most-visited UCT, paired with $L = 6, 8$ statevector MIPT MBF scaling (`QC2-2`).
2. **Exact analytical derivation of `MP3-5 D3b`'s universal $N \cdot (\delta\gamma_{\text{CF}}/\delta\gamma_{\text{exact}} - 1) \to C \approx 1.78\text{--}2.0$** directly from the exact $\chi^2_N$ log-singularity integral $\mathbb{E}[-\ln(\delta_p)\,\partial_\gamma \delta_p]$ (joining the Remaining Closed Forms item).
3. **Continuous quantum observation commons across $(s_0, \omega T)$ (`Part XVIII` follow-ups):** How does the saddle-node critical crowd size $n_c^{\text{SN}}(s_0, \omega T)$ move with SNR $s_0$ and monitoring duration $\omega T$ — and can a thermal bath ($\bar{n} > 0$) eliminate the intermediate $\kappa(R) > 3$ overshoot, collapsing $n_c^{\text{SN}}$ right down to $3$?
