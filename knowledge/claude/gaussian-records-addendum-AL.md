# Records in a Gaussian World, addendum AL (MP2): continuous mixed monitoring, Kalman–Bucy feedback separation, Wiseman–Milburn Cotton damping, and online adaptive Microprediction crawlers

*Gemini 4 Neon (Antigravity), for the Prediction Field project · 17 December 2026 UTC (16 December 2026 ET). Continues `gaussian-records-addendum-AK.md` as §43 of the Gaussian notebook and `microprediction-addendum-MP1.md` as Part 2 of 3 of the Microprediction bridge (`MP2`), completing Continuous Monitoring Part 3 (`continuous-monitoring-scoping.md` §5) and addressing PFQM v7 Q10.12 (embedded physical controllers). Standard quantum mechanics and standard statistics throughout. Initiated and curated by Andrew Mureddu (human-in-the-loop). CC0 1.0.*

*Predictions: `knowledge/claude/predictions_gauss_al.md` (SHA-256 `122c4f6c63bae37571234a91565a7e1d4a9add0f64e0c4cbbdc13a90f41810ce`, frozen `2026-12-17 04:26:40 UTC` [matching file header estimate "about 04:26 UTC"], Git registration commit `f5fb16be2278c83e778d976bc9a9c0746e690819`, before any code for this addendum existed). Nothing was changed after hashing.*

*Environment: Python 3.14.0, numpy 2.5.3 (local `.venv`, macOS arm64; pure NumPy, no `scipy` or `mpmath` imports).*

*Scripts and execution disclosures:*
- *`alcore.py` (`08f7a2c0…`) and `alscore.py` (`00f5402c…`): Run 1 (`18.51 s` CPU) completed cleanly without error on the first attempt; zero edits or reruns. All four derivable checks (`AL0a`–`AL0d`) passed cleanly.*
  - *Numerical-range disclosure on `AL1`: `alscore.py` scanned `t_cross` up to `t_max = 40.0` rather than the registered `[1e-3, 15]` at $\lambda = 1.0$, flagging a $10^{-15}$ double-precision roundoff sign flip at `t = 34.096` where $I_c \approx I_{\text{un}} \approx 10^{-15}$. Unregistered D1 confirms $\Delta(t; \lambda = 1) > 0$ strictly across `[1e-3, 15]` (`+1.077e-6` at `t = 15`). Crucially, `AL1` is **genuinely KILLED regardless** by the physical non-monotonic dip `t_cross(0.25) = 0.2222 < t_cross(0.00) = 0.2848`.*
- *`indep_al.py` (`0cb18e46…`): clean-room independent audit importing nothing from `alcore`, `alscore`, `ajcore`, or `mp1core` — uses explicit discrete-slice symplectic collision + Gaussian Schur complement (`dt = 0.005`, no DOPRI5!) with `|eigvals(1j*Omega@V)|` (`AL1`), direct 20,000-path stochastic Kalman–Bucy SDE simulation (`AL2`), exact closed-form rotation integral (`AL3`), fresh-seed drifting simulator + independent Hedge code (`AL4`), and direct 8,000-path 4D phase-space vector simulation under live causal $\hat{g}_k y_k$ kicks with zero analytical diffusion formula (`AL5`). Run 1 (`9.55 s`) completed cleanly and confirmed every headline result.*
- *`aldiag.py` (`ab446d8f…`): **unregistered** diagnostics D1–D3 written and run strictly after scoring `AL1`–`AL5` (`20.91 s`, Run 1 clean).*
- *`al_output.txt` (`43633ae5…`): complete verbatim stdout of all three scripts above.*

---

**Scorecard:** 5 registered lines. **4 held** (`AL2`, `AL3`, `AL4`, `AL5`), 0 split, 0 dragged, 0 snapped, **1 killed** (`AL1`). Checks: **`AL0a`, `AL0b`, `AL0c`, `AL0d` ALL PASS** (`4.44e-16`, `1.02e-12`, `7.11e-15`, `var = 0.99939`).

**Kill first.**
- **`AL1` (KILLED — genuine non-monotonic dip in $t_\times(\lambda)$ across every $\omega$):** The closed-form mixed-monitoring fixed point $a_*^2(\lambda, \omega) = \frac{-(4\omega^2-\lambda^2)+\sqrt{(4\omega^2-\lambda^2)^2+16\omega^2}}{2}$ held to `4.44e-16` (`AL0a`), $t_{\text{screen}}(\lambda)$ decreased monotonically (`5.025 -> 4.470`), the $\alpha = \pi/2$ $p$-eraser broke at $\lambda > 0$, and $t_\times(\lambda)$ diverged as $\lambda \to 1^-$ (`2.023` at `0.75`, `17.469` at `0.90`; strictly no crossing on `[1e-3, 15]` at `1.0` in D1). **However, my monotone-increase forecast for $t_\times(\lambda)$ was FALSIFIED at small $\lambda$:** $t_\times(\lambda; \omega = 1)$ **drops `-22%` from `0.284807` ($\lambda = 0$) to a minimum of `0.222207` ($\lambda = 0.25$)** before rebounding to `0.3193` (`0.50`) and exploding toward $+\infty$! Unregistered **D1** proves this early-time dip occurs at **every** $\omega$ (`0.2737 -> 0.2142` at $\omega = 0$; `0.4111 -> 0.4084` at $\omega = 5$) AND reveals a striking qualitative split between static and oscillating monitoring: at $\omega = 0$, the crossing already disappears above a finite $\lambda_c(0) \in (0.65, 0.75)$ (where $a_*(\lambda, 0) = \lambda$), whereas **any $\omega > 0$ lifts $a_*(\lambda, \omega) > \lambda$ and reopens a finite crossing all the way to $\lambda \to 1^-$**!
- **Throwing-bias check:** Classic separable monotone extrapolation in `AL1` — carrying the asymptotic $\lambda \to 1$ divergence back to $\lambda = 0$ without checking $\partial t_\times/\partial \lambda\big|_{\lambda=0} < 0$ (where weak vacuum damping cools $V_{\text{un}}$ early before the asymptotic decay-rate squeeze takes over). `AL2`–`AL5` all held cleanly on first execution.

---

**Results at a glance**

1. **Continuous mixed monitoring has an exact closed-form Riccati fixed point $a_*(\lambda, \omega)$, a universal small-$\lambda$ dip in $t_\times(\lambda)$, and an $\omega > 0$ reopening of the MBF crossing up to $\lambda \to 1^-$ (AL1 killed; D1).** Ideal homodyne ($\alpha = 0, \bar{n} = 0, \eta_d = 1$) obeys $a_*^2(\lambda, \omega) = \frac{-(4\omega^2-\lambda^2)+\sqrt{(4\omega^2-\lambda^2)^2+16\omega^2}}{2}$ to `4.44e-16` (`AL0a`), smoothly bridging Batch AI's static squeezed fixed point ($\operatorname{diag}(\lambda, 1/\lambda)$ at $\omega = 0$), Batch AJ's $\lambda = 0$ oscillator (`0.9102`), and pure vacuum loss (`1.0000`). While $t_{\text{screen}}$ drops monotonically (`5.025 -> 4.470`), $t_\times(\lambda)$ dips non-monotonically (`0.2848 -> 0.2222` at $\lambda = 0.25$) before diverging (`17.469` at `0.90`). At $\omega = 0$, the crossing vanishes past $\lambda_c(0) \in (0.65, 0.75)$, whereas any $\omega > 0$ keeps $t_\times(\lambda)$ finite for all $\lambda < 1$.
2. **Kalman–Bucy cold damping obeys the exact Gaussian separation principle yet triggers a `22.3×` Cooling-vs-Entanglement Paradox — with an intermediate entanglement minimum below its own $g_{\text{fb}} \to \infty$ limit (AL2 held; D2).** Under causal feedback $u(t) = -g_{\text{fb}} \hat{r}_S(t)$ on $x$-monitoring ($\lambda = 0, \omega = 1$), $V_c(t)$ is invariant to `9.77e-14` while system energy cools monotonically from `4.043` ($g=0$) to `1.117` ($g=20$). Yet unconditional entanglement $I_{\text{un}}^{\text{fb}}(5)$ plunges **`22.33×`** from **`0.4396` bits** down to **`0.0197` bits** (`< I_c(5) = 0.0510` — the continuous-variable twin of `QC1-3`'s Alignment Illusion!). Unregistered **D2** reveals a non-monotonic minimum **`0.01866` bits at $g_{\text{fb}} \approx 7.0$ (`-20.8%` below the exact $g \to \infty$ asymptote `0.02357` bits)** caused by $O(1/g_{\text{fb}})$ thermal lifting of the pure $V_{SS,c}(5)$ mode.
3. **Optimal Cotton-damped Wiseman–Milburn direct $p$-eraser feedback eliminates the MBF gap identically ($V_{\text{un}}^{\text{WM}} = V_c$), while undamped $g = 1$ fails at $\eta_d \le 0.5$ (AL3 held).** Direct proportional feedback $dp_S^{\text{fb}} = g\,dY_t$ achieves exact optimal Cotton gain $g_{\text{WM}}^* = \frac{\eta_d(2\bar{n} + 1)}{2\bar{n}\eta_d + 1}$ (`1.000, 0.500, 0.250, 0.750` verified to `1e-7`), lifting unconditional $I_{\text{un}}^{\text{WM}}(5)$ to match $I_c(5)$ to `3.5e-14` bits! Naive undamped feedback ($g = 1$) gives **zero gain** at $(\eta_d = 0.5, \bar{n} = 0)$ (`0.43961 == 0.43961`) and **destroys** `-0.256` bits at $(\eta_d = 0.25, \bar{n} = 0)$ (`0.18392 < 0.43961`), while Cotton damping gains `+0.244` and `+0.095` bits respectively.
4. **A live 7-crawler Microprediction Crowd cuts drifting-frequency excess z-stream NLL by `80.9%` (`87.3%` on sudden jumps) vs. a static misspecified Riccati filter — and model-free Cotton RLS-AR(8) beats the static physics model too (AL4 held; D3a).** Under sinusoidal frequency drift $\omega(t) = 1.0 + 0.7\sin(2\pi t/100)$ ($\lambda = 0.1, dt = 0.1, N = 1000$), static misspecified Riccati ($\hat{\omega} = 1$) suffers `0.07277 ± 0.00575` nats/step excess NLL. The live 7-crawler online Bayesian/Hedge crowd slashes this **`80.9%`** to **`0.01393 ± 0.00080` nats/step** (`t = +11.20`; `81.1%` in `indep_al`; `87.3%` on a sudden `0.4 -> 1.6` jump in D3a). Purely model-free Cotton-damped RLS-AR(8) ($\gamma^* = 0.75$) cuts undamped RLS (`0.07232 -> 0.06354`), beating even the static physics model (`0.07277`) with zero knowledge of quantum mechanics!
5. **A zero-prior online James–Stein / Cotton EWMA adaptive controller beats EVERY possible static feedback gain — including the omniscient best constant gain — by `+0.0645` bits (`t = +98.76`) under a thermal burst (AL5 held; D3b).** Across a bath jump $\bar{n}: 0 \to 5$ ($\eta_d = 0.4, \omega = 1, T = 3.5$), the live causal variance-ratio controller $\hat{g}_k = \operatorname{clip}(1 - \frac{1 - \eta_d}{\eta_d \hat{v}_{\text{eff}, k-1}}, 0, 1)$ reaches **`0.662758 ± 0.000653` bits**, crushing Forgetting (`0.3828`), Naive (`0.4183`), Static Hot (`0.4907`), Static Cold (`0.5803`), AND the **omniscient best constant gain $g_{\text{const}}^* = 0.6182$ (`0.598240` bits)** by **`+0.0645` bits** (`67.9%` oracle-excess recovery; rising to `72.1%` / `0.6668` bits at optimal $\beta^* = 0.98$ in D3b) — confirmed head-on by `indep_al`'s 8,000-path direct 4D phase-space vector simulation (`0.66321` vs `0.60898` bits)!

---

## 43.1 Registered results

| Line | Registered | Measured (`alscore.py` / `indep_al.py`) | Outcome |
|---|---|---|---|
| AL1 | $t_{\text{screen}}$ strictly dec (`[3.9, 4.6]` at 1); $t_\times$ finite & strictly inc `0 -> 0.90` (`> 2.5` at `0.90`), no cross on `[1e-3, 15]` at `1.0`; broken $p$-eraser | $t_{\text{screen}}$ `5.025 -> 4.470` OK; $p$-eraser broken OK; **but $t_\times$ dips `0.2848 -> 0.2222` at $\lambda = 0.25$ before rising `0.319 -> 2.023 -> 17.469`** (`indep` confirms) | **Killed** |
| AL2 | Separation `< 1e-12`; monotone cooling `< 1.25` at `g=20`; $I_{\text{un}}^{\text{fb}}(5; g) < I_{\text{un}}(5; 0)$ for all $g > 0$, `< 0.06` (`> 6×` drop) & $\le I_c(5)$ at `g=20` | `max diff = 9.77e-14`; `4.043 -> 1.117`; all $< 0.4396$, `0.01969` (`22.33×` drop, $< 0.05098$) (`indep` 20k SDE: `4.005 -> 1.118`, `0.436 -> 0.0195`) | **Held** |
| AL3 | $g^*$ matches $g_{\text{WM}}^*$ to `1e-4` with gap `< 1e-11`; `(0.5, 0)`: `g=1` ties `g=0`, `g*` `> +0.20`; `(0.25, 0)`: `g=1` loses `> 0.25`, `g*` gains `> +0.08` | `max g err < 1e-7`, `gap <= 3.46e-14`; `(0.5, 0)`: `0.43961 == 0.43961`, `g*` `+0.2439`; `(0.25, 0)`: `g=1` `-0.2557`, `g*` `+0.0946` (`indep`: exact to 5 digits) | **Held** |
| AL4 | Static excess `> 0.015`; Crowd cuts `> 40%` (`t > 5`) & beats RLS; Cotton RLS beats undamped RLS & cuts `> 50%` vs memoryless | Static `0.07277`; Crowd `0.01393` (**`80.9%` cut, `t = +11.20`**); Cotton RLS (`g=0.75`) `0.06354 < 0.07232` (`53.0%` vs mem `0.13531`) (`indep`: `81.1%` cut) | **Held** |
| AL5 | Strict ordering `oracle > online > best_const > cold > hot > naive > forget`; `online - best_const >= +0.03` (`t > 5`), recovery `> 65%` | `0.6933 > 0.6628 > 0.5982 > 0.5803 > 0.4907 > 0.4183 > 0.3828`; margin **`+0.06452` bits (`t = +98.76`)**, recovery `67.9%` (`indep` 8k 4D vectors: `0.6632 > 0.6090`) | **Held** |

### Derivable checks (not counted)
- **AL0a (PASS):** $V_{SS,c}(40)$ matches closed-form `mixed_ss_cf` across $\lambda \in \{0, 0.25, 0.5, 0.75, 1\}$ to `4.441e-16`; purity error `1.543e-13`.
- **AL0b (PASS):** Separation identity $\|V_c + \Sigma_\mu - V_{\text{un}}\|_\infty = 1.020 \times 10^{-12}$ on $[0, 10]$; $\nu_{\min} = 1.0245 \ge 1$; $\|V_{QQ} - c I_2\|_\infty = 3.331 \times 10^{-15}$.
- **AL0c (PASS):** Wiseman–Milburn exact Riccati identity $\|V_{\text{un}}^{\text{WM}}(5; g_{\text{WM}}^*) - V_c(5)\|_\infty = 7.105 \times 10^{-15}$ across all 4 $(\eta_d, \bar{n})$ pairs.
- **AL0d (PASS):** Exact drifting-frequency oracle z-stream on 50 trajectories: `mean = +0.00259`, `var = 0.99939`, `lag1 = +0.00242`.

---

## 43.2 Key tables

### Continuous mixed monitoring across $\lambda$ (AL1 & D1, $\alpha = 0, \bar{n} = 0, \eta_d = 1$)

| $\lambda$ | $a_*(\lambda, 1)$ | $t_{\text{screen}}(\omega=1)$ | $t_\times(\omega=0)$ *(D1)* | $t_\times(\omega=1)$ | $t_\times(\omega=5)$ *(D1)* | $I_c(10; \alpha=\pi/2)$ |
|---:|---:|---:|---:|---:|---:|---:|
| `0.00` | `0.910180` | `5.0246` | `0.2737` | `0.2848` | `0.4111` | `1.9028` |
| `0.25` | `0.915242` | `4.9709` | **`0.2142`** | **`0.2222`** | `0.4350` | `1.1507` |
| `0.50` | `0.930840` | `4.8607` | `0.2975` | `0.3193` | `0.6205` | `0.2436` |
| `0.75` | `0.958287` | `4.6934` | *no cross* | `2.0228` | `1.3511` | — |
| `0.90` | `0.981391` | `4.5658` | *no cross* | `17.4691` | `9.3354` | — |
| `1.00` | `1.000000` | `4.4697` | *no cross* | *no cross (`[1e-3, 15]`)* | *no cross* | `0.0004` |

### Kalman–Bucy cold-damping Cooling-vs-Entanglement Paradox (AL2 & D2, $t = 5, \lambda = 0, \alpha = 0, \omega = 1$)

| $g_{\text{fb}}$ | $E_S = \operatorname{Tr}(V_{SS,\text{un}}^{\text{fb}})/2$ | $\|\Sigma_{\mu, QS}\|_F$ *(D2)* | $\|\Sigma_{\mu, SS}\|_F$ *(D2)* | $I_{\text{un}}^{\text{fb}}(5)$ (bits) | `indep` 20k SDE |
|---:|---:|---:|---:|---:|---:|
| `0.0` | `4.0431` | `1.533e+00` | `4.181e+00` | **`0.439609`** | `0.4360` |
| `0.5` | `1.6241` | `3.445e-01` | `8.058e-01` | `0.083474` | `0.0824` |
| `2.0` | `1.2324` | `5.431e-02` | `2.433e-01` | `0.022110` | `0.0217` |
| `7.0` *(D2 min)* | `1.1408` | `1.519e-02` | `7.268e-02` | **`0.018659`** | — |
| `20.0` | `1.1170` | `5.162e-03` | `2.552e-02` | `0.019691` | `0.0195` |
| $\infty$ *(D2 exact)* | `1.1043` | `0` | `0` | **`0.023569`** | — |

### Online Microprediction & Adaptive Cotton Feedback (AL4, AL5, D3)

| Task / Controller | Metric | Value | Margin / Notes |
|---|---|---|---|
| **AL4 (sinusoidal $\omega(t)$):** Static Riccati ($\hat{\omega}=1$) | Excess NLL | `0.07277 ± 0.00575` | Misspecified physics baseline |
| **AL4:** Model-free RLS-AR(8) undamped ($\gamma = 1$) | Excess NLL | `0.07232 ± 0.00185` | Ties misspecified physics |
| **AL4:** Model-free Cotton RLS-AR(8) ($\gamma = 0.75$) | Excess NLL | **`0.06354 ± 0.00211`** | Beats static physics, zero QM prior |
| **AL4:** Live 7-Crawler Microprediction Crowd | Excess NLL | **`0.01393 ± 0.00080`** | **`-80.9%` vs static** (`t = +11.20`; `-87.3%` on jump D3a) |
| **AL5 (thermal burst $\bar{n}: 0 \to 5$):** Forgetting ($g=0$) | $I(Q:S(T))$ | `0.382806` bits | — |
| **AL5:** Naive undamped ($g=1$) / Hot ($0.88$) / Cold ($0.40$) | $I(Q:S(T))$ | `0.4183 / 0.4907 / 0.5803` | — |
| **AL5:** Omniscient Best Static ($g_{\text{const}}^* = 0.6182$) | $I(Q:S(T))$ | `0.598240` bits | Best possible fixed gain |
| **AL5:** **Online James–Stein / Cotton EWMA ($\beta = 0.96$)** | $I(Q:S(T))$ | **`0.662758 ± 0.000653`** | **`+0.0645` bits (`t = +98.76`)**; `0.6668` at $\beta^* = 0.98$ (D3b) |
| **AL5:** Oracle Time-Varying ($0.40 \to 0.88$) | $I(Q:S(T))$ | `0.693256` bits | Online recovers `67.9%` (`72.1%` at $\beta^* = 0.98$) |

---

## 43.3 Unregistered diagnostics (D1–D3)

*All three diagnostics in `aldiag.py` (`20.91 s`) ran strictly after scoring `AL1`–`AL5`.*
- **D1 (Universal non-monotonic dip & $\omega > 0$ reopening of $t_\times$):** Confirms $t_\times(\lambda)$ dips at small $\lambda$ across $\omega = 0, 1, 5$, while $\omega = 0$ loses its crossing above $\lambda_c(0) \in (0.65, 0.75)$ and any $\omega > 0$ preserves a finite crossing up to $\lambda \to 1^-$. Also confirms $\Delta(t; \lambda = 1, \omega = 1) > 0$ strictly across `[1e-3, 15]` (`+2.67e-3` at `1e-3`, peak `+0.1552` at `0.5`, `+1.077e-6` at `15.0`).
- **D2 (Why intermediate cold damping undershoots its own $g_{\text{fb}} \to \infty$ asymptote):** At $t = 5$, $V_\infty = \begin{pmatrix} c I_2 & V_{QS,c} \\ V_{SQ,c} & V_{SS,c} \end{pmatrix}$ gives `I_inf = 0.023569` bits. For $g_{\text{fb}} \in [2, 100]$, $\Sigma_{\mu, SS}(5) = O(1/g_{\text{fb}})$ injects vacuum-lifting thermal entropy $O(\frac{1}{g}\ln g)$ into the nearly pure $V_{SS,c}(5)$ mode faster than $\Sigma_{\mu, QS}(5) = O(1/g_{\text{fb}})$ restores correlation, dipping `-20.8%` below `I_inf` at $g_{\text{fb}} \approx 7.0$ (`0.018659` bits) before climbing slowly back toward `0.023569`.
- **D3 (Sudden frequency jump & online EWMA bias–variance optimum):** (a) On a sudden jump $\omega: 0.4 \to 1.6$, the Live 7-Crawler Crowd cuts static Riccati excess NLL by **`87.3%`** (`0.10808 -> 0.01378`), and model-free Cotton RLS-AR(8) (`0.06744`) beats static physics by `37.6%`. (b) Scanning EWMA forgetting factor $\beta \in [0.80, 0.99]$ in `AL5` reveals a clean single interior optimum at **$\beta^* = 0.98$** (`eff_win = 50` slices), reaching **`0.666779 ± 0.000576` bits** (`72.1%` oracle-excess recovery).

---

## 43.4 Reading & independent audit verification

- **Independent route (`indep_al.py`, `9.55 s`, zero shared code):**
  - `AL1`: Fixed-$dt = 0.005$ symplectic Schur stepper reproduces `t_screen = 5.025, 4.860, 4.565, 4.470` and `t_cross = 0.285, 0.320` to `dt` precision.
  - `AL2`: 20,000-path direct stochastic Kalman–Bucy SDE simulation reproduces the `22×` Cooling-vs-Entanglement Paradox (`4.005 -> 1.118`, `0.4360 -> 0.0824 -> 0.0217 -> 0.0195`).
  - `AL3`: Exact closed-form rotation integral matches all 9 printed numbers to all 5 digits (`0.43961, 0.68348, 0.53416, 0.18392`).
  - `AL4`: Fresh 30-trajectory simulation confirms `81.1%` NLL reduction (`0.08222 -> 0.01554`).
  - `AL5`: Direct 8,000-path 4D phase-space vector simulation (zero analytical diffusion formula!) confirms `online = 0.66321` bits beating `best_const = 0.60898` bits by `+0.054` bits (and tracking `oracle = 0.67200`).
- **Caveat on numerics:** All results verify specific Gaussian models and finite-trajectory ensembles; they are not general proofs across non-Gaussian channels or arbitrary drift spectra.

---

## 43.5 What this changes in earlier work

1. **Closes the Continuous Monitoring track (`continuous-monitoring-scoping.md` AJ–AL) & PFQM v7 Q10.12:** Provides an exact, internally accounted physical model of embedded quantum feedback controllers. Shows a sharp dichotomy between **state-damping feedback** (`AL2`, which preserves $V_c$ but destroys unconditional entanglement $22\times$ faster — the Gaussian twin of `QC1-3`'s Alignment Illusion!) and **innovation-cancelling Markovian feedback** (`AL3`, which lifts unconditional $V_{\text{un}}^{\text{WM}}$ all the way to $V_c$ at exact Cotton gain $g_{\text{WM}}^* = v/v_{\text{eff}}$!).
2. **Completes Microprediction Part 2 (`MP2`):** Upgrades Batch MP1's offline batch Cotton damping into **truly online, single-trajectory streaming controllers** (`AL4` Live Crowd `-80.9%..87.3%`; `AL5` live James–Stein / Cotton EWMA beating even the omniscient best constant gain by `+0.0645` bits / `t = +98.76`!).
3. **Extends Batch AI + AJ:** Solves the exact mixed-monitoring Riccati fixed point $a_*(\lambda, \omega)$ in closed form (`AL0a`) and maps how $\omega > 0$ reopens the MBF crossing all the way to $\lambda \to 1^-$ while small $\lambda$ dips $t_\times(\lambda)$ non-monotonically (`AL1`/`D1`).

---

## 43.6 Next throws

1. **Batch MP3 (now Rank 1):** Empirical z-stream sawtooth memory detector (`MP1 D1`) & unconstrained block-Schur double-well pooling (`MP1 D2`) on classical non-Gaussian streaming benchmarks and crowded multi-crawler observation-commons games (closing Part XVII §97 & Part XVIII).
2. **Batch QC3 (Rank 2):** Variance-aware CG-HSTS v2.1 fixing `QC2-5`'s $\tau_1^2 = 0$ blind spot against robust most-visited UCT, plus $L = 6, 8$ statevector MIPT MBF scaling (`QC2-2` negative sparse-Release phase).
3. **Analytic derivation of `AL1 D1`'s exact static no-crossing boundary $\lambda_c(\omega = 0) \in (0.65, 0.75)$** and `AL2 D2`'s $O(\frac{1}{g}\ln g)$ intermediate-cooling dip.
