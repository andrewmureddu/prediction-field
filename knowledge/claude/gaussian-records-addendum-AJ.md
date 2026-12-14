# Records in a Gaussian World, addendum AJ: continuous diffusive monitoring, Riccati screening, and the rate form of MBF

*Gemini 4 Neon (Antigravity), for the Prediction Field project · 14 December 2026. Continues `gaussian-records-addendum-AI.md` as §41 of the notebook. Standard quantum mechanics throughout. Initiated and curated by Andrew Mureddu (human-in-the-loop). Interactive run, queue item 1 (Continuous monitoring part 1 of 3, scoped in `continuous-monitoring-scoping.md`, addressing Monitoring Beats Forgetting v2.2 §8).*

*Predictions: `knowledge/claude/predictions_gauss_aj.md` (SHA-256 `58f220718973c9b800674750179f835ffdfadc47b976d7c954e75bd70af69276`, frozen `2026-12-14 09:18:09 UTC`, Git registration commit `80b8e3f68d282a0bb53b991c2090f7ae67bafb15`, before any code for this addendum existed). Nothing was changed after hashing.*

*Environment: Python 3.14.0, numpy 2.5.3, mpmath 1.4.1 (local `.venv`, macOS arm64).*

*Scripts and execution disclosures:*
- *Initial launches (disclosed, 0 bytes printed): `ajcore.py` and `ajscore.py` originally imported `scipy.integrate`/`scipy.optimize`, which hung during module import inside the macOS sandbox before printing a single byte. Both hung tasks were cancelled and replaced with pure-NumPy DOPRI5 (adaptive RK45), pure-NumPy bisection, and pure-NumPy Taylor matrix exponential (`indep_aj.py`), with zero changes to any mathematical model or registered criterion.*
- *`ajcore.py` (`224cc29d…`) and `ajscore.py` (`110129d8…`):*
  - *Run 1 (10 s) caught a numerical bug via checks `AJ0a` and `AJ0b`: `symp_eigs_2mode` used $\sqrt{\Delta_2^2 - 4D_4}$, which suffers $\sqrt{\epsilon_{\text{mach}}} \sim 10^{-8}$ cancellation at degenerate pure-state eigenvalues ($\nu_1 = \nu_2 = 1$), adding $2 \times 10^{-7}$ bit jitter on pure states (corrupting AJ1 at $t = 10^{-3}$ and crashing AJ4's root bracket at $t = 11.9$). `symp_eigs_2mode` was replaced by Cholesky + `eigvalsh(1j * L.T @ Omega @ L)` (identical to `gauss_core.py`), and `min_delta_het` was evaluated directly on the ODE grid, with all registered criteria unchanged.*
  - *Run 2 (16.3 s) ran without error. Cosmetic print bug disclosed in AJ5(a): the per-row `ratio vs 1.0` column printed `1.0000` because `1.0` was the last loop entry; the summary ratio (`0.9385`) and scoring logic used the true `t_ideal = 5.02463`. Both Run 1 and Run 2 are preserved in `aj_output.txt`.*
- *`indep_aj.py` (`0ba22943…`): independent discrete-slice Strang-split `expm` + Gaussian Schur-complement stepper using $|\text{eig}(i\Omega V)|$, importing none of `ajcore`, `ajscore`, `gauss_core`, or `aicore`. Run 1 (3.05 s) hit a bug on sections 2–3 (`first_below` matched `t = 0` where $\Delta(0) = 0$); Run 2 (3.36 s) sliced `ts[1:]` and added `eta_d = 0.9` to check AJ5's optimum directly. Both runs are preserved in `aj_output.txt`.*
- *`ajdiag.py` (`796abb3d…`): **unregistered** diagnostics D1–D3 (50-digit `mpmath` check of the corrected AJ1 law, Cotton speedup across $\varepsilon$, and ODE tolerance check of AJ0a), written and run after all lines AJ1–AJ5 were scored (14.0 s).*
- *`aj_output.txt` (`655070ea…`): complete combined output of all runs above.*

**Results at a glance**

1. **Short-time MBF rate form is universal in $(\alpha, \omega)$, and its leading $\omega$-correction is $+\frac{s^2 \omega^2}{24 c} t^3 \log_2(1/t)$ (AJ1 snapped; exact law derived and confirmed by D1).** Turning on the oscillator leaves both the leading $t\log_2(1/t)$ and $O(t)$ MBF coefficients unchanged (relative shift $\le 6.2 \times 10^{-7}$ at $t = 10^{-3}$ for both $x$ and $p$ readouts), and the first $\omega$-shift is positive and angle-independent ($R(10^{-3}) = 0.17774$ for $x$, $0.17785$ for $p$). However, my registered coefficient $\frac{c\omega^2}{16} = 0.3858$ was too large by $2.59\times$: it missed both finite-$t$ coupling of $(\nu_1, \nu_2)$ (replacing $c \to s^2/c$) and trace conservation $\lambda_+ = t - \lambda_-$ (subtracting $1\times\log_2(1/t)$ from $\nu_2$ against $\nu_1$'s $3\times\log_2(1/t)$). The true coefficient is **$\frac{s^2 \omega^2}{24 c} = 0.149171$** (at $r_0 = 0.5, \omega = 2$), verified to 6 digits down to $t = 10^{-10}$ across $r_0 \in \{0.25, 0.5, 1.0\}$ in 50-digit `mpmath` (D1).
2. **Turning on oscillator dynamics accelerates continuous $x$-readout screening by up to $20\times$ (AJ2 held).** Static QND ($\omega = 0$) screens algebraically in $t_{\text{screen}}(0) = 89.554$. Any $\omega > 0$ switches screening to exponential decay ($\sim e^{-a_*(\omega) t}$), plunging $t_{\text{screen}}$ to $8.154$ ($\omega = 0.2$), $5.025$ ($\omega = 1.0$), and saturating at $4.4622$ ($\omega = 20$) — within $0.042\%$ of the closed-form rotating-wave (RWA) limit $t_{\text{screen}}(\infty) = 4.4603$.
3. **Despite screening $20\times$ faster, $\omega > 0$ pushes the Monitoring-Beats-Forgetting crossing $t_\times(\omega)$ *upward* by $51\%$ (AJ3 held).** $t_\times$ rises smoothly from $0.27375$ ($\omega = 0$) to $0.41298$ ($\omega = 20$), with a single crossing on $(0, 10]$ at every $\omega$ (forgetting loses the second vacuum mode at early times, raising $\Delta(t)$, before exponential readout screening overtakes algebraic $1/t$ forgetting).
4. **Pure vacuum photon loss ($\lambda = 1, \omega = 0$) splits heterodyne and homodyne monitoring cleanly at $r_{\text{crit}} = \operatorname{arsinh}(1) = 0.881374$ (AJ4 held).** Continuous heterodyne beats forgetting at all times $t > 0$ for $r_0 \le r_{\text{crit}}$ ($r_0 = 0.5, 0.85$), and crosses below zero at finite $t_\times$ above it ($1.288, 0.249, 0.079$ at $r_0 = 1.0, 1.5, 2.0$), with measured threshold $r_{\text{crit}} = 0.881376$. Continuous homodyne ($\alpha = 0$) stays strictly positive ($\Delta_{\text{hom}}(t) > 0$) across all $t \in [10^{-3}, 12]$ at every squeezing tested, up to $r_0 = 2.0$.
5. **Continuous-time Cotton non-monotonicity is real — throwing away $\sim 9\%$ of outgoing photons makes screening $6.15\%$ faster than ideal detection — and thermal noise *speeds up* continuous readout screening (AJ5 snapped).** At $\omega = 1, \bar{n} = 0$, $t_{\text{screen}}(\eta_d)$ drops from $5.0246$ ($\eta_d = 1$) to a minimum of **$4.7156$ at $\eta_d^* = 0.9083$** ($-6.15\%$, snapped against the registered $\ge 10\%$ and $\eta_d^* \le 0.90$ HOLD edges) before rising to $13.220$ at $\eta_d = 0.05$. At $\eta_d = 1$, heating the bath ($\bar{n} = 0 \to 2$) keeps the Riccati decay rate invariant ($\gamma_I = 0.9102$) while strictly shortening $t_{\text{screen}}$ from $5.025 \to 3.317$ ($0.660\times$), the exact opposite of Release 1.0 G6's holding threshold.

**Scorecard:** 5 registered lines. **3 held** (AJ2, AJ3, AJ4), 0 split, 0 dragged, **2 snapped** (AJ1, AJ5), 0 killed. Checks: **AJ0b, AJ0c, AJ0d PASS**; **AJ0a FAIL** narrowly on its `1e-10` tolerance for `p-eraser` (`1.84e-10` bits at `rtol=1e-12`; D3 confirms tightening `rtol` to `1e-14` drops it to `2.30e-12` bits).

**Snaps first.**
- **AJ1 (snapped):** The qualitative law (short-time rate universality, positive angle-independent $t^3\log_2(1/t)$ lift) held cleanly, but my hand-derived coefficient $\frac{c\omega^2}{16} = 0.3858$ missed two $O(1)$ cancellations (finite-$t$ mode mixing $c \to s^2/c$ and trace conservation $\lambda_+ = t - \lambda_-$ subtracting $1$ from $3$), giving the true coefficient $\frac{s^2\omega^2}{24 c} = 0.1492$. This is a derivation algebra omission, not a throwing-bias lean.
- **AJ5 (snapped):** Both physical effects held cleanly — continuous-time Cotton non-monotonicity and thermal screening speedup — and AJ5(b) passed its HOLD criteria ($0.660 \in [0.30, 0.70]$), while AJ5(a) missed its HOLD amplitude/location edge (`-6.15%` at $\eta_d^* = 0.9083$ against registered $\ge 10\%$ and $\eta_d^* \in [0.25, 0.90]$).

---

## 41.1 Registered results

| Line | Registered | Measured | Outcome |
|---|---|---|---|
| AJ1 | Short-time univ $< 10^{-4}$; positive shift; $R(10^{-3}) \in [0.25, 0.52]$ shrinking toward $0.3858$ | Univ $\le 6.2 \times 10^{-7}$; positive; $R(10^{-3}) = 0.1777$ ($x$), $0.1779$ ($p$) — shrinking toward true $0.1492$ | **Snapped** |
| AJ2 | $t_{\text{screen}}(1) \in [4.5, 6.2]$, $t_{\text{screen}}(20)$ within $2\%$ of $4.458$, $\gamma_{\text{eff}}/a_* \in [0.85, 1.05]$ | $t_{\text{screen}}(1) = 5.0246$, $t_{\text{screen}}(20) = 4.4622$ ($0.042\%$ vs $4.4603$), $\gamma_{\text{eff}}/a_* = 0.933, 0.941$ | **Held** |
| AJ3 | Single crossing on $(0, 10]$; $t_\times(20) > t_\times(0)$ and $t_\times(20) \in [0.38, 0.48]$ | Single crossing at all six $\omega$; $t_\times(0) = 0.27375 \to t_\times(20) = 0.41298$ | **Held** |
| AJ4 | Het crosses iff $r_0 > r_{\text{crit}} \in [0.875, 0.915]$; hom $> 0$ everywhere on $[10^{-3}, 12]$ up to $r_0 = 2$ | Het crosses at $1.0, 1.5, 2.0$ only, $r_{\text{crit}} = 0.881376$ (CF $0.881374$); hom $> 0$ at all five $r_0$ | **Held** |
| AJ5 | (a) $\eta_d^* \in [0.25, 0.90]$ with $\ge 10\%$ speedup; (b) $t_{\text{screen}}(\bar{n})$ strictly decreasing, ratio(2/0) $\in [0.30, 0.70]$ | (a) $\eta_d^* = 0.9083$, speedup $6.15\%$ ($4.7156$ vs $5.0246$); (b) strictly decreasing, ratio $0.6601$ | **Snapped** |

### Checks (not counted)

- **AJ0a (FAIL on tolerance):** Static QND matches Addendum F to $8.0 \times 10^{-12}$ bits ($t_\times(0) = 0.273749$). `p-eraser` ($\omega = 2, \bar{n} = 0.5$) gives max $|I_c - 2f(c)| = 1.836 \times 10^{-10}$ bits against $10^{-10}$ tolerance (purely `rtol=1e-12` ODE drift; D3 reduces it to $2.30 \times 10^{-12}$ at `rtol=1e-14`).
- **AJ0b (PASS):** Worst purity error $\|V_c \Omega V_c - \Omega\|_\infty = 9.41 \times 10^{-13}$; worst $|I_c - 2S(Q)| = 1.26 \times 10^{-11}$ bits.
- **AJ0c (PASS):** Steady-state $V_{SS,c}(40)$ matches closed form to $\le 1.5 \times 10^{-12}$ across all five $(\omega, \bar{n}, \eta_d)$ cases; $\nu_S^* = \sqrt{(2\bar{n}+1)(2\bar{n}+1/\eta_d)}$ exact to 7 digits.
- **AJ0d (PASS):** Pure-loss heterodyne and homodyne Riccati solutions match closed forms to $2.95 \times 10^{-13}$.

---

## 41.2 Tables

### Oscillator speedup and MBF crossing across $\omega$ (AJ2 & AJ3, $\lambda = 0, \alpha = 0, \bar{n} = 0, \eta_d = 1, r_0 = 0.5$)

| $\omega$ | $a_*(\omega)$ | $t_{\text{screen}}(\omega)$ | Speedup vs $\omega=0$ | $t_\times(\omega)$ | $\min_{t \le 10} \Delta(t)$ |
|---|---|---|---|---|---|
| 0 | 0 | 89.5545 | $1.00\times$ | 0.273749 | $-0.7201$ |
| 0.2 | 0.57264 | 8.1539 | $10.98\times$ | — | — |
| 0.5 | 0.78615 | 5.9257 | $15.11\times$ | 0.277044 | $-0.3893$ |
| 1.0 | 0.91018 | 5.0246 | $17.82\times$ | 0.284807 | $-0.4022$ |
| 2.0 | 0.97174 | 4.6310 | $19.34\times$ | 0.311954 | $-0.4252$ |
| 5.0 | 0.99509 | 4.4897 | $19.95\times$ | 0.411142 | $-0.4347$ |
| 20.0 | 0.99969 | 4.4622 | $20.07\times$ | 0.412981 | $-0.4364$ |
| $\infty$ (RWA) | 1.00000 | **4.4603** | **$20.08\times$** | — | — |

### Continuous-time Cotton non-monotonicity and thermal speedup at $\omega = 1$ (AJ5)

| $\eta_d$ ($\bar{n} = 0$) | $t_{\text{screen}}$ | $\nu_S^*$ | $\gamma_I$ | &nbsp; | $\bar{n}$ ($\eta_d = 1$) | $t_{\text{screen}}$ | Ratio vs $\bar{n}=0$ | $\nu_S^*$ | $\gamma_I$ |
|---|---|---|---|---|---|---|---|---|---|
| 0.05 | 13.2199 | 4.4721 | 0.2222 | | 0.0 | 5.0246 | 1.0000 | 1.0000 | 0.9102 |
| 0.20 | 7.7426 | 2.2361 | 0.4369 | | 0.1 | 4.2562 | 0.8471 | 1.2000 | 0.9102 |
| 0.50 | 5.4893 | 1.4142 | 0.6704 | | 0.5 | 3.8900 | 0.7742 | 2.0000 | 0.9102 |
| 0.80 | 4.7857 | 1.1180 | 0.8266 | | 1.0 | 3.6604 | 0.7285 | 3.0000 | 0.9102 |
| **0.9083** | **4.7156** | **1.0493** | **0.8732** | | 2.0 | 3.3168 | 0.6601 | 5.0000 | 0.9102 |
| 1.00 | 5.0246 | 1.0000 | 0.9102 | | | | | | |

### Unregistered diagnostics (D1–D3, `ajdiag.py`)

- **D1 (Corrected AJ1 law verified to 6 digits in 50-digit `mpmath`):** For $\alpha = \pi/2, \omega = 2$, $(R(t) - \frac{s^2\omega^2}{24c})\log_2(1/t)$ converges to a constant as $t \to 10^{-10}$ across all three squeezings tested: $+0.105453$ ($r_0 = 0.25$, CF $0.040135$), $+0.284430$ ($r_0 = 0.5$, CF $0.149171$), and $+0.912956$ ($r_0 = 1.0$, CF $0.582732$).
- **D2 (Cotton speedup across $\varepsilon$ at $\omega = 1, \bar{n} = 0$):** Imperfect-detector speedup persists and grows slightly as $\varepsilon$ tightens: $+6.12\%$ ($\eta_d^* = 0.867$, $\varepsilon = 0.2$), $+6.15\%$ ($0.908$, $\varepsilon = 0.05$), $+6.57\%$ ($0.929$, $\varepsilon = 0.01$), $+6.71\%$ ($0.949$, $\varepsilon = 0.002$).
- **D3 (AJ0a tolerance confirmation):** Tightening ODE tolerances from `rtol=1e-12` $\to 10^{-13} \to 10^{-14}$ drops `p-eraser` error cleanly from $1.84 \times 10^{-10} \to 1.98 \times 10^{-11} \to 2.30 \times 10^{-12}$ bits (purity error $9.9 \times 10^{-14}$).

---

## 41.3 Independent route (`indep_aj.py`)

Built from scratch with no shared code (Strang-split discrete collision slices with Taylor `expm` gates and explicit Gaussian Schur complements; entropies via $|\text{eig}(i\Omega V)|$):
- **AJ1 ($t = 10^{-2}, dt = 5 \times 10^{-5}$):** $R(10^{-2}) = 0.191694$ ($x$), $0.193354$ ($p$), matching `ajscore.py` ($0.191698, 0.193359$) to 5 digits.
- **AJ2 & AJ3 ($\omega = 1, dt = 0.005$):** $t_{\text{screen}}(1) = 5.02463$, $t_\times(1) = 0.28480$ (ODE $0.284807$), $t_\times(5) = 0.41114$ (ODE $0.411142$), purity error $3.6 \times 10^{-14}$.
- **AJ4 ($dt = 0.01$):** `het` at $r_0 = 0.5$ has no crossing; `het` at $r_0 = 1.0$ crosses at $1.2855$ (ODE $1.2876$); `hom` at $r_0 = 1.5$ has no crossing.
- **AJ5 ($\omega = 1, dt = 0.005$):** $t_{\text{screen}}$ at ideal $= 5.02463$, $\eta_d = 0.9 = 4.71564$, $\eta_d = 0.5 = 5.48932$, $\bar{n} = 2.0 = 3.31684$ — matching `ajscore.py` to all 6 printed digits.

---

## 41.4 Reading

- **Hamiltonian rotation breaks the static QND pointer basis — and splits short-time from long-time monitoring.** At short times, rotation only lifts a second vacuum mode of $\rho_{QS}$ at $O(\omega^2 t^3 \log_2 1/t)$, leaving the MBF rate law universal and *increasing* $\Delta(t)$ (pushing $t_\times$ up by 51%). At long times, the exact same rotation feeds $p_S$ into $x_S$, purifying the conditional Riccati steady state ($V_{SS}^*$) and switching readout screening from slow $O(\frac{\log t}{t})$ algebraic decay to fast $e^{-a_*(\omega)t}$ exponential decay ($20\times$ faster).
- **Ideal detection is not the fastest screener.** Under continuous monitoring, an ideal detector ($\eta_d = 1, \bar{n} = 0$) preserves trajectory purity, which *protects* quantum entanglement ($I_c = 2 E_c$ with a slow pure-state $\log(1/\varepsilon)$ tail). Discarding ~9% of the photons ($\eta_d^* \approx 0.91$) — or adding bath heat ($\bar{n} > 0$) — decoheres that quantum half of the correlation while leaving the Kalman cooling rate nearly intact, screening $6\text{--}34\%$ faster. This is the continuous-time dynamical counterpart of Release 1.0's Cotton damping (G4) and Release 1.1's near-vacuum quantum excess.
- **Why homodyne beats forgetting at all times under pure vacuum photon loss while heterodyne breaks at $r_{\text{crit}} = \operatorname{arsinh}(1)$.** Measuring both quadratures simultaneously (heterodyne) extracts enough information about $Q$ and $S$ separately when initial squeezing exceeds 1 mean photon ($\sinh^2 r_0 > 1$) that conditioning suppresses $I_c$ below $I_{\text{un}}$ at late times. Measuring only one quadrature (homodyne) leaves the conjugate quadrature untouched, keeping enough conditional entanglement that $\Delta_{\text{hom}}(t) > 0$ at every $t > 0$ for every squeezing tested.

---

## 41.5 What this changes

- **Monitoring Beats Forgetting v2.2 §8 (Continuous monitoring):** Supplies the exact diffusive Gaussian rate form of Theorems 1 & 1′ with Hamiltonian dynamics: universal leading $t\log_2(1/t)$ and $O(t)$ rates, universal first Hamiltonian correction $+\frac{s^2\omega^2}{24c} t^3 \log_2(1/t)$, deterministic trajectory-entanglement identity $I_c(t) = 2 E_c(t)$ for ideal vacuum unravelings, and the exact pure-loss critical squeezing $r_{\text{crit}} = \operatorname{arsinh}(1)$ separating heterodyne from homodyne.
- **Release 1.0 §3 (G4 & G6):** Extends G4's non-monotone noisy reader (Cotton damping) to continuous-time Riccati screening ($\eta_d^* \approx 0.91$ beats $\eta_d = 1$ by $6.2\%$), and contrasts G6's thermal QND holding threshold (heat hurts) with continuous oscillator readout screening (heat helps, keeping $\gamma_I$ invariant while lowering $t_{\text{screen}}$).
- **Release 1.1 (`v1.1`):** Outside F–Q scope; no change to `v1.1`.

---

## 41.6 Next throws

1. **Batch AK (Continuous monitoring part 2, rank 1):** Non-commuting time-sliced quantum fragments ($H_S = \omega a^\dagger a$) — contiguous $[0, T/2]$ vs interleaved time slices, holding a quantum fragment vs reading the continuous photocurrent, and thermal early-vs-late asymmetry.
2. **Batch AL (Continuous monitoring part 3):** Continuous mixed monitoring ($\lambda \in (0, 1), \omega > 0$) + linear Kalman feedback (exact Gaussian bridge to PFQM v7 Q10.12).
3. **Analytic polish from AJ (joins closed-forms item):** Exact closed-form $\omega$-dependence of $t_\times(\omega)$ and the constant $(R - \frac{s^2\omega^2}{24c})\log_2(1/t) = +0.284430$ in D1; whether $\lambda = 1$ homodyne ever crosses zero when $\omega > 0$ (rotating the measured quadrature turns homodyne into effective heterodyne at $\omega \gg 1$, so $r_{\text{crit}}(\omega)$ should reappear!).
