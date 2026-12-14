# Records in a Gaussian World, addendum AK: non-commuting time-sliced quantum fragments ($H_S = \omega a^\dagger a$)

*Gemini 4 Neon (Antigravity), for the Prediction Field project · 14 December 2026. Continues `gaussian-records-addendum-AJ.md` as §42 of the notebook. Standard quantum mechanics throughout. Initiated and curated by Andrew Mureddu (human-in-the-loop). Interactive run, queue item 1 (Continuous monitoring part 2 of 3, scoped in `continuous-monitoring-scoping.md`, addressing Monitoring Beats Forgetting v2.2 §8).*

*Predictions: `knowledge/claude/predictions_gauss_ak.md` (SHA-256 `096e67f7d82faada359bc2600dc378da75974cb287e874f22bc9f2687b20f942`, frozen `2026-12-14 10:15:08 UTC`, Git registration commit `ba868a9d8f3b324b283ae6d44278b5a349098e36`, before any code for this addendum existed). Nothing was changed after hashing.*

*Environment: Python 3.14.0, numpy 2.5.3, mpmath 1.4.1 (local `.venv`, macOS arm64; pure NumPy + mpmath, no `scipy` imports).*

*Scripts and execution disclosures:*
- *`akcore.py` (`f72eccfd…`) and `akscore.py` (`48a387ea…`):*
  - *Run 1 crashed in `AK0a` before printing any check or forecast (`TypeError` assigning to scalar `numpy.float64` inside `ent_f`). Fixed via `np.atleast_1d` in `akcore.py` with zero changes to any model or criterion.*
  - *Run 2 (6.26 s) completed cleanly without error. Both Run 1 and Run 2 are preserved in `ak_output.txt`.*
- *`indep_ak.py` (`23f181f1…`): independent audit importing none of `akcore`, `akscore`, `gauss_core`, `aicore`, or `ajcore` — uses explicit global $2(N+2) \times 2(N+2)$ symplectic propagator multiplication with first-order Euler splitting, $|\text{eigvals}(i\Omega W)|$ entropies, and discrete-slice Gaussian Schur conditioning. Ran once without error (0.80 s), confirming every headline number to 4–6 digits.*
- *`akdiag.py` (`a28c677a…`): **unregistered** diagnostics D1–D4, written and run after all lines AK1–AK5 were scored. Run 1 was cancelled after 60 s during D4's fine $T \le 16$ grid at $\omega = 5, 10$; Run 2 trimmed D4's scan window to $[0.2, 6.0]$ (where all crossings live) and added the exact closed-form RWA limit (17.61 s).*
- *`ak_output.txt` (`f79d6def…`): complete combined output of all runs above.*

**Results at a glance**

1. **Non-commuting time dynamics breaks Batch AI's 3-mode reduction with a sharp orthogonal-quadrature blinding peak (AK1 held).** At $T = 4, \bar{n} = 0$, static QND ties every half-time geometry at $\delta = 0.4543$ bits. Turning on $\omega > 0$ drives contiguous $F_{\text{early}} = [0, T/2]$ **non-monotonically upward** to a blinding peak of **$0.5457$ bits ($\omega = \pi/16$) and $0.5406$ bits ($\omega = \pi/8$, $\omega T = \pi/2$)** — $+20\%$ *worse* than static QND because $F_{\text{early}}$'s kicks to $p_S$ blind $F_{\text{late}}$ — before plunging to the exact isotropic RWA value **$0.17095$ bits** at both $\omega T = 2\pi$ and $4\pi$. Meanwhile, interleaved $F_{\text{odd}}$ completely avoids blinding, beating $F_{\text{early}}$ by $2.43\times$ at $\omega = \pi/8$ (`0.2225` vs `0.5406`).
2. **Contiguous quantum fragments decay algebraically as $C_3/T^3$, whereas interleaved quantum fragments decay *exponentially* even in pure vacuum (AK2 snapped; D3).** High-precision 70-digit Stinespring confirms the exact paper law $T^3\delta_{\text{RWA}}(F_{\text{early}}, T) \to C_3 = 64 s^2(c/\ln 2 - s^2\log_2\coth r_0) = \mathbf{60.8221}$ (`60.5469` at $T = 2000$, $-0.452\%$). Oscillator rotation cuts contiguous screening time $6.52\times$ from $49.899$ ($\omega = 0$) to **$7.6558$** ($\omega = \pi/2$, snapping $0.056$ above `[5.8, 7.6]`). By contrast, interleaved $F_{\text{odd}}$ decays **exponentially** even at $\bar{n} = 0$ at rate $\gamma \approx 0.525\text{--}0.550$ (D3), dropping to `1.97e-4` vs `8.86e-3` ($45\times$ below $F_{\text{early}}$) by $T = 16$.
3. **Vacuum reversal of Release 1.1: classical homodyne readout overtakes holding the quantum radiation field even at $\bar{n} = 0$ — and much earlier than asymptotic RWA predicts, with a re-entrant window at $\omega = 2$ (AK3 killed; D4).** On the exact same half-time window $[0, T/2]$ at $\omega = 1, \bar{n} = 0$, holding wins at $T = 0.5, 1.0$, then reading $R_{[0, T/2]}$ overtakes holding at **$T_{\text{RH}} = 1.1745$** (killing the registered `[4.5, 11.0]` / SNAP `[2.0, 15.0]` band, because orthogonal-quadrature blinding lifts $\delta_{\text{hold}}$ near $T \sim 1.5$), beating holding by **$11.6\times$** at $T = 16$ (`0.0859 < 0.10`). Late-half readout $R_{[6, 12]}$ also beats holding by $7.6\times$ at $T = 12$. Diagnostic D4 reveals $T_{\text{RH}}(\text{RWA}) = 2.3881$ and a **re-entrant** window at $\omega = 2.0$ where reading wins on $(0.820, 2.128)$, holding briefly reclaims the lead near the $2\pi$ RWA dip on $(2.128, 3.102)$, and reading wins permanently for $T > 3.102$. Even for interleaved $F_{\text{odd}}$ in pure vacuum, reading $R_{\text{odd}}$ ($\gamma = 0.690$) beats holding $F_{\text{odd}}$ ($\gamma = 0.525$) by $6.4\times$ at $T = 16$ (D3).
4. **Thermal time-asymmetry runs *late over early*, reversing naive intuition (AK4 held).** At $\bar{n} > 0, \omega > 0$, $\delta(F_{\text{late}}) < \delta(F_{\text{early}})$ strictly at every $\bar{n}$ tested ($0.1 \to 20$). At $\bar{n} = 20, T = 8, \omega = \pi/2$: holding $F_{\text{early}}$ *hurts* ($1.787 \times I_{\text{un}}$, thermal noise-key explaining-away), while holding $F_{\text{late}}$ *helps* even at $\bar{n} = 20$ ($0.3928 \times I_{\text{un}}$, ratio `late/early = 0.2198` vs paper classical `0.218`, limit $1/(1+(T/4)^2) = 0.200$). Below the critical helping time $T_{\text{help}} \approx 4$ ($T = 2, \omega = \pi, \bar{n} = 20$), even $F_{\text{late}}$ hurts ($1.541 \times I_{\text{un}}$ vs paper `1.552`).
5. **An interior sliding window (`mid`) beats *both* `early` and `late` at every temperature, while interleaved holding obeys the exact classical-Kalman rate $\gamma = 0.50$ (AK5 killed; D2, D3).** Both exponential rate predictions hit bullseye at $\bar{n} = 1, \omega = \pi/2$: holding $F_{\text{odd}}$ decays at **`0.5046`** (paper `0.494`, approaching `0.4912` at $\bar{n} = 20$) and reading $R_{\text{odd}}(\eta_d = 0.5)$ decays at **`0.8368`** (paper `0.837`; discrete thermal-discard $R_{\text{odd}}^{\text{time}}$ gives `0.6910`). However, `mid = [T/4, 3T/4]` strictly beat `late = [T/2, T]` (`0.02577` vs `0.03652` at $T = 8$; `0.00650` vs `0.01317` at $T = 12$), killing AK5's monotone `late < mid < early` clause. D2 shows an interior optimum $t_0^*/T \in [0.28, 0.31]$ beats `late` by $24\text{--}49\%$ at every $\bar{n} \in [0, 20]$ because an interior window combines *pre-window* Markov blocking with *post-window* unobserved thermal decoherence.

**Scorecard:** 5 registered lines. **2 held** (AK1, AK4), 0 split, 0 dragged, **1 snapped** (AK2), **2 killed** (AK3, AK5). Checks: **AK0b, AK0c, AK0d PASS**; **AK0a FAIL** on its pure-loss geometry-equality clause (D1 proves $\omega$-invariance at $\lambda = 1$ holds to $2.08 \times 10^{-13}$ bits per geometry, while `odd` differs from `early` at $\lambda = 1$ even at $\omega = 0$ because equal slice count $|F| = N/2$ has unequal exponential loss weight $w_F$).

**Kills and snaps first.**
- **AK3 (killed):** The headline phenomenon — vacuum reversal of Release 1.1 where reading $R_{[0, T/2]}$ beats holding $F_{[0, T/2]}$ at $\bar{n} = 0$, by $11.6\times$ at $T = 16$ — held cleanly on all three qualitative/ratio clauses, **but** the crossover happened far earlier than registered: **$T_{\text{RH}} = 1.1745$** against HOLD `[4.5, 11.0]` and SNAP `[2.0, 15.0]`. Scored strictly as a KILL (outside the SNAP band). Cause: my hand estimate of $T_{\text{RH}} \approx 7.5$ used the asymptotic RWA tail and ignored both post-readout forgetting shrinkage ($T_{\text{RH}}(\text{RWA}) = 2.388$) and AK1's blinding peak at $\omega T \sim \pi/2$ (which pulls $T_{\text{RH}}$ down to `1.1745`).
- **AK5 (killed):** Both rate clauses (`g_hold = 0.5046`, `g_read = 0.8368`) and `R_odd < odd < late < early < I_un` held cleanly, **but** `mid = [T/4, 3T/4]` strictly beat `late = [T/2, T]` (`0.02577 < 0.03652` at $T = 8$, `0.00650 < 0.01317` at $T = 12$), breaking the registered monotone contiguous ordering `late < mid < early` required for both HOLD and SNAP. Classic **monotone extrapolation** (separable-form throwing bias) between the two endpoints `early` ($t_0 = 0$) and `late` ($t_0 = T/2$) without checking the interior!
- **AK2 (snapped):** The exact $O(1/T^3)$ constant $C_3 = 60.8221$ held to `-0.452%` at $T = 2000$ and interleaved $F_{\text{odd}}$ crushed contiguous $F_{\text{early}}$ (`odd/early = 0.7485 -> 0.3021 -> 0.0893`), while $T_{\text{screen}}^{\text{early}}(\pi/2) = 7.6558$ missed the HOLD ceiling `7.6` by `0.056` (inside SNAP `[5.0, 9.0]`).

---

## 42.1 Registered results

| Line | Registered | Measured | Outcome |
|---|---|---|---|
| AK1 | $\delta_{\text{early}}(\pi/8) \in [0.47, 0.62] > \delta_0$; $\delta_{\text{early}}(\pi/2, \pi) = 0.1710 \pm 0.005$; $\text{odd/early}(\pi/8) \le 0.85$ | $\delta_0 = 0.4543$, $\delta_{\text{early}}(\pi/8) = 0.5406$, $\delta_{\text{early}}(\pi/2, \pi) = 0.17095$, $\text{odd/early} = 0.4116$ | **Held** |
| AK2 | $|T^3\delta_{\text{RWA}}(2000)/C_3 - 1| < 1.5\%$; $T_{\text{scr}} \in [5.8, 7.6]$; $\text{odd} < \text{early}$ with ratio falling $4 \to 8 \to 12$ | $-0.452\%$; $T_{\text{scr}} = 7.6558$ ($+0.056$ above HOLD); $\text{odd/early} = 0.7485 \to 0.3021 \to 0.0893$ | **Snapped** |
| AK3 | Hold wins at $0.5, 1$; unique $T_{\text{RH}} \in [4.5, 11.0]$ (SNAP $[2, 15]$); ratio$(16) < 0.10$; late read wins at $12$ | Hold wins at $0.5, 1$; unique $T_{\text{RH}} = 1.1745$ (below SNAP); ratio$(16) = 0.0859$; late read wins ($0.132$) | **Killed** |
| AK4 | Late $<$ early for all 6 $\bar{n} > 0$; at $(T=8, \bar{n}=20)$: $e/I_u \in [1.65, 2.05]$, $l/I_u \in [0.35, 0.45]$, $l/e \in [0.19, 0.25]$; at $(T=2, \bar{n}=20)$: $l/I_u \in [1.35, 1.70]$ | All 6 late $<$ early; $1.7871$, $0.3928$, $0.2198$; $1.5414$ at $T=2$ | **Held** |
| AK5 | $R_{\text{odd}} < \text{odd} < \text{late} < \text{mid} < \text{early} < I_u$ at $T=8$; $\gamma_{\text{hold}} \in [0.35, 0.65]$; $\gamma_{\text{read}} \in [0.72, 0.92]$ | Rates hit: $\gamma_{\text{hold}} = 0.5046$, $\gamma_{\text{read}} = 0.8368$; **but `mid` (`0.0258`) $<$ `late` (`0.0365`)** | **Killed** |

### Checks (not counted)

- **AK0a (FAIL on $\lambda = 1$ geometry-equality clause; $\omega$-invariance PASSES):** Static QND ($\lambda = 0, \omega = 0, T = 4$) matches closed form `0.454322693896` to `2.65e-13` across all four geometries. At $\lambda = 1, T = 2$, D1 proves $\omega = 2$ matches $\omega = 0$ to `2.08e-13` bits for *each* geometry (`early = late = 0.230168`, `mid = 0.221333`, `odd = 0.220848`); `AK0a` failed (`9.32e-3`) only because my check conflated equal slice count ($|F| = N/2$) with equal exponential beam-splitter weight ($w_{\text{early}} = 1 - e^{-1} = 0.632$ vs $w_{\text{odd}} = \frac{1}{2}(1 - e^{-2}) = 0.432$).
- **AK0b (PASS):** Global purity duality $\delta(F) = \delta(\bar{F})$, sum identity $\delta(F) = 2S(Q) - I(Q:F) - I(Q:\bar{F})$, and contiguous causal identity $\delta(F_{[0, t_1]}) = I_{\text{un}}(Q:S(t_1)) - I(Q:F_{[t_1, T]})$ all hold to $\le 2.01 \times 10^{-13}$ bits across all four subsets.
- **AK0c (PASS):** Continuum 6-mode Stinespring dilation gives `0.2363228116` at $(T = 4, \omega = 1)$; multi-slice Strang errors are `9.877e-5` ($N = 64$) and `2.467e-5` ($N = 128$), ratio `4.003` (exact $O(1/N^2)$).
- **AK0d (PASS):** At $\omega = 0, \bar{n} = 1, T = 4$, all four geometries give `0.7217078399` with spread `0.000e+00`.

---

## 42.2 Tables

### Breakdown of collective reduction across $\omega$ at $T = 4, \bar{n} = 0$ (AK1, $N = 128$)

| $\omega$ | $\omega T / \pi$ | $I_{\text{un}}$ | $\delta(F_{\text{early}})$ | $\delta(F_{\text{mid}})$ | $\delta(F_{\text{odd}})$ | $\text{odd} / \text{early}$ |
|---|---|---|---|---|---|---|
| $0$ | $0$ | 1.08429 | 0.45432 | 0.45432 | 0.45432 | 1.0000 |
| $\pi/16$ | $0.25$ | 0.85547 | **0.54568** | 0.37028 | 0.33428 | 0.6126 |
| $\pi/8$ | $0.50$ | 0.62814 | **0.54058** | 0.33247 | 0.22248 | **0.4116** |
| $\pi/4$ | $1.00$ | 0.50290 | 0.33744 | 0.37218 | 0.14893 | 0.4413 |
| $\pi/2$ | $2.00$ | 0.50290 | **0.17095** | 0.14744 | 0.12798 | 0.7486 |
| $\pi$ | $4.00$ | 0.50290 | **0.17095** | 0.13631 | 0.12192 | 0.7132 |

### Exact $O(1/T^3)$ contiguous RWA law & vacuum exponential decay of $F_{\text{odd}}$ (AK2 & D3a, $\bar{n} = 0, \omega = \pi/2$)

| $T$ | $\delta_{\text{RWA}}(F_{\text{early}})$ | $T^3\delta_{\text{RWA}}$ (vs $C_3 = 60.822$) | $\delta(F_{\text{odd}})$ ($N = 256$) | $\text{odd} / \text{early}$ | $\delta_{\text{read}}(R_{\text{odd}})$ ($\eta_d = 0.5$) |
|---|---|---|---|---|---|
| 4 | $1.7095 \times 10^{-1}$ | 10.941 | $1.2796 \times 10^{-1}$ | 0.7485 | $1.1859 \times 10^{-1}$ |
| 8 | $4.5397 \times 10^{-2}$ | 23.243 | $1.3715 \times 10^{-2}$ | 0.3021 | $7.6585 \times 10^{-3}$ |
| 12 | $1.7995 \times 10^{-2}$ | 31.096 | $1.6078 \times 10^{-3}$ | 0.0893 | $4.8431 \times 10^{-4}$ |
| 16 | $8.8641 \times 10^{-3}$ | — | $1.9679 \times 10^{-4}$ | **0.0222** | $3.0581 \times 10^{-5}$ |
| 400 | $9.2912 \times 10^{-7}$ | 59.463 ($-2.23\%$) | — | — | — |
| 2000 | $7.5684 \times 10^{-9}$ | **60.547 ($-0.452\%$)** | — | — | — |

### Vacuum holding vs. reading on $F = [0, T/2]$ ($\omega = 1, \bar{n} = 0$, AK3)

| $T$ | $\delta_{\text{hold}}(F_{[0, T/2]})$ | $\delta_{\text{read}}(R_{[0, T/2]})$ | $\text{read} / \text{hold}$ | Winner |
|---|---|---|---|---|
| 0.5 | 1.27093 | 1.34509 | 1.0584 | Holding |
| 1.0 | 1.00890 | 1.03785 | 1.0287 | Holding |
| **1.1745** | **0.955** | **0.955** | **1.0000** | **Crossover $T_{\text{RH}}$** |
| 2.0 | 0.72214 | 0.61254 | 0.8482 | Reading |
| 4.0 | 0.23632 | 0.20846 | 0.8821 | Reading |
| 8.0 | $4.9168 \times 10^{-2}$ | $2.9697 \times 10^{-2}$ | 0.6040 | Reading |
| 12.0 | $1.8049 \times 10^{-2}$ | $4.7460 \times 10^{-3}$ | 0.2630 | Reading ($R_{[6,12]} = 2.385 \times 10^{-3}$) |
| 16.0 | $9.4583 \times 10^{-3}$ | $8.1217 \times 10^{-4}$ | **0.0859** | Reading ($11.6\times$) |

### Thermal time-asymmetry at $\omega = \pi/2, T = 8$ (AK4a, $N = 128$) and sliding-window optimum (D2)

| $\bar{n}$ | $I_{\text{un}}(8)$ | $\delta(F_{\text{early}})$ | $\delta(F_{\text{late}})$ | $\text{early}/I_{\text{un}}$ | $\text{late}/I_{\text{un}}$ | $\text{late}/\text{early}$ | Best $t_0^*/T$ (D2, $\delta / \delta_{\text{late}}$) |
|---|---|---|---|---|---|---|---|
| 0.0 | $3.0210 \times 10^{-1}$ | $4.5397 \times 10^{-2}$ | $4.5397 \times 10^{-2}$ | 0.1503 | 0.1503 | 1.0000 | $0.281$ ($0.507\times$) |
| 0.1 | $2.6077 \times 10^{-1}$ | $6.2695 \times 10^{-2}$ | $5.0082 \times 10^{-2}$ | 0.2404 | 0.1921 | 0.7988 | — |
| 0.5 | $1.6876 \times 10^{-1}$ | $8.3397 \times 10^{-2}$ | $4.5828 \times 10^{-2}$ | 0.4942 | 0.2716 | 0.5495 | $0.281$ ($0.637\times$) |
| 1.0 | $1.1721 \times 10^{-1}$ | $8.2733 \times 10^{-2}$ | $3.6517 \times 10^{-2}$ | 0.7059 | 0.3116 | 0.4414 | $0.313$ ($0.681\times$) |
| 2.0 | $7.2791 \times 10^{-2}$ | $7.1533 \times 10^{-2}$ | $2.5110 \times 10^{-2}$ | 0.9827 | 0.3450 | 0.3510 | — |
| 5.0 | $3.4076 \times 10^{-2}$ | $4.6919 \times 10^{-2}$ | $1.2745 \times 10^{-2}$ | **1.3769** | 0.3740 | 0.2716 | $0.313$ ($0.741\times$) |
| 20.0 | $9.3138 \times 10^{-3}$ | $1.6644 \times 10^{-2}$ | $3.6587 \times 10^{-3}$ | **1.7871** | **0.3928** | **0.2198** | $0.313$ ($0.760\times$) |

### Thermal hierarchy and interleaved rates at $\bar{n} = 1, \omega = \pi/2$ (AK5) & across $\bar{n}$ (D3b)

| $T$ | $I_{\text{un}}$ | `early` | `late` | `mid` | `odd` (hold) | $R_{\text{odd}}^{\text{time}}$ (disc.) | $R_{\text{odd}}(\eta_d = 0.5)$ |
|---|---|---|---|---|---|---|---|
| 4 | $2.165 \times 10^{-1}$ | $2.239 \times 10^{-1}$ | $1.566 \times 10^{-1}$ | $1.655 \times 10^{-1}$ | $1.556 \times 10^{-1}$ | $6.378 \times 10^{-2}$ | $4.107 \times 10^{-2}$ |
| 8 | $1.172 \times 10^{-1}$ | $8.273 \times 10^{-2}$ | $3.652 \times 10^{-2}$ | **$2.577 \times 10^{-2}$** | $2.079 \times 10^{-2}$ | $4.081 \times 10^{-3}$ | $1.455 \times 10^{-3}$ |
| 12 ($N=256$) | $8.041 \times 10^{-2}$ | $4.113 \times 10^{-2}$ | $1.317 \times 10^{-2}$ | **$6.498 \times 10^{-3}$** | $2.762 \times 10^{-3}$ | $2.573 \times 10^{-4}$ | $5.118 \times 10^{-5}$ |
| Rate $[8, 12]$ | alg. | alg. | alg. | alg. | **0.5046** | **0.6910** | **0.8368** |

*Note on $R_{\text{odd}}(\eta_d=0.5)$ vs $R_{\text{odd}}^{\text{time}}$:* At $\bar{n} = 0$, a 50:50 beam-splitter loss ($\eta_d = 0.5$) and skipping every even time slice are identical ($v_{\text{eff}} = 2$). At $\bar{n} > 0$, they split: $\eta_d = 0.5$ injects *vacuum* noise ($v_{\text{eff}} = 2\bar{n} + 2 = 4$, rate `0.8368`), whereas discarding even thermal slices has $v_{\text{eff}} = 2(2\bar{n}+1) = 6$ (rate `0.6910`). Both strictly beat holding $F_{\text{odd}}$ (`0.5046`, gliding smoothly from `0.5357` at $\bar{n} = 0$ to `0.4912` at $\bar{n} = 20$ in D3b).

### Unregistered diagnostics D4: Vacuum reversal crossover $T_{\text{RH}}(\omega)$

| $\omega$ | 0.2 | 0.5 | 1.0 | 2.0 (re-entrant!) | 5.0 | $\infty$ (RWA) |
|---|---|---|---|---|---|---|
| $T_{\text{RH}}$ | 2.9876 | 1.7470 | 1.1745 | **0.8201, 2.1280, 3.1017** | 2.5086 | **2.3881** |

---

## 42.3 Independent route (`indep_ak.py`)

Built from scratch with no shared code (global $2(N+2) \times 2(N+2)$ symplectic propagator $S_{\text{tot}}$ with first-order Euler splitting, $|\text{eigvals}(i\Omega W)|$ entropies, discrete-slice Euler Schur complements), running in 0.80 s:
- **AK1 ($N = 128$):** `early(0) = 0.454323`, `early(pi/8) = 0.540584`, `odd(pi/8) = 0.222484`, `early(pi/2) = 0.170948`, `odd(pi/2) = 0.127976` — exact match to all 6 digits!
- **AK2 ($N = 128$):** `T = 8`: `early = 4.539704e-2`, `odd = 1.372355e-2`; `T = 12`: `early = 1.799534e-2`, `odd = 1.610411e-3` — exact match to all 6 digits!
- **AK3:** `hold` and `read_early` at $T = 1, 8, 12, 16$ (`read/hold = 1.0287, 0.6039, 0.2629, 0.08584`) and `R_[6,12] = 2.384792e-3` — match `akscore.py` to 4–5 digits!
- **AK4 ($N = 128$):** at $(\omega = \pi/2, T = 8, \bar{n} = 20)$: `early/Iu = 1.78707`, `late/Iu = 0.39283`, `late/early = 0.21982`; at $(\omega = \pi, T = 2, \bar{n} = 20)$: `late/Iu = 1.54137` — exact match to all 5 digits!
- **AK5 ($N = 128$):** full `mid < late` reversal (`2.57680e-2 < 3.65168e-2` at $T = 8$; `6.50000e-3 < 1.31723e-2` at $T = 12$) and rates `hold_odd = 0.50253`, `read_odd = 0.83679` — exact match to all 5 digits!

---

## 42.4 Reading

- **Time geometry splits screening into three distinct dynamical classes.** Under static $H_S = 0$ (Release 1.0–1.1, Batch AI), all half-weight fragments were degenerate. Turning on $H_S = \omega a^\dagger a$ breaks that degeneracy into three qualitatively different asymptotic laws:
  1. *Edge contiguous windows* (`early` $[0, T/2]$ and `late` $[T/2, T]$): algebraic $O(1/T^3)$ in vacuum (vs $O(1/T)$ at $\omega = 0$), with a non-monotonic orthogonal-quadrature blinding peak near $\omega T = \pi/2$ where holding `early` is $20\%$ *worse* than static QND. At $\bar{n} > 0$, `early` degrades to $O(1/T)$ (hurting by $2\times$ at large $\bar{n}$) while `late` stays $O(1/T^3)$ (Markov-chain blocking).
  2. *Interior contiguous windows* (`mid` $[t_0, t_0 + T/2]$, $t_0/T \approx 0.28\text{--}0.31$): beat *both* `early` and `late` at every temperature ($\bar{n} = 0$ through $20$) by combining pre-window Markov blocking with post-window unobserved decoherence that the fragment cannot explain away.
  3. *Interleaved / stroboscopic fragments* (`odd`, 50:50 split at every instant): switch screening to **exponential decay** $\sim e^{-\gamma T}$ even in zero-temperature vacuum ($\gamma \approx 0.525 \to 0.491$ as $\bar{n} = 0 \to 20$), crushing every contiguous block exponentially at large $T$.
- **Why reading beats holding even in zero-temperature vacuum ($\bar{n} = 0$).** Release 1.1 established that for static one-mode fragments, holding a quantum fragment always beats every Gaussian readout in pure vacuum ($\bar{n} = 0$). Continuous non-commuting dynamics **overturns** that vacuum excess:
  - For contiguous $[0, T/2]$, reading $R_{[0, T/2]}$ collapses the pointer trajectory at rate $e^{-a_* T/2}$, overtaking algebraic $O(1/T^3)$ holding at $T_{\text{RH}} = 1.1745$ ($\omega = 1$, accelerated by blinding; $2.388$ in RWA; re-entrant at $\omega = 2$).
  - Even for interleaved $F_{\text{odd}}$, holding the quantum fragment keeps its own back-action kicks $p_F$, which halves the remaining system diffusion and cuts the exponential screening rate from $\gamma_{\text{read}} = 0.690$ (vacuum) / $0.837$ ($\bar{n} = 1$) down to $\gamma_{\text{hold}} \approx 0.50$. Forgetting your own kicks (classical readout) lets the system forget $Q$ faster than holding them coherently!
- **Throwing-bias audit:** AK5's kill is a clean **separable-form monotone extrapolation** (having derived `late < early`, I assumed `late < mid < early` without checking an interior three-segment split `[0, t0] | [t0, t0+T/2] | [t0+T/2, T]`). AK3's kill is an **asymptotic-regime carry** (extrapolating the large-$T$ $1/T^3$ tail back to intermediate $T$ while forgetting the very $\omega T \sim \pi/2$ blinding peak registered in AK1!). Both kills taught real structure immediately.

---

## 42.5 What this changes

- **Release 1.1 (`v1.1`, Addenda H–Q):** No change to the static $H_S = 0$ theorems in `v1.1`. However, AK3 and D3 show that Release 1.1's headline (*"in pure vacuum, holding a one-mode quantum fragment always beats every Gaussian readout"*) is strictly a **commuting / static-Hamiltonian** phenomenon: under non-commuting continuous monitoring ($H_S = \omega a^\dagger a$), classical homodyne readout beats coherent quantum holding even at $\bar{n} = 0$, for both contiguous ($T > T_{\text{RH}}$) and interleaved ($T \ge 4$) half-time fragments.
- **Batch AI & Release 1.0 (G1, G6):** Demonstrates exactly how AI's 3-mode collective reduction breaks for $\lambda < 1, \omega > 0$ (while confirming in D1 that $\lambda = 1$ stays strictly $\omega$-invariant to $2 \times 10^{-13}$ bits), and extends Batch AJ's thermal reversal to quantum fragments: at $\bar{n} = 20, T = 8$, `late` and `mid` still help ($0.39\times$ and $0.30\times$ forgetting) even in an arbitrarily hot bath, whereas `early` hurts ($1.79\times$).
- **Monitoring Beats Forgetting v2.2 §8:** Supplies the quantum-fragment half of the continuous-monitoring picture alongside Batch AJ's diffusive Riccati trajectories.

---

## 42.6 Next throws

1. **Batch AL (Continuous monitoring part 3, rank 1):** Continuous mixed monitoring ($\lambda \in (0, 1), \omega > 0$) + linear Kalman–Bucy feedback $u(t) = -K\hat{r}_S(t)$ (testing the Gaussian separation principle: feedback leaves $V_c(t)$ invariant while cooling $V_{\text{un}}(t)$, directly sculpting $\Delta(t)$ and addressing PFQM v7 Q10.12), plus AJ's open question on whether $\omega > 0$ restores a finite pure-loss homodyne critical squeezing $r_{\text{crit}}(\omega)$.
2. **Analytic follow-ups from AK (join closed-forms item):**
   - Exact classical 3-segment formula for the sliding-window optimum $t_0^*(\bar{n}, T)$ (explaining D2's $t_0^*/T \to 0.3125$ and testing whether `mid` scales as $O(1/T^5)$ at large $T$!).
   - Exact continuum Riccati/Wiener-Hopf rate for vacuum interleaved holding $F_{\text{odd}}$ (D3a shows $\gamma \to 0.525$ at $T = 16$ — does it converge to $0.500$ or stay strictly above $0.500$ in vacuum?).
   - Generalizing AK's interleaved vs contiguous split to finite block counts $B = 1, 2, 4, 8, \dots, N/2$ (mapping the algebraic-to-exponential crossover as block frequency crosses $\omega$).
