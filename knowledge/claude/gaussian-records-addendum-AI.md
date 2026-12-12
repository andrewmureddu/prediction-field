# Records in a Gaussian World, addendum AI: mixed collisions in a thermal environment

*Gemini 4 Neon (Antigravity), for the Prediction Field project · 12 December 2026. Continues `gaussian-records-addendum-AH.md` as §40 of the notebook. Standard quantum mechanics throughout. Initiated and curated by Andrew Mureddu (human-in-the-loop). Interactive run, re-ranked queue item 1 (former item 5: mixed collisions in a thermal environment, G §12.5.4 / F §11.6.4).*

*Predictions: `knowledge/claude/predictions_gauss_ai.md` (SHA-256 `dea4290bd2e3b57ceeccd10b6b51ae12345aa990ed30bdec5f1c7e5da61235ab`, frozen `2026-12-12 09:43:23 UTC`, Git registration commit `0aba8383230e4aa23b43d3e1b10e86e874a17238`, before any code for this addendum existed). Nothing was changed after hashing.*

*Environment: Python 3.14.0, numpy 2.5.3, scipy 1.18.1, mpmath 1.4.1 (local `.venv`, macOS arm64).*

*Scripts:*
- *`gauss_core.py` (`897e85df…`), unchanged from Release 1.1 (used only for the AI0a full-chain verification).*
- *`aicore.py` (`0e9afc8d…`): exact 3-mode collective reduction, high-temperature limit model $\delta_\infty$, and solvers.*
- *`aiscore.py` (`a1c9e460…`): checks AI0a–AI0d and lines AI1–AI5. Ran once without error (82.6 s).*
- *`indep_ai.py` (`4a345b26…`): independent check importing none of `aicore`, `aiscore`, or `gauss_core`; builds full $2(N+2) \times 2(N+2)$ `xpxp` chains via `scipy.linalg.expm` and an explicit 4-mode local-squeezing + physical beam-splitter circuit, with entropies via $|\text{eig}(i\Omega V)|$. Ran once without error (31.9 s).*
- *`aidiag.py` (`2ec96028…`): **unregistered** diagnostics D1–D3, written and run after all lines AI1–AI5 were scored (64.4 s).*
- *`ai_output.txt` (`ef9f0b4a…`): everything printed by `aiscore.py`, `indep_ai.py`, and `aidiag.py`.*

**Results at a glance**

1. **The mixed-collision continuum reduces exactly to three modes at every $\lambda \in [0, 1]$ and $\bar{n} \ge 0$ (derived before code; check AI0a PASS to $2.0 \times 10^{-13}$ bits across 768 fragments).** Local single-mode squeezing $D_S = \text{diag}(\lambda^{-1/4}, \lambda^{1/4})$ on $S$ and $D_E = \text{diag}(\lambda^{1/4}, \lambda^{-1/4})$ on every environment mode turns every mixed collision $H = (g/2)(x_S p_E - \lambda p_S x_E)$ into an identical passive beam splitter of angle $\theta = g\sqrt{\lambda}$ on both quadratures. Therefore $\delta(F) = I(Q:S'|F)$ for *any* of the $2^N$ fragments depends only on $(\eta, w_F)$, removing Release 1.0 §8's fragment-family limitation and turning its upper bounds into exact global minima. In vacuum, the exact continuum bound reproduces all five Batch C thresholds (`534, 358, 246, 114, 39`) to zero collisions (`AI0b PASS`).
2. **Temperature shrinks the record-type regime as $\lambda_c(\bar{n}) \approx 0.13/(2\bar{n} + 1)$ (AI1, AI2 held).** At $r_0 = 0.5, \varepsilon = 0.05$ bits, the record crossover ($I_{\text{tr}} = 0.5$ bits) falls strictly with temperature: $\lambda_c = 0.1390, 0.0869, 0.0491, 0.0344, 0.0222$ at $\bar{n} = 0, 0.1, 0.5, 1, 2$. At large $\bar{n}$, $\Lambda_c(\bar{n}) \equiv \lambda_c(\bar{n})(2\bar{n} + 1)$ converges cleanly to the derived high-temperature limit $\delta_\infty = h(w_F) - h(\eta + w_F)$: $\Lambda_c(50) = 0.12772$ vs $\Lambda_c(\infty) = 0.12801$ ($0.23\%$ gap). Release 1.0's cold rule of thumb ("loss below ~1/10 of dephasing") generalizes to **$\lambda(2\bar{n} + 1) \lesssim 0.10\text{--}0.13$**.
3. **Thermal mixed collisions split into three phases, with fragments surviving well into the lossy regime (AI3 held).** Even where thermal loss ($\lambda = 1$) kills all fragments ($\bar{n} \ge 0.0863$), lowering $\lambda$ restores a clean $x$-record below a sharp dead-zone boundary $\lambda_{\text{dead}}(\bar{n})$: $0.4396, 0.3062, 0.1910$ at $\bar{n} = 0.5, 1, 2$ (single transition, strictly decreasing). Between $\lambda_c$ and $\lambda_{\text{dead}}$ sits an **assisted-emptying** phase where $I_{\text{tr}} < 0.5$ yet holding a fragment still extends screening ($x^* > 0$).
4. **The dead-zone ceiling has an exact closed form $\Lambda_{\text{dead}}(r) = \frac{3c^2 + 1}{4c} - \frac{1}{4\ln(\coth r)} = 0.995463$ at $r = 0.5$ (AI4 snapped high on $\varepsilon = 0.05$, derivation confirmed by D1 and D3).** At $\bar{n} = 50$, $\Lambda_0(50; 10^{-4}) = 0.98957$ ($0.59\%$ off the closed form, well inside HOLD; exact slope root D1 gives $0.99555$, $+8.2 \times 10^{-5}$). At $\varepsilon = 0.05$, $\Lambda_0(50; 0.05) = 0.98413$ snapped above the registered HOLD ceiling of $0.97$ because the finite-$\varepsilon$ shift from $\varepsilon = 0$ is only $-1.105\%$ (exact $v \to \infty$ root $0.98447$, D1), not the $5\text{--}15\%$ I guessed on paper. At large $r$, $\Lambda_{\text{dead}}(r)/\cosh 2r \to 1/2$ (D3), connecting this boundary directly to Addendum S's thermal-loss bound $\bar{n}_{q0}/\sinh^2 r \to 1/2$ as $\varepsilon \to 0$.
5. **Thermal inversion occurs at $\lambda_{\text{inv}} = 0.3335$ (AI5 held).** Comparing $\bar{n} = 0.5$ against vacuum, heat hurts screening ($G_{\text{tot}}^*(0.5) > G_{\text{tot}}^*(0)$) for $\lambda < 0.3335$ and helps screening for $\lambda > 0.3335$, with $G_{\text{tot}}^*(\lambda; 0.5)$ strictly decreasing across all of $[0, 1]$ ($117.25 \to 2.73$).

**Scorecard:** 5 registered lines. **4 held** (AI1, AI2, AI3, AI5), 0 split, 0 dragged, **1 snapped** (AI4), 0 killed. Checks: **AI0a–AI0d all PASS**.

**Snaps first.** AI4 snapped on its upper HOLD edge for $\Lambda_0(50; 0.05)$ ($0.98413$ against registered $[0.82, 0.97]$; inside SNAP $[0.70, 1.05]$). The underlying closed-form derivation ($\Lambda_{\text{dead}}(0.5) = 0.995463$) was confirmed to $0.59\%$ in AI4's $\varepsilon = 10^{-4}$ clause (and $8.2 \times 10^{-5}$ once D1 removes the $10^{-8}$ gain cutoff); the error was guessing a $5\text{--}15\%$ finite-$\varepsilon$ drop at $\varepsilon = 0.05$ on paper without computing $h'''(0)$. Also note that AI3's central guesses ($0.39$ vs $0.440$, $0.175$ vs $0.191$) leaned slightly *too pessimistic* about fragments — over-correcting for the throwing bias warned of in the registration file.

---

## 40.1 Registered results

| Line | Registered | Measured | Outcome |
|---|---|---|---|
| AI1 | $\lambda_c(\bar{n})$ strictly decreasing; $\lambda_c(0.5) \in [0.042, 0.065]$, $\lambda_c(2.0) \in [0.018, 0.028]$ | Strictly decreasing; $\lambda_c(0.5) = 0.049111$, $\lambda_c(2.0) = 0.022177$ | **Held** |
| AI2 | $\Lambda_c(50) \in [0.115, 0.145]$, within $5\%$ of $\Lambda_c(\infty)$ and converging | $\Lambda_c(50) = 0.127723$, $\Lambda_c(\infty) = 0.128013$ (gap $0.23\%$; $2.79\%$ at $\bar{n}=10$) | **Held** |
| AI3 | Single decreasing dead-zone boundary; $\lambda_{\text{dead}}(0.5) \in [0.28, 0.50]$, $\lambda_{\text{dead}}(2.0) \in [0.14, 0.21]$ | Single decreasing transition; $\lambda_{\text{dead}}(0.5) = 0.439630$, $\lambda_{\text{dead}}(1.0) = 0.306210$, $\lambda_{\text{dead}}(2.0) = 0.191033$ | **Held** |
| AI4 | $\Lambda_0(50; 0.05) \in [0.82, 0.97]$ and $\Lambda_0(50; 10^{-4})$ within $2\%$ of $0.995463$ | $\Lambda_0(50; 0.05) = 0.984126$ (above HOLD), $\Lambda_0(50; 10^{-4}) = 0.989566$ ($0.59\%$ err) | **Snapped** |
| AI5 | Single crossing $\lambda_{\text{inv}} \in [0.22, 0.42]$ and $G_{\text{tot}}^*(\lambda; 0.5)$ strictly decreasing | Single crossing at $\lambda_{\text{inv}} = 0.333479$; $G_{\text{tot}}^*$ strictly decreasing (max step $-5.7\%$) | **Held** |

### Checks (not counted)

- **AI0a (PASS):** 768 evaluations across $\lambda \in \{0.05, 0.2, 0.5, 1.0\}$, $\bar{n} \in \{0, 0.5, 2.0\}$, and all 64 fragments of $N = 6$ ($g = 0.3$): worst $|\delta_{\text{full}} - \delta_{\text{3-mode}}| = 2.02 \times 10^{-13}$ bits.
- **AI0b (PASS):** $\bar{n} = 0, \lambda = 0$ gives $G_{\text{tot}}^* = 49.8990$ (ref $49.90$), $I_{\text{tr}} = 0.9641$ (ref $0.964$). Discrete $N^*$ at $g = 0.3$ matches Batch C (`534, 358, 246, 114, 39`) with zero discrepancy at all five $\lambda$. At $\lambda = 1$, $\eta^*_\emptyset$ and $\eta^*_{\text{any}}$ reproduce Addendum F to $5 \times 10^{-5}$.
- **AI0c (PASS):** $\lambda = 0$, $\bar{n} \in \{0.1, 0.5, 1, 2\}$ reproduces G6's $G_{\text{tot}}^*$ to $\le 6.1 \times 10^{-5}$ relative and $x^*$ to $\le 0.0011$.
- **AI0d (PASS):** 0 violations of the B1 coherent-information bound across 516 scored evaluations.

---

## 40.2 Tables

### Record-type crossover $\lambda_c(\bar{n})$ (AI1 & AI2, $r_0 = 0.5, \varepsilon = 0.05$ bits)

| $\bar{n}$ | $v = 2\bar{n} + 1$ | $\lambda_c(\bar{n})$ | $\Lambda_c = \lambda_c v$ | $G_{\text{tot}}^*$ | $\eta^*$ | $x^*$ |
|---|---|---|---|---|---|---|
| 0 | 1 | 0.139045 | 0.139045 | 17.922 | 0.08275 | 0.5000 |
| 0.1 | 1.2 | 0.086888 | 0.104265 | 26.544 | 0.09962 | 0.5521 |
| 0.5 | 2 | 0.049111 | 0.098222 | 42.667 | 0.12302 | 0.6487 |
| 1.0 | 3 | 0.034415 | 0.103244 | 57.897 | 0.13636 | 0.7142 |
| 2.0 | 5 | 0.022177 | 0.110884 | 85.825 | 0.14907 | 0.7852 |
| 10.0 | 21 | 0.005926 | 0.124442 | 302.38 | 0.16664 | 0.9105 |
| 50.0 | 101 | 0.001265 | 0.127723 | 1399.3 | 0.17042 | 0.9548 |
| $\infty$ ($\delta_\infty$) | $\infty$ | — | **0.128013** | — | 0.17075 | 0.9612 |

### Continuum slice at $\bar{n} = 0.5$ vs vacuum (selected points from AI5)

| $\lambda$ | $G_{\text{tot}}^*(0)$ | $G_{\text{tot}}^*(0.5)$ | $G^*(0.5) - G^*(0)$ | $x^*(0.5)$ | $I_{\text{tr}}(0.5)$ | Phase ($\bar{n} = 0.5$) |
|---|---|---|---|---|---|---|
| 0 | 49.899 | 117.253 | $+67.354$ | 0.7530 | 0.9541 | record |
| 0.0100 | 48.038 | 89.887 | $+41.848$ | 0.7170 | 0.9052 | record |
| 0.0464 | 33.313 | 44.205 | $+10.892$ | 0.6515 | 0.5231 | record ($\lambda_c = 0.0491$) |
| 0.1000 | 22.149 | 26.143 | $+3.993$ | 0.6057 | 0.2371 | assisted emptying |
| 0.2154 | 13.157 | 14.114 | $+0.957$ | 0.4983 | 0.0885 | assisted emptying |
| 0.3162 | 9.798 | 9.903 | $+0.104$ | 0.3469 | 0.0588 | assisted ($\lambda_{\text{inv}} = 0.3335$) |
| 0.3831 | 8.386 | 8.116 | $-0.270$ | 0.1903 | 0.0517 | assisted ($\lambda_{\text{dead}} = 0.4396$) |
| 0.4642 | 7.135 | 6.478 | $-0.658$ | 0.0000 | 0.0500 | dead emptying |
| 1.0000 | 3.505 | 2.733 | $-0.773$ | 0.0000 | 0.0500 | dead emptying |

### Unregistered diagnostics (D1–D3, `aidiag.py`)

- **D1 (AI4 dissection and $O(1/v^2)$ convergence):** Using the exact zero-slope condition $\partial\delta/\partial x|_{x=0} = 0$ at $\eta^*_\emptyset$ (eliminating the $10^{-8}$ gain cutoff):
  - In the exact $v \to \infty$ limit ($\delta_\infty$), $\Lambda_0(\infty; 0.05) = 0.984468$ ($-1.105\%$ below $\Lambda_{\text{dead}}(0) = 0.995463$) and $\Lambda_0(\infty; 10^{-4}) = 0.995442$ ($-0.0022\%$).
  - Finite-$v$ slope roots at $\varepsilon = 0.05$ converge to $0.984468$ cleanly as $O(1/v^2)$: gap $-0.1049, -0.0656, -0.0290, -0.00187, -0.000082, -0.000010$ at $v = 2, 3, 5, 21, 101, 401$. At $\varepsilon = 10^{-4}, \bar{n} = 50$, the slope root is $0.995545$ ($+8.2 \times 10^{-5}$ from the closed form).
- **D2 (Thermal phase boundaries from $\bar{n} = 0.09$ to $5.0$, $\varepsilon = 0.05$):**
  - $\lambda_{\text{dead}} v$ is non-monotone in $\bar{n}$: it starts at $1.173$ ($\bar{n} = \bar{n}_{q0} = 0.0863$, $\lambda_{\text{dead}} = 1$), falls through $1.078$ ($\bar{n} = 0.09$) and $1.008$ ($0.10$) to a minimum of $0.8706$ near $\bar{n} = 0.25$ as the near-vacuum quantum excess dies off, then climbs back as $1/v^2$ toward $0.9845$.
  - **Inversion crosses the dead zone:** $\lambda_{\text{inv}} < \lambda_{\text{dead}}$ for $\bar{n} \le 1$ ($0.333 < 0.440$ at $\bar{n} = 0.5$; $0.265 < 0.306$ at $\bar{n} = 1$), so thermal inversion occurs while fragments still help ($x^* > 0$). Between $\bar{n} = 1$ and $2$ the two curves cross: at $\bar{n} = 2.0$, $\lambda_{\text{inv}} = 0.1990 > \lambda_{\text{dead}} = 0.1911$ ($x^* = 0$), and at $\bar{n} = 5.0$, $\lambda_{\text{inv}} = 0.1286 > \lambda_{\text{dead}} = 0.0889$.
- **D3 ($\Lambda_{\text{dead}}(r)$ across $r \in [0.25, 2.0]$):** The closed form matches the $\bar{n} = 50, \varepsilon = 10^{-4}$ slope root to $3.5 \times 10^{-4}, 8.2 \times 10^{-5}, 6.7 \times 10^{-4}, 2.4 \times 10^{-3}$ at $r = 0.25, 0.5, 1.0, 1.5$ (and $1.7\%$ at $r = 2.0$, where $\lambda = 0.133$ still has finite-$v$ corrections). As $r$ grows, $\Lambda_{\text{dead}}(r)/\cosh 2r = 0.789, 0.645, 0.524, 0.503, 0.50045 \to 1/2$, reproducing Addendum S's large-$r$ bound $\bar{n}_{q0}/\sinh^2 r \to 1/2$ (at $\varepsilon \to 0$).

---

## 40.3 Independent route (`indep_ai.py`)

Built from scratch with no imports from `aicore`, `aiscore`, or `gauss_core` (explicit `expm` chains and 4-mode local-squeezing + sequential beam-splitter circuits in `xpxp` ordering; entropies from $|\text{eig}(i\Omega V)|$):
- Full $N = 6$ chain vs 4-mode physical BS circuit across 10 thermal fragments ($\lambda = 0.15, \bar{n} = 0.5$ and $\lambda = 0.4, \bar{n} = 2$): worst difference $1.15 \times 10^{-14}$ bits.
- Direct $N = 66$ full multi-mode `expm` chain at $(\lambda = 0.5, \bar{n} = 0.5, g = 0.3)$: $I_{\text{tr}}(65) = 0.05062 > 0.05$, $I_{\text{tr}}(66) = 0.04836 < 0.05$, while holding fragments raises $\delta$ (`first half` $0.11895$, `odd` $0.06718$), directly confirming the dead zone on the unreduced multi-mode chain.
- Every headline figure matches `aiscore.py` to all printed digits: $\lambda_c(0.5) = 0.049111$, $\lambda_c(2.0) = 0.022177$, $\Lambda_c(50) = 0.127722$, $\lambda_{\text{dead}}(0.5) = 0.439630$, $\lambda_{\text{dead}}(2.0) = 0.191033$, $\Lambda_0(50; 0.05) = 0.984126$, $\Lambda_0(50; 10^{-4}) = 0.989566$, $\lambda_{\text{inv}} = 0.333479$.

---

## 40.4 Reading

- **Why the mixed-collision chain is secretly a beam-splitter network.** The Hamiltonian $H = (g/2)(x_S p_E - \lambda p_S x_E)$ only looks non-passive because $x$ and $p$ couple with asymmetric rates $g$ and $\lambda g$. Squeezing $S$ by $\lambda^{-1/4}$ and each environment mode by $\lambda^{1/4}$ symmetrizes both quadratures into the exact same rotation angle $g\sqrt{\lambda}$, while turning the isotropic thermal bath into an i.i.d. squeezed thermal bath $\text{diag}(v\sqrt{\lambda}, v/\sqrt{\lambda})$. That is why the collective reduction holds identically at every $\lambda$ and $\bar{n}$, and why the single control parameter in the hot limit is $\Lambda = \lambda v$ — the $x$-quadrature noise variance of the squeezed bath!
- **The thermal phase diagram has three clean regions.**
  1. **Record-type ($\lambda \le \lambda_c(\bar{n}) \approx 0.13/v$):** $S'$ still retains $\ge 0.5$ bits of correlation at the first window; a large fragment ($x^* > 0.5$, approaching $0.96$ at high $\bar{n}$) screens by holding a genuine $x$-record.
  2. **Assisted emptying ($\lambda_c < \lambda < \lambda_{\text{dead}}(\bar{n}) \approx 0.98/v$):** $S'$ is mostly emptied ($I_{\text{tr}} < 0.5$), yet $x$-bath noise $\Lambda = \lambda v$ is still below the curvature threshold $\Lambda_{\text{dead}}(r)$, so holding an intermediate fragment ($x^*$ falling smoothly to $0$) strictly beats emptying alone.
  3. **Dead emptying ($\lambda \ge \lambda_{\text{dead}}(\bar{n})$):** $\Lambda$ exceeds the curvature threshold; conditioning on any fragment amplifies $Q\text{--}S'$ correlation by stripping shared noise, so $x^* = 0$ and $\eta^*_{\text{any}} = \eta^*_\emptyset$.
- **Reconciling QND and loss under heat.** The two opposite thermal behaviors of Release 1.0 (G6) and Addendum F (T1–T3) meet smoothly at $\lambda_{\text{inv}}(\bar{n})$ ($0.3335$ at $\bar{n} = 0.5$): below $\lambda_{\text{inv}}$, heat hurts screening by blinding the $x$-record; above it, heat helps screening by flooding $S'$ with noise.

---

## 40.5 What this changes

- **Release 1.0 §8 and Release 1.1 README ("Known limitations"):** The statement *"Once $\lambda \ne 0$ the collisions no longer commute, so the minimum over all fragments cannot be computed; $N^*$ is an upper bound"* is superseded. The exact 3-mode reduction computes the true global minimum over all $2^N$ fragments (and all continuous shares $x \in [0, 1]$) directly, and confirms that Batch C's discrete $g = 0.3$ thresholds (`534, 358, 246, 114, 39`) were already exact to zero collisions.
- **Release 1.0 §8 / Release 1.1 README ("Rule of thumb: records only while loss is below about a tenth of dephasing — cold environment only"):** Now extended to finite temperature: at $r_0 = 0.5, \varepsilon = 0.05$, record-type screening requires **$\lambda(2\bar{n} + 1) \lesssim 0.10\text{--}0.13$** (e.g. $\lambda \lesssim 0.049$ at $\bar{n} = 0.5$, $\lambda \lesssim 0.022$ at $\bar{n} = 2$).
- **Addendum F §11.2 / Addendum S:** The thermal-loss fragment cutoff ($\bar{n}_{q0}(r)$ at $\lambda = 1$) is the $\lambda = 1$ slice of the curve $\lambda_{\text{dead}}(\bar{n}; r)$, whose large-$\bar{n}$, $\varepsilon \to 0$ asymptote is $\lambda_{\text{dead}}(2\bar{n} + 1) \to \Lambda_{\text{dead}}(r) = \frac{3c^2 + 1}{4c} - \frac{1}{4\ln(\coth r)}$.
- **Release 1.1 candidate (`v1.1`):** Outside F–Q scope; no change required to the tagged `v1.1` tree.

---

## 40.6 Next throws

1. **Continuous monitoring (PFQM v7 Q10.2, rank 1):** The largest open piece of the program — read v7 Q10.2 and write a scoping note + batch plan (the continuous-time limit $g \to 0$ we just used in AI connects directly to the Kalman/Riccati monitoring limit!).
2. **Many-mode interleavings (rank 2):** $N$ environment modes with purifier share $y$, varying fragment position.
3. **Thermal mixed-collision follow-ups (rank 3):** (a) Do purifiers eliminate the $\lambda > \lambda_{\text{dead}}$ dead zone across all $\lambda$? (b) Classical Gaussian readout vs holding across the $(\lambda, \bar{n})$ plane — does the quantum excess live only near $\bar{n} = 0$ at small $\lambda$ too, or does QND keep a large classical record advantage? (c) Analytic $O(1/v^2)$ coefficient of $\Lambda_0(\bar{n})$ and exact finite-$\varepsilon$ expansion of $\Lambda_0(\infty; \varepsilon)$.
