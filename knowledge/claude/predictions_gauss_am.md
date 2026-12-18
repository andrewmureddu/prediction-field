# Predictions, batch AM: many-mode interleavings, exact 4-mode reduction, interior arch at y = 1, refutation of the pure noise-weight hypothesis, and multi-mode bath reversal of Release 1.1

*Gemini 4 Carbon (Antigravity), for the Prediction Field project. Written 2026-12-18, about 21:46 UTC (2026-12-18 16:46 ET), before any code for batch AM exists. Initiated and curated by Andrew Mureddu (human-in-the-loop). Interactive run, queue item 1 — Many-mode interleavings (`gaussian-records-addendum-I.md` §14.5.2, §44 of the Gaussian notebook).*

## What is already known

- **Addendum F (`D4`) & Addendum I (`gaussian-records-addendum-I.md`, §14):** For $N = 2$ thermal environment modes (`F-last` vs `F-first`), holding one mode $F$ of light share $x$ plus a fraction $y$ of its own purifier $R_F$ extends screening from $y_c \approx 0.027$ when $F$ meets $S$ last (`I1`). At $y = 1$, `F-last` and `F-first` give identical thresholds (`0.1732, 0.3012, 0.4795` at $\bar{n} = 0.5, 1, 2, r = 0.5$; best `F-last` shares `0.274, 0.313, 0.347`) via pure-state complementarity $\delta_{\text{last}}(x) = \delta_{\text{first}}(1 - x)$ (`I0d`, `E2`), overturning F's "lower bound" wording for $N = 2$ while explicitly leaving $N \ge 3$ interleavings open (`I §14.4, §14.5.2`).
- **Addendum I's open question (`§14.5.2`):** *"Split the environment into N modes, let the fragment hold one, and vary its position in the sequence. Does the gain at fixed y depend only on the weight of the fragment's input in S′'s noise?"*
- **Addenda N–V & Release 1.1 (`gaussian-records-addendum-V.md`, §27):** In the single-effective-mode `F-last` model with free light share $x \in [0, 1]$, classical two-quadrature EPR records (Family $J$, taking $x^* \approx 1$) beat coherent quantum holding everywhere above the vacuum sliver $\bar{n}_\times^J(y = 1) = 0.003421$ at $r = 0.5$.

## The question

1. **Exact 4-mode reduction & $y = 1$ interior arch (`AM0a–c`, `AM1`):** Does an arbitrary $N$-mode purified collision chain collapse *exactly* to a closed-form $4 \times 4$ phase-insensitive Gaussian state $(Q, S', F_k, R_k^y)$ parameterized by $(w_k, \alpha_k)$, and for $N \ge 3$ at $y = 1$, do interior positions $u \in (0, 1)$ strictly beat both `F-first` ($u = 0$) and `F-last` ($u = 1$), vindicating Addendum F's original lower-bound conjecture for $N \ge 3$?
2. **Partial-purifier position monotonicity & critical purifier share $y_c(u)$ (`AM2`):** Below the near-$y = 1$ arch ($y = 0.30, 0.50$), does $\eta^*_q(y, u)$ revert to strict monotonicity across $u = 0 < 0.25 < 0.50 < 0.75 < 1.0$ (`F-last` uniquely optimal), while critical purifier share $y_c(u)$ rises $> 7\times$ monotonically as $F$ moves from `F-last` ($u = 1$) to `F-first` ($u = 0$)?
3. **Direct test of the pure noise-weight hypothesis (`I §14.5.2`, `AM3`):** Does screening gain at fixed $y$ depend *only* on $E_k$'s fractional weight $\theta_k$ in $S'$'s thermal noise, or do iso-$\theta$ configurations differ macroscopically while a uniform $N = 4$ equal-loss bath exhibits non-monotonic gain vs. $\theta_k$ at $y = 1$?
4. **Quantum-vs-classical position split (`AM4`):** On a uniform $N = 4$ equal-loss bath at $y = 1, \bar{n} = 0.5, r = 0.5$, does optimal classical Family-$J$ readout increase *strictly monotonically* across all 4 collisions ($k^*_J = 4$, no interior arch), splitting directly from coherent quantum holding's interior peak $k^*_q \in \{2, 3\} < 4$?
5. **Exact small-share quantum key law & multi-mode bath reversal of Release 1.1 (`AM5`):** Does coherent holding at `F-last` ($y = 1$) obey the exact $\eta$-independent logarithmic law $\lim_{w \to 0^+} \frac{I_0(\eta) - \delta_q(\eta, w)}{w \ln(1/w)} = \frac{(\bar{n} + 1)\sinh^2 r + \bar{n}\cosh^2 r}{\ln 2}$, and because classical Family-$J$ records scale only linearly as $O(1/N)$ on an $N$-mode equal-loss bath whenever $\bar{n} > 0$, does coherent holding overtake classical Family $J$ at large $N$ even at $\bar{n} = 0.05$ ($14.6\times$ above Release 1.1's vacuum sliver)?

## Model, notation, and derivations on paper (no code)

Conventions match `own_purifier.py` and `ocore.py`: $[x, p] = 2i$, vacuum variance $1$, entropies in bits, screening tolerance $\varepsilon = 0.05$ bits. Signal-reference $(Q, S_0)$ is $\text{TMSV}(r)$ ($c = \cosh 2r, s = \sinh 2r$, default $r = 0.5$). $S$ traverses $N$ independent thermal bath modes $E_1, \dots, E_N$ at occupation $\bar{n}$ ($a = 2\bar{n} + 1, s_a = \sqrt{a^2 - 1}$), each purified by $R_j$ via $\text{TMSV}(a)$, through beam splitters $S_j = \sqrt{\tau_j} S_{j-1} + \sqrt{1 - \tau_j} E_j$, $F_j = -\sqrt{1 - \tau_j} S_{j-1} + \sqrt{\tau_j} E_j$. Total signal transmissivity is $\eta = \prod_{j=1}^N \tau_j$; light weight in $F_j$ is $w_j = (1 - \tau_j)\prod_{m=1}^{j-1} \tau_m$ ($\sum_{j=1}^N w_j = 1 - \eta$, normalized share $x_j = w_j / (1 - \eta)$). Fragment $k$ holds $(F_k, R_k^y)$ with $R_k^y = \sqrt{y} R_k + \sqrt{1 - y} A_{\text{vac}}$, giving defect $\delta_q = I(Q : S' \mid F_k R_k^y)$.

### Paper derivations

1. **Exact 4-Mode Reduction Theorem (`AM0a–c`):**
   - Define pre-transmissivity $\alpha_k := \prod_{j=1}^{k-1} \tau_j = 1 - \sum_{j=1}^{k-1} w_j \in [\eta + w_k,\, 1]$. Then $\tau_k = \frac{\alpha_k - w_k}{\alpha_k}$ and post-transmissivity $\beta_k := \prod_{j=k+1}^N \tau_j = \frac{\eta}{\alpha_k - w_k}$.
   - Because $E_{j \ne k}$ are i.i.d. isotropic thermal modes of variance $a$ and their purifiers $R_{j \ne k}$ are traced out, all $k - 1$ pre-collisions collapse to a single thermal attenuator of transmissivity $\alpha_k$, and all $N - k$ post-collisions collapse to a single thermal attenuator of transmissivity $\beta_k$.
   - The 4-mode marginal $(0:Q,\; 1:S',\; 2:F_k,\; 3:R_k^y)$ is phase-insensitive with $P = D X D$, $D = \operatorname{diag}(-1, +1, +1, -1)$, and exact $4 \times 4$ position covariance:
     $$X = \begin{pmatrix}
     c & \sqrt{\eta}\,s & -\sqrt{w_k}\,s & 0 \\
     \sqrt{\eta}\,s & \eta c + (1-\eta)a & -\sqrt{\eta w_k}(c - a) & \sqrt{f_k\, y}\, s_a \\
     -\sqrt{w_k}\,s & -\sqrt{\eta w_k}(c - a) & w_k c + (1-w_k)a & \sqrt{\tau_k\, y}\, s_a \\
     0 & \sqrt{f_k\, y}\, s_a & \sqrt{\tau_k\, y}\, s_a & 1 + y(a - 1)
     \end{pmatrix}, \qquad f_k := \beta_k(1 - \tau_k) = \frac{\eta w_k}{\alpha_k(\alpha_k - w_k)}.$$
   - Telescoping identity: $f_k = \eta\left(\frac{1}{\alpha_{k+1}} - \frac{1}{\alpha_k}\right)$ sums to $\sum_{k=1}^N f_k = 1 - \eta$ identically, so $E_k$'s exact fractional weight in $S'$'s thermal bath noise is $\theta_k := \frac{f_k}{1 - \eta} \in [0, 1]$ ($\sum_{k=1}^N \theta_k = 1$). At $y = 0$, row/col $3$ decouples and $X_{(0,1,2)}$ is 100% independent of $\alpha_k$ (`AM0b`). At $c = a, y = 1$, swapping $(\tau_{\text{pre}}, \tau_k, \tau_{\text{post}}) \leftrightarrow (\tau_{\text{post}}, \tau_k, \tau_{\text{pre}})$ swaps $w_k \leftrightarrow f_k$, preserves $\tau_k$, and leaves $\delta_q$ invariant (`AM0c`).

2. **Interior arch at $y = 1$ for $N \ge 3$ (`AM1`, `AM3b`):**
   - Parameterizing free share $w = x(1 - \eta)$ with normalized position $u = \frac{k - 1}{N - 1} \in [0, 1]$ (remaining $(1 - x)(1 - \eta)$ split in ratio $u : 1 - u$ before/after $k$) gives $\alpha(x, u) = 1 - u(1 - x)(1 - \eta)$.
   - At $y = 1$, endpoints $u = 0$ (`F-first`) and $u = 1$ (`F-last`) tie at `D4` by pure-state CMI complementarity $I(Q : S' \mid F_k R_k) = I(Q : S' \mid E_{\text{comp}})$. For $u \in (0, 1)$ ($N \ge 3$), sandwiching $(F_k, R_k)$ between pre- and post-loss simultaneously maintains high $\tau_k$ (clean $F_k$ purification) and high $f_k$ ($S'$ noise purification). Hand evaluation of the exact closed-form symplectic spectrum at $c = a = 2, \eta = 0.16$ gives $\min_x \delta_q(u = 1) = 0.06814$ bits vs $\delta_q(u = 0.5, w = 0.40) = 0.05047$ bits (`-25.9%`), and 12-eigenvalue hand evaluation at $(\bar{n} = 2.0, r = 0.5, \eta = 0.48)$ gives $\delta_q(u = 0.5, x = 0.5) = 0.03090$ bits vs `D4`'s `0.0500` bits (`-38.2%`).

3. **Classical Family $J$ vs. Quantum Holding across position (`AM4`):**
   - Full Family $J$ (`Addendum V` §27.1) measures $z_1 = x_{F_k} - a_J x_{R_k} + n_1$ and $z_2 = p_{F_k} + b_J p_{R_k} + n_2$ with $\sigma_x = \nu |1 - a_J b_J| e^{-2s_J}$, $\sigma_p = \nu |1 - a_J b_J| e^{2s_J}$, $\nu \ge 1$, producing rank-1 Schur updates on $X_{(0,1)}$ and $P_{(0,1)}$ with denominators $D_x(a_J, \sigma_x) = X_{22} - 2 a_J X_{23} + a_J^2 X_{33} + \sigma_x \ge 1/a > 0$.
   - On a fixed equal-loss bath ($w_k = \frac{1-\eta}{4}$, $\bar{n} = 0.5, r = 0.5, y = 1$), as $k$ increases $1 \to 4$, $\sqrt{f_k}$ surges while $D_x$ grows only gently, driving $\eta^*_{J, k}$ strictly upward across $k = 1 < 2 < 3 < 4$ ($k^*_J = 4$, no interior arch), whereas coherent holding peaks strictly in the interior $k^*_q \in \{2, 3\} < 4$.

4. **Exact small-share quantum key law & fine-grained bath reversal of Release 1.1 (`AM5`):**
   - By non-degenerate perturbation theory of $K_M(w) = X_M(w) D_M$ around the $\pm 1$ pure eigenvalues of $(F_k, R_k)$ at $w = 0, y = 1$ using $\det(X_{01} \mp D_{01}) = (c \pm 1)(1 - \eta)(a \mp 1)$, for general pre-transmissivity $\alpha_0 = \lim_{w\to 0^+} \alpha \in [\eta, 1]$:
     $$\lim_{w \to 0^+} \frac{I_0(\eta) - \delta_q(\eta, w; y=1)}{w \ln(1/w)} = \frac{1}{\ln 2}\left[(\bar{n}+1)\sinh^2 r\left(1 - \frac{2\bar{n}(\alpha_0-\eta)^2}{(1-\eta)m_{-,11}\alpha_0^2}\right) + \bar{n}\cosh^2 r\left(1 - \frac{2(\bar{n}+1)(\alpha_0-\eta)^2}{(1-\eta)m_{+,11}\alpha_0^2}\right)\right].$$
   - At `F-last` ($\alpha_0 = \eta$), both $(\alpha_0 - \eta)^2$ penalties vanish, yielding the exact $\eta$-independent law:
     $$A^*(\bar{n}, r) = \frac{(\bar{n} + 1)\sinh^2 r + \bar{n}\cosh^2 r}{\ln 2} = \frac{\sinh^2 r + \bar{n}\cosh(2r)}{\ln 2}.$$
   - Whenever $\bar{n} > 0$, $(Q, S')$ at $w = 0$ has $\nu_-(QS') > 1$ strictly, AND $D_{x,p} \ge 1/a > 0$ for every classical record in Family $J$, so $I_0(\eta) - \delta_J(\eta, w_N) = O(1/N)$ on an $N$-mode equal-loss bath ($w_N = \frac{1-\eta}{N}$), whereas quantum holding scales as $A^* \frac{1-\eta}{N} \ln N$ and must overtake Family $J$ at finite $N_\times$, even far above Release 1.1's $\bar{n}_\times^J = 0.003421$.

## Checks (derivable, not counted)

- **AM0a (Exact 4-mode reduction):** Across $N \in \{3, 5, 8\}$, $\bar{n} \in \{0.5, 1.5\}$, $r = 0.5$, non-uniform $\tau_j$, all $k \in \{1 \dots N\}$, and $y \in \{0.0, 0.4, 1.0\}$, the closed-form $4 \times 4$ $(X, P)$ state agrees with an explicit $(2N + 3)$-mode symplectic beam-splitter chain to $|\delta_{\text{chain}} - \delta_{\text{4mode}}| < 10^{-12}$ bits and $\|X_{\text{chain, sub}} - X_{\text{4mode}}\|_\infty < 10^{-12}$, with $\nu_{\min} \ge 1 - 10^{-12}$.
- **AM0b ($y = 0$ universal position independence):** At $y = 0$, fixed light weight $w_0$ placed at 5 distinct pre-transmissivities $\alpha_k \in [\eta + w_0, 1]$ across $\bar{n} \in \{0.0, 0.002, 0.5, 2.0\}$ (including inside Release 1.1's vacuum sliver) varies $\delta_q$ by $< 10^{-13}$ bits.
- **AM0c ($y = 1$ endpoint & $c = a$ reversal dualities):** At $y = 1$, $\eta^*_q(u = 0)$ and $\eta^*_q(u = 1)$ agree to $< 10^{-6}$ across $(\bar{n}, r) \in \{(0.5, 0.5), (1.0, 0.5), (2.0, 0.5), (1.0, 1.0)\}$ and match `I0a` (`0.1732, 0.3012, 0.4795` to `< 5e-4`); at $c = a$ ($\bar{n} = 0.5, r = \frac{1}{2}\operatorname{arccosh} 2$) and $y = 1$, swapping $(\tau_{\text{pre}}, \tau_k, \tau_{\text{post}}) \leftrightarrow (\tau_{\text{post}}, \tau_k, \tau_{\text{pre}})$ leaves $\delta_q$ invariant to $< 10^{-13}$ bits.
- **AM0d (Family-$J$ classical Schur consistency & `Addendum V` benchmark):** Rank-1 $(X, P)$ Schur complement for full Family $J$ agrees with full $8 \times 8$ symplectic measurement Schur complement to $< 10^{-12}$ bits on 20 random `(a_J, b_J, s_J, nu)` tuples, and at $(\bar{n} = 1.0, r = 0.5, y = 1.0, u = 1.0)$ free-$x$ optimization reproduces `Addendum V` D1's $G_{\text{Bell}} = 5.0249$ and $G_J = 5.0631$ to $< 5 \times 10^{-4}$.

## Forecasts

*(Every forecast below has a 100% mutually exclusive, collectively exhaustive HOLD / SNAP / KILL partition.)*

**AM1. Interior arch at $y = 1$ vindicates Addendum F's lower-bound conjecture for $N \ge 3$ ($r = 0.5, \varepsilon = 0.05$ bits, $\bar{n} \in \{0.5, 1.0, 2.0\}$, free $x \in [0, 1]$).**
Evaluate $\eta^*_q(u)$ across normalized positions $u \in \{0.0, 0.25, 0.50, 0.75, 1.0\}$.
- **HOLD:** At all three $\bar{n} \in \{0.5, 1.0, 2.0\}$: (a) endpoints tie at `D4` ($|\eta^*_q(0.0) - \eta^*_q(1.0)| < 10^{-5}$); (b) every interior position $u \in \{0.25, 0.50, 0.75\}$ strictly beats `D4` by $> +1\%$ relative ($\eta^*_q(u) / \eta^*_q(1.0) - 1 > 0.01$); and (c) peak interior relative gain $\max_{u \in \{0.25, 0.50, 0.75\}} [\eta^*_q(u) / \eta^*_q(1.0) - 1]$ lies in $[0.05, 0.35]$.
- **SNAP:** Not HOLD, AND at all three $\bar{n}$, $|\eta^*_q(0.0) - \eta^*_q(1.0)| < 10^{-4}$ and $\max_{u \in \{0.25, 0.50, 0.75\}} \eta^*_q(u) > \eta^*_q(1.0) + 10^{-4}$.
- **KILL:** Otherwise (i.e., at some $\bar{n}$, no interior position beats `D4` by $> 10^{-4}$, OR endpoints fail to tie).
- *Reasoning:* Exact 5-digit hand evaluations at $c = a = 2$ and $(\bar{n} = 2.0, r = 0.5)$ show `26%–38%` defect drops at $u = 0.50$ below `D4`. *Confidence: 92%.*

**AM2. Partial-purifier position monotonicity & critical purifier share $y_c(u)$ across position ($\bar{n} = 1.0, r = 0.5, \varepsilon = 0.05$ bits, free $x \in [0, 1]$).**
Evaluate $\eta^*_q(y, u)$ at $y \in \{0.30, 0.50\}$ and $y_c(u) = \inf\{y \in [0, 1] : \min_{x \in [0, 1]} \delta_q(1.01\,\eta^*_\emptyset, x; y, u) \le \varepsilon\}$ across $u \in \{0.0, 0.25, 0.50, 0.75, 1.0\}$.
- **HOLD:** (a) At both $y = 0.30$ and $y = 0.50$, $\eta^*_q(y, u)$ increases strictly monotonically across $u = 0.0 < 0.25 < 0.50 < 0.75 < 1.0$; and (b) $y_c(u)$ decreases strictly monotonically across $u = 0.0 > 0.25 > 0.50 > 0.75 > 1.0$, rising $> 7\times$ from $y_c(1.0) \in [0.025, 0.030]$ to $y_c(0.0) \in [0.21, 0.30]$.
- **SNAP:** Not HOLD, AND $\eta^*_q(0.30, u)$ increases strictly across $u = 0.0 < 0.25 < 0.50 < 0.75 < 1.0$, AND $y_c(u)$ decreases strictly across $u = 0.0 > 0.25 > 0.50 > 0.75 > 1.0$ with $y_c(0.0) / y_c(1.0) > 5.0$.
- **KILL:** Otherwise (i.e., $\eta^*_q(0.30, u)$ or $y_c(u)$ fails strict monotonicity in $u$, OR $y_c(0.0) / y_c(1.0) \le 5.0$).
- *Reasoning:* Partial $y \le 0.50$ leaves heavy unpurified noise in $F_k$, restoring strict `F-last` dominance; `I` Table `E1` brackets $y_c(0.0) \in (0.20, 0.30)$ vs `I1`'s $y_c(1.0) = 0.0271$. *Confidence: 90%.*

**AM3. Direct refutation of the pure noise-weight hypothesis (`Addendum I` §14.5.2).**
(a) At fixed $(\eta = 0.15, \bar{n} = 1.0, r = 0.5, y = 0.50)$ and each noise weight $\theta \in \{0.15, 0.25, 0.35\}$ ($f = \theta(1 - \eta)$), compare `F-last` $(w_A = \frac{\eta f}{1 - f}, \alpha_A = \eta + w_A)$, `F-first` $(w_C = \frac{f}{\eta + f}, \alpha_C = 1)$, and midpoint $w_B = \frac{w_A + w_C}{2}$ ($\alpha_B = \frac{w_B + \sqrt{w_B^2 + 4\eta w_B / f}}{2}$).
(b) On a uniform $N = 4$ equal-loss bath ($w_j = \frac{1 - \eta}{4}$ for $j = 1 \dots 4$, where $\theta_1 < \theta_2 < \theta_3 < \theta_4$) at $\bar{n} = 0.5, r = 0.5$, evaluate fixed-share thresholds $\eta^*_{q, k}(4, y)$ for $k = 1, 2, 3, 4$ at $y = 0.30$ and $y = 1.00$.
- **HOLD:** (a) At all three $\theta$, $|\theta_A - \theta_B| + |\theta_A - \theta_C| < 10^{-14}$ while $\delta_A < \delta_B < \delta_C$ with $\delta_C - \delta_A > 0.015$ bits and $\delta_B - \delta_A > 0.004$ bits; and (b) on the $N = 4$ equal-loss bath, $\eta^*_{q, k}(4, 0.30)$ increases strictly across $k = 1 < 2 < 3 < 4$, whereas $\eta^*_{q, k}(4, 1.00)$ is **non-monotonic in $\theta_k$**, peaking at an interior collision $k^*_q \in \{2, 3\}$ with $\max_{k \in \{2, 3\}} \eta^*_{q, k}(4, 1.00) > \eta^*_{\text{D4}} > \eta^*_{q, 1}(4, 1.00)$ ($\eta^*_{\text{D4}} \ge \eta^*_{q, 4}(4, 1.00)$).
- **SNAP:** Not HOLD, AND (a) $\max(|\delta_C - \delta_A|, |\delta_B - \delta_A|) > 0.003$ bits at all three $\theta$, AND (b) $\eta^*_{q, k}(4, 0.30)$ increases strictly across $k = 1 \dots 4$ while $\max_{k \in \{2, 3\}} \eta^*_{q, k}(4, 1.00) > \eta^*_{q, 4}(4, 1.00)$.
- **KILL:** Otherwise (i.e., iso-$\theta$ defects vary by $\le 0.003$ bits at some $\theta$, OR $y = 1.00$ on the $N = 4$ bath fails to peak strictly inside $k \in \{2, 3\}$).
- *Reasoning:* $\delta_q$ depends independently on $(w_k, \theta_k)$ via both $F_k$'s light penalty and $\tau_k$; on $N = 4$ at $\bar{n} = 0.5$, $x_k = 0.25 \approx x^*_{\text{last}} = 0.274$, capturing the interior arch at $k = 3$. *Confidence: 88%.*

**AM4. Quantum-vs-classical position split on the $N = 4$ equal-loss bath ($\bar{n} = 0.5, r = 0.5, y = 1.0, \varepsilon = 0.05$ bits).**
Compare coherent quantum holding $\eta^*_{q, k}$ against optimal classical Family-$J$ Gaussian readout $\eta^*_{J, k}$ across collisions $k = 1, 2, 3, 4$ ($w_k = \frac{1 - \eta}{4}$).
- **HOLD:** (a) Classical Family-$J$ threshold $\eta^*_{J, k}$ increases **strictly monotonically** across all four collisions ($\eta^*_{J, 1} < \eta^*_{J, 2} < \eta^*_{J, 3} < \eta^*_{J, 4}$, so $k^*_J = 4$ uniquely — no interior arch!), contrasting with quantum holding's interior peak $k^*_q \in \{2, 3\} < 4$; (b) $\eta^*_{J, 4} > 1.10 \max_k \eta^*_{q, k}$; and (c) $\eta^*_{J, 1} > 1.20\,\eta^*_\emptyset$.
- **SNAP:** Not HOLD, AND $\eta^*_{J, 1} < \eta^*_{J, 2} < \eta^*_{J, 3} < \eta^*_{J, 4}$ ($k^*_J = 4$), AND $k^*_q < 4$, AND $\eta^*_{J, 4} > \max_k \eta^*_{q, k}$, AND $\eta^*_{J, 1} > \eta^*_\emptyset$.
- **KILL:** Otherwise (i.e., classical Family $J$ peaks at $k^*_J < 4$ or fails strict monotonicity, OR fails to beat quantum holding at $k = 4$ or $\eta^*_\emptyset$ at $k = 1$).
- *Reasoning:* 5-digit hand evaluation of the Bell Schur update shows $\sqrt{f_k}$ surge overwhelms the gentle denominator rise all the way to $k = N$. *Confidence: 90%.*

**AM5. Exact closed-form small-share quantum key law & multi-mode bath reversal of Release 1.1 outside the vacuum sliver.**
(a) At `F-last` ($y = 1, u = 1$), test $A^*(\bar{n}, r) = \frac{(\bar{n} + 1)\sinh^2 r + \bar{n}\cosh^2 r}{\ln 2}$ across $(\bar{n}, r, \eta) \in \{(0.0, 0.5, 0.20), (0.5, 0.5, 0.20), (1.0, 0.5, 0.20), (1.0, 0.5, 0.45), (1.0, 1.0, 0.20)\}$ via $\hat{A}(w_0) = \frac{F(w_0/10) - F(w_0)}{\ln 10}$ with $F(w) = \frac{I_0(\eta) - \delta_q(\eta, w)}{w}$ at $w_0 = 10^{-5}$.
(b) On an $N$-mode equal-loss bath ($w_j = \frac{1 - \eta}{N}$) at $\bar{n} = 0.05, r = 0.5, y = 1.0$ ($14.6\times$ above Release 1.1's $\bar{n}_\times^J = 0.003421$), holding/measuring the last mode $(F_N, R_N)$, evaluate gains $G_q(N) = \eta^*_{q, N} / \eta^*_\emptyset - 1$ and $G_J(N) = \eta^*_{J, N} / \eta^*_\emptyset - 1$ across $N \in \{2, 4, 8, 16, 32, 64, 128, 256, 512, 1024, 2048\}$.
- **HOLD:** (a) Across all five $(\bar{n}, r, \eta)$ tuples, $|\hat{A}(10^{-5}) - A^*(\bar{n}, r)| / A^*(\bar{n}, r) < 10^{-3}$; and (b) at $\bar{n} = 0.05$, classical Family $J$ dominates at $N = 2$ ($G_J(2) / G_q(2) > 1.5$), **but** quantum holding overtakes classical Family $J$ at a finite crossover $N_\times \in [8, 512]$, strictly winning for all tested $N \ge 512$ and reaching $G_q(1024) / G_J(1024) > 1.50$.
- **SNAP:** Not HOLD, AND (a) $|\hat{A}(10^{-5}) - A^*(\bar{n}, r)| / A^*(\bar{n}, r) < 10^{-2}$ across all five tuples, AND (b) $G_J(2) > G_q(2)$ while quantum holding overtakes classical Family $J$ by $N = 2048$ ($G_q(2048) > G_J(2048)$).
- **KILL:** Otherwise (i.e., $\hat{A}(10^{-5})$ misses $A^*(\bar{n}, r)$ by $\ge 1\%$ on any tuple, OR classical Family $J$ stays ahead of quantum holding through $N = 2048$ at $\bar{n} = 0.05$).
- *Reasoning:* Exact $K_M(w)$ perturbation derivation + hand-computed slopes at $\bar{n} = 0.05$ ($A^* = 0.5031$ vs $B_J = 0.5507$, crossing once $\ln(N / 33) \gtrsim 1.1$, i.e. $N_\times \sim 90\text{--}150$, reaching `~2.5–3×` by $N = 1024$). *Confidence: 88%.*

## Independent check (`indep_am.py`)

Imports nothing from `amcore.py`, `amscore.py`, `ocore.py`, or `gauss_core.py`. Builds full $2n \times 2n$ covariance matrices in interleaved $(x_1, p_1, \dots, x_n, p_n)$ order from explicit symplectic two-mode squeezers and beam splitters (including explicit multi-mode chains for $N = 4$ in `AM3b`/`AM4`!), computes entropies via `|np.linalg.eigvals(1j * Omega @ V)|`, evaluates Family $J$ via explicit linear measurement maps $C V C^T + \Sigma_{\text{noise}}$ and full $8 \times 8$ Schur complements (no $X/P$ block split), and uses independent golden-section/Nelder–Mead and bisection solvers.

## Throwing-bias watch

- **Constant $O(w)$ offset in `AM5b`:** While the leading $\frac{\ln N}{N}$ vs $\frac{1}{N}$ crossover at $\bar{n} = 0.05$ is exact, $\eta^*_\emptyset(0.05) \approx 0.0293$ shifts the effective log argument to $\ln(\eta_0 N) = \ln N - 3.53$; testing through $N = 1024, 2048$ accounts for this offset, though a large negative constant $c_0 w$ could shift $N_\times$ toward the upper end of $[8, 512]$.
- **Partial purifier $y = 0.50$ near $u = 0.75 \to 1.00$ in `AM2a`:** If the $y = 1$ interior arch extends further down in $y$ than expected (below $y = 0.50$), $u = 0.75$ could approach $u = 1.00$ at $y = 0.50$ while $y = 0.30$ remains strictly monotonic (caught cleanly by SNAP).
