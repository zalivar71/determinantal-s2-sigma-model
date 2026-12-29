# Study LXXVIII

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. Local notation, section and equation numbers belong to this study. Verify the action and the exterior in each argument. The common starting point is [A–C](../base/CORE.md). References to original tables and computations describe the source edition. A missing line is marked below.

## 1. Action, Field Kinematics, Symbol Conventions, and Verification Architecture

All dynamical, variational, spectral, and topological results in this monograph refer strictly to the unmodified, potential-free determinantal $`S^2`$ sigma-model action on four-dimensional Minkowski spacetime $`\mathbb{R}^{1,3}`$ (flat signature $`-+++`$, $`c = 1`$) with fixed dimensionless parameter $`\alpha \ge 0`$:

```math
\mathcal{L}_\alpha(N, \partial N) = F_\alpha(1) - F_\alpha(D), \qquad F_\alpha(D) = \frac{\sqrt{D} + \alpha D}{1 + 2\alpha} = l_\alpha\sqrt{D} + \beta D, \qquad l_\alpha = \frac{1}{1 + 2\alpha}, \qquad \beta = \alpha l_\alpha \in \bigl[0, \tfrac{1}{2}\bigr),
```

where $`N : \mathbb{R}^{1,3} \to S^2 \subset \mathbb{R}^3`$ is a smooth unit-vector field ($`\lvert N\rvert = 1`$) and the tangent-plane determinant on $`T_N S^2`$ is

```math
C = I + \sum_{i=1}^3 N_i N_i^{\mathsf{T}} - N_t N_t^{\mathsf{T}} = G_0 - N_t N_t^{\mathsf{T}}, \qquad D = \det_{\tan}(C) = -\det\bigl(\eta + dN^{\mathsf{T}} dN\bigr) > 0.
```

Setting $`f_D(D) = 2 F'_\alpha(D) = l_\alpha/\sqrt{D} + 2\beta`$ and $`M = f_D(D)\,\mathrm{adj}(C)`$, the canonical momentum, energy density, momentum / energy-flux density, spatial stress tensor, and Noether $`SO(3)`$ charge and spatial current are

```math
\Pi = M N_t, \qquad e = \Pi \cdot N_t - \mathcal{L}_\alpha, \qquad S_i = -\Pi \cdot N_i, \qquad T_{ij} = N_i \cdot M N_j + \mathcal{L}_\alpha \delta_{ij}, \qquad \mathbf{q} = N \times \Pi, \qquad \mathbf{j}_i = -N \times M N_i.
```

The Euler–Lagrange equation is the $`T_N S^2`$-projection of $`\partial_t \Pi - \partial_i(M N_i) = 0`$, giving exact local conservation laws $`\partial_t e + \partial_i S_i = 0`$, $`\partial_t S_j + \partial_i T_{ij} = 0`$, and $`\partial_t \mathbf{q} + \partial_i \mathbf{j}_i = 0`$. Relative to the uniform equatorial rotor of rate $`a \in (-1, 1)`$ ($`s = \sqrt{1 - a^2}`$, $`b = s^2`$), the reduced work density and work flux are $`w = e - e_\infty - a(q_3 - q_{3\infty})`$ and $`F_i = S_i - a j_{3i}`$, obeying $`\partial_t w + \partial_i F_i = 0`$. On $`D > 0`$, $`\mathcal{L}_\alpha`$ is strictly convex in $`N_t`$, making $`N_t \mapsto \Pi`$ a global diffeomorphism for every finite $`\alpha \ge 0`$.

To prevent any symbol collision across Sections 1–6, every section-local quantity carries an explicit disambiguated symbol:
- **Global:** $`l_\alpha = (1 + 2\alpha)^{-1}`$, $`\beta = \alpha l_\alpha`$, $`a \in (-1, 1)`$, $`s = \sqrt{1 - a^2}`$, $`b = s^2`$, $`w = e - e_\infty - a(q_3 - q_{3\infty})`$, $`F = S - a j_3`$.
- **Section 2 (Package 290, $`\alpha = 0`$):** rescaled breather coordinates $`T = a t`$, $`X = a x/s`$, $`Y = a x_\perp/s`$, $`0 < a, k < 1`$, $`\omega = \sqrt{1 - k^2}`$, $`P = 2\pi/\omega`$, $`\beta_a = a^2/(1 - a^2)`$ (distinct from action parameter $`\beta = \alpha l_\alpha`$), slow graph $`c = C(\varepsilon Y)`$, $`h = \nabla_Y c`$, $`H = c''`$, $`l = \Delta c`$, normalized work density $`p = \frac{ks}{4a^2} w`$, flux $`f = \frac{k}{4a^2} F = \frac{ks}{4a^2}(F/s)`$, column mass $`M = \int p\,dX`$, center $`m = \int X p\,dX/M`$, intrinsic normal-tube work density $`U`$, cycle transport coefficient $`B_n = n^2 B_1`$, center-shift coefficient $`\Lambda_n`$, 1D projected coefficient $`C(T)`$, moving threshold $`k_*(T)`$.
- **Section 3 (Package 291, $`\alpha = 0`$):** isolated odd bend $`c(Y) = \delta (Y/\sigma)\exp[-(Y/\sigma)^2/2]`$ ($`\delta = 0.8`$, $`\sigma \in \{4, 5\}`$), window fluxes $`A`$ (ends) and $`L`$ (long sides), intrinsic normal ratios $`t_2/\mathrm{ctrl}, t_3/\mathrm{ctrl}`$, even width-modulation probe $`k(Y) = k/(1 + \eta\cos m Y)`$ ($`m = 0.8`$), shifted laboratory energy $`e_1 = 1 + e`$, $`\rho = e_1 - 1/s`$, first moment $`V(t) = \int x S_x\,dx\,dy`$, tilted-breather traction $`\mathbf{t} = -4 a r(h, 1)`$ ($`r = K/\sqrt{1 + h^2}`$).
- **Section 4 (Package 292, all $`\alpha \ge 0`$ for causal bound, $`\alpha = 0`$ for layer dynamics):** transverse determinant $`H = \det(I + (d_\perp N)^{\mathsf{T}} d_\perp N)`$, causal gap $`G = \lvert Y_2 - Y_1\rvert - (T_2 - T_1)/s - 2 b`$, smooth overlap cap $`B_{\mathrm{common}}`$, 1D cumulative work label $`\lambda(t, y) = \int_0^y m(t, r)\,dr`$, moving-window checkpoint observables $`(W_R, E_R, q_R = a\Delta Q_3, g_R = \lvert P_y\rvert - \lvert E\rvert)`$ for $`R \in \{4, 7\}`$, early-onset column integrals $`(A, K, K_c)`$ and diffeomorphism pair $`X_\pm(R, Y)`$.
- **Section 5 (Package 293, $`\alpha = 0`$ finite-amplitude & all $`\alpha \ge 0`$ small-amplitude):** rescaled factor $`m_\alpha = 1 + 2\alpha`$, $`\ell = 2\alpha`$, $`B = s^{-1} + \ell`$, $`K = s^{-3} + \ell`$, $`c = \sqrt{B/K}`$, $`r = \sqrt{B K}`$; conformal graph coordinates $`(t, \sigma)`$ ($`\sigma_x = h, \sigma_t = -p`$, $`A = (1+p)/h, B_{\mathrm{ch}} = (1-p)/h`$), front charges $`Q_R, Q_L`$, compensating interior $`Q_{\mathrm{mid}}, W_{\mathrm{mid}}`$, latitude loop parameters $`(C, r_{\mathrm{eq}}, R_{\mathrm{lat}}, L, o)`$; equatorial cubic coefficient $`C(s, \alpha)`$ and slope $`\lambda'_R`$; 3D stress-energy remainder $`S = \tau_{ee} - c^2\rho`$, $`D_e = L/(a^2 + b L)`$, radial-dipole data $`(F, g = \partial_{d_0}(\Delta + \lambda) F)`$, slow-part vs. full half-space charges $`Q_{+,\mathrm{slow}}, Q_+^\infty`$.

Throughout this monograph, three epistemic tiers are strictly separated:
- **Tier I (Exact Continuum Theorems, Theorems 2.1–5.2):** Every full-cycle transport law, moving threshold curve, open-line center-shift asymptotic, open-support Lipschitz obstruction, virial/tension obstruction, general $`\alpha \ge 0`$ causal work-flux inequality, work-label renewal law, missing-budget bound, equal-budget opposite-onset theorem, finite-amplitude $`\alpha = 0`$ neutral-start front-splitting theorem, equatorial $`\alpha > 0`$ cubic splitting law, and 3D directional sign and scale-inversion theorem is derived strictly inside unmodified $`\mathcal{L}_\alpha`$ with complete hypotheses and explicit limit orders.
> [Line omitted in this extract.]
- **Tier III (Exclusions, Negative Controls, and `OPEN` Ledger, Section 6 & Table 17):** Every rejected hypothesis, limit-order caveat, coordinate/window artifact, and all `15` open dynamical problems across Packages 290–293 are recorded transparently with verified `packet_290..293/OPEN.md` archive paths inside `PAPER_LXXVIII_PRIMARY_INPUTS.zip`.

---

<a id="p290"></a>
## 2. Full-Cycle Curvature Transport, Moving Projection Threshold, and Center-Shift Asymptotics (Package 290)

### Tier I — Exact Continuum Results

**Theorem 2.1 (Full-Cycle Transverse Curvature Work Law and Intrinsic Normal Measure at $`\alpha = 0`$):**
*Fix $`\alpha = 0`$, $`0 < a, k < 1`$, $`s^2 = 1 - a^2`$, $`\omega^2 = 1 - k^2`$, and $`P = 2\pi/\omega`$. In rescaled breather coordinates $`T = a t`$, $`X = a x/s`$, $`Y = a x_\perp/s`$ (one or two transverse axes), launch the free unmodified $`\mathcal{L}_0`$ evolution from the exact flat return slice $`N(0) = \mathbf{e}_1`$ with shifted velocity angle $`f_{\mathrm{init}}(X, Y) = 4\arctan\exp\bigl(k(X - c)\bigr)`$, where $`c = C(\varepsilon Y)`$ for a fixed smooth periodic function $`C`$ of arbitrary fixed height ($`h = \nabla_Y c`$, $`H = c''`$, $`l = \Delta c`$). Set $`p = \frac{ks}{4a^2} w`$, $`f = \frac{k}{4a^2} F = \frac{ks}{4a^2}(F/s)`$ ($`p_T + \mathrm{div}\,f = 0`$), projected column work $`M = \int p\,dX`$, work center $`m = \int X p\,dX / M`$, and intrinsic normal-tube work density $`U(T, Y) = d\int_{\lvert x\rvert < R_\varepsilon/d} p(T, m + x, Y - \mathbf{g}_m x)\det(I - x K)\,dx`$ ($`\mathbf{g}_m = \nabla m`$, $`d = \sqrt{1 + \lvert \mathbf{g}_m\rvert^2}`$, $`K = (I + \mathbf{g}_m \mathbf{g}_m^{\mathsf{T}})^{-1} m''`$, $`R_\varepsilon = \varepsilon^{-1/2}`$, injective normals for small $`\varepsilon`$). Then for every **fixed** integer cycle count $`n \ge 1`$ as $`\varepsilon \to 0`$ (with $`t_n = n P`$):*

1. *(Exact stroboscopic transport law.) Define the strictly positive cycle transport constant*

```math
B_n = \frac{k^3}{16\omega^2} J_+\, t_n^2 = n^2 B_1 > 0, \qquad J_+ = \frac{1}{P}\int_0^P\!\!\int_{\mathbb{R}} Y_0^{\mathsf{T}} R Y_0\,dX\,dT = \frac{2}{k}\int_{-1}^1\left[\frac{(1 - \tau^2)(2 + u_*)}{s^2(1 + u_*)^{3/2}} + \frac{\tau^2}{\sqrt{1 + u_*}}\right]d\tau > 0,
```

   *where $`Y_0 = N_{0T} - \mathbf{e}_3 \times N_0`$, $`R = \mathrm{diag}(s^{-2}, 1)`$ in the flat breather frame, and $`u_* = k^2(1 - \tau^2)/\omega^2`$. Expanding $`N = N_0(T, r; k) + \lvert h\rvert^2 A + l V + O_T(\varepsilon^4)`$ ($`r = X - c`$, $`A = (k\partial_k N_0 - r\partial_r N_0)/2`$, $`Z = \partial_r N_0`$, linearized tangent operator $`\mathsf{L}_0 V = -R Z`$ with zero initial data) and using $`D \ge s^2`$ on the flat carrier gives smooth evolution on $`[0, t_n]`$ for small $`\varepsilon`$, transverse flux $`\int f_Y\,dX = -h l\int f_V\,dr - \frac{k}{4}\nabla\lvert h\rvert^2\int Y_0^{\mathsf{T}} R A\,dr + O_T(\varepsilon^5)`$, and at every full return $`t_n = n P`$:*

```math
m(t_n) = c + \Lambda_n l + O_n(\varepsilon^4), \qquad M(t_n) - 1 = \Lambda_n\,\mathrm{div}(h l) - B_n\Delta\lvert h\rvert^2 + O_n(\varepsilon^6), \qquad U(t_n) - U(0) = \Lambda_n l^2 - B_n\Delta\lvert h\rvert^2 + O_n(\varepsilon^6),
```

   *where $`\Lambda_n = \Lambda(t_n) = \int r p_V(t_n, r)\,dr`$, the second-moment discrepancy $`\mu_2(T) - \mu_2(0)`$ cancels at full cycles, and the global intrinsic area increment $`-\Lambda_n\langle l^2\rangle + O_n(\varepsilon^6)`$ balances the integral of $`U(t_n) - U(0)`$ exactly.*
2. *(Opposite node and saddle signs independent of $`\Lambda_n`$.) Whenever $`l = 0`$, the unknown center-shift term $`\Lambda_n l^2`$ drops identically from $`U(t_n) - U(0)`$. In particular, at the node of a 1D cosine $`c = -\delta\cos(\varepsilon Y)`$, $`U(t_n) - U(0) = +2 B_n \delta^2 \varepsilon^4 + O_n(\varepsilon^6) > 0`$ already at $`n = 1`$ for **every** $`k \in (0, 1)`$ (including $`k = 1/3`$). At the origin of a 2D saddle $`c = \delta\bigl(\cos(\varepsilon Y_1) - \cos(\varepsilon Y_2)\bigr)`$ ($`l = 0, h = 0`$), $`U(t_n) - U(0) = M(t_n) - 1 = -4 B_n \delta^2 \varepsilon^4 + O_n(\varepsilon^6) < 0`$ (and generally $`-2 B_n\,\mathrm{tr}\,H^2`$ at any point with $`l = 0, h = 0`$). For arbitrary fixed $`T > 0`$ before return,*

```math
U(T) - U(0) = \Lambda(T) l^2 - \left[B(T) + \frac{\mu_2(T) - \mu_2(0)}{4}\right]\Delta\lvert h\rvert^2 + O_T(\varepsilon^6),
```

   *whose node coefficient begins as $`+T^2/4 + O(T^4)`$ purely from geometric straightening, with no $`k = 1/3`$ zero.*

**Theorem 2.2 (Moving Projection Threshold $`k_*(T)`$ and Open-Line Center-Shift Sign Reversal):**
*Under the hypotheses of Theorem 2.1 in one transverse coordinate $`Y`$, write $`M(T) - 1 = C(T)\,\partial_Y^2(h^2) + O_T(\varepsilon^6)`$ with $`C(T) = \Lambda(T)/2 - (\mu_2(T) - \mu_2(0))/4 - B(T)`$ and $`\beta_a = a^2/(1 - a^2) > 0`$. Then:*

1. *(Exact eighth-order series and moving zero curve.) Taking $`\varepsilon \to 0`$ **before** expanding in $`T`$, exact rational iteration of the full $`\mathcal{L}_0`$ PDE gives*

```math
C(T) = \frac{k^2(9 k^2 - 1)}{135} T^6 + \frac{k^2}{4725}\bigl[5 - 131 k^2 - 255 k^4 + \beta_a k^2(36 k^2 - 5)\bigr] T^8 + O(T^{10}).
```

   *At $`k = 1/3`$, the $`T^6`$ coefficient vanishes while the $`T^8`$ coefficient equals $`-49/164025 - \beta_a/382725 < 0`$ strictly for every $`a \in (0, 1)`$. By the implicit function theorem applied to the even function $`C(T)/T^6`$, the unique local projection threshold curve near $`(k, T) = (1/3, 0)`$ shifts strictly upward as*

```math
k_*(T) = \frac{1}{3} + \left(\frac{49}{810} + \frac{\beta_a}{1890}\right) T^2 + O(T^4),
```

   *so at $`k = 1/3`$ projected column work already increases at the cosine node for small positive $`T`$ (this is a local curve for the slow-bend coefficient; subsequent crossings are not excluded).*
2. *(Open-line large $`n`$ asymptotics of the fixed $`n`$ coefficient.) On the open $`X`$-line, stroboscopic Duhamel iteration of $`\mathsf{L}_0 V = -R Z`$ yields $`b_\gamma = -P k^2`$, $`\gamma_n = n b_\gamma`$, uniformly locally bounded acoustic plateau compensation on $`[-P, P]`$, and hence*

```math
\Lambda_n = -\frac{k^2 t_n^2}{2} + O_{a,k}(n), \qquad C_n = \frac{\Lambda_n}{2} - B_n = -t_n^2\left(\frac{k^2}{4} + \frac{k^3 J_+}{16\omega^2}\right) + O_{a,k}(n) < 0 \quad (n \text{ sufficiently large}).
```

   *Because $`\Lambda(T) = +T^2/2 + O(T^4)`$ initially and $`C(T) > 0`$ at small $`T`$ whenever $`k > 1/3`$, for every fixed $`k > 1/3`$ and sufficiently large fixed $`n`$ there exists $`\varepsilon_0(n) > 0`$ such that for $`0 < \varepsilon < \varepsilon_0(n)`$ both the center displacement and the projected node-vs-peak redistribution **change sign** between early time and $`t_n = n P`$. The limit order ($`\varepsilon \to 0`$ first, then $`n`$ large) is essential: the $`n^2`$ coefficient growth does **not** prove unbounded nonlinear growth, saturation time, or permanent capture at fixed finite $`\varepsilon`$ (and does not cover $`\alpha > 0`$, where flat-layer return requires a separate check).*

### Tier II — Primary-JSON Verified Numerical Certificates (Tables 1–3)

*Table 1. Direct full-current Gauss quadrature of $`B_1, B_2`$ ($`N = 40`$ nodes per half-period and per $`b \in [-1, 1]`$) versus independent scalar integral $`B_1(J_+)`$ of Theorem 2.1(1), together with exact rational $`T^6`$ and $`T^8`$ coefficients of Theorem 2.2(1) (`packet_290/raw/control.json`, all `4` parameter pairs). Across all `4` cases and both $`n \in \{1, 2\}`$, relative errors satisfy $`\le 1.022 \times 10^{-14}`$ ($`N = 20`$) and $`\le 1.222 \times 10^{-14}`$ ($`N = 40`$), unitarity/conformal residuals satisfy $`\le 2.665 \times 10^{-15}`$, and $`\min D \ge s^2`$.*

| $`a`$ | $`k`$ | $`B_1`$ ($`N=40`$) | $`B_2`$ ($`N=40`$) | $`B_1`$ (via $`J_+`$) | Rel. Err. ($`N=20`$) | Rel. Err. ($`N=40`$) | $`\min D`$ ($`N=40`$) | Exact $`T^6`$ Coeff. | Exact $`T^8`$ Coeff. |
|---|---|---|---|---|---|---|---|---|---|
| `2/5` | `1/4` | `1.28911104` | `5.156444159` | `1.28911104` | `2.22045e-16` | `4.44089e-16` | `0.8400000023` | `-7/34560` | `-22667/406425600` |
| `2/5` | `1/3` | `2.458022968` | `9.832091874` | `2.458022968` | `4.44089e-16` | `8.88178e-16` | `0.8400000043` | `0` | `-481/1607445` |
| `2/5` | `3/5` | `12.36228765` | `49.44915058` | `12.36228765` | `1.02141e-14` | `1.22125e-14` | `0.8400000194` | `56/9375` | `-326647/57421875` |
| `3/5` | `1/3` | `3.085014055` | `12.34005622` | `3.085014055` | `8.88178e-16` | `8.88178e-16` | `0.6400000097` | `0` | `-1103/3674160` |

*Table 2. All `7` non-zero exact rational monomials of the 1D projected slow-bend coefficient $`C(T)`$ through $`O(T^8)`$ (`packet_290/raw/control.json`, key `symbolic`), originally cross-checked at all `4` rational $`(a, k)`$ pairs by the primary package determinant-inversion jet generator (`science/jet.py`, omitted from the curated ZIP and itemized in `manifest.json`) and independently re-verified by `verify_paper_lxxviii.py`.*

| Order $`T^p`$ | $`\beta_a^q`$ | $`k^r`$ | Exact Rational Coeff. |
|---|---|---|---|
| `6` | `0` | `2` | `-1/135` |
| `6` | `0` | `4` | `1/15` |
| `8` | `0` | `2` | `1/945` |
| `8` | `0` | `4` | `-131/4725` |
| `8` | `0` | `6` | `-17/315` |
| `8` | `1` | `4` | `-1/945` |
| `8` | `1` | `6` | `4/525` |

*Table 3. Intrinsic normal-measure geometry benchmark on $`C(y_1, y_2) = \cos y_1 + \cos y_2`$ (`packet_290/raw/control.json`, key `normal`, all `12` rows, integration radius `11`, Gaussian unit variance). Normalized residuals $`\lvert U_{\mathrm{num}} - U_{\mathrm{pred}}\rvert / \varepsilon^6 \le 2.036`$ confirm the exact $`O(\varepsilon^6)`$ formula $`U = M/d + \mu_2\det H + O(\varepsilon^6)`$, while at the saddle $`(0, \pi)`$ omitting the curvature Jacobian leaves an $`O(\varepsilon^4)`$ discrepancy $`(U_{\mathrm{flat}} - U_{\mathrm{num}})/\varepsilon^4 \approx 1.00087 > 1/2`$ at $`\varepsilon = 1/48`$. This tests the geometric observable on a prescribed density rather than a PDE run.*

| Point | $`\varepsilon`$ | $`U_{\mathrm{num}}`$ | $`U_{\mathrm{flat}}`$ | $`U_{\mathrm{pred}}`$ | $`\lvert U_{\mathrm{num}} - U_{\mathrm{pred}}\rvert / \varepsilon^6`$ | $`(U_{\mathrm{flat}} - U_{\mathrm{num}}) / \varepsilon^4`$ |
|---|---|---|---|---|---|---|
| cup/peak `(0, 0)` | `1/12` | `1.000241808` | `1.000192901` | `1.000241127` | `2.03511` | `-1.01413` |
| cup/peak `(0, 0)` | `1/24` | `1.000015081` | `1.000012056` | `1.00001507` | `2.0087` | `-1.00349` |
| cup/peak `(0, 0)` | `1/48` | `1.000000942` | `1.000000754` | `1.000000942` | `2.0021` | `-1.00087` |
| saddle `(0, pi)` | `1/12` | `1.000143994` | `1.000192901` | `1.000144676` | `2.03511` | `1.01413` |
| saddle `(0, pi)` | `1/24` | `1.000009032` | `1.000012056` | `1.000009042` | `2.00871` | `1.00349` |
| saddle `(0, pi)` | `1/48` | `1.000000565` | `1.000000754` | `1.000000565` | `2.00224` | `1.00087` |
| two nodes `(pi/2, pi/2)` | `1/12` | `0.9928410651` | `0.9928410651` | `0.9928407191` | `1.03315` | `0` |
| two nodes `(pi/2, pi/2)` | `1/24` | `0.9982503648` | `0.9982503648` | `0.9982503595` | `1.00858` | `0` |
| two nodes `(pi/2, pi/2)` | `1/48` | `0.9995651251` | `0.9995651251` | `0.999565125` | `1.00209` | `0` |
| mixed `(pi/4, pi/3)` | `1/12` | `0.9955965067` | `0.9955801966` | `0.9955971057` | `1.78871` | `-0.338207` |
| mixed `(pi/4, pi/3)` | `1/24` | `0.9989109804` | `0.9989099262` | `0.9989109897` | `1.76194` | `-0.349783` |
| mixed `(pi/4, pi/3)` | `1/48` | `0.9997284858` | `0.9997284193` | `0.9997284859` | `1.75503` | `-0.352615` |

---

<a id="p291"></a>
## 3. Isolated-Bend Work Reversal, Even Width Amplification, and Virial/Tension Obstructions (Package 291)

### Tier I — Exact Continuum Results

**Theorem 3.1 (Open-Support Inversion Symmetry, No-Uniform-Lipschitz-Stability Obstruction, and Even-Sector Width Coupling at $`\alpha = 0`$):**
*Fix $`\alpha = 0`$, $`0 < a, k < 1`$, one active transverse coordinate $`Y`$ (homogeneous in the second transverse coordinate), and compactly truncated odd-bend initial data $`f_{\mathrm{init}}(X, Y) = 4\arctan\exp\bigl(k(X - c(Y))\bigr)`$ ($`c(-Y) = -c(Y)`$, $`c'(0) \neq 0`$) on the flat return slice $`N(0) = \mathbf{e}_1`$. Then:*

1. *(Exact zero-budget parity and inversion lock.) At $`T = 0`$, shifting $`X \mapsto X - c(Y)`$ on each column preserves the subtracted integrals $`\Delta E, \Delta P, \Delta \mathbf{Q}, \Delta W`$ identically ($`= 0`$). Smooth evolution preserves the combined inversion $`(X, Y, N_3) \mapsto (-X, -Y, -N_3)`$, locking the $`Y = 0`$ work center at $`X = 0`$ and requiring any outward-migrating maximum to have a mirror partner; any central excess $`\int_{-b}^b (M - 1)\,dY = -2\int_0^T J(t, b)\,dt`$ requires a compensating exterior deficit.*
2. *(Exclusion of uniform-in-time Lipschitz stability on the full open support.) Suppose a smooth core matches the flat breather identically outside a bounded $`Y`$-interval and evolves smoothly for all $`T \ge 0`$. Then **no** uniform-in-time Lipschitz stability bound can hold for the full open map, even restricted to perturbations preserving all exact relative integrals $`(E, P, \mathbf{Q})`$ and even when measured by a spatially local norm taking the supremum over $`Y`$. Indeed, inserting at a return slice a distant smooth cosine plateau of amplitude $`\delta`$ and admissible unstable wavenumber $`m > 0`$ (width $`2(n P/s + R)`$, placed outside the causal cone of the core) preserves $`(E, P, \mathbf{Q})`$ identically, costs $`\le C\lvert\delta\rvert\sqrt{1 + n}`$ in any fixed Sobolev norm, yet exhibits an exponentially growing odd-sector derivative along a subsequence of cycles as $`\delta \to 0`$. This excludes uniform control of the **entire** open support; it does **not** prove decay of a localized core at a fixed site and does **not** apply on a fixed finite transverse torus.*
3. *(Parity separation and quadratic even-sector entry.) Under $`(X, N_3) \mapsto (-X, -N_3)`$, an odd shift amplitude $`\delta`$ changes sign while $`M`$ and $`J`$ are invariant, forbidding any linear $`O(\delta)`$ response of $`M`$ on the flat breather. By contrast, modulating width directly via $`k(Y) = k/(1 + \eta\cos m Y)`$ preserves $`X`$-parity and exact $`(E, P, \mathbf{Q})`$ with $`M(0, Y) = 1 + \eta\cos m Y`$. An isolated odd bend $`c(Y) = \delta(Y/\sigma)e^{-Y^2/(2\sigma^2)}`$ enters this even column observable quadratically at $`O(T^6)`$ through the strictly positive slope-squared Fourier spectrum $`\widehat{(c')^2}(m) > 0`$ across **all** $`m \neq 0`$ (making $`[\widehat{M - 1}(m)]_{T^6}`$ non-zero for all $`m \neq 0`$ whenever $`k \neq 1/3`$, and strictly negative for $`k > 1/3`$):*

```math
\bigl[\widehat{M - 1}(m)\bigr]_{T^6} = -\frac{k^2(9 k^2 - 1)}{135}\, m^2 \widehat{(c')^2}(m), \qquad \widehat{(c')^2}(m) = \frac{\delta^2\sqrt{\pi}}{\sigma} e^{-q^2/4}\,\frac{(q^2 - 2)^2 + 8}{16} > 0 \quad (q = m\sigma).
```

**Theorem 3.2 (Exact Virial Energy-Flux Requirement and Dual-Tension Obstruction for Free Remnants at $`\alpha = 0`$):**
*Fix $`\alpha = 0`$ in physical coordinates $`(x, y, t)`$ (homogeneous in $`z`$). Set $`e_1 = 1 + e > 0`$, $`\rho = e_1 - 1/s`$, and subtract the flat breather in the same phase ($`e_{1,\mathrm{flat}} = 1/s`$, $`S_{\mathrm{flat}} = 0`$, $`T_{xx,\mathrm{flat}} = 1 - s`$). Then:*

1. *(Pointwise stress-virial identity and mandatory through-thickness energy flux.) Direct inversion of the spatial block $`G_{ij} = \delta_{ij} + N_i \cdot N_j`$ yields $`T_{ij} = \delta_{ij} - (\mathrm{adj}\,G)_{ij}/e_1 + S_i S_j/e_1`$, and hence the exact pointwise identity*

```math
s^2 \rho - \delta T_{xx} = \frac{(s e_1 - 1)^2 + \lvert N_y\rvert^2 - S_x^2}{e_1}
```

   *(with $`\lvert N_y\rvert^2`$ augmented by $`\lvert N_z\rvert^2 + \lvert N_y \times N_z\rvert^2`$ when two transverse axes are active). Integrating $`V(t) = \int x S_x\,dx\,dy`$ yields $`V(t) - V(0) = s^2 \mathcal{E} t - \int_0^t\!\!\int [(s e_1 - 1)^2 + \lvert N_y\rvert^2 - S_x^2]/e_1\,dx\,dy\,dt'`$ whenever boundary terms vanish and $`\mathcal{E} = \int \rho\,dx\,dy`$ is conserved. Consequently, any localized $`y`$-inhomogeneous periodic remnant (or bounded $`V`$ time-averaged remnant) with $`\mathcal{E} \le 0`$ must sustain a strictly non-zero mean-square through-thickness energy flux:*

```math
\left\langle\int \frac{S_x^2}{e_1}\right\rangle = \left\langle\int \frac{(s e_1 - 1)^2 + \lvert N_y\rvert^2}{e_1}\right\rangle - s^2\mathcal{E} > 0.
```

   *(Conditional scope: departing waves can carry non-zero relative laboratory energy $`\mathcal{E}_{\mathrm{out}}`$, including negative values relative to the rotor, so initial neutrality $`\mathcal{E}_{\mathrm{tot}} = 0`$ alone does not automatically enforce $`\mathcal{E}_{\mathrm{core}} = 0`$.)*
2. *(Dual-tension obstruction against stationary tilted-layer reassembly.) Under periodic or bounded-boundary time averaging matching the flat support at infinity, the flat-breather-subtracted traction vanishes ($`\langle\int \delta T_{iy}\,dx\rangle = (0, 0)`$), so the rotor-subtracted end traction matches the flat support value $`\langle\int (T_{iy} - T_{iy,\mathrm{rotor}})\,dx\rangle = (0, -4 a k)`$ ($`i = x, y`$). A single exact affine tilted breather with normal parameter $`K`$ and slope $`h`$ ($`A = \sqrt{1 + h^2}`$, $`r = K/A`$) carries rotor-subtracted average end traction and projected work*

```math
\mathbf{t} = -4 a\,r(h, 1), \qquad W = \frac{4 a}{r}, \qquad r = \frac{K}{\sqrt{1 + h^2}}.
```

   *Matching **both** components of $`(0, -4 a k)`$ forces $`h = 0, K = k`$ and unchanged work $`W = W_{\mathrm{flat}} = 4 a/k`$: a single re-tuned or tilted layer cannot equilibrate on the original support (checking normal pressure alone misses the tangential shear component $`-4 a r h`$). For $`m`$ additively separated tilted layers matching the same traction ($`\sum r_j = k`$, $`\sum r_j h_j = 0`$), Cauchy–Schwarz forces*

```math
W = 4 a \sum_{j=1}^m r_j^{-1} \ge m^2 W_{\mathrm{flat}}
```

   *($`\ge 4 W_{\mathrm{flat}}`$ for $`m = 2`$), which under zero total relative work excess and non-negative $`w \ge 0`$ requires a compensating exterior deficit of projected length at least $`(m^2 - 1) d`$ for any insertion of length $`d`$. Neither obstruction excludes general nonlinear dynamic redistribution or overlapping-layer stresses.*

### Tier II — Primary-JSON Verified Numerical Certificates (Tables 4–8)

*Table 4. Verification of Theorem 3.2(2) tilted-breather rotor-subtracted traction and work quadratures (`packet_291/raw/stress.json`, key `cuts`, all `12` rows at $`n_{\mathrm{GL}} \in \{32, 64\}`$, $`a = 0.4`$, $`K \in \{1/3, 3/5\}`$, $`h \in \{0, 1/2, 1\}`$; columns $`\langle T_{yy}\rangle, \langle T_{xy}\rangle, \langle T_{xx}\rangle`$ denote the rotor-subtracted integrated stresses $`\langle\int (T_{ij} - T_{ij,\mathrm{rotor}})\,dx\rangle`$). Maximum analytical discrepancies across all `4` observables are $`\le 4.441 \times 10^{-15}`$ ($`n_{\mathrm{GL}} = 32`$) and $`\le 8.882 \times 10^{-16}`$ ($`n_{\mathrm{GL}} = 64`$). On the `6` rational tangent jets (`stress.json`, key `tensor`, $`n = -2..3`$), the pointwise stress-virial identity of Theorem 3.2(1) holds with residual $`\le 3.192 \times 10^{-16}`$.*

| $`K`$ | $`h`$ | $`n_{\mathrm{GL}}`$ | $`W`$ | $`\langle T_{yy}\rangle`$ | $`\langle T_{xy}\rangle`$ | $`\langle T_{xx}\rangle`$ | Max Analyt. Err. |
|---|---|---|---|---|---|---|---|
| `1/3` | `0` | `32` | `4.8` | `-0.5333333333` | `0` | `0` | `1.77636e-15` |
| `1/3` | `0` | `64` | `4.8` | `-0.5333333333` | `0` | `0` | `8.88178e-16` |
| `1/3` | `1/2` | `32` | `5.366563146` | `-0.4770278352` | `-0.2385139176` | `-0.1192569588` | `1.77636e-15` |
| `1/3` | `1/2` | `64` | `5.366563146` | `-0.4770278352` | `-0.2385139176` | `-0.1192569588` | `8.88178e-16` |
| `1/3` | `1` | `32` | `6.788225099` | `-0.3771236166` | `-0.3771236166` | `-0.3771236166` | `3.55271e-15` |
| `1/3` | `1` | `64` | `6.788225099` | `-0.3771236166` | `-0.3771236166` | `-0.3771236166` | `8.88178e-16` |
| `3/5` | `0` | `32` | `2.666666667` | `-0.96` | `0` | `0` | `3.10862e-15` |
| `3/5` | `0` | `64` | `2.666666667` | `-0.96` | `0` | `0` | `4.44089e-16` |
| `3/5` | `1/2` | `32` | `2.98142397` | `-0.8586501034` | `-0.4293250517` | `-0.2146625258` | `3.55271e-15` |
| `3/5` | `1/2` | `64` | `2.98142397` | `-0.8586501034` | `-0.4293250517` | `-0.2146625258` | `4.44089e-16` |
| `3/5` | `1` | `32` | `3.771236166` | `-0.6788225099` | `-0.6788225099` | `-0.6788225099` | `4.44089e-15` |
| `3/5` | `1` | `64` | `3.771236166` | `-0.6788225099` | `-0.6788225099` | `-0.6788225099` | `1.11022e-16` |

*Table 5. Global FP64 GPU resolution gates across all `19` runs of Package 291 (`packet_291/raw/release291.json.gz` for `bend5` and `packet_291/raw/probe291.json.gz` for `bend4` and periodic even width `probe`, $`a = 0.4, k = 0.6, \alpha = 0`$). Common cutoff gates ($`D > 0.05`$, sphere/tangent $`< 10^{-3}`$, chords $`\Delta u, \Delta N < 0.35`$, budget drift $`< 10^{-2}`$) hold through $`5.0625 P`$ (`bend5`), $`4.5625 P`$ (`bend4`), and full $`6 P`$ (`probe`). Across all three grid resolutions, the $`Y = 0`$ center-shift error respects inversion symmetry within $`\le 3.899 \times 10^{-13}`$ (`bend5`) and $`\le 3.170 \times 10^{-14}`$ (`bend4`).*

| Run | $`\delta`$ / $`\eta`$ | Grid | $`L`$ | Steps/$`P`$ | Last $`T/P`$ | $`\min D`$ | Drift | Sphere | Tangent | $`\Delta u`$ | $`\Delta N`$ |
|---|---|---|---|---|---|---|---|---|---|---|---|
| `bend5` | `0` | `8` | `104` | `208` | `5.0625` | `0.839997` | `2.76875e-06` | `6.74868e-05` | `1.71663e-06` | `0.149719` | `0.119897` |
| `bend5` | `0.8` | `8` | `104` | `208` | `5.0625` | `0.420545` | `2.36906e-06` | `7.97451e-05` | `3.60263e-06` | `0.30183` | `0.248691` |
| `bend5` | `0` | `10` | `104` | `256` | `5.0625` | `0.839999` | `1.16692e-06` | `2.94278e-05` | `7.48537e-07` | `0.119856` | `0.095947` |
| `bend5` | `0.8` | `10` | `104` | `256` | `5.0625` | `0.420535` | `1.02515e-06` | `3.4768e-05` | `1.57159e-06` | `0.241796` | `0.199758` |
| `bend5` | `0` | `8` | `116` | `416` | `5.0625` | `0.84` | `1.42715e-07` | `4.22327e-06` | `1.07424e-07` | `0.149719` | `0.119897` |
| `bend5` | `0.8` | `8` | `116` | `416` | `5.0625` | `0.420532` | `1.31081e-07` | `4.9882e-06` | `2.25658e-07` | `0.301873` | `0.248683` |
| `bend4` | `0` | `8` | `66` | `208` | `4.5625` | `0.839998` | `2.10347e-06` | `5.48095e-05` | `1.54891e-06` | `0.149719` | `0.119897` |
| `bend4` | `0.8` | `8` | `66` | `208` | `4.5625` | `0.504257` | `1.77323e-06` | `6.24037e-05` | `2.72331e-06` | `0.289054` | `0.227597` |
| `bend4` | `0` | `10` | `66` | `256` | `4.5625` | `0.839999` | `8.99201e-07` | `2.38999e-05` | `6.75405e-07` | `0.119856` | `0.095947` |
| `bend4` | `0.8` | `10` | `66` | `256` | `4.5625` | `0.503503` | `7.6184e-07` | `2.72162e-05` | `1.18788e-06` | `0.232087` | `0.18308` |
| `bend4` | `0` | `8` | `78` | `416` | `4.5625` | `0.84` | `1.10637e-07` | `3.42995e-06` | `9.69294e-08` | `0.149719` | `0.119897` |
| `bend4` | `0.8` | `8` | `78` | `416` | `4.5625` | `0.504186` | `1.68014e-07` | `3.90396e-06` | `1.70542e-07` | `0.289022` | `0.227592` |
| `probe` | `1e-05` | `8` | `66` | `208` | `6` | `0.825852` | `3.20451e-06` | `9.48599e-05` | `2.01756e-06` | `0.155262` | `0.119991` |
| `probe` | `-1e-05` | `8` | `66` | `208` | `6` | `0.825852` | `3.20451e-06` | `9.48599e-05` | `2.01756e-06` | `0.155262` | `0.119991` |
| `probe` | `2e-05` | `8` | `66` | `208` | `6` | `0.812477` | `3.19166e-06` | `9.49005e-05` | `2.02544e-06` | `0.160284` | `0.120019` |
| `probe` | `1e-05` | `10` | `78` | `256` | `6` | `0.825861` | `1.39854e-06` | `4.13639e-05` | `8.79721e-07` | `0.124293` | `0.0960248` |
| `probe` | `-1e-05` | `10` | `78` | `256` | `6` | `0.825861` | `1.39854e-06` | `4.13639e-05` | `8.79721e-07` | `0.124293` | `0.0960248` |
| `probe` | `2e-05` | `10` | `78` | `256` | `6` | `0.812498` | `1.39296e-06` | `4.13816e-05` | `8.83146e-07` | `0.128311` | `0.0960478` |
| `probe` | `1e-05` | `8` | `78` | `416` | `6` | `0.825867` | `1.91607e-07` | `5.93623e-06` | `1.26243e-07` | `0.155257` | `0.119995` |

*Table 6. Isolated-bend return-slice profiles on grid `10` (`release291.json.gz` for $`\sigma = 5`$ and `probe291.json.gz` for $`\sigma = 4`$, $`T/P \ge 2.5`$). Both preparations exhibit strong central intrinsic-length amplification at $`3.5 P`$ ($`t_3/\mathrm{ctrl} = 1.16701`$ and $`1.28312`$) that reverses to a deficit at $`4 P`$ ($`0.723288`$ and $`0.542321`$). Dashes mark slices past the normal-geometry injectivity gate ($`4.625 P`$ for $`\sigma = 5`$, $`4.25 P`$ for $`\sigma = 4`$), which triggers before the field chord cutoff.*

| $`\sigma`$ | $`T/P`$ | $`\max\lvert C\rvert`$ | $`\Delta M(0)`$ | $`t_2/\mathrm{ctrl}`$ | $`t_3/\mathrm{ctrl}`$ | Ratio Spread | $`\lvert Y_{\mathrm{peak}}\rvert`$ |
|---|---|---|---|---|---|---|---|
| `5` | `2.5` | `0.494398` | `0.0471859` | `1.04597` | `1.04553` | `2.50899e-05` | `0` |
| `5` | `3` | `0.53267` | `-0.0563202` | `0.919068` | `0.930393` | `2.05921e-05` | `3.8` |
| `5` | `3.5` | `0.626983` | `0.162634` | `1.1775` | `1.16701` | `7.52393e-05` | `0` |
| `5` | `4` | `0.651293` | `-0.2388` | `0.693076` | `0.723288` | `7.47601e-05` | `3.7` |
| `5` | `4.5` | `0.964113` | `0.275896` | `1.24684` | `1.26801` | `0.000399623` | `1` |
| `5` | `5` | `1.0565` | `-0.570147` | `—` | `—` | `—` | `—` |
| `4` | `2.5` | `0.407774` | `0.073267` | `1.08058` | `1.0766` | `2.72886e-05` | `0` |
| `4` | `3` | `0.410956` | `-0.117926` | `0.853138` | `0.866991` | `4.31529e-05` | `3.8` |
| `4` | `3.5` | `0.483608` | `0.267793` | `1.30273` | `1.28312` | `0.000109239` | `0` |
| `4` | `4` | `0.491041` | `-0.408449` | `0.506399` | `0.542321` | `8.21942e-05` | `3.2` |
| `4` | `4.5` | `0.759477` | `-0.370622` | `—` | `—` | `—` | `—` |

*Table 7. Comoving central-window ($`b = 3`$, $`R = 6`$, grid `10`) work budgets and boundary fluxes ($`A`$ ends, $`L`$ sides; positive = outflow) for isolated bends $`\sigma = 5`$ and $`\sigma = 4`$ (`release291.json.gz`, `probe291.json.gz`). Maximum **cumulative from-start ($`0..T`$)** $`b = 3`$ balance residuals across all `4` window variants and all `3` grids are $`\le 4.186 \times 10^{-4}`$ ($`\sigma = 5`$, cross-grid work spread $`\le 1.127 \times 10^{-4}`$) and $`\le 6.796 \times 10^{-4}`$ ($`\sigma = 4`$), whereas `Bal. Res.` below lists recomputed **sub-interval** residuals (peaking at $`\le 9.291 \times 10^{-4}`$ on `4..4.5` for $`\sigma = 4`$). For $`\sigma = 5`$, the late excess peaks at $`+0.201309`$ ($`4.6875 P`$) and unloads via end outflow to $`-0.019075`$ ($`-0.008692`$ across all $`X`$) at $`5.0625 P`$; changing $`b`$ from `3` to `7` reverses the sign of $`\Delta W_6`$ at both $`3.5 P`$ and $`4 P`$.*

| $`\sigma`$ | Interval | $`\Delta W_6`$ End | Mean $`\Delta W_6`$ | Ends $`A`$ | Sides $`L`$ | Bal. Res. | $`\Delta W_\infty`$ | $`\Delta W_6(b=7)`$ |
|---|---|---|---|---|---|---|---|---|
| `5` | `3..4` | `-0.0666883` | `0.0189622` | `0.0526541` | `0.000459896` | `-0.000211638` | `-0.0653794` | `0.0259948` |
| `5` | `4..5` | `0.10044` | `0.067595` | `-0.175634` | `0.00834154` | `-0.000163937` | `0.108884` | `0.0409529` |
| `5` | `3..3.5` | `0.0518652` | `-0.00564066` | `-0.0654673` | `0.000158313` | `-8.11162e-05` | `0.0528671` | `-0.0227298` |
| `5` | `3.5..4` | `-0.0666883` | `0.043565` | `0.118121` | `0.000301583` | `-0.000130522` | `-0.0653794` | `0.0259948` |
| `5` | `4..4.5` | `0.149805` | `-0.0469356` | `-0.219114` | `0.0025494` | `-7.11013e-05` | `0.154206` | `-0.0625905` |
| `5` | `4.5..4.75` | `0.199422` | `0.190302` | `-0.0501407` | `0.000652055` | `0.000128315` | `0.203721` | `-0.115272` |
| `5` | `4.75..5` | `0.10044` | `0.17395` | `0.0936204` | `0.00514009` | `-0.00022115` | `0.108884` | `0.0409529` |
| `4` | `3..4` | `-0.106189` | `0.0221636` | `0.0725622` | `0.000914883` | `-0.00055227` | `-0.104732` | `0.0418577` |
| `4` | `3..3.5` | `0.0741631` | `-0.0181526` | `-0.106745` | `0.000301108` | `-0.000120931` | `0.075147` | `-0.0332157` |
| `4` | `3.5..4` | `-0.106189` | `0.0624799` | `0.179307` | `0.000613775` | `-0.000431339` | `-0.104732` | `0.0418577` |
| `4` | `4..4.5` | `0.156536` | `-0.131` | `-0.270346` | `0.00855008` | `0.000929002` | `0.167191` | `-0.02921` |

*Table 8. Periodic $`X`$-even width-modulation probe ($`m = 0.8`$, $`\eta = 10^{-5}`$, grid `10`, `probe291.json.gz`, key `modes`, all `13` half-period return slices $`T/P = 0..6`$). Cosine column amplitude $`M_m`$ amplifies by $`4035.33\times`$ with exact half-period sign alternation; across all `97` saved slices and all `7` probe runs ($`\eta \in \{10^{-5}, -10^{-5}, 2 \times 10^{-5}\}`$, three grids), maximum normalized spread is $`\le 1.011 \times 10^{-2}`$ (`1.011%`) and maximum even-index integral balance error is $`\le 6.318 \times 10^{-5}`$. This certifies finite-interval even-sector amplification without claiming a proven eigenmode or equating it to the isolated-bend dynamics.*

| $`T/P`$ | $`M_m`$ ($`\eta=10^{-5}`$) | $`M_m/\eta`$ | Norm. Spread | Integral Bal. |
|---|---|---|---|---|
| `0` | `1e-05` | `1` | `1.66535e-11` | `0` |
| `0.5` | `-9.61488e-06` | `-0.961488` | `4.79877e-07` | `1.32012e-08` |
| `1` | `1.19943e-05` | `1.19943` | `2.98853e-07` | `-5.07906e-09` |
| `1.5` | `-2.72382e-05` | `-2.72382` | `3.66764e-07` | `2.93126e-08` |
| `2` | `6.86691e-05` | `6.86691` | `3.91899e-06` | `-5.07773e-08` |
| `2.5` | `-0.000157457` | `-15.7457` | `8.44029e-06` | `1.3412e-07` |
| `3` | `0.000344881` | `34.4881` | `1.53858e-05` | `-2.76781e-07` |
| `3.5` | `-0.000756051` | `-75.6051` | `2.54086e-05` | `6.27227e-07` |
| `4` | `0.00167266` | `167.266` | `3.9465e-05` | `-1.36974e-06` |
| `4.5` | `-0.00371134` | `-371.134` | `5.78026e-05` | `3.05645e-06` |
| `5` | `0.00822851` | `822.851` | `0.000148677` | `-6.75564e-06` |
| `5.5` | `-0.0182277` | `-1822.77` | `0.000554288` | `1.49586e-05` |
| `6` | `0.0403533` | `4035.33` | `0.00248587` | `-3.27859e-05` |

---

<a id="p292"></a>
## 4. General $`\alpha \ge 0`$ Causal Work-Flux Bound, Moving-Surplus Label Renewal, and Equal-Budget Opposite Onset (Package 292)

### Tier I — Exact Continuum Results

**Theorem 4.1 (General $`\alpha \ge 0`$ Pointwise Causal Work-Flux Inequality, Causal Strip Separation, and Moving-Surplus Label Renewal):**
*Let $`0 < \lvert a\rvert < 1`$, $`s = \sqrt{1 - a^2}`$, and $`\alpha \ge 0`$. Consider smooth Cauchy data with $`D > 0`$ in 3+1D Minkowski spacetime.*

1. *(Exact pointwise causal work-flux inequality for **every** $`\alpha \ge 0`$.) For any unit spatial direction $`n \in S^2`$, let $`G_\perp = I + (d_\perp N)^{\mathsf{T}} d_\perp N`$ and $`H = \det G_\perp \ge 1`$. Setting $`X = \partial_n N`$, $`G = N_t - X`$, and eliminating transverse spatial axes via the Schur complement $`h = (I + d_\perp N(d_\perp N)^{\mathsf{T}})^{-1} \le I`$, $`D = H d`$ ($`d = A^2 - G^2(1 + X^2) > 0`$, $`A = 1 - G \cdot_h X`$) proves without smallness or background assumptions:*

```math
w + F_n \ge \frac{s(\sqrt{H} - 1) + \alpha s^2(H - 1)}{1 + 2\alpha} \ge 0 \qquad (\forall \alpha \ge 0,\; \forall n \in S^2).
```

   *In particular, $`\lvert F\rvert \le w`$ everywhere, and $`\lvert F\rvert < w`$ strictly whenever $`0 < \lvert a\rvert < 1`$ and $`w > 0`$. At $`\alpha = 0`$ on a flat breather layer ($`m_0 = 4\lvert a\rvert/k`$), any periodic moving-frame profile $`(\xi = y - v t)`$ with $`M(\xi) = \langle\int w\,dx\rangle < m_0`$ obeys the exact dip-depth speed ceiling*

```math
M - \lvert v\rvert\,\lvert M - m_0\rvert \ge s\left\langle\int\bigl(\sqrt{1 + \lvert N_x\rvert^2} - 1\bigr)\,dx\right\rangle \ge 0 \implies \frac{M}{m_0} \ge \frac{\lvert v\rvert}{1 + \lvert v\rvert},
```

   *forbidding a completely depleted slice ($`M = 0`$) from translating at non-zero speed $`v \neq 0`$ without refilling.*
2. *(Causal strip separation and smooth-edge overlap cap at $`\alpha = 0`$.) For two full $`X`$ strips $`\lvert Y - Y_i\rvert \le b`$ at rescaled times $`T_1 < T_2`$, define the causal gap*

```math
G = \lvert Y_2 - Y_1\rvert - \frac{T_2 - T_1}{s} - 2 b.
```

   *Whenever $`G > 0`$, **no** fraction of full reduced work $`w \ge 0`$ from the first strip can reach the second along $`F`$, and two smooth $`\mathcal{L}_0`$ solutions agreeing outside the first strip at $`T_1`$ coincide inside the second at $`T_2`$. For smooth tanh-weighted windows of transition width $`h_w`$, the one-sided outer-tail overlap along admissible paths is bounded by $`B_{\mathrm{common}} \le \frac{1}{2} h_w(M_1 + M_2)\log(1 + e^{-G/h_w})`$ plus the exponential tail outside the saved aperture.*
3. *(Exact 1D cumulative work-label renewal and 2D shear lower bound at $`\alpha = 0`$.) For inversion-symmetric data with $`m(t, y) = \int w\,dx`$, $`j(t, y) = \int F_y\,dx`$, define the monotone work-label coordinate $`\lambda(t, y) = \int_0^y m(t, r)\,dr`$ ($`\lambda_y = m, \lambda_t = -j`$). Along any periodic travelling surplus of speed $`v`$ and period $`\tau > 0`$ matching the flat support density $`m_0 = 4\lvert a\rvert/k`$ at infinity,*

```math
\lambda(t + \tau, y + v\tau) - \lambda(t, y) = m_0 v \tau.
```

   *Thus every comoving strip boundary transmits full work $`-m_0 v\tau`$ per cycle (even at zero net surplus flux), leaving at most $`[B - n m_0\lvert v\rvert\tau]_+`$ of an initial 1D label measure $`B`$ after $`n`$ cycles; retaining a smooth $`w > 0`$ 2D flow line inside the moving strip over $`n`$ cycles requires through-thickness velocity shear satisfying $`\int m\lvert F_y/w - j/m\rvert\,dt \ge [n m_0\lvert v\rvert\tau - B]_+`$. Label renewal distinguishes form persistence from 1D material retention without ruling out a self-sustaining travelling wave.*

**Theorem 4.2 (Half-Plane Neutrality, Missing-Budget Momentum Bound, Rigid Equatorial Free Wave, and Equal-Budget Opposite Early Transport at $`\alpha = 0`$):**
*Fix $`\alpha = 0`$, $`0 < a < 1`$, $`s = \sqrt{1 - a^2}`$, and one active transverse coordinate $`y`$:*

1. *(Half-plane neutrality and missing-budget bound.) Under the odd-bend or even-width inversion symmetry $`(x, y, N_3) \mapsto (-x, -y, -N_3)`$, the subtracted densities $`\rho = \delta e`$, $`a\delta q_3`$, and $`d = \rho - a\delta q_3`$ are even while their spatial currents are odd, so the $`x`$-integrals of the normal fluxes of energy, axial charge, and work vanish on $`y = 0`$ at every smooth time; assuming integrability, vanishing fluxes at spatial infinity, zero initial half-plane budgets (and for the even-width probe, removal of the mean work change in the initial data), the subtracted energy, axial-charge, and work integrals remain zero on **each** half-plane $`y > 0`$ and $`y < 0`$ separately at every finite smooth time, and mirror windows carry identical $`a\Delta Q_3`$ and opposite $`P_y`$. Any positive moving surplus $`D_+ > 0`$ on a half-plane therefore requires a compensating support deficit of projected length at least $`D_+/(4a/k)`$ on that same half-plane (two positive mirror remnants plus positive radiation into the rotor cannot exhaust the budget). Independently, from the first laboratory-energy moment $`\int(y - C_y(t))\rho(t) = \int(y - C_y(0))\rho(0) + t P_y - (C_y(t) - C_y(0)) E`$, any localized remnant moving at speed $`\lvert v_y\rvert \le 1`$ obeys $`\lvert P_y\rvert \le \lvert E\rvert`$, giving the sharp missing-budget bound for any finite window:*

```math
\lvert E_{\mathrm{miss}}\rvert + \lvert P_{\mathrm{miss},y}\rvert \ge \bigl[\lvert P_{\mathrm{win},y}\rvert - \lvert E_{\mathrm{win}}\rvert\bigr]_+.
```

2. *(Exact rigid equatorial free wave.) Outside the layer, $`N = (\cos\phi, \sin\phi, 0)`$ with $`\phi = a t + g(\varepsilon_w y - s t)`$ ($`\varepsilon_w = \pm 1`$, smooth compact $`u = g'`$ satisfying $`s + a u > 0`$) is an exact non-dispersing solution of $`\mathcal{L}_0`$ obeying $`w = u^2/(s + a u)`$, $`F_y = \varepsilon_w s w`$, $`S_y = \varepsilon_w s \rho`$, and*

```math
\delta q_3 - a\rho = -u, \qquad Q_3 - a E = -\Delta g, \qquad s^2 E = W - a\Delta g.
```

   *Hence constant width, constant comoving work, and zero comoving flux do **not** distinguish a bound state from a free equatorial wave (and $`\Delta g = 0`$ gives $`E = W/s^2, Q_3 = a W/s^2`$, while full winding steps $`\Delta g \neq 0`$ shift $`Q_3 - a E`$; this is an exterior reference class, not a superposition with the breather).*
3. *(Equal-budget opposite early transport at $`O(T^4)`$.) On the flat return slice $`N(0) = \mathbf{e}_1`$, $`N_T(0) = (0, \cos f, \sin f)`$, set $`A = \frac{k}{4}\int(1 - \cos f)\,dX`$, $`K = \int f_X^2\,dX`$, and $`K_c = \int \cos f\,f_X^2\,dX`$. Full $`\mathcal{L}_0`$ PDE iteration gives through $`O(T^4)`$:*

```math
M = A + \tfrac{1}{2} T^2 A'' + \frac{T^4}{24}(A'''' - 4 A'') - \frac{k T^4}{48 s^2}(K - a^2 K_c)'' + O(T^6), \qquad U_{\mathrm{lab}} = -\frac{k T^4}{48 s^2} K'' + O(T^6).
```

   *For pure width modulation $`\lambda(Y)`$, $`M`$ departs from the free wave $`\frac{1}{2}[\lambda(Y+T)+\lambda(Y-T)]`$ at $`O(T^4)`$ by $`-\frac{T^4}{6}[\lambda + k^2(1 + a^2/3)/(s^2\lambda)]''`$, forbidding exact free splitting for any non-trivial local $`\lambda \neq 1`$. More sharply, with normalized column axial charge $`Z = \frac{ks}{4a^2}\int a\delta q_3\,dX`$ ($`M = U_{\mathrm{lab}} - Z`$), the smooth column diffeomorphism pair $`X_\pm(R, Y) = R \pm \mu(Y)\int_0^R\cos(\pi\tanh k u)\,du`$ (uniformly bounded $`\lvert \mu(Y)\rvert \le \mu_{\max} < 1`$, $`f_\pm(X_\pm, Y) = 4\arctan e^{k R}`$) preserves **identical** columnwise $`A_\pm = 1`$, $`Z_\pm = -1`$, $`K_\pm = 8 k/\sqrt{1 - \mu^2}`$, $`E = P = Q_1 = Q_2 = 0`$ and identical $`O(T^4)`$ laboratory energy $`U_{\mathrm{lab}}`$, yet splits $`K_{c,\pm} = -\frac{8k}{3} \pm \frac{32 k}{\pi^2} \mu + O(\mu^2)`$ to produce **opposite** $`O(T^4)`$ work transport for $`\mu = \varepsilon B(Y)`$:*

```math
M_\pm - 1 = \pm\frac{2 a^2 k^2}{3\pi^2 s^2}\,\varepsilon T^4 B''(Y) + O\bigl(\varepsilon^2 T^4 + \lvert\varepsilon\rvert T^6\bigr).
```

### Tier II — Primary-JSON Verified Numerical Certificates (Tables 9–12)

*Table 9. Direct quadrature verification of Theorem 4.2(3) equal-budget opposite-onset currents (`packet_292/raw/onset.json`, all `12` rows at $`n \in \{256, 512\}`$, $`c \in \{0, 0.125\}`$, $`a = 0.4, k = 0.6`$, branches `minus`, `plus`, and affine `width`). Across all `6` cases per resolution, maximum discrepancies against the exact series formulas are $`\le 5.986 \times 10^{-12}`$ ($`n = 256`$) and $`\le 8.882 \times 10^{-16}`$ ($`n = 512`$). Independently, on `packet_292/raw/control.json` (`27` local jets across all `3` axes and both signs = `162` checks for $`\alpha \ge 0`$, `10` equatorial free-wave jets, and `7` advection-label slices), all algebraic and causal identities hold with max error $`\le 3.553 \times 10^{-15}`$ and exact minimum slack $`0`$ (`min_slack` $`\ge -10^{-12}`$).*

| $`n`$ | $`c`$ | Branch | $`A`$ | $`K`$ | $`K_c`$ | $`J_1`$ | $`J_3`$ | $`E_3`$ |
|---|---|---|---|---|---|---|---|---|
| `256` | `0` | `minus` | `1` | `4.8` | `-1.6` | `-3.56629e-18` | `-0.001852730215` | `6.280839566e-19` |
| `256` | `0` | `plus` | `1` | `4.8` | `-1.6` | `3.56629e-18` | `0.001852730215` | `-6.280839566e-19` |
| `256` | `0` | `width` | `1` | `4.8` | `-1.6` | `0.1` | `-0.03657142857` | `0.02857142857` |
| `256` | `0.125` | `minus` | `1` | `4.837945255` | `-1.854950728` | `-3.56629e-18` | `-0.005713768295` | `-0.003656799133` |
| `256` | `0.125` | `plus` | `1` | `4.837945255` | `-1.362618908` | `3.56629e-18` | `-0.001870158281` | `-0.003656799134` |
| `256` | `0.125` | `width` | `1.125` | `4.266666667` | `-1.422222222` | `0.1` | `-0.04288771311` | `0.02257495591` |
| `512` | `0` | `minus` | `1` | `4.8` | `-1.6` | `-3.98092e-18` | `-0.001852730215` | `-1.676880134e-18` |
| `512` | `0` | `plus` | `1` | `4.8` | `-1.6` | `3.98092e-18` | `0.001852730215` | `1.676880134e-18` |
| `512` | `0` | `width` | `1` | `4.8` | `-1.6` | `0.1` | `-0.03657142857` | `0.02857142857` |
| `512` | `0.125` | `minus` | `1` | `4.837945255` | `-1.854950728` | `-3.98092e-18` | `-0.005713768297` | `-0.003656799134` |
| `512` | `0.125` | `plus` | `1` | `4.837945255` | `-1.362618908` | `3.98092e-18` | `-0.001870158281` | `-0.003656799134` |
| `512` | `0.125` | `width` | `1.125` | `4.266666667` | `-1.422222222` | `0.1` | `-0.04288771311` | `0.02257495591` |

*Table 10. Moving-window cutoff indices $`i_\times`$ ($`T/P = i/64`$) and worst-case two-step conservation residuals across all `7` GPU branch groups of Package 292 (`move292..refine292.json.gz`). Every group passes `100%` of linked separated moving-window checks (`n_seg == Passed`); on the finest extended pair `latefine` (`16/20`, resolved through $`i = 398`$, $`6.21875 P`$), $`\delta W \le 6.567 \times 10^{-4}`$ and cross-grid work spread $`\le 5.364 \times 10^{-4}`$.*

| Branch | $`i_\times`$ | $`n_{\mathrm{seg}}`$ | Passed | $`\delta W`$ | $`\delta E`$ | $`\delta(a Q_3)`$ | $`\delta V`$ | Spread $`W`$ | Spread $`F`$ |
|---|---|---|---|---|---|---|---|---|---|
| `bend5` | `332` | `52` | `52` | `0.000197462` | `0.000209004` | `1.29878e-05` | `6.46108e-05` | `0.000767189` | `0.000992861` |
| `bend4` | `301` | `20` | `20` | `5.95474e-06` | `4.8846e-06` | `1.1729e-06` | `1.75033e-06` | `8.48357e-06` | `4.57938e-05` |
| `width` | `369` | `230` | `230` | `0.000314044` | `0.000266661` | `4.73833e-05` | `7.18066e-05` | `0.000854937` | `0.000763483` |
| `bend5fine` | `336` | `64` | `64` | `0.000346655` | `0.000395122` | `0.000341315` | `0.000602471` | `0.000849074` | `0.00123916` |
| `bend4fine` | `304` | `20` | `20` | `5.57104e-06` | `4.57114e-06` | `1.10536e-06` | `9.98733e-07` | `1.24403e-05` | `7.42947e-05` |
| `late` | `396` | `308` | `308` | `0.000653334` | `0.000551864` | `0.000102194` | `0.000300347` | `0.00129207` | `0.000986296` |
| `latefine` | `399` | `320` | `320` | `0.000656677` | `0.000625114` | `0.00011938` | `0.000301269` | `0.000536321` | `0.000563567` |

*Table 11. Selected moving-window trajectory checkpoints on grid `16` at $`b = 0.6`$ for $`R = 4`$ and $`R = 7`$ (`move292..refine292.json.gz`; $`q_R = a\Delta Q_3`$, $`g_R = \lvert P_y\rvert - \lvert E\rvert`$). On `bend5` ($`i = 320`$) and `bend4` ($`i = 286`$), the charge sign $`q_R`$ flips between $`R = 4`$ and $`R = 7`$ while $`g_R > 0`$ signals missing budget; on `width`/`late`/`latefine`, the late peak grows to $`W_7 = 1.68593`$ ($`i = 362`$), discharges to $`0.639275`$ ($`i = 374`$), and refills to $`2.4565`$ ($`i = 398`$), with $`q_7`$ flipping simultaneously from negative ($`i = 384`$) to positive ($`i = 394`$) on both mirror sides.*

| Branch | $`i`$ | $`Y`$ | $`W_4`$ | $`E_4`$ | $`q_4`$ | $`g_4`$ | $`W_7`$ | $`E_7`$ | $`q_7`$ | $`g_7`$ |
|---|---|---|---|---|---|---|---|---|---|---|
| `bend5` | `320` | `2.3221` | `0.859152` | `0.914818` | `0.0556655` | `0.125694` | `0.901871` | `0.827857` | `-0.0740148` | `0.369816` |
| `bend5` | `324` | `2.68578` | `0.939756` | `1.07096` | `0.131205` | `0.0426821` | `0.982712` | `0.981477` | `-0.00123507` | `0.300877` |
| `bend5` | `330` | `3.25206` | `1.14243` | `1.42939` | `0.286966` | `-0.257598` | `1.16115` | `1.37927` | `0.218119` | `-0.0753861` |
| `bend5fine` | `334` | `3.91901` | `2.02056` | `2.45543` | `0.434874` | `-2.01138` | `2.01867` | `2.48192` | `0.463242` | `-2.00012` |
| `bend4` | `286` | `1.81021` | `0.643244` | `0.706918` | `0.0636736` | `0.13006` | `0.675314` | `0.612318` | `-0.0629958` | `0.363877` |
| `bend4` | `294` | `1.13125` | `0.849276` | `1.03817` | `0.188892` | `-0.00585913` | `0.874499` | `0.951799` | `0.0772999` | `0.231404` |
| `width` | `306` | `4.38367` | `0.109638` | `0.0929562` | `-0.0166822` | `-0.060254` | `0.110798` | `0.129584` | `0.0187859` | `-0.0925076` |
| `width` | `318` | `7.64433` | `0.185211` | `0.154333` | `-0.0308784` | `-0.00621503` | `0.18387` | `0.128778` | `-0.0550919` | `0.0335391` |
| `width` | `340` | `1.28617` | `0.177817` | `0.164869` | `-0.0129473` | `0.147649` | `0.179367` | `0.199244` | `0.0198765` | `0.126636` |
| `width` | `362` | `4.12072` | `1.70116` | `1.37467` | `-0.326493` | `-1.31005` | `1.68593` | `1.404` | `-0.281934` | `-1.33143` |
| `width` | `368` | `4.21327` | `1.16128` | `0.978761` | `-0.182519` | `-0.862004` | `1.15984` | `1.07237` | `-0.0874641` | `-0.945082` |
| `late` | `374` | `5.44738` | `0.635236` | `0.61394` | `-0.0212957` | `0.189525` | `0.639275` | `0.636562` | `-0.00271253` | `0.214761` |
| `late` | `380` | `6.1211` | `0.790626` | `0.799417` | `0.00879138` | `0.175637` | `0.809698` | `0.749321` | `-0.0603771` | `0.346178` |
| `late` | `384` | `6.50682` | `0.920942` | `0.967836` | `0.0468946` | `0.119122` | `0.94807` | `0.896317` | `-0.0517534` | `0.341923` |
| `late` | `394` | `7.4917` | `1.27899` | `1.5624` | `0.283414` | `-0.325007` | `1.28278` | `1.52927` | `0.246493` | `-0.174223` |
| `latefine` | `398` | `8.19105` | `2.46478` | `2.7033` | `0.238519` | `-2.31168` | `2.4565` | `2.71545` | `0.258946` | `-2.29959` |

*Table 12. Causal strip-separation gap $`G = \lvert Y_2 - Y_1\rvert - (T_2 - T_1)/s - 2 b`$, smooth-edge common-work upper bound $`B_{\mathrm{com}}`$, and 1D cumulative work-label gap $`\Delta\lambda`$ / remaining-fraction cap across Package 292 branches (`move292..refine292.json.gz`). Quantities $`\min G, \max G`$, crest speed $`v`$, initial flux ratio $`s j/m`$, and smooth cap $`B_{\mathrm{com}}`$ are evaluated on the worst-gap `Flight i..j` sub-pair, whereas `Label Gap` $`\Delta\lambda`$ and `Rem. Frac. Cap` are evaluated across the entire continuous track `Block l..r`. On the first diverging pure-width crest (`Block 284..337`, `Flight 306..319`, $`b = 0.6`$), $`G \in [0.4869, 0.4873]`$ (`width`, `late`) and $`G \ge 0.4864`$ (`latefine`), with crest speed $`1.96916`$, initial flux ratio $`0.03707`$, smooth common-work cap $`\le 0.01340`$ ($`\le 0.01344`$ fine), and unsmoothed full-column $`G \ge 0.3718`$ ($`\ge 0.2260`$ after two-cell inward shift), ruling out a single transported lump. Doubling $`b`$ to `1.2` removes the hard-strip causal gap ($`G < 0`$), yet 1D label overlap still vanishes ($`\Delta\lambda > 0`$, remaining fraction `0`) across both $`b = 0.6`$ and $`b = 1.2`$ on the entire first and extended late tracks.*

| Branch | Block $`l..r`$ | Flight $`i..j`$ | $`b`$ | $`\min G`$ | $`\max G`$ | Crest $`v`$ | Init. $`s j/m`$ | Smooth Cap $`B_{\mathrm{com}}`$ | Label Gap $`\Delta\lambda`$ | Rem. Frac. Cap |
|---|---|---|---|---|---|---|---|---|---|---|
| `width` | `284..337` | `306..319` | `0.6` | `0.486975` | `0.487243` | `1.96916` | `0.0370685` | `0.0133941` | `3.66835` | `0` |
| `width` | `284..337` | `306..319` | `1.2` | `-0.713025` | `-0.712757` | `1.96916` | `0.0370685` | `—` | `2.32394` | `0` |
| `width` | `340..368` | `340..356` | `0.6` | `-0.661908` | `-0.66123` | `1.25117` | `0.335975` | `—` | `0.911004` | `0` |
| `width` | `342..368` | `342..356` | `1.2` | `-1.97928` | `-1.97858` | `1.22444` | `0.393516` | `—` | `-1.01103` | `0.386382` |
| `late` | `340..395` | `340..356` | `0.6` | `-0.661908` | `-0.66123` | `1.25117` | `0.335975` | `—` | `3.46304` | `0` |
| `late` | `342..395` | `368..374` | `1.2` | `-1.96927` | `-1.96922` | `1.53615` | `0.0807372` | `—` | `1.91218` | `0` |
| `latefine` | `284..337` | `306..319` | `0.6` | `0.486405` | `0.486975` | `1.96916` | `0.0370685` | `0.0134352` | `3.66835` | `0` |
| `latefine` | `340..398` | `340..356` | `0.6` | `-0.661908` | `-0.661825` | `1.25117` | `0.335975` | `—` | `4.00914` | `0` |
| `bend5` | `309..331` | `309..310` | `0.6` | `-1.1956` | `-1.19511` | `1.0365` | `0.568106` | `—` | `-0.982661` | `0.525595` |
| `bend5` | `314..331` | `330..331` | `1.2` | `-2.4137` | `-2.41239` | `0.907453` | `0.559858` | `—` | `-2.56245` | `0.814472` |
| `bend5fine` | `309..335` | `331..334` | `0.6` | `-1.05624` | `-1.05511` | `1.35789` | `0.559837` | `—` | `-0.457343` | `0.244618` |
| `bend4` | `280..294` | `280..281` | `0.6` | `-1.22817` | `-1.22804` | `-0.789585` | `-0.535727` | `—` | `-1.39578` | `0.824053` |

---

<a id="p293"></a>
## 5. Exact Finite-Amplitude Neutral-Start Charge Splitting and 3D Directional Sign & Scale Inversion (Package 293)

### Tier I — Exact Continuum Results

**Theorem 5.1 (Exact Finite-Amplitude $`\alpha = 0`$ Neutral-to-Opposite-Charge Front Splitting and Mandatory Compensating Interior):**
*Fix $`\alpha = 0`$ in 1+1D (or planar 3+1D, per unit transverse area) on the uniform equatorial rotor $`0 < \lvert a\rvert < 1`$ ($`s = \sqrt{1 - a^2}`$, $`h_0 = 1/s`$, $`q_0 = a/s`$, $`\gamma = \mathrm{sgn}\,a`$). Let $`(N(0), \Pi(0))`$ be smooth compactly supported perturbations of the rotor satisfying pointwise axial neutrality $`q_3(0, x) = q_0`$, zero total spatial momentum $`P = 0`$, and strict graph-characteristic bounds*

```math
0 < A = \frac{1 + p}{h} < 1, \qquad 0 < B_{\mathrm{ch}} = \frac{1 - p}{h} < 1, \qquad h = \frac{1 + \lvert N_x\rvert^2}{\sqrt{D}}, \qquad p = -\Pi \cdot N_x.
```

*Then:*

1. *(Global smoothness, conformal characteristic separation, and intrinsic sine-Gordon unloading.) Introducing the conserved-energy coordinate $`\sigma_x = h, \sigma_t = -p`$ and writing $`U(t, \sigma) = N(t, x(t, \sigma))`$ converts the full $`\mathcal{L}_0`$ PDE into $`x_{tt} - x_{\sigma\sigma} = 0`$, $`U_{tt} - U_{\sigma\sigma} = -(\lvert U_t\rvert^2 - \lvert U_\sigma\rvert^2) U`$ with $`x_\sigma = (A(\xi) + B_{\mathrm{ch}}(-\zeta))/2 > 0`$ bounded away from zero, proving global smooth existence for all $`t \ge 0`$. Reparametrizing characteristics via $`d\xi'/d\xi = \sqrt{1 - A^2}/\lvert a\rvert`$, $`d\zeta'/d\zeta = \sqrt{1 - B_{\mathrm{ch}}^2}/\lvert a\rvert`$ yields $`\lvert 2 U_{\xi'}\rvert = \lvert 2 U_{\zeta'}\rvert = \lvert a\rvert`$ and an **intrinsic sine-Gordon conservation law** for the angle $`\theta`$ between $`2 U_{\xi'}/a`$ and $`2 U_{\zeta'}/a`$:*

```math
\theta_{t't'} - \theta_{\sigma'\sigma'} + a^2\sin\theta = 0.
```

   *Combining the conserved positive sine-Gordon energy (which yields uniform Hölder compactness of $`(\cos\theta, \sin\theta)`$ and selects $`\cos\theta = +1`$ from the undisturbed exterior ahead of each front) with the non-negative rotation-flux densities $`d_\pm = a^2 - 2 a K_{\mathrm{rot}}(U) \cdot U_{\xi',\zeta'}`$ ($`K_{\mathrm{rot}}(U) = \mathbf{e}_3 \times U`$) proves that **both** characteristic fronts unload strongly in $`L^1`$ as $`t \to \infty`$ to exact equatorial waves of speeds $`\pm s`$ ($`E_R = E_L = E/2`$, $`P_{R,L} = \pm s E_{R,L}`$, $`\Delta\phi_{R,L} = a E_{R,L} - Q_{R,L}`$) carrying exact initial-data charges:*

```math
Q_R = \frac{\mathrm{sgn}\,a}{2}\int_{\mathbb{R}} \bigl(\lvert\Pi - N_x\rvert - \lvert q_0\rvert\bigr)\,dx, \qquad Q_L = \frac{\mathrm{sgn}\,a}{2}\int_{\mathbb{R}} \bigl(\lvert\Pi + N_x\rvert - \lvert q_0\rvert\bigr)\,dx.
```

2. *(Mandatory compensating interior and pointwise sign ceiling.) By the triangle inequality and $`K_{\mathrm{rot}}(N) \cdot \Pi = (\mathbf{e}_3 \times N) \cdot \Pi = q_0`$, $`\gamma(Q_R + Q_L) \ge \int(\lvert\Pi\rvert - \lvert q_0\rvert)\,dx \ge 0`$. Hence the region between the two fronts necessarily retains*

```math
Q_{\mathrm{mid}} = -(Q_R + Q_L), \qquad W_{\mathrm{mid}} = a(Q_R + Q_L) \ge 0, \qquad E_{\mathrm{mid}} = P_{\mathrm{mid}} = 0,
```

   *and throughout the interior plateau ($`h = h_0, p = 0`$) satisfies the exact pointwise bound*

```math
a(q - q_0) = -w \le 0,
```

   *forbidding any opposite-sign pair of slow concentrations living wholly inside the interior at any time after front separation.*
3. *(Smooth opposite-sign latitude loop vs. equatorial null.) Taking $`a > 0`$ ($`q_0 < 1`$), $`q_0^2 < C < 1`$, $`0 < r_{\mathrm{eq}} < 1`$, $`1/C < R_{\mathrm{lat}} < \min(1/C^2, 1/q_0^2)`$, and a smooth closed $`S^2`$ loop advancing in longitude on the equator ($`\phi_x = r_{\mathrm{eq}} q_0`$, length $`L`$) and returning at latitude $`\cos z = C`$ ($`\phi_x = -R_{\mathrm{lat}} q_0`$, length matched for exact $`P = 0`$) with $`\Pi = (q_0/\cos z) e_\phi`$ gives strictly opposite front charges*

```math
\frac{2 Q_R}{q_0 L} = r_{\mathrm{eq}}\left[-1 + C + \frac{1/C - 1}{R_{\mathrm{lat}}}\right] + O(L^{-1}) < 0, \qquad \frac{2 Q_L}{q_0 L} = r_{\mathrm{eq}}\left[1 - C + \frac{1/C - 1}{R_{\mathrm{lat}}}\right] + O(L^{-1}) > 0
```

   *for all sufficiently large $`L`$ (with exact affine transition in $`L`$, crossing $`Q_R = 0`$ at $`L_* \approx 65.7505874765`$ for $`a = 0.4, C = 0.5, r_{\mathrm{eq}} = 0.5, R_{\mathrm{lat}} = 3`$), whereas staying on the equator ($`C = 1`$) forces $`Q_R = Q_L = 0`$ identically at $`P = 0`$. These exits are free waves ($`P = \pm s E`$), not a bound object pair.*

**Theorem 5.2 (Equatorial $`\alpha > 0`$ Cubic Simple-Wave Splitting and Open-3D Directional Sign & Scale Inversion for Every $`\alpha \ge 0`$):**
*Let $`0 < \lvert a\rvert < 1`$, $`b = s^2 = 1 - a^2`$, $`\ell = 2\alpha \ge 0`$, $`B = s^{-1} + \ell`$, $`K = s^{-3} + \ell`$, $`c = \sqrt{B/K}`$, $`r = \sqrt{B K}`$, with energies and charges rescaled by $`m_\alpha = 1 + 2\alpha`$ (divide by $`m_\alpha`$ for original units).*

1. *(Equatorial $`\alpha > 0`$ cubic splitting and finite smooth lifespan.) On the invariant equator ($`N_3 = 0`$) with smooth compact $`u(0, x) = \varepsilon f(x)`$ ($`\int f = 0`$, $`q(0) = q_0 = a B`$), solving the local Goursat entropy equation $`\eta_{uu} = r^2 \eta_{qq}`$ (matching $`q - q_0`$ on the right simple-wave curve and $`0`$ on the left) gives opposite whole-wave charges after carrier separation:*

```math
Q_R = -Q_L = \varepsilon^3 C(s, \alpha)\int_{\mathbb{R}} f^3\,dx + O(\varepsilon^5), \qquad C(s, \alpha) = -\frac{r \ell a^2}{128(1 + \ell s)(1 + \ell s^3)^3}\bigl[24 s + \ell(3 s^4 + 46 s^2 - 1) + 4\ell^2 s^3(s^2 + 5)\bigr].
```

   *For every fixed $`\ell > 0`$, the bracket rises strictly from $`-\ell`$ to a positive value, yielding a unique zero in $`0 < s < 1`$ and strictly non-zero opposite charges everywhere off that curve whenever $`\int f^3\,dx \neq 0`$. However, the right characteristic-speed derivative $`\lambda'_R = \frac{3 \ell s a^3}{2(1 + \ell s^3)^2} \neq 0`$ for $`a\ell \neq 0`$ forces gradient blow-up in time $`O(1/\lvert\varepsilon\rvert)`$, restricting smooth transport to a finite interval.*
2. *(Open-3D small-amplitude directional sign theorem for every $`\alpha \ge 0`$.) Launch smooth compactly supported data $`z(0) = \varepsilon F`$, $`p_z(0) = \varepsilon B g`$, $`\phi(0) = 0`$, $`q(0) = a B`$ with exact $`P = -\varepsilon^2 B \int g\nabla F = 0`$. In the limit order $`\varepsilon \to 0`$ **before** $`t \to \infty`$, the exact quadratic stress-energy cancellation yields*

```math
S = \tau_{ee} - c^2\rho = -c^2 a^2\ell\lvert\nabla Z\rvert^2 - B b\lvert\nabla_\perp Z\rvert^2
```

   *(note that transverse gradients survive even at $`\alpha = 0`$), and exact Duhamel transport gives the second-order ($`\varepsilon^2`$-coefficient) unsmoothed half-space asymptotic charge $`Q_+^\infty = \lim_{t \to \infty}\lim_{\varepsilon \to 0} \Delta Q_{+,m_\alpha}(t)/\varepsilon^2`$ along any unit normal $`e`$:*

```math
a Q_+^\infty = -\frac{1}{2}\sum_{\sigma = \pm}\int_{\mathbb{R}^3}\bigl[\mathrm{sgn}(v)(1 - D_e) + D_e v/c\bigr]\,dW_\sigma, \qquad Q_-^\infty = -Q_+^\infty,
```

   *where $`dW_\sigma = B\omega^2\lvert z_\sigma\rvert^2 d^3 k`$, $`\omega = \sqrt{a^2 + b\lvert k\rvert^2}`$, $`v = \sigma b k_e/\omega`$, $`L = \lvert k\rvert^2 - (b/c^2) k_e^2`$, and $`D_e = L/(a^2 + b L)`$. For **every** non-zero smooth compact radial $`F`$, **every** finite scale $`R > 0`$, **every** $`0 < \lvert a\rvert < 1`$, and **every** $`\alpha \ge 0`$, choosing $`g = \partial_{d_0}(\Delta + \lambda) F`$ ($`\lambda = \int\lvert\Delta F\rvert^2/\int\lvert\nabla F\rvert^2`$, exact $`P = 0`$) reduces the radial weight (with $`r = \lvert k\rvert`$, $`\mu = \lvert k_e\rvert/r`$) to $`M_\mu(r) = (\omega/r)(1 - D_e) + D_e b\mu/c`$, which obeys strict monotonicity $`M'_\mu(r) < 0`$ and hence by Chebyshev rearrangement:*

```math
\mathrm{sgn}\bigl(a Q_+^\infty\bigr) = \mathrm{sgn}(e \cdot d_0).
```

   *Flipping $`g \mapsto -g`$ reverses the sign while preserving pointwise initial $`N, e, q_3`$ and total $`P = 0`$, and replacing $`\lambda - r^2`$ by a non-monotonic balanced polynomial $`h_2 - C h_1`$ nulls $`a Q_+^\infty`$ at identical total initial work.*
3. *(Slow-part scale inversion vs. fixed full-sum sign.) Rescaling $`F_R(x) = F(x/R)`$, $`g_R(x) = R^{-3} g(x/R)`$ in $`d = 3`$ for any fixed observation angle and any $`\alpha \ge 0`$, the slow interior contribution ($`0 < X/t < c`$, excluding the $`+c`$ front atom) obeys opposite scale limits*

```math
\lim_{R \to \infty}\frac{a Q_{+,\mathrm{slow}}}{W_+} = -1, \qquad \lim_{R \downarrow 0}\frac{a Q_{+,\mathrm{slow}}}{W_+} = \frac{a^2}{1 - a^2} > 0,
```

   *forcing at least one sign inversion of the slow part as $`R`$ varies even while the full half-space sum $`a Q_+^\infty = a Q_{+,\mathrm{slow}} + a Q_{+,\mathrm{front}}`$ retains fixed sign $`\mathrm{sgn}(e \cdot d_0)`$ for every finite $`R > 0`$. Because the smooth spectrum spreads continuously over $`v`$, no fixed-width strip retains a positive fraction of $`O(\varepsilon^2)`$ work as $`t \to \infty`$; reversing the limit order ($`t \to \infty`$ at fixed $`\varepsilon > 0`$) remains open.*

### Tier II — Primary-JSON Verified Numerical Certificates (Tables 13–16)

*Table 13. Equatorial simple-wave cubic charge coefficient $`C(s, \alpha)`$ and characteristic-speed slope $`\lambda'_R`$ of Theorem 5.2(1) (`packet_293/raw/controls.json`, key `jets`, all `16` rows). All rows match the closed analytical formulas within relative error $`\le 2.092 \times 10^{-16}`$ (rows with $`\alpha = 0`$ are exact analytical zeros at machine noise level; note the sign flip of $`C`$ at $`s = 0.01, \alpha = 1`$ past the unique zero curve). Independently, the `12` pure-root nonlinear controls (`controls.json`, key `pure`) confirm $`Q_R = -Q_L = 0`$ at $`P = 0`$ and $`Q_R = -U/(2 b)`$ under broken momentum within $`\le 9.993 \times 10^{-16}`$, and the `12` oblique $`4 \times 4`$ tensor extrapolations (`controls.json`, key `tensor`) match Theorem 5.2(2) within $`\le 1.632 \times 10^{-8}`$ and $`\le 1.071 \times 10^{-9}`$.*

| $`s`$ | $`\mathrm{sgn}\,a`$ | $`\alpha`$ | Cubic Coeff. $`C`$ | Speed Slope $`\lambda'_R`$ |
|---|---|---|---|---|
| `0.916515139` | `1` | `0` | `-2.18952885e-47` | `5.39410728e-46` |
| `0.916515139` | `1` | `0.003095` | `-0.000201895837` | `0.000539475946` |
| `0.916515139` | `1` | `0.04` | `-0.0025029218` | `0.00624578995` |
| `0.916515139` | `1` | `1` | `-0.0298350047` | `0.0272810132` |
| `0.916515139` | `-1` | `0` | `-2.18952885e-47` | `-5.39410728e-46` |
| `0.916515139` | `-1` | `0.003095` | `-0.000201895837` | `-0.000539475946` |
| `0.916515139` | `-1` | `0.04` | `-0.0025029218` | `-0.00624578995` |
| `0.916515139` | `-1` | `1` | `-0.0298350047` | `-0.0272810132` |
| `0.6` | `1` | `0` | `-1.75162308e-46` | `-3.02680468e-46` |
| `0.6` | `1` | `0.003095` | `-0.00124004524` | `0.00284473985` |
| `0.6` | `1` | `0.04` | `-0.0163315923` | `0.035622258` |
| `0.6` | `1` | `1` | `-0.494708568` | `0.449424175` |
| `0.01` | `1` | `0` | `0` | `0` |
| `0.01` | `1` | `0.003095` | `-0.113068016` | `9.28360717e-05` |
| `0.01` | `1` | `0.04` | `-1.00179974` | `0.00119981981` |
| `0.01` | `1` | `1` | `270.826411` | `0.0299953801` |

*Table 14. Open-3D Gaussian neutral-start directional charge splitting along $`e = d_0`$ (`packet_293/raw/controls.json`, key `spatial`, all `36` cases across $`a \in \{0.4, -0.4, 0.8\}`$, $`\alpha \in \{0, 0.003095, 0.04, 1\}`$, and $`R \in \{0.5, 2, 8\}`$; $`W_+`$, slow $`S`$, front $`F`$, and total $`a Q_+`$ include $`m_\alpha = 1 + 2\alpha`$, while $`Q_+`$ is in original action units). Every case confirms strictly positive $`a Q_+`$ ($`\mathrm{sgn}(Q_+) = \mathrm{sgn}(a)`$) while slow $`S`$ flips sign from positive ($`R = 0.5`$) to negative ($`R = 2, 8`$) in exact agreement with Theorem 5.2(3). Across all `36` cases and all `7` angle/inversion/cancellation rows per case, the finest quadrature pair converges within $`\delta \le 3.254 \times 10^{-11}`$.*

| $`a`$ | $`\alpha`$ | $`R`$ | $`W_+`$ | Slow $`S`$ | Front $`F`$ | Total $`a Q_+`$ | $`Q_+`$ | Grid $`\delta`$ |
|---|---|---|---|---|---|---|---|---|
| `0.4` | `0` | `0.5` | `23.1482882` | `1.95064173` | `-1.8349506` | `0.115691129` | `0.289227822` | `3.25371e-11` |
| `0.4` | `0` | `2` | `0.130481561` | `-0.0388551048` | `0.0440962498` | `0.00524114506` | `0.0131028627` | `2.81251e-13` |
| `0.4` | `0` | `8` | `0.0489032681` | `-0.0444790255` | `0.0445968032` | `0.000117777724` | `0.00029444431` | `4.49798e-16` |
| `0.4` | `0.003095` | `0.5` | `23.2796137` | `1.99274833` | `-1.87637927` | `0.11636906` | `0.289132916` | `3.1324e-12` |
| `0.4` | `0.003095` | `2` | `0.131221812` | `-0.0390289553` | `0.0443005866` | `0.00527163137` | `0.0130980018` | `2.33995e-13` |
| `0.4` | `0.003095` | `8` | `0.0491807075` | `-0.0447293525` | `0.0448478039` | `0.000118451316` | `0.000294306533` | `4.49727e-16` |
| `0.4` | `0.04` | `0.5` | `24.8455487` | `2.37798324` | `-2.25352923` | `0.124454006` | `0.288087976` | `6.33285e-13` |
| `0.4` | `0.04` | `2` | `0.140048627` | `-0.0411177841` | `0.0467529756` | `0.00563519145` | `0.0130444246` | `3.38782e-14` |
| `0.4` | `0.04` | `8` | `0.0524889149` | `-0.0477143021` | `0.0478407855` | `0.00012648346` | `0.000292785787` | `4.81256e-16` |
| `0.4` | `1` | `0.5` | `65.5798013` | `8.26102173` | `-7.92595153` | `0.335070208` | `0.279225173` | `2.27374e-12` |
| `0.4` | `1` | `2` | `0.369658212` | `-0.098015652` | `0.113117579` | `0.0151019274` | `0.0125849395` | `3.1046e-15` |
| `0.4` | `1` | `8` | `0.138544439` | `-0.125368266` | `0.125703731` | `0.000335465022` | `0.000279554185` | `1.17015e-15` |
| `-0.4` | `0` | `0.5` | `23.1482882` | `1.95064173` | `-1.8349506` | `0.115691129` | `-0.289227822` | `3.25371e-11` |
| `-0.4` | `0` | `2` | `0.130481561` | `-0.0388551048` | `0.0440962498` | `0.00524114506` | `-0.0131028627` | `2.81251e-13` |
| `-0.4` | `0` | `8` | `0.0489032681` | `-0.0444790255` | `0.0445968032` | `0.000117777724` | `-0.00029444431` | `4.49798e-16` |
| `-0.4` | `0.003095` | `0.5` | `23.2796137` | `1.99274833` | `-1.87637927` | `0.11636906` | `-0.289132916` | `3.1324e-12` |
| `-0.4` | `0.003095` | `2` | `0.131221812` | `-0.0390289553` | `0.0443005866` | `0.00527163137` | `-0.0130980018` | `2.33995e-13` |
| `-0.4` | `0.003095` | `8` | `0.0491807075` | `-0.0447293525` | `0.0448478039` | `0.000118451316` | `-0.000294306533` | `4.49727e-16` |
| `-0.4` | `0.04` | `0.5` | `24.8455487` | `2.37798324` | `-2.25352923` | `0.124454006` | `-0.288087976` | `6.33285e-13` |
| `-0.4` | `0.04` | `2` | `0.140048627` | `-0.0411177841` | `0.0467529756` | `0.00563519145` | `-0.0130444246` | `3.38782e-14` |
| `-0.4` | `0.04` | `8` | `0.0524889149` | `-0.0477143021` | `0.0478407855` | `0.00012648346` | `-0.000292785787` | `4.81256e-16` |
| `-0.4` | `1` | `0.5` | `65.5798013` | `8.26102173` | `-7.92595153` | `0.335070208` | `-0.279225173` | `2.27374e-12` |
| `-0.4` | `1` | `2` | `0.369658212` | `-0.098015652` | `0.113117579` | `0.0151019274` | `-0.0125849395` | `3.1046e-15` |
| `-0.4` | `1` | `8` | `0.138544439` | `-0.125368266` | `0.125703731` | `0.000335465022` | `-0.000279554185` | `1.17015e-15` |
| `0.8` | `0` | `0.5` | `33.7780682` | `28.878007` | `-27.8027061` | `1.07530092` | `1.34412615` | `1.81899e-12` |
| `0.8` | `0` | `2` | `0.310119768` | `-0.188600709` | `0.213212177` | `0.0246114689` | `0.0307643361` | `2.54565e-15` |
| `0.8` | `0` | `8` | `0.269820134` | `-0.263272661` | `0.263644217` | `0.000371555986` | `0.000464444982` | `2.01035e-15` |
| `0.8` | `0.003095` | `0.5` | `33.90352` | `29.1971319` | `-28.1169966` | `1.08013536` | `1.34186307` | `6.36646e-12` |
| `0.8` | `0.003095` | `2` | `0.311271553` | `-0.18913856` | `0.21385018` | `0.0247116209` | `0.0306994963` | `2.50217e-15` |
| `0.8` | `0.003095` | `8` | `0.270822246` | `-0.264242664` | `0.264615618` | `0.000372953566` | `0.000463323982` | `2.05243e-15` |
| `0.8` | `0.04` | `0.5` | `35.3994155` | `32.6002191` | `-31.462314` | `1.13790513` | `1.31701982` | `6.36646e-12` |
| `0.8` | `0.04` | `2` | `0.325005517` | `-0.195569362` | `0.221476107` | `0.0259067445` | `0.029984658` | `2.59533e-15` |
| `0.8` | `0.04` | `8` | `0.2827715` | `-0.275809081` | `0.2761987` | `0.000389619158` | `0.000450948099` | `2.07655e-15` |
| `0.8` | `1` | `0.5` | `74.3117501` | `89.4204166` | `-86.7338247` | `2.68659188` | `1.11941328` | `7.27596e-12` |
| `0.8` | `1` | `2` | `0.68226349` | `-0.367241608` | `0.424561349` | `0.0573197409` | `0.0238832254` | `4.19217e-15` |
| `0.8` | `1` | `8` | `0.593604294` | `-0.576693754` | `0.577517145` | `0.000823391672` | `0.000343079863` | `3.55126e-15` |

*Table 15. Independent 1D direct central-current crossing integral ($`d = 1, \alpha = 0, a = 0.4, R = 2`$, `packet_293/raw/controls.json`, key `crossing`, all `8` rows at $`t \in \{4, 16, 48, 96\}`$, $`n \in \{192, 320\}`$). At $`t = 96`$, $`a Q_+ = 0.00552469133`$ matches the independent spectral limit $`0.00553553177226`$ within relative difference $`\le 1.959 \times 10^{-3}`$, and the `192`-vs-`320` quadrature agreement across all `4` times is $`\le 4.020 \times 10^{-16}`$.*

| $`t`$ | $`n`$ | $`\int p`$ | $`\int f`$ | $`a Q_+`$ | Rel. Diff. vs. Limit |
|---|---|---|---|---|---|
| `4` | `192` | `0.00449029895` | `0.00413534481` | `0.000354954138` | `0.935877` |
| `4` | `320` | `0.00449029895` | `0.00413534481` | `0.000354954138` | `0.935877` |
| `16` | `192` | `2.33636135e-17` | `-0.00484815724` | `0.00484815724` | `0.124175` |
| `16` | `320` | `6.55657096e-17` | `-0.00484815724` | `0.00484815724` | `0.124175` |
| `48` | `192` | `-7.22780625e-17` | `-0.00548128918` | `0.00548128918` | `0.00979899` |
| `48` | `320` | `-1.8892551e-16` | `-0.00548128918` | `0.00548128918` | `0.00979899` |
| `96` | `192` | `-3.60316804e-16` | `-0.00552469133` | `0.00552469133` | `0.00195834` |
| `96` | `320` | `-3.08317948e-16` | `-0.00552469133` | `0.00552469133` | `0.00195834` |

*Table 16. Exact finite-amplitude $`\alpha = 0`$ neutral-start front-splitting integrals of Theorem 5.1 (`packet_293/raw/front.json`, $`n = 192`$, all `24` rows across $`a = \pm 0.4`$, $`C \in \{0.5, 1\}`$, $`L \in \{12, 120, 1200\}`$, orientation $`o = \pm 1`$, $`r_{\mathrm{eq}} = 0.5`$, $`R_{\mathrm{lat}} = 3`$ for $`C = 0.5`$ and $`0.75`$ for $`C = 1`$). At $`C = 0.5`$, short plateau $`L = 12`$ yields same-sign charges, while $`L = 120, 1200`$ yield strictly opposite front charges ($`Q_R Q_L < 0`$) with affine sign-change threshold $`L_* \approx 65.7505874765`$ ($`a = 0.4, o = 1`$) and strictly positive compensating interior work $`W_{\mathrm{mid}} = a(Q_R + Q_L) > 0`$; at $`C = 1`$ (pure equator), both charges vanish to machine accuracy ($`\le 9.770 \times 10^{-13}`$). Across all `48` rows (`n = 96, 192`), `96`-vs-`192` max $`Q_R`$ diff is $`\le 1.422 \times 10^{-13}`$, exact Python-vs-JavaScript cross-check (`portable.json`) agrees within $`\le 1.066 \times 10^{-13}`$, and internal JS quadrature diff is $`\le 9.948 \times 10^{-13}`$.*

| $`a`$ | $`C`$ | $`L`$ | $`o`$ | $`E/2`$ | $`Q_R`$ | $`Q_L`$ | $`W_{\mathrm{mid}}`$ | $`\Delta\phi_R`$ | $`\Delta\phi_L`$ |
|---|---|---|---|---|---|---|---|---|---|
| `0.4` | `0.5` | `12` | `1` | `1.31145071` | `0.977444983` | `2.39586127` | `1.3493225` | `-0.452864699` | `-1.87128099` |
| `0.4` | `0.5` | `12` | `-1` | `1.31145071` | `2.39586127` | `0.977444983` | `1.3493225` | `-1.87128099` | `-0.452864699` |
| `0.4` | `0.5` | `120` | `1` | `7.15673041` | `-0.986516029` | `12.2156663` | `4.49166012` | `3.84920819` | `-9.35297417` |
| `0.4` | `0.5` | `120` | `-1` | `7.15673041` | `12.2156663` | `-0.986516029` | `4.49166012` | `-9.35297417` | `3.84920819` |
| `0.4` | `0.5` | `1200` | `1` | `65.6095274` | `-20.6261262` | `110.413717` | `35.9150363` | `46.8699371` | `-84.169906` |
| `0.4` | `0.5` | `1200` | `-1` | `65.6095274` | `110.413717` | `-20.6261262` | `35.9150363` | `-84.169906` | `46.8699371` |
| `0.4` | `1` | `12` | `1` | `0.406081581` | `-3.33066907e-15` | `6.9388939e-15` | `4.99600361e-15` | `0.162432632` | `0.162432632` |
| `0.4` | `1` | `12` | `-1` | `0.406081581` | `6.9388939e-15` | `-3.33066907e-15` | `4.99600361e-15` | `0.162432632` | `0.162432632` |
| `0.4` | `1` | `120` | `1` | `3.84330829` | `-6.66133815e-15` | `9.32587341e-14` | `4.79616347e-14` | `1.53732332` | `1.53732332` |
| `0.4` | `1` | `120` | `-1` | `3.84330829` | `9.32587341e-14` | `-6.66133815e-15` | `4.79616347e-14` | `1.53732332` | `1.53732332` |
| `0.4` | `1` | `1200` | `1` | `38.2155754` | `-5.32907052e-14` | `9.76996262e-13` | `4.90274488e-13` | `15.2862302` | `15.2862302` |
| `0.4` | `1` | `1200` | `-1` | `38.2155754` | `9.76996262e-13` | `-5.32907052e-14` | `4.90274488e-13` | `15.2862302` | `15.2862302` |
| `-0.4` | `0.5` | `12` | `1` | `1.31145071` | `-2.39586127` | `-0.977444983` | `1.3493225` | `1.87128099` | `0.452864699` |
| `-0.4` | `0.5` | `12` | `-1` | `1.31145071` | `-0.977444983` | `-2.39586127` | `1.3493225` | `0.452864699` | `1.87128099` |
| `-0.4` | `0.5` | `120` | `1` | `7.15673041` | `-12.2156663` | `0.986516029` | `4.49166012` | `9.35297417` | `-3.84920819` |
| `-0.4` | `0.5` | `120` | `-1` | `7.15673041` | `0.986516029` | `-12.2156663` | `4.49166012` | `-3.84920819` | `9.35297417` |
| `-0.4` | `0.5` | `1200` | `1` | `65.6095274` | `-110.413717` | `20.6261262` | `35.9150363` | `84.169906` | `-46.8699371` |
| `-0.4` | `0.5` | `1200` | `-1` | `65.6095274` | `20.6261262` | `-110.413717` | `35.9150363` | `-46.8699371` | `84.169906` |
| `-0.4` | `1` | `12` | `1` | `0.406081581` | `-6.9388939e-15` | `3.33066907e-15` | `4.99600361e-15` | `-0.162432632` | `-0.162432632` |
| `-0.4` | `1` | `12` | `-1` | `0.406081581` | `3.33066907e-15` | `-6.9388939e-15` | `4.99600361e-15` | `-0.162432632` | `-0.162432632` |
| `-0.4` | `1` | `120` | `1` | `3.84330829` | `-9.32587341e-14` | `6.66133815e-15` | `4.79616347e-14` | `-1.53732332` | `-1.53732332` |
| `-0.4` | `1` | `120` | `-1` | `3.84330829` | `6.66133815e-15` | `-9.32587341e-14` | `4.79616347e-14` | `-1.53732332` | `-1.53732332` |
| `-0.4` | `1` | `1200` | `1` | `38.2155754` | `-9.76996262e-13` | `5.32907052e-14` | `4.90274488e-13` | `-15.2862302` | `-15.2862302` |
| `-0.4` | `1` | `1200` | `-1` | `38.2155754` | `5.32907052e-14` | `-9.76996262e-13` | `4.90274488e-13` | `-15.2862302` | `-15.2862302` |

---

## 6. Tier III — Exclusions, Negative Controls, Curated Provenance, and `OPEN` Ledger

### 6.1 Explicit Exclusions and Preserved Negative Controls

1. **Package 290 (`packet_290/REJECTED.md`):**
   - A constant threshold fixed at $`k = 1/3`$ for early projected column exchange is refuted by Theorem 2.2(1)'s exact $`T^8`$ coefficient; for intrinsic normal density at the cosine node, no $`k = 1/3`$ threshold exists even at $`O(T^2)`$.
   - Pure geometric arc-length dilution without transverse current cannot explain $`M(t_n) - 1`$, and center motion alone cannot explain the $`B_n`$ term in $`U(t_n) - U(0)`$. Conversely, concentration on a finite set of return slices does not prove a permanently captured remnant.
   - The order of limits ($`\varepsilon \to 0`$ at fixed $`n`$ before studying $`n`$-asymptotics) is mandatory: no uniform in $`(n, \varepsilon)`$ bound, finite-period nonlinear extrapolation, open-plane finite-work capture, or $`\alpha > 0`$ extension is proved in Package 290.
2. **Package 291 (`packet_291/REJECTED.md`):**
   - Temporary central work amplification does **not** certify capture: both isolated-bend preparations reverse sign and unload through the window ends, and for $`\sigma = 5`$ even the late peak unloads across all four $`b = 3`$ window variants by $`5.0625 P`$.
   - The temporary half-excess length ($`\approx 2.6`$) depends on phase, profile-step discretization, and splitting into two peaks; no intrinsic size or two-cycle unforced retention is established.
   - Descriptive window-harmonic projections at $`m = 0.8`$ exhibit different ratios from the periodic even-width probe; no monodromy matrix or isolated even eigenmode is constructed.
   - Global zero relative laboratory energy does **not** force $`\mathcal{E}_{\mathrm{core}} = 0`$ after waves depart (making Theorem 3.2(1) conditional), and crossing the normal-geometry injectivity gate or grid chord cutoff does **not** establish a PDE singularity or perpetual smoothness.
3. **Package 292 (`packet_292/REJECTED.md`):**
   - Tracking only the highest peak across frames fails when the first pure-width crest leaves the search aperture and a separate central pair emerges at $`i = 338`$; tracking gaps are never interpolated across.
   - Mirror-symmetric windows cannot yield opposite-sign $`a\Delta Q_3`$ pairs (exact half-plane symmetry forces equal signs in mirror windows and zero net charge per half-plane; charge sign also flips with window thickness $`R`$ and phase).
   - Peak-crest speed cannot be equated with material transport velocity: on $`i = 306..319`$ ($`b = 0.6`$), Theorem 4.1(2) excludes shared full work between the endpoints ($`G \ge 0.4864`$). Conversely, vanishing 1D label overlap does not rule out 2D through-thickness shear circulation, and constant comoving work alone does not prove binding (refuted by the exact rigid equatorial free wave of Theorem 4.2(2)).
   - Replacing a localized profile by a stationary re-tuned breather thickness violates traction balance (Theorem 3.2(2)), and substituting $`W`$ for $`E`$ in the first-moment identity fails because their fluxes differ by $`a \mathbf{j}_3`$.
4. **Package 293 (`packet_293/REJECTED.md`):**
   - Setting $`\phi_t = a`$ at non-zero spatial gradient violates pointwise canonical neutrality $`q_3 = q_0`$; all neutral-start setups are formulated strictly in canonical momenta.
   - Restricting to the equator at $`\alpha = 0`$ forces $`Q_R = Q_L = 0`$ at $`P = 0`$: opposite-sign local pieces inside one front are not separated asymptotic charges, and computing energy alone via longitudinal characteristics does not prove unloading without the intrinsic sine-Gordon angle control of Theorem 5.1(1).
   - At $`\alpha > 0`$, equatorial simple waves suffer $`O(1/\lvert\varepsilon\rvert)`$ characteristic crossing; analytic continuation past loss of smoothness is rejected.
   - In open 3D space, measuring only the slow interior part reverses the sign relative to the full half-space sum as $`R`$ varies, dropping transverse gradients from $`S`$ in Theorem 5.2(2) is invalid even at $`\alpha = 0`$, and the linear-limit directional sign cannot be automatically extrapolated to $`t \to \infty`$ at fixed finite amplitude $`\varepsilon > 0`$.
5. **Curated Primary-Archive Provenance (`PAPER_LXXVIII_PRIMARY_INPUTS.zip`):**
   - All `50` omitted source `SHA256SUMS` entries across Packages 290–293 (`FREEZE.md`, `REPRO.md`, `packet_290/COMPARE.md`, `packet_290/README.md`, `packet_293/README.md`, auxiliary `.sha256` digests, `science/*` scripts, Jupyter notebooks, `profile.svg` plots, and `source table` bundles) are itemized by exact SHA-256 digest in `manifest.json`; all `50` clean verbatim top-level `.md` records and all `15` verbatim primary `raw/*.json` and `raw/*.json.gz` certificates (`70` ZIP members total with `4` package `SHA256SUMS` and `manifest.json`) are bundled verbatim and verified byte-for-byte against the four sealed commits.

### 6.2 `OPEN` Ledger (Table 17)

*Table 17. Consolidated `OPEN` ledger across Packages 290–293 (`15` open problems; every primary archive path is verified present inside `PAPER_LXXVIII_PRIMARY_INPUTS.zip` with strict `open` polarity).*

| ID | Pkg | Status | Primary Archive Path | Open Problem Statement |
|---|---|---|---|---|
| `O290-1` | `290` | `open` | `packet_290/OPEN.md` | Compute $`\Lambda_1(a, k)`$ and $`\Lambda_n`$ for the first few cycles including outgoing acoustic radiation, and determine whether projected column work changes sign within the first cycles at $`k = 1/3`$ (whereas the intrinsic normal-length sign at return slices is already fixed by Theorem 2.1(2)). |
| `O290-2` | `290` | `open` | `packet_290/OPEN.md` | Establish a uniform validity interval in $`(\varepsilon, n)`$, especially the crossover from fixed $`n`$ to $`n = O(1/\varepsilon)`$ where redistribution and layer deformation back-react; the $`n^2`$ coefficient growth does not determine the saturation time. |
| `O290-3` | `290` | `open` | `packet_290/OPEN.md` | Reconcile the long-wavelength cycle law with nonlinear GPU evolutions as transverse period grows (including reverse transfer after concentration, one vs. two transverse axes, multiple normal-tube radii, and full flux accounting); for $`\alpha > 0`$, first verify survival of the flat oscillating carrier. |
| `O290-4` | `290` | `open` | `packet_290/OPEN.md` | Determine whether work concentrated along normals is captured or represents a reversible stage of free exchange; the $`Y`$-periodic state studied here remains spatially extended. |
| `O291-1` | `291` | `open` | `packet_291/OPEN.md` | Determine whether any localized remnant survives after central unloading in $`\sigma = 5`$: resolve late gradients, track both outward peaks in $`(X, Y)`$ with comoving fluxes, laboratory energy, $`\int S_x^2/e_1`$, and the stress-virial boundary term of Theorem 3.2(1), and test two full unforced cycles of stable width across distinct $`\sigma`$. |
| `O291-2` | `291` | `open` | `packet_291/OPEN.md` | Determine whether the even block on the open $`X`$-line possesses a genuine localized growing eigenmode by constructing its spectral projector, response to phase/width derivatives, and quadratic coupling from odd shifts across neighboring wavenumbers beyond a single $`m = 0.8`$ six-cycle probe. |
| `O291-3` | `291` | `open` | `packet_291/OPEN.md` | Establish the effects of an active second transverse axis, positive $`\alpha > 0`$, and loss of the exact flat breather carrier (first testing unperturbed flat evolution at $`\alpha > 0`$); Theorem 3.1(2) neither excludes local stability on a fixed patch at $`\alpha = 0`$ nor proves stability at $`\alpha > 0`$. |
| `O292-1` | `292` | `open` | `packet_292/OPEN.md` | Determine whether a self-sustaining surplus persists after the final discernible inflow on the late pure-width pair via nested late-gradient refinement, scale variation at conserved integral, full-thickness 2D currents/stresses, and at least two unforced cycles with phase return of $`(N, \Pi)`$ relative to the flat layer. |
| `O292-2` | `292` | `open` | `packet_292/OPEN.md` | Determine the late-time evolution of the equal-budget opposite-onset diffeomorphism pair of Theorem 4.2(3): whether both initial maps excite the same even growing channel with opposite phase or distinct dynamical channels. |
| `O292-3` | `292` | `open` | `packet_292/OPEN.md` | Construct a full 2D transport diagnostic along $`F/w`$ (with small $`w`$ control) to test whether through-thickness velocity shear retains a fraction of full work inside windows not excluded by Theorem 4.1(2)'s causal gap $`G > 0`$. |
| `O292-4` | `292` | `open` | `packet_292/OPEN.md` | Extend the layer-transport analysis beyond one active transverse axis, inversion symmetry, and $`\alpha = 0`$ (noting that only Theorem 4.1(1)'s pointwise causal work-flux inequality already holds for all $`\alpha \ge 0`$ in 3+1D). |
| `O293-1` | `293` | `open` | `packet_293/OPEN.md` | Determine what lives inside the compensating interior between the exact fronts of Theorem 5.1: distinguish dispersive spreading from a fixed-width interior remnant via the sine-Gordon scattering decomposition on the constructed neutral loop together with reconstruction of $`U`$ and full work $`w`$. |
| `O293-2` | `293` | `open` | `packet_293/OPEN.md` | Determine whether the 3D directional sign law of Theorem 5.2(2) survives when $`t \to \infty`$ is taken at fixed finite amplitude $`\varepsilon > 0`$ (requiring uniform control of the axial-current remainder), together with transverse stability of the planar construction, finite-aperture long-time limits, and emergence of any closed inertial body. |
| `O293-3` | `293` | `open` | `packet_293/OPEN.md` | Extend unloading beyond the strict graph class $`0 < A, B_{\mathrm{ch}} < 1`$ (including vanishing target derivative or loss of graph representation), determine the nonlinear $`\alpha > 0`$ fate of the latitude-loop data, and resolve the next odd order on the equatorial zero curve of Theorem 5.2(1). |
| `O293-4` | `293` | `open` | `packet_293/OPEN.md` | Determine whether any dynamical mechanism selects charge quantization, a universal intrinsic size, or stability under general 3D deformations, since identical total energy is compatible with different transferred charges in Theorems 5.1–5.2. |

---
