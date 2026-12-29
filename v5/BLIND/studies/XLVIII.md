# Study XLVIII

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. Local notation, section and equation numbers belong to this study. Verify the action and the exterior in each argument. The common starting point is [A–C](../base/CORE.md). References to original tables and computations describe the source edition. A missing line is marked below.

## 1. Action, Field Kinematics, and Verification Architecture

All dynamical, static, canonical-measure, and topological statements belonging directly to the $`S^2`$ sigma model in this monograph refer strictly to the unmodified, potential-free determinantal Lagrangian density on four-dimensional Minkowski spacetime $`\mathbb{R}^{1,3}`$ (signature $`-+++`$, $`c = 1`$),

```math
\mathcal{L}_\alpha(N, \partial N) = -\bigl[F_\alpha(D) - F_\alpha(b)\bigr], \qquad F_\alpha(D) = \frac{\sqrt{D} + \alpha D}{1 + 2\alpha}, \qquad N(t,x) \in S^2 \subset \mathbb{R}^3,
```

with $`\alpha \ge 0`$, $`d = 1 + 2\alpha`$, and quiet uniform vacuum normalization $`b = 1`$ (where $`F_\alpha(1) = (1 + \alpha)/(1 + 2\alpha)`$ and $`F_\alpha'(1) = \frac{1}{2}`$; background equatorial precession replaces $`b = 1`$ by $`b = 1 - a^2 \in (0, 1)`$). Writing $`U = N_t`$ and $`B_i = \partial_i N`$ ($`i = 1, 2, 3`$), the exact four-dimensional determinantal invariant is

```math
D = -\det(\eta_{\mu\nu} + \partial_\mu N \cdot \partial_\nu N) = \det_{T_N S^2}\!\left(I_2 + \sum_{i=1}^3 B_i B_i^{\mathsf{T}} - U U^{\mathsf{T}}\right) = 1 + \lvert \nabla N \rvert^2 - \lvert N_t \rvert^2 + \frac{1}{2}\sum_{i,j=1}^3 \lvert \partial_i N \times \partial_j N \rvert^2 - \sum_{i=1}^3 \lvert N_t \times \partial_i N \rvert^2.
```

Package 172 (Section 4) additionally studies an explicitly defined standalone linear 1+1D subcritical dissipative layer equation (`archive_172/SUBCRITICAL_GAUGE_RECIPROCITY_AND_COMOVING_RECTIFICATION.md`) whose scope is explicitly isolated from the unmodified nonlinear $`\mathcal{L}_\alpha`$ PDE. No unproved bridge between auxiliary models and full free nonlinear evolution is assumed anywhere.

Throughout this monograph:
- **Tier I (Continuum Theorems):** Analytical theorems proved from $`\mathcal{L}_\alpha`$ (and the explicitly stated standalone layer equation in Theorem 4.2), with complete hypotheses matching the sealed `RESULT.md`, `OPEN.md`, and `REJECTED.md` boundaries of Packages 170–173.
- **Tier II (Verified Certificates, Tables 1–8):** Every numeric token in every row and column of Tables 1–8 is sign-sensitively bound by `verify_paper_xlviii.py` directly against `PAPER_XLVIII_PRIMARY_INPUTS.zip`, with strict outward-only rounding on all certified lower enclosures and negative curvature upper bounds.
- **Tier III (Exclusions & `OPEN` Ledger, Section 6 & Table 9):** Every refuted claim, negative numerical control, discretization rejection, and unclosed continuum problem across Packages 170–173 is preserved explicitly with verified `archive_170..173/` provenance.

---

<a id="p170"></a>
## 2. Legendre Asymmetry, Rank-2 Trace Inversion, Prescribed Floquet Growth, and 3D Scaling Equipartition (Package 170)

### Tier I — Exact Continuum Results

**Theorem 2.1 (Global Legendre Smoothness, Strict Axial Asymmetry for $`\alpha > 0`$, and 3D Radial Integral Dichotomy).**
*Set $`d = 1 + 2\alpha`$ ($`\alpha \ge 0`$) and $`D = 1 + v^2 - u^2 > 0`$ ($`u \in (-\sqrt{1 + v^2}, \sqrt{1 + v^2})`$). The canonical momentum map $`p(u, v) = u(D^{-1/2} + 2\alpha)/d`$ satisfies $`p_u = [(1 + v^2)D^{-3/2} + 2\alpha]/d > 0`$ and diverges to $`\pm\infty`$ at the interval endpoints, so $`u(p, v)`$ is jointly smooth and uniquely attains the Legendre supremum $`H_\alpha(p, v) = \sup_u [p u - \mathcal{L}_\alpha(u, v)]`$.*
1. *(Strict axial asymmetry.) At $`\alpha = 0`$, $`H_0(p, v) = \sqrt{(1 + p^2)(1 + v^2)} - 1`$ is identically symmetric: $`H_0(X, 0) \equiv H_0(0, X)`$. For every finite $`\alpha > 0`$ and every $`X > 0`$, $`H_\alpha(0, X) = (\sqrt{1 + X^2} - 1 + \alpha X^2)/d`$, whereas $`H_\alpha(X, 0)`$ is bounded strictly below $`H_\alpha(0, X)`$ by convex-combination incompatibility of the unique optimizers $`X/\sqrt{1 + X^2} \neq X`$ of $`1 - \sqrt{1 - u^2}`$ and $`u^2/2`$. In parametric form $`y = u/\sqrt{1 - u^2}`$, $`dX = y + 2\alpha y/\sqrt{1 + y^2}`$ and $`dH_\alpha(X, 0) = \sqrt{1 + y^2} - 1 + \alpha y^2/(1 + y^2)`$, yielding*

```math
H_\alpha(0, X) - H_\alpha(X, 0) = \frac{\alpha}{4(1 + 2\alpha)^2} X^6 + O(X^8) > 0 \qquad (\alpha > 0,\ X > 0),
```

   *while as $`X \to +\infty`$, $`H_\alpha(X, 0) = X - F_\alpha(1) + O(X^{-1})`$ versus $`H_\alpha(0, X) = (\alpha X^2 + X - 1 + O(X^{-1}))/d`$. (At $`\alpha = 0`$, the sixth-order difference coefficient vanishes and the normalized ratio to it is undefined.)*
2. *(3D radial integral dichotomy.) For the radial integrals $`U_1(\alpha) = 4\pi\int_0^\infty r^2 H_\alpha(r^{-2}, 0)\,dr`$ and $`U_2(\alpha, \varepsilon) = 4\pi\int_\varepsilon^\infty r^2 H_\alpha(0, r^{-2})\,dr`$ ($`\varepsilon > 0`$), $`U_1(\alpha)`$ is finite for every $`\alpha \ge 0`$ with exact root value $`U_1(0) = \frac{2}{3}\sqrt{\pi}\,\Gamma(1/4)^2`$, whereas for every $`\alpha > 0`$,*

```math
U_2(\alpha, \varepsilon) = \frac{4\pi\alpha}{(1 + 2\alpha)\varepsilon} + \frac{U_1(0)}{1 + 2\alpha} - \frac{4\pi}{1 + 2\alpha}\int_0^\varepsilon \bigl(\sqrt{1 + r^4} - r^2\bigr)\,dr = \frac{4\pi\alpha}{d\,\varepsilon} + \frac{U_1(0)}{d} - \frac{4\pi\varepsilon}{d} + \frac{4\pi\varepsilon^3}{3d} + O(\varepsilon^5),
```

   *exhibiting a simple $`O(\varepsilon^{-1})`$ pole with residue $`4\pi\alpha/(1 + 2\alpha)`$ approached from below by $`-4\pi\varepsilon/d`$.*

**Theorem 2.2 (Rank-2 Pullback Trace Identity, Global Static Smooth Finite-Work No-Go at $`\alpha = 0`$, and Exact Ray Inversion Threshold).**
*Because $`dN(x)`$ maps into the 2D tangent plane $`T_{N(x)} S^2`$, $`\mathrm{rank}(\eta^{-1} h) \le 2`$ everywhere (all $`3\times 3`$ and $`4\times 4`$ minors vanish and the Pfaffian of $`F = l \wedge m`$ vanishes identically, $`F \wedge F = 0`$, even in Lorentzian signature). On any 3D static slice with spatial pullback eigenvalues $`u \ge v \ge 0`$, set $`X = \sqrt{1 + u}`$, $`Y = \sqrt{1 + v}`$, $`D = X^2 Y^2`$, and $`\Sigma = \mathrm{tr}\,T_{\mathrm{sp}} + E = 2F_\alpha'(D)D[u/(1+u) + v/(1+v)] - 2E`$.*
1. *(Pointwise trace identity and $`\alpha = 0`$ smooth finite-work no-go.) Without assuming stationarity,*

```math
(1 + 2\alpha)\Sigma = 2 - \frac{X}{Y} - \frac{Y}{X} + 2\alpha u v = -\frac{(X - Y)^2}{XY} + 2\alpha u v.
```

   *At $`\alpha = 0`$, $`\Sigma \le 0`$ pointwise everywhere. For any smooth static finite-work critical map $`N : \mathbb{R}^3 \to S^2`$ at $`\alpha = 0`$, internal target-preserving cutoff-flow variations $`\chi(\lvert x\rvert/R)x`$ vanish as $`R \to \infty`$ (since $`XY u/(1+u) \le 2(XY - 1)`$), enforcing zero scale variation $`\int_{\mathbb{R}^3} \Sigma = \int_{\mathbb{R}^3} E`$, hence $`E \equiv 0`$, $`X = Y \equiv 1`$, and $`N`$ is constant.*
2. *(Exact ray inversion threshold $`\varepsilon_c(\alpha)`$.) Along any ray $`v = \varepsilon u`$ ($`u > 0`$, $`\varepsilon \in [0, 1]`$), $`(1 + 2\alpha)\Sigma = u^2[2\alpha\varepsilon - \Phi_\varepsilon(u)]`$ where $`\Phi_\varepsilon(u) = (1 - \varepsilon)^2/[XY(X + Y)^2]`$ decreases strictly from $`(1 - \varepsilon)^2/4`$ to $`0`$ for every $`0 \le \varepsilon < 1`$ (and vanishes identically, $`\Phi_1(u) \equiv 0`$, at $`\varepsilon = 1`$). Defining*

```math
\varepsilon_c(\alpha) = 1 + 4\alpha - 2\sqrt{2\alpha(1 + 2\alpha)} = \frac{1}{1 + 4\alpha + 2\sqrt{2\alpha(1 + 2\alpha)}} \in (0, 1),
```

   *for every $`\alpha > 0`$: (i) at $`\varepsilon = 0`$, $`\Sigma < 0`$ for all $`u > 0`$; (ii) for $`0 < \varepsilon < \varepsilon_c(\alpha)`$, $`\Sigma`$ changes sign exactly once from negative to positive at a unique root $`u_{\mathrm{inv}}(\alpha, \varepsilon) > 0`$, which for fixed $`\varepsilon \in (0, 1)`$ obeys $`u_{\mathrm{inv}} = \frac{1 - \sqrt{\varepsilon}}{\sqrt{2\alpha}\,\varepsilon^{3/4}}(1 + O(\sqrt{\alpha}))`$ as $`\alpha \downarrow 0`$; (iii) for $`\varepsilon_c(\alpha) \le \varepsilon \le 1`$ (including exact equality $`\varepsilon = \varepsilon_c`$, where the root degenerates to the boundary $`u = 0`$), $`\Sigma > 0`$ strictly for all $`u > 0`$.*

**Theorem 2.3 (Two-Speed Dispersion Peak, Exact $`(1 - b)`$ Resonance Cancellation, Prescribed Floquet Growth vs $`\alpha = 0`$ Control, and Fixed-Profile 3D Derrick Scaling Equipartition).**
1. *(Two-speed peak and $`(1 - b)`$ cancellation.) Linearizing around the constant equatorial orbit $`\varphi = a t`$ ($`a^2 = 1 - b`$, $`0 < b < 1`$) yields transverse and longitudinal dispersions $`\omega_1^2 = a^2 + b k^2`$ and $`\omega_2^2 = c^2 k^2`$ with $`c^2 = b(1 + 2\alpha\sqrt{b})/(1 + 2\alpha b^{3/2})`$. For every $`\alpha > 0`$, the relative splitting $`R = (c^2 - b)/b = 2\alpha\sqrt{b}(1 - b)/(1 + 2\alpha b^{3/2}) > 0`$ attains its unique maximum on $`(0, 1)`$ at the unique root of $`1 - 3b - 4\alpha b^{3/2} = 0`$, namely $`b_*(\alpha) = \frac{1}{3} - \frac{4\alpha}{9\sqrt{3}} + O(\alpha^2)`$. Solving $`c k = 2\omega_1(k/2)`$ cancels $`(1 - b)`$ identically for every $`0 < b < 1`$ and $`\alpha > 0`$, giving*

```math
k_{\mathrm{res}}^2(\alpha, b) = 4 + \frac{2}{\alpha b^{3/2}}, \qquad \lim_{b\uparrow 1} k_{\mathrm{res}}(\alpha, b) = k_*(\alpha) = \sqrt{4 + \frac{2}{\alpha}},
```

   *whereas at $`b = 1`$ the matching relation degenerates to an identity for all $`k`$, and at $`\alpha = 0, 0 < b < 1`$ no finite resonance exists.*
2. *(Prescribed sinusoidal Floquet slope vs $`\alpha = 0`$ neutral control.) Under prescribed traveling equatorial modulation $`\varphi_t = a(1 + \varepsilon\cos y)`$, $`q = \varphi_x = -(a/c)\,\varepsilon\cos y`$ where $`y = k_p(x - ct)`$ (satisfying $`\varphi_t = a - c q`$ and phase integrability $`\omega_p = c k_p`$) at $`k_p = k_{\mathrm{res}}`$, the transverse Floquet monodromy obeys*

```math
\lim_{\varepsilon\downarrow 0}\frac{\ln\lvert\lambda\rvert_{\max}}{\varepsilon} = \frac{2\pi a^2}{c^2 k_{\mathrm{res}}^2}\!\left[1 + \frac{a^2}{b(1 + 2\alpha\sqrt{b})}\right].
```

   *At $`\alpha = 0`$ ($`c^2 = b`$), the traveling modulation is an exact solution of the free equatorial equation and the comoving gradient coefficient $`f(b - c^2)/2`$ vanishes identically, rendering the comoving quadratic energy strictly positive definite on every finite Galerkin truncation (neutral multipliers $`\lvert\lambda\rvert = 1`$). By contrast, at $`\alpha > 0`$ the prescribed sinusoid violates the free equatorial PDE at $`O(\varepsilon^2)`$; thus the positive Floquet multiplier certifies growth on the prescribed pump, not unbounded free evolution (tested dynamically in Section 5).*
3. *(Fixed-profile 3D Derrick scaling equipartition and tail-asymptotic dichotomy.) For any fixed 3D invariant pair $`(S, j) = (I_2, \sqrt{I_4})`$ with strictly positive finite integrals $`S_0 = \int S`$, $`A_1 = \int j`$, $`A_2 = \int j^2`$ (note: positivity of $`S_0`$ is essential, since $`S \equiv 0, j \neq 0`$ allows infimum $`0`$ as $`\lambda \to \infty`$), scaling $`x \mapsto x/\lambda`$ yields $`(1+2\alpha)E_\alpha(\lambda; b) = \sqrt{b}\,\lambda J(\lambda^2) + b\alpha(\lambda S_0 + A_2/\lambda)`$ where $`J(t) = \int(\sqrt{t^2 + tS + j^2} - t) \to A_1`$ as $`t \downarrow 0`$. For every global minimizer $`\lambda_*(\alpha)`$ at $`b = 1`$ as $`\alpha \downarrow 0`$,*

```math
\lambda_*(\alpha) = \sqrt{\frac{\alpha A_2}{A_1}}\bigl(1 + o(1)\bigr), \qquad f_{\alpha D}(\alpha) \to \frac{1}{2}, \qquad \kappa_\pm(\alpha) = \left.\partial_b^{\pm}\ln E_{\inf}(\alpha; b)\right|_{b=1} \to \frac{3}{4},
```

   *where one-sided derivatives accommodate any finite-$`\alpha`$ non-uniqueness of $`\lambda_*`$, in contrast to the weak-field ($`I_4 = 0`$, fixed $`\lambda`$) quadratic sensitivity $`(1 + 4\alpha)/[2(1 + 2\alpha)] \to 1/2`$. Whenever $`S = 2j`$ pointwise (e.g., both the standard Hopf map $`A_1 = 16\pi^2, A_2 = 32\pi^2`$ and the Gaussian pair), $`J(t) \equiv A_1`$ identically, giving exact $`f_{\alpha D} - 1/2 = \alpha/(1 + 2\alpha)`$ and $`\kappa - 3/4 = \alpha/[2(1 + 2\alpha)]`$ independent of tail decay. For the smooth geometric control ($`S \ge 2j`$), $`f_{\alpha D} - 1/2 = +O(\alpha) > 0`$; conversely, for the literal third exponential pair (which has a Cartesian cusp at $`r = 0`$ and violates $`S \ge 2j`$ for $`r > 4\ln(5\sqrt{10})`$), $`J'(t) \sim -4\pi R_t^3/3`$ forces approach from below,*

```math
f_{\alpha D} - \frac{1}{2} \sim -\frac{2\pi A_2}{3 A_1^2 (0.75)^3}\,\alpha\bigl[\ln(1/\alpha)\bigr]^3 < 0 \qquad (\alpha \downarrow 0).
```

### Tier II — Primary-Verified Data Tables (Package 170)

#### Table 1. Package 170: Legendre Axial Asymmetry, 3D Radial Integrals ($`U_1`$, $`U_2`$), and Rank-2 Trace Inversion Threshold $`\varepsilon_c(\alpha)`$

| Sector / Benchmark | Parameters | Primary Value A | Primary Value B | Control / Exact Limit / Residual |
|---|---|---|---|---|
| Legendre axial asymmetry | $`X = 0.001, 0.1`$; $`\alpha = 0.003095, 0.1, 1`$ | ratio to $`\alpha X^6/(4d^2)`$ at $`X = 0.001`$: `0.999998509`, `0.999998750`, `0.999999500` | ratio at $`X = 0.1`$: `0.985269038`, `0.987619113`, `0.995028218` | $`\alpha = 0`$ diff: `0.0` |
| 3D finite integral $`U_1(\alpha)`$ | `32` panels; $`\alpha = 0, 0.003095, 0.1, 1`$ | $`U_1`$: `15.53265969`, `15.53751210`, `15.67018897`, `16.19177238` | max ref err ($`\alpha = 0, 1`$): `2.839932e-15`, `5.139767e-15` | exact $`\frac{2}{3}\sqrt{\pi}\Gamma(1/4)^2 = 15.53265969`$ |
| 3D pole integral $`U_2(\alpha, \varepsilon)`$ | $`\varepsilon = 10^{-5}`$; $`\alpha = 0, 0.003095, 0.1, 1`$ | $`U_2`$: `15.53253403`, `3880.802074`, `104732.6989`, `418884.1980` | scaled $`\varepsilon U_2`$ ($`\alpha > 0`$): `0.038653650`, `1.047197550`, `4.188790204` | limit $`4\pi\alpha/d`$: `0.038653651`, `1.047197551`, `4.188790205` |
| Rank-2 jets (`1200` $`\times`$ 3D, 4D) | 3D & 4D jet checks | max $`\sigma_3`$ (3D, 4D): `4.458159e-16`, `5.548387e-16` | 4D Pfaffian `3.552714e-15`; minors `1.653445e-15` | 3D trace errs: `3.996803e-15`, `6.155703e-10` |
| Ray inversion ($`\varepsilon = 0.1`$) | $`\alpha = 0.01, 0.003095, 0.001, 0.0001`$ | $`\varepsilon_c(\alpha)`$: `0.754342863`, `0.854540637`, `0.914467883`, `0.972112900` | $`u_{\mathrm{inv}}`$: `23.1215165`, `44.6919842`, `81.7353901`, `267.588652` | $`\Sigma(\varepsilon_c)`$ ($`\alpha = 0.01, 0.003095`$): `2.288210e-05`, `8.542098e-06` |

#### Table 2. Package 170: Two-Speed Dispersion Peak, Prescribed Floquet Growth vs $`\alpha = 0`$ Control, and Fixed-Profile 3D Derrick Scaling

| Sector / Benchmark | Parameters | Primary Metric A | Primary Metric B | Control / Asymptotic / FD Check |
|---|---|---|---|---|
| Two-speed dispersion ($`b = 1/3`$) | $`\alpha = 0.003095, 0.1, 1.0`$ | $`b_*(\alpha)`$: `0.332541982`, `0.310287847`, `0.207398306` | $`k_{\mathrm{res}}`$: `57.98079133`, `10.38860185`, `3.79371913` | $`k_*(\alpha)`$: `25.49908928`, `4.89897949`, `2.44948974` |
| Prescribed Floquet ($`\alpha = 0.003095`$) | $`b = 1/3`$; $`\varepsilon = 0.08, 0.02, 0.00125`$ | 3-harm peak $`x_3`$: `0.98445850`, `0.99902986`, `0.99999620` | 3-harm slope: `0.011405371`, `0.011175760`, `0.011160935` | 1-harm $`\varepsilon = 0.00125`$: `0.011160944`; limit `0.011160877` |
| Neutral Floquet control ($`\alpha = 0`$) | $`b = 1/3`$; $`\varepsilon = 0.08, 0.00125`$ | $`\Delta\rho`$: `1.554312e-15`, `3.211875e-13` | 3-harm slope: `1.665335e-14`, `2.568612e-10` | exact neutral $`x_1 = x_3 = 1.0`$ |
| 3D Derrick scaling ($`\alpha = 10^{-5}`$) | `hopf`, `gauss`, `smooth` ($`N = 128`$) | $`\lambda_*`$: `0.004472091`, `0.001880283`, `0.000787831` | $`f_{\alpha D}`$: `0.500010000`, `0.500010000`, `0.500310669` | $`\kappa`$: `0.750005000`, `0.750005000`, `0.750155334` |
| Non-geometric exponential tail | `given` ($`\alpha = 10^{-5}`$) & tail ($`\alpha = 10^{-64}`$) | $`\alpha = 10^{-5}`$: $`f = 0.500052257`$, $`\kappa = 0.750026129`$ | $`\alpha = 10^{-64}`$: $`J' = -32662510.6`$, $`\delta f = -3.426013\times 10^{-60}`$ | tail asymptote ratio at $`\alpha = 10^{-64}`$: `0.98560196` |

---

<a id="p171"></a>
## 3. Transition-Wall First Integral, Winding Unwinding, Quartic-Jacobian Cumulant Jump, and Null-Cone Solutions (Package 171)

### Tier I — Exact Continuum Results

**Theorem 3.1 (Transition-Wall Beltrami First Integral, Uniqueness, Exponential Tail, and Finite-Window Cartesian $`S^2`$ Drift).**
*For the equatorial precession background $`\omega = a \in (0, 1)`$, $`b = 1 - a^2`$, set $`g(\theta) = 1 - a^2\cos^2\theta \in [b, 1]`$, $`u = (\theta')^2`$, and $`D = (1 + u)g`$. The full covariant meridian equation $`(2g F_\alpha'(D)\theta')' = F_\alpha'(D)(1 + u)g_\theta`$ integrates via the Beltrami identity $`F_\alpha(D) - F_\alpha(b) - 2ug F_\alpha'(D) = 0`$ to*

```math
\sqrt{\frac{g}{1 + u}} + \alpha g(1 - u) = \sqrt{b} + \alpha b.
```

*Because the left-hand side has strictly negative $`u`$-derivative on $`u \ge 0`$, exceeds $`\sqrt{b} + \alpha b`$ at $`u = 0`$ for all $`g > b`$, and tends to $`0`$ ($`\alpha = 0`$) or $`-\infty`$ ($`\alpha > 0`$) as $`u \to \infty`$, it determines a unique smooth $`u(g) > 0`$ vanishing at $`g = b`$ with $`u_g(b) = 1/b`$. Inverting $`x(\theta) = \int_{\pi/2}^\theta u(g(h))^{-1/2}\,dh`$ yields the unique increasing pole-crossing wall (up to spatial translation) for every $`a \in (0, 1)`$ and $`\alpha \ge 0`$, with exact exponential tail decay rate $`a/\sqrt{b}`$ on both ends. At the pole center ($`\theta = \pi/2, g = 1`$), $`X = D(0)`$ solves $`X^{-1/2} + \alpha(2 - X) = \sqrt{b} + \alpha b`$, giving the local fixed-$`b`$ expansion $`X(0) = 1/b`$, $`X'(0) = -2a^4 b^{-5/2}`$. In full 6-component Cartesian $`S^2`$ evolution on $`t \in [0, 32]`$, the unperturbed wall ($`\delta = 0`$) remains stationary, whereas finite tilt $`\delta > 0`$ produces resolved finite-window drift whose velocity varies between $`[16, 24]`$ and $`[24, 32]`$ (not establishing an asymptotic $`t \to \infty`$ limit).*

**Theorem 3.2 (Periodic Winding Instability Threshold, Analytic Distinction Between $`F = D/2`$ and Pure Quadratic $`O(3)`$, and Reversible Finite-Window Pole Unwinding).**
1. *(Exact transverse dispersion and threshold $`\omega^2 \ge k^2`$.) Linearizing $`N = (\cos\vartheta\cos\Phi, \cos\vartheta\sin\Phi, \sin\vartheta)`$ around the rotating winding state $`\Phi = \omega t - k x`$ ($`D_0 = 1 + k^2 - \omega^2 > 0`$) decouples latitudinal perturbations $`\vartheta`$ with dispersion $`(1 + k^2)\Omega^2 - 2\omega k q\Omega - (1 - \omega^2)q^2 - (\omega^2 - k^2) = 0`$ and discriminant $`\Delta/4 = D_0 q^2 + (1 + k^2)(\omega^2 - k^2)`$. All transverse frequencies $`\Omega(q)`$ are real iff $`\omega^2 \ge k^2`$ (with secular linear growth of the $`q = 0`$ mode at $`\omega^2 = k^2`$). For static winding ($`\omega = 0`$), modes $`\lvert q\rvert < \lvert k\rvert`$ grow exponentially at exact rate $`\gamma = \sqrt{(k^2 - q^2)/(1 + k^2)}`$, while the static normalized trace satisfies $`-1 + 2k^2 F_\alpha'(1+k^2)/\{3[F_\alpha(1+k^2) - F_\alpha(1)]\} < -1/3`$ strictly for every finite $`\alpha \ge 0`$ and $`k \neq 0`$.*
2. *(Analytic inequivalence of $`\alpha \to \infty`$ and quadratic $`O(3)`$, and symmetry-certified reversible unwinding.) As $`\alpha \to \infty`$, $`\mathcal{L}_\alpha \to (1 - D)/2`$, which retains the quartic area term $`+\frac{1}{2}\lvert N_t \times N_x\rvert^2`$ and preserves the exact determinantal growth rate $`\gamma = \sqrt{8/13}`$ at $`(k, q) = (1.5, 0.5)`$ (whereas the pure quadratic $`O(3)`$ law $`\frac{1}{2}(\lvert N_t\rvert^2 - \lvert N_x\rvert^2)`$ gives $`\gamma = \sqrt{2}`$); in nonlinear evolution, the polynomial continuation $`(1 - D)/2`$ violates $`D > 0`$. For the exact reflection symmetry $`x \mapsto -x`$, $`N_y \mapsto -N_y`$ of smooth solutions, $`N_y(t, 0) \equiv 0`$, so every sign flip of $`N_x(t, 0)`$ forces a smooth pole crossing. At $`\alpha = 0.003095, \varepsilon = 10^{-4}`$ on $`t \in [0, 20]`$, rotating-frame finite differences ($`n = 200, 400, 800`$) and laboratory Fourier integration ($`n = 160, 320`$) resolve two pole crossings on $`[13.4, 13.5]`$ and $`[18.0, 18.1]`$ reversing winding $`-3 \to -1 \to -3`$; reducing $`\varepsilon`$ to $`10^{-6}`$ shifts the first crossing to $`[19.3, 19.4]`$ and flips the $`[14, 20]`$ mean trace sign from $`+0.110803`$ to $`-0.282603`$.*

**Theorem 3.3 (Quartic-Jacobian Canonical Cumulant Jump $`3`$ vs $`5/2`$, Rigorous Interior-Peak Existence Enclosures, 3+1D Nilpotent Null-Cone Solutions, and Standing-Mode Frequency Shift).**
1. *(Exact quartic-Jacobian Legendre measure and non-perturbative $`3`$ vs $`5/2`$ jump.) Writing $`r = \lvert v\rvert`$, $`G = 1 + r^2`$, $`A = G I - v v^{\mathsf{T}}`$, $`Q = (\pi^{\mathsf{T}} A^{-1}\pi)^{1/2}`$, and $`\lvert A^{1/2} u\rvert = \sqrt{G}\tanh\xi`$, the canonical map satisfies $`\sinh\xi + 2\alpha\sqrt{G}\tanh\xi = d Q`$ and $`H = Q\sqrt{G}\tanh\xi + F_\alpha(G\,\mathrm{sech}^2\xi) - F_\alpha(1)`$ with exact canonical Jacobian $`\sqrt{\det A} = \sqrt{G}`$ and radial measure $`(2\pi)^2 Q\,dQ\,r\sqrt{G}\,dr`$. As $`\tau = \beta^{-1} \downarrow 0`$, quadratic localization gives $`C_\alpha(\tau) = \beta^2\mathrm{Var}_\beta H \to 2`$ for every $`\alpha \ge 0`$. As $`\tau \to \infty`$:*

```math
Z_0(\beta) = (2\pi)^2\frac{\beta + 2}{\beta^3}, \qquad C_0(\tau) = 3 - \frac{1}{(1 + 2\tau)^2} \xrightarrow{\tau\to\infty} 3,
```

   *whereas for every fixed $`\alpha > 0`$, rescaling $`(P, R) = \sqrt{\beta}(Q, r)`$ and dominated convergence prove*

```math
Z_\alpha(\beta) \sim (2\pi)^2 K_\alpha \beta^{-5/2}, \qquad K_\alpha = \frac{\sqrt{\pi}}{2}\!\left(1 + \frac{1}{\sqrt{2}}\right)\sqrt{\frac{1 + 2\alpha}{\alpha}}, \qquad \lim_{\tau\to\infty} C_\alpha(\tau) = \frac{5}{2}.
```

   *Omitting the Jacobian factor $`\sqrt{G}`$ changes the asymptotic scaling to $`\beta^{-2}\ln(1/\beta)`$ and collapses the $`\tau \to \infty`$ limit to $`C_{\mathrm{red}} \to 2`$ in both branches ($`\alpha = 0`$ and $`\alpha > 0`$). By analyticity of $`Z_\alpha(\beta)`$ and rigorous outward-rounded rectangular lower enclosures on $`[0, 128]^2`$ with certified tail bounds $`< 10^{-12}`$, $`C_\alpha(\tau)`$ strictly exceeds $`5/2`$ at an interior point for all three tested $`\alpha \in \{0.003095, 0.1, 1.0\}`$ (and exceeds $`2.90`$ at $`\alpha = 0.003095`$: $`C(3.0) \ge 2.911852`$), proving existence of a strict interior maximum (global uniqueness remains open).*
2. *(Exact 3+1D nilpotent null-cone family and equatorial standing-wave shift.) For any $`C^2`$ curve $`n : \mathbb{R} \to S^2`$ and any null covector $`k_\mu k^\mu = 0`$ in $`\mathbb{R}^{1,3}`$, the field $`N(x) = n(k_\mu x^\mu)`$ yields $`A = \eta^{-1} h = \lvert n'\rvert^2 k^\sharp \otimes k`$ satisfying $`A^2 = 0`$, $`\mathrm{tr}\,A = 0`$, $`D = \det(I + A) \equiv 1`$, $`(I + A)^{-1} = I - A`$, $`J^\mu = -k^\mu n'`$, and exact full three-component current conservation $`\partial_\mu J^\mu = -k^\mu k_\mu n'' \equiv 0`$ for every $`\alpha \ge 0`$ and every latitude (local PDE identity; plane profiles have infinite total work on $`\mathbb{R}^3`$). Conversely, a nonzero standing wave on any constant non-equatorial latitude $`\theta_0 \notin \{0, \pm\pi/2\}`$ violates the transverse equation $`-2F'(D)\sin\theta_0\cos\theta_0(\Phi_x^2 - \Phi_t^2) = 0`$. On the equator ($`\theta = 0`$), third-order normal-form expansion and Whitham averaging both prove*

```math
\frac{\omega}{k_0} = 1 + c_2(\alpha)(k_0 A)^2 + O(A^4), \qquad c_2(\alpha) = -\frac{1}{4(1 + 2\alpha)},
```

   *reducing to $`-1/4`$ at $`\alpha = 0`$ and $`0`$ as $`\alpha \to \infty`$ (without proving infinite-time exact periodicity at arbitrary finite amplitude).*

### Tier II — Primary-Verified Data Tables (Package 171)

#### Table 3. Package 171: Transition-Wall Beltrami First Integral, Cartesian $`S^2`$ Drift, and Periodic Winding Controls

| Sector / Benchmark | Parameters | Primary Metric A | Primary Metric B | Control / Symmetry / Energy Error |
|---|---|---|---|---|
| Transition wall ($`a = 0.30, 0.60`$) | $`\alpha = 0, 0.003095, 0.1`$ | $`D(0)`$ ($`a = 0.30`$): `1.09890110`, `1.09883808`, `1.09723590` | $`D(0)`$ ($`a = 0.60`$): `1.56250000`, `1.56008382`, `1.50672473` | max ODE err ($`a = 0.60, \alpha = 0.1`$): `4.633963e-14` |
| Cartesian $`S^2`$ tilt drift ($`n = 1921`$) | $`\delta = 0, 0.05, 0.2, 0.5`$ | $`v_{[16,24]}`$: `7.835250e-32`, `0.04759155`, `0.18877539`, `0.47539431` | $`v_{[24,32]}`$: `-6.239087e-33`, `0.04999699`, `0.20200763`, `0.46909547` | max $`\lvert\Delta E\rvert`$ ($`\delta = 0.5`$): `1.010036e-11` |
| Rotating-frame winding ($`n = 800`$) | $`\varepsilon = 10^{-4}`$; $`\mathcal{L}_\alpha`$ (`kind=1`) vs $`O(3)`$ (`kind=2`) | $`\gamma`$: `0.784464452` ($`\sqrt{8/13}`$) vs `1.414182965` ($`\sqrt{2}`$) | post-trace $`[14, 20]`$: `0.110802750` vs `-0.333331387` | $`\min D`$: `0.30477355`, `1.0`; $`\lvert\Delta E\rvert \le 8.437695\times 10^{-15}`$ |
| Lab Fourier & small-$`\varepsilon`$ / $`F=D/2`$ | Fourier $`n = 320`$ ($`\varepsilon = 10^{-4}, 10^{-6}`$); $`F=D/2`$ ($`n = 400`$) | Fourier post-trace: `0.110802733`, `-0.282602686` | $`F = D/2`$ ($`\varepsilon = 10^{-4}`$): $`\gamma = 0.784464495`$, $`\min D = -4.742300`$ | Fourier $`\varepsilon = 10^{-4}`$ $`\lvert\Delta E\rvert = 4.731011\times 10^{-10}`$ (vs $`10^{-6}`$: `2.144021e-06`) |

#### Table 4. Package 171: Canonical Cumulant Limits, Outward-Rounded Interior-Peak Enclosures, 3+1D Null Waves, and Standing-Mode $`c_2(\alpha)`$

| Sector / Benchmark | Parameters | Primary Metric A | Primary Metric B | Rigorous Outward Bound / Control |
|---|---|---|---|---|
| Cumulant $`\tau = 10^6`$ (`dos` vs `proxy`) | $`\alpha = 0, 0.003095, 0.1, 1.0`$ | $`C_{\mathrm{dos}}`$: `3.00000000`, `2.50178061`, `2.50033147`, `2.50015211` | $`C_{\mathrm{proxy}}`$ (no $`\sqrt{G}`$): `2.06530044`, `2.04696324`, `2.05530825`, `2.05984498` | exact limits: `3`, `2.5` vs proxy `2` |
| Interior peak & lower enclosures | $`\alpha = 0.003095, 0.1, 1.0`$ | $`\tau_{\mathrm{peak}}`$: `3.03195936`, `1.35223869`, `1.63977588` | $`C_{\mathrm{peak}}`$: `2.94096901`, `2.70905491`, `2.58295577` | outward lower $`C_{\mathrm{lo}}`$: `2.911852`, `2.655684`, `2.523494` |
| Peak curvature upper bounds | $`\alpha = 0.003095, 0.1, 1.0`$ | test points $`\tau_0`$: `3.0`, `1.375`, `1.625` | exact $`C''(\tau_{\mathrm{peak}})`$: `-0.07976268`, `-0.11637099`, `-0.05917712` | outward upper $`C'' \le`$: `-0.079762`, `-0.116370`, `-0.059177` |
| 3+1D null-cone & standing $`c_2(\alpha)`$ | `480` null checks; $`n = 128`$, $`\alpha = 0, 0.003095, 0.1, 1, 5`$ | null max $`\lvert D - 1\rvert = 8.881784\times 10^{-16}`$; $`\lvert\partial J\rvert = 6.766135\times 10^{-12}`$ | $`c_2`$: `-0.24999940`, `-0.24846144`, `-0.20833299`, `-0.08333319`, `-0.02272721` | exact $`-1/[4(1+2\alpha)]`$: `-0.25`, `-0.24846202`, `-0.20833333`, `-0.08333333`, `-0.02272727` |

---

<a id="p172"></a>
## 4. Beltrami Finite-$`\alpha`$ Ceiling, Global Legendre Clamp, Standalone Layer Gauge Law, and Radial Winding Cones (Package 172)

### Tier I — Exact Continuum Results

**Theorem 4.1 (Beltrami Core Finite-$`\alpha`$ Determinant Ceiling, Cubic Asymptotics, and Crossover Scaling).**
*For the transition-wall core equation $`(1 + 2\alpha)\Phi(x) = \alpha x - x^{-1/2} + \sqrt{b} + \alpha b - 2\alpha = 0`$ ($`b \in (0, 1)`$), $`\Phi_x = (\alpha + \frac{1}{2} x^{-3/2})/d > 0`$ determines a unique root $`x_*(\alpha, b) \in (1, 1/b]`$ ($`x_*(0, b) = 1/b`$ exactly).*
1. *(Finite-$`\alpha`$ saturation ceiling and $`b \downarrow 0`$ dichotomy.) For every fixed $`\alpha > 0`$, letting $`y = \sqrt{X(\alpha)} > \sqrt{2}`$ be the unique positive root of $`y^3 - 2y = 1/\alpha`$ (given by Cardano's formula for $`\alpha \le 3\sqrt{6}/8`$ and $`2\sqrt{2/3}\cos[\frac{1}{3}\arccos(\frac{1}{2\alpha}(3/2)^{3/2})]`$ for $`\alpha > 3\sqrt{6}/8`$), every $`b \in (0, 1)`$ satisfies the strict ceiling $`x_*(\alpha, b) < X(\alpha)`$, with*

```math
X(\alpha) - x_*(\alpha, b) = \frac{\sqrt{b}}{\alpha + \frac{1}{2}X(\alpha)^{-3/2}} + O_\alpha(b), \qquad \lim_{b\downarrow 0} b\,x_*(\alpha, b) = \begin{cases} 1 & (\alpha = 0), \\ 0 & (\alpha > 0). \end{cases}
```

   *(No finite solution exists at the corner $`b = \alpha = 0`$; the value $`1`$ is the one-sided limit of the product.)*
2. *(Small-$`\alpha`$ cubic branch and matched crossover $`b = \alpha^{2/3} B`$.) Setting $`\varepsilon = \alpha^{2/3}`$ and $`z = \alpha^{1/3} y`$, the analytic branch solving $`z^3 - 2\varepsilon z = 1`$ has $`z(0) = 1`$ and vanishing $`\varepsilon^2`$ coefficient: $`z = 1 + \frac{2}{3}\varepsilon + 0\cdot\varepsilon^2 - \frac{8}{81}\varepsilon^3 + O(\varepsilon^4)`$, yielding*

```math
X(\alpha) = \alpha^{-2/3} + \frac{4}{3} + \frac{4}{9}\alpha^{2/3} - \frac{16}{81}\alpha^{4/3} + O(\alpha^2).
```

   *Under the distinguished crossover scaling $`b = \alpha^{2/3} B`$, $`x = \alpha^{-2/3} X_B`$, the core equation converges to $`X_B - X_B^{-1/2} + \sqrt{B} = 0`$, whose unique root interpolates smoothly from $`X_0 = 1`$ to $`X_B \sim 1/B`$ as $`B \to \infty`$.*

**Theorem 4.2 (Global Legendre Clamp Diffeomorphism, 3-Term Saturation Defect, and Standalone Subcritical Layer Wronskian Gauge Law).**
1. *(Global diffeomorphism and 3-term saturation defect.) For the 1D homogeneous speed-to-momentum map $`g(u) = u[(1 - u^2)^{-1/2} + 2\alpha]/d`$ on $`u \in (-1, 1)`$, $`g'(u) = [(1 - u^2)^{-3/2} + 2\alpha]/d \ge 1`$ and $`g(\pm 1^\mp) = \pm\infty`$, so $`u(p) = g^{-1}(p)`$ is a global smooth diffeomorphism onto $`(-1, 1)`$ with $`0 < u' \le 1`$, $`u'(0) = 1`$, $`u'' < 0`$ on $`p > 0`$, and strictly convex even conjugate $`H_\alpha(p) = p u(p) - L(u(p))`$. Writing $`u = \tanh s`$, $`\sinh s + 2\alpha\tanh s = dp`$, the saturation defect $`\delta(p) = 1 - u(p) = 2/(e^{2s} + 1)`$ expands analytically as $`p \to +\infty`$ as*

```math
\delta(p) = \frac{1}{2 d^2 p^2} + \frac{2\alpha}{d^3 p^3} + \frac{48\alpha^2 - 3}{8 d^4 p^4} + O_\alpha(p^{-5}), \qquad H_\alpha(p) = \lvert p\rvert - \frac{1 + \alpha}{d} + \frac{1}{2 d^2 \lvert p\rvert} + O_\alpha(\lvert p\rvert^{-2}),
```

   *with strictly positive $`p^{-3}`$ coefficient iff $`\alpha > 0`$ (and vanishing $`p^{-4}`$ term at $`\alpha = 1/4`$; because this is a $`p \to \infty`$ asymptotic, finite-$`p`$ partial-sum errors need not decrease monotonically at every $`p`$, e.g. at $`p = 1, \alpha = 0.1`$).*
2. *(Standalone linear dissipative layer Wronskian gauge law.) For the explicitly specified standalone 1+1D linear layer equation $`A\theta_{tt} + 2B\theta_{tx} + B'\theta_t - (C\theta_x)_x + \gamma A(\theta_t + \sigma v_s\theta_x) = 0`$ with $`C(x) > 0`$ everywhere and time-harmonic solutions $`u e^{-i\omega t}`$, the gauge transformation $`u = e^\Phi\psi`$, $`\Phi' = (-2i\omega B + \sigma\gamma A v_s)/(2C)`$, $`\Phi(-\infty) = 0`$ converts the operator into symmetric divergence form $`-(C\psi')' + V_\omega\psi = 0`$ with constant Wronskian $`C(\psi_+ \psi_-' - \psi_+' \psi_-)`$. Wherever finite scattering amplitudes $`t_\pm`$ exist (and for any real outgoing pole exclusion under $`1 + \sigma B v_s/C \ge 0`$, which holds on the benchmark profile since $`m(0) = \tanh 6 < 1`$ implies $`C_{\min} > 1 - 0.7875^2`$),*

```math
\frac{t_+}{t_-} = \exp\bigl(2\Phi(+\infty)\bigr), \qquad \arg\frac{t_+}{t_-} = -2\omega\int_{-\infty}^\infty \frac{B}{C}\,dx \pmod{2\pi}, \qquad \frac{T_+}{T_-} = \exp\!\left(2\sigma\int_{-\infty}^\infty \frac{\gamma A v_s}{C}\,dx\right).
```

   *Hence stationary lab damping ($`\sigma = 0`$) enforces exact $`1:1`$ transmission reciprocity ($`T_+ = T_-`$) at every frequency, whereas comoving damping ($`\sigma = 1`$) enforces a strictly frequency-independent transmission ratio $`T_+/T_- = \exp(2\int\gamma A v_s/C\,dx)`$ even while $`T_+`$ and $`T_-`$ individually vary with $`\omega`$ (without implying amplification of a single incident wave).*

**Theorem 4.3 (Zero-Threshold 1D Static Trace Negativity, Radial $`n = 1`$ Relative Area and Logarithmic Work Tail, and Full Second-Variation Principal-Symbol Cones).**
1. *(Zero-threshold 1D static trace negativity.) For any static 1D gradient $`u = \lvert N_x\rvert^2 > 0`$ ($`s = \sqrt{1 + u} > 1`$) and every finite $`\alpha \ge 0`$, the $`\alpha D`$ contribution cancels identically in the canonical trace combination,*

```math
(1 + 2\alpha)\Sigma = \frac{u}{s} - 2(s - 1) = -\frac{(s - 1)^2}{s} = -\frac{u^2}{s(s + 1)^2} < 0,
```

   *with $`\Sigma = -u^2/(4d) + O(u^3)`$ as $`u \downarrow 0`$ and $`\Sigma \to 0`$ as $`\alpha \to \infty`$ at fixed $`u`$.*
2. *(Radial $`n = 1`$ ODE, relative area, and exponential-tail logarithmic work growth.) For the axisymmetric equatorial-winding ansatz $`N = (\sin f(r)\cos(n\phi + a t), \sin f(r)\sin(n\phi + a t), \cos f(r))`$, $`D = (1 + p^2)S`$ with $`p = f'`$, $`S = 1 + (n^2/r^2 - a^2)\sin^2 f`$, and the radial Euler–Lagrange equation is $`(2r F_\alpha'(D) S p)' = r F_\alpha'(D)(1 + p^2)(n^2/r^2 - a^2)\sin(2f)`$. For any smooth regular stationary solution on $`[0, \infty)`$ with $`f(0) = 0`$ ($`f = c r + O(r^3)`$, $`D(0) = (1 + c^2)^2`$ at $`n = 1`$) and $`f(\infty) = \pi/2`$, the oriented relative area integral equals $`\int_0^{2\pi}\int_0^\infty n f'\sin f\,dr\,d\phi = 2\pi n`$ (with equatorial winding at $`\infty`$, distinct from a compactified-$`S^2`$ degree), $`f - \pi/2 = O(e^{-\mu r})`$ for every $`0 < \mu < \lvert a\rvert/\sqrt{b}`$, $`D = b + n^2/r^2 + O(e^{-2\mu r})`$, and the radial work grows logarithmically as $`\mathcal{R}(R) = 2\pi n^2 F_\alpha'(b)\ln R + O(1)`$. (Global existence and uniqueness of the smooth branch across all $`(a, \alpha)`$ remains open.)*
3. *(Full second-variation principal-symbol factorization and causal speed bound $`\le 1`$.) Writing $`E = dN`$ in an orthonormal frame, $`m = (\eta + E E^{\mathsf{T}})^{-1}`$, $`K = I + E^{\mathsf{T}}\eta E = \mathrm{diag}(1 + p^2, S) > 0`$, and $`\lambda = 1 + 2D F_\alpha''/F_\alpha' = 2\alpha\sqrt{D}/(1 + 2\alpha\sqrt{D}) \in [0, 1)`$, the full covariant second-variation principal symbol (retaining all mixed time-space blocks) is $`-D F_\alpha'[(\xi^{\mathsf{T}} m\xi)w^{\mathsf{T}} K^{-1} w + \lambda(w^{\mathsf{T}} K^{-1} E^{\mathsf{T}}\eta\xi)^2]`$, whose determinant factors globally across all radii and directions into two Lorentzian cones*

```math
m_1 = \eta - L_0, \qquad m_2 = \eta - (1 - \lambda)L_0, \qquad L_0 = \eta E K^{-1} E^{\mathsf{T}}\eta \ge 0.
```

   *Both cones have strictly negative timelike values on Minkowski timelike covectors, proving all real normal characteristic speeds satisfy $`\le 1`$ everywhere (with axial core equality $`c_z(0) \equiv 1`$ attained on the axis and radial speeds strictly $`< 1`$). At the $`n = 1`$ axis ($`r = 0`$, $`t = 1 + c^2`$), both axial speeds equal $`c_z(0) \equiv 1`$ exactly, while the radial squared speeds are $`1/t < 1`$ and $`(1 + 2\alpha t^2)/[t(1 + 2\alpha t)] < 1`$; on the exterior equatorial background, $`c_1^2 = b`$ and $`c_2^2 = b(1 + 2\alpha\sqrt{b})/(1 + 2\alpha b^{3/2})`$, yielding exact core-axial to exterior ratio $`c_z(0)/c_1 = 1/\sqrt{b}`$ independent of core slope $`c`$ (refuting the naive $`\sqrt{D(0)} = 1 + c^2`$ proxy).*

### Tier II — Primary-Verified Data Tables (Package 172)

#### Table 5. Package 172: Beltrami Finite-$`\alpha`$ Ceiling, Global Legendre Saturation Defect, and Standalone Layer Gauge Law

| Sector / Benchmark | Parameters | Primary Metric A | Primary Metric B | Control / Exact Limit / Error |
|---|---|---|---|---|
| Beltrami ceiling $`X(\alpha)`$ | $`\alpha = 0.0001, 0.003095, 0.1, 1`$ | $`X(\alpha)`$: `465.4931733`, `48.42880243`, `6.06166454`, `2.61803399` | $`x_*(\alpha, 10^{-4})`$: `401.2317991`, `46.26897135`, `5.98686043`, `2.60900275` | $`b x_*`$ at $`b = 10^{-8}`$ ($`\alpha = 0`$ vs $`0.003095`$): `1.0` vs `4.840696e-07` |
| Legendre defect $`\delta = 1 - u`$ | $`\alpha = 0, 0.003095, 0.1, 1`$; $`p = 100`$ | $`\delta(100)`$: `4.99962503e-05`, `4.93891179e-05`, `3.48364285e-05`, `5.63032903e-06` | 3-term rel err: `6.2499e-09`, `1.8208e-08`, `4.4231e-07`, `8.8080e-07` | finite-$`p`$ crossing ($`\alpha = 0.1, p = 1`$): 1-term `0.26596` vs 2-term `0.68795` |
| Standalone layer ($`\sigma = 0`$, lab) | $`\omega = 0.5, 1, 2, 4`$ (shooting) | $`T_+`$: `0.16103609`, `0.16459307`, `0.17065923`, `0.17554599` | $`T_+/T_-`$: `1.00000000`, `1.00000000`, `1.00000000`, `1.00000000` | $`C_{\min} = 0.37985899 > 0.37984375`$ ($`1 - 0.7875^2`$) |
| Standalone layer ($`\sigma = 1`$, comoving) | $`\omega = 0.5, 1, 2, 4`$ (shooting vs `lu2000`) | $`T_+`$: `0.43495967`, `0.43966801`, `0.45151682`, `0.46270610` | shoot $`T_+/T_-`$: `882.6965156`, `882.6965156`, `882.6965156`, `882.6965156` | exact $`R = 882.6965156`$; `lu2000` ($`\omega = 4`$): `815.93555` |

#### Table 6. Package 172: Time-Domain Layer Pulses, 1D Trace Precision, Radial $`n = 1`$ Collocation, and Full Characteristic Cones

| Sector / Benchmark | Parameters | Primary Metric A | Primary Metric B | Control / Residual / Proxy Comparison |
|---|---|---|---|---|
| Layer pulses ($`N = 4800`$, $`t = 45`$) | $`\gamma = 0.28`$; $`\sigma = 0`$ vs $`\sigma = 1`$ | $`T_+/T_-`$: `1.00004318` vs `882.6974416` | $`\sigma = 0`$ core ($`t = 12`$, bwd): `0.5113293` (vs $`N = 1200`$: `0.4341365`) | $`\sigma = 1`$ late core (fwd, bwd): `3.46194e-10`, `3.97765e-09` |
| Zero-threshold 1D static trace | all $`(\alpha, u)`$ tests | raw FP64 max abs err: `1.474959e-12` | stable rational max abs err: `3.327455e-15` | exact $`\Sigma(u = 10^{-10}, \alpha = 0) = -2.500000\times 10^{-21}`$ |
| Radial $`n = 1`$ (`800` stages, $`R = 35`$) | $`(a, \alpha) = (0.6, 0), (0.6, 0.003095), (0.85, 0), (0.85, 0.003095)`$ | $`c`$: `0.67266757`, `0.67140784`, `0.89407310`, `0.89101864` | work $`\mathcal{R}(35)`$: `16.740082`, `16.726966`, `24.213239`, `24.161132` | area `6.28318531` ($`2\pi`$); max off-stage err `4.181311e-12` |
| Full 2nd-variation cones (`501` pts) | $`a = 0.6, 0.85`$; $`\alpha = 0.003095`$ | $`c_r(0)`$ pairs: (`0.8302291`, `0.8318930`), (`0.7466192`, `0.7498671`) | $`c_z(0) = 1.0`$; $`c_z/c_1 = 1/\sqrt{b}`$: `1.2500000`, `1.8983160` | refuted $`\sqrt{D(0)}`$ proxy: `1.8134856`, `3.4054160`; max err `1.554312e-15` |

---

<a id="p173"></a>
## 5. Floquet–Steepening Competition, Constrained Lattice Cumulants, Global Topological Infimum, and Characteristic Null Scattering (Package 173)

### Tier I — Exact Continuum Results

**Theorem 5.1 (Equatorial Genuine Nonlinearity, Linear Floquet–Steepening Threshold $`b_c = 5/6`$, Joint Limit Along $`k_{\mathrm{res}} \to \infty`$, and Free Two-Component Nonlinear Evolution).**
1. *(Exact $`\Lambda`$, competition number, and joint $`\varepsilon, \alpha \downarrow 0`$ limit.) Along the positive simple-wave characteristic of the equatorial PDE $`\partial_t(F_\alpha' w) - \partial_x(F_\alpha' q) = 0`$ around $`(w, q) = (a, 0)`$ ($`a = \sqrt{1 - b}`$, $`b \in (0, 1)`$, $`c = c_2 = \lambda_+(a, 0)`$ with $`c^2 = b(1 + 2\alpha\sqrt{b})/(1 + 2\alpha b^{3/2})`$ and simple-wave ray tangent $`dq/dw = -1/c`$), the exact positive genuine-nonlinearity steepening coefficient $`\Lambda = -(\partial_w - c^{-1}\partial_q)\lambda_+\rvert_{w=a,\,q=0}`$ (minus the directional derivative along the simple-wave ray, vanishing identically at $`\alpha = 0`$ whereas $`\partial_w\lambda_+\rvert_{w=a,\,q=0,\alpha=0} = -a/\sqrt{b}`$) and leading simple-wave breaking scale $`t_{\mathrm{break}} = (\Lambda k_{\mathrm{res}}\varepsilon)^{-1}`$ are*

```math
\Lambda(\alpha, b) = \frac{3\alpha(1 - b)^{3/2}}{(1 + 2\alpha b^{3/2})^{3/2}\sqrt{1 + 2\alpha\sqrt{b}}}, \qquad \lim_{\varepsilon\downarrow 0} \gamma\, t_{\mathrm{break}} = \frac{(1 + 2\alpha b^{3/2})^2}{6(1 - b)(1 + 2\alpha\sqrt{b})}.
```

   *At fixed $`b \in (0, 1)`$, rescaling $`y = k_{\mathrm{res}}\xi`$ and $`s = \sigma/k_{\mathrm{res}}`$ continues the Floquet pencil analytically to $`\alpha = 0`$ along $`k_{\mathrm{res}} \to \infty`$ (distinct from fixed-$`k`$ $`\alpha = 0`$, where $`C = 0`$ enforces a conserved positive quadratic norm $`\int(A\theta_\tau^2 + U\theta^2)`$ and excludes exponential growth), proving that the joint limit $`\varepsilon, \alpha \downarrow 0`$ equals $`1/[6(1 - b)]`$ with exact unit threshold $`b_c = 5/6`$. At finite $`\varepsilon > 0`$, however, the band maximum does not coincide identically with unmodulated resonance (refuted at $`b = 0.95, \alpha = 0.05, \varepsilon = 0.001`$ by a 45-digit determinant gain of $`4.72\times 10^{-11}`$ at $`\Delta k/k = -3.8\times 10^{-6}`$ across $`M = 6, 10`$).*
2. *(Free two-component evolution on $`[0, 0.7421875\,t_{\mathrm{break}}]`$ and finite-amplitude quadratic rate-deviation consistency.) In the full free two-component canonical system (verified independently by Cartesian RK4 on early windows and a comoving regular canonical implicit midpoint solver on $`N = 128, 256`$ with $`2048, 4096`$ steps/$`t_{\mathrm{break}}`$), all six positive-$`\alpha`$ runs satisfy the strict energy budget $`\lvert\Delta H\rvert < 10^{-8}`$ through the common slice $`t/t_{\mathrm{break}} = 0.7421875`$: both $`b = 0.90`$ branches exceed $`e`$ ($`3.6721, 3.3690`$) and both $`b = 0.95`$ branches exceed $`e^2`$ ($`13.8692, 11.3666`$), whereas $`b = 1/3`$ remains at $`1.1950, 1.1987`$ with developed longitudinal harmonic cascade $`w_4/w_2 = 0.3296, w_6/w_2 = 0.1608`$. On fixed physical windows across the tested amplitudes $`\varepsilon \in \{0.015, 0.0075, 0.00375\}`$, the relative deviation of the free-evolution growth rate from the frozen-operator eigenvalue is consistent with quadratic $`\varepsilon^2`$ scaling (observed empirical slopes $`1.99\text{--}2.01`$ between $`\varepsilon = 0.0075`$ and $`0.00375`$, without claiming a proved $`\varepsilon \to 0`$ free-PDE asymptotic). Conversely, transferring positive-$`\alpha`$ seed data literally into the $`\alpha = 0`$ free PDE produces neutral beating up to $`1.0161`$ (exceeding $`10^{-4}`$) despite exact zero spectral growth and energy conservation.*

**Theorem 5.2 (Constrained Periodic-Chain Cumulant Jump $`3 - 2/N`$ vs $`5/2 - 1/N`$, Marginal $`N = 2`$ Logarithmic Divergence, and Universal Compact-$`S^2`$ UV Limit $`2`$).**
*Consider a closed $`N`$-link periodic chain with per-link momentum-integrated weight $`z(r; \beta, \alpha) = 2\pi\rho\int_0^\infty P(h) P'(h) e^{-\beta H(h)}\,dh`$ ($`\rho = \sqrt{1 + r^2}`$, $`d P = \sinh h + 2\alpha\rho\tanh h`$, $`d H = \rho\cosh h + \alpha\rho^2(2 - \mathrm{sech}^2 h) - 1 - \alpha`$) and normalized per-link cumulant $`c_N(\tau) = \frac{\beta^2}{N}[\langle\sum V_i\rangle + \mathrm{Var}(\sum \mu_i)]`$.*
1. *(Fixed-$`N`$ planar periodic chain jump and marginal $`N = 2`$ logarithm.) On the planar periodic chain ($`\sum_{i=1}^N v_i = 0`$ in $`\mathbb{R}^2`$), for every fixed $`N \ge 3`$, the closure singularity $`\prod_{i=1}^N \lvert X_i\rvert^{-1}`$ is locally integrable on the $`2(N - 1)`$-dimensional hyperplane (radial exponent $`N - 3 \ge 0`$), and dominated convergence gives $`Z_N(\beta) \sim C_{N,0}\beta^{-(3N - 2)}`$ at $`\alpha = 0`$ versus $`Z_N(\beta) \sim C_{N,\alpha}\beta^{-(5N/2 - 1)}`$ at every fixed $`\alpha > 0`$, yielding by regular variation and Laplace-transform convergence*

```math
\lim_{\tau\to\infty} c_N^{\mathrm{flat}}(\tau) = \begin{cases} 3 - \dfrac{2}{N} & (\alpha = 0,\ N \ge 3), \\[6pt] \dfrac{5}{2} - \dfrac{1}{N} & (\alpha > 0,\ N \ge 3). \end{cases}
```

   *For $`N = 2`$, the closure integral is marginally logarithmic in both branches,*

```math
Z_2(\beta) \sim 8\pi^3 h\,\beta^{-4}\ln(1/\beta), \qquad h = \begin{cases} 1 & (\alpha = 0), \\ \tfrac{1}{2} & (\alpha > 0), \end{cases}
```

   *refuting a pure power law $`C\beta^{-4}`$ while still yielding $`\lim_{\tau\to\infty} c_2^{\mathrm{flat}}(\tau) = 2`$ in both branches (so the non-perturbative $`\alpha = 0`$ vs $`\alpha > 0`$ jump appears first at $`N = 3`$: $`7/3`$ vs $`13/6`$, gap $`1/6`$, approaching $`1/2`$ as $`N \to \infty`$ in the fixed-$`N`$, $`\tau \to \infty`$ order of limits).*
2. *(Universal compact-$`S^2`$ UV limit $`2`$.) On a compact $`S^2`$ chain with bounded chord-length link modulus $`r = 2\sin(\theta/2)/a_{\mathrm{lat}} \le 2/a_{\mathrm{lat}}`$ ($`a_{\mathrm{lat}} > 0`$ fixed, distinct from tangent-plane projection), $`\beta^2 z \to 2\pi/\rho`$ uniformly as $`\beta \downarrow 0`$, forcing $`Z_N \sim C\beta^{-2N}`$ and $`\lim_{\tau\to\infty} c_N^{S^2}(\tau) = 2`$ for every fixed $`N \ge 2`$, $`\alpha \ge 0`$, and $`a_{\mathrm{lat}} > 0`$, with crossover scale $`\tau_{\mathrm{UV}} \sim (a_{\mathrm{lat}}^{-1} + \alpha a_{\mathrm{lat}}^{-2})/(1 + 2\alpha)`$.*

**Theorem 5.3 (Global Smooth Finite-Energy Topological Lower Bound on $`\mathbb{R}^3 \to S^2`$, Exact Sector Infimum Limit, and Near-Minimizer Equipartition Without Attainment).**
*For any smooth finite-energy map $`N : \mathbb{R}^3 \to S^2`$ ($`\int(I_2 + I_4) < \infty`$) with topological Hopf invariant $`H(N) = m \in \mathbb{Z}\setminus\{0\}`$, let $`\sigma_1, \sigma_2 \ge 0`$ be the singular values of $`dN`$ ($`I_2 = \sigma_1^2 + \sigma_2^2`$, $`\lvert B\rvert = \sigma_1\sigma_2 = \sqrt{I_4}`$), $`J_1 = \int\lvert B\rvert`$, $`J_2 = \int\lvert B\rvert^2`$, and $`J_{3/2} = \int\lvert B\rvert^{3/2}`$.*
1. *(Global HLS topological lower bound.) Because $`\sqrt{1 + I_2 + I_4} \ge 1 + \lvert B\rvert`$, AM–GM and Cauchy–Schwarz give $`(1 + 2\alpha)E_\alpha[N; b] \ge (\sqrt{b} + 2\alpha b)J_1 + \alpha b J_2 \ge 2\sqrt{\alpha}\,b^{3/4}\sqrt{J_1 J_2} \ge 2\sqrt{\alpha}\,b^{3/4} J_{3/2}`$. Bounding the Coulomb-gauge Biot–Savart potential via the symmetric 3D Hardy–Littlewood–Sobolev inequality ($`16\pi^2\lvert H\rvert \le S_3 J_{3/2}^{4/3}`$, $`S_3 = (\sqrt{\pi}/4)[\Gamma(3)/\Gamma(3/2)]^{1/3}`$) proves*

```math
(1 + 2\alpha)E_\alpha[N; b] \ge \sqrt{\alpha}\,b^{3/4}\, C_{\mathrm{HLS}}\,\lvert H(N)\rvert^{3/4}, \qquad C_{\mathrm{HLS}} = 2\!\left(\frac{16\pi^2}{S_3}\right)^{3/4} > 0.
```

2. *(Exact sector infimum limit and universal near-minimizer equipartition without assuming attainment.) Setting $`I_*(m) = \inf_{H=m}\sqrt{J_1 J_2} \in (0, \infty)`$ over the finite-energy class and optimizing spatial dilations $`N_\lambda(x) = N(x/\lambda)`$ yields matching lower and upper bounds without assuming existence of a global minimizer:*

```math
\lim_{\alpha\downarrow 0}\frac{\inf_{H=m} E_\alpha[N; b]}{\sqrt{\alpha}} = 2 b^{3/4} I_*(m) > 0 \qquad (m \neq 0),
```

   *whereas at $`\alpha = 0`$, $`E_0[N_\lambda; b] \sim \lambda\sqrt{b} J_1 \to 0`$ (unattained zero infimum). Along every relative near-minimizing sequence ($`E_\alpha[N_n; b] = (1 + o(1))\inf_{H=m} E_\alpha`$), nonnegativity of both $`(dE - X - Y)`$ and $`(\sqrt{X} - \sqrt{Y})^2`$ ($`X = \sqrt{b}J_1, Y = \alpha b J_2`$) forces $`f_{\alpha D}(N_n) \to 1/2`$. Because $`h(t) = \inf[U + t V]`$ ($`t = \alpha\sqrt{b}`$, $`E_{\inf} = \sqrt{b} h(t)/d`$) is concave, chord-slope bounds prove that both one-sided logarithmic derivatives $`\kappa_\pm(\alpha) = \partial_b^\pm\ln E_{\inf}(\alpha; b)\rvert_{b=1}`$ converge to $`3/4`$ as $`\alpha \downarrow 0`$ even if the envelope possesses kinks. Joint numerical optimization over the smooth 3-parameter radial-deformation family $`(\lambda, \eta, p)`$ verifies $`\lvert H\rvert = 1, 2`$ (both orientations under $`z \mapsto -z`$) and $`(f_{\alpha D}, \kappa) \to (1/2, 3/4)`$ while not determining global attainment or $`I_*(m)`$.*

**Theorem 5.4 (Characteristic Null-Coordinate Counter-Propagating Scattering: Conditional Zero Energy Exchange, Exact $`\alpha = 0`$ Minimal-Surface Shift, and Fifth-Order Parity-Selected Shape Distortion).**
*In null coordinates $`u = x - t`$, $`v = x + t`$, $`p = \theta_u`$, $`q = \theta_v`$, $`h = (1 + 2\alpha)^{-1}`$, the equatorial PDE is $`\partial_u(F_\alpha' q) + \partial_v(F_\alpha' p) = 0`$ with $`D = 1 + 4pq`$; solitary unidirectional waves satisfy $`D \equiv 1`$ with $`(E_R, P_R) = (H_R, H_R)`$ and $`(E_L, P_L) = (H_L, -H_L)`$.*
1. *(Conditional exact zero net energy exchange.) Whenever smooth incoming right/left packets separate completely after interaction into unidirectional right/left outputs exhausting the full conserved energy and momentum $`(E, P)`$, linear conservation forces $`E_{R,\mathrm{out}} = (E + P)/2 = E_{R,\mathrm{in}}`$ and $`E_{L,\mathrm{out}} = (E - P)/2 = E_{L,\mathrm{in}}`$, i.e., exact $`\Delta E_R = \Delta E_L = 0`$ at arbitrary amplitude within this smooth complete-separation class (allowing shape redistribution).*
2. *(Exact $`\alpha = 0`$ minimal-surface shift vs fifth-order parity-selected shape distortion for $`\alpha > 0`$.) Near the zero jet, $`\theta_{uv} = J(pq)(\theta_{uu} q^2 + \theta_{vv} p^2)`$ with $`J(z) = [1 + 2z + 2\alpha(1 + 4z)^{3/2}]^{-1}`$. The comparison integrable root equation $`J_0(z) = h/(1 + 2hz)`$ (which coincides with the exact PDE at $`\alpha = 0`$) admits the exact minimal-surface parametrization $`u = S - h\int_{-\infty}^T (g')^2`$, $`v = T + h\int_S^\infty (f')^2`$, $`\theta = f(S) + g(T)`$ with Jacobian $`1 - h^2 (f')^2 (g')^2`$; wherever the Jacobian remains positive, the output is a pure rigid shift $`\Delta x_R = -h H_L`$ with zero shape distortion. Because $`J(z) - J_0(z) = -12\alpha h^2 z + O(z^2)`$, subtracting the optimal shift at fifth order yields for fixed smooth profiles scaled by $`A \downarrow 0`$*

```math
\delta_{\mathrm{shape}} = 6\alpha h^2\left\lvert\int_{-\infty}^\infty (g')^3\,dv\right\rvert \frac{\bigl\lVert (f')^2 - f'\langle (f')^2, f'\rangle/\lVert f'\rVert^2\bigr\rVert}{\lVert f\rVert} + O(\alpha A^6),
```

   *establishing leading scaling $`O(\alpha A_R A_L^3)`$ ($`O(\alpha A^4)`$ at common amplitude $`A`$) for asymmetric $`g`$, versus exact vanishing of the fifth-order integral $`\int (g')^3\,dv = 0`$ and $`O(\alpha A^6)`$ distortion for every even counter-propagating profile $`g(-v) = g(v)`$.*

### Tier II — Primary-Verified Data Tables (Package 173)

#### Table 7. Package 173: Floquet–Steepening Competition, Free Nonlinear Evolution, and Constrained Periodic-Chain Cumulants

| Sector / Benchmark | Parameters | Primary Metric A | Primary Metric B | Control / Convergence / Error |
|---|---|---|---|---|
| Competition $`N_{\mathrm{comp}}`$ & 45-digit peak | $`\alpha = 0.003095`$; $`b = 1/3, 5/6, 0.9, 0.95`$ | $`\Lambda`$: `0.00503611`, `0.00062556`, `0.00029045`, `0.00010261` | $`N_{\mathrm{comp}}`$: `0.249704`, `1.003768`, `1.674497`, `3.351433` | $`b = 0.95, \alpha = 0.05`$ detuning `-3.8e-06` gain `4.7235e-11` |
| Free evolution ($`t/t_b = 0.7421875`$) | $`N = 256, 4096/\,t_b`$; $`\alpha = 0.003095`$; $`b = 1/3, 0.9, 0.95`$ | gain: `1.198669`, `3.368963`, `11.366605` | $`b = 1/3`$ ($`w_4/w_2`$, $`w_6/w_2`$): `0.329640`, `0.160779` | slice $`\lvert\Delta H\rvert \le 2.664536\times 10^{-14}`$; $`\varepsilon^2`$-consistent rate err (`-7.0497e-05` $`\to`$ `-4.3493e-06`) |
| Planar $`N = 2`$ log & $`N = 3`$ quadrature | $`n = 80`$; $`\alpha = 0, 0.003095, 0.1`$ | $`N = 2`$ ($`\beta = 10^{-8}`$) $`\beta^4 Z/(8\pi^3)`$: `18.400318`, `12.286353`, `10.637550` | $`N = 3`$ ($`\tau = 5000`$) $`c_3`$: `2.333405`, `2.178883`, `2.170615` | $`N = 3, \alpha = 0.003095`$: $`c_3(3) = 2.354909 > 2.35 > c_3(5) = 2.348737`$ |
| Metropolis chains ($`N = 6, 12`$, $`\tau = 5000`$) | `8` chains; $`\alpha = 0, 0.003095, 0.1`$ | flat $`N = 6`$: `2.6545`, `2.3506`, `2.3280`; $`N = 12`$: `2.8426`, `2.4429`, `2.3928` | sphere $`N = 6`$: `1.999966`, `1.999966`, `1.999928`; $`N = 12`$: `1.999967`, `1.999966`, `1.999927` | sphere $`z`$-scores vs $`2`$: `-237.05` to `-82.32` (abs err `< 0.0001`) |

#### Table 8. Package 173: Global Topological 3-Parameter Witnesses and Characteristic Null-Coordinate Scattering ($`N = 2048`$)

| Sector / Benchmark | Parameters | Primary Metric A | Primary Metric B | Control / Scaling / Conservation |
|---|---|---|---|---|
| Topological family ($`m = 1, 2`$, $`N = 80`$) | $`\alpha = 0.003095, 0.0001`$ | $`E`$ ($`m = 1`$): `20.825837`, `3.739525`; ($`m = 2`$): `35.836899`, `6.449818` | $`f_{\alpha D}`$ ($`\alpha = 10^{-4}`$): `0.500496`, `0.500231`; $`\kappa`$: `0.750248`, `0.750116` | $`E/\mathrm{AM\text{-}GM}`$ ($`\alpha = 10^{-4}`$): `1.000790`, `1.000289`; $`H = -1, -2`$ |
| $`\alpha = 0`$ collapse control ($`N = 80`$) | $`m = 1, 2`$; $`\lambda = 1, 0.3, 0.1, 0.03`$ | $`E(m = 1)`$: `157.93471`, `47.38041`, `15.79347`, `4.73804` | $`E(m = 2)`$: `168.91748`, `50.66279`, `16.88671`, `5.06597` | exact linear collapse $`E \propto \lambda`$; $`z`$-reflection $`H = +1, +2`$ |
| Null scattering ($`N = 2048`$, $`\eta = 0, 0.6`$) | $`\alpha = 0, 0.003095, 0.05`$; $`A_R = 0.65, A_L = 0.35`$ | $`\Delta x_R/H_L`$ ($`\eta = 0`$): `-1.000000`, `-0.993679`, `-0.907527` | $`\delta_{\mathrm{shape}}`$ ($`\eta = 0`$ vs $`0.6`$): `6.76267e-06` vs `0.000100786` ($`\alpha = 0.003095`$); `6.21323e-05` vs `0.00117789` ($`\alpha = 0.05`$) | $`\alpha = 0`$ $`\delta_{\mathrm{shape}} \le 2.18541\times 10^{-12}`$; $`\lvert\Delta E_{R,L}\rvert/E \le 1.288\times 10^{-14}`$ |
| Parity exponents & tail floor ($`N = 2048`$) | $`\alpha`$-slope, even vs asym $`q`$, $`A = 0.10`$ coeff | $`p_\alpha = 0.994684`$; $`q_{\mathrm{even}} = 5.999989`$; $`q_{\mathrm{asym}} = 4.018401`$ | $`A = 0.10, 0.15`$ coeff rel err: `0.005730`, `0.013261` | far-field $`x > 0`$ ($`\alpha = 0, 0.05`$): `1.17420e-27`, `1.16637e-27` (floor $`\sim 2.97\times 10^{-28}`$) |

---

## 6. Tier III — Honest Exclusions, Negative Controls, and `OPEN` Ledger

Every refuted claim, negative numerical control, discretization failure, and unclosed continuum problem from Packages **170–173** is preserved verbatim in Table 9 with verified primary-archive paths.

#### Table 9. Consolidated Exclusions and `OPEN` Boundaries (Packages 170–173)

| Pkg | Item / Boundary | Status | Exact Scope & Exclusion Summary | Primary Archive Path |
|---|---|---|---|---|
| 170 | Axial equality root, $`\varepsilon = \varepsilon_c`$ interior root, $`b = 1`$ resonance, free $`\alpha > 0`$ pump, & literal third pair | `EXCLUDED` | No positive root of $`H_\alpha(0, X) = H_\alpha(X, 0)`$ exists for $`\alpha > 0`$ (raw FP64 subtraction loses sign near $`X = 0`$; at $`\alpha = 0`$ the sixth-order ratio is undefined); at $`\varepsilon = \varepsilon_c`$, the root degenerates at $`u = 0`$ (no positive root; $`\alpha = 0`$ trace excludes nontrivial smooth finite-work statics); $`b = 1`$ frequency matching is a degenerate identity and $`\alpha = 0, b < 1`$ has no finite resonance; at $`\alpha > 0`$, a sinusoidal pump violates the free equatorial PDE at $`O(\varepsilon^2)`$ (cannot substitute prescribed multipliers for unbounded free growth); literal third exponential pair has a Cartesian cusp at $`0`$, violates $`S \ge 2j`$ in the tail, and its five main $`\alpha`$ points have opposite sign to the $`-\alpha[\ln(1/\alpha)]^3`$ limit (Hopf and Gaussian tails give identical corrections solely via $`I_2 = 2\sqrt{I_4}`$). | `archive_170/REJECTED.md` |
| 170 | Self-consistent long-time Floquet, optimal 3D shape, map realization of smooth pair, & tan-grid tail loss | `OPEN` | Long-time self-consistent Floquet saturation, mode-energy leakage, and full infinite-dimensional spectrum beyond 1- and 3-harmonic truncations remain open; fixed-profile scaling does not select or prove existence of an optimal shape in a topological sector (and non-unique finite-$`\alpha`$ minimizers require separate one-sided envelope branches); global $`S^2`$-map realization of the smooth geometric control pair $`(S, j)`$ is not constructed; the $`\tan`$-grid loses relative precision on the tiny correction of the exponential pair at very small $`\alpha`$ (requiring the physical-radius `tails` check). | `archive_170/OPEN.md` |
| 171 | $`F = D/2`$ vs $`O(3)`$ equivalence, lab FD late convergence, $`\max\lvert N_3\rvert \approx 1`$ alone, dropped $`\sqrt{G}`$ proxy, & non-equatorial standing wave | `EXCLUDED` | $`F = D/2`$ retains $`\lvert N_t \times N_x\rvert^2/2`$ and is refuted as pure quadratic $`O(3)`$ analytically and by distinct growth rates ($`\sqrt{8/13}`$ vs $`\sqrt{2}`$), while its polynomial evolution breaches $`D > 0`$ (meaningful only as algebraic continuation); raw laboratory FD fails spatial convergence at late times (initial step breached energy tolerance; only early growth rates retained) and lab Fourier at $`\varepsilon = 10^{-6}`$ failed energy tolerance; proximity of $`\max\lvert N_3\rvert`$ to $`1`$ alone does not prove pole passage (symmetry-meridian sign flip required; initial winding $`-3`$ recovers by $`t = 20`$); dropping $`\sqrt{G}`$ collapses the cumulant limit to $`2`$; standing waves on constant non-equatorial latitudes fail the transverse PDE. | `archive_171/REJECTED.md` |
| 171 | Asymptotic tilted-wall velocity, infinite-time winding/trace sign, global cumulant peak uniqueness, & finite-$`A`$ exact periodicity | `OPEN` | Limit velocity as $`t \to \infty`$, orbital stability, and final profile of the tilted transition wall are not established from finite windows ($`t \le 32`$); periodic winding runs end at $`t = 20`$ (changing $`\varepsilon`$ shifts which stage enters the window; irreversible unwinding and universal infinite-time trace sign are not established); global uniqueness, closed-form location, and all sub-asymptotic correction signs of the interior cumulant peak for arbitrary $`\alpha > 0`$ remain open; infinite-time exact periodicity of finite-amplitude equatorial standing waves does not follow from the third-order normal form. | `archive_171/OPEN.md` |
| 172 | Cubic $`z(0) = 0`$ misreading, universal finite-$`p`$ asymptotic improvement, $`C_{\min}`$ attainment, coarse $`N = 1200/2400`$ pulse, raw 1D trace, & $`\sqrt{D(0)}`$ proxy | `EXCLUDED` | The cubic root $`z^3 - 2\varepsilon z = 1`$ has $`z(0) = 1`$ (it is the $`\varepsilon^2`$ coefficient that vanishes); strict finite-$`p`$ improvement of partial sums is refuted at $`p = 1, \alpha = 0.1`$ ($`0.266`$ vs $`0.688`$; first two sums coincide identically at $`\alpha = 0`$); $`m(0) = \tanh 6 < 1`$ prevents attaining $`1 - 0.7875^2`$, and frequency-independent $`T_+/T_-`$ does not imply amplification of a single wave; $`N = 1200`$ under-resolves backward core energy at $`t = 12`$ ($`0.434 < 0.45`$ vs $`0.511`$) and $`N = 1200, 2400`$ miss stationary $`\sigma = 1`$ transmission by $`> 1\%`$ (resolved at $`N = 4800`$), while conservative backward control exceeds the $`10^{-4}`$ late-core threshold; raw FP64 1D stress subtraction reaches $`1.48\times 10^{-12} > 10^{-14}`$; 200/400-stage collocation exceeds $`10^{-11}`$ off-stage (cleared at $`800`$ stages); $`\sqrt{D(0)}`$ overestimates axial speed by $`1 + c^2`$ and ignoring mixed blocks misses directions in the full symbol. | `archive_172/REJECTED.md` |
| 172 | Global radial branch existence/uniqueness, sign-changing $`1 + \sigma B v_s/C`$ outgoing poles, & conservative core-decay time | `OPEN` | Existence and uniqueness of the smooth radial $`n = 1`$ winding branch on $`[0, \infty)`$ for all $`(a, \alpha)`$ remain open (resolved numerically at 4 pairs, $`R = 25, 35`$); exclusion of real outgoing poles for arbitrary $`v_s(x)`$ when $`1 + \sigma B v_s/C`$ changes sign is not closed (proved on the benchmark profile); at $`t = 45`$ the conservative backward layer release still holds $`\approx 0.00152`$ of initial energy inside the core, so the first time it drops below $`10^{-4}`$ is open. | `archive_172/OPEN.md` |
| 173 | Exact unmodulated peak coincidence, $`\alpha = 0`$ transferred-seed $`10^{-4}`$ bound, coarse $`N = 128`$ late budget, pure $`N = 2`$ power law, $`3\,\mathrm{SE}`$ compact test, $`N = 512`$ scattering, & family binding $`E_2 < 2E_1`$ | `EXCLUDED` | Exact coincidence of the finite-$`\varepsilon`$ Floquet maximum with unmodulated resonance is refuted at $`b = 0.95, \alpha = 0.05, \varepsilon = 0.001`$ (45-digit gain $`4.72\times 10^{-11}`$ at $`\Delta k/k = -3.8\times 10^{-6}`$); transferring positive-$`\alpha`$ seed data to $`\alpha = 0`$ exceeds $`\lvert\text{gain} - 1\rvert < 10^{-4}`$ via neutral beating (up to $`0.0162`$); $`N = 128`$ violates $`10^{-8}`$ energy budget near $`0.90\,t_{\mathrm{break}}`$ (requiring common slice $`0.7421875\,t_{\mathrm{break}}`$), and $`N = 256, 2048`$-step implicit solver hit its 22-iteration cap at $`0.8887\,t_{\mathrm{break}}`$ (cleared to $`0.8999\,t_{\mathrm{break}}`$ in max 25 iterations when raised to 48); pure $`Z_2 \sim C\beta^{-4}`$ is refuted in both branches, and flat $`c_3(5) = 2.3487 < 2.35`$ (peak $`> 2.35`$ occurs near $`\tau = 3`$); compact $`N = 6, 12`$ chains at $`\tau = 5000`$ fail literal $`3\,\mathrm{SE}`$ inclusion of $`2`$ (finite-$`\tau`$ bias cannot be bounded by sampling SE, though passing $`0.001`$); $`N = 512`$ scattering violates $`10^{-5}`$ integrable shape and $`10^{-10}`$ momentum tolerances (cleared at $`1024/2048`$); 3-parameter $`E_2/E_1 < 2`$ does not prove global-minimizer binding, nor does late $`x > 0`$ density detect reshaped left-moving energy. | `archive_173/REJECTED.md` |
| 173 | Post-breaking continuation & finite-$`\varepsilon`$ boundary, joint chain limit order, global $`I_*(m)`$ attainment, & large-collision scattering completeness | `OPEN` | Continuum continuation past gradient breaking, exact first-singularity time with nonzero transverse seed, transverse saturation limit, and a sharp finite-amplitude free-PDE boundary (not localized by 3 values of $`b`$) remain open; joint $`N \to \infty, \alpha \to 0, \tau \to \infty`$ chain limits without fixed order, interval certification of the chain maximum, and rigorous MCMC mixing times remain open; attainment of the global topological infimum, exact $`I_*(m)`$ values for each $`m`$, and differentiability of the envelope at kinks remain open; global smoothness, scattering completeness for arbitrary large collisions, and leading 7th-order coefficients for arbitrary even profiles (below the numerical far-field floor) remain open. | `archive_173/OPEN.md` |

---
