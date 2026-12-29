# Study XLVII

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. Local notation, section and equation numbers belong to this study. Verify the action and the exterior in each argument. The common starting point is [A–C](../base/CORE.md). References to original tables and computations describe the source edition. A missing line is marked below.

## 1. Action, Field Kinematics, and Verification Architecture

All dynamical, static, and variational statements belonging directly to the $`S^2`$ sigma model in this monograph refer strictly to the unmodified, potential-free determinantal Lagrangian density on four-dimensional Minkowski spacetime $`\mathbb{R}^{1,3}`$ (signature $`-+++`$, $`c = 1`$),

```math
\mathcal{L}_\alpha(N, \partial N) = -\bigl[F_\alpha(D) - F_\alpha(b)\bigr], \qquad F_\alpha(D) = \frac{\sqrt{D} + \alpha D}{1 + 2\alpha}, \qquad N(t,x) \in S^2 \subset \mathbb{R}^3,
```

with $`\alpha \ge 0`$ and quiet uniform vacuum normalization $`b = 1`$ (where $`F_\alpha(1) = (1 + \alpha)/(1 + 2\alpha)`$ and $`F_\alpha'(1) = \frac{1}{2}`$). In terms of $`U = N_t`$ and spatial derivatives $`B_i = \partial_i N`$ ($`i = 1, 2, 3`$), the exact four-dimensional determinantal invariant is

```math
D = -\det(\eta_{\mu\nu} + \partial_\mu N \cdot \partial_\nu N) = \det_{T_N S^2}\!\left(I_2 + \sum_{i=1}^3 B_i B_i^{\mathsf{T}} - U U^{\mathsf{T}}\right) = 1 + \lvert \nabla N \rvert^2 - \lvert N_t \rvert^2 + \frac{1}{2}\sum_{i,j=1}^3 \lvert \partial_i N \times \partial_j N \rvert^2 - \sum_{i=1}^3 \lvert N_t \times \partial_i N \rvert^2.
```

Each of the four sealed packages (**166–169**) also studies explicitly defined standalone variational, contour-integral, discrete-torus, radial Sturm–Liouville, Euclidean/regularized Green-kernel, Brillouin-zone, finite-strip, and finite-dimensional spin-tensor problems whose exact definitions are preserved verbatim in `PAPER_XLVII_PRIMARY_INPUTS.zip`. No unproved derivation of one auxiliary problem from another is assumed.

Throughout this monograph:
- **Tier I (Continuum Theorems):** Analytical theorems proved from the unmodified action and the explicitly stated mathematical inputs, with complete hypotheses matching the sealed `RESULT.md`, `OPEN.md`, and `REJECTED.md` boundaries.
- **Tier II (Verified Certificates, Tables 1–8):** Every numeric token in every row and column of Tables 1–8 is sign-sensitively bound by `verify_paper_xlvii.py` directly against `PAPER_XLVII_PRIMARY_INPUTS.zip`, with strict outward-only rounding (`[floor, ceil]`) on all rational interval certificates.
- **Tier III (Exclusions & `OPEN` Ledger, Section 6 & Table 9):** Every rejected claim, failed numerical control, and unclosed continuum problem across Packages 166–169 is documented explicitly with verified `archive_166..169/` provenance.

---

<a id="p166"></a>
## 2. Nonlinear Hessian Schur Complements, Steepest-Descent Contours, Discrete 2-Forms, and Two-Channel Bounds (Package 166)

### Tier I — Exact Continuum Results

**Theorem 2.1 (Cubic-Coordinate Nonlinear Hessian Schur Complement, Steepest-Descent Contour & Ray Ratio, and Exact Gram-Cone Atom Minimum).**
1. *(Nonlinear Hessian Schur complement and rank transition.) Let $`t = \sqrt{\det\gamma} > 0`$, $`c = 1 + 2\alpha`$ ($`\alpha \ge 0`$), and $`c^2 v = u + 4\alpha u^2 + 4\alpha^2 u^3`$. Because $`v_u = (1 + 2\alpha u)(1 + 6\alpha u)/c^2 > 0`$ maps $`(0, \infty)`$ bijectively onto $`(0, \infty)`$, the inverse $`u(v)`$ is smooth and unique, and the eliminated potential $`V(v) = -(u + 3\alpha u^2)/c`$ satisfies $`V'(v) = -c/(1 + 2\alpha u)`$ and $`V''(v) = 2\alpha c^3/[(1 + 2\alpha u)^3(1 + 6\alpha u)] \ge 0`$. Evaluating at argument $`N t`$ ($`N > 0`$, $`n \in \mathbb{R}^3`$, parameter $`\varepsilon \ge 0`$), the $`4\times 4`$ Hessian has blocks $`H_{00} = -t^2 V'' + \varepsilon t(\lvert n\rvert^2 - 1)/N^3`$, $`H_{0i} = -\varepsilon t n_i/N^2`$, $`H_{ij} = \varepsilon t\delta_{ij}/N`$. For $`\varepsilon > 0`$, the exact Schur complement of $`H_{ij}`$ and full determinant are*

```math
S_H = -t^2 V'' - \frac{\varepsilon t}{N^3} < 0, \qquad \det H = -\frac{\varepsilon^3 t^4\bigl(\varepsilon + N^3 t V''\bigr)}{N^6} < 0,
```

   *yielding exact signature $`(1, 3)`$ (one negative and three positive eigenvalues) for every $`\varepsilon > 0`$ and $`\alpha \ge 0`$. At $`\varepsilon = 0, \alpha > 0`$, rank drops from $`4`$ to $`1`$ with sole nonzero entry $`H_{00} = -t^2 V'' < 0`$ and kernel $`\{0\}\times\mathbb{R}^3`$; at the double edge $`\alpha = \varepsilon = 0`$, $`H \equiv 0`$.*
2. *(Steepest-descent contour, sheet sign flip, and $`\lambda^{3/2}`$ ray ratio.) On the open sheet $`w = \sqrt{-z}`$ with $`-3\pi/4 < \arg w < \pi/4`$, the phase $`S = A w^2 - B w = A(w - w_*)^2 - A w_*^2`$ ($`A = \sigma/2 - \alpha/(1+2\alpha) > 0`$, $`B = 1/(1+2\alpha) > 0`$, $`w_* = B/(2A)`$) has the unique critical point $`z_* = -w_*^2`$. Along the constant-phase parabola $`w = w_* + t e^{i\pi/4}`$ (oriented by increasing $`t`$), the odd Jacobian piece integrates to zero, giving the exact Gaussian integral*

```math
I_J = -2 w_* e^{i\pi/4} e^{-i\lambda A w_*^2}\sqrt{\frac{\pi}{\lambda A}}, \qquad \frac{\lvert I_{\pi+\delta}\rvert}{\lvert I_0\rvert} = \frac{B^3\sqrt{\pi}}{2 A^{3/2}}\lambda^{3/2}\bigl(1 + O(\lambda^{-1})\bigr) \qquad (0 < \delta < \pi/2),
```

   *where absolute convergence in the open sheet holds exactly on $`(-\pi/2, 0] \cup (\pi, 3\pi/2)`$ (and on the included cut lip $`\phi = 3\pi/2`$), $`I_0 = 2(\lambda B)^{-2}(1 + O(\lambda^{-1}))`$ decays on the chosen sheet while on the opposite sheet $`\sqrt{-r} = +i\sqrt{r}`$ the real decay exponent reverses sign and the integrand grows as $`\exp(+\lambda B\sqrt{r})`$ (so $`I_0`$ loses absolute convergence), and contour deformation proves $`I_{\pi+\delta} - I_0 = I_J`$.*
3. *(Gram-cone positive-measure obstruction and exact $`k_{\min} = 3`$.) For any positive probability measure $`\mu`$ on $`4\times 2`$ real matrices $`V \in \mathbb{R}^{4\times 2}`$ such that $`V V^{\mathsf{T}}`$ is $`\mu`$-integrable (so $`\bar M = \int V V^{\mathsf{T}}\,d\mu`$ exists finitely), every $`x \in \mathbb{R}^4`$ satisfies $`x^\mathsf{T}\bar M x = \int \lvert V^{\mathsf{T}} x\rvert^2\,d\mu \ge 0`$ (positive semidefinite; equal weights on two complementary coordinate planes yield $`I_4/2`$). For two unit-modulus complex weights with nonzero sum, multiplying by the conjugate sum forces the real parts of both normalized weights to equal $`1/2`$, so any real normalized average of two Gram matrices is their positive semidefinite midpoint. Three rank-$`\le 2`$ diagonal Gram atoms $`\mathrm{diag}(0,1,1,0)`$, $`\mathrm{diag}(0,0,0,1)`$, $`\mathrm{diag}(1,0,0,0)`$ with weights $`(1, 1, -1)`$ realize $`\mathrm{diag}(-1, 1, 1, 1)`$, proving $`k_{\min} = 3`$ exactly.*

**Theorem 2.2 (Discrete 4D Torus 2-Form Strict Convexity, Monotonicity in $`\alpha`$, and Local Sphere Equality).**
*On the discrete periodic four-torus $`T_L^4`$ ($`L \ge 4`$) with six independent 2-form components $`F(x)`$ per site ($`q = \lvert F\rvert^2`$, $`\kappa > 0`$) subject to the discrete divergence constraint $`D_- F = j`$ of an elementary $`01`$-cell:*
1. *(Unique strictly convex minimum and strict upper bound.) The local Hessian eigenvalues $`\frac{\pi}{1+2\alpha}[(1 + \kappa q)^{-1/2} + 2\alpha]`$ (orthogonal) and $`\frac{\pi}{1+2\alpha}[(1 + \kappa q)^{-3/2} + 2\alpha]`$ (radial) are strictly positive, and coercivity holds even at $`\alpha = 0`$ by linear growth, guaranteeing a unique global minimizer $`F_*(\alpha)`$ on the closed affine constraint set (including harmonic modes). On the quadratic minimizer $`F_{\mathrm{lin}} = (D_-^* D_-/\lvert s\rvert^2)C`$, Parseval's identity gives $`\sum \lvert F_{\mathrm{lin}}\rvert^2 = (1 - L^{-4})/2`$ and strict concavity of $`\sqrt{1+y}`$ yields $`S[F_*(\alpha)] \le S[F_{\mathrm{lin}}] < \pi(1 - L^{-4})/4 < \pi/4`$.*
2. *(Strict $`\alpha`$-monotonicity, unique $`\eta_*`$ threshold, and pointwise Cauchy–Binet equality.) By the implicit function theorem on $`\ker D_-`$, the minimal action $`S_*(\alpha)`$ depends smoothly on $`\alpha \ge 0`$ with strictly positive derivative*

```math
\frac{d S_*}{d\alpha} = \frac{\pi}{\kappa(1 + 2\alpha)^2}\sum_{x \in T_L^4}\Bigl(\sqrt{1 + \kappa\lvert F_*(x)\rvert^2} - 1\Bigr)^2 > 0.
```

   *Replacing $`1 + \kappa q`$ by $`1 + \kappa q + 2\eta\sqrt{\kappa q}`$ on fixed $`F_{\mathrm{lin}}`$ yields a continuous, strictly increasing functional crossing $`\pi(1 - L^{-4})/4`$ at a unique threshold $`\eta_*(L, \alpha) > 0`$. Pointwise on a static slice ($`N_t = 0`$) of $`S^2`$, if $`s_1, s_2`$ are the two singular values of the spatial differential $`dN`$ (with $`D = 1 + I_2 + I_4`$), then $`I_2 = s_1^2 + s_2^2`$, $`I_4 = s_1^2 s_2^2`$, and $`D - (1 + \sqrt{I_4})^2 = (s_1 - s_2)^2 \ge 0`$, with equality iff $`s_1 = s_2`$—that is, either $`\mathrm{rank}(dN) = 0`$ ($`s_1 = s_2 = 0`$) or $`\mathrm{rank}(dN) = 2`$ with equal nonzero singular values $`s_1 = s_2 > 0`$ (equivalently, $`dN`$ has rank $`2`$ and restricts to a conformal similarity on $`(\ker dN)^\perp`$, whereas at $`\mathrm{rank}(dN) = 1`$, $`s_1 > s_2 = 0`$, the inequality is strict), in which case $`F_\alpha(D) - F_\alpha(1) = \sqrt{I_4} + \alpha I_4/(1 + 2\alpha)`$.*

**Theorem 2.3 (Geodesic Linearization Speed Bound, Two-Channel Radial Screening & Matched-Binding Limits, and Non-Additive Phase-Sum Counterexample).**
1. *(Equatorial geodesic speed bound and $`\alpha`$-independent Yukawa decay.) Expanding $`N`$ around the equatorial geodesic $`(\cos(at), \sin(at), 0)`$ ($`b = 1 - a^2 \in (0, 1)`$) gives the exact quadratic Lagrangian $`L_2 = F_\alpha'(b)\{n_2^2\dot\psi^2 - \lvert\nabla\psi\rvert^2 + \dot\vartheta^2 - b\lvert\nabla\vartheta\rvert^2 - a^2\vartheta^2\}`$ with*

```math
n_2^2 = 1 - \frac{2 a^2 F_\alpha''(b)}{F_\alpha'(b)} = 1 + \frac{a^2}{b(1 + 2\alpha\sqrt{b})}, \qquad \mu = \frac{\lvert a\rvert}{\sqrt{b}}.
```

   *For every $`\alpha > 0`$, $`1 < n_2^2 < 1/b`$ strictly (attaining $`n_2^2 = 1/b`$ at $`\alpha = 0`$, refuting $`n_2^2 > 1/b`$), while the static Yukawa decay rate $`\mu = \lvert a\rvert/\sqrt{b}`$ is completely independent of $`\alpha`$, with static Green functions $`G_\psi = (4\pi r)^{-1}`$ and $`G_\vartheta = e^{-\mu r}/(4\pi b r)`$.*
2. *(Two-channel Sturm–Liouville lower bound, screening threshold $`\mu_c`$, and matched-energy suppression.) For the Friedrichs realization on $`(0, \infty)`$ with $`U = -V_T \ge 0`$ ($`K > 0, r_0 > 0, c > 0`$, $`\lVert U\rVert_\infty = K/r_0^3`$), any eigenstate of energy $`-B < 0`$ with $`V_C \ge 0`$ obeys $`P_2 = \lVert w\rVert^2 \ge B^2/(B^2 + c^2\lVert U\rVert_\infty^2) > 0`$. The form is nonnegative whenever $`d_0\int_0^\infty r U\,dr \le 1`$ ($`d_0 = \sqrt{1 + c^2} - 1`$), giving a finite sufficient threshold for absence of negative eigenvalues (using $`\int r U\,dr \le \min(K/r_0, 5K/(r_0^3\mu^2))`$), whereas $`V_C = r^2`$ retains compact resolvent and an infinite discrete spectrum at every $`\mu`$ (refuting universal empty discrete spectrum for $`V_C \ge 0`$). For $`V_C = 0`$, $`\sigma_{\mathrm{ess}} = [0, \infty)`$, there are no positive-energy or zero-energy $`L^2`$ ground states, and whenever binding occurs at $`\mu = 0`$ (certified rationally for $`K = 4, r_0 = 1`$ and both $`c = \sqrt{8}, 8`$ by a 256-bin integer lower bound $`> 3/4`$ on the trial integral), the ground energy increases strictly continuously to $`0`$ at a unique finite edge $`\mu_c > 0`$. Along the matched-energy family $`V_C = -t(\mu)e^{-r^2/4}`$ holding $`E_0 = -B < 0`$ fixed, variational form convergence and exponential tail bounds prove $`\lim_{\mu\to\infty} P_2(\mu) = 0`$ and $`\lim_{\mu\to\infty} Q(\mu) = 0`$.*
3. *(Additive finite differences vs non-additive phase-sum reversal.) For additive positive increments $`x_i > 0`$ in $`f_\alpha(x) = F_\alpha(1 + x) - F_\alpha(1)`$, the $`k`$-th finite difference ($`k \ge 2`$) has strict sign $`(-1)^{k-1}`$ from $`f_\alpha^{(k)}(x) = (-1)^{k-1}(2k-3)!!(1+x)^{1/2-k}/[2^k(1+2\alpha)]`$. Conversely, for smooth equatorial phase addition $`N_S = (\cos\theta_S, \sin\theta_S, 0)`$ with $`\theta_S = h x_1 \sum_{i\in S}\sigma_i`$, $`\sigma = (1, 1, 1, -1)`$, mixed gradient terms yield 3rd-order difference $`-36 h^4/[8(1+2\alpha)] + O(h^6) < 0`$ and 4th-order difference $`+24 h^4/[8(1+2\alpha)] + O(h^6) > 0`$, reversing both signs.*

### Tier II — Primary-Verified Data Tables (Package 166)

#### Table 1. Package 166: Nonlinear Hessian Accuracy, Steepest-Descent Contour & Ray Ratio, and Discrete $`T_L^4`$ 2-Form Minima

| Sector / Benchmark | Parameters | Primary Metric A | Primary Metric B | Control / Convergence / Error |
|---|---|---|---|---|
| Nonlinear Hessian (100 matrices) | raw $`h = 0.008, 0.004`$ vs comp $`0.0005, 0.00025`$ | max $`\lvert\Delta H\rvert`$: `4.050006e-09`, `2.610805e-10` vs `6.156187e-14`, `3.885781e-15` | max $`\lvert\Delta\det H\rvert`$: `5.087312e-11`, `2.979021e-12` vs `7.765056e-16`, `4.835542e-17` | fine max $`\lvert\Delta V''\rvert`$: `4.329870e-15` |
| Steepest-descent contour & Gram | `12` line pairs; `20` ray pairs; `3` Gram atoms | worst shift err: `1.831027e-15` | $`\alpha = 0.1, A = 0.5, \lambda = 256`$: scaled `1.450833834` vs $`C = 1.450595066`$ | ray diff err: `8.104165e-15`; Gram signed `(-1, 1, 1, 1)` |
| Discrete 2-forms ($`L = 8`$, $`\kappa = 1`$) | $`\alpha = 0, 0.003095, 0.1`$ | $`S_*`$: `0.7511952812`, `0.7514211065`, `0.7572309976` | $`\eta_*`$: `0.0020610141`, `0.0020481289`, `0.0017128492` | cap $`\frac{\pi}{4}(1 - L^{-4}) = 0.7852064158`$; $`\partial_\alpha S_*(0) = 0.0734551138`$ |
| Discrete 2-forms ($`L = 12`$, $`\kappa = 1`$) | $`\alpha = 0, 0.003095, 0.1`$ | $`S_*`$: `0.7513282040`, `0.7515541700`, `0.7573676716` | $`\eta_*`$: `0.0017647720`, `0.0017537645`, `0.0014672290` | cap `0.7853602873`; max $`\lVert D_- F - j\rVert_2 = 3.482556e-15`$ |
| Discrete 2-forms ($`L = 16`$, $`\kappa = 1`$) | $`\alpha = 0, 0.003095, 0.1`$ | $`S_*`$: `0.7513506305`, `0.7515766197`, `0.7573907193` | $`\eta_*`$: `0.0016023287`, `0.0015923471`, `0.0013324608` | cap `0.7853861792`; max proj grad `3.041175e-13` |

#### Table 2. Package 166: Geodesic Speed Bound, Phase-Sum Differences, Screening Threshold $`\mu_c`$, and Fixed-Binding Suppression

| Sector / Benchmark | Parameters | Primary Value A | Primary Value B | Control / Residual / Bound |
|---|---|---|---|---|
| Geodesic speed ($`a = 0.7, b = 0.51`$) | $`\alpha = 0, 0.003095, 0.5`$ | $`n_2^2`$: `1.960784314`, `1.956555816`, `1.560504230` | $`1/b = 1.960784314`$, $`\mu = 0.980196059`$ | worst embedding err (`h = 0.004`): `4.363817e-10` |
| Phase-sum cross differences | $`\alpha = 0.003095, h = 0.05`$, $`m = 2, 3, 4`$ | additive: `-0.0005777289`, `3.897351e-05`, `-4.194295e-06` | crossed: `0.002489190`, `-2.743652e-05`, `1.817705e-05` | signs flip on $`m = 2, 3, 4`$ (`-+-` vs `+-+`) |
| Screening edge $`\mu_c`$ ($`V_C = 0`$) | $`K = 4, r_0 = 1`$; $`R = 40`$, $`h = 0.04 \to 0.02`$ | $`c = \sqrt{8}`$: `1.313528422` $`\to`$ `1.313296225` | $`c = 8`$: `4.409014875` $`\to`$ `4.407768076` | rational lower cert: `0.778827403` (`> 0.75`) |
| Matched-energy ($`c = \sqrt{8}, B = 0.2`$) | $`R = 40, h = 0.04`$; $`\mu = 0.1443805, 1, 4, 16`$ | $`P_2`$: `0.11399833`, `0.07519270`, `0.00411289`, `2.081600e-06` | $`Q`$: `0.24189987`, `0.15519696`, `0.02512180`, `0.0001615472` | $`V_C \ge 0`$ lower bound: `0.0003124024`; depth `1.5400482` |
| Matched-energy ($`c = 8, B = 6.0`$) | $`R = 40, h = 0.04`$; $`\mu = 0.3374162, 1, 4, 16`$ | $`P_2`$: `0.26426380`, `0.24691989`, `0.10183998`, `0.0001436008` | $`Q`$: `0.13981029`, `0.12748717`, `0.08452688`, `0.0019844842` | $`V_C \ge 0`$ lower bound: `0.033962264`; depth `10.318453` |

---

<a id="p167"></a>
## 3. Canonical Trace Sign Boundary, Boillat Linear Degeneracy, Green Integrals, and Lattice Certificates (Package 167)

### Tier I — Exact Continuum Results

**Theorem 3.1 (Canonical Energy-Momentum Tensor Bounds and Exact Trace Sign Boundary).**
*Write $`d = 1 + 2\alpha`$, $`t = V_{0,\cdot}^\mathsf{T}`$, $`S = V_{\mathrm{sp}}^\mathsf{T} V_{\mathrm{sp}}`$, $`C = I_2 + S`$, $`G = \det C \ge 1`$, $`A = C - t t^\mathsf{T}`$, $`X = t^\mathsf{T}\mathrm{adj}(C)t \in [0, G)`$, and $`I_4 = \det S \ge 0`$. On the entire admissible jet domain $`D = \det A = G - X > 0`$ (which implies $`A > 0`$):*
1. *(Pointwise energy and null-margin inequalities.) The canonical tensor $`T = 2 F_\alpha'(D)\eta V\mathrm{adj}(A)V^\mathsf{T} + \mathcal{L}_\alpha I_4`$ obeys the exact pointwise bounds*

```math
-T_{00} = \frac{G/\sqrt{D} - 1 + \alpha(G + X - 1)}{1 + 2\alpha} \ge 0, \qquad -T_{00} + \lambda_{\min}(T_{\mathrm{sp}}) = 2 F_\alpha'(D) X \ge 0,
```

   *with equality in $`-T_{00} = 0`$ iff $`V = 0`$ and equality in $`-T_{00} + \lambda_{\min}(T_{\mathrm{sp}}) = 0`$ iff $`t = 0`$.*
2. *(Exact trace-boundary identity and static rank-2 sign change.) In terms of the spatial and internal $`SO`$-invariants $`(D, X, \lvert t\rvert^2, I_4)`$, the trace quantity $`\Sigma`$ satisfies*

```math
(1 + 2\alpha)\sqrt{D}\,\Sigma = (1 + 2\alpha\sqrt{D})\bigl(I_4 + X + \lvert t\rvert^2\bigr) - (\sqrt{D} - 1)^2.
```

   *On rank-1 static jets ($`y = \sqrt{1 + \lVert V\rVert_F^2} > 1`$), $`\Sigma = -(y - 1)^2/(dy) < 0`$ and $`\mathrm{tr}\,T_{\mathrm{sp}}/(3(-T_{00})) = -\frac{1}{3} - \frac{y-1}{3y[1 + \alpha(y+1)]} \in (-2/3, -1/3)`$ (limit $`-2/3`$ as $`y \to \infty`$ at $`\alpha = 0`$, vs $`-1/3`$ at every fixed $`\alpha > 0`$). On pure timelike nonzero jets ($`D < 1`$), $`\Sigma = 2F'X + 2\mathcal{L}_\alpha > 0`$. On rank-2 static jets ($`D = (1 + x^2)(1 + y^2)`$, $`I_4 = x^2 y^2 \in [0, (\sqrt{D} - 1)^2]`$), $`\Sigma \le 0`$ everywhere at $`\alpha = 0`$ (zero at isotropic $`x = y`$), whereas for every $`\alpha > 0`$ both signs have nonempty interior separated by $`I_4 = (\sqrt{D} - 1)^2/(1 + 2\alpha\sqrt{D})`$ (e.g., $`I_4 = 1/3`$ at $`D = 4, \alpha = 1/2`$).*

**Theorem 3.2 (Boillat Linear Degeneracy, First-Order Lax Expansion, Zero-Speed Root Ordering, and Derivative-to-Budget Ratio).**
1. *(Exact Lax coefficient and $`\alpha = 0`$ linear degeneracy.) With $`H = -2F_\alpha''/F_\alpha' = [D(1 + 2\alpha\sqrt{D})]^{-1}`$ and $`U = p + q\lambda`$, the 1+1D characteristic equation $`P(\lambda) = \lambda^2 - 1 + H U^2 = 0`$ has two everywhere simple roots $`\lambda_\pm = [-Hpq \pm \sqrt{1 + H(q^2 - p^2)}]/(1 + H q^2)`$ on $`D > 0`$, with exact Lax genuine-nonlinearity coefficient*

```math
\Gamma_\pm = -\frac{(H' + H^2)U^3}{\lambda_\pm + H q U} = \frac{3\alpha U^3}{D^{3/2}(1 + 2\alpha\sqrt{D})^2\bigl(\pm\sqrt{1 + H(q^2 - p^2)}\bigr)}.
```

   *At $`\alpha = 0`$, both families are linearly degenerate ($`\Gamma_\pm \equiv 0`$) on all of $`D > 0`$. At fixed $`D > 0`$, $`\Gamma_+ = \frac{3(p + q\lambda_{+,0})^3}{D}\alpha + O(\alpha^2)`$ with $`\lambda_{+,0} = (-pq + \sqrt{D})/(1 + p^2)`$ (while $`U = 0`$ remains an exceptional direction even for $`\alpha > 0`$).*
2. *(Zero-speed root ordering and strict monotonicity of $`R_\alpha(b)`$.) A characteristic vanishes iff $`D + 2\alpha D^{3/2} = p^2`$, fixing unique $`D \in (0, p^2]`$ and $`q = \sqrt{1 + p^2 - D}`$ for $`p > 0`$. Because $`\lambda_+ + \lambda_- = -2Hpq/(1 + H q^2) < 0`$ for $`pq > 0`$, the vanishing root is strictly the upper root $`\lambda_+ = 0`$ (with $`\lambda_- < 0`$; swapping the sign of $`pq`$ zeroes $`\lambda_-`$). Setting $`t = \sqrt{b} \in (0, 1)`$, the ratio $`R_\alpha(b) = (1 + 2\alpha t)/[2(1 - t + \alpha t(1 - t^2))]`$ has numerator of $`dR_\alpha/dt`$ equal to $`1 + \alpha + 3\alpha t^2 + 4\alpha^2 t^3 > 0`$, so $`R_\alpha`$ strictly increases from $`\inf R_\alpha = 1/2`$ (unattained) to $`+\infty`$, with expansion $`R_\alpha(b) = \frac{1}{2} + \frac{1 + \alpha}{2}\sqrt{b} + \frac{1 - \alpha^2}{2}b + O(b^{3/2})`$.*

**Theorem 3.3 (Euclidean/Regularized Green Integrals, Exact 4D Lattice Moments & Small-$`\beta`$ Uniform Remainder, and Punctured-Annulus Sharp Constant).**
1. *(Full-line Euclidean form, positive smoothed Yukawa kernel, and concave regularized remainder.) For the 4D Euclidean Green Hessian $`\partial_i\partial_j G_E`$ integrated over the full real time line $`\tau \in (-\infty, \infty)`$,*

```math
\pi^3 r^7 I = \frac{3}{64} a_0^2 + \frac{7}{32} a_0 a_1 + \frac{43}{64} a_1^2 \qquad \left(\text{sum } \frac{15}{16},\ \text{discriminant } -\frac{5}{64}\right),
```

   *double the half-line coefficients (whose discriminant is $`-5/256`$, refuting $`-1/512`$). The Gaussian-smoothed kernel $`K_\sigma(r; \mu) = \frac{1}{2\sqrt{\pi}}\int_{\sigma^2}^\infty u^{-3/2}\exp(-\mu^2 u - r^2/(4u))\,du > 0`$ matches the erfc-difference identity, obeys $`K_\sigma(0; \mu) = e^{-\mu^2\sigma^2}/(\sqrt{\pi}\sigma) - \mu\,\mathrm{erfc}(\mu\sigma)`$, and gives $`r^7`$-scaled far-field limit $`\lvert F(0)\rvert^2`$. Setting $`t = \lambda^{-2}`$ and $`d = \sqrt{1 - 4t}`$ ($`\lambda > 2`$),*

```math
\pi\delta J(\lambda) = \frac{t}{3} + t^2\left(\frac{25}{12} + \ln t\right) + t^3\left(\frac{97}{10} + 6\ln t\right) + O\bigl(t^4\lvert\ln t\rvert\bigr),
```

   *and the remainder $`\delta J - 1/(3\pi\lambda^2) = -\frac{1}{\pi}\int_0^1 x^4[\lambda^2((1 - x)\lambda^2 + x^2)]^{-1}\,dx`$ is strictly negative, strictly increasing, and strictly concave on all $`\lambda > 2`$ (refuting convexity).*
2. *(Exact 4D lattice moments, rational Hermite enclosures, and $`L`$-uniform $`O(\beta^2)`$ bound.) On the 4D hypercubic lattice with uniform $`S^2`$ spins at $`\beta = 0`$, exact angular integration gives $`E_0 I_2 = 8`$, $`E_0 I_4 = 12`$, $`E_0 D = 21`$, and $`\mathrm{Var}_0 D = 2728/45`$. Because $`f(x) = x^{-1/2}`$ and $`g(x) = (x - 21)\sqrt{x}`$ have $`f^{(4)}, g^{(4)} > 0`$ and $`f^{(5)}, g^{(5)} < 0`$ on $`[1, \infty)`$, exact degree-8 spherical cubature integrated against Hermite lower/upper polynomials yields strict rational enclosures*

```math
\frac{2497470443}{10886400000} < u = E_0[D^{-1/2}] < \frac{3892612254149}{15439477076100}, \qquad \frac{33120359}{5040000} < v = \mathrm{Cov}_0(D, \sqrt{D}) < \frac{116777367263}{15884235675}.
```

   *For every finite torus $`L \ge 3`$, distinct stars share at most one site (giving zero cross-covariance by $`SO(3)`$ invariance), so $`E_\beta D(x) = 21 - \beta c_D(\alpha) + R_L(\beta)`$ with $`c_D(\alpha) = [v + \alpha(2728/45)]/(1 + 2\alpha) > 0`$ and $`L`$-uniform remainder $`\lvert R_L(\beta)\rvert \le 56 M^2 \beta^2`$ ($`M = 525[F_\alpha(113) - F_\alpha(1)]`$, since $`1 \le D \le 113`$).*
3. *(Sharp annular degree-$`\pm 1`$ constant vs logarithmic twist divergence and global single-puncture obstruction.) On any spherical annulus $`0 < a < R`$ with degree $`\pm 1`$, $`F_\alpha(D) - F_\alpha(1) \ge \lvert B\rvert + \frac{\alpha}{1+2\alpha}\lvert B\rvert^2`$ implies (with literal unit subtraction $`F_\alpha(D) - 1`$) the exact lower bound $`E_\alpha^{\mathrm{ann}} \ge 4\pi(R - a) + \frac{4\pi\alpha}{1+2\alpha}[a^{-1} - R^{-1} - (R^3 - a^3)/3]`$, attained identically by $`N = x/r`$ (sharp singular constant $`C_0 = 4\pi`$). Conversely, the smooth homotopic map $`N(r, \omega) = R_z(1/r)\omega`$ satisfies $`E_0^{\mathrm{ann}} \ge \pi^2\ln(R/a) \to \infty`$ as $`a \downarrow 0`$. Globally, a constant limit at $`\infty`$ forces degree $`0`$ on large spheres (ruling out any smooth global single-puncture degree-1 map), and literal unit subtraction leaves nonzero vacuum density $`-\alpha/(1 + 2\alpha) < 0`$ for $`\alpha > 0`$.*

### Tier II — Primary-Verified Data Tables (Package 167)

#### Table 3. Package 167: Canonical Trace Boundary, Boillat / Lax Precision, and Euclidean & Regularized Green Integrals

| Sector / Benchmark | Parameters | Primary Metric A | Primary Metric B | Control / Error |
|---|---|---|---|---|
| Canonical tensor (`600` tests) | `200` matrices $`\times 3\ \alpha`$; edge $`\min D = 10^{-6}`$ | raw max err: `0.0002025320` | compensated max err: `6.821210e-13` | `120` 55-digit arbiter controls passed |
| Static trace boundary ($`D = 4`$) | $`\alpha = 0, 0.003095, 0.5`$ | $`I_{4,\mathrm{zero}}`$: `1`, `0.987771390`, `0.333333333` | $`\Sigma(I_4 = 0)`$: `-0.5`, `-0.496924040`, `-0.25` | $`\Sigma(I_4 = 1)`$: `0`, `0.006151920`, `0.5` |
| Zero-speed roots ($`\alpha = 0.003095`$) | $`p = 1, 1.5, 2`$ ($`pq > 0`$) | $`\lambda_-`$: `-0.999995327`, `-0.926663376`, `-0.811327808` | $`\lambda_+`$: `1.10683e-16`, `-7.63774e-17`, `-8.79625e-17` | Lax $`9\times 9`$ $`\gamma_1`$ max err: `7.737019e-16` |
| Ratio $`R_\alpha(b)`$ & Green form | $`\alpha = 0.003095, \sqrt{b} = 0.01, 0.99`$; Green $`r = 1`$ | $`R_\alpha`$: `0.505065980`, `50.0015227` | $`\pi^3 r^7 I(1,0), (0,1), (1,1)`$: `0.046875`, `0.671875`, `0.9375` | quad err `2.220446e-16`; far $`r = 128`$: `0.994895477` |
| Regularized integral $`\delta J(\lambda)`$ | $`\lambda = 2.5, 10, 1000`$ | $`\delta J`$: `0.0104548625`, `0.00097476210`, `1.06099561e-07` | $`\delta J - \text{series}(t^3)`$: `-0.006875920`, `-2.906741e-07`, `-1.098920e-22` | max FP64 quad err: `4.336809e-19` |

#### Table 4. Package 167: 4D Lattice Expectation Outward Rational Enclosures vs V100 Quadrature and Annular Puncture Bounds

| Sector / Benchmark | Parameters | Lower Bound (Outward) / Radial Cost | V100 Estimate / Twist Cost | Upper Bound (Outward) / Twist Lower |
|---|---|---|---|---|
| Single-site $`u = E_0[D^{-1/2}]`$ & $`v`$ | exact cubature vs V100 $`4\times 2^{20}`$ | $`u > 0.22941196`$, $`v > 6.57149`$ | $`u \approx 0.23327803`$, $`v \approx 6.88711686`$ | $`u < 0.25212074`$, $`v < 7.35178`$ |
| Lattice $`E_0[2F_\alpha']`$ & $`c_D`$ ($`\alpha = 0`$) | outward-rounded from exact Fractions | $`E_0[2F_0'] > 0.2294119`$, $`c_D > 6.57149`$ | `0.2332780336`, `6.88711686` | $`E_0[2F_0'] < 0.2521208`$, $`c_D < 7.35178`$ |
| Lattice $`E_0[2F_\alpha']`$ & $`c_D`$ ($`\alpha = 0.003095`$) | outward-rounded from exact Fractions | $`E_0[2F_\alpha'] > 0.2341525`$, $`c_D > 6.71754`$ | `0.2379948455`, `7.03121939` | $`E_0[2F_\alpha'] < 0.2567217`$, $`c_D < 7.49303`$ |
| Lattice $`E_0[2F_\alpha']`$ & $`c_D`$ ($`\alpha = 0.5`$) | outward-rounded from exact Fractions | $`E_0[2F_\alpha'] > 0.6147059`$, $`c_D > 18.44130`$ | `0.6166390168`, `18.59911399` | $`E_0[2F_\alpha'] < 0.6260604`$, $`c_D < 18.83145`$ |
| Punctured annulus ($`R = 1, a = 1/64`$) | $`\alpha = 0`$ radial vs twist $`R_z(1/r)`$; $`\alpha = 0.003095, 0.5`$ | radial ($`\alpha = 0, 0.003095, 0.5`$): `12.3700211`, `14.7923166`, `209.243165` | twist ($`\alpha = 0`$): `45.1868206` | twist lower $`\pi^2\ln(64)`$: `41.0465308` |

---

<a id="p168"></a>
## 4. Minimax Regularizations, Regular Subsonic Scattering, Null-Wave Evolution, and Covariant Hessian / BZ Reduction (Package 168)

### Tier I — Exact Continuum Results

**Theorem 4.1 (Log-Convex Minimax Ratio $`Q_\alpha`$ and Bifurcation of Two Regularized Denominators).**
*For $`A = 1 - x^2 \in (0, 1)`$, $`d = 1 + 2\alpha`$, and $`Q_\alpha(b) = (b^{-1/2} + 2\alpha)^3/[d^3\sqrt{A - b}]`$ on $`b \in (0, A)`$:*
1. *(Unique strict global minimizer and strict $`\alpha`$-decrease.) Because $`2(\ln Q_\alpha)' = (A - b)^{-1} - 3/[b(1 + 2\alpha\sqrt{b})]`$ increases strictly from $`-\infty`$ to $`+\infty`$, $`Q_\alpha`$ is strictly log-convex and has a unique global minimizer $`b_*(\alpha)`$ defined by $`4b + 2\alpha b^{3/2} = 3A`$ (at $`\alpha = 0`$: $`b_0 = 3A/4`$, $`Q_0(b_0) = 16/(3\sqrt{3}A^2)`$). Both $`b_*(\alpha)`$ and $`Q_*(\alpha)`$ decrease strictly for all $`\alpha \ge 0`$, with initial slopes $`b_1 = -b_0^{3/2}/2 < 0`$ and $`q_1 = 6(\sqrt{b_0} - 1) < 0`$.*
2. *(Two-branch denominator regularization.) Setting $`m = 3/4`$, $`z = \gamma^2`$, $`y = A - b`$, and $`Q_{\gamma, h}(b) = \gamma(b^2 + z)^{-m}(y^2 + z)^{-h}`$, the stationary polynomial $`b y[(h + m)b - mA] + z(h y - m b) = 0`$ has three simple roots at $`z = 0`$ ($`0, B = mA/(m+h), A`$); for small $`\gamma > 0`$, the interior root near $`B`$ is the unique global minimizer, obeying*

```math
B(\gamma) = B + \frac{m^2 - h^2}{m h A}\gamma^2 + O(\gamma^4), \qquad \frac{Q_{\gamma,h}(B(\gamma))}{\gamma} = K_h\!\left[1 - \left(\frac{m}{B^2} + \frac{h}{(A - B)^2}\right)\gamma^2 + O(\gamma^4)\right],
```

   *where $`K_h = B^{-2m}(A - B)^{-2h}`$. For $`h = 1/4`$, $`B = 3A/4`$, $`K_{1/4} = Q_0(b_0)`$, $`c_1 = 8/(3A)`$, and $`d_1 = -16/(3A^2)`$. By contrast, the literal printed square-root exponent $`h = 1/2`$ forces $`B = 3A/5`$, $`c_1 = 5/(6A)`$, $`d_1 = -125/(24A^2)`$, and a zeroth-order normalization discrepancy $`K_{1/2}/Q_0(b_0) = 5^{5/2}/(32\sqrt{A}) > 1`$.*

**Theorem 4.2 (Regular Subsonic Scattering Positivity, Exact Phase Asymmetry $`\Lambda`$, and Exact Null-Wave Transport vs Off-Null Lax Scaling).**
1. *(No sign change for $`0 < u < 1`$, unitary real-$`\omega`$ scattering, and exact $`\Lambda`$ formula.) With $`D = 1 + g^2 - u^2`$, $`f = (D^{-1/2} + 2\alpha)/(1 + 2\alpha)`$, and $`h = D^{-3/2}/(1 + 2\alpha)`$, the exact linearized coefficients are $`A = f + h u^2`$, $`B = -2hgu`$, and $`C = f - h g^2 = [(1 - u^2)D^{-3/2} + 2\alpha]/(1 + 2\alpha)`$. Hence for every subsonic $`0 < u < 1`$, $`C > 0`$ strictly at arbitrary profile height $`g_0`$ (a formal sign change requires $`u^2 > 1`$ and $`D = [(u^2 - 1)/(2\alpha)]^{2/3}`$). At $`g \to 0`$, the port speed ratio is $`C/A = (D + 2\alpha D^{3/2})/(1 + 2\alpha D^{3/2}) < 1`$. Because $`C > 0`$ everywhere, $`\psi = e^{i\widetilde\omega\zeta}y`$ ($`\zeta' = B/(2C)`$, $`\widetilde\omega = \omega(1 + i\varepsilon)`$) is globally regular, real-$`\omega`$ scattering satisfies $`S^\dagger S = I`$ ($`\lvert S_{21}\rvert = \lvert S_{12}\rvert`$), and for all $`\varepsilon \ge 0`$ (even with nonzero reflection)*

```math
\Lambda = 20\log_{10}\frac{\lvert S_{21}\rvert}{\lvert S_{12}\rvert} = -\frac{20\omega\varepsilon}{\ln 10}\int_0^L \frac{B(x)}{C(x)}\,dx \xrightarrow{\varepsilon\downarrow 0} 0.
```

2. *(Exact off-null Lax expansion vs exact null-wave transport.) Along the ray $`p = \xi, q = -\xi/2`$ ($`D = 1 + 3\xi^2/4`$), the upper Lax coefficient expands analytically in odd powers as $`\Gamma_+ = \gamma_3\xi^3 + \gamma_5\xi^5 + O(\xi^7)`$ with*

```math
\gamma_3 = \frac{3\alpha}{8(1 + 2\alpha)^2}, \qquad \gamma_5 = -\frac{9\alpha(1 + 10\alpha)}{64(1 + 2\alpha)^3}.
```

   *On the null launch ray $`q = -p`$, however, every smooth unidirectional wave $`\phi(t,x) = f(x - t)`$ keeps $`D \equiv 1`$ identically and solves all three strictly hyperbolic PDEs (root $`\alpha = 0`$, mixed $`\alpha = 0.003095`$, and polynomial), translating rigidly with zero generation of new harmonics (preserving the input spectrum). In particular, for the pure-tone launch $`f(x) = \xi\sin x`$, one has exact $`r_3(T) \equiv 0`$, $`H = \pi\xi^2`$, and unit normalized peak slope $`\max\lvert\phi_x(T)\rvert/\xi \equiv 1`$; thus neither a third-harmonic power law nor inter-action suppression is defined on $`q = -p`$, whereas $`q = -p/2`$ activates genuine third-harmonic generation.*

**Theorem 4.3 (Covariant Equatorial Second Variation, Gauge-Pullback Kernel, and Exact Brillouin-Zone Translation Reduction).**
1. *(Covariant equatorial Hessian and gauge pullback.) Around $`v = (a, j, 0, 0)^\mathsf{T}`$, $`z = \eta v`$, $`b = 1 - a^2 + j^2 > 0`$, expanding $`D = b + 2 z^\mathsf{T} e + e^\mathsf{T}\eta e + m^\mathsf{T}(b\eta - z z^\mathsf{T})m - (b - 1)t^2 + O(3)`$ ($`t = \delta\theta, m = \partial\delta\theta, e = \delta u`$) gives a block-diagonal second variation $`H_{tt} = f(b - 1)`$, $`H_{mm} = -f(b\eta - z z^\mathsf{T})`$, $`H_{ee} = K = -f\eta + h z z^\mathsf{T}`$ ($`f = 2F_\alpha'(b)`$, $`h = -4F_\alpha''(b)`$). The $`k = 0`$ latitudinal frequency obeys $`\Omega_\theta^2 = (a^2 - j^2)/(1 + j^2)`$ (positive, zero, or negative depending on $`a^2 \gtrless j^2`$), with exact dispersion $`[(1 + j^2)\omega + a j k_1]^2 = b k_1^2 + b(1 + j^2)\lvert k_\perp\rvert^2 + (1 + j^2)(a^2 - j^2)`$ (minimum positive branch $`\sqrt{(a^2 - j^2)(1 - a^2)/b}`$ for $`j^2 < a^2 < 1`$). The $`4\times 4`$ matrix $`K = H_{ee}`$ has $`\det K_{01} = -f[f - h(b - 1)] < 0`$ and is strictly invertible; the exact gauge zero direction $`(c\,d\chi, d\chi)`$ belongs to $`\ker(J^\mathsf{T} K J) = \ker J`$ under the surjective map $`J : (\partial\delta\varphi, \delta A) \mapsto \partial\delta\varphi - c\delta A`$, not to $`\ker K`$.*
2. *(Exact BZ translation reduction and $`10/9`$ area-normalization factor.) Averaging over common momentum shifts eliminates all off-diagonal lattice displacements $`\delta_1 \neq \delta_2`$, reducing the double Brillouin-zone integral identically (both continuously and on any discrete $`N^2`$ torus resolving displacements) to*

```math
I = \frac{w}{z_*^2}\bigl[(\mu^2 + z_*)\langle(\mu^2 + E)^{-1}\rangle - 1\bigr], \qquad w = 1 + \frac{\ell^4}{2},
```

   *where $`z_* = 4`$ (square) or $`z_* = 6`$ (triangular). Because a $`60^\circ`$ rhombic cell of unit edge $`\ell = 1`$ has area $`\sqrt{3}/2`$ (not $`1`$), unit-edge normalization sets $`w = 3/2`$ while unit-area normalization sets $`\ell^2 = 2/\sqrt{3}, w = 5/3`$, multiplying the triangular integral and ratio $`I_{60}/I_{90}`$ by the exact factor $`10/9`$.*

### Tier II — Primary-Verified Data Tables (Package 168)

#### Table 5. Package 168: Minimax $`Q_\alpha`$ & Two Regularizations ($`h = 1/4`$ vs Literal $`h = 1/2`$) and Regular Subsonic Scattering

| Sector / Benchmark | Parameters | Primary Value A | Primary Value B | Control / Error / Exact Limit |
|---|---|---|---|---|
| Minimax $`Q_\alpha`$ ($`x = 0.5`$) | $`\alpha = 0, 0.003095, 0.5`$ | $`b_*`$: `0.5625`, `0.561848283`, `0.479493198` | $`Q_*/Q_0`$: `1`, `0.995389159`, `0.641036345` | $`b_1 = -0.2109375`$, $`q_1 = -1.5`$, max FP64 $`b`$ err `7.92578e-17` |
| Regularized $`h = 1/4`$ ($`x = 0.5`$) | $`\gamma = 10^{-2}, 10^{-6}`$ | $`b_*`$: `0.562856345`, `0.562500000` | $`Q_*/(\gamma Q_0) - 1`$: `-0.0009478498`, `-9.481481e-12` | $`c_1 = 3.55555556`$, $`d_1 = -9.48148148`$ |
| Literal $`h = 1/2`$ ($`x = 0.5`$) | $`\gamma = 10^{-2}, 10^{-6}`$ | $`b_*`$: `0.450111207`, `0.450000000` | $`Q_*/(\gamma Q_0) - 1`$: `1.01531251`, `1.01717883` | $`c_1 = 1.11111111`$, $`d_1 = -9.25925926`$ ($`B = 3A/5`$) |
| Subsonic profiles ($`w = 1`$) | $`(g_0, u) = (0.8, 0.5), (1.5, 0.75), (2, 0.75)`$ | $`\min C`$: `0.46099250`, `0.10484248`, `0.052666679` | end $`C/A`$: `0.75100111`, `0.43850578`, `0.43850578` | $`\int B/C`$: `-16.852436`, `-77.930224`, `-98.198321` |
| Regular BVP ($`g_0 = 1.5, u = 0.75, w = 1`$) | $`\omega = 1`$, $`N = 8000`$, $`\varepsilon = 0`$ vs $`0.1`$ | $`\lvert S_{21}\rvert`$: `0.999950980` vs `0.0045850810` | $`\lvert S_{12}\rvert`$: `0.999950980` vs `1.89182259e-06` | $`\Lambda`$: `-9.93257e-14` vs `67.68933209`; max IVP err `2.440308e-05` |

#### Table 6. Package 168: Exact Null-Wave Transport vs Off-Null Scaling, Covariant Hessian Precision, and BZ Quadrature Ratios

| Sector / Benchmark | Parameters | Primary Metric A | Primary Metric B | Control / Error Bound |
|---|---|---|---|---|
| Lax ray $`q = -p/2`$ ($`\alpha = 0.003095`$) | $`\xi = 0.1, 0.01, 0.001`$ | $`\gamma_3 = 0.0011463888`$, $`\gamma_5 = -0.0004404745`$ | $`\Gamma_+`$: `1.142003e-06`, `1.146345e-09`, `1.146388e-12` | $`(\Gamma_+ - \text{series})/\xi^7`$: `0.0001917930` |
| V100 evolution ($`N = 512, 4096`$ steps) | null $`q = -p`$ (`48` runs) vs off-null $`q = -p/2, \xi = 0.2`$ | null max $`r_3 = 1.144562e-16`$, max $`\lvert\Delta H\rvert = 1.373446e-11`$ | off-null $`r_3`$ (`root`, `mixed`, `poly`): `8.670761e-05`, `8.515424e-05`, `8.375514e-05` | `1` CFL batch rejected ($`\Delta t = \Delta x`$); null slope err `2.42880e-11` |
| Covariant equatorial Hessian | `50` points, $`\min b = 10^{-4}`$ (`45` comps) | FP64 coarse/half err: `0.3239047`, `0.9101598` | 70-digit arbiter max err: `5.102485e-16` | $`K = H_{ee}`$ invertible; gauge in $`\ker J`$ |
| BZ ratios ($`N = 1024^2`$, unit edge) | $`\mu = 0.1, 0.3, 1.0, 3.0`$ | $`I_{60}/I_{90}`$: `0.4099610582`, `0.4265853745`, `0.4778253450`, `0.5817115186` | unit-area ($`\times 10/9`$): `0.4555122869`, `0.4739837495`, `0.5309170500`, `0.6463461318` | $`1024^2`$ max cert err (`unit_length`): `4.47587e-16` |
| BZ grid threshold ($`\mu = 0.1`$) | $`N = 64, 128, 256, 512`$ (`unit_length`) | $`I_{60}/I_{90}`$: `0.4121438301`, `0.4099708115`, `0.4099610584`, `0.4099610582` | cert err bound: `0.00218277`, `9.75335e-06`, `2.12882e-10`, `2.82621e-16` | $`128^2`$ fails $`10^{-10}`$; $`512^2`$ first passes |

---

<a id="p169"></a>
## 5. Exponential Maximizer Monotonicity, Sign-Changing BVP Transmission, Traveling-Profile Releases, and Torus/Tensor Extrema (Package 169)

### Tier I — Exact Continuum Results

**Theorem 5.1 (Strict Monotonicity of $`M(b)`$ and Global Uniqueness of the Exponential Maximizer).**
*Set $`s = \sqrt{b} \in (0, 1]`$, $`t = 2\alpha \ge 0`$, $`A = 1 + ts`$, $`C = 1 + ts^3`$, $`H = 2 + 3ts - ts^3`$, $`n(b) = \sqrt{C/A}/s`$, and $`J(b) = e^{-\kappa n(b)}(n'(b))^2`$ ($`\kappa > 0`$). Because $`n'(b) = -H/(4 s^3 A^{3/2}\sqrt{C}) < 0`$, $`(\ln J)'(b) = (-n'(b))(\kappa - M(b))`$ where $`M(b) = 2 n''(b)/(n'(b))^2`$. Differentiating $`M`$ with respect to $`s`$ gives*

```math
M_s(s) = \frac{3}{\sqrt{A}\,C^{3/2} H^3}\sum_{j=0}^6 t^j P_j(s) > 0 \qquad \forall\, s \in (0, 1],\ t \ge 0,
```

*because $`P_0, P_1, P_2, P_3`$ have strictly positive coefficients and every negative term in $`P_4 = 63s^4 + 804s^6 + 570s^8 + 20s^{10} - s^{12}`$, $`P_5 = 270s^7 + 486s^9 - 38s^{11} + 2s^{13}`$, and $`P_6 = 180s^{10} - 40s^{12} + 4s^{14}`$ is strictly dominated on $`(0, 1]`$ by its preceding positive term. Consequently, $`M(b)`$ increases strictly from $`M(0^+) = 0`$ to $`M(1) = 6(1 + 4\alpha)`$, so $`J(b)`$ admits a unique interior global maximizer $`b_* \in (0, 1)`$ iff $`0 < \kappa < 6(1 + 4\alpha)`$, and a unique boundary maximum at $`b_* = 1`$ for all $`\kappa \ge 6(1 + 4\alpha)`$ (with horizontal tangency at equality), obeying $`b_* = (\kappa/6)^2(1 + O(\kappa))`$ as $`\kappa \downarrow 0`$ and $`b_* = 1 - \frac{1 + t}{3(9t^2 + 9t + 1)}[6(1 + 2t) - \kappa] + O([6(1 + 2t) - \kappa]^2)`$ as $`\kappa \uparrow 6(1 + 4\alpha)`$ ($`b_* = \min(1, \kappa^2/36)`$ at $`\alpha = 0`$).*

**Theorem 5.2 (Sign-Changing Liouville Transmission Limits, Supercritical Temporal Growth, and Traveling-Profile Non-Existence / Characteristics).**
1. *(Exact Liouville transmission identity, simple-zero finite limit, and cubic-zero $`\nu^{-2/3}`$ law.) For $`A_c = A + i\omega\nu`$, $`C_c = C + 2i\eta`$ ($`\nu, \eta > 0`$), and $`Z = A_c\psi' - i\omega B\psi`$ with identical left/right external port bases, removing the scalar trace $`i\omega B/A_c`$ leaves a traceless first-order system with $`\det T = S_{21}/S_{12}`$, yielding for arbitrary dissipation (independent of $`\eta`$)*

```math
\Lambda = 10\log_{10}\frac{T_{21}}{T_{12}} = \frac{40}{\ln 10}\int \frac{\omega^2\nu B}{A^2 + \omega^2\nu^2}\,dx.
```

   *Across simple zeros $`x_H`$ of $`A(x)`$ (verified as two simple zeros when the finite plateau actually crosses the threshold), $`\Lambda`$ has the finite limit $`\sum_{x_H} \frac{40\pi\lvert\omega\rvert}{\ln 10}\frac{B(x_H)}{\lvert A'(x_H)\rvert}`$ as $`\nu \downarrow 0`$; across a cubic zero $`A(x) = c_3(x - x_H)^3(1 + o(1))`$, scaling $`x - x_H = (\lvert\omega\rvert\nu_H/\lvert c_3\rvert)^{1/3} t`$ yields $`\Lambda_H \sim \frac{80\pi}{3\ln 10}\frac{B_H\lvert\omega\rvert^{1/3}}{\lvert c_3\rvert^{1/3}}\nu_H^{-2/3}`$. On any constant supercritical plateau ($`A > 0, C > 0, d_k = 2\eta + \nu k^2 > 0`$), the temporal characteristic polynomial $`C\sigma^2 + (2ikB + d_k)\sigma - A k^2 = 0`$ has no purely imaginary roots and preserves root counts across $`B`$, so every $`k \neq 0`$ carries exactly one growing root $`\mathrm{Re}\,\sigma_+ > 0 > \mathrm{Re}\,\sigma_-`$.*
2. *(Free traveling-profile obstruction and finite rear-edge escape time.) For a traveling equatorial profile at $`0 < v < 1`$ ($`h = 1 - v^2 > 0`$, $`D = 1 + h u^2`$), the unmodified free equatorial PDE requires $`h(F_\alpha'(D)u)' = 0`$. Since $`d(F_\alpha'(D)u)/du = [D^{-3/2}/2 + \alpha]/(1 + 2\alpha) > 0`$, only constant slopes solve the free equation, ruling out localized inhomogeneous free traveling profiles. On a prescribed moving profile $`u(\xi)`$ ($`\xi = x - vt`$), the transverse characteristics $`c_\pm = (v u^2 \pm \sqrt{D})/(1 + u^2)`$ satisfy $`c_- - v = -(\sqrt{D} + v)/(1 + u^2) < 0`$ everywhere (even where $`c_- > 0`$ in the lab frame, $`c_- = 0 \iff u = 1/v`$) and $`c_+ < 1`$ for $`u > 0`$, so slow characteristics escape the rear edge $`\xi = -W`$ in finite time*

```math
\tau = \frac{1}{h}\int_0^W\Bigl[\sqrt{1 + h u_0^2\,\mathrm{sech}^4(y/W)} - v\Bigr]\,dy = \frac{W\tanh(1)}{\sqrt{h}}\,u_0 - \frac{v W}{h} + O(u_0^{-1}).
```

   *The conserved comoving integral $`E_{\mathrm{co}}`$ and laboratory Hamiltonian density $`e_{\mathrm{lab}}`$ are both sign-indefinite for $`u_0 > 0`$; thus a large positive right-hand laboratory fraction does not represent a positive localization probability.*

**Theorem 5.3 (Oriented Torus Degree $`-2`$, Finite-Strip Modular Non-Vanishing, and Exact Unitary Spin-Chain Extremum).**
1. *(Oriented torus degree $`-2`$ and modular finite-strip non-vanishing.) On the periodic torus $`(x, y) = (2\pi u, 2\pi v)`$, the transverse map vanishes only at $`(0, 0)`$ ($`d_3 = -6 - \mu`$) and $`\pm(2\pi/3, -2\pi/3)`$ ($`d_3 = 3 - \mu`$), giving critical set $`\mu \in \{-6, 3\}`$. For $`-6 < \mu < 3`$, the north pole has exactly two regular preimages with Jacobian determinant $`-3\delta^2 t^2/2 < 0`$ at each, proving oriented degree $`-2`$ (refuting $`+2`$; exterior $`\mu`$ intervals have degree $`0`$). On an open strip at $`\mu = -1/2`$, $`H^2 \ge m^2`$ with $`m = \delta(-6\cos x - \mu)/\sqrt{16 + \delta^2}`$ vanishes only at $`\cos x = -\mu/6 = 1/12`$, restricting any exact zero mode to those two momenta, where the off-diagonal tridiagonal determinant satisfies a 2-term linear recurrence whose nonzero residues over $`\mathbb{F}_{73}`$ ($`\delta = 0.5`$) and $`\mathbb{F}_{157}`$ ($`\delta = 1`$) prove exact absence of zero modes across all $`k`$ for all six strips $`W \in \{24, 40, 64\}`$ (leaving two avoided crossings per period).*
2. *(Exact unitary maximum, strict injection gap, and algebraic polar characterization.) For the open transverse-field spin chain $`H = h\sum_{j=0}^{N-1} Z_j + k\sum_{j=0}^{N-2} X_j X_{j+1}`$ ($`N \ge 2`$, $`1 \le r \le N - 1`$), because $`\{Y_r, H_r\} = 0`$ and $`[X_0, H_r] = [X_0, Y_r] = 0`$, conditional unitary rotation yields exact maximum $`M_r = A + \sqrt{A^2 + B^2}`$ ($`A \le 0`$ by variational trial $`Y_r\psi_0`$). Whenever $`h \neq 0`$ (and $`k \in \mathbb{R}`$), the Jordan–Wigner coupling matrix $`K_{ij} = h\delta_{ij} - k\delta_{i,j+1}`$ has $`\det K = h^N \neq 0`$, guaranteeing a unique gapped ground state $`\psi_0`$ of definite $`\prod_{j=0}^{N-1} Z_j`$ parity ($`\langle X_0\rangle = 0`$); the post-rotation density matrix is then block-diagonal in $`X_0`$ with equal weights $`1/2`$, so it cannot equal the unique pure ground state $`\psi_0`$, proving the strict inequality $`M_r < -h\langle Z_0\rangle`$ for all $`N \ge 2`$, $`1 \le r \le N - 1`$, $`h \neq 0`$, and $`k \in \mathbb{R}`$ (whereas at $`h = 0`$ the ground state is degenerate and both sides vanish identically, $`M_r = 0 = -h\langle Z_0\rangle`$). At $`h = 1`$, Jordan–Wigner reduction with $`K_{ij} = \delta_{ij} - k\delta_{i,j+1}`$ and polar factor $`G = K(K^\mathsf{T} K)^{-1/2}`$ yields $`A = -G_{rr} + k(G_{r,r-1} + G_{r+1,r})`$, $`B^2 = \det(G_{[0,r),[1,r+1)})^2`$, and the exact algebraic characterization $`F(k, m) = B^2 + 2Am - m^2 = 0`$, $`F_k(k, m) = 0`$, $`b = 1/(16k^2)`$. Bernstein-ellipse Chebyshev certificates (degree 20 coarse + degree 44 at 65 digits) prove strict concavity $`F_{kk} < 0`$ on the candidate intervals for the checked levels $`m`$ and certify unique continuous global maxima over $`b \in [1/200, 1]`$ (equivalently $`k \in [1/4, \sqrt{12.5}]`$) for all nine finite pairs $`(N, r) \in \{6, 8, 10\}\times\{1, 2, 3\}`$ (refuting a universal $`b_c = 1/16`$).*

### Tier II — Primary-Verified Data Tables (Package 169)

#### Table 7. Package 169: Exponential Maximizer, Sign-Changing Liouville Transmission, and V100 Compensated Releases

| Sector / Benchmark | Parameters | Primary Metric A | Primary Metric B | Control / Limit / Drift |
|---|---|---|---|---|
| Exponential maximizer $`b_*`$ | $`(\alpha, \kappa) = (0, 6), (0.003095, 6), (0.003095, 6.074), (1, 10)`$ | $`b_*`$: `1.0`, `0.976528833`, `0.999911075`, `0.488347569` | $`J(b_*)`$: `0.0006196880`, `0.0006123558`, `0.0005684278`, `4.371939e-06` | `24` grid pts; 75-digit deriv err `3.53737e-74` |
| Two-sided sign-changing BVP | $`n = 8000, \eta = 0.005, \nu = 0.05`$; $`g_0 = 1.5, 2`$ | $`T_{21}`$: `0.457834270`, `0.327974746`; $`T_{12}`$: `1.837635e-06`, `2.153447e-06` | $`\Lambda`$ (dB): `53.96448978`, `51.82706317` | max $`\lvert\Lambda - \text{int}\rvert`$: `7.88425e-10` dB; min scan $`T_{12} = 1.28180e-47`$ |
| Singular $`\nu \downarrow 0`$ limits | simple ($`g_0 = 1.5, 2`$, $`\nu = 4\times 10^{-4}`$) vs cubic ($`\nu = 5\times 10^{-5}`$) | simple: `45.8624134` $`\to`$ `45.7944060`, `39.6691878` $`\to`$ `39.5656576` | cubic scaled $`\nu^{2/3} I`$: `2.09439508` $`\to`$ `2.09439510` | $`2^{-52}`$ scan crossing ($`n = 8000`$): $`\beta = 0.79421394`$, `0.65296987` |
| Supercritical temporal roots | $`g_0 = 1.5, \eta = 0.002, k = 0.5`$ vs $`g_0 = 2, \eta = 0.005, k = 2`$ | $`\mathrm{Re}\,\sigma_+`$: `0.003123858`, `0.079112323` | $`\mathrm{Re}\,\sigma_-`$: `-0.010429933`, `-0.229999064` | `18/18` cases have unique growing root |
| Prescribed V100 releases ($`n = 1024`$) | $`\alpha = 0.003095`$; $`u_0 = 4, 8, 12`$; `8000` comp steps | shift $`\Delta x_{\mathrm{cm}}/(vT)`$: `1.92221007`, `2.34408527`, `2.48615173` | lab front: `0.97682421`, `0.99839633`, `0.99982475` | escape $`\tau`$: `6.117216`, `12.422182`, `18.856626`; fine comp drift `8.72328e-14` (spectral `1.25413e-08`) |

#### Table 8. Package 169: Torus Degree ($`-2`$), Finite-Strip Modular Certificates, and Isolated Continuous Tensor Extrema

| Sector / Benchmark | Parameters | Primary Value A | Primary Value B | Certificate / Curvature / Margin |
|---|---|---|---|---|
| Torus degree & finite strips | $`\delta = 0.5, 1`$; $`n = 144`$; strips $`W = 24, 40, 64`$ | degree `-2`, `-2`; bulk gap `0.5282338`, `1.0527374` | $`W = 64`$ $`\lambda_+`$: `8.548138e-07` ($`\delta = 0.5`$), `1.146682e-12` ($`\delta = 1`$) | $`\mathbb{F}_{73}`$ dets (`71`, `5`, `30`); $`\mathbb{F}_{157}`$ (`147`, `70`, `152`) |
| Tensor extrema ($`N = 6`$, $`r = 1, 2, 3`$) | certified radius $`10^{-18}`$ in $`k`$ | $`b_*`$: `0.08269248283`, `0.06224976321`, `0.05007964022` | ratio: `5.00283425`, `47.77321830`, `614.55272385` | $`F_{kk} \le`$ `-0.681432`, `-0.043669`, `-0.010934`; $`k_1 \in [0.859375, 0.8828125]`$ |
| Tensor extrema ($`N = 8`$, $`r = 1, 2, 3`$) | certified radius $`10^{-18}`$ in $`k`$ | $`b_*`$: `0.08554482710`, `0.06909271645`, `0.06026750224` | ratio: `4.95923416`, `44.40224895`, `486.56776458` | $`F_{kk} \le`$ `-0.746692`, `-0.052755`, `-0.012405`; $`k_1 \in [0.84375, 0.8671875]`$ |
| Tensor extrema ($`N = 10`$, $`r = 1, 2, 3`$) | certified radius $`10^{-18}`$ in $`k`$ | $`b_*`$: `0.08652462613`, `0.07187455757`, `0.06494953091` | ratio: `4.94785043`, `43.40512798`, `449.82474158` | $`F_{kk} \le`$ `-0.769422`, `-0.057055`, `-0.013779`; $`k_1 \in [0.8359375, 0.859375]`$ |

---

## 6. Tier III — Honest Exclusions, Negative Controls, and `OPEN` Ledger

Every negative test, refuted claim, computational boundary, and unclosed continuum problem from Packages **166–169** is preserved explicitly in Table 9 with verified primary-archive paths.

#### Table 9. Consolidated Exclusions and `OPEN` Boundaries (Packages 166–169)

| Pkg | Item / Boundary | Status | Exact Scope & Exclusion Summary | Primary Archive Path |
|---|---|---|---|---|
| 166 | $`n_2^2 > 1/b`$, universal empty discrete spectrum ($`V_C \ge 0`$), & 2-atom negative Gram | `EXCLUDED` | For $`\alpha > 0`$, $`1 < n_2^2 < 1/b`$ strictly; $`V_C = r^2`$ preserves infinite discrete spectrum for all $`\mu`$; $`d_0 K/r_0 \le 1`$ prevents initial binding; two unit-modulus phase weights yield midpoint (PSD); opposite contour sheet grows as $`\exp(+\lambda B\sqrt{r})`$; raw 4th-order determinant subtraction misses $`10^{-14}`$ ($`2.98\times 10^{-12}`$); collinear phase addition flips 3rd and 4th differences. | `archive_166/REJECTED.md` |
| 166 | Certified continuum $`\mu_c`$, intermediate $`P_2/Q`$ monotonicity, $`L \to \infty`$ limit, & V100 check | `OPEN` | Continuum $`\mu_c`$ is not enclosed in a two-sided certified numerical interval; strict monotonicity of $`P_2, Q`$ between sampled matched-energy points and arbitrary well shapes remains open; integrability of $`V V^{\mathsf{T}}`$ required for Gram expectation and cut-lip choice for contour; $`\lim_{L\to\infty}\eta_*`$ not established from three sizes; V100 SSH unavailable (CPU FP64 fallback verified). | `archive_166/OPEN.md` |
| 167 | Universal $`\Sigma < 0`$, lower-root zeroing, half-line Green discriminant, & global puncture | `EXCLUDED` | Static rank-2 jets change $`\Sigma`$ sign at every $`\alpha > 0`$ ($`I_4 = 1/3`$ at $`D = 4, \alpha = 1/2`$); at $`p, q > 0`$ the upper root $`\lambda_+`$ vanishes ($`\lambda_- \approx -0.9999953`$ at $`p = 1`$); full-line Green form doubles half-line coefficients (half-line discriminant $`-5/256`$, not $`-1/512`$); regularized remainder is strictly concave, not convex; $`R_z(1/r)\omega`$ diverges $`\ge \pi^2\ln(R/a)`$ at $`\alpha = 0`$; global single-puncture degree-1 class with constant limit at $`\infty`$ is empty; literal $`-1`$ leaves vacuum density $`-\alpha/(1+2\alpha) < 0`$; raw FP64 stencil loses accuracy near $`D = 10^{-6}`$ ($`2.03\times 10^{-4}`$). | `archive_167/REJECTED.md` |
| 167 | Closed-form lattice moments, joint $`\alpha, D \to 0`$ Lax limit, & multi-defect puncture | `OPEN` | Digits inside certified rational enclosures for $`u = E_0[D^{-1/2}]`$ and $`v = \mathrm{Cov}_0(D, \sqrt{D})`$ beyond polynomial bounds are V100 estimates, not analytically certified (no closed elementary form proved); joint limit $`\alpha \to 0, D \to 0`$ for Lax expansion not evaluated; multi-defect or alternate-asymptotic puncture classes not studied. | `archive_167/OPEN.md` |
| 168 | Literal $`h = 1/2`$ limit, subsonic $`C = 0`$ crossing, null-wave $`r_3`$ law, & CFL-1 RK4 | `EXCLUDED` | Literal square-root regularization shifts $`b_*`$ from $`3A/4`$ to $`3A/5`$ (zeroth-order discrepancy); $`C > 0`$ strictly for all $`0 < u < 1`$ regardless of $`g_0`$; port speed $`C/A \approx 0.438506 < 1`$ at $`u = 0.75`$ and $`g(0) > 10^{-5}`$ for $`g_0 = 2, w = 2`$; null launch $`q = -p`$ transports $`\xi\sin(x-t)`$ identically ($`r_3 \equiv 0`$, no power law defined); $`\Delta t = \Delta x`$ RK4 blows up (saved in `rejected_evolution.json`); $`K = H_{ee}`$ is invertible (gauge kernel sits in $`\ker J`$); raw FP64 Hessian misses $`10^{-11}`$ near $`b = 10^{-4}`$ ($`0.9102`$); $`128^2`$ fails $`10^{-10}`$ at $`\mu = 0.1`$; $`60^\circ`$ cell cannot simultaneously have unit edge and unit area. | `archive_168/REJECTED.md` |
| 168 | Joint $`x \to 1, \gamma \to 0`$ uniformity, singular $`C = 0`$ continuation, & general $`r_3`$ law | `OPEN` | Uniformity of $`\gamma`$-expansions as $`x \to 1, \gamma \to 0`$ jointly is not established; singular $`C = 0`$ continuation was not run in the subsonic set (regular 8000-layer complex IVP discrepancy $`2.45\times 10^{-5}`$); single off-null amplitude $`\xi = 0.2`$ on $`t \in [0, 4\pi]`$ does not establish a general harmonic-growth or shock-time law; joint $`\mu \downarrow 0, N \to \infty`$ BZ limit not optimized. | `archive_168/OPEN.md` |
| 169 | Degree $`+2`$, free traveling profile, uncompensated spectral drift, & universal $`b_c = 1/16`$ | `EXCLUDED` | Oriented torus degree is $`-2`$ (not $`+2`$), and all six finite strips have avoided crossings with zero exact crossings; $`c_- > 0`$ at profile center does not prevent rear-edge escape ($`c_- - v < 0`$ everywhere) and free localized inhomogeneous traveling profiles are ruled out by $`h(fu)' = 0`$; uncompensated spectral FP64 exceeds $`10^{-11}`$ drift ($`1.2542\times 10^{-8}`$, whereas double-word compensated scheme passes at $`8.72\times 10^{-14}`$); large positive lab fraction on a sign-indefinite density is not a localization probability; $`T_{12} < 2^{-52}`$ does not imply FP64 underflow to zero; tensor maxima $`b_*`$ depend on $`(N, r)`$ (refuting single $`b_c = 1/16`$) and strictly stay below full injection $`-h\langle Z_0\rangle`$. | `archive_169/REJECTED.md` |
| 169 | Free coupled decay, certified $`\beta`$-threshold intervals, strip-width scaling, & $`N \to \infty`$ tensor limit | `OPEN` | Free coupled two-component decay of localized traveling initial data was not simulated (long-time positive work does not follow from prescribed transverse evolution); $`2^{-52}`$ scan crossings ($`\beta \approx 0.79421394, 0.65296987`$) and absolute machine-underflow thresholds are not analytically interval-certified over continuous $`\beta`$; strip-width gap scaling law beyond the six certified pairs and $`N \to \infty`$ extrapolation of $`b_*(N, r)`$ remain open. | `archive_169/OPEN.md` |

---
