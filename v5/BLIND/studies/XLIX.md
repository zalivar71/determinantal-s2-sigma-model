# Study XLIX

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. Local notation, section and equation numbers belong to this study. Verify the action and the exterior in each argument. The common starting point is [A–C](../base/CORE.md). References to original tables and computations describe the source edition. A missing line is marked below.

## 1. Action, Field Kinematics, and Verification Architecture

All dynamical, static, and variational statements belonging directly to the $`S^2`$ sigma model in this monograph refer strictly to the unmodified, potential-free determinantal Lagrangian density on four-dimensional Minkowski spacetime $`\mathbb{R}^{1,3}`$ (signature $`-+++`$, $`c = 1`$),

```math
\mathcal{L}_\alpha(N, \partial N) = -\bigl[F_\alpha(D) - F_\alpha(b)\bigr], \qquad F_\alpha(D) = \frac{\sqrt{D} + \alpha D}{1 + 2\alpha}, \qquad N(t, x) \in S^2 \subset \mathbb{R}^3,
```

with parameter $`\alpha \ge 0`$ (canonical working parameter $`\alpha = 0.003095`$ alongside pure-root control $`\alpha = 0`$) and vacuum normalization $`b \in (0, 1]`$ (quiet uniform vacuum $`b = 1`$, where $`F_\alpha(1) = (1 + \alpha)/(1 + 2\alpha)`$ and $`F_\alpha'(1) = \frac{1}{2}`$). In terms of $`U = N_t`$ and spatial derivatives $`B_i = \partial_i N`$ ($`i = 1, 2, 3`$), the exact four-dimensional determinantal invariant is

```math
D = -\det(\eta_{\mu\nu} + \partial_\mu N \cdot \partial_\nu N) = \det_{T_N S^2}\!\left(I_2 + \sum_{i=1}^3 B_i B_i^{\mathsf{T}} - U U^{\mathsf{T}}\right) = 1 + \lvert \nabla N \rvert^2 - \lvert N_t \rvert^2 + \frac{1}{2}\sum_{i,j=1}^3 \lvert \partial_i N \times \partial_j N \rvert^2 - \sum_{i=1}^3 \lvert N_t \times \partial_i N \rvert^2.
```

Each of the four sealed packages (**174–177**) also investigates explicitly formulated auxiliary mathematical problems—prescribed homogeneous scale-factor ODEs, 4D lattice statistical measures on $`S^2`$ and $`SU(3)/T^2`$, conditional flat-space transverse-traceless nonlocal heat-trace symbols, higher-rank target geometries ($`\mathbb{CP}^2`$, $`SU(3)/T^2`$), and coupled metric-flux radial variation $`R(g)/2 + \mathcal{L}_\alpha`$—whose exact specifications are preserved verbatim in `PAPER_XLIX_PRIMARY_INPUTS.zip`. Following the strict provenance rule of the source packages, no derivation of one independent auxiliary problem from another is assumed unless established by a proof.

Throughout this monograph:
- **Tier I (Continuum Theorems):** Analytical theorems proved from the unmodified action and the explicitly stated mathematical inputs, with complete hypotheses matching the sealed `RESULT.md`, `OPEN.md`, and `REJECTED.md` boundaries.
- **Tier II (Verified Certificates, Tables 1–8):** Every numeric token in every row and column of Tables 1–8 is sign-sensitively bound by `verify_paper_xlix.py` directly against `PAPER_XLIX_PRIMARY_INPUTS.zip`, with strict outward-only rounding (`floor` on lower bounds, `ceil` on upper bounds) for certified bounds.
- **Tier III (Exclusions & `OPEN` Ledger, Section 6 & Table 9):** Every rejected claim, failed numerical root, and unclosed continuum problem across Packages 174–177 is documented explicitly with verified `packet_174..177/` archive provenance.

---

<a id="p174"></a>
## 2. Homogeneous Branches, Pole Crossing, Paley–Wiener Bounds, and Rank-One Static Symbol (Package 174)

### Tier I — Exact Continuum Results

**Theorem 2.1 (Homogeneous Canonical Current, Variable $`\mu`$ Turning-Point Isolation, and Linear Pressure-Regression Artifact).**
*Let $`A = a(t) > 0`$, $`v = \dot{\Phi} = \sqrt{1 - b}`$ ($`0 < b < 1`$), $`d = 1 + 2\alpha`$, $`n = \nu / A^3`$, and consider the prescribed homogeneous comoving-cell Lagrangian $`L_{\mathrm{cell}} = A^3(c_{\mathrm{ref}} - F_\alpha(b)) - \nu M(b)`$ together with the auxiliary ODE $`\dot{A}^2 = Y(A) - k`$, $`Y(A) = \mu(b) A^2 \rho`$.*
1. *(Exact canonical variation and balance identity.) Direct variation with respect to $`v`$, Legendre transformation, and volume differentiation at fixed $`v`$ uniquely yield*

```math
J = A^3 j + 2\nu v M'(b), \qquad j = 2 F_\alpha'(b) v, \qquad \rho = \rho_{\mathrm{bg}} + n C, \qquad C = M + 2(1 - b) M'(b), \qquad p = p_{\mathrm{bg}},
```

   *satisfying $`d(A^3\rho) = v\,dJ - p\,d(A^3)`$ identically. Consequently, the previously printed current factor $`1/(2v)`$ and purely additive density $`nM`$ are jointly incompatible with direct variation of $`L_{\mathrm{cell}}`$.*
2. *(Exact algebraic $`\mu`$ identity and constant $`\mu`$ inner-branch monotonicity.) On the unsubtracted branch $`\rho_{\mathrm{bg}} = (b^{-1/2} + \alpha(2 - b))/d`$, choosing $`\mu = (2 F_\alpha'(b))^{-1} = d\sqrt{b}/(1 + 2\alpha\sqrt{b})`$ gives the exact identity*

```math
\mu \rho_{\mathrm{bg}} = 1 - \frac{\alpha b^{3/2}}{1 + 2\alpha\sqrt{b}} \le 1,
```

   *with equality iff $`\alpha = 0`$. At constant $`\mu = 1`$, $`Y'(A) = -A(\rho + 3p)`$; for any fixed smooth map $`M(b) = U\sqrt{b} + V b`$ ($`U > 0, V \ge 0`$), $`Y`$ has a unique minimum on the unsubtracted branch and satisfies $`Y(A) \to +\infty`$ as $`A \downarrow 0`$, so no lower bounce exists on the inner collapsing branch (including $`k = 0`$ and the subtracted branch). At $`\nu = 0, \alpha = 0`$, the exact separatrix threshold is $`k_{\mathrm{crit}} = \sqrt{3}(J^2/2)^{1/3}`$.*
3. *(Rational Sturm turning-point isolation and strict $`w_{\mathrm{app}} > -1`$ inequality.) Eliminating time via $`X = A^3 = (J - 2\nu v M')/j(b) > 0`$ and setting $`\sqrt{b} = 2u/(1 + u^2)`$ ($`0 < u < 1`$) converts $`\mu^3(X\rho_{\mathrm{bg}} + \nu C)^3 = k^3 X`$ into a univariate rational equation whose admissible real roots are completely isolated by Sturm sequences. On the unsubtracted branch ($`c_{\mathrm{ref}} = 0`$, $`\nu \ge 0`$, where $`\rho_{\mathrm{bg}} > 0`$) along fixed-map past histories ($`b \le b_0`$), $`C(b) \ge C(b_0)`$ guarantees the positive-denominator condition $`\rho - \nu C(b_0)/A^3 > 0`$, and $`\rho_{\mathrm{bg}} + p_{\mathrm{bg}} = 2(1 - b)F_\alpha'(b) > 0`$ then forces the subtracted-carrier ratio $`w_{\mathrm{app}} = p / [\rho - \nu C(b_0)/A^3]`$ to satisfy $`w_{\mathrm{app}} > -1`$ strictly everywhere, even when linear $`(w_0, w_a)`$ regression in $`1 - A`$ returns an intercept $`w_0 < -1`$.*

**Theorem 2.2 (Spiral Linear Mode Action, Pole-Regular 1+1 Legendre Inversion, and Exact Parity Ladder).**
*Consider the external scale-factor metric $`ds^2 = -dt^2 + A(t)^2 d\mathbf{x}^2`$ ($`H = \dot{A}/A`$) and an equatorial spiral $`\phi = k_0 x + \psi`$, $`N_3 = \sin\theta`$ with $`D_0 = 1 + k_0^2/A^2`$, $`f = F_\alpha'(D_0)`$:*
1. *(Exact quadratic mode action.) For wavevectors parallel to the spiral axis, the two target polarizations decouple into $`\frac{1}{2}(m\lvert\dot{u}\rvert^2 - K\lvert u\rvert^2)`$ with*

```math
m_\psi = 2A^3 f, \quad K_\psi = 2A\bigl[f + 2(D_0 - 1)F_\alpha''(D_0)\bigr]q^2; \qquad m_\theta = 2A^3 f D_0, \quad K_\theta = 2A f(q^2 - k_0^2).
```

   *Hence $`K_\psi > 0`$ for every $`q > 0`$, whereas long latitudinal modes ($`q < k_0`$) carry negative instantaneous stiffness independently of initial-state normalization.*
2. *(Pole-regular 1+1 Legendre inversion and metric work balance.) Setting $`q = N_x/A`$, $`p = \Pi/A^3`$, $`G = 1 + \lvert q\rvert^2`$, and $`M = G I - q \otimes q`$, we have $`M^{-1}p = (p + q(q\cdot p))/G`$, and the canonical inversion*

```math
\sinh h + 2\alpha\sqrt{G}\tanh h = (1 + 2\alpha)\sqrt{p \cdot M^{-1}p}, \qquad D = \frac{G}{\cosh^2 h}, \qquad u = \frac{M^{-1}p}{2 F_\alpha'(D)}
```

   *is globally unique and regular across both poles of $`S^2`$, with spatial current $`J = 2F_\alpha'[(1 - \lvert u\rvert^2)q + (u\cdot q)u]`$ and exact metric work balance $`d\mathcal{H}/dt = H A^3 \int [3(F_\alpha(D) - F_\alpha(1)) - q\cdot J]\,dx`$. Under initial data $`\phi = 4x, \theta = 0.08\cos x, \Pi = 0`$, the exact shift $`x \mapsto x + \pi`$ flips $`N_3`$ while fixing $`N_{1,2}`$, restricting $`N_3`$ strictly to odd Fourier modes and $`N_{1,2}`$ to even modes.*

**Theorem 2.3 (Hopf Maps $`H = 1, 2, 3`$, Paley–Wiener Exponential Form-Factor Upper Bound, Rank-One Static Principal Symbol, and Pure-Root Dilation No-Go).**
1. *(Explicit smooth Hopf representatives and Paley–Wiener exclusion of $`CQ^{-4}`$.) For the spinor-ratio family $`A = (2rt e^{i\phi}/(1+X))^m`$, $`B = (X - 1 + 2izt)/(1+X)`$ ($`m \in \{1, 2, 3\}`$, $`p > 0`$), $`I_2 - 2\sqrt{I_4} = (s_1 - s_2)^2 \ge 0`$ everywhere, axisymmetry forces all $`\ell = 3, \lvert m_\phi\rvert = 3`$ energy coefficients to vanish identically, and the Hardy–Littlewood–Sobolev bound yields $`E_1^* \ge 2\sqrt{\alpha/(1+2\alpha)}(16\pi^2/S_3)^{3/4}`$ ($`S_3 = \sqrt{\pi}[\Gamma(3)/\Gamma(3/2)]^{1/3}/4`$). Analytic continuation of Cartesian components into a uniform complex strip of width $`\delta > 0`$ dominates the energy density by $`C(1 + \lvert x\rvert)^{-2mp - 2}`$, yielding the Paley–Wiener upper bound*

```math
\lvert F(Q)\rvert \le C_\delta e^{-\delta \lvert Q\rvert}
```

   *after spherical averaging, strictly excluding any nonzero power-law asymptote $`C Q^{-4}`$ for these smooth maps.*
2. *(Exact rank-one splitting of the static principal symbol.) For any static spatial jet $`J = \nabla N`$ with $`T = I + JJ^{\mathsf{T}}`$, $`S = T^{-1}`$, $`A = I + J^{\mathsf{T}}J`$, $`d = \det T = \det A`$, $`f = F_\alpha'(d) > 0`$, and $`\gamma = -2d F_\alpha''(d)/F_\alpha'(d) = (1 + 2\alpha\sqrt{d})^{-1}`$, the kinetic form $`M = 2fd S`$ is strictly positive definite and the normalized spatial principal symbol satisfies the exact identity*

```math
M^{-1/2} K(k) M^{-1/2} = a_k I + (1 - \gamma) u u^{\mathsf{T}}, \qquad a_k = k^{\mathsf{T}} A^{-1} k > 0, \qquad u = T^{-1/2} J k, \qquad \lvert u\rvert^2 = \lvert k\rvert^2 - a_k.
```

   *The two squared characteristic speeds are $`a_k`$ and $`\gamma a_k + (1 - \gamma)\lvert k\rvert^2`$, defining the second inverse metric $`g_2^{-1} = \gamma A^{-1} + (1 - \gamma)I`$. Global cone coincidence across all $`k \neq 0`$ holds iff $`\alpha = 0`$ or $`J = 0`$; on any individual $`k \in \ker J`$, both polarizations propagate at unit speed for every $`\alpha \ge 0`$.*
3. *(Pure-root static dilation obstruction.) At $`\alpha = 0`$, the logarithmic scale derivative of the static energy of any nontrivial localized smooth map satisfies*

```math
\left.\frac{d W_0(\lambda)}{d\log\lambda}\right|_{\lambda=1} = \int_{\mathbb{R}^3} \frac{3 + 2 I_2 + I_4 - 3\sqrt{1 + I_2 + I_4}}{\sqrt{1 + I_2 + I_4}}\,d^3x > 0, \qquad \lim_{\lambda\downarrow 0} \frac{W_0(\lambda)}{\lambda} = \int_{\mathbb{R}^3} \sqrt{I_4}\,d^3x,
```

   *because $`(3 + 2I_2 + I_4)^2 - 9(1 + I_2 + I_4) = 3I_2 - 3I_4 + (2I_2 + I_4)^2 > 0`$ via $`I_2^2 \ge 4I_4`$. Thus no nontrivial finite-size stationary localized solution exists at $`\alpha = 0`$ in this class; the compression limit $`\lim_{\lambda\downarrow 0} W_0(\lambda)/\lambda`$ is strictly positive whenever $`\int_{\mathbb{R}^3}\sqrt{I_4}\,d^3x > 0`$ (in particular for every nonzero Hopf degree $`H \neq 0`$, whereas nontrivial rank $`\le 1`$ maps satisfy $`I_4 \equiv 0`$ and $`W_0(\lambda)/\lambda \to 0`$, with zero infimum in all cases).*

### Tier II — Primary-Verified Data Tables (Package 174)

#### Table 1. Package 174: Homogeneous ODE Turning Points, Pressure Regression, Spiral Plateaus, and 1+1 Pole Crossing

| Benchmark / Case | Parameters | Primary Metric A | Primary Metric B | Control / Residual |
|---|---|---|---|---|
| Variational ODE Branch I (`sub=False`) | $`\alpha = 0`$, $`\nu = 0`$, $`k = 0.5`$ | $`k_{\mathrm{crit}} = 3.10301048`$, $`A_{\mathrm{crit}} = 1.33847822`$ | $`A_{\min} = 0.707106781`$ | $`b_{\min} = 0.0107526882`$ |
| Variational ODE Branch I (`sub=False`) | $`\alpha = 0.003095`$, $`\nu = 0`$, $`k = 0.5`$ | $`k_{\mathrm{crit}} = 3.08935798`$, $`A_{\mathrm{crit}} = 1.33806393`$ | $`A_{\min} = 0.707107997`$ | $`b_{\min} = 0.0107292451`$ |
| Variational ODE Branch II (`sub=True`) | $`\alpha = 0.003095`$, $`\nu = 0`$, $`k = 0.25`$ | $`A_{\min} = 0.510087118`$ ($`b = 0.00152474117`$) | $`A_{\max} = 2.13962425`$ ($`b = 0.893747554`$) | closed periodic bracket |
| Variational ODE with carrier fraction | $`\alpha = 0.003095`$, frac `0.30`, `sub=False/True` | `sub=False`: $`k_{\mathrm{crit}} = 4.10833690`$, `0` turns | `sub=True`: $`A_{\max} = 3.37981772`$ ($`b = 0.985134335`$) | nodal $`n=40`$: $`\kappa = 0.753983507`$, $`M(1) = 20.3774433`$ |
| Linear $`(w_0, w_a)`$ scan (`n = 501`) | $`\alpha = 0.003095`$, frac `0.30`, $`b_0 = 0.75, 0.92, 0.96`$ | $`w_0^{\mathrm{app}} = -0.681335`$, `-1.062053`, `-1.155851` | $`w_a^{\mathrm{app}} = 1.011695`$, `1.320102`, `1.202936` | $`\min w_{\mathrm{app}} = -0.749499`$, `-0.919782`, `-0.959884` |
| Spiral plateau width ($`\log_{10} q`$) | $`\alpha = 0.003095`$, `exp` $`k_0=0`$ (`161`) vs $`k_0=1`$ (`1281`) | $`k_0=0`$: `2.375312` dec ($`\psi, \theta`$) | $`k_0=1`$ `exp`: `0.009375` ($`\psi`$), `0.009716` ($`\theta`$) | max Wronskian err `3.67972e-12`, `3.48099e-12` |
| Spiral plateau width (`power`, `branch`) | $`\alpha = 0.003095`$, $`k_0=1`$, `1281` freqs | `power`: `0.008723` ($`\psi`$), `0.009037` ($`\theta`$) | `branch`: `0.008933` ($`\psi`$), `0.009290` ($`\theta`$) | max Wronskian err `6.16951e-12`, `1.28719e-12` |
| Nonlinear 1+1 pole crossing (`N = 256`) | $`H = 0`$ (`dt=0.00025`) vs $`H = 0.25`$ (`dt=0.00025`) | $`\alpha = 0`$: `t = 4.14275` ($`H=0`$), `5.68575` ($`H=0.25`$) | $`\alpha = 0.003095`$: `t = 4.13775` ($`H=0`$), `5.67150` ($`H=0.25`$) | $`H=0`$ min $`D`$: `0.0589057`, `0.0558678` |

#### Table 2. Package 174: Hopf $`H = 1, 2, 3`$ Profiles, Nodal Hessian Spectra, and Late-Time Scalar Optical Scattering

| Benchmark / Case | Parameters | Primary Metric A | Primary Metric B | Control / Independent Check |
|---|---|---|---|---|
| Optimized Hopf map $`m = 1`$ | $`\alpha = 0.003095`$, $`n = 80`$ | $`E_1 = 20.8258372`$, $`R_H = 0.111133145`$ | $`H(96, 12\lambda) = 0.999998667`$ | $`R_{\mathrm{rms}}^2 = 0.0209823692`$, 1st zero $`x_1 = 4.49282017`$ |
| Optimized Hopf map $`m = 2`$ | $`\alpha = 0.003095`$, $`n = 80`$ | $`E_2 = 35.8368990`$, $`E_2/E_1 = 1.72079031`$ | $`H(96, 12\lambda) = 1.99998591`$ | $`R_{\mathrm{rms}}^2 = 0.0310421248`$, 1st zero $`x_1 = 3.96566594`$ |
| Optimized Hopf map $`m = 3`$ | $`\alpha = 0.003095`$, $`n = 80`$ | $`E_3 = 52.9641514`$, $`E_3/E_1 = 2.54319434`$ | $`H(96, 12\lambda) = 3.00001788`$ | $`R_{\mathrm{rms}}^2 = 0.0502452353`$, 1st zero $`x_1 = 3.53845625`$ |
| Stationary nodal Hessian ($`n = 20`$) | $`\alpha = 0.003095`$ vs frozen $`\alpha = 0`$ | $`E = 20.4766689`$, res `5.64650e-15` | $`\lambda_{\min}(l=1) = -0.153637631`$ (work), `-698.803668` ($`\alpha=0`$) | Goldstone `8.37359e-13` (work), `4.43813` ($`\alpha=0`$) |
| Stationary nodal Hessian ($`n = 32`$) | $`\alpha = 0.003095`$ vs frozen $`\alpha = 0`$ | $`E = 20.3972289`$, res `8.55399e-15` | $`\lambda_{\min}(l=1) = 0.0177824956`$ (work), `-1156.55746` ($`\alpha=0`$) | Goldstone `3.84092e-13` (work), `4.25596` ($`\alpha=0`$) |
| Stationary nodal Hessian ($`n = 40`$) | $`\alpha = 0.003095`$ vs frozen $`\alpha = 0`$ | $`E = 20.3774433`$, res `1.94865e-14` | $`\lambda_{\min}(l=1) = 0.0113835912`$ (work), `-1435.29432` ($`\alpha=0`$) | Goldstone `3.59938e-12` (work), `4.18995` ($`\alpha=0`$) |
| Scalar optical scattering ($`k R_H = 4`$) | $`\alpha = 0.003095`$, $`N = 960`$, $`L = 80 R_H`$, $`T = 40 R_H`$ | scattered $`>30^\circ`$: `0.376031055` | scattered $`>90^\circ`$: `0.00324416926` | core `1.11788e-05`, errH `-9.24523e-11` |
| Scalar optical scattering ($`k R_H = 7`$) | $`\alpha = 0.003095`$, $`N = 960`$, $`L = 80 R_H`$, $`T = 40 R_H`$ | scattered $`>30^\circ`$: `0.382958348` | scattered $`>90^\circ`$: `0.00170267053` | core `2.16960e-06`, errH `-2.91963e-11` |
| Scalar optical scattering ($`k R_H = 10`$) | $`\alpha = 0.003095`$, $`N = 960`$, $`L = 80 R_H`$, $`T = 40 R_H`$ | scattered $`>30^\circ`$: `0.399934001` | scattered $`>90^\circ`$: `0.00143451868` | core `7.29215e-07`, errH `3.67066e-11` |

---

<a id="p175"></a>
## 3. Critical-Ring Form-Factor Asymptotics, 2+1 Area–Degree Floor, Corotating Routh Hessian, and CP¹ ↪ CP² Inertia Scaling (Package 175)

### Tier I — Exact Continuum Results

**Theorem 3.1 (Boost Invariance, Exact Global Critical Ring Witness, $`\sqrt{\delta}`$ Edge Coefficient, $`Q^{-2} e^{-Q\sqrt{\delta/A}}`$ Singularity Law, and Exact 1+1 Pure-Root Minimum $`49/625`$ ).**
1. *(4D Lorentz boost invariance and Descartes global critical ring.) Under a Lorentz boost $`\Lambda`$ acting on both the map and its time derivative, $`\eta + dN^{\mathsf{T}} dN = \Lambda^{\mathsf{T}}(\eta + dN_*^{\mathsf{T}} dN_*)\Lambda`$, so $`D = B`$ identically for every finite boost velocity $`\lvert v\rvert < 1`$. For the unit standard Hopf map ($`\lambda = \eta = p = m = 1`$), $`B/C = (1 + 16/(1+u)^2)/[4w(1-w)]`$ ($`u = r^2`$, $`w = 4\rho^2/(1+u)^2`$) attains its unique global minimum on the equatorial ring $`z = 0`$, where $`q'(u)`$ has the sign of $`u^4 - 4u^3 - 26u^2 - 68u + 17`$ (two Descartes sign changes exhausting all positive roots), establishing a unique simple nondegenerate global critical ring.*
2. *(Finite critical-ring limits and exact spherical form-factor leading singularity.) Around a nondegenerate critical ring $`D = \delta + A x^2 + B_z y^2 + O((\lvert x\rvert + \lvert y\rvert)^3)`$ ($`x = \lvert\mathbf{x}\rvert - R_*`$, $`y = z`$, $`C_0 = B(R_*, 0)/(1 + 2\alpha)`$), the work $`E(\omega)`$ and canonical momentum $`J(\omega)`$ converge as $`\delta \downarrow 0`$ with distinct leading corrections $`E_c - E \sim c_E \sqrt{\delta}`$ and $`J_c - J \sim (c_E / \omega_c) \sqrt{\delta}`$, where $`c_E = 4\pi^2 R_* C_0/\sqrt{A B_z}`$ (consistent with $`dE/d\omega = \omega\,dJ/d\omega`$, yielding finite $`J(\omega_c)`$ with divergent differential susceptibility). Uniformly in the joint regime $`Q\sqrt{\delta} = O(1)`$, the spherical form factor satisfies*

```math
F_e^{\mathrm{sing}}(Q) = \frac{4\pi^2 C_0}{E\sqrt{B_z}}\,\frac{\sin(Q R_*)}{Q^2}\,e^{-Q\sqrt{\delta/A}} + o(Q^{-2}).
```

3. *(Exact 1+1 equatorial conformal pure-root collision minimum.) For the equatorial 1+1 pure-root graph action ($`\alpha = 0`$), conformal parameterization yields $`\sqrt{D} = (1 + g_1 g_2)/(1 - g_1 g_2)`$ whenever $`\lvert g_i\rvert < 1`$. For two opposite-sign kinks of peak slope $`g_1 = -g_2 = 3/4`$, the exact continuum collision minimum is $`D_{\min} = (7/25)^2 = 49/625 = 0.0784`$.*

**Theorem 3.2 (Unique 2+1 Canonical Inversion and Exact Continuum Area–Degree Lower Bound).**
*In 2+1 dimensions with tangent vectors $`X = N_x, Y = N_y, u = N_t`$, $`B = 1 + \lvert X\rvert^2 + \lvert Y\rvert^2 + \lvert X \times Y\rvert^2`$, and $`K = (1 + \lvert X\rvert^2 + \lvert Y\rvert^2)I - X\otimes X - Y\otimes Y`$ on $`T_N S^2`$:*
1. *(Pole-regular Legendre inversion.) Setting $`w = K^{-1}\Pi = (\Pi + X(X\cdot\Pi) + Y(Y\cdot\Pi))/B`$ and $`D = B/\cosh^2\xi`$, the equation $`\sinh\xi + 2\alpha\sqrt{B}\tanh\xi = (1 + 2\alpha)\sqrt{\Pi\cdot w}`$ has a unique solution $`\xi \ge 0`$ for every finite tangent momentum $`\Pi`$, giving $`u = w/[2F_\alpha'(D)]`$ regularly across the poles.*
2. *(Exact continuum area–degree floor.) Let $`j = \lvert N_x \times N_y\rvert`$. Since $`\sqrt{B} - 1 \ge j`$, $`I_2 \ge 2j`$, and kinetic energy is nonnegative, every smooth slice of total topological degree $`\lvert Q\rvert = 1`$ and total work $`W`$ obeys the pointwise bound $`e \ge j + \frac{\alpha}{1 + 2\alpha} j^2`$. Whenever $`\alpha > 0`$ (which strictly forces $`W > 4\pi`$ in the unit-degree sector), every measurable subset $`A`$ carrying signed degree $`q_A = \frac{1}{4\pi}\int_A N\cdot(N_x \times N_y)`$ obeys*

```math
e \ge j + \frac{\alpha}{1 + 2\alpha} j^2, \qquad \lvert A\rvert \ge \frac{\alpha (4\pi \lvert q_A\rvert)^2}{(1 + 2\alpha)(W - 4\pi)} \qquad (\alpha > 0,\; W > 4\pi).
```

   *Thus for $`\alpha > 0`$ and finite $`W > 4\pi`$, no nonzero fraction of topological degree can concentrate onto zero area (at $`\alpha = 0`$, the quadratic term vanishes identically and conformal profiles admit arbitrary scale with $`W = 4\pi`$).*

**Theorem 3.3 (Corotating Routh Second Variation, Uniform-Background Dual Dispersion, Totally Geodesic $`\mathbb{CP}^1 \hookrightarrow \mathbb{CP}^2`$, Cylinder Infimum $`4\pi R`$, and $`\alpha^{-2}`$ Inertia Scaling).**
1. *(Routh second variation for internal vs spatial orbits.) Under $`\tilde{N} = R_3(\epsilon h_m)N`$, $`C = \lvert Z\rvert^2 + \sum_i \lvert Z \times J_i\rvert^2`$ ($`Z = e_3 \times N`$) is invariant at finite $`\epsilon`$, $`B_\epsilon = B + 2\epsilon L + \epsilon^2 K`$, and*

```math
\mathcal{R}''(0) = \int_{\mathbb{R}^3} \bigl[\,2F_\alpha'(D)(K - \omega^2 C d^2) + 4F_\alpha''(D)(L - \omega^2 C d)^2\,\bigr]\,d^3x,
```

   *with $`d = 0`$ on the internal-rotation orbit and $`d = h_\phi`$ on the spatial-rotation orbit of a weight-1 map. Thus equality of base time jets does not imply equality of second variations.*
2. *(Uniform rotating background dual dispersion.) Around $`N = (\sqrt{1 - z^2}\cos(at + \psi), \sqrt{1 - z^2}\sin(at + \psi), z)`$ ($`b = 1 - a^2`$, $`f = F_\alpha'(b)`$), the exact quadratic Lagrangian $`\mathcal{L}^{(2)} = f[z_t^2 - b\lvert\nabla z\rvert^2 - a^2 z^2] + (f - 2a^2 F_\alpha''(b))\psi_t^2 - f\lvert\nabla\psi\rvert^2`$ yields*

```math
\omega_z^2 = b\lvert k\rvert^2 + (1 - b), \qquad \omega_\psi^2 = b\,\frac{1 + 2\alpha\sqrt{b}}{1 + 2\alpha b^{3/2}}\,\lvert k\rvert^2,
```

   *so the latitudinal mode has gap $`\sqrt{1 - b}`$ while the phase mode stays gapless down to $`\omega = 0`$ and strictly faster than $`\sqrt{b}`$ for $`\alpha > 0, 0 < b < 1`$.*
3. *(Projective identities, totally geodesic $`\mathbb{CP}^1 \hookrightarrow \mathbb{CP}^2`$, cylinder infimum $`4\pi R`$, and $`\alpha^{-2}`$ inertia scaling.) In homogeneous coordinates $`P = zz^\dagger`$, $`q_\mu = (1 - P)\partial_\mu z`$, $`h_{\mu\nu} = 4\mathrm{Re}(q_\mu^\dagger q_\nu)`$, and $`\mathcal{F}_{\mu\nu} = 2\mathrm{Im}(q_\mu^\dagger q_\nu)`$; on $`\mathbb{CP}^1`$ and on tangent jets of the embedding $`\mathbb{CP}^1 \hookrightarrow \mathbb{CP}^2`$ (where the real horizontal jet rank is at most $`2`$), $`\mathcal{F}_{\mu\nu} = \frac{1}{2}N\cdot(\partial_\mu N \times \partial_\nu N)`$ and the full determinant reduces identically to $`D = 1 + 4 q_\mu^\dagger q^\mu + 2\mathcal{F}_{\mu\nu}\mathcal{F}^{\mu\nu}`$ (higher minors enter for general rank $`3, 4`$ jets in $`\mathbb{CP}^2`$). The isometric involution $`z_3 \mapsto -z_3`$ makes $`\mathbb{CP}^1 \hookrightarrow \mathbb{CP}^2`$ totally geodesic and preserves first-variation criticality, whereas $`[\cos t\,z_1, \cos t\,z_2, \sin t]`$ continuously unwinds any Hopf map in $`\mathbb{CP}^2`$. Fixing $`N`$ at two points gives zero infimum via rank-1 meridional caps; imposing unit transverse degree on every cylinder cross-section yields exact conformal-slice cost $`V(R)/R = 4\pi + \frac{\alpha}{1+2\alpha}\frac{16\pi}{3\lambda^2}`$, whose infimum $`4\pi R`$ is unattained at finite width for $`\alpha > 0`$, while point-defect ends of nonzero spherical degree have divergent energy for $`\alpha > 0`$. On equivariant profiles, $`U_{33} = m^2 V_{33} = m W_{33}`$ identically, transverse internal inertias $`V_{11}, V_{22}`$ diverge as $`\frac{4\pi}{3}R^3`$, and on any uniformly nondegenerate shape family minimizing scale ($`\lambda \asymp \sqrt{\alpha}`$, $`M_{\mathrm{cl}} \asymp \sqrt{\alpha}`$, $`U_{11} \asymp \lambda^3`$), $`1/(M_{\mathrm{cl}} U_{11}) \asymp \alpha^{-2}`$ as $`\alpha \downarrow 0`$.*

### Tier II — Primary-Verified Data Tables (Package 175)

#### Table 3. Package 175: Critical-Ring Form-Factor Convergence, 1+1 Collision Minimum, and 2+1 V100 FP64 Scattering & Recoil

| Benchmark / Case | Parameters | Primary Metric A | Primary Metric B | Control / Decomposition |
|---|---|---|---|---|
| Full form-factor RMS ($`\delta = 0`$) | $`\alpha = 0.003095`$, order `64`, $`r_{\max}/R = 56`$ | $`E = 23.749957`$, $`J = 1.1101359`$ | RMS: `1.353411` (`[20,50]`), `0.017810` (`[100,200]`) | `0.005115` (`[400,600]`), tail `1.01554e-05` |
| Full form-factor RMS ($`\delta = 10^{-5}`$) | $`\alpha = 0.003095`$, order `64`, $`r_{\max}/R = 56`$ | $`E = 23.748357`$, $`J = 1.1097449`$ | RMS: `1.359401` (`[20,50]`), `0.018335` (`[100,200]`) | `0.005701` (`[400,600]`), tail `1.14807e-05` |
| 1+1 equatorial collision (`n = 1024`) | $`\Delta t = 0.0003125`$, $`t_{\min} = 2.375`$, $`A_0 = 0.75`$ | $`\alpha = 0`$: $`D_{\min} = 0.07840158`$ (exact `0.0784`) | $`\alpha = 0.003095`$: `0.07766894`; $`\alpha = 0.03`$: `0.07161711` | max $`\lvert\Delta E/E\rvert \le 6.69029\times 10^{-15}`$ |
| 2+1 weak scattering ($`k R_0 = 4, A = 0.01`$) | $`576^2`$, $`t/R_0 = 11.5`$, $`\alpha = 0`$ vs `0.003095` | $`\alpha = 0`$: $`>30^\circ`$ `0.513194`, $`>90^\circ`$ `0.033012` | $`\alpha = 0.003095`$: $`>30^\circ`$ `0.525736`, $`>90^\circ`$ `0.029744` | core `0.0002041`, `0.0001799` (both pass) |
| 2+1 short-wave V100 ($`k R_0 = 12, A = 0.01`$) | $`1008^2 \to 1152^2`$, $`t/R_0 = 11.5`$, `root` vs `work` | `root` `1152`: $`>30^\circ`$ `0.308071`, $`>90^\circ`$ `9.33461e-05` | `work` `1152`: $`>30^\circ`$ `0.309433`, $`>90^\circ`$ `7.44682e-05` | grid rel `0.004807`, `0.004743` (`angular_pass`) |
| 2+1 core-recoil fit ($`648^2, t/R_0 = 15`$) | $`k R_0 = 4`$, $`\alpha = 0`$, $`A = 0.15`$ vs `0.30` | 4-mode total frac: `0.996048` (`0.15`), `0.986640` (`0.30`) | longitudinal shift $`\delta x`$: `0.055741`, `0.225041` | degree int `-0.99999938`, `-0.99999756` |
| 2+1 core-recoil fit ($`648^2, t/R_0 = 15`$) | $`k R_0 = 4`$, $`\alpha = 0.003095`$, $`A = 0.15`$ vs `0.30` | 4-mode total frac: `0.995872` (`0.15`), `0.988124` (`0.30`) | longitudinal shift $`\delta x`$: `0.054789`, `0.220887` | degree int `-0.99999949`, `-0.99999796` |

#### Table 4. Package 175: Corotating Routh Thresholds, Scale Probe, Cylinder Match, and Free-Nodal Inertia Scaling

| Benchmark / Case | Parameters | Primary Metric A | Primary Metric B | Control / Scaling Slope |
|---|---|---|---|---|
| Routh Hessian ($`n = 40`$, quad `336`, $`m = 2`$) | $`\alpha = 0.003095`$, `internal` vs `spatial` | `internal`: 1st zero `0.972045`, $`K(0.985) = -0.278154`$ | `spatial`: no zero, $`K(0.985) = 0.387824`$ | `spatial` uniform lower `0.167495` |
| Routh Hessian ($`n = 40`$, quad `336`, $`m = 3`$) | $`\alpha = 0.003095`$, `internal` vs `spatial` | `internal`: 1st zero `0.918684`, $`K(0.985) = -3.328242`$ | `spatial`: no zero, $`K(0.985) = 0.617002`$ | `spatial` uniform lower `0.336927` |
| Corotating scale probe ($`n = 40`$, quad `96`) | $`b = 0.95, 0.80, 0.50, 0.333`$ | $`\omega = 7.001544`$, `6.964006`, `6.841372`, `6.691377` | gap $`\sqrt{1-b} = 0.223607`$, `0.447214`, `0.707107`, `0.816701` | all $`\omega > \sqrt{1-b}`$ |
| Unit-degree cylinder (`n = 96`, $`R = 1`$) | $`\alpha = 0.003095`$, width `0.25, 1, 4, 16` | $`E/R = 13.390982`$, `12.617909`, `12.569592`, `12.566572` | exact: `13.390982`, `12.617909`, `12.569592`, `12.566572` | $`\alpha = 0`$ exact $`4\pi = 12.566371`$ |
| Free-nodal inertia ($`n = 32`$, $`m = 1`$) | $`\alpha = 0.003095`$, 2-DOF/node | $`M = 20.397229`$, $`U_{11} = 0.191511`$ | $`U_{33} = V_{33} = W_{33} = 0.163363`$ | slope $`10^{-4}\to 10^{-5}`$: `-1.99957` |
| Free-nodal inertia ($`n = 32`$, $`m = 2`$) | $`\alpha = 0.003095`$, 2-DOF/node | $`M = 34.128248`$, $`U_{11} = 0.472128`$ | $`U_{33} = 0.604192`$, $`V_{33} = 0.151048`$, $`W_{33} = 0.302096`$ | slope $`10^{-4}\to 10^{-5}`$: `-1.99967` |
| Free-nodal inertia ($`n = 32`$, $`m = 3`$) | $`\alpha = 0.003095`$, 2-DOF/node | $`M = 48.080244`$, $`U_{11} = 0.932958`$ | $`U_{33} = 1.402818`$, $`V_{33} = 0.155869`$, $`W_{33} = 0.467606`$ | slope $`10^{-4}\to 10^{-5}`$: `-1.99946` |

---

<a id="p176"></a>
## 4. Lattice Holonomy Perimeter Bound, Positive π₄(S²) Conformal Gap, Screw-Virial Sharpness, Nonlocal Heat-Trace Asymptotics, and Radial Maximal Sphere (Package 176)

### Tier I — Exact Continuum Results

**Theorem 4.1 (Uniform Finite $`\beta`$ Simple-Loop Perimeter Bound, Exact $`\beta = 0`$ Transfer Spectrum, $`\pi`$-Twist Exact Zero, and High-Temperature Uniqueness).**
*Consider the 4D hypercubic lattice measures on $`S^2`$ ($`d = 2`$), pure-area $`I_4`$, and the ordered complex-line flag realization on $`SU(3)/T^2`$ ($`d = 3`$), with local star energy bounded by $`0 \le e_x \le M`$:*
1. *(Uniform exponential perimeter bound at every finite $`\beta`$.) Let $`\lambda_0 = 2/3`$ ($`d = 2`$) or $`8/15`$ ($`d = 3`$). Integrating two adjacent vertices on a length-3 segment gives $`\lvert K^3(v, z)\rvert \le \lVert K\rVert_{2\to 2} = \lambda_0 < 1`$, and greedy separation of radius-2 balls on $`\mathbb{Z}^4`$ yields at least $`\lceil p/164\rceil`$ conditionally independent pairs along any simple closed loop $`C`$ of length $`p \ge 4`$. Consequently, uniformly in torus size, loop shape, and Gibbs state,*

```math
\bigl\lvert \langle W(C)\rangle\bigr\rvert \le \bigl[\,1 - e^{-10\lvert\beta\rvert M}(1 - \lambda_0)\,\bigr]^{\lceil p/164\rceil},
```

   *ruling out any constant or power-law simple-loop tail at every finite $`\beta`$.*
2. *(Exact $`\beta = 0`$ spectral operator, $`\pi`$-twist odd-winding exact zero, and Dobrushin uniqueness.) At $`\beta = 0`$, $`W_p = \mathrm{Tr}\,K^p = \sum_{l\ge 0} d_l \lambda_l^p`$ with $`\lambda_0 = (d - 1)\mathrm{B}(3/2, d - 1)`$, $`\lambda_{l+1}/\lambda_l = -(l + 1/2)/(l + d + 1/2)`$, $`V_\infty = -2\log\lambda_0`$, and $`C_+/C_- = 1`$. For a $`\pi`$-twisted sphere seam $`U = i\sigma_3`$, the global symmetry $`S = i\sigma_1`$ ($`S^{-1}US = -U`$) preserves all projector weights while negating every seam-crossing link phase, forcing $`\langle W(C)\rangle \equiv 0`$ identically for every odd-winding loop at every finite $`\beta`$. For $`10\lvert\beta\rvert M < 1`$, Dobrushin contraction proves infinite-volume uniqueness and exponential decay of connected correlations of fixed local observables.*

**Theorem 4.2 (Strict Positivity of the $`\pi_4(S^2)`$ Conformal Gap $`J_4^* > 0`$, Non-Attainment of $`\inf S_\alpha`$, Improved Analytical Upper Bound, and Sharp Screw-Virial $`g`$-Intervals).**
1. *(Strict conformal gap $`J_4^* > 0`$ in $`\pi_4(S^2) = \mathbb{Z}_2`$.) For any smooth map $`N : S^4 \to S^2`$, define the global $`\mathfrak{so}(3)`$-valued 1-form $`A_i = -N \times N_i`$ ($`d_A N = 0`$) and the linear path $`A(t) = tA`$ ($`0 \le t \le 1`$). Its curvature satisfies $`F_{ij}(t) = -t(2 - t)N_i \times N_j`$ and $`\sup_t \lVert F(t)\rVert_2 = J_4[N]^{1/2}`$. Continuity-method Coulomb-gauge continuation in the identity component of $`SO(3)`$ (via Hodge–Sobolev inequalities on round $`S^4`$ and implicit-function/elliptic-regularity openness and closedness) produces a small smooth representative $`a = g^{-1}Ag + g^{-1}dg`$ with $`\lVert d(g^{-1}N)\rVert_4 \le \lVert a\rVert_4 < \delta`$, whence geodesic-ball averaging gives an explicit homotopy to a constant map whenever $`J_4[N] < \varepsilon_4^2`$. Therefore $`J_4^* \ge \varepsilon_4^2 > 0`$ without assuming minimizer existence or symmetry.*
2. *(4D Euclidean infimum and improved post-composed upper bound.) By scale compression and the pointwise lower bound $`S_\alpha \ge \alpha J_4/(1+2\alpha)`$, the nontrivial $`\pi_4(S^2)`$ class obeys*

```math
\inf S_\alpha = \frac{\alpha}{1 + 2\alpha} J_4^*, \qquad 0 < J_4^* \le \frac{J_{\mathrm{rad}}}{\langle 1/d(h)\rangle_h} < J_{\mathrm{rad}} = \frac{2048\sqrt{2}\,\pi^2}{9},
```

   *where $`\inf S_\alpha`$ is zero at $`\alpha = 0`$, strictly positive for $`\alpha > 0`$, and never attained by a smooth nontrivial map; meridional target post-composition improves $`J_{\mathrm{rad}} \approx 3176.1586`$ strictly to $`J_4^* \le 3160.9182`$ without grid assumptions.*
3. *(Exact screw-class identities and sharp scale-virial $`g`$-ranges.) For any smooth helical profile $`\Theta(\rho, z)`$, $`m\phi - \omega t + \chi(\rho, z)`$, setting $`\mathcal{A} = \int 2F_\alpha' C`$ and $`U = \int [F_\alpha(D) - F_\alpha(1)]`$ gives $`I_2 = \omega\mathcal{A}`$, $`I_3 = m I_2`$, $`I_4 = m\mathcal{A}/2`$, $`I_1 = U + \omega^2\mathcal{A}`$, and $`g = 2I_1 I_4/(I_2 I_3) = 1 + U/K`$ ($`K = \omega^2\mathcal{A}`$). On single-scale virial equilibrium $`V = 3U - \int 2F_\alpha'(U_1 + 2U_2) - K = 0`$ inside the light cylinder ($`\omega R < m`$): at $`\alpha = 0`$, the sharp realizable range is $`3/2 < g < 2`$ (equality $`g = 2`$ excluded for globally smooth $`\chi`$ on bounded radius by Grönwall); at $`\alpha > 0`$, the sharp lower edge is $`g > 1 + 1/S_*`$ with $`S_* = 1 + (1 - 1/t_*)/[1 + \alpha(1 + t_*)]`$, $`t_* = 1 + \sqrt{2 + 1/\alpha}`$ (`1.5285007802` at $`\alpha = 0.003095`$) and there is no upper bound; the three-ring positive-hull construction realizes every value in $`(1 + 1/S_*, \infty)`$ for every $`m \ge 1`$.*

**Theorem 4.3 (Exact $`\alpha`$-Independent Periodic Heat Coefficient, Conditional TT Nonlocal Zeros, Target Signatures, and Coupled Radial Maximal-Sphere Geometry).**
1. *(4D two-cone symbol and exact periodic plane-wave $`a_2`$.) In target normal coordinates ($`M = \eta + J^{\mathsf{T}} G J`$, $`\theta = (1 + 2\alpha\sqrt{D})^{-1}`$), the determinant of the full covariant principal symbol $`\Sigma(k)`$ is proportional to the product $`(k^{\mathsf{T}} M^{-1} k)(k^{\mathsf{T}}[\theta M^{-1} + (1 - \theta)\eta^{-1}]k)`$. For the stationary Euclidean equatorial plane wave $`\phi = x_1/h`$ ($`g_0 = 1/h`$), the two components decouple and the flat-volume heat coefficient is*

```math
a_2 = \frac{g_0^4}{2(1 + g_0^2)^{3/2}} \sim \frac{1}{2h},
```

   *strictly independent of $`\alpha \ge 0`$ despite distinct principal cones at $`\alpha > 0`$.*
2. *(Conditional flat-space TT real zeros and Rouché asymptotic completeness.) For the conditional sharp-cutoff flat TT symbol $`K(z) = z G(z)`$, $`G(z) = -c_1/4 + \frac{z}{2}\int_0^{1/4} w(v) E_1(vz)\,dv`$ on the principal sheet ($`z = s_{\min} k^2`$): no nonzero negative real zeros exist on either cut bank; positive real zeros occur uniquely for shifted scalar ($`0 < \xi < 1/6`$) and Dirac spinor (`3.720150155`), and never for minimal scalar ($`\xi = 0`$) or vector. In the upper half-plane, all sufficiently large zeros are simple, one per $`n \gg 1`$, with $`z_n = i Y_n + [-\log(-A/B) + m\log(i Y_n) - (\lambda + 1)\log(-i Y_n)]/H + O(\log n / n)`$ ($`H = 1/4`$, $`Y_n = 8\pi n`$), giving $`\mathrm{Re}\,z_n \sim (-6, -10, -2, +2)\log\lvert\mathrm{Im}\,z_n\rvert`$ for minimal scalar, shifted scalar ($`\xi = 1/12`$), spinor, and vector respectively.*
3. *(Induced metric signatures and coupled radial maximal sphere.) For a target metric of signature $`(p_-, q_+)`$, realizable induced signatures of $`h = J^{\mathsf{T}} G J`$ are precisely all $`(i, j)`$ with $`i \le p, j \le q, i + j \le 4`$, and temporal Hessian signatures follow the rank-one parameter $`\tau = 1 - \theta + \theta\det S/D`$ (plus an exceptional rank-2 degenerate spatial-block branch at $`c > 0`$). For the radial flux $`r^2\sqrt{A}\,j(\sqrt{B}\,\Phi') = q`$ coupled to metric variation in $`R(g)/2 + \mathcal{L}_\alpha`$ ($`q \neq 0`$), $`A \to 0`$ at finite $`r_* > 0`$ is impossible for every $`\alpha \ge 0`$; at $`b = 1`$, pure-root solutions hit a finite singular inner radius $`r_*^4 A_* = q^2`$ while $`\alpha > 0`$ reaches $`r = 0`$ with $`A \sim A_0 r^{\lambda}`$ ($`\lambda = c/X_0 - 1 > -1`$) and logarithmic work divergence; at $`b < 1`$ ($`\Lambda = F_\alpha(1) - F_\alpha(b) > 0`$), every outward static branch reaches a unique regular maximal-area sphere ($`B = 0, A > 0, r_{\max} > \Lambda^{-1/2}, r_{ll} < 0`$) at finite proper distance before turning inward to two singular ends. Separately, a uniform limit at spatial infinity forbids degree-1 on nested spheres (without it, shell energy is optimally $`4\pi[(r_2 - r_1) + \frac{\alpha}{d}(r_1^{-1} - r_2^{-1})]`$), and the $`r^{-3}`$ deflection integral has exact capture threshold $`u_{\mathrm{cap}} = \sqrt{3}\,2^{-1/3}(C/E)^{1/3}`$ and far tail $`\theta_\pm = \pm 2C/(Eu^3) + O((C/E)^2/u^6)`$.*

### Tier II — Primary-Verified Data Tables (Package 176)

#### Table 5. Package 176: Exact β = 0 Transfer Operator, V100 Lattice M² Trends, Conformal J₄ Bounds, and Screw-Virial Witnesses

| Benchmark / Case | Parameters | Primary Metric A | Primary Metric B | Control / Status |
|---|---|---|---|---|
| Exact $`\beta = 0`$ perimeter ($`d = 2`$, $`S^2`$) | $`\lambda_0 = 2/3`$, $`W_4, W_6, W_8, W_{10}`$ | `0.3964004`, `0.1756057` | `0.07803728`, `0.03468307` | $`V_\infty = 0.8109302`$, $`C_+/C_- = 1`$ |
| Exact $`\beta = 0`$ perimeter ($`d = 3`$, flag) | $`\lambda_0 = 8/15`$, $`W_4, W_6, W_8, W_{10}`$ | `0.2432508`, `0.06904499` | `0.01963864`, `0.00558610` | $`V_\infty = 1.257217`$, $`C_+/C_- = 1`$ |
| V100 lattice $`M^2`$ ($`S^2`$, $`\alpha = 0.003095`$) | $`L = 6, 8, 10`$, $`\beta = 0.3`$ vs `0.5` | $`\beta = 0.3`$: `0.004630`, `0.001585`, `0.000633` | $`\beta = 0.5`$: `0.279048`, `0.273413`, `0.270508` | `long+scan` start splits: `58` / `324` rows |
| V100 lattice $`M^2`$ (flag, $`\alpha = 0.003095`$) | $`L = 6, 8, 10`$, $`\beta = 0.8`$ vs `1.0` | $`\beta = 0.8`$: `0.005946`, `0.001718`, `0.000737` | $`\beta = 1.0`$: `0.224353`, `0.222484`, `0.217539` | `twist` start splits: `7` / `40` rows |
| Conformal $`J_4^*`$ analytical upper bound | post-composed ($`n = 192`$) vs $`J_{\mathrm{rad}}`$ | $`J_{\mathrm{rad}} = 3176.1586`$ | $`J_4^* \le 3160.9182`$ (`normal=1`, 1st mom `0.04`) | uncertified chord `2964.719` (`20`), `3089.445` (`28`, margin `-0.0223`) |
| Screw-virial witnesses ($`\alpha = 0`$, $`n = 80`$) | $`m = 1, 2, 3`$ inside light cylinder | min $`g`$: `1.500127` (`m=1,2,3`) | max $`g`$: `1.999991` (`m=1,2,3`) | exact sharp open interval $`(1.5, 2)`$ |
| Screw-virial witnesses ($`\alpha = 0.003095`$, $`n = 80`$) | $`m = 1, 2, 3`$ inside light cylinder | min $`g`$: `23.0940`, `41.4566`, `59.8300` | max $`g`$: `238049.6`, `422814.0`, `607086.7` | exact lower edge `1.5285007802`, unbounded above |

#### Table 6. Package 176: Exact Periodic a₂, Conditional TT Roots, Coupled Radial Endpoints, Maximal Sphere, and Deflection Integrals

| Benchmark / Case | Parameters | Primary Metric A | Primary Metric B | Control / Error |
|---|---|---|---|---|
| Periodic plane-wave $`a_2`$ ($`\alpha`$-indep.) | $`\alpha = 0, 0.003095, 0.1`$, $`g_0 = 1, 2`$ | $`g_0 = 1`$: exact `0.1767767` (finest sum `0.1768356`) | $`g_0 = 2`$: exact `0.7155418` (finest sum `0.7157803`) | identical across all three $`\alpha`$ |
| Conditional TT complex roots (`n = 32`) | `scalar` ($`\xi=0`$) & `shift` ($`\xi=1/12`$) | `scalar`: `-29.69555 + 826.0846i` (err `0.224682`) | `shift`: `-49.17387 + 806.8202i` (err `0.571221`) | 1st roots: `-8.52926 + 21.82876i`, `-15.81885 + 23.76278i` |
| Conditional TT complex roots (`n = 32`) | `spin` & `vector` | `spin`: `-5.55346 + 807.3855i` (err `0.009133`) | `vector`: `15.66117 + 801.0970i` (err `0.012224`) | 1st roots: `0.80642 + 28.49407i`, `8.29890 + 22.14480i` |
| Coupled radial $`b = 1`$ (`tol=1e-10`) | $`q = 0.2`$ vs $`q = 1.0`$, $`A(2) = B(2) = 1`$ | $`\alpha = 0`$ inner $`r_*`$: `0.449440` (`0.2`), `1.032141` (`1.0`) | $`\alpha = 0.003095`$ slope $`\lambda`$: `1.411395` (`0.2`), `1.698480` (`1.0`) | measured at $`r = 0.0001`$, $`X_0 > 0`$ |
| Maximal sphere $`b = 0.25`$ (`tol=1e-11`) | $`q = 0.2`$, $`\alpha = 0`$ vs `0.003095` | $`r_{\max} = 2.0`$, `2.001540`; $`r_{ll} = -0.583333`$, `-0.581553` | at $`l = 0.2`$: $`r = 1.988403`$, `1.989978` | $`r_l(0.2) = -0.115960`$, `-0.115606` |
| Reflected $`r^{-3}`$ deflection (`n = 512`) | attractive ($`\sigma = +1`$) vs repulsive ($`\sigma = -1`$) | $`\sigma = +1`$: `4.067618460` (methods 1 & 2) | $`\sigma = -1`$: `2.668539098` (methods 1 & 2) | capture branch undefined without convention |

---

<a id="p177"></a>
## 5. Higher-Hopf Multipoles, Rotating Kernels, Full-Flag Θ_H(√α) Scaling, Complete Heat-Trace Zero Count, and Two-End Radial Identity (Package 177)

### Tier I — Exact Continuum Results

**Theorem 5.1 (Equivariant Multipole Selection, Independent Continuum Energy Brackets, and Palais Symmetric Criticality vs Stability).**
1. *(Noether monopole ban and $`C_4`$ dipole annihilation.) On any stationary localized map approaching the vacuum $`e_3`$, the two transverse vacuum-tilt Noether currents have zero flux across every closed sphere, forbidding a $`1/r`$ monopole tail. If a map is equivariant under spatial rotation by $`2\pi/n`$ compensated by target phase rotation $`e^{2\pi i k/n}`$, only spherical harmonics $`m \equiv k \pmod n`$ survive; in particular, spatial $`C_4`$ with target character $`-1`$ ($`k = 2`$) identically eliminates all three spatial dipole components ($`\ell = 1`$). Nonzero Hopf charge $`H`$ forbids any orientation-reversing spatial symmetry compensated by a target isometry.*
2. *(Independent continuum lower and upper energy brackets.) For any smooth or piecewise-smooth map on $`\mathbb{R}^3`$ into a target sphere of metric scale $`\beta`$ ($`\beta = 1`$ for unit $`S^2`$, $`\beta = 3`$ for the root sphere of $`SU(3)/T^2`$ under the Killing form $`-6\mathrm{Re}\,\mathrm{tr}(XY)`$), the Gagliardo–Nirenberg–Sobolev inequality $`\lVert A\rVert_6 \le (2/\sqrt{3})\lVert\nabla A\rVert_2`$ in Coulomb gauge yields the general lower bound below; on the unit sphere ($`\beta = 1`$), the explicit rational spinor trials $`\mathrm{unit}(z_1^p, z_2^q)`$ ($`H = pq`$) provide the accompanying upper bound:*

```math
\inf E_{\alpha,\beta}(H) \ge \frac{2\sqrt{\alpha}\,\beta^{3/2}}{1 + 2\alpha}\bigl(8\sqrt{3}\,\pi^2\lvert H\rvert\bigr)^{3/4}, \qquad \inf E_{\alpha,1}(pq) \le \sqrt{\frac{2\alpha T_{pq} C_{pq}}{1 + 2\alpha}},
```

   *with exact unit-sphere ($`\beta = 1`$) closed-form upper bound $`32\pi^2\sqrt{2\alpha/(1+2\alpha)}`$ at $`(p, q) = (1, 1)`$.*
3. *(Symmetric criticality vs second-variation information loss.) By $`G`$-invariance of the energy functional, vanishing of the first variation on $`G`$-invariant tangent fields suffices for full criticality of a $`G`$-invariant map, whereas positivity of the second variation on $`G`$-invariant (or finite-dimensional Ritz) subspaces does **not** control negative modes outside those subspaces (witnessed directly by the $`H = 4\,(1,4)`$ saddle mode).*

**Theorem 5.2 (Rotating-Background Retarded & Harmonic Kernels, Axial-Current Dipole Floor, and Composite-Connection State Non-Universality).**
*For the quadratic perturbation $`2L_2 = m\psi_t^2 - f\lvert\nabla\psi\rvert^2 + f(z_t^2 - b\lvert\nabla z\rvert^2 - a^2 z^2)`$ around the uniform rotating background ($`0 < b < 1`$, $`f = (b^{-1/2} + 2\alpha)/d`$, $`m = (b^{-3/2} + 2\alpha)/d`$):*
1. *(Exact retarded and harmonic kernels.) Each channel $`M(\partial_t^2 - c^2\Delta + \mu^2)`$ with triples $`(m, \sqrt{f/m}, 0)`$ and $`(f, \sqrt{b}, \lvert a\rvert)`$ has exact unit-delta retarded Green's function ($`s_r = r/c`$, $`T = \sqrt{t^2 - s_r^2}`$) and harmonic kernel ($`\Omega \ge 0`$, $`k = \sqrt{(\Omega + i0)^2 - \mu^2}/c`$, $`\mathrm{Im}\,k \ge 0`$)*

```math
G_{\mathrm{ret}}(t, r) = \frac{1}{4\pi M c^3}\left[\frac{\delta(t - s_r)}{s_r} - \mathbf{1}_{t > s_r}\frac{\mu J_1(\mu T)}{T}\right], \qquad G_\Omega(R) = \frac{e^{i k R}}{4\pi M c^2 R}.
```

2. *(Axial-current dipole floor and composite-connection state non-universality.) Coupling a static test probe $`A_0 \delta J_3^0`$ to the conserved axial charge density generates no long-range static phase monopole (the first static spatial-current interaction is dipole-dipole, $`O(R^{-3})`$ in work and $`O(R^{-4})`$ in force). For the composite connection $`a_\mu = \frac{1}{2}(1 - z)(a\delta_{\mu 0} + \partial_\mu\psi) + \partial_\mu\chi`$ on the **same** operator and gauge section, the thermal-like Gaussian ensemble ($`\mathrm{Var}(u_k) = T/[M(c^2 k^2 + \mu^2)]`$) gives spatial correlator $`C_{ij} \propto e^{-\kappa R} R^{-4}`$ whereas the vacuum-like Gaussian ensemble ($`\mathrm{Var}(u_k) = 1/[2M\sqrt{c^2 k^2 + \mu^2}]`$) gives $`C_{ij} \propto e^{-\kappa R} R^{-11/2}`$ ($`\kappa = \lvert a\rvert/\sqrt{b}`$), proving that neither correlator decay nor an emergent force law is determined without specifying both state and gauge section.*

**Theorem 5.3 (Full-Flag $`SU(3)/T^2`$ Rank Decoupling, Two-Sided $`\Theta_H(\sqrt{\alpha})`$ Infimum Law, and Embedded-Logarithm Undershoot Proof).**
*For $`F_2 = SU(3)/T^2`$ equipped with the Killing metric $`-6\mathrm{Re}\,\mathrm{tr}(XY)`$ and horizontal Maurer–Cartan form $`v_i = (g^\dagger \partial_i g)_{\mathfrak{m}}`$:*
1. *(Rank realization, cohomology vs homotopy, and pure-root collapse.) All differential ranks $`0, 1, 2, 3`$ are realized; $`H^3(F_2) = 0`$ while $`\pi_3(F_2) = \pi_3(SU(3)) = \mathbb{Z}`$; and $`I_6`$ is not determined by $`H`$ (class $`\lvert H\rvert = 4`$ admits both a rank-2 root-sphere map and a rank-3 $`SO(3) \subset SU(3)`$ map). At $`\alpha = 0`$, the dilation derivative is strictly positive on every nonzero map, so $`\inf E_0(H) = 0`$ in every sector $`H`$.*
2. *(Exact Maurer–Cartan splitting and $`\Theta_H(\sqrt{\alpha})`$ order law.) Writing $`g^{-1} dg = a + v`$ ($`da = -(v \wedge v)_{\mathfrak{t}}`$) gives the exact identity $`24\pi^2 H = \pm\int [\mathrm{tr}(v \wedge v \wedge v) - 3\,\mathrm{tr}(a \wedge da)]`$. Pointwise bounds $`\sqrt{D} - 1 \ge \sqrt{I_4/3}`$, $`\sqrt{D} - 1 \ge \sqrt{I_6}`$ and Coulomb-gauge Sobolev interpolation yield, for $`S = (1 + 2\alpha)E`$,*

```math
24\pi^2 \lvert H\rvert \le \frac{S}{\sqrt{6}} + \frac{6}{\sqrt{3}}\left(\frac{\sqrt{3}\,S^2}{27\alpha}\right)^{2/3},
```

   *which combined with root-sphere scale compression at $`\lambda = \sqrt{\alpha}`$ proves the two-sided order law $`\inf E_\alpha(H) = \Theta_H(\sqrt{\alpha})`$ as $`\alpha \downarrow 0`$ on compact smooth representatives for every $`H \neq 0`$.*
3. *(Strict refutation of false low star-link energies.) For the embedded root-sphere sector at $`\alpha = 0.003095, \beta = 3, \lvert H\rvert = 1`$, Theorem 5.1 proves the exact continuum energy floor $`E_{\mathrm{floor}} = 22.9786747\ldots`$ (outward-rounded lower bound `22.978674`). Moreover, on the embedded $`SU(2)`$ block, the 13th-order Cayley-series truncation multiplies every exact link logarithm by $`c(t) = (t - t^3/3 + \cdots + t^{13}/13)/\arctan t \ge 1`$ ($`0 < t < 1`$), proving that exact link logarithms would give energies even lower than or equal to the recorded star-link outputs (`10.34685`, `16.55990`). Those low discrete energies are therefore strictly certified as coarse-cell quadrature undershoots.*

**Theorem 5.4 (Complete Principal-Sheet Zero Count of Sharp-Cutoff TT Symbols, Regulator Non-Universality of Spinor Zeros, Two-End Radial Integral Identity, and $`b \uparrow 1`$ Pure-Root Limit).**
1. *(Complete principal-sheet zero certification for all four sharp-cutoff TT traces.) Define the horizontal contours $`Y_n = 4[2\pi n + (m + l)\pi/2 + \arg(B/A)]`$ with $`(A, m, l, \arg(B/A))`$ equal to $`(-1/8, 1, 5/2, -\pi)`$ (minimal scalar), $`(1/48, 0, 5/2, 0)`$ (shifted scalar $`\xi = 1/12`$), $`(-1/4, 1, 3/2, 0)`$ (spinor), and $`(1/2, 1, 1/2, 0)`$ (vector). Quantitative contour bounds for $`y \ge 512`$ and the argument principle prove that for every $`n \ge 21`$, exactly $`n`$ upper-half-plane zeros lie below $`Y_n`$, none lie on $`y = Y_n`$, and exactly one simple zero lies in every strip $`(Y_{n-1}, Y_n)`$ ($`n \ge 22`$). Below $`Y_{21}`$, all $`4 \times 21 = 84`$ upper zeros are isolated in disjoint Rouché disks of radius $`\delta = 10^{-18}`$ verified in 420-bit Arb ball arithmetic (alongside exact conjugate lower zeros and the unique positive real zeros of shifted scalar and spinor), leaving **zero uncertified intermediate window** on the principal sheet.*
2. *(Regulator non-universality for positive proper-time weights.) Writing $`G_\rho(z)/C = \int (\rho(t)/(Ct^2))\,g(zt)\,dt`$ ($`C = \int_0^\infty \rho(t)dt/t^2 < \infty`$): (i) two-scale smooth exponentially suppressed positive mixtures produce at least three positive real spinor roots (refuting uniqueness); (ii) for $`\rho_\delta(t) = t^{1+\delta}e^{-t}`$ ($`0 < \delta < 1`$), the exact Mellin integral*

```math
M(\delta) = \frac{4^{\delta - 1}\Gamma(1 + \delta)}{2\delta}\,\mathrm{B}\!\left(1 - \delta, \frac{1}{2}\right)\frac{1/2 - \delta}{3/2 - \delta}
```

   *proves $`G_{\rho_\delta}(z) > 0`$ for every $`z > 0`$ whenever $`0 < \delta \le 1/2`$ (eliminating even the single positive spinor root); and (iii) $`\rho(t) = e^{-1/t}`$ yields $`G_{\mathrm{exp}}(z) = -c_1/4 + z\int_0^{1/4} w(v) K_0(2\sqrt{zv})\,dv`$, retaining a unique shifted positive spinor root while eliminating the sharp imaginary-axis complex zero chains in every closed sector $`\lvert\arg z\rvert \le \pi - \delta`$.*
3. *(Global two-end radial identity and $`b \uparrow 1`$ pure-root limit.) For the coupled radial maximal-sphere family ($`b < 1, q \neq 0`$) parameterized uniquely (up to time rescaling, field sign, and reflection) by $`\sigma = \sqrt{\Lambda}R > 1`$ and $`\kappa = R U_l(0)/U_* \in \mathbb{R}`$ ($`\kappa \leftrightarrow -\kappa`$ swaps ends): for $`\alpha > 0`$, the central exponents $`\lambda_\pm = c/X_{0,\pm} - 1 > -1`$ obey the exact integral identity*

```math
\lambda_- \sqrt{X_{0,-}} + \lambda_+ \sqrt{X_{0,+}} = \int_{l_-}^{l_+} r^2 U (e - p)\,dl > 0, \qquad \frac{\lambda_\mp}{\sqrt{1 + \lambda_\mp}} > \pm \frac{2\kappa R U_*}{\sqrt{c}},
```

   *strictly ruling out simultaneously nonpositive exponents ($`\lambda_- \le 0`$ and $`\lambda_+ \le 0`$) and forcing both $`\lambda_\pm > 0`$ at every reflection-symmetric maximum ($`\kappa = 0`$). For $`\alpha = 0`$, along any limit $`b \uparrow 1`$ with fixed finite $`(\sigma_0, \kappa_0)`$ ($`\sigma_0 > 1`$), both singular endpoint ratios satisfy $`r_\pm/R \to 0`$.*

### Tier II — Primary-Verified Data Tables (Package 177)

#### Table 7. Package 177: Graded-Exterior Hopf Multipoles, Continuum Energy Brackets, H = 4 (1,4) Saddle, and Full-Flag Energy Cutoff

| Benchmark / Case | Parameters | Primary Metric A | Primary Metric B | Control / Bracket / Check |
|---|---|---|---|---|
| Graded exterior $`H = 1`$ (`axial`) | $`L = 100`$, $`h = 0.2`$, $`\alpha = 0.003095`$ | $`E = 20.678880`$, $`E/E_1 = 1.000000`$ | $`R_J = 0.157618`$, dipole(`r=24`) `12.813735` | continuum bracket `[4.422248, 24.771657]` |
| Graded exterior $`H = 2`$ (`axial`, $`C_4`$) | $`L = 100`$, $`h = 0.2`$, $`\alpha = 0.003095`$ | $`E = 34.592692`$, $`E/E_1 = 1.672851`$ | $`R_J = 0.189959`$, quad(`r=24`) `89.756347` | continuum bracket `[7.437305, 40.606218]` |
| Graded exterior $`H = 3`$ (`axial`) | $`L = 100`$, $`h = 0.2`$, $`\alpha = 0.003095`$ | $`E = 48.127934`$, $`E/E_1 = 2.327396`$ | $`R_J = 0.218178`$, dipole(`r=24`) `22.937923` | continuum bracket `[10.080545, 61.834964]` |
| Graded exterior $`H = 4`$ (`double` (2,2), $`C_4`$) | $`L = 100`$, $`h = 0.2`$, $`\alpha = 0.003095`$ | $`E = 58.942752`$, $`E/E_1 = 2.850384`$ | $`R_J = 0.226275`$, quad(`r=24`) `203.927618` | continuum bracket `[12.508006, 73.848269]` |
| Graded exterior $`H = 4`$ (`axial` (1,4)) | $`L = 100`$, $`h = 0.2`$, $`\alpha = 0.003095`$ | $`E = 61.180065`$, dipole(`r=24`) `34.975567` | step/vol/ap rel diff `0.06944`, `0.03451`, `0.00764` | continuum bracket `[12.508006, 86.567867]` |
| $`H = 4\,(1,4)`$ full-tangent saddle & descent | $`h = 1/3`$ (`73`) & $`h = 1/4`$ (`97`), $`L = 12`$ | Rayleigh: `-0.089036` (`73`), `-0.112964` (`97`) | `97` control `63.656140` $`\to`$ `61.816250` (`-`), `61.815784` (`+`) | trans/rot overlap `0.001847`, `0.002073` |
| Full-flag embedded $`H = 1`$ cutoff | $`L = 6`$, $`\delta = 0`$, $`h = 0.4`$ vs `0.5` | continuum floor `22.978674` | false star-link `E = 10.346847` (`0.4`), `16.559896` (`0.5`) | strictly refuted (`E < floor`, $`c(t) \ge 1`$) |

#### Table 8. Package 177: Complete Principal-Sheet TT Zero Certification (84 Arb Disks) and Global Two-End Radial Family

| Benchmark / Case | Parameters | Primary Metric A | Primary Metric B | Control / Outward Bound |
|---|---|---|---|---|
| Sharp TT `scalar` ($`\xi = 0`$) | `21` disks below $`Y_{21}`$, $`\delta = 10^{-18}`$ | $`z_1 = -8.529256 + 21.828762i`$ | $`z_{21} = -26.971935 + 524.434172i`$ | Arb margin $`\ge 5.8497\times 10^{-23}`$, res $`\le 4.1379\times 10^{-42}`$ |
| Sharp TT `shift` ($`\xi = 1/12`$) | `21` disks below $`Y_{21}`$, real roots `sharp/exp` | $`z_1 = -15.818853 + 23.762783i`$, real `3.3165128584` | $`z_{21} = -44.990295 + 530.142786i`$, `exp` `5.0486693644` | Arb margin $`\ge 5.1940\times 10^{-21}`$, res $`\le 3.5343\times 10^{-41}`$ |
| Sharp TT `spin` (Dirac) | `21` disks below $`Y_{21}`$, real roots `sharp/exp` | $`z_1 = 0.806422 + 28.494067i`$, real `3.7201501548` | $`z_{21} = -4.715746 + 530.926457i`$, `exp` `7.4770623158` | Arb margin $`\ge 1.1672\times 10^{-22}`$, res $`\le 1.0559\times 10^{-41}`$ |
| Sharp TT `vector` | `21` disks below $`Y_{21}`$, $`\delta = 10^{-18}`$ | $`z_1 = 8.298900 + 22.144796i`$ | $`z_{21} = 14.814258 + 524.635204i`$ | Arb margin $`\ge 2.3720\times 10^{-22}`$, res $`\le 3.0421\times 10^{-41}`$ |
| Two-scale smooth spinor witness | positive weights, $`z = 10^{-10}, 1.5\times 10^{-6}, 0.01, 15`$ | $`G/C = +0.083309`$, `-0.014199` | $`+0.000826`$, `-0.000152` | `>= 3` positive real roots (uniqueness refuted) |
| Radial two-end ($`\alpha = 0`$, $`\sigma = 1.2`$) | $`b = 0.25`$ & `0.81`, $`\kappa = 0`$ vs `0.2` (`tol=1e-8`) | $`b = 0.25`$: `0.883766` ($`\kappa=0`$), `(0.906657, 0.857143)` | $`b = 0.81`$: `0.777853` ($`\kappa=0`$), `(0.809867, 0.744535)` | exact $`r_\pm/R`$ endpoints ($`r_\pm/R \to 0`$ as $`b\uparrow 1`$) |
| Radial two-end ($`\alpha = 0.003095`$, $`\sigma = 1.2`$) | $`b = 0.25`$, $`\kappa = 0, 0.2, 1, 5, 20`$ (`tol=1e-8`) | $`\kappa = 0`$: `2.283467`; `0.2`: `(2.333246, 2.244518)` | $`\kappa = 1`$: `(2.616192, 2.210394)`; `5`: `(5.091833, 3.363382)` | $`\kappa = 20`$: `(28.962919, 12.066926)` (all $`\lambda_\pm > 0`$) |

---

## 6. Tier III — Exclusions, Refuted Readings, and `OPEN` Ledger

### 6.1 Summary of Explicit Rejections and Exclusions (`REJECTED.md`)

1. **Package 174 (`packet_174/REJECTED.md`):** (a) The printed homogeneous current factor $`1/(2v)`$ and mass-only density $`nM`$ are rejected against direct variation of $`L_{\mathrm{cell}}`$ (`isolated-roots.json` documents distinct root counts across the three systems); (b) linear regression intercepts $`w_0 < -1`$ do not indicate phantom pressure ($`w_{\mathrm{app}} > -1`$ strictly on the same fixed-map histories), and spiral histories reproduce no wide plateau comparable to the $`2.3753`$-decade spiral-free control; (c) the initial damped $`t \le 5`$ run did not reach the pole and slightly exceeded $`N\cdot\Pi`$ tolerance (compensated summation resolved both); (d) dipole-exponent extrapolation $`p_d \to 2`$ across the sign-changing form factor is rejected; (e) 3-parameter profiles and coarse $`n = 20`$ nodal grids cannot certify spectral positivity or zero modes, and strict cone separation on every individual $`k`$ at $`\alpha > 0`$ is refuted by $`\ker J`$; (f) optical $`192^2/256^2`$ grids and early $`T = 12.5, 17, 22`$ slices underestimate late backward scattering despite small core residuals.
2. **Package 175 (`packet_175/REJECTED.md`):** (a) Full-map convergence to the leading critical-ring singularity already on $`20 \le QR \le 50`$ is rejected (`RMS = 1.353` at $`\delta = 0`$; convergence emerges only at $`100\text{--}200`$ and $`400\text{--}600`$); (b) total energy conservation alone does not certify 2+1 topological degree preservation or absence of strong-amplitude grid dependence; (c) uniform positivity of both Routh curvatures up to $`0.985\,\omega_c`$ is refuted on the internal orbit of the relaxed $`n = 40`$ map, and the latitudinal gap $`\sqrt{1-b}`$ is not a full spectral gap (the phase channel stays gapless); (d) fixing two point values does not induce positive cylinder tension, and unconstrained auxiliary-vector descent at small $`\alpha`$ can jump into $`H = 0`$ (retained as rejected controls).
3. **Package 176 (`packet_176/REJECTED.md`):** (a) Independent lift phases do not make link phases independent ($`\beta = 0`$ simple loops have nonzero exact spectral means); (b) finite-torus $`L = 6, 8, 10`$ trends do not certify thermodynamic phase order (58/324 long/scan rows show hot/cold discrepancies); (c) chord-descent values `2964.7191` and `3089.445` are not continuum upper bounds on $`J_4^*`$ (the fine grid dropped to negative cell-cap margin `-0.0223`); (d) single-scale $`V = 0`$ does not imply full Euler–Lagrange stationarity; (e) flat-space metric TT heat traces are conditional auxiliary setups distinct from the $`S^2`$ field Hessian, and finite quadratic counterterms alter their zero sets; (f) radial $`B`$-freedom ceases once $`g`$ is varied in $`R(g)/2 + \mathcal{L}_\alpha`$, degree-1 on large spheres contradicts a uniform infinity limit, and captured $`r^{-3}`$ trajectories have no outer turning root.
4. **Package 177 (`packet_177/REJECTED.md`):** (a) Initial 3D two-star link runs hitting hemisphere-cap boundaries and single-diagonal lattice alignment (`axial` symmetry naming) are rejected as minimizer/symmetry certificates; (b) positivity on a 51-dimensional Ritz subspace does not certify stability (refuted by the $`H = 4\,(1,4)`$ full-tangent saddle); (c) unphased flag link logarithms lack gauge covariance, and star-link flag energies (`10.34685`, `16.55990`) below the continuum floor `22.97867` are rejected as coarse-cell quadrature artifacts; (d) nonzero $`\int \sqrt{I_6}`$ under compression at $`\alpha = 0`$ does not create a stationary scale; (e) static $`J_3^0`$ does not generate a scalar monopole, and universal positivity/force from a composite-connection correlator is refuted; (f) uniqueness and persistence of positive spinor zeros across all positive proper-time weights are both refuted; (g) $`(r_{\max}, q, b)`$ does not fix the radial Cauchy data (missing $`\kappa`$), $`B = 0`$ at $`r_{\max}`$ is regular rather than singular, and simultaneously nonpositive central exponents at $`\alpha > 0`$ are excluded.

### 6.2 Complete `OPEN` Ledger (Table 9)

#### Table 9. Consolidated `OPEN` Problems Across Packages 174–177 (Archive-Bound Provenance)

| ID | Sector / Scope | Established Boundary | Remaining `OPEN` Continuum Problem | Primary Archive Provenance |
|---|---|---|---|---|
| `174-O1` | Homogeneous scale curve $`M(b)`$ | Canonical current, Sturm turning points, and fixed-map $`w_{\mathrm{app}} > -1`$ proved | Global absolute-minimizer curve $`M(b)`$ and its derivative across all smooth maps | `packet_174/OPEN.md`, `packet_174/174.1.md` |
| `174-O2` | Spiral spectrum & post-pole dynamics | Narrow spiral plateaus ($`<0.01`$ dec) and clean first pole crossing verified | Classical initial-spectrum selection, $`m \to \infty`$ harmonic law, and multi-crossing fate | `packet_174/OPEN.md`, `packet_174/174.2.md` |
| `174-O3` | Form-factor complex singularities & binding | Paley–Wiener upper bound and $`E_2/E_1, E_3/E_1`$ on explicit maps verified | Exact nearest complex singularity strip, lower exponential envelope, and global infimum subadditivity | `packet_174/OPEN.md`, `packet_174/174.3.md` |
| `174-O4` | Continuum Hopf Hessian & 2-component S-matrix | Rank-1 symbol exact; $`n=32, 40`$ nodal spectra nonnegative down to `-1e-4`; scalar optical $`T=40`$ converged | Strict nonnegativity/index of full continuum $`\mathbb{R}^3`$ operator and full 2-component tensor S-matrix | `packet_174/OPEN.md`, `packet_174/174.4.md` |
| `175-O1` | Multi-ring form-factor singularities | Joint $`Q\sqrt{\delta}=O(1)`$ theorem for one nondegenerate ring proved | Fixed $`\delta > 0`$ nearest complex singularity distribution and merging/competing critical rings | `packet_175/OPEN.md`, `packet_175/175.1.md` |
| `175-O2` | Strong-amplitude 2+1 Cauchy fate | Area–degree floor ($`\alpha > 0`$) and weak-wave V100 convergence certified | Continuum long-time fate at large amplitude, persistent remnants, and whether $`D = 0`$ occurs | `packet_175/OPEN.md`, `packet_175/175.2.md` |
| `175-O3` | Exact 3D rotating Hopf branch & resonance | Internal Routh sign flips and dual uniform-background dispersions established | Continuous branch of exact zero-residual 3D rotating critical points, bifurcation, and full Jacobi spectrum | `packet_175/OPEN.md`, `packet_175/175.3.md` |
| `175-O4` | Global minimizer inertia & $`\mathbb{CP}^2`$ normal Hessian | $`\alpha^{-2}`$ scaling on nondegenerate shapes and totally geodesic $`\mathbb{CP}^1 \hookrightarrow \mathbb{CP}^2`$ proved | Existence/uniqueness/uniform nondegeneracy of absolute minimizers as $`\alpha \downarrow 0`$ and normal $`\mathbb{CP}^2`$ second variation | `packet_175/OPEN.md`, `packet_175/175.4.md` |
| `176-O1` | Infinite-volume 4D lattice phase structure | Uniform finite $`\beta`$ perimeter upper bound, exact $`\beta=0`$ spectrum, and Dobrushin uniqueness proved | Number/order of $`\beta > 0`$ transitions, exact large-loop equivalents (area vs perimeter), and self-intersecting loops | `packet_176/OPEN.md`, `packet_176/LOOP-BOUND.md` |
| `176-O2` | Conformal $`J_4^*`$ attainment & full screw solutions | Strict $`J_4^* > 0`$, improved upper bound `3160.9182`, and sharp $`V=0`$ $`g`$-intervals proved | Exact value and conformal-quotient attainment of $`J_4^*`$; existence and $`g`$-range of full Euler–Lagrange screw solutions | `packet_176/OPEN.md`, `packet_176/GAP.md` |
| `176-O3` | Non-principal sheets & inhomogeneous $`a_2`$ | Principal-sheet sharp-cutoff zeros and $`\alpha`$-independent periodic $`a_2`$ established | Non-principal Riemann sheet zero classification and general inhomogeneous bimetric integral $`a_2`$ | `packet_176/OPEN.md`, `packet_176/176.3.md` |
| `176-O4` | Coupled radial global map beyond regularity | Maximal sphere ($`b < 1`$) and singular endpoint types for $`\alpha = 0`$ and $`\alpha > 0`$ proved | Exact parameter-to-endpoint map beyond numerical ODE integration and continuation past regularity boundaries | `packet_176/OPEN.md`, `packet_176/RADIAL-MAXIMUM.md` |
| `177-O1` | Open-space global Hopf minimizers ($`H = 1\text{--}4`$) | $`C_4`$ dipole selection, continuum brackets, and $`(1,4)`$ saddle proved/certified | Existence, symmetry group, leading multipole, and full stability of global smooth minimizers in $`\mathbb{R}^3`$ | `packet_177/OPEN.md`, `packet_177/177.1.md` |
| `177-O2` | Nonlinear rotating-background forces & $`b = 0`$ | Linear retarded/harmonic kernels and composite-connection state non-universality proved | Autonomous nonlinear center forces/phases and degenerate $`b = 0`$ boundary dynamics | `packet_177/OPEN.md`, `packet_177/177.2.md` |
| `177-O3` | Full-flag minimizers, rank, and prefactor | Two-sided $`\inf E_\alpha(H) = \Theta_H(\sqrt{\alpha})`$ and root-sphere floor `22.97867` proved | Optimal $`\sqrt{\alpha}`$ prefactor, minimizing local rank (2 vs 3), and normal stability across the root sphere | `packet_177/OPEN.md`, `packet_177/FLAG-BOUND.md` |
| `177-O4` | General smooth-weight complex heat zeros | Sharp-cutoff principal sheet closed completely (84 Arb disks + $`n \ge 21`$); regulator counterexamples proved | Complete complex zero catalog for arbitrary positive weights and cut-hugging sequences of $`e^{-1/t}`$ | `packet_177/OPEN.md`, `packet_177/ZEROS.md` |
| `177-O5` | Global radial monotonicity & singular-layer limit | Exact two-end integral inequality ($`\alpha > 0`$) and $`r_\pm/R \to 0`$ ($`b\uparrow 1, \alpha = 0`$) proved | Global monotonicity/sign of individual $`\lambda_\pm`$ at arbitrary $`\kappa`$ and uniform singular-layer profile | `packet_177/OPEN.md`, `packet_177/RADIAL-SUM.md` |

---
