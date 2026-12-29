# Study L

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. Local notation, section and equation numbers belong to this study. Verify the action and the exterior in each argument. The common starting point is [A–C](../base/CORE.md). References to original tables and computations describe the source edition. A missing line is marked below.

## 1. Action, Field Kinematics, and Verification Architecture

All dynamical, static, and variational statements belonging directly to the $`S^2`$ sigma model in this monograph refer strictly to the unmodified, potential-free determinantal Lagrangian density on four-dimensional Minkowski spacetime $`\mathbb{R}^{1,3}`$ (signature $`-+++`$, $`c = 1`$) and its Euclidean counterpart on $`\mathbb{R}^4, S^4, T^4`$,

```math
\mathcal{L}_\alpha(N, \partial N) = -\bigl[F_\alpha(D) - F_\alpha(b)\bigr], \qquad F_\alpha(D) = \frac{\sqrt{D} + \alpha D}{1 + 2\alpha}, \qquad N(t, x) \in S^2 \subset \mathbb{R}^3,
```

with parameter $`\alpha \ge 0`$ and vacuum normalization $`b \in (0, 1]`$ (quiet uniform vacuum $`b = 1`$, where $`F_\alpha(1) = (1 + \alpha)/(1 + 2\alpha)`$ and $`F_\alpha'(1) = \frac{1}{2}`$). In terms of $`U = N_t`$ and spatial derivatives $`B_i = \partial_i N`$ ($`i = 1, 2, 3`$), the exact four-dimensional determinantal invariant is

```math
D = -\det(\eta_{\mu\nu} + \partial_\mu N \cdot \partial_\nu N) = 1 + \lvert \nabla N \rvert^2 - \lvert N_t \rvert^2 + \frac{1}{2}\sum_{i,j=1}^3 \lvert \partial_i N \times \partial_j N \rvert^2 - \sum_{i=1}^3 \lvert N_t \times \partial_i N \rvert^2,
```

while in 4D Euclidean signature $`D_E = 1 + T + C`$ with $`T = \lvert dN\rvert^2`$, $`C = \sum_{i<j} \lvert \partial_i N \times \partial_j N\rvert^2 = I_4`$, and normalized conformal integral $`J = \int C/4`$ (so $`J_4 = 4J`$ in Paper XLIX notation). Each of the four sealed packages (**178–181**) also analyzes explicitly specified auxiliary problems—$`S^3`$-lift connection variations, discrete rotor-graph Hamiltonians, planar bond chains, 4D compact lattice measures, higher-target ($`\mathbb{CP}^2`$, $`SU(3)/T^2`$) normal Jacobi operators, prescribed periodic cell backgrounds, and 4D Euclidean heat-trace coefficients—whose exact definitions are preserved verbatim in `PAPER_L_PRIMARY_INPUTS.zip`.

Throughout this monograph:
- **Tier I (Continuum Theorems):** Analytical theorems proved from the unmodified action and the explicitly stated mathematical inputs, with complete hypotheses matching the sealed `RESULT.md`, `OPEN.md`, and `REJECTED.md` boundaries.
- **Tier II (Verified Certificates, Tables 1–8):** Every numeric token in every row and column of Tables 1–8 is sign-sensitively bound by `verify_paper_l.py` directly against `PAPER_L_PRIMARY_INPUTS.zip`, with strict outward-only rounding (`floor` on lower bounds, `ceil` on upper bounds) for certified bounds and brackets.
- **Tier III (Exclusions & `OPEN` Ledger, Section 6 & Table 9):** Every rejected reading, failed numerical test, and unclosed continuum problem across Packages 178–181 is documented explicitly with verified `packet_178..181/` archive provenance.

---

<a id="p178"></a>
## 2. Coarse-Grained 2-Forms, Constrained Fundamental Groups, 4D Infima, and Rotor Dimers (Package 178)

### Tier I — Exact Continuum Results

**Theorem 2.1 (Coarse-Grained Area 2-Form Rank Dichotomy, Cartan Kernel, and Non-Autonomous Principal Symbol).**
*Let $`\Omega`$ be the oriented area 2-form on unit $`S^2`$ and $`\omega = N^*\Omega`$ its pullback under a smooth map $`N : M^4 \to S^2`$:*
1. *(Pointwise degeneracy, cohomological invariance of convolution, and full-cell average obstruction.) Since $`\dim S^2 = 2`$, $`d\omega = 0`$ and $`\omega \wedge \omega \equiv 0`$ pointwise everywhere. On $`T^4`$, convolution $`K * \omega`$ with any normalized scalar kernel $`K`$ commutes with $`d`$ and preserves the de Rham class ($`[K * \omega] = [\omega]`$), giving $`\int_{T^4} (K*\omega)\wedge(K*\omega) = 0`$. Consequently, the constant full torus-cell average has identically zero Pfaffian (rank $`\le 2`$ everywhere), even in sectors with nontrivial 2-cycle degree.*
2. *(Explicit finite-window rank-4 realization on $`T^4`$ and on local Cauchy solutions.) On $`2\pi`$-periodic $`T^4`$ with $`\varphi = \varepsilon(\sin x_1 + \sin x_3)`$, $`z = \varepsilon(\sin x_2 + \sin(x_1 + x_4))`$ ($`\varepsilon = 1/10`$), heat-kernel convolution $`K_t * \omega`$ at the origin satisfies*

```math
\mathrm{Pf}(K_t * \omega)(0) = \varepsilon^4 e^{-5t}\bigl(1 - \cosh(2t)\bigr) < 0 \qquad (t > 0),
```

   *attaining full rank $`4`$ in an open $`L^1`$ neighborhood of every finite window $`t \in (0, \infty)`$ (degenerating only as $`t \downarrow 0`$ or $`t \to \infty`$). On $`T^3`$ with Cauchy data $`\varphi = \varepsilon(\sin x + \sin z)`$, $`u = \varepsilon\sin y`$, $`\varphi_t = 0`$, $`u_t = \varepsilon\cos x`$ at small $`\varepsilon > 0`$, Cauchy–Kovalevskaya yields a local analytic solution on $`T^3 \times (-\delta, \delta)`$ whose spatial heat window of width $`t_0 > 0`$ has center Pfaffian $`-\frac{1}{2}\varepsilon^4 e^{-2t_0}(1 - e^{-2t_0})^2 < 0`$, preserved by narrow smooth temporal averaging.*
3. *(Cartan area-preserving kernel and microscopic principal-symbol non-uniqueness.) For any first variation $`\xi`$, $`\delta\bar{\omega} = d\,K*(\Omega_N(\xi, \partial_\mu N)\,dx^\mu)`$, so every area-preserving target flow $`\xi = X(N)`$ lies in $`\ker(\delta\bar{\omega})`$. In an orthonormal target frame with $`2 \times 4`$ jet $`U`$, $`S = I_2 + U\eta U^{\mathsf{T}} > 0`$, $`D = \det S > 0`$, and $`A = U\eta k`$, the two normalized characteristic principal symbols of $`\mathcal{L}_\alpha`$ are proportional to $`k^{\mathsf{T}}\eta k - A^{\mathsf{T}}S^{-1}A`$ and $`k^{\mathsf{T}}\eta k - \theta A^{\mathsf{T}}S^{-1}A`$ ($`\theta = (1 + 2\alpha\sqrt{D})^{-1}`$). Replacing the Cauchy data above by $`(\varphi, u) \mapsto (\lambda\varphi, u/\lambda)`$ together with scaling both time derivatives $`(\varphi_t, u_t) \mapsto (\lambda\varphi_t, u_t/\lambda)`$ (taking $`\lambda \in \{1, 2\}`$ at sufficiently small $`\varepsilon > 0`$ so both maps remain inside the coordinate chart) preserves all six components of $`\omega`$ pointwise across the entire initial slice (and hence all spatial convolutions of every width), yet at the center of the initial slice shifts both squared phase speeds along $`(dx - dz)/\sqrt{2}`$ to $`1/(1 + \varepsilon^2/\lambda^2)`$ and $`1/(1 + \theta\varepsilon^2/\lambda^2)`$ ($`D = 1 + 2\lambda^2\varepsilon^2`$). Similarly, null waves $`N = C(l\cdot x)`$ ($`l^{\mathsf{T}}\eta l = 0`$) have $`D \equiv 1`$ and $`\omega \equiv 0`$ yet carry nonzero $`\lvert C'\rvert^2(l^{\mathsf{T}}\eta k)^2`$ in both symbols. Instantaneous $`\bar{\omega}`$ data therefore do not determine an autonomous operator or dispersion for $`\delta\bar{\omega}`$.*

**Theorem 2.2 (Order Classification of Spatial $`2\pi`$ Rotations and Exchanges in Constrained Spaces).**
*In the pointed smooth mapping space $`\Omega^3 S^2`$ (whose components each have $`\pi_1 \cong \pi_4(S^2) = \mathbb{Z}_2`$):*
1. *(Free mapping space and spatial $`SO(3)`$-invariant constraints.) A spatial $`2\pi`$ rotation represents $`H \bmod 2`$ in $`\pi_4(S^2) = \mathbb{Z}_2`$ (order $`1`$ in $`H = 0`$ by rotating a null-homotopy; order $`2`$ in $`H = 1`$ via the Hopf lift $`g : S^3 \to S^3`$ and the $`J`$-homomorphism of $`\pi_1(SO(3))`$). In any constrained subspace $`K`$ invariant under all spatial $`SO(3)`$ rotations, the loop order divides $`2`$ because the $`4\pi`$ null-disk in $`SO(3)`$ maps continuously into $`K`$; infinite order of pure spatial rotation is therefore incompatible with full spatial $`SO(3)`$ invariance.*
2. *(Realized constraint classes and insufficiency of $`Q \neq 0`$.) Explicit compact $`H = 0`$ families realize distinct orders: (a) a non-coplanar three-bump oriented frame has $`SO(3)`$ orbit (order $`2`$), whereas restricting rotations to a fixed axis yields $`S^1`$ (order $`\infty`$), and an axisymmetric single bump has $`S^2`$ orbit (order $`1`$); (b) exchanging two identical separated spherical caps of fixed radius has configuration space retracting onto $`\mathbb{RP}^2`$ (order $`2`$), whereas constraining their centers to a plane restricts to $`\mathbb{RP}^1`$ (order $`\infty`$), and allowing amplitude annihilation trivializes exchange; (c) imposing $`Q = \int \lvert N - e\rvert^2\,dx = \mathrm{const} > 0`$ alone does not select the loop order, since adding a rotation-invariant axial cap outside the support, contracting the rotated map to vacuum, and rescaling $`x`$ by $`(Q_0/Q_{\mathrm{cur}})^{1/3}`$ null-homotopes the $`2\pi`$ loop inside fixed $`Q > 0`$ (order $`1`$), while the three-bump frame orbit at the same constant $`Q`$ has order $`2`$. For an oriented framed regular-value preimage $`\Gamma`$, $`H = \sum_i \mathrm{sl}_i + 2\sum_{i<j}\mathrm{lk}_{ij}`$, so nonzero self-linking on a connected $`\Gamma`$ excludes $`H = 0`$, while multi-component links allow cancellation.*

**Theorem 2.3 (4D Euclidean Infimum Law, Joint Radial–Target Upper Certificate, Flat-Torus $`\Theta(\alpha)`$ Law, and Dimer Scalar-Sector Invariance).**
1. *(Exact 4D Euclidean infimum on $`\mathbb{R}^4`$ and round $`S^4`$.) Let $`J[N] = \frac{1}{4}\int I_4`$ and $`j_* = \inf J > 0`$ over the nontrivial class of $`\pi_4(S^2) = \mathbb{Z}_2`$ on round $`S^4`$ (equivalently compactly supported maps on $`\mathbb{R}^4`$). Scale dilation $`N_\lambda(x) = N(x/\lambda)`$ gives $`0 < (1 + 2\alpha)S_\alpha[N_\lambda] - 4\alpha J[N] \le (\frac{1}{2} + \alpha)\lambda^2 \int T`$, proving*

```math
\inf S_\alpha = \frac{4\alpha}{1 + 2\alpha}\,j_*, \qquad \lim_{\alpha \downarrow 0}\frac{\inf S_\alpha}{\alpha} = 4 j_* > 0,
```

   *with no smooth minimizer for $`S_\alpha`$ for any $`\alpha \ge 0`$ (including $`\alpha = 0`$, where $`\inf S_0 = 0`$ is likewise unattained), and for every fixed $`\alpha > 0`$ every minimizing sequence satisfies $`\int \lvert dN\rvert^2 = \int T \to 0`$ (whereas at $`\alpha = 0`$ separately supported rank-1 perturbations can keep $`S_0 \to 0`$ without forcing $`\int T \to 0`$). For any positive target-height Jacobian $`g(h)`$ of unit mean on $`[-1, 1]`$, optimizing the radial profile $`f(s)`$ of the suspended Hopf map $`q = \cos f + \sin f\,H(y)`$ yields the exact continuum upper bound*

```math
U(g) = 128\pi^2 \int_0^\pi \sin^3 f\,\sqrt{A(f) B(f)}\,df, \qquad A(f) = \langle w^2 g(h)^2\rangle_w, \quad B(f) = \langle (1 - w^2)g(h)^2\rangle_w,
```

   *which is strictly below the fixed $`f`$ bound whenever $`g`$ is nonconstant (by Abel inversion of $`3T = 2zT'`$). Rational Cauchy integration on 256 subintervals with quartic $`g`$ ($`1024(c_1,\dots,c_4) = (-311, 136, -84, 40)`$) and $`\pi < 355/113`$ certifies $`j_* \le 39041812068861123/49878906250000 < 782.732`$ (and linear $`g = 1 - 5h/16`$ already certifies $`j_* < 783.870`$).*
2. *(Two-sided $`\Theta(\alpha)`$ bound on fixed flat $`T^4`$.) On any fixed flat 4-torus $`T^4`$ (with probability volume normalization), there exists $`\varepsilon_T > 0`$ such that $`\|dN\|_2 + \|\lvert\wedge^2 dN\rvert\|_2 < \varepsilon_T`$ implies $`N \simeq \mathrm{const}`$ via $`SO(3)`$ Coulomb-gauge continuation controlling the harmonic average $`\lvert\langle a\rangle\rvert`$. In any non-contractible homotopy class on $`T^4`$,*

```math
\inf_{T^4} S_\alpha \ge \frac{\lvert T^4\rvert \varepsilon_T^2\,\alpha}{2(1 + 2\alpha)},
```

   *which combined with localized spherical insertion yields the two-sided order law $`\inf_{T^4} S_\alpha = \Theta(\alpha)`$ as $`\alpha \downarrow 0`$ in the localized $`\pi_4`$ sector.*
3. *(Rotor-dimer exact scalar-sector invariance and observable dichotomy.) For the specified symmetric spectral ordering of two coupled $`S^2`$ rotors with bond vector $`v = g[m - (m\cdot n)n]`$, $`A = 1 + \lvert v\rvert^2`$, $`C = A I - v v^{\mathsf{T}}`$ (full $`I_4`$) vs $`C = I`$ (truncated), and symbol $`h(A, t) = \sqrt{t(A - D)} + F_\alpha(D) - F_\alpha(1)`$: on the joint scalar subspace depending only on $`n \cdot m`$, $`\nabla_n \psi \parallel v`$, where $`C^{-1}`$ acts identically. Consequently, the restrictions of the full and truncated $`I_4`$ operators to the joint scalar subspace coincide identically; membership of the ground state in the scalar sector (giving identical $`E_0`$) and lowering of the first excited gap under full $`I_4`$ are verified across the specified finite bases ($`L = 1\text{--}4`$, Table 2). Commuting sign observables satisfy $`\lvert C_{\mathrm{sign}}\rvert \le 2`$ universally and vanish identically (`0`) on every separately even scalar state, whereas $`\pi`$-rotations ($`E(\cos\theta) = \sum_l p_l \frac{\sin((2l+1)\theta)}{(2l+1)\sin\theta}`$) and zonal projectors $`1 - 2\lvert Y_{20}^{(a)}\rangle\langle Y_{20}^{(a)}\rvert`$ ($`E(x) = 1 - \frac{4}{5}p_2 + \frac{4}{5}p_2 P_2(x)^2`$) can exceed $`2`$ within a single dimer; two independent dimers factorize across pairs.*

### Tier II — Primary-Verified Data Tables (Package 178)

#### Table 1. Package 178: Coarse-Grained 2-Form Pfaffian, 4D Continuum Upper Bounds, and V100 Grid-Refinement Failure

| Benchmark / Case | Parameters | Primary Metric A | Primary Metric B | Control / Outward Bound |
|---|---|---|---|---|
| Coarse heat window (`n = 32`, isotropic) | $`t = 0.125`$, weights `[1, 1, 1, 1]` | $`\mathrm{Pf}(0) = -1.68142207\times 10^{-6}`$ | $`\min/\max\,\mathrm{Pf} = \pm 1.3521363\times 10^{-5}`$ | closure err `4.42e-17` |
| Coarse heat window (`n = 32`, isotropic) | $`t = 0.25`$, weights `[1, 1, 1, 1]` | $`\mathrm{Pf}(0) = -3.65654512\times 10^{-6}`$ | $`\min/\max\,\mathrm{Pf} = \pm 1.4929630\times 10^{-5}`$ | closure err `3.10e-17` |
| Coarse heat window (`n = 32`, anisotropic) | $`t = 0.25`$, weights `[1.5, 0.75, 1, 1.25]` | $`\mathrm{Pf}(0) = -6.57527285\times 10^{-6}`$ | $`\min/\max\,\mathrm{Pf} = \pm 1.8348366\times 10^{-5}`$ | closure err `2.26e-17` |
| Continuous $`U(g)`$ quadrature (`n = 128`) | $`g`$ from Paper XLIX (`176.2`) | radial `794.0396600478`, target `790.2295416795` | joint `787.7337449500` | strict decrease proved |
| Rational upper certificate (`linear`) | $`g = 1 - 5h/16`$, `64` intervals | num `9774639323630147`, den `12469726562500` | $`j_* \le 783.869581`$ | outward ceil `783.870` |
| Rational upper certificate (`quartic`) | `64` vs `256` intervals | `64`: $`j_* \le 782.732523`$ | `256`: $`j_* \le 782.731921`$ | outward ceil `782.732` |
| 4D V100 descent step test (`32⁴/4 -> 40⁴/4`) | limit `256`, $`J_4`$ vs $`\alpha = 0.001, 1.0`$ | $`J_4`$: `713.9510` $`\to`$ `416.2632` (rel `0.41695834`) | $`\alpha = 0.001`$: `222.2035` $`\to`$ `247.5822` (rel `0.11421388`) | $`\alpha = 1.0`$: rel `0.26380282` (`> 5%` fail) |
| 4D V100 descent width test (`32⁴/4 -> 40⁴/5`) | fixed $`h = 0.125`$, $`J_4`$ vs $`\alpha = 0.001, 1.0`$ | $`J_4`$: rel `0` | $`\alpha = 0.001`$: rel `2.2791129e-05` | $`\alpha = 1.0`$: rel `2.6005212e-09` (`< 5%` pass) |

#### Table 2. Package 178: Rotor-Dimer Spectrum ($`L = 4`$, Quadrature Order `9`) and Four-Axis Correlator Certificates

| Case (`L = 4`) | Parameters ($`g, \alpha`$, full $`I_4`$) | Ground $`E_0`$ & Gap | $`\pi`$-Rotation Interval (Outward) | Zonal Projector Interval (Outward) |
|---|---|---|---|---|
| Dimer truncated | $`g = 0.25`$, $`\alpha = 0.01`$, `full=False` | $`E_0 = 0.040835974`$, gap `0.748573255` | `[2.0000500, 2.0000505]` | `[2.0000317, 2.0000321]` (`sign = 0`) |
| Dimer full $`I_4`$ | $`g = 0.25`$, $`\alpha = 0.01`$, `full=True` | $`E_0 = 0.040835974`$, gap `0.736908507` | `[2.0000500, 2.0000505]` | `[2.0000317, 2.0000321]` (`sign = 0`) |
| Dimer truncated | $`g = 0.25`$, $`\alpha = 0.1`$, `full=False` | $`E_0 = 0.040922152`$, gap `0.761953705` | `[2.0000474, 2.0000479]` | `[2.0000301, 2.0000304]` (`sign = 0`) |
| Dimer full $`I_4`$ | $`g = 0.25`$, $`\alpha = 0.1`$, `full=True` | $`E_0 = 0.040922152`$, gap `0.750029518` | `[2.0000474, 2.0000479]` | `[2.0000301, 2.0000304]` (`sign = 0`) |
| Dimer truncated | $`g = 0.5`$, $`\alpha = 0.01`$, `full=False` | $`E_0 = 0.154561292`$, gap `0.788677865` | `[2.0006757, 2.0006912]` | `[2.0004340, 2.0004379]` (`sign = 0`) |
| Dimer full $`I_4`$ | $`g = 0.5`$, $`\alpha = 0.01`$, `full=True` | $`E_0 = 0.154561292`$, gap `0.746164929` | `[2.0006757, 2.0006912]` | `[2.0004340, 2.0004379]` (`sign = 0`) |
| Dimer truncated | $`g = 0.5`$, $`\alpha = 0.1`$, `full=False` | $`E_0 = 0.155806442`$, gap `0.799629926` | `[2.0006463, 2.0006606]` | `[2.0004149, 2.0004186]` (`sign = 0`) |
| Dimer full $`I_4`$ | $`g = 0.5`$, $`\alpha = 0.1`$, `full=True` | $`E_0 = 0.155806442`$, gap `0.756190373` | `[2.0006463, 2.0006606]` | `[2.0004149, 2.0004186]` (`sign = 0`) |

---

<a id="p179"></a>
## 3. $`S^3`$ Connection Variations, Spatial Parity, Two-Sided $`\pi_4(S^2)`$ Gap Bracket, and Connected 4-Rotors (Package 179)

### Tier I — Exact Continuum Results

**Theorem 3.1 (Direct Variation of All 16 $`S^3`$-Bundle Connection Coefficients and Stabilizer Hierarchy).**
*Consider the $`S^3`$ lift $`z_0`$ evolving along a vertical fiber orbit with speed $`\omega`$ ($`b = 1 - \kappa\omega^2 \in (0, 1]`$), horizontal/vertical metric weights $`(\lambda_1^2, \lambda_1^2, \kappa)`$ with $`\lambda_1 \neq 0`$ and $`\kappa \ge 0`$, and real connection variations $`(A^1_\mu, A^2_\mu, A^3_\mu, C_\mu)`$ ($`\mu = 0, 1, 2, 3`$, $`v_\mu = \lambda_1 A^3_\mu - \lambda_2 C_\mu`$). Set $`f = F_\alpha'(b)`$, $`\theta = (1 + 2\alpha\sqrt{b})^{-1}`$, $`m = \lambda_1^2 > 0`$, $`n = \kappa(\lambda_1^2 + \lambda_2^2)`$, and $`u = 1 + \theta(1 - b)/b = 1 + (1 - b)/[b(1 + 2\alpha\sqrt{b})]`$:*
1. *(Exact gradient and 16-component Hessian spectrum.) The first variation of $`\mathcal{L}_\alpha`$ is $`\delta\mathcal{L}_\alpha = -2\kappa\omega f v_0`$, which vanishes iff $`\kappa = 0`$ or $`b = 1`$ (hence the uniform $`b < 1`$ background at $`\kappa > 0`$ is not stationary under free variation of all connections, and flipping the sign of $`\omega = \pm\sqrt{(1-b)/\kappa}`$ flips the linear term). In the orthonormal connection basis $`(A^1, A^2, (\lambda_1 A^3 - \lambda_2 C)/\sqrt{\lambda_1^2 + \lambda_2^2}, (\lambda_2 A^3 + \lambda_1 C)/\sqrt{\lambda_1^2 + \lambda_2^2})`$, the second differential is exactly diagonal with eigenvalues*

```math
\mu = 0 : \bigl(2fm,\; 2fm,\; 2fnu,\; 0\bigr), \qquad \mu = 1, 2, 3 : \bigl(-2fbm,\; -2fbm,\; -2fn,\; 0\bigr).
```

   *Thus the Hessian has rank $`12`$ (signature $`(3, 9, 4)`$) whenever $`\kappa > 0`$ and rank $`8`$ (signature $`(2, 6, 8)`$) at $`\kappa = 0`$ (where only $`b = 1`$ is admissible). Among all nonzero spectral ratios, $`\alpha`$ enters solely through $`u`$ ($`\partial u/\partial\alpha < 0`$ for $`0 < b < 1`$); all nonzero ratios are simultaneously $`\alpha`$-independent iff $`b = 1`$ on the admissible domain.*
2. *(Point vs parameterized-trajectory stabilizers.) At a fixed point of round $`S^3`$, the stabilizer $`SO(3)`$ preserves all Gram minors of $`h`$ when $`\kappa = 1`$, whereas for $`\kappa \neq 1`$ the first two Gram minors distinguish vertical from horizontal jets and the common tangent-form stabilizer reduces to $`S(O(2) \times O(1)) \subset SO(3)`$ (while the third minor alone remains $`SO(3)`$-invariant). Along a parameterized nonconstant trajectory ($`\omega \neq 0`$), the trajectory stabilizer inside $`SO(4)`$ fixes two independent vectors in its real plane and reduces to $`SO(2)`$ for every $`\kappa`$.*

**Theorem 3.2 (Spatial Parity Involution Dichotomy on First-Jet $`S^3`$ Invariants).**
*Under spatial reflection $`P : (t, \mathbf{x}) \mapsto (t, -\mathbf{x})`$, connection 1-forms transform as $`(A_0, \mathbf{A}) \mapsto (A_0, -\mathbf{A})`$ at $`Px`$, $`D'(x) = D(Px)`$ is $`P`$-even, while the real vertical form $`\beta = -i z^\dagger dz`$ has slice integral $`\int \beta \wedge d\beta = \pm 4\pi^2 \deg z`$ (when $`z`$ extends smoothly to $`S^3`$) that changes sign under $`P`$ (whereas $`-i z^\dagger \sigma^a dz = \omega^a - i\partial N^a/2`$ is generically complex). For densities invariant under the proper orthochronous Lorentz group $`SO^+ = SO^+(1, 3)`$ built from first $`S^3`$ jets $`u^1, u^2, u^3`$ (Gram matrix $`G_{ij} = u^i \cdot_\eta u^j`$, dual pseudovector $`J = *(u^1 \wedge u^2 \wedge u^3)`$, $`J^2 = -\det G`$):*
1. *(Algebraic / semi-algebraic no-go.) Every global polynomial, analytic, or globally smooth semi-algebraic (Nash) $`SO^+`$-invariant first-jet density on $`S^3`$ has identically zero $`P`$-odd part, because on the open domain where $`\mathrm{span}(u^1, u^2, u^3)`$ is timelike, reflection across its spacelike normal fixes all three covectors while reversing spatial orientation and preserving time orientation.*
2. *(General smooth $`P`$-odd realization on $`S^3`$ vs $`S^2`$ obstruction.) On the open domain $`G > 0`$ (spacelike rank-3 jets, where $`J`$ is timelike), $`SO^+`$ preserves $`\mathrm{sgn}(J^0)`$ while $`P`$ flips it, splitting each fixed $`G`$ locus into two $`SO^+`$-orbits. Every globally smooth $`P`$-odd $`SO^+`$-invariant has the form $`\mathrm{sgn}(J^0) f(z, G)`$ supported on $`G > 0`$ and flat on $`\partial\{G > 0\}`$; explicitly, $`\mathrm{sgn}(J^0)\exp(-1/\det G)`$ on $`G > 0`$ (zero elsewhere) is globally smooth and non-vanishing. On the base target $`S^2`$ (rank $`\le 2`$), even this smooth $`P`$-odd mechanism vanishes identically.*

**Theorem 3.3 (Explicit Two-Sided Continuum Bracket for $`j_*`$ on Round $`S^4`$ and Target-Shear Non-Compactness).**
1. *(Explicit analytical continuum lower bound on round unit $`S^4`$.) Using probability norms on round unit $`S^4`$ ($`\lvert S^4\rvert = 8\pi^2/3`$), the Weitzenböck identity $`\|\nabla a\|_2^2 + 3\|a\|_2^2 = \|da\|_2^2`$, sharp spherical Sobolev inequality $`\|a\|_4^2 \le \frac{1}{2}\|\nabla a\|_2^2 + \|a\|_2^2 \le \frac{1}{2}\|da\|_2^2`$, Kato's inequality, algebraic bracket estimate $`\sum_{i<j}\lvert a_i \times a_j\rvert^2 \le \lvert a\rvert^4/3`$, and complex interpolation for $`L = d^* G_2`$ ($`\|L\|_{2\to 4} \le 1/\sqrt{2}`$) establish open-and-closed $`SO(3)`$ Coulomb continuation along $`tA`$ ($`A_i = -N \times \partial_i N`$) up to $`X = \|a\|_4 \le 1`$ whenever $`\varepsilon = \sqrt{4J/\lvert S^4\rvert} < \sqrt{2} - 1/\sqrt{3}`$. Conformal-automorphism averaging then contracts $`N`$, proving the explicit continuum lower bound*

```math
j_* \ge \frac{\lvert S^4\rvert}{4}\left(\sqrt{2} - \frac{1}{\sqrt{3}}\right)^2 = \frac{2\pi^2}{3}\left(\sqrt{2} - \frac{1}{\sqrt{3}}\right)^2 > 4.60805.
```

2. *(Non-suspension twisted quaternionic upper certificate.) Parameterizing cylinder coordinates $`s = S(f, w) = t\log\tan(f/2) + x\sum_{i,j=0}^2 c_{ij} X^i Y^j`$ ($`x = \cos f, X = x^2, Y = w^2`$, $`T = \sin f\,S_f > 0`$) and twisting the quaternionic lift axis along each ray via $`q = \cos f + \sin f\,R_e(\chi)H(y)`$, $`\chi = \sin f\,x w \sum_{i,j=0}^1 d_{ij} X^i Y^j`$, preserves the generator class of $`\pi_4(S^2)`$ and yields, via Bernstein positivity bounds on $`T`$ and degree-12 polynomial majorization of $`1/T`$ with $`\pi < 355/113`$, the rigorous continuum upper bound (with smooth end-collar cutoff at $`\delta = 10^{-5}`$ giving an explicit smooth map with $`J < 781.980`$)*

```math
4.60805 < \frac{2\pi^2}{3}\left(\sqrt{2} - \frac{1}{\sqrt{3}}\right)^2 \le j_* \le 781.979338.
```

3. *(Loss of $`C^0`$ and $`W^{1,2}`$ compactness under area-preserving target shears.) Every smooth area-preserving shear $`T_k(h, \varphi) = (h, \varphi + kh)`$ is homotopic to the identity and leaves the area-squared measure $`I_4\,d\mathrm{vol}`$ pointwise invariant (hence preserves any center-and-scale normalization defined solely from $`I_4\,d\mathrm{vol}`$). Yet for any smooth minimizing sequence $`\{N_n\}`$, choosing sufficiently large $`k_n`$ forces $`\{T_{k_n} N_n\}`$ to have no uniformly convergent subsequence and satisfies $`\|d(T_{k_n} N_n)\|_2 > n`$.*

**Theorem 3.4 (Connected 4-Rotor Graphs $`C_4, K_4`$: Symmetric-Extension Ceiling $`\lvert C\rvert \le 2`$ and Full $`I_4`$ Ground-Energy Shift).**
*For the edge-assembled 4-rotor Hamiltonian $`H_G = \sum_i H_i^0 + \sum_{ij \in G}(H_{ij}^{\mathrm{pair}} - H_i^0 - H_j^0)`$ on $`G \in \{C_4, K_4\}`$:*
1. *(Basis-independent symmetric-extension bound.) For any state invariant under swapping two distinct neighbors of vertex $`1`$, the pair $`(1, 2)`$ admits a symmetric extension to a third vertex, so measurements $`b`$ and $`b'`$ can be evaluated simultaneously on commuting sites, forcing $`\lvert C\rvert \le 2`$ identically for every pair of dichotomic observables regardless of angular truncation $`L`$. This governs every pair in $`K_4`$ and every adjacent pair $`(1, 2)`$ in $`C_4`$ on graph-symmetric states, whereas the opposite pair $`(1, 3)`$ of $`C_4`$ has no equivalent swap partner.*
2. *(Full $`I_4`$ ground-state sensitivity and exact finite-basis certificates.) Because a general joint scalar on a connected 4-vertex graph depends on multiple inner products, $`\nabla_n\psi`$ need not stay parallel to a single bond vector $`v`$, so the dimer's scalar-sector protection no longer applies (without fixing the sign of the shift analytically). Across all tested finite-basis comparisons ($`L = 1\text{--}4`$, Table 4), full $`I_4`$ lowers the spectral gap (while at $`L = 1`$ the ground energy $`E_0`$ coincides across all 8 comparisons for $`C_4`$ and $`K_4`$, and at $`L = 2, 3, 4`$ both $`E_0`$ and the spectral gap are strictly lowered across all tested configurations). Exact integer/dyadic Cholesky-residual certificates at $`L = 4`$, quadrature order `10`, verify a unique ground state separated by a strict gap and prove that all 16 tested configurations—including the opposite pair `(1, 3)` of $`C_4`$—have strict upper bounds below $`2`$ for both $`\pi`$-rotations and zonal projectors.*

### Tier II — Primary-Verified Data Tables (Package 179)

#### Table 3. Package 179: 16-Component $`S^3`$ Connection Hessian Check and Certified Two-Sided $`\pi_4(S^2)`$ Bracket

| Benchmark / Case | Parameters | Primary Metric A | Primary Metric B | Control / Outward Bound |
|---|---|---|---|---|
| $`S^3`$ connection Hessian (`rank 8`) | $`\alpha = 0, b = 1, \kappa = 0, \omega = 3`$ | grad err `0`, Hess err `9.42e-09` | spectrum sig `(2, 6, 8)` | exact 4x4 determinant check |
| $`S^3`$ connection Hessian (`rank 12`) | $`\alpha = 0.1, b = 1, \kappa = 1, \omega = 0`$ | grad err `0`, Hess err `1.12e-08` | spectrum sig `(3, 9, 4)` | $`b = 1`$: ratios $`\alpha`$-independent |
| $`S^3`$ connection Hessian (`b < 1`) | $`\alpha = 1.0, b = 0.72, \kappa = 0.4, \omega = 0.83666003`$ | grad err `1.26e-09`, Hess err `6.65e-09` | nonzero linear variation | $`u(\alpha)`$ strictly decreasing |
| $`S^3`$ connection Hessian (`-omega`) | $`\alpha = 0.15, b = 0.55, \kappa = 1, \omega = -0.67082039`$ | grad err `2.86e-08`, Hess err `2.04e-07` | orientation flips linear sign | exact match to diagonal table |
| Analytical $`S^4`$ conformal lower bound | round unit $`S^4`$, $`\varepsilon_4 = \sqrt{\lvert S^4\rvert}(\sqrt{2}-1/\sqrt{3})`$ | exact `4.6080536258` | outward floor $`j_* \ge 4.608053`$ | strict $`j_* > 4.60805`$ |
| Non-suspension 4D upper (`trial`) | $`T \in [163/256, 987/1024]`$, degree `12` | GPU order `64`: `782.781029879` | outward ceil $`j_* \le 782.781175`$ | weaker than 178 (`rejected`) |
| Non-suspension 4D upper (`richer`) | $`T \in [2861/4096, 1011/1024]`$, degree `12` | GPU order `64`: `782.688773673` | outward ceil $`j_* \le 782.688910`$ | improves 178 (`782.731921`) |
| Twisted-axis 4D upper (`twist`) | $`T \in [2861/4096, 1011/1024]`$, degree `12` | GPU order `64`: `781.979204863` | outward ceil $`j_* \le 781.979338`$ | best strict upper certificate |

#### Table 4. Package 179: Connected 4-Rotor Graphs ($`C_4, K_4`$, $`L = 4`$, Order `10`, $`\alpha = 0.01`$) and Exact Dyadic Intervals

| Graph / Pair | Parameters ($`g, \alpha`$, full $`I_4`$) | Ground $`E_0`$ & Gap | Strict $`\pi`$-Rotation (Outward) | Strict Zonal & Sign Bound (Outward) |
|---|---|---|---|---|
| $`C_4`$ adj `(1,2)` | $`g = 0.25, \alpha = 0.01`$, `full=False` | $`E_0 = 0.163369960`$, gap `0.763339029` | `[1.9992097, 1.9997911]` | `[1.9993634, 1.9999449]`, sign `[-0.0000189, 0.0000189]` |
| $`C_4`$ opp `(1,3)` | $`g = 0.25, \alpha = 0.01`$, `full=False` | $`E_0 = 0.163369960`$, gap `0.763339029` | `[1.9993660, 1.9994044]` | `[1.9996734, 1.9997118]`, sign `[-0.0000189, 0.0000189]` |
| $`C_4`$ adj `(1,2)` | $`g = 0.25, \alpha = 0.01`$, `full=True` | $`E_0 = 0.163351980`$, gap `0.740002720` | `[1.9991880, 1.9997852]` | `[1.9993460, 1.9999432]`, sign `[-0.0000194, 0.0000194]` |
| $`C_4`$ opp `(1,3)` | $`g = 0.25, \alpha = 0.01`$, `full=True` | $`E_0 = 0.163351980`$, gap `0.740002720` | `[1.9993486, 1.9993878]` | `[1.9996645, 1.9997037]`, sign `[-0.0000194, 0.0000194]` |
| $`C_4`$ adj `(1,2)` | $`g = 0.5, \alpha = 0.01`$, `full=False` | $`E_0 = 0.619506708`$, gap `0.843920227` | `[1.9903841, 1.9971862]` | `[1.9922983, 1.9991004]`, sign `[-0.0000178, 0.0000178]` |
| $`C_4`$ opp `(1,3)` | $`g = 0.5, \alpha = 0.01`$, `full=False` | $`E_0 = 0.619506708`$, gap `0.843920227` | `[1.9923086, 1.9924219]` | `[1.9961205, 1.9962339]`, sign `[-0.0000178, 0.0000178]` |
| $`C_4`$ adj `(1,2)` | $`g = 0.5, \alpha = 0.01`$, `full=True` | $`E_0 = 0.618643270`$, gap `0.758572806` | `[1.9894333, 1.9969045]` | `[1.9915384, 1.9990096]`, sign `[-0.0000196, 0.0000196]` |
| $`C_4`$ opp `(1,3)` | $`g = 0.5, \alpha = 0.01`$, `full=True` | $`E_0 = 0.618643270`$, gap `0.758572806` | `[1.9915497, 1.9916646]` | `[1.9957425, 1.9958574]`, sign `[-0.0000196, 0.0000196]` |
| $`K_4`$ `(1,2)` | $`g = 0.25, \alpha = 0.01`$, `full=False` | $`E_0 = 0.245058645`$, gap `0.778090376` | `[1.9988974, 1.9994942]` | `[1.9992037, 1.9998005]`, sign `[-0.0000272, 0.0000272]` |
| $`K_4`$ `(1,2)` | $`g = 0.25, \alpha = 0.01`$, `full=True` | $`E_0 = 0.245005050`$, gap `0.743093145` | `[1.9988374, 1.9994659]` | `[1.9991606, 1.9997891]`, sign `[-0.0000284, 0.0000284]` |
| $`K_4`$ `(1,2)` | $`g = 0.5, \alpha = 0.01`$, `full=False` | $`E_0 = 0.929363941`$, gap `0.898420776` | `[1.9865732, 1.9934634]` | `[1.9903635, 1.9972536]`, sign `[-0.0000257, 0.0000257]` |
| $`K_4`$ `(1,2)` | $`g = 0.5, \alpha = 0.01`$, `full=True` | $`E_0 = 0.926827871`$, gap `0.770798503` | `[1.9840028, 1.9921626]` | `[1.9885405, 1.9967002]`, sign `[-0.0000295, 0.0000295]` |

---

<a id="p180"></a>
## 4. Rotating Elliptic Obstructions, Exact 1+1 Riemann Barrier, Planar-Chain Crossover, and Normal-Bundle Operators (Package 180)

### Tier I — Exact Continuum Results

**Theorem 4.1 (Rotating Exterior Routh Instability vs Gyroscopic Stability, and Core vs Light-Cylinder Loss of Ellipticity).**
*Consider rotating profiles asymptotic to the quiet vacuum pole $`e_3`$ with nonzero frequency $`\omega \neq 0`$ and Routh functional $`\int [F_\alpha(B - \omega^2 C(T)) - F_\alpha(1)]`$ ($`T = e_3 \times N`$ for internal rotation; $`T = \partial_\phi N`$ for spatial rotation):*
1. *(Infinite negative exterior Routh index vs real exterior gyroscopic spectrum.) On the exterior vacuum ($`2F_\alpha'(1) = 1`$), internal rotation gives quadratic form $`\int(\lvert\nabla u\rvert^2 - \omega^2\lvert u\rvert^2)`$ (negative on wide bumps of radius $`L \gg \lvert\omega\rvert^{-1}`$) and spatial rotation gives $`\int(\lvert\nabla u\rvert^2 - \omega^2\lvert\partial_\phi u\rvert^2)`$ (negative on high $`m`$ toroidal bumps supported in $`\rho > 1/\lvert\omega\rvert`$). Thus at every $`\omega \neq 0`$ the Routh functional has an infinite-dimensional negative exterior subspace and infimum $`-\infty`$ on compact $`H = 1`$ representatives (whenever one admissible compact map exists). By contrast, the linearized exterior gyroscopic operator $`M\ddot{u} + G\dot{u} + Ku = 0`$ has purely real frequencies*

```math
(\nu \pm \omega)^2 = \lvert\mathbf{k}\rvert^2 \quad (\text{internal}), \qquad (\nu - m\omega)^2 = k_\rho^2 + k_z^2 \quad (\text{spatial}),
```

   *strictly refuting identification of Routh negativity with linear temporal growth.*
2. *(Distinct stationary elliptic-type boundaries inside $`D > 0`$.) For spatial rotation along $`Y = \partial_t + \omega\partial_\phi`$, $`YN = 0`$ implies that **both** covariant characteristic metrics evaluate to the identical norm $`-1 + \omega^2\rho^2`$ on $`Y`$, so both stationary symbols change elliptic type on the exact cylinder $`\rho = 1/\lvert\omega\rvert`$ independently of $`\alpha`$ and map profile. For internal rotation, the first stationary symbol is elliptic on spatial covectors $`(0, \xi)`$ iff $`g_{00} = -1 + \omega^2\lvert e_3 \times N\rvert^2 < 0`$; hence whenever $`\lvert\omega\rvert > 1`$, every continuous regular $`H \neq 0`$ map must hit the equator and loses ellipticity of the first symbol on an open subset strictly inside the core even while $`D > 0`$, obstructing finite-box local Routh minimization.*

**Theorem 4.2 (Uniform Normalized Characteristic Cone Convergence and Exact 1+1 Riemann-Invariant Slope Barrier).**
1. *(Normalized vs unnormalized characteristic cones as $`\alpha\sqrt{D} \to 0`$.) For any regular jet ($`D > 0`$), the two characteristic quadratic forms $`g_1 = h - q`$ and $`g_2 = h - \theta q`$ ($`\theta = (1 + 2\alpha\sqrt{D})^{-1}`$) have ray cones nested inside the Minkowski cone $`\eta`$, coincide at $`\alpha = 0`$, and have no common real nonzero null covector whenever $`\alpha > 0`$ and $`D < 1`$. Normalized by minus their $`\xi_0^2`$ coefficient, the difference of quadratic-form coefficients vanishes uniformly as $`O(\alpha\sqrt{D})`$ (even along unbounded jets, ordered roots differing by $`O(\sqrt{\alpha\sqrt{D}})`$), whereas in unnormalized coordinates the temporal coefficient difference $`(1 - \theta)(1 - D)/D`$ can diverge as $`\alpha/\sqrt{D}`$ when $`D \downarrow 0`$ at fixed $`\alpha > 0`$.*
2. *(Exact 1+1 pure-root breakdown and positive $`\alpha`$ Riemann-invariant threshold.) On the 1+1 equatorial reduction:*
   - *At $`\alpha = 0`$, conformal coordinates yield exact smooth-data finite-time breakdown $`x_\sigma = 0, D = 0`$ for opposite-sign bumps of peak slope $`A > 1`$ (for the tested $`A = 1.12`$ bump, $`t_* \le 1.898247`$), while for $`A < 1`$ the exact global minimum is $`D_{\min} = [(1 - A^2)/(1 + A^2)]^2`$.*
   - *For every $`\alpha > 0`$, writing $`\phi_t = -w\cosh\theta`$, $`\phi_x = w\sinh\theta`$, $`s = \sqrt{1 - w^2}`$, and $`c(w)^2 = s^2(1 + 2\alpha s)/(1 + 2\alpha s^3)`$, the exact Riemann invariants $`r = A(w)e^\theta`$, $`l = A(w)e^{-\theta}`$ ($`A(w) = w\exp\int_0^w (1/c(z) - 1)\,dz/z`$) are transported along $`T \pm c X`$ and define the sharp critical slope*

```math
p_c(\alpha) = \frac{A(1)}{2} = \exp\!\left[-2\alpha \int_0^1 \frac{s\,ds}{(1 + 2\alpha s)\bigl(1 + \sqrt{(1 + 2\alpha s^3)/(1 + 2\alpha s)}\bigr)}\right] < 1 \qquad (\alpha > 0).
```

   *Whenever the geometric mean peak slope satisfies $`p < p_c(\alpha)`$, every smooth evolution obeys the grid-independent lower bound $`D \ge 1 - [A^{-1}(2p)]^2 > 0`$ (attained at peak intersection); whenever $`p > p_c(\alpha)`$, two peak-carrying characteristics cannot intersect in a regular jet.*

**Theorem 4.3 (Planar Bond-Chain Triple-Limit Non-Existence, Small $`\alpha`$ Peak Scaling, and 4D Lattice First $`\beta`$-Response).**
1. *(Absence of a joint $`(N, \alpha, \tau)`$ limit and small $`\alpha`$ peak asymptotics.) For the planar closed bond chain with $`c = \alpha/\beta = \alpha\tau`$, taking $`\beta \downarrow 0`$ at fixed $`c`$ yields a positive one-bond variance $`C(c)`$ with closure correction $`O(1/N)`$ for $`N > 2`$, satisfying $`C(0) = 3`$ ($`c \to 0`$), $`\lim_{c\to\infty} C(c) = 5/2`$, and $`C(1) = 2.61154596\ldots`$ (with linear slope $`C(c) = 3 - \frac{24}{5}c + O(c^2)`$ at $`c = 0`$ and exact pure-root curve $`C(\beta, 0) = 3 - \beta^2/(2 + \beta)^2`$). Consequently, no uniform triple limit exists even with $`\alpha > 0`$. On any fixed compact subset of $`u = \alpha^{1/3}\tau \in (0, \infty)`$,*

```math
\frac{dC}{d\log\tau} = \alpha^{2/3}\left(\frac{1}{2u^2} - \frac{24u}{5}\right) + O(\alpha), \qquad \tau_{\mathrm{peak}} \sim \left(\frac{5}{48\alpha}\right)^{1/3} \qquad (\alpha \downarrow 0),
```

   *holds uniformly; hence on any fixed compact window in $`(0, \infty)`$ containing $`u_* = (5/48)^{1/3} = 0.4705180\ldots`$ in its interior, there is a unique local maximum for all sufficiently small $`\alpha > 0`$.*
2. *(Perimeter-only first $`\beta`$-derivative of 4D lattice holonomies.) For all three compact 4D lattice measures (full sphere, pure $`I_4`$, and flag) with star cost $`0 \le e \le M`$ and self-adjoint Hilbert–Schmidt edge transfer operator $`K`$ ($`\lambda = \|K\| > 0`$), every non-self-approaching simple rectangle of even perimeter $`p`$ (side lengths and periodic complements $`\ge 4`$) obeys*

```math
\left\lvert \partial_\beta \log\langle W\rangle \right\rvert_{\beta=0} \le 5 M p \bigl(1 + \lambda^{-4}\bigr),
```

   *excluding any area-law coefficient in the first $`\beta`$-derivative at $`\beta = 0`$.*

**Theorem 4.4 (Normal-Bundle Jacobi Operator on $`\mathbb{CP}^2`$ and $`SU(3)/T^2`$, Flag Gap Cancellation, Kramer-Type Multiplicity, and Retraction Obstruction).**
*For the totally geodesic root-sphere embeddings $`S^2 \hookrightarrow \mathbb{CP}^2`$ (metric $`4\mathrm{Re}\langle dz_\perp, dz_\perp\rangle`$) and $`S^2 \hookrightarrow F_2 = SU(3)/T^2`$ (metric $`-6\mathrm{Re}\,\mathrm{tr}(XY)`$, inducing $`3\times`$ the unit round $`S^2`$ metric on the root sphere):*
1. *(Exact normal Jacobi operator, mixed sectional curvatures, and canonical block-rotation gap cancellation.) Along any critical root-sphere map with $`C^{\mu\nu} = D F_\alpha'(D) g^{\mu\nu}`$, the half second variation of the positive cost functional $`\int F_\alpha(D)`$ is $`\frac{1}{2}\delta^2 \int F_\alpha(D) = \int C^{\mu\nu}[\langle\nabla^\perp_\mu V, \nabla^\perp_\nu V\rangle - \langle R(V, X_\mu)X_\nu, V\rangle]`$ (with opposite overall sign for the Lagrangian $`\mathcal{L}_\alpha = -[F_\alpha(D) - F_\alpha(b)]`$: $`\frac{1}{2}\delta^2 \int \mathcal{L}_\alpha = -\frac{1}{2}\delta^2 \int F_\alpha(D)`$), with exact mixed sectional curvature $`\kappa = 1/4`$ in $`\mathbb{CP}^2`$ and $`\kappa = 1/48`$ in $`SU(3)/T^2`$. On a uniform geodesic of metric speed $`\lvert a\rvert`$ ($`b = 1 - a^2`$) generated by the root $`SU(2)`$ block, the co-rotating $`\mathbb{CP}^2`$ normal vector stays parallel with gap $`\lvert a\rvert/2`$, whereas in $`SU(3)/T^2`$ the block frame connection shift $`\mu = \lvert a\rvert/\sqrt{48}`$ equals the curvature gap identically, yielding*

```math
(\nu \pm \mu)^2 = b\lvert k\rvert^2 + \mu^2, \qquad \mu = \frac{\lvert a\rvert}{\sqrt{48}},
```

   *whose low-frequency branch is gapless and quadratic ($`\lvert\nu\rvert = b\lvert k\rvert^2/(2\mu) + O(\lvert k\rvert^4)`$ at $`a \neq 0`$), confirmed nonlinearly by exact $`D - b = O(\varepsilon^4)`$ (and $`D \equiv b`$ on pair `13`) vs $`D - b = a^2\sin^2\varepsilon`$ in $`\mathbb{CP}^2`$.*
2. *(Even complex multiplicity, single-isometry positivity, cohomology retraction no-go, and small $`\alpha`$ rank-3 volume collapse.) On static root-sphere maps in $`SU(3)/T^2`$, the anti-linear involution $`(v_1, v_2) \mapsto (-\bar{v}_2, \bar{v}_1)`$ (squaring to $`-1`$) commutes with the normal Jacobi operator and preserves Dirichlet boundary data, enforcing even complex multiplicity of every discrete static normal eigenvalue. Every single-isometry normal modulation $`fV`$ satisfies $`Q[fV] = \int C^{ij}\partial_i f\,\partial_j f\,\lvert V\rvert^2 \ge 0`$. Because $`H^2(F_2) = \mathrm{span}(x, y)`$ with $`x^2 + xy + y^2 = 0`$ has no nonzero element of square zero in $`H^4(F_2)`$, every continuous map $`f : F_2 \to S^2`$ has degree zero on every root sphere, excluding any continuous sector-preserving retraction $`F_2 \to S^2`$. Finally, any family with $`W \le C\sqrt{\alpha}`$ obeys, in core coordinates $`y = x/\sqrt{\alpha}`$,*

```math
\int I_6(y)\,dy \le C(1 + 2\alpha)\alpha, \qquad \int \sqrt{I_6(y)}\,dy \le C(1 + 2\alpha)\sqrt{\alpha},
```

   *so the horizontal rank-3 degree term vanishes as $`\alpha \downarrow 0`$.*

### Tier II — Primary-Verified Data Tables (Package 180)

#### Table 5. Package 180: 3D Rotating Descents ($`25^3`$), Exact 1+1 Riemann Barrier, and 2+1 V100 Scattering & Degree Loss

| Benchmark / Case | Parameters | Primary Metric A | Primary Metric B | Control / Residual |
|---|---|---|---|---|
| 3D internal rotation (`25^3`, $`\alpha = 0.003`$) | $`\omega = 0`$ vs `1.181946` ($`m = 2`$) | $`E = 21.617936`$, `21.477061` | $`\min D = 1`$, `1` | res `1.336983e-06`, `1.954016e-06` |
| 3D near-edge rotation (`25^3`, $`\alpha = 0.003`$) | internal `3.106829` vs spatial `3.666977` | $`E = 20.593270`$, `19.821464` | $`\min D = 7.573506\times 10^{-6}`$, `1.203708e-08` | res `1836.345`, `447.5337` (non-stationary) |
| 1+1 Riemann barrier ($`\alpha = 0, 0.003095`$) | peak slope $`p = 0.85`$ & $`p_c(\alpha)`$ | $`p_c = 1`$, `0.99845941` | $`D_{\mathrm{low}} = 0.02595419`$, `0.02548471` | $`N = 512`$: `0.02597147`, `0.02550222` |
| 1+1 Riemann barrier ($`\alpha = 0.03, 1.0`$) | sharp slope threshold $`p_c(\alpha)`$ | $`p_c(0.03) = 0.98562232`$ | $`p_c(1.0) = 0.78437199`$ | $`D_{\mathrm{low}}(0.03, 0.85) = 0.02169193`$ |
| 1+1 supercritical ($`p = 1.12`$, $`N = 512`$) | $`\alpha = 0`$ vs `0.003095`, $`dt = 0.000625`$ | pure-root $`t_* \le 1.898247`$ (outward ceil) | grid $`\min D = 0.00041315`$, `0.00040848` | grid time `2.575`, drift `8.817e-12`, `8.672e-12` |
| 2+1 moderate wave ($`A = 0.3, 720^2`$) | $`\alpha = 0`$, $`dt = 0.02, R = 20, T = 44`$ | back `0.0274338`, fwd `0.9672106` | $`\Delta P(5) = 0.1305068`$, $`\Delta P(7) = 0.1319341`$ | rel drift $`W`$: `1.638e-06` |
| 2+1 moderate wave ($`A = 0.3, 720^2`$) | $`\alpha = 0.003095`$, $`dt = 0.02, R = 20, T = 44`$ | back `0.0245852`, fwd `0.9708339` | $`\Delta P(5) = 0.1251312`$, $`\Delta P(7) = 0.1275629`$ | rel drift $`W`$: `1.638e-06` |
| 2+1 strong wave ($`A = 0.95, 720^2`$) | $`\alpha = 0`$ vs `0.003095`, $`dt = 0.01`$ | first degree fail `t = 16`, `16` | $`\min D`$ pre-fail `0.234017`, `0.204589` | full $`\min D`$: `0.0291436`, `0.0017498` |

#### Table 6. Package 180: Planar-Chain Crossover & Peak Scaling, Long 4D MC ($`L = 12`$), and Normal-Bundle Pivots & Flag Descent

| Benchmark / Case | Parameters | Primary Metric A | Primary Metric B | Control / Outward Bracket |
|---|---|---|---|---|
| Planar-chain crossover $`C(c)`$ (`96` nodes) | $`c = \alpha\tau = 0, 0.01, 0.1, 1, 10, 10^{4}`$ | `3.000000`, `2.958616`, `2.798296` | `2.611546`, `2.533634`, `2.500986` | continuum $`3 \to 5/2`$ |
| Small $`\alpha`$ peak scaling (`96` nodes) | $`\alpha = 10^{-4}, 10^{-6}, 10^{-8}, 10^{-10}`$ | $`\tau = 9.7447, 46.5761, 217.9004, 1013.2015`$ | $`\alpha^{1/3}\tau = 0.4523071, 0.4657605, 0.4694522, 0.4702865`$ | exact limit `0.4705180` |
| Long 4D MC (`L = 12`, `512` warm) | `sphere` $`\beta = 0.5`$ & `I4` $`\beta = 0.5`$ | `sphere` $`M^2`$: `0.269478` / `0.268615` | `sphere` Creutz `2x2` `0.003730`, `3x3` `0.000297` | `I4` $`M^2`$: `0.619878` / `0.621745` |
| Long 4D MC (`L = 12`, `512` warm) | `flag` $`\beta = 0.8`$ (hot / cold) | $`M^2`$: `0.000355` / `0.000335` | Creutz `2x2` `0.230612`, `3x3` `0.118116` | transition order `OPEN` |
| Normal Cholesky edge ($`\mathbb{CP}^2, H = 1`$) | $`n = 25, 33`$ (`box = 7`) & $`n = 25`$ (`box = 9`) | `25/7`: `[8.732666, 8.734742]` | `33/7`: `[6.580688, 6.582764]` | `25/9`: `[9.714233, 9.716309]` (outward) |
| Normal Cholesky edge (`flag`, $`H = 1, 2`$) | $`n = 25`$, `box = 7` vs `box = 9` (`H = 1`) | `H=1, 7`: `[11.287231, 11.289307]` | `H=2, 7`: `[12.696289, 12.698365]` | `H=1, 9`: `[7.836181, 7.838257]` (outward) |
| Resolvent-log 3D flag descent (`21^3`, $`H = 1`$) | `box = 7` vs `box = 9`, `70` steps (`amp = 0, 0.065`) | `box 7`: `27.46233` vs `27.78271` (`+0.32038`) | `box 9`: `49.27276` vs `49.09610` (`-0.17666`) | embedded floor `22.978674` |
| Resolvent-log 3D flag descent (`21^3`, $`H = 2`$) | `box = 7` vs `box = 9`, `70` steps (`amp = 0, 0.065`) | `box 7`: `47.84772` vs `47.97208` (`+0.12436`) | `box 9`: `52.27354` vs `51.51804` (`-0.75550`) | embedded floor `38.645370` |

---

<a id="p181"></a>
## 5. Co-Rotating Obstruction, Prescribed-Cell Bloch Reversal, Riesz & Octahedral $`H = 4`$ Saddle, and Inhomogeneous $`a_2`$ (Package 181)

### Tier I — Exact Continuum Results

**Theorem 5.1 (Co-Rotating Periodic Stationarity Obstruction and Static-Homogenization vs Full-Bloch Sign Reversal).**
1. *(Exact integral obstruction to co-rotating periodic stationary maps.) In angular coordinates $`(u, \omega t + \varphi)`$ ($`h = \cos^2 u > 0`$, $`B = 1 - \omega^2 h`$, $`g = \nabla u`$, $`p = \nabla\varphi`$), any smooth co-rotating stationary solution with single-valued periodic $`\varphi`$ on any flat spatial torus $`T^3`$ satisfies the two exact integral identities*

```math
\int_{T^3} 2 F_\alpha'(D)\,h\bigl(\lvert p\rvert^2 + \lvert g \times p\rvert^2\bigr)\,dx = 0, \qquad \int_{T^3} F_\alpha'(D)\bigl[2 B \lvert g\rvert^2 + \omega^2(1 + \lvert g\rvert^2)\,u\sin(2u)\bigr]\,dx = 0,
```

   *forcing $`p \equiv 0`$ and (for $`\lvert u\rvert < \pi/2`$, $`\omega \neq 0`$) $`u \equiv 0`$ without any small-derivative assumption. The same conclusion holds for 2-periodic slabs invariant along the third axis and for uniformly $`C^1`$-bounded solutions in an open third direction via smooth cutoff testing.*
2. *(Exact static homogenized cell operator vs full wave Bloch dispersion.) On a prescribed periodic modulation $`u`$ of amplitude $`A`$ with uniformly elliptic static blocks $`T_\varphi = c h[(1 + \lvert g\rvert^2)I - gg^{\mathsf{T}}]`$ and $`T_u = c B I + 4F_\alpha''(D)B^2 gg^{\mathsf{T}}`$ ($`0 < m \le T \le M`$, $`\lambda = (m + M)/2`$, $`U = T/\lambda - I`$, zero-mean gradient projection $`P(k) = kk^{\mathsf{T}}/\lvert k\rvert^2`$), the homogenized static tensor admits the convergent Neumann series*

```math
C = \langle T\rangle - \lambda\bigl\langle U(I + PU)^{-1} P U\bigr\rangle, \qquad \|PU\| \le \frac{M - m}{M + m} < 1,
```

   *whose $`O(A^2)`$ axial-minus-planar anisotropy on a hexagonal cell ($`G = k^2 A^2\mathrm{diag}(1, 1, 0)/12`$) is strictly positive in both polarizations ($`+c_b k^2 A^2/12`$ and $`+c_b b\theta k^2 A^2/12`$; exact isotropy on a cubic cell). However, in the full angular wave Hessian, the gyroscopic coupling $`\varphi_t S\eta`$ mixes the latitudinal $`q = 0`$ mode with phase satellites at reciprocal lattice vectors $`\lvert G\rvert = k`$; for a simple level at $`q = 0`$ with fixed nonzero detuning from all folded levels (in particular $`d_0 = c k^2 - m_0\omega^2 \neq 0`$, excluding higher-shell resonances such as $`\lvert G\rvert = \sqrt{3}\,k`$ on the hexagonal lattice), the exact $`O(A^2)`$ directional curvature coefficients of $`\Omega^2(q)`$ are (up to isotropic terms)*

```math
\text{latitudinal } u : -\left[b\theta + \frac{\omega^4}{c}\,\frac{(l d_0 + 2cd)^2}{d_0^3}\right] G_{ij} + O(A^4), \qquad \text{phase } \varphi : -\frac{c}{m_0}\,G_{ij} + O(A^4),
```

   *where $`d = 2(c'\omega^2 - c) + c k^2`$ and $`l = c + 2bc'`$. Because $`d_0 < 0`$ at $`b = 0.36, k = 1`$, the satellite coupling reverses the sign of the latitudinal $`(q_z^2 - q_x^2)/(A^2 q^2)`$ anisotropy relative to static $`T_u`$ (`-3.301264` at $`\alpha = 0.1`$, `-2.209067` at $`\alpha = 0`$), while phase stays positive (`+0.03220859`, `+0.03000000`).*

**Theorem 5.2 (Three-Center Riesz Bounds, Sharp Uniform-Ball Floor, Lift-Density Gauge Non-Uniqueness, and Stereographic Complex Poles).**
1. *(Exact three-exponential form factor, sharp Riesz bracket, and universal positive-density floor.) For three identical exponential lumps of scale $`\lambda`$ centered at $`R_a`$ ($`\lvert R_a\rvert = R_0`$), the spherical form factor is $`\hat{\rho}_3(Q) = \mathrm{sinc}(Q R_0)/(1 + Q^2/\lambda^2)^2`$ (simple positive zeros $`Q_n = n\pi/R_0`$ for $`R_0 > 0`$; $`R_{\mathrm{rms}}^2 = R_0^2 + 12/\lambda^2`$), while the 3D Riesz self-energy $`I = \frac{1}{9}\sum_{a,b} K_\lambda(\lvert R_a - R_b\rvert)`$ ($`K_\lambda(d) = [1 - e^{-x}(1 + \frac{11}{16}x + \frac{3}{16}x^2 + \frac{1}{48}x^3)]/d`$, $`x = \lambda d`$, $`K_\lambda(0) = 5\lambda/16`$) obeys the sharp two-sided bracket at fixed $`\hat{\rho}_3`$:*

```math
\frac{1}{3}K_\lambda(0) + \frac{2}{3}K_\lambda(\sqrt{3}\,R_0) \le I \le K_\lambda(0),
```

   *attained from below on an equilateral triangle centered at the origin and from above on coinciding centers. Across all normalized positive densities $`\rho \ge 0`$, potential comparison against the uniform ball of matching $`R_{\mathrm{rms}}`$ proves the sharp universal lower bound*

```math
I R_{\mathrm{rms}} \ge \frac{6}{5}\sqrt{\frac{3}{5}} \approx 0.929516,
```

   *with equality iff $`\rho`$ is a uniform ball centered at the chosen origin.*
2. *(Gauge non-uniqueness of $`S^3`$-lift degree density and stereographic $`H = 1`$ complex poles.) Under a local $`U(1)`$ lift change $`z \mapsto e^{i\chi} z`$, the normalized degree 3-form $`\pm A\wedge dA/(4\pi^2)`$ shifts by $`\pm d(\chi\,dA)/(4\pi^2)`$, which can alter its pointwise sign and strictly increase $`I`$ even while preserving nonnegativity, unit mass, center, and $`R_{\mathrm{rms}}`$ (via five disjoint small supports). On the exact stereographic $`H = 1`$ map of scale $`\lambda`$, $`D = (1 + g)^2`$ with $`g = 16\lambda^2/(r^2 + \lambda^2)^2`$, so complex zeros of $`D`$ do not create singularities of the static energy density $`g + \kappa g^2`$; its nearest complex poles lie at $`r = \pm i\lambda`$, its unnormalized spherical transform is $`\pi^2 e^{-\lambda Q}[16\lambda + \frac{32\kappa}{3\lambda}(3 + 3\lambda Q + \lambda^2 Q^2)]`$ (zero positive real roots), and its second energy moment is infinite.*

**Theorem 5.3 (Point-Group Divisibility Selection Rule, Explicit Octahedral $`H = 4`$ Map, and Essential Spectrum Threshold).**
1. *(Point-group kernel divisibility and allowed multipoles.) If a smooth localized map $`N : \mathbb{R}^3 \to S^2`$ with $`H \neq 0`$ is equivariant under a finite subgroup $`G \subset SO(3)`$ compensated by a representation $`\rho : G \to O(2)`$ in the vacuum stabilizer, then $`\lvert\ker\rho\rvert \mid H`$ (via the degree $`\lvert\ker\rho\rvert`$ branched quotient $`S^3 \to \Sigma(S^2/\ker\rho)`$), and orientation-reversing spatial symmetries are impossible at $`H \neq 0`$. Since the minimal admissible kernels in $`A_4, S_4, A_5`$ have orders $`4, 4, 60`$, tetrahedral ($`A_4`$), octahedral ($`S_4`$), and icosahedral ($`A_5`$) symmetry are all excluded at $`H = 2, 3`$, and $`A_5`$ is excluded at $`H = 4`$. At $`H = 4`$, suspending the explicit rational map*

```math
f(\zeta) = \frac{\zeta^4 + 1}{2\sqrt{3}\,\zeta^2}
```

   *realizes exact octahedral symmetry ($`\ker\rho = V_4`$, image $`D_3 \subset O(2)`$), identically annihilating both the spatial dipole ($`V_4`$ has no invariant vector) and the spatial octupole ($`xyz`$ carries a 1D representation incompatible with nontrivial $`C_3`$ on the target plane), while permitting the quadrupole.*
2. *(Essential spectrum threshold.) Around any smooth localized static critical map with standard decaying tail, Weyl sequences of cut-off plane waves in distant vacuum balls place the entire half-line $`[0, \infty)`$ inside the essential spectrum of the static Hessian, so a local minimum carries no isolated positive discrete eigenvalues below threshold (while embedded eigenvalues and resonances remain open).*

**Theorem 5.4 (Inhomogeneous 4D Euclidean Heat-Trace Coefficient $`\langle a_2\rangle`$, Refutation of $`\alpha`$-Universality, and Exact Rank-2 Periodic Euclidean Solutions).**
1. *(Exact curved-metric reduction and $`\alpha`$-dependent small-amplitude law on a non-stationary background.) For the non-stationary (off-shell) smooth Euclidean inhomogeneous equatorial wall $`N = (\cos\varphi(x), \sin\varphi(x), 0)`$ on $`T^4`$ with $`p = \varphi'(x)`$, $`D = 1 + p^2`$, $`c = 2F_\alpha'(D)`$, $`\theta = (1 + 2\alpha\sqrt{D})^{-1}`$, the flat $`L^2`$ Euclidean Hessian (defined via the target geodesic exponential) splits into two decoupled scalar operators $`-\partial_x(l\partial_x) - t_s\Delta_\perp + V`$ with $`(l, t_s, V) = (c(1 - \theta p^2/D), c, 0)`$ (longitude) and $`(c, cD, -cp^2)`$ (latitude). Unitary rescaling by $`\mu^{-1/2}`$ ($`\mu = t_s^{-3/2} l^{-1/2}`$) converts each block to $`-\Delta_g - \mathcal{E}`$ on $`g = dx^2/l + t_s^{-1}dy^2`$, whose total divergences and $`\int \mu(\lvert\mathrm{Rm}\rvert^2 - \lvert\mathrm{Ric}\rvert^2) = -4\int (f_\ell^3)_\ell\,d\ell`$ vanish identically on $`T^4`$, leaving only $`\frac{1}{2}\int \mu(\mathcal{E} + R/6)^2`$. For $`p = \varepsilon\cos x`$ and $`h = (1 + 2\alpha)^{-1}`$,*

```math
\langle a_2\rangle = \varepsilon^4\,\frac{6 - 4h + 5h^2}{16} + O(\varepsilon^6) \qquad \left(\frac{7}{16}\text{ at }\alpha = 0,\quad \frac{47}{144}\text{ at }\alpha = 1\right),
```

   *strictly refuting $`\alpha`$-independence of $`\langle a_2\rangle`$ on smooth (off-shell) inhomogeneous backgrounds (while recovering exact $`\alpha`$-independence $`p^4/[2(1+p^2)^{3/2}]`$ at constant $`p`$; every stationary 1D equatorial wall has constant slope, and the integral $`a_2`$ correction on inhomogeneous critical solutions remains open in `181-O4`). General jets are governed by the exact matrix Seeley symbol recursion $`R_n = R_0\sum (\partial_k^\beta p_{2-j})(-i\partial_x)^\beta R_l/\beta!`$.*
2. *(Exact non-constant rank-2 periodic Euclidean critical solutions.) Every stationary 1D equatorial wall satisfies $`(cp)' = 0`$ and hence has constant slope ($`d(cp)/dp > 0`$). However, the rank-2 ansatz $`\theta = \theta(x), \varphi = ky`$ ($`B = 1 + k^2\sin^2\theta`$, $`D = B(1 + \theta'^2)`$) solves the longitude equation identically and possesses the strictly monotone autonomous first integral $`2F_\alpha'(D) B\theta'^2 - F_\alpha(D) = -F_\alpha(B(\theta_0))`$, generating smooth periodic non-constant Euclidean critical solutions on $`[\theta_0, \pi - \theta_0]`$ with period approaching $`2\pi\sqrt{1 + k^2}/\lvert k\rvert`$ as $`\varepsilon = \pi/2 - \theta_0 \downarrow 0`$.*

### Tier II — Primary-Verified Data Tables (Package 181)

#### Table 7. Package 181: Prescribed-Cell Homogenization, Full-Bloch Sign Reversal, and Centered Axial $`H = 1`$ Riesz Product

| Benchmark / Case | Parameters | Primary Metric A | Primary Metric B | Control / Residual |
|---|---|---|---|---|
| Static cell (`hex`, $`A = 0.05`$) | $`\alpha = 0`$ vs `0.1`, $`b = 0.36, n = 15`$ | $`C_{\varphi,xx}/C_{\varphi,zz}`$: `1.665357`/`1.665704` (`0`), `1.554429`/`1.554753` (`0.1`) | $`C_{u,xx}/C_{u,zz}`$: `0.599972`/`0.600097` (`0`), `0.560021`/`0.560125` (`0.1`) | corr res `1.186e-14`, `1.650e-13` |
| Static cell (`hex`, $`A = 0.2`$) | $`\alpha = 0`$ vs `0.1`, $`b = 0.36, n = 15`$ | $`C_{\varphi,xx}/C_{\varphi,zz}`$: `1.646075`/`1.651645` (`0`), `1.537844`/`1.543037` (`0.1`) | $`C_{u,xx}/C_{u,zz}`$: `0.599486`/`0.601516` (`0`), `0.560274`/`0.561970` (`0.1`) | corr res `1.790e-13`, `1.073e-13` |
| Static cell (`cube`, $`A = 0.2`$) | $`\alpha = 0`$ vs `0.1`, $`b = 0.36, n = 15`$ | $`C_{\varphi,xx} = C_{\varphi,zz}`$: `1.647932` (`0`), `1.539576` (`0.1`) | $`C_{u,xx} = C_{u,zz}`$: `0.600158` (`0`), `0.560835` (`0.1`) | corr res `1.813e-13`, `6.147e-14` |
| Full Bloch (`hex`, $`b = 0.36, q = 0.001`$) | $`\alpha = 0`$, $`A = 0.005`$ vs `0.02` | latitudinal `-2.208731`, `-2.204724` (limit `-2.209067`) | phase `0.03000025`, `0.03000394` (limit `0.03000000`) | sign reversed vs static $`T_u`$ |
| Full Bloch (`hex`, $`b = 0.36, q = 0.001`$) | $`\alpha = 0.1`$, $`A = 0.005`$ vs `0.02` | latitudinal `-3.301084`, `-3.293928` (limit `-3.301264`) | phase `0.03220888`, `0.03221266` (limit `0.03220859`) | sign reversed vs static $`T_u`$ |
| Centered $`H = 1`$ Riesz ($`\alpha = 0.001`$) | `36x48` (`scale 4`) vs `42x56` (`scale 6`) | $`E = 11.56267`$, `11.56384` | $`I R_{\mathrm{rms}} = 0.998482`$, `0.998703` | lifts (`36`): `0.982499`, `1.015160` |
| Centered $`H = 1`$ Riesz ($`\alpha = 0.003`$) | `36x48` (`scale 4`) vs `42x56` (`scale 6`) | $`E = 20.06535`$, `20.06763` | $`I R_{\mathrm{rms}} = 1.007193`$, `1.007408` | lifts (`36`): `0.983742`, `1.017403` |
| Centered $`H = 1`$ Riesz ($`\alpha = 0.01, 0.1, 1`$) | `36x48` (`scale 4`) vs `42x56` (`scale 6`) | `36`: `1.030266`, `1.132612`, `1.207719` | `42`: `1.030785`, `1.134274`, `1.208934` | all $`> (6/5)\sqrt{3/5} = 0.929516`$ |

#### Table 8. Package 181: Free Higher-Hopf Ratios, Octahedral $`H = 4`$ Saddle ($`E \oplus T_2`$), and Certified Inhomogeneous $`\langle a_2\rangle`$ Enclosures

| Benchmark / Case | Parameters | Primary Metric A | Primary Metric B | Control / Outward Enclosure |
|---|---|---|---|---|
| Free higher-Hopf ($`L = 12, h = 1/3`$) | $`\alpha = 0.003`$, $`H = 2, 3, 4`$ | $`E = 34.806743, 48.457591, 59.568332`$ | $`E_H/E_1 = 1.674906, 2.331787, 2.866437`$ | grad `2.136e-05`, `8.122e-03`, `1.074e-03` |
| Octahedral $`H = 4`$ saddle (`L = 12.5`) | $`\alpha = 0.1, h = 0.625`$, full 4-diag | $`E`$-irrep (`2x`): `-0.345850`, $`T_2`$-irrep (`3x`): `-0.210900` | grad `5.465e-08` | max leak `7.300e-08` (`E`), `4.215e-08` (`T2`) |
| Octahedral $`H = 4`$ saddle (`L = 15.0`) | $`\alpha = 0.1, h = 0.625`$, full 4-diag | $`E`$-irrep (`2x`): `-0.339092`, $`T_2`$-irrep (`3x`): `-0.207362` | grad `3.812e-08` | max leak `3.332e-08` (`E`), `3.650e-08` (`T2`) |
| Octahedral $`H = 4`$ saddle (`L = 12.0`) | $`\alpha = 0.1, h = 0.5`$, full 4-diag | $`E`$-irrep (`2x`): `-0.406082`, $`T_2`$-irrep (`3x`): `-0.254768` | grad `9.571e-07` | max leak `2.465e-06` (`E`), `4.086e-07` (`T2`) |
| Inhomogeneous wall $`\langle a_2\rangle`$ ($`\alpha = 0`$) | $`\varepsilon = 0.6`$, `128`-pt quad vs `2048`/`8192` | quad `0.036603919` | `2048`: `[0.03590013, 0.03732457]` | `8192`: `[0.03642654, 0.03678238]` (outward) |
| Inhomogeneous wall $`\langle a_2\rangle`$ ($`\alpha = 0.1`$) | $`\varepsilon = 0.6`$, `128`-pt quad vs `2048`/`8192` | quad `0.032006001` | `2048`: `[0.03150150, 0.03252361]` | `8192`: `[0.03187869, 0.03213414]` (outward) |
| Inhomogeneous wall $`\langle a_2\rangle`$ ($`\alpha = 1.0`$) | $`\varepsilon = 0.6`$, `128`-pt quad vs `2048`/`8192` | quad `0.027184630` | `2048`: `[0.02688805, 0.02749038]` | `8192`: `[0.02710964, 0.02726020]` (outward) |

---

## 6. Tier III — Exclusions, Refuted Readings, and `OPEN` Ledger

### 6.1 Summary of Explicit Rejections and Exclusions (`REJECTED.md`)

1. **Package 178 (`packet_178/REJECTED.md`):** (a) Zero cell-average Pfaffian does not exclude local finite-window rank $`4`$, while a constant rank-4 full torus average of a single smooth periodic map is excluded; (b) an autonomous effective operator for $`\delta\bar{\omega}`$ alone fails the Cartan-kernel and identical-instantaneous $`\omega`$ Cauchy counterexamples; (c) spatial $`2\pi`$ rotation in $`H = 0`$ does not generate $`\pi_1`$, and infinite rotation order is excluded under full spatial $`SO(3)`$ invariance; (d) low 4D lattice descent energies (`416.2632` on $`40^4`$) are rejected as continuum upper bounds on $`j_*`$ because step refinement changes final cost, stop condition, and hemisphere-cap activity; (e) no universal correlator number exists from $`(M, \alpha, I_4)`$ without specifying graph, ordering, and observables, and independent dimers do not test connected 4-vertex graphs.
2. **Package 179 (`packet_179/REJECTED.md`):** (a) At $`\kappa > 0, b < 1`$, the uniform background has nonzero linear variation along temporal vertical connections and is not stationary under free variation of all connections; (b) $`-i z^\dagger\sigma^a dz`$ is generically complex, and sign flip of slice-integrated $`\beta\wedge d\beta`$ does not make $`D`$ parity-odd; (c) the polynomial/Nash rank no-go cannot be extended to unrestricted smooth $`SO^+`$-invariants, nor does the smooth flat-boundary witness produce a global polynomial; (d) the first non-suspension 4D trial (`782.781175`) failed to improve Package 178 (`782.731921`) and is retained as a negative control; (e) single-dimer $`> 2`$ $`\pi`$-rotation intervals do not transfer to connected 4-rotor graphs (refuted numerically across all 16 configurations and analytically for $`K_4`$ / adjacent $`C_4`$ via symmetric extension, though vertex swaps alone do not settle opposite $`C_4`$ pairs).
3. **Package 180 (`packet_180/REJECTED.md`):** (a) Package 175's two negative Routh curvatures belong to the internal orbit of a frozen map and neither certify spatial-rotation eigenvalues nor growing gyroscopic frequencies (positive $`D`$ and negative Routh curvature certify neither ellipticity nor temporal instability); (b) chord-discretized descents with near-antipodal angles and high-residual tetrahedral runs near $`D \approx 0`$ are rejected as bifurcation certificates; (c) post-breakdown grid $`\min D`$ after pure-root graph loss ($`t_*`$) or after 2+1 degree loss ($`t = 16`$ at $`A = 0.95`$) does not certify smooth continuation or valid scattering coefficients; (d) finite-scan susceptibility peaks with hot/cold mismatch or nonzero `2x2` Creutz ratios lacking `3x3, 4x4` plateaus do not certify transition order or area tension; (e) coarse planar-chain quadrature failed at $`c = 10^4`$ (resolved by above-threshold energy variable); (f) Taylor-radius link truncation halting flag descent at `0.9` is not stability, embedded $`17^3`$ $`H = 2`$ energy `35.9585` below the continuum floor `38.6454` disqualifies that coarse grid as an infimum bound, and finite-box positive Cholesky pivots do not prove an open-space spectral gap.
4. **Package 181 (`packet_181/REJECTED.md`):** (a) Subtracting $`1`$ instead of $`F_\alpha(b)`$ gives negative vacuum density; (b) small co-rotating periodic latitudinal modulations do not solve the free stationary PDE, and substituting static homogenized stiffness into the latitudinal wave dispersion even gets the sign of the directional correction wrong; (c) squaring the spherically averaged transform discards angular variance, and origin-referenced meridional radii exhibited artificial exterior-scale drift until re-centered on each map's energy centroid; (d) coarse 3D starts with non-positive hemisphere margin or zero accepted steps, non-stationary low-energy maps, and symmetry-restricted descent alone are rejected as unconstrained minimizer certificates; (e) 36 extended-exterior checks ($`L = 48, 72`$) failed the 10% multipole convergence tolerance; (f) $`\alpha`$-independence of $`a_2`$ on constant slopes is refuted on inhomogeneous periodic walls (and the inhomogeneous 1D wall itself is non-stationary in the Euclidean action).

### 6.2 Complete `OPEN` Ledger (Table 9)

#### Table 9. Consolidated `OPEN` Problems Across Packages 178–181 (Archive-Bound Provenance)

| ID | Sector / Scope | Established Boundary | Remaining `OPEN` Continuum Problem | Primary Archive Provenance |
|---|---|---|---|---|
| `178-O1` | Global time-periodic rank-4 window & Bloch spectrum | Cell-average rank $`\le 2`$ and local Cauchy rank-4 finite window proved | Existence of a global time-periodic solution with nondegenerate finite-window convolution and its full Bloch spectrum | `packet_178/OPEN.md`, `packet_178/LOCAL-CAUCHY.md` |
| `178-O2` | General constrained loop group $`\pi_1(K)`$ | Full $`SO(3)`$-invariant order $`\mid 2`$ and explicit order `1, 2, ∞` families proved | Fundamental group of arbitrary constraint fibers, framed-link spaces, and phase-space momentum fibers | `packet_178/OPEN.md`, `packet_178/178.2.md` |
| `178-O3` | Exact $`j_*`$, conformal-quotient attainment, and flat $`T^4`$ constant | $`\inf S_\alpha = 4\alpha j_*/(1+2\alpha)`$ unattained, $`j_* < 782.732`$, flat $`T^4`$ $`\Theta(\alpha)`$ proved | Exact value of $`j_*`$, attainment of $`J`$ modulo conformal dilations, minimizing bubble structure, and sharp flat-torus constant | `packet_178/OPEN.md`, `packet_178/TORUS-GAP.md` |
| `178-O4` | Infinite-basis rotor limit & general connected graphs | Dimer scalar-sector $`E_0`$ invariance and $`L=1\text{--}4`$ certificates proved | Rigorous infinite-basis ground-state/gap/correlator enclosures at $`g > 0`$ and general connected-graph/ordering dependence | `packet_178/OPEN.md`, `packet_178/178.4.md` |
| `179-O1` | Tightening $`j_*`$ bracket & energy-measure concentration | Two-sided $`4.60805 < j_* \le 781.979338`$ and target-shear $`C^0/W^{1,2}`$ non-compactness proved | Closing the gap between `4.60805` and `781.979338`, attainment modulo full symmetries, and energy-measure bubbling | `packet_179/OPEN.md`, `packet_179/NUMERIC-GAP.md`, `packet_179/TWIST.md` |
| `179-O2` | Infinite-basis connected 4-rotor limit & opposite $`C_4`$ gap | Basis-independent symmetric-extension $`\lvert C\rvert \le 2`$ (neighbors/$`K_4`$) and $`L = 4`$ dyadic certificates ($`< 2`$) proved | Continuum $`L \to \infty`$ convergence of spectra and strict $`< 2`$ bound for the opposite $`C_4`$ pair `(1, 3)` | `packet_179/OPEN.md`, `packet_179/179.4.md` |
| `179-O3` | Vertex-determinant multi-edge rotor Hamiltonian | Edge-assembled 4-rotor Hamiltonian certified across 16 configurations | Spectrum and correlator bounds of vertex-determinant Hamiltonians coupling multiple incident edges inside one determinant | `packet_179/OPEN.md`, `packet_179/179.4.md` |
| `180-O1` | Localized rotating saddle branches & gyroscopic spectrum | Infinite exterior Routh index, real exterior gyroscopic spectrum, and elliptic-type loss proved | Existence and continuation of localized rotating saddles, $`C_2/C_3`$ symmetry groups, and internal gyroscopic eigenvalue crossings | `packet_180/OPEN.md`, `packet_180/180.1.md` |
| `180-O2` | Supercritical $`\alpha > 0`$ breakdown & long-time 2+1 scattering | Exact 1+1 Riemann barrier $`p_c(\alpha)`$ and $`T = 44`$ moderate 2+1 traces established | Exact breakdown mechanism for supercritical 1+1 ($`p > p_c`$) and strong 2+1 Cauchy data, plus $`T \to \infty`$ scattering limits | `packet_180/OPEN.md`, `packet_180/180.2.md` |
| `180-O3` | Global planar-chain peak uniqueness & 4D infinite-volume phase order | Triple-limit non-existence, local small $`\alpha`$ peak scaling, and $`\beta = 0`$ perimeter derivative proved | Global temperature-axis peak uniqueness for every $`\alpha > 0`$ and infinite-volume 4D lattice transition order / area law at $`\beta > 0`$ | `packet_180/OPEN.md`, `packet_180/180.3.md` |
| `180-O4` | Open-space normal stability & full-flag vs embedded infimum | Exact $`\mathbb{CP}^2`$/flag normal operators, gap cancellation, even multiplicity, and retraction no-go proved | Lower edge of inhomogeneous $`H = 1, 2`$ normal Hessians on $`\mathbb{R}^3`$ (static and rotating) and strict flag vs embedded infimum comparison at $`\alpha > 0`$ | `packet_180/OPEN.md`, `packet_180/180.4.md` |
| `181-O1` | Winding/time-dependent co-rotating backgrounds & degenerate Bloch levels | Single-valued co-rotating periodic no-go and simple-level Bloch anisotropy reversal proved | Large-amplitude wound co-rotating backgrounds, co-rotating time-dependent histories, and degenerate folded-level Bloch splitting | `packet_181/OPEN.md`, `packet_181/181.1.md` |
| `181-O2` | Exact $`H = 1`$ continuum Riesz product & nearest complex singularity | Uniform-ball floor $`(6/5)\sqrt{3/5}`$, three-center bounds, lift gauge dependence, and centered axial grids proved | Global $`H = 1`$ minimizer attainment, continuum error bars on $`I R_{\mathrm{rms}}`$, and nearest complex singularity of exact static minimizers | `packet_181/OPEN.md`, `packet_181/181.2.md` |
| `181-O3` | Smooth $`H = 2, 3, 4`$ critical classification & asymptotic multipoles | Point-group $`\lvert\ker\rho\rvert \mid H`$, octahedral $`H = 4`$ map, $`E \oplus T_2`$ grid saddle, and $`[0, \infty)`$ essential spectrum proved | Continuum existence of octahedral $`H = 4`$ critical maps, complete $`H = 2\text{--}4`$ Morse-index/resonance catalog, and converged asymptotic multipole amplitudes | `packet_181/OPEN.md`, `packet_181/181.3.md` |
| `181-O4` | Integral $`a_2`$ on non-constant rank-2 Euclidean critical solutions | Matrix Seeley recursion, wall $`\langle a_2\rangle`$ $`\alpha`$-dependence intervals, and rank-2 first integral proved | Explicit sign and magnitude of the $`\alpha`$-dependent integral $`a_2`$ correction on exact non-constant rank-2 periodic critical solutions | `packet_181/OPEN.md`, `packet_181/181.4.md` |

---
