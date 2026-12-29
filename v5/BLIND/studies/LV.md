# Study LV

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. Local notation, section and equation numbers belong to this study. Verify the action and the exterior in each argument. The common starting point is [A–C](../base/CORE.md). References to original tables and computations describe the source edition. A missing line is marked below.

## 1. Action, Field Kinematics, and Verification Architecture

All dynamical, variational, and spectral results in this monograph refer strictly to the unmodified, potential-free determinantal $`S^2`$ sigma-model action on four-dimensional Minkowski spacetime $`\mathbb{R}^{1,3}`$ (signature $`-+++`$, $`c = 1`$) specialized to the quiet uniform vacuum ($`a = 0, b = 1`$) on a flat periodic 3-torus $`T^3`$ (fixed during every nonlinear evolution, varied only between releases in Packages 200–201):

```math
\mathcal{L}_\alpha(N, \partial N) = -\bigl[F_\alpha(D) - F_\alpha(1)\bigr], \qquad F_\alpha(D) = \frac{\sqrt{D} + \alpha D}{1 + 2\alpha}, \qquad N(t, x) \in S^2 \subset \mathbb{R}^3,
```

with parameter $`\alpha \ge 0`$ (benchmarked numerically at $`\alpha = 0.04`$, where $`1 + 2\alpha = 1.08`$). Denoting orthonormal spatial derivatives by $`B_i = \partial_i N`$ ($`i = 1, 2, 3`$), velocity by $`u = \partial_t N`$, spatial tangent-plane operator $`G_{\mathrm{sp}} = I + \sum_i B_i B_i^{\mathsf{T}}`$ on $`T_N S^2`$ with determinant $`A = \det G_{\mathrm{sp}}`$ and adjugate $`C_{\mathrm{sp}} = \mathrm{adj}\,G_{\mathrm{sp}}`$, and spacetime tangent-plane matrix $`M_{\mathrm{st}} = G_{\mathrm{sp}} - u u^{\mathsf{T}}`$, the determinantal invariant, canonical momentum, spatial flux, energy density, momentum density, internal charge density, and symmetric stress tensor on the admissibility domain $`D > 0`$ are

```math
D = \det M_{\mathrm{st}} = A - u^{\mathsf{T}} C_{\mathrm{sp}} u, \qquad c(D) = 2 F'_\alpha(D) = \frac{D^{-1/2} + 2\alpha}{1 + 2\alpha}, \qquad \Pi = c(D)\,C_{\mathrm{sp}} u,
```

```math
J_i = -\frac{\partial \mathcal{L}_\alpha}{\partial B_i} = c(D)\,\mathrm{adj}(M_{\mathrm{st}})\,B_i, \qquad e = \Pi\cdot u - \mathcal{L}_\alpha, \qquad p_i = -\Pi\cdot B_i, \qquad q = N \times \Pi, \qquad T_{ij} = \delta_{ij}\mathcal{L}_\alpha + B_i \cdot J_j.
```

Across all four packages (**198–201**), the conserved topological sector is fixed at zero primary fluxes ($`c_1 = c_2 = c_3 = 0`$) and Hopf degree $`H = +2`$, with conserved global linear momentum and internal charge $`P = \int p\,dV = 0`$, $`Q = \int q\,dV = 0`$, and matched reference energy $`E_{\mathrm{ref}} = 266.707236298562`$ (except in the explicit unconstrained high-load tests `light`/`release` of Package 198). The reference flat torus `clear` has eight longitudinal strips of length $`k(\pi + 0.62)`$ (total length $`L_{x0} = 20.45988915...`$) and oblique equilateral transverse cross-section of area $`S_0 = 1.6^2 = 2.56`$. All nonlinear 3D evolutions use the sixth-order central variational spatial discretization and fourth-order local-rotation RK4 integrator in FP64 without post-projections, filters, external pressures, or symmetry enforcement during evolution. Preregistered return acceptance requires **simultaneous** normalized errors $`\delta N \le 0.001`$ (rms on unit $`S^2`$) and $`\delta \Pi \le 0.001`$ (relative to initial $`\|\Pi_0\|_2`$) under a single global spatial translation and target rotation at the third swept-area event $`m = 3`$ (together with backward-evolution reversibility $`\le 0.001`$, $`D, D_4 > 0`$, $`D_{\mathrm{check}} \le 10^{-6}`$, unit-norm error $`< 10^{-8}`$, neighbor chord $`< 1.8`$, cube hemisphere margin $`> 0`$, $`\lvert H - 2\rvert < 0.2`$, primary fluxes $`< 10^{-6}`$, transition width $`\ge 8`$ grid points across all six active strips, and budget drift $`< 0.001`$).

Throughout this monograph:
- **Tier I (Continuum Theorems):** Exact algebraic identities, pointwise/integral inequalities, variational formulas, and spectral obstructions derived strictly from the unmodified action with complete hypotheses, synchronized verbatim with the sealed `RESULT.md`, `BOUNDS.md`, `GEOMETRY.md`, `ANALYSIS.md`, `OPEN.md`, and `REJECTED.md` boundaries of Packages 198–201.
- **Tier II (Verified Certificates, Tables 1–8):** Every numeric token in every row and column of Tables 1–8 is sign-sensitively bound by `verify_paper_lv.py` directly against primary JSON certificates inside `PAPER_LV_PRIMARY_INPUTS.zip`, with strict outward-only rounding (`floor` on lower bounds, `ceil` on upper bounds) for certified intervals and threshold inequalities.
- **Tier III (Exclusions & `OPEN` Ledger, Section 6 & Table 9):** Every rejected numerical control, falsified partial return indicator, and open continuum or dynamical problem across Packages 198–201 is documented explicitly with verified `packet_198..201/` archive provenance.

---

<a id="p198"></a>
## 2. Pointwise Area-Rate–Stress Inequalities, Loop-Area Lower Bound, and Matched-Energy vs. High-Load Shooting (Package 198)

### Tier I — Exact Continuum Results

**Theorem 2.1 (Pointwise Area-Rate–Stress Inequalities and Necessary Third-Sweep Time Lower Bounds).**
*Consider any smooth solution of the quiet determinantal $`S^2`$ action ($`a = 0, b = 1, \alpha \ge 0`$) on the admissibility domain $`D > 0`$. Fix any unit spatial direction $`x`$, write $`u = \partial_t N`$, $`v = \partial_x N`$, and let $`y, z`$ denote derivatives along the two orthogonal spatial directions, with $`C_\perp = I + y y^{\mathsf{T}} + z z^{\mathsf{T}}`$, $`A_\perp = \det C_\perp \ge 1`$, $`U = C_\perp^{-1/2} u`$, $`X = C_\perp^{-1/2} v`$, $`f = \det(X, U)`$, $`d = 1 + \lvert X\rvert^2 - \lvert U\rvert^2 - f^2`$, $`D = A_\perp d > 0`$, and area-current component $`F_{xt} = N\cdot(v \times u) = \sqrt{A_\perp}\,f`$.*
1. *(Pointwise sum bound $`e + T_{xx} \ge 2\lvert F_{xt}\rvert`$.) In $`e + T_{xx} = \Pi\cdot u - v\cdot\mathcal{L}_v`$, both $`\mathcal{L}_\alpha`$ and the $`f^2`$ terms cancel, yielding*

```math
e + T_{xx} = \frac{\sqrt{A_\perp / d} + 2\alpha A_\perp}{1 + 2\alpha}\bigl(\lvert X\rvert^2 + \lvert U\rvert^2\bigr), \qquad \bigl(\lvert X\rvert^2 + \lvert U\rvert^2\bigr)^2 - 4 f^2 d = \bigl(\lvert X\rvert^2 - \lvert U\rvert^2 - 2 f^2\bigr)^2 + 4(X\cdot U)^2 \ge 0.
```

   *Combining the first factor with $`\lvert X\rvert^2 + \lvert U\rvert^2 \ge 2\lvert f\rvert`$ and $`A_\perp \ge \sqrt{A_\perp}`$ proves*

```math
e + T_{xx} \ge 2\lvert F_{xt}\rvert \quad\text{pointwise on } D > 0.
```

   *When $`\alpha > 0`$ and $`F_{xt} \neq 0`$, the inequality is **strict** (equality in the quadratic term requires $`\lvert X\rvert = \lvert U\rvert`$, which is incompatible with $`\lvert X\rvert^2 - \lvert U\rvert^2 = 2 f^2`$ when $`f \neq 0`$). At $`\alpha = 0`$, pointwise equality with $`F_{xt} \neq 0`$ is achieved (for instance, $`X \perp U`$ with $`\lvert U\rvert^2 = \lvert X\rvert^2/(1 + 2\lvert X\rvert^2)`$); the constant `2` remains optimal even for $`\alpha > 0`$ in the small-gradient orthogonal limit $`y = z = 0, \lvert X\rvert = \lvert U\rvert \to 0`$.*
2. *(Integrated necessary time bound for swept area.) On a flat 3-torus of longitudinal period $`L_x`$, cross-sectional area $`S`$, and total conserved energy $`E`$, let $`m = \frac{1}{4\pi S}\int_0^T\int F_{xt}\,dV\,dt`$ be the mean number of oriented spheres swept over any smooth window $`[0, T]`$ (in particular $`m = n \in \mathbb{Z}`$ if every longitudinal loop sweeps oriented area $`4\pi n`$). Integrating part (1) over space and time gives the necessary condition (requiring neither spatial uniformity, Poincaré recurrence, nor non-interaction of strips, and providing no existence guarantee)*

```math
T\left(E + \int \overline{T_{xx}}\,dV\right) \ge 8\pi\lvert m\rvert S, \qquad \overline{T_{xx}} = \frac{1}{T}\int_0^T T_{xx}\,dt.
```

   *For zero time-averaged longitudinal stress ($`\int \overline{T_{xx}}\,dV = 0`$), $`E T \ge 8\pi\lvert m\rvert S`$, strictly for $`\alpha > 0, m \neq 0`$; in particular, a free-stress third sweep ($`m = 3`$, $`\alpha > 0`$) requires $`E T > 24\pi S`$ (at $`E_{\mathrm{ref}} = 266.707236298562, S = 2.56`$, $`T > 0.723712`$). Under isotropic mean pressure $`p`$, $`E`$ is replaced by $`E + p V`$.*
3. *(Stress-independent pointwise bound and current-integral Lipschitz clock.) At $`\alpha = 0`$, $`e - T_{xx} = \sqrt{A_\perp}(1 + d + f^2)/\sqrt{d} - 2 \ge 0`$, and for the normalized quadratic term $`(D - 1)/2`$, the corresponding difference is $`A_\perp(1 + f^2) - 1 \ge 0`$. Because $`\mathcal{L}_\alpha`$ is a convex combination of the $`\alpha = 0`$ and normalized quadratic actions (weights $`1/(1 + 2\alpha)`$ and $`2\alpha/(1 + 2\alpha)`$), $`e - T_{xx} \ge 0`$ and hence $`\lvert F_{xt}\rvert \le e`$ pointwise throughout the family. Consequently, the integrated current count $`m(t) = \frac{1}{4\pi S}\int_0^t\int F_{xt}\,dV\,dt'`$ (not the argument of the mean complex phasor) is Lipschitz with constant $`E/(4\pi S)`$, requiring at least*

```math
\Delta t \ge \frac{4\pi S\lvert 3 - m(t)\rvert}{E}
```

   *to pass between any intermediate slice $`m(t)`$ and the third-sweep level `3`.*

**Theorem 2.2 (Loop-Area Spread Lower Bound on $`L^2`$ Map Distance, Energy-Rescaling Monotonicity, and Strip-Family Budget Reduction).**
1. *(Loop-area lower bound on $`L^2`$ map distance.) On a zero-primary-flux torus where all initial longitudinal loops satisfy $`\int F_{xy}\,dx = \int F_{xz}\,dx = 0`$, every initial transverse slice shares the same spinor loop phasor; any proper $`SO(3)`$-isometric return preserving the $`x`$-direction requires the relative swept area on every loop to be an integer multiple of $`4\pi`$ ($`0 \pmod{4\pi}`$, i.e., an integer swept-sphere count), whereas an orientation-reversing reflection in $`O(3) \setminus SO(3)`$ reverses the sign of the initial loop area and must be accounted for explicitly. Let $`A, B : [0, L_x] \to S^2`$ be smooth closed curves with area-difference distance $`h \in [0, 2\pi]`$ from $`4\pi\mathbb{Z}`$, $`\delta = \|B - A\|_{L^2(dx)}`$, $`G = \|A_x\|_2 + \|B_x\|_2`$, and $`m_\infty = \max_x\lvert A(x) - B(x)\rvert`$. Then $`m_\infty^2 \le \delta^2/L_x + \delta G`$. Whenever $`m_\infty < 2`$, filling the gap by the normalized chord $`N_s = [(1 - s)A + s B]/\lvert(1 - s)A + s B\rvert`$ ($`s \in [0, 1]`$) gives area difference $`\pm\int_0^{L_x} (A \times B)\cdot(A_x + B_x)/(1 + A\cdot B)\,dx`$, hence $`h \le \delta G/\sqrt{4 - m_\infty^2}`$. Unconditionally (including $`m_\infty = 2`$ or $`\delta^2/L_x + \delta G \ge 4`$, where the quadratic inequality holds automatically),*

```math
\left(G^2 + \frac{h^2}{L_x}\right)\delta^2 + h^2 G\delta \ge 4 h^2, \qquad \delta \ge \frac{8 h}{\sqrt{h^2 G^2 + 16\bigl(G^2 + h^2/L_x\bigr)} + h G}.
```

   *Averaging $`\delta^2`$ over transverse slices and dividing by $`L_x`$ before taking the square root yields a coordinate-independent lower bound on the normalized $`L^2`$ map distance (discrete finite-difference evaluation of $`G`$ serves as a numerical witness rather than a rigorous PDE interval enclosure).*
2. *(Strict energy-rescaling monotonicity and strip-family momentum reduction.) At any fixed map $`N`$ with static energy $`E_{\mathrm{stat}}(N) < E_{\mathrm{ref}}`$ and nonzero tangent canonical momentum $`\Pi_0`$, positive definiteness of $`C_{\mathrm{sp}}`$ gives $`\partial_\lambda E(N, \lambda\Pi_0) = \int u(\lambda\Pi_0)\cdot \Pi_0 > 0`$ for all $`\lambda > 0`$, uniquely fixing the matched-energy multiplier $`\lambda > 0`$. In the 8-strip half $`R_1(\pi)`$-rotated longitudinal-profile family of Package 198, $`P_x = 0`$ holds by strip reflection parity, $`Q = 0`$ holds by transverse averaging and half-cell cancellation, and total $`P_\perp = 0`$ reduces exactly to $`(1, 0) q_1 - (0, 1) q_2 + (-1, 1) q_3 = 0`$ ($`q_i = \int \sin(f_i) l_i\,dx`$), i.e., $`q_1 = q_2 = q_3`$ (imposing no constraint on individual strips during subsequent 3D evolution).*

### Tier II — Primary-Verified Data Tables (Package 198)

#### Table 1. Package 198: Local Longitudinal-Profile Shooting, Energy Equalization, and 3D Third-Sweep Direct vs. Invariant Errors

| Benchmark / Run | Parameters / Grid | Target / Event Time | Direct Return Errors $`(\delta N, \delta \Pi)`$ | Invariant Bounds / Gate Status |
|---|---|---|---|---|
| Local fits (`common`, `fine`, `fixed`, `rel`) | `18/77/77/77` cols; max coeff `3.9237 / 4.0000 / 0.3831 / 0.4648` | $`T`$: `0.767506` / `0.764274` / `0.946967` / `0.949379` | `rel` (`7` steps): `(0.078949, 0.144239)` | `fixed` (`12` steps): `(0.082171, 0.143538)` |
| High-load fits (`free`, `light`, `release`) | `27/77/77` cols; max coeff `24.0795 / 10.6474 / 24.9964` | $`T`$: `0.725952` / `0.732313` / `0.725871` | `release` (`8` steps): `(0.034217, 0.036521)` | `light` (`6` steps): `(0.047073, 0.054028)` |
| Energy equalization (`eqrel`, `eqrelease`) | $`1152\times 25^2`$, $`E_{\mathrm{ref}} = 266.707236`$ | $`E_{\mathrm{rest}}`$: `164.48575` / `173.58760` | $`E_{\mathrm{orig}}`$: `267.18242` / `1634.19802` | $`\lambda`$: `0.9973022` / `0.1207465` |
| Reference baseline (`teststart12`) | $`1152\times 25^2, dt/2`$, $`E_0 = 266.70724`$ | $`t_3 = 0.947044`$, current `3.000004` | `(0.085234, 0.170273)` | $`\Pi`$ sv `0.018857`, loop $`N`$ `0.002062` |
| Matched profile (`runeqrel01 / 11 / 12`) | `01 / 11 / 12`, $`E_0 = 266.70724`$ (`11/12`) | $`t_3`$: `0.950216` / `0.950212` / `0.950212` | `01`: `(0.078798, 0.145567)`; `12`: `(0.078803, 0.145944)` | $`\Pi`$ sv `0.016585 / 0.016384 / 0.016384`; loop `0.001886` |
| Mid-load profile (`runlight12`) | $`1152\times 25^2, dt/2`$, $`E_0 = 842.75471`$ | $`t_3 = 0.733106`$, current `3.000009` | `(0.047214, 0.054692)` | $`\Pi`$ sv `0.013564`, loop $`N`$ `0.000627` |
| High-load (`runrelease11 / 12 / 21`) | `11 / 12 / 21`, $`E_0 = 1634.19802`$ (`11/12`) | $`t_3`$: `0.727163` / `0.727163` / `0.727162` | `12`: `(0.034299, 0.038582)`; `21`: `(0.034296, 0.038706)` | $`\Pi`$ sv `0.004998` / `0.004996`; $`\min D_4 = 0.039798 / 0.043090`$ |
| Coarse rejected (`testrelease01`) | $`768\times 17^2`$, $`E_0 = 1634.17351`$ | rejected on first slice (`det`) | $`\min D = 0.059873`$ | $`\min D_4 = -0.003470 < 0`$ (excluded) |
| Rescaled control (`runeqrelease12`) | $`1152\times 25^2, dt/2`$, $`E_0 = 266.70724`$ | $`t_3 = 1.121935`$, current `2.999694` | `(0.316515, 1.026257)` | $`\Pi`$ sv `0.398333`, loop $`N`$ `0.000581` |

#### Table 2. Package 198: False-Return Separation (Nearest $`\Pi`$ Spectrum vs. Loop-Area & Current Clock), Mean Stress, and Quality Gates

| Run (`packet_198/raw/`) | Nearest $`\Pi`$-Spec Slice ($`t \ge 0.5`$) | Loop-Area & Current-Clock Refutation | Mean Stress $`(T_{xx}, T_{yy}, T_{zz})`$ & Max Dev. | Free-Stress Bound & Quality Gates |
|---|---|---|---|---|
| `teststart12` | $`t = 0.848161`$, $`\Pi`$ sv `0.008802` | sweep `2.68749`, loop $`N`$ `0.06678`, $`\Delta t \ge 0.03769`$, joint min `0.018367` | `(0.037815, 0.180188, 0.180021)`, dev `0.094860` | $`T_{\mathrm{free}} > 0.723712`$, ratio `0.736338`, drift `6.844e-10`, rev $`\Pi`$ `7.251e-09` |
| `runeqrel01` | $`t = 0.870264`$, $`\Pi`$ sv `0.001186` | sweep `2.74683`, loop $`N`$ `0.06121`, $`\Delta t \ge 0.03053`$, joint min `0.009305` | `(0.038784, 0.174277, 0.174096)`, dev `0.090268` | ratio `0.733200`, $`\min D_4 = 0.633247`$, drift `2.465e-08`, rev $`\Pi`$ `6.481e-07` |
| `runeqrel11` | $`t = 0.871195`$, $`\Pi`$ sv `0.000734` | sweep `2.74983`, loop $`N`$ `0.06094`, $`\Delta t \ge 0.03017`$, joint min `0.008731` | `(0.038781, 0.174273, 0.174092)`, dev `0.090268` | ratio `0.733196`, $`\min D_4 = 0.628131`$, drift `1.618e-09`, rev $`\Pi`$ `8.176e-07` |
| `runeqrel12` | $`t = 0.872591`$, $`\Pi`$ sv `0.000359` | sweep `2.75426` (`m = 2.75428`), loop $`N`$ `0.06053`, $`\Delta t \ge 0.029638`$, joint min `0.008348` | `(0.038781, 0.174273, 0.174092)`, dev `0.090268` | ratio `0.733196`, $`\min D_4 = 0.628128`$, drift `1.617e-09`, rev $`\Pi`$ `2.567e-08` |
| `runlight12` | $`t = 0.501353`$, $`\Pi`$ sv `0.008832` | sweep `2.05347`, loop $`N`$ `0.00934`, $`\Delta t \ge 0.03613`$, joint min `0.009342` | `(0.018020, 0.451760, 0.451618)`, dev `0.289113` | $`T_{\mathrm{free}} > 0.229033`$, ratio `0.306887`, $`\min D_4 = 0.696389`$, rev $`\Pi`$ `7.116e-09` |
| `runrelease12` | $`t = 0.501130`$, $`\Pi`$ sv `0.002614` | sweep `2.07152`, loop $`N`$ `0.02479`, $`\Delta t \ge 0.01827`$, joint min `0.004930` | `(0.009982, 0.464313, 0.464307)`, dev `0.302885` | $`T_{\mathrm{free}} > 0.118112`$, ratio `0.160825`, drift `3.215e-09`, rev $`\Pi`$ `5.807e-09` |
| `runeqrelease12` | $`t = 1.125100`$, $`\Pi`$ sv `0.397300` | sweep `3.00911`, loop $`N`$ `0.00338`, $`\Delta t \ge 0.00106`$, joint min `0.397300` | `(0.098296, 0.064973, 0.064957)`, dev `0.022221` | ratio `0.587266`, $`\min D_4 = 0.287186`$, drift `1.711e-07`, rev $`\Pi`$ `1.801e-07` |

---

<a id="p199"></a>
## 3. Six-Budget Projection, Half-Cell Exchange Symmetry, Inhomogeneous Swept-Area Theorem, and Symplectic Adjoint Shooting (Package 199)

### Tier I — Exact Continuum Results

**Theorem 3.1 (Legitimate Six-Budget Gram Projection, Parallel Transport, and Half-Cell Exchange Odd-Derivative Vanishing).**
*Consider smooth initial pairs $`(N, \Pi)`$ on the quiet flat 3-torus with $`D > 0`$:*
1. *(Exact $`L^2`$-orthogonal projection onto $`P = Q = 0`$ and unique energy restoration.) On $`D > 0`$, $`\partial\Pi/\partial u > 0`$ and $`\Pi^{\mathsf{T}} G_{\mathrm{sp}} \Pi / A = c(D)^2(A - D)`$ determines $`D`$ uniquely, while momentum and charge densities $`p_i = -\Pi\cdot B_i`$, $`q = N \times \Pi`$ are linear in $`\Pi`$. Forming the six tangent fields $`R = (B_1, B_2, B_3, e_1 \times N, e_2 \times N, e_3 \times N)`$ and their $`6\times 6`$ Gram matrix $`G_{ij} = \langle R_i\cdot R_j\rangle`$, whenever $`G`$ is invertible, subtracting $`\sum_{j=1}^6 (G^{-1}\langle R\cdot \Pi\rangle)_j R_j`$ is the exact $`L^2`$-orthogonal projection onto global $`P = Q = 0`$ (imposing zero constraints on individual half-cells). For any nonzero projected $`\Pi`$ and $`E_{\mathrm{stat}}(N) < E_{\mathrm{ref}}`$, the energy $`\lambda \mapsto E(N, \lambda\Pi)`$ is continuous, strictly increasing and strictly convex (with bounded positive derivative $`\partial_\lambda E(N, \lambda\Pi) = \int u(\lambda\Pi)\cdot\Pi > 0`$), and satisfies $`E(N, \lambda\Pi) \to +\infty`$ as $`\lambda \to +\infty`$ (by inserting a fixed sufficiently small admissible velocity $`u_0`$ aligned with $`\Pi`$ in the Legendre transform), uniquely fixing $`\lambda > 0`$. Geodesic perturbation $`U = \exp_N(V)`$ ($`\lvert V\rvert < \pi`$, preserving primary fluxes and $`H = +2`$ along $`\exp_N(t V)`$) parallel-transports any tangent vector $`W \in T_N S^2`$ along the shortest arc via $`W \mapsto W - (N + U)(W\cdot U)/(1 + N\cdot U)`$.*
2. *(Exact vanishing of odd first and mixed even–odd second derivatives under half-cell exchange $`\mathcal{B}`$.) Let $`\mathcal{B}`$ act jointly on $`(N, \Pi)`$ by longitudinal half-shift composed with target rotation $`R_1(\pi)`$. Then $`\mathcal{B}^2 = I`$ is an exact symmetry of the PDE, preserves total $`P = Q = 0`$, permutes $`R`$ by an orthogonal change of basis (hence commutes with the six-budget projection and energy rescaling), commutes with target isometry $`R_3(\pi)`$, and preserves longitudinal loop areas and orientation. For any $`\mathcal{B}`$-even base state, any $`\mathcal{B}`$-commuting target isometry such as $`V_0 = R_3(\pi)`$ (or conjugation-invariant optimal registration), and any $`\mathcal{B}`$-odd initial variation $`V`$, $`X(-h) = \mathcal{B} X(h)`$, so by uniqueness of smooth evolution every squared return error ($`\delta N^2, \delta\Pi^2, \sigma^2`$) and their sum $`\|r\|^2`$ are even functions of $`h`$. Consequently, at every differentiable $`\mathcal{B}`$-even base point, the first odd derivative and all mixed even–odd second derivatives (including $`\partial_T \partial_h`$) vanish identically. This symmetry identity does **not** determine the sign of the pure odd second derivative*

```math
d^2\|r\|^2[V, V] = 2\|dr\,V\|^2 + 2\bigl(r, d^2 r[V, V]\bigr),
```

   *which can be negative when $`r \neq 0`$ and must be tested directly (and whose positivity on a finite shooting subspace is not a proof of PDE Hessian positivity or orbital stability).*

**Theorem 3.2 (Inhomogeneous-Torus Integer Mean-Swept-Area Theorem, Universal Isometry Singular-Value Filter, and Symplectic Adjoint Pullback).**
1. *(Integer mean swept area under transverse isometries.) On a zero-primary-flux 3-torus, the initial longitudinal-loop spinor phasor $`w(\xi, 0) = \exp(i\beta(\xi))`$ ($`\xi = (Y, Z) \in T^2_\perp`$) admits a globally continuous real periodic phase lift $`\beta : T^2_\perp \to \mathbb{R}`$ (its winding along $`Y`$ and $`Z`$ equals the vanishing primary fluxes). Along any smooth evolution reaching an exact relative return with a transverse measure-preserving isometry $`g`$ preserving longitudinal orientation, an arbitrary longitudinal shift, and a **proper** target rotation ($`SO(3)`$),*

```math
2\pi m(\xi, T) = \beta(\xi) - \beta(g\xi) + 2\pi n, \qquad m(\xi, t) = \frac{1}{4\pi}\int_0^t \oint F_{xt}\,dx\,dt',
```

   *where $`n \in \mathbb{Z}`$ is constant by continuity. Averaging over $`\xi \in T^2_\perp`$ cancels $`\beta(\xi) - \beta(g\xi)`$, proving that the **mean swept sphere count $`\langle m(T)\rangle = n \in \mathbb{Z}`$ remains exact** even for inhomogeneous preparations. Fixed-address equality $`m(\xi, T) = n`$ holds for $`g = \mathrm{id}`$ and fails generically when $`g \neq \mathrm{id}`$; improper target orientation reversal replaces $`\beta(\xi) - \beta(g\xi)`$ by $`\beta(\xi) + \beta(g\xi)`$, breaking integer mean.*
2. *(Universal isometry singular-value filter and exact symplectic adjoint identity.) Viewing the normalized fields $`\tilde{N} = N/\sqrt{\mathrm{Vol}}`$ and $`\tilde{\Pi} = \Pi/\|\Pi_0\|_2`$ as 3-column $`L^2`$ arrays, their ordered singular-value triples $`\sigma_N, \sigma_\Pi`$ and the eigenvalues $`\lambda_{\mathrm{sym}}`$ of $`\mathrm{sym}\int \tilde{N}\tilde{\Pi}^{\mathsf{T}}`$ are invariant under all measure-preserving domain rearrangements and global $`O(3)`$ target actions, giving the universal lower bound on $`\max(\delta N, \delta\Pi)`$ equal to $`\max(\|\sigma_N(t) - \sigma_N(0)\|_2, \|\sigma_\Pi(t) - \sigma_\Pi(0)\|_2, \frac{1}{2}\|\lambda_{\mathrm{sym}}(t) - \lambda_{\mathrm{sym}}(0)\|_2)`$ (since $`\|\lambda_{\mathrm{sym}}(t) - \lambda_{\mathrm{sym}}(0)\|_2 \le \delta N + \delta\Pi \le 2\max(\delta N, \delta\Pi)`$). In tangent-covariant splitting $`(\xi, \zeta)`$ ($`\delta\Pi = \zeta - N(\Pi\cdot\xi)`$), any ambient end-state covector $`(a_T, b_T)`$ at $`t = T`$ maps to $`(\mathrm{proj}(a_T - \Pi(N\cdot b_T)), \mathrm{proj}\,b_T)`$, and the linearized Hamiltonian flow $`M = D\Phi_T`$ obeys*

```math
M^{\mathsf{T}} J M = J \implies M^{\mathsf{T}} = -J M^{-1} J, \qquad J(\xi, \zeta) = (\zeta, -\xi),
```

   *pulling back the end-state covector in one backward linearized integration, while the fixed-energy constraint on the prepared initial momentum $`\Pi = \lambda p`$ (where $`p`$ is the projected pre-scaled momentum) is enforced by subtracting $`(\int b_{\mathrm{init}}\cdot\Pi / \int u\cdot\Pi)\,dE`$ — with $`b_{\mathrm{init}}`$ the total initial ($`t = 0`$) momentum covector combining backward pullback and direct initial derivative — before fixed $`\lambda`$ differentiation (since RK4 is only approximately symplectic on finite grids, every adjoint gradient is audited against central differences prior to optimization).*

### Tier II — Primary-Verified Data Tables (Package 199)

#### Table 3. Package 199: Transverse-Gap Decomposition, Adjoint-Gradient Audits, and Half-Cell Exchange / Transverse-Area $`g`$ Diagnostics (`12` Series, $`E_{\mathrm{ref}} = 266.707236`$)

| Preparation / Run (`packet_199/raw/`) | $`t_3`$ (Event) | Direct Errors $`(\delta N, \delta \Pi)`$ & Phase $`\sigma`$ (rad) | Half-Cell Break $`\Pi_0 \to \Pi_3`$ & $`g_0 \to g_3`$ | Adjoint Audit / Spectral Lower Bound |
|---|---|---|---|---|
| `runstart12` (`eqrel` baseline) | `0.950212` | `(0.078803, 0.145944)`, $`\sigma = 0.023831`$ | `5.826e-17 -> 4.300e-14`; $`g`$: `0 -> 0.000211` | $`\Pi`$ sv `0.016384`, min univ `0.003558` |
| `runinside12` (strip interiors) | `0.950220` | `(0.078750, 0.145914)`, $`\sigma = 0.001098`$ | `6.634e-17 -> 4.050e-14`; $`g`$: `0.000023 -> 0.000230` | $`\Pi`$ sv `0.016328`, min univ `0.003562` |
| `rungaps12` (junctions & gaps) | `0.948161` | `(0.072473, 0.138990)`, $`\sigma = 0.034682`$ | `6.570e-17 -> 4.022e-14`; $`g`$: `0.000027 -> 0.000182` | $`\Pi`$ sv `0.025050`, min univ `0.005883` |
| `runboth12` (interiors + gaps) | `0.947485` | `(0.070124, 0.138505)`, $`\sigma = 0.001029`$ | `6.783e-17 -> 4.027e-14`; $`g`$: `0.000120 -> 0.000289` | $`\Pi`$ sv `0.028475`, min univ `0.006765` |
| `runwide12` (all 20 even waves) | `0.947223` | `(0.070933, 0.134995)`, $`\sigma = 0.001151`$ | `6.945e-17 -> 3.987e-14`; $`g`$: `0.000164 -> 0.000328` | $`\Pi`$ sv `0.021589`, min univ `0.004009` |
| `runkick12` (finite odd kick `0.12`) | `0.948422` | `(0.074682, 0.136323)`, $`\sigma = 0.001251`$ | `0.123088 -> 0.125102`; $`g`$: `0.000164 -> 0.000330` | $`\Pi`$ sv `0.020654`, min univ `0.004453` |
| `runmodal12` / `runindependent12` | `0.947611` / `0.948690` | `(0.069390, 0.130491)` / `(0.072872, 0.131518)` | `indep`: `0.119780 -> 0.113222`; $`g_3 = 0.000393 / 0.000396`$ | `adj`/`even` max audit diff `6.259e-05` / `4.982e-06` |
| `runlongA01 / 11 / 12` (broken start) | `0.949786` / `0.949794` / `0.949794` | `01`: `(0.045597, 0.077796)`; `12`: `(0.045591, 0.078581)`, $`\sigma = 0.005044`$ | `0.024955 -> 0.024255` (`12`); $`g_3 = 0.002309`$ | audit max diff `3.305e-07`; $`\Pi`$ sv `0.011250`, min univ `0.007695` |
| `runlongE01 / 11 / 12` (even start) | `0.950026` / `0.950035` / `0.950035` | `01`: `(0.045540, 0.078042)`; `12`: `(0.045536, 0.078810)`, $`\sigma = 0.005467`$ | `3.652e-06 -> 9.169e-06` (`12`); $`g_3 = 0.002476`$ | audit max diff `3.515e-07`; $`\Pi`$ sv `0.009426`, min univ `0.006511` |

#### Table 4. Package 199: Odd-Subspace Second-Difference Spectrum, Two-Grid Evenness Curves, Mean Stress, and Quality Gates

| Diagnostic / Run (`packet_199/raw/`) | Subspace / Grid | Primary Metric A | Primary Metric B | Control / Quality Gate |
|---|---|---|---|---|
| Odd 24-mode Hessian (`hessian64.json`) | `24` odd cols, $`512\times 9^2`$, $`h = 0.0015`$ | $`\lambda_0 = 0.14916161`$, $`\lambda_1 = 0.15035905`$ | $`\lambda_{23} = 3.41996874`$ (`24/24` strictly positive) | `broken.json`: odd norm `0.120000 -> 0.00000614` |
| Min-mode two-grid curve (`odd64.json`, `odd80.json`) | $`9^2\times 64`$ vs. $`11^2\times 80`$, $`h = 0.00075 \to 0.4`$ | $`h = 0.00075`$: `0.149137` / `0.151383` (diff `1.388e-17` / `1.041e-17`) | $`h = 0.4`$: `0.689055` / `0.691929` (diff `2.776e-17` / `0`) | positive across all 8 amplitudes on both grids |
| `runlongA12` stress & quality | $`1152\times 25^2, dt/2`$ | $`(T_{xx}, T_{yy}, T_{zz}) = (0.01635, 0.18258, 0.18164)`$ | max deviator `0.11051`, $`\min D = 0.75315`$ | rev $`\Pi`$ `1.505e-08`, budget drift `< 2.5e-08` |
| `runlongE12` stress & quality | $`1152\times 25^2, dt/2`$ | $`(T_{xx}, T_{yy}, T_{zz}) = (0.01689, 0.18220, 0.18127)`$ | max deviator `0.10990`, $`\min D = 0.72580`$ | rev $`\Pi`$ `1.507e-08`, budget drift `< 3.5e-08` |

---

<a id="p200"></a>
## 4. Canonical Lattice-Metric Variation, Open-Endpoint Action Identity, Two-Sided Stress–Flux Band, and Rearrangement / Fourier Bounds (Package 200)

### Tier I — Exact Continuum Results

**Theorem 4.1 (Canonical-Density Lattice-Metric Variation and Open-Endpoint Action Identity).**
*Parameterize an arbitrary positive flat 3-torus metric (modulo global spatial rotation) via linear transformation $`F_g`$ with inverse-transpose*

```math
H_g = F_g^{-\mathsf{T}} = \begin{pmatrix} e^{-a} & 0 & 0 \\ d & e^{-b} & 0 \\ e' & f & e^{-c} \end{pmatrix}, \qquad g = (a, b, c, d, e', f), \qquad J_g = e^{a + b + c}, \qquad L_x = L_{x0} e^a, \qquad S = \frac{V}{L_x} = S_0 e^{b + c}.
```

1. *(Exact canonical-density metric variation.) Varying $`A = \delta F_g F_g^{-1}`$ at fixed material map $`N`$ and fixed canonical momentum **density** $`\widehat{\Pi} = J_g\Pi`$ gives $`\delta B = -A^{\mathsf{T}} B`$ and $`\delta\Pi = -(\mathrm{tr}\,A)\Pi`$. By stationarity of the Legendre transform, $`\delta u`$ drops out, yielding*

```math
\delta E = -\int T : A\,dV, \qquad \delta\log\lambda = \frac{\int T : A\,dV}{\int \Pi\cdot u\,dV}
```

   *where $`\lambda > 0`$ is the energy-preserving rescaling of $`\widehat{\Pi}`$ (with $`\int\Pi\cdot u\,dV > 0`$ for nonzero motion, preserving $`P = Q = 0`$; fixing velocity $`u`$ instead of canonical density $`\widehat{\Pi}`$ yields a different derivative).*
2. *(Open-endpoint action identity.) For any smooth family of free PDE solutions up to $`T_*(g)`$ with reduced action $`\mathcal{J} = \int_0^{T_*}\int \widehat{\Pi}\cdot dN\,dV_0`$, varying $`\mathcal{J} - E T_*`$ on the fixed material torus cancels $`-E\,\delta T_*`$ and gives*

```math
\delta\mathcal{J} = T_*\,\delta E + \int_0^{T_*}\int T : A\,dV\,dt + \left[\int \widehat{\Pi}\cdot\delta N\,dV_0\right]_0^{T_*}.
```

   *For a **closed** family of relative returns sharing one spatial translation and one target rotation at $`P = Q = 0`$ and fixed $`E`$, the endpoint bracket vanishes and the time-averaged stress measures $`\delta\mathcal{J}`$ across lattice deformations (reducing to the deviator at fixed volume). For an **open** non-returning arc, the endpoint term persists (coupling $`\Pi`$ mismatch to start variation and closure-error variation even when $`\delta N`$ is small), so vanishing or isotropic mean stress on a finite non-returning arc does **not** certify lattice equilibrium or periodic-medium pressure.*

**Theorem 4.2 (Two-Sided Longitudinal Stress–Flux Band, Rearrangement Quantile Lower Bound, and Fixed-Wavenumber Fourier Lower Bound).**
1. *(Two-sided longitudinal stress–flux band and strengthened rate limit.) In the notation of Theorem 2.1 ($`A_\perp \ge 1, d > 0, F_{xt} = \sqrt{A_\perp}\,f`$),*

```math
(1 + 2\alpha)(e - T_{xx}) = \sqrt{A_\perp}\frac{1 + d + f^2}{\sqrt{d}} - 2 + 2\alpha\bigl[A_\perp(1 + f^2) - 1\bigr].
```

   *Minimizing over $`d > 0`$ (attained at $`d = 1 + f^2`$) and using $`A_\perp \ge 1`$ yields the strictly convex pointwise lower bound $`e - T_{xx} \ge G(F_{xt})`$ with $`G(q) = 2(\sqrt{1 + q^2} - 1 + \alpha q^2)/(1 + 2\alpha)`$. Writing $`\rho = E/V`$, $`b_x = \langle T_{xx}\rangle/\rho`$, and $`q = 4\pi m/(L_x T_*)`$ over any smooth window (without periodicity),*

```math
\frac{2\lvert q\rvert}{\rho} - 1 \le b_x \le 1 - \frac{G(q)}{\rho}, \qquad G(q) = \frac{2\bigl(\sqrt{1 + q^2} - 1 + \alpha q^2\bigr)}{1 + 2\alpha}, \qquad \lvert q\rvert + \frac{1}{2} G(q) \le \rho.
```

   *Eliminating $`b_x`$ yields the unconditional strengthened rate bound $`\lvert q\rvert + \frac{1}{2} G(q) \le \rho`$ instantaneously and on every subinterval (separate pointwise attainability of the two bounds does not imply joint attainability).*
2. *(Rearrangement quantile lower bound on $`\Pi`$.) Let $`l, r`$ be the sorted arrays of pointwise norms $`\lvert\Pi_0\rvert, \lvert\Pi_3\rvert`$ divided by $`\|\Pi_0\|_2`$, with $`c = \|r\|_2`$. By the reverse triangle inequality and rearrangement inequality, every measure-preserving sample permutation and global $`O(3)`$ target rotation gives normalized momentum error at least $`h = \|l - r\|_2`$, with exact norm–shape decomposition for $`c > 0`$ (and $`h = 1`$ trivially at $`c = 0`$)*

```math
h^2 = (1 - c)^2 + c\bigl\|l - r/c\bigr\|_2^2.
```

3. *(Fixed-wavenumber Fourier amplitude lower bound.) Letting $`\widehat{\Pi}_i(k)`$ denote the isometrically (Parseval) normalized 3-vector Fourier coefficients of $`\Pi_i/\|\Pi_0\|_2`$, because any global spatial translation multiplies each mode $`\widehat{\Pi}_i(k)`$ by a scalar phase $`e^{i\theta_k}`$ and any global $`O(3)`$ rotation preserves its Euclidean norm $`\|\widehat{\Pi}_i(k)\|_2`$, for every mode subset $`S \subset \mathbb{Z}^3`$ the registered squared $`\Pi`$ error is bounded below by $`\sum_{k \in S}(\|\widehat{\Pi}_3(k)\|_2 - \|\widehat{\Pi}_0(k)\|_2)^2`$ (this fixed-mode bound does not cover lattice point-group permutations of $`k`$).*

### Tier II — Primary-Verified Data Tables (Package 200)

#### Table 5. Package 200: Canonical Metric-Variation Sign Audit, Divergent Return vs. Isotropic / Zero-Stress Runs (`12` Series), and Two-Sided Longitudinal Stress–Flux Band

| Benchmark / Run (`packet_200/raw/`) | Volume $`V/V_0`$ & $`t_3`$ | Registered $`(\delta N, \delta \Pi)`$ | Mean Pressure $`p`$, Max Dev. $`d`$, Max $`\lvert T_{ij}\rvert`$ | Two-Sided Band $`[\text{lo}, b_x, \text{hi}]`$ (Outward Rounded) |
|---|---|---|---|---|
| Metric sign audit (`sign.json`, $`h = 2\times 10^{-5}`$) | `longE` / `longA` (`9×48`, `11×72`) | max $`\lvert\delta E/E\rvert`$: `1.093e-11` / `9.397e-12` / `9.384e-12` / `1.963e-11` | max $`\lvert\delta\lambda\rvert`$: `7.914e-11` / `8.275e-11` / `7.545e-11` / `7.836e-11` | exact canonical-density sign confirmed across 6 directions |
| Main-window stops (`freelongA`, `freelongE`) | $`V/V_0 = 1.84200 / 1.84131`$, $`T = 1.449926 / 1.449982`$ | hit window cap `1.45` | max $`\lvert T_{ij}\rvert = 0.014255 / 0.013998`$ | triggered separate `extfree` window ($`T < 2`$) |
| `runbaselongA12` (fixed reference torus) | `1.00000`, $`t_3 = 0.94979`$ | `(0.04559, 0.07858)` | `p = 0.12686`, `d = 0.11050`, max `0.182577` | $`b_x = 0.016362 \in [-0.23804, 0.51519]`$ |
| `runbacklongA12` (free-lattice return) | `1.03793`, $`t_3 = 0.95408`$ | `(0.04253, 0.07362)` | `p = 0.12492`, `d = 0.11279`, max `0.182244` | $`b_x = 0.012130 \in [-0.23747, 0.52403]`$ |
| `runbacklongE12` (free-lattice return) | `1.03631`, $`t_3 = 0.95420`$ | `(0.04300, 0.07410)` | `p = 0.12493`, `d = 0.11206`, max `0.181840` | $`b_x = 0.012876 \in [-0.23765, 0.52381]`$ |
| `runbulklongA12` (fixed-vol isotropy) | `1.00000`, $`t_3 = 1.25390`$ | `(0.22783, 0.44402)` | `p = 0.06079`, `d = 0.00015`, max `0.060943` | $`b_x = 0.060943 \in [-0.22771, 0.50519]`$ |
| `runbulklongE12` (fixed-vol isotropy) | `1.00000`, $`t_3 = 1.25166`$ | `(0.22468, 0.44326)` | `p = 0.06117`, `d = 0.00015`, max `0.061316` | $`b_x = 0.061316 \in [-0.22777, 0.50524]`$ |
| `runjointbulklongE12` (joint isotropy) | `1.00000`, $`t_3 = 1.22173`$ | `(0.19438, 0.41480)` | `p = 0.06595`, `d = 0.00016`, max `0.066108` | $`b_x = 0.066108 \in [-0.23029, 0.50769]`$ |
| `runextfreelongA12` (extended zero stress) | `1.97150`, $`t_3 = 1.50365`$ | `(0.06879, 0.42775)` | `p = -0.00022`, `d = 0.00019`, max `0.000320` | $`b_x = -0.000029 \in [-0.19626, 0.65269]`$ |
| `runextfreelongE12` (extended zero stress) | `1.98016`, $`t_3 = 1.50339`$ | `(0.07117, 0.43427)` | `p = -0.00022`, `d = 0.00019`, max `0.000323` | $`b_x = -0.000031 \in [-0.19700, 0.65434]`$ |
| `runjointextfreelongE12` (joint zero stress) | `1.93341`, $`t_3 = 1.50432`$ | `(0.06336, 0.41640)` | `p = -0.00023`, `d = 0.00020`, max `0.000331` | $`b_x = -0.000033 \in [-0.19811, 0.64918]`$ |

#### Table 6. Package 200: Rearrangement Quantile vs. Fourier Amplitude Lower Bounds, Longitudinal Band Fractions (`spectrum.json`), and Quadrature Convergence

| Run (`packet_200/raw/spectrum.json`) | Sorted-Norm $`h`$, Norm Shift $`c - 1`$, Shape | Fourier Bound (All / $`\lvert k_x\rvert \le 24`$) | Direct $`\delta\Pi^2`$ Band Fractions (`0..8`, `9..24`, `25..48`, `49..96`, `> 96`) | Zero-Transverse `00` Share & Stress Quad. `20->40` |
|---|---|---|---|---|
| `runbacklongA01` ($`768\times 17^2`$) | `0.01281`, `+0.00136`, `0.01273` | `0.05200` / `0.01417` | `0.1039 / 0.1413 / 0.2036 / 0.3353 / 0.2160` | `0.1640`; `20->40` `5.517e-07`, $`\Pi`$ sv `0.003622` |
| `runbacklongA12` ($`1152\times 25^2, dt/2`$) | `0.01281`, `+0.00145`, `0.01272` | `0.05312` / `0.01420` | `0.1019 / 0.1383 / 0.1994 / 0.3287 / 0.2318` | `0.1671`; `20->40` `5.398e-07`, $`\Pi`$ sv `0.003957` |
| `runbacklongE12` | `0.01229`, `+0.00184`, `0.01214` | `0.05267` / `0.01454` | `0.1106 / 0.1406 / 0.1970 / 0.3239 / 0.2279` | `0.1449`; `20->40` `5.098e-07`, $`\Pi`$ sv `0.002654` |
| `runbulklongE12` | `0.18020`, `-0.11421`, `0.14810` | `0.25173` / `0.19003` | `0.4224 / 0.2388 / 0.1916 / 0.1312 / 0.0160` | `0.1062`; `20->40` `2.421e-06`, $`\Pi`$ sv `0.185778` |
| `runextfreelongE12` | `0.15030`, `+0.08877`, `0.11624` | `0.21582` / `0.14111` | `0.0707 / 0.1661 / 0.3605 / 0.3823 / 0.0204` | `0.1812`; `20->40` `1.335e-06`, $`\Pi`$ sv `0.121300` |
| `runjointbulklongE12` | `0.12271`, `-0.08361`, `0.09384` | `0.23042` / `0.16431` | `0.3722 / 0.2576 / 0.1925 / 0.1598 / 0.0179` | `0.1415`; `20->40` `3.671e-06`, $`\Pi`$ sv `0.172698` |
| `runjointextfreelongE12` | `0.11957`, `+0.05767`, `0.10185` | `0.20299` / `0.13162` | `0.0727 / 0.1683 / 0.3888 / 0.3503 / 0.0200` | `0.1553`; `20->40` `1.558e-06`, $`\Pi`$ sv `0.095149` |

---

<a id="p201"></a>
## 5. Tangent Kinetic Metric, Event-Constrained Registered Adjoints, Joint Fourier Gram Obstruction, and Longitudinal-Band Shooting (Package 201)

### Tier I — Exact Continuum Results

**Theorem 5.1 (Tangent Kinetic Metric, Event-Constrained Registered First Variation, and Non-Block-Diagonality of Band Transfers).**
*On $`D > 0`$ with spatial tangent operator $`G_{\mathrm{sp}} = I + \sum_i B_i B_i^{\mathsf{T}}`$, $`A = \det G_{\mathrm{sp}}`$, $`C_{\mathrm{sp}} = \mathrm{adj}\,G_{\mathrm{sp}}`$, $`f = (D^{-1/2} + 2\alpha)/(1 + 2\alpha)`$, and $`\zeta = D^{-3/2}/(1 + 2\alpha)`$:*
1. *(Positive-definite tangent kinetic metric and exact inverse.) The kinetic Hessian $`M = \partial_u \Pi`$ and its inverse on $`T_N S^2`$ are both strictly positive definite and given in closed form by*

```math
M = f C_{\mathrm{sp}} + \zeta (C_{\mathrm{sp}} u)(C_{\mathrm{sp}} u)^{\mathsf{T}}, \qquad M^{-1} = \frac{1}{f}\left(\frac{G_{\mathrm{sp}}}{A} - \frac{\zeta u u^{\mathsf{T}}}{f + \zeta u^{\mathsf{T}} C_{\mathrm{sp}} u}\right),
```

   *inducing the phase-space probe norm $`\langle v^{\mathsf{T}} M v\rangle + \langle w^{\mathsf{T}} M^{-1} w\rangle`$ for tangent-covariant variations $`(v, w)`$ (a convention for comparing equal-norm probes, not a unique metric on phase space).*
2. *(Event-constrained registered first variation.) Let $`F = \min_g\{\|Y_N - g N\|^2/\mathrm{Vol} + \|Y_\Pi - g\Pi\|^2/\|\Pi\|^2\}`$ ($`Y = \Phi_T X`$) be the registered joint return functional, and let $`h(X, Y) = 0`$ define the third-sweep event via the mean locally lifted argument of the relative loop phasors prior to registration. On any smooth stationary branch of the optimal registration $`g`$ (so $`\delta_g F = 0`$) at a non-degenerate crossing ($`h_Y \dot{Y} \neq 0`$) away from branch cuts of the lifted argument,*

```math
dT = -\frac{h_X + h_Y D\Phi_T}{h_Y \dot{Y}}, \qquad dF = (F_X - \mu h_X) + (F_Y - \mu h_Y) D\Phi_T, \qquad \mu = \frac{F_Y \dot{Y}}{h_Y \dot{Y}}.
```

   *Pulling back any end-state covector $`c\cdot\delta N + d\cdot\delta\Pi`$ via symplectic invariance maps $`(v, w) = (d_\top, -c_\top + (d\cdot N)\Pi)`$ backward under $`D\Phi_{-T}`$ to $`(v_0, w_0)`$ with initial covector addition $`(-w_0, v_0)`$, followed by the fixed-energy subtraction $`-\frac{\int b_{\mathrm{init}}\cdot\Pi}{\int u\cdot\Pi}\,dE`$ for the total initial momentum covector $`b_{\mathrm{init}}`$ (adding $`v_0`$ to the direct initial $`\Pi`$-derivative before fixed $`\lambda`$ differentiation of $`\Pi = \lambda p`$; at branch-switching points of $`g`$, differentiability is not guaranteed).*
3. *(Non-block-diagonality of band transfers.) Because tangent projection $`I - N N^{\mathsf{T}}`$, six-budget Gram orthogonalization, energy rescaling, and spatially varying PDE coefficients couple Fourier modes, a single-band parameter perturbation leaks across longitudinal bands and into the zero transverse mode $`(0, 0)`$ already during initial preparation, and the band residual derivatives $`2\mathrm{Re}(P_j r, P_j dr)`$ can have either sign and do not represent modal energy fluxes or transition probabilities.*

**Theorem 5.2 (Exact Joint Fourier Gram Obstruction and Closed-Form Relative-Correlation Excess $`D_{\mathrm{rel}}`$ on $`S^2_+`$ ).**
*At each 3D Fourier wavenumber $`k \in \mathbb{Z}^3`$, form the $`3\times 2`$ matrix $`Z_i(k) = (\widehat{N}_i(k), \widehat{\Pi}_i(k))`$ ($`i = 0, 1`$) normalized by $`\sqrt{\mathrm{Vol}}`$ and $`\|\Pi_0\|_2`$ exactly as in $`F`$, with $`2\times 2`$ Hermitian positive semidefinite Gram matrix $`G_i(k) = Z_i(k)^* Z_i(k)`$.*
1. *(Joint $`U(3)`$-relaxed Gram lower bound.) Every global spatial translation and global $`O(3)`$ target rotation acts on the left by $`e^{i\theta_k} O`$, leaving $`G_i(k)`$ invariant. Relaxing the common action to independent matrices $`U_k \in U(3)`$ at each mode $`k`$ and maximizing $`\mathrm{Re}\,\mathrm{tr}(U_k Z_0 Z_1^*)`$ via the sum of singular values of $`Z_0 Z_1^*`$ proves the exact, continuous, rank-drop-safe lower bound*

```math
F \ge \sum_k \left\{\mathrm{tr}(G_0 + G_1) - 2\sqrt{\mathrm{tr}(G_0 G_1) + 2\sqrt{\det G_0 \det G_1}}\right\}.
```

   *This bound is strictly tighter than separate amplitude comparison **if and only if** at some mode $`k`$ both amplitudes are nonzero ($`A_k B_k = a_{0,k} a_{1,k} b_{0,k} b_{1,k} > 0`$) and the **normalized** complex correlation $`c_{i,k} = G_{i,12}(k)/(a_{i,k} b_{i,k})`$ changes ($`r_{0,k} \neq r_{1,k}`$), reaching `4` when two identical unit columns flip to antiparallel unit columns (preserving separate unit norms); it is a necessary condition (vanishing does not imply a single common isometry across all $`k`$) and does not cover lattice point-group permutations of $`k`$.*
2. *(Exact closed-form relative-correlation excess $`D_{\mathrm{rel}}`$ on $`S^2_+`$.) Writing $`a_i = \|\widehat{N}_i\|_2`$, $`b_i = \|\widehat{\Pi}_i\|_2`$, $`A = a_0 a_1`$, $`B = b_0 b_1`$, and for $`a_i b_i > 0`$ mapping the normalized complex correlation $`c_i = G_{i,12}/(a_i b_i)`$ to the upper hemisphere $`r_i = (\mathrm{Re}\,c_i, \mathrm{Im}\,c_i, \sqrt{1 - \lvert c_i\rvert^2}) \in S^2_+`$, the radicand satisfies*

```math
\mathrm{tr}(G_0 G_1) + 2\sqrt{\det G_0 \det G_1} = A^2 + B^2 + 2 A B (r_0 \cdot r_1) = (A + B)^2 - A B\|r_1 - r_0\|^2.
```

   *Hence the excess of the joint bound over the sum of separate squared amplitude bounds $`(a_1 - a_0)^2 + (b_1 - b_0)^2`$ equals (with $`D_{\mathrm{rel}} = 0`$ when $`A B = 0`$)*

```math
D_{\mathrm{rel}} = \frac{2 A B\|r_1 - r_0\|^2}{A + B + \sqrt{(A + B)^2 - A B\|r_1 - r_0\|^2}}, \qquad \frac{A B}{A + B}\|r_1 - r_0\|^2 \le D_{\mathrm{rel}} \le \frac{2 A B}{A + B}\|r_1 - r_0\|^2 \quad (A B > 0).
```

   *Consequently, $`D_{\mathrm{rel}} = 0`$ if and only if $`A B = 0`$ or the normalized complex $`N\text{--}\Pi`$ correlation matches ($`r_0 = r_1`$, even when amplitudes change), while matched amplitudes with altered $`N\text{--}\Pi`$ correlation strictly obstruct return.*

### Tier II — Primary-Verified Data Tables (Package 201)

#### Table 7. Package 201: Equal-Norm Band-Probe Slopes & Leakage, Progressive Constrained Band/Joint Shooting (`12` Series), Benefit Margins, and Directional Grid Separation (`deep`)

| Probe / Preparation (`packet_201/raw/`) | Grid / Kinetic Split / Steps | Slope or Event $`t_3`$ | Registered $`(\delta N, \delta \Pi)`$ & $`\sqrt{F}`$ | Leakage / Transfer / Grid-Resolved Margin |
|---|---|---|---|---|
| `low` probe (`0–24`, `probes`/`refine`/`transmit17`/`25`) | $`M_N = 0.37803`$, $`M_\Pi = 0.62182`$ (`t25`) | adj/dir `11×640`: `-0.199766 / -0.199767` | `refine`: `-0.094513`; `t17`: `-0.092705`; `t25`: `-0.093415` | `t25` in-band $`(N, \Pi)`$: `0.9670 / 0.9775`; `00` $`\Pi`$: `0.0080` |
| `mid` probe (`25–48`, `probes`/`refine`/`transmit17`/`25`) | $`M_N = 0.76983`$, $`M_\Pi = 0.23010`$ (`t25`) | adj/dir `11×640`: `-0.374642 / -0.374642` | `refine`: `-0.370537`; `t17`: `-0.372071`; `t25`: `-0.381059` | `t25` in-band $`(N, \Pi)`$: `0.8904 / 0.6750`; `00` $`\Pi`$: `0.0706` |
| `high` probe (`49–96`, `probes`/`refine`/`transmit17`/`25`) | $`M_N = 0.89309`$, $`M_\Pi = 0.10671`$ (`t25`) | adj/dir `11×640`: `-1.030766 / -1.030767` | `refine`: `-1.041794`; `t17`: `-1.043673`; `t25`: `-1.052575` | `t25` in-band $`(N, \Pi)`$: `0.9623 / 0.8225`; `00` $`\Pi`$: `0.0781`; out $`\Pi`$: `-0.6776 / -0.3511` |
| `runbacklongA12` (control from 200) | `0` steps, $`1152\times 25^2, dt/2`$ | $`t_3 = 0.95408`$ | `(0.04253, 0.07362)`, $`\sqrt{F} = 0.08503`$ | abs rms $`\delta\Pi = 0.13241`$, max $`\lvert T_{ij}\rvert = 0.182244`$ |
| `runlow12` / `runmid12` / `runhigh12` | `20` steps each (`11²×640` search) | `0.95410` / `0.95193` / `0.95350` | $`\sqrt{F}`$: `0.08152` / `0.07547` / `0.06995` | margins vs. ctrl: `0.00348` / `0.00927` / `0.01506` |
| `runall12` (joint `0–96`) | `20` steps (`11²×640` search) | $`t_3 = 0.95253`$ | `(0.03969, 0.04987)`, $`\sqrt{F} = 0.06373`$ | margin vs. ctrl `0.02089` (`high->all` gain `0.00622`, marg `0.00581`) |
| `rundeep12` (joint continuation) | `95` steps (`13²×768` search) | $`t_3 = 0.95551`$ | `(0.02594, 0.02684)`, $`\sqrt{F} = 0.03733`$ | margin vs. ctrl `0.04690` (`all->deep` gain `0.02640`, marg `0.02601`) |
| `rundeep01 / 21 / 31` (directional grid) | `17²×96 / 144 / 192` vs. `25²×144` (`11/12`) | $`\delta N`$: `0.02594` (all 5) | $`\delta\Pi`$: `0.02517 / 0.02674 / 0.02705` (vs. `0.02684`) | joint bound: `0.02816 / 0.02936 / 0.02961` (vs. `0.02942`); `9–48` share $`\in [0.83941, 0.83955]`$ |
| `runlast12` (restarted continuation) | `150` steps (`13²×768` search) | $`t_3 = 0.95623`$ | `(0.02212, 0.02388)`, $`\sqrt{F} = 0.03255`$ | abs $`\delta\Pi = 0.04240`$; `deep->last` gain `0.00478`, marg `0.00471` |

#### Table 8. Package 201: Joint Fourier Gram Obstruction & $`D_{\mathrm{rel}}`$ Decomposition, Re-Balanced Zero-Stress Shooting (`12` Series), and Quality Gates

| Run (`packet_201/raw/`) | $`\Pi`$ SV & Sorted-Norm Bounds | Separate Amp. / Joint Gram / Excess $`\sqrt{D_{\mathrm{rel}}}`$ | `9–48` Share of $`D_{\mathrm{rel}}`$ & `> 96` Share of $`\Pi`$ Amp. | Mean Stress & Full Quality Gates |
|---|---|---|---|---|
| `runbacklongA12` | sv `0.003957`, sort `0.012809` | `0.05580` / `0.06210` / `0.02726` | `0.7551` / `0.3125` | max $`\lvert T_{ij}\rvert = 0.182244`$, $`\min D = 0.75276`$, rev $`\Pi`$ `9.810e-09` |
| `runhigh12` / `runall12` | sv `0.002253` / `0.004480` | joint: `0.04532` / `0.04402` (exc `0.02669` / `0.02597`) | `9–48`: `0.7644` / `0.7672`; `> 96`: `0.3420` / `0.3591` | max $`\lvert T_{ij}\rvert = 0.182807 / 0.184127`$, rev $`\Pi`$ `9.816e-09 / 9.464e-09` |
| `rundeep12` | sv `0.000316`, sort `0.001772` | `0.02298` / `0.02942` / `0.01837` | `0.8395` / `0.5926` | max $`\lvert T_{ij}\rvert = 0.183664`$, $`\min D = 0.66282`$, rev $`\Pi`$ `7.537e-09` |
| `runlast12` | sv `0.000606`, sort `0.001805` | `0.02048` / `0.02578` / `0.01567` | `0.8809` / `0.5948` | max $`\lvert T_{ij}\rvert = 0.183249`$, $`\min D = 0.77362`$, rev $`\Pi`$ `7.231e-09` |
| `runextfreelongA12` (zero-stress base) | sv `0.117851`, sort `0.147141` | `0.21685` / `0.22878` / `0.07290` | `0.7354` / `0.0741` | $`(\delta N, \delta\Pi) = (0.06879, 0.42775)`$, $`\sqrt{F} = 0.43325`$, max $`\lvert T_{ij}\rvert = 0.000320`$ |
| `runpressure12` (`40` joint band steps) | sv `0.050563`, sort `0.088647` | `0.13867` / `0.14870` / `0.05370` | `0.7862` / `0.0463` | $`(\delta N, \delta\Pi) = (0.05809, 0.26772)`$, $`\sqrt{F} = 0.27395`$, max $`\lvert T_{ij}\rvert = 0.004798`$ |
| `runbalanced12` (6-param lattice rebalance) | sv `0.039488`, sort `0.084606` | `0.13371` / `0.14351` / `0.05211` | `0.7987` / `0.0513` | $`(\delta N, \delta\Pi) = (0.05505, 0.26188)`$, $`\sqrt{F} = 0.26761`$, max $`\lvert T_{ij}\rvert = 0.000358`$, marg `0.15206` |

---

## 6. Tier III — Exclusions, Rejected Controls, and Consolidated `OPEN` Ledger

In accordance with the strict preregistered negative-control discipline of Packages **198–201**, the following artifacts and over-interpretations are explicitly excluded:
- **Package 198 (`packet_198/REJECTED.md`):** Small error in $`\Pi`$ singular values or mean swept area alone is not a return; the explicit false-return witness `runeqrel12` at $`t = 0.872591`$ (`0.000359 < 0.001`) fails swept area (`2.75426`), loop-area map bound (`0.06053`), and current-clock gap ($`\ge 0.029638`$). Early searches (`common..release`, `fixed`) penalized the absolute final phasor argument despite nonzero initial twist; their `hol`/`peak` fields in `test*` runs are excluded from return bounds (superseded by relative-phase `rel`/`light`/`run*`). Coarse `testrelease01` failed $`D_4 = -0.003470 < 0`$ on slice 0 and was rejected (re-tested on `11/12/21`; `testrelease11/12` and `runrelease11/12` are the same preparation, not independent discoveries). Optimizer iterates hitting box walls (`4` or `25`) are not critical points, and lowering normalized $`\delta\Pi`$ by inflating $`\|\Pi_0\|_2`$ (`release`, $`E = 1634.2`$) does not transfer upon restoring $`E_{\mathrm{ref}}`$ (`runeqrelease12`).
- **Package 199 (`packet_199/REJECTED.md`):** Zero odd first derivative follows from $`\mathcal{B}`$-symmetry alone, and positive second-difference eigenvalues on the tested 24-mode subspace do not certify PDE Hessian positivity or orbital stability. Reducing loop-phase spread $`\sigma`$ (`inside`: `0.02383 -> 0.00110`) does not constitute field return, and fixed-address loop bounds do not apply under unknown transverse shifts. The transverse-area diagnostic $`g = \int F_{yz}^2/E`$ is neither a primary flux nor a topological index (and is nonzero even under exact half-cell symmetry). Two early adjoint debugging runs aborted before producing data due to complex-buffer offset and mixed real/complex branch bugs (fixed and audited by central differences before all four accepted runs). Neither zero mean stress, nor closed return, nor doubled-cell stability was achieved.
- **Package 200 (`packet_200/REJECTED.md`):** Four 1D axis slices (`y = 0.32`, `size = 0.32` for `longA` and `longE`) exited the main time-window predictor (`out` in `axes*`) without implying nonexistence. Both main-window `free` runs stalled at the upper boundary $`T = 1.4499...`$ (`max |T_ij| ~ 0.014`); the extended-window `extfree` runs (`T < 2`) were preregistered separately and are not counted in the main window. An isotropic or near-zero stress average over an open non-returning arc does not prove periodic-medium pressure or lattice equilibrium, and opposite signs of $`\|\Pi\|`$ change (`bulklongE`: `-11.4%` vs. `extfreelongE`: `+8.9%`) do not prove a continuous returning branch between them. One concurrent diagnostic attempt aborted on CUDA OOM and was discarded before cleanly re-running `spectrum.json`.
- **Package 201 (`packet_201/REJECTED.md`):** An early `torch.where` autodiff attempt on the phasor failed due to mismatched branch types (replaced by equivalent complex formulas in `adjoint.py`). Same-grid adjoint-vs-finite-difference agreement does not prove continuum grid convergence of the slope (the `low` slope drops more than `2x` between `11²×640` and `13²×768`). Optimizing joint $`F`$ does not minimize $`\sigma`$ (which rises on `low` and `deep`). Zero-transverse-mode output components cannot be attributed solely to dynamical mode transfer because preparation already populates `(0, 0)` at $`t = 0`$. On the coarse search grid, lattice rebalancing (`pressure -> balanced`) worsened direct error, whereas on verification grids after registration it lowered $`\sqrt{F}`$ (`0.27395 -> 0.26761`). Passing the narrow $`\Pi`$ singular-value filter on `deep`/`last` (`0.000316`/`0.000606`) is refuted by sorted-norm (`0.001805`), separate amplitude (`0.02048`), and joint Fourier Gram (`0.02578`) bounds; lattice point-group wavenumber permutations are not included in global registration.

#### Table 9. Consolidated `OPEN` Ledger Across Packages 198–201

| ID | Topic / Package | Established Boundary (Tier I / II) | Remaining `OPEN` Problem | Primary Archive Path |
|---|---|---|---|---|
| `198-O1` | Unconstrained transverse & gap preparations (198) | 8-strip longitudinal profiles at $`E_{\mathrm{ref}}`$ leave $`(\delta N, \delta\Pi) = (0.07880, 0.14594)`$ with $`\Pi`$ sv bound `0.01638`. | Independent transverse harmonics, polar-cap gap deformations, simultaneous per-loop phasor + field targeting, and broken half-cell symmetry remain open (tested in 199). | `packet_198/OPEN.md`, `packet_198/METHOD.md` |
| `198-O2` | Alternative initial classes, periods, & metrics (198) | Free-stress third-sweep bound $`E T > 24\pi S`$ and loop-area $`L^2`$ bound proved; no return found in the 8-strip family at $`\alpha = 0.04`$. | Existence or exclusion of closed return for other initial states, target isometry classes, flat-torus metrics, periods, and values of $`\alpha \neq 0.04`$ remain open. | `packet_198/OPEN.md`, `packet_198/BOUNDS.md` |
| `198-O3` | Continuous-time lower bounds & high-load limit (198) | Discrete-slice joint lower bound reaches `0.00835` on `runeqrel12`; high-load `release` ($`E = 1634.2`$) shrinks errors only under extreme transverse stress. | Continuous-in-time error lower bounds between recorded slices, irreversibility/regularity at late times, and any limiting branch as $`E \to \infty`$ remain open. | `packet_198/OPEN.md`, `packet_198/RESULT.md` |
| `198-O4` | Post-return Floquet, doubling, & elasticity (198) | No accepted third-sweep return candidate was produced in Package 198. | Subsequent return cycles, Floquet multipliers, real soft variations, period doubling, exchange/transverse stability, free-metric balance, and compressibility remain open. | `packet_198/OPEN.md`, `packet_198/FREEZE.md` |
| `199-O1` | Joint registration & lattice-geometry variation (199) | Adjoint transverse shooting reaches `(0.04559, 0.07858)` (`longA`) and `(0.04554, 0.07881)` (`longE`) on the fixed torus, with $`\Pi`$ sv bounds `0.01125`/`0.00943`. | Decoupling time error from spatial registration (using transported-address area conditions) and varying torus lengths/shapes at fixed $`E, P, Q`$ remain open (tested in 200). | `packet_199/OPEN.md`, `packet_199/GEOMETRY.md` |
| `199-O2` | Untested harmonics & large half-cell breaking (199) | All 24 tested odd-mode second-difference eigenvalues are positive (`0.14916..3.41997`); `longA` vs. `longE` difference `0.00023` is below grid shift `0.0008`. | Higher transverse wavenumbers, large half-cell symmetry breaking, joint profile–metric deformations, and other sweep times remain open. | `packet_199/OPEN.md`, `packet_199/METHOD.md` |
| `199-O3` | High-harmonic resolution & existence of an orbit (199) | All 30 verification runs pass geometry/budget/reversibility gates ($`\min D > 0.62`$, drift $`< 1.3\times 10^{-7}`$); no orbit passes `0.001`. | Spatial resolution limits as harmonic count grows, continuum existence/impossibility of an exact closed orbit, asymptotic irreversibility, and decay remain open. | `packet_199/OPEN.md`, `packet_199/RESULT.md` |
| `199-O4` | Floquet spectrum & other $`(\alpha, \text{torus})`$ (199) | Without a verified periodic orbit, linear stability around a dynamic cycle cannot be formulated. | Floquet spectrum, genuine soft variations, doubled-cell instabilities, and transfer to other $`\alpha`$ or torus geometries remain open. | `packet_199/OPEN.md`, `packet_199/REJECTED.md` |
| `200-O1` | High-band transverse-nonzero shooting (200) | On `runbacklongA12`, `56.0%` of direct $`\delta\Pi^2`$ lies in $`\lvert k_x\rvert > 48`$ and `16.7%` in zero transverse modes, with Fourier bound `0.05312`. | Releasing $`\lvert k_x\rvert = 25\text{–}48`$ and `49–96` with nonzero transverse numbers, equal-norm adjoint probes, and cross-band transfer checks remain open (tested in 201). | `packet_200/OPEN.md`, `packet_200/DIAGNOSTIC.md` |
| `200-O2` | Simultaneous stress balance & closed return (200) | Return shooting (`backlongA`, max $`\lvert T_{ij}\rvert = 0.1822`$) and zero-stress shooting (`extfreelongA`, max $`\lvert T_{ij}\rvert = 0.00032`$, $`\delta\Pi = 0.42775`$) diverge sharply. | Achieving simultaneous small return error and balanced mean stress, followed by next-cycle and doubled-cell exchange tests, remains open. | `packet_200/OPEN.md`, `packet_200/RESULT.md` |
| `200-O3` | Global no-go, other sweep counts, & continuous time (200) | Two-sided stress–flux band $`2\lvert q\rvert/\rho - 1 \le b_x \le 1 - G(q)/\rho`$ and open-endpoint action variation proved; zero lies inside the band on all tested arcs. | Other sweep integers, alternative target isometries, distant profile branches, other $`\alpha`$, continuous-time interval bounds, and exact zero-stress existence remain open. | `packet_200/OPEN.md`, `packet_200/GEOMETRY.md` |
| `200-O4` | Short-wavelength spatial discretization sensitivity (200) | Systematic spatial-grid shifts in $`\delta\Pi`$ exceed $`dt \to dt/2`$ temporal shifts across `backlongA/E` and `spectrum.json`. | Higher-resolution control of short longitudinal wavelengths ($`\lvert k_x\rvert > 48`$), continuum limit of spectral bounds, and lattice compressibility/Floquet spectra remain open. | `packet_200/OPEN.md`, `packet_200/METHOD.md` |
| `201-O1` | Decoupling $`9\text{–}48`$ correlation vs. $`> 96`$ amplitude (201) | Joint Fourier Gram bound (`0.02578` on `last12`) separates `88.1%` of $`D_{\mathrm{rel}}`$ in `9–48` from `59.5%` of $`\Pi`$ amplitude mismatch in `> 96`. | Building two independent adjoint directions for (1) `9–48` complex correlation and (2) `> 96` $`\Pi`$ amplitude, measuring their $`2\times 2`$ response matrix, and testing zero-transverse release remain open. | `packet_201/OPEN.md`, `packet_201/ANALYSIS.md` |
| `201-O2` | Continuum orbit existence & global lower bound (201) | 150-step joint shooting cuts $`\sqrt{F}`$ by `61.7%` (`0.08503 -> 0.03255`) with positive margins, yet `last12` remains above `0.001` (and Gram bound `0.02578`). | Existence or global lower bound for simultaneous $`(N, \Pi)`$ return across all initial data, continuum limit of finite-grid iterations, and lattice point-group wavenumber permutations remain open. | `packet_201/OPEN.md`, `packet_201/RESULT.md` |
| `201-O3` | Simultaneous re-balanced stress & return closure (201) | On `extfreelongA`, `pressure -> balanced` cuts $`\sqrt{F}`$ `0.43325 -> 0.26761` while keeping all six mean stresses $`< 0.000358`$. | Closing return simultaneously with zero mean stress, verifying whether stress constraints block the $`2\times 2`$ descent directions, and testing other sweep counts/metrics remain open. | `packet_201/OPEN.md`, `packet_201/JOINT.md` |
| `201-O4` | Dynamic period, second cycle, Floquet, & other $`\alpha`$ (201) | Directional grid separation on `deep` (`17²×96/144/192` vs. `25²×144`) stabilizes `9..48` share at `0.8394–0.8396`, but no closed orbit is yet verified. | Intrinsic dynamic period, zero cycle stress, second return cycle, doubled-cell exchange breaking, Floquet spectrum, other $`\alpha`$, and other topological sectors remain open. | `packet_201/OPEN.md`, `packet_201/RESOLUTION.md` |

---

## 7. Primary Archive Provenance and Independent Verification

> [Line omitted in this extract.]

```sh
shasum -a 256 -c SHA256SUMS_PAPER_LV.txt
PYTHONDONTWRITEBYTECODE=1 python3 -B verify_paper_lv.py
PYTHONDONTWRITEBYTECODE=1 python3 -B -O verify_paper_lv.py --self-test-tamper
```
