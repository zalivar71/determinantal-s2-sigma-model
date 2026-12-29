# Study LIII

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. Local notation, section and equation numbers belong to this study. Verify the action and the exterior in each argument. The common starting point is [A–C](../base/CORE.md). References to original tables and computations describe the source edition. A missing line is marked below.

## 1. Action, Field Kinematics, and Verification Architecture

All dynamical, static, and variational results in this monograph refer strictly to the unmodified, potential-free determinantal $`S^2`$ sigma-model action on four-dimensional Minkowski spacetime $`\mathbb{R}^{1,3}`$ (signature $`-+++`$, $`c = 1`$) and its spatial periodic reductions on $`T^2`$ and $`T^3`$,

```math
\mathcal{L}_\alpha(N, \partial N) = -\bigl[F_\alpha(D) - F_\alpha(b)\bigr], \qquad F_\alpha(D) = \frac{\sqrt{D} + \alpha D}{1 + 2\alpha}, \qquad N(t, x) \in S^2 \subset \mathbb{R}^3,
```

with parameter $`\alpha \ge 0`$, $`b = 1 - a^2 \in (0, 1]`$ (quiet uniform vacuum $`a = 0, b = 1`$, where $`F_\alpha(1) = (1 + \alpha)/(1 + 2\alpha)`$ and $`F'_\alpha(1) = \frac{1}{2}`$; co-rotating frame $`R_3(at)`$ with angular rate $`a \in [0, 1)`$ and $`Z = e_3 \times N`$). Writing $`X_i = \partial_i N`$, $`U = \partial_t N`$, pullback area 2-form $`\omega_{ij} = F_{ij} = N \cdot (X_i \times X_j)`$, $`B = \sum_i \lvert X_i\rvert^2`$, $`C_2 = \sum_{i < j}\omega_{ij}^2`$, and $`2\times 2`$ tangent-plane operator $`C = I + \sum_i X_i \otimes X_i`$ acting on $`T_N S^2`$ with $`A = \det C = 1 + B + C_2`$, the Lorentzian determinantal invariant and field equation on the admissibility domain $`D > 0`$ are

```math
D = -\det(\eta_{\mu\nu} + \partial_\mu N \cdot \partial_\nu N) = A - U \cdot \mathrm{adj}(C)\,U, \qquad c(D) = 2 F'_\alpha(D) = \frac{D^{-1/2} + 2\alpha}{1 + 2\alpha}, \qquad \pi = c(D)\,\mathrm{adj}(C)\,U,
```

```math
P_N\,\partial_\mu\bigl[c(D)\,\mathrm{adj}\bigl(I + \partial N\,\partial N_\eta^{\mathsf{T}}\bigr)\,\partial^\mu N\bigr] = 0,
```

where the $`2\times 2`$ tangent-plane matrix inside $`\mathrm{adj}`$ is $`I + \sum_i X_i \otimes X_i - U \otimes U`$ and $`P_N = I - N \otimes N`$. On a periodic torus, the conserved energy relative to rest is $`E = \int[\pi\cdot U + F_\alpha(D) - F_\alpha(1)]`$, momentum is $`P_i = -\int \pi\cdot X_i`$, internal charge is $`Q = \int N \times \pi`$, and the co-rotating work functional is $`W = E - a Q_3 - [F_\alpha(b) - F_\alpha(1)]\mathrm{Vol}`$ (whose static reduction at $`U = a Z`$ is $`I = \int[F_\alpha(D) - F_\alpha(1 - a^2)]`$ with $`D = A - a^2 Z^{\mathsf{T}}\mathrm{adj}(C)\,Z \ge (1 - a^2)A`$).

Throughout this monograph:
- **Tier I (Continuum Theorems):** Analytical theorems, algebraic obstructions, and interval-certified continuum proofs derived strictly from the unmodified action with explicit hypotheses, synchronized verbatim with the sealed `RESULT.md`, `OPEN.md`, and `REJECTED.md` boundaries of Packages 190–193.
- **Tier II (Verified Certificates, Tables 1–8):** Every numeric token in every row and column of Tables 1–8 is sign-sensitively bound by `verify_paper_liii.py` directly against primary JSON files inside `PAPER_LIII_PRIMARY_INPUTS.zip`, with strict outward-only rounding (`floor` on lower bounds, `ceil` on upper bounds) for certified interval enclosures and thresholds.
- **Tier III (Exclusions & `OPEN` Ledger, Section 6 & Table 9):** Every rejected numerical artifact, invalidated interpretation, and open continuum or dynamical problem across Packages 190–193 is documented explicitly with verified `packet_190..193/` archive provenance.

---

<a id="p190"></a>
## 2. Periodic Cell Invariants, Pure-Root Bloch Correctors, Modulations, and Non-Abelian Defect Orbits (Package 190)

### Tier I — Exact Continuum Results

**Theorem 2.1 (Two-Point Orbit Reconstruction, Primary/Secondary Homotopy Classification, and Exact Rank-4 Average-Form Criterion).**
*Let $`N : \mathcal{D} \to S^2`$ be a smooth map on a periodic domain (or spacetime history) with two-point kernel $`K(x, y) = N(x)\cdot N(y)`$, pullback metric $`G_{\mu\nu} = \partial_\mu N\cdot\partial_\nu N`$, and area 2-form $`\omega = N^*\sigma`$ ($`\int_{S^2}\sigma = 4\pi`$):*
1. *(Complete $`O(3)`$/$`SO(3)`$ reconstruction vs. insufficiency of single-point jets.) On any countable dense grid, sequentially selecting pivot points that increase the Gram rank up to $`\ell \le 3`$ produces a positive definite $`\ell\times\ell`$ Gram block $`A`$ and inner-product columns $`c(x)`$ satisfying $`K(x, y) = c(x)^{\mathsf{T}} A^{-1} c(y)`$, which determines $`N`$ uniquely up to global $`O(3)`$ isometry (and up to $`SO(3)`$ upon adding a single orientation sign bit for $`\ell = 3`$). Conversely, all single-point scalar jet invariants of all orders together with all single-point target moments $`\langle N^{\otimes k}\rangle`$ fail to fix $`N`$ up to isometry (explicit counterexample: permuting disjoint identical flat-ended meridional excursions with unequal spacing preserves $`G`$, $`\omega = 0`$, and every target moment while altering $`K`$). For every smooth map, $`\mathrm{rank}\,G \le 2`$, $`\omega_{ij}\omega_{kl} = G_{ik}G_{jl} - G_{il}G_{jk}`$, $`d\omega = 0`$, and $`\omega \wedge \omega = 0`$ pointwise.*
2. *(Homotopy sectors on $`T^2`$ and $`T^3`$.) On $`T^2`$, the primary flux integer $`c = [\omega/(4\pi)] \in \mathbb{Z}`$ classifies homotopy classes completely. On $`T^3`$, fixing the primary flux vector $`c = (c_1, c_2, c_3) \in \mathbb{Z}^3`$ leaves a secondary homotopy torsor over $`\mathbb{Z}/(2\gcd(c)\mathbb{Z})`$ (reducing to the Hopf integer $`H = \int_{T^3} A \wedge dA/(4\pi)^2 \in \mathbb{Z}`$, $`dA = \omega`$, when $`c = 0`$; for $`c \neq 0`$, no canonical absolute integer linking exists without a basepoint).*
3. *(Exact rank-4 spatial-average criterion.) Writing $`E_i = \omega_{0i}`$ and $`B = (\omega_{23}, \omega_{31}, \omega_{12})`$, the Pfaffian of the spatially averaged 2-form on $`T^3`$ satisfies $`\langle E\rangle\cdot\langle B\rangle = -\sum_i \mathrm{cov}(E_i, B_i)`$ and vanishes identically for static maps, $`c = 0`$ maps, uniform drifts, global target rotations, and 2D-independent histories. On a given spatial slice with constant average flux $`\bar B_i = 4\pi c_i/(L_j L_k)`$ and free tangent velocity $`U`$,*

```math
\bar E \cdot \bar B = \bigl\langle N \cdot \bigl(U \times dN(\bar B)\bigr)\bigr\rangle,
```

   *so rank `4` of the spatial average is achievable (with $`D > 0`$ via $`U = \varepsilon\,dN(\bar B) \times N`$) **if and only if** $`dN(\bar B) \not\equiv 0`$. By contrast, on a fixed periodic torus any single linear variation $`\delta\omega = d\ell`$ ($`\ell_i = N\cdot(V \times \partial_i N)`$) has $`\delta\bar B = 0`$ and hence $`\mathrm{rank}(\delta\bar\omega) \le 2`$, whereas two-scale slow modulation $`\delta\Omega = d_X\langle\ell\rangle`$ can attain rank `4` whenever $`\mathrm{span}\{\langle\ell(V)\rangle\}`$ has dimension at least `2` across four independent slow coordinates.*

**Theorem 2.2 (Degree Lower Bounds, Exact Pure-Root Holomorphic Flat Bands and Theta Corrector, and Small $`\alpha`$ Primitive-Cell Local Minimality).**
*Consider static periodic maps on $`T^2`$ (area $`S`$, degree $`m`$) or $`T^3`$ (primary flux vector $`J = (\omega_{23}, \omega_{31}, \omega_{12})`$) for $`\alpha \ge 0`$:*
1. *(Exact topological energy lower bounds.) Since $`B \ge 2\lvert j\rvert`$ ($`j = \omega_{12}`$) and $`\sqrt{A} \ge 1 + \lvert j\rvert`$ on $`T^2`$, and $`B \ge 2\lvert J\rvert`$ on $`T^3`$,*

```math
W \ge 4\pi\lvert m\rvert + \frac{\alpha}{1 + 2\alpha}\frac{(4\pi m)^2}{S}\quad(\text{on } T^2), \qquad \frac{W}{\mathrm{Vol}} \ge \lvert\langle J\rangle\rvert + \frac{\alpha}{1 + 2\alpha}\lvert\langle J\rangle\rvert^2\quad(\text{on } T^3).
```

   *For $`\alpha > 0, m \neq 0`$, equality on $`T^2`$ is impossible for any smooth map (constant nonzero Jacobian would make $`T^2 \to S^2`$ a covering). For $`\alpha = 0`$, equality requires (anti-)holomorphicity, attained for every $`\lvert m\rvert \ge 2`$ by elliptic functions and strictly unattained (infimum $`4\pi`$) for $`\lvert m\rvert = 1`$ (proved by a stereographic $`\varepsilon/z`$ disk cap glued at cost $`O(\varepsilon^2)`$).*
2. *(Exact $`4m`$ pure-root flat Bloch bands and analytic corrector.) At $`\alpha = 0`$, near any smooth holomorphic degree $`m > 0`$ map on $`T^2`$ (or its $`z`$-independent 3D stack), $`J v = N \times v`$, $`N_y = J N_x`$, $`j = \lvert N_x\rvert^2 = \lvert N_y\rvert^2`$, $`A = (1 + j)^2`$, $`M = I`$, and $`\sqrt{A} - 1 - j = \lvert N_x + J N_y\rvert^2/(\sqrt{A} + 1 + j)`$, giving the exact second variation*

```math
\delta^2 W = \int\left[\frac{\lvert(\nabla_x + J\nabla_y)V\rvert^2}{1 + j} + \lvert\partial_z V\rvert^2\right]
```

   *(and its Hermitian Bloch twist $`\nabla \mapsto \nabla + i\kappa`$ for all real quasimomenta $`\kappa`$, precluding any negative mode on every multiple torus at $`\alpha = 0`$). Because $`E = N^* TS^2`$ has degree $`2m > 0`$, $`\bar\partial`$ on $`E`$ has zero cokernel and exact complex kernel dimension $`2m`$ uniformly for every flat unitary twist $`(\kappa_x, \kappa_y)`$; combining conjugate blocks produces **exactly $`4m`$ flat bottom branches** with $`\omega^2 = \kappa_z^2`$ (identically `0` in 2D) and countably many gapped upper branches with directional group velocity norm $`\le 1`$. On the square degree-2 cell with complex coordinate $`z_0 = x + iy`$ and $`w = \sqrt{2}\,\vartheta_4(\pi z_0/L\mid i)^2/\vartheta_1(\pi z_0/L\mid i)^2 - 1`$, the explicit periodic corrector*

```math
Z = \frac{\pi}{L}\frac{\vartheta'_1(\pi z_0/L)}{\vartheta_1(\pi z_0/L)} + \frac{2\pi i y}{L^2}, \qquad \chi = \frac{L^2}{2\pi}(\mathrm{Re}\,Z\,N_x + \mathrm{Im}\,Z\,N_y), \qquad (\nabla_x + J\nabla_y)\chi = -N_x,
```

   *cancels the frozen longitudinal stiffness $`\langle j/(1 + j)\rangle > 0`$ (`0.132438637`) identically to `0` under $`V = N_x + i\delta\chi`$. Moreover, along $`z`$, every smooth family of flat static solutions parameterized by $`z \mp t`$ is an exact 3+1 solution, and pure-root planar shifts $`u(t, z)`$ have exact restricted excess density $`(1 + j)[\sqrt{\det(I + j H/(1 + j))} - 1]`$, $`H = u_z u_z^{\mathsf{T}} - u_t u_t^{\mathsf{T}}`$ (requiring normal-complement elimination $`-\frac{1}{2}\langle Q f, R Q f\rangle`$ for fourth-order head-on collisions).*
3. *(Small $`\alpha`$ continuation and local minimality on the primitive square cell.) On the square degree-2 map, coordinate inversion and the two joint half-shifts (which descend to orthogonal $`\pi`$-rotations on $`S^2`$, enforcing $`\langle N\rangle = 0`$) eliminate the entire 8-dimensional kernel at $`\alpha = 0`$ (2 translations, 3 rotations, 3 Möbius height gradients), so the implicit function theorem in Hölder spaces $`C^{2,\gamma} \to C^{0,\gamma}`$ produces a smooth symmetric stationary branch for all sufficiently small $`\alpha > 0`$. On the primitive cell, the first-order reduced cost $`\alpha\int j^2`$ along Möbius boosts $`h`$ has second derivative $`\int j^2(20 h^2 - 4)`$ with pushforward sphere weight $`\propto \sqrt{(1 - X^2)(1 - Z^2)}\,dS`$, mean weight $`\le \langle(1 + Y^2)/2\rangle = 2/3`$, and exact moment lower bounds*

```math
\bigl\langle X^2\sqrt{(1 - X^2)(1 - Z^2)}\bigr\rangle \ge \bigl\langle X^2\sqrt{1 - X^2}(1 - Z^2)\bigr\rangle = \frac{1}{2}\int_0^1 x^2\sqrt{1 - x^2}(1 + x^2)\,dx = \frac{3\pi}{64} > \frac{2}{15}, \qquad \bigl\langle Y^2\sqrt{(1 - X^2)(1 - Z^2)}\bigr\rangle \ge \langle Y^4\rangle = \frac{1}{5},
```

   *so all three normalized moments strictly exceed `1/5` ($`\ge 9\pi/128`$ for $`X, Z`$ and $`\ge 3/10`$ for $`Y`$). Hence the primitive square cell is a **strict local minimum modulo the 5 exact symmetries** for all sufficiently small $`\alpha > 0`$ (without covering period doubling, where the $`\alpha = 0`$ kernel is larger).*

**Theorem 2.3 (Exact Meridional & Time-Running Cell Classes, Long-Wave Pulsation Speed vs. Finite $`k`$ Instability, and Exact Spiral Spectrum & Counter-Wave Expansion).**
1. *(Static meridional class and instability.) The ansatz $`N = (\sin f(x)\cos qy, \sin f(x)\sin qy, \cos f(x))`$ satisfies the longitude equation identically and admits exact periodic zero-mean sign-changing area solutions for all $`\alpha \ge 0`$ via the strictly decreasing first integral $`c_* = [\sqrt{(1 + h)/(1 + v^2)} + \alpha(1 + h)(1 - v^2)]/(1 + 2\alpha)`$ ($`v = f' > 0, h = q^2\sin^2 f`$). At $`q = 0.45, L_x = \pi/q, L_y = 2\pi/q`$ ($`\alpha = 0, 0.04`$), $`\min v > q`$ forces $`N\cos\tau + e_\varphi\sin\tau`$ to have strictly negative second variation on both the primitive and doubled cells.*
2. *(Periodic time-running pulsation and subluminal long-wave speed.) The ansatz $`N = (\cos f\cos qx, \cos f\sin qx, \sin f)`$, $`f = f(t, y)`$, satisfies $`D = A(1 + f_y^2 - f_t^2)`$ ($`A = 1 + q^2\cos^2 f`$) with conserved $`E + F_\alpha(1) = [\sqrt{A/(1 - v^2)} + \alpha A(1 + v^2)]/(1 + 2\alpha)`$ ($`v = f_t`$) and smooth $`T`$-periodic time-running orbits whenever $`E + F_\alpha(1)`$ exceeds the rest maximum. In the invariant modulation sector $`h(t)e^{iky}`$, the symplectic monodromy matrix $`S_k`$ satisfies $`S_0 = \begin{pmatrix}1 & -T'(E)\\ 0 & 1\end{pmatrix}`$ ($`T'(E) = -\oint df/(M v^3) < 0`$) and*

```math
\mathrm{tr}\,S_k = 2 + k^2 T'(E)\int_0^T A c\,v^2\,dt + O(k^4), \qquad c_{\mathrm{slow}}^2 = -\frac{T'(E)}{T^2}\int_0^T A c\,v^2\,dt > 0,
```

   *which is strictly subluminal ($`c_{\mathrm{slow}}^2 < 1`$) for the benchmark start ($`q = 0.5, f(0) = 0.45, v(0) = 0.63`$ at $`\alpha = 0, 0.04`$), while finite wavenumbers exit the stability interval with $`\mathrm{tr}\,S_k > 2`$ (witnessed numerically at $`k = 32/37`$ by midpoint-monodromy and 4-cycle integration, not interval-certified, showing that long-wave stability misses finite $`k`$ parametric instability).*
3. *(Exact spiral spectrum and nonlinear counter-wave expansion.) On the rank-1 equatorial spiral $`\varphi = q x + a t`$, $`P = q^2 - a^2`$, $`B = 1 + P > 0`$, $`\beta = c'(B)/c(B) = -[2B(1 + 2\alpha\sqrt{B})]^{-1}`$, co-moving perturbation variables $`(\psi, z)`$ have exact constant-coefficient symbols $`(H, \mu) = (\eta + 2\beta p\otimes p, 0)`$ and $`(B\eta - p\otimes p, -P)`$ with zero Bloch corrector. For timelike spirals ($`a^2 > q^2`$, e.g. $`q = 0.5, a = 0.75`$), both spatial blocks are positive definite, yielding one gapless phase branch, one gapped latitudinal branch with gap $`\sqrt{(a^2 - q^2)/(1 + q^2)}`$, and causal group velocities $`\lvert v_g\rvert \le 1`$ (whereas static spirals $`a = 0, q \neq 0`$ are linearly unstable with $`\omega^2 = (K_x^2 + B\lvert K_\perp\rvert^2 - q^2)/(1 + q^2) < 0`$ inside the ellipsoid). For counter-propagating $`\psi`$ and $`z`$ trains of amplitude $`\varepsilon`$, the $`O(\varepsilon^2)`$ ($`\psi z`$) and $`O(\varepsilon^3)`$ ($`\psi^2 z`$) coefficients are governed by exact hyperbolic Taylor differentiation of $`(CT)_t = (CY)_y`$ and $`[C((A + Y^2)z_t - T Y z_y)]_t = [C((A - T^2)z_y + T Y z_t)]_y + C(D_0 - 1)z`$ on fixed smooth intervals.*

**Theorem 2.4 (Non-Abelian Orbit Homotopy Groups and Ambiguity of Unspecified Defect Work).**
*Let $`G = T^d \times SO(3)`$, $`\Gamma \subset G`$ be the full pattern stabilizer, $`H \subset \mathbb{R}^d \times SU(2)`$ its preimage, and $`H_0`$ the identity component of $`H`$.*
1. *(Exact orbit homotopy groups.) The bundle sequence yields*

```math
\pi_1(G/\Gamma) = \pi_0(H), \qquad \pi_2(G/\Gamma) = \pi_1(H_0), \qquad \pi_3(G/\Gamma) = \mathbb{Z}/\mathrm{im}\bigl[\pi_3(H_0) \to \pi_3(SU(2))\bigr].
```

   *For every nonconstant smooth periodic map, two non-collinear target values eliminate pure target stabilizers, making $`H_0`$ contractible, so $`\pi_2(G/\Gamma) = 0`$ and $`\pi_3(G/\Gamma) = \mathbb{Z}`$. Specifically: constant map $`(0, \mathbb{Z}, \mathbb{Z})`$; 1D spiral $`(\mathbb{Z}_2, 0, \mathbb{Z})`$; meridional runner $`(\mathbb{Z}\times\mathbb{Z}_2, 0, \mathbb{Z})`$; generic primitive map $`(\mathbb{Z}^d\times\mathbb{Z}_2, 0, \mathbb{Z})`$; and the square degree-2 holomorphic cell and its small $`\alpha`$ symmetric branch have the **non-Abelian** fundamental group*

```math
\pi_1(G/\Gamma) = \bigl\langle u, v, c \;\big|\; c^2 = 1,\; c\text{ central},\; [u, v] = c \bigr\rangle, \qquad \pi_2(G/\Gamma) = 0, \qquad \pi_3(G/\Gamma) = \mathbb{Z},
```

   *because the lifts of the two orthogonal half-shift $`\pi`$-rotations anti-commute in $`SU(2)`$.*
2. *(Contrasting defect-work regimes.) On the static equatorial spiral, $`\varphi = qx + m\arg(y + iz)`$ is an exact exterior solution for every $`\alpha \ge 0`$ with logarithmic excess per unit length $`2\pi F'_\alpha(1 + q^2) m^2 \ln R + O(1)`$ (and $`4\pi F'_\alpha(1 + q^2)\ln R + O(1)`$ for an opposite unit pair; equatorial minimum on annuli, though unstable in full $`S^2`$). By contrast, on the pure-root ($`\alpha = 0`$) holomorphic degree $`m`$ background, $`N_0(\xi + B\log\xi/(2\pi i))`$ realizes a single-valued outer dislocation with **identically zero excess density** $`\sqrt{A} - 1 - j \equiv 0`$ relative to oriented area, while smooth periodic filling of the core solid torus is obstructed by Stokes' theorem (degree $`\pm m`$ on meridian $`\times`$ period). On the constant-map orbit, spherical shells of degree $`d`$ grow linearly ($`\ge 4\pi\lvert d\rvert + 4\pi\alpha d^2/[(1 + 2\alpha)r^2]`$ per $`dr`$, opposite pairs $`\Theta(R)`$), while $`\pi_3`$ textures have finite isolated excess and identically zero interaction when disjoint. Hence homotopy labels alone do not determine a universal pair potential without fixing core fillability, boundary class, and background stability.*

### Tier II — Primary-Verified Data Tables (Package 190)

#### Table 1. Package 190: Pure-Root Theta Corrector, $`2\times 1`$ Anti-Periodic Ritz & Finite-Difference Curvature ($`\alpha = 0.04`$), Free Growth, and Relaxation Control

| Benchmark / Case | Parameters | Primary Metric A | Primary Metric B | Control / Residual |
|---|---|---|---|---|
| Theta corrector (`correct.json`) | $`n = 16 / 32 / 64`$, $`\alpha = 0`$ | frozen: `0.132438639` / `0.132438637` / `0.132438637` | corrected: `5.324e-07` / `1.234e-16` / `3.679e-26` | mass `0.159154943`, sup `3.281e-12` ($`n = 64`$) |
| $`2\times 1`$ anti-periodic Ritz (`ritz-48-10`) | $`n = 48`$, $`\alpha = 0.04`$, sector `10` | Ritz 1, 2: `-0.000222335`, `-0.000222335` | FD `h = 0.001 / 0.0005`: `-0.000222265`, `-0.000222316` | $`r_1 = 9.311\times 10^{-11}`$, res `5.035e-05` |
| $`2\times 1`$ anti-periodic Ritz (`ritz-80-10`) | $`n = 80`$, $`\alpha = 0.04`$, sector `10` | Ritz 1, 2: `-0.000195259`, `-0.000195259` | FD `h = 0.001 / 0.0005`: `-0.000195155`, `-0.000195229` | $`r_1 = 7.332\times 10^{-10}`$, res `4.424e-05` |
| $`2\times 1`$ anti-periodic Ritz (`ritz-128-10`) | $`n = 128`$, $`\alpha = 0.04`$, sector `10` | Ritz 1, 2: `-0.000185979`, `-0.000185979` | FD `h = 0.001 / 0.0005`: `-0.000185867`, `-0.000185942` | $`r_1 = 8.555\times 10^{-10}`$, res `4.223e-05` |
| Primitive vs. checkerboard (`ritz-80-00 / 11`) | $`n = 80`$, $`\alpha = 0.04`$, sectors `00` / `11` | `00` Ritz 1: `-3.435e-13` (5 near-zero modes) | `11` Ritz 1: `0.00147956`, FD `0.00147958` | `00` FD `7.994e-09`; `11` res `4.162e-04` |
| Free anti-periodic release (`negative-48/80/128-1`) | $`t = 0 \to 48`$, $`h = 0.005`$, $`\alpha = 0.04`$ | `n = 48`: `1.263427`, `n = 80`: `1.230149` | `n = 128`: `1.218823` (start `0.999986`) | end deg `3.996046` ($`n = 128`$), $`\min D = 1.000152`$ |
| Relaxed vs. unrelaxed control (`cont-80-0-1 / 1-1`) | $`n = 80`$, $`\alpha = 0.04`$, $`t = 16`$ | $`W`$: `25.341229` $`\to`$ `25.340499`, shift `0.005392` | relaxed drift `3.985e-11` (single cell) | unrelaxed double-cell drift `0.003677` |

#### Table 2. Package 190: Modulated Pulsation Floquet Traces, Counter-Propagating Spiral Wave Trains, 3D Rank-4 Stack, and Spiral Defect Excess

| Benchmark / Case | Parameters | Primary Metric A | Primary Metric B | Control / Scaling |
|---|---|---|---|---|
| Pulsation monodromy (`mono-0.0 / 0.04`) | $`k = 32/37 \approx 0.864865`$, $`n = 8192`$ | $`\alpha = 0`$: $`T = 9.554427`$, $`\mathrm{tr}(k) = 2.399975`$ | $`\alpha = 0.04`$: $`T = 9.536830`$, $`\mathrm{tr}(k) = 2.428867`$ | det err `7.749e-14` / `4.219e-14` |
| Pulsation 4-cycle free growth (`pulse-test-128-*`) | $`n = 128`$, $`n_y = 74`$, $`t = 4T`$ | $`\alpha = 0`$: $`df(4T) = 10.833785`$ | $`\alpha = 0.04`$: $`df(4T) = 11.725436`$ | $`\min D = 0.561964`$ / `0.558736` |
| Counter-wave trains 8-per (`waves-96`, `jet` 8-per) | $`n = 96`$, $`\varepsilon = 0.02`$, $`t = 6`$, $`\alpha = 0 / 0.04`$ | $`\lvert C_{11}\rvert`$: `0.057732` (err `0.002950`) / `0.058547` (`0.002946`) | $`\lvert C_{21}\rvert`$: `0.008740` (err `0.000523`) / `0.008919` (`0.000510`) | pred `11`: `0.057646` / `0.058460`; `21`: `0.008736` / `0.008914` |
| Counter-wave trains 16-per (`waves-64`, `jet` 16-per) | $`n = 64`$, $`\varepsilon = 0.02`$, $`t = 6`$, $`\alpha = 0 / 0.04`$ | $`\lvert C_{11}\rvert`$: `0.032055` (err `0.006807`) / `0.032520` (`0.006798`) | $`\lvert C_{21}\rvert`$: `0.002425` (err `0.001231`) / `0.002473` (`0.001198`) | pred `11`: `0.031919` / `0.032382`; `21`: `0.002422` / `0.002470` |
| 3D rank-4 deformed stack (`cell-rank-36-*` / `stack-48`) | $`36^3`$ ($`t = 8`$) / $`48^3`$ ($`t = 6`$, `both`) | `rank` $`\mathrm{Pf}(0) = 0.00112601`$, $`\mathrm{Pf}(8) = -0.00012431`$ ($`\alpha = 0`$) | $`\alpha = 0.04`$: $`\mathrm{Pf}(8) = -0.00012541`$, deg `1.975063` | `stack-48`: $`\mathrm{Pf}(0) = -7.957\times 10^{-5}`$, $`\mathrm{Pf}(6) = -5.707\times 10^{-6}`$ |
| Equatorial spiral defects (`defect-24-0.0 / 0.04`) | $`n = 24`$, $`q = 0.5`$, $`R = 4 \to 32`$ | $`\alpha = 0`$: single `9.504286`, slope `2.808534` (exact `2.809926`) | $`\alpha = 0.04`$: single `9.607137`, slope `2.833188` (exact `2.834494`) | pair slope `5.663763` / `5.710629` |

---

<a id="p191"></a>
## 3. Interval-Certified Bloch Splitting, Triangular Third-Moment Instability, Supercells, and Boundary Traces (Package 191)

### Tier I — Exact Continuum Results

**Theorem 3.1 (First-Order Holomorphic Band Splitting and Interval-Certified $`2\times 1`$ Square-Cell Instability for Small $`\alpha > 0`$ at Rest).**
*Set $`\alpha = \varepsilon > 0`$ and $`a^2 = r\varepsilon`$ ($`r \ge 0`$ fixed) on a degree $`m > 0`$ holomorphic manifold on $`T^2`$ with fundamental period lattice $`l, l\tau`$ ($`l^2\mathrm{Im}\,\tau = (4\pi)^2`$):*
1. *(Exact first-order reduced functional with normal-complement elimination.) Expanding $`I = \int[F_\alpha(D) - F_\alpha(1 - a^2)]`$ around $`\varepsilon = 0`$ (subtracting $`4\pi m`$) at a critical point of the restricted potential $`\mathcal{V}_r`$ (so $`\mathrm{grad}\,V \perp \ker K_0`$, making the normal first-order deformation equation $`K_0 Y = -\mathrm{grad}\,V`$ solvable) and eliminating $`Y`$ along any smooth holomorphic curve with tangent $`h`$ and acceleration $`b`$ ($`I_0'''[h, h, \cdot] = -K_0 b`$) yields the exact reduced potential and second-variation identity*

```math
\mathcal{V}_r = \int\left(j^2 + \frac{r}{2} N_3^2\right), \qquad V''[h, h] + I_0'''[Y, h, h] = V''[h, h] + V'[b] = (\mathcal{V}_r)''[h, h],
```

   *with unit kinetic metric at $`\varepsilon = 0`$. On the $`4m`$-dimensional Bloch flat-band bundle (for $`m = 2`$, two theta-section spinor components $`P_0, P_1`$), the leading-order slow-time ($`\sqrt{\varepsilon}\,t`$) gyroscopic pencil in the limit $`\varepsilon \downarrow 0`$ at fixed $`r`$ is $`\ddot h + \sqrt{r}\,G\dot h + K_r h = 0`$, where $`G_{ij} = 2\langle h_i, e_3 \times h_j\rangle`$ and $`K_r = \mathrm{Hess}\,\mathcal{V}_r`$. For $`a = 0, \alpha > 0`$ under free torus area scaling $`x \mapsto \lambda x`$, $`\partial_\lambda W < 0`$ everywhere in $`m \neq 0`$, so $`\inf_{\text{area}} W = 4\pi\lvert m\rvert`$ ($`\lvert m\rvert \ge 2`$) is strictly unattained at finite area.*
2. *(Interval-certified continuum instability of the square degree-2 cell on $`2\times 1`$.) On the square lattice ($`\tau = i, l = 4\pi`$), deform the base holomorphic pair $`(P_0, Q_0), (P_2, Q_2)`$ by adding $`t i[(P_1, Q_1) + \sigma(P_3, Q_3)]`$ to row 1 and $`\sigma`$ times the same term to row 2 ($`\sigma = \pm 1`$), which flips sign under $`x \mapsto x + 1`$. Writing $`\lvert\det\rvert^2 = u + v t + w t^2 + \cdots`$ and $`g = \lvert P_0\rvert^2 + \lvert P_2\rvert^2 = e + f t + g_2 t^2`$, the second derivative of $`j^2`$ is $`32 e^{-4}[v^2 + 2uw - 8uv(f/e) + u^2(10(f/e)^2 - 4g_2/e)]`$. Directed-rounding FP64 interval evaluation on $`2048^2`$ nodes (theta truncation tail $`< 10^{-22}`$, degree-20 exponential remainder $`< 10^{-18}`$) combined with analytic-strip continuation ($`\lvert\mathrm{Im}\rvert \le 0.004`$, second-derivative modulus $`< 10^{14}`$, Fourier aliasing error $`\le 4\times 10^{14}/[\exp(2\pi\cdot 0.004\cdot 2048) - 1] < 10^{-6}`$) certifies*

```math
-0.012500 < \left\langle\frac{d^2(j^2)}{dt^2}\right\rangle_{\sigma = +1} < -0.012497, \qquad 0.120573 < \left\langle\frac{d^2(j^2)}{dt^2}\right\rangle_{\sigma = -1} < 0.120576.
```

   *Therefore, for **every sufficiently small $`\alpha > 0`$ at rest** (and in an open neighborhood of $`r = a^2/\alpha \ge 0`$ and lattice deformations), the square degree-2 stationary branch is **strictly unstable on the $`2\times 1`$ doubled period**. Because the joint half-shift $`T`$ along $`x`$ satisfies $`T^2 = -\mathrm{Id}`$ on the real anti-periodic space and preserves the quadratic form, $`h`$ and $`Th`$ are orthogonal with equal negative values, guaranteeing **at least two** negative directions on $`2\times 1`$ (and at least four on $`2\times 2`$, plus open neighborhoods of negative Bloch twists by continuity).*

**Theorem 3.2 (Triangular Degree-2 Cell Nonzero Third Moment, Weak-Rotation Tilt Instability, and Odd-Index Real Growth Criterion).**
*For the equilateral triangular degree-2 holomorphic cell ($`\tau = \frac{1}{2} + i\frac{\sqrt{3}}{2}`$), the four branch points form a regular tetrahedron on $`S^2`$ with vertices $`(\pm 1/\sqrt{3}, \pm 1/\sqrt{3}, \pm 1/\sqrt{3})`$ of fixed sign product, zero mean $`\langle N\rangle = 0`$, and isotropic second moment $`\langle N_i N_j\rangle = \delta_{ij}/3`$:*
1. *(Nonzero third moment and exact signature at $`\Gamma`$.) The pushforward measure is proportional to $`[\prod_v (1 - v\cdot N)]^{-1/2}\,dS`$, whose radicand contains an odd term $`\pm 8XYZ/(3\sqrt{3})`$, proving $`t = \langle XYZ\rangle \neq 0`$ (all other third moments vanish by half-shifts). For general rotation axis $`n \in S^2`$, the first derivative of $`\frac{1}{2}\langle(n\cdot N)^2\rangle`$ along the three Möbius height gradients is $`-2t(n_2 n_3, n_1 n_3, n_1 n_2)`$; it vanishes at $`n = e_3`$, while its linearization in the two axis tilt angles yields a rank-2 mixed tilt Hessian block $`B`$. Eliminating the three positive Möbius height gradients ($`h = (20/3 - 4)\langle j^2\rangle = \frac{8}{3}\langle j^2\rangle > 0`$) produces the tilt Schur complement $`-r^2 B^{\mathsf{T}}(h I + O(r))^{-1} B`$, so for every sufficiently small $`r > 0`$ at $`\Gamma`$ (fixed $`r > 0`$, $`\varepsilon \downarrow 0`$), $`K_r`$ has **exact signature `(2 negative, 3 positive, 3 zero)`** (with orientation-dependent energy shift)*

```math
\Delta \mathcal{V}_r(n) = -\frac{2 r^2 t^2}{h}\bigl(n_1^2 n_2^2 + n_1^2 n_3^2 + n_2^2 n_3^2\bigr) + O(r^3),
```

   *strictly favoring tetrahedral vertex axes over coordinate axes.*
2. *(Odd-index real growth criterion.) At any Bloch character possessing a real structure under which $`K_r`$ is real symmetric and $`G`$ is real skew-symmetric (for instance via coordinate inversion composed with complex conjugation), whenever $`K_r`$ is invertible ($`\det K_r \neq 0`$) on the active subspace and has **odd** negative index, $`\det(\lambda^2 I + \lambda\sqrt{r}\,G + K_r)`$ is strictly negative at $`\lambda = 0`$ and positive as $`\lambda \to +\infty`$, unconditionally forcing at least one **strictly positive real growth rate** $`\lambda > 0`$ (realized numerically at $`(1/96, 0)`$ and $`(1/96, 1/96)`$ for $`r = 0.01`$ on $`n = 28, 40`$ quadrature, not interval-certified, where the $`12\times 12`$ scan missed the unstable pocket).*

**Theorem 3.3 (Exact Static Stack Dispersion, Group-Velocity Causality vs. Unstable-Sheet Superluminality, and 3D Fixed-Torus Energy Bound).**
1. *(Exact $`a = 0`$ stack dispersion for all $`\alpha \ge 0`$.) On any $`z`$-independent stationary stack in co-rotating coordinates, $`K = K_\perp + \kappa_z^2 T`$ with $`T = c(D)\,\mathrm{adj}(C - a^2 Z Z^{\mathsf{T}})`$ and $`H(\omega, \kappa) = K(\kappa) - i\omega[A'(\kappa) - A'(\kappa)^*] - \omega^2 M`$. At $`a = 0`$, $`T = M`$ identically, giving **without small $`\alpha`$ expansion***

```math
\omega_j^2(\kappa_x, \kappa_y, \kappa_z) = \kappa_z^2 + \lambda_j(\kappa_x, \kappa_y), \qquad K_\perp h_j = \lambda_j M h_j,
```

   *real for all modes iff $`\kappa_z^2 \ge \max(0, -\lambda_{\min})`$. Whenever $`K \ge 0`$ across all Bloch twists, principal-symbol convexity forces $`\lvert v_g\rvert \le 1`$ in every direction; conversely, on the real continuation $`\kappa_z^2 > -\lambda_j`$ above any negative band $`\lambda_j < 0`$, the axial group component obeys $`\lvert\partial\omega/\partial\kappa_z\rvert = \lvert\kappa_z\rvert/\omega > 1`$ (group artifact of an unstable background without superluminal signal front). On the 5-mode low-energy space of a locally stable small $`\alpha`$ stack, the 2-mode translation block separates by half-shift characters from the 3-mode rotation block, giving angular phase speeds $`v_j^2 = \cos^2\theta + d_j(\varphi)\sin^2\theta`$ and splitting $`v_+^2 - v_-^2 = \sin^2\theta\sqrt{(C_{11} - C_{22})^2 + 4\lvert C_{12}\rvert^2}`$.*
2. *(3D zero-flux Hopf lower bound on a fixed torus.) For every smooth zero-flux ($`c = 0`$) map on a fixed 3-torus with first nonzero wavenumber $`k_{\min} > 0`$,*

```math
(4\pi)^2\lvert H\rvert \le \frac{\|B\|_2^2}{k_{\min}}, \qquad I \ge \frac{\alpha}{1 + 2\alpha}\|B\|_2^2,
```

   *while homothety scaling $`\lambda`$ of a fixed nonconstant map with $`\int C > 0`$ (equivalently, differential rank `2` on a nonempty open set) has a finite minimum along $`\lambda \in (0, \infty)`$ for $`\alpha > 0`$ (diverging as $`\lambda^{-1}`$ at $`\lambda \downarrow 0`$ and $`\lambda`$ or $`\lambda^3`$ at $`\lambda \to \infty`$), yet a compact insertion on a uniform background translates into arbitrarily large tori at literally constant work.*

**Theorem 3.4 (Boundary-Trace Destruction, Fixed-Outer-Trace Boundedness, and $`-\infty`$ Excess Infimum at Fixed Relative Homotopy).**
*Consider variational excess $`W_{\mathrm{ex}} = I_{\mathrm{field}} - I_{\mathrm{pat}}`$ on disks of radius $`R`$ (or on $`\mathbb{R}^2`$ / $`\mathbb{R}^3`$):*
1. *(Unconstrained boundary traces and fixed-outer-trace comparison.) With fixed smooth boundary traces of uniformly bounded arc-length derivative on $`\partial B_R`$ (and fixed core holes) and unrestricted $`S^2`$ interior fillings, $`0 \le \inf I_{\mathrm{field}} \le C(1 + R)`$ and $`\inf W_{\mathrm{ex}} = -\pi R^2\bar w_{\mathrm{pat}} + O(R)`$ (background annihilation). Under a common fixed outer trace and a uniform energy bound inside core annuli $`[r_0, 2r_0]`$ ($`\alpha > 0, D \ge b A`$), changing interior hole traces changes the infimum by at most $`O(1)`$ uniformly in hole separation. At $`a \neq 0`$, the rotation axis reduces the connected dynamical symmetry group to $`SO(2)`$ (breaking the full non-Abelian quiet group).*
2. *(Unbounded below excess even at fixed relative homotopy on the unstable square branch.) On the small $`\alpha`$ square branch of Theorem 3.1(2) (sufficiently small $`\alpha > 0`$ and $`r = a^2/\alpha`$ near `0`), multiplying the negative anti-periodic mode by a smooth cutoff equal to `1` on an $`M\times M`$-period square and `0` outside a fixed-width collar produces a variation in the **same relative homotopy class** with $`\Delta W = -c_0 t^2 M^2 + O(t^2 M) + O(t^3 M^2)`$ ($`c_0 > 0`$). Placing such patches arbitrarily far from any fixed cores or traces forces*

```math
\inf_{\text{fixed rel. homotopy}} W_{\mathrm{ex}} = -\infty,
```

   *unconditionally ruling out a well-defined global pair potential from excess minima on the unstable square background (and similarly on its 3D stack, including $`\pi_3 = 1`$ insertions).*

### Tier II — Primary-Verified Data Tables (Package 191)

#### Table 3. Package 191: Certified $`2\times 1`$ Square Interval Enclosure, 144-Character Band Scans, and Triangular Weak-Rotation Odd-Index Growth

| Benchmark / Case | Parameters | Primary Metric A | Primary Metric B | Outward Bound / Status |
|---|---|---|---|---|
| Square $`2\times 1`$ enclosure (`enclosure.json`) | $`2048^2`$, deg-20 exp, quad err $`< 10^{-6}`$ | $`\sigma = +1`$: raw `-0.0124985593` | $`\sigma = -1`$: raw `0.1205748014` | outward $`\sigma = +1 \in [-0.012500, -0.012497]`$, $`\sigma = -1 \in [0.120573, 0.120576]`$ |
| Square 144-char scan (`bands-square-28`) | $`n = 28`$, $`\tau = i`$, $`r = 0 / 0.01`$ | $`\langle j^2\rangle = 0.032884077`$; `50` / `59` neg pts | $`\min\mu`$: `-0.0050346` / `-0.0066343` | max growth `0.070955` / `0.076294` |
| Rectangle 144-char scan (`bands-rectangle-28`) | $`n = 28`$, $`\tau = 1.4 i`$, $`r = 0 / 0.01`$ | $`\langle j^2\rangle = 0.038188288`$; `94` / `101` neg pts | $`\min\mu`$: `-0.0167567` / `-0.0188881` | max growth `0.129448` / `0.110521` |
| Oblique shear 144-char (`bands-shear-32`) | $`n = 32`$, $`\tau = 0.5 + i`$, $`r = 0 / 0.01`$ | $`\langle j^2\rangle = 0.031323033`$; `0` / `5` neg pts | $`\min\mu`$: `-1.98e-17` / `-0.0013556` | max growth `3.00e-09` / `0.003526` |
| Triangle 144-char (`bands-triangle-28`) | $`n = 28`$, $`\tau = 0.5 + i\sqrt{3}/2`$, $`r = 0 / 0.01`$ | $`\langle j^2\rangle = 0.030765823`$; `0` / `1` neg pts | $`\min\mu`$: `-6.35e-17` / `-1.627e-05` | `0` growth pts on $`12\times 12`$ (`1.02e-15`) |
| Triangle fine twist (`small-triangle-28 / 40`) | $`r = 0.01`$, $`(1/96, 0)`$ vs. $`(0, 1/96)`$ | $`(1/96, 0)`$: $`\mu_1 = -6.39143\times 10^{-6}`$, $`\mu_2 = 9.21366\times 10^{-6}`$ | real growth `0.0001037918` ($`n = 28`$, `40`) | $`(0, 1/96)`$: $`\mu_1 = 9.19682\times 10^{-6}`$, growth `2.07e-13` ($`n = 40`$) |

#### Table 4. Package 191: Supercell Dynamics, Oblique Lattice Candidate, 3D Tilted Modes, 3D Hopf Insertion, and Boundary-Trace Relaxation

| Benchmark / Case | Parameters | Primary Metric A | Primary Metric B | Control / Residual |
|---|---|---|---|---|
| $`2\times 1`$ free evolution (`free-21-48-0.0/0.02-1`) | $`n = 48`$, $`\alpha = 0.04`$, $`t \le 560`$, $`a = 0 / 0.02`$ | $`a = 0`$: $`d_x`$: `0.169530 -> 1.503644` (`t = 248`) $`\to`$ `0.200826` $`\to`$ `0.388162` | $`a = 0.02`$: `0.169530 -> 1.496188` (`t = 240`) $`\to`$ `0.448489` $`\to`$ `1.440823` | degree `4`, $`\min D > 1.0003`$ |
| Oblique relaxation (`restart/lattice-21/22-48-0.0`) | $`n = 48`$, $`\alpha = 0.04, a = 0`$, $`2\times 1`$ / $`2\times 2`$ | $`W`$: `50.716377` / `101.432754` (exact `2x`) | shift `(L, L/2)`: `9.702e-06` / `5.207e-06` | shift `(L, 0)`: `1.556480`, res `6.33e-09` / `6.98e-09` |
| 3D oblique 4-mode test (`oblique-16 / 22 / 32-1`) | $`\alpha = 0.04`$, $`8L\times L\times 4L`$, $`t \le 28`$ | max err `(1/8, 4)`: `0.101834` / `0.048435` / `0.019303` | max err `(1/16, 0)`: `0.003925` / `0.001965` / `0.000822` | $`n = 32`$ $`\min D = 1.00714`$, chord `0.2276` |
| 3D zero-flux Hopf (`torus-48-4.5` / `fine-64-6.0`) | $`\alpha = 0.04, a = 0`$, $`L = 4.5 / 6.0`$ | `L = 4.5`: $`H = 0.984398`$, $`W = 75.973258`$, rms `0.5310` | `L = 6.0`: $`H = 0.984488`$, $`W = 75.897824`$, rms `0.5388` | res `1.080e-04` / `4.507e-05` |
| 3D doubled control (`doubled-40-0.0`) | $`40^3 \to 80^3`$, $`L = 4.5`$, `9` test dirs | $`H`$: `0.979074` $`\to`$ `7.832590`, min of `9`: `0.097253` | $`\Delta W = -4.797\times 10^{-6}`$ vs. `8x` copy | $`\min D = 1.00055`$, chord `0.8745` |
| Fixed-trace boundary (`trace-u/c`, `order-uv/vu-32-1`) | $`n = 32`$, $`R = L`$, $`\alpha = 0.04, a = 0`$ | `u`: ex `-1.087561`; `c`: ex `1.915368` (bg `73.738936`) | `uv`: ex `3.275225`; `vu`: ex `0.283982` (bg `68.468446`) | different outer traces; chord `0.245–0.605` |

---

<a id="p192"></a>
## 4. 3D Hopf Visibility Rank, Pure-Root Instability on Flat 3-Tori, and Relative Motions (Package 192)

### Tier I — Exact Continuum Results

**Theorem 4.1 (Exact Visibility Rank, Zero Symmetry / Target-Flow Response, and Schur Compliance Matrix).**
*Let $`n : T^3 \to S^2`$ be a smooth map on an arbitrary flat 3-torus with zero primary fluxes ($`c = [n^*\sigma/(4\pi)] = 0`$) and nonzero Hopf invariant $`H \neq 0`$. With $`X_i = \partial_i n`$, $`Z = e_3 \times n`$, co-rotating velocity $`X_0 = a Z`$, and 4-row linear visibility functional $`L_\mu(V) = \langle V\cdot b_\mu\rangle`$ ($`b_\mu = X_\mu \times n`$, $`b_0 = -a\,\mathrm{grad}_{S^2} n_3`$, Gram matrix $`G_{\mu\nu} = \langle b_\mu\cdot b_\nu\rangle = \langle X_\mu\cdot X_\nu\rangle`$):*
1. *(Full variational rank `3` at $`a = 0`$, `4` at $`a \neq 0`$.) Over all smooth tangent variations $`V`$, $`\mathrm{rank}\,L = 3`$ when $`a = 0`$ and $`\mathrm{rank}\,L = 4`$ when $`a \neq 0`$ (any linear dependence $`\partial_u n = \Omega \times n`$ forces $`u = \Omega = 0`$ since $`n`$ is surjective, pure-shift invariance factors $`n`$ through a zero-degree $`T^2`$ map contradicting $`H \neq 0`$, and joint screw invariance $`n(x, y, z) = \mathrm{Rot}_\Omega(2\pi m z) f(x, y)`$ likewise forces $`\deg f = 0`$ and $`H = 0`$). For a general time-dependent slice, row `0` is independent iff $`n_t`$ is not a constant linear combination of $`X_i`$ on that slice.*
2. *(Exact vanishing on equilibrium symmetries, divergence-free target flows, and nontrivial cover characters.) All translations ($`s_i = \langle\sigma(X_j, X_i)\rangle = 0`$ by $`c = 0`$, $`t = -a\langle\partial_j n_3\rangle = 0`$) and all target rotations ($`\Omega \times n`$) have zero spatial visibility $`s = 0`$ (and axial phase also has $`t = 0`$). More strongly, **every divergence-free target vector field** ($`\iota_V\sigma = dh`$ by $`H^1(S^2) = 0`$) gives $`s = 0`$ **for any primary class ($`c`$ arbitrary)** (with $`t = -a\langle V_3\rangle`$). On any finite cover (e.g., period doubling), every variation transforming by a nontrivial character has identically $`L = 0`$ on the doubled cell (even when each half carries a large local signal).*
3. *(Exact Schur compliance matrix.) When the second variation $`K \ge 0`$ on a fixed torus has a positive spectral gap orthogonal to $`Z_0 = \ker K`$, let $`U = L Z_0 \subset \mathrm{im}\,L`$ and $`\Pi`$ be the orthogonal projector onto $`U^\perp \subset \mathrm{im}\,L`$ (the orthogonal complement inside $`\mathrm{im}\,L`$). Then for every target $`y \in \mathrm{im}\,L`$,*

```math
\min_{L V = y}\frac{1}{2}(V, K V) = \frac{1}{2}(\Pi y)^{\mathsf{T}}\bigl[\Pi L K^+ L^* \Pi\bigr]^{-1}(\Pi y),
```

   *where $`K^+`$ vanishes on $`Z_0`$ and the inverse is taken on $`U^\perp \subset \mathrm{im}\,L`$. Finite static compliance has rank $`\dim U^\perp = \mathrm{rank}\,L - \dim U`$ while the singular pole $`L(K + \varepsilon)^{-1} L^*`$ has residue rank $`\dim U`$; in particular, when $`Z_0`$ is exhausted by exact symmetries, the soft/singular rank is `0` while finite static compliance has full rank on $`\mathrm{im}\,L`$. Whenever $`K`$ has a negative direction inside $`\ker L`$, the quadratic minimization is unbounded below for every target $`y \in \mathrm{im}\,L`$ and formal matrix inversion certifies no minimum.*

**Theorem 4.2 (Unconditional Pure-Root Static No-Go Theorem on Flat 3-Tori and Quantitative $`\alpha`$-Threshold).**
*Let $`n : T^3 \to S^2`$ be any smooth static map on any flat 3-torus with $`c = 0, H \neq 0`$, singular values $`\sigma_1, \sigma_2`$ of $`dn`$, $`B = \sigma_1^2 + \sigma_2^2`$, $`C = \sigma_1^2\sigma_2^2`$, $`D = 1 + B + C`$, and conformal target vector fields $`Y_i = \mathrm{grad}_{S^2} n_i`$ ($`i = 1, 2, 3`$):*
1. *(Exact conformal trace identity.) Summing the second variations along the three conformal flows cancels all metric-acceleration terms identically, giving for every $`\alpha \ge 0`$ at rest ($`a = 0`$)*

```math
\sum_{i=1}^3 K[Y_i, Y_i] = \bigl\langle 4 F''_\alpha(D)(B + 2C)^2 + 8 F'_\alpha(D) C\bigr\rangle = \frac{8\alpha\langle C\rangle - \bigl\langle(\sigma_1^2 - \sigma_2^2)^2 D^{-3/2}\bigr\rangle}{1 + 2\alpha}.
```

2. *(Pure-root static no-go theorem on every flat 3-torus.) At $`\alpha = a = 0`$, **no smooth static critical zero-flux Hopf map on any flat 3-torus has nonnegative second variation**, even on the primitive period. Indeed, $`\sum_i K[Y_i, Y_i] \ge 0`$ forces horizontal conformality $`\sigma_1 = \sigma_2`$ everywhere, reducing the pure-root Euler–Lagrange equation to the harmonic map equation $`\Delta n + \lvert dn\rvert^2 n = 0`$; stress conservation $`\mathrm{div}(\sigma^2 T \otimes T) = 0`$ makes regular fibers closed geodesics $`\nabla_T T = 0`$ of constant rational direction on an open regular patch, and real-analytic regularity extends $`\partial_T n \equiv 0`$ globally to all of $`T^3`$, contradicting $`H \neq 0`$ by Theorem 4.1(1).*
3. *(Quantitative lower bound on $`\alpha`$ and pure-root homothety obstruction.) Every stable static zero-flux Hopf cell at $`a = 0`$ obeys*

```math
\alpha \ge \frac{\bigl\langle(B^2 - 4C) D^{-3/2}\bigr\rangle}{8\langle C\rangle} \ge 0,
```

   *where strict positivity ($`> 0`$) of the right-hand side holds whenever horizontal conformality ($`B^2 = 4C`$ a.e.) is excluded (automatic at $`\alpha = 0`$ by part 2, whereas excluding horizontal conformality at finite $`\alpha > 0`$ is a separate condition); this excludes any smooth $`C^2`$-convergent zero-flux Hopf limit inside a compact nondegenerate lattice family as $`\alpha, a \to 0`$ (with static-work nonnegativity for $`a \neq 0`$). Moreover, under lattice homothety $`\lambda`$ ($`D_\lambda = d + x + y`$, $`d = b + a^2 n_3^2`$, $`x = B_a/\lambda^2`$, $`y = C/\lambda^4`$, $`B_a = \sum(\lvert X_i\rvert^2 - a^2(\partial_i n_3)^2) \ge b B`$), the log-derivative of cell work is proportional to $`\langle(3d + 2x + y)/\sqrt{D_\lambda} - 3\sqrt{b} + \alpha[3(d - b) + x - y]\rangle`$; because $`x^2 \ge 4 d y`$ implies $`(3d + 2x + y)^2 - 9d(d + x + y) = 3d(x - y) + (2x + y)^2 \ge 3dx + 13dy > 0`$, the pure-root term is strictly positive for every nonconstant map at every $`a \in [0, 1)`$, excluding free-period equilibrium at $`\alpha = 0`$.*

**Theorem 4.3 (Finite-Time Zero-Cost 4-Row Relative Motions on a Single Map).**
*On a flat 3-torus of side $`\ell = 12`$, take four disjoint $`xy`$-disks of radius `1` (extended along $`z`$, degrees $`q = (1, 1, -1, -1)`$, with disks 1 and 2 carrying identical profiles), two disjoint $`yz`$-disks (extended along $`x`$, degrees $`(1, -1)`$), and a disjoint smooth $`H = 1`$ Hopf ball, with constant $`e_3`$ outside ($`c = 0, H = 1`$). Assign initial velocities $`-\beta\partial_y n`$ and $`+\beta\partial_y n`$ ($`0 < \beta < 1`$) inside disks 1 and 2 and zero elsewhere ($`C - \beta^2 X_y X_y^{\mathsf{T}} \ge I \implies D > 0`$, zero total momentum and internal charge).*
1. *(Exact $`4\times 4`$ visibility determinant.) With $`g = 4\pi/\ell^2`$ and individual tube translations $`T_{ji}`$, the four combinations $`T_{1y}`$, $`(T_{1x} + T_{2x})/2`$, $`T_{5y}`$, and $`(T_{1x} - T_{2x})/2`$ produce rows $`(1, 0, 0, 0)`$, $`(0, -1, 0, 0)`$, $`(0, 0, -1, 0)`$, and $`(0, 0, 0, \beta)`$ in units of $`g`$, yielding exact determinant modulus*

```math
\lvert\det L_{\mathrm{rel}}\rvert = \beta g^4 \qquad \left(\text{normalized }\det = \beta = \frac{1}{4}\text{ at }\beta = \frac{1}{4}\right).
```

2. *(Exact zero-cost family before front contact and independence of $`H`$.) Translating any tube together with its canonical data preserves $`E, Q, P`$ identically before support overlap; by finite propagation speed and local hyperbolic solvability for sufficiently small $`\beta > 0`$, this generates a smooth finite-time family of exact free solutions with identically zero work difference and nonzero visibility determinant. Removing the Hopf ball changes $`H`$ to `0` without altering the four rows, proving that $`H \neq 0`$ is not the cause of this finite-time effect. Conversely, any smooth nonconstant traveling curve $`N = \gamma(z - t)`$ solves the full PDE at every $`\alpha \ge 0`$ with $`D = 1`$ and arbitrary functional freedom yet has visibility rank `1` ($`s_z = -t, s_x = s_y = 0`$) and $`H = 0`$.*

**Theorem 4.4 (Conditional Wave Pencil, Free-Basis Variation, and Non-Exclusion of Longitudinal Modes).**
*Around any co-rotating equilibrium ($`b > 0`$), the quadratic action is $`\frac{1}{2}\langle v_t, M v_t\rangle + \langle v_t, T v\rangle - \frac{1}{2}\langle v, K v\rangle`$ with strictly positive $`M = 2F'_\alpha A - 4F''_\alpha(A u_0)(A u_0)^{\mathsf{T}}`$ ($`A = \mathrm{adj}\,C`$, equilibrium velocity $`u_0 = a Z`$) and strictly elliptic $`K`$ on smooth compact maps (by rank-1 convexity of the minor vector $`[I \mid (I - a^2 Z Z^{\mathsf{T}})^{-1/2} X]`$). For $`A(\omega, k) = K(k) - i\omega G(k) - \omega^2 M`$ ($`G = T - T^*`$), Schur reduction on $`P = \ker K(0)`$ along $`(\omega, k) = \delta(c, \hat n)`$ yields*

```math
A_{\mathrm{eff}} = \delta P D_1 P + \delta^2 P\bigl[K_2 - i c G_1 - c^2 M - D_1 K_0^+ D_1\bigr]P + O(\delta^3), \qquad D_1 = K_1 - i c G_0.
```

*Although closedness of the induced 2-form makes the spatial curl $`i k \times s`$ identically divergence-free ($`k\cdot(k \times s) = 0`$), neither $`dF = 0`$ nor conservation of $`(c, H)`$ enforces displacement incompressibility $`\mathrm{div}\,u = 0`$: longitudinal diffeomorphism modes $`v = \cos(k x_1) X_1`$ remain admissible with strictly positive kinetic inertia. Even under cubic symmetry, isotropic transverse speeds require an unforced algebraic relation $`C_{11} - C_{12} - 2 C_{44} = 0`$, and on symmetry-only zero modes $`L P v = 0`$ pushes the averaged 2-form trace $`\delta F`$ to order $`O(\delta^2)`$.*

### Tier II — Primary-Verified Data Tables (Package 192)

#### Table 5. Package 192: 3D Zero-Flux Hopf Cell Relaxation, Hemisphere Homotopy Certificates, Pure-Root Collapse, and Primitive-Period Schur Compliance

| Benchmark / Case | Parameters | Primary Metric A | Primary Metric B | Control / Status |
|---|---|---|---|---|
| Quiet Hopf cell (`cell0-48 / 56 / 64`, `proof0-64`) | $`L = 4.5, \alpha = 0.04, a = 0`$ | $`W`$: `75.973258` / `75.102526` / `74.507645` | $`H_h`$: `0.984398` / `0.987988` / `0.990505` | `proof0-64` margin `0.705700`, res `7.262e-05` |
| Rotating Hopf cells (`cell1-48`, `cell5-48`) | $`L = 4.5, \alpha = 0.04`$, $`a = 0.02 / 0.2`$ | `a = 0.02`: $`W = 75.973143`$, $`H_h = 0.984398`$ | `a = 0.2`: $`W = 75.962319`$, $`H_h = 0.984384`$ | $`\min D = 1.000058`$ / `0.960453` |
| Reduced $`\alpha`$ & pure-root (`cell6-56/64`, `cell7-48`) | $`L = 4.5, a = 0.02`$, $`\alpha = 0.02 / 0`$ | $`\alpha = 0.02`$: $`W = 55.148643`$ / `54.434512`, $`H_h = 0.983658`$ ($`n = 64`$) | `small6-64` margin `0.700074`; `cell7-48` ($`\alpha = 0`$): $`W = 0`$ | pure-root collapses ($`H_h = -1.78\times 10^{-42}`$) |
| Primitive compliance (`test0-40-0 / 48-0`) | $`L = 4.5, \alpha = 0.04, a = 0`$, `odd = 0` | `n = 40`: $`\lambda_{1,2} = 0.012781, 0.012787`$, $`y`$-price `0.122548` | `n = 48`: $`\lambda_{1,2} = 0.032978, 0.032978`$, $`y`$-price `0.333397` | `n = 48` bare `163.537, 127.967`; $`x`$-price `46.285` |
| Rotating primitive (`test1-48-0`, `test5-48-0`) | $`n = 48`$, $`\alpha = 0.04`$, $`a = 0.02 / 0.2`$ | `a = 0.02`: $`\lambda_{1,2} = -1.98\times 10^{-8}, 0.0003773`$, $`t`$-price `0.972142` | `a = 0.2`: $`\lambda_{1,2} = -9.87\times 10^{-6}, 0.031679`$, $`t`$-price `1.001748` | `hard` `-1.98e-08` / `-9.87e-06` (near grid zero) |

#### Table 6. Package 192: $`2\times 1\times 1`$ Alternating Counter-Rotation Instability, Reduced $`\alpha`$ Controls, and 4-Row Compensated-Disk Quadrature

| Benchmark / Case | Parameters | Primary Metric A | Primary Metric B | Control / Status |
|---|---|---|---|---|
| Quiet odd mode (`alt48`, `shape48`) | $`n = 48`$, $`L = 4.5, \alpha = 0.04, a = 0`$ | $`\lambda = -0.0649466`$, FD `-0.06494660`, res `1.093e-05` | $`\lvert s\rvert = 0.277163`$, rot `0.829022`, sym `0.001183` | $`\Delta W(0.008) = -1.585\times 10^{-6}`$, $`\min D = 1.000424`$ |
| Quiet odd mode (`alt56`, `shape56`) | $`n = 56`$, $`L = 4.5, \alpha = 0.04, a = 0`$ | $`\lambda = -0.0596662`$, FD `-0.05966614`, res `2.379e-05` | $`\lvert s\rvert = 0.272728`$, rot `0.832254`, sym `0.000637` | $`\Delta W(0.008) = -1.366\times 10^{-6}`$, $`\Delta W(0.016) = +1.021\times 10^{-6}`$ |
| Quiet odd mode (`alt64`, `shape64`) | $`n = 64`$, $`L = 4.5, \alpha = 0.04, a = 0`$ | $`\lambda = -0.0575362`$, FD `-0.05753614`, res `4.967e-05` | $`\lvert s\rvert = 0.269780`$, rot `0.835511`, sym `0.000351` | $`\Delta W(0.008) = -1.257\times 10^{-6}`$, $`\Delta W(0.016) = +1.948\times 10^{-6}`$ |
| Rotating odd modes (`test1-48-1`, `test5-48-1`) | $`n = 48`$, $`\alpha = 0.04`$, $`a = 0.02 / 0.2`$ | `a = 0.02`: $`\lambda_1 = -0.0649516`$, $`\lambda_2 = -0.0648278`$ | `a = 0.2`: $`\lambda_1 = -0.0654186`$, $`\lambda_2 = -0.0531887`$ | work Hessian sign only (gyroscopic pencil open) |
| Reduced $`\alpha`$ odd control (`thin56`, `thin64`) | $`L = 4.5, \alpha = 0.02, a = 0.02`$, $`n = 56 / 64`$ | `n = 56`: $`\lambda = -0.0966205`$, sym `0.963183`, $`\lvert s\rvert = 0.048419`$ | `n = 64`: $`\lambda = -0.0095366`$, sym `0.998965`, $`\lvert s\rvert = 0.001078`$ | mode character shifts to symmetry; not transferred |
| Compensated-disk det (`disk64 / 128 / 256 / 512`) | $`\beta = 1/4`$, normalized by $`g = 4\pi/\ell^2`$ | `n = 64 / 128`: `0.2411731` / `0.2477613` | `n = 256 / 512`: `0.2494383` / `0.2498594` | exact `0.25`; err `8.827e-03 -> 1.406e-04` ($`O(n^{-2})`$) |

---

<a id="p193"></a>
## 5. Alternating Rearrangements, Degenerate Infimum $`16\pi^3\alpha/(1 + 2\alpha)`$, Counter-Rotating Helices, and Free-Volume Bounds (Package 193)

### Tier I — Exact Continuum Results

**Theorem 5.1 (Degenerate Cross-Section Collapse, Exact Infimum $`16\pi^3\alpha/(1 + 2\alpha)`$, and Unconditional Hopf Loop-Capture Error Bound).**
*Consider smooth zero-flux maps on $`T^3`$ with longitudinal period $`l`$ ($`x \in \mathbb{R}/l\mathbb{Z}`$) and square transverse cross-section of side $`\varepsilon > 0`$ ($`y, z \in \mathbb{R}/\mathbb{Z}`$ in material coordinates), $`F = n^*\sigma`$, $`f = F/(4\pi)`$, and global potential $`dA = f`$ with transverse periods $`p(x) = (p_y(x), p_z(x))`$ ($`p'_j = \int_{T^2} f_{xj}`$):*
1. *(No cross-section stationarity at $`F_{yz} = 0`$ and exact integer-node geometry.) When $`F_{yz} = 0`$ pointwise, $`D = d + c/\varepsilon^2`$ ($`d \ge b, c \ge 0`$), and the material work density $`[\varepsilon\sqrt{\varepsilon^2 d + c} - \varepsilon^2\sqrt{b} + \alpha(c + \varepsilon^2(d - b))]/(1 + 2\alpha)`$ has strictly positive $`\varepsilon`$-derivative whenever $`c > 0`$ or $`d > b`$, excluding stationary width $`\varepsilon > 0`$ and leaving limiting cost $`\frac{\alpha}{1 + 2\alpha}\int c`$ as $`\varepsilon \downarrow 0`$. Moreover, $`H = \oint(p_z dp_y - p_y dp_z)`$, and because each slice image has zero area, $`p(x)`$ moves strictly along straight lines connecting lattice nodes of $`\mathbb{Z}^2`$, forcing integer back-and-forth passes along both axes whenever $`H \neq 0`$.*
2. *(Exact degenerate infimum for $`\lvert H\rvert = 2`$.) For every period-1 loop on $`S^2`$ with oriented area fraction $`p \pmod{1}`$, lifting through the Hopf fibration with constant connection $`\mathrm{Im}(z^* z') = 2\pi p`$ yields $`\int\lvert n'\rvert^2 = 4\int(\lvert z'\rvert^2 - \lvert z^* z'\rvert^2) \ge 16\pi^2\{p\}(1 - \{p\})`$. By Cauchy–Schwarz on $`F_{xj}`$,*

```math
\int c \ge 16\pi^2 \sum_{j \in \{y, z\}} \int_0^l \bigl[(p'_j)^2 + \{p_j\}(1 - \{p_j\})\bigr]\,dx,
```

   *so every unit integer coordinate pass costs at least $`32\pi^2\int_0^1 \sqrt{u(1 - u)}\,du = 4\pi^3`$, and any nonzero $`H`$ requires at least four passes. Conversely, with free longitudinal period $`l > 0`$ and free square cross-section side $`\varepsilon > 0`$, four polar passes $`n = (\sin f\cos\varphi, \sin f\sin\varphi, \cos f)`$ ($`\varphi = 2\pi m\cdot(y, z) + \chi`$, $`\lvert f'\rvert = 1`$, $`f`$ alternating $`0 \to \pi`$ and $`\pi \to 0`$) with increments $`(1, 0), (0, -1), (-1, 0), (0, 1)`$ achieve $`c = 0, H = +2`$ and approach $`4 \times 4\pi^3`$ arbitrarily closely after flat-end smoothing and $`\varepsilon \downarrow 0`$, proving*

```math
\inf_{\substack{F_{yz}=0,\;c=0,\;\lvert H\rvert=2 \\ a=0,\;\text{free }l,\varepsilon>0}} W = \frac{16\pi^3\alpha}{1 + 2\alpha} \qquad (\alpha > 0,\;\text{strictly unattained at }\varepsilon > 0).
```

   *On this 4-pass construction, independent pass shifts and phase rotations preserve work identically before contact (including at $`a \neq 0`$) with visibility rank `3` at $`a = 0`$ and `4` at $`a \neq 0`$; however, for $`\alpha > 0`$, shift kinetic inertia diverges as $`\varepsilon^{-2}`$ while phase inertia stays $`O(1)`$, driving the kinetically normalized 4th visibility channel to $`O(\varepsilon)`$.*
3. *(Unconditional loop-capture error bound without assuming $`F_{yz} = 0`$.) For any smooth zero-flux map of finite work $`W`$ on a shrinking square cross-section at $`\alpha > 0`$, writing $`h = (f_{xy}, f_{xz})`$, $`g = f_{yz}`$, and decomposing $`A`$ into zero and nonzero transverse harmonics ($`\|A_\perp\|_2 \le \|g\|_2/(2\pi)`$, $`\|A_x\|_2 \le \|h - \bar h\|_2/(2\pi)`$) with $`(4\pi)^2\alpha(\|h\|_2^2 + \varepsilon^{-2}\|g\|_2^2) \le (1 + 2\alpha)W`$ proves*

```math
\left\lvert H - \oint(p_z dp_y - p_y dp_z)\right\rvert \le \frac{1}{\pi}\|g\|_2\|h - \bar h\|_2 \le \frac{\varepsilon(1 + 2\alpha) W}{32\pi^3\alpha}.
```

**Theorem 5.2 (Counter-Rotating Cylindrical Helix Mechanism and Real-Analytic Obstruction to Flat-Gap Stationary Gluing).**
*In the complementary $`k_x = 0`$ harmonic projection along a short period $`x \pmod{1}`$, let $`h = \langle f_{yz}\rangle_x`$ and $`p = \langle A_x\rangle_x`$ ($`-\partial_i p = \langle f_{xi}\rangle_x`$):*
1. *(Exact $`k_x = 0`$ helicity projection and single-axis span bound.) Integrating by parts gives $`H_{k_x = 0} = 2\int_{T^2} p h\,dy\,dz`$ (disjoint from the Theorem 5.1 transverse-mean contribution at $`c = 0`$). For any single-turn map with a single smooth oriented rotation axis $`d(y, z)`$, $`n(x, y, z) = \mathrm{Rot}_{d(y,z)}(2\pi x) u(y, z)`$, necessarily $`p = -d\cdot u/2 + \mathrm{const}`$ and hence $`\mathrm{span}(p) \le 1`$ (excluding single-axis single-turn models whenever $`\mathrm{span}(p) \approx 2`$, as observed in the 8-copy relaxation).*
2. *(Smooth counter-rotating cylinder construction and real-analytic obstruction.) Placing disjoint transverse disks of degrees $`q_j`$ ($`\sum q_j = 0`$) with $`n = \mathrm{Rot}_e(2\pi m_j x) u_j(y, z)`$ ($`m_j \in \mathbb{Z}`$) and $`n = e`$ outside yields smooth zero-flux maps with $`p = m_j(1 - e\cdot u_j)/2`$ and exact Hopf invariant*

```math
\sum_j q_j = 0, \qquad H = \sum_j m_j q_j
```

   *(four disks with $`(m, q) = (1, 1)`$ and four with $`(-1, -1)`$ give $`H = 8`$, $`\mathrm{span}(p) = 2`$, and exact $`x`$-harmonics $`0, \pm 1`$, while flipping one group's $`m_j`$ preserves pointwise $`B, C`$ and static work on an orthogonal torus while changing $`H`$ to `0`). At rest ($`a = 0`$) and fixed cross-section, writing $`D = A_\perp + B_x / l_x^2`$ ($`A_\perp \ge 1, B_x \ge 0`$), whenever $`\alpha > 0`$, $`\int B_x > 0`$, and the cross-section is nontrivial ($`\int(A_\perp - 1) > 0`$), cell work $`\int[\sqrt{A_\perp l_x^2 + B_x} - l_x + \alpha((A_\perp - 1)l_x + B_x / l_x)]/(1 + 2\alpha)`$ is strictly convex in $`l_x`$, diverges at both ends, and has a unique minimum, while independent disk translations/phases cost zero work before contact; however, because the Euler–Lagrange system is strictly elliptic with real-analytic coefficients on compact smooth maps ($`b > 0`$), any literal gluing with open flat gaps ($`n \equiv e`$) or open regions of exact opposite $`\partial_x n = 2\pi m_j e \times n`$ is **unconditionally excluded** as a smooth stationary solution (smooth transition layers are mandatory).*

**Theorem 5.3 (Generic Pitchfork Compliance Saturation).**
*In a doubled cell with half-shift $`S`$, let a smooth symmetric-breaking branch $`n(-u) = S n(u)`$ bifurcate along an odd coordinate $`u`$ with positive complement gap and reduced energy $`W(u) = W_0 + \mu u^2 + \beta u^4 + O(u^6)`$ ($`\beta > 0`$). By oddness, $`v(u) = L(n'(u)) = u v_1 + O(u^3)`$, while on the bifurcating branch $`\mu = -2\beta u^2 + O(u^4)`$ and $`W''(u) = 8\beta u^2 + O(u^4)`$. Hence the soft mode's contribution to static compliance does not diverge at the bifurcation, but saturates at the finite limit*

```math
\lim_{u \to 0} \frac{v(u)\,v(u)^{\mathsf{T}}}{W''(u)} = \frac{v_1 v_1^{\mathsf{T}}}{8\beta}
```

*(vanishing as $`O(u^4)`$ if $`v_1 = 0`$; divergence as $`u^{-2}`$ can occur at fine-tuned degeneracy $`\beta = 0`$, for example with a positive sixth-order term).*

**Theorem 5.4 (Exact Free-Volume Bulk-Modulus Upper Bound and Pure-Root Free-Volume No-Equilibrium Theorem).**
*Let $`S = \sum_i \lvert\partial_i n\rvert^2 - a^2\lvert\nabla n_3\rvert^2`$, $`C = \sum_{i < j} F_{ij}^2`$, $`d = b + a^2 n_3^2`$, and $`w(u) = e^{3u}\langle F_\alpha(d + e^{-2u} S + e^{-4u} C) - F_\alpha(b)\rangle`$ be the cell work per initial volume under uniform scaling $`\lambda = e^u`$ at fixed rotation rate $`a \in [0, 1)`$:*
1. *(Exact bulk-modulus bound $`K_{\mathrm{rel}} < w/3`$ and longitudinal non-suppression.) At any nontrivial free-volume stationary equilibrium ($`w'(0) = 0`$), $`3w = 2\langle F'_\alpha(S + 2C)\rangle`$ and the frozen bulk modulus $`K_f = w''(0)/9`$ satisfies $`9 K_f = \langle 2F'_\alpha(2C - S) + 4 F''_\alpha(S + 2C)^2\rangle = 3w - 4\langle F'_\alpha S - F''_\alpha(S + 2C)^2\rangle`$. Since $`F'_\alpha > 0, F''_\alpha < 0, S > 0`$, every stable nontrivial free-volume equilibrium at fixed $`a`$ obeys (writing the rank-1 uniaxial scaling decomposition $`D(\lambda) = A_e + B_e / \lambda^2`$ with $`A_e \ge b, B_e \ge 0`$ along unit direction $`e`$)*

```math
0 \le K_{\mathrm{rel}} \le K_f < \frac{w}{3}, \qquad C_f = \left\langle\frac{B_e(A_e D^{-3/2} + 2\alpha)}{1 + 2\alpha}\right\rangle \le M_e = \left\langle\frac{B_e(D^{-1/2} + 2\alpha)}{1 + 2\alpha}\right\rangle\quad(\text{at } a = 0,\;\text{with } M_e = w \text{ at uniaxial equilibrium}),
```

   *where $`K_{\mathrm{rel}}`$ includes arbitrary field and pure-shape relaxation and $`M_e`$ is the translational inertia along unit axis $`e`$: at rest ($`a = 0`$), the inequality $`C_f \le M_e`$ holds even at nonzero mean stress, whereas the equality $`M_e = w`$ requires stationarity under uniaxial stretching along $`e`$ ($`w - M_e = 0`$, satisfied along every direction at free-lattice equilibrium). Consequently, in any stable isotropic translation-only rest-frame limit ($`c_T^2 = \mu_{\mathrm{rel}}/w`$, $`c_L^2 = (K_{\mathrm{rel}} + \frac{4}{3}\mu_{\mathrm{rel}})/w`$),*

```math
\frac{K_{\mathrm{rel}}}{\mu_{\mathrm{rel}}} < \frac{1}{3 c_T^2},
```

   *so the longitudinal wave cannot be pushed to infinity ($`K_{\mathrm{rel}}/\mu_{\mathrm{rel}} \to \infty`$) at any nonzero limiting transverse speed $`c_T > 0`$ (note that fixed-charge Legendre constraints at $`a \neq 0`$ can add a positive Schur term and are excluded from this fixed $`a`$ bound).*
2. *(Pure-root free-volume no-equilibrium theorem.) At $`\alpha = 0`$ and any fixed $`a \in [0, 1)`$, because $`S^2 \ge 4 d C`$ implies $`\sqrt{b D} \le \sqrt{d D} \le d + S/2`$, the integrand of $`w'(0)\sqrt{D}`$ satisfies*

```math
3d + 2S + C - 3\sqrt{b D} \ge \frac{S}{2} + C > 0
```

   *on every non-homogeneous jet, unconditionally excluding every nontrivial free-volume stationary equilibrium at $`\alpha = 0`$ for every fixed $`a \in [0, 1)`$.*

### Tier II — Primary-Verified Data Tables (Package 193)

#### Table 7. Package 193: Free Alternating-Tilt Evolution ($`t \le 40`$), 2-Copy Free-Lattice Collapse & Loop Capture, and Smooth Narrow-Pass Limit to $`16\pi^3\alpha/(1 + 2\alpha)`$

| Benchmark / Case | Parameters | Primary Metric A | Primary Metric B | Control / Limit |
|---|---|---|---|---|
| Free tilt evolution (`dyn40/48/56/64-3-8`) | $`\alpha = 0.04, a = 0`$, tilt `+0.008`, $`t \le 40`$ | peak $`d_x`$: `0.418141` (`t = 25`), `0.384279` (`27.5`), `0.365092` (`28.5`), `0.351967` (`29.5`) | $`d_x(40)`$: `0.180389`, `0.123753`, `0.133947`, `0.138013` | start `0.015992` (`64`), $`\min D = 0.999520`$ |
| Step-halving & zero-tilt (`dyn64-6-8`, `dyn64-3-0`) | $`n = 64`$, $`dt/2`$ vs. zero tilt | `dt/2`: peak `0.351967`, $`d_x(40) = 0.138013`$, $`\Delta E = 1.346\times 10^{-11}`$ | zero tilt: peak `0`, $`d_x(40) = 0`$, $`\Delta E = 6.103\times 10^{-15}`$ | $`\min H_h = 0.990503`$ / `0.990505` |
| 2-copy free collapse (`path2-40/48/56-0-0`) | $`\alpha = 0.04, a = 0`$, $`2\times 1\times 1`$ free basis | $`W_{\mathrm{free}}`$/copy: `15.44082` / `15.69120` / `16.61112` | rel vol: `0.000721` / `0.000919` / `0.001277` | $`H_h`$/copy: `0.999989` / `0.999984` / `0.999981` |
| 2-copy loop capture (`loop-path2-48/56-0-0*`) | fixed vs. free basis, $`k_y = k_z = 0`$ loop | `48 fixed`: $`H_x = 0.045349`$, span `0.286995, 0.103268` | `48 / 56 free`: $`H_x = 1.999896`$ / `1.999878`, span `1.999025, 1.000012` (`48`) | nearly full capture of $`H \approx 2`$ |
| Smooth narrow passes (`layers.json`, $`\alpha = 0.04`$) | $`m = 8192`$, $`a = 0.2`$, $`\varepsilon = 0.2, 0.01, 0.002`$ | $`W`$: `31.13866` / `19.03129` / `18.50571` (lim `18.37410`) | 4th kinetic sing: `0.015489` / `0.0008956` / `0.0001804` | shift inertia `9.159` / `2739.775` / `67529.937` |
| Smooth narrow passes (`layers.json`, $`\alpha = 0`$) | $`m = 8192`$, $`a = 0.2`$, $`\varepsilon = 0.2, 0.01, 0.002`$ | $`W`$: `13.76548` / `0.70971` / `0.14214` (lim `0`) | 4th kinetic sing: `0.029018` / `0.006497` / `0.002905` | phase inertia `0.005264` / `0.000264` / `5.276e-05` |

#### Table 8. Package 193: Fixed-Period Pair Compliance, 8-Copy Counter-Rotating Helix Diagnostics, and 8-Copy Affine Probes

| Benchmark / Case | Parameters | Primary Metric A | Primary Metric B | Control / Status |
|---|---|---|---|---|
| Fixed-period pair (`polish40`, `long40-0/2`, `long48/56-0`) | $`\alpha = 0.04`$, fixed $`2\times 1\times 1`$ | `polish40`: $`R = 8.646\times 10^{-6}`$, $`W = 77.05526`$; `long40-0`: $`K_{\min} = 0.001965`$ | `long40-2` ($`a = 0.02`$): $`K_{\min} = 0.0003841`$; `long48/56-0`: `-0.005127` / `-0.003670` | saddle at $`n = 48, 56`$ even on $`\ker L`$ |
| 8-copy relaxation (`eight40 / 48 / 56`) | $`2\times 2\times 2`$, $`\alpha = 0.04, a = 0`$ | $`W`$/copy: `39.26500` / `39.02821` / `38.86704` | $`H_h`$/copy: `0.997226` / `0.997952` / `0.998456`; power `0, ±1`: `0.613884, 0.386066` (`56`) | $`R = 0.786202`$, stress `0.004713` (`56`, non-stationary) |
| 8-copy counter-handedness (`hand/harmonic 40 / 48 / 56`) | $`k_x = 0`$ projection, signed flux groups | $`H_{k_x=0}`$: `7.977289` / `7.983221` / `7.987285`; $`p \in [-0.997975, 0.997960]`$ (`56`) | flux groups (`56`): `-3.981407, 3.981407` (diff `7.962814`) | single-sign err `0.999928`, local-sign err `0.002549` (`56`) |
| 8-copy curvature probes (`curvature48 / 56`) | $`n = 48 / 56`$, trial Hessian sign | `n = 48`: $`K = -0.0006390`$, res `0.014894` | `n = 56`: $`K = 2.504\times 10^{-5}`$, res `0.018165` | sign flips on transfer; not a verified minimum |
| 8-copy affine probes (`longsoft40 / 48 / 56`) | 240 CG steps, Rich. curv/$`W`$ | `56` relaxed: vol `0.071276`, `xy` `0.086119`, `yz` `0.007363` | `56` bare: vol `0.118194`, `xy` `0.520477`, `yz` `0.466220` | `48` rejected on neg dir (`-2.422e-05`); `40` vol `0.074680`, `yz` `0.012312` |

---

## 6. Tier III — Exclusions, Rejected Controls, and Consolidated `OPEN` Ledger

In accordance with the strict preregistered negative-control discipline of Packages **190–193**, the following artifacts and over-interpretations are explicitly excluded:
- **Package 190 (`packet_190/REJECTED.md`):** Single-point moments and jet invariants do not determine a map; pointwise area-form simplicity does not constrain the spatial average, nor does fixed-torus linear variation change primary fluxes; the unrelaxed square degree-2 map at $`\alpha = 0.04`$ is not stationary; positive frozen shift stiffness does not govern the collective speed (eliminated by the exact theta corrector); the initial 4-vector Ritz run broke `01`/`10` symmetry (superseded by the 12-vector block); an early `jet` bug with a spurious linear $`x_1`$ term in $`C(A - T^2)`$ corrupted $`C_{21}`$ (rejected and replaced); equatorial logarithmic excess does not imply global $`S^2`$ minimality.
- **Package 191 (`packet_191/REJECTED.md`):** Primitive-period minimality does not imply multiple-period minimality; the small $`\alpha`$ continuum certificate does not certify continuum sign at finite $`\alpha = 0.04`$ (an intermediate degree-16 exponential truncation was discarded in favor of degree 20); absence of growth on the $`12\times 12`$ triangular scan at $`r = 0.01`$ failed to detect the $`(1/96, 0)`$ instability; all four `torus-32-6.0-*` runs lost topological flux (`1/16` error) and were rejected; the initial `trace-uv`/`trace-vu` runs had seam chords `> 1.9` (replaced by `order-uv`/`order-vu`, which still have unequal outer traces and do not measure braid cost at a shared trace); finite rotation $`a \neq 0`$ breaks the quiet non-Abelian orbit group.
- **Package 192 (`packet_192/REJECTED.md`):** Rank-4 arbitrary variational visibility does not imply four soft/gapless modes; odd-character counter-rotation has $`L = 0`$ on the doubled cell despite large half-cell signal; spatial rotation inside a half-cell is not a periodic torus symmetry; sector-loss collapses (`L = 5` at $`32^3`$, $`\alpha = 0.02`$ at $`32^3, 40^3`$, and $`\alpha = 0`$ on all grids) are excluded from spectral claims; unpolished oblique runs and `cell6-48` failed gradient residual tolerances; early `fine` runs failed eigenmode residuals and are kept only as negative-sign witnesses.
- **Package 193 (`packet_193/REJECTED.md`):** Early copy separation followed by return does not prove a new equilibrium; coarse-grid positive compliance on `polish40`/`long40` does not survive $`48^3/56^3`$ (`saddle` even on $`\ker L`$); all free-basis `path` endpoints failed field/stress stationarity and are rejected as equilibria; `longsoft48` aborted on negative curvature and `curvature` flipped sign between `48` and `56`; single-harmonic $`k_x`$-mean truncation of the 8-copy state fails hemisphere certification, and smooth rotation-axis winding fails at shrunk circles; zero work change along separated-part shifts does not imply a stationary spectral zero.

#### Table 9. Consolidated `OPEN` Ledger Across Packages 190–193

| ID | Topic / Package | Established Boundary (Tier I / II) | Remaining `OPEN` Problem | Primary Archive Path |
|---|---|---|---|---|
| `190-O1` | Periodic classification & minimal encoding (190) | Complete $`O(3)`$/$`SO(3)`$ two-point reconstruction and stabilizer algorithm proved; pivot rank + 1 orientation bit minimal for linear reconstruction. | Finite catalogue of qualitatively distinct periodic solutions and absolute minimal invariants without a fixed encoding class remain open. | `packet_190/OPEN.md`, `packet_190/LANGUAGE.md` |
| `190-O2` | Positive $`\alpha`$ existence, continuation radius, & nonlinear stability (190) | Small $`\alpha`$ primitive square branch locally minimal modulo symmetries; $`2\times 1`$ negative curvature observed at $`\alpha = 0.04`$ across `48/80/128`. | Smoothness and attainment of infima across all $`\alpha > 0`$ and sectors (incl. $`m = 1`$), explicit continuation radius, continuum sign at $`\alpha = 0.04`$, and infinite-time nonlinear stability remain open. | `packet_190/OPEN.md`, `packet_190/CELLS.md`, `packet_190/MODULATION.md` |
| `190-O3` | Full Floquet/Bloch homogenization & multi-wave scattering (190) | Exact long-wave matrices proved for spirals, pure-root holomorphic cells, and one pulsation channel; periodic-train $`C_{11}, C_{21}`$ verified. | Full pulsation Floquet spectrum, complete small $`\alpha`$ relaxed Bloch matrix, fourth-order stack normal elimination, compact-packet scattering, and long-time nonlinear homogenization remain open. | `packet_190/OPEN.md`, `packet_190/BLOCH.md`, `packet_190/TRAINS.md` |
| `190-O4` | Relaxed defect profiles & finite-time global regularity (190) | Orbit homotopy groups, equatorial logarithmic excess, and zero-excess pure-root dislocations established; 209 finite-time runs keep $`D \ge 0.4965`$. | Optimal mixed-label defect profiles, inter-orbit wall costs, relaxed defect interactions, and global-in-time smoothness (ruling out late $`D \downarrow 0`$) remain open. | `packet_190/OPEN.md`, `packet_190/DEFECTS.md` |
| `191-O1` | Full Bloch sign map & triangular/oblique zone stability (191) | Continuum $`2\times 1`$ square instability certified for small $`\alpha > 0`$; triangular $`\Gamma`$ signature `(2, 3, 3)` and odd-index real-growth criterion for invertible $`K_r`$ proved (realized numerically at $`(1/96, 0)`$ on $`n = 28, 40`$ quadrature, not interval-certified). | Complete continuum sign/multiplicity map across all $`(\alpha, a, \Lambda, m)`$, quantitative continuation radius, tetrahedral-axis rotation spectrum, and full-zone stability of oblique/triangular statics remain open. | `packet_191/OPEN.md`, `packet_191/SPLIT.md`, `packet_191/CERTIFICATE.md`, `packet_191/TRIANGLE.md` |
| `191-O2` | Oblique supercell optimality & 3D periodic stability (191) | Free-evolution growth/return and oblique-lattice relaxation candidate (`(L, L/2)` residual `< 4e-5`) found; 3D fixed-torus $`H`$ lower bound proved. | Global minimality/stability of the oblique branch, asymptotic free-evolution fate, attainment/degeneration of free-lattice 3D $`H \neq 0`$ infima, and any proven-stable 3D periodic background remain open. | `packet_191/OPEN.md`, `packet_191/OUTCOME.md` |
| `191-O3` | Finite $`(a, \alpha)`$ oblique dispersion & long-time propagation (191) | Exact static stack dispersion $`\omega_j^2 = \kappa_z^2 + \lambda_j`$, $`K \ge 0 \implies \lvert v_g\rvert \le 1`$, and 3D 4-mode convergence (`0.102 -> 0.0193`) established. | Full finite $`(a, \alpha)`$ mode coefficients, polarization labeling across band crossings, full angular surface checks, and long-time propagation on a stable 3D background remain open. | `packet_191/OPEN.md`, `packet_191/DISPERSION.md` |
| `191-O4` | Metastable finite-domain defects & shared-trace braid cost (191) | Unstable square background gives $`\inf W_{\mathrm{ex}} = -\infty`$ even at fixed relative homotopy; fixed-outer-trace $`O(1)`$ comparison proved conditionally. | Metastable finite-radius profiles on stable backgrounds, optimal cost at fixed far-field degree density, pair force and braid motion at a shared outer trace, and equilibrium insertion size remain open. | `packet_191/OPEN.md`, `packet_191/BOUNDARY.md` |
| `192-O1` | Existence of stable rank-4 soft/singular 3D Hopf cells (192) | Full variational rank `3`/`4` vs. zero symmetry/target-flow rank proved; static pure-root ($`\alpha = a = 0`$) zero-flux Hopf minimum excluded on every flat $`T^3`$. | Existence or exclusion of a smooth stable zero-flux Hopf cell carrying rank `4` on soft/singular modes at $`\alpha > 0`$ or $`a \neq 0`$, and classification of accidental zeros, remain open. | `packet_192/OPEN.md`, `packet_192/RANK.md`, `packet_192/ROOT.md` |
| `192-O2` | Post-instability equilibrium of alternating Hopf pairs (192) | Odd-character counter-rotation instability (`K = -0.05754`, `83.6%` local rotation on $`64^3`$) isolated with zero doubled-cell $`L`$ and nonzero half-cell $`\lvert s\rvert = 0.2698`$. | Relaxed equilibrium following odd-mode growth (reorientation, merging, further doubling, or new lattice) and its post-rearrangement visibility $`L`$ remain open. | `packet_192/OPEN.md`, `packet_192/NUMERICS.md` |
| `192-O3` | Continuum finite $`\alpha`$ Hopf spectrum & rotating pencil (192) | Grid stability/instability probes completed across $`32^3\text{–}64^3`$ at $`\alpha = 0.04, 0.02`$ with hemisphere homotopy certification. | Continuum certificate of the finite $`\alpha`$ negative eigenvalue, full 3D Brillouin-zone scan, free-basis minimum, rotating gyroscopic pencil spectrum, and $`\alpha = 0.02`$ continuum behavior remain open. | `packet_192/OPEN.md`, `packet_192/NUMERICS.md` |
| `192-O4` | Transverse-only wave regimes & post-overlap compensated histories (192) | Exact finite-time zero-cost 4-row relative motions ($`\det = \beta g^4`$) proved; kinematic longitudinal exclusion by $`dF = 0`$ ruled out in the static pencil. | Existence of two isotropic visible transverse waves, singular longitudinal statics, dynamical longitudinal suppression, post-overlap lifetime, and non-periodic classifications remain open. | `packet_192/OPEN.md`, `packet_192/RELATIVE.md`, `packet_192/WAVES.md` |
| `193-O1` | Late-time fate of alternating-tilt pair evolution (193) | Free conservative $`2\times 1\times 1`$ evolution confirms growth (`0.3520` on $`64^3`$) and return (`0.1380` at $`t = 40`$) across four resolutions with step-halving convergence. | Continuum limit of the second pair negative direction, post-doubling or merger minima, and late-time dynamics beyond $`t = 40`$ (stationarity vs. exact recurrence) remain open. | `packet_193/OPEN.md`, `packet_193/NUMERICS.md` |
| `193-O2` | Stationary free-basis 3D equilibrium & full 8-copy spectrum (193) | Free-basis 2-copy collapse and 8-copy counter-rotating helix candidate (`W = 38.867/copy`, $`H_{k_x=0} = 7.987`$) measured; no endpoint passed joint field+stress tolerance. | Any accepted stationary free-basis 3D map, full Bloch sign map, final soft/singular visibility rank, two transverse wave speeds, and rotating gyroscopic spectrum remain open. | `packet_193/OPEN.md`, `packet_193/NUMERICS.md` |
| `193-O3` | General-lattice & general $`H`$ degenerate infimum bounds (193) | Exact unattained infimum $`16\pi^3\alpha/(1 + 2\alpha)`$ proved for square cross-section, $`\lvert H\rvert = 2, a = 0, F_{yz} = 0`$, plus unconditional loop-capture bound. | Optimal energy bounds for general oblique tori, arbitrary $`F_{yz} \to 0`$ sequences without smooth limits, fixed-charge free-density ensembles, and general $`H`$ remain open. | `packet_193/OPEN.md`, `packet_193/COLLAPSE.md` |
| `193-O4` | Smooth counter-rotating transition layers & beyond-isotropic wave regimes (193) | Counter-rotating helix identity $`H = \sum m_j q_j`$ and real-analytic flat-gap obstruction proved; free-volume $`K_{\mathrm{rel}} < w/3`$ and $`K_{\mathrm{rel}}/\mu_{\mathrm{rel}} < 1/(3c_T^2)`$ proved. | Stable equilibria with smooth counter-handed transition layers, Cauchy preservation of splitting, multi-component kinetics, singular rearrangements, and $`c_T \to 0`$ regimes remain open. | `packet_193/OPEN.md`, `packet_193/HELICES.md`, `packet_193/PRICE.md` |

---

## 7. Primary Archive Provenance and Independent Verification

> [Line omitted in this extract.]

```sh
shasum -a 256 -c SHA256SUMS_PAPER_LIII.txt
PYTHONDONTWRITEBYTECODE=1 python3 -B verify_paper_liii.py
PYTHONDONTWRITEBYTECODE=1 python3 -B -O verify_paper_liii.py --self-test-tamper
```
