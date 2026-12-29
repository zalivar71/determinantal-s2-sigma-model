# Study LIX

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. Local notation, section and equation numbers belong to this study. Verify the action and the exterior in each argument. The common starting point is [A–C](../base/CORE.md). References to original tables and computations describe the source edition. A missing line is marked below.

## 1. Action, Transverse-Column Geometry, and Verification Architecture

All spectral, dynamical, variational, and topological theorems in this monograph refer strictly to the unmodified, potential-free determinantal $`S^2`$ sigma-model action on four-dimensional Minkowski spacetime $`\mathbb{R}^{1,3}`$ (signature $`-+++`$, $`c = 1`$) in the quiet uniform vacuum ($`a = 0, b = 1`$):

```math
\mathcal{L}_\alpha(N, \partial N) = -\bigl[F_\alpha(D) - F_\alpha(1)\bigr], \qquad F_\alpha(D) = \frac{\sqrt{D} + \alpha D}{1 + 2\alpha} = (1 - 2\beta)\sqrt{D} + \beta D, \qquad N(t, x) \in S^2 \subset \mathbb{R}^3,
```

with parameters

```math
\alpha \ge 0, \qquad \beta = \frac{\alpha}{1 + 2\alpha} \in \Bigl[0, \frac{1}{2}\Bigr), \qquad h = \sqrt{\beta} \in \Bigl[0, \frac{1}{\sqrt{2}}\Bigr).
```

Denoting orthonormal spatial derivatives by $`N_i = \partial_i N`$ ($`i \in \{x, y, z\}`$), velocity by $`N_t = \partial_t N`$, spatial metric matrix $`C_{\mathrm{sp}} = I + \sum_i N_i N_i^{\mathsf{T}}`$ with determinant $`D_3 = \det C_{\mathrm{sp}} = 1 + \lvert dN\rvert^2 + \sum_{i<j} F_{ij}^2`$, and spacetime matrix $`M_{\mathrm{st}} = C_{\mathrm{sp}} - N_t N_t^{\mathsf{T}}`$ with determinant $`D = \det M_{\mathrm{st}}`$, the oriented area 2-form components, canonical momentum, Noether $`SO(3)`$ charge density, and static energy density on $`D > 0`$ are

```math
F_{ij} = N \cdot (N_i \times N_j), \qquad j = F_{xy}, \qquad \Pi = 2 F'_\alpha(D)\,\mathrm{adj}(M_{\mathrm{st}})\,N_t, \qquad q = N \times \Pi, \qquad W_{\mathrm{stat}} = F_\alpha(D_3) - F_\alpha(1).
```

On a transverse slice $`X`$ with $`D_2 = 1 + \lvert d_X N\rvert^2 + j^2 = (1 + j)^2 + \lvert N_x + N \times N_y\rvert^2`$, the static slice work $`W_X(N) = \int_X [F_\alpha(D_2) - F_\alpha(1)]\,dX`$ decomposes identically for every smooth map of degree $`d = (4\pi)^{-1}\int_X j\,dX`$ into nonnegative Cauchy–Riemann defect and quadratic-area parts:

```math
W_X(N) - 4\pi d = (1 - 2\beta)\int_X u\,dX + \beta\int_X \bigl(\lvert N_x + N \times N_y\rvert^2 + j^2\bigr)\,dX, \qquad u = \sqrt{D_2} - 1 - j \ge 0,
```

while along a 3D column $`Y = X \times S^1_L`$ (or open column $`X \times \mathbb{R}`$), writing $`W = \sqrt{D_3}`$ and $`p = W - \sqrt{D_2} \ge 0`$, the full static work obeys

```math
W_{\mathrm{full}}(N) - 4\pi d L = (1 - 2\beta)\int_Y (u + p)\,dX\,dz + \beta\int_Y \bigl(\lvert N_x + N \times N_y\rvert^2 + j^2 + \lvert N_z\rvert^2 + F_{yz}^2 + F_{zx}^2\bigr)\,dX\,dz.
```

Two fixed flat transverse 2-tori are studied throughout Packages **214–217**:
- **Primitive Eisenstein triangular torus ($`d = 2`$):** $`X = \mathbb{C}/(1, \tau)`$, $`\tau = \tfrac{1}{2} + i\tfrac{\sqrt{3}}{2}`$, area $`\lvert X\rvert = \Im\tau = \tfrac{\sqrt{3}}{2}`$, mean area density $`J = 8\pi/\Im\tau = 16\pi/\sqrt{3} \approx 29.020790`$, holomorphic tetrahedral double cover $`m : X \to S^2`$ with four simple branch points at the origin and half-periods mapping to the vertices of a regular tetrahedron, $`G_0 = \langle j^2\rangle \approx 1022.931928`$ (per unit area) and slice integral $`\int_X j^2 = \lvert X\rvert G_0 \approx 885.885036`$.
- **Double-cover triangular torus ($`d = 4`$):** $`X_2 = \mathbb{C}/(2, \tau)`$, area $`\lvert X_2\rvert = \sqrt{3}`$, with the lifted 2-sheeted background ($`\int_{X_2} j^2 = 2\lvert X\rvert G_0 \approx 1771.770072`$), exact continued static slice work $`w_\beta = 4\pi d + \beta\int j_0^2 + O(\beta^2)`$, and excess work $`E = \int_0^L e(z)\,dz`$, $`e(z) = W_{\mathrm{full,slice}}(z) - w_\beta`$.

Throughout this monograph:
- **Tier I (Continuum Theorems):** Exact algebraic identities, integer/rational positivity certificates, Schur-complement and implicit-function reductions, moving-cell variational derivations, topological classifications, and profile-decomposition bounds derived strictly from the unmodified action with complete hypotheses.
- **Tier II (Verified Certificates, Tables 1–8):** Every numeric token across every row, column, caption, and note of Tables 1–8 is sign-sensitively bound by `verify_paper_lix.py` directly against the 16 clean primary JSON certificates inside `PAPER_LIX_PRIMARY_INPUTS.zip`, with strict outward-only rounding (`floor` on lower endpoints/bounds, `ceil` on upper endpoints/majorants) and `—` for non-applicable cells.
- **Tier III (Exclusions & `OPEN` Ledger, Section 6 & Table 9):** Every rejected numerical control, falsified approximation, and remaining open PDE/variational problem across Packages 214–217 is itemized explicitly with verified `packet_214..217/` archive provenance.

---

<a id="p214"></a>
## 2. Uniform Continuous-Phase Bloch Stability, Scale-Separation Limit, and Symmetry-Protected Angular Crossings (Package 214)

### Tier I — Exact Continuum Results

**Theorem 2.1 (Exact Integer-Fourier / Bernstein Continuous-Phase Certificate, Uniform All-Phase Bloch Stability of the True Continued Branch, and Scale-Separation Uniformity).**
*Fix the nondegenerate Eisenstein triangular lattice $`\Lambda = (1, \tau)`$ ($`\tau = (1 + i\sqrt{3})/2`$) and let $`m : \mathbb{C}/\Lambda \to S^2`$ be the tetrahedral holomorphic degree-$`2`$ cover (using auxiliary half-period coordinate $`z = 2(x + iy)`$ so $`j`$ retains physical factor $`4`$ and is invariant under half-period shifts, $`\pi/3`$ rotation, and reflection).*
1. *(Exact 8-dimensional kernel and 2-level Klein reduction.) At $`\alpha = 0`$, the transverse quadratic form on $`D > 0`$ is $`\langle \lvert\mathcal{D}_p V\rvert^2/(1 + j)\rangle`$ with $`\mathcal{D}_p = (\nabla_x + ip_x) + J(\nabla_y + ip_y)`$ ($`J V = m \times V`$) obeying $`\mathcal{D}_p \mathcal{D}_p^\dagger = -(\nabla^p)^2 + j`$; since $`j > 0`$ a.e., $`\mathcal{D}_p`$ has zero cokernel. For every Bloch phase $`p = 2\pi(b_1, b_2)`$ on the full lattice, the complexified real kernel $`K(p) = \ker L_0(p)`$ has exact dimension $`8`$, decomposing into four 2-dimensional blocks indexed by the half-period characters $`\beta_i = (b_i + \nu_i)/2`$ ($`\nu_i \in \{0, 1\}`$). In stereographic coordinates $`\delta w = w' f`$, each character space is complex 1-dimensional, spanned by the explicit quasi-periodic section*

```math
f(z) = e^{-c\lvert\delta\rvert^2/2 - c\bar\delta z}\,\frac{\sigma(z + \delta)}{\sigma(z)}, \qquad \delta = X + \tau Y = -\beta_2 + \tau\beta_1, \qquad c = \frac{\pi}{\Im\tau},
```

   *with Weierstrass-normalized $`\sigma(z) = e^{c z^2/2}\theta_1(z\mid\tau)/\theta'_1(0\mid\tau) = z + O(z^7)`$ and partner $`g(z) = f(-z)`$. On the holomorphic manifold, the second variation of $`\mathcal{U} = \langle j^2\rangle`$ in each opposing pair reduces to the two exact scalars*

```math
M = \mathcal{U}_{f\bar f} = \langle j^2 \lvert f'\rvert^2\rangle = \langle\partial\bar\partial(j^2)\lvert f\rvert^2\rangle, \qquad Q = \mathcal{U}_{fg} = 2 G_0(6 a_{-1} a_3 - a_1^2), \qquad n = \frac{1}{4}\langle j\lvert f\rvert^2\rangle,
```

   *where $`f(z) = \sum_{l \ge -1} a_l z^l`$, yielding the exact leading $`O(\alpha)`$ eigenvalue pair $`2(M \pm \lvert Q\rvert)/n`$ at every fixed Bloch phase. With $`q_k = m^2 - mn + n^2`$ ($`k = (m, n)`$), $`\eta = e^{-\pi/\sqrt{3}}`$, $`H_k = (-1)^{q_k}\eta^{q_k}`$, $`R_k = \eta^{2 q_k}`$, $`S = R^{-4}`$, $`C = 4/c`$, $`G = \langle S H^2\rangle`$, and $`d_H = H_{11}(0) = \sum -4 q_k H_k > 0`$, the dimensionless quantities $`m_* = M/[G_0(c/2)^2]`$, $`q_* = Q/[G_0(c/2)^2]`$, and $`P(\delta) = m_*^2 - \lvert q_*\rvert^2`$ admit exact absolutely convergent Fourier series (`FOURIER.md`).*
2. *(Zero-missed-phase integer-Fourier and Bernstein positivity certificate.) Setting $`a = \cos\pi(X + Y)`$ and $`b = \cos\pi(X - Y)`$, lattice reflection and inversion symmetrize $`P`$ into Chebyshev products covered by four patches $`(a, b) = (u, \pm u v)`$ and $`(u v, \pm u)`$ on $`[0, 1]^2`$. Using pure integer arithmetic at scale $`D = 10^{36}`$ (truncating $`H`$ at $`q \le 48`$, $`R`$ at $`q \le 16`$, non-cyclic $`S = R^{-4}`$ at $`q \le 324`$ with verified convolution residual $`\|R_{\mathrm{fin}}^4 S_{\mathrm{fin}} - 1\|_1 < 10^{-22}`$, and polynomial cut $`q \le 31`$ with weighted $`C^2`$ tail $`< 5 \times 10^{-6}`$ via Markov's inequality on $`[-1, 1]^2`$), removing exact symmetry zeros yields a polynomial $`T_0`$ with $`\|P - T_0\|_{C^2} < 10^{-4}`$ whose integer Bernstein coefficients satisfy $`T_0/u^2 - \tfrac{1}{10}(2 - u - v)^{\kappa_{\pm}} \ge 0`$ immediately at subdivision depth `0` on all four patches ($`\kappa_+ = 2`$ on the two `+` patches, $`\kappa_- = 1`$ on the two `−` patches), proving rigorously for **all** continuous phases*

```math
P(\delta) \ge 0.09\,u^2(2 - u - v)^{\kappa_{\pm}} \qquad \text{on every patch } (u, v) \in [0, 1]^2,
```

   *with sharp quartic vanishing $`O(\lvert\delta\rvert^4)`$ at the trivial phase and sharp quadratic vanishing $`O(\lvert\delta\rvert^2)`$ at all three half-period phases (requiring zero FFT accuracy assumptions).*
3. *(Uniform Schur-complement elimination and inversion-parity protection on the true continued branch.) By the implicit function theorem normal to the holomorphic manifold ($`H^k \to H^{k-2}, k \ge 5`$) and nondegeneracy of the three conformal Möbius second variations ($`8 G_0/3 > 0`$ by tetrahedral isotropy), the static map continues smoothly to an exact stationary branch $`m_\alpha = m + O(\alpha)`$ preserving all joint isometries of $`m`$. Eliminating $`K(p)^\perp`$ via the exact spectral-zero Schur complement yields $`S(p, \alpha) = \alpha[B(p) + \alpha R(p, \alpha)]`$ with $`R`$ smooth in $`p`$ on local orthonormal frames (no eigenvector smoothness across crossings assumed), where $`B(p)`$ coincides with the holomorphic leading matrix at all phases by rational-cover density and normal stationarity. Near $`p = 0`$, the four Klein 2×2 blocks are preserved identically by $`L_\alpha(p)`$ and $`S(p, \alpha)`$; spatial inversion acts as $`-1`$ on the translation block and $`+1`$ on each of the three rotation-conformal blocks, forcing **every reduced matrix $`S(p, \alpha)`$ to be strictly even in $`p`$** (a conclusion not obtainable from spectral reality alone). Aligning the five exact zero modes at $`p = 0`$ by a $`p`$-independent unitary $`1 + O(\alpha)`$ yields*

```math
\frac{S_{\mathrm{new}}(p, \alpha)}{\alpha} = B(p) + \mathrm{diag}\bigl(0, O(\alpha)\bigr) + O\bigl(\alpha\lvert p\rvert^2\bigr)
```

   *(with zero constant shift in the translation block and $`O(\lvert p\rvert^2)`$ lower-upper coupling in the rotational blocks). Together with the global lower bound $`B(p) \ge c(\lvert p\rvert^2 I + \mathrm{diag}(0, 1))`$ near $`p = 0`$ and strict positivity on compact subsets away from $`p = 0`$, there exists a **single uniform constant $`\alpha_* > 0`$** such that for all $`0 < \alpha < \alpha_*`$ the second variation of $`m_\alpha`$ is nonnegative across **all** Bloch phases $`p`$ (including paths $`\lvert p\rvert \ll \sqrt{\alpha}`$ and arbitrarily fast approaches to $`p = 0`$), with exact longitudinal extension $`\omega^2 = k_z^2 + \omega_\perp^2(p)`$ because the longitudinal and kinetic matrices coincide identically as $`K_\alpha = 2 D F'_\alpha(D)(I + m_{\alpha,x} m_{\alpha,x}^{\mathsf{T}} + m_{\alpha,y} m_{\alpha,y}^{\mathsf{T}})^{-1}`$. On any fixed finite cover, $`m_\alpha`$ is a strict local minimum modulo isometries (the neighborhood radius is not claimed uniform in cover degree; on open space only spectral nonnegativity is proved, not global or nonlinear stability, and no numerical lower bound on $`\alpha_*`$ is computed).*
4. *(Scale-separation uniformity for all finite $`\alpha > 0`$ and free-period incompatibility.) Writing $`t = L^{-2} \in [0, T]`$, $`\beta = \alpha/(1 + 2\alpha) \in [0, 1/2]`$, and $`\rho = \beta t`$, let $`m_x, m_y, j = m \cdot (m_x \times m_y)`$ be evaluated in **unit-period coordinates** (so the physical determinant is $`D = 1 + t(\lvert m_x\rvert^2 + \lvert m_y\rvert^2) + t^2 j^2`$). Then the rescaled cell density obeys the exact identity*

```math
\frac{F_\alpha(D) - F_\alpha(1)}{t} = j + \left[\frac{1 - 2\beta}{\sqrt{D} + 1 + t j} + \beta\right]\lvert m_x + m \times m_y\rvert^2 + \beta t\,j^2.
```

   *Both boundary edges $`t = 0`$ and $`\beta = 0`$ share the identical holomorphic minimum manifold and uniform normal invertibility; hence for every $`T < \infty`$ there exists $`\rho_*(T) > 0`$ such that for all $`0 < t \le T`$ and $`0 < \rho < \rho_*(T)`$, the true continued branch has nonnegative second variation at every Bloch phase with the same five zero modes. Because $`\beta < 1/2`$, taking $`L`$ sufficiently large guarantees all-phase Bloch stability **simultaneously for every finite $`\alpha > 0`$**. Nevertheless, on the continued branch the mean work per unit-period area is $`\overline{W}_{\mathrm{cell}} = W_{\mathrm{cell}}/\lvert X\rvert = J + \rho G_0 + O(\rho^2)`$ (total per-cell work $`W_{\mathrm{cell}} = \lvert X\rvert[J + \rho G_0 + O(\rho^2)]`$) with positive derivative $`\partial_t \overline{W}_{\mathrm{cell}} = \beta[G_0 + O(\rho)] > 0`$, so free isotropic expansion strictly lowers cell energy: fixed-lattice Bloch stability does not select an equilibrium period.*

**Theorem 2.2 (Long-Wavelength Five-Mode Dispersion, Untuned Symmetry-Protected Angular Crossings, and All-Order Linear Instrument Separation).**
*For fixed $`0 < \alpha < \alpha_*`$ (or $`0 < \rho < \rho_*(T)`$) and physical transverse wavevector $`p = \lvert p\rvert(\cos\varphi, \sin\varphi)`$:*
1. *(Five soft modes and three gapped conformal modes.) Eliminating the rigid complement dynamically via $`L_\alpha - \omega_\perp^2 K_\alpha`$ lifts the three conformal Möbius modes at $`p = 0`$ by $`4\alpha G_0 + O(\alpha^2)`$ (conformal norm $`2/3`$), while the five soft modes obey*

```math
\omega^2 = k_z^2 + \alpha\lvert p\rvert^2\bigl[\gamma(\varphi) + O(\alpha + \lvert p\rvert^2)\bigr] \qquad \bigl(\text{or } \omega^2 - k_z^2 = \rho\lvert p\rvert^2\bigl[\gamma(\varphi) + O(\rho + \lvert L p\rvert^2)\bigr]\bigr).
```

   *On the two translation branches ($`\delta = i(p_x + ip_y)/(4c)`$), $`Q/G_0 = (p_x - ip_y)^2/8 + O(\lvert p\rvert^4)`$ and $`M/G_0 = \mu\lvert p\rvert^2 + O(\lvert p\rvert^4)`$ yield exact isotropic transverse and longitudinal shift coefficients (persisting to all orders in small $`\alpha`$ by 6-fold rotational and reflection symmetry):*

```math
\gamma_T = \frac{8 G_0}{J}\Bigl(\mu - \frac{1}{8}\Bigr), \qquad \gamma_L = \frac{8 G_0}{J}\Bigl(\mu + \frac{1}{8}\Bigr), \qquad \gamma_L - \gamma_T = \frac{2 G_0}{J}.
```

   *On the three internal-rotation half-period characters, reflection and $`60^\circ`$ symmetry force exact rotated ellipses*

```math
\gamma_i(\varphi) = \gamma_{\max}\cos^2(\varphi - \varphi_i) + \gamma_{\min}\sin^2(\varphi - \varphi_i), \qquad \varphi_i \in \{0^\circ, 60^\circ, 120^\circ\}.
```

   *Rational interval bounds from the Fourier certificate establish $`53 < \gamma_T < 54`$, $`57 < \gamma_{\min} < 58`$, $`124 < \gamma_L < 125`$, and $`233 < \gamma_{\max} < 234`$. Consequently, $`\gamma_T`$ remains strictly below all three internal branches at every angle, whereas each internal branch intersects the longitudinal shift branch $`\gamma_L`$ at the exact untuned angle*

```math
\cos^2(\varphi - \varphi_i) = \frac{\gamma_L - \gamma_{\min}}{\gamma_{\max} - \gamma_{\min}} \qquad (\varphi_c \approx 51.96^\circ \text{ for } \varphi_i = 0^\circ),
```

   *which persists smoothly for every sufficiently small positive $`\alpha`$ and small fixed nonzero $`\lvert p\rvert`$ without tuning $`L`$ or $`\alpha`$.*
2. *(All-order linear separation of vector charge and oriented area.) For demodulated velocity amplitude $`V`$, define the two fixed-axis linear instruments*

```math
\mathcal{Q} = \langle m_\alpha \times K_\alpha V\rangle, \qquad \mathcal{A}_i = \langle m_\alpha \cdot (V \times \partial_i m_\alpha)\rangle.
```

   *In the zero-phase limit, argument shifts $`V = u_i \partial_i m_\alpha`$ yield $`\mathcal{A} = J(-u_y, u_x, 0)`$ and $`\mathcal{Q} = 0`$, while internal rotations $`V = e_i \times m_\alpha`$ yield $`\mathcal{Q} = (\tfrac{2}{3} + O(\alpha))e_i`$ and $`\mathcal{A} = 0`$. Because $`\mathcal{A}`$ transforms in the trivial Klein character $`(+,+)`$ while the three components of $`\mathcal{Q}`$ transform in the three nontrivial sign characters, cross-readings between shift and internal-rotation eigenmodes vanish **identically to all orders in $`\alpha`$ in the linear problem**, including directly at the angular crossing degeneracy (in addition, the spatial current satisfies $`\mathbf{k} \cdot \mathbf{J} = \omega\mathcal{Q}`$ and $`J_z = (k_z/\omega)\mathcal{Q}`$).*

### Tier II — Verified Numerical Certificates (Package 214)

**Table 1. Exact integer Fourier / Bernstein continuous-phase certificate (`packet_214/raw/certificate.json`) and direct 8-level Bloch verification across grids and phases (`packet_214/raw/direct.json`).**

| Audit Suite / Grid $`N`$ | Phase / Metric $`(b_1, b_2)`$ | Max 8-Level Error / Residual | Lowest Level / Tail | Highest Level / Depth | Pairing Defect |
|---|---|---|---|---|---|
| Integer cert (`q ≤ 324 / 31`) | `inv_res / poly_tail / depth` | `1.20703931e-23` | `4.16479355e-06` | `0` | — |
| Direct Bloch `N = 24` | `(0.5, 0)` | `9.22354842e-13` | `296.041767` | `2425.20601` | `1.81898940e-12` |
| Direct Bloch `N = 48` | `(0.5, 0)` | `1.37974216e-13` | `296.041767` | `2425.20601` | `8.64019967e-12` |
| Direct Bloch `N = 96` | `(0.5, 0)` | `1.95192373e-13` | `296.041767` | `2425.20601` | `3.02975423e-11` |
| Direct Bloch `N = 96` | `(0, 0.5)` | `1.16541328e-13` | `296.041767` | `2425.20601` | `3.42765816e-11` |
| Direct Bloch `N = 96` | `(0.5, 0.5)` | `1.86389579e-13` | `296.041767` | `2425.20601` | `1.81898940e-11` |
| Direct Bloch `N = 96` | `(0.137, -0.233)` | `1.74823490e-13` | `311.791884` | `3321.59119` | `3.83124643e-11` |
| Direct Bloch `N = 96` | `(0.03125, 0)` | `4.15843332e-09` | `2.75022642` | `4082.23036` | `5.62143221e-09` |
| Direct Bloch `N = 96` | `(0.034854846, 0.009339328)` | `6.51895602e-09` | `2.75710163` | `4083.22643` | `3.05585868e-09` |
| Direct Bloch `N = 96` | `(0.036084392, 0.018042196)` | `3.44127158e-09` | `2.76400297` | `4083.59146` | `2.65740452e-09` |

**Table 2. Long-wavelength transverse squared-velocity coefficients $`\gamma(\varphi)`$ (`packet_214/raw/reading.json`; $`J = 29.0207898`$, $`G_0 = 1022.931928`$) and linear instrument separation on the five soft modes at $`N = 96`$, divisor `32`, $`30^\circ`$ from the first reciprocal vector (equivalent to physical wavevector along $`x`$, $`\varphi = 0^\circ`$, where Modes 2–3 are degenerate at $`\gamma_2 = \gamma_3 = 101.375921`$; `packet_214/raw/direct.json`).**

| Angle $`\varphi`$ / Soft Mode | $`\gamma_T`$ / $`\lvert\mathcal{Q}\rvert^2`$ | $`\gamma_L`$ / $`\mathcal{A}_x^2`$ | $`\gamma_1`$ / $`\mathcal{A}_y^2`$ | $`\gamma_2`$ | $`\gamma_3`$ |
|---|---|---|---|---|---|
| `0°` | `53.6656236` | `124.162115` | `233.074406` | `101.375921` | `101.375921` |
| `15°` | `53.6656236` | `124.162115` | `221.311572` | `145.275416` | `69.2392604` |
| `30°` | `53.6656236` | `124.162115` | `189.174911` | `189.174911` | `57.4764261` |
| `90°` | `53.6656236` | `124.162115` | `57.4764261` | `189.174911` | `189.174911` |
| Mode `1` (`trans. shift y`) | `3.98766371e-20` | `28.9993606` | `8.82384700e-16` | — | — |
| Mode `2` (`rot a`) | `0.666041818` | `1.59846968e-19` | `8.27778673e-19` | — | — |
| Mode `3` (`rot b`) | `0.666041818` | `2.13399257e-19` | `2.44264897e-18` | — | — |
| Mode `4` (`long. shift x`) | `1.38998565e-19` | `1.34621781e-15` | `28.9993606` | — | — |
| Mode `5` (`rot c`) | `0.666041751` | `1.11930802e-21` | `2.70601806e-19` | — | — |

---

<a id="p215"></a>
## 3. Resonant Cubic Wave Transfer, Persistent Internal Angular Zero, Open-Space Packet Separation, and Axial Shape-Mode Coupling (Package 215)

### Tier I — Exact Continuum Results

**Theorem 3.1 (Moving-Cell Cubic Vertex, Essential Cross-Inertia, Resonant Transfer at the Doubling Boundary, and Persistent Internal Angular Zero).**
*Consider the fixed primitive Eisenstein column ($`d = 2`$, unit period $`1, \tau`$) with transverse direction $`n = (\cos\varphi, \sin\varphi)`$, $`l = (-\sin\varphi, \cos\varphi)`$, $`r = n \cdot x`$, longitudinal shift amplitude $`u`$, and internal rotation angle $`\theta`$ about the first half-period axis $`e`$ ($`X(m) = e \times m`$).*
1. *(Exact Klein selection and moving-cell cubic Lagrangian.) Under the two half-period shifts, $`u`$ transforms as $`(+,+)`$ and $`\theta`$ as $`(+, -)`$. Without umklapp, linear mixing and generation of $`\theta`$ from arbitrary powers of $`u`$ alone are forbidden; the lowest allowed cross-character cubic vertex is $`u\theta\theta`$. Introducing the moving-cell family $`N = R_e(\theta) m_{s,B,\alpha}(\xi)`$ ($`\xi = x + n u`$, $`s = u_r`$, $`B = \theta_r`$, columns $`d_r = (1 + s)m_n + B X, d_l = m_l`$), the two joint symmetries (first half-translation preserving $`e`$, and second half-translation composed with planar inversion) have trivial kernel at $`\alpha = s = B = 0`$, giving a smooth locally stationary branch freeing **all** field components. At $`\alpha = 0`$, the exact strained-and-twisted holomorphic solution is explicitly constructed from shifted theta sections with area density $`j = 2 g_s + \Delta\log h_\theta`$ ($`g_s = (1 + s) 4\pi/\Im\tau`$, $`h_\theta`$ the shifted section norm sum), yielding mean static work per unit reference area $`\overline{W}_{\mathrm{cell}} = (1 + s)J + \alpha U(s, B) + O(\alpha^2)`$ ($`U = \langle j^2\rangle_{\alpha=0}`$, $`S = U_{BB}(0,0)`$, $`S' = U_{sBB}(0,0)`$, $`I(s) = \langle\lvert X\rvert^2\rangle_{s,0,0}`$, $`I = I(0) = 2/3`$, $`I' = I_s(0)`$). Expanding the exact kinetic determinant ($`m_n u_\mu + X\theta_\mu = (1+s)^{-1} d_r u_\mu + X(\theta_\mu - B(1+s)^{-1} u_\mu)`$, $`df \cdot dg = f_t g_t - f_z g_z`$) gives the exact leading cubic Lagrangian*

```math
\mathcal{L}_3 = \frac{1}{2} I' u_r\,(d\theta \cdot d\theta) - I\theta_r\,(du \cdot d\theta) - \frac{1}{2}\alpha S' u_r \theta_r^2
```

   *(errors $`O(\alpha)`$ in the first two coefficients, $`O(\alpha^2)`$ in the third, with $`U_{ss}/J = \gamma_L`$ and $`S/I = \gamma_e`$). On three exact resonant linear eigenmodes with zero phase sum, evaluating the third variation of the full unmodified action is independent of nonlinear leg extensions and reproduces the exact $`\alpha k^3`$ vertex from $`\mathcal{L}_3`$ without assuming closed two-parameter evolution. Conversely, freezing $`m`$ literally produces a spurious $`O(1)`$ defect $`C_{\mathrm{fr}} = \langle(j\lvert X\rvert^2 + 2 Y^2)/(1 + j)^2\rangle > 0`$ ($`Y = \partial_l(e \cdot m)`$) already at $`\alpha = 0`$, while omitting the mixed-inertia term $`-I\theta_r(du \cdot d\theta)`$ predicts the wrong sign already at $`\varphi = 60^\circ`$.*
2. *(Joint $`\alpha, k \to 0`$ resonant transfer and persistent internal angular zero.) For two equal-transverse, opposite-axial internal waves $`(k n, \pm h, \omega)`$ driving the longitudinal shift mode $`(2k n, 0, 2\omega)`$, exact phase matching $`\omega = \omega_L(2k n, 0)/2`$, $`h^2 = \omega^2 - \omega_e(k n, 0)^2`$ gives*

```math
\frac{h^2}{\alpha k^2} = C - G(x) + O(\alpha + k^2), \qquad x = \cos^2\varphi, \qquad C = \gamma_L, \qquad G(x) = \gamma_e(\varphi), \qquad x_c = \frac{C - G(0)}{G(1) - G(0)}.
```

   *Because the $`\alpha = 0`$ static third variation vanishes identically on any three holomorphic zero modes with zero phase sum and all temporal/axial bilinear products carry a factor $`\alpha`$, the exact resonant vertex divides smoothly by $`\alpha`$ **jointly** as $`\alpha, k \to 0`$ (without requiring $`k \ll \alpha`$) with $`C^1`$ convergence in $`\varphi`$. For two inputs $`\eta_\pm\cos(kr \pm hz - \omega t + \beta_\pm)`$, the resonant source on $`\Sigma = 2kr - 2\omega t + \beta_+ + \beta_-`$ is $`-\alpha k^3 \eta_+ \eta_- [V(x) + o(1)]\sin\Sigma`$ (replace $`\eta_+ \eta_-`$ by $`\eta^2/2`$ for a single harmonic at $`h = 0`$), where*

```math
V(x) = I'(x)\bigl(2C - G(x)\bigr) - 2 I C - S'(x),
```

   *quadratic in $`x`$ ($`G, I'`$ linear, $`S'`$ interpolated from $`0^\circ, 45^\circ, 90^\circ`$). Direct-quadrature outer intervals (`SERIES.md`, `cert.json`, verified under IEEE binary64 + `mpmath.iv` with weighted Fourier truncation $`q \le 30`$, residual $`< 10^{-26}`$, and $`e^{-64}`$ grid aliasing) together with $`124 < C < 125`$ prove rigorously that $`0.37 < x_c < 0.39`$, $`V'(x) > 0`$ everywhere on $`[0, 0.40]`$, and $`V(0.28) < 0 < V(0.31)`$. Hence:*
   - *At the doubling boundary $`h = 0`$ ($`x_c \approx 0.379763`$, $`\varphi_c \approx 51.957^\circ`$), resonant transfer is **strictly allowed** ($`V(x_c) \approx +33.026854 > 0`$). Note that equal phase speeds at $`k`$ do not by themselves imply doubling resonance at $`2k`$: the angle shifts by $`O(k^2)`$.*
   - *Inside the real-$`h`$ sector $`0 \le x < x_c`$, $`V(x)`$ possesses a **unique accessible simple zero** $`x_0 \approx 0.293891`$ ($`\varphi_0 \approx 57.172^\circ`$; the second polynomial root $`0.684369`$ lies in the forbidden $`h^2 < 0`$ region).*
   - *Under joint spacetime and planar inversion composed with complex conjugation (normalizing periodic eigenmodes by positive real overlap with $`X`$ and $`m_n`$), the three legs transform with signs $`(+, +, -)`$, forcing the exact finite-$`(\alpha, k)`$ resonant vertex in the sine convention to be a **single real scalar**. Therefore the simple zero $`V = 0`$ persists smoothly on exact waves for all sufficiently small $`\alpha, k > 0`$ (reversing the output phase by $`\pi`$ across $`\varphi_0`$ at fixed $`e`$, fixed laboratory $`y`$-axis, and fixed input phases; no prohibition is claimed at higher amplitude order or finite angular bandwidth).*

**Theorem 3.2 (Secular Mode Growth, Open-Space Wave-Packet Separation on $`h > 0`$, Exact Unidirectional Axial Control, and Counter-Propagating Orthogonal Axial Coupling).**
1. *(Secular harmonic growth and observables.) At exact phase matching, the second-order amplitude derivative yields $`u_{\mathrm{sec}} = -\frac{\alpha k^3}{4 J\omega}[V(x) + o(1)]\eta_+ \eta_-\,t\cos\Sigma`$ with phase-averaged quartic mode energy $`\frac{\alpha^2 k^6}{8 J}[V(x) + o(1)]^2 \eta_+^2 \eta_-^2 t^2`$ ($`1/32`$ for a single boundary harmonic; valid as an amplitude derivative at zero on finite intervals, not as unbounded free growth). The outgoing shift wave carries finite demodulated oriented area $`\mathcal{A}_y = (J\cos\varphi + o(1))u_t`$ and mechanical momentum density $`p_n = -(J + o(1))u_t`$ with zero linear Noether vector charge; at $`\varphi = 90^\circ`$, the vanishing of $`\mathcal{A}_y`$ is purely geometric projection ($`\cos 90^\circ = 0`$), whereas $`\mathcal{A}_x`$ and $`V(0) \approx -253.951890`$ remain maximal.*
2. *(Open-space wave-packet separation for $`h > 0`$.) Inside $`h > 0`$, the axial group velocities of the two inputs and output are distinct: $`+h/\omega, -h/\omega, 0`$. Taking small disjoint spectral wave-packets initialized at $`-T`$ with no incoming shift wave, local high-Sobolev well-posedness and Duhamel's formula in the $`T \to \infty`$ limit yield the smooth outgoing shift-band amplitude*

```math
2\pi\int \overline{b(q + p)}\,M(q, p)\,f_+(q) f_-(p)\,\delta\bigl(\omega_e(q) + \omega_e(p) - \omega_L(q + p)\bigr)\,dq\,dp,
```

   *which is strictly nonzero for suitable phase-matched resonant input wave-packets whenever $`V \neq 0`$ (for arbitrary inputs the integral may vanish), proving existence of inputs producing strictly positive outgoing shift-packet energy in the new frequency band after the inputs separate (all local cross-products, coordinate shifts, and quadratic instrument artifacts decay outside the separated group cones; this proof requires $`h > 0`$ and does not apply at $`h = 0`$, nor does it determine finite-amplitude saturation).*
3. *(Exact unidirectional axial null control vs. orthogonal counter-propagating shape-mode coupling.) Any unidirectional modulation $`N(t, x) = R(t - z)\,m_\alpha(x_\perp + t_\perp(t - z))`$ along exact translations and rotations of the static column is an **exact solution** of the full equations (two columns cancel identically in the determinant), producing zero new wave. By contrast, two counter-propagating axial rotations about **distinct** coordinate axes couple at leading $`\alpha = 0`$ order into a gapped shape mode through the exact tetrahedral cubic moment $`T_3 = \langle m_1 m_2 m_3\rangle`$, $`I\kappa_0 = 2 T_3`$ ($`I = 2/3 \implies \kappa_0 = 3 T_3`$). Working in **gap-normalized slow units** where the physical shape-mode gap $`\mu_\alpha = \sqrt{4\alpha G_0 + O(\alpha^2)}`$ is scaled to $`1`$ (so $`\omega_n = \sqrt{1 + k_n^2}`$), superposing **three** shifted crossing events at $`k_n = (36 n^2 - 1)^{-1/2}`$ and delay $`d_n = \pm\pi/(3 k_n)`$ — two shifted events forming $`A = e^{i(\omega_n - k_n)d_n/2} - e^{i(\omega_n + k_n)d_n/2} = \mp i(-1)^n`$ together with the reference event $`B = -1`$ — satisfies exact identities $`\lvert A\rvert^2 + B^2 = 2`$ and $`\Im(\bar A B)/(\lvert A\rvert^2 + B^2) = \pm(-1)^{n+1}/2`$ (`axial.json`; provenance note: `packet_215/raw/axial.json` and `packet_215/TABLES.md` are bundled verbatim in the ZIP, while the primary prose derivation of $`I\kappa_0 = 2\langle m_1 m_2 m_3\rangle`$ and the 3-event interference formula resides in sealed `packet_215/COMPARE.md`, omitted from the public ZIP solely for citing an internal cross-check path and pinned by SHA-256 in `manifest.json`).*

### Tier II — Verified Numerical Certificates (Package 215)

**Table 3. Doubling-boundary grid convergence & finite-difference deformation checks (`packet_215/raw/cell.json`) and certified direct-quadrature outer intervals (`packet_215/raw/cert.json`, strictly outward-rounded).**

| Audit Suite / Grid / Angle | $`C`$ / $`I'_{\mathrm{lo}}`$ | $`I'`$ / $`I'_{\mathrm{hi}}`$ | $`S'`$ / $`S_{\mathrm{lo}}`$ | $`V`$ / $`S_{\mathrm{hi}}`$ | $`C_{\mathrm{fr}}`$ / $`S'_{\mathrm{lo}}`$ | $`S'_{\mathrm{hi}}`$ |
|---|---|---|---|---|---|---|
| Boundary `N = 32` | `124.162115` | `0.0985971847` | `-186.334306` | `33.0268541` | `0.0606833652` | — |
| Boundary `N = 64` | `124.162115` | `0.0985971848` | `-186.334305` | `33.0268541` | `0.0609381819` | — |
| Boundary `N = 128` | `124.162115` | `0.0985971845` | `-186.334306` | `33.0268541` | `0.0609385723` | — |
| FD check `N = 128`, `ds = 0.002` | `124.162064` | `0.0985962870` | `-186.333003` | — | — | — |
| FD check `N = 128`, `ds = 0.001` | `124.162102` | `0.0985969601` | `-186.333980` | — | — | — |
| FD check `N = 128`, `ds = 0.0005` | `124.162112` | `0.0985971284` | `-186.334224` | — | — | — |
| Certified box `0°` | `-0.410024` | `-0.410003` | `155.382927` | `155.382949` | `109.599453` | `109.599478` |
| Certified box `45°` | `-1.000030e-05` | `1.000030e-05` | `96.850267` | `96.850288` | `-213.529486` | `-213.529461` |
| Certified box `90°` | `0.410003` | `0.410024` | `38.317607` | `38.317628` | `166.652519` | `166.652543` |

**Table 4. Resonant pair transfer curve $`V(x)`$, cross-inertia control, and polynomial roots (`packet_215/raw/pair.json`, $`N = 128`$) together with axial tetrahedral cubic coupling and three-event interference in gap-normalized slow units (`packet_215/raw/axial.json`).**

| Mode / Angle / Pulse | $`x`$ / $`x_{\mathrm{acc}}`$ / $`I`$ / $`k_n`$ | $`h^2/(\alpha k^2)`$ / $`x_{\mathrm{forb}}`$ / $`\langle m_1^2 m_2^2\rangle`$ / $`d_n`$ | $`V(x)`$ / $`\varphi_0\,(^\circ)`$ / $`T_3`$ / $`\lvert A\rvert^2 + B^2`$ | $`V_{\mathrm{no\text{-}cross}}`$ / $`\kappa_0`$ / Ratio | Growth Coeff / Sphere Err |
|---|---|---|---|---|---|
| Resonance `51.9572344°` | `0.379763415` | `2.84217094e-14` | `33.0268541` | `198.576341` | `-0.0255330936` |
| Resonance `57.1721294°` (zero) | `0.293890871` | `15.0790454` | `5.68434189e-14` | `165.549486` | `-4.39457035e-17` |
| Resonance `60°` | `0.250000000` | `22.7861936` | `-24.0717707` | `141.477716` | `0.0186099098` |
| Resonance `75°` | `0.066987298` | `54.9228545` | `-176.876490` | `-11.3270036` | `0.136743390` |
| Resonance `90°` | `3.74939946e-33` | `66.6856887` | `-253.951890` | `-88.4024037` | `0.196330458` |
| Roots `N = 128` (`x_acc, x_forb, φ_0`) | `0.293890871` | `0.684368985` | `57.1721294` | — | — |
| Axial cell `N = 128` (`I, G_12, T_3, κ_0`) | `0.666666667` | `0.0750368705` | `0.0468618132` | `0.140585440` | `1.33226763e-15` |
| Axial pulse `n = 1, s = +1` | `0.169030851` | `6.19530426` | `2.00000000` | `0.500000` | — |
| Axial pulse `n = 1, s = -1` | `0.169030851` | `-6.19530426` | `2.00000000` | `-0.500000` | — |
| Axial pulse `n = 2, s = +1` | `0.083624201` | `12.5226614` | `2.00000000` | `-0.500000` | — |
| Axial pulse `n = 4, s = -1` | `0.0417028828` | `-25.1109151` | `2.00000000` | `0.500000` | — |

---

<a id="p216"></a>
## 4. Relative Twist Invariant, Holomorphic Pencil vs. Noncompact Neck Bypass, Transverse Coercivity, and Dynamic Persistence of Local Concentration (Package 216)

### Tier I — Exact Continuum Results

**Theorem 4.1 (Relative Twist Classification, Orbit & Degree-$`2`$ Holomorphic Prohibitions, $`d \ge 3`$ Holomorphic Pencil, and $`\alpha = 0`$ Noncompact Neck Bypass).**
*On the product 3-torus $`Y = X \times S^1_L`$ (fixed flat transverse 2-torus $`X`$, orientation $`x, y, z`$) with fixed reference map $`M`$ of transverse degree $`d > 0`$:*
1. *(Complete relative homotopy invariant.) Whenever $`N, M : Y \to S^2`$ share all three primary degrees $`(4\pi)^{-1}\int F_{ij}`$, their local unit spinor bundles are isomorphic ($`\pi_2(S^1) = 0`$). Choosing matched local spinors $`\psi, \chi`$ defines a global map $`U = B(\psi) B(\chi)^* : Y \to SU(2)`$ ($`B(w) = [w, (-\bar w_2, \bar w_1)^{\mathsf{T}}]`$). Changing the identification multiplies $`U`$ on the right by the stabilizer of $`M`$, shifting $`\deg U`$ by arbitrary multiples of $`2d`$; hence*

```math
\nu(N, M) = \deg U \pmod{2d}
```

   *is a complete free-homotopy invariant at equal primary degrees (additive on triples, preserved by simultaneous $`SO(3)`$ conjugation, shifted by $`\pm 1`$ by a localized degree-$`\pm 1`$ $`SU(2)`$ ball insertion, with no absolute origin independent of $`M`$). Equivalently, $`\nu(N, M)`$ equals the algebraic count of common zeros of a section-pair disk filling (`CLASS.md`) and equals the connection-difference Chern–Simons integral $`(4\pi^2)^{-1}\int a \wedge (f + F_M) \bmod 2d`$ ($`a = -i(\psi^* d\psi - \chi^* d\chi)`$, $`da = f = (F_N - F_M)/2`$). Subtracting the raw spatial mean of $`a_z`$ without restoring the vertical target holonomy gives an incorrect value and even flips the sign (Table 5).*
2. *(Orbit-loop and $`d = 2`$ holomorphic prohibitions vs. $`d \ge 3`$ holomorphic pencil.) For any closed orbit loop $`N(x, z) = R(z) M(x + t(z))`$ with vanishing mixed degrees $`\int F_{zx} = \int F_{zy} = 0`$, discrete stabilizer rigidity forces $`t(L) = t(0)`$, so $`R(z)`$ closes and every full rotation contributes $`d \bmod 2d`$: thus **all zero-mixed-degree orbit loops carry only $`\nu \in \{0, d\} \bmod 2d`$**. At $`d = 2`$, every holomorphic cover factors through a fixed sheet-exchange involution modulo Möbius transformations, and polar retraction of $`PSL(2, \mathbb{C})`$ onto $`SO(3)`$ is right-equivariant under the Klein half-period group: thus **even the entire holomorphic degree-$`2`$ manifold carries only $`\nu \in \{0, 2\} \bmod 4`$** (no unit twist exists inside smooth degree-2 holomorphic loops). By contrast, for every $`d \ge 3`$ — explicitly at $`d = 4`$ on the double cover $`X_2 = \mathbb{C}/(2, \tau)`$ via the theta pencil $`(f_0 + \zeta f_1, f_2)`$, $`\zeta(t) = \zeta_*(1 - e^{2\pi i t})`$, $`\zeta_* = -f_0(1/4)/f_1(1/4)`$ ($`t = z/L \in [0, 1]`$) — encircling a single simple common zero produces a uniformly smooth holomorphic loop with zero mixed degrees, $`\nu = \pm 1 \bmod 8`$, and exact static excess over the constant holomorphic start (writing $`V_{\mathrm{ax}} = \lvert N_t\rvert^2`$, $`G_b = \int_{X_2} j_{\mathrm{start}}^2`$, and $`\int_* = \int_{X_2 \times [0, 1]}`$)*

```math
\Delta W = \beta L A + \frac{1 - 2\beta}{L}\int_*\frac{V_{\mathrm{ax}}}{1 + \sqrt{1 + V_{\mathrm{ax}}/[(1 + j)L^2]}} + \frac{\beta B}{L}, \qquad A = \int_* j^2 - G_b, \quad K = \frac{1}{2}\int_* V_{\mathrm{ax}}, \quad B = \int_*(1 + j)V_{\mathrm{ax}},
```

   *giving $`O(1/L)`$ at $`\alpha = 0`$ and an explicit $`C\sqrt{\beta}`$ upper bound at $`L \sim \beta^{-1/2}`$ for $`\beta > 0`$ (taking up a fixed fraction of the transverse cross-section). Independently, multiplying the exact background by a degree-$`1`$ $`SU(2)`$ map supported in a ball of radius $`r \le 1`$ yields excess $`\le C(r + \beta/r)`$ ($`O(\sqrt{\beta})`$ at $`r = \sqrt{\beta}`$) for both $`d = 2`$ and $`d = 4`$ while remaining inside a small $`L^2`$ tube of the orbit.*
3. *(Noncompact $`d = 2`$ neck bypass and mandatory equicontinuity loss at $`\alpha = 0`$.) At $`\alpha = 0`$ on $`d = 2`$, pinching $`(a, b) = (f_0, f_2)`$ to $`(\lambda a, b)`$, twisting one simple zero via $`(\lambda a[1 + \chi(e^{i\theta} - 1)], b)`$, and unpinching yields $`\nu = 1 \bmod 4`$, zero mixed degrees, and exact excess $`0 \le W_0 - 8\pi L \le C(1/L + L\lambda^2) \to 0`$ at $`\lambda = 1/L`$ (or $`C[(\log L)^2/L + 1/L]`$ with uniformly small axial gradient, while for $`\beta > 0`$ the crude bound is $`C(1/L + L\lambda^2 + \beta L/\lambda^2)`$ with mid-segment $`\int j^2 \ge c/\lambda^2`$). Conversely, **no** $`d = 2`$ sequence at $`\alpha = 0`$ with $`L \to \infty`$, $`\nu = \pm 1`$, and $`W_0 - 8\pi L = o(1)`$ can have a uniform transverse modulus of continuity (in particular, no uniform $`W^{1,p}(X), p > 2`$, bound can hold), since equicontinuity would force uniform $`C^0`$ proximity to a compact holomorphic subset and a homotopy contradiction with part 2.*

**Theorem 4.2 (Transverse Coercivity, Connection-Difference Local Concentration Bound, First-Exit $`c\sqrt{\beta}`$ Barrier, and Free-Evolution Persistence).**
*Fix $`X`$ (primitive $`d = 2`$ or double cover $`d = 4`$) and let $`\mathcal{O}_\beta`$ be the compact translation-rotation orbit of the exact static column of Section 2 with slice work $`w_\beta`$.*
1. *(Transverse coercivity without gradient cap.) For $`d = 2`$, projecting $`G(M) = \int_X j_M^2 = 2\int_{S^2} j_M(w)\,dA(w)`$ identifies $`G`$ with a unitarily invariant binary-quartic norm whose log-convexity along every traceless Hermitian ray $`\exp(tH) M`$ and tetrahedral Hessian $`8 G/3 > 0`$ prove global uniqueness of the holomorphic minimum orbit. Combining normal implicit-function reduction, tangent-plane subtraction of the square-root remainder $`R = \int_X (\lvert\Upsilon_N\rvert - \widehat{\Upsilon}_M \cdot \Upsilon_N) \ge 0`$ (with $`\Upsilon_N = (1 + j_N, N_x + N \times N_y)`$), and weak-$`H^1`$/$`L^2`$-minor compactness yields a uniform $`c > 0`$ such that for all sufficiently small $`\beta > 0`$, letting $`M \in \mathcal{O}_\beta`$ be a closest $`L^2(X)`$ element of the orbit,*

```math
e_\perp(N) = W_X(N) - w_\beta \ge c\beta\bigl(\|N - M\|_{H^1(X)}^2 + \|j_N - j_M\|_2^2\bigr),
```

   *valid **globally** over all degree-$`2`$ slices at $`d = 2`$, and over all degree-$`4`$ slices inside a fixed small $`L^2`$ tube $`\mathrm{dist}_{L^2}(N, \mathcal{O}_\beta) < \delta`$ (with **no** upper gradient assumption) at $`d = 4`$.*
2. *(Uniform-in-$`L`$ local concentration bound and first-exit barrier.) For $`L \ge 8`$ (globally at $`d = 2`$, inside the fixed $`L^2`$ tube at $`d = 4`$), partition $`S^1_L`$ into intervals $`I_i`$ ($`1 \le \lvert I_i\rvert \le 2`$) with $`a_i^2 = \int_{I_i} e/\beta`$ and $`A = \max_i a_i`$. Constructing a smoothed moving orbit frame $`M(z)`$ (without modifying $`N`$) and removing transverse and axial harmonic phases of the connection difference $`a`$ yields $`\|U - 1\|_{H^1(X \times I_i)} + \|a\|_{H^1(X \times I_i)} \le C b_i`$ ($`b_i = \sum_j e^{-c\,\mathrm{dist}(i, j)} a_j`$) and the degree estimate $`\lvert\deg U\rvert \le C\sum_i b_i^4`$, giving for sufficiently small $`A`$*

```math
\mathrm{dist}(\nu, d\mathbb{Z}) \le C A^2 \sum_i a_i^2 \qquad (\text{and } \le C A\sum_i a_i^2)
```

   *with constants independent of $`L`$ and small $`\beta`$. Thus for $`\nu \notin \{0, d\} \bmod 2d`$, $`E \ge c\beta`$ uniformly in $`L`$, and some interval $`I_i`$ must carry static excess $`\ge c\beta\min(1, \beta/E)`$. Moreover, for either $`d = 2`$ or $`d = 4`$, any slice path starting on $`\mathcal{O}_\beta`$ and exiting the fixed $`L^2`$ tube pays at least $`c\sqrt{\beta}`$ inside the inner-to-outer annulus $`[\delta_1, \delta]`$ (even if cheaper slices exist outside the tube for $`d = 4`$; small localized ball insertions need not cross this annulus).*
3. *(Persistence during smooth free evolution.) For any smooth dynamical evolution ($`a = 0`$) on $`D = A(1 - t) > 0`$ ($`A = \det C_{\mathrm{sp}}, t = N_t^{\mathsf{T}} C_{\mathrm{sp}}^{-1} N_t`$), the canonical kinetic energy density $`[\sqrt{A}((1 - t)^{-1/2} - 1) + \alpha A t]/(1 + 2\alpha)`$ is strictly nonnegative pointwise. Because total excess energy $`\mathcal{E}`$ and topological classes are conserved, at **every** time of smooth existence some interval of length $`\le 2`$ carries static excess $`\ge c\beta\min(1, \beta/\mathcal{E})`$ (globally for $`d = 2`$; while inside the tube for $`d = 4`$, with first exit requiring $`\mathcal{E} \ge c_1\min(\sqrt{\beta}, \beta L)`$; neither global regularity nor retention of the same interval location is claimed).*

### Tier II — Verified Numerical Certificates (Package 216)

**Table 5. Relative-class holomorphic pencil and rigid-spin controls (`packet_216/raw/pencil.json`) and connection-difference Chern–Simons recovery vs. bare mean-subtraction sign error (`packet_216/raw/snapshot.json`).**

| Path / Grid $`N`$ | Max $`d`$ Err | $`\deg U`$ (`pencil`) | Max Chord | $`\min D`$ | $`\mathrm{CS}`$ (`snapshot`) | Bare Mean Sub | Max Fixed Err |
|---|---|---|---|---|---|---|---|
| `one`, `N = 24` (rej. chord) | `0.00135486837` | `0.999628448` | `1.33266518` | `1.00367427` | — | — | — |
| `one`, `N = 48` | `8.05659690e-08` | `0.999999905` | `0.791229977` | `1.00085696` | `0.999999881` | `-1.04782507` | `1.34813677e-04` |
| `one`, `N = 72` | `8.02558020e-12` | `1.00000000` | `0.546731512` | `1.00090143` | `1.00000000` | `-1.04782495` | `2.14923556e-06` |
| `reverse`, `N = 72` | `8.02558020e-12` | `-1.00000000` | `0.546731512` | `1.00090143` | `-1.00000000` | `1.04782495` | `2.14923556e-06` |
| `spin2`, `N = 48` | `0` | `2.00000000` | `0.142744646` | `1.02570209` | `2.00000000` | `1.33226763e-15` | `1.07343199e-06` |
| `spin4`, `N = 48` | `0` | `4.00000000` | `0.142744646` | `1.02570209` | `4.00000000` | `2.66453526e-15` | `2.14686397e-06` |

**Table 6. Holomorphic-path integrals and exact excess work across $`L \in \{8, 16, 32\}`$, $`\alpha \in \{0, 0.003095\}`$ (`packet_216/raw/pencil.json`, finest grids) and $`d = 2`$ neck-pinching scaling (`packet_216/raw/neck.json`).**

| Path / Pinch $`1/\lambda`$ | Grid $`N`$ / Length $`L`$ | $`\alpha`$ / Degree $`d`$ | Work $`W`$ / Chord | Ref $`W_{\mathrm{ref}}`$ / $`\lambda^2 G`$ | Excess $`\Delta W`$ / $`\lambda\sqrt{j_{\mathrm{pole}}}`$ |
|---|---|---|---|---|---|
| `one` (`G_b = 1771.77007`, `A = 6032.52549`, `K = 29.3508464`) | `L = 8` | `0` | `405.700720` | `402.123860` | `3.57686083` |
| `one` (`B = 3567.18796`) | `L = 8` | `0.003095` | `599.095878` | `445.723008` | `153.372870` |
| `one` | `L = 16` | `0` | `806.069135` | `804.247719` | `1.82141575` |
| `one` | `L = 16` | `0.003095` | `1190.83490` | `891.446016` | `299.388889` |
| `one` | `L = 32` | `0` | `1609.41095` | `1608.49544` | `0.915513241` |
| `one` | `L = 32` | `0.003095` | `2377.93060` | `1782.89203` | `595.038563` |
| `spin2` (`G_b = 885.885036`, `K = 11.3964375`) | `L = 32` | `0` | `804.603708` | `804.247719` | `0.355988436` |
| `spin4` (`G_b = 1771.77007`, `K = 22.7928750`) | `L = 32` | `0.003095` | `1783.73118` | `1782.89203` | `0.839144134` |
| Neck `1/λ = 4` (`N = 256`) | `256` | `2.00000000` | `0.099764021` | `346.367198` | `6.39256801` |
| Neck `1/λ = 8` (`N = 256`) | `256` | `2.00000000` | `0.198787482` | `342.603264` | `6.39256801` |
| Neck `1/λ = 16` (`N = 256`) | `256` | `2.00000000` | `0.391811236` | `342.364952` | `6.39256801` |
| Neck `1/λ = 32` (`N = 256`) | `256` | `2.00000085` | `0.742066391` | `342.357606` | `6.39256801` |

---

<a id="p217"></a>
## 5. Sharp $`O(h)`$ Scaling, Universal Profile-Decomposition Threshold $`C_{\mathrm{loc}}`$, Certified Distributed $`d = 4`$ Dominance, and the Open Double-Column Alternative (Package 217)

### Tier I — Exact Continuum Results

**Theorem 5.1 (Slow-Scale Holomorphic Compactness, Sharp $`O(h)`$ Scaling & Mandatory $`h`$-Ball Concentration in Regime A, and Universal Profile-Decomposition Threshold $`C_{\mathrm{loc}}`$ Without Ball Assumptions).**
*Set $`h = \sqrt{\beta} \downarrow 0`$, $`Z = h z`$, $`W = \sqrt{D_3}`$, $`u = \sqrt{D_2} - 1 - j \ge 0`$, $`p = W - \sqrt{D_2} \ge 0`$, and consider smooth static maps on $`X \times S^1_L`$ ($`L \ge 8`$) with zero mixed degrees and relative twist $`\nu \bmod 2d`$. Define **Regime A** ($`d = 2`$ globally, or $`d = 4`$ inside the fixed $`L^2`$ tube of Theorem 4.2, with $`hL \ge c > 0`$ and $`E \le C_* h`$) and **Regime B** (bounded slow period $`0 < c \le hL \le C`$, arbitrary degree-$`d`$ slices, $`W_{\mathrm{full}} \le 4\pi d L + O(h)`$, limiting slow period $`P_0 > 0`$; $`E`$ may have either sign).*
1. *(Slow-scale holomorphic compactness with zero degree drop.) In both Regime A and Regime B, for any sequence of slow-axis origins, a subsequence converges uniformly in $`L^2(X)`$ on every bounded $`Z`$-window to a path $`m(Z)`$ of **smooth full-degree holomorphic maps** (continuous in $`C^\infty(X)`$, locally $`H^1_Z`$ in parameters): degree drop at any exceptional $`Z_0`$ is excluded because Morrey's inequality with $`\int_X\lvert d_X m\rvert^4 = 4 G(m)`$ would force $`c/(1 + G(m(Z))) \le \|m(Z) - m(Z_0)\|_2^2 \le C\lvert Z - Z_0\rvert`$, contradicting integrability of $`G(m)`$. On bounded slow periods,*

```math
\liminf_{h \downarrow 0}\frac{E}{h} \ge \mathcal{A}[m] = \int_0^{P_0}\left(\frac{1}{2}\|m_Z\|_{L^2(X)}^2 + G(m) - G_0\right)dZ,
```

   *attained by smoothing any $`H^1`$ holomorphic path $`m(Z)`$ (`SLOW.md`).*
2. *(Short-circle no-tube bound and sharp $`O(h)`$ scaling with mandatory $`h`$-ball concentration in Regime A.) For any fixed upper bound on $`hL`$ (e.g., $`L \ge 8, hL \le 1`$) and $`\nu \notin \{0, d\}`$, $`W_{\mathrm{full}} - 4\pi d L \ge c h`$ holds for all sufficiently small $`h`$ with **no** tube restriction (giving $`E \ge c' h`$ for $`hL \le c_0`$). For $`hL \ge c > 0`$ in Regime A or B, if the physical-$`h`$-ball mass vanishes,*

```math
\sup_{B_h}\frac{1}{h}\int_{B_h} W \longrightarrow 0,
```

   *then critical transverse-primitive control (`DEFECT.md`, using $`\|Q\|_4 \le C\|g\|_{4/3}`$, $`h\|A\|_\infty = o_\lambda(1)`$, and harmonic-phase elimination on $`X \times S^1_L`$) proves $`\nu(N, M) = 0 \bmod 2d`$ for the smoothed holomorphic path $`M`$. Because in Regime A any slow holomorphic loop carries only $`\nu \in \{0, d\}`$, the $`c\beta`$ vs. $`C\sqrt{\beta}`$ gap of Package 216 closes sharply: for all $`\nu \notin \{0, d\}`$ and $`L \ge 8`$,*

```math
c h \le E \qquad (\text{and } \inf E = \Theta(h) \text{ for } \nu = \pm 1 \text{ uniformly in } L \ge 8),
```

   *and whenever $`hL \ge c_0`$ and $`E \le C_* h`$, there **must** exist a physical ball $`B_h`$ of radius $`h`$ with $`\int_{B_h}\sqrt{D_3} \ge c_1 h`$ (and a length-$`2h`$ interval with $`\int_I e \ge c_3 h`$). By Theorem 4.2.3, both concentration bounds persist at every smooth dynamical time under conserved total dynamical excess $`\mathcal{E} \le C_* h`$ (globally for $`d = 2`$, and while all slices remain inside the fixed $`L^2`$ tube for $`d = 4`$; this does not assert persistence of a single ball trajectory).*
3. *(Universal profile-decomposition lower bound $`C_{\mathrm{loc}}`$ without ball or symmetry assumptions.) For any divergence-free vector field $`B \in L^1(\mathbb{R}^3) \cap L^2(\mathbb{R}^3)`$ with $`A_1 = \|B\|_1`$, $`A_2 = \|B\|_2^2`$, and helicity $`\mathcal{H}(B) = \int \mathrm{curl}^{-1} B \cdot B`$, projecting onto the single circular-helicity eigenmode $`P_\pm(\hat k)`$ of $`i\hat k \times`$ ($`\lvert P_\pm(n)v\rvert^2 = (\lvert v\rvert^2 - \lvert n \cdot v\rvert^2)/2`$ for real $`v`$) and applying Minkowski's inequality on spheres plus level-set maximization up to $`K^3 = 18\pi^2 A_2/A_1^2`$ proves the sharp-constant Fourier bound*

```math
\lvert\mathcal{H}(B)\rvert \le C_F (A_1 A_2)^{2/3}, \qquad C_F = \frac{3}{2(18\pi^2)^{1/3}}, \qquad C_{\mathrm{loc}} = 2\left(\frac{16\pi^2}{C_F}\right)^{3/4} > 239.976884.
```

   *(First established for vanishing-ball insertions $`r \to 0`$ at arbitrary rate in `BALL.md`, compared against the stereographic Hopf map trial $`A_1 = \|B\|_1 = 16\pi^2 R, A_2 = \|B\|_2^2 = 32\pi^2/R`$ optimizing at $`R = \sqrt{2}`$ to $`32\sqrt{2}\pi^2 \approx 446.647309`$.) Relative to conditional critical sections $`S(p)`$ on the compact holomorphic subset of `SLOW.md`, splitting $`F_N - F_M = R + T`$ into small-$`L^2`$ and large-$`L^1/L^2`$ parts yields $`16\pi^2\nu(N, M) = \int (*T) \cdot \mathcal{K}(*T) + o(1) \bmod 32\pi^2 d`$. Extracting a countable family of translated weak $`L^2`$ profiles $`B_h(y) = h^2(*T)(hy) \rightharpoonup B_i`$ ($`\mathrm{div}\,B_i = 0`$, $`\int_{\mathbb{R}^3} B_i = 0`$, killing background flux cancellation via $`\int (B_i)_z = 0`$) recovers the entire missing twist as $`16\pi^2 n = \sum_i \mathcal{H}(B_i)`$ ($`n \equiv \nu(N) - \nu(M) \bmod 2d`$), while costing at least $`\sum_i (\|B_i\|_1 + \|B_i\|_2^2)`$ in excess $`E/h`$. By subadditivity of $`s \mapsto s^{3/4}`$, **without any vanishing-ball, symmetry, or single-center hypothesis**:*

```math
\liminf_{h \downarrow 0}\frac{E}{h} \ge C_{\mathrm{loc}}\,\mathrm{dist}(\nu, d\mathbb{Z})^{3/4} \quad (\text{Regime A, } hL \ge c > 0, \nu \notin \{0, d\}),
```

   *and in Regime B, along any subsequence converging to $`m`$ as in Part 1 at fixed relative class $`\nu(N)`$,*

```math
\liminf_{h \downarrow 0}\frac{E}{h} \ge \mathcal{A}[m] + C_{\mathrm{loc}}\,\mathrm{dist}\bigl(\nu(N) - \nu(m), 2d\mathbb{Z}\bigr)^{3/4}.
```

**Theorem 5.2 (Certified Distributed $`d = 4`$ Dominance Strictly Below $`C_{\mathrm{loc}}`$ and the Open Double-Column Compactness Alternative).**
1. *(Certified distributed $`d = 4`$ upper bound $`< 223 < C_{\mathrm{loc}}`$.) On the double torus $`X_2 = \mathbb{C}/(2, \tau)`$ ($`d = 4, hL \ge 1`$, no tube restriction), define on $`0 \le t \le 1`$ ($`U = e^{2\pi i t}`$) the paired-pole holomorphic loop*

```math
G = \frac{3}{8}(c f_1 + e f_3), \quad A = f_0 + (1 - U) G, \quad B = f_2, \quad D(t) = 1 + 1.125(1 - \cos 2\pi t), \quad \Omega(t) = 2(1 - \cos 2\pi t), \quad \frac{dt}{dZ} = v(t) = 20 - 17\cos 2\pi t,
```

   *with spinor $`(e^{-i\int_0^t \Omega(s)\,ds} A/\sqrt{D}, B)`$ and explicit rounding parameters $`c = -0.8609186691537587 + 1.121971053593862i`$, $`e = -1.121971053593862 - 0.8609186691537587i`$. Inside $`\lvert U\rvert \le 1`$, there is a unique simple common zero near $`U = -1/3, w_0 = 1/4`$ (so $`\nu = 1 \bmod 8`$ and zero mixed degrees). The slow-time duration is $`P_1 = \int_0^1 dt/v(t) = 1/\sqrt{111}`$, and closing the accumulated phase along the stationary orbit over the remaining interval $`1 - P_1`$ costs exactly $`4\sqrt{3}/[3(1 - 1/\sqrt{111})] < 2.56`$. Analytic strip continuation on widths $`(0.25, 0.12, 0.24)`$ rad (`CERT.md`, `strip.json`, `trial.json`) bounds $`\Re H > 0.07`$ in each strip, quadrature aliasing $`< 0.03`$ at $`N = 144`$, and floating-point rounding $`< 0.2`$ (under IEEE binary64 + `mpmath.iv`), certifying $`S = V + K \in (219, 220)`$ (`219.319480`, with $`V = 66.475861`$ and $`K = 152.843619`$; reversing the sign of $`\Omega`$ raises the kinetic term $`K`$ alone from `152.843619` to `516.887290`, raising total $`S = V + K`$ to `583.363151`). Smoothing $`H^1`$ joints and $`O(\beta)`$ endpoint matching within the holomorphic manifold adds $`< 0.1`$, proving*

```math
\limsup_{h \downarrow 0}\frac{E}{h} < 223 < 239.976884 < C_{\mathrm{loc}},
```

   *strictly cheaper than every vanishing-ball insertion and every Regime-A sequence (including arbitrary tails and multi-spot concentrations).*
2. *(Exact open double-column alternative.) Let $`M_1^{\mathrm{all}}(h)`$ be the infimum of $`E`$ over all smooth compactly supported perturbations of the exact $`d = 4`$ column on $`X_2 \times \mathbb{R}`$ with $`\nu = 1 \bmod 8`$, zero mixed degrees, and **no** tube condition. For each sufficiently small $`h > 0`$, an exact dichotomy holds (`FREE.md`):*
   - *Branch 1:* If at least one degree-$`4`$ slice satisfies $`W_X(N) < w_\beta`$, then $`M_1^{\mathrm{all}}(h) = -\infty`$ (by connecting to the cheaper slice, dwelling arbitrarily long, and returning along the same path without altering mixed degrees or $`\nu`$).
   - *Branch 2:* If $`e_\perp \ge 0`$ on all degree-$`4`$ slices, then along any such sequence $`h \downarrow 0`$,*

```math
0 < c \le \frac{M_1^{\mathrm{all}}(h)}{h}, \qquad \limsup_{h \downarrow 0}\frac{M_1^{\mathrm{all}}(h)}{h} < 223.
```

   *In Branch 2, every family with $`E \le 223 h`$ transfers its entire relative twist into the smoothed conditional-section path $`S(p_1)`$, and every near-minimizing ($`+o(h)`$) family satisfies **vanishing $`h`$-ball concentration***

```math
\sup_{B_h}\frac{1}{h}\int_{B_h} W \longrightarrow 0
```

   *(directly opposite to $`d = 2`$ and Regime A), with $`M_1^{\mathrm{all}}(h)/h`$ coinciding up to $`o(1)`$ with the infimum of $`\int (\tfrac{1}{2}\|p_Z\|_{2,X}^2 + V_h(p)/h^2)\,dZ`$ over compact-holomorphic paths returning to the background projection (neither existence nor uniqueness of a minimizer is claimed). On a fixed slow period $`hL \to P \ge 1`$ assuming $`G \ge G_0`$ on all degree-$`4`$ holomorphic maps, the limiting infimum equals the minimum of $`\mathcal{A}[m]`$ over degree-$`4`$ holomorphic loops of class $`\nu = 1`$ (achieved in the slow limit).*

### Tier II — Verified Numerical Certificates (Package 217)

**Table 7. Universal lower constant $`C_{\mathrm{loc}}`$, stereographic Hopf ball trial, outward-rounded (`ceil`) strip-analytic Fourier majorants (`packet_217/raw/strip.json`), and certified distributed $`d = 4`$ trial (`packet_217/raw/trial.json`).**

| Audit Suite / Axis / Grid | $`A_1`$ / $`\sum\lvert H_k\rvert`$ / $`\min H`$ | $`A_2`$ / $`\sum l^2\lvert H_k\rvert`$ / $`\mathrm{err}_d`$ | $`R`$ / $`\cosh - 1`$ / $`P_1`$ | Trial / $`e^{s\lvert l\rvert}`$ / $`V`$ | $`C_F`$ / $`K e^{s\lvert l\rvert}`$ / $`K`$ | Lower / $`K^2 e^{s\lvert l\rvert}`$ / $`S`$ | Sec. Sum / Wrong-$`\Omega`$ $`K`$ |
|---|---|---|---|---|---|---|---|
| Ball Hopf `N = 32` | `157.913670` | `315.827341` | `1.41421356` | `446.647309` | `0.266829500` | `239.976884` | — |
| Ball Hopf `N = 64` | `157.913670` | `315.827341` | `1.41421356` | `446.647309` | `0.266829500` | `239.976884` | — |
| Strip axis `t` | `10.200662` | `4.6972944` | `0.14755658` | `11.534813` | `57.005808` | `505.38502` | `4.2982841` |
| Strip axis `X` | `10.200662` | `22.783476` | `0.16602246` | `11.563123` | `62.293149` | `578.39890` | `5.0856423` |
| Strip axis `Y` | `10.200662` | `5.3731743` | `0.15613617` | `11.505138` | `61.340364` | `557.72204` | `5.0194667` |
| Certified trial `N = 72` | `0.254352199` | `4.44089210e-16` | `0.0949157996` | `66.4758606` | `152.843619` | `219.319480` | `516.887290` |
| Certified trial `N = 144` | `0.254352199` | `4.44089210e-16` | `0.0949157996` | `66.4758606` | `152.843619` | `219.319480` | `516.887290` |

*Note on Table 7:* The orbit-return cost for `N = 72, 144` is $`4\sqrt{3}/[3(1 - P_1)] = 2.5515870`$, giving total $`219.319480 + 2.551587 = 221.871067 < 222.56 < 223`$, strictly below the outward lower bound `239.976884` ($`\le C_{\mathrm{loc}} = 239.97688407\ldots`$).

**Table 8. Refined exploratory double-torus path diagnostics at $`b = 0.75`$ (`packet_217/raw/refine.json`, $`N = 72`$) and grid-converged $`N = 48`$ reference comparisons (`packet_217/raw/polar.json`; unclosed 5-mode velocity-subtracted column is exploratory diagnostic only, NOT a fixed-period upper bound).**

| Variant / Grid | Parameter $`b`$ | Max Chord | Max $`d`$ Err | Fixed-Speed $`S`$ | Relaxed 5-Mode (Unclosed Diag.) |
|---|---|---|---|---|---|
| `paired`, `N = 72` | `0.75` | `0.316537090` | `8.88178420e-16` | `241.735128` | `196.045574` |
| `single`, `N = 72` | `0.75` | `0.565236446` | `4.36855441e-10` | `361.181565` | `276.370229` |
| `raw`, `N = 72` | `0.75` | `0.570317411` | `5.03030506e-10` | `444.774811` | `366.023128` |
| `paired`, `N = 48` | `0.75` | `0.468332854` | `6.00230976e-12` | `241.703876` | `196.014323` |
| `paired`, `N = 48` | `1.00` | `0.500100641` | `2.65516498e-11` | `301.070957` | `222.040646` |
| `single`, `N = 48` | `0.75` | `0.831255123` | `1.02424007e-06` | `361.095939` | `276.284929` |
| `raw`, `N = 48` | `0.75` | `0.829560059` | `9.21047991e-07` | `444.689971` | `365.938287` |

---

## 6. Tier III — Explicit Exclusions, Rejected Controls, and the `OPEN` Ledger

### 6.1 Summary of Rejected Controls and Methodological Guardrails

Across Packages **214–217**, the following preliminary approximations, coarse discretizations, and non-equivalent interpretations were explicitly rejected in primary `REJECTED.md` logs:
- **Package 214 (`packet_214/REJECTED.md`):** (i) Finite doublings or finite phase sampling cannot certify the continuous Brillouin torus, and checking only the two area-visible shift modes misses internal axes. (ii) An $`O(\alpha^2)`$ Hessian error estimate without the $`\lvert p\rvert^2`$ factor (or without Klein-block inversion parity) cannot prove uniformity down to $`\lvert p\rvert \ll \sqrt{\alpha}`$. (iii) Non-symmetrized Fourier inversion up to $`q \le 225`$ failed the residual gate; restoring exact symmetry in computing the analytical inverse up to $`q \le 324`$ passed (`1.207e-23 < 1e-22`). (iv) An initial factor-of-4 scaling bug in converting half-period derivatives to physical eigenvalues was immediately caught by direct doubling checks and corrected to $`(c/2)^2 = 4/C^2`$. (v) Equal phase speed at an isolated crossing angle does not equate cones or cause linear energy exchange; negative cell-energy derivative in $`L`$ is fully compatible with fixed-lattice Bloch positivity.
- **Package 215 (`packet_215/REJECTED.md`):** (i) Equal phase speeds at $`k`$ do not guarantee doubling resonance at $`2k`$ (angle shifts by $`O(k^2)`$). (ii) Linear orthogonality does not forbid $`u\theta\theta`$ transfer; conversely, a pure trivial input generates no nontrivial character without umklapp. (iii) Freezing the background map produces a spurious $`O(1)`$ vertex even at $`\alpha = 0`$, and dropping cross-inertia flips the sign of $`V`$ already at $`60^\circ`$. (iv) The second polynomial root ($`x \approx 0.684369`$) lies outside $`h^2 \ge 0`$, and the vanishing of $`\mathcal{A}_y`$ at $`90^\circ`$ is a projection zero, not a zero of the wave. (v) The discrete grid minimum of $`R`$ shifted by $`\sim 0.00024`$ between $`N = 64`$ and `128` and is not used as a continuum value; continuum positivity comes strictly from the weighted Fourier norm; roundoff-level negative samples of $`j`$ near branch points cannot change degree. (vi) Secular $`t`$-growth in the amplitude derivative cannot be extrapolated to $`t \to \infty`$ at fixed nonzero amplitude.
- **Package 216 (`packet_216/REJECTED.md`):** (i) Pinning one arrow to the third frame axis fails to glue on a torus; raw subtraction of the mean connection flips even the sign of `one` (`-1.047825` vs. `+1`). (ii) An initial generator sign typo (`2 - exp` instead of `exp`) produced degree `0` and altered $`G`$; fixed and guarded by negative tests. (iii) Coarse grids (`N = 24` for `one`/`reverse`, coarse `neck` grids where quadrature gave `5.99` for true degree `2`) failed the chord gate (`chord < 1`) and were rejected. (iv) At $`\alpha = 0`$, both 3D ball shrinking and full-column neck pinching give zero infimum; the $`d = 2`$ holomorphic prohibition does not extend to noncompact defect limits. (v) Local concentration proves energy on *some* unit-scale interval without pinning its location or proving separate conservation laws.
- **Package 217 (`packet_217/REJECTED.md`):** (i) Relative twist is defined only modulo $`2d`$; neither absolute local knot counts nor integer charges of individual limit profiles follow from it. (ii) Averaging area transversely before computing the relative integral fails because axial harmonics accumulate $`O(L)`$ error. (iii) A single $`h`$-ball lower bound does not force all missing twist into one ball (countably many shifted profiles are allowed in $`16\pi^2 n = \sum_i \mathcal{H}(B_i)`$). (iv) Unclosed 5-mode velocity projection (`relaxed` column in Table 8) cannot be used as a fixed-period loop upper bound; only the explicitly closed `TRIAL` path with verified $`\Omega`$-sign and paid orbit return is certified (`< 223`). (v) Comparing two upper bounds (e.g., Hopf trial vs. distributed trial) is never used to claim strict dominance: strict dominance rests solely on `TRIAL < 223` vs. the universal lower bound `C_loc > 239.976884`.

*Internal cross-package resolutions within Paper LIX:* Package 214's `OPEN` item #4 (whether $`u\theta\theta`$ transfer survives at the symmetry-protected crossing) is resolved positively by Theorem 3.1 (Package 215), and Package 216's `OPEN` item #1 (the $`c\beta`$ vs. $`C\sqrt{\beta}`$ scaling gap for unit relative twist) is resolved sharply to $`\Theta(h) = \Theta(\sqrt{\beta})`$ by Theorem 5.1 (Package 217). All remaining unresolved pure-PDE questions are recorded in Table 9 (note: raw `packet_216/OPEN.md` is excluded from the public ZIP because it references an internal project note and is itemized by SHA-256 in `manifest.json`; its pure-PDE open frontiers are anchored directly to the clean primary derivations `packet_216/OWN.md`, `packet_216/SECTION.md`, `packet_216/LOCAL.md`, and `packet_216/TIME.md`).

### 6.2 Master `OPEN` Ledger (Table 9)

**Table 9. Unresolved pure-PDE questions across Packages 214–217 (`14` open rows, verified archive provenance and honest `open` polarity).**

| Open ID | Pkg | Exact Unresolved Pure-PDE Question | Primary Archive Source | Status |
|---|---|---|---|---|
| `OPEN-LIX-01` | `214` | Quantitative lower bounds on $`\alpha_*(L)`$ and $`\rho_*(T)`$ (in particular, finite-parameter sign certification at $`\alpha = 0.003095`$ on the unit period); at $`\alpha = 0`$ an 8-mode flat zero band returns at every momentum. | `packet_214/OPEN.md` | `open` |
| `OPEN-LIX-02` | `214` | Cover-independent nonlinear basin of attraction, strong-reconfiguration fate, nonlinear damping, alternative stationary branches, global minimality, and 3D localization beyond the uniform degree-2 column. | `packet_214/OPEN.md` | `open` |
| `OPEN-LIX-03` | `214` | Free period/metric selection (isotropic expansion lowers cell work in `SCALE.md`), lattice defects, domain walls, and free bulk phases. | `packet_214/OPEN.md` | `open` |
| `OPEN-LIX-04` | `215` | What fills the internal resonant zero $`V(\varphi_0) = 0`$ first: finite angular bandwidth (linear tangential deviation) vs. quartic amplitude order (next parity-allowed trivial output; nonvanishing unproved). | `packet_215/OPEN.md` | `open` |
| `OPEN-LIX-05` | `215` | Beyond the mixed second amplitude derivative: finite-amplitude saturation, zero-band permanent shift/memory, local excess trapping, nonlinear lattice stability, lifetime, and $`h = 0`$ packet separation. | `packet_215/OPEN.md` | `open` |
| `OPEN-LIX-06` | `215` | Explicit numerical smallness threshold for $`(\alpha, k)`$, higher-order shift of $`\varphi_0`$, and behavior on deformed, free-period, or rotating backgrounds. | `packet_215/OPEN.md` | `open` |
| `OPEN-LIX-07` | `215` | Full finite-amplitude, finite-$`\alpha`$ late axial current, higher-band competition, and fully 3D localized shape-mode evolution (no direct 3D time evolution run in Package 215). | `packet_215/OPEN.md` | `open` |
| `OPEN-LIX-08` | `216` | Global minimality of $`G = \int j^2`$ over all holomorphic degree-$`4`$ maps on the double torus $`X_2`$ outside the fixed $`L^2`$ tube. | `packet_216/SECTION.md` | `open` |
| `OPEN-LIX-09` | `216` | Dynamic retention, migration, or splitting of localized excess intervals over time, and existence of a stationary $`\nu = 1`$ local minimum on the infinite column. | `packet_216/TIME.md` | `open` |
| `OPEN-LIX-10` | `216` | Unconstrained finite-$`\beta`$ variational continuation on the double cell comparing localized ball-insertion and distributed $`L \sim \beta^{-1/2}`$ pencil branches (global optimality vs. local descent). | `packet_216/OWN.md` | `open` |
| `OPEN-LIX-11` | `217` | Existence or nonexistence of a holomorphic degree-$`4`$ slice on the double triangular cell with $`G < G_0`$ (deciding Branch 1 $`M_1^{\mathrm{all}}(h) = -\infty`$ vs. Branch 2 finite delocalized infimum in Theorem 5.2). | `packet_217/OPEN.md` | `open` |
| `OPEN-LIX-12` | `217` | Whether the profile-decomposition constant $`C_{\mathrm{loc}} \approx 239.976884`$ equals the true vacuum unit-Hopf infimum (requiring sphere-valued map realization of limit flux profiles $`B_i`$), plus sharp mixed-scale constants as $`hL \to 0`$. | `packet_217/OPEN.md` | `open` |
| `OPEN-LIX-13` | `217` | Exact minimal degree-$`4`$ loop at fixed slow period $`P`$, optimal twist-rate and translation compensation, and whether $`V_h(p)/h^2`$ can be replaced by $`G(p) - G_0`$ as $`hL \to \infty`$ in `FREE.md`. | `packet_217/OPEN.md` | `open` |
| `OPEN-LIX-14` | `217` | Post-release nonlinear dynamics, global regularity, single-center retention, and eigenfrequencies of the $`\nu = 1`$ structures (noting the $`\beta > 0`$ thresholds do not pass continuously to $`\alpha = 0`$). | `packet_217/OPEN.md` | `open` |

---
