# Study LXXXI

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. Local notation, section and equation numbers belong to this study. Verify the action and the exterior in each argument. The common starting point is [A–C](../base/CORE.md). References to original tables and computations describe the source edition. A missing line is marked below.

## 1. Action, Field Kinematics, Symbol Conventions, and Verification Architecture

All dynamical, variational, spectral, and topological results in this monograph refer strictly to the unmodified, potential-free determinantal $`S^2`$ sigma-model action on four-dimensional Minkowski spacetime $`\mathbb{R}^{1,3}`$ (flat signature $`-+++`$, $`c = 1`$) with dimensionless parameter $`\alpha \ge 0`$:

```math
\mathcal{L}_\alpha(N, \partial N) = F_\alpha(1) - F_\alpha(D), \qquad F_\alpha(D) = \frac{\sqrt{D} + \alpha D}{1 + 2\alpha} = l_\alpha\sqrt{D} + \beta D, \qquad l_\alpha = \frac{1}{1 + 2\alpha}, \qquad \beta = \alpha l_\alpha \in \bigl[0, \tfrac{1}{2}\bigr),
```

where $`N : \mathbb{R}^{1,3} \to S^2 \subset \mathbb{R}^3`$ is a smooth unit-vector field ($`\lvert N\rvert = 1`$) and the induced spacetime metric determinant is

```math
g_{\mu\nu} = \eta_{\mu\nu} + \partial_\mu N \cdot \partial_\nu N, \qquad C = I + B B^{\mathsf{T}}, \qquad G_{\mathrm{sp}} = I + B^{\mathsf{T}} B, \qquad D = -\det(g) = \det(G_{\mathrm{sp}})\bigl(1 - U^{\mathsf{T}} C^{-1} U\bigr) > 0,
```

with $`U = N_t`$ and $`B`$ having spatial derivative columns $`N_i = \partial_i N`$ in an orthonormal frame of $`T_N S^2`$. Throughout Sections 2–5 we work strictly on the pure root branch $`\alpha = 0`$ ($`\mathcal{L}_0 = 1 - \sqrt{D}`$) with quiet constant exterior ($`a = 0`$). Writing $`J_0 = \det G_{\mathrm{sp}} = \det C`$ and the tangent operator $`L_{\mathrm{tan}} = \sqrt{\det A_{\mathrm{tan}}}\,A_{\mathrm{tan}}^{-1}`$ ($`A_{\mathrm{tan}} = I + \partial_\mu N \otimes \partial^\mu N`$), the Legendre transform and Euler–Lagrange equation take the equivalent forms

```math
h_{\mathrm{en}} = \frac{J_0}{\sqrt{D}} = \sqrt{J_0 + \Pi^{\mathsf{T}} C \Pi} = \sqrt{J_0 + \lvert\Pi\rvert^2 + \lvert S\rvert^2}, \qquad \Pi = h_{\mathrm{en}} C^{-1} U = L_{\mathrm{tan}} U, \qquad e = h_{\mathrm{en}} - 1, \qquad S_i = -\Pi \cdot N_i = -\sqrt{D}\,g^{0i},
```

```math
T_{ij} = \delta_{ij} - \sqrt{D}\,g^{ij} = (1 - \sqrt{D})\delta_{ij} + N_i^{\mathsf{T}} L_{\mathrm{tan}} N_j, \qquad g^{\mu\nu}\bigl(N_{\mu\nu} + N\,(N_\mu \cdot N_\nu)\bigr) = 0, \qquad \nabla_\mu\bigl(L_{\mathrm{tan}} \partial^\mu N\bigr) = 0,
```

with exact local energy, momentum, and $`SO(3)`$ conservation laws $`\partial_t e + \partial_i S_i = 0`$, $`\partial_t S_j + \partial_i T_{ij} = 0`$, and $`\partial_t \mathbf{q} + \partial_i \mathbf{j}_i = 0`$ ($`\mathbf{q} = N \times \Pi`$). Subtracting the closed transverse area two-form $`F = F_{xy} = N \cdot (N_x \times N_y)`$ yields the exact non-negative excess energy conservation law

```math
e_{\mathrm{ex}} = e - F \ge 0, \qquad S_{\mathrm{ex}} = S + (F_{ty}, -F_{tx}, 0), \qquad \partial_t e_{\mathrm{ex}} + \mathrm{div}\,S_{\mathrm{ex}} = 0.
```

To prevent any symbol collision across Sections 1–6, every section-local quantity carries an explicit disambiguated symbol:
- **Global:** $`\alpha = 0`$, $`a = 0`$, $`D = -\det g > 0`$, $`h_{\mathrm{en}} = 1 + e`$, $`U = N_t`$, $`\Pi`$ (canonical momentum), $`S = -B^{\mathsf{T}}\Pi`$ (energy flux / momentum density), $`T_{ij}`$ (spatial stress), $`F_{\mu\nu} = N \cdot (N_\mu \times N_\nu)`$, $`F = F_{xy}`$, $`e_{\mathrm{ex}} = e - F \ge 0`$.
- **Section 2 (Package 302, open transverse plane $`(x, y)`$, straight longitudinal axis $`s`$, transverse degree $`+1`$):** static thread $`N_\lambda = (2\lambda x, -2\lambda y, r^2 - \lambda^2)/(r^2 + \lambda^2)`$ ($`\lambda > 0`$, $`r^2 = x^2 + y^2`$), conformal factor $`d = 4\lambda^2/(r^2 + \lambda^2)^2`$, transverse weight $`p = d/(1 + d)`$ (distinct from momentum), $`a_0 = 1/(1 + d)`$, moving coordinates $`Y = (x, y) - c`$ with $`c = \varepsilon C`$, $`C = f(s - t) + g(s + t)`$, complex shear $`Z = \frac{1}{2}(C_s^2 - C_t^2) = 2 f' g'`$, full-sphere tangent perturbation $`u`$ ($`w = \sqrt{d}\,u`$), $`\partial_+ = \partial_x + i\partial_y`$, $`D_m = \partial_r - m/r`$, $`D_m^* = -\partial_r - (m + 1)/r`$, dilation functional $`\mathcal{D}_{\mathrm{dil}}`$, radial operator $`H_{\mathrm{rad}} = B^* a_0 B`$ ($`B = \partial_r + 1/r + 2r/(r^2 + \lambda^2)`$), source $`S_{\mathrm{rad}} = p'/\sqrt{d}`$, transverse frequency $`q = \sqrt{\Omega^2 - K^2} > 0`$, normalized regular eigenfunction $`\psi_q`$, overlap $`I(q) = \int_0^\infty \psi_q S_{\mathrm{rad}} r\,dr`$, stationary power $`\mathcal{P}_4`$, width-scaled variable $`x = r/\lambda`$, $`R_0 = 1 + x^2`$, spectral parameter $`\beta = q\lambda`$, operator $`\mathcal{H}_{n,q}`$, projections $`P_n(q, \lambda)`$, supersymmetric factor $`A = \partial_x - 1/(2x) + 2x/R_0`$, Bessel functions $`J_0, J_1, J_3, K_2`$, single-collision continuum energy $`\mathcal{W}_4`$, receding wedge $`\mathcal{O}_{\eta, t} = \{r > \eta t, \lvert s\rvert < (1 - \eta)t\}`$, finite train duration $`T`$.
- **Section 3 (Package 303, open transverse plane, straight axis $`s`$, transverse degree $`n = 2`$):** characteristic coordinates $`u = s - t, v = s + t`$, complex plane $`z = x + i y`$, stereographic map $`W = (a_1 z + a_0)/(z^2 + b_1 z + b_0)`$ (tail residue $`a_1`$, distinct from background rotation), inverse map $`P = 1/W = A_0(z - C)^2 + B_0`$, symmetric double pole $`P_0 = z^2/\lambda^2`$, sphere metric weight $`h = 4/(1 + \lvert P_0\rvert^2)^2`$ (distinct from energy density $`h_{\mathrm{en}}`$), connection $`\Gamma = -2\bar{P}_0/(1 + \lvert P_0\rvert^2)`$, $`d = h\lvert P_0'\rvert^2`$, $`\mu = h/(1 + d)`$, complex longitudinal invariant $`T_{\mathrm{cx}} = W_a W^a = 4 W_u W_v`$ (distinct from stress $`T_{ij}`$), complex current $`J^\mu`$, orthogonal zero-mode masses $`M_0 = \pi^2\lambda^2, M_1 = 2\pi\lambda^4, M_2 = \pi^2\lambda^6`$, polynomial inputs $`f(u, z), g(v, z)`$, $`Z = f_u g_v = \sum_{j=0}^4 Z_j z^j`$, branch-point operator $`\mathcal{H} = -4 h^{-1}\partial_z(\mu\partial_{\bar{z}})`$, zero-mode projection $`\mathcal{P}`$, continuum spectral measures $`\nu_j((0, \infty))`$, directional budgets $`\mathcal{W}_\pm`$, directional counters $`\mathcal{B}_\pm(\Omega)`$, cubic $`m = -4`$ operator $`\mathcal{K}`$ in $`x = r/\lambda, R_0 = 1 + x^4, \beta = 2\lambda`$, and projection $`P_4 = 256\lambda^4 A(2\lambda)`$.
- **Section 4 (Package 304, degree-two periodic return and fourth-order width nodes):** radial input $`f_* = R_0^{-4}`$ ($`R_0 = 1 + x^4`$), spectral measure $`d\rho(\beta)`$ of $`\mathcal{K}`$ normalized at $`Y_\beta(0) = 1`$, $`A(\beta) = \int_0^\infty x^7 Y_\beta f_*\,dx`$, current-field shorthands $`Q = \bar{P}`$, $`h_t, \Gamma_t`$, $`M_{\mathrm{cx}} = P_z P_{\bar{z}} + P_u P_v`$, cubic profile $`b_3(x)`$, nonlinear $`Q = Q_0`$ variable $`w = \Phi/(1 - \Gamma\Phi/2)`$ ($`\Phi = P - P_0`$), $`\gamma = -2 x^2/R_0`$, $`D_n^+ = \partial_x + n/x`$, fourth-order sources $`S_{31}, S_{22}`$ ($`s_{31}, s_{22}`$), regular radial functions $`J_q`$ ($`q^2 \in \{6, 8\}`$), and fourth-order projections $`T_6, T_8`$ with sensitivity margins $`\Delta_6, \Delta_8`$.
- **Section 5 (Package 305, curved directed threads and periodic exterior rigidity on $`\mathbb{R}^3`$):** spherical radius $`\rho = \lvert x\rvert`$, period $`T`$, velocity $`W = N_t`$, $`u = \rho W`$, $`y = (t, \omega) \in S^1_T \times S^2`$, adapted radial derivative $`L = \partial_\rho + V^A\partial_A`$, weighted variable $`v = (\rho + 1)^m u`$, radial energy $`E_m`$, tail norm $`I(b)`$; cylindrical coordinates $`(r, z, \phi)`$, rigid rotation $`N = n(r, z, \xi)`$ ($`\xi = \phi - \Omega t`$, $`\Omega \neq 0`$, light cylinder $`R_c = 1/\lvert\Omega\rvert`$, outer support radius $`r_*`$), boundary-cylinder invariants $`G = 1 + \lvert n_z\rvert^2`$, $`F_{\mathrm{edge}} = n_r \cdot n_z`$, $`V = -F_{\mathrm{edge}}/G`$, $`b_{\mathrm{edge}} = n_r + V n_z`$, $`c_{\mathrm{sym}} = j^2/G^2`$, $`a_{\mathrm{sym}} = (r^{-2} - \Omega^2)j^2/G`$, Carleman weight $`v_{\mathrm{C}} = e^{\tau\psi(r)} W`$; orthonormal cylindrical derivatives $`m_1 = N_r, m_2 = N_z, b = r^{-1} N_\phi`$, $`C_0 = I + m_1 m_1^{\mathsf{T}} + m_2 m_2^{\mathsf{T}}`$, $`j = \sqrt{\det C_0}`$, $`v_{\mathrm{rot}} = \Omega r`$, Routhian density $`\mathcal{I} = j\sqrt{1 + (1 - v_{\mathrm{rot}}^2) b^{\mathsf{T}} C_0^{-1} b} - 1`$, $`d_{\mathrm{loc}} = 1 + (1 - v_{\mathrm{rot}}^2)\lvert C_0^{-1/2} b\rvert^2`$; null-transport mismatch vector $`C_{\mathrm{mis}} = N_t + \sigma b`$ ($`\sigma = \pm 1`$), $`B_{\mathrm{loc}} = b^{\mathsf{T}} C_0^{-1} b`$, and $`M_{ij} = m_i^{\mathsf{T}} C_0^{-1} m_j`$.

Throughout this monograph, three epistemic tiers are strictly separated:
- **Tier I (Exact Continuum Theorems, Theorems 2.1–5.2):** Every coupling identity, dilation obstruction, radial long-wave limit, supersymmetric Bessel factorization, single-collision continuum formula, finite-train limit, nonlinear conformal counterflow exclusion, dual-front radiation payment, spectral moment sum-rule alternation theorem, third-order return equivalence, fourth-order angular protection, compact-velocity unique continuation theorem, outer light-cylinder curvature bound, local fixed-budget Routhian descent theorem, differential-rotation bound, and curved null-transport mismatch law is derived strictly inside unmodified $`\mathcal{L}_0`$ with complete hypotheses and explicit limit orders.
> [Line omitted in this extract.]
- **Tier III (Exclusions, Negative Controls, and `OPEN` Ledger, Section 6 & Table 18):** Every rejected hypothesis, negative control (including the Package 304 omitted $`b_3`$ sign-reversal control and Package 305 `CORRECTION.md` cylindrical Hessian fix), coordinate/limit caveat, and all `15` open dynamical problems across Packages 302–305 are recorded transparently with verified `packet_302..305/OPEN.md` archive paths inside `PAPER_LXXXI_PRIMARY_INPUTS.zip`.

---

<a id="p302"></a>
## 2. Bend-Collision Radiation, Dilation Obstruction, Supersymmetric Bessel Slope, and Finite Trains on Degree-One Threads (Package 302)

### Tier I — Exact Continuum Results

**Theorem 2.1 (Full-Sphere Bend-Collision Coupling, Free-Width Dilation Obstruction, and Long-Wave Radial Radiation Law at $`a = \alpha = 0`$):**
*Work in coordinates $`(t, x, y, s)`$ on the open transverse plane $`\mathbb{R}^2`$ along a straight longitudinal axis $`s`$ in unmodified $`\mathcal{L}_0 = 1 - \sqrt{D}`$ around the static degree-one holomorphic thread $`N_\lambda = (2\lambda x, -2\lambda y, r^2 - \lambda^2)/(r^2 + \lambda^2)`$ ($`\lambda > 0`$, $`r^2 = x^2 + y^2`$, $`d = 4\lambda^2/(r^2 + \lambda^2)^2`$, $`p = d/(1 + d)`$, $`F = d`$, $`\int F = 4\pi`$) with free width and no external sources or boundary walls. Represent transverse vectors in $`\mathbb{C}`$ with real inner product, introduce counterpropagating center displacements $`c = \varepsilon C`$, $`C = f(s - t) + g(s + t)`$ with traceless shear $`Z = \frac{1}{2}(C_s^2 - C_t^2) = 2 f' g'`$, and expand $`N = N_\lambda(Y + \varepsilon^2 u + \dots)`$ in moving coordinates $`Y = (x, y) - c`$ (where $`X_i u_i`$ spans the entire tangent plane at every finite $`Y`$, with normalized physical component $`w = \sqrt{d}\,u`$ and $`\partial_+ = \partial_x + i\partial_y`$). Then:*

1. *(Exact fourth-order action and $`m = -1`$ radial forcing.) Expanding the determinant action to order $`\varepsilon^4`$ (integrating by parts on the linear wave equation $`C_{tt} - C_{ss} = 0`$ and using $`p + d p = d`$) yields the fourth-order action coefficient*

```math
\mathcal{A}_4 = \frac{1}{2}\int \Bigl\{d\lvert Z\rvert^2 - p\lvert\partial_+ u + Z\rvert^2 + d\bigl(\lvert u_t\rvert^2 - \lvert u_s\rvert^2\bigr)\Bigr\}\,d^2Y\,ds\,dt,
```

   *(averaged over one longitudinal and temporal period in periodic settings, or evaluated against compactly supported variations locally). On angular harmonics $`u = u_m(r, t, s)e^{im\theta}`$, the full-sphere second-order equation decouples by $`m`$ into*

```math
d(\partial_t^2 - \partial_s^2)u_m + D_m^* p D_m u_m = \mathbf{1}_{m = -1} p'(r) Z, \qquad D_m = \partial_r - \frac{m}{r}, \qquad D_m^* = -\partial_r - \frac{m + 1}{r},
```

   *with formal adjoint in $`r\,dr`$. Projecting onto $`m = 0`$ constant translations rules out linear dispersion detuning ($`\Omega^2 - K^2 = O(\varepsilon^2)`$ on incoming waves), and the finite-energy homogeneous kernel of the operator consists exclusively of null center translations ($`m = 0`$) and constant static-family variations ($`m = 1`$, $`u \propto x + i y`$), neither of which enters the averaged fourth-order action or its dilation derivative. A single incoming wave ($`f \equiv 0`$ or $`g \equiv 0`$) satisfies $`Z \equiv 0`$ and remains an exact solution $`N_\lambda((x, y) - c)`$ with $`\Pi = N_t`$ and zero transverse forcing.*
2. *(Free-width dilation obstruction for same-handed circular bends.) Let $`f = A e^{i h k (s - t)}`$, $`g = B e^{i j k (s + t)}`$ ($`h, j = \pm 1`$, $`k > 0`$, $`A B \neq 0`$, handedness measured along increasing $`s`$). When $`h = j`$ (same handedness along $`s`$, opposite in $`t`$), $`Z = -2 k^2 A B e^{2 i h k s} = Z_0 e^{i K s}`$ is purely static with spacelike wavenumber $`\lvert K\rvert = 2 k`$ ($`\Omega^2 - K^2 = -4 k^2 < 0`$). Its unique finite-energy forced reorganization $`u = U(r)e^{i K s - i\theta}`$ minimizes $`\int [p\lvert D_{-1} U + Z_0\rvert^2 + K^2 d\lvert U\rvert^2]\,d^2x`$ and produces **no** second-order radiation. Nevertheless, testing free transverse dilation $`Y \mapsto Y/b`$ ($`\lambda \mapsto b\lambda`$, $`u(Y) \mapsto b u(Y/b)`$) around the moving center on any regular small periodic return branch (finite work per period, smooth expansion through order $`4`$ with uniform physical decay $`O(r^{-1})`$, transverse derivatives $`O(r^{-2})`$, axial/time derivatives $`O(r^{-1 - \delta})`$ for $`\delta > 0`$, preserved under $`r\partial_r`$) gives the strictly non-zero variation*

```math
\left.\frac{d\mathcal{A}_4}{d\log b}\right|_{b=1} = -\mathcal{D}_{\mathrm{dil}}, \qquad \mathcal{D}_{\mathrm{dil}} = \int_{\mathbb{R}^2}\Bigl[p^2\lvert D_{-1} U + Z_0\rvert^2 + K^2 d\lvert U\rvert^2\Bigr]\,d^2x \ge \frac{\pi\lambda^2\lvert Z_0\rvert^2}{9\bigl(\frac{1}{7} + \frac{\lambda^2}{10} + \frac{\lambda^4}{48} + \frac{8}{21 K^2}\bigr)} > 0,
```

   *(obtained by Cauchy–Schwarz against $`F_0 = (1 + r^2/\lambda^2)^{-4}`$), independent of relative phase and valid mode-by-mode for sums of spacelike harmonics $`K^2 - \Omega^2 > 0`$ (replacing $`K^2`$ by $`K^2 - \Omega^2`$, provided no other forced harmonics are present). Hence no regular small periodic return branch with finite non-zero limiting width exists for same-handed circular bends.*
3. *(Opposite-handed radial channel, long-wave radiation law, and isolated zeros.) When $`h = -j`$ (opposite handedness along $`s`$, same in $`t`$), $`Z = 2 k^2 A B e^{-2 i h k t}`$ opens the radial continuum at $`q = \sqrt{\Omega^2 - K^2} = 2 k > 0`$. In normalized variables $`w = \sqrt{d}\,u_{-1}`$, $`a_0 = 1/(1 + d)`$, the radial equation reads $`(\partial_t^2 - \partial_s^2 + H_{\mathrm{rad}}) w = S_{\mathrm{rad}} Z`$ with $`H_{\mathrm{rad}} = B^* a_0 B`$, $`B = \partial_r + 1/r + 2r/(r^2 + \lambda^2)`$, and $`S_{\mathrm{rad}} = p'/\sqrt{d} = -8\lambda r(r^2 + \lambda^2)^2/[(r^2 + \lambda^2)^2 + 4\lambda^2]^2`$. For every $`q > 0`$, $`H_{\mathrm{rad}}`$ has no $`L^2`$ eigenfunctions; letting $`\psi_q`$ be the real regular solution of $`H_{\mathrm{rad}}\psi_q = q^2\psi_q`$ with positive initial slope and asymptotic normalization $`\psi_q \sim \sqrt{2/(\pi q r)}\cos(q r - 7\pi/4 + \delta_q)`$, finite periodic energy without incoming flux requires $`Z_0 I(q) = 0`$ where $`I(q) = \int_0^\infty \psi_q(r) S_{\mathrm{rad}}(r) r\,dr`$, and the stationary outgoing power per unit length is*

```math
\mathcal{P}_4 = \pi^2\lvert\Omega\rvert\,\lvert Z_0 I(q)\rvert^2.
```

   *For every fixed $`0 < \lambda < \infty`$, scaling $`x = q r`$ against the zero-energy regular solution $`\Phi_0 = (\sqrt{d}/r)\int_0^r (\rho/p)\,d\rho \sim r^3/(12\lambda)`$ gives $`(\lambda q^3/4)\Phi_q(x/q) \to J_3(x)`$ and the exact long-wave asymptotics*

```math
I(q) = -8\lambda q\int_0^\infty J_3(x)\,x^{-2}\,dx + o(q) = -\lambda q + o(q) \quad (q \downarrow 0), \qquad \mathcal{P}_4 = 32\pi^2\lambda^2 k^7\lvert A B\rvert^2\bigl(1 + o(1)\bigr),
```

   *whose leading $`O(q)`$ contribution arises entirely from the far plane $`r = O(q^{-1})`$ (any fixed compact disk contributes only $`O(q^3)`$). Deforming the Volterra Jost integrals onto inclined rays $`R + e^{\pm i\beta}[0, \infty)`$ beyond all poles of the rational coefficients proves that $`I(q)`$ is real-analytic on $`q > 0`$, so its positive zeros are at most isolated for every fixed $`\lambda > 0`$.*

**Theorem 2.2 (Exact Resonance Node at $`q = \sqrt{2}`$, Supersymmetric Bessel Simple-Node Slope, Generic Cubic Leakage, Compact Collision Escape, and Long Finite-Train Limit):**
*Under the setting of Theorem 2.1:*

1. *(Exact $`q = \sqrt{2}`$ node and supersymmetric Bessel slope for every $`\lambda > 0`$.) At $`q = \sqrt{2}`$ ($`k = 1/\sqrt{2}`$), the localized profile $`U_* = 2r/(r^2 + \lambda^2)`$ satisfies $`D_{-1} U_* = d`$, $`p(1 + D_{-1} U_*) = d`$, and the exact operator identity $`S_{\mathrm{rad}} = (H_{\mathrm{rad}} - 2)(\sqrt{d}\,U_*)`$, giving $`I(\sqrt{2}) = 0`$ and exact dilation balance $`\int d^2 = \int 2 d U_*^2 = 16\pi/(3\lambda^2)`$ **for every $`\lambda > 0`$** (no second-order radiation and no second-order width selection for an infinite coherent train). Setting $`x = r/\lambda`$, $`R_0 = 1 + x^2`$, $`\beta = q\lambda`$, and $`h_{\mathrm{rad}} = r^{1 - n} p D_{-n} U = 2 n p(0) Y/R_0`$ ($`n \in \{1, 2\}`$, $`m = -n`$) converts the width $`\lambda`$ into the spectral parameter of the width-independent operator*

```math
\mathcal{H}_{n,q} Y = \beta^2 Y, \qquad \mathcal{H}_{n,q} = -\partial_x^2 - \frac{2n - 1}{x}\partial_x + \frac{4n}{R_0} - \frac{4q^2}{R_0^2}, \qquad Y(0) = 1,\ Y'(0) = 0,
```

```math
P_n(q, \lambda) = 2 n p(0)\lambda^2\langle Y, F_n\rangle, \qquad F_n = R_0^{-n}, \qquad \mathcal{H}_{n,q} F_n = 4\bigl[n(n + 1) - q^2\bigr] F_{n+2},
```

   *in measure $`x^{2n - 1} dx`$. At $`n = 1, q = \sqrt{2}`$ ($`\beta = \sqrt{2}\lambda`$), $`x^{1/2}\mathcal{H}_{1,\sqrt{2}} x^{-1/2} = A^* A`$ with $`A = \partial_x - 1/(2x) + 2x/R_0`$ reverses to the free Bessel operator $`A A^* = -\partial_x^2 + 3/(4x^2)`$, yielding the exact closed-form eigenfunction with unit asymptotic amplitude $`\mathscr{A} = 1`$ and the exact strictly positive derivative for **every** finite width:*

```math
Y(x) = J_0(\beta x) - \frac{2x}{\beta R_0} J_1(\beta x), \qquad \langle Y, F_3\rangle = \frac{1}{12}\beta^2 K_2(\beta) > 0, \qquad I'(\sqrt{2}) = \frac{8\lambda}{3} K_2(\sqrt{2}\lambda) > 0 \quad (\forall\,\lambda > 0).
```

   *Thus no tuning of the thread width $`\lambda`$ can raise the multiplicity of the resonance zero $`q = \sqrt{2}`$.*
2. *(Generic cubic $`m = -2`$ obstruction at the node.) In inverse colour coordinates $`X = y + \varepsilon C + \varepsilon^2 v + \varepsilon^3 b`$ ($`v = -u`$) on any compact set, the $`m = -2`$ cubic equation at $`k = 1/\sqrt{2}`$ ($`q_3^2 = 8 k^2 = 4`$) takes the form $`d(b_{tt} - b_{ss}) + \partial_+^* p(\partial_+ b - B_3) = 0`$ with $`B_3 = C_s v_s - C_t v_t = 2 k^2 C v`$ ($`C = e^{-ikt}(A_+ e^{iks} + A_- e^{-iks})`$, $`A_+ A_- \neq 0`$). Neither static kernel modes, nor free lightlike translations (angular index $`m = -1`$ after $`\partial_+^*`$), nor period detuning can cancel the $`m = -2`$ projection $`P_2(2, \lambda)`$. Because $`\mathcal{H}_{2,2} F_2 = 8 F_4 > 0`$ rules out negative spectrum and zero eigenvalues, completeness of the continuous spectrum and real-analyticity in $`\beta = 2\lambda > 0`$ prove $`P_2(2, \lambda) \neq 0`$ for every $`\lambda > 0`$ outside at most a discrete set, excluding regular periodic return through cubic order at all non-exceptional widths.*
3. *(Single compact bend collision and long finite-train limit.) Let $`f, g \in C_c^\infty(\mathbb{R}; \mathbb{C})`$ be any two non-zero smooth compactly supported incoming bends prepared with disjoint supports before collision on a straight thread of width $`\lambda > 0`$ (incoming excess work $`4\pi\varepsilon^2\int(\lvert f'\rvert^2 + \lvert g'\rvert^2)`$ and axial momentum $`4\pi\varepsilon^2\int(\lvert f'\rvert^2 - \lvert g'\rvert^2)`$, vanishing identically whenever $`\|f'\|_2 = \|g'\|_2`$). Because $`H_{\mathrm{rad}}`$ has purely absolutely continuous spectrum with spectral measure $`q\,dq`$ on $`(0, \infty)`$, the post-collision second-order continuum energy is strictly positive regardless of handedness:*

```math
\mathcal{W}_4 = \pi\int_{\mathbb{R}} ds\int_0^\infty \bigl(\lvert w_t\rvert^2 + \lvert w_s\rvert^2 + a_0\lvert B w\rvert^2\bigr)\,r\,dr = \frac{1}{2}\int_{uv < 0}\lvert u - v\rvert\,\bigl\lvert I\bigl(2\sqrt{-uv}\bigr)\bigr\rvert^2\,\lvert\widehat{f'}(u)\rvert^2\,\lvert\widehat{g'}(v)\rvert^2\,du\,dv > 0,
```

   *and escapes completely out of every fixed transverse tube $`r < A`$ and both outgoing lightlike strips into the open receding wedge $`\mathcal{O}_{\eta, t} = \{r > \eta t, \lvert s\rvert < (1 - \eta)t\}`$ in the sequential limit*

```math
\lim_{\eta \downarrow 0}\liminf_{t \to \infty}\lim_{\varepsilon \to 0}\varepsilon^{-4}\int_{\mathcal{O}_{\eta, t}} e_{\mathrm{ex}}(t)\,d^3x = \lim_{\eta \downarrow 0}\limsup_{t \to \infty}\lim_{\varepsilon \to 0}\varepsilon^{-4}\int_{\mathcal{O}_{\eta, t}} e_{\mathrm{ex}}(t)\,d^3x = \mathcal{W}_4 > 0.
```

   *(For two non-trivial non-compact rapidly decaying inputs, $`\mathcal{W}_4 = 0`$ if and only if both $`\widehat{f'}`$ and $`\widehat{g'}`$ are supported almost everywhere on the same half-line — equivalently, both vanish almost everywhere on $`(-\infty, 0)`$ or both vanish almost everywhere on $`(0, \infty)`$; no real linear polarization can close this channel.) Finally, for finite wave trains $`f_T(u) = a(u/T)e^{iku}`$, $`g_T(v) = b(v/T)e^{-ikv}`$ ($`a, b \in C_c^\infty`$ non-zero, $`k > 0`$), taking $`\varepsilon \to 0`$ first and then $`T \to \infty`$ yields $`\mathcal{W}_4(T)/T^2 \to k^5\lvert I(2k)\rvert^2\|\widehat{a}\|_2^2\|\widehat{b}\|_2^2`$ whenever $`I(2k) \neq 0`$, whereas at the exact node $`k = 1/\sqrt{2}`$ ($`I(\sqrt{2}) = 0`$),*

```math
\lim_{T \to \infty}\mathcal{W}_4(T) = k^5\bigl\lvert I'(2k)\bigr\rvert^2\iint (x - y)^2\lvert\widehat{a}(x)\rvert^2\lvert\widehat{b}(y)\rvert^2\,dx\,dy > 0 \quad (\forall\,\lambda > 0),
```

   *simplifying for equal real envelopes $`a = b`$ (zero axial momentum) to $`8\pi^2 k^5\lvert I'(2k)\rvert^2\|a\|_2^2\|a'\|_2^2 > 0`$; flipping the sign of the exponent in $`g_T`$ pushes the spectral peak into $`uv > 0`$, where $`\mathcal{W}_4(T) > 0`$ for every finite $`T`$ yet decays faster than every inverse power of $`T`$.*

### Tier II — Primary-JSON Verified Numerical Certificates (Tables 1–6)

*Table 1. Direct 4D-current verification of the $`m = -1`$ bend-collision source of Theorem 2.1(1) across amplitudes $`\varepsilon \in \{0.04, 0.02, 0.01\}`$ (`packet_302/raw/controls.json`, key `source`, `18` paired $`\pm\varepsilon`$ substitutions across same/opposite collisions and single-wave controls at $`(x, y) \in \{(0.3, 0.6), (-0.7, 0.4)\}`$). Collision errors refine quadratically ($`4\times`$ per halving) from $`\le 4.428 \times 10^{-5}`$ to $`\le 1.107 \times 10^{-5}`$ to $`\le 2.766 \times 10^{-6}`$, single-wave controls vanish within $`\le 9.251 \times 10^{-12}`$, even $`D`$ parity holds within $`\le 1.132 \times 10^{-15}`$, and sample $`\min D \ge 6.095`$ (`6.0954287`).*

| $`\varepsilon`$ | Max Collision Source Err. | Refinement Ratio | Max Single-Wave Residual |
|---|---|---|---|
| `0.04` | `4.4271549e-05` | `—` | `2.95554e-13` |
| `0.02` | `1.106402e-05` | `4.0014` | `4.15786e-13` |
| `0.01` | `2.7657677e-06` | `4.00034` | `9.25068e-12` |

*Table 2. Free-width dilation lower bound of Theorem 2.1(2) (at $`\lvert K\rvert = 2k = 1, \lvert Z_0\rvert = 1`$) and exact $`q = \sqrt{2}`$ resonance dilation balance $`\int d^2 = \int 2 d U_*^2 = 16\pi/(3\lambda^2)`$ and operator residual of Theorem 2.2(1) (`packet_302/raw/controls.json`, key `scale`, all `6` rows across $`\lambda \in \{0.5, 1, 2\}`$ and quadrature nodes $`n \in \{12, 24\}`$). Lower-bound errors satisfy $`\le 4.209 \times 10^{-16}`$, balance errors $`\le 1.045 \times 10^{-15}`$, and resonance operator residuals $`\le 4.175 \times 10^{-14}`$.*

| $`\lambda`$ | Nodes $`n`$ | Dilation Bound | Node Balance Left | Node Balance Right | Node Residual |
|---|---|---|---|---|---|
| `0.5` | `12` | `0.1586341053` | `67.02064328` | `67.02064328` | `1.42109e-14` |
| `0.5` | `24` | `0.1586341053` | `67.02064328` | `67.02064328` | `4.17444e-14` |
| `1` | `12` | `0.5414871918` | `16.75516082` | `16.75516082` | `8.88178e-16` |
| `1` | `24` | `0.5414871918` | `16.75516082` | `16.75516082` | `4.44089e-15` |
| `2` | `12` | `1.110664069` | `4.188790205` | `4.188790205` | `1.11022e-16` |
| `2` | `24` | `1.110664069` | `4.188790205` | `4.188790205` | `3.46945e-16` |

*Table 3. Long-wave radial overlap $`I(q)`$ at $`\lambda = 1`$ confirming Theorem 2.1(3)'s exact asymptotics $`-I(q)/(\lambda q) \to 1`$ as $`q \downarrow 0`$ (`packet_302/raw/controls.json`, key `radial`, first `8` rows paired across coarse and fine cutoffs $`R_0 = \max(24, 36/(q\lambda))`$ and $`2 R_0`$). Across all `20` radial ODE records in `controls.json`, independent pure-stdlib log-radius RK4 integration matches the stored moments within $`\le 1.441 \times 10^{-10}`$ and phase-space pairs within $`\le 2.185 \times 10^{-6}`$; conditional tail bounds do not include ODE integrator discretization error.*

| $`q`$ | $`I(q)`$ (Coarse) | $`I(q)`$ (Fine) | Tail Bound (Fine) | Ratio $`-I(q)/q`$ ($`\lambda = 1`$) |
|---|---|---|---|---|
| `0.04` | `-0.04002829989` | `-0.0400074301` | `1.64165e-05` | `1.000185752` |
| `0.08` | `-0.08005915575` | `-0.08001741604` | `3.2834e-05` | `1.000217701` |
| `0.16` | `-0.1601837505` | `-0.1601002467` | `6.56949e-05` | `1.000626542` |
| `0.6` | `-0.6343962274` | `-0.6340659715` | `0.000260188` | `1.056776619` |

*Table 4. Exact supersymmetric Bessel simple-node slope $`I'(\sqrt{2}) = \frac{8\lambda}{3} K_2(\sqrt{2}\lambda) > 0`$ of Theorem 2.2(1) across $`\lambda \in \{0.5, 1, 2\}`$ (`packet_302/raw/controls.json`, key `radial`, rows `8..13`). Independent 512-vs-1024 Simpson quadrature of the integral representation for $`K_2`$ agrees within $`\le 8.285 \times 10^{-15}`$, ODE moments match the exact integral within $`\le 4.112 \times 10^{-9}`$, and asymptotic unit-amplitude normalization $`\mathscr{A} = 1`$ holds within $`\le 3.518 \times 10^{-4}`$ (bounded by the analytical cutoff-tail ratio).*

| $`\lambda`$ | $`I'(\sqrt{2})`$ (Coarse) | $`I'(\sqrt{2})`$ (Fine) | Tail Bound (Fine) | Exact $`\frac{8\lambda}{3} K_2(\sqrt{2}\lambda)`$ |
|---|---|---|---|---|
| `0.5` | `4.777718507` | `4.775231275` | `0.00195981` | `4.774357104` |
| `1` | `1.823904496` | `1.822959366` | `0.000748619` | `1.822625958` |
| `2` | `0.4123952644` | `0.4123337359` | `4.76129e-05` | `0.41231276` |

*Table 5. Cubic $`m = -2`$ projection $`P_2(2, \lambda)`$ at the resonance $`q_3 = 2`$ of Theorem 2.2(2) across $`\lambda \in \{0.5, 1, 2\}`$ (`packet_302/raw/controls.json`, key `radial`, rows `14..19`). All three widths exhibit strictly positive $`P_2(2, \lambda)`$ resolved far beyond both the conditional tail bound and the coarse-to-fine spread, confirmed independently by pure-stdlib log-radius RK4 integration (last column).*

| $`\lambda`$ | $`P_2`$ (Coarse) | $`P_2`$ (Fine) | Tail Bound (Fine) | Independent RK4 $`P_2`$ |
|---|---|---|---|---|
| `0.5` | `0.3405932619` | `0.3405932622` | `1.19823e-10` | `0.3405932622` |
| `1` | `0.1735044379` | `0.1735044369` | `1.99967e-10` | `0.173504437` |
| `2` | `0.02840446114` | `0.02840446125` | `6.70628e-11` | `0.02840446119` |

*Table 6. Finite compact-pulse spectral density $`\lvert\widehat{Z}(\pm 0.6, 0) I(0.6)\rvert^2`$ ($`\lambda = 1, q = 0.6, K = 0`$, equal real $`C_c^\infty`$ bumps at carrier $`k = 1/\sqrt{2}`$, exact zero axial momentum $`P_s = 0`$) and separate long-train node limit $`\lim_{T \to \infty}\mathcal{W}_4(T)`$ of Theorem 2.2(3) (`packet_302/raw/controls.json`, key `pulse`, all `8` rows across $`n \in \{64, 128, 256, 512\}`$ and both handednesses). Across $`n \ge 256`$, zero axial momentum holds to exact `0`, input-work norm identity holds within $`\le 7.522 \times 10^{-17}`$, independent Simpson Fourier checks match $`\widehat{Z}`$ within $`\le 6.315 \times 10^{-10}`$, `256`-vs-`512` wave norms agree within $`\le 5.659 \times 10^{-11}`$, and long-train limits agree within $`\le 1.396 \times 10^{-10}`$.*

| Intervals $`n`$ | Handedness (along $`s`$) | Input Work $`/\varepsilon^2`$ | Density ($`\Omega = +0.6`$) | Density ($`\Omega = -0.6`$) | Long-Train Limit |
|---|---|---|---|---|---|
| `64` | `same` | `11.96426311` | `0.00010487528` | `0.00010487528` | `—` |
| `64` | `opposite` | `11.96426311` | `0.00012010624` | `9.1053743e-05` | `2.526948737` |
| `128` | `same` | `11.96644361` | `0.00010480332` | `0.00010480332` | `—` |
| `128` | `opposite` | `11.96644361` | `0.00012007495` | `9.1471656e-05` | `2.52748365` |
| `256` | `same` | `11.96645512` | `0.00010480235` | `0.00010480235` | `—` |
| `256` | `opposite` | `11.96645512` | `0.00012007599` | `9.1471524e-05` | `2.527486478` |
| `512` | `same` | `11.96645513` | `0.00010480235` | `0.00010480235` | `—` |
| `512` | `opposite` | `11.96645513` | `0.00012007599` | `9.1471516e-05` | `2.527486478` |

---

<a id="p303"></a>
## 3. Degree-Two Conformal Counterflow Obstruction, Step Conversion, Dual-Front Payment, and Cubic Leakage (Package 303)

### Tier I — Exact Continuum Results

**Theorem 3.1 (Degree-Two Rational Moduli, Exact Null Waves, and Nonlinear Conformal Counterflow Obstruction at $`a = \alpha = 0`$):**
*Work in coordinates $`(t, x, y, s)`$ ($`z = x + i y`$, $`u = s - t`$, $`v = s + t`$) on the open transverse plane in unmodified $`\mathcal{L}_0 = 1 - \sqrt{D}`$ with quiet north-pole exterior ($`W \to 0`$, $`N = (2\mathrm{Re}\,W, 2\mathrm{Im}\,W, 1 - \lvert W\rvert^2)/(1 + \lvert W\rvert^2)`$) and transverse degree $`n = 2`$ ($`\int F = 8\pi`$; no closed-3D Hopf invariant is assumed).*

1. *(Finite kinetic moduli, exact unidirectional null waves, and exhaustive zero-mode list.) Every holomorphic degree-two map with $`W(\infty) = 0`$ is rational without common factor:*

```math
W(z) = \frac{a_1 z + a_0}{z^2 + b_1 z + b_0}.
```

   *Any smooth variation of the tail residue $`a_1`$ has logarithmically divergent kinetic norm $`8\pi\lvert\delta a_1\rvert^2\log R`$ on the disk of radius $`R`$, so finite energy per slice freezes $`\partial_s a_1 = \partial_t a_1 = 0`$ globally, leaving three complex finite-energy null directions (overall translation $`C`$ with fixed norm $`8\pi\lvert\delta C\rvert^2`$, plus four real kinetically orthogonal internal moduli). Whenever $`W`$ depends smoothly only on $`u = s - t`$ (or only on $`v = s + t`$) with fixed $`a_1`$, $`A_{\mathrm{tan}} = (1 + d) I`$, $`L_{\mathrm{tan}} = I`$, and the map is an **exact solution** of $`\mathcal{L}_0`$ obeying*

```math
D = (1 + d)^2, \qquad \Pi = N_t, \qquad e = d + \lvert N_s\rvert^2, \qquad S_s = \pm\lvert N_s\rvert^2, \qquad T_{ss} = \lvert N_s\rvert^2 - d.
```

   *At $`a_1 = 0`$, the inverse coordinate $`P = 1/W = A_0(z - C)^2 + B_0`$ ($`A_0 \neq 0`$) is smooth across pole coalescence ($`B_0 = 0`$). On the symmetric double-pole support $`P_0 = z^2/\lambda^2`$ ($`\lambda > 0`$, $`h = 4/(1 + \lvert P_0\rvert^2)^2`$, $`d = h\lvert P_0'\rvert^2`$, $`\mu = h/(1 + d)`$), the closed non-negative static quadratic form $`\frac{1}{2}\int\mu\lvert 2\partial_{\bar{z}}\chi\rvert^2\,dx\,dy`$ has zero-mode kernel spanned **exhaustively** by the polynomials $`\{1, z, z^2\}`$ with exact orthogonal kinetic masses*

```math
M_0 = \pi^2\lambda^2, \qquad M_1 = 2\pi\lambda^4, \qquad M_2 = \pi^2\lambda^6,
```

   *(whereas $`z^3`$ diverges logarithmically).*
2. *(Exact nonlinear obstruction to simultaneous conformal counterflow.) Let $`N`$ be any smooth solution of $`\mathcal{L}_0`$ on an open domain $`U \subset \mathbb{R}^{1,1}`$ whose transverse slices remain holomorphic of degree two with finite energy per slice — with **no** restriction on amplitude, axis, or width. Writing $`h_W = 4/(1 + W\bar{W})^2`$, $`\Gamma_W = -2\bar{W}/(1 + W\bar{W})`$, $`T_{\mathrm{cx}} = W_a W^a = 4 W_u W_v`$, and $`b_{\mathrm{cx}} = 1 + h_W W_z\bar{W}_{\bar{z}} + \frac{1}{2} h_W W_a\bar{W}^a`$, the exact field equation takes the rationalized complex form*

```math
J^\mu = \frac{b_{\mathrm{cx}} W^\mu - \frac{1}{2} h_W T_{\mathrm{cx}}\bar{W}^\mu}{\sqrt{b_{\mathrm{cx}}^2 - \frac{1}{4} h_W^2 T_{\mathrm{cx}}\bar{T}_{\mathrm{cx}}}}, \qquad \partial_\mu J^\mu + \Gamma_W W_\mu J^\mu = 0.
```

   *Extending to independent complex variables $`(z, \zeta = \bar{z})`$ and expanding as $`\zeta \to \infty`$ at fixed generic $`z`$ forces $`W_{uv} \equiv 0`$ identically at $`O(1)`$; if $`a_1 \neq 0`$, order $`\zeta^{-1}`$ gives $`-2\bar{a}_1 T_{\mathrm{cx}} = 0`$. If $`a_1 = 0`$ ($`W = A/(z^2 + b_1 z + b_0)`$, $`\widetilde{W} = \bar{A}\zeta^{-2} + \bar{B}\zeta^{-3} + O(\zeta^{-4})`$), orders $`\zeta^{-2}`$ and $`\zeta^{-3}`$ yield the exact pair*

```math
\bar{A} T_{\mathrm{cx}} + (\partial_a T_{\mathrm{cx}})\partial^a\bar{A} = 0, \qquad \bar{B} T_{\mathrm{cx}} + (\partial_a T_{\mathrm{cx}})\partial^a\bar{B} - 4\bar{A}\,\partial_z T_{\mathrm{cx}} = 0,
```

   *which produces an algebraic pole-order contradiction on any open rectangle where both $`W_u \not\equiv 0`$ and $`W_v \not\equiv 0`$ (separately for distinct moving poles, a moving double pole, and stationary poles). Consequently, at every $`(s, t) \in U`$ either $`W_u \equiv 0`$ or $`W_v \equiv 0`$, and globally on all of $`\mathbb{R}^{1,1}`$ or a periodic cylinder only a single unidirectional null wave or static rest survives; any genuine counterflow collision must leave transverse conformality.*

**Theorem 3.2 (Branch-Point Forcing, Universal $`q^2 = 2`$ Node, Step-Induced Mode Conversion, Mandatory Dual-Front Payment, and Cubic Splitting Leakage):**
*Around the symmetric double-pole support $`P_0 = z^2/\lambda^2`$ ($`\lambda > 0`$), consider small counterpropagating polynomial waves $`P = P_0 + \varepsilon[f(u, z) + g(v, z)] + \varepsilon^2\eta + \dots`$ with $`\deg_z f, \deg_z g \le 2`$ and bilinear shear polynomial $`Z = f_u g_v = \sum_{j=0}^4 Z_j z^j`$ (requiring no holomorphicity of $`\eta`$). Then:*

1. *(Regular branch-point forcing, universal $`q^2 = 2`$ node, continuum masses, and step conversion.) The second-order full-sphere equation in kinetic weight $`h`$ reads*

```math
\mathcal{H} = -4 h^{-1}\partial_z(\mu\partial_{\bar{z}}), \qquad (\partial_t^2 - \partial_s^2 + \mathcal{H})\eta = 2(2 - \mathcal{H})(\Gamma Z),
```

   *with coefficients smooth across the branch point $`z = 0`$. Every channel $`j = 0, \dots, 4`$ shares the **universal** factor $`2 - q^2`$ on the radial continuum ($`q^2 = \Omega^2 - K^2 > 0`$), so at $`q^2 = 2`$ the localized response $`\eta_* = -2\Gamma Z`$ cancels all second-order outgoing tails simultaneously. Letting $`\mathcal{P}`$ denote $`h`$-orthogonal projection onto $`\{1, z, z^2\}`$, $`V_j = \Gamma z^j`$ ($`m = j - 2`$) satisfies*

```math
\mathcal{P}(\Gamma z^j) = -\frac{\lambda^2(j - 1)}{2} z^{j - 2} \quad (j \in \{2, 3, 4\}), \qquad \mathcal{P}(\Gamma z^j) = 0 \quad (j \in \{0, 1\}), \qquad \nu_j\bigl((0, \infty)\bigr) = \|V_j\|^2 - \|\mathcal{P} V_j\|^2 > 0 \quad (\forall\,j = 0, \dots, 4),
```

   *where $`\nu_j`$ is the purely absolutely continuous positive-spectrum measure of $`\sqrt{\mathcal{H}}`$ on $`V_j`$ (real-analytic in $`q > 0`$ up to non-degenerate normalization, with at most isolated zeros). For vanishing past inputs, $`\mathcal{P}\eta = -\mathcal{P}(\Gamma f g)`$, which for two pure translations $`f = -2 c_1 z/\lambda^2, g = -2 c_2 z/\lambda^2`$ merely completes the coordinate square $`2 c_1 c_2/\lambda^2`$ and vanishes identically in moving center coordinates; by contrast, when a compact scale/phase wave $`f = a(u) z^2`$ crosses a smooth splitting step $`g = b(v)`$ ($`0 \to b_+ \neq 0`$, finite work over the background), projecting onto the shifted post-step zero-mode basis $`P_{\mathrm{ref}} = z^2/\lambda^2 + \varepsilon b_+ + \varepsilon a(u) z^2`$ yields a reproducible outgoing splitting wave traveling with the right-moving packet:*

```math
\delta B_0 = \varepsilon^2\frac{\lambda^2}{2} b_+ a(s - t) + o(\varepsilon^2).
```

2. *(Mandatory dual-front radiation payment for arbitrary compact mixtures.) Let $`f(u, z), g(v, z)`$ be any two non-zero smooth compactly supported polynomial wave inputs of degree $`\le 2`$ (arbitrary mixtures of translation, scale/phase, and splitting, arbitrary relative phases, including equal-work zero-axial-momentum pairs). Because polynomials form an integral domain and Fourier transforms of compact inputs are analytic, at least one $`\widehat{Z}_j`$ is non-zero on a set of positive measure, forcing **both** directional continuum budgets to be strictly positive:*

```math
\mathcal{W}_\pm = \frac{1}{2\pi}\sum_{j=0}^4\int_{\mathbb{R}} dK\int_{q > 0}(2 - q^2)^2\,d\nu_j(q)\sum_{\delta = \pm 1}\frac{1 \pm \delta K/\omega}{2}\bigl\lvert\widehat{Z}_j(\delta\omega, K)\bigr\rvert^2 > 0 \qquad \bigl(\omega = \sqrt{K^2 + q^2}\bigr).
```

   *Using the two conserved non-negative directional counters $`\mathcal{B}_\pm(\Omega) = \frac{1}{2}\int_\Omega (e - F \pm S_s)\,d^3x`$ on comoving right/left strips $`\Omega_{R,L}(t)`$ enclosing the outgoing supports and their complement $`\Omega_0(t)`$, the cross-counter vanishes to quadratic order on each exact single wave ($`\mathcal{B}_- = 0`$ on $`f`$, $`\mathcal{B}_+ = 0`$ on $`g`$), forcing **both** fronts to pay their exact directional shares in the sequential limit:*

```math
\lim_{t \to \infty}\lim_{\varepsilon \to 0}\varepsilon^{-4}\mathcal{B}_\pm\bigl(\Omega_0(t)\bigr) = \mathcal{W}_\pm, \qquad \lim_{t \to \infty}\lim_{\varepsilon \to 0}\frac{\mathcal{E}_{R,L}^{\mathrm{in}}(\varepsilon) - \mathcal{E}\bigl(\Omega_{R,L}(t)\bigr)}{\varepsilon^4} = \mathcal{W}_{+,-} > 0,
```

   *(right front pays $`\mathcal{W}_+`$, left front pays $`\mathcal{W}_-`$, even when one input is purely internal and the other is a pure translation).*
3. *(Generic cubic $`m = -4`$ splitting obstruction at the $`q^2 = 2`$ node.) For periodic inputs $`f = F(z)e^{ipu}`$, $`g = G(z)e^{-ibv}`$ ($`p, b > 0`$, $`p b = 1/2`$, commensurable, $`\deg F, \deg G \le 2`$) with $`F(0)G(0) \neq 0`$, the non-conjugate cubic source at frequency labels $`(2p, -b)`$ and $`(p, -2b)`$ ($`q_3^2 = 8 p b = 4`$) equals $`-\Gamma^2(f^2 g + f g^2)`$. Its $`m = -4`$ component carries non-zero factors $`F(0)^2 G(0)`$ and $`F(0)G(0)^2`$ and cannot be touched by any free second-order zero-mode addition (all of which produce angular indices $`m \ge -2`$ under the bilinear source) or by period detuning. Scaling $`x = r/\lambda`$, $`R_0 = 1 + x^4`$, $`\beta = 2\lambda`$, and $`J = r^{-3}\mu D_{-4} U = 32 Y/R_0`$ reduces the $`m = -4`$ radial projection to the width-independent strictly positive operator*

```math
\mathcal{K} Y = \beta^2 Y, \qquad \mathcal{K} = -\partial_x^2 - \frac{7}{x}\partial_x + \frac{40 x^2}{R_0} - \frac{64 x^2}{R_0^2}, \qquad Y(0) = 1,\ Y'(0) = 0, \qquad P_4 = 256\lambda^4\int_0^\infty x^7 Y R_0^{-4}\,dx,
```

   *where $`V = R_0^{-5/2} > 0`$ obeys $`\mathcal{K} V = 76 x^2 R_0^{-9/2} > 0`$ (ruling out negative spectrum and zero eigenvalues). Completeness and inclined-ray real-analyticity in $`\beta > 0`$ prove $`P_4(\lambda) \neq 0`$ for every $`\lambda > 0`$ outside at most a discrete set, excluding regular cubic return for non-zero splitting inputs at all non-exceptional widths.*

### Tier II — Primary-JSON Verified Numerical Certificates (Tables 7–10)

*Table 7. Degree-two Gram-matrix masses $`(M_0, M_1, M_2)`$ of Theorem 3.1(1), logarithmic decade norm increment of $`z^3`$ (between $`100\lambda`$ and $`1000\lambda`$), and step-conversion coefficient $`\lambda^2/2`$ of Theorem 3.2(1) (`packet_303/raw/controls.json`, key `gram`, all `6` rows across $`\lambda \in \{0.5, 1, 2\}`$ and Gauss-Legendre orders $`n \in \{32, 64\}`$). Transverse degree matches `2` within $`\le 1.481 \times 10^{-15}`$, Gram matrix within $`\le 3.528 \times 10^{-14}`$, $`z^3`$ tail increment within $`\le 2.456 \times 10^{-16}`$, translation square-completion within $`\le 1.481 \times 10^{-15}`$, and step coefficient within $`\le 1.111 \times 10^{-15}`$.*

| $`\lambda`$ | Nodes $`n`$ | Degree | $`M_0`$ | $`M_1`$ | $`M_2`$ | $`z^3`$ Decade Growth | Step Coeff. $`\lambda^2/2`$ |
|---|---|---|---|---|---|---|---|
| `0.5` | `32` | `2` | `2.4674011` | `0.3926990817` | `0.1542125688` | `0.2260557624` | `0.125` |
| `0.5` | `64` | `2` | `2.4674011` | `0.3926990817` | `0.1542125688` | `0.2260557624` | `0.125` |
| `1` | `32` | `2` | `9.869604401` | `6.283185307` | `9.869604401` | `57.87027517` | `0.5` |
| `1` | `64` | `2` | `9.869604401` | `6.283185307` | `9.869604401` | `57.87027517` | `0.5` |
| `2` | `32` | `2` | `39.4784176` | `100.5309649` | `631.6546817` | `14814.79044` | `2` |
| `2` | `64` | `2` | `39.4784176` | `100.5309649` | `631.6546817` | `14814.79044` | `2` |

*Table 8. Post-projection continuum spectral masses $`\nu_j((0, \infty)) = \|\Gamma z^j\|^2 - \|\mathcal{P}(\Gamma z^j)\|^2 > 0`$ across all five channels $`j = 0, \dots, 4`$ of Theorem 3.2(1) (`packet_303/raw/controls.json`, key `gram`, all `6` rows). All norms, zero-mode projections, and continuum remainders match exact Gamma-function formulas within $`\le 2.332 \times 10^{-15}`$, $`\le 1.330 \times 10^{-15}`$, and $`\le 2.519 \times 10^{-15}`$, respectively (spectral masses represent available continuum weight, not directly radiated energy).*

| $`\lambda`$ | Nodes $`n`$ | $`j = 0`$ | $`j = 1`$ | $`j = 2`$ | $`j = 3`$ | $`j = 4`$ |
|---|---|---|---|---|---|---|
| `0.5` | `32` | `1.23370055` | `0.2617993878` | `0.03855314219` | `0.008181230869` | `0.002409571387` |
| `0.5` | `64` | `1.23370055` | `0.2617993878` | `0.03855314219` | `0.008181230869` | `0.002409571387` |
| `1` | `32` | `4.934802201` | `4.188790205` | `2.4674011` | `2.094395102` | `2.4674011` |
| `1` | `64` | `4.934802201` | `4.188790205` | `2.4674011` | `2.094395102` | `2.4674011` |
| `2` | `32` | `19.7392088` | `67.02064328` | `157.9136704` | `536.1651462` | `2526.618727` |
| `2` | `64` | `19.7392088` | `67.02064328` | `157.9136704` | `536.1651462` | `2526.618727` |

*Table 9. Direct 4D-current divergence verification of Theorem 3.2(1,3) across phase-grid resolutions $`n_\theta \in \{12, 24\}`$ and amplitudes $`\varepsilon \in \{0.04, 0.02, 0.01\}`$ (`packet_303/raw/controls.json`, key `metric`, summarizing all `108` complex-step current evaluations across `6` polynomial pairs and `3` points including the branch point $`z = 0`$). All three error columns refine quadratically ($`4\times`$ per halving of $`\varepsilon`$) to $`\le 7.238 \times 10^{-5}`$ (second-order forcing), $`\le 8.319 \times 10^{-4}`$ (second-harmonic cancellation by $`\eta_* = -2\Gamma Z`$), and $`\le 4.453 \times 10^{-4}`$ (cubic source $`-\Gamma^2(f^2 g + f g^2)`$), with $`\pm\varepsilon`$ parity within $`\le 5.878 \times 10^{-16}`$, single-wave control residual $`\le 2.590 \times 10^{-15}`$, and sample $`\min D \ge 0.9911`$ (`0.9911222909`).*

| Phase Nodes $`n_\theta`$ | $`\varepsilon`$ | 2nd-Order Source Err. | Node Cancellation Res. | 3rd-Order Source Err. |
|---|---|---|---|---|
| `12` | `0.04` | `0.0011585269` | `0.013328878` | `0.0071269779` |
| `12` | `0.02` | `0.00028952677` | `0.0033284803` | `0.001781182` |
| `12` | `0.01` | `7.2375084e-05` | `0.00083188696` | `0.00044526053` |
| `24` | `0.04` | `0.0011585269` | `0.013328878` | `0.0071269779` |
| `24` | `0.02` | `0.00028952677` | `0.0033284803` | `0.001781182` |
| `24` | `0.01` | `7.2375084e-05` | `0.00083188696` | `0.00044526046` |

*Table 10. Regular radial projections for the open second-order splitting channel ($`m = -2, q = 1, \lambda = 1`$) and the third-order $`m = -4`$ splitting obstruction $`P_4`$ of Theorem 3.2(3) ($`\lambda \in \{0.5, 1, 2\}`$) across cutoffs $`R \in \{32, 64\}`$ (`packet_303/raw/controls.json`, key `radial`, all `8` rows; second-order and third-order rows use distinct normalizations). Independent pure-stdlib log-radius RK4 integration matches stored phase-space pairs within $`\le 7.939 \times 10^{-6}`$ and moments within $`\le 3.358 \times 10^{-7}`$.*

| Order | $`\lambda`$ | Cutoff $`R`$ | Primary Projection | Conditional Tail Bound | Independent RK4 |
|---|---|---|---|---|---|
| `2` | `1` | `32` | `-20.39748424` | `0.0258238` | `-20.3974771` |
| `2` | `1` | `64` | `-20.39752296` | `0.000277922` | `-20.39751578` |
| `3` | `0.5` | `32` | `0.6047425833` | `1.75813e-11` | `0.6047425831` |
| `3` | `0.5` | `64` | `0.6047425833` | `1.04399e-15` | `0.6047425831` |
| `3` | `1` | `32` | `7.500292764` | `1.95802e-13` | `7.500292761` |
| `3` | `1` | `64` | `7.500292764` | `2.79806e-17` | `7.500292761` |
| `3` | `2` | `32` | `47.22406754` | `8.02839e-16` | `47.22406745` |
| `3` | `2` | `64` | `47.22406754` | `1.78415e-19` | `47.22406745` |

---

<a id="p304"></a>
## 4. Infinite Spectral Sign-Change Width-Node Hierarchy, Simultaneous Cubic Return, and Fourth-Order Obstructions (Package 304)

### Tier I — Exact Continuum Results

**Theorem 4.1 (Unbounded Sign-Change Sequence of Cubic-Zero Widths and Exact Third-Order Return Equivalence):**
*Work in the degree-two symmetric double-pole setting of Section 3 ($`P_0 = z^2/\lambda^2`$, $`R_0 = 1 + x^4`$, $`x = r/\lambda`$, $`\beta = 2\lambda`$, $`f_* = R_0^{-4}`$) with the strictly positive self-adjoint radial operator $`\mathcal{K} = -\partial_x^2 - \frac{7}{x}\partial_x + \frac{40 x^2}{R_0} - \frac{64 x^2}{R_0^2}`$ in $`L^2((0, \infty), x^7 dx)`$ and spectral transform $`A(\beta) = \int_0^\infty x^7 Y_\beta(x) f_*(x)\,dx`$ ($`\mathcal{K} Y_\beta = \beta^2 Y_\beta`$, $`Y_\beta(0) = 1`$, $`Y'_\beta(0) = 0`$, $`P_4 = 256\lambda^4 A(2\lambda)`$). Then:*

1. *(Exact moment sum rules and infinite sign-change sequence.) Because $`\mathcal{K}`$ maps analytic series in $`x^4`$ into $`x^2`$ times analytic series in $`x^4`$ and vice versa (its radial Laplacian annihilates constants while its potential satisfies $`\mathcal{K} 1 = 40 x^2/R_0 - 64 x^2/R_0^2 = O(x^2)`$, with $`(\mathcal{K} 1)(1) = 4`$), $`f_* = R_0^{-4}`$ belongs to $`\bigcap_{k \ge 1}\mathrm{Dom}(\mathcal{K}^k)`$ and satisfies the exact origin vanishing cascade*

```math
f_*(0) = 1, \qquad \bigl(\mathcal{K}^{2j + 1} f_*\bigr)(0) = 0 \quad (\forall\,j \ge 0),
```

   *(with $`\mathcal{K} f_* = 136 x^2 + O(x^6)`$, $`(\mathcal{K}^2 f_*)(0) = -2176`$). By double integration of $`(x^7 Y'_\beta)' = x^7(V_{\mathcal{K}} - \beta^2) Y_\beta`$, $`Y_\beta \ge 1/2`$ on $`x < c/L, 0 \le \beta \le L`$ for universal $`c > 0`$, forcing polynomial spectral-measure growth $`\rho([0, L]) = O(L^8)`$ ($`d\rho`$ normalized for $`Y_\beta(0) = 1`$). Uniform pointwise control of $`Y_\beta`$ on compact $`x`$-intervals together with $`f_* \in \bigcap_k\mathrm{Dom}(\mathcal{K}^k)`$ yields $`\int_0^\infty (1 + \beta)^M\lvert A(\beta)\rvert\,d\rho(\beta) < \infty`$ for every $`M > 0`$, justifying pointwise spectral inversion at $`x = 0`$ and producing the exact sum rules*

```math
\int_0^\infty A(\beta)\,d\rho(\beta) = 1, \qquad \int_0^\infty \beta^{4j + 2} A(\beta)\,d\rho(\beta) = 0 \quad (j = 0, 1, 2, \dots).
```

   *If $`A(\beta)`$ kept one weak sign for all $`\beta > B`$, real-analyticity and $`\int A\,d\rho = 1`$ would locate a subinterval $`[C, D] \subset (B, \infty)`$ of positive $`\lvert A\rvert d\rho`$-mass, whose contribution $`\gtrsim C^{4j+2}`$ would overwhelm $`B^{4j+2}\int_0^B\lvert A\rvert d\rho`$ as $`j \to \infty`$. Consequently $`A(\beta)`$ **changes sign at arbitrarily large $`\beta > 0`$**; the exceptional cubic-zero set $`\{\lambda > 0 : A(2\lambda) = 0\}`$ is infinite and unbounded (yet locally discrete on $`(0, \infty)`$), and no positive tail or finite width-grid exclusion exists.*
2. *(Exact third-order simultaneous return equivalence including all conjugate harmonics.) Consider regular formal periodic expansions $`P = P_0 + \varepsilon\chi + \varepsilon^2\eta + \varepsilon^3\omega + \dots`$ with $`\chi = f + g`$, $`f = F(z)e^{ipu}`$, $`g = G(z)e^{-ibv}`$, $`p, b > 0`$, $`p b = 1/2`$ (commensurable), $`\deg F, \deg G \le 2`$, $`F(0)G(0) \neq 0`$, smooth at the origin, finite work per coefficient on the open plane, and no incoming waves. Expanding the full determinant equation $`P_{z\bar{z}} + P_{uv} + \Gamma_t B_{\mathrm{cx}} - \partial_z(h_t B_{\mathrm{cx}} Q_{\bar{z}}) - \partial_{\bar{z}}(h_t B_{\mathrm{cx}} Q_z) - \partial_u(h_t B_{\mathrm{cx}} Q_v) - \partial_v(h_t B_{\mathrm{cx}} Q_u) = O(\varepsilon^4)`$ ($`Q = \bar{P}`$, $`B_{\mathrm{cx}} = (P_z P_{\bar{z}} + P_u P_v)/(1 + \frac{1}{2} h_t\,\partial P \cdot \partial Q)`$) around $`\eta = -2\Gamma Z`$ ($`Z = fg/2`$) retains **all** conjugate contributions and produces the exact cubic problem*

```math
(\mathcal{H} - 4\partial_u\partial_v)\omega = -\Gamma^2(f^2 g + f g^2) + \mathcal{H}(h\bar{\chi} Z).
```

   *The conjugate lightlike term lies identically in the image of $`\mathcal{H}`$ with explicit finite-energy preimage $`h\bar{\chi} Z`$ — introducing zero secular growth, zero frequency drift, zero projection onto zero modes, and no additional spacelike modes. Hence at any width $`\lambda > 0`$, existence of at least one regular formal return composition of $`(N, \Pi)`$ through cubic order with $`F(0)G(0) \neq 0`$ holds **if and only if***

```math
A(2\lambda) = 0.
```

   *(Necessity follows from Theorem 3.2(3) for arbitrary polynomial admixtures; sufficiency is achieved for arbitrary non-zero constants $`F, G`$ with no free second-order kernel additions by $`\omega = h\bar{\chi} Z + e^{-4i\theta} b_3(x)(f^2 g + f g^2)`$, where the unique decaying solution of $`(\mathcal{H}_{-4} - 4)b_3 = -4 x^4/R_0^2`$ obeys $`b_3 = O(x^4)`$ at $`0`$ and $`O(r^{-3})`$ at $`\infty`$ whenever $`A(2\lambda) = 0`$, preserving $`D > 0`$ everywhere for sufficiently small $`\varepsilon`$. Formal cubic compatibility does not by itself imply series convergence or an exact periodic orbit.)*

**Theorem 4.2 (Fourth-Order Angular-Weight Protection and Two Necessary Obstruction Projections at Cubic-Zero Widths):**
*At any cubic-zero width $`A(2\lambda) = 0`$ of Theorem 4.1(2) for constant non-zero $`F, G`$ (and, as a necessary condition, for arbitrary polynomial admixtures with $`F(0)G(0) \neq 0`$):*

1. *(Angular-weight protection and exact $`Q = Q_0`$ flux reduction.) Under the background symmetry $`P(z) \mapsto e^{-2i\delta} P(e^{i\delta} z)`$, an angular mode $`m`$ of $`P`$ carries weight $`m - 2`$ (and conjugate modes carry opposite weights). At fourth order, weight $`-8`$ ($`m = -6`$) on the three frequency labels $`(3p, -b), (2p, -2b), (p, -3b)`$ ($`q^2 = 6, 8, 6`$) is produced exclusively by four un-conjugated first-order constants and cannot be altered by free homogeneous second/third-order zero modes (weights in $`[-2, 2]`$), static tail-residue shifts ($`z^3`$), or period detuning. Setting $`Q = Q_0`$ (exact in this weight sector), $`\Phi = P - P_0`$, and $`w = \Phi/(1 - \Gamma\Phi/2)`$ transforms the full determinant equation identically into*

```math
h w_{uv} + \partial_z A_* = 0, \qquad A_* = \frac{h\bigl[w_{\bar{z}} + h Q_0'(w^2/4 - w_u w_v)\bigr]}{1 + d + h Q_0'(w_z + \Gamma P_0' w)}.
```

   *Expanding $`w_1 = f + g`$, $`w_2 = \Gamma(f^2 + g^2)/2`$, $`w_3 = \Gamma^2(f^3 + g^3)/4 + (e^{-4i\theta} b_3 - \Gamma^2/4)(f^2 g + f g^2)`$ yields the two fourth-order radial sources ($`\gamma = -2 x^2/R_0`$, $`d = 16 x^2/(\lambda^2 R_0^2)`$, $`D_4^+ = \partial_x + 4/x`$)*

```math
s_{31} = -\frac{1}{2} x h\gamma^2 - \frac{d\gamma}{2(1 + d)} D_4^+ b_3 \quad (q^2 = 6), \qquad s_{22} = -2 x h\left(b_3 + \frac{\gamma^2}{8}\right) - \frac{d\gamma}{1 + d} D_4^+ b_3 \quad (q^2 = 8),
```

   *(with $`s_{13} = s_{31}`$), and two independent necessary vanishing conditions for fourth-order regular return:*

```math
T_q = \int_0^\infty x\mu(D_6^+ U_q) s\,dx = 48\int_0^\infty x^6 J_q s\,dx = 0 \qquad (q^2 \in \{6, 8\}),
```

   *where $`J_q = x^{-5}\mu D_6^+ U_q / 48`$ ($`J_q(0) = 1`$) solves $`J_q'' + (11/x - h'/h) J_q' + q^2\lambda^2(1 + d) J_q = 0`$.*
2. *(Verified obstruction at the first four bracketed cubic-zero widths.) Across all four bracketed sign changes of $`A(\beta)`$ in $`\beta \in [1, 24]`$ ($`\lambda \in \{4.51467, 6.98414, 9.32004, 11.61020\}`$, Tables 11–13), both $`T_6`$ and $`T_8`$ are strictly non-zero and resolved far beyond $`10\times`$ combined cutoff-refinement and independent RK4 sensitivity (excluding fourth-order regular return at all four widths; global exclusion across the infinite sequence of cubic nodes remains open, `O304-1`).*

### Tier II — Primary-JSON Verified Numerical Certificates (Tables 11–14)

*Table 11. Sign-change verification of $`A(\beta)`$ at cutoff $`X = 24`$ across the `10` control and bracket endpoints $`\beta \in \{1, 4, 9, 10, 13, 14, 18, 19, 23, 24\}`$ (`packet_304/raw/controls.json`, key `radial`, level $`1`$), bracketing four consecutive sign reversals on $`(9, 10)`$, $`(13, 14)`$, $`(18, 19)`$, and $`(23, 24)`$. Every sign is resolved by well over $`10\times`$ the combined discrepancy (independent RK4 difference plus $`X \in \{12, 24, 48\}`$ differences and all three tail bounds), with global $`\lvert A\rvert`$ discrepancy $`\le 1.998 \times 10^{-9}`$ and $`Y`$ pair agreement $`\le 7.255 \times 10^{-9}`$.*

| $`\beta`$ | $`A(\beta)`$ ($`X = 24`$) | Independent RK4 $`A(\beta)`$ | Combined Margin |
|---|---|---|---|
| `1` | `0.03779641145` | `0.0377964112` | `3.11561e-05` |
| `4` | `0.01152931336` | `0.01152931336` | `2.91152e-13` |
| `9` | `3.051615503e-06` | `3.051615476e-06` | `3.18786e-14` |
| `10` | `-4.125681061e-05` | `-4.125681059e-05` | `2.21548e-14` |
| `13` | `-3.739035091e-06` | `-3.739035064e-06` | `2.92981e-14` |
| `14` | `5.933612723e-08` | `5.933614394e-08` | `1.76326e-14` |
| `18` | `5.270647977e-08` | `5.270647985e-08` | `9.4727e-16` |
| `19` | `-1.411062505e-08` | `-1.411062513e-08` | `6.14628e-16` |
| `23` | `-4.269738727e-10` | `-4.269738153e-10` | `1.75619e-16` |
| `24` | `6.834197269e-10` | `6.834197701e-10` | `1.38519e-16` |

*Table 12. Simultaneous fourth-order $`m = -6`$ projections $`(T_6, T_8)`$ of Theorem 4.2 at the four sampled cubic-zero widths ($`X = 48`$, `packet_304/raw/controls.json`, key `radial`, level $`2`$). Sensitivity margins $`\Delta_6, \Delta_8`$ combine the $`X = 24 \to 48`$ shift with both independent RK4 differences ($`\lvert T_q\rvert > 10\Delta_q`$ in all eight entries). Extra $`4\times`$ step-refined RK4 at the first node (`X = 48`) confirms $`\lvert A\rvert \le 1.069 \times 10^{-16}`$, endpoint norm $`\le 1.529 \times 10^{-7}`$, agreement with primary $`(\mathrm{coeff}, T_6, T_8)`$ within $`\le 3.428 \times 10^{-13}`$, and endpoint-residual sensitivity shifts $`\le 1.814 \times 10^{-14}`$ ($`T_6`$) and $`\le 3.680 \times 10^{-15}`$ ($`T_8`$) at homogeneous-pair norm `11329.36`.*

| $`\lambda = \beta/2`$ | $`\beta`$ | $`T_6`$ ($`q^2 = 6`$) | $`T_8`$ ($`q^2 = 8`$) | Margin $`\Delta_6`$ | Margin $`\Delta_8`$ |
|---|---|---|---|---|---|
| `4.514665076` | `9.029330152` | `0.0008447590198` | `-0.001485717218` | `5.51394e-12` | `1.30388e-11` |
| `6.984136776` | `13.96827355` | `-1.01017431e-05` | `-9.661856071e-07` | `2.41026e-13` | `5.63812e-13` |
| `9.32004398` | `18.64008796` | `1.409264982e-07` | `1.288270949e-08` | `4.51155e-14` | `1.10048e-14` |
| `11.61019608` | `23.22039216` | `-1.522540631e-09` | `1.656453109e-11` | `2.22798e-15` | `1.06406e-15` |

*Table 13. Cutoff-refinement progression ($`X \in \{12, 24, 48\}`$) and no-backreaction negative control ($`b_3 \equiv 0`$) across all four sampled cubic-zero widths (`packet_304/raw/controls.json`, key `radial`, all `12` root rows). Across all roots, inter-level root drift satisfies $`\le 1.979 \times 10^{-9}`$, $`Y`$ agreement $`\le 7.303 \times 10^{-13}`$, 14-component wave agreement $`\le 8.020 \times 10^{-10}`$, fit agreement $`\le 2.744 \times 10^{-10}`$, and $`X = 24 \to 48`$ refinement $`\le 1.095 \times 10^{-7}`$. Deliberately dropping $`b_3`$ reverses the signs of both $`T_6`$ and $`T_8`$ at the first node (`+0.0008448 -> -0.002496`, `-0.001486 -> +0.0004468`).*

| $`X`$ | $`\beta`$ | RK4 $`A`$ | Reg. Coeff. | Edge Norm | RK4 Edge | $`T_6`$ | $`T_8`$ | $`T_6`$ (no $`b_3`$) | $`T_8`$ (no $`b_3`$) |
|---|---|---|---|---|---|---|---|---|---|
| `12` | `9.029330152` | `-5.51196e-15` | `6.266314109` | `2.30329e-05` | `2.30337e-05` | `0.0008447584` | `-0.0014857171` | `-0.0024961589` | `0.00044677218` |
| `12` | `13.96827355` | `1.67131e-15` | `-1.938376401` | `2.1929e-05` | `2.19272e-05` | `-1.0101713e-05` | `-9.6618599e-07` | `-8.8549781e-06` | `-1.4187245e-06` |
| `12` | `18.64008795` | `5.63428e-16` | `1.746739554` | `3.28319e-05` | `3.28312e-05` | `1.4092822e-07` | `1.2882919e-08` | `2.5947024e-07` | `-1.112818e-09` |
| `12` | `23.2203922` | `8.36738e-17` | `0.8549919002` | `3.86517e-05` | `3.86519e-05` | `-1.5225064e-09` | `1.6559869e-11` | `-3.9503662e-09` | `4.8802544e-11` |
| `24` | `9.029330152` | `-2.52203e-14` | `6.266314568` | `2.42294e-06` | `2.11283e-06` | `0.00084475902` | `-0.0014857172` | `-0.0024961589` | `0.00044677219` |
| `24` | `13.96827355` | `1.70306e-14` | `-1.938379708` | `1.62203e-06` | `1.58623e-06` | `-1.0101743e-05` | `-9.661856e-07` | `-8.8549781e-06` | `-1.4187245e-06` |
| `24` | `18.64008796` | `-6.42018e-17` | `1.746729587` | `5.6681e-07` | `5.56471e-07` | `1.4092649e-07` | `1.2882708e-08` | `2.5947023e-07` | `-1.1128204e-09` |
| `24` | `23.22039216` | `5.46296e-17` | `0.855014429` | `2.66151e-07` | `2.64709e-07` | `-1.5225409e-09` | `1.6564591e-11` | `-3.9503674e-09` | `4.8802178e-11` |
| `48` | `9.029330152` | `-2.51938e-14` | `6.26631457` | `1.39943e-07` | `3.62008e-06` | `0.00084475902` | `-0.0014857172` | `-0.0024961589` | `0.00044677219` |
| `48` | `13.96827355` | `1.70246e-14` | `-1.93837969` | `7.48966e-08` | `3.23065e-07` | `-1.0101743e-05` | `-9.6618561e-07` | `-8.8549781e-06` | `-1.4187245e-06` |
| `48` | `18.64008796` | `-6.81486e-17` | `1.746729661` | `1.67211e-07` | `2.847e-07` | `1.409265e-07` | `1.2882709e-08` | `2.5947023e-07` | `-1.1128204e-09` |
| `48` | `23.22039216` | `5.40811e-17` | `0.8550142259` | `1.71368e-07` | `1.55085e-07` | `-1.5225406e-09` | `1.6564531e-11` | `-3.9503674e-09` | `4.8802175e-11` |

*Table 14. Direct 4D-current divergence verification of the conjugate lightlike cubic source $`\mathcal{H}(h\bar{\chi} Z)`$ and its exact cancellation by $`h\bar{\chi} Z`$ in Theorem 4.1(2), alongside the pure $`m = -4`$ cubic source (`packet_304/raw/controls.json`, key `metric`, summarizing all `36` records across $`n_\theta \in \{12, 24\}`$, $`\varepsilon \in \{0.04, 0.02, 0.01\}`$, and `3` points including $`z = 0`$). All errors refine $`4\times`$ per halving to $`\le 1.376 \times 10^{-3}`$ (mixed), $`\le 1.377 \times 10^{-3}`$ (post-correction residual), and $`\le 4.672 \times 10^{-4}`$ (pure cubic), with odd parity within $`\le 2.231 \times 10^{-16}`$, single-wave control residual $`\le 2.809 \times 10^{-15}`$, independent fourth-order flux extraction (`flux`, `6` records) matching Theorem 4.2(1)'s $`S_{31}, S_{22}`$ within $`\le 3.853 \times 10^{-14}`$, and sample $`\min D \ge 0.9910`$ (`0.9910802857`).*

| Phase Nodes $`n_\theta`$ | $`\varepsilon`$ | Mixed Source Err. | Post-Correction $`h\bar{\chi} Z`$ Res. | Pure Cubic Err. |
|---|---|---|---|---|
| `12` | `0.04` | `0.021905545` | `0.022157894` | `0.0075041905` |
| `12` | `0.02` | `0.0054960049` | `0.0055118004` | `0.0018700505` |
| `12` | `0.01` | `0.0013752301` | `0.0013762177` | `0.00046713792` |
| `24` | `0.04` | `0.021905545` | `0.022157894` | `0.0075041905` |
| `24` | `0.02` | `0.0054960049` | `0.0055118004` | `0.0018700505` |
| `24` | `0.01` | `0.0013752301` | `0.0013762177` | `0.00046713793` |

---

<a id="p305"></a>
## 5. Compact Velocity Support, Light-Cylinder Curvature Threshold, Local Routhian Descent, and Curved Null-Transport Mismatch (Package 305)

### Tier I — Exact Continuum Results

**Theorem 5.1 (Compact Support of Periodic Motion, Light-Cylinder Exterior Curvature Floor, and Infinite-Dimensional Local Fixed-Budget Descent at $`a = \alpha = 0`$):**
*Work on open $`\mathbb{R}^3`$ in unmodified $`\mathcal{L}_0 = 1 - \sqrt{D}`$ ($`D > 0`$, quiet exterior $`N \to N_\infty`$) and consider smooth $`T`$-periodic laboratory-frame solutions obeying the uniform exterior decay and $`L^2`$ derivative bounds*

```math
\lvert\partial N\rvert + \lvert\partial^2 N\rvert = o(1/\rho), \qquad \int_0^T\!\!\int_{\mathbb{R}^3}\bigl(\lvert\partial N\rvert^2 + \lvert\partial^2 N\rvert^2\bigr)\,d^3x\,dt < \infty \qquad (\rho = \lvert x\rvert).
```

*Then:*

1. *(Compact velocity support and mandatory non-constant static exterior.) Differentiating $`g^{\mu\nu}(N_{\mu\nu} + N\,N_\mu \cdot N_\nu) = 0`$ in time gives a system with a single scalar principal symbol for $`W = N_t`$ whose rescaled field $`u = \rho W`$ on $`y = (t, \omega) \in S^1_T \times S^2`$ satisfies $`L^2 u + \mathrm{div}_y(C d_y u) = F_{\mathrm{rem}}`$ ($`L = \partial_\rho + V^A\partial_A`$, $`V, C - C_0 = o(\rho^{-2})`$). Setting $`v = (\rho + 1)^m u`$ ($`m \ge 0`$), $`p = m(m + 1)/(\rho + 1)^2`$, $`Z = \|L v\|^2`$, $`A = \|v_t\|^2`$, $`B = \rho^{-2}\|\nabla_\omega v\|^2`$, $`C_1 = \int u \cdot L u`$, and $`E_m = Z + p\|v\|^2 - \int C[d_y v, d_y v]`$: first, at $`m = 0`$, integrating $`(\rho E_0)' \ge \frac{1}{2}(Z + A + B)`$ and $`C_1' = 2 Z - E_0 + o(\rho^{-2})O(Z + A + B)`$ bootstraps $`I(4R) \le C I(R)/R`$, establishing finiteness of all polynomial moments without assuming rapid decay; second, introducing the **distinct radial shift** $`(\rho + 1/2)^2 E_m`$ yields strictly positive margins on every term ($`\bigl((\rho + 1/2)^2 E_m\bigr)' \ge 0`$ from a single radius uniformly in $`m`$), forcing $`E_m \le 0`$ and hence $`N_t \equiv 0`$ outside a finite ball. Moreover, if $`N`$ is constant outside that ball, applying the same collar estimate to $`u = \rho(N - N_\infty)`$ forces $`N \equiv N_\infty`$ globally. Therefore **every** non-trivial periodic solution in this decay class must carry a **strictly non-constant, exact static exterior pattern**; in particular, pure uniform internal rotation about a fixed target axis with non-zero frequency is forced to be trivial (even with arbitrary integer azimuthal winding and arbitrary meridional profile).*
2. *(Light-cylinder supercriticality and static exterior curvature floor for rigid rotation.) Specialize to rigid spatial rotation $`N = n(r, z, \xi)`$, $`\xi = \phi - \Omega t`$, $`\Omega \neq 0`$ ($`R_c = 1/\lvert\Omega\rvert`$, arbitrary profile and internal symmetry), and let $`r_*`$ be the largest cylindrical radius of the compact support of $`W = n_\xi`$. On the static axisymmetric boundary cylinder $`r = r_*`$, set $`G = 1 + \lvert n_z\rvert^2`$, $`F_{\mathrm{edge}} = n_r \cdot n_z`$, $`V = -F_{\mathrm{edge}}/G`$, $`b_{\mathrm{edge}} = n_r + V n_z`$, $`c_{\mathrm{sym}} = j^2/G^2`$, and $`a_{\mathrm{sym}} = (r^{-2} - \Omega^2)j^2/G`$ ($`j^2 = (1 + \lvert n_r\rvert^2)G - F_{\mathrm{edge}}^2`$, $`C_{\mathrm{cyl}} = \mathrm{diag}(c_{\mathrm{sym}}, a_{\mathrm{sym}})`$). Applying a Carleman-weighted radial energy $`\mathcal{E}(r) = \int w(\lvert L v_{\mathrm{C}}\rvert^2 + p_{\mathrm{C}}\lvert v_{\mathrm{C}}\rvert^2 - C_{\mathrm{cyl}}[d_y v_{\mathrm{C}}, d_y v_{\mathrm{C}}])\,dy`$ ($`v_{\mathrm{C}} = e^{\tau\psi(r)} W`$) across $`r = r_*`$ forces $`W \equiv 0`$ on an inner collar whenever $`r_* \le R_c`$ or whenever $`L\log(\lvert a_{\mathrm{sym}}\rvert/c_{\mathrm{sym}}) + 2 V_z > 0`$ everywhere along the support interval of $`z`$. Consequently, any non-trivial rigidly rotating solution must satisfy **both***

```math
\lvert\Omega\rvert r_* > 1, \qquad \exists\,z:\ \frac{b_{\mathrm{edge}} \cdot \nabla_z n_z}{G} \ge \frac{1}{r_*(\Omega^2 r_*^2 - 1)},
```

   *(equivalently $`r_* - R_c \ge R_c^2/[K r_*(r_* + R_c)]`$ whenever the left-hand curvature ratio is bounded above by $`K > 0`$; ordinary $`\partial_z^2 n`$ agrees with covariant $`\nabla_z n_z`$ inside the inner product with $`b_{\mathrm{edge}} \in T_n S^2`$. Flat or wrong-sign static exteriors exclude any rotating edge).*
3. *(Exact finite-curvature integral balances and infinite-dimensional local descent at fixed $`(\mathbf{P}, \mathbf{J}, \mathbf{Q})`$). In orthonormal cylindrical directions $`(r, z, \phi)`$ with $`m_1 = N_r`$, $`m_2 = N_z`$, $`b = r^{-1} N_\phi`$, $`C_0 = I + m_1 m_1^{\mathsf{T}} + m_2 m_2^{\mathsf{T}}`$, $`j = \sqrt{\det C_0}`$, $`v_{\mathrm{rot}} = \Omega r`$, and $`U = -v_{\mathrm{rot}} b`$, exact stresses obey $`T_{rr} + T_{zz} = (v_{\mathrm{rot}}^2 - 1)b^{\mathsf{T}} L_{\mathrm{tan}} b - (\mathrm{tr}\,L_{\mathrm{tan}} - 2)`$, $`T_{\phi\phi} = 1 - \sqrt{D} + b^{\mathsf{T}} L_{\mathrm{tan}} b`$, and both exact integral balances (for every reference radius $`R`$)*

```math
\int T_{\phi\phi}\,dr\,dz\,d\phi = 0, \qquad \int\left[(v_{\mathrm{rot}}^2 - 1)b^{\mathsf{T}} L_{\mathrm{tan}} b - (\mathrm{tr}\,L_{\mathrm{tan}} - 2) + \frac{r - R}{r} T_{\phi\phi}\right] d^3x = 0,
```

   *(implying $`2\Omega J_z = E + \int(\mathrm{tr}\,L_{\mathrm{tan}} - 2)`$). Minimizing $`E - \Omega J_z`$ over $`\Pi`$ yields the Routhian density $`\mathcal{I} = j\sqrt{1 + (1 - v_{\mathrm{rot}}^2) b^{\mathsf{T}} C_0^{-1} b} - 1`$, whose second differential along longitudinal column perturbations $`\delta b`$ ($`u = C_0^{-1/2} b`$, $`w = C_0^{-1/2}\delta b`$, $`a_{\mathrm{r}} = 1 - v_{\mathrm{rot}}^2`$, $`d_{\mathrm{loc}} = 1 + a_{\mathrm{r}}\lvert u\rvert^2 > 0`$) is*

```math
\mathcal{I}_{bb}[\delta b]^2 = \frac{j(1 - v_{\mathrm{rot}}^2)}{d_{\mathrm{loc}}^{3/2}}\Bigl(d_{\mathrm{loc}}\lvert w\rvert^2 - (1 - v_{\mathrm{rot}}^2)(u \cdot w)^2\Bigr),
```

   *which is **strictly negative** throughout the open supercritical region $`r > R_c, n_\xi \neq 0`$ guaranteed non-empty by part (2) (whereas freezing $`\Pi`$ remains strictly positive even at $`v_{\mathrm{rot}}^2 > 1`$). High-azimuthal compact perturbations $`\propto \cos(k\phi)`$ inside disjoint sub-supports in $`r > R_c`$ (with $`\Pi`$ updated to the Routhian minimum) generate arbitrarily many linearly independent negative directions of $`E - \Omega J_z`$. Furthermore, inside a single fixed ball enclosing the compact support of $`N_t`$ plus an open static collar (which is non-constant by part (1)), unique continuation of any Killing-symmetry kernel $`X N = \mathbf{k} \times N`$ ($`X = \mathbf{c} + \boldsymbol{\omega} \times x`$) across the static axisymmetric exterior and exact $`SO(3)`$-flux vanishing on spheres prove that compact $`\Pi`$-variations inside that single ball achieve **full rank `9`** on the conserved integrals $`(\mathbf{P}, \mathbf{J}, \mathbf{Q})`$ without any distant compensation arm. Hence **no** rigidly rotating solution in this decay class is a local energy minimum at exact fixed $`(\mathbf{P}, \mathbf{J}, \mathbf{Q})`$ (with infinitely many linearly independent compact negative directions, preserving $`H`$ by compact homotopy if defined; this is an energetic non-minimality theorem and does not by itself rule out gyroscopic dynamical stability).*

**Theorem 5.2 (Differential-Rotation Lifetime Bound and Exact Curved Null-Transport Mismatch Acceleration):**
*In unmodified $`\mathcal{L}_0 = 1 - \sqrt{D}`$ on $`\mathbb{R}^3`$:*

1. *(Differential-rotation obstruction.) For any smooth field evolving as a differentially rotating profile $`N = n(r, z, \phi - \Omega(r, z) t)`$ over a time interval of length $`\tau`$ on any azimuthally complete annular window,*

```math
\tau\int_{\mathrm{window}}\lvert\nabla_{r,z}\Omega\rvert\,\lvert n_\xi\rvert\,d^3x \le 2\bigl(E + \lvert\mathrm{window}\rvert\bigr),
```

   *because the transverse gradient matrix shifts by $`-\tau n_\xi \otimes \nabla_{r,z}\Omega`$ while its norm is bounded by $`1 + e`$. Hence eternal rigid-profile transport forces $`\Omega`$ constant on every connected open region where $`n_\xi \neq 0`$, excluding in particular $`\Omega = \sigma/r`$ (local speed of light at every radius) without profile deformation.*
2. *(Exact initial covariant mismatch acceleration and conformal unloading obstruction.) Impose the initial null-transport condition $`C_{\mathrm{mis}} = N_t + \sigma b = 0`$ ($`b = r^{-1} N_\phi`$, $`\sigma = \pm 1`$) on an initial slice in an open tube away from the axis ($`D > 0`$). Writing $`m_1 = N_r`$, $`m_2 = N_z`$, $`B_{\mathrm{loc}} = b^{\mathsf{T}} C_0^{-1} b`$, and $`M_{ij} = m_i^{\mathsf{T}} C_0^{-1} m_j`$, the exact $`\mathcal{L}_0`$ equation yields the covariant initial mismatch acceleration (with $`K_{r V} = 0`$ exactly, correcting a pre-run mixed cylindrical Hessian error)*

```math
(1 + B_{\mathrm{loc}})\nabla_t C_{\mathrm{mis}} = \sum_{i,j=1}^2(\delta_{ij} - M_{ij})\nabla_i m_j + \frac{1 - B_{\mathrm{loc}}}{r}\,m_1.
```

   *On any open conformal section ($`m_i \cdot m_j = d\delta_{ij}`$, $`d > 0`$, harmonic transverse map), the first sum vanishes identically and*

```math
\nabla_t C_{\mathrm{mis}} = \frac{1 - B_{\mathrm{loc}}}{r(1 + B_{\mathrm{loc}})}\,m_1, \qquad B_{\mathrm{loc}} = \frac{\lvert b\rvert^2}{1 + d},
```

   *strictly **independent of the angle** between $`b`$ and $`m_1`$. Consequently, exact pointwise longitudinal unloading $`T_{\phi\phi} = 0`$ ($`\lvert b\rvert^2 = d`$) forces strictly non-vanishing mismatch $`\nabla_t C_{\mathrm{mis}} = m_1/[r(1 + 2d)] \neq 0`$ at every regular point, whereas vanishing mismatch ($`B_{\mathrm{loc}} = 1`$) requires strictly positive tension $`T_{\phi\phi} = 1`$ ($`\lvert b\rvert^2 = 1 + d`$), and pointwise balance across an open conformal patch is already kinematically impossible because $`\log r`$ is not harmonic. On the explicit smooth conformal ring slice $`W = (r - R) + i z - (R/k)e^{ik\phi}`$ ($`R = k \to \infty`$, cutoff on $`[\sqrt{R}, 2\sqrt{R}]`$, $`U = -\sigma b`$), $`E/(2\pi R) \to 8\pi`$, $`J_z/(R E) \to \sigma/2`$, and both normalized integral balances of Theorem 5.1(3) hold up to $`o(1)`$, while at every finite $`R`$ the unloaded centerline $`r = R, z = 0`$ ($`R = k, T_{\phi\phi} = 0, d = 1`$) exhibits the exact angle-independent mismatch norm $`\lvert\nabla_t C_{\mathrm{mis}}\rvert = 1/(3 R)`$.*

### Tier II — Primary-JSON Verified Numerical Certificates (Tables 15–17)

*Table 15. Initial null-transport mismatch acceleration $`\lvert\nabla_t C_{\mathrm{mis}}\rvert`$ on the conformal ring slice $`W = (r - R) + iz - (R/k)e^{ik\phi}`$ at $`r = R = k \in \{4, 8\}`$, $`z = 0`$, $`4 k\phi/\pi \in \{0, 1, 2\}`$, $`\sigma = +1`$, and central-difference steps $`h \in \{0.002, 0.001\}`$ (`packet_305/raw/controls.json`, key `shear`, `12` conformal $`\sigma = +1`$ rows out of `48` conformal/non-conformal $`\sigma = \pm 1`$ evaluations). Across all `48` evaluations, mismatch vector errors refine $`4\times`$ from $`\le 3.437 \times 10^{-6}`$ ($`h = 0.002`$) to $`\le 8.592 \times 10^{-7}`$ ($`h = 0.001`$), while $`S, T, D`$ errors refine to $`\le 1.716 \times 10^{-7}`$, $`\le 7.188 \times 10^{-7}`$, and $`\le 7.625 \times 10^{-7}`$, respectively. The last column quantifies the raw Euclidean discrepancy $`\delta`$ against the rejected pre-correction mixed-Hessian formula (`CORRECTION.md`): vanishing at orthogonal columns ($`4 k\phi/\pi = 0`$: raw discrepancy $`\le 2.584 \times 10^{-7}`$, normalized relative error $`\delta/(1 + \lvert\mathrm{prev}\rvert) \le 2.481 \times 10^{-7}`$ at $`h = 0.001`$) yet exploding to $`\ge 0.08333`$ (`0.166666` at $`R = 4`$, `0.083333` at $`R = 8`$) on parallel columns ($`4 k\phi/\pi = 2`$).*

| $`R`$ | $`4 k\phi/\pi`$ | Step $`h`$ | Mismatch $`\lvert\nabla_t C_{\mathrm{mis}}\rvert`$ | Exact $`1/(3 R)`$ | Old-Formula Discrepancy |
|---|---|---|---|---|---|
| `4` | `0` | `0.002` | `0.08333255726` | `0.08333333333` | `7.760747e-07` |
| `4` | `1` | `0.002` | `0.08333280212` | `0.08333333333` | `0.11785217` |
| `4` | `2` | `0.002` | `0.08333223397` | `0.08333333333` | `0.16666557` |
| `8` | `0` | `0.002` | `0.0416656347` | `0.04166666667` | `1.0319662e-06` |
| `8` | `1` | `0.002` | `0.04166612873` | `0.04166666667` | `0.058926255` |
| `8` | `2` | `0.002` | `0.04166647917` | `0.04166666667` | `0.083333146` |
| `4` | `0` | `0.001` | `0.08333313915` | `0.08333333333` | `1.9418244e-07` |
| `4` | `1` | `0.001` | `0.08333320035` | `0.08333333333` | `0.11785139` |
| `4` | `2` | `0.001` | `0.08333305819` | `0.08333333333` | `0.16666639` |
| `8` | `0` | `0.001` | `0.0416664083` | `0.04166666667` | `2.5836645e-07` |
| `8` | `1` | `0.001` | `0.04166653295` | `0.04166666667` | `0.058925738` |
| `8` | `2` | `0.001` | `0.04166661986` | `0.04166666667` | `0.083333287` |

*Table 16. Second variation of $`E - \Omega J_z`$ along longitudinal column variations $`w \in \{(1, 0), (0, 1)\}`$ at $`m_1 = (1, 0.2)`$, $`m_2 = (-0.3, 0.7)`$, $`b = (0.4, 0.2)`$, and $`h = 0.001`$ (`packet_305/raw/controls.json`, key `reduced`, all `14` rows at $`h = 0.001`$ out of `28` rows across $`h \in \{0.002, 0.001\}`$). Updating $`\Pi`$ to the Routhian minimum matches Theorem 5.1(3)'s exact formula across subcritical ($`\lvert v_{\mathrm{rot}}\rvert < 1`$, positive), light-cylinder ($`\lvert v_{\mathrm{rot}}\rvert = 1`$, zero), and supercritical ($`\lvert v_{\mathrm{rot}}\rvert > 1`$, strictly negative) regimes within $`\le 6.767 \times 10^{-8}`$ ($`4\times`$ refinement from $`\le 2.712 \times 10^{-7}`$ at $`h = 0.002`$), whereas freezing $`\Pi`$ remains strictly positive throughout; algebraic stress, determinant, Routhian, and frozen identities match within $`\le 2.883 \times 10^{-16}`$, $`\le 5.146 \times 10^{-16}`$, $`\le 2.543 \times 10^{-16}`$, and $`\le 3.814 \times 10^{-16}`$, respectively, with global sample $`\min D \ge 2.499`$ (`2.499990469`).*

| $`v_{\mathrm{rot}}`$ | Column | Relaxed $`\Pi`$ 2nd Var. | Frozen $`\Pi`$ 2nd Var. | Exact Thm. 5.1(3) | Center $`D`$ |
|---|---|---|---|---|---|
| `0` | `0` | `0.7577130312` | `0.7577130312` | `0.7577130843` | `3.5276` |
| `0` | `1` | `1.085894406` | `1.085894406` | `1.085894548` | `3.5276` |
| `0.8` | `0` | `0.2943649211` | `0.7687251882` | `0.294364931` | `3.3164` |
| `0.8` | `1` | `0.4093357242` | `1.068967964` | `0.4093357457` | `3.3164` |
| `-0.8` | `0` | `0.2943649211` | `0.7687251882` | `0.294364931` | `3.3164` |
| `-0.8` | `1` | `0.4093357242` | `1.068967964` | `0.4093357457` | `3.3164` |
| `1` | `0` | `2.220446049e-10` | `0.775575596` | `0` | `3.1976` |
| `1` | `1` | `2.220446049e-10` | `1.059446347` | `0` | `3.1976` |
| `-1` | `0` | `2.220446049e-10` | `0.775575596` | `0` | `3.1976` |
| `-1` | `1` | `2.220446049e-10` | `1.059446347` | `0` | `3.1976` |
| `1.2` | `0` | `-0.3990077593` | `0.7846766303` | `-0.3990077334` | `3.0524` |
| `1.2` | `1` | `-0.532819415` | `1.047826531` | `-0.5328193721` | `3.0524` |
| `-1.2` | `0` | `-0.3990077593` | `0.7846766303` | `-0.3990077334` | `3.0524` |
| `-1.2` | `1` | `-0.532819415` | `1.047826531` | `-0.5328193721` | `3.0524` |

*Table 17. Outer moving-edge curvature identity $`L\log(\lvert a_{\mathrm{sym}}\rvert/c_{\mathrm{sym}}) + 2 V_z = 2/[r(\Omega^2 r^2 - 1)] - 2(b_{\mathrm{edge}} \cdot \nabla_z n_z)/G`$ of Theorem 5.1(2) evaluated on the axisymmetric great-circle jet $`f = (r - 2) + z/2 + c z^2/2`$ at $`\Omega = 1, r = 2, z = 0`$ across $`c \in \{-1, 0, 1\}`$ and $`h \in \{0.002, 0.001\}`$ (`packet_305/raw/controls.json`, key `edge`, all `6` rows). Both components and their sum refine $`4\times`$ from $`\le 1.155 \times 10^{-6}`$, $`\le 7.315 \times 10^{-7}`$, and $`\le 9.042 \times 10^{-7}`$ ($`h = 0.002`$) to $`\le 2.886 \times 10^{-7}`$, $`\le 1.829 \times 10^{-7}`$, and $`\le 2.261 \times 10^{-7}`$ ($`h = 0.001`$), reversing sign cleanly between $`c = 0`$ (continuation obstruction) and $`c = 1`$ (edge criterion satisfied on the jet). Separately, across all `36` spherical-wave multiplier controls (`multiplier`, $`\rho \in \{1, 3, 7\}, l \in \{0, 1\}, m \in \{0, 2, 6\}, h \in \{0.002, 0.001\}`$), the shifted Carleman radial derivative identity of Theorem 5.1(1) refines $`4\times`$ from $`\le 4.598 \times 10^{-5}`$ to $`\le 1.150 \times 10^{-5}`$ with strictly positive normalized derivative floor $`\ge 0.2666`$ (`0.2666666667`).*

| Curvature $`c`$ | Step $`h`$ | $`L\log(\lvert a_{\mathrm{sym}}\rvert/c_{\mathrm{sym}})`$ | $`2 V_z`$ | Sum (Symbol) | Exact $`\frac{1}{3} - \frac{2 c}{1.25^2}`$ |
|---|---|---|---|---|---|
| `-1` | `0.002` | `0.6533342626` | `0.9600014336` | `1.613335696` | `1.613333333` |
| `0` | `0.002` | `0.3333343827` | `0` | `0.3333343827` | `0.3333333333` |
| `1` | `0.002` | `0.01333450287` | `-0.9600014336` | `-0.9466669307` | `-0.9466666667` |
| `-1` | `0.001` | `0.6533335656` | `0.9600003584` | `1.613333924` | `1.613333333` |
| `0` | `0.001` | `0.3333335957` | `0` | `0.3333335957` | `0.3333333333` |
| `1` | `0.001` | `0.01333362572` | `-0.9600003584` | `-0.9466667327` | `-0.9466666667` |

---

## 6. Tier III — Exclusions, Negative Controls, Curated Provenance, and `OPEN` Ledger

### 6.1 Explicit Exclusions and Preserved Negative Controls

1. **Package 302 (`packet_302/REJECTED.md`):**
   - Shape reorganization does **not** by itself imply radiation: same-handed circular bends along $`s`$ have a closed radial channel at order $`\varepsilon^2`$ yet fail free transverse dilation stationarity (Theorem 2.1(2)).
   - Conversely, an open radial channel does **not** by itself guarantee radiation: at $`q = \sqrt{2}`$ the localized forced response $`U_*`$ decays faster than a cylindrical wave with $`I(\sqrt{2}) = 0`$ for every $`\lambda > 0`$, without creating a finite-energy homogeneous eigenvalue (Theorem 2.2(1)).
   - Truncating the radial integral to any fixed finite disk would miss the leading $`O(q)`$ long-wave overlap of Theorem 2.1(3) (compact regions contribute only $`O(q^3)`$); exterior asymptotic tails are tracked separately via conditional endpoint bounds.
   - Exact zero incoming axial momentum ($`\|f'\|_2 = \|g'\|_2`$) does **not** cancel compact-collision radiation ($`\mathcal{W}_4 > 0`$), and tuning carrier frequency precisely to the node $`k = 1/\sqrt{2}`$ does **not** turn off finite-duration trains (Theorem 2.2(3): $`\lim_{T \to \infty}\mathcal{W}_4(T) > 0`$ depends on the envelope shapes and does not select a universal width or carrier energy). All numerical tests verify coefficients and ODEs rather than nonlinear time marching.
2. **Package 303 (`packet_303/REJECTED.md`):**
   - Tail-residue ($`a_1`$) variations diverge logarithmically on the open plane (Table 7, $`z^3`$ decade increment) and cannot be admitted merely because they are finite in a bounded box.
   - Apparent splitting in $`P`$ under two pure translations is eliminated by switching to moving center coordinates, whereas crossing a splitting step $`b(v)`$ with a scale/phase wave $`a(u) z^2`$ leaves a genuine non-zero shift (Theorem 3.2(1)); looping $`B_0`$ around zero exchanges the two $`P = 0`$ preimages without creating a new conserved topological charge when passage through the critical colour is allowed.
   - Strictly positive post-projection continuum masses $`\nu_j((0, \infty)) > 0`$ (Table 8) do **not** by themselves prove monochromatic radiation (since $`q^2 = 2`$ cancels all five channels simultaneously); radiation uses the full continuum measure, frequency labels, and sequential dispersive escape (Theorem 3.2(2)).
   - Positivity of the radial operator $`\mathcal{K}`$ does **not** imply positivity of $`P_4(\lambda)`$ for all $`\lambda > 0`$ (indeed disproved in Theorem 4.1(1)!).
3. **Package 304 (excluded controls verified across `packet_304/NODES.md`, `packet_304/FOUR.md`, `packet_304/TABLES.md`):**
   - Positivity of $`\mathcal{K}`$ fails to prevent sign reversals of $`A(\beta)`$: the three widths sampled in Package 303 ($`\lambda = 0.5, 1, 2`$) lay entirely before the first sign change ($`\beta \in (9, 10)`$), and Theorem 4.1(1) proves no positive tail exists at arbitrarily large $`\beta`$.
   - A lightlike cubic source does **not** imply secular growth: in Theorem 4.1(2), $`\mathcal{H}(h\bar{\chi} Z)`$ lies identically in the image of $`\mathcal{H}`$ with finite-energy preimage $`h\bar{\chi} Z`$.
   - Artificially dropping the cubic reorganization $`b_3`$ in Theorem 4.2(1) is an inconsistent negative control that reverses even the signs of both $`T_6`$ and $`T_8`$ at the first cubic-zero width (Table 13).
   - Vanishing radiation through cubic order does **not** protect fourth order (Table 12), and the finite endpoint residual on $`X = 12, 24, 48`$ is not claimed to resolve the exact asymptotics of the edge norm itself (both primary and $`4\times`$ step-refined RK4 endpoint norms and sensitivities are preserved transparently).
4. **Package 305 (`packet_305/REJECTED.md`, `packet_305/CORRECTION.md`):**
   - A straight null wave cannot be closed eternally by replacing arc length with angle at local speed of light $`\Omega = \sigma/r`$ (Theorem 5.2(1)), and zero volume-weighted mean $`T_{\phi\phi}`$ alone does not satisfy both integral balances of Theorem 5.1(3).
   - An intermediate pre-run draft of Theorem 5.2(2) mistakenly retained a mixed cylindrical Hessian term $`K_{r V} = \sigma b/r`$ (omitting $`-dN(\nabla_V e_r) = -\sigma b/r`$), inducing a spurious angle dependence and false cancellation at $`d = 1/2`$; this error was caught and corrected prior to numerical execution (`CORRECTION.md`) and quantified at $`\ge 0.08333`$ on parallel columns (Table 15).
   - Freezing $`\Pi`$ preserves positivity even beyond the light cylinder $`r > R_c`$ (Table 16); the physical negative-second-variation descent of Theorem 5.1(3) updates $`\Pi`$ consistently and restores all nine integrals $`(\mathbf{P}, \mathbf{J}, \mathbf{Q})`$ via proved full rank `9` inside one fixed ball.
   - Compact velocity support does **not** imply compact field support (a constant exterior is excluded by Theorem 5.1(1)); checking the local curvature jet of Theorem 5.1(2) in Table 17 does not construct a global static exterior, $`\lvert\Omega\rvert r = 1`$ is not a hyperbolicity breakdown, and energetic non-minimality does not imply dynamical instability.
5. **Curated Primary-Archive Provenance (`PAPER_LXXXI_PRIMARY_INPUTS.zip`):**
   - All `43` omitted source `SHA256SUMS` entries across Packages 302–305 (`FREEZE.md`, `REPRO.md`, and `README.md` across Packages 302–305; `NODE.md`, `PLAN.md`, and `TABLES.md` in Package 302; `CHECK-SIGN.md` and `EXTENSION.md` in Package 303; `REJECTED.md` and `RETURN.md` in Package 304; plus `INPUTS.sha256`, `science/*`, and `source table` across Packages 302–305) are itemized by exact SHA-256 digest in `manifest.json`; all `32` clean verbatim top-level `.md` records and all `4` verbatim primary `raw/controls.json` certificates (`41` ZIP members total with `4` package `SHA256SUMS` and `manifest.json`) are bundled verbatim and verified byte-for-byte against the four sealed commits.

### 6.2 `OPEN` Ledger (Table 18)

*Table 18. Consolidated `OPEN` ledger across Packages 302–305 (`15` open problems; every primary archive path is verified present inside `PAPER_LXXXI_PRIMARY_INPUTS.zip` with strict `open` polarity).*

| ID | Pkg | Status | Primary Archive Path | Open Problem Statement |
|---|---|---|---|---|
| `O302-1` | `302` | `open` | `packet_302/OPEN.md` | Determine whether the cubic $`m = -2`$ radial projection $`\langle Y, (1 + x^2)^{-2}\rangle`$ at $`n = 2, q = 2`$ (Theorem 2.2(2)) has any positive zero $`\beta > 0`$ (operator positivity and completeness leave at most isolated exceptions; any genuine zero would require checking all remaining harmonics and variations, while the simplicity of the $`q = \sqrt{2}`$ second-order zero is already closed for all $`\lambda > 0`$ by Theorem 2.2(1)). |
| `O302-2` | `302` | `open` | `packet_302/OPEN.md` | Classify all remaining positive zeros of $`I(q)`$ at fixed width $`\lambda > 0`$ (requiring simultaneous absence of outgoing waves, dilation stationarity, center solvability, and higher-order compatibility); singular limits $`\lambda \to 0, \infty`$, amplitude-scale tail deformations, and non-analytic branches outside the stated regularity class remain open. |
| `O302-3` | `302` | `open` | `packet_302/OPEN.md` | Analyze single bend collisions at fixed non-zero $`\varepsilon`$ up to nonlinear and infinite times (beyond the sequential limit of Theorem 2.2(3)): determine back-exchange with wings, slow width drift, quantitative radiative fraction over repeated cycles, and whether non-compact one-sided-spectrum complex inputs remain nonlinearly transparent. |
| `O302-4` | `302` | `open` | `packet_302/OPEN.md` | At small amplitude and fixed $`k`$, mean longitudinal tension remains negative; determine whether any finite-amplitude thread motion achieves simultaneous zero mean longitudinal tension and zero axial momentum, as well as ring closure, stability, curvature effects, finite 3D bodies, $`\alpha > 0`$, and $`a \neq 0`$. |
| `O303-1` | `303` | `open` | `packet_303/OPEN.md` | Resolve the complete cubic zero-mode system at $`q^2 = 2`$ when both degree-two inputs vary only the quadratic coefficient $`A_0`$ (where $`z^6\Gamma^2`$ carries $`m = 2`$, overlapping with free second-order zero modes via $`z^4\Gamma`$), and test mixed inputs where only one of $`F(0), G(0)`$ vanishes (probing $`m = -3`$). |
| `O303-2` | `303` | `open` | `packet_303/OPEN.md` | Determine the sign structure and complete zero set of the degree-two cubic projection $`P_4(\lambda)`$ across continuous width ranges (partially advanced in Theorem 4.1(1) by proving infinitely many sign changes, while additional channel-specific zeros outside the universal $`q^2 = 2`$ node remain unclassified). |
| `O303-3` | `303` | `open` | `packet_303/OPEN.md` | For two compact degree-two inputs, determine how much work converts directly between internal zero modes at higher order, whether irreversible continuum loss persists at fixed finite $`\varepsilon`$, and what memory remains at next order after two opposing steps return the section to its initial asymptote. |
| `O303-4` | `303` | `open` | `packet_303/OPEN.md` | Extend the degree-two spectral analysis to non-symmetric static sections or fixed non-zero tail residue $`a_1 \neq 0`$ (where Theorem 3.1(2) still holds but the matrix spectral measure no longer decouples into five scalar angular channels), as well as ring closure balances, full nonlinear stability, $`\alpha > 0`$, and $`a \neq 0`$. |
| `O304-1` | `304` | `open` | `packet_304/OPEN.md` | Determine whether any simultaneous zero of $`A(2\lambda)`$, $`T_6(\lambda)`$, and $`T_8(\lambda)`$ exists among the infinitely many cubic-zero widths of Theorem 4.1(1), including controlled large-width asymptotics of $`T_6, T_8`$ along the zero sequence (separate discreteness does not decide coincidence). |
| `O304-2` | `304` | `open` | `packet_304/OPEN.md` | If a simultaneous zero of $`(A, T_6, T_8)`$ exists, verify all remaining fourth-order harmonics, conjugate channels, and averaged zero-mode compatibility (the $`m = -6`$ tests of Theorem 4.2 are necessary only, and singular amplitude-width scaling limits remain open). |
| `O304-3` | `304` | `open` | `packet_304/OPEN.md` | Investigate first-order degree-two inputs at alternative frequencies, inputs with $`F(0)G(0) = 0`$, non-zero background tail residue $`a_1`$, non-symmetric static maps, exact periodic branch existence beyond formal power series, higher orders, and long-time balance of finite trains. |
| `O305-1` | `305` | `open` | `packet_305/OPEN.md` | Determine whether a genuine global static axisymmetric exterior solution of $`\mathcal{L}_0`$ can satisfy the outer-edge curvature inequality of Theorem 5.1(2) across a full family of touching surfaces of revolution in $`\lvert\Omega\rvert r > 1`$ (checking whether any static exterior even admits a region shielded from Carleman continuation). |
| `O305-2` | `305` | `open` | `packet_305/OPEN.md` | Even if the outer-edge curvature condition can be met, existence of a smooth rigidly rotating branch (including $`H = 1`$) remains open; because the negative second variation of Theorem 5.1(3) allows gyroscopic stabilization, spectral growth, finite-turn retention, azimuthal-mode coupling to core thickness, and slower exterior decay regimes remain open. |
| `O305-3` | `305` | `open` | `packet_305/OPEN.md` | Extend the compact-velocity continuation and edge-curvature analysis beyond single-frequency rigid spatial rotation to multi-component periodic, relative-periodic, and non-periodic motions, and test whether finite energy alone (without the $`o(1/\rho)`$ decay hypothesis of Theorem 5.1(1)) or $`T`$-uniform bounds exclude long-lived localized states. |
| `O305-4` | `305` | `open` | `packet_305/OPEN.md` | The outer-support inequalities of Theorem 5.1(2) do not give a lower bound on the energy fraction residing outside the light cylinder $`R_c`$; intrinsic selection of major and minor ring radii, dynamic ring formation from waves, and existence of long-lived metastable ring states remain open. |

---
