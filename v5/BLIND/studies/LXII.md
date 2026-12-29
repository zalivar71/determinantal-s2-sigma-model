# Study LXII

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. Local notation, section and equation numbers belong to this study. Verify the action and the exterior in each argument. The common starting point is [A–C](../base/CORE.md). References to original tables and computations describe the source edition. A missing line is marked below.

## 1. Action, Field Kinematics, and Verification Architecture

All dynamical, variational, spectral, and topological results in this monograph refer strictly to the unmodified, potential-free determinantal $`S^2`$ sigma-model action on four-dimensional Minkowski spacetime $`\mathbb{R}^{1,3}`$ (signature $`-+++`$, $`c = 1`$) with parameter $`\alpha \ge 0`$ and $`\beta = \alpha/(1 + 2\alpha) \in [0, 1/2)`$, $`\gamma = 1 - 2\beta = 1/(1 + 2\alpha) \in (0, 1]`$:

```math
\mathcal{L}_\alpha(N, \partial N) = -\bigl[F_\alpha(D) - F_\alpha(b)\bigr], \qquad F_\alpha(D) = \gamma\sqrt{D} + \beta D = \frac{\sqrt{D} + \alpha D}{1 + 2\alpha}, \qquad N(t, x, y, z) \in S^2 \subset \mathbb{R}^3,
```

where the spacetime determinant on the unit-sphere tangent bundle is $`D = \det(I + dN\,\eta^{-1}dN^{\mathsf{T}}) = \det(M_{\mathrm{sp}}) - u^{\mathsf{T}}\,\mathrm{adj}(M_{\mathrm{sp}})\,u > 0`$ ($`M_{\mathrm{sp}} = I + \sum_{i=1}^3 p_i p_i^{\mathsf{T}}`$, $`p_i = \partial_i N`$, $`u = \partial_t N`$). In Packages **226–227** and **229**, $`b = 1`$ (zero-background reference, subtracting the rotating column or uniform energy separately when integrating along open axes); in Package **228**, $`b = 1 - a^2 = s^2 > 0`$ subtracts the uniform equatorial rotation background $`N_{\mathrm{bg}}(t) = R_e(a t) n_0`$ ($`e \cdot n_0 = 0`$) directly inside $`\mathcal{L}_\alpha`$. Because the constant shift $`F_\alpha(b)`$ does not enter the Euler–Lagrange equations, canonical momentum, Noether $`SO(3)`$ charge and spatial current, energy density, momentum density, reduced work density, and pullback area two-form on $`D > 0`$ are uniformly

```math
\Pi = \partial_{N_t}\mathcal{L}_\alpha = 2 F'_\alpha(D)\,\mathrm{adj}(M_{\mathrm{sp}})\,u, \qquad q_{\mathrm{vec}} = N \times \Pi, \qquad J_i^{\mathrm{cur}} = N \times \mathcal{L}_{N_i}, \qquad P_i = -\Pi \cdot p_i, \qquad F_{\mu\nu} = N \cdot (N_\mu \times N_\nu),
```

with scalar axial components $`q = e \cdot q_{\mathrm{vec}} = (e \times N) \cdot \Pi`$, $`j^i = (e \times N) \cdot \mathcal{L}_{N_i}`$, unsubtracted laboratory energy $`\mathcal{E} = \Pi \cdot u - \mathcal{L}_\alpha`$, and comoving reduced work density $`W = \mathcal{E} - a q`$ (in Section 4, where $`b = 1 - a^2 = s^2 > 0`$ subtracts the uniform rotating background, we explicitly denote the background-subtracted laboratory energy by $`\mathcal{E}_{\mathrm{sub}} = \Pi \cdot u + F_\alpha(D) - F_\alpha(b) - a q_b`$ so that $`\mathcal{E}_{\mathrm{sub}} = 0`$ and $`W = \mathcal{E}_{\mathrm{sub}} - a(q - q_b) = 0`$ on the uniform rotating background). Because several letters (`a, b, d, f, g, h, j, l, p, q, r, s, u, w, H, J, L, P, R, S, U, W, X, Y, Z`) play distinct classical roles across the four packages, local notation is explicitly declared inside every theorem and disambiguated wherever two conventions meet.

Throughout this monograph:
- **Tier I (Continuum Theorems):** Exact algebraic identities, determinant factorizations, rational theta-series inequalities, asymptotic $`H^m`$ energy bounds, Sturm–Liouville Morse index counts, meromorphic resolvent escape constructions, and interval-certified existence proofs derived strictly from the unmodified action with complete hypotheses.
- **Tier II (Verified Certificates, Tables 1–8):** Every numeric token in every row and numeric column (including computed floats and captions) of Tables 1–8 is sign-sensitively bound by `verify_paper_lxii.py` directly against the `15` self-contained verbatim primary `raw/*.json` certificates inside `PAPER_LXII_PRIMARY_INPUTS.zip`, with strict outward-only rounding (`floor` on lower bounds, `ceil` on upper bounds) verified on all certified interval enclosures (`packet_228/raw/compare.json` and `packet_229/raw/interval.json`). (Curated provenance note: internal comparison notes, local-path logs, `science/*.py`, `source table`, `226/TABLES.md`, `226/raw/compare.json`, `227/OPEN.md`, `227/REJECTED.md`, and `229/SECOND.md` are excluded from `PAPER_LXII_PRIMARY_INPUTS.zip` solely for internal-path/nickname/external-import hygiene and itemized by exact SHA-256 in `manifest.json`, while every independently derived continuum theorem and formula — including those underlying `228/raw/compare.json`, `229/raw/interval.json`, and `229/raw/joint.json` — is derived self-containedly in this monograph and independently re-verified from scratch by `verify_paper_lxii.py`.)
- **Tier III (Exclusions & `OPEN` Ledger, Section 6 & Table 9):** Every rejected interpretation, negative control, and remaining open PDE/variational question across Packages 226–229 is documented explicitly with verified `packet_226..229/` archive paths inside `PAPER_LXII_PRIMARY_INPUTS.zip`.

---

<a id="p226"></a>
## 2. Displacement-Collision Memory, Dispersive Soft-Limit Theorem, Oriented Area Topology, and Open-Contour Identity (Package 226)

### Tier I — Exact Continuum Results

**Theorem 2.1 (Diagonal Half-Shift Invariance, Conformal Gap, Relaxed Speed Splitting, Slow-Time Collision Limit, and Dispersive Second-Derivative Soft Theorem).**
*Consider the unmodified determinantal $`S^2`$ action on $`T^2_1 \times \mathbb{R}_z`$ (unit square transverse coordinates $`x = (x_1, x_2)`$, open axial coordinate $`z`$, cross-sectional average $`\langle\cdot\rangle`$, rotating frame $`N = R_e(a t)\,n`$, $`e = Y = (0, 1, 0)`$) around the centered degree-two square-lattice branch $`m`$ (continuing the holomorphic square map $`m_0`$ with branch values $`\pm(X \pm Z)/\sqrt{2}`$):*
1. *(Dynamically preserved diagonal half-shift sector and comoving $`H^1`$ spectral gap.) Imposing solely the diagonal half-shift condition $`n(t, z, x_1 + \tfrac12, x_2 + \tfrac12) = H_Y n(t, z, x_1, x_2)`$ (where $`H_Y`$ is the $`\pi`$-rotation around $`e = Y`$) commutes with $`R_e(a t)`$, is preserved nonlinearly by the full PDE by uniqueness (with no constraints or projections imposed during evolution), and forces the two transverse components of the averaged Noether charge $`Q`$ and axial current $`J^z`$ to vanish identically even nonlinearly. On the support $`m`$, full square-plus-reflection symmetry acts trivially on the phase angle $`\theta`$ and forbids any antisymmetric $`2 \times 2`$ matrix between the two transverse displacements $`U = (U_1, U_2)`$. Out of the eight static $`\beta = a = 0`$ zero modes, diagonal half-shift invariance retains only the two translations, the $`e`$-rotation, and the conformal mode $`\nabla_{S^2} n_Y`$ ($`n_Y = e \cdot m_0`$). Eliminating the normal response smoothly gives the conformal stiffness*

```math
\beta\bigl\langle j_0^2(20 n_Y^2 - 4)\bigr\rangle + O(\beta^2 + a^2) > 0, \qquad j_0 = m_0 \cdot (m_{0,1} \times m_{0,2}),
```

   *strictly positive because in branch-point axes $`(u, v)`$, $`j_0 = C\sqrt{(1 - u^2)(1 - v^2)}`$ increases with $`\lvert n_Y\rvert`$ at fixed longitude, so nonnegative covariance with $`n_Y^2`$ over the two-sheeted sphere cover yields $`\langle n_Y^2\rangle_{j_0^2} \ge 1/3 > 1/5`$. Consequently, for sufficiently small $`\beta > 0`$ and then sufficiently small $`\lvert a\rvert`$ (sufficiently small $`a^2/\beta`$; no explicit numerical continuation radius established), the comoving Hessian is strictly positive with $`H^1`$-coercivity on the $`L^2`$-orthogonal complement of the three exact zeros $`(U_1, U_2, \theta)`$ (establishing control strictly inside the diagonal half-shift sector on the fixed square, without asserting stability for general transverse Bloch phases or outside this sector).*
2. *(Exact relaxed homogeneous coefficients, certified rational speed splitting, and odd cross-coupling.) In orbit-tube coordinates $`N = R_e(a t + \theta(t, z))\,m_h(t, z, x - U(t, z))`$ ($`m_h = \exp_m h`$, $`h \perp`$ the three zeros in $`L^2`$), neither $`U`$ nor $`\theta`$ appears undifferentiated after cross-sectional integration, so their canonical currents equal the exact averaged transverse momenta and axial charge. For constant slopes $`v = U_t, w = U_z, b = a + \theta_t, l = \theta_z`$ ($`H = I + w w^{\mathsf{T}} - v v^{\mathsf{T}}`$, $`X = b^2 - l^2`$, $`d = b v - l w`$, $`K = e \times m_h`$), eliminating $`h`$ stationarily yields*

```math
L = L_0(X) + \frac{1}{2} B(X)\bigl(\lvert v\rvert^2 - \lvert w\rvert^2\bigr) + \frac{1}{2} G(X)\lvert b v - l w\rvert^2 + O\bigl((\lvert v\rvert + \lvert w\rvert)^4\bigr), \qquad A = B + a^2 G, \quad c^2 = \frac{B}{A}, \quad q_0 = \partial_a L_0(a^2), \quad \chi = \partial_a q_0, \quad u^2 = \frac{q_0}{a\chi}.
```

   *Because $`d = 0`$ preserves both half-shifts and inversion (eliminating all Möbius directions) while the linear $`d`$-response is odd under inversion (uniform gap after removing translations), the leading coefficients extend smoothly to $`\beta = a = 0`$ without inverting the $`O(\beta)`$ conformal stiffness:*

```math
B(0) = J + O(\beta), \quad B_X(0) = O(\beta), \quad G(0) = I + O(\beta), \quad q_0 = I_\beta a + C_\beta a^3 + O(a^5), \quad C_0 \ge \frac{1}{2}\left\langle\frac{\lvert K_0\rvert^4}{1 + j_0}\right\rangle,
```

   *where $`J = 8\pi`$, $`K_0 = e \times m_0`$, $`I = \langle\lvert K_0\rvert^2\rangle`$, and full normal relaxation of the Cauchy–Riemann operator yields $`G(0) = I`$ (strictly exceeding the frozen-map value $`\langle j_0\lvert K_0\rvert^2/(1 + j_0)\rangle`$, `0.791199822` vs. `0.724457877`, a positive gap that does not vanish in the long-wave limit). Explicit theta-series bounds ($`\min H_0 > 0.819`$, $`\langle Y_0^2\rangle < 0.174`$) certify $`I > 0.73 > \frac{2}{3} J/(J - 1)`$, whence Cauchy–Schwarz gives $`\langle\lvert K_0\rvert^4/(1 + j_0)\rangle \ge I^3/(I + \frac{2}{3} J) > I^2/J`$, proving for sufficiently small $`\beta > 0`$ and then sufficiently small $`0 < \lvert a\rvert`$*

```math
0 < u < c < 1, \qquad c^2 = 1 - a^2\bigl[I/J + O(\beta + a^2)\bigr], \qquad u^2 = 1 - a^2\bigl[2 C_0/I + O(\beta + a^2)\bigr], \qquad \mathcal{C} = c^2 A' + B' = 2 a\bigl[I + O(\beta + a^2)\bigr] \neq 0,
```

   *where primes denote full $`a`$-derivatives at fixed lattice (at $`a = 0`$, $`u = c = 1`$ and $`\mathcal{C} = 0`$).*
3. *(Slow-time prepared collision limit on $`[T_i, T_f]`$ and $`H^m`$ energy control.) Fix $`\beta > 0, a`$ as above, any smooth compactly supported profiles $`f, g`$ with primitives $`F, G`$ vanishing at $`-\infty`$ (arbitrary finite steps $`d_F = \int f`$, $`d_G = \int g`$, including full lattice periods), and any fixed slow interval $`[T_i, T_f]`$ ($`T = \varepsilon t, Z = \varepsilon z`$) containing the overlap with separated inputs at $`T_i`$. Constructing the 4th/5th-order asymptotic expansion $`s_* = \sum_{i=0}^4 \varepsilon^i s_i(T, Z)`$, $`h_* = \sum_{i=1}^5 \varepsilon^i h_i(T, Z, x)`$ with $`s_0 = (F(Z - cT) + G(Z + cT), 0)`$ and pointwise residuals $`O(\varepsilon^6)`$ yields smooth prepared Cauchy data for the four free runs ($`FG, F, G, 0`$, zero external forcing) whose exact solutions obey on $`[T_i/\varepsilon, T_f/\varepsilon]`$ ($`m \ge 7`$, $`\widetilde{X}_m`$ summing $`H^m`$ space-time norms of $`(\delta h_t, \delta h_{H^1}, \delta d)`$ without requiring $`L^2`$ of $`\delta s`$)*

```math
\widetilde{X}_m \le C\bigl(Y + \varepsilon^{11/2}\bigr), \qquad \dot{Y} \le C\varepsilon\widetilde{X}_m + C\varepsilon^{11/2} \implies \widetilde{X}_m = O(\varepsilon^{9/2}), \quad \lVert\delta s\rVert_\infty = O(\varepsilon^{7/2}), \quad D \ge D_{\min} > 0.
```

   *For the four-run difference $`[q] = q_{FG} - q_F - q_G + q_0`$ and $`[\theta] = \varepsilon\phi(T, Z) + O(\varepsilon^2)`$, the leading acoustic system is $`[q]/\varepsilon^2 = \chi\phi_T + S`$, $`[j]/\varepsilon^2 = -\chi u^2\phi_Z`$, $`S = -\mathcal{C} f(\xi)\cdot g(\eta)`$ ($`\xi = Z - cT, \eta = Z + cT`$), $`\chi(\phi_{TT} - u^2\phi_{ZZ}) = -S_T`$, splitting after overlap into two outgoing waves $`\phi_\sigma(y)`$ ($`y = Z - \sigma u T`$, $`\sigma = \pm 1`$, $`q_\sigma = -\sigma\chi u\phi_\sigma'`$, $`j_\sigma = \sigma u q_\sigma`$) with zero integrated charge per ray and order-unity opposite dipole moments (valid on the chosen fixed slow interval as $`\varepsilon \downarrow 0`$, NOT asserted for infinite time, simultaneous $`\beta \downarrow 0`$, or unprepared rigid insertions):*

```math
\int q_\sigma\,dy = 0, \qquad \int \phi_\sigma\,dy = \frac{\mathcal{C}}{4 c \chi}\,d_F \cdot d_G, \qquad \int y q_\sigma\,dy = \frac{\sigma u \mathcal{C}}{4 c}\,d_F \cdot d_G, \qquad \widehat{\phi}_\sigma(p) = \frac{\mathcal{C}}{4 c \chi}\,\widehat{f}(\lambda_\sigma p)\cdot\widehat{g}\bigl((1 - \lambda_\sigma)p\bigr),
```

   *with $`\lambda_\sigma = (c + \sigma u)/(2 c)`$. For zero-step inputs ($`d_F = 0`$ or $`d_G = 0`$), higher moments survive ($`\int y^2 q_\sigma\,dy = 2\sigma\chi u\int y\phi_\sigma\,dy`$, scaling as $`O(\varepsilon^{-1})`$ in physical $`z`$, with right-ray suppression as $`1 - \lambda_+ \downarrow 0`$ when $`d_G = 0`$, and symmetrically left-ray suppression as $`\lambda_- = 1 - \lambda_+ \downarrow 0`$ when $`d_F = 0`$, matching Table 2). For the four-run budgets, $`[P_z]/\varepsilon^2 = -q_0\phi_Z`$ and $`[E]/\varepsilon^2 = a[q]/\varepsilon^2`$; total subtracted $`E, P, Q`$ vanish identically from separated starts, while an isolated outgoing difference wave has positive reduced work $`\varepsilon^3\chi u^2\int\lvert\phi_\sigma'\rvert^2\,dy`$ (distinct from the four-run energy difference).*
4. *(Exact second mixed derivative in amplitude with full dispersion.) Around the stationary branch at fixed $`(\beta, a)`$ from part 1, the full linearized pencil $`\mathcal{P}(p, \omega) = H + p^2 B_0 - i\omega D_g - \omega^2 M_0`$ eliminates the gapped complement analytically for small $`(p, \omega)`$, producing uncoupled even-in-$`\omega`$ displacement and acoustic branches $`\omega_c(p) = c p + O(p^3)`$, $`\omega_u(p) = u p + O(p^3)`$ (with explicit operator formula for the $`O(p^4)`$ coefficient in $`\omega_v^2`$; its numerical sign is neither required nor claimed). For linear eigenmode displacement inputs with smooth compactly supported Fourier derivatives $`\widehat{f}, \widehat{g}`$ in a sufficiently narrow low-frequency band and zero incoming cross-field, the resonance $`\omega_c(k) - \omega_c(p - k) = \sigma\omega_u(p)`$ has a unique small root $`k = \lambda_\sigma p + O(p^3)`$ (Jacobian $`2 c + O(p^2)`$, both inputs at zero frequency when $`p = 0`$), forcing **exactly at the second mixed derivative in amplitude** (even with dispersion)*

```math
\widehat{\theta}^{\mathrm{out}}_\sigma(0) = \frac{\mathcal{C}}{4 c \chi}\,\widehat{f}(0)\cdot\widehat{g}(0), \qquad \widehat{q}_\sigma(0) = 0, \qquad i\partial_p\widehat{q}_\sigma(0) = \frac{\sigma u \mathcal{C}}{4 c}\,d_F \cdot d_G.
```

   *For orthogonal polarizations, reflection and square symmetry force the entire second mixed derivative of $`(q, j, \theta)`$ to vanish identically even at finite frequencies (higher even orders are not excluded; global scattering at fixed finite amplitude is not claimed).*

**Theorem 2.2 (Oriented Area Collision Memory, Closed-Torus Quadratic Degree Identity, Boundary-Collar Estimate, and Exact Open-Contour Formula).**
*Let $`F_{\mu\nu} = N \cdot (N_\mu \times N_\nu)`$ be the unnormalized area-form density and $`\mathcal{F} = N^*\Omega/(4\pi)`$ (componentwise $`\mathcal{F}_{\mu\nu} = F_{\mu\nu}/(4\pi)`$) be the normalized pullback area two-form of $`N : \mathbb{R}^{1,3} \to S^2`$:*
1. *(Slow-limit oriented area integral.) Under the prepared slow-time collision limit of Theorem 2.1(3), the rotational contribution $`a\partial_z(e \cdot n)`$ integrates to zero after subtraction with matching ends, leaving the determinant memory*

```math
\frac{1}{4\pi}\iint [\langle F_{tz}\rangle]\,dt\,dz = \iint [\langle\mathcal{F}_{tz}\rangle]\,dt\,dz \longrightarrow -2\det(d_F, d_G).
```

   *Unlike the dipole moment (Theorem 2.1(3)), this integral is invariant under $`a \mapsto -a`$ and changes sign under exchanging the two inputs; a single-period pair along the same axis produces pure charge-dipole memory, while a perpendicular single-period pair produces pure oriented-area memory at leading order.*
2. *(Exact closed-torus topological identity and open-rectangle collar control.) On any continuous history defined on $`T^2_x \times T^2_{\xi,\eta}`$ (requiring actual closure of opposite boundaries, not an arbitrary open run), $`\mathcal{F} \wedge \mathcal{F} = 0`$ implies identically for integer degrees $`d_{ij} = \int_{ij}\mathcal{F}`$*

```math
d_{12}\,d_{34} = d_{13}\,d_{24} - d_{14}\,d_{23}.
```

   *For $`d_{12} = 2`$ and boundary paths homotopic to integer lattice shifts $`p, r \in \mathbb{Z}^2`$, $`(d_{13}, d_{23})^{\mathsf{T}} = 2(-p_2, p_1)^{\mathsf{T}}`$ and $`(d_{14}, d_{24})^{\mathsf{T}} = 2(-r_2, r_1)^{\mathsf{T}}`$, giving $`d_{34} = 2\det(p, r)`$ (sign reversed in $`(t, z)`$ orientation), completely robust against arbitrary interior symmetry breaking or deformation. On an open rectangle, two smooth histories with $`d_{12} \neq 0`$ whose values across the entire transverse torus stay within geodesic distance $`\delta < \pi/2`$ along the rectangle boundary differ in integrated area by **exactly** the signed collar area (vanishing identically on matching boundaries with zero integer ambiguity, and bounded by $`C\delta`$ times the sum of boundary trace lengths at each $`x`$; the common rotation can be removed before applying the bound).*
3. *(Exact open-contour Hodge-Fourier decomposition and pure-boundary counterexample.) On any smooth transversely periodic history with $`d = d_{12} \neq 0`$ (valid with dispersion and full nonlinearity, without waiting for time closure), write $`\mathcal{F} = \overline{\mathcal{F}} + d_{\mathrm{ext}} A`$ with zero-mean transverse primitive $`A_k = \iota_k\mathcal{F}_k/(i\lvert k\rvert^2)`$ ($`k \neq 0`$) and transverse averages $`\overline{\mathcal{F}} = d\,dx_1 \wedge dx_2 + dx_1 \wedge h_1 + dx_2 \wedge h_2 + H`$, where $`h_i`$ are closed forms on the base. On a lift (or on a domain where they are exact), write $`h_1 = -d\,d_{\mathrm{ext}} U^2_{\mathrm{geom}}`$, $`h_2 = d\,d_{\mathrm{ext}} U^1_{\mathrm{geom}}`$. Averaging $`\mathcal{F} \wedge \mathcal{F} = 0`$ over $`T^2`$ yields identically*

```math
H = d\,d_{\mathrm{ext}} U^1_{\mathrm{geom}} \wedge d_{\mathrm{ext}} U^2_{\mathrm{geom}} - \frac{1}{2 d}\,d_{\mathrm{ext}} C, \qquad C = \int_{T^2} A \wedge (\mathcal{F} - \overline{\mathcal{F}}).
```

   *In particular, a nonzero open-domain area integral does NOT prove crossing of two displacements: for the explicit admissible latitude-flow data $`n = R_Y(r t) m_z`$ ($`y = e \cdot m_z`$, $`y_z = 1 - y^2`$, $`D = (1 + j_z + 1 - y^2)(1 + j_z - (a + r)^2(1 - y^2)) > 0`$ for $`\lvert a + r\rvert < 1`$), inversion symmetry forces $`h_1 = h_2 = 0`$ identically while the contour term in the co-rotating frame gives exact nonzero $`\int_{z_1}^{z_2} H_{tz}\,dz = (C_t(z_2) - C_t(z_1))/(2 d) = r(\langle y\rangle(z_2) - \langle y\rangle(z_1))/(4\pi)`$ (counterexample for arbitrary open records and admissible slice data, not claimed as a time-evolved PDE solution).*

### Tier II — Primary-Verified Data Tables (Package 226)

#### Table 1. Package 226: Free Square-Cell Constants (`geometry.json` `cell`), Oriented Area-Form Collision Integrals (`geometry.json` `area`, $`n = 24, 48, 72`$), and Open-Contour Pure-Boundary Test (`edge.json`, $`r = \pm 0.12`$)

| Certificate / Grid (`packet_226/raw/`) | Parameters / Shifts $`(p, r_{\mathrm{sh}}, b)`$ or Rate $`r`$ | Invariants / Seam & Chord or Max $`\lvert h\rvert`$ | Relaxed vs. Frozen / Jet vs. Faces or $`D_{\min}`$ | Conformal Stiffness / Lower Test or Area vs. Contour |
|---|---|---|---|---|
| `geometry.json` `cell` ($`n = 24`$) | $`L = 1`$, $`\beta \downarrow 0`$, $`a \downarrow 0`$ | $`I = 0.791199822`$, $`2I = 1.582399644`$ | frozen `0.724141753`, $`I/J = 0.031480841`$ | lower $`2 C_0/I = 0.080859335`$, $`C_Y/\beta = 3871.135848`$ |
| `geometry.json` `cell` ($`n = 48`$) | $`L = 1`$, $`\beta \downarrow 0`$, $`a \downarrow 0`$ | $`I = 0.791199822`$, $`2I = 1.582399644`$ | frozen `0.724457010`, $`I/J = 0.031480841`$ | lower $`2 C_0/I = 0.080460735`$, $`C_Y/\beta = 3871.135848`$ |
| `geometry.json` `cell` ($`n = 72`$) | $`L = 1`$, $`\beta \downarrow 0`$, $`a \downarrow 0`$ | $`I = 0.791199822`$, $`2I = 1.582399644`$ | frozen `0.724457874`, $`I/J = 0.031480841`$ | lower $`2 C_0/I = 0.080459644`$, $`C_Y/\beta = 3871.135848`$ |
| `geometry.json` `cell` ($`n = 96`$) | $`L = 1`$, $`\beta \downarrow 0`$, $`a \downarrow 0`$ | $`I = 0.791199822`$, $`2I = 1.582399644`$ | frozen `0.724457877`, $`I/J = 0.031480841`$ | lower $`2 C_0/I = 0.080459640`$, $`C_Y/\beta = 3871.135848`$ |
| `geometry.json` `area` ($`n = 72`$, closed) | $`(1, 0), (0, 1), b = 0`$ | seam `0`, chord `0.145428` | jet `-2`, faces `-2` | exact $`-2\det(p, r) = -2`$ |
| `geometry.json` `area` ($`n = 72`$, deformed) | $`(1, 0), (0, 1), b = 0.36`$ | seam `0`, chord `0.172109` | jet `-2`, faces `-2` | interior-deformation invariant |
| `geometry.json` `area` ($`n = 72`$, swapped) | $`(0, 1), (1, 0), b = 0.36`$ | seam `0`, chord `0.172109` | jet `+2`, faces `+2` | exchange flips sign |
| `geometry.json` `area` ($`n = 72`$, reversed) | $`(-1, 0), (0, 1), b = 0.36`$ | seam `0`, chord `0.172295` | jet `+2`, faces `+2` | single-input flip reverses sign |
| `geometry.json` `area` ($`n = 72`$, parallel) | $`(1, 0), (1, 0), b = 0.36`$ | seam `1.180e-15`, chord `0.209719` | jet `-1.396e-17`, faces `3.534e-17` | collinear shifts give zero area |
| `geometry.json` `area` ($`n = 72`$, non-closed) | $`(0.5, 0), (0, 1), b = 0`$ | seam `1.998230`, chord `1.999528` | jet `-1`, faces `-6.220e-15` | negative control: open half-shift fails seam |
| `edge.json` ($`n = 24, l = 8`$) | $`r = -0.12 / +0.12`$ | max $`\lvert h\rvert = 9.348\mathrm{e}{-18} / 9.348\mathrm{e}{-18}`$ | $`D_{\min} = 1.95180821 / 1.90657670`$ | area `-0.002997055 / +0.002997055`, contour `-0.002997055 / +0.002997055` |
| `edge.json` ($`n = 48, l = 16`$) | $`r = -0.12 / +0.12`$ | max $`\lvert h\rvert = 8.162\mathrm{e}{-18} / 8.162\mathrm{e}{-18}`$ | $`D_{\min} = 1.95180821 / 1.90657670`$ | area `-0.002997055 / +0.002997055`, contour `-0.002997055 / +0.002997055` |
| `edge.json` ($`n = 72, l = 16`$) | $`r = -0.12 / +0.12`$ | max $`\lvert h\rvert = 2.741\mathrm{e}{-18} / 2.741\mathrm{e}{-18}`$ | $`D_{\min} = 1.95180821 / 1.90657670`$ | area `-0.002997055 / +0.002997055`, contour `-0.002997055 / +0.002997055` |

#### Table 2. Package 226: Acoustic-Memory Moments, Energy Norms, and Zero-Step Second Moments per Unit Coupling (`sound.json`, $`n = 64, 128, 256`$)

| Grid $`n`$ (`packet_226/raw/sound.json`) | Speed Ratio $`u/c`$ | Max $`\lvert Q\rvert`$ Across All 8 Tags | Left / Right Dipole Moment $`\int y q_\sigma\,dy`$ | Right Energy Norm $`\int q_+^2\,dy`$ | Zero-Step Left / Right Second Moment $`\int y^2 q_\sigma\,dy`$ |
|---|---|---|---|---|---|
| `64` | `0.5` | `2.652e-17` | `-0.125000 / +0.125000` | `0.010994975` | `+0.062500000 / -0.187500000` |
| `64` | `0.9` | `9.344e-18` | `-0.225000 / +0.225000` | `0.023365600` | `+0.022500000 / -0.427500000` |
| `64` | `0.999` | `4.894e-17` | `-0.249750 / +0.249750` | `0.024921395` | `+0.000249750 / -0.499250250` |
| `64` | `1.0` | `3.904e-17` | `-0.250000 / +0.250000` | `0.024933893` | `0.000000000 / -0.500000000` |
| `128` | `0.5` | `1.594e-17` | `-0.125000 / +0.125000` | `0.010994975` | `+0.062500000 / -0.187500000` |
| `128` | `0.9` | `1.615e-17` | `-0.225000 / +0.225000` | `0.023365600` | `+0.022500000 / -0.427500000` |
| `128` | `0.999` | `3.315e-17` | `-0.249750 / +0.249750` | `0.024921395` | `+0.000249750 / -0.499250250` |
| `128` | `1.0` | `5.004e-17` | `-0.250000 / +0.250000` | `0.024933893` | `0.000000000 / -0.500000000` |
| `256` | `0.5` | `4.524e-17` | `-0.125000 / +0.125000` | `0.010994975` | `+0.062500000 / -0.187500000` |
| `256` | `0.9` | `1.025e-17` | `-0.225000 / +0.225000` | `0.023365600` | `+0.022500000 / -0.427500000` |
| `256` | `0.999` | `5.260e-17` | `-0.249750 / +0.249750` | `0.024921395` | `+0.000249750 / -0.499250250` |
| `256` | `1.0` | `6.694e-17` | `-0.250000 / +0.250000` | `0.024933893` | `0.000000000 / -0.500000000` |

---

<a id="p227"></a>
## 3. Finite-Work Returning Phases, Area-Monotonic Phase Ratio, Long-Time PDE Control, and Unilateral Collision Pulses (Package 227)

### Tier I — Exact Continuum Results

**Theorem 3.1 (Finite-Work Four-Stripe Balance, Area-Independent Twist Derivative, Exact Fourth Moment & Affine Compliance, Strict Ratio Monotonicity, and Rational Closure Arithmetic).**
*Consider the degree-two square-torus column on a fixed transverse square of area $`S = l^2`$ (a fixed geometric data parameter, not a dynamical metric) with open $`z`$-axis and background-subtracted budgets per unit area (multiplying by $`S`$ for total budgets), inside the dynamically preserved diagonal half-shift sector of Theorem 2.1. In this section the charge and axial-current budgets are excesses per unit transverse area relative to the rotating column: $`q_{\mathrm{exc}}(t,z) = \langle (e\times N)\cdot\Pi\rangle - q_0`$ and $`j_{\mathrm{exc}}(t,z) = \langle j^z\rangle-\langle j^z\rangle_{\mathrm{col}}`$ (the column has $`\langle j^z\rangle_{\mathrm{col}}=0`$). The integrated neutral condition refers to this excess charge.*
1. *(Finite-work scaling and forced four-stripe integral table.) Set $`\delta = \sqrt{\varepsilon}`$, $`T = \delta^2 t`$, $`Z = \delta^2 z`$, $`U = \delta^{-1}(F(Z - cT) + H(Z + cT))`$, $`f = F', g = H'`$ smooth and compactly supported with input intensities $`X_+ = \int\lvert f\rvert^2`$, $`X_- = \int\lvert g\rvert^2`$ (not separately conserved laws), $`\Sigma = X_+ + X_-`$, $`\Delta = X_+ - X_-`$, and $`\theta = \phi(T, Z) + o(1)`$, $`L = \phi_Z`$, $`(q_*, j_*) = \lim_{\delta\downarrow0}(q_{\mathrm{exc}}, j_{\mathrm{exc}})/\delta^2`$. With $`R = (c^2 A' - B')/2 = -A c c'`$, $`D_1 = c(A - B)/a`$, and $`\mathcal{C} = c^2 A' + B'`$, the leading slow system is*

```math
q_* = \chi\phi_T + R\bigl(\lvert f\rvert^2 + \lvert g\rvert^2\bigr) - \mathcal{C} f \cdot g, \qquad j_* = -\chi u^2 L + D_1\bigl(\lvert f\rvert^2 - \lvert g\rvert^2\bigr), \qquad \partial_T q_* + \partial_Z j_* = 0, \quad L_T = \partial_Z\phi_T.
```

   *For a neutral zero-step start ($`\int L = 0`$, $`\int q_* = 0`$), after full separation at sufficiently large fixed $`T`$, the two fast-stripe slopes/charges ($`\pm c`$) and two free acoustic-stripe integrals ($`\pm u`$, where $`q_* = -\sigma\chi u L`$) are **uniquely determined** by*

```math
L_c = \frac{c R - D_1}{\chi(c^2 - u^2)}, \qquad Q_c = \frac{c D_1 - u^2 R}{c^2 - u^2} = R - \chi c L_c, \qquad D_s = \frac{Q_c}{\chi u}, \qquad \rho = \frac{L_c}{D_s},
```

   *giving left-to-right turns $`\int L\,dZ`$ equal to $`-L_c X_-`$, $`-(D_s\Sigma + L_c\Delta)/2`$, $`(D_s\Sigma - L_c\Delta)/2`$, $`L_c X_+`$ and charges $`\int q_*\,dZ`$ equal to $`Q_c X_-`$, $`-(Q_c\Sigma + \chi u L_c\Delta)/2`$, $`-(Q_c\Sigma - \chi u L_c\Delta)/2`$, $`Q_c X_+`$ on stripes $`-c, -u, +u, +c`$ respectively. Subtracting the two single-wave runs plus background leaves **zero** net turn and **zero** net charge on every whole stripe (all finite whole-stripe steps arise from $`X_\pm`$, not from the cross-term). Leading budgets per area are $`\delta^{-2}\Delta\mathcal{W} = B(\lvert f\rvert^2 + \lvert g\rvert^2)`$, $`\delta^{-2}\Delta E = B(\lvert f\rvert^2 + \lvert g\rvert^2) + a q_*`$, and $`\delta^{-2}\Delta P_z = A c(\lvert f\rvert^2 - \lvert g\rvert^2) - q_0 L`$ (total reduced work $`S B\Sigma`$, total lab energy $`S B\Sigma`$, total axial momentum $`S A c\Delta`$; pure acoustic stripes have zero leading reduced work — subleading $`\delta^2\chi u^2\int L^2\,dZ`$ — yet carry finite $`\Delta E = a q_*`$, $`\Delta P_z = \sigma u a q_*`$ of both signs). At $`P_z = 0`$ ($`X_+ = X_-`$), total charge on each half-line vanishes while the fast and slow stripes inside the same half carry **opposite charge signs** and, whenever $`\rho = L_c/D_s > 0`$ (e.g., on $`S \in [1/4, 1]`$ in part 2), the **same phase-turn sign**.*
2. *(Exact twist derivative $`p_* = J P`$, fourth moment $`\langle r^4\rangle = 1/9`$, affine compliance $`C(S) = C_* + 2 S b_2`$, and strict ratio monotonicity.) At $`\beta = 0`$, the fourth-order expansion requires $`G_X(0) = C + P`$ where $`I(p) = I + P\lvert p\rvert^2 + O(\lvert p\rvert^4)`$ is evaluated along the exact covariantly holomorphic twisted theta-section family $`e^{\pm 4\pi i(\Im d_0)z/S} s_\pm((z \pm d_0)/l)`$ ($`d_0 = (p_2 - i p_1)/J`$, $`J = 8\pi/S`$, justified in the normal-reduction slice because the conformal parameter is $`O(\lvert p\rvert^2)`$ by inversion while $`\partial I/\partial(\text{conformal}) = 0`$ by pole exchange). Setting $`H(F) = \mathrm{sech}^2 F`$, $`y = \tanh F`$, $`V(y) = \frac{3}{2} y^4 - y^2`$, and $`\Delta L = j - J`$ (where $`j = j_1/S`$ is the Jacobian of $`m_0`$ on the area-$`S`$ square, with $`j_1`$ its unit-square Jacobian) yields the **area-independent** identity*

```math
p_* = J P = \frac{1}{4}\left[\frac{7}{15} - 2\langle V(y)\rangle + \frac{1}{J}\bigl\langle H''(F)\lvert\nabla L\rvert^2\bigr\rangle\right], \qquad H''(F) = (1 - y^2)(6 y^2 - 2).
```

   *On the unit square, theta-series separation $`r = e \cdot m_0 = \pm f(x) f(y)`$ with $`f'^2 = b_0(1 - f^4)`$ proves exact $`\langle f^4\rangle = 1/3`$ and **exact $`\langle r^4\rangle = 1/9`$**, while the normal-relaxation variational problem for $`C`$ (including the non-holomorphic variation of $`\sqrt{\det C_x}\,C_x^{-1}`$) yields the exact affine law*

```math
C(S) = C_* + 2 S b_2, \qquad C_* = \frac{5}{6} - 3 a_2 - \frac{1}{2} a_2^2 > 0, \qquad b_2 = \left\langle\frac{\lvert B_*\rvert^2}{j_1}\right\rangle > 0, \qquad \widehat{B}_*(k) = \frac{(k_1 + i k_2)^2}{2\lvert k\rvert^2}\,\widehat{r^2}(k) \quad (k \neq 0),
```

   *with $`a_2 = \langle r^2\rangle`$, so $`Y(J) = J C(S) = J C_* + 16\pi b_2`$ is strictly linear and increasing in $`J`$. Consequently, taking leading coefficients as $`a \to 0`$ and then $`\beta \downarrow 0`$ (uniformly with first $`J`$-derivative on any compact subset of $`J \ge 8\pi`$ where $`D_0 = 2 C/I - I/J > 0`$, NOT uniformly in $`J \to \infty`$ at a single fixed $`\beta`$),*

```math
\frac{L_c}{a} \longrightarrow \frac{Y + p_* - I^2}{2 Y - I^2}, \qquad \frac{Q_c}{a} \longrightarrow I\,\frac{Y - p_*}{2 Y - I^2}, \qquad \rho = \frac{\chi u L_c}{Q_c} \longrightarrow \rho_0(J) = 1 - \frac{I^2 - 2 p_*}{Y(J) - p_*}.
```

   *Certified finite rational bounds (Machin $`\pi`$ enclosures plus degree-12 Legendre series and Parseval/branch-disk bounds) prove $`0.208 < a_2 < 0.210`$, $`b_2 < 0.031`$, $`0.100 < p_* < 0.151`$, $`0.181 < C_* < 0.188`$, and*

```math
0 < \rho_0(8\pi) < 0.95 < \frac{49}{51} < 0.975 < \rho_0(32\pi) < 1.
```

   *Hence for sufficiently small $`\beta > 0`$ and then sufficiently small $`0 < \lvert a\rvert`$ on $`S \in [1/4, 1]`$, $`\rho`$ is strictly decreasing in $`S`$ (strictly increasing in $`J`$), attains both rational and irrational values even in any one-sided neighborhood of $`S = 1`$, and hits `49/51` uniquely (leading root $`S_0 = 0.487003668802`$; no PDE mechanism selects any particular fraction).*
3. *(Four-stripe closure arithmetic, minimal reduced work, and relative twist class.) With zero displacement steps and $`a > 0`$, $`S \in [1/4, 1]`$, $`w_\pm = D_s X_\pm/(2\pi) \ge 0`$, the four stripe turn numbers are $`\rho w_+, -\rho w_-, [(1 - \rho) w_+ + (1 + \rho) w_-]/2, -[(1 + \rho) w_+ + (1 - \rho) w_-]/2`$. Returning the exact comoving texture across **every** non-empty stripe requires $`w_+ + w_- \in \mathbb{Z}`$ and $`\rho(w_+ + w_-) \in \mathbb{Z}`$, hence **rational $`\rho = m/n`$** (in lowest terms, $`0 < m < n`$; even half-period shifts $`\Delta\theta = \pi k`$, $`p/l \in \mathbb{Z}^2 + k(1, 1)/2`$ still require rational $`\rho`$, whereas closing only each **half-line** as a whole requires merely $`(1 + \rho) w \in \mathbb{Z}`$, achievable at any $`\rho`$). At $`P_z = 0`$ ($`w_+ = w_- = w`$) with zero $`U`$-steps, all four stripes close iff $`w = n j`$ ($`j \in \mathbb{Z}`$), giving minimal limiting total reduced work*

```math
\mathcal{W}_{\min} = \frac{4\pi S B n}{\lvert D_s\rvert}
```

   *(scaling as $`n/\lvert a\rvert`$ at small $`a`$; replacing $`n`$ by $`1`$ closes only the acoustic pair; not a global bound for states with an initial phase step). For a pure $`2\pi n`$ axial phase turn, the relative twist class modulo 4 is $`2 n \bmod 4`$ (so every stripe of the `49/51` quartet has class $`2 \bmod 4`$, total class $`0`$; individual integers `49, 51` are not separately topologically protected, and stretching a single phase loop to length $`L`$ lowers its reduced work to $`O(1/L)`$).*

**Theorem 3.2 (Long-Time $`O(\delta^{-2})`$ PDE Control, Finite-$`\delta`$ Angle Tuning, and Exact Unilateral Collision Cancellation with Sharp Work Infimum).**
1. *(Rigorous $`O(\delta^{-2})`$ PDE control via improved variable-coefficient energy.) Fix a compact interval of $`S`$ and fixed $`(\beta, a)`$ with the Theorem 2.1 gap. For any smooth compact primitives $`F, H`$ and any fixed finite $`T_f > 0`$ (chosen before $`\delta`$, large enough for stripe separation $`\sim (c - u)^{-1}`$), constructing an 8th-order asymptotic profile $`s_* = \sum_{i=1}^8 \delta^{i-2} s_i(T, Z)`$, $`h_* = \sum_{i=1}^8 \delta^i h_i(T, Z, x)`$ plus a one-time $`O(\delta^9)`$ velocity correction $`N_t \mapsto N_t + \lambda(z) e \times N`$ produces exact neutral zero-phase Cauchy data ($`\theta(0, z) = 0, q_{\mathrm{exc}}(0, z) = 0`$ for every $`z`$) with uniform residuals $`O(\delta^9)`$ in $`h`$ and $`O(\delta^{11})`$ in $`s`$. Keeping the full variable-coefficient Hessian of the exact solution on $`D^\gamma(\Delta h, \Delta s)`$ ($`D = (\partial_t, \partial_z)`$, $`\lvert\gamma\rvert \le m`$, $`m \ge 7`$) removes the naive $`O(\delta)`$ undifferentiated deformation factor (which would grow as $`\exp(C/\delta)`$) and gives*

```math
X \le C\bigl(Y + \delta^8\bigr), \qquad \dot{Y} \le C\delta^3 X + C\delta^8 \implies X = O(\delta^6), \quad \lVert\Delta s\rVert_\infty = O(\delta^4) \quad \text{on } 0 \le t \le T_f/\delta^2,
```

   *preserving $`D > 0`$, $`O(\delta)`$ budget/turn accuracy, and uniform $`O(\delta)`$ convergence of $`(N, \Pi)`$ to the plateau-rotated background in every gap. For even $`F`$ and $`H = -F`$, joint inversion $`(x, z) \mapsto (-x, -z)`$ enforces exact $`P = 0`$, and the prepared data have exactly zero total excess charge. Varying $`(S, w)`$ near a commensurate witness, nondegenerate Jacobian of $`(\rho w, w)`$ and degree homotopy yield nearby finite-$`\delta`$ data with **exact** integer measured phase angles on fixed gap slices (without claiming exact return of all components of $`N, \Pi`$ at finite $`\delta`$, nor adjustment on a fixed background).*
2. *(Exact unilateral collision response and sharp work infimum.) Subtracting single-wave runs with $`r = (c + u)/(c - u) > 1`$, $`\lambda = (c + u)/(2 c)`$, $`s = y/\lambda`$, $`G(x) = \sqrt{r}\,g(-r x)`$, and $`K = \mathcal{C}/(2\chi\sqrt{c^2 - u^2})`$, the two outgoing mixed phase profiles obey*

```math
\Phi_+(\lambda s) = K\int_{\mathbb{R}} f(x) \cdot G(x - s)\,dx, \qquad \Phi_-(\lambda s) = \frac{K}{r}\int_{\mathbb{R}} f(x) \cdot G\bigl(x/r^2 - s/r\bigr)\,dx.
```

   *Single fixed linear polarizations cannot cancel $`\Phi_-`$ while keeping $`\Phi_+ \not\equiv 0`$. By contrast, for any smooth compact zero-mean scalar profiles $`F, G_0`$ and shift $`h \neq 0`$, the two-component offset*

```math
f(x) = \bigl(F(x),\, F(x - h)\bigr), \qquad G(x) = \bigl(G_0(x),\, -G_0(x - h/r^2)\bigr)
```

   *forces the limiting reverse mixed phase $`\Phi_-(y) \equiv 0`$ **identically for all $`y \in \mathbb{R}`$** while $`\Phi_+(\lambda s)/K = C(s) - C(s - D)`$ ($`C(s) = \int F(x) G_0(x - s)\,dx`$, $`D = h(1 - r^{-2})`$); note that the single-wave acoustic pulses remain in both channels (zero in the reverse channel applies strictly to the limiting mixed phase; at finite $`\delta`$, after subtracting the single-wave runs, the reverse signal is $`o(1)`$). With two opposite lobes ($`D = 6`$, centers $`\pm 3`$, radii `1` and `1.5`, flat top radius `1.25`, lobe integral $`L`$), $`\Phi_+/K`$ exhibits four isolated plateaus $`(-1, +3, -3, +1) L`$ separated by exact zeros; upon scaling the amplitude so that $`\lvert K\rvert L = 2\pi`$ (or any odd multiple of $`2\pi`$), this creates 8 closed edges (each of relative twist class $`2 \bmod 4`$) even at **irrational** $`\rho`$. For any required mixed-phase height $`\Theta > 0`$, the infimum of total reduced work is*

```math
\inf\mathcal{W} = \frac{2 S B \Theta}{\lvert K\rvert},
```

   ***identical** with or without exact reverse-channel suppression (and even with a nonzero plateau interval), strictly **unattained** under exact unilateral vanishing (if $`G`$ were a shifted multiple of $`f`$, the $`2n`$-th moment of $`\Phi_-`$ at the first nonvanishing moment order $`n`$ of $`f`$ would be strictly nonzero), and approached via **even**-$`M`$ alternating trains with Cauchy ratio $`\frac{2 M - 1}{2 M}\frac{L}{\sqrt{M_1 M_2}} \to 1`$ (taking the slow limit $`\delta \downarrow 0`$ for each fixed even $`M`$, with non-uniform separation times; exact $`P = 0`$ is achieved on each fixed smooth run by degree-theoretic initial adjustment $`b = O(\delta^2), d = O(\delta)`$).*

### Tier II — Primary-Verified Data Tables (Package 227)

#### Table 3. Package 227: Square-Cell Fourth Moment, Twist Derivative $`J P`$, Affine Compliance $`C_*, b_2`$, and Small-Parameter Phase Ratio $`\rho_0(S)`$ (`cell.json`, `rays.json`)

| Certificate / Grid or Area (`packet_227/raw/`) | Degree / Moments $`(\langle r^2\rangle, \langle r^4\rangle)`$ or Area $`S`$ | Twist Derivative $`J P`$ (Formula / Direct / Richardson) or $`J C`$ | Compliance $`(C_*, b_2)`$ or $`C(S)`$ | Adjoint Residual or $`(L_c/a, Q_c/a, \rho_0)`$ |
|---|---|---|---|---|
| `cell.json` ($`n = 24`$) | deg `2.000000000`, `0.208800178`, `0.111111111` | `0.127444799` / `0.127444799` / `0.127444799` | $`C_* = 0.185134042`$, $`b_2 = 0.0007260806`$ | adj err `1.464e-11` |
| `cell.json` ($`n = 48`$) | deg `2.000000000`, `0.208800178`, `0.111111111` | `0.127444799` / `0.127444799` / `0.127444799` | $`C_* = 0.185134042`$, $`b_2 = 0.0007260806`$ | adj err `0.000e+00` |
| `cell.json` ($`n = 72`$) | deg `2.000000000`, `0.208800178`, `0.111111111` | `0.127444799` / `0.127444799` / `0.127444799` | $`C_* = 0.185134042`$, $`b_2 = 0.0007260806`$ | adj err `1.665e-16` |
| `cell.json` ($`n = 96`$) | deg `2.000000000`, `0.208800178`, `0.111111111` | `0.127444799` / `0.127444799` / `0.127444799` | $`C_* = 0.185134042`$, $`b_2 = 0.0007260806`$ | adj err `0.000e+00` |
| `cell.json` ($`n = 96`$, $`S = 1`$) | $`S = 1.0`$ | $`J C = 4.68942277`$ | $`C(1) = 0.186586204`$ | `0.478800755`, `0.412372750`, $`\rho_0 = 0.918652049`$ |
| `cell.json` ($`n = 96`$, $`S = 0.5`$) | $`S = 0.5`$ | $`J C = 9.34234875`$ | $`C(0.5) = 0.185860123`$ | `0.489724965`, `0.403729517`, $`\rho_0 = 0.959727463`$ |
| `cell.json` ($`n = 96`$, $`S = 0.25`$) | $`S = 0.25`$ | $`J C = 18.64820071`$ | $`C(0.25) = 0.185497083`$ | `0.494939958`, `0.399603415`, $`\rho_0 = 0.979962613`$ |
| `rays.json` (`49/51` root) | $`S_0 = 0.487003668802`$ | target $`\rho = 49/51`$ | profile norm `3.810886635` | unique root on $`S \in [1/4, 1]`$ |

#### Table 4. Package 227: Signed Four-Stripe Phase-Closure Budgets, Cross-Term Energy Refinement (`rays.json`), and Unilateral Right-Plateau vs. Left-Cancellation Controls (`side.json`)

| Certificate / Tag (`packet_227/raw/`) | Grid $`n`$ / Params | Stripe Turns or Right Plateaus | Stripe Charges or Left Cancel / Old Probe | Closure / Cross $`\int q_\times^2`$ (Grid vs. Gauss) / Deriv Err or Broken Edge / Cauchy Ratio |
|---|---|---|---|---|
| `rays.json` (`both`, $`n = 128`$) | $`u/c = 0.9`$, start `0` | `(-49, -51, +51, +49)` | `(+51, -51, -51, +51)` | cl `2.842e-14`, $`\int q_\times^2`$: `0.276583735` vs. `0.276522704`, err `0.111464`, fine `2.671e-08` |
| `rays.json` (`both`, $`n = 128`$) | $`u/c = 0.9`$, start `2` | `(-49, -51, +51, +49)` | `(+51, -51, -51, +51)` | cl `2.842e-14`, $`\int q_\times^2`$: `0.015135894` vs. `0.015135894`, err `0.111464`, fine `2.671e-08` |
| `rays.json` (`both`, $`n = 128`$) | $`u/c = 0.999`$, start `0` | `(-49, -51, +51, +49)` | `(+51, -51, -51, +51)` | cl `2.842e-14`, $`\int q_\times^2`$: `0.273337475` vs. `0.273265557`, err `0.129784`, fine `3.107e-08` |
| `rays.json` (`both`, $`n = 128`$) | $`u/c = 0.999`$, start `2` | `(-49, -51, +51, +49)` | `(+51, -51, -51, +51)` | cl `2.842e-14`, $`\int q_\times^2`$: `1.458e-06` vs. `1.458e-06`, err `0.129784`, fine `3.107e-08` |
| `rays.json` (`one`, $`n = 128`$) | $`u/c = 0.9`$, start `0` | `(0, -50, +1, +49)` | `(0, -50, -1, +51)` | cl `2.842e-14`, single-input closed quartet (zero cross-term `0`) |
| `rays.json` (`offset`, $`n = 128`$) | $`u/c = 0.9`$, start `0` | `(-49.24020, -51.25, +51.25, +49.24020)` | `(+51.25, -51.25, -51.25, +51.25)` | cl `0.250000` (negative control: intensity offset breaks closure) |
| `rays.json` (`area`, $`n = 128`$) | $`u/c = 0.9`$, start `0` | `(-46.85125, -51, +51, +46.85125)` | `(+51, -51, -51, +51)` | cl `0.148746` (negative control: $`S = 1`$ breaks closure) |
| `rays.json` (`both`, $`n = 32 / 64`$) | $`u/c = 0.9`$, start `0` | `(-49, -51, +51, +49)` | `(+51, -51, -51, +51)` | $`\int q_\times^2`$: `0.277503467 / 0.276767040`, err `1.726618 / 0.443068`, fine `4.251e-07 / 1.065e-07` |
| `side.json` ($`n = 32`$, $`r = 3`$) | $`M = 2`$ lobes, $`L = 1.75`$ | `(-1.75, +5.25, -5.25, +1.75)` | cancel `1.554e-15`, old `1.013064` | broken edge `1.01306359`, Cauchy ratio `0.611782257` |
| `side.json` ($`n = 32`$, $`r = 19`$) | $`M = 2`$ lobes, $`L = 1.75`$ | `(-1.75, +5.25, -5.25, +1.75)` | cancel `1.087e-08`, old `0.000000` | broken edge `0.22767482`, Cauchy ratio `0.611782257` |
| `side.json` ($`n = 64`$, $`r = 3`$) | $`M = 2`$ lobes, $`L = 1.75`$ | `(-1.75, +5.25, -5.25, +1.75)` | cancel `1.554e-15`, old `1.013063` | broken edge `1.01306327`, Cauchy ratio `0.611786152` |
| `side.json` ($`n = 64`$, $`r = 19`$) | $`M = 2`$ lobes, $`L = 1.75`$ | `(-1.75, +5.25, -5.25, +1.75)` | cancel `4.959e-11`, old `0.000000` | broken edge `0.22767482`, Cauchy ratio `0.611786152` |
| `side.json` ($`n = 128`$, $`r = 3`$) | $`M = 2`$ lobes, $`L = 1.75`$ | `(-1.75, +5.25, -5.25, +1.75)` | cancel `1.554e-15`, old `1.013063` | broken edge `1.01306328`, Cauchy ratio `0.611786088` |
| `side.json` ($`n = 128`$, $`r = 19`$) | $`M = 2`$ lobes, $`L = 1.75`$ | `(-1.75, +5.25, -5.25, +1.75)` | cancel `3.950e-13`, old `0.000000` | broken edge `0.22767482`, Cauchy ratio `0.611786088` |

---

<a id="p228"></a>
## 4. Free-Boundary Return Cost, Co-Rotating Equilibrium Obstructions, Thin-Return Neutrality Penalty, and Causal-Cone Transfer (Package 228)

### Tier I — Exact Continuum Results

**Theorem 4.1 (Pointwise Free-Boundary Work Decomposition, Weighted Flux Conservation, Two-Sided Prism Return-Cost Scaling, and Co-Rotating Equilibrium Obstructions).**
*Consider the unmodified action on $`\mathbb{R}^3`$ against a uniform equatorial rotation background at rate $`a`$ ($`b = 1 - a^2 = s^2 > 0`$, $`q_b = a(\gamma/s + 2\beta)`$, background-subtracted laboratory energy density $`\mathcal{E}_{\mathrm{sub}} = \Pi \cdot u + F_\alpha(D) - F_\alpha(b) - a q_b`$, comoving reduced work $`W = \mathcal{E}_{\mathrm{sub}} - a(q - q_b)`$ vanishing identically on the uniform rotating background, $`J_i = N \cdot (p_j \times p_k)`$, $`j = \lvert J\rvert`$, $`r = e \cdot N`$):*
1. *(Exact velocity minimization and pointwise optimal scalar weight.) Because the kinetic Hessian $`2 F' H - 4 F''(H u)(H u)^{\mathsf{T}}`$ is strictly positive on the convex ellipsoid $`D > 0`$, for any spatial map the pointwise minimum of $`W`$ over all velocities is achieved uniquely at co-rotation $`u = a K`$ ($`K = e \times N`$). Setting $`C = I - a^2 K K^{\mathsf{T}}`$, $`\sigma^2 = \det C = s^2 + a^2 r^2`$, $`T = \sum_i (\lvert p_i\rvert^2 - a^2 r_i^2)`$, $`D_a = \sigma^2 + T + j^2`$, $`V = F(\sigma^2) - F(b)`$, and $`l = \gamma + 2\beta\sigma`$, one has identically*

```math
W \ge W_a = V + l j + \beta j^2 + (T - 2\sigma j)\left(\beta + \frac{\gamma}{\sqrt{D_a} + \sigma + j}\right) \ge \Lambda(r)\,j, \qquad \Lambda(r) = l + 2\sqrt{\beta V}, \qquad \mathcal{A} = 2\pi\int_{-1}^1\Lambda(r)\,dr,
```

   *holding on every time slice of an arbitrary-velocity evolution (without assuming small velocity or restricting charge sign; $`\mathcal{A}/(4\pi) = 1 + \sqrt{\beta/2}\,\lvert a\rvert - \frac{2}{3}\beta a^2 + O(\lvert a\rvert^3)`$ at fixed $`\beta > 0`$ and small $`a`$, $`\mathcal{A} = 4\pi`$ at $`a = 0`$ or $`\beta = 0`$). For every smooth (and by approximation continuous) weight $`h : S^2 \to \mathbb{R}`$, $`\mathrm{div}(h(N) J) = 0`$, forcing the flux of $`h(N) J`$ across every full plane to vanish (a.e. in height for finite-$`W`$ maps on $`\mathbb{R}^3`$, everywhere for compact smooth data).*
2. *(Two-sided prism edge-cost scaling.) Let a smooth periodic map $`m`$ of degree $`d > 0`$ per period $`l_0`$ occupy the prism $`Q_R \times [-L/2, L/2]`$ ($`R = n l_0`$, $`j_0 = 4\pi d/l_0^2`$, $`j_h = d\int_{S^2} h\,dA/l_0^2`$) and match the uniform background outside the collar enlarged by $`0 < w \le R`$ in all directions (a geometry of data, not an imposed dynamical wall). The exterior work splits across disjoint side and end regions as*

```math
W_{\mathrm{side}} \ge L\max\left\{j_\Lambda R^2,\; j_l R^2 + \frac{\beta j_0^2 R^4}{4 w(R + w)}\right\}, \qquad W_{\mathrm{end}} \ge \max\left\{\frac{1}{2}\int_0^R\lvert\Phi_\Lambda(b)\rvert\,db,\; \frac{1}{2}\int_0^R\lvert\Phi_l(b)\rvert\,db + \frac{\beta}{8 w}\int_0^R\frac{\lvert\Phi_1(b)\rvert^2}{b}\,db\right\},
```

   *where $`\Phi_h(b) = \int_{Q_b} h(m) J_z\,dx_1 dx_2 = j_h b^2 + O(b)`$ gives at least $`j_\Lambda R^3/6 - O(R^2)`$ (plus $`\frac{\beta}{w}(j_0^2 R^4/32 - O(R^3))`$) per end cap even for a thin slab. Conversely, the explicit rank-one cutoff map $`N(x, z) = m(p + \eta(x, z)(x - p))`$ ($`m(p)`$ matching background, $`u = a K`$, zero Hopf index) avoids quadratic minor blowup at edges and matches the lower order up to constants (exact optimal constant undetermined):*

```math
\inf W_{\mathrm{edge}} \asymp (R^3 + R^2 L)\left(1 + \frac{\beta R}{w}\right) \qquad (0 < w \le R; \quad \text{and } \inf W_{\mathrm{edge}} \asymp R^3 + R^2 L \text{ on unconstrained } \mathbb{R}^3).
```

3. *(Co-rotating equilibrium obstructions: planar tension double-payment, weighted ring obstruction, pole necessity, and stress-trace concentration threshold.) On any smooth finite-$`W`$ co-rotating equilibrium $`N = R_e(a t) m(x)`$ on $`\mathbb{R}^3`$, the spatial stress tensor $`T_{ij} = 2 F'(D_a) p_i^{\mathsf{T}}\,\mathrm{adj}(C + \sum_k p_k p_k^{\mathsf{T}}) p_j - W_a\delta_{ij}`$ is divergence-free and integrable, forcing $`\int T_{ni}\,d^2x = 0`$ on every full plane and $`\int T_{ij}\,d^3x = 0`$. Along any unit direction $`n`$ ($`D_p = \det(C + \sum_{i\perp n} p_i p_i^{\mathsf{T}})`$, $`W_p = F(D_p) - F(b)`$), exact*

```math
W_a - T_{nn} = 2 W_p + \gamma\frac{(\sqrt{D_a} - \sqrt{D_p})^2}{\sqrt{D_a}}
```

   *forces any full planar cross-section containing a straight core ($`T_{zz} = -W_{\mathrm{in}}`$) to pay **both** the core tension and double the exterior return flux: $`\int_{\mathrm{side}} W_a \ge \int_{Q_R} W_{\mathrm{in}} + 2 j_\Lambda R^2`$. In particular, for any degree-2 periodic planar cell of area $`A`$ (e.g., hexagonal lattice cell $`A = \frac{\sqrt{3}}{2} L^2`$) with interior work density $`0 < w_{\mathrm{in}} \le w_{\mathrm{cap}}`$ (`cap`), the free-exterior lower bound per unit core area is*

```math
F_0 = \frac{2\mathcal{A}}{A} = \frac{8\pi}{A}\left(\gamma + 2\beta\int_0^1 \sigma(r)\,dr + 2\sqrt{\beta}\int_0^1 \sqrt{V(r)}\,dr\right), \qquad \frac{W_{\mathrm{ext}}}{W_{\mathrm{in}}} \ge \frac{F_0}{w_{\mathrm{cap}}} \text{ (free data)}, \qquad \frac{W_{\mathrm{ext}}}{W_{\mathrm{in}}} \ge 1 + \frac{2 F_0}{w_{\mathrm{cap}}} \text{ (stationary)},
```

   *where the factor $`2`$ plus the additive $`1`$ in the stationary bound reflect the exact tension-plus-double-flux payment $`\int_{\mathrm{side}} W_a \ge \int_{\mathrm{core}} W_{\mathrm{in}} + 2 F_0\,\mathrm{Area}(\mathrm{core})`$ (certified by rational chord/tangent integration in `compare.json`, Table 6). Closing the axis around any spatial axis in cylindrical coordinates ($`n = e_{\hat\varphi}`$, $`d\mu = d\varrho\,dz\,d\varphi`$, assuming finite $`\int W_a\,d\mu`$, **no** axial symmetry assumed) gives exact $`\int T_{\hat\varphi\hat\varphi}\,d\mu = 0`$ and $`\int W_a\,d\mu = 2\int W_p\,d\mu + \gamma\int\frac{(\sqrt{D_a} - \sqrt{D_p})^2}{\sqrt{D_a}}\,d\mu`$, forbidding every ring with $`\int W_p\,d\mu > 0`$ satisfying*

```math
F'(b)\int\lvert p_n\rvert^2\left(1 + \sum_{i\perp n}\lvert p_i\rvert^2\right)d\mu \le \int W_p\,d\mu
```

   *(ruling out, for example, a fixed compact meridional texture at sufficiently large radius when its angular and transverse coordinate derivatives stay bounded and its transverse work stays bounded below). Moreover, the co-rotating current $`\mathbf{j} = -2 F'(D_a)[(1 - r^2 + \lvert\nabla r\rvert^2)\nabla\varphi - (\nabla r \cdot \nabla\varphi)\nabla r]`$ is elliptic away from the poles, so the maximum principle proves every nontrivial smooth localized co-rotating equilibrium uniformly approaching a single equatorial background point must reach at least one pole. A nonzero-degree section reaches both poles and cannot have all components $`j^i`$ vanish identically on that section. Finally, the exact trace bound*

```math
\mathrm{tr}\,T_{ij} \le j\bigl(\beta j - \gamma - 2\beta s\bigr) - \gamma(\sigma - s) - 3\beta a^2 r^2
```

   *proves that **no** nontrivial smooth localized co-rotating equilibrium exists at $`\alpha = 0`$ (including static $`a = 0`$), and that for $`\alpha > 0`$ every nontrivial smooth localized co-rotating equilibrium **must** satisfy*

```math
\sup_{\mathbb{R}^3}\lvert J\rvert > \frac{1}{\alpha} + 2 s
```

   *(a necessary concentration threshold; it does not assert existence of equilibria above it).*

**Theorem 4.2 (Thin-Return Charging, Bounded-Volume Neutrality Infimum Gap vs. Distant-Ball Compensation, Exact Arbitrary-Velocity Stress Balance, and Causal-Cone Transfer).**
1. *(Thin-return charging and bounded-volume neutrality gap.) Fix $`a \neq 0, \beta > 0`$ and any transverse return collar of width $`w`$ around a degree-$`d n^2`$ core with $`r = 0`$ on the outer boundary ($`B_* = 2\pi d n^2`$, $`U = \int_{\mathrm{side}} W_a\,d^2x`$, $`G = \int_{\mathrm{side}}\lvert\nabla r\rvert^2\,d^2x`$). Weighted flux $`B_*`$ with weight $`\lvert r\rvert`$ and 1D Poincaré inequality on each collar sector yield*

```math
U G \ge \frac{\pi^2\beta B_*^2}{4 w^2}, \qquad \mathrm{sgn}(a)\Delta Q_{\mathrm{side}} \ge \frac{\pi^2\lvert a\rvert\beta^2 B_*^2}{2 w^2 U} - \lvert q_b\rvert A_w.
```

   *Hence every order-optimal thin co-rotating return ($`U = O(1/w)`$) accumulates excess charge of sign $`\mathrm{sgn}(a)`$ growing at least as $`1/w`$ (so neutrality on the outer strip in co-rotation forces $`U \gtrsim w^{-3}`$, or $`U \gtrsim w^{-2}`$ across the full finite section). Releasing **all** velocities inside the enlarged prism $`\Omega`$ (volume $`V`$, $`Z = \int_\Omega W_a`$, $`\mathscr{W} = \int_\Omega W`$), double Legendre bounds give $`W + a q \ge W_a + \beta a^2(1 - r^2 + \lvert\nabla r\rvert^2)`$, so at zero total axial excess inside $`\Omega`$,*

```math
\mathscr{W} \ge Z + \frac{\pi^2 a^2\beta^2 L^2 B_*^2}{4 w^2 Z} - a q_b V \implies \liminf_{w\downarrow 0}\, w(\nu_w - z_w) > 0, \qquad \nu_w - z_w \asymp \frac{1}{w},
```

   *where $`z_w = \inf Z`$ is the free infimum and $`\nu_w`$ is the zero-axial-excess infimum on the fixed collar $`\Omega`$ (matching $`O(1/w)`$ upper bound achieved by setting $`\Pi = \zeta(x) v \times N`$ inside the core, preserving exact $`P = 0`$ and all three excess-charge zeros for even $`m`$; vanishes at $`\beta = 0`$ or $`a = 0`$). Crucially, this is strictly a **bounded-volume** penalty: allowing a separate distant ball of arbitrarily large radius $`L_b`$ removes any finite axial or full-vector excess $`Q`$ at fixed $`a \neq 0`$ and exact $`P = 0`$ with additional work $`O(L_b^{-3}) \to 0`$ (so no global confinement gap exists in $`\mathbb{R}^3`$; zero-cost removal of arbitrary $`P`$ is not claimed).*
2. *(Arbitrary-velocity stress balance, energy dominance, and causal-cone transfer.) For arbitrary velocities $`u`$ and any unit direction $`n`$ ($`d = \det(I + \sum_{i\perp n} p_i p_i^{\mathsf{T}})`$, $`Z = \lvert u \wedge p_n\rvert^2`$), using the same background-subtracted laboratory energy $`\mathcal{E}_{\mathrm{sub}} = \Pi \cdot u + F_\alpha(D) - F_\alpha(b) - a q_b`$ of Theorem 4.1, one has the exact pointwise identity*

```math
\mathcal{E}_{\mathrm{sub}} - T_{nn} = 2\bigl[F_\alpha(d) - F_\alpha(1)\bigr] - \frac{\gamma(1 - s)^2}{s} + \gamma\frac{(\sqrt{D} - \sqrt{d})^2}{\sqrt{D}} + 2 F'_\alpha(D) Z
```

   *(including the essential negative constant $`-\gamma(1 - s)^2/s`$ that cancels identically with $`\gamma(s - 1)^2/s`$ on the uniform rotating background where $`D = s^2, d = 1, Z = 0, \mathcal{E}_{\mathrm{sub}} = T_{nn} = 0`$), radial momentum rate $`\frac{d}{dt}\int P \cdot e_{\hat\varrho}\,d^3x = \int T_{\hat\varphi\hat\varphi}\,d\mu`$, and absolute energy dominance $`\mathcal{E}_{\mathrm{abs}} = \gamma(\det M/\sqrt{D} - 1) + \beta(u^{\mathsf{T}} H u + \det M - 1) \ge \lvert P\rvert`$ (giving $`M_{\mathrm{bound}} = \int W\,d^3x + a\Delta Q + V[\gamma(1/s - 1) + \beta a^2]`$ while all activity stays within volume $`V`$). On $`D > 0`$, the two characteristic forms $`\lambda - r`$ and $`\lambda - (1 - \beta/F') r`$ are Lorentzian and enforce unit maximum propagation speed on smooth branches; consequently, embedding $`n \times n`$ periodic copies of Package 227 data inside a prism of margin $`R, L > T_f/\varepsilon`$ transfers the exact periodic evolution inside the past unit cone (requiring total work $`\gtrsim \varepsilon^{-3}`$ for this copy-embedding construction, without proving long-time smoothness of the transition collar).*

### Tier II — Primary-Verified Data Tables (Package 228)

#### Table 5. Package 228: 4×4 Spacetime-Jet Identity & Trace-Threshold Checks (`jets.json`), Unit-Square End-Cap Lower Bounds (`fold.json`), and Inter-Grid Convergence (`fold.json` vs. `refined.json`)

| Certificate / Sector (`packet_228/raw/`) | Parameter $`\alpha`$ or Grid $`n`$ | $`D`$ Range or Direct Distance / Relative $`W`$ Diff | Max $`\lvert D - D_2\rvert`$ & Co-Rot. $`\lvert P - a j\rvert`$ or Flow Integral / $`\Delta Q`$ Diff | Co-Rotating Trace Range $`[\min, \max]`$ or $`\beta/w`$ Cap / Trace Diff |
|---|---|---|---|---|
| `jets.json` (`32` rows) | $`\alpha = 0`$ | $`D \in [0.618688007, 417948.199]`$ | $`\Delta D \le 7.451\mathrm{e}{-09}`$, $`\Delta P \le 1.908\mathrm{e}{-12}`$ | `[-646.07703965, -0.01766981]` (strictly $`< 0`$) |
| `jets.json` (`32` rows) | $`\alpha = 0.003095`$ | $`D \in [0.618688007, 417948.199]`$ | $`\Delta D \le 7.451\mathrm{e}{-09}`$, $`\Delta P \le 4.336\mathrm{e}{-12}`$ | `[-56.40322452, +636.30471891]` |
| `jets.json` (`32` rows) | $`\alpha = 0.04`$ | $`D \in [0.618688007, 417948.199]`$ | $`\Delta D \le 7.451\mathrm{e}{-09}`$, $`\Delta P \le 5.897\mathrm{e}{-11}`$ | `[-1.58734292, +14794.83364824]` |
| `jets.json` (`32` rows) | $`\alpha = 1`$ | $`D \in [0.618688007, 417948.199]`$ | $`\Delta D \le 7.451\mathrm{e}{-09}`$, $`\Delta P \le 3.647\mathrm{e}{-10}`$ | `[-0.96383052, +138322.11915127]` |
| `fold.json` (unit end cap) | $`n = 16`$ | dist `4.52788708` | flow cap `4.52788708` | $`\beta/w`$ cap `24.5935277` |
| `fold.json` (unit end cap) | $`n = 32 / 64 / 96 / 128`$ | dist `4.52788701` | flow cap `4.52788701` | $`\beta/w`$ cap `24.5935269` |
| `fold.json` (unrefined diff) | $`16 \to 32`$ / $`32 \to 64`$ | $`W`$: `1.5724e-05` / `5.0627e-06` | $`\Delta Q`$: `5.6803e-04` / `9.9611e-05` | tr: `1.3452e-04` / `3.5627e-05` |
| `fold.json` (unrefined diff) | $`64 \to 96`$ / $`96 \to 128`$ | $`W`$: `7.1835e-07` / `1.8591e-07` | $`\Delta Q`$: `9.8586e-06` / `2.3718e-06` | tr: `3.5476e-06` / `7.6438e-07` |
| `refined.json` (branch-point) | $`32 \to 64`$ / $`64 \to 96`$ | $`W`$: `2.0228e-10` / `4.9601e-14` | $`\Delta Q`$: `2.5400e-09` / `1.7790e-13` | tr: `1.5794e-09` / `8.0326e-14` |
| `refined.json` (branch-point) | $`96 \to 128`$ | $`W`$: `2.1264e-14` | $`\Delta Q`$: `1.9211e-14` | tr: `2.1324e-14` |

#### Table 6. Package 228: Folded-Square Core vs. Side Return Budgets & Charge Lower Bounds (`refined.json`, $`n = 128`$, $`a = 0.3`$) and Certified Exact Rational Return-Cost Brackets (`compare.json`, $`n = 64, 128, 256`$)

| Certificate / Part (`packet_228/raw/`) | Width $`w`$ / $`\alpha`$ or Params $`(L, a, \alpha, \mathrm{cap})`$ | Fluxes $`(\int J_z, \int r^2 J_z)`$ or Grid $`n`$ | Work $`W`$, $`\Delta Q`$, $`T_{zz}`$ or Bracket $`F_0 \in [\mathrm{lo}, \mathrm{hi}]`$ | Trace & Lower Bound $`\Delta Q_{\min}`$ or $`F_0/\mathrm{cap}`$ & $`1 + 2 F_0/\mathrm{cap}`$ |
|---|---|---|---|---|
| `refined.json` (`core`) | $`\alpha = 0 / 0.003095 / 0.04`$ | `+25.1327412`, `+8.37758041` | $`W`$: `25.1431328` / `27.6608407` / `55.4583664`; $`\Delta Q`$: `-0.07625071` / `-0.04524405` / `+0.29709440` | tr: `-25.1638187` / `-22.6368100` / `+5.2634037`; $`\Delta Q_{\min}`$: `—` |
| `refined.json` (`w = 0.5`) | $`\alpha = 0 / 0.003095 / 0.04`$ | `-25.1327412`, `-8.37758041` | $`W`$: `28.7221719` / `30.1103234` / `45.4366347`; $`\Delta Q`$: `+0.39021278` / `+0.45501547` / `+1.17048946` | tr: `-33.9061000` / `-32.8848723` / `-21.6096943`; min: `-0.94345635` / `-0.94289517` / `-0.91200566` |
| `refined.json` (`w = 0.125`) | $`\alpha = 0 / 0.003095 / 0.04`$ | `-25.1327412`, `-8.37758041` | $`W`$: `27.7982289` / `34.2967874` / `106.0461140`; $`\Delta Q`$: `+0.50052044` / `+0.67024785` / `+2.54417531` | tr: `-32.1574050` / `-27.0760331` / `+29.0264110`; min: `-0.17689807` / `-0.17272033` / `+0.01724446` |
| `refined.json` (`w = 0.03125`) | $`\alpha = 0 / 0.003095 / 0.04`$ | `-25.1327412`, `-8.37758041` | $`W`$: `27.6193655` / `55.0430814` / `357.8230239`; $`\Delta Q`$: `+0.52053991` / `+1.12740158` / `+7.82764396` | tr: `-31.8423243` / `-10.2460963` / `+228.1936797`; min: `-0.04053914` / `+0.00062229` / `+0.87732907` |
| `refined.json` (`w = 0.0078125`) | $`\alpha = 0 / 0.003095 / 0.04`$ | `-25.1327412`, `-8.37758041` | $`W`$: `27.5786285` / `138.8744340` / `1367.6698930`; $`\Delta Q`$: `+0.52524167` / `+2.88671797` / `+28.95932098` | tr: `-31.7734255` / `+55.9793792` / `+1024.8411204`; min: `-0.00990445` / `+0.25105580` / `+3.83181527` |
| `compare.json` (hex set 1) | `1.99046, 0.681706, 0.003095, 7.58169` | $`n = 64`$ | `[7.5358047164, 7.5358053556]` | ratio $`\ge 0.9939478818`$, stat $`\ge 2.9878957637`$ |
| `compare.json` (hex set 1) | `1.99046, 0.681706, 0.003095, 7.58169` | $`n = 128`$ | `[7.5358048762, 7.5358050361]` | ratio $`\ge 0.9939479029`$, stat $`\ge 2.9878958058`$ |
| `compare.json` (hex set 1) | `1.99046, 0.681706, 0.003095, 7.58169` | $`n = 256`$ | `[7.5358049161, 7.5358049562]` | ratio $`\ge 0.9939479082`$, stat $`\ge 2.9878958164`$ |
| `compare.json` (hex set 2) | `1.35995, 0.655122, 0.000227744, 15.82223` | $`n = 64`$ | `[15.8115583187, 15.8115584124]` | ratio $`\ge 0.9993255260`$, stat $`\ge 2.9986510521`$ |
| `compare.json` (hex set 2) | `1.35995, 0.655122, 0.000227744, 15.82223` | $`n = 128`$ | `[15.8115583421, 15.8115583656]` | ratio $`\ge 0.9993255275`$, stat $`\ge 2.9986510551`$ |
| `compare.json` (hex set 2) | `1.35995, 0.655122, 0.000227744, 15.82223` | $`n = 256`$ | `[15.8115583479, 15.8115583539]` | ratio $`\ge 0.9993255279`$, stat $`\ge 2.9986510558`$ |

*(Note: on every co-rotating row of `refined.json`, exact $`T_{zz} = -W`$ holds identically to machine precision; all `compare.json` endpoints are exact multiples of $`10^{-10}`$ certified outward by rational chord/tangent integration.)*

---

<a id="p229"></a>
## 5. Smooth Throughflow Return, Odd-Sector Exchange Instability, Nonlinear Escape, Global Odd-Parity Side Branches, and Two Moving Charge Modes (Package 229)

### Tier I — Exact Continuum Results

**Theorem 5.1 (Seam-Free Throughflow Return, Exact Odd-Sector Morse Index 1, Arbitrary-Gyroscopy Real Exponential Growth, Near-Cutoff Signal, and Smooth Nonlinear Escape at Conserved Totals).**
*Consider the unmodified determinantal $`S^2`$ action on a flat 3-torus with $`b_0 = \alpha/(1 + 2\alpha)`$, $`\gamma = 1 - 2 b_0`$, $`l(D) = 2 F'(D) = \gamma/\sqrt{D} + 2 b_0`$, and equivariant rotating ansatz $`N = R_e(\omega t + k y) m(x)`$ ($`k \neq 0`$, $`\kappa = k^2 - \omega^2`$, polar angle $`f`$, longitude $`\varphi = \omega t + k y + \psi(x)`$, $`r = \cos f`$, $`t_f = \sin^2 f`$, $`A(f) = 1 + \kappa t_f > 0`$):*
1. *(Exact seam-free throughflow family and pole obstruction.) The determinant and exact first integrals are $`D = A(f)(1 + f'^2) + t_f\psi'^2`$, $`C = l(D) t_f\psi'`$, and $`H_{\mathrm{Bel}} = l(D)(D - A) - F(D)`$, with steady flows and stresses ($`B = t_f(1 + f'^2)`$)*

```math
q = l\omega B, \quad j^y = -l k B, \quad j^x = -C, \quad P_y = -k q, \quad P_x = -\omega C, \quad T_{xx} = H_{\mathrm{Bel}} + F(1), \quad T_{xy} = k C, \quad T_{yy} = l k^2 B - F(D) + F(1), \quad T_{zz} = F(1) - F(D).
```

   *At lightlike tilt $`\lvert\omega\rvert = \lvert k\rvert`$, every tilted great circle $`m(x) = a_1\cos(p x) + a_2\sin(p x)`$ ($`e = \eta a_1 + \nu n`$, $`0 < \lvert\nu\rvert < 1`$, $`D_0 = 1 + p^2`$) solves the full PDE for every $`\alpha \ge 0`$ with periods $`2\pi/p`$ ($`p>0`$) and $`2\pi/|k|`$, constant nonzero throughflow $`C = l(D_0) p \nu`$, zero full-period area integral, opposite half-period areas $`\pm 4\pi\eta\,\mathrm{sgn}(k)`$ per primitive $`y`$-period, and zero Hopf index. For small changes in $`\kappa`$ the simple equator oscillation continues with $`f(x+h)=\pi-f(x)`$, $`\psi(x+h)=\psi(x)+\Delta`$. The periods $`(2h,-2\Delta/k,0)`$ and $`(0,2\pi/|k|,0)`$ close the continued map, with arbitrary positive $`z`$-period. (At $`\lvert\omega\rvert = \lvert k\rvert`$, general $`N = U(t \pm y) m(x)`$ with smooth $`U \in SO(3)`$ also solves the PDE; instability below is proved for constant axis $`e`$, not general $`U`$.) Passing through the poles forces $`e \times N = 0`$ and hence $`C = 0`$ identically (no nonzero axial throughflow with exact integer-degree halves in this class).*
2. *(Exact Morse index 1 in the odd half-shift sector and arbitrary-gyroscopy real exponential growth.) Retain $`y`$-equivariance and $`z`$-independence ($`N = R_e(\omega t + k y) M(t, x)`$) and lift the half-period symmetry into the odd sector ($`v(x + h) = v(x), w(x + h) = -w(x)`$ for equator oscillations; periodic $`t_2`$, antiperiodic $`t_1`$ for full meridian passes through the poles with $`\psi' = 0`$). Eliminating the unconstrained longitude variation $`w'`$ (invertible on antiperiodic functions, without fixing perturbed current) reduces the static second variation to a regular Sturm–Liouville form whose Jacobi solution $`f'`$ (or $`\sin f`$ for meridian passes) vanishes simply at the half-period endpoints, yielding **exact Morse index 1 and zero kernel** (monodromy eigenvalues $`-1, -1`$). For the full time-dependent linearization $`M\ddot{X} + B\dot{X} + L X = 0`$ ($`M > 0`$, $`B = -B^*`$), Schur reduction onto the unique negative eigenvector $`e_-`$ gives $`S(\lambda) = \langle e_- + y, (L + \lambda^2 M)(e_- + y)\rangle`$, which is negative at $`\lambda = 0`$ and positive at large $`\lambda`$, proving a **strictly positive real eigenvalue $`\lambda > 0`$ that no admissible gyroscopic coupling can remove**. Adding longitudinal wavenumber $`q`$ along $`z`$ preserves index 1 for $`0 \le q^2 < \sup_{X \neq 0}(-\langle X, L X\rangle/\langle X, M_z X\rangle)`$; on the lightlike great circle this gives exact cutoff $`q_* = p/\sqrt{1 + p^2}`$, exact near-cutoff slope ($`H = 1 + p^2, c_0 = \gamma/H^{3/2}, l_h = l - c_0 p^2`$)*

```math
\lambda^2 = \frac{l H}{M_*}(q_*^2 - q^2) + O\bigl((q_*^2 - q^2)^2\bigr), \qquad M_* = l(H + \omega^2\nu^2) + \frac{1}{2} c_0\omega^2 H^2\eta^2 + \frac{\omega^2(2 l - 2 b_0 p^2)^2\eta^2}{2(l_h p^2 + l q_*^2)},
```

   *and leading $`q \uparrow q_*`$ mode signal $`\delta r = \nu g`$, $`\delta J_z = 0`$, $`\delta q_e = -2\omega l\nu r g`$, $`\delta j^x = l p r g`$, $`\delta j^z = l H d g_z`$, $`\delta P_x = \omega l p r g`$ (redistributing charge and momentum at zero first-order area-form variation).*
3. *(Smooth nonlinear escape trajectory at exact conserved totals.) For every periodic orbit of part 2 (at $`q = 0`$, lifting the half-period symmetry in the full $`y`$-equivariant PDE), formal exponential-polynomial expansion $`X^{(N)} = e^{\lambda t} X_1 + \sum_{j=2}^N e^{j\lambda t} P_j(t, x)`$ solved at arbitrary resonances via the meromorphic resolvent $`\mathscr{P}(\mu)^{-1}`$ gives $`H^s`$-residual $`C_N e^{(N + 1/2)\lambda t}`$. Symmetric-hyperbolic energy estimates in $`H^s`$ ($`s \ge 4`$, $`Y' \le C_s Y + C_N e^{(N + 1/2)\lambda t}`$) with $`(N + 1/2)\lambda > C_s + \lambda`$ yield a **smooth exact solution** on $`(-\infty, t_0]`$ asymptotic to the periodic orbit as $`t \to -\infty`$ — unique among solutions sharing the fixed formal series $`X^{(N)}`$ with $`O(e^{(N + 1/2)\lambda t})`$ remainder (for asymptotics to the orbit alone, existence of an escape trajectory is proved) — having **exact** background totals $`(E, P, Q_{\mathrm{vec}})`$, and departing a fixed positive $`L^2`$-distance from the compact isometry orbit (transverse since translations and $`e`$-rotations lie in the even sector) in time $`O(\lambda^{-1}\log(1/\delta))`$ (local departure only; global late-time fate remains open).*

**Theorem 5.2 (Exact Side-Branch Bifurcation, Global Odd-Parity Instability, Coexisting Moving Exchange vs. Internal Modes, and Moving-Edge Area Deficit).**
1. *(Side-branch bifurcation and global odd-parity instability.) At $`k^2 = \omega^2`$, $`M(x, z) = \cos u(z)\,m(x) + \sin u(z)\,n`$ solves the full unmodified PDE for every maximum latitude $`0 < U < \pi/2`$ and $`\alpha \ge 0`$ via first integral $`\gamma\sqrt{H(u)}(1 + u'^2)^{-1/2} + b_0 H(u)(1 - u'^2) = F(H(U))`$ ($`H(u) = 1 + p^2\cos^2 u`$), with $`q^2 = q_*^2 - \frac{8 C_4}{l H} U^2 + O(U^4)`$, $`C_4 = \frac{p^2}{16 H}(\gamma(1 - p^2)/\sqrt{H} + 2 b_0)`$ (bifurcating to longer wavelength if $`p^2 - 1 < 2\alpha\sqrt{1 + p^2}`$, shorter wavelength if reversed; at $`\alpha = 0`$, $`L_z = \frac{4\sqrt{H(U)}}{p}\int_0^{\pi/2}(1 - \sin^2 U\sin^2\theta)^{-1/2}\,d\theta`$, giving vanishing $`U^2`$ term and quartic term $`+3 U^4/64`$ in the period ratio $`L_z/(2\pi/q_*)`$ at $`p = 1`$, and a non-monotone turnaround for $`p > 1`$). In the odd joint-half-shift sector $`(x, z) \mapsto (x + \pi/p, z + L_z/2)`$ paired with antipode, the $`x`$-zero-harmonic contributes exact Morse index 1 while every nonzero $`x`$-harmonic pair has **even** index by quarter-period shift symmetry (square $`-1`$), proving **odd static Morse index** for every $`0 < U < \pi/2, p > 0, \alpha \ge 0`$ and hence real linear exponential growth outside at most a locally finite analytic set of exceptional amplitudes (non-uniform as $`U \uparrow \pi/2`$; nonlinear escape not claimed on this branch).*
2. *(Coexisting moving exchange vs. internal modes and exact translation-kernel projection.) On a rotating meridian profile $`N = R_3(a t + k y)(\sin\theta(x), 0, \cos\theta(x))`$ ($`S = \sin\theta, C = \cos\theta, u = \theta_x > 0, d = k^2 - a^2, A = 1 + d S^2, z = \sqrt{A(1 + u^2)}, f = 2 F'(z^2)`$) with meridian variation $`X`$ and longitude-orthogonality variation $`Y`$, consider the **opposite** parity sector ($`X`$ periodic, $`Y`$ antiperiodic over the half-period $`\ell`$). Eliminating $`X`$ at $`\lambda > 0`$ gives $`H_Y + \lambda^2 M_Y + \lambda^2 G^*(H_X + \lambda^2 M_X)^{-1} G`$, whose $`\lambda \downarrow 0`$ limit retains the strictly nonnegative projection $`\lvert(u, G Y)\rvert^2/\int M_X u^2\,dx`$ onto the translation kernel $`u`$ of $`H_X`$ (with $`(u, G C) = -a\int f u\,dx`$), giving the sufficient criterion for a **second real growing mode at the same rotation $`a`$**:*

```math
H_Y[C] + \frac{a^2\left(\int f u\,dx\right)^2}{\int f(1 + k^2 S^2) u^2\,dx} < 0 \;\Longleftarrow\; H_Y[C] + a^2\int\frac{f}{1 + k^2 S^2}\,dx < 0, \qquad H_Y[C] = \int f\bigl[d C^4 + u^2(2 S^2 - 1 - 3 d S^2 C^2)\bigr]\,dx.
```

   *Imposing zero axial stress $`T_{xx} = 0`$ relative to the rotating equator fixes the meridian profile $`z(\theta)`$ uniquely via the monotone cubic*

```math
(1 + 2\alpha z)\,A = (s + \alpha s^2)\,z + \alpha z^3, \qquad s = \sqrt{1 - a^2}, \qquad u^2 = \frac{z^2}{A} - 1, \qquad \int_{\mathrm{quarter}} T_{yy}\,dx = \int_0^{\pi/2}\frac{f}{u}\bigl[k^2 S^2 - (1 - a^2 S^2) u^2\bigr]\,d\theta,
```

   *where all integrals in `interval.json` (Table 8) are evaluated over one quarter-period $`0 \le \theta \le \pi/2`$ (one quarter of the full-period integrals, with change of variable $`\tau = \tan(\theta/2)`$ and weight $`f\,dx = 2 f\,d\tau/[(1 + \tau^2) u]`$). At $`\alpha = 0.003095, a = 0.796985`$, certified interval arithmetic on $`k \in [4.5, 5.2]`$ (`interval.json`, $`n = 1024`$) proves $`T_{yy} < 0`$ at `k = 4.5`, $`T_{yy} > 0`$ at `k = 5.2`, and the Cauchy-bounded quarter-period test sum $`\le -0.51366233666 < 0`$ across the whole interval, proving the existence of a zero-both-transverse-stresses moving profile ($`k \approx 4.856270119`$) carrying **both** a real growing exchange mode and a real growing internal mode. The approximate rates `2.34490230` and `2.33811566` come from the separate $`R = 48`$ calculation at the decimal input $`k=4.856270119`$ in `joint.json` (Table 8).*
3. *(Exact half-period charge distinction vs. universal moving-edge area loss.) In the exchange mode ($`Y`$ periodic), $`Y(0) \neq 0`$ forces nonzero half-period charge transfer $`\int_0^\ell\delta q\,dx = 2 f(0) u(0) Y(0)/\lambda \neq 0`$. In the internal mode ($`X`$ periodic, $`Y`$ antiperiodic), the entire nonlinear escape trajectory of Theorem 5.1(3) stays inside the exact preserved half-shift-plus-antipode involution $`N(t, x + \ell) = -N(t, x), \Pi(t, x + \ell) = -\Pi(t, x), q(t, x + \ell) = q(t, x)`$, keeping the half-period charge **identically constant** for all smooth times. Yet because $`Y(0) \neq 0`$ in **both** modes, tracking the moving extrema of $`r = \cos\theta`$ ($`\xi_i = -\delta X_i/u_i + o(\delta)`$, $`\delta = e^{\lambda t}`$) proves that the absolute half-period area shrinks identically in **both** nonlinear trajectories:*

```math
2\pi(r_{\max} - r_{\min}) = 4\pi - 2\pi\delta^2 Y(0)^2 + o(\delta^2)
```

   *(with negative time derivative at sufficiently small $`\delta`$, even while the internal trajectory preserves half-period charge identically; late-time fate beyond small $`\delta`$ remains open).*

### Tier II — Primary-Verified Data Tables (Package 229)

#### Table 7. Package 229: Lightlike Throughflow Growth & Gyroscopic Slope (`growth.json`, $`N = 16`$), Signed Flows & Stresses (`current.json`, $`n = 128`$), and Side-Branch Period Ratios (`period.json`, $`n = 128`$)

| Certificate / Mode (`packet_229/raw/`) | Parameters $`(p, \alpha, \nu)`$ or $`(p, \alpha, \nu, k, \omega)`$ | Cutoff $`q_*`$ & $`\lambda(0 / 0.5 q_* / 0.999 q_*)`$ or Area & $`(q, j^x)`$ | Convergence $`\Delta`$ or $`(P_x, T_{xy}, T_{yy})`$ | Exact vs. Frozen Slope or Variation Err / Period Ratios $`U = 0.01\dots 1.55`$ |
|---|---|---|---|---|
| `growth.json` ($`N = 16`$) | `(0.8, 0, 0)` | $`q_* = 0.62469505`$, `0.45667739 / 0.39983677 / 0.02115750` | `5.551e-17` | exact `0.57388809` vs. frozen `0.84745763` |
| `growth.json` ($`N = 16`$) | `(0.8, 0, 0.5)` | $`q_* = 0.62469505`$, `0.48308675 / 0.42061407 / 0.02199947` | `1.110e-16` | exact `0.62044244` vs. frozen `0.84042226` |
| `growth.json` ($`N = 16`$) | `(0.8, 0.04, 0)` | $`q_* = 0.62469505`$, `0.46854966 / 0.40931031 / 0.02156356` | `5.551e-17` | exact `0.59611698` vs. frozen `0.85964365` |
| `growth.json` ($`N = 16`$) | `(0.8, 0.04, 0.5)` | $`q_* = 0.62469505`$, `0.49185040 / 0.42789808 / 0.02233988` | `1.110e-16` | exact `0.63978693` vs. frozen `0.84937766` |
| `growth.json` ($`N = 16`$) | `(2.0, 0, 0)` | $`q_* = 0.89442719`$, `0.79166778 / 0.68608617 / 0.03548523` | `0.000e+00` | exact `0.78740157` vs. frozen `0.84745763` |
| `growth.json` ($`N = 16`$) | `(2.0, 0, 0.5)` | $`q_* = 0.89442719`$, `0.80985141 / 0.70129910 / 0.03619785` | `1.110e-16` | exact `0.81933634` vs. frozen `0.86730269` |
| `growth.json` ($`N = 16`$) | `(2.0, 0.04, 0)` | $`q_* = 0.89442719`$, `0.82114366 / 0.71115662 / 0.03671770` | `1.110e-16` | exact `0.84304005` vs. frozen `0.86753850` |
| `growth.json` ($`N = 16`$) | `(2.0, 0.04, 0.5)` | $`q_* = 0.89442719`$, `0.83141173 / 0.72000109 / 0.03716766` | `0.000e+00` | exact `0.86382831` vs. frozen `0.88299056` |
| `current.json` ($`n = 128`$) | `(0.8, 0, 0, +0.6, +0.6)` | area `+12.5663710`, $`q = +0.38418745`$, $`j^x = 0`$ | `(0, 0, -0.05011237)` | var err `7.364e-08` |
| `current.json` ($`n = 128`$) | `(0.8, 0, +0.5, +0.6, +0.6)` | area `+10.8827965`, $`q = +0.40527091`$, $`j^x = -0.31234752`$ | `(-0.18740851, +0.18740851, -0.03746230)` | var err `6.378e-08` |
| `current.json` ($`n = 128`$) | `(0.8, 0, -0.5, +0.6, +0.6)` | area `+10.8827965`, $`q = +0.40527091`$, $`j^x = +0.31234752`$ | `(+0.18740851, -0.18740851, -0.03746230)` | var err `6.378e-08` |
| `current.json` ($`n = 128`$) | `(0.8, 0, +0.5, -0.6, +0.6)` | area `-10.8827965`, $`q = +0.40527091`$, $`j^x = -0.31234752`$ | `(-0.18740851, -0.18740851, -0.03746230)` | var err `6.378e-08` |
| `current.json` ($`n = 128`$) | `(0.8, 0, +0.5, +0.6, -0.6)` | area `+10.8827965`, $`q = -0.40527091`$, $`j^x = -0.31234752`$ | `(+0.18740851, +0.18740851, -0.03746230)` | var err `6.378e-08` |
| `current.json` ($`n = 128`$) | `(2.0, 0.04, +0.5, +0.6, +0.6)` | area `+10.8827965`, $`q = +0.62240494`$, $`j^x = -0.48816074`$ | `(-0.29289644, +0.29289644, -0.91921257)` | var err `6.920e-08` |
| `period.json` ($`n = 128`$) | `(0.8, 0)` / `(0.8, 0.04)` | `1.00000549 / 1.00002196 / 1.01024280` & `1.00000639 / 1.00002559 / 1.01170709` | $`\Delta_{64\to 128}`$: `2.891e-10` / `2.891e-10` | `1.09069609 / 1.39120928 / 2.61509822` & `1.09811401 / 1.40498813 / 2.63098994` |
| `period.json` ($`n = 128`$) | `(1.0, 0)` / `(1.0, 0.04)` | `1.00000000 / 1.00000001 / 1.00126678` & `1.00000127 / 1.00000509 / 1.00334410` | $`\Delta_{64\to 128}`$: `2.618e-10` / `2.618e-10` | `1.04128628 / 1.27521481 / 2.36825642` & `1.05234728 / 1.29679753 / 2.39345727` |
| `period.json` ($`n = 128`$) | `(2.0, 0)` / `(2.0, 0.04)` | `0.99998500 / 0.99994000 / 0.97631135` & `0.99998804 / 0.99995214 / 0.98143576` | $`\Delta_{64\to 128}`$: `1.657e-10` / `1.657e-10` | `0.89238190 / 0.88361694 / 1.49878768` & `0.92401619 / 0.95837895 / 1.59203669` |

#### Table 8. Package 229: Certified Exact Quarter-Profile Interval Brackets (`interval.json`, $`\alpha = 0.003095, a = 0.796985`$) and Coexisting Moving Exchange vs. Internal Modes & Projection Bounds (`joint.json`)

| Certificate / Row (`packet_229/raw/`) | Grid $`n`$ or Modes $`R`$ & $`a`$ | $`T_{yy}`$ Bracket or $`(\lambda_{\mathrm{ex}}, \lambda_{\mathrm{int}})`$ | Upper $`H_Y[C]`$ & Cauchy Term or Stripe $`Q`$ (`ex / int`) & Moments $`(\sin\theta, \sin 2\theta)`$ | Upper Test Sum or Continuity Residual / Projection Check |
|---|---|---|---|---|
| `interval.json` ($`k = 4.5`$) | $`n = 512`$ | `[-0.05836095304, -0.04260969198]` | $`H_Y \le -2.18350461991`$, term $`\le +0.04529221259`$ | sum $`\le -2.13821240732`$ |
| `interval.json` ($`k = 5.2`$) | $`n = 512`$ | `[+0.04043739200, +0.05736310960]` | $`H_Y \le -2.58112584365`$, term $`\le +0.03907716266`$ | sum $`\le -2.54204868099`$ |
| `interval.json` ($`k \in [4.5, 5.2]`$) | $`n = 512`$ | `[-0.17399706859, +0.18433225727]` | $`H_Y \le -0.52357368942`$, term $`\le +0.04558304136`$ | sum $`\le -0.47799064806`$ |
| `interval.json` ($`k = 4.5`$) | $`n = 1024`$ | `[-0.05437953196, -0.04650415366]` | $`H_Y \le -2.22612954778`$, term $`\le +0.04499311138`$ | sum $`\le -2.18113643640`$ |
| `interval.json` ($`k = 5.2`$) | $`n = 1024`$ | `[+0.04472007763, +0.05318258498]` | $`H_Y \le -2.63453393242`$, term $`\le +0.03877773904`$ | sum $`\le -2.59575619338`$ |
| `interval.json` ($`k \in [4.5, 5.2]`$) | $`n = 1024`$ | `[-0.16930755786, +0.18048445173]` | $`H_Y \le -0.55894200193`$, term $`\le +0.04527966527`$ | sum $`\le -0.51366233666`$ |
| `joint.json` (moving) | $`R = 8`$, $`a = 0.796985`$ | `2.34477058`, `2.33801668` | $`Q`$: `1.02520384 / 0`, mom `1.06210677`, `1.31781915` | cont `6.395e-10` |
| `joint.json` (static) | $`R = 8`$, $`a = 0`$ | `2.37249316`, `2.36612491` | $`Q`$: `1.01965630 / 0`, mom `1.07319880`, `1.30429145` | cont `6.445e-10` |
| `joint.json` (moving) | $`R = 16`$, $`a = 0.796985`$ | `2.34490161`, `2.33811516` | $`Q`$: `1.02298761 / 0`, mom `1.06209081`, `1.31783581` | cont `7.994e-15` |
| `joint.json` (static) | $`R = 16`$, $`a = 0`$ | `2.37262186`, `2.36622229` | $`Q`$: `1.01748989 / 0`, mom `1.07318569`, `1.30431398` | cont `4.885e-15` |
| `joint.json` (moving) | $`R = 24`$, $`a = 0.796985`$ | `2.34490229`, `2.33811565` | $`Q`$: `1.02289895 / 0`, mom `1.06209073`, `1.31783590` | cont `1.021e-14` |
| `joint.json` (static) | $`R = 24`$, $`a = 0`$ | `2.37262253`, `2.36622278` | $`Q`$: `1.01740298 / 0`, mom `1.07318562`, `1.30431409` | cont `1.998e-14` |
| `joint.json` (moving) | $`R = 32`$, $`a = 0.796985`$ | `2.34490230`, `2.33811566` | $`Q`$: `1.02289498 / 0`, mom `1.06209072`, `1.31783590` | cont `7.994e-15` |
| `joint.json` (static) | $`R = 32`$, $`a = 0`$ | `2.37262254`, `2.36622278` | $`Q`$: `1.01739909 / 0`, mom `1.07318562`, `1.30431409` | cont `2.043e-14` |
| `joint.json` (moving) | $`R = 48`$, $`a = 0.796985`$ | `2.34490230`, `2.33811566` | $`Q`$: `1.02289477 / 0`, mom `1.06209072`, `1.31783590` | cont `2.087e-14`; $`k = 4.85627012`$, $`\ell = 1.13085437`$, $`q = 0.31473519`$, $`T_{yy} = 8.745\mathrm{e}{-11}`$, $`H_Y = -2.48305312`$, cpl `-0.19373868`, add `0.00695664`, bnd `0.04129554` |
| `joint.json` (static) | $`R = 48`$, $`a = 0`$ | `2.37262254`, `2.36622278` | $`Q`$: `1.01739888 / 0`, mom `1.07318562`, `1.30431409` | cont `1.998e-14`; $`k = 4.79042528`$, $`\ell = 1.13085437`$, $`q = 0`$, $`T_{yy} = -0.25083922`$, $`H_Y = -2.48305312`$, cpl `0`, add `0`, bnd `0` |

*(Note: all `interval.json` bounds are exact multiples of $`10^{-11}`$ certified outward by integer interval arithmetic; at $`n = 1024`$ on $`k \in [4.5, 5.2]`$, 5-decimal outward-rounded upper bounds are $`H_Y[C] \le -0.55894`$, Cauchy term $`\le 0.04528`$, and sum $`\le -0.51366`$.)*

---

## 6. Tier III — Explicit Exclusions, Falsified Readings, and `OPEN` Ledger

Across Packages **226–229**, the following naive interpretations and controls are **explicitly rejected** by the theorems and negative tests above:

- **Package 226 (`packet_226/REJECTED.md`):** Returning by a full period does not erase history, and an open half-shift with altered texture is not a closed torus (`seam = 1.998230`); zero integrated charge per outgoing ray does not imply zero peak or zero dipole moment; wave speeds alone do not determine the collision coupling $`\mathcal{C}`$ (full $`a`$-derivatives and normal relaxation are essential); absence of a dispersive correction to the first dipole moment does not imply a non-dispersive wave; a nonzero open-domain oriented area does not prove crossing displacements (`edge.json` gives pure boundary-contour area with $`h = 0`$); positive reduced work of the isolated difference profile does not determine the sign of the four-run energy difference (global subtracted $`E, P, Q`$ vanish identically).
- **Package 227 (`packet_227/LOCK.md`, `ONE-SIDE.md`, `LIMIT.md`, `AREA.md`):** Equal phase-turn signs on the fast and slow stripes in one half at $`P = 0`$ come with **opposite** charge signs; full turns on fast vs. acoustic stripes carry different charge ratios and only parity modulo 2 of the turn number survives in the relative twist class $`2 n \bmod 4`$; the entire four-stripe turn table is driven by single-wave intensities $`X_\pm`$, not by the cross-collision term (whose whole-stripe integrals vanish); unilateral cancellation is a spatial two-component offset effect, not a fixed orthogonal polarization pair; sampling only central points missed an artificially broken cancellation at $`r = 19`$ (`old = 0.000000` vs. edge-detected `broken = 0.22767482`); integral charge balance alone does not certify pointwise derivative resolution (`err = 0.111464` vs. refined `fine = 2.671e-08`); exact integer measured angles at small finite $`\delta`$ do not imply exact full $`(N, \Pi)`$ return in the gaps.
- **Package 228 (`packet_228/REJECTED.md`):** Returning the map to the equator on the outer boundary does not erase weighted area-form flux; opposite degree on a thin return layer does not cancel Noether charge (at $`\alpha = 0.04`$, both the core and every thin return strip have positive $`\Delta Q`$, while `T_zz = -W` adds the tensions of core and exterior rather than canceling); an exterior return budget near one interior budget fails stationary planar stress balance (which requires $`1 + 2 F_0/\mathrm{cap} \ge 2.9878958164`$); omitting the negative constant $`-\gamma(1 - s)^2/s`$ from arbitrary-velocity $`\mathcal{E} - T_{nn}`$ violates even the uniform background identity; the diverging bounded-volume neutrality gap $`\nu_w - z_w \asymp 1/w`$ does not imply global charge confinement in $`\mathbb{R}^3`$ (distant-ball compensation costs $`O(L_b^{-3}) \to 0`$); unrefined grid accuracy on $`W`$ (`96 -> 128` diff `1.8591e-07`) failed to resolve $`\Delta Q`$ (`2.3718e-06`), necessitating branch-point refinement (`refined.json`, `1.9211e-14`).
- **Package 229 (`packet_229/REJECTED.md`):** Opposite area-form sign does not dictate opposite charge density (reversing $`\nu`$ flips $`j^x`$ and $`P_x`$ without changing $`J_z`$ or $`q`$), and nonzero steady throughflow accumulates zero charge; freezing longitude or enforcing even half-period symmetry misses the odd-sector instability, while dropping gyroscopy falsifies the near-cutoff slope (`0.84745763` vs. `0.57388809`); Lorentz-boosting a rest-frame growing mode breaks spatial periodicity on the torus; zero half-period charge drift does not preserve area coverage (the internal mode strictly preserves half-period charge while losing moving-edge area); zero mean $`T_{xx}`$ and $`T_{yy}`$ do not give free 3D volume closure ($`T_{zz} < 0`$ on the meridian profile, plus shear $`T_{xy} = k C`$ on tilted circles); `R = 24 -> 32` was rejected as insufficient for stripe-charge convergence (`32 -> 48` accepted), and raw `n = 128` trapezoid area required Richardson extrapolation.

#### Table 9. Consolidated `OPEN` Ledger Across Packages 226–229 (`16` Open Problems, Verified Archive Provenance)

| ID | Package | Open Mathematical Problem | Exact Status | Archive Provenance (`PAPER_LXII_PRIMARY_INPUTS.zip`) |
|---|---|---|---|---|
| **O-226.1** | 226 | Prepare separated zero-excess-charge inputs on a single exact support, vary small amplitudes/signs independently, and separate finite-band, higher even-order nonlinear, and subtraction effects across outgoing and central windows | `open` | `packet_226/OPEN.md` |
| **O-226.2** | 226 | Prove or refute a late-time zero at fourth order in amplitude in the full dispersive PDE (including non-mirror inputs), and determine the numerical sign of the $`O(p^4)`$ dispersion coefficient | `open` | `packet_226/OPEN.md`, `packet_226/SPECTRUM.md` |
| **O-226.3** | 226 | Stability outside the diagonal half-shift sector and on general transverse coverings; explicit admissible continuation radius in $`(\beta, a)`$ and path to other areas/rotation rates | `open` | `packet_226/OPEN.md`, `packet_226/CELL.md` |
| **O-226.4** | 226 | Global infinite-time scattering at fixed finite pulse width, exclusion of non-adiabatic localized remnants, and exact output-seam closure for finite free launches | `open` | `packet_226/OPEN.md`, `packet_226/LIMIT.md` |
| **O-227.1** | 227 | First-order $`O(\delta)`$ correction to unilateral cancellation (fast-wave deformation, normal relaxation $`h`$, dispersion) and whether relative polarization detuning cancels it or leaves an irremovable shape | `open` | `packet_227/ONE-SIDE.md`, `packet_227/LIMIT.md` |
| **O-227.2** | 227 | Long-time retention, breakup, or further splitting beyond any fixed slow time $`T_f`$, exact full $`(N, \Pi)`$ gap return at finite $`\varepsilon`$, and stability outside the diagonal half-shift sector | `open` | `packet_227/LIMIT.md`, `packet_227/LOCK.md` |
| **O-227.3** | 227 | Explicit smallness thresholds in $`(\beta, a, S)`$, global existence of $`\rho = 1`$ outside the certified compact region, and fixed-$`a \neq 0`$ behavior at exact $`\alpha = 0`$ | `open` | `packet_227/AREA.md`, `packet_227/SQUARE.md` |
| **O-227.4** | 227 | Sharp minimal work over general inputs with fixed length/lobe count requiring simultaneous integer winding on every edge and exact reverse-channel suppression | `open` | `packet_227/ONE-SIDE.md`, `packet_227/LOCK.md` |
| **O-228.1** | 228 | Full free evolution of the axisymmetric degree-two compact meridional ring (with and without azimuthal $`\varphi`$-breaking perturbations) tracking $`\int T_{\hat\varphi\hat\varphi}\,d\mu`$, $`\int P \cdot e_{\hat\varrho}\,d^3x`$, and $`\min D`$ | `open` | `packet_228/OPEN.md`, `packet_228/STRESS.md` |
| **O-228.2** | 228 | Existence of dynamical balances with active waves, large longitudinal rearrangements, or concentrated return regions above $`\sup\lvert J\rvert > 1/\alpha + 2 s`$; stability outside initial symmetry | `open` | `packet_228/OPEN.md`, `packet_228/STRESS.md` |
| **O-228.3** | 228 | Optimal constant in the prism edge-cost scaling under full relaxation, sharpness of co-rotating neutral-strip bounds, and existence of compact waveguides supporting Package 227 modes without wide copy margins | `open` | `packet_228/OPEN.md`, `packet_228/PRISM.md` |
| **O-228.4** | 228 | Smooth existence across the entire exterior transition collar up to separation time $`T_f/\varepsilon`$ (uniform lifetime bound in $`\varepsilon`$) and transmission/retention of finite phase steps across a free boundary | `open` | `packet_228/OPEN.md`, `packet_228/WINDOW.md` |
| **O-229.1** | 229 | Full Floquet/return-operator stability of general variable-axis lightlike rotations $`U(t + y) m(x)`$ (e.g., $`U(\xi) = R_3(k\xi) R_1(2 k\xi)`$) allowing all $`y`$-harmonics | `open` | `packet_229/OPEN.md`, `packet_229/HELIX.md` |
| **O-229.2** | 229 | Existence and dynamical role of exceptional extra-kernel amplitudes on the finite-amplitude side branch $`0 < U < \pi/2`$ and uniform behavior in the degenerate limit $`U \uparrow \pi/2`$ | `open` | `packet_229/OPEN.md`, `packet_229/PARITY.md` |
| **O-229.3** | 229 | Nonlinear continuation of the exchange and internal escape trajectories beyond small finite distance: maximal stripe transfer, disappearance or recurrence of signed area, and long-time fate of mixed modes | `open` | `packet_229/OPEN.md`, `packet_229/ESCAPE.md` |
| **O-229.4** | 229 | Full 3D spatial localization on an open background with closed current return and zero stress loads; general lower cost bounds or obstructions for all 3D maps with zero primary fluxes | `open` | `packet_229/OPEN.md`, `packet_229/HELIX.md` |

---

## 7. Verification Protocol and Series Provenance

> [Line omitted in this extract.]

```sh
shasum -a 256 -c SHA256SUMS_PAPER_LXII.txt
PYTHONDONTWRITEBYTECODE=1 python3 -B verify_paper_lxii.py
PYTHONDONTWRITEBYTECODE=1 python3 -B -O verify_paper_lxii.py --self-test-tamper
```

> [Line omitted in this extract.]
> [Line omitted in this extract.]
> [Line omitted in this extract.]
