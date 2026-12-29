# Study LXXV

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. Local notation, section and equation numbers belong to this study. Verify the action and the exterior in each argument. The common starting point is [A–C](../base/CORE.md). References to original tables and computations describe the source edition. A missing line is marked below.

## 1. Action, Field Kinematics, Symbol Conventions, and Verification Architecture

All dynamical, variational, spectral, and topological results in this monograph refer strictly to the unmodified, potential-free determinantal $`S^2`$ sigma-model action on four-dimensional Minkowski spacetime $`\mathbb{R}^{1,3}`$ (flat signature $`-+++`$, $`c = 1`$) with fixed dimensionless parameter $`\alpha \ge 0`$:

```math
\mathcal{L}_\alpha(N, \partial N) = F_\alpha(1) - F_\alpha(D), \qquad F_\alpha(D) = \frac{\sqrt{D} + \alpha D}{1 + 2\alpha} = l_\alpha\sqrt{D} + \beta D, \qquad \beta = \frac{\alpha}{1 + 2\alpha} \in \bigl[0, \tfrac{1}{2}\bigr), \qquad l_\alpha = 1 - 2\beta,
```

where $`N : \mathbb{R}^{1,3} \to S^2 \subset \mathbb{R}^3`$ is a smooth unit-vector field ($`\lvert N\rvert = 1`$) and the tangent-plane determinant on $`T_N S^2`$ is

```math
C = I + V V^{\mathsf{T}} - N_t N_t^{\mathsf{T}}, \qquad V = (N_x, N_y, N_z), \qquad D = \det_{\tan}(C) = -\det(\eta + dN^{\mathsf{T}} dN) > 0.
```

Setting $`M = 2 F'_\alpha(D)\,\mathrm{adj}(C)`$ (so at the pure square-root limit $`\alpha = 0`$, $`M = \mathrm{adj}(C)/\sqrt{D} = \sqrt{D}\,C^{-1}`$), the canonical momentum, energy density, momentum / energy-flux density, spatial stress tensor, Noether $`SO(3)`$ charge density, spatial angular current, transverse Jacobian, and closed oriented-area flux 3-vector are

```math
\Pi = M N_t, \qquad e = \Pi \cdot N_t - \mathcal{L}_\alpha, \qquad S_i = -\Pi \cdot N_i, \qquad T_{ij} = N_i \cdot M N_j + \mathcal{L}_\alpha \delta_{ij}, \qquad \mathbf{q} = N \times \Pi, \qquad \mathbf{j}_i = -N \times M N_i, \qquad j = N \cdot (N_x \times N_y), \qquad B_i = \tfrac{1}{2}\epsilon_{ijk} N \cdot (N_j \times N_k),
```

with Euler–Lagrange equation equal to the $`T_N S^2`$-projection of $`\partial_t \Pi - \partial_i(M N_i) = 0`$ and exact local conservation laws $`\partial_t e + \partial_i S_i = 0`$, $`\partial_t S_j + \partial_i T_{ij} = 0`$, $`\partial_t \mathbf{q} + \partial_i \mathbf{j}_i = 0`$, and $`\nabla \cdot B = 0`$.

To prevent any symbol collision across Sections 1–6, every section-local quantity carries an explicit disambiguated symbol: $`l_\alpha = 1 - 2\beta`$ is the global root weight and $`d = \int_X j\,dx\,dy/(4\pi)`$ is the transverse topological degree; in Section 2, $`L_{\mathrm{z}}`$ is the longitudinal period, $`G_{\mathrm{sp}} = I + V V^{\mathsf{T}}`$, $`A_{\mathrm{sp}} = \mathrm{adj}(G_{\mathrm{sp}})`$, $`r_D = \sqrt{D}`$, $`s_\perp = \sqrt{1 + \lvert N_x\rvert^2 + \lvert N_y\rvert^2 + j^2}`$, $`\Delta_{\mathrm{sat}} = E - P_z - 4\pi d L_{\mathrm{z}}`$, $`\nu_{\mathrm{ch}} \in \mathbb{Z}/(2d\mathbb{Z})`$, $`b_{\mathrm{p}} \in \mathbb{C}`$ is the pencil coordinate, and $`C_{\mathrm{mom}}, I_{\mathrm{mom}}, K_{\mathrm{mom}}`$ are the cross-sectional moments; in Section 3, $`d_{\mathrm{sep}} > 2 R_{\mathrm{b}}`$ is the two-ball separation, $`f_{\mathrm{r}}, g_{\mathrm{r}}, h_{\mathrm{rad}}`$ are radial profiles, $`C_{\mathrm{ac}}`$ is autocorrelation, $`\mu_{\mathrm{z}} = n_z`$, $`\rho_\perp`$ and $`K_{\mathrm{ap}}`$ are lateral offset and cross-aperture kernel, $`A_{\mathrm{half}}`$ is the torus half-period, $`N_{s_1 s_2}`$ ($`s_1, s_2 \in \{\pm 1\}`$) is the four-site orbit (never reusing $`t`$ for a site index), and $`I_U`$ is cell inertia; in Section 4, $`k_{\mathrm{bg}} \in (0, 1)`$, $`u_\phi = \phi_t`$, $`w_\phi = -\phi_z`$, $`h_{\mathrm{bg}} = e + 1`$, $`v_{\mathrm{esc}} = 2 k_{\mathrm{bg}}/(1 + k_{\mathrm{bg}}^2)`$, $`\gamma_{\mathrm{bg}} = (1 - k_{\mathrm{bg}}^2)/(1 + k_{\mathrm{bg}}^2)`$, $`\Theta_{\mathrm{sl}} = \int (w_\phi - k_{\mathrm{bg}})\,dz`$, $`\mathcal{B}_{\mathrm{bg}}`$ is the co-moving generator work, $`(\nu_{\mathrm{pr}}, p_\perp, \Phi_{\mathrm{pr}})`$ are probe frequency, transverse wavevector, and phase shift, $`A_{\mathrm{vir}} = \det H_{\mathrm{vir}}`$ is the virial determinant, and $`(\Omega_{\mathrm{cr}}, r_0, g_{\mathrm{cr}}, G_\alpha)`$ are the positive $`\alpha`$ critical background parameters; in Section 5, $`K_{\mathrm{st}} = M(m)`$, $`H_{\mathrm{op}}(p_{\mathrm{bl}})`$, $`(T_{\mathrm{in}}, I_{\mathrm{rot}})`$ are translation and rotation inertias, $`\xi_{\mathrm{w}} = (p_{\mathrm{bl}}, k_{\mathrm{w}}) = r_{\mathrm{w}} n_{\mathrm{w}}`$, $`q_{\mathrm{bl}} = \lvert p_{\mathrm{bl}}\rvert`$, $`\eta_{\mathrm{w}} = (\omega - k_{\mathrm{w}})/2`$, $`(I_s, S_e, \mathcal{S}_{e L})`$ are oblique scattering parameters, and $`(P_{\mathrm{pol}}, \rho_{\mathrm{pol}}, X_{\mathrm{st}}, d_{\mathrm{soft}}, C_{\mathrm{pol}}, a_{\mathrm{pol}}, b_{\mathrm{pol}})`$ denote the static polarization functional and its cost decomposition.

Throughout this monograph, three epistemic tiers are strictly separated:
- **Tier I (Exact Continuum Theorems, Theorems 2.1–5.2):** Every energy-excess identity, $`SU(2)`$ holonomy and plane-cubic classification, global Klainerman decay bound, four-site rigidity and quarter-period flat-stop proof, hodograph arrest law, virial and axial-tail obstruction, dual-flux rank theorem, oblique scattering formula, and linear/nonlinear polarization theorem is derived from scratch strictly inside unmodified $`\mathcal{L}_\alpha`$ with complete hypotheses, explicit symmetry classes, and exact limit orders.
> [Line omitted in this extract.]
- **Tier III (Exclusions, Negative Controls, and `OPEN` Ledger, Section 6 & Table 18):** Every rejected hypothesis, underresolved-quadrature control (`packet_278/raw/lift.json` at $`N = 24`$, `packet_279/raw/starts.json` at $`m = 2, \varepsilon = 0.01`$), pre-refinement finite-difference control (`packet_281/raw/shear_fd.json`), formal sign-incompatibility audit (`packet_280/raw/tail.json`), and all `19` open dynamical problems across Packages 278–281 are recorded transparently with verified `packet_278..281/` archive paths inside `PAPER_LXXV_PRIMARY_INPUTS.zip`.

---

<a id="p278"></a>
## 2. Chiral Section-Neutral Colour Waves, $`\mathbb{Z}/6\mathbb{Z}`$ Triple-Copy Homotopy, and Saturation Freezing (Package 278)

### Tier I — Exact Continuum Results

**Theorem 2.1 (Excess-Energy Freezing Identity, Global $`L^1`$ Drift Bound, Minimal Degree-3 Chiral Bundle, and Gapless Horizontal $`SU(2)`$ Closure):**
*Let $`Y = X \times S^1`$ where $`X = \mathbb{C}/(\mathbb{Z} + i\mathbb{Z})`$ is the unit square flat torus and $`S^1`$ has longitudinal period $`L_{\mathrm{z}} > 0`$, and let $`\alpha \ge 0`$, $`\beta = \alpha/(1 + 2\alpha)`$, $`l_\alpha = 1 - 2\beta`$. For any smooth unit-sphere solution $`N : \mathbb{R} \times Y \to S^2`$ with $`D > 0`$, transverse degree $`d = \int_X j\,dx\,dy/(4\pi) > 0`$, and zero mixed degrees $`\int_{S^1 \times S^1} F_{xz} = \int_{S^1 \times S^1} F_{yz} = 0`$, define $`G_{\mathrm{sp}} = I_2 + V V^{\mathsf{T}}`$, $`A_{\mathrm{sp}} = \mathrm{adj}(G_{\mathrm{sp}})`$, $`u = N_t`$, $`v = -N_z`$, $`r_D = \sqrt{D} = \sqrt{\det G_{\mathrm{sp}} - u^{\mathsf{T}} A_{\mathrm{sp}} u}`$, $`s_\perp = \sqrt{\det G_{\mathrm{sp}} - v^{\mathsf{T}} A_{\mathrm{sp}} v} = \sqrt{1 + \lvert N_x\rvert^2 + \lvert N_y\rvert^2 + j^2}`$, and global excess $`\Delta_{\mathrm{sat}} = E - P_z - 4\pi d L_{\mathrm{z}}`$. Then:*

1. *(Exact saturation identity and $`\alpha = 0`$ traveling-wave freezing.) Pointwise on $`Y`$, using $`2 u^{\mathsf{T}} A_{\mathrm{sp}} (u - v) = (u - v)^{\mathsf{T}} A_{\mathrm{sp}} (u - v) + s_\perp^2 - r_D^2`$,*

```math
e - S_z - j = (s_\perp - 1 - j) + \beta (s_\perp - 1)^2 + \frac{l_\alpha}{2 r_D}\Bigl[(u - v)^{\mathsf{T}} A_{\mathrm{sp}} (u - v) + (r_D - s_\perp)^2\Bigr] + \beta (u - v)^{\mathsf{T}} A_{\mathrm{sp}} (u - v) \ge 0,
```

   *where $`s_\perp \ge 1 + \lvert j\rvert`$ (vanishing iff $`N_y = N \times N_x`$) and both eigenvalues of $`A_{\mathrm{sp}}`$ are $`\ge 1`$. Integrating over $`Y`$ gives $`\Delta_{\mathrm{sat}} \ge \beta (4\pi d)^2 L_{\mathrm{z}}`$, which cannot vanish for $`\beta > 0, d > 0`$. At $`\alpha = 0`$, $`\Delta_{\mathrm{sat}} = 0`$ holds if and only if $`N_t = -N_z`$ and $`N_y = N \times N_x`$ everywhere on $`Y`$; by conservation of $`E, P_z, d`$, every smooth evolution starting at $`\Delta_{\mathrm{sat}} = 0`$ stays frozen in the moving frame $`\xi = z - t`$. Conversely, every smooth loop of holomorphic maps $`N = m(x, y, z - t)`$ is an exact smooth solution of the full $`\alpha = 0`$ PDE with $`D = (1 + j)^2`$, $`M = I_2`$, $`e = j + \lvert m'\rvert^2`$, $`S_z = \lvert m'\rvert^2`$, $`T_{xx} = T_{yy} = T_{xy} = 0`$, $`T_{zz} = \lvert m'\rvert^2 - j`$, and $`\mathbf{q} = \mathbf{j}_z = -m \times m'`$.*
2. *(Global $`L^1`$ shape-drift bound and fixed $`\Pi`$ positive $`\alpha`$ increment.) For every $`\alpha \ge 0`$ and every smooth history on $`Y`$, $`e \ge l_\alpha r_D - 1`$ and Cauchy–Schwarz yield*

```math
\|N(t, x, y, z + t) - N(0, x, y, z)\|_{L^1(Y)} \le \frac{\lvert t\rvert\,\sqrt{2\Delta_{\mathrm{sat}}(E + L_{\mathrm{z}})}}{l_\alpha}.
```

   *Hence reaching any target configuration at minimum isometry-reduced $`L^1`$-distance $`h > 0`$ requires time at least $`h l_\alpha / \sqrt{2\Delta_{\mathrm{sat}}(E + L_{\mathrm{z}})}`$. Moreover, keeping the exact root-wave canonical momentum $`\Pi`$ on the same initial map $`N`$ at $`\alpha > 0`$ preserves $`P, Q`$ identically, uniquely determines $`u`$ by monotonicity of $`r_D^2 + (\Pi^{\mathsf{T}} A_{\mathrm{sp}}^{-1} \Pi) r_D^2/(l_\alpha + 2\beta r_D)^2 = \det G_{\mathrm{sp}}`$, and satisfies*

```math
0 \le e_\alpha(\Pi) - e_0(\Pi) \le \beta \max\bigl\{1, (\sqrt{\det G_{\mathrm{sp}}} - 1)^2\bigr\},
```

   *so $`\Delta_{\mathrm{sat}} = O(\beta)`$ for a fixed smooth wave and the $`L^1`$ drift vanishes over times $`o(\beta^{-1/2})`$ **conditionally** on smooth existence over that interval (without claiming derivative control, protection of thin preimages, or uniformity along concentrating families; sectionwise neutrality is proved initially while global $`\mathbf{Q} = 0`$ is conserved).*
3. *(Relative $`SU(2)`$ chiral invariant, minimality of $`d = 3`$ in the saturated class, horizontal lift, and gapless cost.) Comparing $`N`$ to any $`z`$-independent degree $`d`$ reference map $`M_{\mathrm{ref}}`$ via normalized local spinor lifts $`\psi, \chi`$ ($`B(\psi) = [\psi, (-\bar\psi_2, \bar\psi_1)^{\mathsf{T}}]`$) defines a global $`U = B(\psi) B(\chi)^* : Y \to SU(2)`$ and homotopy invariant $`\nu_{\mathrm{ch}} = \deg(U) \bmod 2d`$ (stabilizer phase shifts add multiples of $`2d`$). Global target rotations and orientation-preserving torus isometries preserving the $`z`$-axis leave $`\nu_{\mathrm{ch}}`$ invariant; spatial reflection multiplies $`\nu_{\mathrm{ch}}`$ by $`-1`$, so joint $`(z, t)`$ reflection flips $`\nu_{\mathrm{ch}} \mapsto -\nu_{\mathrm{ch}}`$ at identical $`E, P_z, \mathbf{Q} = 0`$, whereas reversing $`\Pi \to -\Pi`$ at fixed $`N`$ reverses $`P_z`$ and the temporal cross-section readout $`-\nu_{\mathrm{ch}}`$ while preserving spatial $`\nu_{\mathrm{ch}}`$. In the saturated holomorphic class with zero mixed degrees, $`d = 1`$ is impossible on a torus and $`d = 2`$ reduces via the sheet-exchange involution $`w_{\mathrm{c}} \mapsto c - w_{\mathrm{c}}`$ and polar retraction to pure target rotations yielding only $`\nu_{\mathrm{ch}} \in \{0, 2\} \pmod{4}`$. Thus $`d = 3`$ is the **first positive degree** admitting distinct mirror classes $`\nu_{\mathrm{ch}} = \pm 1 \pmod{6}`$ in the saturated class, explicitly realized by the holomorphic theta pencil*

```math
f_m(w_{\mathrm{c}}) = \sum_{l \equiv m \bmod 3} e^{-\pi l^2/3 + 2\pi i l w_{\mathrm{c}}}, \qquad \Psi = (f_1 + b_{\mathrm{p}} f_2, f_0), \qquad B_m = -\frac{f_1(a_m)}{f_2(a_m)} = e^{2\pi i(1 - m)/3}, \quad a_m = \frac{1}{6} + \frac{m}{3} + \frac{i}{2},
```

   *where $`\nu_{\mathrm{ch}} \bmod 6`$ equals the sum of winding numbers of $`b_{\mathrm{p}}(\xi)`$ around $`B_0, B_1, B_2`$, the base $`b_{\mathrm{p}} = 0`$ has zero mean $`\int_X p = 0`$, and exact periodicity of $`a_\xi, \partial_\xi \log\lvert\Psi\rvert^2`$ forces $`\int_X S_x = \int_X S_y \equiv 0`$ at every $`\xi`$ (preserved under $`\xi`$-dependent $`SL(2, \mathbb{C})`$ transformations). Applying the horizontal rotation $`m = R p`$, $`R' = R[\omega]_\times`$, $`\omega = -I_{\mathrm{mom}}^{-1} K_{\mathrm{mom}}`$ ($`C_{\mathrm{mom}} = \int_X p p^{\mathsf{T}}`$, $`I_{\mathrm{mom}} = I_3 - C_{\mathrm{mom}} > 0`$, $`K_{\mathrm{mom}} = \int_X p \times p'`$) gives $`\int_X \mathbf{q} = \int_X \mathbf{j}_z \equiv 0`$ on every cross-section and longitudinal density $`\int_X \lvert m'\rvert^2 = \int_X \lvert p'\rvert^2 - K_{\mathrm{mom}}^{\mathsf{T}} I_{\mathrm{mom}}^{-1} K_{\mathrm{mom}}`$. Closing the lift **strictly inside** $`SU(2)`$ (to avoid adding $`d = 3`$ to $`\nu_{\mathrm{ch}}`$) via small conformal boosts $`B_{\mathbf{a}}(p) = \mathbf{a} + (1 - \lvert\mathbf{a}\rvert^2)(p + \mathbf{a})/\lvert p + \mathbf{a}\rvert^2`$ around the zero-mean base generates local holonomy logarithm $`-8\epsilon^2 I_{\mathrm{mom}}^{-1} C_{\mathrm{mom}}(h \times k) + O(\epsilon^3)`$, whose three cyclic rectangles have invertible Jacobian at the origin and close any $`SU(2)`$ defect smoothly without altering $`\nu_{\mathrm{ch}}`$. Shrinking the circle radius around $`B_0`$ to $`\rho_{\mathrm{circ}} \downarrow 0`$ yields $`\|\partial_\xi p\|_{L^2(X)} \le C\delta_{\mathrm{circ}}`$ ($`\delta_{\mathrm{circ}} = \rho_{\mathrm{circ}}\sqrt{1 + \lvert\log\rho_{\mathrm{circ}}\rvert}`$) and gapless memory cost*

```math
0 < P_z = E - 12\pi L_{\mathrm{z}} \le C_{L_{\mathrm{z}}}(\delta_{\mathrm{circ}}^2 + \delta_{\mathrm{circ}}) \to 0 \qquad (\rho_{\mathrm{circ}} \downarrow 0),
```

   *while uniform chord distance between distinct classes remains $`2`$ (and rescaling the active interval into a fraction $`c \in (0, 1]`$ of $`L_{\mathrm{z}}`$ multiplies $`P_z`$ by $`1/c`$, achieving both mirror classes at every $`P_z > 0`$ with identical $`E, P, Q = 0`$; for non-holomorphic data at $`d = 2`$, relative $`\pm 1`$ remain distinguishable, so the minimality theorem is strictly scoped to the saturated holomorphic class).*

**Theorem 2.2 ($`\pi_1(\mathcal{P}_3) \cong \mathbb{Z}/6\mathbb{Z}`$, Identical Triple-Copy Homotopy, Pure-Rotation Conversion Selection, and Dynamic Non-Switching):**
*Let $`\mathcal{P}_3`$ be the space of rank-2 linear maps $`A : \mathbb{C}^3 \to \mathbb{C}^2`$ (modulo nonzero scalar) such that $`A(f_0, f_1, f_2)^{\mathsf{T}}`$ has no common zeros on $`X`$. Then:*

1. *(Exact fundamental group via smooth plane cubic.) The image $`C = \{[f(w_{\mathrm{c}})] : w_{\mathrm{c}} \in X\} \subset \mathbb{CP}^2`$ is a smooth plane cubic (separated by products of three shifts of the unique-zero theta function $`h(w_{\mathrm{c}}) = \sum_k e^{-\pi k^2 + 2\pi i k w_{\mathrm{c}}}`$, with no singular point since projection from a singularity would give a degree-1 map $`X \to S^2`$). Deforming $`C`$ through the smooth locus of a pencil to the Fermat cubic $`X_1^3 + X_2^3 + X_3^3 = 0`$ whose complement has the 3-sheeted simply connected cover $`Z = \{x^3 + y^3 + z^3 = 1\} \subset \mathbb{C}^3`$ proves $`\pi_1(\mathbb{CP}^2 \setminus C) \cong \mathbb{Z}/3\mathbb{Z}`$. Since $`A \mapsto [\ker A]`$ fibres $`\mathcal{P}_3`$ over $`\mathbb{CP}^2 \setminus C`$ with connected fibre $`PGL(2, \mathbb{C}) \simeq SO(3)`$ ($`\pi_1 \cong \mathbb{Z}/2\mathbb{Z}`$) and $`\nu_{\mathrm{ch}} : \pi_1(\mathcal{P}_3) \to \mathbb{Z}/6\mathbb{Z}`$ hits $`1`$, one obtains the exact isomorphism*

```math
\pi_1(\mathcal{P}_3) \cong \mathbb{Z}/6\mathbb{Z}.
```

2. *(Obstruction for $`k = 1, 2`$ vs identical triple homotopy for $`k = 3`$.) Reversing $`k`$ copies of $`\nu_{\mathrm{ch}} = 1`$ requires $`2k \equiv 0 \pmod{6}`$. For $`k = 1, 2`$, no smooth deformation — even non-holomorphic and at any $`\alpha \ge 0`$ — connects $`\gamma^k`$ to $`(\gamma^{-1})^k`$. For $`k = 3`$, **three literally identical copies** admit a smooth based homotopy $`\gamma^3 \simeq (\gamma^{-1})^3`$ inside $`\mathcal{P}_3`$; lifting horizontally, closing the $`SU(2)`$ defect smoothly on the third pause, and compressing all three blocks uniformly to match $`P_* \ge \max W(s)`$ yields a continuous path of exact $`\alpha = 0`$ traveling-wave initial data at constant $`P = (0, 0, P_*)`$, $`Q = 0`$, $`E = 12\pi L_{\mathrm{z}} + P_*`$ and exact sectionwise $`\int_X \mathbf{q} \equiv 0`$. Because the two endpoints carry distinct $`L_{\mathrm{z}}/3`$-factor invariants $`\pm 1 \pmod{6}`$, every smooth path between them **must break exact $`L_{\mathrm{z}}/3`$-periodicity** along the way.*
3. *(Conversion into opposite pure rotations and dynamic non-switching.) For an opposite-sign pair $`(\gamma, \gamma^{-1})`$ ($`\nu_{\mathrm{ch}} = 0`$), freeing sectionwise neutrality at fixed $`(E, P, Q = 0)`$ admits a smooth homotopy (for sufficiently large $`P`$) into two disjoint pure target rotations around an eigenvector $`e`$ of $`I_{\mathrm{mom}}`$ carrying opposite charges $`\pm 2\pi\lambda e`$. For a same-sign pair $`(\gamma, \gamma)`$ ($`\nu_{\mathrm{ch}} = \pm 2`$), complete conversion into pure rotations is **excluded** (pure rotations yield only $`\nu_{\mathrm{ch}} \in \{0, 3\} \pmod{6}`$), although adding an auxiliary opposite-rotation pair elsewhere on the period still allows local charged segments at fixed $`Q = 0`$. Finally, under actual PDE evolution at $`\Delta_{\mathrm{sat}} = 0`$, Theorem 2.1(1) **forbids spontaneous switching** even for $`k = 3`$, and by uniqueness of smooth Cauchy evolution exact $`L_{\mathrm{z}}/3`$-periodicity is also preserved above saturation unless broken in the initial data.*

### Tier II — Primary-JSON Verified Numerical Certificates (Tables 1–3)

*Table 1. Horizontal $`SU(2)`$ lift, conformal-boost closure ($`8`$ blocks of $`3`$ cyclic rectangles, $`L_{\mathrm{z}} = 97`$), work reversal symmetry, and curvature convergence on the degree-3 square-torus pencil (`packet_278/raw/lift.json`). Across both grids, lifted cross-sectional charge remains $`\le 4.472 \times 10^{-15}`$, while the $`N = 24`$ heights transferred verbatim to $`N = 48`$ retain a grid-controlled closure defect $`\le 1.955 \times 10^{-3}`$ (exact continuum closure is proved in Theorem 2.1(3)).*

| $`N`$ | Circle Work | Block Cost | Total $`P_z`$ | Reverse $`P_z`$ | Raw $`\max\lvert\langle\mathbf{q}\rangle\rvert`$ | Lifted $`\max\lvert\langle\mathbf{q}\rangle\rvert`$ | $`\min\lambda(I_{\mathrm{mom}})`$ | Pre-Close $`SU(2)`$ Defect | Post-Close Defect | Reverse Defect | Curv. Rel. Err. ($`0.02`$) | Curv. Rel. Err. ($`0.01`$) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `24` | `24.382093485` | `1.1024151514` | `33.201414697` | `33.201414697` | `1.8756619129` | `2.0546883663e-15` | `0.46812187681` | `0.79200700456` | `2.6305101063e-15` | `3.3681594001e-15` | `0.0017712138183` | `0.00052896628799` |
| `48` | `24.359738534` | `1.1024149208` | `33.179057901` | `33.179057901` | `1.875595942` | `4.4710771678e-15` | `0.46796404102` | `0.79245375875` | `0.0019540804025` | `0.0019540804025` | `0.0017712374064` | `0.00052897168338` |

*Table 2. Transverse derivative resolution along the primary circle (`packet_278/raw/lift.json` at $`N = 24`$ and `packet_278/raw/aperture.json` at $`N = 48, 72`$). The coarse $`24^2`$ grid fails the $`0.02`$ preregistered gate (worst node $`t = 0.45613203265`$, degree error $`0.11671592385`$, mixed flux $`0.78371899115`$, preserved verbatim), whereas $`48^2`$ ($`\le 2.538 \times 10^{-3}`$) and $`72^2`$ (degree error $`\le 4.935 \times 10^{-5}`$, mixed flux $`\le 2.513 \times 10^{-4}`$, lifted section charge $`\le 6.933 \times 10^{-15}`$) pass cleanly.*

| $`N`$ | Path Nodes | Max Degree Err. | Max Mixed Flux | $`\min D`$ | Max $`\lvert\langle\mathbf{q}\rangle\rvert`$ | Mean Circle Work | Resolution Gate |
|---|---|---|---|---|---|---|---|
| `24` | `192` | `0.11671592385` | `0.78371899115` | `1.0155908249` | `2.0546883663e-15` | `24.382093485` | `rejected (underresolved)` |
| `48` | `384` | `0.0025372263358` | `0.012522178902` | `1.0001823431` | `4.2117307173e-15` | `24.359738534` | `passed` |
| `72` | `384` | `4.9348077661e-05` | `0.00025126171781` | `1.0002066151` | `6.9328666601e-15` | `24.359523376` | `passed` |

*Table 3. Pointwise fixed $`\Pi`$ energy-excess identity across `4` spatial tangent matrices $`\times 3`$ momentum shifts $`\times 3`$ values of $`\alpha`$ (`packet_278/raw/lock.json`, `36` total rows; all `36` individual rows verified directly in `verify_paper_lxxv.py`). Every row satisfies $`D > 0`$, $`e - S_z - s_\perp + 1 = \text{gap} \ge 0`$ to $`\le 6.662 \times 10^{-15}`$, and $`0 \le e_\alpha(\Pi) - e_0(\Pi) \le \beta \max\{1, (\sqrt{\det G_{\mathrm{sp}}} - 1)^2\}`$.*

| $`\alpha`$ | Cases | $`\min D`$ | $`\max D`$ | Min Excess $`e - S_z - s_\perp + 1`$ | Max Excess | Max $`e_\alpha(\Pi) - e_0(\Pi)`$ | Max Analytic Bound |
|---|---|---|---|---|---|---|---|
| `0` | `12` | `0.16666666667` | `29.985007496` | `0` | `4.2152999652` | `0` | `0` |
| `0.003095` | `12` | `0.16565393829` | `30.641880142` | `0` | `4.2157465266` | `0.062449840087` | `0.11337330946` |
| `0.04` | `12` | `0.15427164479` | `36.971974434` | `0` | `4.2210694898` | `0.85436552777` | `1.365106088` |

---

<a id="p279"></a>
## 3. Open-Space Meridional Charge Transport, Four-Site Half-Shift Rigidity, and Quarter-Period Flat-Stop Obstruction (Package 279)

### Tier I — Exact Continuum Results

**Theorem 3.1 (Global Small-Data Open-Space Meridional Transport at Zero Energy Flux, Sharp Ratio Bound, and Cross-Pair Aperture Decay):**
*Let $`\alpha \ge 0`$ be arbitrary on open $`\mathbb{R}^3`$ (no periodic boundaries) with vacuum $`N = e_3`$ outside two disjoint balls of radius $`R_{\mathrm{b}} > 0`$ centered at $`\pm \tfrac{1}{2} d_{\mathrm{sep}} e_z`$ ($`d_{\mathrm{sep}} > 2 R_{\mathrm{b}}`$). In the local radial coordinate of each ball at $`t = 0`$, assign smooth compactly supported radial profiles $`f_{\mathrm{r}}(r), g_{\mathrm{r}}(r)`$ with $`\int_0^{R_{\mathrm{b}}} g_{\mathrm{r}}(r) r^2 dr = 0`$ along orthogonal meridians $`a = e_1`$ (upper ball) and $`a = \sigma e_2`$ (lower ball, $`\sigma = \pm 1`$):*

```math
N = e_3 \cos\bigl(\varepsilon f_{\mathrm{r}}(r)\bigr) + a \sin\bigl(\varepsilon f_{\mathrm{r}}(r)\bigr), \qquad \Pi = \varepsilon g_{\mathrm{r}}(r)\bigl[a \cos\bigl(\varepsilon f_{\mathrm{r}}(r)\bigr) - e_3 \sin\bigl(\varepsilon f_{\mathrm{r}}(r)\bigr)\bigr].
```

*Set $`h_{\mathrm{rad}}(u) = -\tfrac{1}{2} u f_{\mathrm{r}}(\lvert u\rvert) + \tfrac{1}{2}\int_{\lvert u\rvert}^{R_{\mathrm{b}}} s g_{\mathrm{r}}(s)\,ds`$ ($`\lvert u\rvert < R_{\mathrm{b}}`$, zero outside; $`\int h_{\mathrm{rad}} = 0`$), $`C_{\mathrm{ac}}(s) = \int h_{\mathrm{rad}}(u) h_{\mathrm{rad}}(u - s)\,du`$, and let $`m \ge 1`$ be the order of the first non-zero moment $`M_m = \int u^m h_{\mathrm{rad}}(u)\,du`$. Then:*

1. *(Initial pointwise axial neutrality, exact global small-data control, and zero energy flux across $`z = 0`$.) At $`t = 0`$, $`q_3 = j_{3,i} \equiv 0`$ pointwise everywhere, total $`\mathbf{Q} = \mathbf{P} = 0`$, and each ball alone produces zero axial current even nonlinearly (by meridional reflection). Writing $`N = (Y_1, Y_2, \sqrt{1 - \lvert Y\rvert^2})`$, the full PDE has both quasilinear form $`\Box Y = B^{\mu\nu}(Y, \partial Y)\partial_{\mu\nu} Y + G(Y, \partial Y)`$ ($`B = O(\lvert\partial Y\rvert^2)`$, $`G = O(\lvert Y\rvert \lvert\partial Y\rvert^2)`$) and exact divergence form $`\Box Y = \partial_\mu A^\mu`$ ($`A = O((\lvert Y\rvert^2 + \lvert\partial Y\rvert^2)\lvert\partial Y\rvert)`$, from the Noether currents in the $`(3, i)`$-planes). Commuting with Klainerman vector fields $`Z^I`$ (translations, rotations, boosts, scaling) up to $`\lvert I\rvert \le 12`$ gives $`U(t) = \sum_{\lvert I\rvert \le 12}(\|Z^I Y\|_2 + \|\partial Z^I Y\|_2) \le C_0 \varepsilon + C_1 \int_0^t U(s)^3/(1 + s)^2\,ds`$, closing globally for sufficiently small $`\varepsilon > 0`$ with $`D = 1 + O(\varepsilon^2) > 0`$ and*

```math
\sum_{\lvert I\rvert \le 10}\Bigl(\|Z^I(Y - \varepsilon W)\|_2 + \|\partial Z^I(Y - \varepsilon W)\|_2\Bigr) \le C\varepsilon^3,
```

   *where $`\varepsilon W`$ solves $`\Box W = 0`$. By $`z`$-reflection paired with meridian swap, $`S_z \equiv 0`$ **identically on $`z = 0`$ for all $`t`$: axial charge crosses $`z = 0`$ at identically zero net energy flux.** Integrating the absolutely integrable plane current $`\lvert j_{3,z}\rvert \le C\varepsilon^2 / [r(1 + t + r)^2(1 + \lvert t - r\rvert)]`$ ($`r \ge 1`$) yields exact asymptotic transfer*

```math
Q_+ = \lim_{t \to \infty} \int_{z > 0} q_3 = \lim_{r \to \infty} \int_0^\infty\!\int_{S_r^+} j_3 \cdot n\,dS\,dt = \frac{4\pi\sigma\varepsilon^2}{d_{\mathrm{sep}}} \int h_{\mathrm{rad}}^2\,du + O(\varepsilon^4), \qquad Q_- = -Q_+,
```

   *while inside every subluminal ball $`r \le v t`$ ($`0 < v < 1`$), both axial charge and energy vanish as $`t \to \infty`$ (no static remnant left behind).*
2. *(Equatorial-belt angular distribution, sharp ratio bound, and zero stretched-work infimum.) At leading order, the outgoing angular flux density per unit solid angle is $`F^{(2)}(n) = -2\sigma C'_{\mathrm{ac}}(d_{\mathrm{sep}}\mu_{\mathrm{z}})`$ ($`\mu_{\mathrm{z}} = n_z`$), supported strictly in the equatorial belt $`\lvert\mu_{\mathrm{z}}\rvert < 2 R_{\mathrm{b}} / d_{\mathrm{sep}}`$ (so axial viewing misses it completely). Even moments vanish identically; odd angular moments satisfy $`\int_{S^2} \mu_{\mathrm{z}}^j F^{(2)}\,d\Omega = \frac{4\pi\sigma j}{d_{\mathrm{sep}}^{j+1}} \int s^{j-1} C_{\mathrm{ac}}(s)\,ds`$, where the autocorrelation moment $`\int s^k C_{\mathrm{ac}}(s)\,ds`$ vanishes for $`k < 2m`$ and equals $`(-1)^m \binom{2m}{m} M_m^2`$ at $`k = 2m`$, so the odd angular moments vanish for $`j < 2m + 1`$ (in particular zero dipole $`j = 1`$) and equal $`\frac{4\pi\sigma(2m + 1)}{d_{\mathrm{sep}}^{2m + 2}} (-1)^m \binom{2m}{m} M_m^2`$ at $`j = 2m + 1`$ (reversing sign between pure-rest $`m = 1`$ and pure-velocity $`m = 2`$ starts at fixed hemisphere sign $`\sigma`$). Total energy $`E = 8\pi\varepsilon^2 \int \lvert h'_{\mathrm{rad}}\rvert^2\,du + O(\varepsilon^4)`$ satisfies the sharp first-harmonic ratio bound (taking $`\varepsilon \to 0`$ first for fixed shape, then approximating $`\sin(\pi u/R_{\mathrm{b}})`$ in $`H_0^1`$)*

```math
\frac{\lvert Q_+\rvert}{E} \le \frac{R_{\mathrm{b}}^2}{2\pi^2 d_{\mathrm{sep}}} + O(\varepsilon^2).
```

   *Under spatial stretching by $`B_{\mathrm{sc}} \ge 1`$ ($`f_{\mathrm{r}}(r/B_{\mathrm{sc}}), B_{\mathrm{sc}}^{-1} g_{\mathrm{r}}(r/B_{\mathrm{sc}})`$) with $`\varepsilon = c / B_{\mathrm{sc}}`$, all Klainerman remainders are uniform in $`B_{\mathrm{sc}}`$, giving finite nonzero $`Q_+`$ at energy $`O(B_{\mathrm{sc}}^{-1}) \to 0`$ (zero energy infimum at fixed transferred charge as aperture and collection time grow).*
3. *(Open four-pair lateral aperture kernel.) For four pairs placed at the corners $`(\pm A/2, \pm A/2)`$ ($`A > 2 R_{\mathrm{b}}`$) with uniform vacuum $`e_3`$ and alternating orientations $`s_i = \mathrm{sgn}(x_i)`$, $`t_j = \mathrm{sgn}(y_j)`$, spatial reflections preserve exact neutral vector sums on all symmetric windows; flipping one upper meridian leaves the initial stress-energy tensor unchanged and yields $`Q_+ = \varepsilon^2 \sum_{i,j} s_i t_j K_{\mathrm{ap}}(\rho_{ij}, d_{\mathrm{sep}}) + O(\varepsilon^4)`$, where for transverse offset $`\rho_\perp > 2 R_{\mathrm{b}}`$ and $`l_{\mathrm{pair}} = \sqrt{\rho_\perp^2 + d_{\mathrm{sep}}^2}`$,*

```math
K_{\mathrm{ap}}(\rho_\perp, d_{\mathrm{sep}}) = 4 d_{\mathrm{sep}} \int_{-2 R_{\mathrm{b}}}^{2 R_{\mathrm{b}}} \frac{C_{\mathrm{ac}}(s)\,ds}{(l_{\mathrm{pair}}^2 - s^2)\sqrt{\rho_\perp^2 - s^2}} = \frac{4 d_{\mathrm{sep}} (-1)^m \binom{2m}{m} M_m^2}{\rho_\perp^{3 + 2m}} \sum_{k = 0}^m \binom{2k}{k} 4^{-k} + O\bigl(\rho_\perp^{-5 - 2m}\bigr)
```

   *(taking the $`\varepsilon^2`$ coefficient first, then large $`\rho_\perp`$). For $`h_{\mathrm{rad}} = b^{(m)}`$ with smooth non-negative compactly supported $`b \not\equiv 0`$, the sign $`(-1)^m`$ holds strictly for **every** $`\rho_\perp > 2 R_{\mathrm{b}}`$ ($`m = 1`$: negative $`\rho_\perp^{-5}`$; $`m = 2`$: positive $`\rho_\perp^{-7}`$). This is a geometric charge-transfer dependence, not a static force law.*

**Theorem 3.2 (Local Vector Obstruction, Four-Site Half-Shift Rigidity, Quarter-Period Flat-Stop Theorem, and Cell-Charge Energy Cost):**
*Let $`\alpha \ge 0`$. Then:*

1. *(Pointwise/small-ball obstruction.) If $`\int_B \mathbf{q} = 0`$ on every arbitrarily small ball over a time interval, continuity gives $`\mathbf{q} = 0`$, and strict positivity of $`M`$ on $`T_N S^2`$ forces $`N_t = 0`$ identically (no motion); similarly zero small-ball $`\mathbf{j}_i`$ forces all spatial derivatives to vanish.*
2. *(Four-site half-shift converse and mandatory $`d \equiv 2 \pmod{4}`$.) On a transverse torus $`2 A_{\mathrm{half}} \times 2 A_{\mathrm{half}}`$ with two independent half-shifts and four-site orbit $`N_{s_1 s_2}`$ ($`s_1, s_2 \in \{\pm 1\}`$), assume on an open spacetime region*

```math
\sum_{s_1, s_2 = \pm 1} N_{s_1 s_2} = \sum_{s_1, s_2 = \pm 1} \mathbf{q}_{s_1 s_2} = \sum_{s_1, s_2 = \pm 1} (\mathbf{j}_i)_{s_1 s_2} = 0 \qquad (i = x, y, z).
```

   *The first identity forces the orthogonal decomposition $`N_{s_1 s_2} = s_1 a + s_2 b + s_1 s_2 c`$ ($`\lvert a\rvert^2 + \lvert b\rvert^2 + \lvert c\rvert^2 = 1`$). On the non-collinear locus, decomposing $`v_{s_1 s_2, \mu} = w_{s_1 s_2, \mu} + \Omega_\mu \times N_{s_1 s_2}`$ and using uniform monotonicity of $`\mathcal{A}(v)_\mu = M(v) v_\mu`$ in a derivative ball uniform across all $`\beta = \alpha/(1 + 2\alpha) \in [0, 1/2]`$ yields $`\tfrac{1}{2}\sum \lvert v - w\rvert^2 \le \sum (\mathcal{A}(v) - \mathcal{A}(w))\cdot (\Omega_\mu \times N_{s_1 s_2}) = 0`$, forcing $`\Omega_\mu \equiv 0`$. Thus on any connected dense non-collinear locus, the three orthogonal frame lines are constant, the two half-shifts act as $`\pi`$-rotations around $`b`$ and $`a`$, and on a complete connected transverse torus the degree and energy per unit length MUST satisfy*

```math
d \equiv 2 \pmod{4}, \qquad E_X \ge 4\pi \lvert d\rvert + \frac{\alpha}{1 + 2\alpha} \frac{(4\pi d)^2}{4 A_{\mathrm{half}}^2},
```

   *with benchmark realization $`p = (\cos\xi_y, \cos\xi_x, \sin\xi_x \sin\xi_y)/\sqrt{1 + \cos^2\xi_x \cos^2\xi_y}`$, $`(\xi_x, \xi_y) = \pi(x, y)/A_{\mathrm{half}}`$ ($`d = \pm 2`$). Placing four rotated copies of the $`g_{\mathrm{r}} = 0`$ pair on wide constant-colour caps preserves exact four-site cancellation globally while a single-cap meridian flip releases $`-2s \cdot 4\pi\varepsilon^2 \|h_{\mathrm{rad}}\|_2^2 / d_{\mathrm{sep}} + O_T(\varepsilon^4)`$ within the finite causal window $`T > d_{\mathrm{sep}}/2 + R_{\mathrm{b}}`$ before boundary contact.*
3. *(Quarter-period lightlike flat-stop theorem.) For any exact single-phase lightlike wave $`N = n(p \cdot x)`$ ($`p \neq 0`$ null, $`2\pi`$-periodic smooth $`n`$, exact at all $`\alpha \ge 0`$) satisfying $`\sum_{r = 0}^3 n(\theta + r\pi/2) = 0`$ and $`\sum_{r = 0}^3 n(\theta + r\pi/2) \times n'(\theta + r\pi/2) = 0`$ for all $`\theta`$ (with **no** derivative smallness required), positive-definiteness of $`I_3 - a a^{\mathsf{T}} - b b^{\mathsf{T}} - c c^{\mathsf{T}}`$ fixes the three axes on every non-collinear interval, while the quarter-period shift acts as $`(a, b, c) \mapsto (-a, -c, b)`$; avoiding contradiction forces the existence of a collinear flat-stop angle $`\theta`$ where*

```math
n^{(k)}(\theta + r\pi/2) = 0 \qquad (r = 0, 1, 2, 3,\; \forall k \ge 1).
```

   *In particular, no real-analytic periodic curve (and no finite trigonometric polynomial) satisfies quarter-period joint cancellation, sharply distinguishing cyclic quarter-period sampling from two independent half-shifts.*
4. *(Quadratic cell-charge cost without infrared divergence.) For any fixed non-constant smooth periodic static map $`N`$ with cell $`U`$ and strictly positive inertia $`I_U = \int_U J_N^{\mathsf{T}} M(0) J_N > 0`$ ($`J_N w = w \times N`$), assigning small cell integrals $`b_l = \int_{U_l} \mathbf{q}`$ ($`\sum_l b_l = 0`$) at fixed $`N`$, exact $`\mathbf{P} = 0`$, and free canonical momenta $`\Pi`$ gives, uniformly in the number of periods as $`\delta = \max_l \lvert b_l\rvert \to 0`$,*

```math
\inf_\Pi \bigl(E[N, \Pi] - E[N, 0]\bigr) = \frac{1}{2} \sum_l b_l^{\mathsf{T}} I_U^{-1} b_l + o\!\left(\sum_l \lvert b_l\rvert^2\right),
```

   *proved by strict velocity convexity of $`\mathcal{L}_\alpha`$ (lower bound) and collar-mollified competitors $`\Pi_l = \chi M(0) J_N I_\chi^{-1} b_l`$ (upper bound). Thus sinusoidal cell-charge modulations carry finite positive cost per unit $`\sum \lvert b_l\rvert^2`$ with **no** $`k^{-2}`$ long-wavelength divergence under free canonical momenta. Furthermore, varying the relative angle between initial velocity meridians at $`f_{\mathrm{r}} = 0`$ scales $`Q_+`$ continuously by $`\sin\delta`$ at zero energy cost and identical $`N, e, S, \mathbf{Q} = 0`$.*

### Tier II — Primary-JSON Verified Numerical Certificates (Tables 4–8)

*Table 4. Open-space two-ball meridional transport at $`R_{\mathrm{b}} = 1, d_{\mathrm{sep}} = 3, \sigma = +1`$ (`packet_279/raw/rays.json`, $`\varepsilon^2`$ coefficients). At $`N = 160`$, plane-vs-hemisphere agreement is $`\le 1.794 \times 10^{-14}`$ ($`m = 1`$) and $`\le 6.984 \times 10^{-14}`$ ($`m = 2`$), the dipole moment vanishes to $`\le 1.401 \times 10^{-14}`$ ($`m = 1`$) and $`\le 1.330 \times 10^{-12}`$ ($`m = 2`$), the $`\mu_{\mathrm{z}}^3`$ moment vanishes for $`m = 2`$ to $`\le 4.251 \times 10^{-13}`$, and both ratios $`Q_+/E`$ lie strictly below the sharp analytic cap $`1/(6\pi^2) \approx 0.016886863940`$.*

| $`N`$ | $`m`$ | $`E_{\mathrm{init}}`$ | $`E_{\mathrm{out}}`$ | Plane Flux | Hemisphere $`Q_+`$ | Ratio $`Q_+/E`$ | $`\mu_{\mathrm{z}}`$ Moment | $`\mu_{\mathrm{z}}^3`$ Moment | $`\mu_{\mathrm{z}}^5`$ Moment |
|---|---|---|---|---|---|---|---|---|---|
| `96` | `1` | `2012.001917` | `2012.001917` | `12.677213414` | `12.677213415` | `0.0063007958927` | `3.475041942e-11` | `-1.3558726554` | `-0.47640434633` |
| `96` | `2` | `594804.3528` | `594804.3528` | `335.33365283` | `335.33365024` | `0.00056377134542` | `-1.8900643894e-07` | `-7.8203149512e-10` | `3.0130503452` |
| `160` | `1` | `2012.001917` | `2012.001917` | `12.677213414` | `12.677213414` | `0.0063007958926` | `-1.4008039452e-14` | `-1.3558726554` | `-0.47640434633` |
| `160` | `2` | `594804.35282` | `594804.35282` | `335.33365283` | `335.33365283` | `0.00056377134976` | `1.3298251389e-12` | `-4.2509051834e-13` | `3.0130503452` |

*Table 5. Cross-pair lateral aperture kernel $`K_{\mathrm{ap}}(\rho_\perp, d_{\mathrm{sep}})`$ at $`N = 160`$ (`packet_279/raw/rays.json`), confirming exact sign $`(-1)^m`$ across every $`\rho_\perp \in [4, 32]`$ and asymptotic convergence to $`\rho_\perp^{-5}`$ ($`m = 1`$) and $`\rho_\perp^{-7}`$ ($`m = 2`$).*

| $`N`$ | $`m`$ | $`\rho_\perp`$ | Direct Integral | Moment-Subtracted $`K_{\mathrm{ap}}`$ | Leading Asymptotic | Ratio $`K_{\mathrm{ap}}/\mathrm{Lead}`$ |
|---|---|---|---|---|---|---|
| `160` | `1` | `4` | `-0.028151374589` | `-0.028151374589` | `-0.051208888651` | `0.54973609719` |
| `160` | `1` | `5.6568542495` | `-0.0064414903606` | `-0.0064414903606` | `-0.0090525381056` | `0.71156732902` |
| `160` | `1` | `8` | `-0.0013330804046` | `-0.0013330804046` | `-0.0016002777703` | `0.83303063338` |
| `160` | `1` | `11.313708499` | `-0.00025729235431` | `-0.00025729235431` | `-0.0002828918158` | `0.90950794594` |
| `160` | `1` | `16` | `-4.7647922926e-05` | `-4.7647922926e-05` | `-5.0008680323e-05` | `0.95279304748` |
| `160` | `1` | `32` | `-1.5437122742e-06` | `-1.5437122742e-06` | `-1.5627712601e-06` | `0.98780436625` |
| `160` | `2` | `4` | `0.02437421152` | `0.024374211519` | `0.04800833311` | `0.50770793194` |
| `160` | `2` | `5.6568542495` | `0.0028371060293` | `0.0028371060293` | `0.004243377237` | `0.66859623146` |
| `160` | `2` | `8` | `0.00030095751161` | `0.00030095751159` | `0.00037506510243` | `0.80241405997` |
| `160` | `2` | `11.313708499` | `2.9542442408e-05` | `2.95424424e-05` | `3.3151384664e-05` | `0.89113751054` |
| `160` | `2` | `16` | `2.7623273739e-06` | `2.7623273712e-06` | `2.9301961127e-06` | `0.9427107487` |
| `160` | `2` | `32` | `2.2551029874e-08` | `2.2551029529e-08` | `2.289215713e-08` | `0.98509849466` |

*Table 6. Open-space four-pair square cancellation and single-corner meridian flip across $`N \in \{96, 160\}`$, $`m \in \{1, 2\}`$, $`A \in \{4, 8\}`$ (`packet_279/raw/rays.json`), confirming exact opposite-sign response between corners $`(+, +)`$ and $`(+, -)`$.*

| $`N`$ | $`m`$ | $`A`$ | Neutral Square | Corner Flip $`(+, +)`$ | Corner Flip $`(+, -)`$ |
|---|---|---|---|---|---|
| `96` | `1` | `4` | `0` | `-25.36730981` | `25.36730981` |
| `96` | `1` | `8` | `1.7763568394e-15` | `-25.354941414` | `25.354941414` |
| `96` | `2` | `4` | `0` | `-670.66162626` | `670.66162626` |
| `96` | `2` | `8` | `0` | `-670.66724139` | `670.66724139` |
| `160` | `1` | `4` | `0` | `-25.36730981` | `25.36730981` |
| `160` | `1` | `8` | `0` | `-25.354941414` | `25.354941414` |
| `160` | `2` | `4` | `0` | `-670.66163145` | `670.66163145` |
| `160` | `2` | `8` | `0` | `-670.66724657` | `670.66724657` |

*Table 7. Finite-amplitude $`\varepsilon = 0.01`$ initial-slice energy diagnostic (`packet_279/raw/starts.json` and `packet_279/raw/composite.json`). For $`m = 2`$, global $`N = 96, 160`$ Gauss–Legendre rules are intentionally preserved as underresolved (relative error $`> 4.751 \times 10^{-5}`$ at $`N = 160`$), whereas composite rules $`64 \times 32`$ and $`128 \times 32`$ agree to $`\le 2.871 \times 10^{-16}`$ with $`\min D > 0`$ and $`\max\lvert u\rvert < 1`$ (initial slice only; finite-amplitude evolution is not claimed).*

| $`m`$ | $`\alpha`$ | Global $`N=96`$ | Global $`N=160`$ | Composite $`64\times 32`$ | Composite $`128\times 32`$ | $`\min D`$ ($`128\times 32`$) | $`\max\lvert u\rvert`$ ($`128\times 32`$) |
|---|---|---|---|---|---|---|---|
| `1` | `0` | `0.19333753269` | `0.19333753269` | `0.19333753269` | `0.19333753269` | `1` | `0` |
| `1` | `0.003095` | `0.19338590313` | `0.19338590313` | `0.19338590313` | `0.19338590313` | `1` | `0` |
| `1` | `0.04` | `0.19391995187` | `0.19391995187` | `0.19391995187` | `0.19391995187` | `1` | `0` |
| `2` | `0` | `16.086736235` | `16.075214394` | `16.076058736` | `16.076058736` | `0.0084516871024` | `0.99576518964` |
| `2` | `0.003095` | `16.093937548` | `16.082419225` | `16.083257528` | `16.083257528` | `0.0083582574111` | `0.99581210205` |
| `2` | `0.04` | `16.174692415` | `16.163214193` | `16.1639822` | `16.1639822` | `0.0073538535065` | `0.99631628838` |

*Table 8. Four-site half-shift degree $`\pm 2`$ torus benchmark at $`A_{\mathrm{half}} = \pi`$ across $`N \in \{32, 64\}`$, orientation signs $`\pm 1`$, and $`\alpha \in \{0, 0.003095, 0.04\}`$ (`packet_279/raw/cells.json`). Across all `12` rows, degree error is $`\le 6.379 \times 10^{-12}`$, all six four-site vector sums vanish to $`\le 2.221 \times 10^{-15}`$, $`\min D > 1`$, and $`E_X > 8\pi + 16\alpha/(1 + 2\alpha)`$.*

| $`N`$ | Orient. Sign | $`\alpha`$ | Degree $`d`$ | Energy $`E_X`$ | $`\min D`$ | $`\max\lvert\mathbf{q}\rvert`$ | Max 4-Site Sum Err. |
|---|---|---|---|---|---|---|---|
| `32` | `1` | `0` | `-2` | `26.778272766` | `1.013783419` | `0.34295643529` | `1.2212453271e-15` |
| `32` | `1` | `0.003095` | `-2` | `26.847786415` | `1.013783419` | `0.34494697478` | `1.3322676296e-15` |
| `32` | `1` | `0.04` | `-2` | `27.615273171` | `1.013783419` | `0.36692413624` | `1.5543122345e-15` |
| `32` | `-1` | `0` | `2` | `26.778272766` | `1.013783419` | `0.34295643529` | `1.2212453271e-15` |
| `32` | `-1` | `0.003095` | `2` | `26.847786415` | `1.013783419` | `0.34494697478` | `1.3322676296e-15` |
| `32` | `-1` | `0.04` | `2` | `27.615273171` | `1.013783419` | `0.36692413624` | `1.5543122345e-15` |
| `64` | `1` | `0` | `-2` | `26.778272766` | `1.0034216259` | `0.34299461188` | `1.7763568394e-15` |
| `64` | `1` | `0.003095` | `-2` | `26.847786415` | `1.0034216259` | `0.34498575986` | `1.5543122345e-15` |
| `64` | `1` | `0.04` | `-2` | `27.615273171` | `1.0034216259` | `0.36696963961` | `2.2204460493e-15` |
| `64` | `-1` | `0` | `2` | `26.778272766` | `1.0034216259` | `0.34299461188` | `1.7763568394e-15` |
| `64` | `-1` | `0.003095` | `2` | `26.847786415` | `1.0034216259` | `0.34498575986` | `1.5543122345e-15` |
| `64` | `-1` | `0.04` | `2` | `27.615273171` | `1.0034216259` | `0.36696963961` | `2.2204460493e-15` |

---

<a id="p280"></a>
## 4. Dispersionless Background Arrest, Fixed-Budget Sign Asymmetry, Dual-Polarization Readout, and Volume / Positive $`\alpha`$ Obstructions (Package 280)

### Tier I — Exact Continuum Results

**Theorem 4.1 (Exact Dispersionless Background Arrest, Hodograph Split, Sharp Fixed-Budget Infimum, and Dual-Polarization Probe Readout at $`\alpha = 0`$):**
*Let $`\alpha = 0`$ on the equatorial great circle $`N = (\cos\phi, \sin\phi, 0)`$ with $`u_\phi = \phi_t`$, $`w_\phi = -\phi_z`$, $`r_\phi = \sqrt{1 + w_\phi^2 - u_\phi^2} > 0`$, $`q_\phi = u_\phi/r_\phi`$, $`j_\phi = w_\phi/r_\phi`$, $`p_\phi = S_z = q_\phi w_\phi`$, $`h_{\mathrm{bg}} = e + 1 = \sqrt{(1 + q_\phi^2)(1 + w_\phi^2)}`$, and moving rotor background $`\phi_0 = t - k_{\mathrm{bg}} z`$ ($`0 < k_{\mathrm{bg}} < 1`$, rest-frame rate $`\sqrt{1 - k_{\mathrm{bg}}^2}`$, background values $`(r_0, q_0, j_0, p_0, h_0) = (k_{\mathrm{bg}}, 1/k_{\mathrm{bg}}, 1, 1, k_{\mathrm{bg}} + 1/k_{\mathrm{bg}})`$). Denote by $`E, Q, P, \Theta_{\mathrm{sl}}`$ the spatial integrals of $`h_{\mathrm{bg}} - h_0`$, $`q_\phi - 1/k_{\mathrm{bg}}`$, $`p_\phi - 1`$, $`w_\phi - k_{\mathrm{bg}}`$ per unit transverse area, and set $`v_{\mathrm{esc}} = 2 k_{\mathrm{bg}}/(1 + k_{\mathrm{bg}}^2)`$, $`\gamma_{\mathrm{bg}} = (1 - k_{\mathrm{bg}}^2)/(1 + k_{\mathrm{bg}}^2)`$, and co-moving generator work $`\mathcal{B}_{\mathrm{bg}} = E - k_{\mathrm{bg}} P - (1 - k_{\mathrm{bg}}^2) Q`$. Then:*

1. *(Exact dispersionless arrest and hodograph separation.) Every smooth profile $`w_\phi(z) > 0`$ with compactly supported $`w_\phi - k_{\mathrm{bg}}`$ defines an exact dispersionless arrested solution $`\phi = t - k_{\mathrm{bg}} z - \int_{ -\infty}^z (w_\phi - k_{\mathrm{bg}})\,dz'`$ with $`r_\phi = w_\phi`$, $`q_\phi = 1/w_\phi`$, $`j_\phi = p_\phi = 1`$, $`h_{\mathrm{bg}} = w_\phi + 1/w_\phi`$ (background current continues flowing through the stationary profile). For any smooth compactly supported equatorial Cauchy data with energy coordinate $`d\sigma = h_{\mathrm{bg}}\,dz`$ and unit tangents $`F' = (1 + p_\phi, q_\phi - w_\phi)/h_{\mathrm{bg}}`$, $`G' = (1 - p_\phi, -q_\phi - w_\phi)/h_{\mathrm{bg}}`$ satisfying $`\min F'_z + \min G'_z > 0`$, the exact global smooth graph solution*

```math
(z, \phi)(t, \sigma) = \tfrac{1}{2}\bigl[F(\sigma + t) + G(\sigma - t)\bigr]
```

   *splits cleanly after finite time into stationary $`F`$ (velocity $`0`$) and escaping $`G`$ (velocity $`v_{\mathrm{esc}}`$) separated by a flat background-density plateau, with exact branch budgets*

```math
Q_F = \tfrac{1}{2}\bigl(E + Q - \Theta_{\mathrm{sl}} - P/k_{\mathrm{bg}}\bigr), \qquad \Theta_F = \tfrac{1}{2}\bigl(E - Q + \Theta_{\mathrm{sl}} - k_{\mathrm{bg}} P\bigr), \qquad E_F = E - \tfrac{1}{2}\bigl(k_{\mathrm{bg}} + 1/k_{\mathrm{bg}}\bigr) P, \qquad P_F = 0,
```

   *and $`G`$-budgets by subtraction ($`E_G = P/v_{\mathrm{esc}}`$). In particular, from neutral initial data $`q_\phi \equiv 1/k_{\mathrm{bg}}`$, $`w_\phi = k_{\mathrm{bg}} + a b'(z/L)`$ ($`Q = P = \Theta_{\mathrm{sl}} = 0`$, $`E > 0`$ by strict convexity of $`h_{\mathrm{bg}}`$ in $`w_\phi`$):*

```math
(E_F, Q_F, \Theta_F, P_F) = (E, E/2, E/2, 0), \qquad (E_G, Q_G, \Theta_G, P_G) = (0, -E/2, -E/2, 0),
```

   *with strictly positive co-moving generator work $`\mathcal{B}_F = (1 + k_{\mathrm{bg}}^2) E/2`$ and $`\mathcal{B}_G = (1 - k_{\mathrm{bg}}^2) E/2`$; a negative stationary charge $`Q_F < 0`$ from $`Q = P = \Theta_{\mathrm{sl}} = 0, E > 0`$ is impossible. Requiring exact identical return of $`(N, \Pi)`$ on the intermediate plateau is equivalent to $`\Theta_F = 2\pi n`$, giving $`E = 4\pi n, Q_F = 2\pi n`$ ($`n = 1, 2, \dots`$, achieved by length rescaling $`L`$, not selected by the PDE).*
2. *(Sharp fixed-budget infimum and sign asymmetry.) Across all smooth equatorial data on arbitrarily long intervals (and extending to free latitude $`K = e_3 \times N`$, $`a_{\mathrm{lat}} = \lvert K\rvert`$, $`N_z = -w_\phi K + \lambda_{\mathrm{lat}} e_f`$ with unit meridional tangent $`e_f`$, and transverse derivatives in the neighbourhood $`0 < w_\phi < 1`$, $`0 < \gamma_{\mathrm{bg}} w_\phi < v_{\mathrm{esc}}`$ via the corrected tangent-determinant formula $`(b - c w_\phi)^2 + (1 - a_{\mathrm{lat}}^2)\{1 - (b - c w_\phi)^2 + c^2 \lambda_{\mathrm{lat}}^2\}`$ for both supporting planes $`(b, c) \in \{(0, 1), (v_{\mathrm{esc}}, \gamma_{\mathrm{bg}})\}`$),*

```math
E_{\inf}(Q, P, \Theta_{\mathrm{sl}}) = \max\bigl\{Q + \Theta_{\mathrm{sl}},\; v_{\mathrm{esc}} P + \gamma_{\mathrm{bg}}(Q - \Theta_{\mathrm{sl}})\bigr\},
```

   *with sharpness proved by small-amplitude covariance competitors using $`B_{\mathrm{cov}} = P - k_{\mathrm{bg}} Q - \Theta_{\mathrm{sl}}/k_{\mathrm{bg}} = \int (q_\phi - 1/k_{\mathrm{bg}})(w_\phi - k_{\mathrm{bg}})\,dz`$. At $`P = \Theta_{\mathrm{sl}} = 0`$ and $`q_* > 0`$, the two signs are sharply asymmetric: $`Q = +q_*`$ yields $`E_{\inf} = q_*`$, $`\mathcal{B}_{\inf} = k_{\mathrm{bg}}^2 q_*`$ (attained by a continuous stationary family), whereas $`Q = -q_*`$ yields $`E_{\inf} = -\gamma_{\mathrm{bg}} q_*`$, $`\mathcal{B}_{\inf} = \gamma_{\mathrm{bg}} k_{\mathrm{bg}}^2 q_*`$ (unattained in the equator because equality would force $`P = v_{\mathrm{esc}} E`$). For $`Q = 2\pi, P = 0`$, the $`\Theta_{\mathrm{sl}} = 0`$ stationary profile has $`E = 2\pi`$ — half the lab excess energy of the $`E_F = 4\pi, \Theta_F = 2\pi`$ neutral-start remnant.*
3. *(Dual-polarization linear probe transmission.) On any stationary profile with $`0 < w_\phi < 1`$, equatorial phase ($`\psi`$) and latitude ($`f`$) linear fluctuations decouple by latitude reflection with quadratic Lagrangian $`\mathcal{L}_2 = \tfrac{1}{2}(A y_t^2 + 2 B y_t y_z - C_0 y^2 - C_1 \lvert\nabla_\perp y\rvert^2)`$ (zero $`y_z^2`$ coefficient from the inverse induced metric). Every probe of frequency $`\nu_{\mathrm{pr}} \neq 0`$ and transverse wavevector $`p_\perp`$ transmits strictly rightward ($`+z`$) with full amplitude recovery and phase shift relative to the uniform background*

```math
\Phi_{\mathrm{pr}} = \frac{1}{2}\left[\nu_{\mathrm{pr}} E_F - \frac{\lvert p_\perp\rvert^2 \Theta_F + \mathbf{1}_f (Q_F - \Theta_F)}{\nu_{\mathrm{pr}}}\right].
```

   *On the neutral-start arrested remnant ($`Q_F = \Theta_F = E/2`$), **both linear polarizations receive the identical phase shift** $`\Phi_{\mathrm{pr}} = \tfrac{E}{2}(\nu_{\mathrm{pr}} - \lvert p_\perp\rvert^2/(2\nu_{\mathrm{pr}}))`$ at every $`\nu_{\mathrm{pr}} \neq 0`$ and $`p_\perp`$ (on-axis group delay $`E/2 = Q_F`$), whereas a $`\Theta_{\mathrm{sl}} = 0`$ prepared state of equal $`Q`$ splits latitude minus phase by $`-Q/(2\nu_{\mathrm{pr}})`$.*

**Theorem 4.2 (Volume-Confinement Virial Obstruction at $`\alpha = 0`$, Positive $`\alpha`$ Shock Steepening, and Corotating Axial-Tail Exclusion):**

1. *(Longitudinal-stress virial obstruction at $`\alpha = 0`$.) On $`X \times \mathbb{R}_z`$ or open $`\mathbb{R}^3`$ at $`\alpha = 0`$, let $`H_{\mathrm{vir}} = I_2 - U U^{\mathsf{T}} + X_x X_x^{\mathsf{T}} + X_y X_y^{\mathsf{T}}`$ ($`U = N_t, X_i = N_i`$) and $`A_{\mathrm{vir}} = \det H_{\mathrm{vir}}`$, so $`T_{zz} = 1 - A_{\mathrm{vir}}/\sqrt{D}`$. For any smooth solution with $`D > 0`$, stationary or $`T`$-periodic stress-energy tensor, integrable stress deviation from the background over a period, and $`\lvert N_t\rvert \le 1`$ everywhere (including all corotating equilibria $`N = R_3(t) m(x, y, z)`$ of arbitrary amplitude), multiplying $`\partial_t S_z + \partial_j(T_{jz} - \delta_{jz}) = 0`$ by cut-off $`z`$ gives $`\int A_{\mathrm{vir}}/\sqrt{D} = 0`$, hence $`A_{\mathrm{vir}} \equiv 0`$. Writing $`X_i = b_i V`$ ($`V = N \times U`$, $`U_i = h_i V`$, $`U_t = -N + \kappa V`$) gives $`\partial_t \lvert b\rvert^2 = 0`$, $`b_x h_y = b_y h_x`$, and simultaneously $`\kappa b_i = 0, \partial_i \kappa = b_i`$ on $`\{\lvert b\rvert > 0\}`$, forcing $`X_x = X_y \equiv 0`$ **everywhere** (exact background on open $`\mathbb{R}^3`$ up to global $`SO(3)`$ rotation unless asymptotic field localization is imposed). On the cylinder, additionally assuming uniform-in-period approach to background up to second derivatives at one end and $`c < 0`$ ($`N_z = c U + d V`$) uses the sphere curvature balance*

```math
\partial_z\bigl(\kappa^2/2\bigr) + \frac{h_{\mathrm{bg}}}{2} \partial_t\bigl(\kappa^2/2\bigr) = \kappa d = c_t
```

   *to force period-averaged $`\kappa^2 \equiv 0`$, hence $`\kappa \equiv 0, d \equiv 0`$, returning strictly to the fixed equatorial great circle and arrested profile $`N_z = c(z) N_t`$. If $`\lvert N_t\rvert \le 1`$ is dropped, $`A_{\mathrm{vir}} > 0`$ somewhere necessitates $`U^{\mathsf{T}}(I + \sum_i X_i X_i^{\mathsf{T}})^{-1} U > 1`$ elsewhere.*
2. *(Positive $`\alpha`$ shock steepening.) For $`\alpha > 0`$ and $`0 < k_{\mathrm{bg}} < 1`$, $`u_\phi = 1`$ gives a strictly negative slow characteristic speed; retuning to zero slow group speed requires the unique root $`r_0 \in (0, k_{\mathrm{bg}})`$ of $`k_{\mathrm{bg}}^2 = r_0^2(1 + 2\alpha r_0)`$ and super-unit lab rate $`\Omega_{\mathrm{cr}} = \sqrt{1 + 2\alpha r_0^3} > 1`$ (rest-frame rate $`\sqrt{1 - r_0^2} < 1`$, $`D = r_0^2 > 0`$). Along the equatorial simple-wave branch $`(w_\phi - u_\phi c)^2 = (1 - c^2) r_\phi^2 (1 + 2\alpha r_\phi)`$,*

```math
c'(k_{\mathrm{bg}}) = -\frac{3\alpha r_0}{\Omega_{\mathrm{cr}}} < 0,
```

   *so every non-constant small smooth compactly supported slow simple wave steepens to gradient blow-up in exact finite time $`t_* = -1/\min_x[c'(w_*(x)) w_*'(x)] = O(1/\alpha)`$ while preserving $`D > 0`$ up to $`t_*`$ (simple waves have $`\int (q_\phi - q_0)(w_\phi - k_{\mathrm{bg}}) < 0`$ and are distinct from zero-excess neutral starts).*
3. *(Corotating axial-tail exclusion at $`\alpha > 0`$.) For any $`\alpha > 0`$, $`0 < k_{\mathrm{bg}} < 1`$, and $`1 \le \Omega < \sqrt{1 + k_{\mathrm{bg}}^2}`$, any smooth corotating axial profile $`(\phi = \Omega t - \theta(z), f(z))`$ approaching the background in first derivatives at one end obeys the two exact first integrals $`G_\alpha(r) a_{\mathrm{lat}}^2 w = J`$ and $`G_\alpha(r) g_{\mathrm{cr}} = \beta(r^2 - r_0^2) + G_\alpha(r_0) g_0`$ ($`G_\alpha(r) = l_\alpha/r + 2\beta`$, $`a_{\mathrm{lat}}^2 = \cos^2 f`$, $`g_{\mathrm{cr}} = 1 - \Omega^2 a_{\mathrm{lat}}^2`$). On the critical tuning $`\Omega = \Omega_{\mathrm{cr}}`$ ($`g_0 = -2\alpha r_0^3 < 0`$), $`g_{\mathrm{cr}} - g_0 = \beta(r - r_0)^2(r + 2 r_0)/(r G_\alpha(r)) \ge 0`$ and*

```math
g_{\mathrm{cr}} f'^2 = r^2 - g_{\mathrm{cr}} - \frac{J^2}{G_\alpha(r)^2 a_{\mathrm{lat}}^2} = \left(1 - \frac{k_{\mathrm{bg}}^2}{\Omega^2}\right)(g_{\mathrm{cr}} - g_0) + O\bigl(\lvert r - r_0\rvert^3\bigr)
```

   *(with remainder $`O((g_{\mathrm{cr}} - g_0)^2)`$ at non-critical $`1 \le \Omega < \sqrt{1 + k_{\mathrm{bg}}^2}`$). For $`\Omega > 1`$, the left-hand side is non-positive while the right-hand side is strictly positive for small $`r \neq r_0`$; for $`\Omega = 1`$, a punctured tail forces $`f'^2 \to 1 - k_{\mathrm{bg}}^2 > 0`$, contradicting approach to the background first derivative. Thus the entire corotating axial profile — even allowing arbitrarily large core excursions — coincides identically with the background up to a constant phase.*

### Tier II — Primary-JSON Verified Numerical Certificates (Tables 9–14)

*Table 9. Exact hodograph arrest-and-escape evolution at $`\alpha = 0`$, $`L = 1`$ (`packet_280/raw/graph.json`, `8` rows across $`N \in \{96, 160\}`$, $`k_{\mathrm{bg}} \in \{0.5, 0.75\}`$, $`a \in \{0.04, 0.06\}`$). Across all four time slices $`t \in \{0, 1, 6, 9\}`$, maximum budget conservation error is $`\le 2.209 \times 10^{-14}`$, stationary current and flux excesses are $`\le 1.777 \times 10^{-15}`$ and $`\le 1.111 \times 10^{-15}`$, characteristic speed error is $`\le 4.441 \times 10^{-16}`$, and the full-turn scale $`L_{\mathrm{turn}}`$ ($`E_F = 4\pi, Q_F = \Theta_F = 2\pi`$) contrasts with the half-energy zero-slope scale $`L_{\mathrm{other}}`$ ($`E = Q = 2\pi, \Theta_{\mathrm{sl}} = 0`$, same $`Q, P = 0`$).*

| $`N`$ | $`k_{\mathrm{bg}}`$ | $`a`$ | $`E`$ | $`Q_F`$ | $`Q_G`$ | $`\mathcal{B}_F`$ | $`\mathcal{B}_G`$ | $`\min J`$ | $`\min D`$ | Max Slice Err. | $`L_{\mathrm{turn}}`$ ($`\Theta_F=2\pi`$) | $`L_{\mathrm{other}}`$ ($`\Theta_{\mathrm{sl}}=0`$) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `96` | `0.5` | `0.04` | `0.0038738619531` | `0.0019369309765` | `-0.0019369309765` | `0.0024211637207` | `0.0014526982324` | `0.34397143306` | `0.20647845138` | `1.5999282922e-14` | `3243.8870477` | `158.86732662` |
| `96` | `0.5` | `0.06` | `0.008716106599` | `0.0043580532995` | `-0.0043580532995` | `0.0054475666244` | `0.0032685399746` | `0.31558989672` | `0.18563243923` | `2.2089315487e-14` | `1441.7412719` | `68.743736117` |
| `96` | `0.75` | `0.04` | `0.0020674113116` | `0.0010337056558` | `-0.0010337056558` | `0.0016151650872` | `0.00045224622442` | `0.44447149003` | `0.49393833674` | `8.0200682277e-15` | `6078.311821` | `542.42494741` |
| `96` | `0.75` | `0.06` | `0.0046554360203` | `0.0023277180102` | `-0.0023277180102` | `0.0036370593909` | `0.0010183766294` | `0.42663449912` | `0.45988564421` | `3.1693397906e-15` | `2699.2897248` | `238.30098993` |
| `160` | `0.5` | `0.04` | `0.0038738619531` | `0.0019369309765` | `-0.0019369309765` | `0.0024211637207` | `0.0014526982324` | `0.34396759286` | `0.20646629921` | `1.5522305663e-14` | `3243.8870477` | `158.86732662` |
| `160` | `0.5` | `0.06` | `0.008716106599` | `0.0043580532995` | `-0.0043580532995` | `0.0054475666244` | `0.0032685399746` | `0.31558408606` | `0.18562701749` | `2.1184443089e-14` | `1441.7412719` | `68.743736117` |
| `160` | `0.75` | `0.04` | `0.0020674113116` | `0.0010337056558` | `-0.0010337056558` | `0.0016151650872` | `0.00045224622442` | `0.44446907208` | `0.49392132336` | `7.7160500211e-15` | `6078.311821` | `542.42494741` |
| `160` | `0.75` | `0.06` | `0.0046554360203` | `0.0023277180102` | `-0.0023277180102` | `0.0036370593909` | `0.0010183766294` | `0.42663085191` | `0.45988308756` | `3.0435723386e-15` | `2699.2897248` | `238.30098993` |

*Table 10. Dual-polarization linear probe transmission phase shifts on the neutral-start arrested remnant at $`N = 160, L = 1`$ (`packet_280/raw/graph.json`, `16` rows). Phase and latitude shifts coincide to $`\le 1.046 \times 10^{-15}`$ across all frequencies and oblique wavevectors, whereas the non-neutral control ($`Q_F \neq \Theta_F`$) exhibits the exact polarization splitting $`-(Q - \Theta_{\mathrm{sl}})/(2\nu_{\mathrm{pr}})`$.*

| $`k_{\mathrm{bg}}`$ | $`a`$ | $`\nu_{\mathrm{pr}}`$ | $`p_\perp`$ | $`\Phi_\psi`$ (Phase) | $`\Phi_f`$ (Latitude) | $`\lvert\Phi_f - \Phi_\psi\rvert`$ | Control $`\Phi_f^{\mathrm{ctrl}} - \Phi_\psi^{\mathrm{ctrl}}`$ |
|---|---|---|---|---|---|---|---|
| `0.5` | `0.04` | `0.4` | `0` | `0.00077477239062` | `0.00077477239062` | `8.6909646146e-16` | `0.54817044834` |
| `0.5` | `0.04` | `0.4` | `0.8` | `-0.00077477239062` | `-0.00077477239062` | `9.6103680569e-16` | `0.54817044834` |
| `0.5` | `0.04` | `1.7` | `0` | `0.0032927826601` | `0.0032927826601` | `1.9255430583e-16` | `0.12898128196` |
| `0.5` | `0.04` | `1.7` | `0.8` | `0.0029281838881` | `0.0029281838881` | `1.9081958236e-16` | `0.12898128196` |
| `0.5` | `0.06` | `0.4` | `0` | `0.0017432213198` | `0.0017432213198` | `6.6266436782e-16` | `0.54817044834` |
| `0.5` | `0.06` | `0.4` | `0.8` | `-0.0017432213198` | `-0.0017432213198` | `8.1532003371e-16` | `0.54817044834` |
| `0.5` | `0.06` | `1.7` | `0` | `0.0074086906091` | `0.0074086906091` | `1.6306400674e-16` | `0.12898128196` |
| `0.5` | `0.06` | `1.7` | `0.8` | `0.0065883511645` | `0.0065883511645` | `1.9081958236e-16` | `0.12898128196` |
| `0.75` | `0.04` | `0.4` | `0` | `0.00041348226233` | `0.00041348226233` | `7.2511441296e-16` | `0.3181805326` |
| `0.75` | `0.04` | `0.4` | `0.8` | `-0.00041348226233` | `-0.00041348226233` | `7.4940054162e-16` | `0.3181805326` |
| `0.75` | `0.04` | `1.7` | `0` | `0.0017572996149` | `0.0017572996149` | `2.4112656316e-16` | `0.074866007671` |
| `0.75` | `0.04` | `1.7` | `0.8` | `0.0015627197267` | `0.0015627197267` | `3.3089850304e-16` | `0.074866007671` |
| `0.75` | `0.06` | `0.4` | `0` | `0.00093108720407` | `0.00093108720407` | `7.1253766776e-16` | `0.3181805326` |
| `0.75` | `0.06` | `0.4` | `0.8` | `-0.00093108720407` | `-0.00093108720407` | `7.6501305291e-16` | `0.3181805326` |
| `0.75` | `0.06` | `1.7` | `0` | `0.0039571206173` | `0.0039571206173` | `2.8102520311e-16` | `0.074866007671` |
| `0.75` | `0.06` | `1.7` | `0.8` | `0.003518961933` | `0.003518961933` | `3.1398494915e-16` | `0.074866007671` |

*Table 11. Sharpness of the fixed-budget infimum $`E_{\inf}(Q, 0, 0)`$ and co-moving work $`\mathcal{B}_{\inf}`$ for $`Q = \pm 1`$ at $`N = 160`$ (`packet_280/raw/price.json`, `12` rows; $`N = 96`$ agrees to $`\le 4.950 \times 10^{-13}`$ and is verified in `verify_paper_lxxv.py`). As interval scale $`L`$ increases from $`256`$ to $`4096`$, every excess strictly decreases toward the analytic infimum, confirming the negative lab-energy infimum $`-\gamma_{\mathrm{bg}}`$ ($`-0.6`$ at $`k_{\mathrm{bg}} = 0.5`$, $`-0.28`$ at $`k_{\mathrm{bg}} = 0.75`$) with strictly positive co-moving work $`\mathcal{B}_{\inf}`$.*

| $`N`$ | $`k_{\mathrm{bg}}`$ | $`Q`$ | $`L`$ | $`E`$ | $`E_{\inf}`$ | $`\mathcal{B}_{\mathrm{bg}}`$ | $`\mathcal{B}_{\inf}`$ |
|---|---|---|---|---|---|---|---|
| `160` | `0.5` | `1` | `256` | `1.0003379473` | `1` | `0.25033794734` | `0.25` |
| `160` | `0.5` | `1` | `1024` | `1.0000844808` | `1` | `0.25008448084` | `0.25` |
| `160` | `0.5` | `1` | `4096` | `1.0000211198` | `1` | `0.25002111984` | `0.25` |
| `160` | `0.5` | `-1` | `256` | `-0.5997936898` | `-0.6` | `0.1502063102` | `0.15` |
| `160` | `0.5` | `-1` | `1024` | `-0.59994847328` | `-0.6` | `0.15005152672` | `0.15` |
| `160` | `0.5` | `-1` | `4096` | `-0.59998712149` | `-0.6` | `0.15001287851` | `0.15` |
| `160` | `0.75` | `1` | `256` | `1.0009120498` | `1` | `0.56341204977` | `0.5625` |
| `160` | `0.75` | `1` | `1024` | `1.0002280728` | `1` | `0.56272807278` | `0.5625` |
| `160` | `0.75` | `1` | `4096` | `1.000057022` | `1` | `0.56255702197` | `0.5625` |
| `160` | `0.75` | `-1` | `256` | `-0.27959979638` | `-0.28` | `0.15790020362` | `0.1575` |
| `160` | `0.75` | `-1` | `1024` | `-0.27990005541` | `-0.28` | `0.15759994459` | `0.1575` |
| `160` | `0.75` | `-1` | `4096` | `-0.27997502049` | `-0.28` | `0.15752497951` | `0.1575` |

*Table 12. Pointwise free-latitude and transverse tangent-determinant jet audit at $`\alpha = 0`$ (`packet_280/raw/jets.json`, all `24` rows, with $`K = e_3 \times N`$, $`N_z = -w_\phi K + \lambda_{\mathrm{lat}} e_f`$), independently verifying the full determinant $`D > 0`$, the virial identity $`T_{zz} = 1 - A_{\mathrm{vir}}/\sqrt{D}`$, and the corrected free-latitude lower bounds $`e + 1 - b S_z - c q_3 \ge \sqrt{D(c K - b N_z)} \ge \lvert b - c w_\phi\rvert`$ across both supporting planes $`(b, c) \in \{(0, 1), (v_{\mathrm{esc}}, \gamma_{\mathrm{bg}})\}`$.*

| $`k_{\mathrm{bg}}`$ | Lat. | $`l_{\mathrm{t}}`$ | $`w_\phi`$ | $`D`$ | $`e`$ | $`S_z`$ | $`q_3`$ | $`T_{zz}`$ |
|---|---|---|---|---|---|---|---|---|
| `0.5` | `0` | `0` | `0.45` | `0.2025` | `1.6722222222` | `1` | `2.2222222222` | `1` |
| `0.5` | `0` | `0` | `0.5` | `0.25` | `1.5` | `1` | `2` | `1` |
| `0.5` | `0` | `0` | `0.55` | `0.3025` | `1.3681818182` | `1` | `1.8181818182` | `1` |
| `0.5` | `0` | `0.1` | `0.45` | `0.22426875` | `1.7299541965` | `0.98533434683` | `2.2441233905` | `0.96336340548` |
| `0.5` | `0` | `0.1` | `0.5` | `0.273425` | `1.5676009781` | `0.99282738551` | `2.0328912854` | `0.96681969539` |
| `0.5` | `0` | `0.1` | `0.55` | `0.32781875` | `1.4410336457` | `0.99846375773` | `1.8570281898` | `0.96969721223` |
| `0.5` | `0.15` | `0` | `0.45` | `0.22030957496` | `1.5523021769` | `0.93731881901` | `2.0829307089` | `0.95242200057` |
| `0.5` | `0.15` | `0` | `0.5` | `0.26674881658` | `1.4094321779` | `0.94647743161` | `1.8929548632` | `0.95676140113` |
| `0.5` | `0.15` | `0` | `0.55` | `0.31807639942` | `1.2974903665` | `0.95342925875` | `1.7335077432` | `0.96040346898` |
| `0.5` | `0.15` | `0.1` | `0.45` | `0.2428762665` | `1.6127452476` | `0.92546641687` | `2.1082887129` | `0.91811479602` |
| `0.5` | `0.15` | `0.1` | `0.5` | `0.29093477114` | `1.4774368537` | `0.94078633535` | `1.9267570606` | `0.92518302242` |
| `0.5` | `0.15` | `0.1` | `0.55` | `0.34411381322` | `1.3696836891` | `0.95258312668` | `1.772049493` | `0.93120657671` |
| `0.75` | `0` | `0` | `0.7` | `0.49` | `1.1285714286` | `1` | `1.4285714286` | `1` |
| `0.75` | `0` | `0` | `0.75` | `0.5625` | `1.0833333333` | `1` | `1.3333333333` | `1` |
| `0.75` | `0` | `0` | `0.8` | `0.64` | `1.05` | `1` | `1.25` | `1` |
| `0.75` | `0` | `0.1` | `0.7` | `0.522425` | `1.2056207004` | `1.00893796` | `1.4720740341` | `0.97599578525` |
| `0.75` | `0` | `0.1` | `0.75` | `0.59776875` | `1.1602716996` | `1.0111490416` | `1.3765026606` | `0.97755948211` |
| `0.75` | `0` | `0.1` | `0.8` | `0.67835` | `1.1265873541` | `1.0129670737` | `1.2924648806` | `0.97893446155` |
| `0.75` | `0.15` | `0` | `0.7` | `0.50138919527` | `1.088803348` | `0.96650045712` | `1.3807149387` | `0.96846191076` |
| `0.75` | `0.15` | `0` | `0.75` | `0.572270143` | `1.0488675804` | `0.96928664397` | `1.292382192` | `0.97047959448` |
| `0.75` | `0.15` | `0` | `0.8` | `0.64803943196` | `1.0194901541` | `0.97158495213` | `1.2144811902` | `0.9722589978` |
| `0.75` | `0.15` | `0.1` | `0.7` | `0.53437416404` | `1.1645018973` | `0.97516296598` | `1.4230180564` | `0.94479540247` |
| `0.75` | `0.15` | `0.1` | `0.75` | `0.60803535584` | `1.124479831` | `0.98004365254` | `1.3343530462` | `0.94824723501` |
| `0.75` | `0.15` | `0.1` | `0.8` | `0.68681708507` | `1.0948049099` | `0.98408758323` | `1.255788871` | `0.95130577823` |

*Table 13. Positive $`\alpha`$ retuned critical background rate $`\Omega_{\mathrm{cr}}`$, slow characteristic slope $`c'(k_{\mathrm{bg}})`$, and finite-time shock steepening $`t_*`$ (`packet_280/raw/shock.json`, all `8` rows). Retuned speed vanishes to $`\lvert c(k_{\mathrm{bg}})\rvert \le 2.091 \times 10^{-15}`$, while $`N = 256`$ vs $`512`$ shock times agree to true relative difference $`\le 2.837 \times 10^{-5}`$ with $`D > 0`$ preserved up to $`t_*`$.*

| $`N`$ | $`k_{\mathrm{bg}}`$ | $`\alpha`$ | $`\Omega_{\mathrm{cr}}`$ | Old Speed ($`u=1`$) | Retuned $`c(k_{\mathrm{bg}})`$ | Slope $`c'(k_{\mathrm{bg}})`$ | Shock Time $`t_*`$ | $`\min D`$ |
|---|---|---|---|---|---|---|---|---|
| `256` | `0.5` | `0.003095` | `1.0003850145` | `-0.00077300262134` | `2.6628945386e-16` | `-0.004633559401` | `2435.2950578` | `0.24922982279` |
| `256` | `0.5` | `0.04` | `1.0047084341` | `-0.0098770785816` | `-2.6445655363e-16` | `-0.058580594441` | `192.53485252` | `0.24056096241` |
| `256` | `0.75` | `0.003095` | `1.0012958442` | `-0.0017377865113` | `-2.1280960887e-16` | `-0.0069386870525` | `1637.5410051` | `0.55990663248` |
| `256` | `0.75` | `0.04` | `1.0153811585` | `-0.021985616592` | `2.0901608906e-15` | `-0.086159710439` | `131.86017669` | `0.53150110293` |
| `512` | `0.5` | `0.003095` | `1.0003850145` | `-0.00077300262134` | `2.6628945386e-16` | `-0.004633559401` | `2435.2259877` | `0.24922982279` |
| `512` | `0.5` | `0.04` | `1.0047084341` | `-0.0098770785816` | `-2.6445655363e-16` | `-0.058580594441` | `192.53075845` | `0.24056096241` |
| `512` | `0.75` | `0.003095` | `1.0012958442` | `-0.0017377865113` | `-2.1280960887e-16` | `-0.0069386870525` | `1637.5389693` | `0.55990663248` |
| `512` | `0.75` | `0.04` | `1.0153811585` | `-0.021985616592` | `2.0901608906e-15` | `-0.086159710439` | `131.85979538` | `0.53150110293` |

*Table 14. Formal 60-digit sign-incompatibility audit of the corotating axial-tail obstruction at $`\alpha > 0`$ (`packet_280/raw/tail.json`, all `24` rows, verified in pure-stdlib `decimal.Decimal` at 60-digit precision to $`< 10^{-32}`$ against the verbatim decimal strings). Across every row, $`g_{\mathrm{cr}} < 0`$ while $`H_{\mathrm{tail}} > 0`$ (so no real $`f'^2`$ exists), and at $`\lvert r/r_0 - 1\rvert = 10^{-4}`$ the ratio $`H_{\mathrm{tail}}/(g_{\mathrm{cr}} - g_0)`$ matches the analytic limit $`1 - k_{\mathrm{bg}}^2/\Omega_{\mathrm{cr}}^2`$ to $`\le 4.535 \times 10^{-5}`$.*

| $`k_{\mathrm{bg}}`$ | $`\alpha`$ | $`r/r_0 - 1`$ | $`g_{\mathrm{cr}}`$ | RHS $`H_{\mathrm{tail}}`$ | Ratio $`H_{\mathrm{tail}}/(g_{\mathrm{cr}} - g_0)`$ | Analytic Limit $`1 - k_{\mathrm{bg}}^2/\Omega_{\mathrm{cr}}^2`$ |
|---|---|---|---|---|---|---|
| `0.5` | `0.003095` | `-0.01` | `-0.00077006241722` | `8.5918239858e-08` | `0.74847989136` | `0.75019239612` |
| `0.5` | `0.003095` | `-0.001` | `-0.00077017605621` | `8.6352404435e-10` | `0.75002538862` | `0.75019239612` |
| `0.5` | `0.003095` | `-0.0001` | `-0.00077017719602` | `8.6395394537e-12` | `0.75017573773` | `0.75019239612` |
| `0.5` | `0.003095` | `0.01` | `-0.00077006165652` | `8.6872502192e-08` | `0.75181077859` | `0.75019239612` |
| `0.5` | `0.003095` | `0.001` | `-0.00077017605545` | `8.6447832498e-10` | `0.75035846241` | `0.75019239612` |
| `0.5` | `0.003095` | `0.0001` | `-0.00077017719602` | `8.6404937345e-12` | `0.7502090451` | `0.75019239612` |
| `0.5` | `0.04` | `-0.01` | `-0.0094376792247` | `1.0196516935e-06` | `0.7506436043` | `0.75233769382` |
| `0.5` | `0.04` | `-0.001` | `-0.0094390239747` | `1.0244555098e-08` | `0.75217236818` | `0.75233769382` |
| `0.5` | `0.04` | `-0.0001` | `-0.0094390374584` | `1.0249308918e-10` | `0.75232120201` | `0.75233769382` |
| `0.5` | `0.04` | `0.01` | `-0.0094376711708` | `1.0302032539e-06` | `0.75394124002` | `0.75233769382` |
| `0.5` | `0.04` | `0.001` | `-0.0094390239666` | `1.0255106782e-08` | `0.75250211403` | `0.75233769382` |
| `0.5` | `0.04` | `0.0001` | `-0.0094390374584` | `1.0250364087e-10` | `0.75235417658` | `0.75233769382` |
| `0.75` | `0.003095` | `-0.01` | `-0.0025929815798` | `1.7112926456e-07` | `0.44341044139` | `0.43895499589` |
| `0.75` | `0.003095` | `-0.001` | `-0.0025933636477` | `1.7008778751e-09` | `0.4394075423` | `0.43895499589` |
| `0.75` | `0.003095` | `-0.0001` | `-0.0025933674798` | `1.6998044904e-11` | `0.43900032048` | `0.43895499589` |
| `0.75` | `0.003095` | `0.01` | `-0.0025929790341` | `1.6873593201e-07` | `0.4343441182` | `0.43895499589` |
| `0.75` | `0.003095` | `0.001` | `-0.0025933636452` | `1.6984846805e-09` | `0.43850089516` | `0.43895499589` |
| `0.75` | `0.003095` | `0.0001` | `-0.0025933674798` | `1.6995651711e-11` | `0.43890965575` | `0.43895499589` |
| `0.75` | `0.04` | `-0.01` | `-0.030994515717` | `2.008211051e-06` | `0.45835383839` | `0.45441260743` |
| `0.75` | `0.04` | `-0.001` | `-0.030998853149` | `1.997704194e-08` | `0.45481302295` | `0.45441260743` |
| `0.75` | `0.04` | `-0.0001` | `-0.030998896633` | `1.9966215783e-10` | `0.45445271183` | `0.45441260743` |
| `0.75` | `0.04` | `0.01` | `-0.030994491269` | `1.9840730692e-06` | `0.45033172891` | `0.45441260743` |
| `0.75` | `0.04` | `0.001` | `-0.030998853125` | `1.9952904863e-08` | `0.45401079544` | `0.45441260743` |
| `0.75` | `0.04` | `0.0001` | `-0.030998896633` | `1.9963802076e-10` | `0.45437248906` | `0.45441260743` |

---

<a id="p281"></a>
## 5. Dual-Flux Transverse Two-Pole Readout, Oblique Rotational-Sign Scattering, Linear Polarization Cost, and Quadratic Finite-Shear Breakdown (Package 281)

### Tier I — Exact Continuum Results

**Theorem 5.1 (Dual-Flux Two-Pole Transverse Rank, Exact Free Opposite-Turn Transport, and Oblique Strain-to-Rotation Sign Readout):**
*Let $`m`$ be the lifted static degree-2 triangular-torus column on the unit-period lattice ($`\text{periods } 1, (1 + i\sqrt{3})/2`$, cell area $`A_{\mathrm{cell}} = \sqrt{3}/2`$, $`J = 8\pi/A_{\mathrm{cell}} = 16\pi/\sqrt{3}`$) at sufficiently small fixed $`\alpha > 0`$, preserving the two joint half-shifts with internal $`\pi`$-rotations and spatial inversion (with $`\Pi = 0, D \ge 1`$). Denote $`K_{\mathrm{st}} = M(m)`$, $`H_{\mathrm{op}}(p_{\mathrm{bl}}) = K_{\mathrm{st}}^{-1/2} L_{\mathrm{op}}(p_{\mathrm{bl}}) K_{\mathrm{st}}^{-1/2}`$, positive inertias $`T_{\mathrm{in}} = \langle m_i \cdot K_{\mathrm{st}} m_i\rangle`$, $`I_{\mathrm{rot}} = \langle (e_a \times m)\cdot K_{\mathrm{st}} (e_a \times m)\rangle`$, wavevector $`\xi_{\mathrm{w}} = (p_{\mathrm{bl}}, k_{\mathrm{w}}) = r_{\mathrm{w}} n_{\mathrm{w}}`$ ($`n_{\mathrm{w}} = s_{\mathrm{w}} \hat{\ell} + c_{\mathrm{w}} e_z`$, $`\hat{t}_{\mathrm{w}} = e_z \times \hat{\ell}`$, $`d_{\mathrm{w}} = c_{\mathrm{w}} \hat{\ell} - s_{\mathrm{w}} e_z`$), and isotropic low $`r_{\mathrm{w}}`$ acoustic translation speeds $`\omega_{L,T} = r_{\mathrm{w}} a_{L,T} + o(r_{\mathrm{w}})`$, $`a_j = \sqrt{c_{\mathrm{w}}^2 + c_j^2 s_{\mathrm{w}}^2}`$, $`0 < c_T < c_L < 1`$ ($`c_T^2/\alpha \in (53, 54)`$, $`c_L^2/\alpha \in (124, 125)`$, from the sealed small $`\alpha`$ branch of Package 214; at $`\alpha = 0`$, both $`k_{\mathrm{w}} = 0`$ branches collapse flat, so positive $`\alpha > 0`$ is essential). Then:*

1. *(Exact flux identities and all-direction rank-2 dual readout.) For any linear mode with periodic amplitude $`V`$, $`W_i = \langle m_i \cdot K_{\mathrm{st}} V\rangle`$, and $`b_i = \langle m \cdot (V \times m_i)\rangle`$, every stationary column satisfies identically*

```math
\delta\bar S = i\omega W, \qquad \delta\bar T_{\cdot z} = i(k_{\mathrm{w}} W - e_z\, p_{\mathrm{bl}} \cdot W), \qquad \delta\bar e = i\, p_{\mathrm{bl}} \cdot W, \qquad \delta\bar B = i r_{\mathrm{w}} n_{\mathrm{w}} \times b.
```

   *On the two acoustic translation poles ($`V = X_i m_i + o(1)`$, $`W = T_{\mathrm{in}} X + o(1)`$, $`b = J e_z \times X + o(1)`$), internal rotations are strictly invisible by half-shift characters, and $`\delta\bar T_{\cdot z}`$ and $`-(T_{\mathrm{in}}/J)\delta\bar B`$ coincide at leading order; in particular, a single averaged area flux $`\delta\bar B`$ vanishes identically on the horizontal $`c_{\mathrm{w}} = 0`$ transverse branch to all orders in $`\lvert p_{\mathrm{bl}}\rvert`$. In the transverse frame $`(d_{\mathrm{w}}, \hat{t}_{\mathrm{w}})`$ divided by $`i r_{\mathrm{w}} T_{\mathrm{in}}`$, the joint readout $`(P_{n_{\mathrm{w}}}^\perp \delta\bar S,\, \delta\bar T_{\cdot z})`$ evaluates on $`X = \hat{\ell}, \hat{t}_{\mathrm{w}}`$ to*

```math
P_{n_{\mathrm{w}}}^\perp \delta\bar S : \bigl(c_{\mathrm{w}} a_L d_{\mathrm{w}},\; a_T \hat{t}_{\mathrm{w}}\bigr), \qquad \delta\bar T_{\cdot z} : \bigl(d_{\mathrm{w}},\; c_{\mathrm{w}} \hat{t}_{\mathrm{w}}\bigr),
```

   *which has full rank $`2`$ in **every** propagation direction $`n_{\mathrm{w}}`$ with lower singular value $`\ge c_T`$. Conversely, every fixed real combination $`S + \sigma T_{\cdot z}`$ has a blind angle ($`c_{\mathrm{w}} a_L + \sigma = 0`$ for $`\lvert\sigma\rvert \le 1`$, $`a_T + \sigma c_{\mathrm{w}} = 0`$ for $`\lvert\sigma\rvert \ge 1`$, and $`c_{\mathrm{w}} = 0`$ for $`T_{\cdot z}`$ alone). Projecting onto ray direction $`u = u_\perp \hat{\ell} + u_z e_z`$ preserves rank $`2`$, and positive curvature of the ellipsoid slowness surfaces yields $`1/R`$ outgoing 3D wave decay.*
2. *(Exact free opposite-turn transport and oblique strain-to-rotation scattering.) For any smooth compactly supported $`\theta'(u)`$ ($`u = t - z`$, endpoints multiples of $`2\pi`$) around the first half-turn axis $`e`$ ($`Y = e \times m`$), the exact field $`N = R_e(\theta(u)) m`$ solves the full nonlinear PDE at any $`\alpha > 0`$ with $`D = D_{\mathrm{static}}`$, $`\langle\mathbf{q}\rangle = \langle\mathbf{j}_z\rangle = I_{\mathrm{rot}} e\,\theta'`$, $`\Delta E = P_z = I_{\mathrm{rot}} \int (\theta')^2 du`$, and $`\mathbf{Q} = I_{\mathrm{rot}} e\,\Delta\theta`$. Two disjoint opposite $`\pm 2\pi`$ turns carry zero total $`\mathbf{Q}`$ with energy independent of their separation (and infimum work $`I_{\mathrm{rot}}(\Delta\theta)^2/L \to 0`$ as pulse length $`L \to \infty`$). Under the second joint half-shift ($`e \mapsto -e`$), **every** linear shift-to-shift readout (including $`\delta\bar S, \delta\bar T_{\cdot z}`$) is strictly invariant under $`\theta \mapsto -\theta`$. However, for an oblique longitudinal-shift probe ($`p_{\mathrm{bl}} = q_{\mathrm{bl}} \hat{\ell}`$, $`\eta_{\mathrm{w}} = (\omega - k_{\mathrm{w}})/2 > 0`$, taking $`q_{\mathrm{bl}} \downarrow 0`$ at fixed $`\eta_{\mathrm{w}}/q_{\mathrm{bl}} > 0`$ and fixed small $`\alpha > 0`$), exact unitary evolution of $`Z = K_{\mathrm{st}}^{1/2} R^{-1} \delta N`$ including full internal relaxation ($`X_+ = e^{i p_{\mathrm{bl}} \cdot x}(m_{\hat{\ell}} + i q_{\mathrm{bl}} m_s + O(q_{\mathrm{bl}}^2))`$, $`Y_- = e^{-i p_{\mathrm{bl}} \cdot x}(Y - i q_{\mathrm{bl}} m_b + O(q_{\mathrm{bl}}^2))`$) yields the odd shift-to-rotation amplitude*

```math
\mathcal{S}_{e L} = -\frac{i q_{\mathrm{bl}}}{2\sqrt{T_{\mathrm{in}} I_{\mathrm{rot}}}} \bigl(I_s + S_e - I_{\mathrm{rot}}\bigr)\Delta\theta + O(q_{\mathrm{bl}}^2), \qquad I_s = \partial_s \langle Y \cdot K_{\mathrm{st}} Y\rangle, \qquad S_e = \partial_b^2 W_{\mathrm{cell}}.
```

   *At $`\alpha = 0`$, $`S_e = 0`$, $`I_{\mathrm{rot}} = 2/3`$, $`I_s(\varphi) = I_s(0)\cos^2\varphi + I_s(\pi/2)\sin^2\varphi`$, and the certified bound $`\lvert I_s\rvert < 0.411`$ (from Package 215) guarantees $`I_s + S_e - I_{\mathrm{rot}} < 0`$ strictly at **every** azimuth $`\varphi`$ for sufficiently small fixed $`\alpha > 0`$ (dropping the twist term $`-I_{\mathrm{rot}} = -2/3`$ flips the sign at $`\varphi = 90^\circ`$). Across an opposite-turn pair separated by $`L`$ in $`u`$, the leading amplitude multiplies by*

```math
1 - \exp\bigl[i\bigl(\lambda_e(p_{\mathrm{bl}}) - \lambda_L(p_{\mathrm{bl}})\bigr) L / (4\eta_{\mathrm{w}})\bigr],
```

   *suppressing the readout to $`O(q_{\mathrm{bl}}^2)`$ at fixed $`L`$ and restoring $`O(q_{\mathrm{bl}})`$ contrast at $`L \sim 1/q_{\mathrm{bl}}`$ away from dispersion crossings (relative readout requiring a synchronized internal frame).*

**Theorem 5.2 (Exact Axial-Derivative Polarization Division, Linear Separation Cost, and Quadratic Finite-Shear Breakdown):**
*On the same lifted static branch at sufficiently small fixed $`\alpha > 0`$, consider the static polarization functional $`P_{\mathrm{pol}} = (2 F'_\alpha(D_s) - 1) B`$, $`\rho_{\mathrm{pol}} = \nabla \cdot P_{\mathrm{pol}}`$. Then:*

1. *(Exact axial-derivative division and linear separation growth.) Since $`m_z = 0`$, $`\delta P_{\mathrm{pol},\perp} = (2 F'_\alpha(D_s) - 1)\partial_z(-b_y, b_x)`$, giving the **exact** linear identity at every spatial scale*

```math
\delta\rho_{\mathrm{pol}} = \partial_z \mathcal{M} V, \qquad \mathcal{M} V = \delta P_{\mathrm{pol},z} + \mathrm{div}_\perp\bigl[(2 F'_\alpha(D_s) - 1)(-b_y, b_x)\bigr].
```

   *Consequently, $`\int_{\mathbb{R}} \delta\rho_{\mathrm{pol}}\,dz = 0`$ along every $`z`$-line and $`k_{\mathrm{w}} = 0`$ is strictly inaccessible. Minimizing quadratic energy over free complementary modes yields $`W_2^{\inf} = \tfrac{1}{2} \int \lambda(\xi_{\mathrm{w}}) \lvert\widehat{\delta\rho_{\mathrm{pol}}}\rvert^2\,d^2 p_{\mathrm{bl}} dk_{\mathrm{w}}/(2\pi)^3`$ with $`\lambda(\xi_{\mathrm{w}}) = 1/[k_{\mathrm{w}}^2 A(p_{\mathrm{bl}}, k_{\mathrm{w}})]`$ and low $`r_{\mathrm{w}}`$ expansion (uniform up to $`k_{\mathrm{w}}/\lvert p_{\mathrm{bl}}\rvert \to 0`$)*

```math
A(p_{\mathrm{bl}}, k_{\mathrm{w}}) = X_{\mathrm{st}} + \frac{d_{\mathrm{soft}} \lvert p_{\mathrm{bl}}\rvert^2}{k_{\mathrm{w}}^2 + c_L^2 \lvert p_{\mathrm{bl}}\rvert^2} + O(r_{\mathrm{w}}^2), \qquad \lambda_{\mathrm{lead}} = \frac{a_{\mathrm{pol}}}{k_{\mathrm{w}}^2} + \frac{b_{\mathrm{pol}}}{k_{\mathrm{w}}^2 + C_{\mathrm{pol}} \lvert p_{\mathrm{bl}}\rvert^2},
```

   *where $`d_{\mathrm{soft}} = \Delta_{\mathrm{pol}}^2/T_{\mathrm{in}}`$, $`C_{\mathrm{pol}} = c_L^2 + d_{\mathrm{soft}}/X_{\mathrm{st}}`$, $`a_{\mathrm{pol}} = c_L^2/(X_{\mathrm{st}} C_{\mathrm{pol}})`$, $`b_{\mathrm{pol}} = 1/X_{\mathrm{st}} - a_{\mathrm{pol}}`$. Both $`X_{\mathrm{st}} > 0`$ and $`d_{\mathrm{soft}} > 0`$ are strictly positive at small $`\alpha > 0`$ (at $`\alpha = 0`$, $`P_{\mathrm{pol},z} = f(j) = -j^2/(1 + j)`$ gives $`\Delta_{\mathrm{pol}}\rvert_{\alpha = 0} = -\langle j^2/(1 + j)^2\rangle < 0`$, and testing $`\delta P_{\mathrm{pol},z}`$ against $`a = \nabla f'(j)`$ gives $`-\langle j\lvert\nabla f'(j)\rvert^2\rangle < 0`$, so $`M_{\mathrm{pol}}(0) \neq 0`$ on the rigid complement). Thus $`0 < C_1 \le k_{\mathrm{w}}^2 \lambda \le C_2 < \infty`$ in a low band $`0 < r_{\mathrm{w}} < r_0`$: single nonzero-integral spots and laterally separated opposite spots have infinite quadratic energy, whereas two axially separated opposite copies $`\widehat{\delta\rho_{\mathrm{pol}}} = f(p_{\mathrm{bl}}, k_{\mathrm{w}})(1 - e^{-i k_{\mathrm{w}} R})`$ for any smooth compactly supported low-band profile $`f`$ with $`f(\cdot, 0) \not\equiv 0`$ obey the exact linear-growth law*

```math
\lim_{R \to \infty} \frac{W_2^{\inf}}{R} = \frac{1}{2} \int \frac{\lvert f(p_{\mathrm{bl}}, 0)\rvert^2}{A(p_{\mathrm{bl}}, 0)}\,\frac{d^2 p_{\mathrm{bl}}}{(2\pi)^2} > 0
```

   *(order of limits: $`R \to \infty`$ at fixed profile first; subsequent transverse widening by $`L`$ scales the coefficient as $`L^{-2}`$). Unlike the free Noether charge of Theorem 5.1(2), $`\rho_{\mathrm{pol}}`$ is a distinct static functional and does not give a force law between free bodies.*
2. *(Nonlinear quadratic breakdown of column compensation.) For $`N - m \in H^1(\mathbb{R}^3)`$ with bounded gradients and integrable $`\delta_{\mathrm{full}}\rho_{\mathrm{pol}}`$, $`\int_{\mathbb{R}} \delta_{\mathrm{full}}\rho_{\mathrm{pol}}\,dz = \mathrm{div}_\perp \int_{\mathbb{R}} R_\perp\,dz`$ (zero global integral, transverse dipole bounded by $`C\|N - m\|_{H^1}^2`$), allowing column-by-column failure at quadratic order. Explicitly, on a $`\Pi = 0`$ Cauchy slice at any regular point $`j > 0`$ and any finite $`\alpha \ge 0`$, the smooth compact diffeomorphic shear $`N = m(x + a_{\mathrm{sh}}, y)`$, $`a_{\mathrm{sh}} = \varepsilon b(x, y)(A_{\mathrm{sh}}(z) + \sigma x^2 A'_{\mathrm{sh}}(z)/2)`$ ($`\sigma = \pm 1`$, $`b \equiv 1`$ near the origin, $`\mathbf{Q} = \mathbf{P} = 0`$, finite $`O(\varepsilon^2)`$ energy, identical $`N, \nabla N, D_s, B`$ on the $`z`$-axis) breaks column compensation at exact quadratic order:*

```math
\frac{\int (\rho_+ - \rho_-)(0, 0, z)\,dz}{2\varepsilon^2} = -4 \int F''_\alpha(D_s)\,j\bigl(\lvert m_x\rvert^2 + j^2\bigr)\bigl(A'_{\mathrm{sh}}\bigr)^2\,dz > 0
```

   *(approaching $`[j/(1 + j)]^2 \int (A'_{\mathrm{sh}})^2\,dz`$ at $`\alpha = 0`$, with the $`\sigma`$-even part $`O(\varepsilon^3)`$, proving genuinely opposite column-integrated signs at identical axial jets; persistence after dynamical release remains open).*

### Tier II — Primary-JSON Verified Numerical Certificates (Tables 15–17)

*Table 15. Unit-period triangular-torus oblique strain-to-rotation scattering coefficients at $`h = 10^{-4}`$ with $`G_{\mathrm{ob}} = -\pi(I_s + S_e - I_{\mathrm{rot}})/\sqrt{T_{\mathrm{in}} I_{\mathrm{rot}}}\rvert_{\alpha \downarrow 0}`$ (`packet_281/raw/theta.json`, `10` rows across $`N \in \{32, 64\}`$ and azimuths $`0^\circ, 23^\circ, 45^\circ, 70^\circ, 90^\circ`$; all `20` rows including $`h = 2 \times 10^{-4}`$ are verified in `verify_paper_lxxv.py`). At $`N = 64, h = 10^{-4}`$, maximum strain residual is $`\le 4.437 \times 10^{-8}`$, twist residual $`\le 1.057 \times 10^{-9}`$, unit-norm residual $`\le 9.993 \times 10^{-16}`$, and $`A + C = I_s - 2/3 < 0`$ strictly across every azimuth (whereas omitting $`C = -2/3`$ flips sign to $`+0.41001324899 > 0`$ at $`90^\circ`$, demonstrating sensitivity to full internal relaxation).*

| $`N`$ | Azimuth ($`^\circ`$) | $`A = I_s`$ | $`C = -I_{\mathrm{rot}}`$ | $`A + C`$ | Gain $`G_{\mathrm{ob}}`$ | Strain Res. | Twist Res. |
|---|---|---|---|---|---|---|---|
| `32` | `0` | `-0.41001324175` | `-0.66666666669` | `-1.0766799084` | `0.76900204927` | `1.1319683672e-07` | `2.6269504171e-08` |
| `32` | `23` | `-0.28481913014` | `-0.66666666667` | `-0.95148579681` | `0.67958408239` | `9.1645357875e-08` | `2.7839679235e-08` |
| `32` | `45` | `1.9393130435e-09` | `-0.66666666665` | `-0.66666666471` | `0.47615640204` | `8.0141481102e-08` | `2.9633792521e-08` |
| `32` | `70` | `0.31408837114` | `-0.66666666663` | `-0.35257829549` | `0.25182361966` | `1.0833512451e-07` | `3.0774252209e-08` |
| `32` | `90` | `0.41001324899` | `-0.66666666663` | `-0.25665341764` | `0.18331075241` | `1.1886156358e-07` | `3.0528056309e-08` |
| `64` | `0` | `-0.41001324175` | `-0.66666666669` | `-1.0766799084` | `0.76900204927` | `4.2433792048e-08` | `8.3387340176e-10` |
| `64` | `23` | `-0.28481913014` | `-0.66666666667` | `-0.95148579681` | `0.67958408239` | `4.1648924515e-08` | `1.0124260605e-09` |
| `64` | `45` | `1.9392411392e-09` | `-0.66666666665` | `-0.66666666471` | `0.47615640204` | `4.3680489387e-08` | `1.0162290018e-09` |
| `64` | `70` | `0.31408837114` | `-0.66666666664` | `-0.35257829549` | `0.25182361966` | `4.3100842865e-08` | `1.0564909016e-09` |
| `64` | `90` | `0.41001324899` | `-0.66666666663` | `-0.25665341764` | `0.18331075241` | `4.4362764517e-08` | `9.7273591483e-10` |

*Table 16. Leading paired opposite-turn interference amplitude $`i s (1 - e^{i\phi})`$ in units of $`q_{\mathrm{bl}} G_{\mathrm{ob}}`$ (`packet_281/raw/pair.json`, all `8` rows), verifying exact cancellation at $`\phi = 0, 2\pi`$, exact doubling at $`\phi = \pi`$, and exact sign reversal under first-turn inversion $`s \mapsto -s`$.*

| First-Turn Sign | Phase Diff. (rad) | $`\Re[i s (1 - e^{i\phi})]`$ | $`\Im[i s (1 - e^{i\phi})]`$ |
|---|---|---|---|
| `1` | `0` | `0` | `0` |
| `-1` | `0` | `0` | `0` |
| `1` | `1.5707963268` | `1` | `1` |
| `-1` | `1.5707963268` | `-1` | `-1` |
| `1` | `3.1415926536` | `1.2246467991e-16` | `2` |
| `-1` | `3.1415926536` | `-1.2246467991e-16` | `-2` |
| `1` | `6.2831853072` | `-2.4492935983e-16` | `0` |
| `-1` | `6.2831853072` | `2.4492935983e-16` | `0` |

*Table 17. Quadratic finite-shear breakdown of column-integrated polarization compensation (`packet_281/raw/shear.json` and preserved pre-refinement `packet_281/raw/shear_fd.json`, all `8` rows). Pre-refinement double finite differences exceeded the $`2 \times 10^{-5}`$ gate at $`N = 128, \varepsilon = 0.0025`$ (relative error $`\ge 2.031 \times 10^{-5}`$, archived verbatim), whereas analytic theta-section derivatives pass across all grids and amplitudes with relative error $`\le 1.052 \times 10^{-8}`$ against exact Theorem 5.2(2).*

| $`N`$ | $`\varepsilon`$ | Pre-Refine FD | Analytic-Deriv. D | Exact Thm. 5.2(2) | Root Limit | FD Rel. Err. | Analytic Rel. Err. |
|---|---|---|---|---|---|---|---|
| `128` | `0.02` | `2.8611029701` | `2.8611060603` | `2.8611060509` | `2.8645281338` | `1.0764752591e-06` | `3.2833759653e-09` |
| `128` | `0.01` | `2.8641372536` | `2.8641299973` | `2.8641299925` | `2.8645281338` | `2.5355170615e-06` | `1.6720291459e-09` |
| `128` | `0.005` | `2.8646795295` | `2.864657253` | `2.8646572479` | `2.8645281338` | `7.778437075e-06` | `1.808608551e-09` |
| `128` | `0.0025` | `2.8646164894` | `2.8646747026` | `2.8646746823` | `2.8645281338` | `2.0313650926e-05` | `7.081458557e-09` |
| `256` | `0.02` | `2.8611023946` | `2.8611060597` | `2.8611060526` | `2.8645281354` | `1.2781998128e-06` | `2.4897853659e-09` |
| `256` | `0.01` | `2.8641420735` | `2.8641300012` | `2.8641299942` | `2.8645281354` | `4.2177715502e-06` | `2.4522376958e-09` |
| `256` | `0.005` | `2.8646582356` | `2.8646572614` | `2.8646572495` | `2.8645281354` | `3.4455131961e-07` | `4.1423415532e-09` |
| `256` | `0.0025` | `2.8646408856` | `2.8646747141` | `2.864674684` | `2.8645281354` | `1.1798001115e-05` | `1.0516540883e-08` |

---

## 6. Tier III — Exclusions, Negative Controls, Curated Provenance, and `OPEN` Ledger

### 6.1 Explicit Exclusions and Preserved Negative Controls

1. **Package 278 (`packet_278/REJECTED.md`):**
   - Coarse $`24^2`$ transverse resolution failed the `0.02` degree/mixed-flux gate (`degree_error = 0.11671592385`, `mixed = 0.78371899115`, preserved verbatim in `lift.json` and `aperture.json["worst"]`); refined $`48^2`$ and $`72^2`$ grids pass cleanly.
   - Global zero charge over a period does **not** imply sectionwise zero charge (two opposite pure rotations give a counterexample), and conversely sectionwise zero charge does **not** preclude chiral classes $`\nu_{\mathrm{ch}} = \pm 1`$.
   - Reversing $`\Pi \to -\Pi`$ at fixed $`N`$ does not flip spatial $`\nu_{\mathrm{ch}}`$; ignoring the $`SU(2)`$ lift sign can shift $`\nu_{\mathrm{ch}}`$ by $`d = 3`$.
   - Topological connectivity of $`\gamma^3 \simeq (\gamma^{-1})^3`$ in initial-data space does **not** produce a nonzero switching rate: exact saturation $`\Delta_{\mathrm{sat}} = 0`$ forbids spontaneous switching, and these results provide neither an open-space finite-body lifetime nor unit amplitudes.
2. **Package 279 (`packet_279/REJECTED.md`):**
   - Universal local cancellation of full vector $`\mathbf{q}`$ on arbitrarily small balls is incompatible with motion ($`N_t = 0`$).
   - Cyclic quarter-period sampling cannot be equated to two independent half-shifts: vanishing tetrahedral volume (coplanarity) differs from collinear flat-stop degeneration ($`n^{(k)} = 0`$).
   - Exactly symmetric initial data cannot break their own symmetry under unique smooth evolution; open-space transport produces zero dipole and zero on-axis signal, leaves no static source after the fronts depart, and gives no static force law.
   - At finite $`\varepsilon = 0.01, m = 2`$, global $`N = 96, 160`$ quadratures are underresolved and preserved verbatim in `starts.json` alongside converged composite quadratures in `composite.json`; no finite $`\varepsilon`$ is claimed as a theorem threshold, and no 3D grid evolution was run.
3. **Package 280 (`packet_280/REJECTED.md`):**
   - Zero group speed does **not** imply packet persistence: at $`\alpha > 0`$, the retuned slow simple wave steepens to gradient blow-up in $`O(1/\alpha)`$ time.
   - Zero lab energy excess $`E_G = 0`$ of the escaping branch does not mean zero work ($`\mathcal{B}_G = (1 - k_{\mathrm{bg}}^2)E/2 > 0`$).
   - Early draft sign/completeness corrections are preserved verbatim in the archive (`PRICE-FIRST.md` sign corrected from $`v + \gamma w`$ to $`v - \gamma w`$ in `PRICE.md`; `VIRIAL-FIRST.md` longitudinal component $`d V`$ completed in `VOLUME.md`).
   - All `24` rows of `tail.json` are formal incompatibility checks ($`g_{\mathrm{cr}} < 0, H_{\mathrm{tail}} > 0`$: no real latitude profile exists); no long-time 3D nonlinear stability evolution was run.
4. **Package 281 (continuum exclusions & external-mesh archival hygiene):**
   - Two nonzero responses in separate experiments do not constitute two simultaneous transverse waves; averaged $`\delta\bar B`$ loses one horizontal mode identically, and every fixed real linear combination $`S + \sigma T_{\cdot z}`$ has a blind direction.
   - Linear shift-to-shift scattering is identically blind to $`\theta \mapsto -\theta`$; omitting the twist relaxation term in $`\mathcal{S}_{e L}`$ loses $`-2/3`$ and reverses sign at $`90^\circ`$.
   - The pre-refinement finite-difference failure (`shear_fd.json`, rel. err. $`> 2.031 \times 10^{-5}`$ at $`N = 128, \varepsilon = 0.0025`$) is preserved verbatim alongside the passing analytic-derivative verification (`shear.json`).
   - Auxiliary algebraic checks performed on external-comparison mesh parameters (`inputs.json`, `raw/angular.json`, `raw/cost.json` at area $`4\pi^2/\sqrt{3}, \alpha = 0.003095`$) are explicitly excluded from `PAPER_LXXV_PRIMARY_INPUTS.zip` (itemized by exact SHA-256 in `manifest.json`) and from Tier II tables to preserve strict primary-evidence purity; all continuum theorems (Theorems 5.1–5.2) are proved self-containedly from $`\mathcal{L}_\alpha`$ and verified on the clean primary JSONs (`theta.json`, `pair.json`, `shear.json`, `shear_fd.json`).

### 6.2 `OPEN` Ledger (Table 18)

*Table 18. Consolidated `OPEN` ledger across Packages 278–281 (`19` open problems; every primary archive path is verified present inside `PAPER_LXXV_PRIMARY_INPUTS.zip` with strict `open` polarity).*

| ID | Pkg | Status | Primary Archive Path | Open Problem Statement |
|---|---|---|---|---|
| `O278-1` | `278` | `open` | `packet_278/OPEN.md` | Existence of a real smooth PDE trajectory connecting opposite triple-copy neighbourhoods when exact saturation is relaxed ($`\Delta_{\mathrm{sat}} > 0`$) at fixed $`P, Q`$, measuring isometry-reduced distance and window currents. |
| `O278-2` | `278` | `open` | `packet_278/OPEN.md` | Exact minimal momentum budget $`P_*`$ of the triple-copy switching homotopy at fixed $`L_{\mathrm{z}}`$ (including paths leaving the fixed rank-2 bundle). |
| `O278-3` | `278` | `open` | `packet_278/OPEN.md` | Continuation of exact horizontal $`\alpha = 0`$ waves to $`\alpha > 0`$ with proved regularity time $`\Omega(\beta^{-1/2})`$, controlling transverse deformation, concentration, and section-neutrality drift. |
| `O278-4` | `278` | `open` | `packet_278/OPEN.md` | Opening both longitudinal and transverse boundaries: construction of a finite self-confined body, nucleation from a degree-0 neutral background, or long-range static force. |
| `O278-5` | `278` | `open` | `packet_278/OPEN.md` | Behaviour of the chiral class under loss of smoothness or weak solutions, and any relation to unit dynamics or finite-graph transitions. |
| `O279-1` | `279` | `open` | `packet_279/OPEN.md` | Large-gradient regime of four-site cancellation: whether strict monotonicity of $`\mathcal{A}(v)`$ fails on admissible smooth histories with $`D > 0`$ and how collinear degeneracies split the frame. |
| `O279-2` | `279` | `open` | `packet_279/OPEN.md` | Spectral and nonlinear stability of the periodic degree $`\pm 2`$ benchmark under general axis-breaking perturbations, and full side-boundary flux balance beyond first background contact. |
| `O279-3` | `279` | `open` | `packet_279/OPEN.md` | Fourth-order $`O(\varepsilon^4)`$ nonlinear corrections to open-space two-ball transport: whether suppressed low angular moments reappear at $`O(\varepsilon^4)`$, large-offset dominance, and finite-amplitude dynamics. |
| `O279-4` | `279` | `open` | `packet_279/OPEN.md` | Alternative classes with persistent stationary tails or constrained collective variables beyond fixed $`N`$, free $`\Pi`$ cell-charge modulation, and the nature of any stable localized sign. |
| `O279-5` | `279` | `open` | `packet_279/OPEN.md` | Global $`L^1`$ control on growing spheres for the two non-axial components of $`\mathbf{q}`$, whose currents contain linear terms not covered by the quadratic axial estimate. |
| `O280-1` | `280` | `open` | `packet_280/OPEN.md` | Existence of a 3D confined branch violating $`\lvert N_t\rvert \le 1`$ at $`\alpha = 0`$ (with sign-changing $`A_{\mathrm{vir}}`$ or $`A_{\mathrm{vir}} \equiv 0`$ at $`\lvert N_t\rvert > 1`$) or non-axial transverse restructuring at $`\alpha > 0`$. |
| `O280-2` | `280` | `open` | `packet_280/OPEN.md` | Nonlinear 3D evolution of an arrested full-turn remnant on a large opened transverse period under small transverse modulation at fixed $`P, Q`$, tracking probe phases, side flux, and $`\min D`$. |
| `O280-3` | `280` | `open` | `packet_280/OPEN.md` | Full two-component evolution at $`\alpha > 0`$ from neutral-start data ($`Q = P = \Theta_{\mathrm{sl}} = 0`$) after fast-branch departure, and weak continuation criteria beyond simple-wave shock time $`t_*`$. |
| `O280-4` | `280` | `open` | `packet_280/OPEN.md` | Global energy infimum beyond the equatorial neighbourhood when maps may cross the poles or carry steep inclinations, and dynamical accessibility between distinct winding classes at equal $`Q, P`$. |
| `O280-5` | `280` | `open` | `packet_280/OPEN.md` | Dynamical self-selection of transverse area, width, and quantized charge magnitude without imposing external return-plateau conditions. |
| `O281-1` | `281` | `open` | `packet_281/OPEN.md` | Direct full-field numerical scattering of an oblique shift wave across two separated opposite turns away from dispersion crossings, testing Theorem 5.1(2) cancellation at $`0 \bmod 2\pi`$ and doubling at $`\pi`$. |
| `O281-2` | `281` | `open` | `packet_281/OPEN.md` | Dynamical persistence of the quadratic finite-shear column-integrated polarization sign after Cauchy release, and energy bounds on transverse dipole without assuming $`N - m \in H^1`$. |
| `O281-3` | `281` | `open` | `packet_281/OPEN.md` | Single-observable $`B`$ with two transverse waves in all directions requires breaking the through-going column axis so $`V \mapsto \langle m\cdot(V \times \nabla m)\rangle`$ reaches rank $`3`$ with positive relaxed stiffness; neither no-go theorem nor stable example exists yet. |
| `O281-4` | `281` | `open` | `packet_281/OPEN.md` | Finite transverse domain, scale selection, full 3D isotropy, simultaneous $`\alpha \downarrow 0, q_{\mathrm{bl}} \downarrow 0`$ limit, and persistence of nonzero integral charges upon opening all boundaries. |

---
