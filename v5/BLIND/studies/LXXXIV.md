# Study LXXXIV

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. Local notation, section and equation numbers belong to this study. Verify the action and the exterior in each argument. The common starting point is [A–C](../base/CORE.md). References to original tables and computations describe the source edition. A missing line is marked below.

## 1. Action, Rotor Background Kinematics, Symbol Conventions, and Verification Architecture

All continuum theorems, algebraic obstructions, exact-rational certificates, and numerical controls in this monograph refer strictly to the unmodified, potential-free determinantal $`S^2`$ sigma-model action on four-dimensional Minkowski spacetime $`\mathbb{R}^{1,3}`$ (flat signature $`-+++`$, unit speed $`c = 1`$) at its pure root branch $`\alpha = 0`$:

```math
\mathcal{L}_0(N, \partial N) = 1 - \sqrt{D}, \qquad g_{\mu\nu} = \eta_{\mu\nu} + \partial_\mu N \cdot \partial_\nu N, \qquad D = -\det(g) = \det(M) > 0,
```

where $`N : \mathbb{R}^{1,3} \to S^2 \subset \mathbb{R}^3`$ is a smooth unit-vector field ($`\lvert N\rvert = 1`$), $`L = (N_1, N_2, N_3)`$ is the spatial gradient matrix on $`T_N S^2`$, $`V = N_t`$, $`A = I + L L^{\mathsf{T}}`$, $`M = A - V V^{\mathsf{T}}`$, $`G = L^{\mathsf{T}} L`$, and $`\Lambda = \sqrt{D}\,M^{-1}`$ ($`\det\Lambda = 1`$, $`M > 0`$). Throughout Packages 314–317, evolution takes place on a live subluminal equatorial background rotor about the axis $`e_3`$:

```math
N_b(t) = \mathcal{R}_3(a t)e_1, \qquad 0 < a < 1, \qquad s = \sqrt{1 - a^2}, \qquad q_b = \frac{a}{s}, \qquad K = e_3 \times N.
```

The exact graphical Euler–Lagrange equation and Legendre-dual densities and fluxes are

```math
g^{\mu\nu}\bigl(\nabla^\eta_\mu \partial_\nu N + (\partial_\mu N \cdot \partial_\nu N)N\bigr) = 0, \qquad \Pi = \Lambda V = \rho A^{-1} V, \qquad \rho = \frac{\det A}{\sqrt{D}} = \sqrt{\det A + \Pi^{\mathsf{T}} A \Pi},
```

```math
q = K^{\mathsf{T}} \Pi, \qquad j = -L^{\mathsf{T}}\Lambda K, \qquad S = -L^{\mathsf{T}}\Pi, \qquad T_{ij} = (L^{\mathsf{T}}\Lambda L)_{ij} - \sqrt{D}\,\delta_{ij}, \qquad w = \rho - a q - s, \qquad F = S - a j,
```

where the vacuum constant is kept in $`\rho = T^{00}`$ and $`T_{ij}`$ (so background values are $`\rho_b = 1/s`$, $`T_{b,ij} = -s\delta_{ij}`$, $`q_b = a/s`$, $`w_b = 0`$, $`F_b = 0`$). By the Euler–Lagrange equation, the four currents $`(\delta q, j)`$ ($`\delta q = q - q_b`$), $`(\rho - 1/s, S)`$, $`(S_j, T_{ij})`$, and $`(w, F)`$ are exactly divergence-free. Every finite tangent vector $`\Pi \in T_N S^2`$ yields $`V = A\Pi/\rho`$ and $`D = (\det A / \rho)^2 > 0`$, and every null vector of the induced metric $`g = \eta + dN^{\mathsf{T}} dN`$ obeys $`\eta(V, V) = -\lvert dN(V)\rvert^2 \le 0`$, so causal cones of $`g`$ never exceed the flat light cone.

To prevent any symbol collision across Sections 1–6, every section-local quantity carries an explicit disambiguated symbol:
- **Global:** $`0 < a < 1`$, $`s = \sqrt{1 - a^2}`$, $`q_b = a/s`$, $`L = (N_i)`$, $`V = N_t`$, $`A = I + L L^{\mathsf{T}}`$, $`M = A - V V^{\mathsf{T}}`$, $`G = L^{\mathsf{T}} L`$, $`D = \det M > 0`$, $`\Lambda = \sqrt{D}\,M^{-1}`$, $`\Pi = \Lambda V`$, $`\rho = \det A/\sqrt{D}`$, $`K = e_3 \times N`$, $`q = K^{\mathsf{T}}\Pi`$, $`\delta q = q - q_b`$, $`j = -L^{\mathsf{T}}\Lambda K`$, $`S = -L^{\mathsf{T}}\Pi`$, $`T_{ij}`$, conserved work density $`w = \rho - a q - s`$, work flux $`F = S - a j`$.
- **Section 2 (Package 314):** regular polar thread $`\Gamma`$ ($`N = \pm e_3`$), horizontal area dual $`B = \nabla N_1 \times \nabla N_2`$, normal thread velocity $`U`$ ($`L U = -V`$, $`U \perp \ker L`$), normal-circle winding $`\nu = \mathrm{sgn}(m \cdot B)`$, directional derivative $`\mathcal{D}q = (\partial_r - u_r\partial_z/u_z)q`$, small-tube radius $`d`$, arc length $`\ell`$; small-parameter slow rotor $`a/s = h^2`$, scaled coordinates $`N = (h X, h Y, \sqrt{1 - h^2(X^2 + Y^2)})`$, cylindrical variables $`(r, Z)`$ with $`u = \lvert x\rvert`$, harmonic polynomials $`H_2 = r^2 - 2 Z^2`$ and $`H_3 = Z H_2 + \frac{4}{5} u^2 Z`$, spherical mean $`P_t f = t\frac{1}{4\pi}\int_{S^2} f(x + t n)\,d\Omega_n`$, orientation sign $`\sigma = \pm 1`$, axial drift speed $`v > 0`$, slope $`b > 0`$, plateau $`[u_-, u_+]`$ and cutoff $`u_c`$, collapse timescale $`t_c = [7 R^2/(24 b v)]^{1/3}`$, $`\lambda = t/t_c`$, and exact closure time $`t_{\mathrm{end}}(\sigma)`$.
- **Section 3 (Package 315):** moving polar-loop speed $`u = \lvert U\rvert \in (0, 1)`$, Lorentz factor $`\gamma = (1 - u^2)^{-1/2}`$, boosted axisymmetric coordinates $`x = \gamma(z - u t)`$, $`\tau = \gamma(t - u z)`$, $`y = r - R`$, co-moving rotor ansatz $`N = \mathcal{R}_3(\omega\tau)m(x, y)`$ ($`\omega = a\gamma`$, $`k = \omega u`$), thread slopes $`m_x = (p, 0)`$ ($`p = \ell/\gamma > 0`$), $`m_y = (0, c)`$ ($`c \neq 0`$), $`A_0 = 1 + p^2`$, $`B_0 = 1 + c^2 = s^2 A_0`$, boosted work-flux field $`\mathcal{F}_i = T'^{ix} + s\delta_{ix} + \omega u j'_i`$, stream functions $`H_f`$ ($`\partial_x H_f = -r f_y`$, $`\partial_y H_f = r f_x`$), jet parameters $`\lambda`$, $`C`$, $`d_0 = c^2/R`$, $`l = \omega u p c`$, $`C_0 = C + d_0/2`$, $`L_0 = l + d_0/2`$, Jacobian determinant $`\Delta = L_0^2 - C_0^2 - \lambda^2`$, adapted coordinates $`X = x/\sqrt{s}`$, $`Y = \sqrt{s}\,y`$, $`P = X^2 + Y^2`$, quartic coefficient $`\kappa = -14143/102400`$, and first-order velocity perturbation $`\delta V = \varepsilon z \chi P_N e_1`$ along $`D_t = \partial_t + u\partial_z`$.
- **Section 4 (Package 316):** closed polar loop $`X(t, \theta)`$, speed element $`g = \lvert X_\theta\rvert`$, unit tangent $`e = X_\theta/g`$, curvature $`\kappa = \partial_\theta e/g`$, normal velocity $`U = X_t - e(e \cdot X_t)`$, work velocity $`v = F/w`$, flow map $`\Phi_{0,t}`$, rigid return $`G_T x = C_T + O_T x`$, return map $`\mathcal{P} = G_T^{-1} \circ \Phi_{0,T}`$, longitudinal return $`\sigma_T`$ and stretch $`J_\parallel = \exp[-\int_0^T \kappa \cdot U\,dt]`$, normal-plane derivative $`B_\perp`$; elliptical nonplanar deformation $`X(t, \theta) = (A\cos\theta, B\sin\theta, Z)`$ ($`A > B > 0`$), $`Z = \delta[f(\theta)(\cos\phi - 1) + \epsilon h(\theta)\sin\phi]`$, $`\phi = \Omega t - \sin(\Omega t)`$, $`f = \cos 2\theta`$, $`h = \sin 3\theta + \eta\cos 4\theta`$ (or $`h = \sin 2\theta`$), fixed endpoints $`\theta_+ = \pi/2`$, $`\theta_- = 3\pi/2`$, normal-cap signed work flux $`P_d(\theta)`$ and density $`p(\theta) = \lim_{d \to 0} P_d/(\pi d^2)`$, linearized normal operator $`D_\perp`$ and fundamental return matrix $`\mathcal{B}(\epsilon, c)`$, $`I = \int_0^T u^2\,dt`$, $`K_* = \int_0^T u \kappa_1\,dt = -\log J_\parallel`$, and kinematic-screw tilt amplitude $`b_{\mathrm{tilt}}`$ and passage time $`T_{\mathrm{pass}}`$.
- **Section 5 (Package 317):** subsonic relative cycle $`N(t, x) = \mathcal{R}_3(a t)m(t, y)`$, $`y = x - v t`$, $`m(t + T, y) = m(t, y)`$, $`\lvert v\rvert < s`$, period average $`\bar{(\cdot)}`$, exterior phase/latitude $`(\psi, z)`$ and smooth periodic interior extension $`f`$, co-moving time derivative $`D_t = \partial_t\rvert_y - v \cdot \nabla_y`$, integrable profile densities $`(q_c, j_c, S_c, T_c)`$ and integrals $`(Q_c, J_c, P_c, \mathcal{T}_c)`$, $`W = \int \bar{w}`$, $`E_c = W + a Q_c`$, $`B = I - v v^{\mathsf{T}}/s^2`$, $`H = j_c - v q_c`$, $`D_c = \int H`$, $`C = v \cdot D_c/(s^2 - \lvert v\rvert^2)`$, anisotropic Green function $`G_B(y) = (4\pi\sqrt{\det B}\,\lvert B^{-1/2} y\rvert)^{-1}`$, star-shaped window limit $`Q[h]`$, canonical functional $`\mathcal{A} = W - v \cdot P_c`$ with pointwise density $`a_{\mathcal{A}}`$, pointwise trace gap $`g = \mathrm{tr}\,\Lambda - (s + 1/s) - a^3\delta q + a^2 w \ge 0`$, $`G = \int \bar{g}`$, rotated canonical momentum $`\Pi_{\mathrm{rot}} = \mathcal{R}_3(-a t)\Pi`$, and internal cycle work $`I = \int \overline{\Pi_{\mathrm{rot}} \cdot \partial_t\rvert_y m - q_b \partial_t\rvert_y f}`$.

Throughout this monograph, three epistemic tiers are strictly separated:
- **Tier I (Exact Continuum Theorems, Theorems 2.1–5.2):** Every single-slice polar-thread identity, excess-exchange floor, neutral drifting-ring construction, finite-time axial closure and signed splitting law, co-moving work-stream classification, degenerate compatibility constraint, exact rational quartic closure and off-thread cell splitting, first-order free velocity-release law, nonaxisymmetric work-return area and invariant-cone obstruction, Cauchy–Kowalevski full-cycle realization, lateral side-exchange law, normal rotation operator and complex-multiplier separation, subsonic intrinsic line charge, star-window ambiguity, momentum-induced absolute-summation equivalence, and stress-trace sign dichotomy is derived strictly inside unmodified $`\mathcal{L}_0`$ with complete hypotheses, exact signs, and explicit limit orders.
> [Line omitted in this extract.]
- **Tier III (Exclusions, Negative Controls, and `OPEN` Ledger, Section 6 & Table 12):** Every rejected mechanism, negative control (including the Package 314 preregistered radius-screen failure at $`(\sigma = +1, v = 0.01, t = 6)`$, the Package 315 earlier axial-compatibility typo correction and zero-linear-part saddle counterexample, the Package 316 non-monotonicity error refusal at $`\delta = 0.025`$ and ideal-circle azimuthal-label separation, and the Package 317 far-field vanishing-work charge shift and interior-extension dependence of instantaneous $`Q_t`$), and all `16` open dynamical problems across Packages 314–317 are recorded transparently with verified `packet_314..317/OPEN.md` archive paths inside `PAPER_LXXXIV_PRIMARY_INPUTS.zip`.

---

<a id="p314"></a>
## 2. Moving Polar-Ring Current Dipoles, Neutral Drifting Rings, and Signed Closure Splitting (Package 314)

### Tier I — Exact Continuum Results

**Theorem 2.1 (Single-Slice Polar-Thread Identities, Dipole Readout, and Co-Moving Excess-Exchange Floor):**
*Let $`N : \mathbb{R}^{1,3} \to S^2`$ be a smooth solution of the unmodified $`\mathcal{L}_0`$ equation with $`D > 0`$ on the live equatorial rotor $`N_b = \mathcal{R}_3(a t)e_1`$ ($`0 < a < 1`$, $`s = \sqrt{1 - a^2}`$, $`q_b = a/s`$). Let $`\Gamma`$ be an isolated regular component of the polar preimage $`N = \pm e_3`$ on the time slices considered, with horizontal area dual $`B = \nabla N_1 \times \nabla N_2 \neq 0`$ and normal thread velocity $`U`$ defined by $`L U = -V`$, $`U \perp \ker L`$.*

1. *(Exact single-slice identities and dipole profile.) At every point of $`\Gamma`$ (including points where the geometric zero speed satisfies $`\lvert U\rvert \ge 1`$):*

```math
q = 0, \qquad j = 0, \qquad \nabla \times j = -(\mathrm{tr}\,\Lambda)\,B, \qquad \nabla q = \rho\,B \times \left(U - \frac{S}{\rho}\right), \qquad U - \frac{S}{\rho} = (I + G)^{-1} U.
```

   *Consequently, on a small oriented normal circle of radius $`d \to 0`$ with unit normal $`m`$ (where the local winding is $`\nu = (2\pi)^{-1}\oint d\arg(N_1 + i N_2) = \mathrm{sgn}(m \cdot B)`$):*

```math
\lim_{d \to 0}\frac{1}{\pi d^2}\oint j \cdot dx = -(\mathrm{tr}\,\Lambda)\,m \cdot B, \qquad (B \times U) \cdot \nabla q = \rho\lvert B\rvert^2\,U^{\mathsf{T}}(I + G)^{-1} U > 0 \quad (U \neq 0).
```

   *In particular, any moving polar thread carries a simple dipole profile of full $`q`$ (attaining both signs arbitrarily close to $`\Gamma`$, whereas the excess $`q - q_b`$ is strictly negative on both sides in a sufficiently small neighbourhood), and the normal velocity is reconstructible from a single slice via $`U = S/\rho - (B \times \nabla q)/(\rho\lvert B\rvert^2)`$. Under target pole reflection $`N_3 \mapsto -N_3`$ at fixed $`(N_1, N_2)`$, both $`B`$ and the circulation and dipole readouts are strictly invariant. On a circular ring with outward radial direction $`e_r`$, forward axis $`e_z`$, $`m = e_r \times e_z`$, and $`U = u_r e_r + u_z e_z`$ ($`u_z > 0`$), the invariant directional derivative*

```math
\mathcal{D}q = \left(\partial_r - \frac{u_r}{u_z}\partial_z\right)q = -\frac{\rho(m \cdot B)}{u_z}\,U^{\mathsf{T}}(I + G)^{-1} U
```

   *has sign determined intrinsically by the ring's exterior, its forward motion, and the background rotor direction, without choosing a pole label or curve orientation.*
2. *(Exact small-tube budgets and two-sided excess-exchange floor.) For any smooth moving domain $`\Omega(t)`$ and conserved density-flux pair $`(p, \mathcal{J})`$ from Section 1, $`\frac{d}{dt}\int_{\Omega(t)} p = -\int_{\partial\Omega(t)}(\mathcal{J} - p U_\partial)\cdot n`$. On a regular compact equidistant tube $`\Omega_d`$ of radius $`d \to 0`$ around $`\Gamma`$ (length $`\ell = \int_\Gamma dl`$):*

```math
\int_{\Omega_d} q = O(d^4), \qquad \int_{\Omega_d}(q - q_b) = -q_b\pi d^2\ell + O(d^4), \qquad \int_{\Omega_d} w = \pi d^2\int_\Gamma(\rho - s)\,dl + O(d^4),
```

   *and the first-order unsigned excess flux across the moving tube wall obeys the exact positive obstruction (for fixed $`a > 0`$ and fixed data as $`d \to 0`$):*

```math
\lim_{d \to 0}\frac{1}{d}\int_{\partial\Omega_d}\lvert(j - (q - q_b)U_\partial)\cdot n\rvert\,dA = 4 q_b\int_\Gamma \lvert U\rvert\,dl,
```

   *while the corresponding unsigned work-flux limit equals $`4\int_\Gamma \lvert s U - \rho(I + G)^{-1} U\rvert\,dl`$ (and the unsigned full $`q`$ limit vanishes). Thus zero net signed flux is a weak test compatible with $`O(d)`$ two-sided background sweeping, whereas pointwise-autonomous excess transport at $`O(d)`$ is excluded whenever $`a > 0`$ and $`U \neq 0`$ (without excluding finite-radius distributions with internal circulation).*

*Proof outline.* Since $`K = e_3 \times N = 0`$ on $`\Gamma`$, both $`q = K^{\mathsf{T}}\Pi`$ and $`j = -L^{\mathsf{T}}\Lambda K`$ vanish on $`\Gamma`$, and derivatives of $`\Lambda`$ drop from $`\partial_i j_k - \partial_k j_i = -(J N_i)^{\mathsf{T}}\Lambda N_k + (J N_k)^{\mathsf{T}}\Lambda N_i = -(\mathrm{tr}\,\Lambda)\det(N_i, N_k)`$ (with $`J(x, y) = (-y, x)`$ in the horizontal tangent plane). From $`L U = -V`$ and $`\Pi = \rho A^{-1} V = -\rho L(I + G)^{-1} U`$, one obtains $`S/\rho = G(I + G)^{-1} U`$, $`U - S/\rho = (I + G)^{-1} U`$, and $`\partial_i q = \det(N_i, \Pi)`$, yielding $`\nabla q = \rho B \times (I + G)^{-1} U`$. Integrating $`\lvert\cos\theta\rvert`$ around normal circles of radius $`d`$ where $`j, q = O(d)`$ and $`q_b`$ is constant yields $`4 q_b \int_\Gamma \lvert U\rvert\,dl`$. $`\square`$

**Theorem 2.2 (Pointwise-Neutral Drifting Polar Rings, Cutoff Sensitivity, Global Late-Time Exclusion, and Signed Axial Closure Splitting):**
*Fix any finite observation duration $`L > 0`$, ring radius $`R > 0`$, interval $`I = [t_0, t_0 + L]`$ with $`0 < u_- < t_0 - 2 R < t_0 + L + 2 R < u_+ < u_c`$, slope $`b > 0`$, and orientation $`\sigma \in \{-1, +1\}`$. On the slow equatorial rotor $`a/s = h^2`$ ($`0 < h \ll 1`$, $`N_b(0) = (0, -1, 0)`$), define smooth pole-free initial Cauchy data in the horizontal chart $`N = (h X, h Y, \sqrt{1 - h^2(X^2 + Y^2)})`$ by*

```math
X_0 = \xi, \qquad Y_0 = -1, \qquad (p_1, p_2) = h(1 - \xi\zeta, \zeta) \qquad \Longrightarrow \qquad q = N_1 p_2 - N_2 p_1 \equiv h^2 = q_b \text{ pointwise},
```

*where $`\xi, \zeta`$ are smoothly cut off to zero near $`u = \lvert x\rvert = 0`$ and for $`u \ge u_c`$ with plateau $`[u_-, u_+]`$ on which*

```math
\xi = -u - \sigma R^2 \log(u/u_*) + \frac{15}{7}\sigma H_2, \qquad \zeta = \frac{1 + b v t_0}{u} + \frac{3 b Z}{2 u} - b v, \qquad H_2 = r^2 - 2 Z^2, \quad v > 0,
```

*glued outside $`u_c + 2 T + 3`$ along a smooth meridian transition to the exact rotor (and optionally paired with distant inverted copies and equatorial vertical-momentum balancers to equalize global budgets $`\Delta\mathbf{Q} = \mathbf{P} = \mathbf{J} = 0`$, $`H_{\mathrm{Hopf}} = 0`$, and equal work $`W`$ without entering the causal past of $`\{u \le 2 R\} \times [0, T]`$).*

1. *(Drifting polar ring of prescribed orientation and exact leading wave.) On any fixed causal cone, $`X = X^{(0)} + O_T(h^2)`$ and $`Y = Y^{(0)} + O_T(h^2)`$ in $`C^m`$ with $`D = 1 + O_T(h^2) > 0`$, where $`X^{(0)} = t + \partial_t P_t\xi - P_t(\xi\zeta)`$ and $`Y^{(0)} = -1 + P_t\zeta`$. Using $`P_t(H_l/u) = c_l H_l`$ with $`c_l = \int_0^1 (1 - y^2)^l\,dy`$ ($`(c_0, c_1, c_2, c_3) = (1, 2/3, 8/15, 16/35)`$) and $`t + \partial_t P_t f - P_t(f/u) = -\sigma R^2`$ for $`f = -u - \sigma R^2\log(u/u_*)`$, on $`I \times \{u \le 2 R\}`$:*

```math
Y^{(0)} = b\bigl[Z - v(t - t_0)\bigr], \qquad X^{(0)} = \sigma(H_2 - R^2) - b\,P_t\left[\xi\left(\frac{3 Z}{2 u} + v\left(\frac{t_0}{u} - 1\right)\right)\right].
```

   *For fixed $`b > 0`$, sufficiently small $`v > 0`$, and then sufficiently small $`h > 0`$, the ball $`\{u \le 2 R\}`$ contains a unique regular polar ring on $`I`$ with $`Z = v(t - t_0) + O(h^2)`$, $`r = R + O_I(v) + O(h^2)`$, $`\lvert U\rvert < 1`$, $`\dot{Z} > v/2`$, winding $`\nu = \sigma`$, and circulation and forward dipole sign $`-\sigma`$.*
2. *(Plateau-cutoff sensitivity and global late-time exclusion.) For $`t > u_c + 2 R`$, the ball $`\{u \le 2 R\}`$ obeys $`X^{(0)} = t`$, $`Y^{(0)} = -1`$ (no polar zeros on any fixed post-exit interval before arrival of the outer transition). Comparing two cutoffs sharing the same $`\sigma`$ and agreeing identically up to $`u_+`$ yields identical early histories inside $`\{u \le 2 R\}`$ for $`t < u_+ - 2 R`$, yet at a common late time the shorter cutoff has no polar zero whereas the longer plateau retains the ring — refuting inference of autonomy from long finite-window persistence. Moreover, for any $`t > T_* = \max(2 u_c, u_c^2\lVert\zeta\rVert_\infty)`$, the spherical-cap fraction intersecting $`\{\lvert x\rvert \le u_c\}`$ is bounded by $`u_c^2/(2 t^2)`$, forcing $`Y^{(0)} < -1/2`$ everywhere and hence **no polar thread anywhere in $`\mathbb{R}^3`$** on any fixed late interval $`[T_1, T]`$ ($`T > T_1 > T_*`$) once $`h`$ is sufficiently small (without ruling out rebirth after $`T`$).*
3. *(Finite-time axial closure inside an extended plateau and signed closure splitting.) Extending the plateau past $`2 t_c + 2 R`$ where $`t_c = [7 R^2/(24 b v)]^{1/3}`$ and $`\lambda = t/t_c`$, the harmonic identity $`P_t(Z H_2/u) = \frac{16}{35} H_3 - \frac{16}{15}(t^2 + u^2/5)Z`$ ($`H_3 = Z H_2 + \frac{4}{5} u^2 Z`$) inserts the neutral-product term $`+\sigma\frac{24}{7} b v t^2(t - t_0)`$ into $`X^{(0)}`$ on $`Z = v(t - t_0)`$. On every compact subset of $`0 < \lambda < 2`$, $`0 \le r \le 2 R`$,*

```math
\sigma X^{(0)}\bigl(t, r, v(t - t_0)\bigr) = r^2 - R^2 + R^2\lambda^3 + O(t_c^{-1}), \qquad \frac{r}{R} \longrightarrow \sqrt{1 - \lambda^3} \quad (0 < \lambda < 1),
```

   *so the polar ring shrinks and closes on the axis at $`t_{\mathrm{end}}/t_c = 1 + O(t_c^{-1})`$ while the dependence sphere still lies entirely inside the plateau. Retaining the exact $`O(t_c^{-1})`$ axial contribution from $`f = -u - \sigma R^2\log(u/u_*)`$ ($`P_t u = t^2 + Z^2/3`$ on the axis) refines this on $`r = 0, Z = v(t - t_0)`$ (writing $`T = t_c`$) to*

```math
\sigma X^{(0)} = R^2(\lambda^3 - 1) + \frac{R^2\lambda^2}{T}\left(-t_0 + \frac{7\sigma}{48}\right) + O\!\left(\frac{\log T}{T^2}\right),
```

   *giving the exact sequential-limit ($`h \to 0`$ then $`v \to 0`$) closure-time expansion and non-vanishing signed splitting*

```math
t_{\mathrm{end}}(\sigma) = T + \frac{t_0}{3} - \frac{7\sigma}{144} + O\!\left(\frac{\log T}{T}\right), \qquad t_{\mathrm{end}}(-) - t_{\mathrm{end}}(+) \longrightarrow \frac{7}{72}.
```

   *Adding a pointwise-neutral horizontal-radial momentum shift $`\eta v/u`$ to $`\zeta`$ shifts both times identically by $`\eta/(3 b)`$ (preserving $`7/72`$ if $`\eta`$ is common, or reversing the order if preparations differ in $`\eta`$), proving that $`t_{\mathrm{end}}`$ depends on the full Cauchy angular composition rather than meridian degree alone.*

### Tier II — Primary-JSON Verified Numerical Certificates (Package 314)

*Table 1. Moving polar ring leading-wave profile from `packet_314/raw/controls.json` (`32×64` Gauss–azimuth quadrature, $`R = 1`$, $`t_0 = 4`$, $`b = 1/5`$, $`v = 0.01`$, $`u_* = 1`$; $`B_0`$, $`\partial_r q`$, and $`\mathrm{rot}\,j`$ divided by $`h^2`$ as $`h \to 0`$). Maximum leading-wave residuals across all `24` `ring` and `8` `cap` rows: zero residual $`\le 1.812 \times 10^{-12}`$, plane $`\le 4.441 \times 10^{-16}`$, cutoff matching `0`, static $`v = 0`$ control $`\le 6.603 \times 10^{-13}`$, velocity/orientation $`\le 9.230 \times 10^{-17}`$, wave dipole $`\le 1.700 \times 10^{-12}`$, wave curl $`\le 1.773 \times 10^{-10}`$, cap harmonics $`\le 1.021 \times 10^{-13}`$, neutrality $`\le 7.106 \times 10^{-15}`$, cutoff separation $`\le 1.805 \times 10^{-16}`$, `16×32`-vs-`32×64` ring mesh diff $`\le 2.190 \times 10^{-10}`$. At $`(\sigma = +1, v = 0.01, t = 6)`$, the ring radius $`r = 0.6994278711`$ drops below the preregistered $`0.7`$ screen on both resolutions (`0.699427871113` at `16×32`, `0.699427871114` at `32×64`), documenting early radial shrinkage prior to axial closure.*

| $`\sigma`$ | $`t`$ | $`r`$ | $`U_r`$ | $`U_z`$ | $`B_0`$ | $`\partial_r q`$ | $`\mathrm{rot}\,j`$ |
|---|---|---|---|---|---|---|---|
| `-1` | `4` | `0.9957779512` | `-0.05333893696` | `0.01` | `-0.4016951111` | `0.004016951111` | `0.8033902223` |
| `-1` | `5` | `0.9085278143` | `-0.128147286` | `0.01` | `-0.3666470726` | `0.003666470726` | `0.7332941452` |
| `-1` | `6` | `0.7157733478` | `-0.2794855777` | `0.01` | `-0.2889711884` | `0.002889711884` | `0.5779423768` |
| `1` | `4` | `0.9964368642` | `-0.05736026354` | `0.01` | `0.4014294801` | `-0.004014294801` | `-0.8028589603` |
| `1` | `5` | `0.9036538924` | `-0.135596689` | `0.01` | `0.3641982019` | `-0.003641982019` | `-0.7283964039` |
| `1` | `6` | `0.6994278711` | `-0.2977362472` | `0.01` | `0.2819991902` | `-0.002819991903` | `-0.5639983803` |

*Table 2. Local nonlinear tangent-jet verification at $`a = 3/5`$ (`packet_314/raw/controls.json` `jets`, fine circle $`n = 256`$, $`d = 5 \times 10^{-5}`$, both orientations $`\sigma = \pm 1`$, both target poles $`s_{\mathrm{pole}} = \pm 1`$, static $`v = 0`$ and oblique moving $`v = 1`$ with $`U = (0.18, 0.27)`$). Across all `16` jet rows (`128`/`256` nodes) and `8` discrete meridian-turn rows: minimum $`D = 2.798780671 \ge 2.798`$, determinant error $`\le 5.297 \times 10^{-9}`$, energy-flux error $`\le 2.221 \times 10^{-16}`$, dipole gradient error $`\le 4.530 \times 10^{-10}`$, curl error $`\le 2.116 \times 10^{-9}`$, unsigned excess-flux $`f_Q`$ error $`\le 9.722 \times 10^{-5}`$, unsigned work-flux $`f_W`$ error $`\le 1.822 \times 10^{-5}`$, winding error $`\le 3.331 \times 10^{-16}`$, and exact target pole-reflection invariance (`0`).*

| $`\sigma`$ | $`s_{\mathrm{pole}}`$ | $`v`$ | $`D`$ | $`\rho`$ | $`\partial_r q`$ | $`\partial_z q`$ | $`\mathrm{rot}\,j`$ | $`f_Q`$ | $`f_W`$ |
|---|---|---|---|---|---|---|---|---|---|
| `-1` | `-1` | `0` | `2.906100001` | `1.704728717` | `0` | `0` | `1.388314737` | `1.5170444e-05` | `9.1022664e-06` |
| `-1` | `-1` | `1` | `2.798780671` | `1.737105205` | `0.2156668027` | `-0.1317757572` | `1.391095834` | `0.97352275` | `0.42951477` |
| `-1` | `1` | `0` | `2.906100001` | `1.704728717` | `0` | `0` | `1.388314737` | `1.5170444e-05` | `9.1022664e-06` |
| `-1` | `1` | `1` | `2.798780671` | `1.737105205` | `0.2156668027` | `-0.1317757572` | `1.391095834` | `0.97352275` | `0.42951477` |
| `1` | `-1` | `0` | `2.906100001` | `1.704728717` | `0` | `0` | `-1.388314737` | `1.5170444e-05` | `9.1022664e-06` |
| `1` | `-1` | `1` | `2.798780671` | `1.737105205` | `-0.2156668027` | `0.1317757572` | `-1.391095834` | `0.97352275` | `0.42951477` |
| `1` | `1` | `0` | `2.906100001` | `1.704728717` | `0` | `0` | `-1.388314737` | `1.5170444e-05` | `9.1022664e-06` |
| `1` | `1` | `1` | `2.798780671` | `1.737105205` | `-0.2156668027` | `0.1317757572` | `-1.391095834` | `0.97352275` | `0.42951477` |

*Table 3. Finite-time axial closure splitting from `packet_314/raw/extra.json` (`32×64` quadrature, $`R = 1`$, $`t_0 = 4`$, $`b = 1/5`$, comparing $`t_{\mathrm{end}}(-) - t_{\mathrm{end}}(+)`$ against the exact asymptotic limit $`7/72 \approx 0.09722222222`$ derived in Theorem 2.2(3)). Across all `12` rows (`16×32` and `32×64`): timescale identity error $`\le 1.555 \times 10^{-15}`$, off-axis and on-axis mixed harmonic identity errors $`\le 6.225 \times 10^{-15}`$ and $`\le 6.558 \times 10^{-15}`$, root residual $`\le 6.176 \times 10^{-10}`$, `16×32`-vs-`32×64` closure-time inter-grid diff $`\le 2.235 \times 10^{-10}`$, and scaled $`O(\log t_c / t_c^2)`$ remainder bounded by $`\le 0.1838`$ across all sample points.*

| $`v`$ | $`t_c`$ | $`t_{\mathrm{end}}(-) - t_c`$ | $`t_{\mathrm{end}}(+) - t_c`$ | $`t_{\mathrm{end}}(-) - t_{\mathrm{end}}(+)`$ | Scaled Rem. |
|---|---|---|---|---|---|
| `1e-06` | `113.4015353` | `1.396768638` | `1.30070331` | `0.09606532836` | `0.15487174` |
| `1e-09` | `1134.015353` | `1.383415451` | `1.286307675` | `0.09710777588` | `0.10372247` |
| `1e-12` | `11340.15353` | `1.382092391` | `1.28488034` | `0.09721205069` | `0.073630171` |

---

<a id="p315"></a>
## 3. Local Work-Stream Centres, Exact Rational Quartic Closure, Split Cells, and First-Order Free Release (Package 315)

### Tier I — Exact Continuum Results

**Theorem 3.1 (Pointwise Work-Slip Balance, Co-Moving Work-Stream Classification, and Degenerate Curvature-Compensation Compatibility):**
*Let $`N`$ be a smooth $`\mathcal{L}_0`$ solution on the equatorial rotor $`N_b = \mathcal{R}_3(a t)e_1`$ ($`0 < a < 1`$, $`s = \sqrt{1 - a^2}`$) with an isolated regular polar ring moving along the axis at speed $`u = \lvert U\rvert \in (0, 1)`$.*

1. *(Pointwise zero-slip criterion.) On any regular polar thread, $`F - w U = s U - \rho(I + G)^{-1} U`$. For $`u > 0`$, vanishing relative work flux $`F - w U = 0`$ on the thread holds if and only if $`U`$ is an eigenvector of $`G = L^{\mathsf{T}} L`$ and the squared slopes $`\ell^2, c^2`$ parallel and transverse to $`U`$ in the normal plane satisfy*

```math
1 + c^2 = s^2\bigl[1 + (1 - u^2)\ell^2\bigr], \qquad 0 < u < 1, \qquad (1 - u^2)\ell^2 > \frac{a^2}{s^2}.
```

   *(Uniformly small gradients at fixed $`a > 0`$ cannot satisfy this balance; the excess charge current still retains the non-zero central drift $`(a/s) U`$.)*
2. *(Co-moving work-stream Jacobian, centre-versus-saddle dichotomy, and Cauchy–Kowalevski realizations.) In boosted cylindrical coordinates $`x = \gamma(z - u t)`$, $`\tau = \gamma(t - u z)`$, $`y = r - R`$ ($`\gamma = (1 - u^2)^{-1/2}`$, $`R > 0`$), consider axisymmetric co-moving rotor profiles $`N = \mathcal{R}_3(\omega\tau)m(x, y)`$ with $`\omega = a\gamma`$ and $`k = \omega u`$. Transforming the laboratory work current $`W^\mu = T^{\mu 0} - a J^\mu - s\delta^\mu_0`$ yields $`W'^i = \gamma u\,\mathcal{F}_i`$ ($`i = x, y`$) where*

```math
\mathcal{F}_i = T'^{ix} + s\delta_{ix} + \omega u\,j'_i, \qquad \partial_x\bigl(r\mathcal{F}_x\bigr) + \partial_y\bigl(r\mathcal{F}_y\bigr) = 0, \qquad (\partial_x H_{\mathcal{F}}, \partial_y H_{\mathcal{F}}) = r(-\mathcal{F}_y, \mathcal{F}_x).
```

   *Aligning the horizontal first jet at the polar zero $`x = y = 0`$ as $`m_x = (p, 0)`$ ($`p = \ell/\gamma > 0`$), $`m_y = (0, c)`$ ($`c \neq 0`$, $`A_0 = 1 + p^2`$, $`B_0 = 1 + c^2 = s^2 A_0`$), the exact Euler–Lagrange equation on the thread enforces $`m_{i,xx}/A_0 + m_{i,yy}/B_0 + m_{i,y}/R = 0`$. Defining*

```math
\lambda = \frac{s^2 p\,m_{1,xx} - c\,m_{2,xy}}{s A_0}, \qquad C = \frac{p\,m_{1,xy} + c\,m_{2,xx}}{A_0}, \qquad d_0 = \frac{c^2}{R}, \qquad l = \omega u p c,
```

   *the exact linearizations and stream-function Hessians at $`(0, 0)`$ are*

```math
D\mathcal{F}(0) = \begin{pmatrix} \lambda & s(C + d_0 + l) \\ (C - l)/s & -\lambda \end{pmatrix}, \qquad \Delta = \det D\mathcal{F}(0) = \left(l + \frac{d_0}{2}\right)^2 - \left(C + \frac{d_0}{2}\right)^2 - \lambda^2,
```

```math
\frac{H''_{j'}(0)}{R} = p c\,\mathrm{diag}\!\left(\frac{1}{s}, s\right), \qquad \frac{H''_{\mathcal{F}}(0)}{R} = \begin{pmatrix} (l - C)/s & \lambda \\ \lambda & s(l + C + d_0) \end{pmatrix}.
```

   *Hence:*
   - *For full charge $`j'`$, level curves around the ring are always nested closed ellipses (for general oblique normal-plane thread velocity $`U`$ with $`v_{\mathrm{rel}} = \lvert U\rvert`$, $`C_* = I - U U^{\mathsf{T}}`$, and $`J = \bigl(\begin{smallmatrix} 0 & -1 \\ 1 & 0 \end{smallmatrix}\bigr)`$, the relative full-charge Jacobian obeys $`d_\perp(j - q U) = -(\det L)\sqrt{D}\,C_*(I + G C_*)^{-1} J`$, which is traceless with determinant $`(\det L)^2(1 - v_{\mathrm{rel}}^2)`$ — elliptic for $`v_{\mathrm{rel}} < 1`$, nilpotent at $`v_{\mathrm{rel}} = 1`$, and hyperbolic for $`v_{\mathrm{rel}} > 1`$ — while the laboratory determinant remains $`(\det L)^2 > 0`$ and pole-reflection invariant).*
   - *For work $`\mathcal{F}`$, whenever $`\Delta > 0`$ the Morse lemma yields nested closed zero-leakage work tori shrinking to the ring (with small-level laboratory streamline period $`2\pi w_0/(\gamma u\sqrt{\Delta})`$, $`w_0 = \rho(0) - s > 0`$, and circulation sense fixed by $`\mathrm{sgn}(l + d_0/2)`$, coinciding in limiting ellipse shape with $`H_{j'}`$ precisely at $`\lambda = 0, C = -d_0/2`$). Whenever $`\Delta < 0`$, $`H_{\mathcal{F}}`$ has a non-degenerate saddle and no closed level curves enclose the ring locally. Both signs of $`\Delta`$ are realized by real-analytic Cauchy–Kowalevski solutions from $`y = 0`$ data $`m_\perp(x, 0) = (p x + \frac{1}{2} D_1 x^2, \frac{1}{2} D_2 x^2)`$, $`\partial_y m_\perp(x, 0) = (c_1 x, c + c_2 x)`$ (since the $`m_{\perp,yy}`$ coefficient is $`B_0^{-1} I_2 \neq 0`$), which glue smoothly onto open $`\mathbb{R}^3`$ (north-hemisphere $`H_{\mathrm{Hopf}} = 0`$, equalizable global budgets $`\Delta\mathbf{Q}, \mathbf{P}, \mathbf{J}, W`$ via distant compensating pairs) and agree identically with the exact co-moving solution on a strictly positive free Cauchy interval prior to exterior causal contact.*
   - *At exact curvature compensation $`l = -d_0/2`$ (possible only for $`c < 0`$, $`R = \lvert c\rvert/(2\omega u p)`$), $`\Delta = -(C + d_0/2)^2 - \lambda^2 \le 0`$ excludes non-degenerate centres for all second derivatives. Moreover, a degenerate centre requires $`\mathcal{F} = O(d^3)`$ (since a non-zero cubic stream term changes sign along opposite rays), which by the radial momentum-balance identity $`r(\partial_x P_{xy} + \partial_y P_{yy}) = d_* - P_{yy}`$ ($`P_{ij} = -T'^{ij}`$, $`d_* = \sqrt{D'}`$) enforces the exact second-jet compatibility constraints*

```math
\frac{a^2}{p}\,m_{1,xx} = 0, \qquad \frac{a^2}{p}\,m_{1,xy} = -3 k p c - 2 R\omega^2 c^2.
```

   *Choosing admissible data with $`D_1 = 1`$, $`c_2 = s^2 p/c`$, and $`C = -d_0/2`$ gives $`D\mathcal{F}(0) = 0`$ yet violates $`(a^2/p) m_{1,xx} = 0`$, proving that vanishing linear work flux does not suffice for nested zero-leakage work tori.*

**Theorem 3.2 (Exact Rational Quartic Work Centre, Perturbative Cell Splitting, and First-Order Free Velocity Release):**
1. *(Exact rational quartic closure.) At the curvature-compensation point $`a = u = 3/5`$, $`s = 4/5`$, $`p = 5/4`$, $`c = -4/5`$, $`R = 32/45`$, $`\omega = 3/4`$ ($`k = 9/20`$, $`l = -d_0/2 = -9/20`$), the polynomial $`y = 0`$ Cauchy data*

```math
m_1(x, 0) = \frac{5}{4}x - \frac{12252155}{1990656}x^3, \qquad m_2(x, 0) = \frac{3449}{1152}x^2 - \frac{144228601}{9437184}x^4,
```

```math
m_{1,y}(x, 0) = \frac{419}{144}x - \frac{1576872869}{44236800}x^3, \qquad m_{2,y}(x, 0) = -\frac{4}{5} + \frac{2284381}{207360}x^2
```

   *generate a unique real-analytic co-moving $`\mathcal{L}_0`$ solution in an open tube around the entire polar ring whose work flux and stream function in adapted coordinates $`P = x^2/s + s y^2 = X^2 + Y^2`$ obey*

```math
\mathcal{F} = \kappa P\bigl(s y, -x/s\bigr) + O(d^4), \qquad \kappa = -\frac{14143}{102400}, \qquad \frac{H_{\mathcal{F}} - H_{\mathcal{F}}(0)}{R} = \frac{\kappa}{4} P^2 + O(d^5).
```

   *Because the radial derivative of the quartic term strictly dominates $`O(d^5)`$ along every ray, all sufficiently small level sets are smooth nested closed zero-leakage work tori enclosing the ring, with local streamline period scaling as $`2\pi w_0/(\gamma u\lvert\kappa\rvert P)[1 + O(\sqrt{P})]`$.*
2. *(Off-thread splitting into two work centres around one polar ring.) Adding $`\varepsilon A_0 x^2/(2 s p)`$ ($`\varepsilon > 0`$) to $`m_1(x, 0)`$ keeps the first jet and the single regular polar ring intact while setting $`\lambda = \varepsilon`$, $`\Delta = -\varepsilon^2 < 0`$. Rescaling $`X = \sqrt{\varepsilon}\,\xi`$, $`Y = \sqrt{\varepsilon}\,\eta`$ with $`H_{\mathcal{F}}(0) = 0`$ yields $`H_{\mathcal{F}}/(R\varepsilon^2) = \xi\eta + (\kappa/4)(\xi^2 + \eta^2)^2 + O(\sqrt{\varepsilon})`$ in $`C^2`$ on compacts, turning the polar thread into a saddle while creating **two non-degenerate off-thread work centres** at $`\xi = \eta = \pm(2\lvert\kappa\rvert)^{-1/2}`$ (distance $`\sqrt{\varepsilon/\lvert\kappa\rvert} + O(\varepsilon)`$ in $`(X, Y)`$, Hessian $`-2 I`$), each surrounded by its own closed zero-leakage work tubes and enclosed jointly inside outer closed work levels.*
3. *(First-order free-time velocity release.) Starting at $`t = 0`$ from a matched thread located at $`z = 0`$ with $`N_z = \ell e_1`$, $`N_r = c e_2`$, $`V = -u\ell e_1`$, keeping the initial field $`N`$ identically unchanged and adding the localized velocity perturbation $`\delta V = \varepsilon z\chi P_N e_1`$ ($`\chi \equiv 1`$ near the ring, $`\lvert\varepsilon\rvert`$ small so $`D > 0`$) preserves the polar ring, its velocity, all first derivatives, all spatial derivatives of $`N`$, and zero initial relative work flux on the ring, yet induces under unmodified free $`\mathcal{L}_0`$ evolution along $`D_t = \partial_t + u\partial_z`$ the exact first-order differences*

```math
\delta N_{tt} = -\frac{2 u\ell^2}{1 + \ell^2}\varepsilon e_1, \qquad \delta\dot{U}_z = -\frac{2 u\varepsilon}{\ell(1 + \ell^2)}, \qquad \delta D_t(F_z - w U_z) = \frac{s u\ell\varepsilon}{A_0}\left(1 + u^2\frac{1 - \ell^2}{1 + \ell^2}\right),
```

   *where the bracket strictly exceeds $`1 - u^2 > 0`$. Thus pointwise work matching is broken immediately at first order in free time with either sign of $`\varepsilon`$ while the regular polar ring persists. Similarly, a constant velocity shift $`\varepsilon\chi P_N e_1`$ at $`t = 0`$ shifts the zero of the relative work flux off the polar ring on the initial slice whenever $`\Delta \neq 0`$.*

### Tier II — Primary-JSON & Exact-Rational Certificates (Package 315)

*Table 4. Co-moving work-stream Jacobian determinant $`\Delta = L_0^2 - C_0^2 - \lambda^2`$ ($`C_0 = C + d_0/2`$, $`L_0 = l + d_0/2`$) versus full-charge Jacobian determinant $`\det D j' = 1`$ from `packet_315/raw/controls.json` (`profile`, step $`h = 5 \times 10^{-5}`$, $`a = u = 3/5`$, $`s = 4/5`$, $`p = 5/4`$). At $`c = -0.8`$ and $`R = 32/45`$, $`L_0 = 0`$ exactly (FP64 residual $`5.551 \times 10^{-17}`$); across all `24` profile rows ($`h \in \{10^{-4}, 5 \times 10^{-5}\}`$): minimum $`D = 4.200399199 \ge 4.200`$, boost error $`\le 1.777 \times 10^{-15}`$, pole/work errors $`\le 2.221 \times 10^{-16}`$, work-matrix FD error $`\le 6.333 \times 10^{-8}`$, charge-matrix FD error $`\le 9.957 \times 10^{-8}`$, $`\Delta`$ FD error $`\le 4.524 \times 10^{-8}`$, and charge-determinant FD error $`\le 1.079 \times 10^{-7}`$.*

| $`c`$ | $`R`$ | $`C_0`$ | $`\lambda`$ | $`L_0`$ | $`\Delta`$ (formula) | $`\Delta`$ (FD) | $`\det D j'`$ (FD) |
|---|---|---|---|---|---|---|---|
| `-0.8` | `0.7111111111` | `0` | `0` | `5.551115123e-17` | `3.081487911e-33` | `1.259891931e-18` | `1.000000004` |
| `-0.8` | `0.7111111111` | `0.07` | `0.1` | `5.551115123e-17` | `-0.0149` | `-0.01489999999` | `1.000000004` |
| `-0.8` | `0.7111111111` | `0.1` | `2` | `5.551115123e-17` | `-4.01` | `-4.009999997` | `1.000000027` |
| `-0.8` | `2` | `0` | `0` | `-0.29` | `0.0841` | `0.08410000035` | `1.000000003` |
| `-0.8` | `2` | `0.07` | `0.1` | `-0.29` | `0.0692` | `0.06920000033` | `1.000000003` |
| `-0.8` | `2` | `0.1` | `2` | `-0.29` | `-3.9259` | `-3.925899997` | `1.000000026` |
| `0.8` | `0.7111111111` | `0` | `0` | `0.9` | `0.81` | `0.8100000011` | `1.000000004` |
| `0.8` | `0.7111111111` | `0.07` | `0.1` | `0.9` | `0.7951` | `0.7951000012` | `1.000000004` |
| `0.8` | `0.7111111111` | `0.1` | `2` | `0.9` | `-3.2` | `-3.199999989` | `1.000000027` |
| `0.8` | `2` | `0` | `0` | `0.61` | `0.3721` | `0.3721000007` | `1.000000003` |
| `0.8` | `2` | `0.07` | `0.1` | `0.61` | `0.3572` | `0.3572000007` | `1.000000003` |
| `0.8` | `2` | `0.1` | `2` | `0.61` | `-3.6379` | `-3.637899996` | `1.000000026` |

*Table 5. General oblique moving-thread relative full-charge Jacobian classification (`packet_315/raw/controls.json` `general`, $`h = 5 \times 10^{-5}`$, both target poles $`s_{\mathrm{pole}} = \pm 1`$, subluminal $`v_{\mathrm{rel}} = 0.7`$, luminal $`1`$, and superluminal $`1.2`$). Across all `12` oblique rows: minimum $`D = 1.03097552 \ge 1.030`$, relative determinant $`0.232^2(1 - v_{\mathrm{rel}}^2)`$ error $`\le 9.733 \times 10^{-12}`$, laboratory determinant $`0.232^2 = 0.053824`$ error $`\le 1.909 \times 10^{-11}`$, trace error $`\le 1.062 \times 10^{-11}`$, Cayley–Hamilton square error $`\le 9.750 \times 10^{-12}`$, and exact pole-reflection invariance (`0`).*

| Branch | $`s_{\mathrm{pole}}`$ | $`v_{\mathrm{rel}}`$ | $`D`$ | $`\det_{\mathrm{rel}}`$ | $`\det_{\mathrm{lab}}`$ | $`\mathrm{tr}_{\mathrm{rel}}`$ |
|---|---|---|---|---|---|---|
| `elliptic` | `-1` | `0.7` | `1.36251792` | `0.02745024` | `0.053824` | `8.53415e-14` |
| `nilpotent` | `-1` | `1` | `1.184532` | `1.734723476e-17` | `0.053824` | `-3.93019e-14` |
| `hyperbolic` | `-1` | `1.2` | `1.03097552` | `-0.02368256` | `0.053824` | `-2.65352e-12` |
| `elliptic` | `1` | `0.7` | `1.36251792` | `0.02745024` | `0.053824` | `8.53415e-14` |
| `nilpotent` | `1` | `1` | `1.184532` | `1.734723476e-17` | `0.053824` | `-3.93019e-14` |
| `hyperbolic` | `1` | `1.2` | `1.03097552` | `-0.02368256` | `0.053824` | `-2.65352e-12` |

*Table 6. First-order free-time velocity-variation release from `packet_315/raw/controls.json` (`time`, $`h = 5 \times 10^{-5}`$, $`c \in \{-0.8, +0.8\}`$, $`\varepsilon \in \{-0.23, +0.23\}`$). Across all `8` release rows: acceleration error $`\le 2.776 \times 10^{-17}`$, axis-velocity rate error $`\le 1.206 \times 10^{-11}`$, work-flux slip error $`\le 1.663 \times 10^{-11}`$, and strict polarity $`\varepsilon\,\delta D_t(F_z - w U_z) > 0`$. Independently, exact rational adjugate-polynomial verification of `packet_315/raw/jet.json` over $`\mathbb{Q}`$ along all five ray slopes $`\beta \in \{-2, -1, 0, 1, 2\}`$ confirms zero residual modulo $`t^3`$ in the Euler–Lagrange equations and exact quartic work flux modulo $`t^4`$ with $`\kappa = -14143/102400`$ (`0` rational error).*

| $`h`$ | $`c`$ | $`\varepsilon`$ | $`\delta N_{tt,1}`$ | $`\delta D_t(F_z - w U_z)`$ | $`\delta\dot{U}_z`$ |
|---|---|---|---|---|---|
| `5e-05` | `-0.8` | `-0.23` | `0.195800227` | `-0.05716678941` | `0.05132785471` |
| `5e-05` | `-0.8` | `0.23` | `-0.195800227` | `0.05716678941` | `-0.05132785471` |
| `5e-05` | `0.8` | `-0.23` | `0.195800227` | `-0.05716678941` | `0.05132785471` |
| `5e-05` | `0.8` | `0.23` | `-0.195800227` | `0.05716678941` | `-0.05132785471` |

---

<a id="p316"></a>
## 4. Nonaxisymmetric Loop Work Return, Mandatory Side Exchange, and Normal Rotation Operator (Package 316)

### Tier I — Exact Continuum Results

**Theorem 4.1 (Cycle Work-Measure Return Area Law, Invariant-Cone Obstruction, and Full-Cycle Free Cauchy Realization):**
*Let $`X(t, \theta)`$ be a smooth closed regular polar loop ($`N = \pm e_3`$, $`g = \lvert X_\theta\rvert > 0`$, $`e = X_\theta/g`$, $`\kappa = \partial_\theta e/g`$, $`U = X_t - e(e \cdot X_t)`$) satisfying exact zero pointwise work slip $`v = F/w = U`$ along the loop throughout a cycle $`t \in [0, T]`$ whose final loop matches the initial loop up to a rigid motion $`G_T x = C_T + O_T x`$ ($`O_T \in SO(3)`$). Let $`\Phi_{0,t}`$ be the flow of $`v = F/w`$ (preserving the positive measure $`w\,d^3x`$ on a neighbourhood of the loop where $`w > 0`$) and set $`\mathcal{P} = G_T^{-1} \circ \Phi_{0,T}`$.*

1. *(Exact longitudinal stretch and normal-plane return Jacobian.) Along the invariant loop, trajectories of $`v`$ obey $`\dot{\theta} = b(t, \theta) = -(X_t \cdot X_\theta)/g^2`$ with longitudinal stretch $`J_\parallel = [g(t, \sigma_t)\partial_{\theta_0}\sigma_t]/g(0, \theta_0) = \exp[-\int_0^t \kappa \cdot U\,dt']`$. Because the loop is invariant under $`\mathcal{P}`$, the derivative $`D\mathcal{P}`$ is block-triangular, and volume preservation of $`w\,d^3x`$ yields the exact normal-plane Jacobian determinant*

```math
\lvert\det B_\perp\rvert = \frac{w(0, X_0)}{w(T, X_T)}\,\exp\!\left[\int_0^T \kappa \cdot U\,dt\right].
```

   *In particular, if $`D_* = \lvert\det B_\perp\rvert > 1`$ on an open arc of the loop, then as $`d \to 0`$ the fraction of a circular normal disc of radius $`d`$ that exits the returning tube $`B_0`$ in a single cycle is at least $`1 - 1/D_*`$ (bounding the returned-work fraction $`\mu(B_0 \cap \mathcal{P}^{-1} B_0)/\mu(B_0)`$ strictly below `1`). Moreover, if the longitudinal return map $`f`$ has a fixed point with $`0 < J_\parallel < 1`$ and returning density $`w`$, then $`B_\perp`$ has an eigenvalue of modulus strictly greater than `1`; decomposing into generalized eigenspaces with moduli $`> 1`$ versus $`\le 1`$ yields an expanding forward-invariant cone disjoint from the loop tangent, proving that **no shrinking sequence of $`\mathcal{P}`$-invariant open neighbourhoods of the loop exists** (even for arbitrary non-circular cross-sections, and without requiring a second identical external cycle).*
2. *(Explicit nonplanar elliptical cycle realized in free open-space Cauchy evolution.) Fix $`A > B > 0`$, $`\Omega > 0`$, $`T = 2\pi/\Omega`$, $`0 < \eta < 5/12`$, $`c \neq 0`$, and orientation $`\epsilon = \pm 1`$, and define the real-analytic loop deformation*

```math
X(t, \theta) = (A\cos\theta, B\sin\theta, Z), \qquad Z = \delta\bigl[f(\theta)(\cos\phi - 1) + \epsilon h(\theta)\sin\phi\bigr], \qquad \phi = \Omega t - \sin(\Omega t),
```

   *with $`f = \cos 2\theta`$, $`h = \sin 3\theta + \eta\cos 4\theta`$. Along the analytic tube frame $`n_1 = (E_z - e(e \cdot E_z))/\sqrt{1 - (e \cdot E_z)^2}`$, $`n_2 = e \times n_1`$, $`X_{\mathrm{tube}} = X + x n_1 + y n_2`$, prescribe on $`y = 0`$ the $`T`$-periodic rotor-frame Cauchy data $`N = \mathcal{R}_3(a t)m`$ with*

```math
m_\perp(t, \theta, x, 0) = \bigl(\ell(t, \theta) x, 0\bigr), \qquad \partial_y m_\perp(t, \theta, x, 0) = (0, c), \qquad \ell = \sqrt{\frac{a^2 + c^2}{s^2(1 - U_1^2)}},
```

   *where $`U_1 = Z_t(n_1 \cdot E_z)`$ ($`\sup\lvert U_1\rvert < 1`$). Because the co-vector $`dy`$ is purely spatial along $`n_2`$ with inverse metric square $`(1 + c^2)^{-1} > 0`$, Cauchy–Kowalevski yields a unique $`T`$-periodic real-analytic $`\mathcal{L}_0`$ solution on an open tube satisfying $`F - w U \equiv 0`$ and $`w = s\ell^2`$ identically throughout $`[0, T]`$. Setting $`\delta = \exp[-\exp(\Omega^2)]`$ makes the complex-strip analytic norms converge uniformly to the $`\delta = 0`$ static ellipse as $`\Omega \to \infty`$, yielding an $`\Omega`$-independent tube radius and uniform smooth-gluing local Cauchy lifespan on open $`\mathbb{R}^3`$; taking $`T = 2\pi/\Omega`$ below the causal contact horizon realizes the entire cycle (with exact local return of $`(N, \Pi)`$ up to $`\mathcal{R}_3(a T)`$) inside unmodified free open-space evolution.*
3. *(Exact fixed-point area exchange and ellipse-symmetry robustness.) For $`f = \cos 2\theta`$, $`h = \sin 3\theta + \eta\cos 4\theta`$, the minor-axis endpoints $`\theta_+ = \pi/2`$ and $`\theta_- = 3\pi/2`$ are fixed points of $`\dot{\theta} = -Z_t Z_\theta/(A^2\sin^2\theta + B^2\cos^2\theta + Z_\theta^2)`$ with exact cycle return exponents*

```math
\log J_{\parallel,\pm} = \frac{\epsilon\pi\delta^2}{A^2}(\mp 5 + 12\eta), \qquad \log\lvert\det B_{\perp,\pm}\rvert = -\log J_{\parallel,\pm} = \frac{\epsilon\pi\delta^2}{A^2}(\pm 5 - 12\eta).
```

   *Thus for either order $`\epsilon = \pm 1`$, one endpoint expands transverse work area ($`\lvert\det B_\perp\rvert > 1`$) while the other contracts it, forcing genuine one-cycle work exchange despite exact local return of $`(N, \Pi)`$, identical total tube work, and zero pointwise slip on the thread. Moreover, because $`0 < \eta < 5/12`$, composing with the ellipse-swapping spatial isometry yields two-step longitudinal stretch product $`\exp(24\epsilon\pi\eta\delta^2/A^2) \neq 1`$, so even permitting discrete ellipse symmetries cannot restore shrinking invariant smooth tubes.*

**Theorem 4.2 (Unidirectional Normal-Cap Passage, Mandatory Side Exchange, and Normal-Plane Rotation Operator):**
1. *(Normal-cap work flux and mandatory quarter-loop side exchange.) Across the flat normal cap $`D_d(t, \theta)`$ of radius $`d \to 0`$ attached to a fixed elliptical parameter $`\theta`$ on the cycle of Theorem 4.1(2), the signed work crossing per unit disc area over $`[0, T]`$ is*

```math
p(\theta) = \lim_{d \to 0}\frac{1}{\pi d^2}\int_0^T\!\!\int_{D_d(t, \theta)}(F - w v_D)\cdot e\,dA\,dt = -\int_0^T w(t, X)\,\frac{Z_t Z_\theta}{g}\,dt = \epsilon\pi\delta^2\frac{w_0}{g_0}(f h' - h f') + O\bigl(\delta^4(1 + \Omega^2)\bigr),
```

   *where $`w_0 = (a^2 + c^2)/s`$ and $`g_0 = \sqrt{A^2\sin^2\theta + B^2\cos^2\theta}`$. Replacing $`h`$ by $`\sin 2\theta`$ gives $`f h' - h f' \equiv 2`$, producing unidirectional single-sign passage across **every** normal cap; nevertheless, because initial and final arc work match identically, the quarter-loop $`[0, \pi/2]`$ must undergo a mandatory leading-order lateral side exchange*

```math
p(0) - p(\pi/2) = 2\epsilon\pi\delta^2 w_0\left(\frac{1}{B} - \frac{1}{A}\right) + O\bigl(\delta^4(1 + \Omega^2)\bigr) \neq 0,
```

   *compensated on the adjacent quarter. Allowing an analytic $`\theta`$-dependent slope $`c(\theta)`$ removes this leading $`O(\delta^2 d^2)`$ signed side flux if and only if $`(w_0/g_0)(f h' - h f') = \mathrm{const}`$ (achievable for $`h = \sin 2\theta`$ via $`c^2 = s C g_0 - a^2`$ with $`C > a^2/(s B)`$, impossible for $`h = \sin 3\theta + \eta\cos 4\theta`$ where $`f h' - h f'`$ changes sign).*
2. *(Exact linearized normal-plane return operator and independent control of area vs. rotation signs.) At the two fixed endpoints $`\theta_\pm`$ (where $`n_1 = E_z`$ and $`n_2 = e \times E_z`$ are constant in laboratory space), set $`u = Z_t`$, $`\kappa_1 = Z_{\theta\theta}/A^2`$, $`\kappa_2 = -B/A^2`$, $`C = 1 + c^2`$, $`H = C/s^2`$, $`p = \sqrt{H - 1}`$, $`\ell = p/\sqrt{1 - u^2}`$. Differentiating $`F/w - u n_1`$ along the exact Euler–Lagrange jet $`m_{\perp,yy} = C[(\kappa_1\ell, \kappa_2 c) - H^{-1}((1 + \ell^2)(\dot{u}\ell, 0) + 2 u(\dot{\ell}, a\ell))]`$ yields the exact linear evolution $`\dot{b} = D_\perp b`$ for normal work deviations:*

```math
D_{11} = -\frac{(1 - u^2)(1 + \ell^2)}{H}\frac{\dot{\ell}}{\ell}, \qquad D_{12} = -\frac{u c^2 \kappa_2}{\ell^2} + \frac{a c u^2}{\ell}\left(1 + \frac{1}{H}\right),
```

```math
D_{21} = -\frac{a c u^2 \ell}{C}, \qquad D_{22} = u\kappa_1 - \frac{2\dot{\ell}}{\ell} - D_{11}.
```

   *Its cycle fundamental matrix $`\mathcal{B}(\epsilon, c)`$ satisfies the exact reversal identity $`\mathcal{B}(-\epsilon, -c) = \mathcal{B}(\epsilon, c)^{-1}`$ (not valid under reversing $`\epsilon`$ alone at fixed $`c`$, and invariant under pole reflection $`N_3 \mapsto -N_3`$). With $`I = \int_0^T u^2\,dt = \delta^2\Omega I_0 > 0`$ and $`K_* = \int_0^T u\kappa_1\,dt = -\log J_\parallel`$, the small-amplitude expansion*

```math
\mathcal{B}(\epsilon, c) = \mathbf{1} + \begin{pmatrix} 0 & a c(1 + 1/H) I / p \\ -a c p I / C & K_* \end{pmatrix} + O_\Omega(\delta^3)
```

   *yields for large $`\Omega`$ under $`\delta = \exp[-\exp(\Omega^2)]`$ the strictly negative discriminant*

```math
(\mathrm{tr}\,\mathcal{B})^2 - 4\det\mathcal{B} = K_*^2 - \frac{4 a^2 c^2(1 + 1/H)}{C} I^2 + o(I^2) < 0.
```

   *Consequently, both fixed endpoints carry complex-conjugate normal multipliers of exact modulus $`\exp(K_*/2)`$ (strictly exceeding `1` at one endpoint and below `1` at the other, controlled by deformation order $`\epsilon`$) together with a strict non-zero normal-plane rotation sign $`\mathrm{sgn}\det[b, \mathcal{B} b] = -\mathrm{sgn}\,c`$ controlled independently by the horizontal-map orientation $`c`$ at fixed $`a > 0`$.*

*Remark (Kinematic-screw label advance vs. laboratory azimuthal drift).* To separate parameter-label advance from laboratory azimuthal drift along a rigidly rotating and translating loop $`X(\theta, t) = (r(\theta)\cos(\theta + \omega t), r(\theta)\sin(\theta + \omega t), z(\theta) + V t)`$ with tilt profile $`r(\theta) = 2 + \lvert b_{\mathrm{tilt}}\rvert\cos\theta`$, $`z(\theta) = b_{\mathrm{tilt}}\sin\theta`$ ($`r'^2 + z'^2 = b_{\mathrm{tilt}}^2`$, $`\omega = 0.2`$, $`V = 0.4`$), the longitudinal return ODE $`\dot{\theta} = -(X_t \cdot X_\theta)/g^2 = -(\omega r^2 + V z')/(r^2 + r'^2 + z'^2)`$ advances the loop parameter by $`\Delta\theta = -2\pi`$ in passage time

```math
T_{\mathrm{pass}} = \int_0^{2\pi}\frac{r^2 + r'^2 + z'^2}{\omega r^2 + V z'}\,d\theta, \qquad \Delta\phi_{\mathrm{lab}} = \omega T_{\mathrm{pass}} - 2\pi,
```

yielding non-zero laboratory azimuthal drift whenever $`b_{\mathrm{tilt}} \neq 0`$ while vanishing identically on the flat circle $`b_{\mathrm{tilt}} = 0`$ ($`T_{\mathrm{pass}} = 2\pi/\omega = 10\pi`$, $`\Delta\phi_{\mathrm{lab}} = 0`$).

### Tier II — Primary-JSON Verified Numerical Certificates (Package 316)

*Table 7. Exact linearized normal-plane work-return matrix $`\mathcal{B}(\epsilon, c)`$ at the minor-axis fixed points $`\theta_\pm`$ ($`b = \pm 1`$) from `packet_316/raw/normal.json` (`flow`, $`\delta = 0.05`$, `512` steps, $`A = 2`$, $`B = 1`$, $`\eta = 1/8`$, $`\Omega = 1`$, $`a = 3/5`$, $`c = \pm 0.8`$). Across all `48` flow rows (`256`/`512` steps, $`\delta \in \{0.1, 0.05, 0.025\}`$) and `48` independent finite-difference normal-operator rows ($`h \in \{10^{-4}, 5 \times 10^{-5}\}`$): minimum $`D = 4.202245536 \ge 4.202`$, normal-operator FD error $`\le 2.543 \times 10^{-10}`$, flow inter-grid diff $`\le 3.922 \times 10^{-11}`$, area identity $`\log\det\mathcal{B} = K_*`$ error $`\le 2.470 \times 10^{-11}`$, and exact reversal $`\mathcal{B}(-\epsilon, -c) = \mathcal{B}(\epsilon, c)^{-1}`$ error $`\le 3.353 \times 10^{-11}`$. Every row exhibits strictly negative discriminant and strict rotation sign $`\mathcal{B}_{21} c < 0`$; the additional monotonicity heuristic on the normalized $`O(\delta^2)`$ remainder fails at $`(b = -1, \epsilon = +1, c = 0.8, \delta = 0.025)`$ on both `256` and `512` steps (`0.01726523864` at $`2\delta`$ vs. `0.01832587532` at $`\delta`$) and is retained transparently in Section 6.*

| $`b`$ | $`\epsilon`$ | $`c`$ | $`\det\mathcal{B}`$ | Discriminant | $`\mathcal{B}_{21}`$ | Lower Exit Frac. |
|---|---|---|---|---|---|---|
| `-1` | `-1` | `-0.8` | `1.012844511` | `-0.0003938437048` | `0.009827174459` | `0.01268162202` |
| `-1` | `-1` | `0.8` | `1.012844511` | `-0.0003840133997` | `-0.00982695281` | `0.01268162202` |
| `-1` | `1` | `-0.8` | `0.987318378` | `-0.0003743353325` | `0.009702331109` | `0` |
| `-1` | `1` | `0.8` | `0.987318378` | `-0.0003839178902` | `-0.009702549947` | `0` |
| `1` | `-1` | `-0.8` | `0.9931513259` | `-0.0002931762126` | `0.007712518316` | `0` |
| `1` | `-1` | `0.8` | `0.9931513259` | `-0.0002978003151` | `-0.007712617548` | `0` |
| `1` | `1` | `-0.8` | `1.006895902` | `-0.00030192168` | `0.007765803002` | `0.00684867413` |
| `1` | `1` | `0.8` | `1.006895902` | `-0.0002972335829` | `-0.007765703086` | `0.00684867413` |

*Table 8. Unidirectional normal-cap work passage and mandatory quarter-loop side exchange (`packet_316/raw/controls.json` `cycle`, mode `2` with $`h = \sin 2\theta`$, $`\epsilon = +1`$, `512` steps). Across all `120` cycle rows and `72` local-jet rows: cycle inter-grid diff $`\le 1.986 \times 10^{-10}`$, curvature-area identity error $`\le 1.119 \times 10^{-10}`$, backward-integration error $`\le 1.419 \times 10^{-12}`$, cut-weight identity $`\le 2.776 \times 10^{-17}`$, fixed-point and reverse-cut identities $`\le 4.164 \times 10^{-17}`$, one-shape zero-drift control $`\le 2.098 \times 10^{-12}`$, local jet identity error $`\le 2.665 \times 10^{-15}`$, and $`O(\delta^4)`$ halving ratios `16.48` (mode `0`) and `15.14` (mode `2`). Matching the weight $`w_0/g_0`$ reduces the quarter-loop side gap by $`> 16\times`$ upon halving $`\delta`$ (whereas the unweighted gap scales only as $`4\times`$, confirming the mandatory $`O(\delta^2 d^2)`$ exchange).*

| $`\delta`$ | $`p(0)`$ | $`p(\pi/2)`$ | Unweighted Gap | Weight-Matched Gap |
|---|---|---|---|---|
| `0.1` | `0.07895339643` | `0.03993502269` | `0.03901837374` | `-0.001466638312` |
| `0.05` | `0.01966139004` | `0.009858564742` | `0.0098028253` | `-8.918310737e-05` |

*Table 9. Kinematic-screw separation between azimuthal label advance $`\Delta\theta = -2\pi`$ and laboratory azimuthal drift $`\Delta\phi_{\mathrm{lab}}`$ (`packet_316/raw/controls.json` `screw`, `512` steps, tilt amplitude $`b_{\mathrm{tilt}} \in \{-0.3, 0, +0.3\}`$, $`\omega = 0.2`$, $`V = 0.4`$). Across all `6` screw rows (`256`/`512` steps): screw inter-grid diff $`\le 1.029 \times 10^{-10}`$, screw identity $`\Delta\phi_{\mathrm{lab}} = 0.2 T_{\mathrm{pass}} - 2\pi`$ error $`\le 1.098 \times 10^{-10}`$, and exact zero flat-circle azimuthal drift at $`b_{\mathrm{tilt}} = 0`$ (`0`).*

| Steps | $`b_{\mathrm{tilt}}`$ | $`T_{\mathrm{pass}}`$ | $`\Delta\theta`$ | $`\Delta\phi_{\mathrm{lab}}`$ |
|---|---|---|---|---|
| `512` | `-0.3` | `31.77518599` | `-6.283185307` | `0.07185189126` |
| `512` | `0` | `31.41592654` | `-6.283185307` | `0` |
| `512` | `0.3` | `33.39904145` | `-6.283185307` | `0.3966229838` |

---

<a id="p317"></a>
## 5. Intrinsic Running-Pattern Charge, Window-Shape Dependence, Absolute-Summation Obstruction, and Stress-Trace Sign Dichotomy (Package 317)

### Tier I — Exact Continuum Results

**Theorem 5.1 (Intrinsic Line-Integrated Profile Charge, Star-Shaped Window Dependence, and Momentum-Induced Absolute-Summation Equivalence):**
*Let $`N(t, x) = \mathcal{R}_3(a t)m(t, y)`$ ($`y = x - v t`$, $`m(t + T, y) = m(t, y)`$) be a smooth subsonic relative cycle ($`\lvert v\rvert < s = \sqrt{1 - a^2}`$, $`0 < a < 1`$, including rigid translation $`m = m(y)`$) of the unmodified $`\mathcal{L}_0`$ equation on $`\mathbb{R}^3`$ (arbitrary interior topology and polar zeros permitted) with $`D > 0`$, approaching the equatorial background uniformly with its first derivatives as $`r = \lvert y\rvert \to \infty`$, and having finite period-bounded work $`W = \int \bar{w}\,d^3y < \infty`$. Outside a sufficiently large ball write $`m = (\sqrt{1 - z^2}\cos\psi, \sqrt{1 - z^2}\sin\psi, z)`$, choosing the exterior phase branch with $`\psi(t, y) \to 0`$ as $`r = \lvert y\rvert \to \infty`$, and extend $`\psi`$ to any smooth $`T`$-periodic function $`f`$ inside.*

1. *(Global elliptic phase regularity and intrinsic $`L^1`$ profile budgets.) With $`D_t = \partial_t\rvert_y - v \cdot \nabla_y`$ and $`X^2 = \lvert D_t\psi\rvert^2 + \lvert\nabla\psi\rvert^2 + \lvert D_t z\rvert^2 + \lvert\nabla z\rvert^2 + z^2`$, finite quadratic work $`2 w_2 = s^{-3}(D_t f)^2 + s^{-1}\lvert\nabla f\rvert^2 + s^{-1}(D_t z)^2 + s\lvert\nabla z\rvert^2 + (a^2/s)z^2`$ places $`X^2 \in L^1`$, so the four renormalized profile densities*

```math
q_c = \overline{\delta q} + s^{-3} v \cdot \nabla\bar{f}, \qquad j_c = \bar{j} + s^{-1}\nabla\bar{f}, \qquad S_c = \bar{S} + q_b\nabla\bar{f}, \qquad T_c = \bar{T} + s I + q_b(v \cdot \nabla\bar{f})I
```

   *all lie in $`L^1(\mathbb{R}^3)`$ with integrals $`(Q_c, J_c, P_c, \mathcal{T}_c)`$ independent of the interior extension $`f`$. Setting $`B = I - v v^{\mathsf{T}}/s^2 > 0`$ and $`H = j_c - v q_c \in L^1 \cap L^2`$ ($`D_c = \int H`$), period-averaged charge conservation yields the global anisotropic elliptic equation*

```math
\mathrm{div}(B\nabla\bar{f}) = s\,\mathrm{div}\,H \qquad \Longrightarrow \qquad \hat{\bar{f}}(k) = -\frac{i s\,k \cdot \hat{H}(k)}{k^{\mathsf{T}} B k} \in L^2(\mathbb{R}^3),
```

   *forcing $`f \in L^2([0, T] \times \mathbb{R}^3)`$ and hence invariance of $`(Q_c, J_c, P_c, \mathcal{T}_c)`$ under replacing $`f`$ by any smooth colour coordinate sharing the same value and first differential at the background (such as $`m_2`$ or $`m_1 m_2`$). For $`v \neq 0`$, $`e = v/\lvert v\rvert`$, $`Q_c`$ admits the operational line-integral readout*

```math
Q_c = \int_{e^\perp} d^2 b\,\left[\lim_{L_\pm \to \infty}\int_{-L_-}^{L_+} \overline{\delta q}(b + \ell e)\,d\ell\right].
```

   *Applying the vanishing-integral theorem for divergence-free $`L^1`$ vectors to $`\bar{F} - v\bar{w}`$ and $`T_c - v \otimes S_c`$ yields the exact global profile identities ($`E_c = W + a Q_c`$):*

```math
P_c - a J_c = v W, \qquad \mathcal{T}_c = v \otimes P_c, \qquad a D_c = P_c - v E_c
```

   *(and for any non-constant rigid translation, $`W - v \cdot P_c = \int (L n)^{\mathsf{T}}\Lambda(L n) > 0`$ for any unit $`n \perp v`$). Along any smooth branch of rigid translations with $`\psi = O(r^{-2})`$ and $`(\nabla\psi, z, \nabla z, \Pi - q_b K) = O(r^{-3})`$ (together with parameter derivatives), the canonical functional $`\mathcal{A} = W - v \cdot P_c`$ obeys $`\partial_a\mathcal{A} = -Q_c`$ and $`\nabla_v\mathcal{A} = -P_c`$.*
2. *(Exact star-shaped window dependence and momentum criterion.) In Fourier space ($`k \neq 0`$), $`\widehat{\overline{\delta q}}(k) = \hat{q}_c(k) - (v \cdot k)(k \cdot \hat{H}(k))/(s^2 k^{\mathsf{T}} B k)`$, whose directional limits along $`k \perp v`$ and $`k \parallel v`$ differ by $`C = v \cdot D_c/(s^2 - \lvert v\rvert^2)`$. Writing $`\xi = B^{-1/2} y`$, $`r = \lvert\xi\rvert`$, $`n = \xi/r`$, $`\mu = n \cdot v/\lvert v\rvert`$, and taking any smooth non-increasing cutoff $`\chi_0(r e^{-h(n)})`$ ($`1`$ near $`0`$, compactly supported),*

```math
Q[h] = \lim_{R \to \infty}\int \chi_0\!\left(\frac{r}{R} e^{-h(n)}\right)\overline{\delta q}(y)\,dy = Q_c + C\left[-\frac{1}{3} + \frac{1}{4\pi}\int_{S^2}(3\mu^2 - 1)h(n)\,dn\right].
```

   *Choosing $`h(n) = \tau(3\mu^2 - 1)`$ yields $`Q[h] = Q_c + C(\frac{4}{5}\tau - \frac{1}{3})`$, attaining **every real number** whenever $`C \neq 0`$. Thus for $`v \neq 0`$, all smooth star-shaped windows agree on $`Q_c`$ if and only if $`P_c = v E_c`$ (at $`v = 0`$, $`C = 0`$ identically and every window gives $`Q_c`$). Conversely, on an open non-periodic time slice, the instantaneous time-derivative subtraction $`Q_t[f] = \int\chi(\delta q - s^{-3} D_t f)`$ and boundary subtraction $`Q_b[f] = \int\chi(\delta q + s^{-3} v \cdot \nabla f)`$ differ by $`Q_b[f] - Q_t[f] = s^{-3}\partial_t\rvert_y \int\chi f`$, which can remain non-zero even on infinite windows for distinct extensions $`f = m_2`$ vs. $`g = m_1 m_2`$, while far-field equatorial packets $`\Pi = (q_b + \lambda L^{-3} g(y/L))e_2`$ shift global $`\Delta Q = \lambda`$ at vanishing work cost $`\Delta W = (s^3\lambda^2/(2 L^3))\int g^2 + O(L^{-6})`$.*
3. *(Exact far-field dipole tail and absolute-summation equivalence for rigid translations.) If $`N`$ is a smooth subsonic rigid translation ($`m = m(y)`$, $`0 < \lvert v\rvert < s`$) with uniformly bounded far-field second derivatives, then exterior Caccioppoli energy decay ($`\int_{\lvert y\rvert > R} \lvert Y\rvert^2 = O(R^{-2}) \to O(R^{-3})`$), uniform Lipschitz interpolation ($`\sup_{\lvert y\rvert > R}\lvert Y\rvert = O(R^{-3/5})`$), and Calderon–Zygmund convolution on dyadic shells yield*

```math
\delta q(y) = s^{-2} v^{\mathsf{T}}\nabla^2 G_B(y)\,D_c + g(y), \qquad g \in L^1(\mathbb{R}^3), \qquad \int_{1 < \lvert y\rvert < R}\lvert\delta q\rvert\,dy = \frac{4\lvert C\rvert}{3\sqrt{3}}\log R + O(1),
```

   *establishing the sharp equivalence (extending the star-window formula also to sharp star-shaped boundaries $`r < R e^{h(n)}`$ with bounded $`h`$):*

```math
\delta q \in L^1(\mathbb{R}^3) \quad \Longleftrightarrow \quad P_c = v E_c.
```

**Theorem 5.2 (Pointwise Non-Negative Trace-Gap Identity and Exact Subsonic Sign Dichotomy):**
*At every point of any smooth $`\mathcal{L}_0`$ field on the live equatorial rotor $`0 < a < 1`$, $`s = \sqrt{1 - a^2}`$, let $`d = \sqrt{D}`$, $`p = \lvert\Pi\rvert`$, and $`\ell = \lambda_{\max}(\Lambda) \ge 1`$ (since $`\det\Lambda = 1`$). By the rank-one inverse identity $`\rho\Lambda = \mathrm{adj}\,A + \Pi\Pi^{\mathsf{T}}`$ on the two-dimensional tangent plane $`T_N S^2`$, one has $`\ell \ge (1 + p^2)/\rho`$ and $`p \ge q`$, giving the exact pointwise non-negative sum-of-squares decomposition:*

```math
g = \mathrm{tr}\,\Lambda - \left(s + \frac{1}{s}\right) - a^3\delta q + a^2 w = \frac{(1 - s\ell)^2}{\ell} + a^2\left(\ell - \frac{1 + p^2}{\rho}\right) + \frac{a^2}{\rho}\Bigl[(p - a\rho)^2 + (1 - s\rho)^2\Bigr] + 2 a^3(p - q) \ge 0,
```

*with equality $`g = 0`$ if and only if $`\rho = 1/s`$, $`p = q = a/s`$, $`L = 0`$, and $`N`$ lies on the exact equatorial rotor. Consequently, for any non-trivial smooth subsonic relative cycle of Theorem 5.1, $`G = \int \bar{g}\,d^3y > 0`$ is finite; defining the rotor-frame canonical momentum $`\Pi_{\mathrm{rot}} = \mathcal{R}_3(-a t)\Pi`$ and combining the exact local algebraic identities $`\mathrm{tr}\,T = \rho - 2 d - \mathrm{tr}\,\Lambda`$ and $`w = d - s + v \cdot S + \Pi_{\mathrm{rot}} \cdot \partial_t\rvert_y m`$ with $`\mathrm{tr}\,\mathcal{T}_c = v \cdot P_c`$ and $`a D_c = P_c - v E_c`$ yields*

```math
a s^2 Q_c = s^2 W - v \cdot P_c - 2 I + G, \qquad a(s^2 + \lvert v\rvert^2)Q_c = (s^2 - \lvert v\rvert^2)(W - a C) + G - 2 I,
```

*where $`I = \int\overline{\Pi_{\mathrm{rot}} \cdot \partial_t\rvert_y m - q_b\partial_t\rvert_y f}\,d^3y`$ ($`C = 0`$ at $`v = 0`$). This enforces a strict sign dichotomy:*
1. *(Rigid subsonic translations, $`I = 0`$.) If raw smooth windows are consistent ($`C = 0`$, i.e. $`P_c = v E_c`$), then the intrinsic profile charge is **strictly positive** with the quantitative lower bound*

```math
Q_c > \frac{s^2 - \lvert v\rvert^2}{a(s^2 + \lvert v\rvert^2)} W > 0.
```

   *Conversely, any non-positive intrinsic charge $`Q_c \le 0`$ forces a quantitatively large infrared window mismatch*

```math
C \ge \frac{W}{a} + \frac{G}{a(s^2 - \lvert v\rvert^2)} > \frac{W}{a},
```

   *and (under the far-field smoothness hypothesis of Theorem 5.1(3)) an absolute-sum logarithmic divergence coefficient strictly exceeding $`4 W/(3\sqrt{3} a)`$.*
2. *(Pulsating relative cycles, $`I \neq 0`$.) Window-independent raw charge ($`C = 0`$) with $`Q_c \le 0`$ requires strictly positive internal cycle work $`2 I \ge (s^2 - \lvert v\rvert^2) W + G`$. (On any finite window $`\chi`$, the right-hand side of the first global trace identity $`a s^2 Q_c = s^2 W - v \cdot P_c - 2 I + G`$ additionally loses the boundary stress-moment term $`\int y_j\partial_i\chi[(T_c)_{ij} - v_i(S_c)_j]`$, and open non-periodic evolutions carry further moment-derivative and endpoint terms, so finite-window residuals cannot be equated directly to $`I`$ or charge loss.)*

*Proof outline.* Expanding the right-hand side of $`g`$ gives $`\ell + 1/\ell + a^2\rho - 2 a^3 q - 2 s(1 + a^2) = \mathrm{tr}\,\Lambda - (s + 1/s) - a^3(q - a/s) + a^2(\rho - a q - s)`$, since $`s + 1/s + a^2 s - a^4/s = 2 s(1 + a^2)`$. Eliminating $`d`$ between $`\mathrm{tr}\,T = \rho - 2 d - \mathrm{tr}\,\Lambda`$ and $`w = d - s + v \cdot S + \Pi_{\mathrm{rot}} \cdot \partial_t\rvert_y m`$ gives $`\mathrm{tr}\,T + 2 w + \mathrm{tr}\,\Lambda - (\rho - 2 s) = 2 v \cdot S + 2\Pi_{\mathrm{rot}} \cdot \partial_t\rvert_y m`$. Re-expressing $`\mathrm{tr}\,\Lambda`$ via $`g`$, subtracting the background constants together with the matching $`L^1`$ phase-gradient counterterms (which combine to $`3 q_b v \cdot \nabla\bar{f}`$, exactly matching $`\mathrm{tr}\,T_c`$), integrating over $`\mathbb{R}^3`$, and substituting $`\mathrm{tr}\,\mathcal{T}_c = v \cdot P_c`$ gives $`a s^2 Q_c = s^2 W - v \cdot P_c - 2 I + G`$. Substituting $`v \cdot P_c = \lvert v\rvert^2(W + a Q_c) + a(s^2 - \lvert v\rvert^2) C`$ from $`a D_c = P_c - v E_c`$ yields the boxed identity immediately. $`\square`$

### Tier II — Primary-Archive & Independent Pure-Stdlib Verified Certificates (Package 317)

*Table 10. Star-shaped deformed window limit $`Q[h] = Q_c + C(\frac{4}{5}\tau - \frac{1}{3})`$ at $`R = 1000`$ ($`Q_c = 1`$, $`C \in \{3, -3, 0\}`$, $`\tau \in \{-1, 0, +1\}`$), comparing verbatim `32`-node and `64`-node quadratures from `packet_317/TABLES.md` against independent pure-stdlib `96`-node Gauss–Legendre integration of the exact boundary-derivative representation and the exact $`R \to \infty`$ limit. Across all `54` star-window configurations ($`R \in \{10, 100, 1000\}`$, $`n \in \{32, 64\}`$): `32`-node and `64`-node quadrature errors $`\le 9.165 \times 10^{-14}`$ and $`\le 8.549 \times 10^{-15}`$, $`R = 1000`$ asymptotic error $`\le 4.257 \times 10^{-5}`$, and piecewise `96`-node Gauss–Legendre verification of the logarithmic absolute-sum constant $`\int_0^1 \lvert 3\mu^2 - 1\rvert\,d\mu = 4/(3\sqrt{3})`$ exact to $`\le 4.441 \times 10^{-16}`$.*

| $`C`$ | $`\tau`$ | $`Q_{32}`$ (archive) | $`Q_{64}`$ (archive) | $`Q_{96}`$ (ref.) | Exact Limit | $`Q_{64} - \mathrm{Lim}`$ |
|---|---|---|---|---|---|---|
| `3` | `-1` | `-2.39997275` | `-2.39997275` | `-2.39997275` | `-2.4` | `2.7249675e-05` |
| `3` | `0` | `7.918665723e-14` | `-1.45716772e-16` | `4.215378047e-16` | `0` | `-1.4571677e-16` |
| `3` | `1` | `2.399992468` | `2.399992468` | `2.399992468` | `2.4` | `-7.5319702e-06` |
| `-3` | `-1` | `4.399957432` | `4.399957432` | `4.399957432` | `4.4` | `-4.256781e-05` |
| `-3` | `0` | `1.999997` | `1.999997` | `1.999997` | `2` | `-2.9999963e-06` |
| `-3` | `1` | `-0.4000004838` | `-0.4000004838` | `-0.4000004838` | `-0.4` | `-4.838061e-07` |
| `0` | `-1` | `0.9999923409` | `0.9999923409` | `0.9999923409` | `1` | `-7.6590675e-06` |
| `0` | `0` | `0.9999985` | `0.9999985` | `0.9999985` | `1` | `-1.4999981e-06` |
| `0` | `1` | `0.9999959921` | `0.9999959921` | `0.9999959921` | `1` | `-4.0078881e-06` |

*Table 11. Independent pure-stdlib verification of the pointwise non-negative trace-gap identity $`g = \mathrm{tr}\,\Lambda - (s + 1/s) - a^3\delta q + a^2 w \ge 0`$ and second-order central-difference convergence of the pointwise canonical action density derivative $`-\partial_a a_{\mathcal{A}} = q_c`$ ($`a_{\mathcal{A}} = \rho - s - a q - v \cdot (S + q_b\nabla f)`$, whose spatial integral is $`\mathcal{A} = W - v \cdot P_c`$ obeying $`-\partial_a\mathcal{A} = Q_c`$) across all `12` generic moving jets ($`i = 1, \dots, 12`$, $`a = 1/4`$, $`v = 0.45 e_3`$, $`h \in \{0.002, 0.001\}`$), matching all verbatim error caps in `packet_317/TABLES.md`: sum-of-squares trace-gap identity error $`\le 4.441 \times 10^{-16}`$, determinant identity $`D = (\det A/\rho)^2`$ error $`\le 3.553 \times 10^{-15}`$, coarse FD error $`\le 4.995 \times 10^{-7}`$, and fine FD error $`\le 1.249 \times 10^{-7}`$ (clean `4×` second-order refinement across every jet).*

| $`i`$ | $`D`$ | $`g \ge 0`$ | Exact $`-\partial_a a_{\mathcal{A}}`$ | Coarse Err. ($`0.002`$) | Fine Err. ($`0.001`$) | Ratio |
|---|---|---|---|---|---|---|
| `1` | `1.535802161` | `0.3219492828` | `-1.082168495` | `4.99416e-07` | `1.24854e-07` | `4.00001` |
| `2` | `2.417758375` | `0.1248355846` | `-0.9031906695` | `4.11283e-07` | `1.02821e-07` | `4.00001` |
| `3` | `3.055188771` | `0.2825631327` | `-0.7234021601` | `3.23151e-07` | `8.07875e-08` | `4.00002` |
| `4` | `2.976986184` | `0.5827295774` | `-0.5449697859` | `2.35019e-07` | `5.87546e-08` | `4.00001` |
| `5` | `4.550090435` | `0.1157908976` | `-0.3701509198` | `1.46887e-07` | `3.67215e-08` | `4.00002` |
| `6` | `2.948417279` | `0.3122363744` | `-0.2013682467` | `5.87542e-08` | `1.46886e-08` | `3.99998` |
| `7` | `4.984502846` | `0.1872629731` | `-0.04131182236` | `2.93781e-08` | `7.34445e-09` | `4.00004` |
| `8` | `8.038019159` | `0.3586640994` | `0.1069080168` | `1.1751e-07` | `2.93775e-08` | `4.00001` |
| `9` | `4.192826409` | `0.5062708673` | `0.2395090805` | `2.05643e-07` | `5.14108e-08` | `4` |
| `10` | `8.705265993` | `0.3718506175` | `0.3515772975` | `2.93775e-07` | `7.34434e-08` | `4.00002` |
| `11` | `14.76033839` | `0.4598500016` | `0.4361034014` | `3.81907e-07` | `9.54763e-08` | `4.00002` |
| `12` | `8.43715564` | `0.4867071183` | `0.4815209069` | `4.7004e-07` | `1.17509e-07` | `4.00001` |

---

## 6. Tier III — Exclusions, Negative Controls, and `OPEN` Ledger

Every negative test, rejected inference, and open boundary established across Packages 314–317 is recorded explicitly:

- **Package 314 exclusions (`packet_314/REJECTED.md`):** (i) In the preregistered moving-ring radius screen $`0.7 < r < 1.3`$, the $`\sigma = +1`$, $`v = 0.01`$, $`t = 6`$ configuration fails on both quadrature grids (`0.699427871113` at `16×32` and `0.699427871114` at `32×64`), diagnosing the exact finite-time axial shrinkage subsequently proved in Theorem 2.2(3); the threshold was not shifted and the failing rows remain in Table 1. (ii) Long finite-window persistence and exact early-history reproduction do not certify autonomy, since distinct exterior plateau cutoffs sharing the same early causal cone produce opposite late outcomes. (iii) Target pole sign, $`\int N_3`$, total axial charge, and meridian circulation sign are non-interchangeable, and the exact $`O(d)`$ unsigned excess-exchange floor rules out pointwise-autonomous excess capture by infinitesimally thin moving tubes (without excluding finite-radius distributions with internal circulation).
- **Package 315 exclusions (`packet_315/REJECTED.md`):** (i) An initial stage registration (`a6e33766c`) retained an erroneous $`k p c`$ term in the first compatibility constraint of Theorem 3.1(2), which immediately caused rational inconsistency when solving for a quartic work centre; correcting $`\partial_x b_x(0) = 0`$ restored exact solvability and produced the rational certificate $`\kappa = -14143/102400`$ (`459069068`). (ii) Pointwise work matching on the thread — and even full vanishing of the linear work flux $`D\mathcal{F}(0) = 0`$ — does not guarantee nested zero-leakage work tori (explicitly refuted by $`D_1 = 1`$ violating $`(a^2/p)m_{1,xx} = 0`$). (iii) Conversely, absence of a non-degenerate centre at curvature compensation does not forbid nested zero-leakage work tori (refuted by Theorem 3.2(1)). (iv) Closed full-charge streamlines do not carry excess charge along a moving thread at $`a u \neq 0`$, and splitting into two off-thread work centres does not split the single polar ring or prove dynamical fission in time.
- **Package 316 exclusions (`packet_316/REJECTED.md`):** (i) Exact local return of $`(N, \Pi)`$ in the rotor frame around the entire loop, identical total tube work, and zero pointwise work slip on the thread throughout the cycle are still insufficient for return of the original work inside an arbitrarily thin tube (Theorem 4.1). (ii) Single-sign work passage through every normal cap does not preclude leading-order lateral leakage (Theorem 4.2(1)). (iii) Even on a flat circle, azimuthal label advance differs from laboratory azimuthal angle (Table 9). (iv) An auxiliary non-theorem monotonicity heuristic on the normalized $`O(\delta^2)`$ normal-matrix remainder fails at $`(b = -1, \epsilon = +1, c = 0.8, \delta = 0.025)`$ on both `256` and `512` steps (`0.01726523864` vs. `0.01832587532`); the non-monotonicity is preserved transparently without affecting the exact area and inverse identities.
- **Package 317 exclusions (`ABSOLUTE.md`, `ESCAPE.md`, Theorem 5.2):** (i) Continuity protects the global charge budget under controlled boundaries, whereas neither a finite spherical-window integral nor the instantaneous time-derivative subtraction $`Q_t[f]`$ enjoys an independent conservation law (and $`Q_t[f]`$ depends on the interior extension $`f`$ even on infinite windows). (ii) Replacing $`P_c`$ by a full-evolution momentum, inserting an instantaneous centre velocity into the global trace-gap identity, or identifying a finite-window trace residual with internal cycle work $`I`$ is invalid without accounting for the boundary stress-moment and moment-derivative terms. (iii) Far-field equatorial packets shift global $`\Delta Q`$ at $`O(L^{-3})`$ work cost and can alter finite-window readings without causally contacting the core during a finite run.

*Table 12. Complete Tier III `OPEN` ledger across Packages 314–317 (`16` unresolved problems, every row bound verbatim to its primary `packet_314..317/OPEN.md` record inside `PAPER_LXXXIV_PRIMARY_INPUTS.zip`).*

| ID | Pkg | Status | Primary Archive Path | Open Problem Statement |
|---|---|---|---|---|
| `O314-1` | `314` | `open` | `packet_314/OPEN.md` | Determine whether a finite travelling distribution on a fixed live rotor retains both polar thread and work after incoming exterior inflow ceases, verified simultaneously across nested co-moving tubes via compact neutral starts with shared interior causal cones and modified exterior inflow. |
| `O314-2` | `314` | `open` | `packet_314/OPEN.md` | Establish a joint quantitative $`(h, v)`$ validity window for the exact nonlinear axial closure-time splitting $`7/72`$, or construct an alternative closure mechanism at fixed finite background speed $`a > 0`$. |
| `O314-3` | `314` | `open` | `packet_314/OPEN.md` | Determine how local momentum transferred to a genuine external probe relates to the invariant forward dipole readout $`\mathcal{D}q`$, tested across both probe amplitude signs, bare controls, initial cross terms, stress integrals, and target pole flips at fixed meridian orientation. |
| `O314-4` | `314` | `open` | `packet_314/OPEN.md` | Classify all polar-preimage births, mergers, and exterior thread segments outside the central ball prior to late-time exclusion, and test whether such preparations can arise from two separated small equatorial wavepackets. |
| `O315-1` | `315` | `open` | `packet_315/OPEN.md` | Determine whether any local co-moving work centre extends globally to a free finite-work solution matching the tilted far-field rotor phase (testing first $`u < s`$ where $`\omega < 1`$, and separately the sonic/supersonic regime $`u \ge s`$). |
| `O315-2` | `315` | `open` | `packet_315/OPEN.md` | Determine whether a full solution admits finite closed surfaces with simultaneous pointwise-zero relative work flux and pointwise-zero relative full-charge flux across every patch up to an outer boundary. |
| `O315-3` | `315` | `open` | `packet_315/OPEN.md` | Establish the long-time free evolution of the two split off-thread work cells under mismatched velocities and nonaxisymmetric perturbations, tracking work balance in co-moving cell windows and an enclosing outer tube. |
| `O315-4` | `315` | `open` | `packet_315/OPEN.md` | Determine whether the second-jet work-centre conditions can emerge dynamically from pole-free pointwise-neutral Cauchy data rather than being prescribed around a pre-existing ring. |
| `O316-1` | `316` | `open` | `packet_316/OPEN.md` | Determine whether complete work-measure return $`\mu(B_0 \cap \mathcal{P}^{-1} B_0)/\mu(B_0) = 1`$ is achievable in a free moving polar loop after causal contact with the exterior region, distinguishing net signed and unsigned boundary exchange. |
| `O316-2` | `316` | `open` | `packet_316/OPEN.md` | Construct an exact nonaxisymmetric loop with unidirectional single-sign normal-cap work passage and zero lateral exchange across a finite-thickness boundary beyond the leading $`O(\delta^2 d^2)`$ weight-matching order. |
| `O316-3` | `316` | `open` | `packet_316/OPEN.md` | Measure the actual cycle displacement between a wide moving polar ring and its work transport when central work slip is non-zero, reconstructing $`v = F/w`$ outside polar faces and tracking regions of small $`w`$. |
| `O316-4` | `316` | `open` | `packet_316/OPEN.md` | Establish dynamical formation from pole-free pointwise-neutral data and full PDE stability of nonaxisymmetric returning loops (the normal matrix $`\mathcal{B}`$ measures work-measure deformation, not Cauchy-problem linear stability). |
| `O317-1` | `317` | `open` | `packet_317/OPEN.md` | Determine whether any non-trivial smooth subsonic rigid translation exists with infrared window mismatch $`C > W/a`$ (testing directional Fourier limits, operational line integrals, and canonical branch derivatives along a stationary continuation). |
| `O317-2` | `317` | `open` | `packet_317/OPEN.md` | Determine whether a radiation-free pulsating subsonic cycle with window-independent raw charge can achieve internal cycle work $`2 I \ge (s^2 - \lvert v\rvert^2)W + G`$ (and extend the dipole-tail theorem to pulsating, sonic, and supersonic regimes). |
| `O317-3` | `317` | `open` | `packet_317/OPEN.md` | Test exact $`(N, \Pi)`$ return in uniformly translating coordinates across consecutive intervals on wide domains while simultaneously tracking endpoint differences, lateral fluxes, projection residuals, and line integrals with receding end caps. |
| `O317-4` | `317` | `open` | `packet_317/OPEN.md` | Outside an exact relative cycle, establish whether a bound carrier can be uniquely separated from dispersing waves, given that finite-time single-window charge signs can reverse as fronts separate. |

---
