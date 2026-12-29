# Study LXIV

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. Local notation, section and equation numbers belong to this study. Verify the action and the exterior in each argument. The common starting point is [A–C](../base/CORE.md). References to original tables and computations describe the source edition. A missing line is marked below.

## 1. Action, Field Kinematics, and Verification Architecture

All dynamical, variational, spectral, and topological results in this monograph refer strictly to the unmodified, potential-free determinantal $`S^2`$ sigma-model action on four-dimensional Minkowski spacetime $`\mathbb{R}^{1,3}`$ (signature $`-+++`$, $`c = 1`$) with parameter $`\alpha \ge 0`$ and $`\beta = \alpha/(1 + 2\alpha) \in [0, 1/2)`$, $`\gamma = 1 - 2\beta = 1/(1 + 2\alpha) \in (0, 1]`$:

```math
\mathcal{L}_\alpha(N, \partial N) = -\bigl[F_\alpha(D) - F_\alpha(1)\bigr], \qquad F_\alpha(D) = (1 - 2\beta)\sqrt{D} + \beta D = \frac{\sqrt{D} + \alpha D}{1 + 2\alpha}, \qquad N(t, x, y, z) \in S^2 \subset \mathbb{R}^3,
```

where the spacetime determinant on the unit-sphere tangent bundle is $`D = \det_{\tan}(I + dN\,\eta^{-1} dN^{\mathsf{T}}) > 0`$. Throughout Packages **234–237**, the reference column is the uniformly rotating degree-$`+2`$ centered square-torus map $`N_{\mathrm{bg}}(t, x) = R_e(a t) m_{\beta, a}(x)`$ on the unit square $`T^2_1 \times \mathbb{R}_z`$ ($`x = (x_1, x_2) \in [0, 1]^2`$, open axis $`z \in \mathbb{R}`$, rotation axis $`e = Y = (0, 1, 0)`$, cross-sectional average $`\langle\cdot\rangle`$), subtracting the stationary background densities whenever integrating over $`z`$. Canonical momentum, Noether $`SO(3)`$ charge and spatial currents, laboratory energy, axial momentum, and comoving reduced work are uniformly

```math
\Pi = \partial_{N_t}\mathcal{L}_\alpha, \qquad q_{\mathrm{vec}} = N \times \Pi, \qquad J_\mu^{\mathrm{cur}} = N \times \mathcal{L}_{N_\mu}, \qquad E = \Pi \cdot N_t - \mathcal{L}_\alpha, \qquad P_z = -\Pi \cdot N_z, \qquad W = E - a q_e,
```

with axial charge density $`q_e = e \cdot q_{\mathrm{vec}}`$. Because several standard letters (`a, b, c, d, f, g, h, j, k, l, m, p, q, r, s, u, v, w, x, y, C, D, H, I, J, K, L, M, P, R, S, U, V, W, X, Y, Z`) play distinct classical roles across the four packages (for example, $`U`$ denotes transverse displacement in Section 2, squared Jacobian average $`\langle j_0^2\rangle`$ in `bounds.json`/`shear.json`, and a normalized fast envelope in Section 4; $`J`$ denotes area $`8\pi`$ in Section 2, a $`2 \times 2`$ symplectic matrix in Section 4, and transverse rotational inertia $`(1 + a_2)/2 + O(\beta)`$ in Section 5), local notation is declared explicitly inside every theorem and disambiguated wherever two conventions meet.

Throughout this monograph:
- **Tier I (Continuum Theorems):** Exact algebraic identities, $`10^{36}`$ fixed-point certified bounds, complex-continuation pole-order theorems, Lax-pair spectral transfer laws, Lyapunov/angle threshold inequalities, Sturm–Liouville/Legendre index counts, and orbital stability proofs derived strictly from the unmodified action with complete hypotheses.
- **Tier II (Verified Certificates, Tables 1–8):** Every numeric token in every row, column, and caption of Tables 1–8 is sign-sensitively bound by `verify_paper_lxiv.py` directly against the `9` self-contained verbatim primary `raw/*.json` certificates inside `PAPER_LXIV_PRIMARY_INPUTS.zip`, with strict outward-only rounding (`floor` on lower bounds, `ceil` on upper bounds) verified on all certified brackets and upper bounds (`packet_234/raw/bounds.json`, `packet_235/raw/weights.json`, `packet_236/raw/identities.json`). (Curated provenance note: internal comparison notes, external-import JSONs, local-path reproduction logs, `science/*.py`, auxiliary `.sha256` files, and `source table` bundles are excluded from `PAPER_LXIV_PRIMARY_INPUTS.zip` solely for internal-path/nickname/external-import hygiene and itemized by exact SHA-256 in `manifest.json`; every independently derived continuum theorem from Packages 234–237 is derived 100% self-containedly inside this monograph and independently re-verified from scratch against the clean primary JSONs by `verify_paper_lxiv.py`.)
- **Tier III (Exclusions & `OPEN` Ledger, Section 6 & Table 9):** Every rejected interpretation, negative control, and remaining open PDE/variational question across Packages 234–237 is documented explicitly with verified `packet_234..237/` archive paths inside `PAPER_LXIV_PRIMARY_INPUTS.zip`.

---

<a id="p234"></a>
## 2. Oblique Shear-Stiffening Window, Moving-Charge Projections, and Fixed-Aperture Dispersal (Package 234)

### Tier I — Exact Continuum Results

**Theorem 2.1 (Conformal Gap at Fixed $`a^2/\beta`$, Certified Shear and Phase Stiffness Window, Oblique Spectrum, and General-Ray Ward/Paraxial Obstructions).**
*Consider the unmodified determinantal $`S^2`$ action on the full transverse plane with unit-square degree-$`+2`$ periodic support $`N = R_e(a t) m(x)`$ ($`e = Y`$, $`K = e \times m`$, inversion center at the origin, open axial coordinate $`z`$, free perturbation aperture) inside the positive character of the diagonal half-shift paired with $`R_e(\pi)`$ (an input-spectrum restriction, imposing no constraints during evolution):*
1. *(Conformal spectral gap at fixed $`a^2/\beta`$.) At $`\beta = a = 0`$, the positive diagonal half-shift character on the unit cell has exactly four zero modes: the two transverse translations $`U = (U_1, U_2)`$, the axial phase $`\theta`$, and the conformal generator $`\nabla_{S^2} y`$ ($`y = e \cdot m_0`$), with an $`H^1`$-gap on the normal complement. Continuing $`m`$ smoothly in $`(\beta, a^2)`$ within the static joint symmetry of both side half-shifts and inversion (where all four zeros are excluded) yields after normal elimination the conformal quadratic cost*

```math
\beta\bigl\langle j_0^2(20 y^2 - 4)\bigr\rangle + a^2\bigl\langle (1 - y^2)(1 - 3 y^2)\bigr\rangle + O\bigl((\beta + a^2)^2\bigr),
```

   *where the first coefficient is strictly positive (Paper LXII, Theorem 2.1(1)) and the second coefficient — obtained by differentiating $`-\frac{1}{2}\langle 1 - y^2\rangle`$ twice along the holomorphic flow $`\dot y = 1 - y^2`$ — is strictly positive already whenever $`\langle y^2\rangle < 1/4`$ (satisfied with margin since $`\langle y^2\rangle \in (0.208, 0.210)`$). Therefore, for any fixed finite $`r > 0`$ with $`a^2 = r\beta`$ and sufficiently small $`\beta > 0`$, the comoving Hessian retains an $`H^1`$-gap outside the three exact symmetry zeros $`(U_1, U_2, \theta)`$, whose gyroscopic block vanishes identically by symmetry commutation.*
2. *(Relaxed homogeneous-gradient stiffnesses and certified $`10^{36}`$ fixed-point positive window.) Evaluating the cross-sectionally averaged stationary Lagrangian density $`\mathcal{L}`$ per physical volume on constant coordinate gradients $`N = R_e(a t + \theta) m_h(x - U)`$ ($`F = I - \nabla_x U`$, normal slice $`h`$ relaxed by the Euler–Lagrange equation — matching the long-wave Schur complement) yields for axial slopes $`\frac{1}{2}(A\lvert U_t\rvert^2 - B\lvert U_z\rvert^2 + \chi\theta_t^2 - \chi u^2\theta_z^2)`$ ($`c^2 = B/A = 1 - a^2[I/J + O(\beta + a^2)]`$, $`u^2 = 1 - a^2[2 C/I + O(\beta + a^2)]`$, $`J = 8\pi`$, $`I = \langle 1 - y^2\rangle`$, $`A = J + O(\beta + a^2)`$, $`Y_* = J C`$, $`p_* = J P_*`$, $`2 Y_* > I^2 > 2 p_* > 0`$, where $`C`$ denotes the Paper LXII axial-phase inertia compliance, distinct from $`C`$ in Section 5, smooth down to the origin without inverting the conformal mode) and for rank-one transverse shears $`F = I - \gamma t n^{\mathsf{T}}`$ ($`n \perp t`$ unit, $`i = s`$ along a square side, $`i = d`$ along a diagonal) and transverse phase gradient $`\nabla_x\theta = \gamma n`$ ($`i = \theta`$)*

```math
K_i = -\mathcal{L}_{\gamma\gamma} = \beta U_i'' - \frac{1}{2} a^2 I_i'' + O\bigl((\beta + a^2)^2\bigr), \qquad i \in \{s, d, \theta\},
```

   *where $`U = \langle j_0^2\rangle`$ denotes the mean squared Jacobian (distinct from displacement $`U`$), with no singular conformal correction (shears preserve both static half-symmetries; the phase gradient is inversion-odd at linear order so its conformal response is $`O(\gamma^2)`$). On the holomorphic family, the normalized theta-sum $`R`$ and $`Y`$-numerator $`Z`$ have Fourier coefficients $`R_{mn} = e^{-\pi\lvert F^{\mathsf{T}}(m, n)\rvert^2/4}`$ ($`m, n`$ even) and $`Z_{mn} = (-1)^{(m n - 1)/2} e^{-\pi\lvert F^{\mathsf{T}}(m, n)\rvert^2/4}`$ ($`m, n`$ odd), giving $`j = J + \Delta_F\log R`$, $`I = 1 - \langle Z^2/R^2\rangle`$ (for phase tilt, $`F = I`$ and $`R, Z`$ mix by $`\cos(m\gamma/4), i\sin(m\gamma/4)`$). Fixed-point integer arithmetic with scale $`10^{36}`$ on $`64 \times 64`$ nodes (`bounds.json`, frequency cutoff $`\lvert m\rvert, \lvert n\rvert \le 10`$, submultiplicative jet norm with weight $`e^{0.55\max(\lvert m\rvert, \lvert n\rvert)} 0.01^i`$, yielding $`\lVert R - 1\rVert < 0.60`$, $`\lVert Z\rVert < 2`$, $`\lVert 1/R\rVert < 2.5`$, $`\lVert j\rVert < 1500`$, truncation error $`< 10^{-17}`$, quadrature error $`< 2 \times 10^4 e^{-0.55 \times 64}`$ per unit integrand norm (giving absolute quadrature error $`< 2.25 \times 10^6 \cdot 2 \times 10^4 e^{-35.2} < 10^{-4}`$ on $`U''`$ since $`\lVert j^2\rVert \le 1500^2`$), and certified total error $`< 10^{-4}`$ on $`U, U''`$ and $`< 10^{-6}`$ on $`I, I''`$) certifies the widened intervals*

```math
U_0 \in (820, 821), \quad I_0 \in (0.791, 0.792), \quad (U_s'', I_s'') \in (-764, -763) \times (-0.903, -0.902), \quad (U_d'', I_d'') \in (2455, 2456) \times (0.290, 0.291), \quad (U_\theta'', I_\theta'') \in (108, 109) \times (0.0101, 0.0102).
```

   *Therefore all three leading stiffnesses $`K_s, K_d, K_\theta`$ are simultaneously strictly positive on the open window*

```math
\frac{2 U_s''}{I_s''} < r < \min\!\left(\frac{2 U_d''}{I_d''}, \frac{2 U_\theta''}{I_\theta''}\right),
```

   *strictly guaranteed by the widened rational brackets across $`r \in [1695, 16872]`$ (exact leading endpoints $`1692.529481 < r < 16922.752881`$, phase upper cutoff $`21411.313398`$; witness $`r = 4000`$ in Table 1), while compression adds $`2\beta U_0 (v \cdot n)^2 > 0`$. Conversely, for $`a^2 \ll \beta`$, $`K_s < 0`$ forces exponential instability of the reflection-odd side shear at $`k_z = 0`$. (Local long-wave positivity inside the diagonal half-shift sector only; full Brillouin-zone stability is NOT claimed.)*
3. *(Oblique spectrum.) Time-transverse mixing enters as $`a[I + O(\beta + a^2)] U_t \cdot \nabla_x\theta`$ (while $`\theta_t\,\mathrm{div}\,U`$ is $`O(a(\beta + a^2))`$ since $`I`$ is stationary in $`F`$ at the root). For transverse wavevector $`p n`$ along a side or diagonal, reflection decouples the transverse odd displacement $`t`$, yielding the exact analytic branch at fixed small $`(\beta, a)`$ and small $`(p, k)`$*

```math
\omega^2 = c^2 k^2 + \sigma_i p^2 + O\bigl((p^2 + k^2)^2\bigr), \qquad \sigma_i = \frac{K_i}{A} > 0.
```

   *For $`0 < \lvert p/k\rvert \asymp \lvert a\rvert`$, this root is simple in the diagonal character because in the complementary even block the mixing square $`\sim a^2 I^2 k^2 p^2`$ dominates the diagonal product $`O(\beta p^2) O(a^2 k^2 + \beta p^2)`$, producing open finite-aperture Bloch patches with real simple spectrum.*
4. *(General-ray Ward constraints and paraxial dispersion obstruction.) Consider mirror-plane simple waves in $`(x, z)`$ sharing a full three-dimensional group velocity $`V = (t, 0, v)`$ ($`V_x = t, V_y = 0, V_z = v`$) with balanced axial current $`j_z = v q`$ ($`j_i = S_\theta^i`$, $`q = S_\theta^t`$, with $`S_\mu^i`$ denoting action-weighted canonical fluxes for coordinates $`u_x, u_y, \theta`$ and $`u = -U`$). Rotation covariance $`x' = x + \delta z, z' = z - \delta x`$ and boost covariance $`x' = x + \delta t_{\mathrm{lab}}, t'_{\mathrm{lab}} = t_{\mathrm{lab}} + \delta x`$ at fixed laboratory wavevector yield identically*

```math
S_{u_x}^z - v S_{u_x}^t = a v A, \qquad A = j_x - t q, \qquad B_i = S_{u_i}^i - V_i S_{u_i}^t \quad (i = x, y).
```

   *Along an oblique projection normal $`(\lambda, 0, 1)`$ with projected speed $`w = v + \lambda t`$, let the reduced $`(u_x, \theta)`$ mean-mode acoustic block and local charge-response coupling (giving local charge correction $`b_u\lambda l - \mu_\theta w f`$ for mean-gradient amplitudes $`(l, f)`$ of $`(u_x, \theta)`$, with $`q_0`$ the background axial charge density) be*

```math
\begin{pmatrix} M_u w^2 - S_u - C_u\lambda^2 & g_u w\lambda \\ g_u w\lambda & \mu_\theta w^2 - Z_\theta - K_\theta\lambda^2 \end{pmatrix}, \qquad b_u = q_0 - a K_\theta - g_u.
```

   *Testing oblique projection normals $`(\lambda, 0, 1)`$ and $`(0, \lambda, 1)`$ under non-degeneracy ($`D_1 = M_u v^2 - S_u \neq 0`$, $`D_2 = \mu_\theta v^2 - Z_\theta \neq 0`$, $`v \neq 0`$, $`H_W = g_u v^2 + b_u(v^2 - Z_\theta/\mu_\theta) \neq 0`$, $`D_1 - a H_W \neq 0`$) shows that vanishing of the forced mean-mode charge correction across all nearby directions requires **all three** independent Ward conditions $`A = 0, B_x = 0, B_y = 0`$ (which do not follow from group-velocity matching alone). Furthermore, for two simple homogeneous long-wave branches in the $`(x, z)`$-plane ($`p = k_x > 0`$, $`X, Y > 0`$: branch $`T`$ with elliptical dispersion $`\omega_T/p = \sqrt{X + Y r_T^2}`$ and lower mixed branch $`L`$ along $`\hat K_L = (1, 0, h)/\sqrt{1 + h^2}`$) sharing the same 3D group velocity at distinct ray slopes $`h \neq r_T`$, let $`H_L = \nabla_K^2 \omega_L`$ and $`H_T = \nabla_K^2 \omega_T`$ denote their wavevector frequency Hessians. Euler homogeneity gives $`H_L \hat K_L = 0`$, whereas evaluating $`H_T`$ at the **unit-length** carrier wavevector $`\hat K_T = (1, 0, r_T)/\sqrt{1 + r_T^2}`$ ($`\lvert K_T\rvert = 1`$; for general carrier length $`\lvert K_T\rvert`$, the right-hand side scales by $`1/\lvert K_T\rvert`$) yields*

```math
\hat K_L^{\mathsf{T}} H_T(\hat K_T) \hat K_L = \frac{X Y (h - r_T)^2\sqrt{1 + r_T^2}}{(1 + h^2)(X + Y r_T^2)^{3/2}} > 0.
```

   *For any normalized paraxial envelope $`\psi \in H^1`$ with finite momentum dispersion ($`\int\lvert\nabla\psi\rvert^2 < \infty`$) and finite second spatial moment, the variance along $`\hat K_L`$ of $`L`$ stays constant while that of $`T`$ is a quadratic polynomial in dispersive time $`\tau`$ with a strictly positive quadratic coefficient (the initial front slope contributes a linear term, so the variance may decrease initially before growing), forbidding pointwise proportionality of the two free intensities over any dispersive-time interval (paraxial narrow-band regime; neither nonlinear self-binding nor integrated axial balance is excluded).*

**Theorem 2.2 (Moving-Window Charge Law, Opposite Axial Signs at Matched Velocity, Projection Sign Flip and Non-Existence of a Finite Signed 3D Measure, and Fixed-Aperture Dispersal).**
*Under the regime of Theorem 2.1 (fixed small $`\beta > 0`$ and $`a^2 = r\beta`$ in the positive stiffness window, $`a > 0`$, second-order amplitude coefficient of smooth localized wavepackets on narrow non-vanishing spectral patches, total transverse integration over $`\mathbb{R}^2`$, taking $`T \to \infty`$ first and then narrowing the spectral patch around $`K = (p n, k) \neq 0`$):*
1. *(Exact canonical source, moving-window weight, and regularized axial formula.) For any simple branch and constant background gradients $`\lambda = \partial_\mu(U, \theta)`$ (including $`a`$ in $`\theta_t`$), the action-normalized canonical flux source is $`S_\lambda = -\partial_\lambda\omega(K; \lambda)`$ (fixed laboratory $`K`$, full cell relaxation via Schur complement). Along any unit projection direction $`h`$ with $`v = h \cdot \nabla_K\omega`$, $`\xi = (-v, h)`$, and invertible mean-mode Hessian $`H(\xi, \xi)`$, the forced mean-mode response and moving-window weight at $`s/T = v`$ ($`s = h \cdot (x, z)`$) are*

```math
g = -H(\xi, \xi)^{-1}\xi_\mu S^\mu, \qquad D(h) = S_\theta^t + \bigl[H^{t\nu}\xi_\nu g\bigr]_\theta,
```

   *while transverse vector charge components vanish in the full cross-section through second order by odd diagonal half-shift parity (not an all-order ban at finite transverse aperture). Along the axis $`h = e_z`$, the phase block decouples with $`q = -\omega_a`$, $`j = (k - \omega v)/a`$, and*

```math
D_z = \frac{v j - u^2 q}{v^2 - u^2}, \qquad \langle q_{\mathrm{win}}, f\rangle = \sum_{\lambda = \pm u} \frac{j - \lambda q}{2}\,\frac{f(v) - f(\lambda)}{v - \lambda},
```

   *where the second formula applies to neutral zero-step initial data (zero total excess and zero initial slope integral, achievable via smooth second-order initial momentum perturbation along $`e \times m`$ without changing the linear wave), has zero total mass, exact first moment $`j`$ (distinct from $`v q`$), and stays completely regular at $`v = \pm u`$ (turning into $`f'(\pm u)`$, proving that the pole in $`D_z`$ does NOT produce an infinite measured charge).*
2. *(Opposite axial charges at matched group velocity and single-wave projection sign flip.) Setting $`\zeta = p/k = a H_i`$ ($`k > 0`$) and taking the two sequential limits — first the long-wave limit $`\kappa \to 0`$ at fixed $`(\beta, a)`$ (with $`a`$-derivatives at fixed $`\beta`$, giving the long-wave expressions with coefficients evaluated at those fixed $`(\beta, a)`$, where $`(\sigma_i)_a = -a I_i''/J + O(a\beta)`$), and then the small-parameter limit $`\beta \downarrow 0`$ at fixed $`r = a^2/\beta`$ — we obtain*

```math
\frac{q}{a k} \longrightarrow \frac{I}{J} > 0, \qquad \frac{D_z}{a k} \longrightarrow \frac{n_0 - I_i'' H_i^2/(2 J)}{d_0}, \qquad d_0 = \frac{2 C}{I} - \frac{I}{J} > 0, \quad n_0 = \frac{Y_* - p_*}{J^2} \in (0, 0.010),
```

   *where $`Y_* = J C`$ ($`C`$ the Paper LXII axial-phase inertia compliance, distinct from $`C`$ in Section 5) and $`p_* = J P_*`$, so $`0 < n_0 < 0.010`$ follows directly from the Paper LXII bounds $`C = C_* + 2 b_2`$, $`0.181 < C_* < 0.188`$, $`0 \le b_2 < 0.031`$, $`0.100 < p_* < 0.151`$. Since Theorem 2.1(2) certifies $`2 I_d'' / J > 0.023`$, the diagonal branch at $`H_d = 2`$ has strictly negative $`D_z < 0`$, whereas the side branch ($`I_s'' < 0`$) has strictly positive $`D_z > 0`$ for every $`H_s`$. Choosing $`H_s = H_d\sqrt{\sigma_d/\sigma_s}`$ (`2.683879929` at $`r = 4000`$, with an $`o(1)`$ implicit-function correction at small finite $`\kappa`$) matches the exact axial group velocities $`v_z`$ on open patches (producing opposite axial charges in one velocity layer, though with distinct nonzero transverse velocities $`\sigma_i\zeta n/w + o(1)`$; a different positive intensity ratio cancels $`j - v q`$ with net positive $`q`$). Now fix the **single** diagonal wave ($`H_d = 2`$) and measure transversely along $`h = (t, 0)`$ ($`h \cdot V = 0`$). Because $`\mathcal{L}_{a, F} = O(a(\beta + a^2))`$, $`\lvert S_{U_{,h}}\rvert/k = O(a^2 + \zeta^2)`$, and $`\lVert H_{\mathrm{stat}}^{-1}\rVert = O(1/\beta)`$, in the same sequential limit ($`\kappa \to 0`$ at fixed $`(\beta, a)`$, followed by $`\beta \downarrow 0`$ at fixed $`r = a^2/\beta`$),*

```math
\frac{D(h) - q}{a k} = O(\beta) \implies \frac{D(h)}{a k} \longrightarrow \frac{I}{J} > 0.
```

   *Thus the **same** single diagonal wave has strictly negative projection weight on an open cone around $`e_z`$ and strictly positive projection weight on an open cone around $`(t, 0)`$. By Fubini's theorem over directions $`h \in S^2`$, **no single finite signed Radon measure** in 3D velocity space can have these projections (and averaging over smooth angular cutoffs rules out even uniform total-variation boundedness in the double limit $`T \to \infty`$ followed by spectral narrowing; no claim is made about finite-amplitude divergence at fixed finite bandwidth).*
3. *(Fixed-aperture and sublinear-width axial dispersal.) Fix small $`(\beta, a, \kappa)`$ and take one oblique wave (or two sharing an axial $`v_z`$-interval, optionally paired with inversion copies for $`P = 0`$) on sufficiently narrow **fixed** non-vanishing spectral patches (nonzero mixed derivative $`\partial_{p_n}\partial_k\omega = -c^2\sigma_i k p/\omega_{\mathrm{lead}}^3 + O(\kappa) \neq 0`$, localized step-free second variation). For any target speed $`V \neq 0, \pm u`$ and any smooth rapidly decaying test $`f`$ (or sharp bounded-interval indicator at fixed $`L > 0`$), the cross-sectionally integrated second-order axial charge $`q_2(z, T)`$ satisfies*

```math
\int_{\mathbb{R}} f\!\left(\frac{z - V T}{L(T)}\right) q_2(z, T)\,dz \longrightarrow 0 \qquad (T \to \infty)
```

   *both for every fixed $`L > 0`$ and for every $`L(T) \to \infty`$ with $`L(T)/T \to 0`$. Indeed, forced and free acoustic densities stay bounded up to $`\xi = 0`$, stationary-phase oscillations along $`p_n`$ ($`\lvert\partial_{p_n}\Phi\rvert \ge c_0 T\lvert\xi\rvert`$) and separation of $`V`$ from $`\pm u`$ disperse the acoustic sector, and no gapped scalar branch can coincide with an affine line $`\Omega_0 + V\xi`$ ($`\Omega_0 \neq 0`$) because analytic continuation of the elliptic pencil $`H + \xi^2 B_0 - i(\Omega_0 + V\xi) D_g - (\Omega_0 + V\xi)^2 M_0`$ to $`\xi = -\Omega_0/V \neq 0`$ leaves a strictly positive static operator. (Second-order signed integral only; does not bound $`\int\lvert q_2\rvert\,dz`$ or finite-transverse-size boxes, nor assert global nonlinear infinite-time limits.)*

### Tier II — Primary-Verified Data Tables (Package 234)

#### Table 1. Package 234: Certified $`10^{36}`$ Fixed-Point Stiffness Derivatives (`bounds.json`, $`N = 64`$), Witness Slopes at $`r = 4000`$ (`controls.json`), and FP64 Fourier / Direct-Richardson Cross-Checks (`shear.json`, $`N = 32, 64, 96`$)

| Certificate / Direction / Grid (`packet_234/raw/`) | Base Invariants ($`U_0, I_0`$ or $`J`$) | Squared-Jacobian Curvature $`U''`$ (and Certified Bracket) | Inertia Curvature $`I''`$ (and Certified Bracket) | Leading $`K/\beta`$ at $`r = 4000`$ or Direct Richardson $`(U'', I'')`$ |
|---|---|---|---|---|
| `bounds.json` (`side`, $`N = 64`$) | $`U_0 = 820.021261179`$, $`I_0 = 0.791199822072`$ | $`U'' = -763.848213934`$ $`\in (-764, -763)`$ | $`I'' = -0.902611413880`$ $`\in (-0.903, -0.902)`$ | $`K/\beta = 1041.374613825`$ ($`H_s = 2.683879929`$) |
| `bounds.json` (`diagonal`, $`N = 64`$) | $`U_0 = 820.021261179`$, $`I_0 = 0.791199822072`$ | $`U'' = 2455.778163447`$ $`\in (2455, 2456)`$ | $`I'' = 0.290233885782`$ $`\in (0.290, 0.291)`$ | $`K/\beta = 1875.310391882`$ |
| `bounds.json` (`phase`, $`N = 64`$) | $`U_0 = 820.021261179`$, $`I_0 = 0.791199822072`$ | $`U'' = 108.573931524`$ $`\in (108, 109)`$ | $`I'' = 0.010141734839`$ $`\in (0.0101, 0.0102)`$ | $`K/\beta = 88.290461845`$ |
| `shear.json` (`side`, $`N = 32`$) | $`J = 25.132741229`$ (deg `2`) | $`U'' = -763.848213934`$ | $`I'' = -0.902611413880`$ | direct Rich.: $`-763.848168704`$, $`-0.902611415817`$ |
| `shear.json` (`side`, $`N = 64`$) | $`J = 25.132741229`$ (deg `2`) | $`U'' = -763.848213934`$ | $`I'' = -0.902611413880`$ | direct Rich.: $`-763.848168704`$, $`-0.902611415821`$ |
| `shear.json` (`side`, $`N = 96`$) | $`J = 25.132741229`$ (deg `2`) | $`U'' = -763.848213934`$ | $`I'' = -0.902611413880`$ | direct Rich.: — |
| `shear.json` (`diagonal`, $`N = 32`$) | $`J = 25.132741229`$ (deg `2`) | $`U'' = 2455.778163447`$ | $`I'' = 0.290233885782`$ | direct Rich.: $`2455.778140319`$, $`0.290233877079`$ |
| `shear.json` (`diagonal`, $`N = 64`$) | $`J = 25.132741229`$ (deg `2`) | $`U'' = 2455.778163447`$ | $`I'' = 0.290233885782`$ | direct Rich.: $`2455.778140319`$, $`0.290233877079`$ |
| `shear.json` (`diagonal`, $`N = 96`$) | $`J = 25.132741229`$ (deg `2`) | $`U'' = 2455.778163447`$ | $`I'' = 0.290233885782`$ | direct Rich.: — |
| `shear.json` (`phase`, $`N = 32`$) | $`J = 25.132741229`$ (deg `2`) | $`U'' = 108.573931524`$ | $`I'' = 0.010141734839`$ | direct Rich.: — |
| `shear.json` (`phase`, $`N = 64`$) | $`J = 25.132741229`$ (deg `2`) | $`U'' = 108.573931524`$ | $`I'' = 0.010141734839`$ | direct Rich.: — |
| `shear.json` (`phase`, $`N = 96`$) | $`J = 25.132741229`$ (deg `2`) | $`U'' = 108.573931524`$ | $`I'' = 0.010141734839`$ | direct Rich.: — |

*(Note: `bounds.json` stores exact integer multiples of $`10^{-36}`$ with certified constants $`\pi = 3.141592653589793238462643383279502908`$ and $`e^{-\pi/4} = 0.455938127765996236765921294728029401`$, total error $`< 10^{-4}`$ on $`U_0, U''`$ and $`< 10^{-6}`$ on $`I_0, I''`$; widened certified brackets strictly certify positive $`K_s, K_d, K_\theta`$ for all $`r \in [1695, 16872]`$.)*

#### Table 2. Package 234: Rational Polynomial Moving-Window Moment Identities and Resonance Controls (`controls.json`, $`u = 3/4`$, $`q = 2/7`$)

| Velocity Gap $`v - u`$ | Velocity $`v`$ | Current $`j`$ | Separated Weight $`D_z`$ | Polynomial Moments `0, 1, 2, 3, 4` | Naive Convection $`v q`$ |
|---|---|---|---|---|---|
| `-1/4` | `0.5` | `0.2` | `0.194285714` | `0`, `0.2`, `-0.060714285714`, `0.082142857143`, `-0.049330357143` | `0.142857142857` |
| `-5/4` | `-0.5` | `-0.2` | `0.194285714` | `0`, `-0.2`, `-0.060714285714`, `-0.082142857143`, `-0.049330357143` | `-0.142857142857` |
| `1/8` | `0.875` | `0.2` | `0.070329670` | `0`, `0.2`, `0.014285714286`, `0.125000000000`, `0.018973214286` | `0.250000000000` |
| `-13/8` | `-0.875` | `-0.2` | `0.070329670` | `0`, `-0.2`, `0.014285714286`, `-0.125000000000`, `0.018973214286` | `-0.250000000000` |
| `1/35184372088832` | `0.7500000000000284` | `0.2` | `-251316943491.52` | `0`, `0.2`, `-0.010714285714`, `0.104464285714`, `-0.012053571429` | `0.214285714286` |
| `-52776558133249/35184372088832` | `-0.7500000000000284` | `-0.2` | `-251316943491.52` | `0`, `-0.2`, `-0.010714285714`, `-0.104464285714`, `-0.012053571429` | `-0.214285714286` |
| `0` | `0.75` | `0.2` | coincide | `0`, `0.2`, `-0.010714285714`, `0.104464285714`, `-0.012053571429` | `0.214285714286` |
| `-3/2` | `-0.75` | `-0.2` | coincide | `0`, `-0.2`, `-0.010714285714`, `-0.104464285714`, `-0.012053571429` | `-0.214285714286` |
| `0` | `0.75` | `0.214285714286` | coincide | `0`, `0.214285714286`, `0.000000000000`, `0.120535714286`, `0.000000000000` | `0.214285714286` |

---

<a id="p235"></a>
## 3. Infinite Internal Line Excitation, Window Momentum-Energy Accounting, and Integrable Three-Wave Spectral Transfer (Package 235)

### Tier I — Exact Continuum Results

**Theorem 3.1 (Isometry Separation, $`A_2`$ Equal-Wavenumber Rule, Exact Root Source, Infinite Distinct Accessible Spectral Gaps, Spectral Sum Rules, and Continuation to Small Rotation).**
*Consider axial perturbations along $`z`$ of the rotating degree-$`+2`$ square-torus column $`N = R_e(a t) m_{\beta, a}(x)`$ ($`T^2_1 \times \mathbb{R}_z`$, $`e = Y`$, regime of Theorem 2.1):*
1. *(Global isometry separation and $`D_4`$ selection rules.) Inside the dynamically preserved positive diagonal half-shift sector, all transverse vector charge and current integrals vanish on every slice. The global laboratory axis tilt $`V_b(t) = (R_e(-a t) b) \times m_{\beta, a}`$ ($`b \perp e`$) oscillates at comoving frequency $`\lvert a\rvert`$ at $`k = 0`$ with zero laboratory energy change and **odd** diagonal half-shift parity, so smooth even-parity axial displacement inputs never excite it. Under $`D_4`$, two axial displacements decompose into $`A_1 \oplus B_1 \oplus B_2 \oplus A_2`$; at equal counterpropagating wavenumbers ($`k_{\mathrm{out}} = 0`$), $`z`$-reflection swaps the two inputs symmetrically and **forbids $`A_2`$ identically** at any rotation rate — in particular forbidding equal-wavenumber excitation of the low conformal mode $`\nabla_{S^2} m_Y \in A_2`$ (whose vertex is $`O(k)`$ at small $`k`$). Single-axis linear polarization selects $`B_1`$ ($`A_1`$ has zero trace coupling below), while orthogonal polarizations select $`B_2`$.*
2. *(Exact root cubic source and infinitely many distinct accessible spectral gaps.) At $`\beta = a = 0`$, in orbit-tube coordinates $`N = m_h(x - U)`$ ($`h`$ normal to translations), the kinetic metric is the identity, the static transverse operator is $`H = \mathcal{D}^* w\mathcal{D}`$ ($`\mathcal{D} = \nabla_x + J\nabla_y`$, $`J v = m \times v`$, $`w = (1 + j)^{-1}`$, axial dependence adding $`+k^2`$), and with $`R = U_t U_t^{\mathsf{T}} - U_z U_z^{\mathsf{T}}`$ the exact cubic displacement-to-internal Lagrangian coupling is*

```math
\left\langle h,\ \frac{1}{2}(R_{11} - R_{22}) S + R_{12} J S\right\rangle, \qquad S = \mathcal{D}^*(w m_x) = -\frac{j_x m_x - j_y m_y}{j(1 + j)^2}, \qquad \lvert S\rvert^2 = \frac{\lvert\nabla j\rvert^2}{j(1 + j)^4},
```

   *with zero trace coefficient (so a single lightlike displacement wave has $`R = 0`$ identically; counterpropagating $`U = F(t - z) + G(t + z)`$ along $`x`$ drives $`h`$ with source $`2 F' G' S`$ from zero output seed). Using the separable Jacobian representation $`j = b_0(f(x)^2 + f(y)^2)`$ ($`f(i t) = i f(t)`$, $`f'^2 = b_0(1 - f^4)`$, $`b_0 > 25`$) and independently analytically continuing $`(x, y)`$ to $`y = 0, x = i t_*`$ where $`f(t_*) = 1/\sqrt{b_0}`$ (smoothly continuing $`m`$ by Cauchy–Kovalevskaya via $`m_y = m \times m_x`$), we reach a point where $`b = 1 + j = 0`$, $`j_x \neq 0`$, $`j_y = 0`$, and $`m_x \cdot m_x = -1`$. Here $`S`$ has an exact pole of order $`2`$, and applying $`H`$ to any leading pole $`b^{-n} A`$ gives leading term $`-n(n + 2)(j_x^2 + j_y^2) b^{-n-3} A \neq 0`$, so $`H^l S`$ has strictly increasing pole order $`2 + 3 l`$. Because $`H`$ is self-adjoint elliptic with compact resolvent, no annihilating polynomial can exist, proving **infinitely many distinct positive eigenvalues** $`\lambda > 0`$ with nonzero projection onto $`S`$ (and identically $`J S`$, orthogonal to $`S`$ in every real eigenspace).*
3. *(Exact spectral sum rules and strict first-gap upper bound.) Letting $`b_\lambda = \lVert\mathrm{pr}_\lambda S\rVert^2`$, integrating $`\nabla\log j \cdot \nabla[(1 - (1 + j)^{-3})/3]`$ (using $`\Delta\log j = -2 j`$ away from branch points, where the bracket vanishes) and maximizing $`2\langle h, S\rangle - \langle h, H h\rangle`$ via solvability of $`\mathcal{D} h = m_x`$ (degree-$`4`$ holomorphic tangent bundle on $`T^2`$ has trivial cokernel) yield the exact sum rules*

```math
\sum_\lambda b_\lambda = \frac{2}{3}\bigl\langle j\bigl(1 - (1 + j)^{-3}\bigr)\bigr\rangle, \qquad \sum_\lambda \frac{b_\lambda}{\lambda} = \left\langle \frac{j}{1 + j}\right\rangle.
```

   *Combined with $`\langle j^2\rangle < 821`$ (Theorem 2.1(2)) and Cauchy–Schwarz, the lowest accessible frequency at $`k = 0`$ obeys the exact analytical bound*

```math
\omega_{\mathrm{first}} < \sqrt{\frac{\sum b_\lambda}{\sum b_\lambda/\lambda}} < \sqrt{\frac{2(8\pi + 821)}{3 \cdot 8\pi}} < 4.74,
```

   *while independent `scalar` and `theta` numerical quadratures of the exact ratio $`\sqrt{(\sum b_\lambda)/(\sum b_\lambda/\lambda)}`$ (`weights.json`, $`N = 256`$) evaluate to $`\omega_{\mathrm{cap}} \approx 4.249148959`$ (outward-rounded to `4.24915`; the rigorously certified analytical bound is $`\omega_{\mathrm{first}} < 4.74`$, whereas this quadrature evaluation is numerical rather than an interval-certified proof).*
4. *(Zero-seed two-band generation and continuation of any finite list to small rotation.) On the root, counterpropagating zero-step inputs $`F(t - z), G(t + z)`$ generate from zero incoming $`h`$ the on-shell mode amplitude $`\frac{i}{2\omega_\lambda}\widehat{F'}(p)\widehat{G'}(l)\mathrm{pr}_\lambda S`$ at $`p = (\omega + k)/2`$, $`l = (\omega - k)/2`$, $`4 p l = \lambda`$ with arbitrarily small positive or negative group velocity; using two narrow bands per leg excites two distinct gaps simultaneously without accidental cross-hits (whereas one narrow carrier pair fixes a single $`(\omega, k)`$). For any **pre-selected finite list** of isolated accessible root groups, analytic contour projection of the comoving elliptic pencil $`H_a + k^2 B_a - i\omega G_a - \omega^2 M_a`$ preserves accessibility (and group-velocity sign) of at least one genuine branch in each listed group at sufficiently small $`(\beta, a)`$ (not uniform over infinitely many groups at fixed $`a`$; generated field amplitude is $`O(\varepsilon^2)`$, work $`O(\varepsilon^4)`$, without determining the sign of $`D_Q`$).*

**Theorem 3.2 (Window Momentum-Energy Identity, Conformal Negative Charge, Two-Run Front Accounting, and Integrable Real Three-Wave Spectral Transfer).**
*Consider axial moving-window budgets on the rotating square column (part 1) and the real three-wave resonant envelope system (parts 2–3):*
1. *(Exact window momentum-energy identity, conformal $`A_2`$ charge, and two-run subtraction.) For any simple axial branch away from $`v = \pm u`$ ($`v = \omega_k`$, $`q = -\omega_a`$ at fixed $`k`$, lattice, and $`\alpha`$ with full normal relaxation, $`j = (k - \omega v)/a`$, $`q_0 = \langle e \cdot (N \times \Pi)\rangle_{\mathrm{bg}}`$, $`\chi = \partial_a q_0`$, $`u^2 = q_0/(a\chi)`$), slow-phase window accounting yields per unit wave action*

```math
L = \frac{v q - j}{\chi(v^2 - u^2)}, \qquad D_Q = q - \chi v L = \frac{v j - u^2 q}{v^2 - u^2}, \qquad W = \omega, \qquad E = \omega + a D_Q, \qquad P_z = k - q_0 L \equiv v E,
```

   *holding identically even when $`j \neq v q`$. On an even isolated gapped branch $`\omega(k) = m(a) + \frac{1}{2}\eta k^2 + O(k^4)`$, $`D_Q = -m_a + O(k^2)`$ and $`\left.\frac{d P_z}{d v}\right|_{v=0} = m - a m_a`$ (distinct from $`1/\eta`$; for the global tilt $`m = \lvert a\rvert`$, $`m - a m_a = 0`$). For the conformal $`A_2`$ mode of Theorem 2.1(1), $`m^2 = (\beta B + a^2 C)/I + O((\beta + a^2)^2)`$ ($`B, C, I > 0`$) gives $`D_Q < 0`$ and $`m - a m_a > 0`$ for $`a > 0`$ at small $`k`$ (though dark at $`k = 0`$). Subtracting two single-leg runs under isolated resonant action shifts $`\Delta I_i`$ ($`\sum\omega_i\Delta I_i = \sum k_i\Delta I_i = 0`$, no net slope jump or other channels) gives free phase-front charges and right half-line excess*

```math
C_\pm = -\frac{1}{2}\sum_i (D_{Q, i} \mp \chi u L_i)\Delta I_i, \qquad \Delta Q_R = \frac{1}{2}\sum_i \mathrm{sgn}(v_i)\frac{j_i + \mathrm{sgn}(v_i) u q_i}{v_i + \mathrm{sgn}(v_i) u}\Delta I_i,
```

   *for $`v_i \neq 0`$, regular as $`v_i \to \pm u`$ from the same side; simultaneously eliminating $`C_+ = C_- = 0`$ across two processes requires a vanishing $`2 \times 2`$ determinant (verified nonvanishing on exact rationals in Table 4).*
2. *(Zero-curvature Lax pair, exact spectral transfer, sine law, and trace formula.) For the real three-wave resonant system in the slow-wave frame,*

```math
R_t + u R_x = -g L B, \qquad L_t - v L_x = -g R B, \qquad B_t = g R L \qquad (u, v, g > 0),
```

   *let $`h = u + v`$, $`r = g/\sqrt{u h}`$, $`l = g/\sqrt{v h}`$, $`b = g/\sqrt{u v}`$, $`D = \mathrm{diag}(v/h, 0, -u/h)`$, $`F = \mathrm{diag}(-u v/h, 0, -u v/h)`$, and skew-symmetric $`A`$ with $`A_{12} = r R, A_{23} = l L, A_{13} = -b B`$ (and $`C`$ multiplying these entries by $`-u, v, 0`$). Compatibility $`A_t - C_x = [C, A]`$, $`[F, A] + [C, D] = 0`$ holds identically for every $`\xi \in \mathbb{R}`$, so the stripped transfer matrix $`S(\xi)`$ of $`Y_x = (A + i\xi D) Y`$ obeys $`S_t = i\xi[F, S]`$, keeping $`S_{31}(\xi)`$ strictly invariant in modulus and phase. Under $`L^1`$ asymptotic scattering from zero incoming $`B`$ ($`R_{\mathrm{in}}`$ left of $`L_{\mathrm{in}}`$), letting $`\mathcal{B}(f, \nu)`$ denote the $`(2, 1)`$ transfer entry of $`y' = \bigl(\begin{smallmatrix}0 & f e^{-i\nu x} \\ -f e^{i\nu x} & 0\end{smallmatrix}\bigr) y`$, we obtain for all $`\xi \in \mathbb{R}`$*

```math
\mathcal{B}(-b B_{\mathrm{out}}, \xi) = \mathcal{B}\bigl(l L_{\mathrm{in}}, \xi u/h\bigr)\,\mathcal{B}\bigl(r R_{\mathrm{in}}, \xi v/h\bigr), \qquad \sin\!\left(b\int B_{\mathrm{out}}\right) = \sin\!\left(r\int R_{\mathrm{in}}\right)\sin\!\left(l\int L_{\mathrm{in}}\right),
```

   *and, setting $`P(\xi) = \lvert\mathcal{B}(l L_{\mathrm{in}}, \xi u/h)\,\mathcal{B}(r R_{\mathrm{in}}, \xi v/h)\rvert^2`$, via Poisson-kernel / subharmonic analysis of $`a(\xi) = S_{11}(\xi)`$ in the lower half-plane ($`-Y\log\lvert a(-i Y)\rvert \to \lVert b B_{\mathrm{out}}\rVert_2^2`$ as $`Y \to +\infty`$):*

```math
\int_{\mathbb{R}} B_{\mathrm{out}}^2\,dx \ge -\frac{1}{2\pi b^2}\int_{\mathbb{R}} \log\bigl(1 - P(\xi)\bigr)\,d\xi, \qquad \text{with exact equality whenever }\cosh\lVert b B_{\mathrm{out}}\rVert_1 < 2.
```

3. *(Compact-support no-zero theorem vs. transparent $`\mathrm{sech}`$ exact zero-output counterexample.) If $`R_{\mathrm{in}}, L_{\mathrm{in}} \in L^2`$ are non-trivial and **compactly supported** with $`L^1`$ scattering, all transfer entries are entire functions of exponential type; vanishing of $`\mathcal{B}(f, \cdot)`$ on $`\mathbb{R}`$ forces $`a`$ and $`1/a`$ entire of exponential type, making $`\log\lvert a\rvert`$ affine and hence identically zero, forcing $`f = 0`$. Consequently, two non-trivial compact real inputs ALWAYS yield $`\int B_{\mathrm{out}}^2\,dx > 0`$ — even when $`\int R_{\mathrm{in}} = 0`$ and sufficiently small amplitude (e.g., $`R_{\mathrm{in}} = \delta\psi'`$, $`L_{\mathrm{in}} = \delta\rho`$ with sufficiently small $`\delta \neq 0`$ so $`\lVert b B_{\mathrm{out}}\rVert_1 < \pi`$, selecting the principal branch $`0 \in \pi\mathbb{Z}`$) force $`\int B_{\mathrm{out}} = 0`$ identically! Conversely, for any fixed rapidly decaying $`R_{\mathrm{in}}`$ of arbitrarily large characteristic norm $`M`$ and sufficiently weak $`L_{\mathrm{in}}`$, Duhamel iteration along alternating characteristics (bounded by $`(h/u)(g M/u)^n\lVert L_{\mathrm{in}}\rVert/n!`$) proves global $`L^1 \cap L^2`$ scattering with $`\lVert B_{\mathrm{out}}\rVert_1 = O(\lVert L_{\mathrm{in}}\rVert)`$. Taking $`r R_{\mathrm{in}}(x) = \mathrm{sech}\,x`$ paired with a sufficiently weak non-trivial partner $`L_{\mathrm{in}}`$ (ensuring $`\cosh\lVert b B_{\mathrm{out}}\rVert_1 < 2`$ so exact equality holds in the trace formula), the explicit column $`y_1 = c(\tanh x - i\nu)`$, $`y_2 = c\,\mathrm{sech}\,x\,e^{i\nu x}`$ ($`c = -1/(1 + i\nu)`$) makes $`\mathcal{B}(r R_{\mathrm{in}}, \nu) \equiv 0`$ for every $`\nu \in \mathbb{R}`$, giving **exact $`B_{\mathrm{out}} \equiv 0`$** despite nonzero transient $`B(x, t)`$ (destroyed immediately by cutting arbitrarily distant tails or detuning the amplitude; valid inside the envelope system, NOT asserted for infinite-time full $`S^2`$).*

### Tier II — Primary-Verified Data Tables (Package 235)

#### Table 3. Package 235: Root Cubic-Source Spectral Moments and First-Gap Upper Bound (`weights.json`, $`N = 64, 128, 256`$, `scalar` vs. `theta`)

| Grid $`N`$ | Method | Degree | Direct Norm $`\sum b_\lambda`$ | Via-Area Formula | Inverse Moment $`\sum b_\lambda/\lambda`$ | Upper Bound $`\omega_{\mathrm{cap}}`$ | Max Local Error |
|---|---|---|---|---|---|---|---|
| `64` | `scalar` | `2` | `16.747546456` | `16.749629418` | `0.927686629923` | `4.248884708` | `1.364e-12` |
| `64` | `theta` | `2` | `16.751108378` | `16.749629624` | `0.927686616482` | `4.249336548` | `7.517e-10` |
| `128` | `scalar` | `2` | `16.749629534` | `16.749629539` | `0.927686622062` | `4.249148958` | `1.364e-12` |
| `128` | `theta` | `2` | `16.749629542` | `16.749629539` | `0.927686622062` | `4.249148959` | `6.894e-10` |
| `256` | `scalar` | `2` | `16.749629539` | `16.749629539` | `0.927686622062` | `4.249148959` | `2.728e-12` |
| `256` | `theta` | `2` | `16.749629539` | `16.749629539` | `0.927686622062` | `4.249148959` | `4.828e-09` |

*(Note: at $`N = 256`$, both independent methods agree to 12 significant digits on $`\sum b_\lambda = 16.7496295386`$, $`\sum b_\lambda/\lambda = 0.927686622062`$, and numerical quadrature evaluation $`\omega_{\mathrm{cap}} \approx 4.249148959`$ — outward-rounded to `4.24915`; the rigorously proved analytical bound is $`\omega_{\mathrm{first}} < 4.74`$.)*

#### Table 4. Package 235: Exact Rational Window Bookkeeping and Subtracted Front Balances (`account.json`, $`a = 1/2, \chi = 2, u = 3/4, q_0 = 9/16`$, $`\det = 324066689/348480000`$)

| Event / Leg | $`k`$ | $`\omega`$ | $`v`$ | $`q`$ | $`j`$ | $`L`$ | $`D_Q`$ | $`E`$ | $`P_z = v E`$ (and Fronts / $`\Delta Q_R`$) |
|---|---|---|---|---|---|---|---|---|---|
| Ev 1 in-R | `7/6` | `21/20` | `9/10` | `7/48` | `133/300` | `-749/1188` | `1127/880` | `595/352` | `1071/704` |
| Ev 1 in-L | `-1` | `9/10` | `-9/10` | `1/8` | `-19/50` | `107/198` | `483/440` | `255/176` | `-459/352` |
| Ev 1 out | `1/6` | `39/20` | `1/12` | `1/3` | `1/120` | `-7/400` | `269/800` | `3389/1600` | `3389/19200` |
| **Ev 1 Δ** | `0` | `0` | `1/12` | `1/16` | `-11/200` | `8621/118800` | `-17971/8800` | `-17971/17600` | `-8621/211200` ($`C_+ = 4259/3960`$, $`C_- = 76559/79200`$, $`\Delta Q_R = 10381/79200`$) |
| Ev 2 in-R | `3/4` | `27/40` | `9/10` | `3/32` | `57/200` | `-107/264` | `1449/1760` | `765/704` | `1377/1408` |
| Ev 2 in-L | `-1` | `9/10` | `-9/10` | `1/8` | `-19/50` | `107/198` | `483/440` | `255/176` | `-459/352` |
| Ev 2 out | `-1/4` | `63/40` | `-1/12` | `-1/3` | `-19/80` | `-191/800` | `-597/1600` | `4443/3200` | `-1481/12800` |
| **Ev 2 Δ** | `0` | `0` | `-1/12` | `-53/96` | `-57/400` | `-29609/79200` | `-40377/17600` | `-40377/35200` | `29609/140800` ($`C_+ = 45761/52800`$, $`C_- = 7537/5280`$, $`\Delta Q_R = 2291/52800`$) |

---

<a id="p236"></a>
## 4. Multi-Channel Shared Internal Modes, Sharp $`\pi/2`$ Threshold, Critical $`I^{1/3}`$ Scaling, Fixed-Delay Escape, and Two-Polarization Transparency (Package 236)

### Tier I — Exact Continuum Results

**Theorem 4.1 (Multi-Channel Global Scattering Without Smallness, Maximal-Coupling $`\pi/2`$ Threshold, Optimal $`I^{1/3}`$ Critical Scaling, Exact Supercritical Decay, and Slow-Phase Window Budgets).**
*Consider the leading multi-pair resonant envelope system for $`n`$ distinct counterpropagating fast pairs straddling a single shared slow mode $`B`$ ($`x = \varepsilon(z - v_B t_{\mathrm{lab}})`$, $`t = \varepsilon t_{\mathrm{lab}}`$, $`u_i = v_{R i} - v_B > 0`$, $`v_i = v_B - v_{L i} > 0`$, $`g_i > 0`$, distinct fast legs per pair; all time-asymptotic results below hold strictly inside this envelope system without permuting $`t \to \infty`$ and $`\varepsilon \to 0`$ in full $`S^2`$):*

```math
(\partial_t + u_i\partial_x) R_i = -g_i B\bar L_i, \qquad (\partial_t - v_i\partial_x) L_i = -g_i B\bar R_i, \qquad B_t = \sum_{i=1}^n g_i R_i L_i.
```

1. *(Two local balances, unconditional global existence, and strong $`L^2`$ scattering.) Let $`r = \sum\lvert R_i\rvert^2`$, $`l = \sum\lvert L_i\rvert^2`$, $`m = \lvert B\rvert^2`$, $`f = \sum u_i\lvert R_i\rvert^2`$, $`h = \sum v_i\lvert L_i\rvert^2`$, and $`b = \max_i g_i/\sqrt{u_i v_i}`$ (the **maximum** over channels, NOT the sum). Then identically*

```math
(r + m)_t + f_x = 0, \qquad (l + m)_t - h_x = 0, \qquad \int_0^T \lvert B_t(x, t)\rvert\,dt \le b X(x) Y(x),
```

   *where $`X^2 = \int_0^T f\,dt \le \int_{-\infty}^x (r_0 + m_0)`$ and $`Y^2 = \int_0^T h\,dt \le \int_x^{+\infty} (l_0 + m_0)`$. For any smooth rapidly decaying initial data of arbitrary amplitude, $`\lvert B(x, t)\rvert \le H(x) = \lvert B_0(x)\rvert + b\bigl(\int_{-\infty}^x(r_0 + m_0)\int_x^\infty(l_0 + m_0)\bigr)^{1/2}`$ yields global smooth existence, pointwise and strong $`L^1 \cap L^2`$ convergence $`B(t) \to B_\infty`$, and — via Minkowski's inequality along characteristics — strong $`L^2`$ scattering of every fast wave $`R_i, L_i`$ in its characteristic frame (leaving $`\int\lvert B_\infty\rvert^2`$ in any sub-ballistic window $`d(t) \to \infty, d(t)/t \to 0`$, without requiring $`L^1`$ fast-wave scattering).*
2. *(Sharp $`\pi/2`$ action-loss bound and optimal $`I^{1/3}`$ critical scaling.) Let $`I_R = \int r_0`$, $`I_L = \int l_0`$, $`I = I_R + I_L`$, $`M = \int\lvert B_0\rvert^2`$, $`D_T = \int(\lvert B_0\rvert^2 - \lvert B(T)\rvert^2)`$, and $`Z = I + D_T`$. Whenever $`D_T > 0`$, differentiating $`\phi = \arcsin\sqrt{(A + \eta)/(Z + 2\eta)}`$ ($`A = I_R + \int_{-\infty}^x S`$, $`C = I_L + \int_x^\infty S`$, $`A + C = Z`$) and letting $`\eta \downarrow 0`$ gives uniformly for all $`T \ge 0`$ and all channel counts*

```math
\frac{\pi}{2} - \arcsin\sqrt{\frac{I_R}{Z}} - \arcsin\sqrt{\frac{I_L}{Z}} \le b\lVert B_0\rVert_1 - \frac{D_T^2}{4 M Z}, \qquad \lVert B(T) - B_0\rVert_2^2 \le -D_T + b\lVert B_0\rVert_1 Z.
```

   *Consequently: (i) for $`K = b\lVert B_0\rVert_1 < \pi/2`$, $`Z = O(I)`$ uniformly in time (for a fixed subthreshold profile $`B_*`$, small $`L^2`$ perturbations $`B_0 \to B_*`$ without $`L^1`$ control still retain $`L^2`$ continuity $`B(T) \to B_*`$ uniformly in time as $`I \to 0`$, without claiming the quantitative $`O(I)`$ rate); (ii) at criticality $`K = \pi/2`$, $`Z = O(I + (M^2 I)^{1/3})`$; and (iii) the exponent $`1/3`$ is **optimal** among free-length weak inputs: in the single-pair rescaled variables $`(U, V, P)`$ of part 3 below, for any smooth constant-phase critical profile $`P_0 = b B_0 \ge 0`$ compactly supported in $`(-L, L)`$ with $`\int P_0 = \pi/2`$ and any smooth non-zero $`0 \le f \le 1`$ compactly supported in $`(0, 1)`$, launching a single-sided free-line incoming pulse $`U(x, 0) = \eta f((-L - x)/(u T))`$ ($`V = 0`$, $`T = c_0\eta^{-1/2}`$, $`c_0 > 0`$ small) satisfies $`\sup\lvert(U, V)\rvert \le C_1\eta(1 + T)`$, $`\sup\lvert P - P_0\rvert \le C_2\eta^2(1 + T)^3`$, and produces left-boundary reflected flux $`\int_0^T V(-L, t)^2\,dt \gtrsim \eta^2 T^3`$, yielding final action loss $`D_\infty \gtrsim \eta^2 T^3 - I \gtrsim I^{1/3}`$ (while $`D_\infty \to 0`$ as $`I \to 0`$; note that sign-changing layers can have large $`K`$ yet zero net rotation angle).*
3. *(Exact supercritical single-pair decay and coupled slow-phase budgets.) For one active real pair in rescaled variables $`w = 2 u v/(u + v)`$, $`c = (u - v)/(u + v)`$, $`\tau = w t + c x`$, $`P = b_i B`$, $`U = b_i\sqrt{u/w} R`$, $`V = -b_i\sqrt{v/w} L`$ ($`U_\tau + U_x = P V, V_\tau - V_x = P U, P_\tau = -U V`$), every smooth compact $`P_* \ge 0`$ with $`\int P_* > \pi/2`$ admits a unique simple root $`\gamma > 0`$ of $`\theta' = P_- - \gamma\sin 2\theta`$, $`\theta(-L) = 0, \theta(L) = \pi/2`$, $`(\log\rho)' = \gamma\cos 2\theta`$, and exact decay solutions ($`Y = \gamma\tau + \log(\delta\rho)`$)*

```math
U = \sqrt{2}\,\gamma\sin\theta\,\mathrm{sech}\,Y, \qquad V = \sqrt{2}\,\gamma\cos\theta\,\mathrm{sech}\,Y, \qquad P = \theta' - \gamma\sin 2\theta\tanh Y, \qquad \int(P_- + P_+) = \pi, \qquad \int(P_-^2 - P_+^2) = 4\gamma.
```

   *Adjusting $`P_- = P_* + O(\delta^2)`$ by the implicit function theorem preserves $`b_i B(0, x) = P_*(x)`$ **exactly** with smooth compactly truncated fast seeds of arbitrarily small action yet finite loss $`D_\infty \to 4\gamma_*/b_i^2 > 0`$ in logarithmic delay $`\log(1/\delta)/(\gamma w) + O(1)`$. On the full line, $`P_\mp = (\frac{1}{2} \pm \gamma)\,\mathrm{sech}\,x`$ is exact (complete evacuation at $`\gamma = 1/2`$, sign flip for $`\gamma > 1/2`$), and scaling $`(x, t) \mapsto (\lambda x, \lambda t)`$ with amplitude $`\lambda`$ preserves $`K`$ while scaling action by $`\lambda`$, ruling out discrete action selection. Coupled with the slow axial phase equation $`\partial_t(\chi\theta_t + \sum q n) + \partial_z(-\chi c_s^2\theta_z + \sum j n) = 0`$ (where $`c_s`$ denotes the slow axial phase speed, distinct from $`c = (u - v)/(u + v)`$ above), integrable sources $`s_i = 2 g_i\Re(\bar B R_i L_i)`$ preserve exact free-front charges $`C_\pm = -\frac{1}{2}\sum_\nu (D_{Q, \nu} \mp \chi c_s L_\nu)\Delta I_\nu`$ and expanding-window charge $`D_{Q, B}\lVert B_\infty\rVert_2^2`$ (invisible to an axial probe if $`D_{Q, B} = 0`$; flipping $`B \mapsto -B`$ does NOT reverse this charge).*

**Theorem 4.2 (Multi-Polarization Lax Pair, Compact Two-Polarization Transparency, Fixed-Shift Discrete-Exceptional Instability, Logarithmic Escape Time, and Subthreshold Side-Channel Attribution).**
*Within the real multi-pair envelope system of Theorem 4.1:*
1. *(Multi-polarization Lax pair and compact-support exact two-polarization transparency.) When $`n`$ real pairs share identical $`(u, v, g)`$, the $`(n+2) \times (n+2)`$ skew-symmetric Lax pair with blocks $`A_{1 M} = r' R^{\mathsf{T}}`$, $`A_{M f} = l' L`$, $`A_{1 f} = -b B`$, $`A_{M M} = 0`$, $`D = \mathrm{diag}(v/h, 0_n, -u/h)`$, $`F = \mathrm{diag}(-u v/h, 0_n, -u v/h)`$ is exact (whereas distinct speeds generate a nonzero $`M M`$ commutator defect, verified `46/125` in Table 6), giving unconditionally from compact separated data ($`B_0 = 0`$, $`R`$ left of $`L`$) the exact transfer identity*

```math
S_{f 1}^{B_\infty}(\xi) = \sum_{j=1}^n S_{f j}^L(\xi) S_{j 1}^R(\xi), \qquad B_\infty \equiv 0 \iff S_{f 1}^{B_\infty}(\xi) \equiv 0 \quad (\forall\xi \in \mathbb{R}).
```

   *In rescaled variables $`y = v x/h, p_R(y) = r' R(x) h/v`$ (and $`y = u x/h, p_L(y) = l' L(x) h/u`$), the transfer vector is the Fourier transform of an analytic real density $`\mathcal{N}(p) = -p + O(\lVert p\rVert_1^3)`$ on $`L^1`$ that preserves support intervals and smoothness and is locally invertible near zero. For $`n = 2`$ polarizations, choosing $`\mathcal{N}_R(y) = p_0(y)`$ and $`\mathcal{N}_L(y) = J p_0(y - d)`$ ($`J = \bigl(\begin{smallmatrix}0 & -1 \\ 1 & 0\end{smallmatrix}\bigr)`$, $`p_0`$ small, smooth, compactly supported with two disjoint bumps spanning $`\mathbb{R}^2`$, $`d`$ large) forces $`S_{f 1}^{B_\infty}(\xi) \equiv 0`$ by skew-symmetry — proving **exact $`B_\infty \equiv 0`$** from smooth compact non-trivial inputs despite strict transient excitation $`B \not\equiv 0`$ during overlap!*
2. *(Unrestarted late-arrival and fixed-shift discrete-exceptional instability, and two-sided logarithmic escape time.) Let smooth rapidly decaying real Cauchy data produce the unperturbed limit $`F = B_\infty^0`$ with an initially absent channel $`i`$ satisfying $`b_i\lvert\int F\rvert > \pi/2`$ (achievable from zero initial $`B`$ whenever a stronger empty channel has $`b_2 > b_1`$ and the primary pair has angles near $`\pi/2`$). Adding a single-leg Gaussian seed $`\delta\exp(-(x - d)^2/2)`$ to channel $`i`$ at $`t = 0`$ (leaving all other initial data fixed; arbitrary fixed delay $`d`$):*
   - *(Supercritical discrete-exceptional instability)* For every fixed $`d \in \mathbb{R}`$ outside an at most discrete exceptional set,

```math
\limsup_{\delta \to 0,\ \delta \neq 0} \lVert B_\infty^\delta\rVert_2^2 < \lVert F\rVert_2^2,
```

*proved by upper semicontinuity of $`\lVert B_\infty\rVert_2^2`$ via the signed-flux balance $`\int_T^\infty(f + h)(x, t)\,dt = \int r_{\mathrm{out}} - \int_x^\infty(r - l)(y, T)\,dy`$, uniform late convergence $`B^\delta(t) \to F`$ under the negated hypothesis, compactness of the frozen unit-step propagator minus free shift (yielding an isolated outer spectral radius $`r > 1`$), an invariant-cone graph functional $`\psi_0`$ satisfying $`S^* J_0 S = J_0`$ ($`J_0 = \mathrm{diag}(1, -1)`$) which forces both components of $`\psi_0`$ to be nonzero, and entire analyticity of its Gaussian pairing in $`d`$ (for a fixed $`d`$, membership in the discrete exceptional set is not decided by this abstract theorem alone). Conversely, if $`b\lVert F\rVert_1 \le \pi/2`$, then $`\lVert B_\infty^\delta\rVert_2^2 \to \lVert F\rVert_2^2`$ continuously.*
   - *(Two-sided logarithmic escape time)* For every non-exceptional fixed shift $`d`$, there exist $`\eta > 0`$ and $`T_0`$ such that the first time $`t > T_0`$ reaching $`\lVert B^\delta(t) - F\rVert_\infty = \eta`$ obeys two-sided logarithmic bounds $`c_1\log(1/\lvert\delta\rvert) \le t_{\mathrm{exit}} \le c_2\log(1/\lvert\delta\rvert)`$ (upper bound from cone expansion; lower bound from uniform short-interval characteristic Lipschitz growth), and by $`t_{\mathrm{exit}}`$ at least $`\eta/b`$ of integrated flux $`f + h`$ has already crossed a compact interior section, giving a strictly positive lower bound on the final $`R`$-action increment before full asymptotic separation.
3. *(Uniform single-pair Gaussian $`L^1`$ bound and subthreshold side-channel attribution.) For a single primary Gaussian pair $`R_0 = e^{-(x + u T)^2/2}, L_0 = e^{-(x - v T)^2/2}, B_0 = 0`$ ($`b_0 = g/\sqrt{u v}`$), integrating the two characteristic balances before and after $`T`$ yields uniformly in $`T \ge 0`$*

```math
b_0\lVert F\rVert_1 \le U = b_0^2\pi\left(1 + \sqrt{1 + b_0^2\pi/2}\right).
```

   *Whenever the primary channel itself is subthreshold ($`b_0\lVert F\rVert_1 \le \pi/2`$) yet a strict asymptotic action drop occurs in the presence of stronger added channels, the total outgoing action carried by the **added** channels is strictly bounded away from zero (since vanishing side-channel outgoing action would make their uniform contribution to $`B_t`$ and $`m_t`$ vanish, triggering a regularized angle contradiction against the subthreshold primary bound).*

### Tier II — Primary-Verified Data Tables (Package 236)

#### Table 5. Package 236: Complex-Step PDE Verification of Exact Decay Family and Independent RK4 Shooting / Quadrature Recovery (`shape.json`, $`b = 1`$, $`N = 128, 256, 512`$)

| Mode / Grid (`packet_236/raw/shape.json`) | Speeds $`(u, v)`$ | Rate $`\gamma`$ (Recovered Root) | Max Residual or Bracket Endpoints | Pre / Post Areas $`\int P_\mp`$ | Pre / Post Masses $`\int P_\mp^2`$ | Mass Loss (Exact $`4\gamma`$) |
|---|---|---|---|---|---|---|
| `substitution` | $`(1, 1)`$ | `0.25` | `1.3878e-17` | — | — | — |
| `substitution` | $`(1, 1)`$ | `0.5` | `5.5511e-17` | — | — | — |
| `substitution` | $`(1, 1)`$ | `1.0` | `3.3307e-16` | — | — | — |
| `substitution` | $`(2, 1)`$ | `0.25` | `1.1102e-16` | — | — | — |
| `substitution` | $`(2, 1)`$ | `0.5` | `1.1102e-16` | — | — | — |
| `substitution` | $`(2, 1)`$ | `1.0` | `4.4409e-16` | — | — | — |
| `shots` ($`N = 128`$) | $`(1, 1)`$ | `0.25` (`0.2500004716`) | `[0.172309330, -0.130510145]` | `2.3561944901`, `0.7853946111` | `1.1249999999`, `0.1249990735` | `1.0000009263` (exact `1`) |
| `shots` ($`N = 128`$) | $`(1, 1)`$ | `0.5` (`0.5000014470`) | `[0.141898515, -0.110655706]` | `3.1415926534`, `-1.789421181e-05` | `1.9999999997`, `4.455000883e-11` | `1.9999999997` (exact `2`) |
| `shots` ($`N = 128`$) | $`(1, 1)`$ | `1.0` (`1.0000054602`) | `[0.110077712, -0.088213099]` | `4.7123889801`, `-1.570931299` | `4.4999999994`, `0.5000557486` | `3.9999442508` (exact `4`) |
| `shots` ($`N = 256`$) | $`(1, 1)`$ | `0.25` (`0.2500000295`) | `[0.172308886, -0.130510703]` | `2.3561944901`, `0.7853979404` | `1.1250000000`, `0.1249999417` | `1.0000000583` (exact `1`) |
| `shots` ($`N = 256`$) | $`(1, 1)`$ | `0.5` (`0.5000000910`) | `[0.141897147, -0.110657127]` | `3.1415926534`, `-1.113493314e-06` | `2.0000000000`, `1.729412221e-13` | `2.0000000000` (exact `2`) |
| `shots` ($`N = 256`$) | $`(1, 1)`$ | `1.0` (`1.0000003376`) | `[0.110073613, -0.088217131]` | `4.7123889802`, `-1.570804398` | `4.5000000000`, `0.5000033604` | `3.9999966396` (exact `4`) |
| `shots` ($`N = 512`$) | $`(1, 1)`$ | `0.25` (`0.2500000018`) | `[0.172308859, -0.130510738]` | `2.3561944901`, `0.7853981495` | `1.1250000000`, `0.1249999963` | `1.0000000037` (exact `1`) |
| `shots` ($`N = 512`$) | $`(1, 1)`$ | `0.5` (`0.5000000057`) | `[0.141897060, -0.110657215]` | `3.1415926534`, `-6.923563937e-08` | `2.0000000000`, `6.722609073e-16` | `2.0000000000` (exact `2`) |
| `shots` ($`N = 512`$) | $`(1, 1)`$ | `1.0` (`1.0000000209`) | `[0.110073352, -0.088217373]` | `4.7123889802`, `-1.570796819` | `4.5000000000`, `0.500000206` | `3.9999997940` (exact `4`) |

#### Table 6. Package 236: Multi-Pair Rational Conservation & Lax Commutator Defect, Two-Layer Phase-Flip Transfer, and Outward-Rounded Upper Bounds $`D_{\max}(K, I)`$ at $`M = 1`$ (`identities.json`)

| Test Block (`packet_236/raw/identities.json`) | Parameter (`unequal` / $`K`$) | Input / Flag (`Bsource` / `flip` / $`I`$) | Defect / $`\cos\theta`$ / Outward Bound $`D_{\max}`$ | Source / $`\sin\theta`$ / Exact JSON Reference |
|---|---|---|---|---|
| `local` (equal) | `unequal = False` | `Bsource = -39/35` | `defect[1][2] = 0` | `src = 12/5, -9/7` |
| `local` (unequal) | `unequal = True` | `Bsource = -39/35` | `defect[1][2] = 46/125` | `src = 12/5, -9/7` |
| `layer` (constant) | $`K = 0.7853981634`$ | `flip = False` | $`\cos\theta = 0.7071067812`$ | $`\sin\theta = 0.7071067812`$ |
| `layer` (flipped) | $`K = 0.7853981634`$ | `flip = True` | $`\cos\theta = 1`$ | $`\sin\theta = 0`$ |
| `layer` (constant) | $`K = 1.5707963268`$ | `flip = False` | $`\cos\theta = 2.220446049e-16`$ | $`\sin\theta = 1`$ |
| `layer` (flipped) | $`K = 1.5707963268`$ | `flip = True` | $`\cos\theta = 1`$ | $`\sin\theta = 0`$ |
| `layer` (constant) | $`K = 2.3561944902`$ | `flip = False` | $`\cos\theta = -0.7071067812`$ | $`\sin\theta = 0.7071067812`$ |
| `layer` (flipped) | $`K = 2.3561944902`$ | `flip = True` | $`\cos\theta = 1`$ | $`\sin\theta = 0`$ |
| `bounds` ($`M = 1`$) | $`K = 0.7853981634`$ | $`I = 1e-03`$ | $`D_{\max} \le 0.006969050871`$ | exact JSON `0.00696905087` |
| `bounds` ($`M = 1`$) | $`K = 0.7853981634`$ | $`I = 1e-06`$ | $`D_{\max} \le 6.999968806e-06`$ | exact JSON `6.999968806e-06` |
| `bounds` ($`M = 1`$) | $`K = 0.7853981634`$ | $`I = 1e-09`$ | $`D_{\max} \le 6.999999969e-09`$ | exact JSON `6.999999969e-09` |
| `bounds` ($`M = 1`$) | $`K = 1.5707963268`$ | $`I = 1e-03`$ | $`D_{\max} \le 0.4293386961`$ | exact JSON `0.4293386961` |
| `bounds` ($`M = 1`$) | $`K = 1.5707963268`$ | $`I = 1e-06`$ | $`D_{\max} \le 0.04290092128`$ | exact JSON `0.04290092127` |
| `bounds` ($`M = 1`$) | $`K = 1.5707963268`$ | $`I = 1e-09`$ | $`D_{\max} \le 0.004290059128`$ | exact JSON `0.004290059128` |
| `bounds` ($`M = 1`$) | $`K = 2.3561944902`$ | $`I = 1e-03`$ | $`D_{\max} \le 1.0`$ | exact JSON `1` |
| `bounds` ($`M = 1`$) | $`K = 2.3561944902`$ | $`I = 1e-06`$ | $`D_{\max} \le 1.0`$ | exact JSON `1` |
| `bounds` ($`M = 1`$) | $`K = 2.3561944902`$ | $`I = 1e-09`$ | $`D_{\max} \le 1.0`$ | exact JSON `1` |

*(Note: all `bounds` inequalities $`D_{\max} \le \dots`$ are strictly outward-rounded upward (`ceil`) relative to the unrounded JSON floats; at $`K = \pi/4 < \pi/2`$, $`D_{\max} = O(I)`$, at $`K = \pi/2`$, $`D_{\max} = O(I^{1/3})`$, and at $`K = 3\pi/4 > \pi/2`$, the weakened bound saturates at `1.0`.)*

---

<a id="p237"></a>
## 5. Hidden-Parity Transverse Rotations, Orbitally Stable Frame Pulses, Quartic Exchange Threshold, Harmonic Closure, Long-Cover Instability, and Two-Mode Envelope Index (Package 237)

### Tier I — Exact Continuum Results

**Theorem 5.1 (Half-Shift & Inversion Parity Rules, Three-Axis Conformal Gap, Leading $`SO(3)`$ Frame Dynamics, Orbitally Stable Homoclinic Pulse Family, Analytical Positivity of Rectangular Strain $`C > 0`$, Third-Harmonic Closure, and Long-Cover Instability).**
*Consider the unmodified determinantal $`S^2`$ action on $`T^2_1 \times \mathbb{R}_z`$ around $`N = R_e(a t) m_{\beta, a}(x)`$ ($`e = Y`$), releasing the odd sector of the diagonal half-shift involution $`h`$ (half-shift in both transverse coordinates paired with $`R_e(\pi)`$) in the sequential limit first small fixed $`\beta > 0`$ and then $`a \to 0`$ with $`\partial_t, \partial_z = O(\lvert a\rvert)`$:*
1. *(Exact parity selection rules and all-three-axis conformal gap.) The time-independent comoving symmetry $`h`$ assigns parity $`+1`$ to the two translations $`U`$ and axial charge $`q_e`$, and parity $`-1`$ to transverse target rotations and transverse vector charges; consequently, any $`h`$-even initial slice stays $`h`$-even nonlinearly, and every cubic vertex with one transverse rotation and two translations vanishes identically (whereas two transverse rotations are $`h`$-even). Spatial inversion $`m(-x) = m(x)`$ assigns parity $`+1`$ to tilts and axial phase and $`-1`$ to translations, forbidding single-translation radiation from purely inversion-even motion to all orders (without forbidding axial phase waves). At $`\beta = a = 0`$, the three conformal directions $`c \in S^2`$ acquire Hessian $`\beta\langle j^2[20(c \cdot m_0)^2 - 4]\rangle + O(\beta^2)`$ (off-diagonals vanish by half-turns). Because $`j = C\sqrt{(1 - u^2)(1 - v^2)}`$ satisfies $`\lvert y\rvert \le j/C \le (1 + y^2)/2`$, the $`j^2`$-weighted average obeys $`1/3 \le \langle y^2\rangle_{j^2} \le 8/15`$, leaving $`\langle (c_\perp \cdot m_0)^2\rangle_{j^2} \ge 7/30 > 1/5`$ on both perpendicular axes. Thus **all three** conformal modes acquire strictly positive $`O(\beta)`$ stiffness, fixing an $`H^1`$-gap outside the five exact $`a = 0`$ zeros (two translations and three $`SO(3)`$ rotations) at fixed small $`\beta > 0`$ (setting $`\beta = 0`$ directly would erroneously lose this gap).*
2. *(Leading $`SO(3)`$ frame action and split odd precession branches.) Parametrizing $`N`$ by $`R(t, z) \in SO(3)`$, $`U(t, z)`$, and a normal slice to $`m_\beta = m_{\beta, 0}`$ ($`R^{-1} R_\mu w = \Omega_\mu \times w`$, $`n = R e`$, $`\ell_\mu = e \cdot \Omega_\mu`$) yields at quadratic order in longitudinal derivatives*

```math
L_2 = \frac{A}{2}\bigl(\lvert U_t\rvert^2 - \lvert U_z\rvert^2\bigr) + \frac{J}{2}\bigl(\lvert n_t\rvert^2 - \lvert n_z\rvert^2\bigr) + \frac{I}{2}\bigl(\ell_t^2 - \ell_z^2\bigr),
```

   *with $`A = 8\pi + O(\beta)`$, $`I = 1 - a_2 + O(\beta)`$, $`J = (1 + a_2)/2 + O(\beta)`$, $`a_2 = \langle y^2\rangle \in (0.208, 0.210)`$, and $`1 < r = I/J < 2`$ ($`r = 1.30906635608`$, $`h = r - 1 = 0.30906635608`$ at $`\beta \downarrow 0`$). Eliminating the $`O(a^2)`$ normal response yields a smooth-solution residual $`O_\beta(a^4)`$ (approximation by residual only; infinite-time shadowing is NOT asserted). Linearizing around $`\psi = \chi + \phi = a t`$ ($`a > 0`$) gives $`w_{tt} - w_{zz} - i r a w_t = 0`$ ($`w = \theta e^{i\phi}`$), whose positive comoving branches at $`k = O(a)`$ are*

```math
\omega_\mp(k) = \sqrt{k^2 + (r a/2)^2} \mp \frac{(2 - r) a}{2} + O_\beta(a^3).
```

   *At $`k = 0`$, $`\omega_+(0) = a`$ is the exact global laboratory tilt, whereas $`\omega_-(0) = (r - 1) a + O_\beta(a^3)`$ (exact $`(r - 1) a`$ in the leading reduced model $`L_2`$) is a genuine lower odd precession mode (leading laboratory precession $`\Omega = r a`$, window charge $`D_Q = -(r - 1) + O_\beta(a^2) < 0`$, leading laboratory energy $`\omega_- + a D_Q = O_\beta(a^3)`$) that cannot decay at $`k = 0`$ into two lower positive frequencies (two even modes forbidden by $`h`$; one odd plus one even lacks energy).*
3. *(Exact homoclinic frame pulse family, global work minimization, and orbital stability inside $`L_2`$.) Inside $`L_2`$ ($`a > 0, 1 < r < 2, h = r - 1`$), the continuous body-frame symmetry around $`e`$ supplies a second axial integral $`q_R = I\ell_t`$ alongside the laboratory Noether charge $`\mathbf{q} = J n \times n_t + I\ell_t n`$, with difference $`\Delta = \int(e \cdot \mathbf{q} - q_R)\,dz`$. For any trial frequency $`a \le \Omega \le r a`$ ($`\nu = \Omega - a`$, $`d = 1 - e \cdot n`$), completing squares gives*

```math
W - \nu\Delta = \int \left[\frac{J}{2}\lvert n_t - \Omega e \times n\rvert^2 + \frac{I}{2}(\ell_t - a + \Omega d)^2 + \frac{J}{2}\lvert n_z\rvert^2 + \frac{I}{2}\ell_z^2 + \frac{J}{2} U_\Omega(\theta)\right] dz, \qquad U_\Omega(\theta) = 2\Omega(r a - \Omega) d - h\Omega^2 d^2.
```

   *For every $`0 < x < 1`$, the explicit smooth homoclinic family*

```math
\Omega = \frac{r a}{1 + h x^2}, \qquad \kappa = \sqrt{h}\,\Omega x, \qquad \tan(\theta/2) = \frac{x}{\sqrt{1 - x^2}}\,\mathrm{sech}(\kappa z), \qquad \phi = \Omega t, \qquad \chi = (a - \Omega) t
```

   *solves $`L_2`$ exactly with **pointwise zero leading laboratory energy** ($`E - E_{\mathrm{bg}} \equiv 0`$, $`P_z \equiv 0`$, zero transverse charge integrals) and exact integrals ($`s = \mathrm{artanh}\,x`$)*

```math
Q_e^{\mathrm{exc}} = -4 J\sqrt{h}\,x, \qquad Q_R^{\mathrm{exc}} = -\frac{4 I s}{\sqrt{h}}, \qquad \Delta = \frac{4 J}{\sqrt{h}}(r s - h x) > 0, \qquad W = 4 J a\sqrt{h}\,x > 0.
```

   *For every smooth state returning to $`n = e`$ at $`\pm\infty`$ with $`x = \max\sin(\theta/2)`$, $`W \ge \nu(x)\Delta + S(x)`$ ($`S(x) = W(x) - \nu(x)\Delta(x)`$, $`W' = \nu\Delta'`$, $`\Delta' > 0, \nu' < 0`$) proves that the family is the **unique global minimizer of $`W`$** (modulo translation and azimuth) at every $`\Delta > 0`$ (strictly concave $`W(\Delta)`$, gap $`4 J a\sqrt{h}\,r x^3/3 + O(a x^5)`$ below linear waves) and is **orbitally stable** modulo translation and azimuth inside $`L_2`$ — specifically, $`n - e`$ is controlled in $`H^1`$ while the velocities, $`\ell_z`$, and translation derivatives are controlled in $`L^2`$, with the asymptotic phase at $`\pm\infty`$ left free (since $`L_2`$ is globally well-posed for smooth bounded-derivative maps into $`SO(3)`$). Conversely, for $`\Delta < 0`$ the infimum $`-a\Delta`$ is approached only by wide spreading tilts (no localized minimizer), and fixing only true Noether budgets $`(E, P, \mathbf{Q})`$ without $`\Delta`$ admits $`n \equiv e`$ with spread $`\ell_t`$ plus neutral displacement waves carrying the exact same totals.*
4. *(Analytical positivity of rectangular compliance $`C > 0`$, breaking of $`\Delta`$ by quartic exchange, third-harmonic closure, and long-cover instability.) Allowing axial translations $`U_1`$ ($`T = U_{1, t}^2 - U_{1, z}^2`$) deforms the root map rectangularly by $`F \sim \mathrm{diag}(e^\delta, e^{-\delta})`$ ($`\delta = -T/4 + O(T^2)`$), producing the exact quartic coupling $`-\frac{C}{8} T(\Omega_X^2 - \Omega_Z^2)`$ where $`C = \partial_\delta I_X|_0`$ (the $`(v K)^2`$ piece is isotropic in $`(X, Z)`$ by solvability of $`\mathcal{D} h = -v K`$). In the factored theta representation $`\langle X^2\rangle_\delta = \langle C_\delta^2/H_\delta^2\rangle\langle D_{-\delta}^2/H_{-\delta}^2\rangle`$ ($`0.913 < H_0, D_0 < 1.087`$, $`\lvert H_0'\rvert, \lvert D_0'\rvert < 0.544`$, $`\lvert C_0'/C_0 + \pi/2\rvert < 0.073`$), the sum of the two half-logarithmic-derivative upper bounds is strictly $`-\pi/2 + 0.073 + 0.544/0.913 + 0.49 < -0.41 < 0`$, proving **analytically without grids** that $`C > 0`$ (`0.91389316209` in Table 7). On the resonance $`p = h a + O_\beta(a^3)`$, the quartic vertex amplitude is*

```math
g = \frac{C p (r a)^2}{4 A I a} + O(\beta a^2) + O_\beta(a^4) \neq 0,
```

   *explicitly breaking conservation of $`\Delta`$ in steps of $`2`$ once translations are active (still preserving $`U \equiv 0`$ inside the exact inversion-even sector). Under quarter-period / quarter-turn symmetry in the inversion-even class, the third harmonic carries the conjugate circular character belonging to the upper branch $`\omega_+(k) \ge a + O_\beta(a^3)`$, while $`3\nu \le 3(r - 1) a = 3\frac{1 - 3 a_2}{1 + a_2} a + O(\beta a) < a`$ (since $`a_2 > 1/5`$), **closing the third harmonic** even for broad localized pulses and leaving the fourth harmonic ($`4\nu`$) as the first open radiative channel on the axial phase branch. Finally, in the sequential limit $`a^2/\beta \to 0`$, Theorem 2.1(2) gives $`K_s < 0`$, producing a real transverse shear growth rate $`\sigma > 0`$ at $`p = 2\pi/n`$ on sufficiently large transverse covers $`n`$ and generating approximate monodromy spectrum $`e^{\sigma T} > 1`$ supported in the far asymptotic background of any localized periodic continuation (without asserting destruction of the core or extrapolating outside $`a^2/\beta \to 0`$, where $`K_s > 0`$ can hold as in Theorem 2.1(2)).*

**Theorem 5.2 (Quartic Multi-Channel Positivity Floor and $`b M = \pi/2`$ Threshold, Moving-Profile Weight Bound, and Two-Mode Cubic-NLS Instability Index).**
*Consider the resonant quartic envelope system (parts 1–2) and the two-mode coupled focusing/cross-defocusing cubic-NLS reduction (part 3):*
1. *(Quartic transport positivity floor and universal action-mass threshold $`b M = \pi/2`$.) For the isolated quartic multi-channel system ($`u_i, v_i > 0, g_i \ge 0`$, real frequency shifts $`d`$, $`b = \max_i g_i/\sqrt{u_i v_i}`$)*

```math
R_{i, t} + u_i R_{i, z} = -g_i B^2\bar L_i + i d_{R i} R_i, \qquad L_{i, t} - v_i L_{i, z} = -g_i B^2\bar R_i + i d_{L i} L_i, \qquad B_t = 2\bar B\sum_{i=1}^n g_i R_i L_i + i d_B B,
```

   *the exact local conservation laws $`(r + m/2)_t + f_z = (l + m/2)_t - h_z = 0`$ and $`\lvert(\log m)_t\rvert \le 4 b\sqrt{f h}`$ ($`m = \lvert B\rvert^2 > 0`$) yield globally for all $`T \ge 0`$ ($`M = \int m_0, I = I_R + I_L, D_T = \frac{1}{2}\int(m_0 - m(T)), Z = I + D_T`$)*

```math
e^{-2 b(I + M/2)} m_0(z) \le m(T, z) \le e^{2 b(I + M/2)} m_0(z), \qquad \frac{\pi}{2} - \arcsin\sqrt{\frac{I_R}{Z}} - \arcsin\sqrt{\frac{I_L}{Z}} \le b(M - D_T) \quad (D_T > 0).
```

   *Thus no finite fast input can completely evacuate $`m_0 > 0`$ (and $`m_0 = 0`$ stays zero), for regular local polynomial frequency shifts $`d`$ (e.g., linear in the intensities) smooth rapidly decaying data extend globally with pointwise/$`L^1`$ convergence of $`m`$ (without requiring phase convergence of $`B`$) and strong $`L^2`$ fast-wave scattering in each characteristic frame after removing the phase shifts $`d`$ along characteristics, and the universal threshold $`b M = \pi/2`$ holds uniformly over time, input length, arbitrary real frequency shifts $`d`$, and any number of channels sharing $`b`$: $`b M < \pi/2 \implies 2 D_T = O(I)`$ and $`b M = \pi/2 \implies D_T^3 \le \pi^2 I/(2 b^2)`$. Conversely, at $`d = 0`$ for one real pair with $`b M > \pi/2`$, linearized stationary transfer on compact $`B_0`$ rotates by $`P = b B_0^2`$ (giving reflection $`\tan(b M)`$ and transmission $`\sec(b M)`$ away from the stationary poles $`b M \in \frac{\pi}{2} + \pi\mathbb{Z}`$; rotating complex $`B`$ by $`\pi/2`$ flips $`P \mapsto -P`$ and cancels zero-frequency transfer across equal sublayers, as verified in Table 8), and for any smooth rapidly decaying real $`B_0`$ (with zero initial fast waves except the single-leg Gaussian seed $`\delta`$) at any non-exceptional fixed shift, a strict loss $`\liminf_{\delta \to 0, \delta \neq 0} D_\infty > 0`$ occurs in logarithmic time $`\Theta(\log(1/\lvert\delta\rvert))`$ (still leaving a strictly positive remnant by the exponential floor).*
2. *(Moving-profile monotone weight bound and weak standing-pulse protection.) If $`r_t + f_z = l_t - h_z = -s`$ ($`\lvert s\rvert \le 2 b m\sqrt{f h}`$) and $`m_t + j_z = 2 s`$ satisfy $`\lvert j\rvert \le c_* m`$ with $`d_R = 1 - c_*/\min_i u_i > 0`$, $`d_L = 1 - c_*/\min_i v_i > 0`$, then whenever $`b M_* < \frac{\pi}{2}\sqrt{d_R d_L}`$ ($`M_* = \int(m + r + l)`$, $`y(z, t) = \int_{-\infty}^z(m + r + l)`$) and one chooses the weight parameter $`\lambda`$ in the open interval $`b/\sqrt{d_R d_L} < \lambda < \pi/(2 M_*)`$ with $`\theta = \theta_0 + \lambda y`$ strictly inside $`(0, \pi/2)`$, the weighted action $`\mathcal{A} = \int(\cot\theta\,r + \tan\theta\,l)`$ is nonincreasing and controls $`\iint[m(f + h) + f l + h r]`$ by the initial fast action. For the weak standing pulse of Theorem 5.1(3) ($`x \ll 1`$, $`\lvert B\rvert^2 = 2 I a x^2\,\mathrm{sech}^2(\sqrt{h}\,r a x z)`$ solving focusing cubic NLS $`i B_t = -d B_{zz} - (h/J)\lvert B\rvert^2 B`$, $`d = 1/(r a)`$, $`j = 0`$), $`\frac{g}{\sqrt{u v}}\int\lvert B\rvert^2 \sim \frac{C r^2\sqrt{h}}{A I} J a^2 x \ll 1`$ protects it from linear quartic amplification (without testing single-mode fourth-harmonic radiation).*
3. *(Two-mode focusing/cross-defocusing cubic-NLS: single-mode stability, universal mirror-pair odd instability, and exact instability index 2.) Consider the coupled axial envelope system with $`\kappa_j, \beta_j > 0`$ ($`j \in \{1, 3\}`$) and cross-defocusing $`c < 0`$:*

```math
i A_{j, t} = -\frac{\kappa_j}{2} A_{j, zz} - \bigl(\beta_j\lvert A_j\rvert^2 + c\lvert A_{4 - j}\rvert^2\bigr) A_j, \qquad j \in \{1, 3\}.
```

   - *(Single-mode orbital stability)* Writing $`Y(z) = \int_{-\infty}^z\lvert f\rvert^2`$ ($`M = \int\lvert f\rvert^2`$), the exact square completion $`H(f) = \frac{1}{2}\int(\kappa\lvert f_z\rvert^2 - \beta\lvert f\rvert^4) = -\frac{\beta^2 M^3}{24\kappa} + \frac{\kappa}{2}\int\lvert f_z + \frac{\beta}{\kappa}(Y - M/2) f\rvert^2`$ together with the nonnegative cross-overlap $`\lvert c\rvert\int\lvert A_1\rvert^2\lvert A_3\rvert^2`$ and separate mass conservation proves global well-posedness and $`H^1`$-orbital stability of a single-mode `sech` profile against arbitrary small two-component perturbations (individual mass conservation forbids growth from vanishing second component in this reduction alone).
   - *(Universal odd-mode instability of every smooth positive centered mirror pair)* For **any** smooth positive exponentially decaying even stationary pair $`(\phi_1, \phi_3)`$ of arbitrary widths with positive frequency shifts $`\nu_j > 0`$, the linearized operator $`L_+ = L_- - 2\,\mathrm{diag}(\phi) B\,\mathrm{diag}(\phi)`$ has $`(\phi_1', \phi_3') \in \ker L_+`$; substituting the admissible odd test $`\tilde p = \mathrm{sgn}(z)(\lvert\phi_1'\rvert, -\lvert\phi_3'\rvert) \in H^1_{\mathrm{odd}}`$ preserves all diagonal terms while strictly decreasing the cross term $`-4 c\phi_1\phi_3 > 0`$ on the far tail, proving at least one real odd-mode exponential growth rate for every positive mirror pair!
   - *(Exact instability index = 2 on proportional `sech` pairs)* When $`B(U, V)^{\mathsf{T}} = (s, t)^{\mathsf{T}}`$ ($`U, V > 0`$, $`s = \kappa_1, t = \kappa_3`$) so $`(\sqrt{U}, \sqrt{V})\,\mathrm{sech}\,z`$ is an exact stationary solution, let $`\mu = 1 - c(V/s + U/t)`$. If $`15 < 4\mu < 18`$, then transforming $`p = \sqrt{2} K^{-1/2} b`$ diagonalizes $`K^{-1/2} D B D K^{-1/2}`$ to eigenvalues $`(1, \mu)`$, reducing the constrained Morse index of $`L_+`$ (subject to $`\int w p_j = 0`$) to the scalar forms $`\mathcal{H}_d = \int_{-1}^1[(1 - y^2)^2(F')^2 - 4 d(1 - y^2) F^2]\,dy`$ ($`y = \tanh z`$, $`\int_{-1}^1 F\,dy = 0`$) for $`d \in \{1, \mu\}`$. Expanding in orthogonal Legendre derivatives $`P'_{n+1}(y)`$ (eigenvalues $`n(n + 3)`$, squared norm $`H_n = 2(n + 1)(n + 2)/(2 n + 3)`$) yields: (i) on odd $`n = 1, 3, 5, \dots`$ (eigenvalues `4, 18, 40, ...`), zero negative directions for $`d = 1`$ and **exactly one** for $`d = \mu`$ (since $`4 < 4\mu < 18`$, ruling out any second odd instability); (ii) on even $`n = 0, 2, 4, \dots`$ (eigenvalues `0, 10, 28, ...`), the constraint $`\int_{-1}^1 F\,dy = 0`$ removes the $`n = 0`$ negative direction for $`d = 1`$ (via $`\sum_{n \ge 2\text{ even}} [H_n(n(n+3) - 4)]^{-1} < 1/(4 H_0) = 3/16`$) and leaves **exactly one** negative direction for $`d = \mu`$ (upper bound $`\sum_{n \ge 4\text{ even}} [H_n(n(n+3) - 18)]^{-1} < 1/(18 H_0) = 1/24`$; explicit negative witness $`F = y^2 - 1/3`$ giving $`64/105 - 4\mu(16/189) < 0`$ whenever $`4\mu > 36/5`$). Hence the linearization has **exact instability count 2** (counting multiplicity): one odd shift-separation mode and one even width/height deformation mode (surviving even exact $`z`$-reflection symmetry; does not by itself determine the long-time nonlinear fate or full-$`S^2`$ spectrum).

### Tier II — Primary-Verified Data Tables (Package 237)

#### Table 7. Package 237: Root Square-Cell Moments & Rectangular Compliance (`rotor.json` `cells`, $`N = 32, 64, 128`$) and Exact Homoclinic Frame Pulses (`rotor.json` `pulses`, $`N = 128, 256, 512`$, $`s = \mathrm{sgn}(a) = \pm 1`$)

| Block / Grid / Sign (`packet_237/raw/rotor.json`) | Cell Moments or Pulse $`(x, \kappa)`$ | Inertias $`(I, J, h)`$ or $`(\Omega, Q_e, Q_R)`$ | Compliance $`C`$ or $`(W, S, \Delta E)`$ | Finite-Diff $`C`$ (`0.01, 0.005, 0.0025`) or First/Euler Residuals |
|---|---|---|---|---|
| `cells` ($`N = 32`$) | $`\langle X^2\rangle = 0.39559991104`$, $`\langle Y^2\rangle = 0.20880017793`$ | $`I = 0.79119982207`$, $`J = 0.60440008896`$, $`h = 0.30906635608`$ | $`C = 0.91389316209`$ | fd: `0.91369311313`, `0.91384313638`, `0.91388065482` |
| `cells` ($`N = 64`$) | $`\langle X^2\rangle = 0.39559991104`$, $`\langle Y^2\rangle = 0.20880017793`$ | $`I = 0.79119982207`$, $`J = 0.60440008896`$, $`h = 0.30906635608`$ | $`C = 0.91389316209`$ | fd: `0.91369311313`, `0.91384313638`, `0.91388065482` |
| `cells` ($`N = 128`$) | $`\langle X^2\rangle = 0.39559991104`$, $`\langle Y^2\rangle = 0.20880017793`$ | $`I = 0.79119982207`$, $`J = 0.60440008896`$, $`h = 0.30906635608`$ | $`C = 0.91389316209`$ | fd: `0.91369311313`, `0.91384313638`, `0.91388065482` |
| `pulses` ($`N = 128`$, $`s = +1`$) | $`x = 0.125`$, $`\kappa = 0.09053266602`$ | $`\Omega = 1.3027750446`$, $`Q_e = -0.1680042971`$, $`Q_R = -0.7153321317`$ | $`W = 0.1680042971`$, $`S = 0.00228708753`$, $`\Delta E = -3.058e-15`$ | res: `1.353e-16`, `1.691e-17` |
| `pulses` ($`N = 128`$, $`s = +1`$) | $`x = 0.5`$, $`\kappa = 0.33778031859`$ | $`\Omega = 1.2151740056`$, $`Q_e = -0.6720171883`$, $`Q_R = -3.1270495521`$ | $`W = 0.6720171883`$, $`S = 0.14375804068`$, $`\Delta E = 5.933e-17`$ | res: `1.186e-16`, `5.638e-17` |
| `pulses` ($`N = 128`$, $`s = +1`$) | $`x = 0.9`$, $`\kappa = 0.52384235438`$ | $`\Omega = 1.0469651708`$, $`Q_e = -1.2096309386`$, $`Q_R = -8.3809426548`$ | $`W = 1.2096309386`$, $`S = 0.87282905929`$, $`\Delta E = -3.312e-16`$ | res: `1.665e-16`, `1.527e-16` |
| `pulses` ($`N = 128`$, $`s = -1`$) | $`x = 0.125`$, $`\kappa = 0.09053266602`$ | $`\Omega = -1.3027750446`$, $`Q_e = 0.1680042971`$, $`Q_R = 0.7153321317`$ | $`W = 0.1680042971`$, $`S = 0.00228708753`$, $`\Delta E = -3.058e-15`$ | res: `1.353e-16`, `1.691e-17` |
| `pulses` ($`N = 128`$, $`s = -1`$) | $`x = 0.5`$, $`\kappa = 0.33778031859`$ | $`\Omega = -1.2151740056`$, $`Q_e = 0.6720171883`$, $`Q_R = 3.1270495521`$ | $`W = 0.6720171883`$, $`S = 0.14375804068`$, $`\Delta E = 5.933e-17`$ | res: `1.186e-16`, `5.638e-17` |
| `pulses` ($`N = 128`$, $`s = -1`$) | $`x = 0.9`$, $`\kappa = 0.52384235438`$ | $`\Omega = -1.0469651708`$, $`Q_e = 1.2096309386`$, $`Q_R = 8.3809426548`$ | $`W = 1.2096309386`$, $`S = 0.87282905929`$, $`\Delta E = -3.312e-16`$ | res: `1.665e-16`, `1.527e-16` |
| `pulses` ($`N = 256`$, $`s = +1`$) | $`x = 0.125`$, $`\kappa = 0.09053266602`$ | $`\Omega = 1.3027750446`$, $`Q_e = -0.1680042970`$, $`Q_R = -0.7153321317`$ | $`W = 0.1680042970`$, $`S = 0.00228708750`$, $`\Delta E = -1.055e-15`$ | res: `1.353e-16`, `3.057e-17` |
| `pulses` ($`N = 256`$, $`s = +1`$) | $`x = 0.5`$, $`\kappa = 0.33778031859`$ | $`\Omega = 1.2151740056`$, $`Q_e = -0.6720171882`$, $`Q_R = -3.1270495522`$ | $`W = 0.6720171882`$, $`S = 0.14375804057`$, $`\Delta E = -6.781e-16`$ | res: `1.351e-16`, `7.373e-17` |
| `pulses` ($`N = 256`$, $`s = +1`$) | $`x = 0.9`$, $`\kappa = 0.52384235438`$ | $`\Omega = 1.0469651708`$, $`Q_e = -1.2096309388`$, $`Q_R = -8.3809426548`$ | $`W = 1.2096309388`$, $`S = 0.87282905944`$, $`\Delta E = -9.092e-17`$ | res: `1.665e-16`, `1.527e-16` |
| `pulses` ($`N = 256`$, $`s = -1`$) | $`x = 0.125`$, $`\kappa = 0.09053266602`$ | $`\Omega = -1.3027750446`$, $`Q_e = 0.1680042970`$, $`Q_R = 0.7153321317`$ | $`W = 0.1680042970`$, $`S = 0.00228708750`$, $`\Delta E = -1.055e-15`$ | res: `1.353e-16`, `3.057e-17` |
| `pulses` ($`N = 256`$, $`s = -1`$) | $`x = 0.5`$, $`\kappa = 0.33778031859`$ | $`\Omega = -1.2151740056`$, $`Q_e = 0.6720171882`$, $`Q_R = 3.1270495522`$ | $`W = 0.6720171882`$, $`S = 0.14375804057`$, $`\Delta E = -6.781e-16`$ | res: `1.351e-16`, `7.373e-17` |
| `pulses` ($`N = 256`$, $`s = -1`$) | $`x = 0.9`$, $`\kappa = 0.52384235438`$ | $`\Omega = -1.0469651708`$, $`Q_e = 1.2096309388`$, $`Q_R = 8.3809426548`$ | $`W = 1.2096309388`$, $`S = 0.87282905944`$, $`\Delta E = -9.092e-17`$ | res: `1.665e-16`, `1.527e-16` |
| `pulses` ($`N = 512`$, $`s = +1`$) | $`x = 0.125`$, $`\kappa = 0.09053266602`$ | $`\Omega = 1.3027750446`$, $`Q_e = -0.1680042970`$, $`Q_R = -0.7153321317`$ | $`W = 0.1680042970`$, $`S = 0.00228708750`$, $`\Delta E = -7.196e-16`$ | res: `1.477e-16`, `6.028e-17` |
| `pulses` ($`N = 512`$, $`s = +1`$) | $`x = 0.5`$, $`\kappa = 0.33778031859`$ | $`\Omega = 1.2151740056`$, $`Q_e = -0.6720171882`$, $`Q_R = -3.1270495522`$ | $`W = 0.6720171882`$, $`S = 0.14375804057`$, $`\Delta E = -9.128e-17`$ | res: `1.355e-16`, `1.665e-16` |
| `pulses` ($`N = 512`$, $`s = +1`$) | $`x = 0.9`$, $`\kappa = 0.52384235438`$ | $`\Omega = 1.0469651708`$, $`Q_e = -1.2096309388`$, $`Q_R = -8.3809426548`$ | $`W = 1.2096309388`$, $`S = 0.87282905944`$, $`\Delta E = -3.346e-16`$ | res: `1.665e-16`, `1.527e-16` |
| `pulses` ($`N = 512`$, $`s = -1`$) | $`x = 0.125`$, $`\kappa = 0.09053266602`$ | $`\Omega = -1.3027750446`$, $`Q_e = 0.1680042970`$, $`Q_R = 0.7153321317`$ | $`W = 0.1680042970`$, $`S = 0.00228708750`$, $`\Delta E = -7.196e-16`$ | res: `1.477e-16`, `6.028e-17` |
| `pulses` ($`N = 512`$, $`s = -1`$) | $`x = 0.5`$, $`\kappa = 0.33778031859`$ | $`\Omega = -1.2151740056`$, $`Q_e = 0.6720171882`$, $`Q_R = 3.1270495522`$ | $`W = 0.6720171882`$, $`S = 0.14375804057`$, $`\Delta E = -9.128e-17`$ | res: `1.355e-16`, `1.665e-16` |
| `pulses` ($`N = 512`$, $`s = -1`$) | $`x = 0.9`$, $`\kappa = 0.52384235438`$ | $`\Omega = -1.0469651708`$, $`Q_e = 1.2096309388`$, $`Q_R = 8.3809426548`$ | $`W = 1.2096309388`$, $`S = 0.87282905944`$, $`\Delta E = -3.346e-16`$ | res: `1.665e-16`, `1.527e-16` |

#### Table 8. Package 237: Quartic Finite-Layer RK4 Transfer (`quarter.json` `rows`, $`b = 1`$, $`N = 256, 512, 1024`$) and Phase-Source Sign Controls (`quarter.json` `sources`)

| Block / Grid / Phase (`packet_237/raw/quarter.json`) | Layer Mass $`M`$ or Control Tag | Phase Flip / Quantities | First Component or $`(\dot r, \dot l)`$ | Second Component or $`\dot m`$ |
|---|---|---|---|---|
| `rows` ($`N = 256`$, constant) | $`M = 0.7853981634`$ | `change = False` | `0.70710678119` | `0.70710678121` |
| `rows` ($`N = 256`$, pi/2 flip) | $`M = 0.7853981634`$ | `change = True` | `-1.7901526617e-16` | `1` |
| `rows` ($`N = 256`$, constant) | $`M = 1.5707963268`$ | `change = False` | `1` | `4.3998572075e-10` |
| `rows` ($`N = 256`$, pi/2 flip) | $`M = 1.5707963268`$ | `change = True` | `-1.0326185608e-16` | `1` |
| `rows` ($`N = 256`$, constant) | $`M = 2.3561944902`$ | `change = False` | `0.70710678347` | `-0.70710677874` |
| `rows` ($`N = 256`$, pi/2 flip) | $`M = 2.3561944902`$ | `change = True` | `-1.1398138456e-16` | `0.99999999989` |
| `rows` ($`N = 512`$, constant) | $`M = 0.7853981634`$ | `change = False` | `0.70710678119` | `0.70710678119` |
| `rows` ($`N = 512`$, pi/2 flip) | $`M = 0.7853981634`$ | `change = True` | `-1.3915293294e-16` | `1` |
| `rows` ($`N = 512`$, constant) | $`M = 1.5707963268`$ | `change = False` | `1` | `2.7538885056e-11` |
| `rows` ($`N = 512`$, pi/2 flip) | $`M = 1.5707963268`$ | `change = True` | `3.7525333176e-16` | `1` |
| `rows` ($`N = 512`$, constant) | $`M = 2.3561944902`$ | `change = False` | `0.70710678133` | `-0.70710678104` |
| `rows` ($`N = 512`$, pi/2 flip) | $`M = 2.3561944902`$ | `change = True` | `1.0217639472e-16` | `1` |
| `rows` ($`N = 1024`$, constant) | $`M = 0.7853981634`$ | `change = False` | `0.70710678119` | `0.70710678119` |
| `rows` ($`N = 1024`$, pi/2 flip) | $`M = 0.7853981634`$ | `change = True` | `-1.725640648e-16` | `1` |
| `rows` ($`N = 1024`$, constant) | $`M = 1.5707963268`$ | `change = False` | `1` | `1.7203193152e-12` |
| `rows` ($`N = 1024`$, pi/2 flip) | $`M = 1.5707963268`$ | `change = True` | `1.0780177726e-15` | `1` |
| `rows` ($`N = 1024`$, constant) | $`M = 2.3561944902`$ | `change = False` | `0.7071067812` | `-0.70710678118` |
| `rows` ($`N = 1024`$, pi/2 flip) | $`M = 2.3561944902`$ | `change = True` | `4.7971658864e-17` | `1` |
| `sources` (case 1) | phase control `1` | $`\dot r, \dot l, \dot m`$ | `-4.0`, `-4.0` | `8.0` |
| `sources` (case 2) | phase control `2` | $`\dot r, \dot l, \dot m`$ | `-4.0`, `-4.0` | `8.0` |
| `sources` (case 3) | phase control `3` | $`\dot r, \dot l, \dot m`$ | `4.0`, `4.0` | `-8.0` |
| `sources` (case 4) | phase control `4` | $`\dot r, \dot l, \dot m`$ | `0.0`, `0.0` | `0.0` |

---

## 6. Tier III — Explicit Exclusions, Falsified Readings, and `OPEN` Ledger

Across Packages **234–237**, the following naive interpretations and controls are **explicitly rejected** by the theorems and negative tests above:

- **Package 234 (`packet_234/WINDOW.md`, `packet_234/PROJECTION.md`, `packet_234/LOCAL.md`):** Matching axial group velocities does NOT imply identical 3D trajectories (side and diagonal waves have distinct transverse velocities); differentiating frequencies with frozen arrows or along $`a^2 = r\beta`$ misses Schur-complement relaxation or alters the physical current law; a vanishing moving-layer axial charge does NOT imply zero forced slow-phase response (two distinct intensity ratios eliminate $`D_z`$ vs. $`j - v q`$); the pole of $`D_z`$ at $`v = \pm u`$ does NOT produce an infinite measured charge (the regularized divided difference stays finite); positive long-wave shear stiffnesses at $`r = 4000`$ do NOT imply full-Brillouin-zone stability or finite-packet confinement; and a single-wave signed axial projection does NOT define a finite signed 3D velocity measure.
- **Package 235 (`packet_235/REJECTED.md`, `packet_235/WINDOW.md`):** A comoving frequency $`\lvert a\rvert`$ and charge $`-1`$ at $`k = 0`$ do NOT identify an internal line (they belong to the global laboratory axis tilt); a nonzero symmetry-allowed resonance does NOT automatically excite from zero output ($`A_2`$ is forbidden at $`k_{\mathrm{out}} = 0`$, and four-wave terms with two empty outputs do not self-ignite); $`P_z = 0`$ or global neutrality does NOT fix individual output amplitudes or remove both free phase fronts when $`\det \neq 0`$; zero integrated output amplitude $`\int B_{\mathrm{out}} = 0`$ does NOT imply zero action (compact inputs always have $`\int B_{\mathrm{out}}^2 > 0`$); and a nonzero cubic coupling does NOT guarantee nonzero asymptotic output for every non-compact profile (transparent $`\mathrm{sech}`$ gives exact $`B_{\mathrm{out}} \equiv 0`$ with a weak partner).
- **Package 236 (`packet_236/REJECTED.md`, `packet_236/THRESHOLD.md`, `packet_236/TIME.md`):** Exact zero in an absent channel stays identically zero by uniqueness (frequency matching alone is not a source, and logarithmic escape time reconciles finite-time continuity with an infinite-time jump); equal slow-mode action $`\int\lvert B_0\rvert^2`$ does NOT determine stability (spreading changes $`\lVert B_0\rVert_1`$ while scaling preserves $`K`$ across continuous actions); the maximal-coupling threshold $`b = \max_i g_i/\sqrt{u_i v_i}`$ does NOT multiply by channel count; large $`L^1`$ norm with phase flips does NOT force instability, nor does small signed integral $`\lvert\int F\rvert`$ certify stability; temporary excitation and final residue are distinct even for compact inputs (two-polarization transparency); flipping $`B \mapsto -B`$ does NOT flip the Noether axial charge; and small instantaneous overlap at a finite periodic-grid time does NOT prove asymptotic scattering.
- **Package 237 (`packet_237/REJECTED.md`, `packet_237/PULSE.md`, `packet_237/QUARTET.md`):** The lower odd precession frequency $`(r - 1)\lvert a\rvert`$ and the global tilt frequency $`\lvert a\rvert`$ are distinct even at small $`a`$, and odd parity does NOT fix the charge sign; zero or negative background-subtracted laboratory energy $`E - E_{\mathrm{bg}}`$ is fully compatible with positive reduced work $`W > 0`$; the body right-rotation charge $`Q_R`$ is an accidental symmetry of $`L_2`$ broken explicitly by the quartic translation vertex; a quartic $`B^2`$ coupling does NOT create odd parity from exact zero and obeys an action-mass threshold $`b M = \pi/2`$ rather than the cubic $`L^1`$ threshold; enforcing $`z`$-reflection symmetry does NOT stabilize a coupled focusing/cross-defocusing pair (the even width/height mode survives, while a second odd mode is excluded on $`15 < 4\mu < 18`$); and single-cell positivity does NOT prevent long-cover transverse shear growth at $`a^2/\beta \to 0`$.

#### Table 9. Consolidated `OPEN` Ledger Across Packages 234–237 (`16` Open Problems, Verified Archive Provenance)

| ID | Package | Open Mathematical / PDE Problem (Strictly Scoped) | Status | Verified Archive Source (`PAPER_LXIV_PRIMARY_INPUTS.zip`) |
|---|---|---|---|---|
| **O-234.1** | 234 | Compute the three general-ray Ward observables $`A, B_x, B_y`$ on oblique multi-branch rays with full cell relaxation at fixed laboratory $`K`$, and test whether any finite-bandwidth nonlinear interaction preserves matched envelopes across dispersive timescales | `open` | `packet_234/WINDOW.md`, `packet_234/PROJECTION.md` |
| **O-234.2** | 234 | Determine the spatial profile and total-variation growth rate of the forced mean wake in the narrow-band limit, as well as finite-size 3D box integrals and $`\int\lvert q_2\rvert\,dz`$ bounds beyond the signed fixed-aperture dispersal theorem | `open` | `packet_234/PROJECTION.md`, `packet_234/LOCAL.md` |
| **O-234.3** | 234 | Establish full-Brillouin-zone stability (all transverse Bloch phases and both diagonal half-shift characters), explicit finite-$`\beta`$ continuation radii, and control of gapped and asymmetric inputs | `open` | `packet_234/CELL.md`, `packet_234/CERT.md` |
| **O-234.4** | 234 | Control nonlinear-time energy/charge exchange, possible mutual trapping, and remainder estimates with aperture and time beyond the second-order amplitude regime via full free 3D PDE evolution | `open` | `packet_234/OWN.md`, `packet_234/LOCAL.md` |
| **O-235.1** | 235 | Test the transparent $`\mathrm{sech}`$ zero-output mechanism (with smooth tail truncation and amplitude detuning) inside the full $`S^2`$ PDE as amplitude decreases with fixed area-product, identifying which higher-order effect breaks exact cancellation first | `open` | `packet_235/OWN.md`, `packet_235/REJECTED.md` |
| **O-235.2** | 235 | Compute the signs of $`-\partial_a\omega`$ for two distinct accessible internal gaps in the small-$`(\beta, a)`$ regime, test the $`k \neq 0`$ coupling of the conformal $`A_2`$ mode, and verify continuum-limit gaps and parity projectors at finite rotation | `open` | `packet_235/BIRTH.md`, `packet_235/WINDOW.md` |
| **O-235.3** | 235 | Derive rigorous long-time remainder bounds for the reduction from full $`S^2`$ to isolated resonant triads, including dispersive spreading, fourth-order frequency shifts, and stability without enforced transverse periodicity | `open` | `packet_235/BIRTH.md`, `packet_235/OWN.md` |
| **O-235.4** | 235 | Characterize large-amplitude three-wave scattering when $`\cosh\lVert b B_{\mathrm{out}}\rVert_1 \ge 2`$ (potential zeros of $`a(\xi)`$ in the lower half-plane) and distinguish slow separation from persistent overlap | `open` | `packet_235/REJECTED.md`, `packet_235/PLAN.md` |
| **O-236.1** | 236 | Compute the exact adjoint unstable-subspace pairing for specific fixed arrival delays $`d`$ to separate generic non-exceptional shifts from isolated discrete zeros, and verify logarithmic exit time before finite-box boundary returns | `open` | `packet_236/LATE.md`, `packet_236/TIME.md` |
| **O-236.2** | 236 | Determine channel competition shares, limit uniqueness as $`\delta \to 0`$, complex-phase effects, and exact stability boundaries inside the gap between $`\lvert\int F\rvert`$ and $`\int\lvert F\rvert`$ for phase-varying profiles | `open` | `packet_236/THRESHOLD.md`, `packet_236/REJECTED.md` |
| **O-236.3** | 236 | Verify complete vertex normalizations, degenerate-doublet mode coupling, and full cell-relaxed axial weights $`D_Q, L`$ of competing side channels in the continuum limit of the rotating square column | `open` | `packet_236/LIMIT.md`, `packet_236/BUDGET.md` |
| **O-236.4** | 236 | Control dispersion, self/cross frequency shifts, competing resonances, and full-$`S^2`$ reduction errors over logarithmic growth times $`\log(1/\lvert\delta\rvert)/\varepsilon`$, plus general velocity orderings outside straddling pairs | `open` | `packet_236/BUDGET.md`, `packet_236/TIME.md` |
| **O-237.1** | 237 | Test on the primitive torus inside the exact inversion-even sector whether the right-rotation integral $`\Delta`$ survives full internal-mode dynamics, and compute the fourth-harmonic axial phase radiation matrix element (and any finite-$`a`$ third-harmonic opening) | `open` | `packet_237/AXIS.md`, `packet_237/PULSE.md`, `packet_237/VERTEX.md` |
| **O-237.2** | 237 | Determine quartic amplification bounds with nonlinear frequency shifts and dispersion when $`\lvert j/m\rvert`$ is unbounded near zeros, find the sharp critical-threshold loss exponent at $`b M = \pi/2`$, and test full-$`S^2`$ validity at long times | `open` | `packet_237/QUARTET.md`, `packet_237/MOTION.md` |
| **O-237.3** | 237 | Determine the sign of the first nonzero laboratory energy correction beyond $`L_2`$ for the homoclinic frame pulse, continue the lower odd branch to finite $`(\beta, a)`$, and investigate alternative transversely stable backgrounds on large covers | `open` | `packet_237/AXIS.md`, `packet_237/PULSE.md` |
| **O-237.4** | 237 | Determine the nonlinear end-state of the odd and even instabilities in the two-mode coupled cubic-NLS system, non-symmetric separated bound states, medium-mediated long-range exchange, and full 3D PDE evolution | `open` | `packet_237/SINGLE.md`, `packet_237/REJECTED.md` |

---

## 7. Verification Protocol and Series Provenance

> [Line omitted in this extract.]

```sh
shasum -a 256 -c SHA256SUMS_PAPER_LXIV.txt
PYTHONDONTWRITEBYTECODE=1 python3 -B verify_paper_lxiv.py
PYTHONDONTWRITEBYTECODE=1 python3 -B -O verify_paper_lxiv.py --self-test-tamper
```

> [Line omitted in this extract.]
> [Line omitted in this extract.]
> [Line omitted in this extract.]
