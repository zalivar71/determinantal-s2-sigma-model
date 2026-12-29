# Study LXXXV

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. Local notation, section and equation numbers belong to this study. Verify the action and the exterior in each argument. The common starting point is [A–C](../base/CORE.md). References to original tables and computations describe the source edition. A missing line is marked below.

## 1. Action, Live Equatorial Rotor Background, Symbol Conventions, and Verification Architecture

All continuum theorems and primary numerical controls in this monograph refer strictly to the unmodified, potential-free determinantal $`S^2`$ sigma-model action on four-dimensional Minkowski spacetime $`\mathbb{R}^{1,3}`$ (flat metric $`\eta = \mathrm{diag}(-1, 1, 1, 1)`$, substrate speed $`c = 1`$) at its pure root branch $`\alpha = 0`$:

```math
\mathcal{L}_0(N, \partial N) = 1 - d, \qquad g_{\mu\nu} = \eta_{\mu\nu} + \partial_\mu N \cdot \partial_\nu N, \qquad d = \sqrt{-\det(g)} = \sqrt{\det(A - V V^{\mathsf{T}})} > 0,
```

where $`N : \mathbb{R}^{1,3} \to S^2 \subset \mathbb{R}^3`$ is a smooth unit-vector field ($`\lvert N\rvert = 1`$), $`V = N_t`$, $`L = (N_1, N_2, N_3)`$ is the spatial derivative map into $`T_N S^2`$, $`A = I + L L^{\mathsf{T}}`$, $`M = A - V V^{\mathsf{T}}`$, and $`\Lambda = d M^{-1}`$. The exact Euler–Lagrange equations and canonical densities and fluxes are

```math
\Pi = \Lambda V, \qquad \frac{\partial \mathcal{L}_0}{\partial N_i} = -\Lambda N_i, \qquad \rho = \frac{\det A}{d} = \sqrt{\det A + \Pi^{\mathsf{T}} A \Pi} = d + \Pi \cdot V, \qquad S = -L^{\mathsf{T}}\Pi,
```

```math
K = e_3 \times N, \qquad q = K \cdot \Pi, \qquad j = -L^{\mathsf{T}}\Lambda K, \qquad J_{\mathrm{vec}} = N \times \Pi, \qquad H_i = N \times \Lambda N_i.
```

Throughout Sections 2–5, the asymptotic background at spatial infinity is a single live equatorial rotor $`N_{\mathrm{bg}}(t) = R_3(a t) e_1`$ with fixed angular speed $`0 < a < 1`$, acoustic phase speed $`s = \sqrt{1 - a^2} \in (0, 1)`$, background axial charge density $`q_b = a/s`$, background energy density $`\rho_b = 1/s`$, and background spatial pressure $`1 - s`$. Relative to this rotor, the excess work density, work flux, and background-subtracted spatial stress tensor are

```math
w = \rho - s - a q \ge 0, \qquad F = S - a j, \qquad T^+ = L^{\mathsf{T}}\Lambda L + (s - d) I_3, \qquad e = \rho - \frac{1}{s} = w + a(q - q_b),
```

obeying the exact local Noether conservation laws $`\partial_t (q - q_b) + \mathrm{div}\,j = 0`$, $`\partial_t S_i + \partial_j T^+_{ji} = 0`$, $`\partial_t w + \mathrm{div}\,F = 0`$, and $`\partial_t J_{\mathrm{vec}} = \partial_i H_i`$. A smooth localized subsonic relative cycle moving at velocity $`v \in \mathbb{R}^3`$ ($`\lvert v\rvert < s`$) with period $`T > 0`$ ($`\omega = 2\pi/T`$) takes the form

```math
N(t, x) = R_3(at)\,m(t, y), \qquad y = x - v t, \qquad m(t + T, y) = m(t, y),
```

with matching canonical momentum $`\Pi(t, x) = R_3(at)\,\Pi_{\mathrm{rot}}(t, y)`$, uniformly finite work $`W = [w]`$ over the period, and uniform convergence of $`m`$ and its first derivatives to $`e_1`$ as $`\lvert y\rvert \to \infty`$. Choosing any smooth periodic continuation $`f`$ of the exterior relative longitude through the core (without requiring a global longitude on $`S^2`$), the linear tail subtractions

```math
r = q - q_b - s^{-3} D_t f, \qquad h = j + s^{-1}\nabla f, \qquad p = S + q_b\nabla f, \qquad B = T^+ - q_b D_t f\,I_3
```

($`D_t = \partial_t\rvert_y - v \cdot \nabla_y`$) are absolutely integrable over $`[0, T] \times \mathbb{R}^3`$ and define the corrected cycle budgets $`Q_c = [r]`$, $`J_c = [h]`$, $`P_c = [p]`$, $`W = [w]`$, $`E_c = W + a Q_c`$, and tail-current mismatch vector $`D_c = J_c - v Q_c = (P_c - v E_c)/a`$, where $`[\,\cdot\,]`$ denotes spatial integration over $`\mathbb{R}^3`$ averaged over one period $`T`$.

To prevent any symbol collision across Sections 1–6, every section-local quantity carries a disambiguated definition:
- **Global:** $`a \in (0, 1)`$ (rotor speed), $`s = \sqrt{1 - a^2}`$ (acoustic phase speed), $`q_b = a/s`$, $`d = \sqrt{D} = \sqrt{-\det(\eta + dN^{\mathsf{T}} dN)} > 0`$, $`L = (N_i)`$, $`V = N_t`$, $`A = I + L L^{\mathsf{T}}`$, $`\Lambda = d(A - V V^{\mathsf{T}})^{-1}`$, $`g_x = \mathrm{tr}(L^{\mathsf{T}}\Lambda L)`$, $`G_x = [g_x]`$, $`\mathcal{A} = [s - d - q_b f_t]`$, $`\mathcal{I} = [\Pi_{\mathrm{rot}} \cdot m_\theta - q_b f_\theta]`$ ($`\theta = \omega t`$), $`I = \omega\mathcal{I}`$.
- **Section 2 (Package 318):** weak-jet norm $`\varepsilon = \sup(\lvert N_3\rvert + \lvert V - a K\rvert + \lvert L\rvert)`$, $`X = \lVert L\rVert`$, smoothed axis $`J_* = k * J_{\mathrm{vec}}`$, $`b = J_*/\lvert J_*\rvert`$, coordinates $`\beta \in \mathbb{R}^2`$ of $`b`$ via $`b = (\sqrt{1 - \lvert\beta\rvert^2/4}\,\beta,\, 1 - \lvert\beta\rvert^2/2)`$, shortest rotation $`B`$ from $`e_3`$ to $`b`$, frame curvature $`A_\mu^* = \Omega_{\mu,3} = -\frac{1}{2}(\beta_1\partial_\mu\beta_2 - \beta_2\partial_\mu\beta_1)`$, latitude $`\sin g = b \cdot N`$, lifted longitude correction $`\chi`$, full four-derivative density $`Y^2 = \lvert\partial\chi\rvert^2 + \lvert\partial\beta\rvert^2 + g^2 + \lvert\partial g\rvert^2`$, quadratic action density $`\mathcal{B}`$; finite-tilt instantaneous triad $`T_1 = \Pi/p`$, $`b_0 = N \times T_1`$, $`A_i^0 = T_1 \cdot \partial_i N`$; compact support ball $`B_{R_0}`$, initial energy moment $`M_0 = \int x e(0, x)\,dx`$, onset time $`t_* = R_0 E/(\lvert P\rvert - E)`$.
- **Section 3 (Package 319):** oblique acoustic-plane functional $`\mathcal{R}_e[g](b)`$ along $`t - e \cdot x/s = b`$ ($`\lvert e\rvert = 1`$), ray observables $`M(e), K_P(e), K_W(e)`$, $`d_e = 1 - e \cdot v/s`$, $`B_0 = I - v v^{\mathsf{T}}/s^2`$, Green kernel $`G_B`$, window Hessian $`U_\chi = \langle\nabla^2 G_B, \chi\rangle`$, convex-mask matrix $`\mathcal{N} = -B_0^{1/2} U_\chi B_0^{1/2}`$, $`C = v \cdot D_c/(s^2 - \lvert v\rvert^2)`$, height field $`Z = N_3`$, pointwise finite-amplitude rank excess $`Z_* = s^2(\rho - 1/s) - (s - d) - s^2 g_x = a^2 d + s^2\mathrm{tr}\,\Lambda - 2s \ge 0`$.
- **Section 4 (Package 320):** moving open domain $`\Omega`$ with velocity $`U(t)`$, work centroid $`X = \int_\Omega x w/W_\Omega`$, $`u = \dot{X}`$, constant-action and constant-frequency inverse inertia tensors $`K_{\mathcal{I}} = W_{PP}`$ and $`K_\omega = K_{\mathcal{I}} - W_{P\mathcal{I}} W_{\mathcal{I}P}/W_{\mathcal{I}\mathcal{I}}`$, transverse inertia $`M_\perp = P_\parallel/u`$, wave works $`W_{\mathrm{in}}, W_{\mathrm{out}}`$; planar coordinates $`T = a t`$, $`X_{\mathrm{pl}} = a x/s`$, boosted coordinates $`(\tau, \xi)`$ with $`\lvert b\rvert < 1`$, $`\gamma = (1 - b^2)^{-1/2}`$, $`l = \gamma b`$, $`0 < k < 1`$, $`\Omega = \sqrt{1 - k^2}`$, $`D_0 = k^2 + l^2`$, auxiliary sine-Gordon angle $`\Theta`$, asymptotic phase jump $`\Delta = -4\arctan(l/k) = -4\phi`$, $`R = -Q > 0`$, boundary momentum $`P_* = q_b\Delta`$, characteristic fronts $`A(t + \sigma), B(t - \sigma)`$ with primitives $`H_i, G_i`$ and right limits $`h_i, g_i`$; slice momentum Hessian $`C = \rho_{\Pi\Pi}`$.
- **Section 5 (Package 321):** background four-velocity $`U^\mu`$, acoustic metric $`H^{\mu\nu} = \eta^{\mu\nu} - (a^2/s^2) U^\mu U^\nu`$ and inverse $`H^{-1}_{\mu\nu} = \eta_{\mu\nu} + a^2 U_\mu U_\nu`$, covariant corrected current $`r^\mu`$, conserved tensor $`B^{\mu\nu}`$, pointwise symmetric tensor $`S^{\mu\nu} = B^{\mu\nu} + a r^\mu U^\nu`$, integrated four-vectors $`k = (1, v)`$, $`C = [r] = (Q, J)`$, $`A = (W, P)`$, observer four-velocity $`o = \gamma_\beta(1, \beta)`$ ($`\lvert\beta\rvert < 1`$), acoustic sign invariant $`\mathscr{D} = -H^{-1}(C, C) = s^2 Q^2 - \lvert J\rvert^2`$, $`L = s^2 - u^2`$, $`Q_* = Q - v \cdot D/L`$, $`x_* = B_0^{-1/2} D`$, $`g_\beta = B_0^{-1/2}(\beta - v/s^2)/(1 - \beta \cdot v)`$, moving-observer raw charge $`Q_{\beta,\chi}`$, and directional energy $`\mathcal{E}(e) = W + a M(e) = (s E - e \cdot P)/(s - e \cdot v)`$.

Throughout this monograph, three epistemic tiers are strictly separated:
- **Tier I (Exact Continuum Theorems, Theorems 2.1–5.2):** Every period-free weak-jet obstruction, curvature-moment identity, non-periodic energy-deficit wake floor, oblique acoustic-plane theorem, window-shape hyperplane and convex-trapping theorem, radiation-surface zero law, finite-amplitude $`s^2 \ge 1/3`$ positivity theorem, operational inertia and recoil-action floor, exact planar moving-breather family with opposite slopes, instantaneous kick-convexity bound, covariant observer/acoustic sign invariant, conjugate-cycle dispersion law, and single-direction directional-energy veto is derived strictly inside unmodified $`\mathcal{L}_0`$ with complete hypotheses, exact signs, and explicit scope boundaries.
> [Line omitted in this extract.]
- **Tier III (Exclusions, Negative Controls, and `OPEN` Ledger, Section 6 & Table 11):** Every rejected mechanism, negative control, and all `13` open dynamical problems across Packages 318–321 are recorded transparently with verified `packet_318..321/OPEN.md` archive paths inside `PAPER_LXXXV_PRIMARY_INPUTS.zip`.

---

<a id="p318"></a>
## 2. Period-Free Weak-Jet Cycle Exclusion, Finite-Tilt Curvature Moments, and Energy-Deficit Wakes (Package 318)

### Tier I — Exact Continuum Results

**Theorem 2.1 (Unconditional Period-Free Weak-Jet Relative-Cycle Exclusion and Window-Disagreement Dichotomy):**
*Fix $`0 < a < 1`$ ($`s = \sqrt{1 - a^2}`$) and a subsonic gap $`\delta > 0`$. There exists a threshold $`\varepsilon_0(a, \delta) > 0`$ — depending solely on $`(a, \delta)`$ and a single fixed smoothing kernel, and completely independent of period $`T > 0`$, spatial support size, harmonic count, longitude lift amplitude, total work $`W`$, or second derivatives — such that if $`N(t, x) = R_3(at) m(t, x - vt)`$ is a smooth localized subsonic relative cycle of unmodified $`\mathcal{L}_0`$ ($`d > 0`$, returning with $`\Pi`$, uniformly convergent with first derivatives to $`e_1`$ at infinity, finite period-bounded work) satisfying*

```math
\lvert v\rvert^2 \le s^2 - \delta, \qquad \varepsilon = \sup\bigl(\lvert N_3\rvert + \lvert N_t - a e_3 \times N\rvert + \lvert\nabla N\rvert\bigr) < \varepsilon_0(a, \delta),
```

*then:*

1. *(Two-point local angular-momentum smoothing and exact frame curvature.) Set $`X = \lVert L\rVert`$. Because $`N \times V = F(J_{\mathrm{vec}}) + O_a(\lvert L\rvert^2)`$ with $`F(j) = j/\sqrt{1 + \lvert j\rvert^2}`$ having strictly positive Jacobian on bounded balls, testing $`\Delta J_{\mathrm{vec}} \cdot \Delta(N \times V)`$ for any constant spatial shift $`\lvert h\rvert \le 1`$ and integrating by parts using $`\partial_t J_{\mathrm{vec}} = \partial_i H_i`$ yields $`\lVert\Delta J_{\mathrm{vec}}\rVert \le C_a X`$ without any $`L^2`$ bound on $`\partial J_{\mathrm{vec}}`$. Convolving with a fixed smooth nonnegative unit-mass kernel $`k`$ supported in the unit ball gives $`J_* = k * J_{\mathrm{vec}}`$, unit axis $`b = J_*/\lvert J_*\rvert`$, and latitude $`z = b \cdot N = \sin g`$ obeying*

```math
\lVert J_{\mathrm{vec}} - J_*\rVert + \lVert\nabla J_*\rVert + \lVert\partial_t J_*\rVert \le C_a X, \qquad \lVert z\rVert + \lVert\partial_{t,x} z\rVert \le C_a X,
```

   *while $`\lVert b - e_3\rVert`$ itself need not be bounded by $`X`$. Parametrizing $`b = (\sqrt{1 - \lvert\beta\rvert^2/4}\,\beta,\, 1 - \lvert\beta\rvert^2/2)`$ and letting $`B`$ be the shortest rotation from $`e_3`$ to $`b`$ ($`B^{-1}\partial_\mu B = \Omega_\mu \times`$) gives the exact remainder-free third connection component*

```math
A_\mu^* = \Omega_{\mu,3} = -\frac{1}{2}(\beta_1\partial_\mu\beta_2 - \beta_2\partial_\mu\beta_1), \qquad \Omega_{\mu,\perp} = e_3 \times \partial_\mu\beta + O(\lvert\beta\rvert\,\lvert\partial_\mu\beta\rvert).
```

2. *(Energy-conservation control and joint scale variation removing internal area.) Writing $`N = B(\cos g\,h + \sin g\,e_3)`$ with $`h = (\cos\vartheta, \sin\vartheta, 0)`$, $`l = e_3 \times h`$, $`\vartheta = a t + \chi`$ ($`\chi \to 0`$ at infinity, uniquely lifted), and $`Y^2 = \lvert\partial\chi\rvert^2 + \lvert\partial\beta\rvert^2 + g^2 + \lvert\partial g\rvert^2`$, testing energy conservation $`\partial_t(\rho - 1/s) + \mathrm{div}\,S = 0`$ against $`\chi`$ gives*

```math
\frac{\lVert\chi_t\rVert^2}{s^2} - \lVert\nabla\chi\rVert^2 = O_a(\varepsilon X^2), \qquad [Y^2] \le C_a X^2.
```

   *Expanding $`\mathcal{A} = [s - d - q_b \chi_t]`$ gives $`2 s\mathcal{A} = [\chi_t^2/s^2 - \lvert\nabla\chi\rvert^2] + [\mathcal{B}] + O_a(\varepsilon X^2)`$, where $`\mathcal{B} = 2 a A_t^* - 2 a g\,\omega_t \cdot h - a^2 g^2 + (Z_t^0)^2 - s^2\sum_i (Z_i^0)^2`$ ($`\omega_\mu = e_3 \times \partial_\mu\beta`$, $`Z_\mu^0 = g_\mu - \omega_\mu \cdot l`$) is **exactly homogeneous of degree two** in $`(\beta, g)`$. Because the exact $`\beta`$-parametrization eliminates unsuppressed $`\lvert\beta\rvert^3\lvert\beta_t\rvert`$ remainders, the joint smooth scale variation $`(\beta, g) \mapsto (\lambda\beta, \lambda g)`$ at fixed $`\chi`$ (cut off by $`\lambda = 1 + \delta\eta(y/R)`$, where $`\beta \wedge \beta = 0`$ kills the boundary cutoff term in $`A_\mu^*`$) yields stationarity $`0 = 2[\mathcal{B}] + O_a(\varepsilon X^2)`$, hence*

```math
\lvert\mathcal{A}\rvert \le C_a \varepsilon X^2.
```

3. *(Spatial-stress/energy identities, complete exclusion, and window-disagreement dichotomy.) From the exact pointwise identity $`s^2(\rho - 1/s) - (s - d) = [(d - s)^2 + s^2(\det A - 1)]/d`$ and the integrated momentum balance $`[L^{\mathsf{T}}\Lambda L] + \mathcal{A} I_3 = v \otimes P_c`$ ($`v \cdot P_c = G_x + 3\mathcal{A}`$), linear remainders cancel identically and yield*

```math
s^2 E_c = G_x + O_a(\varepsilon G_x), \qquad v \cdot P_c = G_x + O_a(\varepsilon G_x), \qquad I = W + \mathcal{A} - v \cdot P_c = W - G_x + O_a(\varepsilon G_x).
```

   *Whenever the period-averaged excess axial charge converges to a single limit across all smooth compactly supported windows $`\chi_0(y/R)`$ equal to $`1`$ near the origin ($`P_c = v E_c`$; automatically unneeded at $`v = 0`$ since $`G_x + 3\mathcal{A} = 0`$), it follows that $`(1 - \lvert v\rvert^2/s^2) G_x \le C_a\varepsilon G_x`$, forcing $`G_x = 0`$ and hence $`N \equiv N_{\mathrm{bg}}`$. If window agreement is dropped, then every hypothetical weak non-trivial cycle at fixed gap $`\delta > 0`$ obeys the strictly positive dichotomy*

```math
C = \frac{v \cdot (P_c - v E_c)}{a(s^2 - \lvert v\rvert^2)} = \frac{G_x}{a s^2}\bigl(1 + O_{a,\delta}(\varepsilon)\bigr) > 0,
```

   *so weak-jet cycles with window agreement can approach non-triviality only by collapsing onto the acoustic boundary $`s^2 - \lvert v\rvert^2 = O_a(\varepsilon)`$.*

**Theorem 2.2 (Finite-Tilt Curvature-Moment Obstruction, Separation Recoil Floor, and Non-Periodic Energy-Deficit Wake):**
*Drop the small-amplitude assumption (allowing the instantaneous axis to reach $`-e_3`$).*

1. *(Exact single-slice momentum-energy bound and curvature-moment identity.) If a compactly supported deviation from the rotor returns as a whole after time $`T`$ with spatial shift $`v T`$, finite propagation speed inside the light cone implies $`\frac{d}{dt}\int x(\rho - 1/s) = \int S = P`$ and hence $`P = v E`$ ($`E = W + a Q`$). On any slice with $`p = \lvert\Pi\rvert > 0`$, setting $`T_1 = \Pi/p`$, $`b_0 = N \times T_1`$, and $`A_i^0 = T_1 \cdot \partial_i N`$ gives*

```math
S = -p A^0, \qquad \partial_i A_j^0 - \partial_j A_i^0 = -b_0 \cdot (\partial_i b_0 \times \partial_j b_0),
```

   *and on any compactly supported axisymmetric slice on the half-plane $`(r, z)`$, integration by parts yields the second radial curvature-moment identity*

```math
P_z = -\pi\int r^2\Bigl\{p\,b_0 \cdot (b_{0,r} \times b_{0,z}) + p_z A_r^0 - p_r A_z^0\Bigr\}\,dr\,dz.
```

   *For any smooth compact triad profile with constant $`p = q_b`$ and non-zero $`P_1`$, spatial dilation $`x \mapsto x/\lambda`$ scales $`P_\lambda = \lambda^2 P_1`$ while $`E_\lambda = \lambda^3\int(\sqrt{s^{-2} + \lambda^{-2} U_2 + \lambda^{-4} U_4} - s^{-1}) \sim (s\lambda/2)\int U_2`$ ($`U_2 = \lvert L\rvert^2 + \lvert L^{\mathsf{T}}\Pi\rvert^2`$, $`U_4 = \det(L L^{\mathsf{T}})`$). By concavity of the square root, exact whole-state return at any $`\lvert v\rvert \le s`$ is ruled out whenever*

```math
\lambda\lvert P_1\rvert > \frac{s^2}{2}\int\bigl(U_2 + \lambda^{-2} U_4\bigr),
```

   *and if waves separate leaving a consistent cycle with $`P_c = v E_c`$, the outgoing remainder must carry at least $`\lvert P_{\mathrm{out}} - v E_{\mathrm{out}}\rvert \ge \lvert P\rvert - s\lvert E\rvert`$ (realized explicitly by smooth $`b_0`$ degree $`(-1)`$ axisymmetric quaternion data).*

2. *(Non-periodic wake floor and mandatory sub-background energy-deficit theorem.) Without assuming periodicity, recurrence, or small amplitude, let a smooth solution have initial deviation supported in $`B_{R_0}`$ with initial energy moment $`M_0 = \int x e(0, x)\,dx`$ ($`e = \rho - 1/s = w + a\delta q`$). From $`\rho \ge \sqrt{1 + \lvert\Pi\rvert^2}`$, pointwise $`w \ge s^2 e^2/(2\rho)`$ and $`(1 - a)\rho \le w + s`$, yielding $`\int_{B_R(c)} \lvert e\rvert \le M_R = \sqrt{2 W(W + s\frac{4\pi}{3} R^3)}/(s\sqrt{1 - a})`$. For any moving center $`\lvert c(t)\rvert \le u t + c_0`$ ($`0 \le u \le 1`$) and radius $`R`$,*

```math
\int_{\lvert x - c\rvert > R}(w + a\lvert\delta q\rvert) \ge \int_{\lvert x - c\rvert > R}\lvert e\rvert \ge \frac{\lvert M_0 + t P - c E\rvert - R M_R}{R_0 + t + \lvert c\rvert},
```

   *so along any global smooth evolution and any $`R(t) = o(t^{2/5})`$, $`\liminf_{t \to \infty}\int_{\lvert x - c(t)\rvert > R(t)} \lvert e\rvert \ge (\lvert P\rvert - u\lvert E\rvert)_+/(1 + u)`$. Globally without selecting any center, $`\lvert M_0 + t P\rvert \le (R_0 + t)\int\lvert e\rvert`$ forces*

```math
\int(-e)_+ \ge \frac{1}{2}\left(\frac{\lvert M_0 + t P\rvert}{R_0 + t} - E\right)_+, \qquad \int(-\delta q)_+ \ge a^{-1}\int(-e)_+.
```

   *In particular, for every slice with $`p = q_b`$ (where $`e(0, x) \ge 0`$ everywhere initially), $`M_0 = 0`$, and $`\lvert P\rvert > E > 0`$, a region of strictly sub-background energy density $`e = \rho - 1/s < 0`$ (and forced negative axial charge excess) must develop by every smoothly reached time $`t > t_* = R_0 E/(\lvert P\rvert - E)`$.*

### Tier II — Primary-Archive Verified Numerical Certificates (Tables 1–2)

At $`a = 0.25`$ ($`s = \sqrt{15}/4`$, $`q_b = 1/\sqrt{15}`$), Table 1 binds the verbatim local weak-jet and joint scale-variation residuals of `packet_318/TABLES.md` (and independently recomputed via complex-step differentiation and 4th-order finite differences in `verify_paper_lxxxv.py`): in mode `0` ($`Y \sim \varepsilon`$) all terms scale proportionally, whereas in mode `1` ($`Y \sim \varepsilon^3`$, finite axis tilt $`\beta \sim \varepsilon`$) the internal-area ratio $`\lvert 2 a A_t^*\rvert/Y^2`$ grows `4×` per halving of $`\varepsilon`$ (proving it cannot be discarded by smallness of $`\beta`$) while the exact scale-variation residual $`\lvert F_\lambda - \mathcal{B}_\lambda\rvert/Y^2`$ halves linearly as $`O(\varepsilon)`$. Table 2 binds the 96-node Gauss–Legendre 2D quadrature of the smooth compactly supported axisymmetric $`p = q_b`$ ring family ($`R \in \{18, 28, 40\}`$, positive degree $`(-1)`$ vs. trivial degree-`0` modes, $`R_0 = 2.6 R`$).

*Table 1. Local weak-jet expansion and joint scale-variation residuals normalized by $`Y^2`$ at $`a = 0.25`$ (verbatim `packet_318/TABLES.md` + independent pure-stdlib complex-step/FD recomputation: geodesic error $`\le 5.552 \times 10^{-17}`$, two-point difference identity $`\le 2.169 \times 10^{-19}`$, scale-homogeneity error $`\le 1.388 \times 10^{-17}`$, 4th-order derivative error $`\le 8.647 \times 10^{-13}`$).*

| Mode | $`\varepsilon`$ | $`\min D`$ | $`\lvert F - \mathrm{phase} - \mathcal{B}\rvert / Y^2`$ | $`\lvert F_\lambda - \mathcal{B}_\lambda\rvert / Y^2`$ | $`\lvert 2 a A_t^*\rvert / Y^2`$ |
|---|---|---|---|---|---|
| `0` | `0.1` | `0.9264482067` | `0.02497982001` | `0.05267307335` | `0.02414687355` |
| `0` | `0.05` | `0.9243400332` | `0.0127794794` | `0.02703385316` | `0.02414687355` |
| `0` | `0.025` | `0.9285218805` | `0.006463723815` | `0.01370222033` | `0.02414687355` |
| `1` | `0.1` | `0.9370601362` | `0.01626409835` | `0.03228707995` | `2.414687355` |
| `1` | `0.05` | `0.9374439151` | `0.008212222296` | `0.01636579239` | `9.65874942` |
| `1` | `0.025` | `0.93749294` | `0.00411975024` | `0.00822514347` | `38.63499768` |

*Table 2. Axisymmetric finite-tilt $`p = q_b`$ initial-slice quadrature (`96` Gauss–Legendre nodes per interval, $`a = 0.25`$, $`R_0 = 2.6\lvert\mathrm{Mode}\rvert`$) verifying Theorem 2.2's curvature-moment identity, scale-separation concavity margin $`P_z - \frac{1}{2} s^2\int(U_2 + U_4)`$, and energy-deficit onset time $`t_* = R_0 E/(P_z - E)`$ (verbatim `packet_318/TABLES.md` + independent pure-stdlib 64-vs-96 GL recomputation: quadrature gap $`\le 1.900 \times 10^{-14}`$, curvature-moment error $`\le 1.194 \times 10^{-14}`$, axis-degree error $`\le 1.045 \times 10^{-14}`$, energy-split error $`\le 1.020 \times 10^{-10}`$).*

| Mode | $`E`$ | $`Q`$ | $`P_z`$ | $`\deg b_0`$ | Curv. $`P_z`$ | $`P_z / E`$ | $`P_z - s E`$ | Concav. Margin | Onset $`t_*`$ |
|---|---|---|---|---|---|---|---|---|---|
| `18` | `3130.319542` | `-6243.83267` | `3308.729505` | `-1` | `3308.729505` | `1.056994169` | `277.8106406` | `224.6450553` | `821.1366269` |
| `-18` | `0` | `-6227.797321` | `0` | `0` | `0` | — | `0` | `0` | — |
| `28` | `4836.399218` | `-24838.45737` | `8004.334787` | `-1` | `8004.334787` | `1.655019453` | `3321.51138` | `3288.013977` | `111.1417374` |
| `-28` | `0` | `-24774.69386` | `0` | `0` | `0` | — | `0` | `0` | — |
| `40` | `6765.756117` | `-79676.84396` | `16326.60732` | `-1` | `16326.60732` | `2.413123831` | `9775.692131` | `9753.792186` | `73.59581496` |
| `-40` | `0` | `-79472.44782` | `0` | `0` | `0` | — | `0` | `0` | — |

---

<a id="p319"></a>
## 3. Oblique Acoustic-Section Observables, Window-Shape Bounds, Radiation-Surface Zeros, and Finite-Amplitude Energy Positivity (Package 319)

### Tier I — Exact Continuum Results

**Theorem 3.1 (Oblique Acoustic-Section Observables, Window-Shape Hyperplane vs. Convex-Mask Trapping, and Uniform $`O(1/R)`$ Phase Decay):**
*Let $`N(t, x) = R_3(at) m(t, x - vt)`$ be any finite-amplitude smooth localized subsonic relative cycle ($`\lvert v\rvert < s`$, finite period-bounded work $`W`$, uniform convergence to $`e_1`$ with first derivatives; no smallness, spatial symmetry, or pole exclusion). Then $`[B] = v \otimes P_c`$, $`[F] = v W`$, and $`P_c - a J_c = v W`$ ($`D_c = J_c - v Q_c = (P_c - v E_c)/a`$, parallel to $`v`$ whenever $`v \neq 0`$), and:*

1. *(Extension-free oblique acoustic-section theorem.) For any spatial unit vector $`e`$ and real offset $`b`$, define the ordered ray-then-transverse integral on the acoustic characteristic hyperplane $`t - e \cdot x/s = b`$:*

```math
\mathcal{R}_e[g](b) = s\int_{e^\perp} d^2z\,\lim_{L_\pm \to \infty}\int_{-L_-}^{L_+} g\bigl(t, z + s(t - b) e\bigr)\,dt.
```

   *Along every ray, the linear tail subtractions in $`(q - q_b) - e \cdot j/s`$ and $`e \cdot S - e^{\mathsf{T}} T^+ e/s`$ are exact total derivatives $`(D_t + s e \cdot \nabla) f`$ whose endpoints vanish as $`L_\pm \to \infty`$ because $`\lvert v\rvert < s`$. In Fourier space, $`(s^2\lvert k\rvert^2 - \nu^2)\hat{f}_n(k) = i s^3(\nu\hat{r}_n(k) - k \cdot \hat{h}_n(k))`$ ($`\nu = n\omega + v \cdot k`$) forces $`\hat{r}_n(k_n) - e \cdot \hat{h}_n(k_n)/s = 0`$ on $`k_n = n\omega e/(s - e \cdot v)`$ for every $`n \neq 0`$ (else $`\hat{f}_n \notin L^2`$). Hence for each $`e`$ and almost every $`b`$, all three readings are finite, independent of $`b`$, and satisfy*

```math
M(e) = \mathcal{R}_e[q - q_b - e \cdot j/s] = \frac{Q_c - e \cdot J_c/s}{1 - e \cdot v/s} = Q_c - \frac{e \cdot D_c}{s - e \cdot v}, \qquad K_P(e) = \mathcal{R}_e[e \cdot S - e^{\mathsf{T}} T^+ e/s] = e \cdot P_c, \qquad K_W(e) = \mathcal{R}_e[w - e \cdot F/s] = W,
```

   *with exact cross-consistency $`(s - e \cdot v) a M(e) = a s Q_c + e \cdot v\,W - K_P(e)`$, recovering $`Q_c = \frac{1}{2}[(1 - e \cdot v/s) M(e) + (1 + e \cdot v/s) M(-e)]`$ and $`e \cdot D_c = -[(s^2 - (e \cdot v)^2)/(2s)](M(e) - M(-e))`$ uniquely even for unknown $`v`$ from full angular sampling.*

2. *(Window-shape affine hyperplane versus convex-mask trapping.) Let $`\chi_R(y) = \chi(y/R)`$ be any smooth compactly supported window equal to $`1`$ near the origin, $`B_0 = I - v v^{\mathsf{T}}/s^2`$, $`G_B = (4\pi\sqrt{\det B_0}\,\lvert B_0^{-1/2} y\rvert)^{-1}`$, and $`U_\chi = \langle\nabla^2 G_B, \chi\rangle`$. Then the raw period-averaged moving-window limits satisfy*

```math
Q[\chi] = Q_c + s^{-2} v^{\mathsf{T}} U_\chi D_c, \qquad P[\chi] = P_c + a U_\chi D_c, \qquad E[\chi] = W + a Q[\chi].
```

   *Under radial deformation $`\exp h(\hat{\xi})`$ in $`\xi = B_0^{-1/2} y`$ (where $`\hat{\xi} = \xi/\lvert\xi\rvert`$), $`\Delta U_\chi = B_0^{-1/2}(\frac{1}{4\pi}\int_{S^2} (3\hat{\xi}\hat{\xi}^{\mathsf{T}} - I) h(\hat{\xi})\,d\hat{\xi}) B_0^{-1/2}`$ realizes every symmetric traceless matrix (via $`h(\hat{\xi}) = \frac{5}{2}\hat{\xi}^{\mathsf{T}} A\hat{\xi}`$), so whenever $`D_c \neq 0`$, centrally symmetric star-shaped windows sweep out the entire affine hyperplane $`a s^2 Q[\chi] - v \cdot P[\chi] = a s^2 Q_c - v \cdot P_c`$ (allowing arbitrary raw charge sign and spurious transverse momentum). Conversely, if $`0 \le \chi \le 1`$ and every non-empty superlevel set of $`\chi`$ is **convex and centrally symmetric** about the origin, monotone triangular quantile transport on $`A = K \cap (B + u)`$ proves $`\lvert (A - A)/2\rvert \ge \lvert A\rvert`$ without boundary smoothness, forcing*

```math
\mathcal{N} = -B_0^{1/2} U_\chi B_0^{1/2} \succeq 0, \qquad \mathrm{tr}\,\mathcal{N} = 1, \qquad Q[\chi] = Q_c - C\,n^{\mathsf{T}}\mathcal{N} n \in \bigl[\min(Q_c, Q_c - C),\, \max(Q_c, Q_c - C)\bigr],
```

   *where $`C = v \cdot D_c/(s^2 - \lvert v\rvert^2)`$ and $`n = v/\lvert v\rvert`$ ($`v \neq 0`$), with endpoints attained by prolate/oblate ellipsoidal limits and vector momentum bound $`\lvert z_0 - d_0/2\rvert \le \lvert d_0\rvert/2`$ ($`d_0 = B_0^{-1/2} D_c`$, $`z_0 = B_0^{1/2}(P_c - P[\chi])/a`$). Moreover, for any fixed smooth $`\chi`$, the instantaneous deviation of raw window charge, momentum, and work from their own period average at the same $`R`$ decays uniformly over internal phase as $`O(1/R)`$.*

**Theorem 3.2 (Family First Variation, Characteristic Radiation-Surface Zeros, Separation Recoil Budget, and Finite-Amplitude $`s^2 \ge 1/3`$ Energy Positivity):**
*Under the hypotheses of Theorem 3.1:*

1. *(First variation and radiation-surface zeros.) Defining $`\mathcal{A} = \omega\mathcal{I} + v \cdot P_c - W = -[(L n)^{\mathsf{T}}\Lambda (L n)] < 0`$ for every unit $`n \perp v`$ (non-constant profile), any smooth $`H^1`$-admissible family of exact cycles obeys*

```math
d\mathcal{A} = Q_c\,da + P_c \cdot dv + \mathcal{I}\,d\omega, \qquad dW = \omega\,d\mathcal{I} + v \cdot dP_c - Q_c\,da.
```

   *Finite work forces exact vanishing of the phase source on $`s^2\lvert k\rvert^2 = (n\omega + v \cdot k)^2`$ for every $`n \neq 0`$ and, writing the $`L^1`$-integrable height-channel source densities $`U = \Pi_3 - D_t Z/s`$, $`B'_i = (\Lambda N_i)_3 - s\partial_i Z`$, and $`C' = (\Pi \cdot V - \mathrm{tr}(L^{\mathsf{T}}\Lambda L) - a^2/s) Z`$ for the global height $`Z = N_3`$, exact vanishing of the height source $`s(i\nu\widehat{U}_n + i k_i\widehat{B}'_{i,n} - \widehat{C}'_n)`$ in $`(a^2 + s^2\lvert k\rvert^2 - \nu^2)\widehat{Z}_n`$ on every non-empty characteristic surface*

```math
\lvert n\rvert\omega \ge a\sqrt{1 - \lvert v\rvert^2/s^2},
```

   *including the exact threshold point $`k = n\omega v/(s^2 - \lvert v\rvert^2)`$ where a non-zero source would diverge as $`\int_0^\delta r^2 r^{-4}\,dr`$.*

2. *(Pointwise finite-amplitude rank positivity and global $`s^2 \ge 1/3`$ energy positivity.) For every admissible finite-amplitude field jet with $`d > 0`$, $`g_x = \rho + d - \mathrm{tr}\,\Lambda`$ and*

```math
Z_* = s^2(\rho - 1/s) - (s - d) - s^2 g_x = a^2 d + s^2\mathrm{tr}\,\Lambda - 2s \ge \begin{cases} (d - s)^2/d, & 0 < d \le 1,\\ (1 - s)^2, & d \ge 1, \end{cases}
```

   *with $`Z_* \ge 0`$ everywhere, equality iff $`d = s`$ (attained sharply on rank-one jets $`\lvert V\rvert^2 = a^2 + \lvert L\rvert^2`$), and no small-amplitude remainder. Combining $`s^2 E_c = \mathcal{A} + s^2 G_x + [Z_*]`$ with $`G_x + 3\mathcal{A} = v \cdot P_c`$ yields the exact global finite-amplitude identity*

```math
(3 s^2 - \lvert v\rvert^2) E_c = (3 s^2 - 1) G_x + a v \cdot D_c + 3[Z_*].
```

   *Consequently, for every $`s^2 \ge 1/3`$ ($`0 < a \le \sqrt{2/3}`$), every non-constant smooth subsonic relative cycle with window agreement ($`D_c = 0`$, or $`v = 0`$ unconditionally) satisfies $`G_x > 0`$, $`[Z_*] > 0`$, and strictly positive ordinary excess energy*

```math
E_c = W + a Q_c > 0.
```

3. *(Weak-wave separation recoil budget and nonpositive-charge work ceiling.) If a compactly supported preparation with conserved laboratory budgets $`(W_0, P_0, Q_0)`$ separates cleanly into a single relative cycle inside expanding balls $`R_j \to \infty`$ plus uniformly small exterior waves with a global exterior phase lift matching $`f`$ on the boundary, then $`s\lvert p_{\mathrm{ext}}\rvert \le w_2`$ gives*

```math
W_0 - W \ge s\lvert P_0 - P_c\rvert, \qquad \lvert P_0 - v(W + a Q_c) - a D_c\rvert \le (W_0 - W)/s.
```

   *When $`s^2 \ge 1/3`$ and $`D_c = 0`$ ($`P_c = v E_c`$), for $`v \neq 0`$ this forces*

```math
a s\lvert v\rvert Q_c \ge s\lvert P_0\rvert - W_0 + (1 - s\lvert v\rvert) W.
```

   *Hence $`Q_c \le 0`$ is strictly impossible whenever $`W_0 \le s\lvert P_0\rvert`$ (and no non-empty $`v = 0, D_c = 0`$ remnant can form at all in that budget), while for $`W_0 > s\lvert P_0\rvert`$ any $`Q_c \le 0`$ cycle must obey the strict work ceiling $`W \le (W_0 - s\lvert P_0\rvert)/(1 - s\lvert v\rvert)`$ and $`-W/a < Q_c \le 0`$.*

### Tier II — Primary-Archive Verified Numerical Certificates (Tables 3–5)

At $`a = 0.25`$ ($`v = 0.45`$, $`\omega = 0.8`$, $`Q_c = -2`$, $`D_c = 0.7 e_z`$, $`W = 3`$), Tables 3–5 bind all three primary suites inside `packet_319/raw/controls.json`: Table 3 verifies $`\tau`$-invariance of the oblique-plane observables $`M(e), K_W(e), K_P(e)`$ versus the $`\tau`$-dependent density-only integral across all 10 $`(\mu, \tau)`$ cases at `48`-node Gauss–Hermite quadrature; Table 4 verifies exact endpoint cancellation across `16`- and `32`-node Gauss–Legendre quadrature; and Table 5 verifies the finite-amplitude rank-positivity inequality $`Z_* \ge (d - s)^2/d`$ (for $`d \le 1`$) or $`(1 - s)^2`$ (for $`d \ge 1`$) across all 19 jet cases (`0..3` saturating $`Z_* = 0`$ at $`d = s`$, `4..18` large-amplitude rank-two jets). Independently, `verify_paper_lxxxv.py` confirms the 48-node Gauss–Legendre convex-ellipsoid formula $`C_\eta`$ and ball formula $`C_1 = ((s/v)\mathrm{atanh}(v/s) - 1)/(a v)`$ to $`\le 9.881 \times 10^{-15}`$ and $`\le 1.777 \times 10^{-15}`$.

*Table 3. Oblique acoustic-section ray observables at `48`-node Gauss–Hermite quadrature (`packet_319/raw/controls.json`, $`a = 0.25`$, $`v = 0.45`$, $`\omega = 0.8`$; `n = 24` error $`\le 4.441 \times 10^{-16}`$, `n = 48` error $`\le 8.882 \times 10^{-16}`$, coupling error $`\le 6.662 \times 10^{-16}`$, density-only error $`\le 4.441 \times 10^{-16}`$).*

| $`\mu`$ | $`\tau`$ | $`M(e)`$ | $`K_W(e)`$ | $`K_P(e)`$ | Density-Only | Max Abs. Err. |
|---|---|---|---|---|---|---|
| `-1` | `0.2` | `-0.871845798` | `3` | `-1.525` | `-1.417742624` | `4.44089e-16` |
| `-1` | `1.7` | `-0.871845798` | `3` | `-1.525` | `-1.686600854` | `6.66134e-16` |
| `-0.6` | `0.2` | `-1.224709689` | `3` | `-0.915` | `-1.603094898` | `4.44089e-16` |
| `-0.6` | `1.7` | `-1.224709689` | `3` | `-0.915` | `-1.804474876` | `2.22045e-16` |
| `0` | `0.2` | `-2` | `3` | `0` | `-2` | `0` |
| `0` | `1.7` | `-2` | `3` | `0` | `-2` | `0` |
| `0.6` | `0.2` | `-3.374873934` | `3` | `0.915` | `-2.694584434` | `4.44089e-16` |
| `0.6` | `1.7` | `-3.374873934` | `3` | `0.915` | `-2.289816835` | `4.44089e-16` |
| `1` | `0.2` | `-5.087337875` | `3` | `1.525` | `-3.597046577` | `8.88178e-16` |
| `1` | `1.7` | `-5.087337875` | `3` | `1.525` | `-2.879906279` | `8.88178e-16` |

*Table 4. Finite-segment ray endpoint boundary cancellation (`packet_319/raw/controls.json`, $`n \in \{16, 32\}`$, $`f(u) = e^{-u^2/2}`$ integrated from $`-2.5`$ to $`t_{\mathrm{end}}`$; `n = 16` error $`\le 2.776 \times 10^{-16}`$, `n = 32` and pure-stdlib GL recomputation error $`\le 2.665 \times 10^{-15}`$).*

| $`n`$ | $`t_{\mathrm{end}}`$ | Charge Endp. | Mom. Endp. | Exact Charge | Exact Mom. | Max Abs. Err. |
|---|---|---|---|---|---|---|
| `16` | `-2` | `0.1006888636` | `-0.02437289323` | `0.1006888636` | `-0.02437289323` | `0` |
| `32` | `-2` | `0.1006888636` | `-0.02437289323` | `0.1006888636` | `-0.02437289323` | `0` |
| `16` | `0.25` | `1.019351371` | `-0.2467456802` | `1.019351371` | `-0.2467456802` | `2.22045e-16` |
| `32` | `0.25` | `1.019351371` | `-0.2467456802` | `1.019351371` | `-0.2467456802` | `2.66454e-15` |
| `16` | `1.5` | `0.3092498737` | `-0.07485747566` | `0.3092498737` | `-0.07485747566` | `2.77556e-16` |
| `32` | `1.5` | `0.3092498737` | `-0.07485747566` | `0.3092498737` | `-0.07485747566` | `2.55351e-15` |

*Table 5. Finite-amplitude pointwise rank-positivity and sharpness jet verification (`packet_319/raw/controls.json`, all `19` cases at $`a = 0.25`$; cases `0–3` saturate $`Z_* = 0`$ at $`d = s`$ to $`\le 8.882 \times 10^{-16}`$, spectral error $`\le 1.066 \times 10^{-14}`$, rank identity error $`\le 4.441 \times 10^{-16}`$, convex-ellipsoid formula match $`\le 9.881 \times 10^{-15}`$).*

| Case $`i`$ | $`d`$ | $`\rho`$ | $`g_x`$ | $`\mathrm{tr}\,\Lambda`$ | $`Z_*`$ | Pointwise Floor |
|---|---|---|---|---|---|---|
| `0` | `0.9682458366` | `1.032795559` | `0` | `2.001041396` | `2.081668171e-16` | `0` |
| `1` | `0.9682458366` | `1.290994449` | `0.2581988897` | `2.001041396` | `2.498001805e-16` | `0` |
| `2` | `0.9682458366` | `2.065591118` | `1.032795559` | `2.001041396` | `-2.220446049e-16` | `0` |
| `3` | `0.9682458366` | `3.356585567` | `2.323790008` | `2.001041396` | `8.881784197e-16` | `5.092075247e-32` |
| `4` | `0.833509557` | `1.500317203` | `0.1684885565` | `2.165338203` | `0.1456072396` | `0.02178003225` |
| `5` | `0.6972346536` | `2.011656785` | `0.4676359712` | `2.241255467` | `0.208262493` | `0.1053405205` |
| `6` | `0.3873550069` | `3.972871866` | `0.9891817396` | `3.371045133` | `1.248072827` | `0.8711237753` |
| `7` | `1.303474802` | `1.316641214` | `0.546154266` | `2.07396175` | `0.0893146427` | `0.001008326896` |
| `8` | `1.376183799` | `1.461541907` | `0.7156237688` | `2.122101937` | `0.1389903803` | `0.001008326896` |
| `9` | `1.402520548` | `1.64411396` | `0.9018424071` | `2.1447921` | `0.1619084552` | `0.001008326896` |
| `10` | `1.344591396` | `1.856209003` | `0.8214154506` | `2.379384948` | `0.3782186782` | `0.001008326896` |
| `11` | `1.243870742` | `2.238967336` | `0.9828032925` | `2.500034786` | `0.4850328603` | `0.001008326896` |
| `12` | `1.0696096` | `3.086030503` | `1.967012349` | `2.188627754` | `0.1821974464` | `0.001008326896` |
| `13` | `0.6032484473` | `6.187163562` | `0.6558927347` | `6.134519275` | `3.852323175` | `0.2208428297` |
| `14` | `1.974532478` | `1.99447725` | `1.497764023` | `2.471245705` | `0.5037094552` | `0.001008326896` |
| `15` | `2.026208613` | `2.151884654` | `1.6830244` | `2.495068866` | `0.529273427` | `0.001008326896` |
| `16` | `2.094611598` | `2.455422257` | `1.740833968` | `2.809199887` | `0.8280464454` | `0.001008326896` |
| `17` | `2.030894244` | `2.80365038` | `1.758319846` | `3.076224779` | `1.074399947` | `0.001008326896` |
| `18` | `1.807675322` | `3.253815579` | `2.707917153` | `2.353573747` | `0.3829634227` | `0.001008326896` |

---

<a id="p320"></a>
## 4. Operational Inertia, Free-Recoil Action Floor, Exact Planar Moving Breathers with Opposite Slopes, and Slice-Kick Convexity (Package 320)

### Tier I — Exact Continuum Results

**Theorem 4.1 (Open-Region Centroid Law, Three Operational Inertias, Longitudinal Current-Derivative Sign Criterion, and Free-Recoil Action-Loss Floor):**
*On the fixed live rotor $`0 < a < 1`$ ($`s = \sqrt{1 - a^2}`$) in open three-dimensional space:*

1. *(Non-closed open-region centroid law.) For any smooth translating domain $`\Omega(t)`$ moving at velocity $`U(t)`$ with $`W_\Omega = \int_\Omega w > 0`$, $`P_\Omega = \int_\Omega p`$, $`J_\Omega = \int_\Omega h`$, work centroid $`X = W_\Omega^{-1}\int_\Omega x w`$, $`u = \dot{X}`$, and boundary work flux $`b = (F - U w) \cdot n`$, the exact local conservation laws $`\partial_t p_i + \partial_j B_{ji} = 0`$, $`w_t + \mathrm{div}\,F = 0`$, $`F = p - a h`$ imply*

```math
W_\Omega \dot{X} = P_\Omega - a J_\Omega - \oint_{\partial\Omega} (x - X) b, \qquad W_\Omega \dot{u} = -\oint_{\partial\Omega}(B^{\mathsf{T}} n - p\,U \cdot n) - a\dot{J}_\Omega - \partial_t\oint_{\partial\Omega}(x - X) b + u\oint_{\partial\Omega} b,
```

   *which does not close on $`X`$ even when $`\dot{P}_\Omega = 0`$ and $`\oint b = 0`$.*

2. *(Three operational inertias and longitudinal current-derivative criterion.) On a smooth subsonic 3D cycle family at fixed $`a`$, $`dW = v \cdot dP_c + \omega\,d\mathcal{I}`$ yields the constant-action and constant-frequency inverse inertia tensors*

```math
K_{\mathcal{I}} = \left(\frac{\partial v}{\partial P_c}\right)_{\mathcal{I}} = W_{PP}, \qquad K_\omega = K_{\mathcal{I}} - \frac{W_{P\mathcal{I}} W_{\mathcal{I}P}}{W_{\mathcal{I}\mathcal{I}}} \quad (W_{\mathcal{I}\mathcal{I}} \neq 0),
```

   *while rigid spatial rotation of a single moving cycle ($`u = \lvert v\rvert > 0`$, $`n = v/u`$, $`P_c = P_\parallel n`$) fixes the exact transverse inertia without varying speed magnitude:*

```math
M_\perp = \frac{P_\parallel}{u} = W + a Q_c + \frac{a(n \cdot D_c)}{u},
```

   *which equals $`E_c > 0`$ whenever $`D_c = 0`$ and $`s^2 \ge 1/3`$ (Theorem 3.2(2)). Differentiating $`P = v W + a J`$ along a fixed longitudinal axis ($`P = P_{c,z}`$, $`J = [h_z]`$, $`D = J - v Q_c`$) gives $`W\,dv = (1 - v^2) dP - a\,dJ - v\omega\,d\mathcal{I}`$ and $`E_c\,dv = (1 - v^2) dP - a(dD + v\,dQ_c) - v\omega\,d\mathcal{I}`$; hence at fixed action,*

```math
\left(\frac{\partial v}{\partial P}\right)_{\mathcal{I}} < 0 \quad \Longleftrightarrow \quad a\left(\frac{\partial J}{\partial P}\right)_{\mathcal{I}} > 1 - v^2.
```

   *In particular, on any branch with $`s^2 \ge 1/3`$, $`D = 0`$, $`dQ_c = 0`$, and $`d\mathcal{I} = 0`$, longitudinal inertia is strictly positive: $`M_\parallel = E_c/(1 - v^2) > 0`$.*

3. *(Free-recoil action-loss floor.) Comparing an incoming and outgoing exact subsonic 3D cycle on the same rotor separated by weak waves ($`s\lvert P_{\mathrm{w}}\rvert \le W_{\mathrm{w}}`$), asymptotic additivity of $`W`$ and $`P_c`$ implies the first two inequalities below; moreover, whenever the two asymptotic states are connected by a smooth segment in joint branch coordinates $`(P_c, \mathcal{I})`$ with segment-averaged derivatives $`\bar{v}`$ and $`\bar{\omega}`$ satisfying $`\Delta W = \bar{v} \cdot \Delta P_c + \bar{\omega}\,\Delta\mathcal{I}`$, the third inequality follows:*

```math
2 W_{\mathrm{in}} \ge s\lvert\Delta P_c\rvert + \Delta W, \qquad 2 W_{\mathrm{out}} \ge s\lvert\Delta P_c\rvert - \Delta W, \qquad 2 W_{\mathrm{in}} - \bar{\omega}\,\Delta\mathcal{I} \ge (s - \sup\lvert v\rvert)\lvert\Delta P_c\rvert.
```

   *Consequently, along any smooth constant-action branch with $`\lvert v\rvert \le s - \delta`$, purely radiative recoil ($`W_{\mathrm{in}} = 0`$) is strictly impossible ($`\Delta P_c = 0`$) regardless of the sign of $`W_{PP}`$; any spontaneous recoil ($`W_{\mathrm{in}} = 0`$) forces first-order internal action loss $`-\bar{\omega}\,\Delta\mathcal{I} \ge (s - \sup\lvert v\rvert)\lvert\Delta P_c\rvert`$, and rotating direction at constant speed magnitude requires incoming wave work $`W_{\mathrm{in}} \ge \frac{1}{2} s\lvert\Delta P_c\rvert`$.*

**Theorem 4.2 (Exact Planar Moving Breathers, Characteristic Phase-Closing Fronts, Opposite-Slope Realization at Identical $`(Q, W, v, S=0)`$, and Instantaneous Kick Convexity):**

1. *(Exact planar moving breather family.) On one open spatial axis $`x`$ (uniform along two transverse periodic coordinates; all integrals per unit transverse area), rescale $`T = a t`$, $`X_{\mathrm{pl}} = a x/s`$ and reconstruct an oriented orthonormal triad $`(n, e, h_{\mathrm{tri}} = n \times e)`$ from any solution of $`\Theta_{TT} - \Theta_{X_{\mathrm{pl}}X_{\mathrm{pl}}} + \sin\Theta\cos\Theta = 0`$ via $`n_T = \cos\Theta\,e`$, $`n_{X_{\mathrm{pl}}} = \sin\Theta\,h_{\mathrm{tri}}`$, $`e_T = -\cos\Theta\,n + \Theta_{X_{\mathrm{pl}}} h_{\mathrm{tri}}`$, $`e_{X_{\mathrm{pl}}} = \Theta_T h_{\mathrm{tri}}`$. Every such map solves the full $`\mathcal{L}_0`$ Euler–Lagrange equations with $`d = (s^2 + a^2\sin^2\Theta)/s \ge s`$, $`\rho = 1/s`$, and $`S = 0`$ identically pointwise. For any $`0 < k < 1`$ ($`\Omega = \sqrt{1 - k^2}`$) and $`\lvert b\rvert < 1`$ ($`\gamma = (1 - b^2)^{-1/2}`$, $`l = \gamma b`$, $`D_0 = k^2 + l^2`$), the boosted breather angle*

```math
\tau = \gamma(T - b X_{\mathrm{pl}}), \qquad \xi = \gamma(X_{\mathrm{pl}} - b T), \qquad \Theta = 2\arctan\!\left(\frac{k\sin(\Omega\tau)}{\Omega\cosh(k\xi)}\right)
```

   *reconstructs (with left asymptotic rotor $`R_3(T) e_1`$) an exact moving relative cycle of speed $`v = s b`$ and angular frequency $`\omega = a\Omega/\gamma`$, with exact physical charge, work, asymptotic phase jump, action, and boundary-term first law (at fixed $`a`$):*

```math
Q = -\frac{4\gamma k}{D_0}, \qquad W = -a Q, \qquad E = P = 0, \qquad \Delta = -4\arctan\!\left(\frac{l}{k}\right), \qquad \mathcal{I} = \frac{4 k\Omega}{D_0}, \qquad dW = \omega\,d\mathcal{I} + v\,dP_* \quad (P_* = q_b\Delta).
```

2. *(Exact characteristic phase-closing fronts and opposite-slope realization.) Choosing two smooth compactly supported characteristic profiles $`A(t + \sigma), B(t - \sigma) \in (0, 1)`$ equal to $`s`$ outside compacts (with primitives $`H_i, G_i`$ of $`i - s, \sqrt{1 - i^2} - a`$ and right limits $`h_i, g_i`$ satisfying the strict circle-concavity admissibility $`s h_i + a g_i < 0`$), the reparametrization*

```math
x = s\sigma + \frac{H_A - H_B}{2}, \qquad T = a t + \frac{G_A + G_B}{2} - \frac{g_B}{2}, \qquad X_{\mathrm{pl}} = a\sigma + \frac{G_A - G_B}{2} + X_0, \qquad g_A - g_B = -2\Delta
```

   *solves unmodified $`\mathcal{L}_0`$ with identical background rotors at both spatial infinities, exact front budgets $`E_i = -h_i/(2s)`$, $`P_A = -s E_A`$, $`P_B = s E_B`$, $`Q_i = a E_i + g_i/2`$, $`W_i = s^2 E_i - a g_i/2`$, and total momentum $`P_{\mathrm{total}} = P_* + (W_B - W_A)/s`$. Setting $`g_A = -\Delta, g_B = \Delta`$ admits both an equal-work protocol ($`W_A = W_B = \delta > 0 \implies P_{\mathrm{total}} = P_*`$) and an equal-energy protocol ($`E_A = E_B = e`$, $`2 s^2 e > a\lvert\Delta\rvert \implies P_{\mathrm{total}} = 0`$). Parametrizing by $`\phi = \arctan(l/k) \in (-\pi/2, \pi/2)`$ and $`R = -Q = \sqrt{\mathcal{I}^2 + 16\cos^2\phi}`$ ($`W = a R`$, $`P_* = -4 a\phi/s`$, $`\omega = a\mathcal{I}/R`$, $`v = 4 s\sin\phi\cos\phi/R`$), the equal-work differential inverse inertias are*

```math
K_{\mathcal{I}} = \left.\frac{\partial v}{\partial P_*}\right|_{\mathcal{I}} = -\frac{s^2}{a R}\left(\cos 2\phi + \frac{16\sin^2\phi\cos^2\phi}{R^2}\right), \qquad K_\omega = -\frac{s^2}{4a}\sqrt{1 - (\omega/a)^2}\cos\phi, \qquad K_Q = -\frac{s^2}{a R}\cos 2\phi.
```

   *At $`R = 4`$ and $`\phi \in \{\pi/6, \pi/3\}`$, two exact cycles on every $`0 < a < 1`$ share identical $`Q = -4`$, $`W = 4a`$, $`v = s\sqrt{3}/4`$, and $`S = 0`$, yet exhibit **strictly opposite constant-action inverse inertias**:*

```math
\phi = \frac{\pi}{6}:\ \left(\mathcal{I},\ \frac{\omega}{a},\ \frac{a K_{\mathcal{I}}}{s^2},\ \frac{a K_\omega}{s^2},\ \frac{a K_Q}{s^2}\right) = \left(2,\ \frac{1}{2},\ -\frac{11}{64},\ -\frac{3}{16},\ -\frac{1}{8}\right),
```

```math
\phi = \frac{\pi}{3}:\ \left(\mathcal{I},\ \frac{\omega}{a},\ \frac{a K_{\mathcal{I}}}{s^2},\ \frac{a K_\omega}{s^2},\ \frac{a K_Q}{s^2}\right) = \left(2\sqrt{3},\ \frac{\sqrt{3}}{2},\ +\frac{5}{64},\ -\frac{1}{16},\ +\frac{1}{8}\right),
```

   *proving that negative axial charge does not fix a universal sign for differential inertia inside $`\mathcal{L}_0`$ (while additional compactly supported characteristic fronts passing over the core leave $`k, b, \omega, \mathcal{I}`$ asymptotically unchanged).*

3. *(Strict convexity of instantaneous fixed $`N`$ momentum kicks.) On any fixed $`N`$ initial slice ($`A = I + L L^{\mathsf{T}}`$), the Hamiltonian density $`\rho = \sqrt{\det A + \Pi^{\mathsf{T}} A \Pi}`$ has strictly positive-definite momentum Hessian*

```math
C = \rho_{\Pi\Pi} = \frac{A}{\rho} - \frac{(A\Pi)(A\Pi)^{\mathsf{T}}}{\rho^3} \succeq \frac{(\det A) A}{\rho^3} > 0.
```

   *Hence any tangent momentum perturbation $`\pi`$ constrained to $`dQ = \int K \cdot \pi = 0`$ and $`dW - v_* dP = \int Y \cdot \pi = 0`$ ($`X = N_z`$, $`Y = N_t - a K + v_* X`$) with $`dP = -\int X \cdot \pi \neq 0`$ incurs a strictly positive second-order work cost $`\frac{1}{2}\int\pi^{\mathsf{T}} C\pi \ge (dP)^2/[2\inf_{\lambda,\mu}\int(X - \lambda K - \mu Y)^{\mathsf{T}} C^{-1}(X - \lambda K - \mu Y)]`$, independent of the sign of the established-branch inverse inertia $`K_{\mathcal{I}}`$ once $`N`$ evolves freely.*

### Tier II — Primary-Archive Verified Numerical Certificates (Tables 6–8)

At $`a = 0.25`$, Tables 6–8 bind all three exact control suites of `packet_320/raw/exact.json` (and independently recompute every RK4 frame ODE trajectory and Gauss–Legendre breather action in pure Python stdlib): Table 6 confirms the frame rotation $`R_3(\Delta)`$, orthogonality, charge $`Q = -4`$, action $`\mathcal{I} \in \{2, 2\sqrt{3}\}`$, and period-averaged $`\mathcal{A} = [s - d] \in \{-0.75, -0.25\}`$ across `2400` and `4800` RK4 steps; Table 7 confirms the exact opposite slopes $`-11/64`$ vs. $`+5/64`$ and `4×` second-order convergence of both the boundary first law and all three inverse inertias; and Table 8 confirms both equal-work ($`P_{\mathrm{total}} = P_*`$) and equal-energy ($`P_{\mathrm{total}} = 0`$) characteristic front closures.

*Table 6. Exact planar moving-breather RK4 frame-ODE (`2400`/`4800` steps) and 12-node Gauss–Legendre action (`48`/`96` phases) reconstruction (`packet_320/raw/exact.json`, $`a = 0.25`$, $`\phi = j\pi/6`$; pure-stdlib RK4 match $`\le 7.772 \times 10^{-15}`$, action match $`\le 6.662 \times 10^{-16}`$; at `4800` steps, rotation error $`\le 3.904 \times 10^{-9}`$, orthogonality error $`\le 6.545 \times 10^{-11}`$, $`Q`$ error $`\le 1.783 \times 10^{-9}`$, $`\mathcal{I}`$ error $`\le 3.565 \times 10^{-9}`$).*

| Branch $`j`$ | Steps | Rot. Err. | Orth. Err. | $`Q`$ | $`\mathcal{I}`$ | $`\mathcal{A} = [s - d]`$ |
|---|---|---|---|---|---|---|
| `1` | `2400` | `1.5103005e-08` | `1.3373193e-09` | `-4.000000033` | `2.000000066` | `-0.75` |
| `1` | `4800` | `1.2610124e-09` | `4.1807224e-11` | `-4.000000002` | `2.000000004` | `-0.75` |
| `2` | `2400` | `1.9796265e-08` | `2.0934248e-09` | `-3.999999985` | `3.464101598` | `-0.25` |
| `2` | `4800` | `3.9033961e-09` | `6.5440764e-11` | `-3.999999999` | `3.464101614` | `-0.25` |
| `-2` | `2400` | `1.9796265e-08` | `2.0934248e-09` | `-3.999999985` | `3.464101598` | `-0.25` |
| `-2` | `4800` | `3.9033961e-09` | `6.5440764e-11` | `-3.999999999` | `3.464101614` | `-0.25` |

*Table 7. Finite-difference opposite-slope verification in units of $`a K/s^2`$ at common $`(Q = -4, W = 1, \lvert v\rvert = s\sqrt{3}/4, S = 0)`$ ($`v = +s\sqrt{3}/4`$ for $`j \in \{1, 2\}`$, $`v = -s\sqrt{3}/4`$ for $`j = -2`$; `packet_320/raw/exact.json`, $`a = 0.25`$; state identities $`\le 1.111 \times 10^{-15}`$, fixed-invariant error $`\le 2.665 \times 10^{-15}`$, first-law error refining `4×` from $`\le 3.451 \times 10^{-7}`$ to $`\le 8.626 \times 10^{-8}`$, slope error refining `4×` from $`\le 8.480 \times 10^{-8}`$ to $`\le 2.120 \times 10^{-8}`$).*

| Branch $`j`$ | Step $`\delta\phi`$ | $`a K_{\mathcal{I}} / s^2`$ | $`a K_\omega / s^2`$ | $`a K_Q / s^2`$ | First-Law Err. | Slope Err. |
|---|---|---|---|---|---|---|
| `1` | `0.001` | `-0.1718749152` | `-0.1874999688` | `-0.1249999167` | `1.35387e-07` | `8.47982e-08` |
| `1` | `0.0005` | `-0.1718749788` | `-0.1874999922` | `-0.1249999792` | `3.38469e-08` | `2.11995e-08` |
| `2` | `0.001` | `0.07812505876` | `-0.06249998958` | `0.1249999167` | `3.45018e-07` | `8.33333e-08` |
| `2` | `0.0005` | `0.07812501469` | `-0.0624999974` | `0.1249999792` | `8.62545e-08` | `2.08333e-08` |
| `-2` | `0.001` | `0.07812505876` | `-0.06249998958` | `0.1249999167` | `3.45018e-07` | `8.33333e-08` |
| `-2` | `0.0005` | `0.07812501469` | `-0.0624999974` | `0.1249999792` | `8.62545e-08` | `2.08333e-08` |

*Table 8. Characteristic phase-closing front budget certificates (`packet_320/raw/exact.json`, $`a = 0.25`$, equal-work $`W_A = W_B = 0.01`$ vs. equal-energy $`E_A = E_B = 3 a/s^2`$; admissibility $`s h_i + a g_i < 0`$ holds strictly on all 12 fronts, and all front-budget identities hold to $`\le 2.221 \times 10^{-16}`$).*

| Branch $`j`$ | Protocol | $`g_A`$ | $`h_A`$ | $`W_A`$ | $`W_B`$ | $`P_{\mathrm{total}}`$ | Max Abs. Err. |
|---|---|---|---|---|---|---|---|
| `1` | equal-work | `2.094395102` | `-0.5614264013` | `0.01` | `0.01` | `-0.5407704901` | `3.81639e-17` |
| `1` | equal-energy | `2.094395102` | `-1.549193338` | `0.4882006122` | `1.011799388` | `0` | `5.55112e-17` |
| `2` | equal-work | `4.188790205` | `-1.102196891` | `0.01` | `0.01` | `-1.08154098` | `1.2837e-16` |
| `2` | equal-energy | `4.188790205` | `-1.549193338` | `0.2264012244` | `1.273598776` | `0` | `2.22045e-16` |
| `-2` | equal-work | `-4.188790205` | `1.060885069` | `0.01` | `0.01` | `1.08154098` | `1.2837e-16` |
| `-2` | equal-energy | `-4.188790205` | `-1.549193338` | `1.273598776` | `0.2264012244` | `0` | `2.22045e-16` |

---

<a id="p321"></a>
## 5. Covariant Observer and Acoustic Sign Invariance, Conjugate-Cycle Rigidity, Emergent Dispersion, and the Single-Direction Energy Veto (Package 321)

### Tier I — Exact Continuum Results

**Theorem 5.1 (Covariant Flux Tensors, Observer vs. Acoustic Sign Invariant $`\mathscr{D}`$, and Sharp Two-Plane Convex-Window Trapping):**
*Let $`U^\mu`$ be the future-directed unit four-velocity of the live equatorial rotor (phase $`-a U \cdot x`$, $`0 < a < 1`$, $`s^2 = 1 - a^2`$, $`U = (1, 0)`$ in the rotor frame), and let $`N`$ be a smooth localized subsonic 3D relative cycle ($`\lvert v\rvert < s`$). Define the covariant acoustic tensor $`H^{\mu\nu} = \eta^{\mu\nu} - (a^2/s^2) U^\mu U^\nu`$ (inverse $`H^{-1}_{\mu\nu} = \eta_{\mu\nu} + a^2 U_\mu U_\nu`$) and the background- and tail-subtracted tensors*

```math
r^\mu = \delta j^\mu + s^{-1} H^{\mu\nu}\partial_\nu f, \qquad B^{\mu\nu} = \delta T^{\mu\nu} - a\,\delta j^\mu U^\nu + q_b\bigl(U^\mu\partial^\nu f - \eta^{\mu\nu} U \cdot \partial f\bigr), \qquad S^{\mu\nu} = B^{\mu\nu} + a r^\mu U^\nu.
```

*Then $`\partial_\mu B^{\mu\nu} = 0`$ and $`S^{\mu\nu}`$ is pointwise symmetric (with $`\partial_\mu S^{\mu\nu} = a U^\nu \partial_\mu r^\mu`$). Writing $`k = (1, v)`$, $`C = [r] = (Q, J)`$, and $`A = (W, P)`$ (normalized per rotor period $`T`$, $`-U \cdot k = 1`$):*

1. *(Period-averaged covariant law and passive observer simultaneity.) Period averaging gives*

```math
[B] = k \otimes A, \qquad [S] = k \otimes A + a C \otimes U, \qquad k \wedge A + a C \wedge U = 0, \qquad P = v E + a D \quad (E = W + a Q,\ D = J - v Q).
```

   *For any passive inertial observer $`o = \gamma_\beta(1, \beta)`$ ($`\lvert\beta\rvert < 1`$), the period-averaged fluxes across $`o`$'s simultaneity planes (per observer period $`T(-o \cdot k)`$) are*

```math
Q(o) = \frac{o \cdot C}{o \cdot k} = \frac{Q - \beta \cdot J}{1 - \beta \cdot v}, \qquad A(o) = A, \qquad p_S(o) = A + a Q(o) U, \qquad E_S(o) = -o \cdot p_S(o).
```

   *Thus $`Q(o)`$ has a single strict sign across all physical observers $`\lvert\beta\rvert < 1`$ iff $`Q \neq 0`$ and $`\lvert J\rvert \le \lvert Q\rvert`$, and is independent of $`o`$ (making $`p_S(o) = E k`$ a slice-independent four-momentum) iff $`D = 0`$.*

2. *(Acoustic sign invariant and sharp two-plane convex-window trapping.) Across all oblique acoustic sections $`\lambda = (1, -e/s)`$ ($`H(\lambda, \lambda) = 0`$, $`\lambda \cdot U = 1`$), $`M(e) = (\lambda \cdot C)/(\lambda \cdot k) = (s Q - e \cdot J)/(s - e \cdot v)`$ has a single strict sign iff*

```math
Q \neq 0, \qquad \mathscr{D} = -H^{-1}(C, C) = s^2 Q^2 - \lvert J\rvert^2 > 0,
```

   *which is strictly stronger than observer sign invariance ($`\lvert J\rvert < s\lvert Q\rvert < \lvert Q\rvert`$) and for $`u = \lvert v\rvert > 0`$ ($`n = v/u`$) is certified by just the two longitudinal acoustic planes:*

```math
M_\pm = \frac{s Q \mp J_\parallel}{s \mp u}, \qquad (s^2 - u^2) M_+ M_- = \mathscr{D}, \qquad Q = \frac{(s - u) M_+ + (s + u) M_-}{2 s}.
```

   *For the raw unsubtracted current $`\delta j^\mu`$ measured on observer $`o`$'s simultaneity plane $`t - \beta \cdot x = b`$ with any smooth compact window $`\chi(y/R)`$ (averaged over $`b`$, then $`R \to \infty`$), setting $`L = s^2 - u^2`$, $`d_\beta = 1 - \beta \cdot v`$, $`Q_* = Q - v \cdot D/L`$, $`x_* = B_0^{-1/2} D`$, and $`g_\beta = B_0^{-1/2}(\beta - v/s^2)/d_\beta`$ gives*

```math
Q_{\beta,\chi} = Q_* - g_\beta^{\mathsf{T}}(I - \mathcal{N}) x_*, \qquad \lvert g_\beta\rvert^2 = \frac{1}{L} - \frac{1 - s^2\lvert\beta\rvert^2}{s^2 d_\beta^2} < \frac{1}{L}, \qquad Q_*^2 - \frac{\lvert x_*\rvert^2}{L} = \frac{\mathscr{D}}{L}.
```

   *Whenever $`0 \le \chi \le 1`$ has convex centrally symmetric superlevel sets ($`0 \preceq \mathcal{N} \preceq I`$, $`\mathrm{tr}\,\mathcal{N} = 1`$), every physical observer's raw charge satisfies the sharp bound (for $`u = \lvert v\rvert > 0`$, with strict inequality for $`\lvert\beta\rvert < 1`$ whenever $`D \neq 0`$ and exact equality $`Q_{\beta,\chi} = M_+ = M_- = Q`$ at $`D = 0`$; and with $`\min_{\lvert e\rvert = 1} M(e) \le Q_{\beta,\chi} \le \max_{\lvert e\rvert = 1} M(e)`$ at $`u = 0`$)*

```math
\lvert Q_{\beta,\chi} - Q_*\rvert \le \lvert g_\beta\rvert\,\lvert x_*\rvert \le \frac{\lvert x_*\rvert}{\sqrt{L}}, \qquad \min(M_+, M_-) \le Q_{\beta,\chi} \le \max(M_+, M_-),
```

   *with both endpoints attained on the acoustic planes $`\beta = e/s`$. At the special frame $`\beta = v/s^2`$ (physical when $`u < s^2`$), every smooth window collapses to $`Q_*`$; conversely, unrestricted centrally symmetric star-shaped windows hit every real value whenever $`D \neq 0`$ and $`\beta \neq v/s^2`$, so observer- and shape-unrestricted sign invariance requires $`D = 0`$ and $`Q \neq 0`$.*

**Theorem 5.2 (Conjugate-Cycle Pair Rigidity, Emergent Substrate-Speed-One Dispersion, and the Single-Direction Energy Veto):**
*Compare two smooth localized subsonic 3D relative cycles at common non-zero velocity $`v`$ ($`0 < u = \lvert v\rvert < s`$, $`n = v/u`$, projecting $`P, J, D`$ onto $`n`$) on the same live rotor:*

1. *(Common $`(E, M_\perp)`$ rigidity and conjugate-pair tests.) Requiring equal rotor-frame ordinary energies $`E_1 = E_2 = E`$ and equal transverse inertias $`M_{\perp,1} = M_{\perp,2}`$ (equivalently equal $`E_S(o)`$ for all physical observers, or equal raw-energy limits across two ellipsoidal windows) forces $`P_1 = P_2 = P`$, $`D_1 = D_2 = D = (P - u E)/a`$, identical observer energies and raw-energy window shifts, and constant acoustic and observer charge gaps $`M_1(e) - M_2(e) = Q_1 - Q_2`$. Requiring opposite charges $`Q_1 = +q > 0`$, $`Q_2 = -q`$ with strict acoustic sign invariance on both cycles is equivalent to*

```math
\lvert D\rvert < (s - u) q, \qquad \lvert P - u E\rvert < a(s - u) q, \qquad E > a q,
```

   *forcing $`\lvert P\rvert < s E`$ (and $`P > 0, M_\perp > 0`$ whenever $`2 u \ge s`$). Moreover, any one of three strengthening tests — opposite equal-magnitude readings in a single non-transverse acoustic direction, equal invariants $`\mathscr{D}_1 = \mathscr{D}_2`$ ($`\mathscr{D}_1 - \mathscr{D}_2 = -4 u q D`$), or opposite spherical raw charges at $`\beta = 0`$ — forces $`D = 0`$ ($`P = u E`$, $`M_\perp = E`$, $`J_i = u Q_i`$). Defining the strictly positive non-background trace remainder $`G = [\mathrm{tr}\,\Lambda - (s + 1/s) - a^3(q - q_b) + a^2 w] > 0`$ (distinct from $`G_x = [\mathrm{tr}(L^{\mathsf{T}}\Lambda L)]`$, with values $`G_1, G_2 > 0`$ on the two cycles) and the positive transverse stress integral $`T_i^\perp = W_i - u P - \omega_i\mathcal{I}_i = -\mathcal{A}_i > 0`$, every negative acoustically signed cycle strictly requires internal motion $`2\omega\mathcal{I} > (s^2 - u^2) W + a s(s - u) q + G`$, and equal $`(E, P)`$ opposite-charge pairs satisfy*

```math
2(\omega_2\mathcal{I}_2 - \omega_1\mathcal{I}_1) = 4 a s^2 q + G_2 - G_1, \qquad s^2(E - u P) = (3 s^2 - 1) T_2^\perp + [Z_{*,2}] > 2 a q(3 s^2 - 1) \quad (\omega_1\mathcal{I}_1 = \omega_2\mathcal{I}_2,\ s^2 > 1/3).
```

2. *(Emergent substrate-speed-one Lorentzian dispersion.) Along any smooth constant-action velocity branch of non-empty $`D = 0`$ opposite-charge ($`Q_1 = -Q_2 = q \neq 0`$) equal $`E`$ pairs at fixed $`a`$, differentiating $`E_i' = u P_i' + a Q_i'`$ forces equal longitudinal inertias automatically, constant $`q`$, and — without postulating any dispersion law — exact Lorentzian dispersion with denominator $`\sqrt{1 - u^2}`$ governed by the substrate characteristic speed $`1`$ (valid on the subsonic domain $`0 < u < s`$):*

```math
E = \frac{m}{\sqrt{1 - u^2}}, \qquad P = u E, \qquad M_\perp = E, \qquad M_\parallel = \frac{E}{1 - u^2} \qquad (m > 0).
```

   *If this pair branch extends smoothly in $`a`$ at fixed individual actions, then $`E_a = u P_a + a Q_a`$ further forces both $`q_a = 0`$ and $`E_a = 0`$, making $`m`$ and $`q`$ independent of the background rotor speed $`a`$.*

3. *(Single-direction directional-energy partner veto.) For any single exact cycle, define the oblique directional energy*

```math
\mathcal{E}(e) = W + a M(e) = \frac{s E - e \cdot P}{s - e \cdot v},
```

   *matching the raw density-plus-flux integral $`\mathcal{R}_e[\rho - 1/s - e \cdot S/s]`$. Because any non-empty cycle has $`W > 0`$, coexistence with any non-empty positive acoustically signed partner ($`M_+(e) \ge 0`$) sharing $`(v, E, P)`$ — even with arbitrary unequal charge magnitudes, arbitrary frequencies, and arbitrary internal structure — is strictly impossible unless*

```math
\min_{\lvert e\rvert = 1}\mathcal{E}(e) > 0 \quad \Longleftrightarrow \quad s E > \lvert P\rvert.
```

   *When only the initial laboratory work $`W_0`$ of a negative preparation is known (with a single late cycle remaining, even alongside other strong fragments), $`W \le W_0`$ yields the direct necessary test $`W_0 + a M(e) > 0`$ for every $`e`$, while an equal-magnitude opposite-charge partner ($`Q = -q`$, $`M(e) < 0`$) requires simultaneously $`W > 2 a q`$ and $`M(e) + 2 q > 0`$ for every $`e`$.*

### Tier II — Primary-Archive Verified Numerical Certificates (Tables 9–10)

At $`a = 0.25`$ ($`n = (2, -3, 6)/7`$), Tables 9–10 bind the entire 150-case covariant tensor suite and 18-case emergent dispersion branch suite of `packet_321/raw/controls.json`. Table 9 aggregates all 10 current regimes (timelike acoustic $`\mathscr{D} > 0`$, acoustic null $`\mathscr{D} = 0`$, intermediate $`s\lvert Q\rvert < \lvert J\rvert < \lvert Q\rvert`$, spacelike $`\lvert J\rvert > \lvert Q\rvert`$, near-sonic $`u = 0.95`$, and rest $`u = 0`$) across `5` observer boosts $`\beta`$ and `3` window matrices $`\mathcal{N}`$ (`2` convex + `1` non-convex star-shaped): every single one of the `100` convex measurements stays inside $`[\min(M_+, M_-), \max(M_+, M_-)]`$ (collapsing to equality $`Q_{\beta,\chi} = M_+ = M_- = Q`$ on the $`D = 0`$ Regimes `0–1`, and lying strictly inside for all $`D \neq 0`$ Regimes `2–9`), whereas non-convex star-shaped windows flip the visible sign (e.g., to `-0.5940397968` on the $`Q = +2, \mathscr{D} = 1.5 > 0`$ regime `2`). Table 10 confirms exact substrate-speed-one dispersion ($`m = 5`$) and `4×` second-order convergence across all 6 $`(u, Q)`$ branches.

*Table 9. Covariant current regimes, longitudinal acoustic extremes $`M_\pm`$, acoustic invariant $`\mathscr{D} = s^2 Q^2 - J^2`$, and convex vs. non-convex observer window bounds across all `150` tensor cases (`packet_321/raw/controls.json`, $`a = 0.25`$, $`E = 5`$; energy error $`\le 3.886 \times 10^{-16}`$, boost error $`\le 3.875 \times 10^{-12}`$, metric error $`\le 4.983 \times 10^{-12}`$, product error $`\le 3.875 \times 10^{-12}`$, window error $`\le 4.913 \times 10^{-15}`$, stress error $`\le 3.971 \times 10^{-13}`$, conjugate-pair gap error $`\le 8.882 \times 10^{-16}`$ on regimes `0–3`).*

| Regime $`i`$ | $`u`$ | $`Q`$ | $`J`$ | $`P`$ | $`M_+`$ | $`M_-`$ | $`\mathscr{D}`$ | Convex $`\min Q_{\beta,\chi}`$ | Convex $`\max Q_{\beta,\chi}`$ | Non-Conv. Extr. |
|---|---|---|---|---|---|---|---|---|---|---|
| `0` | `0.4` | `2` | `0.8` | `2` | `2` | `2` | `3.11` | `2` | `2` | `2` |
| `1` | `0.4` | `-2` | `-0.8` | `2` | `-2` | `-2` | `3.11` | `-2` | `-2` | `-2` |
| `2` | `0.4` | `2` | `1.5` | `2.175` | `0.7681387967` | `2.511603969` | `1.5` | `1.013272579` | `2.295610233` | `-0.5940397968` |
| `3` | `0.4` | `-2` | `-0.1` | `2.175` | `-3.231861203` | `-1.488396031` | `3.74` | `-2.986727421` | `-1.704389767` | `-0.225489086` |
| `4` | `0.4` | `1` | `0.9682458366` | `2.142061459` | `0` | `1.41530975` | `0` | `0.1989946443` | `1.239970406` | `-1.105789021` |
| `5` | `0.4` | `1` | `0.99` | `2.1475` | `-0.03828301423` | `1.431209059` | `-0.0426` | `0.1683297449` | `1.249157197` | `-1.186404972` |
| `6` | `0.4` | `1` | `-0.4` | `1.8` | `2.407841375` | `0.4153097502` | `0.7775` | `0.6621597332` | `2.127688482` | `-1.028012473` |
| `7` | `0.4` | `1` | `1.4` | `2.25` | `-0.759801719` | `1.730862812` | `-1.0225` | `-0.4096106019` | `1.422300334` | `-2.705771138` |
| `8` | `0.95` | `-1` | `-0.96` | `4.7475` | `-0.451929761` | `-1.005213096` | `0.0159` | `-0.9438421135` | `-0.7788074209` | `0.004793064213` |
| `9` | `0` | `-0.2` | `0.17` | `0.0425` | `-0.375575245` | `-0.02442475497` | `0.0086` | `-0.3322594449` | `-0.0742277551` | `0.2789142857` |

*Table 10. Emergent substrate-speed-one Lorentzian dispersion verification across all `18` branch controls (`packet_321/raw/controls.json`, $`a = 0.25`$, $`m = 5`$, $`D = 0`$; mass-shell identity error $`\le 1.066 \times 10^{-14}`$, first-law and $`M_\parallel = E/(1 - u^2)`$ finite-difference error refining `4×` per halving from $`\le 1.374 \times 10^{-5}`$ at `0.001` to $`\le 3.434 \times 10^{-6}`$ at `0.0005` and $`\le 8.585 \times 10^{-7}`$ at `0.00025`).*

| $`u`$ | $`Q`$ | $`E = m/\sqrt{1-u^2}`$ | $`P = u E`$ | $`M_\parallel = E/(1-u^2)`$ | Err. ($`0.001`$) | Err. ($`0.0005`$) | Err. ($`0.00025`$) |
|---|---|---|---|---|---|---|---|
| `0.1` | `-2` | `5.025189076` | `0.5025189076` | `5.075948562` | `5.30559e-07` | `1.3264e-07` | `3.31599e-08` |
| `0.1` | `2` | `5.025189076` | `0.5025189076` | `5.075948562` | `5.30559e-07` | `1.3264e-07` | `3.31599e-08` |
| `0.45` | `-2` | `5.59892511` | `2.519516299` | `7.020595749` | `1.42295e-06` | `3.55736e-07` | `8.89339e-08` |
| `0.45` | `2` | `5.59892511` | `2.519516299` | `7.020595749` | `1.42295e-06` | `3.55736e-07` | `8.89339e-08` |
| `0.8` | `-2` | `8.333333333` | `6.666666667` | `23.14814815` | `1.37348e-05` | `3.43366e-06` | `8.58412e-07` |
| `0.8` | `2` | `8.333333333` | `6.666666667` | `23.14814815` | `1.37348e-05` | `3.43366e-06` | `8.58412e-07` |

---

## 6. Tier III — Explicit Exclusions, Negative Controls, and Master `OPEN` Ledger

### 6.1 Explicit Exclusions and Preserved Negative Controls

1. **Package 318 (weak-jet exclusion and finite-tilt wake boundaries):**
   - Single-frequency resonant axis removal fails uniformly as $`T \to \infty`$; dropping the internal-area term $`A_t^*`$ by smallness of the axis angle alone is strictly invalid (Table 1 mode `1` shows $`\lvert 2 a A_t^*\rvert/Y^2`$ quadrupling per halving of $`\varepsilon`$ while the exact scale-variation residual halves).
   - Theorem 2.1 requires pointwise smallness of the full jet everywhere, not small integral work or mean density; its threshold $`\varepsilon_0(a, \delta)`$ is qualitative, does not apply to finite-tilt rings, and does not rule out strong local motion on a small region.
   - The forced sub-background energy deficit of Theorem 2.2(2) applies to the excess ordinary energy $`e = \rho - 1/s`$ relative to the rotating background (never to the non-negative work density $`w \ge 0`$), is conditional on smooth evolution up to $`t > t_*`$, and does not by itself prove separation into two compact autonomous bodies or fix the sign of total radiated $`Q`$.
2. **Package 319 (`packet_319/REJECTED.md`):**
   - Uniform $`O(1/R)`$ phase-oscillation decay does **not** eliminate window-shape dependence; agreement of signs across convex masks does **not** imply a unique shape-independent value; at $`v = 0`$, agreement of raw charges does not force agreement of raw momenta.
   - In Theorem 3.1(1), replacing the combined integrand $`q - q_b - e \cdot j/s`$ by density alone breaks $`\tau`$-invariance (Table 3), truncating rays without endpoint subtraction violates cancellation (Table 4), and applying the cycle ray integral across an entire birth-and-scattering history measures extraneous radiation.
   - Subtracting a core charge from total initial $`Q_0`$ does not certify an autonomous second carrier because wide low-work tails carry arbitrary axial charge and conditional convergence shifts complementary windows oppositely; the work ceiling of Theorem 3.2(3) does not restrict a cycle with non-zero $`D_c`$ or a second strong outgoing fragment.
   - Falling below the lowest height-radiation threshold $`a\sqrt{1 - \lvert v\rvert^2/s^2}`$ does not close higher harmonics or the massless phase channel, and Gaussian ray/jet controls verify algebraic identities rather than nonlinear cycle existence.
3. **Package 320 (`packet_320/REJECTED.md`):**
   - Passive boosts changing the background rotor velocity do not define fixed-background inertia; in Theorem 4.2(1), the boosted coordinates act on the auxiliary angle $`\Theta`$, after which $`N`$ is reconstructed on the same rotor.
   - Pointwise vanishing of $`S`$ inside a planar moving breather does not prevent work transport ($`F = -a j`$) or non-zero differential inertia once phase-closing fronts are accounted for; total $`Q`$ conservation does not enforce constant $`Q_c`$.
   - The sign of $`J`$, the sign of $`\partial J/\partial P`$, and the sign of $`Q`$ are three independent quantities; replacing a marker velocity by the work-centroid velocity requires explicit verification of boundary fluxes in Theorem 4.1(1).
   - The exact breather family is localized along one spatial axis (not finite total energy on open $`\mathbb{R}^3`$), and strict positivity of the instantaneous slice Hessian $`C = \rho_{\Pi\Pi} > 0`$ neither proves dynamical stability nor constrains the sign of $`K_{\mathcal{I}}`$ on an evolving branch.
4. **Package 321 (`packet_321/REJECTED.md`):**
   - Physical observer simultaneity planes and acoustic characteristic planes are distinct geometric objects; passive Lorentz transformations transform the background rotor together with the field and measurement slices rather than resetting the rotor to rest.
   - Acoustic sign invariance $`\mathscr{D} > 0`$ resolves the sign across all physical observers and convex windows under exact-cycle localization hypotheses, but does not equalize charge magnitudes; the subtracted current $`r^\mu`$ is not conserved along arbitrary non-periodic histories.
   - Work $`W`$ and ordinary energy $`E = W + a Q`$ differ by $`a Q`$; demanding simultaneous equality of both excludes opposite non-zero charges by definition.
   - Negative directional energy $`\mathcal{E}(e) < 0`$ in Theorem 5.2(3) is neither negative total local energy density, nor negative inertia, nor an instability certificate: it is strictly a flux-weighted excess combination on an oblique plane that vetoes coexistence of a positive acoustically signed partner sharing $`(v, E, P)`$.
5. **Curated Primary-Archive Provenance (`PAPER_LXXXV_PRIMARY_INPUTS.zip`):**
   - All `61` omitted source `SHA256SUMS` entries across Packages 318–321 (external-comparison records, external snapshot/series archives, hygiene-filtered records, auxiliary `INPUTS.sha256` digests, `science/*` scripts, and `source table` bundles) are itemized by exact SHA-256 digest and concise reason in `manifest.json`; all `26` clean verbatim primary records (`23` `.md` + `3` pure-PDE primary JSON datasets) together with all `4` clean verbatim package `SHA256SUMS` manifests and `manifest.json` (`31` ZIP members total) are bundled verbatim and verified byte-for-byte against the four sealed commits.

### 6.2 `OPEN` Ledger (Table 11)

*Table 11. Consolidated `OPEN` ledger across Packages 318–321 (`13` open problems; every primary archive path is verified present inside `PAPER_LXXXV_PRIMARY_INPUTS.zip` with strict `open` polarity).*

| ID | Pkg | Status | Primary Archive Path | Open Problem Statement |
|---|---|---|---|---|
| `O318-1` | `318` | `open` | `packet_318/OPEN.md` | Establish or exclude a finite-amplitude strong relative cycle after momentum shedding by isolating a compact remnant, independently measuring outgoing $`(P_{\mathrm{out}}, W_{\mathrm{out}}, Q_{\mathrm{out}})`$, verifying full return of $`(N, \Pi)`$ and window consistency in a single frame, and testing the separation floor and internal-motion budget (negative charge on a strong remnant remains open). |
| `O318-2` | `318` | `open` | `packet_318/OPEN.md` | Analyze the weak-jet limit collapsing onto the acoustic boundary $`s^2 - \lvert v\rvert^2 = O_a(\varepsilon)`$, where relative longitudinal-balance errors become comparable to the subsonic gap, as well as the case of diverging window readings where Theorem 2.1(3)'s positive dichotomy $`C > 0`$ is only necessary. |
| `O318-3` | `318` | `open` | `packet_318/OPEN.md` | Extend the scale-variation method of Theorem 2.1(2) to finite axis tilts where small gradient cost does not keep $`\beta`$ small or exclude passage through the south pole (assessing whether multiple compatible local variations with controlled overlap can replace a single global scaling, and treating polar threads where the equatorial longitude lift fails). |
| `O318-4` | `318` | `open` | `packet_318/OPEN.md` | Determine whether the mandatory sub-background energy-deficit region of Theorem 2.2(2) can remain a dispersed wave and derive the minimum outgoing work fraction required under joint constraints on both total and absolute radiated axial charge (currently not reducible to a single constraint). |
| `O319-1` | `319` | `open` | `packet_319/OPEN.md` | On spatially resolved translating-frame fields $`(q, j, S, T^+)`$ and height sources, evaluate finite oblique-ray segments in both longitudinal and transverse orientations with explicit endpoint $`f`$-subtraction, measure harmonics under plane shifts, compare $`(Q_c, P_c)`$ against expanding windows on late intervals only, and test whether non-zero harmonic residuals exceed the exterior completion budget and discretization errors. |
| `O319-2` | `319` | `open` | `packet_319/OPEN.md` | Prove or refute the weak-wave separation hypotheses of Theorem 3.2(3) in open-space PDE evolution, requiring uniform exterior-weakness control, longer two-grid integration, time-step refinement, release of azimuthal modes, and direct outgoing-flux tracking to rule out slow work drift, velocity change, or a second strong fragment. |
| `O319-3` | `319` | `open` | `packet_319/OPEN.md` | Establish existence and nonlinear stability of a finite-amplitude 3D relative cycle satisfying all simultaneous phase and height radiation-surface zeros of Theorem 3.2(1); determine the sharpness of the $`s^2 \ge 1/3`$ positivity threshold in $`a`$, the approach to the sonic boundary, sufficient conditions for fixed-transition-width windows, and construction of a smooth $`a`$-family at fixed $`(P_c, \mathcal{I})`$. |
| `O320-1` | `320` | `open` | `packet_320/OPEN.md` | For finite-amplitude translating perturbations after transient shedding, match full $`(N, \Pi)`$ across multiple returns with spatial shift, record frequency, internal action, and its odd variation, measure boundary $`B`$ flux and outgoing first work moment across the mask transition layer, compare bulk $`\partial J/\partial P`$ against two-plane reconstruction, and test whether $`a\delta J > 1 - v^2`$ persists as $`\delta\mathcal{I} \to 0`$ in slowly expanding windows. |
| `O320-2` | `320` | `open` | `packet_320/OPEN.md` | Test protocol independence of longitudinal response at identical $`(\Delta P_c, \Delta\mathcal{I})`$ across perturbation phases, Hessian-optimal vs. Euclidean momentum projections, azimuthal degrees of freedom, time-step refinement, and larger domains, isolating any additional slow collective coordinate from profile differences. |
| `O320-3` | `320` | `open` | `packet_320/OPEN.md` | For exact planar moving breathers (Theorem 4.2), classify perturbations outside the characteristic front class that can shift $`(k, b)`$ after scattering, test whether the velocity-curve turnover in $`K_{\mathcal{I}}`$ survives transverse modulation, and determine whether two opposite inertia signs at identical $`(Q, v)`$ admit a finite-energy 3D realization. |
| `O321-1` | `321` | `open` | `packet_321/OPEN.md` | Test in late-time open-space separation whether the longitudinal acoustic reading $`M_+`$ of negative-charge candidates rises above the initial-work veto floor $`-W_0/a`$ as windows expand slower than outgoing fronts, varying averaging centers, phase continuations, and normalization while directly comparing $`W + a M`$ against the raw energy-flux integral with endpoint terms. |
| `O321-2` | `321` | `open` | `packet_321/OPEN.md` | Compare candidate branches satisfying $`\min_e \mathcal{E}(e) > 0`$ at a single common velocity $`v`$, testing constancy of $`M_1(e) - M_2(e)`$, equality of acoustic invariants $`\mathscr{D}_1 = \mathscr{D}_2`$ at opposite $`Q`$, and separate budgets $`W`$ and $`\mathcal{I}`$ (matching initial slice curvature alone establishes none of these). |
| `O321-3` | `321` | `open` | `packet_321/OPEN.md` | Determine existence and stability of full 3D relative cycles of both charge signs, constant-action continuation, and realization of the emergent substrate-speed-one dispersion law of Theorem 5.2(2); test whether exact radiation-surface zeros strengthen the internal-motion bounds into an obstruction, and analyze sharp windows, large-boost uniform limits, and the sonic boundary for moving observers. |

---
