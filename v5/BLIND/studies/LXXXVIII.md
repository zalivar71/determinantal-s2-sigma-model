# Study LXXXVIII

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. Local notation, section and equation numbers belong to this study. Verify the action and the exterior in each argument. The common starting point is [A–C](../base/CORE.md). References to original tables and computations describe the source edition. A missing line is marked below.

## 1. Action, Field Kinematics, Symbol Conventions, and Verification Architecture

All continuum theorems and numerical controls in this monograph refer strictly to the unmodified, potential-free determinantal $`S^2`$ sigma-model action on four-dimensional Minkowski spacetime $`\mathbb{R}^{1,3}`$ (flat metric $`\eta = \mathrm{diag}(-1, 1, 1, 1)`$, $`c = 1`$) at its pure root branch $`\alpha = 0`$:

```math
\mathcal{L}_0(N, \partial N) = 1 - \sqrt{D}, \qquad g_{\mu\nu} = \eta_{\mu\nu} + \partial_\mu N \cdot \partial_\nu N, \qquad D = d^2 = -\det(g) = \det(A - V V^{\mathsf{T}}) > 0,
```

where $`N : \mathbb{R}^{1,3} \to S^2 \subset \mathbb{R}^3`$ is a smooth unit-vector field ($`\lvert N\rvert = 1`$), $`V = N_t`$, $`L_i = \partial_i N`$ ($`L = (L_1, L_2, L_3)`$), $`A = I + L L^{\mathsf{T}}`$ on $`T_N S^2`$, $`d = \sqrt{D} > 0`$, and $`\Lambda = d(A - V V^{\mathsf{T}})^{-1}`$ ($`\det\Lambda = 1`$, $`\Lambda \succ 0`$). Every finite canonical momentum $`\Pi \in T_N S^2`$ maps smoothly into the strictly hyperbolic domain $`D > 0`$, with exact Legendre relations, Euler–Lagrange equation, and local Noether conservation laws for any fixed target axis $`e \in S^2`$ ($`K_e = e \times N`$, writing $`K = K_{e_3}`$, $`q = q_{e_3}`$, $`j = j_{e_3}`$):

```math
\Pi = \Lambda V, \qquad \rho = d + \Pi \cdot V = \frac{\det A}{d} = \sqrt{\det A + \Pi^{\mathsf{T}} A \Pi}, \qquad \mathcal{L}_{L_i} = -\Lambda L_i, \qquad \partial_\mu\bigl(\mathcal{L}_{N_\mu}\bigr) \perp T_N S^2,
```

```math
q_e = K_e^{\mathsf{T}} \Pi, \qquad j_{e,i} = -L_i^{\mathsf{T}} \Lambda K_e, \qquad S_i = -L_i^{\mathsf{T}} \Pi, \qquad G = L^{\mathsf{T}} \Lambda L, \qquad \partial_t q_e + \nabla \cdot j_e = 0.
```

Two exact backgrounds are studied across Sections 2–5:
- **Uniform equatorial rotating background (Sections 2, 3, 4.2(3), and 5.1(3)):** $`0 < a < 1`$, $`s = \sqrt{1 - a^2}`$, $`q_b = a/s`$, $`N_{\mathrm{bg}} = R_3(at)e_1`$, $`\Pi_{\mathrm{bg}} = q_b R_3(at)e_2`$, with nonnegative excess work density $`w = \rho - s - aq \ge 0`$, work flux $`F_i = S_i - a j_i = -L_i^{\mathsf{T}}\Lambda(V - aK)`$, subtracted stress $`T^+ = G + (s - d)I_3`$, and — for any smooth extension $`f`$ of the relative far-field longitude — subtracted momentum $`p = S + (a/s)\nabla f`$ and stress $`B = T^+ - (a/s)f_t I_3`$ obeying exact continuity $`\partial_t w + \partial_i F_i = 0`$ and $`\partial_t p_i + \partial_j B_{ji} = 0`$.
- **Quiet homogeneous background (Sections 4.1–4.2(2) and 5.1–5.2):** $`N_b = e_3`$ (or constant $`-p`$), $`\Pi_b = 0`$, $`q_b = 0`$, energy density $`\rho - 1`$, momentum density $`S_i`$, and stress $`T_{ij} = L_i^{\mathsf{T}}\Lambda L_j + (1 - d)\delta_{ij}`$.

To prevent symbol collisions across Sections 1–6, section-local notations are explicitly disambiguated:
- **Global:** $`D_{\det} = d^2 = -\det g > 0`$ (written $`D`$ in Sections 1–2.1 and 4, and $`d^2`$ whenever $`D`$ denotes a separation distance in Sections 2.2 and 5), $`A = I + L L^{\mathsf{T}}`$, $`\Lambda`$, $`\Pi`$, $`\rho`$, $`S_i`$, $`K_e = e \times N`$, $`q_e`$, $`j_e`$, rotor parameter $`0 < a < 1`$, $`s = \sqrt{1 - a^2}`$, $`q_b = a/s`$, excess work $`w = \rho - s - aq`$, and Hopf invariant $`H_{\mathrm{Hopf}}`$.
- **Section 2 (Package 330):** equatorial lift $`\Phi = at + f`$, graph-boosted coordinates $`T = (t - a\Phi)/s`$, $`F = (\Phi - at)/s`$, derivatives $`u = F_T`$, $`p = \nabla_x F\rvert_T`$, $`d_0 = \sqrt{1 + \lvert p\rvert^2 - u^2}`$, $`\rho_0 = (1 + \lvert p\rvert^2)/d_0`$, conserved boosted integrals $`M = \int u/d_0`$, $`E = \int(\rho_0 - 1)`$, probe variations $`h = \delta F\rvert_T`$, $`\psi = \delta\Phi\rvert_t`$, retarded times $`\xi = T - r`$ and $`w = st - r`$, radiation profiles $`(R, H, H_2)`$, two-radius signal $`X_r(w, n) = \frac{r}{s}\psi((r + w)/s, rn)`$, subleading coefficient $`B = \lim_{r\to\infty} 2r(X_r - X_{2r})`$, Klainerman vector fields $`\Gamma`$, second-order even-probe response $`Y`$, even radiation difference $`\mathcal{Y}_\varepsilon`$, processing weight $`C(w)`$, readout $`\mathcal{O} = \varepsilon\mathcal{O}_1 + O(\varepsilon^3)`$, and shifted probe separation $`D`$ with norm $`\mathcal{B} = \int b_0'^2`$.
- **Section 3 (Package 331):** relative latitude $`Z = N_3`$, $`\zeta = \sup\lvert Z\rvert`$, co-rotating velocity $`Y = V - aK`$, nonnegative remainder density $`H = \mathrm{tr}\,\Lambda - a^2 K^{\mathsf{T}}\Lambda K - 2s`$, local tangent-frame components $`(c, b) = (\Lambda_{11}, \Lambda_{12})`$, period-space average $`[g] = T^{-1}\int_0^T dt\int d^3y\,g(t, y + vt)`$, cycle velocity $`v = u e`$ ($`u > 0`$), trace parameter $`X = [d - s + (a/s)f_t]`$, clean-edge nonnegative density $`D_* = a^2 d + s^2\mathrm{tr}\,\Lambda - 2s`$, work center $`X_w = W^{-1}\int xw`$, phase-momentum correlation $`D_f = \int f p`$, and outer dipole boundary profile $`r = R h(n)`$ with $`\log h = \lambda(\hat{d}_*\cdot n)^2`$ ($`\hat{d}_* = d_*/\lvert d_*\rvert`$).
- **Section 4 (Package 332):** pushforward colour measures $`\mu_0 = N_*(m\,d^3x)`$, $`\mu_e = N_*(m q_e\,d^3x)`$, $`\mathcal{J}_e = N_*(m C K_e\,d^3x)`$, causal-type matrix $`C = (V V^{\mathsf{T}} - L L^{\mathsf{T}})\Lambda = \Lambda - d I`$, geometric colour fields $`B_i = \frac{1}{2}\varepsilon_{ijk} N\cdot(L_j \times L_k)`$, $`E_i = N\cdot(V \times L_i)`$, fold tangent/normal frame $`(\tau, n)`$ at colour $`p`$, normal fold speed $`c`$, kernel Hessian $`H`$, co-area densities $`(M_0, M_e, J_e^{\mathrm{col}})`$, singularity extractor $`\mathcal{S}`$, axisymmetric perturbation $`\delta(1 - \cos\varphi)`$, complete elliptic integral $`K(m)`$, and uniform spherical shell $`R \le r \le 2R`$ of volume $`V = \frac{28\pi}{3}R^3`$.
- **Section 5 (Package 333):** center separation $`D > 2R`$, isolated-history preparation times $`-\tau_i \le 0`$, relative delay $`\tau = \tau_A - \tau_B`$, meridional inner and cross products $`k = a_A \cdot a_B`$, $`\sigma = e_3 \cdot (a_A \times a_B)`$, upper-chart coordinates $`U \in \mathbb{R}^2`$ ($`H = \sqrt{1 - \lvert U\rvert^2}`$), divergence remainder $`R^\mu`$, Klainerman fields $`Z`$, linear wave $`\psi = a_A u_A + a_B u_B`$, odd radial profiles $`F_i(s) = \frac{1}{2}s g_i(\lvert s\rvert)`$, overlap correlation $`C(\delta) = \int F_A(s + \delta) F_B(s)\,ds`$, mixed right-half-space transfers $`(\Delta Q, \Delta E, \Delta P)`$, directional cone cutoff $`n_z > \eta`$, binary-character rows $`h_{i\lambda}`$, and rotating-equator mixed impulse $`\Delta P_{c,R}`$.

Three epistemic tiers are strictly separated throughout this monograph:
- **Tier I (Exact Continuum Theorems, Theorems 2.1–5.2):** Every equatorial graph-boost identity, global Klainerman decay estimate, two-radius recovery formula, second-order even-probe lower bound, large-separation linear-charge limit, zero-momentum cycle speed bound, clean-edge exclusion, dispersive/pointwise-neutral shift construction, pushforward colour-measure balance, frame-invariant timelike fold sign law, singular colour-measure ratio, twin loop-birth counterexample, axisymmetric elliptic-integral splitting, vanishing-work charge shell, two-region global small-data transfer law, cone-aperture reversal, arbitrary-rank sign matrix construction, and late-time rotating-equator impulse limit is derived self-containedly inside unmodified $`\mathcal{L}_0`$ with complete hypotheses and explicit limit orders.
> [Line omitted in this extract.]
- **Tier III (Exclusions, Negative Controls, and `OPEN` Ledger, Section 6 & Table 15):** Every rejected strengthening, negative control (including mirror-pair identical leading $`O(1/r)`$ phase transmission, zero-mean $`c = 17/3`$ finite $`D`$ nonzero radial-weighted signal converging to `0`, zero-momentum opposite shifts and neutral opposite velocities, twin same-orientation opposite-charge loop births, noncommuting axisymmetric splitting limits, vanishing-work large-radius shells, restricted perpendicular-meridian rank-1 mirage, and four-meeting / $`4 \times 16`$ non-factorizable sign matrices), and all `15` open items across `packet_330..333/OPEN.md` are recorded transparently in Section 6 and Table 15.

---

<a id="p330"></a>
## 2. Three-Dimensional Finite-Work Equatorial Transmission, Two-Radius Recovery, and Second-Order Even-Probe Readout (Package 330)

### Tier I — Exact Continuum Results

**Theorem 2.1 (Equatorial Graph-Boost Identities, Finite-Work Mirror-Pair Leading Phase Indistinguishability, Global Small-Data Decay, and Two-Radius Subleading Sign Recovery):**
*Work on the equatorial invariant submanifold $`N_3 = 0`$ of unmodified $`\mathcal{L}_0`$ over the uniform equatorial rotor ($`0 < a < 1`$, $`s = \sqrt{1 - a^2}`$, $`q_b = a/s`$), with smooth global longitude lift $`\Phi = at + f`$ where $`f`$ vanishes at spatial infinity ($`d^2 = 1 + \lvert\nabla\Phi\rvert^2 - \Phi_t^2 > 0`$, $`q = \Phi_t/d`$, $`j = -\nabla\Phi/d`$, $`\rho = (1 + \lvert\nabla\Phi\rvert^2)/d`$, $`Q = \int(q - a/s)`$, $`W = \int(\rho - s - aq)`$).*

1. *(Graph-boosted scalar reduction and exact charge/work identities.) Whenever the graph coordinate transformation*

```math
T = \frac{t - a\Phi}{s}, \qquad F = \frac{\Phi - at}{s}, \qquad t = \frac{T + aF}{s}, \qquad \Phi = \frac{aT + F}{s}
```

   *is a valid spacetime diffeomorphism ($`\lvert a F_T\rvert < 1`$, with spatial coordinates $`x`$ unchanged), the induced quadratic form $`-dt^2 + d\Phi^2 = -dT^2 + dF^2`$ is preserved identically. Writing $`u = F_T`$, $`p = \nabla_x F\rvert_T`$, $`d_0 = \sqrt{1 + \lvert p\rvert^2 - u^2} > 0`$, and $`\rho_0 = (1 + \lvert p\rvert^2)/d_0`$, the Euler–Lagrange equation and energy balance reduce to the unboosted scalar Born–Infeld system*

```math
\partial_T\left(\frac{u}{d_0}\right) - \nabla \cdot \left(\frac{p}{d_0}\right) = 0, \qquad \partial_T \rho_0 - \nabla \cdot \left(\frac{up}{d_0}\right) = 0,
```

   *conserving $`M = \int u/d_0\,d^3x`$ and $`E = \int(\rho_0 - 1)\,d^3x`$ on constant $`T`$ slices. On fixed laboratory slices $`t`$, $`\Phi_t = (a + u)/(1 + au)`$, $`\nabla\Phi = s p/(1 + au)`$, $`d = s d_0/(1 + au)`$, and $`\nabla T = -ap/(1 + au)`$, so the fluxes of the conserved boosted currents across the tilted slice $`T = T(t, x)`$ have densities $`m_* = (u - a\lvert p\rvert^2/(1 + au))/d_0`$ and $`e_* = \rho_0 - 1 - au\lvert p\rvert^2/((1 + au)d_0)`$ satisfying $`s(q - a/s) = m_* + a e_*`$ and $`\rho - s - aq = s e_*`$. For smooth compactly supported data with valid slice transition,*

```math
Q = \frac{M + aE}{s}, \qquad W = sE.
```

2. *(Finite-work mirror pair and leading $`O(1/r)`$ phase-transmission indistinguishability.) Choosing initial data at $`T = 0`$ (hence simultaneously at $`t = 0`$) with $`F(0) = 0`$ and $`u(0) = \pm\varepsilon g(x)`$, where $`g \ge 0`$ is smooth, nonzero, supported in $`B(0, L)`$, and $`0 < \varepsilon\lVert g\rVert_\infty < 1`$, yields zero initial spatial gradient and momentum, identical finite work $`W_+ = W_- = sE > 0`$, and strictly opposite charges $`Q_+ > 0 > Q_-`$ with $`Q_+ + Q_- = 2aE/s`$ (because $`E = \int[(1 - \varepsilon^2 g^2)^{-1/2} - 1] < \int\varepsilon g(1 - \varepsilon^2 g^2)^{-1/2} = \lvert M_\pm\rvert`$ since $`1 - \sqrt{1 - z^2} < \lvert z\rvert`$ for $`0 < \lvert z\rvert < 1`$). By oddness of the unboosted equation, $`F_- = -F_+`$ throughout smooth evolution in $`T`$ coordinates (a nonlinear transformation in lab time $`t`$). For any weak phase probe $`h = \delta F\rvert_T`$, $`\psi = \delta\Phi\rvert_t`$,*

```math
\partial_\mu\!\left[\left(\frac{\eta^{\mu\nu}}{d_0} - \frac{\partial^\mu F\,\partial^\nu F}{d_0^3}\right)\partial_\nu h\right] = 0, \qquad \psi(t, x) = \frac{s\,h(T, x)}{1 + a F_T(T, x)}, \qquad T = st - a F(T, x).
```

   *The linearized operator for $`h`$ is **identically equal** on $`F_+`$ and $`F_- = -F_+`$. For every weak free probe launched outside $`B(0, L)`$ at $`t = 0`$ (where $`\psi = s h`$ and $`\psi_t = s^2 h_T`$ on the exact rotor collar), $`h`$ evolves identically on both backgrounds. Under global small-amplitude dispersive decay (part 3 below), $`F = O(1/r)`$ and $`\partial F = O(1/r)`$ along fixed retarded time $`w = st - r`$ ($`r = \lvert x\rvert`$, $`n = x/r`$), forcing*

```math
\lim_{r\to\infty} r\,\psi_\pm\bigl((r + w)/s,\, rn\bigr) = s H(w, n), \qquad H(w, n) = \lim_{r\to\infty} r\,h(r + w, rn),
```

   *together with all $`w`$ derivatives: **no** collection of weak free phase probes can distinguish $`\mathrm{sign}\,Q`$ from leading $`O(1/r)`$ transmission on this finite-work class. (This obstruction does not extend to the massive latitude polarization, whose linearized coefficient contains an odd $`-2au/(s^2 d_0^2)`$ term, nor to lab energy excess $`W + aQ`$, nor to the unperturbed wave's own leading phase profile.)*

3. *(Global small-amplitude Klainerman decay and exact radiation-field charge formula.) Writing $`\Box = -\partial_T^2 + \Delta`$, the unboosted equation takes the quasilinear form $`\Box F = F^\alpha F^\beta F_{\alpha\beta}/d_0^2`$ with causal cone inside the unit cone. For the Klainerman vector-field family $`\Gamma`$ (translations, rotations, boosts $`T\partial_i + x_i\partial_T`$, scaling $`T\partial_T + x\cdot\nabla`$) and $`A_N = \sum_{\lvert I\rvert \le N}\lVert\partial\Gamma^I F\rVert_2`$ ($`N = 20`$), the Klainerman–Sobolev estimate $`\lvert\partial\Gamma^I F\rvert \le C A_N (1 + T + r)^{-1}(1 + \lvert T - r\rvert)^{-1/2}`$ ($`\lvert I\rvert \le N - 4`$) yields $`A_N(T) \le C_0\varepsilon + C_1(B\varepsilon)^2\int_0^T(1 + t)^{-2} A_N(t)\,dt`$, closing global smooth existence for sufficiently small $`\varepsilon`$ (with $`\lvert a F_T\rvert < 1`$, vanishing work in every bounded moving ball, and analogous bounds for $`h`$ up to 12 commutations). Null-structure cancellation inside $`F^\alpha F^\beta F_{\alpha\beta}`$ enforces at least one good derivative ($`\partial_T + \partial_r`$ or angular), proving integrable global source bounds*

```math
\int_0^\infty \lVert G_F\rVert_2\,dT \le C\varepsilon^3, \qquad \int_0^\infty \lVert G_F\rVert_1\,dT \le C\varepsilon^3, \qquad \int_0^\infty \lVert G_h\rVert_2\,dT \le C\varepsilon^2,
```

   *where $`G_F = (\partial_T^2 - \Delta)F`$ and $`G_h = (\partial_T^2 - \Delta)h`$. On compact strips of $`\xi = T - r`$, $`G_F, G_h = O(r^{-4})`$, establishing rigorous expansions $`F(T, rn) = R(\xi, n)/r + O(r^{-2})`$ and $`h(T, rn) = H(\xi, n)/r + H_2(\xi, n)/r^2 + O(r^{-3})`$ with $`2\partial_\xi H_2 = -\Delta_{S^2} H`$ ($`H_2 = 0`$ prior to front arrival), together with exact spherical-mean convergence $`M = \int_{\mathbb{R} \times S^2} R\,dw\,dn`$ and $`E = \int_{\mathbb{R} \times S^2} \lvert R'\rvert^2\,dw\,dn`$, hence*

```math
s Q = \int_{\mathbb{R} \times S^2} \bigl(R + a\lvert R'\rvert^2\bigr)\,dw\,dn.
```

4. *(Two-radius subleading $`O(1/r^2)`$ laboratory sign recovery and single-radius mixed derivative.) Holding common laboratory rotor retarded time $`w = st - r`$ fixed, substituting $`T = w + r - a R(w, n)/r + O(r^{-2})`$ into $`X_r(w, n) = \frac{r}{s}\psi((r + w)/s, rn)`$ gives*

```math
X_r(w, n) = H(w, n) + \frac{H_2(w, n) - a\,\partial_w(R H)(w, n)}{r} + O(r^{-2}),
```

   *where $`-a R H'`$ comes from the clock shift and $`-a R' H`$ from converting variations at fixed $`t`$. Forming $`B(w, n) = \lim_{r\to\infty} 2r(X_r(w, n) - X_{2r}(w, n))`$ yields the unperturbed-amplitude-free reconstruction*

```math
R(w, n) H(w, n) = \frac{1}{a}\int_{-\infty}^w\!\left[-\frac{1}{2}\int_{-\infty}^z \Delta_{S^2} H(y, n)\,dy - B(z, n)\right] dz
```

   *(with $`\int_{S^2} H_2\,dn = 0`$ on the full sphere). Launching a detached free spherical probe $`h^0(T, r) = [b(T - r) - b(T + r)]/r`$ ($`b \equiv 1`$ on $`\lvert w\rvert \le 2L`$, $`b \equiv 0`$ on $`\lvert w\rvert \ge 3L`$, initial data in $`2L \le r \le 3L`$) yields $`H = 1 + O(\varepsilon^2)`$ on $`[-L, L]`$ and*

```math
\mathcal{D} = -\frac{1}{a}\int_{-L}^L\!\int_{S^2}\!\int_{-L}^w B(z, n)\,dz\,dn\,dw = \int_{-L}^L\!\int_{S^2} R H\,dn\,dw = \pm\varepsilon\int g\,d^3x + O(\varepsilon^3),
```

   *matching $`\mathrm{sign}\,Q`$ whenever $`\int g \neq 0`$ and $`\varepsilon`$ is sufficiently small (requiring synchronized rotor clocks to accuracy better than $`O(1/r)`$, since an error $`\eta`$ in $`X_r`$ amplifies into $`B`$ by $`4r\eta`$). Differentiating additionally with respect to $`\varepsilon`$ at $`\varepsilon = 0`$ (where $`h_\varepsilon\rvert_0 = 0`$ by evenness) gives the exact single-radius mixed-derivative law*

```math
\left.\partial_\varepsilon\psi\right|_{\varepsilon=0} = -as\,\partial_T\bigl(F_1 h^0\bigr)(st, x),
```

   *where $`F_1`$ is the free wave with data $`(0, g)`$; for radial $`g`$ and $`r > 2L`$, $`\lvert w\rvert \le L`$, this reduces to $`\left.\partial_\varepsilon\psi\right|_{\varepsilon=0} = \frac{as}{2r^2} w g(\lvert w\rvert)`$ with zero $`1/r`$ term and signed $`1/r^2`$ coefficient.*

**Theorem 2.2 (Second-Order Even-Probe Leading-Radiation Readout and Large-Separation Linear-Charge Limit):**
*Keep the equatorial setting of Theorem 2.1 with $`F(0) = 0`$, $`F_T(0) = \varepsilon g(x)`$ supported in $`B(0, 1)`$ (rescalable by any length $`L > 0`$), and launch an initially detached free spherical probe $`\delta h(T, r) = \delta[b(T - r) - b(T + r)]/r`$ with smooth nonzero $`b`$ supported in $`[10, 12]`$.*

1. *(Leading $`O(1/r)`$ second-order even-probe phase readout.) Expanding $`F = \varepsilon U + \delta h + \dots + \varepsilon\delta^2 Y + \dots`$ (where $`U`$ is the free wave for data $`(0, g)`$ and $`Y`$ has zero initial data, justified by fivefold differentiation of the Klainerman decay estimates), the cubic term of $`1/d_0 = 1 - \frac{1}{2}(\partial F)^2 + O(\lvert\partial F\rvert^4)`$ yields*

```math
\Box Y = \frac{1}{2}\partial_\mu\!\left[(\partial h)^2 \partial^\mu U + 2(\partial U \cdot \partial h)\partial^\mu h\right].
```

   *From the leading $`O(1/r)`$ laboratory radiation field $`R = \lim_{r\to\infty} r(\Phi - at)/s`$ (where laboratory clock corrections vanish at leading order), form the even second probe difference*

```math
\mathcal{Y}_\varepsilon = \lim_{\delta\to 0}\frac{R_{\varepsilon,\delta} + R_{\varepsilon,-\delta} - 2 R_{\varepsilon,0} - R_{0,\delta} - R_{0,-\delta} + 2 R_{0,0}}{2\delta^2} = \varepsilon Y_{\mathrm{out}} + O(\varepsilon^3).
```

   *Introduce a fixed smooth radial processing weight $`V`$ with data $`(0, g_V)`$ ($`0 \le g_V \le 1`$, $`g_V \equiv 1`$ on $`r \le 1`$, $`g_V \equiv 0`$ on $`r \ge 2`$, radiation profile $`C(w) = \frac{1}{2}\int_{\lvert w\rvert}^2 r g_V(r)\,dr`$) and measure $`\mathcal{O} = -2\int_{S^2}\int C'(w)\mathcal{Y}_\varepsilon(w, n)\,dw\,dn = \varepsilon\mathcal{O}_1 + O(\varepsilon^3)`$. Because the spacetime intersection of $`U`$ ($`\lvert w\rvert \le 1`$) and incoming $`h`$ ($`v = T + r \in [10, 12]`$) is compact and angular integration replaces $`U`$ by its spherical average $`A(w)/r`$ ($`A(w) = \frac{1}{2}\int_{\lvert w\rvert}^1 y\bar{g}(y)\,dy`$), Green's formula and integration by parts over $`r = (v - w)/2 \in [r_-, r_+] = [4.5, 6.5]`$ give the exact identity*

```math
\frac{\mathcal{O}_1}{\pi} = \iint\!\left[\frac{8 A' C' b'^2}{r^2} - \frac{4(A' C' b^2 + A C b'^2)}{r^4} + \frac{8 A C b^2}{r^6}\right] dw\,dv.
```

   *When $`g \ge 0`$ is nonzero (so $`A' C' = w^2\bar{g}(\lvert w\rvert)/4 \ge 0`$, $`0 \le C \le 1`$, $`\int A' C' = \frac{1}{2}\int A = (8\pi)^{-1}\int g`$, and $`\int b^2 \le 2\int b'^2`$ by Cauchy–Schwarz on $`[10, 12]`$), discarding the nonnegative $`r^{-6}`$ term yields the strict positive lower bound*

```math
\mathcal{O}_1 \ge \pi\left(\frac{4}{r_+^2} - \frac{8}{r_-^4}\right)\int A\,dw \int b'^2\,dv > 0,
```

   *so $`\mathrm{sign}\,\mathcal{O} = \mathrm{sign}\,Q`$ at leading $`O(1/r)`$ order for sufficiently small $`\varepsilon \neq 0`$ (requiring the signed phase field itself, not intensity or energy even differences).*

2. *(Large-separation $`D \to \infty`$ linear-charge limit for sign-changing profiles.) Allow $`g`$ to change sign and shift the probe to $`b_D(v) = b_0(v - D)`$ ($`\mathrm{supp}\,b_0 \subset [-1, 1]`$, fixed $`\mathcal{B} = \int b_0'^2 > 0`$). Taking **first** the $`\varepsilon\delta^2`$ leading-radiation coefficient $`\mathcal{O}_1(D)`$ at fixed $`D > 4`$ and **then** $`D \to \infty`$ (where $`r = (D + y - w)/2`$ satisfies $`D^2/r^2 \to 4`$ and $`D^2/r^4 \to 0`$ uniformly on $`\lvert y\rvert, \lvert w\rvert \le 1`$, and $`\int A' C' = (8\pi)^{-1}\int g`$ regardless of sign) yields*

```math
\lim_{D\to\infty} \frac{D^2\,\mathcal{O}_1(D)}{4\mathcal{B}} = \int g\,d^3x = s\left.\frac{dQ}{d\varepsilon}\right|_{\varepsilon=0},
```

   *with convergence error $`O(D^{-2})`$ when $`b_0'^2`$ is even and $`O(D^{-1})`$ in general. Whenever $`\int g = 0`$, $`sQ = \frac{1}{2}a\varepsilon^2\int g^2 + O(\varepsilon^3)`$, whereas finite $`D`$ radial weighting in $`\mathcal{O}_1(D)`$ can be nonzero of either sign without determining $`\mathrm{sign}\,Q`$; moreover, the $`D^{-2}`$ scaling governs delayed radiation-intersection amplitude rather than a static two-body force.*

### Tier II — Primary-JSON & Pure-Stdlib Verified Numerical Certificates (Package 330)

All controls in Tables 1–4 use $`g(r) = (1 - r^2)^6`$ on $`r \le 1`$ ($`A(w) = (1 - w^2)^7/28`$), $`b_0(y) = (1 - y^2)^6`$ on $`\lvert y\rvert \le 1`$ ($`b(v) = b_0(v - 11)`$), and $`g_V(r) = (1 - ((r^2 - 1)/3)^6)^6`$ on $`1 \le r \le 2`$, verified directly against `packet_330/raw/data.json` and independent pure-stdlib Simpson quadratures (all 18 nonlinear graph-boost jet checks across $`a \in \{0.25, 0.6, 0.9\}`$: graph determinant error $`\le 3.331 \times 10^{-16}`$, flux identity $`\le 2.741 \times 10^{-16}`$, work identity $`\le 3.661 \times 10^{-16}`$, mirror-pair linearized operator difference `0`; exact weight $`G_V`$ check `0`; linear radiation integrals $`M_1, E_1`$ errors $`\le 5.552 \times 10^{-17}`$ and `0`).

*Table 1. Package 330: Finite-work mirror-pair initial data ($`F(0) = 0`$, $`u(0) = \varepsilon(1 - r^2)^6`$, $`n = 128`$ radial Simpson grid; 12 rows from `packet_330/raw/data.json`, all 24 rows across $`n \in \{64, 128\}`$ satisfy absolute residuals $`\lvert Q - (M + aE)/s\rvert \le 2.237 \times 10^{-15}`$, $`\lvert W - sE\rvert \le 3.936 \times 10^{-16}`$, exact mirror-pair work equality $`\le 8.944 \times 10^{-17}`$, charge sum $`\lvert Q_+ + Q_- - 2aE/s\rvert \le 3.888 \times 10^{-15}`$, and strict $`\lvert M\rvert > E > 0`$, $`\varepsilon Q > 0`$).*

| $`a`$ | $`\varepsilon`$ | $`Q`$ | $`W`$ | $`M`$ | $`E`$ |
|---:|---:|---:|---:|---:|---:|
| `0.25` | `0.02` | `0.005906992758` | `2.236966065e-05` | `0.005713645323` | `2.310328618e-05` |
| `0.25` | `-0.02` | `-0.005895062272` | `2.236966065e-05` | `-0.005713645323` | `2.310328618e-05` |
| `0.25` | `0.01` | `0.002951902763` | `5.591936946e-06` | `0.002856723729` | `5.775327644e-06` |
| `0.25` | `-0.01` | `-0.002948920397` | `5.591936945e-06` | `-0.002856723729` | `5.775327644e-06` |
| `0.6` | `0.02` | `0.007159384118` | `1.848262894e-05` | `0.005713645323` | `2.310328618e-05` |
| `0.6` | `-0.02` | `-0.007124729189` | `1.848262894e-05` | `-0.005713645323` | `2.310328618e-05` |
| `0.6` | `0.01` | `0.003575236156` | `4.620262115e-06` | `0.002856723729` | `5.775327644e-06` |
| `0.6` | `-0.01` | `-0.003566573165` | `4.620262115e-06` | `-0.002856723729` | `5.775327644e-06` |
| `0.9` | `0.02` | `0.01315570366` | `1.007048897e-05` | `0.005713645323` | `2.310328618e-05` |
| `0.9` | `-0.02` | `-0.01306029903` | `1.007048897e-05` | `-0.005713645323` | `2.310328618e-05` |
| `0.9` | `0.01` | `0.006565698266` | `2.517406957e-06` | `0.002856723729` | `5.775327644e-06` |
| `0.9` | `-0.01` | `-0.006541849147` | `2.517406957e-06` | `-0.002856723729` | `5.775327644e-06` |

*Table 2. Package 330: Two-radius subleading laboratory clock-shift recovery $`B = 2r(X_r - X_{2r})`$ against $`B_{\mathrm{ref}} = \frac{1}{2}a\varepsilon w(1 - w^2)^6`$ and rescaled single-radius mixed derivative $`r^2 \partial_\varepsilon\psi\rvert_{\varepsilon=0}`$ against $`\frac{1}{2}as w(1 - w^2)^6`$ across all `180` cases (`60` per radius over $`a \in \{0.25, 0.6, 0.9\}`$, $`\varepsilon \in \{\pm 0.02, \pm 0.01\}`$, $`w \in \{-0.6, -0.25, 0, 0.25, 0.6\}`$ in `packet_330/raw/data.json`; max two-radius error $`\le 5.425 \times 10^{-7}`$ halving cleanly by $`4\times`$ from $`r = 16`$ to $`r = 64`$, max mixed-derivative error $`\le 2.377 \times 10^{-10}`$, exact algebraic reduction error `0`).*

| $`r`$ | Max $`\lvert B - B_{\mathrm{ref}}\rvert`$ | Max Mixed-Deriv. Err |
|---:|---:|---:|
| `16` | `5.424e-07` | `2.377e-10` |
| `32` | `2.712e-07` | `5.916e-11` |
| `64` | `1.356e-07` | `1.494e-11` |

*Table 3. Package 330: Second-order even-probe radiation readout $`\mathcal{O}_1`$ comparing direct spacetime integral, integrated-by-parts formula, retarded far-front readout $`\mathcal{O}_1`$, and analytic lower bound $`\pi(4/6.5^2 - 8/4.5^4)\int A\int b'^2`$ across grids $`n \in \{16, 32, 64, 128\}`$ (`packet_330/raw/data.json`, 4 rows; at $`n \ge 64`$ by-parts error $`\le 3.034 \times 10^{-12}`$, far-vs-local error $`\le 1.670 \times 10^{-9}`$, fine-grid $`n = 64 \to 128`$ gap $`\le 1.511 \times 10^{-9}`$, $`\mathcal{B}`$ norm error $`\le 1.383 \times 10^{-11}`$, retarded propagation/quadrature/far errors $`\le 6.939 \times 10^{-18}`$).*

| $`n`$ | Direct Integral | By-Parts Integral | Far-Front $`\mathcal{O}_1`$ | Analytic Lower Bound | $`\lvert\mathrm{Direct} - \mathrm{Far}\rvert`$ | $`Y_{\mathrm{out}}(1)`$ |
|---:|---:|---:|---:|---:|---:|---:|
| `16` | `0.03133392835` | `0.03133412836` | `0.0313345656` | `0.01816634489` | `6.372e-07` | `-4.242696004e-05` |
| `32` | `0.03132729184` | `0.03132729262` | `0.03132723045` | `0.01816634489` | `6.139e-08` | `-4.225317883e-05` |
| `64` | `0.03132725635` | `0.03132725636` | `0.03132725468` | `0.01816634489` | `1.669e-09` | `-4.225010702e-05` |
| `128` | `0.03132725621` | `0.03132725621` | `0.03132725619` | `0.01816634489` | `1.661e-11` | `-4.225005743e-05` |

*Table 4. Package 330: Large-separation normalized response $`D^2\mathcal{O}_1(D)/(4\mathcal{B}) \to \int g_c\,d^3x = \frac{4096\pi}{45045}(1 - \frac{3}{17}c)`$ for $`g_c(r) = (1 - r^2)^6(1 - c r^2)`$ across $`c \in \{0, 4, 17/3\}`$ and $`D \in \{11, 22, 44, 88\}`$ (`packet_330/raw/data.json`, 12 rows from 24 grid runs; max $`n = 32 \to 64`$ grid gap $`\le 1.937 \times 10^{-6}`$, exact $`D = 11, c = 0`$ agreement with Table 3 error `0`, clean $`O(D^{-2})`$ convergence, and negative control at zero-mean $`c = 17/3`$ where all finite $`D`$ readings are strictly negative while converging to `0`).*

| $`c`$ | $`D`$ | $`n=32`$ Norm. | $`n=64`$ Norm. | Exact Limit $`\int g\,d^3x`$ | Grid Gap | Dist. Err |
|---:|---:|---:|---:|---:|---:|---:|
| `0` | `11` | `0.2800280418` | `0.2800277177` | `0.2856690756` | `3.241e-07` | `5.641e-03` |
| `0` | `22` | `0.2842642554` | `0.2842639388` | `0.2856690756` | `3.166e-07` | `1.405e-03` |
| `0` | `44` | `0.2853184315` | `0.2853181168` | `0.2856690756` | `3.147e-07` | `3.510e-04` |
| `0` | `88` | `0.2855816713` | `0.2855813571` | `0.2856690756` | `3.142e-07` | `8.772e-05` |
| `4` | `11` | `0.08188561335` | `0.08188688493` | `0.08402031634` | `1.272e-06` | `2.133e-03` |
| `4` | `22` | `0.08348585734` | `0.08348710269` | `0.08402031634` | `1.245e-06` | `5.332e-04` |
| `4` | `44` | `0.08388577966` | `0.08388701855` | `0.08402031634` | `1.239e-06` | `1.333e-04` |
| `4` | `88` | `0.08398575102` | `0.0839869883` | `0.08402031634` | `1.237e-06` | `3.333e-05` |
| `17/3` | `11` | `-0.0006737318497` | `-0.000671795394` | `0` | `1.936e-06` | `6.718e-04` |
| `17/3` | `22` | `-0.0001718085078` | `-0.0001699123647` | `0` | `1.896e-06` | `1.699e-04` |
| `17/3` | `44` | `-4.449193264e-05` | `-4.260572071e-05` | `0` | `1.886e-06` | `4.261e-05` |
| `17/3` | `88` | `-1.254909906e-05` | `-1.066536086e-05` | `0` | `1.884e-06` | `1.067e-05` |

---

<a id="p331"></a>
## 3. Zero-Momentum Internal Transport Bounds, Clean-Edge Exclusions, and Work-Center Shift Counterexamples (Package 331)

### Tier I — Exact Continuum Results

**Theorem 3.1 (Work-Flux-Latitude Balance, Cyclic Zero-Momentum Speed Bound, Clean-Edge Exclusions, and Boundary / Non-Periodic Extensions):**
*Work on full nonlinear $`\mathcal{L}_0 = 1 - d`$ over the uniform equatorial rotor ($`0 < a < 1`$, $`s = \sqrt{1 - a^2}`$, $`Z = N_3`$, $`K = e_3 \times N`$, $`Y = V - aK`$, $`G = L^{\mathsf{T}}\Lambda L`$, $`T^+ = G + (s - d)I_3`$, $`w = \rho - s - aq`$, $`F = S - aj = -L^{\mathsf{T}}\Lambda Y`$, $`p = S + (a/s)\nabla f`$, $`B = T^+ - (a/s)f_t I_3`$, where $`f`$ is any smooth extension of relative far-field longitude).*

1. *(Exact algebraic work split and latitude-weighted flux identity.) Taking the trace of $`\Lambda(A - V V^{\mathsf{T}}) = d I_2`$ yields pointwise*

```math
2w = Y^{\mathsf{T}}\Lambda Y + \mathrm{tr}\,G + H, \qquad H = \mathrm{tr}\,\Lambda - a^2 K^{\mathsf{T}}\Lambda K - 2s = \frac{(sc - 1)^2 + b^2}{c} + a^2 Z^2 c \ge 0,
```

   *where $`c = \Lambda_{11}`$, $`b = \Lambda_{12}`$ in an orthonormal tangent basis aligned with $`K/\lvert K\rvert`$ (or arbitrary orthonormal basis at the poles, where $`H`$ is strictly a nonnegative remainder density with no topological index meaning). In particular, $`\lvert F\rvert \le w`$ pointwise and $`W = \int w > 0`$ for every nontrivial localized field. On any domain where $`\lvert Z\rvert < 1`$ and $`f = \arg(N_1 + i N_2) - at`$ is the exact relative longitude ($`\nabla f = L^{\mathsf{T}} K/(1 - Z^2)`$, $`a + f_t = V^{\mathsf{T}} K/(1 - Z^2)`$), purely algebraic contraction gives*

```math
R_f := F - s^2 p + a(f_t p + B\nabla f) = a\,\frac{Z^2}{1 - Z^2}\,j,
```

   *and since $`f_t p + B\nabla f = \partial_t(f p) + \nabla \cdot (f B)`$ on Euler–Lagrange solutions, every moving domain $`\Omega(t)`$ with normal boundary speed $`b`$ obeys*

```math
\Delta\!\int_\Omega (x_i w + a f p_i) = \int_{t_0}^{t_1}\!\!\int_\Omega (s^2 p_i + R_{f,i}) - \int_{t_0}^{t_1}\!\!\oint_{\partial\Omega} \bigl[x_i(F \cdot n - b w) + a f((Bn)_i - b p_i)\bigr],
```

   *reducing under finite first moments and vanishing boundary terms to $`\frac{d}{dt}\int(xw + afp) = s^2 P + a\int\frac{Z^2}{1 - Z^2} j`$ ($`P = \int p`$; note that changing smooth extension $`f`$ by $`\psi = f - f_0`$ shifts $`R_{f,i} - R_{f_0,i} = a[\partial_t(\psi S_i) + \partial_j(\psi(T^+_{ji} - s\delta_{ji}))]`$, so across a piecewise-smooth branch cut around regular poles, the co-moving period average of $`a[Z^2 j_i/(1 - Z^2)]`$ acquires the subtracted seam flux $`\frac{a}{T}\int_{\mathrm{cut}}(f_- - f_+)[\nu_t S_i + \sum_j \nu_j(T^+_{ji} - s\delta_{ji} - v_j S_i)]\,d\Sigma`$, independent of cut choice).*

2. *(Cyclic zero-momentum speed bound and rigid-profile exclusion.) Let $`N = R_3(at)m(t, x - vt)`$ ($`v = u e`$, $`u > 0`$) be a smooth localized relative cycle of period $`T`$ with uniformly bounded finite work $`W > 0`$, returning uniformly to the rotor in colour and first jets at infinity. Setting $`[g] = T^{-1}\int_0^T dt\int d^3y\,g(t, y + vt)`$, the quadratic tail integrability of $`(p, B)`$ (independent of compact-core extension) and vanishing mean co-moving divergence yield*

```math
[F] = v W, \qquad [B] = v \otimes P, \qquad [G] = X I_3 + v \otimes P, \qquad X = \left[d - s + \frac{a}{s}f_t\right] > 0,
```

   *forcing $`P = P_e e \parallel v`$, and when $`\zeta = \sup\lvert Z\rvert < 1`$ (where $`f`$ lifts globally and periodically in co-moving coordinates without requiring finite first moments) $`v W - s^2 P = a[Z^2 j/(1 - Z^2)]`$. Letting $`g = X + u P_e > 0`$, Cauchy–Schwarz on $`[F \cdot e]`$ and (for $`0 < \zeta < 1`$) on $`a[Z^2 j \cdot e/(1 - Z^2)]`$ against $`H \ge a^2 Z^2 c`$ yields the strict combined budget bound*

```math
u^2 W^2 + \frac{1 - \zeta^2}{\zeta^2}(u W - s^2 P_e)^2 < g\bigl[2(W + u P_e) - 3g\bigr] \le \frac{(W + u P_e)^2}{3}
```

   *(with strictness at $`0 < \zeta < 1`$ from intermediate-latitude measure, at $`\zeta = 1`$ from the first bound plus $`[H] > 0`$ without continuing $`f`$ across poles, and exact $`uW = s^2 P_e`$ at $`\zeta = 0`$). Consequently,*

```math
P = 0, \quad W > 0, \quad u > 0 \quad \Longrightarrow \quad \sqrt{3}\,u < \max\lvert N_3\rvert \le 1.
```

   *In particular, no purely equatorial ($`\zeta = 0`$) cycle can translate at $`P = 0`$; whenever poles are absent ($`\zeta < 1`$), $`j`$ is integrable, and the boundary contribution of $`f`$ vanishes, simultaneously $`[j] = -v W/a`$ and $`a[Z^2 j/(1 - Z^2)] = v W`$ enforce both signs of longitudinal current inside a single cycle (whereas regular poles introduce an additional branch-cut flux term); and the co-rotating internal-change velocity $`U = Y + u Le`$ satisfies $`[(Le)^{\mathsf{T}}\Lambda U] = -u(W - X)`$ ($`3X \le 2W`$), giving $`[U^{\mathsf{T}}\Lambda U] \ge u^2(W - X)^2/X \ge u^2 W/6`$, which strictly forbids any rigid translating profile at $`P = 0`$, $`u > 0`$.*

3. *(Clean-edge exclusions, anisotropic dipole boundary sensitivity, and non-periodic bound.) If additionally $`\rho - 1/s, S, T^+, f_t, \nabla f`$ are absolutely integrable over the period with vanishing $`\int\nabla f`$ and mean $`f_t`$ ("clean edge"), then $`P = v E`$ with $`E = [\rho - 1/s] = W + aQ`$. Hence $`P = 0`$, $`v \neq 0`$ forces $`E = 0`$ and $`Q = -W/a`$, ruling out simultaneous neutrality $`Q = 0`$ for every $`0 < a < 1`$. Moreover, $`D_* := a^2 d + s^2\mathrm{tr}\,\Lambda - 2s \ge 0`$ (satisfying $`D_* \ge (1 - s)^2`$ for $`d \ge 1`$ and $`D_* \ge (d - s)^2/d`$ for $`d \le 1`$) obeys*

```math
0 = s^2 E = (3 s^2 - 1) X + [D_*],
```

   *strictly ruling out **all** clean-edge zero-momentum translating cycles whenever $`s^2 \ge 1/3`$, i.e. $`a^2 \le 2/3`$ (since even at $`s^2 = 1/3`$, $`[D_*] = 0`$ forces $`d \equiv s`$ and $`X = 0`$, contradiction). Conversely, for a slow finite-work dipole tail $`f = (d_*\cdot x)/\lvert x\rvert^3`$ outside a ball, the boundary subtraction $`(a/s)\oint_{\partial\Omega} f n`$ on a scaled star-shaped surface $`r = R h(n)`$ equals $`(a/s)\int_{S^2}(d_*\cdot n)(n - \nabla_{S^2}\log h)\,d\Omega`$ — explicitly $`\frac{4\pi a}{3s}(1 - \frac{4}{5}\lambda)d_*`$ for $`\log h = \lambda(\hat{d}_*\cdot n)^2`$ ($`\hat{d}_* = d_*/\lvert d_*\rvert`$) — demonstrating that zero momentum requires specifying the outer boundary when phase tails decay as $`O(r^{-2})`$. Finally, without periodicity, if $`P = 0`$, $`W`$ is constant, $`\int\lvert x - vt\rvert(w + \lvert p\rvert) = o(t)`$ as $`t \to \infty`$, and (for $`\zeta < 1`$) $`\int f p = o(t)`$ with vanishing finite-interval boundary terms, time-averaged Cauchy bounds yield the non-strict bound $`\sqrt{3}\,\lvert v\rvert \le \zeta`$ (applicable only when no $`O(t)`$ escaping radiation fraction violates the first-moment hypothesis).*

**Theorem 3.2 (Zero-Momentum Equatorial Dispersive Work-Center Shift and Pointwise-Neutral Meridional Opposite-Velocity Counterexamples):**
*Under unmodified $`\mathcal{L}_0`$ over the uniform equatorial rotor ($`0 < a < 1`$, $`s = \sqrt{1 - a^2}`$), zero total momentum $`P = 0`$ does not immobilize the work center $`X_w = W^{-1}\int x w`$:*

1. *(Connected equatorial dispersing pair with opposite asymptotic $`X_w`$ shifts at $`P = 0`$, $`Q = 0`$.) On the equatorial submanifold ($`N_3 = 0`$, $`p = -(q - a/s)\nabla f`$, $`s\lvert p\rvert \le w`$), vanishing boundary terms give $`X_w(t) - X_w(0) = s^2 t P/W + (a/W)(D_f(0) - D_f(t))`$ with $`\lvert D_f\rvert \le W\lVert f\rVert_\infty/s`$. Let $`g \ge 0`$ be smooth, radial, strictly decreasing inside $`B(0, 1)`$, and zero outside, set $`c_0 = \int g(\partial_1 g)^2/\int(\partial_1 g)^2`$, and prescribe connected initial data $`f(0) = \varepsilon g`$, $`q(0) = a/s + \sigma\varepsilon(g - c_0)\partial_1 g`$ ($`\sigma = \pm 1`$, $`\Phi_t = q\sqrt{(1 + \lvert\nabla f\rvert^2)/(1 + q^2)}`$). Then $`Q = 0`$, $`P = 0`$, orbital angular momentum vanishes, $`E = W > 0`$ is identical for $`\sigma = \pm 1`$, global small $`\varepsilon`$ Klainerman decay (Theorem 2.1 via the graph boost to $`T = 0`$) forces $`\lVert f(t)\rVert_\infty \to 0`$ (and vanishing work in every bounded moving ball), and*

```math
\lim_{t\to+\infty}\bigl(X_w(t) - X_w(0)\bigr) = -\frac{\sigma a \varepsilon^3}{W}\,e_1\int (g - c_0)^2(\partial_1 g)^2 \neq 0,
```

   *an $`O(\varepsilon)`$ opposite shift paid entirely by the axial-charge dipole while the lab energy center stays fixed (and zero net shift from $`t = -\infty`$ to $`t = +\infty`$).

2. *(Connected meridional pair with pointwise identical $`(N, q, \rho, w)`$, exact $`q = a/s`$, $`P = 0`$, and opposite initial velocities.) Let $`\xi = x/L_0`$, $`\theta = g(\lvert\xi\rvert) \in [0, \pi/2)`$ be smooth, radial, strictly decreasing inside $`\lvert\xi\rvert < 1`$, and set $`C = \cos^2\theta`$, $`h = 1 - C = \sin^2\theta`$, $`u = \partial_{\xi_1}\theta`$, $`\bar{h} = \int h u^2/\int u^2`$. Prescribing $`N = (\cos\theta, 0, \sin\theta)`$, $`T = (-\sin\theta, 0, \cos\theta)`$, $`\Pi = \lambda T + p_2 e_2`$ with $`\lambda = \sigma\delta(h - \bar{h})u`$ ($`\delta > 0`$, $`\sigma = \pm 1`$) and $`p_2 = a/(s\cos\theta)`$ gives smooth hyperbolic data ($`d = \det A/\rho > 0`$) with **exact pointwise neutrality** $`q \equiv a/s`$, $`P = 0`$, zero orbital momentum, pointwise identical $`(N, q, \rho, w)`$ for $`\sigma = \pm 1`$, $`j = (q/\rho)S`$, and exact initial work-center velocity*

```math
\left.W\dot{X}_{w,1}\right|_{t=0} = -\sigma\delta L_0^2 \int u^2(h - \bar{h})\left(1 - \frac{a^2}{s\rho}\right)d^3\xi.
```

   *For sufficiently large finite $`L_0`$ and small $`\delta > 0`$, the bracket converges uniformly to the strictly increasing function $`b(h) = 1 - a^2/(s\sqrt{1 + a^2/(s^2(1 - h))})`$, enforcing positive covariance and strict sign $`-\sigma`$ (generating an opposite $`q`$ dipole via $`\frac{d}{dt}\int x(q - a/s) = \int j = -W\dot{X}_w/a`$). Replacing $`p_2`$ by $`p_2 = a\cos\theta\,\rho`$ ($`\rho = \sqrt{(1 + \lvert\nabla_x\theta\rvert^2)(1 + \lambda^2)/(1 - a^2 C)}`$) enforces pointwise $`f_t = 0`$ (releasing pointwise $`q = a/s`$) and yields the pure-latitude velocity*

```math
\left.W\dot{X}_{w,1}\right|_{t=0} = -\sigma\delta L_0^2 a^2 \int u^2(h - \bar{h})^2\,d^3\xi
```

   *of strict sign $`-\sigma`$ for **every** $`L_0, \delta > 0`$ (with no long-time trapping claim in either family).*

### Tier II — Primary-JSON & Pure-Stdlib Verified Numerical Certificates (Package 331)

All algebraic jet identities of Theorem 3.1 are verified across 12 full-sphere jets ($`a \in \{0.25, 0.6, 0.9\}`$, $`Z \in \{-0.96, 0, 0.4, 0.99\}`$ in `packet_331/raw/data.json`: Legendre $`\le 1.111 \times 10^{-16}`$, determinant $`\le 1.955 \times 10^{-16}`$, work $`\le 2.221 \times 10^{-16}`$, $`\Lambda`$ inversion $`\le 2.153 \times 10^{-16}`$, $`H`$ positivity identity $`\le 3.850 \times 10^{-16}`$, $`2w`$ split $`\le 4.997 \times 10^{-16}`$, momentum `0`, axial current $`\le 1.111 \times 10^{-16}`$, phase identity $`R_f = a Z^2 j/(1 - Z^2)`$ $`\le 4.199 \times 10^{-16}`$, continuation difference $`\le 4.197 \times 10^{-16}`$, quadratic bound identity $`\le 5.552 \times 10^{-17}`$, and all pointwise Cauchy inequalities satisfied).

*Table 5. Package 331: Zero-momentum opposite-shift equatorial release ($`\varepsilon = 0.02`$, $`g(r) = (1 - r^2)^8`$) and meridional initial work-center velocity controls ($`L_0 = 32`$, $`\delta = 0.05`$, pointwise $`q = a/s`$ and pointwise $`f_t = 0`$) across grids $`n \in \{32, 64, 128\}`$, $`a \in \{0.25, 0.6, 0.9\}`$, and $`\sigma \in \{-1, +1\}`$ (`packet_331/raw/data.json`, 18 rows; all zero-budget checks $`\le 3.062 \times 10^{-16}`$, covariance $`\le 1.864 \times 10^{-20}`$, flux $`\le 2.885 \times 10^{-19}`$, variance $`\le 3.846 \times 10^{-19}`$, weighted $`\le 2.880 \times 10^{-19}`$, reflection parity $`\le 1.302 \times 10^{-18}`$, $`n = 32 \to 64`$ gap $`\le 5.306 \times 10^{-9}`$, $`n = 64 \to 128`$ gap $`\le 1.327 \times 10^{-9}`$).*

| $`n`$ | $`a`$ | $`\sigma`$ | Equatorial $`\Delta X_w`$ | Meridional $`\dot{X}_{w,1}`$ ($`q = a/s`$) | Meridional $`\dot{X}_{w,1}`$ ($`f_t = 0`$) |
|---:|---:|---:|---:|---:|---:|
| `32` | `0.25` | `-1` | `0.000143646347` | `2.152573879e-05` | `0.0004714632023` |
| `32` | `0.25` | `1` | `-0.000143646347` | `-2.152573879e-05` | `-0.0004714632023` |
| `32` | `0.6` | `-1` | `0.0002868445586` | `0.00010545753` | `0.00056057991` |
| `32` | `0.6` | `1` | `-0.0002868445586` | `-0.00010545753` | `-0.00056057991` |
| `32` | `0.9` | `-1` | `0.000235752683` | `0.0001132766594` | `0.0003769298539` |
| `32` | `0.9` | `1` | `-0.000235752683` | `-0.0001132766594` | `-0.0003769298539` |
| `64` | `0.25` | `-1` | `0.0001436723125` | `2.152974866e-05` | `0.0004715490401` |
| `64` | `0.25` | `1` | `-0.0001436723125` | `-2.152974866e-05` | `-0.0004715490401` |
| `64` | `0.6` | `-1` | `0.0002868967724` | `0.0001054768761` | `0.0005606824691` |
| `64` | `0.6` | `1` | `-0.0002868967724` | `-0.0001054768761` | `-0.0005606824691` |
| `64` | `0.9` | `-1` | `0.0002357958377` | `0.0001132974094` | `0.0003769988718` |
| `64` | `0.9` | `1` | `-0.0002357958377` | `-0.0001132974094` | `-0.0003769988718` |
| `128` | `0.25` | `-1` | `0.0001436788038` | `2.153075113e-05` | `0.0004715704996` |
| `128` | `0.25` | `1` | `-0.0001436788038` | `-2.153075113e-05` | `-0.0004715704996` |
| `128` | `0.6` | `-1` | `0.0002869098259` | `0.0001054817126` | `0.0005607081089` |
| `128` | `0.6` | `1` | `-0.0002869098259` | `-0.0001054817126` | `-0.0005607081089` |
| `128` | `0.9` | `-1` | `0.0002358066263` | `0.0001133025968` | `0.0003770161263` |
| `128` | `0.9` | `1` | `-0.0002358066263` | `-0.0001133025968` | `-0.0003770161263` |

*Table 6. Package 331: Anisotropic outer-surface dipole momentum factor $`\int_{S^2}(d_*\cdot n)(n - \nabla_{S^2}\log h)\,d\Omega \cdot \hat{d}_* = \frac{4\pi}{3}(1 - \frac{4}{5}\lambda)`$ for unit $`d_*`$ ($`\lvert d_*\rvert = 1`$, $`\hat{d}_* = d_*`$) and $`\log h = \lambda(\hat{d}_*\cdot n)^2`$ (`packet_331/raw/data.json`, 3 rows; 1024-point midpoint quadrature max relative error $`\le 3.179 \times 10^{-6}`$).*

| $`\lambda`$ | Midpoint ($`1024`$) | Exact $`\frac{4\pi}{3}(1 - \frac{4}{5}\lambda)`$ | Rel. Err |
|---:|---:|---:|---:|
| `-0.5` | `5.864306287` | `5.864306287` | `9.095e-13` |
| `0` | `4.18878621` | `4.188790205` | `9.537e-07` |
| `0.5` | `2.513266133` | `2.513274123` | `3.179e-06` |

---

<a id="p332"></a>
## 4. Colour-Fibre Pushforward Continuity, Timelike Fold Currents, Twin Births, and Axisymmetric Splitting (Package 332)

### Tier I — Exact Continuum Results

**Theorem 4.1 (Pushforward Colour-Measure Continuity, Frame-Invariant Timelike Fold-Current Sign Law, and Singular Colour-Measure Ratios):**
*Let $`N : \mathbb{R}^{1,3} \to S^2`$ be any smooth laboratory solution of unmodified $`\mathcal{L}_0 = 1 - d`$, let $`e \in S^2`$ be a fixed target axis ($`K_e = e \times N`$, $`J_e = (q_e, j_e)`$), and let $`m(t, x)`$ be a smooth spatial mask.*

1. *(Pushforward colour-measure balance and causal type matrix $`C`$.) Pushing forward along $`N`$ at fixed laboratory time $`t`$ via $`\mu_e = N_*(m q_e\,d^3x)`$ and $`\mathcal{J}_e = N_*(m C K_e\,d^3x)`$, where $`C = (V V^{\mathsf{T}} - L L^{\mathsf{T}})\Lambda = \Lambda - d I`$ on $`T_N S^2`$, yields the exact weak continuity law on $`S^2`$:

```math
\partial_t \mu_e + \mathrm{div}_{S^2}\mathcal{J}_e = N_*\bigl((m_t q_e + \nabla m \cdot j_e)\,d^3x\bigr)
```

   *(since $`V q_e + L j_e = C K_e`$; for a time-dependent colour mask $`\chi(t, y)`$, an additional $`\int \chi_t\,d\mu_e`$ appears). In terms of $`B_i = \frac{1}{2}\varepsilon_{ijk} N \cdot (L_j \times L_k)`$ and $`E_i = N \cdot (V \times L_i)`$,*

```math
\det C = \lvert B\rvert^2 - \lvert E\rvert^2, \qquad \eta(J_e, J_f) = K_e^{\mathsf{T}}(d\Lambda - \Lambda^2) K_f.
```

   *At spatial rank 2 where the normal fibre velocity $`U \perp \ker L`$ solves $`LU = -V`$, $`\det C = \lvert B\rvert^2(1 - \lvert U\rvert^2)`$: on slow fibres ($`\lvert U\rvert < 1`$), $`C \prec 0`$ and all nonzero axis currents are spacelike (making $`\mathrm{sign}\,q_e`$ observer-dependent), whereas $`\det C < 0`$ admits timelike axis currents.*

2. *(Frame-invariant timelike normal-projection sign at generic folds.) At any spacetime fold event of colour $`p`$ where $`\mathrm{rank}\,L = 1`$ ($`L_1 = b\tau`$, $`b > 0`$, $`L_2 = L_3 = 0`$) and full spacetime rank is 2 ($`V = h\tau + c n`$, $`c \neq 0`$, $`n \perp \tau`$ unit normal in $`T_p S^2`$), fixing the normal-projection axis $`e = p \times n`$ ($`K_e(p) = n`$) gives*

```math
d^2 = (1 + b^2)(1 - c^2) - h^2, \qquad q_e = \frac{(1 + b^2)c}{d}, \qquad j_{e,1} = -\frac{bhc}{d}, \qquad j_{e,2} = j_{e,3} = 0,
```

```math
\mathrm{sign}\,q_e = \mathrm{sign}\,c, \qquad \frac{\lvert j_e\rvert}{\lvert q_e\rvert} = \frac{\lvert bh\rvert}{1 + b^2} < 1, \qquad n^{\mathsf{T}} C n = c q_e > 0.
```

   *Hence $`J_e`$ is strictly timelike in a neighborhood of the fold, $`q_e \neq 0`$, and the density $`-\eta(J_e, u)`$ along **every** future-directed unit timelike normal $`u`$ preserves the same strict sign (even on tilted spacelike slices where spatial rank becomes 2 with superluminal sheet speed $`\lvert U\rvert > 1`$, confirming that the fibre intersection is not a causal charge trajectory). Reversing $`n \mapsto -n`$ flips both $`e`$ and $`c`$ while keeping $`c q_e > 0`$ invariant; conversely, the tangential projection $`K_f(p) = \tau`$ gives $`q_f = h/d`$ with unconstrained sign, and background-subtracted rotor excess $`q_e - q_{e,b}`$ need not preserve the sign of $`q_e`$ (moreover, on a rotating frame $`N = R_3(at)n`$, subtracting the homogeneous rotor charge density $`q_b = a/s`$ from the colour-pushed excess differs from subtracting a separately colour-weighted background by $`q_b\int m[\chi(n_b) - \chi(n)]`$, and does not extend to non-axial rotating projections).*

> [Line omitted in this extract.]

```math
(M_0, M_e, J_e^{\mathrm{col}})(y) = \int_{N^{-1}(y)} (1, q_e, C K_e)\,\frac{m\,d\ell}{\lvert B\rvert}.
```

   *Setting $`A_g = g_*/(b\sqrt{\lvert\det H\rvert})`$ at the fold event, a definite $`H`$ yields a one-sided step jump $`2\pi A_g`$ across the critical curve (occupied side determined by the sign of $`H`$), while a saddle $`H`$ yields a two-sided logarithmic singularity $`2 A_g\log(1/\lvert r\rvert) + O(1)`$. Denoting jump or $`\log(1/\lvert r\rvert)`$ coefficient extraction by $`\mathcal{S}`$,*

```math
\frac{\mathcal{S}(M_e)}{\mathcal{S}(M_0)} = q_{e,*}, \qquad \frac{\mathcal{S}(n \cdot J_e^{\mathrm{col}})}{\mathcal{S}(M_e)} = c, \qquad \frac{\mathcal{S}(n \cdot J_e^{\mathrm{col}})}{\mathcal{S}(M_0)} = c q_{e,*} > 0,
```

> [Line omitted in this extract.]

**Theorem 4.2 (Twin Same-Orientation Loop Births with Opposite Axial Charges, Axisymmetric Fold Splitting via Elliptic Integrals, and Vanishing-Work Charge Shells):**

1. *(Simultaneous birth of two identically oriented loops with opposite $`Q_3`$ and independent Hopf extension.) On a quiet background $`-p`$ ($`p = e_1`$, $`n = e_2`$, $`\tau = -e_3`$, $`e = p \times n = e_3`$), define in a small ball around the origin*

```math
u = b x_1, \qquad v = \frac{\kappa\lvert x\rvert^2}{2}, \qquad N = \bigl(\sqrt{1 - u^2 - v^2},\, v,\, -u\bigr), \qquad \Pi = -l\,\chi(\lvert x\rvert)(e_3 \times N),
```

   *with $`b, \kappa, l > 0`$ and smooth continuation inside $`N_2 \ge 0`$ to constant $`-p`$ ($`\Pi = 0`$, $`H_{\mathrm{Hopf}} = 0`$, finite energy). At the center, $`q_3 = -l`$, $`c = -l/\sqrt{1 + b^2 + l^2}`$, and $`H = \kappa I_2`$; local hyperbolic evolution has no preimage of $`p`$ just prior to $`t = 0`$ and spawns one regular closed loop of leading radius $`\sqrt{-2ct/\kappa}`$ just after $`t = 0`$. Placing a separated copy rotated in target space by $`\pi`$ around $`p`$ (a proper $`SO(3)`$ rotation fixing $`\pm p`$ and reversing $`e_3 \mapsto -e_3`$) produces — prior to causal contact — two simultaneously born loops with **identical** preimage curves $`N^{-1}(p)`$, speeds, $`B`$ orientations, $`d`$, energy, momentum, and stresses (zero momentum and angular momentum per ball, zero total $`Q_3`$), yet **strictly opposite** axial charge and current fields $`(q_3, j_3)`$ (distinguished by the opposite occupied sides of neighbouring colours via Theorem 4.1(3)). Adjoining a distant $`H_{\mathrm{Hopf}} = 1`$ ball with $`\Pi = 0`$ on the initial slice (outer colour $`-p`$) preserves both opposite local charge births on the same short causally protected time interval inside a globally $`H_{\mathrm{Hopf}} = 1`$ history, while replacing $`v`$ by $`\kappa(x_2^2 - x_3^2)/2`$ produces a saddle with the same first jet and sign law.*

2. *(Axisymmetric fold splitting into minimum plus saddle and exact elliptic-integral reduction.) Under exact axisymmetry ($`r = R > 0`$, transverse fold $`(b(r - R), \kappa z^2/2)`$), two counter-oriented circles open simultaneously with local $`du\,dv`$ density $`M_g(h) = \frac{2\pi R}{b}\sqrt{\frac{2}{\kappa h}}\,g_* + O(1)`$ ($`O(\varepsilon^{3/2})`$ charge in an $`\varepsilon \times \varepsilon`$ colour square). Perturbing Cauchy data inside unmodified $`\mathcal{L}_0`$ to $`(u, v) = (b(r - R),\, \kappa z^2/2 + \delta(1 - \cos\varphi))`$ ($`\delta > 0`$) gives, while the preimages remain inside the coordinate neighborhood of the ring, the exact local $`du\,dv`$ density along $`u = 0`$ (equivalently $`S^2`$ area density in an equal-area target chart, or after dividing by the chart Jacobian)*

```math
M_0(h) = \frac{R}{b}\sqrt{\frac{2}{\kappa}}\int_{\delta(1 - \cos\varphi) < h} \frac{d\varphi}{\sqrt{h - \delta(1 - \cos\varphi)}} = \frac{R}{b}\sqrt{\frac{2}{\kappa}}\frac{4}{\sqrt{M}}\,K(m),
```

   *where $`M = \max(h, 2\delta)`$, $`m = \min(h, 2\delta)/M`$, and $`K(m) = \int_0^{\pi/2}(1 - m\sin^2\theta)^{-1/2}\,d\theta`$. For $`0 < h < 2\delta`$ there is **one** closed loop (jump $`2\pi R/(b\sqrt{\kappa\delta})`$ at $`h \downarrow 0`$), at $`h = 2\delta`$ a saddle (log slope $`2R/(b\sqrt{\kappa\delta})`$), and for sufficiently small $`h > 2\delta`$ (within the ring coordinate neighborhood) two loops. Thus $`\lim_{h\downarrow 0}\sqrt{h}\,M_0(h) = 0`$ at fixed $`\delta > 0`$, whereas $`\lim_{\delta\downarrow 0}\sqrt{h}\,M_0(h) = \frac{2\pi R}{b}\sqrt{\frac{2}{\kappa}} > 0`$ at fixed sufficiently small $`h > 0`$: the two limits do not commute. Dynamically, setting $`(u_t, v_t) = (0, -c_0)`$ ($`0 < c_0 < 1`$) yields $`t_{\min}(\varphi, \delta) = \delta(1 - \cos\varphi)/c_0 + O_{C^2}(\delta^2)`$, splitting simultaneous two-loop birth into a single-loop interval of duration $`2\delta/c_0 + O(\delta^2)`$ followed by a saddle transition to two loops, all at strictly negative $`q_e`$ near $`\delta = 0`$.*

3. *(Vanishing-work large-radius spherical charge shells on the rotating rotor.) On the uniform equatorial rotor ($`0 < a < 1`$, $`s = \sqrt{1 - a^2}`$), a uniform spherical shell $`R \le r \le 2R`$ of volume $`V = \frac{28\pi}{3}R^3`$ carrying constant axial charge excess $`x = Q/V`$ ($`\nabla N = 0`$, $`q = a/s + x`$, $`\rho = \sqrt{1 + q^2}`$) has exact excess work*

```math
\Delta W = \frac{V x^2 s^2}{\sqrt{1 + (a/s + x)^2} + 1/s + a x} = \frac{s^3 Q^2}{2 V}\bigl(1 + O(R^{-3})\bigr),
```

   *vanishing as $`O(R^{-3})`$ at fixed $`Q = \pm 1`$ and proving that a small global work budget does not bound total charge without a spatial-radius constraint.*

### Tier II — Primary-JSON & Pure-Stdlib Verified Numerical Certificates (Package 332)

All 12 fold-jet identities of Theorem 4.1 (`packet_332/raw/data.json`: $`b = 0.83`$, $`h \in \{-0.43, 0.57\}`$, $`c \in \{-0.47, 0.36\}`$, $`l \in \{0, 0.04, 1.2\}`$) match exact Hamiltonian formulas to machine precision (determinant $`\le 1.260 \times 10^{-16}`$, $`h`$ $`\le 1.111 \times 10^{-16}`$, $`c`$ $`\le 5.552 \times 10^{-17}`$, $`\Lambda`$ $`\le 1.786 \times 10^{-16}`$, $`\det C`$ area law $`\le 3.331 \times 10^{-16}`$, colour currents $`\le 4.441 \times 10^{-16}`$, causal cone identity $`\le 4.997 \times 10^{-16}`$, fold charge/current at $`l = 0`$ $`\le 1.111 \times 10^{-16}`$ / $`2.776 \times 10^{-17}`$, and strict future-normal sign invariance across all three tested Lorentz boosts $`(0.98, 0)`$, $`(-0.98, 0)`$, $`(0.1, 0.8)`$). All 16 twin-block samples of Theorem 4.2(1) ($`b = 0.8`$, $`\kappa = 0.6`$, $`l = 1`$, $`\sigma = \pm 1`$, $`x = \pm 0.1`$, $`y = \pm 0.2`$, $`z = \pm 0.3`$) satisfy exact target $`\pi`$ rotation parity, exact energy equality, and exact zero-sum charge/momentum cancellation with residual `0`.

*Table 7. Package 332: Axisymmetric fold-splitting colour-volume density $`M_0(h)`$ at $`R = b = \kappa = 2\delta = 1`$ comparing midpoint quadrature against exact arithmetic-geometric-mean (AGM) evaluation of $`4\sqrt{2}\,K(m)/\sqrt{\max(h, 1)}`$ (`packet_332/raw/data.json`, 6 rows from 18 grid runs; error columns report normalized residuals $`\lvert M_0^{(n)} - M_0\rvert / \max(1, \lvert M_0\rvert)`$, max $`\le 1.191 \times 10^{-8}`$ at $`n = 128`$, $`\le 3.245 \times 10^{-15}`$ at $`n = 512`$, and $`\le 2.076 \times 10^{-15}`$ at $`n = 1024`$).*

| $`h`$ | Midpoint ($`n=1024`$) | Exact AGM $`M_0(h)`$ | Norm. Err ($`n=128`$) | Norm. Err ($`n=512`$) | Norm. Err ($`n=1024`$) |
|---:|---:|---:|---:|---:|---:|
| `0.01` | `8.908106122` | `8.908106122` | `1.994e-16` | `1.994e-16` | `1.994e-16` |
| `0.5` | `10.48823022` | `10.48823022` | `0` | `0` | `0` |
| `0.999` | `27.3855813` | `27.3855813` | `1.181e-08` | `1.297e-16` | `2.076e-15` |
| `1.001` | `27.37471965` | `27.37471965` | `1.191e-08` | `3.245e-15` | `1.817e-15` |
| `2` | `7.416298709` | `7.416298709` | `2.395e-16` | `2.395e-16` | `2.395e-16` |
| `100` | `0.8908106122` | `0.8908106122` | `1.110e-16` | `1.110e-16` | `1.110e-16` |

*Table 8. Package 332: Asymptotic singularity-coefficient limits of $`M_0(h)`$ at $`r = 2^{-\ell}`$ ($`\ell \in \{8, 16, 24\}`$) confirming the minimum step jump ($`M_0(r)/(2\pi\sqrt{2}) \to 1`$), left and right saddle logarithmic slopes ($`(M_0(1 \mp r) - M_0(1 \mp 2r))/\ln 2 \to 2\sqrt{2}`$), and axisymmetric large $`h`$ limit ($`\sqrt{1/r}\,M_0(1/r)/(2\pi\sqrt{2}) \to 1`$) (pure-stdlib AGM evaluation matching sealed benchmarks; max limit error at $`\ell = 24`$ $`\le 3.445 \times 10^{-7}`$).*

| $`\ell`$ | Jump Ratio ($`\to 1`$) | Left Log Slope ($`\to 2\sqrt{2}`$) | Right Log Slope ($`\to 2\sqrt{2}`$) | Axisym. Far Ratio ($`\to 1`$) |
|---:|---:|---:|---:|---:|
| `8` | `1.000978714` | `2.808641838` | `2.847946559` | `1.000978714` |
| `16` | `1.000003815` | `2.82826404` | `2.828590201` | `1.000003815` |
| `24` | `1.000000015` | `2.828426151` | `2.828428099` | `1.000000015` |

*Table 9. Package 332: Large-radius uniform-charge spherical-shell excess work $`\Delta W`$ on the equatorial rotor ($`V = \frac{28\pi}{3}R^3`$, $`a \in \{0.25, 0.6\}`$, $`Q \in \{-1, +1\}`$, $`R \in \{4, 8, 16\}`$; `packet_332/raw/data.json`, 12 rows; max algebraic shell-work identity error $`\le 5.929 \times 10^{-17}`$, exact $`O(R^{-3})`$ decay and $`2\Delta W V/(s^3 Q^2) \to 1`$).*

| $`a`$ | $`Q`$ | $`R`$ | Exact Shell Work $`\Delta W`$ | Ratio $`2\Delta W V/(s^3 Q^2)`$ |
|---:|---:|---:|---:|---:|
| `0.25` | `-1` | `4` | `0.0002418890964` | `1.000128945` |
| `0.25` | `-1` | `8` | `3.023272619e-05` | `1.000016123` |
| `0.25` | `-1` | `16` | `3.77903746e-06` | `1.000002015` |
| `0.25` | `1` | `4` | `0.0002418267015` | `0.9998709634` |
| `0.25` | `1` | `8` | `3.023175127e-05` | `0.9999838754` |
| `0.25` | `1` | `16` | `3.779022227e-06` | `0.9999979845` |
| `0.6` | `-1` | `4` | `0.0001364534214` | `1.000255821` |
| `0.6` | `-1` | `8` | `1.705286056e-05` | `1.000031974` |
| `0.6` | `-1` | `16` | `2.131547935e-06` | `1.000003997` |
| `0.6` | `1` | `4` | `0.0001363836338` | `0.9997442516` |
| `0.6` | `1` | `8` | `1.705177013e-05` | `0.9999680275` |
| `0.6` | `1` | `16` | `2.131530897e-06` | `0.9999960034` |

---

<a id="p333"></a>
## 5. Global Small-Data Two-Region Relative Transfer, Aperture Reversal, Arbitrary Sign Matrices, and Rotating-Equator Impulse (Package 333)

### Tier I — Exact Continuum Results

**Theorem 5.1 (Global Small-Data Two-Region Transfer Laws, Cone-Aperture Sign Reversal, and Late-Time Rotating-Equator Impulse):**
*Work on unmodified $`\mathcal{L}_0 = 1 - d`$ over the quiet homogeneous background $`N_b = e_3`$ (parts 1–2) and over the uniform equatorial rotor (part 3).*

1. *(Global small-data convergence and dual midplane / far-sphere transfer laws.) Place two disjoint balls $`B(x_{A,B}, R)`$ centered at $`x_{A,B} = \mp \frac{D}{2}e_z`$ ($`D > 2R`$) with smooth radial profiles $`g_i`$ ($`\mathrm{supp}\,g_i \subset [0, R]`$) and unit meridional vectors $`a_i \perp e_3`$ ($`k = a_A \cdot a_B`$, $`\sigma = e_3 \cdot (a_A \times a_B)`$). Prepare each region at $`t = 0`$ from its exact isolated single-region solution evaluated at time $`-\tau_i \le 0`$ with $`R + \max\tau_i < D/2`$ ($`\tau = \tau_A - \tau_B`$; at $`\tau_A = \tau_B = 0`$, $`N(0, x) = e_3\cos(\varepsilon g_i(r_i)) + a_i\sin(\varepsilon g_i(r_i))`$, $`\Pi(0, x) = 0`$). Every isolated single-region evolution preserves its meridian by reflection, so its axial current $`(q, j)`$ vanishes identically for all time (and at $`\tau_i = 0`$ its initial $`\Pi`$, vector Noether density, momentum, and $`H_{\mathrm{Hopf}}`$ vanish pointwise; jointly, $`\sigma = 0`$ forces exact zero axial current). Writing $`N = (U, H)`$ ($`H = \sqrt{1 - \lvert U\rvert^2}`$, $`G_{\mu\nu} = \eta_{\mu\nu} + N_\mu \cdot N_\nu`$, $`B^{\mu\nu} = d G^{\mu\nu}`$) combines the quasilinear wave equation and exact rotational divergence law:*

```math
G^{\mu\nu}\bigl(\partial_{\mu\nu} U^a + \Gamma^a_{bc}(U)\partial_\mu U^b \partial_\nu U^c\bigr) = 0, \qquad \Box U = \partial_\mu R^\mu, \qquad R^\mu = \partial^\mu U - B^{\mu\nu}(H\partial_\nu U - U\partial_\nu H).
```

   *For the 20-derivative Klainerman norm $`A(t) = \sum_{\lvert I\rvert \le 20}(\lVert Z^I U\rVert_2 + \lVert\partial Z^I U\rVert_2)`$ (at fixed $`D, R, g_i, \tau_i`$), Duhamel's estimate for $`\Box Y = \partial_\mu H^\mu`$ controls $`\lVert Z^I U\rVert_2`$ without low-frequency loss while the quasilinear energy controls $`\lVert\partial Z^I U\rVert_2`$, closing global smooth existence $`A(t) \le M\lvert\varepsilon\rvert`$ for sufficiently small $`\varepsilon`$, uniform free-wave approximation $`\sup_{t\ge 0}(\lVert U - \varepsilon\psi\rVert_2 + \lVert\partial(U - \varepsilon\psi)\rVert_2) \le C\lvert\varepsilon\rvert^3`$ ($`\psi = a_A u_A + a_B u_B`$), uniform $`L^1`$ current control $`(q, j_i) = \varepsilon^2(\psi \wedge \psi_t, -\psi \wedge \partial_i\psi) + O_{L^1_x}(\varepsilon^4)`$, exact asymptotic scattering in $`H^1 \times L^2`$ (with corrected momentum $`U_t + R^0`$ converging in $`\dot{H}^{-1}`$), and vanishing energy/charge in every bounded moving volume ($`\sup_x(\lvert q\rvert + \rho - 1) = O(\varepsilon^2(1 + t)^{-2})`$). Defining $`F_i(s) = \frac{1}{2}s g_i(\lvert s\rvert)`$, $`C(\delta) = \int_{\mathbb{R}} F_A(s + \delta) F_B(s)\,ds`$, and the mixed right-half-space transfers $`\Delta O = O(A, B) - O(A, 0) - O(0, B) + O(0, 0)`$ over $`z > 0`$ as $`t \to +\infty`$, both direct midplane integration over $`z = 0`$ (where $`j_z^{(2)} = \frac{\sigma D}{2r}\partial_r(u_A u_B)`$ reduces to the axis point $`r = D/2`$, while preserving the $`1/r`$ spherical derivative in $`T_{zz}^{(2)}`$ is essential for $`\Delta P`$) and far-sphere radiation integration over $`n_z > 0`$ yield identically:*

```math
\Delta Q = -\frac{4\pi\varepsilon^2\sigma}{D}\,C(\tau) + O(\varepsilon^4), \qquad \Delta E = \frac{4\pi\varepsilon^2 k}{D}\,C'(\tau) + O(\varepsilon^4), \qquad \Delta P = -\frac{4\pi\varepsilon^2 k}{D^2}\,C(\tau) + O(\varepsilon^4),
```

   *with finite-time simultaneous-release ($`\tau = 0`$) charge $`Q_R(t) = -\frac{4\pi\varepsilon^2\sigma}{D}\int_{D/2 - t}^{D/2} F_A(s) F_B(s)\,ds + O(\varepsilon^4)`$ (reaching its exact leading plateau $`-\frac{2\pi\varepsilon^2\sigma}{D}\int_0^R r^2 g_A g_B\,dr`$ at $`t = D/2 + R`$; for identical $`g_A = g_B`$, reflection symmetry enforces exact zero net energy flux across $`z = 0`$ at all smooth times despite nonzero charge transfer), complex pairing $`\lim_{\varepsilon\to 0}(-D^2\Delta P - iD\Delta Q)/(4\pi\varepsilon^2) = (k + i\sigma)C(\tau)`$, and leading delay identity $`\partial_\tau \Delta P^{(2)} = -\Delta E^{(2)}/D`$ (note that the $`1/D`$ and $`1/D^2`$ factors come from free-wave expansion at fixed $`D`$, not uniform $`D \to \infty`$ limits at fixed $`\varepsilon`$ or static forces).*

2. *(Cone-aperture and delay sign reversal.) Integrating over the directional cone $`n_z > \eta`$ ($`0 \le \eta < 1`$) at $`\tau = 0`$ yields uniformly in $`\eta`$:*

```math
Q_\eta(+\infty) = -\frac{4\pi\varepsilon^2\sigma}{D}\,C(D\eta) + O(\varepsilon^4),
```

   *and $`P_\eta^{(2)} = \eta E_\eta^{(2)} + P^{(2)}_{\mathrm{half}}(\tau = D\eta)`$. For identical positive $`g`$ inside $`B(0, R)`$ and $`\sigma > 0`$, $`C(0) > 0`$ whereas $`C(\delta) < 0`$ throughout $`R < \delta < 2R`$ (since $`F(s + \delta)`$ and $`F(s)`$ have opposite signs across their overlap). Consequently, narrowing the cone to $`\eta = 3R/(2D)`$ (or shifting the relative release clock to $`\tau = 3R/2`$ at $`D > 5R`$) strictly reverses the sign of $`Q`$ (and at shifted $`\tau`$ when additionally $`k > 0`$, simultaneously reverses both $`\Delta Q`$ and $`\Delta P`$) without altering axes, profiles, or half-space — whereas translating the dividing plane parallel to itself leaves $`Q_R(+\infty)`$ invariant, and the directional dipole $`\int_{-1}^1 \mu\,dQ^{(2)}`$ vanishes identically for identical profiles.*

3. *(Late-time rotating-equator phase-corrected mixed impulse.) On the rotating equatorial branch $`\Phi = at + f`$ ($`0 < a < 1`$, $`s = \sqrt{1 - a^2}`$) with disjoint radial initial data $`f(0) = \varepsilon(g_A + g_B)`$ and exact pointwise $`q(0) = a/s`$ (hence $`f_t(0) = a(\sqrt{1 + \lvert\nabla f\rvert^2} - 1)`$), the phase-corrected mixed right-half-space impulse ($`p_z = -(q - a/s)f_z`$) obeys at leading order for $`U = st > D/2 + R`$,*

```math
\Delta P_{c,R}^{(2)}(t) = -\frac{\pi}{s^2}\left(\frac{4 C(0)}{D^2} + \int_{-R}^R \frac{F_A(x) F_B(x)}{(U + x)^2}\,dx\right).
```

   *Passing to the graph-boosted scalar $`T = st - af/s`$, $`Y(T, x) = f(t, x)/s`$ ($`Y(0) = \varepsilon(g_A + g_B)/s + O(\varepsilon^2)`$, $`Y_T(0) = O(\varepsilon^2)`$) and using the global decay bounds of Theorem 2.1 gives $`\lvert T - U\rvert \le C\varepsilon/\sqrt{1 + U}`$ and $`p_z = -Y_T(U)\partial_z Y(U) + O_{L^1}(\varepsilon^3/\sqrt{1 + U})`$, certifying the true fixed small $`\varepsilon`$ late-time limit*

```math
\Delta P_{c,R}(+\infty) = -\frac{4\pi\varepsilon^2}{s^2 D^2}\,C(0) + O_{a,D,g_A,g_B}(\varepsilon^3)
```

   *(while excluding bounded-volume work trapping and without removing the canonical surface difference $`(a/s)\int_{z>0}\partial_z f`$ or extending to two-polarization rotor backgrounds).*

**Theorem 5.2 (Four-Meeting Sign-Factorization Obstruction, Arbitrary-Rank Sign Matrices at Fixed Axes, and Inverse-Problem Ambiguity):**
*Under the quiet-background two-region setting of Theorem 5.1(1) at $`\tau = 0`$:*

1. *(Four-meeting obstruction vs perpendicular rank-1 mirage.) Fixing identical positive $`g`$ and testing two left meridional angles $`\{0, \pi/2\}`$ against two right angles $`\{\pi/4, 3\pi/4\}`$ yields $`\sigma_{ij}`$ signs $`\begin{pmatrix} + & + \\ - & + \end{pmatrix}`$ and right-half-space charge signs $`\begin{pmatrix} - & - \\ + & - \end{pmatrix}`$ whose four-entry rectangle product is strictly **negative**. Hence at fixed sufficiently small $`\varepsilon \neq 0`$, no scalar factorization $`\mathcal{R}(A, B) = \gamma\,a(A)b(B)`$ with a common nonzero constant $`\gamma`$ — even with arbitrary positive magnitudes — can reproduce the exact signs (whereas restricting to mutually perpendicular meridians $`\pm a_A, \pm a_B`$ creates an exact rank-1 sign-product mirage at all regular times via target reflection even though every isolated member has zero axial charge).*

2. *(Arbitrary finite $`m \times n`$ sign matrices and exclusion of finite-rank bilinear sign encoding.) Fix **common** meridional directions $`a_A = e_1`$, $`a_B = e_2`$ across all trials. For any finite $`m, n \ge 1`$ and any target sign matrix $`s_{ij} \in \{-1, +1\}^{m \times n}`$, choose $`l = 2^k \ge m`$, $`m`$ orthogonal binary-character rows $`h_{i\lambda} \in \{-1, +1\}`$ ($`\sum_\lambda h_{i\lambda} h_{b\lambda} = l\delta_{ib}`$), and $`ml`$ disjoint radial shells inside $`[0, R]`$ carrying smooth bumps $`f_{b\lambda}`$ of equal radial norm $`I = \int r^2 f_{b\lambda}^2\,dr > 0`$. Setting*

```math
g_{A_i} = \sum_{b,\lambda} h_{i\lambda} f_{b\lambda}, \qquad g_{B_j} = -\sum_{b,\lambda} s_{bj} h_{b\lambda} f_{b\lambda}
```

   *gives **pointwise identical** initial energy and spatial stresses across all left and right variants (with zero $`\Pi, P, Q, H_{\mathrm{Hopf}}`$ and zero isolated axial current for all time) and exact radial overlap*

```math
\int_0^R r^2 g_{A_i}(r) g_{B_j}(r)\,dr = -l I s_{ij},
```

   *realizing $`s_{ij}`$ as the exact sign of $`Q_R(+\infty)`$ for all sufficiently small fixed $`\varepsilon \neq 0`$. Taking square nondegenerate sign matrices of arbitrary order rules out any fixed finite sum of separated products across the class; taking all $`2^m`$ sign columns of length $`m`$ rules out any fixed finite-dimensional bilinear sign encoding $`\mathrm{sign}\,\langle u(A), v(B)\rangle`$ of dimension $`< m`$ (since any nontrivial linear dependence among the left vectors would be contradicted by the column carrying the signs of its coefficients).*

3. *(Leading-order profile identifiability vs pairwise orthogonal ambiguity.) At leading order, testing a fixed $`A(r) = g_A(r) a_A`$ against all smooth radial probes $`B`$ in two independent meridional directions uniquely determines $`A`$ in $`L^2(r^2\,dr)`$; however, from pairwise transfer measurements alone without single-region readouts, simultaneous orthogonal basis rotations of radial profiles on both sides leave $`Q_R^{(2)}(+\infty)`$ invariant.*

### Tier II — Primary-JSON & Pure-Stdlib Verified Numerical Certificates (Package 333)

All numerical controls in Tables 10–14 use $`g(r) = (1 - r^2)^4`$ on $`r \le 1`$ ($`F(s) = \frac{1}{2}s(1 - s^2)^4`$), $`k = 0.6`$, and $`\sigma = 0.8`$, verified simultaneously against `packet_333/raw/data.json`, exact rational polynomial integrals, and independent pure-stdlib Gauss–Legendre quadratures (maximum pure-stdlib vs primary-JSON discrepancy across all 27 midplane/far-sphere rows and 3 cone rows: $`\le 8.020 \times 10^{-16}`$; four-meeting rectangle product strictly negative; perpendicular rank-1 determinant `0`).

*Table 10. Package 333: Two-region right-half-space leading transfer coefficients $`(Q_2, E_2, P_2)`$ across $`D \in \{6, 12, 24\}`$ and clock delay $`\tau \in \{0, 0.5, 1.5\}`$ ($`k = 0.6`$, $`\sigma = 0.8`$, $`n = 48`$ Gauss–Legendre; `packet_333/raw/data.json`, 9 rows from 27 grid runs across $`n \in \{12, 24, 48\}`$; max plane-vs-exact errors $`\le 1.037 \times 10^{-16}`$ / $`2.178 \times 10^{-16}`$ / $`1.041 \times 10^{-16}`$, max far-vs-exact errors $`\le 4.684 \times 10^{-17}`$ / $`1.857 \times 10^{-16}`$ / $`7.182 \times 10^{-16}`$, and strict sign flip of both $`Q_2`$ and $`P_2`$ between $`\tau = 0`$ and $`\tau \in \{0.5, 1.5\}`$).*

| $`D`$ | $`\tau`$ | $`Q_2`$ | $`E_2`$ | $`P_2`$ | Plane vs Far Diff |
|---:|---:|---:|---:|---:|---:|
| `6` | `0` | `-0.01320740411` | `0` | `-0.001650925514` | `7.182e-16` |
| `6` | `0.5` | `0.002795136054` | `-0.02370510414` | `0.0003493920067` | `2.151e-16` |
| `6` | `1.5` | `6.31442916e-05` | `0.0006769376694` | `7.89303645e-06` | `5.313e-18` |
| `12` | `0` | `-0.006603702057` | `0` | `-0.0004127313785` | `3.591e-16` |
| `12` | `0.5` | `0.001397568027` | `-0.01185255207` | `8.734800168e-05` | `1.058e-16` |
| `12` | `1.5` | `3.15721458e-05` | `0.0003384688347` | `1.973259112e-06` | `2.494e-18` |
| `24` | `0` | `-0.003301851028` | `0` | `-0.0001031828446` | `1.795e-16` |
| `24` | `0.5` | `0.0006987840135` | `-0.005926276036` | `2.183700042e-05` | `5.378e-17` |
| `24` | `1.5` | `1.57860729e-05` | `0.0001692344174` | `4.933147781e-07` | `1.382e-18` |

*Table 11. Package 333: Directional cone-aperture sign reversal at simultaneous release ($`\tau = 0`$, $`n_z > \eta = 1.5/D`$; `packet_333/raw/data.json`, 3 rows; exact match to shifted half-space identities $`Q_{\mathrm{cone}} = Q_{\mathrm{half}}(\tau = 1.5)`$ $`\le 3.931 \times 10^{-19}`$, $`E_{\mathrm{cone}} = E_{\mathrm{half}}(\tau = 1.5)`$ $`\le 2.386 \times 10^{-18}`$, $`P_{\mathrm{cone}} - \eta E_{\mathrm{cone}} = P_{\mathrm{half}}(\tau = 1.5)`$ $`\le 1.864 \times 10^{-20}`$, with strict sign flip $`Q_2 > 0 > Q_2(\eta = 0)`$).*

| $`D`$ | $`\eta = 1.5/D`$ | $`Q_2`$ ($`> 0`$) | $`E_2`$ | $`P_2`$ |
|---:|---:|---:|---:|---:|
| `6` | `0.25` | `6.31442916e-05` | `0.0006769376694` | `0.0001771274538` |
| `12` | `0.125` | `3.15721458e-05` | `0.0003384688347` | `4.428186345e-05` |
| `24` | `0.0625` | `1.57860729e-05` | `0.0001692344174` | `1.107046586e-05` |

*Table 12. Package 333: Finite-time causal accumulation of right-half-space charge $`Q_2(t)`$ at $`D = 6`$, $`\tau = 0`$ (zero prior to causal contact $`t \le D/2 - R = 2`$, exact plateau reached at $`t = D/2 + R = 4`$; `packet_333/raw/data.json`, 10 rows; max volume-quadrature error against exact rational integral $`\le 1.111 \times 10^{-16}`$).*

| $`t`$ | $`Q_2(t)`$ |
|---:|---:|
| `1.5` | `0` |
| `2` | `0` |
| `2.25` | `-1.063463939e-05` |
| `2.5` | `-0.0009912392033` |
| `3` | `-0.006603702057` |
| `3.5` | `-0.01221616491` |
| `3.75` | `-0.01319676947` |
| `4` | `-0.01320740411` |
| `5` | `-0.01320740411` |
| `12` | `-0.01320740411` |

*Table 13. Package 333: Pointwise nonlinear full $`\mathcal{L}_0`$ jet verification and $`O(\varepsilon^4)`$ residual scaling of axial density $`q`$ and momentum density $`S_z`$ over $`\varepsilon \in \{1, 0.5, 0.25, 0.125, 0.0625, 0.03125\}`$ (`packet_333/raw/data.json`, 6 rows; determinant error `0`, axial current error $`\le 2.082 \times 10^{-17}`$, momentum error $`\le 2.776 \times 10^{-17}`$, pressure error $`\le 1.293 \times 10^{-16}`$, clean convergence to finite quartic limits).*

| $`\varepsilon`$ | $`d`$ | $`\lvert q - q^{(2)}\rvert / \varepsilon^4`$ | $`\lvert S_z - S_z^{(2)}\rvert / \varepsilon^4`$ |
|---:|---:|---:|---:|
| `1` | `1.155301245` | `0.005276054102` | `0.0108538409` |
| `0.5` | `1.037473242` | `0.005452640671` | `0.01044485859` |
| `0.25` | `1.009290852` | `0.005505403439` | `0.01035014392` |
| `0.125` | `1.002317976` | `0.00551917965` | `0.01032688279` |
| `0.0625` | `1.0005792` | `0.005522661151` | `0.01032109278` |
| `0.03125` | `1.000144782` | `0.005523533881` | `0.01031964684` |

*Table 14. Package 333: Realized $`4 \times 16`$ full-rank arbitrary-sign binary-character partner matrix $`M_{ij} = -\frac{1}{4}\langle a_i, b_j\rangle \in \{-1, +1\}`$ enumerating all 16 sign columns of length 4 at fixed meridional axes $`a_A = e_1`$, $`a_B = e_2`$ and identical pointwise initial energy/stresses (`packet_333/raw/data.json`, 4 rows, exact orthogonality $`M M^{\mathsf{T}} = 16 I_4`$, sign and rank errors `0`).*

| Left $`i`$ | `0` | `1` | `2` | `3` | `4` | `5` | `6` | `7` | `8` | `9` | `10` | `11` | `12` | `13` | `14` | `15` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0` | `-1` | `1` | `-1` | `1` | `-1` | `1` | `-1` | `1` | `-1` | `1` | `-1` | `1` | `-1` | `1` | `-1` | `1` |
| `1` | `-1` | `-1` | `1` | `1` | `-1` | `-1` | `1` | `1` | `-1` | `-1` | `1` | `1` | `-1` | `-1` | `1` | `1` |
| `2` | `-1` | `-1` | `-1` | `-1` | `1` | `1` | `1` | `1` | `-1` | `-1` | `-1` | `-1` | `1` | `1` | `1` | `1` |
| `3` | `-1` | `-1` | `-1` | `-1` | `-1` | `-1` | `-1` | `-1` | `1` | `1` | `1` | `1` | `1` | `1` | `1` | `1` |

---

## 6. Tier III — Exclusions, Negative Controls, and Consolidated `OPEN` Ledger

Every negative control and rejected strengthening established across Packages 330–333 is enforced quantitatively in Tables 1–14 and audited by `verify_paper_lxxxviii.py`:

- **Package 330 exclusions (`packet_330/REJECTED.md`):** (i) The single-ray charge-isolating formula of a 1+1 equatorial layer does not extend unchanged to 3D finite-work perturbations (mirror pair yields identical full leading $`O(1/r)`$ linear phase transmission, Theorem 2.1); (ii) mirror-pair equality covers only $`W`$ and the leading linearized phase operator — local lab velocities, lab energy excess $`W + aQ`$, and $`\lvert Q_\pm\rvert`$ differ ($`Q_+ + Q_- = 2aE/s`$, Table 1); (iii) leading $`O(1/r)`$ linear invisibility does not imply total invisibility (two-radius $`O(1/r^2)`$ recovery, mixed derivative, and second-order even-probe readout all recover $`\mathrm{sign}\,Q`$, Tables 2–4); (iv) energy/intensity even differences do not realize the signed phase readout $`\mathcal{O}`$ (which requires synchronized signed phase); (v) vanishing initial mean velocity $`\int g = 0`$ does not imply $`Q = 0`$ ($`aE/s`$ remains, and finite $`D`$ weighting at $`c = 17/3`$ gives strictly negative readings while converging to `0`, Table 4); and (vi) the $`D^{-2}`$ response scaling in Theorem 2.2(2) is a delayed-intersection radiation-amplitude scaling, not a static two-body force.
- **Package 331 exclusions (`packet_331/REJECTED.md`):** (i) Zero total momentum $`P = 0`$ does not fix the work center $`X_w`$ (equatorial dispersing shift and pointwise-neutral meridional opposite-velocity counterexamples, Theorem 3.2, Table 5); (ii) purely equatorial ($`N_3 \equiv 0`$) internal motion cannot translate a localized relative cycle at $`P = 0`$, and rigid translating profiles are forbidden at any $`u > 0`$; (iii) on the full sphere at $`P = 0`$, speeds $`u \ge \max\lvert N_3\rvert/\sqrt{3}`$ are strictly excluded for nontrivial cycles (Theorem 3.1(2)); (iv) on a clean edge, nonzero zero-momentum cycle translation is impossible for $`a^2 \le 2/3`$, and impossible at $`Q = 0`$ for every $`0 < a < 1`$ (whereas zero lab energy excess $`E = 0`$ does not imply $`W = 0`$); and (v) the sign of a short-time shift does not determine $`\mathrm{sign}\,Q`$, nor does an anisotropic outer surface preserve raw dipole momentum without boundary specification (Table 6).
> [Line omitted in this extract.]
- **Package 333 exclusions (`packet_333/REJECTED.md`):** (i) A nonzero right-half-space axial charge sign does not require either isolated region to carry nonzero axial charge (both isolated axial currents vanish identically for all time, Theorem 5.1(1)); (ii) neither additive superposition nor scalar sign factorization $`\gamma\,a(A)b(B)`$ with a common nonzero constant $`\gamma`$ holds across the class (four-meeting negative rectangle product and $`4 \times 16`$ full-rank matrix, Table 14), even though restricted perpendicular-meridian subsets display an exact rank-1 mirage; (iii) the leading $`O(\varepsilon^2)`$ signal arises purely from overlapping free waves in the quadratic Noether current and does not constitute a nonlinear binding force or trapped core; (iv) vanishing pre-contact transfer ($`t \le D/2 - R`$, Table 12) does not predict late-time transfer, and vanishing leading coefficient does not imply exact zero; (v) half-spaces, directional cones (Table 11), and bounded volumes define inequivalent observables, and changing relative release delay $`\tau`$ flips transfer signs on the same isolated histories (Table 10); and (vi) arbitrary-rank matrix realization excludes finite-rank separated products and fixed finite-dimensional bilinear sign encodings across the full smooth class without forbidding discontinuous high-complexity encodings of the radial profiles.

*Table 15. Consolidated Tier-III `OPEN` ledger across Packages 330–333 (all 15 open dynamical and analytical problems: `packet_330/OPEN.md`, `packet_331/OPEN.md`, and `packet_333/OPEN.md` verified verbatim inside `PAPER_LXXXVIII_PRIMARY_INPUTS.zip`, and `packet_332/OPEN.md` omitted for strict zero-archive-identifier hygiene with exact source SHA-256 `4a81226ff540a122aab6f93a7455aa64b5ad13750a3a56c502c3e6b5bd0f14f0` pinned in `manifest.json` `excluded_paths`).*

| ID | Package | Archive Source | Open Problem Summary | Status |
|---|---|---|---|---|
| `OPEN-330.1` | 330 | `packet_330/OPEN.md` | First distinguishing term of linear massive-latitude scattering on the mirror pair (where massless-on-massive kinematics constrains free-mode transfer) | `OPEN` |
| `OPEN-330.2` | 330 | `packet_330/OPEN.md` | Finite-amplitude head-to-head comparison of two-radius and even-probe readouts with quantitative clock-error and missed-front remainder bounds | `OPEN` |
| `OPEN-330.3` | 330 | `packet_330/OPEN.md` | Model-independent sign criterion beyond $`\int g \neq 0`$ (covering zero-mean $`\int g = 0`$, general initial phase displacement, and nonzero latitude) | `OPEN` |
| `OPEN-330.4` | 330 | `packet_330/OPEN.md` | Two-boundary local-plus-radiating charge decomposition when an unknown non-dispersing core fraction may remain | `OPEN` |
| `OPEN-331.1` | 331 | `packet_331/OPEN.md` | Existence or obstruction of a clean-edge zero-momentum cycle in the remaining window $`a^2 > 2/3`$, $`Q = -W/a`$, $`[D_*] = (1 - 3s^2)X`$ (and slow-tail phase-edge cycles) | `OPEN` |
| `OPEN-331.2` | 331 | `packet_331/OPEN.md` | Sharpening the dual Cauchy–Schwarz speed bound using coupled $`(L, \Lambda)`$ constraints, especially near the polar limit $`\zeta \to 1`$ | `OPEN` |
| `OPEN-331.3` | 331 | `packet_331/OPEN.md` | Late-time fate and net scattering-center shift of the free 3D meridional opposite-velocity pair with simultaneous volume-moment and boundary-flux tracking | `OPEN` |
| `OPEN-332.1` | 332 | `manifest.json` (`packet_332/OPEN.md`, omitted) | High-resolution time-refined fold verification tracking full $`\Pi`$, meridional derivatives, $`q_{p\times n}`$, both speeds, and physical boundary flux to distinguish branches | `OPEN` |
| `OPEN-332.2` | 332 | `manifest.json` (`packet_332/OPEN.md`, omitted) | Small non-axisymmetric perturbation tests measuring the single-loop splitting interval and its dependence on azimuth and colour resolution | `OPEN` |
| `OPEN-332.3` | 332 | `manifest.json` (`packet_332/OPEN.md`, omitted) | Separating persistent moving-volume $`Q`$ excess from background subtraction, lateral boundary flux, and transient colour compression after loop separation | `OPEN` |
| `OPEN-332.4` | 332 | `manifest.json` (`packet_332/OPEN.md`, omitted) | Degenerate higher-order critical folds and superimposed multi-event colour projections beyond nondegenerate Hessians | `OPEN` |
| `OPEN-333.1` | 333 | `packet_333/OPEN.md` | First nonzero quartic $`O(\varepsilon^4)`$ mixed transfer on non-parallel meridians with vanishing quadratic overlap $`C(\tau) = C'(\tau) = 0`$ (disjoint radial shells) | `OPEN` |
| `OPEN-333.2` | 333 | `packet_333/OPEN.md` | Remainder estimates uniform in separation $`D \to \infty`$ relative to leading $`1/D`$ and $`1/D^2`$ coefficients at fixed small amplitude | `OPEN` |
| `OPEN-333.3` | 333 | `packet_333/OPEN.md` | Two-region relative transfer over a nonzero rotating background and on genuinely energy-retaining localized cores without quiet-background rotational freedom | `OPEN` |
| `OPEN-333.4` | 333 | `packet_333/OPEN.md` | Achievable sign-matrix complexity bounds under simultaneous frequency-band, smoothness-cost, and connected-component constraints | `OPEN` |

---
