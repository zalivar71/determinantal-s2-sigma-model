# Study LXXXVII

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. Local notation, section and equation numbers belong to this study. Verify the action and the exterior in each argument. The common starting point is [A–C](../base/CORE.md). References to original tables and computations describe the source edition. A missing line is marked below.

## 1. Action, Field Kinematics, Symbol Conventions, and Verification Architecture

All continuum theorems and numerical controls in this monograph refer strictly to the unmodified, potential-free determinantal $`S^2`$ sigma-model action on four-dimensional Minkowski spacetime $`\mathbb{R}^{1,3}`$ (flat metric $`\eta = \mathrm{diag}(-1, 1, 1, 1)`$, $`c = 1`$) at its pure root branch $`\alpha = 0`$:

```math
\mathcal{L}_0(N, \partial N) = 1 - \sqrt{D}, \qquad g_{\mu\nu} = \eta_{\mu\nu} + \partial_\mu N \cdot \partial_\nu N, \qquad D = d^2 = -\det(g) = \det(G)\bigl(1 - N_t^{\mathsf{T}} G^{-1} N_t\bigr) > 0,
```

where $`N : \mathbb{R}^{1,3} \to S^2 \subset \mathbb{R}^3`$ is a smooth unit-vector field ($`\lvert N\rvert = 1`$), $`L_i = \partial_i N`$, $`G = I + \sum_i L_i L_i^{\mathsf{T}}`$ on $`T_N S^2`$, $`d = \sqrt{D} > 0`$, and $`\Lambda = d(G - N_t N_t^{\mathsf{T}})^{-1}`$. Every finite canonical momentum $`\Pi \in T_N S^2`$ maps smoothly into the strictly hyperbolic domain $`D > 0`$, with exact Legendre relations, Euler–Lagrange equation, and local conservation laws:

```math
\Pi = \Lambda N_t = \rho G^{-1} N_t, \qquad \rho = \frac{\det G}{d} = \sqrt{\det G + \Pi^{\mathsf{T}} G \Pi} = d + \Pi \cdot N_t, \qquad \mathcal{L}_{N_i} = -\Lambda L_i,
```

```math
\partial_\mu\bigl(\mathcal{L}_{N_\mu}\bigr) \perp T_N S^2, \qquad K = e_3 \times N, \qquad q = K \cdot \Pi, \qquad j_i = -L_i^{\mathsf{T}} \Lambda K, \qquad S_i = -\Pi \cdot L_i.
```

Throughout Sections 2–5, all dynamics are studied over the uniform equatorial rotating background ($`0 < a < 1`$, $`s = \sqrt{1 - a^2}`$, $`q_b = a/s`$, $`N_{\mathrm{bg}} = R_3(at)e_1`$, $`\Pi_{\mathrm{bg}} = q_b R_3(at)e_2`$). Passing to the co-rotating target frame $`m = R_3(-at)N`$, $`\pi = R_3(-at)\Pi`$ and choosing any smooth extension $`f : S^2 \to \mathbb{R}`$ of the relative far-field longitude away from the poles gives the background-subtracted work density $`w = \rho - s - aq \ge 0`$, work flux $`F_i = S_i - a j_i`$, subtracted momentum density $`p_i = S_i + q_b \partial_i f = -\pi \cdot \partial_i m + q_b \partial_i f`$, and symmetric subtracted stress tensor $`B_{ji} = L_j^{\mathsf{T}}\Lambda L_i + (s - d - q_b f_t)\delta_{ji}`$ obeying exact local continuity:

```math
\partial_t(q - q_b) + \partial_i j_i = 0, \qquad \partial_t w + \partial_i F_i = 0, \qquad \partial_t p_i + \partial_j B_{ji} = 0.
```

Linearizing around the uniform equatorial rotor ($`m = (\sqrt{1 - Z^2}\cos f, \sqrt{1 - Z^2}\sin f, Z)`$) decouples the second variation into two canonical free wave fields — massless phase $`(\mu = 0, c_0 = s^{-3}, y = f, \pi_y = s^{-3} f_t)`$ and massive latitude $`(\mu = a, c_a = s^{-1}, y = Z, \pi_y = s^{-1} Z_t)`$:

```math
(\partial_t^2 - s^2\Delta + \mu^2)y = 0, \qquad e_\mu = \frac{c_\mu}{2}\bigl(\lvert y_t\rvert^2 + s^2\lvert\nabla y\rvert^2 + \mu^2\lvert y\rvert^2\bigr), \qquad E_\mu = \int e_\mu\,d^3x.
```

To prevent symbol collisions across Sections 1–6, section-local notations are explicitly disambiguated:
- **Global:** $`D = d^2 = -\det g > 0`$, $`G = I + L L^{\mathsf{T}}`$, $`\Lambda`$, $`\Pi`$, $`\rho`$, $`S_i`$, $`K = e_3 \times N`$, $`q = K \cdot \Pi`$, $`j_i`$, rotor speed $`0 < a < 1`$, $`s = \sqrt{1 - a^2}`$, $`q_b = a/s`$, rotating-frame state $`(m, \pi)`$, excess work $`w = \rho - s - aq`$, subtracted momentum $`p_i`$, stress $`B_{ji}`$, spatial angular momentum $`\mathbf{M} = \int x \times S`$, canonical symplectic form $`\Omega(h, k) = \int(\delta_h m \cdot \delta_k \pi - \delta_k m \cdot \delta_h \pi)`$, and Hopf invariant $`H_{\mathrm{Hopf}}`$.
- **Section 2 (Package 326):** subsonic observation speed $`\lvert v\rvert < s`$, acoustic Lorentz factor $`\gamma = (1 - v^2/s^2)^{-1/2}`$, helical azimuthal frequency $`b = m\omega \neq 0`$, transformed frequency $`\nu = \gamma b`$, mass gap threshold $`\nu_0 = \mu/\gamma`$, spherical degree $`\ell \ge \lvert m\rvert`$, filter center $`c \in [0, b]`$, gap margin $`h = \nu_0 - c`$, Bessel filter measure $`dM_h(t)`$ of mass $`B = \cosh(h\tau)`$; exterior-algebra Dirac matrices $`A_i = e_i\wedge + \iota_{e_i}`$, skew mass generator $`J`$ ($`J 1 = e_4`$, $`J e_4 = -1`$), window masks $`0 \le M, N \le 1`$, overlap cap $`C`$ and half-turn parity cap $`C_\pi`$, kernel variables $`w = \lvert x - y\rvert/(sT)`$, $`Y = w^2`$, $`u = aT\sqrt{1 - Y}`$; exact 18-component nonlinear work vector $`X = (X_0, X_a, X_*)`$ with denominator $`d_{\mathrm{work}} = \sqrt{\rho + s + aq}`$, free-reference residual $`\mathcal{R} = \partial_t X - \mathcal{D}X`$.
- **Section 3 (Package 327):** relative cycle $`X(t + T) = X(t)`$ in co-moving coordinates $`y = x - vt`$ ($`0 < u = \lvert v\rvert < s`$, $`\omega = 2\pi/T`$), generators $`Z_i = -\partial_i X`$, $`Z_4 = X_t/\omega`$, input functionals $`D_i(k) = \delta P_i`$, $`D_4(k) = (\delta W - v \cdot \delta P)/\omega`$, return operator $`U`$, drift average $`A_n k = \frac{2}{T n(n+1)}\sum_{j=1}^n U^j k`$, rotational tangent $`Y_b = -(b \times y)\cdot\nabla X(0)`$, cycle action $`\mathcal{I}`$, $`4\times 4`$ Hessian $`H = \partial(v, \omega)/\partial(P, \mathcal{I})`$, reciprocity meter $`C_n(l, k) = \Omega(A_n k, l)`$, probe matrix $`G`$; non-periodic marker $`X(t)`$, moving mask $`\chi(t, x)`$, window momentum $`P_\chi`$, window angular momentum $`\ell_\chi`$, flux density $`g_i = \chi_t p_i + \partial_j\chi\,B_{ji}`$, spin-offset axis $`x = b + \lambda P`$; far-slice direction $`b`$ and analytic momentum gain $`g = \frac{1}{3}\lVert\nabla f\rVert_2^2`$; thin-ring radius $`R`$ and Gaussian aperture width $`b`$.
- **Section 4 (Package 328):** free-wave Fourier dispersion $`\lambda_\mu(k) = \sqrt{s^2\lvert k\rvert^2 + \mu^2}`$, co-moving frequency $`\nu = \lambda_\mu - v\cdot k > 0`$, complex canonical amplitude $`b_\mu(k)`$, work $`E(b)`$, momentum $`p(b)`$, co-moving work $`K_v(b) = \int\nu\lvert b\rvert^2`$, linear scattering map $`c = \mathcal{S}b`$, second-order core transfers $`(D, A, R)`$, band index $`m = \lfloor\nu/\omega\rfloor`$, fractional remainder $`r = \nu - m\omega`$, complex-linear/antilinear split $`(u, w)`$, two-quadrature mean $`\overline{R}`$, massive threshold $`\nu_* = a\sqrt{1 - \lvert v\rvert^2/s^2}`$; conserved linearized symplectic current $`J^\mu(h, k)`$; canonical scattering map $`\mathscr{F}`$ and second-order core displacement $`f_b(x)`$.
- **Section 5 (Package 329):** equatorial traveling layer $`\Phi = at + f(u)`$, $`u = z - \sigma s t`$ ($`\sigma = \pm 1`$), slope $`p = f'(u)`$, winding $`J = f(+\infty) - f(-\infty)`$, per-area budgets $`(W, Q, A = W + aQ, B = \sigma a J)`$, probe frequency $`\Omega = \lambda_\mu - \sigma s k_z > 0`$, transverse wavenumber $`\kappa = \lvert\boldsymbol{\kappa}\rvert`$, transmission phase $`\delta_\mu`$, ray slope parameter $`b = \kappa^2/\Omega^2`$, directional delay $`D_b = A - bB`$, spacetime packet shifts $`(T, Z_0)`$; head-on timelike minimal-surface parameters $`(r, l)`$ and unit tangents $`(c_\sigma, d_\sigma)`$; period-free two-input clock shift $`B = E_\tau b`$, output mismatch $`e = C - E_\tau c`$, symplectic deficit $`M = \frac{1}{2}[\Omega(B, b) - \Omega(C, c)]`$, and nonnegative penalty $`L_\tau(b) = \int[\nu - \sin(\nu\tau)/\tau]\lvert b\rvert^2`$.

Three epistemic tiers are strictly separated throughout this monograph:
- **Tier I (Exact Continuum Theorems, Theorems 2.1–5.2):** Every finite-window residence scaling law, positive-measure filter bound, Huygens separation inequality, two-window propagator/parity bound, 18-component nonlinear work embedding, rotational transverse inertia theorem, rank-deficiency obstruction, non-periodic momentum-moment balance, far-slice/aperture counterexample, two-quadrature band-transfer law, symplectic-current balance, canonical scattering-shift identity, finite-amplitude traveling-layer charge-isolating angle, exact nonlinear collision shift, and period-free aging-clock identity is derived self-containedly inside unmodified $`\mathcal{L}_0`$ with complete hypotheses and explicit limit orders.
> [Line omitted in this extract.]
- **Tier III (Exclusions, Negative Controls, and `OPEN` Ledger, Section 6 & Table 14):** Every rejected strengthening, negative control (including reversed-orientation Clifford generator defect, rank-deficient $`H_2 = H + hh^{\mathsf{T}}`$, slow-mode $`\phi = 0.001`$ non-convergence, thin-ring sign flip at $`R > b`$, single-phase Bogoliubov reversal $`R(b) = -3 < 0 < +0.75 = R(ib)`$, reciprocity without linearity, matched $`A`$ opposite $`Q`$ profiles P1 vs P5, and closed-space opposite transfer signs $`-2.238288 < 0 < +0.351252`$), and all `16` open items across `packet_326..329/OPEN.md` are recorded transparently in Section 6 and Table 14.

---

<a id="p326"></a>
## 2. Finite-Window Wave-Residence Costs, Two-Window Overlap Bounds, and Exact Nonlinear Work Embedding (Package 326)

### Tier I — Exact Continuum Results

**Theorem 2.1 (Finite-Window Free-Wave Imitation Cost, Positive Filter-Measure Bound, Causal Front Separation, and Far-Data Indistinguishability):**
*Work over the uniform equatorial rotor ($`0 < a < 1`$, $`s = \sqrt{1 - a^2}`$) in the unmodified $`\mathcal{L}_0`$ model.*

1. *(Sharp finite-time imitation cost and dispersing counterexample.) Let $`y`$ solve the linearized rotor equation $`(\partial_t^2 - s^2\Delta + \mu^2)y = 0`$ ($`\mu \in \{0, a\}`$, $`c_0 = s^{-3}`$, $`c_a = s^{-1}`$) with finite work $`E_\mu = \int e_\mu\,d^3x`$. Suppose that inside the open subsonic moving cylinder $`r^2 + (z - vt)^2 < R^2`$, $`\lvert t\rvert < \tau`$ ($`\lvert v\rvert < s`$), a single nonzero azimuthal component $`y_m`$ ($`m \neq 0`$) coincides identically with a rotating helical profile $`y_m = e^{im\varphi - ibt}Y(r, z - vt)`$ ($`b = m\omega \neq 0`$). Introducing the acoustic Lorentz transform $`\gamma = (1 - v^2/s^2)^{-1/2}`$, $`z' = \gamma(z - vt)`$, $`t' = \gamma(t - vz/s^2)`$, $`\nu = \gamma b`$, $`\nu_0 = \mu/\gamma = \mu\sqrt{1 - v^2/s^2}`$, the wave equation is invariant, total works satisfy $`E'/A \le E \le A E'`$ with $`A = \gamma(1 + \lvert v\rvert/s)`$ (by integrating the conserved energy-momentum density on the tilted plane and applying $`\lvert P_z\rvert \le E/s`$), and the observed cylinder contains $`\varrho = \lvert x'\rvert < R`$, $`\lvert t'\rvert < T_- = \tau/\gamma - \lvert v\rvert R/s^2`$ (whenever $`T_- > 0`$) and is contained in $`\varrho < \gamma R`$, $`\lvert t'\rvert < T_+ = \tau/\gamma + \lvert v\rvert\gamma R/s^2`$. Expanding in normalized spherical harmonics $`\mathcal{Y}_{\ell m}`$ ($`\ell \ge \lvert m\rvert`$) and setting $`w = \varrho(\partial_{t'} + i\nu)u_\ell`$, the radial hyperbolic equation*

```math
\partial_\varrho^2 w - s^{-2}\partial_{t'}^2 w = \left(\frac{\mu^2}{s^2} + \frac{\ell(\ell + 1)}{\varrho^2}\right)w
```

   *has bounded potential on $`\varrho \ge R/2`$ and zero Cauchy data on $`\varrho = R/2`$, $`\lvert t'\rvert < T_-`$. Integrating the positive energy $`\lvert w_\varrho\rvert^2 + s^{-2}\lvert w_{t'}\rvert^2 + \lvert w\rvert^2`$ on the shrinking interval $`(\varrho - R/2)/s`$ propagates $`w = 0`$ without assuming analyticity all the way to $`B_- = R/2 + s T_-`$ at $`t' = 0`$, forcing $`u_\ell = e^{-i\nu t'}h_\ell(\varrho)`$ where $`h_\ell`$ solves the regular spherical Bessel/modified-Bessel ODE $`h_\ell'' + 2 h_\ell'/\varrho + [(\nu^2 - \mu^2)/s^2 - \ell(\ell+1)/\varrho^2]h_\ell = 0`$. Consequently,*

```math
E \ge \frac{c_\mu}{2A}\sum_\ell\int_0^{B_-}\!\left[(\nu^2 + \mu^2)\lvert h_\ell\rvert^2 + s^2\lvert h_\ell'\rvert^2 + \frac{s^2\ell(\ell+1)}{\varrho^2}\lvert h_\ell\rvert^2\right]\varrho^2\,d\varrho,
```

   *and for any fixed nonzero regular degree $`\ell`$ at fixed inner normalization, the optimal free-wave imitation cost scales sharply as $`\tau \to \infty`$ according to*

```math
\inf E(\tau) \asymp \begin{cases} \exp\bigl(2\tau\sqrt{\nu_0^2 - b^2}\bigr), & 0 < \lvert b\rvert < \nu_0,\\ \tau^{2\ell+3}, & \lvert b\rvert = \nu_0 > 0,\\ \tau, & \lvert b\rvert > \nu_0, \end{cases}
```

   *(in particular $`\tau^5`$ at threshold for $`\ell = 1`$, where $`h_1(\varrho) = \varrho`$ yields exact radial integral $`s^2 R^3 + \frac{2}{5}\nu^2 R^5`$). Smoothly truncating the exact radial mode on a fixed-width collar outside $`B_+ = \gamma R + s T_+`$ produces compactly supported finite-energy free initial data matching the helical target identically throughout the observed cylinder (attaining all three scaling orders) while dispersing to zero in any fixed co-moving ball as $`t' \to \infty`$, proving that a single exact finite-window return cannot certify a bound carrier without a global budget bound.*

2. *(Positive-measure robust filter criterion and nonlinear latitude-source bound.) Write the free energy state as $`X = \sqrt{c_\mu/2}(y_t, s\nabla y, \mu y)`$ ($`\lVert X\rVert_2^2 = E`$), $`X_v(t, x) = X(t, x + v t e_z)`$, and fix $`0 \le c \le b < \nu_0`$ with $`h = \nu_0 - c > 0`$. The positive measure on $`[-\tau, \tau]`$*

```math
dM_h(t) = \frac{\delta_{ -\tau } + \delta_\tau}{2} + \frac{\tau h\,I_1\bigl(h\sqrt{\tau^2 - t^2}\bigr)}{2\sqrt{\tau^2 - t^2}}\,dt, \qquad \int_{ -\tau }^\tau e^{-i\lambda t}\,dM_h(t) = \cos\bigl(\tau\sqrt{\lambda^2 - h^2}\bigr),
```

   *(with $`\cos(i x) = \cosh x`$ for $`\lvert\lambda\rvert < h`$, total mass $`B = \cosh(h\tau)`$, and exact variance $`\int t^2\,dM_h/B = \tau\tanh(h\tau)/h`$) satisfies $`\lvert\widehat{M}_h(\lambda_\pm)\rvert \le 1`$ on both free frequency branches $`\lambda_\pm = \pm\sqrt{\mu^2 + s^2\lvert k\rvert^2} - v k_z`$ (which obey $`\lvert\lambda_\pm\rvert \ge \nu_0`$ and are orthogonal in the complexified Euclidean inner product of $`X`$). Hence for every spatial mask $`0 \le \chi \le 1`$ and azimuthal projection $`P_m`$, $`F_c = \sqrt{\chi} P_m \int e^{ict} X_v(t)\,dM_h(t)`$ obeys $`\lVert F_c\rVert_2 \le \sqrt{E}`$ for **every** free solution of any shape. Whenever $`\sqrt{\chi} P_m X_v(t) = e^{-ibt} X_0 + \delta X(t)`$ with $`\lVert\delta X(t)\rVert_2 \le \varepsilon\lVert X_0\rVert_2`$ (or weighted average error $`\le \varepsilon`$),*

```math
\frac{E}{\lVert X_0\rVert_2^2} \ge \left(\cosh\!\left[\tau\sqrt{(\nu_0 - b)(\nu_0 + b - 2c)}\right] - \varepsilon\cosh\bigl[(\nu_0 - c)\tau\bigr]\right)_+^2,
```

   *yielding at $`c = b`$ ($`0 \le \varepsilon < 1`$) the hard duration ceiling $`2\tau \le \frac{2}{\nu_0 - b}\mathrm{arcosh}(\sqrt{K}/(1 - \varepsilon))`$ for any normalized budget cap $`K`$. For the full nonlinear latitude $`y = N_3`$ with free-operator residual $`S = (\partial_t^2 - s^2\Delta + a^2)y`$ and any global linear extension energy $`E_{\mathrm{ext}}`$ of the mid-slice data from $`B(0, R + (s + \lvert v\rvert)\tau)`$, Duhamel's formula and finite speed $`s`$ of the linear comparison operator yield*

```math
\bigl(\lVert F_c\rVert_2 - \sqrt{E_{\mathrm{ext}}}\bigr)_+ \le \sqrt{\frac{c_a}{2}}\int_{ -\tau }^\tau M_h\bigl\{t : t\lambda \ge 0,\ \lvert t\rvert \ge \lvert\lambda\rvert\bigr\}\,\lVert S(\lambda)\rVert_{L^2(D_*(\lambda))}\,d\lambda,
```

   *where $`D_*(\lambda) = \bigcup_{t\lambda \ge 0,\ \lvert\lambda\rvert \le \lvert t\rvert \le \tau}\{\lvert x - vt e_z\rvert < R + s\lvert t - \lambda\rvert\}`$, without assuming nonlinear propagation speed $`\le s`$ (note also that discrete-time quadrature introduces aliasing errors unless $`\sup\lVert\partial_t(e^{ict}\sqrt{\chi} P_m X_v)\rVert`$ is bounded between frames).*

3. *(Causal massless front separation and full $`\mathcal{L}_0`$ far-data indistinguishability.) On the exterior algebra of $`\mathbb{R}^3`$, constant symmetric matrices $`A_i = e_i\wedge + \iota_{e_i}`$ satisfy $`A_i A_j + A_j A_i = 2\delta_{ij}`$, so $`\mathcal{A} = \sum_i A_i\partial_i`$ satisfies $`\mathcal{A}^2 = \Delta`$ and $`X_t = s\mathcal{A}X`$ is exact on the massless phase state $`X = \sqrt{c_0/2}(y_t, s\nabla y)`$. Its unitary propagator $`U(t) = \exp(ts\mathcal{A}) = \partial_t G + s\mathcal{A}G`$ is supported strictly on the sphere $`\lvert x\rvert = s\lvert t\rvert`$ ($`t \neq 0`$). Thus whenever moving balls $`B_j = \{\lvert x - X_j\rvert < R_j\}`$ at times $`t_j`$ satisfy $`s\lvert t_j - t_i\rvert > \lvert X_j - X_i\rvert + R_i + R_j`$ for all $`i \neq j`$, the orthogonal projectors $`U(-t_j)\mathbf{1}_{B_j} U(t_j)`$ have pairwise orthogonal ranges, proving*

```math
\sum_j\int_{B_j} e_0(t_j)\,d^3x \le E_0, \qquad \int_{\mathbb{R}} dt\int_{\lvert x - vt e_z\rvert < R} e_0\,d^3x \le \frac{2R}{s - \lvert v\rvert}E_0,
```

   *together with the two-ball nonlinear phase-source bound $`(\sqrt{E_2} - \sqrt{E_{\mathrm{ext},1} - E_1})_+ \le \sqrt{c_0/2}\int_{t_1}^{t_2}\lVert S_0(t)\rVert_{L^2(\lvert x - X_2\rvert < R_2 + s(t_2 - t))}\,dt`$ ($`S_0 = (\partial_t^2 - s^2\Delta)y`$). Conversely, in full nonlinear $`\mathcal{L}_0`$, because $`g(V, V) = \eta(V, V) + \lvert\partial_V N\rvert^2`$, every causal vector of $`g`$ lies inside the unit Minkowski cone. Placing two identical small compact radial equatorial velocity perturbations on the initial slice at mirror points $`\pm d`$ outside all backward unit cones of the recording interval (at $`\lvert d\rvert = sT`$ in preparation 1, and beyond $`sT`$ plus support radius in preparation 2) yields smooth full $`\mathcal{L}_0`$ histories with identical recording-window fields, identical conserved budgets $`(E, Q, \mathbf{P}, \mathbf{M}, H_{\mathrm{Hopf}})`$, and identical first energy moments, yet strictly different late detector signals at $`t = T`$ — proving that late exterior feeding cannot be ruled out from an early finite-window record alone.*

**Theorem 2.2 (Two-Window Propagator Overlap, Half-Turn Parity Sharpening, and Exact 18-Component Nonlinear Work Embedding):**
*Under the setting of Theorem 2.1:*

1. *(Two-window angle bound and massive interior propagator.) For any normalized linear state ($`\lVert X\rVert_2 = 1`$), spatial masks $`0 \le M, N \le 1`$ at times $`0`$ and $`T > 0`$, and work fractions $`p = \langle X, M X\rangle > 0`$, $`q = \langle U(T)X, N U(T)X\rangle > 0`$, Cauchy–Schwarz on $`M X/\sqrt{p}`$ and $`U^* N U X/\sqrt{q}`$ yields*

```math
\sqrt{pq} - \sqrt{(1 - p)(1 - q)} \le \lVert\sqrt{N}\,U(T)\sqrt{M}\rVert
```

   *(with shell refinement $`\sum_{ij} C_{ij}\sqrt{p_i q_j/(pq)}`$ for $`M = \sum M_i`$, $`N = \sum N_j`$, and mandatory total energy $`E \ge (A + B - 2C\sqrt{AB})/(1 - C^2)`$ whenever $`C < \sqrt{\min(A, B)/\max(A, B)}`$). Adjoining a formal fourth unit vector $`e_4`$ and skew operator $`J`$ satisfying $`J^2 = -I`$, $`J A_i = -A_i J`$, and exact orientation $`J 1 = e_4`$, $`J e_4 = -1`$ embeds both linear polarizations ($`\mu \in \{0, a\}`$) isometrically as $`\sqrt{c_\mu/2}(y_t + s\,d_x y + \mu y\,e_4)`$ with skew-adjoint generator $`\mathcal{D} = s\sum_i A_i\partial_i + \mu J`$ obeying $`\mathcal{D}^2 = s^2\Delta - \mu^2`$ and $`\partial_t X = \mathcal{D} X`$ on all 16 exterior-algebra components (whereas reversing $`J \mapsto -J`$ violates the massive equation on unit-amplitude plane waves by $`2\mu^2 \ge \mu^2`$). Whenever $`\lvert x - y\rvert < sT`$ throughout $`\mathrm{supp}\,M \times \mathrm{supp}\,N`$, the massless phase kernel vanishes identically while the interior massive kernel ($`w = \lvert x - y\rvert/(sT)`$, $`Y = w^2`$, $`u = aT\sqrt{1 - Y} \ge u_* > 1`$) is $`(\partial_T + \mathcal{D})G`$ with $`G = -\frac{a^2}{4\pi s^3}\frac{J_1(u)}{u}`$. By Sonin's monotone energy $`f'^2 + (1 - \frac{3}{4u^2})f^2 \le \frac{2}{\pi}`$ for $`f = \sqrt{u}\,J_1(u)`$ and $`\sqrt{u}\,J_2(u) = \frac{3f}{2u} - f'`$,*

```math
\lVert U(T, x - y)\rVert_{\mathrm{op}} \le F_*\left(\frac{a}{2\pi s^2 T}\right)^{3/2}(1 + \sqrt{Y})(1 - Y)^{-5/4}, \qquad F_* = \frac{1 + 3/(2u_*)}{\sqrt{1 - 3/(4u_*^2)}},
```

   *yielding a grid-free two-moment upper bound $`C`$ via third-derivative convexity ($`G''' \ge 0`$) for polynomial radial masks.*

2. *(Half-turn latitude parity sharpening.) If the massive latitude field is odd under spatial half-turn ($`y(r, \phi + \pi, z) = -y(r, \phi, z)`$ and likewise for $`y_t`$) in two coaxial, spherically radial masks $`M, N`$ (i.e., each mask depends solely on the Euclidean radius from its own center, with second radial moments $`r_2, l_2`$ relative to those centers), projecting onto physical degrees $`0 \oplus 1`$ splits the state into half-turn-odd components $`O = (y_t, s y_z, a y)`$ and half-turn-even components $`E = (s y_x, s y_y)`$. Defining normalized kernel amplitudes $`(f, g) = \sqrt{\pi u/2}\,(J_1(u), J_2(u))/F_*`$, replacing the $`OO`$ block by its azimuthal half-turn half-difference ($`c = x_\perp \cdot y_\perp`$, where spherical radiality gives $`\mathbb{E}[c^2] = \frac{2}{9}r_2 l_2`$ and exact spherical weights $`\frac{1}{5}, \frac{3}{4}, \frac{13}{25}`$) to obtain the odd-odd block bound $`C_O`$, integrating $`2g^2 = f^2 + g^2 - (fg)'_u`$ by parts in $`EE`$ to obtain the even-even bound $`C_E`$, and denoting the cross-block ($`OE`$/$`EO`$) bound by $`C_X`$ yields the tightened $`2 \times 2`$ symmetric block bound on the inner-product pairing of physical states in degrees $`0 \oplus 1`$ (not the full operator norm on auxiliary forms):*

```math
C_\pi = \frac{C_O + C_E + \sqrt{(C_O - C_E)^2 + 4 C_X^2}}{2},
```

   *which remains stable under foreign-parity energy fraction $`\le \delta`$ in each window via $`C_\pi + (C - C_\pi)\delta`$ whenever $`C_\pi < C`$ (with all massless phase energy conservatively absorbed into the permitted sector).*

3. *(Exact 18-component nonlinear work embedding and free-reference cone-defect bound.) On any smooth nonlinear $`\mathcal{L}_0`$ Cauchy slice in the rotor frame ($`n = R_3(-at)N`$, $`\pi = R_3(-at)\Pi`$, $`L = n \times \pi`$, $`q = L_3`$, $`S_i = -\pi \cdot \partial_i n`$, $`B_{ij} = n \cdot (\partial_i n \times \partial_j n)`$), the identity $`\rho^2 = 1 + \sum_i\lvert\partial_i n\rvert^2 + \sum_{i<j} B_{ij}^2 + \lvert\pi\rvert^2 + \lvert S\rvert^2`$ and strictly positive denominator $`d_{\mathrm{work}} = \sqrt{\rho + s + aq} > 0`$ (even when $`q < 0`$, since $`\rho \ge \lvert\pi\rvert`$) decompose the full nonlinear excess work density $`w = \rho - s - aq`$ globally without longitude charts or polar singularities into 18 real components:*

```math
X_0 = \frac{(s q - a,\ s\nabla n_2 - a S)}{d_{\mathrm{work}}}, \qquad X_a = \frac{(-L_2,\ \nabla n_3,\ -L_1)}{d_{\mathrm{work}}}, \qquad X_* = \frac{(\nabla n_1,\ a\nabla n_2 + s S,\ (B_{ij})_{i<j})}{d_{\mathrm{work}}},
```

```math
\lvert X_0\rvert^2 + \lvert X_a\rvert^2 + \lvert X_*\rvert^2 = w.
```

   *Near the uniform rotor ($`n = e_1 + (0, \theta, y) + O(2)`$), $`X_0`$ and $`X_a`$ coincide identically at first order with the linear massless and massive energy states, while $`X_* = O(2)`$. Embedding $`X_0, X_a`$ into the $`\mu = 0, a`$ Clifford slots and each of the 9 entries of $`X_*`$ into an auxiliary $`\mu = 0`$ scalar slot defines the free-reference residual $`\mathcal{R} = \partial_t X - \mathcal{D}X`$ (vanishing at first order near the rotor). For any smooth nonlinear history with initial work $`W = \int w(0) > 0`$, window fractions $`p = \int M w(0)/W`$, $`q_* = \int N w(T)/W`$, and valid two-frame overlap cap $`C < \sqrt{p}`$, Duhamel's formula and Cauchy–Schwarz yield the exact nonlinear cone-defect bound*

```math
\int_0^T\lVert\mathcal{R}(t)\rVert_{L^2(\mathcal{B}_t)}\,dt \ge \lVert\sqrt{N}[X(T) - U(T)X(0)]\rVert_2 \ge \sqrt{W}\left[\sqrt{q_*} - C\sqrt{p} - \sqrt{(1 - p)(1 - C^2)}\right]_+,
```

   *where $`\mathcal{B}_t = \{x : \mathrm{dist}(x, \mathrm{supp}\,N) \le s(T - t)\}`$, requiring no periodicity, no longitude lift, and no assumption that nonlinear speeds are bounded by $`s`$ (a strictly positive lower bound establishes nonzero non-free evolution inside the backward comparison cone, without by itself localizing where along $`[0, T]`$ the departure occurred or proving eternal persistence).*

### Tier II — Primary-JSON & Pure-Stdlib Verified Numerical Certificates (Package 326)

*Table 1. Package 326: Radial $`\ell = 1`$ free-wave imitation cost across sub-threshold ($`\mu = a = 0.25,\ \nu = \gamma b \approx 0.2407001623 < \mu`$), exact threshold ($`\mu = \nu = 0.25`$, $`R^5`$ scaling), above-threshold ($`\mu = 0.25,\ \nu = 0.34`$), and massless phase ($`\mu = 0,\ \nu = \gamma b`$) branches (`packet_326/raw/controls.json`, 20 rows; $`v = 0.322`$, $`b = 0.227`$, $`s = \sqrt{15}/4`$, max quadrature gap $`\le 7.276 \times 10^{-13}`$, max boundary-identity error $`\le 6.182 \times 10^{-13}`$, max threshold $`R^5`$ error $`\le 1.114 \times 10^{-15}`$).*

| Branch | $`\mu`$ | $`\nu`$ | $`R`$ | $`Q_{96}`$ | $`Q_{192}`$ | Boundary Identity | Rel. Quad. Gap | Rel. Bnd. Err |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Sub-threshold | `0.25` | `0.2407001623` | `20` | `112692.6851` | `112692.6851` | `112692.6851` | `5.708e-14` | `4.894e-14` |
| Sub-threshold | `0.25` | `0.2407001623` | `40` | `7492349.317` | `7492349.317` | `7492349.317` | `8.490e-14` | `7.210e-14` |
| Sub-threshold | `0.25` | `0.2407001623` | `80` | `3821325802` | `3821325802` | `3821325802` | `1.642e-13` | `1.380e-13` |
| Sub-threshold | `0.25` | `0.2407001623` | `160` | `3.449666429e+14` | `3.449666429e+14` | `3.449666429e+14` | `3.468e-13` | `2.971e-13` |
| Sub-threshold | `0.25` | `0.2407001623` | `320` | `1.904564513e+24` | `1.904564513e+24` | `1.904564513e+24` | `7.275e-13` | `6.182e-13` |
| Threshold | `0.25` | `0.25` | `20` | `87500` | `87500` | `87500` | `4.823e-14` | `4.075e-14` |
| Threshold | `0.25` | `0.25` | `40` | `2620000` | `2620000` | `2620000` | `5.030e-14` | `4.248e-14` |
| Threshold | `0.25` | `0.25` | `80` | `82400000` | `82400000` | `82400000` | `5.082e-14` | `4.304e-14` |
| Threshold | `0.25` | `0.25` | `160` | `2625280000` | `2625280000` | `2625280000` | `5.122e-14` | `4.323e-14` |
| Threshold | `0.25` | `0.25` | `320` | `8.39168e+10` | `8.39168e+10` | `8.39168e+10` | `5.128e-14` | `4.328e-14` |
| Above-threshold | `0.25` | `0.34` | `20` | `5993.716037` | `5993.716037` | `5993.716037` | `2.610e-14` | `2.185e-14` |
| Above-threshold | `0.25` | `0.34` | `40` | `12911.98377` | `12911.98377` | `12911.98377` | `7.748e-15` | `6.339e-15` |
| Above-threshold | `0.25` | `0.34` | `80` | `26014.8297` | `26014.8297` | `26014.8297` | `9.369e-15` | `7.691e-15` |
| Above-threshold | `0.25` | `0.34` | `160` | `52107.01927` | `52107.01927` | `52107.01927` | `1.033e-14` | `8.797e-15` |
| Above-threshold | `0.25` | `0.34` | `320` | `104124.0148` | `104124.0148` | `104124.0148` | `1.831e-14` | `1.481e-14` |
| Massless | `0` | `0.2407001623` | `20` | `2582.500785` | `2582.500785` | `2582.500785` | `1.972e-14` | `1.655e-14` |
| Massless | `0` | `0.2407001623` | `40` | `5373.670809` | `5373.670809` | `5373.670809` | `1.489e-14` | `1.269e-14` |
| Massless | `0` | `0.2407001623` | `80` | `10890.09064` | `10890.09064` | `10890.09064` | `1.604e-14` | `1.353e-14` |
| Massless | `0` | `0.2407001623` | `160` | `21827.36843` | `21827.36843` | `21827.36843` | `1.667e-14` | `1.417e-14` |
| Massless | `0` | `0.2407001623` | `320` | `43681.32262` | `43681.32262` | `43681.32262` | `1.682e-14` | `1.432e-14` |

*Table 2. Package 326: Summary of self-contained pure-PDE analytical, quadrature, interior-propagator, spherical-moment, and 16-component Clifford mass-sign controls (`packet_326/raw/controls.json` + independent pure-stdlib recomputation; Sonin quantity max $`0.6366159391 \le 2/\pi`$, kernel envelope ratio max $`0.9962695635 \le 1`$, reversed-orientation Clifford defect min $`0.125 = 2a^2 \ge a^2`$).*

| Control Suite | Cases | Max Observed Error | Outward Cap | Independent Status |
|---|---:|---:|---:|---|
| Radial quadrature ($`n = 96`$ vs $`192`$) | `20` | `7.275e-13` | `7.276e-13` | Verified |
| Radial closed-form boundary identity | `20` | `6.182e-13` | `6.182e-13` | Verified |
| Threshold $`R^5`$ scaling ($`\mu = \nu = a`$) | `5` | `1.114e-15` | `1.114e-15` | Verified |
| Filter $`I_1/I_0`$ Fourier-cosine transform | `100` | `3.264e-14` | `3.265e-14` | Verified |
| Filter variance quadrature ($`m_1`$ vs $`m_2`$) | `100` | `3.716e-14` | `3.717e-14` | Verified |
| Filter variance closed form $`\tau\tanh(h\tau)/h`$ | `100` | `3.257e-14` | `3.257e-14` | Verified |
| Polynomial mask radial moments ($`R = 30, 50, 70`$) | `6` | `4.646e-16` | `4.647e-16` | Verified |
| Interior kernel Bessel recurrence | `44` | `2.220e-16` | `2.221e-16` | Verified |
| Interior kernel operator-norm identity | `44` | `4.381e-16` | `4.381e-16` | Verified |
| Weighted spherical angular moments ($`2/9, 2/45, 26/225`$) | `3` | `4.163e-16` | `4.164e-16` | Verified |
| Parity-block $`Y`$-derivative identity | `9` | `4.682e-16` | `4.683e-16` | Verified |
| Clifford 16-component mass-sign ($`+1`$ orientation) | `24` | `1.110e-16` | `1.111e-16` | Verified |

*Table 3. Package 326: Exact 18-component nonlinear work embedding $`w = \lvert X_0\rvert^2 + \lvert X_a\rvert^2 + \lvert X_*\rvert^2`$ across large-amplitude (north-pole, negative $`q`$, generic) and small-amplitude linearization ($`t = 10^{-3}, 5\times 10^{-4}, 2.5\times 10^{-4}`$) jets (`packet_326/raw/controls.json`, 18 rows; max sum-of-squares error $`\le 3.331 \times 10^{-16}`$, strict $`O(t)`$ halving ratio in $`(0.48, 0.52)`$).*

| Jet | $`a`$ | $`t`$ | $`D`$ | $`q`$ | $`w`$ | Sum-of-Squares Err | Linearization Residual |
|---|---:|---:|---:|---:|---:|---:|---:|
| North pole (#1) | `0.25` | `0` | `1.499416378` | `0` | `0.6096958607` | `2.220e-16` | `N/A` |
| Negative $`q`$ (#2) | `0.25` | `0` | `0.3643672136` | `-2` | `2.601887661` | `0` | `N/A` |
| Generic $`S^2`$ (#3) | `0.25` | `0` | `1.104263901` | `0.2828427125` | `0.3934823539` | `5.551e-17` | `N/A` |
| Linear $`t_1`$ (#4) | `0.25` | `0.001` | `0.9374006072` | `0.258418961` | `5.312371367e-07` | `3.456e-17` | `7.950e-04` |
| Linear $`t_2`$ (#5) | `0.25` | `0.0005` | `0.9374501518` | `0.25830899` | `1.327947294e-07` | `1.181e-16` | `3.975e-04` |
| Linear $`t_3`$ (#6) | `0.25` | `0.00025` | `0.937475038` | `0.258253956` | `3.319685833e-08` | `6.368e-17` | `1.987e-04` |
| North pole (#7) | `0.7` | `0` | `1.499416378` | `0` | `0.8637988544` | `3.331e-16` | `N/A` |
| Negative $`q`$ (#8) | `0.7` | `0` | `0.3643672136` | `-2` | `3.755990654` | `0` | `N/A` |
| Generic $`S^2`$ (#9) | `0.7` | `0` | `1.104263901` | `0.2828427125` | `0.520306127` | `1.110e-16` | `N/A` |
| Linear $`t_1`$ (#10) | `0.7` | `0.001` | `0.5097206688` | `0.9807442075` | `1.006433829e-06` | `6.871e-17` | `9.437e-04` |
| Linear $`t_2`$ (#11) | `0.7` | `0.0005` | `0.5098601673` | `0.9804703784` | `2.515380539e-07` | `2.328e-17` | `4.719e-04` |
| Linear $`t_3`$ (#12) | `0.7` | `0.00025` | `0.5099300418` | `0.9803332799` | `6.287570986e-08` | `2.448e-16` | `2.359e-04` |
| North pole (#13) | `0.95` | `0` | `1.499416378` | `0` | `1.265691797` | `1.754e-16` | `N/A` |
| Negative $`q`$ (#14) | `0.95` | `0` | `0.3643672136` | `-2` | `4.657883597` | `1.907e-16` | `N/A` |
| Generic $`S^2`$ (#15) | `0.95` | `0` | `1.104263901` | `0.2828427125` | `0.8514883918` | `1.110e-16` | `N/A` |
| Linear $`t_1`$ (#16) | `0.95` | `0.001` | `0.09712122656` | `3.049001233` | `3.411506868e-06` | `5.722e-18` | `2.634e-03` |
| Linear $`t_2`$ (#17) | `0.95` | `0.0005` | `0.09731030703` | `3.045718841` | `8.523438342e-07` | `3.223e-16` | `1.317e-03` |
| Linear $`t_3`$ (#18) | `0.95` | `0.00025` | `0.09740507681` | `3.044077072` | `2.130193892e-07` | `2.601e-16` | `6.588e-04` |

---

<a id="p327"></a>
## 3. Rotational Transverse Inertia, Rank Ambiguity, Non-Periodic Moving-Window Bounds, and Far-Slice Counterexamples (Package 327)

### Tier I — Exact Continuum Results

**Theorem 3.1 (Rotational Tangent Identity, Transverse Inertia Without Velocity Families, Reciprocity Matrix, and Rank-Deficiency Ambiguity):**
*Let $`X(t) = (m(t, \cdot), \pi(t, \cdot))`$ be a smooth localized relative cycle of unmodified $`\mathcal{L}_0`$ in co-moving coordinates $`y = x - vt`$ ($`0 < u = \lvert v\rvert < s`$, $`X(t + T) = X(t)`$, $`\omega = 2\pi/T`$) with generator $`W - v \cdot P`$, finite subtracted momentum $`P = \int p`$, and symplectic period $`T`$ return operator $`U`$ preserving $`\Omega`$. Denote the symmetry generators $`Z_i = -\partial_i X`$ ($`i = 1, 2, 3`$), $`Z_4 = X_t/\omega`$, $`Z(h) = \sum_{i=1}^3 h_i Z_i`$, and linear input functionals $`D_i(k) = \Omega(Z_i, k) = \delta P_i`$, $`D_4(k) = \Omega(Z_4, k) = (\delta W - v \cdot \delta P)/\omega`$ ($`U Z_j = Z_j`$ for $`j = 1, \ldots, 4`$). Define the $`n`$-return drift average $`A_n k = \frac{2}{T n(n+1)}\sum_{j=1}^n U^j k`$ ($`n \ge 1`$, first taking the linear variation $`\varepsilon \to 0`$ at fixed $`n`$, then $`n \to \infty`$; the order of limits cannot be exchanged without uniform-in-time nonlinear estimates).*

1. *(Exact rotational adjoint and transverse inertia from a single orbit.) For any rotation axis $`b \in \mathbb{R}^3`$ such that $`Y_b = -(b \times y)\cdot\nabla X(0)`$ is an admissible tangent variation, rotating the full trajectory shifts the co-moving argument to $`R^{-1}(y + vt) - vt`$, yielding the exact identities*

```math
U^j Y_b = Y_b + j T Z(b \times v), \qquad \Omega(U^j k, Y_b) = \Omega(k, Y_b) + j T (b \times v) \cdot \delta P,
```

```math
\Omega(A_n k, Y_b) = (b \times v) \cdot \delta P + \frac{2}{T(n+1)}\Omega(k, Y_b),
```

   *holding on every finite return $`j, n \ge 1`$ without assuming a velocity family or boundedness of $`U^j`$. In particular, every periodic tangent $`k \in \ker(U - 1)`$ obeys $`\delta P_\perp = 0`$; writing the period average as $`\langle u\rangle_T = T^{-1}\int_0^T u(t, y)\,dt`$ and its spatial integral as $`[u] = \int \langle u\rangle_T\,d^3y`$, cycle-averaged stress conservation $`\nabla \cdot \langle B - v \otimes p\rangle_T = 0`$ integrates over $`y`$ to the symmetric tensor $`[B] = v \otimes P`$ hence $`P \parallel v`$, and $`\Omega(Z(h), Y_b) = h \cdot (b \times P)`$, $`\Omega(Z_4, Y_b) = 0`$. If on a Hilbert space of tangents $`U`$ is bounded, $`\lVert U^j k\rVert \le C_k(1 + j)`$, pairings with $`Y_b, Z_j`$ are continuous, and $`\ker(U - 1)`$ is exhausted by the independent symmetry generators $`Z_1, \ldots, Z_4`$ (requiring neither an isolated eigenvalue at $`1`$ nor wave dispersion!), then $`\lVert(U - 1)A_n k\rVert = O(n^{-1})`$, every weak limit point lies in $`\ker(U - 1)`$, and whenever $`P_\parallel = P \cdot v/u \neq 0`$ the transverse drift components converge along the entire sequence to*

```math
\frac{P_\parallel}{u}\,d_\perp = \delta P_\perp \qquad \bigl(M_\perp = \frac{P \cdot v}{\lvert v\rvert^2}\bigr),
```

   *independent of internal phase shift or longitudinal response, with explicit finite-window error bound for $`A_n k = Z(d_n) + Z_4\beta_n + r_n`$ and mask $`\chi`$:*

```math
\lvert d_n \cdot (b \times P) - (b \times v)\cdot\delta P\rvert \le \frac{2\lvert\Omega(k, Y_b)\rvert}{T(n+1)} + \lvert\Omega(\chi r_n, Y_b)\rvert + \lVert r_n\rVert_{L^2 \oplus L^2}\lVert(1 - \chi)Y_b\rVert_{L^2 \oplus L^2}.
```

   *Zero-momentum dichotomy: if $`P = 0`$ at $`u > 0`$ and an admissible probe $`k`$ has $`\delta P_\perp \neq 0`$, then linear growth, continuous pairings, and symmetry-exhausted $`\ker(U - 1)`$ cannot hold simultaneously (forcing an additional periodic zero mode with nonzero $`Y_b`$-pairing whenever growth and regularity hold).*

2. *(Longitudinal-action Hessian, compact reciprocity meter, rank ambiguity, and absence of universal convergence horizon.) Along a smooth four-parameter branch of relative cycles labeled by $`p = (P_1, P_2, P_3, \mathcal{I})`$ ($`\mathcal{I} = [\pi \cdot m_\theta - (a/s)f_\theta]`$, $`dW = v \cdot dP + \omega\,d\mathcal{I}`$, symmetric $`4 \times 4`$ Hessian $`H = \partial(v, \omega)/\partial(P, \mathcal{I})`$), the branch tangents $`B_j = \partial_{p_j} X(0)`$ satisfy $`\Omega(Z_i, B_j) = \delta_{ij}`$, $`U B_j = B_j + T\sum_i Z_i H_{ij}`$, and exact finite $`n`$ pairing (even if other modes grow)*

```math
\Omega(A_n k, B_j) = \sum_i H_{ij} D_i(k) + \frac{2\Omega(k, B_j)}{T(n+1)},
```

   *so under bounded $`U`$, linear growth, and symmetry-exhausted kernel, $`A_n k \rightharpoonup Z H D(k)`$ and the compact center-free reciprocity meter obeys*

```math
C_n(l, k) = \Omega(A_n k, l) \longrightarrow D(l)^{\mathsf{T}} H D(k)
```

   *(reversing $`(l, k)`$ must match in the limit, while null inputs $`D(k) = 0`$ must vanish). For $`m`$ probes with input matrix $`G = [D(k_1), \ldots, D(k_m)]`$ and observed matrix $`C = G^{\mathsf{T}} H G`$, unique recovery of the fixed-action spatial block $`H_{PP}`$ requires $`\mathbb{R}^3 \times \{0\} \subset \mathrm{im}\,G`$ (with error amplification $`\le \lVert R\rVert^2`$ for $`GR = (I_3, 0)^{\mathsf{T}}`$). Whenever this inclusion fails, there exists $`h \perp \mathrm{im}\,G`$ with nonzero spatial part such that $`H + \lambda h h^{\mathsf{T}}`$ produces identical $`G^{\mathsf{T}} H G`$ and $`H G`$ for all $`\lambda \in \mathbb{R}`$ (in particular, three orthogonal kicks contaminated by $`D_4 = \eta D_\parallel`$, $`\eta \neq 0`$, admit $`h = (-\eta e_\parallel, 1)`$ and both signs of fixed-action longitudinal inertia). Furthermore, for any linear meter differing from the dual pairing by $`h = (U - 1)^* d + e`$, $`\lvert h(A_n k)\rvert \le \frac{2\lVert d\rVert\,\lVert(U^{n+1} - U)k\rVert}{T n(n+1)} + \lVert e\rVert\,\lVert A_n k\rVert`$, where $`\lVert d\rVert`$ can diverge as continuous or slow oscillatory modes approach $`1`$, ruling out any universal finite $`n`$ convergence horizon.*

**Theorem 3.2 (Non-Periodic Moving-Window Momentum-Moment Law, Spin-Offset Axis, Full $`\mathcal{L}_0`$ Far-Slice Kick Ambiguity, and Thin-Ring Aperture Reversal):**
*No periodicity, branch existence, or linear stability is assumed below.*

1. *(Non-periodic moving-window momentum-moment law and joint limit.) For any smooth localized $`\mathcal{L}_0`$ solution, differentiable marker $`X(t)`$, and smooth compactly supported mask $`\chi(t, x)`$ with $`P_\chi = \int\chi p`$, $`\ell_\chi = \int\chi(x - X) \times p`$, and $`g_i = \chi_t p_i + \partial_j\chi\,B_{ji}`$, local conservation $`\partial_t p_i + \partial_j B_{ji} = 0`$ and symmetry $`B_{ji} = B_{ij}`$ give the exact balance*

```math
\dot{\ell}_\chi = -\dot{X} \times P_\chi + \int (x - X) \times g,
```

   *and for any constant reference vector $`P^*`$ with $`P_z^* \neq 0`$ and average velocity $`\overline{V} = (X(T) - X(0))/T`$,*

```math
\left\lvert\overline{V}_\perp - \frac{P_\perp^*}{P_z^*}\overline{V}_z\right\rvert \le \frac{\lvert\ell_\chi(T)\rvert + \lvert\ell_\chi(0)\rvert + \int_0^T\left(\left\lvert\int(x - X) \times g\right\rvert + \lvert\dot{X}\rvert\,\lvert P_\chi - P^*\rvert\right)dt}{T\lvert P_z^*\rvert}.
```

   *(On the full space without boundary loss, if fields and first jets are uniformly close to the rotor outside radius $`R`$ around $`X`$ and $`\int\lvert x - X\rvert w \le M`$, then $`\lvert\ell\rvert \le C_a M + \frac{R(1 + q_b\lVert df\rVert_\infty)}{1 - a}(W + \frac{4\pi}{3}sR^3)`$.) Consequently, for two weak-kick histories at $`\pm\varepsilon`$ with $`P_z^{*\pm} \to P_z \neq 0`$, $`P_\perp^{*\pm} = \pm\varepsilon d + o(\varepsilon)`$, $`\overline{V}_z^\pm \to v_z \neq 0`$, and numerator $`o(T\lvert\varepsilon\rvert)`$ in the joint limit $`T \to \infty`$, $`\varepsilon \to 0`$, $`T\lvert\varepsilon\rvert \to \infty`$,*

```math
\frac{\overline{V}_\perp^+ - \overline{V}_\perp^-}{2\varepsilon} \longrightarrow \frac{v_z}{P_z}\,d,
```

   *where $`d`$ is the change in **remaining** momentum. In a co-moving window $`\chi(y)`$ ($`y = x - vt`$), differences between runs obey the exact moving-moment flux identity*

```math
\delta L_\chi(t) - \delta L_\chi(0) + t\,v \times \delta P_\chi(0) = \int_0^t d\tau\int [y - (t - \tau)v] \times \delta g,
```

   *showing that even when $`\int\delta g = 0`$, a nonzero boundary moment arm persists.*

2. *(Spin-offset axis, full $`\mathcal{L}_0`$ far-slice kick ambiguity, and thin-ring aperture sign reversal.) For a free localized remnant with convergent $`(P, L)`$ ($`L = \int x \times p`$, $`P \neq 0`$), the unique line along which $`L - b \times P \parallel P`$ is $`x = b + \lambda P`$, $`b = (P \times L)/\lvert P\rvert^2`$; starting on this axis ($`L = \sigma P`$), a perturbation shifts it by $`\delta b = P \times (\delta L - \sigma\delta P)/\lvert P\rvert^2`$ (producing a pure transverse $`y`$-shift $`-L_z\delta P_x/P_z^2`$ when $`P = P_z e_z`$, $`\delta P = \delta P_x e_x`$, $`\delta L = 0`$, distinct from linear-in-distance angular tilt; moreover, a pair of distant opposite $`b`$ phase packets at $`\pm R e`$ with amplitude $`O(R^{-1/2})`$ carries $`P = 0`$, $`W = O(R^{-1}) \to 0`$, yet finite $`L`$). On an exact full $`\mathcal{L}_0`$ Cauchy slice outside all backward unit cones of a finite experiment, placing any non-constant radial compact equatorial phase profile $`f(r)`$ with $`c = a - v \cdot \nabla f`$, $`q_0 = c/\sqrt{1 + \lvert\nabla f\rvert^2 - c^2}`$, and $`q_\varepsilon = q_0 - \varepsilon b \cdot \nabla f`$ maintains $`D = (1 + \lvert\nabla f\rvert^2)/(1 + q_\varepsilon^2) > 0`$ for all $`\lvert v\rvert < s`$ (since $`1 + \lvert\nabla f\rvert^2 - c^2 \ge 1 - a^2/(1 - \lvert v\rvert^2) > 0`$) and yields first-order derivatives at $`\varepsilon = 0`$*

```math
\delta Q = \left.\frac{dQ}{d\varepsilon}\right|_{\varepsilon=0} = 0, \qquad \delta P = \left.\frac{dP}{d\varepsilon}\right|_{\varepsilon=0} = \frac{1}{3}\lVert\nabla f\rVert_2^2\,b, \qquad \delta W = \left.\frac{dW}{d\varepsilon}\right|_{\varepsilon=0} = v \cdot \delta P
```

   *(while for finite amplitude $`\varepsilon`$, the work $`W(\varepsilon)`$ is strictly convex in $`\varepsilon`$, and spatial reflection still preserves exact finite-amplitude $`\pm\varepsilon`$ work equality $`W(+\varepsilon) = W(-\varepsilon)`$ for $`b \perp v`$ — in particular $`b_z = 0`$ when $`v \parallel e_z`$ — and zero net $`\delta L`$ using a mirror pair), proving that calibrating response by total initial kick is non-identifiable without certifying an identical exterior. On a quiescent rotor exterior, $`\lvert s\,\delta P\rvert \le 2\lVert X\rVert_2\lVert\delta X\rVert_2`$ vanishes at first order for smooth $`O(\varepsilon)`$ waves, whereas an already radiating control permits first-order interference. Finally, tilting by angle $`\theta`$ about the pivot $`(0, 0, z_0)`$ a thin uniform ring of radius $`R`$ in the plane $`z = z_c`$ inside a fixed Gaussian aperture $`\chi = \exp(-r_c^2/b^2)`$ centered at $`(0, 0, z_c)`$ ($`r_c = \sqrt{x^2 + y^2 + (z - z_c)^2}`$, realized on an exact $`D > 0`$ equatorial $`\mathcal{L}_0`$ slice via $`\pi = (q_b + h)K(m)`$ with smooth compact toroidal $`h`$) produces first-order tilt-angle derivative of the weighted centroid*

```math
\left.\frac{d\bar{x}}{d\theta}\right|_{\theta=0} = \delta\bar{x} = (z_c - z_0)\left(1 - \frac{R^2}{b^2}\right),
```

   *which strictly reverses sign for $`R > b`$ even under pure rigid tilt.*

### Tier II — Primary-JSON & Pure-Stdlib Verified Numerical Certificates (Package 327)

*Table 4. Package 327: Exact full $`\mathcal{L}_0`$ far-slice equatorial kick ambiguity controls at fine grid $`n = 32`$ and central step $`h = 0.001`$ (`packet_327/raw/controls.json`, 9 fine-grid cases of 18 total; analytic momentum gain $`g = \frac{1}{3}\lVert\nabla f\rVert_2^2 = 0.0004078459968`$, across all 18 cases max $`\lvert\delta Q\rvert \le 3.416 \times 10^{-15}`$, max impulse error $`\le 1.902 \times 10^{-16}`$, max $`\lvert\delta W - v\,\delta P_z\rvert \le 7.289 \times 10^{-13}`$, transverse even-reflection work diff $`\le 2.169 \times 10^{-19}`$).*

| $`a`$ | $`v`$ | Direction $`b`$ | $`D_{\min}`$ | $`\lvert\delta Q\rvert`$ | $`\delta P_z`$ | Max $`\lvert\delta P - g b\rvert`$ | $`\lvert\delta W - v\,\delta P_z\rvert`$ | Even Refl. Diff |
|---:|---:|---|---:|---:|---:|---:|---:|---:|
| `0.25` | `0.32` | `(1, 0, 0)` | `0.9314496536` | `0` | `0` | `1.193e-17` | `0` | `0` |
| `0.25` | `0.32` | `(0, 1, 1)` | `0.9313972431` | `0` | `0.0004078459968` | `1.317e-17` | `9.839e-14` | `N/A` |
| `0.25` | `0.32` | `(-0.2, 0.3, -1)` | `0.9313997277` | `1.355e-17` | `-0.0004078459968` | `4.174e-18` | `5.628e-14` | `N/A` |
| `0.71` | `-0.51` | `(1, 0, 0)` | `0.4585484918` | `1.626e-16` | `0` | `3.258e-17` | `0` | `0` |
| `0.71` | `-0.51` | `(0, 1, 1)` | `0.4584985645` | `9.216e-16` | `0.0004078459968` | `2.673e-17` | `1.832e-13` | `N/A` |
| `0.71` | `-0.51` | `(-0.2, 0.3, -1)` | `0.458500931` | `2.168e-16` | `-0.0004078459968` | `2.748e-17` | `1.018e-13` | `N/A` |
| `0.9` | `0.2` | `(1, 0, 0)` | `0.1732098975` | `8.674e-16` | `0` | `4.001e-17` | `0` | `0` |
| `0.9` | `0.2` | `(0, 1, 1)` | `0.173195588` | `0` | `0.0004078459968` | `1.130e-16` | `4.568e-14` | `N/A` |
| `0.9` | `0.2` | `(-0.2, 0.3, -1)` | `0.1731962663` | `4.337e-16` | `-0.0004078459968` | `2.748e-17` | `3.308e-14` | `N/A` |

*Table 5. Package 327: 10D symplectic tangent-return, reciprocity convergence, slow-mode contamination ($`\phi = 0.001`$), and rank-deficient $`H \mapsto H + h h^{\mathsf{T}}`$ indistinguishability ($`H_{33} = -0.25`$ vs $`+0.3125`$ yielding identical upper-left $`3 \times 3`$ matrix $`C_{1:3,1:3}`$ to $`\le 1.666 \times 10^{-16}`$; `packet_327/raw/controls.json`, 16 rows, 1-based matrix indices; max symplecticity error $`\le 2.085 \times 10^{-17}`$, slope error $`\le 1.931 \times 10^{-16}`$, drift-arm error $`\le 1.111 \times 10^{-16}`$, oscillator identity error $`\le 4.441 \times 10^{-16}`$).*

| $`H_{33}`$ | $`\phi`$ | Returns $`n`$ | $`C_{33}`$ | $`C_{55}`$ (Null Input) | $`C_{12} - C_{21}`$ | Max $`\lvert C - G^{\mathsf{T}}HG\rvert`$ |
|---:|---:|---:|---:|---:|---:|---:|
| `-0.25` | `0.7` | `8` | `0.3293738593` | `-0.0001140738412` | `-0.005427213199` | `0.005438620583` |
| `-0.25` | `0.7` | `64` | `0.3293769177` | `0.0001917715609` | `8.089342792e-05` | `0.0001917715609` |
| `-0.25` | `0.7` | `512` | `0.3293750066` | `6.596995777e-07` | `5.078340368e-07` | `6.596995777e-07` |
| `-0.25` | `0.7` | `4096` | `0.3293750015` | `1.467146986e-07` | `1.110681239e-08` | `1.467146986e-07` |
| `-0.25` | `0.001` | `8` | `0.32938` | `0.000499997` | `0.04444387778` | `0.04449387748` |
| `-0.25` | `0.001` | `64` | `0.3293799983` | `0.0004998266907` | `0.006149547048` | `0.006199529717` |
| `-0.25` | `0.001` | `512` | `0.3293798915` | `0.0004891513686` | `0.0007460063364` | `0.0007949214733` |
| `-0.25` | `0.001` | `4096` | `0.3293759401` | `9.401436136e-05` | `-1.94683289e-05` | `9.401436136e-05` |
| `0.3125` | `0.7` | `8` | `0.3293738593` | `-0.0001140738412` | `-0.005427213199` | `0.005438620583` |
| `0.3125` | `0.7` | `64` | `0.3293769177` | `0.0001917715609` | `8.089342792e-05` | `0.0001917715609` |
| `0.3125` | `0.7` | `512` | `0.3293750066` | `6.596995777e-07` | `5.078340368e-07` | `6.596995777e-07` |
| `0.3125` | `0.7` | `4096` | `0.3293750015` | `1.467146986e-07` | `1.110681239e-08` | `1.467146986e-07` |
| `0.3125` | `0.001` | `8` | `0.32938` | `0.000499997` | `0.04444387778` | `0.04449387748` |
| `0.3125` | `0.001` | `64` | `0.3293799983` | `0.0004998266907` | `0.006149547048` | `0.006199529717` |
| `0.3125` | `0.001` | `512` | `0.3293798915` | `0.0004891513686` | `0.0007460063364` | `0.0007949214733` |
| `0.3125` | `0.001` | `4096` | `0.3293759401` | `9.401436136e-05` | `-1.94683289e-05` | `9.401436136e-05` |

*Table 6. Package 327: Thin-ring fixed-Gaussian-aperture centroid shift under pure rigid tilt ($`z_c - z_0 = 3`$, $`b = 1`$, exact analytical limit $`\delta\bar{x} = 3(1 - R^2)`$ reversing strict sign from $`+2.25`$ at $`R = 0.5`$ through $`0`$ at $`R = 1.0`$ to $`-3.75`$ at $`R = 1.5`$; `packet_327/raw/controls.json`, 6 rows, max relative error $`\le 7.717 \times 10^{-7}`$).*

| Ring Radius $`R`$ | Nodes $`n`$ | Secant ($`h = 2\times 10^{-4}`$) | Secant ($`h = 1\times 10^{-4}`$) | Exact Limit $`3(1 - R^2)`$ | Max Rel. Error |
|---:|---:|---:|---:|---:|---:|
| `0.5` | `16` | `2.250000034` | `2.250000008` | `2.25` | `1.500e-08` |
| `0.5` | `32` | `2.250000034` | `2.250000008` | `2.25` | `1.500e-08` |
| `1` | `16` | `5.999998843e-07` | `1.499998576e-07` | `0` | `6.000e-07` |
| `1` | `32` | `5.999998248e-07` | `1.499999856e-07` | `0` | `6.000e-07` |
| `1.5` | `16` | `-3.749997106` | `-3.749999277` | `-3.75` | `7.717e-07` |
| `1.5` | `32` | `-3.749997106` | `-3.749999277` | `-3.75` | `7.717e-07` |

*Table 7. Package 327: Moving-window angular-momentum flux balance $`\delta L_\chi(T) - \delta L_\chi(0) + T v\times\delta P_\chi(0) = \int_0^T dt\int [y - (T - t)v]\times\delta g`$ (`packet_327/raw/controls.json`, 2 Simpson grids, max component error $`\le 1.295 \times 10^{-7}`$).*

| Grid $`n`$ | LHS $`x`$ | LHS $`y`$ | LHS $`z`$ | RHS $`x`$ | RHS $`y`$ | RHS $`z`$ | Max Abs. Diff |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `32` | `0.1983367198` | `0.110640476` | `-0.09755148445` | `0.1983368492` | `0.1106405482` | `-0.0975515481` | `1.294e-07` |
| `64` | `0.1983367198` | `0.110640476` | `-0.09755148445` | `0.1983367278` | `0.1106404805` | `-0.09755148841` | `8.065e-09` |

---

<a id="p328"></a>
## 4. Second-Order Free-Wave Scattering Recoil, Two-Quadrature Band Laws, and Canonical Shifts (Package 328)

### Tier I — Exact Continuum Results

**Theorem 4.1 (Second-Order Free-Wave Recoil, Reciprocity-Linearity Criterion, and Exact Two-Quadrature Band Law):**
*Work over the uniform equatorial rotor ($`0 < a < 1`$, $`s = \sqrt{1 - a^2}`$) with reference velocity $`\lvert v\rvert < s`$. In unitary Fourier variables for the two free polarizations $`(\mu, c_\mu) \in \{(0, s^{-3}), (a, s^{-1})\}`$, let $`\lambda_\mu(k) = \sqrt{s^2\lvert k\rvert^2 + \mu^2}`$, $`\nu = \lambda_\mu - v \cdot k > 0`$, and complex canonical amplitude $`b_\mu(k) = (\sqrt{c_\mu\lambda_\mu}\,\widehat{y} + i\widehat{\pi}_y/\sqrt{c_\mu\lambda_\mu})/\sqrt{2}`$ (so $`b(t) = e^{-i\lambda t}b(0)`$ and multiplying $`b \mapsto i b`$ shifts both real canonical components to the quadrature probe). Then $`\Omega(b, c) = 2\,\mathrm{Im}\int\bar{b}c`$, $`E(b) = \int\lambda\lvert b\rvert^2`$, $`p(b) = \int k\lvert b\rvert^2`$, and $`K_v(b) = E(b) - v \cdot p(b) = \int\nu\lvert b\rvert^2 > 0`$ for all nonzero finite-norm packets.*

1. *(Asymptotic second-order recoil and branch reciprocity-linearity test.) Assume an incoming distant free packet $`\varepsilon b`$ scatters off a localized core on a quiescent exterior into a localized remnant plus outgoing free wave $`\varepsilon c + o(\varepsilon)`$ ($`c = \mathcal{S}b`$ real-linear) with $`o(\varepsilon^2)`$ additive closure of $`(W, P)`$ and zero unperturbed exterior radiation. Then the $`O(\varepsilon^2)`$ core transfers are*

```math
D = p(b) - p(c), \qquad A = E(b) - E(c), \qquad R = A - v \cdot D = K_v(b) - K_v(c),
```

   *satisfying for every unit vector $`e \in S^2`$:*

```math
(s e - v) \cdot D - R = [E(c) - s e \cdot p(c)] - [E(b) - s e \cdot p(b)] \ge -\bigl[E(b) - s e \cdot p(b)\bigr],
```

   *so recoil opposite $`s e - v`$ exceeding the incident directional defect strictly requires $`R < 0`$. On a smooth relative-cycle branch ($`J = (P, \mathcal{I})`$, $`dW = v \cdot dP + \omega\,d\mathcal{I}`$), $`\Delta_2\mathcal{I} = R/\omega`$ and $`(\Delta_2 v, \Delta_2\omega)^{\mathsf{T}} = H(D, R/\omega)^{\mathsf{T}}`$ ($`H = \partial_J^2 W`$). Across multiple encounters $`g_i = (D_i, R_i/\omega)`$, $`h_i = (\Delta_2 v_i, \Delta_2\omega_i)`$, existence of a single symmetric matrix $`H`$ with $`h_i = H g_i`$ is equivalent to **both***

```math
g_i^{\mathsf{T}} h_j = g_j^{\mathsf{T}} h_i \qquad \text{and} \qquad \sum_i t_i g_i = 0 \implies \sum_i t_i h_i = 0
```

   *(pairwise reciprocity alone is insufficient: $`g_1 = g_2 = e_1`$ with $`h_1 = 2 e_1`$, $`h_2 = 2 e_1 + e_2`$ satisfies $`g_i^{\mathsf{T}} h_j = g_j^{\mathsf{T}} h_i`$ identically with no common linear map).*

2. *(Exact two-quadrature band-transfer law and polarization-conversion sign.) Assume now that the unperturbed core is an exact relative cycle of primitive period $`T = 2\pi/\omega`$ whose bounded real-linear scattering operator $`\mathcal{S}`$ on $`L^2((1 + \lambda)\,dk)`$ commutes with period translation $`E_T b = e^{-i\nu T}b`$ and preserves $`\Omega`$ on the accounted free exterior (without assuming core shape, parity, rigidity, or surjectivity). Decomposing $`\mathcal{S}b = u + w`$, $`\mathcal{S}(ib) = i(u - w)`$ into complex-linear $`u = \frac{1}{2}(\mathcal{S}b - i\mathcal{S}(ib))`$ and antilinear $`w = \frac{1}{2}(\mathcal{S}b + i\mathcal{S}(ib))`$ yields $`\lVert u\rVert^2 - \lVert w\rVert^2 = \lVert b\rVert^2`$ and $`\frac{1}{2}[K_v(\mathcal{S}b) + K_v(\mathcal{S}(ib))] = K_v(u) + K_v(w)`$. Writing $`\nu = m\omega + r`$ ($`m = \lfloor\nu/\omega\rfloor \in \mathbb{Z}_{\ge 0}`$, $`r \in (0, \omega)`$, ignoring the measure-zero lattice $`r = 0`$), $`\mathcal{S} E_T = E_T \mathcal{S}`$ preserves $`r`$ in $`u`$ and maps $`r \mapsto \omega - r`$ in $`w`$, giving exact band-by-band conservation $`\int_{r \in J}\lvert u\rvert^2 - \int_{\omega - r \in J}\lvert w\rvert^2 = \int_{r \in J}\lvert b\rvert^2`$ for every subinterval $`J \subset (0, \omega)`$ and hence the exact two-quadrature work-transfer identity*

```math
\frac{\overline{R}}{\omega} = \int m\lvert b\rvert^2 - \int m\lvert u\rvert^2 - \int (m + 1)\lvert w\rvert^2 \qquad \left(\overline{R} = \frac{R(b) + R(ib)}{2}\right).
```

   *Four immediate consequences follow:*
   - *(Sub-fundamental non-positivity.)* Whenever $`0 < \nu < \omega`$ on the input ($`m = 0`$), $`\overline{R} \le 0`$, with equality if and only if $`w = 0`$ and $`u`$ remains strictly in the first band $`m = 0`$.
   - *(Single-run phase invariance.)* Whenever the input $`r`$-support is disjoint from its reflection $`\omega - r`$ (in particular for $`0 < \nu < \omega/2`$), $`u`$ and $`w`$ are orthogonal under every diagonal weight, so even a **single** run yields the same $`(R, D)`$ independently of overall wave phase (and, within $`m = 0`$, shifting the cycle clock by $`\tau`$ leaves the pair's spectral intensities invariant).
   - *(High-frequency cap and massive conversion sign.)* For general inputs, $`\overline{R} \le \omega\int m\lvert b\rvert^2 \le \int_{\nu \ge \omega}\nu\lvert b\rvert^2`$. For a massless phase input with $`0 < \nu < \min(\omega/2, \nu_*)`$ where $`\nu_* = \min_k(\sqrt{a^2 + s^2\lvert k\rvert^2} - v \cdot k) = a\sqrt{1 - \lvert v\rvert^2/s^2}`$, any outgoing free massive latitude wave cannot lie in the $`m = 0`$ component of $`u`$ and therefore enforces strict core work extraction*

```math
-R \ge \omega\max\bigl(1, \lfloor\nu_*/\omega\rfloor\bigr)\int_{\mathrm{lat}}\lvert\mathcal{S}b\rvert^2.
```

   - *(Single-phase sign-reversal obstruction.)* Without disjoint $`r`$ and $`\omega - r`$ support, the exact $`E_T`$-commuting symplectic Bogoliubov pair $`c_1 = C b_1 + S\bar{b}_2`$, $`c_2 = C b_2 + S\bar{b}_1`$ ($`C^2 - S^2 = 1`$, $`C > S > 0`$) on frequencies $`(r, \omega - r)`$ multiplies co-moving work by $`(C + S)^2 > 1`$ for equal real inputs $`(b_1 = b_2 = 1)`$ and by $`(C - S)^2 < 1`$ for $`i b`$, producing opposite signs of $`R(b)`$ and $`R(ib)`$ while preserving $`\overline{R} < 0`$. Moreover, if a finite-window measurement exhibits a residual deficit $`d_r = \int r\lvert b\rvert^2 - \int r\lvert u\rvert^2 + \int(\omega - r)\lvert w\rvert^2`$, the band law acquires the explicit diagnostic shift $`+d_r/\omega`$.

**Theorem 4.2 (Exact Conserved Symplectic Current and Canonical Scattering-Shift Formula):**
*Under the unmodified $`\mathcal{L}_0`$ action:*

1. *(Exact finite-window symplectic-current balance.) For any two linearized solutions $`(h, k)`$ around an arbitrary smooth background (periodic or non-periodic), symmetry of second action derivatives yields the exact conserved current*

```math
J^\mu(h, k) = h_N \cdot \delta_k \mathcal{L}_{N_\mu} - k_N \cdot \delta_h \mathcal{L}_{N_\mu}, \qquad \partial_\mu J^\mu = 0,
```

   *(Lagrange-multiplier terms vanish by tangency), giving for every smooth (possibly moving) compact mask $`\chi`$:*

```math
\left[\int\chi J^0\right]_{t_1}^{t_2} = \int_{t_1}^{t_2}\!\!\int\bigl(\chi_t J^0 + \nabla\chi \cdot \mathbf{J}\bigr)\,d^3x\,dt,
```

   *with initial norm $`\int J^0 = 2\int\lvert b\rvert^2`$ for the separated quadrature pair $`(b, ib)`$ (computed in common axes at a common time, not independently peak-aligned), plus energy-to-norm error transfer $`\lVert\delta c\rVert_2 \le \eta/\sqrt{\nu_0}`$ above any positive frequency floor $`\nu_0 > 0`$ ($`\lvert K_v(c) - K_v(\tilde{c})\rvert \le 2\eta\sqrt{K_v(\tilde{c})} + \eta^2`$, momentum error bounded by the same expression divided by $`s - \lvert v\rvert`$, where $`\eta = \sqrt{K_v(c - \tilde{c})}`$). Note that a nonzero residual in $`\int\chi J^0`$ carries a sign and is not automatically positive work.*

2. *(Canonical scattering shift without marker choice.) Under the additional hypothesis that asymptotic scattering defines a smooth canonical map $`\mathscr{F}(x, \varepsilon b) = (x + \varepsilon^2 f_b(x) + o(\varepsilon^2), \varepsilon\mathcal{S}_x b + O(\varepsilon^2))`$ on an open set of core states $`x`$ preserving the split symplectic form $`\Omega_c \oplus \Omega_{\mathrm{rad}}`$ with $`\mathscr{F}(x, 0) = (x, 0)`$, the first-order core variation vanishes identically by symplectic orthogonality, and the $`O(\varepsilon^2)`$ core displacement $`f_b(x)`$ obeys*

```math
\Omega_c(f_b, \xi) = \frac{1}{2}\Omega\bigl((\partial_\xi\mathcal{S}_x)b,\, \mathcal{S}_x b\bigr)
```

   *for every core tangent $`\xi`$ (evaluated at fixed laboratory input $`b`$). In local canonical coordinates $`x = (X, \theta, P, \mathcal{I})`$, spatial translation covariance $`\mathcal{S}_{X+d} = T_d\mathcal{S}_X T_{-d}`$ ($`T_d = e^{-ik \cdot d}`$) and cycle-clock covariance with $`E_\tau`$ recover $`-f_P = p(c) - p(b)`$ and $`-\omega f_{\mathcal{I}} = K_v(c) - K_v(b)`$, while along $`\partial_P`$ a transparent phase-shifting operator $`c = e^{i\psi(P, k)}b`$ has exact $`D = 0`$, $`R = 0`$, yet nonzero extrapolated position shift*

```math
f_X = -\int \partial_P\psi\,\lvert b\rvert^2,
```

   *invisible to outgoing intensity or energy distributions alone.*

### Tier II — Pure-Stdlib Verified Numerical Certificates (Package 328)

*Table 8. Package 328: Exact 1D finite-amplitude equatorial wave-packet controls at $`a = 0.25`$, $`n = 128`$ (pure-stdlib recomputation matching sealed `packet_328` primary controls to `0`; all 16 rows across $`n \in \{64, 128\}`$: max $`Q = aW/s^2`$ error $`\le 1.670 \times 10^{-15}`$, max $`P = \sigma W/s`$ error $`\le 2.083 \times 10^{-15}`$, max $`n = 64 \to 128`$ step gap $`\le 9.076 \times 10^{-16}`$).*

| $`\sigma`$ | $`\varepsilon`$ | $`d_{\min}`$ ($`n = 128`$) | $`Q`$ | $`W`$ | $`P`$ | Step Gap ($`64 \to 128`$) |
|---:|---:|---:|---:|---:|---:|---:|
| `-1` | `-0.02` | `0.9677353839` | `1.69460004e-05` | `6.354750148e-05` | `-6.563157731e-05` | `9.076e-16` |
| `-1` | `0.02` | `0.9677353839` | `1.69460004e-05` | `6.354750148e-05` | `-6.563157731e-05` | `9.076e-16` |
| `-1` | `-0.01` | `0.9679906102` | `4.236499453e-06` | `1.588687294e-05` | `-1.640789182e-05` | `2.385e-16` |
| `-1` | `0.01` | `0.9679906102` | `4.236499453e-06` | `1.588687294e-05` | `-1.640789182e-05` | `2.385e-16` |
| `1` | `-0.02` | `0.9677353839` | `1.69460004e-05` | `6.354750148e-05` | `6.563157731e-05` | `9.076e-16` |
| `1` | `0.02` | `0.9677353839` | `1.69460004e-05` | `6.354750148e-05` | `6.563157731e-05` | `9.076e-16` |
| `1` | `-0.01` | `0.9679906102` | `4.236499453e-06` | `1.588687294e-05` | `1.640789182e-05` | `2.385e-16` |
| `1` | `0.01` | `0.9679906102` | `4.236499453e-06` | `1.588687294e-05` | `1.640789182e-05` | `2.385e-16` |

*Table 9. Package 328: Exact 4-mode symplectic two-quadrature band-transfer law ($`\nu = (0.23, 0.77, 1.23, 1.77)`$, $`\omega = 1`$), single-phase sign reversal (Case 3: $`R(b) = -3 < 0 < +0.75 = R(ib)`$ with $`\overline{R} = -1.125 < 0`$), above-band positive extraction (Case 8: $`\overline{R} = +0.64 > 0`$), and canonical scattering-shift checks (pure-stdlib recomputation; band-split error $`\le 1.851 \times 10^{-16}`$, band-law error `0`, FD translation shift err $`\le 2.631 \times 10^{-9}`$, FD clock shift err $`\le 3.394 \times 10^{-7}`$, FD transparent phase-advance err $`\le 6.000 \times 10^{-8}`$).*

| Case | Lift | $`R(b)`$ | $`R(ib)`$ | $`\overline{R}`$ | $`\lVert w\rVert^2`$ | Space Shift $`p(c)-p(b)`$ | Clock Shift $`-R(b)`$ | Phase Advance $`-0.6\lVert b\rVert^2`$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| #1 (Mode 0 only) | `False` | `-0.5625` | `-0.5625` | `-0.5625` | `0.5625` | `-0.028125` | `0.5625` | `-0.6` |
| #2 (Mode 0 only) | `True` | `-1.5625` | `-1.5625` | `-1.5625` | `0.5625` | `0.171875` | `1.5625` | `-0.6` |
| #3 (Paired (0, 1) real) | `False` | `-3` | `0.75` | `-1.125` | `1.125` | `-0.15` | `3` | `-1.2` |
| #4 (Paired (0, 1) real) | `True` | `-5.56` | `0.59` | `-2.485` | `1.125` | `0.362` | `5.56` | `-1.2` |
| #5 (4-mode mixed) | `False` | `-0.33515625` | `0.03984375` | `-0.14765625` | `0.14765625` | `-0.0167578125` | `0.33515625` | `-0.7635` |
| #6 (4-mode mixed) | `True` | `0.34634375` | `0.67334375` | `0.50984375` | `0.14765625` | `-0.1530578125` | `-0.34634375` | `-0.7635` |
| #7 (Above-band mode 2) | `False` | `0` | `0` | `0` | `0` | `0` | `0` | `-0.6` |
| #8 (Above-band mode 2) | `True` | `0.64` | `0.64` | `0.64` | `0` | `-0.128` | `-0.64` | `-0.6` |

---

<a id="p329"></a>
## 5. Exact Traveling-Layer Charge-Isolating Angle, Head-On Nonlinear Collisions, and Period-Free Aging-Clock Bounds (Package 329)

### Tier I — Exact Continuum Results

**Theorem 5.1 (Finite-Amplitude Equatorial Layer Transfer, Unique Charge-Isolating Angle $`\sigma n_z = 1 - 2a^2`$, Nondispersive Packet Shift, and Exact Head-On Nonlinear Collision):**
*Work in unmodified $`\mathcal{L}_0`$ over the uniform equatorial rotor ($`0 < a < 1`$, $`s = \sqrt{1 - a^2}`$) on the equatorial fixed-point manifold of $`N_3 \mapsto -N_3`$ with infinite transverse cross-section (budgets per unit transverse area).*

1. *(Exact finite-amplitude traveling layers and first-order probe reduction.) For any smooth compactly supported slope profile $`p(u) = f'(u)`$ ($`u = z - \sigma s t`$, $`\sigma = \pm 1`$, $`\Phi(t, z) = at + f(u)`$) obeying $`d = \sqrt{1 + \Phi_z^2 - \Phi_t^2} = s + \sigma a p > 0`$, $`\Phi`$ is an exact solution of full $`\mathcal{L}_0`$ with $`q = \Phi_t/d`$, $`j_z = -p/d = \sigma s(q - a/s)`$, winding $`J = f(+\infty) - f(-\infty)`$, and exact per-area budgets*

```math
W = \int\frac{p^2}{d}\,du, \qquad s^2 Q = a W - \sigma J, \qquad A = \int\left(\rho - \frac{1}{s}\right)du = W + aQ, \qquad B = \int(d - s)\,du = \sigma a J, \qquad \int\left(\frac{1}{d} - \frac{1}{s}\right)du = aQ.
```

   *Perturbing $`N = (\sqrt{1 - Z^2}\cos(\Phi + \psi), \sqrt{1 - Z^2}\sin(\Phi + \psi), Z)`$ decouples the exact finite-amplitude linearizations (no short-wave limit required):*

```math
\partial_\mu\bigl(d^{-1} g^{\mu\nu}\partial_\nu\psi\bigr) = 0, \qquad \partial_\mu\bigl(d\,g^{\mu\nu}\partial_\nu Z\bigr) + d(1 - d^{-2})Z = 0,
```

   *where $`g^{-1} = \eta^{-1} - d^{-2}\partial^\mu\Phi\,\partial^\nu\Phi`$. Factoring $`\psi = d\,Y_0 e^{-i\Omega t + i\boldsymbol{\kappa}\cdot x_\perp}`$ and $`Z = Y_a e^{-i\Omega t + i\boldsymbol{\kappa}\cdot x_\perp}`$ for any crossing wavevector ($`\Omega = \lambda_\mu - \sigma s k_z > 0`$, excluding the non-crossing co-propagating ray $`\Omega = 0`$) cancels the mixed derivative identically and reduces both polarizations to exact first-order ODEs*

```math
-2i\sigma\Omega\,Y_\mu' + V_\mu Y_\mu = 0, \qquad V_0 = \frac{\Omega^2(1 + p^2)}{d} - \kappa^2 d, \qquad V_a = V_0 + d - \frac{1}{d}.
```

   *Because $`d \to s`$ outside the layer, every crossing harmonic transmits with unit modulus $`e^{i\delta_\mu}`$ and exact phase shifts*

```math
2\Omega\delta_0 = \Omega^2 A - \kappa^2 B, \qquad 2\Omega\delta_a = \Omega^2 A - \kappa^2 B + B - aQ
```

   *(in particular, at $`\kappa = k_z = 0, \lambda_a = a`$, $`\delta_a = \sigma J`$ exactly, matching rigid rotor-axis rotation).*

2. *(Unique charge-isolating angle, one-sided bounds, and nondispersive phase-packet translation.) Along any fixed non-co-propagating phase ray with direction $`n`$ ($`k = (\lambda/s)n`$), define $`b = \kappa^2/\Omega^2 = \frac{1 + \sigma n_z}{s^2(1 - \sigma n_z)}`$. Then the directional delay slope is*

```math
D_b = \frac{2}{1 - \sigma n_z}\frac{d\delta_0}{d\lambda} = A - b B = (1 - a^2 b)W + a(1 + s^2 b)Q.
```

   *At the **unique** angle $`\sigma n_z = 1 - 2a^2`$ ($`b = 1/a^2`$), the work coefficient $`1 - a^2 b`$ vanishes identically for every finite-amplitude profile — with no periodicity assumption and no $`J = 0`$ restriction — yielding*

```math
\sigma n_z = 1 - 2a^2 \implies \delta_0(\lambda) = a\lambda Q, \qquad \frac{d\delta_0}{d\lambda} = a Q.
```

   *Away from $`b = 1/a^2`$, $`D_b`$ enforces strict one-sided signs ($`b > 1/a^2`$ and $`D_b > 0 \implies Q > 0`$; $`b < 1/a^2`$ and $`D_b < 0 \implies Q < 0`$) while remaining sign-ambiguous at **identical** $`D_b = D`$ on the opposite side: expressing $`W = s^2 D + (1 + s^2 b)B`$ and $`Q = a D + (ab - 1/a)B`$ (since any $`W > 0`$ is realizable at any $`J`$ by adding zero-winding ripples), for $`b < 1/a^2`$ and $`D > 0`$ choosing $`B = 0`$ gives $`Q = a D > 0`$ whereas large $`B = \sigma a J > 0`$ gives $`Q < 0`$, and for $`b > 1/a^2`$ and $`D < 0`$ choosing $`B = \sigma a J > 0`$ inside $`(-D)/(s^{-2} + b) < B < (-D)/(b - 1/a^2)`$ gives $`Q < 0`$ whereas $`B > (-D)/(b - 1/a^2)`$ gives $`Q > 0`$ (with rescaling of $`-D`$ placing integer multiples of $`2\pi a`$ in both intervals). In particular, at head-on axial incidence $`b = 0`$ ($`D_0 = A`$), matched $`A`$, opposite $`Q`$ pairs (such as `P1`/`P5` below) witness this $`b = 0`$ degeneracy, whereas at $`b \neq 0`$ equal $`A`$ and opposite $`Q`$ already produce distinct $`D_b = (1 - a^2 b)A + a b Q`$. Moreover, across the full crossing phase spectrum, $`s^2\kappa^2 = \Omega(\lambda + \sigma s k_z)`$ collapses $`\delta_0`$ simultaneously for all wavevectors to*

```math
\delta_0 = \lambda T - k_z Z_0, \qquad T = \frac{1}{2}\left(A - \frac{B}{s^2}\right), \qquad Z_0 = \frac{1}{2}\sigma s\left(A + \frac{B}{s^2}\right),
```

   *so **every** crossing phase wave packet transmits without dispersion under the exact spacetime translation $`(t, z) \mapsto (t - T, z - Z_0)`$, recovering $`Q = a^{-1}[T - \sigma(1 - 2a^2)Z_0/s]`$ from a single angularly resolved packet referenced to common clocks and coordinates (whereas independently re-aligning temporal and spatial peaks erases $`Q`$ completely). In contrast, the massive latitude branch ($`s^2\kappa^2 = \Omega(\lambda + \sigma s k_z) - a^2`$) retains the exact dispersive remainder*

```math
\delta_a - (\lambda T - k_z Z_0) = \frac{B/s^2 - aQ}{2\Omega}.
```

3. *(Exact head-on nonlinear equatorial collision and finite-3D-aperture non-identifiability.) Parameterizing the 1+1 equatorial timelike minimal surface as $`t = r + l`$, $`z = X_+(r) + X_-(l)`$, $`\Phi = Y_+(r) + Y_-(l)`$ with unit tangents $`(X_\sigma', Y_\sigma') = (c_\sigma, d_\sigma)`$, $`c_\sigma^2 + d_\sigma^2 = 1`$ approaching $`(\sigma s, a)`$ outside compact segments ($`c_+ > 0 > c_-`$) yields exact global $`D > 0`$ head-on collisions in full $`\mathcal{L}_0`$ with*

```math
\Phi_z = \frac{d_+ - d_-}{c_+ - c_-}, \qquad \Phi_t = \frac{c_+ d_- - c_- d_+}{c_+ - c_-}, \qquad \frac{du}{d\xi} = \frac{-2\sigma(s + \sigma a p)}{1 + p^2}
```

   *(so matched flat segments of slope $`p`$ produce nonlinear overlap slope $`\Phi_z = 2p/(1 - p^2) \neq 2p`$). During collision, $`Q_+ + Q_-`$ is conserved continuously; after separation, both individual charges $`(Q_+, Q_-)`$ return identically (recoverable separately via the charge-isolating angle on the separated waves), while each wave's physical trajectory shift is*

```math
\Delta z_\sigma = -\sigma s A_{ -\sigma },
```

   *governed purely by the counter-wave's axial delay $`A_{ -\sigma }`$ and hence blind to the sign of $`Q_{ -\sigma }`$. Finally, any finite-duration local experiment can be embedded identically inside a 3D finite-work $`\mathcal{L}_0`$ Cauchy slice by truncating outside a cylinder containing all backward unit cones, yet adding a weak compact exterior axial-momentum patch $`\delta q = h(x)`$ outside those cones changes global $`Q`$ by $`\int h`$ at zero $`\mathbf{P}`$ and arbitrarily small work $`O(\int h^2)`$, proving that finite-window readings alone cannot determine global 3D $`Q`$ without an exterior condition.*

**Theorem 5.2 (Period-Free Two-Input Aging-Clock Identity, Differential Limit, Closed-Space Sign Obstruction, and Radiating-Control Interference):**
*Work on an arbitrary smooth (possibly aging, non-periodic, 3D) $`\mathcal{L}_0`$ background at fixed reference speed $`\lvert v\rvert < s`$.*

1. *(Exact two-input clock-shift identity and differential limit.) Given an incoming free probe $`b`$ and its co-moving time-shifted copy $`B = E_\tau b = e^{-i\nu\tau}b`$ ($`\tau > 0`$) launched on a common initial slice into two copies of the same unperturbed background, let $`c, C`$ be the complete linearized free outputs on a common final slice. Defining the shift mismatch $`e = C - E_\tau c`$, the symplectic deficit $`M = \frac{1}{2}[\Omega(B, b) - \Omega(C, c)]`$, and the nonnegative frequency penalty $`L_\tau(b) = \int[\nu - \sin(\nu\tau)/\tau]\lvert b\rvert^2 \ge 0`$, the exact identity*

```math
\mathcal{K}(b) - \mathcal{K}(c) = L_\tau(b) - L_\tau(c) + \frac{M + \frac{1}{2}\Omega(e, c)}{\tau}
```

   *holds without any periodicity assumption, together with the explicit upper bound*

```math
\mathcal{K}(b) - \mathcal{K}(c) \le \frac{\tau^2}{6}\int\nu^3\lvert b\rvert^2 + \frac{\lvert M\rvert + \lVert e/\sqrt{\nu}\rVert_2\sqrt{\mathcal{K}(c)}}{\tau}
```

   *(and exact differential limit $`\tau \downarrow 0`$ for $`B = -i\nu b`$, $`e = C + i\nu c`$: $`\mathcal{K}(b) - \mathcal{K}(c) = M + \frac{1}{2}\Omega(e, c)`$, where $`M`$ is tracked on finite domains via the conserved symplectic current $`J^\mu`$ of Theorem 4.2; note that opposite-amplitude inputs $`\pm b`$ have identically zero oriented pairing, so two linearly independent inputs are required).*

2. *(Closed finite-dimensional sign obstruction and radiating-control interference.) On any closed finite-dimensional symplectic space of equal input and output dimensions with nondegenerate $`\Omega`$ and positive quadratic energy $`\mathcal{K}`$, any symplectic transfer matrix $`\mathcal{S}`$ written in $`\mathcal{K}`$-orthonormal coordinates satisfies $`\det(\mathcal{S}^{\mathsf{T}}\mathcal{S}) = 1`$: whenever $`\mathcal{S}^{\mathsf{T}}\mathcal{S} \neq I`$, it necessarily possesses eigenvalues strictly greater than $`1`$ **and** strictly less than $`1`$, forbidding uniform energy gain or uniform energy loss across all inputs and mandating probes of both strict signs of $`\mathcal{K}(b) - \mathcal{K}(\mathcal{S}b)`$ on the same target (truncating an open continuum to finitely many modes does not establish closure). Furthermore, whenever the unperturbed control already emits exterior radiation $`c_0`$, expanding the perturbed output as $`c_0 + \varepsilon c + \varepsilon^2 c_2 + o(\varepsilon^2)`$ produces an even-order total work difference $`\mathcal{K}(c) + 2\,\mathrm{Re}\int\nu\bar{c}_0 c_2`$ whose interference cross-term (bounded by $`2\sqrt{\mathcal{K}(c_0)\mathcal{K}(c_2)}`$) can flip the sign of the net work exchange unless odd fields, even fields, and boundary fluxes are measured separately.*

### Tier II — Pure-Stdlib Verified Numerical Certificates (Package 329)

*Table 10. Package 329: Exact finite-amplitude equatorial traveling-layer budgets ($`J, A, W, Q, \Delta z = \sigma s A, d_{\min}`$) and RK4 transfer convergence from $`n = 128`$ to $`n = 4096`$ across all 5 profiles, highlighting the matched-axial-delay opposite-charge pair P1 ($`A = 0.377857571, Q = -6.188720914`$) and P5 ($`A = 0.377857571, Q = +0.09446439276`$) (pure-stdlib recomputation matching sealed `packet_329` primary controls within $`2.221 \times 10^{-16}`$ componentwise and $`2.225 \times 10^{-16}`$ in complex modulus; max algebraic identity error across all 20 grids $`\le 6.440 \times 10^{-15}`$, max $`n = 4096`$ transfer error $`\le 1.503 \times 10^{-7}`$, max unitarity error $`\le 3.586 \times 10^{-9}`$).*

| Profile | $`a`$ | $`\sigma`$ | $`n`$ | $`J`$ | $`A`$ | $`W`$ | $`Q`$ | $`\sigma s A`$ | $`d_{\min}`$ | Max Transfer Err |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| P1 ($`J=2\pi`$, neg. $`Q`$) | `0.25` | `1` | `128` | `6.283185307` | `0.377857571` | `1.9250378` | `-6.188720914` | `0.36585902` | `0.9682458366` | `1.472e-05` |
| P1 ($`J=2\pi`$, neg. $`Q`$) | `0.25` | `1` | `4096` | `6.283185307` | `0.377857571` | `1.9250378` | `-6.188720914` | `0.36585902` | `0.9682458366` | `1.407e-11` |
| P2 ($`J=2\pi`$, $`\sigma=-1`$) | `0.25` | `-1` | `128` | `6.283185307` | `2.773921976` | `1.029755526` | `6.976665801` | `-2.685838405` | `0.9157458366` | `1.472e-05` |
| P2 ($`J=2\pi`$, $`\sigma=-1`$) | `0.25` | `-1` | `4096` | `6.283185307` | `2.773921976` | `1.029755526` | `6.976665801` | `-2.685838405` | `0.9157458366` | `1.402e-11` |
| P3 ($`J=-2\pi`$, $`a=0.6`$) | `0.6` | `1` | `128` | `-6.283185307` | `7.038888908` | `0.734977717` | `10.50651865` | `5.631111127` | `0.728` | `8.412e-03` |
| P3 ($`J=-2\pi`$, $`a=0.6`$) | `0.6` | `1` | `4096` | `-6.283185307` | `7.038888908` | `0.734977717` | `10.50651865` | `5.631111127` | `0.728` | `8.074e-09` |
| P4 ($`J=-2\pi`$, $`a=0.8`$) | `0.8` | `-1` | `128` | `-6.283185307` | `-12.41761074` | `0.5562083795` | `-16.2172739` | `7.450566444` | `0.6` | `1.477e-01` |
| P4 ($`J=-2\pi`$, $`a=0.8`$) | `0.8` | `-1` | `4096` | `-6.283185307` | `-12.41761074` | `0.5562083795` | `-16.2172739` | `7.450566444` | `0.6` | `1.503e-07` |
| P5 ($`J=0`$, matched $`A`$) | `0.25` | `1` | `128` | `0` | `0.377857571` | `0.3542414728` | `0.09446439276` | `0.36585902` | `0.9182458366` | `2.960e-10` |
| P5 ($`J=0`$, matched $`A`$) | `0.25` | `1` | `4096` | `0` | `0.377857571` | `0.3542414728` | `0.09446439276` | `0.36585902` | `0.9182458366` | `<= 2.0e-14` |

*Table 11. Package 329: Per-channel RK4 principal transfer phase $`\arg(z) \in (-\pi, \pi]`$ at $`n = 4096`$ across axial phase ($`\kappa = 0`$), charge-isolating angle ($`\sigma n_z = 1 - 2a^2`$, $`\kappa = \Omega/a`$, $`\Omega \in \{0.21, 0.26\}`$), oblique massive latitude ($`\kappa = \Omega/a`$), and zero-wavenumber latitude rotation ($`\Omega = a, \kappa = 0`$, exact phase $`\sigma J \equiv 0 \pmod{2\pi}`$) (max charge-angle complex error $`\le 9.368 \times 10^{-13}`$, max rotation complex error $`\le 1.408 \times 10^{-11}`$).*

| Profile | $`d\delta_0/d\lambda = aQ`$ | Axial ($`\Omega=0.21, \kappa=0`$) $`\arg z`$ | Angle ($`\Omega=0.21, \kappa=\Omega/a`$) $`\arg z`$ | Angle ($`\Omega=0.26, \kappa=\Omega/a`$) $`\arg z`$ | Lat. ($`\Omega=0.21, \kappa=\Omega/a`$) $`\arg z`$ | Rot. ($`\Omega=a, \kappa=0`$) $`\lvert z - e^{i\sigma J}\rvert`$ |
|---|---:|---:|---:|---:|---:|---:|
| P1 ($`J=2\pi`$, neg. $`Q`$) | `-1.547180229` | `0.03967504496` | `-2.599262784` | `3.065050432` | `-1.458694388` | `1.407e-11` |
| P2 ($`J=2\pi`$, $`\sigma=-1`$) | `1.74416645` | `0.2912618075` | `2.930199637` | `-2.655319091` | `1.320616427` | `1.401e-11` |
| P3 ($`J=-2\pi`$, $`a=0.6`$) | `6.303911191` | `0.7390833354` | `1.838640764` | `2.276412375` | `2.98609063` | `1.405e-11` |
| P4 ($`J=-2\pi`$, $`a=0.8`$) | `-12.97381912` | `-1.303849128` | `-2.128517199` | `-2.635307009` | `3.030388343` | `1.404e-11` |
| P5 ($`J=0`$, matched $`A`$) | `0.02361609819` | `0.03967504496` | `0.03967504496` | `0.04912148423` | `-0.01655376025` | `<= 2.0e-14` |

*Table 12. Package 329: Exact finite-amplitude head-on equatorial collision overlap controls ($`\Phi_z = 2p/(1 - p^2) \neq 2p`$, Jacobian $`c_+ - c_- > 0`$, timelike determinant $`D = 1 + \Phi_z^2 - \Phi_t^2 > 0`$, max slope-identity error $`\le 1.111 \times 10^{-16}`$, overlap identity error `0`).*

| $`a`$ | Slope $`p`$ | $`c_+ - c_-`$ | $`\Phi_z`$ | $`2p/(1 - p^2)`$ | $`\Phi_t`$ | $`D`$ | Slope Err |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.25` | `0.3` | `1.616704057` | `0.6593406593` | `0.6593406593` | `0.2994505495` | `1.345059473` | `1.110e-16` |
| `0.6` | `-0.12` | `1.554574132` | `-0.2435064935` | `-0.2435064935` | `0.6175324675` | `0.6779490639` | `8.327e-17` |
| `0.8` | `0.08` | `1.184737679` | `0.1610305958` | `0.1610305958` | `0.8103059581` | `0.369335107` | `0` |

*Table 13. Package 329: Period-free two-input aging-clock identity, differential limit ($`\tau = 0`$), closed-space opposite transfer signs ($`r = -2.238288 < 0`$ for real $`b_0 = 1`$ vs $`r = +0.351252 > 0`$ for imaginary $`b_0 = i`$), and truncated-channel symplectic deficit for the $`k`$-channel output projection $`y = c_{1:k}`$ ($`k \in \{1, 2\}`$, where closed $`k = 2`$ has exact $`M = 0`$ verified to $`\lvert M\rvert \le 2.000 \times 10^{-16}`$; $`\nu = (0.23, 1.35)`$, all 12 rows obey $`r \le \mathrm{Bound}`$).*

| Input | $`\tau`$ | Channels | $`\mathcal{K}(b) - \mathcal{K}(y)`$ | $`M`$ | $`\frac{1}{2}\Omega(e, y)`$ | Upper Bound |
|---|---:|---:|---:|---:|---:|---:|
| Real $`b_0=1`$ | `0` | `2` | `-2.238288` | `0` | `-2.238288` | `2.55254721` |
| Real $`b_0=1`$ | `0` | `1` | `-0.156048` | `0.22104` | `-0.377088` | `0.8443608661` |
| Real $`b_0=1`$ | `0.04` | `2` | `-2.238288` | `0` | `-0.08949503565` | `2.541635474` |
| Real $`b_0=1`$ | `0.04` | `1` | `-0.156048` | `0.008295381086` | `-0.01454128958` | `0.8208618555` |
| Real $`b_0=1`$ | `1.3` | `2` | `-2.238288` | `0` | `-1.835501033` | `2.071698709` |
| Real $`b_0=1`$ | `1.3` | `1` | `-0.156048` | `-0.2305864431` | `-0.08860826486` | `0.5202587236` |
| Imag $`b_0=i`$ | `0` | `2` | `0.351252` | `0` | `0.351252` | `0.3513359388` |
| Imag $`b_0=i`$ | `0` | `1` | `0.351792` | `0.00312` | `0.348672` | `0.351792` |
| Imag $`b_0=i`$ | `0.04` | `2` | `0.351252` | `0` | `0.01404581545` | `0.3513901732` |
| Imag $`b_0=i`$ | `0.04` | `1` | `0.351792` | `0.0001246351776` | `0.01394276977` | `0.3518357115` |
| Imag $`b_0=i`$ | `1.3` | `2` | `0.351252` | `0` | `0.3308109665` | `0.4122774647` |
| Imag $`b_0=i`$ | `1.3` | `1` | `0.351792` | `-0.0007778258504` | `0.3319820253` | `0.4035561586` |

---

## 6. Tier III — Exclusions, Negative Controls, and Consolidated `OPEN` Ledger

Every negative control and rejected strengthening established across Packages 326–329 is enforced quantitatively in Tables 1–13 and audited by `verify_paper_lxxxvii.py`:

- **Package 326 exclusions (`packet_326/REJECTED.md`):** (i) An exact finite-window helical harmonic return does not certify a bound carrier (attained by smoothly truncated dispersing free waves, Theorem 2.1); (ii) early finite-window records do not rule out late exterior feeding even with identical global $`(E, Q, \mathbf{P}, \mathbf{M}, H_{\mathrm{Hopf}})`$ and first energy moments (mirror-pair equatorial counterexample, Theorem 2.1); (iii) massless phase and massive latitude do not share the same Huygens exterior shell (massive interior kernel, Theorem 2.2; reversed Clifford orientation $`J \mapsto -J`$ fails by $`\ge 2a^2 = 0.125`$, Table 2); (iv) small step-to-step changes do not guarantee global temporal coherence over an interval; and (v) a positive nonlinear cone-defect lower bound does not by itself localize where along $`[0, T]`$ non-free evolution occurred, nor does it prove carrier stability or charge sign.
- **Package 327 exclusions (source `packet_327/REJECTED.md` SHA-256 pinned in `manifest.json`):** (i) Three spatially independent kicks do not fix full inertia when contaminated by internal-action coupling $`D_4 = \eta D_\parallel`$ ($`H_2 = H + hh^{\mathsf{T}}`$ matches the entire upper-left $`3 \times 3`$ block $`C_{1:3,1:3}`$ to $`\le 1.666 \times 10^{-16}`$, Table 5); (ii) central recording does not fix total initial kick without certifying an identical exterior (exact full $`\mathcal{L}_0`$ far-slice counterexample, Table 4); (iii) rigid tilt does not always shift a fixed-aperture centroid in the tilt direction (thin-ring sign flip from $`+2.25`$ to $`-3.75`$ for $`R > b`$, Table 6); (iv) zero net outgoing momentum does not eliminate boundary angular-momentum flux arms (Theorem 3.2, Table 7); and (v) a single finite-window secant cannot certify asymptotic stability or curvature sign under slow continuous/oscillatory modes ($`\phi = 0.001`$, Table 5).
- **Package 328 exclusions (source `packet_328/REJECTED.md` SHA-256 pinned in `manifest.json`):** (i) Period symmetry plus $`\Omega`$-conservation does not fix the sign of $`R`$ for a single arbitrary phase in the lower band (Case 3: $`R(b) = -3 < 0 < +0.75 = R(ib)`$ while $`\overline{R} = -1.125 < 0`$, Table 9; and above-band Case 8 yields $`\overline{R} = +0.64 > 0`$); (ii) even-difference averaging of $`\pm b`$ does not cancel conjugate-channel interference without launching the separate quadrature probe $`ib`$; (iii) zero recoil $`(D = 0, R = 0)`$ does not preclude nonzero phase-gradient displacement $`f_X`$ (Theorem 4.2); (iv) pairwise reciprocity alone does not guarantee a common linear derivative ($`g_1 = g_2 = e_1`$, $`h_1 = 2e_1`$, $`h_2 = 2e_1 + e_2`$); and (v) exact $`\overline{R} = 0`$ on one low-frequency probe does not imply all-angle transparency or absence of interaction.
- **Package 329 exclusions (`packet_329/REJECTED.md`):** (i) Axial counter-wave delay $`A`$ alone does not determine the sign of $`Q`$ (matched $`A = 0.377857571`$ profiles P1 with $`Q = -6.188720914`$ and P5 with $`Q = +0.09446439276`$, Tables 10–11); (ii) general rays are not completely sign-free (strict one-sided charge signs hold on each side of $`b = 1/a^2`$, Theorem 5.1); (iii) intensity alone cannot read $`Q`$ (transmission has unit modulus for both signs; negative delay relative to the rotor speed $`s`$ does not violate unit Minkowski causality); (iv) recurrence of a single visible coordinate does not imply full state periodicity, and $`\pm b`$ alone do not supply two independent inputs for the differential clock test; (v) the charge-isolating angle relies on the 1+1 equatorial traveling-layer geometry and does not apply inside the nonlinear double-overlap region; and (vi) weak-probe readability does not prove stability of a closed finite-work 3D soliton (whose transverse closure remains open).

*Table 14. Consolidated Tier-III `OPEN` ledger across Packages 326–329 (all 16 open dynamical and analytical problems: `packet_326..328/OPEN.md` verified verbatim inside `PAPER_LXXXVII_PRIMARY_INPUTS.zip`, and `packet_329/OPEN.md` omitted for strict zero-archive-tag hygiene with exact source SHA-256 `5ca5a305dcb360289d1f8e6440b9a9ecdc6463d0cb8d75bf0b26c4268de76a84` pinned in `manifest.json` `excluded_paths`).*

| ID | Package | Archive Source | Open Problem Summary | Status |
|---|---|---|---|---|
| `OPEN-326.1` | 326 | `packet_326/OPEN.md` | Late-to-late two-window nonlinear cone-defect test on widened grids with exterior residual and moving-boundary flux separation | `OPEN` |
| `OPEN-326.2` | 326 | `packet_326/OPEN.md` | Sharp gradient-consistent and azimuthally restricted two-window operator norm and necessity of initial half-turn parity | `OPEN` |
| `OPEN-326.3` | 326 | `packet_326/OPEN.md` | Independent late-time grid verification and exterior-region separation for the nonlinear latitude-source extension bound | `OPEN` |
| `OPEN-326.4` | 326 | `packet_326/OPEN.md` | Robust nonzero-error power law exactly at the threshold $`\lvert b\rvert = \nu_0`$ and global existence of a stable nonlinear autonomous carrier | `OPEN` |
| `OPEN-327.1` | 327 | `packet_327/OPEN.md` | Multi-input rank-controlled longitudinal + transverse reciprocity experiment in a fixed unperturbed frame with direct frequency-response check | `OPEN` |
| `OPEN-327.2` | 327 | `packet_327/OPEN.md` | Full measurement of both momentum-flux moment arms, internal angular momentum, nested masks, and rotated-mask corrections | `OPEN` |
| `OPEN-327.3` | 327 | `packet_327/OPEN.md` | Global existence of a localized relative cycle, weighted rotational-tail admissibility, additional periodic zero modes, and uniform tangent growth | `OPEN` |
| `OPEN-327.4` | 327 | `packet_327/OPEN.md` | Resolution of the $`P = 0`$ zero-momentum dichotomy and independent speed-response probe at $`v = 0`$ where rotation creates no secular drift | `OPEN` |
| `OPEN-328.1` | 328 | `packet_328/OPEN.md` | Direct verification of full-state (field + momentum + exterior tail) recurrence and independent extraction of $`(v, T)`$ on localized ring evolutions | `OPEN` |
| `OPEN-328.2` | 328 | `packet_328/OPEN.md` | Decisive sub-threshold quadrature-pair phase-wave scattering test measuring complex outgoing amplitudes, $`J^\mu`$ balance, and massive conversion | `OPEN` |
| `OPEN-328.3` | 328 | `packet_328/OPEN.md` | Separating trapped-pair oscillations from near-threshold slow escape when finite-window symplectic deficit $`d_r`$ remains nonzero | `OPEN` |
| `OPEN-328.4` | 328 | `packet_328/OPEN.md` | Multi-impact-parameter reciprocity verification, smoothness of asymptotic scattering maps, and realization of nonzero transparent shift $`f_X`$ in full $`\mathcal{L}_0`$ | `OPEN` |
| `OPEN-329.1` | 329 | `manifest.json` (`packet_329/OPEN.md`, omitted) | Finite-width 3D closed-transverse equatorial-layer packet test tracking $`(T, Z_0)`$, illuminated-column charge, and edge-wave arrival breakdown | `OPEN` |
| `OPEN-329.2` | 329 | `manifest.json` (`packet_329/OPEN.md`, omitted) | Full two-shifted-probe experiment on an aging background separating symplectic deficit $`M`$, shift mismatch $`e`$, and radiating-control interference | `OPEN` |
| `OPEN-329.3` | 329 | `manifest.json` (`packet_329/OPEN.md`, omitted) | Existence of finite-work 3D non-equatorial solutions with nondispersive transfer and aperture-independent global $`Q`$ readout on clean exteriors | `OPEN` |
| `OPEN-329.4` | 329 | `manifest.json` (`packet_329/OPEN.md`, omitted) | Discrete wave subtraction, multi-grid refinement, and separation of visible-marker phase shifts from full-map evolution in discrete wave series | `OPEN` |

---
