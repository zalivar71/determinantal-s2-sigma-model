# Study LXXIX

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. Local notation, section and equation numbers belong to this study. Verify the action and the exterior in each argument. The common starting point is [A–C](../base/CORE.md). References to original tables and computations describe the source edition. A missing line is marked below.

## 1. Action, Field Kinematics, Symbol Conventions, and Verification Architecture

All dynamical, variational, spectral, and topological results in this monograph refer strictly to the unmodified, potential-free determinantal $`S^2`$ sigma-model action on four-dimensional Minkowski spacetime $`\mathbb{R}^{1,3}`$ (flat signature $`-+++`$, $`c = 1`$) with fixed dimensionless parameter $`\alpha \ge 0`$:

```math
\mathcal{L}_\alpha(N, \partial N) = F_\alpha(1) - F_\alpha(D), \qquad F_\alpha(D) = \frac{\sqrt{D} + \alpha D}{1 + 2\alpha} = l_\alpha\sqrt{D} + \beta D, \qquad l_\alpha = \frac{1}{1 + 2\alpha}, \qquad \beta = \alpha l_\alpha \in \bigl[0, \tfrac{1}{2}\bigr),
```

where $`N : \mathbb{R}^{1,3} \to S^2 \subset \mathbb{R}^3`$ is a smooth unit-vector field ($`\lvert N\rvert = 1`$) and the tangent-plane determinant on $`T_N S^2`$ is

```math
C = I + \sum_{i=1}^3 N_i N_i^{\mathsf{T}} - N_t N_t^{\mathsf{T}} = M_{\mathrm{sp}} - N_t N_t^{\mathsf{T}}, \qquad D = \det_{\tan}(C) = -\det\bigl(\eta + dN^{\mathsf{T}} dN\bigr) > 0.
```

Setting $`k_D(D) = 2 F'_\alpha(D) = l_\alpha/\sqrt{D} + 2\beta`$ and $`M_C = k_D(D)\,\mathrm{adj}(C)`$, the canonical momentum, Hamiltonian (energy density without background constant), momentum density, spatial stress tensor, and Noether $`SO(3)`$ charge and spatial current are

```math
\Pi = M_C N_t, \qquad h = \Pi \cdot N_t + F_\alpha(D), \qquad p_i = -\Pi \cdot N_i, \qquad \mathbf{q} = N \times \Pi, \qquad \mathbf{j}_i = -N \times M_C N_i.
```

The Euler–Lagrange equation is the $`T_N S^2`$-projection of $`\partial_t \Pi - \partial_i(M_C N_i) = 0`$, yielding exact local conservation laws $`\partial_t h + \partial_i p_i = 0`$ and $`\partial_t \mathbf{q} + \partial_i \mathbf{j}_i = 0`$. Relative to the uniform equatorial rotor $`N_\infty(t) = (\cos at, \sin at, 0)`$ of angular rate $`a \in (-1, 1)`$ ($`s = \sqrt{1 - a^2}`$, $`q_0 = a k_D(1 - a^2)`$, $`h_0 = a q_0 + F_\alpha(1 - a^2)`$; at $`\alpha = 0`$, $`q_0 = a/s`$ and $`h_0 = 1/s`$), the reduced work density and work flux are $`w = h - h_0 - a(q_3 - q_0)`$ and $`F_i = p_i - a j_{3i}`$, obeying $`\partial_t w + \partial_i F_i = 0`$. On $`D > 0`$, the Legendre map $`N_t \mapsto \Pi`$ is a global diffeomorphism for every finite $`\alpha \ge 0`$.

To prevent any symbol collision across Sections 1–6, every section-local quantity carries an explicit disambiguated symbol:
- **Global:** $`l_\alpha = (1 + 2\alpha)^{-1}`$, $`\beta = \alpha l_\alpha`$, $`k_D(D) = l_\alpha(D^{-1/2} + 2\alpha)`$, $`a \in (-1, 1)`$, $`s = \sqrt{1 - a^2}`$, $`q_0 = a k_D(1 - a^2)`$, $`w = h - h_0 - a(q_3 - q_0)`$, $`F_i = p_i - a j_{3i}`$.
- **Section 2 (Package 294, $`\alpha = 0`$, 1+1D):** characteristic unit vectors $`b_\pm = (\Pi \pm N_x)/\lvert\Pi \pm N_x\rvert`$, relative angle $`e^{i\theta} = b_+ \cdot b_- + i N \cdot (b_+ \times b_-)`$, winding degree $`d \in \mathbb{Z}`$, conformal coordinates $`(T, X)`$ ($`T = at, X = ax/s`$ on the plateau), sine-Gordon energy $`\mathcal{H} = \int[\tfrac{1}{2}(\theta_T^2 + \theta_X^2) + 1 - \cos\theta]\,dX`$, characteristic slopes $`A = (1 + p)/h, B = (1 - p)/h`$, kink orientation $`\eta = \pm 1`$ ($`d = -\eta`$), linear latitude probe wavenumber $`k`$, frequency $`\Omega = \sqrt{1 + k^2}`$, transmission/reflection $`\mathcal{T}(k), \mathcal{R}(k)`$, deficit-quantile asymmetry $`\delta\mathcal{A}_L`$, neutral-loop margin parameter $`\delta`$, encounter sum $`A_* + s`$.
- **Section 3 (Package 295, all finite $`\alpha \ge 0`$ and $`\alpha = 0`$ for edge/persistence PDEs):** active transverse dimension $`m \in \{1, 2\}`$, longitudinal/transverse derivatives $`Y = N_x, Z = N_y`$, canonical vs. velocity winding degrees $`d = \mathcal{D}(\Pi + Y, \Pi - Y)`$ and $`d_v = \mathcal{D}(V + Y, V - Y)`$, transverse matrix $`R_Z = k_D(C_\perp)(C_\perp I - Z Z^{\mathsf{T}})`$ ($`C_\perp = 1 + \lvert Z\rvert^2`$), patch parameters $`(\ell, R, \lambda, c, \eta)`$, bend curve $`L(\mathbf{y}) = c\lvert\mathbf{y}\rvert^2/2`$, local vertical-momentum kick $`\epsilon\chi`$, implicit determinant derivative factor $`R_* = S_0/[2(S_0 + 2\alpha D^{3/2})]`$.
- **Section 4 (Package 296, $`\alpha = 0`$, 1+1D):** two-centre height signs $`\sigma, \rho \in \{\pm 1\}`$, parity indicator $`\kappa = (1 + \sigma\rho)/2 \in \{0, 1\}`$, velocity $`v \in (0, 1)`$ (scattering), bounded frequency parameter $`u_0 > 0`$, scale $`r = \sqrt{1 - v^2}`$ (scattering) / $`1`$ (threshold) / $`\sqrt{1 + u_0^2}`$ (bounded), reduced coordinates $`Y = X/r`$, $`z = v T/r`$ or $`z_0 = u_0 T/r`$, current densities $`I = (n \times n_T)_3`$, $`K = (n \times n_X)_3`$, $`f = 1 - I`$, centre coordinate $`X_c = r L`$, separation $`R_{\mathrm{sep}} = 2sr\lvert L\rvert/a`$, early neutral slice $`T = T_i(X)`$, $`U = T_i'`$, $`M_{\mathrm{sl}} = I + K U`$, front-subtracted 1-form $`\mathcal{J} = f\,dX - K\,dT`$, mixed functional $`\Delta O = O_1 - O_0`$, station parameter $`A_* = v^2\cosh^2 Y`$, fast-front charge $`Q_{3f} = 2r`$.
- **Section 5 (Package 297, $`\alpha = 0`$, planar + transverse wavenumber $`q`$):** bounded-core parameters $`r = \sqrt{1 + u_0^2}`$, inverse width $`k = 1/r`$, frequency $`\omega = u_0/r`$, period $`P = 2\pi/\omega`$, physical transverse wavevector $`q`$ ($`m_q = s\lvert q\rvert/a`$), graph-metric functions $`L = (1 + A_+ A_- - C_+ C_-)/(2 C_+ C_-)`$, $`F = L + S^2`$, $`L_0 = s^2/a^2`$, $`b_0 = (L + 1)/L`$, symplectic pairings $`I_\pm, J_\pm`$, leading Floquet multiplier $`\rho_* = e^{P\lambda}`$, physical growth rate $`\Gamma(q) = a\lambda`$, asymptotic growing form $`\Lambda_q`$, odd window readout $`\mathcal{R}_n`$.

Throughout this monograph, three epistemic tiers are strictly separated:
- **Tier I (Exact Continuum Theorems, Theorems 2.1–5.2):** Every winding-conservation and local-concentration inequality, sharp rotor-speed criterion, compensating-front infimum, linear-probe asymmetry law, transverse-edge index and fold birth/collapse law, zero-excess work-path construction, finite-time persistence theorem, exact two-centre field/acceleration/neutral-slice/remote-moment theorem, and full non-periodic front-transfer bending-instability theorem is derived strictly inside unmodified $`\mathcal{L}_\alpha`$ with complete hypotheses and explicit limit orders.
> [Line omitted in this extract.]
- **Tier III (Exclusions, Negative Controls, and `OPEN` Ledger, Section 6 & Table 17):** Every rejected hypothesis, preserved rejected numerical attempt (`packet_296/raw/first.json`), negative control, limit-order caveat, and all `16` open dynamical problems across Packages 294–297 are recorded transparently with verified `packet_294..297/OPEN.md` archive paths inside `PAPER_LXXIX_PRIMARY_INPUTS.zip`.

---

<a id="p294"></a>
## 2. Relative Characteristic Winding, Neutral-Start Rotor Threshold, and Local Probe Readout (Package 294)

### Tier I — Exact Continuum Results

**Theorem 2.1 (Relative Characteristic Winding, Forced Interior Work Concentration, and Sharp Neutral-Start Rotor Threshold at $`\alpha = 0`$):**
*Fix $`\alpha = 0`$, one active spatial coordinate $`x \in \mathbb{R}`$ (all charges, momentum, and work per unit transverse area), and the uniform equatorial rotor $`N_\infty(t) = (\cos at, \sin at, 0)`$ with $`0 < a < 1`$, $`s = \sqrt{1 - a^2}`$, $`q_0 = a/s`$. For smooth initial data matching $`N_\infty`$ outside a compact interval, set $`Y = N_x`$, $`h^2 = 1 + \lvert Y\rvert^2 + \lvert\Pi\rvert^2 + p^2`$, $`A = (1 + p)/h`$, $`B = (1 - p)/h`$, and whenever $`\lvert\Pi \pm Y\rvert > 0`$ everywhere define the oriented characteristic unit vectors and integer winding degree:*

```math
b_\pm = \frac{\Pi \pm Y}{\lvert\Pi \pm Y\rvert}, \qquad C + i S = b_+ \cdot b_- + i\,N \cdot (b_+ \times b_-) = e^{i\theta}, \qquad d = \frac{1}{2\pi}\int_{\mathbb{R}} (C S_x - S C_x)\,dx \in \mathbb{Z}.
```

*Then:*

1. *(Invariance, global graph smoothness, and sine-Gordon energy.) The integer $`d`$ is independent of any meridional frame choice, invariant under spatial inversion $`x \mapsto -x`$ and proper $`SO(3)`$ target rotations, and reverses sign under target reflection $`N_3 \mapsto -N_3`$ (which fixes $`N_\infty`$ and all axial densities and fluxes). Under the relaxed global-graph condition*

```math
-1 < A, B < 1, \qquad \min A + \min B > 0,
```

   *the conformal graph map $`(\sigma_x = h, \sigma_t = -p, x_\sigma = (A + B)/2, x_t = (A - B)/2)`$ and rescaled characteristic coordinates $`d\xi' = \sqrt{1 - A^2}\,d(t + \sigma)/a`$, $`d\zeta' = \sqrt{1 - B^2}\,d(t - \sigma)/a`$, $`T = a(\xi' + \zeta')/2`$, $`X = a(\xi' - \zeta')/2`$ remain globally regular with $`D > 0`$ for all $`t \in \mathbb{R}`$. The angle $`\theta(T, X)`$ obeys the exact intrinsic sine-Gordon law with conserved finite energy*

```math
\theta_{TT} - \theta_{XX} + \sin\theta = 0, \qquad \mathcal{H} = \int_{\mathbb{R}}\left[\tfrac{1}{2}(\theta_T^2 + \theta_X^2) + 1 - \cos\theta\right]dX < \infty,
```

   *and on the post-separation plateau ($`A = B = s`$, $`X = ax/s + \mathrm{const}`$, $`T = at + \mathrm{const}`$) both angle components and work density are read directly from $`N`$ and the full Noether vectors $`(\mathbf{q}, \mathbf{j})`$: $`C = (s^2\lvert\mathbf{q}\rvert^2 - \lvert\mathbf{j}\rvert^2)/a^2`$, $`S = 2s\,N \cdot (\mathbf{q} \times \mathbf{j})/a^2`$, $`w\,dx = a(1 - (\mathbf{e}_3 \times n)\cdot n_T)\,dX = -a\,\delta q_3\,dx`$.*
2. *(Non-exportability of $`d`$, forced local interior work concentration, and zero infimum across data.) Along any fixed-width strip around the escaping lightlines $`X = \pm T + c`$, finiteness of $`\mathcal{H}`$ and the uniform continuity modulus $`\sqrt{2\mathcal{H}\lvert\Delta X\rvert}`$ force $`(C, S) \to (1, 0)`$ uniformly as $`T \to \infty`$; hence the entire winding $`2\pi d`$ remains trapped inside the plateau between the fronts. Whenever $`d \neq 0`$, every sufficiently late slice contains an interior point $`X_*`$ with $`\theta(T, X_*) \equiv \pi \pmod{2\pi}`$ arbitrarily far from both fronts, giving the forced local window and global interior lower bounds (with $`r_w = \pi^2/(18\mathcal{H})`$, and $`W_{\mathrm{mid}} = a(Q_R + Q_L)`$ for zero initial axial excess):*

```math
\liminf_{t \to \infty}\ \sup_{\text{interior window}}\int_{\lvert x - x_*\rvert \le s r_w/a} w\,dx \ge \frac{\pi^2 a}{18\mathcal{H}} > 0, \qquad W_{\mathrm{mid}}\,\mathcal{H} \ge 32 a(\sqrt{2} - 1)^2 d^2.
```

   *These bounds depend on the specific history's $`\mathcal{H}`$: rescaling an equatorial neutral loop $`(u, g)(x) \mapsto (u, g)(x/\delta)`$ preserves $`d`$, $`P = 0`$, pointwise $`q_3 = q_0`$, and the graph reserves while multiplying $`W`$ by $`\delta \downarrow 0`$, so $`d \neq 0`$ carries **no** universal positive work floor across initial data (and Theorem 2.1(2) does not assert a single permanent trajectory or limit shape).*
3. *(Sharp rotor-speed existence boundary for pointwise neutral starts.) Within the class of smooth compact perturbations of $`N_\infty`$ having pointwise $`q_3(0, x) = q_0`$ and $`\lvert\Pi \pm Y\rvert > 0`$ everywhere, there exists at least one globally smooth ($`D > 0`$) evolution with $`d \neq 0`$ **if and only if***

```math
0 < \lvert a\rvert < \frac{\sqrt{3}}{2} \qquad \Longleftrightarrow \qquad s = \sqrt{1 - a^2} > \frac{1}{2},
```

   *(and simultaneously with $`P = 0`$ and matched asymptotic phases). Necessity: $`d \neq 0`$ forces a point with $`b_+ = -b_-`$, hence $`Y \parallel \Pi`$ and $`\lvert Y\rvert > \lvert\Pi\rvert \ge q_0`$, giving $`\min(A, B) < (1 - q_0^2)/(1 + q_0^2) = 2s^2 - 1`$; when this characteristic encounters the unperturbed opposite characteristic $`s`$, $`x_\sigma = (A + B)/2`$ hits zero before meeting if $`2s^2 - 1 + s \le 0`$ ($`s \le 1/2`$). Sufficiency: for $`s > 1/2`$, the two-segment equatorial loop $`u = (q_0 + \delta)(1 - \cos\lambda)/2`$, $`g = \epsilon\delta\sin\lambda`$ (with $`g = 0`$ return segment scaled by $`-\delta`$ over $`1/\delta`$) satisfies $`\min A + \min B \to 2s^2 - 1 + s > 0`$ as $`\delta \downarrow 0`$, verified rigorously off-grid (for sufficiently small $`\delta > 0`$ satisfying $`V < q_0`$, $`\beta_0 + \arctan V < \pi/2`$, and $`U < \tan(2\beta_0)`$ when $`2\beta_0 < \pi/2`$) by the analytic lower bound $`\min A \ge \min(s, \cos(\beta_0 + \arctan U)) - \delta^2/2`$, $`\min B \ge \cos(\beta_0 + \arctan V) - \delta^2/2`$ ($`\beta_0 = \arctan q_0, U = q_0 + \delta, V = \delta U`$) and exact encounter value $`A_* + s = \cos(\beta_0 + \arctan U) + s`$.*

**Theorem 2.2 (Exact Pole-Crossing Kink with Compensating Free Fronts and Scale-Invariant Local Probe Asymmetry at $`\alpha = 0`$):**
*Fix $`\alpha = 0`$, $`0 < a < 1`$, $`T = at`$, $`X = ax/s`$, $`t_1 = \tanh X`$, $`r_k = \mathrm{sech} X`$, $`u = (\cos T, \sin T, 0)`$, $`v = \partial_T u`$, $`b = \mathbf{e}_3`$. For both orientations $`\eta = \pm 1`$, the unique (up to translation and frame) minimizer of the auxiliary sine-Gordon functional $`\mathcal{H} \ge 8\lvert d\rvert`$ in $`\lvert d\rvert = 1`$ reconstructs the exact global plateau solution*

```math
n = t_1 u + \eta r_k b, \qquad m = r_k u - \eta t_1 b, \qquad n_T = t_1 v, \qquad n_X = r_k m, \qquad \sqrt{D} = \frac{s^2 + a^2 r_k^2}{s}, \qquad h = \frac{1}{s}, \qquad p = 0,
```

*carrying $`d = -\eta`$, identical axial deficit $`\delta q_3 = -(a/s) r_k^2`$, $`Q = -2\mathbf{e}_3`$, $`E = P = 0`$, $`W = 2a`$ (with fraction $`\tanh L`$ inside $`\lvert X\rvert \le L`$), and opposite central transverse currents $`j(t, 0) = -\eta a v`$ (passing through the pole $`N = \eta b`$ where $`q_3 = 0`$, hence not pointwise neutral). Then:*

1. *(Exact global compensation by free fronts and unattained work infimum.) Substituting $`x = s\sigma + (H_A(\xi) - H_B(\zeta))/2`$, $`T = at + (G_A(\xi) + G_B(\zeta))/2 + T_0`$, $`X = a\sigma + (G_A(\xi) - G_B(\zeta))/2 + X_0`$ ($`\xi = t + \sigma, \zeta = t - \sigma`$, $`H_i' = i - s, G_i' = \sqrt{1 - i^2} - a`$, $`0 < A, B < 1`$) yields an exact single global map with identical asymptotic rotors and global subtracted $`P = 0, \mathbf{Q} = 0`$ if and only if $`E_A = E_B = e`$, $`g_A = 2 - 2ae + \Delta`$, $`g_B = 2 - 2ae - \Delta`$ for an admissible odd phase lift $`\Delta = (2j + 1)\pi`$ ($`j \in \mathbb{Z}`$), giving forced opposite front charges $`Q_{3A} = 1 + \Delta/2`$, $`Q_{3B} = 1 - \Delta/2`$ and strict energy threshold $`e > a(1 + \lvert\Delta\rvert/2)`$ (with unattained infimum work $`2a(1 + \lvert\Delta\rvert/2)`$ in lift sector $`\Delta`$). In particular, for the minimal positive phase lift $`\Delta = +\pi`$ (with $`Q_{3A}`$ and $`Q_{3B}`$ swapped for $`\Delta = -\pi`$),*

```math
Q_{3A} = 1 + \frac{\pi}{2}, \qquad Q_{3B} = 1 - \frac{\pi}{2}, \qquad e > a\left(1 + \frac{\pi}{2}\right), \qquad \inf W_{\mathrm{tot}} = 2a\left(1 + \frac{\pi}{2}\right) \text{ (unattained)},
```

   *where $`2a(1 + \pi/2)`$ is the unattained infimum across all admissible odd lifts, reversing the phase lift ($`\Delta \mapsto -\Delta`$) swaps $`(Q_{3A}, Q_{3B})`$ at fixed $`d`$, and flipping $`d = -\eta`$ leaves both front charges completely unchanged.*
2. *(Identical reflectionless far scattering versus signed local deficit-quantile asymmetry.) On the exact kink, a weak linear latitude probe $`\delta n = U m + V v`$ with zero incoming $`(h, p)`$-wave and unit left-incoming amplitude $`Z = e^{ikX - i\Omega T}`$ ($`k > 0, \Omega = \sqrt{1 + k^2}`$) has unique tangent solution*

```math
U = \eta\frac{1 - ik t_1}{1 + ik} Z, \qquad V = -\eta\frac{i\Omega r_k}{1 + ik} Z, \qquad \mathcal{T}(k) = \frac{ik - 1}{ik + 1}, \qquad \mathcal{R}(k) = 0,
```

   *so far-field transmission phase, delay, polarization, and reflection vanish identically as discriminators of $`\eta = -d`$ (and pure phase-wave probes are likewise blind to $`\eta`$). Locally, $`(s/a)\delta q_3 = -(r_k U)_X`$ and $`\delta j_3 = a(r_k U)_T`$; tracking the three integral deficit levels $`D(X) = 1 - \tanh L, 1, 1 + \tanh L`$ ($`L > 0`$, continued from $`-L, 0, L`$) yields the shift- and scale-invariant asymmetry $`\mathcal{A}_L = (X_+ + X_- - 2 X_0)/(X_+ - X_-)`$ with exact linear response*

```math
\delta\mathcal{A}_L = \frac{\eta\,e^{-i\Omega T}}{1 + ik}\,\frac{1 - \cosh L\cos(k L) - k\sinh L\sin(k L)}{L}.
```

   *The real bracket is strictly negative throughout $`0 < k L \le \pi/2`$ (and strictly positive at $`k L = \pi`$), so for any non-trivial smooth compact-band wavepacket $`0 < k_1 \le k \le k_2`$ with $`k_2 L \le \pi/2`$, the real correlation of $`\delta\mathcal{A}_L(T)`$ with the freely propagated input at the centre has strict sign $`-\eta = d`$ (allowing orientation-free comparison of two kinks via their cross-correlation sign $`d_1 d_2`$). By contrast, an arbitrary moving partition $`X = \epsilon h(T)`$ with $`h = -U(0)`$ (zero projection onto $`u`$) cancels $`\delta Q_{3,\mathrm{right}}`$ identically, and the time-integrated first-order axial current through $`X = 0`$ over a complete packet passage vanishes.*

### Tier II — Primary-JSON Verified Numerical Certificates (Tables 1–4)

*Table 1. Pointwise axially neutral equatorial loops of Theorem 2.1 (`packet_294/raw/controls.json`, key `seeds`, $`L = 1`$, $`n = 256`$ Gauss nodes per segment, all `6` rows across $`a \in \{0.4, 0.55\}`$ and $`\varepsilon \in \{-1, 0, 1\}`$). Across all `36` seed runs ($`L \in \{0.25, 1, 4\}`$, $`n \in \{128, 256\}`$), winding and zero-momentum residuals satisfy $`\le 1.610 \times 10^{-14}`$, interior work balance $`W - W_R - W_L = a(Q_R + Q_L)`$ satisfies $`\le 1.741 \times 10^{-15}`$, grid/sign agreement satisfies $`\le 7.158 \times 10^{-11}`$, exact $`L`$-scaling error is `0`, angle-integral scaling error is $`\le 2.532 \times 10^{-16}`$, and both lower bounds $`\mathcal{H} \ge 8\lvert d\rvert`$ and $`W_{\mathrm{mid}}\mathcal{H} \ge 32a(\sqrt{2}-1)^2 d^2`$ hold strictly.*

| $`a`$ | $`\varepsilon`$ | $`d`$ | $`W`$ | $`\mathcal{H}`$ | $`Q_L`$ | $`Q_R`$ | $`W_{\mathrm{mid}}`$ |
|---|---|---|---|---|---|---|---|
| `0.4` | `-1` | `-1` | `0.1140402631` | `158.648079` | `0.01667131772` | `0.1156737856` | `0.05293804133` |
| `0.4` | `0` | `0` | `0.1427837228` | `143.4158424` | `0.03018768154` | `0.1468439639` | `0.07081265817` |
| `0.4` | `1` | `1` | `0.1140402631` | `158.648079` | `0.01667131772` | `0.1156737856` | `0.05293804133` |
| `0.55` | `-1` | `-1` | `0.2533220254` | `105.4140105` | `0.0251559176` | `0.1745441043` | `0.1098350121` |
| `0.55` | `0` | `0` | `0.2989522268` | `95.24736097` | `0.04555121809` | `0.2215778451` | `0.1469209848` |
| `0.55` | `1` | `1` | `0.2533220254` | `105.4140105` | `0.0251559176` | `0.1745441043` | `0.1098350121` |

*Table 2. Exact compensating-front kink family of Theorem 2.2(1) (`packet_294/raw/controls.json`, key `comp`, $`n = 128`$ Gauss nodes, all `8` rows across $`a \in \{0.4, 0.8\}`$, energy factor $`e / [a(1 + \pi/2)] \in \{1.5, 3\}`$, and phase-lift orientation $`\pm 1`$). Across all `16` rows ($`n \in \{64, 128\}`$), front-integral residuals satisfy $`\le 1.855 \times 10^{-12}`$, `64`-vs-`128` grid agreement satisfies $`\le 1.877 \times 10^{-12}`$, global budget closure $`Q_{3A} + Q_{3B} = 2, W_A + W_B + 2a = 2e`$ satisfies $`\le 5.028 \times 10^{-12}`$, and all `8` core quadratures (`cores`) match Theorem 2.2 within $`\le 2.732 \times 10^{-14}`$ (grid agreement $`\le 4.582 \times 10^{-14}`$).*

| $`a`$ | Factor | Lift | $`\delta`$ | $`E_A = E_B`$ | $`Q_{3A}`$ | $`Q_{3B}`$ | $`W_A`$ | $`W_B`$ | Margin |
|---|---|---|---|---|---|---|---|---|---|
| `0.4` | `1.5` | `1` | `0.137172282` | `1.542477796` | `2.570796327` | `-0.5707963268` | `0.5141592654` | `1.770796327` | `0.03739842119` |
| `0.4` | `1.5` | `-1` | `0.137172282` | `1.542477796` | `-0.5707963268` | `2.570796327` | `1.770796327` | `0.5141592654` | `0.03739842119` |
| `0.4` | `3` | `1` | `0.137172282` | `3.084955592` | `2.570796327` | `-0.5707963268` | `2.056637061` | `3.313274123` | `0.03739842119` |
| `0.4` | `3` | `-1` | `0.137172282` | `3.084955592` | `-0.5707963268` | `2.570796327` | `3.313274123` | `2.056637061` | `0.03739842119` |
| `0.8` | `1.5` | `1` | `0.2145003696` | `3.084955592` | `2.570796327` | `-0.5707963268` | `1.028318531` | `3.541592654` | `0.2434681207` |
| `0.8` | `1.5` | `-1` | `0.2145003696` | `3.084955592` | `-0.5707963268` | `2.570796327` | `3.541592654` | `1.028318531` | `0.2434681207` |
| `0.8` | `3` | `1` | `0.2145003696` | `6.169911184` | `2.570796327` | `-0.5707963268` | `4.113274123` | `6.626548246` | `0.2434681207` |
| `0.8` | `3` | `-1` | `0.2145003696` | `6.169911184` | `-0.5707963268` | `2.570796327` | `6.626548246` | `4.113274123` | `0.2434681207` |

*Table 3. Sharp neutral-start rotor-speed boundary $`s > 1/2`$ of Theorem 2.1(3) (`packet_294/raw/threshold.json`, all `7` rows, including both the rejected coarse $`\delta = 1/16`$ loop and the refined $`\delta = 1/1024`$ positive-reserve loop at $`s = 0.501`$). Across all `7` loops, analytic lower-sum and encounter identities match within $`\le 2.772 \times 10^{-16}`$, $`\min A`$ matches $`A_*`$ within $`\le 7.347 \times 10^{-17}`$, phase-step agreement is $`\le 4.432 \times 10^{-12}`$, and final-pair winding equals `1` within $`\le 1.111 \times 10^{-16}`$ with max angular step $`< \pi/2`$.*

| $`s`$ | $`\delta`$ | Lower Sum Bound | Encounter $`A_* + s`$ | $`n_1`$ | $`n_2`$ | Max Step 1 | Max Step 2 |
|---|---|---|---|---|---|---|---|
| `0.8` | `0.0625` | `1.007170331` | `1.042535625` | `256` | `512` | `0.1620542346` | `0.08142664669` |
| `0.6` | `0.0625` | `0.2233967979` | `0.2991009105` | `256` | `512` | `0.2709502571` | `0.1378739823` |
| `0.51` | `0.015625` | `0.003367634244` | `0.02666249367` | `256` | `512` | `1.093537167` | `0.6456020667` |
| `0.501` | `0.0625` | `-0.1134139667` | `-0.01018335976` | `256` | `512` | `0.3434645579` | `0.1761431251` |
| `0.5` | `0.0625` | `-0.1166651934` | `-0.01311571042` | `256` | `512` | `0.3436175811` | `0.1764255202` |
| `0.49` | `0.0625` | `-0.1490225039` | `-0.04222947129` | `256` | `512` | `0.3556158968` | `0.1816913994` |
| `0.501` | `0.0009765625` | `0.001327084435` | `0.002789543797` | `4096` | `8192` | `0.9490463828` | `0.6026239834` |

*Table 4. Scale- and shift-invariant local deficit-quantile probe asymmetry $`\delta\mathcal{A}_L`$ of Theorem 2.2(2) (`packet_294/raw/controls.json`, key `probes`, left-incoming $`k > 0`$, $`a = 0.4`$, left cutoff $`X = -16`$, all `18` rows across $`\eta = \pm 1`$, $`k \in \{0.5, 1, 2\}`$, $`L \in \{0.4, 1, \pi/k\}`$; reversed incidence $`k < 0`$ and cutoff $`X = -12`$ are also verified across all `24` probe datasets). Note the strict sign flip $`\mathrm{sgn}(\mathrm{Re}\,\delta\mathcal{A}_L) = -\eta = d`$ throughout $`0 < k L \le \pi/2`$ and deliberate sign reversal at $`k L = \pi`$. Across all `24` runs, nonlinear PDE residual satisfies $`\le 4.146 \times 10^{-14}`$, linear tangent PDE residual satisfies $`\le 3.427 \times 10^{-11}`$, local current residual satisfies $`\le 9.344 \times 10^{-13}`$, centre flux residual satisfies $`\le 9.388 \times 10^{-13}`$, far transmission/reflection residual satisfies $`\le 7.198 \times 10^{-13}`$, deficit-cut residual satisfies $`\le 2.041 \times 10^{-12}`$, and asymmetry shape error satisfies $`\le 3.479 \times 10^{-10}`$.*

| $`\eta`$ | $`k`$ | $`L`$ | $`\mathrm{Re}\,\delta\mathcal{A}_L`$ | $`\mathrm{Im}\,\delta\mathcal{A}_L`$ | Spread |
|---|---|---|---|---|---|
| `1` | `0.5` | `0.4` | `-0.2006496894` | `0.1003248447` | `3.921529884e-07` |
| `1` | `0.5` | `1` | `-0.5087131115` | `0.2543565557` | `8.631873325e-07` |
| `1` | `0.5` | `6.283185307` | `34.21790041` | `-17.10895021` | `0.002630118949` |
| `1` | `1` | `0.4` | `-0.194610104` | `0.194610104` | `5.204577924e-07` |
| `1` | `1` | `1` | `-0.4113138654` | `0.4113138654` | `8.406161906e-07` |
| `1` | `1` | `3.141592654` | `2.004071607` | `-2.004071607` | `8.180960981e-06` |
| `1` | `2` | `0.4` | `-0.1712508701` | `0.3425017403` | `6.685472115e-07` |
| `1` | `2` | `1` | `-0.09901334361` | `0.1980266872` | `8.643857714e-07` |
| `1` | `2` | `1.570796327` | `0.4468024809` | `-0.8936049617` | `1.852700848e-06` |
| `-1` | `0.5` | `0.4` | `0.2006496894` | `-0.1003248447` | `3.921529884e-07` |
| `-1` | `0.5` | `1` | `0.5087131115` | `-0.2543565557` | `8.631873325e-07` |
| `-1` | `0.5` | `6.283185307` | `-34.21790041` | `17.10895021` | `0.002630118949` |
| `-1` | `1` | `0.4` | `0.194610104` | `-0.194610104` | `5.204577924e-07` |
| `-1` | `1` | `1` | `0.4113138654` | `-0.4113138654` | `8.406161906e-07` |
| `-1` | `1` | `3.141592654` | `-2.004071607` | `2.004071607` | `8.180960981e-06` |
| `-1` | `2` | `0.4` | `0.1712508701` | `-0.3425017403` | `6.685472115e-07` |
| `-1` | `2` | `1` | `0.09901334361` | `-0.1980266872` | `8.643857714e-07` |
| `-1` | `2` | `1.570796327` | `-0.4468024809` | `0.8936049617` | `1.852700848e-06` |

---

<a id="p295"></a>
## 3. Transverse-Edge Zero-Index Laws, Smooth Winding Release, Zero-Excess Work Path, and Local Current Probe (Package 295)

### Tier I — Exact Continuum Results

**Theorem 3.1 (Transverse-Edge Index Law, Smooth Winding Birth/Collapse at Identical Global Budgets, and Zero-Excess Fixed-Work Path for All Finite $`\alpha \ge 0`$):**
*Fix any finite $`\alpha \ge 0`$, $`0 < a < 1`$, longitudinal axis $`x \in \mathbb{R}`$, and $`m \in \{1, 2\}`$ open transverse coordinates $`\mathbf{y} \in \mathbb{R}^m`$ ($`V = N_t, Y = N_x, Z = N_y`$). On each complete $`x`$-slice, define both the canonical winding $`d = \mathcal{D}(\Pi + Y, \Pi - Y)`$ and the velocity winding $`d_v = \mathcal{D}(V + Y, V - Y)`$. Then:*

1. *(Transverse-edge zero-index law and curvature-driven zero motion.) For $`V = \pm Y`$ at $`m = 1`$, $`D = C_\perp = 1 + \lvert Z\rvert^2`$ and $`\Pi = \pm R_Z Y`$ with $`R_Z = k_D(C_\perp)(C_\perp I - Z Z^{\mathsf{T}})`$ (for $`m = 2`$, $`R_Z = k_D(\det M_\perp)\,\mathrm{adj}\,M_\perp`$, $`M_\perp = I + \sum Z_i Z_i^{\mathsf{T}}`$); by strict Legendre convexity, $`d_v = \mathcal{D}(\Pi + R_Z Y, \Pi - R_Z Y)`$ coincides with $`d`$ whenever $`Z = 0`$ (for all $`\alpha \ge 0`$) but can differ when $`Z \neq 0`$. Across simple zeros between slices $`y_1 < y_2`$:*

```math
d(y_1) - d(y_2) = \sum_{\Pi - Y = 0}\mathrm{ind}(\Pi - Y) - \sum_{\Pi + Y = 0}\mathrm{ind}(\Pi + Y),
```

   *forcing any finite-width patch with $`d \neq 0`$ to carry boundary zeros with zero net index sum (specifically two opposite-index points for $`m = 1`$ and a ring of zeros for $`m = 2`$ in the symmetric single-peak patch construction of (2) below) even while $`N`$ remains smooth, contractible, and $`H = 0`$. At $`\alpha = 0`$ (for $`m = 1`$), the exact zero-locus equations for $`B = \Pi - Y`$ (at $`B = Z = 0`$) and $`U = V - Y`$ (at $`U = 0`$, arbitrary $`Z`$) are driven directly by transverse curvature:*

```math
(\nabla_t + v\nabla_x) B = \frac{\nabla_y Z}{1 + \lvert Y\rvert^2} \quad \left(v = \frac{1 - \lvert Y\rvert^2}{1 + \lvert Y\rvert^2}\right), \qquad \bigl[(1 + b_u)\nabla_t + (1 - b_u)\nabla_x - 2 c_u\nabla_y\bigr] U = C_\perp^{-1}\nabla_y Z,
```

   *where $`b_u = \lvert Y\rvert^2 - (Y \cdot Z)^2/C_\perp`$ and $`c_u = (Y \cdot Z)/C_\perp`$.*
2. *(Balanced finite patch, smooth fold birth/collapse at identical global budgets, and zero work infimum.) On the smooth compact contractible equatorial data ($`X = (x - L(\mathbf{y}))/\ell`$, $`F = M_0\rho(\mathbf{y}) f(X)`$, $`\phi = \ell F`$, $`N = (\cos\phi, \sin\phi, 0)`$, $`u = \phi_x`$, $`\Pi = q_0 e_\phi + g\mathbf{e}_3`$, $`g = \eta F u`$, $`M_0 = q_0(1 + \lambda)`$, $`\lvert\lambda\rvert < 1/10`$, compactly supported odd $`f`$ with unique interior zero at $`X = 0`$ ($`f > 0`$ on $`X > 0`$ inside its support), $`f'(0) = 1, \min f' > -1/1.1`$, and compactly supported radial $`\rho \ge 0`$ attaining its unique strict global maximum $`1`$ at $`\mathbf{y} = 0`$ with $`\rho(\mathbf{y}) = 1 - \lvert\mathbf{y}\rvert^2/R^2 + O(\lvert\mathbf{y}\rvert^4)`$ and staying bounded strictly below $`1`$ outside every neighborhood of the origin), pointwise $`q_3 = q_0`$, global $`\mathbf{Q} = 0`$, global $`\mathbf{P} = 0`$, and total angular momentum of excess momentum vanishes. Setting $`m_0 = M_0\rho(\mathbf{y})`$,*

```math
d = -\eta\,\mathbf{1}_{m_0 > q_0}, \qquad d_v = -\eta\,\mathbf{1}_{m_0 l_\alpha(2\alpha + (1 + \lvert\nabla_\perp L\rvert^2 m_0^2)^{-1/2}) > q_0},
```

   *so for $`2\alpha\lambda < 1`$ a linear tilt $`L(y) = s_{\mathrm{tilt}} y`$ with sufficiently large slope $`\lvert s_{\mathrm{tilt}}\rvert`$ extinguishes $`d_v`$ across the entire patch where $`d \neq 0`$ persists (e.g., $`L' = 2`$ at the Table 5 parameter point). As $`\ell \downarrow 0`$ at fixed $`(R, \rho, L, \lambda)`$, $`D`$ stays uniformly positive and $`W(\ell) = O(\ell) \downarrow 0`$ (zero work infimum at fixed patch width and zero global $`\mathbf{Q}, \mathbf{P}`$). Taking $`L(\mathbf{y}) = c\lvert\mathbf{y}\rvert^2/2`$ ($`c \neq 0`$), reversing $`c \mapsto -c`$ preserves all global budgets $`(E, W, \mathbf{Q}, \mathbf{P})`$ and the initial functions $`(d, d_v)`$ identically (whereas reversing $`\eta \mapsto -\eta`$ preserves $`(E, W, \mathbf{Q}, \mathbf{P})`$ while flipping the sign of non-zero $`(d, d_v)`$), yet the exact PDE at the fold event ($`t = x = \lvert\mathbf{y}\rvert = \lambda = 0`$, $`D = 1`$) gives $`\partial_t q_3 / q_0 = -m c`$ and reduced implicit-zero expansions*

```math
b_d = -\lambda - m c t + \frac{\lvert\mathbf{y}\rvert^2}{R^2} + o\bigl(\lvert\lambda\rvert + \lvert t\rvert + \lvert\mathbf{y}\rvert^2\bigr), \qquad b_v = -\lambda - m c t + \left(\frac{1}{R^2} + \frac{l_\alpha c^2 q_0^2}{2}\right)\lvert\mathbf{y}\rvert^2 + o\bigl(\lvert\lambda\rvert + \lvert t\rvert + \lvert\mathbf{y}\rvert^2\bigr),
```

   *yielding smooth collapse or birth times $`t_{d,*}, t_{v,*} = -\lambda/(m c) + O(\lambda^2)`$ (sharing the same leading term, while exact times at $`\lambda \neq 0`$ may differ at $`O(\lambda^2)`$; total disappearance of $`d, d_v`$ on the entire plane/volume with $`D > 0`$ everywhere for small $`\lambda > 0, c < 0`$; expansion for $`\lambda > 0, c > 0`$; smooth birth from $`d = 0`$ for $`\lambda < 0, c > 0`$).*
3. *(Exact fixed-work path between opposite windings.) Setting $`L = 0`$ at any fixed $`R, \alpha \ge 0, a \in (0, 1)`$ ($`m \in \{1, 2\}`$) and any prescribed $`W_* > 0`$, since $`\partial_\ell w = k_D(D)(1 - V_3^2)\ell M_0^2 f^2\lvert\nabla_\perp\rho\rvert^2 \ge 0`$ and the inner integral is strictly positive at $`\ell = 0`$, total work $`W(\ell)`$ increases strictly from $`0`$ to $`\infty`$. Deforming $`\lambda`$ from small positive to small negative, flipping $`\eta \to -\eta`$ through $`0`$ while $`\lvert u\rvert < q_0`$, restoring $`\lambda`$, and adjusting $`\ell`$ smoothly by the implicit function theorem connects $`d = +1`$ through $`d = 0`$ to $`d = -1`$ through regular $`D > 0`$ compact data at **exact constant** $`W = W_*`$, $`\mathbf{Q} = \mathbf{P} = 0`$, and pointwise $`q_3 = q_0`$ (zero excess work barrier in data space; this does not construct a single dynamical trajectory reversing $`d`$). The same holds for any finite bend $`c`$ at sufficiently small $`W_* > 0`$.*

**Theorem 3.2 (Arbitrary Finite-Time Persistence via Wide Transverse Support at $`\alpha = 0`$ and Signed Local Axial-Current Probe for All Finite $`\alpha \ge 0`$):**

1. *(Arbitrary finite-time survival without universal upper lifetime bound at $`\alpha = 0`$.) For $`\alpha = 0`$, $`c = 0`$, $`0 < \lambda < 1/10`$, $`q_0^2(1 + \lambda) < 1`$, fixed $`\ell`$, and $`m \in \{1, 2\}`$ with scaled transverse variable $`z = \mathbf{y}/R`$, for **every** prescribed finite $`T > 0`$ there exists $`R_0(T) < \infty`$ such that for all $`R \ge R_0(T)`$ the exact free evolution remains globally smooth on $`[0, T]`$ with both $`d`$ and $`d_v`$ retaining a non-empty interior patch whose simple boundary drifts by at most $`O_T(R^{-1})`$ in physical $`\lvert\mathbf{y}\rvert`$ ($`O_T(R^{-2})`$ in $`\lvert z\rvert`$, proved by local hyperbolic energy estimates on $`H^{m_s+1} \times H^{m_s}`$ balls, $`m_s \ge 7`$, around the exact 1D-parametric profile $`N^0(t, x, z)`$ whose PDE residual is $`O(R^{-2})`$). Replacing the inner profile by a smooth wide-support cutoff of the Theorem 2.2(1) kink-with-fronts (ramping $`\Pi \to 0`$ on an intermediate buffer, contracting $`N`$ stereographically at $`\Pi = 0`$, and restoring $`\Pi`$ so $`\lvert\Pi \cdot Y\rvert < 1`$ holds uniformly) reproduces the exact finite-window local probe signal $`\delta\mathcal{A}_L`$ of Theorem 2.2(2) inside the central domain of dependence prior to edge arrival. Because $`R`$ is chosen **after** $`T`$ (with total work growing like transverse volume $`R^m`$), this establishes no uniform in $`T`$ perpetual retention at fixed finite $`W`$.*
2. *(Budget-neutral local axial-current probe and outside-patch false positive for all $`\alpha \ge 0`$.) Replacing $`g \mapsto g + \epsilon\chi`$ with $`\chi = C(y) u`$ ($`C`$ smooth, bounded, odd in $`y`$, e.g. $`\tanh(y/R)`$) on the balanced patch of Theorem 3.1(2) with $`\rho, L`$ even in $`y`$ (for $`m = 2`$, even under the reflection flipping $`C`$) preserves pointwise $`q_3 = q_0`$, global $`\mathbf{Q} = 0`$, local momentum $`\mathbf{p}`$, and equal total energy for $`\pm\epsilon`$ and $`\pm\eta`$ (with $`O(\epsilon^2)`$ positive work increment). Along the ridge $`x = L(y)`$ ($`g = 0`$, $`S_0 = 1 + u^2 + \lvert\nabla_\perp\phi\rvert^2`$, $`R_* = S_0/[2(S_0 + 2\alpha D^{3/2})]`$), the exact initial axial-charge rate is*

```math
\frac{\partial_t\delta q_3}{\chi} = -\eta\,\frac{2(1 - R_*)\,u\,\lvert\nabla\phi\rvert^2}{\ell\,k_D(D)\,S_0^2}
```

   *(for $`\alpha = 0`$, $`2(1 - R_*)/(k_D S_0^2) = (1 + q_0^2)/h^3`$ and $`D = S_0/(1 + q_0^2)`$). For $`u > 0, \chi \neq 0`$ (points with $`\chi = 0`$ are excluded from the quotient), the prefactor is strictly positive for every $`\alpha \ge 0`$: its sign equals $`-\eta = d`$ inside the patch ($`u > q_0`$), **and stays non-zero with the same sign** on adjacent outer slices $`0 < u < q_0`$ where $`d = d_v = 0`$ (and remains regular at the boundary $`u = q_0`$ where $`d`$ is undefined). Thus this local probe reads the local internal-velocity orientation $`-\eta`$ rather than certifying the integer degree $`d`$ alone.*

### Tier II — Primary-JSON Verified Numerical Certificates (Tables 5–8)

*Table 5. Canonical ($`d`$) versus velocity ($`d_v`$) winding degrees on finite-patch $`x`$-slices (`packet_295/raw/controls.json`, key `degrees`, $`a = 0.6`$, $`\lambda = 0.06`$, $`c = 1`$, $`\eta = -1`$, finest grid $`n = 512`$, all `8` rows across $`\alpha \in \{0, 0.04\}`$, $`y \in \{0.1, 0.3\}`$, natural slope $`L' = y`$ vs. linear tilt $`L' = 2`$). Notice the exact counterexample at $`y = 0.1, L' = 2`$, where $`d = 1`$ while $`d_v = 0`$ for both $`\alpha = 0`$ and $`\alpha = 0.04`$. Across all `32` degree series, momentum-inversion residuals satisfy $`\le 8.882 \times 10^{-16}`$ and integer degree errors satisfy $`\le 6.662 \times 10^{-16}`$.*

| $`\alpha`$ | $`y`$ | Slope $`L'`$ | $`n`$ | $`d`$ | $`d_v`$ | Max Angle Step |
|---|---|---|---|---|---|---|
| `0` | `0.1` | `0.1` | `512` | `1` | `1` | `0.2779949521` |
| `0` | `0.1` | `2` | `512` | `1` | `0` | `0.2656842449` |
| `0` | `0.3` | `0.3` | `512` | `0` | `0` | `0.2548170766` |
| `0` | `0.3` | `2` | `512` | `0` | `0` | `0.2548170766` |
| `0.04` | `0.1` | `0.1` | `512` | `1` | `1` | `0.2650682609` |
| `0.04` | `0.1` | `2` | `512` | `1` | `0` | `0.2619146873` |
| `0.04` | `0.3` | `0.3` | `512` | `0` | `0` | `0.2512103` |
| `0.04` | `0.3` | `2` | `512` | `0` | `0` | `0.2512103` |

*Table 6. Fold-event initial axial rate $`\partial_t q_3 / q_0 = -m c`$ and transverse curvature coefficients of Theorem 3.1(2) at $`\lambda = 0`$ (`packet_295/raw/controls.json`, key `fold`, $`\eta = 1`$, Richardson-extrapolated from $`h \in \{0.002, 0.001\}`$, all `8` rows across $`\alpha \in \{0, 0.04\}`$, $`c = \pm 1`$, $`m \in \{1, 2\}`$). Across all `16` fold runs ($`\eta = \pm 1`$), meeting-point residuals satisfy $`\le 1.111 \times 10^{-16}`$, initial-rate error satisfies $`\le 2.778 \times 10^{-12}`$, curvature error satisfies $`\le 4.853 \times 10^{-10}`$, and longitudinal velocity-gradient error is `0`.*

| $`\alpha`$ | $`c`$ | $`m`$ | $`\partial_t q_3 / q_0`$ | $`d`$ Curv./2 | $`d_v`$ Curv./2 |
|---|---|---|---|---|---|
| `0` | `-1` | `1` | `1` | `0.999999999` | `1.28125` |
| `0` | `-1` | `2` | `2` | `0.9999999993` | `1.281249999` |
| `0` | `1` | `1` | `-1` | `0.999999999` | `1.28125` |
| `0` | `1` | `2` | `-2` | `0.9999999993` | `1.281249999` |
| `0.04` | `-1` | `1` | `1` | `1` | `1.252757773` |
| `0.04` | `-1` | `2` | `2` | `1` | `1.252757773` |
| `0.04` | `1` | `1` | `-1` | `1` | `1.252757773` |
| `0.04` | `1` | `2` | `-2` | `1` | `1.252757773` |

*Table 7. Local vertical-momentum probe response $`\partial_t\delta q_3 / \chi`$ of Theorem 3.2(2) (`packet_295/raw/controls.json`, key `probe`, $`c = 1`$, all `8` rows across $`\alpha \in \{0, 0.04\}`$, $`\eta = \pm 1`$, $`y \in \{0.1, 0.3\}`$). At $`y = 0.3`$ (outside the patch, $`d = 0`$), the signed current response persists with the same sign as inside ($`y = 0.1, d = -\eta`$), demonstrating why local readout alone does not certify non-zero winding. Across all `16` probe runs, implicit $`D`$ residual satisfies $`\le 1.692 \times 10^{-16}`$, speed residual satisfies $`\le 2.173 \times 10^{-16}`$, component probe error satisfies $`\le 5.938 \times 10^{-10}`$, combined divergence error satisfies $`\le 6.793 \times 10^{-10}`$, and reflection-antisymmetry error is `0`.*

| $`\alpha`$ | $`\eta`$ | $`y`$ | $`d`$ | Current Div. Rate | Analytic Formula |
|---|---|---|---|---|---|
| `0` | `-1` | `0.1` | `1` | `0.1900379249` | `0.1900379241` |
| `0` | `-1` | `0.3` | `0` | `0.1662942182` | `0.166294218` |
| `0` | `1` | `0.1` | `-1` | `-0.1900379249` | `-0.1900379241` |
| `0` | `1` | `0.3` | `0` | `-0.1662942182` | `-0.166294218` |
| `0.04` | `-1` | `0.1` | `1` | `0.1949712148` | `0.1949712149` |
| `0.04` | `-1` | `0.3` | `0` | `0.1704341787` | `0.1704341791` |
| `0.04` | `1` | `0.1` | `-1` | `-0.1949712148` | `-0.1949712149` |
| `0.04` | `1` | `0.3` | `0` | `-0.1704341787` | `-0.1704341791` |

*Table 8. Balanced-patch work scaling $`W(\ell) = O(\ell)`$ and second-order probe work increment $`\Delta W`$ at $`\varepsilon = +0.01`$ (`packet_295/raw/controls.json`, key `budgets`, $`c = 1`$, $`\eta = 1`$, $`\lambda = 0.06`$, finest Gauss grid $`n = 128`$, all `4` $`(\alpha, \ell)`$ slices; work per unit inactive length). Across all `24` budget series ($`c = \pm 1`$, kick $`\in \{0, \pm 0.01\}`$), root-Hamiltonian error satisfies $`\le 4.441 \times 10^{-16}`$, zero global $`\mathbf{Q}, \mathbf{P}`$ residuals satisfy $`\le 8.666 \times 10^{-16}`$, $`E = W`$ residual satisfies $`\le 3.955 \times 10^{-16}`$, quadrature convergence satisfies $`\le 1.049 \times 10^{-8}`$, $`c \mapsto -c`$ equal-energy residual satisfies $`\le 6.483 \times 10^{-17}`$, opposite-kick symmetry satisfies $`\le 1.297 \times 10^{-16}`$, and the sampled minimum determinant across all Package 295 series is `0.64`.*

| $`\alpha`$ | $`\ell`$ | $`n`$ | $`W`$ | $`W/\ell`$ | Probe $`\Delta W`$ ($`\varepsilon = +0.01`$) |
|---|---|---|---|---|---|
| `0` | `1` | `128` | `0.7127223522` | `0.7127223522` | `2.114524863e-06` |
| `0` | `0.25` | `128` | `0.1057197706` | `0.4228790825` | `5.400163186e-07` |
| `0` | `0.0625` | `128` | `0.02523271989` | `0.4037235182` | `1.352002381e-07` |
| `0.04` | `1` | `128` | `0.6846145341` | `0.6846145341` | `2.079675445e-06` |

---

<a id="p296"></a>
## 4. Exact Two-Centre Neutral Histories, Deficit-Centre Acceleration, and Remote Front/Moment Readout (Package 296)

### Tier I — Exact Continuum Results

**Theorem 4.1 (Exact Two-Centre Scattering, Threshold, and Bounded Periodic Histories and Deficit-Centre Acceleration Without Momentum Force at $`\alpha = 0`$):**
*Fix $`\alpha = 0`$, one active spatial axis $`x \in \mathbb{R}`$, $`0 < a < 1`$, $`s = \sqrt{1 - a^2}`$, and plateau coordinates $`T = at, X = ax/s`$ ($`h = 1/s, p = 0`$, $`I = (n \times n_T)_3`$, $`K = (n \times n_X)_3`$, $`f = 1 - I`$, $`q_3 - q_0 = -(a/s) f`$, $`j_3 = -a K`$, $`w\,dx = a f\,dX`$). Then the exact unmodified $`\mathcal{L}_0`$ system $`\lvert n\rvert = 1, \lvert n_T \pm n_X\rvert = 1, n_{TT} - n_{XX} = -(1 - 2\lvert n_X\rvert^2) n`$ admits a three-regime exact two-centre family ($`n = A u + J e + Z b`$, $`u = (\cos T, \sin T, 0), e = u_T, b = \mathbf{e}_3`$) with $`\mathbf{Q} = -4r\mathbf{e}_3`$, $`W = 4ar`$, $`E = P = 0`$, and exact universal deficit factorization $`f = f_+ + f_-`$, $`K = \dot X_c(f_+ - f_-)`$ ($`f_\pm = \mathrm{sech}^2(Y \mp L), X_c = r L, Y = X/r`$):*

1. *(Ballistic scattering, $`0 < v < 1, r = \sqrt{1 - v^2} < 1`$, independent height signs $`\sigma, \rho = \pm 1`$, $`\kappa = (1 + \sigma\rho)/2`$.) Setting $`z = v T/r`$, $`C = \cosh Y`$, $`S = \sinh Y`$, $`c = \cosh z`$, $`l = \sinh z`$,*

```math
B = v^2 C^2 + l^2 + \kappa r^2, \qquad A = 1 - \frac{2 r^2(l^2 + \kappa)}{B}, \qquad J = -\frac{2 v r l c}{B}, \qquad Z = \frac{v r\bigl[\sigma\cosh(Y + z) + \rho\cosh(Y - z)\bigr]}{B},
```

   *setting $`P = B(A, J, Z)^{\mathsf{T}}`$, $`R(P) = (-P_2, P_1, 0)^{\mathsf{T}}`$, $`L_T = v\partial_z + r R`$, $`L_X = \partial_Y`$ (dropping $`R`$ on scalars), and defining the cleared-denominator rotating-frame derivative numerators $`P_i = B L_i P - P L_i B`$, $`P_{ii} = B L_i P_i - 2 P_i L_i B`$ (so $`n_i = P_i/(r B^2)`$, $`n_{ii} = P_{ii}/(r^2 B^3)`$ in the co-rotating frame), verified identically by exact integer-coefficient polynomial identities ($`P^{\mathsf{T}} P = B^2, P_T^{\mathsf{T}} P_X = 0, \lvert P_X\rvert^2 = 4 r^2 v^2 H_\kappa^2 B^2, \lvert P_T\rvert^2 = r^2 B^4 - \lvert P_X\rvert^2, P_{TT} - P_{XX} = -r^2(B^2 - 8 v^2 H_\kappa^2) P`$ with $`H_0 = C l, H_1 = S c`$, together with $`f = \partial_Y^2\log B`$ and $`K = -v\,\partial_Y\partial_z\log B`$). The total characteristic winding is $`d = -\sigma - \rho`$. Extracting the unordered centre position directly from the field density via $`X_c^2 = (\int X^2 f\,dX/\int f\,dX) - \pi^2 r^2/12`$ (or $`f(T, 0) = 2\mathrm{sech}^2 L`$) gives $`L_0 = \mathrm{arsinh}(\sinh z/v)`$ (opposite heights, passing through $`X_c = 0`$ at $`T = 0`$) and $`L_1 = \mathrm{arcosh}(\cosh z/v)`$ (equal heights, turning back at minimum gap $`2r\,\mathrm{arcosh}(1/v)`$). Both share identical free asymptotes $`\lvert X_c\rvert = v\lvert T\rvert - r\log v + o(1)`$ (identical asymptotic trajectory shift $`-2r\log v`$), yet opposite relative accelerations:*

```math
\ddot X_c = \begin{cases} -r\mathrm{sech}^2 L\tanh L & (\sigma\rho = -1), \\ +r\mathrm{csch}^2 L\coth L & (\sigma\rho = +1), \end{cases} \qquad \frac{d^2 x_{\mathrm{right}}}{dt^2} = 4 a s r\,\sigma\rho\,\exp\!\left(-\frac{a R_{\mathrm{sep}}}{s r}\right) + O\!\left(\exp\!\left(-\frac{2 a R_{\mathrm{sep}}}{s r}\right)\right),
```

   *at physical separation $`R_{\mathrm{sep}} = 2sr\lvert L\rvert/a`$. Throughout the entire plateau, physical momentum density $`p = 0`$ and spatial momentum flux $`(p^2 - 1)/h = -s`$ are **strictly background**: this acceleration reflects axial-deficit transport, not a mechanical momentum-recoil force.*
2. *(Logarithmic threshold $`r = 1`$ and bounded periodic pair $`r = \sqrt{1 + u_0^2} > 1`$.) Setting $`v^2 = 0`$ in the opposite-height branch ($`\kappa = 0`$) gives the exact logarithmic escape solution $`(A, J, Z) = (1 - 2 T^2/(\cosh^2 X + T^2), -2 T/(\cosh^2 X + T^2), 2\sigma T\sinh X/(\cosh^2 X + T^2))`$, $`L = \mathrm{arsinh}\,T`$, whose work leaves every fixed window as $`T \to \infty`$. Continuing to $`v^2 = -u_0^2 < 0`$ ($`u_0 > 0, r = \sqrt{1 + u_0^2} > 1, z_0 = u_0 T/r`$) yields the real smooth bounded periodic solution*

```math
B_* = u_0^2\cosh^2 Y + \sin^2 z_0, \qquad (A, J, Z) = \left(1 - \frac{2 r^2\sin^2 z_0}{B_*},\ -\frac{2 u_0 r\sin z_0\cos z_0}{B_*},\ \frac{2\sigma u_0 r\sinh Y\sin z_0}{B_*}\right),
```

   *with $`L = \mathrm{arsinh}(\sin z_0/u_0)`$, $`\lvert X_c\rvert \le r\,\mathrm{arsinh}(1/u_0)`$, co-rotating period $`2\pi r/(a u_0)`$ (half-period for $`f`$), exact winding $`d = 0`$, and uniform window work fraction $`[\tanh(M - L) + \tanh(M + L)]/2`$. Across all three opposite-height regimes, $`\dot X_c^2 - r^2\mathrm{sech}^2(X_c/r) = 1 - r^2`$ separates ballistic escape ($`r < 1`$), logarithmic escape ($`r = 1`$), and bounded recurrence ($`r > 1`$).*

**Theorem 4.2 (Pointwise Axially Neutral Early-Slice Preparation, Fast-Front Fate Readout, and Finite-Station Mixed Moment Readout at $`\alpha = 0`$):**
*Embedding any solution $`n(T, X)`$ of Theorem 4.1 into the general conformal characteristic coordinates $`dx = (A_+ d\xi - A_- d\zeta)/2`$, $`dT = (C_+ d\xi + C_- d\zeta)/2`$, $`dX = (C_+ d\xi - C_- d\zeta)/2`$ ($`0 < A_\pm < 1, C_\pm = \sqrt{1 - A_\pm^2}`$) with an even initial curve $`T = T_i(X)`$, $`U = T_i'`$, $`M_{\mathrm{sl}} = I + K U`$, enforces pointwise axial neutrality $`q_3(0, x) = q_0`$ and global $`P = 0, \mathbf{Q} = 0`$ via*

```math
\tan m = \frac{q_0}{M_{\mathrm{sl}}}, \qquad \tan b_1 = \frac{q_0 U}{M_{\mathrm{sl}}}, \qquad \frac{d\sigma_0}{dX} = \frac{1}{\sin m\cos b_1}, \qquad W_{\mathrm{all}} = E_{\mathrm{all}} = \int_{\mathbb{R}} \frac{\sqrt{M_{\mathrm{sl}}^2 + q_0^2}\sqrt{1 + q_0^2 U^2/M_{\mathrm{sl}}^2} - M_{\mathrm{sl}}/s}{q_0}\,dX
```

*(the corrected Jacobian factor $`1/\cos b_1 = \sqrt{1 + q_0^2 U^2/M_{\mathrm{sl}}^2}`$ replacing the rejected first-attempt factor $`\sqrt{1 + q_0^2 U^2}`$), provided the strict regularity reserves $`M_{\mathrm{sl}} > 0, \lvert U\rvert < 1, q_0^2\lvert U\rvert < M_{\mathrm{sl}}^2`$ hold everywhere on $`\mathbb{R}`$. Then:*

1. *(Common-rotor existence across all three regimes and external fast-front readout.) Solving $`U = K/2`$ from $`T_i(0) = -T_0`$ ($`T_0`$ large for ballistic/threshold, $`T_i(0) = -\pi r/(4 u_0)`$ for bounded) satisfies all three regularity reserves globally on a **common rotor** ($`0 < q_0 < v^2/2`$ for the scattering branch, sufficiently small fixed $`u_0 > 0`$ in the bounded branch, and sufficiently small common $`q_0 > 0`$ for all three regimes simultaneously; moreover, adding a smooth compact plateau perturbation to $`U`$ in a quiet strip tunes all four preparations to any sufficiently large common total energy $`E_{\mathrm{all}}`$, showing total $`E`$ alone does not distinguish the regimes). After front separation ($`x \approx \pm s t`$), each symmetric fast front carries $`E_\pm = E_{\mathrm{all}}/2`$, positive work $`E_\pm - 2ar > 0`$, and exact axial excess $`Q_{3f} = a E_\pm + G_\pm/2 = 2r`$, reading out the interior fate within this exact family:*
   - $`Q_{3f} < 2`$: ballistic separation;
   - $`Q_{3f} = 2`$: logarithmic escape (work leaving every fixed window);
   - $`Q_{3f} > 2`$: spatially bounded periodic oscillation.
2. *(Front-subtracted mixed finite-station readout and vanishing infinity limit.) Subtracting the pure phase-front form $`q_0 dx - dX`$ isolates the exact 1-form $`\mathcal{J} = j_3 dt - (q_3 - q_0) dx - (q_0 dx - dX) = f\,dX - K\,dT = r\,d(\partial_Y\log B)`$, whose full-history integral $`\int_{-\infty}^\infty \mathcal{J} = 0`$ vanishes identically on every ballistic scattering station $`Y > 0`$. Forming the four-orientation mixed difference $`\Delta O = \tfrac{1}{2}(O_{++} + O_{--} - O_{+-} - O_{-+}) = O_1 - O_0`$ (canceling background and additive single-centre contributions) at synchronized $`(X, T)`$ gives for $`Y > 0`$ and $`A_* = v^2\cosh^2 Y`$:*

```math
\Delta\int_{T=0}^\infty \mathcal{J} = \frac{2 r^3\tanh Y}{A_* + r^2} > 0, \qquad \Delta\int_{-\infty}^\infty T\,\mathcal{J} = \frac{r^2}{v} A_*'\bigl[I_0(A_*) - I_0(A_* + r^2)\bigr] > 0, \qquad I_0(A) = \int_{-1}^1\frac{dp}{A + (1 - A)p^2}.
```

   *The first integral is a boundary/tail readout at $`T = 0`$; the full-history mixed first time moment requires no middle slice (and for neutral starts requires pushing $`T_i(0) \to -\infty`$ before sending $`Y \to \infty`$, specifically $`\lvert v T_i/r\rvert - 2Y \to +\infty`$), cleanly separating $`\sigma\rho = \pm 1`$ at every finite station $`Y > 0`$ while vanishing asymptotically as $`\frac{2r^4}{v A_*}[\log(4 A_*) - 1] + O_v(\log A_*/A_*^2)`$ as $`Y \to \infty`$ (zero persistent remote momentum flux).*

### Tier II — Primary-JSON Verified Numerical Certificates (Tables 9–13)

*Table 9. Exact integer-coefficient sparse polynomial verification of Theorem 4.1(1) (`packet_296/raw/polynomial.json`, both branches $`\kappa \in \{0, 1\}`$). All `9` polynomial defects (`4` norm/orthogonality identities, `3` Euler–Lagrange components, and `2` current-wedge identities) reduce identically to `0` monomials, while intentional corruption of the $`J`$-numerator produces non-zero polynomial defects on both branches.*

| Branch | $`\kappa`$ | Non-Zero Defects (of 9) | $`\lvert P^{\mathsf{T}} P\rvert`$ Terms | $`\lvert P_X\rvert^2`$ Terms | $`I`$ Wedge Terms | $`K`$ Wedge Terms |
|---|---|---|---|---|---|---|
| `through` | `0` | `0` | `6` | `18` | `10` | `3` |
| `turn` | `1` | `0` | `6` | `18` | `14` | `3` |

*Table 10. Finite-station mixed readout $`\Delta\int_0^\infty\mathcal{J}`$ and full-history mixed first time moment $`\Delta\int_{-\infty}^\infty T\mathcal{J}`$ of Theorem 4.2(2) (`packet_296/raw/controls.json`, key `stations`, $`v = 0.6`$, all `4` stations $`Y \in \{0.5, 2, 4, 6\}`$). Across all stations, total transfer and time-symmetry residuals are exact `0`, individual outgoing and first-moment errors satisfy $`\le 2.349 \times 10^{-13}`$ and $`\le 3.269 \times 10^{-13}`$, time-mesh spread satisfies $`\le 2.886 \times 10^{-13}`$, and mixed transfer / moment errors satisfy $`\le 6.129 \times 10^{-15}`$ / $`\le 6.118 \times 10^{-15}`$.*

| $`Y`$ | Nodes/Half | Mixed Outgoing $`\Delta\int_0^\infty\mathcal{J}`$ | Mixed First Moment $`\Delta\int T\mathcal{J}`$ |
|---|---|---|---|
| `0.5` | `128` | `0.431069025802` | `0.651459137092` |
| `2` | `128` | `0.172115309124` | `0.560058457364` |
| `4` | `256` | `0.00380263634397` | `0.0304245591486` |
| `6` | `256` | `6.99027105293e-05` | `0.000930081660005` |

*Table 11. Two-centre right-centre position $`X_c`$ and relative acceleration $`\ddot X_c`$ at $`v = 0.6`$ (`packet_296/raw/controls.json`, key `space`, positive times $`T \in \{4/3, 4\}`$, all `4` rows across `through` and `turn`; negative times and `limit`/`bound` slices $`T \in \{0, 2, 8\}`$ are also verified across all `14` space slices). Across all `14` slices, centre extraction error satisfies $`\le 4.546 \times 10^{-15}`$, total deficit error satisfies $`\le 3.371 \times 10^{-13}`$, second-moment error satisfies $`\le 1.356 \times 10^{-13}`$, current-moment error satisfies $`\le 2.396 \times 10^{-14}`$, space-mesh spread satisfies $`\le 3.764 \times 10^{-13}`$, Richardson acceleration error satisfies $`\le 3.473 \times 10^{-8}`$, bounded-period error is `0`, and co-rotating return residual satisfies $`\le 9.949 \times 10^{-16}`$.*

| Branch | $`T`$ | Right $`X_c`$ | $`\ddot X_c`$ |
|---|---|---|---|
| `through` | `1.33333333333` | `1.13999780511` | `-0.14732279352` |
| `through` | `4` | `2.80739150525` | `-0.00285434246609` |
| `turn` | `1.33333333333` | `1.27809030884` | `0.154667865626` |
| `turn` | `4` | `2.80992974444` | `0.00285658948348` |

*Table 12. Far-field asymptote recovery at $`z = +12`$ ($`v = 0.6`$; `packet_296/raw/controls.json` and preserved rejected `packet_296/raw/first.json`, key `far`, both scattering branches). The naive $`1 - I`$ extraction in `first.json` fails the $`10^{-7}`$ tolerance by catastrophic cancellation ($`\sim e^{-24}`$), whereas co-rotating $`f = Z^2 - A J_T + J A_T`$ achieves relative error $`\le 2.110 \times 10^{-8}`$ and algebraic cancellation (`stable`) achieves absolute error $`\le 1.934 \times 10^{-11}`$ against the exact common asymptote $`0.8(12 - \log 0.6) \approx 10.008660499`$.*

| Branch | Rejected `first.json` $`X_c`$ | Co-Rotating $`X_c`$ | Cancelled `stable` $`X_c`$ | Exact Asymptote |
|---|---|---|---|---|
| `through` | `10.0086619714` | `10.008660699` | `10.008660499` | `10.008660499` |
| `turn` | `10.0086599291` | `10.0086602668` | `10.008660499` | `10.008660499` |

*Table 13. Pointwise axially neutral early-slice preparations across all four two-centre regimes on a common rotor $`q_0 = 0.005`$ (`packet_296/raw/controls.json` and `packet_296/raw/first.json`, key `neutral`, cutoff $`X = 48`$, finest step, without energy-equalization plateau; off-grid global reserves across all $`X \in \mathbb{R}`$ are proved analytically in `packet_296/MARGIN.md`). Notice the exact fast-front charge hierarchy $`Q_{3f} = 1.6 < 2 = 2 < 2.06155281281`$ separating `through`/`turn`, `limit`, and `bound`, together with the preserved failure of the rejected old price formula vs. exact agreement of the corrected Jacobian formula ($`\le 8.982 \times 10^{-14}`$). Across all `4` regimes, ODE error satisfies $`\le 2.221 \times 10^{-16}`$, graph/neutrality/unitarity residuals satisfy $`\le 3.109 \times 10^{-15}`$, direct-energy preservation vs. `first.json` satisfies $`\le 2.081 \times 10^{-15}`$, slice-mesh spread satisfies $`\le 2.637 \times 10^{-7}`$, global $`\mathbf{Q}, P`$ residuals satisfy $`\le 2.297 \times 10^{-13}`$, left/right symmetry satisfies $`\le 2.115 \times 10^{-16}`$, energy split satisfies $`\le 2.005 \times 10^{-13}`$, and front-charge balance satisfies $`\le 2.947 \times 10^{-14}`$.*

| Regime | $`1/\Delta X`$ | $`\min D`$ | Min Reserve | Direct $`E`$ | Rejected Old Price | Corrected Price | Left $`Q_{3f}`$ | Inner $`W`$ |
|---|---|---|---|---|---|---|---|---|
| `through` | `16` | `0.999975000625` | `0.0325194011012` | `0.0348661998766` | `0.0329190459863` | `0.0348661998766` | `1.6` | `0.0159998000037` |
| `turn` | `16` | `0.999975000623` | `0.0325193977558` | `0.0348662005399` | `0.0329190466941` | `0.0348662005399` | `1.6` | `0.0159998000037` |
| `limit` | `64` | `0.999974996466` | `0.000167190207648` | `0.138381504327` | `0.137559922455` | `0.138381504327` | `2` | `0.0199997500047` |
| `bound` | `64` | `0.99997492702` | `0.000475904577979` | `0.113250307779` | `0.112061570558` | `0.113250307779` | `2.06155281281` | `0.0206152704388` |

---

<a id="p297"></a>
## 5. Transverse Bending Instability of the Bounded Pair Transferred Through Both Escaping Neutral Fronts (Package 297)

### Tier I — Exact Continuum Results

**Theorem 5.1 (Full-State Identification, Exact Graph-Metric Second Variation, and Spectral Gap Separation of the Bending Pole at $`\alpha = 0`$):**
*Fix $`\alpha = 0`$, $`0 < a < 1`$, $`s = \sqrt{1 - a^2}`$, $`u_0 > 0`$, $`r = \sqrt{1 + u_0^2}`$, $`k = 1/r`$, $`\omega = u_0/r`$, $`P = 2\pi/\omega`$, and transverse Fourier wavevector $`q`$ ($`m_q = s\lvert q\rvert/a`$) on any full non-periodic two-front history built over the bounded periodic core of Theorem 4.1(2) with smooth characteristics $`0 < A_\pm < 1`$ ($`C_\pm = \sqrt{1 - A_\pm^2}`$) whose deviations $`A_\pm - s`$ and derivatives decay exponentially (including in particular the pointwise neutral $`U = K/2`$ history of Theorem 4.2(1) in its small $`(u_0, q_0)`$ regime). Set $`L = (1 + A_+ A_- - C_+ C_-)/(2 C_+ C_-)`$, $`L_0 = s^2/a^2`$, $`\theta = 2\arctan[(k/\omega)\sin(\omega T)\mathrm{sech}(k X)]`$, $`C = \cos\theta`$, $`S = \sin\theta`$, $`F = L + S^2`$. Then:*

1. *(Exact state identification and quadratic graph Lagrangian.) At $`T = 0`$, the bounded periodic two-centre core has $`n = \mathbf{e}_1, n_X = 0, n_T = (0, 1 - 2\mathrm{sech}^2(k X), 2\sigma\mathrm{sech}(k X)\tanh(k X))`$, matching the exact flat oscillating breather state $`(N, \Pi)`$ identically (up to target reflection $`N_3 \mapsto -N_3`$). For a geodesic tangent variation $`V = v_1 e + v_2 h`$ ($`n_T = C e, n_X = S h, h = n \times e`$, $`u = D_T v = v_T + \theta_X J v`$, $`w = D_X v = v_X + \theta_T J v`$, $`J(v_1, v_2) = (-v_2, v_1)`$) at transverse mode $`e^{i q \cdot y}`$, the exact second variation of $`\mathcal{L}_0`$ and its Euler–Lagrange system on the **full** non-periodic neutral history are*

```math
2\ell = \lvert u\rvert^2 - \lvert w\rvert^2 + S^2 v_1^2 - C^2 v_2^2 + \frac{(C u_1 + S w_2)^2 - (C w_1 + S u_2)^2}{F} - \lvert q\rvert^2 v^{\mathsf{T}} B_q v, \qquad B_q = \mathrm{diag}(L + 1, L),
```

```math
D_T\pi + D_X\tau + \mathrm{diag}(-S^2, C^2) v + \lvert q\rvert^2 B_q v = 0, \qquad \pi = (B_q/F) u - (C S/F) J w, \qquad \tau = -(B_q/F) w + (C S/F) J u,
```

   *with strictly positive kinetic matrix $`B_q/F > 0`$, unit light-cone speed in $`X`$, exact tilted-slice covariant canonical momentum variation $`(\nabla_\epsilon\Pi)\,dx = \pi\,dX - \tau\,dT`$ (whose $`-\tau\,dT`$ flux term is mandatory in the general oblique-slice formula when $`A_+ \neq A_-`$, though $`\tau`$ may vanish for particular variations), and uniformly equivalent energy norms on physical $`t = \mathrm{const}`$ and $`T = \mathrm{const}`$ slices.*
2. *(Exact symplectic pairings and full-circle spectral gap on the periodic core.) On the constant-plateau periodic core ($`L = L_0`$), the odd/even zero and generalized modes $`Z_- = n_X`$, $`Z_+ = n_T - \mathbf{e}_3 \times n`$, $`G_-`$ (infinitesimal angle boost), $`G_+ = \partial_k n`$ satisfy $`l_- = -1, l_+ = -k/\omega^2`$, $`I_- = \Omega(Z_-, G_-) = 4/k > 0`$ (negative collective bending inertia $`I_-/l_- = -4/k < 0`$), $`I_+ = -4/k^2 < 0`$, and $`J_- = 4k > 0`$, giving $`\mu^2 - k^2 = 0`$ in the bending ($`-`$) sector and $`\mu^2 + k^3 J_+/(4\omega^2) = 0`$ in the phase ($`+`$) sector. Extending the resolvent bound uniformly across **all** arguments of $`\rho`$ on $`\lvert\rho\rvert \ge 1 + P k m_q / 4`$ proves that for every sufficiently small $`m_q > 0`$, the simple positive multiplier $`\rho_* = e^{P\lambda}`$ ($`\lambda = k m_q + o(m_q)`$) is the **unique** spectral point of the periodic monodromy $`M`$ in $`\lvert\rho\rvert \ge 1 + P k m_q / 4`$, with exponentially localized spectral projection $`\mathcal{P} = p_q \otimes l_q`$ and complementary gap bound*

```math
\|M^n\mathcal{Q}\| \le C_{m_q}\,e^{\lambda n P / 2}, \qquad \|M^n\| \le C_{m_q}\,e^{\lambda n P} \qquad (\mathcal{Q} = 1 - \mathcal{P}).
```

**Theorem 5.2 (Exact Single-Front Reduction, Transfer of Exponential Bending Growth Through Both Escaping Fronts, and Physical Window Readout at $`\alpha = 0`$):**
*Under the hypotheses of Theorem 5.1 on the full non-periodic neutral history with both escaping fronts:*

1. *(Exact auxiliary single-front wave reduction and uniform propagator bound.) On the full two-front history in each outer region $`\pm X \ge T/4`$ at large $`T > 0`$, the core angle $`\theta`$ and its derivatives together with the opposite characteristic's deviation ($`A_+ - s`$ on the right, $`A_- - s`$ on the left) are exponentially small ($`O(e^{-c T})`$), so the full linearized operator approaches the auxiliary isolated single-front operator obtained by setting $`\theta = 0`$ and replacing $`(A_+, C_+)`$ (respectively $`(A_-, C_-)`$) by $`(s, a)`$, leaving $`L = L_R(T - X)`$ (respectively $`L_L(T + X)`$) positive, bounded, and exponentially approaching $`L_0`$ at both ends. On this exact auxiliary single-front operator, setting $`b_0 = (L + 1)/L`$, $`\phi_0 = \sqrt{b_0}\,v_1`$ (amplitude weight mandatory: omitting $`\sqrt{b_0}`$ leaves an $`O(1)`$ first-derivative defect), and $`\phi_1 = v_2`$ decouples both polarizations identically into*

```math
4\partial_+\partial_- \phi_j + V_j(\zeta)\phi_j = 0, \qquad V_j(\zeta) = j + \lvert q\rvert^2 L(\zeta) \qquad (j = 0, 1).
```

   *For fixed $`q \neq 0`$, reparametrizing the single lightlike argument $`\zeta`$ by the antiderivative of $`V_j/(j + \lvert q\rvert^2 L_0)`$ maps each channel identically to a free constant-mass Klein–Gordon wave of mass $`\sqrt{j + \lvert q\rvert^2 L_0}`$ on a uniformly spacelike image of $`T = \mathrm{const}`$, giving the global-in-time uniform propagator bound $`\|\mathcal{U}_{R,L}(T_2, T_1)\| \le C_q`$ across all intervals.*
2. *(Asymptotic transfer through escaping fronts and front-charge growth-rate identity.) Combining the finite-block localization estimate $`\|(E_n^{(N)} - M^N)\mathcal{P}\| + \|\mathcal{P}(E_n^{(N)} - M^N)\| \le C_{q,N} e^{-\nu_q n P}`$, the domain-of-dependence three-part partition bound $`\|\mathcal{Q} E_n^{(N)} \mathcal{Q}\| \le e^{3\lambda N P / 4}`$ ($`n \ge n_0(q, N)`$), and geometric block assembly proves that for every sufficiently small fixed $`\lvert q\rvert > 0`$ there exists a **non-zero** continuous linear form $`\Lambda_q`$ on the full initial tangent state space $`\mathscr{E}`$ such that on slices $`T = n P`$ ($`n \to +\infty`$, free open-line Cauchy problem without walls)*

```math
V_n = \rho_*^n\,\Lambda_q(V_{\mathrm{in}})\,p_q + O_q\!\left(e^{(\lambda - \epsilon_q) n P}\|V_{\mathrm{in}}\|_{\mathscr{E}}\right) \qquad (\epsilon_q > 0),
```

   *with physical growth rate $`\Gamma(q) = a\lambda = \frac{s}{r}\lvert q\rvert + o(\lvert q\rvert)`$, laboratory period $`P_{\mathrm{lab}} = \frac{2\pi r}{a u_0}`$, per-cycle log-multiplier $`\log\rho_* = \frac{2\pi s}{a u_0}\lvert q\rvert + o(\lvert q\rvert)`$, and exact identity linking the remote fast-front charge $`Q_{3f} = 2r`$ of Theorem 4.2(1) to the bending instability slope:*

```math
\frac{Q_{3f}}{2 s}\lim_{\lvert q\rvert \downarrow 0}\frac{\Gamma(q)}{\lvert q\rvert} = 1.
```

3. *(Local physical window readout and exact fixed $`(E, P, \mathbf{Q})`$ torus perturbations.) For any smooth compact odd weight $`\chi`$ (non-negative and non-trivial on the right), the fixed physical window observable $`\mathcal{R}_n = \int \chi(ax/s + X_*)\,\delta q_3(t_n, x; q)\,dx`$ ($`t_n = (n P - T_*)/a`$) grows as $`\rho_*^{-n}\mathcal{R}_n \to C_q\Lambda_q(V_{\mathrm{in}})`$ with $`C_q \to 4k\int \chi(X)\tanh(k X)\mathrm{sech}^2(k X)\,dX > 0`$. The non-vanishing set $`\{\Lambda_q(V_{\mathrm{in}}) \neq 0\}`$ is open and dense (complement of a single closed hyperplane) in $`\mathscr{E}`$. On a periodic transverse torus, because the differential of $`(E, P_x, Q_1, Q_2, Q_3)`$ has exact rank `5` on 1D compact perturbations of the free two-front background, adding $`O(\varepsilon^2)`$ zero-harmonic corrections at $`t = 0`$ produces exact nonlinear initial data with strictly preserved global $`(E, P, \mathbf{Q})`$ and non-zero linear growth projection; on the open transverse plane, integrating over a narrow compact Fourier band around $`q`$ yields finite-norm exponential growth. Order of limits is essential: amplitude derivative $`\varepsilon \to 0`$ at fixed finite time first, then $`n \to \infty`$ at fixed $`q`$, then $`\lvert q\rvert \downarrow 0`$; linear growth rules out uniform-in-time Lipschitz stability without determining nonlinear saturation.*

### Tier II — Primary-JSON Verified Numerical Certificates (Tables 14–16)

*Table 14. Periodic-core symplectic pairings $`I_-, J_-`$ and long-wavelength bending-instability limits of Theorems 5.1–5.2 (`packet_297/raw/controls.json`, keys `core` and `front296`, finest Simpson/trapezoidal grid, all `3` parameter sets). For the third row ($`u_0 = 0.25, q_0 = 0.005`$), the independent left fast-front charge from Package 296 (`front296`) is `2.06155281281`, satisfying $`(Q_{3f}/(2s))(\Gamma/\lvert q\rvert) = 1`$ within $`\le 2.188 \times 10^{-14}`$ and $`Q_{3f} = -Q_{3,\mathrm{core}}/2`$ within $`\le 1.451 \times 10^{-16}`$. Across all `3` cores, period and orientation-reflection errors are `0`, initial-state error satisfies $`\le 5.505 \times 10^{-16}`$, co-rotating return error satisfies $`\le 2.327 \times 10^{-15}`$, $`I_-, J_-, Q_3, I_+`$ errors satisfy $`\le 1.414 \times 10^{-14}`$, $`\le 5.606 \times 10^{-14}`$, $`\le 4.634 \times 10^{-16}`$, $`\le 1.570 \times 10^{-14}`$, odd-window readout constant error satisfies $`\le 1.212 \times 10^{-16}`$, slope error satisfies $`\le 2.136 \times 10^{-14}`$, and core balance error satisfies $`\le 2.902 \times 10^{-14}`$.*

| $`a`$ | $`u_0`$ | Core $`Q_3`$ | $`I_-`$ | $`J_-`$ | $`\lim\,\Gamma/\lvert q\rvert`$ | $`\lim\,\log\rho_*/\lvert q\rvert`$ |
|---|---|---|---|---|---|---|
| `0.6` | `0.75` | `-5` | `5` | `3.2` | `0.64` | `11.1701072128` |
| `0.8` | `1.33333333333` | `-6.66666666667` | `6.66666666667` | `2.4` | `0.36` | `3.53429173529` |
| `0.00499993750117` | `0.25` | `-4.12310562562` | `4.12310562562` | `3.88057000058` | `0.970130373591` | `5026.54824574` |

*Table 15. Direct physical-graph second variation of $`\mathcal{L}_0`$ versus analytic quadratic form of Theorem 5.1(1) and tilted-slice canonical momentum flux correction $`-\tau\,dT`$ (`packet_297/raw/controls.json`, key `graph`, $`u_0 = 0.75`$, all `6` $`(A_+, A_-, T, X)`$ test points, Richardson-extrapolated from steps `0.004` and `0.002`). Across all `6` points, background Lagrangian density and determinant match $`-F`$ and $`(F/J)^2`$ within $`\le 2.810 \times 10^{-16}`$ and $`\le 2.777 \times 10^{-16}`$, Hessian error satisfies $`\le 2.064 \times 10^{-10}`$, covariant momentum variation error satisfies $`\le 1.936 \times 10^{-11}`$, and omitting the slice-tilt term on $`A_+ \neq A_-`$ introduces an $`O(1)`$ error up to `0.223270329697`.*

| $`A_+`$ | $`A_-`$ | $`T`$ | $`X`$ | $`D`$ | Direct 2nd Deriv. | Analytic Form | Max Tilt Shift |
|---|---|---|---|---|---|---|---|
| `0.8` | `0.8` | `0.7` | `0.4` | `1.20903711583` | `-0.455648343741` | `-0.455648344041` | `0` |
| `0.8` | `0.8` | `0` | `-1` | `0.64` | `-0.695763888799` | `-0.695763888889` | `0` |
| `0.55` | `0.9` | `0.7` | `0.4` | `1.24151591952` | `-0.330577734464` | `-0.330577734317` | `0.0746758025821` |
| `0.55` | `0.9` | `0` | `-1` | `0.608357145957` | `-0.567175085971` | `-0.567175085901` | `0.165217142098` |
| `0.92` | `0.44` | `0.7` | `0.4` | `1.25148507881` | `-0.297393487836` | `-0.297393487784` | `0.0976565780314` |
| `0.92` | `0.44` | `0` | `-1` | `0.599324373458` | `-0.532426141046` | `-0.532426141094` | `0.223270329697` |

*Table 16. Single-front decoupled wave PDE verification of Theorem 5.2(1) on $`L(\zeta) = L_0(1 + \tfrac{1}{2}\mathrm{sech}^2\zeta)`$ ($`a = 0.6, \zeta = T - X`$, `packet_297/raw/controls.json`, key `front`, phase channel $`j = 0`$, all `12` $`(\lvert q\rvert, p, T, X)`$ evaluations; latitude channel $`j = 1`$ has identical `ok` and `bare` residuals with exact `0` discrepancy). Across all `24` front evaluations, $`A_- \in (0, 1)`$ reconstruction error satisfies $`\le 3.832 \times 10^{-16}`$ and Richardson-extrapolated componentwise PDE residual satisfies $`\le 5.988 \times 10^{-9}`$, whereas omitting the phase-channel amplitude weight $`1/\sqrt{b_0}`$ leaves an $`O(1)`$ Euclidean-norm defect up to `0.1545635902`.*

| $`\lvert q\rvert`$ | $`p`$ | $`T`$ | $`X`$ | $`A_-`$ | Exact-Weight $`\max\lvert\mathrm{Res}\rvert`$ | Omitted-Weight $`\lVert\mathrm{Res}\rVert`$ |
|---|---|---|---|---|---|---|
| `0.13` | `-0.6` | `0.1` | `0.2` | `0.8919208265` | `2.51208e-10` | `0.03040970568` |
| `0.13` | `-0.6` | `0.8` | `-0.5` | `0.8325879328` | `4.34708e-10` | `0.1199378769` |
| `0.13` | `-0.6` | `1.2` | `1.7` | `0.8790146139` | `1.16143e-09` | `0.1289656383` |
| `0.13` | `0.9` | `0.1` | `0.2` | `0.8919208265` | `3.83028e-10` | `0.0004107337136` |
| `0.13` | `0.9` | `0.8` | `-0.5` | `0.8325879328` | `5.72195e-11` | `0.001619960335` |
| `0.13` | `0.9` | `1.2` | `1.7` | `0.8790146139` | `2.6835e-10` | `0.001741895511` |
| `0.47` | `-0.6` | `0.1` | `0.2` | `0.8919208265` | `2.12674e-09` | `0.03644562504` |
| `0.47` | `-0.6` | `0.8` | `-0.5` | `0.8325879328` | `6.31273e-10` | `0.1437439388` |
| `0.47` | `-0.6` | `1.2` | `1.7` | `0.8790146139` | `1.71665e-09` | `0.1545635902` |
| `0.47` | `0.9` | `0.1` | `0.2` | `0.8919208265` | `5.98754e-09` | `0.004884333852` |
| `0.47` | `0.9` | `0.8` | `-0.5` | `0.8325879328` | `8.19815e-10` | `0.01926412734` |
| `0.47` | `0.9` | `1.2` | `1.7` | `0.8790146139` | `4.44225e-09` | `0.02071414807` |

---

## 6. Tier III — Exclusions, Negative Controls, Curated Provenance, and `OPEN` Ledger

### 6.1 Explicit Exclusions and Preserved Negative Controls

1. **Package 294 (`packet_294/REJECTED.md`):**
   - Equating the winding orientation $`d`$ with the sign of axial excess $`Q_3`$ is refuted by the exact kink pair of Theorem 2.2 (both $`d = \pm 1`$ share $`Q = -2\mathbf{e}_3`$). Equating $`d`$ with the ordering of escaping front charges is refuted by Theorem 2.2(1)'s opposite phase lifts.
   - Extracting $`d`$ from far transmission/reflection of the linear latitude (or phase) probe is excluded by Theorem 2.2(2) ($`\mathcal{T}(k) = (ik-1)/(ik+1), \mathcal{R} = 0`$ identical for both signs). Inside the kink, an arbitrary moving partition can cancel $`\delta Q_{3,\mathrm{right}}`$ identically, and an uncontrolled aperture ($`k L = \pi`$) flips the sign of $`\delta\mathcal{A}_L`$.
   - A universal positive work floor from $`d \neq 0`$ alone is refuted by spatial compression ($`W \propto \delta \downarrow 0`$), whereas complete dispersion across all interior windows for one fixed smooth history with $`d \neq 0`$ is excluded by Theorem 2.1(2).
   - Requiring $`A, B > 0`$ individually as necessary for global smoothness is refuted by Theorem 2.1(3) (only $`\min A + \min B > 0`$ is needed). At $`s = 0.501`$, the coarse $`\delta = 1/16`$ loop is rejected (`encounter < 0`) and retained alongside the refined $`\delta = 1/1024`$ positive-reserve loop; integer winding on a coarse grid without $`\max\lvert\Delta\theta\rvert < \pi/2`$ is never accepted as a certificate.
   - Confusing global neutrality $`Q = 0`$ of the compensated kink with pointwise $`q_3(0) = q_0`$ is excluded because the kink passes through the pole where $`q_3 = 0`$.
2. **Package 295 (`packet_295/REJECTED.md`):**
   - Conservation of $`d`$ on every longitudinal slice under all smooth $`D > 0`$ evolutions is refuted by Theorem 3.1(2)'s smooth fold collapse at $`D = 1`$.
   - Equality of canonical ($`d`$) and velocity ($`d_v`$) windings on arbitrary tilted slices is refuted by Table 5 ($`L' = 2`$: $`d = 1, d_v = 0`$ for both $`\alpha = 0`$ and $`\alpha = 0.04`$).
   - Claiming every transition between $`d = \pm 1`$ requires exceeding initial work at $`\mathbf{Q} = \mathbf{P} = 0`$ is refuted by Theorem 3.1(3)'s exact fixed-work regular path (without claiming connectedness of all data components).
   - Determining expansion vs. collapse from $`d`$ and global budgets $`(E, W, \mathbf{Q}, \mathbf{P})`$ alone is excluded by the opposite $`c`$ pair of Theorem 3.1(2).
   - Certifying $`d \neq 0`$ from the sign of the local axial-current probe alone is refuted by Table 7 ($`y = 0.3`$, $`d = 0`$ carries the same signed response as $`y = 0.1, d = \pm 1`$).
   - Extrapolating Theorem 3.2(1)'s arbitrary finite-time survival (where $`R`$ is chosen **after** $`T`$) to a fixed finite-work perpetual remnant is rejected.
3. **Package 296 (`packet_296/REJECTED.md`, `packet_296/CORRECTION.md`):**
   - Claiming pointwise axially neutral starts can only yield scattering is refuted by Theorem 4.2(1)'s neutral-slice bounded periodic branch (without claiming spontaneous assembly from an unperturbed rotor).
   - Equating zero asymptotic velocity with bounded capture is refuted by the exact logarithmic escape branch ($`r = 1`$, $`L = \mathrm{arsinh}\,T`$), and $`d = 0`$ occurs across all three opposite-height regimes.
   - Equating deficit-centre acceleration with a mechanical spatial-momentum recoil force is refuted on the entire plateau ($`p = 0`$, background momentum flux $`-s`$).
   - Reading $`\sigma\rho`$ from asymptotic trajectory shift ($`-2r\log v`$, identical), total axial transfer ($`\int_{-\infty}^\infty \mathcal{J} = 0`$), or an $`Y \to \infty`$ detector (where $`\Delta\int T\mathcal{J} \to 0`$) is excluded; the half-history integral $`\Delta\int_0^\infty\mathcal{J}`$ depends on the $`T = 0`$ tail.
   - The initial Jacobian price formula ($`\sqrt{1 + q_0^2 U^2}`$) and naive $`1 - I`$ far-position extraction at $`\lvert z\rvert = 12`$ failed preregistered tolerances and are explicitly preserved in `packet_296/raw/first.json` alongside the corrected `controls.json` (Tables 12–13). The tiny difference between direct `through` and `turn` energies in Table 13 lies below mesh spread and is not given a sign.
4. **Package 297 (`packet_297/REJECTED.md`):**
   - Treating the bounded periodic two-centre core and the flat oscillating breather as distinct carriers on the constant plateau is refuted by Theorem 5.1(1) (identical full $`(N, \Pi)`$ up to target reflection), whereas the neutral-preparation fronts genuinely modify the linearized operator.
   - Using half the period (density return) without co-rotating frame / reflection accounting, or dismissing a $`q \neq 0`$ bending mode as a pure translation symmetry, is invalid.
   - Omitting the phase-channel amplitude factor $`1/\sqrt{b_0}`$ in Theorem 5.2(1) fails the front PDE with norm defect `0.1545635902` (Table 16), and omitting the slice-tilt flux $`-\tau\,dT`$ in Theorem 5.1(1) introduces an error up to `0.223270329697` (Table 15).
   - Claiming norm-convergent proximity of the full two-front propagator to the periodic core is false (the escaping fronts retain $`O(1)`$ norm and require separate propagator bounds); confusing negative collective bending inertia $`I_-/l_- < 0`$ with negative local kinetic energy is false ($`B_q/F > 0`$ everywhere); and extrapolating linear growth directly to fixed-amplitude nonlinear breakup or retention violates the proved limit order.
5. **Curated Primary-Archive Provenance (`PAPER_LXXIX_PRIMARY_INPUTS.zip`):**
   - All `34` omitted source `SHA256SUMS` entries across Packages 294–297 (`FREEZE.md` and `REPRO.md`, `INPUTS.sha256`, `science/*` scripts, and `source table` bundles) are itemized by exact SHA-256 digest in `manifest.json`; all `41` clean verbatim top-level `.md` records and all `7` verbatim primary `raw/*.json` certificates (`53` ZIP members total with `4` package `SHA256SUMS` and `manifest.json`) are bundled verbatim and verified byte-for-byte against the four sealed commits.

### 6.2 `OPEN` Ledger (Table 17)

*Table 17. Consolidated `OPEN` ledger across Packages 294–297 (`16` open problems; every primary archive path is verified present inside `PAPER_LXXIX_PRIMARY_INPUTS.zip` with strict `open` polarity).*

| ID | Pkg | Status | Primary Archive Path | Open Problem Statement |
|---|---|---|---|---|
| `O294-1` | `294` | `open` | `packet_294/OPEN.md` | Determine the late-time fate of a pointwise axially neutral loop with $`\lvert d\rvert = 1`$ after front unloading by reconstructing $`N`$ from the oblique-curve sine-Gordon problem, tracking all odd $`\pi`$ centres with moving-boundary work and angle fluxes, and testing whether a single comoving limit trajectory survives (small $`W`$ excludes the stationary kink of work $`2a`$). |
| `O294-2` | `294` | `open` | `packet_294/OPEN.md` | Determine whether the local probe correlation sign extends to a moving or oscillating remnant of the same degree $`d`$ via independent geometry reconstruction, velocity/phase tracking, and linearization around the true remnant (linear transmission does not resolve nonlinear recoil). |
| `O294-3` | `294` | `open` | `packet_294/OPEN.md` | Determine how free transverse variations and positive $`\alpha > 0`$ modify winding transport and the sine-Gordon integral $`\mathcal{H}`$ (proved here only for the 1D pure root); finite total work in three open spatial dimensions remains open. |
| `O294-4` | `294` | `open` | `packet_294/OPEN.md` | Identify which target-map invariant first becomes singular at the graph-loss boundary $`s \le 1/2`$ (Theorem 2.1(3)) and whether any unique weak continuation exists beyond classical smooth $`D > 0`$ solutions. |
| `O295-1` | `295` | `open` | `packet_295/OPEN.md` | Determine whether a single fixed compact finite-work preparation can preserve a winding patch as $`t \to \infty`$; the primary distinguishing test holds $`W`$ fixed while widening $`R`$ and compressing $`\ell`$ per Theorem 3.1(3), measuring time to first interior zero, edge disappearance, and smoothness loss (Theorem 3.2(1)'s constants depend on profile derivatives and lose control under compression). |
| `O295-2` | `295` | `open` | `packet_295/OPEN.md` | Determine the fate of reduced work $`w`$ after smooth fold closure by tracking work flux $`p_i - a j_{3i}`$ across moving boundaries together with separate $`d`$ and $`d_v`$ diagnostics (loss of winding on one slice proves neither work dispersion nor prohibition of re-nucleation). |
| `O295-3` | `295` | `open` | `packet_295/OPEN.md` | Determine the far-field response of a passing wavepacket after interacting with the transverse edge of a fixed finite-aperture patch (local measurement Theorem 3.2(2) holds for all $`\alpha \ge 0`$ initially, but does not determine infinite-time scattering). |
| `O295-4` | `295` | `open` | `packet_295/OPEN.md` | Establish general constraints for non-zero Hopf-charge components ($`H \neq 0`$), fixed longitudinal width, and long-time smooth persistence at $`\alpha > 0`$ (Theorem 3.2(1) relies on the 1D $`\alpha = 0`$ pure root). |
| `O296-1` | `296` | `open` | `packet_296/OPEN.md` | Determine whether a remote measurement still distinguishes bounded recurrence when the inner-pair profile is deformed freely at fixed $`(\mathbf{Q}, P)`$ and identical front fluxes, partitioning the interior budget among escaping waves, logarithmic drift, and bounded return outside the exact family of Theorem 4.1(2). |
| `O296-2` | `296` | `open` | `packet_296/OPEN.md` | Determine whether dynamical capture occurs after radiative shedding from two initially distant incoming single centres (the time-reversible bounded branch of Theorem 4.1(2) does not establish a capture basin or branch-transition mechanism at fixed total $`E`$). |
| `O296-3` | `296` | `open` | `packet_296/OPEN.md` | Establish the fate of the bounded periodic pair under free transverse bending beyond linear instability, including independent reflection-breaking modes (1D winding conservation is inapplicable since $`d = 0`$, and Package 295 shows even non-zero slice winding can disappear). |
| `O296-4` | `296` | `open` | `packet_296/OPEN.md` | Extend the two-centre threshold, relative acceleration sign, and absence of mechanical momentum recoil to small $`\alpha > 0`$, independent transverse axes, and finite total work in open 3D space. |
| `O297-1` | `297` | `open` | `packet_297/OPEN.md` | Determine whether the growing bending pole of Theorem 5.2 remains accessible while enforcing **pointwise** axial neutrality $`\delta q_3 = 0`$ on the Package 296 initial slice (test whether $`\Lambda_q`$ vanishes on $`\ker(\delta q_3)`$ via the bounded right inverse along $`\mathbf{e}_3 \times N`$, then enforce the remaining global integrals on that submanifold). |
| `O297-2` | `297` | `open` | `packet_297/OPEN.md` | Locate the upper edge of the transverse growth band, determine the fate of the phase-mode pair near the continuous spectrum, and quantify the linear-regime duration as $`u_0 \downarrow 0`$ (right-half-plane convergence does not control the imaginary axis or the joint $`(q, u_0) \to (0, 0)`$ limit). |
| `O297-3` | `297` | `open` | `packet_297/OPEN.md` | Determine the nonlinear fate of the full neutral two-front history after bending growth by tracking each strip's centre, work per intrinsic length, local reconfiguration, and lateral leakage (no single fixed window resolves breakup vs. concentration). |
| `O297-4` | `297` | `open` | `packet_297/OPEN.md` | Close the transverse support in open 3D space (localized wavepackets on an infinite planar support leave edge closure open) and establish the corresponding background and linearized analysis for $`\alpha > 0`$. |

---
