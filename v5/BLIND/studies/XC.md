# Study XC

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. Local notation, section and equation numbers belong to this study. Verify the action and the exterior in each argument. The common starting point is [A–C](../base/CORE.md). References to original tables and computations describe the source edition. A missing line is marked below.

## 1. Action, Backgrounds, Symbol Conventions, and Verification Architecture

All continuum theorems and numerical controls in this monograph refer strictly to the unmodified, potential-free determinantal $`S^2`$ sigma-model action on four-dimensional Minkowski spacetime $`\mathbb{R}^{1,3}`$ (flat metric $`\eta = \mathrm{diag}(-1, 1, 1, 1)`$, $`c_{\mathrm{light}} = 1`$) at its pure root branch $`\alpha = 0`$:

```math
\mathcal{L}_0(N, \partial N) = 1 - \sqrt{D}, \qquad g_{\mu\nu} = \eta_{\mu\nu} + \partial_\mu N \cdot \partial_\nu N, \qquad D = -\det(g) > 0,
```

where $`N : \mathbb{R}^{1,3} \to S^2 \subset \mathbb{R}^3`$ is a smooth unit-vector field ($`\lvert N\rvert = 1`$), $`\Pi = \partial\mathcal{L}_0/\partial N_t`$, energy density above the quiet background is $`e = \Pi \cdot N_t + \sqrt{D} - 1`$, spatial energy flux (momentum density) is $`\mathbf{p}_i = -\Pi \cdot N_i`$, and the $`\mathrm{SO}(3)`$ Noether charge density is $`\mathbf{q} = N \times \Pi`$.

Two distinct quiet ($`a = 0`$, non-rotating) transverse configurations are studied across Sections 2–5:
- **Degree-two square-torus elliptic background (Section 2; Package 338):** Flat $`T^2_{1,i} \times \mathbb{R}_z`$ (unit-area square torus in $`\zeta = x + iy`$), $`w(\zeta) = \wp(\zeta)/\wp(1/2)`$ ($`e_1 = \wp(1/2) = \Gamma(1/4)^4/(8\pi)`$), $`m_b(\zeta) = N(e^b w(\zeta))`$ ($`b \in \mathbb{R}`$), topological Jacobian density $`j = N \cdot (N_x \times N_y)`$ with $`\int_{T^2} j = 8\pi`$, excess energy per cell $`\mathcal{E} = \int_{T^2}(e - j) \ge \lvert S\rvert`$, and longitudinal flux $`S = -\int_{T^2} \Pi \cdot N_z`$.
- **Exact azimuthal degree-zero equivariant sector (Sections 3, 4, and 5; Packages 339–341):** Transverse $`x`$ period $`2\pi/\kappa`$ ($`\kappa > 0`$, $`K = \kappa^2`$), static north pole at spatial infinity, $`N = (\sin f\cos\kappa x, \sin f\sin\kappa x, \cos f)`$, $`U = \sqrt{1 + \kappa^2 \sin^2 f}`$, $`S = \sqrt{1 + \lvert\nabla f\rvert^2 - f_t^2}`$, $`D = U^2 S^2`$, studied sequentially with $`f = f(t, z)`$ on $`\mathbb{R}_z`$ (Section 3), $`f = f(t, z, y)`$ on $`\mathbb{R}_z \times \mathbb{T}_y`$ (Section 4), and $`f = f(t, z, y)`$ on the open plane $`\mathbb{R}^2_{z, y}`$ (Section 5).

To eliminate symbol collisions across Sections 1–6, section-local notations are explicitly disambiguated:
- **Global:** $`D = -\det(\eta + dN^{\mathsf{T}} dN) > 0`$ (written $`D_{\det}`$ inside Section 5 whenever $`D_*`$ denotes the sixth-order action coefficient), $`\mathcal{L}_0 = 1 - \sqrt{D}`$, $`\Pi = \mathcal{L}_{N_t}`$, $`e = \Pi\cdot N_t + \sqrt{D} - 1`$.
- **Section 2 (Package 338):** Weierstrass section $`w = \wp(\zeta)/\wp(1/2)`$, real shape coordinate $`b = \varepsilon[f(u) + g(v)]`$, $`u = t - z`$, $`v = t + z`$, metric weight $`\lambda = 4/(1 + \lvert w\rvert^2)^2`$, $`j_0 = \lambda\lvert w'\rvert^2`$, $`\mu = \lambda/(1 + j_0)`$, transverse operator $`H = -4\lambda^{-1}\partial_\zeta(\mu\partial_{\bar\zeta})`$, tangent vectors $`E = \partial_b m_b\rvert_0`$, $`U = \nabla_b\partial_b m_b\rvert_0`$, forcing $`A = -2(2 - H) U`$, forced second variation $`Y`$, active eigenvalue $`\nu^2 > 0`$, $`\Omega(k) = \sqrt{\nu^2 + k^2}`$, envelope scale $`L`$, rescaled coordinate $`y = z/L`$, slow time $`s = t/(\nu L^2)`$, and energy density/flux $`(e_Y, s_Y)`$.
- **Section 3 (Package 339):** Azimuthal wavenumber $`\kappa > 0`$, scalar angle $`f(t, z)`$, $`U = \sqrt{1 + \kappa^2 \sin^2 f}`$, $`S = \sqrt{1 + f_z^2 - f_t^2}`$, slow variables $`X = \delta z`$, $`T = \delta^2 t/(2\kappa)`$, $`c = [\kappa\sqrt{1 + 2\kappa^2}]^{-1}`$, complex envelope $`q(X, T)`$ (distinct from $`x`$ averaged vector Noether charge $`\mathbf{Q}_x = \langle N \times \Pi\rangle_x`$), Zakharov–Shabat spectral parameter $`\lambda = \xi + i\eta`$, potential matrix $`Q_{\mathrm{ZS}}`$, transmission/reflection coefficients $`a(\lambda), B(\lambda)`$, smooth bump parameters $`b > 1, G = 2b - 2, m > 0, p > 0, \ell > 0`$, box-homotopy quantities $`w_{\mathrm{box}}, d_{\mathrm{box}}, r_{\mathrm{box}}`$, Riemann–Hilbert jump matrix $`G_{\mathrm{RH}}`$, reflection ratio $`\rho_{\mathrm{ref}} = B_0/a`$, $`d_{\mathrm{RH}} = 1 + \lvert\rho_{\mathrm{ref}}\rvert^2`$, Darboux projection entry $`p_{11} = P_{11}`$, logarithmic validity constant $`d > 0`$, window half-width $`R > 0`$, and rest-frame periodic residual $`R(t, z)`$.
- **Section 4 (Package 340):** 2D equivariant scalar $`f(t, z, y)`$, slow variables $`(X, Y) = (\delta z, \delta y)`$, inverse stripe width $`a_* = 2\eta > 0`$ (denoted $`a = 2\eta`$ in `packet_340/RELEASE.md`; renamed $`a_*`$ here to avoid collision with background rotation or scattering transmission $`a(\lambda)`$), rescaled stripe variables $`\xi = a_* X`$, $`\upsilon = a_* Y`$, $`\tau = a_*^2 T`$, $`\psi = q/a_*`$, $`S_0(\xi) = \mathrm{sech}\,\xi`$, effective amplitude scale $`\mu = a_* \delta`$, transverse wavenumber $`k > 0`$, linear operators $`L_\pm(k)`$, growth rate $`\lambda(k)`$, stripe storage projection $`I_{\mathrm{tr}} = \int S_0 u\,d\xi`$, half-period regions $`A_\pm`$, seed amplitude $`\sigma > 0`$, and exit amplitude $`h_* > 0`$.
- **Section 5 (Package 341):** Open-plane coordinates $`r = (z, y) \in \mathbb{R}^2`$, $`K = \kappa^2`$, $`X = \delta r`$ (or $`X = \sqrt{s}\,r`$ in Theorem 5.2), 2D NLS moments $`M = \int\lvert q\rvert^2`$, $`G = \int\lvert\nabla q\rvert^2`$, $`P_4 = \int\lvert q\rvert^4`$, $`H = G - P_4`$, $`V = \int\lvert X\rvert^2\lvert q\rvert^2`$, $`J = \int X\cdot\Im(\bar q\nabla q)`$, chirp-reduced energy $`H_{\mathrm{rad}} = H - J^2/V`$, chirp parameter $`b \in \mathbb{R}`$, radial threshold $`M_*`$, positive radial minimizer $`Q`$, $`M_6 = \int Q^6`$, $`G_2 = \int Q^2\lvert\nabla Q\rvert^2`$, periodic phase $`\theta = \omega t`$, detuning $`d = K - \omega^2`$, inverse-area scale $`s > 0`$, cycle-averaged functional $`F`$, cycle action $`I = -\partial_\omega F`$, sixth-order action coefficient $`D_* = A_1 + A_2 + A_3`$, and fixed-action scale coefficient $`B_* = D_* - C/(4K)`$.

Three epistemic tiers are strictly separated throughout this monograph:
> [Line omitted in this extract.]
> [Line omitted in this extract.]
- **Tier III (Exclusions, Pre-Repair Diagnostics, and `OPEN` Ledger, Section 6 & Table 13):** Every rejected claim from `packet_338..341/REJECTED.md`, both pre-repair diagnostic records (`packet_338/CORRECTION.md` with `raw/first.json` and `packet_340/REPAIR.md` with `raw/failed.json`), and all `15` open problems verbatim in scope from `packet_338..341/OPEN.md` are recorded transparently in Section 6 and Table 13.

---

<a id="p338"></a>
## 2. Forced Transverse Collision Wakes, Interior Non-Clearing, and Sharp Quadratic Residence Bounds (Package 338)

### Tier I — Exact Continuum Results

**Theorem 2.1 (Inevitability of Positive-Frequency Forced Wakes, Finite-Interval Full-PDE Transfer, and Strict Interior Non-Clearing):**
*Work on flat $`T^2_{1,i} \times \mathbb{R}_z`$ (unit-area square torus in $`\zeta = x + iy`$) for unmodified $`\mathcal{L}_0 = 1 - \sqrt{D}`$ ($`\alpha = 0`$, quiet background $`a = 0`$) around the degree-two elliptic section $`w(\zeta) = \wp(\zeta)/\wp(1/2)`$ and real one-parameter family $`m_b(\zeta) = N(e^b w(\zeta))`$ ($`b \in \mathbb{R}`$), with tangent matrices $`B = I + N_x N_x^{\mathsf{T}} + N_y N_y^{\mathsf{T}}`$, $`C = B + N_z N_z^{\mathsf{T}} - N_t N_t^{\mathsf{T}}`$, $`M = \sqrt{\det C}\, C^{-1}`$, $`\Pi = M N_t`$, Jacobian $`j = N \cdot (N_x \times N_y)`$ ($`\int_{T^2} j = 8\pi`$), excess work per transverse cell $`\mathcal{E} = \int_{T^2}(e - j)`$, and longitudinal energy flux $`S = -\int_{T^2} \Pi \cdot N_z`$ obeying $`\partial_t \mathcal{E} + \partial_z S = 0`$ and $`\mathcal{E} \ge \lvert S\rvert`$ (from $`(1 + e)^2 = \det B(1 + N_z^{\mathsf{T}} B^{-1} N_z) + \Pi^{\mathsf{T}} B \Pi + (\Pi \cdot N_z)^2 \ge (\sqrt{\det B} + \lvert\Pi\cdot N_z\rvert)^2`$ and $`\det B - (1 + j)^2 = \lvert N_x + N \times N_y\rvert^2`$). Launch two counter-propagating smooth compactly supported nonzero real profiles $`f, g \in C_c^\infty([-L, L]; \mathbb{R})`$ along the real shape line $`b(t, z) = \varepsilon[f(u) + g(v)]`$ ($`u = t - z`$, $`v = t + z`$) that are initially disjoint before overlap.*

1. *(Exact single-pulse transparency, symmetry charges, and forced positive-frequency second variation.) Each single pulse solves unmodified $`\mathcal{L}_0`$ identically with $`D = (1 + j)^2`$, $`\Pi = N_t`$, $`\mathcal{E} = \varepsilon^2 I(b) (f')^2`$, $`S = \pm \mathcal{E}`$, returning $`(m_0, 0)`$ behind it (and in the slow-limit equation of Paper LXXXIX, Package 337, $`\int_0^b \sqrt{I(s)}\,ds`$ obeys the free 1D wave equation with zero remnant). The joint quarter-turn symmetry $`(i\zeta, -W)`$ and conjugation $`(\bar\zeta, \bar W)`$ force $`\int_{T^2} N \times \Pi \equiv 0`$ throughout the evolution (even during overlap), while for $`f = g`$ reflection in $`z`$ forces zero total momentum and exact midpoint zero flux $`S(t, 0) \equiv 0`$. On $`m_0`$, set $`\lambda = 4/(1 + \lvert w\rvert^2)^2`$, $`j_0 = \lambda \lvert w'\rvert^2`$, $`\mu = \lambda/(1 + j_0)`$, and define the nonnegative self-adjoint transverse operator*

```math
H = -4\lambda^{-1} \partial_\zeta (\mu \partial_{\bar\zeta}), \qquad E = \left.\partial_b m_b\right|_0 \mathrel{\widehat{=}} w, \qquad U = \left.\nabla_b \partial_b m_b\right|_0 \mathrel{\widehat{=}} w + \Gamma w^2 = m_{0,3} w, \qquad \Gamma = -\frac{2\bar w}{1 + \lvert w\rvert^2},
```

   *with quadratic form $`4\int_{T^2}\mu\lvert\partial_{\bar\zeta} Y\rvert^2`$ and discrete spectrum on $`T^2`$. Inside the symmetry sector, $`\ker H = \mathrm{span}_{\mathbb{R}}\{E\}`$ and $`\langle E, U\rangle = I'(0)/2 = 0`$ (extending to all of $`\ker H`$ by symmetry averaging). Writing $`N = \exp_{m_b}(\varepsilon^2 Y + O(\varepsilon^3))`$ via parallel transport from $`m_0`$, the exact Euler–Lagrange divergence produces the forced wave equation (with $`Y = Y_t = 0`$ before overlap)*

```math
(\partial_t^2 - \partial_z^2 + H) Y = A\, f'(u) g'(v), \qquad A = -2(2 - H) U,
```

   *where longitudinal/time divergences contribute $`4U`$ and the transverse flux perturbation $`2\mu w^2 \overline{w_i}`$ contributes covariant divergence $`4\lambda^{-1}\partial_\zeta(\lambda\mu w^2\overline{w'}) = 2 H U`$ via $`\partial_{\bar\zeta} U = -\lambda w^2\overline{w'}/2`$. At any double zero of $`w`$ with local coordinate $`s`$, $`U = c s^2 + O(\lvert s\rvert^3)`$ ($`c \neq 0`$) whereas $`H U = O(\lvert s\rvert^4)`$; hence $`A \not\equiv 0`$. Since $`A \perp \ker H`$ by self-adjointness, the spectral theorem guarantees at least one discrete eigenvalue $`\nu^2 > 0`$, $`\nu^2 \neq 2`$, with nonzero projection $`V_\nu = P_{H = \nu^2} A \neq 0`$ (any accidental eigenvalue $`\nu^2 = 2`$ receives strictly zero weight at this order).*

> [Line omitted in this extract.]

```math
\mathcal{E} = \varepsilon^4 e_Y + O(\varepsilon^5), \qquad S = \varepsilon^4 s_Y + O(\varepsilon^5), \qquad e_Y = \frac{1}{2}\bigl(\|Y_t\|^2 + \|Y_z\|^2 + \langle Y, H Y\rangle\bigr), \qquad s_Y = -\langle Y_t, Y_z\rangle,
```

   *with constants depending on the chosen profiles and finite duration.*

3. *(Strict interior non-clearing on every open interval.) For arbitrary nonzero $`f, g \in C_c^\infty([-L, L]; \mathbb{R})`$, any active eigenvalue $`\nu > 0`$, and any nonempty open bounded interval $`J`$ at time $`t`$ lying strictly inside the cleared cone $`t > L + \lvert z\rvert`$,*

```math
\int_J e_{Y_\nu}(t, z)\,dz > 0.
```

   *Proof: inside $`t > L + \lvert z\rvert`$ (where both $`u > L`$ and $`v > L`$), the retarded solution is given by the fixed-limit Bessel $`J_0`$ integral $`Y_\nu(t, z) = \frac{V_\nu}{4}\int_{-L}^L\int_{-L}^L f'(r) g'(s)\, J_0\bigl(\nu\sqrt{(u - r)(v - s)}\bigr)\,dr\,ds`$, which is real-analytic in $`(u, v)`$. Vanishing of $`\int_J e_{Y_\nu}\,dz`$ would force $`Y_\nu = (Y_\nu)_t = 0`$ on $`J`$ since $`\nu > 0`$, hence on a small causal diamond by local uniqueness, and hence identically in the entire cleared cone by analyticity — contradicting the stationary-phase lower bound for the complex-amplitude norm $`\|B_\nu(t, z)\| = \|C_\nu(k_0)\|/\sqrt{2\pi t\,\Omega''(k_0)} + O(t^{-3/2})`$ along the interior ray $`z = t k_0 / \Omega(k_0)`$ for any $`k_0`$ with $`C_\nu(k_0) \neq 0`$ (since $`(Y_\nu)_t = \Re B_\nu`$ and $`Y_\nu = -\Im\Omega(D_z)^{-1} B_\nu`$, $`Y_\nu`$ and $`(Y_\nu)_t`$ cannot vanish simultaneously). By continuity on any compact time interval strictly inside the cleared cone for fixed $`J`$, the exact full-PDE work $`\int_J \mathcal{E}\,dz`$ is strictly positive for all sufficiently small nonzero $`\varepsilon`$ (with threshold depending on the interval).*

**Theorem 2.2 (Spectral Energy Distribution, Universal Moving-Window Residence Cap, and Sharp Quadratic $`\nu L^2`$ Residence):**
*In the setting of Theorem 2.1, set $`\widehat{f}(\sigma) = \int e^{i\sigma u} f(u)\,du`$, $`\Omega(k) = \sqrt{\nu^2 + k^2}`$, and define the post-overlap spectral amplitude on each active branch $`\nu > 0`$,*

```math
C_\nu(k) = \frac{1}{2}\,\widehat{f'}\!\left(\frac{\Omega + k}{2}\right)\widehat{g'}\!\left(\frac{\Omega - k}{2}\right) V_\nu, \qquad B_\nu(t, z) = \int e^{ikz - i\Omega t} C_\nu(k)\,\frac{dk}{2\pi}, \qquad E_\nu = \int e_{Y_\nu}\,dz = \frac{1}{4\pi}\int \|C_\nu(k)\|^2\,dk,
```

*with $`(Y_\nu)_t = \Re B_\nu`$, $`Y_\nu = -\Im \Omega(D_z)^{-1} B_\nu`$, and total wake energy $`E_* = \sum_\nu E_\nu`$.*

1. *(Open-band positivity, $`1/t`$ fixed-window decay, and universal moving-window residence cap.) Because $`\widehat{f'}, \widehat{g'}`$ are nonzero entire functions and $`k \mapsto (\Omega \pm k)/2`$ are strictly monotone, every open $`k`$ band on every active branch receives strictly positive work. Whenever $`f = g`$ and $`\widehat{f'}(\nu/2) \neq 0`$, stationary phase on any fixed window $`[-R, R]`$ gives $`e_{Y_\nu}(t, z) = \frac{\nu \|C_\nu(0)\|^2}{4\pi t} + O_R(t^{-2})`$ (compatible with complete emptying despite a logarithmically divergent time integral). For any moving window $`W_R(t) = \int_{\lvert z - z_0 - c t\rvert < R} e_Y(t, z)\,dz`$ with $`\lvert c\rvert \le c_0 < 1`$, any $`t_0 > L`$, and any $`T > 0`$, splitting frequencies into the band $`\lvert k - k_c\rvert < d = \sqrt{\nu/T}`$ around the unique minimum $`k_c = \nu c / \sqrt{1 - c^2}`$ of $`\Omega - c k`$ (bounded by Cauchy–Schwarz) and the complement (bounded by Plancherel in time via $`\lvert\Omega' - c\rvert \gtrsim \min(1, d/\nu)`$) proves*

```math
\frac{1}{T}\int_{t_0}^{t_0 + T} W_R(t)\,dt \le C(c_0) R\left(\frac{E_*}{T} + \frac{\sum_\nu \sqrt{\nu}\, E_\nu}{\sqrt{T}}\right), \qquad \lim_{t \to \infty} \sup_{Z \in \mathbb{R}} \int_{Z - R}^{Z + R} e_Y(t, z)\,dz = 0.
```

   *In particular, retaining a fixed positive fraction of any single active branch $`\nu`$ in time average requires $`T \lesssim R + \nu R^2`$, and uniform sliding-window decay rules out mere translation of a localized peak away from a fixed detector.*

2. *(Sharpness of the quadratic $`\nu L^2`$ scale via resonant long envelopes.) For any active frequency $`\nu > 0`$ and resonant counter-propagating packets $`f_L(u) = g_L(u) = F(u/L)\cos(\nu u/2)`$ ($`0 \not\equiv F \in C_c^\infty((-1, 1); \mathbb{R})`$), setting $`k = p/L`$ gives*

```math
L^{-2} C_\nu(p/L) \longrightarrow -\frac{\nu^2}{32} V_\nu \lvert\widehat{F}(p/2)\rvert^2, \qquad L^{-3} E_* \longrightarrow \frac{\nu^4 \|V_\nu\|^2}{4096\pi}\int \lvert\widehat{F}(p/2)\rvert^4\,dp > 0,
```

   *while every other discrete eigenvalue $`\mu \neq \nu`$ is suppressed faster than any power of $`L^{-1}`$. In rescaled variables $`y = z/L`$, $`s = t/(\nu L^2)`$,*

```math
A_0(y, s) = \int \lvert\widehat{F}(p/2)\rvert^2 e^{i p y - i p^2 s/2}\,\frac{dp}{2\pi}, \qquad \frac{L\, e_Y(t, L y)}{E_*} \longrightarrow \rho(y, s) = \frac{\lvert A_0(y, s)\rvert^2}{\int \lvert A_0(y, 0)\rvert^2\,dy} \quad \text{in } L^1(dy),
```

   *and two-ended boundary outflow from $`t_i = L^{3/2}`$ to $`t_f = s \nu L^2`$ obeys $`\lim_{L \to \infty} \frac{2}{E_*}\int_{t_i}^{t_f} s_Y(t, L)\,dt = 1 - \int_{-1}^1 \rho(y, s)\,dy`$ with $`s_Y(t, 0) \equiv 0`$. Taking $`\varepsilon \to 0`$ at each finite $`(L, t_f)`$ and then $`L \to \infty`$ along a diagonal chosen with $`\varepsilon(L) L \to 0`$ and both the relative work error and the cumulative flux error below $`1/L`$ throughout the observation interval transfers strict full-PDE positivity over $`O(\nu L^2)`$ intervals, while the ratio of wake work to input work scales as $`O(\varepsilon^2 L^2) \to 0`$ (neither permanent confinement nor finite input-energy transfer efficiency is established).*

### Tier II — Primary-Archive & Pure-Stdlib Verified Numerical Certificates (Tables 1–3)

All benchmarks in Tables 1–3 are bound to `packet_338/raw/data.json` inside `PAPER_XC_PRIMARY_INPUTS.zip` and independently recomputed from scratch in pure stdlib Python by `verify_paper_xc.py` (including pure-stdlib Weierstrass torus quadrature at $`n = 64`$ matching all seven moments to $`\le 6.1 \times 10^{-14}`$, pure-stdlib pointwise determinantal finite-difference current divergence at $`(0.19, 0.23), h = 2 \times 10^{-5}`$ matching `raw/data.json` to $`\le 1.7 \times 10^{-11}`$, and independent verification of the archived pre-repair failure `packet_338/raw/first.json`).

**Table 1.** Square-torus transverse source moments on $`T^2_{1,i}`$ (`packet_338/raw/data.json`, `moments`; topological degree residual $`\lvert\deg - 2\rvert \le 4.441 \times 10^{-16}`$, kernel orthogonality $`\max(\lvert\langle w, U\rangle\rvert, \lvert\langle w, A\rangle\rvert) \le 9.576 \times 10^{-16}`$, integration-by-parts relative error $`\le 1.826 \times 10^{-7}`$, $`\|A\|^2`$ refinement $`n = 256 \to 512`$ relative change $`\le 2.221 \times 10^{-16}`$).

| $`n`$ | Degree $`\deg`$ | $`\langle w, U\rangle`$ | $`\langle w, A\rangle`$ | $`\langle U, H U\rangle`$ | Parts integral | $`\lVert A\rVert^2`$ | $`\lVert U\rVert^2`$ |
|---|---|---|---|---|---|---|---|
| `64` | `2` | `9.714e-17` | `-6.800e-16` | `0.458317450772` | `0.458317534448` | `31.3830651032` | `0.111111111111` |
| `128` | `2` | `1.110e-16` | `-9.576e-16` | `0.458317524848` | `0.458317524848` | `31.3870195028` | `0.111111111111` |
| `256` | `2` | `1.180e-16` | `-8.188e-16` | `0.458317524848` | `0.458317524848` | `31.3870195172` | `0.111111111111` |
| `512` | `2` | `1.110e-16` | `-8.882e-16` | `0.458317524848` | `0.458317524848` | `31.3870195172` | `0.111111111111` |

**Table 2.** Pointwise direct determinantal current-divergence jet residual against $`-A = 2(2 - H)U`$ across three interior torus points and three finite-difference steps (`packet_338/raw/data.json`, `jets`; Richardson-extrapolated in $`\varepsilon \in \{0.04, 0.02, 0.01\}`$, strict monotonic $`h`$ decay at every point, finest-step relative current residual $`\le 2.312 \times 10^{-6}`$).

| $`x`$ | $`y`$ | Step $`h`$ | $`\min D`$ | Relative current residual |
|---|---|---|---|---|
| `0.19` | `0.23` | `8.0e-05` | `2544.442311` | `4.419e-07` |
| `0.19` | `0.23` | `4.0e-05` | `2545.04577001` | `1.102e-07` |
| `0.19` | `0.23` | `2.0e-05` | `2545.34743325` | `2.585e-08` |
| `0.36` | `0.33` | `8.0e-05` | `1175.88292201` | `3.403e-07` |
| `0.36` | `0.33` | `4.0e-05` | `1176.36878368` | `8.498e-08` |
| `0.36` | `0.33` | `2.0e-05` | `1176.61176609` | `2.179e-08` |
| `0.46` | `0.48` | `8.0e-05` | `6.28642173391` | `3.669e-05` |
| `0.46` | `0.48` | `4.0e-05` | `6.29853119205` | `9.174e-06` |
| `0.46` | `0.48` | `2.0e-05` | `6.30459482175` | `2.312e-06` |

**Table 3.** Single-branch ($`\nu = 1`$) fine-grid resonant wake retention, Schrödinger envelope limit, and two-ended boundary outflow across $`L \in \{32, 64, 128\}`$ (`packet_338/raw/data.json`, `response`, fine grid $`r = 1`$; exact conservation balance $`\lvert W + \mathrm{outflow} - W_{\mathrm{early}}\rvert \le 8.805 \times 10^{-14}`$, coarse-to-fine quadrature refinement difference $`\le 1.433 \times 10^{-8}`$, $`L = 128`$ envelope mismatch $`\le 2.678 \times 10^{-4}`$ and energy-limit error $`\le 2.202 \times 10^{-4}`$).

| $`L`$ | $`s = t/L^2`$ | $`E / E_{\mathrm{lim}}`$ | Window fraction $`W`$ | Envelope limit $`\rho`$ | Boundary outflow | Initial outside |
|---|---|---|---|---|---|---|
| `32` | `0.1767766953` | `0.999914315282` | `0.9676627102` | `0.9656926628` | `0` | `0.03233728982` |
| `32` | `0.25` | `0.999914315282` | `0.8928826264` | `0.8880542838` | `0.07478008375` | `0.03233728982` |
| `32` | `0.5` | `0.999914315282` | `0.589152812` | `0.5848285616` | `0.3785098982` | `0.03233728982` |
| `32` | `1.5` | `0.999914315282` | `0.2161407991` | `0.214908104` | `0.7515219111` | `0.03233728982` |
| `64` | `0.125` | `0.999111549552` | `0.9914617246` | `0.9915573895` | `0` | `0.008538275398` |
| `64` | `0.25` | `0.999111549552` | `0.8892406401` | `0.8880542838` | `0.1022210845` | `0.008538275398` |
| `64` | `0.5` | `0.999111549552` | `0.5856938678` | `0.5848285616` | `0.4057678568` | `0.008538275398` |
| `64` | `1.5` | `0.999111549552` | `0.2151175938` | `0.214908104` | `0.7763441308` | `0.008538275398` |
| `128` | `0.08838834765` | `0.999779859594` | `0.9981600226` | `0.9981996748` | `0` | `0.001839977442` |
| `128` | `0.25` | `0.999779859594` | `0.8883220037` | `0.8880542838` | `0.1098380189` | `0.001839977442` |
| `128` | `0.5` | `0.999779859594` | `0.5850175797` | `0.5848285616` | `0.4131424428` | `0.001839977442` |
| `128` | `1.5` | `0.999779859594` | `0.2149602286` | `0.214908104` | `0.7831997939` | `0.001839977442` |

---

<a id="p339"></a>
## 3. Phase-Controlled Focusing-NLS Pair Localization Versus Complete Dispersive Escape (Package 339)

### Tier I — Exact Continuum Results

**Theorem 3.1 (Exact Azimuthal Equivariant Reduction, Logarithmic-Time Focusing-NLS Validity, and Non-Small-Amplitude Scalar Obstructions):**
*Fix transverse periods $`2\pi/\kappa`$ in $`x`$ ($`\kappa > 0`$) and arbitrary in $`y`$, with open $`z`$ axis and static north pole at $`\lvert z\rvert \to \infty`$ (transverse degree zero; all energies per unit transverse area).*

1. *(Exact invariant scalar PDE and conserved energy-flux law.) The azimuthal equivariant ansatz*

```math
N(t, x, z) = \bigl(\sin f(t, z)\cos\kappa x,\ \sin f(t, z)\sin\kappa x,\ \cos f(t, z)\bigr), \qquad U = \sqrt{1 + \kappa^2 \sin^2 f}, \qquad S = \sqrt{1 + f_z^2 - f_t^2},
```

   *is an exact invariant class of unmodified $`\mathcal{L}_0 = 1 - \sqrt{D}`$ with $`D = U^2 S^2`$ (azimuthal current has only an $`x`$ component independent of $`x`$, hence zero divergence; smooth across the pole in Cartesian components) obeying*

```math
\partial_t\!\left(\frac{U f_t}{S}\right) - \partial_z\!\left(\frac{U f_z}{S}\right) + U' S = 0, \qquad (1 + f_z^2) f_{tt} - 2 f_t f_z f_{tz} - (1 - f_t^2) f_{zz} + \frac{U'}{U}\bigl(1 + f_z^2 - f_t^2\bigr) = 0,
```

   *with exact energy density $`e = U(1 + f_z^2)/S - 1 \ge 0`$, flux $`p = -U f_t f_z/S`$, $`e_t + p_z = 0`$, zero transverse momentum, and zero $`x`$ averaged vector Noether charge $`\langle N \times \Pi\rangle_x \equiv 0`$. Flipping $`f \mapsto -f, f_t \mapsto -f_t`$ on one of two disjoint spatial supports performs a target $`\pi`$ rotation there while preserving **pointwise** $`e(0, z)`$ and $`p(0, z)`$ everywhere.*

2. *(Focusing 1D NLS reduction on logarithmic dispersive intervals.) Set $`X = \delta z`$, $`T = \delta^2 t/(2\kappa)`$, $`c = [\kappa\sqrt{1 + 2\kappa^2}]^{-1}`$, $`b = q(X, T) e^{-i\kappa t}`$, and*

```math
f_a = \delta c (b + \bar b) - \frac{\delta^3 c^3}{12}(b^3 + \bar b^3), \qquad i q_T + q_{XX} + 2\lvert q\rvert^2 q = 0,
```

   *where the cubic nonlinearity $`\kappa^2 f f_t^2 + (2\kappa^2/3 + \kappa^4) f^3`$ fixes both the focusing coefficient $`+2`$ and the third-harmonic correction via divisor $`-8\kappa^2`$. Launching the exact scalar PDE from $`f(0) = 2\delta c \Re q_0`$, $`f_t(0) = 2\kappa\delta c \Im q_0`$ for fixed smooth compactly supported $`q_0`$ and fixed integer $`s \ge 4`$, there exist $`d > 0, \delta_0 > 0`$ (depending on $`q_0, \kappa`$) such that for all $`0 < \delta < \delta_0`$ on $`0 \le T \le d\log(1/\delta)`$ the exact solution satisfies $`D \ge 1/2`$,*

```math
\bigl\|\bigl(f - f_a,\ \partial_t(f - f_a)\bigr)\bigr\|_{H^{s+1}_z \times H^s_z} \le C \delta^{5/2} e^{C T}, \qquad \frac{1}{2\kappa^2 c^2 \delta}\int_{\delta z \in J} e(t, z)\,dz = \int_J \lvert q(X, T)\rvert^2\,dX + o(1),
```

   *uniformly over measurable (including moving) windows $`J`$. (Physical work per unit transverse area scales as $`O(\delta)`$ and width as $`O(1/\delta)`$; $`t \to \infty`$ at fixed $`\delta`$ does not follow.)*

3. *(Exact non-small-amplitude scalar obstructions.) Without small-amplitude approximation, the exact scalar PDE obeys two global obstructions for configurations returning to the same pole at $`z \to \pm\infty`$: (i) no nontrivial finite-work rigid travelling wave $`f = F(z - v t)`$ ($`\lvert v\rvert \le 1`$) exists (for $`\lvert v\rvert < 1`$, boosting to rest gives first integral $`U/\sqrt{1 + F'^2} = 1 \implies (F')^2 = \kappa^2\sin^2 F`$, whose nonconstant branches connect distinct poles $`0`$ and $`\pm\pi`$; for $`\lvert v\rvert = 1`$, $`U' = 0`$ forces constancy); (ii) any smooth localized rest-frame $`(2\pi/\omega)`$ periodic solution must satisfy, with $`R = -f_z^2 f_{tt} + 2 f_t f_z f_{tz} - f_t^2 f_{zz} + \kappa^2 f - (U'/U)(1 + f_z^2 - f_t^2)`$,*

```math
\int_0^{2\pi/\omega}\int_{\mathbb{R}} R(t, z)\, e^{i n \omega t \pm i\sqrt{n^2\omega^2 - \kappa^2}\,z}\,dz\,dt = 0 \qquad (\forall\, n \in \mathbb{Z},\ \lvert n\omega\rvert > \kappa),
```

   *and the analogous orthogonality against weights $`1, z`$ whenever $`\lvert n\omega\rvert = \kappa`$ (in particular, the third harmonic at $`\omega`$ just below $`\kappa`$ lies in the open radiation band, and small perturbative residual does not resolve whether its exact projection vanishes).*

**Theorem 3.2 (Phase-Controlled Pair Localization, Rational Spectral Certification, Uniform Riemann–Hilbert Decay, and Separation Attenuation):**
*For a smooth even bump $`h \in C_c^\infty(\mathbb{R}; [0, \infty))`$ with $`\mathrm{supp}\,h \subseteq [-1, 1]`$ and $`\int h = 1`$, $`b > 1`$, $`m > 0`$, $`p > 0`$, define the separated incoming pair $`q_l = m h(X + b) e^{i p(X + b)}`$, $`q_r(X) = q_l(-X)`$, and $`q_\pm = q_l \pm q_r`$ (with empty gap $`[-b + 1, b - 1]`$ of width $`G = 2b - 2`$ and pointwise identical initial $`e, p`$ for $`q_+`$ and $`q_-`$, total $`P = 0`$, and $`x`$ averaged vector Noether charge $`\mathbf{Q}_x = \langle N \times \Pi\rangle_x = 0`$). Associate the Zakharov–Shabat linear system $`Y_X = (-i\lambda J + Q_{\mathrm{ZS}}) Y`$ ($`J = \mathrm{diag}(1, -1)`$, $`(Q_{\mathrm{ZS}})_{12} = q = -\overline{(Q_{\mathrm{ZS}})_{21}}`$) with scattering coefficients $`a(\lambda), B(\lambda)`$ ($`\lvert a\rvert^2 + \lvert B\rvert^2 = 1`$ on $`\mathbb{R}`$, $`a`$ time-independent, $`B(T) = e^{4i\lambda^2 T} B(0)`$).*

1. *(Area threshold, bifurcation, and rational zero-count certification.) For any compactly supported slice with $`\int \lvert q\rvert < \pi/2`$, $`a(\lambda)`$ has no zeros in $`\Im\lambda \ge 0`$. At $`m = \pi/4, p = 0`$, $`q_l`$, $`q_r`$, and $`q_-`$ are zero-free in $`\Im\lambda \ge 0`$ (since equality at $`\eta = 0`$ requires constant phase of $`q e^{2i\xi X}`$ across both components), whereas $`q_+`$ has the unique simple zero $`\lambda = 0`$ with $`\left.\frac{da(i\eta)}{d\eta}\right|_0 = D_b = \int \sin(2\Theta(X))\,dX > 0`$ ($`\Theta(X) = \int_{-\infty}^X q_+(s)\,ds`$). For fixed $`b > 1`$ and $`p = 0`$, sufficiently small $`\rho = m - \pi/4 > 0`$ yields a unique simple upper-half-plane zero $`i\eta`$ for $`q_+`$ with $`\eta = 2\rho/D_b + O_b(\rho^2) > 0`$ (locked to $`i\mathbb{R}_+`$ by even symmetry $`q_+(X) = q_+(-X)`$), while $`q_-`$, $`q_l`$, and $`q_r`$ remain zero-free in $`\Im\lambda \ge 0`$; fixing such small $`\rho > 0`$, continuity of $`a`$ preserves the unique simple imaginary zero $`i\eta`$ with $`\eta > 0`$ for $`q_+`$ and zero-freeness of $`q_-, q_l, q_r`$ for sufficiently small $`p > 0`$. Explicitly, for the smooth step $`h(X) = s((1 - \lvert X\rvert)/\ell)/(2 - \ell)`$ with $`s(y) = 0`$ ($`y \le 0`$), $`s(y) = 1`$ ($`y \ge 1`$), and $`s(y) = (1 + \exp(1/y - 1/(1 - y)))^{-1}`$ on $`(0, 1)`$ at $`b = 3/2, G = 1, \ell = p = 1/50, m = 17/20`$, writing the box-pulse transfer entries $`w_{\mathrm{box}} = \sqrt{m^2 + 4\lambda^2}`$, $`d_{\mathrm{box}} = \cos w_{\mathrm{box}} - 2i\lambda\,\mathrm{sinc}\,w_{\mathrm{box}}`$, $`r_{\mathrm{box}} = m\,\mathrm{sinc}\,w_{\mathrm{box}}`$ (with $`\mathrm{sinc}\,w = (\sin w)/w`$) gives the box homotopy $`a_\sigma(\lambda) = e^{4i\lambda}(d_{\mathrm{box}}^2 - \sigma r_{\mathrm{box}}^2 e^{2i\lambda G})`$ ($`\sigma = \pm 1`$). For real $`\lambda \in \mathbb{R}`$ with $`\lvert\lambda\rvert \ge 1`$, $`\lvert r_{\mathrm{box}}(\lambda)\rvert \le m/2`$ gives the elementary uniform bound $`\lvert a_\sigma(\lambda)\rvert \ge 1 - m^2/2 = 0.63875 > 0.094`$; on $`[0, 1]`$ (and $`[-1, 0]`$ by symmetry), exact rational degree-10 Taylor bounds across $`201`$ nodes certify $`\lvert a_\sigma(\lambda)\rvert > 0.094`$ on $`\mathbb{R}`$, while the $`L^1`$ smoothing-and-phase homotopy distance satisfies $`2m(\ell + p) = 0.068 < 0.094`$, rigorously establishing `1` simple imaginary zero for $`q_+`$ and `0` zeros for $`q_-`$, $`q_l`$, and $`q_r`$ without numerical root-finding.*

2. *(Self-contained Riemann–Hilbert uniform decay, Darboux retention, and full-PDE transfer.) For any smooth rapidly decaying zero-free slice with $`\rho_{\mathrm{ref}} = B_0/a \in L^1 \cap L^2 \cap L^\infty`$ (no small-reflection hypothesis), triangular factorization of the Hermitian jump matrix $`G_{\mathrm{RH}} = \begin{pmatrix} d_{\mathrm{RH}} & \overline{\rho_{\mathrm{ref}}}\, e^{-i\Phi}\\ \rho_{\mathrm{ref}}\, e^{i\Phi} & 1\end{pmatrix}`$ ($`d_{\mathrm{RH}} = 1 + \lvert\rho_{\mathrm{ref}}\rvert^2`$, $`\Phi = 2\lambda X + 4\lambda^2 T`$) conjugated by the scalar Cauchy diagonal $`\Delta = \exp\bigl(J\,\mathcal{C}(\mathbf{1}_{\lambda < b_*}\log d_{\mathrm{RH}})\bigr)`$ ($`b_* = -X/(4T)`$) gives a coercive $`L^2`$ a priori bound $`\|h\|_2 \le C\|F\|_2 \to 0`$ uniformly in $`X`$, proving $`\sup_X \lvert q(X, T)\rvert \to 0`$ as $`T \to \infty`$. Applying this to $`q_-`$, $`q_l`$, $`q_r`$, and to the Darboux-removed profile $`\tilde q = q_+ + 4\eta P_{12}`$ ($`P = Y Y^\dagger/(Y^\dagger Y)`$ at $`i\eta`$, $`\tilde a = \frac{\lambda + i\eta}{\lambda - i\eta} a`$, $`\tilde B = B`$, $`p_{11} = P_{11}`$, $`p_{11}(0, T) = 1/2`$, $`\lvert q_+\rvert^2 - \lvert\tilde q\rvert^2 = -4\eta (p_{11})_X`$) yields*

```math
\lvert q_+(X, T)\rvert^2 \longrightarrow 4\eta^2\,\mathrm{sech}^2(2\eta X), \qquad \int_{-R}^R \lvert q_+(X, T)\rvert^2\,dX \longrightarrow 4\eta\tanh(2\eta R),
```

   *uniformly on compacts, whereas $`\sup_X \lvert q_-\rvert, \sup_X \lvert q_l\rvert, \sup_X \lvert q_r\rvert \to 0`$. Transferring to the exact equivariant $`S^2`$ PDE via Theorem 3.1(2) along any $`T(\delta) \to \infty`$ with $`T(\delta) \le d\log(1/\delta)`$ as $`\delta \to 0`$, the normalized work of $`q_+`$ inside $`\lvert z\rvert \le R/\delta`$ converges to $`4\eta\tanh(2\eta R)`$ (entered entirely through the boundaries when $`R < b - 1`$), whereas $`q_-`$, $`q_l`$, and $`q_r`$ empty every bounded $`X`$ window (stationary or moving).*

3. *(Pre-overlap encoding and separation attenuation bound.) The discrete zero $`i\eta`$ belongs to the joint initial slice before causal overlap (not created at collision). For fixed single-pulse shapes with $`m < \pi/2`$ separated by gap $`G`$, factoring out the first-channel exponential on each support leaves a transfer generator with diagonal $`(0, 2i\lambda)`$ and skew-Hermitian $`Q_{\mathrm{ZS}}`$ (unitary on $`\mathbb{R}`$ and contractive in operator norm $`\le 1`$ throughout $`\Im\lambda \ge 0`$), forcing every upper-half-plane zero of the pair to obey*

```math
\lvert a_l a_r\rvert \le e^{-2\eta G}, \qquad \eta \le \frac{\log\bigl(1 / \inf_{\Im\lambda \ge 0}\lvert a_l(\lambda) a_r(\lambda)\rvert\bigr)}{2 G},
```

   *where $`\lvert a_j\rvert \ge \cos m > 0`$ ensures finiteness of the numerator (bounding individual $`\eta`$ as $`G \to \infty`$; bounding the sum of weights over multiple zeros remains `OPEN`).*

### Tier II — Primary-Archive & Pure-Stdlib Verified Numerical Certificates (Tables 4–6)

All benchmarks in Tables 4–6 are bound to `packet_339/raw/data.json` inside `PAPER_XC_PRIMARY_INPUTS.zip` and independently recomputed from scratch in pure stdlib Python by `verify_paper_xc.py` (including exact `fractions.Fraction` verification of all 201 real-axis certificate nodes, pure-stdlib transfer-matrix evaluation at $`n = 16`$ matching `a(0)`, `a(0.5i)`, and `a(iη)` to $`\le 8.0 \times 10^{-15}`$, pure-stdlib midpoint initial budgets at $`n = 3200, \delta = 2^{-12}`$ to $`\le 5.6 \times 10^{-15}`$, and exact `sech` jet residuals across all five amplitudes).

**Table 4.** Zakharov–Shabat imaginary zero $`\eta`$, norm $`M`$, asymptotic bound fraction $`4\eta/M`$, and inner-gap window fraction ($`R = 0.4 < b - 1 = 0.5`$) for the certified smooth pair $`(b = 3/2, \ell = p = 1/50, m = 17/20)`$ (`packet_339/raw/data.json`, `roots` and `real`; exact rational real-axis minima $`\min \lvert a_+\rvert = 0.128844494296`$ and $`\min \lvert a_-\rvert = 0.147085123556`$ on 201 nodes certifying $`\lvert a_\sigma\rvert > 0.094 > 0.068`$, spectral zero residual $`\lvert a(i\eta)\rvert \le 7.782 \times 10^{-15}`$, weight identity exact `0`, window identity $`\le 8.674 \times 10^{-19}`$, grid convergence error $`\le 2.408 \times 10^{-8}`$).

| $`n`$ | $`a(0)`$ | $`a(0.5i)`$ | $`\eta`$ | $`\lvert a(i\eta)\rvert`$ | Norm $`M`$ | Bound fraction $`4\eta/M`$ | Window $`R = 0.4`$ fraction |
|---|---|---|---|---|---|---|---|
| `16` | `-0.128689347966` | `0.607813581557` | `0.0357850901962` | `7.782e-15` | `0.72840774883` | `0.196511309791` | `0.005624203571` |
| `32` | `-0.12868934801` | `0.607813563211` | `0.0357850910108` | `6.097e-15` | `0.728407755223` | `0.19651131254` | `0.005624203777` |
| `64` | `-0.128689348021` | `0.607813558632` | `0.0357850912142` | `7.155e-15` | `0.728407755232` | `0.196511313654` | `0.005624203841` |
| `128` | `-0.128689348024` | `0.607813557487` | `0.035785091265` | `7.137e-15` | `0.728407755232` | `0.196511313934` | `0.005624203857` |

**Table 5.** Exact full-field initial-slice equivariant budgets at $`\kappa = 1`$ across grid resolutions $`n \in \{3200, 6400\}`$ and amplitudes $`\delta = 2^{-6}, 2^{-8}, 2^{-10}, 2^{-12}`$ (`packet_339/raw/data.json`, `budgets`; exact equality of energies across left/right/flipped pulses `0`, exact opposite-flux parity `0`, energy identity residual $`\le 4.588 \times 10^{-16}`$, signed-flux identity $`\le 4.236 \times 10^{-22}`$, grid refinement energy error $`\le 1.252 \times 10^{-11}`$ and flux error $`\le 4.627 \times 10^{-10}`$, finest-amplitude norm match to $`M`$ within $`\le 4.931 \times 10^{-6}`$ and drift match to $`p M/3`$ within $`\le 9.157 \times 10^{-8}`$).

| $`n`$ | $`\delta`$ | Normalized pair energy | $`P_{\mathrm{left}} / \delta^2`$ | $`\min D`$ |
|---|---|---|---|---|
| `3200` | `0.015625` | `0.743118543777` | `0.00485586781733` | `1` |
| `3200` | `0.00390625` | `0.729327198142` | `0.00485605478445` | `1` |
| `3200` | `0.0009765625` | `0.72846522038` | `0.00485605151936` | `1` |
| `3200` | `0.000244140625` | `0.728411346795` | `0.00485605125689` | `1` |
| `6400` | `0.015625` | `0.74311854379` | `0.00485586827994` | `1` |
| `6400` | `0.00390625` | `0.729327198151` | `0.00485605524705` | `1` |
| `6400` | `0.0009765625` | `0.728465220389` | `0.00485605198196` | `1` |
| `6400` | `0.000244140625` | `0.728411346804` | `0.00485605171949` | `1` |

**Table 6.** Exact scalar-PDE residual at $`\kappa = 1`$ on the $`\mathrm{sech}(X) e^{iT}`$ envelope across three test points $`(X, \mathrm{phase}) \in \{(0, 0), (0.4, 0.6), (1, 1.4)\}`$ without and with the $`-\delta^3 c^3 (b^3 + \bar b^3)/12`$ third-harmonic correction (`packet_339/raw/data.json`, `jets`; centre remainder divided by $`\delta^7`$ bounded by $`\le 8.056 \times 10^{0}`$, corrected order deviation from $`5`$ bounded by $`\le 8.577 \times 10^{-2}`$, last-two bare order deviation from $`3`$ bounded by $`\le 4.398 \times 10^{-2}`$).

| $`\delta`$ | Bare residual | Corrected residual | Bare order | Corrected order |
|---|---|---|---|---|
| `0.2` | `8.338230e-04` | `1.158001e-03` | — | — |
| `0.1` | `2.164327e-04` | `3.840401e-05` | `1.945822615` | `4.91423629` |
| `0.05` | `3.080254e-05` | `1.218597e-06` | `2.81279737` | `4.977963507` |
| `0.025` | `3.969475e-06` | `3.822789e-08` | `2.956029114` | `4.99445193` |
| `0.0125` | `4.999241e-07` | `1.195773e-09` | `2.989167251` | `4.998610517` |

---

<a id="p340"></a>
## 4. Transverse Stripe Instability and Seed-Driven Work Transfer Across Neighbouring Sections (Package 340)

### Tier I — Exact Continuum Results

**Theorem 4.1 (2D Equivariant Focusing-NLS Reduction on Logarithmic Times and Sharp Linear Transverse Instability Band $`0 < k < \sqrt{3}`$):**
*Release $`y`$ translation invariance in the exact azimuthal $`x`$ equivariant class of Theorem 3.1 ($`x`$ period $`2\pi/\kappa`$, open $`z`$ axis, large $`y`$ period scaling as $`1/\delta`$; all energies per unit $`x`$ length).*

1. *(2D exact scalar PDE and uniform logarithmic-time validity.) On $`N(t, x, z, y) = (\sin f\cos\kappa x, \sin f\sin\kappa x, \cos f)`$ with $`\nabla = (\partial_z, \partial_y)`$, $`g = \nabla f`$, $`U = \sqrt{1 + \kappa^2\sin^2 f}`$, $`S = \sqrt{1 + \lvert g\rvert^2 - f_t^2}`$, unmodified $`\mathcal{L}_0 = 1 - U S`$ ($`D = U^2 S^2`$) yields the exact PDE*

```math
(1 + \lvert g\rvert^2) f_{tt} - 2 f_t g \cdot \nabla f_t - S^2 \Delta f + g^{\mathsf{T}} (\nabla^2 f) g + \frac{U'}{U} S^2 = 0, \qquad e = \frac{U(1 + \lvert g\rvert^2)}{S} - 1, \qquad \mathbf{p} = -\frac{U f_t g}{S}, \qquad e_t + \nabla \cdot \mathbf{p} = 0,
```

   *with identically zero $`x`$ averaged vector Noether charge for arbitrary $`y`$ dependence. Setting $`X = \delta z`$, $`Y = \delta y`$, $`T = \delta^2 t/(2\kappa)`$, fixed slow $`Y`$ period, matched initial data $`f(0) = 2\delta c\,\Re q_0(X, Y)`$, $`f_t(0) = 2\kappa\delta c\,\Im q_0(X, Y)`$, and $`f_a = \delta c(b + \bar b) - \frac{\delta^3 c^3}{12}(b^3 + \bar b^3)`$ ($`b = q e^{-i\kappa t}`$) reduces the dynamics to 2D focusing NLS $`i q_T + q_{XX} + q_{YY} + 2\lvert q\rvert^2 q = 0`$. Whenever $`\sup_{[0, T_*]} \|q\|_{H^3(\mathbb{R} \times \mathbb{T})} \le M_3`$ and smooth initial data are uniformly bounded in higher norms, there exists $`d > 0`$ independent of $`T_*`$ such that for $`0 \le T \le \min(T_*, d\log(1/\delta))`$ and sufficiently small $`\delta`$, $`D \ge 1/2`$,*

```math
\bigl\|\bigl(f - f_a,\ \partial_t(f - f_a)\bigr)\bigr\|_{H^{s+1} \times H^s(dz\,dy)} \le C \delta^2 e^{C T} \quad (s \ge 5), \qquad \frac{1}{2\kappa^2 c^2}\int_{(\delta z, \delta y) \in A} e\,dz\,dy = \int_A \lvert q\rvert^2\,dX\,dY + o(1),
```

   *uniformly over measurable sets $`A`$. Unlike the per-unit $`y`$ scaling of Theorem 3.1, total work over one growing physical $`y`$ period per unit $`x`$ length stays strictly $`O(1)`$ as $`\delta \to 0`$.*

2. *(Sharp linear transverse instability band $`0 < k < \sqrt{3}`$ and flux-storage balance.) Write $`a_* = 2\eta > 0`$ for the inverse stripe width of Package 339 (denoted $`a = 2\eta`$ in `packet_340/RELEASE.md`) and rescale $`\xi = a_* X`$, $`\upsilon = a_* Y`$, $`\tau = a_*^2 T`$, $`q = a_*\psi`$. Around the stripe $`\psi = e^{i\tau} S_0(\xi)`$ ($`S_0 = \mathrm{sech}\,\xi`$), cosine perturbations $`(u + i v)\cos(k\upsilon)`$ ($`k > 0`$, physical wavenumber $`a_*\delta k`$) satisfy*

```math
u_\tau = L_-(k) v, \qquad v_\tau = -L_+(k) u, \qquad L_- = -\partial_\xi^2 + 1 + k^2 - 2 S_0^2, \qquad L_+ = L_- - 4 S_0^2.
```

   *Using the exact Darboux factorizations $`D_j = \partial_\xi + j\tanh\xi`$, $`L_-(0) = D_1^* D_1`$, $`D_1 D_1^* = -\partial_\xi^2 + 1`$, $`L_+(0) = D_2^* D_2 - 3`$, $`D_2 D_2^* = L_-(0) + 3`$, the even-sector variational problem*

```math
\lambda(k)^2 = \sup_{u \neq 0}\frac{-\langle u, L_+(k) u\rangle}{\langle u, L_-(k)^{-1} u\rangle}
```

   *admits a unique positive real growth rate $`\lambda(k) > 0`$ for every $`0 < k < \sqrt{3}`$ (with lower bound $`\lambda^2 \ge k^2(3 - k^2)`$ from $`u = S_0^2`$ and small $`k`$ asymptotics $`\lambda(k) = 2k + O(k^3)`$ along the width/work mode $`g_0 = (S_0 + \xi S_0')/2`$, $`L_+(0) g_0 = -S_0`$), an exact threshold zero at $`k = \sqrt{3}`$, and a positive-definite quadratic energy for $`k > \sqrt{3}`$ (linear stability only, not nonlinear stability in full $`S^2`$). Normalizing $`I_{\mathrm{tr}} = \int S_0 u\,d\xi > 0`$ gives the exact flux-storage identity*

```math
\lambda I_{\mathrm{tr}} = k^2 \int S_0 v\,d\xi,
```

   *so on the half-period $`A_+ = \{\cos(k\upsilon) > 0\}`$ integrated over the **entire** $`\xi`$ axis, first-order work gain $`+4 h I_{\mathrm{tr}}/k`$ equals the exact transverse boundary inflow along $`\upsilon`$ and balances $`-4 h I_{\mathrm{tr}}/k`$ on $`A_-`$ (translation along $`\xi`$ and uniform phase shift contribute zero).*

**Theorem 4.2 (Seed-Driven Transverse Work Transfer on the Collision History at Matched Global Budgets):**
*Fix $`\sqrt{3}/2 < k < \sqrt{3}`$ (so only the first transverse harmonic is linearly unstable) and consider the certified separated pair $`(q_+, q_-)`$ of Theorem 3.2 on the cylinder with slow $`\upsilon`$ period $`2\pi/k`$.*

1. *(Uniform $`W^{3,\infty}`$ stripe convergence and complement bound.) From the asymptotic Riccati expansion $`\log a(iR) = \int q r\,dX`$ ($`r_1 = -\bar q`$, $`r_{n+1} = -(r_n)_X - q \sum_{j+l=n} r_j r_l`$), all higher $`H^j(\mathbb{R})`$ norms of the 1D NLS solutions remain uniformly bounded for all $`T \ge 0`$. Combining interpolation with the fact that on $`X > 0`$ at large $`T`$, $`P_{11}`$ cannot cross any fixed small level $`r_0 \in (0, 1/2)`$ from below (since $`(P_{11})_X \le -4\eta r_0(1 - r_0) + 2\|\tilde q\|_\infty\sqrt{r_0(1 - r_0)} < 0`$) together with phase control of $`P_{12}`$ upgrades Package 339's convergence to*

```math
e^{-i\theta(\tau)} \psi_+(\xi, \tau) = S_0(\xi) + o_{W^{3,\infty}}(1), \qquad \theta'(\tau) = 1 + o(1), \qquad \|\psi_-(\tau)\|_{W^{3,\infty}} \longrightarrow 0.
```

   *In the even $`(\xi, \upsilon)`$ subspace of $`H^3`$, the linearized semigroup $`\exp(\tau\mathcal{L})`$ on the invariant complement of the unique growing eigenvector $`e = (u, v)\cos(k\upsilon)`$ grows at most linearly, $`\|\exp(\tau\mathcal{L}) l\|_{H^3} \le C(1 + \tau)\|l\|_{H^3}`$ for $`\tau \ge 0`$: on harmonic $`1`$, the pair $`(u, v), (u, -v)`$ spans a nondegenerate plane with one negative direction for the quadratic form $`\langle u, L_+ u\rangle + \langle v, L_- v\rangle`$, whose form-orthogonal complement (orthogonal to **both** eigenlines) is invariant and strictly positive while the remaining decaying eigenline $`(u, -v)`$ decays as $`e^{-\lambda\tau}`$; harmonic $`0`$ carries at-most-linear secular growth on $`(g_0, 0), (0, S_0)`$ with coercive complement; and harmonics $`\ge 2`$ enjoy uniform $`H^1`$ coercivity (lifted to $`H^3`$ by ellipticity).*

2. *(Identical initial-slice seed, matched global budgets, and non-vanishing half-period work transfer.) Pulling back $`e`$ along the invertible linearized 1D flow from $`\tau_0`$ to $`\tau = 0`$ around $`\psi_+`$ and approximating by a fixed smooth compactly supported even $`\xi`$ first-cosine-harmonic profile yields an initial seed of amplitude $`\sigma > 0`$ (existential; it may enter the initial gap while carrying vanishing $`O(\sigma^2)`$ initial work). Adding the **identical** seed to both $`q_+`$ and $`q_-`$ and applying scalar initial rescalings $`1 + O(\sigma^2)`$ matches total initial energy $`E`$ identically across both preparations while preserving $`P_z = P_y = 0`$ (for $`q_-`$ via the exact joint symmetry $`(\xi, \upsilon) \mapsto (-\xi, \upsilon + \pi/k)`$ plus $`\upsilon \mapsto -\upsilon`$) and zero $`x`$ averaged vector Noether charge. Decomposing the perturbation as $`w = h e + l`$ (with $`\|u\|_2 = 1`$ and $`l`$ in the invariant complement) and introducing the adapted cone norm $`L_* = \|l\|_* = \sup_{s \ge 0} e^{-\lambda s/4}\|\exp(s\mathcal{L}) l\|_{H^3}`$, entering the unstable cone $`L_* \le \gamma h`$ at $`\tau_0`$ drives the positive pair to fixed small exit amplitude $`h_* > 0`$ at*

```math
\tau_\sigma = \left(\frac{1}{\lambda} + o(1)\right)\log(1/\sigma), \qquad W_+(\tau_\sigma) - W_+(0) = \frac{4 h_* I_{\mathrm{tr}}}{k} + O(\gamma h_* + h_*^2) + o(1), \qquad \Delta W_- = -\Delta W_+,
```

   *where $`W_\pm`$ denote the work integrals on the two half-period regions $`A_\pm`$ (not the preparations $`q_\pm`$), with first-harmonic work modulus $`2\pi h_* I_{\mathrm{tr}}/k + O(\gamma h_* + h_*^2) + o(1)`$ independent of the choice of $`\upsilon`$ origin (while the signed cosine projection depends on the origin and shifting $`\upsilon`$ by half a period swaps $`A_+ \leftrightarrow A_-`$), whereas on the exact same time $`\tau_\sigma`$ the flipped pair $`q_-`$ changes by $`o(1)`$. Choosing $`\sigma = \delta^\beta`$ with fixed $`\beta > 0`$ small enough that $`\beta/(\lambda a_*^2) < d`$ transfers this non-vanishing half-period work transfer to the exact equivariant $`S^2`$ PDE at physical time $`t_\sigma = \frac{2\kappa}{a_*^2 \delta^2}(\lambda^{-1} + o(1))\log(1/\sigma)`$ with $`D \ge 1/2`$. (Zero seed gives strictly zero transfer by symmetry; post-exit evolution beyond $`h_*`$ is `OPEN`.)*

### Tier II — Primary-Archive & Pure-Stdlib Verified Numerical Certificates (Tables 7–9)

All benchmarks in Tables 7–9 are bound to `packet_340/raw/data.json` inside `PAPER_XC_PRIMARY_INPUTS.zip` and independently recomputed from scratch in pure stdlib Python by `verify_paper_xc.py` (including pure-stdlib circulant Fourier eigenmode verification of $`L v = \lambda u`$ and $`A u = -\lambda v`$ on $`(R, n) = (14, 192)`$ to $`\le 1.371 \times 10^{-11}`$, pure-stdlib 12-node Gauss–Legendre physical section energy and signed $`y`$ flux recomputation at $`(\mu = 2^{-9}, n_\phi = 16)`$ to $`\le 5.0 \times 10^{-13}`$, and independent verification of the archived pre-repair failure `packet_340/raw/failed.json`).

**Table 7.** Transverse stripe linear instability dispersion curve on the fine grid $`(R, n) = (22, 384)`$ (`packet_340/raw/data.json`, `bands[2]`; Cholesky factorization error $`\le 5.969 \times 10^{-13}`$, eigenmode residual $`\le 1.238 \times 10^{-8}`$, squared-rate identity $`\le 2.221 \times 10^{-16}`$, threshold residual at $`k = \sqrt{3}`$ bounded by $`\le 6.061 \times 10^{-11}`$, small $`k`$ ratio deviation $`\lvert\lambda/(2k) - 1\rvert \le 1.769 \times 10^{-3}`$ at $`k = 0.05`$, grid refinement error vs. $`(18, 288)`$ bounded by $`\le 4.964 \times 10^{-10}`$).

| $`k`$ | Lowest level $`w_0`$ | Growth rate $`\lambda`$ | $`\lambda / (2k)`$ | Eigenmode residual |
|---|---|---|---|---|
| `0.05` | `-0.00996465866` | `0.0998231368988` | `0.998231368988` | `1.238e-08` |
| `0.1` | `-0.03945290005` | `0.198627541004` | `0.993137705021` | `2.227e-09` |
| `0.25` | `-0.2322851177` | `0.481959664025` | `0.96391932805` | `1.078e-10` |
| `0.5` | `-0.8064367081` | `0.898018211435` | `0.898018211435` | `1.241e-10` |
| `1` | `-2.157402512` | `1.46880989662` | `0.734404948308` | `5.610e-11` |
| `1.5` | `-1.759605156` | `1.32650109542` | `0.442167031808` | `3.896e-11` |
| `1.72` | `-0.1272655407` | `0.356742961619` | `0.103704349308` | `1.536e-11` |
| `1.73205080757` | `6.0608e-11` | `0` | `0` | `3.647e-11` |
| `1.76` | `0.3122419708` | `0` | `0` | `3.316e-11` |

**Table 8.** Grid convergence of the growing $`k = 1`$ transverse eigenmode (`packet_340/raw/data.json`, `bands`; mode norm error $`\le 2.221 \times 10^{-16}`$, projection $`I_{\mathrm{tr}}`$ error `0`, projection $`\int S_0 v\,d\xi`$ error $`\le 4.441 \times 10^{-16}`$, continuity identity $`\lvert\lambda I_{\mathrm{tr}} - \int S_0 v\,d\xi\rvert \le 1.344 \times 10^{-13}`$, tail bound $`\le 1.667 \times 10^{-7}`$).

| $`R`$ | $`n`$ | $`\lambda`$ | $`I_{\mathrm{tr}}`$ | $`\int S_0 v\,d\xi`$ | Eigenmode residual | Tail max |
|---|---|---|---|---|---|---|
| `14` | `192` | `1.46880989663` | `1.30452105631` | `1.91609343787` | `1.518e-11` | `1.667e-07` |
| `18` | `288` | `1.46880989664` | `1.30452105631` | `1.91609343789` | `4.322e-11` | `1.254e-09` |
| `22` | `384` | `1.46880989662` | `1.30452105631` | `1.91609343786` | `5.610e-11` | `1.218e-11` |

**Table 9.** Instantaneous full-field transverse work storage, signed $`y`$ boundary inflow, and flux-to-storage rate ratio at $`k = 1, \kappa = 1, h = 10^{-3}`$ (`packet_340/raw/data.json`, `sections`; face parity exact `0`, inverse-metric and canonical momentum checks $`\le 6.506 \times 10^{-16}`$, determinant check $`\le 8.882 \times 10^{-16}`$, phase-reversal symmetry $`\le 2.665 \times 10^{-15}`$, phase-grid refinement $`n_\phi = 16 \to 32`$ change $`\le 1.679 \times 10^{-13}`$, finest-scale $`\mu = 2^{-9}`$ relative errors vs. $`4 I_{\mathrm{tr}}`$ and $`4 \int S_0 v\,d\xi`$ bounded by $`\le 2.108 \times 10^{-6}`$ and $`\le 1.789 \times 10^{-6}`$, and absolute difference $`\lvert F/W - \lambda\rvert \le 4.692 \times 10^{-7}`$).

| $`\mu = a_*\delta`$ | Phases $`n_\phi`$ | Stored $`\Delta W/h`$ | Transfer $`F/h`$ | Rate ratio $`F/W`$ | $`\min D`$ |
|---|---|---|---|---|---|
| `0.125` | `16` | `5.2646137722` | `7.72090847007` | `1.46656693238` | `0.979129371147` |
| `0.03125` | `16` | `5.22090525546` | `7.6678836913` | `1.46868853506` | `0.998695585723` |
| `0.0078125` | `16` | `5.21826020139` | `7.66459303236` | `1.46880238558` | `0.999918474108` |
| `0.001953125` | `16` | `5.21809522245` | `7.66438745615` | `1.46880942747` | `0.999994904632` |
| `0.125` | `32` | `5.2646137722` | `7.72090847007` | `1.46656693238` | `0.979129371147` |
| `0.03125` | `32` | `5.22090525546` | `7.6678836913` | `1.46868853506` | `0.998695585723` |
| `0.0078125` | `32` | `5.21826020139` | `7.66459303236` | `1.46880238558` | `0.999918474108` |
| `0.001953125` | `32` | `5.21809522245` | `7.66438745615` | `1.46880942747` | `0.999994904632` |

---

<a id="p341"></a>
## 5. Open-Plane Radial Concentration Versus Escape and the Universal Positive Determinantal Scale Coefficient (Package 341)

### Tier I — Exact Continuum Results

**Theorem 5.1 (Pre-Transport Virial Criterion, Paired Concentration vs. Escape at Pointwise-Identical Energy and Stress, and Strictly Empty-Core Annuli):**
*Open both slow spatial coordinates $`r = (z, y) \in \mathbb{R}^2`$ in the exact $`x`$ equivariant class of Theorem 4.1 ($`x`$ period $`2\pi/\kappa`$, $`K = \kappa^2`$, $`c = [K(1 + 2K)]^{-1/2}`$, finite work per unit $`x`$ length, zero $`x`$ averaged vector charge; this is a companion open-plane radial setup, not a proof that Package 340's post-exit stripe enters this radial class).*

1. *(Open-plane 2D critical NLS reduction, virial criterion, and initial-slice radial-flux readout.) On every finite smooth interval of $`i q_T + \Delta_X q + 2\lvert q\rvert^2 q = 0`$ on $`\mathbb{R}^2`$ ($`X = \delta r`$, $`T = \delta^2 t/(2\kappa)`$) with matched initial data $`f(0) = 2\delta c\,\Re q_0(X)`$, $`f_t(0) = 2\kappa\delta c\,\Im q_0(X)`$, the same $`H^{s+1} \times H^s`$ ($`s \ge 5`$) quasilinear energy-Gronwall estimate yields $`D_{\det} \ge 1/2`$ and uniform window convergence $`\frac{1}{2 K c^2}\int_{\delta r \in B} e\,d^2 r = \int_B \lvert q\rvert^2\,d^2 X + o(1)`$ as $`\delta \to 0`$. Defining $`M = \int\lvert q\rvert^2`$, $`G = \int\lvert\nabla q\rvert^2`$, $`P_4 = \int\lvert q\rvert^4`$, $`H = G - P_4`$, $`V = \int\lvert X\rvert^2\lvert q\rvert^2`$, $`J = \int X\cdot\Im(\bar q\nabla q)`$, and chirp-reduced energy $`H_{\mathrm{rad}} = \min_b H[e^{-i b \lvert X\rvert^2/4} q] = H - J^2/V`$, smooth finite-variance solutions obey (with the physical radial-flux readout evaluated on the initial slice $`t = 0`$)*

```math
V' = 4 J, \qquad J' = 2 H, \qquad V(T) = V(0) + 4 J(0) T + 4 H T^2, \qquad \left.\frac{1}{2\kappa c^2}\int r \cdot \mathbf{p}\,d^2 r\right|_{t = 0} = J + 2\int u v + O(\delta^2),
```

   *where $`q_0 = u + i v`$ and $`\lvert 2\int u v\rvert \le M`$, so whenever $`\lvert J\rvert > M`$ the sign of $`J`$ is directly readable from the initial-slice ($`t = 0`$) physical moment $`\int r \cdot \mathbf{p}`$ at small $`\delta`$.*

2. *(Radial mass threshold, paired concentration vs. escape, and strictly empty-core annuli.) Define the radial Gagliardo–Nirenberg threshold*

```math
M_* = \inf_{0 \neq u \in H^1_{\mathrm{rad}}(\mathbb{R}^2)} \frac{\|u\|_2^2 \|\nabla u\|_2^2}{\|u\|_4^4} \in [2, 2\pi].
```

   *For $`M < M_*`$, $`H \ge (1 - M/M_*) G`$ prevents gradient blowup and shrinking-scale concentration; $`M_*`$ is attained by a smooth positive rapidly decaying radial solution $`Q`$ of $`-\Delta Q + Q - 2Q^3 = 0`$ with $`\int Q^2 = \int \lvert\nabla Q\rvert^2 = \int Q^4 = M_*`$ (scale-indifferent at $`M = M_*`$ via $`q = e^{iT} Q`$ and pseudoconformal chirps). Consider the annular family $`q_0^{(b)} = h(X) e^{i b \lvert X\rvert^2/4}`$ with $`h(X) = A \lvert X\rvert^2 e^{-\lvert X\rvert^2/2}`$ ($`M = 2\pi A^2`$, $`V = 6\pi A^2`$, $`G[h] = M`$, $`P_4 = 3\pi A^4/4`$, $`J = b V/2`$, $`H_{\mathrm{rad}} = H[h] = M(1 - 3A^2/8) < 0`$ whenever $`A^2 > 8/3`$):*
   - *For both zero-velocity data ($`b = 0`$, where $`f_t \equiv 0`$, $`\Pi \equiv 0`$, $`\mathbf{p} \equiv 0`$ everywhere) and inward data ($`b = -B < 0`$), the unchirped radial NLS solution $`w`$ loses smoothness at finite $`T_* \le \sqrt{V/(-4 H[h])}`$ (resp. $`T_c = T_*/(1 + B T_*) < 1/B`$ via the exact pseudoconformal transform $`q^{(b)}(X, T) = \ell^{-1} e^{i b \lvert X\rvert^2/(4\ell)} w(X/\ell, T/\ell)`$, $`\ell = 1 + b T`$). Rescaling by $`r_j = G(T_j)^{-1/2} \to 0`$ and using the radial decay bound $`\lvert u_j(R)\rvert^2 \le \sqrt{M}/(\pi R)`$ plus local $`H^1`$ compactness yields, for each prescribed $`\varepsilon > 0`$ and late subsequence times $`T_j`$, $`\int_{\lvert X\rvert < C_\varepsilon r_j}\lvert q(X, T_j)\rvert^2\,d^2 X \ge M_* - \varepsilon`$. Taking a diagonal sequence $`\varepsilon_j \downarrow 0`$ with $`C_{\varepsilon_j} r_j \to 0`$ together with a common decreasing sequence $`\delta_j \downarrow 0`$ satisfying $`\delta_j / r_j \to 0`$, $`D_{\det} \ge 1/2`$, and full-PDE transfer error $`< 1/j`$ for both opposite chirp directions on $`[0, T_j]`$, and setting $`B_j = \{\lvert X\rvert < C_{\varepsilon_j} r_j\}`$, proves*

```math
\liminf_{j \to \infty} \frac{\int_{\delta_j r \in B_j} e(t_j, r)\,d^2 r}{\int e(0, r)\,d^2 r} \ge \frac{M_*}{M}, \qquad t_j = \frac{2\kappa T_j}{\delta_j^2},
```

*with the same lower bound for the central strip $`\lvert Y\rvert < C_{\varepsilon_j} r_j`$ integrated over all $`z`$ (at $`A = 2`$, $`M = 8\pi`$, unconditionally $`\ge 2/(8\pi) = 1/(4\pi) \approx 7.958\%`$; physical core radius $`C_{\varepsilon_j} r_j/\delta_j`$ may still grow, and envelope blowup does not prove a full-PDE singularity or arrest at $`D_{\det} \downarrow 0`$). Replacing $`h`$ at $`A = 2`$ by smooth compact cutoffs $`h_{r, R} = h [1 - \chi(X/r)] \chi(X/R)`$ ($`0 < 2r < R`$) — choosing **first** a sufficiently large fixed $`R`$, **then** a sufficiently small fixed $`r`$, and **only then** letting $`\delta \downarrow 0`$ (without uniformity in $`r, R`$) — preserves all three strict inequalities ($`H[h] < 0`$, $`4\|h\|_{\mathcal{A}}^2 < 64`$, $`32 V > M`$), creating an identically vacuum core disk $`\lvert r\rvert \le r/\delta`$ and exterior $`\lvert r\rvert \ge 2R/\delta`$ whose entire observed concentration enters through the boundary equally across equal-angle sectors.*
   - *For outward data $`b = +B > 64 A^2 / e^2`$ (time-reversed relative to $`b = -B`$; Wiener-algebra existence lower bound $`T_* \ge 1/(4\|h\|_{\mathcal{A}}^2) = e^2/(64 A^2) > 1/B`$, where $`\|h\|_{\mathcal{A}} = 4\lvert A\rvert / e`$), $`q^{(B)}`$ is global and smooth for all $`T \ge 0`$ with $`\sup\lvert q^{(B)}\rvert \le C/(1 + B T)`$ and uniformly bounded $`H^3`$, emptying every shrinking ball/strip and every bounded-area $`X`$ window (stationary or moving), even though $`b = -B`$ and $`b = +B`$ share **pointwise identical** initial $`N, e, D_{\det}`$ and spatial stresses together with identical global $`E, P = 0, \mathbf{Q}_x = 0`$, $`H`$, and $`H_{\mathrm{rad}}`$. In the exact equivariant $`S^2`$ PDE, the energy-Gronwall bound of Theorem 5.1(1) transfers this escape identically: the normalized work of $`b = +B`$ vanishes in $`B_j`$ at the paired times $`t_j`$ along the same diagonal $`(\delta_j)`$, as well as in every fixed or uniformly moving bounded-area $`X`$ window along any $`T(\delta) \to \infty`$ with $`T(\delta) \le d\log(1/\delta)`$.*

**Theorem 5.2 (Sixth-Order Determinantal Scale-Selection Coefficient $`B_* > 0`$ for All $`\kappa > 0`$, Restricted Fixed-Action Minimum, Conditional Periodic Branch, and Exact Spatial Virial):**
*Set $`\theta = \omega t`$, $`d = K - \omega^2`$ ($`K = \kappa^2 > 0`$), $`s > 0`$, $`X = \sqrt{s}\, r`$, and define the cycle-averaged determinantal functional and cycle action*

```math
F = \int \left\langle \sqrt{1 + K \sin^2 f}\,\sqrt{1 + s\lvert\nabla_X f\rvert^2 - (K - d) f_\theta^2} - 1\right\rangle \frac{d^2 X}{s}, \qquad I = -\partial_\omega F = \int \langle \Pi \cdot N_\theta\rangle\,d^2 r, \qquad \overline{E} = F + \omega I.
```

1. *(Exact sixth-order expansion and universal positivity $`B_* > 0`$ without numerical constants.) Taking $`d = O(s)`$ and $`n`$ in a compact neighbourhood of $`1`$ on the stationary-third-harmonic test family $`f = \sqrt{s}\, A + s^{3/2} B`$ with $`A = 2 c \sqrt{n}\, Q \cos\theta`$ and $`B = -c^3 n^{3/2} Q^3 \cos(3\theta)/6`$ ($`Q`$ solving $`-\Delta Q + Q - 2Q^3 = 0`$, $`C = c^2 M_*`$, $`M_6 = \int Q^6`$, $`G_2 = \int Q^2 \lvert\nabla Q\rvert^2 = (2 M_6 - M_*)/3`$), expanding both square roots to sixth order in $`f`$ (including the $`+K c^6 n^3 Q^6/18`$ contribution of $`B`$, while arbitrary smooth decaying $`O(s^{3/2})`$ first-harmonic shape perturbations drop out at $`d = s, n = 1`$ through order $`s^2`$ by the $`Q`$ equation) gives*

```math
F(n, s, d) = C n d + C(n - n^2) s + A_1 n^2 d s + (A_2 n^2 + A_3 n^3) s^2 + O(s^3),
```

   *with $`A_1 = 2 K c^4 M_*`$, $`A_2 = 2 K c^4 G_2`$, and $`A_3 = (K/2 + 2 K^2) c^6 M_6`$, where the Taylor remainders and their derivatives with respect to $`n`$ and $`d/s`$ are uniform on compact subsets of $`(n, d/s)`$ by smoothness and rapid decay of $`Q`$ (and analytic in $`s`$ after dividing by $`s`$ on the test family). Defining $`D_* = A_1 + A_2 + A_3`$ and $`B_* = D_* - C/(4K)`$, Cauchy–Schwarz ($`M_6 M_* \ge (\int Q^4)^2 = M_*^2`$) implies*

```math
\frac{4 K D_*}{C} = \frac{2(1 + 4 K)}{(1 + 2 K)^2}\,\frac{M_6}{M_*} + \frac{16 K}{3(1 + 2 K)}\left(1 + \frac{M_6}{M_*}\right) \ge \frac{2(1 + 4 K)}{(1 + 2 K)^2} + \frac{32 K}{3(1 + 2 K)} > 1, \qquad B_* = D_* - \frac{C}{4 K} > 0 \quad (\forall\, K > 0).
```

2. *(Restricted fixed-action size minimum, conditional periodic branch, and exact spatial virial.) Fixing trial cycle action $`I`$ with small $`j = I/(2\kappa) - C = O(s)`$ and eliminating $`(n, d)`$ stationarily ($`d = s + O(s^2)`$, $`n = 1 + O(s)`$) reduces $`\overline{E} - \kappa I`$ to*

```math
\overline{E} - \kappa I = -j s + B_* s^2 + O(s^3),
```

   *which has a strict minimum in scale $`s = j/(2 B_*) + O(j^2)`$ for small $`j > 0`$ (and no small positive stationary scale for $`j \le 0`$; this is a minimum in scale on the reduced family after two stationary eliminations, NOT a global minimum over all time profiles, since the third harmonic has negative quadratic form in $`F`$). Conditionally, if a smooth localized periodic solution branch of the exact equivariant PDE exists with leading harmonic at $`s = d, n = 1`$ and regular odd $`\sqrt{d}`$ expansion, then*

```math
F_{\mathrm{on}} = C d + D_* d^2 + O(d^3), \qquad I_{\mathrm{on}} = 2\kappa C + 4\kappa B_* d + O(d^2), \qquad E_{\mathrm{on}} - \kappa I_{\mathrm{on}} = -B_* d^2 + O(d^3),
```

   *and spatial dilation $`f(\theta, r) \mapsto f(\theta, r/\lambda)`$ at fixed $`\omega`$ enforces the exact spatial virial check*

```math
2 F = \int\left\langle \frac{U}{S}\lvert\nabla_r f\rvert^2\right\rangle d^2 r, \qquad E = \omega I + \frac{1}{2}\int\left\langle \frac{U}{S}\lvert\nabla_r f\rvert^2\right\rangle d^2 r.
```

   *(Existence of such a radiation-free periodic branch — requiring vanishing third-harmonic radiation on the circle $`\lvert p\rvert = \sqrt{9\omega^2 - K}`$ whenever $`3\omega > \kappa`$ — and conservation of $`I`$ during collapse remain `OPEN`.)*

### Tier II — Primary-Archive & Pure-Stdlib Verified Numerical Certificates (Tables 10–12)

All benchmarks in Tables 10–12 are bound to `packet_341/raw/data.json` inside `PAPER_XC_PRIMARY_INPUTS.zip` and independently recomputed from scratch in pure stdlib Python by `verify_paper_xc.py` (including pure-stdlib midpoint radial integration at $`n = 8192, b = -64, \delta = 1/2048`$ matching `E` and `W` to $`\le 7.731 \times 10^{-12}`$, pure-stdlib Simpson integration of all five ground-state integrals on both BVP grids to $`\le 6.440 \times 10^{-15}`$, exact Cauchy–Schwarz verification of $`4 K D_*/C > 1`$, and pure-stdlib 16-phase action-functional recomputation of $`F, I, E`$ at $`\kappa = 1, s = 0.004`$ to $`\le 1.777 \times 10^{-15}`$).

**Table 10.** Initial-slice radial annular moments ($`\kappa = 1, A = 2`$, $`M = 8\pi`$, $`H_{\mathrm{rad}} = -4\pi`$) and exact full-field readouts at $`\delta = 1/2048`$ (with $`\min D`$ taken across $`\delta \in \{2^{-5}, 2^{-7}, 2^{-9}, 2^{-11}\}`$; `packet_341/raw/data.json`, `packets`; moment relative error $`\le 5.722 \times 10^{-6}`$, quadrature check $`2\int u v = 8\pi\,\Im[(1 - i b/2)^{-3}]`$ error $`\le 3.467 \times 10^{-9}`$, paired $`b = \pm 64`$ energy/determinant/opposite-moment match exact `0`, current residual $`\le 5.685 \times 10^{-14}`$, determinant residual $`\le 6.662 \times 10^{-16}`$, finest $`\delta`$ energy limit error $`\le 3.664 \times 10^{-4}`$ and radial-moment limit error $`\le 1.986 \times 10^{-7}`$).

| $`n`$ | $`b`$ | $`H_{\mathrm{rad}}`$ | $`J`$ | $`2\int u v`$ | Normalized $`E`$ | Normalized moment | $`\min D`$ (all $`\delta`$) |
|---|---|---|---|---|---|---|---|
| `8192` | `0` | `-12.5662987098` | `0` | `0` | `25.1327402302` | `0` | `1` |
| `8192` | `-64` | `-12.5662987098` | `-2412.74315795` | `7.625107e-04` | `25.1419496038` | `-2412.74287456` | `0.999608522849` |
| `8192` | `64` | `-12.5662987098` | `2412.74315795` | `-7.625107e-04` | `25.1419496038` | `2412.74287456` | `0.999608522849` |
| `16384` | `0` | `-12.5663526381` | `0` | `0` | `25.13274023` | `0` | `1` |
| `16384` | `-64` | `-12.5663526381` | `-2412.74315796` | `7.625075e-04` | `25.1419496037` | `-2412.74287456` | `0.999608804177` |
| `16384` | `64` | `-12.5663526381` | `2412.74315796` | `-7.625075e-04` | `25.1419496037` | `2412.74287456` | `0.999608804177` |

**Table 11.** Radial positive ground-state BVP profile $`-\Delta Q + Q - 2Q^3 = 0`$ and Pohozaev integrals (`packet_341/raw/data.json`, `profiles`; uniform grid error $`\le 3.553 \times 10^{-15}`$, Simpson quadrature self-consistency $`\le 6.440 \times 10^{-15}`$, coarse-to-fine profile resolution change $`\le 2.958 \times 10^{-7}`$, Pohozaev identities $`G = P_4 = M`$ and $`3 G_2 = 2 M_6 - M`$ within $`\le 6.460 \times 10^{-7}`$, giving numerical mass benchmark $`M_{\mathrm{num}}/(8\pi) \approx 23.278\%`$ inside the proved bracket $`2 \le M_* \le 2\pi`$).

| $`R`$ | $`n`$ | Nodes | Max RMS residual | $`Q(0)`$ | $`M`$ | $`G`$ | $`P_4`$ | $`M_6`$ | $`G_2`$ |
|---|---|---|---|---|---|---|---|---|---|
| `14` | `700` | `833` | `9.349e-08` | `1.56001959166` | `5.85044841965` | `5.8504479521` | `5.85044902887` | `8.88502424564` | `3.97319745749` |
| `18` | `1800` | `2753` | `9.986e-10` | `1.56001959205` | `5.85044827214` | `5.8504482432` | `5.85044831027` | `8.88502161799` | `3.97319816129` |

**Table 12.** Determinantal sixth-order action coefficient $`D_*`$, fixed-action scale coefficient $`B_*`$, and stationary third-harmonic ratio across phase grids $`n_\phi \in \{16, 32\}`$, $`\kappa \in \{0.5, 1, 2\}`$, and scales $`s \in \{0.004, 0.001, 0.00025, 6.25 \times 10^{-5}\}`$ (`packet_341/raw/data.json`, `actions`; Legendre identity $`\lvert E - F - \omega I\rvert \le 3.553 \times 10^{-15}`$, fixed-action constraint $`\lvert I - 2\kappa C\rvert \le 8.332 \times 10^{-13}`$, stationarity $`\lvert F_n\rvert/s^2 \le 2.479 \times 10^{-8}`$, finest $`s`$ convergence to $`D_*`$, $`B_*`$, and the $`+K c^6 M_6/18`$ third-harmonic term within $`\le 7.144 \times 10^{-3}`$, $`\le 8.438 \times 10^{-3}`$, and $`\le 1.746 \times 10^{-3}`$).

| Phases $`n_\phi`$ | $`\kappa`$ | $`s`$ | Exact $`D_*`$ | Trial $`D_{\mathrm{eff}}`$ | Exact $`B_*`$ | Fixed $`I`$ $`B_{\mathrm{eff}}`$ | Third-harmonic ratio |
|---|---|---|---|---|---|---|---|
| `16` | `0.5` | `0.004` | `77.050115098` | `75.7605969194` | `61.4489193123` | `60.5025777977` | `0.8929067431` |
| `16` | `0.5` | `0.001` | `77.050115098` | `76.71987533` | `61.4489193123` | `61.2095972308` | `0.972356305581` |
| `16` | `0.5` | `0.00025` | `77.050115098` | `76.9564577876` | `61.4489193123` | `61.3783182075` | `0.993033444833` |
| `16` | `0.5` | `6.25e-05` | `77.050115098` | `76.9836104766` | `61.4489193123` | `61.3881961726` | `0.998254852556` |
| `16` | `1` | `0.004` | `3.00571984729` | `2.99404348529` | `2.51818247899` | `2.50073482883` | `0.919212972084` |
| `16` | `1` | `0.001` | `3.00571984729` | `3.00245060748` | `2.51818247899` | `2.51347487712` | `0.979675911027` |
| `16` | `1` | `0.00025` | `3.00571984729` | `3.00355580087` | `2.51818247899` | `2.51565919029` | `0.994910962778` |
| `16` | `1` | `6.25e-05` | `3.00571984729` | `2.99979501603` | `2.51818247899` | `2.51216749803` | `0.998728173932` |
| `16` | `2` | `0.004` | `0.0671146441394` | `0.0670511553067` | `0.056957615633` | `0.0568282171459` | `0.925223010551` |
| `16` | `2` | `0.001` | `0.0671146441394` | `0.0670707151548` | `0.056957615633` | `0.056897207612` | `0.981288063088` |
| `16` | `2` | `0.00025` | `0.0671146441394` | `0.0669914993602` | `0.056957615633` | `0.0568303590853` | `0.995322287855` |
| `16` | `2` | `6.25e-05` | `0.0671146441394` | `0.0666352030845` | `0.056957615633` | `0.0564770630263` | `0.998725351985` |
| `32` | `0.5` | `0.004` | `77.050104619` | `75.7612580202` | `61.4489092266` | `60.5032418322` | `0.892906777267` |
| `32` | `0.5` | `0.001` | `77.050104619` | `76.7225554875` | `61.4489092266` | `61.2122805252` | `0.97235631435` |
| `32` | `0.5` | `0.00025` | `77.050104619` | `76.967215488` | `61.4489092266` | `61.3890790362` | `0.993033448018` |
| `32` | `0.5` | `6.25e-05` | `77.050104619` | `77.0266786851` | `61.4489092266` | `61.4312689322` | `0.998254873151` |
| `32` | `1` | `0.004` | `3.00571972761` | `2.99412738501` | `2.5181823716` | `2.50081865269` | `0.919212990257` |
| `32` | `1` | `0.001` | `3.00571972761` | `3.00278693009` | `2.5181823716` | `2.51381112415` | `0.979675919083` |
| `32` | `1` | `0.00025` | `3.00571972761` | `3.00490182507` | `2.5181823716` | `2.51700515719` | `0.994910942936` |
| `32` | `1` | `6.25e-05` | `3.00571972761` | `3.00517982642` | `2.5181823716` | `2.51755261615` | `0.998727498409` |
| `32` | `2` | `0.004` | `0.0671146456584` | `0.0670581651609` | `0.0569576174082` | `0.0568352230002` | `0.925223056962` |
| `32` | `2` | `0.001` | `0.0671146456584` | `0.0670987604508` | `0.0569576174082` | `0.056925248737` | `0.981287146612` |
| `32` | `2` | `0.00025` | `0.0671146456584` | `0.0671036863456` | `0.0569576174082` | `0.0569425360197` | `0.995320581323` |
| `32` | `2` | `6.25e-05` | `0.0671146456584` | `0.0670839537392` | `0.0569576174082` | `0.0569258986616` | `0.998839808142` |

---

## 6. Tier III — Explicit Exclusions, Pre-Repair Diagnostic Records, and `OPEN` Ledger

### 6.1 Rejected Interpretations and Sealed Pre-Repair Diagnostics

Every rejected interpretation from `packet_338..341/REJECTED.md` and both archived pre-repair diagnostics (`packet_338/CORRECTION.md` with `raw/first.json` and `packet_340/REPAIR.md` with `raw/failed.json`) are recorded explicitly:

- **Package 338 (`packet_338/REJECTED.md` & `CORRECTION.md`):**
  1. Return on the slow soft-mode line $`b(t, z)`$ does **not** return the full field and canonical momenta; the forced source $`A = -2(2 - H) U`$ has strictly positive norm and excites at least one positive-frequency transverse mode.
  2. Zero midpoint energy flux $`S(t, 0) \equiv 0`$, zero total momentum, and zero torus-integrated vector charge do **not** preclude two-sided energy outflow, which must be measured at both exterior ends of the window.
  3. Infinite time until the last nonzero interior reading — even with a logarithmically divergent time integral of local work density — is fully compatible with complete local emptying under Theorem 2.2(1).
  4. Long retention of a fixed fraction of total **input** work is rejected: Theorem 2.2(2) normalizes by secondary wake work $`E_*`$, whose ratio $`O(\varepsilon^2 L^2)`$ to input work vanishes along this diagonal controlling the full PDE on $`O(\nu L^2)`$ intervals.
  5. Dimensionless single-branch verification ($`\nu = 1`$) does not determine the numerical eigenvalues of the square-torus operator $`H`$.
  6. *Pre-repair diagnostic (`packet_338/CORRECTION.md`, `packet_338/raw/first.json`):* In the initial run, boundary outflow was inflated by a factor of $`L`$ (giving `24.049` at $`L = 32`$ and `100.269` at $`L = 128`$ instead of `0.7515` and `0.7832`) due to omitting the Jacobian factor $`1/L`$ relative to the rescaled window energy, the half-window envelope integral omitted the symmetry factor of `2` (`0.1073` vs. `0.2149`), frequency quadrature at $`s = 1.5`$ drifted by $`\sim 3 \times 10^{-4}`$, and the third pointwise jet suffered $`\sim 6 \times 10^{-5}`$ cancellation error before switching to an orthonormal conformal tangent basis isolating increments from the identity. All continuum formulas, amplitudes, and tolerances remained unchanged.
- **Package 339 (`packet_339/REJECTED.md`):**
  1. Identical global $`(E, P, Q)`$ and even **pointwise identical** initial energy and momentum densities $`(e(0, z), p(0, z))`$ do **not** determine late-time retention: flipping $`(f, f_t) \mapsto (-f, -f_t)`$ on the disjoint right pulse preserves every initial density while switching localization to complete dispersion.
  2. Absence of bound states in each single pulse does **not** mean a spectral invariant is created at overlap: the joint zero $`i\eta`$ is already encoded on the separated initial slice.
  3. Measuring only the inner empty gap $`R < b - 1`$ misses most of the broad localized profile ($`\approx 0.5624\%`$ vs. $`\approx 19.6511\%`$); the large $`R`$ limit must be taken after the late-time local limit.
  4. Zero midpoint flux does not substitute for two-ended flux balance, and zero $`x`$ averaged vector Noether charge does not imply pointwise vanishing of $`N \times \Pi`$.
  5. Focusing 1D NLS is **not** proved as an infinite-time reduction of the exact scalar PDE at fixed $`\delta`$, nor is stability proved outside the azimuthal equivariant symmetry class.
- **Package 340 (`packet_340/REJECTED.md` & `REPAIR.md`):**
  1. At strictly zero transverse seed ($`\sigma = 0`$), identical transverse sections remain identically balanced for all smooth times; instability is established by comparing free evolutions from vanishingly small seeds over growing logarithmic times.
  2. The sign of the first transverse cosine harmonic is **not** a conserved charge sign: translating $`\upsilon`$ by half a period swaps the losing and gaining halves, while total Noether charge remains zero.
  3. Growth of transverse inhomogeneity up to fixed small exit amplitude $`h_*`$ does **not** prove irreversible stripe destruction, total energy loss, or autonomous droplet formation: at leading order work simply transfers to the neighbouring half-period.
  4. The sharp threshold $`k = \sqrt{3}`$ holds for the linearized problem of the limiting stripe; it does **not** establish nonlinear stability of short transverse waves in the full $`S^2`$ PDE.
  5. *Pre-repair diagnostic (`packet_340/REPAIR.md`, `packet_340/raw/failed.json`):* In the first numerical run, the lower-triangular Cholesky call returned a corrupted upper triangle (element `[0, 1]` $`\approx 94.05`$, reconstruction error $`\sim 1.46 \times 10^{15}`$), producing spurious $`k = 1`$ rates from `0` (at $`n = 288`$) to `41.815` (at $`n = 384`$) with eigenmode residuals exceeding `160`, and the instantaneous boundary-flux normalization used $`c^2 \mu^2`$ instead of $`c^2 \mu^3`$, causing a spurious factor-of-4 drop in $`F/W`$ (`5.243 → 1.307 → 0.327 → 0.082`) upon quartering $`\mu`$. Explicit lower-triangular extraction, direct eigenmode residual checks outside the transformed matrix, and the $`c^2 \mu^3`$ divisor repaired both defects without altering any continuum formula or acceptance threshold.
- **Package 341 (`packet_341/REJECTED.md`):**
  1. For 2D radial focusing NLS with $`M < M_*`$, concentrating a positive work fraction on a vanishing scale is strictly excluded (though global scattering for all sub-threshold data is not proved here).
  2. Pointwise identical initial field $`N`$, energy density $`e`$, determinant $`D_{\det}`$, spatial stresses, and identical global $`(E, P, Q, H, H_{\mathrm{rad}})`$ do **not** predict concentration versus escape: opposite radial moments $`J = \pm b V/2`$ in time-reversed preparations yield opposite outcomes.
  3. The second-moment identity $`V(T) = V(0) + 4 J(0) T + 4 H T^2`$ does **not** measure core radius: its zero upper-bounds the smoothness time, while shrinking-scale concentration requires the separate local-compactness proof of Theorem 5.1(2).
  4. Unconditional positivity $`B_* > 0`$ does **not** prove arrest of radial collapse: the fixed $`I`$ minimum in scale holds only after two stationary eliminations on the reduced family, whereas on the full space of time-periodic profiles the third harmonic already has a negative quadratic form in $`F`$.
  5. Smooth localized radiation-free periodic solutions, irreversible collapse, and fixed-amplitude infinite-time limits are **not** established.

### 6.2 Consolidated `OPEN` Ledger (Table 13)

**Table 13.** Complete `OPEN` problem ledger consolidated verbatim in scope from `packet_338..341/OPEN.md` (`15` open problems; every archive source path is bundled verbatim in `PAPER_XC_PRIMARY_INPUTS.zip` and verified by `verify_paper_xc.py`).

| ID | Pkg | Archive Source | Concise Pure-PDE Open Problem Statement | Status |
|---|---|---|---|---|
| `OPEN-338.1` | 338 | `packet_338/OPEN.md` | Determine whether dispersion persists at fixed small amplitude $`\varepsilon`$ on timescales where backreaction of internal transverse oscillations becomes essential, starting by projecting the next nonlinear source onto $`\ker H`$ and onto the active branch at arbitrary longitudinal frequency to test resonance with outgoing zero modes; if those cancel, derive the next frequency shift accounting for all intermediate deformations (Theorem 2.2(1) does not directly apply). | `OPEN` |
| `OPEN-338.2` | 338 | `packet_338/OPEN.md` | Determine whether a regime with non-vanishing input-to-wake energy transfer efficiency exists at $`\varepsilon L = O(1)`$, where input-pulse depletion must be controlled beyond the fixed-interval error bound. | `OPEN` |
| `OPEN-338.3` | 338 | `packet_338/OPEN.md` | Identify which specific eigenvalues $`\nu^2`$ of $`H`$ carry the dominant share of $`\lVert A\rVert^2`$, what happens to them on larger transverse covers, and whether the degree-two square-torus support is stable against general non-periodic transverse perturbations. | `OPEN` |
| `OPEN-339.1` | 339 | `packet_339/OPEN.md` | At fixed small $`\delta`$ in the exact scalar PDE of Theorem 3.1, determine whether a genuine localized periodic cycle can satisfy all radiation orthogonality constraints of Theorem 3.1(3) (sharply testing the third-harmonic radiation projection with comparable-accuracy corrections and quantifying any leakage lifetime rather than only its sign). | `OPEN` |
| `OPEN-339.2` | 339 | `packet_339/OPEN.md` | Release both the azimuthal symmetry and transverse periodicity in the full $`S^2`$ PDE (where zero transverse wavenumber outside the symmetry class opens additional escape channels) and test growth on the logarithmic dispersive interval before claiming full stability. | `OPEN` |
| `OPEN-339.3` | 339 | `packet_339/OPEN.md` | Resolve the degree-two square-torus backreaction question (`OPEN-338.1`): the focusing coefficient derived on the azimuthal degree-zero branch does not transfer to the degree-two torus, which possesses soft zero modes and additional internal frequencies allowing possible second-harmonic resonance. | `OPEN` |
| `OPEN-339.4` | 339 | `packet_339/OPEN.md` | Control the sum of discrete spectral weights across all upper-half-plane zeros for increasingly separated pulse pairs under profile variation: Theorem 3.2(3) bounds each individual $`\eta`$ as $`G \to \infty`$, and creation at collision from pulses at infinite separation in units of their own width is not established. | `OPEN` |
| `OPEN-340.1` | 340 | `packet_340/OPEN.md` | Determine the fate of work after exit from the small neighbourhood of the stripe, starting in 2D focusing NLS by separately tracking $`y`$ transport, far $`z`$ outflow, and concentration across shrinking windows (even if envelope gradients blow up, Theorem 4.1(1) breaks down earlier and new scale control is required for full-field compression). | `OPEN` |
| `OPEN-340.2` | 340 | `packet_340/OPEN.md` | Determine whether natural initial-data variations supported strictly inside the two incoming pulse supports (such as modulating relative phase or delay) carry nonzero projection onto the growing transverse mode, using the adjoint growing coordinate on both initial supports. | `OPEN` |
| `OPEN-340.3` | 340 | `packet_340/OPEN.md` | Release the azimuthal $`x`$ symmetry on the same physical torus, where modes outside the helical class (including $`x`$ independent channels) may open faster escape routes whose competition and lifetime under general preparation remain unquantified. | `OPEN` |
| `OPEN-340.4` | 340 | `packet_340/OPEN.md` | Analyze the multi-harmonic regime $`0 < k \le \sqrt{3}/2`$ (where multiple unstable transverse harmonics compete and the single-cone proof of Theorem 4.2 does not apply) and nonlinear stability for $`k > \sqrt{3}`$ beyond the sign of the quadratic energy. | `OPEN` |
| `OPEN-341.1` | 341 | `packet_341/OPEN.md` | Determine whether a concentrating open-plane region retains sufficient cycle action $`I`$ to enter the restricted scale-selection law of Theorem 5.2(2), by deriving a slow action-flux balance near the threshold profile with error smaller than the first scale-energy rise $`B_* s^2`$ (Noether charge vanishes and cannot substitute for $`I`$). | `OPEN` |
| `OPEN-341.2` | 341 | `packet_341/OPEN.md` | Determine whether a genuine localized radiation-free periodic oscillation exists at the selected scale, testing the third-harmonic radiation circle $`\lvert p\rvert = \sqrt{9\omega^2 - K}`$ and the exact spatial virial identity of Theorem 5.2(2) without assuming the conditional expansion holds. | `OPEN` |
| `OPEN-341.3` | 341 | `packet_341/OPEN.md` | Compute the post-exit nonlinearly transferred profile of Package 340's concrete stripe and test whether it enters the virial criterion $`H_{\mathrm{rad}} < 0`$ (tracking moving centre, longitudinal outflow, and angular deformations outside radial symmetry). | `OPEN` |
| `OPEN-341.4` | 341 | `packet_341/OPEN.md` | Extend full-PDE approximation control beyond the breakdown of small-amplitude gradient bounds into regimes where the physical core radius is no longer large, and test stability against releasing azimuthal symmetry and multi-period $`x`$ perturbations. | `OPEN` |

---
