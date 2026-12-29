# Study XCII

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. Local notation, section and equation numbers belong to this study. Verify the action and the exterior in each argument. The common starting point is [A–C](../base/CORE.md). References to original tables and computations describe the source edition. A missing line is marked below.

## 1. Action, Backgrounds, Symbol Conventions, and Verification Architecture

All continuum theorems and numerical controls in this monograph refer strictly to the unmodified, potential-free determinantal $`S^2`$ sigma-model action on four-dimensional Minkowski spacetime $`\mathbb{R}^{1,3}`$ (flat metric $`\eta = \mathrm{diag}(-1, 1, 1, 1)`$, $`c = 1`$) at its pure root branch $`\alpha = 0`$:

```math
\mathcal{L}_0(N, \partial N) = 1 - \sqrt{D}, \qquad g_{\mu\nu} = \eta_{\mu\nu} + \partial_\mu N \cdot \partial_\nu N, \qquad D = -\det(g) = \det\bigl(I + B B^{\mathsf{T}} - U U^{\mathsf{T}}\bigr) > 0,
```

where $`N : \mathbb{R}^{1,3} \to S^2 \subset \mathbb{R}^3`$ is a smooth unit-vector field ($`\lvert N\rvert = 1`$), $`U = N_t`$, $`B = (N_1, N_2, N_3)`$ is the $`2 \times 3`$ matrix of spatial derivatives in an orthonormal tangent frame of $`S^2`$ (written $`Y = N_x`$ in one active spatial dimension in Section 2), $`C = I + B B^{\mathsf{T}}`$, $`M_{\mathrm{mat}} = C - U U^{\mathsf{T}}`$, $`\Lambda = \sqrt{D}\,M_{\mathrm{mat}}^{-1}`$ (with $`\det\Lambda = 1`$), $`h = \det C / \sqrt{D} = \sqrt{\det C + \Pi^{\mathsf{T}} C \Pi}`$, canonical momentum $`\Pi = \partial\mathcal{L}_0/\partial U = \Lambda U = h C^{-1} U`$, momentum density $`S_i = p_i = -\Pi\cdot N_i`$ (so $`S = -B^{\mathsf{T}}\Pi`$), and spatial stress tensor $`T_{ij} = \mathsf{T}^{ij} = (s_0 - \sqrt{D})\delta_{ij} + N_i^{\mathsf{T}}\Lambda N_j`$ (with $`s_0 = 1`$ on the quiet vacuum and $`s_0 = s`$ on the uniform rotor background). The $`SO(3)`$ Noether current is $`\mathbf{q} = N \times \Pi`$, $`\mathbf{j}_i = N \times (\partial\mathcal{L}_0/\partial N_i)`$, with axial components $`q = Q = (N \times \Pi)_3 = K^{\mathsf{T}}\Pi`$ ($`K = e_3 \times N`$) and $`j_i = -B_i^{\mathsf{T}}\Lambda K`$.

Two exact homogeneous backgrounds are studied across Sections 2–5:
- **Uniform equatorial rotating background (Sections 2, 4, and 5; Packages 346, 348, and 349):** $`0 < a < 1`$, $`s = \sqrt{1 - a^2}`$, $`h_0 = 1/s`$, $`q_b = a/s`$, $`N_\infty(t) = (\cos at, \sin at, 0)`$, $`\Pi_\infty(t) = q_b(-\sin at, \cos at, 0)`$, with nonnegative excess work density $`w = h - s - aq \ge 0`$ and work flux $`F = S - aj = -B^{\mathsf{T}}\Lambda(U - aK)`$ ($`\lvert F\rvert \le w`$), both vanishing identically on the uniform rotor.
- **Quiet flat vacuum background (Section 3; Package 347):** $`a = 0`$, $`s = 1`$, $`N_\infty = e_3`$, energy density $`e = h - 1 \ge 0`$, energy/momentum flux $`S_i = -\Pi\cdot N_i`$, and topological area-form dual $`\mathsf{B}^{\mu\nu} = \frac{1}{2}\epsilon^{\mu\nu\rho\sigma} F_{\rho\sigma}`$ ($`F_{\mu\nu} = N\cdot(\partial_\mu N \times \partial_\nu N)`$, $`\epsilon^{0123} = 1`$, spatial vector $`\mathbf{b}_i = \mathsf{B}^{0i}`$).

To prevent symbol collisions across Sections 1–6, section-local notations are explicitly disambiguated:
- **Global:** $`D`$ denotes the spacetime determinant $`-\det(\eta + dN^{\mathsf{T}} dN) > 0`$ (with $`d_{\mathrm{det}} = \sqrt{D}`$ when $`d`$ also denotes a profile or local density), $`U = N_t`$, $`\Pi = \mathcal{L}_U`$, $`K = e_3 \times N`$, $`Z = N_3`$, rotor constants $`0 < a < 1`$, $`s = \sqrt{1 - a^2}`$, $`q_b = a/s`$, and excess work $`(w, F)`$.
- **Section 2 (Package 346):** comoving transition coordinates $`T = at`$, $`X = ax/s`$, $`R = \sqrt{1 - v^2}`$ ($`\lvert v\rvert < 1`$), $`\tau = (T - vX)/R`$, $`z = (X - vT)/R`$, $`d = \mathrm{sech}\,z`$, $`b = \tanh z`$, $`L = s^2/a^2`$, $`F = L + d^2`$, $`B = \mathrm{diag}(L + 1, L)`$, $`m = B/F`$, tangent variation $`U = (f, g_2)`$ (and mode profile $`(\gamma f, g)`$), transverse wave number $`q = \lvert k\rvert`$, comoving growth rate $`\gamma`$, laboratory growth rate $`\Gamma = a R \gamma`$, far-field decay $`\rho = \sqrt{\gamma^2 + L q^2}`$, conserved symmetric energy form $`[\cdot, \cdot]`$, internal work $`W_1 = \int w_1\,dx`$, angle integral $`\mathcal{H}_x`$, centered lateral depth moment $`\mathcal{D}`$, and fixed-axis equal-depth lateral currents $`J_\pm`$.
- **Section 3 (Package 347):** quiet-vacuum energy $`e = h - 1`$, work-tag velocity $`V = S/e`$, area vector $`\mathbf{b}`$, directional deficit $`\Delta_l = e - l\cdot(S + \varepsilon\mathbf{b})`$ and minimized deficit $`\Delta_* = e - \sqrt{\lvert S\rvert^2 + \lvert\mathbf{b}\rvert^2}`$, causal deficit current $`D_l^\mu = -\mathsf{A}^{\mu\nu}K_\nu`$ ($`\mathsf{A} = \mathsf{T} + \varepsilon\mathsf{B}`$), tube curvature $`\kappa`$, initial conformal density $`d = \lvert m_i\rvert^2 > 0`$, $`j = 1 + d`$, tangential slope squared $`B_0 = \lvert b\rvert^2`$ ($`b = N_l`$), $`C_1 = U + b`$, $`A = N_\kappa`$, radial velocity slope $`\chi = R\partial_r\sigma`$, local polar ring parameters $`(R, m, \omega, p, c)`$ with $`J_0 = \sqrt{(1 + p^2)(1 + c^2)}`$, $`e_0 = J_0 - 1`$, $`\lambda = \sqrt{(1 + c^2)/(1 + p^2)}`$, and straight holomorphic wave $`W(z, u)`$ ($`u = s - t`$, lag integral $`L(w)`$).
- **Section 4 (Package 348):** shape cost $`w_f`$, relative velocity $`Y = U - aK`$, positive Hessian weight $`M`$, Gram matrix $`G`$, smooth sphere 1-form $`\mathcal{A}_i = K\cdot B_i`$, dynamic impulse $`p_d = S + q_b\mathcal{A}`$, geometric impulse $`p_g = -q_b(\mathcal{A} - \nabla f)`$, total momentum $`P`$, angular momentum $`J_c`$, conserved signed moment $`I = P\cdot J_c`$ and normalized signed moment $`\chi = I/\lvert P\rvert`$ (distinct from Section 3's radial slope $`\chi = R\partial_r\sigma`$), first work moment $`M_c = \int\lvert x - c\rvert w`$, nonplanar $`H = 0`$ loop parameters $`(A, B_0, \lambda, R)`$ with $`A > B_0 > 0`$, and pointwise fixed $`S_x`$ two-root variables $`(l, d, c, k, t_*)`$.
- **Section 5 (Package 349):** rescaled window coordinate $`y = (x - c)/R`$, divergence-free test mask $`X(y) = \mathrm{curl}_y A(y)`$ with radial cutoff $`\eta_0(r)`$ ($`r \le b`$ plateau, $`r \ge B_0`$ zero), test constants $`(\Gamma_i, K_i, H_i, D_i)`$, local vectors $`P_L, J_L`$ ($`J_L`$ divided by $`R`$), polar-cap threshold $`0 < \delta \le 1`$, capped form $`\mathcal{A}^\delta`$ with constant $`C_\delta = 1/s + 1/(s^2\sqrt{\delta})`$, cap region $`U_\delta = \{1 - Z^2 < \delta\}`$, coarea arc-diameter bound $`d_m`$, polynomial weight $`\mathcal{A}_m = (1 - Z^{2m+2})d\phi`$, mirrored pair centers $`c_\pm = \pm 14 R e_z`$, and equatorial scalar wave variables $`T = (t - a\phi)/s`$, $`\Psi = (\phi - at)/s`$, $`u = \Psi/L`$, Klainerman energy $`E_{12}`$, and matched ball ratio $`\kappa = L/R`$.

Three epistemic tiers are strictly separated throughout this monograph:
> [Line omitted in this extract.]
> [Line omitted in this extract.]
- **Tier III (Exclusions, Sealed Mid-Run Corrections, and `OPEN` Ledger, Section 6 & Table 11):** Every exclusion from `packet_346..349/REJECTED.md` (`26` items), all three sealed mid-run corrections (Package 347 sign correction of `(18)`, Package 348 broadcast/Hessian/rank fixes and exclusion of two absolute-value diagnostics, Package 349 1D wave radial quadrature refinement), and all `16` open items verbatim in scope from `packet_346..349/OPEN.md` are recorded transparently in Section 6 and Table 11.

---

<a id="p346"></a>
## 2. Moving-Layer Transverse Instability, Single-Rotor Separating-Front Realization, and Depth-Resolved Lateral Work Flow (Package 346)

### Tier I — Exact Continuum Results

**Theorem 2.1 (Full Linear Transverse Instability Band $`0 < q < as`$, Long-Wave Asymptotics, and Single-History Excitation Between Separating Trains):**
> [Line omitted in this extract.]

```math
n = (v, R b, -R d), \qquad e = (R, -v b, v d), \qquad H = (0, -d, -b),
```

*which satisfies $`n_T = -b e`$, $`n_X = -d H`$, induced metric $`\mathrm{diag}(-F, F, 1, \dots)`$ in $`(\tau, z, y)`$, and $`\sqrt{D} = a^2 F/s \ge s > 0`$.*

1. *(Full two-component linearized operator, unique growing mode on $`0 < q < q_c = as`$, absence of growing normal modes at $`q = 0`$, and exact long-wavelength asymptotics.) Vary the full target map along geodesics with tangent vector $`V = f e + g_2 H`$, column $`U = (f, g_2)^{\mathsf{T}}`$, $`J(f, g_2) = (-g_2, f)`$, covariant derivatives $`D_\tau = \partial_\tau - d J`$, $`D_z = \partial_z`$, $`u = D_T U`$, $`w_{\mathrm{var}} = D_X U`$, and $`c = bd/F`$. On a real transverse Fourier harmonic of wave vector $`k`$ ($`q = \lvert k\rvert`$), expanding $`g + \lambda M + \lambda^2 K`$ yields the exact quadratic action density*

```math
2\ell = u^{\mathsf{T}} m u - w_{\mathrm{var}}^{\mathsf{T}} m w_{\mathrm{var}} - 2 c\,u^{\mathsf{T}} J w_{\mathrm{var}} + d^2 f^2 - b^2 g_2^2 - \lvert k\rvert^2 U^{\mathsf{T}} B U,
```

   *canonical momentum variation $`\delta\Pi = (a/s)(m u - c J w_{\mathrm{var}})_{\{e, H\}} - (\Pi\cdot V)n`$ ($`\Pi = (a/s) n_T`$), and Euler–Lagrange equation independent of $`v`$ in comoving coordinates:*

```math
m U_{\tau\tau} - G J U_\tau + \bigl[\mathrm{diag}(A_1, A_2) + \lvert k\rvert^2 B\bigr]U = 0, \qquad G = d(m_1 + m_2) - c' = 2 d m_1 m_2,
```

```math
A_1 = -\partial_z m_1 \partial_z - d G, \qquad A_2 = -\partial_z m_2 \partial_z + \frac{(m_2 d')'}{d},
```

   *with exact symmetry kernels $`A_2 d = 0`$ (translation) and $`A_1 b = 0`$ (rotor rotation, outside $`L^2`$). On $`H^1(\mathbb{R}_z)`$, $`A_2 \ge 0`$ has simple zero eigenvalue $`\mathbb{R} d`$ and a spectral gap below its essential spectrum $`[1, \infty)`$, while $`A_1`$ has essential spectrum $`[0, \infty)`$ and a unique simple negative eigenvalue (even in $`z`$). Setting $`K_i = A_i + q^2 B_i`$ and $`\lambda = \gamma^2`$, eliminating the second component for $`\Re\gamma > 0`$ yields the Schur pencil*

```math
\mathcal{P}_q(\lambda) = K_1 + \lambda m_1 + \lambda G (K_2 + \lambda m_2)^{-1} G.
```

   *For any non-real $`\lambda`$, $`\Im\langle f, \mathcal{P}_q(\lambda) f\rangle`$ has the sign of $`\Im\lambda`$ with modulus at least $`\lvert\Im\lambda\rvert\langle f, m_1 f\rangle`$, forcing any growing mode to have real $`\gamma > 0`$. On $`\lambda > 0`$, $`\mathcal{P}_q(\lambda)`$ is strictly increasing with essential spectrum bounded away from $`0`$, so a growing localized normal mode exists if and only if $`0 < q < q_c`$, where*

```math
q_c^2 = -\inf_{f \neq 0} \frac{\langle f, A_1 f\rangle}{(L + 1)\|f\|_2^2} = a^2 s^2 \implies q_c = a s,
```

   *and when it exists it is **unique**, even in $`z`$, and decays at every positive exponential rate below $`\rho = \sqrt{\gamma^2 + L q^2}`$. The two limiting uncoupled exponents are $`\rho`$ and $`\sqrt{1+\rho^2}`$. Indeed, direct evaluation gives $`(m_1 d^p)^{-1}(A_1 + q^2 B_1)d^p = p d^2 - p^2 b^2 + 2 p d^2 b^2/F - 2 L d^2/F + q^2 F`$, which vanishes identically at $`p = L/(L + 1) = s^2`$ and $`q^2 = L/(L + 1)^2 = a^2 s^2`$ since $`p b^2 - L = -p F`$, so the positive $`L^2`$ function $`d^{s^2}`$ factorizes $`A_1 + a^2 s^2 B_1 \ge 0`$ and closes $`q_c = as`$ exactly. At $`q = 0`$, letting $`\lambda \downarrow 0`$ adds the rank-one projection $`\lvert\int G d f\rvert^2 / \int m_2 d^2`$ to $`A_1`$; since $`A_1`$ has Morse index $`1`$ and a long cutoff of $`1`$ yields $`\langle 1, A_1 1\rangle = -I`$ with $`I = \int G d = \int m_2 d^2 + 2 > \int m_2 d^2`$, every $`f \in H^1`$ satisfies $`\langle f, A_1 f\rangle \ge -\lvert\int G d f\rvert^2 / I`$, so $`\mathcal{P}_0(\lambda) > 0`$ for all $`\lambda > 0`$ and **no growing normal mode exists at $`q = 0`$**. For small $`q \downarrow 0`$, writing $`U = e^{\gamma\tau}(\gamma f, g)`$ normalized by $`\int d g\,dz = 2`$, weighted inversion of the even-function system*

```math
(A_1 + \rho^2 m_1 + q^2 d^2 m_1)f = -G g, \qquad (A_2 + q^2 B_2 + \gamma^2 m_2)g = \gamma^2 G f
```

   *via $`f = C_0 e^{-\rho z} + u`$ ($`z \ge 0`$, $`u \in H^2(e^{\eta z})`$, $`0 < \eta < 1/2`$) yields $`g = d + O(\rho^2)`$, $`C_0 = 1 + O(\rho)`$, $`f - 1 = O(\rho(1 + \lvert z\rvert))`$, and $`\int G d(f - 1) = 2 m_{1\infty}\rho + O(\rho^2)`$ ($`m_{1\infty} = (L + 1)/L`$). Substituting into the projection onto $`d`$, $`2 L q^2 + \gamma^2(\int m_2 d g - \int G d f) = 0`$ (where $`\int(m_2 d^2 - G d) = -L\int(b/F)' = -2`$) gives the analytic expansion and laboratory growth rate $`\Gamma = a R \gamma`$ along the moving layer:*

```math
\gamma = \sqrt{L}\,q\left[1 - \frac{1}{2} m_{1\infty}\sqrt{2 L}\,q + O(q^2)\right], \qquad \Gamma = s R q\left[1 - \frac{q}{\sqrt{2}\,a s} + O(q^2)\right] \qquad (q \downarrow 0).
```

> [Line omitted in this extract.]

```math
[Y, Y] = \langle U_\tau, m U_\tau\rangle + \langle U, (K_1 \oplus K_2) U\rangle, \qquad Y = (U, U_\tau),
```

   *which is boundedly invertible with Morse index $`1`$. Its growing and decaying mode data $`Y_\pm`$ at $`\tau = 0`$ satisfy $`[Y_\pm, Y_\pm] = 0`$ and $`[Y_+, Y_-] \neq 0`$, and their orthogonal complement under $`[\cdot, \cdot]`$ is invariant and uniformly positive definite. Hence for any smooth compactly supported $`Y(0)`$, the remainder after subtracting $`c_+ Y_+ e^{\gamma\tau} + c_- Y_- e^{-\gamma\tau}`$ is uniformly bounded in all Sobolev norms over $`\tau \in \mathbb{R}`$, where*

```math
c_+ = \frac{[Y(0), Y_-]}{[Y_+, Y_-]}
```

   *is nonzero on any sufficiently wide smooth cutoff of $`Y_+`$. Because $`\tau = -v z`$ on $`T = 0`$ preserves compact support ($`\lvert z\rvert \le M/(1 - \lvert v\rvert)`$) and the principal symbol of the linearized equation has $`X`$ speed $`1`$ in $`T`$, choosing $`C_\pm`$ once so the $`T = 0`$ trace lies strictly inside $`(-C_-, C_+)`$ ensures that the linear perturbation remains strictly inside $`-T - C_- < X < T + C_+`$ for **all** $`t \ge 0`$, extends smoothly by zero across and beyond both separating trains as an exact tangent solution on a single common-far-rotor history, and converges along the moving layer upon division by $`e^{R\gamma T}`$ to $`c_+ e^{-v\gamma z}(\gamma f, g)`$ with all fixed derivatives on compact intervals of $`z`$ and for the linear plateau observables (13)–(18) of `READ.md`. Integrating consistently oriented cutoff modes with a nonzero smooth nonnegative even transverse weight on a sufficiently small compact annulus inside $`(0, as)`$ produces finite-norm open-plane growth with zero first-order global budget variations. (This establishes asymptotic exponential growth of the linearization on a single history; nonlinear characteristic shifts and arbitrary-time persistence at finite amplitude remain `OPEN`, and $`q \ge as`$ only excludes this infinite-plateau normal-mode branch, not general nonlinear instability.)*

**Theorem 2.2 (Opposite-Sign First-Order Reserve Splitting, Tilt-Invariant Depth Moment, and Exact Arbitrary $`q`$ Depth-Ratio Test):**
*In physical coordinates $`(t, x, y)`$ over the moving transition of Theorem 2.1, define the measurable excess-work current $`(w, \mathbf{F}_w) = (h - s - a Q, \mathbf{p} - a\mathbf{j})`$ (obeying $`\partial_t w + \mathrm{div}\,\mathbf{F}_w = 0`$), the lower bound $`w_1 = a\bigl(\frac{1}{2}(\lvert\Pi + Y\rvert + \lvert\Pi - Y\rvert) - Q\bigr)`$ ($`0 \le w_1 \le w`$, agreeing with $`w`$ to first order for any perturbation because $`w = w_1 = a^2 d^2/s`$ on the background), and along each longitudinal line the fixed-background-coordinate observables*

```math
W_1 = \int w_1\,dx, \qquad \mathcal{H}_x = \int \left[\frac{1}{2}(\phi_T^2 + \phi_X^2) + 1 - \cos\phi\right]dX \qquad \left(T = at,\; X = \frac{ax}{s}\right),
```

*where $`\phi`$ is the oriented angle from $`(\Pi + Y)/\lvert\Pi + Y\rvert`$ to $`(\Pi - Y)/\lvert\Pi - Y\rvert`$ around $`n`$ (no separate conservation of $`w_1`$ or $`\mathcal{H}_x`$ beyond first order is assumed).*

1. *(Opposite-sign long-wavelength reserve splitting for $`v \neq 0`$ vs. rest-frame vanishing.) Set $`A = e^{a R \gamma t}\cos(k\cdot y)`$ for the normalized growing mode of Theorem 2.1(1) ($`\int d g\,dz = 2`$). On the laboratory slice $`T = 0`$, $`\delta n = A e^{-v\gamma z}(\gamma f e + g H) = A[-n_X + \gamma R\,\partial_v n + O(q^2)]`$, where the expansion is local in $`z`$, the first term is a pure translation and the second differentiates the moving-transition family with respect to $`v`$. Evaluating the exact background integrals $`W_1^{(0)} = 2 a R`$ and $`\mathcal{H}_x^{(0)} = 8/R`$ gives*

```math
\frac{\delta W_1}{W_1^{(0)}} = A\left[-\frac{v\gamma}{R} + O(q^2)\right], \qquad \frac{\delta\mathcal{H}_x}{\mathcal{H}_x^{(0)}} = A\left[+\frac{v\gamma}{R} + O(q^2)\right].
```

> [Line omitted in this extract.]
2. *(Exact cancellation of $`f`$ in lateral work flux, work-balance identity, tilt-invariant centered depth moment, and arbitrary $`q`$ depth-ratio identity.) For every transverse index $`j`$ and any $`0 < q < as`$, direct linearization gives $`\delta p_j = -\Pi\cdot\partial_j\delta n`$, $`\delta\mathcal{L}_{n_j} = -(a^2/s) B\,\partial_j\delta n`$, and via $`e_3 \times n = n_T + v n_X`$ the first component $`f`$ cancels identically:*

```math
\delta F_{wj} = a s v\,n_X\cdot\partial_j\delta n = -a s v\,d g e^{-v\gamma z}\,\partial_j A.
```

   *Setting $`I_k = \int_{\mathbb{R}} z^k d g e^{-v\gamma z}\,dz`$, integrating the exact balance $`\partial_t\int w\,dx + \mathrm{div}_y\int\mathbf{F}_{w\perp}\,dx = 0`$ yields the exact arbitrary $`q`$ work identity*

```math
\int \delta\mathbf{F}_{w\perp}\,dx = -s^2 v R I_0 \nabla_y A, \qquad \delta W_1 = -A\,\frac{s^2 v q^2 I_0}{a\gamma}.
```

   *Because the leading lateral flux $`-F_{wx}^{(0)}\nabla_y Z`$ ($`Z = (s/a)A`$) is purely geometric tilting of the layer normal, define for $`v \neq 0`$ the tilt-invariant centered first depth moment*

```math
\mathcal{D} = \int z\mathbf{F}_{w\perp}\,dx - \frac{\int z F_{wx}\,dx}{\int F_{wx}\,dx}\int\mathbf{F}_{w\perp}\,dx,
```

   *which vanishes identically for any uniform-tilt flux $`\mathbf{c}(t, y) F_{wx}`$ across thickness and satisfies*

```math
\delta\mathcal{D} = -s^2 v R I_1\nabla_y A = s^2 v^2 R\gamma\left(\frac{\pi^2}{6}\right)\nabla_y A + O\bigl(q^3\lvert\nabla_y A\rvert\bigr) \qquad (q \downarrow 0),
```

   ***even** in $`v`$ and strictly nonzero for fixed $`v\ne0`$, $`\nabla_y A\ne0`$ and sufficiently small $`q>0`$ (reflecting opposite lateral current directions relative to the mean normal on the two faces of the layer). Moreover, for any single growing harmonic (or common $`q`$ superposition) at **arbitrary** $`0 < q < as`$ in fixed axes, evaluating $`\delta F_{wj}`$ at equal opposite depths $`\pm z`$ ($`J_\pm = \delta F_{wy}(\pm z)`$) eliminates $`d(z) g(z)`$ by evenness and gives the exact arbitrary $`q`$ depth-asymmetry ratio whenever $`J_- + J_+ \neq 0`$:*

```math
\frac{J_- - J_+}{J_- + J_+} = \tanh(v\gamma z).
```

---

### Tier II — Primary-Archive & Pure-Stdlib Verified Numerical Certificates (Package 346)

Tables 1–2 verify Theorems 2.1–2.2 at $`a = 0.6`$, $`s = 0.8`$, $`v = 0.5`$ ($`R = \sqrt{3}/2`$, exact upper threshold $`q_c = as = 0.48`$, exact long-wave correction target $`C_{\mathrm{corr}} = \frac{1}{\sqrt{2}\,as} = 1.47313912747\ldots`$) across two BVP domain truncations $`Z \in \{22, 30\}`$ (`packet_346/raw/data.json`, normalization $`g(0) = 1`$, $`A = 1`$, $`\partial_y A = -q`$ at $`t = 0`$), independently cross-checked by pure-stdlib RK4 multiple-shooting ODE integration of the coupled system across all 10 modes in `verify_paper_xcii.py`.

**Table 1.** Fine-grid ($`Z = 30`$, $`v = 0.5`$, $`a = 0.6`$, $`s = 0.8`$) growing-mode rates, first-order reserve variations, lateral work flux, centered depth moment, and equal-depth asymmetry $`(J_- - J_+)/(J_- + J_+)`$ at $`z = \pm 1`$ (`packet_346/raw/data.json`; across all 10 cases and all three observers $`v \in \{0, 0.5, -0.5\}`$: BVP RMS defect $`\le 1.999 \times 10^{-8}`$, $`\min D - s^2 \le 1.111 \times 10^{-16}`$, signed $`p`$ / signed-flow / tangent residuals $`\le 3.674 \times 10^{-16}`$, independent 4th-order Euler-current divergence residual $`\le 1.075 \times 10^{-8}`$ on coarse $`Z = 22`$ and $`\le 2.819 \times 10^{-10}`$ on fine $`Z = 30`$, work balance $`\le 5.691 \times 10^{-12}`$, exact formula work $`\le 1.655 \times 10^{-9}`$, depth-ratio residual vs. $`\tanh(v\gamma)`$ $`\le 3.192 \times 10^{-16}`$, rest-frame $`v = 0`$ zero control $`\le 7.402 \times 10^{-17}`$, $`v \mapsto -v`$ parity reversal $`\le 8.882 \times 10^{-16}`$, two-grid $`\gamma`$ mismatch $`\le 1.349 \times 10^{-9}`$, and observable two-grid mismatch $`\le 7.167 \times 10^{-9}`$).

| $`q`$ | $`\gamma`$ | $`\Gamma = a R \gamma`$ | $`\delta W_1`$ | $`\delta\mathcal{H}_x`$ | $`\int \delta F_{wy}\,dx`$ | $`\delta\mathcal{D}_y`$ | $`(J_- - J_+)/(J_- + J_+)`$ |
|---|---|---|---|---|---|---|---|
| `0.04` | `0.05021650829` | `0.02609326312` | `-0.03400756958` | `0.2641292069` | `0.02218421153` | `-0.000458528915` | `0.02510297919` |
| `0.02` | `0.02588518701` | `0.01345033772` | `-0.01648593694` | `0.1369333331` | `0.01108707098` | `-0.0001180519966` | `0.01294187088` |
| `0.01` | `0.01313750721` | `0.006826448993` | `-0.008119623359` | `0.0697596939` | `0.005542819473` | `-2.994774605e-05` | `0.006568659131` |
| `0.005` | `0.006617640617` | `0.003438626933` | `-0.004029681535` | `0.03521385087` | `0.002771314295` | `-7.541987584e-06` | `0.003308808233` |
| `0.3` | `0.2152145871` | `0.1118287798` | `-0.4496622005` | `1.212904785` | `0.1676172507` | `-0.01479823274` | `0.1071938682` |

**Table 2.** Long-wavelength asymptotic ratios ($`Z = 30`$, $`v = 0.5`$, `packet_346/raw/data.json`; across $`q \in \{0.04, 0.02, 0.01, 0.005\}`$, all four columns converge monotonically to their exact continuum limits: correction coefficient $`C_{\mathrm{corr}} = 1.47313912747\ldots`$ within $`2.358 \times 10^{-3}`$ at $`q = 0.005`$, work ratio to `1` within $`1.489 \times 10^{-2}`$, angle ratio to `1` within $`2.274 \times 10^{-3}`$, and moment ratio to `1` within $`3.114 \times 10^{-5}`$; the $`q = 0.3`$ row lies deep inside the finite $`q`$ band where the depth-ratio test remains exact to $`\le 3.192 \times 10^{-16}`$ while long-wave ratios deviate substantially).

| $`q`$ | Correction $`(1 - a\gamma/(sq))/q`$ | $`\delta W_1 / (-2 a v \gamma)`$ | $`R^2 \delta\mathcal{H}_x / (8 v \gamma)`$ | $`\delta\mathcal{D}_y / (-s^2 v^2 R \gamma q \pi^2/6)`$ |
|---|---|---|---|---|
| `0.04` | `1.461011737` | `1.128698202` | `0.9862140555` | `1.001523434` |
| `0.02` | `1.465274355` | `1.061478195` | `0.9918800259` | `1.000444324` |
| `0.01` | `1.468695904` | `1.030081687` | `0.9956183006` | `1.000119891` |
| `0.005` | `1.470781486` | `1.014883745` | `0.9977267458` | `1.000031134` |
| `0.3` | `1.539878441` | `3.482277903` | `1.056711119` | `1.005582682` |

---

<a id="p347"></a>
## 3. Quiet-Vacuum Colour-Tag Slip, Curved-Tube Circulation Bounds, Local Polar Flow Tori, and Straight Chiral Stability (Package 347)

### Tier I — Exact Continuum Results

**Theorem 3.1 (Exact Colour-on-Work-Tag Identity, Causal Deficit Current, Curved-Tube Integral Bound, and Inevitable Quadratic Colour Slip on Curved Null Starts):**
*Work in unmodified $`\mathcal{L}_0 = 1 - \sqrt{D}`$ over the quiet vacuum ($`a = 0`$, $`s = 1`$, $`e = h - 1`$, $`S_i = -\Pi\cdot N_i`$, $`T_{ij} = (1 - \sqrt{D})\delta_{ij} + N_i^{\mathsf{T}}\Lambda N_j`$, $`\mathsf{B}^{\mu\nu} = \frac{1}{2}\epsilon^{\mu\nu\rho\sigma} F_{\rho\sigma}`$, $`\mathbf{b}_i = \mathsf{B}^{0i}`$, where $`B\mathbf{b} = 0`$ and $`S \perp \mathbf{b}`$ identically, so $`S`$ is everywhere orthogonal to any regular colour-fibre tangent).*

1. *(Pointwise colour-tag slip identity and causal deficit current.) For any unit spatial axis $`l`$ and orientation $`\varepsilon = \pm 1`$, set $`\Delta_l = e - l\cdot(S + \varepsilon\mathbf{b})`$ and $`\Delta_* = e - \sqrt{\lvert S\rvert^2 + \lvert\mathbf{b}\rvert^2} = \min_{\lvert l\rvert = 1}\Delta_l`$. On $`e > 0`$, tracking work tags at velocity $`V = S/e`$ obeys the exact identities*

```math
e^2 - \lvert S\rvert^2 - \lvert\mathbf{b}\rvert^2 = h(\mathrm{tr}\,\Lambda - 2), \qquad (\partial_t + V\cdot\nabla)N = \frac{\Pi - U}{e},
```

```math
e\lvert(\partial_t + V\cdot\nabla)N\rvert^2 = \Delta_*\,\frac{e + \sqrt{\lvert S\rvert^2 + \lvert\mathbf{b}\rvert^2}}{e}\,\frac{\Pi\cdot U}{h} \le 2\Delta_*,
```

> [Line omitted in this extract.]

```math
\partial_\mu D_l^\mu = -\mathsf{A}^{\mu i}\partial_\mu l_i.
```

   *For a fixed constant axis $`l`$ on a straight periodic cylinder of length $`P`$ and transverse degree $`n`$ ($`\varepsilon n = \lvert n\rvert`$, zero transverse boundary flux), $`\mathcal{D}_l = \int\Delta_l = E - P_l - 4\pi\lvert n\rvert P`$ is exactly conserved and bounds both $`\int e\lvert(\partial_t + V\cdot\nabla)N\rvert^2 \le 2\mathcal{D}_l`$ and the mean-square accumulated angular colour drift $`\le 2 t^2\mathcal{D}_l`$ on smooth tracked subsets.*
2. *(Curved-tube integral deficit bound and momentum-transfer balance.) Let $`\Omega(t)`$ lie inside a non-self-intersecting normal tube of a smooth closed curve with tangent $`l`$, curvature $`\kappa = \kappa_0/(1 - \kappa_0\cdot y)`$ ($`\partial_i l_j = l_i \kappa_j`$), outer normal $`n`$, and boundary velocity $`u_n`$. For any unit normal $`n_\perp \perp l`$, decomposing $`l = K - t_0`$ and applying causality of the transposed current yields the cross-stress bound*

```math
\lvert\mathsf{A}(l, n_\perp)\rvert \le 3\sqrt{2 e \Delta_l}.
```

   *Integrating $`\partial_\mu D_l^\mu = -\mathsf{A}(l, \kappa)`$ over $`\Omega(t)`$ with $`D_\Omega(t) = \int_{\Omega(t)}\Delta_l`$, $`E_\Omega(t) = \int_{\Omega(t)} e`$, and boundary inflow $`I(t) = \int_0^t \int_{\partial\Omega(\tau)} [u_n \Delta_l - \mathbf{D}_l\cdot n]_+\,dA\,d\tau`$ gives*

```math
\sqrt{D_\Omega(t)} \le \sqrt{D_\Omega(0) + I(t)} + \frac{3}{\sqrt{2}}\int_0^t \|\kappa\|_{\infty,\Omega(\tau)}\sqrt{E_\Omega(\tau)}\,d\tau,
```

   *which controls the deficit up to a fraction of the curvature time whenever initial deficit and boundary inflow are small (with an extra $`-\mathsf{A}^{0i}\partial_t l_i`$ term bounded by $`\sqrt{2 e \Delta_l}\lvert\partial_t l\rvert`$ if the reference axis moves). Confinement of the tube additionally obeys the exact momentum-transfer balance for every smooth test field $`Z`$:*

```math
\frac{d}{dt}\int_\Omega Z\cdot S = \int_\Omega (Z_t\cdot S + \partial_i Z_j T_{ij}) - \int_{\partial\Omega} Z\cdot(T n - u_n S).
```

> [Line omitted in this extract.]

```math
\left.\nabla_{t + V}\bigl[(\partial_t + V\cdot\nabla)N\bigr]\right|_{t = 0} = -\frac{2 B_0 A}{(j + B_0)(d + B_0)}, \qquad \Delta_*(t) = \frac{2 d B_0 \lvert\kappa\rvert^2}{(j + B_0)(d + B_0)}t^2 + O(t^3),
```

   *even when $`T_{ll} = 0`$ ($`B_0 = d`$) or $`B_0 = j`$ (where $`\nabla_t C_1 = 0`$); minimizing over all axes in $`\Delta_*`$ rules out explaining this slip by a pure axis rotation. More generally, on a mid-cylinder $`r = R`$ where $`U = -\sigma b`$ satisfies $`\sigma(R) = 1`$ with radial derivative $`\chi = R\partial_r\sigma \in \{0, 1, j/(j + B_0)\}`$ (corresponding respectively to uniform null speed, prescribed rigid angular velocity $`U = -(r/R) b`$ — equivalently $`U = -\omega_0(e_3 \times N)`$ on an azimuthal winding profile $`N_\varphi = m(e_3 \times N)`$ with $`\omega_0 = m/R`$ — and prescribed canonical momentum $`\Pi = -(r/R) b`$, where Legendre inversion gives $`U = -c\sqrt{(j + B_0)/(j + c^2 B_0)}\,b`$ with $`c = r/R`$, matching $`U = -b`$ only on $`r = R`$), even when $`B_0 = d`$ zeroes $`T_{rr}, T_{zz}, T_{rz}, T_{\varphi\varphi}`$, the mixed shear stresses $`T_{li} = b\cdot m_i`$ retain $`T_{lr}^2 + T_{l2}^2 = d B_0 > 0`$, and the exact initial jet obeys*

```math
R\nabla_t C_1 = \frac{(j - B_0)m_r + 2\chi(m_r\cdot b)b}{j + B_0}, \qquad W_{\mathrm{tag}} = (1 - \chi)m_r + R\nabla_t C_1 - \chi\frac{m_r\cdot b}{d + B_0}b,
```

```math
\left.\nabla_{t + V}\dot N_{\mathrm{tag}}\right|_{t = 0} = +\frac{B_0 W_{\mathrm{tag}}}{R j(d + B_0)}
```

   *which is strictly nonzero at every regular moving point ($`d, B_0 > 0`$) for $`\chi = 0`$ and $`\chi = j/(j + B_0)`$, and for $`\chi = 1`$ whenever $`B_0 \neq j`$ or $`m_r\cdot b \neq 0`$ (in particular at all hoop-free points $`B_0 = d`$, whereas at the regular moving state $`\chi = 1, B_0 = j = 1 + d, m_r \perp b`$ we have $`W_{\mathrm{tag}} = 0`$; the positive overall sign is confirmed by direct Cartesian differentiation of $`(\Pi - U)/e`$ and sealed in commit `287838524`, reducing to the formula above at $`\chi = 0`$ since $`A = -m_r/R`$).*

**Theorem 3.2 (Local Rotating Polar Flow Tori vs. Exterior Obstruction, Straight-Limit Trichotomy, Differential Work-Tag Lag, and Absence of Growing Floquet Modes):**
*Continue in unmodified $`\mathcal{L}_0`$ over the quiet vacuum ($`a = 0`$).*

1. *(Local analytic polar ring with nested work-flow tori, positive colour slip, and mandatory lateral momentum support.) Around a ring of radius $`R > 0`$ ($`x = r - R`$, $`y = z`$, $`\rho = \sqrt{x^2 + y^2}`$), consider $`N = R_3(\omega t - m\varphi)n(x, y)`$ ($`\omega \neq 0`$, $`m \in \mathbb{Z}`$) with regular north-pole axis $`n(0, 0) = e_3`$, $`n_x(0, 0) = p e_1`$, $`n_y(0, 0) = c e_2`$ ($`p, c > 0`$). For every $`(R, p, c, \omega, m)`$, the reduced analytic PDE $`g^{\mu\nu}\nabla_\mu N_\nu = 0`$ is non-characteristic in $`x`$ (leading coefficient $`1/(1 + p^2)`$ on both northern-chart components) with $`D(0) = (1 + p^2)(1 + c^2) > 0`$, so Cauchy–Kovalevskaya yields an exact local analytic solution on an open torus satisfying $`\frac{n_{\perp,xx}}{1 + p^2} + \frac{n_{\perp,yy}}{1 + c^2} + \frac{n_{\perp,x}}{R} = 0`$ on the axis. Setting $`J_0 = \sqrt{(1 + p^2)(1 + c^2)}`$, $`e_0 = J_0 - 1`$, $`\lambda = \sqrt{(1 + c^2)/(1 + p^2)}`$, and $`\mathcal{K} = e_3 \times N`$, the stationary axisymmetric work flow obeys*

```math
e = e_0 + O(\rho), \qquad (S_x, S_y) = \omega p c\left(\lambda y, -\frac{x}{\lambda}\right) + O(\rho^2), \qquad S_\varphi = \frac{m\omega}{r}\mathcal{K}^{\mathsf{T}}\Lambda\mathcal{K},
```

   *where $`\partial_x(r S_x) + \partial_y(r S_y) = 0`$ gives a stream function with a nondegenerate extremum at $`0`$. Hence all sufficiently close level surfaces are **nested invariant work-flow tori** (no work flux across their lateral boundary, so tags remain trapped on their torus for all $`t`$ in the local solution), while for $`p \neq c`$ the matrix $`\Lambda \neq I`$ gives strictly positive colour-slip speed on every small orbit and meridional return time $`T_\rho`$ with azimuthal shift $`\Delta\varphi = O(\rho^2)`$ obeys*

```math
\frac{\omega T_\rho - m\Delta\varphi}{2\pi} \longrightarrow \mathrm{sign}(\omega)\,\frac{e_0}{p c}, \qquad \frac{e_0}{p c} - 1 = \frac{(p - c)^2}{p c(J_0 + 1 + p c)}.
```

   *Nevertheless, every small invariant torus $`\Omega`$ requires nonzero lateral radial-momentum support from its surroundings by Theorem 3.1(2) with $`Z = e_r`$:*

```math
\int_{\partial\Omega} e_r\cdot T n\,dA = \int_\Omega \frac{T_{\varphi\varphi}}{r}\,d^3 x = -\left(\frac{e_0}{R} + O(\rho)\right)\lvert\Omega\rvert.
```

> [Line omitted in this extract.]
2. *(Straight-limit trichotomy, differential work-tag lag under internal shape motion, and absence of growing Floquet modes.) Consider straight smooth solutions $`N = R_3(\omega t - ks)n(x, y)`$ ($`\omega \neq 0`$) on $`\mathbb{R}^2`$ with quiet north limit, $`D > 0`$, and finite energy per unit length:*
   - *Spacelike ($`k^2 > \omega^2`$):* boosting to the static frame ($`\nu = \sqrt{k^2 - \omega^2}`$) and applying transverse dilation $`\sqrt{\lambda}`$ defines the dilated integrand $`f_{\mathrm{dil}}(\lambda) = \sqrt{A_{\mathrm{tr}}\lambda^2 + B_{\mathrm{tr}}\lambda + C_{\mathrm{tr}}} - \lambda`$ ($`A_{\mathrm{tr}} = 1 + \lvert b\rvert^2`$, $`b = \nu e_3 \times n`$, $`B_{\mathrm{tr}} = \sum_{i=x,y}(\lvert n_i\rvert^2 + \lvert n_i \times b\rvert^2)`$, $`C_{\mathrm{tr}} = \lvert n_x \times n_y\rvert^2`$, obeying $`B_{\mathrm{tr}}^2 \ge 4 A_{\mathrm{tr}} C_{\mathrm{tr}}`$), giving $`f_{\mathrm{dil}}'(1) \ge \sqrt{1 + \lvert b\rvert^2} - 1 \ge 0`$, whose vanishing by transverse stress balance forces $`n \equiv e_3`$.
   - *Timelike ($`\omega^2 > k^2`$, restricted to axisymmetric radial profiles):* for $`n = (\sin f(r)\cos m\theta, \sin f(r)\sin m\theta, \cos f(r))`$ ($`m \in \mathbb{Z}`$), boosting to $`k = 0`$ ($`\nu = \sqrt{\omega^2 - k^2}`$, $`A = m^2/r^2 - \nu^2`$, $`G = 1 + A\sin^2 f`$) yields $`f' \to 0`$ and $`Y = (\sqrt{r} f, (\sqrt{r} f)') \in L^2(dr)`$ satisfying $`\lvert Y_2' + \nu^2 Y_1\rvert \le C(r^{-2} + f^2 + f'^2)\lvert Y\rvert`$, forcing $`Y \equiv 0`$ and $`f \equiv 0`$ (general non-axisymmetric timelike profiles remain `OPEN`).
   - *Null ($`k^2 = \omega^2`$):* the same dilation virial forces conformal holomorphic transverse sections ($`\Lambda = I`$, zero colour slip), and conversely every smooth periodic holomorphic stereographic family $`W(z, u)`$ ($`u = s - t`$, $`z = x + iy`$, period $`P`$; Paper LXXXI, Package 303 `MOTIONS.md`) solves unmodified $`\mathcal{L}_0`$. Tracking any regular preimage branch $`W(Z(w, u), u) = w`$ of joint period $`P_*`$ gives $`e = d + B_0`$, $`S_s = B_0 = d\lvert Z_u\rvert^2`$, $`S_\perp = -d Z_u`$, $`\dot s = \lvert Z_u\rvert^2/(1 + \lvert Z_u\rvert^2)`$, axial advance $`L(w) = \int_0^{P_*}\lvert Z_u(w, u)\rvert^2\,du`$, return time $`T(w) = P_* + L(w)`$, and exact subharmonicity*

```math
\Delta_w L = 4\int_0^{P_*} \lvert\partial_w Z_u\rvert^2\,du \ge 0.
```

   *Hence constant $`L(w)`$ on any open set of regular colours forces $`Z(w, u) = Z_0(w) + C(u)`$ (pure rigid translation); every genuine internal shape motion (including intrinsic twist) forces strictly different work-tag speeds and unbounded longitudinal separation along an open axis without energy leakage (explicitly realized by $`W = (\lambda/z)^2 e^{-iku}`$, $`k > 0`$, where $`B_0/d = k^2 r^2/4`$, $`E_{\mathrm{len}} = 8\pi + \pi^2\lambda^2 k^2`$, $`P_s = \pi^2\lambda^2 k^2`$, and $`\int T_{ss} = \pi^2\lambda^2 k^2 - 8\pi`$, vanishing in mean tension at $`k = \sqrt{8/\pi}/\lambda`$, with Riemann–Lebesgue phase mixing on the periodic quotient of length $`P`$ without dissipation). Finally, for any smooth periodic null wave on the cylinder of period $`P`$, the conserved nonnegative functional $`\mathcal{D}_l = E - P_l - 4\pi\lvert n\rvert P`$ keeps initially small deficits small for all smooth times, and its conserved positive-semidefinite second variation rules out **any growing normalizable Floquet mode** (and likewise for real Bloch phases) among degree-preserving smooth perturbations with finite quadratic form and vanishing transverse boundary flux, since zero quadratic form requires $`h - j_0 - S_s = \frac{\lvert C_0^{1/2}\Pi + j_0 C_0^{-1/2} N_s\rvert^2}{h + j_0 + S_s}`$ (where $`C_0 = I + N_x N_x^{\mathsf{T}} + N_y N_y^{\mathsf{T}}`$ and $`j_0 = \sqrt{\det C_0}`$) to vanish to second order, forcing $`(\nabla_t + \nabla_s)\delta N = 0`$ and pure transport without growth. (Zero-mode secular drift, nonlinear width drift, and loss of regularity are not excluded.)*

---

### Tier II — Primary-Archive & Pure-Stdlib Verified Numerical Certificates (Package 347)

Tables 3–5 verify Theorems 3.1–3.2 against `packet_347/raw/data.json`, combined with independent pure-stdlib recomputations of all 24 `algebra` 4×4 states, the 6 fine Table 3 curved-tube finite-difference jets, the 3 fine Table 4 $`(h, 0)`$ polar-ring quadratic jets, and all 6 open-plane chiral Gauss–Legendre quadratures ($`n \in \{80, 128\}`$) in `verify_paper_xcii.py`.

**Table 3.** Curved-tube mid-radius ($`R = 3`$, $`d = B_0 = 0.5`$) initial jet discrimination across angles $`\beta \in \{0, \pi/2\}`$ and preparations $`k \in \{0, 1, 2\}`$ corresponding to $`\chi \in \{0, 1, j/(j + B_0)\}`$ (`packet_347/raw/data.json`, fine step $`h = 0.001`$; across all 24 `algebra` states and all 144 `jets` rows: signed $`S`$ / orthogonality / gap / slip-square / Legendre / $`D`$ / cone-density residuals $`\le 2.154 \times 10^{-14}`$, causal and curvature-bound violations `0`, base $`D`$ / hoop / mixed-stress / graph-acceleration residuals $`\le 5.330 \times 10^{-15}`$, tag-acceleration residual $`\le 5.694 \times 10^{-8}`$ coarse and $`\le 1.424 \times 10^{-8}`$ fine, quadratic $`\Delta_*`$ residual $`\le 5.148 \times 10^{-8}`$ coarse and $`\le 1.412 \times 10^{-8}`$ fine).

| $`\beta`$ | Prep $`k`$ | $`(\nabla_t C_1)_1`$ | Formula tag accel. | Current tag accel. | Mixed stress norm |
|---|---|---|---|---|---|
| `0` | `0` | `0.1178511302` | `0.1178511302` | `0.1178511351` | `0.5` |
| `0` | `1` | `0.2357022604` | `0.03928371007` | `0.03928370976` | `0.5` |
| `0` | `2` | `0.2062394778` | `0.0589255651` | `0.05892556571` | `0.5` |
| `1.570796327` | `0` | `0.1178511302` | `0.1178511302` | `0.1178511297` | `0.5` |
| `1.570796327` | `1` | `0.1178511302` | `0.03928371007` | `0.03928370964` | `0.5` |
| `1.570796327` | `2` | `0.1178511302` | `0.0589255651` | `0.05892556428` | `0.5` |

**Table 4.** Local polar-thread work clocks ($`R = 4`$, $`m = 3`$, $`\omega = +0.6`$, fine step $`h = 0.0005`$, `packet_347/raw/data.json`; across all 12 `laps` rows including $`\omega = -0.6`$ and coarse $`h = 0.001`$: rotation $`x, y`$ residuals $`\le 6.480 \times 10^{-7}`$ fine / $`\le 2.592 \times 10^{-6}`$ coarse, meridional turn-period residual $`\le 6.187 \times 10^{-7}`$ fine / $`\le 2.475 \times 10^{-6}`$ coarse, lateral pressure residual $`\le 7.842 \times 10^{-8}`$ fine, and azimuthal $`S_\varphi`$ residual $`\le 3.300 \times 10^{-6}`$ fine, confirming $`O(h^2)`$ convergence and strictly positive linear colour-slip slope for $`p \neq c`$).

| $`p`$ | $`c`$ | Limit turns $`e_0/(pc)`$ | Jet-measured turns | Colour slip slope at $`x = \pm h`$ |
|---|---|---|---|---|
| `1` | `1` | `1` | `1.000000187` | `7.499999355e-05` |
| `2` | `0.5` | `1.5` | `1.500000619` | `0.799999424` |
| `0.7` | `1.3` | `1.101125248` | `1.101125519` | `0.1071993473` |

**Table 5.** Open-plane chiral degree-two wave $`W = (\lambda/z)^2 e^{-iku}`$ ($`\lambda = 1`$, $`n = 128`$ Gauss–Legendre nodes, `packet_347/raw/data.json`; across $`n \in \{80, 128\}`$: energy error $`\le 6.964 \times 10^{-13}`$, momentum error $`\le 4.264 \times 10^{-13}`$, longitudinal tension error $`\le 1.963 \times 10^{-13}`$, $`\det`$ / $`\dot N_{\mathrm{tag}}`$ / travel-ratio residuals $`\le 1.333 \times 10^{-13}`$, and two-grid discrepancy $`\le 5.969 \times 10^{-13}`$; zero mean tension attained at $`k = \sqrt{8/\pi} = 1.595769122\ldots`$).

| $`k`$ | Energy per length $`E_{\mathrm{len}}`$ | Momentum per length $`P_s`$ | Mean tension $`\int T_{ss}`$ |
|---|---|---|---|
| `0.8` | `31.44928805` | `6.316546817` | `-18.81619441` |
| `1.595769122` | `50.26548246` | `25.13274123` | `1.343e-14` |
| `2` | `64.61115883` | `39.4784176` | `14.34567638` |

---

<a id="p348"></a>
## 4. Rotor Work Splitting, Sharp Dynamic-Impulse Bound, Conserved Geometric Signed Moment, and Distant-Pair Counterexamples (Package 348)

### Tier I — Exact Continuum Results

**Theorem 4.1 (Finite-Amplitude Work Decomposition, Sharp Dynamic-Impulse Bound, Conserved Signed Moment $`I = P\cdot J_c`$, and Geometric-Sign Persistence Certificate):**
> [Line omitted in this extract.]

1. *(Finite-amplitude work decomposition and sharp pointwise dynamic-impulse bound.) Minimizing $`w = h - s - aq`$ over $`\Pi`$ at fixed $`(N, B)`$ has the unique minimizer $`U = aK`$ ($`\Pi = \Pi_f`$), yielding exact finite-amplitude shape cost and positive Hessian quadratic form*

```math
w_f = \sqrt{\det\bigl(C - a^2 K K^{\mathsf{T}}\bigr)} - s, \qquad w - w_f = \frac{1}{2} Y^{\mathsf{T}} M Y, \qquad M = 2\int_0^1 \lambda\,\mathcal{L}_{UU}(aK + \lambda Y)\,d\lambda > 0.
```

   *For any domain or nonnegative weight defining $`\langle\cdot, \cdot\rangle_M`$, $`G_{ij} = \langle B_i, B_j\rangle_M`$, $`b_i = \langle B_i, Y\rangle_M`$, and $`v_* = -G^+ b`$, the total work decomposes orthogonally as*

```math
\int w = \int w_f + \frac{1}{2} v_*^{\mathsf{T}} G v_* + \frac{1}{2}\|Y + B v_*\|_M^2,
```

   *(with $`G > 0`$ for every nonconstant compact perturbation integrated over all space with unit weight; including rigid rotations adds columns $`B(e_i \times (x - c))`$ and alters the residual; the three terms are not individually conserved). Independently of this projection, define the globally smooth sphere 1-form $`\mathcal{A}_i = K\cdot B_i`$, $`\mathcal{A}_t = K\cdot U - a`$ and the dynamic impulse $`p_d = S + q_b\mathcal{A} = -B^{\mathsf{T}}(\Pi - q_b K)`$. Every state on the regular branch satisfies the **sharp** pointwise inequality*

```math
s\lvert p_d\rvert \le w,
```

   *proved for any unit spatial $`l`$ ($`b = B l`$) by $`h^2 \ge 1 + \lvert b\rvert^2 + \lvert\Pi\rvert^2 + (\Pi\cdot b)^2 = (1 - \Pi\cdot b)^2 + \lvert\Pi + b\rvert^2`$ dotted with $`(s, aK)`$, with exact equality attained on equatorial 1D gradients $`b = gK, \Pi = \frac{a - sg}{s + ag}K`$ ($`s + ag > 0`$). Note that $`p_d`$ can be nonzero even when $`Y = 0`$ because $`\Pi_f \neq q_b K`$ in general.*
2. *(Exact geometric/dynamic momentum exchange, conserved signed moment $`I = P\cdot J_c`$, geometric-sign certificate, and all-smooth-time weak-wave obstruction.) Let $`f`$ be a smooth interior extension of the far relative longitude $`\phi - at`$ ($`f = 0`$ for compact deviations) and split $`p = S + q_b\nabla f = p_g + p_d`$, $`L = T - q_b f_t I = L_g + L_d`$, with $`p_g = -q_b(\mathcal{A} - \nabla f)`$, $`L_g = q_b(\mathcal{A}_t - f_t)I`$, $`L_d = T - q_b\mathcal{A}_t I`$. From $`d\mathcal{A} = 2 Z C`$ ($`C_{\mu\nu} = N\cdot(\partial_\mu N \times \partial_\nu N)`$, $`\mathcal{B}_i = \frac{1}{2}\epsilon_{ijk} C_{jk}`$), the two pieces exchange momentum via*

```math
\partial_t p_{g,i} + \partial_j L_{g,ji} = -2 q_b Z C_{ti}, \qquad \partial_t p_{d,i} + \partial_j L_{d,ji} = +2 q_b Z C_{ti},
```

   *while $`P = \int p`$ and $`J_c = \int (x - c) \times p`$ are globally conserved for fixed $`c`$ (with exact moving-domain boundary fluxes $`\dot P_\Omega = -\oint(L n - u p)`$, $`\dot J_{\Omega,c} = -\dot c \times P_\Omega - \oint(x - c) \times (L n - u p)`$). Whenever $`P \neq 0`$, the scalar product*

```math
I = P\cdot J_c, \qquad \chi = \frac{I}{\lvert P\rvert}
```

   *is completely independent of the moving or fixed center $`c(t)`$, invariant under proper spatial rotations, and reverses sign under spatial reflection. Integrating by parts gives the purely geometric area and quadratic-moment functionals $`\nabla\times p_g = -2 q_b Z\mathcal{B}`$, $`P_g = \frac{1}{2}\int r\times(\nabla\times p_g)`$, $`J_{g,c} = -\frac{1}{2}\int\lvert r\rvert^2(\nabla\times p_g)`$ ($`r = x - c`$). For the following estimate hold $`c`$ fixed in time. Combining $`s\lvert p_d\rvert \le w`$ with $`\lvert F\rvert \le w`$ gives $`\lvert P - P_g\rvert \le W/s`$, $`\lvert J_c - J_{g,c}\rvert \le M_c/s`$, $`M_c(t) \le M_c(0) + W\lvert t\rvert`$ ($`M_c = \int\lvert r\rvert w`$), and the exact smooth-interval sign certificate:*

```math
\lvert I - P_g\cdot J_{g,c}\rvert \le \frac{W\lvert J_c\rvert}{s} + \left(\lvert P\rvert + \frac{W}{s}\right)\frac{M_c(0) + W\lvert t\rvert}{s}.
```

   *Whenever the right-hand side is strictly smaller than $`\lvert I\rvert`$, the sign of $`I`$ is forced to coincide with $`\mathrm{sgn}(P_g\cdot J_{g,c})`$ on the spatial shape itself regardless of arbitrary internal motions during smooth evolution. Moreover, if $`m = \sup_{\mathbb{R}^3}\lvert Z\rvert < 1`$, continuous lifting of $`\phi`$ across all of $`\mathbb{R}^3`$ together with $`w \ge as\lvert Z\rvert\lvert B\rvert`$ yields the all-smooth-time weak-wave obstruction*

```math
\lvert P\rvert \le \frac{W}{s} + \frac{m W}{s^2\sqrt{1 - m^2}},
```

   *ruling out dispersal into uniformly small-height waves whenever $`\lvert P\rvert/W`$ is large (without constraining fragmentation or location of the strong region).*

**Theorem 4.2 (Nonplanar $`H = 0`$ Closed-Thread Family, Opposite-Sign Axial Charge at Zero Internal Residual, Pointwise Fixed $`S_x`$ Two-Root Test, and Distant-Pair Counterexamples):**
*Under the setting of Theorem 4.1:*

1. *(Nonplanar $`H = 0`$ closed-thread family and $`O(R^2/\log R)`$ conditional persistence.) Fix $`A > B_0 > 0`$, $`\lambda \neq 0`$, $`R > 1`$, $`(X, Y_0, Z_0) = x/R`$, $`u = X^2/A^2 + Y_0^2/B_0^2 - 1`$, $`v = Z_0 - \lambda X Y_0`$, $`u + i v = \rho e^{i\psi}`$, and define the smooth compactly supported hemispherical ($`H = 0`$) map $`N_1 + i N_2 = \sin\theta(R\rho) e^{i\eta(\rho)\psi}`$, $`Z = \cos\theta(R\rho)`$ (smooth $`\theta`$ odd near zero with $`\theta'(0)>0`$, rising from $`0`$ to $`\pi/2`$ on $`[0, 1]`$ and constant thereafter, with the principal branch of $`\psi`$ on $`2<\rho<3`$ since $`u\ge-1`$, smooth $`\eta \equiv 1`$ on $`[0, 2]`$ and $`\eta \equiv 0`$ on $`[3, \infty)`$). Exact contour integration over the closed levels gives*

```math
P_g = 2\pi^2 q_b A B_0 R^2 e_z, \qquad J_{g,0} = -\frac{1}{2} q_b \lambda A B_0 \pi^2 (A^2 - B_0^2) R^3 \bigl(1 + \langle u^2\rangle\bigr) e_z,
```

   *where $`\langle u^2\rangle = \frac{1}{2\pi}\int u^2 g(\rho)\,du\,dv = R^{-2}\int_0^1 t\cos^2\theta(t)\,dt = O(R^{-2})`$ denotes the average with respect to the normalized radial colour measure $`g(\rho) = (\sin^2\theta(R\rho))'/\rho`$ (it is $`J_{g,0}`$ that vanishes for circular $`A = B_0`$ or planar $`\lambda = 0`$ loops, showing the sign is non-quantized), while across all four initial preparations — (0) $`\Pi = q_b K`$ (where $`P = P_g, J_0 = J_{g,0}`$ exactly), (1) $`U = aK`$ (exact initial $`F \equiv 0`$), and (2–3) $`U = aK - V B_z`$ ($`V \neq 0`$ small, exact zero internal residual in Theorem 4.1(1)) — uniform gradient bounds give $`W = O(R\log R)`$, $`M_0(0) = O(R^2\log R)`$, $`P = P_g + O(R\log R)`$, $`J_0 = J_{g,0} + O(R^2\log R)`$, and $`\lvert I\rvert \asymp R^5`$. Hence Theorem 4.1(2) certifies preservation of the geometric sign $`-\mathrm{sgn}\,\lambda`$ up to $`\lvert t\rvert \le c_* R^2/\log R`$ **strictly conditionally on smooth existence up to that time** (and forces $`1 - m^2 = O((\log R/R)^2)`$ for all smooth times). Moreover, on the translating preparations $`U = aK - V B_z`$, linear rotor susceptibility yields*

```math
q - q_b = -\frac{V}{s^3}\mathcal{A}_z + O\bigl(\lvert B\rvert^2 + Z^2\bigr), \qquad Q_3 = \frac{V}{a s^2} P_{g,z} + O(R\log R),
```

   *so opposite small velocities $`\pm V`$ at large $`R`$ produce opposite signs of excess axial charge $`Q_3`$ with the **same** sign of $`I`$ and zero internal residual (representing different initial charge budgets, not neutral-start creation).*
2. *(Pointwise fixed $`S_x`$ two-root test and its exact rank-two boundary.) At any point with $`b = B_x \neq 0`$ and fixed local $`S_x = p`$, pick unit $`e \perp b`$ in $`T_N S^2`$ and write $`\Pi = r + y e`$ ($`r = -pb/\lvert b\rvert^2`$). The strictly convex work $`w(y) = \sqrt{l + 2 d y + c y^2} - a K\cdot r - k y - s`$ ($`(l, d, c, k) = (\det C + r^{\mathsf{T}} C r, e^{\mathsf{T}} C r, e^{\mathsf{T}} C e, a K\cdot e)`$) is minimized at $`e\cdot Y = 0`$ ($`U = aK - u_* b`$), and for every $`w > w_{\min}`$ admits exactly two roots $`y_\pm`$ of $`(c - k^2)y^2 + 2(d - t_* k)y + l - t_*^2 = 0`$ ($`t_* = w + s + a K\cdot r`$). Whenever $`K\cdot e \neq 0`$, the axial-charge excess relative to the minimum has the exact velocity-shift-invariant sign*

```math
\mathrm{sgn}\bigl[(K\cdot e)(e\cdot Y)\bigr] = \mathrm{sgn}\bigl[(N\cdot(b \times K))(N\cdot(b \times Y))\bigr],
```

   *invariant under adding any $`u b`$ to $`Y`$ (whereas allowing arbitrary pointwise 3-axis velocity subtraction when $`\mathrm{rank}\,B = 2`$ eliminates $`Y`$ identically, and fixing all three components of $`S`$ makes $`\Pi`$ unique at this same rank).*
3. *(Distant-pair counterexample and non-convergence of $`J`$ at finite $`W`$.) Adding two distant equatorial balls centered at $`\pm D_0 e_y`$ with compact radial $`f_0`$ and opposite $`\sigma = \pm 1`$ ($`\phi = \varepsilon f_0`$, $`\Pi = (q_b + \sigma\varepsilon\partial_x f_0)K`$) contributes zero net momentum, zero vector charge excess, equal work $`O(\varepsilon^2)`$, and $`\Delta J = \pm 2 D_0 \varepsilon^2 C_0 e_z`$ ($`C_0 = \int(\partial_x f_0)^2 > 0`$), flipping $`\mathrm{sgn}\,I`$ when $`P_z\ne0`$ as in the family above. Given a bounded interior window and a finite smooth observation interval, one may take $`D_0`$ sufficiently large for the two choices to agree there and have identical $`(W,P,Q)`$. Placing infinitely many disjoint pairs with $`\varepsilon_n = 2^{-n}`$, $`D_n = 16^n`$, and alternating signs yields smooth data with finite $`W`$ and finite $`\int\lvert p\rvert`$ whose angular momentum $`J`$ oscillates without limit as ball radius grows.*

---

### Tier II — Primary-Archive & Pure-Stdlib Verified Numerical Certificates (Package 348)

Tables 6–7 verify Theorems 4.1–4.2 (`packet_348/raw/data.json`, $`a = 0.6`$, $`s = 0.8`$, $`A = 2`$, $`B_0 = 1`$, $`\lambda = 0.5`$, $`n \in \{32, 56\}`$), complemented by complete pure-stdlib recomputation of all 12 `algebra` states (32-point Gauss–Legendre $`M, M_1`$), all 8 `reversal` two-root states, and the 120-point Gauss–Legendre analytical area/moment references in `verify_paper_xcii.py`.

**Table 6.** Nonplanar $`H = 0`$ closed-thread initial volume quadratures ($`n = 56`$, $`\lambda = 0.5`$, `packet_348/raw/data.json`; across all 12 `algebra`, 8 `reversal`, and 32 `ring` rows: all algebraic, Legendre, causal, dynamic, Hessian, rank-2/rank-3 projection, and fixed $`S_x`$ two-root identities $`\le 4.465 \times 10^{-15}`$ (with Hessian-impulse residual $`\le 9.993 \times 10^{-16}`$), causal / dynamic / $`p_d = 0`$ / centre violations `0`, $`P_g`$ reference error $`\le 1.672 \times 10^{-9}`$, $`J_{g,0}`$ reference error $`\le 4.587 \times 10^{-9}`$, $`U = aK`$ frozen-flux residuals $`\le 3.170 \times 10^{-15}`$, two-grid $`n = 32 \to 56`$ relative discrepancy across the 6 certified integrals $`\le 1.700 \times 10^{-7}`$, and $`\lambda \mapsto -\lambda`$ mirror residual $`\le 8.245 \times 10^{-16}`$; variants `0..3` denote $`\Pi = q_b K`$, $`U = aK`$, $`V = +0.12`$, $`V = -0.12`$).

| $`R`$ | Var. | $`W`$ | $`M_0`$ | $`P_z`$ | $`J_{0,z}`$ | $`\int F_z`$ | $`Q_3`$ | Node $`\min D`$ | $`t = 0`$ bound ratio | Smooth horizon $`T_{\mathrm{cert}}`$ |
|---|---|---|---|---|---|---|---|---|---|---|
| `8` | `0` | `3137.244591` | `56638.72812` | `1894.964045` | `-5700.07729` | `169.7274339` | `-40.49374682` | `0.64` | `40.19403552` | `0` |
| `8` | `1` | `3063.491788` | `55388.97629` | `1648.862437` | `-3775.702262` | `2.692e-15` | `-2019.936397` | `0.64` | `63.24682319` | `0` |
| `8` | `2` | `3082.301045` | `55743.53421` | `1959.396683` | `-5400.567685` | `226.5574594` | `-1513.186449` | `0.6347443161` | `40.23902622` | `0` |
| `8` | `3` | `3081.127917` | `55718.09378` | `1352.975351` | `-2206.337683` | `-219.7486277` | `-2458.544498` | `0.6347629645` | `124.2732219` | `0` |
| `512` | `0` | `313716.1696` | `322718823.9` | `7761772.728` | `-1490261336` | `166.4485231` | `-2591.599797` | `0.64` | `0.334888388` | `2406.049916` |
| `512` | `1` | `311164.7091` | `320763912.3` | `7761511.412` | `-1490163806` | `-1.426e-11` | `-247880.0491` | `0.64` | `0.332664983` | `2434.677081` |
| `512` | `2` | `313078.3635` | `322869675.4` | `7793387.03` | `-1501718034` | `21646.60529` | `2182229.113` | `0.6347437751` | `0.3324610343` | `2439.066112` |
| `512` | `3` | `313076.4439` | `322867151.9` | `7729659.789` | `-1478614708` | `-21636.38208` | `-2668603.2` | `0.6347570578` | `0.337395483` | `2382.865843` |

**Table 7.** Excluded auxiliary absolute-value quadrature diagnostics failing the preregistered $`10^{-5}`$ two-grid tolerance between $`n = 32`$ and $`n = 56`$ (`packet_348/raw/data.json`; retained transparently in the primary archive and excluded from all numerical conclusions, while the underlying inequalities $`s\lvert p_d\rvert \le w`$ and $`\lvert F\rvert \le w`$ are proved analytically in Theorem 4.1).

| Auxiliary diagnostic | Max $`n = 32 \to 56`$ relative discrepancy |
|---|---|
| $`\int \lvert p_{d,z}\rvert\,d^3 x`$ | `0.002177359061` |
| $`\int \lvert F_z\rvert\,d^3 x`$ | `0.002168961152` |

---

<a id="p349"></a>
## 5. Divergence-Free Local Momentum-Moment Windows, Polar-Cap Connected-Arc Bounds, Mirrored Pairs, and Global Equatorial Dispersive Escape (Package 349)

### Tier I — Exact Continuum Results

**Theorem 5.1 (Divergence-Free Local Momentum-Moment Windows Without Distant Lever Arms, Polar-Cap Work Floor, and Coarea Connected-Arc Diameter Bound):**
*Work in unmodified $`\mathcal{L}_0 = 1 - \sqrt{D}`$ on $`\mathbb{R}^{1,3}`$ over the uniform equatorial rotor ($`0 < a < 1`$, $`s = \sqrt{1 - a^2}`$, $`q_b = a/s`$) with compact smooth deviations on the regular branch $`D > 0`$. From $`2w = (U - aK)^{\mathsf{T}}\Lambda(U - aK) + \mathrm{tr}\,G + \mathrm{tr}[(I - a^2 K K^{\mathsf{T}})\Lambda] - 2s`$ ($`G = B^{\mathsf{T}}\Lambda B \succeq 0`$, $`T = G + (s - \sqrt{D})I`$), we have $`\mathrm{tr}\,G \le 2w`$ pointwise.*

1. *(Divergence-free local test masks and frozen-final-center moving-window bound.) Fix center $`c`$, scale $`R > 0`$, $`y = (x - c)/R`$, and a smooth (or $`C^2`$ piecewise-smooth) compactly supported divergence-free mask $`X(y) = \mathrm{curl}_y A(y)`$. Testing $`\partial_t S + \mathrm{div}\,T = 0`$ against $`X`$ eliminates both gradient subtractions and the isotropic pressure $`(s - \sqrt{D})I`$ identically, yielding for $`L_X(c, t) = \int S(t, x)\cdot X(y)\,dx`$:*

```math
\partial_t(S\cdot X) + \mathrm{div}(T X) = R^{-1} G : \mathrm{sym}\nabla_y X, \qquad \lvert L_X(c, t) - L_X(c, 0)\rvert \le \frac{2\Gamma_X}{R}\int_0^t W_{\mathrm{edge}}(c, \tau)\,d\tau,
```

   *where $`\Gamma_X = \sup\|\mathrm{sym}\nabla_y X\|_{\mathrm{op}}`$ and $`\mathrm{edge} = \mathrm{supp}(\mathrm{sym}\nabla_y X)`$ (a naive radial cutoff on $`S`$ without the curl correction fails by leaving linear isotropic pressure!). Choosing a radial cutoff $`\eta_0(r)`$ ($`\eta_0 = 1`$ on $`r \le b`$, $`\eta_0 = 0`$ on $`r \ge B_0 > b`$, $`r = \lvert y\rvert`$) and for each constant unit vector $`e`$*

```math
A_P = \frac{1}{2}\eta_0(r)\,e \times y, \qquad A_J = e\int_r^\infty u\,\eta_0(u)\,du,
```

   *gives $`X_P = \eta_0 e + \frac{1}{2} r\eta_0'(e - n(n\cdot e))`$ ($`n = y/r`$) and $`X_J = \eta_0 e \times y`$, reducing to pure translation and rotation inside $`r \le b`$ with edge source supported strictly in the shell $`b \le r \le B_0`$. Defining $`e\cdot P_L = L_{X_P}`$ and $`e\cdot J_L = L_{X_J}`$ (with $`J_L`$ divided by $`R`$) and uniform bounds $`(\Gamma_i, K_i, H_i, D_i)`$ for $`\|\mathrm{sym}\nabla_y X\|_{\mathrm{op}}, \lvert X\rvert, \lvert A\rvert, \|\nabla A\|_{\mathrm{op}}`$ ($`i \in \{P, J\}`$), when a single initial component lies inside the $`r \le b`$ plateau and all others lie outside $`r \ge B_0`$, setting $`E_i = 2\Gamma_i R^{-1}\int_0^t W_{\mathrm{edge}}\,d\tau \le 2\Gamma_i W t/R`$ preserves the local sign $`\mathrm{sgn}(P_L\cdot J_L) = \mathrm{sgn}(P_0\cdot J_0)`$ whenever*

```math
\lvert P_0\cdot J_0\rvert > \lvert J_0\rvert E_P + (\lvert P_0\rvert + E_P) E_J,
```

   *with zero distant lever arm. For any moving center $`c(t)`$ whose initial plateau still covers the component while excluding all others, applying the bound on $`[0, t]`$ to the mask frozen at the final position $`c(t)`$ (where $`P_0`$ is unchanged and $`J_0(c') = J_0(c) + (c - c') \times P_0/R`$ preserves $`P_0\cdot J_0`$) controls $`L_X(c(t), t)`$ simultaneously across all admissible final centers without any assumption on the velocity of $`c(t)`$. Measure the edge work over the history of the frozen mask (or use total work). A uniform sign test requires a uniform upper bound for $`\lvert J_0(c')\rvert`$ over the admissible centers.*
2. *(Polar-cap work floor, coarea connected-arc diameter bound, and polynomial-weight scaling boundary.) Let $`\Omega = B_{B_0 R}(c)`$ ($`A\rvert_{\partial\Omega} = 0`$) and fix $`0 < \delta \le 1`$. Define the capped 1-form $`\mathcal{A}^\delta = \min\{1, (1 - Z^2)/\delta\}\,d\phi`$ and polar-cap set $`U_\delta = \{1 - Z^2 < \delta\}`$, so weakly $`\mathrm{curl}_x\mathcal{A}^\delta = \frac{2 Z}{\delta}\mathbf{1}_{U_\delta}\mathcal{B}`$. From $`w + s \ge \sqrt{s^2 + a^2 Z^2 + s^2\lvert B\rvert^2 + \lvert\mathcal{B}\rvert^2}`$, we have $`w \ge s\lvert\mathcal{B}\rvert`$ and $`w \ge a s\lvert Z\rvert\lvert B\rvert`$, while $`\lvert\mathcal{A}^\delta - \mathcal{A}\rvert \le Z^2\lvert B\rvert/\sqrt{\delta}`$ yields $`\lvert S + q_b\mathcal{A}^\delta\rvert \le C_\delta w`$ with $`C_\delta = 1/s + 1/(s^2\sqrt{\delta})`$ (sharpened to $`C_1 = 1/s`$ at $`\delta = 1`$). Hence the purely geometric cap functional*

```math
L_g^\delta = -q_b\int \mathcal{A}^\delta\cdot X = -\frac{2 q_b R}{\delta}\int_{\Omega \cap U_\delta} Z\mathcal{B}\cdot A
```

   *obeys $`\lvert L_X - L_g^\delta\rvert \le K_X C_\delta W_\Omega`$. Whenever the reserve $`B_* = \lvert L_X(c, 0)\rvert - 2\Gamma_X W t/R - K_X C_\delta W > 0`$, $`L_g^\delta`$ retains the initial sign with modulus $`\ge B_*`$, forcing both the polar-cap work floor and (via the smooth coarea formula over regular colours in $`U_\delta`$, subtracting $`A`$ at an interior point on closed curves or at $`\partial\Omega`$ on boundary-to-boundary arcs where $`A = 0`$) the connected-arc diameter product bound:*

```math
W_{\Omega \cap U_\delta}(t) \ge \frac{s\delta B_*}{2 q_b R H_X}, \qquad d_m\,W_{\Omega \cap U_\delta}(t) \ge \frac{s\delta B_*}{2 q_b D_X},
```

   *where $`d_m`$ is the essential supremum of diameters of connected colour-fibre components inside $`\Omega \cap U_\delta`$. In particular, choosing the half-threshold $`d = \frac{s\delta B_*}{4 q_b D_X W}`$ guarantees at least half the work floor ($`\ge \frac{s\delta B_*}{4 q_b R H_X}`$) is carried specifically by connected arcs of diameter $`\ge d`$ inside $`\Omega \cap U_\delta`$ (without asserting survival of one single tracked arc or exact pole). By contrast, smooth polynomial weights $`\mathcal{A}_m = (1 - Z^{2m+2})d\phi`$ ($`\mathrm{curl}\,\mathcal{A}_m = 2(m + 1)Z^{2m+1}\mathcal{B}`$) satisfy $`\lvert S + q_b\mathcal{A}_m\rvert \le (1/s + \sqrt{m}/s^2)w`$, whose $`\sqrt{m}`$ degradation forbids taking $`m \to \infty`$ at fixed $`R`$.*

**Theorem 5.2 (Zero-Global-Momentum Mirrored Strong Pairs vs. Global Small-Data Equatorial Dispersive Controls at Identical Budgets):**
*Under the setting of Theorem 5.1:*

1. *(Zero-global-momentum mirrored two-loop pairs and conditional $`O(R^2/\log R)`$ local retention.) Place the smooth nonplanar $`H = 0`$ loop of Theorem 4.2(1) ($`A = 2, B_0 = 1, \lambda = \pm 1/2`$, translating initial speed $`U = aK - V\partial_z N`$, fixed $`0 < \lvert V\rvert < s`$ guaranteeing $`U^{\mathsf{T}} C^{-1} U \le a^2 + V^2 < 1`$, support inside radius $`\sqrt{41} R`$) at $`c_+ = +14 R e_z`$, and place at $`c_- = -14 R e_z`$ its copy obtained by spatial rotation by $`\pi`$ about $`x`$ combined with target flip $`N_3 \mapsto -N_3`$. Then globally $`P = 0`$, $`J = 0`$, $`Q_1 = Q_2 = 0`$, and the initial first moment of excess energy vanishes; the two runs $`\lambda = \pm 1/2`$ (related by spatial reflection in $`y`$) share **identical** global $`(W, E, \mathbf{Q}, P = 0, J = 0)`$, while both upper and lower windows carry the **same** local sign $`-\mathrm{sgn}\,\lambda`$, with upper-window asymptotics*

```math
P_0 = 4\pi^2 q_b R^2 e_z + O(R\log R), \qquad J_0 = -3\lambda\pi^2 q_b R^2 e_z + O(R\log R), \qquad W \asymp R\log R.
```

   *Using test masks with $`b = 8, B_0 = 12`$ (and centers within $`R`$ of $`c_\pm`$ and radial scale in $`[0.95, 1.05]`$), for fixed $`0 < \delta \le 1`$ and sufficiently large $`R`$, on the interval*

```math
0 \le t \le c_* \frac{R^2}{\log R}
```

   *strictly conditionally on smooth existence up to $`t`$, both windows preserve the distinguishable local sign $`-\mathrm{sgn}\,\lambda`$ (for both $`S`$ and $`L_g^\delta`$) and retain polar-cap work $`\ge c_1 \delta R`$ on connected colour arcs of diameter $`\ge c_2 \delta R/\log R`$ inside $`1 - Z^2 < \delta`$ (at least order $`1/\log R`$ of total work $`W`$ at fixed $`\delta`$, even past the time when the two halves come into causal contact).*
2. *(Global small-data equatorial dispersive control in two explicit limit orders.) Restrict to the invariant equator $`N = (\cos\phi, \sin\phi, 0)`$ (action $`1 - \sqrt{1 + \lvert\nabla\phi\rvert^2 - \phi_t^2}`$, lifted real phase $`\phi`$). Performing the exact volume-preserving hodograph rotation*

```math
T = \frac{t - a\phi}{s}, \qquad \Psi = \frac{\phi - a t}{s}, \qquad \tau = \frac{T}{L}, \qquad y = \frac{x}{L}, \qquad u = \frac{\Psi}{L}
```

   *reduces unmodified $`\mathcal{L}_0`$ identically to the 3D quasilinear wave equation*

```math
g^{\mu\nu} u_{\mu\nu} = 0, \qquad g^{\mu\nu} = \eta^{\mu\nu} - \frac{u^\mu u^\nu}{1 + u^\lambda u_\lambda}.
```

   *Using the Klainerman vector fields $`\Gamma`$ (translations, rotations, Lorentz boosts, scaling) and energy $`E_{12} = \sum_{\lvert I\rvert \le 12}\|\partial\Gamma^I u\|_2^2`$, Klainerman–Sobolev decay*

```math
\lvert\partial\Gamma^j u\rvert \le \frac{C\sqrt{E_{12}}}{(1 + \tau + \lvert y\rvert)\sqrt{1 + \lvert\tau - \lvert y\rvert\rvert}} \qquad (j \le 9)
```

   *closes the cubic commutator estimate $`\widetilde E_{12}' \le C C_0^2 \varepsilon^2 (1 + \tau)^{-2}\widetilde E_{12}`$ for sufficiently small scaled data norm $`\varepsilon`$, proving **global forward smooth existence** with $`1 + a u_\tau > 0`$ and $`D`$ uniformly bounded away from zero:*
   - *Limit Order 1 (fixed pair $`R`$, then sufficiently large $`L`$, then $`t \to \infty`$):* setting $`\phi(0, x) = 0`$, $`p = q_b + L^{-3/2} A f(x/L) + L^{-3} Q h_0(x/L)`$ for smooth radial $`f,h_0`$ supported in the unit ball ($`\int f = 0, \int f^2 > 0, \int h_0 = 1`$) matches $`(W, E, \mathbf{Q}, P = 0, J = 0)`$ identically with $`\varepsilon = O_{W, Q, a}(L^{-3/2})`$, keeps even the total phase $`\lvert\phi - at\rvert`$ uniformly small for large $`L`$, concentrates all work along speed $`s`$ and empties every inner cone $`\lvert x\rvert \le c t`$, $`0 < c < s`$, of work. In each fixed-radius moving ball both the work and the absolute charge excess $`\int\lvert q - q_b\rvert`$ tend to zero uniformly in the center. No charge concentration claim is made on growing volumes.
   - *Limit Order 2 (matched spatial scale $`L = \kappa R`$, $`0 < \kappa < 14`$, two equatorial balls at $`c_\pm`$, then large $`R`$):* taking $`f, h_0`$ to be identical translates of the respective smooth radial profiles in the two unit balls and normalized jointly across both balls ($`\int_{\mathrm{two\,balls}} f = 0, \int_{\mathrm{two\,balls}} f^2 = 1, \int_{\mathrm{two\,balls}} h_0 = 1`$, i.e. $`\int_{\mathrm{one\,ball}} h_0 = 1/2`$), matching $`W/2`$ and $`Q_3/2`$ per ball via $`p - q_b = A L^{-3/2} f + Q_3 L^{-3} h_0`$ yields scaled norms $`O(\sqrt{\log R}/R)`$ and $`O(1/R)`$ (using $`W \asymp R\log R`$ and $`Q_3 = O(R^2)`$), closing global nonlinear existence for large $`R`$ across both interacting balls. At any common time $`t_R/R \to \infty`$ with $`t_R \le c_* R^2/\log R`$ (in particular $`t_R = R\log R`$), every moving ball of radius $`12 R`$ obeys*

```math
\frac{W_{\mathrm{wave,ball}}}{W} \le C_\kappa\left(1 + \frac{t_R}{R}\right)^{-2} = O\!\left(\frac{1}{\log^2 R}\right) \qquad (t_R = R\log R),
```

   *strictly smaller than the $`\Omega(1/\log R)`$ lower bound on the polar-cap work fraction of the strong pair whenever the strong pair stays smooth up to $`R\log R`$ (note that in Limit Order 2 the total phase $`L\varepsilon = O(\sqrt{\log R})`$ is not uniformly small, and the dispersive control is a separate Cauchy datum at matched budgets, not a dynamic transition from the strong pair).*

---

### Tier II — Primary-Archive & Pure-Stdlib Verified Numerical Certificates (Package 349)

Tables 8–10 verify Theorems 5.1–5.2 (`packet_349/raw/data.json`, $`a = 0.6`$, $`s = 0.8`$, $`V = 0.12`$, $`\lambda = 0.5`$, $`\delta = 1/4`$, $`C_\delta = 4.375`$, quintic cutoff on $`[8, 12]`$ with certified constants $`(\Gamma_P, K_P, H_P, D_P) = (4, 4, 6, 4)`$, $`(\Gamma_J, K_J) = (3, 12)`$), with complete pure-stdlib recomputation of all 6 `jets` masks and 3×3 Jacobi symmetric operator norms, the 100-point Gauss–Legendre polar-cap reference integrals, all 18 `waves` two-ball matched-budget bisection rows ($`3n \in \{108, 180\}`$), and cross-package consistency with Package 348 in `verify_paper_xcii.py`.

**Table 8.** Zero-global-momentum mirrored two-loop pairs ($`n = 60`$, $`\lambda = 0.5`$, $`\delta = 1/4`$, `packet_349/raw/data.json`; across $`R \in \{8, 512, 2^{20}\}`$ and $`n \in \{36, 60\}`$: cap-mass integral residual $`\le 1.111 \times 10^{-15}`$, cap-impulse reference error $`\le 3.080 \times 10^{-10}`$, cap-moment reference error $`\le 8.464 \times 10^{-10}`$, two-grid ring discrepancy $`\le 1.546 \times 10^{-9}`$, and $`\lambda \mapsto -\lambda`$ mirror residual $`\le 6.400 \times 10^{-16}`$; at $`R = 8, 512`$ the conservative local bound exceeds `1` at $`t = 0`$, while at $`R = 2^{20}`$ it activates with ratio `0.01017243347` and certifies smooth-interval horizon, half-horizon arc diameter, and half-horizon long-arc work without PDE time-stepping).

| $`R`$ | Total $`W`$ | Total $`Q_3`$ | Upper $`P_z`$ | Upper $`J_z/R`$ | Initial ratio | Smooth horizon $`T_{\mathrm{loc}}`$ | Half-horizon $`d_{\mathrm{half}}`$ | Half-horizon $`W_{\mathrm{arc}}`$ | Node $`\min D`$ |
|---|---|---|---|---|---|---|---|---|---|
| `8` | `6164.602088` | `-3026.3729` | `1959.396683` | `-675.0709603` | `26930.32691` | `0` | `0` | `0` | `0.6347437105` |
| `512` | `626156.7267` | `4364458.226` | `7793387.03` | `-2933043.035` | `28.37256381` | `0` | `0` | `0` | `0.6347802628` |
| `1048576` | `2100544773` | `2.034527499e+13` | `3.255533665e+13` | `-1.220828685e+13` | `0.01017243347` | `563810219.5` | `222.1709234` | `296707.1353` | `0.6347772512` |

**Table 9.** Matched-budget two-ball equatorial dispersive controls ($`n = 60`$, $`3n = 180`$ radial Gauss–Legendre nodes, `packet_349/raw/data.json`; across all 18 rows $`n \in \{36, 60\}`$: exact $`(W, Q_3)`$ matching error vs. Table 8 $`\le 1.056 \times 10^{-13}`$ and two-grid wave discrepancy $`\le 1.480 \times 10^{-9}`$; at fixed $`R`$, $`\max\lvert p - q_b\rvert`$ decreases strictly with $`\kappa = L/R`$, while $`R = 8, \kappa = 1`$ is explicitly outside the small-data regime).

| $`R`$ | $`\kappa = L/R`$ | Amplitude $`A`$ | Matched $`W`$ | Matched $`Q_3`$ | $`\max\lvert p - q_b\rvert`$ | Node $`\min D`$ |
|---|---|---|---|---|---|---|
| `8` | `1` | `146.8967002` | `6164.602088` | `-3026.3729` | `13.15476296` | `0.006456688943` |
| `8` | `4` | `131.8978783` | `6164.602088` | `-3026.3729` | `1.238310059` | `0.5176849474` |
| `8` | `12` | `149.816973` | `6164.602088` | `-3026.3729` | `0.2636964767` | `0.6102535587` |
| `512` | `1` | `1604.865879` | `626156.7267` | `4364458.226` | `0.2145412581` | `0.6113273089` |
| `512` | `4` | `1569.354373` | `626156.7267` | `4364458.226` | `0.02766990522` | `0.636726394` |
| `512` | `12` | `1564.993263` | `626156.7267` | `4364458.226` | `0.005343093382` | `0.6393770369` |
| `1048576` | `1` | `94339.95588` | `2100544773` | `2.034527499e+13` | `0.0001373150255` | `0.6399817875` |
| `1048576` | `4` | `91095.6952` | `2100544773` | `2.034527499e+13` | `1.734735875e-05` | `0.6399979498` |
| `1048576` | `12` | `90682.50538` | `2100544773` | `2.034527499e+13` | `3.341127525e-06` | `0.6399996105` |

**Table 10.** Divergence-free test-mask jets and symmetric operator-norm audit (`packet_349/raw/data.json`, fine difference step $`h = 0.001`$; across all 6 test points: determinant residual $`\le 2.935 \times 10^{-16}`$, signed $`S`$ residual $`\le 5.552 \times 10^{-17}`$, exact mask divergence residual $`\le 2.221 \times 10^{-16}`$, coarse $`h = 0.002`$ gradient / edge-source residuals $`\le 7.855 \times 10^{-7}`$ / $`\le 1.673 \times 10^{-7}`$, fine $`h = 0.001`$ gradient / edge-source residuals $`\le 1.964 \times 10^{-7}`$ / $`\le 4.182 \times 10^{-8}`$ with exact $`4\times`$ refinement, symmetric operator-norm bound violations against $`(\Gamma_P, \Gamma_J) = (4, 3)`$ identically `0`, and paired equal-work / fixed $`S_x`$ opposite-charge residuals $`\le 2.221 \times 10^{-16}`$).

| Case | $`\lvert y\rvert`$ | $`D`$ | $`\lVert\mathrm{sym}\nabla X_P\rVert_{\mathrm{op}}`$ | $`\lVert\mathrm{sym}\nabla X_J\rVert_{\mathrm{op}}`$ | Fine grad. err. | Fine edge-src err. |
|---|---|---|---|---|---|---|
| `0` | `9.5` | `1.126234741` | `0.5903150363` | `1.201139077` | `8.754e-08` | `1.469e-08` |
| `1` | `9.698582371` | `1.513243122` | `0.5759260552` | `2.064545551` | `1.964e-07` | `2.039e-08` |
| `2` | `9.899494937` | `1.404543369` | `0.4084593301` | `1.992399749` | `1.652e-07` | `1.692e-08` |
| `3` | `10.10259868` | `1.108005104` | `0.3880036069` | `1.359445911` | `1.142e-07` | `2.008e-08` |
| `4` | `10.30776406` | `1.463511779` | `0.1978502657` | `2.203133158` | `1.467e-07` | `4.182e-08` |
| `5` | `10.51487042` | `1.464164087` | `0.419761817` | `1.890135576` | `1.536e-07` | `2.930e-09` |

---

## 6. Tier III — Exclusions, Sealed Mid-Run Corrections, and Complete `OPEN` Ledger

### 6.1 Exclusions (`REJECTED.md`) and Sealed Mid-Run Corrections

Every excluded interpretation and negative control from `packet_346..349/REJECTED.md` (`26` items total) and all three sealed mid-run corrections are recorded verbatim in scope:

- **Package 346 exclusions (transcribed faithfully from source `REJECTED.md`, itemized in `manifest.json`):**
  1. Stability of the moving transition based solely on its single angular turn is excluded in the sense of linear transverse growth; the turn need not change even while bending grows.
  2. A negative static quadratic form alone is insufficient for instability: at $`q = 0`$, free motion of the second component raises the form above zero and removes the growing normal mode.
  3. Variation of the column integral of work does not by itself prove slip relative to the layer, because the tilted normal flux already supplies the leading lateral flow; conversely, vanishing first depth moment does not prove zero current.
  4. The 1D single-angle equation of Package 345 and separate conservation of the two reserves are not imposed outside 1D; beyond first order even the work expansion requires a separate proof.
  5. Neither monochromaticity of a single eigenmode nor constancy of layer speed transfers automatically to a nonlinear free release; the separating-front strengthening applies to the linearized tangent evolution, and a persistent gap to the compensating trains is not proved for finite-amplitude perturbations.
  6. The threshold $`q \ge as`$ excludes the established growing normal-mode branch on the infinite plateau, but does not prove general nonlinear stability (including for finite-aperture excitations).
- **Package 347 exclusions (`packet_347/REJECTED.md`) and sealed mid-run sign correction:**
  1. The claim that "work moves along each colour fibre" violates $`B S`$ kinematics: for every spatial fibre tangent $`\tau`$, $`S\cdot\tau = 0`$ identically (which does not forbid circulation along the axis of a bundle).
  2. Tag divergence and decay of tag correlation do not prove nonlinear breakup: the exact open-plane counterexample $`W = (\lambda/z)^2 e^{-iku}`$ has strictly stationary densities alongside unbounded differential longitudinal separation.
  3. Zero energy outflow through an invariant torus does not prove autonomy: in Theorem 3.2(1), the entire required radial momentum is supplied across the lateral boundary.
  4. Pointwise vanishing of the four stress components $`T_{rr}, T_{zz}, T_{rz}, T_{\varphi\varphi}`$ does not imply vanishing stress on all planes, leaving nonzero mixed shear $`T_{lr}^2 + T_{l2}^2 = d B_0`$.
  5. Return of longitude modulo a full turn does not identify the trajectory: at integer turn limit in Theorem 3.2(1), instantaneous colour slip can remain nonzero.
  6. In the curved-tube integral bound of Theorem 3.1(2), one cannot drop boundary inflow $`I(t)`$, conflate deficit with work, or replace a fixed axis by a freely moving one without accounting for $`\partial_t l`$; small integral deficit does not control distance to a single prescribed profile.
  7. **Sealed mid-run sign correction (commit `287838524`):** an initial negative overall sign in the auxiliary mid-cylinder tag-acceleration formula `(18)` (present in stage `97619aa39`) was detected by direct Cartesian differentiation of $`(\Pi - U)/e`$ across both orientations and corrected to the positive sign $`\nabla_{t+V}\dot N_{\mathrm{tag}}\rvert_{t=0} = +B_0 W_{\mathrm{tag}}/(R j(d + B_0))`$ before sealing; the blind formula `(8)` of `BEND.md` was unaffected.
- **Package 348 exclusions (`packet_348/REJECTED.md`) and sealed mid-run implementation corrections:**
  1. The direction of $`P`$ does not determine the direction of work flux $`F`$: at $`V = 0`$ ($`U = aK`$) in Theorem 4.2(1), initial $`F \equiv 0`$ while $`P`$ is large.
  2. Conservation of $`I = P\cdot J_c`$ does not prove invariance of the polar preimage, quantization, or localization in one tube: the family has $`H = 0`$ and passes continuously through a planar loop ($`\lambda = 0`$).
  3. Zero internal motion in the orthogonal decomposition of Theorem 4.1(1) is compatible with both signs of excess axial charge $`Q_3`$ via $`U = aK - V B_z`$.
  4. The smooth-interval horizon of the sign certificate is not a lower bound on the existence time of the PDE solution; on the small control loop ($`R = 8`$), the sufficient bound fails to trigger even at $`t = 0`$.
  5. One cannot replace $`W`$ by an arbitrary fraction of energy, discard surface terms from $`f`$, or treat arbitrary pointwise velocity relabeling as observable (at spatial $`\mathrm{rank}\,B = 2`$, pointwise 3-axis velocity subtraction annihilates $`Y`$ identically).
  6. **Excluded auxiliary quadrature diagnostics & pre-sealing fixes (`REPRO.md`):** the two auxiliary absolute-value integrals $`\int\lvert p_{d,z}\rvert`$ and $`\int\lvert F_z\rvert`$ failed the $`10^{-5}`$ grid tolerance (`0.002177` and `0.002169`, Table 7) and are excluded from numerical conclusions (while the pointwise inequalities are proved analytically). Earlier pre-sealing implementation defects (missing broadcast multiplicity in $`b`$ causing a $`16\times`$ error in $`P`$, replacing the true Hessian $`\mathcal{L}_{UU} = (\det C/d)(C - U U^{\mathsf{T}})^{-1}`$ by $`\Lambda`$ in $`M`$, and separating rank-2 single-element pseudoinverse from rank-3 collective Gram inversion) were corrected before sealing; the blind derivations were unchanged.
- **Package 349 exclusions (`packet_349/REJECTED.md`) and sealed mid-run quadrature refinement:**
  1. Zero global vectors $`P = 0, J = 0`$ are compatible with nonzero local signs in both windows; even matching total $`W, E`$ and full vector charge excess $`\mathbf{Q}`$ does not determine the local sign.
  2. Multiplying $`S`$ by a bare radial cutoff without the divergence-free transverse curl correction fails Theorem 5.1(1) and admits linear error from weak waves.
  3. Boundary-velocity terms cannot be dropped in moving-domain balances; the final-position estimate instead integrates over the history of the fixed shell frozen at the final center.
  4. Existence of a long connected polar-cap arc on every slice does not prove continuous persistence of one and the same arc; a large local sign allows carrier replacement.
  5. The weak dispersive control matches the global budgets (and per-ball $`W/2, Q_3/2`$) without matching the initial local impulses of the strong parts; no dynamic transition from the strong pair to the weak wave is claimed.
  6. The integral-inequality horizon is not a PDE lifetime bound; at $`R = 8`$ and $`R = 512`$, the conservative sufficient condition fails even at $`t = 0`$.
  7. Dispersive work escape in the weak control does not prove thin-shell concentration of the sign-changing axial charge $`Q_3`$ on growing volumes; rigorously proved is emptying of fixed-radius moving balls of work and absolute charge excess.
  8. **Sealed mid-run quadrature refinement (`REPRO.md`):** refining the 1D scalar radial wave quadrature from $`n = 36, 60`$ (which gave $`2.83 \times 10^{-5}`$ discrepancy in $`A`$ at $`R = 8, \kappa = 1`$) to $`3n = 108, 180`$ across all wave rows reduced the maximum two-grid wave discrepancy to $`\le 1.480 \times 10^{-9}`$.

### 6.2 Complete `OPEN` Ledger (`16` Items)

**Table 11.** Complete `OPEN` ledger consolidating all `16` open problems from `packet_346..349/OPEN.md` verbatim in scope (with `packet_346/OPEN.md` itemized by exact SHA-256 in `manifest.json` due to an internal link to omitted `COMPARISON.md`, and `packet_347..349/OPEN.md` bundled verbatim in `PAPER_XCII_PRIMARY_INPUTS.zip`).

| ID | Pkg | Archive Source | Concise Pure-PDE Open Problem Statement | Status |
|---|---|---|---|---|
| `OPEN-346.1` | 346 | `packet_346/SHA256SUMS` (`OPEN.md` in `manifest.json`) | Post-saturation nonlinear evolution of paired opposite perturbations on one moving layer at fixed $`v`$ (plus unperturbed control and switching $`v`$), tracking proper area, work per area, comoving tube integrals, boundary fluxes, and depth moment after loss of a single shared normal; whether positive excess work relative to the layer persists after wave departure. | `OPEN` |
| `OPEN-346.2` | 346 | `packet_346/SHA256SUMS` (`OPEN.md` in `manifest.json`) | Controlled nonlinear departure time for perturbations with nonzero growing-mode coefficient $`c_+`$, accounting for characteristic deformation and transverse mode interaction beyond single-chart linear estimates. | `OPEN` |
| `OPEN-346.3` | 346 | `packet_346/SHA256SUMS` (`OPEN.md` in `manifest.json`) | Whether a positive transverse continuation of the relative-angle reserve with its own conservation law exists beyond first order, or proof of a local-current obstruction, including contributions from zeros of $`\Pi \pm Y`$. | `OPEN` |
| `OPEN-346.4` | 346 | `packet_346/SHA256SUMS` (`OPEN.md` in `manifest.json`) | Joint limit $`v \to 0`$ with amplitude and transverse wave number $`q`$ (where first-order reserve variations vanish by symmetry), including the sign of the second variation of work upon polar-loop nucleation. | `OPEN` |
| `OPEN-347.1` | 347 | `packet_347/OPEN.md` | Full nonlinear curved-tube release simultaneously tracking the deficit bound, radial momentum balance, colour change, mixed shear stress, $`D`$, exterior budget, and normal bundle width across all three initial preparations ($`\chi = 0, 1, j/(j + B_0)`$) and non-axisymmetric perturbations, to test whether lateral exchange establishes a restoring response after initial divergence. | `OPEN` |
| `OPEN-347.2` | 347 | `packet_347/OPEN.md` | Long-time limit of transverse width drift in the straight null holomorphic family at small nonzero deficit $`\mathcal{D}_l`$, either bounding projections onto zero-mode moduli or constructing data with proved secular drift. | `OPEN` |
| `OPEN-347.3` | 347 | `packet_347/OPEN.md` | Removing the axisymmetric profile restriction in the straight timelike no-go theorem and removing exterior rigid rotation around a polar loop; existence of long-lived autonomous motion with positive mean-square colour slip on one fully open map. | `OPEN` |
| `OPEN-347.4` | 347 | `packet_347/OPEN.md` | Rotor-background analogue of the causal deficit current for subtracted excess work $`e - aq`$ and work flux $`S - aj`$, accounting for distinct tag velocities of energy vs. excess-work currents. | `OPEN` |
| `OPEN-348.1` | 348 | `packet_348/OPEN.md` | Smooth existence lifetime of the nonplanar $`H = 0`$ closed-thread release for $`V = 0`$ and $`\pm V`$ without axisymmetry, tracking exchange sources, nested-tube boundary fluxes around all large $`\lvert Z\rvert`$ components, $`\min D`$, chords, and moment tails, and locating where the sign recovers globally if it exits a tube before $`T_{\mathrm{cert}}`$. | `OPEN` |
| `OPEN-348.2` | 348 | `packet_348/OPEN.md` | Whether large $`\lvert P\rvert/W`$ forces a single extended large $`\lvert Z\rvert`$ component under additional exterior restrictions beyond the pointwise maximum bound on $`\sup\lvert Z\rvert`$. | `OPEN` |
| `OPEN-348.3` | 348 | `packet_348/OPEN.md` | Whether the local fixed $`S_x`$ sign at a fixed bulk-velocity choice can persist as a long-lived remnant in paired runs with identical global budgets, auditing all boundary surfaces. | `OPEN` |
| `OPEN-348.4` | 348 | `packet_348/OPEN.md` | Whether a tighter geometric $`J`$ bound avoiding the first absolute work moment $`M_c`$ exists for restricted initial data classes excluding distant pairs. | `OPEN` |
| `OPEN-349.1` | 349 | `packet_349/OPEN.md` | Smooth regularity horizon of the mirrored strong pair: whether either mirrored preparation reaches $`t \sim R\log R`$ at large $`R`$ (testing possible local blow-up first in the straight core limit, tracking $`\min D`$, gradient resolution, two-shell momentum traces, and signed edge sources). | `OPEN` |
| `OPEN-349.2` | 349 | `packet_349/OPEN.md` | Improving the connected polar-cap arc diameter lower bound from $`O(R/\log R)`$ to $`O(R)`$ at the same work budget by strengthening the link between work and scale-resolved area distribution. | `OPEN` |
| `OPEN-349.3` | 349 | `packet_349/OPEN.md` | Late-time fate after exhaustion of the local-sign reserve (escape of strong fragments, collision breakup, sign restructuring, or late dispersal) and controlled handoff across successive moving windows. | `OPEN` |
| `OPEN-349.4` | 349 | `packet_349/OPEN.md` | Whether a single continuously tracked region can simultaneously retain both the local spatial sign and signed excess axial charge $`Q_3`$ under free exchange (since the polar-cap work floor does not lower-bound signed $`Q_3`$). | `OPEN` |

---
