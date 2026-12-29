# Study LXXXVI

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. Local notation, section and equation numbers belong to this study. Verify the action and the exterior in each argument. The common starting point is [A–C](../base/CORE.md). References to original tables and computations describe the source edition. A missing line is marked below.

## 1. Action, Field Kinematics, Symbol Conventions, and Verification Architecture

All continuum theorems and numerical controls in this monograph refer strictly to the unmodified, potential-free determinantal $`S^2`$ sigma-model action on four-dimensional Minkowski spacetime $`\mathbb{R}^{1,3}`$ (flat signature $`-+++`$, $`c = 1`$) at its pure root branch $`\alpha = 0`$:

```math
\mathcal{L}_0(N, \partial N) = 1 - \sqrt{D}, \qquad g_{\mu\nu} = \eta_{\mu\nu} + \partial_\mu N \cdot \partial_\nu N, \qquad D = d^2 = -\det(g) = \det(A)\bigl(1 - V^{\mathsf{T}} A^{-1} V\bigr) > 0,
```

where $`N : \mathbb{R}^{1,3} \to S^2 \subset \mathbb{R}^3`$ is a smooth unit-vector field ($`\lvert N\rvert = 1`$), $`L_i = \partial_i N`$ are the spatial derivative columns in an orthonormal basis of $`T_N S^2`$, $`V = N_t`$, $`A = I + L L^{\mathsf{T}}`$, $`M = A - V V^{\mathsf{T}}`$, $`d = \sqrt{D} = \sqrt{\det M} > 0`$, and $`\Lambda = d M^{-1}`$. Every finite tangent vector $`\Pi \in T_N S^2`$ maps smoothly into $`D > 0`$, with exact Legendre relations, Euler–Lagrange equation, and local conservation laws:

```math
\Pi = \Lambda V = \rho A^{-1} V, \qquad \rho = \frac{\det A}{d} = \sqrt{\det A + \Pi^{\mathsf{T}} A \Pi} = d + \Pi \cdot V, \qquad V = \frac{A\Pi}{\rho},
```

```math
g^{\mu\nu}\bigl(N_{\mu\nu} + N\,N_\mu \cdot N_\nu\bigr) = 0, \qquad S_i = -\Pi \cdot L_i, \qquad T_{ij} = (1 - d)\delta_{ij} + (L^{\mathsf{T}}\Lambda L)_{ij},
```

```math
\mathbf{j}^0 = N \times \Pi, \qquad \mathbf{j}_i = -d g^{i\nu} N \times \partial_\nu N = -N \times \Lambda L_i, \qquad q = \mathbf{j}^0_3 = K \cdot \Pi \quad (K = e_3 \times N),
```

satisfying $`\partial_t(\rho - 1) + \partial_i S_i = 0`$, $`\partial_t S_j + \partial_i T_{ij} = 0`$, and $`\partial_t \mathbf{j}^0 + \partial_i \mathbf{j}_i = 0`$. Over the uniform equatorial rotating background ($`0 < a < 1`$, $`s = \sqrt{1 - a^2}`$, $`q_b = a/s`$, $`N_{\mathrm{bg}} = R_3(at)e_1`$, $`\Pi_{\mathrm{bg}} = q_b R_3(at)e_2`$), the rotor-frame excess work density is $`w = \rho - s - aq \ge 0`$ (strictly convex in $`\Pi`$ and quadratic in small deviations from the rotor).

To prevent symbol collisions across Sections 1–6, section-local symbols are explicitly disambiguated:
- **Global:** $`D = d^2 = -\det g > 0`$, $`L_i = \partial_i N`$, $`V = N_t`$, $`A = I + L L^{\mathsf{T}}`$, $`M = A - V V^{\mathsf{T}}`$, $`\Lambda = d M^{-1}`$, $`\Pi`$, $`\rho = 1 + e`$, $`S_i = -\Pi \cdot L_i`$, $`T_{ij}`$, $`\mathbf{j}^0 = N \times \Pi`$, $`\mathbf{j}_i`$, $`K = e_3 \times N`$, $`q = K \cdot \Pi`$, rotor speed $`0 < a < 1`$, $`s = \sqrt{1 - a^2}`$, $`q_b = a/s`$, Hopf invariant $`H`$ (written $`H_{\mathrm{Hopf}}`$ in Section 5 where $`H = \partial_t + u \cdot \nabla`$ denotes the helical generator).
- **Section 2 (Package 322):** momentum norm $`p = \lvert\Pi\rvert > 0`$, orthonormal triad $`(N, T, b)`$ ($`T = \Pi/p`$, $`b = N \times T = \mathbf{j}^0/p`$), Maurer–Cartan 1-forms $`(c, l, m)`$, pullback area forms $`F_u(X, Y) = u \cdot (\partial_X u \times \partial_Y u)`$, regular $`b`$-value $`\beta \neq e_3`$, loop winding $`w_C = (2\pi)^{-1}\oint_C c`$, spacetime Hopf current $`\mathcal{H}^\mu`$, global budgets $`(\mathbf{P}, \mathbf{M}, \mathbf{Q}, W)`$; $`SU(2)`$ spinor entries $`(Z, Y)`$, meridional disc coordinates $`(u, \psi, \phi)`$, profile $`f(u)`$, integers $`m = \pm 1, n \in \mathbb{Z}`$, collar parameters $`(\varepsilon, \delta, k)`$; local locking residual $`B = c_\phi - n(b_3 - 1)`$, angular-rate scalar $`c_t`$, transverse gradient matrix $`G = (\nabla b)[(1 + \lvert c\rvert^2)I - c c^{\mathsf{T}}](\nabla b)^{\mathsf{T}}`$ with eigenvalues $`\lambda_1 \le \lambda_2`$ on $`b^\perp`$, and $`2\lvert n\rvert`$ harmonic amplitude $`A`$.
- **Section 3 (Package 323):** subsonic translation speed $`0 \le v < s`$, co-moving coordinate $`y = x - vt e_z`$, period-space average $`[u] = \int d^3y\,\overline{u}`$, smooth periodic far-longitude extension $`f`$, subtracted budgets $`(Q, J, P, W, E = W + aQ, D = J - v e_z Q)`$, acoustic readings $`M_\pm = (sQ \mp J_z)/(s \mp v)`$; Lorentz factors $`b = 1 - v^2`$, $`\gamma = b^{-1/2}`$, $`\omega = a\gamma`$, $`k = v\omega`$, $`h_0^2 = 1 - \omega^2 = (s^2 - v^2)/b`$, $`\lambda = s^2/h_0^2`$, rest-frame stress $`\tau = I_3 - T'^{\mathrm{sp}}`$, trace form $`G = \frac{1}{2}(\tau_{xx} + \tau_{yy}) + \lambda\tau_{zz} - 2s`$; internal velocity $`U = V + v L_z - aK`$, $`I = [\Pi \cdot U - (a/s)\partial_t\rvert_y f]`$, $`B_* = [U^{\mathsf{T}}\Lambda U]`$, $`Z = [\mathrm{tr}\,\Lambda - a^2 K^{\mathsf{T}}\Lambda K - 2s]`$, $`R = [\rho - K^{\mathsf{T}}\Lambda K]`$, $`G_0 = Z + a^2(2W - R)`$; speed thresholds $`v_*(a)`$, $`v_{A_0}(a)`$, $`v_{\mathrm{lim}}(a) = s(\sqrt{1 + a^4} - a^2)`$; rest-frame quadratic forms $`D_\beta(Y)`$, $`A_\beta`$, $`A_\beta^*`$ ($`\beta \in \{0, 1\}`$); measure-agnostic velocity projection $`u_{\mathrm{fit}} = [F]/[g_z]`$ ($`F = S_z - a j_z`$, $`g_z = L_z^{\mathsf{T}}\Lambda L_z`$) and latitude bound $`H_b = 2s(\sqrt{1 + \omega^2 N_3^2/h_0^2} - 1)`$.
- **Section 4 (Package 324):** equatorial phase $`\phi(t, z)`$, spatial period $`L > 0`$, canonical momentum $`p = \phi_t/d`$, period-integrated budgets $`(\mathcal{E}, P, Q)`$, energy coordinate $`\sigma`$ ($`d\sigma = \rho\,dz - S\,dt`$), inverse graph $`(Z(t, \sigma), \Phi(t, \sigma))`$, right/left characteristic slopes $`(c_\pm, f_\pm)`$ with $`c_\pm^2 + f_\pm^2 = 1`$, return period $`T = \mathcal{E}`$, $`k = 0`$ monodromy $`M_0 = I + N_0`$, transverse wavenumber $`k`$, Gram matrix $`G_{ij} = \int_0^T\!\!\int_0^L (w_i w_j/d)\,dz\,dt`$, exponential growth rate $`\sigma(k)`$, perturbation coordinates $`(\xi, \zeta)`$, fixed-budget scale $`c(\varepsilon)`$; one-way profile $`F(t - z)`$, average slope squared $`c = \overline{F'^2}`$; latitude conformal factor $`h = (1 + c_+ c_- - p_+ p_-)/2`$, $`p_0(\sigma) = V(Z(0, \sigma))`$, antiderivative $`A(\sigma) = \int_0^\sigma p_0`$, Riemann-kernel blocks $`(S, B)`$, and phase angle $`\theta = \arcsin p_0`$.
- **Section 5 (Package 325):** helical velocity $`u = v e_z + \omega e_z \times x`$ ($`\omega \neq 0`$, $`\lvert v\rvert < s`$), generator $`H = \partial_t + u \cdot \nabla`$, reduced functional $`\mathcal{F} = E - a Q_3 - v P_z - \omega J_z`$, high-frequency covector $`\ell = (-u \cdot \xi, \xi)`$, spatial metric $`B_s = I + L^{\mathsf{T}} L`$, shift vector $`\beta = u + a L^{\mathsf{T}} K`$, lapse $`\mathcal{N}^2 = d^2/\det B_s`$, signature scalar $`C = g(H, H) = -1 + v^2 + \omega^2 r^2 + a^2(1 - N_3^2)`$, critical radii $`r_0 = \sqrt{s^2 - v^2}/\lvert\omega\rvert`$ and $`r_1 = \sqrt{1 - v^2}/\lvert\omega\rvert`$; 12-constraint vector $`\mathcal{C} = (\mathbf{P}, \mathbf{Q}, \mathbf{J}, \mathbf{B})`$ ($`\mathbf{B} = \int x(\rho - 1)`$); far-field longitude-charge packet $`(\delta\psi, \delta q)`$ at radius $`R`$ and harmonic $`m`$ with angular-momentum transfer $`j_*`$ and quadratic work $`W_{2,\mathrm{out}}`$; synchronous far-wave frequency $`\Omega = m\omega + vp`$, mass $`\mu \in \{0, a\}`$, radial wavenumber $`\kappa(p)`$, turning radius $`r_m`$, outgoing fluxes $`(\mathcal{W}_{\mathrm{out}}, \mathcal{J}_{\mathrm{out}})`$, distributed source $`S_\mu`$; co-moving residual $`Z_* = V + Lu - aK`$, $`T^+ = L^{\mathsf{T}}\Lambda L + (s - d)I`$, admissible trial velocity $`V_0 = aK - Lu`$, and kinetic gap $`\mathcal{D} = \rho - \Pi \cdot V_0 - d_0`$.

Throughout this monograph, three epistemic tiers are strictly separated:
- **Tier I (Exact Continuum Theorems, Theorems 2.1–5.2):** Every global Hopf identity, charge-direction loop quantization and work bound, collar counterexample, immediate axial-locking breakdown, rigid-transport stress-tensor dipole obstruction, exact cycle-cost identity and acoustic threshold, speed-substitution and velocity-projection bound, energy-coordinate return map, universal transverse phase instability, nonlinear fixed-budget exit, one-way saturation protection, symmetry-preserving latitude instability, helical symbol reversal, twelve-constraint energetic saddle, far-field angular-momentum transfer price, synchronous radiation-shell bound, and co-moving kinetic-gap identity is proved strictly inside unmodified $`\mathcal{L}_0`$ with complete hypotheses, exact signs, and explicit limit orders.
> [Line omitted in this extract.]
- **Tier III (Exclusions, Negative Controls, and `OPEN` Ledger, Section 6 & Table 16):** Every rejected strengthening, scope limitation, negative control (including the $`n = 0`$ zero-Hopf ring, the $`\varepsilon = 0`$ zero-torque collar, the super-rotor $`\lvert V'\rvert = 1.3`$ jet violations of $`D_1^* \ge 0`$, the $`P \neq 0`$ skew counterwave and $`L = 32`$ unit-circle `phase`/`even`/`cosine` sectors, and the $`C < 0`$/$`C = 0`$/$`C > 0`$ helical sign transitions and dark-frequency Bessel-Gaussian zeros), and all `14` open dynamical problems across Packages 322–325 are recorded transparently with verified `packet_322..325/OPEN.md` archive paths inside `PAPER_LXXXVI_PRIMARY_INPUTS.zip`.

---

<a id="p322"></a>
## 2. Momentum-Frame Hopf Circulation, Collar Counterexamples, and Axial-Locking Breakdown (Package 322)

### Tier I — Exact Continuum Results

**Theorem 2.1 (Momentum-Frame Hopf Circulation, Charge-Direction Loop Work Bounds, and Free-Time Frame Transport):**
*Let $`N : \mathbb{R}^{1,3} \to S^2`$ be a smooth solution of the unmodified $`\mathcal{L}_0`$ equation with $`D > 0`$ everywhere, on right-handed $`\mathbb{R}^3`$ (spatial volume form $`dx \wedge dy \wedge dz = r\,dr \wedge d\phi \wedge dz`$), approaching the uniform equatorial rotor ($`0 < a < 1`$, $`s = \sqrt{1 - a^2}`$, $`q_b = a/s`$, $`N = R_3(at)e_1`$, $`\Pi = q_b R_3(at)e_2`$) outside a compact set (or admitting a smooth extension to the one-point compactification with convergent budgets $`\mathbf{P} = \int S`$, $`\mathbf{M} = \int x \times S`$, $`\mathbf{Q} = \int(\mathbf{j}^0 - q_b e_3)`$, $`W = \int(\rho - s - aq)`$ and vanishing boundary terms). Assume $`p = \lvert\Pi\rvert > 0`$ everywhere on the Cauchy slice, and define the orthonormal $`SO(3)`$ frame $`(N, T, b)`$ by $`T = \Pi/p`$ and $`b = N \times T = \mathbf{j}^0/p`$.*

1. *(Global weighted-helicity identity and regular charge-direction loop quantization.) Expanding the frame differential as $`dN = T c + b l`$, $`dT = -N c + b m`$, $`db = -N l - T m`$ yields $`dc = m \wedge l = -F_b`$, $`dm = l \wedge c = -F_N`$, and $`c \wedge dc = m \wedge dm = -c \wedge l \wedge m`$, where $`F_u(X, Y) = u \cdot (\partial_X u \times \partial_Y u)`$. Taking $`A_N = -m`$ ($`dA_N = F_N`$) and using $`c = -S \cdot dx/p`$ on the spatial slice gives the exact identity*

```math
H(N) = H(b) = \frac{1}{16\pi^2}\int \frac{S \cdot \mathrm{curl}\,S}{p^2}\,d^3x,
```

   *where $`\nabla p`$ drops out of the triple product (using the full internal charge vector $`\mathbf{j}^0`$; subtracting $`q_b e_3`$ prior to normalization invalidates the identity). Moreover, for **every** regular value $`\beta \neq e_3`$ of $`b`$, letting $`C`$ range over all connected components of $`b^{-1}(\beta)`$ oriented by $`*F_b`$,*

```math
w_C = \frac{1}{2\pi}\oint_C c \in \mathbb{Z}, \qquad \sum_C w_C = -2 H, \qquad \sum_C \oint_C \frac{S \cdot dx}{p} = 4\pi H.
```

   *In particular, $`H \neq 0`$ forces $`b`$ to be surjective onto $`S^2`$, mandating regions of both strict signs of full $`q = \mathbf{j}^0_3`$ and a $`q = 0`$ surface (without fixing the sign of the excess integral $`Q`$ or of $`M_z`$, while even at $`H = 0`$ distinct components can carry cancelling nonzero $`w_C`$).*
2. *(Loop and weighted-volume work bounds.) Using the spatial identity $`\rho^2 = (1 + p^2)(1 + \lvert c\rvert^2) + \lvert l\rvert^2 + \lvert c \times l\rvert^2`$, minimizing $`\sqrt{1 + p^2}\sqrt{1 + \lvert c\rvert^2} - a p\beta_3`$ over $`p \ge 0`$, and applying the triangle inequality along any regular $`b`$-preimage loop $`C`$ of length $`L`$ at latitude $`\beta_3`$ gives*

```math
\int_C (\rho - s - aq)\,ds \ge \sqrt{\bigl(1 - a^2\max(\beta_3, 0)^2\bigr)L^2 + 4\pi^2 w_C^2} - s L.
```

   *Whenever $`\beta_3 \le 0`$, the right-hand side is bounded below by $`2\pi a\lvert w_C\rvert`$ uniformly in $`L`$; integrating over the southern hemisphere $`\beta_3 \le 0`$ yields the weighted-volume bound $`\int(\rho - s - aq)\lvert *F_b\rvert\,d^3x \ge 8\pi^2 a\lvert H\rvert`$. Conversely, pure spatial rescaling $`(N(x/\lambda), \Pi(x/\lambda))`$ gives $`W = O(\lambda) \to 0`$ as $`\lambda \downarrow 0`$ while preserving $`H`$ and scaling $`\lvert *F_b\rvert = O(\lambda^{-2})`$, $`(Q, M) = O(\lambda^3)`$, $`P = O(\lambda^2)`$.*
3. *(Free-time topological current, loop invariance, and non-conservation of $`p`$.) On spacetime, the closed 3-form $`c \wedge dc / (16\pi^2)`$ defines a divergence-free vector field $`\partial_\mu\mathcal{H}^\mu = 0`$ annihilated by $`(c, l, m)`$, whose ratio $`U = \mathcal{H}^{\mathrm{sp}}/\mathcal{H}^0`$ (where $`\mathcal{H}^0 \neq 0`$, not guaranteed causal) simultaneously transports $`(N, T, b)`$. Along any smoothly tracked regular $`b`$-loop $`C(t)`$ of value $`\beta(t)`$, Stokes' theorem on the swept tube gives*

```math
\frac{d}{dt}\oint_{C(t)} c = 0
```

   *(holding until critical-value crossings or $`p = 0`$ zeros, whereas $`H(N)`$ persists across $`p = 0`$ whenever $`D > 0`$). From $`V = A\Pi/\rho`$, free evolution satisfies $`(\partial_t + (S/\rho)\cdot\nabla)N = \Pi/\rho`$ (excluding $`N`$-advection at velocity $`S/\rho`$ wherever $`p > 0`$), $`S \cdot U = \rho - d`$, $`\sum_i U_i \mathbf{j}_i = \mathbf{j}^0`$, and the contrasting global current projections*

```math
\int \sum_i \frac{\mathcal{H}^i \mathbf{j}_i}{p}\,d^3x = 0, \qquad \int \sum_i \frac{\mathcal{H}^i (b \cdot \mathbf{j}_i)}{p}\,d^3x = H.
```

   *Projecting $`\partial_t(pb) + \partial_i\mathbf{j}_i = 0`$ onto $`b`$ yields the exact momentum-norm exchange law*

```math
\partial_t p + \partial_i(b \cdot \mathbf{j}_i) = -\frac{(1 + \lvert c\rvert^2)\,m \cdot l - (c \cdot l)(m \cdot c)}{\rho},
```

   *whose spatial integral takes either strict sign in the free Cauchy problem: rotating the entire frame of the uniform rotor inside a small ball by a smooth non-constant compact angle $`u`$ around $`(e_1 \mp e_2)/\sqrt{2}`$ at constant $`p = q_b`$ gives $`c = 0`$, $`l = \pm m = du/\sqrt{2}`$, $`H = 0`$, $`S = 0`$, and strictly negative ($`-`$) or positive ($`+`$) integrated right-hand side.*

**Theorem 2.2 (Explicit $`SU(2)`$ Ring Family, Collar Angular-Momentum Independence, and Immediate Breakdown of Local Axial Locking):**
*Work in cylindrical coordinates $`(r, \phi, z)`$ under the setting of Theorem 2.1.*

1. *(Explicit $`SU(2)`$ Hopf-ring family and collar counterexamples.) Define $`(N, T, b)`$ by Pauli-matrix conjugation $`g\sigma_i g^\dagger`$ with $`g = \bigl(\begin{smallmatrix} Z & -\bar{Y} \\ Y & \bar{Z}\end{smallmatrix}\bigr)`$, so $`b_1 + i b_2 = 2\bar{Z}Y`$, $`b_3 = \lvert Z\rvert^2 - \lvert Y\rvert^2`$, and $`c = -2\,\mathrm{Im}(\bar{Z}\,dZ + \bar{Y}\,dY)`$. On a meridional disc $`u e^{i\psi} = r - R + i z`$ ($`u < R_0 < R`$), setting $`Z = \sqrt{1 - f(u)}\,e^{i m\psi}`$, $`Y = \sqrt{f(u)}\,e^{i n\phi}`$ ($`m = \pm 1`$, $`n \in \mathbb{Z}`$, $`f(0) = 1`$, $`f(R_0) = 0`$, smoothly extended outside the disc with $`Y = 0`$ to the uniform rotor and $`p = q_b > 0`$) gives $`F_b = 2\,df \wedge (n\,d\phi - m\,d\psi)`$, meridian degree $`m`$, and*

```math
H = -mn, \qquad M_z = 2n\int p f\,d^3x = n\left[\int(p - q_b)\,d^3x - Q\right]
```

   *(so $`M_z = -nQ`$ at $`p = q_b`$, while $`n \mapsto -n`$ keeps $`q`$ identical pointwise and flips $`H`$, and $`n = 0`$ gives $`H = 0`$ at nonzero meridian degree $`m`$). Inserting a compact smooth azimuthal collar modulation away from the $`z`$-axis,*

```math
p = q_b\bigl(1 + \varepsilon h_1(r, z)\cos k\phi\bigr), \qquad \chi = \delta h_1(r, z)\sin k\phi \qquad \bigl(k \in \mathbb{Z},\ k > \lvert n\rvert + 2,\ 0 < \varepsilon\lVert h_1\rVert_\infty < 1\bigr),
```

   *rotating $`(N, T)`$ in their plane by $`\chi`$ while keeping $`b`$ fixed, preserves $`H`$, $`\mathbf{P}`$, and $`\mathbf{Q}`$ identically while shifting axial angular momentum by*

```math
M_z' = M_{z,0} - \delta\varepsilon k q_b \pi \int r h_1^2\,dr\,dz.
```

   *When placed in an exterior collar ($`b = e_3, l = 0, c_\phi = 0`$), $`\delta \mapsto -\delta`$ leaves total work $`W`$ strictly invariant by $`\phi \mapsto -\phi`$ while reversing the collar shift — realizing both signs of $`M_z'`$ at identical $`(W, \mathbf{P}, \mathbf{Q}, H)`$. Setting $`\varepsilon = 0`$ on the exterior collar leaves $`(W, \mathbf{P}, \mathbf{Q}, \mathbf{M}, H)`$ invariant under $`\delta \mapsto -\delta`$ while reversing the local azimuthal current $`\mathbf{j}_{\hat\phi, 3} = -[(1 + p^2)/(1 + \lvert\nabla(\theta_0 + \chi)\rvert^2)]^{1/2}(\partial_\phi\chi/r)`$. Separately, at the core circle $`b = -e_3`$ (where $`c_\phi = -2n \neq 0`$), a core-centred $`\varepsilon = 0`$ modulation ($`h_1 \neq 0`$ at $`b = -e_3`$) with sufficiently large $`\delta`$ of either sign realizes both strict signs of $`b \cdot \mathbf{j}_i = -[(1 + p^2 + \lvert l\rvert^2)c_i - (c \cdot l)l_i]/\rho`$ at fixed $`(H, \mathbf{P}, \mathbf{Q}, \mathbf{M})`$ (without fixing $`W`$).*
2. *(Immediate free-evolution breakdown of local axial locking.) Let $`c_\phi = c(\partial_\phi)`$ (so $`(x \times S)_3 = -p c_\phi`$) and suppose an initial Cauchy slice satisfies*

```math
b_\phi = n e_3 \times b, \qquad B = c_\phi - n(b_3 - 1) = 0
```

   *(equivalently $`(x \times S)_3 = n(p - q)`$, without requiring constant $`p`$). Then under unmodified free $`\mathcal{L}_0`$ evolution, $`b_t`$ cancels identically at $`t = 0`$ and*

```math
\partial_t B = \partial_\phi c_t, \qquad c_t = \frac{p(1 + \lvert c\rvert^2)}{\sqrt{(1 + p^2)(1 + \lvert c\rvert^2) + N^{\mathsf{T}} G N}}, \qquad G = (\nabla b)\bigl[(1 + \lvert c\rvert^2)I - c c^{\mathsf{T}}\bigr](\nabla b)^{\mathsf{T}},
```

   *(in the rotor frame $`c_t`$ shifts by $`-a b_3`$, which has zero $`\phi`$-derivative). For $`n \neq 0`$ and axisymmetric $`p`$, on every circle $`(r, z)`$ the matrix $`G`$ is constant in the frame rotated back by $`n\phi`$ while $`N`$ rotates through angle $`-n\phi`$ in $`b^\perp`$; hence $`\partial_t B = 0`$ on the circle holds **if and only if** the two eigenvalues $`\lambda_1 \le \lambda_2`$ of $`G\rvert_{b^\perp}`$ are equal. Any strict gap $`\lambda_2 - \lambda_1 > 0`$ generates a $`2\lvert n\rvert`$ azimuthal harmonic in $`1/c_t^2`$ of exact amplitude $`A = (\lambda_2 - \lambda_1)/(2 p^2 (1 + \lvert c\rvert^2)^2)`$ and immediate growth $`\int B(t)^2\,d^3x = t^2\int(\partial_\phi c_t(0))^2\,d^3x + o(t^2)`$ (even though the azimuthal mean of linear in $`t`$ mismatch vanishes). On every compactly cut-off $`n \neq 0`$ ring where $`y = \sqrt{f} \downarrow 0`$ at the outer edge, $`\lvert y'\rvert/y`$ is unbounded on any collar meeting the edge (otherwise $`\log y`$ could not diverge), forcing $`\lambda_2 \ge 4\lvert y'\rvert^2`$ while $`\lambda_1 \le C y^2`$ and excluding persistence of $`B = 0`$ even at first order in time.*

### Tier II — Primary-JSON Verified Numerical Certificates (Package 322)

All numerical controls for Package 322 are verified directly against `packet_322/raw/controls.json` (rotor speed $`a = 1/4`$, $`s = \sqrt{15}/4`$, $`q_b = 1/\sqrt{15}`$, major radius $`R = 3`$, disc radius $`R_0 = 1`$, smooth profile $`\sqrt{f(u)} = \exp[-u^2/(1 - u^2)]`$, Gauss–Legendre radial nodes $`k \in \{48, 96\}`$; external collar at $`r = 4.2`$, $`k_{\mathrm{harm}} = 4`$; local axial-locking test on the analytic $`R = 40`$ Hopf-type slice at $`k \in \{32, 64\}`$ azimuthal nodes).

*Table 1. Fine-grid ($`k = 96`$ Gauss–Legendre radial nodes) topological and angular-momentum quadratures of the $`SU(2)`$ ring family from `packet_322/raw/controls.json` (`disk[8:]`), verifying $`H_N = H_b = -mn`$ (max error $`\le 7.401 \times 10^{-12}`$), pointwise density match $`H_N - H_b`$ ($`\le 6.165 \times 10^{-11}`$), meridian degree $`m`$ (analytic profile error $`\le 9.470 \times 10^{-11}`$), latitude circulation $`\oint c = 4\pi mn`$ at $`u = 0.6`$ ($`\le 3.991 \times 10^{-10}`$), exact ring budget $`M_z = -nQ`$ ($`\le 2.549 \times 10^{-11}`$), and `48`-vs-`96` radial refinement ($`\le 1.717 \times 10^{-11}`$).*

| $`m`$ | $`n`$ | $`H_N`$ | $`H_b`$ | Meridian Deg. | $`Q`$ | $`M_z`$ | $`\oint c/(2\pi)`$ | $`\min D`$ |
|---|---|---|---|---|---|---|---|---|
| `-1` | `0` | `0` | `0` | `-1` | `-8.481100407` | `0` | `0` | `4.688664632` |
| `-1` | `-1` | `-1` | `-1` | `-1` | `-8.481100407` | `-8.481100407` | `2` | `4.688664632` |
| `-1` | `1` | `1` | `1` | `-1` | `-8.481100407` | `8.481100407` | `-2` | `4.688664632` |
| `-1` | `2` | `2` | `2` | `-1` | `-8.481100407` | `16.96220081` | `-4` | `4.688664632` |
| `1` | `0` | `0` | `0` | `1` | `-8.481100407` | `0` | `0` | `4.688664632` |
| `1` | `-1` | `1` | `1` | `1` | `-8.481100407` | `-8.481100407` | `-2` | `4.688664632` |
| `1` | `1` | `-1` | `-1` | `1` | `-8.481100407` | `8.481100407` | `2` | `4.688664632` |
| `1` | `2` | `-2` | `-2` | `1` | `-8.481100407` | `16.96220081` | `4` | `4.688664632` |

*Table 2. Regular charge-direction loop work cost versus the analytical Theorem 2.1(2) lower bound at $`u = 0.6`$, $`m = +1`$, $`k = 96`$ (`packet_322/raw/controls.json`), confirming strict positivity margin across all four azimuthal windings $`n \in \{0, -1, 1, 2\}`$.*

| $`n`$ | $`\beta_3`$ | Loop Length $`L`$ | Loop Work Cost | Lower Bound |
|---|---|---|---|---|
| `0` | `0.3506950653` | `22.26038934` | `187.815104` | `0.6211406508` |
| `-1` | `0.3506950653` | `19.23016083` | `120.5803559` | `4.290523223` |
| `1` | `0.3506950653` | `19.23016083` | `120.5803559` | `4.290523223` |
| `2` | `0.3506950653` | `20.32625986` | `132.6614997` | `12.59356521` |

*Table 3. External-collar angular-momentum independence and exact $`\delta \mapsto -\delta`$ reflection invariance at $`r = 4.2`$, $`k_{\mathrm{harm}} = 4`$ (`packet_322/raw/controls.json`, `collar`): all collar budget identities ($`Q = P_x = P_y = 0`$, $`P_z = 2\pi q_b(2/1.2)`$, $`M_z = -4\pi q_b\delta\varepsilon`$) hold to $`\le 4.441 \times 10^{-16}`$, with exact `0` reflection difference in collar work $`W`$ between $`\delta = -1`$ and $`\delta = +1`$ at both $`k = 48`$ and $`k = 96`$ nodes.*

| $`k`$ | $`\varepsilon`$ | $`\delta`$ | Collar Work $`W`$ | $`P_z`$ | $`M_z`$ |
|---|---|---|---|---|---|
| `48` | `0` | `-1` | `6.849591575` | `2.703852451` | `2.031746428e-16` |
| `48` | `0` | `1` | `6.849591575` | `2.703852451` | `-2.031746428e-16` |
| `48` | `0.5` | `-1` | `6.899649426` | `2.703852451` | `1.62231147` |
| `48` | `0.5` | `1` | `6.899649426` | `2.703852451` | `-1.62231147` |
| `96` | `0` | `-1` | `6.849591588` | `2.703852451` | `-3.307630445e-16` |
| `96` | `0` | `1` | `6.849591588` | `2.703852451` | `3.307630445e-16` |
| `96` | `0.5` | `-1` | `6.899649439` | `2.703852451` | `1.62231147` |
| `96` | `0.5` | `1` | `6.899649439` | `2.703852451` | `-1.62231147` |

*Table 4. Immediate breakdown of local axial locking $`B = c_\phi - n(b_3 - 1) = 0`$ on fine azimuthal rings ($`k = 64`$, `packet_322/raw/controls.json`, `test[8:]`): initial $`\lvert B\rvert \le 6.300 \times 10^{-12}`$, Legendre relation $`\lvert c_t\rho - q_b(1 + \lvert c\rvert^2)\rvert \le 2.776 \times 10^{-16}`$, rotational invariance error $`\le 6.794 \times 10^{-13}`$, $`2\lvert n\rvert`$ harmonic amplitude match $`\le 5.823 \times 10^{-13}`$, spectral tangent-derivative match $`\lvert\partial_\phi c_t - \partial_t B\rvert \le 2.455 \times 10^{-11}`$, and `32`-vs-`64` angular refinement $`\le 2.434 \times 10^{-12}`$. At the core circle $`(r, z_{\mathrm{off}}) = (40, 0)`$ the eigenvalue gap vanishes to machine precision, whereas every off-core ring exhibits a strict gap and $`O(10^{-3})`$ immediate $`\partial_t B`$ mismatch.*

| $`n`$ | $`r`$ | $`z_{\mathrm{off}}`$ | $`\lambda_2 - \lambda_1`$ | $`2\lvert n\rvert`$ Harm. $`A`$ | Pred. $`A`$ | RMS $`\partial_t B`$ | Analytic Max | Sample Max |
|---|---|---|---|---|---|---|---|---|
| `1` | `40` | `0` | `1.297850716e-13` | `1.007781655e-12` | `9.68539287e-13` | `1.530533409e-13` | `1.52077705e-14` | `4.269640197e-13` |
| `1` | `46` | `0` | `0.008167969959` | `0.06077487459` | `0.06077487459` | `0.000660930855` | `0.000934702331` | `0.0009346874824` |
| `1` | `52` | `0` | `0.01058386611` | `0.07875705531` | `0.07875705531` | `0.0008649721506` | `0.001223266374` | `0.001223233303` |
| `1` | `46` | `6` | `0.006024867125` | `0.0446366688` | `0.0446366688` | `0.0004888254102` | `0.0006913055194` | `0.0006906603176` |
| `-1` | `40` | `0` | `1.297850716e-13` | `1.007781655e-12` | `9.68539287e-13` | `1.530533409e-13` | `1.52077705e-14` | `4.269640197e-13` |
| `-1` | `46` | `0` | `0.008167969959` | `0.06077487459` | `0.06077487459` | `0.0006609308549` | `0.000934702331` | `0.0009346874822` |
| `-1` | `52` | `0` | `0.01058386611` | `0.07875705531` | `0.07875705531` | `0.0008649721506` | `0.001223266374` | `0.001223233302` |
| `-1` | `46` | `6` | `0.006024867125` | `0.0446366688` | `0.0446366688` | `0.0004888254101` | `0.0006913055194` | `0.00069066031` |

---

<a id="p323"></a>
## 3. Rigid-Transport Acoustic Dipole Obstructions, Exact Cycle Costs, and Velocity-Projection Bounds (Package 323)

### Tier I — Exact Continuum Results

**Theorem 3.1 (Rest-Frame Stress-Tensor Dipole Obstruction and Exact Cycle-Cost Thresholds):**
*Let $`N(t, x) = R_3(at)m(t, y)`$ ($`y = x - vt e_z`$, $`0 < a < 1`$, $`s = \sqrt{1 - a^2}`$, $`0 \le v < s`$) be a smooth localized solution of unmodified $`\mathcal{L}_0`$ on open $`\mathbb{R}^3`$ whose co-moving profile $`m`$ and canonical momentum $`\Pi`$ are periodic in $`t`$ at fixed $`y`$ (rigid transport: $`m_t\rvert_y = 0`$), with finite bounded work over the period and uniform decay of colour and first derivatives to the uniform rotor at spatial infinity (no axial symmetry or Hopf-charge restriction). Writing $`[u] = \int d^3y\,\overline{u}`$ for the period-averaged spatial integral and choosing a smooth periodic continuation $`f`$ of the small exterior longitude relative to the rotor ($`f_t = \partial_t\rvert_y f - v f_z`$), define the background-subtracted budgets*

```math
Q = \left[q - \frac{a}{s} - \frac{f_t}{s^3}\right], \quad J = \left[j + \frac{\nabla f}{s}\right], \quad P = \left[S + \frac{a}{s}\nabla f\right], \quad W = [\rho - s - aq], \quad E = W + aQ, \quad D = J - v e_z Q,
```

*which obey $`P = v e_z W + a J`$ and $`P_z - v E = a D_z`$ (with $`W > 0`$ for every non-empty state).*

1. *(Exact rest-frame stress trace and strict rigid acoustic dipole.) Under a Lorentz boost along $`z`$ at speed $`v`$ ($`b = 1 - v^2`$, $`\gamma = b^{-1/2}`$, $`\omega = a\gamma`$, $`k = v\omega`$, $`h_0^2 = 1 - \omega^2 = (s^2 - v^2)/b`$, $`\lambda = s^2/h_0^2`$), set $`\tau = I_3 - T'^{\mathrm{sp}} = d I_3 - L'^{\mathsf{T}}\Lambda L'`$ and $`G = \frac{1}{2}(\tau_{xx} + \tau_{yy}) + \lambda\tau_{zz} - 2s`$. Subtracting the linear exterior-phase term $`G_{\mathrm{lin}} = -2s\omega f_{t'}/h_0^2`$ (whose period average at fixed $`y`$ vanishes) gives*

```math
\int \overline{G}\,d^3y = [G - G_{\mathrm{lin}}] = \frac{a s^2 v D_z}{s^2 - v^2}.
```

   *At every point with $`\lvert V'\rvert < 1`$, putting $`B = I_2 - V'V'^{\mathsf{T}}`$, $`h = \sqrt{1 - \lvert V'\rvert^2}`$, and $`u = \sqrt{\det(B + L'_z L'^{\mathsf{T}}_z)}`$, the exact identities $`\det(\tau_{\perp\perp}) = u^2`$ and $`\tau_{zz} \ge h^2/u`$ yield the nonlinear decomposition*

```math
G = \left(\frac{1}{2}\mathrm{tr}\,\tau_{\perp\perp} - u\right) + \lambda\left(\tau_{zz} - \frac{h^2}{u}\right) + \frac{(u - s)^2}{u} + \frac{\lambda}{u}\bigl(\omega^2 - \lvert V'\rvert^2\bigr),
```

   *in which the first three terms are pointwise nonnegative (and strictly positive on any non-constant localized profile). Consequently, for every non-empty rigid transport ($`V' = \omega K`$, so $`\lvert V'\rvert \le \omega`$), $`v = 0`$ is impossible, and every $`0 < v < s`$ rigid solution obeys*

```math
D_z > 0, \qquad M_- - M_+ = \frac{2s D_z}{s^2 - v^2} > 0, \qquad M_\pm = \frac{s Q \mp J_z}{s \mp v},
```

   *ruling out both zero mean phase dipole and equal acoustic-section readings. Conversely, **every** non-empty subsonic relative cycle with $`v D_z \le 0`$ must violate the rotor speed cap at some spacetime point:*

```math
\lvert N_t + v N_z\rvert > a.
```

2. *(Exact integral cycle-cost equations and sign-consistency barriers.) Set $`U = V + v L_z - aK`$ (the rotated $`\partial_t\rvert_y m`$), $`I = [\Pi \cdot U - (a/s)\partial_t\rvert_y f]`$, $`B_* = [U^{\mathsf{T}}\Lambda U] \ge 0`$, $`C = K^{\mathsf{T}}\Lambda K`$, $`Z = [\mathrm{tr}\,\Lambda - a^2 C - 2s] \ge 0`$, and $`R = [\rho - C] > 0`$. Then $`W > I`$, $`B_* \ge v^2 I^2/(W - I)`$, and every smooth subsonic relative cycle obeys the two exact balance equations*

```math
a s^2 Q = a v J_z + a^2(W - R) + b I - B_*, \qquad 2 a v J_z = b W + Z - (2 + b)I + B_*,
```

   *together with $`2I = (s^2 - v^2)W - a v J_z - a s^2 Q + G_0`$ where $`G_0 = Z + a^2(2W - R) > 0`$. Three immediate consequences follow:*
   - *(No uniform negative acoustic sign for rigid transport.)* Whenever $`sQ \le -\lvert J_z\rvert`$, $`2I \ge (s^2 - v^2)W + a(s - v)\lvert J_z\rvert + G_0 > 0`$, excluding rigid solutions ($`I = B_* = 0`$, which always have $`M_- > 0`$).
   - *(Lower speed threshold $`v_*(a)`$ for uniform positive acoustic sign.)* Whenever $`v > 0`$ and $`sQ > J_z`$,*

```math
A W + (s - v)Z + 2v a^2 R + (s + v)B_* < B I, \qquad A = (s - v)b - 2v a^2, \qquad B = (s - v)(2 + b) + 2v b.
```

*Hence rigid transport ($`I = B_* = 0`$) requires $`v > v_*(a)`$, the unique root in $`(0, s)`$ of $`(s - v_*)(1 - v_*^2) = 2 a^2 v_*`$; on $`0 < v \le v_*(a)`$, any rigid solution necessarily carries strictly opposite acoustic signs $`M_+ < 0 < M_-`$. For non-rigid cycles with $`A \ge 0`$, $`I > 0`$ and $`x = I/W \in (0, 1)`$ must satisfy $`(Bx - A)(1 - x) > (s + v)v^2 x^2`$.*
   - *(Exact dipole cancellation cost.)* Whenever $`J_z = vQ`$ ($`v > 0`$),*

```math
A_0 W + (s^2 - v^2)Z + 2v^2 a^2 R + (s^2 + v^2)B_* = B_0 I, \qquad A_0 = (s^2 - v^2)b - 2v^2 a^2, \qquad B_0 = (s^2 - v^2)(2 + b) + 2v^2 b.
```

**Theorem 3.2 (Speed-Substitution Lower Bound, Sharpened Threshold $`v_{\mathrm{lim}}`$, and Measure-Agnostic Velocity-Projection Bounds):**
*Keep the notation of Theorem 3.1.*

1. *(Quadratic rest-frame form and sharpened rigid exclusion up to $`v_{\mathrm{lim}}(a)`$.) For $`\beta \in \{0, 1\}`$ and any tangent vector $`Y \in T_N S^2`$, set $`j'_Y = -Y^{\mathsf{T}}\Lambda L'_z`$, $`q'_Y = Y^{\mathsf{T}}\Lambda V'`$, and*

```math
D_\beta(Y) = \mathrm{tr}\,\tau_{\perp\perp} + (2\lambda - 2 + \beta)\tau_{zz} + 2k j'_Y - \beta\frac{h_0^2}{\omega} q'_Y - 2s.
```

   *Whenever $`V' = \omega Y`$ and $`\lvert Y\rvert \le 1`$, exact spectral completion of the square gives*

```math
D_\beta(Y) \ge 2s\left(\sqrt{\frac{1 - \lvert V'\rvert^2}{h_0^2}} - 1\right) \ge 0.
```

   *Let $`\Sigma'^{\mu\nu}`$ denote the Lorentz-boosted background-subtracted symmetric stress-energy tensor (whose lab-frame components are $`\rho - 1/s - a f_t/s^3`$, $`S + (a/s)\nabla f`$, and $`T^{ij} - (1 - s)\delta_{ij} - (a/s)f_t\delta_{ij}`$), and let $`q_c = q - a/s - f_t/s^3`$, $`j_c = j_z + f_z/s`$, $`j'_c = \gamma(j_c - v q_c)`$, $`q'_c = \gamma(q_c - v j_c)`$. Subtracting the linear exterior-phase term from $`D_\beta(K)`$ gives $`A_\beta = -R_0 - (2\lambda - 2 + \beta)R_2 + C_\beta`$ ($`R_0 = \Sigma'^{xx} + \Sigma'^{yy}`$, $`R_2 = \Sigma'^{zz} + k j'_c`$, $`C_\beta = (2\lambda + \beta)k j'_c - \beta(h_0^2/\omega)q'_c`$) with exact cycle average $`[A_\beta] = \gamma[(2\lambda + \beta)k D_z - \beta(h_0^2/\omega)(Q - v J_z)]`$. For rigid transport ($`A_1 = D_1(K) \ge 0`$), $`Q > 0`$ and $`J_z \le s Q`$ are excluded on the strictly wider band*

```math
0 < v \le v_{\mathrm{lim}}(a) = s\bigl(\sqrt{1 + a^4} - a^2\bigr) \qquad \bigl(v_*(a) < v_{\mathrm{lim}}(a) < s\bigr).
```

   *Substituting the actual field velocity $`Y = V'/\omega = K + U/a`$ without freezing any derivative gives the pointwise and period-averaged identities*

```math
A_\beta^* = A_\beta - \beta\frac{h_0^2}{\omega^2} i - \frac{\gamma b}{a}\left(2k + \beta\frac{v h_0^2}{\omega}\right)(v R_2 + v w - F), \qquad [A_\beta^*] = [A_\beta] - \beta\frac{h_0^2}{\omega^2} I,
```

   *where $`i = \Pi \cdot U - (a/s)\partial_t\rvert_y f`$ is the pointwise density of $`I`$ and $`F = S_z - a j_z`$. Consequently, any subsonic relative cycle with uniform positive acoustic sign on $`0 < v \le v_{\mathrm{lim}}(a)`$ must either satisfy $`\lvert N_t + v N_z\rvert > a`$ somewhere or carry $`I \le (\omega^2/h_0^2)\gamma[(2\lambda + 1)k D_z - (h_0^2/\omega)(Q - v J_z)] < 0`$ (the second alternative being already closed on $`0 < v \le v_*(a)`$).*
2. *(Measure-agnostic velocity projection and two-sided window brackets.) Let $`[\cdot]`$ denote **any** common nonnegative measure (no periodicity or continuity equation required) with $`[g_z] = [L_z^{\mathsf{T}}\Lambda L_z] > 0`$. Since $`L_z^{\mathsf{T}}\Lambda(V - aK) = -F`$ pointwise, the internal-motion quadratic form $`B(u) = [\lvert V - aK + u L_z\rvert_\Lambda^2]`$ attains its unique minimum at*

```math
u_{\mathrm{fit}} = \frac{[F]}{[g_z]}, \qquad B(u) \ge \frac{(u[g_z] - [F])^2}{[g_z]},
```

   *and allowing an arbitrary time-dependent speed $`\lvert u(t)\rvert \le c`$ still obeys $`B \ge \langle(\lvert F_{\mathrm{win}}\rvert - c g_{z,\mathrm{win}})_+^2/g_{z,\mathrm{win}}\rangle_t`$. On an exact full-space cycle, even optimizing over all 3D constant velocity vectors yields $`\mathbf{u}_{\mathrm{fit}} = v e_z / (1 - I/W)`$. Defining the pointwise densities $`z_* = \mathrm{tr}\,\Lambda - a^2 K^{\mathsf{T}}\Lambda K - 2s`$, $`b_* = U^{\mathsf{T}}\Lambda U`$, and $`g_0 = \mathrm{tr}\,\Lambda - s - 1/s - a^3(q - a/s) + a^2 w`$ (of $`Z`$, $`B_*`$, and $`G_0`$, respectively) alongside $`q_c = q - a/s - f_t/s^3`$ and $`j_c = j_z + f_z/s`$, pointwise without periodicity we have $`g_z = b R_2 - i + bw + v F`$, $`z_* + b_* = 2av j_c - bw + (2 + b)i - R_0 - b^2 R_2 + vb(vw - F)`$, $`g_0 = 2i - (s^2 - v^2)w + av j_c + a s^2 q_c - R_0 - b R_2`$, and $`z_* \ge ((s^2 - v^2)/s^2)H_b`$ ($`H_b = 2s(\sqrt{1 + \omega^2 N_3^2/h_0^2} - 1)`$), yielding the two-sided window bracket*

```math
\frac{(v g_{z,\mathrm{win}} - F_{\mathrm{win}})^2}{g_{z,\mathrm{win}}} \le B_{\mathrm{win}}(v) \le (z_* + b_*)_{\mathrm{win}} - \frac{s^2 - v^2}{s^2} H_{b,\mathrm{win}}.
```

### Tier II — Primary-JSON Verified Numerical Certificates (Package 323)

All `160` deterministic rest-frame jets across $`a \in \{0.1, 0.25, 0.6, 0.93\}`$ and $`v/s \in \{0, 0.45, 0.89, 0.98\}`$ in `packet_323/raw/controls.json` (including uniform-rotor, polar, sub-rotor, rigid, and super-rotor $`\lvert V'\rvert = 1.3`$ jets with $`D > 0`$) are verified directly in pure Python stdlib against the exact $`4 \times 4`$ metric and tangent-matrix identities of Theorems 3.1–3.2.

*Table 5. Subsonic acoustic sign-consistency thresholds $`v_*(a)`$, $`v_{A_0}(a)`$, and $`v_{\mathrm{lim}}(a)`$ across four rotor speeds $`a \in \{0.1, 0.25, 0.6, 0.93\}`$, together with the formal scalar-gap test of the two cost equations at $`W = 1`$, $`I = B_* = 0`$, $`Z = R = 10^{-7}`$, $`v_{\mathrm{gap}} = \frac{1}{2}(v_* + \min(v_{\mathrm{lim}}, v_{A_0}))`$, confirming strict ordering $`v_* < v_{\mathrm{lim}} < s`$ and verifying that scalar equations alone leave an open algebraic gap above $`v_*`$ that is further closed up to $`v_{\mathrm{lim}}`$ by $`D_1(K) \ge 0`$ (Theorem 3.2(1)).*

| $`a`$ | $`s`$ | $`v_*`$ | $`v_{A_0}`$ | $`v_{\mathrm{lim}}`$ | $`v_{\mathrm{gap}}`$ | $`Q`$ | $`J_z`$ | $`D_z`$ | $`sQ - J_z`$ |
|---|---|---|---|---|---|---|---|---|---|
| `0.1` | `0.9949874371` | `0.900125046` | `0.9292417786` | `0.9850873109` | `0.9146834123` | `0.9260320872` | `0.8929557105` | `0.0459295211` | `0.0284345826` |
| `0.25` | `0.9682458366` | `0.7519524758` | `0.8223856932` | `0.9096197337` | `0.7871690845` | `1.078111829` | `0.9664122738` | `0.1177559723` | `0.07746501608` |
| `0.6` | `0.8` | `0.425681249` | `0.5590975428` | `0.5622611364` | `0.4923893959` | `1.923896759` | `1.28210313` | `0.3347967673` | `0.257014277` |
| `0.93` | `0.367559519` | `0.133125066` | `0.2189973521` | `0.1680626129` | `0.1505938395` | `10.77306902` | `3.48913156` | `1.866773733` | `0.4706125079` |

*Table 6. Representative rest-frame jet controls (`16` displayed rows from the full `160`-jet primary set in `packet_323/raw/controls.json`, covering rotor background $`i \equiv 0`$, polar static $`i \equiv 1`$, sub-rotor non-rigid $`i \equiv 5`$, and super-rotor $`\lvert V'\rvert = 1.3`$ negative-control jets $`i \equiv 9`$ where $`D_1^*`$ turns negative at small $`a`$ despite $`D > 0`$). Across all `160` jets: metric identity error $`\le 1.954 \times 10^{-14}`$, minor/slack violations $`\le 4.441 \times 10^{-16}`$, stress-split error $`\le 1.422 \times 10^{-14}`$, cost-equation errors $`\le 2.724 \times 10^{-14}`$, reconstruction error $`\le 2.698 \times 10^{-14}`$, boosted-stress error $`\le 1.436 \times 10^{-13}`$, corrected $`A_\beta`$ error $`\le 5.685 \times 10^{-14}`$, speed-substitution error $`\le 1.137 \times 10^{-13}`$, speed lower-bound violation $`\le 6.662 \times 10^{-16}`$, and rigid coincidence error $`\le 1.777 \times 10^{-15}`$.*

| Jet $`i`$ | $`a`$ | $`v`$ | $`\lvert K\rvert`$ | $`\lvert V'\rvert`$ | $`d`$ | $`G`$ | $`D_1(K)`$ | $`D_1^*(V'/\omega)`$ |
|---|---|---|---|---|---|---|---|---|
| `0` | `0.1` | `0` | `1` | `0.1` | `0.9949874371` | `0` | `2.220446049e-16` | `2.220446049e-16` |
| `1` | `0.1` | `0` | `0` | `0` | `2.615597674` | `0.8450051634` | `2.711150164` | `2.711150164` |
| `5` | `0.1` | `0` | `1` | `0.085` | `2.022262912` | `1.218610222` | `2.052536268` | `2.113702315` |
| `9` | `0.1` | `0` | `0.4` | `1.3` | `2.57583509` | `0.3573514575` | `3.02794916` | `-63.86856215` |
| `40` | `0.25` | `0` | `1` | `0.25` | `0.9682458366` | `2.220446049e-16` | `0` | `4.440892099e-16` |
| `41` | `0.25` | `0` | `0` | `0` | `1.732951832` | `0.7975721803` | `2.03915571` | `2.03915571` |
| `45` | `0.25` | `0` | `1` | `0.2125` | `1.884553544` | `0.7128130049` | `1.334119822` | `1.032757012` |
| `49` | `0.25` | `0` | `0.4` | `1.3` | `2.748105702` | `0.4197496311` | `3.036577536` | `-7.849063821` |
| `80` | `0.6` | `0` | `1` | `0.6` | `0.8` | `2.220446049e-16` | `2.220446049e-16` | `4.440892099e-16` |
| `81` | `0.6` | `0` | `0` | `0` | `1.538987744` | `0.9323519903` | `1.970028564` | `1.970028564` |
| `85` | `0.6` | `0` | `1` | `0.51` | `3.647216317` | `1.815161887` | `3.992911877` | `3.26619735` |
| `89` | `0.6` | `0` | `0.4` | `1.3` | `3.587014897` | `0.7523457897` | `3.319865773` | `1.654035` |
| `120` | `0.93` | `0` | `1` | `0.93` | `0.367559519` | `1.110223025e-16` | `1.110223025e-16` | `1.110223025e-16` |
| `121` | `0.93` | `0` | `0` | `0` | `2.156326338` | `2.152157842` | `3.901160413` | `3.901160413` |
| `125` | `0.93` | `0` | `1` | `0.7905` | `0.9868411413` | `0.8354704143` | `1.454575724` | `1.472905126` |
| `129` | `0.93` | `0` | `0.4` | `1.3` | `2.919271696` | `1.454252131` | `3.952557308` | `3.824914527` |

---

<a id="p324"></a>
## 4. Exact Energy-Coordinate Return Map, Neutral-Background Transverse Instability, and One-Way Protection (Package 324)

### Tier I — Exact Continuum Results

**Theorem 4.1 (Exact Energy-Coordinate Return Map, Universal Small $`k`$ Transverse Phase Instability, and Nonlinear Fixed-Budget Exit):**
*Consider a smooth 1+1 equatorial periodic solution $`N = (\cos\phi(t, z), \sin\phi(t, z), 0)`$ of unmodified $`\mathcal{L}_0`$ with spatial period $`L > 0`$, zero phase winding, $`d^2 = 1 + \phi_z^2 - \phi_t^2 > 0`$, canonical momentum $`p = \phi_t/d`$, $`\rho = \sqrt{(1 + p^2)(1 + \phi_z^2)}`$, and period-integrated budgets $`\mathcal{E} = \int_0^L \rho\,dz`$, $`P = -\int_0^L p\phi_z\,dz`$, $`Q = \int_0^L p\,dz = 0`$ (with no small-amplitude assumption).*

1. *(Exact energy-coordinate unfolding and unipotent monodromy with nilpotent part $`N_0`$, $`\mathrm{rank}\,N_0 \le 3`$.) Setting $`\sigma_z = \rho`$, $`\sigma_t = -S = p\phi_z`$ and inverting to $`(Z(t, \sigma), \Phi(t, \sigma))`$ yields orthogonal columns $`(Z_\sigma, \Phi_\sigma) = (1, \phi_z)/\rho`$ and $`(Z_t, \Phi_t) = (S, p)/\rho`$ whose squared norms sum to `1` ($`(1 + \phi_z^2 + S^2 + p^2)/\rho^2 = 1`$), satisfying the exact linear wave equations $`Z_{tt} = Z_{\sigma\sigma}`$ and $`\Phi_{tt} = \Phi_{\sigma\sigma}`$. Hence*

```math
(Z, \Phi) = \frac{1}{2}\bigl(A(\sigma + t) + B(\sigma - t)\bigr), \qquad A' = (c_+, f_+), \qquad B' = (c_-, f_-), \qquad c_\pm^2 + f_\pm^2 = 1,
```

   *with $`\mathcal{E}`$-periodic derivatives of period increments $`(L + P, Q)`$ and $`(L - P, -Q)`$ and smooth-graph condition $`c_+(u) + c_-(w) > 0`$ for all $`(u, w)`$. By compactness, the positive margin persists on all nearby smooth zero-winding equatorial Cauchy data $`X = (\phi, p)`$ (with unconstrained $`Q(X)`$ and $`P(X)`$); returning to physical coordinates gives the exact nonlinear return identity*

```math
\mathrm{Flow}_{\mathcal{E}(X)} X(z) = X\bigl(z - P(X)\bigr) + \bigl(Q(X), 0\bigr).
```

   *Differentiating across nearby zero-winding data at fixed return period $`T = \mathcal{E}`$ (including the inverse shift by $`P`$ when $`P \neq 0`$) gives the exact $`k = 0`$ linearized monodromy on $`H^1_{\mathrm{per}} \times L^2_{\mathrm{per}}`$:*

```math
M_0 = I + N_0, \qquad N_0 = -e\,d\mathcal{E} + r\,dP + h\,dQ, \qquad N_0^2 = 0,
```

   *where $`e = X_t`$, $`r = -X_z`$, $`h = (1, 0)`$ at $`t = 0`$. In particular, zero-phase data $`\phi(0, z) = 0`$, $`\phi_t(0, z) = V(z)`$ ($`\lvert V\rvert \le a < 1`$) obey $`T = \int_0^L (1 - V^2)^{-1/2}\,dz`$ and $`1 - a^2 \le D \le (1 - a^2)^{-1}`$ uniformly in time.*
2. *(Universal small $`k`$ transverse phase instability.) Expanding $`N = (\sqrt{1 - \zeta^2}\cos(\phi + \xi), \sqrt{1 - \zeta^2}\sin(\phi + \xi), \zeta)`$ around the equatorial background decouples the two polarizations in the second-order action:*

```math
\mathcal{L}_2 = -\frac{1}{2d} g^{\mu\nu}\xi_\mu\xi_\nu - \frac{d}{2} g^{\mu\nu}\bigl(\zeta_\mu\zeta_\nu - \phi_\mu\phi_\nu\zeta^2\bigr).
```

   *On a transverse $`\cos(kx)`$ mode, the canonical phase system acquires only the regularity-gaining term $`(\delta p)_t\rvert_{\mathrm{add}} = -k^2 \xi/d`$, making the full infinite-dimensional monodromy $`M(k) = I + E S D + k^2 B(k)`$ — where $`E = (e, r, h)`$, $`D = (d\mathcal{E}, dP, dQ)^{\mathsf{T}}`$, $`S = \mathrm{diag}(-1, 1, 1)`$, and $`DE = 0`$ — operator-norm analytic in $`k^2`$ on $`H^m \times H^{m-1}`$ ($`m \ge 1`$), with $`D B(0) E = -G`$ where $`G_{ij} = \int_0^T\!\!\int_0^L (w_i w_j/d)\,dz\,dt`$ and $`w = (\phi_t, -\phi_z, 1)`$. Reducing the full spectral problem $`(M(k) - (1 + \lvert k\rvert\lambda))Y = 0`$ without truncating longitudinal modes gives $`\det[I + G S/\lambda^2 + O(\lvert k\rvert)] = 0`$, and exact torus averaging yields $`G_{11} = G_{22} = (T^2 - L^2 + P^2)/2`$, $`G_{12} = T P`$, $`G_{13} = T Q = 0`$. Therefore, on **every** nontrivial $`P = Q = 0`$ background, for all sufficiently small $`k \neq 0`$ there exists a simple real Floquet multiplier $`> 1`$ (preserving half-period sign-flip involution when present) with universal laboratory growth rate*

```math
\sigma(k) = \lvert k\rvert\sqrt{\frac{1}{2}\left(1 - \frac{L^2}{\mathcal{E}^2}\right)} + O(k^2).
```

   *When $`P \neq 0`$, $`Q = 0`$, zero winding, and both counterpropagating waves vary ($`L + \lvert P\rvert < T`$), $`G^{1/2} S G^{1/2}`$ retains one negative eigenvalue and exponential growth persists in the co-returning frame; under half-period involution ($`G_{23} = 0`$),*

```math
\frac{\sigma(k)}{\lvert k\rvert} \longrightarrow \frac{\bigl[(T^2 - (L + P)^2)(T^2 - (L - P)^2)\bigr]^{1/4}}{\sqrt{2}\,T}.
```

3. *(Fixed-budget initial preparation and nonlinear orbital exit.) For any non-constant half-period-anti-symmetric zero-phase profile $`V(z)`$, the preparation*

```math
\phi(0, x, z) = \varepsilon V(z)\cos(kx), \qquad p(0, x, z) = c(\varepsilon)\frac{V(z)}{\sqrt{1 - V(z)^2}}
```

   *uniquely determines $`c(\varepsilon) = 1 + O(\varepsilon^2)`$ at exact $`\Delta E = 0`$ with exact $`Q = P_x = P_z = 0`$ and growing-mode spectral projection tending to $`e/2`$ as $`k \to 0`$. Furthermore, on any fixed sufficiently wide torus, constructing an order $`J`$ formal exponential solution $`X_{\mathrm{app}} = X_0(t) + \sum_{j=1}^J \delta^j e^{j\mu t} U_j(t, x, z)`$ on $`t \le 0`$ (resolving arbitrary resonances via finite-order Laurent poles of the compactly perturbed resolvent $`(e^{\nu T} - M(mk))^{-1}`$ with residual $`\le C_J \delta^{J+1}(1 + \lvert t\rvert)^{m_J} e^{(J+1)\mu t}`$), restoring exact $`(\mathcal{E}, \mathbf{P}, \mathbf{Q})`$ at $`t = -nT`$ by the implicit function theorem, and closing quasilinear strictly hyperbolic energy estimates in $`H^{s+1} \times H^s`$ ($`s \ge 5`$) with $`(J + 1)\mu > C`$ yields smooth equatorial initial data arbitrarily close to $`X_0`$ in any fixed high Sobolev norm with **identical** $`(\mathcal{E}, \mathbf{P}, \mathbf{Q})`$ (and half-period symmetry) whose smooth solutions exit a fixed positive $`L^2`$ neighborhood of **all** $`x`$-homogeneous maps in finite time.*

**Theorem 4.2 (One-Way Saturation Protection versus Infinite-Rank Symmetry-Preserving Latitude Instability):**
*Work in the equatorial periodic setting of Theorem 4.1.*

1. *(One-way spectral stability and nonlinear orbital protection.) Every smooth non-constant $`L/2`$-anti-periodic one-way wave $`\phi = F(t - z)`$ has $`d = 1`$, $`Q = 0`$, and mandatory positive momentum $`P_z = \mathcal{E} - L = \int_0^L F'^2\,du > 0`$ per unit transverse area. Both linear polarizations obey the same operator $`-4\partial_u\partial_w - 4F'(u)^2\partial_w^2 + \Delta_\perp`$, which straightens via $`w' = w - \int_0^u(F'^2 - c)\,d\xi`$ ($`c = \overline{F'^2}`$) to constant-coefficient dispersion*

```math
\Omega = \frac{c l \pm \sqrt{l^2 + (1 + c)\lvert k\rvert^2}}{1 + c},
```

   *purely real for all $`(l, k)`$ (zero exponential growth). Nonlinearly on full $`S^2`$, the exact pointwise identity*

```math
\rho^2 - (1 + S_z)^2 = \lvert\Pi + L_z\rvert^2 + \lvert L_\perp\rvert^2 + \det(L L^{\mathsf{T}}) + \lvert S_\perp\rvert^2 \ge 0
```

   *makes $`\int(\rho - 1 - S_z) \ge 0`$ a conserved Lyapunov defect vanishing if and only if $`N_t = -N_z`$, forbidding transverse escape out of the one-way class at fixed background energy and momentum (while leaving only constants at $`P_z = 0`$) and bounding the $`1/(2\rho)`$-weighted integral of the right-hand side by any small positive excess throughout smooth time.*
2. *(Second polarization preserving half-period anti-symmetry.) On a nontrivial ($`p_0 \not\equiv 0`$), even, half-period-anti-symmetric zero-phase background $`p_0(\sigma) = V(Z(0, \sigma))`$ with $`A' = p_0`$, $`A(0) = 0`$, $`p_\pm = p_0(\sigma \pm t)`$, $`c_\pm = \sqrt{1 - p_\pm^2}`$, and $`h = (1 + c_+ c_- - p_+ p_-)/2`$, latitude perturbations satisfy*

```math
\zeta_{tt} - \zeta_{\sigma\sigma} + \bigl(p_+ p_- + k^2 h\bigr)\zeta = 0,
```

   *whose exact $`k = 0`$ Riemann-function monodromy in physical derivatives is $`M(0) = \bigl(\begin{smallmatrix} 1 & S \\ B & 1\end{smallmatrix}\bigr)`$ with integral kernels $`S(\sigma, x) = I_0(A(\sigma) - A(x))`$ and $`B(\sigma, x) = -p_0(\sigma)p_0(x) I_1(A(\sigma) - A(x))/(A(\sigma) - A(x))`$. Restricted to the half-period-preserving odd even-harmonic sector ($`\sigma`$-odd, $`T/2`$-periodic), $`S = 0`$ identically while*

```math
(f, B f) = \frac{1}{\pi}\int_{-1}^1 \sqrt{1 - u^2}\left(\int_0^T f(x) p_0(x)\sinh\bigl(u A(x)\bigr)\,dx\right)^2 du \ge 0
```

   *has **infinite rank** and the $`k^2`$ Wronskian block $`(g, G f) = \int_0^T\!\!\int_0^T h\,Y_g Y_f\,d\sigma\,dt`$ is strictly positive. Rescaling to $`(\zeta/\lvert k\rvert, \zeta_t)`$ yields $`M_{\mathrm{sc}}(k) = I + \lvert k\rvert\bigl(\begin{smallmatrix} 0 & G \\ B & 0\end{smallmatrix}\bigr) + O(k^2)`$; for any fixed finite subset of positive real eigenvalues $`\nu_j`$ of the self-adjoint operator $`B^{1/2} G B^{1/2}`$ (counting multiplicity), at all sufficiently small $`k \neq 0`$ there exist period $`T`$ Floquet multipliers $`\lambda`$ with $`\lvert\lambda\rvert > 1`$ (not necessarily purely real when $`\nu_j`$ is degenerate) obeying $`\log\lvert\lambda\rvert/\lvert k\rvert \to \sqrt{\nu_j}`$ as $`k \to 0`$ while preserving half-period anti-symmetry. Independently, the phase variable $`\psi = \xi/d`$ obeys the non-degenerate conformal equation $`\psi_{tt} - \psi_{\sigma\sigma} + (k^2 h + 2\theta'(\xi_+)\theta'(\xi_-)/h)\psi = 0`$ ($`\theta = \arcsin p_0`$), confirming the distinct mechanism of the phase channel.*

### Tier II — Primary-JSON Verified Numerical Certificates (Package 324)

All numerical certificates for Package 324 are verified directly against `packet_324/raw/controls.json` (four profiles: `short` $`L = 16, \beta = 2`$, `screen` $`L = 32, \beta = 6`$ with $`V(z) = \frac{1}{4}\tanh(\beta\cos(2\pi z/L))`$, `cos` $`p_0(r) = \frac{1}{4}\cos(2\pi r)`$ at $`T = 12`$, and `skew` $`f_+ = 0.4\cos(2\pi r)`$, $`f_- = -0.21\cos(2\pi r + 0.4) + 0.04\sin(6\pi r)`$ with $`P \neq 0`$), `packet_324/raw/screen.json` (finite-cell $`L = 32`$, $`k = 2\pi/32`$ Floquet monodromy across all four symmetry sectors at $`m \in \{12, 24, 32\}`$ modes using sixth-order symplectic composition), and `packet_324/raw/trace.json` (independent periodic Fourier-collocation RK4 propagation of the mixed latitude probe $`\zeta(0) = \cos(2\pi z/32 + 0.5)`$ at $`n \in \{128, 192\}`$ nodes).

*Table 7. Exact energy-coordinate return parameters, Gram-matrix entries, and universal small $`k`$ phase growth slope across four equatorial counterwave profiles (`packet_324/raw/controls.json`, `pairs`): zero winding error $`\le 1.276 \times 10^{-16}`$, $`\lvert Q\rvert \le 1.683 \times 10^{-14}`$, exact $`P = 0`$ on neutral profiles, period $`L`$ match $`\le 3.290 \times 10^{-11}`$, Gram-matrix identity error $`\le 5.968 \times 10^{-16}`$, formula-vs-Gram slope error $`\le 6.384 \times 10^{-16}`$, and `128`-vs-`256` slope mesh difference $`\le 2.767 \times 10^{-12}`$.*

| Profile | $`n`$ | $`L`$ | $`T`$ | $`P`$ | $`\min D`$ | $`\max D`$ | $`G_{11}/T^2`$ | $`G_{12}/T^2`$ | Formula Slope | Gram Slope |
|---|---|---|---|---|---|---|---|---|---|---|
| `short` | `128` | `16` | `16.33436855` | `0` | `0.9419156766` | `1.061666161` | `0.02026073072` | `-2.168404345e-19` | `0.1423401936` | `0.1423401936` |
| `short` | `256` | `16` | `16.33436855` | `0` | `0.9419156766` | `1.061666161` | `0.02026073072` | `0` | `0.1423401936` | `0.1423401936` |
| `screen` | `128` | `32` | `32.93485915` | `0` | `0.937501536` | `1.066664919` | `0.02798223963` | `0` | `0.1672789276` | `0.1672789276` |
| `screen` | `256` | `32` | `32.93485915` | `0` | `0.937501536` | `1.066664919` | `0.02798223963` | `-5.421010862e-20` | `0.1672789276` | `0.1672789276` |
| `cos` | `128` | `11.81024348` | `12` | `0` | `0.9375` | `1.066666667` | `0.01568801736` | `1.084202172e-19` | `0.1252518158` | `0.1252518158` |
| `cos` | `256` | `11.81024348` | `12` | `0` | `0.9375` | `1.066666667` | `0.01568801736` | `0` | `0.1252518158` | `0.1252518158` |
| `skew` | `128` | `11.68294682` | `12` | `-0.1784003446` | `0.8997841865` | `1.111377611` | `0.02618257026` | `-0.01486669539` | `0.146807547` | `0.146807547` |
| `skew` | `256` | `11.68294682` | `12` | `-0.1784003446` | `0.8997808675` | `1.111381711` | `0.02618257026` | `-0.01486669539` | `0.146807547` | `0.146807547` |

*Table 8. Exact fixed-budget transverse-phase initial preparation of Theorem 4.1(3) at $`\varepsilon = 0.03`$, $`kT = 0.1`$ (`packet_324/raw/controls.json`, `budget`): exact $`\Delta E_{\mathrm{post}} = 0`$, $`\lvert Q\rvert \le 3.192 \times 10^{-16}`$, $`\lvert P_x\rvert \le 6.777 \times 10^{-21}`$, $`\lvert P_z\rvert \le 2.160 \times 10^{-20}`$, and $`\min D > 0.937`$.*

| Profile | $`n`$ | $`T`$ | $`c(\varepsilon)`$ | $`\Delta E_{\mathrm{pre}}`$ | $`\Delta E_{\mathrm{post}}`$ | $`Q`$ | $`P_x`$ | $`P_z`$ | $`\min D`$ |
|---|---|---|---|---|---|---|---|---|---|
| `short` | `64` | `16.33436855` | `0.9999571204` | `2.831336818e-05` | `0` | `-1.0407895e-16` | `6.775973e-21` | `-7.6759069e-21` | `0.9419203684` |
| `short` | `128` | `16.33436855` | `0.9999571204` | `2.831336818e-05` | `0` | `-1.7346491e-16` | `-6.775973e-21` | `3.4384424e-21` | `0.9419203684` |
| `screen` | `64` | `32.934859` | `0.9999759585` | `4.426548511e-05` | `0` | `-3.0530399e-16` | `-6.7761007e-21` | `2.1598821e-20` | `0.9375043533` |
| `screen` | `128` | `32.93485915` | `0.9999759609` | `4.426105294e-05` | `0` | `-3.1918145e-16` | `6.7761007e-21` | `1.0058274e-21` | `0.937504353` |

*Table 9. Small-wavenumber Floquet growth-rate convergence across `phase`, `odd`-latitude, and `even`-latitude sectors (`packet_324/raw/controls.json`, `spec`, `36` spectra total at $`m \in \{8, 14\}`$ modes): symplectic error $`\le 2.025 \times 10^{-13}`$, unit-determinant error $`\le 7.821 \times 10^{-13}`$, reciprocal-eigenvalue error $`\le 2.302 \times 10^{-13}`$, inter-grid slope difference $`\le 4.204 \times 10^{-6}`$, and phase-sector convergence to the analytical Table 7 slope at $`kT = 0.04`$ within $`4.045 \times 10^{-5}`$ (with strictly positive growth also confirmed in the half-period-preserving `even` latitude sector).*

| Profile | Sector | $`kT`$ | $`g_0(8)`$ | $`g_0(14)`$ | $`g/(kT)`$ (`8`) | $`g/(kT)`$ (`14`) | Mesh Diff. |
|---|---|---|---|---|---|---|---|
| `short` | `phase` | `0.1` | `2.829271e-05` | `3.0943454e-06` | `0.1421236571` | `0.1421233767` | `2.8040794e-07` |
| `short` | `phase` | `0.04` | `2.829271e-05` | `3.0943454e-06` | `0.1423072991` | `0.1423055398` | `1.7592682e-06` |
| `short` | `odd` | `0.1` | `6.0101809e-05` | `7.5235426e-06` | `0.264301973` | `0.2643013009` | `6.7211346e-07` |
| `short` | `odd` | `0.04` | `6.0101809e-05` | `7.5235426e-06` | `0.2644260529` | `0.2644218489` | `4.203973e-06` |
| `short` | `even` | `0.1` | `1.0447902e-05` | `1.3107783e-06` | `0.02578190788` | `0.02578170672` | `2.0115683e-07` |
| `short` | `even` | `0.04` | `1.0447902e-05` | `1.3107783e-06` | `0.0260284583` | `0.02602717433` | `1.2839679e-06` |
| `cos` | `phase` | `0.1` | `4.1550739e-06` | `5.1890949e-07` | `0.1249988297` | `0.1249988229` | `6.7447481e-09` |
| `cos` | `phase` | `0.04` | `4.1550739e-06` | `5.1890949e-07` | `0.1252114099` | `0.1252113676` | `4.2361795e-08` |
| `cos` | `odd` | `0.1` | `9.6921255e-06` | `1.2122731e-06` | `0.1700428214` | `0.1700427944` | `2.7066669e-08` |
| `cos` | `odd` | `0.04` | `9.6921255e-06` | `1.2122731e-06` | `0.170210707` | `0.1702105373` | `1.6964546e-07` |
| `cos` | `even` | `0.1` | `1.1992585e-06` | `1.5016607e-07` | `0.009195770646` | `0.009195765315` | `5.3311425e-09` |
| `cos` | `even` | `0.04` | `1.1992585e-06` | `1.5016607e-07` | `0.009872218794` | `0.009872176185` | `4.2608852e-08` |

*Table 10. Finite-cell ($`L = 32`$, $`k = 2\pi/32`$, $`kT \approx 6.4668`$) Floquet monodromy classification across all four symmetry sectors (`packet_324/raw/screen.json`, `24` spectra total): at this finite transverse wavenumber, `phase`, `even`, and `cosine` stay on the unit circle while the `odd` latitude sector carries a simple isolated real multiplier $`\lambda \approx 5.734218606`$ (24-vs-32 mode mesh diff $`\le 3.970 \times 10^{-10}`$, spectral projector error $`\le 9.771 \times 10^{-15}`$, eigenvalue match $`\le 8.882 \times 10^{-16}`$, projection amplitude mesh diff $`\le 1.677 \times 10^{-10}`$).*

| Sector | Modes $`m`$ | Steps | $`g_0`$ | $`g`$ | $`\max\lvert\lambda\rvert`$ | Sympl. Err. |
|---|---|---|---|---|---|---|
| `phase` | `12` | `144` | `0.0011171474` | `3.375077995e-14` | `1` | `4.7397947e-14` |
| `phase` | `24` | `288` | `2.77881e-05` | `6.927791674e-14` | `1` | `9.9323535e-14` |
| `phase` | `32` | `384` | `1.0767314e-05` | `1.021405183e-13` | `1` | `2.0233488e-13` |
| `odd` | `12` | `144` | `0.0019309355` | `1.746451593` | `5.734219189` | `4.6414587e-14` |
| `odd` | `24` | `288` | `0.00013351318` | `1.746451492` | `5.734218608` | `1.0471318e-13` |
| `odd` | `32` | `384` | `5.6382004e-05` | `1.746451491` | `5.734218606` | `2.0147327e-13` |
| `even` | `12` | `144` | `0.00035016487` | `2.420286194e-14` | `1` | `4.6930851e-14` |
| `even` | `24` | `288` | `3.7657604e-05` | `6.883382753e-14` | `1` | `8.6134133e-14` |
| `even` | `32` | `384` | `1.5910689e-05` | `1.09023901e-13` | `1` | `1.7584933e-13` |
| `cosine` | `12` | `144` | `2.553513e-14` | `3.397282455e-14` | `1` | `4.6807931e-14` |
| `cosine` | `24` | `288` | `5.3956839e-14` | `6.683542608e-14` | `1` | `1.0317328e-13` |
| `cosine` | `32` | `384` | `8.0158102e-14` | `1.034727859e-13` | `1` | `1.9903204e-13` |

*Table 11. Independent periodic Fourier-collocation RK4 propagation of the mixed latitude probe $`\zeta(0, z) = \cos(2\pi z/32 + 0.5)`$ on the $`L = 32`$ `screen` cell (`packet_324/raw/trace.json`) cross-checked against the exact `odd` + `cosine` Floquet-sector propagation from `packet_324/raw/screen.json` at $`t = T`$ and $`t = 2T`$ (time error $`\le 5.685 \times 10^{-14}`$, baseline norm error $`\le 7.106 \times 10^{-15}`$, two-method agreement within $`6.098 \times 10^{-7}`$, and `128`-vs-`192` collocation mesh difference $`\le 4.895 \times 10^{-7}`$; intermediate time $`t = 20`$ is not a return period, so `Floquet Ref.` applies at $`T, 2T`$ only).*

| Nodes $`n`$ | $`t`$ | Steps | $`\Delta u`$ | $`\min J`$ | RK4 Gain | Floquet Ref. | Method Diff. |
|---|---|---|---|---|---|---|---|
| `128` | `20` | `467` | `0.001300341145` | `0.9682466298` | `1.392862783` | — | — |
| `128` | `32.93485915` | `302` | `0.001300465845` | `0.9682466298` | `1.59012179` | `1.590121791` | `-9.9552011e-10` |
| `128` | `65.86971831` | `768` | `0.001302083333` | `0.9682466298` | `7.775653711` | `7.775654321` | `-6.0979716e-07` |
| `192` | `20` | `700` | `0.0008675133067` | `0.9682466298` | `1.392862781` | — | — |
| `192` | `32.93485915` | `453` | `0.0008669772303` | `0.9682466298` | `1.590121791` | `1.590121791` | `-1.9405255e-10` |
| `192` | `65.86971831` | `1152` | `0.0008680555556` | `0.9682466298` | `7.775654201` | `7.775654321` | `-1.2034454e-07` |

---

<a id="p325"></a>
## 5. Helical-Carrier Symbol Reversal, Twelve-Constraint Energetic Saddles, and Synchronous Radiation-Shell Bounds (Package 325)

### Tier I — Exact Continuum Results

**Theorem 5.1 (Gradient-Independent Helical Symbol Reversal and Twelve-Constraint Energetic Saddle):**
*Let $`N : \mathbb{R}^{1,3} \to S^2`$ be a smooth localized helical solution of unmodified $`\mathcal{L}_0`$ ($`\alpha = 0`$) on open $`\mathbb{R}^3`$ over the uniform equatorial rotor ($`0 < a < 1`$, $`s = \sqrt{1 - a^2}`$, $`\lvert v\rvert < s`$, finite rotor work, uniform decay $`N \to e_1`$, $`N_t \to a e_2`$, $`L_i \to 0`$ at $`t = 0`$), obeying*

```math
u = v e_z + \omega e_z \times x, \qquad H = \partial_t + u \cdot \nabla, \qquad H N = a K \qquad (\omega \neq 0,\ K = e_3 \times N).
```

1. *(Gradient-independent reduced symbol and critical radii.) Every exact helical solution is stationary on compactly supported variations for $`\mathcal{F} = E - a Q_3 - v P_z - \omega J_z`$ ($`\mathcal{F}_{\mathrm{dens}} = \rho - 1 - \Pi \cdot (aK - Lu)`$). Minimizing strictly over $`\Pi`$ at fixed $`(N, L)`$ yields the reduced density $`\mathcal{F}_{\mathrm{red}} = d(N, L, aK - Lu) - 1`$ (the full second variation equals that of $`\mathcal{F}_{\mathrm{red}}`$ plus a positive quadratic form in the momentum mismatch). For a high-frequency variation with spatial covector $`\xi \neq 0`$, spacetime covector $`\ell = (-u \cdot \xi, \xi)`$ (annihilating $`H`$), and tangent polarization $`Y`$,*

```math
\left.\frac{d^2}{d\epsilon^2}\sqrt{\det\bigl(I + (B + \epsilon Y \ell^{\mathsf{T}})\eta^{-1}(B + \epsilon Y \ell^{\mathsf{T}})^{\mathsf{T}}\bigr)}\right|_0 = (Y^{\mathsf{T}}\Lambda Y)\,g^{-1}(\ell, \ell), \qquad g^{-1}(\ell, \ell) = \xi^{\mathsf{T}} B_s^{-1}\xi - \frac{(\beta^{\mathsf{T}} B_s^{-1}\xi)^2}{\mathcal{N}^2},
```

   *where $`B = dN = (V, L)`$, $`B_s = I + L^{\mathsf{T}} L`$, $`\beta = u + a L^{\mathsf{T}} K`$, and $`\mathcal{N}^2 = \beta^{\mathsf{T}} B_s^{-1}\beta - C = d^2/\det B_s > 0`$. Its signature (positive definite, singly degenerate, or single negative eigenvalue) is determined **exclusively** by the sign of the gradient-independent scalar*

```math
C = g(H, H) = -1 + v^2 + \omega^2 r^2 + a^2(1 - N_3^2)
```

   *(at $`C > 0`$, choosing $`\xi = \beta`$ gives $`g^{-1}(\ell, \ell) = -C(\beta^{\mathsf{T}} B_s^{-1}\beta)/\mathcal{N}^2 < 0`$). Thus no short-wave negative mode occurs inside $`r < r_0 = \sqrt{s^2 - v^2}/\lvert\omega\rvert`$, whereas a negative direction is mandatory for **both** polarizations throughout $`r > r_1 = \sqrt{1 - v^2}/\lvert\omega\rvert`$. The regular locus $`C = 0`$ is characteristic only where $`\nabla C \parallel \beta`$; as $`\lvert z\rvert \to \infty`$ it is a smooth graph in $`r \in [r_0, r_1]`$ that is timelike for $`g`$ and locally crossable in both directions, while any closed azimuthal characteristic loop at fixed $`(t, z)`$ would require $`\omega\oint r^2\,d\varphi = -a\oint (e_3 \times N)\cdot dN`$, forcing colour path length $`\ge 2\pi(s^2 - v^2)/(a\lvert\omega\rvert)`$ for a smooth graph over the full azimuth.*
2. *(Surjectivity of 12 compact-difference constraints and infinite-index energetic saddle.) Let $`\mathcal{C} = (\mathbf{P}, \mathbf{Q}, \mathbf{J}, \mathbf{B})`$ denote the 12 compact-difference increments ($`\mathbf{B} = \int x(\rho - 1)`$ at $`t = 0`$). Whenever $`\partial_\varphi N \not\equiv 0`$ and $`a > 0`$, the differential $`d\mathcal{C}`$ is **surjective** on compactly supported variations: any null covector $`(b, c, h, l)`$ forces $`b = 0`$ by the $`R \to \infty`$ rotor limit $`a e_2`$, then $`c = 0`$ by fixing $`(e_1, (a/s)e_2)`$ at infinity, and excludes every non-zero spatial Euclidean symmetry $`Y = h + l \times x`$ by using **both** components of the Euler–Lagrange equations ($`Y\Pi_t = 0`$, excluding off-axis radial symmetry around a centre $`d`$). Consequently, in any open patch with $`C > 0`$, applying high-frequency variations $`\delta n = \chi(x) Y \cos(\kappa\xi \cdot x)/\kappa`$ ($`\xi = \beta`$) on disjoint sub-supports and restoring exact $`\mathcal{C}`$ via the implicit function theorem on a fixed finite correction ball produces **infinitely many linearly independent compactly supported directions of both signs** of the second variation of $`E`$ (and of $`W = E - a Q_3`$), preserving $`H_{\mathrm{Hopf}}`$ and $`D > 0`$, ruling out local energy minima and yielding exact constant $`(E, \mathbf{P}, \mathbf{Q}, \mathbf{J}, \mathbf{B})`$ deformation paths.*

**Theorem 5.2 (Far-Field Angular-Momentum Transfer Pricing, Synchronous Radiation-Shell Flux Bounds, and Co-Moving Flux/Kinetic-Gap Identities):**
*Keep the setting of Theorem 5.1.*

1. *(Cheap descent versus forced $`\omega`$-price at conserved total energy.) Assume $`\partial_\varphi N \not\equiv 0`$. For any $`\varepsilon > 0`$ and outside any fixed ball, working in far-field longitude-latitude canonical coordinates $`(\psi, q; Z, p)`$ ($`q = \mathbf{q}_3`$, $`(x \times S)_z = -q\partial_\varphi\psi - p\partial_\varphi Z`$) and combining 13 disjoint compactly supported patches on $`\lvert r - R\rvert < 1`$, $`\lvert z\rvert < 1`$ of the form*

```math
f = \frac{\chi(r, z)\cos(m\varphi)}{m}, \qquad \delta\psi = f, \qquad \delta q = -\frac{\mathrm{sgn}\,\omega}{s^2 R}\partial_\varphi f \qquad (m \ge 2)
```

   *to annihilate first variations of $`\mathcal{C}`$ yields exact $`\Delta Q_{3,\mathrm{out}} = 0`$, $`\Delta\mathbf{P}_{\mathrm{out}} = 0`$, quadratic angular-momentum transfer $`j_* = (\mathrm{sgn}\,\omega/(s^2 R))\int(\partial_\varphi f)^2\,d^3x`$ ($`\omega j_* > 0`$), and work price*

```math
\frac{W_{2,\mathrm{out}}}{\lvert j_*\rvert} = \frac{s}{R}\Bigl(1 + O(R^{-1}) + O(R^2/m^2) + o_{R \to \infty}(1)\Bigr)
```

   *(with sharp constant $`s`$ on the exact rotor via $`w_2 = \frac{1}{2}(s^3(\delta q)^2 + s^{-1}\lvert\nabla f\rvert^2) \ge s\lvert\delta q\,\nabla f\rvert`$). Restoring exact $`\mathcal{C}`$ inside the correction ball at $`O(t^2)`$ yields: (a) an energy-lowering curve with exact $`\mathcal{C}`$, $`\omega\Delta J_{z,\mathrm{out}} > 0`$, and $`0 < \Delta W_{\mathrm{out}}/\lvert\Delta J_{z,\mathrm{out}}\rvert < \varepsilon`$; and (b) adding an exterior pure $`q`$ mode of amplitude $`th`$ (which leaves $`\mathbf{P}, \mathbf{J}, Q_3`$ unchanged to all orders), an exact constant $`(E, \mathcal{C})`$ transfer with forced work price*

```math
\Delta W_{\mathrm{out}} = \omega\Delta J_{z,\mathrm{out}} + O(t^4), \qquad \Delta J_{z,\mathrm{out}} = j_* t^2, \qquad \omega j_* > 0.
```

2. *(Synchronous radiation-shell dispersion, mandatory flux ratio, and Fourier–Bessel non-radiating condition.) Linearizing $`1 - d`$ in the rotating frame on the uniform exterior gives $`\mathcal{L}_2 = (\psi_t^2 - s^2\lvert\nabla\psi\rvert^2)/(2s^3) + (Z_t^2 - s^2\lvert\nabla Z\rvert^2 - a^2 Z^2)/(2s)`$. A synchronous harmonic $`e^{im\varphi + ipz - i\Omega t}`$ ($`\Omega = m\omega + vp`$, $`\mu \in \{0, a\}`$) has squared transverse wavenumber and turning radius*

```math
\kappa^2(p) = \frac{m^2\omega^2}{s^2 - v^2} - \frac{\mu^2}{s^2} - \frac{s^2 - v^2}{s^2}\left(p - \frac{m\omega v}{s^2 - v^2}\right)^2, \qquad r_m = \frac{\lvert m\rvert}{\sqrt{m^2\omega^2/(s^2 - v^2) - \mu^2/s^2}}
```

   *(with $`r_m = r_0`$ identically for phase $`\mu = 0`$ at every $`m \neq 0`$, and $`r_m > r_0`$ for latitude $`\mu = a`$). Every outgoing wave with $`\kappa > 0`$ carries time-averaged work, axial momentum, and axial angular momentum in exact ratio $`\Omega : p : m`$ with positive radial Wronskian, prohibiting inter-mode cancellation and enforcing*

```math
1 - \frac{\lvert v\rvert}{s} \le \frac{\omega\mathcal{J}_{\mathrm{out}}}{\mathcal{W}_{\mathrm{out}}} \le 1 + \frac{\lvert v\rvert}{s} \qquad (\mathcal{W}_{\mathrm{out}} > 0)
```

   *(so the $`s/R`$ variational packet cannot itself serve as synchronous radiation). Absence of an $`L^2`$ synchronous radiation tail requires the distributional source $`S_\mu = (\partial_t^2 - s^2\Delta + \mu^2)y`$ ($`y = f, Z`$) to satisfy*

```math
\int r\,dr\,dz\,J_{\lvert m\rvert}\bigl(\kappa(p)r\bigr) e^{-ipz} S_{\mu, m}(r, z) = 0 \qquad (\forall m \neq 0,\ \kappa(p) > 0),
```

   *while any $`L^1`$ interior source part inside $`r \le R < r_m`$ contributes at most $`\lVert S_{\mu,m}^{\mathrm{part}}\rVert_{L^1}\exp[-\lvert m\rvert(\mathrm{arcosh}(1/b) - \sqrt{1 - b^2})]`$ ($`b = R/r_m`$) and isolated dark-frequency zeros can vanish identically without the source vanishing.*
3. *(Exact equation-free co-moving flux identity and nonnegative kinetic gap.) For any smooth field and any trial constants $`(v, \omega)`$, setting $`Z_* = V + Lu - aK`$, $`w = \rho - s - aq`$, $`F = S - aj`$, and $`T^+ = L^{\mathsf{T}}\Lambda L + (s - d)I`$, the pointwise identities*

```math
w - u \cdot S = d - s + \Pi \cdot Z_*, \qquad F - T^+ u - u(w - u \cdot S) = -\bigl(L^{\mathsf{T}}\Lambda + u\Pi^{\mathsf{T}}\bigr) Z_*
```

   *hold without invoking the field equations (and $`\partial_t(w - u \cdot S) + \mathrm{div}(F - T^+ u) = 0`$ on solutions). Wherever $`V_0 = aK - Lu`$ satisfies $`V_0^{\mathsf{T}} A^{-1} V_0 < 1`$ ($`d_0 = \sqrt{\det A}\sqrt{1 - V_0^{\mathsf{T}} A^{-1} V_0}`$), setting $`X = A^{-1/2} V`$, $`Y = A^{-1/2} V_0`$ yields the nonnegative kinetic gap*

```math
\mathcal{D} = w - u \cdot S - (d_0 - s) = \rho - \Pi \cdot V_0 - d_0 = \frac{\rho}{2}\left(\lvert X - Y\rvert^2 + \Bigl(\sqrt{1 - \lvert X\rvert^2} - \sqrt{1 - \lvert Y\rvert^2}\Bigr)^2\right) \ge \frac{\rho}{2} Z_*^{\mathsf{T}} A^{-1} Z_* \ge 0,
```

   *vanishing if and only if $`Z_* = 0`$ (while $`V_0^{\mathsf{T}} A^{-1} V_0 \ge 1`$ excludes exact helical locking at that spatial jet for every finite momentum $`\Pi`$; admissibility of $`V_0`$ is independent of the sign of $`C`$, as verified directly in Table 12).*

### Tier II — Primary-JSON Verified Numerical Certificates (Package 325)

All numerical controls for Package 325 are verified directly against `packet_325/raw/controls.json` (`9` helical jets spanning $`C < 0`$, $`C = 0`$, and $`C > 0`$ across three $`(a, v, N_3, \omega)`$ parameter sets; `8` far-field angular-momentum transfer packet quadratures at $`R \in \{8, 32\}`$, $`n \in \{256, 512\}`$; `48` synchronous radiation-shell dispersion/flux checks; and `6` exact Bessel-Gaussian dark-frequency Simpson quadratures).

*Table 12. Helical-carrier reduced-symbol signature reversal ($`C < 0, C = 0, C > 0`$), finite-difference second-variation verification ($`h = 0.001, 0.0005`$), and co-moving flux norm at deflected velocity $`V + 0.05 Y`$ (`packet_325/raw/controls.json`, `jets`): signature identity error $`\le 4.441 \times 10^{-16}`$, inverse-symbol error $`\le 6.662 \times 10^{-16}`$, FD root error $`\le 2.535 \times 10^{-7}`$, locked ($`Z_* = 0`$) flux residual $`\le 1.145 \times 10^{-16}`$, deflected flux-identity error $`\le 1.145 \times 10^{-16}`$, and kinetic-gap identity error $`\le 2.724 \times 10^{-16}`$.*

| $`a`$ | $`v`$ | $`N_3`$ | $`\omega`$ | $`r`$ | $`D`$ | $`C`$ | Symbol | FD $`0.001`$ | FD $`0.0005`$ | Defl. Flux |
|---|---|---|---|---|---|---|---|---|---|---|
| `0.25` | `0.322` | `0` | `0.227` | `2.011311142` | `1.25520865` | `-0.625362` | `0.2179077902` | `0.2179077803` | `0.217907786` | `0.01743417595` |
| `0.25` | `0.322` | `0` | `0.227` | `4.022622283` | `1.199947842` | `-9.714451465e-17` | `3.075779038e-16` | `-4.440892099e-10` | `-1.776356839e-09` | `0.01877213025` |
| `0.25` | `0.322` | `0` | `0.227` | `5.028277854` | `1.157878328` | `0.4690215` | `-0.712262162` | `-0.7122623042` | `-0.7122621994` | `0.01876182587` |
| `0.6` | `-0.2` | `0.7` | `-0.31` | `1.421186501` | `1.035908349` | `-0.5823` | `0.1891382746` | `0.1891382673` | `0.1891382748` | `0.0153271264` |
| `0.6` | `-0.2` | `0.7` | `-0.31` | `2.842373003` | `1.055291472` | `1.249000903e-16` | `-2.348836794e-16` | `0` | `0` | `0.02104071626` |
| `0.6` | `-0.2` | `0.7` | `-0.31` | `3.552966254` | `1.056194666` | `0.436725` | `-0.7171533875` | `-0.7171536409` | `-0.7171534513` | `0.02563778545` |
| `0.4` | `0.1` | `1` | `0.75` | `0.6633249581` | `1.128198845` | `-0.7425` | `0.1928135906` | `0.192813582` | `0.1928135891` | `0.01041990183` |
| `0.4` | `0.1` | `1` | `0.75` | `1.326649916` | `1.105923881` | `-2.289834988e-16` | `2.219490189e-16` | `0` | `0` | `0.009883564252` |
| `0.4` | `0.1` | `1` | `0.75` | `1.658312395` | `1.088117013` | `0.556875` | `-0.889084894` | `-0.889085086` | `-0.8890849408` | `0.009520688954` |

*Table 13. Far-field longitude-charge angular-momentum transfer packet pricing at $`a = 1/4`$ (`packet_325/raw/controls.json`, `packet`): vanishing exterior $`\mathbf{P}, Q`$ errors $`\le 8.834 \times 10^{-16}`$, `256`-vs-`512` quadrature refinement $`\le 5.552 \times 10^{-17}`$, price refinement $`\le 9.437 \times 10^{-16}`$, strict compliance with $`W_2/\lvert J_2\rvert \ge s/(R + 1)`$, and monotonic approach to the sharp asymptotic price $`s/R`$ as $`(R, \lvert m\rvert)`$ increase.*

| $`R`$ | $`m`$ | $`n`$ | $`W_2`$ | $`J_2`$ | Price $`W_2/\lvert J_2\rvert`$ | Asymp. $`s/R`$ |
|---|---|---|---|---|---|---|
| `8` | `32` | `256` | `0.008571799213` | `0.05935319873` | `0.1444201727` | `0.1210307296` |
| `8` | `32` | `512` | `0.008571799213` | `0.05935319873` | `0.1444201727` | `0.1210307296` |
| `8` | `-128` | `256` | `0.007276397294` | `-0.05935319873` | `0.1225948634` | `0.1210307296` |
| `8` | `-128` | `512` | `0.007276397294` | `-0.05935319873` | `0.1225948634` | `0.1210307296` |
| `32` | `128` | `256` | `0.002141431553` | `0.05935319873` | `0.03607946326` | `0.03025768239` |
| `32` | `128` | `512` | `0.002141431553` | `0.05935319873` | `0.03607946326` | `0.03025768239` |
| `32` | `-512` | `256` | `0.001817581073` | `-0.05935319873` | `0.03062313594` | `0.03025768239` |
| `32` | `-512` | `512` | `0.001817581073` | `-0.05935319873` | `0.03062313594` | `0.03025768239` |

*Table 14. Open-channel centres (`16` displayed rows from the full `48`-channel synchronous shell verification in `packet_325/raw/controls.json`, `shell`, at $`a = 1/4`$): across all `48` channels, free-shell dispersion error $`\le 1.111 \times 10^{-16}`$, synchronous-frequency error $`\le 1.250 \times 10^{-16}`$, turning-radius identity error $`\le 1.111 \times 10^{-16}`$, flux-synchronization error $`\le 1.111 \times 10^{-16}`$, ray-ratio error $`\le 2.221 \times 10^{-16}`$, and strict satisfaction of $`1 - \lvert v\rvert/s \le \omega\mathcal{J}/\mathcal{W} \le 1 + \lvert v\rvert/s`$ (note the closed $`m = \pm 1`$ latitude $`\mu = 0.25`$ channel at $`(v, \omega) = (\pm 0.322, \pm 0.227)`$ versus open $`m = \pm 2, \pm 3`$ channels).*

| $`v`$ | $`\omega`$ | $`\mu`$ | $`m`$ | $`\kappa`$ | $`p`$ | $`\Omega`$ | $`r_m`$ | $`\omega\mathcal{J}/\mathcal{W}`$ |
|---|---|---|---|---|---|---|---|---|
| `0.322` | `0.227` | `0` | `1` | `0.2485940587` | `0.08766202615` | `0.2552271724` | `4.022622283` | `0.8894037333` |
| `0.322` | `0.227` | `0` | `2` | `0.4971881174` | `0.1753240523` | `0.5104543448` | `4.022622283` | `0.8894037333` |
| `0.322` | `0.227` | `0` | `3` | `0.7457821761` | `0.2629860785` | `0.7656815173` | `4.022622283` | `0.8894037333` |
| `0.322` | `0.227` | `0.25` | `2` | `0.4248874644` | `0.1753240523` | `0.5104543448` | `4.707128752` | `0.8894037333` |
| `0.322` | `0.227` | `0.25` | `3` | `0.6996601943` | `0.2629860785` | `0.7656815173` | `4.287795739` | `0.8894037333` |
| `-0.322` | `-0.227` | `0` | `-1` | `0.2485940587` | `-0.08766202615` | `0.2552271724` | `4.022622283` | `0.8894037333` |
| `-0.322` | `-0.227` | `0` | `-2` | `0.4971881174` | `-0.1753240523` | `0.5104543448` | `4.022622283` | `0.8894037333` |
| `-0.322` | `-0.227` | `0` | `-3` | `0.7457821761` | `-0.2629860785` | `0.7656815173` | `4.022622283` | `0.8894037333` |
| `-0.322` | `-0.227` | `0.25` | `-2` | `0.4248874644` | `-0.1753240523` | `0.5104543448` | `4.707128752` | `0.8894037333` |
| `-0.322` | `-0.227` | `0.25` | `-3` | `0.6996601943` | `-0.2629860785` | `0.7656815173` | `4.287795739` | `0.8894037333` |
| `0` | `0.31` | `0` | `1` | `0.3201666233` | `0` | `0.31` | `3.123373666` | `1` |
| `0` | `0.31` | `0` | `2` | `0.6403332466` | `0` | `0.62` | `3.123373666` | `1` |
| `0` | `0.31` | `0` | `3` | `0.9604998699` | `0` | `0.93` | `3.123373666` | `1` |
| `0` | `0.31` | `0.25` | `1` | `0.1893145531` | `0` | `0.31` | `5.282214092` | `1` |
| `0` | `0.31` | `0.25` | `2` | `0.5859692825` | `0` | `0.62` | `3.413148197` | `1` |
| `0` | `0.31` | `0.25` | `3` | `0.9251450337` | `0` | `0.93` | `3.242734805` | `1` |

*Table 15. Exact Bessel-Gaussian non-radiating dark-frequency benchmark (`packet_325/raw/controls.json`, `dark`): normalized spherical-Bessel transform $`\frac{16}{\sqrt{\pi} k^2 e^{-t}}\int_0^{12} x^8 e^{-x^2} j_2(kx)\,dx`$ ($`t = k^2/4`$) evaluated around its two exact roots $`t_0 = \frac{9 \pm 3\sqrt{2}}{2}`$ ($`f \in \{0.99, 1, 1.01\}`$), matching the analytical polynomial $`t^2 - 9t + 63/4`$ to $`\le 7.883 \times 10^{-15}`$ at both `256` and `512` Simpson intervals and demonstrating exact isolated shell-projection cancellation without source vanishing.*

| $`t = k^2/4`$ | Exact $`t^2 - 9t + 63/4`$ | Simpson (`256`) | Simpson (`512`) |
|---|---|---|---|
| `2.331343931` | `0.2030691444` | `0.2030691444` | `0.2030691444` |
| `2.378679656` | `0` | `5.150208359e-16` | `4.786579059e-16` |
| `2.426491118` | `-0.2005609143` | `-0.2005609143` | `-0.2005609143` |
| `6.489556069` | `-0.5416666494` | `-0.5416666494` | `-0.5416666494` |
| `6.621320344` | `0` | `1.775961679e-15` | `-4.266763234e-15` |
| `6.754408882` | `0.5823594093` | `0.5823594093` | `0.5823594093` |

---

## 6. Tier III — Scope Boundaries, Rejected Strengthenings, and Complete `OPEN` Ledger

Every exclusion recorded in `packet_322..325/REJECTED.md` is preserved verbatim in scope:
- **Package 322 boundaries:** A nonzero meridional cross-section degree does not determine $`H`$ without azimuthal assembly (Table 1, $`n = 0`$); $`H \neq 0`$ at $`p > 0`$ mandates both signs of full $`q`$ but leaves the sign of the excess $`Q`$, total $`M_z`$, and local azimuthal current free across Cauchy data (Table 3); global $`H`$ is not a windowed fraction, and loop circulations along all regular $`b`$-preimages cannot be transferred to a single arbitrary $`N`$-fibre; $`p = 0`$ does not imply $`D = 0`$, unweighted helicity of $`S`$ lacks the $`1/p^2`$ normalization, and the level-intersection speed $`U = \mathcal{H}^{\mathrm{sp}}/\mathcal{H}^0`$ has no causal-signal status.
- **Package 323 boundaries:** Rigid transport with zero mean phase dipole is excluded for all $`0 \le v < s`$, uniform negative acoustic sign is excluded for all rigid transport, and uniform positive acoustic sign is excluded for rigid transport up to $`v_{\mathrm{lim}}(a)`$ inclusive — yet none of these establishes existence in the remaining band $`(v_{\mathrm{lim}}, s)`$ nor prohibits single-sign readings in an arbitrarily selected finite detector. Setting subtracted stresses to zero inside a finite moving window is invalid, exact budget equality on two slices does not replace full field return, and the exact open-space step fails for infinite-area layers or at/above the sound speed $`v \ge s`$.
- **Package 324 boundaries:** Smoothness of the periodic cycle ($`D \ge 15/16`$) and small integral drift never test perturbation growth; finite-time growth at $`t = 20`$ or a single large $`kT \approx 6.47`$ value cannot be substituted into the $`k \to 0`$ asymptotic slope, and small $`k = 0`$ splitting on a truncated basis is rejected as proof of instability. The equatorial phase channel is invisible to first-order area-form variations restricted to latitude; one-way saturation carries a mandatory nonzero momentum flux $`P_z > 0`$ that cannot be removed by a frame change; and the package does not determine nonlinear domain saturation, ring interaction forces, breakup timescales, or $`\alpha > 0`$ stability.
- **Package 325 boundaries:** Axisymmetric maps ($`\partial_\varphi N \equiv 0`$) and quiet backgrounds ($`a = 0`$) lie outside Theorem 5.1(2) (where $`\omega`$ is fictitious or the two rotor axes vanish). Crossing $`C = 0`$ changes only the sign of the synchronous spatial symbol without violating $`D > 0`$ or full Cauchy hyperbolicity. An energetic saddle at fixed $`\mathcal{C}`$ does **not** prove spontaneous dynamical decay or radiation, a finite correction ball is not a localized core-only exchange, the variational packet harmonic $`m`$ is unconstrained by dispersion whereas synchronous radiation must satisfy $`\Omega = m\omega + vp`$, and a small constant-velocity residual over a finite interval does not bound lifetime or exclude open higher radiation channels.

*Table 16. Complete `OPEN` problem ledger (`14` open problems across Packages 322–325), each bound directly to its verbatim primary `OPEN.md` record inside `PAPER_LXXXVI_PRIMARY_INPUTS.zip`.*

| ID | Pkg | Status | Primary Archive Path | Open Problem Statement |
|---|---|---|---|---|
| `O322-1` | `322` | `open` | `packet_322/OPEN.md` | Track unaveraged $`B(t)`$, RMS mismatch on test circles, $`p = 0`$ zeros, and moving regular $`b`$-preimage components (singular values, individual windings, relative $`W, Q, M`$ tube fluxes, and $`\beta`$-sensitivity) in refined free evolution to distinguish topological winding persistence from joint budget retention. |
| `O322-2` | `322` | `open` | `packet_322/OPEN.md` | Determine whether an alternative preparation with scalar $`G\rvert_{b^\perp}`$ everywhere (via an open tail or non-axisymmetric $`p`$) can sustain the local axial-locking relation $`B = 0`$ beyond the first instant of free evolution. |
| `O322-3` | `322` | `open` | `packet_322/OPEN.md` | Establish a self-consistent dynamical upper bound on $`\lVert *F_b\rVert_\infty`$ over a time interval (or prove concentration) so that the weighted-volume bound $`\int w\lvert *F_b\rvert \ge 8\pi^2 a\lvert H\rvert`$ controls volume, and decide existence of a stable branch at fixed $`(W, \mathbf{P}, \mathbf{Q}, \mathbf{M})`$. |
| `O322-4` | `322` | `open` | `packet_322/OPEN.md` | Test persistence of loop windings across $`p = 0`$ zeros using a frame continued smoothly from $`N`$ while maintaining the distinction between the topological index of $`N`$ and the observable internal-charge axis $`\mathbf{j}^0`$. |
| `O323-1` | `323` | `open` | `packet_323/OPEN.md` | Decide whether any smooth localized rigid transport with two positive acoustic readings exists inside the remaining subsonic speed window $`v_{\mathrm{lim}}(a) < v < s`$, testing compatibility of saturating $`D_1 \ge 0`$ with transverse gradient compatibility and the latitude equation. |
| `O323-2` | `323` | `open` | `packet_323/OPEN.md` | On extended free-evolution domains with moving masks and varying radius, grid spacing, and boundary distance, record $`B_*`$, $`g_i`$, $`L_i^{\mathsf{T}}\Lambda U`$, $`\max\lvert V + v L_z\rvert/a`$, unsubtracted $`G`$, and phase-tail terms to compare true return velocity against $`[F]/[g_z]`$ and $`v/(1 - I/W)`$, testing for open harmonics and non-axisymmetric stability. |
| `O323-3` | `323` | `open` | `packet_323/OPEN.md` | Determine whether the pointwise speed-cap violation $`\lvert N_t + v N_z\rvert > a`$ forces a strictly positive lower bound on the normalized internal-motion ratio $`B_*/W`$ for all dipole-cancelled or sign-consistent cycles across fixed $`(a, v)`$, including the stationary and near-sonic limits. |
| `O324-1` | `324` | `open` | `packet_324/OPEN.md` | Establish a rigorous truncation-error bound for the $`L = 32`$ finite-cell multiplier and run direct nonlinear finite-amplitude tests at amplitudes $`\varepsilon`$ and $`\varepsilon/2`$ separately for pure-cosine and sine-containing probes up to $`2T`$ (tracking difference norms, background return, budgets, and $`\min D`$ under mesh refinement). |
| `O324-2` | `324` | `open` | `packet_324/OPEN.md` | Determine whether the negative period-versus-energy derivative destabilization persists on genuine periodic counterwave backgrounds whose two characteristics do not stay on a single great circle of $`S^2`$ (where the exact equatorial return identity breaks down). |
| `O324-3` | `324` | `open` | `packet_324/OPEN.md` | For an arbitrary one-way $`S^2`$ curve with a small positive flux-saturation defect $`\int(\rho - 1 - S_z) > 0`$, determine whether the defect controls long-time profile drift or permits gradient concentration on a set of small measure. |
| `O324-4` | `324` | `open` | `packet_324/OPEN.md` | Extend the nonlinear fixed-budget orbital-exit proof from a periodic transverse torus to finite-excess-work perturbations on the open infinite transverse plane $`\mathbb{R}^2`$ (where a continuum band of wavenumbers $`k`$ supports linear growth). |
| `O325-1` | `325` | `open` | `packet_325/OPEN.md` | Measure outgoing synchronous radiation directly in free evolution across multiple receding surfaces (phase lag, azimuthal $`m`$-decomposition, radial Wronskian sign, comparison with the $`1 \pm \lvert v\rvert/s`$ bound, incoming-wave subtraction) while simultaneously tracking the core kinetic gap $`\mathcal{D}`$ and $`\Pi_t`$ from the Euler–Lagrange equations. |
| `O325-2` | `325` | `open` | `packet_325/OPEN.md` | Determine whether any exact non-axisymmetric helical solution simultaneously annihilates all Fourier–Bessel radiation-shell projections ($`S_{\mu, m}`$ at all $`m \neq 0`$, $`\kappa(p) > 0`$) and resists symmetry breaking, and identify whether a dynamical transfer channel couples the core to outer negative-index directions. |
| `O325-3` | `325` | `open` | `packet_325/OPEN.md` | Compute the local Gram matrix of the twelve constraint differentials $`d(\mathbf{P}, \mathbf{Q}, \mathbf{J}, \mathbf{B})`$ on concrete core radii alongside the actual $`C`$ profile to test whether the saddle-restoration ball can be localized inside a prescribed core window. |

---
