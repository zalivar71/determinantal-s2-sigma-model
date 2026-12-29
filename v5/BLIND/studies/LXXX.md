# Study LXXX

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. Local notation, section and equation numbers belong to this study. Verify the action and the exterior in each argument. The common starting point is [A–C](../base/CORE.md). References to original tables and computations describe the source edition. A missing line is marked below.

## 1. Action, Field Kinematics, Symbol Conventions, and Verification Architecture

All dynamical, variational, spectral, and topological results in this monograph refer strictly to the unmodified, potential-free determinantal $`S^2`$ sigma-model action on four-dimensional Minkowski spacetime $`\mathbb{R}^{1,3}`$ (flat signature $`-+++`$, $`c = 1`$) with fixed dimensionless parameter $`\alpha \ge 0`$:

```math
\mathcal{L}_\alpha(N, \partial N) = F_\alpha(1) - F_\alpha(D), \qquad F_\alpha(D) = \frac{\sqrt{D} + \alpha D}{1 + 2\alpha} = l_\alpha\sqrt{D} + \beta D, \qquad l_\alpha = \frac{1}{1 + 2\alpha}, \qquad \beta = \alpha l_\alpha \in \bigl[0, \tfrac{1}{2}\bigr),
```

where $`N : \mathbb{R}^{1,3} \to S^2 \subset \mathbb{R}^3`$ is a smooth unit-vector field ($`\lvert N\rvert = 1`$) and the induced spacetime metric determinant in tangent-plane coordinates is

```math
g_{\mu\nu} = \eta_{\mu\nu} + \partial_\mu N \cdot \partial_\nu N, \qquad C = I + B B^{\mathsf{T}}, \qquad G = I + B^{\mathsf{T}} B, \qquad D = -\det(g) = \det(G)\bigl(1 - U^{\mathsf{T}} C^{-1} U\bigr) > 0,
```

with $`U = N_t`$ and $`B`$ having columns $`N_i = \partial_i N`$ in an orthonormal frame of $`T_N S^2`$. For the pure root branch $`\alpha = 0`$ ($`\mathcal{L}_0 = 1 - \sqrt{D}`$), writing $`J_0 = \det G = \det C`$, the Legendre transform yields

```math
h = \frac{J_0}{\sqrt{D}} = \sqrt{J_0 + \Pi^{\mathsf{T}} C \Pi} = \sqrt{J_0 + \lvert\Pi\rvert^2 + \lvert S\rvert^2}, \qquad \Pi = h C^{-1} U, \qquad U = \frac{C\Pi}{h}, \qquad e = h - 1, \qquad S_i = -\Pi \cdot N_i = -\sqrt{D}\,g^{0i},
```

and spatial stress tensor, Noether $`SO(3)`$ charge density, and spatial current

```math
T_{ij} = \delta_{ij} - \sqrt{D}\,g^{ij} = \delta_{ij} - \frac{(\mathrm{adj}\,G)_{ij}}{h} + \frac{S_i S_j}{h}, \qquad \mathbf{q} = N \times \Pi, \qquad \mathbf{j}_i = N \times \frac{\partial \mathcal{L}_0}{\partial N_i} = -N \times \frac{\partial h}{\partial N_i}\Big\rvert_\Pi,
```

satisfying exact local conservation laws $`\partial_t e + \partial_i S_i = 0`$, $`\partial_t S_j + \partial_i T_{ij} = 0`$, and $`\partial_t \mathbf{q} + \partial_i \mathbf{j}_i = 0`$. On $`D > 0`$, $`\mathcal{L}_\alpha`$ is strictly convex in $`U = N_t`$, and every finite tangent vector $`\Pi \in T_N S^2`$ maps smoothly into $`D > 0`$.

To prevent any symbol collision across Sections 1–6, every section-local quantity carries an explicit disambiguated symbol:
- **Global:** $`\alpha \ge 0`$, $`l_\alpha = (1 + 2\alpha)^{-1}`$, $`\beta = \alpha l_\alpha`$, $`D = -\det g > 0`$, $`B`$ (spatial gradient matrix), $`U = N_t`$, $`\Pi`$ (canonical momentum), $`h = 1 + e`$, $`S = -B^{\mathsf{T}}\Pi`$ (energy flux / momentum density), $`T_{ij}`$ (spatial stress), $`\mathbf{q} = N \times \Pi`$, $`\mathbf{j}_i`$.
- **Section 2 (Package 298, $`d \in \{2, 3\}`$, $`\alpha = 0`$ except radial moment valid for all $`\alpha \ge 0`$):** uniform background rotor $`N_\infty = (\cos at, \sin at, 0)`$ with $`0 < a < 1`$, $`s = \sqrt{1 - a^2}`$, relative energy density $`\rho = h - 1/s`$ (or $`e - e_\infty`$ at $`\alpha > 0`$), reduced work density $`w = h - s - a q_3 \ge 0`$, subtracted stress $`T^* = T - (1 - s)I`$ ($`\alpha = 0`$) or $`(\mathcal{L}_\alpha - \mathcal{L}_{\alpha,\infty})I + K`$ ($`K = 2 D F'_\alpha(D)(I - g^{ij}) \ge 0`$), trace defect $`\mathcal{D} = d s^2 \rho - \mathrm{tr}\,T^*`$ (distinct from determinant $`D`$), singular values $`u \ge v \ge 0`$ of $`B B^{\mathsf{T}}`$, global moments $`M_{\mathrm{rad}} = \frac{1}{2}\int \lvert x\rvert^2 \rho`$, $`V = \int x \cdot S`$, harmonic moment $`L_f = \lvert S^{d-1}\rvert^{-1}\int f(r)\rho`$ ($`f'(r) = r^{1-d}`$), moving-window work supremum $`B_L(t) = \sup_y \int_{\lvert x - y\rvert < L} w\,dx`$, closed hypersurface $`R\Sigma`$ with rescaled coordinates $`T = at, X = a x/s`$, sum of principal curvatures $`H = H_\Sigma(p)/R`$, $`H_x = (a/s)H`$ (distinct from Hopf invariant $`H_{\mathrm{Hopf}}`$), tube Jacobian $`J_z = \prod_i (1 + z\kappa_i/R)`$, normal work center $`m(t, p)`$, and normal momentum per initial area $`I(t, p)`$.
- **Section 3 (Package 299, $`a = 0, \alpha = 0`$, quiet boundary $`N_\infty = \mathbf{e}_3`$ on $`\mathbb{R}^3`$):** area-form dual vector $`\mathcal{B} = (F_{23}, F_{31}, F_{12})`$ ($`F_{ij} = N \cdot (N_i \times N_j)`$), $`A = \lvert B\rvert^2 + \lvert\Pi\rvert^2`$, $`L^2 = \lvert\mathcal{B}\rvert^2 + \lvert S\rvert^2`$, total conserved budgets $`(E, \mathbf{P}, \mathbf{Q}, \mathbf{J}, \mathbf{K})`$, integer Hopf invariant $`H`$ ($`16\pi^2 H = \int A_{\mathrm{pot}} \cdot \mathcal{B}`$), area integral $`M = \int \lvert\mathcal{B}\rvert`$ and supremum $`B_* = \|\mathcal{B}\|_\infty`$, Hopf constant $`C_H = 3/[32\pi^2(2\pi)^{1/3}]`$, compression scale $`\lambda = 1 - \delta \in (0, 1]`$, target energy slope $`b_* \in (\lvert\mathbf{P}\rvert, E]`$, exterior carrier momentum fraction $`\beta_{\mathrm{ext}} \in (0, 1)`$ and axial-charge ratio $`D_L`$, virial remainder $`\mathcal{R} = (2 + A - 2h)/h \ge 0`$.
- **Section 4 (Package 300, $`\alpha = 0`$):** single fixed rotation axis $`\mathbf{a} \in S^2`$, $`W = \mathbf{a} \times N`$, $`q = \mathbf{a} \cdot \mathbf{q}`$, $`j_i = \mathbf{a} \cdot \mathbf{j}_i`$, gradient $`z = \nabla f`$, rotation-stiffness tensor $`K_{\mathrm{rot}} = (M_{\mathrm{rot}} - j j^{\mathsf{T}})/h`$ ($`M_{\mathrm{rot}} = (\lvert W\rvert^2 + q^2 + \lvert c\rvert^2)I - c c^{\mathsf{T}}`$, $`c_i = N \cdot (W \times B_i)`$); periodic equatorial helix parameters $`(k > 0, p \in \mathbb{R})`$, $`h_0 = \sqrt{(1 + p^2)(1 + k^2)}`$, frequency $`a_{\mathrm{hel}} = p(1 + k^2)/h_0`$, $`D_0 = (1 + k^2)/(1 + p^2)`$, homoclinic gap $`d = \sqrt{k^2 - p^2}`$, rate $`\lambda_{\mathrm{hom}} = d/h_0`$, height $`z = \sin f`$, $`m = \cos f`$, branch sign $`\sigma = \pm 1`$, integrated current shift $`\mathcal{I}`$, asymptotic phase shift $`\Delta\psi`$, spacetime area density $`F_{tx} = -k\dot{z}`$.
- **Section 5 (Package 301, $`a = 0, \alpha = 0`$, quiet boundary on $`\mathbb{R}^3`$):** longitudinal unit vector $`l`$ with transverse orthonormal axes $`X, Y`$, transverse area density $`F = N \cdot (B_X \times B_Y)`$, $`C_0 = I + B_X B_X^{\mathsf{T}} + B_Y B_Y^{\mathsf{T}}`$, $`j = \sqrt{\det C_0}`$, longitudinal deficit $`g = [(h - j)^2 - S_l^2]/h \ge 0`$; circular tube of radius $`R`$, length $`L = 2\pi R`$, arc coordinate $`s = R\phi`$, radial weight $`w = r/R`$, transverse degree $`n \neq 0`$, $`M = 4\pi\lvert n\rvert`$, $`\epsilon = \mathrm{sgn}\,n`$, slice integrals $`E = \int w e`$, $`f = \int S_l`$, $`p = \int w^2 S_l`$, $`T_* = \int w T_{ll}`$, total averages $`\bar{E} = \mathcal{E}/L`$, $`\bar{p} = J_z/(RL)`$, slice deficit $`\Delta = \int w[g + 2(j - 1 - \epsilon F)] \ge 0`$; stereographic degree-one map $`W = \lambda/(\xi - c)`$ ($`\xi = x + i y`$), center $`c(s, t) \in \mathbb{R}^2`$, conformal factor $`d = 4\lvert\lambda\rvert^2/(\lvert\xi - c\rvert^2 + \lvert\lambda\rvert^2)^2`$, $`K_c = I + c_s c_s^{\mathsf{T}} - c_t c_t^{\mathsf{T}}`$ with eigenvalues $`k_1, k_2`$.

Throughout this monograph, three epistemic tiers are strictly separated:
- **Tier I (Exact Continuum Theorems, Theorems 2.1–5.2):** Every stress-trace identity, radial/angular moment formula, closed-surface cycle counter-drift law, moving-window decay theorem, barrierless Hopf-core descent construction, exterior compensation lemma, Hopf area-density bound, corrected virial-activity floor, single-axis rotation convexity law, open-space observability theorem, dual helix threshold and full-sphere orbital control, exact homoclinic current transport and quiet-aperture realization, thin-tube energy/determinant saturation law, and degree-one conformal rigidity theorem is stated strictly inside unmodified $`\mathcal{L}_\alpha`$ with complete hypotheses, sign conventions, and explicit limit orders.
> [Line omitted in this extract.]
- **Tier III (Exclusions, Negative Controls, and `OPEN` Ledger, Section 6 & Table 17):** Every rejected hypothesis, corrected intermediate identity (including the Packet 298 signed-flux correction and Packet 299 `CORRECTION.md` kinetic-remainder fix), coordinate/limit caveat, and all `16` open dynamical problems across Packages 298–301 are recorded transparently with verified `packet_298..301/OPEN.md` archive paths inside `PAPER_LXXX_PRIMARY_INPUTS.zip`.

---

<a id="p298"></a>
## 2. Closed-Surface Stress Barriers, Radial/Angular Moments, and Free Cycle Counter-Drift (Package 298)

### Tier I — Exact Continuum Results

**Theorem 2.1 (Exact Spatial-Trace Barrier at $`d s^2 \ge 1`$, Conditional Moving-Window Decay, and General $`\alpha`$ Radial/Angular Moment Identity):**
*Work on open $`\mathbb{R}^d`$ ($`d \in \{2, 3\}`$; for $`d = 2`$, one passive coordinate is translationally invariant and integrals are per unit passive length) around the uniform equatorial rotor $`N_\infty = (\cos a t, \sin a t, 0)`$ with $`0 < a < 1`$ and $`s = \sqrt{1 - a^2}`$, on smooth graphs $`D > 0`$ with finite conserved integrals and vanishing boundary terms at infinity.*

1. *(Exact pointwise trace-defect square completion and sharp threshold at $`\alpha = 0`$.) Let $`u \ge v \ge 0`$ be the eigenvalues of $`B B^{\mathsf{T}}`$ and $`\pi_1, \pi_2`$ the components of $`\Pi`$ in that eigenbasis ($`J_0 = (1 + u)(1 + v)`$, $`\lvert S\rvert^2 = u\pi_1^2 + v\pi_2^2`$). Setting $`\rho = h - 1/s`$, $`T^* = T - (1 - s)I`$, and $`\mathcal{D} = d s^2\rho - \mathrm{tr}\,T^*`$, the exact algebraic identity*

```math
h\mathcal{D} = (d s^2 - 1)\left(h - \frac{1}{s}\right)^2 + \frac{\bigl(h - (1 + u)/s\bigr)^2}{1 + u} + \left(d - \frac{1}{s^2}\right) u + (d - 1)(1 + u)v + \frac{u - v}{1 + u}\pi_2^2
```

   *holds pointwise without any smallness, symmetry, or zero-flux assumption. For $`M_{\mathrm{rad}} = \frac{1}{2}\int \lvert x\rvert^2\rho`$ and $`V = \int x \cdot S`$, exact conservation gives $`M'_{\mathrm{rad}} = V`$ and $`V' = d s^2\mathcal{E} - \int \mathcal{D}`$. Consequently:*
   - *Whenever $`d s^2 \ge 1`$ ($`a^2 \le 2/3`$ in $`d = 3`$, $`a^2 \le 1/2`$ in $`d = 2`$) and $`\mathcal{E} \le 0`$, **no** non-trivial localized smooth history can return $`V`$ to its initial value in finite time (and hence no time-periodic or uniformly drifting localized core with finite first moment of $`\rho`$ and $`\lvert c\rvert < 1`$ can exist at $`\mathcal{E} \le 0`$; even on the boundary $`d s^2 = 1`$, $`\mathcal{D} = 0`$ forces $`\rho \ge 0`$ and thus $`\mathcal{E} = 0 \implies u = v = 0`$ and the pure rotor). Inside $`d s^2 > 1`$, any $`V(t) = o(t)`$ history obeys the quantitative energy payment*

```math
d s^2 \mathcal{E} \ge \left(d - \frac{1}{s^2}\right)\limsup_{t \to \infty}\frac{1}{t}\int_0^t\!\!\int \frac{u}{h}\,dx\,dt'.
```

   - *(Mandatory negative-energy exterior emission.) If an $`\mathcal{E} = 0`$ launch splits additively into a resting isolated periodic core in $`d s^2 \ge 1`$ (with vanishing boundary flux on its collar) and a departing exterior field carrying non-negative reduced work $`W_{\mathrm{out}} \ge 0`$, then the core must carry $`\mathcal{E}_{\mathrm{core}} > 0`$ and the escaping exterior must remove strictly negative relative laboratory energy and axial charge deficit:*

```math
\mathcal{E}_{\mathrm{out}} = -\mathcal{E}_{\mathrm{core}} < 0, \qquad Q_{3,\mathrm{out}} = -\frac{W_{\mathrm{out}} + \mathcal{E}_{\mathrm{core}}}{a} < 0.
```

   - *(Sharpness at $`d s^2 < 1`$.) Whenever $`d s^2 < 1`$, setting $`v = 0`$, $`\pi_2 = 0`$, and $`h = (1 + u)/s`$ on an equatorial phase gradient $`u = \lvert\nabla\phi\rvert^2 > 0`$ yields $`h\mathcal{D} = (d - s^{-2})u(1 + u) < 0`$; compensating $`\int u/s`$ on a disjoint flat $`N`$ region of size $`L`$ with amplitude $`O(L^{-d})`$ constructs smooth compact Cauchy data with exact $`\mathcal{E} = 0`$, $`P = 0`$, and strictly positive $`V'(0) > 0`$ (without establishing a periodic orbit).*
2. *(Conditional decay in arbitrary fixed-radius moving windows.) Fix $`\alpha = 0`$, $`d s^2 > 1`$, $`\mathcal{E} = 0`$, $`W < \infty`$, and a globally smooth solution whose forward spacetime translates are relatively compact in $`C^1_{\mathrm{loc}}`$ with a uniform positive local $`D`$-margin on compacta (for example, uniform bounds on $`D^{-1}`$ and first/second derivatives of $`N`$). Define $`B_L(t) = \sup_{y \in \mathbb{R}^d}\int_{\lvert x - y\rvert < L} w(t, x)\,dx`$. Then:*
   - *If $`V(t)`$ is bounded below, $`B_L(t) \to 0`$ as $`t \to \infty`$ for every fixed $`L > 0`$.*
   - *If $`V(t) = o(t)`$, the time average of $`B_L`$ vanishes and every level set $`\{t : B_L(t) \ge b\}`$ ($`b > 0`$) has zero upper density.*
   - *Conversely, if $`B_L(t) \ge b > 0`$ on a set of positive lower density $`\delta > 0`$, then for all sufficiently late times $`t`$ with $`B_L(t) \ge b`$ the uniform single-time lower bound $`\int_t^{t+1}\!\int (u/h) \ge c(L, b) > 0`$ holds, forcing $`\limsup_{t \to \infty} V(t)/t \le -C_* < 0`$ ($`C_* = (d - s^{-2}) c(L, b)\delta`$), and for compact initial support in $`\lvert x\rvert \le L_0`$, $`\liminf_{t \to \infty}\int \rho_-\,dx \ge C_*`$ ($`\rho_- = \max(0, -\rho)`$). Boundedness of $`V`$ from below is **not** implied by $`\mathcal{E} = 0`$ or $`P = 0`$ alone.*
3. *(All $`\alpha \ge 0`$ radial/angular harmonic moment identity.) For **every** $`\alpha \ge 0`$ and **every** $`0 < a < 1`$, write $`T^* = (\mathcal{L}_\alpha - \mathcal{L}_{\alpha,\infty})I + K`$ with $`K = 2 D F'_\alpha(D)(I - (g^{ij})_{i,j=1}^d) \ge 0`$. Around any fixed origin $`x_*`$ with $`r = \lvert x - x_*\rvert`$, $`\nu = (x - x_*)/r`$, $`f'(r) = r^{1-d}`$ ($`\log r`$ in $`d = 2`$, $`-1/r`$ in $`d = 3`$), and $`L_f = \lvert S^{d-1}\rvert^{-1}\int f\rho`$, $`L'_f = \int_0^\infty \overline{S_\nu}\,dr`$, smooth solutions obey*

```math
L''_f = \frac{\mathrm{tr}\,T^*(t, x_*)}{d} - \int_0^\infty \left[(d - 1)\overline{K_{\nu\nu}} - \overline{\mathrm{tr}_{\mathrm{tan}}\,K}\right]\frac{dr}{r}.
```

   *On any pure radial configuration $`N = N(t, r)`$, $`K`$ is purely normal with $`K_{\nu\nu} = 2 F'_\alpha(D)\lvert N_r\rvert^2(1 - \lvert N_{t,\perp}\rvert^2) > 0`$ ($`N_{t,\perp}`$ denoting the component of $`N_t`$ orthogonal to $`N_r`$ in $`T_N S^2`$) whenever $`N_r \neq 0`$, forcing $`L'_f`$ to decrease strictly inward before signal arrival at $`x_*`$ (and excluding empty-center periodic radial rings). Once tangential variation is permitted, an equatorial spherical-harmonic ring $`\phi = \varepsilon b(r) Y_l(\nu)`$ ($`\overline{Y_l^2} = 1`$) gives*

```math
\lim_{\varepsilon \to 0}\frac{L''_f}{2 F'_\alpha(s^2)\varepsilon^2} = l(l + d - 2)\int \frac{b^2}{r^3}\,dr - (d - 1)\int \frac{(b')^2}{r}\,dr,
```

   *which turns strictly positive at finite even $`l`$ (preserving $`P = 0`$); likewise, central pressure $`\mathrm{tr}\,T^*(t, x_*)/d`$ enters after wave arrival at $`x_*`$.*

**Theorem 2.2 (Free Closed-Surface Cycle Counter-Drift and Opposing Momentum-Displacement Ratio at $`\alpha = 0`$):**
*Fix $`\alpha = 0`$, $`0 < a, k < 1`$, $`s^2 = 1 - a^2`$, $`\omega = \sqrt{1 - k^2}`$, $`P_0 = 2\pi/\omega`$, and a smooth compact oriented embedded hypersurface $`\Sigma \subset \mathbb{R}^d`$ ($`d \in \{2, 3\}`$) without boundary. In rescaled coordinates $`T = a t`$, $`X = a x/s`$ on the inflated surface $`R\Sigma`$ ($`X = R p + z\nu(p)`$, outward normal $`\nu`$, curvature sum $`H = \mathrm{div}_X\nu\rvert_{z=0} = H_\Sigma(p)/R`$, physical curvature sum $`H_x = (a/s)H`$, tube Jacobian $`J_z = \prod_i (1 + z\kappa_i/R)`$), launch the free unmodified $`\mathcal{L}_0`$ Cauchy problem from the flat return slice $`N(0) = \mathbf{e}_1`$, $`N_t(0) = a(0, \cos f, \sin f)`$ with $`f(z) = 4\arctan e^{k z}`$ smoothly cut off to $`0, 2\pi`$ outside $`\lvert z\rvert \le b R`$ (exact $`D = s^2`$, $`\mathcal{E} = P_{\mathrm{space}} = 0`$, work per initial physical area $`4 a/k + O(R^{-2})`$, transverse charge per area $`Q_2 = 2\pi H/k^2 + O(R^{-2})`$ without neutralizing outer fronts). Define the tube-measured normal work center and normal momentum per initial area:*

```math
m(t, p) = \frac{s}{a}\frac{\int z w J_z\,dz}{\int w J_z\,dz}, \qquad I(t, p) = \frac{s}{a}\int (S \cdot \nu) J_z\,dz.
```

*Then for fixed $`(a, k, \Sigma)`$ there exists $`c > 0`$ such that for all sufficiently large $`R`$ and all integer cycles $`1 \le n \le c\log R`$ ($`t_n = n P_0/a`$), the free nonlinear evolution remains smooth inside the tube with $`D \ge s^2/2`$ and satisfies:*

1. *(Opposite-sign free counter-drift.) With the first-order curvature-forced field correction $`-H V`$ ($`\mathsf{L}_0 V = -Z`$, zero initial data) controlled in weighted $`H^{j+1} \times H^j`$ cones ($`j \ge 6`$) to error $`O(R^{-2} e^{C' T}) = O(R^{-3/2})`$,*

```math
m(t_n, p) - m(0, p) = \frac{1}{2} s^2 k^2 H_x t_n^2 + O\bigl(\lvert H_x\rvert t_n\bigr) + O\bigl(R^{-3/2}\bigr), \qquad I(t_n, p) = -4 a k H_x t_n + O\bigl(R^{-3/2}\bigr).
```

   *At every convex point ($`H_\Sigma(p) > 0`$) as $`n \to \infty`$ within $`n \le c\log R`$, the normal momentum points **inward** while the tube-measured work center drifts **outward**; both signs reverse at $`H_\Sigma(p) < 0`$. The independent two-slice observable ratio obeys*

```math
\frac{I(t_n, p)\,t_n}{2\bigl[m(t_n, p) - m(0, p)\bigr]} \longrightarrow -\frac{4 a}{s^2 k}.
```

2. *(Axial-deficit explanation and measure sensitivity.) Tracking the tube moments $`\mathcal{M}_g = \int (s z/a) g J_z (s/a)\,dz`$ for $`g \in \{\rho, w, q_3 - a/s\}`$ gives $`\Delta\mathcal{M}_\rho \sim -2 a k H_x t_n^2`$, $`\Delta\mathcal{M}_w \sim +2 a s^2 k H_x t_n^2`$, and $`\Delta\mathcal{M}_{q_3 - a/s} \sim -2 k(1 + s^2) H_x t_n^2`$ (exact $`w = \rho - a(q_3 - a/s)`$ reconciliation). Even at $`t = 0`$, the initial acceleration $`m_{tt}(0, p) = +s^2 H_x + O(R^{-2})`$ reverses sign to $`-s^2 H_x + O(R^{-2})`$ if the tube Jacobian $`J_z`$ is omitted. These asymptotics hold strictly for small displacements ($`n \le c\log R`$) and do not determine nonlinear evolution at times $`t = O(R)`$.*

### Tier II — Primary-JSON Verified Numerical Certificates (Tables 1–4)

*Table 1. Sharp trace-defect threshold verification $`h\mathcal{D} = 2(d - s^{-2})`$ on the boundary jet $`(u, v, \pi_1, \pi_2) = (1, 0, \sqrt{2/s^2 - 1}, 0)`$ across $`d \in \{2, 3\}`$ and $`s^2 \in \{4/5, 1/d, 1/4\}`$ (`packet_298/raw/controls.json`, key `jets`, all `6` boundary rows out of `24` rotated tangent jets). Across all `24` jets (including $`\alpha \in \{0, 0.04\}`$ for $`K`$), trace/split/sharp relative errors satisfy $`\le 5.025 \times 10^{-15}`$, signed-flux/tensor/metric errors satisfy $`\le 7.315 \times 10^{-16}`$, radial $`D`$ error satisfies $`\le 4.038 \times 10^{-16}`$, $`\min D \ge 0.2499`$, and omitting $`S S^{\mathsf{T}}/h`$ in $`T^*`$ induces a large absolute error up to $`1.48462`$ ($`\ge 1.484`$, last column).*

| $`d`$ | $`s^2`$ | $`h`$ | $`D`$ | $`h\mathcal{D}`$ (num.) | $`2(d - s^{-2})`$ | Rel. Err. | Omitted-Flux Err. |
|---|---|---|---|---|---|---|---|
| `2` | `4/5` | `2.236067977` | `0.8` | `1.5` | `1.5` | `5.32907e-16` | `0.569093` |
| `2` | `1/2` | `2.828427125` | `0.5` | `5.024295868e-15` | `0` | `5.0243e-15` | `0.899815` |
| `2` | `1/4` | `4` | `0.25` | `-4` | `-4` | `7.10543e-16` | `1.48462` |
| `3` | `4/5` | `2.236067977` | `0.8` | `3.5` | `3.5` | `6.90805e-16` | `0.33291` |
| `3` | `1/3` | `3.464101615` | `0.3333333333` | `2.307555224e-15` | `0` | `2.30756e-15` | `0.716308` |
| `3` | `1/4` | `4` | `0.25` | `-2` | `-2` | `5.92119e-16` | `0.868477` |

*Table 2. Spherical-harmonic radial-moment sign reversal of Theorem 2.1(3) on $`b(r) = r\sin^4(\log r)`$ ($`\log r \in [0, \pi]`$) across $`d \in \{2, 3\}`$ and $`l \in \{0, 2, 4\}`$ (`packet_298/raw/controls.json`, key `angular`, all `6` rows; trapezoidal grids $`n = 32, 64`$). Both grids agree with the exact value $`(\pi/128)[35 l(l + d - 2) - 115(d - 1)]`$ within relative error $`\le 2.979 \times 10^{-16}`$, demonstrating strict reversal from negative ($`l = 0`$) to positive ($`l = 2`$ in $`d = 2`$, $`l = 4`$ in $`d = 3`$) via tangential geometry alone.*

| $`d`$ | $`l`$ | Value ($`n = 32`$) | Value ($`n = 64`$) | Exact Value | Rel. Err. |
|---|---|---|---|---|---|
| `2` | `0` | `-2.82252465` | `-2.82252465` | `-2.82252465` | `1.16177e-16` |
| `2` | `2` | `0.6135923152` | `0.6135923152` | `0.6135923152` | `2.06413e-16` |
| `2` | `4` | `10.92194321` | `10.92194321` | `10.92194321` | `1.48999e-16` |
| `3` | `0` | `-5.645049299` | `-5.645049299` | `-5.645049299` | `1.3366e-16` |
| `3` | `2` | `-0.4908738521` | `-0.4908738521` | `-0.4908738521` | `2.97872e-16` |
| `3` | `4` | `11.53553552` | `11.53553552` | `11.53553552` | `1.41706e-16` |

*Table 3. Flat-layer cycle-averaged tangential tension $`4 a k`$, symplectic weight $`I = 4/k`$, outward drift coefficient $`s^2 k^2`$, and negative momentum-to-displacement ratio $`-4 a/(s^2 k)`$ of Theorem 2.2 (`packet_298/raw/controls.json`, key `columns`, all `6` rows across $`(a, k) \in \{(0.6, 0.5), (0.6, 0.8), (0.9, 0.8)\}`$ and trapezoidal grids $`n = 512, 1024`$ with $`n_t = n/8`$ period points). Across all `6` rows, instantaneous tension errors satisfy $`\le 5.043 \times 10^{-16}`$, mean-tension errors $`\le 1.521 \times 10^{-16}`$, symplectic weight $`I`$ errors $`\le 9.869 \times 10^{-17}`$, drift coefficient errors $`\le 7.877 \times 10^{-17}`$, and ratio errors $`\le 2.090 \times 10^{-16}`$.*

| $`a`$ | $`k`$ | $`n`$ | Weight $`I`$ | Mean Tension | Drift $`s^2 k^2`$ | Ratio $`-4 a/(s^2 k)`$ | Max Rel. Err. |
|---|---|---|---|---|---|---|---|
| `0.6` | `0.5` | `512` | `8` | `1.2` | `0.16` | `-7.5` | `1.00929e-16` |
| `0.6` | `0.5` | `1024` | `8` | `1.2` | `0.16` | `-7.5` | `2.08983e-16` |
| `0.6` | `0.8` | `512` | `5` | `1.92` | `0.4096` | `-4.6875` | `1.56163e-16` |
| `0.6` | `0.8` | `1024` | `5` | `1.92` | `0.4096` | `-4.6875` | `1.56163e-16` |
| `0.9` | `0.8` | `512` | `5` | `2.88` | `0.1216` | `-23.68421053` | `1.14456e-16` |
| `0.9` | `0.8` | `1024` | `5` | `2.88` | `0.1216` | `-23.68421053` | `1.14456e-16` |

*Table 4. Initial closed-surface normal-column integrals for circle ($`d = 2`$) and sphere ($`d = 3`$) at scaled radii $`R \in \{80, 160\}`$ on the $`n = 1024`$ grid (`packet_298/raw/controls.json`, key `columns`, all `12` finite $`R`$ rows at $`n = 1024`$). Across all `24` rows ($`n = 512, 1024`$), work per area matches $`(4 a/k)[1 + (d - 2)\pi^2/(12 k^2 R^2)]`$ within $`\le 1.615 \times 10^{-16}`$, transverse charge $`Q_2`$ matches $`2\pi H/k^2`$ within $`\le 9.861 \times 10^{-12}`$, initial rescaled acceleration with tube measure matches $`H/J`$ ($`a_{\mathrm{full}} > 0`$) within $`\le 4.198 \times 10^{-16}`$, and omitting the tube Jacobian reverses sign strictly ($`a_{\mathrm{bare}} < 0`$, verified by independent 601-point midpoint quadrature within $`\le 4.502 \times 10^{-16}`$).*

| $`a`$ | $`k`$ | $`d`$ | $`R`$ | Work / Area | $`Q_2`$ / Area | Accel. $`a_{\mathrm{full}}`$ | Accel. $`a_{\mathrm{bare}}`$ |
|---|---|---|---|---|---|---|---|
| `0.6` | `0.5` | `2` | `80` | `4.8` | `0.3141592654` | `0.0125` | `-0.01251934641` |
| `0.6` | `0.5` | `2` | `160` | `4.8` | `0.1570796327` | `0.00625` | `-0.006252411743` |
| `0.6` | `0.5` | `3` | `80` | `4.802467401` | `0.6283185307` | `0.02498715556` | `-0.02503869283` |
| `0.6` | `0.5` | `3` | `160` | `4.80061685` | `0.3141592654` | `0.01249839383` | `-0.01250482349` |
| `0.6` | `0.8` | `2` | `80` | `3` | `0.122718463` | `0.0125` | `-0.01250754052` |
| `0.6` | `0.8` | `2` | `160` | `3` | `0.06135923151` | `0.00625` | `-0.00625094157` |
| `0.6` | `0.8` | `3` | `80` | `3.000602393` | `0.2454369261` | `0.02499498107` | `-0.02501508105` |
| `0.6` | `0.8` | `3` | `160` | `3.000150598` | `0.122718463` | `0.01249937254` | `-0.01250188314` |
| `0.9` | `0.8` | `2` | `80` | `4.5` | `0.122718463` | `0.0125` | `-0.01250754052` |
| `0.9` | `0.8` | `2` | `160` | `4.5` | `0.06135923151` | `0.00625` | `-0.00625094157` |
| `0.9` | `0.8` | `3` | `80` | `4.500903589` | `0.2454369261` | `0.02499498107` | `-0.02501508105` |
| `0.9` | `0.8` | `3` | `160` | `4.500225897` | `0.122718463` | `0.01249937254` | `-0.01250188314` |

---

<a id="p299"></a>
## 3. Quiet-Boundary Barrierless Hopf-Core Descent vs. Dynamical Retention and Virial Activity (Package 299)

### Tier I — Exact Continuum Results

**Theorem 3.1 (Augmented $`2 \times 4`$ Minor Bounds, Exact Exterior Compensation Lemma, and Barrierless Fixed-Budget Core Descent at $`a = 0, \alpha = 0`$):**
*Work on open $`\mathbb{R}^3`$ at $`\alpha = 0`$ with quiet constant boundary $`N \to \mathbf{e}_3`$, $`B, \Pi \to 0`$ uniformly, finite $`E = \int e`$ and $`\int \lvert x\rvert e`$, and integrable $`\mathbf{q}`$ (or spherical-ball limit for $`\mathbf{Q}`$), carrying all `13` conserved slice budgets $`(E, \mathbf{P}, \mathbf{Q}, \mathbf{J}, \mathbf{K})`$.*

1. *(Augmented $`2 \times 4`$ minor inequalities and coordinated shrinking.) Adjoining the single computed column $`N \times \Pi`$ to $`B`$ produces a $`2 \times 4`$ matrix whose Frobenius norm squared is $`A = \lvert B\rvert^2 + \lvert\Pi\rvert^2`$ and whose sum of squared $`2 \times 2`$ minors is $`L^2 = \lvert\mathcal{B}\rvert^2 + \lvert S\rvert^2`$. Hence $`h^2 = 1 + A + L^2`$, $`A \ge 2 L`$, $`1 + L \le h \le 1 + A/2`$, pointwise $`e \ge \sqrt{\lvert S\rvert^2 + \lvert\mathcal{B}\rvert^2}`$, and globally $`E^2 - \lvert\mathbf{P}\rvert^2 \ge \bigl(\int\lvert\mathcal{B}\rvert\bigr)^2`$ (strictly $`E > \lvert\mathbf{P}\rvert`$ on every smooth map with $`H \neq 0`$). Under coordinated compression $`x = \lambda y`$, $`N_\lambda(x) = N(y)`$, $`\Pi_\lambda(x) = \Pi(y)/\lambda`$ ($`0 < \lambda \le 1`$), the Jacobian-weighted energy density $`g_\lambda = \lambda^3(\sqrt{1 + \lambda^{-2}A + \lambda^{-4}L^2} - 1)`$ obeys*

```math
g'_1 = \frac{3 + 2 A + L^2}{h} - 3 = e + \frac{2 + A - 2 h}{h} \ge e, \qquad \lambda g'_\lambda \ge g_\lambda, \qquad 0 \le g_\lambda \le \lambda e,
```

   *yielding $`E_\lambda \le \lambda E`$, $`\mathbf{P}_\lambda = \lambda\mathbf{P}`$, $`\mathbf{Q}_\lambda = \lambda^2\mathbf{Q}`$, $`\mathbf{J}_\lambda = \lambda^2\mathbf{J}`$, and $`g_\lambda/\lambda \to L`$ as $`\lambda \downarrow 0`$ while preserving $`H`$ by homotopy.*
2. *(Exact disjoint exterior compensation lemma.) Fix any excluded inner ball and any continuous family of target budget increments $`\delta(b, \mathbf{p}, \mathbf{q}, \mathbf{j}, \mathbf{c})`$ ($`0 \le \delta \le \delta_* \le 1`$) with strict causal margin $`b - \lvert\mathbf{p}\rvert \ge \gamma > 0`$ and finite limits at $`\delta = 0`$. Using compactly supported momentum-carrying profiles ($`(1, \beta_{\mathrm{ext}}\mathbf{n}, 0, \mathbf{z} \times \beta_{\mathrm{ext}}\mathbf{n}, \mathbf{z})`$, $`\beta_{\mathrm{ext}} \to 1`$) and axial-charge profiles ($`(1, \mathbf{0}, \pm D_L, \mathbf{0}, \mathbf{z})`$) placed across the six axis sites $`\mathbf{z} = \pm\mathbf{e}_j`$ at large radius $`R`$, augmented by two linear transverse-charge channels ($`u = 0`$) to attain full rank `13`, and forming `M` groups of `14` disjoint copies projected onto the kernel of the exact `13 × 14` tail differential (eliminating linear tail cross-terms identically), contraction mapping in $`C^1`$ ($`O(M^{-1/2}) + o_{R \to \infty; M}(1)`$) realizes all `13` increments **exactly** by a continuous smooth path supported in a single fixed exterior compact set (preserving $`H`$, with $`O(\sqrt{\delta})`$ norm increments and arbitrarily small local amplitude/first derivatives), even when the initial core has non-zero tails or degenerate constraint differential.*
3. *(Barrierless descent path and iso-energetic core stopping.) From **any** smooth $`H = 1`$ state in this class and any $`\lvert\mathbf{P}\rvert < b_* \le E`$ and $`0 < \lambda_* \ll 1`$, there exists a continuous path of smooth Cauchy data ($`0 \le \delta \le 1 - \lambda_*`$, $`\lambda = 1 - \delta`$, compactly supported deformation in one fixed compact set, annular tail cut-off $`\xi(r/A_0)`$ supported inside $`(A_0, 5 A_0)`$ ($`1`$ on $`[2 A_0, 4 A_0]`$, $`0`$ outside $`(A_0, 5 A_0)`$, leaving the initial tail untouched outside $`5 A_0`$ for the exterior compensation lemma) controlled by Hardy's bound $`\int_{r > A_0}\lvert N - \mathbf{e}_3\rvert^2/r\,dy \le C\int_{r > A_0} r\lvert\partial_r N\rvert^2\,dy`$) preserving $`(H, \mathbf{P}, \mathbf{Q}, \mathbf{J}, \mathbf{K})`$ identically with exact total energy*

```math
E_{\mathrm{all}}(\delta) = (1 - \delta)E + \delta b_*.
```

   *At the endpoint $`\delta = 1 - \lambda_*`$, the entire Hopf invariant $`H = 1`$ resides inside a ball of radius $`2 A_0\lambda_*`$ with $`\Pi \equiv 0`$ and energy $`O(\lambda_*)`$, separated from the topologically trivial exterior by an exact vacuum collar $`2\lambda_* A_0 \le \lvert x\rvert \le 4 A_0`$. Consequently,*

```math
\inf_{H=1,\mathbf{P},\mathbf{Q},\mathbf{J},\mathbf{K}} E = \lvert\mathbf{P}\rvert \quad (\text{unattained}), \qquad \left.\frac{d^2 E_{\mathrm{all}}}{d\varepsilon^2}\right|_0 = -2(E - b_*) < 0 \quad (\delta = \varepsilon^2,\; b_* < E),
```

   *excluding even local energy minima under unrestricted compact perturbations (while at $`b_* = E`$ all `13` conserved budgets remain identically constant along the path). This is a path in initial-data space, not a dynamical time trajectory; it does not apply under a fixed bounded variation domain or fixed exterior.*

**Theorem 3.2 (Dynamical Hopf Area-Density Bound, Corrected Virial-Activity Floor, and Immediate Contraction of a Stopped Core at $`a = 0, \alpha = 0`$):**
*Under unmodified $`\mathcal{L}_0`$ dynamics on open $`\mathbb{R}^3`$ ($`a = 0, \alpha = 0`$):*

1. *(Sharp-scaling Hopf area-density lower bound.) Suppose a core is surrounded by a constant-value collar of $`N`$ (extended constantly outside to define a local integer Hopf invariant $`H`$), with interior budgets $`(E_{\mathrm{in}}, \mathbf{P}_{\mathrm{in}})`$, area integral $`M = \int\lvert\mathcal{B}\rvert`$, and finite area-density supremum $`B_* = \|\mathcal{B}\|_\infty`$. Splitting the Biot–Savart kernel of $`16\pi^2 H = \int A_{\mathrm{pot}} \cdot \mathcal{B}`$ at $`R = (M/(2\pi B_*))^{1/3}`$ gives $`\|A_{\mathrm{pot}}\|_\infty \le B_* R + M/(4\pi R^2)`$, $`\lvert H\rvert \le C_H B_*^{2/3} M^{4/3}`$, and therefore*

```math
\sqrt{E_{\mathrm{in}}^2 - \lvert\mathbf{P}_{\mathrm{in}}\rvert^2} \ge M \ge C_H^{-3/4}\frac{\lvert H\rvert^{3/4}}{\sqrt{B_*}}, \qquad C_H = \frac{3}{32\pi^2 (2\pi)^{1/3}},
```

   *together with positive support volume $`\lvert\{\mathcal{B} \neq 0\}\rvert \ge C_H^{-3/4}\lvert H\rvert^{3/4}/B_*^{3/2}`$ and the general area-density lower bound $`B_* \ge C_H^{-3/2}\lvert H\rvert^{3/2}/(E_{\mathrm{in}}^2 - \lvert\mathbf{P}_{\mathrm{in}}\rvert^2)`$. Thus draining the interior energy of a localized $`H \neq 0`$ core requires $`B_* \to \infty`$ (and whenever $`E_{\mathrm{in}} = O(\lambda)`$ — in particular when rescaling a fixed static compact map by $`\lambda \downarrow 0`$, where $`M_\lambda = \lambda M_1`$, $`E_\lambda/\lambda \to M_1`$, and $`B_{*,\lambda} \sim \lambda^{-2}`$ — the $`B_*^{-1/2}`$ scaling of the bound is exact).*
2. *(Corrected virial-activity identity and mandatory internal kinetic activity.) Direct expansion of $`\mathrm{tr}\,T = 3 - (3 + 2\lvert B\rvert^2 + \lvert\mathcal{B}\rvert^2 - \lvert S\rvert^2)/h`$ and $`\Pi \cdot U = (\lvert\Pi\rvert^2 + \lvert S\rvert^2)/h`$ yields the exact pointwise identity (corrected in `packet_299/CORRECTION.md`, removing an erroneous $`\lvert\Pi\rvert^2/h`$ term from an intermediate draft):*

```math
2\Pi \cdot U = e + \mathrm{tr}\,T + \mathcal{R}, \qquad \mathcal{R} = \frac{2 + A - 2 h}{h} \ge 0.
```

   *On any moving window $`\Omega(t)`$ with center $`X(t)`$, velocity $`c = \dot{X}`$, relative coordinate $`y = x - X(t)`$, outward boundary normal speed $`v_b`$, and $`V = \int_\Omega y \cdot S`$,*

```math
2\int_\Omega \Pi \cdot U = E_\Omega + \dot{V} + c \cdot \mathbf{P}_\Omega + \oint_{\partial\Omega} y \cdot (T\nu - v_b S) + \int_\Omega \mathcal{R},
```

   *giving the finite-time stationary-ball gate $`2\langle\int_\Omega \Pi \cdot U\rangle \ge \langle E_\Omega\rangle - 2 R E_*/\tau - \langle\lvert\oint y \cdot T\nu\rvert\rangle`$ ($`\sup E_\Omega \le E_*`$). For any isolated globally smooth persistent remnant drifting uniformly at $`c = \mathbf{P}/E`$ with bounded $`V`$ and vanishing boundary stress flux,*

```math
2\liminf_{\tau \to \infty}\left\langle\int \Pi \cdot U\right\rangle \ge E + \frac{\lvert\mathbf{P}\rvert^2}{E} \qquad \Bigl(\ge E \text{ in rest frame, i.e., } \liminf\left\langle\int \Pi \cdot U\right\rangle \ge \frac{E}{2}\Bigr),
```

   *with equality in a resting periodic orbit requiring $`\mathcal{R} \equiv 0`$, i.e. $`B B^{\mathsf{T}} = (e - \lvert\Pi\rvert^2)I + \Pi\Pi^{\mathsf{T}}`$ on $`T_N S^2`$ and $`U = \Pi`$. For rigid resting isometries ($`N_t = \Omega \times N - (\omega \times x) \cdot \nabla N`$, $`\Omega \parallel \mathbf{e}_3`$, $`\mathbf{P} = 0`$), this reduces to $`\Omega \cdot \mathbf{Q} + \omega \cdot \mathbf{J} \ge E/2`$. Finally, releasing the stopped endpoint core ($`\Pi = 0`$, $`V(0) = 0`$, $`\mathbf{P}_{\mathrm{in}} = 0`$) inside its vacuum collar forces immediate energy-moment contraction $`\dot{V}(0) = -E_{\mathrm{in}} - \int\mathcal{R} < 0`$, excluding static persistence of $`\Pi = 0`$ on any open time interval.*

### Tier II — Primary-JSON Verified Numerical Certificates (Tables 5–7)

*Table 5. Gaussian-grid convergence of the smooth compact $`H = +1`$ Hopf-map slice ($`f(r) = \pi\tanh(r/(1 - r^2))`$ on $`r < 1`$, $`\Pi = \Omega\mathbf{e}_3 \times N`$ at $`\Omega = 0.1, \lambda = 1, \theta = 1`$) across $`24 \times 20`$, $`48 \times 40`$, and $`96 \times 80`$ grids (`packet_299/raw/controls.json`, key `tests`, all `3` grids). Inter-grid discrepancy drops from $`8.413 \times 10^{-6}`$ (`24×20` vs. `48×40`) to $`3.649 \times 10^{-8}`$ (`48×40` vs. `96×80`); $`\lvert H - 1\rvert \le 6.412 \times 10^{-11}`$; pure-stdlib polar-vs-Cartesian energy/trace errors satisfy $`\le 8.398 \times 10^{-14}`$; the corrected virial identity of Theorem 3.2(2) holds to $`\le 4.855 \times 10^{-11}`$ (max across all `36` rows, and $`\le 4.118 \times 10^{-15}`$ on this moving row) while the rejected pre-correction formula fails strictly above $`3.418 \times 10^{-5}`$ across all `3` grids; the minimum available descent margin at $`b_* = (E + \lvert\mathbf{P}\rvert)/2`$ satisfies $`\ge 10.63`$ ($`10.63507596`$) with $`\min D = 1`$.*

| $`n`$ | $`m`$ | $`H`$ | $`E`$ | $`P_3`$ | $`Q_3`$ | $`J_3`$ | $`K_3`$ | $`M`$ | Margin | Old Virial Res. | Corrected Res. |
|---|---|---|---|---|---|---|---|---|---|---|---|
| `24` | `20` | `1.00000000013` | `39.397387` | `-0.18728426` | `0.1028179964` | `0.1028179964` | `1.81604e-17` | `36.70846832` | `10.63517051` | `3.41859e-05` | `3.59435e-15` |
| `48` | `40` | `1` | `39.39748317` | `-0.1872842597` | `0.1028179966` | `0.1028179966` | `-1.16987e-18` | `36.70843977` | `10.63507553` | `3.45882e-05` | `3.42251e-15` |
| `96` | `80` | `1` | `39.39748347` | `-0.1872842597` | `0.1028179966` | `0.1028179966` | `4.57678e-17` | `36.70843933` | `10.63507596` | `3.44931e-05` | `4.11712e-15` |

*Table 6. Coordinated core-shrinking ($`\lambda \in \{1, 0.5, 0.01\}`$) and canonical-momentum turnoff ($`\theta = 0`$) budgets inside the $`H = +1`$ core prior to exterior replacement on the finest `96×80` grid (`packet_299/raw/controls.json`, key `tests[2]['rows']`, all `12` rows across $`\Omega \in \{0, 0.1, -0.1\}`$). Scaling identities $`M_\lambda = \lambda M_1`$, $`P_\lambda = \lambda\theta P_1`$, and $`Q_\lambda = J_\lambda = \lambda^2\theta Q_1`$ hold to $`\le 4.061 \times 10^{-17}`$, $`\le 2.165 \times 10^{-19}`$, and $`\le 1.695 \times 10^{-21}`$; at every $`\theta = 0`$ stopped core, $`\int\Pi \cdot U = 0`$ and $`\int\mathrm{tr}\,T < 0`$, confirming immediate moment contraction $`\dot{V}(0) < 0`$ in Theorem 3.2(2).*

| $`\Omega`$ | $`\lambda`$ | $`\theta`$ | $`E`$ | $`P_3`$ | $`Q_3`$ | $`M`$ | $`\int \mathrm{tr}\,T`$ | $`\int \Pi \cdot U`$ | $`\min D`$ |
|---|---|---|---|---|---|---|---|---|---|
| `0` | `1` | `1` | `39.39280999` | `0` | `0` | `36.70843933` | `-42.93322158` | `0` | `1` |
| `0` | `0.5` | `1` | `18.86386081` | `0` | `0` | `18.35421967` | `-19.61073764` | `0` | `1` |
| `0` | `0.01` | `1` | `0.3670995569` | `0` | `0` | `0.3670843933` | `-0.3671265768` | `0` | `1` |
| `0` | `0.01` | `0` | `0.3670995569` | `0` | `0` | `0.3670843933` | `-0.3671265768` | `0` | `1` |
| `0.1` | `1` | `1` | `39.39748347` | `-0.1872842597` | `0.1028179966` | `36.70843933` | `-42.91912178` | `0.009346182989` | `1` |
| `0.1` | `0.5` | `1` | `18.86621558` | `-0.09364212985` | `0.02570449915` | `18.35421967` | `-19.60365978` | `0.004709120023` | `1` |
| `0.1` | `0.01` | `1` | `0.367146805` | `-0.001872842597` | `1.028179966e-05` | `0.3670843933` | `-0.3669848497` | `9.448756762e-05` | `1` |
| `0.1` | `0.01` | `0` | `0.3670995569` | `0` | `0` | `0.3670843933` | `-0.3671265768` | `0` | `1` |
| `-0.1` | `1` | `1` | `39.39748347` | `0.1872842597` | `-0.1028179966` | `36.70843933` | `-42.91912178` | `0.009346182989` | `1` |
| `-0.1` | `0.5` | `1` | `18.86621558` | `0.09364212985` | `-0.02570449915` | `18.35421967` | `-19.60365978` | `0.004709120023` | `1` |
| `-0.1` | `0.01` | `1` | `0.367146805` | `0.001872842597` | `-1.028179966e-05` | `0.3670843933` | `-0.3669848497` | `9.448756762e-05` | `1` |
| `-0.1` | `0.01` | `0` | `0.3670995569` | `0` | `0` | `0.3670843933` | `-0.3671265768` | `0` | `1` |

*Table 7. Exact limiting `13 × 50` exterior compensation matrix reconstruction of Theorem 3.1(2) (`packet_299/raw/controls.json`, key `columns`, $`\beta_{\mathrm{ext}} = 0.9, D_L = 3`$, `6` axis sites $`\pm\mathbf{e}_j`$, `48` quadratic + `2` linear channels, all `13` budget components). Exact rational Gaussian elimination confirms the rank drop sequence `[13, 12, 7]` (full matrix, charge-pair omitted, single common site); all `48` quadratic weights are strictly positive with minimum weight $`\ge 9.421 \times 10^{-3}`$ (`0.0094212963`), and every target component is reconstructed within relative error $`\le 2.221 \times 10^{-16}`$.*

| Component | Target | Reconstructed $`(A w)_i`$ | Rel. Err. |
|---|---|---|---|
| $`E`$ | `1` | `1` | `2.22045e-16` |
| $`P_1`$ | `0.1` | `0.1` | `1.26162e-17` |
| $`P_2`$ | `-0.08` | `-0.08` | `0` |
| $`P_3`$ | `0.06` | `0.06` | `0` |
| $`Q_3`$ | `0.2` | `0.2` | `0` |
| $`J_1/R`$ | `0.01` | `0.01` | `6.87019e-18` |
| $`J_2/R`$ | `-0.02` | `-0.02` | `3.40142e-18` |
| $`J_3/R`$ | `0.01` | `0.01` | `5.15264e-18` |
| $`K_1/R`$ | `0.01` | `0.01` | `3.4351e-18` |
| $`K_2/R`$ | `0.01` | `0.01` | `1.71755e-18` |
| $`K_3/R`$ | `-0.01` | `-0.01` | `5.15264e-18` |
| $`Q_1`$ | `0.3` | `0.3` | `0` |
| $`Q_2`$ | `-0.1` | `-0.1` | `0` |

---

<a id="p300"></a>
## 4. Single-Axis Phase-Rotation Convexity, Quiet-Boundary Observability, Dual Helix Thresholds, and Exact Homoclinic Current Transport (Package 300)

### Tier I — Exact Continuum Results

**Theorem 4.1 (Single-Axis Canonical Rotation Convexity and Open-Space Quiet-Boundary Charge-Redistribution Observability at $`\alpha = 0`$):**
*Fix $`\alpha = 0`$ and any constant unit axis $`\mathbf{a} \in S^2`$. Set $`W = \mathbf{a} \times N`$, $`q = \mathbf{a} \cdot \mathbf{q}`$, and $`j_i = \mathbf{a} \cdot \mathbf{j}_i`$ ($`\partial_t \mathbf{q} + \partial_i \mathbf{j}_i = 0`$). Then:*

1. *(Finite-gradient convexity and initial current-response identity.) Rotating $`(N, \Pi)`$ jointly around $`\mathbf{a}`$ by any smooth spatial angle $`f(x)`$ preserves $`q(x)`$ pointwise and maps $`B_i \mapsto B_i + W z_i`$ ($`z = \nabla f`$), $`S \mapsto S - q z`$, and*

```math
h_f = \sqrt{h^2 - 2 h\, j \cdot z + z^{\mathsf{T}} M_{\mathrm{rot}} z}, \qquad M_{\mathrm{rot}} = \bigl(\lvert W\rvert^2 + q^2 + \lvert c\rvert^2\bigr)I - c c^{\mathsf{T}}, \qquad c_i = N \cdot (W \times B_i),
```

   *with rotated current $`j_f = (h j - M_{\mathrm{rot}} z)/h_f`$. Because $`h_f`$ is the Euclidean norm of an affine vector with constant first component $`1`$, $`h_f`$ is strictly convex in $`z`$ wherever $`W \neq 0`$, with Hessian $`K_{\mathrm{rot}} = \partial_z^2 h_f\rvert_0 = (M_{\mathrm{rot}} - j j^{\mathsf{T}})/h`$ obeying $`M_{\mathrm{rot}}/h^3 \le K_{\mathrm{rot}} \le M_{\mathrm{rot}}/h`$. For any compactly supported (or step-free periodic) $`f`$,*

```math
\left.\frac{d E_{\varepsilon f}}{d\varepsilon}\right|_0 = -\int j \cdot \nabla f = -\int f q_t, \qquad \left.\frac{d^2 E_{\varepsilon f}}{d\varepsilon^2}\right|_0 = \int \nabla f \cdot K_{\mathrm{rot}}\nabla f = -\int f\,\delta q_t(0),
```

   *where $`\delta q(0) = 0`$, $`\delta j(0) = -K_{\mathrm{rot}}\nabla f`$, and $`\delta q_t(0) = \mathrm{div}(K_{\mathrm{rot}}\nabla f)`$ compare two free evolutions on the initial slice. Thus a slice minimizes energy on this entire fixed $`q`$ orbit if and only if $`q_t = 0`$ weakly on the tested region (allowing divergence-free steady currents). Allowing both longitude gradient $`y = \sin\theta\,\nabla\phi`$ and $`q = b\sin\theta`$ to vary after eliminating meridional momentum $`p_* = -b(x \cdot y)/(1 + \lvert x\rvert^2)`$ reduces the joint Hessian (at fixed $`x = \nabla\theta`$, $`\sin\theta \neq 0`$) to that of $`\sqrt{(1 + r^2)(1 + \lvert\tilde{z}\rvert^2)}`$, whose determinant is proportional to $`1 - r^2\lvert\tilde{z}\rvert^2`$.*
2. *(All-three-axis quiet-boundary observability theorem.) On open $`\mathbb{R}^3`$ with finite energy and uniformly bounded spatial gradient $`\sup_{t \ge 0, x}\lvert\nabla N\rvert < \infty`$, if $`\partial_t \mathbf{q} \equiv 0`$ identically across all three axes for all $`t \ge 0`$ (equivalently, vanishing first variations on every slice for all three basis axes and compact $`f`$), then $`N`$ is constant in space and time. Indeed, on any connected component where $`m(x) = \lvert\mathbf{q}(x)\rvert = \lvert\Pi\rvert > 0`$, the fixed axis $`l = \mathbf{q}/m`$ drives $`N`$ along a great circle at rate $`0 < (m/h)(1 + \lvert B^{\mathsf{T}}(l \times N)\rvert^2) = \dot{\theta} \le (1 + \sup\lvert B\rvert^2) m`$; uniform gradient bounds keep neighboring trajectories within $`2\pi`$ per link, forcing a uniform positive lower bound on $`m`$ throughout the component, which therefore covers all of $`\mathbb{R}^3`$ and contradicts finite energy. Hence $`\Pi \equiv 0`$, and static virial integration $`\mathrm{tr}\,T \le -e`$ forces $`E = 0`$.*
3. *(Finite-time finite-probe lower bound.) Within any class of smooth open-space solutions with uniform upper bounds on total energy, spacetime derivatives of $`N`$ through third order, and uniform $`D \ge D_* > 0`$, for any $`L, b > 0`$ there exist finite $`T, R > 0`$, $`\eta > 0`$, and a finite family of smooth probes $`f_j \in C_c^\infty(B_R(0))`$ ($`\|f_j\|_{C^1} \le 1`$) such that whenever $`\int_{B_L(y)} e(0, x)\,dx \ge b`$, at least one basis axis $`\mathbf{a}`$, probe $`f_j`$, and time $`t \in [0, T]`$ satisfy*

```math
\left\lvert\int f_j(x - y)\bigl[q_a(t, x) - q_a(0, x)\bigr]\,dx\right\rvert \ge \eta > 0.
```

   *(Non-constructive compactness result: explicit numerical constants are not determined, and the signal may arise from core translation or outflow through the fixed ball boundary as well as internal rearrangement.)*

**Theorem 4.2 (Dual Thresholds on Periodic Equatorial Helices, Exact Homoclinic Current Transport Without Local Accumulation, and Quiet-Exterior Open Realization at $`\alpha = 0`$):**
*Consider on a flat spatial torus the exact equatorial helix $`N_0 = (\cos\phi, \sin\phi, 0)`$, $`\phi = a_{\mathrm{hel}} t + k x`$, $`\Pi_0 = p\,\mathbf{e}_3 \times N_0`$ ($`k > 0`$, $`p \in \mathbb{R}`$, $`h_0 = \sqrt{(1 + p^2)(1 + k^2)}`$, $`a_{\mathrm{hel}} = p(1 + k^2)/h_0`$, $`D_0 = (1 + k^2)/(1 + p^2) > 0`$, $`q_3 = p`$, $`j^{(0)}_{3x} = -k(1 + p^2)/h_0`$, $`S_x = -k p`$). Then:*

1. *(Separation of the two thresholds $`\lvert p k\rvert = 1`$ and $`\lvert p\rvert = k`$.)*
   - *Equatorial sector: Fixed $`p`$ longitude variations are strictly convex; joint $`(\delta b, \delta y_x)`$ variations at fixed $`Q_3`$ and winding have Hessian determinant $`(1 - p^2 k^2)/h_0^2`$, turning indefinite for $`\lvert p k\rvert > 1`$ only by changing total momentum $`P_x`$. Whenever $`P_x`$ is also preserved, **every** equatorial helix (including $`\lvert p k\rvert > 1`$) is globally controlled in the equatorial sector by the conserved Cauchy–Schwarz excess ($`Z = (1, b, y, b y)`$, $`h = \lvert Z\rvert`$):*

```math
\left\langle h - \frac{Z_0 \cdot Z}{h_0}\right\rangle = \left\langle\frac{h}{2}\left\lvert\frac{Z}{h} - \frac{Z_0}{h_0}\right\rvert^2\right\rangle \ge 0.
```

   - *Full-sphere orbital control for $`\lvert p\rvert \ge k`$: Out-of-equator height $`z`$ obeys the linearized dispersion $`(1 + k^2)[\nu + a_{\mathrm{hel}} k l/(1 + k^2)]^2 = [D_0/(1 + k^2)]l^2 + D_0\lvert\ell_\perp\rvert^2 + (p^2 - k^2)/(1 + p^2)`$, linearly unstable iff $`\lvert p\rvert < k`$. For $`\lvert p\rvert > k`$, setting $`v = -k/a_{\mathrm{hel}}`$, $`\Omega = a_{\mathrm{hel}} + v k`$, Legendre duality gives the pointwise non-negative full-sphere excess (whose spatial mean is conserved)*

```math
h - v S_x - \Omega q_3 \ge \sqrt{D_0},
```

*with equality iff $`N_3 = 0, B_x = k W, B_\perp = 0, \Pi = p W`$; whenever the conserved spatial mean of the initial excess $`\langle h - v S_x - \Omega q_3 - \sqrt{D_0}\rangle`$ tends to zero, the spatial mean $`\langle\lvert N_3\rvert + \lvert B_x - k W\rvert + \lvert B_\perp\rvert + \lvert\Pi - p W\rvert + \lvert h - h_0\rvert\rangle \to 0`$ uniformly on every smooth interval. On the borderline $`\lvert p\rvert = k`$ ($`\sigma_p = -\mathrm{sgn}\,p`$), the exact identity*

```math
e - \sigma_p S_x = \frac{\lvert\Pi + \sigma_p B_x\rvert^2 + \lvert B_\perp\rvert^2 + \lvert\mathcal{B}\rvert^2 + \lvert S_\perp\rvert^2}{h + 1 + \sigma_p S_x}
```

*together with all three conserved-mean conditions $`\langle e\rangle \to k^2`$, $`\langle S_x\rangle \to \sigma_p k^2`$, and $`\langle q_3\rangle \to p`$ preserves the same $`L^1`$ orbital control on smooth intervals even at zero spectral gap (all three are needed, as the uniform rotor matches $`\langle q_3\rangle = p`$ with zero spatial slope).*
2. *(Exact nonlinear homoclinic excursion and through-flow without local accumulation for $`\lvert p\rvert < k`$.) For every $`0 < \lvert p\rvert < k`$ ($`d = \sqrt{k^2 - p^2}`$, $`\lambda_{\mathrm{hom}} = d/h_0`$, arbitrary $`t_0 \in \mathbb{R}`$, branch sign $`\sigma = \pm 1`$), the co-symmetric map $`N = m e_r + z\mathbf{e}_3`$, $`\Pi = u e_f + (p/m)e_\phi`$ with*

```math
z(t) = \sigma\frac{d}{k}\,\mathrm{sech}\bigl(\lambda_{\mathrm{hom}}(t - t_0)\bigr), \qquad m = \sqrt{1 - z^2}, \qquad u = \frac{h_0\dot{z}}{m}, \qquad \psi(t) = a_{\mathrm{hel}} t + \psi_0 + \mathrm{sgn}(p)\arctan\!\left[\frac{d}{\lvert p\rvert}\tanh\bigl(\lambda_{\mathrm{hom}}(t - t_0)\bigr)\right]
```

   *solves the full unmodified $`\mathcal{L}_0`$ PDE exactly with uniform $`D = (1 + k^2 m^2)^2/h_0^2 \ge (1 + p^2)^2/h_0^2 > 0`$ (extending smoothly through the pole at $`p = 0`$ via $`f = 2\arctan\exp[k(t - t_0)/h_0]`$). It preserves $`E, P, \mathbf{Q}`$ and pointwise $`q_3(t, x) \equiv p`$ identically, establishes exact nonlinear orbital instability of every $`\lvert p\rvert < k`$ helix (by taking $`t_0 \to +\infty`$), returns exponentially to the helix up to a global phase shift $`\Delta\psi`$, and delivers a finite through-section integrated axial-current shift with **zero** local axial charge accumulation in every fixed interval:*

```math
j_{3x} - j^{(0)}_{3x} = \frac{k z^2}{h_0}, \qquad \mathcal{I} = \int_{-\infty}^\infty \bigl(j_{3x} - j^{(0)}_{3x}\bigr)\,dt = \frac{2 d}{k} = 2\sin\bigl(\lvert\Delta\psi\rvert/2\bigr), \qquad \Delta\psi = 2\,\mathrm{sgn}(p)\arctan\!\left(\frac{d}{\lvert p\rvert}\right) \quad (\lvert\Delta\psi\rvert = \pi \text{ at } p = 0).
```

   *Spatial reflection $`x \mapsto -x`$ flips $`\mathcal{I}`$ while fixing $`\Delta\psi`$; $`p \mapsto -p`$ flips $`\Delta\psi`$ while fixing $`\mathcal{I}`$; height reflection $`\sigma \mapsto -\sigma`$ flips the half-history spacetime area $`\int_{-\infty}^{t_0} F_{tx}\,dt = -k z_{\mathrm{peak}}`$ (net area $`0`$) while leaving both $`\mathcal{I}`$ and $`\Delta\psi`$ invariant.*
3. *(Finite-time open-space quiet-exterior realization at identical global budgets.) For any $`0 < \lvert p\rvert < k`$, finite half-horizon $`T > 0`$, and ball radius $`A > 0`$, truncating the $`t = -T`$ slice smoothly on scale $`L \gg A + 2 T`$ to a quiet exterior ($`H = 0`$) preserves smoothness on $`[-T, T]`$ by local quasilinear cone estimates ($`H^{j+1} \times H^j`$, $`j \ge 5`$) and reproduces both the homoclinic through-flow $`2(d/k)\tanh(\lambda_{\mathrm{hom}} T)`$ and the flat control identically inside $`[-T, T] \times B_A`$; applying Theorem 3.1(2) outside a causal buffer $`> 4 T`$ equalizes all `13` global budgets $`(E, \mathbf{P}, \mathbf{Q}, \mathbf{J}, \mathbf{K})`$ between the event and non-event launches on quiet open $`\mathbb{R}^3`$ (requiring larger prepared support as $`T`$ grows, without proving a finite-budget eternal cycle).*

### Tier II — Primary-JSON Verified Numerical Certificates (Tables 8–11)

*Table 8. Single-axis canonical phase-rotation jets and Richardson-extrapolated variational derivatives of Theorem 4.1(1) at $`N = \mathbf{e}_1`$, $`B = [[0.55, -0.2, 0.1], [0.42, 0.3, -0.4]]`$, $`\Pi = (-0.35, 0.8)`$, $`z = (0.6, -0.25, 0.5)`$ across all `3` target axes (`packet_300/raw/controls.json`, key `phase`, parameters $`\varepsilon \in \{0, \pm 0.004, \pm 0.002, 0.7\}`$). Direct 4D metric-inversion jets match analytical formulas within $`\le 4.931 \times 10^{-16}`$ ($`h`$-norm $`\le 1.641 \times 10^{-16}`$, $`\Pi`$ $`\le 3.084 \times 10^{-16}`$, $`S`$ $`\le 1.695 \times 10^{-16}`$, $`j`$ $`\le 1.355 \times 10^{-16}`$, $`D`$ $`\le 4.931 \times 10^{-16}`$); Richardson first/second/current-change derivatives agree with exact $`E'_0`$, $`E''_0`$, and $`-E''_0`$ within $`\le 4.660 \times 10^{-13}`$, $`\le 1.219 \times 10^{-10}`$, and $`\le 6.465 \times 10^{-13}`$.*

| Axis $`\mathbf{a}`$ | $`E'_0`$ (num.) | $`E'_0`$ (exact) | $`E''_0`$ (num.) | $`E''_0`$ (exact) | $`\delta(j \cdot z)`$ (num.) | $`h(0.7)`$ | $`D(0.7)`$ | Max $`h`$ Err. |
|---|---|---|---|---|---|---|---|---|
| $`\mathbf{e}_3`$ | `0.3954802123` | `0.3954802123` | `0.5179753613` | `0.5179753613` | `-0.5179753613` | `2.091190167` | `2.40752279` | `8.20436e-17` |
| $`\mathbf{e}_1`$ | `0` | `0` | `0` | `0` | `0` | `1.707999488` | `1.253201039` | `8.19958e-17` |
| $`(1, 2, -2)/3`$ | `-0.1767847915` | `-0.1767847915` | `0.4041813755` | `0.4041813753` | `-0.4041813753` | `1.687636176` | `1.065834801` | `1.64034e-16` |

*Table 9. Separation of the dual periodic-helix thresholds $`1 - k^2 p^2`$ (equatorial fixed $`Q`$, free $`P`$ Hessian) and $`p^2 - k^2`$ (full-sphere latitude stability) across all `6` $`(k, p)`$ pairs on the `128`-node cosine test $`y = k + 0.02\cos u`$, $`b = p - 0.02\cos u`$ (`packet_300/raw/controls.json`, key `spirals`). Even where raw $`\Delta E < 0`$ ($`\lvert k p\rvert > 1`$, rows 2, 4, 5), every equatorial perturbation changes $`P_x`$ by $`\Delta P = 2 \times 10^{-4}`$ and remains strictly positive under the momentum-adjusted Cauchy–Schwarz excess of Theorem 4.2(1); full-sphere orbital support bounds (last column, tested on the inhomogeneous Table 8 jet) are strictly positive for all $`\lvert p\rvert \ge k`$ (rows 3, 4, 5) and absent for $`\lvert p\rvert < k`$ (`—`). Across all `6` pairs, helix Hessian errors satisfy $`\le 1.232 \times 10^{-8}`$, raw/adjusted price errors $`\le 2.088 \times 10^{-14}`$, and support-bound errors $`\le 5.984 \times 10^{-15}`$.*

| $`k`$ | $`p`$ | $`h_0`$ | $`1 - k^2 p^2`$ | $`p^2 - k^2`$ | Raw $`\Delta E`$ | $`\Delta P`$ | Thm. 4.2(1) Cost | Full-Sphere Bound |
|---|---|---|---|---|---|---|---|---|
| `0.5` | `0.25` | `1.152443057` | `0.984375` | `-0.1875` | `0.00015415791` | `0.0002` | `0.00017585095` | `—` |
| `2` | `1` | `3.16227766` | `-3` | `-3` | `-3.4774061e-05` | `0.0002` | `9.1717045e-05` | `—` |
| `0.5` | `0.75` | `1.397542486` | `0.859375` | `0.3125` | `9.3036569e-05` | `0.0002` | `0.0001467022` | `0.8109635507` |
| `2` | `3` | `7.071067812` | `-35` | `5` | `-0.00013434751` | `0.0002` | `3.5358113e-05` | `0.9480954002` |
| `2` | `2` | `5` | `-15` | `0` | `-0.00011999616` | `0.0002` | `4.000384e-05` | `0.5644994877` |
| `2` | `0.5` | `2.5` | `0` | `-3.75` | `9.0009568e-05` | `0.0002` | `0.00017000957` | `—` |

*Table 10. Exact homoclinic latitude-excursion current transport of Theorem 4.2(2) on $`\tau = \lambda_{\mathrm{hom}} t \in [-6, 6]`$ at $`n = 384, n_x = 48`$ across all `7` $`(k, p, \sigma)`$ configurations (`packet_300/raw/controls.json`, key `pulse`, fine rows). With analytic tail restoration $`(2 d/k)(1 - \tanh 6)`$, through-flow matches $`\mathrm{sgn}(k)\,2\sin(\lvert\Delta\psi\rvert/2)`$ within $`\le 1.110 \times 10^{-11}`$, Cartesian sample fields match analytic solutions within $`\le 7.960 \times 10^{-15}`$, net spacetime area vanishes within $`\le 8.278 \times 10^{-17}`$, and independent 4th-order finite-difference checks of the full vector conservation PDE $`\partial_t \mathbf{q} + \partial_x \mathbf{j}_x = 0`$ drop cleanly by $`16\times`$ from $`\le 2.558 \times 10^{-6}`$ (step $`0.02`$) to $`\le 1.600 \times 10^{-7}`$ (step $`0.01`$). Note exact sign flips under $`\sigma \mapsto -\sigma`$, $`p \mapsto -p`$, and $`k \mapsto -k`$, plus pole regularity at $`p = 0`$ ($`\min D = 0.2`$, $`\mathcal{I} = 2`$, $`\Delta\psi = \pi`$).*

| $`k`$ | $`p`$ | $`\sigma`$ | $`z_{\mathrm{peak}}`$ | $`\min D`$ | Window $`\int \Delta j_{3x}`$ | With-Tail $`\mathcal{I}`$ | $`\Delta\psi`$ | Half-Area | PDE Res. ($`0.02`$) | PDE Res. ($`0.01`$) |
|---|---|---|---|---|---|---|---|---|---|---|
| `2` | `1` | `1` | `0.8660254038` | `0.4` | `1.732029524` | `1.732050808` | `2.094395102` | `-1.723464257` | `2.55778e-06` | `1.59988e-07` |
| `2` | `1` | `-1` | `-0.8660254038` | `0.4` | `1.732029524` | `1.732050808` | `2.094395102` | `1.723464257` | `2.55778e-06` | `1.59988e-07` |
| `2` | `-1` | `1` | `0.8660254038` | `0.4` | `1.732029524` | `1.732050808` | `-2.094395102` | `-1.723464257` | `2.55778e-06` | `1.59988e-07` |
| `2` | `-1` | `-1` | `-0.8660254038` | `0.4` | `1.732029524` | `1.732050808` | `-2.094395102` | `1.723464257` | `2.55778e-06` | `1.59988e-07` |
| `2` | `0` | `1` | `1` | `0.2` | `1.999975423` | `2` | `3.141592654` | `-1.990085105` | `1.21333e-07` | `7.58743e-09` |
| `2` | `0` | `-1` | `-1` | `0.2` | `1.999975423` | `2` | `3.141592654` | `1.990085105` | `1.21333e-07` | `7.58743e-09` |
| `-2` | `1` | `1` | `0.8660254038` | `0.4` | `-1.732029524` | `-1.732050808` | `2.094395102` | `1.723464257` | `2.55778e-06` | `1.59988e-07` |

*Table 11. Two-grid quadrature comparison ($`n = 192, n_x = 24`$ vs. $`n = 384, n_x = 48`$) across all `7` homoclinic configurations (`packet_300/raw/controls.json`, key `pulse`). Maximum `192`-vs-`384` relative difference across axial flow, transverse-boundary integral, half-area, and net area is $`\le 2.672 \times 10^{-7}`$; finite-window transverse integrals match the exact endpoint formula $`\max\lvert q_\perp(6) - q_\perp(-6)\rvert/\lvert k\rvert`$ within $`\le 1.207 \times 10^{-8}`$ (vanishing exponentially as the cutoff grows), and half-area matches $`-k z_{\mathrm{peak}}(1 - \mathrm{sech}\,6)`$ within $`\le 2.849 \times 10^{-7}`$.*

| $`k`$ | $`p`$ | $`\sigma`$ | Axial ($`192`$) | Axial ($`384`$) | Trans. ($`192`$) | Trans. ($`384`$) | Half-Area ($`192`$) | Half-Area ($`384`$) |
|---|---|---|---|---|---|---|---|---|
| `2` | `1` | `1` | `1.732029523` | `1.732029524` | `0.008579127` | `0.0085791156` | `-1.723464949` | `-1.723464257` |
| `2` | `1` | `-1` | `1.732029523` | `1.732029524` | `0.008579127` | `0.0085791156` | `1.723464949` | `1.723464257` |
| `2` | `-1` | `1` | `1.732029523` | `1.732029524` | `0.008579127` | `0.0085791156` | `-1.723464949` | `-1.723464257` |
| `2` | `-1` | `-1` | `1.732029523` | `1.732029524` | `0.008579127` | `0.0085791156` | `1.723464949` | `1.723464257` |
| `2` | `0` | `1` | `1.999975423` | `1.999975423` | `1.6103743e-16` | `1.7387639e-16` | `-1.990085904` | `-1.990085105` |
| `2` | `0` | `-1` | `1.999975423` | `1.999975423` | `1.6103743e-16` | `1.7387639e-16` | `1.990085904` | `1.990085105` |
| `-2` | `1` | `1` | `-1.732029523` | `-1.732029524` | `0.008579127` | `0.0085791156` | `1.723464949` | `1.723464257` |

---

<a id="p301"></a>
## 5. Linked-Tube Counterflow Obstructions, Conserved-Moment Determinant Saturation, and Degree-One Conformal Rigidity (Package 301)

### Tier I — Exact Continuum Results

**Theorem 5.1 (Pointwise Stress-Deficit Decomposition, Thin-Tube Energy Threshold, Conserved-Moment Determinant Identity, and Circulation-Ratio Saturation at $`a = 0, \alpha = 0`$):**
*Work on open $`\mathbb{R}^3`$ at $`\alpha = 0`$ with quiet exterior ($`a = 0`$). For any spatial direction $`l`$ with transverse orthonormal axes $`X, Y`$, set $`F = N \cdot (B_X \times B_Y)`$, $`C_0 = I + B_X B_X^{\mathsf{T}} + B_Y B_Y^{\mathsf{T}}`$, $`j = \sqrt{\det C_0}`$, and $`v = C_0^{-1/2} B_l`$, $`u = C_0^{1/2}\Pi/j`$. Then:*

1. *(Exact pointwise stress-deficit and null-translation characterization.) Pointwise,*

```math
e \ge j - 1 + \lvert S_l\rvert \ge \lvert F\rvert + \lvert S_l\rvert, \qquad T_{ll} = 1 + \frac{S_l^2 - j^2}{h} = e - 2(j - 1) - g, \qquad g = \frac{(h - j)^2 - S_l^2}{h} \ge 0,
```

   *giving the non-negative total deficit $`e - 2\epsilon F - T_{ll} = g + 2(j - 1 - \epsilon F) \ge 0`$ for every fixed sign $`\epsilon = \pm 1`$. It vanishes iff the transverse differential is $`\epsilon`$-conformal and $`U = -\sigma B_l`$ ($`\sigma = \pm 1`$), in which case $`C_0 = j I`$, $`\Pi = U`$, $`h = j + \lvert B_l\rvert^2`$, $`D = j^2`$, $`S_l = \sigma\lvert B_l\rvert^2`$, $`T_{ll} = \lvert B_l\rvert^2 - \lvert F\rvert`$, and $`T_{ab} = 0`$ ($`a, b \in \{X, Y\}`$).*
2. *(Thin-tube radial-stress threshold and small-area transport floor.) On a circular tube of radius $`R \to \infty`$ ($`L = 2\pi R`$, $`s = R\phi`$, $`w = r/R`$, $`l = e_\phi`$, observation window $`\tau/R \to \infty`$) with smooth finite-energy/angular-momentum solutions satisfying uniform tight line energy $`\sup_{s,t}\int(1 + w^2)e\,dr\,dz \le C`$ (vanishing tail fraction as $`(r - R)^2 + z^2 > A^2`$, $`A \to \infty`$) and uniform transverse area integral $`\int F\,dr\,dz \to 4\pi n \neq 0`$ ($`M = 4\pi\lvert n\rvert`$, $`\epsilon = \mathrm{sgn}\,n`$), set $`E = \int w e`$, $`f = \int S_l`$, $`p = \int w^2 S_l`$, $`T_* = \int w T_{ll}`$, $`\bar{E} = \mathcal{E}/L`$, $`\bar{p} = J_z/(RL)`$, and $`\Delta = \int w[g + 2(j - 1 - \epsilon F)] \ge 0`$. Testing momentum conservation against $`Z = R\chi(r/R)e_r`$ gives*

```math
\langle T_*\rangle = o(1), \qquad \bar{E} = 2 M + \langle\Delta\rangle + o(1) \ge 2 M - o(1),
```

   *with finite holding-time bound $`\tau(2 M - \bar{E} - o(1)) \le 2 R\bar{E}`$ below threshold; if moreover all but $`o(1)`$ of the weighted work lies inside a cross-sectional disk of area $`A_{\mathrm{sec}}`$ ($`V = \mathcal{I}(1)`$), then*

```math
\mathcal{I}(h b_v) \ge \mathcal{I}\bigl(S_l^2/h\bigr) \ge \frac{(V + M - o(1))^2}{V + \bar{E}} - V - o(1), \qquad b_v = \frac{\lvert v\rvert^2}{1 + \lvert v\rvert^2},
```

   *forcing longitudinal transport $`\ge M^2/\bar{E} + o(1)`$ as $`V \to 0`$ (ruling out arbitrarily fast internal phase spinning with $`O(1/R)`$ longitudinal gradient).*
3. *(Exact conserved-moment determinant law and circulation-ratio saturation.) Exact energy and angular-momentum conservation give $`E_t + f_s = 0`$ and $`p_t + (T_*)_s = 0`$ identically at every finite $`R`$. Integrating $`\partial_s(A_E T_*) + \partial_t(A_E p)`$ (where $`\partial_s A_E = E - \bar{E}`$, $`\overline{A_E} = 0`$) produces*

```math
\langle E T_* - f p\rangle = \bar{E}\langle T_*\rangle - \bar{p}\langle f\rangle + \frac{\overline{A_E p}(\tau) - \overline{A_E p}(0)}{\tau},
```

   *and hence as $`R \to \infty, \tau/R \to \infty`$:*

```math
\langle E T_* - p^2\rangle = -\bar{p}^2 + o(1), \qquad \langle(E - M)^2 - p^2\rangle = M^2 - \bar{p}^2 + \langle E\Delta\rangle + o(1).
```

   *Under local $`C^1`$ precompactness in shifted coordinates $`(r - R, z, s, t)`$ and a positive local $`D`$-margin on compacta, any complete straight-cylinder limit with $`\Delta \equiv 0`$ obeys $`N_t = -\sigma N_s`$ for a **single** global sign $`\sigma \in \{\pm 1\}`$ (by characteristic crossing and holomorphic uniqueness), forcing $`E T_* - p^2 = -M^2`$. Comparing with the determinant law proves:*

```math
\bar{E} \to 2 M \quad \Longrightarrow \quad \lvert\bar{p}\rvert \to M, \qquad \frac{\lvert J_z\rvert}{R\mathcal{E}} \to \frac{1}{2}.
```

   *Thus long-time near-threshold retention at $`J_z/(RL) \to 0`$ is excluded within this class (without asserting existence of a circulating ring). At any finite $`R`$, exact pointwise $`\Delta \equiv 0`$ on an open spacetime set with $`N_\phi \neq 0`$ is already algebraically obstructed by applying $`\partial_t + \sigma r^{-1}\partial_\phi`$ to $`N_z = \epsilon N \times N_r`$ ($`0 = \epsilon\sigma r^{-2} N \times N_\phi`$, contradiction).*

**Theorem 5.2 (Degree-One Conformal-Section Null Rigidity, Compulsory Shape Deficit Above Threshold, and Exact Compact Zero-Momentum $`H = +1`$ Slice Construction at $`a = 0, \alpha = 0`$):**
*Work in the unmodified $`\mathcal{L}_0`$ model on $`\mathbb{R}^3`$ ($`a = 0, \alpha = 0`$) at transverse degree $`\lvert n\rvert = 1`$ ($`M = 4\pi`$):*

1. *(Degree-one conformal rigidity on the whole plane.) Suppose a smooth ($`C^2`$, $`D > 0`$) straight-cylinder solution satisfies exact $`\epsilon`$-conformality $`j - 1 = \epsilon F`$, $`\int F = 4\pi\epsilon`$, and finite cross-sectional energy $`\int e < \infty`$ on an open time interval. Then a unique limit target color exists at transverse infinity, stereographic coordinates give $`W = \lambda/(\xi - c(s, t))`$ with strictly **constant** complex scale $`\lambda \neq 0`$ (logarithmic divergence forbids $`\partial_s\lambda, \partial_t\lambda \neq 0`$), and in the eigenbasis of $`K_c = I + c_s c_s^{\mathsf{T}} - c_t c_t^{\mathsf{T}}`$ (eigenvalues $`k_1, k_2`$, $`b = \sqrt{(1 + d k_2)/(1 + d k_1)}`$ with $`d = 4\lvert\lambda\rvert^2/(\lvert\xi - c\rvert^2 + \lvert\lambda\rvert^2)^2`$), taking the odd $`(y - c_2)`$-projection of the full $`\mathcal{L}_0`$ Euler–Lagrange equation against $`X_2`$ yields*

```math
0 = \frac{(k_2 - k_1) b}{2(1 + d k_2)^2}\, d_y \quad \Longrightarrow \quad k_1 = k_2 \quad \Longrightarrow \quad K_c = I, \quad c_t = \pm c_s, \quad c_{tt} = c_{ss}.
```

   *Conversely, every smooth unidirectional null-translated center $`c = C(s - \sigma t)`$ gives an exact straight-cylinder solution with $`E = M(1 + \lvert C'\rvert^2)`$, $`p = f = \sigma M\lvert C'\rvert^2`$, $`T_* = M(\lvert C'\rvert^2 - 1)`$, and $`E T_* - p^2 = -M^2`$. Whenever both non-zero signs $`c_t = \pm c_s`$ appear on a periodic interval of length $`L`$, their characteristics must meet within time $`\le L/2`$, forcing loss of exact conformality (and strictly negative integrated $`T_*`$ at the meeting slice when initial mean energy is $`2 M`$, even for perpendicular equal-speed vectors $`\lvert c_s\rvert = \lvert c_t\rvert`$, since $`K_c = I`$ requires the rank-one matrix equality $`c_t c_t^{\mathsf{T}} = c_s c_s^{\mathsf{T}}`$, not merely equal norms).*
2. *(Compulsory positive transverse shape deficit at arbitrary bounded energy.) For any sequence of thin degree-one rings ($`\lvert n\rvert = 1`$) in the class of Theorem 5.1(2) obeying local $`C^2`$ precompactness and positive local $`D`$-margin on compacta, vanishing normalized angular momentum $`J_z/(RL) \to 0`$ forces strictly positive mean transverse shape deformation regardless of how far $`\bar{E}`$ lies above $`2 M`$:*

```math
\liminf\left\langle\int w(j - 1 - \epsilon F)\,dr\,dz\right\rangle > 0.
```

3. *(Exact smooth compact $`H = +1`$, zero-budget slice approaching threshold.) For sufficiently large integer $`R`$ ($`R > 2\sqrt{R} + \|c\|_\infty`$, e.g. $`R \ge 8`$, ensuring the support stays disjoint from $`r = 0`$), local ring-section coordinate $`\xi = r - R + i z`$, $`b(s) = \exp(-1/\sin^2 s)`$, $`c(s) = b(s)/\sqrt{\overline{(b')^2}}`$, $`\sigma(s) = \mathrm{sgn}(\sin s)`$, and smooth cutoff $`\chi(\rho/\sqrt{R})`$ ($`1`$ on $`\le 1`$, $`0`$ on $`\ge 2`$, $`\rho = \lvert\xi - c(s)\rvert`$), the smooth compactly supported data*

```math
W = \frac{e^{-i\phi}\chi(\rho/\sqrt{R})}{\xi - c(s)}, \qquad \Pi = \sigma(s) c'(s) N_r
```

   *have exact Hopf invariant $`H = +1`$ (transverse degree $`+1`$; replacing $`e^{-i\phi}`$ by $`e^{+i\phi}`$ gives $`H = -1`$ at identical transverse degree), exact zero total budgets $`\mathbf{P} = \mathbf{J} = \mathbf{Q} = 0`$ (via half-period symmetry $`\phi \mapsto \phi + \pi/R`$, with $`\sigma \mapsto -\sigma`$ reversing $`S`$ and local $`\mathbf{q}`$ at fixed $`H, E, T`$), uniform $`D > 0`$, and asymptotic slice averages $`\bar{E} \to 2 M = 8\pi`$, $`\overline{T_*} \to 0`$, and $`\overline{E T_* - p^2} \to -M^2`$. Thus single-slice neutrality, linkage, and zero mean tension do not satisfy Theorem 5.1(3)'s long-time determinant law.*

### Tier II — Primary-JSON Verified Numerical Certificates (Tables 12–16)

*Table 12. Pointwise stress-deficit and null-translation verification of Theorem 5.1(1) across all `5` tangent slices (`packet_301/raw/controls.json`, key `slices`: general $`\pm\Pi`$ slices, conformal null $`\Pi = \pm B_l`$ slices, and quiet vacuum). Across all `5` slices, velocity $`U`$ error is exact `0`, $`D`$ error satisfies $`\le 1.367 \times 10^{-16}`$, full 4×4 stress-energy tensor error satisfies $`\le 4.038 \times 10^{-16}`$, deficit identity $`e - 2 F - T_{ll} = g + 2(j - 1 - F)`$ holds to $`\le 7.802 \times 10^{-16}`$, and on the conformal null slices both $`g`$ and $`2(j - 1 - F)`$ vanish to machine precision ($`\le 2.555 \times 10^{-16}`$, with normalized null error $`\le 1.081 \times 10^{-16}`$).*

| Slice Case | $`D`$ | $`e`$ | $`S_l`$ | $`T_{ll}`$ | $`F`$ | $`g`$ | $`2(j - 1 - F)`$ |
|---|---|---|---|---|---|---|---|
| general $`+\Pi`$ | `1.58054097` | `0.8816482137` | `0.59` | `0.3306400257` | `0.26` | `0.01518485` | `0.015823338` |
| general $`-\Pi`$ | `1.58054097` | `0.8816482137` | `-0.59` | `0.3306400257` | `0.26` | `0.01518485` | `0.015823338` |
| conformal $`+B_l`$ | `25` | `4.65` | `-0.65` | `-3.35` | `4` | `-2.5544955e-16` | `0` |
| conformal $`-B_l`$ | `25` | `4.65` | `0.65` | `-3.35` | `4` | `-2.5544955e-16` | `0` |
| quiet vacuum | `1` | `0` | `0` | `0` | `0` | `0` | `0` |

*Table 13. Degree-one conformal-section odd $`X_2`$-projection verification of Theorem 5.2(1) at $`(\Delta x, \Delta y) = (0.3, \pm 0.6)`$ across all `7` center motions (`packet_301/raw/controls.json`, key `tangent`, 4th-order central differences of the full 4D flux $`P^\mu = \sqrt{D}\,g^{\mu\nu}\partial_\nu N`$ at steps $`0.01`$ and $`0.005`$). Both null lines ($`u = \pm v`$) and both exact circular null helices ($`\sigma = \pm 1`$) vanish under $`16\times`$ step refinement (overall max odd/exact PDE error across both offsets $`(0.3, \pm 0.6)`$ and $`(-0.7, \pm 0.4)`$ drops from $`\le 1.634 \times 10^{-7}`$ at step $`0.01`$ to $`\le 1.021 \times 10^{-8}`$ at step $`0.005`$), whereas unequal collinear speeds flip sign (`+0.088126` vs. `-0.128540`) and equal-speed perpendicular motion ($`v = (0.6, 0), u = (0, 0.6)`$) produces a strictly non-zero odd projection (`+0.181241`).*

| Center Motion | Odd Proj. ($`0.01`$) | Odd Proj. ($`0.005`$) | Exact Thm. 5.2(1) | Rel. Err. ($`0.005`$) | $`\min D`$ |
|---|---|---|---|---|---|
| $`v=(0.8,0), u=(0.8,0)`$ | `6.3289311e-08` | `3.9540811e-09` | `0` | `3.95408e-09` | `5.856094667` |
| $`v=(0.8,0), u=(-0.8,0)`$ | `6.3289314e-08` | `3.954074e-09` | `0` | `3.95407e-09` | `5.856094667` |
| $`v=(0.8,0), u=(0.3,0)`$ | `0.08812644` | `0.08812636` | `0.088126354` | `4.91511e-09` | `7.745981432` |
| $`v=(0.3,0), u=(0.8,0)`$ | `-0.12854011` | `-0.12854014` | `-0.12854015` | `1.89092e-09` | `3.966207903` |
| $`v=(0.6,0), u=(0,0.6)`$ | `0.18124084` | `0.18124074` | `0.18124073` | `5.54614e-09` | `5.594792446` |
| circle $`\sigma=+1`$ | `6.3289137e-08` | `3.953879e-09` | `0` | `3.95388e-09` | `5.856094667` |
| circle $`\sigma=-1`$ | `6.3289137e-08` | `3.953879e-09` | `0` | `3.95388e-09` | `5.856094667` |

*Table 14. Two-wave kinematic verification of the conserved-moment determinant identity of Theorem 5.1(3) ($`M = 4\pi`$, $`E = M + a(s - t) + b(s + t)`$, $`f = p = a - b`$, $`T_* = E - 2 M`$, `packet_301/raw/controls.json`, key `waves`, all `4` rows across $`T \in \{0.9, 2\pi\}`$ and Simpson grids $`n = 32, 64`$). On the incomplete horizon $`T = 0.9`$, the endpoint term $`[\overline{A_E p}(T) - \overline{A_E p}(0)]/T = 16.14933226`$ is indispensable; over a full period $`T = 2\pi`$, $`\langle E T_* - f p\rangle = 0`$ (matching $`-\bar{p}^2 = 0`$ rather than the saturated-slice value $`-M^2 = -157.9136704`$). Boundary-term and product-average errors satisfy $`\le 5.240 \times 10^{-8}`$ and $`\le 5.047 \times 10^{-9}`$, and $`\langle p\rangle = 0`$ within $`\le 1.765 \times 10^{-16}`$.*

| $`T`$ | $`n`$ | $`\langle E T_* - f p\rangle`$ | Endpoint Term | $`\langle a b\rangle`$ | $`\langle p\rangle`$ |
|---|---|---|---|---|---|
| `0.9` | `32` | `16.14933316` | `16.14933226` | `43.51575089` | `-6.59195e-17` |
| `0.9` | `64` | `16.14933232` | `16.14933226` | `43.51575068` | `-4.70182e-17` |
| `6.283185307` | `32` | `4.440892099e-15` | `0` | `39.4784176` | `1.52077e-16` |
| `6.283185307` | `64` | `4.218847494e-15` | `0` | `39.4784176` | `1.76436e-16` |

*Table 15. Straight-cylinder alternating-direction initial slice ($`c(s)`$ normalized by $`\overline{(b')^2}`$, $`\sigma(s) = \mathrm{sgn}(\sin s)`$, `packet_301/raw/controls.json`, key `straight`, both `256` and `512` uniform period grids). Exact averages $`\bar{E} = 2 M = 8\pi`$, $`\bar{p} = 0`$, $`\overline{\lvert p\rvert} = M = 4\pi`$, $`\overline{T_*} = 0`$, and $`\overline{E T_* - p^2} = -M^2 = -16\pi^2`$ hold within $`\le 8.882 \times 10^{-16}`$, with normalization error `0`.*

| $`n`$ | $`\overline{(b')^2}`$ | $`\bar{E}`$ | $`\bar{p}`$ | $`\overline{\lvert p\rvert}`$ | $`\overline{T_*}`$ | $`\overline{E T_* - p^2}`$ |
|---|---|---|---|---|---|---|
| `256` | `0.0944841914` | `25.13274123` | `-8.88178e-16` | `12.56637061` | `-1.73472e-16` | `-157.9136704` |
| `512` | `0.0944841914` | `25.13274123` | `0` | `12.56637061` | `2.56739e-16` | `-157.9136704` |

*Table 16. Two opposite-sign sections ($`s = 0.8`$ and $`s = 0.8 + \pi`$) of the smooth compact $`H = +1`$, exact $`\mathbf{P} = \mathbf{J} = \mathbf{Q} = 0`$ ring initial data of Theorem 5.2(3) at $`R \in \{64, 256\}`$ and Gauss-Legendre radial orders $`n \in \{32, 64\}`$ per subinterval, compared against the straight-cylinder limit (`packet_301/raw/controls.json`, key `ring`, all `8` ring rows plus straight limit). Note the finite $`R`$ separation between flux $`f`$ and weighted angular momentum $`p`$ (converging together as $`R \to \infty`$), exact odd sign reversal of $`f, p`$ (and local vectors $`P, J, Q`$) between $`s = 0.8`$ and $`s = 0.8 + \pi`$ within $`\le 5.221 \times 10^{-16}`$, transverse degree/weight accuracy $`\le 1.414 \times 10^{-11}`$, deficit-identity accuracy $`\le 4.205 \times 10^{-14}`$, independent pure-stdlib polar recomputation accuracy $`\le 1.496 \times 10^{-13}`$, and `32`-vs-`64` inter-grid accuracy $`\le 5.871 \times 10^{-10}`$.*

| $`R`$ | $`n`$ | $`s`$ | Degree | $`E`$ | $`f`$ | $`p`$ | $`T_*`$ | $`\Delta`$ | $`\min D`$ |
|---|---|---|---|---|---|---|---|---|---|
| `64` | `32` | `0.8` | `1.00000000002` | `52.44381336` | `39.30076482` | `39.83190954` | `26.69198715` | `0.4360921098` | `0.9999866143` |
| `64` | `32` | `3.941592654` | `1.00000000002` | `52.44381336` | `-39.30076482` | `-39.83190954` | `26.69198715` | `0.4360921098` | `0.9999866143` |
| `64` | `64` | `0.8` | `1` | `52.44381336` | `39.30076482` | `39.83190954` | `26.69198715` | `0.4360921098` | `0.9999859337` |
| `64` | `64` | `3.941592654` | `1` | `52.44381336` | `-39.30076482` | `-39.83190954` | `26.69198715` | `0.4360921098` | `0.9999859337` |
| `256` | `32` | `0.8` | `1` | `51.6908566` | `38.97771945` | `39.11665599` | `26.40398865` | `0.1083785066` | `1` |
| `256` | `32` | `3.941592654` | `1` | `51.6908566` | `-38.97771945` | `-39.11665599` | `26.40398865` | `0.1083785066` | `1` |
| `256` | `64` | `0.8` | `1` | `51.6908566` | `38.97771945` | `39.11665599` | `26.40398865` | `0.1083785066` | `1` |
| `256` | `64` | `3.941592654` | `1` | `51.6908566` | `-38.97771945` | `-39.11665599` | `26.40398865` | `0.1083785066` | `1` |
| `limit` | `—` | `0.8` | `1` | `51.44488577` | `38.87851516` | `38.87851516` | `26.31214455` | `0` | `—` |

---

## 6. Tier III — Exclusions, Negative Controls, Curated Provenance, and `OPEN` Ledger

### 6.1 Explicit Exclusions and Preserved Negative Controls

1. **Package 298 (`packet_298/REJECTED.md`):**
   - Inward energy-flux momentum does **not** dictate the sign of work-center motion: in Theorem 2.2 they have strictly opposite signs, and even the $`t = 0`$ acceleration sign reverses when the tube Jacobian $`J_z`$ is dropped (Table 4).
   - Pointwise non-negativity of $`w`$ alone does not extend the trace barrier past $`d s^2 = 1`$: Theorem 2.1(1) provides an explicit smooth compact $`\mathcal{E} = P = 0`$ counterexample with $`V'(0) > 0`$ whenever $`d s^2 < 1`$.
   - Empty-center radial monotonicity fails under tangential deformation (Table 2, even at $`P = 0`$) and receives a central-pressure contribution $`\mathrm{tr}\,T^*(t, x_*)/d`$ after arrival at $`x_*`$.
   - Arbitrarily small reduced work $`W = O(L^{-d})`$ on a distant ring does **not** force small relative laboratory energy: on $`N = \mathbf{e}_1`$, lowering $`\Pi_2 = a/s - L^{-d} b(x/L)`$ yields exact $`P = 0`$, $`Q_3 = -\int b`$, $`\mathcal{E} = -a\int b + O(L^{-d})`$, and $`W = O(L^{-d})`$, so the lower bound on $`V`$ in Theorem 2.1(2) cannot be dropped from work localization alone.
   - An initial generator draft with the wrong sign $`+\sqrt{D}\,g^{0i}`$ for $`S`$ was rejected before sealing and fixed to $`-\sqrt{D}\,g^{0i}`$ (with signed componentwise verification now enforced before contractions); quadrature controls verify coefficients and identities, not finite-time nonlinear shell evolution.
2. **Package 299 (`packet_299/REJECTED.md`, `packet_299/CORRECTION.md`):**
   - A low global infimum $`\inf E = \lvert\mathbf{P}\rvert`$ alone would not exclude a local barrier; Theorem 3.1(3) constructs an explicit smooth descent path starting directly at any $`H = 1`$ datum, including an exact 13-budget-preserving path at $`b_* = E`$.
   - Naive $`\lambda^{-3}`$ momentum scaling would freeze $`\mathbf{Q}`$ inside the core, and momentum $`\mathbf{P}`$ cannot be replaced cheaply (its sharp floor $`\lvert\mathbf{P}\rvert`$ is built into Theorem 3.1); likewise, a non-zero tail's linear response cannot be ignored relative to quadratic exterior waves (hence the 14-copy kernel projection in Theorem 3.1(2), with rank loss `[13, 12, 7]` if charge channels or independent sites are removed).
   - Measuring signed axial charge $`Q_3`$ alone can miss cancelling internal motions; Theorem 3.2(2) uses the axis-free kinetic activity $`\Pi \cdot U`$. An erroneous extra $`\lvert\Pi\rvert^2/h`$ in an intermediate draft of $`\mathcal{R}`$ was caught on moving $`\Omega = 0.1`$ data ($`\ge 3.418 \times 10^{-5}`$, Table 5) and corrected prior to sealing (`CORRECTION.md`), dropping unproved strictness and $`S = 0`$ strengthening to $`E`$.
   - The stopped endpoint core ($`\Pi = 0`$) is **not** stationary ($`\dot{V}(0) < 0`$), the variation parameter $`\delta`$ is not dynamical time, and $`H`$ is a global topological integer that cannot be assigned to a subset without collar control.
3. **Package 300 (`packet_300/REJECTED.md`):**
   - Vanishing first variation along a single axis does not freeze $`\mathbf{q}`$: during the exact homoclinic excursion of Theorem 4.2(2), $`q_3 \equiv p`$ is pointwise constant while $`q_\perp`$ evolves nontrivially.
   - Positive single-axis (or even joint equatorial $`\lvert k p\rvert < 1`$) Hessian does not prevent out-of-equator instability (row 1 of Table 9, $`k = 0.5, p = 0.25`$, admits the exact homoclinic departure at fixed $`E, P, \mathbf{Q}`$). Conversely, a negative free $`P`$ equatorial Hessian ($`\lvert k p\rvert > 1`$, row 4, $`k = 2, p = 3`$) does not cause growth: full-sphere $`L^1`$ orbital control holds on smooth intervals.
   - Identical pointwise $`e, S`$ on a slice do not enforce identical subsequent trajectories (the homoclinic excursion matches the helix's $`e, S`$ everywhere), and a non-zero integrated current shift $`\mathcal{I}`$ does not imply local charge accumulation (accumulation is identically zero in every fixed interval, and flipping $`\sigma`$ flips half-area without flipping $`\mathcal{I}`$).
   - Periodic torus stability is never extrapolated to open space; Theorem 4.2(3)'s open-space realization holds on any preselected finite horizon $`[-T, T]`$ with horizon-dependent exterior preparation.
4. **Package 301 (`packet_301/REJECTED.md`):**
   - Neither Hopf invariant $`H`$, transverse degree $`n`$, nor flux sign $`\mathrm{sgn}\,S_l`$ determines the others: in Theorem 5.2(3), $`e^{-i\phi} \mapsto e^{+i\phi}`$ flips $`H`$ at fixed $`n`$, and $`\sigma \mapsto -\sigma`$ flips $`S_l`$ at fixed $`H, E, T`$, all with exact $`\mathbf{P} = \mathbf{J} = \mathbf{Q} = 0`$.
   - Arbitrarily fast phase spinning at $`O(1/R)`$ longitudinal gradient fails the thin-area transport bound of Theorem 5.1(2), and the linear conservation laws $`E_t + f_s = 0, p_t + (T_*)_s = 0`$ of Theorem 5.1(3) alone do not enforce $`E T_* - p^2 = -M^2`$ (Table 14 shows a two-wave solution with $`\langle E T_* - f p\rangle = 0`$ and indispensable endpoint term at $`T = 0.9`$, while Table 16 proves $`f \neq p`$ at finite $`R`$).
   - Equal norms $`\lvert c_s\rvert = \lvert c_t\rvert`$ do not eliminate the degree-one odd projection (row 5 of Table 13, perpendicular vectors, gives `+0.181241`), and Theorem 5.1(3) does **not** forbid closed patterns outside the stated tight-tube, bounded-energy, smooth-limit hypotheses, nor does zero initial mean tension imply time stationarity.
5. **Curated Primary-Archive Provenance (`PAPER_LXXX_PRIMARY_INPUTS.zip`):**
   - All `35` omitted source `SHA256SUMS` entries across Packages 298–301 (`FREEZE.md` and `REPRO.md` across Packages 298–301, `README.md` across Packages 298–300, `INPUTS.sha256`, `science/*`, and `source table`) are itemized by exact SHA-256 digest in `manifest.json`; all `35` clean verbatim top-level `.md` records and all `4` verbatim primary `raw/controls.json` certificates (`44` ZIP members total with `4` package `SHA256SUMS` and `manifest.json`) are bundled verbatim and verified byte-for-byte against the four sealed commits.

### 6.2 `OPEN` Ledger (Table 17)

*Table 17. Consolidated `OPEN` ledger across Packages 298–301 (`16` open problems; every primary archive path is verified present inside `PAPER_LXXX_PRIMARY_INPUTS.zip` with strict `open` polarity).*

| ID | Pkg | Status | Primary Archive Path | Open Problem Statement |
|---|---|---|---|---|
| `O298-1` | `298` | `open` | `packet_298/OPEN.md` | Determine whether the free closed-surface launch of Theorem 2.2 can dynamically radiate the negative relative laboratory energy $`\mathcal{E}_{\mathrm{out}} < 0`$ required by Theorem 2.1(1) after signal arrival at the center, leaving a positive-energy periodic core in $`d s^2 \ge 1`$ (measuring $`\int\rho`$, $`\int w`$, $`\int(q_3 - a/s)`$, $`\rho_\pm`$, and $`V`$ across nested growing flux-accounted windows). |
| `O298-2` | `298` | `open` | `packet_298/OPEN.md` | Extend the closed-surface evolution of Theorem 2.2 beyond $`n \le c\log R`$ cycles where inhomogeneous transverse bending instabilities may overtake radial drift; determine nonlinear saturation, regularity loss, topology change, long-time concentration, and the effect of finite-domain neutralizing outer fronts. |
| `O298-3` | `298` | `open` | `packet_298/OPEN.md` | In the fast-rotor regime $`d s^2 < 1`$ where the instantaneous trace sign does not obstruct, determine whether an admissible current admixture supports zero time-averaged stress without wall clamping; for $`\alpha > 0`$ (where Theorem 2.1(3) holds on smooth runs), test survival of the flat carrier, trace defect, and bending coefficient separately. |
| `O298-4` | `298` | `open` | `packet_298/OPEN.md` | Establish or refute uniform regularity and sublinear $`V(t)`$ growth for the free closed-surface launch, and test concentration at shrinking spatial scales (distinguishing comoving normal-profile preservation from full-window work concentration). |
| `O299-1` | `299` | `open` | `packet_299/OPEN.md` | Determine whether a quiet-boundary $`H = 1`$ core possesses genuine dynamical protection: test whether a free solution can maintain simultaneously bounded spatial size and area density $`B_*`$ with vanishing outer collar traction while meeting Theorem 3.2(2)'s finite-time activity bound and tracking collar Hopf flux (absence of a variational minimum does not rule out dynamical stability). |
| `O299-2` | `299` | `open` | `packet_299/OPEN.md` | Determine whether exact saturation of the resting virial floor $`2\langle\int\Pi \cdot U\rangle = E`$ ($`\mathcal{R} \equiv 0`$, i.e. $`B B^{\mathsf{T}} + (N \times \Pi)(N \times \Pi)^{\mathsf{T}} = e I`$ on $`T_N S^2`$ and $`\Pi = N_t`$ at all times) is compatible with localization, $`H \neq 0`$, and the full $`\mathcal{L}_0`$ PDE on a non-empty time interval. |
| `O299-3` | `299` | `open` | `packet_299/OPEN.md` | Determine the minimal descent cost under a fixed finite spatial radius of admissible perturbations or an explicit dynamical upper bound on $`B_*`$, and extend Theorem 3.1's exterior compensation beyond smooth tails, $`a = 0`$, and $`\alpha = 0`$ (controlling minimum radius and dynamical synchronization time). |
| `O299-4` | `299` | `open` | `packet_299/OPEN.md` | Determine the nonlinear evolution after releasing the stopped $`\Pi = 0`$ core produced at the endpoint of Theorem 3.1(3) ($`\lambda_* > 0`$, where $`\dot{V}(0) < 0`$ initially): distinguish singularity formation, onset of a new internal oscillation cycle, and escape of $`H`$ across the collar. |
| `O300-1` | `300` | `open` | `packet_300/OPEN.md` | Derive explicit quantitative lower bounds on the signal amplitude $`\eta`$ and horizon $`T`$ in Theorem 4.1(3) in terms of $`L, b`$ and a priori regularity bounds, and separate rigid core translation from genuine internal rearrangement using moving-center window probes. |
| `O300-2` | `300` | `open` | `packet_300/OPEN.md` | On the unstable side $`\lvert p\rvert < k`$ of the periodic equatorial helix, perturb with general non-co-symmetric local data at identical $`(E, P, \mathbf{Q})`$ to determine the fate of the exact homoclinic return (Theorem 4.2(2)) once spatial-internal symmetry is broken, including its passing spectrum and nonlinear mode exchange. |
| `O300-3` | `300` | `open` | `packet_300/OPEN.md` | Determine whether a finite-budget quiet-boundary open-space evolution can sustain a localized cycle with non-zero through-flow of the form of Theorem 4.2(2) after releasing the prepared exterior, and whether the mandatory internal activity of an $`H = 1`$ core (Theorem 3.2(2)) implies any non-cancelling per-cycle current. |
| `O300-4` | `300` | `open` | `packet_300/OPEN.md` | Establish global smooth existence (and higher-derivative control) for small perturbations of the $`\lvert p\rvert \ge k`$ equatorial helix controlled in $`L^1`$ by Theorem 4.2(1), extend the analysis to $`\alpha > 0`$, and classify general rotating periodic patterns beyond equatorial helices. |
| `O301-1` | `301` | `open` | `packet_301/OPEN.md` | Construct or rule out a free smooth periodic solution on a straight periodic cylinder with open transverse plane, transverse degree $`\lvert n\rvert = 1`$, zero total axial momentum, zero mean longitudinal tension, and strictly positive mean shape deficit (strictly above $`8\pi`$ per unit length by Theorems 5.1–5.2, also checking transverse stresses and radial work leakage). |
| `O301-2` | `301` | `open` | `packet_301/OPEN.md` | For unidirectional circulation near $`\lvert J_z\rvert/(R\mathcal{E}) \to 1/2`$, determine ring closure, intrinsic width selection, stability against mode exchange, curvature-induced radiative losses, and the role of power-law twist tails at curvature scale (Theorem 5.1(3) gives a necessary threshold, not existence). |
| `O301-3` | `301` | `open` | `packet_301/OPEN.md` | Obtain a uniform quantitative lower bound for the energy and shape-deficit gaps in Theorems 5.1(3) and 5.2(2), analyze loss of compactness (concentration, rapid oscillations, transverse splitting), and extend the degree-one rigidity classification to higher transverse degrees $`\lvert n\rvert > 1`$ where multi-part internal rearrangements are permitted. |
| `O301-4` | `301` | `open` | `packet_301/OPEN.md` | Analyze strong ring-axis deformation, long-lever-arm exterior angular-momentum compensation, multi-tube splitting, Hopf retention under changing window flux, concrete time evolution and exit timescale of the compact $`H = +1`$ slice of Theorem 5.2(3) on scales shorter than $`R`$, global smoothness, and extension to $`\alpha > 0`$. |

---
