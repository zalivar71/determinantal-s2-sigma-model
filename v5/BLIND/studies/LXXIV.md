# Study LXXIV

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. Local notation, section and equation numbers belong to this study. Verify the action and the exterior in each argument. The common starting point is [A–C](../base/CORE.md). References to original tables and computations describe the source edition. A missing line is marked below.

## 1. Action, Field Kinematics, Symbol Conventions, and Verification Architecture

All dynamical, variational, spectral, and topological results in this monograph refer strictly to the unmodified, potential-free determinantal $`S^2`$ sigma-model action on four-dimensional Minkowski spacetime $`\mathbb{R}^{1,3}`$ (flat signature $`-+++`$, $`c = 1`$) with fixed dimensionless parameter $`\alpha \ge 0`$:

```math
\mathcal{L}_\alpha(N, \partial N) = F_\alpha(1) - F_\alpha(D), \qquad F_\alpha(D) = \frac{\sqrt{D} + \alpha D}{1 + 2\alpha} = l_\alpha\sqrt{D} + \beta D, \qquad \beta = \frac{\alpha}{1 + 2\alpha} \in \bigl[0, \tfrac{1}{2}\bigr), \qquad l_\alpha = 1 - 2\beta,
```

where $`N : \mathbb{R}^{1,3} \to S^2 \subset \mathbb{R}^3`$ is a smooth unit-vector field ($`\lvert N\rvert = 1`$) and the tangent-plane determinant on $`T_N S^2`$ is

```math
C = I + V V^{\mathsf{T}} - N_t N_t^{\mathsf{T}}, \qquad V = (N_x, N_y, N_z), \qquad D = \det_{\tan}(C) = -\det(\eta + dN^{\mathsf{T}} dN) > 0.
```

Setting $`M = 2 F'_\alpha(D)\,\mathrm{adj}(C)`$, the canonical momentum, static energy density (at $`N_t = 0`$, where $`D = d = 1 + T_{\mathrm{gr}} + Y_{\mathrm{fl}} \ge 1`$, $`X = \sqrt{D} - 1`$), energy-flux / momentum density, spatial stress tensor, Noether $`SO(3)`$ charge density, spatial angular current, and pulled-back sphere area 2-form ($`\int_{S^2}\Omega = 4\pi`$) are

```math
\Pi = M N_t, \qquad w = F_\alpha(D) - F_\alpha(1) = X + \beta X^2, \qquad S_i = -\Pi \cdot N_i, \qquad T_{ij} = N_i \cdot M N_j + \delta_{ij}\mathcal{L}_\alpha,
```

```math
\mathbf{q} = N \times \Pi, \qquad \mathbf{j}_i = -N \times M N_i, \qquad F_{\mu\nu} = N \cdot (N_\mu \times N_\nu), \qquad B_{\mathrm{fl}, i} = \tfrac{1}{2}\epsilon_{ijk} F_{jk},
```

> [Line omitted in this extract.]

To eliminate every symbol collision across Sections 1–6, every section-local quantity carries an explicit disambiguated symbol:
- $`l_\alpha = 1 - 2\beta`$ is the global square-root weight, distinct from multipole order $`\ell_{\mathrm{m}} \ge 1`$ (Section 2) and level-set perimeter length $`L_{\mathrm{p}}`$ (Section 5).
- $`T_{\mathrm{gr}} = \lvert\nabla N\rvert^2`$ is the Dirichlet gradient-squared density, $`T_{ij}`$ is the spatial stress tensor, and $`\mathcal{T} = E - B_0 = -\int T_{zz}`$ is longitudinal tension (Sections 3–4).
- $`Y_{\mathrm{fl}} = \lvert B_{\mathrm{fl}}\rvert^2`$ is the 3D area-flux squared density (Section 2), $`Y_{\mathrm{sq}} = \int J^2`$ is the 2D squared-Jacobian functional (Section 3), $`Y_{\mathrm{rad}}`$ is the Lipschitz radial test vector field (Section 3), and $`Y_{\mathrm{lat}}`$ is the transformed latitude sublevel area (Section 5).
- $`b_{\mathrm{eq}} = 1 - m_3^2 = \sin^2 f`$ is the equatorial weight, $`b_1, b_2`$ are the principal-symbol ellipsoid volume-excess densities (Section 2), $`b_{\mathrm{cut}}`$ is the dimensionless cutoff radius (Section 3), and $`b_{\mathrm{log}}`$ is the logarithmic excision width (Section 4).
- $`\delta_{\mathrm{sp}} = 2\alpha s/(1 + 2\alpha s)`$ is the rank-one spectral coefficient (Section 2), $`\epsilon_{\mathrm{tw}} = \kappa/\sqrt{2\beta}`$ is the small-twist rescaling parameter (Section 3), and $`\delta_{\mathrm{sc}} = \sqrt{\beta}/k`$, $`e_{\mathrm{sc}} = \sqrt{\beta}\,k`$ are the sharp-turn rescaling parameters (Section 5).
- $`q_{\mathrm{sc}} = \sqrt{j_{\mathrm{sc}}^2 + e_{\mathrm{sc}} G_{\mathrm{lat}}}`$ is the rescaled area-gradient modulus (Section 5), distinct from Noether charge $`\mathbf{q}`$ and radial log-derivative $`q_x = \partial_x f`$ (Section 4); $`t_{\mathrm{log}} = \lvert\log\beta\rvert`$ and $`\eta_\beta = (\beta t_{\mathrm{log}})^{1/3}`$ are the next-order pitch parameters (Section 5), distinct from time $`t`$; $`H_{\mathrm{hopf}}`$ and $`H_{\mathrm{rel}}`$ denote Hopf degree and relative linkage, distinct from the linearized operator $`H_0`$ and helical bend second derivative $`\mathfrak{h}_\sigma`$.

Throughout this monograph, three epistemic tiers are strictly separated:
- **Tier I (Exact Continuum Theorems, Theorems 2.1–5.2):** Every spectral estimate, multipole-tail and gluing proof, transverse compactness and covariance optimization, radial-stress inequality, helical-bend second variation, logarithmic-capacity excision, coarea-isoperimetric sharp turn bound, next-order pitch-selection asymptotics, and translation-averaging linkage bound is proved cleanly from scratch strictly inside unmodified $`\mathcal{L}_\alpha`$ with complete hypotheses and limit orders.
> [Line omitted in this extract.]
- **Tier III (Exclusions, Negative Controls, and `OPEN` Ledger, Section 6 & Table 15):** Every rejected inference, boundary-excluded continuation row (`k = 51.2` in Package 276), negative control, and open analytical problem across Packages 274–277 is logged transparently with verified `packet_274..277/OPEN.md` archive paths inside `PAPER_LXXIV_PRIMARY_INPUTS.zip`.

---

<a id="p274"></a>
## 2. Relative-Frequency Ambiguity, Regularized Spectral Functional, Static Multipole Tail, and Classical Free-Infimum Binding (Package 274)

### Tier I — Exact Continuum Results

**Theorem 2.1 (Principal-Symbol Ellipsoids, Essential Spectrum, Opposite Quartic Divergences, Regularized Functional $`R(x)`$, and $`\alpha`$-Monotonicity):**
*Let $`N : \mathbb{R}^3 \to S^2`$ be a smooth localized static critical map of finite work $`W[N] = \int w\,d^3x`$ for unmodified $`\mathcal{L}_\alpha`$ ($`\alpha \ge 0`$, $`\beta = \alpha/(1 + 2\alpha) \in [0, 1/2)`$, $`l_\alpha = 1 - 2\beta`$), with uniform vacuum limit $`N(x) \to e_\infty`$ and exterior graph $`p = (N_1, N_2)`$ satisfying $`\partial^j p = O(r^{-2-j})`$ for all $`j \ge 0`$. Write $`V = dN`$, $`G = I + V V^{\mathsf{T}}`$, $`d = \det G = 1 + T_{\mathrm{gr}} + Y_{\mathrm{fl}} \ge 1`$, $`s = \sqrt{d}`$, $`r_{\mathrm{s}} = s - 1`$, $`M = 2 F'_\alpha(d) d G^{-1}`$, $`J_{\mathrm{cov}} = W''[N]`$, and $`A = M^{-1/2} J_{\mathrm{cov}} M^{-1/2}`$ (self-adjoint closure of the semibounded quadratic form in a smooth global orthonormal tangent frame on $`N^* T S^2`$, which exists because the equatorial gluing map lifts). Then:*

1. *(Principal symbols and essential spectrum.) In the second variation $`L_2 = \frac{1}{2}\langle\dot{h}, M\dot{h}\rangle - \frac{1}{2}\langle h, J_{\mathrm{cov}} h\rangle`$ (with zero single-time-derivative mixed term by velocity parity), replacing $`V \to V + \tau h k^{\mathsf{T}}`$ factors the determinant ratio as*

```math
\frac{\det(I + (V + \tau h k^{\mathsf{T}})(V + \tau h k^{\mathsf{T}})^{\mathsf{T}})}{\det G} = (1 + \tau h^{\mathsf{T}} G^{-1} V k)^2 + \tau^2 (h^{\mathsf{T}} G^{-1} h)(\lvert k\rvert^2 - K), \qquad K = (Vk)^{\mathsf{T}} G^{-1} Vk.
```

   *Differentiating $`F_\alpha(d)`$ adds a rank-one term with relative factor $`1 + 2 d F''_\alpha / F'_\alpha = \delta_{\mathrm{sp}} = 2\alpha s/(1 + 2\alpha s)`$, yielding the two pointwise principal squared speeds of $`A`$:*

```math
a_1(x, k) = \lvert k\rvert^2 - K, \qquad a_2(x, k) = \lvert k\rvert^2 - (1 - \delta_{\mathrm{sp}}) K, \qquad \delta_{\mathrm{sp}} = \frac{2\alpha s}{1 + 2\alpha s}.
```

   *(These are pointwise principal symbol eigenvalues, not a global diagonalization of $`A`$.) Both forms are uniformly elliptic for bounded $`V`$. Testing $`A - \omega^2`$ with plane waves localized in balls of radius $`R`$ at distance $`R^2`$ gives $`O_\omega(1/R) + o(1)`$ error, proving $`\sigma_{\mathrm{ess}}(A) = [0, \infty)`$; exterior positivity and local compact embedding exclude essential spectrum below $`0`$. Positivity of $`M`$ alone does not guarantee $`A \ge 0`$; any negative eigenvalues (growing modes) must be isolated separately via the Morse index before forming real frequency sums, and discrete box frequencies above $`0`$ cannot automatically certify bound states against the continuum threshold.*
2. *(Opposite quartic divergences and finite-part cutoff ambiguity.) For two concrete profiles $`N_1`$ ($`H_{\mathrm{hopf}} = 1`$) and $`N_2`$ ($`H_{\mathrm{hopf}} = 2`$) compared against vacuum $`A_0 = -\Delta I_2`$ via the vacuum-restored difference $`\Delta X = X_2 - 2 X_1 + X_0`$ (where $`2 X_1`$ represents two asymptotically independent units, not a finite-distance pair) in a common box of volume $`V_0`$ with identical boundary conditions, the unit-ellipsoid volumes $`d^{-1/2}`$ and $`\sqrt{\det(I + \delta_{\mathrm{sp}} V V^{\mathsf{T}})/d}`$ give the Weyl count*

```math
n_i(\Lambda) = \frac{U_i \Lambda^3}{6\pi^2} + o(\Lambda^3), \qquad U_i = 2 V_0 + \mathcal{V}_i, \qquad \mathcal{V} = \int (b_1 + b_2)\,d^3x, \qquad b_1 = s - 1, \qquad b_2 = \frac{s}{\sqrt{1 + \delta_{\mathrm{sp}} T_{\mathrm{gr}} + \delta_{\mathrm{sp}}^2 Y_{\mathrm{fl}}}} - 1.
```

   *Integrating $`\frac{1}{2}\omega\,dn`$ up to equal upper frequency $`\Lambda`$ versus up to equal mode count $`n_0(\Lambda)`$ (matching the vacuum count, whose pre-expansion quartic coefficient is $`\Delta[U_0^{4/3} U_i^{-1/3}]`$), taking $`\Lambda \to \infty`$ first and $`V_0 \to \infty`$ second (the limit order is essential), yields*

```math
\lim_{V_0\uparrow}\lim_{\Lambda\to\infty} \frac{16\pi^2}{\Lambda^4}\,\Delta S_{\mathrm{freq}} = \Delta\mathcal{V}, \qquad \lim_{V_0\uparrow}\lim_{\Lambda\to\infty} \frac{16\pi^2}{\Lambda^4}\,\Delta S_{\mathrm{count}} = -\frac{1}{3}\,\Delta\mathcal{V}.
```

   *Whenever $`\Delta\mathcal{V} \neq 0`$ (not postulated in advance for true critical maps), the two standard prescriptions diverge with opposite signs; even if $`\Delta\mathcal{V} = 0`$, the raw operator difference between $`(\sqrt{A_2}, \sqrt{A_0})`$ and $`(\sqrt{A_1}, \sqrt{A_1})`$ is unbounded because the first-order principal symbol of $`\sqrt{A_i}`$ differs on an open set. Moreover, replacing any smooth compactly supported monotone cutoff $`f(\omega/\Lambda)`$ by $`f + c\Lambda^{-4} g`$ ($`g`$ smooth strictly inside the decay interval) preserves monotonicity, pointwise limits, and all divergent terms while shifting the finite difference (taking $`V_0 \uparrow`$ second) by $`\frac{c\,\Delta\mathcal{V}}{4\pi^2}\int_0^\infty z^3 g(z)\,dz`$ — arbitrary whenever $`\Delta\mathcal{V} \neq 0`$. Even at $`\Delta\mathcal{V} = 0`$, permitting profile-weighted local windows inserting $`w/(2 + b_1 + b_2)`$ shifts the finite limit proportionally to $`\Delta W`$ whenever $`\Delta W \neq 0`$. Finally, classical $`\mathcal{L}_\alpha`$ specifies no universal cycle energy for unexcited modes.*
3. *(Unconditionally finite open-space spectral functional $`R(x)`$ and high-frequency asymptotics.) Assume $`A_i \ge 0`$ and let $`R_i(y) = (A_i + y)^{-1}`$ ($`y > 0`$). Using the resolvent identity $`R_i^3 - R_0^3 = -\sum_{j=1}^3 R_i^j(A_i - A_0) R_0^{4-j}`$, the weight $`w_0 = (1 + \lvert x_{\mathrm{sp}}\rvert^2)^{-1} \in L^2(\mathbb{R}^3)`$, and the uniform elliptic Hilbert–Schmidt bound $`\|w_0 \partial^a R_i(y)^k\|_{\mathrm{HS}} \le C\|w_0\|_2 y^{3/4 + \lvert a\rvert/2 - k}`$ ($`2k - \lvert a\rvert > 3/2`$, $`y \ge 1`$), the trace norm of $`R_i(y)^3 - R_0(y)^3`$ is $`O(y^{-3/2})`$. Hence the integral representation $`(A + x)^{-5/2} = \frac{8}{3\pi}\int_0^\infty t^{-1/2}(A + x + t)^{-3}\,dt`$ converges absolutely in trace norm for every $`x > 0`$, defining the exact mode-numbering-free functional*

```math
R(x) = \frac{3}{16}\,\mathrm{Tr}\Bigl[\bigl((A_2 + x)^{-5/2} - (A_0 + x)^{-5/2}\bigr) - 2\bigl((A_1 + x)^{-5/2} - (A_0 + x)^{-5/2}\bigr)\Bigr], \qquad \lim_{x\to\infty} x R(x) = \frac{\Delta\mathcal{V}}{32\pi^2},
```

   *(and similarly $`\mathrm{Tr}\,\Delta f(A)`$ for any smooth compactly supported band $`f`$ away from $`0`$), where normalizable zero modes contribute $`3/(16 x^{5/2})`$ each and freezing coefficients at scale $`y^{-1/2}`$ recovers the exact ellipsoid coefficient $`\frac{3}{16}\int (1 + \lvert k\rvert^2)^{-5/2} d^3k/(2\pi)^3 = (32\pi^2)^{-1}`$. Triple anti-differentiation in $`x`$ leaves an undetermined quadratic polynomial in $`x`$ and requires separate control of the $`x \downarrow 0`$ continuum threshold.*
4. *(Strict conformal-defect identity, $`\beta`$-monotonicity, and small $`\beta`$ branch criterion.) Writing $`V_1 = \int b_1`$, $`V_2 = \int b_2`$ for a single map and $`w = r_{\mathrm{s}} + \beta r_{\mathrm{s}}^2`$, $`D_{\mathrm{c}} = T_{\mathrm{gr}} - 2 r_{\mathrm{s}} = (\sigma_1^2 - \sigma_2^2)^2/(T_{\mathrm{gr}} + 2 + 2s) \ge 0`$, scale stationarity on any nontrivial smooth localized static critical map gives the strict identity*

```math
W - 2 V_1 = \int_{\mathbb{R}^3} \frac{1 + 2\beta r_{\mathrm{s}}}{s}\,D_{\mathrm{c}}\,d^3x > 0,
```

   *strictness following because $`D_{\mathrm{c}} \equiv 0`$ forces the leading complex stereographic harmonic multipole $`P`$ of Theorem 2.2 to obey $`(x\cdot x)\nabla P\cdot\nabla P + (2\ell_{\mathrm{m}} + 1) P^2 = 0`$, which would make $`x\cdot x`$ divide $`P`$, contradicting harmonicity. Along any differentiable static branch without boundary flux, $`W'(\beta) = \int r_{\mathrm{s}}^2`$, $`V_1 = W - \beta W'`$, and $`\frac{d}{d\beta}(W/\sqrt{\beta}) = (W - 2 V_1)/(2\beta^{3/2}) > 0`$. Even without attainment, rescaling trials by $`\sqrt{\beta}`$ gives $`W/\sqrt{\beta} = \int(R_\beta + R_\beta^2)`$ with $`R_\beta = \sqrt{\beta^2 + \beta T_{\mathrm{gr}} + Y_{\mathrm{fl}}} - \beta \ge \lvert B_{\mathrm{fl}}\rvert`$ non-decreasing in $`\beta`$ (since $`T_{\mathrm{gr}}^2 \ge 4 Y_{\mathrm{fl}}`$), so $`I_h(\beta)/\sqrt{\beta}`$ is non-decreasing and satisfies $`I_h(\beta)/\sqrt{\beta} \to \mu_h = \inf_{H=h}\int(\lvert B_{\mathrm{fl}}\rvert + \lvert B_{\mathrm{fl}}\rvert^2)`$ as $`\beta \downarrow 0`$ (with $`(\Delta I)/\sqrt{\beta} \to \mu_2 - 2\mu_1 \le 0`$). For **every** minimizing sequence with $`W/\sqrt{\beta} \to \mu_h`$ ($`h \neq 0`$), $`V_1/\sqrt{\beta} \to \mu_h/2`$. For the second branch ($`d_2 = 1 + \delta_{\mathrm{sp}} T_{\mathrm{gr}} + \delta_{\mathrm{sp}}^2 Y_{\mathrm{fl}}`$), the exact ratio*

```math
\frac{b_2}{r_{\mathrm{s}}} = \frac{1 - \delta_{\mathrm{sp}}}{\sqrt{d_2}}\,\frac{T_{\mathrm{gr}} + (1 + \delta_{\mathrm{sp}}) Y_{\mathrm{fl}}}{T_{\mathrm{gr}} + Y_{\mathrm{fl}}}\,\frac{s + 1}{s + \sqrt{d_2}}
```

   *proves the equivalence $`V_2 = o(\sqrt{\beta}) \iff \beta^{-1/2}\int_{d_2 \le K_{\mathrm{cut}}} r_{\mathrm{s}} \to 0`$ for every fixed $`K_{\mathrm{cut}} > 1`$. This holds on explicitly constructed diagonal nearly-minimizing families (and any family uniformly concentrated in finitely many balls of radius $`C_\varepsilon\sqrt{\beta}`$), yielding $`\mathcal{V}/\sqrt{\beta} \to \mu_h/2`$, while remaining open for arbitrary minimizing sequences; on the conformal stereographic trial $`L = c_{\mathrm{s}}\sqrt{2\beta}`$ ($`j = 16/[L^2(1 + \lvert x\rvert^2/L^2)^2]`$, $`V_1/W = c_{\mathrm{s}}^2/(1 + c_{\mathrm{s}}^2)`$), $`\lim A_{\mathrm{cf}} V_2/V_1 = [2\sin(\pi/8)]^{-1}`$ with $`A_{\mathrm{cf}} = (2\alpha(16/L^2)^2)^{1/8} \to \infty`$, showing an explicit $`\alpha^{1/8}`$ slow-decay control.*

**Theorem 2.2 (Mandatory First Harmonic Multipole and Strict Classical Free-Infimum Binding $`I_2(\beta) < 2 W[N_1]`$):**
*Let $`I_h(\beta)`$ be the static energy infimum over smooth maps $`N : \mathbb{R}^3 \to S^2`$ constant outside a compact set with Hopf degree $`H_{\mathrm{hopf}} = h`$ and vacuum limit $`e_\infty`$. Let $`N_1 : \mathbb{R}^3 \to S^2`$ be **any** smooth nontrivial static critical map of finite static work $`W[N_1]`$ for unmodified $`\mathcal{L}_\alpha`$ ($`\alpha \ge 0`$) with $`N_1(x) \to e_\infty`$ uniformly as $`\lvert x\rvert \to \infty`$, bounded first and second spatial derivatives outside a ball, and criticality against all local variations (existence, isolation, non-degeneracy, and stability of $`N_1`$ are not assumed; opposite Hopf sign follows by spatial reflection). Then:*

> [Line omitted in this extract.]

```math
p(x) = P(\partial)\lvert x\rvert^{-1} + o(r^{-\ell_{\mathrm{m}} - 1}), \qquad \nabla p(x) = \nabla P(\partial)\lvert x\rvert^{-1} + o(r^{-\ell_{\mathrm{m}} - 2})
```

   *(uniformly in angle, with $`P = (P_1, P_2)`$ a nonzero pair of real homogeneous harmonic polynomials of degree $`\ell_{\mathrm{m}}`$), or superpolynomial decay. The monopole $`\ell_{\mathrm{m}} = 0`$ is strictly forbidden by the conserved angular current $`\nabla\cdot(N_1 \times M\nabla N_1) = 0`$, whose sphere flux is identically zero whereas $`p = c/r + o(1/r)`$ produces nonzero limit flux $`-4\pi e_\infty \times (c, 0)`$. Superpolynomial decay is excluded by transforming $`s = \log r`$, $`y = r^{m + 1/2} p`$ ($`m \in \mathbb{Z}_{\ge 1}`$), where the spherical-harmonic multiplier $`(m^2 - (n + 1/2)^2)^2 + 2(m^2 + (n + 1/2)^2)\xi^2 + \xi^4`$ has a uniform half-integer spectral gap giving $`m\|y\| + \|r^{m+3/2}\nabla p\| \le C\|r^{m+5/2}\Delta p\|`$; sending $`m \to \infty`$ forces $`p \equiv 0`$ outside $`2R`$ and, by inward continuation across narrow small-jet annuli, forces $`N_1 \equiv e_\infty`$, contradicting nontriviality. Hence $`\ell_{\mathrm{m}} \ge 1`$ is strictly mandatory.*
2. *(Unscreened midplane gluing and strict free-infimum binding.) Assume further $`H_{\mathrm{hopf}}(N_1) = 1`$ (for general $`H_{\mathrm{hopf}}(N_1) = h`$, the same construction yields $`I_{2h}(\beta) < 2 W[N_1]`$, while Parts 1 and 3 hold for any smooth nontrivial critical map of this class). Place two identically oriented copies at $`0`$ and $`R n_{\mathrm{dir}}`$ ($`\lvert n_{\mathrm{dir}}\rvert = 1`$), with internal rotation $`\sigma \in \{+1, -1\}`$ of the second copy around $`e_\infty`$ (preserving $`H_{\mathrm{hopf}} = 2`$). Fix $`a > 0`$ so both exterior graphs lie in the disk of radius $`1/5`$ outside radius $`a`$, retain each core inside radius $`a`$, blend the partner graph via a smooth cutoff on $`[a, 2a]`$, and sum $`p_A + p_B`$ outside both balls of radius $`2a`$. Using criticality of $`N_1`$ up to each core boundary, cancelling each partner's quadratic self-work in the opposite half-space, and bounding nonlinear remainders by $`C(\lvert p\rvert^2 + \lvert\nabla p\rvert^2)(\lvert h\rvert^2 + \lvert\nabla h\rvert^2)`$ ($`\ell_{\mathrm{m}} \ge 1`$), Green's second identity on the midplane $`\Sigma = \{x \cdot n_{\mathrm{dir}} = R/2\}`$ gives*

```math
W_{\mathrm{pair}} - 2 W[N_1] = \int_\Sigma \bigl(p_B \cdot \partial_n p_A - p_A \cdot \partial_n p_B\bigr)\,dS + o(R^{-2\ell_{\mathrm{m}} - 1}) = -4\pi\,\sigma(-1)^{\ell_{\mathrm{m}}}\bigl[P_1(\partial)^2 + P_2(\partial)^2\bigr]\frac{1}{\lvert R n_{\mathrm{dir}}\rvert} + o(R^{-2\ell_{\mathrm{m}} - 1}).
```

   *If $`[P_1(\partial)^2 + P_2(\partial)^2]\lvert R n_{\mathrm{dir}}\rvert^{-1}`$ vanished identically over $`n_{\mathrm{dir}} \in S^2`$, then the homogeneous polynomial $`P_1^2 + P_2^2 = (P_1 + i P_2)(P_1 - i P_2)`$ would be divisible by $`q_{\mathrm{h}} = X^2 + Y^2 + Z^2`$; since $`q_{\mathrm{h}}`$ is irreducible over $`\mathbb{C}`$ (rank $`3 > 2`$), $`q_{\mathrm{h}}`$ would divide one of the harmonic factors $`P_1 \pm i P_2`$, contradicting orthogonality of harmonic polynomials to $`q_{\mathrm{h}}`$-multiples and reality of $`P \neq 0`$. Thus the leading coefficient is a nonzero spherical harmonic of even degree $`2\ell_{\mathrm{m}} \ge 2`$ with zero spherical mean: **even at fixed $`\sigma`$, varying $`n_{\mathrm{dir}}`$ yields both signs** (and $`\sigma \mapsto -\sigma`$ reverses the sign at every non-nodal direction). Selecting a negative direction, sufficiently large finite $`R`$, and far-field cutoff proves strictly*

```math
I_2(\beta) < 2 W[N_1].
```

   *In particular, at every $`\alpha > 0`$ where $`I_1(\beta)`$ is attained by such a smooth map, strictly $`I_2(\beta) < 2 I_1(\beta)`$ (without attainment, $`I_2 \le 2 I_1`$ always holds; this trial upper bound makes no claim regarding arbitrary $`H_{\mathrm{hopf}} = 2`$ saddle points, dynamical attraction, or monotone merger paths).*
3. *(Strict non-existence at $`\alpha = 0`$.) At $`\alpha = 0`$, the dilation derivative of $`\int(\sqrt{1 + T_{\mathrm{gr}} + Y_{\mathrm{fl}}} - 1)`$ at scale $`1`$ equals $`\int[s - 3 + (2 + T_{\mathrm{gr}})/s] \ge \int(s - 1) > 0`$ (using $`s \le 1 + T_{\mathrm{gr}}/2`$, justified by cutoffs via the multipole tail), ruling out any nontrivial static extremal of this class while $`I_h(0) = 0`$ by shrinking compact maps.*

### Tier II — Primary-JSON Verified Numerical Certificates (Package 274)

*Table 1. Local principal-symbol speed extrapolation and unit-volume ellipsoid quadrature (`packet_274/raw/symbol.json`, `12` `(x, y, α)` configurations). Coarse (`h = 0.01, 0.005`) and fine (`h = 0.005, 0.0025`) Richardson-extrapolated speed errors satisfy outward upper caps $`\le 4.458 \times 10^{-7}`$ and $`\le 2.937 \times 10^{-8}`$; spherical-quadrature volume errors on `n = 64` (`64 x 128`) satisfy $`\le 4.441 \times 10^{-16}`$ on both branches (`n = 32` vs `64` max diff $`\le 2.185 \times 10^{-13}`$), and every nontrivial point shows strictly opposite signs between equal-frequency (`> 0`) and equal-count (`< 0`) quartic coefficients.*

| $`\sigma_1`$ | $`\sigma_2`$ | $`\alpha`$ | Speed Err. I | Speed Err. II | Vol. I Err. (`n = 64`) | Vol. II Err. (`n = 64`) | Equal-Freq. Coeff. | Equal-Count Coeff. |
|---|---|---|---|---|---|---|---|---|
| `2` | `1` | `0` | `9.8967278817e-11` | `1.9411072749e-10` | `4.4408920985e-16` | `4.4408920985e-16` | `4.3245553203` | `-0.63741586188` |
| `0` | `0` | `0` | `1.2582194175e-09` | `1.1990408666e-10` | `0` | `0` | `0` | `0` |
| `1` | `0` | `0` | `4.2136316658e-10` | `1.8589907391e-10` | `2.2204460493e-16` | `2.2204460493e-16` | `0.82842712475` | `-0.21820256372` |
| `1` | `1` | `0` | `2.6844904077e-10` | `5.6173177221e-11` | `0` | `0` | `2` | `-0.41259894803` |
| `2` | `1` | `0.003095` | `4.2282810586e-10` | `4.4959136414e-10` | `4.4408920985e-16` | `4.4408920985e-16` | `4.1808674649` | `-0.62693788692` |
| `0` | `0` | `0.003095` | `1.2495476875e-09` | `3.108624469e-10` | `0` | `0` | `0` | `0` |
| `1` | `0` | `0.003095` | `4.4577738678e-07` | `2.9364162324e-08` | `2.2204460493e-16` | `4.4408920985e-16` | `0.82233049308` | `-0.21692050855` |
| `1` | `1` | `0.003095` | `5.4026512153e-09` | `3.4775426982e-10` | `0` | `0` | `1.9758382451` | `-0.40938981669` |
| `2` | `1` | `0.25` | `1.2584566722e-10` | `5.437416073e-10` | `4.4408920985e-16` | `0` | `2.5029169785` | `-0.47404398915` |
| `0` | `0` | `0.25` | `5.6818416638e-10` | `1.1546330558e-10` | `0` | `0` | `0` | `0` |
| `1` | `0` | `0.25` | `3.5945008081e-09` | `3.6107561385e-10` | `2.2204460493e-16` | `0` | `0.60342067738` | `-0.16828229066` |
| `1` | `1` | `0.25` | `1.9955959107e-10` | `1.661760729e-10` | `0` | `2.2204460493e-16` | `1.3333333333` | `-0.3131346694` |

*Table 2. Midplane leading-multipole Wronskian quadrature at unit separation along $`e_3`$ (`packet_274/raw/plane.json`, `n = 32, 64` radial Gauss nodes). Axial multipoles $`\ell_{\mathrm{m}} = 1, 2, 3`$ match exact $`-4\pi (-1)^{\ell_{\mathrm{m}}} (2\ell_{\mathrm{m}})!`$ (and opposite signs under internal $`\pi`$-rotation $`\sigma = -1`$) to true relative error $`\le 3.109 \times 10^{-15}`$; the transverse $`\ell_{\mathrm{m}} = 1`$ pair matches $`-8\pi`$ to relative error $`\le 2.221 \times 10^{-15}`$; the inclined nodal dipole ($`\cos^2\theta = 1/3`$) vanishes to $`\le 1.370 \times 10^{-14}`$ (`n = 32`) and $`\le 1.066 \times 10^{-14}`$ (`n = 64`).*

| $`n`$ | Axial $`\ell_{\mathrm{m}} = 1`$ | Axial $`\ell_{\mathrm{m}} = 2`$ | Axial $`\ell_{\mathrm{m}} = 3`$ | Rev. $`\ell_{\mathrm{m}} = 1`$ | Rev. $`\ell_{\mathrm{m}} = 2`$ | Rev. $`\ell_{\mathrm{m}} = 3`$ | Transverse Pair | Nodal Dipole |
|---|---|---|---|---|---|---|---|---|
| `32` | `25.132741229` | `-301.59289474` | `9047.7868423` | `-25.132741229` | `301.59289474` | `-9047.7868423` | `-25.132741229` | `1.3692750637e-14` |
| `64` | `25.132741229` | `-301.59289474` | `9047.7868423` | `-25.132741229` | `301.59289474` | `-9047.7868423` | `-25.132741229` | `1.0658141036e-14` |

*Table 3. Conformal stereographic trial profiles (`packet_274/raw/shape.json`, `16` rows, admissible non-extremal controls) across $`\alpha \in \{0.04, 0.003095, 10^{-4}, 10^{-6}\}`$, scale ratio $`c_{\mathrm{s}} \in \{1, 2\}`$, and radial Gauss grids `n = 64, 128`. Scale-stationarity residual $`\lvert W'\rvert`$ at $`c_{\mathrm{s}} = 1`$ satisfies $`\le 4.510 \times 10^{-13}`$ (without implying full criticality); `n = 64` vs `128` max true relative diff is $`\le 1.968 \times 10^{-6}`$; exact identities $`V_1 = 16\pi^2 L`$ and $`W = 16\pi^2 L(1 + c_{\mathrm{s}}^{-2})`$ hold on `n = 128` to relative error $`\le 3.978 \times 10^{-16}`$ and $`\le 5.768 \times 10^{-15}`$; slow $`\alpha^{1/8}`$ decay of $`V_2/V_1`$ is visible down to $`\alpha = 10^{-6}`$.*

| $`\alpha`$ | $`c_{\mathrm{s}}`$ | $`n`$ | $`W`$ | $`W'`$ (log-scale) | $`V_1`$ | $`V_2`$ | $`(V_1 + V_2)/W`$ |
|---|---|---|---|---|---|---|---|
| `0.04` | `1` | `64` | `85.957314652` | `-2.0261570199e-15` | `42.978657326` | `16.984800963` | `0.69759576055` |
| `0.04` | `1` | `128` | `85.957314652` | `4.5096218426e-13` | `42.978657326` | `16.984800963` | `0.69759576055` |
| `0.04` | `2` | `64` | `107.44664331` | `64.467985989` | `85.957314652` | `46.643145574` | `1.2341051906` |
| `0.04` | `2` | `128` | `107.44664331` | `64.467985989` | `85.957314652` | `46.643145574` | `1.2341051906` |
| `0.003095` | `1` | `64` | `24.771656538` | `-7.6327832943e-17` | `12.385828269` | `4.0973228049` | `0.66540366603` |
| `0.003095` | `1` | `128` | `24.771656538` | `1.2964369162e-13` | `12.385828269` | `4.0973228047` | `0.66540366602` |
| `0.003095` | `2` | `64` | `30.964570672` | `18.578742403` | `24.771656538` | `11.411890009` | `1.1685466894` |
| `0.003095` | `2` | `128` | `30.964570672` | `18.578742403` | `24.771656538` | `11.411890009` | `1.1685466894` |
| `0.0001` | `1` | `64` | `4.4660265074` | `2.1337098755e-16` | `2.2330132537` | `0.49766571728` | `0.61143366849` |
| `0.0001` | `1` | `128` | `4.4660265074` | `2.3801707133e-14` | `2.2330132537` | `0.49766572562` | `0.61143367035` |
| `0.0001` | `2` | `64` | `5.5825331343` | `3.3495198806` | `4.4660265074` | `1.3987172642` | `1.0505524339` |
| `0.0001` | `2` | `128` | `5.5825331343` | `3.3495198806` | `4.4660265074` | `1.3987172645` | `1.050552434` |
| `1e-06` | `1` | `64` | `0.44664686213` | `-5.5294310797e-18` | `0.22332343107` | `0.028224386051` | `0.56319172582` |
| `1e-06` | `1` | `128` | `0.44664686213` | `2.3400064438e-15` | `0.22332343107` | `0.028224330517` | `0.56319160149` |
| `1e-06` | `2` | `64` | `0.55830857766` | `0.3349851466` | `0.44664686213` | `0.079673671301` | `0.94270544013` |
| `1e-06` | `2` | `128` | `0.55830857766` | `0.3349851466` | `0.44664686213` | `0.079673657117` | `0.94270541472` |

---

<a id="p275"></a>
## 3. Helical Transverse Width Selection, Degree-2 Fusion Advantage, and Free-Closure Radial-Stress Obstruction (Package 275)

### Tier I — Exact Continuum Results

**Theorem 3.1 (Helical Transverse Energy, Scale Obstructions, Small-Twist Compactness, and Degree-2 Width Selection):**
*Consider static helical fields on the open transverse plane $`\mathbb{R}^2`$ with vacuum limit $`m_\infty = -e_3`$ and constant spatial twist $`N(x, y, z, t) = R_3(kz - \omega t) m(x, y)`$ in the spacelike regime $`\kappa^2 = k^2 - \omega^2 > 0`$ (rest frame $`\omega = 0`$, $`\lvert k\rvert = \kappa > 0`$, no axial symmetry assumed on $`m`$). Write $`J = m \cdot (m_x \times m_y)`$, $`T_{\mathrm{gr}} = \lvert\nabla m\rvert^2`$, $`b_{\mathrm{eq}} = 1 - m_3^2`$, $`Z_{\mathrm{tw}} = b_{\mathrm{eq}} + \lvert\nabla m_3\rvert^2`$, $`D_0 = 1 + T_{\mathrm{gr}} + J^2`$, $`D = D_0 + \kappa^2 Z_{\mathrm{tw}}`$, and*

```math
W_\kappa(m) = \int_{\mathbb{R}^2} \bigl[l_\alpha(\sqrt{D} - 1) + \beta(D - 1)\bigr]\,dx\,dy, \qquad I_n(\kappa) = \inf_{\deg m = n} W_\kappa(m) \qquad (n \in \mathbb{Z}_{>0}),
```

*(reflection gives $`-n`$). Then:*

1. *(Preimage geometry, budgets, and degenerate limits.) A regular colour preimage sheet is timelike iff $`dN\,\eta^{-1} dN^{\mathsf{T}} > 0`$ at rank $`2`$, giving $`D\lvert_{\mathrm{sheet}} = (1 + \sigma_1^2)(1 + \sigma_2^2)`$ (weaker condition $`D > 0`$ alone does not guarantee timelikeness, nor does a single regular colour sheet determine $`\sigma_1, \sigma_2`$ or tube width). In the rest frame ($`\mathbf{Q} = \mathbf{P} = 0`$), $`\int j_z^{(3)} = -\mathrm{sgn}(k)\,\partial_\kappa W_\kappa`$ and $`-\int T_{zz} = W_\kappa - \kappa\,\partial_\kappa W_\kappa`$ (derivatives at fixed $`m`$). Since $`D_0 \ge (1 + \lvert J\rvert)^2`$ and $`T_{\mathrm{gr}} \ge 2\lvert J\rvert`$, one has $`W_\kappa - 4\pi n \ge \beta\int(T_{\mathrm{gr}} - 2J + J^2 + \kappa^2 Z_{\mathrm{tw}})`$. At $`\kappa = 0`$, $`I_n(0) = 4\pi n`$ (unattained at $`\beta > 0`$; free conformal scale at $`\beta = 0`$). At $`\beta = 0, \kappa > 0`$, the dilation derivative is $`\ge \sqrt{1 + \kappa^2 b_{\mathrm{eq}}} - 1 > 0`$ on nontrivial maps (excluding dilation-admissible equilibria) while $`I_n(\kappa) = 4\pi n`$ by shrinking compact $`J \ge 0`$ maps. At $`\beta > 0, \kappa > 0`$, the Cauchy bound $`\sqrt{Y_{\mathrm{sq}} U_{\mathrm{eq}}} \ge \int\lvert J\rvert\sqrt{b_{\mathrm{eq}}} \ge n\int_{S^2}\sin f\,d\Omega = \pi^2 n`$ ($`U_{\mathrm{eq}} = \int b_{\mathrm{eq}}`$, $`Y_{\mathrm{sq}} = \int J^2`$) separates both $`U_{\mathrm{eq}}`$ and $`Y_{\mathrm{sq}}`$ above and away from zero on bounded budgets.*
2. *(Small-twist compactness, degree-1 divergence, and degree-2 width selection.) Fix any $`\beta \in (0, 1/2)`$ and let $`\kappa \downarrow 0`$. Setting $`\epsilon_{\mathrm{tw}} = \kappa/\sqrt{2\beta}`$ and $`y = \sqrt{\epsilon_{\mathrm{tw}}}\,x`$, redefine $`T_{\mathrm{gr}}, J, U_{\mathrm{eq}}, Y_{\mathrm{sq}}`$ and gradients with respect to $`y`$ (with $`G_{\mathrm{lat}} = \lvert\nabla_y m_3\rvert^2`$), so that $`D_0 = 1 + \epsilon_{\mathrm{tw}} T_{\mathrm{gr}} + \epsilon_{\mathrm{tw}}^2 J^2`$ and $`D = D_0 + \kappa^2(b_{\mathrm{eq}} + \epsilon_{\mathrm{tw}} G_{\mathrm{lat}})`$. This yields the exact identity*

```math
\frac{W_\kappa(m) - 4\pi n}{\beta\,\epsilon_{\mathrm{tw}}} = \underbrace{\frac{l_\alpha}{\beta\,\epsilon_{\mathrm{tw}}^2}\int\bigl(\sqrt{D_0} - 1 - \epsilon_{\mathrm{tw}} J\bigr) + \frac{1}{\epsilon_{\mathrm{tw}}}\int(T_{\mathrm{gr}} - 2 J)}_{\mathcal{R} \ge 0} + Y_{\mathrm{sq}} + \int a_\epsilon\bigl(b_{\mathrm{eq}} + \epsilon_{\mathrm{tw}} G_{\mathrm{lat}}\bigr), \qquad a_\epsilon = 2\beta + \frac{2 l_\alpha}{\sqrt{D} + \sqrt{D_0}} \in [2\beta, 1].
```

   *On any sequence with $`W_\kappa - 4\pi n = O(\kappa)`$, $`U_{\mathrm{eq}}`$ and $`Y_{\mathrm{sq}}`$ remain bounded, $`\int(T_{\mathrm{gr}} - 2J) \to 0`$, and $`\int b_{\mathrm{eq}} J = 8\pi n/3`$ forces a uniform lower bound on $`\int b_{\mathrm{eq}}^2`$, which by 2D tile interpolation yields after translation a nontrivial local $`L^2`$ limit satisfying $`\Delta m = -2 m_{y_1} \times m_{y_2}`$ in distributions (by divergence-form weak continuity of minors) and hence a smooth rational holomorphic map $`w(z)`$ of degree $`1 \le d \le n`$ with pole of order $`\ge 2`$ at $`\infty`$ (forced by $`U_{\mathrm{eq}} < \infty`$). This immediately rules out $`n = 1`$, proving*

```math
I_2(\kappa) = 8\pi + 4\pi^2\sqrt{\beta}\,\kappa + o(\kappa), \qquad \frac{I_1(\kappa) - 4\pi}{\kappa} \longrightarrow +\infty \qquad (\kappa \downarrow 0),
```

   *(while $`I_1(\kappa) \to 4\pi`$ with $`I_1 - 4\pi = O(\kappa\lvert\log\kappa\rvert)`$ via cut-off conformal trials). For $`n = 2`$, every limit has full degree $`2`$ and reduces up to translation, scaling, and pole inversion to $`w = z^2 + c`$ (explicitly allowing two-centre splitting!), where $`Y_c = 8\int \lvert w - c\rvert g^2\,d^2w`$ and $`U_c = \frac{1}{2}\int \lvert w\rvert^2 g\lvert w - c\rvert^{-1}\,d^2w`$ ($`g = 4/(1 + r^2)^2`$). Since the circular mean of $`\log\lvert w - c\rvert`$ equals $`\log\max(r, \lvert c\rvert)`$, Jensen's inequality gives $`Y_c/Y_0 \ge \mathbb{E}_1 M`$ and $`U_c/U_0 \ge \mathbb{E}_2 M^{-1}`$ ($`M(r) = \max(1, \lvert c\rvert/r)`$, probability densities proportional to $`r^2 g^2 dr`$ and $`r^2 g\,dr`$). Because both $`g`$ and $`M`$ are decreasing, positive covariance gives $`\mathbb{E}_1 M \ge \mathbb{E}_2 M`$ and Cauchy yields $`(Y_c/Y_0)(U_c/U_0) \ge (\mathbb{E}_2 M)(\mathbb{E}_2 M^{-1}) \ge 1`$, strictly $`> 1`$ whenever $`c \neq 0`$. At $`c = 0`$, $`Y_0 = 8\pi^2`$, $`U_0 = \pi^2`$, unique optimal rescaled scale $`s_* = 8^{1/4}`$, selecting on every sequence with cost $`W_\kappa = I_2(\kappa) + o(\kappa)`$ the physical profile $`w = ((x_1 + i x_2)/L)^2`$ with equator radius*

```math
L = \frac{2\beta^{1/4}}{\sqrt{\kappa}}, \qquad \frac{\sqrt{U_{\mathrm{phys}}}}{\pi} \sim L, \qquad \partial_\kappa W_\kappa \longrightarrow 4\pi^2\sqrt{\beta}, \qquad -\int T_{zz} = 8\pi + o(\kappa),
```

   *and strict fusion advantage $`I_2(\kappa) < 2 I_1(\kappa)`$ at sufficiently small common $`\kappa`$ (comparing one degree-2 helical plane against two independent degree-1 helical planes at the same $`\kappa`$, without assuming a mechanism maintaining equal $`k`$ during decay, and without claiming existence of a smooth finite $`\kappa`$ minimizer).*

**Theorem 3.2 (Free-Closure Radial-Stress Obstruction and Asymptotically Exact Degree-2 Ring Closure):**
*Consider smooth finite-energy rest configurations ($`\Pi = 0`$) in open $`\mathbb{R}^3`$:*

1. *(Curved-tube kinematics and compactly supported radial-stress bound.) Along a smooth injective tube $`x = \gamma(s) + u_i e_i`$ ($`h_{\mathrm{t}} = 1 - K\cdot u > 0`$), the longitudinal derivative in the orthonormal frame is $`V_{\mathrm{ax}} = h_{\mathrm{t}}^{-1}(\partial_s - \tau\partial_\theta) N`$ (showing geometric torsion $`\tau`$ combines gauge-covariantly with phase rate $`\chi' - n\tau`$). For any smooth rest map constant outside the torus $`A = \{(\rho - R)^2 + z^2 \le a^2\}`$ ($`a < R`$, arbitrary $`\varphi`$-dependence) having meridional degree $`n \neq 0`$ on every disk, concavity of $`F_\alpha`$ gives $`0 \le X_{\mathrm{ax}} F'_\alpha(D) \le w - w_0`$ and hence*

```math
16\pi^2\lvert n\rvert - \frac{E}{R - a} \le E_R = -\int T_{\hat\varphi\hat\varphi}\,d\xi\,dz\,d\varphi = -\left.\frac{d}{dt}\int e_\rho \cdot S\,d^3x\right|_0 \le \frac{E}{R - a}.
```

2. *(General-tail radial-stress obstruction without symmetry or compact support.) For **any** smooth finite-energy rest map on $`\mathbb{R}^3`$ (arbitrary exterior tail, no axial symmetry, no $`H_{\mathrm{hopf}}`$ assumption), let $`A = \{d \le a\}`$, $`E_{\mathrm{out}} = \int_{A^c} w\,d^3x`$, and measure the actual unsigned meridional area $`\mathcal{A} = \int_A \lvert N \cdot (N_\rho \times N_z)\rvert\,d\rho\,dz\,d\varphi`$. Testing spatial momentum conservation with the Lipschitz vector field $`Y_{\mathrm{rad}} = (x, y, 0)/\max(\rho, R - a)`$ (using $`\lvert T_{vv}\rvert \le w`$ in every unit direction and $`T_{\hat\varphi\hat\varphi} \le w - 2 w_0`$ on $`A`$) yields*

```math
\left.\frac{d}{dt}\int Y_{\mathrm{rad}} \cdot S\,d^3x\right|_0 = \int \nabla Y_{\mathrm{rad}} : T\,d^3x \le \frac{E + E_{\mathrm{out}}}{R - a} - 2\mathcal{A}.
```

   *For any smooth static equilibrium, the left-hand side vanishes; hence any static ring with $`\mathcal{A} \ge 16\pi^2 - o(1)`$, $`a = o(R)`$, and $`E_{\mathrm{out}} = o(R)`$ requires at least double the transverse topological energy per unit length, $`E \ge (32\pi^2 - o(1)) R`$ (whereas thick tori, heavy exterior tails, or moving rings remain outside this obstruction). (The spatial stress inequality $`\int \nabla Y_{\mathrm{rad}} : T\,d^3x \le (E + E_{\mathrm{out}})/(R - a) - 2\mathcal{A}`$ holds unconditionally on the rest slice as a spatial conservation test, while equating it to the global momentum derivative $`\left.\frac{d}{dt}\int Y_{\mathrm{rad}}\cdot S\,d^3x\right|_0`$ requires regular evolution with flux control or the limit of cut-off momentum tests.)*
3. *(Asymptotically exact degree-2 helical ring closure.) On circular helical maps $`N = R_3(m\varphi) u(\xi, z)`$ supported in the thin torus $`d \le a`$ with $`a/R \to 0`$, fixed $`m \in \mathbb{Z}\setminus\{0\}`$, fixed $`\beta \in (0, 1/2)`$, meridional degree $`+2`$ (hence $`H_{\mathrm{hopf}} = 2m`$ in orientation $`(x, y, z)`$), barycentric radius $`R = \int\rho w_0/\int w_0`$ (enforcing $`\int\xi w_0 = 0`$), and $`\kappa = \lvert m\rvert/R`$, concavity of $`F_\alpha`$ proves the exact lower bound*

```math
\liminf_{R\to\infty}\bigl(E - 16\pi^2 R\bigr) \ge 8\pi^3\sqrt{\beta}\,\lvert m\rvert,
```

   *attained asymptotically with equality by smooth spliced trials ($`L = 2\beta^{1/4}/\sqrt{\kappa}`$, $`h_* = \frac{3}{4} R^{0.85}`$, $`\pi - f = 2\arctan[(L/d)^2\chi(d/h_*)]`$ on $`[h_*, 2h_*]`$, $`\psi = 2\theta + m\varphi`$), which carry limiting meridional axial current $`-\mathrm{sgn}(m) 4\pi^2\sqrt{\beta}`$ (reversing under $`m \mapsto -m`$ at identical energy, radial force, and zero $`\mathbf{Q}, \mathbf{P}`$) and opposing radial stress integral $`E_R = -\left.\frac{d}{dt}\int e_\rho \cdot S\,d^3x\right|_0 \to +16\pi^2 > 0`$ (so the global radial momentum derivative is $`-E_R \to -16\pi^2 < 0`$). Thus the transverse fusion bonus is compatible with initial inward radial acceleration at $`t = 0`$ (without claiming subsequent nonlinear evolution or later collapse).*

### Tier II — Primary-JSON Verified Numerical Certificates (Package 275)

*Table 4. Split-centre degree-2 rational family $`w = z^2 + c`$ (`packet_275/raw/shapes.json`, `8` rows, `N = 48, 96`). At $`c = 0`$, $`U_0 = \pi^2`$, $`Y_0 = 8\pi^2`$, $`P_{\mathrm{sh}} = Y_{\mathrm{sq}} U_{\mathrm{eq}}/(8\pi^4) = 1`$, and $`s_* = 8^{1/4}`$ hold to relative error $`\le 2.221 \times 10^{-15}`$; `N = 48` vs `96` max true relative diff is $`\le 8.243 \times 10^{-8}`$; every split centre $`c > 0`$ satisfies $`P_{\mathrm{sh}} \ge 1.3376 > 1`$, while $`U_{\mathrm{eq}}(c = 2) < U_{\mathrm{eq}}(0)`$ confirms that $`U_{\mathrm{eq}}`$ alone cannot select $`c = 0`$.*

| $`N`$ | $`c`$ | $`\int J`$ | $`U_{\mathrm{eq}}`$ | $`Y_{\mathrm{sq}}`$ | $`P_{\mathrm{sh}} = Y_{\mathrm{sq}} U_{\mathrm{eq}}/(8\pi^4)`$ | Optimal Scale $`s_*`$ |
|---|---|---|---|---|---|---|
| `48` | `0` | `25.132741229` | `9.8696044011` | `78.956835209` | `1` | `1.6817928305` |
| `48` | `0.5` | `25.132741229` | `10.285520957` | `101.34947304` | `1.3376987171` | `1.771735146` |
| `48` | `1` | `25.132741229` | `10.474120845` | `152.16411419` | `2.045221477` | `1.9523094905` |
| `48` | `2` | `25.132741201` | `9.3736900352` | `276.73860645` | `3.3288242017` | `2.3309866719` |
| `96` | `0` | `25.132741229` | `9.8696044011` | `78.956835209` | `1` | `1.6817928305` |
| `96` | `0.5` | `25.132741229` | `10.285520957` | `101.34947304` | `1.3376987171` | `1.771735146` |
| `96` | `1` | `25.132741229` | `10.474120845` | `152.16411419` | `2.045221477` | `1.9523094905` |
| `96` | `2` | `25.132741229` | `9.3736900323` | `276.73862926` | `3.3288244751` | `2.3309867201` |

*Table 5. Degree-1 cutoff axial versus lateral rotational inertia at $`\alpha = 0.003095`$ (`packet_275/raw/inertia.json`, `6` rows, `N = 48, 96`). Grid discrepancy (`N = 48` vs `96`) satisfies $`\le 1.063 \times 10^{-15}`$ and matches the closed-form analytical integral to true relative error $`\le 4.072 \times 10^{-15}`$, confirming the factor-of-two ratio between full axial inertia and half-axial coefficient $`I_{\mathrm{ax}}/2`$ as cutoff radius $`b_{\mathrm{cut}}`$ grows.*

| $`N`$ | $`\alpha`$ | $`b_{\mathrm{cut}}`$ | Axial Inertia | Lateral Inertia | $`I_{\mathrm{ax}}/2`$ |
|---|---|---|---|---|---|
| `48` | `0.003095` | `2` | `10.217875025` | `7.5192789432` | `5.1089375126` |
| `48` | `0.003095` | `4` | `23.827060751` | `38.424711895` | `11.913530376` |
| `48` | `0.003095` | `8` | `40.135357667` | `181.07036895` | `20.067678834` |
| `96` | `0.003095` | `2` | `10.217875025` | `7.5192789432` | `5.1089375126` |
| `96` | `0.003095` | `4` | `23.827060751` | `38.424711895` | `11.913530376` |
| `96` | `0.003095` | `8` | `40.135357667` | `181.07036895` | `20.067678834` |

*Table 6. Straight degree-2 helical tube (`k = +1/R`) and smoothly spliced closed ring (`m = ±1`, $`H_{\mathrm{hopf}} = 2m`$) quadratures (`packet_275/raw/tests.json`, all `36` rows across `N = 48, 96`, $`\alpha \in \{0.04, 0.003095\}`$, $`R \in \{64, 256, 1024\}`$). Scaled excess $`C_{\mathrm{tw}} = R(W - 8\pi)/(4\pi^2\sqrt{\beta}) \to 1`$ as $`R \to \infty`$, longitudinal tension $`\mathcal{T}`$ (or ring radial derivative $`E_R/(2\pi)`$) approaches $`8\pi \approx 25.132741229 > 0`$, `N = 48` vs `96` max true relative diff is $`\le 6.240 \times 10^{-10}`$ across all quadrature integrals, and $`m = +1`$ vs $`m = -1`$ satisfies exact current antisymmetry and energy/tension equality to FP64 precision (`0` discrepancy).*

| $`N`$ | $`\alpha`$ | $`R`$ | Support (`m`) | $`L`$ | $`\int J`$ | $`W`$ / length | $`C_{\mathrm{tw}}`$ | Axial Current $`j_3`$ | Tension $`\mathcal{T}`$ | $`\min D`$ |
|---|---|---|---|---|---|---|---|---|---|---|
| `48` | `0.04` | `64` | `straight` | `7.0190614024` | `25.132741229` | `25.251604033` | `1.0012628222` | `-7.6166102775` | `25.132594497` | `1.0000000005` |
| `48` | `0.04` | `64` | `1` | `7.0190614024` | `25.132741229` | `25.285643491` | `1.2880004948` | `-7.4193442889` | `25.166667016` | `1` |
| `48` | `0.04` | `64` | `-1` | `7.0190614024` | `25.132741229` | `25.285643491` | `1.2880004948` | `7.4193442889` | `25.166667016` | `1` |
| `48` | `0.04` | `256` | `straight` | `14.038122805` | `25.132741229` | `25.162428895` | `1.000318185` | `-7.6024466747` | `25.132731837` | `1.0000000001` |
| `48` | `0.04` | `256` | `1` | `14.038122805` | `25.132741229` | `25.167377639` | `1.1670648473` | `-7.5174733329` | `25.137779423` | `1` |
| `48` | `0.04` | `256` | `-1` | `14.038122805` | `25.132741229` | `25.167377639` | `1.1670648473` | `7.5174733329` | `25.137779423` | `1` |
| `48` | `0.04` | `1024` | `straight` | `28.07624561` | `25.132741229` | `25.140161376` | `1.000079709` | `-7.5988353731` | `25.132740638` | `1` |
| `48` | `0.04` | `1024` | `1` | `28.07624561` | `25.132741229` | `25.140878207` | `1.0966934357` | `-7.5625986008` | `25.133475316` | `1` |
| `48` | `0.04` | `1024` | `-1` | `28.07624561` | `25.132741229` | `25.140878207` | `1.0966934357` | `7.5625986008` | `25.133475316` | `1` |
| `48` | `0.003095` | `64` | `straight` | `3.768036897` | `25.132741229` | `25.166964712` | `1.0003549422` | `-2.1910238456` | `25.132729965` | `1.0000000009` |
| `48` | `0.003095` | `64` | `1` | `3.768036897` | `25.132741229` | `25.169842376` | `1.084469271` | `-2.180666169` | `25.135420264` | `1` |
| `48` | `0.003095` | `64` | `-1` | `3.768036897` | `25.132741229` | `25.169842376` | `1.084469271` | `2.180666169` | `25.135420264` | `1` |
| `48` | `0.003095` | `256` | `straight` | `7.536073794` | `25.132741229` | `25.141294843` | `1.0000910421` | `-2.1899205042` | `25.132740466` | `1.0000000002` |
| `48` | `0.003095` | `256` | `1` | `7.536073794` | `25.132741229` | `25.141708851` | `1.048497063` | `-2.1843677139` | `25.133150904` | `1` |
| `48` | `0.003095` | `256` | `-1` | `7.536073794` | `25.132741229` | `25.141708851` | `1.048497063` | `2.1843677139` | `25.133150904` | `1` |
| `48` | `0.003095` | `1024` | `straight` | `15.072147588` | `25.132741229` | `25.134879487` | `1.0000229283` | `-2.1896259377` | `25.13274118` | `1` |
| `48` | `0.003095` | `1024` | `1` | `15.072147588` | `25.132741229` | `25.134939205` | `1.027952135` | `-2.1869922712` | `25.132801646` | `1` |
| `48` | `0.003095` | `1024` | `-1` | `15.072147588` | `25.132741229` | `25.134939205` | `1.027952135` | `2.1869922712` | `25.132801646` | `1` |
| `96` | `0.04` | `64` | `straight` | `7.0190614024` | `25.132741229` | `25.251604033` | `1.0012628222` | `-7.6166102775` | `25.132594497` | `1` |
| `96` | `0.04` | `64` | `1` | `7.0190614024` | `25.132741229` | `25.285643491` | `1.2880004948` | `-7.4193442889` | `25.166667016` | `1` |
| `96` | `0.04` | `64` | `-1` | `7.0190614024` | `25.132741229` | `25.285643491` | `1.2880004948` | `7.4193442889` | `25.166667016` | `1` |
| `96` | `0.04` | `256` | `straight` | `14.038122805` | `25.132741229` | `25.162428895` | `1.000318185` | `-7.6024466747` | `25.132731837` | `1` |
| `96` | `0.04` | `256` | `1` | `14.038122805` | `25.132741229` | `25.167377639` | `1.1670648473` | `-7.5174733329` | `25.137779423` | `1` |
| `96` | `0.04` | `256` | `-1` | `14.038122805` | `25.132741229` | `25.167377639` | `1.1670648473` | `7.5174733329` | `25.137779423` | `1` |
| `96` | `0.04` | `1024` | `straight` | `28.07624561` | `25.132741229` | `25.140161376` | `1.000079709` | `-7.5988353731` | `25.132740638` | `1` |
| `96` | `0.04` | `1024` | `1` | `28.07624561` | `25.132741229` | `25.140878207` | `1.0966934357` | `-7.5625986008` | `25.133475316` | `1` |
| `96` | `0.04` | `1024` | `-1` | `28.07624561` | `25.132741229` | `25.140878207` | `1.0966934357` | `7.5625986008` | `25.133475316` | `1` |
| `96` | `0.003095` | `64` | `straight` | `3.768036897` | `25.132741229` | `25.166964712` | `1.0003549422` | `-2.1910238456` | `25.132729965` | `1` |
| `96` | `0.003095` | `64` | `1` | `3.768036897` | `25.132741229` | `25.169842376` | `1.084469271` | `-2.180666169` | `25.135420264` | `1` |
| `96` | `0.003095` | `64` | `-1` | `3.768036897` | `25.132741229` | `25.169842376` | `1.084469271` | `2.180666169` | `25.135420264` | `1` |
| `96` | `0.003095` | `256` | `straight` | `7.536073794` | `25.132741229` | `25.141294843` | `1.0000910421` | `-2.1899205042` | `25.132740466` | `1` |
| `96` | `0.003095` | `256` | `1` | `7.536073794` | `25.132741229` | `25.141708851` | `1.048497063` | `-2.1843677139` | `25.133150904` | `1` |
| `96` | `0.003095` | `256` | `-1` | `7.536073794` | `25.132741229` | `25.141708851` | `1.048497063` | `2.1843677139` | `25.133150904` | `1` |
| `96` | `0.003095` | `1024` | `straight` | `15.072147588` | `25.132741229` | `25.134879487` | `1.0000229283` | `-2.1896259377` | `25.13274118` | `1` |
| `96` | `0.003095` | `1024` | `1` | `15.072147588` | `25.132741229` | `25.134939205` | `1.0279521343` | `-2.1869922712` | `25.132801646` | `1` |
| `96` | `0.003095` | `1024` | `-1` | `15.072147588` | `25.132741229` | `25.134939205` | `1.0279521343` | `2.1869922712` | `25.132801646` | `1` |

---

<a id="p276"></a>
## 4. Helical Bend-Response Descent Criterion, Axis-Invariant Dispersion Splitting, and Pointwise Colour-Fibre Pinning Failure (Package 276)

### Tier I — Exact Continuum Results

**Theorem 4.1 (Exact Helical-Bend Second Variation, Tensionless Angular-Momentum Flux Descent Criterion, and Large-Ring Instability):**
*Let $`N(x, z) = R_3(kz) m(x)`$ be a smooth localized static helical field at rest ($`\Pi = 0`$, $`m_\infty = -e_3`$, open axis or period $`L_z`$ with $`p L_z, k L_z \in 2\pi\mathbb{Z}`$, rapid spatial decay justifying integration by parts). In co-rotated tangent coordinates write $`K = e_3 \times m`$, $`W_{\mathrm{tw}} = k K`$, $`m_i = \partial_i m`$, $`C = I + \sum_{i=1,2} m_i m_i^{\mathsf{T}} + W_{\mathrm{tw}} W_{\mathrm{tw}}^{\mathsf{T}}`$, $`M = 2 F'_\alpha(D)\,\mathrm{adj}(C)`$, $`C_z = \partial_{W_{\mathrm{tw}}}^2 w`$, and define the per-unit-length integrals*

```math
E = \int w, \qquad B_0 = \int W_{\mathrm{tw}} \cdot M W_{\mathrm{tw}}, \qquad \mathcal{T} = E - B_0 = -\int T_{zz}, \qquad V_{\mathrm{tr}} = \frac{1}{2}\int (T_{11} + T_{22}),
```

```math
A = \int (x_1 T_{2z} - x_2 T_{1z}), \qquad (D_m, D_s) = \frac{1}{2}\int r^2 \bigl(W_{\mathrm{tw}} \cdot M W_{\mathrm{tw}},\, W_{\mathrm{tw}} \cdot C_z W_{\mathrm{tw}}\bigr),
```

*where $`T_{iz} = m_i \cdot M W_{\mathrm{tw}}`$ and $`W_{\mathrm{tw}} \cdot C_z W_{\mathrm{tw}} = 2 g(F'_\alpha + 2 g F''_\alpha) \ge 0`$ ($`g = D - D_\perp`$). For axisymmetric profiles $`m(r, \theta) = R_3(n\theta) m(r, 0)`$, $`A = n k \int K \cdot M K = -n\int j_z^{(3)} \neq 0`$ whenever $`n k \neq 0`$ (reversing with $`k \mapsto -k`$), while $`\mathbf{Q} = \mathbf{P} = 0`$. Then:*

1. *(Exact helical-bend identities — valid without assuming stationarity.) Along the tilted helical displacement family $`N_X(x, z) = R_3(kz + k y \cdot X') m(y)`$ with $`y = x - X(z)`$, $`X(z) = (\cos p z, \sigma\sin p z)`$ ($`p > 0`$, $`\sigma = \pm 1`$), whose tangent variation is $`u = -m_i X_i + x_i W_{\mathrm{tw}} X'_i`$, the length-averaged second derivative of energy and kinetic norm equal exactly*

```math
\mathfrak{h}_\sigma(p) = (\mathcal{T} + V_{\mathrm{tr}}) p^2 + \sigma A p^3 + D_s p^4, \qquad \mathfrak{m}_\sigma(p) = E + V_{\mathrm{tr}} + \sigma A p + D_m p^2.
```

   *By contrast, the un-tilted pure shift $`R_3(kz) m(x - X)`$ produces strictly positive $`\mathfrak{h}^{\mathrm{shift}} = \frac{1}{2} p^2\int\sum_i m_i \cdot C_z m_i > 0`$, missing both the odd cubic term and any negative-energy bend.*
2. *(Unconditional descent criterion on open-plane static equilibria without spectral gap.) On any true open-plane static helical equilibrium, stress conservation $`\partial_i T_{ia} = 0`$ enforces $`V_{\mathrm{tr}} = 0`$, $`\int T_{iz} = 0`$, and origin-invariance of $`A`$. Consequently:*
   - *if $`\mathcal{T} = 0`$ and $`A \neq 0`$, then $`\sigma = -\mathrm{sgn}(A)`$ gives $`\mathfrak{h}_\sigma(p) < 0`$ for **every** sufficiently small $`p > 0`$ (with no spectral-gap hypothesis);*
   - *if $`\mathcal{T} > 0`$, the discriminant condition $`A^2 > 4\mathcal{T} D_s`$ suffices for strict descent at every admissible $`p`$ strictly between the two positive roots of $`\mathcal{T} - \lvert A\rvert p + D_s p^2 = 0`$;*
   - *if $`\mathcal{T} < 0`$, both $`\sigma = \pm 1`$ descend for sufficiently small $`p > 0`$.*
   *Transverse cutoff plus multi-period $`z`$-localization constructs compactly supported negative-energy variations (preserving $`\mathbf{Q} = \mathbf{P} = 0`$), implying negative spectrum and linear instability under positive kinetic metric $`M`$ (without determining the late-time nonlinear end-state).*
3. *(Consequence for large thin static rings.) If a sequence of true static rings converges in $`C^1`$ on compact neighbourhoods of a local segment to a straight equilibrium admitting a negative helical-bend test (for example, large $`R`$ axisymmetric rings with uniformly integrable meridional stress tails, where half-space azimuthal stress balance forces $`\mathcal{T} = 0`$ in the limit), then sufficiently large rings in the sequence cannot be local energy minimizers.*

**Theorem 4.2 (Relaxed Dispersion Splitting, Axis-Choice Invariance, Failure of Pointwise Colour-Fibre Pinning, and Constant-Curvature Ill-Posedness):**
*Under the setting of Theorem 4.1:*

1. *(Relaxed fourth-order dispersion and axis-choice invariance.) On an exact axisymmetric static straight equilibrium ($`V_{\mathrm{tr}} = 0`$), linearizing gives $`M u_{tt} + (H_0 + B\partial_z - C_z\partial_z^2) u = 0`$ ($`B^* = -B`$, $`H_0 U_i = 0`$, $`H_0 V_i = -B U_i`$). **Assuming the explicit spectral hypotheses** that within the equivariant $`m = \pm 1`$ transverse-vector sector $`\ker H_0`$ is exhausted by the translation pair $`U_i = -m_i`$ with a positive spectral gap on $`U^\perp`$, regular $`p`$-perturbation, and finite moments, Schur-complement elimination of internal modes enters only at $`O(p^4)`$ via $`-p^2 H_0^+ R_\sigma`$ ($`R_\sigma = (C_z U - B V - c^2 M U) e_\sigma`$, $`e_\sigma = (1, -i\sigma)^{\mathsf{T}}/\sqrt{2}`$), giving*

```math
\omega_\sigma^2 = c^2 p^2 + \sigma a p^3 + b_\sigma p^4 + o(p^4), \qquad c^2 = \frac{\mathcal{T}}{E}, \qquad a = \frac{A(1 - c^2)}{E} = \frac{A B_0}{E^2}, \qquad b_\sigma = \frac{D_s - c^2 D_m - a A - \langle R_\sigma, H_0^+ R_\sigma\rangle}{E}.
```

   *On any stable interval ($`c^2 > 0`$), the opposite-handedness frequency-squared splitting $`\omega_+^2 - \omega_-^2 = (2 A B_0/E^2) p^3 + O(p^4)`$ reverses sign with $`k \mapsto -k`$ and is **strictly invariant** under every first-order axis redefinition $`X = (1 + D\partial_z + \cdots)\widetilde{X}`$ (since the induced shifts $`\mathcal{T} i(D - D^{\mathsf{T}})`$ and $`E i(D - D^{\mathsf{T}})`$ cancel with weight $`c^2`$), whereas tracking an individual regular colour line shifts already at first order in slope via $`\delta x_* = X - (d_\perp m)^{-1} W_{\mathrm{tw}}(x_* \cdot X')`$, and positive bare $`D_s`$ does not guarantee $`b_\sigma > 0`$.*
2. *(Failure of pointwise colour-fibre pinning in $`H^1`$.) Around any smooth regular colour line $`x_*(z)`$ with bounded $`x_*'(z)`$ on a finite cylinder, multiplying any smooth tangent variation by the cubic-logarithmic ramp $`\chi(r) = 3 t^2 - 2 t^3`$ ($`t = 1 + \log(r/R_0)/b_{\mathrm{log}}`$ on $`[R_0 e^{-b_{\mathrm{log}}}, R_0]`$, $`0`$ inside, $`1`$ outside) satisfies*

```math
\int \lvert\nabla_\perp \chi\rvert^2\,d^2x = \frac{12\pi}{5 b_{\mathrm{log}}}, \qquad \lvert\chi_z\rvert \le \lvert x_*'\rvert\,\lvert\nabla_\perp\chi\rvert,
```

   *and converges to the original variation in $`H^1`$ as $`b_{\mathrm{log}} \to \infty`$ (and simultaneously for any finite set of regular colour lines, keeping the map strictly unchanged near them at fixed $`b_{\mathrm{log}}`$ and sufficiently small amplitude, though not uniformly at fixed finite amplitude). Hence pointwise colour-fibre pinning does not eliminate translations from the quadratic-form closure (unlike a finite-radius fixed disk boundary or integral centroid constraint).*
3. *(Ill-posedness of free constant-curvature bending when $`\mathcal{T} \neq 0`$.) For local constant-curvature energy $`\mathcal{E}(K_{\mathrm{c}}) = \int (1 + K_{\mathrm{c}} x_1)[F_\alpha(D_\perp + g/(1 + K_{\mathrm{c}} x_1)^2) - F_\alpha(1)]`$, the linear functional $`L = \int x_1(w - W_{\mathrm{tw}}\cdot M W_{\mathrm{tw}})`$ transforms under translation as $`L'[U_1] = \mathcal{T}`$. Whenever $`\mathcal{T} \neq 0`$, the coupled quadratic functional $`D_s + 2 L'[u] + \langle u, H_0 u\rangle`$ satisfies $`\inf = -\infty`$ even under pointwise colour pinning — reflecting incompatibility of the unconstrained constant-curvature problem (translating along the normal alters length cost), not infinite negative field stiffness (fixing the tension-density centroid restores $`L' = 0`$ and leaves $`D_s`$ when $`H_0 \ge 0`$, whereas fixing only the energy centroid leaves the $`W_{\mathrm{tw}}\cdot M W_{\mathrm{tw}}`$ moment).*

### Tier II — Primary-JSON Verified Numerical Certificates (Package 276)

*Table 7. Open-plane degree-`+1` radial helical ODE continuation at $`\alpha = 0.003095`$ (`packet_276/raw/level0.json`, `level1.json`, `scan`, all `38` rows across resolutions `level = 0, 1` and `19` twist rates `k`). Both levels locate the tension sign change inside $`k \in (25.28125, 25.284375)`$ (a finite-domain numerical sign-change bracket under the boundary approximations $`f = \pi`$ at $`r_{\max}`$ and $`q_x = f`$ at $`r_{\min}`$, not an open-plane existence or uniqueness proof; see `O276-1`); excluding the boundary-sensitive endpoint `k = 51.2` (retained transparently; transverse-virial jump $`\lvert V_{\mathrm{tr}}^{(0)} - V_{\mathrm{tr}}^{(1)}\rvert \ge 0.09225 > 10^{-3}`$), `level = 0` vs `1` max scaled difference is $`\le 9.752 \times 10^{-6}`$ across $`(E, \mathcal{T}, A, D_s, D_m)`$. At `k = 25.28125` (`level = 1`), the `L¹` ODE residual is $`\le 1.244 \times 10^{-6}`$ and transverse virial is $`\le 2.445 \times 10^{-7}`$.*

| Lvl | $`k`$ | $`E`$ | $`\mathcal{T}`$ | $`V_{\mathrm{tr}}`$ | $`A`$ | $`D_s`$ | $`D_m`$ | $`\min D`$ | Nodes | ODE $`L^1`$ Err. |
|---|---|---|---|---|---|---|---|---|---|---|
| `0` | `0.8` | `13.915220116` | `12.821358275` | `4.8101817052e-07` | `1.3673273009` | `0.34962089041` | `0.36106241383` | `1` | `151` | `1.0115196015e-05` |
| `0` | `1.6` | `14.987603584` | `12.84139495` | `1.3475484177e-07` | `1.341380396` | `0.16679663086` | `0.18683338823` | `1` | `174` | `8.6689975829e-06` |
| `0` | `3.2` | `17.203143708` | `12.622085878` | `3.7507981163e-07` | `1.4315805717` | `0.10855814819` | `0.14561260995` | `1` | `178` | `9.0580168028e-06` |
| `0` | `6.4` | `22.063219709` | `11.819001813` | `-3.0439635285e-07` | `1.6006590461` | `0.094751615273` | `0.1607257199` | `1` | `184` | `8.4184916733e-06` |
| `0` | `12.8` | `33.239788601` | `9.1134540084` | `1.9810330946e-06` | `1.8848698901` | `0.11147085357` | `0.22254758855` | `1` | `204` | `5.5185791047e-06` |
| `0` | `25.6` | `60.595316791` | `-0.29330944713` | `-1.6381521731e-05` | `2.3784619624` | `0.19155517063` | `0.38983747765` | `1.0000000486` | `250` | `4.1707106147e-06` |
| `0` | `51.2` | `132.77699743` | `-33.170188387` | `0.092240305964` | `3.2411559729` | `0.47147613623` | `0.89723302092` | `2.0855936754` | `300` | `1.687077974e-06` |
| `0` | `19.2` | `46.129620333` | `5.044655384` | `1.7997854753e-06` | `2.1398419244` | `0.14599009547` | `0.29923826574` | `1.0000000009` | `191` | `1.1783276035e-05` |
| `0` | `22.4` | `53.171635552` | `2.5293931117` | `3.0221194385e-06` | `2.2608143946` | `0.16751519166` | `0.34276531484` | `1.0000000063` | `185` | `1.087363164e-05` |
| `0` | `24` | `56.836400687` | `1.1559360629` | `6.1777473584e-06` | `2.3200193593` | `0.17922765072` | `0.36585257094` | `1.0000000174` | `189` | `1.0096779119e-05` |
| `0` | `24.8` | `58.704155477` | `0.44071884068` | `6.8349654488e-06` | `2.3493321224` | `0.18531503697` | `0.37773178185` | `1.0000000291` | `185` | `1.039645657e-05` |
| `0` | `25.2` | `59.646790983` | `0.076055332993` | `1.4168570256e-05` | `2.3639180814` | `0.18841601182` | `0.38375515442` | `1.0000000376` | `185` | `1.0204788607e-05` |
| `0` | `25.4` | `60.120331523` | `-0.10803650597` | `-1.3967814043e-08` | `2.3711955917` | `0.1899808618` | `0.38678923418` | `1.0000000427` | `185` | `1.1038473731e-05` |
| `0` | `25.3` | `59.883377502` | `-0.015843369364` | `8.0014606703e-06` | `2.3675581372` | `0.18919724733` | `0.38527035344` | `1.00000004` | `186` | `9.7344866786e-06` |
| `0` | `25.25` | `59.76503802` | `0.030142755814` | `1.1383389135e-05` | `2.3657384263` | `0.18880633135` | `0.38451228877` | `1.0000000388` | `183` | `9.8226120611e-06` |
| `0` | `25.275` | `59.824196248` | `0.0071588866533` | `9.8124835479e-06` | `2.3666483625` | `0.1890017148` | `0.38489120292` | `1.0000000394` | `185` | `9.797652583e-06` |
| `0` | `25.2875` | `59.853783999` | `-0.0043399408092` | `8.9239572452e-06` | `2.36710327` | `0.18909946247` | `0.38508074924` | `1.0000000397` | `186` | `9.6234677405e-06` |
| `0` | `25.28125` | `59.838989405` | `0.0014100483543` | `9.3734557538e-06` | `2.3668758213` | `0.18905058398` | `0.38498596878` | `1.0000000396` | `186` | `9.5678282121e-06` |
| `0` | `25.284375` | `59.846386522` | `-0.0014648024825` | `9.1497369251e-06` | `2.3669895469` | `0.18907502206` | `0.3850333572` | `1.0000000396` | `186` | `9.5956553314e-06` |
| `1` | `0.8` | `13.91522185` | `12.821359381` | `2.8084888855e-08` | `1.3673280863` | `0.34962097138` | `0.36106251625` | `1` | `291` | `1.4397175106e-06` |
| `1` | `1.6` | `14.987604412` | `12.841395559` | `1.8358785554e-08` | `1.3413805336` | `0.16679661377` | `0.18683338155` | `1` | `320` | `1.3530684138e-06` |
| `1` | `3.2` | `17.203144692` | `12.622086354` | `7.1881312376e-09` | `1.4315807308` | `0.10855815146` | `0.14561262543` | `1` | `340` | `1.5542765787e-06` |
| `1` | `6.4` | `22.063220026` | `11.819002146` | `-4.8980208684e-08` | `1.6006590438` | `0.094751601515` | `0.16072570212` | `1` | `348` | `1.1713431524e-06` |
| `1` | `12.8` | `33.239793914` | `9.1134539909` | `9.6409050373e-08` | `1.8848703065` | `0.11147087612` | `0.22254773388` | `1` | `374` | `9.5037550111e-07` |
| `1` | `25.6` | `60.595284177` | `-0.29331289462` | `-4.0640992544e-08` | `2.3784608231` | `0.19155508301` | `0.38983643059` | `1` | `385` | `9.5386034278e-07` |
| `1` | `51.2` | `132.76744019` | `-33.159608195` | `-1.7654470735e-05` | `3.2407626637` | `0.47215934225` | `0.90324919684` | `1.0000114819` | `643` | `4.070455897e-07` |
| `1` | `19.2` | `46.129614046` | `5.0446510753` | `1.0045236274e-08` | `2.1398418214` | `0.14599008719` | `0.29923823065` | `1` | `372` | `1.3689551952e-06` |
| `1` | `22.4` | `53.171627372` | `2.5293906993` | `9.5789394213e-07` | `2.2608141372` | `0.1675151832` | `0.3427652524` | `1` | `365` | `1.4042836371e-06` |
| `1` | `24` | `56.836401515` | `1.15593298` | `4.1549503923e-07` | `2.3200195223` | `0.17922766847` | `0.36585276561` | `1` | `363` | `1.2658133172e-06` |
| `1` | `24.8` | `58.704155022` | `0.44072109294` | `2.3503932328e-07` | `2.3493320133` | `0.18531507283` | `0.37773193516` | `1` | `368` | `1.2290324169e-06` |
| `1` | `25.2` | `59.64680675` | `0.076049391327` | `2.4542452986e-07` | `2.3639189428` | `0.18841605707` | `0.38375593266` | `1` | `369` | `1.3024392075e-06` |
| `1` | `25.4` | `60.120318369` | `-0.10804625713` | `2.4689262584e-07` | `2.3711954577` | `0.18998082018` | `0.38678910685` | `1` | `368` | `1.32648879e-06` |
| `1` | `25.3` | `59.883380649` | `-0.015851978808` | `2.4580875941e-07` | `2.3675586019` | `0.18919725071` | `0.38527075311` | `1` | `373` | `1.2470872042e-06` |
| `1` | `25.25` | `59.765048205` | `0.030135334226` | `2.4411766826e-07` | `2.3657391236` | `0.18880635683` | `0.38451290147` | `1` | `370` | `1.2550601729e-06` |
| `1` | `25.275` | `59.824203055` | `0.0071508328601` | `2.4437393894e-07` | `2.3666489504` | `0.18900172951` | `0.38489171692` | `1` | `371` | `1.2461246351e-06` |
| `1` | `25.2875` | `59.853789009` | `-0.0043482844301` | `2.4443815034e-07` | `2.3671037981` | `0.18909947155` | `0.38508120744` | `1` | `372` | `1.2419823334e-06` |
| `1` | `25.28125` | `59.838995322` | `0.0014018463849` | `2.4448244644e-07` | `2.3668763797` | `0.18905059589` | `0.38498645528` | `1` | `371` | `1.2437782202e-06` |
| `1` | `25.284375` | `59.846391988` | `-0.0014730759855` | `2.4453829986e-07` | `2.3669900903` | `0.18907503256` | `0.38503382963` | `1` | `371` | `1.2428887089e-06` |

*Table 8. Finite-amplitude helical bend second derivatives at $`k = 25.28125`$ ($`\mathcal{T} > 0`$, `packet_276/raw/level0.json`, `level1.json`, `bend`, all `16` rows). Both moving-edge and fixed-exterior (`chi`-cutoff) variations at $`p = \lvert A\rvert/(2 D_s)`$ and commensurate 4-turn wavevector $`p = k/4`$ confirm strict negative descent for $`\sigma = -1`$ ($`H_{\mathrm{ext}} \approx -295.847`$) versus positive stiffening for $`\sigma = +1`$ ($`H_{\mathrm{ext}} \approx +899.299`$). Moving-edge Richardson extrapolations match analytical formula (1) to true relative error $`\le 1.972 \times 10^{-6}`$ (`level = 0`) and $`\le 1.631 \times 10^{-8}`$ (`level = 1`), with `level = 0` vs `1` max relative diff $`\le 7.517 \times 10^{-6}`$.*

| Lvl | Edge | $`p`$ | $`\sigma`$ | Step $`\lambda`$ | $`H_1`$ | $`H_2`$ | $`H_{\mathrm{ext}}`$ | Formula (1) |
|---|---|---|---|---|---|---|---|---|
| `0` | `moving` | `6.2599008462` | `-1` | `0.00020161073666` | `-290.24379774` | `-290.2450644` | `-290.24548662` | `-290.24491573` |
| `0` | `moving` | `6.2599008462` | `1` | `0.00020161073666` | `870.95976182` | `870.95769104` | `870.95700077` | `870.95723507` |
| `0` | `moving` | `6.3203125` | `-1` | `0.0001977750309` | `-295.84534114` | `-295.84660873` | `-295.84703126` | `-295.84644788` |
| `0` | `moving` | `6.3203125` | `1` | `0.0001977750309` | `899.30254091` | `899.3004566` | `899.29976183` | `899.2999991` |
| `0` | `fixed` | `6.2599008462` | `-1` | `0.00020161073666` | `-290.24195141` | `-290.24321562` | `-290.24363703` | `-290.24491573` |
| `0` | `fixed` | `6.2599008462` | `1` | `0.00020161073666` | `870.96171968` | `870.95964889` | `870.95895863` | `870.95723507` |
| `0` | `fixed` | `6.3203125` | `-1` | `0.0001977750309` | `-295.84346646` | `-295.84473405` | `-295.84515658` | `-295.84644788` |
| `0` | `fixed` | `6.3203125` | `1` | `0.0001977750309` | `899.30452749` | `899.30244318` | `899.30174841` | `899.2999991` |
| `1` | `moving` | `6.2599019288` | `-1` | `0.00014662593958` | `-290.24492151` | `-290.2455944` | `-290.2458187` | `-290.24581396` |
| `1` | `moving` | `6.2599019288` | `1` | `0.00014662593958` | `870.95867414` | `870.95757689` | `870.95721114` | `870.95721331` |
| `1` | `moving` | `6.3203125` | `-1` | `0.00014383638611` | `-295.84636827` | `-295.84704072` | `-295.84726488` | `-295.84726218` |
| `1` | `moving` | `6.3203125` | `1` | `0.00014383638611` | `899.30093574` | `899.29982849` | `899.2994594` | `899.2994668` |
| `1` | `fixed` | `6.2599019288` | `-1` | `0.00014662593958` | `-290.24492151` | `-290.2455944` | `-290.2458187` | `-290.24581396` |
| `1` | `fixed` | `6.2599019288` | `1` | `0.00014662593958` | `870.95867414` | `870.95757689` | `870.95721114` | `870.95721331` |
| `1` | `fixed` | `6.3203125` | `-1` | `0.00014383638611` | `-295.84636827` | `-295.84704072` | `-295.84726488` | `-295.84726218` |
| `1` | `fixed` | `6.3203125` | `1` | `0.00014383638611` | `899.30093574` | `899.29982849` | `899.2994594` | `899.2994668` |

*Table 9. Finite-radius ($`R_{\mathrm{d}} = 4`$) disk-bend curvature second-derivative controls (`packet_276/raw/level0.json`, `level1.json`, `plane`, `4` rows). Columns list the curvature-squared coefficient $`\frac{1}{2}\partial_{K_{\mathrm{c}}}^2 E`$ at $`K_{\mathrm{c}} = 0.001, 0.0005`$ and Richardson extrapolation: the `k = 0.8` radial ODE profile with interior dilation yields negative coefficient `-3.4854512615` (`level = 1`), whereas the `k = 0.5` rigid stereographic profile yields `+7.783203048`, confirming that rigid-disk and relaxed-profile coefficients at different twists cannot be combined.*

| Lvl | Profile | $`k`$ | Straight $`E_0`$ | Coeff. (`0.001`) | Coeff. (`0.0005`) | Extrap. Coeff. |
|---|---|---|---|---|---|---|
| `0` | `radial-ODE` | `0.8` | `15.776575585` | `-3.484824477` | `-3.4855087279` | `-3.4857368115` |
| `0` | `rigid-stereo` | `0.5` | `14.780554347` | `7.7832491971` | `7.7832145919` | `7.7832030569` |
| `1` | `radial-ODE` | `0.8` | `15.776577651` | `-3.4845389152` | `-3.4852231749` | `-3.4854512615` |
| `1` | `rigid-stereo` | `0.5` | `14.780554347` | `7.7832491954` | `7.7832145848` | `7.783203048` |

*Table 10. Logarithmic colour-fibre excision capacity check on $`R_0 = 1`$ (`packet_276/raw/level0.json`, `level1.json`, `capacity`, `6` rows). The Dirichlet excision cost matches exact $`12\pi/(5 b_{\mathrm{log}})`$ to relative error $`\le 4.241 \times 10^{-15}`$ while the $`L^2`$ loss decays monotonically toward zero as $`b_{\mathrm{log}} \to \infty`$.*

| Lvl | $`b_{\mathrm{log}}`$ | $`\int \lvert\nabla\chi\rvert^2`$ | Exact $`12\pi/(5 b_{\mathrm{log}})`$ | $`L^2`$ Loss $`\int(1 - \chi)^2`$ |
|---|---|---|---|---|
| `0` | `4` | `1.8849555922` | `1.8849555922` | `0.062259758852` |
| `0` | `16` | `0.47123889804` | `0.47123889804` | `0.00052075202284` |
| `0` | `64` | `0.11780972451` | `0.11780972451` | `2.3978147329e-06` |
| `1` | `4` | `1.8849555922` | `1.8849555922` | `0.062259758852` |
| `1` | `16` | `0.47123889804` | `0.47123889804` | `0.00052075202284` |
| `1` | `64` | `0.11780972451` | `0.11780972451` | `2.3983170424e-06` |

---

<a id="p277"></a>
## 5. Small $`\alpha`$ Sharp Turn Cost, Parabolic-Disk Convergence, Next-Order Pitch Selection, and Symmetry-Free Linkage Bounds (Package 277)

### Tier I — Exact Continuum Results

**Theorem 5.1 (Small $`\alpha`$ Sharp Cost per Turn, Parabolic-Disk Level-Set Convergence, and Next-Order Pitch Selection):**
*In the static helical sector $`N(x, z) = R_3(kz) m(x)`$ on open $`\mathbb{R}^2`$ with $`m_\infty = -e_3`$, fixed transverse degree $`n \in \mathbb{Z}_{>0}`$ (reflections give $`-n`$), base cost $`T_0 = 4\pi n`$, and $`I_n(k) = \inf_{\deg m = n} W_k(m)`$ (no radial symmetry, connectedness, or single-centre hypothesis), define the cost per radian $`s_n(\beta) = \inf_{k > 0} (I_n(k) - 4\pi n)/k`$ (cost per full $`2\pi`$ turn equal to $`2\pi s_n(\beta)`$) and constants*

```math
C_n = \frac{16\pi}{3}\sqrt{2n}, \qquad B_n = 2\sqrt{2}\,\pi\sqrt{n}, \qquad t_{\mathrm{log}} = \lvert\log\beta\rvert, \qquad \eta_\beta = (\beta\,t_{\mathrm{log}})^{1/3}, \qquad K_* = \Bigl(\frac{n}{2}\Bigr)^{1/6}.
```

*Then:*

1. *(Exact leading cost per radian and universal lower bound.) Setting $`\delta_{\mathrm{sc}} = \sqrt{\beta}/k`$, $`e_{\mathrm{sc}} = \sqrt{\beta}\,k`$, $`y = x/\sqrt{\delta_{\mathrm{sc}}}`$, $`u = 1 - m_3 \in [0, 2]`$, $`j_{\mathrm{sc}} = \delta_{\mathrm{sc}} J`$, $`G_{\mathrm{lat}} = \lvert\nabla_y u\rvert^2`$, $`d_{\mathrm{sc}} = \delta_{\mathrm{sc}}(\sqrt{D} - 1) \ge q_{\mathrm{sc}} = \sqrt{j_{\mathrm{sc}}^2 + e_{\mathrm{sc}} G_{\mathrm{lat}}}`$, $`S = 2\pi n`$, $`P(s) = \lvert\{u < s\}\rvert`$, $`c_{\mathrm{lat}} = \sqrt{1 + 2 e_{\mathrm{sc}} P/(S n)}`$, $`Y_{\mathrm{lat}} = n(c_{\mathrm{lat}} - 1)/e_{\mathrm{sc}}`$, and $`a_s = (2 - s)/n`$, combining $`\mathcal{C} = (W_k - 4\pi n)/e_{\mathrm{sc}} = \int[d_{\mathrm{sc}}^2 + (d_{\mathrm{sc}} - j_{\mathrm{sc}})/e_{\mathrm{sc}}]\,d^2y`$ with the coarea formula, isoperimetric inequality $`L_{\mathrm{p}}^2 \ge 4\pi P`$, triangle inequality $`Q_s = \oint q_{\mathrm{sc}}\,dl/g \ge \sqrt{S^2 + e_{\mathrm{sc}} L_{\mathrm{p}}^2} \ge S c_{\mathrm{lat}}`$, and Cauchy yields the exact non-negative residual identity*

```math
\frac{\mathcal{C} - C_n}{S} \ge \int_0^2 \left[\frac{c_{\mathrm{lat}} - 1}{Y'_{\mathrm{lat}}} + \left(\frac{1}{\sqrt{Y'_{\mathrm{lat}}}} - \sqrt{a_s Y'_{\mathrm{lat}}}\right)^2\right] ds + \int_{[0, 2)} a_s\,dY_{\mathrm{sing}} \ge 0.
```

   *Matching this from above with smoothings of the Lipschitz parabolic-disk profile $`2 - u = 2(1 - r^2/R_*^2)_+^2`$ ($`R_*^2 = 4\sqrt{2}\,n^{3/2}`$, longitude $`n\theta`$, along e.g. $`k = \beta^{-1/4}`$, where $`\int j_{\mathrm{sc}}^2 = \int G_{\mathrm{lat}}/(2 j_{\mathrm{sc}}) = C_n/2`$) proves for every fixed $`n \ge 1`$:*

```math
s_n(\beta) \ge C_n\sqrt{\beta} \quad \forall\,\beta \in \bigl(0, \tfrac{1}{2}\bigr), \qquad \lim_{\beta\downarrow 0} \frac{s_n(\beta)}{\sqrt{\beta}} = C_n = \frac{16\pi}{3}\sqrt{2n}
```

   *(whereas at $`\alpha = 0`$, $`s_n(0) = 0`$ by shrinking, and any fixed $`k`$ misses $`C_n`$ as $`\beta \downarrow 0`$; non-zero turn cost does not imply non-zero Noether charge).*
2. *(Mandatory scale separation and parabolic-disk level-set convergence.) Along **every** sequence with $`\Delta = \mathcal{C} - C_n \to 0`$ as $`\beta \downarrow 0`$: necessarily $`e_{\mathrm{sc}} \to 0`$ (from $`\int(c_{\mathrm{lat}} - 1)/Y'_{\mathrm{lat}} \to 0`$) and $`k \to \infty`$ (since bounded $`k`$ forces $`\int\sqrt{T_{\mathrm{gr}} - 2 j_{\mathrm{sc}}} \to 0`$ on bounded-area sets, giving $`\int_{\mathrm{layer}}\sqrt{T_{\mathrm{gr}}} = O_n(h^{3/4})`$ on $`2 - h < u < 2 - h/2`$ against the coarea-isoperimetric lower bound $`\ge c_n\sqrt{h}`$). Moreover, $`P(s) \to P_*(s) = 4\pi n^{3/2}(\sqrt{2} - \sqrt{2 - s})`$ uniformly on $`[0, 2 - \gamma]`$ ($`\gamma > 0`$). Saturating isoperimetry $`L_{\mathrm{p}}^2 - 4\pi P \to 0`$ and level-set dispersion of $`q_{\mathrm{sc}}`$ forces a single dominant circular boundary component per a.e. interior level and vanishes the centre-drift derivative $`P_* b'(s) = 0`$; hence after one common translation, every strictly interior sublevel set $`\{u < s\}`$ ($`0 < s < 2`$) converges in area to the concentric disk of radius $`\sqrt{P_*(s)/\pi}`$, $`u`$ converges locally in measure to the parabolic-disk profile, and along a subsequence on a.e. interior level the tangential azimuthal speed converges in $`L^1`$ to $`2\pi n/L_{\mathrm{p}}`$ (whereas radial phase twists $`\psi \mapsto \psi + \Phi(r)`$ leave $`j_{\mathrm{sc}}, G_{\mathrm{lat}}`$ invariant and perturb $`\mathcal{C}`$ only by $`O(k^{-2} + \delta_{\mathrm{sc}})`$, demonstrating leading-order non-uniqueness of interior longitude; poles and pointwise preimages are not claimed).*
3. *(Next-order logarithmic boundary-layer law and exact pitch/radius selection.) On any sequence satisfying $`\Delta = O(\eta_\beta)`$ (which controls the sublevel-set area $`P(s)`$ uniformly via part (2)), retaining both the bulk residual $`S\int_0^2 (c_{\mathrm{lat}} - 1)/Y'_{\mathrm{lat}}\,ds \ge e_{\mathrm{sc}}(8\pi/3 - o(1))`$ and the southern boundary-layer correction from $`T_{\mathrm{gr}} \ge G_{\mathrm{lat}}/b_{\mathrm{eq}}`$ over $`\eta_\beta \le 2 - s \le h_1 < 1`$ yields*

```math
\Delta \ge \Bigl(\frac{8\pi}{3} - o(1)\Bigr) e_{\mathrm{sc}} + \bigl(B_n - o(1)\bigr)\frac{\log(1/\eta_\beta)}{k^2}, \qquad B_n = \frac{\pi P_*^{\mathrm{end}}}{S} = 2\sqrt{2}\,\pi\sqrt{n}.
```

   *Matching this from above by truncating the parabolic disk at $`h_0 = e_{\mathrm{sc}}/t_{\mathrm{log}}^2`$ ($`r_0 = R_*\sqrt{1 - \sqrt{h_0/2}}`$), continuing conformally via $`\cot(f/2) = \sqrt{h_0/(2 - h_0)}\,(r_0/r)^n`$ for $`r_0 < r < e_{\mathrm{sc}}^{-1/2}`$, and cutting off smoothly on $`[e_{\mathrm{sc}}^{-1/2}, 2 e_{\mathrm{sc}}^{-1/2}]`$ (with $`o(\eta_\beta)`$ exterior and cutoff costs, even at $`n = 1`$) reduces the optimization to $`\min_{K > 0}\bigl(\frac{8\pi}{3} K + \frac{B_n}{3 K^2}\bigr) = 4\pi K_*`$ at unique $`K = K_* = (n/2)^{1/6}`$, proving*

```math
\frac{s_n(\beta)}{\sqrt{\beta}} = C_n + 4\pi K_*\,\eta_\beta + o(\eta_\beta), \qquad k \sim K_*\,\beta^{-1/6} t_{\mathrm{log}}^{1/3}, \qquad \sqrt{\delta_{\mathrm{sc}}} \sim K_*^{-1/2}\beta^{1/3} t_{\mathrm{log}}^{-1/6}
```

   *for every sequence within $`o(\eta_\beta)`$ of the infimum in the normalized turn cost $`(W_k - 4\pi n)/(k\sqrt{\beta})`$ (including split-centre sequences). As a corollary, for every fixed $`n \ge 1`$ and sufficiently small fixed $`\beta > 0`$, the infimum over $`k > 0`$ is attained in a compact subinterval of $`(0, \infty)`$ (by continuity from concavity of $`I_n`$ in $`k^2`$, without claiming attainment over maps), while optimal trials retain longitudinal tension $`W_k - k\partial_k W_k \to 4\pi n`$ (so minimizing turn cost does not unload longitudinal tension).*

**Theorem 5.2 (Release of Helical Symmetry: Fixed-Latitude Convexity Reduction and Symmetry-Free Relative-Linkage Lower & Upper Bounds):**
*Consider smooth static maps on $`\mathbb{R}^2 \times S^1_L`$ ($`L > 0`$) with transverse degree $`n \in \mathbb{Z}_{>0}`$ and vacuum limit $`-e_3`$:*

1. *(Exact fixed-latitude phase release.) For any static map $`N = R_3(\phi(x, z)) m(x)`$ with fixed latitude $`f(x)`$, total longitude $`\psi(x, z) = \psi_m(x) + \phi(x, z)`$, and any smooth lifted phase satisfying $`\phi(x, z + L) = \phi(x, z) + 2\pi M`$ ($`M \in \mathbb{Z}`$ uniform across components), away from poles*

```math
D = 1 + \lvert\nabla f\rvert^2 + \sin^2 f\,\bigl[(1 + \lvert\nabla f\rvert^2)\lvert\nabla\psi\rvert^2 - (\nabla f \cdot \nabla\psi)^2\bigr]
```

   *makes $`w`$ strictly convex in $`\nabla\psi`$. Averaging $`\phi - 2\pi M z/L`$ over $`z \in [0, L]`$ proves **exact equality of infima** with the uniform helical class at every $`\alpha \ge 0`$, with strict excess penalty for every non-uniform phase variation on a positive-measure active region.*
2. *(Symmetry-free relative-linkage lower bounds via longitudinal translation averaging.) Let $`N : \mathbb{R}^2 \times S^1_L \to S^2`$ be any smooth static map constant outside an arbitrary (unrestricted) transverse radius, with $`F = N^*\Omega`$, $`B_{\mathrm{fl}} = (F_{23}, F_{31}, F_{12})`$, $`j = B_{\mathrm{fl}, 3}`$, and based-homotopy-invariant relative linkage*

```math
A_\perp = \nabla^\perp \Delta_\perp^{-1} j, \qquad 8\pi^2 H_{\mathrm{rel}} = \int_{\mathbb{R}^2 \times S^1_L} A_\perp \cdot B_\perp\,d^3x
```

   *(giving $`H_{\mathrm{rel}} = -n M`$ on helical maps). Writing $`\mathcal{E} = \int w - 4\pi n L \ge a + \beta b`$ ($`a = \int(\lvert B_{\mathrm{fl}}\rvert - j)`$, $`b = \int\lvert B_{\mathrm{fl}}\rvert^2`$) and $`J_* = \sup_z \int\lvert j\rvert\,d^2x`$, the split-kernel $`L^4`$ inequality $`\|A_\perp\|_4^2 \le C J_* \|j\|_2`$ and $`\lvert B_\perp\rvert^2 \le 2\lvert B_{\mathrm{fl}}\rvert(\lvert B_{\mathrm{fl}}\rvert - j)`$ yield $`8\pi^2 \lvert H_{\mathrm{rel}}\rvert \le C\sqrt{J_* a b}`$ (so at $`j \ge 0`$, $`J_* = 4\pi n`$, cost per turn cannot drop below $`\Omega(\sqrt{n\beta})`$). Removing **all** sign or folding restrictions on $`j`$ via the translation-averaged closed 2-form $`F_r = r^{-1}\int_0^r \tau_s^* F\,ds`$ ($`0 < r \le L`$), which satisfies the exact homotopy identity*

```math
F_r - F = d\gamma, \qquad \gamma = \int_0^r \Bigl(1 - \frac{s}{r}\Bigr)\,\tau_s^*(\iota_{\partial_z} F)\,ds, \qquad \|\gamma\|_2 \le \frac{r\sqrt{b}}{2}, \qquad \int_{\mathbb{R}^2} \lvert j_r\rvert\,d^2x \le 4\pi n + \frac{a}{r},
```

   *gives $`\lvert H_{\mathrm{rel}}\rvert \le C\bigl[\sqrt{(n + a/r) a b} + r b\bigr]`$. Setting $`h = \lvert H_{\mathrm{rel}}\rvert \ge 1`$ and choosing $`r \asymp \sqrt{\beta}\,h^{1/4}`$ whenever $`L \ge c_0\sqrt{\beta}\,h^{1/4}`$ proves the unconditional symmetry-free lower bound*

```math
\mathcal{E} \ge c\sqrt{\beta}\,\min\bigl(h/\sqrt{n},\, h^{3/4}\bigr)
```

   *(vanishing at $`\alpha = 0`$; for shorter periods $`L < c_0\sqrt{\beta}\,h^{1/4}`$, the $`r = L`$ estimate $`\lvert H_{\mathrm{rel}}\rvert \le C[\sqrt{(n + a/L)ab} + Lb]`$ persists).*
3. *(Sharpness of the $`\sqrt{\beta}\,h^{3/4}`$ order via detached Hopf insertions.) Without connectedness or single-tube constraints in the $`(n, H_{\mathrm{rel}})`$ class, combining a stretched low-excess degree $`n`$ background with a detached compact ball carrying a degree $`j_0`$ ($`j_0 = \lfloor\sqrt{h}\rfloor`$) post-composed Hopf map of radius $`c_1\sqrt{\beta j_0}`$ plus fewer than $`2 j_0 + 1`$ unit balls of radius $`c_1\sqrt{\beta}`$ yields $`\inf \mathcal{E} \le C\sqrt{\beta}\,h^{3/4}`$ for sufficient $`L`$. Hence: (a) a single turn ($`h = n`$) at sufficient period still costs $`\Theta(\sqrt{\beta})`$ even after full symmetry release; (b) at fixed $`n`$ and large $`\lvert M\rvert`$, unconstrained cost per turn drops to $`\Theta(\sqrt{\beta}\,\lvert M\rvert^{-1/4})`$; and (c) attaining $`O(\sqrt{\beta}\,h^{3/4})`$ **strictly requires** unsigned slice flux growth $`J_* \ge c\sqrt{h}`$ (simultaneous forward and backward flux growth at fixed signed degree $`n`$, without claiming barrier-free dynamical accessibility or stability).*

### Tier II — Primary-JSON Verified Numerical Certificates (Package 277)

*Table 11. Small $`\alpha`$ parabolic-disk upper profile across degrees $`n \in \{1, 2, 3, 8\}`$, $`\beta \in \{10^{-4}, 10^{-8}, 10^{-12}, 10^{-16}\}`$, and $`k \in \{\beta^{-1/4}, 1\}`$ (`packet_277/raw/screw.json`, all `64` rows, `N = 16, 32`). Normalized excess per radian converges to $`C_n = \frac{16\pi}{3}\sqrt{2n}`$ along $`k = \beta^{-1/4}`$ (equipartitioned $`C_n/2`$ root + $`C_n/2`$ quadratic; axial current $`\to -C_n`$), whereas fixed $`k = 1`$ diverges logarithmically in its root term. `N = 16` vs `32` max true relative diff is $`\le 7.844 \times 10^{-10}`$ across all quadrature integrals.*

| $`N`$ | $`n`$ | $`\beta`$ | $`k`$ | Cost $`/\sqrt{\beta}`$ | Root Part | Quad. Part | Layer Bound | Exact $`C_n`$ | Current $`/\sqrt{\beta}`$ | $`\min D`$ |
|---|---|---|---|---|---|---|---|---|---|---|
| `16` | `1` | `0.0001` | `10` | `25.119327698` | `11.580453037` | `13.53887466` | `24.649022947` | `23.69537567` | `-24.21801435` | `2828.7915626` |
| `16` | `1` | `0.0001` | `1` | `57.857067621` | `45.679626097` | `12.177441524` | `23.780540605` | `23.69537567` | `-22.574982017` | `282.91232882` |
| `16` | `1` | `1e-08` | `100` | `23.791743718` | `11.776487377` | `12.015256342` | `23.780540605` | `23.69537567` | `-23.703134221` | `2828427.1784` |
| `16` | `1` | `1e-08` | `1` | `97.46503716` | `85.613971524` | `11.851065636` | `23.69621357` | `23.69537567` | `-23.663088485` | `28284.273774` |
| `16` | `1` | `1e-12` | `1000` | `23.703942884` | `11.839499871` | `11.864443013` | `23.703767434` | `23.69537567` | `-23.695459815` | `2828427124.8` |
| `16` | `1` | `1e-12` | `1` | `138.21462015` | `126.36689853` | `11.847721629` | `23.695384048` | `23.69537567` | `-23.694824488` | `2828427.1266` |
| `16` | `1` | `1e-16` | `10000` | `23.696215942` | `11.846852591` | `11.849363351` | `23.69621357` | `23.69537567` | `-23.695376522` | `2.8284271247e+12` |
| `16` | `1` | `1e-16` | `1` | `179.11640513` | `167.26871696` | `11.847688173` | `23.695375754` | `23.69537567` | `-23.695367847` | `282842712.48` |
| `16` | `2` | `0.0001` | `10` | `35.070386354` | `16.626456492` | `18.443929862` | `34.43459912` | `33.510321638` | `-33.86563804` | `1000.8219419` |
| `16` | `2` | `0.0001` | `1` | `76.744071762` | `59.691642574` | `17.052429189` | `33.595086325` | `33.510321638` | `-32.425724198` | `100.76554107` |
| `16` | `2` | `1e-08` | `100` | `33.610520648` | `16.687794389` | `16.922726259` | `33.595086325` | `33.510321638` | `-33.51570152` | `1000000.7603` |
| `16` | `2` | `1e-08` | `1` | `132.73151923` | `115.9732952` | `16.758224026` | `33.511159497` | `33.510321638` | `-33.478228304` | `10000.750207` |
| `16` | `2` | `1e-12` | `1000` | `33.518952484` | `16.74703649` | `16.771915994` | `33.518709255` | `33.510321638` | `-33.510380932` | `1000000000.8` |
| `16` | `2` | `1e-12` | `1` | `190.3908357` | `173.63564423` | `16.755191471` | `33.510330016` | `33.510321638` | `-33.509771946` | `1000000.7501` |
| `16` | `2` | `1e-16` | `10000` | `33.511162801` | `16.754326466` | `16.756836335` | `33.511159497` | `33.510321638` | `-33.51032224` | `1e+12` |
| `16` | `2` | `1e-16` | `1` | `248.23877097` | `231.48360985` | `16.755161126` | `33.510321722` | `33.510321638` | `-33.51031383` | `100000000.75` |
| `16` | `3` | `0.0001` | `10` | `42.811477672` | `20.588940505` | `22.222537167` | `41.95180991` | `41.041594565` | `-41.335369713` | `545.24858615` |
| `16` | `3` | `0.0001` | `1` | `98.615444516` | `77.683541347` | `20.931903169` | `41.12618021` | `41.041594565` | `-40.174705272` | `55.329275769` |
| `16` | `3` | `1e-08` | `100` | `41.145601392` | `20.457227001` | `20.688374391` | `41.12618021` | `41.041594565` | `-41.045927515` | `544331.94689` |
| `16` | `3` | `1e-08` | `1` | `166.94660951` | `146.42159749` | `20.525012023` | `41.042432405` | `41.041594565` | `-41.011649039` | `5444.1996497` |
| `16` | `3` | `1e-12` | `1000` | `41.050282758` | `20.512730289` | `20.537552469` | `41.049980343` | `41.041594565` | `-41.041642855` | `544331054.84` |
| `16` | `3` | `1e-12` | `1` | `237.58013535` | `217.05929589` | `20.520839454` | `41.041602943` | `41.041594565` | `-41.041066129` | `544331.94299` |
| `16` | `3` | `1e-16` | `10000` | `41.042436496` | `20.519963697` | `20.522472799` | `41.042432405` | `41.041594565` | `-41.041595056` | `5.4433105395e+11` |
| `16` | `3` | `1e-16` | `1` | `308.4315924` | `287.91079469` | `20.520797704` | `41.041594649` | `41.041594565` | `-41.041586969` | `54433106.284` |
| `16` | `8` | `0.0001` | `10` | `73.136522128` | `37.63384062` | `35.502681508` | `67.904854865` | `67.020643277` | `-67.486685353` | `125.98709105` |
| `16` | `8` | `0.0001` | `1` | `486.86830331` | `450.22978991` | `36.6385134` | `67.104917588` | `67.020643277` | `-69.236519863` | `13.485950942` |
| `16` | `8` | `1e-08` | `100` | `67.170911014` | `33.492733368` | `33.678177645` | `67.104917588` | `67.020643277` | `-67.023435514` | `125000.98487` |
| `16` | `8` | `1e-08` | `1` | `609.41250492` | `575.87022475` | `33.542280177` | `67.021481085` | `67.020643277` | `-67.022822979` | `1250.9845149` |
| `16` | `8` | `1e-12` | `1000` | `67.029857375` | `33.502780273` | `33.527077102` | `67.029025879` | `67.020643277` | `-67.020672851` | `125000000.98` |
| `16` | `8` | `1e-12` | `1` | `724.91333786` | `691.40269654` | `33.510641316` | `67.020651654` | `67.020643277` | `-67.020435826` | `125000.9845` |
| `16` | `8` | `1e-16` | `10000` | `67.021491136` | `33.509493981` | `33.511997155` | `67.021481085` | `67.020643277` | `-67.020643577` | `1.25e+11` |
| `16` | `8` | `1e-16` | `1` | `840.62240067` | `807.11207584` | `33.510324835` | `67.02064336` | `67.020643277` | `-67.020638889` | `12500000.984` |
| `32` | `1` | `0.0001` | `10` | `25.119327698` | `11.580453037` | `13.53887466` | `24.649022947` | `23.69537567` | `-24.21801435` | `2828.78937` |
| `32` | `1` | `0.0001` | `1` | `57.857067621` | `45.679626097` | `12.177441524` | `23.780540605` | `23.69537567` | `-22.574982017` | `282.91161919` |
| `32` | `1` | `1e-08` | `100` | `23.791743718` | `11.776487377` | `12.015256342` | `23.780540605` | `23.69537567` | `-23.703134221` | `2828427.1786` |
| `32` | `1` | `1e-08` | `1` | `97.465037196` | `85.613971561` | `11.851065636` | `23.69621357` | `23.69537567` | `-23.663088485` | `28284.272094` |
| `32` | `1` | `1e-12` | `1000` | `23.703942884` | `11.839499871` | `11.864443013` | `23.703767434` | `23.69537567` | `-23.695459815` | `2828427124.8` |
| `32` | `1` | `1e-12` | `1` | `138.21462024` | `126.36689861` | `11.847721629` | `23.695384048` | `23.69537567` | `-23.694824488` | `2828427.1249` |
| `32` | `1` | `1e-16` | `10000` | `23.696215942` | `11.846852591` | `11.849363351` | `23.69621357` | `23.69537567` | `-23.695376522` | `2.8284271247e+12` |
| `32` | `1` | `1e-16` | `1` | `179.11640525` | `167.26871708` | `11.847688173` | `23.695375754` | `23.69537567` | `-23.695367847` | `282842712.47` |
| `32` | `2` | `0.0001` | `10` | `35.070386354` | `16.626456492` | `18.443929862` | `34.43459912` | `33.510321638` | `-33.86563804` | `1000.8217363` |
| `32` | `2` | `0.0001` | `1` | `76.744071763` | `59.691642574` | `17.052429189` | `33.595086325` | `33.510321638` | `-32.425724198` | `100.76438666` |
| `32` | `2` | `1e-08` | `100` | `33.610520648` | `16.687794389` | `16.922726259` | `33.595086325` | `33.510321638` | `-33.51570152` | `1000000.7596` |
| `32` | `2` | `1e-08` | `1` | `132.73151929` | `115.97329526` | `16.758224026` | `33.511159497` | `33.510321638` | `-33.478228304` | `10000.750367` |
| `32` | `2` | `1e-12` | `1000` | `33.518952484` | `16.74703649` | `16.771915994` | `33.518709255` | `33.510321638` | `-33.510380932` | `1000000000.8` |
| `32` | `2` | `1e-12` | `1` | `190.39083582` | `173.63564435` | `16.755191471` | `33.510330016` | `33.510321638` | `-33.509771946` | `1000000.7502` |
| `32` | `2` | `1e-16` | `10000` | `33.511162801` | `16.754326466` | `16.756836335` | `33.511159497` | `33.510321638` | `-33.51032224` | `1e+12` |
| `32` | `2` | `1e-16` | `1` | `248.23877115` | `231.48361003` | `16.755161126` | `33.510321722` | `33.510321638` | `-33.51031383` | `100000000.75` |
| `32` | `3` | `0.0001` | `10` | `42.811477672` | `20.588940505` | `22.222537167` | `41.95180991` | `41.041594565` | `-41.335369713` | `545.24769226` |
| `32` | `3` | `0.0001` | `1` | `98.615444517` | `77.683541348` | `20.931903169` | `41.12618021` | `41.041594565` | `-40.174705272` | `55.328422344` |
| `32` | `3` | `1e-08` | `100` | `41.145601392` | `20.457227001` | `20.688374391` | `41.12618021` | `41.041594565` | `-41.045927515` | `544331.94637` |
| `32` | `3` | `1e-08` | `1` | `166.94660958` | `146.42159756` | `20.525012023` | `41.042432405` | `41.041594565` | `-41.011649039` | `5444.1995302` |
| `32` | `3` | `1e-12` | `1000` | `41.050282758` | `20.512730289` | `20.537552469` | `41.049980343` | `41.041594565` | `-41.041642855` | `544331054.84` |
| `32` | `3` | `1e-12` | `1` | `237.58013549` | `217.05929604` | `20.520839454` | `41.041602943` | `41.041594565` | `-41.041066129` | `544331.94288` |
| `32` | `3` | `1e-16` | `10000` | `41.042436496` | `20.519963697` | `20.522472799` | `41.042432405` | `41.041594565` | `-41.041595056` | `5.4433105395e+11` |
| `32` | `3` | `1e-16` | `1` | `308.43159262` | `287.91079492` | `20.520797704` | `41.041594649` | `41.041594565` | `-41.041586969` | `54433106.284` |
| `32` | `8` | `0.0001` | `10` | `73.136522129` | `37.63384062` | `35.502681508` | `67.904854865` | `67.020643277` | `-67.486685353` | `125.98714598` |
| `32` | `8` | `0.0001` | `1` | `486.86830331` | `450.22978991` | `36.6385134` | `67.104917588` | `67.020643277` | `-69.236519862` | `13.485889713` |
| `32` | `8` | `1e-08` | `100` | `67.170911014` | `33.492733368` | `33.678177645` | `67.104917588` | `67.020643277` | `-67.023435514` | `125000.98469` |
| `32` | `8` | `1e-08` | `1` | `609.41250504` | `575.87022486` | `33.542280177` | `67.021481085` | `67.020643277` | `-67.022822979` | `1250.9843923` |
| `32` | `8` | `1e-12` | `1000` | `67.029857375` | `33.502780273` | `33.527077102` | `67.029025879` | `67.020643277` | `-67.020672851` | `125000000.98` |
| `32` | `8` | `1e-12` | `1` | `724.9133381` | `691.40269679` | `33.510641316` | `67.020651654` | `67.020643277` | `-67.020435826` | `125000.98438` |
| `32` | `8` | `1e-16` | `10000` | `67.021491136` | `33.509493981` | `33.511997155` | `67.021481085` | `67.020643277` | `-67.020643577` | `1.25e+11` |
| `32` | `8` | `1e-16` | `1` | `840.62240104` | `807.11207621` | `33.510324835` | `67.02064336` | `67.020643277` | `-67.020638889` | `12500000.984` |

*Table 12. Next-order logarithmic boundary-layer pitch-selection quadrature (`packet_277/raw/pitch.json`, all `54` rows across `N = 16, 32`, $`n \in \{1, 2, 8\}`$, $`t_{\mathrm{log}} = \lvert\log\beta\rvert \in \{24, 60, 120\}`$, $`r_K = K/K_* \in \{0.5, 1, 2\}`$). All additive pieces are normalized by $`\eta_\beta = (\beta t_{\mathrm{log}})^{1/3}`$; as $`t_{\mathrm{log}}`$ grows, the net excess `total` converges toward $`4\pi K_*(2 r_K + r_K^{-2})/3`$ with unique minimum at $`r_K = 1`$. `N = 16` vs `32` max true relative diff is $`\le 8.213 \times 10^{-10}`$ across all components and $`\le 2.041 \times 10^{-12}`$ on `total`.*

| $`N`$ | $`n`$ | $`t_{\mathrm{log}}`$ | $`r_K`$ | $`k`$ | Bulk `strip` | Layer `extra` | Cap `missing` | Tail `cont` | Cutoff `cut` | Net `total` | Limit `pred` |
|---|---|---|---|---|---|---|---|---|---|---|---|
| `16` | `1` | `24` | `0.5` | `70.153069802` | `3.7345231781` | `21.90833207` | `0.013740804379` | `0.082630417758` | `0.0307726202` | `25.742517481` | `18.65893912` |
| `16` | `1` | `24` | `1` | `140.3061396` | `7.4745059485` | `5.174871627` | `0.027479287284` | `0.14607234517` | `0.06152485314` | `12.829495487` | `11.195363472` |
| `16` | `1` | `24` | `2` | `280.61227921` | `14.970783945` | `1.2122288197` | `0.054952008445` | `0.25304603535` | `0.12285266946` | `16.503959461` | `15.860098252` |
| `16` | `1` | `60` | `0.5` | `38411.409241` | `3.7317878468` | `18.924716787` | `0.0021989765457` | `0.038946099039` | `0.0049266531479` | `22.69817841` | `18.65893912` |
| `16` | `1` | `60` | `1` | `76822.818481` | `7.4635757391` | `4.601845702` | `0.0043979526623` | `0.074843710032` | `0.0098533034096` | `12.145720502` | `11.195363472` |
| `16` | `1` | `60` | `2` | `153645.63696` | `14.92715166` | `1.1181280187` | `0.0087959041111` | `0.14359019067` | `0.01970659858` | `16.199780564` | `15.860098252` |
| `16` | `1` | `120` | `0.5` | `1065978368.5` | `3.731787824` | `17.35704676` | `0.00054974426589` | `0.02060440034` | `0.0012316641572` | `21.110120904` | `18.65893912` |
| `16` | `1` | `120` | `1` | `2131956737` | `7.463575648` | `4.2745947347` | `0.0010994885318` | `0.040446693304` | `0.0024633283144` | `11.779980916` | `11.195363472` |
| `16` | `1` | `120` | `2` | `4263913474` | `14.927151296` | `1.0524819449` | `0.0021989770636` | `0.079369171853` | `0.0049266566288` | `16.061730092` | `15.860098252` |
| `16` | `2` | `24` | `0.5` | `78.744158425` | `4.1912307213` | `22.855324925` | `0.021811902816` | `0.04325460891` | `0.00041334872071` | `27.068411702` | `20.943951024` |
| `16` | `2` | `24` | `1` | `157.48831685` | `8.3873345833` | `5.3641528109` | `0.043619901392` | `0.085750575048` | `0.0016524955027` | `13.795270563` | `12.566370614` |
| `16` | `2` | `24` | `2` | `314.9766337` | `16.794114629` | `1.2495135885` | `0.087228759926` | `0.16841828241` | `0.0066034386066` | `18.131421179` | `17.80235837` |
| `16` | `2` | `60` | `0.5` | `43115.349095` | `4.1887902251` | `20.517178309` | `0.003490657633` | `0.0069813112143` | `5.5221960041e-10` | `24.709459189` | `20.943951024` |
| `16` | `2` | `60` | `1` | `86230.698189` | `8.3775804907` | `4.9841226742` | `0.0069813145444` | `0.013962616912` | `2.2088770318e-09` | `13.36868447` | `12.566370614` |
| `16` | `2` | `60` | `2` | `172461.39638` | `16.755161144` | `1.2097376955` | `0.013962627048` | `0.027925216725` | `8.8355003786e-09` | `17.978861438` | `17.80235837` |
| `16` | `2` | `120` | `0.5` | `1196520263` | `4.1887902048` | `19.120076191` | `0.00087266462599` | `0.001745329252` | `3.5851404167e-19` | `23.30973906` | `20.943951024` |
| `16` | `2` | `120` | `1` | `2393040525.9` | `8.3775804096` | `4.7074328447` | `0.001745329252` | `0.0034906585039` | `1.4340561667e-18` | `13.086758584` | `12.566370614` |
| `16` | `2` | `120` | `2` | `4786081051.9` | `16.755160819` | `1.1587116604` | `0.0034906585039` | `0.0069813170077` | `5.7362246665e-18` | `17.917363138` | `17.80235837` |
| `16` | `8` | `24` | `0.5` | `99.211422756` | `5.2794909245` | `62.634464384` | `0.054961096681` | `0.062765499015` | `1.3224064397e-09` | `67.921759712` | `26.387724763` |
| `16` | `8` | `24` | `1` | `198.42284551` | `10.562869784` | `15.215942907` | `0.10991115051` | `0.12544762` | `3.3772044313e-07` | `25.794349497` | `15.832634858` |
| `16` | `8` | `24` | `2` | `396.84569102` | `21.141267433` | `3.6934920123` | `0.21979106709` | `0.25053721617` | `8.6151593246e-05` | `24.865591746` | `22.429566049` |
| `16` | `8` | `60` | `0.5` | `54321.935898` | `5.2775449687` | `39.327779456` | `0.0087959057908` | `0.0100524581` | `5.9676074304e-46` | `44.606580977` | `26.387724763` |
| `16` | `8` | `60` | `1` | `108643.8718` | `10.55508997` | `9.6490408023` | `0.017591809541` | `0.020104909143` | `1.5277032486e-43` | `20.206643872` | `15.832634858` |
| `16` | `8` | `60` | `2` | `217287.74359` | `21.110180068` | `2.3665343442` | `0.035183613309` | `0.040209798257` | `3.9109049166e-41` | `23.481740597` | `22.429566049` |
| `16` | `8` | `120` | `0.5` | `1507521065.9` | `5.2775449526` | `30.828657727` | `0.0021989770636` | `0.002513116644` | `1.1882806652e-106` | `36.106516819` | `26.387724763` |
| `16` | `8` | `120` | `1` | `3015042131.9` | `10.555089905` | `7.6157115467` | `0.0043979541271` | `0.005026233288` | `3.0419985028e-104` | `18.171429731` | `15.832634858` |
| `16` | `8` | `120` | `2` | `6030084263.7` | `21.11017981` | `1.8810646654` | `0.0087959082542` | `0.010052466576` | `7.7875161664e-102` | `22.992501034` | `22.429566049` |
| `32` | `1` | `24` | `0.5` | `70.153069802` | `3.7345231781` | `21.90833207` | `0.013740804379` | `0.082630417758` | `0.0307726202` | `25.742517481` | `18.65893912` |
| `32` | `1` | `24` | `1` | `140.3061396` | `7.4745059485` | `5.174871627` | `0.027479287284` | `0.14607234517` | `0.06152485314` | `12.829495487` | `11.195363472` |
| `32` | `1` | `24` | `2` | `280.61227921` | `14.970783945` | `1.2122288197` | `0.054952008445` | `0.25304603535` | `0.12285266946` | `16.503959461` | `15.860098252` |
| `32` | `1` | `60` | `0.5` | `38411.409241` | `3.7317878468` | `18.924716787` | `0.0021989765457` | `0.038946099039` | `0.0049266531479` | `22.69817841` | `18.65893912` |
| `32` | `1` | `60` | `1` | `76822.818481` | `7.4635757391` | `4.601845702` | `0.0043979526623` | `0.074843710032` | `0.0098533034096` | `12.145720502` | `11.195363472` |
| `32` | `1` | `60` | `2` | `153645.63696` | `14.92715166` | `1.1181280187` | `0.0087959041111` | `0.14359019067` | `0.01970659858` | `16.199780564` | `15.860098252` |
| `32` | `1` | `120` | `0.5` | `1065978368.5` | `3.731787824` | `17.35704676` | `0.00054974426589` | `0.02060440034` | `0.0012316641572` | `21.110120904` | `18.65893912` |
| `32` | `1` | `120` | `1` | `2131956737` | `7.463575648` | `4.2745947347` | `0.0010994885318` | `0.040446693304` | `0.0024633283144` | `11.779980916` | `11.195363472` |
| `32` | `1` | `120` | `2` | `4263913474` | `14.927151296` | `1.0524819449` | `0.0021989770636` | `0.079369171853` | `0.0049266566288` | `16.061730092` | `15.860098252` |
| `32` | `2` | `24` | `0.5` | `78.744158425` | `4.1912307213` | `22.855324925` | `0.021811902816` | `0.04325460891` | `0.00041334872071` | `27.068411702` | `20.943951024` |
| `32` | `2` | `24` | `1` | `157.48831685` | `8.3873345833` | `5.3641528109` | `0.043619901392` | `0.085750575048` | `0.0016524955027` | `13.795270563` | `12.566370614` |
| `32` | `2` | `24` | `2` | `314.9766337` | `16.794114629` | `1.2495135885` | `0.087228759926` | `0.1684182824` | `0.0066034386066` | `18.131421179` | `17.80235837` |
| `32` | `2` | `60` | `0.5` | `43115.349095` | `4.1887902251` | `20.517178309` | `0.003490657633` | `0.0069813112143` | `5.5221960041e-10` | `24.709459189` | `20.943951024` |
| `32` | `2` | `60` | `1` | `86230.698189` | `8.3775804907` | `4.9841226742` | `0.0069813145444` | `0.013962616912` | `2.2088770318e-09` | `13.36868447` | `12.566370614` |
| `32` | `2` | `60` | `2` | `172461.39638` | `16.755161144` | `1.2097376955` | `0.013962627048` | `0.027925216725` | `8.8355003786e-09` | `17.978861438` | `17.80235837` |
| `32` | `2` | `120` | `0.5` | `1196520263` | `4.1887902048` | `19.120076191` | `0.00087266462599` | `0.001745329252` | `3.5851404167e-19` | `23.30973906` | `20.943951024` |
| `32` | `2` | `120` | `1` | `2393040525.9` | `8.3775804096` | `4.7074328447` | `0.001745329252` | `0.0034906585039` | `1.4340561667e-18` | `13.086758584` | `12.566370614` |
| `32` | `2` | `120` | `2` | `4786081051.9` | `16.755160819` | `1.1587116604` | `0.0034906585039` | `0.0069813170077` | `5.7362246665e-18` | `17.917363138` | `17.80235837` |
| `32` | `8` | `24` | `0.5` | `99.211422756` | `5.2794909245` | `62.634464384` | `0.054961096681` | `0.062765499067` | `1.3224064397e-09` | `67.921759713` | `26.387724763` |
| `32` | `8` | `24` | `1` | `198.42284551` | `10.562869784` | `15.215942907` | `0.10991115051` | `0.12544761995` | `3.3772044313e-07` | `25.794349497` | `15.832634858` |
| `32` | `8` | `24` | `2` | `396.84569102` | `21.141267433` | `3.6934920123` | `0.21979106709` | `0.25053721617` | `8.6151593246e-05` | `24.865591746` | `22.429566049` |
| `32` | `8` | `60` | `0.5` | `54321.935898` | `5.2775449687` | `39.327779456` | `0.0087959057908` | `0.0100524581` | `5.9676074304e-46` | `44.606580977` | `26.387724763` |
| `32` | `8` | `60` | `1` | `108643.8718` | `10.55508997` | `9.6490408023` | `0.017591809541` | `0.020104909143` | `1.5277032486e-43` | `20.206643872` | `15.832634858` |
| `32` | `8` | `60` | `2` | `217287.74359` | `21.110180068` | `2.3665343442` | `0.035183613309` | `0.040209798257` | `3.9109049166e-41` | `23.481740597` | `22.429566049` |
| `32` | `8` | `120` | `0.5` | `1507521065.9` | `5.2775449526` | `30.828657727` | `0.0021989770636` | `0.002513116644` | `1.1882806652e-106` | `36.106516819` | `26.387724763` |
| `32` | `8` | `120` | `1` | `3015042131.9` | `10.555089905` | `7.6157115467` | `0.0043979541271` | `0.005026233288` | `3.0419985028e-104` | `18.171429731` | `15.832634858` |
| `32` | `8` | `120` | `2` | `6030084263.7` | `21.11017981` | `1.8810646654` | `0.0087959082542` | `0.010052466576` | `7.7875161664e-102` | `22.992501034` | `22.429566049` |

*Table 13. Non-uniform longitudinal phase modulation $`\phi = n\theta + q + \lambda_{\mathrm{ph}}\sin q`$ at fixed parabolic latitude ($`n = 2, \beta = 10^{-4}, k = 10`$, `packet_277/raw/phase.json`, `8` rows, `32` and `64` azimuthal nodes). Relative linkage remains strictly $`H_{\mathrm{rel}} = -2`$, every $`\lambda_{\mathrm{ph}} \neq 0`$ strictly increases cost above uniform twist ($`\lambda_{\mathrm{ph}} = 0`$), $`\lambda_{\mathrm{ph}} = \pm 0.5`$ agree to $`\le 7.106 \times 10^{-15}`$, and `32` vs `64` max true relative diff is $`\le 4.912 \times 10^{-12}`$.*

| Angles | $`\lambda_{\mathrm{ph}}`$ | $`\int J`$ | $`H_{\mathrm{rel}}`$ | Cost $`/\sqrt{\beta}`$ | Avg. Current $`/\sqrt{\beta}`$ |
|---|---|---|---|---|---|
| `32` | `0` | `25.132741229` | `-2` | `35.070386354` | `-33.86563804` |
| `32` | `0.5` | `25.132741229` | `-2` | `36.886171106` | `-33.146300582` |
| `32` | `-0.5` | `25.132741229` | `-2` | `36.886171106` | `-33.146300582` |
| `32` | `1.5` | `25.132741229` | `-2` | `51.218236108` | `-28.474720724` |
| `64` | `0` | `25.132741229` | `-2` | `35.070386354` | `-33.86563804` |
| `64` | `0.5` | `25.132741229` | `-2` | `36.886171106` | `-33.146300582` |
| `64` | `-0.5` | `25.132741229` | `-2` | `36.886171106` | `-33.146300582` |
| `64` | `1.5` | `25.132741229` | `-2` | `51.218236109` | `-28.474720724` |

*Table 14. Longitudinal translation-averaging homotopy operator $`F_r - F = d\gamma`$ on period $`2\pi`$ (`packet_277/raw/average.json`, all `18` rows, `N = 32, 64`, harmonics $`m \in \{1, 3, 7\}`$, windows $`r \in \{0.25, 1, 2\pi\}`$). Every row verifies $`2\lvert A_m\rvert/r \le 1`$ (sharp $`L^2`$ primitive bound $`\|\gamma\|_2 \le r\sqrt{b}/2`$), exact homotopy residual $`\lvert B_m - 1 - i m A_m\rvert \le 1.308 \times 10^{-13}`$, and `N = 32` vs `64` max relative diff on $`\lvert A_m\rvert`$ $`\le 1.599 \times 10^{-14}`$.*

| $`N`$ | $`m`$ | $`r`$ | $`2\lvert A_m\rvert/r`$ | $`\lvert B_m - 1 - i m A_m\rvert`$ |
|---|---|---|---|---|
| `32` | `1` | `0.25` | `0.99826509419` | `5.5511151231e-17` |
| `32` | `1` | `1` | `0.97252952376` | `5.7955343352e-16` |
| `32` | `1` | `6.2831853072` | `0.31830988618` | `8.0860332263e-15` |
| `32` | `3` | `0.25` | `0.98447241715` | `3.7470027081e-16` |
| `32` | `3` | `1` | `0.77406303201` | `4.0029660425e-15` |
| `32` | `3` | `6.2831853072` | `0.10610329539` | `2.606204686e-14` |
| `32` | `7` | `0.25` | `0.91778718372` | `1.601186417e-15` |
| `32` | `7` | `1` | `0.25909329329` | `8.0971272765e-15` |
| `32` | `7` | `6.2831853072` | `0.045472840883` | `2.9342194198e-14` |
| `64` | `1` | `0.25` | `0.99826509419` | `3.8045456021e-17` |
| `64` | `1` | `1` | `0.97252952376` | `1.3345785899e-15` |
| `64` | `1` | `6.2831853072` | `0.31830988618` | `1.5224642953e-14` |
| `64` | `3` | `0.25` | `0.98447241715` | `6.5974250085e-16` |
| `64` | `3` | `1` | `0.77406303201` | `8.9708493625e-15` |
| `64` | `3` | `6.2831853072` | `0.10610329539` | `6.0327789316e-14` |
| `64` | `7` | `0.25` | `0.91778718372` | `3.6201613342e-15` |
| `64` | `7` | `1` | `0.25909329329` | `1.5687794105e-14` |
| `64` | `7` | `6.2831853072` | `0.045472840883` | `1.3079661156e-13` |

---

## 6. Tier III — Exclusions, Negative Controls, and `OPEN` Ledger

Every negative control, scope limitation, boundary exclusion, and unresolved mathematical problem across Packages 274–277 is recorded explicitly below:

1. **Package 274 Exclusions & Negative Controls (`packet_274/REJECTED.md`):**
   - Positive discrete eigenvalues in a finite box do not certify bound states on an open background whose essential spectrum starts at $`0`$; establishing negative-frequency instability requires stationarity of the profile and verification of admissible tangent directions.
   - Mode half-sums without restoring the double-subtracted vacuum volume compare unequal vacuum counts; tuning an upper frequency or mode-count cutoff to manufacture a sign change is rejected.
   - In Theorem 2.2, only $`N_1`$ is extremal while the glued pair is a trial configuration: reversing the interaction sign by rotating one copy does not claim an averaged dynamical force of either sign, nor does $`I_2 < 2 W[N_1]`$ constrain arbitrary $`H_{\mathrm{hopf}} = 2`$ saddle points.
   - The conformal stereographic controls in Table 3 are admissible non-extremal slices; the slow $`\alpha^{1/8}`$ tail of $`V_2/V_1`$ is retained transparently, and universal vanishing of $`V_2 = o(\sqrt{\beta})`$ across *all* minimizing sequences remains unproved.
2. **Package 275 Exclusions & Negative Controls (`packet_275/REJECTED.md`):**
   - A single regular colour preimage sheet does not fix tube diameter or transverse singular values; integer degree requires boundary/infinity specification.
   - Circular profiles alone yield only upper bounds, and minimizing $`U_{\mathrm{eq}}`$ or $`Y_{\mathrm{sq}}`$ alone does not select $`c = 0`$ (Table 4 confirms $`U_{\mathrm{eq}}(2) < U_{\mathrm{eq}}(0)`$).
   - Two separated degree-1 units on a shared plane can rearrange their common tail; the lower bound $`I_2`$ covers all maps in the sector including shared tails, while $`I_2 < 2 I_1`$ compares against two independent planes at the same $`\kappa`$.
   - Small twist $`\kappa \downarrow 0`$ carries a *finite nonzero* limiting axial current $`\pm 4\pi^2\sqrt{\beta}`$ despite zero Noether charge, and the $`8\pi^3\sqrt{\beta}\,\lvert m\rvert`$ ring excess does not stabilize thin rings against radial contraction (while heavily loaded or thick rings lie outside the thin-torus test).
3. **Package 276 Exclusions & Negative Controls:**
   - Combining a positive rigid-disk bending coefficient at one twist (`k = 0.5`) with a profile-relaxation correction at another twist (`k = 0.8`) is invalid (Table 9 confirms opposite signs `-3.4854512615` vs `+7.783203048`).
   - Vanishing of a variation at a centre point does not enforce orthogonality to translations, and finite-dimensional matrix inversion does not prove boundedness of $`H_0^+`$.
   - A single planar bending wave annihilates the odd $`p^3`$ term and misses helical descent; likewise, positive longitudinal tension $`\mathcal{T} > 0`$ alone does not guarantee stability (Table 8 confirms strict descent at $`k = 25.28125`$ where $`\mathcal{T} > 0`$).
   - **Explicit boundary exclusion (`k = 51.2` in Table 7):** At `k = 51.2`, the transverse-virial discrepancy between the two boundary resolutions (`level 0` vs `level 1`) equals $`0.09225796\ldots \ge 0.09225 > 10^{-3}`$; the row is preserved verbatim in `level0.json`/`level1.json` and Table 7 and strictly excluded from quantitative claims.
4. **Package 277 Exclusions & Negative Controls (`packet_277/REJECTED.md`):**
   - Cost per radian $`s_n`$ and cost per full turn $`2\pi s_n`$ differ by $`2\pi`$; minimizing work per length versus excess per turn yields distinct extrema, and $`s_n(0) = 0`$ at $`\alpha = 0`$ does not make the underlying $`4\pi n`$ line free.
   - Fixing $`k`$ as $`\beta \downarrow 0`$ or fixing $`\beta`$ as $`k \downarrow 0`$ does not solve the joint infimum; leading parabolic-disk convergence alone does not fix the growth rate of $`k`$ without the next-order logarithmic boundary layer (which requires replacing the parabolic cap with a conformal tail before smoothing).
   - Circularity of sublevel sets is established in area and weak perimeter measure along subsequences on strictly interior levels; the poles, far exterior, and pointwise preimage fibres are outside that statement.
   - Nonzero relative linkage $`H_{\mathrm{rel}}`$ does not imply nonzero Noether charge, and unconstrained competitors can store $`H_{\mathrm{rel}}`$ in detached Hopf balls rather than along connected through-going colour threads.

*Table 15. Complete `OPEN` problem ledger across Packages 274–277 (`13` open items, 100% bound to verified `packet_274..277/OPEN.md` archive paths inside `PAPER_LXXIV_PRIMARY_INPUTS.zip`).*

| ID | Pkg | Status | Primary Archive Path | Open Problem Statement |
|---|---|---|---|---|
| `O274-1` | `274` | `open` | `packet_274/OPEN.md` | Construct smooth static critical profiles with proper axial regularity and multipole tail (2), control out-of-basis residual, dilation, and lower spectrum, and evaluate $`R(x)`$ on a common open-space quadrature to test whether $`x R(x)`$ preserves sign from $`x \to \infty`$ down to small $`x`$. |
| `O274-2` | `274` | `open` | `packet_274/OPEN.md` | Establish attainment of $`I_1(\beta)`$ by a smooth static map or obtain a quantitative minimizing-sequence analogue of the multipole gluing argument, and control the interaction coefficient under shrinking to decide whether the small $`\beta`$ limit satisfies strict $`\mu_2 < 2\mu_1`$. |
| `O274-3` | `274` | `open` | `packet_274/OPEN.md` | Rule out or construct a nearly-minimizing sequence as $`\beta \downarrow 0`$ carrying nonzero mass of $`r_{\mathrm{s}}/\sqrt{\beta}`$ inside bounded $`d_2 \le K_{\mathrm{cut}}`$, deciding universality of $`V_2 = o(\sqrt{\beta})`$. |
| `O274-4` | `274` | `open` | `packet_274/OPEN.md` | Determine whether special spectral pairs exist with exact simultaneous cancellation of $`\Delta\mathcal{V}`$ and subleading divergence coefficients, and test existence of a common limit inside an explicitly specified window class. |
| `O275-1` | `275` | `open` | `packet_275/OPEN.md` | Allow the twist rate and transverse width to vary simultaneously along $`z`$ at fixed total turn count, deriving the next-order longitudinal-gradient cost beyond conformal profiles and comparing uniform twist against localized single-turn concentration. |
| `O275-2` | `275` | `open` | `packet_275/OPEN.md` | Prove attainment of $`I_n(\kappa)`$ on the straight plane at finite $`\kappa > 0`$ and stability beyond helical variations; determine the exact small $`\kappa`$ asymptotics of $`I_1(\kappa) - 4\pi`$ below the $`O(\kappa\lvert\log\kappa\rvert)`$ upper bound and analyze the joint $`\beta \downarrow 0, \kappa \downarrow 0`$ regime. |
| `O275-3` | `275` | `open` | `packet_275/OPEN.md` | Establish sufficiency conditions beyond the necessary static stress inequality, determine the dynamical end-state of radial ring contraction, and classify true finite-energy minimizers (potentially thick, heavily loaded, or moving) at $`H_{\mathrm{hopf}} = 2`$ in open $`\mathbb{R}^3`$. |
| `O276-1` | `276` | `open` | `packet_276/OPEN.md` | Establish existence of the exact open-plane radial helical branch with infinity control, locate its first linear instability threshold over all continuous $`p`$ and all azimuthal harmonics (beyond the sufficient criterion $`A^2 > 4\mathcal{T} D_s`$), and determine whether an earlier stable window exhibits isolated $`p^3`$ frequency splitting. |
| `O276-2` | `276` | `open` | `packet_276/OPEN.md` | Determine whether nonlinear writhe/buckling after releasing a helically unstable straight support transfers part of the spatial twist into centerline writhe while conserving total map topology, tracking linking of two regular colour fibres, momentum flux, length, and late-time relaxation. |
| `O276-3` | `276` | `open` | `packet_276/OPEN.md` | Analyze non-circular composite cross-sections with counter-flowing local currents giving net $`A = 0`$ (testing for other soft modes when the odd $`p^3`$ coefficient vanishes), as well as moving supports, boundary-loaded disks, and rings without a straight local limit. |
| `O277-1` | `277` | `open` | `packet_277/OPEN.md` | Determine the sharp constant (beyond the $`\Theta(\sqrt{\beta})`$ order) for a single turn at sufficient period when latitudes move freely at fixed $`(n, H_{\mathrm{rel}})`$, specifically testing whether cross-latitude area transfer at bounded slice unsigned flux $`J_*`$ can strictly beat the helical constant $`C_n`$. |
| `O277-2` | `277` | `open` | `packet_277/OPEN.md` | Establish attainment of $`I_n(k)`$ by a smooth map at each small finite $`\beta > 0`$, determine the next-order tail law and longitude convergence, and test stability of the optimal-pitch helical branch against period changes and longer-wavelength perturbations (noting tension remains $`\to 4\pi n`$). |
| `O277-3` | `277` | `open` | `packet_277/OPEN.md` | Determine the sharp cost scaling for arbitrary smooth loops in the short-period regime $`L/(\sqrt{\beta}\,\lvert H_{\mathrm{rel}}\rvert^{1/4}) \to 0`$ (where the $`r = L`$ lower bound persists) and compute the minimal energy barrier separating a single connected twisted thread from detached Hopf-ball competitors. |

---
