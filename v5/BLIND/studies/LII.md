# Study LII

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. Local notation, section and equation numbers belong to this study. Verify the action and the exterior in each argument. The common starting point is [A–C](../base/CORE.md). References to original tables and computations describe the source edition. A missing line is marked below.

## 1. Action, Field Kinematics, and Verification Architecture

All dynamical, static, and variational statements in this monograph refer strictly to the unmodified, potential-free determinantal $`S^2`$ sigma-model action on four-dimensional Minkowski spacetime $`\mathbb{R}^{1,3}`$ (signature $`-+++`$, $`c = 1`$) and its Euclidean counterpart on $`\mathbb{R}^4, S^4, T^4`$,

```math
\mathcal{L}_\alpha(N, \partial N) = -\bigl[F_\alpha(D) - F_\alpha(b)\bigr], \qquad F_\alpha(D) = \frac{\sqrt{D} + \alpha D}{1 + 2\alpha}, \qquad N(t, x) \in S^2 \subset \mathbb{R}^3,
```

with parameter $`\alpha \ge 0`$, $`c_\alpha = 1 + 2\alpha`$, and background normalization $`b = 1 - a^2 \in (0, 1]`$ (quiet uniform vacuum $`b = 1, a = 0`$, where $`F_\alpha(1) = (1 + \alpha)/(1 + 2\alpha)`$ and $`F'_\alpha(1) = \frac{1}{2}`$; uniform co-rotating equatorial background $`N_0(t) = R_3(at) e_1`$ with frequency $`a \in [0, 1)`$). With spatial derivatives $`Y_i = \partial_i N`$, velocity $`U = \partial_t N`$, $`B = \sum_i \lvert Y_i\rvert^2`$, pullback area 2-form $`\omega_{ij} = N \cdot (Y_i \times Y_j)`$, $`C = \sum_{i < j}\omega_{ij}^2`$, $`A = 1 + B + C`$, and tangent-plane operator $`K_0 = (1 + B)I - \sum_i Y_i \otimes Y_i`$, the exact four-dimensional Lorentzian determinantal invariant is

```math
D = -\det(\eta_{\mu\nu} + \partial_\mu N \cdot \partial_\nu N) = A - U \cdot K_0 U = 1 + \lvert\nabla N\rvert^2 - \lvert N_t\rvert^2 + \frac{1}{2}\sum_{i,j=1}^3 \lvert\partial_i N \times \partial_j N\rvert^2 - \sum_{i=1}^3 \lvert N_t \times \partial_i N\rvert^2,
```

with canonical momentum $`\Pi = 2 F'_\alpha(D) K_0 U`$ on the open admissibility domain $`D > 0`$. In 4D Euclidean signature, $`D_E = 1 + B + C`$ with $`B = \sum_{\mu=1}^4 \lvert\partial_\mu N\rvert^2`$, $`C = \sum_{\mu < \nu}\lvert\partial_\mu N \times \partial_\nu N\rvert^2`$, and conformal quartic functional $`j[N] = \frac{1}{4}\int C`$. In Packages **187–189**, the area-weighted spatial size of a localized texture with $`J = \int C > 0`$ is measured by its second central moment

```math
X = \frac{1}{J}\int x\,C\,d^3x, \qquad R^2 = \frac{1}{J}\int \lvert x - X\rvert^2 C\,d^3x.
```

Throughout this monograph:
- **Tier I (Continuum Theorems):** Analytical theorems and algebraic obstructions proved from the unmodified action under explicitly stated hypotheses, synchronized verbatim with the sealed `RESULT.md`, `OPEN.md`, and `REJECTED.md` boundaries of Packages 186–189.
- **Tier II (Verified Certificates, Tables 1–8):** Every numeric token in every row and column of Tables 1–8 is sign-sensitively bound by `verify_paper_lii.py` directly against primary JSON files inside `PAPER_LII_PRIMARY_INPUTS.zip`, with strict outward-only rounding (`floor` on lower bounds, `ceil` on upper bounds) for certified bounds, brackets, and thresholds.
- **Tier III (Exclusions & `OPEN` Ledger, Section 6 & Table 9):** Every rejected interpretation, numerical failure mode, and unclosed continuum or thermodynamic question across Packages 186–189 is documented explicitly with verified `packet_186..189/` archive provenance.

---

<a id="p186"></a>
## 2. Tightened $`S^4`$ $`\pi_4`$ Bound, Fold Index, Isotropic Obstructions, and $`\mathbb{R}P^2`$ Perimeter Law (Package 186)

### Tier I — Exact Continuum Results

**Theorem 2.1 (Tightened $`S^4`$ Bracket for $`j_*`$, Exact 4D Euclidean Infimum $`\inf E_\alpha`$, Critical Target-Measure Uniformity, and Infinite Negative Index & Nullity of the Best Trial Map).**
*Let $`D_E = 1 + B + C`$ on $`\mathbb{R}^4`$ or conformally on round $`S^4`$, $`j[N] = \frac{1}{4}\int_{S^4} C`$, and $`j_* = \inf_{[N] \neq 0} j[N]`$ over the nontrivial homotopy class of $`\pi_4(S^2) = \mathbb{Z}_2`$:*
1. *(Two-sided continuum bracket and homotopy certification.) On the conformal cylinder $`s = \log r`$, $`y \in S^3`$, with Hopf projection $`H = y e_3 y^{-1}`$ (height $`w`$, longitude $`\varphi`$), coordinates $`x = \cos f, X = x^2, Y = w^2, A = 1 - X, B_0 = 1 - Y, h = 1 - 2AB_0`$, cylinder map $`s = -t\,\mathrm{artanh}\,x + x c(X, Y)`$, quaternionic twist $`\chi = \sin f\,xw\,d(X, Y)`$, and independent two-variable height deformation $`z = G(h) + (1 - h^2)P(X, Y)`$ ($`G(\pm 1) = \pm 1, G' = g`$), positivity of $`T = t - A(c + 2Xc_X) > 0`$ and $`(1 \pm z)/(1 \pm h) > 0`$ certifies invertibility of $`s(x, w)`$ and an explicit smooth homotopy to $`\eta_2 \circ \Sigma\eta_2`$ (nontrivial in $`\pi_4(S^2) = \mathbb{Z}_2`$ via the Hopf fibration exact sequence $`S^1 \to S^3 \to S^2`$ and surjectivity of $`\Sigma : \pi_3(S^2) \to \pi_4(S^3)`$). Smooth polar collars $`f \mapsto f b(f)`$ ($`b = 0`$ on $`f \le \delta/2`$, $`b = 1`$ on $`f \ge \delta`$) preserve the homotopy at cost $`O(\delta^4)`$. Covering $`[0, 1]^2`$ by $`128 \times 128`$ outward-rounded dyadic cells, majorizing $`1/T`$ by $`[1 - (1 - T/m)^{24}]/[(1 - \eta^{24})T]`$, enclosing all `112` Gauss–Legendre nodes via exact integer Legendre sign tests and Markov derivative bounds, and bounding $`\pi`$ via Machin's alternating series lowers the Paper LI upper bound (`781.939863`) by `0.472441` to*

```math
4.90257 < \frac{2\pi^2}{3}\left(2\sqrt{\frac{2}{3}} - \frac{4}{3\sqrt{3}}\right)^2 \le j_* \le 781.467422.
```

2. *(Exact 4D Euclidean scaling infimum and universal non-attainment.) For any finite-energy nontrivial map $`N : \mathbb{R}^4 \to S^2`$ (and after $`O(\delta^4)`$-cost constant-ball cutoff around the stereographic pole for any smooth $`S^4`$ map), the spatial homothety $`N_\lambda(x) = N(\lambda x)`$ with $`t = \lambda^{-2}`$ yields*

```math
E_\alpha[N_\lambda] = \frac{1}{1 + 2\alpha}\int_{\mathbb{R}^4}\!\left[t\sqrt{t^2 + tB + C} - t^2 + \alpha(tB + C)\right]dx, \qquad \inf_{[N] \neq 0} E_\alpha = \frac{4\alpha}{1 + 2\alpha}\,j_*.
```

   *Because $`(tB + C)/(\sqrt{1 + B/t + C/t^2} + 1)`$ is strictly increasing in $`t > 0`$ whenever $`B > 0`$, homothety compression strictly reduces $`E_\alpha`$ on every nonconstant finite-energy map; hence $`\inf_{[N]\neq 0} E_\alpha`$ is **never attained** for any $`\alpha \ge 0`$ (in particular $`\inf E_0 = 0`$ is strictly unattained).*
3. *(Critical target-measure uniformity and infinite negative index & nullity of `alt-6-72`.) Let $`\mu = N_+(\lvert N^*\omega\rvert^2\,dV/4)`$ be the pushforward quartic-energy measure on $`S^2`$. Every orientation-preserving target diffeomorphism $`T`$ with area Jacobian $`A_T`$ obeys $`j[T \circ N] = \int_{S^2} A_T^2\,d\mu`$, so first variation along any target vector field $`Y`$ gives $`\delta j = 2\int_{S^2}\mathrm{div}\,Y\,d\mu`$. Consequently, at **every smooth critical map** of $`j`$, $`\mu`$ must be a constant multiple of target area (and when $`\mu = m\,dA`$ with $`m > 0`$ smooth, the target-orbit infimum is $`(4\pi)^2 / \int_{S^2} m^{-1}\,dA`$), and every smooth critical map of the nontrivial homotopy class (necessarily surjective onto $`S^2`$) carries an infinite-dimensional zero space generated by area-preserving target diffeomorphisms in addition to the conformal group $`SO_0(5, 1)`$. For the axisymmetric best trial profile `alt-6-72` with longitude-integrated height density $`m(z)`$, pointwise geodesic variations $`X = f(z)\partial_\varphi`$ supported in a regular interval give*

```math
\mathrm{Hess}_{\mathrm{geo}}\,j(X, X) = 2\int m'(z)\,z(1 - z^2)\,f(z)^2\,dz, \qquad \frac{m'(-1)}{16\pi^3} = \frac{8262685065040456723}{2078855011988041236480} > 0.
```

   *Because $`m'(z) > 0`$ and $`z < 0`$ on a nonempty open interval above $`z = -1`$, arbitrary smooth compactly supported $`f`$ on disjoint belts yield an **infinite-dimensional negative subspace** of $`\mathrm{Hess}_{\mathrm{geo}}\,j`$, while the open constant polar caps of the smoothed map generate an **infinite-dimensional radical** (exact quartic onset at $`dN = 0`$). Thus `alt-6-72` has infinite negative index and infinite nullity (independently confirmed non-stationary by exact height-flux divergence $`244692498324896560058263887686551 / 8017861257038270026413435760148480`$ at $`s = 0, w = 1/2`$), fully consistent with positive restricted eigenvalues in ten finite polynomial angular sectors.*

**Theorem 2.2 (Simple-Fold Divergence for $`\alpha > 0`$ vs. Pure-Root Two-Sheeted Radial Throat Energy and Exact Dirichlet Index).**
*Let an immersed spacetime sheet carry induced metric $`G`$ with volume density $`V = \sqrt{-\det G} > 0`$ and oriented spacetime projection Jacobian $`J_X = \det dX`$:*
1. *(Logarithmic non-integrability across a simple fold for every $`\alpha > 0`$.) On every regular graphical sheet, $`D = V^2/J_X^2`$ and $`\lvert d^4 x\rvert = \lvert J_X\rvert\,d^4\sigma`$, so the three integrand terms of $`(1 + 2\alpha)\mathcal{L}_\alpha`$ become $`V`$, $`\alpha V^2/\lvert J_X\rvert`$, and $`-(\sqrt{b} + \alpha b)\lvert J_X\rvert`$. Across any transverse simple fold $`J_X = \kappa u + O(u^2)`$ ($`\kappa \neq 0`$) with nondegenerate induced metric $`V = V_0 + O(u), V_0 > 0`$, the quadratic term $`\alpha V^2/\lvert J_X\rvert`$ behaves as $`\alpha V_0^2/(\lvert\kappa\rvert\lvert u\rvert)`$ and is **logarithmically non-integrable** for every $`\alpha > 0`$ (defining extended value $`+\infty`$ for the fixed projection $`X`$, while $`\lvert J_X\rvert`$ cannot be reconstructed from $`G`$ alone).*
2. *(Pure-root radial throat energy, rank-zero pullback, explicit negative Rayleigh test, and exact Dirichlet index.) For a static spherically symmetric curve $`N(r)`$ along a great circle of $`S^2`$ with angle $`\varphi(r)`$, conservation of angular flux gives $`r^2(1/\sqrt{1 + \varphi'^2} + 2\alpha)\varphi'/(1 + 2\alpha) = q`$, forcing finite slope on $`r > 0`$ whenever $`\alpha > 0`$. At $`\alpha = 0`$, $`q = \pm r_0^2`$ gives the regular two-sheeted throat $`\varphi' = \pm r_0^2/\sqrt{r^4 - r_0^4}`$ ($`r_l^2 = 1 - r_0^4/r^4`$, $`\varphi_l = r_0^2/r^2`$, total asymptotic arc separation $`2 C r_0`$ with $`C = \int_1^\infty du/\sqrt{u^4 - 1} = B(1/4, 1/2)/4`$, $`1/r`$ asymptotic tail $`r_0^2/r + O(r^{-5})`$, and zero 2-form on both sheets; static spatial sheet pairs always have vanishing squared 2-form sum, whereas non-static spacetime pairs can attain rank `4`). Subtracted against flat sheets on $`r \ge r_0`$, its energy is $`8\pi r_0^3(C + 1)/3`$ (and $`8\pi r_0^3 C/3`$ relative to two complete flat planes). Fixing asymptotic ends, the first (in-plane) normal Jacobi form $`\int(\lvert\nabla u\rvert^2 - 6r_0^4 u^2/r^6)\,dV`$ has exact Morse index `1` by Sturm oscillation (with explicit $`L^2`$ negative test $`v = \varphi_l = r_0^2/r^2`$ giving Rayleigh quotient $`-2 B(3/4, 1/2)/[r_0^2 B(1/4, 1/2)] < 0`$), while the orthogonal $`S^2`$-normal block decouples by reflection and reduces in $`\xi = (\varphi - \varphi(0))/r_0 \in (-C, C)`$, $`y = r_0/r = \mathrm{cn}(\sqrt{2}\xi \mid 1/2)`$ to the scale-independent Dirichlet spectrum $`\lambda_{k,n}`$ of $`-\partial_\xi^2 + k(k + 1)/y^2`$, yielding the exact total Morse index*

```math
\mathrm{ind}(r_0) = 1 + \sum_{k=0}^\infty (2k + 1)\,\#\{n \ge 1 : \lambda_{k,n} < r_0^2\},
```

   *which is finite for every $`r_0 > 0`$ and equals exactly `1` whenever $`2 C r_0 \le \pi`$ (i.e., $`r_0^2 \le \lambda_{0,1} = \pi^2/(4 C^2)`$).*

**Theorem 2.3 (Complex Null-Isotropy System, Cauchy Non-Preservation, and Quiet/Rotating Localization Obstructions).**
*In an orthonormal tangent frame $`(e_1, e_2 = N \times e_1)`$, let $`\psi_\mu = (e_1\cdot N_\mu + i e_2\cdot N_\mu)/\sqrt{2}`$, $`t = \psi\cdot\bar{\psi}`$, $`Z = \psi\cdot\psi`$, $`A_\mu = e_2\cdot\nabla_\mu e_1`$, and $`\mathcal{D}_\mu = \partial_\mu + i A_\mu`$:*
1. *(Exact complex equation and isotropy reduction.) The determinant identity $`D = (1 + t)^2 - \lvert Z\rvert^2`$ yields the exact Euler–Lagrange equation $`\mathcal{D}_\mu\{F'_\alpha(D)[(1 + t)\psi^\mu - Z\bar{\psi}^\mu]\} = 0`$. On the null-isotropy locus $`Z \equiv 0`$, $`t \ge 0`$ and $`\sqrt{D} = 1 + t`$, and in any stereographic chart $`w`$, $`Z \equiv 0`$ plus the field equation are locally equivalent to*

```math
(\partial w)^2 = 0, \qquad \partial_\mu(\Lambda\partial^\mu w) = 0, \qquad \Lambda = \frac{1 + 2\alpha(1 + t)}{1 + 2\alpha}, \qquad t = \frac{2\,\partial w \cdot \partial\bar{w}}{(1 + \lvert w\rvert^2)^2}.
```

   *On rank-2 regions, this classifies horizontally conformal maps whose 2D timelike fibers have horizontal mean-curvature vector $`2 H = (\mathrm{grad}\log\Lambda)_{\mathrm{hor}}`$ (minimal fibers at $`\alpha = 0`$). On a rotating background $`a \neq 0`$, convergence of first jets to the background forces $`\lvert Z_\infty\rvert = a^2/2 > 0`$, so no global isotropic solution approaches that background.*
2. *(Cauchy non-preservation at every $`\alpha \ge 0`$.) On a single great circle ($`X = \lvert\nabla f\rvert^2 - f_t^2`$, $`K = F'_\alpha(1 + X)`$), initial data with $`X = 0`$, $`f_t = v = \lvert\nabla f\rvert > 0`$, and unit normal $`n = \nabla f/v`$ satisfy*

```math
\partial_t X\big|_{t=0} = -\frac{2vK[\Delta f - \nabla^2 f(n, n)]}{K - 2K'v^2},
```

   *with strictly positive denominator for every $`\alpha \ge 0`$. On any compact smooth spherical transition layer in $`\mathbb{R}^3`$, the radial mean-curvature term $`2 f_r/r \neq 0`$ breaks $`Z = 0`$ immediately at $`t = 0^+`$. Moreover, two non-parallel plane null waves $`\psi = \varepsilon(c k f' + d l g')`$ ($`k\cdot l \neq 0`$, including orthogonal real polarizations) generate $`Z = 2\varepsilon^2 c d (k\cdot l) f' g' + o(\varepsilon^2)`$ in the overlap region, which nonlinear corrections cannot cancel.*
3. *(Global quiet-background localization exclusions.) On the quiet vacuum ($`b = 1`$, $`N \to e`$ at spatial infinity):*
   - *(Rank $`\le 1`$ on any open time interval, all $`\alpha \ge 0`$.) Every component $`f = N_i`$ satisfies $`(\partial f)^2 = 0`$ and $`\Box f = 0`$, forcing $`\mathrm{Hess}\,f : \mathrm{Hess}\,f = 0`$ and vanishing second fundamental form on every regular spatial level surface; compactness of regular level sets (Sard's theorem) excludes every nonconstant localized smooth rank $`\le 1`$ isotropic packet on any open interval.*
   - *(Proper spherical cap at $`\alpha = 0`$.) Any global ($`t \ge 0`$) smooth finite-energy pure-root isotropic solution staying inside a fixed proper cap around $`e`$ has bounded stereographic $`w`$ solving $`\Box w = \Box(w^2) = 0`$; Kirchhoff $`L^3`$ decay of free compactly supported approximations forces $`\|w\partial w\|_2 \to 0`$ and hence $`w \equiv 0`$ by energy conservation.*
   - *(Complete classification of speed-1 traveling profiles $`N(x, y, t - z)`$, all $`\alpha \ge 0`$.) Characteristic derivatives cancel identically, leaving $`w_x^2 + w_y^2 = 0`$ and $`\partial_x(\Lambda w_x) + \partial_y(\Lambda w_y) = 0`$ on every transverse slice. For $`\alpha > 0`$, constancy of $`\Lambda`$ forces flat metric $`t(dx^2 + dy^2)`$ on a curved unit sphere, ruling out even local transverse variation ($`N = \gamma(t - z)`$, forced constant by finite total energy). For $`\alpha = 0`$, each nonconstant transverse slice is entire holomorphic or antiholomorphic with removable infinity and nonzero degree, contradicting constant-degree homotopy to distant zero-degree cap slices as $`\lvert z\rvert \to \infty`$. Finally, Derrick scaling on stationary isotropic 3D profiles yields $`\int t = \alpha\int t^2/(1 + 2\alpha)`$, excluding nonconstant finite-energy statics at $`\alpha = 0`$ and requiring $`\sup t \ge 2 + 1/\alpha`$ at $`\alpha > 0`$ (and similarly in the rest frame of any uniform subluminal translation).*

**Theorem 2.4 ($`\mathbb{R}P^2`$ Projector Lattice: Exact Independent Spectrum, Open Weak-Coupling Disorder + Perimeter Law, Initial Penalty Slope, and Hard-Constraint Flat Sectors).**
*On the 4D periodic torus $`V = L^4`$ with directors $`n_x \in S^2/\{\pm 1\}`$, nearest-sign chords $`u_i = \mathrm{sgn}(n_x\cdot n_{x+i})n_{x+i} - n_x`$, star cost $`[\sqrt{D} - 1 + \alpha(D - 1)]/(1 + 2\alpha)`$ (or bounded pure-quartic cost $`\sum_{i < j}\lvert u_i \times u_j\rvert^2`$) at coupling $`\beta \ge 0`$, plaquette defect penalty $`\lambda_2 \ge 0`$ on $`\sigma_f = \prod_{e \in \partial f}\mathrm{sgn}(n_x\cdot n_y)`$, traceless tensor $`q_x = n_x n_x^{\mathsf{T}} - I/3`$, $`Q = V^{-1}\sum_x q_x`$, and $`m_2 = \mathrm{tr}\,Q^2`$:*
1. *(Exact independent-point spectrum and defect density.) At $`\beta = \lambda_2 = 0`$, $`\langle m_2\rangle = 2/(3V)`$ and Binder cumulant $`U = 1 - 5\langle m_2^2\rangle/(7\langle m_2\rangle^2) = 2/(7V)`$. On the $`S^2`$ double cover, the sign kernel $`K(n, m) = \mathrm{sgn}(n\cdot m)`$ annihilates even spherical harmonics and has odd eigenvalues $`k_{2j+1} = (-1)^j\binom{2j}{j}/[2^{2j+1}(j + 1)]`$ of multiplicity $`4j + 3`$ ($`k_1 = 1/2`$, $`k_3 = -1/8`$, $`\|K\|_{\mathrm{HS}}^2 = 1`$), giving exact plaquette mean $`\mathrm{Tr}\,K^4 = 1 - 8/\pi^2`$, exact defect density $`4/\pi^2`$, and for every simple even loop of perimeter $`p \ge 4`$,*

```math
3 \cdot 2^{-p} \le \langle W\rangle \le 3 \cdot 2^{-p} + \frac{1}{4}\,8^{-(p - 2)}.
```

2. *(Open weak-coupling region of simultaneous disorder and two-sided perimeter law.) For any fixed compact aspect-ratio window in $`(0, \infty)`$ and fixed $`\alpha \ge 0`$, there exists $`\varepsilon > 0`$ such that whenever $`\beta, \lambda_2 \ge 0`$ and $`\beta + \lambda_2 < \varepsilon`$ on sufficiently large tori (sides $`< L/4`$), Dobrushin influence contraction gives $`\langle m_2\rangle = \Theta(1/V)`$ (both upper and lower positive constants), while coarse-grained block decomposition into the rank-3 orthogonal projector $`P(n, m) = 3 n\cdot m`$ plus error $`\|E_h\|_\infty \le 16\cdot 4^{-B}`$, two-layer cluster factorization preserving $`SO(3)`$-scalar interval weights, and polymer ratio induction ($`\lvert\log(\langle W\rangle / (3\cdot 2^{-p}))\rvert \le C_6 \kappa p/B`$) prove*

```math
\exp(-Cp) \le \langle W\rangle \le \exp(-cp) \qquad (0 < c < C)
```

   *(zero area tension; valid identically for sufficiently weak pure-quartic coupling). Moreover, exact plaquette differentiation at $`\beta = \lambda_2 = 0`$ gives the strictly positive initial perimeter slope*

```math
\lim_{p\to\infty} p^{-1}\partial_{\lambda_2}\log\langle W\rangle\big|_{0} = 3\!\left(\frac{8}{\pi^2} - \frac{3}{4}\right) > 0.
```

3. *(Hard-constraint flat sectors.) At $`\lambda_2 = \infty`$, every contractible loop has holonomy `+1` identically, while the four global 1-cycle periods on $`T^4`$ take values in $`\{\pm 1\}^4`$ and are conserved by every admissible single-site update; twisting a director by $`\pi`$ along one coordinate generates an explicit positive-measure flat sector inaccessible from the trivial start.*

### Tier II — Primary-Verified Data Tables (Package 186)

#### Table 1. Package 186: Tightened $`S^4`$ Rational Certificates, Smoothed $`L^2`$ Residual, Truncated vs. South-Belt Geodesic Hessian, and Radial Throat Thresholds

| Benchmark / Case | Parameters | Primary Metric A | Primary Metric B | Control / Outward Bound |
|---|---|---|---|---|
| Tightened $`S^4`$ rational certificates (`alt-*`) | $`112`$ Gauss nodes, depth `24` | `alt-4-36`: `781.468987`, `alt-5-48`: `781.467806` | `alt-6-60`: `781.467422`, `alt-6-72`: `781.467422` | outward $`j_* \le 781.467422`$, $`g_{\min} \ge 0.717090`$ |
| Best trial `alt-6-72` dyadic enclosure & residual | $`\delta = 0.01`$, order `32 / 64 / 96` | $`T \in [0.665420, 1.329615]`$, $`\eta = 0.332923`$ | $`J_{96} = 781.467421788`$, $`L^2`$-res `0.498139` | unit err `1.332e-15`, non-stationary |
| Truncated angular sectors (`bestmode-96-5`) | `10` sectors, `75` modes each | `(0, 0)` min `0.0138093`, `(1, -1)` min `0.0375952` | `(1, 0)` min `0.7353960`, `(2, -2)` min `0.3598112` | `0` neg / `0` zero inside finite poly basis |
| Non-axial target shear vs. phase (`nonaxial-64`) | `alt-6-72`, $`\varepsilon = \pm 0.2, \pm 0.4`$ | shear: `781.467424` (exact const, $`s_{\mathrm{rms}} = 0.444055`$) | phase `0.2`: `785.529475`, `0.4`: `797.715629` | strict increase under phase shift |
| Four disjoint south-pole belts (`belt-96`) | $`\zeta \in [2^{-14}, 2^{-13}] \ldots [2^{-8}, 2^{-7}]`$ | Hess `-1.3345e-08`, `-2.1272e-07` | Hess `-3.3528e-06`, `-5.0482e-05` | exact $`m'(-1)/(16\pi^3) = 0.00397463 > 0`$ |
| Pure-root radial throat (`throat-512`) | $`n = 512`$, $`C = 1.31102878`$ | $`\lambda_{0,1} = 1.4355355`$, $`\lambda_{0,2} = 5.7420880`$ | $`\lambda_{1,1} = 4.8568501`$, $`\lambda_{2,1} = 10.2746228`$ | Rayleigh bound `-0.91389316` ($`r_0 = 1`$) |

#### Table 2. Package 186: Cauchy Isotropy-Breaking Wave Collisions and 4D $`\mathbb{R}P^2`$ Projector Lattice Benchmarks

| Benchmark / Case | Parameters | Primary Metric A | Primary Metric B | Control / Status |
|---|---|---|---|---|
| 2D perpendicular cross (`cross-128-4-0.08`) | $`128^2`$, $`A = 0.08`$, $`\alpha = 0`$ / `0.1` | $`\alpha = 0`$: pair `0.047744`, single `6.235e-06` | $`\alpha = 0.1`$: pair `0.047736`, single `6.149e-06` | $`\min D = 0.995875`$, drift `3.005e-05` |
| 2D perpendicular cross (`cross-128-4-0.04`) | $`128^2`$, $`A = 0.04`$, $`\alpha = 0`$ / `0.1` | $`\alpha = 0`$: pair `0.011910`, single `3.450e-07` | $`\alpha = 0.1`$: pair `0.011910`, single `3.453e-07` | $`\min D = 0.999743`$, $`O(A^2)`$ scaling `4.008` |
| 1D head-on collision (`collision-480-3-0.08`) | $`n = 480`$, $`A = 0.08`$, $`\alpha = 0`$ / `0.1` | $`\alpha = 0`$: pair `0.088292`, single `6.657e-07` | $`\alpha = 0.1`$: pair `0.088241`, single `6.662e-07` | $`\min D = 0.999991`$, drift `9.447e-06` |
| 4D $`\mathbb{R}P^2`$ independent point (`rp-16-1536-2`) | $`16^4`$, $`\lambda_2 = 0, \beta = 0`$, 2 starts | $`\langle m_2\rangle`$: `1.067e-05` / `1.035e-05` (exact `1.017e-05`) | defect: `0.405222` / `0.405349` (exact `0.405285`) | $`\langle W_4\rangle`$: `0.189555` / `0.189301` (exact `0.189431`) |
| 4D $`\mathbb{R}P^2`$ penalty crossover (`16^4, beta = 0`) | $`\lambda_2 = 0.3, 0.325, 0.35, 0.5`$ | `0.3`: `5.265e-05` / `5.558e-05`; `0.325`: `0.000115` / `0.000101` | `0.35`: `0.060935` / `0.060954`; `0.5`: `0.110310` / `0.110474` | finite-volume jump; thermo order `OPEN` |
| Hard-constraint sectors (`sector-12-1024-4`) | $`12^4`$, $`\lambda_2 = \infty, \beta = 0`$, twisted vs. trivial | twisted: $`\langle m_2\rangle = 0.030254`$ $`\pm`$ `0.000099` | trivial: $`\langle m_2\rangle = 0.121877`$ $`\pm`$ `0.000239` | `def = 0`, `W_4 = 1`, non-ergodic sectors |

---

<a id="p187"></a>
## 3. Exact Radius Non-Closure, Directed Channels, Triaxial Virials, and Static Integrability (Package 187)

### Tier I — Exact Continuum Results

**Theorem 3.1 (Exact Non-Closure of the Area-Weighted Radius for Every $`\alpha \ge 0`$ via Interior Velocity Swap and Static Area-Preserving Shears).**
*Let $`R^2 = J^{-1}\int \lvert x - X\rvert^2 C`$ ($`C = \sum_{i < j}\omega_{ij}^2`$, $`J = \int C > 0`$) on the quiet background ($`b = 1`$):*
1. *(Exact velocity-swap refutation for all $`\alpha \ge 0`$.) Place a smooth $`H = +1`$ Hopf shell $`q = (\cos F(r), \hat{x}\sin F(r))`$ inside $`2 < r < 3`$ (with $`N = e_1`$ outside and inside), and inside $`r < 2`$ place four disjoint balls $`B_\delta(\pm p_1 e_1)`$, $`B_\delta(\pm p_2 e_1)`$ ($`p_2 > p_1 > \delta`$), each carrying the same planar rank-1 map $`N = (\cos f, \sin f, 0)`$, $`f = f_0\eta(\lvert\xi\rvert/\delta)`$. Activating transverse velocity $`U = g e_3`$ ($`g = g_0(\xi_1/\delta)\eta(\lvert\xi\rvert/\delta)`$, $`\lvert g_0\rvert < 1`$) either on the inner pair $`\pm p_1 e_1`$ (State 1) or on the outer pair $`\pm p_2 e_1`$ (State 2) keeps **literally the same** initial map $`N(0, x)`$, $`D = (1 + \lvert\nabla f\rvert^2)(1 - g^2) > 0`$, regular nondegenerate hyperbolic evolution (with multiplicity-2 characteristics at $`\alpha = 0`$), and identical global budgets $`(H = +1, W, Q = 0, P = 0, L = 0, X = 0, \dot{X} = 0, R, \dot{R} = 0)`$. Because $`\omega_{ij} = 0`$ on the interior balls while $`\dot{\omega}_{ij} = \partial_i f\partial_j g - \partial_j f\partial_i g`$ gives $`\ddot{C} = 2\lvert df \wedge dg\rvert^2`$, subtracting the two normalized second moments yields the exact strict gap*

```math
\ddot{R}_2 - \ddot{R}_1 = \frac{2(p_2^2 - p_1^2)}{RJ}\int_{B_\delta}\lvert df \wedge dg\rvert^2\,d^3\xi = \frac{16\pi(p_2^2 - p_1^2)f_0^2 g_0^2}{3\delta RJ}\int_0^1 u^2\eta(u)^2\eta'(u)^2\,du > 0
```

   *at **every** $`\alpha \ge 0`$, unconditionally refuting any closed instantaneous law $`\ddot{R} = G(R, \dot{R}, W, Q, P, L)`$ (and identifying the weighted area-creation moment $`\int(r^2 - R^2)\lvert df \wedge dg\rvert^2`$ as an additional instantaneous observable).*
2. *(Pointwise-static equal-area-form shears and single-snapshot anisotropy discriminator.) For the inverse-stereographic $`H = +1`$ map $`N = q e_1 q^{-1}`$ of scale $`L`$ ($`\sigma = 4L/(r^2 + L^2)`$, $`J = 32\pi^2/L`$, $`R = L`$, $`W_{\mathrm{base}} = 16\pi^2 L + 32\pi^2\alpha/[(1 + 2\alpha)L]`$), applying the smooth area-preserving target flows $`(h, \varphi) \mapsto (h, \varphi + \varepsilon h^k)`$ ($`h = e_1\cdot N`$, $`k = 1, 2`$) with $`U = 0`$ preserves the entire initial 2-form $`\omega_{ij}(x)`$, all spatial moments of $`C`$, and $`(\dot{R} = 0, Q = 0, P = 0, L = 0)`$. By strict convexity and vanishing linear term in $`\varepsilon`$, the continuum equation $`W_k(\varepsilon) = 1.08 W_{\mathrm{base}}`$ has a unique positive root $`\varepsilon_k > 0`$ for every $`L > 0`$. From $`N_{tt} = K^{-1}\Pi_T[\sum_i\partial_i S_i + \sum_i S_i\partial_i\log F'(A)]`$, $`\ddot{R} = -(RJ)^{-1}\int\sum_{ij}\partial_i[(r^2 - R^2)\omega_{ij}]\,N\cdot(N_{tt}\times Y_j)\,d^3x`$ yields numerically opposite acceleration signs for the two maps in the $`\alpha = 0.04`$ experiment (Table 3), while on every regular preimage the single-snapshot trace-to-area excess equals $`B/(2\sqrt{C}) - 1 = \frac{1}{2}g_k^2`$ ($`g_k = \varepsilon k h^{k-1}(1 - h^2)`$), taking values $`\varepsilon_1^2/2 > 0`$ versus `0` on the equator preimage $`h = 0`$ without evaluating time derivatives.*

**Theorem 3.2 (Spatial $`SO(2)`$ Weights, Quiet Finite-Energy Speed-1 Exclusion, and Exact Pure-Root Conformal String Transverse-Shift Doublet).**
1. *(Zero spatial $`SO(2)`$ internal weight on the homogeneous orbit.) Linearizing $`N = (\cos y\cos\theta, \cos y\sin\theta, \sin y)`$, $`\theta = at + \psi`$, around the uniform rotating orbit yields decoupled dispersion relations $`\omega_y^2 = a^2 + b(k^2 + q^2)`$ and $`\omega_\psi^2 = (f/M)(k^2 + q^2)`$ with $`f = (b^{-1/2} + 2\alpha)/(1 + 2\alpha)`$, $`M = (b^{-3/2} + 2\alpha)/(1 + 2\alpha)`$. Both tangent field polarizations carry **spatial $`SO(2)`$ internal weight `0`** (even when cones coincide); weights $`\pm 1`$ and $`\pm 2`$ arise only from orbital harmonics $`e^{im\varphi}`$ or tensor components of $`\omega_{\mu\nu}`$ and $`T_{\mu\nu}`$ (whose transverse traceless quadratic part $`f[b y_i y_j + \psi_i\psi_j]^{\mathrm{TF}}`$ vanishes on plane waves along $`z`$).*
2. *(Exact quiet-background speed-1 finite-energy exclusion for all $`\alpha \ge 0`$.) Let $`N(x, y, z - t)`$ be a smooth finite-total-energy solution on the quiet background ($`b = 1`$) traveling rigidly at speed `1`. Then $`D = A_\perp = 1 + \lvert N_x\rvert^2 + \lvert N_y\rvert^2 + \lvert N_x \times N_y\rvert^2`$, $`w - p_z = F_\alpha(A_\perp) - F_\alpha(1) \ge 0`$, $`p_z = \Pi\cdot N_t \ge 0`$, and concavity of $`F_\alpha`$ gives $`\lvert p_\perp\rvert^2 \le 2 p_z[F_\alpha(A_\perp) - F_\alpha(1)]`$, ensuring integrability of the transverse flux and hence $`\partial_{z - t}\int_{\mathbb{R}^2}(w - p_z)\,dx\,dy = 0`$. Finite total 3D energy forces the constant to vanish, eliminating all transverse gradients and forcing $`N`$ constant for every $`\alpha \ge 0`$ (without assuming $`Z = 0`$; compare Theorem 2.3(3)).*
3. *(Exact pure-root string doublet vs. $`\alpha > 0`$ and rotating axisymmetric exclusions.) At $`\alpha = 0`$ on the quiet background, the degree-1 conformal map $`U(x, y) = (2x, 2y, r^2 - 1)/(1 + r^2)`$ generates an exact nonlinear traveling transverse-shift doublet $`N = U(x - X(z - t), y - Y(z - t))`$ for **arbitrary smooth** $`X, Y`$, with infinite total energy (tension $`4\pi`$ per unit length) but finite excess energy $`4\pi[(X')^2 + (Y')^2]`$ per cross-section matching carried momentum ($`\omega = \lvert k\rvert`$, disk inertia $`4\pi R^2/(1 + R^2)`$). For $`\alpha > 0`$, degree $`n`$ cross-sections have unattained tension infimum $`4\pi\lvert n\rvert`$, while on the rotating background ($`a > 0`$) every nonconstant strictly axisymmetric transverse stationary string $`N(\rho)`$ ($`d_2 = 0, d_0 \ge b, d_1 \ge 0`$) is excluded by the strict transverse virial $`F_\alpha(d_0 + d_1) - F_\alpha(b) \ge F'_\alpha(d_0 + d_1)d_1`$. On a quiet periodic cell, the exact equatorial helix $`N = (\cos(\ell\cdot x), \sin(\ell\cdot x), 0)`$ has latitudinal dispersion $`\omega_y^2 = \lvert\xi\rvert^2 - [(\ell\cdot\xi)^2 + \lvert\ell\rvert^2]/(1 + \lvert\ell\rvert^2)`$, exhibiting a low $`\xi`$ unstable band.*

**Theorem 3.3 (Triaxial Stretching Virials, Transverse-Width Curvature, Conditional Constraint Index, and Far-Field Infinite Negative Morse Index).**
*In the grand-canonical reduction $`I[N] = \int[F_\alpha(D(N, u)) - F_\alpha(b)]\,dx`$ with $`u = aK - vZ - \Omega N_\varphi`$ on $`D > 0`$ (positive-definite velocity Hessian $`2F'_\alpha K_0 - 4F''_\alpha(K_0 U)\otimes(K_0 U) > 0`$):*
1. *(Triaxial and transverse-width virials.) Under independent rescalings $`x'_i = e^{t_i} x_i`$, first and second virial integrands are $`F'_\alpha D_i - \Delta F`$ and $`F''_\alpha D_i D_j + F'_\alpha D_{ij} - F'_\alpha(D_i + D_j) + \Delta F`$. For isotropic transverse scaling ($`y = x^2`$, $`z`$ fixed), $`I(y) = y^{-1}\int[F_\alpha(d_0 + d_1 y + d_2 y^2) - F_\alpha(b)]`$ obeys at stationarity $`I = \int F'_\alpha(d_1 + 2d_2)`$ and*

```math
I''(1) = \int\bigl[F''_\alpha(d_1 + 2d_2)^2 + 2 F'_\alpha d_2\bigr]\,dx,
```

   *which is strictly negative whenever $`d_2 \equiv 0`$ and $`d_1 \not\equiv 0`$, while permitting both signs algebraically when $`d_2 > 0`$ (necessary for an unconstrained minimum of $`I`$, insufficient for full stability).*
2. *(Conditional susceptibility index and far-field infinite negative Morse index.) On a regular level set of $`C' = (dP, dL, dQ)`$ where the symmetry-reduced canonical Hessian $`H = (W - vP - \Omega L - \mu Q)''`$ and response matrix $`S = C'^* H^{-1} C'`$ are invertible, $`H`$-orthogonal decomposition yields $`n_-(H\rvert_{\ker C'^*}) = n_-(H) - n_-(S)`$ and $`(\partial_v P)_{L, Q} = S_{PP} - S_{Pc} S_{cc}^{-1} S_{cP}`$ ($`c = (L, Q)`$). However, whenever $`\Omega \neq 0`$, placing disjoint high-tangential-momentum wavepackets at arbitrarily large cylindrical radii makes $`\Omega L`$ grow linearly with lever arm at bounded $`W`$; similarly, for $`\Omega = 0, \lvert v\rvert > s = \sqrt{b}, \mu = 0`$, high $`k`$ latitudinal packets satisfy $`\omega/\lvert k\rvert \to s < \lvert v\rvert`$. In both regimes, the quadratic canonical form possesses an **infinite-dimensional negative subspace** (which finitely many linear constraints cannot remove), excluding smooth regular constrained local minima (saddles remain unexcluded).*

**Theorem 3.4 (Static Singular-Value Integrability, Exact Opposite-Puncture Infimum $`4\pi\lvert n\rvert d`$, Quiet 3D Scaling, and Leading Quadratic Phase Radiation).**
1. *(Exact static integrability and opposite-puncture infimum.) In terms of the two singular values $`s_1, s_2`$ of $`\nabla N`$ ($`B = s_1^2 + s_2^2, C = s_1^2 s_2^2, A = 1 + B + C`$), quiet static finite energy is equivalent to integrability of $`B + C`$ for $`\alpha > 0`$ and of $`\min(B, \sqrt{B}) + \sqrt{C}`$ for $`\alpha = 0`$ (with UV obstructions persisting on rotating slices at fixed $`b > 0`$ because $`D(aK) \ge b A`$). For two pinned opposite degree $`\pm n`$ punctures separated by distance $`d`$ with quiet asymptotics, closedness of $`\omega`$ forces $`\int\lvert\omega_{\mathrm{tan}}\rvert \ge 4\pi\lvert n\rvert`$ on every separating plane, proving $`W \ge 4\pi\lvert n\rvert d`$. At $`\alpha = 0`$, thin tubes $`U(x_\perp / [\delta g(z)])`$ ($`\delta \downarrow 0`$) prove*

```math
\inf W_{\pm n}(d) = 4\pi\lvert n\rvert d \qquad (\alpha = 0,\;\text{strictly unattained for } n \neq 0),
```

   *whereas for every $`\alpha > 0`$ each puncture already carries infinite UV energy.*
2. *(Quiet 3D scaling and Hopf floor.) Under 3D quiet dilation $`N(x/L)`$, $`W(L) = (1 + 2\alpha)^{-1}\int[L\sqrt{L^4 + BL^2 + C} - L^3 + \alpha(BL + C/L)]`$; at $`\alpha = 0`$, $`W'(1) = \int\{\sqrt{A}[1 + (1 + s_1^2)^{-1} + (1 + s_2^2)^{-1}] - 3\} > 0`$ for every nonconstant map (excluding finite-energy statics and giving $`\inf W = 0`$ in $`H \neq 0`$). For $`\alpha > 0`$, Coulomb-gauge Sobolev inequalities ($`\|A_0\|_6 \le c\|\omega\|_2`$, $`\|\omega\|_{6/5} \le \|\omega\|_1^{2/3}\|\omega\|_2^{1/3}`$) yield $`W \ge c_\alpha \lvert H\rvert^{3/4}`$, while every fixed compact $`C \not\equiv 0`$ map has a finite scaling minimum (at $`L^2 = 2\alpha/(1 + 2\alpha)`$ for the conformal Hopf family).*
3. *(Leading $`O(\varepsilon^4)`$ phase radiation on the rotating background.) Starting from a pure latitudinal oscillation $`y = O(\varepsilon)`$ of frequency $`\nu`$ on $`a > 0`$, the exact Noether current forces the linear phase wave $`M\psi_{tt} - f\Delta\psi = S = -\partial_t j_2^0 - \partial_i j_2^i`$ with $`j_2^0 = af(\lvert\nabla y\rvert^2 - y^2) + 2a F''_\alpha(b)(-y_t^2 + b\lvert\nabla y\rvert^2 + a^2 y^2)`$ and $`j_2^i = -af y_t\partial_i y`$. At wavenumber $`k = 2\nu\sqrt{M/f}`$, the second-harmonic outgoing radiation power is*

```math
\langle\Pi_\psi\rangle = \frac{(2\nu)k}{32\pi^2 f}\int_{S^2}\lvert\widehat{S}_2(k\hat{n})\rvert^2\,d\hat{n},
```

   *which vanishes at $`O(\varepsilon^4)`$ if and only if the full spherical Fourier trace vanishes (monopole cancellation alone is insufficient, and two non-overlapping copies carry interference factor $`1 + e^{2i\delta}e^{-ik\hat{n}\cdot d}`$ whose zeros do not cover $`S^2`$); at $`a = 0`$, reflection symmetry keeps pure meridional motion strictly on a great circle with zero quadratic phase source.*

### Tier II — Primary-Verified Data Tables (Package 187)

#### Table 3. Package 187: Exact Velocity-Swap Convergence, Static Equal-Budget Opposite Accelerations, and Pure-Root String Doublet

| Benchmark / Case | Parameters | Primary Metric A | Primary Metric B | Control / Status |
|---|---|---|---|---|
| Exact velocity swap (`patch.json`, $`\alpha = 0`$) | $`p = 0.42, 1.30`$, $`\delta = 0.12`$, $`112^3`$ | $`R = 2.501591461`$, $`W = 394.7232577`$ | $`\Delta\ddot{R}_{112} = 4.89483225\times 10^{-5}`$ | radial `4.89481537e-05` (rel `3.449e-06`) |
| Exact velocity swap (`patch.json`, $`\alpha = 0.04`$) | same map $`N(0, x)`$, $`112^3`$ | $`R = 2.501591461`$, $`W = 538.6644533`$ | $`\Delta\ddot{R}_{112} = 4.89483225\times 10^{-5}`$ | $`\int\lvert df\wedge dg\rvert^2 = 0.05100065`$, $`\min D = 1`$ |
| Preregistered static shear (`radius-1.0-96`) | $`L = 1.0, \alpha = 0.04, W = 183.179858`$ | `k = 1`: `div 0.590245`, `gradF -1.010434`, $`\ddot{R} = -0.420189`$ | `k = 2`: `div 0.591810`, `gradF -1.013260`, $`\ddot{R} = -0.421450`$ | $`\Delta\ddot{R} = -0.00126104`$ (`div +0.001565`, `gradF -0.002826`) |
| Preregistered static shear (`radius-0.7-96`) | $`L = 0.7, \alpha = 0.04, W = 137.430011`$ | `k = 1`: `div 1.062536`, `gradF -1.249287`, $`\ddot{R} = -0.186751`$ | `k = 2`: `div 1.069896`, `gradF -1.258572`, $`\ddot{R} = -0.188676`$ | same sign, converged gap `-0.00192586` |
| Exploratory opposite-sign witness (`crossing.json`) | $`L = 0.60211181640625, W = 123.669530`$ | `ord 112` jet: `+0.0005021076`, `-0.0006439075` | `ord 112` spec: `+0.0005021076`, `-0.0006439075` | gap `0.0011460152`, `80 -> 112` max shift `5.60e-09` |
| Conformal string doublet (`string-192 / 384`) | $`\alpha = 0`$, $`R = 7.833333 / 7.916667`$ | `192`: $`I_{xx} = 12.307069`$ (exact `12.364861`) | `384`: $`I_{xx} = 12.354512`$ (exact `12.369015`) | $`I_{xy} = 9.613\times 10^{-18}`$, $`\pi/2`$ const `12.354510` |

#### Table 4. Package 187: Free $`d_2 > 0`$ Search, Compact $`H = 1`$ Zoom-Core Releases, Radial Phase Radiation, and Opposite-Hopf Pairs

| Benchmark / Case | Parameters | Primary Metric A | Primary Metric B | Control / Status |
|---|---|---|---|---|
| Free $`d_2 > 0`$ descent (`search-21-1-*`) | $`21^3`$, $`m = 1, v = 0.5, \Omega = 0`$ | action: $`\int d_2`$: `0.175518` $`\to`$ `1.449e-26` | residual: $`\int d_2`$: `0.175518` $`\to`$ `5.121e-12` | `L2`-res `4.482e-06` / `0.013063`, collapsed |
| Free $`d_2 > 0`$ descent (`search-21-2-*`) | $`21^3`$, $`m = 2, v = 0.88, \Omega = 0.045`$ | action: $`\int d_2`$: `5.372211` $`\to`$ `8.329e-27` | $`I_{\mathrm{end}} = 1.226\times 10^{-11}`$, $`L^2`$-res `3.306e-06` | `max amp = 5.453e-07`, collapsed to vacuum |
| Compact $`H = 1`$ zoom core (`zoom-core-80`) | $`h = 0.075, L = 0.9, t = 0.4`$ | $`\alpha = 0`$: $`R`$: `0.455869` $`\to`$ `0.252406` (cap `0.155043`) | $`\alpha = 0.04`$: $`R`$: `0.455869` $`\to`$ `0.375515` (cap `0.511767`) | $`\min D = 1`$, $`\lvert\delta W/W\rvert \le 1.54\times 10^{-4}`$ |
| Radial phase radiation (`radial-3072`, $`t = 112`$) | $`a = 0.35, A = 0.45`$, $`\alpha = 0`$ vs `0.1` | $`\alpha = 0`$: $`W(B_8)/W_0 = 0.0001606`$, far phase `0.020224` | $`\alpha = 0.1`$: $`W(B_8)/W_0 = 0.0001609`$, far phase `0.019749` | $`\min D = 0.304216`$, $`\lvert\delta W/W\rvert = 2.582\times 10^{-8}`$ |
| Relaxed $`H = \pm 1`$ pair (`64^3, d \approx 3.2`) | $`v_\perp = 0.1`$, twist `0` vs $`\pi`$ | `0`: $`\Delta W_0 = -3.454487`$, $`\Delta d_{\mathrm{exc}} = -1.424866`$ | $`\pi`$: $`\Delta W_0 = +4.308484`$, $`\Delta d_{\mathrm{exc}} = +0.540832`$ | cert to `t = 4.2` (`0`) vs `5.6` ($`\pi`$) |
| Relaxed $`H = \pm 1`$ pair (`80^3, d \approx 3.2`) | box `16.0`, $`v_\perp = 0.1`$, `0` vs $`\pi`$ | `0`: $`\Delta W_0 = -3.517741`$, $`\Delta d_{\mathrm{exc}} = -1.442291`$ | $`\pi`$: $`\Delta W_0 = +4.373548`$, $`\Delta d_{\mathrm{exc}} = +0.545997`$ | cert to `t = 4.2` (`0`) vs `5.6` ($`\pi`$) |

---

<a id="p188"></a>
## 4. Connected Single-Map Higher-Order Radial Turns and Exact Velocity Reversal (Package 188)

### Tier I — Exact Continuum Results

**Theorem 4.1 (Exact Kinematic Radial Identities, Static Acceleration Functional $`\mathcal{S}[N]`$, and Fourth-Order Cauchy Jet $`R^{(4)}(0)`$).**
*For any smooth finite-moment map $`N(t, x)`$ with $`J = \int C > 0`$ on the quiet background ($`b = 1`$), let $`v = \lvert x - X\rvert^2 - R^2`$ and $`\ell_i = N\cdot(U \times Y_i)`$ ($`\omega_t = d\ell`$):*
1. *(Exact first and second radial derivatives.) Differentiating $`X`$ and $`R^2`$ yields on every Cauchy slice*

```math
2R\dot{R} = \frac{1}{J}\int v C_t, \qquad 2R\ddot{R} = \frac{1}{J}\int v C_{tt} - \frac{4R\dot{R}J_t}{J} - 2\lvert\dot{X}\rvert^2 - 2\dot{R}^2, \qquad C_{tt} = 2\bigl(\lvert d\ell\rvert^2 + \langle\omega, d\ell_t\rangle\bigr),
```

   *with $`(\ell_t)_i = N\cdot(N_{tt} \times Y_i + U \times \partial_i U)`$. At pointwise rest ($`U = 0`$), $`g = N_{tt} = (cK)^{-1}\Pi_T\sum_i\partial_i(c S_i)`$ ($`c = 2F'_\alpha(A)`$, $`S_i = K Y_i`$) gives the exact acceleration functional*

```math
\mathcal{S}[N] = -\int\sum_{i,j}\partial_i(v\omega_{ij})\,N\cdot(g \times Y_j)\,d^3x, \qquad \ddot{R}(0) = \frac{\mathcal{S}[N]}{RJ},
```

   *and time-reversibility at $`U = 0`$ annihilates all odd derivatives $`R^{(2m+1)}(0) = 0`$ identically.*
2. *(Exact fourth-order Cauchy jet and area-center drift shift.) Writing $`\tau = t^2`$, $`N = N_0 + \frac{1}{2}\tau g + \frac{1}{24}\tau^2 l + o(\tau^2)`$ ($`N_0\cdot l = -3\lvert g\rvert^2`$), and $`H = \Pi_T\,\mathrm{div}\{c[K Y_i - \lvert U\rvert^2 Y_i + (U\cdot Y_i)U]\} - (\Pi\cdot U)N`$, the fourth time derivative obeys $`\Pi_T l = (cK)_0^{-1}\Pi_T[2 H_1 - 6(cK)_1 g]`$ (including the variation $`-g(N\cdot\mathrm{div}(cS))/2`$ of the tangent projector), yielding*

```math
R^{(4)}(0) = \frac{12}{R_0}\!\left[\frac{\int v C_2 - 2 R_0 R_1 \int C_1}{J_0} - \lvert X_1\rvert^2 - R_1^2\right], \qquad R_1 = \frac{\ddot{R}(0)}{2}, \qquad X_1 = \frac{X_{tt}(0)}{2}.
```

   *Even when total momentum vanishes ($`P = 0`$), the area-center acceleration $`X_{tt}`$ need not vanish, shifting the central-moment fourth derivative relative to the fixed-origin moment by exactly $`-3\lvert X_{tt}\rvert^2/R_0`$ (verified independently via geodesic-path central differences $`12[R(q) + R(-q) - 2R(0)]/q^2`$).*

**Theorem 4.2 (Exact Symmetry-Protected Equal $`W`$, Equal $`\ddot{R}`$ Height-Band Splitting on a Single Connected Map).**
*Consider either the connected $`H = +1`$ Hopf map (where $`O = \mathrm{diag}(-1, 1, -1)`$ obeys $`N(Ox) = -O N(x)`$) or the twisted connected $`H = 0`$ hemispherical map $`N = (1, \mathrm{Re}\,w, \mathrm{Im}\,w)/\sqrt{1 + \lvert w\rvert^2}`$, $`w = 4L(x_2 + i x_3)/(r^2 + L^2)`$ pre-twisted in longitude by $`2L x_1/(r^2 + L^2)`$ (where $`O = \mathrm{diag}(-1, 1, -1)`$ obeys $`N(Ox) = \mathrm{diag}(1, 1, -1) N(x)`$). In both sectors, the symmetry preserves target height $`h = N_1`$, reverses longitude-shear sign, and flips $`x_1 \mapsto -x_1`$. For any two smooth longitude shifts $`f(h)`$ and $`g(h)`$ supported on disjoint height bands separated by an open gap, comparing $`f + g`$ against $`f - g`$ on the same single connected map guarantees **without parameter tuning** exact equality of $`W`$, $`C`$, $`R`$, $`J`$, $`\ddot{R}`$, and the spatial integrals of every local scalar jet ($`C, C_{tt}, C^{(4)}`$) weighted by $`1`$ and by $`r^2`$ (matched on the $`g`$-band via the coordinate change $`x \mapsto Ox`$ and identical on the $`f`$-band), while the axial area-center accelerations obey $`X_{tt}(f \pm g) = u \pm v`$ ($`u = X_{tt}(f), v = X_{tt}(g)`$), producing the exact central-moment fourth-order splitting*

```math
R^{(4)}_{f+g}(0) - R^{(4)}_{f-g}(0) = -\frac{12 u v}{R(0)}.
```

**Theorem 4.3 (Exact Zero-Momentum Interior-Velocity Reversal and Opposite Third-Order Radial Turns on a Single Connected Map).**
*On a single connected axisymmetric map $`N`$ with longitude shear $`0.9 z`$, consider smooth area-preserving interior velocity fields $`U = u(h)(e_1 \times N)`$ vanishing near the vacuum pole:*
1. *(Pointwise area preservation and Borsuk–Ulam zero-momentum existence.) Because $`U`$ is divergence-free with respect to $`dh \wedge d\varphi`$, $`d\ell = 0`$ and hence $`\omega_t \equiv 0`$, $`C_t \equiv 0`$, $`\dot{R} = 0`$, and $`\dot{X} = 0`$ hold identically. On any 3-dimensional linear space of smooth profiles $`u(h)`$ supported away from the vacuum pole, compactness ensures $`D > 0`$ on a sufficiently small coefficient sphere $`S^2`$, on which the continuous odd map $`u \mapsto (Q_1, P_1) \in \mathbb{R}^2`$ must vanish by the Borsuk–Ulam theorem (otherwise normalizing gives an odd map $`S^2 \to S^1`$ whose equator restriction has odd degree, contradicting null-homotopy on the hemisphere); axial equivariance enforces $`L_1 = -Q_1 = 0`$ and all transverse budgets `0`.*
2. *(Exact time-reversal parity and third-order turn functional.) Reversing $`U \mapsto -U`$ on the **literally identical** map $`N`$ preserves $`D = A - U\cdot K U`$, $`W`$, $`R`$, $`\dot{R} = 0`$, $`\ddot{R}`$, and all even radial derivatives identically, while inverting every odd radial derivative. In particular,*

```math
R'''(0) = -\frac{1}{RJ}\int\sum_{i,j}\partial_i(v\omega_{ij})\,(\partial_t^2\ell)_j, \qquad (\partial_t^2\ell)_j = U\cdot(g \times Y_j) + N\cdot(k \times Y_j + 2g \times \partial_j U + U \times \partial_j g),
```

   *($`g = N_{tt}, k = N_{ttt}`$) flips sign identically under $`U \mapsto -U`$. Consequently, at any regular compensated state satisfying simultaneously $`\ddot{R}(0) = 0`$ and $`R'''(0) \neq 0`$, Taylor expansion yields $`R_\pm(t) = R(0) \pm \frac{1}{6}R'''_+(0) t^3 + O(t^4)`$, realizing opposite immediate radial turns (expansion vs. contraction) from identical $`(N, R, W, Q = 0, P = 0, L = 0, \dot{R} = 0, \ddot{R} = 0)`$. In Package 188, simultaneous zero acceleration and nonzero $`R'''(0)`$ at compensated budgets are supported numerically by root bracketing and grid refinement at $`\alpha = 0.04`$ (Table 6) in both $`H = +1`$ and the contractible $`H = 0`$ lift $`q = (\cos F, \hat{x}\sin F)`$, $`F = \kappa\sin(2\arctan(r/L))`$, $`N = q e_1 q^{-1}`$ (explicitly homotopic to vacuum via $`F \mapsto t F`$, with connected full $`\mathbb{R}^3`$ support); a separate continuum proof of existence of an exact simple root with $`R'''(0) \neq 0`$ remains open (`188-O2`).*

### Tier II — Primary-Verified Data Tables (Package 188)

#### Table 5. Package 188: Connected Pointwise-Static Matched Pairs ($`R^{(4)}`$ Splitting), Symmetry Height-Band Identity, and Free-Evolution Confirmation ($`\alpha = 0.04`$)

| Benchmark / Case | Parameters | Primary Metric A | Primary Metric B | Control / Status |
|---|---|---|---|---|
| Static $`H = 1`$ at $`\ddot{R} = 0`$ (`pair-1-96-zero-fft`) | $`R = 0.6023208491, W = 123.6978985`$ | $`R^{(4)}_1 = -7.04191170`$, $`R^{(4)}_2 = -6.74344921`$ | $`\ddot{R}_1 = -3.725\times 10^{-15}`$, $`\Delta\ddot{R} = -3.108\times 10^{-16}`$ | `128-fd`: `-7.04191186` / `-6.74344991` |
| Static $`H = 1`$ at $`L = 1`$ (`pair-1-96-1-fft`) | $`R = 1.0, W = 183.1798577, \ddot{R} = -0.420189`$ | $`R^{(4)}_1 = +0.36955851`$, $`R^{(4)}_2 = +0.51447157`$ | geodesic `q = 1e-4`: `0.36955852` / `0.51447113` | matched to `3.64e-09` / `-4.39e-07` |
| Static $`H = 0`$ hemisphere (`pair-0-96-1--0.12`) | $`R = 1.0, W = 75.6126101, \ddot{R} = +7.617693`$ | $`R^{(4)}_1 = -805.633428`$, $`R^{(4)}_2 = -819.354018`$ | geodesic `q = 1e-4`: `-805.635673` / `-819.356293` | $`O(q^2)`$ error `-0.002245` / `-0.002275` |
| Disjoint height bands (`smooth-bands-0-160`) | $`H = 0, n = 160`$, $`f \pm g`$ | $`u = +0.00364169`$, $`v = -0.03551173`$ | exact $`-12uv/R = +0.00155187`$ | direct $`\Delta R^{(4)} = +0.00155196`$ |
| Disjoint height bands (`smooth-bands-1-160`) | $`H = 1, n = 160`$, $`f \pm g`$ | $`u = +0.00045706`$, $`v = +0.00007757`$ | exact $`-12uv/R = -4.254803\times 10^{-7}`$ | direct $`\Delta R^{(4)} = -1.995440\times 10^{-7}`$ (noise floor) |
| Free release at $`t = 0.10`$ (`256^2`) | `H = 1 zero` vs `H = 0 L = 1` | `H = 1`: $`\Delta R_{\mathrm{corr}} = +4.500963\times 10^{-7}`$ | `H = 0`: $`\Delta R_{\mathrm{corr}} = -4.482464\times 10^{-5}`$ | both signs match $`R^{(4)}_2 - R^{(4)}_1`$ |

#### Table 6. Package 188: Exact Velocity Reversal ($`U \mapsto -U`$) on a Single Connected Map and Free-Evolution Opposite Radial Turns ($`\alpha = 0.04`$)

| Benchmark / Case | Parameters | Primary Metric A | Primary Metric B | Control / Status |
|---|---|---|---|---|
| $`H = 1`$ reversal jet (`reversal-1-112-fft`) | $`R = 0.603975277, W = 120.7575974`$ | $`R'''_+ = +0.03486926`$, $`R'''_- = -0.03486926`$ | $`\ddot{R} = -8.379\times 10^{-15}`$, $`\sigma_{\min} = 0.053946`$ | $`\lvert Q_1\rvert = 1.30\times 10^{-13}, \lvert P_1\rvert = 1.80\times 10^{-13}`$ |
| $`H = 0`$ hemisphere jet (`reversal-0-112-fft`) | $`R = 1.0, W = 73.8406400, \ddot{R} = +7.842629`$ | $`R'''_+ = +0.01600125`$, $`R'''_- = -0.01600125`$ | $`\sigma_{\min} = 3.475681`$, $`Q_1 = 8.80\times 10^{-16}`$ | odd splitting on expanding base |
| $`H = 0`$ contractible lift (`lift-0-112-fft`) | $`\kappa = 1.9, R = 1.536435207, W = 559.9228579`$ | $`R'''_+ = -0.03713270`$, $`R'''_- = +0.03713270`$ | $`\ddot{R} = -7.110\times 10^{-15}`$, bracket `+0.030060` / `-0.303741` | $`\sigma_{\min} = 8.121414`$, $`Q_1 = 4.55\times 10^{-15}`$ |
| Free release $`H = 1`$ at $`t = 0.01`$ (`384^2`) | `native-reversal-1-112-fft-384-1` | $`R_+ - R_0 = +2.791198\times 10^{-9}`$ | $`R_- - R_0 = -8.821911\times 10^{-9}`$ | gap `+1.161311e-08`, half-dt `+1.161311e-08` |
| Free release $`H = 1`$ turnover at $`t = 0.025`$ | `native-reversal-1-112-fft-384-1` | $`R_+ - R_0 = -2.706583\times 10^{-8}`$ | $`R_- - R_0 = -2.077110\times 10^{-7}`$ | expanding branch already turns inward |
| Free release $`H = 0`$ lift at $`t = 0.01`$ (`512^2`) | `native-lift-0-112-fft-512-1` | $`R_+ - R_0 = -7.330166\times 10^{-9}`$ | $`R_- - R_0 = +5.054599\times 10^{-9}`$ | gap `-1.238476e-08`, $`\min D = 1.000000001`$ |

---

<a id="p189"></a>
## 5. Dual Cones, Circular Null Orbits, Counter-Wave Sign Reversal, 3D Collisions, and Floquet Dichotomy (Package 189)

### Tier I — Exact Continuum Results

**Theorem 5.1 (Exact Dual-Cone Characteristic Symbols, Circular Null-Ray Equations, and Sharp $`0 < L^2 < 4/27`$ Stable-Orbit Criterion).**
*In an orthonormal tangent frame with $`2 \times 4`$ Jacobian $`J`$, $`M = \eta + J^{\mathsf{T}} J`$, $`h = M^{-1}`$, and $`Z = I_2 - J h J^{\mathsf{T}} = (I_2 + J\eta^{-1} J^{\mathsf{T}})^{-1} > 0`$ on $`D > 0`$:*
1. *(Exact dual-cone factorization and global causality.) Expanding $`\det[\eta + (J + t u\xi^{\mathsf{T}})^{\mathsf{T}}(J + t u\xi^{\mathsf{T}})]/\det M = (1 + t u^{\mathsf{T}} J h \xi)^2 + t^2 (h^{\mu\nu}\xi_\mu\xi_\nu)(u^{\mathsf{T}} Z u)`$ and differentiating $`F_\alpha(D)`$ factors the characteristic determinant of the 2-component system into the product of two inverse Lorentzian metrics,*

```math
h = (\eta + J^{\mathsf{T}} J)^{-1}, \qquad h_2 = \theta h + (1 - \theta)\eta^{-1}, \qquad \theta = \frac{1}{1 + 2\alpha\sqrt{D}},
```

   *which coincide with multiplicity `2` at $`\alpha = 0`$ (and may touch along special directions for $`\alpha > 0`$). By Schur complement, $`h^{tt} < 0`$ and $`h_2^{tt} < 0`$ everywhere on $`D > 0`$, so coordinate time $`t`$ is a global time function for both cones (no closed timelike/null loop exists in spacetime; only the spatial projection of a null ray can close). On the homogeneous rotating orbit, transverse limiting speed is $`s = \sqrt{b}`$ and phase speed is $`[1 + \theta(b^{-1} - 1)]^{-1/2}`$.*
2. *(Exact circular null-ray criterion and sharp pure-root conformal orbit threshold.) For $`V = \partial_t + \Omega\partial_\varphi`$ on $`r = r_0, z = 0`$, a spatial circle is a null geodesic of covariant inverse $`g`$ if and only if $`g(V, V) = 0`$ and $`(\partial_t + \Omega\partial_\varphi)(g_{\mu t} + \Omega g_{\mu\varphi}) - \frac{1}{2}(\partial_\mu g_{ab}) V^a V^b = \kappa(t)(g_{\mu t} + \Omega g_{\mu\varphi})`$ in both normal coordinates $`\mu = r, z`$ (for a stationary axisymmetric nondegenerate $`t\varphi`$-block, $`\Omega`$ is constant, $`\kappa = 0`$, and $`\partial_r g(V, V) = \partial_z g(V, V) = 0`$); linear stability of a periodic ray requires boundedness of all powers of the reduced symplectic monodromy matrix (unit-modulus multipliers with trivial Jordan blocks). On the exact quiet pure-root ($`\alpha = 0`$) stationary conformal cylinder of degree `1`, $`f = 2\arctan(L/r)`$, longitude $`-\varphi`$, the optical azimuthal square radius is $`H(r) = r^2 + 4 L^2 r^2/(r^2 + L^2)^2`$; with $`u = r^2/L^2`$, circular null geodesics solve $`L^2 = 4(u - 1)/(1 + u)^3`$ ($`u > 1`$, unique maximum $`4/27`$ at $`u = 2`$). Hence:*

```math
\text{A radially stable inner circular null geodesic and unstable outer orbit exist} \iff 0 < L^2 < \frac{4}{27} \qquad (\lvert d\rvert = 1,\;\alpha = 0).
```

   *At $`L^2 = 4/27`$ the two orbits coalesce into an inflection point with no restoring well. For arbitrary conformal degree $`\lvert d\rvert = k \ge 1`$, $`f = 2\arctan((L/r)^k)`$, circular orbits solve $`L^2 = 4k^3 u^{1 - 1/k}(u - 1)/(u + 1)^3`$ ($`u = (r/L)^{2k} > 1`$), with a unique maximum given by $`(h - 2)u^2 + 4u - h = 0`$ ($`h = 1 - 1/k`$), strictly below which a stable inner orbit and unstable outer orbit again exist independently of the sign of $`d`$.*

**Theorem 5.2 (Cylindrical Scaling Action, Periodic-History Zero Virial Load, High-Frequency Ray Force, and Rotating Static Scaling Dichotomy).**
1. *(Exact scaling action and periodic-history zero total load.) For cylindrical rescaling $`N(t, x) = n(t, x/R)`$ with $`\lambda = R^2`$, $`v = 1 - \lvert U\rvert^2`$, $`B_u = v B + \sum_{i=1}^2(U\cdot Y_i)^2`$, $`C = \lvert Y_1 \times Y_2\rvert^2`$, the exact invariant satisfies $`\lambda^2 D = v\lambda^2 + B_u\lambda + C`$. Under canonical-momentum rescaling $`\Pi_R = R^{-2}\pi(y)`$, $`\partial_R W = -R^{-1}\int(T^{xx} + T^{yy})\,d^2x`$ (with background stress subtracted). For any truly $`T`$-periodic cylindrical history with finite virial moment $`\int\lvert x\rvert\lvert T^{0i}\rvert\,d^2x < \infty`$, multiplying $`\partial_t T^{0i} + \partial_j T^{ji} = 0`$ by $`x_i`$ proves*

```math
\int_0^T dt\int_{\mathbb{R}^2}(T^{xx} + T^{yy})\,d^2x = \left[\int_{\mathbb{R}^2}(x T^{0x} + y T^{0y})\,d^2x\right]_0^T = 0
```

   *identically for every $`\alpha \ge 0, a \in [0, 1)`$ (whereas the sum of carrier and wave loads is not separately conserved).*
2. *(High-frequency ray load and static cylindrical scaling dichotomy.) On the inner circular orbit of the quiet pure-root conformal cylinder ($`0 < L^2 < 4/27`$), geometric-optics waves of azimuthal number $`m`$ and positive actions $`J_+, J_-`$ carry work $`(J_+ + J_-)\lvert m\rvert/\sqrt{H}`$, whose scale derivative has the **same strictly negative sign** across single, equal, and unequal counter-wave actions:*

```math
\frac{d W_{\mathrm{wave}}}{dL} = -(J_+ + J_-)\frac{\lvert m\rvert L u}{H^{3/2}} < 0.
```

   *For static planar carriers of nonzero degree $`d \neq 0`$: (i) on the quiet background ($`a = 0`$) with $`\alpha > 0`$, $`W \ge 4\pi\lvert d\rvert + \alpha\int C/(1 + 2\alpha)`$ gives infimum $`4\pi\lvert d\rvert`$ escaping to $`R \to \infty`$ (no global minimizer); (ii) at $`\alpha = 0, a > 0`$, $`B_u^2 \ge 4 v C`$ forces strictly positive scale derivative on every co-rotating static map, excluding finite stationary scales; (iii) for $`\alpha > 0, a > 0`$, every fixed compact shape of degree $`d \neq 0`$ has an interior scaling minimum solving $`\int[(2v\lambda + B_u)/(2\sqrt{v\lambda^2 + B_u\lambda + C}) - \sqrt{b} + \alpha(v - b - C/\lambda^2)]\,d^2y = 0`$, though rotating infinity breaks $`SO(2)`$-equivariance around $`e_1`$ and requires full 2D relaxation.*

**Theorem 5.3 (3D Wave-Packet Collision Conventions, Equatorial Invariance, and Sufficient Global Timelike-Drift No-Trapped-Surface Criterion).**
*For free 3D collisions of localized wave packets on $`D > 0`$:*
1. *(Equatorial invariance and matched-quadrature energy separation.) The equatorial plane $`N_3 \equiv 0`$ is strictly invariant under the full PDE, so parallel equatorial packets never excite latitude on any smooth interval. Where the longitude map $`\psi`$ satisfies $`D_\psi > 0`$, defining $`W_\psi`$ as the exact canonical energy of the equatorial projection evaluated on the **identical 6-chord spatial quadrature** yields exact zero residual ($`W - W_\psi = 0`$) on every equatorial flow (whereas mixing centered longitude differences with 6-chord total energy creates spurious defects).*
2. *(Sufficient global no-trapped-surface certificate.) Along any spatial unit normal $`n`$, the two characteristic speeds solve $`g^{tt}\lambda^2 - 2 g^{tn}\lambda + g^{nn} = 0`$, with $`\max\lambda \le 0 \iff g^{tn} \ge 0`$ and $`g^{nn} \le 0`$. If a constant spatial vector $`V \in \mathbb{R}^3`$ satisfies*

```math
-1 + \lvert V\rvert^2 + \lvert N_t + \partial_V N\rvert^2 < 0
```

   *everywhere on a time slice, then $`(1, V)`$ lies strictly inside both characteristic cones $`h`$ and $`h_2`$ throughout the slice. Because $`x\cdot V`$ attains a maximum on any closed smooth surface with $`V\cdot n > 0`$ (and for $`V = 0`$ every outward direction is admissible), **no closed trapped surface exists on that slice**. Conversely, failure of this sufficient test does not by itself establish a trapped surface.*

**Theorem 5.4 (Pure-Root Exact Periodic Two-Wave Floquet Spectrum, $`k_\perp = 0`$ Klein–Gordon Neutrality, and $`\alpha > 0`$ Riccati Obstruction to Timelike Periodic Pumps).**
*In spherical coordinates $`N = (\sqrt{1 - z^2}\cos\varphi, \sqrt{1 - z^2}\sin\varphi, z)`$ with $`X = \partial\varphi\cdot\partial\varphi`$, $`Y = \partial z\cdot\partial z`$, $`T = \partial\varphi\cdot\partial z`$, $`D = 1 + (1 - z^2)X + Y/(1 - z^2) + XY - T^2`$, linearizing latitude $`z`$ around any exact equatorial solution $`\Phi`$ ($`p = \partial\Phi, D_0 = 1 + p^2, c_0 = 2F'_\alpha(D_0)`$) gives $`\partial_\mu[c_0(D_0\eta^{\mu\nu} - p^\mu p^\nu)\partial_\nu z] + c_0 p^2 z = 0`$:*
1. *(Exact pure-root periodic two-wave graph and $`k_\perp = 0`$ Klein–Gordon conjugation.) At $`\alpha = 0`$, the 1+1 equatorial graph $`(x, \Phi) = \frac{1}{2}[A(\sigma + t) + B(\sigma - t)]`$ with $`\lvert A'\rvert = \lvert B'\rvert = 1`$ and $`x_\sigma > 0`$ (angles $`\theta + \varepsilon\cos(\sigma + t)`$ and $`-\theta + \varepsilon\cos(\sigma - t)`$, $`\sin\theta = a/J_0(\varepsilon)`$, $`\lvert\theta\rvert + \varepsilon < \pi/2`$) is an exact spatially periodic solution of cell length $`2\pi J_0(\varepsilon)\cos\theta`$ whose transverse-equation coefficients are $`2\pi`$-periodic in $`t`$ while the equatorial phase advances by $`2\pi a`$ per period (i.e., $`\pi/2`$ at $`a = 1/4`$), with transverse mode equation at wavenumber $`k_\perp`$ given by*

```math
z_{tt} - z_{\sigma\sigma} + \left[\frac{k_\perp^2}{2}(1 + A'\cdot B') - A'_\Phi B'_\Phi\right]z = 0.
```

   *Whenever $`k_\perp = 0`$ and the phase derivatives are strictly monotonic ($`A'_\Phi > 0, B'_\Phi < 0`$ everywhere, averages $`\pm a`$), the global diffeomorphism $`\xi = \frac{1}{2}(A_\Phi(\sigma + t) - B_\Phi(\sigma - t))`$, $`\tau = \frac{1}{2}(A_\Phi(\sigma + t) + B_\Phi(\sigma - t))`$ conjugates the full Cauchy problem exactly to the constant-coefficient Klein–Gordon equation $`z_{\tau\tau} - z_{\xi\xi} + z = 0`$, so that for every quasimomentum $`q`$ the **complete untruncated neutral Floquet spectrum** is the closure of the multiplier ladder*

```math
\mu_{j,\pm} = \exp\!\left(\pm 2\pi i\sqrt{a^2 + (j + q)^2}\right), \qquad j \in \mathbb{Z},
```

   *contained in the unit circle $`S^1`$ (for instance, at $`a = 1/4, q = 0`$, the accumulation point $`1`$ belongs to the closure while lying outside the ladder itself), with zero instability bands at any $`q`$ (whereas for $`k_\perp \neq 0`$, the periodic potential yields parametric growth confirmed numerically by finite Galerkin computations on the specified profile in Table 8, with neutral $`\varepsilon = 0`$ control).*
2. *(Exact $`\alpha > 0`$ Riccati obstruction to smooth timelike periodic equatorial pumps.) For any smooth spatially periodic 1+1 equatorial solution $`\Phi(t, x)`$ whose gradient remains inside a compact subset of the strictly timelike regular domain ($`\Phi_t = q\cosh\xi, \Phi_x = -q\sinh\xi, 0 < q < 1, d = 1 - q^2`$), the instantaneous sound speed squared is $`c^2 = d(1 + 2\alpha\sqrt{d})/(1 + 2\alpha d^{3/2}) = 1 - q^2/T_0`$ ($`T_0 = 1 + 2\alpha d^{3/2}`$), characteristic velocities are $`\lambda_\pm = \tanh(\xi \pm \mathrm{artanh}\,c)`$, and global Riemann invariants $`r_\pm = \xi \pm \int dq/(qc)`$ satisfy*

```math
\partial_{r_\pm}\lambda_\pm = \frac{1 - \lambda_\pm^2}{2(1 - c^2)}\bigl(1 - c^2 + qcc'\bigr), \qquad 1 - c^2 + qcc' = -\frac{3\alpha q^4\sqrt{d}}{T_0^2} < 0 \qquad (\alpha > 0).
```

   *Integrating factors $`h_i > 0`$ ($`\partial_j\log h_i = (\partial_j\lambda_i)/(\lambda_i - \lambda_j)`$) turn $`y = h_i\partial_x r_i`$ along the $`i`$-th characteristic into the Riccati equation $`y' = -(\partial_i\lambda_i/h_i) y^2`$ with strictly positive coefficient. Any spatially nonconstant derivative takes positive values somewhere on the spatial period and must either lose smoothness or exit the compact timelike domain in finite time. Thus **for every $`\alpha > 0`$, no spatially nonconstant smooth spatially- and time-periodic planar equatorial pump with everywhere strictly timelike gradient exists** (whereas the spatially uniform rotation $`N = (\cos at, \sin at, 0)`$ gives a periodic solution with constant strictly timelike gradient; the obstruction rules out standard infinite-time Floquet setups over spatially inhomogeneous eternal timelike pumps without excluding finite-time transverse amplification).*

### Tier II — Primary-Verified Data Tables (Package 189)

#### Table 7. Package 189: Counter-Wave Sign Reversal of $`\ddot{R}`$, Unconstrained 2D Cylindrical Relaxation, and Ray-Turn Controls

| Benchmark / Case | Parameters | Primary Metric A | Primary Metric B | Control / Status |
|---|---|---|---|---|
| Counter-wave sign reversal (`a = 0`, `turn-confirm`) | $`d = 1, \alpha = 0.04, L = 0.5, m = 3, A_\pm = 0.18`$ | jet `768^2`: add `+0.154030`, pair `-0.841030` | release `448^2` (`rate 2`): add `+0.154580`, pair `-0.862148` | opposite signs in both methods |
| Counter-wave sign reversal (`a = 0.25`, `turn-confirm`) | same cylinder & wave amplitudes | jet `768^2`: add `+0.207767`, pair `-0.747456` | release `448^2` (`rate 2`): add `+0.206350`, pair `-0.773388` | opposite signs in both methods |
| 2D relaxed $`d = 1`$ branch (`opt`, side `48 / 72`) | $`\alpha = 0.04, a = 0.25`$, side `48` vs `72` | `48` (`192 / 288`): $`R = 0.884629 / 0.884631`$, $`W = 13.636905`$ | `72` (`288`): $`R = 0.890920`$, $`W = 13.625400`$ | res `1.892e-06 < 2.0e-06`, vir `-0.009294` |
| 2D relaxed $`d = 2`$ branch (`degree2-opt-192`) | $`\alpha = 0.04, a = 0.25`$, side `48` | $`R = 2.037733`$, $`W = 26.364096`$ | res `1.458e-06 < 2.0e-06`, vir `+0.002083` | degree `2.000000`, $`\mathbb{R}^2`$ limit `OPEN` |
| Relaxed $`d = 1`$ ray turns (`optimized-ring-144`) | $`t = 5.0`$, ctrl vs equal pair (`0.08`) | ctrl: $`R_0 = 0.861861`$, cone1 `0.326513`, cone2 `0.291628` | pair: $`R_0 = 0.860647`$, cone1 `0.329618`, cone2 `0.294464` | $`\approx 1/3`$ turn by $`t = 5`$ |
| Narrow quiet pure-root rays (`narrow-ring-448`) | $`t = 7.2, \alpha = 0, a = 0`$, ctrl vs `0.035` | ctrl: $`R_0 = 0.213532, \Delta R = -0.091369`$, turns `1.094912` | pair: $`R_0 = 0.213875, \Delta R = -0.091142`$, turns `1.091966` | `> 1` turn; $`\Delta R`$ grid-sensitive |

#### Table 8. Package 189: 3D Wave-Packet Collisions, Matched 6-Chord Subtraction, Pure-Root Floquet Spectrum, and Nonlinear Recurrence

| Benchmark / Case | Parameters | Primary Metric A | Primary Metric B | Control / Status |
|---|---|---|---|---|
| 3D weak collision drift check (`resolved-hit-128`) | $`a = 0.25, \alpha = 0.04, A = 0.18, b_{\mathrm{imp}} = 0.8`$ | $`\min D = 0.559897`$, max drift norm `-0.524647 < 0` | $`W(r < 2.25)/W_0 = 0.000695`$, $`W(r > 4)/W_0 = 0.874567`$ | grid-node check satisfies drift test |
| 3D strong collision refinement (`resolved-hit`) | $`A = 0.45`$, $`72^3 \to 96^3 \to 128^3`$ (`rate 1 / 2`) | $`\min D`$: `0.164857`, `0.067867`, `0.019538` (`0.019561`) | max norm `+0.058709`, `+0.529212`, `+1.189263` | $`128^3`$: inner `0.006604`, outer `0.763920` |
| 3D matched 6-chord $`\delta(W - W_\psi)/W_0`$ | $`a = 0.25, \alpha = 0.04, b_{\mathrm{imp}} = 0.8`$ | `96^3` (`A = 0.32`): `0.005405` (`t = 2.5`) $`\to`$ `0.000268` | `128^3` (`A = 0.32`): `0.005581` (`t = 2.5`) $`\to`$ `0.000239` | parallel `A = 0.45`: `7.137e-14` $`\to`$ `3.089e-14` |
| Pure-root $`k_\perp = 0`$ neutral ladder (`flatband`) | $`a = 0.25, \varepsilon = 0.12`$, `ord 4` vs `ord 7` | `q = 0`: `3.124e-07` $`\to`$ `1.928e-08`; `0.23`: `7.500e-07` $`\to`$ `4.564e-08` | `q = 0.47`: `1.660e-06` $`\to`$ `9.954e-08` | matches exact $`\exp(\pm 2\pi i\sqrt{a^2 + (j + q)^2})`$ |
| Pure-root $`k_\perp > 0`$ Floquet band (`floquet.json`) | $`a = 0.25, \varepsilon = 0.65, n_y = 70, k_\perp = 1.061155`$ | `ord 4 / 6 / 8`: `0.02132544`, `0.02132544`, `0.02132544` | $`\varepsilon = 0`$ ctrl: `-3.643e-10` | converged growth band at $`q = 0`$ |
| Nonlinear transfer & recurrence (`long-sat-128`) | $`a = 0.25, \varepsilon = 0.65, \text{seed } 0.04, \alpha = 0`$ vs `0.04` | $`\alpha = 0`$ (`24 / 48 / 72` per): `0.337843` $`\to`$ `0.003477` $`\to`$ `0.308360` | $`\alpha = 0`$ global max `0.345424` (`t = 450.8185`), drift `2.182e-07 < 3.0e-07` | $`\alpha = 0.04`$: peak `0.205794` (`t = 160.2212`), late drift cut |

---

## 6. Tier III — Exclusions, Rejected Readings, and Comprehensive `OPEN` Ledger

Across Packages **186–189**, the following readings are explicitly **rejected** and barred from downstream citation:
1. **Conflating quadrature convergence or finite polynomial spectra with continuum $`j_*`$ minimizers, or transferring pure-root fold finiteness to $`\alpha > 0`$ (`packet_186/REJECTED.md`):** Agreement of two numerical quadratures does not certify a continuum upper bound (separate dyadic-interval rational majorization with outward rounding is mandatory); nonzero round $`L^2`$-residual (`0.498139`) and infinite negative index on south-pole belts refute any claim that `alt-6-72` is a local minimum or stationary point; centered family stabilization does not imply compactness modulo conformal concentration; and finite pure-root throat energy cannot be transferred to $`\alpha > 0`$, where $`\alpha V^2/\lvert J_X\rvert`$ diverges logarithmically across every simple fold.
2. **Treating $`Z = 0`$ initial data as isotropic solutions or finite-volume $`\mathbb{R}P^2`$ jumps as thermodynamic transitions (`packet_186/REJECTED.md`):** Initial $`Z = 0`$ fails to remain in the reduced class under full dynamics even at $`O(\varepsilon^2)`$ in two-wave overlap; growth of $`\langle m_2\rangle`$ on $`L \le 16`$ does not establish a thermodynamic phase boundary or order; noisy loop averages of indeterminate sign are excluded from exponent fits; and single-site hard-constraint updates cannot mix across distinct global flat-connection sectors.
3. **Claiming universal radius closure, coarse-grid core bounces, unresolved strong radial runs, or uncertified pair orbits (`packet_187/REJECTED.md`, `packet_188/REJECTED.md`):** Any universal law $`\ddot{R} = G(R, \dot{R}, W, Q, P, L)`$ is refuted by both `EXACT-SWAP.md` and `RADIUS.md`; helical $`d_2 > 0`$ descents collapsed to vacuum without certifying a saddle; coarse $`72^3`$ wide-box core releases flipped the apparent sign of radius evolution and are rejected in favor of fine zoom runs (`h = 0.075`); strong latitudinal amplitude `0.9` approached small $`D`$ with grid-dependent drift and is excluded; loss of the separating-plane cap terminates local Hopf-index certification; all pointwise-static matched polynomial $`H = 1`$ pairs at $`\ddot{R} = 0`$ had negative $`R^{(4)}`$ (no opposite-sign strictly static $`H = 1`$ pair was found); at $`t = 0.15`$, the sign of raw radius difference in the static $`H = 1`$ zero-acceleration pair flipped with grid refinement and is rejected; and $`C \equiv 0`$ leaves $`R`$ undefined (though $`H = 0`$ itself does not force $`C \equiv 0`$).
4. **Mixing spatial quadratures in 3D collisions, conflating drift-test loss with trapped surfaces, or applying Floquet theory to non-periodic $`\alpha > 0`$ pumps (`packet_189/REJECTED.md`):** Subtracting centered longitude energy from 6-chord full energy (`Wres` in `extended`/`resolved`) produced spurious equatorial defects and is rejected in favor of matched 6-chord `component`/`slab` runs; loss of the constant-drift certificate or local negative $`x`$-speed does not prove a closed trapped surface, and $`\min D`$ in the strong $`A = 0.45`$ collision remains grid-step dependent; a spatial circle on a slice or `> 1` turn on a narrow quiet ring (where $`\Delta R`$ changed sign under refinement) does not establish eternal trapping; virial derivative, area-radius acceleration, and fixed-velocity scale derivative are distinct observables; and at $`\alpha = 0.04`$, late $`t \approx 503`$ pump runs lose `4%–10%` of energy and are cut off rather than interpreted as continuum laws (nor are squared Fourier density spectra additive mode energies).

#### Table 9. Comprehensive `OPEN` Ledger Across Packages 186–189 (Tier III)

| ID | Package / Topic | Established Boundary (Tier I / II) | Remaining `OPEN` Problem (Tier III) | Source Archive Paths |
|---|---|---|---|---|
| `186-O1` | `186` · Conformal $`j_*`$ & spectrum | Bracket tightened to $`4.90257 < j_* \le 781.467422`$; $`\inf E_\alpha = 4\alpha j_*/(1 + 2\alpha)`$ unattained; `alt-6-72` infinite negative index & nullity proved | Exact value of $`j_*`$, existence of a smooth critical minimizer modulo conformal and area-preserving symmetries, and spectrum of a true critical map remain open | `packet_186/OPEN.md`, `packet_186/FOUR.md` |
| `186-O2` | `186` · Simple fold & radial throat | Logarithmic $`\alpha > 0`$ divergence for nondegenerate $`V > 0`$ and exact pure-root radial throat Dirichlet index formula proved | Degenerate simultaneous vanishing of $`dX`$ and $`G`$, singular-limit dynamics, and nonlinear fate of the pure-root throat instability remain open | `packet_186/OPEN.md`, `packet_186/FOLD.md` |
| `186-O3` | `186` · Null-isotropy Cauchy class | Exact local system, Cauchy non-preservation, rank $`\le 1`$, cap, and speed-1 traveling exclusions proved; 1D/2D wave tests quantified | Global rank-2 isotropic solutions covering all of $`S^2`$ (at $`\alpha = 0`$ or solving the weighted $`\alpha > 0`$ system), non-uniform pole approach, and 3D compact-packet collision maxima remain open | `packet_186/OPEN.md`, `packet_186/ISOTROPY.md` |
| `186-O4` | `186` · 4D $`\mathbb{R}P^2`$ lattice order | Weak-coupling open window of $`\Theta(L^{-4})`$ disorder + two-sided perimeter law for comparable-aspect rectangles and hard flat-sector conservation proved | Quantitative size of the weak-coupling window, high-aspect-ratio contours, thermodynamic transition line/order, and relative weights/local convergence across hard sectors remain open | `packet_186/OPEN.md`, `packet_186/PROJECTORS.md` |
| `187-O1` | `187` · Directed channels & carriers | Zero $`SO(2)`$ internal weight, quiet speed-1 finite-energy exclusion, and pure-root conformal string doublet proved | Complete classification of finite-energy nonlinear carriers on the rotating background (including speeds $`\neq 1`$, localized zeros, and periodic carrier transverse spectra) remains open | `packet_187/OPEN.md`, `packet_187/CHANNELS.md` |
| `187-O2` | `187` · Free $`d_2 > 0`$ saddles & response | Triaxial virials, conditional constraint index, and far-field infinite negative index proved; 8 free descents collapsed | Existence of a subsonic $`d_2 \neq 0`$ saddle on all of $`\mathbb{R}^3`$, its longitudinal susceptibility sign, and degenerate/continuous-spectrum constraint thresholds remain open | `packet_187/OPEN.md`, `packet_187/VARIATION.md` |
| `187-O3` | `187` · Radius closure & 3D attainment | Exact velocity-swap refutation ($`\forall\alpha \ge 0`$), static opposite-sign witness, $`4\pi\lvert n\rvert d`$ puncture infimum, and $`c_\alpha\lvert H\rvert^{3/4}`$ floor proved | Global $`H \neq 0`$ minimizer attainment at $`\alpha > 0`$, minimal closed dynamical variable set for radius/bounces, and interval-certified static sign gap remain open | `packet_187/OPEN.md`, `packet_187/EXACT-SWAP.md`, `packet_187/RADIUS.md`, `packet_187/DIMENSIONS.md` |
| `187-O4` | `187` · Phase radiation & opposite pairs | Leading $`O(\varepsilon^4)`$ spherical trace radiation law, `t = 112` radial dispersal, and twist-dependent $`H = \pm 1`$ separation shift established | Eternal cancellation of all higher nonlinear harmonics, periodic $`H = 0`$ classification, strong radial small $`D`$ resolution, and long-time pair binding/post-cap fate remain open | `packet_187/OPEN.md`, `packet_187/RADIATION.md` |
| `188-O1` | `188` · Static $`R^{(4)}`$ sign at $`\ddot{R} = 0`$ | Exact $`\mathcal{S}[N]`$, fourth-order jet $`R^{(4)}`$, height-band identity $`-12uv/R`$, and free-release separation at $`t = 0.10`$ proved | Existence of two strictly pointwise-static ($`U = 0`$) equal $`W`$, equal $`\ddot{R} = 0`$ single-map states with *opposite* signs of $`R^{(4)}(0)`$ remains open | `packet_188/RESULT.md`, `packet_188/FOURTH.md`, `packet_188/SYMMETRY.md` |
| `188-O2` | `188` · Reversal horizon & non-axial fate | Exact Borsuk–Ulam zero-momentum reversal ($`U \mapsto -U`$) parity proved; simultaneous $`\ddot{R} \approx 0, R''' \neq 0`$ bracketed numerically and released in $`H = 1`$ and contractible $`H = 0`$ lifts | Continuum existence proof of an exact simple root with $`R'''(0) \neq 0`$, long-time fate past turnover (`t = 0.025` in $`H = 1`$), long-lived rebounds, non-axisymmetric stability, and finite closed radial-moment hierarchies remain open | `packet_188/RESULT.md`, `packet_188/REVERSAL.md`, `packet_188/LIFT-CONTROL.md` |
| `189-O1` | `189` · Circular orbits & counterwaves | Dual-cone symbols, exact $`0 < L^2 < 4/27`$ stable pure-root orbit, periodic zero virial load, and counter-wave $`\ddot{R}`$ sign reversal proved | Existence of a fully self-consistent finite-amplitude periodic wave-carrier equilibrium that simultaneously stabilizes $`R`$ and traps its own rays for all time remains open | `packet_189/OPEN.md`, `packet_189/ORBITS.md`, `packet_189/SCALE.md` |
| `189-O2` | `189` · Strong 3D wave collisions | General continuum timelike-drift criterion proved; matched 6-chord subtraction, $`128^3`$ grid drift check at $`A = 0.18`$, and $`A = 0.45`$ refinement recorded | Continuum closed-trapped-surface certification/exclusion, continuum $`D \downarrow 0`$ attainment at $`A = 0.45`$, long-lived compact remnants, and universal amplitude/impact thresholds remain open | `packet_189/OPEN.md`, `packet_189/COLLISION.md` |
| `189-O3` | `189` · 2D cylindrical branches & rays | Finite-box 2D relaxed $`d = 1, 2`$ profiles at $`\alpha = 0.04, a = 0.25`$ and finite-time `> 1` ray turns on narrow quiet textures computed | Infinite-plane stationarity, global minimality, uniqueness of $`R_*(\alpha, a, d)`$, strict ray-circle exclusion between discrete radii, and full unrestricted perturbation stability remain open | `packet_189/OPEN.md`, `packet_189/SCALE.md` |
| `189-O4` | `189` · Floquet bands & $`\alpha > 0`$ pumps | Exact pure-root $`k_\perp = 0`$ neutral Klein–Gordon ladder, Galerkin $`k_\perp = 1.061155`$ growth/recurrence, and $`\alpha > 0`$ spatially inhomogeneous timelike Riccati obstruction proved | Full instability catalog across general profiles, periodic $`\alpha > 0`$ solutions that change gradient causal type, late $`\alpha > 0`$ dynamics, exact full-field return, spectral cascade, and finite-train asymptotics remain open | `packet_189/OPEN.md`, `packet_189/FLOQUET.md` |

---
