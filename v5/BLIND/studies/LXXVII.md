# Study LXXVII

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. Local notation, section and equation numbers belong to this study. Verify the action and the exterior in each argument. The common starting point is [A–C](../base/CORE.md). References to original tables and computations describe the source edition. A missing line is marked below.

## 1. Action, Field Kinematics, Symbol Conventions, and Verification Architecture

All dynamical, variational, spectral, and topological results in this monograph refer strictly to the unmodified, potential-free determinantal $`S^2`$ sigma-model action on four-dimensional Minkowski spacetime $`\mathbb{R}^{1,3}`$ (flat signature $`-+++`$, $`c = 1`$) with fixed dimensionless parameter $`\alpha \ge 0`$:

```math
\mathcal{L}_\alpha(N, \partial N) = F_\alpha(1) - F_\alpha(D), \qquad F_\alpha(D) = \frac{\sqrt{D} + \alpha D}{1 + 2\alpha} = l_\alpha\sqrt{D} + \beta D, \qquad l_\alpha = \frac{1}{1 + 2\alpha}, \qquad \beta = \alpha l_\alpha \in \bigl[0, \tfrac{1}{2}\bigr),
```

where $`N : \mathbb{R}^{1,3} \to S^2 \subset \mathbb{R}^3`$ is a smooth unit-vector field ($`\lvert N\rvert = 1`$) and the tangent-plane determinant on $`T_N S^2`$ is

```math
C = I + \sum_{i=1}^3 N_i N_i^{\mathsf{T}} - N_t N_t^{\mathsf{T}} = G_0 - N_t N_t^{\mathsf{T}}, \qquad D = \det_{\tan}(C) = -\det\bigl(\eta + dN^{\mathsf{T}} dN\bigr) > 0, \qquad A_0 = \det_{\tan}(G_0) = 1 + \sum_{i=1}^3 \lvert N_i\rvert^2 + \lvert B\rvert^2.
```

Setting $`f_D(D) = 2 F'_\alpha(D) = l_\alpha/\sqrt{D} + 2\beta`$ and $`M_{\mathrm{op}} = f_D(D)\,\mathrm{adj}(C)`$, the canonical momentum, energy density, momentum / energy-flux density, spatial stress tensor, Noether $`SO(3)`$ charge density, spatial angular current, oriented spatial area 3-vector, and mixed spacetime area 3-vector are

```math
\Pi = M_{\mathrm{op}} N_t, \qquad e = \Pi \cdot N_t - \mathcal{L}_\alpha, \qquad S_i = -\Pi \cdot N_i, \qquad T_{ij} = N_i \cdot M_{\mathrm{op}} N_j + \mathcal{L}_\alpha \delta_{ij},
```

```math
\mathbf{q} = N \times \Pi, \qquad \mathbf{j}_i = -N \times M_{\mathrm{op}} N_i, \qquad B_i = \tfrac{1}{2}\epsilon_{ijk} N \cdot (N_j \times N_k), \qquad E_i^{\mathrm{ar}} = \mathcal{F}_{ti} = N \cdot (N_t \times N_i),
```

where $`\mathcal{F} = N^* \Omega_{S^2}`$ is the closed pullback area 2-form ($`d\mathcal{F} = 0 \implies \nabla \cdot B = 0,\, \partial_t B + \mathrm{curl}\, E^{\mathrm{ar}} = 0`$), the Euler–Lagrange equation is the $`T_N S^2`$-projection of $`\partial_t \Pi - \partial_i(M_{\mathrm{op}} N_i) = 0`$, and the exact local conservation laws are $`\partial_t e + \partial_i S_i = 0`$, $`\partial_t S_j + \partial_i T_{ij} = 0`$, and $`\partial_t \mathbf{q} + \partial_i \mathbf{j}_i = 0`$. Section 2 holds for **every** fixed finite $`\alpha \ge 0`$; Sections 3, 4, and 5 specialize to the exact pure-root boundary $`\alpha = 0`$ ($`l_\alpha = 1`$, $`\beta = 0`$, $`\mathcal{L}_0 = 1 - \sqrt{D}`$).

To prevent any symbol collision across Sections 1–6, every section-local quantity carries an explicit disambiguated symbol:
- **Global:** $`l_\alpha = (1 + 2\alpha)^{-1}`$, $`\beta = \alpha l_\alpha`$, $`e`$, $`S_i`$, $`\mathbf{q}`$, $`\mathbf{j}_i`$, $`B_i`$, $`\mathcal{F} = N^* \Omega_{S^2}`$, overbar $`\overline{(\cdot)}`$ denoting the cubic volume limit on $`[-L, L]^3`$ as $`L \to \infty`$.
- **Section 2 (Package 286):** upper-hemisphere complex chart $`N = (\mathrm{Re}\, z, \mathrm{Im}\, z, \sqrt{1 - \lvert z\rvert^2})`$, $`r_z = \lvert z\rvert^2`$, $`X_z = \partial_\mu z\,\partial^\mu\bar z`$, radial filter $`f(\lvert k\rvert)`$ ($`\mathrm{supp}\, f \subset [1, 2]`$, $`f = 1`$ on $`[1.2, 1.9]`$), output mask $`\chi(\lvert k\rvert)`$ ($`\mathrm{supp}\,\chi \subset [2.2, 2.4]`$, $`\chi = 1`$ on $`[2.25, 2.35]`$), power measure $`d\nu(k) = f(\lvert k\rvert)^2 d^3 k / (2\pi)^3`$, $`\mu = 2\nu`$, radial moments $`m_j = \int \lvert k\rvert^j d\mu`$, mixed map $`M`$ versus growing-domain assembly $`D_{\mathrm{dom}}`$, positive output wave $`Y_+ = \tfrac{1}{2}\chi(\lvert\nabla\rvert)(\lvert\nabla\rvert z + i z_t)`$, output power $`\mathcal{I}(T) = \overline{\lvert Y_+(T)\rvert^2}`$, forced-frequency vertex $`G(h, t, u; l_\alpha)`$, broadband emission rate $`\Gamma`$, far-area modulation $`\delta = \lvert q\rvert`$, $`s = \delta T`$, universal kernel $`K_{\mathrm{resp}}(s) = (\sin s - s\cos s)/s^3`$.
- **Section 3 (Package 287):** pure root $`\alpha = 0`$, uniform equatorial rotor $`0 < a_{\mathrm{rot}} < 1`$, $`s_{\mathrm{rot}} = \sqrt{1 - a_{\mathrm{rot}}^2}`$, $`e_\infty = 1/s_{\mathrm{rot}} - 1`$, $`q_\infty = (a_{\mathrm{rot}}/s_{\mathrm{rot}}) e_3`$, local work $`w = e - e_\infty - a_{\mathrm{rot}}(q_3 - a_{\mathrm{rot}}/s_{\mathrm{rot}})`$, $`W_L(t) = \int_{-L}^L w\,dx`$, scaled coordinates $`T = a_{\mathrm{rot}} t`$, $`X = a_{\mathrm{rot}} x / s_{\mathrm{rot}}`$, spatial flux vector $`L_v = \partial\mathcal{L}_0/\partial N_x = -M_{\mathrm{op}} N_x`$, moving frame $`(n, e_*, h)`$, profile angle $`\theta(T, X)`$, parameter $`k > 0`$, breather frequency $`\omega_{\mathrm{br}} = \sqrt{1 - k^2}`$, energy coordinate $`y_x = 1 + e`$, $`y_t = -S`$, conformal map $`m(t, y)`$, Pauli generators $`t_i = -i\sigma_i/2`$, Lax parameter $`\lambda`$, $`\zeta = (\lambda - 1/\lambda)/4`$, $`\lambda^\sharp = 1/\bar\lambda`$, background Lax shift $`D_1`$, decay rate $`\gamma`$, transfer determinant $`\mathcal{A}(\lambda)`$, late-probe momentum $`p > 0`$, $`\Omega = \sqrt{1 + p^2}`$, transmission amplitude $`\mathcal{T}(p)`$.
- **Section 4 (Package 288):** pure root $`\alpha = 0`$, breather period $`P_{\mathrm{cyc}} = 2\pi/\omega_{\mathrm{br}}`$, transverse wavevector $`q`$, scaled wavenumber $`m_{\mathrm{tr}} = s_{\mathrm{rot}}\lvert q\rvert / a_{\mathrm{rot}}`$, tangent perturbation $`v = (A, B)^{\mathsf{T}}`$, covariant derivatives $`u_{\mathrm{cov}}, w_{\mathrm{cov}}`$, $`H_{\mathrm{met}} = 1 - a_{\mathrm{rot}}^2\cos^2\theta = s_{\mathrm{rot}}^2 + a_{\mathrm{rot}}^2\sin^2\theta`$, transverse weight $`R_{\mathrm{tr}} = \mathrm{diag}(s_{\mathrm{rot}}^{-2}, 1)`$, Floquet monodromy $`M_{\mathrm{fl},m}`$, neutral pairs $`(Z, G_{\mathrm{bst}})`$ (odd sector $`-`$) and $`(Y, K_{\mathrm{par}})`$ (even sector $`+`$), symplectic inertias $`(I_-, I_+)`$, transverse costs $`(J_-, J_+)`$, dispersive state $`D_{\mathrm{disp}} = (r, r_T)`$, free acoustic/massive steps $`W_0, W_m, U_1`$, resolvents $`R_m, R_D`$, Floquet multiplier $`\rho = \exp(P_{\mathrm{cyc}} m_{\mathrm{tr}} \mu)`$, physical growth rate $`\sigma(q)`$, spectral projection $`\mathcal{P}_m`$, initial-velocity shift profile $`u_{\mathrm{sh}}(x_\perp)`$.
- **Section 5 (Package 289):** pure root $`\alpha = 0`$, scaled transverse coordinates $`Y = a_{\mathrm{rot}} x_\perp / s_{\mathrm{rot}}`$, bend graph $`X = c(Y)`$, slope factor $`A_{\mathrm{sl}} = \sqrt{1 + \lvert\nabla c\rvert^2}`$, rescaled profile parameter $`K_{\mathrm{sl}} = k A_{\mathrm{sl}}`$, normal coordinate $`r = (X - c)/A_{\mathrm{sl}}`$, physical/scaled splitting speeds $`v_{\mathrm{phys}}(K_{\mathrm{sl}}), v_{\mathrm{sc}}(K_{\mathrm{sl}})`$, slope-measure density $`h_\mu`$, graph-PDE variables $`u_{\mathrm{gr}} = N_T`$, $`v_i = \partial_i N`$ (in scaled $`X, Y`$), $`g_{ij} = s_{\mathrm{rot}}^2 \delta_{ij} + a_{\mathrm{rot}}^2 v_i \cdot v_j`$, $`b^i = a_{\mathrm{rot}}^2 g^{ij}(u_{\mathrm{gr}} \cdot v_j)`$, $`\ell_{\mathrm{gr}} = 1 - a_{\mathrm{rot}}^2 \lvert u_{\mathrm{gr}}\rvert^2 + a_{\mathrm{rot}}^2 b^i(u_{\mathrm{gr}} \cdot v_i)`$, work flux $`F_i = (S_i - a_{\mathrm{rot}} j_{3i})/s_{\mathrm{rot}}`$, normalized column work $`M_{\mathrm{col}}(T, Y) = k s_{\mathrm{rot}} \int w\,dX / (4 a_{\mathrm{rot}}^2)`$, $`\beta_{\mathrm{rot}} = a_{\mathrm{rot}}^2 / s_{\mathrm{rot}}^2`$, smooth window $`\chi_R`$, focusing diagnostic $`3\max\lvert c_{YY}\rvert`$, normal-tube ratios $`R_2, R_3`$.

Throughout this monograph, three epistemic tiers are strictly separated:
- **Tier I (Exact Continuum Theorems, Theorems 2.1–5.2):** Every volume-limit existence proof, broadband emission law, universal far-area kernel, null-flux rigidity theorem, moving-frame breather/front dichotomy, conserved Lax determinant, sharp decaying-column work bound, reflection-symmetric simple-zero persistence theorem, exact reflectionless probe transmission formula, infinite-dimensional Floquet transverse instability proof, exact budget-preserving excitation law, affine/slow-bend splitting law, and early-time $`T^4`$ / $`T^6`$ work-redistribution identity is derived strictly inside unmodified $`\mathcal{L}_\alpha`$ with complete hypotheses and explicit limit orders.
> [Line omitted in this extract.]
- **Tier III (Exclusions, Negative Controls, and `OPEN` Ledger, Section 6 & Table 20):** Every rejected hypothesis, order-of-limits boundary, single-axis seam caveat, reflection-symmetry scope limit, and all `15` open dynamical problems across Packages 286–289 are recorded transparently with verified `packet_286..289/OPEN.md` archive paths inside `PAPER_LXXVII_PRIMARY_INPUTS.zip`.

---

<a id="p286"></a>
## 2. Continuum-Spectrum Area Response, Mandatory Broadband Emission, and Null-Flux Rigidity (Package 286)

### Tier I — Exact Continuum Results

**Theorem 2.1 (Dual Realizations of an Identical Continuum Power Spectrum, Universal Far-Area Kernel, and Mandatory Broadband Emission):**
*Fix any finite $`\alpha \ge 0`$ on flat $`\mathbb{R}^{1,3}`$. Let $`f(\lvert k\rvert) \ge 0`$ be a smooth radial amplitude filter supported on $`[1, 2]`$ (equal to $`1`$ on $`[1.2, 1.9]`$), let $`\chi(\lvert k\rvert) \ge 0`$ be a smooth radial output mask supported on $`[2.2, 2.4]`$ (equal to $`1`$ on $`[2.25, 2.35]`$), and define the power measures $`d\nu(k) = f(\lvert k\rvert)^2 d^3 k / (2\pi)^3`$, $`\mu = 2\nu`$, and radial moments $`m_j = \int \lvert k\rvert^j d\mu`$. All spatial averages $`\overline{(\cdot)}`$ are taken first over cubes $`[-L, L]^3`$ as $`L \to \infty`$ on a **single** smooth history before sending $`\varepsilon \downarrow 0`$ or $`T \to \infty`$. Then:*

1. *(Failure of finite-variation amplitude measures; existence of two single-map realizations $`M`$ and $`D_{\mathrm{dom}}`$.) Any initial datum $`z`$ given as the Fourier transform of a finite atomless complex measure on a compact frequency set has $`\overline{\lvert z\rvert^2} = 0`$ (and zero mean energy at uniformly small amplitude). Replacing finite amplitude variation by finite **power measure** $`\mu`$ yields two single-map smooth preparations on $`\mathbb{R}^3`$ with $`D = 1 + O(\varepsilon^2) > 0`$, identically matched mean energy density $`\overline{e} = m_2\varepsilon_D^2 = \overline{e_M}`$ ($`\varepsilon_D = \varepsilon + O(\varepsilon^3)`$), exact zero mean momentum $`P = 0`$ and vector charge $`\mathbf{Q} = 0`$, isotropic pressure $`m_2\varepsilon^2/3 + O(\varepsilon^4)`$, and identical leading free-wave two-point correlations*

```math
\overline{w(x + y, t + s)\,\bar w(x, t)} = \int \cos(\lvert k\rvert s)\, e^{i k\cdot y}\, d\mu(k), \qquad \overline{w(x + y, t + s)\, w(x, t)} = 0.
```

   - ***Mixed volume realization $`M`$:*** *Set $`w = u + \bar v`$ with $`u(x, t) = \sum_{j \in \mathbb{Z}^3} \xi_j K_t(x - j)`$, $`K_t(x) = \int e^{i k\cdot x - i\lvert k\rvert t} f(\lvert k\rvert)\,d^3 k/(2\pi)^3`$, and similarly for $`v`$, using two fixed deterministic realizations of independent bounded lattice variables $`\xi = (X + iY)/\sqrt{2}`$ whose real components take the four values $`\pm\sqrt{3 \pm \sqrt{6}}`$ with pair probabilities $`(1 \mp 2/\sqrt{6})/2`$, matching exact circular-Gaussian moments $`\mathbb{E}[\xi^a \bar\xi^b] = a!\,\delta_{ab}`$ for all $`a + b \le 6`$ (first diverging at $`a = b = 4`$: $`21`$ versus $`24`$). Because $`\mathrm{supp}\, f \subset (-\pi, \pi)^3`$ avoids lattice aliasing, a single fixed realization satisfying the strong law of large numbers over all finite lattice patterns has exact translation-invariant correlations up to sixth order matching pairwise Gaussian contractions of $`w`$, exact $`P = \mathbf{Q} = 0`$, and positive mean spatial rank-2 square $`\overline{(\mathrm{Im}(\bar w_{x_1} w_{x_2}))^2} > 0`$.*
   - ***Growing-domain assembly $`D_{\mathrm{dom}}`$:*** *Partition cubic shells $`2^j \le \lvert x\rvert_\infty < 2^{j+1}`$ into cubes of side $`2^{\lfloor j/2\rfloor}`$, assigning each cube an independent exact null circular wave $`z = \varepsilon_D \sqrt{m_0} \exp(i[k\cdot x - \sigma\lvert k\rvert t + \theta])`$ ($`\sigma = \pm 1`$ equiprobable, $`k \sim \mu/m_0`$, $`\theta`$ uniform) tapered smoothly to zero in a collar of fixed width $`1`$ at cube faces (free after $`t = 0`$). Because cube-seam volume fraction decays as $`O(L^{-1/2}) \to 0`$ while finite propagation speed keeps cube interiors exact null solutions ($`D = 1`$, $`\Pi = N_t`$, $`\mathcal{F} = 0`$, spatial rank $`1`$) on any fixed time interval, $`D_{\mathrm{dom}}`$ reproduces the exact same normalized two-point spectrum, mean energy, zero $`P, \mathbf{Q}`$, and isotropic pressure, yet retains non-decaying connected 4th-order derivative correlations across arbitrarily large fixed separations.*

2. *(Universal far-area probe kernel and reversible phase-spread decay.) For any spatial unit direction $`b \perp n = q/\delta`$ ($`\delta = \lvert q\rvert > 0`$), initialize the tangent area probe $`V = -N \times \partial_b N`$, $`V_t = -N_t \times \partial_b N - N \times \partial_b N_t`$ modulated by $`e^{i q\cdot x}`$. The exact linearized area 2-form $`\delta\mathcal{F} = d\kappa`$ ($`\kappa_\mu = N \cdot (\delta N \times \partial_\mu N)`$) yields $`(\delta B)_q = i q \times (\boldsymbol{\kappa})_q`$. For both $`M`$ and $`D_{\mathrm{dom}}`$, in the weak-modulation limit $`\delta \to 0`$ with $`s = \delta T`$ fixed and $`T \le \varepsilon^{-1/20}`$,*

```math
\frac{(\delta B)_q}{i\delta\varepsilon^2 m_2} \longrightarrow (n \times b)\, K_{\mathrm{resp}}(s), \qquad K_{\mathrm{resp}}(s) = \frac{1}{4}\int_{-1}^1 (1 - c^2) e^{-i s c}\,dc = \frac{\sin s - s\cos s}{s^3}, \qquad K_{\mathrm{resp}}(0) = \frac{1}{3}.
```

   *Both realizations therefore display full rank-2 transverse area visibility across all directions $`n`$ (in $`D_{\mathrm{dom}}`$, solely as a multi-domain volume aggregate; inside any single domain, rank is $`1`$), with probe-cost-normalized amplitude $`\lvert(\delta B)_q\rvert / (\delta \sqrt{E_{\mathrm{bg}} E_{\mathrm{probe}}}) \to \sqrt{3 m_2 / m_4}\,\lvert K_{\mathrm{resp}}(s)\rvert`$ (the unnormalized spatial area vanishes with $`\delta`$ and, at unit probe energy, with $`\varepsilon`$). As $`\lvert s\rvert \to \infty`$, $`K_{\mathrm{resp}}(s) = O(s^{-2})`$ decays by reversible directional dispersion even in $`D_{\mathrm{dom}}`$ without empty-band leakage; more generally, for any fixed finite-energy probe with joint correlations against the background, Cauchy–Schwarz absolute continuity yields an $`L^1`$ angular density whose Fourier transform vanishes as $`\lvert s\rvert \to \infty`$, excluding any singular spectral line of positive weight in the leading free dynamics.*

3. *(Mandatory $`O(\varepsilon^6 T)`$ broadband emission in $`M`$ versus zero density emission in $`D_{\mathrm{dom}}`$.) Define the initially empty positive-frequency output channel $`Y_+ = \tfrac{1}{2}\chi(\lvert\nabla\rvert)(\lvert\nabla\rvert z + i z_t)`$ and output power $`\mathcal{I}(T) = \overline{\lvert Y_+(T)\rvert^2}`$. Setting $`r_z = \lvert z\rvert^2`$ and $`X_z = \partial_\mu z\,\partial^\mu\bar z`$ (with $`dz \cdot dz = \partial_\mu z\,\partial^\mu z`$, Minkowski signature $`-+++`$), expanding $`L_4 = -\tfrac{1}{8}(dr_z)^2 + \tfrac{1}{8}\lvert dz \cdot dz\rvert^2 - \tfrac{1 - l_\alpha}{8} X_z^2`$ with forced fourth-leg 4-momentum $`p_4 = p_1 + p_2 - p_3`$ ($`p_j = (\sigma_j r_j, k_j)`$, $`r_j = \lvert k_j\rvert`$, $`\Delta_* = p_4^0 - r_4`$, $`h = -p_1 \cdot p_2`$, $`t = -p_1 \cdot p_3`$, $`u = -p_2 \cdot p_3`$) gives the exact four-wave vertex*

```math
G(h, t, u; l_\alpha) = -\frac{t + u}{2} + \frac{h(t + u)}{2} - \frac{1 - l_\alpha}{4}\bigl[t(h - u) + u(h - t)\bigr],
```

   *and exact leading $`O(\varepsilon^6)`$ linear-growth coefficient*

```math
\lim_{T\to\infty} \frac{\lim_{\varepsilon\downarrow 0} \mathcal{I}_M(T)/\varepsilon^6}{T} = \Gamma = \pi \sum_{\sigma_1, \sigma_2, \sigma_3 = \pm 1} \int \chi(r_4)^2 \lvert G\rvert^2\,\delta(\Delta_*)\, d\nu_1 d\nu_2 d\nu_3 > 0,
```

   *with strict positivity certified on an open patch of the resonant surface around $`\sigma = (+,+,+)`$, $`r_1 = r_2 = 1.8`$, $`r_3 = 1.3`$, $`r_4 = 2.3`$, $`p = \lvert k_1 + k_2\rvert = 2`$, azimuth $`\varphi = \pi/2`$ ($`h = 4.48`$, $`t = u = h/2`$, $`G = -h/2 + (3 + l_\alpha)h^2/8 \ge 5.2864`$ for every $`l_\alpha \in (0, 1]`$). The same coefficient $`\Gamma > 0`$ persists unchanged for **every** uniformly smooth bounded single-map preparation whose linear-leg data (including time-sign filters) have translation-invariant spatial averages up to sixth order on the same compact spectral support separated from $`\chi`$, with vanishing odd moments, identical two-point measure, and bounded connected 4th- and 6th-order spatial spectral densities: all $`2+4`$ and connected $`6`$-point corrections are bounded by $`C(1 + \log(1 + T))^2 = o(T)`$, and cubic coordinate reparametrizations alter $`\mathcal{I}_6(T)`$ by at most $`O(1 + \sqrt{T})`$. Localized finite-speed quasilinear Sobolev energy estimates on balls of radius $`3(1 + T)`$ ($`H^s`$, $`s = 16`$, $`\rho = C\varepsilon (1 + T)^{3/2}`$) yield the rigorous joint PDE window*

```math
1 \ll T \le \varepsilon^{-1/20}: \qquad \mathcal{I}_M(T) = (\Gamma + o(1))\varepsilon^6 T, \qquad \mathcal{I}_{D_{\mathrm{dom}}}(T) = 0,
```

   *where $`\Gamma > 0`$ certifies forced broadband transfer (not exponential instability, monotonicity at every $`T`$, or continuation to $`O(1)`$ energy depletion) and $`\mathcal{I}_{D_{\mathrm{dom}}}(T) = 0`$ holds in the volume-first limit (local radiation from individual seams is not excluded).*

**Theorem 2.2 (Pointwise Flux-Excess Separation, Internal Null-Domain Stability Along $`u`$, and Full-Space Single-Axis Rigidity):**
*For any fixed finite $`\alpha \ge 0`$:*

1. *(Pointwise Legendre flux bound and initial separation before release.) For every spatial unit vector $`n`$, testing velocity $`-V_n = -\partial_n N`$ in the strictly convex Hamiltonian dual yields*

```math
e - n \cdot S \ge F_\alpha\Bigl(\det\Bigl[I + \sum_{j \perp n} V_j V_j^{\mathsf{T}}\Bigr]\Bigr) - F_\alpha(1) \ge 0,
```

   *with equality $`e = \lvert S\rvert > 0`$ if and only if $`N_t = -V_n`$ and $`V_\perp = 0`$ for $`n = S/e`$. Hence the two spectrally identical preparations separate already at $`t = 0`$ before any probe or wave departs:*

```math
\overline{e_M^2 - \lvert S_M\rvert^2} = \frac{5}{6}\varepsilon^4 m_2^2 + O(\varepsilon^6), \qquad \overline{e_{D_{\mathrm{dom}}}^2 - \lvert S_{D_{\mathrm{dom}}}\rvert^2} = 0.
```

2. *(Exact null-domain linearized dynamics along $`u = t - x_3`$.) Inside any exact null curve $`N = \gamma(u)`$ ($`u = t - x_3`$, $`v = t + x_3`$, tangent velocity $`a = \gamma'`$ in a parallel orthonormal frame), the exact quadratic Lagrangian $`L^{(2)} = -\tfrac{1}{2}\partial V \cdot \partial V + \tfrac{1}{2} b^{\mathsf{T}} M_{\mathrm{null}}(u) b`$ ($`b = -2 V_v`$, $`M_{\mathrm{null}} = \lvert a\rvert^2 I - (1 - l_\alpha) a a^{\mathsf{T}}`$) governs modes $`\exp(i k_\perp \cdot x_\perp - i\lambda v)`$ ($`\lambda \neq 0`$) by the Hermitian Schrödinger-type equation $`i V_u = [(\lvert k_\perp\rvert^2/(4\lambda)) I - \lambda M_{\mathrm{null}}(u)] V`$, conserving mode norm along $`u`$ (while allowing polarization rotation and laboratory-time sidebands, and making no claim on seam stability).*
3. *(Full-space pointwise null-flux single-axis rigidity.) If a globally smooth solution on $`\mathbb{R}^3`$ satisfies $`e = \lvert S\rvert`$ **pointwise everywhere** on an open time interval, then on every slice with non-zero energy all non-degenerate flux directions $`S/e`$ lie on a **single spatial axis** (opposite signs on parallel slabs remain permitted). Indeed, $`I + \partial_\mu N \otimes \partial^\mu N = I`$ reduces every linear coordinate $`f = a \cdot N`$ to $`\Box f = 0`$, $`\partial^\mu f\,\partial_\mu f = 0`$; applying $`\Box`$ gives $`H_{\mu\nu} H^{\mu\nu} = 0`$, forcing the transverse Hessian block to vanish so that $`1/\lvert\nabla_x f\rvert`$ is positive affine on every complete regular level plane and therefore constant, which forbids two non-parallel active planes from intersecting. Consequently, **no** spatially translation-invariant ergodic measure on globally smooth solutions can have $`\overline{e^2 - \lvert S\rvert^2} = 0`$ and isotropic non-zero pressure: the seam-free silence of $`D_{\mathrm{dom}}`$ relies strictly on non-ergodicity and zero-density seams.*

### Tier II — Primary-JSON Verified Numerical Certificates (Tables 1–5)

*Table 1. Discrete four-point bounded lattice surrogate $`\xi = (X + iY)/\sqrt{2}`$ versus exact circular-Gaussian moments $`a!\,\delta_{ab}`$ (`packet_286/raw/moments.json`, diagonal entries $`a = b \in \{0, 1, 2, 3, 4\}`$). Across all `45` complex moments $`0 \le a + b \le 8`$, every entry with $`a + b \le 6`$ matches the circular-Gaussian benchmark within $`\le 6.218 \times 10^{-15}`$, while the first deviation occurs at eighth order ($`a = b = 4`$: $`21`$ versus $`24`$, difference $`-3`$), confirming Theorem 2.1(1).*

| $`j`$ | $`\mathrm{Re}\,\mathbb{E}[\lvert\xi\rvert^{2j}]`$ | $`\mathrm{Im}\,\mathbb{E}[\lvert\xi\rvert^{2j}]`$ | Gaussian $`j!`$ | Deviation |
|---|---|---|---|---|
| `0` | `1` | `0` | `1` | `2.2204460493e-16` |
| `1` | `1` | `9.6296497219e-35` | `1` | `-1.1102230246e-16` |
| `2` | `2` | `-3.7328883673e-35` | `2` | `-1.5543122345e-15` |
| `3` | `6` | `0` | `6` | `-6.2172489379e-15` |
| `4` | `21` | `-1.7371669471e-33` | `24` | `-3` |

*Table 2. Universal far-area angular response kernel convergence on the radial shell $`\lvert k\rvert = 1.5`$ (`packet_286/raw/response.json`, all `5` values of $`s = \lvert q\rvert T`$ across $`\lvert q\rvert \in \{0.1, 0.05, 0.025, 0.0125\}`$ at $`n = 40`$ Gauss–Legendre nodes, analytical limit $`K_{\mathrm{resp}}(s) = (\sin s - s\cos s)/s^3`$, and max 20-vs-40 quadrature diff $`\Delta`$). Across all `40` rows, 20-vs-40 diff is $`\le 4.283 \times 10^{-15}`$, $`K_{\mathrm{resp}}(0) = 1/3`$ to machine precision, and max deviation at $`\lvert q\rvert = 0.0125`$ from $`K_{\mathrm{resp}}(s)`$ is $`\le 2.463 \times 10^{-4} < 10^{-3}`$ (Theorem 2.1(2)).*

| $`s`$ | $`\lvert q\rvert = 0.1`$ | $`\lvert q\rvert = 0.05`$ | $`\lvert q\rvert = 0.025`$ | $`\lvert q\rvert = 0.0125`$ | Limit $`K_{\mathrm{resp}}(s)`$ | Max Diff $`\Delta`$ ($`20`$ vs $`40`$) |
|---|---|---|---|---|---|---|
| `0` | `0.33333333333` | `0.33333333333` | `0.33333333333` | `0.33333333333` | `0.33333333333` | `2.7755575616e-16` |
| `1` | `0.3030707539` | `0.30141625124` | `0.30086466861` | `0.30092243645` | `0.30116867894` | `6.1062266354e-16` |
| `3` | `0.11209267462` | `0.11651399958` | `0.11441944513` | `0.11544909543` | `0.11522583325` | `3.8580250106e-15` |
| `6` | `-0.028148213499` | `-0.027873823093` | `-0.027993441723` | `-0.027942413119` | `-0.027964987121` | `6.1756155745e-16` |
| `12` | `-0.0062521141247` | `-0.0061516385708` | `-0.00618862503` | `-0.0061774835761` | `-0.0061706136706` | `4.2821649004e-15` |

*Table 3. Forced-frequency four-wave scattering vertex $`G(x; l_\alpha)`$ along the resonant slice $`r_1 = r_2 = 1.8`$, $`p = 2`$, $`r_3 = 1.3`$, $`\varphi = \pi/2`$, $`r_4 = 2.3 + x`$ (`packet_286/raw/leakage.json`, all `3` values of $`l_\alpha`$; $`l_\alpha = 0`$ is strictly the algebraic polynomial boundary, not finite $`\alpha`$). All entries agree with independent 16-sign determinant polarization and closed-form Theorem 2.1(3) within $`10^{-13}`$, certifying strict positivity $`G(0; l_\alpha) \ge 5.2864`$ for every finite $`\alpha \ge 0`$.*

| $`l_\alpha`$ | $`G(-0.05)`$ | $`G(0)`$ | $`G(+0.05)`$ |
|---|---|---|---|
| `1` | `7.597275` | `7.7952` | `7.997475` |
| `0.5` | `6.3436836914` | `6.5408` | `6.7439196289` |
| `0` | `5.0900923828` | `5.2864` | `5.4903642578` |

*Table 4. One-dimensional resonant-slice emission kernel integral $`\int_{-0.05}^{0.05} (2.3 + x) G(x; l_\alpha)^2 [4\sin^2(Tx/2)/(T x^2)]\,dx`$ versus analytical limit $`2\pi \cdot 2.3\, G(0; l_\alpha)^2`$ (`packet_286/raw/leakage.json`, all `12` $`(l_\alpha, T)`$ pairs; this slice check verifies the resonant sinc-squared limit and does **not** equal the full 3D volume rate $`\Gamma`$). Across all rows, 512-vs-1024 Simpson relative diff is $`\le 3.082 \times 10^{-9}`$, and at $`T = 1280`$ the relative deviation from the analytical limit is $`\le 1.007 \times 10^{-2} < 0.04`$ (Theorem 2.1(3)).*

| $`l_\alpha`$ | $`T`$ | Simpson $`n = 512`$ | Simpson $`n = 1024`$ | Analytical Limit | Rel. Dev. ($`1024`$) |
|---|---|---|---|---|---|
| `1` | `40` | `502.00376705` | `502.00376705` | `878.13690406` | `0.42833086193` |
| `1` | `160` | `800.12775578` | `800.12775581` | `878.13690406` | `0.088834836443` |
| `1` | `640` | `860.43580978` | `860.43581027` | `878.13690406` | `0.020157555967` |
| `1` | `1280` | `869.29827957` | `869.29828224` | `878.13690406` | `0.010065198007` |
| `0.5` | `40` | `353.53012824` | `353.53012824` | `618.2575719` | `0.42818309988` |
| `0.5` | `160` | `563.37145085` | `563.37145087` | `618.2575719` | `0.088775493465` |
| `0.5` | `640` | `605.80529696` | `605.8052973` | `618.2575719` | `0.020140917254` |
| `0.5` | `1280` | `612.03984361` | `612.03984549` | `618.2575719` | `0.010056854443` |
| `0` | `40` | `231.02653723` | `231.02653723` | `403.85712287` | `0.42794982645` |
| `0` | `160` | `368.04234041` | `368.04234042` | `403.85712287` | `0.088681814487` |
| `0` | `640` | `395.73367759` | `395.73367781` | `403.85712287` | `0.02011465095` |
| `0` | `1280` | `399.80090869` | `399.80090993` | `403.85712287` | `0.010043683068` |

*Table 5. Exact null-wave local jet control (`packet_286/raw/null.json`, both smooth null jets $`j \in \{0, 1\}`$). Direct 4D determinant evaluation confirms $`\lvert D - 1\rvert \le 3.331 \times 10^{-16}`$, max tangent derivative contraction $`\le 3.518 \times 10^{-17}`$, and exact zero pullback area $`\mathcal{F} = 0`$ (Theorem 2.2(1)–(2)).*

| Jet $`j`$ | $`D`$ | Max Derivative Contraction | Max Pullback Area |
|---|---|---|---|
| `0` | `1` | `0` | `0` |
| `1` | `1` | `3.5172482211e-17` | `0` |

---

<a id="p287"></a>
## 3. Breather-Versus-Front Spectral Persistence, Lax Determinant, and Late-Probe Scattering (Package 287)

### Tier I — Exact Continuum Results

**Theorem 3.1 (Exact Planar Moving-Frame Breather Family, Budget-Matched Dual-Front Equatorial Control, and Conserved Lax Transfer Determinant):**
*Fix the pure-root boundary $`\alpha = 0`$ ($`\mathcal{L}_0 = 1 - \sqrt{D}`$) in the exact planar $`1+1`$-dimensional invariant sector $`N(t, x)`$ (integrals per unit transverse area) on the uniform equatorial rotor $`n_\infty(t) = (\cos a_{\mathrm{rot}} t, \sin a_{\mathrm{rot}} t, 0)`$ with $`0 < a_{\mathrm{rot}} < 1`$, $`s_{\mathrm{rot}} = \sqrt{1 - a_{\mathrm{rot}}^2}`$, $`e_\infty = 1/s_{\mathrm{rot}} - 1`$, $`q_\infty = (a_{\mathrm{rot}}/s_{\mathrm{rot}}) e_3`$, and non-negative local work $`w = e - e_\infty - a_{\mathrm{rot}}(q_3 - a_{\mathrm{rot}}/s_{\mathrm{rot}})`$. Set $`T = a_{\mathrm{rot}} t`$ and $`X = a_{\mathrm{rot}} x / s_{\mathrm{rot}}`$. Then:*

1. *(Exact moving-frame reduction and critical $`k = 1`$ bifurcation.) Any smooth solution $`\theta(T, X)`$ of the sine-Gordon equation $`\theta_{TT} - \theta_{XX} + \sin\theta\cos\theta = 0`$ uniquely integrates the compatible orthonormal moving-frame system*

```math
n_T = \cos\theta\, e_*, \qquad n_X = \sin\theta\, h, \qquad (e_*)_T = -\cos\theta\, n + \theta_X h, \qquad (e_*)_X = \theta_T h, \qquad h_T = -\theta_X e_*, \qquad h_X = -\sin\theta\, n - \theta_T e_*
```

   *into a globally smooth exact solution $`N(t, x) = n(T, X)`$ of the full Euler–Lagrange equation $`\partial_t \mathbf{q} + \partial_x \mathbf{j} = 0`$ with $`\sqrt{D} = (s_{\mathrm{rot}}^2 + a_{\mathrm{rot}}^2 \sin^2\theta)/s_{\mathrm{rot}} \ge s_{\mathrm{rot}}`$, $`\Pi = N_t / s_{\mathrm{rot}}`$, spatial flux vector $`L_v = \partial\mathcal{L}_0/\partial N_x = -M_{\mathrm{op}} N_x = -s_{\mathrm{rot}} N_x`$, exact pointwise $`e = e_\infty`$ and $`S = 0`$, and densities $`\mathbf{q} = (a_{\mathrm{rot}}/s_{\mathrm{rot}})\cos\theta\, h`$, $`\mathbf{j} = a_{\mathrm{rot}}\sin\theta\, e_*`$, $`\mathcal{F}_{tx} = (a_{\mathrm{rot}}^2 / s_{\mathrm{rot}})\sin\theta\cos\theta`$. For every $`k > 0`$, the explicit family*

```math
\theta(T, X) = 2\arctan\bigl(g(T)\,\mathrm{sech}(kX)\bigr), \qquad g'' = (k^2 - 1)g, \qquad g(0) = 0, \qquad g'(0) = k,
```

   *starts from **identical flat arrows** $`N(0, x) = e_1`$ and twisted velocity $`n_T(0, X) = (0, \cos f, \sin f)`$ ($`f(X) = 4\arctan e^{kX}`$), returns to the same background rotor at both ends $`X \to \pm\infty`$, has exact vertical frame row $`n_3 = -b\sin\theta/k`$, $`(e_*)_3 = -b\theta_T/k`$, $`h_3 = b^2\cos\theta - (1 - b^2)`$ ($`b = \tanh kX`$), and carries exact global conserved excesses and half-line charge integral*

```math
E = P = Q_1 = Q_2 = 0, \qquad Q_3 = -\frac{4}{k}, \qquad W = \frac{4 a_{\mathrm{rot}}}{k}, \qquad \int_{-\infty}^x \bigl(q_3 - \tfrac{a_{\mathrm{rot}}}{s_{\mathrm{rot}}}\bigr)\,dx' = -\frac{2}{k}\left[1 + \frac{b}{1 + g(T)^2(1 - b^2)}\right].
```

   *Its central window work fraction $`W_L(t)/W = b_L / [1 + g(T)^2(1 - b_L^2)]`$ ($`b_L = \tanh(k a_{\mathrm{rot}} L / s_{\mathrm{rot}})`$) and half-work radius $`L_{1/2} = (s_{\mathrm{rot}}/(a_{\mathrm{rot}} k))\,\mathrm{arctanh}\,[(1 + g^2)/(1 + \sqrt{1 + g^2 + g^4})]`$ undergo a sharp bifurcation at $`k = 1`$:*
   - *$`0 < k < 1`$: $`g(T) = (k/\omega_{\mathrm{br}})\sin(\omega_{\mathrm{br}} T)`$ ($`\omega_{\mathrm{br}} = \sqrt{1 - k^2}`$) — exact periodic local breather returning in the corotating frame with period $`P_{\mathrm{cyc}} = 2\pi/\omega_{\mathrm{br}}`$, uniformly positive work fraction in every $`L > 0`$, and zero net current flux across any exterior cross-section per full cycle.*
   - *$`k = 1`$: $`g(T) = T`$ — critical false-rest regime whose velocity vanishes yet whose half-work radius grows logarithmically as $`L_{1/2} = (s_{\mathrm{rot}}/a_{\mathrm{rot}})\log T + O(1)`$, emptying every fixed window while shifting central phase by $`-\pi`$ and exporting $`-2`$ of axial charge through each distant end.*
   - *$`k > 1`$: $`g(T) = (k/\nu)\sinh(\nu T)`$ ($`\nu = \sqrt{k^2 - 1}`$) — ballistic splitting into two outgoing halves moving at speed $`s_{\mathrm{rot}}\sqrt{k^2 - 1}/k`$, shifting central phase by $`-2\arcsin(1/k)`$ and exporting $`-2/k`$ per side.*

2. *(Budget-matched dual-front equatorial control.) Introducing the exact energy coordinate $`y_x = 1 + e > 0`$, $`y_t = -S`$ maps the pure-root planar equation to $`\partial_t(m \times \dot m) - \partial_y(m \times m_y) = 0`$ subject to $`\dot x x_y + \dot m \cdot m_y = 0`$ and $`\dot x^2 + x_y^2 + \lvert\dot m\rvert^2 + \lvert m_y\rvert^2 = 1`$. Taking $`H' = C_0 = \cos\beta_{\mathrm{eq}} \ge c > 0`$, $`B_{\mathrm{eq}} = \sin\beta_{\mathrm{eq}}`$ (compactly supported smooth symmetric transition from $`\beta_0 = \arcsin a_{\mathrm{rot}}`$ to a central plateau $`\beta_1 = -\beta_0 - \delta_{\mathrm{eq}} > -\pi/2`$ whose length $`\ell`$ zeroes $`E`$ and whose $`y`$-dilation sets $`Q_3 = -4/k`$) yields the exact smooth global equatorial solution $`x(t, y) = \tfrac{1}{2}[H(y + t) + H(y - t)]`$, $`\phi(t, y) = \tfrac{1}{2}\int_{y-t}^{y+t} B_{\mathrm{eq}}(\xi)\,d\xi`$, $`m = (\cos\phi, \sin\phi, 0)`$. At $`t = 0`$, this dual-front solution has the **exact same** flat initial arrows $`N(0, x) = e_1`$ and identical global integrals $`E = P = Q_1 = Q_2 = 0`$, $`Q_3 = -4/k`$, $`W = 4 a_{\mathrm{rot}}/k`$ as the breather (differing in initial $`\Pi`$), yet splits into two outgoing fronts that completely clear every fixed central window (restoring $`\phi = a_{\mathrm{rot}} t - 2/k`$ and zero work density while leaving a permanent integrated current $`\int_0^\infty j_3(t, x)\,dt = -2/k`$ across any **right** exterior cross-section and $`+2/k`$ across any **left** exterior cross-section, i.e., outward axial-charge export $`-2/k`$ per side). Choosing $`k = 1/\pi`$ makes the residual phase shift $`-2\pi`$, restoring exact background $`N`$ and $`\Pi`$ everywhere inside the cleared core without quantizing $`Q_3`$ by law.*

3. *(Conserved current-built Lax transfer determinant.) With $`J_\pm = m \times (\partial_t \pm \partial_y) m`$ and $`t_i = -i\sigma_i/2`$, the compatible zero-curvature auxiliary system $`\partial_\pm Y = c_\pm (J_\pm \cdot t)\,Y`$ ($`c_+ = 1 + \lambda`$, $`c_- = 1 + 1/\lambda`$, $`\zeta = (\lambda - 1/\lambda)/4`$) has spatial equation $`Y_y = \tfrac{1}{2}(c_+ J_+ - c_- J_-) \cdot t\, Y`$. For integrable current deviations from the uniform rotor, the Wronskian transfer determinant $`\mathcal{A}(\lambda)`$ of the left- and right-normalized Jost columns ($`\mathrm{Im}\,\zeta > 0`$) is **identically conserved in time** without adding fields or charges. Evaluating both identically budgeted preparations gives*

```math
\mathcal{A}_{\mathrm{turn}}(\zeta) = \frac{k + 2i\zeta}{k - 2i\zeta}, \qquad \mathcal{A}_{\mathrm{out}}(\zeta) = \exp\Bigl(\frac{4 i \zeta}{k}\Bigr).
```

   *Both share unit modulus on $`\zeta \in \mathbb{R}`$, $`\mathcal{A}(0) = 1`$, and identical first-order slope $`(\log\mathcal{A})'(0) = 4i/k = -i Q_3`$, yet separate immediately in upper-half-plane zeros: $`\mathcal{A}_{\mathrm{out}}`$ is zero-free, whereas $`\mathcal{A}_{\mathrm{turn}}`$ has $`\zeta = i k / 2`$, corresponding to $`\lambda_\pm = i k \pm \sqrt{1 - k^2}`$ — two simple zeros on the open upper unit semicircle for $`0 < k < 1`$, a double zero at $`\lambda = i`$ for $`k = 1`$, and two distinct zeros off the unit circle for $`k > 1`$.*

**Theorem 3.2 (Decaying-Column Variational Work Bounds, Reflection-Symmetric Simple-Zero Persistence, and Exact Reflectionless Late-Probe Scattering):**
*Under the pure-root planar setting of Theorem 3.1 ($`\alpha = 0`$, $`0 < a_{\mathrm{rot}} < 1`$, regular coordinate $`y`$, integrable current deviations):*

1. *(Exact quadratic work identity, decaying-column lower bounds, and bounded-interval concentration.) In energy coordinate $`y`$, with $`J_t = m \times \dot m`$, $`J_y = m \times m_y`$, and $`w_y^{\mathrm{meas}} = w x_y`$,*

```math
2 w_y^{\mathrm{meas}} = 2\bigl(1 - s_{\mathrm{rot}} x_y - a_{\mathrm{rot}} J_{t,3}\bigr) = (x_y - s_{\mathrm{rot}})^2 + \dot x^2 + \lvert J_y\rvert^2 + \lvert J_t - a_{\mathrm{rot}} e_3\rvert^2.
```

   *Whenever $`\mathcal{A}(\lambda)`$ vanishes at $`\lambda = -\omega_{\mathrm{br}} + ik`$ ($`0 < k \le 1`$, $`\omega_{\mathrm{br}} = \sqrt{1 - k^2}`$), the unit Bloch vector $`d = Y^\dagger \boldsymbol{\sigma} Y / (Y^\dagger Y)`$ of the decaying column swings in polar angle $`\chi`$ from $`0`$ at $`-\infty`$ to $`\pi`$ at $`+\infty`$ with $`\lvert\chi' + a_{\mathrm{rot}} k \sin\chi\rvert^2 \le 4(1 - \omega_{\mathrm{br}}) w_y^{\mathrm{meas}}`$ (tightening to $`2 k^2 w_y^{\mathrm{meas}}`$ whenever $`N_x = 0`$ on the slice), proving*

```math
W \ge \frac{2 a_{\mathrm{rot}}(1 + \omega_{\mathrm{br}})}{k} \quad (\text{general slice}), \qquad W \ge \frac{4 a_{\mathrm{rot}}}{k} \quad (N_x = 0\text{ on the slice, sharp}).
```

   *Furthermore, any crossing of $`\chi`$ across $`[\pi/4, 3\pi/4]`$ yields on every slice a laboratory interval of length at most $`L`$ carrying work $`W_I`$ obeying*

```math
L \le \frac{8(1 - \omega_{\mathrm{br}}) W}{a_{\mathrm{rot}}^2 k^2}, \qquad W_I \ge \frac{\pi a_{\mathrm{rot}} k}{2\sqrt{2}(1 - \omega_{\mathrm{br}})},
```

   *preventing global dispersion to zero density (though at $`k = 1`$ this moving interval escapes logarithmically). In addition, along any breakup into finitely many separated $`L^1`$-bounded islands divided by growing vacuum gaps, $`\mathcal{A}(\lambda)`$ converges locally uniformly on compacts in $`\mathrm{Im}\,\zeta > 0`$ to the product of island determinants, obstructing creation of an isolated breather zero from a zero-free history under clean $`L^1`$ separation.*

2. *(Reflection-symmetric simple-zero fixed-window persistence.) Suppose the initial data are symmetric under $`x \mapsto -x`$ paired with target reflection $`O = \mathrm{diag}(1, 1, -1)`$ ($`J_t(-y) = R J_t(y)`$, $`J_y(-y) = -R J_y(y)`$, $`R = \mathrm{diag}(-1, -1, 1)`$), and suppose $`\mathcal{A}(\lambda)`$ has a **simple** zero $`\lambda_0`$ on the open upper unit semicircle ($`\lambda_0^\sharp = 1/\bar\lambda_0 = \lambda_0`$). Then the spatial generator obeys the exact symmetry*

```math
U(y, \lambda^\sharp) = -C\,\overline{U(-y, \lambda)}\,C^{-1}, \qquad C = \exp(\pi t_3)\, i\sigma_2,
```

   *giving $`A_R(\lambda^\sharp) = \overline{A_L(\lambda)}`$ for the scalar-normalized half-line transfer amplitudes $`A_L = M_{11}^L`$, $`A_R = M_{11}^R`$ in the exact conserved factorization $`\widetilde{\mathcal{A}} = \mathcal{A}\, e^{-\int D_1 dy} = A_R A_L + M_{12}^R M_{21}^L`$, where $`D_1(y, \lambda) = U_{11}(y, \lambda) + i a_{\mathrm{rot}}\zeta`$ is the integrable diagonal current-excess shift removing the uniform-rotor background rate. Because $`L^2`$ work-norm Gronwall bounds (absorbing the sublinear $`C\sqrt{\lvert y\rvert W}`$ term into half of the $`2 a_{\mathrm{rot}}\inf\mathrm{Im}\,\zeta`$ exponent on a compact disk around $`\lambda_0`$ in $`\mathrm{Im}\,\zeta > 0`$) yield exponential decay rate $`\gamma = a_{\mathrm{rot}}\inf\mathrm{Im}\,\zeta > 0`$ and $`\lvert M_{21}^L\rvert \le C_W \int_{-\infty}^0 e^{\gamma y} \sqrt{w_y^{\mathrm{meas}}}\,dy`$ without requiring uniform $`L^1`$ tail control, any sequence of times emptying growing central windows $`W_j(t_j) \to 0`$ would force $`A_R A_L \to \widetilde{\mathcal{A}}`$ with $`A_L(\lambda_0) = A_R(\lambda_0) = 0`$, implying a zero of multiplicity at least $`2`$ — contradiction. Hence there exist $`L < \infty`$ and $`\eta > 0`$ such that*

```math
W_L(t) \ge \eta > 0 \qquad (\text{all smooth times}).
```

   *In particular, because the 1+1D system in $`y`$-coordinates admits global smooth solutions with $`x_y > s_{\mathrm{rot}}/2`$ ($`D > 0`$) for initial perturbations sufficiently small in $`L^1(\mathbb{R}) \cap L^\infty(\mathbb{R})`$ current/coordinate deviation near any $`0 < k < 1`$ breather (where $`\zeta'(\lambda_0) \neq 0`$ keeps the zero simple and reflection pins it to the unit circle), **every** smooth rapidly decaying reflection-symmetric perturbation of the $`0 < k < 1`$ breather with sufficiently small $`L^1 \cap L^\infty`$ deviation retains strictly positive fixed-window work $`W_L(t) \ge \eta > 0`$ for all time (without claiming periodicity or shape stability; the simplicity hypothesis is sharp, failing at the double zero $`k = 1`$, where $`W_L(t) \to 0`$ despite exact reflection symmetry).*

3. *(Exact reflectionless late-probe area scattering.) Linearizing the moving-frame equation around any $`0 < k < 1`$ breather yields $`(\partial_T^2 - \partial_X^2 + \cos 2\theta)\,\delta\theta = 0`$ and linearized mixed area $`\delta\mathcal{F}_{TX} = \cos(2\theta)\,\delta\theta`$. Expanding the 3-exponential Hirota/bilinear identity ($`\xi_1 = k + i\omega_{\mathrm{br}}`$, $`\xi_2 = k - i\omega_{\mathrm{br}}`$, $`\xi_3 = i(p - \Omega)`$, $`\Omega = \sqrt{1 + p^2}`$, $`p > 0`$) to first order in probe amplitude yields an exact bounded periodic-coefficient wave $`\psi_p(T, X)`$ approaching $`e^{i p X - i\Omega T}`$ as $`X \to -\infty`$ and $`\mathcal{T}(p)\, e^{i p X - i\Omega T}`$ as $`X \to +\infty`$ with **zero reflection and zero sidebands**:*

```math
\mathcal{T}(p) = \left(\frac{p + i k}{p - i k}\right)^2 = \mathcal{A}_{\mathrm{turn}}\!\left(\frac{p}{2}\right)^{-2}, \qquad \Delta t = -\frac{4 k \Omega}{a_{\mathrm{rot}} p (p^2 + k^2)}.
```

   *Integrating $`\psi_p`$ against any smooth compact-band amplitude on $`0 < p_0 < p < p_1`$ reconstructs a physical linearized $`S^2`$ wavepacket with zero residual right-end global frame rotation ($`\partial_X(\delta R\, R^{\mathsf{T}}) = R\,\delta(R^{\mathsf{T}} R_X)\,R^{\mathsf{T}}`$), certifying that arbitrarily late physical probes distinguish the persistent breather (exact phase shift $`4\arctan(k/p)`$ and group advance $`\Delta t < 0`$, sub-characteristic) from the cleared dual-front control ($`\mathcal{T} = 1`$) without requiring continuous radiation from the breather.*

### Tier II — Primary-JSON Verified Numerical Certificates (Tables 6–10)

*Table 6. Two-grid convergence summary for moving-frame RK4 reconstruction (`packet_287/raw/frames.json`, 24 rows), Euler–Lagrange physical current-conservation jets (`packet_287/raw/jets.json`, 96 rows, $`\min D \ge 0.5582`$), and linearized Jacobi probe PDE residuals (`packet_287/raw/probes.json`, 36 rows). Every check drops by more than the preregistered factor of `3` under step halving (`23.26x` for RK4 frame/quadrature, `~4.00x` for second-order central differences), with fine-grid errors $`\le 9.691 \times 10^{-7}`$, $`\le 7.879 \times 10^{-5}`$, and $`\le 4.283 \times 10^{-5}`$ respectively (Theorems 3.1–3.2).*

| Check | Step 1 | Step 2 | Max Error 1 | Max Error 2 | Convergence Ratio |
|---|---|---|---|---|---|
| `frames` | `0.0625` | `0.03125` | `2.2542566645e-05` | `9.6906582026e-07` | `23.262162563` |
| `jets` | `0.02` | `0.01` | `0.00031502282995` | `7.8784037581e-05` | `3.9985616329` |
| `probes` | `0.01` | `0.005` | `0.00017127516069` | `4.2822853231e-05` | `3.9996204776` |

*Table 7. Fine-grid ($`n = 32`$) moving-frame RK4 reconstruction across all four dynamical regimes $`k \in \{1/\pi, 0.8, 1, 1.25\}`$ and slices $`T \in \{0, 1.3, 4.1\}`$ (`packet_287/raw/frames.json`, all `12` fine rows). Half-work radius $`X_{1/2}`$ oscillates boundedly for $`k < 1`$, grows logarithmically at $`k = 1`$, and separates ballistically for $`k > 1`$, while right-half axial charge integral $`Q_{\mathrm{right}}`$ over $`[0, 24/k]`$ matches $`-2/k`$ and vertical-row error remains $`\le 3.610 \times 10^{-7}`$ (fine max orthogonality error $`\le 5.020 \times 10^{-8}`$; Theorem 3.1(1)).*

| $`k`$ | $`T`$ | RK4 Steps $`N`$ | Half-Work $`X_{1/2}`$ | Right Integral $`Q_{\mathrm{right}}`$ | Vertical Row Error |
|---|---|---|---|---|---|
| `0.31830988618` | `0` | `2414` | `1.7256961476` | `-6.2831853178` | `1.5343967655e-09` |
| `0.31830988618` | `1.3` | `2414` | `1.8792738308` | `-6.2831853158` | `1.2431940445e-09` |
| `0.31830988618` | `4.1` | `2414` | `1.8060626171` | `-6.2831853167` | `1.3234071061e-09` |
| `0.8` | `0` | `960` | `0.68663268042` | `-2.5000002145` | `6.128963052e-08` |
| `0.8` | `1.3` | `960` | `1.1214987257` | `-2.5000000607` | `2.0992220517e-08` |
| `0.8` | `4.1` | `960` | `1.0517113136` | `-2.5000000725` | `2.4266767984e-08` |
| `1` | `0` | `768` | `0.54930614433` | `-2.0000004559` | `1.4953735233e-07` |
| `1` | `1.3` | `768` | `1.1035892059` | `-2.0000000715` | `3.1398421418e-08` |
| `1` | `4.1` | `768` | `2.1191019514` | `-2.0000000189` | `1.1123854728e-08` |
| `1.25` | `0` | `616` | `0.43944491547` | `-1.6000009691` | `3.6094781389e-07` |
| `1.25` | `1.3` | `616` | `1.1224361122` | `-1.6000000796` | `4.257656494e-08` |
| `1.25` | `4.1` | `616` | `2.8675691996` | `-1.600000033` | `1.823117749e-08` |

*Table 8. Budget-matched dual-front equatorial control at $`k = 1/\pi`$ (`packet_287/raw/equator.json`, all `4` rows across $`a_{\mathrm{rot}} \in \{0.5, 0.8\}`$ and Gauss–Legendre node counts $`n \in \{48, 96\}`$). Across all rows, $`\lvert E\rvert \le 3.054 \times 10^{-16}`$, $`\lvert Q_3 + 4\pi\rvert \le 3.553 \times 10^{-15}`$, $`W = 4\pi a_{\mathrm{rot}}`$, residual central phase shift matches $`-2\pi`$ within $`\le 8.882 \times 10^{-16}`$, and the right exterior cross-section current integral $`\int_0^\infty j_3\,dt`$ equals $`-2\pi`$ ($`+2\pi`$ on a left exterior cross-section, i.e., outward export $`-2\pi`$ per side; Theorem 3.1(2)).*

| $`a_{\mathrm{rot}}`$ | Nodes $`n`$ | Plateau $`\ell`$ | Dilation | $`E`$ | $`Q_3`$ | $`W`$ | Phase Shift | Right Exterior Flux |
|---|---|---|---|---|---|---|---|---|
| `0.5` | `48` | `0.26872953242` | `7.2322096791` | `1.6653345369e-16` | `-12.566370614` | `6.2831853072` | `-6.2831853072` | `-6.2831853072` |
| `0.5` | `96` | `0.26872953242` | `7.2322096791` | `3.0531133177e-16` | `-12.566370614` | `6.2831853072` | `-6.2831853072` | `-6.2831853072` |
| `0.8` | `48` | `0.84575810501` | `2.7623754065` | `0` | `-12.566370614` | `10.053096491` | `-6.2831853072` | `-6.2831853072` |
| `0.8` | `96` | `0.84575810501` | `2.7623754065` | `2.7755575616e-16` | `-12.566370614` | `10.053096491` | `-6.2831853072` | `-6.2831853072` |

*Table 9. Exact reflectionless late-probe transmission amplitude $`\mathcal{T}(p) = ((p + ik)/(p - ik))^2`$ and dimensionless time advance $`a_{\mathrm{rot}}\Delta t`$ across $`k \in \{1/\pi, 0.8\}`$ and $`p \in \{0.4, 1, 2.2\}`$ (`packet_287/raw/probes.json`, $`T = 0, h = 0.005`$ values at $`X = 24/k`$; right-end error is the maximum across all $`T \in \{0, 0.7, 1.8\}`$ evaluated against exact 60-digit $`\mathcal{T}(p)`$). Across all `36` records, left-end error is $`\le 1.470 \times 10^{-20}`$ and right-end transmission error is $`\le 1.495 \times 10^{-15}`$ in exact arithmetic ($`\le 1.503 \times 10^{-15}`$ in FP64 primary `TABLES.md`; Theorem 3.2(3)).*

| $`k`$ | $`p`$ | $`\mathrm{Re}\,\mathcal{T}(p)`$ | $`\mathrm{Im}\,\mathcal{T}(p)`$ | $`a_{\mathrm{rot}}\Delta t`$ | Max Right-End Error |
|---|---|---|---|---|---|
| `0.31830988618` | `0.4` | `-0.89915753522` | `0.43762509853` | `-13.11911398` | `1.494153766e-15` |
| `0.31830988618` | `1` | `0.33171416501` | `0.94337994081` | `-1.6349750273` | `6.6511695457e-16` |
| `0.31830988618` | `2.2` | `0.83932458299` | `0.54363061392` | `-0.28304193044` | `4.5439718547e-16` |
| `0.8` | `0.4` | `-0.28` | `-0.96` | `-10.770329614` | `1.2035554982e-15` |
| `0.8` | `1` | `-0.90362879239` | `0.42831647829` | `-2.7594410973` | `8.0393627269e-16` |
| `0.8` | `2.2` | `0.17480952635` | `0.9846022697` | `-0.64143575175` | `1.2254601243e-16` |

*Table 10. Reflection-symmetry identity $`R_{11}(\lambda^\sharp) = \overline{L_{11}(\lambda)}`$ and spectral-zero multiplicity audit on piecewise-constant antisymmetric current test segments (`packet_287/raw/stay.json`, all `3` spectral points $`\lambda \in \{-3/5 + 4i/5, i, 2i\}`$). At $`\lambda = -0.6 + 0.8i`$ ($`k = 0.8`$), $`\lambda^\sharp = \lambda`$ is a simple zero ($`\lvert\zeta'(\lambda)\rvert = 0.3 > 0`$, enforcing fixed-window persistence); at $`\lambda = i`$ ($`k = 1`$), $`\zeta'(i) = 0`$ confirms zero coalescence; at $`\lambda = 2i`$ ($`k = 1.25`$), $`\lambda^\sharp = i/2 \neq \lambda`$. Max reflection error is $`\le 2.289 \times 10^{-16}`$ (Theorem 3.2(2)).*

| $`\mathrm{Re}\,\lambda`$ | $`\mathrm{Im}\,\lambda`$ | $`k`$ | $`\lvert\zeta'(\lambda)\rvert`$ | Reflection Error |
|---|---|---|---|---|
| `-0.6` | `0.8` | `0.8` | `0.3` | `9.5409791179e-18` |
| `0` | `1` | `1` | `0` | `0` |
| `0` | `2` | `1.25` | `0.1875` | `2.2887833993e-16` |

---

<a id="p288"></a>
## 4. Infinite-Dimensional Floquet Transverse Instability of the Planar Breather (Package 288)

### Tier I — Exact Continuum Results

**Theorem 4.1 (Full 4D Linearized Operator, Exact Period-Map Splitting, Exponentially Localized Transverse Floquet Instability, and Budget-Preserving Excitation):**
*Fix the pure-root boundary $`\alpha = 0`$ and any exact planar breather from Theorem 3.1(1) with $`0 < a_{\mathrm{rot}}, k < 1`$ ($`s_{\mathrm{rot}} = \sqrt{1 - a_{\mathrm{rot}}^2}`$, $`\omega_{\mathrm{br}} = \sqrt{1 - k^2}`$, period $`P_{\mathrm{cyc}} = 2\pi/\omega_{\mathrm{br}}`$). Consider full 3+1D tangent perturbations $`V = (A e_* + B h)\, e^{i q \cdot x_\perp}`$ with arbitrary transverse wavevector $`q`$ and scaled wavenumber $`m_{\mathrm{tr}} = s_{\mathrm{rot}}\lvert q\rvert / a_{\mathrm{rot}}`$. Then:*

1. *(Exact quadratic action, full operator, and odd/even parity splitting.) Writing $`v = (A, B)^{\mathsf{T}}`$, covariant derivatives $`u_{\mathrm{cov}} = D_T v = v_T + \theta_X J v`$, $`w_{\mathrm{cov}} = D_X v = v_X + \theta_T J v`$ ($`J(A, B) = (-B, A)`$), quadratic forms $`K_{TT} = \lvert u_{\mathrm{cov}}\rvert^2 - \cos^2\theta\, B^2`$, $`K_{XX} = \lvert w_{\mathrm{cov}}\rvert^2 - \sin^2\theta\, A^2`$, $`H_{\mathrm{met}} = 1 - a_{\mathrm{rot}}^2\cos^2\theta = s_{\mathrm{rot}}^2 + a_{\mathrm{rot}}^2\sin^2\theta`$, and $`R_{\mathrm{tr}} = \mathrm{diag}(s_{\mathrm{rot}}^{-2}, 1)`$, the exact second variation of the 4D root action has density*

```math
2\ell = K_{TT} - K_{XX} + \frac{a_{\mathrm{rot}}^2}{H_{\mathrm{met}}}\bigl[(\cos\theta\, u_{\mathrm{cov},1} + \sin\theta\, w_{\mathrm{cov},2})^2 - (\cos\theta\, w_{\mathrm{cov},1} + \sin\theta\, u_{\mathrm{cov},2})^2\bigr] - m_{\mathrm{tr}}^2 v^{\mathsf{T}} R_{\mathrm{tr}} v,
```

   *yielding the full wave system $`D_T \ell_{u_{\mathrm{cov}}} + D_X \ell_{w_{\mathrm{cov}}} - \mathrm{diag}(\sin^2\theta, -\cos^2\theta)\,v + m_{\mathrm{tr}}^2 R_{\mathrm{tr}} v = 0`$ (here $`D_T = \partial_T + \theta_X J`$, $`D_X = \partial_X + \theta_T J`$) whose far asymptotic modes carry squared masses $`m_{\mathrm{tr}}^2`$ (acoustic) and $`1 + m_{\mathrm{tr}}^2`$ (dispersive) — so the unit circle, including $`\rho = 1`$, lies inside the essential spectrum of the period monodromy $`M_{\mathrm{fl},m}`$ on $`H^1(\mathbb{R})^2 \oplus L^2(\mathbb{R})^2`$. Reflection $`(A, B)(X) \mapsto (A, -B)(-X)`$ decouples the dynamics into odd ($`-`$, $`A`$ odd) and even ($`+`$, $`A`$ even) sectors.*

2. *(Exact bounded decomposition at $`q = 0`$.) Every datum on $`\mathbb{R}`$ decomposes with equivalent norm into:*
   - *the four secular/neutral directions $`(Z, G_{\mathrm{bst}})`$ in sector $`-`$ ($`Z = n_X`$, $`G_{\mathrm{bst}}`$ the angle-boost derivative with asymptotic plateau $`A_G(\pm\infty) = \mp 2/k \notin L^2`$) and $`(Y, K_{\mathrm{par}})`$ in sector $`+`$ ($`Y = n_T - e_3 \times n`$, $`K_{\mathrm{par}} = \partial_k n`$), obeying $`M_{\mathrm{fl},0} Z_j = Z_j`$, $`M_{\mathrm{fl},0} G_j = G_j + P_{\mathrm{cyc}} l_j Z_j`$ with $`(l_-, l_+) = (-1, -k/\omega_{\mathrm{br}}^2)`$ and symplectic pairings*

```math
I_- = \Omega(Z, G_{\mathrm{bst}}) = \frac{4}{k}, \qquad I_+ = \Omega(Y, K_{\mathrm{par}}) = -\frac{4}{k^2};
```

   - *the free acoustic channel $`V = \phi n_T + s_{\mathrm{rot}}^{-2} \psi n_X`$ ($`\psi_X = \phi_T`$, $`\psi_T = \phi_X`$), combined in sector $`-`$ into the $`H^1 \times L^2`$ variable $`F = (\phi + \gamma A_G, U)`$ so the plateau cancels at $`\pm\infty`$; and*
   - *the massive dispersive channel $`(C_r r, D_B r, 0, D_W r_T)`$ with state $`D_{\mathrm{disp}} = (r, r_T) \in H^3(\mathbb{R}) \times H^2(\mathbb{R})`$ ($`D_B = (\partial_X - kb)^2`$, $`D_W = D_B + 2 k^2 \mathrm{sech}^2(kX)`$, $`C_r = 2k\,\mathrm{sech}(kX)(\partial_X - kb)`$, adjoint kernels $`\mathrm{sech}(kX)(1, X)`$ and $`\mathrm{sech}(kX)(b, 1 - kXb)`$), conjugated directly to free Klein–Gordon evolution $`U_1`$ via the reflectionless probe of Theorem 3.2(3).*

   *In these coordinates, $`M_{\mathrm{fl},0}`$ acts exactly as $`F' = W_0 F + \mathbf{1}_- \gamma(1 - W_0)(A_G, 0)`$, $`D'_{\mathrm{disp}} = U_1 D_{\mathrm{disp}}`$, $`z' = z + P_{\mathrm{cyc}} l_j \gamma + \mathbf{1}_- \mathcal{L}_{\mathrm{ac}}(F_1 - \gamma A_G, U)/s_{\mathrm{rot}}^2`$, $`\gamma' = \gamma`$ (with $`\mathcal{L}_{\mathrm{ac}}(\phi, U) = \phi(P_{\mathrm{cyc}}) + \int_0^{P_{\mathrm{cyc}}} U(\xi)\,d\xi`$), accounting for all resonant and period-multiple continuum waves without box truncation.*

3. *(Infinite-dimensional Schur reduction, simple growing Floquet pole, and exponential localization.) Seeking $`\rho = \exp(P_{\mathrm{cyc}} m_{\mathrm{tr}} \mu)`$ on any compact inside $`\mathrm{Re}\,\mu > 0`$, replacing $`W_0`$ by the exact massive wave step $`W_m`$ (unitary in $`\|F\|_m^2 = \|\partial_X F_1\|_2^2 + m_{\mathrm{tr}}^2 \|F_1\|_2^2 + \|U\|_2^2`$) yields $`O(m_{\mathrm{tr}}^2)`$ coupling residual $`\|\mathcal{B}_m\| \le C(c_j \|F\|_m + \|D_{\mathrm{disp}}\| + \lvert z\rvert + \lvert\gamma\rvert)`$ ($`c_- = 1`$, $`c_+ = m_{\mathrm{tr}}^{-1/2}`$) and strong convergence $`m_{\mathrm{tr}} R_m F \to 0`$, $`m_{\mathrm{tr}} R_D D_{\mathrm{disp}} \to 0`$ (with massive dispersive resolvent $`R_D = (\rho - U_1)^{-1}`$) together with local plateau recovery $`\|R_m(1 - W_0)(A_G, 0) - \chi(m_{\mathrm{tr}} X)(A_G, 0)\|_m = o(1)`$. Eliminating $`(F, D_{\mathrm{disp}})`$ by Neumann inversion and using the exact symplectic flux identity $`\Omega(Z_j, v)\rvert_{P_{\mathrm{cyc}}} - \Omega(Z_j, v)\rvert_0 = -m_{\mathrm{tr}}^2 \int_0^{P_{\mathrm{cyc}}} \int Z_j^{\mathsf{T}} R_{\mathrm{tr}} v\,dX\,dT`$ produces the exact $`2 \times 2`$ limiting characteristic determinants*

```math
\Delta_-(\mu) = \mu^2 - k^2, \qquad \Delta_+(\mu) = \mu^2 + \frac{k^3}{4\omega_{\mathrm{br}}^2} J_+, \qquad J_- = 4k, \qquad J_+ = \frac{2}{k}\int_{-1}^1 \left[\frac{(1 - b^2)(2 + u_b)}{s_{\mathrm{rot}}^2 (1 + u_b)^{3/2}} + \frac{b^2}{\sqrt{1 + u_b}}\right] db,
```

   *where $`u_b = k^2(1 - b^2)/\omega_{\mathrm{br}}^2`$. Because $`I_- = 4/k > 0`$ with $`l_- = -1`$ gives negative effective inertia against positive transverse cost $`J_- = 4k > 0`$, Rouché's theorem on $`\lvert\mu - k\rvert \le k/2`$ proves that for every fixed $`0 < a_{\mathrm{rot}}, k < 1`$ there exists $`q_0(a_{\mathrm{rot}}, k) > 0`$ such that for every $`0 < \lvert q\rvert < q_0`$, the full linearized operator possesses a **simple** growing Floquet eigenvalue with physical growth rate*

```math
\sigma(q) = k\sqrt{1 - a_{\mathrm{rot}}^2}\,\lvert q\rvert + o(\lvert q\rvert), \qquad \rho = \exp\!\left(\frac{2\pi\sigma}{a_{\mathrm{rot}}\sqrt{1 - k^2}}\right) > 1,
```

   *whose eigenfunction decays **exponentially** as $`\lvert X\rvert \to \infty`$ (proved via exponentially weighted contour projection $`e^{\delta\sqrt{1+X^2}}`$). By contrast, $`\Delta_+`$ has no zeros on compacts inside $`\mathrm{Re}\,\mu > 0`$ (behavior near the imaginary axis remains open). Superposing over a narrow band of non-zero transverse wavevectors produces a 3D finite-norm localized perturbation growing in a fixed spatial window (separating genuine instability from convective drift).*

4. *(Exact budget-preserving initial-velocity bend and fixed-window exponential upper rate.) On a return slice $`N = e_1`$, preparing the purely velocity-shifted Cauchy datum*

```math
N(0, x, x_\perp) = e_1, \qquad N_t(0, x, x_\perp) = a_{\mathrm{rot}}\bigl(0, \cos f(X + \delta u_{\mathrm{sh}}(x_\perp)), \sin f(X + \delta u_{\mathrm{sh}}(x_\perp))\bigr)
```

   *preserves $`D = s_{\mathrm{rot}}^2`$, $`E`$, $`P`$, $`\mathbf{Q}`$, and $`W`$ **identically on every fixed transverse line** $`x_\perp`$ (hence over any periodic transverse torus, or on open transverse space when $`u_{\mathrm{sh}}`$ decays) for every amplitude $`\delta`$ (no external walls or source). For a single transverse cosine harmonic, its $`\delta`$-derivative at $`0`$ is exactly $`Z`$, whose spectral projection onto the growing pole satisfies $`\mathcal{P}_m Z \to \tfrac{1}{2} Z`$ (a non-orthogonal residue coefficient, not an energy fraction). For any smooth compactly supported odd test weight $`\chi(X)`$ ($`\chi \ge 0`$ on $`X > 0`$), the return-slice axial-charge difference functional $`L(v)`$ satisfies $`LZ = 4k \int \chi\, b\,\mathrm{sech}^2(kX)\,dX > 0`$, and meromorphicity of $`L(\rho - M_{\mathrm{fl},m})^{-1} Z`$ on $`\lvert\rho\rvert > 1 + P_{\mathrm{cyc}} k m_{\mathrm{tr}}/4`$ proves the unconditional fixed-window exponential upper rate*

```math
\limsup_{n\to\infty} \lvert L M_{\mathrm{fl},m}^n Z\rvert^{1/n} \ge \rho_m > 1,
```

   *measurable by small-amplitude nonlinear releases in the order $`\delta \to 0`$ at each fixed finite cycle count $`n`$ (without asserting global unboundedness or nonlinear breakup at fixed finite $`\delta`$, which is investigated directly in Section 5).*

### Tier II — Primary-JSON Verified Numerical Certificates (Tables 11–13)

*Table 11. Two-grid convergence audit of the full 4D geodesic second variation (`packet_288/raw/metric.json`, 18 rows), Euler–Lagrange flux divergence on modes $`Y, Z`$ and acoustic waves (`packet_288/raw/flux.json`, 54 rows), and composite-Simpson symplectic/transverse quadratures (`packet_288/raw/integral.json`, 6 rows). Both central-difference checks converge at exact second order (`4.00x`), while quadrature error drops by `7326x` to $`\le 1.554 \times 10^{-7}`$ (Theorem 4.1(1)–(3)).*

| Verification | Step / $`N_1`$ | Step / $`N_2`$ | Max Error 1 | Max Error 2 | Convergence Ratio |
|---|---|---|---|---|---|
| `metric` | `0.01` | `0.005` | `0.00020842386122` | `5.2096778828e-05` | `4.0007053393` |
| `flux` | `0.01` | `0.005` | `0.0020689442517` | `0.00051740616847` | `3.9986849361` |
| `integral` | `128` | `256` | `0.0011378960013` | `1.5532931719e-07` | `7325.7001438` |

*Table 12. Fine-grid ($`N = 256`$, $`64`$ periodic time nodes) symplectic inertias $`I_- = 4/k`$, $`I_+ = -4/k^2`$, transverse costs $`J_- = 4k`$, $`J_+`$, and unweighted odd observable $`LZ = 8/3`$ (for weight $`\tanh(kX)`$) across all three preregistered breather pairs (`packet_288/raw/integral.json`). Every value matches independent 80-node Gauss–Legendre and closed-form Theorem 4.1(2)–(4) within $`\le 1.554 \times 10^{-7}`$.*

| $`a_{\mathrm{rot}}`$ | $`k`$ | $`I_-`$ | $`I_+`$ | $`J_-`$ | $`J_+`$ | $`LZ`$ |
|---|---|---|---|---|---|---|
| `0.6` | `0.8` | `5` | `-6.25` | `3.2` | `6.170490223` | `2.6666666667` |
| `0.8` | `0.6` | `6.6666666667` | `-11.111111111` | `2.4` | `19.477417968` | `2.6666666667` |
| `0.4` | `0.96` | `4.1666666667` | `-4.3402777778` | `3.8399998757` | `1.8594250763` | `2.6666666667` |

*Table 13. Free massive acoustic resolvent inversion $`(R_m (1 - W_0)(1, 0))`$ in Fourier space at $`m_{\mathrm{tr}} = 0.0125`$, $`\mu = k`$ across off-resonant wavenumbers $`p \in \{0.7, 1.3\}`$ and exact period-multiple wavenumbers $`p = \omega_{\mathrm{br}} = \sqrt{1 - k^2}`$ (`packet_288/raw/resolvent.json`, 9 rows at $`m_{\mathrm{tr}} = 0.0125`$; all `27` rows across $`m_{\mathrm{tr}} \in \{0.05, 0.025, 0.0125\}`$ match closed-form complex inversion within $`\le 1.150 \times 10^{-15}`$, and all `24` Darboux dispersive slice records of `packet_288/raw/probe.json` match within $`\le 3.141 \times 10^{-15}`$). At $`p = \omega_{\mathrm{br}}`$, the source $`(1 - W_0)(1, 0)`$ vanishes identically (leaving a zero-measure set in the strong $`L^2`$ integral limit of Theorem 4.1(3)).*

| $`k`$ | $`p`$ | $`m_{\mathrm{tr}}`$ | First Component | Second Component |
|---|---|---|---|---|
| `0.8` | `0.7` | `0.0125` | `0.93888530498` | `0.059819536303` |
| `0.8` | `0.6` | `0.0125` | `-2.7387975631e-17` | `-1.3309310772e-15` |
| `0.8` | `1.3` | `0.0125` | `0.93941255283` | `0.11094032867` |
| `0.6` | `0.7` | `0.0125` | `0.96658978693` | `-0.047827246061` |
| `0.6` | `0.8` | `0.0125` | `-5.1011454156e-17` | `-3.2288984441e-15` |
| `0.6` | `1.3` | `0.0125` | `0.97050282932` | `-0.015079780278` |
| `0.96` | `0.7` | `0.0125` | `0.86616819166` | `0.00065768964709` |
| `0.96` | `0.28` | `0.0125` | `-1.602635649e-17` | `-2.218225087e-16` |
| `0.96` | `1.3` | `0.0125` | `0.86288391722` | `-0.071645043221` |

---

<a id="p289"></a>
## 5. Nonlinear Bent-Layer Work Redistribution, Early Curvature Laws, and 12-Cycle GPU Evolution (Package 289)

### Tier I — Exact Continuum Results

**Theorem 5.1 (Exact Affine-Slope Normal Rescaling, Slow-Bend Splitting Law, and $`T^{-4}`$ Supercritical Tail):**
*Fix the pure-root boundary $`\alpha = 0`$, uniform equatorial rotor $`0 < a_{\mathrm{rot}} < 1`$, $`s_{\mathrm{rot}} = \sqrt{1 - a_{\mathrm{rot}}^2}`$, scaled coordinates $`T = a_{\mathrm{rot}} t`$, $`X = a_{\mathrm{rot}} x / s_{\mathrm{rot}}`$, $`Y = a_{\mathrm{rot}} x_\perp / s_{\mathrm{rot}}`$, and initial budget-preserving bent-layer data $`N(0) = e_1`$, $`N_t(0) = a_{\mathrm{rot}}(0, \cos f(X - c(Y)), \sin f(X - c(Y)))`$ ($`f(r) = 4\arctan e^{kr}`$, $`0 < k < 1`$). Along every vertical line, initial projected excesses are identically $`E = P = 0`$, $`\mathbf{Q} = -(4/k) e_3`$, and $`W = 4 a_{\mathrm{rot}}/k`$. Then:*

1. *(Exact affine-slope normal rescaling and non-radiative splitting.) Whenever $`c(Y)`$ is affine with slope factor $`A_{\mathrm{sl}} = \sqrt{1 + \lvert\nabla c\rvert^2}`$, rotating into the normal coordinate $`r = (X - c)/A_{\mathrm{sl}}`$ yields the exact Theorem 3.1(1) solution with rescaled profile parameter and proper work per unit arclength/area*

```math
K_{\mathrm{sl}} = k A_{\mathrm{sl}} = k\sqrt{1 + \lvert\nabla c\rvert^2}, \qquad W_{\mathrm{own}} = \frac{4 a_{\mathrm{rot}}}{K_{\mathrm{sl}}}, \qquad B_R(T; K_{\mathrm{sl}}) = \frac{\tanh(K_{\mathrm{sl}} R)}{1 + g(T)^2\,\mathrm{sech}^2(K_{\mathrm{sl}} R)},
```

   *where $`g'' = (K_{\mathrm{sl}}^2 - 1)g`$, $`g(0) = 0`$, $`g'(0) = K_{\mathrm{sl}}`$. Because shifting $`X \mapsto X - c(Y)`$ narrows the normal width by $`A_{\mathrm{sl}}^{-1}`$ (distinct from a rigid rotation of the layer, which would replace $`k`$ by $`k/A_{\mathrm{sl}}`$), any affine slope with $`K_{\mathrm{sl}} \ge 1`$ drives work symmetrically out of every fixed central window $`\lvert r\rvert < R`$ into two organized separating layers (logarithmically at $`K_{\mathrm{sl}} = 1`$, ballistically at physical speed $`v_{\mathrm{phys}}(K_{\mathrm{sl}}) = s_{\mathrm{rot}}\sqrt{K_{\mathrm{sl}}^2 - 1}/K_{\mathrm{sl}}`$ for $`K_{\mathrm{sl}} > 1`$, carrying zero local laboratory energy excess and zero momentum, solely via axial current $`-a_{\mathrm{rot}} j_3`$). This criterion governs **initial** affine/slow-bend slopes and cannot be applied blindly to an instantaneous late-time slope measured during nonlinear evolution.*

2. *(Slow-bend limit and $`T^{-4}`$ supercritical tail.) For a periodic slow bend $`c_L(Y) = L\, C(Y/L)`$ with projection distribution $`\mu`$ of $`K_{\mathrm{sl}} = k\sqrt{1 + \lvert\nabla C\rvert^2}`$, finite-speed quasilinear comparison on light cones proves that as $`L \to \infty`$ at each fixed $`T`$, local normal tubes converge to $`(K_{\mathrm{sl}}, B_R)`$ with normal-ray Jacobian $`1 + O(R/L)`$. Taking $`L \to \infty`$, then $`T \to \infty`$, then $`R \to \infty`$, the retained work fraction equals $`\mu((0, 1))`$, while the self-similar $`\xi = r/T`$ velocity measure is*

```math
\mu\bigl((0, 1]\bigr)\,\delta_0 + \int_{K_{\mathrm{sl}} > 1} \frac{\delta_{v_{\mathrm{sc}}(K_{\mathrm{sl}})} + \delta_{-v_{\mathrm{sc}}(K_{\mathrm{sl}})}}{2}\, d\mu(K_{\mathrm{sl}}), \qquad v_{\mathrm{sc}}(K_{\mathrm{sl}}) = \frac{\sqrt{K_{\mathrm{sl}}^2 - 1}}{K_{\mathrm{sl}}} \quad (\text{in } r/T\text{ units}).
```

   *(Note that threshold mass $`\mu(\{1\})`$ sits at zero velocity yet leaves every fixed-width window as $`T^{-2}`$.) Whenever $`\mu`$ has a bounded density $`h_\mu`$ on $`(1, 1 + \delta)`$ with right limit $`h_\mu(1+) > 0`$, the supercritical remainder in any fixed window $`R > 0`$ obeys*

```math
\int_{K_{\mathrm{sl}} > 1} B_R(T; K_{\mathrm{sl}})\, d\mu = \frac{h_\mu(1+)\tanh R\,\cosh^2 R}{T^4} \int_0^\infty \frac{u^3}{\sinh^2 u}\,du + o(T^{-4}), \qquad \int_0^\infty \frac{u^3}{\sinh^2 u}\,du = \frac{3}{2}\zeta(3).
```

   *For $`C(z) = B\cos z`$ with $`B > b_0 = \sqrt{k^{-2} - 1}`$, retention is $`(2/\pi)\arcsin(b_0/B)`$ and $`h_\mu(1+) = 2 / (\pi k^2 b_0 \sqrt{B^2 - b_0^2})`$.*

**Theorem 5.2 (Exact Moving-Window Work-Flux Balance and Early-Time $`T^4`$ / $`T^6`$ Curvature Laws):**
*Under the pure-root bent-layer initial data of Theorem 5.1, write $`u_{\mathrm{gr}} = N_T`$, $`v_i = \partial_i N`$ in the scaled spatial coordinates $`(X, Y)`$, with spatial metric $`g_{ij} = s_{\mathrm{rot}}^2 \delta_{ij} + a_{\mathrm{rot}}^2 v_i \cdot v_j`$, inverse $`g^{ij}`$, shift $`b^i = a_{\mathrm{rot}}^2 g^{ij}(u_{\mathrm{gr}} \cdot v_j)`$, and lapse factor $`\ell_{\mathrm{gr}} = 1 - a_{\mathrm{rot}}^2 \lvert u_{\mathrm{gr}}\rvert^2 + a_{\mathrm{rot}}^2 b^i(u_{\mathrm{gr}} \cdot v_i)`$, giving the exact graph PDE $`N_{TT} = B_{\mathrm{gr}} - [(N \cdot B_{\mathrm{gr}} + \lvert u_{\mathrm{gr}}\rvert^2)/\lvert N\rvert^2] N`$ ($`B_{\mathrm{gr}} = 2 b^i (u_{\mathrm{gr}})_i + (\ell_{\mathrm{gr}} g^{ij} - b^i b^j) N_{ij}`$), local work flux $`F_i = (S_i - a_{\mathrm{rot}} j_{3i})/s_{\mathrm{rot}}`$ ($`w_T + \partial_X F_X + \nabla_Y \cdot F_Y = 0`$), and normalized vertical column work $`M_{\mathrm{col}}(T, Y) = k s_{\mathrm{rot}} \int w\,dX / (4 a_{\mathrm{rot}}^2)`$:*

1. *(Exact comoving window balance.) For any smooth graph $`X = c(Y, T)`$ and half-width $`R > 0`$, the work inside $`c(Y, T) - R < X < c(Y, T) + R`$ obeys the exact conservation identity*

```math
\partial_T \int_{c - R}^{c + R} w\,dX + \nabla_Y \cdot \int_{c - R}^{c + R} F_Y\,dX = -\Bigl[F_X - c_T w - \nabla c \cdot F_Y\Bigr]_{c - R}^{c + R},
```

   *while the initial center acceleration $`c_{TT}(0) = \Delta_Y c`$ straightens a sinusoidal bend at $`O(T^2)`$ before the Floquet growing projection takes over.*

2. *(Two-direction early $`T^4`$ Hessian-determinant law.) Expanding the full graph PDE at $`T = 0`$ gives $`u_{\mathrm{gr}} \cdot v_i = T^3 H_i + O(T^5)`$ with $`H_Y = (f')^2(\nabla c\,\Delta c - c'' \nabla c)/3`$. Integrating across $`X \in \mathbb{R}`$ cancels all total gradients and uses $`\int (f')^2(1 - a_{\mathrm{rot}}^2 \cos f)\,dr = 8k(1 + a_{\mathrm{rot}}^2/3)`$, proving for **two** active transverse directions*

```math
M_{\mathrm{col}}(T, Y) = 1 + \frac{k^2(1 + a_{\mathrm{rot}}^2/3)}{3 s_{\mathrm{rot}}^2}\, T^4 \det c''(Y) + O(T^6),
```

   *which has opposite signs at extrema versus saddles of $`c(Y_1, Y_2)`$ (and vanishes identically when $`c`$ depends on only one transverse coordinate $`Y`$, where $`H_Y \equiv 0`$; the laboratory energy excess carries the same $`T^4`$ coefficient without the $`a_{\mathrm{rot}}^2/3`$ axial-charge term).*

3. *(One-direction early $`T^6`$ law and exact sign reversal at $`k = 1/3`$.) For a single active transverse coordinate $`Y`$ ($`\beta_{\mathrm{rot}} = a_{\mathrm{rot}}^2 / s_{\mathrm{rot}}^2`$), carrying the full PDE and momentum-balance expansion to fifth order in $`F_Y`$ produces exact cancellation of **every** $`\beta_{\mathrm{rot}}`$-dependent term via $`\beta_{\mathrm{rot}}(1 - a_{\mathrm{rot}}^{-2}) = -1`$, leaving the $`a_{\mathrm{rot}}`$-independent sixth-order column law*

```math
M_{\mathrm{col}}(T, Y) = 1 + \frac{k^2(9k^2 - 1)}{135}\,\partial_Y^2(c_Y^2)\, T^6 + O(T^8).
```

   *At $`k = 1/3`$, this sixth-order coefficient vanishes identically; for $`c = -\delta\cos(m Y)`$ and $`k > 1/3`$ (including $`k = 0.6`$), early exchange **reduces** column work at the maximum-slope nodes $`\cos(m Y) = 0`$ ($`\partial_Y^2(c_Y^2) < 0`$), opposite to the late-time nodal peak observed in the 12-cycle nonlinear PDE evolution below — demonstrating explicitly that early-time Taylor signs do not predict late-time nonlinear concentration.*

### Tier II — Primary-JSON Verified Numerical Certificates (Tables 14–19)

All direct 2+1D PDE simulations in Tables 14–18 solve the unmodified pure-root graph equation (Theorem 5.2, sixth-order central differences, RK4, zero filtering, zero sphere/velocity re-normalization) on `Tesla T4` GPUs (`packet_289/raw/series289.json.gz` and `packet_289/raw/late289.json.gz`) for $`a_{\mathrm{rot}} = 0.4`$, $`k = 0.6`$, $`P_{\mathrm{cyc}} = 2\pi/0.8`$, and $`c(Y) = -\delta\cos(0.2 Y)`$ on transverse period $`10\pi`$ ($`m_{\mathrm{tr}} = 0.2`$, causal margin $`12 P_{\mathrm{cyc}}/s_{\mathrm{rot}} + 18 < 124`$).

*Table 14. Full 12-run `Tesla T4` GPU resolution, boundary-size, determinant-margin, geometric-constraint, conserved-budget, and Simpson flux-balance gate summary across the 7-cycle (`series289.json.gz`, rows 1–7, $`225`$ slices) and 12-cycle (`late289.json.gz`, rows 8–12, $`385`$ slices) suites. Every single run passes all preregistered acceptance gates across all slices: $`\min D > 0.8282`$ (well above $`0.05`$), max norm error $`\le 1.655 \times 10^{-4}`$, max tangency error $`\le 1.756 \times 10^{-6}`$, max normalized budget drift $`\le 1.550 \times 10^{-5}`$, and max Simpson window flux-balance residual $`\le 1.512 \times 10^{-5}`$ (Theorem 5.2(1)).*

| $`L`$ | $`1/\Delta X`$ | Steps/$`P_{\mathrm{cyc}}`$ | $`\delta`$ | Slices $`n`$ | $`\min D`$ | Max $`\lvert N^2 - 1\rvert`$ | Max Tang. | Max $`\Delta N`$ | Max $`\Delta u`$ | Max Budget | Max Balance |
|---|---|---|---|---|---|---|---|---|---|---|---|
| `80` | `10` | `256` | `0` | `225` | `0.83999734293` | `5.6282883519e-05` | `1.0238366653e-06` | `0.095947008092` | `0.1198562077` | `1.8807074549e-06` | `1.6787771038e-06` |
| `80` | `10` | `256` | `0.2` | `225` | `0.83336354698` | `5.5630475171e-05` | `9.8784371122e-07` | `0.09596236689` | `0.11991644556` | `3.0200689114e-06` | `2.9294268018e-06` |
| `80` | `10` | `256` | `0.02` | `225` | `0.83838155018` | `5.6276202077e-05` | `1.0235009291e-06` | `0.095954391068` | `0.1198972027` | `1.8990277055e-06` | `1.6936096113e-06` |
| `80` | `15` | `384` | `0` | `225` | `0.83999947302` | `1.1124464456e-05` | `2.0235623554e-07` | `0.063984298707` | `0.079957360622` | `3.5864222503e-07` | `5.1995271262e-07` |
| `80` | `15` | `384` | `0.2` | `225` | `0.83335968525` | `1.0995404145e-05` | `1.9524158512e-07` | `0.063991132927` | `0.079978319978` | `5.8467298802e-07` | `7.9857967878e-07` |
| `80` | `15` | `384` | `0.02` | `225` | `0.83837694528` | `1.1123142261e-05` | `2.0228981294e-07` | `0.063987155452` | `0.079971401045` | `3.6227707567e-07` | `5.2231937104e-07` |
| `96` | `10` | `512` | `0.2` | `225` | `0.83336364678` | `3.4797673387e-06` | `6.1788118733e-08` | `0.095962379708` | `0.1199164544` | `1.7622418613e-07` | `4.7958238356e-07` |
| `124` | `10` | `256` | `0` | `385` | `0.83999182997` | `0.00016541058117` | `1.7552126026e-06` | `0.095947008092` | `0.1198562077` | `5.5229034219e-06` | `4.9359196895e-06` |
| `124` | `10` | `256` | `0.2` | `385` | `0.82828876932` | `0.00014488923014` | `1.1871807973e-06` | `0.09596236689` | `0.11991644556` | `1.5495663767e-05` | `1.5114006821e-05` |
| `124` | `15` | `384` | `0` | `385` | `0.83999838087` | `3.2693144072e-05` | `3.4689890931e-07` | `0.063984298707` | `0.079957360622` | `1.0532945496e-06` | `1.0834669398e-06` |
| `124` | `15` | `384` | `0.2` | `385` | `0.82829200001` | `2.8636085961e-05` | `2.3462466886e-07` | `0.063991132927` | `0.079978319978` | `3.0248535678e-06` | `3.907965866e-06` |
| `136` | `10` | `512` | `0.2` | `385` | `0.82828706622` | `9.0623902218e-06` | `7.4249401627e-08` | `0.095962379708` | `0.1199164544` | `9.4282150576e-07` | `2.0257257959e-06` |

*Table 15. Seven-cycle nonlinear onset comparison at integer cycles $`T/P_{\mathrm{cyc}} = 0..7`$ (`packet_289/raw/series289.json.gz`, $`L = 80`$ coarse/fine plus $`L = 96`$ half-timestep check). Both $`\delta = 0.02`$ and $`\delta = 0.2`$ exceed five-fold initial bend amplitude across integer cycles; the preregistered nonlinear divergence gate between $`\delta = 0.2`$ and $`10\times`$ the $`\delta = 0.02`$ response triggers at $`T/P_{\mathrm{cyc}} = 205/32 = 6.40625`$, reaching gap $`0.3443`$ at cycle $`7`$ (strong fine $`1.43151`$ versus $`10\times`$ weak fine $`1.77585`$, 3-run strong spread $`1.941 \times 10^{-4}`$), mirrored in the odd charge-difference test (Theorem 4.1(4)).*

| $`T/P_{\mathrm{cyc}}`$ | $`\delta = 0.02`$ Coarse | $`\delta = 0.02`$ Fine | $`\delta = 0.2`$ Coarse | $`\delta = 0.2`$ Fine | $`\delta = 0.2`$ ($`L=96`$) | Odd Test Fine | $`10\lvert c_{0.02}\rvert - \lvert c_{0.2}\rvert`$ |
|---|---|---|---|---|---|---|---|
| `0` | `0.019999999608` | `0.019999999608` | `0.19999999605` | `0.19999999605` | `0.19999999605` | `0.079884997154` | `2.5411839299e-11` |
| `1` | `0.016965300485` | `0.016965304504` | `0.16970589665` | `0.16970593689` | `0.16970594236` | `0.085184146343` | `-5.289185525e-05` |
| `2` | `0.02371748076` | `0.023717555054` | `0.23728130536` | `0.23728204735` | `0.23728216421` | `0.11439154907` | `-0.00010649680853` |
| `3` | `0.034457670264` | `0.034458046113` | `0.34376895594` | `0.34377268346` | `0.3437732888` | `0.15457299266` | `0.00080777766519` |
| `4` | `0.049461455586` | `0.049462858321` | `0.4883739378` | `0.48838763456` | `0.4883898979` | `0.22153440822` | `0.0062409486445` |
| `5` | `0.075064388489` | `0.075068599854` | `0.72133175592` | `0.72137139837` | `0.72137799564` | `0.32294410168` | `0.029314600166` |
| `6` | `0.11584967617` | `0.11586040444` | `1.0480652388` | `1.0481569381` | `1.0481722588` | `0.43924516419` | `0.11044710621` |
| `7` | `0.1775597293` | `0.17758478222` | `1.4313480089` | `1.4315142028` | `1.4315420368` | `0.53300240641` | `0.34433361941` |

*Table 16. Twelve-cycle strong-bend ($`\delta = 0.2`$) fine-grid evolution ($`L = 124`$, $`1/\Delta X = 15`$, `packet_289/raw/late289.json.gz`, integer cycles $`T/P_{\mathrm{cyc}} = 0..12`$), with 3-run spread across coarse ($`L = 124`$), fine ($`L = 124`$), and boundary/timestep control ($`L = 136`$, $`512`$ steps/$`P_{\mathrm{cyc}}`$). The first cosine harmonic peaks in magnitude at $`2.71505`$ near $`T/P_{\mathrm{cyc}} = 308/32 = 9.625`$ and **reverses** down to $`1.24659`$ by cycle $`12`$, while work retention stays high: $`91.73\%`$ (fixed $`R = 6`$), $`92.14\%`$ (comoving $`R = 6`$), $`98.59\%`$ (comoving $`R = 10`$), and $`99.58\%`$ (fixed $`R = 14`$), with max 3-run window-fraction spread $`\le 3.591 \times 10^{-5}`$.*

| $`T/P_{\mathrm{cyc}}`$ | First Harm. $`c_1`$ | 3-Run $`c_1`$ Spread | Fixed $`R = 6`$ | Comov. $`R = 6`$ | Fixed $`R = 10`$ | Comov. $`R = 10`$ | Fixed $`R = 14`$ | Max Frac. Spread |
|---|---|---|---|---|---|---|---|---|
| `0` | `-0.19999999605` | `2.7755575616e-17` | `0.99833338469` | `0.99835705462` | `0.99998626965` | `0.99998646525` | `0.999999887` | `3.3306690739e-16` |
| `1` | `-0.16970593689` | `4.5707912177e-08` | `0.9983346326` | `0.99834219199` | `0.99998622168` | `0.99998641395` | `0.99999989355` | `3.0796931894e-08` |
| `2` | `-0.23728204735` | `8.5885516132e-07` | `0.99825481135` | `0.99826599243` | `0.99996232437` | `0.99996095711` | `0.99999206973` | `1.269028751e-07` |
| `3` | `-0.34377268346` | `4.3328538434e-06` | `0.99811245937` | `0.99817835821` | `0.99994783446` | `0.99994934869` | `0.99998500862` | `2.9321618544e-07` |
| `4` | `-0.48838763456` | `1.5960101951e-05` | `0.99782090619` | `0.99790793512` | `0.99990373851` | `0.99990554854` | `0.99997433954` | `5.4642753189e-07` |
| `5` | `-0.72137139837` | `4.6239717345e-05` | `0.99700894948` | `0.9972286114` | `0.99979200123` | `0.99978999137` | `0.99993863597` | `9.3724947015e-07` |
| `6` | `-1.0481569381` | `0.0001070200002` | `0.99505399096` | `0.99577218447` | `0.99955202393` | `0.9995591785` | `0.99987730741` | `1.5834579422e-06` |
| `7` | `-1.4315142028` | `0.0001940279151` | `0.9905761532` | `0.99265846506` | `0.99902610088` | `0.99904907517` | `0.99973912855` | `2.802670334e-06` |
| `8` | `-1.8459138964` | `0.00025169341285` | `0.98060190427` | `0.98644387772` | `0.99790421375` | `0.99797464885` | `0.99941779721` | `4.7395201465e-06` |
| `9` | `-2.306385086` | `0.00027788241432` | `0.95935021677` | `0.97456828891` | `0.99585191762` | `0.99617060026` | `0.99879686586` | `6.7195268514e-06` |
| `10` | `-2.6199193238` | `0.0005127747994` | `0.92894040484` | `0.95267387458` | `0.99221620104` | `0.99354038883` | `0.99792508443` | `1.74601019e-05` |
| `11` | `-2.2809279532` | `0.00092722373019` | `0.9175085807` | `0.93385913166` | `0.98745641602` | `0.98954329242` | `0.9968848843` | `3.5900386704e-05` |
| `12` | `-1.2465852814` | `0.0010708825886` | `0.91730928574` | `0.92135292185` | `0.98463108154` | `0.98589341067` | `0.99577619004` | `3.3649933548e-05` |

*Table 17. Twelve-cycle geometric and normal-tube concentration diagnostics on the fine grid (`packet_289/raw/late289.json.gz`, all `25` half-cycle slices $`T/P_{\mathrm{cyc}} = 0, 0.5, \dots, 12`$). Ratios $`R_2`$ and $`R_3`$ compare maximal normal-tube work density per unit arclength (radii $`2`$ and $`3`$) against the synchronous flat control ($`\delta = 0`$). Across all `33` slices of the final cycle ($`T/P_{\mathrm{cyc}} \in [11, 12]`$), nodal concentration remains strictly elevated ($`R_2 \ge 1.1922`$, $`R_3 \ge 1.3951`$, reaching $`1.2063`$ and $`1.4434`$ at cycle $`12`$), with zero split normal profiles (`split = 0`) and injective normal tubes across all `385` slices (max focusing $`3\max\lvert c_{YY}\rvert \le 0.5395`$ on the 25 half-cycle rows, $`\le 0.6187`$ across all 385 fine slices, and $`\le 0.6188 < 0.9`$ across all 3 strong runs; max slope $`\le 0.4801`$ half-cycle and $`\le 0.5045 < 4/3`$ across all 385 fine slices). Away from the nodal peaks, the worst normal-boundary ratio `Edge` reaches $`0.7287`$ on the half-cycle rows and $`\le 0.8236 < 1`$ across all 385 fine slices, reflecting layer broadening off-peak (so $`R = 3`$ captures peak concentration, not all off-peak work).*

| $`T/P_{\mathrm{cyc}}`$ | Arclength | Max Slope | Focusing | Max $`R = 6`$ / Len | Min $`R = 6`$ / Len | Tube $`R_2`$ Ratio | Tube $`R_3`$ Ratio | Split Frac. | Max Edge/Peak |
|---|---|---|---|---|---|---|---|---|---|
| `0` | `1.0003998801` | `0.039999999215` | `0.023999999517` | `0.99835705462` | `0.99755932615` | `1` | `1` | `0` | `0.10359857639` |
| `0.5` | `1.0003206852` | `0.035823696813` | `0.021484563317` | `0.99816416161` | `0.99790876677` | `0.99984855479` | `0.99978121576` | `0` | `0.10392945896` |
| `1` | `1.0002879389` | `0.03394600963` | `0.020355985857` | `0.99841947198` | `0.99768991088` | `1.0000562878` | `1.0000612256` | `0` | `0.10476790741` |
| `1.5` | `1.0003744886` | `0.038726292935` | `0.023193878783` | `0.99866432844` | `0.99719232203` | `1.0000971944` | `1.0001936706` | `0` | `0.1046260449` |
| `2` | `1.0005627903` | `0.047495650688` | `0.028403411169` | `0.99893473594` | `0.99647490035` | `1.0003148961` | `1.0004664933` | `0` | `0.105192417` |
| `2.5` | `1.0008314989` | `0.057752257541` | `0.034501396887` | `0.99944661997` | `0.9953643728` | `1.0006951625` | `1.0009757327` | `0` | `0.1063455784` |
| `3` | `1.0011807519` | `0.068864116894` | `0.041057389976` | `1.0003183888` | `0.99369579095` | `1.0011825191` | `1.0017220599` | `0` | `0.10800874649` |
| `3.5` | `1.0016609973` | `0.081777249619` | `0.048553725679` | `1.0020187821` | `0.99086698346` | `1.0020403797` | `1.003075791` | `0` | `0.11023502709` |
| `4` | `1.0023809934` | `0.098094738485` | `0.057869161647` | `1.0048869169` | `0.98624544394` | `1.00342654` | `1.0053174742` | `0` | `0.11340353307` |
| `4.5` | `1.0034961685` | `0.11917359849` | `0.069719088501` | `1.0090258402` | `0.97947375945` | `1.0053874045` | `1.008572824` | `0` | `0.11831810221` |
| `5` | `1.0051838272` | `0.14564346743` | `0.084231632677` | `1.0147805983` | `0.9697265033` | `1.0079961378` | `1.0131305119` | `0` | `0.12603317441` |
| `5.5` | `1.0076105594` | `0.17728872244` | `0.10120737149` | `1.0234121904` | `0.95583193163` | `1.0117060423` | `1.0199286726` | `0` | `0.13757490082` |
| `6` | `1.0108983545` | `0.21325125929` | `0.12014625653` | `1.0360128547` | `0.93589313358` | `1.0159936374` | `1.0293461838` | `0` | `0.15440727338` |
| `6.5` | `1.0150958737` | `0.25212784378` | `0.14120722109` | `1.0552371791` | `0.90878439523` | `1.0211905398` | `1.042935558` | `0` | `0.17775490133` |
| `7` | `1.0201865805` | `0.2919532446` | `0.16441338045` | `1.0818861461` | `0.87153094716` | `1.024375523` | `1.0595070481` | `0` | `0.20854196087` |
| `7.5` | `1.026183139` | `0.33000354928` | `0.19312518574` | `1.1217850425` | `0.82409398638` | `1.0274749845` | `1.08206894` | `0` | `0.24563934356` |
| `8` | `1.0332817596` | `0.36368278168` | `0.22731833819` | `1.1726024585` | `0.76241111584` | `1.024713352` | `1.1046607883` | `0` | `0.29328947684` |
| `8.5` | `1.0418770388` | `0.39025376494` | `0.27929387964` | `1.2455828427` | `0.68964825633` | `1.0285122385` | `1.1363110226` | `0` | `0.35813544538` |
| `9` | `1.0520383658` | `0.40826994697` | `0.35418158244` | `1.3288558555` | `0.6048785154` | `1.034992646` | `1.168942813` | `0` | `0.44640177967` |
| `9.5` | `1.0622083117` | `0.44589994045` | `0.44589644871` | `1.4327934931` | `0.51993135353` | `1.0648517571` | `1.2202363727` | `0` | `0.53089435812` |
| `10` | `1.0681657181` | `0.48002136673` | `0.52579078071` | `1.531035771` | `0.44335852127` | `1.1061597397` | `1.2775937784` | `0` | `0.59599562302` |
| `10.5` | `1.0650771621` | `0.4756841033` | `0.53943912709` | `1.626069519` | `0.38355985099` | `1.1579921787` | `1.3436480559` | `0` | `0.63948909842` |
| `11` | `1.0531593811` | `0.41945776487` | `0.51751778948` | `1.6999916152` | `0.33550875413` | `1.1922149125` | `1.3951552523` | `0` | `0.67437017036` |
| `11.5` | `1.0363348629` | `0.33632635887` | `0.46321863418` | `1.7664954478` | `0.29148645069` | `1.2054183062` | `1.4275400619` | `0` | `0.70722490877` |
| `12` | `1.0194189285` | `0.27122818402` | `0.42626277389` | `1.824715399` | `0.25312707609` | `1.2062834582` | `1.4434332955` | `0` | `0.72868488997` |

*Table 18. Exact Simpson time-integrated work-flux conservation audit over $`T/P_{\mathrm{cyc}} \in [0, 12]`$ on the fine grid (`packet_289/raw/late289.json.gz`, all `5` fixed and comoving windows). Every window matches start-minus-end work loss against integrated boundary outflow within $`\le 2.910 \times 10^{-6}`$ of initial work (with `0.4224%` net outflow across $`\lvert X\rvert = 14`$; Theorem 5.2(1)).*

| Window | Start $`T = 0`$ | End $`T = 12 P_{\mathrm{cyc}}`$ | Work Loss | Integrated Flux | Balance Residual |
|---|---|---|---|---|---|
| `fixed6` | `0.99833338469` | `0.91730928574` | `0.081024098952` | `0.081026040548` | `1.9415952473e-06` |
| `fixed10` | `0.99998626965` | `0.98463108154` | `0.015355188107` | `0.015357960558` | `2.7724509232e-06` |
| `fixed14` | `0.999999887` | `0.99577619004` | `0.0042236969596` | `0.0042266065205` | `2.909560899e-06` |
| `move6` | `0.99835705462` | `0.92135292185` | `0.077004132764` | `0.077006343368` | `2.2106036678e-06` |
| `move10` | `0.99998646525` | `0.98589341067` | `0.014093054575` | `0.014095803777` | `2.7492019616e-06` |

*Table 19. Exact rational one-direction early-time column-work coefficients at $`c_Y = 1, c_{YY} = 1, c_{YYY} = 0`$ (`packet_289/raw/six.json`, all `6` rational pairs, verifying Theorem 5.2(3) $`[T^2] = [T^4] = 0`$ and $`[T^6] = 2 k^2(9k^2 - 1)/135`$ with exact $`a_{\mathrm{rot}}`$-independence and sign reversal across $`k = 1/3`$). Independently, `packet_289/raw/normal.json` (60 affine-slope normal-profile rows across $`5`$ slopes, $`3`$ times, $`2`$ radii, and $`80/160`$ Simpson panels) matches Theorem 5.1(1) within $`\le 1.144 \times 10^{-6}`$ on the fine grid, and the Theorem 5.2(2) $`T^4`$ coefficient quadrature matches $`8k(1 + a_{\mathrm{rot}}^2/3)`$ within $`\le 5.576 \times 10^{-12}`$ at $`256`$ intervals.*

| $`a_{\mathrm{rot}}`$ | $`k`$ | Coeff. $`T^2`$ | Coeff. $`T^4`$ | Coeff. $`T^6`$ |
|---|---|---|---|---|
| `2/5` | `1/4` | `0` | `0` | `-7/17280` |
| `2/5` | `1/3` | `0` | `0` | `0` |
| `2/5` | `3/5` | `0` | `0` | `112/9375` |
| `3/5` | `1/4` | `0` | `0` | `-7/17280` |
| `3/5` | `1/3` | `0` | `0` | `0` |
| `3/5` | `3/5` | `0` | `0` | `112/9375` |

---

## 6. Tier III — Exclusions, Methodological Boundaries, and `OPEN` Ledger

### 6.1 Explicit Exclusions and Negative Controls Across Packages 286–289

1. **Package 286 Exclusions (`packet_286/REJECTED.md`):**
   - *Atomless finite-variation Fourier amplitudes:* Integrating continuous angular amplitudes with finite total variation gives zero mean energy density on $`\mathbb{R}^3`$; a positive power measure $`\mu`$ is required.
   - *Two-point spectral identity does not fix nonlinear transfer:* Identical two-point spectra, mean energy, and zero mean $`P, \mathbf{Q}`$ allow both mandatory $`O(\varepsilon^6 T)`$ broadband emission ($`M`$) and zero volume-limit emission ($`D_{\mathrm{dom}}`$). Bounded connected 4th/6th spectral densities are sufficient for emission; violating them does not by itself forbid emission.
   - *Emission rate versus Lyapunov instability and 1D slice versus 3D $`\Gamma`$:* Positive $`\Gamma > 0`$ establishes forced $`O(\varepsilon^6 T)`$ transfer in $`1 \ll T \le \varepsilon^{-1/20}`$, not exponential growth or energy-depletion extrapolation; the numerical slice integral in Table 4 checks the resonant kernel limit and does not equal the full 3D volume rate $`\Gamma`$.
   - *Rank-2 volume visibility versus single-domain rank and static sign:* In $`D_{\mathrm{dom}}`$, rank-2 area visibility is a multi-domain volume aggregate (single domains have spatial rank 1); at $`q = 0`$ mean spatial area vanishes identically, and $`K_{\mathrm{resp}}(s) = O(s^{-2})`$ is reversible directional dispersion, not dissipation.
2. **Package 287 Exclusions (`packet_287/REJECTED.md`, `packet_287/REPAIR.md`):**
   - *Global budgets and initial arrows do not fix fate:* Identical $`(E, P, \mathbf{Q}, W)`$ and identical flat initial arrows $`N(0, x) = e_1`$ accommodate both a persistent breather and a clearing dual-front history (initial $`\Pi`$ differs).
   - *No charge quantization at $`k = 1/\pi`$:* The $`-2\pi`$ full-return phase shift is selected solely to strip phase memory from the control; $`Q_3 = -4/k`$ varies continuously.
   - *Discrete spectral zero does not alone guarantee fixed-window retention:* At $`k = 1`$, a double zero exists yet every fixed central window empties logarithmically; simplicity on the open upper unit semicircle and reflection symmetry are both essential to Theorem 3.2(2).
   - *Late-probe phase advance is sub-characteristic and non-static:* $`\Delta t < 0`$ is a wavepacket phase advance upon traversing the breather, not superluminal front propagation and not a distant static force; the identity $`\mathcal{T}(p) = \mathcal{A}_{\mathrm{turn}}(p/2)^{-2}`$ does not extend to cleared sub-regions of the dual-front history.
   - *Transparent repair log (`packet_287/REPAIR.md`):* An initial numerical trial of `equator.json` normalized a half-profile numerator to $`-\pi`$ instead of $`-2\pi`$, producing $`Q_3 = -2\pi`$; this error was logged before rerun and retained permanently as a negative test (`Q = -2pi` rejected).
3. **Package 288 Exclusions (`packet_288/REJECTED.md`):**
   - *Failure of 1D $`\theta`$-only reduction and single $`\pi`$-wall analogy:* The transverse term $`-m_{\mathrm{tr}}^2 v^{\mathsf{T}} R_{\mathrm{tr}} v`$ couples both components and breaks 1D integrability; the breather connects identical rotor ends and requires its own secular pair $`(Z, G_{\mathrm{bst}})`$.
   - *Non-square-integrable plateau of $`G_{\mathrm{bst}}`$ and box-spectrum pitfalls:* Treating $`G_{\mathrm{bst}}`$ as an $`L^2`$ mode or discarding it breaks completeness; because $`\rho = 1`$ is embedded in the continuous spectrum, period-multiple frequencies fail pointwise convergence and require strong $`L^2`$ resolvent convergence on the full line.
   - *Even-sector caveat, non-orthogonal residue, and linear scope:* Absence of growing roots of $`\Delta_+`$ on compacts inside $`\mathrm{Re}\,\mu > 0`$ does not prove imaginary-axis stability; $`\mathcal{P}_m Z \to \tfrac{1}{2} Z`$ is a non-orthogonal projection coefficient, not an energy share; linear growth does not establish nonlinear breakup at fixed finite $`\delta`$.
4. **Package 289 Exclusions:**
   - *Shift versus rigid rotation and instantaneous late-time slope:* Shifting $`X \mapsto X - c(Y)`$ alters normal width; the initial affine threshold $`K_{\mathrm{sl}} = 1`$ does not apply to a snapshot of an evolved bend (indeed, the maximum late-time slope is $`0.480`$ on the 25 half-cycle rows of Table 17 and $`0.504`$ across all 385 slices, staying well below the affine threshold $`4/3`$).
   - *Harmonic reversal is neither recovery nor breakup:* Growth of $`\lvert c_1\rvert`$ does not measure work escape, and its reversal from $`2.715`$ to $`1.247`$ does not restore the flat breather (meanwhile nodal concentration strengthens).
   - *Column density versus normal tubes and outflow versus free radiation:* Tilted layers inflate vertical column integrals, so peak concentration is certified via normal tubes ($`R = 2, 3`$) with zero split profiles and injective normals ($`3\max\lvert c_{YY}\rvert \le 0.619 < 0.9`$ across all 385 slices) while off-peak edge ratios (`0.729` on half-cycle slices, $`\le 0.824 < 1`$ across all 385 slices) bar reading off-peak center curves as isolated peaks. Work crossing $`\lvert X\rvert = 14`$ includes all field rearrangements (including organized splitting layers in affine starts) and is not equated to free dispersive radiation.
   - *Early-time sign reversal and symmetry-suppressed perturbations:* In 1D, the exact $`T^6`$ law reverses sign at $`k = 1/3`$ and predicts early nodal *depletion* at $`k = 0.6`$, opposite to the 12-cycle nodal peak; moreover, perturbations that preserve $`X \mapsto -X`$ reflection symmetry ($`f(-X, Y) = 2\pi - f(X, Y)`$) leave the odd shift sector identically zero and do not test the Theorem 4.1 bend instability.

### 6.2 Complete `OPEN` Ledger (Table 20)

*Table 20. Complete consolidated `OPEN` ledger across Packages 286–289 (`15` open problems). Every `Primary Archive Path` points to the verbatim `packet_286..289/OPEN.md` record bundled inside `PAPER_LXXVII_PRIMARY_INPUTS.zip` and is verified mechanically by `verify_paper_lxxvii.py`.*

| ID | Pkg | Status | Primary Archive Path | Open Problem Statement |
|---|---|---|---|---|
| `O286-1` | `286` | `open` | `packet_286/OPEN.md` | Determine whether any statistically homogeneous ergodic background with positive $`\overline{e^2 - \lvert S\rvert^2}`$ and singular-spectrum connected 4th/6th correlations can cancel the resonant empty-band emission coefficient $`\Gamma`$ compatibly with a single smooth map (bounded connected spectral densities are already excluded). |
| `O286-2` | `286` | `open` | `packet_286/OPEN.md` | Establish the fate of broadband transfer in the mixed map $`M`$ at times $`T \gtrsim \varepsilon^{-2}`$ (probe modification, spectral growth atop background pumping beyond $`T \le \varepsilon^{-1/20}`$), and analyze seam stability and fixed-domain-size regimes in $`D_{\mathrm{dom}}`$ under joint growth of time and volume. |
| `O286-3` | `286` | `open` | `packet_286/OPEN.md` | Resolve the single-frequency spherical-shell limit (where radial-band leakage loses its mechanism because two positive minus one positive frequency stays on the sphere), angular transfer into excised spherical sectors, and singular spatial spectral-measure limits. |
| `O286-4` | `286` | `open` | `packet_286/OPEN.md` | Prove or exclude a nonlinear long-time mechanism sustaining two coherent transverse signals with shared propagation past free-wave phase-spread decay $`K_{\mathrm{resp}}(s) = O(s^{-2})`$, and determine any link to protected static sign or localized carriers. |
| `O287-1` | `287` | `open` | `packet_287/OPEN.md` | Complete the full linearized transverse spectral problem around the exact $`\alpha = 0`$ planar breather at arbitrary transverse wavenumber (small $`\lvert q\rvert`$ growing bend resolved in Section 4 / Package 288; finite $`\lvert q\rvert`$ instability edge and imaginary-axis phase sector remain open under `O288-2`). |
| `O287-2` | `287` | `open` | `packet_287/OPEN.md` | Track the moving bounded-work interval and probe-recoil trajectory when reflection symmetry is removed; determine whether nearby data decompose into a shifted breather plus radiation, whether shape and probe phase persist, and extend probe scattering to general polarizations and higher-order back-reaction. |
| `O287-3` | `287` | `open` | `packet_287/OPEN.md` | Extend the breather and transfer-determinant persistence analysis to positive $`\alpha > 0`$ (where the $`y`$-coordinate and Lax pair cease to close): compute the leading nonzero harmonic radiation rate and test adiabatic survival of the discrete spectral zero over many cycles. |
| `O287-4` | `287` | `open` | `packet_287/OPEN.md` | Establish full 3D spatial localization, edge cost, spontaneous nucleation of a discrete spectral zero from zero-less neutral wave data (excluded under separated $`L^1`$ splitting), and any conjugate static sign or distant inter-body force. |
| `O288-1` | `288` | `open` | `packet_288/OPEN.md` | Determine the full nonlinear outcome of budget-preserving finite bends comparing weighted charge shift, comoving work retention, and along-layer concentration (1D transverse bend evolved through 12 cycles in Section 5 / Package 289; two-direction bending and asymptotic late-time fate remain open under `O289-2..4`). |
| `O288-2` | `288` | `open` | `packet_288/OPEN.md` | Resolve the even phase-modulation sector near the imaginary axis (including period-multiple threshold crossings and acoustic-channel resonance), compute excited-tail decay rates and next-order root shifts, and locate the exact transverse instability bandwidth edge and any finite $`q`$ instabilities. |
| `O288-3` | `288` | `open` | `packet_288/OPEN.md` | Obtain uniform transverse spectral estimates in the singular limits $`k \to 0, 1`$, $`a_{\mathrm{rot}} \to 0, 1`$, positive $`\alpha > 0`$ (requiring a genuine background or controlled lifetime), and finite bodies with open transverse edges lacking the infinite planar starting point. |
| `O289-1` | `289` | `open` | `packet_289/OPEN.md` | Determine whether the signs and zeros of the early-time $`T^4`$ (two-direction) and $`T^6`$ (one-direction, zero at $`k = 1/3`$) work-redistribution laws survive cycle averaging over one or many periods, and derive the next-order term at $`k = 1/3`$ or a small-curvature cycle-transport law across column, normal-tube, and arclength measures. |
| `O289-2` | `289` | `open` | `packet_289/OPEN.md` | Identify what selects the number of nodal concentration centers under independent variations of transverse period and initial harmonic spectrum, test whether nodal peaks remain autonomous after exterior waves depart, and probe beyond 12 cycles for possible reverse pumping or asymmetric-bend shifts. |
| `O289-3` | `289` | `open` | `packet_289/OPEN.md` | Separate the true dispersive radiation share from organized splitting layers in direct nonlinear exterior flux diagnostics by measuring exterior wave spectra and propagation speeds across nested windows without extrapolating affine splitting to general mixtures. |
| `O289-4` | `289` | `open` | `packet_289/OPEN.md` | Perform direct 3+1D PDE evolutions with two active transverse directions beyond the early $`T^4`$ law and slow-bend limit, with open transverse boundaries rather than periodic $`Y`$, and at positive $`\alpha > 0`$ with an independent flat control. |

---
