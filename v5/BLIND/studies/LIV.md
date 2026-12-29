# Study LIV

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. Local notation, section and equation numbers belong to this study. Verify the action and the exterior in each argument. The common starting point is [A–C](../base/CORE.md). References to original tables and computations describe the source edition. A missing line is marked below.

## 1. Action, Field Kinematics, and Verification Architecture

All static, variational, and dynamical results in this monograph refer strictly to the unmodified, potential-free determinantal $`S^2`$ sigma-model action on four-dimensional Minkowski spacetime $`\mathbb{R}^{1,3}`$ (signature $`-+++`$, $`c = 1`$) and flat oriented periodic 3-tori $`T^3`$ in the quiet vacuum $`a = 0, b = 1`$,

```math
\mathcal{L}_\alpha(N, \partial N) = -\bigl[F_\alpha(D) - F_\alpha(1)\bigr], \qquad F_\alpha(D) = \frac{\sqrt{D} + \alpha D}{1 + 2\alpha}, \qquad N(t, x) \in S^2 \subset \mathbb{R}^3,
```

with parameter $`\alpha \ge 0`$ (exact static thresholds in Sections 2–3 fix $`\alpha > 0`$; dynamical stress balance, coplanarity, and shooting analyses in Sections 4–5 cover $`\alpha \ge 0`$, including the pure root $`\alpha = 0`$). Writing $`B_i = \partial_i N`$ ($`i = 1, 2, 3`$), $`u = \partial_t N`$, pullback area 2-form $`F_{ij} = N\cdot(B_i \times B_j)`$, normalized area 2-form $`f = F/(4\pi)`$, $`S = \sum_i \lvert B_i\rvert^2`$, $`C_2 = \sum_{i < j} F_{ij}^2`$, and $`2\times 2`$ tangent-plane operators $`C = I + B B^{\mathsf{T}}`$ ($`A = \det C = 1 + S + C_2`$) and $`M = C - u u^{\mathsf{T}}`$, the Lorentzian determinantal invariant, canonical momentum, spatial flux, energy density, momentum density, internal charge density, and stress tensor on the smooth admissibility branch $`D > 0`$ are

```math
D = \det M = A - u^{\mathsf{T}}\mathrm{adj}(C)\,u, \qquad c(D) = 2 F'_\alpha(D) = \frac{D^{-1/2} + 2\alpha}{1 + 2\alpha}, \qquad \Pi = c(D)\,\mathrm{adj}(C)\,u, \qquad J_i = c(D)\,\mathrm{adj}(M)\,B_i,
```

```math
\partial_t \Pi - \partial_i J_i = -N\Bigl(\Pi\cdot u - \sum_i J_i\cdot B_i\Bigr), \qquad e = \Pi\cdot u - \mathcal{L}_\alpha, \qquad p_i = -\Pi\cdot B_i, \qquad q = N \times \Pi, \qquad T_{ij} = \mathcal{L}_\alpha\delta_{ij} + B_i\cdot J_j.
```

In the static sector ($`u = 0`$), $`D = 1 + S + C_2`$ and the total work functional is $`W = (1 + 2\alpha)^{-1}\int[\sqrt{1 + S + C_2} - 1 + \alpha(S + C_2)]`$. Throughout Sections 2–5, all primary fluxes $`c_k = \int_{T^2_k} f`$ vanish ($`c = 0`$), so the exact Hopf invariant is $`H = \int_{T^3} A_0 \wedge f \in \mathbb{Z}`$ for any periodic 1-form $`dA_0 = f`$ (normalized by $`(4\pi)^2`$ with no extra prefactor). We denote the characteristic positive $`\alpha`$ energy unit by

```math
\kappa = \frac{4\pi^3\alpha}{1 + 2\alpha}.
```

Throughout this monograph:
- **Tier I (Continuum Theorems):** Analytical theorems, geometric bounds, and algebraic obstructions derived strictly from the unmodified action with explicit hypotheses, synchronized verbatim with the sealed `RESULT.md`, `OPEN.md`, and `REJECTED.md` boundaries of Packages 194–197.
- **Tier II (Verified Certificates, Tables 1–8):** Every numeric token in every row and column of Tables 1–8 is sign-sensitively bound by `verify_paper_liv.py` directly against primary JSON files inside `PAPER_LIV_PRIMARY_INPUTS.zip`, with strict outward-only rounding (`floor` on lower bounds, `ceil` on upper bounds) for certified bounds and brackets.
- **Tier III (Exclusions & `OPEN` Ledger, Section 6 & Table 9):** Every rejected discretization artifact, invalidated symmetry or stationarity claim, and open continuum or dynamical problem across Packages 194–197 is documented explicitly with verified `packet_194..197/` archive provenance.

---

<a id="p194"></a>
## 2. Sharp Degenerating-Lattice Hopf Thresholds, Transverse-Escape Analysis, and Discretization Audits (Package 194)

### Tier I — Exact Continuum Results

**Theorem 2.1 (Exact $`F_{yz} = 0`$ Triangular and Square Infima, Optimal Cross-Section Metric, and Compactly Supported $`\mathbb{R}^3`$ Lower Bound).**
*Fix $`\alpha > 0`$ and $`a = 0`$, and consider smooth static maps $`N : T^3 \to S^2`$ with zero primary fluxes ($`c = 0`$) and Hopf invariant $`H \in \mathbb{Z}\setminus\{0\}`$. Write $`x \in [0, l]`$ for the physical normal coordinate to a transverse 2-torus of unit coordinates $`(y, z) \in T^2`$ with area $`\varepsilon^2 > 0`$ and inverse metric $`G/\varepsilon^2`$ ($`\det G = 1`$, allowing an arbitrary transverse shift at the glued ends $`x = 0, l`$ for an oblique third lattice vector), and set $`h = (f_{xy}, f_{xz})`$, $`g = f_{yz}`$, and $`p(x) = (\bar A_y, \bar A_z)`$ ($`p' = \bar h`$, zero-transverse-harmonic loop area $`H_0 = \oint(p_z dp_y - p_y dp_z)`$).*
1. *(Reduced metric decomposition and exact $`g \equiv 0`$ bounds.) Choose a positive-orientation $`SL(2,\mathbb{Z})`$ basis of the transverse frequency lattice so that $`0 \le G_{12} \le \min(G_{11}, G_{22})/2`$, writing $`v^{\mathsf{T}} G v = A v_y^2 + B v_z^2 + C_0(v_y + v_z)^2`$ with $`A, B \ge C_0 \ge 0`$ and $`A B + B C_0 + C_0 A = 1`$ (here $`C_0`$ denotes the reduced metric weight, distinct from $`C_2`$). Choosing the constant part of $`A_0`$ so periods modulo $`1`$ match loop-enclosure sphere fractions, the Fourier-mode variance of a constant-phase-rate $`S^3`$ lift and Cauchy–Schwarz give, for each primitive axis $`b \in \{(1, 0), (0, 1), (1, 1)\}`$ at $`g \equiv 0`$,*

```math
\int_{T^2}\lvert\partial_b N\rvert^2 \ge 16\pi^2 V(p\cdot b), \qquad \int_{T^2}(b\cdot h)^2 \ge (b\cdot p')^2, \qquad V(t) = \{t\}(1 - \{t\}),
```

   *where each full integer projection transition costs at least $`32\pi^2\int_0^1 \sqrt{V(u)}\,du = 4\pi^3`$ (giving $`\kappa`$ per unit weight). At $`g \equiv 0`$, $`H = H_0`$ and $`p`$ traverses straight segments between $`\mathbb{Z}^2`$ nodes; for $`H \neq 0`$ each of the three primitive axes requires at least one forward and one backward unit transition, yielding*

```math
W \ge 2\kappa(A + B + C_0) \ge 2\sqrt{3}\,\kappa = \frac{8\sqrt{3}\,\pi^3\alpha}{1 + 2\alpha}, \qquad G_* = \frac{1}{\sqrt{3}}\begin{pmatrix}2 & 1\\ 1 & 2\end{pmatrix}\text{ at equality } A = B = C_0 = \frac{1}{\sqrt{3}}
```

   *(up to $`SL(2,\mathbb{Z})`$ equivalence; on the fixed square metric $`G = I`$, $`A = B = 1, C_0 = 0`$ gives $`W \ge 4\kappa`$). For $`\lvert H\rvert = 2`$, unit total variations $`n_i = 1`$ along all three axes confine vertices to at most three lattice points ($`\lvert H\rvert \le 1`$), so at least one $`n_i \ge 2`$; the identity*

```math
(A + B + 2C_0)^2 - 4(AB + AC_0 + BC_0) = (A - B)^2 + 4C_0^2 \ge 0
```

   *proves $`W \ge 4\kappa = 16\pi^3\alpha/(1 + 2\alpha)`$ even under free cross-section shape (optimal on the square $`G = I`$). Explicit smooth flat-ended passages $`(1, 0), (0, -1), (-1, 1), (0, 0)`$ (for $`H = +1`$, fourth meridional return costing $`O(\varepsilon^2)`$ at fixed length and active strips adding $`O(\varepsilon)`$ with piecewise-linear slope $`4\sqrt{2}\pi\sum\lvert m\rvert_G/(1 + 2\alpha)`$) and $`(1, 0), (0, -1), (-1, 0), (0, 1)`$ (for $`H = +2`$) prove sharpness as $`\varepsilon \downarrow 0`$ followed by ramp width $`\delta \downarrow 0`$. Neither infimum is attained at any $`\varepsilon > 0`$ in the $`g \equiv 0`$ class, since for $`D = d + c_1/\varepsilon^2`$ ($`d \ge 1, c_1 > 0`$), $`(2\varepsilon^2 d + c_1)^2 - 4\varepsilon^2(\varepsilon^2 d + c_1) \ge c_1^2 > 0`$ makes $`\partial_\varepsilon[\varepsilon^2(\sqrt{D} - 1)] > 0`$ on every nontrivial jet and the $`\alpha`$-term is non-decreasing in $`\varepsilon`$.*
2. *(Isolated-support lower bound on $`\mathbb{R}^3`$.) For any smooth map on $`\mathbb{R}^3`$ constant outside a ball (or an isolated-support map on $`T^3`$ extended constantly to $`\mathbb{R}^3`$), setting $`B_0 = *F`$ with divergence-free potential $`\nabla\cdot a_0 = 0`$ ($`\|\nabla a_0\|_2 = \|B_0\|_2`$), Euclidean isoperimetry $`\|u\|_{3/2} \le (36\pi)^{-1/3}\|\nabla u\|_1`$ applied to $`\lvert a_0\rvert^4`$ gives $`\|a_0\|_6 \le S_0\|B_0\|_2`$ with $`S_0 = 4(36\pi)^{-1/3}`$, hence $`16\pi^2\lvert H\rvert \le S_0(\|B_0\|_1\|B_0\|_2^2)^{2/3}`$ and (using $`\sqrt{D} - 1 \ge \sqrt{C_2}`$)*

```math
W \ge \frac{2\sqrt{\alpha}}{1 + 2\alpha}\left(\frac{16\pi^2\lvert H\rvert}{S_0}\right)^{3/4}.
```

   *At $`\alpha = 0.04, \lvert H\rvert = 1`$, this bound equals `19.022567` (strictly exceeding $`2\sqrt{3}\,\kappa \approx 15.912429`$), applying until support wraps all torus cycles.*

**Theorem 2.2 (Transverse-Escape Thin-Limit Theorem for Arbitrary $`F_{yz} \neq 0`$ and Unbounded Length).**
*Let $`\{N_k\}`$ be any sequence of smooth static maps ($`a = 0`$) at fixed $`\alpha > 0`$ with zero primary fluxes ($`c = 0`$) and fixed $`H \neq 0`$ on flat 3-tori whose two shortest independent transverse periods both tend to zero ($`\varepsilon\sqrt{\lambda_{\max}(G)} \to 0`$), with no restriction on $`F_{yz}`$, longitudinal length $`l > 0`$, oblique end shift, or field symmetries:*
1. *(Compactness of reduced cross-section shape.) Transverse divergence-free gauge in metric $`G`$ yields the unconditional loop-capture bound*

```math
\lvert H - H_0\rvert \le \frac{\varepsilon\sqrt{\lambda_{\max}(G)}\,(1 + 2\alpha) W}{32\pi^3\alpha} \to 0 \qquad \bigl(\text{whenever }\varepsilon\sqrt{\lambda_{\max}(G)}\,W \to 0\bigr),
```

   *in particular along any bounded-work sequence ($`W \le C`$) with $`\varepsilon\sqrt{\lambda_{\max}(G)} \to 0`$. Writing the reduced diagonal entries as $`G_{zz} = M \ge m = G_{yy}`$ (after relabeling coordinates if needed, $`1 \le m M \le 4/3`$), $`u = \mathrm{dist}(p_z, \mathbb{Z})`$ obeys $`\|u\|_2^2 \le C(\|u\|_\infty/M + \varepsilon\|u\|_2)`$, so if $`M \to \infty`$ then $`\|u\|_2 = O(M^{-1/2})`$ and either $`l = O(1/M)`$ or $`\sup u \to 0`$, both forcing $`H_0 \to 0`$, contradicting $`H \neq 0`$. Thus reduced $`G`$ remains in a compact subset of $`SL(2,\mathbb{R})`$ along bounded-work subsequences.*
2. *(Pole-potential transport and exact thin-limit lower bounds.) Passing to a bounded-work subsequence ($`W \le C`$; otherwise $`\liminf W = +\infty`$ trivially), reparameterizing $`x`$ by normalized total density plus $`1/l`$ extracts a uniformly continuous limit loop $`P`$ preserving oriented area $`H`$. For each pole $`q \in S^2`$ outside a slice image, the rotation-covariant single-pole area potential $`(1 - \cos\theta)\,d\varphi/(4\pi)`$ has slice-averaged pullback $`U(q) = p + z_q`$ ($`z_q \in \mathbb{Z}^2`$, $`\int U\,dq = 0`$, uniformly bounded in $`L^{3/2}(dq)`$), obeying pairwise almost-collinearity $`\lvert\det(p + z_1, p + z_2)\rvert \le C(c_{\mathrm{lab}}, E_y + E_z)(\gamma + \|g(x, \cdot)\|_2)`$ whenever two distinct integer labels $`z_1, z_2`$ each have sphere measure at least $`c_{\mathrm{lab}} > 0`$ ($`\gamma(x) = \int\lvert g\rvert\,dy\,dz`$) and the multiplicity-aware cylinder transport estimate*

```math
\int_{S^2}\bigl\lvert U(x_2, q) - U(x_1, q)\bigr\rvert\,dq \le 2\int_{[x_1, x_2]\times T^2}\bigl(\lvert h_y\rvert + \lvert h_z\rvert\bigr).
```

   *Passing to continuous Wasserstein-1 limits of the $`U`$-laws on a countable dense set of good slices proves that every non-constant component of $`P`$ away from $`\mathbb{Z}^2`$ lies on a single straight line through two lattice nodes, recovering without assuming smooth field limits:*

```math
\liminf W \ge 2\sqrt{3}\,\kappa = \frac{8\sqrt{3}\,\pi^3\alpha}{1 + 2\alpha}\quad(H \neq 0), \qquad \liminf W \ge 4\kappa = \frac{16\pi^3\alpha}{1 + 2\alpha}\quad(\lvert H\rvert = 2).
```

3. *(Limit rigidity at $`\lvert H\rvert = 1`$.) Whenever $`\lvert H\rvert = 1`$ and $`W \to 2\sqrt{3}\,\kappa`$, all three reduced weights converge to $`1/\sqrt{3}`$ ($`G \to G_*`$) and the limit polygon is a single unit integer triangle up to translation and reduced basis choice (this does not fix meridian length, constant-pole insertions, uniform arrow convergence, or finite-thickness stability, and does not exclude a strictly lower work with vanishing gap at positive thickness).*

**Theorem 2.3 (One-Short-Period and Three-Short-Period Elimination — Sharp Systole Threshold).**
*On flat 3-tori at $`a = 0`$, fixed $`\alpha > 0`$, zero primary fluxes, and bounded total work $`W \le C`$, let $`\mathrm{sys} = \delta`$ denote the length of the shortest nonzero lattice vector:*
1. *(One short period forces $`H = 0`$.) If $`\delta \downarrow 0`$ while the second successive minimum of the lattice remains uniformly bounded away from zero, then covering the projected 2-torus by bounded-multiplicity fixed-radius disks and combining the loop variance bound $`\int(\lvert\nabla p\rvert^2 + \mathrm{dist}(p, \mathbb{Z})) \le C\delta`$, Poincaré's inequality, $`W^{1,2} \hookrightarrow L^4`$, and $`L^1\text{–}L^4`$ interpolation gives $`\int\lvert p - k\rvert^2 \le C\delta^{4/3}`$ for a single integer $`k`$ and hence*

```math
\lvert H\rvert \le C\bigl(\delta^{1/6} + \delta\bigr),
```

   *forcing $`H = 0`$ for all sufficiently small $`\delta > 0`$ by integrality.*
2. *(Three short periods excluded and sharp systole infimum.) If the third successive minimum also tends to zero, then $`l \to 0`$ forces $`\lvert H_0\rvert \le 2 l\|p'_y\|_2\|p'_z\|_2 \to 0`$ in a reduced basis, again contradicting $`H \neq 0`$. Combining with Theorem 2.2 proves that over **all** sequences of smooth maps on arbitrary flat 3-tori with $`\mathrm{sys} \to 0`$ ($`a = 0, \alpha > 0, c = 0`$):*

```math
\inf_{\mathrm{sys}\to 0}\liminf W = \frac{8\sqrt{3}\,\pi^3\alpha}{1 + 2\alpha}\quad(\lvert H\rvert = 1), \qquad \inf_{\mathrm{sys}\to 0}\liminf W = \frac{16\pi^3\alpha}{1 + 2\alpha}\quad(\lvert H\rvert = 2).
```

   *Consequently, any hypothetical $`\lvert H\rvert = 1`$ competitor cheaper than $`2\sqrt{3}\,\kappa`$ by a fixed positive gap must have **every** nonzero lattice period bounded away from zero (which does not by itself establish upper diameter bounds, field compactness, or minimizer existence).*

**Theorem 2.4 (Six-Chord Spurious Area Formula and Continuous-Interpolant Homotopy Criterion).**
1. *(Spurious cross-sectional area in six-chord discretization.) On a linear-azimuth strip with integer winding components $`m_i \in \{-1, 0, 1\}`$, transverse step $`q_n = 2\pi/n`$, and $`c_0 = \cos^2 f_0 + \sin^2 f_0\cos q_n`$, the six-chord scheme (`cell`) generates azimuthal difference $`m_i M`$ and meridional sum $`m_i^2 J`$ (vanishing when $`m_i = 0`$) with $`M = 2n\sin q_n\sin f_0/(1 + c_0)`$, $`J = 2n(\cos q_n - 1)\sin f_0\cos f_0/(1 + c_0)`$, injecting an artificial squared transverse area*

```math
M^2 J^2 \bigl(m^{\mathsf{T}} G m\bigr)\sum_i G_{ii} m_i^2 / \varepsilon^4
```

   *and an $`O(\alpha/(n^2\varepsilon^2))`$ cost blowup even when exact $`F_{yz} \equiv 0`$, invalidating apparent finite-thickness halts in `cell`.*
2. *(Sufficient continuous-sector homotopy test.) For the continuous Fourier-transverse / linear-longitudinal normalized interpolant (`test`, `degree`), if $`\max_j(\max(E_j, E_{j+1}) + \Delta\theta_j) < 1`$ (where $`E_j`$ bounds the Fourier discrepancy from the multi-harmonic reference slice and $`\Delta\theta_j`$ bounds the meridional angle jump), straight-line homotopy to the reference avoids zero, guaranteeing exact $`H`$ and $`c = 0`$ (evaluated in FP64 without interval arithmetic).*

### Tier II — Primary-Verified Data Tables (Package 194)

#### Table 1. Package 194: Smooth Flat-Ended Limit (`exact`), Six-Chord Spurious-Area Audit (`lock`), and Compact / Six-Chord Controls (`cell`, $`\alpha = 0.04`$)

| Benchmark / Case | Parameters | Primary Metric A | Primary Metric B | Control / Status |
|---|---|---|---|---|
| Exact limits (`TRIANGLE`, $`\alpha = 0.04`$) | $`\kappa = 4.5935225`$ | $`2\sqrt{3}\,\kappa = 15.912429`$, $`4\kappa = 18.374090`$ | isolated $`\mathbb{R}^3`$: $`W > 19.02256`$ (`19.022567`) | $`2\sqrt{3}\,\kappa < 4\kappa < W_{\mathrm{iso}}`$ |
| Smooth paths (`exact.json`, $`m = 65536`$) | $`\delta = 0.25, 0.04, 0.004`$; $`\varepsilon = \delta^2`$ | $`g`$: `19.201982` / `15.997286` / `15.913277` | $`s`$: `21.859631` / `18.463963` / `18.374989`; $`h`$: `22.446550` / `18.479376` / `18.375143` | meridian return: `5.0937e-03` / `3.3753e-06` / `3.3817e-10` |
| Spurious area (`lock.json`, $`n = 17`$) | $`\varepsilon = 0.001`$, starts $`g, s, h`$ | six-chord: `2096736.6` / `2358827.2` / `1572563.7` | mixed: `15.977306` / `18.443933` / `18.453569` | max $`F_{yz}`$: `3.550e-08` / `3.579e-08` / `1.912e-08` |
| Spurious area (`lock.json`, $`n = 49`$) | $`\varepsilon = 0.001`$, starts $`g, s, h`$ | six-chord: `249015.3` / `280142.0` / `186769.55` | mixed: `15.967013` / `18.432045` / `18.441685` | max $`F_{yz}`$: `1.936e-07` / `1.936e-07` / `1.233e-07` |
| Compact $`H = 1`$ torus (`cellc40-0 / c48-0`) | $`n = 40 / 48`$, free basis | $`W_{\mathrm{free}}`$: `65.393317` / `64.965844` ($`W_0`$: `79.3162` / `78.1814`) | $`W_4`$: `63.617513` / `63.446193`; $`H_h`$: `0.991456` / `0.992124` | $`\varepsilon`$: `2.579000` / `2.940926`; $`R`$: `1.003` / `8.891` (non-stationary) |
| Six-chord halt (`cellg24-1 / h24-1`) | $`n = 24`$, $`\varepsilon_0 = 0.1`$, $`g / h`$ | $`W_{\mathrm{free}}`$: `26.911101` / `30.410186` ($`W_4`$: `24.737734` / `28.734396`) | $`\varepsilon`$: `0.034173` / `0.024623`; $`l`$: `45.4799` / `46.9642` | $`H_h`$: `0.999911` / `1.999632`; $`R > 2.6\times 10^{6}`$ (artifact) |

#### Table 2. Package 194: Free-Basis `mix` Descent, Continuous-Interpolant `test` / `restore` Audits, and Homotopy Certification (`degree`, $`\alpha = 0.04`$)

| Benchmark / Case | Parameters | Primary Metric A | Primary Metric B | Control / Status |
|---|---|---|---|---|
| Oblique start (`mixg17-1 / g25-1`) | $`n = 17 / 25`$, $`\varepsilon_0 = 0.1`$ | $`W_{\mathrm{mix}}`$: `15.939891` / `15.931943`; `test 3n`: `15.929638` / `15.926329` | $`G_{12}`$: `0.576995` / `0.577230`; $`\varepsilon`$: `0.0002013` / `0.0002007` | hom bnd: `0.714821` / `0.686137`; core: `21` / `30` (edge `3` / `5`) |
| Oblique fine (`mixg33-1 / g41-1`) | $`n = 33 / 41`$, $`\varepsilon_0 = 0.1`$ | $`W_{\mathrm{mix}}`$: `15.929032` / `15.927841`; `test 3n`: `15.924977` / `15.925214` | $`G_{12}`$: `0.577369` / `0.577325`; $`\varepsilon`$: `0.0002065` / `0.0002142`; $`l`$: `16.3640` / `16.2177` | hom bnd: `0.682986` / `0.664762`; core `40` / `50`, edge `7` / `8` |
| Square-to-oblique (`mixs33-1`) | $`n = 33`$, $`\varepsilon_0 = 0.1`$, $`H = 1`$ | $`W_{\mathrm{mix}} = 15.933573`$, `test 3n`: `15.929225` | $`G_{12} = 0.577508`$, $`\varepsilon = 0.0002749`$, $`l = 16.7097`$ | hom bnd `0.754155`, core `40`, edge `8`, $`\alpha F_{yz}^2 = 0.000670`$ |
| Square control (`mixh33-1`) | $`n = 33`$, $`\varepsilon_0 = 0.1`$, $`H = 2`$ | $`W_{\mathrm{mix}} = 18.387701`$, `test 3n`: `18.380265` | $`G_{12} = -0.000019`$, $`\varepsilon = 0.0000797`$, $`l = 20.0753`$ | hom bnd `0.833972`, core `34`, edge `16`, $`\alpha F_{yz}^2 = 0.000204`$ |
| Wide-start artifact (`mixg25-10`) | $`n = 25`$, $`\varepsilon_0 = 1.0`$, $`H = 1`$ | $`W_{\mathrm{mix}} = 16.052430`$, `test n/3n`: `16.135459` / `19.525203` | $`\alpha F_{yz}^2 = 3.480757`$, $`dW/d\ln\lambda = -6.862230`$ | hom bnd `1.727698` ($`> 1`$, failed), edge `0`, $`\varepsilon = 0.0018928`$ |
| Interpolant descent (`restoreg17/25-1, 25-10`) | block `0 -> 2`, `2n` opt / `3n` check | `g17-1 / g25-1` `3n`: `15.926130` / `15.924748` (`rawmin`: `0.998152` / `0.999146`) | `g25-10` `3n`: `19.525203` $`\to`$ `16.201908` ($`\varepsilon = 0.0040548`$) | $`R > 3.8\times 10^{8}`$ on all 3 (non-stationary) |

---

<a id="p195"></a>
## 3. Even $`H`$ Isoperimetry, Period-Exchange Barriers, and Meridian-Eliminating Counter-Rotation (Package 195)

### Tier I — Exact Continuum Results

**Theorem 3.1 (Algebraic-Area Isoperimetry, Exact Degenerate Infimum $`\kappa\sqrt{8\lvert H\rvert}`$ for All Nonzero Even $`H`$, and Doubled-Cell Metric Ratios).**
*Fix $`\alpha > 0, a = 0`$, zero primary fluxes ($`c = 0`$), and nonzero Hopf integer $`H \in \mathbb{Z}\setminus\{0\}`$:*
1. *(Weighted perimeter isoperimetry.) For any reduced metric weights $`A, B, C_0 \ge 0`$ with $`q(A, B, C_0) = AB + BC_0 + C_0 A = 1`$, the limiting polygon perimeter $`P = \oint(A\lvert dy\rvert + B\lvert dz\rvert + C_0\lvert dy + dz\rvert)`$ obeys $`\liminf W \ge \kappa P`$ on every degenerating sequence ($`\mathrm{sys} \to 0`$) and $`W \ge \kappa P`$ in the exact $`g \equiv 0`$ class. For any simple cycle of coordinate spans $`X, Y, Z`$ ($`\lvert X - Y\rvert \le Z \le X + Y`$), the enclosed area is at most $`XY - (X + Y - Z)^2/4 = q(u, v, w)`$ with $`u = (Y + Z - X)/2, v = (X + Z - Y)/2, w = (X + Y - Z)/2 \ge 0`$. Since $`2q(x) = (\sum x_i)^2 - \lvert x\rvert^2`$, reverse Cauchy–Schwarz yields $`AX + BY + C_0 Z \ge 2\sqrt{q(A, B, C_0)q(u, v, w)}`$ and hence $`P^2 \ge 16\,\mathrm{Area}`$; decomposing self-intersecting polygons into simple cycles proves*

```math
P \ge \sqrt{8\lvert H\rvert}, \qquad \liminf_{\mathrm{sys}\to 0} W \ge \kappa\sqrt{8\lvert H\rvert}.
```

2. *(Exact attainment for every nonzero even $`H`$.) For every nonzero even $`H = \pm 2 a_1 a_2`$ ($`a_1, a_2 \in \mathbb{Z}_{>0}`$), traversing $`a_1`$ steps along $`(1, 0)`$, $`a_2`$ steps along $`(0, -1)`$, and returning on $`G = \mathrm{diag}(\sqrt{a_2/a_1}, \sqrt{a_1/a_2})`$ attains $`4\sqrt{a_1 a_2}\,\kappa = \kappa\sqrt{8\lvert H\rvert}`$ in the thin limit (giving total degenerate infima $`4\kappa, 4\sqrt{2}\,\kappa, 8\kappa`$ and per-unit costs $`2\kappa, \sqrt{2}\,\kappa, \kappa`$ for $`\lvert H\rvert = 2, 4, 8`$; at fixed $`H`$, this does not interchange limits with a fixed-density continuum limit).*
3. *(Doubled-cell comparison at $`H = +2`$.) Setting the three integer step vectors $`e_u = (1, 0), e_v = (0, -1), e_w = (-1, 1)`$, on the one-parameter metric $`G(r) = \frac{1}{\sqrt{1 - r^2}}\bigl(\begin{smallmatrix}1 & r\\ r & 1\end{smallmatrix}\bigr)`$ ($`r \in (-1, 1)`$), two identical triangular repeats $`(e_u, e_v, e_w, 0)^2`$ have thin-limit work $`(8 - 4r)\kappa/\sqrt{1 - r^2}`$, whereas the merged square $`(e_u, e_v, -e_u, -e_v)`$ has $`4\kappa/\sqrt{1 - r^2}`$: on the shared oblique metric $`G_*`$ ($`r = 1/2`$), $`8\kappa/\sqrt{3}`$ vs. $`4\sqrt{3}\,\kappa`$ (exact ratio `2/3`); on the shared square metric ($`r = 0`$), $`4\kappa`$ vs. $`8\kappa`$ (ratio `1/2`); under independent metric choice, $`4\kappa`$ vs. $`4\sqrt{3}\,\kappa`$.*

**Theorem 3.2 (Prepared Zero-Barrier Merger Path vs. Identical-Copy Invariants $`T_b`$, Corner-Rounding Obstruction, and Positive Free-Metric Asymptotic Barrier).**
*Consider marked flat 3-tori (tracking the two transverse generators continuously along $`C^1`$ field-and-metric paths) at fixed $`\alpha > 0, a = 0, c = 0, H = +2`$:*
1. *(Prepared neighbors — exact zero-barrier path at fixed metric.) For the prepared neighbor sequence $`(e_u, e_v, e_w, 0, -e_w, 0, -e_u, -e_v)`$ (same $`H = +2, c = 0`$, opposite shared edge $`e_w`$, ramp width $`0 < \delta < \pi`$, polar gap $`h > 0`$), rotating the fifth strip around $`e_1`$ by $`\pi t`$ monotonically eliminates both meridians while preserving $`g \equiv 0`$, shifting the opposite $`e_w`$-strips together leaves the polar gap $`h > 0`$, and smoothing $`\lvert X\rvert`$ by $`\sigma_d`$ ($`0 < d < h/2`$) retracts both $`e_w`$-strips smoothly to the square $`(e_u, e_v, -e_u, -e_v)`$ (`cap`) with smoothing excess bounded by $`2d^2(L_\theta + L_v \sup\lvert F''\rvert)`$ ($`\sup\lvert F''\rvert \le 8/\delta`$, where $`L_\theta = \sqrt{2}\varepsilon q + 2\alpha q^2`$ and $`L_v = \varepsilon^2\sqrt{1 + q^2/\varepsilon^2} + 2\alpha(\varepsilon^2 + q^2)`$ bound $`\lvert\partial_\theta E\rvert, \lvert\partial_v E\rvert`$ for $`\lvert v\rvert \le 1`$, $`q = 2\pi\lvert e_w\rvert_G`$). For any fixed $`\varepsilon > 0, \alpha > 0, G`$, $`0 < \delta < \pi`$, and $`h > 0`$, choosing $`d > 0`$ sufficiently small makes this excess strictly smaller than the meridian saving $`2(\pi - \delta)\varepsilon^2(\sqrt{2} - 1 + \alpha)/(1 + 2\alpha)`$, so the exact path maximum equals the starting work $`W_{\mathrm{start}}`$ already at fixed shared metric $`G`$.*
2. *(Identical copies — explicit $`g \neq 0`$ merger path and upper bounds.) Parameterizing via an auxiliary $`SU(2)`$ lift $`Z_1 = \cos(\theta/2)e^{iU}, Z_2 = \sin(\theta/2)e^{iV}`$, rotating the imaginary parts of the second copy conjugates its steps to $`(-e_u, -e_v, -e_w, 0)`$ through $`g \neq 0`$, and the smooth $`SU(2)`$ transport $`Q(f(t) + r)Q(r)^{-1}`$ cycles to $`(-e_w, 0, -e_u, -e_v)`$, joining the prepared path while preserving $`H = +2`$ and $`c = 0`$ (no separate half-cell conservation law). Compressing active length by $`k = \varepsilon \le 1`$ at fixed $`G, \varepsilon`$ reduces the peak upper bound from $`O(1/\varepsilon^2)`$ to $`O(1/\varepsilon)`$, while temporarily expanding $`\varepsilon`$ to $`O(1)`$ under free periods gives an $`O(1)`$ peak bound as $`\varepsilon_0 \downarrow 0`$.*
3. *(Transition-order invariants $`T_b`$, uniform-thin divergence, corner-rounding lemma, and free-metric asymptotic barrier.) For $`b \in \{(1, 0), (0, 1), (1, 1)\}`$, define the origin-independent continuous functionals*

```math
T_b(p) = \frac{1}{\lvert b\rvert^2}\left\lvert\oint e^{2\pi i\,b\cdot p}\,(b_z dp_y - b_y dp_z)\right\rvert.
```

   *At exact $`g \equiv 0`$, $`T_b`$ is integer-valued and path-constant: $`(2, 2, 2)`$ on two identical triangles vs. $`(0, 0, 0)`$ on the prepared pair and square, unconditionally excluding any $`g \equiv 0`$ path between them even under free periods. Along any family of paths with uniformly vanishing thickness $`\varepsilon \to 0`$ and compact $`G`$, $`\max W \to \infty`$ (an intermediate slice hits $`T_b = 1/2`$). Using the transverse Poincaré variance bound $`E_b \ge 16\pi^2 V(t_b) - 4\|g\|_2^2`$ and $`(1 + 2\alpha)W \ge \alpha\int\mathcal{U}\,dx + 4\pi\varepsilon\int\lvert p'\rvert_G\,dx`$ with $`\mathcal{U} = \sum_b c_b E_b + 16\pi^2\int(h^{\mathsf{T}} G h + g^2/\varepsilon^2)`$, dyadic multi-scale blowup on $`R \in [2d, R_0]`$ around the maximal vertex miss $`d \ge c_1\varepsilon^{2/3}`$ with pole-potential transport $`R^{-1}\lvert\int[\Phi(U_q(x)) - \Phi(U_q(x'))]\,dq\rvert \le C\,\mathrm{Lip}(\Phi)\sqrt{\lvert\Delta x_{\mathrm{scaled}}\rvert}`$ proves the **Corner-Rounding Lemma**: no sequence with $`\varepsilon \to 0, G \to G_*, T_b \to 2`$ can satisfy $`W \le 4\sqrt{3}\,\kappa + o(\varepsilon)`$. Consequently, for any family of optimal thin identical-copy starts ($`\varepsilon_0 \to 0, G \to G_*, T_b \to 2, W_{\mathrm{start}} \to 4\sqrt{3}\,\kappa`$), every continuous marked-torus path (allowing arbitrary free 6-component metric evolution and arbitrary $`g \neq 0`$) to any map with $`T_b = 0`$ — or even to any thickness bounded away from zero — satisfies*

```math
\liminf\bigl(\max_{\mathrm{path}} W - W_{\mathrm{start}}\bigr) > 0.
```

   *(Neither an explicit lower-bound constant nor the sign of the barrier for an isolated finite start such as $`\varepsilon = 0.1`$ follows from this asymptotic theorem.)*

**Theorem 3.3 (Odd Density Transfer, Gap-Free Speed Redistribution, and Meridian-Eliminating Internal Counter-Rotation).**
*On the doubled 8-strip identical repeat ($`a = 0, \alpha > 0, c = 0, H = +2`$):*
1. *(Frozen vs. gap-shift vs. gap-free optimal compliance.) Stretching the two halves by $`1 \pm \lambda`$ at fixed total length yields strictly positive frozen curvature $`K_f = 2\sum_{\text{1 copy}}\int v^2 E_{vv}\,dx > 0`$ ($`E_{vv} = \varepsilon^2[\sqrt{A_\perp}/(1 + v^2)^{3/2} + 2\alpha A_\perp]/(1 + 2\alpha)`$, $`A_\perp = 1 + q^2\sin^2 s/\varepsilon^2`$), whereas shifting strip centers while preserving physical strip widths gives identically zero excess for $`\lvert\lambda\rvert \le h/L`$. Eliminating empty gaps by optimizing all four monotone passage speeds at fixed half-length $`T = 4L`$ gives a unique multiplier $`p > 0`$ via $`(1 + 2\alpha)p = 1 - \sqrt{A_\perp}/\sqrt{1 + v^2} + \alpha(1 - A_\perp + A_\perp v^2)`$, $`\sum\int ds/v = T`$, with relaxed curvature*

```math
K_{\mathrm{rel}} = \frac{2 T^2}{\sum\int ds / (v^3 E_{vv})}, \qquad 0 < K_{\mathrm{rel}} \le K_f, \qquad K_{\mathrm{rel}} = O(\varepsilon^2)\quad(\varepsilon \downarrow 0)
```

   *(while $`K_f`$ approaches a positive limit as $`\varepsilon \downarrow 0`$).*
2. *(Meridian-eliminating internal counter-rotation and coupled sign reversal.) Rotating the active triples $`j = \pm 1`$ by $`j t`$ around $`e_1`$ and setting $`N_j(s) = R_x(jt(1 - 2s/\pi))(\sin s\cos\varphi_j, \sin s\sin\varphi_j, -\cos s)`$ ($`\varphi_j = j\beta`$, $`0 \le s \le \pi`$) on the return meridians preserves every component of $`f`$ (including $`g \equiv 0, H, c = 0, T_b`$) while multiplying squared meridional speed by*

```math
M(s; t, \beta) = 1 - \frac{4t}{\pi}\sin\beta + \left(\frac{2t}{\pi}\right)^2\bigl(1 - \sin^2 s\cos^2\beta\bigr).
```

   *For small $`\beta = t`$, $`M < 1`$ everywhere, yielding a strictly negative direct second variation even at fixed thickness and period (while pure $`\beta`$ is a zero direction with nonzero mixed derivative); along $`t = (\pi/2)\sin\beta`$ ($`0 \le \beta \le \pi/2`$), $`M = \cos^2\beta(1 - \sin^2 s\sin^2\beta)`$ monotonically removes both zero-winding meridians while keeping all six active edges. Letting $`v_0 = \pi / l_{\mathrm{mer}}`$ denote the constant speed on the length-optimized return meridian, coupling $`t = \beta = \gamma\lambda`$ to the odd length transfer adds*

```math
\Delta K(\gamma) = \frac{2 \gamma^2 \pi \varepsilon^2 v_0\bigl[(1 + v_0^2)^{-1/2} + 2\alpha\bigr]}{1 + 2\alpha}\left(\frac{2}{\pi^2} - \frac{4}{\pi}\right) < 0,
```

   *and whenever $`v^2 E_{vv}`$ is non-constant across slices, the interval $`K_{\mathrm{rel}} < -\Delta K(\gamma) < K_f`$ is non-empty for every $`\alpha > 0`$, turning $`K_{\mathrm{rel}} + \Delta K(\gamma) < 0`$ while $`K_f + \Delta K(\gamma) > 0`$ (this is an internal meridian-descent channel on a non-stationary profile, not a stationary lattice modulus, and disappears once both meridians are removed).*

### Tier II — Primary-Verified Data Tables (Package 195)

#### Table 3. Package 195: Exact Even $`H`$ Limits, Prepared Zero-Barrier `cap` Path, Identical-Copy `route` / `stretch` Peaks, and Even $`H`$ Rectangles

| Benchmark / Case | Parameters | Primary Metric A | Primary Metric B | Control / Limit |
|---|---|---|---|---|
| Exact degenerate limits (`PERIMETER`) | $`\alpha = 0.04 / 0.003095`$ | $`4\sqrt{3}\,\kappa`$: `31.824857` / `2.6430835`; $`8\kappa/\sqrt{3}`$: `21.216571` / `1.7620557` | $`H = 2 / 4 / 8`$ ($`0.04`$): `18.374090` / `25.984887` / `36.748180` | $`H = 2 / 4 / 8`$ ($`0.003095`$): `1.525985` / `2.158069` / `3.051970` |
| Prepared `cap` on $`G_*`$ (`prices.json`) | $`\varepsilon = 0.1, r = 0.5, n = 8192`$, $`\alpha = 0.04 / 0.003095`$ | start: `42.301276` / `13.878815`; `cap` max: `42.275183` / `13.853079` | square end: `28.183455` / `9.235386`; merid save: `0.026093` / `0.025736` | min `cap` steps: `1933` / `1933` (zero barrier) |
| Prepared `cap` on $`G = I`$ (`prices.json`) | $`\varepsilon = 0.1, r = 0, n = 8192`$, $`\alpha = 0.04 / 0.003095`$ | start: `47.851594` / `14.960675`; `cap` max: `47.825501` / `14.934939` | square end: `24.850275` / `8.472631` | merid save: `0.026093` / `0.025736` |
| Identical `route` (`routeA17/A25, B17/B25`) | $`G_*, \varepsilon = 0.1`$, `flip` $`t = 0.5`$ | `A25`: `42.316035` $`\to`$ peak `18320.207` $`\to`$ `28.193293` (`A17` pk `18320.089`) | `B25`: `13.881004` $`\to`$ peak `1626.014` $`\to`$ `9.236842` (`B17` pk `1625.936`) | peak $`H = 1.978116`$, $`\langle\lvert g\rvert\rangle = 0.265496`$ (`25`); old `erase` `42.336386` |
| Length & width `stretch` (`stretch25.json`) | $`n = 25`$, $`(\varepsilon, k)`$ for `A25` / `B25` | $`(0.1, 0.05)`$: peak `1419.112` / `129.897` (vs. $`k = 1`$: `18320.209` / `1626.012`) | $`(0.4, 0.25)`$: `453.110` / `93.201`; $`(1.0, 0.5)`$: `312.098` / `177.532` | explicit upper-bound paths (not minimax) |
| Rectangles & 3D `cap` (`extraA25 / B25`) | $`n = 25, \varepsilon = 0.1`$, $`H = 4, 8`$ | `A25` `fine`: `35.276575` (`H=4`), `49.702874` (`H=8`, `W` `35.287064 / 49.717683`) | `B25` `fine`: `12.124350` (`H=4`), `16.947608` (`H=8`, `W` `12.124564 / 16.947885`) | 3D `cap` $`s = 7/8`$ step `3` ($`< 8`$, rejected); `cap` end `28.193293 / 9.236842` |

#### Table 4. Package 195: Odd Density Transfer (`odd`, `length`), Internal Counter-Rotation (`turn`), and Non-Stationary Free-Metric Descent (`free`, `six`)

| Benchmark / Case | Parameters | Primary Metric A | Primary Metric B | Control / Status |
|---|---|---|---|---|
| Gap-shift grid artifact (`odd.json`) | $`\lambda = 0.03`$, $`n = 17, 25, 41`$ | $`\alpha = 0.04`$ relax: `-0.602626` / `-0.533759` / `0.012879` (exact `0`) | $`\alpha = 0.003095`$ relax: `-1.191333` / `-0.576551` / `0.003591` (exact `0`) | frozen (`n = 41`): `34.557125` / `5.519644` |
| Gap-free length opt (`lengthA/B2048-5/0`) | $`n = 2048`$, $`\varepsilon = 0.1`$, $`r = 0.5 / 0`$ | $`\alpha = 0.04`$ ($`r = 0.5`$): $`K_f = 38.705180`$ $`\to`$ $`K_{\mathrm{rel}} = 0.094954`$ ($`W_1 = 20.962858`$) | $`\alpha = 0.003095`$ ($`r = 0.5`$): $`K_f = 6.548543`$ $`\to`$ $`K_{\mathrm{rel}} = 0.034952`$ ($`W_1 = 6.100459`$) | $`r = 0`$: $`K_{\mathrm{rel}} = 0.096075`$ / `0.035406`; $`l_{\mathrm{mer}} = 7.1346 / 10.3524`$ ($`r = 0.5`$) |
| Meridian counter-rotation (`turnA25 / B25`) | $`n = 25, t = 0.03`$, $`\beta/t = +1 / -1`$ | `A25`: `-0.048628` / `0.066886` (int `-0.048574` / `0.066725`) | `B25`: `-0.047322` / `0.065100` (int `-0.047262` / `0.064928`) | rejected $`\sin^2\beta`$: `-0.039310` / `0.075984` (`A25`) |
| Coupled $`t = \beta = 4\lambda`$ (`turnA25/B25`, `length*2048-5`) | $`G_*`$, $`n = 2048`$, $`\lambda = 0.01`$ | `A`: $`\Delta K = -0.436709`$, $`K_f + \Delta K = 38.268471`$, $`K_{\mathrm{rel}} + \Delta K = -0.341755`$ | `B`: $`\Delta K = -0.312626`$, $`K_f + \Delta K = 6.235917`$, $`K_{\mathrm{rel}} + \Delta K = -0.277674`$ | FD $`\lambda = 0.01`$: `-0.341513` / `-0.277511` |
| Free-metric collapse (`freeA25 / sixA25`) | $`n = 25, \alpha = 0.04`$, final block | $`W`$: `31.894477` / `31.951775`; `fine`: `31.877820` / `31.930486` | $`\varepsilon`$: `0.0004438` / `0.0003765`; $`l`$: `36.3956` / `37.6001` | $`\min T_b = 2.000000`$, $`R > 9.9\times 10^{10}`$ (rejected) |
| Free-metric collapse (`freeB25 / sixB25`) | $`n = 25, \alpha = 0.003095`$, final block | $`W`$: `2.670857` / `2.663942`; `fine`: `2.743462` / `3.003608` | $`\varepsilon`$: `0.0001886` / `0.0000881`; $`l`$: `68.5961` / `45.5234` | $`\min T_b = 2.000000`$, $`R > 2.4\times 10^{11}`$ (rejected) |

---

<a id="p196"></a>
## 4. Six-Component Stress-Balanced Counter-Motion, Constrained Descent, and Causal Impulse-Plane Obstruction (Package 196)

### Tier I — Exact Continuum Results

**Theorem 4.1 (Canonical Inversion, Exact Relative-Return Constraints, Universal Coplanarity Lower Bound $`d_{\mathrm{plane}}`$, and Metric Stress Identities).**
*Consider smooth solutions on a flat periodic 3-torus at $`a = 0, b = 1`$ for any $`\alpha \ge 0`$:*
1. *(Unique canonical inversion and positive energy.) Given $`B = (B_1, B_2, B_3)`$ and tangent momentum $`\Pi`$ with $`X = \Pi^{\mathsf{T}} C \Pi / A \ge 0`$, the equation*

```math
z^2\left[1 + \frac{X(1 + 2\alpha)^2}{(1 + 2\alpha z)^2}\right] = A
```

   *has a unique positive root $`z = \sqrt{D} \in (0, \sqrt{A}]`$, yielding $`u = C\Pi/(A c)`$, $`e = F_\alpha(D) - F_\alpha(1) + X/c \ge 0`$, and strictly positive definite velocity Hessian $`L_{uu}`$.*
2. *(Half-shift time-reversal consequence and coplanarity lower bound.) Whenever an initial slice satisfies $`S\Theta X(0) = X(0)`$ (half-shift $`S`$ equals time reversal $`\Theta`$, as on `C`), any exact relative return $`X(T) = g X(0)`$ ($`g`$ a torus translation and global target rotation) forces $`g^2 X(0) = X(0)`$, hence $`S N(T) = N(T)`$, $`S\Pi(T) = -\Pi(T)`$, and time-even spatial average $`\langle T_{ij}\rangle`$. Independently of $`S`$, for any initial slice with $`\Pi_3 \equiv 0`$, setting $`C_\Pi = \int\Pi\Pi^{\mathsf{T}}`$ and*

```math
d_{\mathrm{plane}} = \sqrt{\frac{\lambda_{\min}(C_\Pi)}{\mathrm{tr}\,C_\Pi}},
```

   *for $`\|\Pi(t)\|_2 > 0`$, every global $`O(3)`$ target isometry and volume-preserving spatial rearrangement satisfies relative $`L^2`$-error $`\|\Pi(t) - g\Pi(0)\|_2 / \|\Pi(t)\|_2 \ge d_{\mathrm{plane}}`$ (and $`\ge d_{\mathrm{plane}}\|\Pi(t)\|_2/\|\Pi(0)\|_2`$ relative to $`\|\Pi(0)\|_2`$, valid even for lattice isometries not commuting with $`S`$).*
3. *(Metric deformation and periodic-cycle stress identities.) Under spatial lattice deformation $`\Lambda = \exp(t K)`$ ($`K`$ symmetric) holding material fields $`(N, \Pi\,d^3 x)`$ fixed (preserving $`H, Q`$ and $`P = 0`$), $`\partial_t E\rvert_{t=0} = -\int T : K`$, and along any smooth family of relative periodic orbits with $`P = Q = 0`$, $`2\pi\,\delta J = T\,\delta E + T V\langle T_{ij}\rangle K_{ij}`$ ($`J = \oint\int\Pi\cdot dN/(2\pi)`$). Fixed-volume isotropy $`\langle T_{ij}\rangle = p\delta_{ij}`$ requires*

```math
\bigl\langle c\,B^{\mathsf{T}}\mathrm{adj}(M)\,B\bigr\rangle = (p - \langle\mathcal{L}_\alpha\rangle)I
```

   *with $`p > \langle\mathcal{L}_\alpha\rangle`$ for $`H \neq 0`$ (so free zero stress $`p = 0`$ forces $`\langle F_\alpha(D)\rangle > F_\alpha(1)`$), and normal-sign compressibility along $`K = I/\sqrt{3}`$ requires $`V^2 E_{VV} = (E'' - \sqrt{3}E')/3 > 0`$ (an instantaneous frozen-metric Hessian does not establish a periodic-orbit modulus).*

**Theorem 4.2 (Exact Six-Component Zero-Stress Balanced Starts $`C`$ for All $`\alpha \ge 0, \varepsilon > 0`$, Square Two-Axis Isotropy Obstruction, and Constrained Budget-Preserving Descent).**
*On the oblique transverse metric $`G_*/\varepsilon^2`$ with eight strips of length $`k L`$ ($`L = \pi + 0.24 + 0.38`$) and active wavevector modulus $`q = 2\pi/(\varepsilon\cdot 0.75^{1/4})`$, let `C` denote two identical active triples counter-rotating at $`\omega_j = \pm\omega`$ ($`0 < \omega < q`$) with stationary meridians, and `S` denote the 4-active-strip square $`(1, 0), (0, 1), (-1, 0), (0, -1)`$ with alternating signs $`+,-,+,-`$:*
1. *(Exact six-component zero-stress balance for all $`\alpha \ge 0, \varepsilon > 0`$.) For every $`\alpha \ge 0`$ and every $`\varepsilon > 0`$, there exist $`k > 0`$ and $`0 < \omega < q`$ such that `C` satisfies $`P = 0, Q = 0, H = +2, c = 0`$, and **all six volume-averaged stress components vanish simultaneously** ($`\langle T_{ij}\rangle = 0`$). (Proof: at fixed $`\omega \in [0, q)`$, $`\int T_{xx}`$ is strictly decreasing in $`k`$, positive as $`k \downarrow 0`$ and negative as $`k \to \infty`$, yielding a unique continuous root $`k(\omega)`$ with $`k(\omega) \to \infty`$ as $`\omega \uparrow q`$; along $`k(\omega)`$, the transverse trace is strictly negative at $`\omega = 0`$ and strictly positive as $`\omega \uparrow q`$, giving a root by continuity, while the three $`120^\circ`$ transverse axes make the transverse projector sum isotropic. This is an instantaneous initial-slice balance, not a periodic orbit theorem.)*
2. *(Equal-energy square `S` and pre-overlap two-axis anisotropy obstruction.) On the same torus, `S` starts at strictly lower static energy and increases strictly and unboundedly as $`\omega_S \uparrow \sqrt{1 + q^2}`$, fixing a unique $`\omega_S`$ matching $`E(C)`$ at $`P = Q = 0, H = +2`$. Because the two active axes of `S` meet at angle $`\pi/3`$, their positive-weighted projector sum cannot be scalar, unconditionally excluding even purely isotropic space-time averaged stress $`\langle T\rangle = p I`$ on `S` prior to causal strip overlap.*
3. *(Constrained descent at exact $`P = Q = 0`$ and restorable $`E`$.) Even when the frozen 6-component metric Hessian of `C` is strictly positive definite, letting $`J_1 > 0`$ denote the initial axial charge of the first active triple, applying the meridian counter-rotation $`(t, \beta = \gamma t)`$ of Theorem 3.3(2) creates net triple charge $`-2 J_1\sin t\,e_2`$, which is canceled identically by placing smooth momentum $`\Pi = J_1\tan t\,\rho\,e_1`$ inside the two northern plateaus ($`N = R_1(\pm t)e_3`$, $`\int\rho\,dV = 1`$) at $`O(t^2)`$ cost independent of $`\gamma`$. For $`\gamma`$ sufficiently large, this yields a strict energy decrease at exact $`P = Q = 0`$, fixed metric, and $`H = +2`$ (and rescaling all $`\Pi`$ by $`1 + O(t^2)`$ restores exact $`E`$).*

**Theorem 4.3 (Causal Pre-Contact Obstruction to Relative Return on $`C`$ and Active-Band Polar Acceleration Mechanism).**
1. *(Unit causal cone and strict pre-contact rank-3 obstruction on `C`.) Along any smooth $`D > 0`$ solution, linearizing by a rank-one covector-tangent perturbation $`dN \mapsto dN + \xi \otimes v`$ ($`v \in T_N S^2`$) and setting $`Z_\xi = (dN)\eta^{-1}\xi`$ and $`h_\xi = \eta^{-1}(\xi, \xi)`$, the principal symbol quadratic form $`(h_\xi - \lvert Z_\xi\rvert^2)\lvert v\rvert^2 + (1 + 2D F''_\alpha/F'_\alpha)(Z_\xi\cdot v)^2`$ has characteristic cones inside the unit Minkowski light cone ($`0 < -2D F''_\alpha/F'_\alpha \le 1`$), so the eight strips remain causally isolated for $`0 < t < t_{\mathrm{gap}} = 0.19 k`$. On each isolated meridian strip ($`f(x, t)`$, $`D = 1 + f_x^2 - f_t^2`$),*

```math
(1 + 2\alpha)T_{xx} = 1 + \frac{f_t^2 - 1}{\sqrt{D}} + \alpha(f_x^2 + f_t^2) > 0
```

   *on every nontrivial jet ($`f_t^2 < 1 \implies \sqrt{D} \ge \sqrt{1 - f_t^2}`$), so $`\frac{d}{dt}\int x p_x\,dx = \int T_{xx}\,dx > 0`$ forces $`\Pi_3 = -c f_t\sin f \not\equiv 0`$ for every $`t \in (0, t_{\mathrm{gap}})`$. Meanwhile, causal conservation of $`\int(N \times \Pi)_3 \neq 0`$ and helical symmetry on each active strip ensure $`\mathrm{span}(\Pi)`$ contains the full $`12`$-plane. Therefore $`\mathrm{rank}\,C_\Pi(t) = 3`$ and **no relative return of `C` can occur for any smooth time** $`t \in (0, t_{\mathrm{gap}})`$ under any global target rotation or spatial shift.*
2. *(Active-band polar acceleration — meridian-free `clear` and `S`.) On the meridian-free start `clear` (second triple rotated by $`R_1(\pi)`$, angular-rate signs $`+,-,+,0,-,+,-,0`$, zero total $`P, Q`$) as well as `C` and `S`, on the linear core $`X = \pm 1/k`$ of every active strip with $`0 < \lvert\omega\rvert < q`$,*

```math
\partial_t p_\theta = c(q^2 - \omega^2)\sin\theta\cos\theta\bigl[(1 - \vartheta)X^2 - 1\bigr], \qquad \vartheta = -\frac{2D F''_\alpha}{F'_\alpha} = \frac{1}{1 + 2\alpha\sqrt{D}}, \qquad \partial_t \Pi_3 = -\sin\theta\,\partial_t p_\theta.
```

   *At $`\alpha = 0`$ the bracket equals $`-1`$; at $`\alpha > 0`$, $`D`$ is non-constant across the strip so the bracket cannot vanish identically. Thus $`\Pi`$ immediately sweeps a circle outside the $`12`$-plane at arbitrarily small $`t > 0`$, giving $`\mathrm{rank}\,C_\Pi = 3`$ for all three recipes at sufficiently small positive times (without precluding post-contact re-coplanarity).*

**Theorem 4.4 (Pure-Root Homogeneous Swaying/Rotating Background Floquet Linearization).**
*At $`\alpha = 0`$, on the polar-plane rotation background $`D = (1 + \sin^2 f)(1 + f_x^2 - f_t^2)`$ ($`A = 1 + \sin^2 f, A_f = dA/df, B = A_f/(2A), B_f = dB/df, h^2 = A/(1 - f_t^2) = 1 + m`$), transverse perturbations $`y(t)\cos(px)`$ obey the exact determinant-1 linear Floquet ODE ($`y' = dy/dt, y'' = d^2 y/dt^2`$)*

```math
y'' = 2 f_t B y' - (1 - f_t^2)(B_f + p^2)y,
```

*serving as an independent pure-root instability verification for the 3D CUDA solver (`m = 0.25` swaying and `m = 1.5` rotating; its $`H = 0`$ growth is not transferred to $`H = 2`$).*

### Tier II — Primary-Verified Data Tables (Package 196)

#### Table 5. Package 196: Stress-Balanced Initial Data (`balance`, `room`, `cleared`), Frozen 6-Component Metric Hessians (`metric`), and Pure-Root Floquet Control (`control`)

| Benchmark / Case | Parameters | Primary Metric A | Primary Metric B | Control / Status |
|---|---|---|---|---|
| Balanced starts `C` / `S` (`balance.json`) | $`\varepsilon = 0.1`$, $`\alpha = 0.04 / 0.003095 / 0`$ ($`n = 4096`$) | $`k`$: `0.8716061` / `0.4908609` / `0.0449559`; $`\omega`$: `23.55748` / `41.84666` / `48.00806` | $`E`$: `46.54761` / `16.00619` / `11.58658` (rest: `41.96958` / `12.26478` / `8.16683`) | $`\omega_S`$: `54.5381` / `58.7909` / `59.7424` |
| Balanced starts `C` / `S` (`balance.json`) | $`\varepsilon = 0.4`$, $`\alpha = 0.04 / 0.003095 / 0`$ ($`n = 4096`$) | $`k`$: `0.7085736` / `0.3682370` / `0.1736279`; $`\omega`$: `8.772577` / `11.50324` / `12.17335` | $`E`$: `84.82684` / `52.59316` / `47.84846` (rest: `69.50356` / `38.28592` / `33.46950`) | $`\omega_S`$: `14.45012` / `14.93000` / `15.08349` |
| Wide starts `C` & `clear` (`room`, `cleared`) | $`\varepsilon = 1.6, n = 2048`$, $`\alpha = 0.04 / 0.003095 / 0`$ | `C` $`E`$: `234.2331` / `211.2100` / `209.0057` ($`\omega`$: `2.818623` / `3.076075` / `3.103585`) | `clear` $`E`$: `217.9943` / `192.7760` / `190.1875` ($`\omega`$: `2.704026` / `3.000762` / `3.037982`) | `clear` $`k`$: `0.6798945` / `0.5371574` / `0.5149408` |
| Frozen metric `C` (`metric.json`, $`n = 2048`$) | $`\varepsilon = 0.1`$, $`\alpha = 0.04 / 0.003095 / 0`$ | min all-6: `14.60216` / `4.499678` / `0.011768`; min 5-sh: `25.82669` / `7.310385` / `3.891187` | $`V^2 E_{VV}`$: `7.817532` / `3.582504` / `2.590288` | $`\lVert\mathrm{grad}\rVert`$: `1.711e-06` / `8.680e-07` / `5.090e-07` |
| Frozen metric `S` (`metric.json`, $`n = 2048`$) | $`\varepsilon = 0.4`$, $`\alpha = 0.04 / 0.003095 / 0`$ | $`\lVert\mathrm{grad}\rVert`$: `51.07469` / `29.22136` / `25.98199` (unbalanced) | min all-6: `12.07508` / `2.363380` / `0.245030`; $`V^2 E_{VV}`$: `35.75096` / `20.55036` / `18.20394` | `C` $`\varepsilon = 0.4`$ min all-6: `40.34298` / `6.735711` / `0.707288` |
| Pure-root Floquet (`control.json`, $`n = 36`$) | $`\alpha = 0`$, $`m = 0.25`$ (sway) / $`m = 1.5`$ (rot) | $`T`$: `7.538905` / `10.47750`; $`p`$: `0.0877445` / `0.7624056` | $`\det`$: `1.0000000` / `0.9999995`; log growth: `0.272806` / `2.198885` | max $`\Delta E`$: `1.716e-09` / `8.146e-11` |

#### Table 6. Package 196: Free 3D Evolution — Early Coplanarity Loss (`axes`, `amp`, $`\varepsilon = 0.4`$) and Post-Contact Windows (`long`, `clear`, $`\varepsilon = 1.6`$)

| Benchmark / Case | Parameters | Primary Metric A | Primary Metric B | Control / Status |
|---|---|---|---|---|
| `axes` at $`T_0/2`$ (`axesACd41 / ACh41 / ASh41`) | $`\alpha = 0.04, \varepsilon = 0.4, t = 0.358115`$ | `ACh`: $`d_{\mathrm{plane}} = 0.170506`$, $`N_{\mathrm{odd}} = 0.005108`$, $`\Pi_{\mathrm{even}} = 0.241253`$ | `ACd`: $`d_{\mathrm{plane}} = 0.170510`$, $`\Pi_{\mathrm{even}} = 0.241309`$; `ASh`: $`d_{\mathrm{plane}} = 0.033397`$ | `ASh` dev `0.248216` vs. `ACh` `0.000400`; drift `< 8e-11` |
| `axes` small/$`0`$ $`\alpha`$ (`BCh/BSh, ZCh/ZSh`) | $`\varepsilon = 0.4`$, $`t = 0.273105 / 0.258071`$ | `BCh`: $`d_{\mathrm{plane}} = 0.036899`$, $`\Pi_{\mathrm{even}} = 0.164233`$; `BSh`: `0.018734` | `ZCh`: $`d_{\mathrm{plane}} = 0.039006`$, $`\Pi_{\mathrm{even}} = 0.198049`$; `ZSh`: `0.012216` | `BSh / ZSh` dev `0.227542` / `0.221340`; `ZCh` $`\min D = 0.087328`$ |
| Amplitude scan (`ampACh41a / b / c`) | $`\alpha = 0.04, \varepsilon = 0.4`$, $`\omega \times 0.9 / 1.1 / 1.25`$ | $`d_{\mathrm{plane}}`$: `0.221705` / `0.127690` / `0.078558` | $`\Pi_{\mathrm{even}}`$: `0.295864` / `0.195934` / `0.144895` | $`N_{\mathrm{odd}}`$: `0.007103` / `0.003682` / `0.003964`; dev `0.0309`–`0.0819` |
| Post-contact `long` (`longAh1 / Bh1 / Zh1`) | $`\varepsilon = 1.6, 1152\times 25^2`$, $`t = T_0`$ | $`d_{\mathrm{plane}}`$: `0.359948` / `0.271712` / `0.249761` | $`Q_{3,\mathrm{left}}/Q_0`$: `0.973811` / `0.972879` / `0.972637`; $`\Pi_{\mathrm{even}}`$: `0.444666` / `0.363485` / `0.341871` | $`\langle T_{xx}\rangle`$: `0.032605` / `0.029155` / `0.028216`; $`\mathrm{tr}/3`$: `0.026540` / `0.028326` / `0.028862` |
| Grid & step check (`longAl1 / Al2`) | $`\alpha = 0.04, 768\times 17^2`$, `352 / 704` st | $`d_{\mathrm{plane}}`$: `0.359145` / `0.359146`; $`\Pi_{\mathrm{even}}`$: `0.444047` / `0.444047` | max drift: `1.059e-07` / `1.535e-08`; `Ah1` drift `3.581e-08` | `Ah1` dev `0.006066`; `Zh1` drift `5.190e-08` |
| Meridian-free `clear` (`clearAh1 / Bh1 / Zh1`) | $`\varepsilon = 1.6, 1152\times 25^2`$, $`t = T_0`$ | $`d_{\mathrm{plane}}`$: `0.281657` / `0.236241` / `0.189344` (`Zl1`: `0.226444`) | $`Q_{3,\mathrm{left}}/Q_0`$: `0.988336` / `0.971602` / `0.968554`; dev: `0.004635` / `0.006717` / `0.005128` | $`\mathrm{tr}/3`$: `0.004183` / `0.000240` / `-0.000858`; $`\min D`$: `0.459583` / `0.375583` / `0.356431` |

---

<a id="p197"></a>
## 5. Reversible-Shooting Symmetry Obstructions, Kinetic Visibility Bound, and Swept-Area Quantization (Package 197)

### Tier I — Exact Continuum Results

**Theorem 5.1 (Time-Reversal Involutions on $`C`$ and $`K`$, Mixed-Moment Obstruction $`\det Z = 0`$, and Isometry-Invariant Singular-Value Lower Bounds).**
*For the autonomous Hamiltonian flow $`\Phi_t`$ of $`\mathcal{L}_\alpha`$ ($`a = 0, \alpha \ge 0`$) on flat oriented 3-tori:*
1. *(Time-reversal involutions and symmetry mismatch on `K`.) Because $`\mathcal{L}_\alpha`$ is even in $`u = N_t`$, any orientation-preserving spatial isometry $`x \mapsto Ax + c_0`$ and target $`U \in O(3)`$ with $`A^2 = I`$, $`(I + A)c_0 \in \Lambda`$, and $`U^2 = I`$ generates a reversing involution $`S`$ satisfying $`S\Phi_t = \Phi_{-t}S`$ and mapping $`(E, P, Q) \mapsto (E, -A^{\mathsf{T}} P, -(\det U)U Q)`$ (so $`X_0 \in \mathrm{Fix}\,S_0`$ and $`X_\tau \in \mathrm{Fix}\,S_1`$ imply $`X_{2\tau} = S_1 S_0 X_0`$). On `C`, $`S_0 = h_4\Theta`$ preserves odd meridional momentum; on `K` (`clear`), half-shift $`h_4`$ maps both $`N`$ and $`\Pi`$ to their $`R`$-images ($`R = \mathrm{diag}(1, -1, -1)`$), so $`h_4 R\Theta`$ flips nonzero $`\Pi`$ and requires the augmented involution $`S_0 = h_4 I R J\Theta`$ ($`I : (Y, Z) \mapsto (-Y, -Z)`$, $`J = \mathrm{diag}(1, -1, 1)`$). Both choices of $`S_0`$ preserve $`p_4, p_5`$ while excluding even transferred-frame perturbations ($`p_6, p_7`$, including uniform-sign alignment with field acceleration $`G`$). Imposing a second reflection $`S_1 = I R_3(2\beta)J\Theta`$ at $`t = 0`$ with transverse reflection center $`c_{\mathrm{ref}}`$ and initial transverse shift $`d_{\mathrm{sh}}`$ enforces $`\beta \equiv 0 \pmod{\pi}`$, $`c_{\mathrm{ref}} + d_{\mathrm{sh}} \equiv 0 \pmod{\pi}`$, and $`\Pi_\theta \equiv 0`$.*
2. *(Universal mixed-moment obstruction $`\det Z = 0`$.) Define the symmetric traceless mixed moment*

```math
Z = \int \mathrm{sym}\bigl(N\Pi^{\mathsf{T}}\bigr)
```

   *(automatically symmetric whenever $`Q = 0`$). Under every reversing involution $`S`$, $`Z \mapsto -U Z U^{\mathsf{T}}`$, so **every fixed point of every reversing involution satisfies** $`\det Z = 0`$. On `K`, transverse averaging yields $`Z = \mathrm{diag}(-d/2, -d/2, d)`$ with $`d = -\int\cos\theta\sin\theta\,\Pi_\theta`$; in particular, a single even perturbation $`p_7 \neq 0`$ gives*

```math
d = -2 p_7 \int_{\mathrm{active}} \sin^2 h\cos^2 h \neq 0 \implies \det Z = \frac{d^3}{4} \neq 0
```

   *at exact $`P = Q = 0`$, unconditionally ruling out **every** reversing symmetry of that initial slice regardless of axis, reflection center, or shift (without excluding crossing $`\mathrm{Fix}\,S`$ at a later time or a non-reversible periodic orbit).*
3. *(Isometry-invariant singular-value and eigenvalue lower bounds.) For $`\|\Pi_0\|_2 > 0`$, let $`n, p \in \mathbb{R}^3_{\ge 0}`$ be the ordered singular values of $`N/\sqrt{V}`$ and $`\Pi/\|\Pi_0\|_2`$, and let $`z, z_0 \in \mathbb{R}^3`$ be the ordered eigenvalues of the normalized mixed moment $`\tilde Z = Z/(\sqrt{V}\|\Pi_0\|_2)`$ at times $`t`$ and $`0`$. For any common global $`O(3)`$ target isometry and volume-preserving spatial rearrangement $`g`$, setting $`\delta_N = \|N(t) - g N_0\|_2/\sqrt{V}`$ and $`\delta_\Pi = \|\Pi(t) - g\Pi_0\|_2/\|\Pi_0\|_2`$,*

```math
\delta_N \ge \|n - n_0\|_2, \qquad \delta_\Pi \ge \|p - p_0\|_2, \qquad \delta_N + \delta_\Pi \ge \|z - z_0\|_2
```

   *(proved via doubly substochastic basis-overlap matrices and the rearrangement inequality; exact algebra on the discrete measure, requiring quadrature control in the continuum).*

**Theorem 5.2 (Exact Pointwise Kinetic-Metric Visibility Bound $`\le 2\langle e\rangle`$, Exact $`K`$-Shift Time-Row Visibility, and Swept-Area Quantization).**
*On any smooth moving slice ($`D > 0`$) of $`\mathcal{L}_\alpha`$ ($`\alpha \ge 0, a = 0`$) with kinetic metric $`M_{\mathrm{kin}} = c\,\mathrm{adj}(C) + (\mathrm{adj}(C)\,u)(\mathrm{adj}(C)\,u)^{\mathsf{T}}/[(1 + 2\alpha)D^{3/2}] \ge c\,\mathrm{adj}(C) > 0`$ and 4-row visibility covectors $`\kappa_\mu(V) = \langle(-N \times \partial_\mu N)\cdot V\rangle`$:*
1. *(Universal kinetic-metric visibility bound.) For every family $`\{V_l\}`$ orthonormal with respect to the volume-averaged kinetic inner product $`\langle V^{\mathsf{T}} M_{\mathrm{kin}} W\rangle`$, Bessel's inequality and $`90^\circ`$ tangent rotation yield*

```math
\sum_{\mu, l} \lvert\kappa_\mu(V_l)\rvert^2 \le \left\langle\frac{\mathrm{tr}\bigl[C^{-1}(B B^{\mathsf{T}} + u u^{\mathsf{T}})\bigr]}{c}\right\rangle = \left\langle\frac{3 - \mathrm{tr}\,C^{-1} - D/A}{c}\right\rangle \le 2\langle e\rangle.
```

   *(Proof: at $`\alpha = 0`$, setting $`x = \sqrt{D/A} \in (0, 1]`$ and using $`\mathrm{tr}\,C^{-1} \ge 2/\sqrt{A}`$ gives pointwise surplus $`\ge \sqrt{A}(2/x - 3x + x^3) + 2x - 2 \ge (1 - x)^2(x^2 + 2x + 2)/x \ge 0`$; for $`(D - 1)/2`$, $`c = 1`$ and $`2e = A - 1 + A(1 - x^2) \ge \mathrm{tr}(C^{-1} B B^{\mathsf{T}}) + A(1 - x^2)`$; for $`\alpha > 0`$, convexity of $`1/c`$ with affine $`e`$ completes the proof without assuming periodicity, stationarity, or time averaging.)*
2. *(Exact time-row shift visibility on `K`.) Along spatial translations $`V = \partial_j N`$, all three spatial visibility rows vanish with $`c = 0`$, while the time row $`\kappa_t(\partial_j N) = \langle F_{jt}\rangle`$ ($`F_{jt} = N\cdot(\partial_j N \times u)`$) evaluates on the initial $`p = 0`$ slice of `K` (`clear`) to*

```math
\kappa_t(\partial_x N) = \frac{12\omega}{L_x}\quad(L_x = 8 k L,\; P = Q = 0),
```

   *whereas on `C` the two halves cancel identically to `0` (visibility norm does not establish a soft dynamical mode).*
3. *(Swept-area quantization for exact relative return.) On any elongated flat torus whose lattice isometries preserve the $`x`$-axis up to sign, the oriented spherical area $`\Omega(t; Y, Z) \pmod{4\pi}`$ of each longitudinal loop $`x \mapsto N(t, x, Y, Z)`$ vanishes initially on `K` ($`\Omega(0; Y, Z) \equiv 0 \pmod{4\pi}`$) and obeys*

```math
\Omega(t) - \Omega(0) \equiv -\int_0^t dt'\oint dx\,F_{xt} \pmod{4\pi}.
```

   *For `K` (or any start with $`\Omega(0; Y, Z) \equiv 0 \pmod{4\pi}`$), every exact relative return (even with target reflection or longitudinal reversal) requires $`\Omega(T; Y, Z) \equiv 0 \pmod{4\pi}`$ and requires the continuous unwrapped swept-area unit $`-\frac{1}{4\pi}\int_0^T dt'\oint dx\,F_{xt} = k \in \mathbb{Z}`$ to take the **same** integer $`k`$ across all $`(Y, Z)`$, and in particular $`L_x\int_0^T \kappa_t(\partial_x N)\,dt / (4\pi) = -k \in \mathbb{Z}`$ (a necessary cycle condition, not sufficient for $`N`$ or $`\Pi`$ return).*

### Tier II — Primary-Verified Data Tables (Package 197)

#### Table 7. Package 197: Shooting Optimizations (`fit*`), Validated Full-Window Returns & Reversal Accuracy (`val*`, $`\varepsilon = 1.6`$)

| Benchmark / Case | Parameters | Primary Metric A | Primary Metric B | Control / Reversal |
|---|---|---|---|---|
| Search `Cs / Cd / Cw` (`fitCs/Cd400, Cw640`) | $`\alpha = 0.04, n = 9`$, $`n_s = 40 / 40 / 64`$ | end $`\delta_N`$: `0.044968` ($`\tau`$) / `0.679413` / `0.320636` | end $`\delta_\Pi`$: `0.212459` ($`\tau`$) / `0.268810` / `0.308188` | $`T_{\mathrm{tar}}`$: `0.939421` ($`\tau`$) / `0.929670` / `1.699436` (active `1, 3`) |
| Search `Ks / Kd / Kw` (`fitKs/Kd400, Kw640`) | $`\alpha = 0.04, n = 9`$, $`n_s = 40 / 40 / 64`$ | end $`\delta_N`$: `0.036875` ($`\tau`$) / `0.070739` / `0.083333` | end $`\delta_\Pi`$: `0.093197` ($`\tau`$) / `0.236425` / `0.165991` | $`T_{\mathrm{tar}}`$: `0.506356` ($`\tau`$) / `1.031735` / `0.935461` (active `3`) |
| Validated `C` (`valACsbase11 / Cs40012 / Cd40012 / Cw64012`) | $`\alpha = 0.04, 1152\times 25^2`$, full $`T`$ | `Cs40012` ($`T = 1.878843`$): $`\delta_N = 0.376809`$, $`\delta_\Pi = 0.402313`$ (mid `0.044565 / 0.212786`) | `Cw64012` ($`T = 1.699436`$): $`\delta_N = 0.320633`$, $`\delta_\Pi = 0.310603`$ (lb `0.085634`) | `base11` $`\delta_\Pi = 0.679389`$; `Cd40012` $`\delta_N = 0.679037`$; back $`\Pi < 2.6\times 10^{-8}`$ (`12`) |
| Validated `K` base & `s/d` (`valAKsbase11 / even11 / Ks40012 / Kd40012`) | $`\alpha = 0.04, 1152\times 25^2`$, full $`T`$ | `Ks40012` ($`T = 1.012713`$): $`\delta_N = 0.076602`$, $`\delta_\Pi = 0.237264`$ (mid `0.036837 / 0.092929`) | `Kd40012` ($`T = 1.031735`$): $`\delta_N = 0.070690`$, $`\delta_\Pi = 0.241153`$ (lb `0.046170`) | `base11 / even11` $`\delta_\Pi = 0.373777 / 0.373485`$; back $`\Pi = 8.308\times 10^{-9}`$ (`Ks12`) |
| Best refined `Kw` (`valAKwfitKw64001 / 11 / 12`) | $`\alpha = 0.04, T = 0.935461`$, `01 / 11 / 12` | $`\delta_N`$: `0.083204` / `0.083205` / `0.083205` | $`\delta_\Pi`$: `0.166447` / `0.166758` / `0.166758` (lb `0.018546 / 0.018420 / 0.018420`) | back $`\Pi`$: `2.268e-07` / `2.282e-07` / `7.168e-09` (rejected $`> 0.001`$) |
| Transferred `Kw` (`valBKwfitKw64012 / ZKwfitKw64012`) | $`\alpha = 0.003095 / 0`$, $`T = 0.842956 / 0.832629`$ | $`\delta_N`$: `0.142792` / `0.154389`; $`\delta_\Pi`$: `0.311424` / `0.340682` | spectral lb $`\delta_\Pi`$: `0.134996` / `0.151897` | back $`\Pi`$: `9.556e-09` / `8.675e-09` (transfer control) |

#### Table 8. Package 197: Dense Per-Step Invariant Scans (`scan*`), Swept-Area Quantization (`loopKw*`), Window Stress, and Kinetic Visibility

| Benchmark / Case | Parameters | Primary Metric A | Primary Metric B | Control / Bounds |
|---|---|---|---|---|
| Dense scan `Kw` (`scanAKwfitKw64001 / 11 / 12`) | $`t \in [\frac{1}{8}, 1]T_0`$, $`t_{\mathrm{gap}} \ge 0.129179`$ | min spectral lb: `0.008855` / `0.008805` / `0.008801` (all $`\ge 0.008800`$) | best $`t`$: `0.847161` / `0.849850` / `0.848505`; $`p_0`$: `(0.04431, 0.70641, 0.70641)` $`\to`$ `(0.04602, 0.70031, 0.70031)` (`12`) | $`\det Z_0 = 6.042\times 10^{-7}`$; $`\delta_\Pi > 0.001`$ by $`t = 0.005379`$; $`Z`$ flip $`\in [1.315116, 1.316461]`$ |
| Dense scan `Cw` (`scanACwfitCw64001 / 11 / 12`) | $`t \in [\frac{1}{8}, 1]T_0`$, $`t_{\mathrm{gap}} \ge 0.142108`$ | min spectral lb: `0.028940` / `0.029023` / `0.029023` (all $`\ge 0.028940`$) | best $`t`$: `0.835938` / `0.832842` / `0.834390`; $`p_0`$: `(0.06080, 0.70579, 0.70581)` $`\to`$ `(0.07220, 0.71999, 0.72841)` (`12`) | $`\det Z_0 = 6.352\times 10^{-7}`$; $`\delta_\Pi > 0.001`$ by $`t = 0.007740`$ (`12`) |
| Swept area (`loopKw01 / 11 / 12`) | `193 / 289 / 577` recs, $`t \le 2.323641`$ | phase: `7.295256` / `7.295242` / `7.295242`; current: `7.295205` / `7.295220` / `7.295220` | max diff: `5.102e-05` / `2.190e-05` / `2.125e-05`; min link `0.999800` (`12`) | max phasor spread `0.105938` (`12`); `7` integer crossings |
| Crossing #3 (`loopKw01 / 11 / 12` vs. `scanAKw*`) | closest of `7` integer brackets (`level 3`) | `12` bracket $`\in [0.943979, 0.948014]`$, linear $`t = 0.947044`$ (`01`: `0.947054`) | min $`\delta_\Pi`$ in bracket: `0.018905` (`01`), `0.018778` (`11 / 12`) | min $`\delta_N`$ in bracket: `0.010454` (`01`), `0.010443` (`11 / 12`) |
| Window stress (`valAKsbase11 / Kw12 / Cw12`) | norm by $`E/V`$, window averages (not periods) | `Ksbase11`: diag `(0.00298, 0.00633, 0.00561)`, dev `0.00200` | `Kw12`: diag `(0.03784, 0.18022, 0.18006)`, dev `0.09487` | `Cw12`: diag `(0.04254, 0.25964, 0.25984)`, dev `0.14480` (all $`> 0.001`$) |
| Kinetic visibility (`valAKsbase11 / Kw12 / Cw12`) | initial slice, $`\sum\lvert\kappa\rvert^2 \le \mathrm{bnd} < 2\langle e\rangle`$ | $`\kappa_t(\partial_x N)`$: `0.839529` (`Ksbase`), `0.929977` (`Kw`), `0` (`Cw`, $`\lvert\kappa_t\rvert < 2\times 10^{-17}`$) | bound: `3.854560` / `3.500852` / `3.310391` | $`2\langle e\rangle`$: `8.323977` / `10.184074` / `11.234841` (`bnd < 2<e>`) |

---

## 6. Tier III — Exclusions, Rejected Controls, and Consolidated `OPEN` Ledger

In accordance with the strict preregistered negative-control discipline of Packages **194–197**, the following artifacts and over-interpretations are explicitly excluded:
- **Package 194 (`packet_194/REJECTED.md`):** All 14 `badrun*` runs were quarantined and replaced after an early tangent-map bug violated unit norm (caught by primary-flux checks); six-chord (`cell`) finite-thickness halts are rejected as discretization artifacts ($`O(\alpha/(n^2\varepsilon^2))`$ spurious area verified within `0.1%` by `artificial()`); nodal `mix` work on wide starts (`g25-10`: `16.05` vs. `19.53` continuous interpolant) is rejected as inter-node area undercounting, and `degree` homotopy failure (`1.728 > 1`) shows test insufficiency rather than proven sector jump; lower $`W_4`$ values on $`H = 2`$ are unconfirmed across discretizations; small relative metric stress alongside huge tangent residuals ($`R \gg 0.001`$) does not certify an Euler–Lagrange solution.
- **Package 195 (`packet_195/REJECTED.md`):** Two identical triangular repeats ($`T_b = (2, 2, 2)`$) cannot be conflated with prepared opposite-edge neighbors ($`T_b = (0, 0, 0)`$); finite-slice peaks on a single explicit path (`flip`) are not minimax lower bounds, nor is the small overshoot of naïve `erase` a true barrier (removed by `cap`); 3D `cap` slices at $`s = 7/8`$ fail the `>= 8` step threshold (`2–3` steps) and rely on the separate 1D quadrature (`prices.json`); negative odd width-restored curvature (`-0.534` at $`n = 25`$) is a grid artifact flipping to `+0.013` at $`n = 41`$ (exact value `0`); an early $`\sin^2\beta`$ projection error in internal rotation is refuted by 3D `turn` data; all 8 free-metric `free`/`six` endpoints fail stationarity ($`R \gg 0.001`$) and `sixB17/25` show large nodal-vs.-interpolant discrepancies (`2.70` vs. `5.67` on `sixB17`); negative coupled meridian curvature ($`t = \beta = 4\lambda`$) is not a stationary equilibrium eigenvalue.
- **Package 196 (`packet_196/REJECTED.md`):** Instantaneous zero stress and positive frozen-metric Hessians do not certify a periodic orbit; uncompensated triple rotation violates $`Q = 0`$ (repaired only by adding plateau momentum); fixed-coordinate half-cell $`Q_{\mathrm{left}}`$ is not a conserved object charge; `Nanti`/`Peven` are excluded as return criteria on `clear` because removing meridians alters half-shift symmetry; early coarse-step thin runs (`runACl11` energy jump `46.55 -> 54.04`) and all post-failure slices ($`D_4 \le 0`$, budget drift $`\ge 0.001`$) are truncated to the valid prefix; `clearZ` end $`d_{\mathrm{plane}}`$ (`0.189` vs. `0.226` across grids) is not resolved to three digits; nearly isotropic single-window stress averages do not establish an equation of state; $`H = 0`$ Floquet growth (`control`) is not transferred to $`H = 2`$.
- **Package 197 (`packet_197/REJECTED.md`):** An early `K` generator placed the fourth plateau at the north pole (breaking continuity; discarded and recomputed before validation); plain half-shift $`S_0`$ does not fix `K`, and imposing $`S_1`$ at $`t = 0`$ eliminates meridional momentum; search-grid residual reduction (`fit*`) is not a return certificate (no validated run passes `0.001`, and active box bounds such as $`p_3`$ do not imply stationary error); `even`/`inv` controls do not carry $`S_0`$ symmetry; matching energy, near-return of the smallest singular value, integer average swept area, vanishing of a single mixed invariant, initial stress balance, and accurate backward time reversal (`7.17e-09`) do not individually or jointly certify free periodic recurrence.

#### Table 9. Consolidated `OPEN` Ledger Across Packages 194–197

| ID | Topic / Package | Established Boundary (Tier I / II) | Remaining `OPEN` Problem | Primary Archive Path |
|---|---|---|---|---|
| `194-O1` | Finite-thickness global infimum & non-degenerate minima (194) | Sharp threshold $`8\sqrt{3}\,\pi^3\alpha/(1 + 2\alpha)`$ ($`\lvert H\rvert = 1`$) and $`16\pi^3\alpha/(1 + 2\alpha)`$ ($`\lvert H\rvert = 2`$) proved for $`F_{yz} = 0`$ and all $`\mathrm{sys} \to 0`$ sequences; one/three short periods excluded. | Global infimum at arbitrary finite thickness with $`F_{yz} \neq 0`$, existence of a strictly cheaper non-degenerate cell, local minima above threshold, and large-volume escape without a short period remain open. | `packet_194/OPEN.md`, `packet_194/THIN.md`, `packet_194/ONE.md` |
| `194-O2` | Compactness, meridian profile, & interval certification (194) | Limit polygon rigidity to the unit triangle and $`G_*`$ proved at $`\lvert H\rvert = 1`$; continuous interpolant (`test`, `degree`) certifies homotopy on thin `mix` runs in FP64. | Compactness of arbitrary minimizing field sequences, selection of meridian length and end profiles, and directed-rounding interval certification of 3D interpolants remain open. | `packet_194/OPEN.md`, `packet_194/NUMERICS.md` |
| `194-O3` | Stationary 3D critical points & dynamical collapse (194) | All `cell`, `mix`, and `restore` free-basis endpoints failed joint tangent-residual and stress stationarity tolerances ($`R \gg 0.001`$). | Existence or absence of smooth stationary 3D critical points at finite thickness and Cauchy-problem collapse behavior (distinct from gradient descent) remain open. | `packet_194/OPEN.md`, `packet_194/RESULT.md` |
| `194-O4` | General torus comparison, higher $`H`$, & rotating/phase sectors (194) | Isolated-support $`\mathbb{R}^3`$ lower bound $`2\sqrt{\alpha}(16\pi^2\lvert H\rvert/S_0)^{3/4}/(1 + 2\alpha)`$ proved (`19.022567` at $`\alpha = 0.04, \lvert H\rvert = 1`$). | Universal metastable compact-map work on general tori, general odd $`\lvert H\rvert > 1`$, joint $`(\alpha, \text{scale})`$ limits, nonzero rotation $`a \neq 0`$, and phase modes remain open. | `packet_194/OPEN.md`, `packet_194/TRIANGLE.md` |
| `195-O1` | Finite $`\varepsilon`$ minimax barrier & divergence rate (195) | Zero-barrier `cap` path proved for prepared neighbors; $`T_b`$ obstruction, $`O(1/\varepsilon)`$ fixed $`\varepsilon`$ upper bound, and positive free-metric asymptotic barrier proved for optimal thin identical repeats. | Exact minimax barrier at finite $`\varepsilon = 0.1`$, exact divergence rate as $`\varepsilon \downarrow 0`$ at fixed shape, explicit free-metric asymptotic gap constant, and optimal $`g \neq 0`$ merger path remain open. | `packet_195/OPEN.md`, `packet_195/BARRIER.md`, `packet_195/PATH.md` |
| `195-O2` | Stationary two-center 3D equilibrium & multi-cell spectrum (195) | All 8 free-metric `free`/`six` descents collapsed below $`\varepsilon < 0.001`$ while preserving $`T_b \approx 2`$ and failing stationarity; non-stationary internal meridian descent isolated. | Existence of a stationary finite-thickness two-center critical map outside the thin-collapse basin, full Hessian/kernel compatibility, and 4-/8-cell spectra remain open. | `packet_195/OPEN.md`, `packet_195/EXCHANGE.md` |
| `195-O3` | Non-degenerate torus prices, odd $`\lvert H\rvert > 1`$, & Cauchy merger (195) | Exact degenerate infimum $`\kappa\sqrt{8\lvert H\rvert}`$ proved for every nonzero even $`H`$, verified on $`H = 4, 8`$ rectangles at $`\varepsilon = 0.1`$. | Sharp non-degenerate finite-thickness infima, sharp degenerate thresholds for general odd $`\lvert H\rvert > 1`$, sequential aggregation barriers, and real-time Cauchy merger dynamics remain open. | `packet_195/OPEN.md`, `packet_195/PERIMETER.md` |
| `195-O4` | Late-stage 3D grid resolution & inter-node $`F_{yz}^2`$ control (195) | Separate 1D quadrature (`prices.json`) certifies the `cap` tip analytically; `sixB` endpoints expose large nodal-vs.-interpolant $`F_{yz}^2`$ error at small $`\alpha`$. | Full 3D spatial resolution of vanishing `cap` tips and near-degenerate free-descent microstructures, and tight a posteriori $`F_{yz}^2`$ bounds from small $`H`$ error, remain open. | `packet_195/OPEN.md`, `packet_195/REJECTED.md` |
| `196-O1` | Non-planar initial data & full-isometry periodic shooting (196) | Six-component zero-stress starts `C` proved for all $`\alpha \ge 0, \varepsilon > 0`$; causal pre-contact return ruled out on `C` and small-time $`\mathrm{rank}\,C_\Pi = 3`$ proved via $`\partial_t p_\theta`$. | Existence of a relative periodic orbit from non-planar initial momentum (including full $`C_\Pi`$ spectrum matching and joint $`(T, \text{isometry}, \text{metric})`$ search) remains open. | `packet_196/OPEN.md`, `packet_196/FAMILY.md`, `packet_196/STRESS.md` |
| `196-O2` | Post-contact recurrence, drift frequency, & Floquet stability (196) | Free 3D evolution (`axes`, `amp`, `long`, `clear`) tracks budgets to $`< 6\times 10^{-8}`$ and confirms non-coplanarity across all nonzero slices; pure-root `control` validates the solver. | Returns between recorded slices after $`t_{\mathrm{gap}}`$, longer periods, natural period/amplitude selection, drift frequency, and any Floquet/exchange/compressibility spectrum of a surviving periodic branch remain open. | `packet_196/OPEN.md`, `packet_196/CONTROL.md` |
| `196-O3` | Late-time steepening, global regularity, & $`\alpha = 0`$ convergence (196) | Thin $`\varepsilon = 0.1`$ runs remain valid on short pre-contact prefixes; $`\varepsilon = 1.6`$ runs complete one $`T_0`$ before later `det` cutoffs (`long`) and show grid spread in `clearZ`. | Late-time sharp-layer resolution beyond $`T_0`$, finite-time loss of smoothness vs. asymptotic coarsening, and tight continuum convergence of `clear` at $`\alpha = 0`$ remain open. | `packet_196/OPEN.md`, `packet_196/RESULT.md` |
| `196-O4` | Closed-torus recurrence vs. open-space radiation & pressure (196) | All stress averages and half-cell charge exchanges are measured on closed periodic 3-tori with fixed box geometry and conserved total $`E, P = Q = 0`$. | Open-space radiative damping at infinity, dynamical box relaxation, and self-selected equilibrium pressure remain open. | `packet_196/OPEN.md`, `packet_196/STRESS.md` |
| `197-O1` | Synchronizing swept-area crossing #3 with large $`\Pi`$ singular values (197) | Best refined `Kw` shot gives $`\delta_N = 0.083205, \delta_\Pi = 0.166758`$; dense scans stay $`\ge 0.008800`$; crossing #3 ($`t \approx 0.947044`$) retains $`\delta_\Pi \ge 0.018778`$ with active bound $`p_3`$. | Targeting swept-area crossing #3 directly with unconstrained smooth longitudinal profiles of $`(\theta, \Pi_\theta, \Pi_\varphi)`$ at exact $`P = Q = 0`$ to synchronize both large singular values of $`\Pi`$ remains open. | `packet_197/OPEN.md`, `packet_197/REVERSAL.md`, `packet_197/VISIBILITY.md` |
| `197-O2` | General initial fields, lattice rotations, & non-reversible orbits (197) | Mixed-moment obstruction $`\det Z = 0`$ and swept-area quantization $`\Omega \equiv 0 \pmod{4\pi}`$ proved as necessary conditions; singular-value lower bounds verified across `scan*`. | Arbitrary initial profiles outside the finite harmonic ansatz, lattice-rotation search parameters, inter-step intervals, periods beyond $`2\pi/\omega_{196}`$, and sufficiency of swept-area / $`Z`$ conditions remain open. | `packet_197/OPEN.md`, `packet_197/REVERSAL.md` |
| `197-O3` | Multi-period Floquet, soft modes, & free-metric dynamic medium (197) | Exact kinetic visibility bound $`\sum\lvert\kappa_\mu(V_l)\rvert^2 \le 2\langle e\rangle`$ and exact $`\kappa_t(\partial_x N) = 12\omega/L_x`$ proved; no shot met the `0.001` return or stress criteria. | Second-period continuation, measured orbit drift, Floquet spectrum, actual soft dynamical modes, exchange/doubling/shear stability, compressibility, and free-metric self-pressurized media remain open. | `packet_197/OPEN.md`, `packet_197/VISIBILITY.md` |
| `197-O4` | Independent search at small/$`0`$ $`\alpha`$ & continuum breakdown (197) | Transfer of `Kw` parameters to $`\alpha = 0.003095, 0`$ yields $`\delta_\Pi = 0.311424 / 0.340682`$ with backward reversal error $`< 10^{-8}`$ and $`D > 0.489`$. | Dedicated optimization at $`\alpha = 0.003095`$ and $`\alpha = 0`$, free-input $`(\omega, \varepsilon, k)`$ selection, continuum breakdown, and dislocation-line correspondence remain open. | `packet_197/OPEN.md`, `packet_197/RESULT.md` |

---

## 7. Primary Archive Provenance and Independent Verification

> [Line omitted in this extract.]

```sh
shasum -a 256 -c SHA256SUMS_PAPER_LIV.txt
PYTHONDONTWRITEBYTECODE=1 python3 -B verify_paper_liv.py
PYTHONDONTWRITEBYTECODE=1 python3 -B -O verify_paper_liv.py --self-test-tamper
```
