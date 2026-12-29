# Study CI

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. Local notation, section and equation numbers belong to this study. Verify the action and the exterior in each argument. The common starting point is [A–C](../base/CORE.md). References to original tables and computations describe the source edition. A missing line is marked below.

## 1. Model Setup, Provenance, and Epistemological Framework

### 1.1 Unmodified Pure-Root Action and Exact Conserved Currents

We study smooth classical maps $`N : \mathcal{M} \to S^2 \subset \mathbb{R}^3`$ ($`\lvert N\rvert = 1`$) on flat Minkowski spacetime $`(\mathbb{R}^{1,3}, \eta)`$ — or on flat spatial cylinders $`\mathbb{R}_t \times S^1_{x,l} \times \mathbb{R}^2_y`$ (§§2–4), open space with periodic-$`x`$ helical backgrounds (§5), transverse two-tori $`\mathbb{R}_t \times \mathbb{T}^2_{xy} \times \mathbb{R}_z`$ or $`\mathbb{R}_t \times \mathbb{T}^2_{xy} \times S^1_z`$ (§§6–8), and periodic $`xy`$-strips $`\mathbb{R}_t \times S^1_{x,2\ell} \times S^1_{y,2\pi/k}`$ (§9) with explicitly declared prescribed periodicity — using signature $`(-, +, +, +)`$ and the unmodified, potential-free determinantal root action at $`\alpha = 0`$:

```math
\mathcal{L}_0(N, \partial N) = 1 - \sqrt{D}, \qquad D = -\det(g_{\mu\nu}) > 0, \qquad g_{\mu\nu} = \eta_{\mu\nu} + \partial_\mu N \cdot \partial_\nu N.
```

In any local orthonormal frame of $`T_{N(t,x)} S^2`$, writing $`U = \partial_t N`$, spatial derivatives $`N_i = \partial_i N`$ ($`i = 1, 2, 3`$), spatial pullback matrix $`S = I_2 + \sum_{i=1}^3 N_i N_i^\top`$, and spacetime pullback matrix $`M = S - U U^\top = I_2 + \partial_\mu N \otimes \partial^\mu N`$, the matrix determinant lemma gives $`D = \det M > 0`$. Setting $`L = \sqrt{D}\,M^{-1}`$ ($`\det L = 1`$), the Euler–Lagrange PDE takes the covariant divergence and minimal-graph forms

```math
\nabla_\mu(L\,\partial^\mu N) = 0, \qquad g^{\mu\nu}(N_{\mu\nu} + (N_\mu\cdot N_\nu)N) = 0, \qquad \Pi = L U, \qquad h_{\mathrm{tot}} = 1 + e = \sqrt{\det S + \Pi^\top S \Pi}.
```

The exact vacuum-subtracted stress-energy tensor $`T^{\mu\nu}`$, transverse topological area-form density $`j`$, and internal $`SO(3)`$ Noether current $`\mathbf{J}^\mu`$ are

```math
T^{\mu\nu} = \eta^{\mu\nu} - \sqrt{D}\,g^{\mu\nu}, \qquad e = T^{00} = h_{\mathrm{tot}} - 1, \qquad p_i = T^{0i} = -\Pi\cdot N_i, \qquad \mathbf{J}^\mu = -\sqrt{D}\,g^{\mu\nu}\,N \times \partial_\nu N,
```

satisfying $`\partial_\mu T^{\mu\nu} = 0`$ and $`\partial_\mu \mathbf{J}^\mu = 0`$ identically on every smooth solution.

**Normalization and symbol-disambiguation notice across §§2–9:** Because Packages `398–405` span rotating meridians on $`S^1_x \times \mathbb{R}^2_y`$ (§§2–4), open-plane null helices (§5), rotating degree-2 transverse tori (§§6–8), and static meridional strips (§9), integral normalizations and local symbols are declared explicitly at the opening of each section:
- In §2 (Package 398), $`E, Q, F`$ are normalized **per unit $`x`$-length**; in §§3–4 (Packages 399–400), $`E, Q, F`$ are integrated over the **full period** $`l = 2\pi/k`$ (larger by factor $`l`$); in §5 (Package 401), $`E, J, \mathcal{P}`$ are per unit $`x`$-length; in §§6–8 (Packages 402–404), densities are **averaged** over the spatial cell/volume; in §9 (Package 405), integrals are per unit transverse $`(y, z)`$-area.
- Symbols reused across distinct source packages ($`a, d, t, D, W, L, P, S`$) are locally defined and explicitly disambiguated at the start of every section.

### 1.2 Sealed Provenance, Curated Archive, and Two-Tier Verification Scope

This monograph is the series' fifth **eight-package** consolidation, uniting eight consecutive sealed preregistered primary packages:

- **Package 398** (`packet_398/`, sealed commit `d7d3c557b0e2fb0009ee639b284201224cf5db65`, preregistration `5d1c2ee45d20dfa772663a655c95e60dc74c1935`, stages `5e8549e75`, `4d5035718`, `795971ee0`, scientific parent `85ed2d8ed1117eb575b30f3bd55a9fd314814399`),
- **Package 399** (`packet_399/`, sealed commit `5054b929b7d08ac0a2434d98b7cb40a4d5481b2b`, preregistration `480fd8eafb7f53c50dc420de8d95dcd7b028fe56`, stages `988355b17`, `db858a317`, `a7256e71e`, `332c1d82d`, scientific parent `d7d3c557b0e2fb0009ee639b284201224cf5db65`),
- **Package 400** (`packet_400/`, sealed commit `bd300e78e59d7a810a74ccc950cfd34b23e556ee`, preregistration `63796c3d6fa98e89c998e7873aa50333e63672a5`, stages `96fd1be3c`, `d0a8728b1`, `29af4ef65`, `2450eb236`, scientific parent `5054b929b7d08ac0a2434d98b7cb40a4d5481b2b`),
- **Package 401** (`packet_401/`, sealed commit `91107d1fd3a045707fcd024ac7e9bde8403cbe33`, preregistration `54f758b3ca4b6af840c62d8b7bd826a5f6a5a2a2`, stages `6758a9b83`, `670f42a0f`, `8321b495e`, `74a550e63`, scientific parent `bd300e78e59d7a810a74ccc950cfd34b23e556ee`),
- **Package 402** (`packet_402/`, sealed commit `5b6d0fcd5498867baa551bd4ba1ff5d5b4edeb8f`, preregistration `a09d124e764eb992d269b69259bb241dba7bdc39`, stages `ae315ac8c`, `21b257610`, `dc0469df7`, scientific parent `91107d1fd3a045707fcd024ac7e9bde8403cbe33`),
- **Package 403** (`packet_403/`, sealed commit `2ad505be83f77acade852604fecbd5fc7f7db943`, preregistration `f2992dfc33c54425ca0587426623307727303098`, stages `9034f6a6d`, `b12a8e4e0`, `7f735f8fb`, scientific parent `5b6d0fcd5498867baa551bd4ba1ff5d5b4edeb8f`),
- **Package 404** (`packet_404/`, sealed commit `201f23fd00af686046ec575d10e35d6c29a733ed`, preregistration `5776e7306b469f08b9dae1bd53fadb7820fd0277`, stages `29270f190`, `c7a7581cc`, `8264343d8`, scientific parent `2ad505be83f77acade852604fecbd5fc7f7db943`),
- **Package 405** (`packet_405/`, sealed commit `61aefd295f861c1279657046c87f25b845787cc6`, preregistration `3e3a248a4a6751806ebab4357aa528e0fff45ee2`, stages `2db3b5f5f`, `4eb6056d9`, `f2fdcbea0`, scientific parent `201f23fd00af686046ec575d10e35d6c29a733ed`).

The accompanying archive `PAPER_CI_PRIMARY_INPUTS.zip` is a deterministic **curated primary-evidence subset** bundling **65 of 163** source `SHA256SUMS` entries (`57` clean verbatim pure-PDE `.md` derivations, open ledgers, exclusion records, and test summaries — including all `8` `packet_398..405/OPEN.md` files — plus all `8` clean verbatim primary numerical certificates `packet_398..405/raw/data.json`), together with all `8` clean verbatim package `SHA256SUMS` manifests and root `manifest.json` (`74` ZIP members total, fixed UTC timestamp `2026-12-16 00:00:00`, `extra_len=0`, zero macOS resource forks, zero staging placeholders). All `98` omitted entries — five glossary-linked setup files (`399/CHARGE.md`, `400/CUT.md`, `401/HELIX.md`, `402/CELL.md`, `405/CELL.md`), workflow-linked plans/readmes/reproduction/table notes, `INPUTS.sha256`, `source table`, and `science/*` scripts — are itemized by exact SHA-256 and concise neutral reason in `manifest.json`. None of the bundled JSON files contains auxiliary comparison keys or arrays, and all pure-PDE setups and proofs from the five omitted setup files are reproduced cleanly in Sections 3, 4, 5, 6, and 9.

**Honest scope of independent recomputation vs. primary-archive audit (`verify_paper_ci.py`):**

- **Recomputed independently from scratch in pure Python stdlib:**
  - *Package 398:* **100%** of `period` (all `9` $`w`$ rows, interior roots $`m_*`$, `drift`, and all `edge` checks via 50-digit `decimal.Decimal` AGM elliptic integrals and Brent root-finding), **100%** of `density` (`n = 16, 32` sixth-order `six` and four-polarization `pol` via 60-digit `decimal.Decimal` Taylor arithmetic), and **100%** of `radial` (`R = 16, 21`, $`c = 0, 0.001, 0.00025`$ via pure-stdlib RK4 BVP shooting and Simpson quadrature).
  - *Package 399:* **100%** of `trial` (`n = 1024, 2048` non-stationary corrugation counterexample via 64-node Gauss–Legendre and midpoint quadrature), plus independent 8-node Gauss–Legendre area-integral recomputation for both equal-charge `pair` records and all algebraic `width`/`mixture`/`detuning` identities.
  - *Package 400:* **100%** of exact algebraic stress/inertia/reciprocity/budget identities across all `6` meshes (`cut`, `vol`, `tilt - rigid`, `inertia/E`, `1.52*charge - work`, `kap*count`, `ratio`, and the fixed-density sign reversal $`(\omega Q - l\mathcal{P})/l > 0`$).
  - *Package 401:* **100%** of `probes` (all `8` rows across $`m = 2, 3`$, $`\kappa = \pm 0.7`$, $`n = 112, 180`$: exact `4×4` Lorentzian determinant 5-point finite differences at `0.001, 0.0005` plus all three Gauss–Legendre integrals `three`, `four`, `five`).
  - *Package 402:* **100%** of `cells` for all `14` meshes with $`N \le 128`$ ($`b = 1, 1.005, 1.02, 1.1, 2, 4, 8`$: exact theta-series moments $`u, v_4, m_X, m_Z, h_X, h_Z`$, `quarter` symmetry check, 5-point conformal `jet` derivatives, and quadratic-pencil `rates`), plus **100%** of `q2` and the exact analytical/matrix-exponential equal-budget slow-time cycle `samples` and the exact first-run SHA-256 audit (`9d7f2f0a...`).
  - *Package 403:* **100%** bit-for-bit recomputation of the entire `128×128` pure-integer (`S = 10^{54}`, `P = 10^{24}`) moment certificate `certificate` (`sum` and `lower`), **100%** of the exact integer `certify` inequalities, and **100%** of the `N = 32` `rows` ($`d = 0, 1`$) $`8 \times 8`$ matrices and eigenvalue `tests`.
  - *Package 404:* **100%** of the pure-integer rational-interval `Box` certificate (`s_0, B_raw, B_a, B_Q` brackets), **100%** of `cases` at `N = 32` (`coeff`, `relax`, and all `5` direct nonlinear `trials`), and **100%** of `paths` (`r_0 = 0.5, 2`: 64-node Gauss–Legendre exact `period` quadratures and pure-stdlib Dormand–Prince RK5(4) trajectories over two full periods matching all `129` states).
  - *Package 405:* **100%** of `rows` integral quantities (`length`, `stiff`, `mass`, `weighted`, `upper`) and 5-point `variations` across all `14` rows (`n = 80, 160`), **100%** of `shift` and `normal` shooting eigenvalues and Rayleigh integrals on all `7` coarse (`n = 80`) rows via pure-stdlib Dormand–Prince + Brent shooting, and **100%** of `releases` (`n = 256, 512`, `c = 0, 1` matched-energy Brent root-finding, pressure difference, and centre acceleration).
- **Audited directly against archived `raw/data.json`:** the radial-cosine finite-element Newton/Galerkin `base`, `mode`, `fd`, `pair`, and `other` solutions of Package 399 and Package 400; the `21` radial Chebyshev-FEM `levels` and `4` `zeros` roots of Package 401; the fine `b = 8, N = 256` cell row of Package 402; the fine `N = 64` `rows` of Package 403; the `224×224` integer sums and fine `N = 64` `cases` of Package 404; and the fine `n = 160` shooting `rows` of Package 405.

> [Line omitted in this extract.]

---

<a id="p398"></a>
## 2. Package 398: Amplitude-Free Rotating-Meridian Period Bound, Critical-Band Cycles, and Reflection Protection

### 2.1 Tier I — Exact Continuum Theorems (Package 398 `PERIOD.md`, `CROSS.md`, `LOCK.md`, `EDGE.md`, `REJECTED.md`)

On the prescribed cylinder $`S^1_{x,l} \times \mathbb{R}^2_y`$ ($`l = 2\pi/k`$, $`r = \lvert y\rvert`$), take $`\omega > 0`$, $`w = \omega^2 > 0`$ (reversing $`\omega`$ reverses charge $`Q`$), and smooth finite-work localized rotating meridians with uniform decay $`\theta \to 0`$ as $`r \to \infty`$ and $`D > 0`$:

```math
N = (\sin\theta\cos\omega t,\, \sin\theta\sin\omega t,\, \cos\theta), \qquad \theta(x + l/2, y) = -\theta(x, y).
```

Set $`A = 1 - w\sin^2\theta`$, $`B = 1 + \theta_x^2`$, $`C = \lvert\nabla_y\theta\rvert^2`$, so $`D = A(B + C)`$. In **this section only**, angle brackets $`\langle\cdot\rangle`$ denote the $`x`$-average over $`[0, l]`$, and $`E, Q, F`$ are normalized **per unit $`x`$-length**:

```math
F = E - \omega Q = \int_{\mathbb{R}^2}\bigl\langle\sqrt{A(B+C)} - 1\bigr\rangle\,d^2y, \qquad Q = \int_{\mathbb{R}^2}\bigl\langle\omega\sin^2\theta\sqrt{(B+C)/A}\bigr\rangle\,d^2y,
```

with energy density $`\sqrt{(B+C)/A} - 1`$ and exact stationarity $`\delta F/\delta\theta = 0`$ (the azimuthal equation holds identically).

**Theorem 2.1 (Amplitude-Free Section Period Bound and Critical-Band Exact Cycles).**
1. *(Transverse virial and radial monotonicity.)* Transverse scaling $`\theta(x, y/\sqrt{s})`$ yields at $`s = 1`$
   ```math
   0 = F_s = \int_{\mathbb{R}^2}\left\langle \sqrt{AB} - 1 + \sqrt{AB}\,\frac{(\sqrt{1 + C/B} - 1)^2}{2\sqrt{1 + C/B}}\right\rangle d^2y.
   ```
   Since $`C \not\equiv 0`$ for any nontrivial localized profile, there exists at least one $`y`$ such that $`J(y) = \int_0^l \sqrt{AB}\,dx < l`$. For radial profiles, multiplying the Euler–Lagrange equation by $`\theta_r`$ and averaging over $`x`$ yields $`H(r) = 1 - \langle\sqrt{A}\,B/\sqrt{B + \theta_r^2}\rangle`$ with $`H'(r) = -r^{-1}\langle\sqrt{A}\,\theta_r^2/\sqrt{B + \theta_r^2}\rangle \le 0`$ and $`H(\infty) = 0`$, forcing $`H(0) = 1 - J(0)/l > 0`$ so the deficit necessarily occurs on the axis $`r = 0`$.
2. *(Sharp amplitude-free necessary period bound.)* Folding $`f = \arcsin(\sin\theta)`$ preserves antisymmetry and $`J`$. Writing $`a = \max\lvert f\rvert`$, $`m = \sin^2 a \in (0, 1]`$ ($`wm < 1`$), and $`p = \sqrt{1 - wm}`$, Cauchy–Schwarz gives $`J \ge lp + \int \sqrt{A - p^2}\,\lvert f_x\rvert\,dx \ge lp + B_0(m)`$ with $`B_0(m) = 4\omega\int_0^a \sqrt{m - \sin^2 u}\,du`$. Hence $`J < l`$ requires the strict bound
   ```math
   l > l_*(w) = \inf_{0 < m < \min(1, 1/w)} L(m), \qquad L(m) = \frac{B_0(m)}{1 - p} = \frac{4(1 + p)}{\omega}\int_0^{\pi/2}\frac{\cos^2 v}{\sqrt{1 - m\sin^2 v}}\,dv.
   ```
   With $`T(m) = 4p K(m)/\omega`$ ($`K(m) = \int_0^{\pi/2}(1 - m\sin^2 v)^{-1/2}\,dv`$), exact differentiation gives $`B_0'(m) = (-p'(m))T(m)`$, so $`L(m)`$ is the $`(-p')`$-weighted average of $`T`$ on $`[0, m]`$, and $`\mathrm{sgn}\,T'(m) = \mathrm{sgn}\int_0^{\pi/2}(\sin^2 v - w)(1 - m\sin^2 v)^{-3/2}\,dv`$:
   - For $`0 < w \le 1/2`$, $`T'`$ is strictly positive, $`l_*(w) = 2\pi/\omega`$, and **no nontrivial localized profile of any amplitude exists for $`k \ge \lvert\omega\rvert`$** (without asserting non-existence for $`k < \lvert\omega\rvert`$).
   - For $`1/2 < w < 1`$, $`L`$ attains a unique interior minimum $`m_*(w) \in (0, 1)`$ where $`T(m_*) = L(m_*) = l_*(w) < 2\pi/\omega`$.
   - For $`w \ge 1`$, $`T`$ decreases strictly and $`l_*(w) = B_0(1/w)`$ as $`p \downarrow 0`$ (with $`l_*(1) = 4`$, the boundary $`D = 0`$ itself excluded).
   Conversely, $`l > l_*(w)`$ is both necessary and sufficient for existence of a smooth antisymmetric section with $`J < l`$ (constructed by inserting two equal pauses of total length $`l - T`$ at opposite extrema and smoothing).
3. *(Critical-band expansion and edge separation at $`c = 1`$.)* Setting $`\mu = w - 1/2 \downarrow 0`$, expanding $`L(m)`$ at $`m = O(\mu)`$ yields
   ```math
   \frac{\omega L(m)}{2\pi} = 1 - \frac{\mu m}{4} + \frac{m^2}{64} - \frac{3\mu m^2}{32} + \frac{13 m^3}{1024} + O(\mu^4), \qquad m_* = 8\mu + O(\mu^2), \qquad \left(\frac{2\pi}{l_*}\right)^2 - w = \mu^2 + \frac{3}{2}\mu^3 + O(\mu^4).
   ```
   Under the joint scaling $`k^2 = w + c\mu^2`$, every fixed $`c > 1`$ is strictly excluded for all sufficiently small $`\mu > 0`$ (at any amplitude); at the boundary $`c = 1`$, the positive $`+\frac{3}{2}\mu^3`$ shift permits a negative-cost section even though the localized finite-scale envelope below has no solution there (separating the section test from finite-scale profile existence).
4. *(Exact relative-cycle branch across $`0 < c < 1`$.)* For every fixed $`0 < c < 1`$, rescaling $`u = kx`$, $`Y = \mu y`$, $`\theta = \sqrt{\mu}[a(Y)\cos u + \mu b(u, Y)]`$ ($`b \perp \cos u`$) and eliminating higher harmonics yields the mandatory third harmonic $`b_3 = -a^3/48 + O(\mu)`$ (lowering the $`O(\mu^3)`$ sixth-order coefficient from $`1/128 - 1/288 = 5/1152`$ to $`1/256`$) and the leading radial cubic–quintic PDE
   ```math
   -\Delta_Y a = g(a), \qquad g(z) = -cz + \frac{z^3}{2} - \frac{3z^5}{64}, \qquad G(z) = \int_0^z g = \frac{z^2}{2}\Bigl[1 - c - \frac{(z^2 - 8)^2}{64}\Bigr].
   ```
   Constrained minimization of $`\frac{1}{2}\int\lvert\nabla a\rvert^2`$ on $`\int G \ge 0`$ via symmetric decreasing rearrangement yields a smooth strictly decreasing positive radial ground state $`a(Y) > 0`$ for every $`0 < c < 1`$; a Wronskian comparison with $`h = r a' + \beta a`$ rules out radial zero modes of $`L = -\Delta - g'(a)`$ without assuming profile uniqueness. Contraction on $`H^s`$ ($`s > 4`$) for higher harmonics and implicit-function inversion on the first harmonic lift $`a`$ to an exact smooth localized finite-work rotating cycle $`a_\mu = a + O(\mu)`$ of $`\mathcal{L}_0`$ for sufficiently small $`\mu > 0`$ (depending on $`c`$), with $`D = 1 + O(\mu) > 0`$, $`Q = \frac{\omega}{2\mu}\int a^2 + O(1)`$, $`E = \omega Q + O(\mu)`$, and transverse width scaling as $`O(1/\mu)`$.

**Theorem 2.2 (Conditional Orbital Stability Under Half-Period Shift $`S`$ or Target-Flip Reflection $`B`$).**
Define two dynamically invariant symmetry classes on the phase state $`X = (N, \Pi)`$:

```math
S:\quad X(x + l/2, y) = R_3(\pi) X(x, y), \qquad B:\quad X(l/2 - x, y) = R_3(\pi) X(x, y).
```

Class $`B`$ breaks half-period shift $`S`$ by admitting arbitrary smooth localized **even sine harmonics** (such as $`\sin(2kx)\chi(y)`$) while eliminating the $`x`$-zero mode nonlinearly for all time without external boundary walls.

1. *(Fixed-$`k`$ charge slope at small $`c`$.)* Rescaling $`a = \sqrt{2c}\,U_c(\sqrt{c} Y)`$ gives $`-\Delta U_c + U_c - U_c^3 + \frac{3c}{16}U_c^5 = 0`$ and $`M(c) = \int a^2 = 2\int U_c^2`$, continuing smoothly from the $`d = 2`$ Townes ground state $`U`$ of Paper XCIX §9 with $`M'(0) = \frac{1}{4}\int U^6 > 0`$. Holding $`k`$ fixed yields
   ```math
   \left.\frac{dc}{d\omega}\right|_k = -\frac{2\omega}{\mu^2} - \frac{4c\omega}{\mu}, \qquad \left.\frac{dQ}{d\omega}\right|_k = -\frac{\omega^2 M'(c)}{\mu^3} + O_c(\mu^{-2}) < 0.
   ```
2. *(Full four-polarization limit and conditional orbital bound.)* Taking first $`\mu \downarrow 0`$ and then $`c \downarrow 0`$ on the four low-mode tangent components $`(d_1, d_2, e_1, e_2)`$ ($`e = 0`$ in class $`B`$) reduces the normalized Hessian $`(E - \omega Q)''`$ to $`(-\Delta_Z + 1 - 3U^2,\, -\Delta_Z + 1 - U^2,\, -\Delta_Z + 1 - U^2,\, -\Delta_Z + 1 + U^2)`$ with form error $`(O(c) + O_c(\mu))\lVert v\rVert_{H^1_Z}^2`$. Hence, for sufficiently small fixed $`c > 0`$ and then sufficiently small $`\mu > 0`$, in **each** of classes $`S`$ and $`B`$, the full phase-space Hessian has Morse index $`1`$ and exact symmetry kernel (transverse translations and global phase in $`B`$, plus $`x`$-translation in $`S`$): linear perturbations are uniformly bounded in energy norm modulo symmetry generators, and smooth nonlinear solutions obey conditional $`H^1 \times L^2`$ orbital stability while remaining in a small $`C^1 \times C^0`$ tube. Moreover, inside class $`B`$, eliminating higher harmonics locally reduces the two low-mode operators at any fixed $`0 < c < 1`$ to $`-\Delta_Y - g'(a)`$ and $`-\Delta_Y - g(a)/a`$, so $`M'(c) > 0`$ suffices at any fixed $`0 < c < 1`$ and small $`\mu > 0`$ (the same extension to $`B`$ also applies on the positive-slope interval established in Paper XCIX §9).
3. *(Obstruction without both symmetries.)* Dropping both $`S`$ and $`B`$ admits arbitrarily wide distant $`x`$-zero-mode patches on which the reduced form approaches $`\int(\lvert\nabla_y v\rvert^2 - w\lvert v\rvert^2)`$ with infinite negative index even under fixed $`Q`$, barring this energy-Lyapunov method without proving dynamical decay (nor establishing uniformity of Paper C / Package 390 radiative estimates in the joint critical limit). $`\square`$

### 2.2 Tier II — Verified Numerical Certificates (Package 398 `raw/data.json`, Tables 1–3)

All `9` `period` rows (interior minima and exterior monotonicity edges), both `density` grids (`n = 16, 32` via 60-digit `Decimal`), and all `6` `radial` BVP rows (`R = 16, 21`) are recomputed independently from scratch in pure Python stdlib.

**Table 1 (Package 398 — Minimum Section Period $`l_*(\omega^2)`$, Critical Amplitude $`m_*`$, and Drift Limit Across $`\mu = \omega^2 - 1/2`$ (`period`)).**
*All `9` tested $`w \in \{0.3, 0.5, 0.6, 0.53, 0.51, 0.503, 0.501, 1.0, 1.4\}`$ verify strict exterior monotonicity; the `5` interior minima ($`1/2 < w < 1`$) approach $`m_*/\mu \to 8`$ and $`[(2\pi/l_*)^2 - w]/\mu^2 \to 1`$ (with $`+\frac{3}{2}\mu`$ shift `1.001501834` at $`\mu = 0.001`$). Audit maxima (`packet_398/raw/data.json`, 50-digit AGM elliptic reference): `T` $`\le 1.777 \times 10^{-15}`$, `L` $`\le 2.008 \times 10^{-13}`$, `root` $`\le 1.493 \times 10^{-13}`$, `drift` $`\le 1.832 \times 10^{-8}`$, `amplitude limit` $`\le 2.992 \times 10^{-2}`$, `cutoff limit` $`\le 1.502 \times 10^{-3}`$.*

| $`\mu = w - 1/2`$ | $`m_*`$ | $`l_*`$ | $`m_*/\mu`$ | $`[(2\pi/l_*)^2 - w]/\mu^2`$ |
|---:|---:|---:|---:|---:|
| `0.1` | `0.5651152759` | `8.033499993` | `5.651152759` | `1.171642457` |
| `0.03` | `0.2150389184` | `8.622958765` | `7.167963946` | `1.046716525` |
| `0.01` | `0.07707908993` | `8.797343713` | `7.707908993` | `1.015184322` |
| `0.003` | `0.02373217129` | `8.859148325` | `7.910723762` | `1.004516395` |
| `0.001` | `0.007970080738` | `8.876884544` | `7.970080738` | `1.001501834` |

**Table 2 (Package 398 — Direct Determinantal Sixth-Order Coefficients (`six`) and Four-Polarization Hessian Ratios (`pol`) at $`n = 16, 32`$ (`density`)).**
*Exact analytic targets: without third harmonic $`1/128 - 1/288 = 5/1152 \approx 0.0043402777777778`$, with $`b_3 = -a^3/48`$ exact $`1/256 = 0.00390625`$, and polarization ratios $`(-3, -1, -1, +1)`$ at $`w = 0.8`$. Audit maxima (`packet_398/raw/data.json`): `six` $`\le 7.867 \times 10^{-16}`$, `angular` `0` (exact), `pol` $`\le 5.009 \times 10^{-11}`$.*

| Nodes $`n`$ | Sixth-Order ($`b_3 = 0`$) | Sixth-Order ($`b_3 = -a^3/48`$) | $`d_1`$ Ratio | $`d_2`$ Ratio | $`e_1`$ Ratio | $`e_2`$ Ratio |
|---:|---:|---:|---:|---:|---:|---:|
| `16` | `0.004340277777777` | `0.0039062499999993` | `-3.00000000005` | `-1.00000000005` | `-1.00000000005` | `0.99999999995` |
| `32` | `0.004340277777777` | `0.0039062499999993` | `-3.00000000005` | `-1.00000000005` | `-1.00000000005` | `0.99999999995` |

**Table 3 (Package 398 — Radial BVP $`-\Delta U_c + U_c - U_c^3 + (3c/16)U_c^5 = 0`$ Mass $`M(c)`$ and Analytic Slope $`M'(c)`$ Across $`R = 16, 21`$ (`radial`)).**
*Direct finite differences $`[M(c) - M(0)]/c`$ equal `17.789280487` ($`c = 0.001`$) and `17.774848101` ($`c = 0.00025`$) at $`R = 21`$, converging to $`M'(0) = \frac{1}{4}\int U^6 \approx 17.770042884`$. Audit maxima (`packet_398/raw/data.json`): `radius` $`\le 2.530 \times 10^{-11}`$, `slope 1` $`\le 1.083 \times 10^{-3}`$, `slope 2` $`\le 2.705 \times 10^{-4}`$.*

| Radius $`R`$ | $`c`$ | Peak $`U_c(0)`$ | Mass $`M(c) = 2\int U_c^2`$ | Slope $`\frac{1}{4}\int U_c^6`$ | Max RMS Residual |
|---:|---:|---:|---:|---:|---:|
| `16` | `0` | `2.206200865` | `23.401793049` | `17.770042884` | `1.96387e-08` |
| `16` | `0.001` | `2.206472973` | `23.419582329` | `17.79569673` | `1.96891e-08` |
| `16` | `0.00025` | `2.206268875` | `23.406236761` | `17.776450069` | `1.96409e-08` |
| `21` | `0` | `2.206200865` | `23.401793049` | `17.770042884` | `1.99427e-08` |
| `21` | `0.001` | `2.206472973` | `23.419582329` | `17.795696731` | `1.9957e-08` |
| `21` | `0.00025` | `2.206268875` | `23.406236761` | `17.77645007` | `1.99462e-08` |

---

<a id="p399"></a>
## 3. Package 399: Exact Charge Comparison, Fixed-Charge Real Growth Criterion, and Equal-Charge Reversal

### 3.1 Tier I — Exact Continuum Theorems (Package 399 `CHARGE.md`, `RESPONSE.md`, `MIX.md`, `PAIR.md`, `REJECTED.md`)

Keeping the cylinder geometry $`S^1_{x,l} \times \mathbb{R}^2_y`$ ($`l = 2\pi/k`$) and rotating-meridian ansatz of §2, **in Sections 3 and 4 all integrals $`\int`$ cover the entire period $`l`$ and $`\mathbb{R}^2_y`$, so $`E, Q, F`$ are larger by factor $`l`$ than the per-unit-length quantities of §2**. Assume $`\omega > 0`$, $`w = \omega^2`$, $`\lvert\theta\rvert < \pi/2`$ (forced by continuity and $`D > 0`$ when $`w \ge 1`$), sufficient spatial decay, and $`D`$ bounded away from zero. Define locally $`S = \sin^2\theta`$, $`f = \sqrt{1 - wS}`$, $`W = \sqrt{1 + \lvert\nabla\theta\rvert^2}`$, and $`p = f/W`$, so $`D = f^2 W^2`$ and

```math
E = \int\Bigl(\frac{1}{p} - 1\Bigr), \qquad Q = \omega\int \frac{S}{p}, \qquad F = E - \omega Q = \int(fW - 1), \qquad R = F_\theta = -\mathrm{div}(p\nabla\theta) - \frac{w\sin\theta\cos\theta}{p}.
```

Note that $`\mathrm{div}(\nabla\theta/W) = (f'/f)/W - R/f`$ (primes on functions of $`\theta`$ denote derivatives with respect to $`\theta`$).

**Theorem 3.1 (Exact Charge Identities, Ordered-Profile Monotonicity, and Non-Stationary Counterexample).**
1. *(Three exact solution diagnostics.)* On every smooth exact solution ($`R = 0`$) in the cap $`\lvert\theta\rvert < \pi/2`$, multiplying $`R = 0`$ by $`\tan\theta`$ gives $`\omega Q = \int p\sec^2\theta\,\lvert\nabla\theta\rvert^2`$, two-dimensional transverse area scaling gives $`E - \omega Q = \frac{1}{2}\int p\lvert\nabla_y\theta\rvert^2 > 0`$ (for nontrivial profiles), and wherever $`\sin\theta\cos\theta \neq 0`$ the frequency squared is locally recoverable as $`w = d/(1 + Sd)`$ with $`d = -W\,\mathrm{div}(\nabla\theta/W)/(\sin\theta\cos\theta)`$ (which must be spatially constant on any stationary profile, while leaving $`\mathrm{sgn}\,\omega`$ undetermined without velocity data).
2. *(Exact ordered-profile comparison.)* Let $`u`$ be an exact solution ($`R(u) = 0`$) on a positive nodal strip between common zero planes, and let $`v \ge 0`$ be any smooth profile in the cap on the same strip with identical boundary zeros. Setting $`V(z) = \sin^2 z / \sqrt{1 - w\sin^2 z}`$ and $`J(z) = \int_0^z V(s)\,ds`$, integration by parts via $`R(u) = 0`$ yields
   ```math
   \frac{Q(v) - Q(u)}{\omega} = \int \frac{V(v) - V(u) - (f'/f)(u)[J(v) - J(u)]}{W_u} + \int V(v)\left[W_v - \frac{1 + \nabla u\cdot\nabla v}{W_u}\right].
   ```
   Because $`V`$ and $`J`$ are strictly increasing, $`f'/f \le 0`$, and the second bracket is nonnegative by Cauchy–Schwarz, **every nontrivial upper perturbation $`v \ge u`$ strictly increases $`Q`$, even if it flattens gradients** (and any two distinct exact solutions of equal $`Q`$ and $`\omega`$ with matched nodes must intersect). Combining with $`d_0 = \partial_\omega Q\rvert_\theta = \int S W/f^3 > 0`$ extends monotonicity to higher frequencies $`\omega_v \ge \omega_u`$.
3. *(Failure without lower-profile stationarity.)* Dropping $`R(u) = 0`$ breaks order monotonicity: for $`t = 0.22\,e^{-r^2}\cos(kx)`$, the corrugated profiles $`u_j = t[1 + 0.4\cos(jkx)]`$ ($`4 \mid j`$) satisfy $`\lvert u_j\rvert < v = 1.5\,t`$ everywhere nonzero yet $`W(u_j) \ge c_1 j\lvert\sin(jkx)\rvert - c_2`$ on a fixed inner disk, forcing $`Q(u_j) \to +\infty`$ above $`Q(v)`$ while remaining smooth finite-work initial data with $`D > 0`$.

**Theorem 3.2 (Full Two-Component Real-Growth Criterion, Charge-Preserving Mixed Descent, and Equal-Charge Energy Area).**
Work on the single positive nodal strip $`-l/4 < x < l/4`$ ($`\theta > 0`$ inside, $`\theta = 0`$ on the boundary, extended by reflection symmetry $`B`$ of Theorem 2.2) with $`k > \omega > 0`$, smooth bounded coefficients, and uniform decay. With $`G = I - \nabla\theta\otimes\nabla\theta/W^2`$, $`s = \sin\theta`$, and $`b = \omega\sin(2\theta)/(W f^3)`$, the full linearized determinantal equations for meridional ($`h`$) and unit azimuthal ($`z = s\,\delta\varphi`$) tangent variations are

```math
M_1 h_{tt} - C z_t + L h = 0, \qquad M_2 z_{tt} + C h_t + P z = 0,
```

where $`L = -\mathrm{div}(p G\nabla) + p(\log f)''`$ ($`(\log f)'' = -w[1 + (w-2)S]/f^4`$), $`P = -\mathrm{div}(G\nabla/p) + [(w-1)\lvert\nabla\theta\rvert^2 - w\cos^2\theta]/(W f^3)`$ (whose Dirichlet form equals $`\int(S/p)\nabla(z/s)\cdot G\nabla(z/s) \ge 0`$ with simple kernel $`\mathbb{R} s`$), $`M_1 = 1/(W f)`$, $`M_2 = W/f^3`$, and $`C = 2\omega\cos\theta/(W f^3)`$ ($`C s = b`$, $`(s, M_2 s) = d_0`$).

1. *(Exact real-growth spectral theorem.)* Eliminating $`z`$ for $`e^{\lambda t}`$ ($`\lambda > 0`$, $`\tau = \lambda^2`$) yields the self-adjoint operator family
   ```math
   K(\tau) = L + \tau M_1 + C\,\tau(P + \tau M_2)^{-1} C, \qquad \lim_{\tau\downarrow 0} K(\tau) = L_Q = L + \frac{b\otimes b}{d_0},
   ```
   converging in operator norm because $`P \ge 0`$ has simple kernel $`s`$ separated from its essential spectrum ($`\ge k^2 - w > 0`$). Since $`K(\tau)`$ is strictly increasing in $`\tau`$ and positive at large $`\tau`$, **every strictly negative eigenvalue of $`L_Q`$ crosses zero at a unique $`\tau > 0`$, producing a genuine finite-energy localized real growing eigenmode $`(h, z)`$ with zero linearized charge excess** (remaining a particular linear growing mode of the unrestricted PDE even if $`B`$ is later lifted, whereas absence of growth in $`B`$ does not transfer outside $`B`$). When $`L`$ has no extra kernel beyond translations, Sylvester's inertia identity gives $`n_-(L_Q) + 1 = n_-(L) + \mathbf{1}_{Q' > 0}`$ ($`Q' = dQ/d\omega = d_0 + (b, L^{-1} b)`$ at fixed $`k`$).
2. *(Explicit area scaling and charge-preserving mixed descent without inverting $`L`$.)* For pure transverse area scaling $`h = -\frac{1}{2}y\cdot\nabla_y\theta`$,
   ```math
   (h, L h) = -D_s = -\int \frac{f\lvert\nabla_y\theta\rvert^4}{4 W^3} < 0, \qquad q_s = (b, h) = \omega\int\frac{S(W - \lvert\nabla_y\theta\rvert^2/(2W))}{f} > 0, \qquad (h, L_Q h) = -D_s + \frac{q_s^2}{d_0}.
   ```
   Along any smooth branch of exact solutions ($`L\theta_\omega = b`$, $`dE/d\omega = \omega Q'`$), compensating the frequency step by transverse area scaling preserves $`Q`$ along $`v = \theta_\omega - (Q'/q_s)h`$ and gives
   ```math
   (v, L_Q v) = -Q' - D_s\left(\frac{Q'}{q_s}\right)^2.
   ```
   Consequently, **$`Q' > 0`$ unconditionally implies $`(v, L_Q v) < 0`$ and hence real linear exponential growth in class $`B`$ without computing $`n_-(L)`$**, even when pure area scaling is strictly stabilizing ($`(h, L_Q h) > 0`$). Likewise $`Q' < -q_s^2/D_s`$ also forces instability. For a strictly radially and $`x`$-monotone even profile on $`[0, l/4]`$, $`n_-(L)`$ reduces to radial $`x`$-even variations because $`-\theta_r > 0`$ ($`m = 1`$) and $`-\theta_x > 0`$ (half-strip odd sector) certify nonnegativity of all remaining sectors.
3. *(Equal-charge energy area identity.)* If two frequencies $`\omega_a < \omega_b`$ on one smooth fixed-$`k`$ branch share the same total charge $`Q_*`$, then $`F_\omega = -Q`$ yields
   ```math
   E_b - E_a = \int_{\omega_a}^{\omega_b}\bigl(Q_* - Q(\omega)\bigr)\,d\omega,
   ```
   so if $`Q(\omega) > Q_*`$ throughout $`(\omega_a, \omega_b)`$, the higher-frequency state carries strictly lower energy $`E_b < E_a`$. $`\square`$

### 3.2 Tier II — Verified Numerical Certificates (Package 399 `raw/data.json`, Tables 4–8)

All `8` `trial` corrugation quadrature values (`n = 1024, 2048`), both 8-node Gauss–Legendre `pair` area integrals, and all algebraic identities (`width`, `mixture`, `detuning`) are recomputed independently in pure Python stdlib; the radial-cosine finite-element `base`, `mode`, `fd`, `pair`, and `other` solutions are audited directly against `packet_399/raw/data.json` (**numerical status only**: truncated radial-cosine meshes do not certify continuum existence at $`k = \pi/2, \omega = 1.52`$ or unrestricted stability of the second state $`\omega_2`$).

**Table 4 (Package 399 — Control Profile at $`k = \pi/2, l = 4, \omega = 1.52`$ Across Eight Radial-Cosine Meshes (`base`)).**
*On the finest mesh `(5, 36, 12)`: $`\theta(0, 0) \approx 0.4272158823`$, $`\min D \approx 0.6044173794`$, frozen slope $`d_0 \approx 5.885832098`$, free slope $`Q' \approx +2.702551772`$ (central FD at $`h = 0.0001`$: `2.702572780`). Audit maxima (`packet_399/raw/data.json`): `Newton` $`\le 2.690 \times 10^{-14}`$, `charge gradient` $`\le 4.196 \times 10^{-5}`$, `qgrad` $`\le 2.319 \times 10^{-8}`$, `qvir` $`\le 4.235 \times 10^{-7}`$, `L inverse` $`\le 1.756 \times 10^{-4}`$, `width` `0` (exact), `mixture` $`\le 3.769 \times 10^{-16}`$, `edge Q` $`\le 2.004 \times 10^{-7}`$, `edge slope` $`\le 1.065 \times 10^{-4}`$, `cosines Q` $`\le 2.221 \times 10^{-16}`$, `cosines slope` $`\le 4.399 \times 10^{-12}`$, `radial Q` $`\le 7.075 \times 10^{-7}`$, `radial slope` $`\le 2.686 \times 10^{-4}`$, `fixed profile` $`\le 1.621 \times 10^{-8}`$, `slope FD` $`\le 1.244 \times 10^{-4}`$, `work FD` $`\le 4.443 \times 10^{-6}`$.*

| $`n`$ | Elements | $`R_\sigma`$ | $`Q`$ | $`Q'`$ | Lowest $`L`$ | Lowest $`L_Q`$ | Area Cost $`(h, L_Q h)`$ | Mixed Cost $`(v, L_Q v)`$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `3` | `10` | `10` | `7.715956837` | `2.619060219` | `-0.9792298463` | `-0.008475156376` | `10.04750787` | `-2.619196238` |
| `5` | `16` | `12` | `7.715871512` | `2.712955139` | `-0.9795740932` | `-0.008778768877` | `10.04737087` | `-2.713101103` |
| `7` | `22` | `14` | `7.715880101` | `2.701395346` | `-0.9795263732` | `-0.008741332391` | `10.04740344` | `-2.701540098` |
| `5` | `20` | `10` | `7.715818388` | `2.699431162` | `-0.9795242301` | `-0.008735232312` | `10.04731316` | `-2.699575723` |
| `5` | `24` | `12` | `7.715819934` | `2.699718475` | `-0.9795241744` | `-0.008736036534` | `10.04731552` | `-2.699863067` |
| `7` | `24` | `12` | `7.715819934` | `2.699718475` | `-0.9795241744` | `-0.008736036534` | `10.04731552` | `-2.699863067` |
| `5` | `30` | `12` | `7.71579294` | `2.701826097` | `-0.9795343941` | `-0.008742911544` | `10.04727266` | `-2.701970918` |
| `5` | `36` | `12` | `7.715787481` | `2.702551772` | `-0.9795376141` | `-0.008745270519` | `10.04726375` | `-2.70269667` |

**Table 5 (Package 399 — Two-Component Real Growing Eigenmode $`\lambda > 0`$ at $`k = \pi/2, \omega = 1.52`$ Across Seven Meshes (`mode`)).**
*Normalized to $`h(0, 0) = 1`$, increasing central amplitude shrinks the half-work median radius (`direction < 0`). Audit maxima (`packet_399/raw/data.json`): `phase ratio` $`\le 4.471 \times 10^{-3}`$, `pencil` $`\le 2.498 \times 10^{-11}`$, `charge` $`\le 2.576 \times 10^{-4}`$, `energy` $`\le 2.575 \times 10^{-4}`$, `edge growth` $`\le 2.221 \times 10^{-5}`$, `edge direction` $`\le 4.006 \times 10^{-7}`$, `cosines growth` $`\le 8.823 \times 10^{-10}`$, `cosines direction` $`\le 4.110 \times 10^{-8}`$, `radial growth` $`\le 2.672 \times 10^{-4}`$, `radial direction` $`\le 5.676 \times 10^{-4}`$.*

| $`n`$ | Elements | $`R_\sigma`$ | Phase Zero Shift | Growth $`\lambda`$ | Linear $`Q`$ Balance | Linear $`E`$ Balance | Median Radius | $`\delta`$ Median |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `5` | `16` | `12` | `1.236049813e-06` | `0.01662855319` | `0.000257521139` | `0.0002574850866` | `1.857221895` | `-4.293940646` |
| `7` | `22` | `14` | `1.524903157e-07` | `0.01651434269` | `3.269757367e-05` | `3.260217585e-05` | `1.857262578` | `-4.297449355` |
| `5` | `20` | `10` | `-1.107236381e-07` | `0.01648924967` | `2.323148972e-05` | `2.319493613e-05` | `1.857223365` | `-4.29202816` |
| `5` | `24` | `12` | `-1.107236991e-07` | `0.01648961583` | `2.323047897e-05` | `2.319392784e-05` | `1.857223709` | `-4.292029879` |
| `7` | `24` | `12` | `-1.10723475e-07` | `0.01648961584` | `2.323043711e-05` | `2.319388604e-05` | `1.857223709` | `-4.292029703` |
| `5` | `30` | `12` | `-3.760824559e-08` | `0.01650154203` | `7.902537652e-06` | `7.901037236e-06` | `1.857227274` | `-4.287412802` |
| `5` | `36` | `12` | `-8.352548006e-09` | `0.01650595233` | `1.755067693e-06` | `1.755303735e-06` | `1.857225882` | `-4.284980709` |

**Table 6 (Package 399 — Equal-Charge Pair $`(\omega_1 = 1.52,\, \omega_2 \approx 1.53939)`$ and Area-Integral Energy Difference Across `30, 36` Radial Elements (`pair`)).**
*All `8` Gauss–Legendre interior quadrature nodes satisfy $`Q(\omega) > Q_*`$, confirming $`E_2 < E_1`$. At $`\omega_2 \approx 1.539391883`$, central peak is `0.3259971897` (vs. `0.4272158823` at $`\omega_1`$). Audit maxima (`packet_399/raw/data.json`): `pair Q` $`\le 1.031 \times 10^{-13}`$, `area` $`\le 1.675 \times 10^{-9}`$, `pair frequency` $`\le 2.374 \times 10^{-6}`$, `pair energy` $`\le 4.730 \times 10^{-4}`$.*

| Elements | $`\omega_2`$ | Shared $`Q`$ | $`E_1`$ | $`E_2`$ | $`E_2 - E_1`$ | Area Integral | $`Q'_2`$ | Lowest $`L_{Q,2}`$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `30` | `1.53938951` | `7.71579294` | `12.11818312` | `12.11803039` | `-0.000152723297` | `-0.0001527232967` | `-2.218721718` | `0.00280767702` |
| `36` | `1.539391883` | `7.715787481` | `12.11817479` | `12.11802199` | `-0.0001527955622` | `-0.000152795562` | `-2.219136535` | `0.002807790605` |

**Table 7 (Package 399 — Smaller-Detuning Branch Continuation at $`k = \pi/2`$ (`other`)).**
*Reducing detuning $`k^2 - \omega^2`$ by factors of `4` and `16` reverses $`Q'`$ strongly negative while $`d_0 = \partial_\omega Q\rvert_\theta > 0`$ stays positive. Audit maximum (`packet_399/raw/data.json`): `detuning` $`\le 4.441 \times 10^{-16}`$.*

| $`\omega`$ | Central Peak | $`Q`$ | Frozen $`d_0`$ | Free Slope $`Q'`$ | Lowest $`L_Q`$ |
|---:|---:|---:|---:|---:|---:|
| `1.558252491` | `0.2013679437` | `7.644983596` | `5.062036264` | `-5.081659973` | `0.001074199774` |
| `1.567669778` | `0.09954395093` | `7.592072347` | `4.87966439` | `-6.123881163` | `8.279353559e-05` |

**Table 8 (Package 399 — Non-Stationary Corrugated Profile Counterexample to Order-Preserving Charge Comparison (`trial`)).**
*Both corrugated profiles $`u_{48}, u_{192}`$ satisfy $`\lvert u_j\rvert < v = 1.5\,t`$ everywhere nonzero yet exceed $`Q(v)`$ strictly (`0.6788, 2.4195 > 0.5589`). Audit maximum (`packet_399/raw/data.json`): `trial grid` $`\le 3.712 \times 10^{-5}`$.*

| $`u`$-Nodes $`n`$ | Smooth $`Q(t)`$ | Corrugated $`Q(u_{48})`$ | Corrugated $`Q(u_{192})`$ | Upper $`Q(1.5\,t)`$ |
|---:|---:|---:|---:|---:|
| `1024` | `0.2385598594` | `0.6787936464` | `2.419606113` | `0.5589199333` |
| `2048` | `0.2385598594` | `0.6787936464` | `2.419516316` | `0.5589199333` |

---

<a id="p400"></a>
## 4. Package 400: Positive Nodal Longitudinal Pressure, Long-Wavelength Bending Instability, and Equal-Integral Bent Data

### 4.1 Tier I — Exact Continuum Theorems (Package 400 `CUT.md`, `BEND.md`, `BUDGET.md`, `EQUAL.md`, `REJECTED.md`)

Retain the cylinder $`S^1_{x,l} \times \mathbb{R}^2_y`$ ($`l = 2\pi/k`$), full-period normalization for $`E, Q, F`$, and local symbols $`f = \sqrt{1 - \omega^2\sin^2\theta}`$, $`W = \sqrt{1 + \lvert\nabla\theta\rvert^2}`$, $`p = f/W`$ of §3. Define the spatial stress tensor and section longitudinal pressure

```math
T_{ij} = p\,\theta_i\theta_j + \delta_{ij}(1 - fW), \qquad \mathcal{P} = \int_{\mathbb{R}^2} T_{xx}(x, y)\,d^2y.
```

**Theorem 4.1 (Nodal Pressure Positivity, Period-Variation Laws, and Normalization Sign Reversal).**
1. *(Exact section invariance and nodal positivity.)* Stationary balance $`\partial_i T_{ij} = 0`$ renders $`\mathcal{P}`$ strictly independent of $`x`$, while transverse virial integration $`\int \partial_i(y_a T_{ij}) = 0`$ gives $`\int p\theta_a^2 = F`$ for each transverse coordinate $`a \in \{y_1, y_2\}`$ and hence $`l\mathcal{P} = \int p\theta_x^2 - F = \int p(\theta_x^2 - \theta_a^2)`$. If there exists a common nodal plane $`\theta(x_*, y) = 0`$ (or a bounded-slope smooth periodic nodal graph $`x = X(y)`$ with outward normal $`n_x > 0`$) with nontrivial slope, then
   ```math
   \mathcal{P} = \int_{\mathbb{R}^2}\left(1 - \frac{1}{\sqrt{1 + \theta_x(x_*, y)^2}}\right)d^2y > 0 \qquad (\text{or } \int(1 - 1/\sqrt{1+\lvert\nabla_{x,y}\theta\rvert^2})\,d^2y \text{ on the graph}),
   ```
   and $`0 < l\mathcal{P}/E < 1`$ holds at all amplitudes because $`e - T_{xx} = 1/p + p(1 + \lvert\nabla_y\theta\rvert^2) - 2 \ge 0`$ is nontrivial.
2. *(Period thermodynamics and cap ordering.)* Rescaling $`u = x/l`$ along any smooth family of exact solutions yields
   ```math
   dF_{\mathrm{stat}} = -Q\,d\omega - \mathcal{P}\,dl, \qquad dE = \omega\,dQ - \mathcal{P}\,dl, \qquad \left.\frac{\partial Q}{\partial l}\right|_\omega = \left.\frac{\partial\mathcal{P}}{\partial\omega}\right|_l.
   ```
   Even at a fold in $`Q`$, stretching the profile and tuning $`\omega`$ at fixed $`Q`$ (possible by $`\partial_\omega Q\rvert_\theta > 0`$) produces a smooth zero-momentum comparison curve with $`dE/dl = -\mathcal{P} < 0`$. In the cap $`\lvert\theta\rvert < \pi/2`$, combining Theorem 3.1 with $`l\mathcal{P} = \int p\theta_x^2 - F`$ yields the sharper ordering
   ```math
   \omega Q - l\mathcal{P} = \int p\Bigl[\tan^2\theta\,\theta_x^2 + \bigl(\sec^2\theta + \tfrac{1}{2}\bigr)\lvert\nabla_y\theta\rvert^2\Bigr] > 0 \implies 0 < l\mathcal{P} < \omega Q < E.
   ```
   Consequently, holding **full period charge $`Q`$** fixed gives $`\partial_l E\rvert_Q = -\mathcal{P} < 0`$, holding **charge density $`\rho = Q/l`$** fixed reverses the period-energy derivative to $`\partial_l E\rvert_\rho = (\omega Q - l\mathcal{P})/l > 0`$, while the energy density $`e_{\mathrm{len}} = E/l`$ at fixed $`\rho`$ still satisfies $`\partial_l e_{\mathrm{len}}\rvert_\rho = -l^{-2}\int p\theta_x^2 < 0`$.

**Theorem 4.2 (Long-Wavelength Transverse Bending Instability and Equal-Integral Bent Preparations).**
1. *(Exact Bloch bending dispersion on an unchanged long cylinder.)* Take a radial half-period-antisymmetric exact solution ($`0 < \omega < k`$) repeated on a fixed cylinder of length $`nl`$ ($`n \in \mathbb{N}`$, unchanged metric and length), and consider first-azimuthal ($`\cos\phi = y_1/r`$) Bloch variations $`e^{\lambda t + i\kappa x}(h, z)`$ ($`\kappa = 2\pi/(nl)`$, with periodic factor $`(h,z)`$ half-period antisymmetric in $`x`$, without imposing boundary walls or reflection $`B`$ of §3). Assume in this sector at $`\kappa = 0`$ that $`\ker L = \mathbb{R}\theta_{y_1}`$ is simple and $`\ker P = \{0\}`$ (both hypotheses are **proved** on the exact small-amplitude branches of Paper XCIX §9 / Package 389 at $`k = 1`$ and Package 398 at small $`c`$ then $`\mu`$). Expanding $`K(\kappa, \tau) = L_\kappa + \tau M_1 + \tau C(P_\kappa + \tau M_2)^{-1}C`$ ($`\tau = \lambda^2`$) around $`u = \theta_{y_1}`$ using the exact rotational identity $`L(x\theta_{y_1} - y_1\theta_x) = 0`$ (so $`h = u + i\kappa v + O(\kappa^2 + \lvert\tau\rvert)`$ with $`v = -y_1\theta_x`$) and the exact transverse-boost identity $`P(y_1\sin\theta) = -C\theta_{y_1}/\omega`$ gives
   ```math
   (u, L_\kappa h) = \kappa^2\int p(\theta_{y_1}^2 - \theta_x^2) + O(\kappa^4) = -l\mathcal{P}\,\kappa^2 + O(\kappa^4), \qquad (u, M_1 u) + (C u, P^{-1} C u) = \int p\theta_{y_1}^2 + \omega Q = E,
   ```
   and therefore for every sufficiently large $`n`$ (in both transverse directions), a genuine localized real exponentially growing bending mode exists with
   ```math
   \lambda^2 = \frac{l\mathcal{P}}{E}\,\kappa^2 + O(\kappa^4), \qquad \kappa = \frac{2\pi}{nl}.
   ```
   Freezing section tilt ($`v = 0`$) retains only $`+\int A_{xx}\theta_{y_1}^2 > 0`$ and **inverts the sign**; replacing $`E`$ by $`F`$ drops the charge inertia $`\omega Q`$. On the small-amplitude branch of Paper XCIX §9 at fixed $`k`$ (strictly ordered limit $`\kappa \to 0`$ first, then $`\sigma \downarrow 0`$), $`\lim_{\sigma\downarrow 0}\lim_{\kappa\to 0}\lambda^2/\kappa^2 = 1`$.
2. *(Exact equal-integral finite-length bent data without spectral hypotheses.)* On $`nl`$ with **odd** $`n > 4`$ and $`\kappa = 4\pi/(nl)`$, define for $`0 \le \vartheta \le 1`$ (preparation parameter, denoted $`t`$ in `EQUAL.md`, renamed $`\vartheta`$ here to avoid collision with time) $`\theta_{\varepsilon,\vartheta} = \theta + \varepsilon[\cos(\kappa x)u - \vartheta\kappa\sin(\kappa x)v]`$ with purely azimuthal initial velocity tuned to match full $`Q`$. Exact period summation gives
   ```math
   \frac{2}{n}\left.\partial_\varepsilon^2 E\right|_0 = \kappa^2\bigl[D_1 - (2\vartheta - \vartheta^2)D_2\bigr] + \kappa^4\vartheta^2 D_3, \qquad D_2 - D_1 = l\mathcal{P} > 0,
   ```
   where $`D_1 = \int A_{xx}u^2 > 0`$, $`D_2 = \int A_{y_1 y_1}\theta_x^2`$, $`D_3 = \int A_{xx}v^2`$. Whenever $`\kappa^2 D_3 < l\mathcal{P}`$, the quadratic crosses zero simply on $`(0, 1)`$, so implicit-function continuation yields nontrivial bent initial data for all small $`\varepsilon \neq 0`$ matching total energy $`E`$, all three internal charge components, and zero spatial momentum identically to the straight solution. $`\square`$

### 4.2 Tier II — Verified Numerical Certificates (Package 400 `raw/data.json`, Tables 9–11)

All exact algebraic stress, inertia, reciprocity, and normalization-reversal identities are verified independently in pure Python stdlib; the six radial-cosine finite-element meshes and three Bloch wavelengths (`80, 160, 320` periods) at $`k = \pi/2, \omega = 1.52`$ are audited directly against `packet_400/raw/data.json` (**numerical status only** at that address; distinct from the radial instability of §3).

**Table 9 (Package 400 — Longitudinal Nodal Pressure $`\mathcal{P}`$, Volume Stress, Thermodynamic Derivatives, and Ratio $`l\mathcal{P}/E`$ at $`k = \pi/2, \omega = 1.52`$ (`price`)).**
*On the finest mesh `(3, 30, 12)`: rigid term `0.380`, tilt correction `-10.719`, net `-10.339`, fixed-density slope $`(\omega Q - l\mathcal{P})/l \approx +0.347`$ (reversed from $`-\mathcal{P} \approx -2.585`$). Audit maxima (`packet_400/raw/data.json`): `cut` $`\le 1.473 \times 10^{-6}`$, `inertia` $`\le 8.425 \times 10^{-7}`$, `bend` $`\le 1.449 \times 10^{-6}`$, `F` $`\le 3.704 \times 10^{-6}`$, `E` $`\le 1.466 \times 10^{-6}`$, `reciprocity` $`\le 8.422 \times 10^{-5}`$, `work` $`\le 2.235 \times 10^{-6}`$, `edge cut` $`\le 2.471 \times 10^{-7}`$, `angular cut` $`\le 1.511 \times 10^{-6}`$, `radial cut` $`\le 4.050 \times 10^{-6}`$.*

| $`n`$ | Elements | $`R_\sigma`$ | Nodal Cut $`\mathcal{P}`$ | Volume $`\mathcal{P}`$ | $`-\partial_l F`$ | $`-\partial_l E\rvert_Q`$ | $`l\mathcal{P}/E`$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `3` | `12` | `10` | `2.584747034` | `2.584743227` | `2.58474287` | `2.584743247` | `0.8531781616` |
| `3` | `15` | `10` | `2.584779379` | `2.584775581` | `2.58477522` | `2.584775601` | `0.8531803943` |
| `3` | `18` | `12` | `2.584780017` | `2.584776219` | `2.584775858` | `2.584776239` | `0.8531804403` |
| `4` | `18` | `12` | `2.584776114` | `2.584776215` | `2.584775854` | `2.584776235` | `0.853179153` |
| `3` | `24` | `12` | `2.584754466` | `2.584750675` | `2.584750316` | `2.584750695` | `0.8531792718` |
| `3` | `30` | `12` | `2.584744` | `2.584740209` | `2.584739851` | `2.584740229` | `0.853178722` |

**Table 10 (Package 400 — First-Azimuthal Cell Spectrum and Bending Ratio $`\lambda^2/\kappa^2`$ Across Six Meshes (`modes`)).**
*On the coarsest mesh `(3, 12, 10)`, discretization shift of the translation zero (`+0.000244`) degrades the `320`-period ratio to `0.501742131`; on the two finest meshes (`ne = 24, 30`), the zero offset is below `0.24%` of $`\lvert L_\kappa\rvert`$ and `320`-period ratios match $`l\mathcal{P}/E \approx 0.85318`$ within `0.77%`. Audit maxima (`packet_400/raw/data.json`): `limit` $`\le 7.604 \times 10^{-3}`$, `zero offset` $`\le 2.393 \times 10^{-3}`$, `edge growth` $`\le 6.179 \times 10^{-6}`$, `angular growth` $`\le 3.522 \times 10^{-6}`$, `radial growth` $`\le 6.402 \times 10^{-4}`$.*

| $`n`$ | Elements | $`R_\sigma`$ | $`L_0`$ | $`L_1`$ | $`P_0`$ | `80` Periods | `160` Periods | `320` Periods |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `3` | `12` | `10` | `0.0002440631994` | `0.1776360332` | `0.1788390375` | `0.7277577979` | `0.7405128055` | `0.501742131` |
| `3` | `15` | `10` | `3.676969169e-05` | `0.1776359215` | `0.1788389985` | `0.743890327` | `0.8115499342` | `0.7938991392` |
| `3` | `18` | `12` | `3.676274319e-05` | `0.1717838038` | `0.1723976294` | `0.7438863504` | `0.8115506914` | `0.7939089489` |
| `4` | `18` | `12` | `3.676671011e-05` | `0.1717838038` | `0.1723976294` | `0.7438860432` | `0.8115493331` | `0.7939033567` |
| `3` | `24` | `12` | `-1.434038657e-06` | `0.1717838334` | `0.1723976456` | `0.746860187` | `0.8246473504` | `0.8477758148` |
| `3` | `30` | `12` | `-6.658016499e-07` | `0.1717838462` | `0.172397652` | `0.7467999512` | `0.824383224` | `0.8466915201` |

**Table 11 (Package 400 — Finest-Mesh `(3, 30, 12)` Bloch Bending Eigenvalues Across `80, 160, 320` Periods (`waves`)).**
*Audit maxima (`packet_400/raw/data.json`): `number` `0` (exact), `ratio` $`\le 3.331 \times 10^{-16}`$, `root` $`\le 9.312 \times 10^{-14}`$.*

| Periods $`n_{\mathrm{per}}`$ | $`\kappa = k/n_{\mathrm{per}}`$ | Lowest $`L_\kappa`$ | Lowest $`P_\kappa`$ | Growth $`\lambda`$ | $`\lambda^2/\kappa^2`$ |
|---:|---:|---:|---:|---:|---:|
| `80` | `0.01963495408` | `-0.009329996902` | `0.1117145577` | `0.01696805372` | `0.7467999512` |
| `160` | `0.009817477042` | `-0.002380398492` | `0.1422438403` | `0.008913832461` | `0.824383224` |
| `320` | `0.004908738521` | `-0.0005987108634` | `0.1575694821` | `0.004516817088` | `0.8466915201` |

---

<a id="p401"></a>
## 5. Package 401: Null Holomorphic Helical Columns, Chiral Bending Dichotomy, and Separate Group vs. Phase Arrests

### 5.1 Tier I — Exact Continuum Theorems (Package 401 `HELIX.md`, `PENCIL.md`, `BRANCH.md`, `STOP.md`, `PROTECTION.md`, `REJECTED.md`)

To test whether positive pressure alone drives bending instability once the common nodal plane of §4 is removed, take the open transverse plane $`z = y_1 + iy_2 = re^{i\phi}`$ along $`x`$ and the exact degree-$`m`$ ($`m \ge 2`$) null holomorphic helical solution of Paper XCII (Package 347) and Paper LXXXI (Package 303), with core radius $`a > 0`$ and frequency $`\omega > 0`$:

```math
W = e^{i\omega(t-x)}(a/z)^m, \qquad N = (\sin f\cos\Phi,\, \sin f\sin\Phi,\, \cos f), \qquad f = 2\arctan(a/r)^m, \qquad \Phi = \omega(t - x) - m\phi.
```

Set locally $`s = \sin f`$, $`c = \cos f`$, $`f' = -ms/r`$, $`d = (f')^2`$, and $`p = d/(1 + d)`$. Because $`N_t = -N_x`$ and the transverse slice is conformal, $`I + \partial_\mu N\otimes\partial^\mu N = (1 + d)I_2`$ is scalar and $`D = (1 + d)^2`$. Integrating over $`\mathbb{R}^2_y`$ gives, **per unit $`x`$-length**,

```math
M = \int d\,d^2y = 4\pi m, \qquad A = \frac{1}{M}\int r^2 d\,d^2y = a^2\frac{\pi/m}{\sin(\pi/m)}, \qquad R = \frac{\omega^2 A}{m^2},
```

and exact energy and longitudinal momentum per unit length, together with longitudinal pressure

```math
E = M(1 + R), \qquad J = MR, \qquad \mathcal{P} = M(R - 1), \qquad E\mathcal{P} - J^2 = -M^2.
```

**Theorem 5.1 (Floquet Exponential-Growth Exclusion, Equal-$`\mathcal{P}/E`$ Counterexample, and Full-Action Radial Pencil).**
1. *(Nonnegative conserved defect excludes normalizable exponential modes.)* Writing $`X = N_{y_1}`$, $`Y = N_{y_2}`$, $`V = N_x`$, $`C_0 = I_2 + X X^\top + Y Y^\top`$, $`C_1 = C_0 + V V^\top`$, and $`j = \sqrt{\det C_0}`$, the pointwise identity of Paper XCII (Package 347) gives
   ```math
   h_{\mathrm{tot}} - 1 - J_{\mathrm{loc}} - N\cdot(X \times Y) = \frac{\lvert C_0^{1/2}\Pi + j C_0^{-1/2} V\rvert^2}{h_{\mathrm{tot}} + j + J_{\mathrm{loc}}} + \bigl[j - 1 - N\cdot(X \times Y)\bigr] \ge 0,
   ```
   vanishing identically on the helical background. Its conserved quadratic form is nonnegative for every real Bloch phase; any growing normalizable Floquet mode forces both squares to vanish, yielding $`(\nabla_t + \nabla_x)\delta N = 0`$ (rigid luminal transport at speed $`1`$, contradicting exponential growth). In particular, for any matched positive pressure ratio $`0 < \beta = l\mathcal{P}_{400}/E_{400} < 1`$ of Theorem 4.2, choosing $`\omega = 2\pi/l`$ and $`R = (1 + \beta)/(1 - \beta)`$ realizes $`\mathcal{P}/E = \beta`$ with **zero normalizable exponential growth**.
2. *(Exact full-action radial operator in the dipole-shift sector.)* Writing a tangent perturbation in the meridian–parallel frame as a complex scalar $`\psi = f'(r)e^{-i\phi} u(r) e^{i\kappa x - i\Omega t}`$ with covariant derivative $`D_\mu\psi = \partial_\mu\psi + ic(\partial_\mu\Phi)\psi`$, expanding $`1 - \sqrt{\det}`$ yields the exact Hermitian second variation $`\lvert D_t\psi\rvert^2 - \lvert D_x\psi\rvert^2 - \lvert D_\perp\psi\rvert^2 + d\lvert\psi\rvert^2 + (1+d)^{-1}\lvert Z\rvert^2`$ ($`Z = \sum_\mu N_\mu D^\mu\psi`$). Defining $`b = \omega(\kappa - \Omega)/m`$ reduces the full dipole-shift radial equation in measure $`d\nu = 2\pi r d\,dr/M`$ to
   ```math
   H_b u = (\Omega^2 - \kappa^2) u, \qquad H_b = -\frac{1}{rd}\partial_r(rp\,\partial_r) + b V - b^2 U, \qquad V = \frac{2(d - mc)}{(1 + d)^2}, \qquad U = \frac{r^2 d}{1 + d},
   ```
   with equivalent quadratic form $`\int[(\Omega^2 - \kappa^2 + b^2 r^2)d\lvert u\rvert^2 - p\lvert u' - bru\rvert^2]\,d^2y`$. Since $`V \to -2m`$ and $`U \to 0`$ as $`r \to \infty`$, the essential spectrum starts at $`-2mb`$. Whenever $`\Omega^2 - \kappa^2 + 2mb = (\kappa - \Omega)(2\omega - \Omega - \kappa) > 0`$, scattering-matrix asymptotics force nontrivial oscillations at infinity, excluding normalizable modes — in particular excluding any second localized branch with $`\kappa > 0`$ approaching the rigid-shift velocity $`v_* = (R - 1)/(R + 1) < 1`$ (whereas the exact luminal shift $`z \mapsto z - Z(x - t)`$ at $`v = 1`$ admits both windings).

**Theorem 5.2 (Chiral Discrete Ground State Below Threshold, Zero-Pressure Backflow, and Two Separated Arrests).**
Set $`b = -t`$ with spectral parameter $`t > 0`$ (distinct from physical time) and let $`\epsilon(t) = \inf\sigma(H_{-t})`$.

1. *(Unique localized ground state for all $`t > 0`$ and threshold asymptotics.)* Testing $`e^{-tr^2/2}`$ gives $`\epsilon(t) < 0 < 2mt`$, so $`H_{-t}`$ has a unique simple positive localized ground state $`u_t > 0`$ ($`\lVert u_t\rVert_{L^2(d\nu)} = 1`$) for **every** $`t > 0`$. As $`t \downarrow 0`$, $`u_t \to 1`$ strongly in $`L^2(d\nu)`$ (excluding a second $`o(t)`$ mode). For sufficiently small positive $`t`$, $`u_t'(r) < 0`$ strictly for all $`r > 0`$, and negative covariance of $`r^2`$ with $`u_t^2`$ proves the strict inequality and exact leading law
   ```math
   -A t^2 < \epsilon(t) < 0, \qquad \epsilon(t) = -A t^2 + o(t^2), \qquad \epsilon'(t) = -2At + o(t).
   ```
2. *(Exact global parametrization and monotonic velocity ordering.)* Setting $`\delta = \kappa - \Omega = -mt/\omega < 0`$, $`R_t = -\epsilon(t)/\delta^2 = -\epsilon(t)\omega^2/(m^2 t^2)`$, and $`S_t = R_t + t R_t' = (\omega^2/m^2)[\int U u_t^2\,d\nu + t^{-2}\int(1+d)^{-1}\lvert u_t'\rvert^2\,d\nu] > 0`$, the dispersion curve $`\kappa(t) = \frac{1}{2}\delta(1 + R_t)`$, $`\Omega(t) = \frac{1}{2}\delta(R_t - 1)`$ is strictly decreasing in $`\kappa`$ from $`0`$ to $`-\infty`$ with phase and group velocities
   ```math
   \frac{\Omega}{\kappa} = \frac{R_t - 1}{R_t + 1}, \qquad v_g = \frac{d\Omega}{d\kappa} = \frac{S_t - 1}{S_t + 1} \in (-1, 1).
   ```
   For small $`t > 0`$, $`D_t^r u_t = u_t' + tr u_t > 0`$ and $`u_t' < 0`$ yield $`S_t - R_t = \frac{2\omega^2}{m^2 t^2}\int\frac{u_t' D_t^r u_t}{1+d}\,d\nu < 0`$; hence at zero pressure ($`R = 1`$, $`\mathcal{P} = 0`$), all sufficiently long finite waves on this branch propagate **strictly backward** with $`-1 < v_g < \Omega/\kappa < 0`$.
3. *(Finite-wavelength reversal and separated group vs. phase arrests.)* As $`t \to \infty`$, $`\lim_{t\to\infty} R_t = \lim_{t\to\infty} S_t = R_\infty = (\omega^2/m^2)\max_{r>0} U(r)`$. On the exact zero-pressure column $`m = 2, a = 1/2, \omega = 2/\sqrt{\pi/8}`$ ($`A = \pi/8`$, $`\mathcal{P} = 0`$), evaluating $`U(1) = 256/545 > \pi/8`$ proves $`R_\infty > 1`$, forcing **both** velocities positive at short wavelengths and thereby proving existence of a finite group-arrest point ($`v_g = 0`$ at $`\Omega > 0, \Omega/\kappa < 0`$) strictly separated from a shorter-wavelength phase-arrest point ($`\Omega = 0`$ at $`v_g > 0`$). Conversely, for $`m = 2, a = 2`$ tuned to $`\mathcal{P} = 0`$ ($`A = 2\pi`$, $`U \le 4`$), $`R_\infty < 1`$ leaves both short-wave limits negative. On a periodic $`x`$-circle of $`n`$ background periods, every rational $`h = \lvert j\rvert/n > 0`$ selects a unique $`\omega`$ solving $`-\epsilon(t)/t = mh, t = h\omega^2/m`$ with stationary linear displacement phase ($`\Omega = 0`$). $`\square`$

### 5.2 Tier II — Verified Numerical Certificates (Package 401 `raw/data.json`, Tables 12–14)

All `8` `probes` rows (`4×4` ambient determinant finite differences and all three radial integrals) are recomputed independently in pure Python stdlib; the `21` radial Chebyshev-FEM `levels` and `4` Brent-localized `zeros` roots are audited directly against `packet_401/raw/data.json`.

**Table 12 (Package 401 — Direct `4×4` Determinant Second Variation and Integral Equivalence Across $`m = 2, 3`$ and $`\kappa = \pm 0.7`$ (`probes`)).**
*Evaluated at $`a = 0.8, \omega = 1.1, \Omega = 0.24`$ with $`u(r) = e^{-r^2/2}`$ on $`r \in [0, 8]`$. Audit maxima (`packet_401/raw/data.json`): `determinant` $`\le 9.596 \times 10^{-9}`$, `radial` $`\le 6.780 \times 10^{-11}`$, `operator` $`\le 1.066 \times 10^{-14}`$, `quadrature` $`\le 6.831 \times 10^{-11}`$.*

| $`m`$ | $`\kappa`$ | GL Nodes $`n`$ | Det Error (`0.001`) | Det Error (`0.0005`) | Integral (3) | Integral (4) | Integral (5) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `2` | `-0.7` | `112` | `9.08929172e-10` | `4.395384522e-09` | `-3.982664488` | `-3.982664488` | `-3.982664488` |
| `2` | `-0.7` | `180` | `1.437176224e-09` | `4.181970886e-09` | `-3.982664488` | `-3.982664488` | `-3.982664488` |
| `2` | `0.7` | `112` | `7.94661296e-10` | `2.424542245e-09` | `-7.479324989` | `-7.479324989` | `-7.479324989` |
| `2` | `0.7` | `180` | `2.357677493e-09` | `4.145202416e-09` | `-7.479324989` | `-7.479324989` | `-7.479324989` |
| `3` | `-0.7` | `112` | `1.487337163e-09` | `2.908153379e-09` | `-7.649289177` | `-7.649289177` | `-7.649289177` |
| `3` | `-0.7` | `180` | `1.281275627e-09` | `2.615804829e-09` | `-7.649289177` | `-7.649289177` | `-7.649289177` |
| `3` | `0.7` | `112` | `9.401230949e-10` | `2.819410167e-09` | `-10.15204515` | `-10.15204515` | `-10.15204515` |
| `3` | `0.7` | `180` | `5.475900173e-09` | `9.595071661e-09` | `-10.15204515` | `-10.15204515` | `-10.15204515` |

**Table 13 (Package 401 — Zero-Pressure Helical Dispersion ($`m = 2, a = 1/2, \omega = 2/\sqrt{\pi/8}`$) Across $`t = 0.05..256`$ on Finest Grid `(36, 16)` (`levels`)).**
*All three resolutions `(22, 10), (32, 10), (36, 16)` are audited across all `7` $`t`$-values: both velocities are negative for $`t \le 1`$, split ($`\Omega/\kappa < 0 < v_g`$) at $`t = 4`$, and both positive for $`t \ge 16`$. Audit maxima (`packet_401/raw/data.json`): `operator sum` $`\le 5.351 \times 10^{-11}`$, `R` `0` (exact), `S` $`\le 5.086 \times 10^{-11}`$, `residual` $`\le 6.437 \times 10^{-13}`$, `phase` `0` (exact), `group` `0` (exact), `grid R` $`\le 8.678 \times 10^{-6}`$, `grid S` $`\le 2.614 \times 10^{-5}`$, `edge R` $`\le 6.254 \times 10^{-8}`$, `edge S` $`\le 3.874 \times 10^{-7}`$.*

| Parameter $`t`$ | Ground Level $`\epsilon(t)`$ | $`R_t`$ | $`S_t`$ | Phase Speed $`\Omega/\kappa`$ | Group Speed $`v_g`$ |
|---:|---:|---:|---:|---:|---:|
| `0.05` | `-0.0009332434354` | `0.9505939574` | `0.9158171983` | `-0.02532871714` | `-0.04394093641` |
| `0.2` | `-0.01380978971` | `0.8791585183` | `0.8097403792` | `-0.06430616708` | `-0.1051308922` |
| `1.0` | `-0.2964140757` | `0.7548122456` | `0.6948022336` | `-0.1397230701` | `-0.1800786902` |
| `4.0` | `-5.358612313` | `0.8528496378` | `1.087531496` | `-0.07941840463` | `0.04193062284` |
| `16.0` | `-112.9507237` | `1.123541626` | `1.247074856` | `0.05817716218` | `0.1099539943` |
| `64.0` | `-1967.751151` | `1.223348916` | `1.25909788` | `0.1004560796` | `0.1146908606` |
| `256.0` | `-32186.62758` | `1.250649629` | `1.259913586` | `0.1113676806` | `0.1150104091` |

**Table 14 (Package 401 — Separate Group-Velocity Arrest ($`v_g = 0`$) and Phase-Velocity Arrest ($`\Omega = 0`$) Roots Across Two Radial Grids (`zeros`)).**
*Audit maxima (`packet_401/raw/data.json`): `zero` $`\le 3.759 \times 10^{-14}`$, `frequency` $`\le 1.388 \times 10^{-17}`$, `parameter` $`\le 8.882 \times 10^{-16}`$, `derivative` $`\le 6.388 \times 10^{-9}`$, `zero grid` $`\le 1.928 \times 10^{-10}`$.*

| Grid `(cells, edge)` | Root $`t`$ | $`\kappa`$ | $`\Omega`$ | Phase Speed | Group Speed | FD $`d\Omega/d\kappa`$ (`0.00025`) |
|---|---:|---:|---:|---:|---:|---:|
| `(22, 10)` | `3.198477638` | `-1.807972609` | `0.1963760113` | `-0.108616696` | `-3.60822483e-15` | `-4.338794413e-10` |
| `(22, 10)` | `7.552676129` | `-4.732937883` | `-3.415500798e-14` | `7.21644966e-15` | `0.09398609778` | `0.09398609778` |
| `(36, 16)` | `3.198477638` | `-1.807972609` | `0.1963760113` | `-0.108616696` | `-3.758104938e-14` | `-3.859560485e-10` |
| `(36, 16)` | `7.552676129` | `-4.732937883` | `-2.049300479e-14` | `4.329869796e-15` | `0.0939860978` | `0.09398609775` |

---

<a id="p402"></a>
## 6. Package 402: Single-Cell Gyroscopic Stabilization vs. Rectangular Splitting, Modulated Branches, and Equal-Budget Recovery

### 6.1 Tier I — Exact Continuum Theorems (Package 402 `CELL.md`, `STABLE.md`, `SPLIT.md`, `WAVE.md`, `EQUAL.md`, `REJECTED.md`)

To test a zero-momentum-flux configuration ($`T^{0z} \equiv 0`$ pointwise) without any common nodal section, take a periodic rectangular transverse torus of unit area and aspect ratio $`b > 0`$ (metric $`d\xi^2/b + b\,d\eta^2`$, $`w = \xi + i b\eta`$, $`\xi, \eta \in [-1/2, 1/2]`$) along an open or long periodic $`z`$-axis. Using the degree-2 conformal map of Paper LXI (Package 225) and Paper LXII (Package 227),

```math
f_j = \sum_{\ell \equiv j\,(2)} \exp\bigl(-\tfrac{1}{2}\pi b\ell^2 + 2\pi i\ell w\bigr), \qquad n_0 = \frac{(2\mathrm{Re}\,\bar f_0 f_1,\, 2\mathrm{Im}\,\bar f_0 f_1,\, \lvert f_0\rvert^2 - \lvert f_1\rvert^2)}{\lvert f_0\rvert^2 + \lvert f_1\rvert^2},
```

and rotating around target axis $`e = Y`$ at small angular speed $`0 < a \ll 1`$ (local symbol $`a`$ denotes angular speed in §§6–8, distinct from §2 and §5), implicit-function continuation around the eight-dimensional static conformal kernel (two translations plus six Möbius fields $`R_j = e_j \times n`$, $`B_j = e_j - n_j n`$) yields an exact smooth $`z`$-independent rotating background $`N = R_e(at) n_a(\xi, \eta)`$ ($`n_a = n_0 + O(a^2)`$, $`D > 0`$, $`T^{0z} \equiv 0`$ pointwise, $`Q_e = a(1 - \langle Y^2\rangle) + O(a^3) > 0`$). Writing $`u = \langle Y^2\rangle`$ and $`v_4 = \langle Y^4\rangle`$ on the cell ($`0.208 < u < 0.210`$, $`v_4 = 1/9`$ on the square $`b = 1`$ from Paper LXII), the full co-rotating linearized PDE takes the form

```math
M v_{tt} + G v_t + L v - K_z v_{zz} = 0, \qquad M, K_z > 0, \qquad G^* = -G, \qquad L = L^*,
```

where on the ordered transverse Möbius pair $`(B_Z, B_X)`$ (corresponding to the oriented perpendicular basis $`e_1 = Z, e_2 = X`$ with $`e_1 \times e_2 = e = Y`$) the leading matrices are

```math
M = K_z = \mathrm{diag}(m_Z, m_X), \qquad G = 2auJ, \qquad L = -a^2\mathrm{diag}(h_Z, h_X), \qquad m_j = 1 - \langle n_j^2\rangle, \qquad h_j = \langle Y^2(1 - 3n_j^2)\rangle,
```

with $`J(b_1, b_2) = (-b_2, b_1)`$. On the square $`b = 1`$, $`m_X = m_Z = m = (1 + u)/2`$ and $`h_X = h_Z = h = (3v_4 - u)/2 = (1/3 - u)/2 > 0`$, so **both** $`B_X`$ and $`B_Z`$ strictly lower the static energy $`E - a Q_e`$ despite the dynamics below.

**Theorem 6.1 (Full Single-Cell Gyroscopic Stabilization on the Square vs. Rectangular Splitting Instability).**
1. *(Exact quarter-turn splitting and full single-cell linear stability at $`b = 1`$.)* On the square torus ($`b = 1`$) with periodic single-cell perturbations and arbitrary real longitudinal wavenumber $`k_z \in \mathbb{R}`$, three commuting discrete symmetries (transverse inversion, $`\eta`$-reflection with diagonal half-shift and target antipode, and diagonal half-shift with $`\pi`$-rotation around $`e`$) isolate the two-dimensional negative-curvature sector $`(B_Z, B_X)`$ from the orthogonal complement (on which $`L \ge 0`$ with exact symmetry kernel $`R_e`$ and two translations). Inside the $`(+, -, -)`$ sector, the exact combined quarter-turn symmetry $`U`$ satisfies $`U^2 = -1`$; shifting frames by $`v = e^{i\sigma t} w`$ with $`\sigma = -sau/m`$ on each $`U = is`$ ($`s = \pm 1`$) eigenspace replaces $`L`$ by $`L' = L + i\sigma G - \sigma^2 M`$, whose leading light-mode eigenvalue is strictly positive:
   ```math
   a^2\Bigl(\frac{u^2}{m} - h\Bigr) + O(a^4), \qquad u^2 - mh = \frac{(5u - 1)(u + 1/3)}{4} > 0.
   ```
   Hence, for sufficiently small fixed $`a > 0`$, the shifted conserved energy controls all single-cell tangent polarizations uniformly in $`k_z \in \mathbb{R}`$ (modulo phase and transverse translations at $`k_z = 0`$), ruling out any single-cell exponential growth without assuming non-resonance with higher transverse modes.
2. *(Analytic rectangular splitting and longitudinal-band instability for $`b \neq 1`$.)* All moments $`m_j(b), h_j(b)`$ are real-analytic on $`0 < b < \infty`$. As $`b \to \infty`$, rescaling $`s = 2\pi b(\eta - 1/4)`$ reduces $`n_0`$ up to exponentially small error to $`(\mathrm{sech}\,s\cos 2\pi\xi,\, -\mathrm{sech}\,s\sin 2\pi\xi,\, -\tanh s)`$, giving
   ```math
   m_X = 1 - \frac{1}{\pi b}, \qquad m_Z = \frac{2}{\pi b}, \qquad h_X = \frac{1}{2\pi b}, \qquad h_Z = 0 \qquad (\text{up to } O(e^{-cb})).
   ```
   Thus $`r_X(b) = h_X/m_X \not\equiv r_Z(b) = h_Z/m_Z`$, so $`b = 1`$ is an isolated zero of $`r_X - r_Z`$. For every sufficiently close non-square rectangle $`b \neq 1`$ and every $`q^2 = k_z^2/a^2`$ strictly between $`r_X(b)`$ and $`r_Z(b)`$, the reduced quartic determinant
   ```math
   \bigl[m_X(\lambda^2 + q^2) - h_X\bigr]\bigl[m_Z(\lambda^2 + q^2) - h_Z\bigr] + 4u^2\lambda^2 + O(a^2) = 0
   ```
   has negative constant term, forcing a simple **real growing longitudinal wave** $`\lambda > 0`$ with zero total $`P_z`$ for sufficiently small $`a > 0`$ (while at $`q = 0`$ the two imaginary pairs remain neutrally stable near $`b = 1`$).

**Theorem 6.2 (Exact Zero-Momentum Modulated Relative-Equilibrium Branch and Equal-Budget Slow-Time Recovery).**
1. *(Exact modulated branch on the square.)* Fixing small $`a > 0`$ on the square ($`b = 1`$) inside the three-symmetry stationary class (even in $`s = kz`$, transverse inversion, $`\eta`$-half-shift with $`\pi`$-rotation around $`X`$, diagonal half-shift with $`s \mapsto s + \pi`$ and $`\pi`$-rotation around $`Y`$), $`L + k^2 K_z`$ develops a simple zero mode $`\psi \propto (B_X(n_a) + O(a^2))\cos(kz)`$ at $`k_c = a(\sqrt{h/m} + O(a^2))`$. Implicit-function bifurcation yields an exact smooth branch of zero-momentum longitudinally modulated relative equilibria $`N = R_e(at)\exp_{n_a}(\delta\psi + O(\delta^2))`$ with $`k = k_c + O_a(\delta^2)`$ (period $`2\pi\sqrt{m/h}/a`$ at onset; stability is explicitly open in Package 402 and refuted upon freeing neighbouring cells in §7).
2. *(Exact equal-global-budget recovery pair.)* On the square at one longitudinal period $`2\pi/(aq)`$ with $`q^2 = h/m + 3c^2`$ ($`c = u/m`$, $`\gamma = \sqrt{c^2 + q^2 - h/m} = 2c`$), two full nonlinear initial launches — displaced $`A`$ ($`n = \exp_{n_a}(\delta B_X\cos kz), N_t = \beta_A e \times n`$) and velocity $`B`$ ($`n = n_a, N_t = \beta_B e \times n + a d B_X\cos kz`$) with $`d = \delta(\sqrt{3}\,c + O(a^2) + O_a(\delta^2))`$ — match energy $`E`$, all three internal charge components ($`Q_e = Q_0`$, transverse charges zero), and zero spatial momentum **identically**. In the ordered limit $`\delta \to 0`$ at fixed small $`a`$ then $`a \to 0`$ over bounded slow time $`T = at`$, the normalized transverse mean-field cosine readout obeys $`b(T) = e^{-cJT}[\cos(\gamma T) + (c/\gamma)J\sin(\gamma T)]b(0)`$ for $`A`$ (shrinking in length to $`1/2`$ at $`T = \pi/(4c)`$ and recovering both vector and velocity at $`T = 2\pi/c`$) vs. $`e^{-cJT}\gamma^{-1}\sin(\gamma T) b_T(0)`$ for $`B`$ (reaching length $`\sqrt{3}/2`$ at $`T = \pi/(4c)`$ and passing through zero at $`T = 2\pi/c`$ with nonzero velocity). $`\square`$

### 6.2 Tier II — Verified Numerical Certificates (Package 402 `raw/data.json`, Tables 15–17)

All `14` `cells` rows with $`N \le 128`$ (moments, quarter-turn check, 5-point conformal `jet` derivatives, and quadratic-pencil `rates`), `q2`, all `6` slow-time `samples` states, and the preserved pre-refinement SHA-256 (`9d7f2f0a...`) are recomputed independently in pure Python stdlib; the refined `b = 8, N = 256` row is audited directly against `packet_402/raw/data.json`.

**Table 15 (Package 402 — Conformal Torus Moments ($`u, v_4`$) and Low-Frequency Matrices ($`m_X, m_Z, h_X, h_Z`$) Across Aspect Ratios $`b = 1..8`$ (`cells`)).**
*Transparent preregistered plan failure preserved verbatim: at $`b = 8`$, refining $`64^2 \to 128^2`$ gave `FAILED coarse b=8` $`\le 2.232 \times 10^{-4}`$ (violating the preregistered `1e-6` grid tolerance) and failed the long-rectangle asymptotic check. Both coarse rows are retained verbatim and a single $`256^2`$ row was added (`grid` for all other pairs $`\le 1.246 \times 10^{-8}`$, `limit` at $`b = 8, N \ge 128`$ $`\le 6.143 \times 10^{-9}`$); because $`h_Z`$ changes sign between $`128^2`$ (`-6.14e-09`) and $`256^2`$ (`+8.37e-11`), $`\mathrm{sgn}(h_Z)`$ at $`b = 8`$ is explicitly uncertified. Other audit maxima (`packet_402/raw/data.json`): `trace` $`\le 1.250 \times 10^{-16}`$, `fourth` $`\le 8.327 \times 10^{-17}`$, `square` $`\le 6.939 \times 10^{-16}`$, `jets` $`\le 4.037 \times 10^{-11}`$.*

| Aspect $`b`$ | $`N`$ | $`u = \langle Y^2\rangle`$ | $`v_4 = \langle Y^4\rangle`$ | $`m_X`$ | $`m_Z`$ | $`h_X`$ | $`h_Z`$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `1` | `64` | `0.2088001779` | `0.1111111111` | `0.604400089` | `0.604400089` | `0.0622665777` | `0.0622665777` |
| `1` | `128` | `0.2088001779` | `0.1111111111` | `0.604400089` | `0.604400089` | `0.0622665777` | `0.0622665777` |
| `1.005` | `64` | `0.2087965681` | `0.1111087813` | `0.6066772931` | `0.602119275` | `0.0627043752` | `0.06182540071` |
| `1.005` | `128` | `0.2087965681` | `0.1111087813` | `0.6066772931` | `0.602119275` | `0.0627043752` | `0.06182540071` |
| `1.02` | `64` | `0.2087432823` | `0.1110743936` | `0.6134184421` | `0.5953248401` | `0.06398402386` | `0.06049587468` |
| `1.02` | `128` | `0.2087432823` | `0.1110743936` | `0.6134184421` | `0.5953248401` | `0.06398402386` | `0.06049587468` |
| `1.1` | `64` | `0.207487858` | `0.1102657542` | `0.6470807607` | `0.5604070973` | `0.06995018993` | `0.05335921467` |
| `1.1` | `128` | `0.207487858` | `0.1102657542` | `0.6470807607` | `0.5604070973` | `0.06995018993` | `0.05335921467` |
| `2` | `64` | `0.1534256398` | `0.07806608728` | `0.8352007117` | `0.3182249281` | `0.07388058236` | `0.006892039622` |
| `2` | `128` | `0.1534256398` | `0.07806608728` | `0.8352007117` | `0.3182249281` | `0.07388058236` | `0.006892039622` |
| `4` | `64` | `0.07956518699` | `0.03978725288` | `0.9204102444` | `0.1591549426` | `0.03977645451` | `2.011714318e-05` |
| `4` | `128` | `0.07956518709` | `0.03978725604` | `0.9204102443` | `0.1591549427` | `0.03977645144` | `2.012959704e-05` |
| `8` | `64` | `0.03978176109` | `0.01983508464` | `0.9602182388` | `0.07956352227` | `0.01994667644` | `-0.0002231836004` |
| `8` | `128` | `0.03978873568` | `0.0198943663` | `0.9602112642` | `0.07957747145` | `0.01989436937` | `-6.142973592e-09` |
| `8` | `256` | `0.03978873573` | `0.01989436788` | `0.9602112642` | `0.07957747155` | `0.01989436784` | `8.374345519e-11` |

**Table 16 (Package 402 — Rectangular Splitting Thresholds $`r_X, r_Z`$, Neutrality at $`q = 0`$, and Mid-Band Growth Rates (`rates`)).**
*Audit maximum (`packet_402/raw/data.json`): `rate` $`\le 1.473 \times 10^{-16}`$.*

| Aspect $`b`$ | $`N`$ | $`r_X = h_X/m_X`$ | $`r_Z = h_Z/m_Z`$ | Max $`\mathrm{Re}\,\lambda`$ at $`q = 0`$ | Max $`\mathrm{Re}\,\lambda`$ at Mid-Band |
|---:|---:|---:|---:|---:|---:|
| `1` | `64` | `0.1030221187` | `0.1030221187` | `1.463509656e-16` | `0` |
| `1` | `128` | `0.1030221187` | `0.1030221187` | `2.278019738e-17` | `0` |
| `1.005` | `64` | `0.1033570498` | `0.1026796571` | `1.472565249e-17` | `0.0004902043873` |
| `1.005` | `128` | `0.1033570498` | `0.1026796571` | `-5.094556322e-17` | `0.0004902043873` |
| `1.02` | `64` | `0.1043073039` | `0.1016182605` | `5.632663832e-17` | `0.001946162089` |
| `1.02` | `128` | `0.1043073039` | `0.1016182605` | `1.472666038e-16` | `0.001946162089` |

**Table 17 (Package 402 — Equal-Budget Slow-Time Cycle Verification at $`q^2 = 0.4610640939221371`$ (`samples`)).**
*Stages `0, 1, 2` correspond to $`T = 0, \pi/(4c), 2\pi/c`$; runs `0, 1` correspond to displaced launch $`A`$ and velocity launch $`B`$ ($`\sqrt{3} c \approx 0.598366088`$). Audit maxima (`packet_402/raw/data.json`): `q2` `0` (exact), `cycle` $`\le 6.773 \times 10^{-15}`$, `budget` $`\le 8.216 \times 10^{-15}`$.*

| Stage | Run | $`b_Z`$ | $`b_X`$ | $`\dot b_Z`$ | $`\dot b_X`$ |
|---:|---:|---:|---:|---:|---:|
| `0` | `0` | `0` | `1` | `0` | `0` |
| `0` | `1` | `0` | `0` | `0` | `0.598366088` |
| `1` | `0` | `-0.3535533906` | `0.3535533906` | `-0.3664228987` | `-0.3664228987` |
| `1` | `1` | `0.6123724357` | `0.6123724357` | `0.2115543592` | `-0.2115543592` |
| `2` | `0` | `1.665334537e-16` | `1.000000000` | `-3.97006609e-15` | `-1.110223025e-15` |
| `2` | `1` | `6.581554114e-15` | `1.992959424e-15` | `1.328639616e-15` | `0.598366088` |

---

<a id="p403"></a>
## 7. Package 403: Neighbouring-Cell Splitting on the Unmodified Square Torus, Small-Bloch-Phase Growth, and Modulated-Branch Instability

### 7.1 Tier I — Exact Continuum Theorems (Package 403 `PAIR.md`, `BOUND.md`, `LONG.md`, `RELEASE.md`, `REJECTED.md`)

Keep the **exact unmodified square torus** ($`b = 1`$) and slow rotation $`0 < a \ll 1`$ around $`e = Y`$ of §6, now releasing neighbouring transverse cells to carry independent Bloch phases ($`v(x + 1, y) = e^{2\pi i p} v(x, y)`$, $`v(x, y + 1) = (-1)^d v(x, y)`$ with anti-periodicity bit $`d \in \{0, 1\}`$ at $`p = 1/2`$). Write $`(\mu^2 M_a + \mu G_a + L_a + k^2 K_a)v = 0`$ with slow scaling $`\mu = a\lambda`$, $`k^2 = a^2 s`$. At $`a = 0`$, the pulled-back holomorphic tangent bundle has degree $`4`$ on the base torus regardless of twist character, giving an **eight-dimensional real conformal kernel** spanned by $`V_{\epsilon r} = (1, r)(h_0 + \epsilon h_1)`$ and $`i V_{\epsilon r}`$ ($`\epsilon, r = \pm 1`$), where $`h_j = \sum_{\ell \equiv j\,(2)} (-1)^{d\lfloor\ell/2\rfloor}\exp[-\frac{1}{2}\pi(\ell + 1/2)^2 + 2\pi i(\ell + 1/2)w]`$. Note that in `BOUND.md` the stereographic denominator $`\lvert A\rvert^2 + \lvert B\rvert^2`$ is written $`D_{\mathrm{den}}`$ here to avoid collision with the action determinant $`D`$.

**Theorem 7.1 (Integer-Certified Anti-Periodic Splitting: One-Axis Narrow Band vs. Checkerboard $`k_z = 0`$ Instability).**
Inversion and $`x`$-reflection with $`Y`$-flip decouple the eight-dimensional kernel into four invariant two-dimensional real dynamical sectors, each governed at leading order by the quartic $`\det M\,\lambda^4 + (A_{11} M_{22} + A_{22} M_{11} - 2 A_{12} M_{12} + G_{12}^2)\lambda^2 + \det A(s) = 0`$ ($`A(s) = L + s M`$). Using pure-integer arithmetic (`N = 128`, scale $`P = 10^{24}`$, internal scale $`S = 10^{54}`$) together with the analytic complex-strip factorization $`D_{\mathrm{den}} = H(x)H(y)`$ ($`\lvert D_{\mathrm{den}}\rvert > 0.6`$ on $`\lvert\mathrm{Im}\,x\rvert, \lvert\mathrm{Im}\,y\rvert \le 1/20`$, Fourier truncation error $`< 2 \times 10^{-8}`$), all `35` leading matrix entries are certified within $`\pm 10^{-6}`$ of the six-decimal centres of `BOUND.md`:

1. *(One-axis alternation $`(\pi, 0)`$, $`d = 0`$.)* All off-diagonal entries of $`M, L`$ vanish by symmetry; in the unstable sector $`M \approx \mathrm{diag}(2.482522, 5.577572)`$, $`L \approx \mathrm{diag}(-0.121056, -0.286683)`$, $`G_{12} \approx 1.841516`$. At $`s = 0`$, the quadratic coefficient exceeds `1.9` and the discriminant exceeds `1`, so **gyroscopic stabilization persists at $`k_z = 0`$**; at $`s = 1/20 = 0.05`$, the two diagonal static thresholds split strictly across $`s`$ into $`(0.0487, 0.0489)`$ and $`(0.0513, 0.0515)`$, forcing $`\det A(1/20) < -2 \times 10^{-5}`$ and a genuine real exponentially growing longitudinal wave for all sufficiently small $`a > 0`$.
2. *(Two-axis checkerboard alternation $`(\pi, \pi)`$, $`d = 1`$.)* All four static blocks are equivalent by symmetry, with $`M \approx 4.060320 I_2`$, $`L_{11} \approx 1.005673`$, $`L_{22} \approx 0.009407`$, $`L_{12} \approx -0.498133`$, $`G_{12} \approx 2.030160`$. Already at $`s = 0`$, $`\det L < -0.23 < 0`$ certifies a simple **real growing mode at $`k_z = 0`$** with rate $`\lambda \approx 0.165674 a`$ for sufficiently small $`a > 0`$.

**Theorem 7.2 (Arbitrarily Small Nonzero Bloch-Phase Instability, Neighbouring-Cell Contrast, and Transfer to Modulated Equilibria).**
1. *(Analytic resultant splitting for all sufficiently small nonzero Bloch phases $`p \neq 0`$.)* Define $`A_{\mathrm{op}} = H_Z\tau_{x,1/2}`$ and $`B_{\mathrm{op}} = H_X\tau_{y,1/2}`$, whose product $`A_{\mathrm{op}} B_{\mathrm{op}}`$ is a dynamical symmetry ($`A_{\mathrm{op}} B_{\mathrm{op}} = -e^{i\pi p}`$ splits statically into $`B_{\mathrm{op}} = \pm 1`$, each carrying two small eigenvalues of $`L_a v = \nu K_a v`$). For fixed sufficiently small $`a > 0`$, the two monic quadratic polynomials of these small static pairs have coefficients real-analytic in $`p \in [0, 1/2]`$. At $`p = 1/2`$, the integer certificate separates the limiting root intervals for $`\nu/a^2`$ as $`a\downarrow0`$ strictly — $`(-0.0489, -0.0487)`$ and $`(0.1488, 0.1491)`$ for $`B_{\mathrm{op}} = +1`$ vs. $`(-0.0515, -0.0513)`$ and $`(0.4612, 0.4616)`$ for $`B_{\mathrm{op}} = -1`$ — so their resultant does not vanish identically and has an isolated zero at $`p = 0`$. Thus for every sufficiently small nonzero $`p \neq 0`$ (in particular $`p = 1/n`$ on finite multi-cell tori), the two negative eigenvalues $`\nu_1,\nu_2`$ split strictly, and any $`k^2`$ strictly between $`-\nu_1`$ and $`-\nu_2`$ yields one negative square in the real-structured $`A_{\mathrm{op}} B_{\mathrm{op}}`$ sector and hence a **real growing longitudinal wave** (whose band shrinks to $`k_c(a)`$ with vanishing growth rate as $`p \to 0`$).
2. *(Deformation contrast, surviving high-$`s`$ band, and instability of the `402` modulated branch.)* On any growing mode of Theorem 7.1, the neighbouring-cell contrast remains strictly positive even after projecting out independent per-cell translations and target rotations (by real-analyticity of periodic vs. anti-periodic holomorphic sections). Conversely, for every fixed $`s \ge 0.11`$ and sufficiently small $`a > 0`$, $`L_a + a^2 s K_a > 0`$ across all four $`2 \times 2`$ characters, so the `402 EQUAL` recovery harmonic ($`s \approx 0.461064`$) remains linearly bounded on the doubled torus. However, on the $`2 \times 2`$ torus with one period of the exact `402 WAVE` modulated branch, analytic Fredholm continuation of the isolated positive $`(\pi, \pi)`$ root ($`\approx 0.166 a`$) from $`\delta = 0`$ proves that **all sufficiently close nontrivial modulated equilibria of Theorem 6.2 are linearly unstable** when neighbouring cells are freed. $`\square`$

### 7.2 Tier II — Verified Numerical Certificates (Package 403 `raw/data.json`, Tables 18–19)

The entire `128×128` pure-integer certificate (`certificate`, scale $`10^{24}`$, internal scale $`10^{54}`$), all integer inequalities of `certify`, and the full `N = 32` floating-point matrices and eigenvalue `tests` are recomputed independently from scratch in pure Python stdlib; the fine `N = 64` `rows` are audited directly against `packet_403/raw/data.json`.

**Table 18 (Package 403 — Pure-Integer Certified Matrix Means (`N = 128`, Scale $`10^{24}`$) Before Analytic Tail Bound $`< 2 \times 10^{-8}`$ (`certificate`)).**
*Tiny `-5e-25` values in symmetry-zero columns reflect integer floor division (`-1/(2 * 10^{24})`) of exact analytic zeros; denominator floor `lower` satisfies `0.7 < lower/10^{24} < 1.0`. Audit maxima (`packet_403/raw/data.json`): `symmetry` $`\le 2.221 \times 10^{-16}`$, `sectors` $`\le 2.221 \times 10^{-16}`$, `integer` $`\le 8.882 \times 10^{-16}`$, `grid` $`\le 8.882 \times 10^{-16}`$.*

| Sector (`d, t`) | $`M_1`$ | $`M_2`$ | $`M_{12}`$ | $`L_1`$ | $`L_2`$ | $`L_{12}`$ | $`G_{12}`$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| `d=0, +` | `2.482522222` | `5.577572405` | `-5e-25` | `-0.1210560852` | `-0.2866828567` | `-5e-25` | `1.841516341` |
| `d=0, -` | `5.577572405` | `2.482522222` | `-5e-25` | `2.573594602` | `0.3696899425` | `-5e-25` | `1.841516341` |
| `d=0, i+` | `2.482522222` | `5.577572405` | `-5e-25` | `0.3696899425` | `2.573594602` | `-5e-25` | `1.841516341` |
| `d=0, i-` | `5.577572405` | `2.482522222` | `-5e-25` | `-0.2866828567` | `-0.1210560852` | `-5e-25` | `1.841516341` |
| `d=1, +` | `4.060320337` | `4.060320337` | `-5e-25` | `1.005672664` | `0.009407420523` | `-0.4981326216` | `2.030160169` |

**Table 19 (Package 403 — Slow-Time Growth Rates and Extremal Eigenvalue Moduli Across $`s = k_z^2/a^2`$ on the $`N = 64`$ Grid (`rows`)).**
*Both $`N = 32`$ and $`N = 64`$ grids are audited identically (`grid` $`\le 8.882 \times 10^{-16}`$). Note the narrow $`d = 0`$ growth window at $`s = 0.05`$ (`0.00265887891`), the immediate $`d = 1`$ instability at $`s = 0`$ (`0.1656737571`), and neutrality at $`s = 0.11`$ and $`s = 0.4610640939`$. Audit maxima (`packet_403/raw/data.json`): `spectrum` $`\le 1.555 \times 10^{-15}`$, `growth` $`\le 4.998 \times 10^{-16}`$.*

| $`d`$ | $`s = k_z^2/a^2`$ | Max $`\mathrm{Re}\,\lambda`$ | Min $`\lvert\lambda\rvert`$ | Max $`\lvert\lambda\rvert`$ |
|---:|---:|---:|---:|---:|
| `0` | `0` | `1.425831716e-16` | `0.1418052684` | `0.8749199405` |
| `0` | `0.03` | `1.951321777e-16` | `0.04449911287` | `0.8978801595` |
| `0` | `0.05` | `0.00265887891` | `0.00265887891` | `0.9127681564` |
| `0` | `0.1` | `1.359934528e-16` | `0.08591298942` | `0.9486673696` |
| `0` | `0.11` | `1.801844292e-16` | `0.100593168` | `0.9556380993` |
| `0` | `0.4610640939` | `1.024695542e-16` | `0.4397296458` | `1.168421044` |
| `1` | `0` | `0.1656737571` | `0.1656737571` | `0.7262560112` |
| `1` | `0.03` | `0.1031976351` | `0.1031976351` | `0.7554136297` |
| `1` | `0.05` | `4.997408182e-16` | `0.02953762941` | `0.7740332864` |
| `1` | `0.1` | `1.276419108e-16` | `0.1751033574` | `0.818131294` |
| `1` | `0.11` | `9.642249491e-17` | `0.1917564825` | `0.8265769483` |
| `1` | `0.4610640939` | `6.349151921e-17` | `0.5221192459` | `1.072156556` |

---

<a id="p404"></a>
## 8. Package 404: Relaxed Positive Quartic Wells in a Joint-Shift Class, Backreacted Slow-Time Dynamics, and External Instability

### 8.1 Tier I — Exact Continuum Theorems (Package 404 `CLASS.md`, `FOUR.md`, `BOUND.md`, `WELLS.md`, `TIME.md`, `CLOCK.md`, `REJECTED.md`)

On the $`2 \times 2`$ square transverse torus of §7 with longitudinal angle $`u = kz`$ (period $`2\pi`$, volume-averaged densities, small $`a > 0`$, $`s = k^2/a^2`$), restrict initial data to the exact finite dynamical symmetry group generated by: (i) $`u`$-reflection, (ii) $`u \mapsto u + \pi`$ paired with unit shift in $`x`$ and separately with unit shift in $`y`$, (iii) transverse inversion paired with unit shift in $`x`$, and (iv) diagonal half-shift $`(1/2, 1/2)`$ paired with $`\pi`$-rotation around $`e = Y`$. This class enforces zero total spatial momentum and zero transverse internal charges while keeping total charge $`Q = Q_e`$ conserved globally (allowing free local charge exchange across slices). At $`a = 0`$, the soft conformal manifold is completely parametrized in the $`Y`$-diagonalized basis $`(A, B) = (f_0 - i f_1, f_0 + i f_1)`$ ($`V = 2(h_0 + h_1)`$) by $`(A + \zeta(u)V,\, e^{b(u) + i c(u)} B)`$, where $`\zeta`$ is $`\pi`$-antiperiodic in $`u`$ and $`b, c`$ are $`\pi`$-periodic and even. For fixed total charge $`Q_0 = Q(n_a, a)`$, Legendre maximization defines the reduced potential $`\mathcal{V}(n) = \max_{\beta\text{ near }a}(\mathcal{F}_\beta(n) + \beta Q_0)`$.

**Theorem 8.1 (Relaxed Positive Quartic Wells, Integer-Interval Certificate, and External Linear Instability).**
1. *(Mandatory second-order relaxation and exact quartic coefficients.)* Along the lower-curvature eigen-direction $`\zeta = e^{i\theta} x_1`$ ($`\theta = \pi/8`$ verified to $`< 10^{-12}`$ rad) with $`x_1 = \delta\cos u`$, the critical threshold is $`s_0 = -L/m \approx 0.04850008149`$. Freezing $`b = c = 0`$ yields $`B_{\mathrm{raw}} = 3C/8 + s_0 g_2/16 \approx 0.5138121127`$, overestimating the barrier nearly eightfold; minimizing over the forced second-order mean-latitude and second-harmonic modes $`w = (b_0, b_2, c_2)`$ ($`b = \delta^2(b_0 + b_2\cos 2u)`$, $`c = \delta^2 c_2\cos 2u`$) gives
   ```math
   B_a = B_{\mathrm{raw}} - \tfrac{1}{2} F^\top K^{-1} F, \qquad B_Q = B_a + \frac{L^2}{8 I_0},
   ```
   where $`K = \mathrm{diag}(H,\, (H + 4s_0 I_0)/2,\, 2s_0 I_0)`$ and $`F = (U/2 + s_0 g_b/4,\, U/4 - s_0 g_b/8 + s_0 D_{\mathrm{mix}}/2,\, s_0 J/2)`$ (writing $`D_{\mathrm{mix}}`$ for the leading linear coefficient of the mixed metric entry $`g_{1b} = D_{\mathrm{mix}} x_1 + \cdots`$ to avoid collision with the action determinant). Pure-integer `224×224` quadrature (scale $`10^{24}`$, internal $`10^{54}`$, analytic Fourier error $`< 2 \times 10^{-15}`$, angle-alignment perturbation $`< 10^{-4}`$) evaluated in exact rational interval arithmetic (`Box`) certifies
   ```math
   0.065 < 0.0665688988 < B_a < 0.0672599141 < 0.069, \qquad 0.071 < 0.0726879511 < B_Q < 0.0733943592 < 0.075.
   ```
2. *(Bifurcation of two symmetry-related wells and instability outside the symmetry class.)* At fixed small $`a > 0`$ and $`\rho = s_c(a) - s > 0`$ ($`s_c(a) = s_0 + O(a^2)`$), Lyapunov–Schmidt reduction on the global-phase slice gives $`V_{\min}(\delta, s) - V_{\min}(0, s) = -A_a\rho\delta^2 + B_a^*\delta^4 + O_a(\rho^2\delta^2 + \lvert\rho\rvert\delta^4 + \delta^6)`$ ($`A_a = a^2(m/4 + O(a^2))`$, $`B_a^* = a^2(B_Q + O(a^2))`$), bifurcating into two exact shift-related relative-equilibrium wells $`\delta_\pm = \pm\sqrt{\rho A_a/(2 B_a^*)} + O_a(\rho^{3/2})`$ with barrier depth $`\rho^2 A_a^2/(4 B_a^*) + O_a(\rho^3)`$ (leading barrier coefficient $`m^2/(64 B_Q) \approx 3.527`$ times $`a^2\varepsilon^4`$ at $`\rho = \varepsilon^2`$). **Inside** the joint-shift symmetry class, both wells carry strictly positive quadratic energy modulo global phase, and any initial datum with $`E - E_0 \le -d\varepsilon^4`$ ($`d > 0`$) is energetically barred from crossing $`\delta = 0`$ while in a small $`C^1`$ neighborhood. **Outside** the joint-shift class, releasing the $`k_z = 0`$ checkerboard mode of Theorem 7.1 transfers its isolated positive eigenvalue ($`\approx 0.166 a`$) into the right half-plane for all small $`\delta_\pm`$, rendering both new wells **linearly unstable** even at zero total $`P_z`$.

**Theorem 8.2 (Rigorous Slow-Time $`H^9`$ Bootstrap and Polarization-Backreacted Duffing Dynamics).**
Fix small $`a > 0`$, set $`s = s_c(a) - \varepsilon^2`$, and release from rest on the relaxed slice ($`Z = 0`$, $`\delta(0) = \varepsilon d_0`$, velocity purely rotational tuned to $`Q_0`$) inside the joint-shift class. Using Routh reduction on the cyclic global phase and an $`H^9`$ energy/elliptic bootstrap on $`v_j = \partial_t^j X`$ ($`1 \le j \le 8`$) closing $`\lVert X\rVert_{H^9} \le K\varepsilon`$ and $`\sum_{j=1}^9 \lVert v_j\rVert_{H^{9-j}} \le K\varepsilon^2`$ on every fixed slow-time horizon $`0 \le t \le T/\varepsilon`$ for sufficiently small $`\varepsilon > 0`$, the scaled amplitude $`\delta/\varepsilon`$ converges uniformly to the exact solution of

```math
\mathcal{M}\,d''(\tau) = 2 A_a d - 4 B_a^* d^3, \qquad d(0) = d_0, \qquad d'(0) = 0, \qquad \tau = \varepsilon t,
```

with **polarization-backreacted effective mass** (because the orthogonal polarization in the complex line $`\zeta`$ is dynamically excited via $`g_0 \approx 2.030160`$ from §7 and cannot be frozen to $`Z = 0`$)

```math
\mathcal{M} = M_{00} + (g, H^{-1} g) = \frac{1}{2}\left(m + \frac{g_0^2}{L_\perp - L}\right) + O(a^2) \approx 3.493 + O(a^2) > 0,
```

where $`L_\perp \approx 1.212006`$ is the orthogonal curvature of $`\zeta`$. In normalized variables $`r = d/d_*`$ ($`d_* = \sqrt{A_a/(2 B_a^*)} \approx 2.636`$), $`\sigma = \tau\sqrt{2 A_a/\mathcal{M}}`$ ($`\sigma/(a\varepsilon t) \approx 0.7624`$), $`r'' = r - r^3`$ sharply separates single-well oscillations ($`0 < r(0) < \sqrt{2}`$, e.g. $`r(0) = 1/2`$ growing to $`\sqrt{7}/2`$ and returning without zero crossing) from sign-reversing double-well oscillations ($`r(0) > \sqrt{2}`$, e.g. $`r(0) = 2`$ crossing zero to $`-2`$ and returning), with strictly distinct energies separated by $`O(\varepsilon^4)`$ and without spontaneous relaxation into either minimum. $`\square`$

### 8.2 Tier II — Verified Numerical Certificates (Package 404 `raw/data.json`, Tables 20–22)

The exact rational-interval `Box` certification of `integrals`, the full `N = 32` `cases` (`coeff`, `relax`, and all `5` direct nonlinear `trials`), and both `paths` (`r_0 = 0.5, 2`: 64-node Gauss–Legendre `period` and Dormand–Prince RK5(4) trajectories over all `129` states) are recomputed independently in pure Python stdlib; the `224×224` integer sums and fine `N = 64` `cases` are audited directly against `packet_404/raw/data.json`.

**Table 20 (Package 404 — Pure-Integer Rational-Interval Certified Brackets (`N = 224`) and Point Values (`N = 64`) for $`s_0, B_{\mathrm{raw}}, B_a, B_Q`$ (`integrals`, `cases`)).**
*Printed interval endpoints are strictly outward-rounded (`floor` on lower, `ceil` on upper to 10 decimal places) from the exact rational `Box` bounds. On $`N = 64`$, optimal relaxation slopes are $`b_0 = 1.074924484`$, $`b_2 = 0.988283555`$, $`c_2 = -3.946540646 \times 10^{-17}`$. Audit maxima (`packet_404/raw/data.json`): `integer` $`\le 2.443 \times 10^{-15}`$, `threshold` `0` (exact), `shift` $`\le 6.939 \times 10^{-18}`$, `stationary` `0` (exact), `cost` `0` (exact).*

| Quantity | Certified Lower Bound | Point Value (`N = 64`) | Certified Upper Bound |
|---|---:|---:|---:|
| Threshold $`s_0`$ | `0.0484717135` | `0.04850008149` | `0.0485285244` |
| Unrelaxed $`B_{\mathrm{raw}}`$ | `0.5137434717` | `0.5138121127` | `0.5138807295` |
| Fixed-Frequency $`B_a`$ | `0.0665688988` | `0.06691388789` | `0.0672599141` |
| Fixed-Charge $`B_Q`$ | `0.0726879511` | `0.07304062669` | `0.0733943592` |

**Table 21 (Package 404 — Direct Unexpanded Nonlinear Conformal Cost Divided by $`\delta^4`$ Across $`\delta = 0.08..0.005`$ and $`N = 32, 64`$ (`trials`)).**
*Halving $`\delta`$ cuts every error to `< 31%` of its previous value ($`O(\delta^2)`$ convergence). Audit maxima (`packet_404/raw/data.json`): `last direct` $`\le 4.266 \times 10^{-5}`$, `grid` $`\le 5.552 \times 10^{-9}`$.*

| $`N`$ | $`\delta`$ | Bare (`b = c = 0`) | Relaxed Fixed-Frequency | Relaxed Fixed-Charge |
|---:|---:|---:|---:|---:|
| `32` | `0.08` | `0.5030756649` | `0.0649589022` | `0.07082250055` |
| `32` | `0.04` | `0.5110918321` | `0.06640213114` | `0.07246138883` |
| `32` | `0.02` | `0.5131297459` | `0.06678447009` | `0.07289422838` |
| `32` | `0.01` | `0.5136413876` | `0.06688142964` | `0.07300391635` |
| `32` | `0.005` | `0.5137694543` | `0.06690588688` | `0.07303156222` |
| `64` | `0.08` | `0.5030756649` | `0.0649589022` | `0.07082250055` |
| `64` | `0.04` | `0.5110918321` | `0.06640213114` | `0.07246138883` |
| `64` | `0.02` | `0.5131297459` | `0.0667844701` | `0.07289422838` |
| `64` | `0.01` | `0.5136413876` | `0.06688143519` | `0.0730039219` |
| `64` | `0.005` | `0.5137694543` | `0.06690588688` | `0.07303156222` |

**Table 22 (Package 404 — Limiting Slow-Time Duffing Trajectories $`r'' = r - r^3`$ Over One Full Period (`paths`, Quarter-Period Samples)).**
*All `129` states across two full periods are audited in `verify_paper_ci.py` ($`\sqrt{7}/2 \approx 1.322875656`$). Audit maxima (`packet_404/raw/data.json`): `period` $`\le 1.643 \times 10^{-11}`$, `energy` $`\le 1.103 \times 10^{-11}`$, `turn` $`\le 1.770 \times 10^{-11}`$, `cross` $`\le 4.746 \times 10^{-12}`$.*

| Start $`r(0)`$ | Period | Period Fraction | $`r`$ | Velocity $`r'`$ |
|---:|---:|---:|---:|---:|
| `0.5` | `5.156165364` | `0` | `0.5` | `0` |
| `0.5` | `5.156165364` | `0.25` | `0.8132882808` | `0.4732206967` |
| `0.5` | `5.156165364` | `0.5` | `1.322875656` | `3.630568068e-13` |
| `0.5` | `5.156165364` | `0.75` | `0.8132882808` | `-0.4732206967` |
| `0.5` | `5.156165364` | `1` | `0.5000000000` | `-1.558371487e-13` |
| `2` | `4.685680337` | `0` | `2` | `0` |
| `2` | `4.685680337` | `0.25` | `2.768722751e-13` | `-2.000000000` |
| `2` | `4.685680337` | `0.5` | `-2.000000000` | `-2.238764729e-12` |
| `2` | `4.685680337` | `0.75` | `-1.279476525e-12` | `2.000000000` |
| `2` | `4.685680337` | `1` | `2.000000000` | `5.936931502e-12` |

---

<a id="p405"></a>
## 9. Package 405: Zero-Energy-Flux Momentum Exchange, Matched-Pressure Counterexample, and All-Spacing Rate Ordering

### 9.1 Tier I — Exact Continuum Theorems (Package 405 `CELL.md`, `RETURN.md`, `SAME.md`, `FREE.md`, `FAR.md`, `ORDER.md`, `REJECTED.md`)

On a prescribed periodic strip of period $`2\ell`$ in $`x`$ and $`2\pi/k`$ ($`k > 0`$) in $`y`$ (homogeneous in $`z`$, integrals per unit transverse $`(y, z)`$-area), consider first the dynamically invariant meridional-winding class

```math
N = R_3(ky)\bigl(\sin\theta(t, x),\, 0,\, \cos\theta(t, x)\bigr), \qquad \theta(t, x + 2\ell) = \theta(t, x) + 2\pi.
```

Set locally $`F^2 = 1 + k^2\sin^2\theta`$ and $`B^2 = 1 + \theta_x^2 - \theta_t^2 > 0`$, so $`\mathcal{L}_0 = 1 - FB`$, and energy density, energy flux (momentum density), and compressive stress are

```math
H = \frac{F(1 + \theta_x^2)}{B} - 1, \qquad P = -\frac{F\theta_t\theta_x}{B}, \qquad S = 1 - \frac{F(1 - \theta_t^2)}{B}, \qquad H_t + P_x = P_t + S_x = 0.
```

Each static profile $`\Theta(x)`$ satisfies $`u = \Theta' = \sqrt{d + k^2\sin^2\Theta}/C`$ with $`0 < C < 1`$, local pressure parameter $`d = 1 - C^2 = S_*(2 - S_*)`$ (where $`S_* = 1 - C`$ is the static background pressure), and half-period $`\ell(C) = \int_0^\pi C(F^2 - C^2)^{-1/2}\,d\theta`$ ($`\Theta(x + \ell) = \Theta(x) + \pi`$). The two half-cells $`[0, \ell]`$ and $`[\ell, 2\ell]`$ carry transverse degrees $`+1`$ and $`-1`$ (net degree $`0`$), zero total Noether charge, and zero spatial momentum when released from rest.

**Theorem 9.1 (All-Amplitude Spacing Convexity, Zero-Energy-Flux Momentum Exchange, and Matched-Pressure Counterexample).**
1. *(Exact all-amplitude spacing bound and polar zero-flux momentum transfer.)* On any interval of length $`L`$ between consecutive equatorial levels $`\pi/2 + j\pi`$ and $`\pi/2 + (j+1)\pi`$, Cauchy–Schwarz gives $`\int H\,dx \ge e(L) = \max_{C\in(0,1)}[(C - 1)L + \int_0^\pi\sqrt{F^2 - C^2}\,d\theta]`$ with $`-e'(L) = 1 - C`$ and $`e''(L) = 1/\ell'(C) > 0`$. Thus for every smooth meridional evolution of two half-cells with spacing $`\ell \pm \Delta`$,
   ```math
   E - 2 e(\ell) \ge e(\ell + \Delta) + e(\ell - \Delta) - 2 e(\ell) = e''(\ell)\,\Delta^2 + O(\Delta^4).
   ```
   Under the dynamically preserved reflection $`\theta(t, -x) = -\theta(t, x)`$ ($`\theta(t, 0) = 0, \theta(t, \ell) = \pi`$), the energy flux $`P`$ vanishes **pointwise identically** across both polar boundaries $`x = 0, \ell`$ (conserving each half-cell's energy separately), while local stress transfers opposite momenta via $`\frac{d}{dt}\int_0^\ell P\,dx = S(0) - S(\ell)`$ with $`S(j\ell) = 1 - (1 + \theta_x(j\ell)^2)^{-1/2}`$.
2. *(Restoring eigenmode and matched-pressure opposite-acceleration counterexample.)* Linearizing $`\delta\theta = -u\xi`$ yields $`L_\parallel f = -(pf')' + (pu')'f/u`$ ($`p = C^2/F^2`$) and $`u^2\xi_{tt} = (pu^2\xi_x)_x`$; the lowest odd-periodic eigenmode $`-(pu^2\chi')' = \Omega^2 u^2\chi`$ ($`\chi(0) = \chi(\ell) = 0, \chi(\ell/2) = 1`$) oscillates the equatorial centres by $`\pm\eta\cos\Omega t`$ with restoring boundary impulse $`\delta[S(0) - S(\ell)] = -2Cd\eta\chi'(0)\cos\Omega t = -C\Omega^2\eta\cos\Omega t\int_0^\ell u^2\chi\,dx`$ (zero over a full linear period, nonzero over a quarter-period; realized up to $`O(\eta^2)`$ by smooth nonlinear launches on any fixed number of cycles). Conversely, inverse-map launches $`\theta(0, X + \eta f(X)) = \Theta(X)`$ with $`f = b_\pm + r_\pm h`$ ($`b_\pm''(x_*) = \pm 1`$, $`r_\pm(\eta)`$ tuned to identical half-cell energy) match total energy, zero momentum, zero charge, initial centre positions and slopes, AND boundary stress $`S(0) - S(\ell)`$ over a finite time window (hence identical energy-centre acceleration $`\ddot X_H = [S(0) - S(\ell)]/E_{\mathrm{cell}}`$) while giving **strictly opposite geometric-centre accelerations** $`\ddot x_{\mathrm{centre}}(0) = \eta b_\pm''(x_*)/(1 + u(x_*)^2)`$.

**Theorem 9.2 (Azimuthal Companion Instability, Exact All-Spacing Ordering $`0 < \Omega^2 < d < \Gamma^2`$, and Large-Spacing Asymptotics).**
Release the meridional restriction via the globally regular coordinate $`N = R_3(ky)(\sqrt{1 - v^2}\sin\theta,\, v,\, \sqrt{1 - v^2}\cos\theta)`$.

1. *(Exact operator shift and companion instability.)* Reflection $`v \mapsto -v`$ decouples the second variation cleanly: $`v`$ has kinetic metric $`1/C`$ and normalized spatial operator
   ```math
   L_\perp = L_\parallel - d W, \qquad W = \frac{1}{F^2} + \frac{2k^2\cos^2\Theta}{F^4} > 0,
   ```
   because global azimuth rotation $`\sin\Theta`$ lies in $`\ker L_\perp`$ while $`L_\parallel\sin\Theta = dW\sin\Theta`$. Testing $`u > 0`$ (the zero mode of $`L_\parallel`$) yields a strictly negative eigenvalue $`-\Gamma^2 < 0`$ on periodic $`[0, \ell]`$ (representing **opposite** azimuthal turns of the two adjacent half-cells, linearly invisible in $`N_3, H, P, S`$ by $`v \mapsto -v`$ symmetry) satisfying $`d\int_0^\ell W u^2\,dx/\int_0^\ell u^2\,dx \le \Gamma^2 \le d\max W`$.
2. *(Universal strict ordering at every finite spacing.)* Testing $`\sin\Theta`$ in $`L_\parallel`$ and $`u`$ in $`L_\perp`$ gives
   ```math
   \frac{\Omega^2}{d} \le \frac{\int_0^\ell W\sin^2\Theta\,dx}{\int_0^\ell \sin^2\Theta\,dx}, \qquad \frac{\Gamma^2}{d} \ge \frac{\int_0^\ell W u^2\,dx}{\int_0^\ell u^2\,dx}.
   ```
   Rewriting both ratios in the variable $`\theta \in (0, \pi)`$ against the exact reference measure $`\frac{1}{2}\sin\theta\,d\theta`$ (in which $`\int_0^\pi W\frac{1}{2}\sin\theta\,d\theta = 1`$ identically via the antiderivative $`-\cos\theta/F^2`$), $`W(r) = (1 + 2k^2 - k^2 r)/(1 + k^2 r)^2`$ ($`r = \sin^2\theta`$) is **strictly decreasing**, while the two density weights $`\sqrt{r/(d + k^2 r)}`$ and $`\sqrt{(d + k^2 r)/r}`$ are strictly increasing and strictly decreasing respectively. Monotonicity covariance therefore proves, for **every** $`k > 0`$ and **every** $`0 < d < 1`$,
   ```math
   0 < \Omega^2 < d = S_*(2 - S_*) < \Gamma^2.
   ```
   Consequently, over a single linear quarter-period $`t = \pi/(2\Omega)`$ (first equal-spacing restoration), the lowest linear azimuthal eigenmode released from rest grows in amplitude by a factor strictly greater than $`\cosh(\pi/2)`$, and over one full linear restoring cycle $`t = 2\pi/\Omega`$ by strictly more than $`\cosh(2\pi) \approx 267.75`$.
3. *(Exact large-spacing asymptotics.)* Holding $`k > 0`$ fixed as $`d \downarrow 0`$, $`\ell = \frac{2}{k}\log(4k/\sqrt{d}) + o(1)`$, and for every Bloch phase $`\beta`$, $`\lambda_\parallel(\beta)/d = \sin^2(\beta/2) + o(1)`$ and $`\lambda_\perp(\beta)/d = -\cos^2(\beta/2) + o(1)`$; hence $`\Omega \sim \Gamma \sim 4k e^{-k\ell/2}`$, $`e''(\ell) \sim kd/2`$, and $`\cosh(2\pi\Gamma/\Omega) \to \cosh(2\pi)`$, showing that separating the cells slows linear restoration and linear azimuthal growth at asymptotically equal rates. $`\square`$

### 9.2 Tier II — Verified Numerical Certificates (Package 405 `raw/data.json`, Tables 23–25)

All `14` `rows` integral quantities (`length`, `stiff`, `mass`, `weighted`, `upper`) and `28` 5-point static `variations`, all `7` coarse (`n = 80`) `shift` and `normal` shooting eigenvalues and Rayleigh integrals, and all `4` `releases` rows (`n = 256, 512`, `c = 0, 1`) are recomputed independently from scratch in pure Python stdlib; the fine `n = 160` shooting eigenvalues are audited directly against `packet_405/raw/data.json`.

**Table 23 (Package 405 — Meridional-Restoring ($`\Omega^2/d`$) vs. Azimuthal-Instability ($`\Gamma^2/d`$) Rates and All-Spacing Covariance Bounds Across $`k, d, n`$ (`rows`)).**
*Every row satisfies $`0 < \Omega^2/d < \text{Upper} < 1 < \text{Lower} < \Gamma^2/d < 1 + 2k^2`$. Audit maxima (`packet_405/raw/data.json`): `edge shift` $`\le 1.949 \times 10^{-11}`$, `edge normal` $`\le 1.193 \times 10^{-12}`$, `force` $`\le 2.468 \times 10^{-10}`$, `Rayleigh shift` $`\le 2.005 \times 10^{-7}`$, `Rayleigh normal` $`\le 9.866 \times 10^{-10}`$, `grid` $`\le 2.021 \times 10^{-7}`$, `frequency` $`\le 2.198 \times 10^{-9}`$, `asymptotic length` $`\le 4.243 \times 10^{-4}`$, `asymptotic stiffness` $`\le 6.232 \times 10^{-4}`$.*

| $`k`$ | $`d`$ | $`n`$ | Half-Period $`\ell`$ | Stiffness $`e''(\ell)`$ | $`\Omega^2/d`$ | Upper Bound | Lower Bound | $`\Gamma^2/d`$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `1` | `0.25` | `80` | `3.496847456` | `0.1286721557` | `0.8911950597` | `0.9080689973` | `1.196769576` | `1.279300719` |
| `1` | `0.25` | `160` | `3.496847456` | `0.1286721557` | `0.8911950575` | `0.9080689973` | `1.196769576` | `1.279300719` |
| `1` | `0.0625` | `80` | `5.317100939` | `0.02914335167` | `0.943657739` | `0.9516567057` | `1.091028023` | `1.113583874` |
| `1` | `0.0625` | `160` | `5.317100939` | `0.02914335167` | `0.9436577379` | `0.9516567057` | `1.091028023` | `1.113583874` |
| `1` | `0.01` | `80` | `7.327470529` | `0.004867808137` | `0.9828704142` | `0.9848358813` | `1.024110348` | `1.027120236` |
| `1` | `0.01` | `160` | `7.327470529` | `0.004867808137` | `0.9828704129` | `0.9848358813` | `1.024110348` | `1.027120236` |
| `1` | `0.001` | `80` | `9.673584525` | `0.0004977599801` | `0.9971582063` | `0.9973930937` | `1.003586904` | `1.00384569` |
| `1` | `0.001` | `160` | `9.673584525` | `0.0004977599801` | `0.9971582064` | `0.9973930937` | `1.003586904` | `1.00384569` |
| `1` | `0.0001` | `80` | `11.9820804` | `4.996883e-05` | `0.9996008575` | `0.9996252946` | `1.000474384` | `1.000499247` |
| `1` | `0.0001` | `160` | `11.98208039` | `4.99688401e-05` | `0.9996008591` | `0.9996252946` | `1.000474384` | `1.000499247` |
| `0.5` | `0.01` | `80` | `11.84503011` | `0.002409529526` | `0.9888124895` | `0.9893083919` | `1.018293804` | `1.019275628` |
| `0.5` | `0.01` | `160` | `11.84503011` | `0.002409529526` | `0.9888124881` | `0.9893083919` | `1.018293804` | `1.019275628` |
| `2` | `0.01` | `80` | `4.357961086` | `0.00973727074` | `0.9765368259` | `0.9818613203` | `1.027653023` | `1.034790691` |
| `2` | `0.01` | `160` | `4.357961086` | `0.00973727074` | `0.9765368259` | `0.9818613203` | `1.027653023` | `1.034790692` |

**Table 24 (Package 405 — Independent Five-Point Static Second-Variation Checks of $`L_\parallel`$ (Type `0`, Positive) and $`L_\perp`$ (Type `1`, Negative) on Finest Grid `n = 160` (`variations`)).**
*Audit maximum (`packet_405/raw/data.json`): `variation` $`\le 5.914 \times 10^{-10}`$.*

| $`k`$ | $`d`$ | Type | Analytic Theory | FD Step `0.006` | FD Step `0.003` |
|---:|---:|---:|---:|---:|---:|
| `1` | `0.25` | `0` | `0.2768016789` | `0.2768016789` | `0.2768016791` |
| `1` | `0.25` | `1` | `-0.6307415075` | `-0.630741508` | `-0.6307415074` |
| `1` | `0.0625` | `0` | `0.1037353114` | `0.1037353113` | `0.1037353111` |
| `1` | `0.0625` | `1` | `-0.1414209064` | `-0.141420907` | `-0.1414209066` |
| `1` | `0.01` | `0` | `0.01918978568` | `0.01918978566` | `0.01918978556` |
| `1` | `0.01` | `1` | `-0.02070378169` | `-0.02070378224` | `-0.02070378167` |
| `1` | `0.001` | `0` | `0.001988468275` | `0.001988468278` | `0.001988468275` |
| `1` | `0.001` | `1` | `-0.002010522099` | `-0.002010522583` | `-0.002010522177` |
| `1` | `0.0001` | `0` | `0.0001998501797` | `0.0001998501745` | `0.0001998502351` |
| `1` | `0.0001` | `1` | `-0.0002001398075` | `-0.0002001403323` | `-0.00020013988` |
| `0.5` | `0.01` | `0` | `0.03724308887` | `0.03724308892` | `0.03724308885` |
| `0.5` | `0.01` | `1` | `-0.04189468319` | `-0.04189468355` | `-0.04189468324` |
| `2` | `0.01` | `0` | `0.009673295894` | `0.009673295749` | `0.009673295983` |
| `2` | `0.01` | `1` | `-0.01031344492` | `-0.01031344541` | `-0.0103134449` |

**Table 25 (Package 405 — Matched-Energy, Matched-Boundary-Pressure Counterexample ($`k = 1, d = 1/4, \eta = 0.04`$) With Opposite Geometric-Centre Accelerations (`releases`)).**
*Both profiles (`c = 0` vs. `c = 1`) match half-cell energy (`2.161121484`) and polar pressure difference (`-0.01000550139`) identically while giving opposite equatorial-centre accelerations (`-0.025` vs. `+0.025`). Audit maxima (`packet_405/raw/data.json`): `energy` `0` (exact), `pressure` $`\le 1.111 \times 10^{-16}`$, `acceleration` $`\le 2.373 \times 10^{-9}`$, `release grid` $`\le 1.325 \times 10^{-6}`$.*

| Nodes $`n`$ | Shape $`c`$ | Matched $`r`$ | Min Jacobian $`J`$ | Half-Cell Energy | $`S(0) - S(\ell)`$ | Centre Acceleration |
|---:|---:|---:|---:|---:|---:|---:|
| `256` | `0` | `1.030032098` | `0.7476256813` | `2.161121484` | `-0.01000550139` | `-0.02499999985` |
| `256` | `1` | `1.026192278` | `0.7486696677` | `2.161121484` | `-0.01000550139` | `0.02499999763` |
| `512` | `0` | `1.030030773` | `0.746871569` | `2.161121484` | `-0.01000550139` | `-0.02499999985` |
| `512` | `1` | `1.026190985` | `0.747918234` | `2.161121484` | `-0.01000550139` | `0.02499999763` |

---

## 10. Structural Synthesis Across Packages 398–405

Taken together, Packages `398–405` establish a unified diagnostic map of **confinement, symmetry protection, and multi-cell instability** for exact localized and periodic coherent states of the pure root action $`\mathcal{L}_0 = 1 - \sqrt{D}`$:

1. **Why one-dimensional or single-cell proxies systematically miss genuine PDE instabilities:** Four independent theorems in this monograph refute single-channel stability shortcuts: (i) in §3 (Package 399), a rotating meridian can be strongly stabilized against pure transverse area scaling ($`(h, L_Q h) \approx +10.05 > 0`$) yet still suffer a real exponentially growing radial–phase eigenmode ($`\lambda \approx 0.0165`$) whenever $`Q' > 0`$, exposed by the mixed descent direction $`v = \theta_\omega - (Q'/q_s)h`$; (ii) in §4 (Package 400), a single-cell orbitally stable rotating meridian (under symmetry $`S`$ or $`B`$ of §2) develops a long-wavelength transverse bending instability $`\lambda^2 = (l\mathcal{P}/E)\kappa^2 + O(\kappa^4)`$ on any sufficiently long multi-period cylinder, and freezing section tilt reverses the sign; (iii) in §§6–7 (Packages 402–403), exact quarter-turn gyroscopic stabilization on a single square degree-2 torus ($`u^2 - mh > 0`$) fails for suitable longitudinal wavenumbers upon **either** a fixed slight rectangular aspect deformation ($`b \neq 1`$) at sufficiently small rotation speed **or** allowing neighbouring unmodified square cells to carry any small nonzero Bloch phase $`p \neq 0`$ (with checkerboard $`(\pi, \pi)`$ unstable already at $`k_z = 0`$); and (iv) in §9 (Package 405), all-amplitude meridional spacing convexity ($`e''(\ell) > 0`$) is strictly outpaced at **every** finite spacing by the linearly invisible azimuthal companion instability ($`0 < \Omega^2 < S_*(2 - S_*) < \Gamma^2`$).
2. **Sharp boundaries between symmetry-protected wells and unrestricted dynamics:** Conversely, exact dynamically invariant symmetry classes **do** support local constrained energy wells and slow-time oscillations inside $`\mathcal{L}_0`$: under the small-parameter and smooth-tube hypotheses, reflection symmetry $`B`$ in §2 (Package 398) protects rotating meridians even when half-period shift $`S`$ is broken; the conserved energy-momentum-degree defect in §5 (Package 401) eliminates normalizable exponential Floquet growth completely on null holomorphic helices at any matched positive ratio $`0 < \mathcal{P}/E < 1`$ (the separated group and phase arrests are proved in the specified zero-pressure example); and the joint-shift symmetry class in §8 (Package 404) sustains integer-certified relaxed positive quartic wells ($`B_Q \in (0.071, 0.075)`$) and rigorous $`H^9`$-controlled slow-time Duffing dynamics on $`O(1/\varepsilon)`$ horizons — while proving cleanly that releasing the symmetry constraints restores the $`(\pi, \pi)`$ linear instability.
3. **Strict scope limits preserved across all eight packages:** Every period-bound, bending, gyroscopic, quartic-well, and strip-ordering theorem above operates on prescribed spatial cylinders or periodic tori/strips (or open planes with infinite-length helical columns in §5); none claims spontaneous nucleation from neutral vacuum, unconditional global-in-time stability without symmetry restrictions, or direct transfer to compactly localized three-dimensional closed rings in $`\mathbb{R}^3`$.

---

## 11. Tier III — Unified `32`-Item `OPEN` Ledger Across Packages `398–405`

All `32` open pure-PDE problems (`4` per package across Packages `398–405`) are preserved verbatim in `packet_398..405/OPEN.md` inside `PAPER_CI_PRIMARY_INPUTS.zip` and summarized below without closure claims.

**Table 26 (Unified `32`-Item `OPEN` Ledger Across Packages `398–405`).**

| Open ID | Pkg | Unresolved Pure-PDE Problem | Archive Source | Status |
|---|---:|---|---|---|
| `OPEN-398.1` | 398 | Determine whether an exact plateau-and-edge rotating cycle exists at $`c = 1`$ or in the transition layer $`c = 1 + O(\mu)`$ satisfying the radial balance $`H`$ at both axis and edge | `packet_398/OPEN.md` | OPEN |
| `OPEN-398.2` | 398 | Establish the sign of $`M'(c)`$, possible radial-profile multiplicity, and the full four-polarization spectrum in class $`S`$ beyond small $`c`$ across $`(0, 1)`$ | `packet_398/OPEN.md` | OPEN |
| `OPEN-398.3` | 398 | Without both symmetries $`S`$ and $`B`$, find or exclude a growing localized response in the joint scaling ($`O(1/\mu)`$ width, $`O(\sqrt{\mu})`$ amplitude) distinct from free axial-charge radiation | `packet_398/OPEN.md` | OPEN |
| `OPEN-398.4` | 398 | Establish long-time strong-norm control and convergence (or non-convergence) to a nearby cycle, and test tail compatibility separately in $`k \le \lvert\omega\rvert`$ outside the proven exclusion | `packet_398/OPEN.md` | OPEN |
| `OPEN-399.1` | 399 | Obtain a posteriori continuum certification of the stationary profile, charge slope, growing mode, and $`O(10^{-4})`$ equal-charge energy gap (including exterior tail) at $`k = \pi/2, \omega = 1.52`$ | `packet_399/OPEN.md` | OPEN |
| `OPEN-399.2` | 399 | Audit all symmetry-breaking channels (including the open $`x`$-zero mode and non-radial/non-cosine sectors of $`L`$) for the higher-frequency equal-charge candidate $`\omega_2 \approx 1.53939`$ | `packet_399/OPEN.md` | OPEN |
| `OPEN-399.3` | 399 | Determine the nonlinear dynamical outcomes along both signs of the growing mode at equal $`Q`$, accounting for radiated energy and carried charge | `packet_399/OPEN.md` | OPEN |
| `OPEN-399.4` | 399 | Determine whether ordered-profile charge monotonicity extends to profiles with non-coincident nodal surfaces when the nodal boundary term is included | `packet_399/OPEN.md` | OPEN |
| `OPEN-400.1` | 400 | Determine whether self-consistent rotating profiles without a global nodal graph (e.g. carrying internal spatial phase) can achieve zero or negative longitudinal pressure $`\mathcal{P}`$, and whether antisymmetry alone enforces a nodal graph | `packet_400/OPEN.md` | OPEN |
| `OPEN-400.2` | 400 | Determine the upper boundary of the bending-instability band and its scaling as the spectral gap $`k - \omega \to 0`$ closes or when $`\ker L`$ and $`\ker P`$ become degenerate | `packet_400/OPEN.md` | OPEN |
| `OPEN-400.3` | 400 | Determine the nonlinear fate of the growing transverse bend at fixed total charge and momentum (lateral separation, spreading, or cell-number change) and test free spatial closure without a prescribed cylinder | `packet_400/OPEN.md` | OPEN |
| `OPEN-400.4` | 400 | Certify the continuum existence and spectral-kernel hypotheses of Theorem 4.2 without finite-element truncation at the Package 399 control address $`k = \pi/2, \omega = 1.52`$ | `packet_400/OPEN.md` | OPEN |
| `OPEN-401.1` | 401 | Determine whether $`d^2\Omega/d\kappa^2 \neq 0`$ at the group-arrest point $`v_g = 0`$ and compute the leading nonlinear response of a narrow arrested wavepacket (spreading, profile shift, and higher-angular leakage) | `packet_401/OPEN.md` | OPEN |
| `OPEN-401.2` | 401 | Test whether the stationary linear phase-arrest bend ($`\Omega = 0`$) continues to a genuine nonlinearly bent equilibrium modulo resonances with exact luminal shifts | `packet_401/OPEN.md` | OPEN |
| `OPEN-401.3` | 401 | Compute the transverse radiated work, spectral density, and possible zeros for localized launches in the opposite-winding sector ($`\kappa > 0`$) where no normalizable second branch exists | `packet_401/OPEN.md` | OPEN |
| `OPEN-401.4` | 401 | Determine how the bending-vs.-arrest dichotomy changes on an open transverse plane with zero net longitudinal momentum flux and no common nodal section (including degree-zero transverse profiles) | `packet_401/OPEN.md` | OPEN |
| `OPEN-402.1` | 402 | Determine the period-vs.-amplitude curvature, off-class spectrum, and multi-period longitudinal stability of the exact modulated relative-equilibrium branch `402 WAVE` | `packet_402/OPEN.md` | OPEN |
| `OPEN-402.2` | 402 | Determine the full two-dimensional Bloch stability diagram of the rotating square torus (partially resolved by Package 403 for small $`p \neq 0`$ and $`(\pi, 0), (\pi, \pi)`$, still open across the full Brillouin interior) | `packet_402/OPEN.md` | OPEN |
| `OPEN-402.3` | 402 | Compute the leading nonlinear energy exchange between sectors carrying opposite-sign quadratic Hamiltonians once distinct rotating frames can no longer decouple them | `packet_402/OPEN.md` | OPEN |
| `OPEN-402.4` | 402 | Determine whether an open-plane configuration without a common node admits a zero-longitudinal-momentum gyroscopic confinement mechanism analogous to the periodic degree-2 torus | `packet_402/OPEN.md` | OPEN |
| `OPEN-403.1` | 403 | Compute the leading asymptotic scaling of the narrow unstable band width and growth rate as Bloch phase $`p \to 0`$, including the joint limit with $`a \to 0`$ | `packet_403/OPEN.md` | OPEN |
| `OPEN-403.2` | 403 | Map which transverse Bloch phases destabilize a strictly fixed longitudinal period — in particular the continuation of the $`(\pi, \pi)`$ branch at $`k_z = 0`$ and the `402 EQUAL` harmonic across arbitrary transverse phases | `packet_403/OPEN.md` | OPEN |
| `OPEN-403.3` | 403 | Determine the nonlinear evolution of neighbouring-cell instabilities beyond the linear regime (critical colour-fibre motion and inter-cell work transfer under one-axis vs. two-axis alternation) | `packet_403/OPEN.md` | OPEN |
| `OPEN-403.4` | 403 | Determine whether large-amplitude modulated equilibria far from bifurcation can regain stability or whether another support possesses positive energy for all relative neighbouring-cell motions | `packet_403/OPEN.md` | OPEN |
| `OPEN-404.1` | 404 | Determine whether an analogous branch of nonlinear local minima exists once the $`k_z = 0`$ checkerboard alternation mode is released (requiring a different regime or support) | `packet_404/OPEN.md` | OPEN |
| `OPEN-404.2` | 404 | Quantify the persistence lifetime of the new symmetry-restricted wells under small admixture of the excluded $`O(a)`$-growing channel against the slower $`O(a\varepsilon)`$ return frequency | `packet_404/OPEN.md` | OPEN |
| `OPEN-404.3` | 404 | Determine the next-order nonlinear fate of launches initialized on the homoclinic separatrix $`r(0) = \sqrt{2}`$ at finite $`\varepsilon > 0`$ | `packet_404/OPEN.md` | OPEN |
| `OPEN-404.4` | 404 | Determine whether the prescribed longitudinal period and joint-shift constraints can be replaced by an intrinsic dynamical selection mechanism on an open transverse plane | `packet_404/OPEN.md` | OPEN |
| `OPEN-405.1` | 405 | Determine the nonlinear fate of the polar-bypass azimuthal instability ($`v \neq 0`$), including whether second-order coupling shifts centre spacing or destroys equatorial centre identification | `packet_405/OPEN.md` | OPEN |
| `OPEN-405.2` | 405 | Determine whether another configuration of $`\mathcal{L}_0`$ achieves strictly positive quadratic cost simultaneously for relative spacing and internal azimuthal orientation | `packet_405/OPEN.md` | OPEN |
| `OPEN-405.3` | 405 | Establish the joint large-spacing ($`\ell \to \infty`$) and finite-amplitude nonlinear time-scale comparison on $`O(e^{k\ell/2})`$ horizons and compute Floquet exponents of finite-amplitude periodic orbits | `packet_405/OPEN.md` | OPEN |
| `OPEN-405.4` | 405 | Determine the forces and stability when the total strip period $`2\ell`$ is freed or closed inside open three-dimensional space rather than fixed by periodicity | `packet_405/OPEN.md` | OPEN |

---
