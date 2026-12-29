# Study CVII

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. Local notation, section and equation numbers belong to this study. Verify the action and the exterior in each argument. The common starting point is [A–C](../base/CORE.md). References to original tables and computations describe the source edition. A missing line is marked below.

## 1. Model Setup, Provenance, and Epistemological Framework

### 1.1 Unmodified Pure-Root Action and Exact Conserved Currents

We study smooth classical maps $`N : \mathcal{M} \to S^2 \subset \mathbb{R}^3`$ ($`\lvert N\rvert = 1`$) on flat Minkowski spacetime $`(\mathbb{R}^{1,3}, \eta)`$ — on open three-dimensional space $`\mathbb{R}^{1,3}`$ with quiet exterior $`e_3`$ or uniform equatorial rotor $`\phi = at`$ in §§2, 4, 6–9, on spatially periodic 3-tori $`T^3`$ and their finite coverings in §3, and on the flat product of a transverse 2-torus $`\mathbb{C}/\Lambda`$ with a longitudinal domain in §5 — using signature $`(-, +, +, +)`$ and the unmodified, potential-free determinantal root action at $`\alpha = 0`$:

```math
\mathcal{L}_0(N, \partial N) = 1 - \sqrt{D}, \qquad D = -\det(g_{\mu\nu}) > 0, \qquad g_{\mu\nu} = \eta_{\mu\nu} + \partial_\mu N \cdot \partial_\nu N.
```

In any local orthonormal frame of $`T_{N(t,x)} S^2`$, writing $`T = N_t`$, spatial gradient matrix $`X = (N_x, N_y, N_z)`$, spatial pullback $`H = I_2 + X X^\top`$, spacetime pullback $`M = H - T T^\top = I_2 + \partial_\mu N \otimes \partial^\mu N`$, $`d = \sqrt{\det M} = \sqrt{D} > 0`$, and $`R = d M^{-1}`$ ($`\det R = 1`$), the canonical momentum, Hamiltonian density, vacuum-subtracted energy density $`e`$, momentum/energy flux $`p`$, spatial stress $`\Sigma_{ij}`$, topological area-form vector $`\mathcal{B}`$ (with $`F_{\mu\nu} = N\cdot(N_\mu\times N_\nu)`$), and internal $`SO(3)`$ Noether current $`\mathbf{J}^\mu`$ are

```math
\Pi = R T, \qquad h = 1 + e = d + T^\top \Pi = \sqrt{\det H + \Pi^\top H \Pi}, \qquad p_i = -X_i^\top \Pi, \qquad \Sigma_{ij} = X_i^\top R X_j + (1 - d)\delta_{ij},
```

```math
\mathcal{B}_i = \tfrac{1}{2}\epsilon_{ijk}\,N\cdot(N_j\times N_k), \qquad \mathbf{J}^\mu = -\sqrt{D}\,g^{\mu\nu}\,N\times \partial_\nu N, \qquad \partial_\mu T^{\mu\nu} = 0, \qquad \partial_\mu \mathbf{J}^\mu = 0.
```

**Normalization and symbol-disambiguation notice across §§2–9:** Because Packages `446–453` span rotor spin-stress moments (§2), periodic area-form readout (§3), concentrated colour virials (§4), meromorphic cross-sections (§5), small-core string-sheet limits (§§6–8), and circular canonical tubes (§9), notation is local to each section. In particular, symbols reused across sections ($`a, b, c, d, e, f, g, h, j, k, l, m, n, p, q, r, s, t, u, v, w, x, y, z, A, B, C, D, E, F, G, H, I, J, K, L, M, N, P, Q, R, S, T, U, V, W, X, Y, Z, \beta, \gamma, \delta, \kappa, \lambda, \nu, \sigma, \chi, \Omega`$) need not retain their earlier meanings.

### 1.2 Sealed Provenance, Curated Archive, and Two-Tier Verification Scope

Source citations refer to the full sealed packages. The curated ZIP omits the following derivations cited in the section headings: `446/CURRENT.md`, `447/STATIC.md`, `447/READ.md`, `447/BOOST.md`, `448/BALANCE.md`, `449/GRAPH.md`, `450/LIMIT.md`, and `453/CIRCLE.md`. The package numbers here stand for the corresponding `packet_` directories. Their hashes remain in the package seals and the exclusion lists in `manifest.json`.

This monograph is the series' eleventh **eight-package** consolidation, uniting eight consecutive sealed preregistered primary packages:

- **Package 446** (`packet_446/`, sealed commit `280f1df682873269ae5e0407361d5a43ccae9714`, preregistration `efb957bc88a2523dd7e669531abd40125ea2ba9a`, stages `4f663d59c`, `695d0c9d6`, `1aa0bd117`, `ef39ddfb8`, scientific parent `ff31fcd46decc719c56fa53f16a29e64f2a30c73`),
- **Package 447** (`packet_447/`, sealed commit `cfa7a0a2149f87fa9ec709042049146595aa279d`, preregistration `dd22e3eb242bf01dbd9368d66f9940430f44a0bf`, stages `1eaef4391`, `7a1af36c4`, `399e015cc`, `7390fcd57`, `0a88094f1`, scientific parent `280f1df682873269ae5e0407361d5a43ccae9714`),
- **Package 448** (`packet_448/`, sealed commit `7fe60855109cca32f3f2b1ea041537818f0c7220`, preregistration `b563e1096f9eca992b8fb46d3e820a1b75b49f80`, stages `efb70b321`, `71908025e`, `4dcabf6f0`, scientific parent `cfa7a0a2149f87fa9ec709042049146595aa279d`),
- **Package 449** (`packet_449/`, sealed commit `aa2bfaf5462177ff6cc111db7ef98c27f418c6e7`, preregistration `fdeded4ed5f2c163269438e82e84aff9422681ff`, stages `a32953d8d`, `93c7c43f0`, `09ce8b01d`, scientific parent `7fe60855109cca32f3f2b1ea041537818f0c7220`),
- **Package 450** (`packet_450/`, sealed commit `8acb1319e94eebcccdc61b2a5d6b1ece18361c02`, preregistration `96fcaee449a5bd6eb2371ff12cda28123fc1cc91`, stages `894ab88f2`, `09ab39c4e`, `627fafedd`, scientific parent `aa2bfaf5462177ff6cc111db7ef98c27f418c6e7`),
- **Package 451** (`packet_451/`, sealed commit `8358d028cff3b23558f3a84a9085af99675075aa`, preregistration `9e1da6e18e228d89a570cbfa7fa100661db9e789`, stages `1cf787bbf`, `63ed570bd`, `86d9419e9`, `f5ed9367d`, scientific parent `8acb1319e94eebcccdc61b2a5d6b1ece18361c02`),
- **Package 452** (`packet_452/`, sealed commit `9d6f5ca11cd3e4df0d9871dc9c03ec0156b64d81`, preregistration `2cdef46ab8b32f613807450e4fb219acffdd7fc3`, stages `432b23925`, `9bc723ec3`, `b8ef0a09d`, `f2710e115`, `01f067f23`, scientific parent `8358d028cff3b23558f3a84a9085af99675075aa`),
- **Package 453** (`packet_453/`, sealed commit `e1b51303616844dd6e091f9b0ffb10882a37716e`, preregistration `d1fb9e79ecbdb3993ef71926637c30dfb01fdbbf`, stages `ef06778fe`, `7aef286e8`, `e8b854e4f`, `a0c246f4d`, scientific parent `9d6f5ca11cd3e4df0d9871dc9c03ec0156b64d81`).

The accompanying archive `PAPER_CVII_PRIMARY_INPUTS.zip` is a deterministic **curated primary-evidence subset** bundling **71 of 170** source `SHA256SUMS` entries (`61` clean verbatim pure-PDE `.md` derivations, open ledgers, exclusion records, test summaries, refinement/control diagnostics, and the `packet_453/CORRECTION.md` erratum log — including all `8` `packet_446..453/OPEN.md` and `8` `packet_446..453/REJECTED.md` files — plus all `10` clean verbatim primary numerical certificates `packet_446..453/raw/data.json`, `packet_446/raw/linear.json`, and `packet_447/raw/first.json`), together with all `8` clean verbatim package `SHA256SUMS` manifests and root `manifest.json` (`80` ZIP members total, fixed UTC timestamp `2026-12-18 00:00:00`, `extra_len=0`, zero macOS resource forks, zero staging placeholders). All `99` omitted entries — eight setup files whose headers carry an internal repository cross-link (`446/CURRENT.md`, `447/BOOST.md`, `447/READ.md`, `447/STATIC.md`, `448/BALANCE.md`, `449/GRAPH.md`, `450/LIMIT.md`, `453/CIRCLE.md`), workflow-linked plans/freeze/readmes/reproduction/tables notes, `INPUTS.sha256`, `source table`, and `science/*` scripts — are itemized by exact SHA-256 and concise neutral reason in `manifest.json`. All pure-PDE setups, theorems, proof sketches, and correction logs are reproduced cleanly in Sections 2–11.

**Honest scope of independent recomputation vs. primary-archive audit (`verify_paper_cvii.py`):**

- **Recomputed independently from scratch in pure Python stdlib:**
  - *Package 446:* **100%** of `tensor` (`30×36` exact linear-equilibrium rank `30`, `6`-generator kernel check, and deterministic orthonormal frame tests), **100%** of `constants` ($`k = 1, 3`$), **100%** of `loops` in **both** `raw/linear.json` (all `8` unrefined GL rows reproducing the exact $`R_0 = 256`$ failures) **and** `raw/data.json` (all `8` graded-node GL rows), **100%** of `window` ($`64\pi/15`$), plus `144` deterministic local rotor-work `jets` across all `9` $`(a, k)`$ pairs.
  - *Package 447:* **100%** of `equator` (`3` rows), **100%** of `zero` (`16` exact null-column checks), **100%** of `phase` in **both** `raw/first.json` (central-difference miss) **and** `raw/data.json` (32-point Cauchy contour recovery), **100%** of `covers` (`3` rows), coarse $`n = 64`$ `cols` (all `3` amplitudes via direct Weierstrass $`P(q)`$ grid), $`M = 40`$ `direct` lattice sum, plus deterministic finite-difference `jets` (`trace` and `principal`).
  - *Package 448:* **100%** of `price` (`6` rows), **100%** of `weights` (`3` rows including exact `16×16` Gram matrix rank and minimum eigenvalue via pure-stdlib Jacobi eigensolver), **100%** of `pair` (exact `27`-point least-squares projection and opposite colour signals), plus deterministic complex-step `jets` and `scale` verification across all $`k`$ and $`r`$.
  - *Package 449:* **100%** of `algebra` multiplicity counts (`equal = 8, unequal = 112`) plus deterministic exact integer identity checks (`raw = 0, J = 0`) and annihilator rank-`2` checks, **100%** of `cases` (all `56` rows across all `3` kinds, `3` points, `4` modes, and both steps), **100%** of `small` (all `24` rows), plus deterministic `4×4` complex `jets` verification for `kind = 0, 1`.
  - *Package 450:* **100%** of `loops` ($`n = 32, 64`$ via pure-stdlib FFT antiderivatives and two-wave averages), **100%** of `sphere` ($`n = 16, 32`$ Gauss–Legendre quadratures), plus deterministic `jets` checks across all `4` scales $`r \in \{1, 0.2, 0.03, 0.005\}`$.
  - *Package 451:* **100%** of the entire package — `metric` (`2` rows), `shape` (all `12` rows reproducing the exact $`n = 64`$ Fourier-interpolation miss and analytic derivative recovery), `volume`, `chord`, and `crossing` (all `8` Newton roots via pure-stdlib Gauss–Legendre quadrature).
  - *Package 452:* **100%** of `control` (`8` rows), **100%** of `double` (`2` rows), **100%** of `match` (`6` GL-Newton contact rows), coarse $`n = 192`$ `degree` (`2` rows: exact Oosterom–Strackee solid-angle sum and two-view polygonal linking), coarse $`N = 7, k = 96`$ `frame` (`4` rows reproducing linking `3`), and coarse $`N = 7, k = 192`$ `path` (`8` rows reproducing `wind = 6`, linking `6` at `0.004/N`, and the `6 -> 3` jump between `t = 0.9` and `t = 1` at `0.04/N`).
  - *Package 453:* **100%** of the entire package — `axis` (`2` values), `knots` (`2` polygonal-linking rows), `plane` (`2` rows via pure-stdlib AGM complete elliptic integrals, Jacobi `sn/cn`, and Bessel $`J_0`$ first zero), `tube` (all `20` Cartesian-sum rows), and `energy` (all `45` rows including the corrected $`\frac{1}{8}\sin^2\beta`$ subleading asymptotics).
- **Audited directly against archived `raw/*.json`:** the numpy-PCG64 random-jet maxima of Packages `446` (`360` jets), `447` (`62` jets), `448` (`120` jets), `449` (`80` jets and `40` random annihilators), and `450` (`32` random frames); the finer $`n = 96`$ `cols` and $`M = 80`$ `direct` lattice sum of Package `447`; and the finer $`n = 384`$ `degree`, $`N = 7, k = 192`$ / $`N = 19`$ `frame`, and $`N = 7, k = 384`$ / $`N = 19`$ `path` polygons of Package `452`.

> [Line omitted in this extract.]

---

<a id="p446"></a>
## 2. Package 446: Finite-Amplitude Spin-Stress Bounds and Rotor Oriented-Area Angular-Momentum Correction

### 2.1 Tier I — Exact Continuum Theorems (Package 446 `CURRENT.md`, `STRESS.md`, `BOUND.md`, `VORTEX.md`, `CURL.md`, `REFINE.md`, `REJECTED.md`)

On open $`\mathbb{R}^3`$ over a quiet background ($`a = 0`$) or a laboratory equatorial rotor ($`0 < a < 1`$, $`s = \sqrt{1 - a^2}`$, target axis $`e_3`$, $`K = e_3\times N`$, reference charge $`q_0 = a/s`$), we drop the small-amplitude restriction and phase chart of Paper CVI (Package `445`). With $`X_i = \partial_i N`$, $`T = N_t`$, $`M = I_2 + X X^\top - T T^\top > 0`$, $`d = \sqrt{\det M} > 0`$, $`R = d M^{-1}`$ ($`\det R = 1`$ specifically in two tangent dimensions), $`\Pi = R T`$, $`B = X^\top R X`$, $`\Sigma = (s - d)I_3 + B`$, $`q = K^\top R T`$, $`j = -X^\top R K`$, define rotor-subtracted work, work flux, and nonnegative quadratic/deviation densities

```math
w = h - s - a q, \qquad F = p - a j = -X^\top R(T - a K), \qquad A = (T - a K)^\top R(T - a K), \qquad Z = \mathrm{tr}\bigl[R(I_2 - a^2 K K^\top)\bigr] - 2s.
```

**Theorem 2.1 (Finite-Amplitude Work Decomposition, Six-Component Equilibrium Stress Reduction, and Simultaneous Spin-Stress Bounds).**
1. *(Pointwise decomposition and Gram bound.)* At every smooth $`D > 0`$ point,
   ```math
   2w = A + \mathrm{tr}\,B + Z, \qquad Z \ge 2\bigl(\sqrt{1 - a^2\lvert K\rvert^2} - s\bigr) \ge 0, \qquad \lvert F\rvert \le w, \qquad \begin{pmatrix} A & -F^\top \\ -F & B \end{pmatrix} \succeq 0 \quad (\mathrm{rank} \le 2),
   ```
   and $`\lvert d - s\rvert + \lvert p\rvert + \lvert j\rvert \le C_a(w + \sqrt{w})`$. Here $`\lvert F\rvert \le w`$ reflects the laboratory light cone and does not assert a subluminal speed-$`s`$ bound at arbitrary amplitude.
2. *(Cutoff-independent stress reduction to six components.)* Consider rest-frame stationary averages satisfying $`\mathrm{div}\,\bar{F} = 0`$, $`\mathrm{div}\,\bar{\Sigma} = 0`$ on $`\mathbb{R}^3`$, the averaged pointwise inequalities above, and finite $`0 < W = \int\bar{w} < \infty`$, $`I = \int x x^\top \bar{w} < \infty`$ (origin at work centre). Then $`\bar{B}`$ has absolute second moments while $`D_0 = \bar{d} - s \in L^1 + L^2`$. Passing to Fourier space gives $`\widehat{\bar{B}}(k) k = \widehat{D_0}(k) k`$, so the degree-$`\le 2`$ homogeneous Taylor polynomials of $`\widehat{\bar{B}}`$ at $`k = 0`$ force polynomial degree-$`\le 2`$ expansion of $`\widehat{D_0}`$ with $`o(\lvert k\rvert^2)`$ remainder. Consequently, all moments of $`\bar{\Sigma}`$ through second order exist as limits with any fixed smooth compactly supported cutoff $`\chi(x/R_0)`$ ($`\chi \equiv 1`$ near $`0`$), independent of the fixed shape of $`\chi`$, and obey $`\int\bar{\Sigma} = 0`$, $`\int\bar{B} = b I_3`$ ($`b = \int D_0 \ge 0`$), $`\int x_k \bar{\Sigma}_{ij} = 0`$, and
   ```math
   H(u, u; v, v) = \int (v\cdot x)^2 (u^\top \bar{\Sigma} u)\,d^3x = (u\times v)^\top C(u\times v)
   ```
   for a unique translation-invariant real symmetric $`3\times 3`$ matrix $`C`$ (`6` free components at the level of linear equilibrium identities). With $`D_2=\lim_{R_0\to\infty}\int\chi(x/R_0)x x^\top D_0(x)\,d^3x`$, for every unit axis $`n`$ ($`t = n\times x`$, $`y = x - (n\cdot x)n`$, $`r = \lvert y\rvert`$, $`C_n = n^\top C n`$, $`U_\perp = \mathrm{tr}\,U - n^\top U n`$), $`\int t^\top \bar{B} t = (D_2)_\perp + 3C_n`$, $`\int y^\top \bar{B} y = (D_2)_\perp - C_n`$, $`\int r^2 n^\top \bar{B} n = (D_2)_\perp + \mathrm{tr}\,C - C_n`$, and $`C_n = \frac{1}{4}\int(t^\top\bar{B}t - y^\top\bar{B}y)`$ is absolutely convergent without computing $`D_0`$.
3. *(Simultaneous spin-stress inequalities.)* Setting $`A_0 = \int\bar{A}`$, $`A_2 = \int x x^\top \bar{A}`$, $`Z_0 = \int\bar{Z}`$, $`Z_2 = \int x x^\top \bar{Z}`$, $`U = 2W - Z_0 = A_0 + 3b`$, $`Q = 2I - Z_2`$, and $`L = \int x\times\bar{F}`$ ($`L = J - a L_q`$ when $`J, L_q`$ exist with matched cutoffs), every unit axis $`n`$ ($`\ell = n\cdot L`$) satisfies $`\ell^2 \le A_0((D_2)_\perp + 3C_n)`$, $`\ell^2 \le 2b(A_2)_\perp`$, and simultaneously
   ```math
   \bigl(1 + \sqrt{3/2}\bigr)^2 \ell^2 \le U Q_\perp, \qquad \bigl(\sqrt{3} + \sqrt{3/2}\bigr)^2 \ell^2 \le U(Q_\perp + 8C_n - \mathrm{tr}\,C),
   ```
   hence the $`Z`$-free bound $`\lvert n\cdot L\rvert/\sqrt{W I_\perp} \le 2/(1 + \sqrt{3/2}) < 1`$ ($`W I_\perp > 0`$). Equivalently, across all axes simultaneously, $`U P(Q) - c_1 L L^\top \succeq 0`$ and $`U[P(Q) + 8C - \mathrm{tr}(C)I_3] - c_2 L L^\top \succeq 0`$ ($`P(H) = \mathrm{tr}(H)I_3 - H`$, $`c_1 = (1 + \sqrt{3/2})^2`$, $`c_2 = (\sqrt{3} + \sqrt{3/2})^2`$). These are **conditional necessary equilibrium inequalities** and do not establish existence of a nontrivial stationary solution.

**Theorem 2.2 (Rotor Oriented-Area Decomposition, Single-Slice Unboundedness of $`\lvert J_z\rvert/\sqrt{W I_\perp}`$, and Window Sensitivity).**
1. *(Joint rotor angular-momentum bound and oriented-area correction.)* For $`0 < a < 1`$, $`q_0 = a/s`$, define globally $`c_i = K\cdot X_i`$, $`p_* = p + q_0 c`$, and $`G = (p_* - F)/q_0 = X^\top(I_2 - s R)K`$. Then $`\nabla\times c = 2N_3\mathcal{B}`$, $`\lvert n\cdot\mathcal{B}\rvert \le \frac{1}{2}\mathrm{tr}_{\perp n} B \le w`$, and $`\lvert v\cdot G\rvert^2 \le Z\,v^\top B v`$ (so $`\lvert p_*\rvert \le w/s`$, $`\lvert G\rvert \le w`$, and $`L_* = \int x\times\bar{p}_*`$, $`L_G = (L_* - L)/q_0`$ converge absolutely). Under the stationary-average and finite-moment hypotheses of Theorem 2.1(2), combining $`F`$ and $`G`$ gives
   ```math
   \bigl(1 + \sqrt{3/2}\bigr)^2\bigl[(n\cdot L)^2 + (n\cdot L_G)^2\bigr] \le 4W I_\perp, \qquad \bigl(\sqrt{3} + \sqrt{3/2}\bigr)^2\bigl[(n\cdot L)^2 + (n\cdot L_G)^2\bigr] \le 2W(2I_\perp + 8C_n - \mathrm{tr}\,C).
   ```
   Under spherical cutoffs $`\chi(\lvert x\rvert/R_0)`$ (assuming existence of local averages and distributional commutation with spatial derivatives),
   ```math
   J^{\mathrm{sph}} = L_* + q_0 V, \qquad V = \int \lvert x\rvert^2\,\overline{N_3\mathcal{B}}, \qquad \lvert n\cdot V\rvert \le I_\perp, \qquad \lvert n\cdot J^{\mathrm{sph}}\rvert \le \frac{2\sqrt{W I_\perp}}{s(1 + \sqrt{3/2})} + \frac{a}{s} I_\perp.
   ```
2. *(Single-slice counterexample to $`\sqrt{W I_\perp}`$ bounding $`J`$.)* On a single Cauchy slice at any $`0 < a < 1`$ and $`R_0 > 1`$ ($`\delta = 1/R_0`$), setting $`y = (r - 3)^2 + (l - 3)^2`$ in dimensionless cylindrical coordinates $`(r, \varphi, l) = (\rho/R_0, \varphi, z/R_0)`$, $`\beta = e^{-y/(1 - y)}`$ for $`y < 1`$ (`0` otherwise), $`U = 1 - \beta + \beta e^{i\varphi}`$, $`N = (\mathrm{Re}\,U, \mathrm{Im}\,U, \delta\beta)/\sqrt{\lvert U\rvert^2 + \delta^2\beta^2}`$ in $`z \ge 0`$ extended by inversion $`N(x) = N(-x)`$ to two disjoint tori, and $`\Pi = q_0 K`$ everywhere yields smooth compact-deviation $`D > 0`$ data with exact $`P = 0`$ and work centre at the origin obeying $`W \le C_a R_0(1 + \log R_0)`$, $`I_\perp \le C_a R_0^3(1 + \log R_0)`$, and
   ```math
   \lim_{R_0 \to \infty} R_0^{-3} J_z = -\frac{12\pi^2 a}{s}\frac{\log 2}{1 + \log 2}.
   ```
   Hence $`\lvert J_z\rvert/\sqrt{W I_\perp} \gtrsim R_0/(1 + \log R_0)`$ is unbounded over single-slice Cauchy data (the counterexample applies to a single slice and does not establish whether free evolution sustains this ratio in stationary averages).
3. *(Window-shape sensitivity on a rotor.)* On an equatorial slice with $`\Pi = q_0 K`$ and phase $`\phi = \lvert x\rvert^{-3}\,2\hat{x}_1\hat{x}_2`$ outside the unit ball (smoothly cut off inside), $`I < \infty`$ and $`V = L_* = J^{\mathrm{sph}} = 0`$, yet adding an anisotropic cutoff perturbation $`\lambda g(\lvert x\rvert/R_0) D(\hat{x})`$ ($`D = 2(\hat{x}_1^2 - \hat{x}_2^2)`$) with smooth $`g`$ supported on the transition annulus and $`\lambda\int g(u)\,du/u\ne0`$ shifts $`J_z`$ at every large $`R_0`$ by $`-q_0\lambda(64\pi/15)\int g(u)\,du/u \neq 0`$. Thus finite $`I`$ alone does not make $`J`$ independent of arbitrary smooth window shapes on a rotor (in contrast to the six equilibrium stress moments $`C`$). $`\square`$

### 2.2 Tier II — Verified Numerical Certificates (Package 446 `raw/data.json`, `raw/linear.json`, Tables 1–3)

**100%** of `tensor`, `constants`, `window`, and `loops` in **both** `raw/linear.json` and `raw/data.json`, together with `144` deterministic local rotor-work jets across all `9` $`(a, k)`$ pairs, are recomputed independently from scratch in pure Python stdlib; the numpy-PCG64 `360`-jet maxima in Table 1 are audited directly against `packet_446/raw/data.json`.

**Table 1 (Package 446 — Local Finite-Amplitude Rotor-Work, Gram-Rank, and Area-Split Residuals Across $`a \in \{0, 0.6, 0.9\}`$ and $`k \in \{0.1, 1, 4\}`$ (`jets`, `tensor`, `constants`, `window`)).**
*Across `360` PCG64 jets (`40` per row), `tensor` confirms linear equilibrium `rank = 30`, free symmetric components `count = 6`, `kernel` `0` (exact), and `frame` $`\le 1.777 \times 10^{-15}`$; `constants` verifies $`c_1 = 4.949489743`$ and $`c_2 = 8.742640687`$ with `coefficient` `0` (exact) and `minimum` $`\le 1.777 \times 10^{-15}`$; and `window` verifies $`64\pi/15 = 13.40412866`$ with `window` $`\le 3.553 \times 10^{-15}`$. Local audit maxima (`packet_446/raw/data.json`): `det` $`\le 4.122 \times 10^{-13}`$, `cost` $`\le 7.519 \times 10^{-13}`$, `flux` `0` (exact), `area` `0` (exact), `split` $`\le 7.957 \times 10^{-15}`$, `gram` $`\le 3.064 \times 10^{-13}`$.*

| $`a`$ | $`k`$ | `det` | `cost` | `flux` | `area` | `split` | `gram` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `0` | `0.1` | `5.551115123e-16` | `6.626643678e-16` | `0` | `0` | `0` | `1.7945749e-17` |
| `0` | `1` | `1.776356839e-15` | `4.440892099e-15` | `0` | `0` | `0` | `2.403329845e-15` |
| `0` | `4` | `2.415845302e-13` | `4.680700272e-13` | `0` | `0` | `0` | `2.228063919e-13` |
| `0.6` | `0.1` | `3.330669074e-16` | `4.996003611e-16` | `0` | `0` | `2.447921443e-17` | `2.451716351e-17` |
| `0.6` | `1` | `5.329070518e-15` | `9.769962617e-15` | `0` | `0` | `5.268078445e-16` | `5.381982014e-15` |
| `0.6` | `4` | `1.10134124e-13` | `2.162714452e-13` | `0` | `0` | `6.634221268e-15` | `7.59158857e-14` |
| `0.9` | `0.1` | `4.440892099e-16` | `8.881784197e-16` | `0` | `0` | `7.04648007e-17` | `4.998408222e-17` |
| `0.9` | `1` | `3.996802889e-15` | `6.550315845e-15` | `0` | `0` | `1.350644603e-15` | `2.955516438e-15` |
| `0.9` | `4` | `4.121147867e-13` | `7.518430323e-13` | `0` | `0` | `7.956512279e-15` | `3.063408481e-13` |

**Table 2 (Package 446 — Recorded Initial Direct-Quadrature Failure at $`R_0 = 256`$ (`raw/linear.json`, `REFINE.md`)).**
*Preserved verbatim without hiding the failure: ungraded Gauss–Legendre nodes fail the preregistered $`10^{-6}`$ two-method tolerance at $`R_0 = 256`$ on both orders (`0.0005734148695` at $`n = 128`$ and `2.076872974e-06` at $`n = 192`$) because the transition width around $`y_0 = \log 2/(1 + \log 2)`$ shrinks with $`\delta = 1/R_0`$.*

| $`n`$ | $`R_0`$ | Direct $`R_0^{-3} J_z`$ | Area Moment $`R_0^{-3} q_0 V_z`$ | Analytic Limit | Angular Err | Two-Method Gap $`\lvert J - V\rvert`$ |
|---:|---:|---:|---:|---:|---:|---:|
| `128` | `4` | `-33.38118376` | `-33.38118376` | `-36.36411346` | `1.776356839e-15` | `1.769251412e-12` |
| `128` | `16` | `-36.0830277` | `-36.0830277` | `-36.36411346` | `8.881784197e-16` | `8.014922059e-12` |
| `128` | `64` | `-36.34101871` | `-36.34101872` | `-36.36411346` | `5.722283541e-16` | `5.474142029e-09` |
| `128` | `256` | `-36.36232747` | `-36.36290088` | `-36.36411346` | `1.776356839e-15` | `0.0005734148695` |
| `192` | `4` | `-33.38118376` | `-33.38118376` | `-36.36411346` | `1.776356839e-15` | `1.61293201e-12` |
| `192` | `16` | `-36.0830277` | `-36.0830277` | `-36.36411346` | `8.881784197e-16` | `7.730704965e-12` |
| `192` | `64` | `-36.34101871` | `-36.34101871` | `-36.36411346` | `5.722283541e-16` | `3.419131644e-11` |
| `192` | `256` | `-36.36232722` | `-36.3623293` | `-36.36411346` | `1.776356839e-15` | `2.076872974e-06` |

**Table 3 (Package 446 — Graded-Node Quadrature Recovery of Rotor Two-Torus Mechanical vs. Area Moments at $`a = 0.6`$ (`raw/data.json`, `loops`)).**
*Applying the preregistered quadratic coordinate grading $`y = y_0 - y_0 u^2`$ and $`y = y_0 + (1 - y_0)u^2`$ (`REFINE.md`, same $`n = 128, 192`$ and tolerances) cuts the two-method gap to $`\le 6.609 \times 10^{-13}`$. Audit maxima (`packet_446/raw/data.json`): `angular` $`\le 1.777 \times 10^{-15}`$, `limit` $`\le 7.106 \times 10^{-15}`$, `two methods` $`\le 6.609 \times 10^{-13}`$, `relative` $`\le 4.913 \times 10^{-5}`$ (at $`R_0 = 256`$), `grid` $`\le 7.319 \times 10^{-13}`$.*

| $`n`$ | $`R_0`$ | Direct $`R_0^{-3} J_z`$ | Area Moment $`R_0^{-3} q_0 V_z`$ | Analytic Limit | Angular Err | Two-Method Gap $`\lvert J - V\rvert`$ |
|---:|---:|---:|---:|---:|---:|---:|
| `128` | `4` | `-33.38118376` | `-33.38118376` | `-36.36411346` | `1.776356839e-15` | `3.481659405e-13` |
| `128` | `16` | `-36.0830277` | `-36.0830277` | `-36.36411346` | `8.881784197e-16` | `4.050093594e-13` |
| `128` | `64` | `-36.34101871` | `-36.34101871` | `-36.36411346` | `5.722283541e-16` | `3.410605132e-13` |
| `128` | `256` | `-36.36232722` | `-36.36232722` | `-36.36411346` | `1.776356839e-15` | `8.526512829e-14` |
| `192` | `4` | `-33.38118376` | `-33.38118376` | `-36.36411346` | `1.776356839e-15` | `3.268496584e-13` |
| `192` | `16` | `-36.0830277` | `-36.0830277` | `-36.36411346` | `8.881784197e-16` | `3.552713679e-13` |
| `192` | `64` | `-36.34101871` | `-36.34101871` | `-36.36411346` | `5.722283541e-16` | `3.7658765e-13` |
| `192` | `256` | `-36.36232722` | `-36.36232722` | `-36.36411346` | `1.776356839e-15` | `6.608047443e-13` |

---

<a id="p447"></a>
## 3. Package 447: Area-Form Visibility, Static Rigidity Dichotomy, Secular Drift, Periodic Pairing Floors, and Lightlike Rank-3 Transport

### 3.1 Tier I — Exact Continuum Theorems (Package 447 `STATIC.md`, `READ.md`, `BOOST.md`, `COVER.md`, `PERIOD.md`, `NULL.md`, `CAUCHY.md`, `REJECTED.md`)

On a smooth spatially periodic map $`N`$ on a flat 3-torus $`T^3`$ lifted to its spatial covering (either time-periodic up to a constant internal rotation, or a relative equilibrium $`N(t, x) = R_{\omega t} n(x - ct)`$ with profile derivatives $`U_i = n_i, U_0 = \omega\times n - c_j n_j`$), consider Bloch variations $`V e^{i(k\cdot x - \nu t)}`$ and define the cell-averaged area-form readout $`b_\mu(V) = \langle\Omega(V, U_\mu)\rangle`$ ($`\Omega(X, Y) = N\cdot(X\times Y)`$, $`b = (b_1, b_2, b_3)`$). Then $`\delta\bar{\mathbf{B}} = ik\times b`$ and $`\delta\bar{E} = -i\nu b - ik b_0`$. Let $`\mathcal{K}`$ denote the real zero-mode kernel at $`\nu = k = 0`$.

**Theorem 3.1 (First-Harmonic Readout Ranks, Static Instability-or-Rigidity Dichotomy, Secular Drift, and Large-Covering Amplification).**
1. *(Readout rank and symmetry ceiling.)* Achieving two linearly independent transverse projections $`n_k\times b`$ along every wave direction $`k = r n_k`$ ($`r \downarrow 0, \nu/r \to v \neq 0`$, regular $`L^2`$-normalized profile limits) requires $`\mathrm{rank}(b\rvert_{\mathcal{K}}) = 3`$, with uniform visibility bounded by $`\sqrt{\lambda_{\min}(G)}`$ ($`G_{ij} = \langle U_i\cdot U_j\rangle`$). In conjunction with this wave test, a pure macroscopic static pole in every direction with bounded linearized residual (so $`Y\in\mathcal K_{\mathbb C}`$) ($`V(r n_k, 0) = r^{-2}(Y(n_k) + o(1))`$, $`\lim_{r\downarrow 0} ik\cdot\delta\bar{E} = g \neq 0`$, $`n_k\times b(Y) = 0`$) requires $`\mathrm{rank}((b_0, b)\rvert_{\mathcal{K}}) = 4`$ (Paper LXXVI, Package `283`); more generally, with $`c_* = -G^{-1}\langle U_i\cdot U_0\rangle`$ and $`d_* = \|U_0 + c_*\cdot U\|_2`$,
   ```math
   \lvert g\rvert \le d_* \|Y\|_2 + \lvert c_*\rvert \lvert n_k\times b(Y)\rvert \qquad (n_k \perp c_*).
   ```
   Because $`\bar{F}\wedge\bar{F} = 0`$ and periodic target rotations have $`b_\mu(e\times N) = 0`$, spacetime translations and rotations contribute rank at most `2`; on a relative equilibrium, $`b_0(V) + c\cdot b(V) = -\omega\cdot\langle V\rangle`$, requiring soft variation of the mean spin projection along $`\omega`$.
2. *(Arbitrary-shape static dichotomy.)* Removing the uniform-direction hypothesis of Paper XCI (Package `344`), for **every** smooth static periodic solution on $`T^3`$ with singular squares $`\lambda, \mu \ge 0`$ of $`X X^\top`$, $`K = d H^{-1} > 0`$, and strongly elliptic static Hessian $`L`$, the three target-flow probes $`Y_j = e_j - (e_j\cdot N)N`$ obey
   ```math
   \sum_{j=1}^3 \langle Y_j, L Y_j\rangle = -\left\langle \frac{(\lambda - \mu)^2}{d^3}\right\rangle, \qquad \sigma_{\max}^2 \ge \frac{\langle (\lambda - \mu)^2/d^3\rangle}{\langle \mathrm{tr}\,K\rangle}.
   ```
   Whenever $`\lambda \neq \mu`$ on a nonempty open set, the static cell has a genuine exponential instability on the same periods (verified on the equatorial map $`\phi = K_0 x_1`$, exact $`\sigma^2 = K_0^2/(1 + K_0^2) \ge K_0^4/[(1 + K_0^2)(2 + K_0^2)]`$). Conversely, $`\lambda \equiv \mu = b`$ forces either a constant map or a single straight conformal column with a globally constant direction $`l`$ ($`N_l \equiv 0`$, minimizing static energy in its periodic homotopy class with no negative squared frequencies on any finite covering), which fails transverse wave visibility ($`b_l(V) \equiv 0`$, losing one transverse projection for all $`k \perp l`$) and has $`b_t(V) \equiv 0`$.
3. *(Moving relative-equilibrium secular drift and zero-variation covering amplification.)* For a smooth relative equilibrium $`N = R_{\omega t} n(x - ct)`$ satisfying strong spatial ellipticity ($`\lvert c\rvert^2 + \lvert\omega\times n\rvert^2 < 1`$ suffices, $`M V_{tt} + G_0 V_t + H V = 0`$ with $`M = M^* > 0, G_0^* = -G_0, H^* = H`$) and energetic positivity $`H(k) \succeq 0`$ for all sufficiently small real $`k`$ (ruling out exponential growth at those $`k`$), the flat-space boost identity $`G_0 Z_i + [H, y_i]U_0 = 0`$ ($`Z_i = U_i + c_i U_0`$) yields $`W^0(\mathcal{K}, Z_i) = 0`$ and periodic linearly growing solutions $`V_i = t Z_i + Y_i`$. Under the joint pure test, at least **three** $`Z_i`$ are linearly independent and at least one produces nonzero secular drift $`(\delta_{ij} - c_i c_j)\partial_{y_j} F_{\mu\nu} \not\equiv 0`$ in the local area form (while cell-averaged drift vanishes, and re-anchoring position/phase frame removes the symmetry drift). Although each single-cell chain carries nonzero conserved budget variation $`\mathcal{S}(Z, V) = \langle Z, M Z\rangle + \langle Y, H Y\rangle > 0`$, on large finite coverings at Bloch wavevectors $`k = r u`$ ($`k, 2k`$ outside the dual lattice), choose a chain with nonzero local drift. For sufficiently small fixed $`\delta>0`$, real parts of the exact Bloch solutions launched from the initial data of the corrected approximation $`V_{\mathrm{app}} = Y + t(Z + r Z^{(1)})`$ (cover-averaged squared norms) have **identically zero** first variations of energy, momentum, and internal vector, are orthogonal to global phase/translation shifts, yet satisfy
   ```math
   \|\delta F(\delta/r)\|_2 \ge \frac{c_0}{r}, \qquad \|(V(0), V_t(0))\|_{H^1\times L^2} \le C.
   ```
   This excludes uniform-in-$`r`$ boundedness of the local response on large coverings without implying exponential growth or nonlinear blowup at any fixed $`k`$.

**Theorem 3.2 (General Periodic Symplectic Pairing Floor and Boundary Lightlike Rank-3 Weierstrass Column).**
1. *(General time-periodic pairing constraints.)* Without assuming Hessian positivity, for a time-periodic solution with four skew forms $`W^\mu(V, Y) = \langle V, [\mathcal{D}, x^\mu] Y\rangle`$ on $`\mathcal{K}`$ (obeying $`W^i(V, U_0) = -W^0(V, U_i)`$ and $`W^i(V, U_j) = W^j(V, U_i)`$), if $`W^0`$ is nondegenerate on the finite-dimensional kernel $`\mathcal{K}`$ (guaranteed, for example, if the one-period evolution operator is uniformly power-bounded on the Hilbert energy space) and the joint pure test holds, then $`\dim\mathcal{K} \ge 2(7 - l) - h`$ ($`l \in \{0, 1\}`$ is the intersection dimension of translations and target rotations; $`h = 2`$ for nonzero mean internal vector and `0` otherwise), giving a lower bound of 10, 12 or 14 independent periodic zero modes. Moreover, every directional form $`W(n) = n_i W^i`$ must be singular ($`\mathrm{Pf}(k_i W^i) \equiv 0`$, rank defect $`\ge 2`$) for a regular static pole $`g \neq 0`$; under a regular finite-dimensional reduction with analytic complement, every direction exhibits at least two root frequencies counted with algebraic multiplicity, with $`\nu = o(r)`$.
2. *(Exact lightlike boundary column.)* At the boundary $`\lvert c\rvert = 1`$, for $`A\ne0`$ on the square transverse lattice $`\Lambda = \mathbb{Z} + i\mathbb{Z}`$ with $`\zeta = x + iy, u = z - t, f(u) = A\sin u`$, the meromorphic Weierstrass profile $`w = P(\zeta + f(u))`$ ($`b_* = \langle F_{xy}\rangle = 8\pi`$) is an exact smooth free solution of $`\mathcal{L}_0`$ with $`D = (1 + b)^2`$, $`R = I_2`$, and zero causal excess $`\mathcal{P} = h - 1 - p_z - F_{xy} \ge 0`$ (Paper CVI, Package `441`). Its conserved second variation satisfies
   ```math
   \tfrac{1}{2}\int \delta^2\mathcal{P} \ge \tfrac{1}{2}\int \lvert(\partial_t + \partial_z)V\rvert^2,
   ```
   ruling out all exponentially growing Floquet modes at every real Bloch vector $`k`$. The three explicit holomorphic Bloch branches, with $`P^\prime_\kappa(z)=-2\sum_{\lambda\in\Lambda}e^{i\kappa\cdot\lambda}(z-\lambda)^{-3}`$ and transverse wavevector $`\kappa`$, $`\delta w = e^{i k_z u} h(u) P'_\kappa(\zeta + f(u))`$ ($`h \in \{1, i, i f'\}`$) converge as $`k \to 0`$ to $`V_1 = N_x, V_2 = N_y, V_3 = f' N_y`$, delivering spatial readout matrix $`\mathrm{diag}\bigl(\bigl(\begin{smallmatrix} 0 & b_* \\ -b_* & 0 \end{smallmatrix}\bigr), -b_*\langle(f')^2\rangle\bigr)`$ of full **rank `3`** (nonzero third row proportional to $`\lvert A\rvert`$ after $`L^2`$ normalization). However, all three branches satisfy $`\nu = k_z`$ (static across $`z`$-transverse directions), and **every** variation of this background obeys $`b_0 = -b_z`$, hence $`\lvert\delta\bar{E}\rvert \le \lvert\delta\bar{\mathbf{B}}\rvert`$ at $`\nu = 0, k_z = 0`$, ruling out a pure static pole without accompanying $`\mathbf{B}`$. $`\square`$

### 3.2 Tier II — Verified Numerical Certificates (Package 447 `raw/data.json`, `raw/first.json`, Tables 4–7)

**100%** of `equator`, `zero`, `covers`, and `phase` in **both** `raw/first.json` and `raw/data.json`, plus coarse $`n = 64`$ `cols`, $`M = 40`$ `direct` lattice sums, and deterministic `jets` finite-difference controls, are recomputed independently in pure Python stdlib; the PCG64 `62`-jet maxima, finer $`n = 96`$ `cols`, and $`M = 80`$ `direct` sum are audited directly against `packet_447/raw/data.json`.

**Table 4 (Package 447 — Equatorial Instability Rate vs. Three-Probe Trace Lower Bound (`equator`, `jets`, `zero`)).**
*Static finite-difference controls (`62` jets including isotropic and rank-`1` limits) give `trace` `1.922113272e-07` ($`h = 0.01`$) and `1.271638977e-08` ($`h = 0.005`$), `principal` `1.840539809e-08` ($`h = 0.01`$) and `1.150681994e-09` ($`h = 0.005`$). Audit maxima (`packet_447/raw/data.json`): `trace` $`\le 1.923 \times 10^{-7}`$, `principal` $`\le 1.841 \times 10^{-8}`$, `equator` $`\le 8.674 \times 10^{-19}`$, `zero` $`\le 4.441 \times 10^{-16}`$.*

| Wavenumber $`K_0`$ | Exact Growth $`\sigma^2 = K_0^2/(1 + K_0^2)`$ | Three-Probe Lower Bound $`K_0^4/[(1 + K_0^2)(2 + K_0^2)]`$ |
|---:|---:|---:|
| `0.3333333333` | `0.1` | `0.005263157895` |
| `1` | `0.5` | `0.1666666667` |
| `3` | `0.9` | `0.7363636364` |

**Table 5 (Package 447 — Lightlike Bent Weierstrass Column Mean Area $`b_* = 8\pi`$ and Three-Mode Readout Rows Across $`n \in \{64, 96\}`$ and $`A \in \{0, 0.5, 1\}`$ (`cols`)).**
*At $`A = 0`$ (straight column) the third row vanishes identically; at $`A > 0`$ it activates as $`-4\pi A^2`$ (`zz`) and $`+4\pi A^2`$ (`zt`, enforcing $`b_0 = -b_z`$). Audit maxima (`packet_447/raw/data.json`): `area` $`\le 3.553 \times 10^{-15}`$, `norm` $`\le 1.066 \times 10^{-14}`$, `row` $`\le 1.066 \times 10^{-14}`$, `grid` $`\le 2.132 \times 10^{-14}`$.*

| $`n`$ | $`A`$ | Mean $`b_*`$ | Row 1 (`xy`) | Row 2 (`yx`) | Row 3 (`zz`) | Row 3 (`zt`) | Row 3 Norm² |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `64` | `0` | `25.13274123` | `25.13274123` | `-25.13274123` | `0` | `0` | `0` |
| `64` | `0.5` | `25.13274123` | `25.13274123` | `-25.13274123` | `-3.141592654` | `3.141592654` | `3.141592654` |
| `64` | `1` | `25.13274123` | `25.13274123` | `-25.13274123` | `-12.56637061` | `12.56637061` | `12.56637061` |
| `96` | `0` | `25.13274123` | `25.13274123` | `-25.13274123` | `0` | `0` | `0` |
| `96` | `0.5` | `25.13274123` | `25.13274123` | `-25.13274123` | `-3.141592654` | `3.141592654` | `3.141592654` |
| `96` | `1` | `25.13274123` | `25.13274123` | `-25.13274123` | `-12.56637061` | `12.56637061` | `12.56637061` |

**Table 6 (Package 447 — Bloch Phase Quasiperiodicity and Initial Central-Difference Miss (`raw/first.json`) vs. Cauchy Contour Recovery (`raw/data.json`, `phase`, `direct`, `CAUCHY.md`)).**
*The initial $`h = 10^{-6}`$ central difference missed $`10^{-9}`$ (`3.772798685e-09`, preserved in `raw/first.json`); replacing differentiation only with 32-point Cauchy contour quadrature ($`r = 0.05`$) cuts `limit` to `3.177643716e-14`. Direct square-cutoff lattice sums (`direct`) give `8.745999995e-05` ($`M = 40`$) and `1.605007431e-05` ($`M = 80`$). Audit maxima (`packet_447/raw/data.json`): `phase` $`\le 2.006 \times 10^{-13}`$, `limit` $`\le 3.178 \times 10^{-14}`$, `direct` $`\le 8.746 \times 10^{-5}`$.*

| Bloch $`k`$ | Phase Err | Initial Central-Diff (`first.json`) | Cauchy Contour (`data.json`) |
|---:|---:|---:|---:|
| `-0.2` | `2.005946586e-13` | `3.772798685e-09` | `3.177643716e-14` |
| `0.2` | `1.90658623e-13` | `3.772798685e-09` | `3.177643716e-14` |

**Table 7 (Package 447 — Finite-Covering Character Averages and Zero-Budget-Variation Amplification (`covers`)).**
*Across coverings $`m \in \{5, 11, 23\}`$ ($`k = 1/m`$), the sampled scalar character $`\cos(2\pi j/m)`$ has vanishing mean (`avg` $`\approx 0`$) and exact mean square `0.5`. The scalar control at $`t=1/(2k)`$ gives normalized gain $`k[\sin(kt)/k]=\sin(1/2)`$ (rounded `0.4794255386`). This checks character cancellation and scaling only. It does not measure the PDE response in Theorem 3.1(3). Audit maxima (`packet_447/raw/data.json`): `mean` $`\le 8.206 \times 10^{-17}`$, `square` `0` (exact), `gain` `0` (exact).*

| Cover $`m`$ | Character Mean `avg` | Mean Square `square` | Amplification `gain` |
|---:|---:|---:|---:|
| `5` | `-2.220446049e-17` | `0.5` | `0.4794255386` |
| `11` | `-6.055761953e-17` | `0.5` | `0.4794255386` |
| `23` | `-8.205996269e-17` | `0.5` | `0.4794255386` |

---

<a id="p448"></a>
## 4. Package 448: Colour-Resolved Virial Balance, Concentrated Hopf Equipartition, Anisotropic Escape Cost, and Matched-Budget Opposite-Imbalance Preparations

### 4.1 Tier I — Exact Continuum Theorems (Package 448 `BALANCE.md`, `CORE.md`, `PRICE.md`, `PAIR.md`, `REJECTED.md`)

On open $`\mathbb{R}^3`$ with quiet infinity ($`a = 0`$), write $`Z = \mathrm{tr}\,R - 2 \ge 0`$, $`A = T^\top R T`$, $`s = d - 1`$, $`\rho = \lvert\mathcal{B}\rvert = \sqrt{\det(X X^\top)}`$, $`C = R(X X^\top - T T^\top) = s I_2 - (R - I_2)`$, and note the exact Hamiltonian identities (Paper XCV, Package `358`): $`h^2 = 1 + \lvert X\rvert^2 + \rho^2 + \lvert\Pi\rvert^2 + \lvert p\rvert^2`$, $`h d = 1 + \lvert X\rvert^2 + \rho^2`$, $`\mathrm{tr}\,R = (2 + \lvert X\rvert^2 + \lvert\Pi\rvert^2)/h`$, $`e T + X p = (R - I_2)T`$, and $`p_j T + X_i\Sigma_{ij} = (I_2 - R)X_j`$.

**Theorem 4.1 (Exact Colour-Resolved Virial Identity, Concentrated Equipartition, Lifetime Ceiling, and Anisotropic Escape Cost).**
1. *(Exact colour-weighted virial identity.)* For any compactly supported spatial cutoff $`\chi`$ and any smooth target function $`f`$ on $`S^2`$ with zero spherical mean ($`\langle f\rangle_\Omega = (4\pi)^{-1}\int_{S^2} f\,d\Omega = 0`$), let $`Y = \nabla\Delta_{S^2}^{-1} f`$ be the gradient of the unique zero-mean scalar potential solving $`\Delta_{S^2}u=f`$, so that $`\mathrm{div}_{S^2} Y = f`$ (generalizing the scalar distortion test $`Y = \nabla N_3`$ of Paper C, Package `394`). Setting $`E_f = \int\chi f e`$, $`G_f = \int\chi f\,x\cdot p`$, $`M_Y = \int\chi \Pi\cdot Y(N)`$, and $`L_f = \int f\,\partial_i\chi\,\Sigma_{ij} x_j + \int\chi\,x_j\,df((I_2 - R)X_j)`$, every smooth $`D > 0`$ solution satisfies identically
   ```math
   E_f = (G_f - 2M_Y)' - L_f + \int\chi\bigl(f Z + 2(R - I_2):\nabla Y\bigr) - 2\int\partial_i\chi\,R X_i\cdot Y,
   ```
   eliminating the scalar stress term $`s f`$ without adding dynamical variables.
2. *(Concentrated Hopf equipartition and $`O(r)`$ imbalance lifetime.)* Fix a stationary ball $`B_{2r}`$ ($`0 < r < 1`$, smooth $`0\le\chi = \chi_1(x/r)\le1`$ equal to `1` on $`B_r`$ and `0` outside $`B_{2r}`$) on which a smooth evolution satisfies $`\lvert X\rvert + \lvert\Pi\rvert \le C/r`$ on $`B_{2r}`$ and regular collar $`\lvert X\rvert + \lvert\Pi\rvert \le C`$ on $`r \le \lvert x\rvert \le 2r`$. Then for every fixed smooth $`f`$ on $`S^2`$ and time-average over duration $`\tau`$,
   ```math
   \bigl\lvert \overline{E_f} - \langle f\rangle_\Omega \overline{W}\bigr\rvert \le C_f r^2(1 + 1/\tau) \qquad (W(t) = \int\chi e).
   ```
   On a cycle of any period with exact return of the field and momentum on the ball and collar, repeated under the same bounds, the $`1/\tau`$ term drops and $`E_f(t) = \langle f\rangle_\Omega W(t) + O_f(r^2)`$ holds on **every slice**; if a slice has $`\lvert E_f - \langle f\rangle_\Omega W\rvert \ge \eta r`$ ($`\eta > 0`$ fixed), the bounds and smoothness cannot both persist longer than $`C_{f,\eta} r`$. When the map on $`\partial B_r`$ caps off in a small target cap to localized Hopf degree $`\lvert H_{\mathrm{in}}\rvert = 1`$, the Biot–Savart linking bound yields $`W \ge c r`$, so on such a repeated cycle $`E_f(t)/W(t) = \langle f\rangle_\Omega + O_f(r)`$, while the two cycle averages satisfy $`\overline{\int\chi f\,\rho^2/h} = \frac{1}{2}\langle f\rangle_\Omega \overline{W} + O_f(r^2)`$ and $`\overline{\int\chi f A} = \frac{1}{2}\langle f\rangle_\Omega \overline{W} + O_f(r^2)`$ and (for $`f \ge 0`$) the coarea length ceiling $`\overline{\int\chi f\rho} \le \frac{1}{\sqrt{2}}\langle f\rangle_\Omega \overline{W} + O_f(r^2)`$.
3. *(Anisotropic escape cost.)* Dropping the interior $`C/r`$ cap while keeping a regular collar on $`r \le \lvert x\rvert \le 2r`$ and exact cycle return with $`\overline{W} \gg r^2`$, sustaining a relative mean imbalance $`\lvert\overline{E_f} - \langle f\rangle_\Omega\overline{W}\rvert \ge \eta\overline{W}`$ forces $`\overline{\int\chi Z} \ge c\overline{W}`$, hence a positive fraction of cycle-averaged work must occur on events where simultaneously
   ```math
   h \ge c_1 \overline{W}/r^3, \qquad \lvert X\rvert^2 + \lvert\Pi\rvert^2 \ge c_2 h^2, \qquad \lambda_{\min}(X X^\top) \le C_3.
   ```
   For $`\overline{W} \ge c r`$, this demands $`\lvert X\rvert + \lvert\Pi\rvert \gtrsim r^{-2}`$ alongside a bounded smaller stretch (demonstrated on single slices by pure-momentum $`X = 0, \lvert\Pi\rvert = r^{-2}`$ with $`\mathrm{tr}\,C < 0`$ and 1D-gradient $`\Pi = 0, \lvert X\rvert = r^{-2}`$ with $`\mathrm{tr}\,C > 0`$, both achieving $`Z/e \to 1`$).

**Theorem 4.2 (Matched-Budget $`\lvert H\rvert = 1`$ Cauchy Pairs With Opposite Colour Imbalances).**
Strengthening Paper XCV (Package `360`), for all sufficiently small $`r > 0`$ there exist two smooth compactly supported $`D > 0`$ Cauchy preparations sharing the **same** $`\lvert H\rvert = 1`$ map $`N(x) = n(x/r)`$ (normalized via $`SL(3)`$ minimization so $`\int\rho_0 l l^\top = \frac{1}{3} I_3\int\rho_0`$) and differing only in $`\Pi`$ inside $`B_r`$, both obeying $`\lvert X\rvert + \lvert\Pi\rvert \le C/r`$, that match **exactly**: total work $`W = r(28/19)\int\rho_0`$, work centre, all six second moments of $`e`$, zero total momentum $`P = 0`$, angular momentum $`J = 0`$, and internal vector $`Q = 0`$, and zero initial first and second time derivatives of all six second moments ($`\int\Sigma_{ij} = 0`$) plus vanishing leading colour-weighted stress trace $`r^{-1}\int\chi f\,\mathrm{tr}\,\Sigma \to 0`$. Yet for a smooth zero-mean $`f`$ orthogonal to $`\rho_0(1, y_i, y_i y_j, l_i l_j)`$, the two preparations carry opposite colour imbalances
```math
\lim_{r \to 0}\frac{E_f}{r} = \pm \eta \int \rho_0 f(n)^2\,dy \neq 0, \qquad M_Y'(0) = -\tfrac{1}{2} E_f(0) + o(r),
```
constructed via positive three-speed weights $`(7/19, 6/19, 6/19) \pm \eta f(n)(5, -12, 7)`$ at $`\gamma \in \{1, 3/2, 2\}`$ and an invertible `16×16` logarithmic-amplitude Gram Jacobian. Neither preparation can remain in the regular $`C/r`$ regime longer than $`O(r)`$ (while no uniform lower lifespan is proved across the sequence). $`\square`$

### 4.2 Tier II — Verified Numerical Certificates (Package 448 `raw/data.json`, Tables 8–10)

**100%** of `price`, `weights`, and `pair`, together with deterministic complex-step `jets` and `scale` checks across all $`k \in \{0.2, 1, 3\}`$ and $`r \in \{1, 1/8, 1/64\}`$, are recomputed independently in pure Python stdlib; the PCG64 `120`-jet maxima in Table 8 and `scale` are audited directly against `packet_448/raw/data.json`.

**Table 8 (Package 448 — Complex-Step Verification of Local Conservation and Colour-Weighted Virial Identities (`jets`)).**
*Across `120` PCG64 jets (`40` per $`k`$), audit maxima (`packet_448/raw/data.json`): `R` $`\le 2.665 \times 10^{-15}`$, `continuity` $`\le 2.843 \times 10^{-14}`$, `force` $`\le 9.770 \times 10^{-15}`$, `transfer` $`\le 3.731 \times 10^{-13}`$, `colour` $`\le 1.876 \times 10^{-12}`$, `weighted` $`\le 3.407 \times 10^{-13}`$.*

| $`k`$ | `R` | `continuity` | `force` | `transfer` | `colour` | `weighted` |
|---:|---:|---:|---:|---:|---:|---:|
| `0.2` | `4.440892099e-16` | `4.440892099e-16` | `7.21644966e-16` | `1.249000903e-16` | `4.551914401e-15` | `7.528699886e-16` |
| `1` | `6.661338148e-16` | `1.998401444e-15` | `3.053113318e-15` | `3.719247132e-15` | `2.753353101e-14` | `3.136380045e-15` |
| `3` | `2.664535259e-15` | `2.842170943e-14` | `9.769962617e-15` | `3.730349363e-13` | `1.875832822e-12` | `3.40616424e-13` |

**Table 9 (Package 448 — Anisotropic Escape Channels ($`j = 0`$ Pure Momentum vs. $`j = 1`$ 1D Gradient) and Scaled Core Stress (`price`, `scale`)).**
*Both $`r^{-2}`$ channels drive $`r^2 e \to 1`$ and $`Z/e \to 1`$ while carrying opposite-sign traces $`\mathrm{tr}\,C = \mp r^{-4}/h`$. Scaled Hamiltonian/stress controls (`scale`, `9` rows) verify `cost` $`\le 4.974 \times 10^{-14}`$, `stress` $`\le 2.696 \times 10^{-13}`$, `bound` `0` (exact). Price audit maxima (`packet_448/raw/data.json`): `price energy` $`\le 2.221 \times 10^{-16}`$, `price trace` $`\le 6.367 \times 10^{-12}`$, `price ratio` $`\le 1.377 \times 10^{-14}`$.*

| $`r`$ | Channel $`j`$ | Scaled Cost $`r^2 e`$ | Ratio $`Z/e`$ | Trace $`\mathrm{tr}\,C`$ |
|---:|---:|---:|---:|---:|
| `0.25` | `0` | `0.9394512214` | `0.9376217138` | `-15.96884126` |
| `0.25` | `1` | `0.9394512214` | `0.9376217138` | `15.96884126` |
| `0.0625` | `0` | `0.9961013794` | `0.9960937798` | `-255.9980469` |
| `0.0625` | `1` | `0.9961013794` | `0.9960937798` | `255.9980469` |
| `0.015625` | `0` | `0.9997558892` | `0.9997558594` | `-4095.999878` |
| `0.015625` | `1` | `0.9997558892` | `0.9997558594` | `4095.999878` |

**Table 10 (Package 448 — Invertible `16×16` Moment-Matching Gram Matrix and Discrete Matched-Budget Opposite-Sign Pair (`weights`, `pair`)).**
*For all three tilts $`t \in \{-1/64, 0, 1/64\}`$, the `16×16` Gram matrix has full `rank = 16` with strictly positive minimum eigenvalue `small >= 0.5166650333` (nearest displayed value `0.5166650334`). The discrete `27`-point matched pair (`pair`, `size = 1`) achieves opposite colour signals `plus = 2.608159939` and `minus = -2.608159939` (`expected = 2.608159939`). Audit maxima (`packet_448/raw/data.json`): `mixture` $`\le 1.111 \times 10^{-16}`$, `average tensor` $`\le 2.221 \times 10^{-16}`$, `derivative` $`\le 3.895 \times 10^{-11}`$, `projection` $`\le 3.336 \times 10^{-13}`$, `budget` $`\le 5.685 \times 10^{-14}`$, `signal` $`\le 1.466 \times 10^{-13}`$.*

| Tilt $`t`$ | $`g = \langle\gamma\rangle`$ | $`\beta = \langle\gamma^{-1}\rangle`$ | Mean Stress Err | Deriv. Err | Gram Rank | Min Eigenvalue |
|---:|---:|---:|---:|---:|---:|---:|
| `-0.015625` | `1.458059211` | `0.7290296053` | `2.220446049e-16` | `3.894773393e-11` | `16` | `0.8979045289` |
| `0` | `1.473684211` | `0.7368421053` | `2.220446049e-16` | `3.894773393e-11` | `16` | `0.896627942` |
| `0.015625` | `1.489309211` | `0.7446546053` | `2.220446049e-16` | `3.894773393e-11` | `16` | `0.5166650334` |

---

<a id="p449"></a>
## 5. Package 449: Unidirectional Classification of Meromorphic Cross-Sections and Signed Conformal Departure

### 5.1 Tier I — Exact Continuum Theorems (Package 449 `GRAPH.md`, `BRANCH.md`, `TIME.md`, `ORDER.md`, `SIGN.md`, `REJECTED.md`)

On the flat product of a fixed transverse 2-torus $`\mathbb{C}/\Lambda`$ ($`\zeta = x + iy`$) and a longitudinal domain in null coordinates $`u = (z + t)/\sqrt{2}, v = (z - t)/\sqrt{2}`$ ($`ds^2 = dx^2 + dy^2 + 2\,du\,dv`$), let $`N`$ be a smooth $`D > 0`$ map whose transverse section $`w(\zeta, u, v)`$ (in oriented stereographic coordinate $`w`$, with $`1/w`$ regular at poles) is nonconstant and meromorphic in the same fixed complex structure at every $`(u, v)`$. The full minimal-graph Euler–Lagrange equation is $`g^{\mu\nu}(w_{\mu\nu} + \Gamma w_\mu w_\nu) = 0`$ ($`\Gamma = -2\bar{w}/(1 + w\bar{w})`$). Setting $`a = w_u, b = w_v, h = w_\zeta, A = w_{uu}, B = w_{vv}, C = w_{uv}`$ and extending $`(\bar{w}, \bar{a}, \bar{b}, \bar{h})`$ to independent meromorphic functions $`(r, p, q, j)`$ on the conjugate torus yields the exact doubled-torus identity

```math
0 = P_\zeta(r) + 2(p F + q G + j H) + \frac{4j}{(1 + wr)^2}(I + j J), \qquad P_\zeta(r) = C(1 + wr)^2 - 2ab\,r(1 + wr),
```

where primes denote $`\partial_\zeta`$, $`L_0=aq+bp`$, $`U_0=bqA+apB+L_0 C`$, $`I=4hL_0 C-2hU_0-2L_0(ba'+ab')+4ab(qa'+pb')`$, $`F = bC - aB`$, $`G = aC - bA`$, $`H = 4hC - 2(ba' + ab')`$, and $`J = 4(h^2 C - h(ba' + ab') + ab h')`$.

**Theorem 5.1 (Slice-Wise Exclusion of Counter-Propagating Velocities and Global Unidirectional Classification).**
1. *(Slice-wise obstruction via branch jets and elliptic residue sum.)* On any fixed $`(u, v)`$ slice of a smooth $`D > 0`$ solution with nonconstant meromorphic transverse sections of **any** degree $`m \ge 2`$ (with arbitrary branch multiplicities),
   ```math
   a \equiv 0 \qquad \text{or} \qquad b \equiv 0 \qquad \text{on the entire transverse torus } \mathbb{C}/\Lambda.
   ```
   *Proof outline:* Rotating $`\infty`$ to a regular value gives at least `3` distinct critical values, making degree-$`\le 2`$ polynomial evaluation into branch-point jets mod $`j`$ injective. If $`ab \not\equiv 0`$, the family $`P_\zeta(r)`$ spans a `2`-plane forcing $`a = Q_1(w) + \bar{c}_1 h`$, $`b = Q_2(w) + \bar{c}_2 h`$; annihilating this `2`-plane produces a third independent quadratic $`S(w)`$ obeying $`C S(w) = ab\,S'(w)`$ and $`J = 0`$, hence $`ab = \lambda h S(w)`$ ($`\lambda \neq 0`$) and the quadratic relation $`A_2 h^2 + B_2(w) h + C_2(w) = 0`$ ($`B_2, C_2 \not\equiv 0`$). Yet for every finite regular target value $`q_0`$, the elliptic function $`1/(w - q_0)`$ obeys the residue identity $`\sum_{w = q_0} 1/h = 0`$, excluding a single-valued rational $`h(w)`$. For two distinct generic roots with multiplicities $`m_1,m_2`$ the residue sum gives $`m_1h_2+m_2h_1=0`$. Equal multiplicities would force $`B_2\equiv0`$. Otherwise, using $`h_1+h_2=-B_2/A_2`$, either root is a constant multiple of $`B_2(w)`$. The identity theorem extends the relation from an open sheet to the whole connected torus, again contradicting the residue sum.
2. *(Global unidirectional classification and transport/readout consequences.)* On every open longitudinal rectangle $`I\times J`$ (hence on all of $`\mathbb{R}_{t,z}^2`$, and on any periodic-$`z`$ future half-plane $`t > t_0`$), smooth meromorphic-section solutions are **precisely** the unidirectional families
   ```math
   N = F(\zeta, u) \qquad \text{or} \qquad N = G(\zeta, v),
   ```
   allowing arbitrary smooth dependence of meromorphic moduli on one null variable (while on unbounded $`z`$ over $`t > 0`$, two opposite-moving packets are compatible if and only if their characteristic activity sets never overlap, i.e., every active $`u`$ lies at or below every active $`v`$). Writing $`\beta=\lvert N_x\rvert^2=\lvert N_y\rvert^2`$, on any single-side branch $`N_t = \sigma N_z`$ ($`\sigma = \pm 1`$), $`e = \beta + \lvert N_z\rvert^2`$, $`p_z = -\sigma\lvert N_z\rvert^2`$ (forcing stationarity if periodic-$`z`$ total longitudinal momentum vanishes), and $`b_0 = \sigma b_z`$ holds for **all** tangent probes of §3 whenever the averages exist (excluding a pure static pole without accompanying $`\mathbf{B}`$).

**Theorem 5.2 (Instant Conformal Departure, Amplitude Order Separation, and Exact Signed Distortion Formula).**
1. *(Instant acceleration departure and amplitude order separation.)* For smooth Cauchy data at $`t = t_0`$ with nonconstant meromorphic sections and velocity holomorphic as a tangent variation with both $`N_t - N_z \not\equiv 0`$ and $`N_t + N_z \not\equiv 0`$ on a slice $`z`$, free evolution violates Cauchy–Riemann immediately in the acceleration: $`\partial_{\bar\zeta} w(t_0 + \tau) = \frac{1}{2}\tau^2 \partial_{\bar\zeta} w_{tt}(t_0) + o(\tau^2)`$ with $`\partial_{\bar\zeta} w_{tt}(t_0) \not\equiv 0`$ on that transverse torus. Expanding $`w = w_* + \varepsilon V + \varepsilon^2 Y + \cdots`$ in amplitude, an active unidirectional background ($`a \not\equiv 0, b \equiv 0`$) forces $`V_v = 0`$ already at **first order** $`O(\varepsilon)`$, whereas a static meromorphic column admits counter-propagating holomorphic linear waves ($`V_{uv} = 0`$) and forces departure from holomorphicity at **second order** $`O(\varepsilon^2)`$ whenever $`V_u V_v \not\equiv 0`$.
2. *(Exact signed transverse conformal distortion.)* For Cauchy data matching the two-shift trial $`w_{\mathrm{try}} = P(\zeta + \alpha_1 u + \alpha_2 v)`$ ($`\alpha_1, \alpha_2 \in \mathbb{R}`$, $`D = (1 + \beta)(1 + (1 + 2\alpha_1\alpha_2)\beta) > 0`$, $`m = 4/(1 + \lvert P\rvert^2)^2`$, $`\beta = m\lvert h\rvert^2`$, $`K = P'' - 2\bar{P} h^2/(1 + \lvert P\rvert^2)`$, $`H(\beta) = (1 + \beta)(1 + c\beta)`$, $`c = 1 + (\alpha_1 + \alpha_2)^2/2`$), the exact Euler–Lagrange acceleration departure at every regular point ($`h \neq 0`$) satisfies
   ```math
   \frac{\partial_{\bar\zeta} w_{tt}}{\partial_\zeta w} = -2\alpha_1\alpha_2\left(\frac{\beta}{2H(\beta)} + \frac{m\lvert K\rvert^2 H'(\beta)}{H(\beta)^2}\right),
   ```
   whose bracket is strictly positive everywhere on the regular cross-section (and invariant under holomorphic target coordinate changes $`w \mapsto 1/w`$). Because the initial second time derivative of the metric stretch anisotropy $`(\lvert N_x\rvert^2 - \lvert N_y\rvert^2)/(\lvert N_x\rvert^2 + \lvert N_y\rvert^2)`$ equals twice the real part above, equal-sign slopes ($`\alpha_1\alpha_2 > 0`$) strengthen transverse $`y`$-stretching while opposite-sign slopes ($`\alpha_1\alpha_2 < 0`$) strengthen $`x`$-stretching, with zero departure for any single shift ($`\alpha_1\alpha_2 = 0`$). $`\square`$

### 5.2 Tier II — Verified Numerical Certificates (Package 449 `raw/data.json`, Tables 11–13)

**100%** of `cases` (`56` rows), `small` (`24` rows), and `algebra` multiplicity counts (`equal = 8, unequal = 112`), together with deterministic `4×4` complex `jets` and exact integer polynomial checks, are recomputed independently in pure Python stdlib; the PCG64 `80`-jet maxima in Table 11 and random annihilator maxima in `algebra` are audited directly against `packet_449/raw/data.json`.

**Table 11 (Package 449 — Full `4×4` Doubled-Torus Minimal-Graph Operator and Algebraic Reduction Controls (`jets`, `algebra`)).**
*Across `80` PCG64 complex jets (`40` real-slice `kind = 0`, `40` independent-conjugate `kind = 1`), `algebra` verifies exact integer identities `raw = 0`, `J = 0`, branch-multiplicity partition counts `equal = 8`, `unequal = 112` (across degrees `2..16`), `rank = 2`, positive `gap = 1.483894717`, and `annihilator` $`\le 7.106 \times 10^{-15}`$. Jet audit maxima (`packet_449/raw/data.json`): `det` $`\le 9.713 \times 10^{-16}`$, `contract` $`\le 5.004 \times 10^{-17}`$, `eq` $`\le 1.756 \times 10^{-16}`$, `single` $`\le 3.504 \times 10^{-18}`$.*

| Kind | `det` | `contract` | `eq` | `single` | Max Inv. Jac. | Min $`\lvert D\rvert`$ |
|---:|---:|---:|---:|---:|---:|---:|
| `0` | `7.771604409e-16` | `2.860979249e-17` | `1.755416734e-16` | `1.632573156e-18` | `1.925371795` | `0.7059927848` |
| `1` | `9.712003958e-16` | `5.003707553e-17` | `1.1443917e-16` | `3.503829397e-18` | `2.792043838` | `0.7264208784` |

**Table 12 (Package 449 — Exact vs. Measured Initial Conformal Distortion Rate at Finest Step $`h = 0.0001`$ Across Charts `kind = 0, 1, 2` (`cases`)).**
*Kind `0` tests Weierstrass $`P(\zeta)`$, kind `1` tests the inverted degree-$`4`$ chart $`1/(P(\zeta)^2 + i)`$ (mapping the double pole of $`P`$ to a regular order-$`4`$ zero with multiple branching), and kind `2` tests the inverted target chart $`1/P(\zeta)`$ at point `i = 0` (matching kind `0` to `chart` $`\le 1.111 \times 10^{-15}`$). Every single-wave row ($`b = 0`$) vanishes (`one wave` $`\le 3.762 \times 10^{-12}`$), while every two-wave row flips sign with $`ab`$. Audit maxima across all `56` `cases` and `24` `small` rows (`packet_449/raw/data.json`): `acceleration` $`\le 8.057 \times 10^{-14}`$, `imaginary` $`\le 9.984 \times 10^{-11}`$, `sign formula` $`\le 7.651 \times 10^{-10}`$, `difference` `0` (exact), `one wave` $`\le 3.762 \times 10^{-12}`$, `chart` $`\le 1.111 \times 10^{-15}`$.*

| Kind | Pt $`i`$ | $`\alpha_1`$ | $`\alpha_2`$ | $`D`$ | Exact Rate | Measured Rate | Imag. Err | Gap | Accel. Err |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0` | `0` | `0.25` | `0` | `6.32871633` | `0` | `3.761087745e-12` | `2.616784083e-12` | `4.581848967e-12` | `4.910646437e-14` |
| `0` | `0` | `0.25` | `0.25` | `6.805344121` | `-0.7391865396` | `-0.7391865396` | `3.345020098e-12` | `4.057029204e-12` | `7.465455308e-14` |
| `0` | `0` | `0.25` | `-0.25` | `5.85208854` | `0.7772444502` | `0.7772444502` | `5.959072371e-12` | `8.674861465e-12` | `8.056517565e-14` |
| `0` | `0` | `0.2` | `0.4` | `6.938799902` | `-0.9259461477` | `-0.9259461477` | `1.092156642e-12` | `2.257327684e-12` | `3.621165613e-14` |
| `0` | `1` | `0.25` | `0` | `17.95858879` | `0` | `7.302336815e-13` | `2.133160367e-12` | `2.254687203e-12` | `3.727900687e-14` |
| `0` | `1` | `0.25` | `0.25` | `19.6736927` | `-0.4410509078` | `-0.4410509078` | `3.324154226e-12` | `4.568007815e-12` | `7.48866622e-14` |
| `0` | `1` | `0.25` | `-0.25` | `16.24348488` | `0.4769040223` | `0.4769040223` | `1.323380541e-12` | `1.343082736e-12` | `2.563437407e-14` |
| `0` | `1` | `0.2` | `0.4` | `20.1539218` | `-0.5464186913` | `-0.5464186913` | `2.309831055e-12` | `3.47420551e-12` | `5.874118575e-14` |
| `0` | `2` | `0.25` | `0` | `66.37404309` | `0` | `1.042471188e-13` | `4.944288393e-14` | `1.153779032e-13` | `5.186946575e-15` |
| `0` | `2` | `0.25` | `0.25` | `73.65242014` | `-0.2033179326` | `-0.2033179326` | `5.166738585e-13` | `1.360887587e-12` | `1.129683468e-14` |
| `0` | `2` | `0.25` | `-0.25` | `59.09566603` | `0.2241103233` | `0.2241103233` | `2.370622662e-13` | `7.00055743e-13` | `1.909301185e-14` |
| `0` | `2` | `0.2` | `0.4` | `75.69036572` | `-0.2500339492` | `-0.2500339492` | `7.219035048e-14` | `3.696581906e-12` | `1.168704204e-14` |
| `1` | `0` | `0.25` | `0` | `1.072225771` | `0` | `-7.101579052e-14` | `8.810491788e-13` | `8.839066115e-13` | `3.465735644e-18` |
| `1` | `0` | `0.25` | `0.25` | `1.076818573` | `-1.597353278` | `-1.597353278` | `9.345538865e-12` | `1.005407855e-11` | `1.551583846e-16` |
| `1` | `0` | `0.25` | `-0.25` | `1.067632969` | `1.513365203` | `1.513365203` | `1.228740589e-11` | `2.050043742e-11` | `1.163170575e-16` |
| `1` | `0` | `0.2` | `0.4` | `1.078104558` | `-2.091312626` | `-2.091312626` | `1.306768798e-11` | `1.438323816e-11` | `5.551115123e-17` |
| `1` | `1` | `0.25` | `0` | `1.53917344` | `0` | `-2.100222019e-12` | `5.905158616e-13` | `2.181660265e-12` | `1.390152685e-17` |
| `1` | `1` | `0.25` | `0.25` | `1.576490834` | `-5.259209187` | `-5.259209187` | `3.953862095e-12` | `1.664309899e-11` | `3.61638881e-16` |
| `1` | `1` | `0.25` | `-0.25` | `1.501856046` | `5.134652097` | `5.134652097` | `3.490624267e-12` | `1.135623983e-11` | `5.552849576e-16` |
| `1` | `1` | `0.2` | `0.4` | `1.586939704` | `-6.794944158` | `-6.794944158` | `6.446414901e-12` | `1.92699461e-11` | `1.112389316e-16` |
| `1` | `2` | `0.25` | `0` | `5.489421796` | `0` | `-3.498574865e-12` | `4.136533118e-12` | `5.417650074e-12` | `4.090074428e-17` |
| `1` | `2` | `0.25` | `0.25` | `5.882730582` | `-6.799490649` | `-6.799490649` | `1.945116778e-12` | `4.02992157e-11` | `1.241267077e-16` |
| `1` | `2` | `0.25` | `-0.25` | `5.096113011` | `7.110059047` | `7.110059047` | `1.885870226e-11` | `5.425357296e-11` | `2.25914018e-16` |
| `1` | `2` | `0.2` | `0.4` | `5.992857041` | `-8.536362168` | `-8.536362168` | `3.473911109e-12` | `5.813923294e-11` | `2.423651446e-16` |
| `2` | `0` | `0.25` | `0` | `6.32871633` | `0` | `1.101187212e-12` | `8.571458074e-13` | `1.39546129e-12` | `2.308666543e-16` |
| `2` | `0` | `0.25` | `0.25` | `6.805344121` | `-0.7391865396` | `-0.7391865396` | `3.555846377e-14` | `1.104627091e-13` | `2.248525524e-16` |
| `2` | `0` | `0.25` | `-0.25` | `5.85208854` | `0.7772444502` | `0.7772444502` | `2.988881299e-12` | `4.081811553e-12` | `1.665334537e-16` |
| `2` | `0` | `0.2` | `0.4` | `6.938799902` | `-0.9259461477` | `-0.9259461477` | `3.01602404e-13` | `1.470662545e-12` | `3.054886952e-16` |

**Table 13 (Package 449 — Small-Amplitude Quadratic Scaling Verification at $`\alpha_1 = 0.005, \alpha_2 = \pm 0.005`$ (`small`)).**
*Dividing measured distortion by $`\alpha_1\alpha_2`$ recovers the exact quadratic coefficient `base` across all `24` rows (`a = 0.01, 0.005`, `small relative` $`\le 1.636 \times 10^{-4}`$ in `packet_449/raw/data.json`).*

| Kind | Pt $`i`$ | $`\alpha_1`$ | $`\alpha_2`$ | Quadratic Coeff. `base` | Scaled Measured Ratio |
|---:|---:|---:|---:|---:|---:|
| `0` | `0` | `0.005` | `-0.005` | `-12.4359112` | `-12.4359113` |
| `0` | `0` | `0.005` | `0.005` | `-12.4359112` | `-12.43565761` |
| `0` | `1` | `0.005` | `-0.005` | `-7.630464357` | `-7.630464405` |
| `0` | `1` | `0.005` | `0.005` | `-7.630464357` | `-7.630216778` |
| `0` | `2` | `0.005` | `-0.005` | `-3.585765173` | `-3.585765141` |
| `0` | `2` | `0.005` | `0.005` | `-3.585765173` | `-3.585618614` |
| `1` | `0` | `0.005` | `-0.005` | `-24.21384325` | `-24.2138433` |
| `1` | `0` | `0.005` | `0.005` | `-24.21384325` | `-24.21438552` |
| `1` | `1` | `0.005` | `-0.005` | `-82.15443355` | `-82.1544338` |
| `1` | `1` | `0.005` | `0.005` | `-82.15443355` | `-82.15528876` |
| `1` | `2` | `0.005` | `-0.005` | `-113.7609447` | `-113.7609448` |
| `1` | `2` | `0.005` | `0.005` | `-113.7609447` | `-113.7588957` |

---

<a id="p450"></a>
## 6. Package 450: Small-Core Timelike Fibre-Sheet Limits, Harmonic Work-Centres, Divergence-Free Clock Current, and Shape Tensor

### 6.1 Tier I — Exact Continuum Theorems (Package 450 `LIMIT.md`, `COUPLING.md`, `CLOCK.md`, `SHAPE.md`, `REJECTED.md`)

On open $`\mathbb{R}^3`$ at rest, zoom into a smooth finite core of scale $`r \downarrow 0`$ via $`x = r y, t = r\tau, N = n_r(\tau, y)`$ ($`X = d_y n`$, $`T = n_\tau`$, $`Q = X X^\top - T T^\top`$, $`d_r = \sqrt{\det(r^2 I_2 + Q)}`$, $`R_r = d_r(r^2 I_2 + Q)^{-1}`$). Assume strong local $`C^2`$ convergence as $`r \downarrow 0`$ on cylinders over an open colour disk $`U \subset S^2`$ tracking isolated closed regular fibre components (no spatial cuts, tested colours absent on the tube boundary), with both nonzero singular values of $`X`$ bounded above and away from zero, strictly subluminal normal speed ($`g = 1 - \lvert U_n\rvert^2 \ge g_0 > 0`$), and (for return theorems) exact repetition of $`(n_r, \Pi_r)`$ at period $`r P_r`$ with $`P_r \to P \in (0, \infty)`$ (passing to a multiple of the period for a fixed finite-order branch permutation).

**Theorem 6.1 (Standalone Relativistic-String Limit and Finite-$`r`$ Colour Balances).**
1. *(Leading standalone string limit.)* In the limit $`r \downarrow 0`$, $`\int d_0\,d^3y\,d\tau = \int d\Omega(a)\int\lvert Y_\theta\rvert\sqrt{1 - \lvert Y_\tau^\perp\rvert^2}\,d\theta\,d\tau`$: each colour fibre obeys the free relativistic string equation. Choosing orthogonal work-label $`ds = m\,d\theta`$ ($`m = \lvert Y_\theta\rvert/\sqrt{g}`$, $`\partial_\tau m = 0`$, $`L(a) = \oint ds`$), periodic return at rest forces $`C_\tau = 0`$ and
   ```math
   Y(a, s, \tau) = C(a) + \tfrac{1}{2}\bigl(A(a, s + \tau) + B(a, s - \tau)\bigr), \qquad \lvert A'\rvert = \lvert B'\rvert = 1, \qquad \oint A = \oint B = 0, \qquad \langle g\rangle_{s,\tau} = \langle\lvert Y_\tau\rvert^2\rangle_{s,\tau} = \tfrac{1}{2}.
   ```
   Here $`L(a)`$ is work per unit solid angle (not geometric arclength), and at leading order $`C(a)`$ and time-origin shifts are arbitrary.
2. *(Exact finite-$`r`$ balances and constant work density.)* For smooth $`f,Z`$ compactly supported inside $`U`$, use the scaled densities $`h_r=d_r+T^\top R_rT`$, $`p_j=-X_j^\top R_rT`$ and moments $`\mathcal M_Z=\int R_rT\cdot Z`$, $`\mathcal P_{f,j}=\int f p_j`$, $`\mathcal H_f=\int f h_r`$ over the isolated family in $`d^3y`$. Primes denote derivatives in $`\tau`$. Every finite $`r > 0`$ obeys **identically**
   ```math
   \mathcal{M}_Z' = -\int(d_r I_2 - r^2 R_r):\nabla Z, \qquad \mathcal{P}_{f,j}' = -r^2\int df(R_r X_j), \qquad \mathcal{H}_f' = r^2\int df(R_r T).
   ```
   Averaging the first identity over a cycle gives $`\int_U \frac{1}{2} L(a)\,\mathrm{div}\,Z\,d\Omega = 0`$, forcing uniform colour work density $`L = \mathrm{const} > 0`$ on every isolated sheet.

**Theorem 6.2 (Harmonic Work-Centres, Divergence-Free Relative Clock Current, Shift Rigidity, and Shape-Variation Tensor).**
Put $`V=Y_\tau`$ and let $`Y_\beta`$ denote a derivative in an orthonormal colour direction. Dividing the integrated momentum and work identities by $`r^2 P_r`$ **before** taking $`r \downarrow 0`$ (using $`(R_0 X_j)_\beta\,d^3y = (K Y_\beta)_j\,ds\,d\Omega`$ and $`(R_0 T)_\beta\,d^3y = -V\cdot Y_\beta\,ds\,d\Omega`$ with $`K = g I_3 - Y_s Y_s^\top + V V^\top`$, $`\langle K Y_\beta\rangle_{s,\tau} = \frac{1}{2}\partial_\beta C`$, and $`J_\beta = \langle V\cdot Y_\beta\rangle_{s,\tau} = \frac{1}{4}(\langle A'\cdot A_\beta\rangle - \langle B'\cdot B_\beta\rangle)`$) establishes:
1. *(Harmonic work-centres and global coincidence on punctured $`S^2`$.)* For exact returns,
   ```math
   \mathrm{div}_{S^2}(L\nabla C_j) = 0 \qquad (j = 1, 2, 3), \qquad \mathrm{div}_{S^2}(L J^\sharp) = 0.
   ```
   Whenever a sheet extends over $`S^2`$ minus finitely many punctures with bounded $`C`$, logarithmic cutoff testing yields $`\nabla C_j \equiv 0`$, forcing all work-centres to coincide on every connected sheet (including finite coverings with permutations).
2. *(Compact-support shift exclusion.)* Under a colour-dependent re-centering, label shift, and time-origin shift $`\widetilde{Y}(a, s, \tau) = b(a) + Y(a, s + \sigma(a), \tau + \vartheta(a))`$, the label shift $`\sigma(a)`$ drops out identically while $`\widetilde{C} = C + b`$ and $`\widetilde{J} = J + \frac{1}{2} d\vartheta`$. The differences of normalized one-period momentum and work imbalances tested against $`b_j`$ and $`\vartheta`$ equal
   ```math
   -\frac{L}{2}\int_U \lvert db\rvert^2\,d\Omega, \qquad -\frac{L}{2}\int_U \lvert d\vartheta\rvert^2\,d\Omega.
   ```
   Consequently, out of two same-shape limit families differing by any nonzero smooth compactly supported shift $`(b, \vartheta)`$ inside $`U`$, **at most one** can arise as a limit of exact returns.
3. *(Shape-variation tensor.)* Testing $`\mathcal{M}_Z'`$ with divergence-free target vector fields ($`\mathrm{div}\,Z = 0`$) removes the leading $`d_r\,\mathrm{div}\,Z`$ term at finite $`r`$, yielding after division by $`r^2 P_r`$
   ```math
   \int_U G:\nabla Z\,d\Omega = 0 \quad (\mathrm{div}\,Z = 0), \qquad \frac{G_{\beta\gamma}}{L} = \tfrac{1}{2}\partial_\beta C\cdot\partial_\gamma C + 2J_\beta J_\gamma + \langle W_\beta\cdot K W_\gamma\rangle,
   ```
   where $`W_\beta = Y_\beta - \partial_\beta C - 2J_\beta V`$ is the shape residual. The averaged residual tensor is invariant under $`(b,\sigma,\vartheta)`$: after shifting the arguments, $`W_\beta`$ acquires only $`Y_s\partial_\beta\sigma`$, annihilated by $`K`$. The divergence-free clock current satisfies $`\mathrm{div}(2J\otimes J) = d\lvert J\rvert^2 + 2\iota_{J^\sharp} dJ`$. All conditions are necessary and do not prove existence of a returning core or dynamic stability. $`\square`$

### 6.2 Tier II — Verified Numerical Certificates (Package 450 `raw/data.json`, Tables 14–16)

**100%** of `loops` (`n = 32, 64`) and `sphere` (`n = 16, 32`), together with deterministic `jets` checks across all `4` scales $`r`$, are recomputed independently in pure Python stdlib; the PCG64 `32`-frame maxima in Table 14 are audited directly against `packet_450/raw/data.json`.

**Table 14 (Package 450 — Finite-$`r`$ Local Balance and Limit-Projection Maxima Across `32` Timelike Frames (`jets`)).**
*Across `32` PCG64 timelike frames ($`g \ge 1 - 0.85^2`$), $`\|R_r - R_0\|_{\max}/r^2`$ remains bounded below `2.38` (`2.373090182` at $`r = 0.005`$). Audit maxima (`packet_450/raw/data.json`): `work` $`\le 1.111 \times 10^{-15}`$, `impulse` $`\le 1.777 \times 10^{-15}`$, `proj` $`\le 1.555 \times 10^{-15}`$, `target` $`\le 8.882 \times 10^{-16}`$.*

| Scale $`r`$ | Max `change` | Max `proj` | Max `work` | Max `impulse` | Max `target` |
|---:|---:|---:|---:|---:|---:|
| `1` | `0.9182787253` | `1.554312234e-15` | `1.110223025e-15` | `1.776356839e-15` | `8.881784197e-16` |
| `0.2` | `2.2242854` | `1.554312234e-15` | `8.465450563e-16` | `1.661431409e-15` | `8.881784197e-16` |
| `0.03` | `2.369604243` | `1.554312234e-15` | `1.102308349e-15` | `1.088430561e-15` | `7.098271623e-16` |
| `0.005` | `2.373090182` | `1.554312234e-15` | `9.302657928e-16` | `1.773225782e-15` | `8.881784197e-16` |

**Table 15 (Package 450 — Two-Wave Relativistic-String Averages, Shift Invariance, and Shape-Tensor Decomposition Across $`n \in \{32, 64\}`$ (`loops`)).**
*Replacing exact work-measure weights by uniform longitude gives a nonzero vertical mean error `wrong = 0.1`. Audit maxima (`packet_450/raw/data.json`): `mean` $`\le 4.441 \times 10^{-16}`$, `center` $`\le 3.192 \times 10^{-16}`$, `clock` $`\le 7.772 \times 10^{-16}`$, `form` $`\le 7.356 \times 10^{-16}`$, `refinement` $`\le 1.401 \times 10^{-11}`$.*

| $`n`$ | Min $`g`$ | `mean` | `center` | `clock` | `form` | Min Shape Eig. | Clock Norm | Unweighted Control |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `32` | `0.009275872365` | `4.440892099e-16` | `2.498001805e-16` | `7.771561172e-16` | `3.400058013e-16` | `0.04328209294` | `0.3413611213` | `0.1` |
| `64` | `0.005026083421` | `4.440892099e-16` | `3.191891196e-16` | `4.163336342e-16` | `7.355227538e-16` | `0.04328209293` | `0.3413611213` | `0.1` |

**Table 16 (Package 450 — Spherical Dirichlet Integral vs. Laplacian Integration-by-Parts Benchmark $`-8\pi^2/3`$ (`sphere`)).**
*Both Gauss–Legendre orders match the exact constant $`-8\pi^2/3 = -26.31894507`$ to `sphere` $`\le 1.066 \times 10^{-13}`$ (`packet_450/raw/data.json`).*

| $`n`$ | Gradient Integral | Laplace Integral |
|---:|---:|---:|
| `16` | `-26.31894507` | `-26.31894507` |
| `32` | `-26.31894507` | `-26.31894507` |

---

<a id="p451"></a>
## 7. Package 451: Wave-Profile Return Projections, Forced Full Phase Traversal Without Global Integrability, and Transverse Phase-Crossing Exclusions

### 7.1 Tier I — Exact Continuum Theorems (Package 451 `RETURN.md`, `METRIC.md`, `GAP.md`, `EDGE.md`, `CROSS.md`, `CONTROL.md`, `REJECTED.md`)

Working in the small-core strong-limit setting of §6 ($`h = r^2`$, $`Y = C(a) + \frac{1}{2}(A(a, s + \tau) + B(a, s - \tau))`$, $`p = A'`$, $`q = B'`$, $`\lvert p\rvert = \lvert q\rvert = 1`$, $`p(u) + q(v) \neq 0`$) **without assuming any convergence rate** of $`(n_r, P_r)`$ as $`r \downarrow 0`$, expand the scaled action as $`\int\sqrt{\det(Q + h I_2)}\,d^3y\,d\tau = S_0 + h S_{1,h}`$ ($`S_{1,0} = \frac{1}{2}\int d_0\,\mathrm{tr}(Q^{-1})\,d^3y\,d\tau`$).

**Theorem 7.1 (Rate-Free Wave-Profile Stationarity and Coercive Two-Wave Coupling Functional).**
1. *(Exact finite-$`h`$ wave-profile equations and return-map control.)* Under orthogonal label transport ($`Y_\tau = V \perp Y_s`$, $`m = \lvert Y_s\rvert/\sqrt{g}`$, $`m(0) = 1`$, $`D_s = Y_s/m`$, $`p_h = D_s + V`$, $`q_h = D_s - V`$, $`m F_h = -\delta S_{1,h}/\delta Y`$),
   ```math
   \partial_\tau(m p_h) - \partial_s p_h = h m F_h, \qquad \partial_\tau(m q_h) + \partial_s q_h = -h m F_h,
   ```
   so $`p_h(\tau, s) = p_h(0, s + \tau) + O(h)`$ and $`q_h(\tau, s) = q_h(0, s - \tau) + O(h)`$ relative to the solution's own initial waves. Because nonconstant unit-speed profiles with zero mean have finite symmetry groups, a fixed integer multiple $`T_* = M P`$ satisfies $`2T_*/L \in \mathbb{Z}`$ and $`k_h(s) - s \mp T_h - n_\pm L_h = O(h)`$ for the return map $`k_h`$ after $`M`$ cycles, where $`T_h=M P_r`$, $`L_h`$ is the initial label period, and $`n_\pm`$ are integers — **without any convergence rate assumption on $`p_h - p`$ or $`P_r - P`$**. Multiplying by any $`L`$-periodic variations $`b, c`$ obeying $`p\cdot b' = q\cdot c' = 0`$ and letting $`h \downarrow 0`$ yields
   ```math
   \int_0^{T_*}\oint F_0\cdot b(s + \tau)\,ds\,d\tau = 0, \qquad \int_0^{T_*}\oint F_0\cdot c(s - \tau)\,ds\,d\tau = 0,
   ```
   equivalently stationarity of $`S_{1,0}`$ under independent unit-speed colour-varying deformations of both waves.
2. *(Coercive coupling energy.)* Writing $`a = dA`$, $`b = dB`$, $`c_A = \langle p\cdot a\rangle`$, $`c_B = \langle q\cdot b\rangle`$, $`D_A = \langle p\times a\rangle`$, $`D_B = \langle q\times b\rangle`$ (so $`c_A - c_B = 4J`$, $`\mathrm{div}(c_A - c_B)^\sharp = 0`$), $`8\langle dY\cdot K dY\rangle = 4\lvert dC\rvert^2 + E`$ with
   ```math
   E = \|a - c_A p\|^2 + \|b - c_B q\|^2 + 2D_A\cdot D_B + (c_A - c_B)^2 \ge (1 - \kappa)\bigl(\|a - c_A p\|^2 + \|b - c_B q\|^2\bigr) + (c_A - c_B)^2,
   ```
   where $`\kappa = \|M_p^{1/2} M_q^{1/2}\|_{\mathrm{op}} < 1`$ ($`M_p = I_3 - \langle p p^\top\rangle`$, $`M_q = I_3 - \langle q q^\top\rangle`$) because $`p + q \neq 0`$ prevents $`p`$ and $`-q`$ from sharing a great circle.

**Theorem 7.2 (Correction of Vacuous Global Integrability, Forced Full Relative-Phase Traversal Near Punctures, and Transverse Crossing Exclusion).**
Consider a single-sheet exact-return limit over $`S^2`$ minus finitely many punctures with bounded (hence constant) work-centres $`C`$, such that after independent argument shifts every colour's waves lie in a $`C^2`$-$`\varepsilon`$-neighbourhood of one fixed regular reference pair $`(A_*, B_*)`$ of minimal period $`L`$ in common spatial axes. Use aligned profiles with $`\langle(A-A_*)\cdot p_*\rangle=\langle(B-B_*)\cdot q_*\rangle=0`$, where $`p_*=A_*'`$, $`q_*=B_*'`$. Write $`\lambda,\mu`$ for the original shifts relative to these representatives. In this gauge the last square in the functional is $`\lvert j\rvert^2`$ with $`j=d(\lambda-\mu)+c_A-c_B`$. Wherever it exists, $`\psi`$ denotes a real lift of the relative phase.
1. *(Correction of `GAP.md` by `EDGE.md`: geometric impossibility of $`\int H < \infty`$.)* While `GAP.md` proved a contradiction under the global hypothesis $`\int E\,d\Omega < \infty`$ via the tangent-preserving variation (write $`d_*=p\cdot p_*`$, $`\bar d_*=\langle d_*\rangle`$, $`\xi'=d_*-\bar d_*`$, $`\langle\xi\rangle=0`$) $`b_A = \bar{d}_* A - A_* + \xi p - \langle\xi p\rangle`$, `EDGE.md` reveals that $`\int E < \infty`$ — and even $`\int H < \infty`$ ($`H = \|a\|^2 + \|b\|^2`$) — is **already geometrically impossible without using the PDE**: the global 1-form $`\beta = \oint Y\cdot(Y_s\times d_a Y)\,ds`$ and, choosing the positive fibre orientation, volume density $`\nu = \oint Y_s\cdot(Y_1\times Y_2)\,ds > 0`$ obey $`d\beta = -3\nu\,d\Omega`$, and subtracting an exact differential from $`\bar{\beta}`$ leaves a remainder $`\omega`$ with $`\lvert\omega\rvert \le C\varepsilon\sqrt{H}`$, forbidding $`\int H < \infty`$ on a volume-filling punctured sphere.
2. *(Forced full relative-phase traversal without global integrability.)* Dropping global integrability entirely and testing with compactly supported cutoffs $`\eta^2 b_A, \eta^2 b_B`$ (noting the exact algebraic cancellation $`\langle p\cdot b_A - q\cdot b_B\rangle \equiv 0`$) and, on regions with a lift, $`\eta^2(\psi-k)`$ yields the local Caccioppoli estimates (for small $`\varepsilon`$)
   ```math
   \int\eta^2 H \le C\varepsilon^2\left(\int\eta^2\lvert j\rvert^2 + \int\lvert d\eta\rvert^2\right), \qquad \int\eta^2 H \le C\varepsilon^2\int\bigl(1 + \lvert\psi - k\rvert^2\bigr)\lvert d\eta\rvert^2,
   ```
   forcing $`\int\lvert j\rvert^2 = \infty`$ and ruling out any globally bounded real lift $`\psi`$ of the circular relative phase $`\lambda - \mu \bmod L`$. On conformal cylindrical coordinates $`u = -\log\tan(\theta/2), \chi \bmod 2\pi`$ around a puncture where the boundary flux $`\Phi(u)=\oint\omega`$ eventually satisfies $`\lvert\Phi(u)\rvert \ge b > 0`$,
   ```math
   \int_{[R, 4R]\times S^1} \lvert j\rvert^2 \ge \frac{c b^2 R}{\varepsilon^4} - \frac{C}{R}, \qquad 1 + \inf_k \sup_{[R, 4R]\times S^1}\lvert\psi - k\rvert^2 \ge \frac{c b^2 R^2}{\varepsilon^4} \quad (\text{if lifted}).
   ```
   Hence near at least one puncture, the relative phase $`\lambda - \mu \bmod L`$ must take **every** value on the circle in arbitrarily small neighbourhoods (either via nonzero angular winding or via unbounded lift oscillation).
3. *(Transverse phase-crossing exclusion and open embedded class.)* Whenever the reference pair $`Y_*(s, \tau) = \frac{1}{2}(A_*(s + \tau) + B_*(s - \tau))`$ possesses a nondegenerate zero of $`Y_*(s, \tau) - Y_*(s', \tau + \lambda_0/2)`$ in $`(s, s', \tau)`$ for some $`\lambda_0 \not\equiv 0 \pmod{L}`$, all sufficiently $`C^2`$-close exact-return limits on the punctured sphere are **excluded without any puncture-growth bound** (the implicit function theorem forces distinct colour fibres to intersect at a common time). An explicit open class of individually embedded, cusp-free minimal-period reference pairs realizing this nondegenerate crossing is given, with $`e(\varphi,z)=(\sqrt{1-z^2}\cos\varphi,\sqrt{1-z^2}\sin\varphi,z)`$, by $`p(u) = e(\varphi, 0.1 + 0.5\cos 2\varphi + 0.05\sin 2\varphi)`$ ($`du = (1 - 0.4\cos 2\varphi)\,d\varphi`$), $`w(v) = e(\varphi, -0.1 + 0.5\cos 2\varphi)`$ ($`dv = (1 + 0.4\cos 2\varphi)\,d\varphi`$), and $`B'(v) = -w(N t)`$ with $`v = t + \zeta\sin t`$ for all sufficiently large integers $`N`$ and then sufficiently small nonzero $`\zeta`$ depending on $`N`$. $`\square`$

### 7.2 Tier II — Verified Numerical Certificates (Package 451 `raw/data.json`, Tables 17–19)

**100%** of Package `451` — `metric`, `shape` (all `12` rows), `volume`, `chord`, and `crossing` (all `8` Newton roots) — is recomputed independently from scratch in pure Python stdlib.

**Table 17 (Package 451 — Two-Wave Coupling Energy $`E`$, Coercivity Constant $`\kappa < 1`$, and Gauge/Time-Shift Controls (`metric`, `volume`, `chord`)).**
*Volume orientation control (`volume`) confirms $`\mathrm{curl}\,\beta = 24.5044227`$ vs. $`-3\nu = 24.5044227`$ (`nu = -8.168140899`, `volume` $`\le 5.251 \times 10^{-12}`$). Limiting chord root (`chord`) gives $`h = 0.6959532024`$, $`d = 1.175678007`$, $`\Lambda = -0.2162283979`$, nondegenerate Jacobian `det = -0.06077682187`, `chord` $`\le 2.098 \times 10^{-17}`$. Metric audit maxima (`packet_451/raw/data.json`): `metric` $`\le 1.331 \times 10^{-13}`$, `shifts` $`\le 4.836 \times 10^{-12}`$.*

| $`n`$ | Analytic $`E`$ | Direct $`E`$ | Coercivity $`\kappa`$ | Lower Bound | Label Shift (`gauge`) | Time Shift (`time`) | Zero-Mean Err |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `64` | `0.7739432035` | `0.7739432035` | `0.8843747791` | `0.1135097274` | `1.206601757e-32` | `4` | `4.835947615e-12` |
| `128` | `0.7739432035` | `0.7739432035` | `0.8843747792` | `0.1135097274` | `1.18830833e-32` | `4` | `7.199102425e-17` |

**Table 18 (Package 451 — Tangent-Preserving Retraction: Recorded Coarse $`n = 64`$ Fourier-Interpolation Miss (`analytic = 0`) vs. Analytic-Derivative Recovery (`analytic = 1`, `shape`, `CONTROL.md`)).**
*Preserved transparently (`CONTROL.md`): Fourier-interpolant differentiation at $`n = 64`$ misses the $`10^{-9}`$ tangent threshold (`miss64` $`\le 6.080 \times 10^{-6}`$, max `6.079433365e-06`), explained to `explain` $`\le 3.612 \times 10^{-16}`$ by discrete unit/orthogonality loss (`unit`, `orth`); refining to $`n = 128, 256`$ drops it to `refined` $`\le 1.662 \times 10^{-10}`$, while analytic derivative evaluation (`analytic = 1`) achieves `analytic` $`\le 5.361 \times 10^{-16}`$ already at $`n = 64`$. Scaling ratios confirm $`\mathrm{size} \propto \varepsilon`$ and $`\xi \propto \varepsilon^2`$. Audit maxima (`packet_451/raw/data.json`): `shape` $`\le 2.125 \times 10^{-11}`$, `explain` $`\le 3.612 \times 10^{-16}`$, `miss64` $`\le 6.080 \times 10^{-6}`$, `refined` $`\le 1.662 \times 10^{-10}`$, `analytic` $`\le 5.361 \times 10^{-16}`$.*

| $`n`$ | Angle | Mode | `align` | `unit` | `orth` | `tangent` | `explain` | $`\lVert\xi\rVert_\infty`$ | $`\lVert b_A\rVert_\infty`$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `64` | `0.1` | `0` | `1.794354595e-17` | `2.468822288e-06` | `9.075292684e-05` | `2.454191014e-06` | `1.900261242e-16` | `0.0009107798822` | `0.05105323797` |
| `64` | `0.05` | `0` | `6.032229837e-17` | `6.086807947e-06` | `2.298051357e-05` | `6.079433365e-06` | `1.977555116e-16` | `0.0002290959467` | `0.02540503275` |
| `128` | `0.1` | `0` | `8.098990228e-17` | `1.679000272e-10` | `4.958373045e-09` | `1.661490737e-10` | `3.611412368e-16` | `0.0009108328262` | `0.05105311359` |
| `128` | `0.05` | `0` | `5.837751072e-17` | `9.203249274e-11` | `6.697726596e-09` | `9.153443975e-11` | `2.753942021e-16` | `0.0002291211499` | `0.02565418229` |
| `256` | `0.1` | `0` | `1.019150042e-17` | `1.33226763e-15` | `2.613187444e-14` | `1.469961305e-15` | `2.665410526e-16` | `0.0009123143376` | `0.05119373986` |
| `256` | `0.05` | `0` | `2.309350627e-17` | `1.776356839e-15` | `3.453834441e-14` | `1.827531182e-15` | `3.128092015e-16` | `0.0002291211501` | `0.02565418228` |
| `64` | `0.1` | `1` | `2.124830485e-11` | `4.440892099e-16` | `1.734723476e-16` | `4.614364446e-16` | `2.442552881e-16` | `0.0009107945588` | `0.05105323186` |
| `64` | `0.05` | `1` | `2.12090555e-11` | `4.440892099e-16` | `1.804112415e-16` | `4.935288289e-16` | `2.757329507e-16` | `0.0002291317073` | `0.02540501303` |
| `128` | `0.1` | `1` | `2.058628875e-16` | `4.440892099e-16` | `1.665334537e-16` | `5.360295541e-16` | `2.460812575e-16` | `0.0009108328266` | `0.05105311359` |
| `128` | `0.05` | `1` | `3.444374777e-17` | `4.440892099e-16` | `1.665334537e-16` | `3.868433351e-16` | `2.740863092e-16` | `0.0002291211501` | `0.02565418229` |
| `256` | `0.1` | `1` | `1.618713844e-16` | `4.440892099e-16` | `2.220446049e-16` | `5.342948306e-16` | `2.460812575e-16` | `0.0009123143376` | `0.05119373986` |
| `256` | `0.05` | `1` | `4.662069342e-18` | `4.440892099e-16` | `2.220446049e-16` | `3.93782229e-16` | `3.191885772e-16` | `0.0002291211501` | `0.02565418228` |

**Table 19 (Package 451 — Nondegenerate Phase-Shifted Intersections Across $`N \in \{32, 128\}`$, $`\zeta \in \{0, 0.0001\}`$, and $`n \in \{32, 64\}`$ (`crossing`)).**
*All determinants stay bounded away from zero (`|det| > 0.0604`), certifying an open class of excluded cusp-free embedded reference pairs. Audit maxima (`packet_451/raw/data.json`): `crossing` $`\le 8.882 \times 10^{-16}`$, `refinement` $`\le 4.639 \times 10^{-13}`$.*

| $`N`$ | $`\zeta`$ | $`n`$ | $`u`$ | $`v`$ | $`d`$ | Jacobian `det` | Residual |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `32` | `0` | `32` | `1.552904568` | `0.8750446122` | `1.175745431` | `-0.0604983214` | `8.881784197e-16` |
| `32` | `0` | `64` | `1.552904568` | `0.8750446122` | `1.175745431` | `-0.0604983214` | `4.440892099e-16` |
| `32` | `0.0001` | `32` | `1.5530456` | `0.8752279121` | `1.175833803` | `-0.06042101126` | `4.440892099e-16` |
| `32` | `0.0001` | `64` | `1.5530456` | `0.8752279121` | `1.175833803` | `-0.06042101126` | `2.220446049e-16` |
| `128` | `0` | `32` | `1.566233704` | `0.8748556825` | `1.175682221` | `-0.06075944812` | `6.661338148e-16` |
| `128` | `0` | `64` | `1.566233704` | `0.8748556825` | `1.175682221` | `-0.06075944812` | `5.551115123e-16` |
| `128` | `0.0001` | `32` | `1.566375265` | `0.875038729` | `1.175770682` | `-0.06068240188` | `4.440892099e-16` |
| `128` | `0.0001` | `64` | `1.566375265` | `0.875038729` | `1.175770682` | `-0.06068240188` | `4.996003611e-16` |

---

<a id="p452"></a>
## 8. Package 452: Swept-Surface Degree Obstructions, Closed-Winding Exclusion, Hopf Linking Parity, Framed Self-Linking $`N - 1`$, and Shrinking-Scale Triple Contacts

### 8.1 Tier I — Exact Continuum Theorems (Package 452 `DEGREE.md`, `VOLUME.md`, `WIND.md`, `LINK.md`, `FRAME.md`, `CONTROL.md`, `MATCH.md`, `REJECTED.md`)

For the exclusion results, take the single-sheet hypotheses of Theorem 7.2. Fix one colour and require continuous paths of other colours in the same history whose lifted relative phases span any prescribed finite interval up to an integer period shift, as supplied by the winding or oscillation alternative there. For a reference minimal-period pair $`(A, B)`$ as in §7, define the swept torus map $`F(u, v) = \frac{1}{2}(A(u) + B(v))`$ on $`T^2_L`$ ($`du\wedge dv`$) and its exterior Brouwer degree $`D(y) = \deg((F - y)/\lvert F - y\rvert)`$ ($`y \notin F(T^2_L)`$), and write the phase-$`\delta`$ slice loop as $`C_\delta(u) = \frac{1}{2}(A(u) + B(u - \delta))`$.

**Theorem 8.1 (Swept-Surface Degree Obstruction, Zero-Volume Global Exclusion, and Closed-Winding Vanishing).**
1. *(Degree-based stable intersection without Jacobian nondegeneracy.)* If a bounded 3D domain $`\Omega`$ with piecewise smooth boundary and continuously lifted parameter pairs $`x = (u, v), x' = (u', v')`$ obeys $`G = F(x') - F(x) \neq 0`$ on $`\partial\Omega`$ and $`\deg(G, \Omega, 0) \neq 0`$, then all sufficiently $`C^0`$-close exact-return families possessing long continuous colour paths of lifted relative phase (guaranteed by Theorem 7.2) are excluded (even when intersections are degenerate or tangential, without assuming $`H \neq 0`$). In particular, if two simple regular points $`x_0, x_1 \in T^2_L`$ connected by a smooth path avoiding rank-drop values of $`F`$ have unequal positive-side degrees $`D_+(x_0) \neq D_+(x_1)`$, then such a domain $`\Omega`$ exists.
2. *(Global exclusion for finite critical-value sets.)* Because $`\oint p = \oint q = 0`$, the swept torus encloses **zero oriented volume**:
   ```math
   \int_{\mathbb{R}^3} D(y)\,d^3y = \tfrac{1}{3}\int_{T^2_L} F\cdot(F_u\times F_v)\,du\,dv = 0.
   ```
   Whenever the critical-value set $`\Sigma = \{F(u, v) : p(u) = q(v)\}`$ is **finite**, $`M = F^{-1}(\mathbb{R}^3\setminus\Sigma)`$ is connected (by minimal period $`L`$ and $`p + q \neq 0`$). If either (a) simple points are dense in $`M`$ or (b) the unoriented local-sheet germ-coincidence relation is closed in $`M\times M`$ (automatically satisfied by every **real-analytic** pair $`(A, B)`$, covering both orientable and nonorientable $`k`$-sheeted quotients $`S`$), then $`D`$ must take both signs (or flip normal along a nonorientable loop), yielding $`\deg \neq 0`$ and **excluding all sufficiently close exact-return limits**.
3. *(Closed-winding exclusion without finiteness of $`\Sigma`$.)* If the relative phase has nonzero winding $`m \neq 0`$ around a simple closed loop of colours, the embedded torus $`\mathcal{T}`$ swept at fixed time obeys $`\deg(\mathcal{T}, y) = -m D(y)`$ for every $`y`$ at distance $`> \varepsilon`$ from $`F(T^2_L)`$. Since an embedded torus has exterior degree `0` and single-signed interior degree, permitting arbitrarily small $`\varepsilon`$ forces $`D(y) \equiv 0`$ off $`F(T^2_L)`$ (where $`D(y) = \mathrm{lk}(2y - A, B)`$), which is violated by any single simple point — without any finiteness restriction on $`\Sigma`$.

**Theorem 8.2 (Hopf Linking Parity, Framed Neighbouring-Phase Self-Linking $`N - 1`$, and Shrinking-Scale Triple Contacts).**
1. *(Phase-pair linking law and doubled-slice parity.)* Whenever two regular colour fibres form full preimages (or carry independently established linking number $`h`$), any disjoint phase slices $`C_\delta, C_\gamma`$ of a sufficiently close reference pair must obey $`\mathrm{lk}(C_\delta, C_\gamma) = h`$ for phases realized simultaneously by distinct colours with each position error less than half the reference separation. A mismatch forces the maximum error to be at least that half-separation. In particular, if $`A = B`$ (where $`\Sigma`$ contains the curve $`A`$, outside Theorem 8.1(2)), the doubled slice $`C_{L/2}(u + L/2) = C_{L/2}(u)`$ forces even linking with every disjoint partner, excluding odd $`h`$ (realized analytically by $`z = c + b\cos 3\varphi`$, $`du = (1 - 2c\cos 3\varphi/b)\,d\varphi`$, where strictly convex planar projection gives $`h = 0`$ and positive gap).
2. *(Framed neighbouring-phase linking $`N - 1`$ and shrinking-scale triple contacts.)* Write $`p_c`$ for the unit tangent $`e(\varphi,z)`$ with height and parameter as in (1), and $`W_d`$ for the zero-mean primitive of the analogous tangent with offset $`d`$. Choosing $`A' = p_c`$, $`B(v) = -W_d(N v)/N`$ ($`0 < d < c < b/2, b + c < 1`$, optionally period-broken via $`v = t + \zeta\sin t`$) produces individually embedded cusp-free slices $`C_\delta`$ at every $`\delta`$ for all sufficiently large $`N`$, whose nonvanishing normal framing $`V = (p - q)/2`$ yields
   ```math
   \mathrm{lk}(C_\delta, C_{\delta + \epsilon}) = N - 1 \qquad (\text{for sufficiently large } N \text{ and then sufficiently small } \lvert\epsilon\rvert > 0),
   ```
   which, for such $`N>2`$ and each fixed disjoint phase pair in this window, excludes full preimages of $`\lvert H\rvert=1`$ within the separation tolerance in (1). However, the admissible shift window **has no uniform positive width in $`N`$ and is at most $`O(1/N)`$ along the following subsequence**: at $`b = 0.4, c = 0.12, d = 0.05, \zeta = 0, N \equiv 1 \pmod{6}`$, three $`120^\circ`$-symmetric nondegenerate contacts with local degree `−1` each occur at $`\delta_N = (\lambda_* + O(1/N))/N`$ ($`\lambda_* \approx 0.02119516465`$), contributing a local sum of `−3` as the shift increases. Other zeros are not excluded. The net change from $`N - 1`$ to $`N - 4`$ at shift $`0.04/N`$ is a polygonal observation for $`N=7,19`$ (Tables 21–22). $`\square`$

### 8.2 Tier II — Verified Numerical Certificates (Package 452 `raw/data.json`, Tables 20–23)

**100%** of `control` (`8` rows), `double` (`2` rows), and `match` (`6` rows), plus coarse $`n = 192`$ `degree` (`2` rows: exact Oosterom–Strackee solid-angle sum and two-view polygonal linking), coarse $`N = 7, k = 96`$ `frame` (`4` rows), and coarse $`N = 7, k = 192`$ `path` (`8` rows), are recomputed independently in pure Python stdlib; the finer $`n = 384`$ `degree`, $`N = 7, k = 192`$ / $`N = 19`$ `frame`, and $`N = 7, k = 384`$ / $`N = 19`$ `path` polygons are audited directly against `packet_452/raw/data.json`.

**Table 20 (Package 452 — Swept-Surface Solid-Angle Degree vs. Two-View Linking Across Opposite Sides of a Simple Point (`degree`, `control`, `double`)).**
*Orientation controls (`control`, `8` rows at $`n = 192, 384`$) confirm exact signs `+1, -1, +1, +2` (`orientation` `0` (exact)); doubled-slice analytic $`A = B`$ control (`double`) gives planar separation `gap = 0.8477783993` ($`n = 192`$) and `0.8477237324` ($`n = 384`$) with exact linking `0` (`double` `0` (exact)). Across all `62` linking polygons, `views` `0` (exact). Degree audit maxima (`packet_452/raw/data.json`): `degree` `0` (exact), `solid` $`\le 7.786 \times 10^{-16}`$.*

| $`n`$ | Side | Solid-Angle $`D(y)`$ | View 1 | View 2 | Hits | Min `node` | Min `depth` | Min `sine` | Parallel |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `192` | `-1` | `-1` | `-1` | `-1` | `6` | `0.0656822078` | `0.002050792452` | `0.1099392748` | `0` |
| `192` | `1` | `7.785732814e-16` | `0` | `0` | `4` | `0.03521499077` | `0.002582391864` | `0.1270896851` | `0` |
| `384` | `-1` | `-1` | `-1` | `-1` | `6` | `0.0278440465` | `0.002200403034` | `0.1096537659` | `0` |
| `384` | `1` | `5.521796322e-18` | `0` | `0` | `4` | `0.00755286966` | `0.002410324301` | `0.132599277` | `0` |

**Table 21 (Package 452 — Preserved Initial Finite-Shift Probe ($`\pm 0.04/N`$) at $`k = 192`$ Showing Exact Discrepancy of `3` (`frame`, `CONTROL.md`)).**
*Both $`k = 96, 192`$, both signs, and both $`\zeta \in \{0, 0.001\}`$ yield `3 = N - 4` for $`N = 7`$ and `15 = N - 4` for $`N = 19`$ instead of infinitesimal $`N - 1 = 6, 18`$. Audit certificates (`packet_452/raw/data.json`): `finite shift discrepancy` `3` (exact), `finite shift record` `0` (exact).*

| $`N`$ | $`\zeta`$ | Sign | View 1 | View 2 | Hits | Min `node` | Min `depth` | Min `sine` | Parallel |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `7` | `0` | `-1` | `3` | `3` | `40` | `0.00401654972` | `0.0002084607226` | `0.001114345115` | `0` |
| `7` | `0` | `1` | `3` | `3` | `40` | `0.004717666852` | `0.0002093527532` | `0.001107828632` | `0` |
| `7` | `0.001` | `-1` | `3` | `3` | `40` | `0.02349390354` | `0.0002084008842` | `0.002897216139` | `0` |
| `7` | `0.001` | `1` | `3` | `3` | `40` | `0.01054282423` | `0.0002092856358` | `0.001127180502` | `0` |
| `19` | `0` | `-1` | `15` | `15` | `118` | `0.0006872807288` | `7.62009597e-05` | `0.001499726949` | `0` |
| `19` | `0` | `1` | `15` | `15` | `118` | `0.001376745649` | `7.627791557e-05` | `0.001677128262` | `0` |
| `19` | `0.001` | `-1` | `15` | `15` | `118` | `0.005754219553` | `7.618990854e-05` | `0.002240879729` | `0` |
| `19` | `0.001` | `1` | `15` | `15` | `118` | `0.0007457057869` | `7.626714756e-05` | `0.001964590178` | `0` |

**Table 22 (Package 452 — Chord-Transport Homotopy at Finest $`k = 384`$ Separating Smaller Shift $`0.004/N`$ ($`N - 1`$) From $`0.04/N`$ Jump ($`N - 1 \to N - 4`$, `path`)).**
*At shift $`0.004/N`$, linking equals $`N - 1`$ (`6` and `18`) across all $`t \in \{0, 0.5, 0.9, 1\}`$; at $`0.04/N`$, linking stays $`N - 1`$ through $`t = 0.9`$ and drops by `3` between $`t = 0.9`$ and $`t = 1`$. Audit maxima (`packet_452/raw/data.json`): `frame winding` $`\le 3.553 \times 10^{-15}`$, `path` `0` (exact).*

| $`N`$ | Shift $`N\delta`$ | $`t`$ | Frame Winding | View 1 | View 2 | Hits | Min `node` | Min `depth` | Min `sine` | Parallel |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `7` | `0.04` | `0` | `6` | `6` | `6` | `34` | `0.001759543365` | `0.000219773522` | `0.01230132303` | `0` |
| `7` | `0.04` | `0.5` | `6` | `6` | `6` | `34` | `0.006594049864` | `0.0002753272078` | `0.006216581012` | `0` |
| `7` | `0.04` | `0.9` | `6` | `6` | `6` | `40` | `0.000252440223` | `0.000219844975` | `0.002188456998` | `0` |
| `7` | `0.04` | `1` | `6` | `3` | `3` | `40` | `0.006401598368` | `0.0002093873287` | `0.003888596142` | `0` |
| `7` | `0.004` | `0` | `6` | `6` | `6` | `36` | `0.00147825439` | `2.202626462e-05` | `0.0003949149452` | `0` |
| `7` | `0.004` | `0.5` | `6` | `6` | `6` | `40` | `0.004554313752` | `2.752712472e-05` | `0.0005912750327` | `0` |
| `7` | `0.004` | `0.9` | `6` | `6` | `6` | `64` | `0.0005725964106` | `2.194706062e-05` | `0.0004722467573` | `0` |
| `7` | `0.004` | `1` | `6` | `6` | `6` | `74` | `0.00371083017` | `2.089140142e-05` | `0.0004496187036` | `0` |
| `19` | `0.04` | `0` | `18` | `18` | `18` | `104` | `0.001860065276` | `5.847763741e-05` | `0.008881629214` | `0` |
| `19` | `0.04` | `0.5` | `18` | `18` | `18` | `104` | `0.002979132649` | `0.0001004548468` | `0.009150962364` | `0` |
| `19` | `0.04` | `0.9` | `18` | `18` | `18` | `114` | `0.0008464302763` | `8.01720189e-05` | `0.002454810936` | `0` |
| `19` | `0.04` | `1` | `18` | `15` | `15` | `118` | `0.001225065225` | `7.631869012e-05` | `0.002927658624` | `0` |
| `19` | `0.004` | `0` | `18` | `18` | `18` | `104` | `0.003567756951` | `5.84974509e-06` | `0.0009353837023` | `0` |
| `19` | `0.004` | `0.5` | `18` | `18` | `18` | `132` | `0.001668429508` | `1.004524183e-05` | `0.001207777115` | `0` |
| `19` | `0.004` | `0.9` | `18` | `18` | `18` | `188` | `0.002365482023` | `8.01345163e-06` | `0.0009725252928` | `0` |
| `19` | `0.004` | `1` | `18` | `18` | `18` | `224` | `0.0008294302429` | `7.627737161e-06` | `0.0009273668983` | `0` |

**Table 23 (Package 452 — Exact Localization of the Three $`120^\circ`$-Symmetric Degree-`−1` Shrinking-Scale Contacts (`match`, `MATCH.md`)).**
*All three roots satisfy $`0.004 < \lambda < 0.04`$ (`0.02119516465` at $`1/N = 0`$, `0.02143127091` at $`N = 7`$, `0.02122683216` at $`N = 19`$) with strictly negative determinant (`det <= -0.1842489575`), consistent with a local contribution of `−3` and the observed polygonal jump. Audit maxima (`packet_452/raw/data.json`): `residual` $`\le 5.035 \times 10^{-16}`$, `refinement` $`\le 4.858 \times 10^{-15}`$.*

| $`n`$ | $`N`$ | $`s`$ | $`h`$ | Contact Shift $`\lambda`$ | Jacobian `det` | Residual |
|---:|---:|---:|---:|---:|---:|---:|
| `24` | `0` | `0` | `0.4498156092` | `0.02119516465` | `-0.2043748964` | `1.110223025e-16` |
| `24` | `7` | `0.001240328515` | `0.452629649` | `0.02143127091` | `-0.1842489575` | `5.034405433e-16` |
| `24` | `19` | `0.000421464944` | `0.4501943858` | `0.02122683216` | `-0.1967248991` | `1.271920262e-16` |
| `48` | `0` | `0` | `0.4498156092` | `0.02119516465` | `-0.2043748964` | `1.359739956e-16` |
| `48` | `7` | `0.001240328515` | `0.452629649` | `0.02143127091` | `-0.1842489575` | `2.077037091e-16` |
| `48` | `19` | `0.000421464944` | `0.4501943858` | `0.02122683216` | `-0.1967248991` | `2.498001805e-16` |

---

<a id="p453"></a>
## 9. Package 453: Closed Circular Tubes of Moving Canonical Disks, Spatial-Turn Pendulum Minimization, Finite-Thickness Radial Selection, and Correction of the Subleading Coefficient

### 9.1 Tier I — Exact Continuum Theorems and Explicit Correction Log (Package 453 `CIRCLE.md`, `RADIAL.md`, `PRICE.md`, `TURN.md`, `NEAR.md`, `CORRECTION.md`, `REJECTED.md`)

On open $`\mathbb{R}^3`$ with quiet exterior, wrap a smooth canonical disk datum $`(n, \pi)`$ of radius $`a`$ (quiet collar at $`r = a`$, degree $`\lvert d\rvert = 1`$, nonzero disk momentum $`\int p^0\,d^2y = (M, 0), M > 0`$) around a circle of radius $`R > a`$ ($`\rho = R + u`$, $`q = (u, v) = Q_\beta y`$, volume $`\rho\,du\,dv\,d\phi`$). Use $`G=I_2+XX^\top`$ on the tangent plane, $`p_i^0=-\pi\cdot\partial_i n`$, $`K=\int y\cdot p^0\,d^2y`$, $`B=\tfrac12\int(y_1+i y_2)(p^0_1+i p^0_2)\,d^2y`$, and identify horizontal pairs with complex numbers. Canonical inversion $`h^2 = \det G + \Pi^\top G\Pi, N_t = G\Pi/h, D = (\det G)^2/h^2 > 0`$ guarantees smooth nondegenerate Cauchy data (without claiming equilibrium or long-time persistence).

**Theorem 9.1 (Pure Spatial Disk Rotation Criterion, Forced Backward Turns, and Exact Pendulum Minimization).**
1. *(Exact $`P = J = 0`$ criterion under pure spatial rotation.)* Setting $`N = n(y), \Pi = \pi(y)`$ with total winding $`\beta(2\pi) - \beta(0) = 2\pi m`$ yields Hopf degree $`H = -m d^2`$ and exact Cartesian integrals ($`F(\beta) = R M e^{i\beta} + \frac{1}{2}(K + i L) + B e^{2i\beta}`$, $`L = \int(y_1 p^0_2 - y_2 p^0_1)`$)
   ```math
   P_z = \int_0^{2\pi}\mathrm{Im}\,F\,d\phi, \qquad P_h = \int_0^{2\pi} e^{i\phi}(\mathrm{Re}\,F - i\beta' L)\,d\phi, \qquad J_z = -2\pi m R L, \qquad J_h = -i R\int_0^{2\pi} e^{i\phi}\mathrm{Im}\,F\,d\phi.
   ```
   For $`\lvert m\rvert = 1`$, a smooth closed assembly with $`P = J = 0`$ exists **if and only if** $`L = 0`$ for the chosen disk centre (always achievable for any $`M > 0`$ by translating the disk origin along $`L - c_1 M_2 + c_2 M_1 = 0`$ whenever a quiet collar permits). Uniform rotation $`\beta = m\phi + \mathrm{const}`$ fails whenever $`M > 0`$; sufficiency at $`L = 0`$ is given explicitly by $`\beta = m\phi + w(k\phi)`$ ($`k \ge 4`$, or $`k \ge 3`$ if $`B = 0`$) with $`\langle e^{iw}\rangle = 0`$.
2. *(Forced backward turning and elliptic pendulum minimizer.)* At $`L = B = 0`$, the exact balance conditions $`z_{-1} = z_1 = 0, \mathrm{Im}\,z_0 = 0`$ ($`z = e^{i\beta}`$, $`z_j=\langle z e^{-ij\phi}\rangle`$) forbid any monotonic degree-$`\pm 1`$ turn ($`\beta'`$ must reverse sign along the ring) and force $`\langle(\beta')^2\rangle > 2`$. Within the $`k`$-fold modulated family $`\beta = m\phi + w(k\phi)`$ ($`\langle e^{iw}\rangle = 0`$), the leading quadratic cost $`\langle(\beta')^2\rangle = 1 + k^2\langle w'^2\rangle`$ is uniquely minimized (up to phase shifts) by the single-swing pendulum solution $`w'' = -\nu^2\sin w`$:
   ```math
   \sin(w/2) = b\,\mathrm{sn}(\nu\xi, b), \qquad \nu = \frac{2\mathsf{K}(b)}{\pi}, \qquad \frac{2\mathsf{E}(b)}{\mathsf{K}(b)} - 1 = 0, \qquad \langle w'^2\rangle = 4\nu^2\bigl(b^2 - \tfrac{1}{2}\bigr).
   ```

**Theorem 9.2 (Finite-Thickness Equivariant Radial-Selection Minimum, Corrected Subleading $`R^{-3}`$ Asymptotics, and Near-Minimal Zero-Size-Rate Preparations).**
Take the equivariant degree-$`-1`$ disk $`n(r, \theta) = (\sin f(r)\cos\theta, \sin f(r)\sin\theta, \cos f(r))`$ ($`f = \pi - 2\arctan(r/\ell)`$ on an inner disk cut off smoothly to `0` in the collar, conformal stretch $`\lambda = 2\ell/(\ell^2 + r^2)`$) with $`\pi(y) = -c(r) n_1(y)`$, where $`n_1=\partial_{y_1}n`$ and $`c`$ is smooth, radial, nonnegative, supported strictly inside the conformal disk, with $`c(0)>0`$ ($`p^0 = w(r) e_1`$, $`w = c\lambda^2`$, $`L = B = K = 0`$), and allow simultaneous target rotation $`\mathcal{R}_\gamma`$ around the quiet pole alongside spatial rotation $`Q_\beta`$: $`N = \mathcal{R}_\sigma n(q)`$, $`\Pi = -c\,\mathcal{R}_\sigma dn(q)(\cos\beta, \sin\beta)^\top`$ ($`\sigma = \gamma - \beta`$, $`H = \mathrm{wind}\,\sigma`$).
1. *(Exact finite-thickness energy minimizers at $`R \ge 4a`$.)* Setting $`h_0^2 = (1 + f'^2)(1 + \sin^2 f/r^2) + \lvert\Pi\rvert^2 + w^2`$, $`U = (1 + f'^2)\sin^2 f`$, $`V = r^2 w^2`$, $`W = U + V\sin^2(\chi - \beta)`$, the exact tube energy splits as $`E = 2\pi R\int(h_0 - 1)\,d^2q + \int_0^{2\pi} F_\beta(\sigma')\,d\phi`$ with $`F_\beta(k) = \int(\sqrt{\rho^2 h_0^2 + k^2 W} - \rho h_0)\,d^2q`$. For every $`R \ge 4a`$, antipodal-pair rearrangement ($`S_{xW} > 0`$ for $`0 < \lvert k\rvert \le 2`$) combined with strict convexity and the supporting tangent line at $`k = m = \pm 1`$ ($`F'_\beta(2) > F'_0(1)`$) proves
   ```math
   F_\beta(k) \ge F_0(1) + m F'_0(1)(k - m) \qquad \forall\,k \in \mathbb{R}, \;\beta \in \mathbb{R},
   ```
   with equality **if and only if** $`k = m`$ and $`\beta \equiv 0 \text{ or } \pi \pmod{2\pi}`$. Hence the two pure-radial assemblies $`\sigma = m\phi + \sigma_0`$, $`\beta \equiv 0`$ or $`\pi`$ ($`\eta = \cos\beta = \pm 1`$) are, up to a constant target rotation, the **unique exact minimizers** in this canonical class at fixed $`H = m`$: both share identical $`N`$ and pointwise energy density, satisfy $`\lvert H\rvert = 1`$ and $`P = J = Q = 0`$, and impart opposite nonvanishing radial axis speeds $`V_\rho = \eta c(0)(1 + \lambda(0)^2)/h(0)`$ and second-moment rates $`I'(0) = 4\pi\eta(R^2 M + \int u^2 w)`$ (unchanged by $`H \mapsto -H`$).
2. *(Corrected subleading $`R^{-3}`$ expansion and explicit withdrawal of initial factor-of-2 error — `packet_453/CORRECTION.md`.)* Write $`\chi=\arg(u+iv)`$, $`A=\int W/h_0\,d^2q`$, $`B_\beta=\int u^2W/h_0\,d^2q`$, and $`C=\int W^2/h_0^3\,d^2q`$. Expanding $`F_\beta(k)`$ at bounded $`k`$ as $`R \to \infty`$ gives
   ```math
   F_\beta(k) = \frac{A k^2}{2R} + \frac{k^2 B_\beta/2 - k^4 C/8}{R^3} + O(R^{-5}), \qquad B_\beta - B_0 = \tfrac{1}{4}\sin^2\beta\int\frac{r^2 V}{h_0}\,d^2q,
   ```
   so the $`O(R^{-1})`$ term selects uniform twist $`k = m`$ while radial axis selection $`\beta \equiv 0 \pmod{\pi}`$ enters only at $`O(R^{-3})`$ with cost excess $`F_\beta(1)-F_0(1)=\frac{1}{8}\sin^2\beta\,R^{-3}\int (r^2 V/h_0)\,d^2q+O(R^{-5})`$. **Explicit Erratum Notice (`CORRECTION.md`):** The initial stage (`ef06778fe`) miscomputed the angular average $`\langle\cos^2\chi\sin^2(\chi - \beta)\rangle = \frac{1}{8} + \frac{1}{4}\sin^2\beta`$ by a factor of `2`, stating `1/2` in $`B_\beta - B_0`$ and `1/4` in the cost excess (yielding the **withdrawn** control limit `0.000561104` at $`r = 0.4, \beta = \pi/2, k = 1`$ against direct finite-$`R`$ evaluations `0.000277109, 0.000279699, 0.000280339` at $`R = 4, 8, 16`$). That factor-of-2-too-large coefficient is **formally withdrawn** and replaced by `1/4` in $`B_\beta - B_0`$ and `1/8` in the cost excess (correct limit `0.000280552031`); the exact finite-thickness inequalities and $`R \ge 4a`$ minimization theorem above are completely unaffected.
3. *(Near-minimal preparations with zero initial size rate.)* Allowing varying $`\beta(\phi)`$ at fixed $`\sigma' = m`$ with quadrant-alternation $`\beta(\phi + \pi/2) = \beta(\phi) + \pi`$ yields $`P = J = Q = 0`$ **and** $`I'(0) = 0`$ while keeping identical $`N`$ and disk momentum $`M`$. Smoothing four step transitions of width $`\delta \downarrow 0`$ gives $`0 < E - E_{\min} \le 4\delta\max_\beta(F_\beta(1) - F_0(1)) \to 0`$ (at unbounded canonical-momentum gradient), while the smooth profile $`\beta = 2\phi`$ lies at $`O(R^{-3})`$ energy excess with $`I'(0) = 0`$. Thus small energy excess alone does not force nonzero radial expansion or contraction. $`\square`$

### 9.2 Tier II — Verified Numerical Certificates (Package 453 `raw/data.json`, Tables 24–27)

**100%** of Package `453` — `axis`, `knots`, `plane` (pure-stdlib AGM elliptic integrals, Jacobi `sn/cn`, and Bessel $`J_0`$ zero), `tube` (all `20` rows), and `energy` (all `45` rows including corrected $`R^{-3}`$ asymptotics) — is recomputed independently from scratch in pure Python stdlib.

**Table 24 (Package 453 — Spatial-Turn Elliptic Pendulum Minimizer vs. Bessel-Zero Sine Control (`plane`, `axis`, `knots`)).**
*Equivariant radial axis speeds (`axis`) verify `0.1968748077` ($`\eta = +1`$) and `-0.1968748077` ($`\eta = -1`$, exact $`\pm 1/\sqrt{25.8}`$, `axis` `0` (exact)). Two-view polygonal linking (`knots`, offset $`r e^{-im\phi}`$, spatial winding $`-m`$) confirms `first = second = m` for $`m = -1`$ (`hits = 6`, `depth = 0.4000188881`) and $`m = +1`$ (`hits = 4`, `depth = 0.4000188881`). Pendulum modulation achieves cost `2.848128587` strictly below Bessel-zero sine `2.891592981` with minimum turning rate `-7.058162329 < 0`. Audit maxima (`packet_453/raw/data.json`): `axis` `0` (exact), `profile` $`\le 1.333 \times 10^{-15}`$.*

| $`n`$ | Elliptic Modulus $`b`$ | Mean $`\lvert\langle e^{iw}\rangle\rvert`$ | Quadrature Cost | Exact $`4\nu^2(b^2 - \frac{1}{2})`$ | Sine Control $`z_0^2/2`$ | Min Turn Rate $`1 + 3w'`$ |
|---:|---:|---:|---:|---:|---:|---:|
| `256` | `0.9089085575` | `1.447039112e-16` | `2.848128587` | `2.848128587` | `2.891592981` | `-7.058162329` |
| `512` | `0.9089085575` | `7.376145398e-17` | `2.848128587` | `2.848128587` | `2.891592981` | `-7.058162329` |

**Table 25 (Package 453 — Direct Cartesian Sums Across All `10` Tube Assemblies at Finest Grid $`n = 512`$ (`tube`)).**
*Cases `0, 1` ($`\beta \equiv 0, m = \pm 1`$) and `2, 3` ($`\beta \equiv \pi, m = \pm 1`$) give exact balanced $`P = J = Q = 0`$ with opposite size rates `+19.12009512` and `-19.12009512`; cases `4, 5` ($`\beta = 2\phi`$) give $`P = J = Q = 0`$ and zero size rate; case `6` (uniform pure spatial turn $`\beta = \phi`$) fails balance (`P = 1.189060642, J = 4.756242568`); cases `7, 8` ($`k = 3, 4`$ pendulum-modulated spatial turns) restore $`P = J = 0`$; case `9` ($`L \neq 0`$) leaves nonzero axial spin `Jz = 0.09512485137` (entries are single-circle angular averages at $`r = 0.4, R = 4, \ell = 1, c = 0.2`$ without the $`2\pi`$ toroidal-angle or radial $`r\,dr`$ volume factors, accounting for the $`2\pi`$ ratio relative to the full 3D integral $`I'(0) = 4\pi\eta(R^2 M + \int u^2 w)`$ in Theorem 9.2(1)). Audit maxima across both $`n = 256, 512`$ (`packet_453/raw/data.json`): `cartesian` $`\le 1.422 \times 10^{-14}`$, `balanced` $`\le 4.099 \times 10^{-15}`$, `internal` $`\le 1.915 \times 10^{-16}`$, `motion` $`\le 4.441 \times 10^{-16}`$, `size` $`\le 1.185 \times 10^{-15}`$.*

| Case | $`\lvert P\rvert`$ | $`\lvert J\rvert`$ | $`J_z`$ | $`\lvert Q\rvert`$ | Size Rate $`I'(0)`$ | Disk Motion | Formula Err |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `0` | `9.750591538e-17` | `2.11103198e-17` | `2.11103198e-17` | `1.058734715e-16` | `19.12009512` | `0.594530321` | `1.0051246e-16` |
| `1` | `2.074225575e-16` | `2.008936275e-17` | `-2.008936275e-17` | `5.191521403e-17` | `19.12009512` | `0.594530321` | `2.074225575e-16` |
| `2` | `2.912358619e-16` | `1.87657326e-17` | `5.405199581e-18` | `1.914610686e-16` | `-19.12009512` | `0.594530321` | `1.721420835e-16` |
| `3` | `2.912358619e-16` | `8.113446257e-18` | `-8.113446257e-18` | `4.546195235e-17` | `-19.12009512` | `0.594530321` | `8.182804256e-17` |
| `4` | `2.036843188e-16` | `2.446437263e-16` | `-6.125742275e-18` | `3.32850067e-17` | `-8.881784197e-16` | `0.594530321` | `2.960594732e-16` |
| `5` | `2.557632925e-16` | `8.648310859e-16` | `1.00288701e-18` | `9.25276204e-17` | `-1.184237893e-15` | `0.594530321` | `8.648310859e-16` |
| `6` | `1.189060642` | `4.756242568` | `-2.281342071e-17` | `1.189060642` | `-1.184237893e-15` | `0.594530321` | `1.154631946e-14` |
| `7` | `2.65254579e-16` | `4.098010903e-15` | `-9.016948068e-17` | `1.189060642` | `1.554312234e-15` | `0.594530321` | `3.54289939e-15` |
| `8` | `4.089429894e-16` | `1.175449079e-15` | `8.268848569e-17` | `1.189060642` | `0.2853745541` | `0.594530321` | `1.45745684e-15` |
| `9` | `1.179795266` | `4.645251082` | `0.09512485137` | `1.189060642` | `-2.371388484` | `0.594530321` | `2.81979301e-15` |

**Table 26 (Package 453 — Exact Supporting-Line Energy Gap at $`R = 16`$ Across $`\beta \in \{0, \pi/4, \pi/2\}`$ and $`k \in \{0, 1, 1.5, 2, 5\}`$ (`energy`)).**
*Among the sampled pairs the supporting-line gap vanishes only at $`\beta = 0, k = 1`$ (`0`) and is strictly positive everywhere else, confirming uniqueness of the exact minimizer even at large steps ($`k = 5`$). Independent 3-column determinant / canonical inversion check across all `45` rows (`R = 4, 8, 16`, `packet_453/raw/data.json`): `canonical` $`\le 2.240 \times 10^{-14}`$.*

| Angle $`\beta`$ | Step $`k`$ | Mean Excess `cost` | Support Gap `gap` | Canonical Err |
|---:|---:|---:|---:|---:|
| `0` | `0` | `0` | `0.01486434094` | `0` |
| `0` | `1` | `0.01486777152` | `0` | `1.065814104e-14` |
| `0` | `1.5` | `0.03344766306` | `0.003713835314` | `2.221139939e-14` |
| `0` | `2` | `0.05945051688` | `0.0148506329` | `2.239181063e-14` |
| `0` | `5` | `0.3706707826` | `0.2368745612` | `1.698641228e-14` |
| `0.7853981634` | `0` | `0` | `0.01486434094` | `0` |
| `0.7853981634` | `1` | `0.01486780574` | `3.42211069e-08` | `1.609823386e-14` |
| `0.7853981634` | `1.5` | `0.03344773993` | `0.003713912178` | `1.803418526e-14` |
| `0.7853981634` | `2` | `0.05945065319` | `0.01485076922` | `1.675048988e-14` |
| `0.7853981634` | `5` | `0.3706716103` | `0.2368753889` | `2.076117056e-14` |
| `1.570796327` | `0` | `0` | `0.01486434094` | `0` |
| `1.570796327` | `1` | `0.01486783996` | `6.844221354e-08` | `1.501923586e-14` |
| `1.570796327` | `1.5` | `0.03344781679` | `0.003713989043` | `1.770111835e-14` |
| `1.570796327` | `2` | `0.05945078951` | `0.01485090553` | `1.714600684e-14` |
| `1.570796327` | `5` | `0.370672438` | `0.2368762167` | `1.770805724e-14` |

**Table 27 (Package 453 — Verification of Corrected Subleading $`R^{-3}`$ Radial-Selection Coefficient ($`\frac{1}{8}\sin^2\beta`$) Across $`R \in \{4, 8, 16\}`$ (`energy`, `CORRECTION.md`)).**
*Direct $`R^3(F_\beta(1) - F_0(1))`$ converges monotonically to the corrected limit `0.0001402760155` ($`\beta = \pi/4`$) and `0.000280552031` ($`\beta = \pi/2`$, superseding the withdrawn factor-of-2-too-large `0.000561104`). Audit maxima (`packet_453/raw/data.json`): `relative at R16 beta 0.7854` $`\le 7.583 \times 10^{-4}`$, `relative at R16 beta 1.571` $`\le 7.583 \times 10^{-4}`$.*

| Radius $`R`$ | Angle $`\beta`$ | Scaled Diff $`R^3\Delta F`$ | Corrected Limit $`\frac{1}{8}\sin^2\beta\,r^2 V/h_0`$ | Relative Err $`\lvert\mathrm{diff}/\mathrm{limit} - 1\rvert`$ |
|---:|---:|---:|---:|---:|
| `4` | `0.7853981634` | `0.0001385544636` | `0.0001402760155` | `0.01227260334` |
| `4` | `1.570796327` | `0.0002771086481` | `0.000280552031` | `0.01227359824` |
| `8` | `0.7853981634` | `0.0001398495709` | `0.0001402760155` | `0.003040039311` |
| `8` | `1.570796327` | `0.000279699124` | `0.000280552031` | `0.003040102643` |
| `16` | `0.7853981634` | `0.0001401696539` | `0.0001402760155` | `0.0007582310276` |
| `16` | `1.570796327` | `0.0002803393066` | `0.000280552031` | `0.0007582350139` |

---

## 10. Structural Synthesis Across Packages 446–453

Uniting Packages `446–453` maps a sharp structural boundary between global conservation laws, localized topological cores, and periodic wave/sheet dynamics inside the unmodified pure-root action $`\mathcal{L}_0 = 1 - \sqrt{D}`$:

1. **Global equilibrium moments vs. rotor area-moment escape (§§2, 4):** At arbitrary finite amplitude on open $`\mathbb{R}^3`$, rest-frame equilibrium collapses all `36` second stress moments to a `6`-component cutoff-independent symmetric tensor $`C`$ and constrains work-flux rotation $`L`$ simultaneously against size and $`C`$ (§2). On a rotor, however, mechanical angular momentum acquires an oriented-area term $`q_0 V`$ capable of dominating $`\sqrt{W I_\perp}`$ on individual slices of the two-torus family. Separately, slow phase tails make the mechanical moment sensitive to anisotropic windows (§2). For the matched data of Theorem 4.2, identical second moments and their first two derivatives coexist with opposite colour imbalances. An imbalance of order $`r`$ limits the joint smooth, capped, regular-collar regime to time $`O(r)`$. The anisotropic escape estimate instead concerns a sustained relative mean imbalance on exact cycles (§4).
2. **Rigid periodic backgrounds vs. unidirectional meromorphic columns (§§3, 5):** Every static periodic cell without exponential instability fails to achieve full 3D transverse area-form wave visibility (§3), while subluminal energetically nonnegative relative equilibria pay for joint wave-and-static visibility with at least three secularly drifting zero modes and amplification at least $`c_0/r`$ with zero first budget variations on large coverings (§3). At the lightlike boundary $`\lvert c\rvert = 1`$, the bent Weierstrass example achieves spatial rank `3` without exponential Floquet instability, yet the full minimal-graph PDE forbids overlap of the two longitudinal velocities on nonconstant meromorphic sections. Overlap in meromorphic Cauchy data gives a nontrivial second-order Cauchy–Riemann defect, with a definite distortion sign for the two affine shifts. This classification also entails $`b_0 = \sigma b_z`$ on every single-side branch (§5).
3. **Small-core fibre-sheet obstruction cascade vs. balanced canonical tubes (§§6–9):** Under the isolated timelike and strong convergence hypotheses of §6, exact returns impose four conditions beyond the standalone string equation — uniform colour work $`L`$, harmonic work-centres $`C`$, divergence-free relative clock current $`J`$, and shape-variation stationarity (§6). Without assuming any convergence rate or vacuous global integrability, for one sheet with bounded centre over a finitely punctured sphere and sufficiently close aligned profiles as in Theorem 7.2, wave-profile stationarity forces full relative-phase circle traversal near at least one puncture (§7), which swept-surface zero-volume degree theory turns into a global exclusion for every real-analytic minimal-period reference pair with finite critical-value set (supplemented by closed-winding vanishing and framed $`N - 1`$ linking parity, §8). Conversely, balanced smooth $`\lvert H\rvert = 1, P = J = Q = 0`$ moving Cauchy data are explicitly constructible on closed circular tubes of canonical disks — with exact finite-thickness ($`R \ge 4a`$) radial-selection minimization (and corrected $`\frac{1}{8}\sin^2\beta\,R^{-3}`$ subleading cost) alongside near-minimal alternating-$`\beta`$ zero-size-rate preparations (§9) — sharpening the central remaining frontier to long-time nonlinear PDE evolution beyond single-slice and small-core periodic ansatzes.

---

## 11. Tier III — Unified Exclusion & `OPEN` Ledger (Packages 446–453)

All `31` open mathematical problems sealed verbatim in `packet_446..453/OPEN.md` are preserved without overclaiming closure, alongside the explicit exclusion boundaries recorded in `packet_446..453/REJECTED.md` (no existence proof of a smooth stationary spinning or returning $`\lvert H\rvert = 1`$ core, no global long-time evolution or stability theorem for circular canonical tubes, no exclusion of general time-pulsating periodic cells with indefinite Hessians, and explicit withdrawal of the initial factor-of-2-too-large $`R^{-3}`$ coefficient in `packet_453/CORRECTION.md`).

**Table 28 (Unified `31`-Item `OPEN` Ledger Across Packages `446–453`).**
*Every row binds verbatim to its bundled `packet_<NNN>/OPEN.md` source inside `PAPER_CVII_PRIMARY_INPUTS.zip` and carries status `OPEN`.*

| Open ID | Pkg | Unresolved Pure-PDE Problem | Archive Source | Status |
|---|---:|---|---|---|
| `OPEN-446.1` | 446 | Determine whether at least one smooth finite-amplitude regime with nonzero rotation, stationary local averages, and finite $`I`$ exists in the $`\alpha = 0`$ branch; the derived spin-stress inequalities are necessary only. | `packet_446/OPEN.md` | OPEN |
| `OPEN-446.2` | 446 | Determine whether the full PDE on stationary averages forbids dominance of the rotor area-moment term $`q_0 V`$ achievable on single Cauchy slices, or whether a pure $`\sqrt{W I_\perp}`$ bound for $`J`$ holds on a narrower dynamical class. | `packet_446/OPEN.md` | OPEN |
| `OPEN-446.3` | 446 | Quantify how much the constants $`c_1, c_2`$ tighten upon incorporating pre-averaging rank $`\le 2`$, single-map derivative compatibility, and remaining Euler–Lagrange identities, and test whether a definite sign of $`C`$ is excluded. | `packet_446/OPEN.md` | OPEN |
| `OPEN-446.4` | 446 | Identify free-evolution conditions sufficient for $`J`$ to be independent of general smooth cutoff windows without absolute convergence and to justify interchanging the infinite-time and large-radius limits. | `packet_446/OPEN.md` | OPEN |
| `OPEN-447.1` | 447 | Determine whether an exact periodic cell with positive intrinsic motion $`d_* > 0`$ and soft mean temporal-loop area variation exists that passes both wave and static readout tests (including indefinite-Hessian relative equilibria and general pulsations). | `packet_447/OPEN.md` | OPEN |
| `OPEN-447.2` | 447 | If accompanying static $`\mathbf{B}`$ is permitted, determine whether a local source of nonzero $`g`$ exists on the boundary lightlike column, resolving forced-linear compatibility on the static-zero plane and the spectrum outside the three explicit Bloch branches. | `packet_447/OPEN.md` | OPEN |
| `OPEN-447.3` | 447 | Determine what remains of the large-covering $`1/r`$ amplification after quotienting out independent per-cell frame shifts, requiring control of intrinsic shape and nonlinear evolution at fixed finite budgets. | `packet_447/OPEN.md` | OPEN |
| `OPEN-447.4` | 447 | Determine whether the regular finite-dimensional neutral-mode complement hypothesis in the periodic-frequency theorem can be removed, and what pairing/readout constraints survive when spectrum accumulates at Floquet multiplier `1`. | `packet_447/OPEN.md` | OPEN |
| `OPEN-448.1` | 448 | Determine whether colour equipartition, half-work kinetic/area equipartition, all spatial tensor balances, and smooth evolution of linked fibres can be realized simultaneously over a full small-radius cycle, including rank-drop loci. | `packet_448/OPEN.md` | OPEN |
| `OPEN-448.2` | 448 | Determine whether an interior anisotropic $`O(r^{-2})`$ escape channel can balance all colour harmonics simultaneously or whether Euler–Lagrange evolution inevitably radiates the cost outward (tracking the sign of $`C`$ and transition-layer flux). | `packet_448/OPEN.md` | OPEN |
| `OPEN-448.3` | 448 | Analyze moving cores and backgrounds that are regular only at fixed macroscopic distances, estimating both boundary currents across intermediate radii without uniform $`r \le \lvert x\rvert \le 2r`$ collar bounds. | `packet_448/OPEN.md` | OPEN |
| `OPEN-448.4` | 448 | Determine whether matched-budget opposite-imbalance Cauchy pairs can be constructed with uniform higher-derivative control at scale $`r`$ sufficient to prove a uniform lower bound on the observation lifespan. | `packet_448/OPEN.md` | OPEN |
| `OPEN-449.1` | 449 | Compute the fraction of work transferred into non-holomorphic modes after two counter-moving packets separate on a static meromorphic torus at finite amplitude, accounting for modal projections and phase shifts beyond the instantaneous sign. | `packet_449/OPEN.md` | OPEN |
| `OPEN-449.2` | 449 | Establish a quantitative stability extension of the unidirectional meromorphic classification for small nonzero transverse non-conformality with higher-derivative control, including branch-point mergers and loss of compactness at fixed degree. | `packet_449/OPEN.md` | OPEN |
| `OPEN-449.3` | 449 | Determine whether an active background can gain an independent static readout by deforming the background itself outside the meromorphic class (varying probes alone while keeping $`N_t = \pm N_z`$ cannot evade $`b_0 = \sigma b_z`$). | `packet_449/OPEN.md` | OPEN |
| `OPEN-450.1` | 450 | Determine whether at least one smoothly embedded small-core limit with $`\lvert H\rvert = 1`$, strict $`g > 0`$ on regular tubes, and simultaneous satisfaction of uniform $`L`$, harmonic $`C`$, divergence-free $`J`$, and shape-tensor stationarity exists. | `packet_450/OPEN.md` | OPEN |
| `OPEN-450.2` | 450 | Characterize contributions from rank-drop colours, nearly null segments, and outer-pattern matching; even finitely many punctures do not bound derivatives of relative time shifts from bounded centres alone. | `packet_450/OPEN.md` | OPEN |
| `OPEN-450.3` | 450 | Determine what survives without strong $`C^2`$ convergence over a full cycle or under long-time phase accumulation, controlling concentrations in $`R_r X, R_r T, R_r`$ and boundary flux. | `packet_450/OPEN.md` | OPEN |
| `OPEN-450.4` | 450 | Determine whether joint shape and relative-clock variation closes the necessary finite-core balances; single-cycle stationarity yields neither dynamical stability nor nonlinear continuation. | `packet_450/OPEN.md` | OPEN |
| `OPEN-451.1` | 451 | Determine whether every regular reference pair with embedded instantaneous slices possesses a nondegenerate phase-shifted intersection robust to independent two-wave deformations (beyond the open class and nondegenerate Jacobian case). | `packet_451/OPEN.md` | OPEN |
| `OPEN-451.2` | 451 | Where no such crossing exists, determine whether an embedded rank-two sheet attaining all relative phases near a puncture and satisfying wave-profile stationarity exists (including multi-sheeted covers and nontrivial phase stabilizers). | `packet_451/OPEN.md` | OPEN |
| `OPEN-451.3` | 451 | Determine what replaces wave-profile stationarity upon loss of timelikeness, weak convergence with concentrations, or excised colour sets of positive capacity (small area does not eliminate capacity). | `packet_451/OPEN.md` | OPEN |
| `OPEN-451.4` | 451 | Even for solutions of the limiting sheet equations, resolve sufficiency of higher-order balances, continuation into the full root action, stability, and lifespan bounds beyond a finite number of turns. | `packet_451/OPEN.md` | OPEN |
| `OPEN-452.1` | 452 | Resolve swept surfaces whose critical-value set $`\Sigma`$ forms a curve with sheet cancellation and no disjoint phase pair violating $`\mathrm{lk} = h`$, especially under zero closed-loop winding and unbounded real phase lift. | `packet_452/OPEN.md` | OPEN |
| `OPEN-452.2` | 452 | Extend the global swept-surface exclusion to smooth non-analytic pairs with exact overlap patches splitting at infinite-order contact where simple points are non-dense and germ coincidence is not closed. | `packet_452/OPEN.md` | OPEN |
| `OPEN-452.3` | 452 | Determine how total Hopf degree distributes among multiple components of a single regular colour under exact returns (pair-linking tests require an individual pair index $`h`$). | `packet_452/OPEN.md` | OPEN |
| `OPEN-452.4` | 452 | Identify sufficient conditions for a full returning solution outside the excluded classes, and determine the smallest positive phase shift changing linking (and whether compensating contacts occur) in the finite-$`N`$ framed family. | `packet_452/OPEN.md` | OPEN |
| `OPEN-453.1` | 453 | Determine the absolute energy minimum under pure spatial disk rotation subject to $`z_{-1} = z_1 = 0, \mathrm{Im}\,z_0 = 0`$ without restricting to $`k`$-fold repeating modulations. | `packet_453/OPEN.md` | OPEN |
| `OPEN-453.2` | 453 | Determine whether finite-thickness radial-axis selection persists for non-equivariant disks, free ring axes, and cross-sectional deformations, and sharpen the sufficient radius threshold $`R \ge 4a`$. | `packet_453/OPEN.md` | OPEN |
| `OPEN-453.3` | 453 | Determine the nonlinear time evolution of both pure-radial expansion/contraction tubes and alternating-$`\beta`$ zero-size-rate tubes, tracking inter-section transfer, radiation, regularity, and possible return or stabilization. | `packet_453/OPEN.md` | OPEN |
| `OPEN-453.4` | 453 | Determine dynamical bounds controlling gradients of the canonical-momentum direction when enforcing a uniform positive smooth lifespan (single-slice energy alone does not bound those gradients). | `packet_453/OPEN.md` | OPEN |

---
