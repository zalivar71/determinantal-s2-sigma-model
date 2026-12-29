# Study CVI

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. Local notation, section and equation numbers belong to this study. Verify the action and the exterior in each argument. The common starting point is [A–C](../base/CORE.md). References to original tables and computations describe the source edition. A missing line is marked below.

## 1. Model Setup, Provenance, and Epistemological Framework

### 1.1 Unmodified Pure-Root Action and Exact Conserved Currents

We study smooth classical maps $`N : \mathcal{M} \to S^2 \subset \mathbb{R}^3`$ ($`\lvert N\rvert = 1`$) on flat Minkowski spacetime $`(\mathbb{R}^{1,3}, \eta)`$ — on open three-dimensional space $`\mathbb{R}^{1,3}`$ with quiet vacuum $`e_3`$ outside compact support in §§2–4 and §6 (ring), on an open transverse plane with $`z`$-periodicity or $`z`$-independence in §5, on a periodic spatial line/cell explicitly declared in §§6 (line) and 7, on continuous three-dimensional momentum space over a uniform equatorial rotor in §8, and on open $`\mathbb{R}^{1,3}`$ over a uniform equatorial rotor $`\phi = at`$ in §9 — using signature $`(-, +, +, +)`$ and the unmodified, potential-free determinantal root action at $`\alpha = 0`$:

```math
\mathcal{L}_0(N, \partial N) = 1 - \sqrt{D}, \qquad D = -\det(g_{\mu\nu}) > 0, \qquad g_{\mu\nu} = \eta_{\mu\nu} + \partial_\mu N \cdot \partial_\nu N.
```

In any local orthonormal frame of $`T_{N(t,x)} S^2`$, writing $`V = N_t`$, spatial gradient matrix $`G = (N_x, N_y, N_z)`$, spatial pullback $`H = I_2 + G G^\top`$, spacetime pullback $`M = H - V V^\top = I_2 + \partial_\mu N \otimes \partial^\mu N`$, $`d = \sqrt{\det M} = \sqrt{D} > 0`$, and $`\Lambda = d M^{-1}`$ ($`\det\Lambda = 1`$), the canonical momentum, total Hamiltonian density, vacuum-subtracted energy density $`e`$, momentum/energy flux $`p`$, spatial stress $`T_{ij}`$, topological area-form vector $`B`$, and internal $`SO(3)`$ Noether current $`\mathbf{J}^\mu`$ are

```math
\Pi = \Lambda V, \qquad h = 1 + e = d + V^\top\Pi = \sqrt{\det H + \Pi^\top H \Pi}, \qquad p_i = -\Pi\cdot N_i, \qquad T_{ij} = N_i^\top \Lambda N_j + (1 - d)\delta_{ij},
```

```math
B_i = \tfrac{1}{2}\epsilon_{ijk}\,N\cdot(N_j\times N_k), \qquad \mathbf{J}^\mu = -\sqrt{D}\,g^{\mu\nu}\,N\times \partial_\nu N, \qquad \partial_\mu T^{\mu\nu} = 0, \qquad \partial_\mu \mathbf{J}^\mu = 0.
```

**Normalization and symbol-disambiguation notice across §§2–9:** Because Packages `438–445` span open compact releases (§§2–4, 9), straight transverse beams (§5), periodic lines and compact rings (§6), periodic rotor cells (§7), and continuous-momentum collision shells (§8), every local symbol reused across sections ($`a, b, c, d, e, f, g, h, j, k, l, m, n, p, q, r, s, t, u, v, w, x, y, z, A, B, C, D, E, F, G, H, I, J, K, L, M, N, P, Q, R, S, T, U, V, W, X, Y, Z`$) is defined locally at the opening of each section without cross-section collision.

### 1.2 Sealed Provenance, Curated Archive, and Two-Tier Verification Scope

This monograph is the series' tenth **eight-package** consolidation, uniting eight consecutive sealed preregistered primary packages:

- **Package 438** (`packet_438/`, sealed commit `64977fb7c2ef9640c02d140420dd3505ed8aea03`, preregistration `4911856b3d5b7045d81820470781435bffa17cb8`, stages `19f69e44c`, `15006eab8`, scientific parent `a5f2dc9f9f96727ae3e02f64cd87be5d828ac2a1`),
- **Package 439** (`packet_439/`, sealed commit `91ee90d4e2c5dfb38116146047df9b3ad5dc3abe`, preregistration `e37c6feff6aa9244bf231aef5e3c437ca9b2f52b`, stages `b0168a868`, `9d4c7eb8e`, `43f527125`, `ad5a20d0b`, scientific parent `64977fb7c2ef9640c02d140420dd3505ed8aea03`),
- **Package 440** (`packet_440/`, sealed commit `34fc4702130c65a5dd2fb8783b97e6cb7d887167`, preregistration `22a7951d9680636962dca8f07d5e1bf57ec3a7fd`, stages `6899b4d51`, `31ebc6f15`, scientific parent `91ee90d4e2c5dfb38116146047df9b3ad5dc3abe`),
- **Package 441** (`packet_441/`, sealed commit `ea20f358dd0c190cadfb8c2b473c827a1c994fbe`, preregistration `09696cb6d0376541047c9aaa38b2efdfca049bee`, stages `a202f3a1c`, `d63020952`, `439f4f52f`, scientific parent `34fc4702130c65a5dd2fb8783b97e6cb7d887167`),
- **Package 442** (`packet_442/`, sealed commit `63b90c4d30a5d90f162d3faf7f3b376b6e3b98da`, preregistration `7290382121f9e421e05f3593d473726332193600`, stages `02bceb609`, `5c15ab4b9`, scientific parent `ea20f358dd0c190cadfb8c2b473c827a1c994fbe`),
- **Package 443** (`packet_443/`, sealed commit `b74289b0ed22df781e281942959d6b3c59f04ae8`, preregistration `6c3a67fca8fbcc24ab0ba13dd7da024700eb0e77`, stages `633502416`, `b9a5a1793`, `4de024577`, scientific parent `63b90c4d30a5d90f162d3faf7f3b376b6e3b98da`),
- **Package 444** (`packet_444/`, sealed commit `55a89ffb2b047f1dcba042c847dead5c7b9c1322`, preregistration `e29642d1949cb353d331374ee7f1fe8cbba9b820`, stages `72b3401cf`, `ac628e8d5`, `cb0188eb1`, scientific parent `b74289b0ed22df781e281942959d6b3c59f04ae8`),
- **Package 445** (`packet_445/`, sealed commit `ff31fcd46decc719c56fa53f16a29e64f2a30c73`, preregistration `c136cd28c02fb4faa7cfc622a02abe408f41f04f`, stages `7ba63cce8`, `92d7a370e`, `693f31892`, scientific parent `55a89ffb2b047f1dcba042c847dead5c7b9c1322`).

The accompanying archive `PAPER_CVI_PRIMARY_INPUTS.zip` is a deterministic **curated primary-evidence subset** bundling **53 of 152** source `SHA256SUMS` entries (`45` clean verbatim pure-PDE `.md` derivations, open ledgers, exclusion records, and test summaries — including all `8` `packet_438..445/OPEN.md` and `8` `packet_438..445/REJECTED.md` files — plus all `8` clean verbatim primary numerical and exact-rational certificates `packet_438..445/raw/data.json`), together with all `8` clean verbatim package `SHA256SUMS` manifests and root `manifest.json` (`62` ZIP members total, fixed UTC timestamp `2026-12-18 00:00:00`, `extra_len=0`, zero macOS resource forks, zero staging placeholders). All `99` omitted entries — eight setup files whose headers carry an internal repository cross-link (`438/SOURCE.md`, `439/CORE.md`, `440/SCATTER.md`, `441/CONE.md`, `442/PREP.md`, `443/FRAME.md`, `444/SHELL.md`, `445/FRAME.md`), workflow-linked plans/freeze/readmes/reproduction/tables notes, `INPUTS.sha256`, `source table`, and `science/*` scripts — are itemized by exact SHA-256 and concise neutral reason in `manifest.json`. None of the bundled JSON files contains auxiliary comparison keys or arrays, and all pure-PDE setups and theorems from the eight omitted setup files are reproduced cleanly in Sections 2–9.

**Honest scope of independent recomputation vs. primary-archive audit (`verify_paper_cvi.py`):**

- **Recomputed independently from scratch in pure Python stdlib:**
  - *Package 438:* **100%** of `series` (all `4` exact rational order-`6` Taylor expansions in `fractions.Fraction`, PDE divergence residual identically `0` through degree `4`, and label flow ODE residual identically `0` through degree `4`), **100%** of `variation` (`3×3` exact rational variation Taylor coefficients), and coarse `n = 80` 2D Gauss–Legendre `integrals` across all `3` amplitudes (`0.25, 1, 2`).
  - *Package 439:* **100%** of the entire package — all `6` `cases` ($`n = 24, 40`$, $`m \in \{0.33, 1/3, 0.34\}`$), all `6` `scaled` rows ($`n = 24, 40`$, $`\kappa \in \{0, 0.25, 1\}`$), and both `costs` rows ($`n = 24, 40`$), including Gauss–Legendre quadratures for $`G, G', \text{full}, \text{short}, \text{loss}, U, V, \text{slab}, \text{total}, \text{share}`$.
  - *Package 440:* **100%** of `profile` ($`(n, m) = (96, 12), (144, 16)`$: `M, A, E, variation, peak`), **100%** of angular-delay `distance` and `B` across all `8` `cases`, and direct coarse-grid ($`n = 96, m = 12`$) 3D Gauss–Legendre `S, D, direct, slope` quadratures across all four separations $`d \in \{8, 16, 32, 64\}`$.
  - *Package 441:* **100%** of `coeff` across all four resolutions $`n \in \{80, 120, 160, 200\}`$ (`I, J, K, F, C`), independent pure-stdlib algebraic verification of the pointwise cone/rigid identities on `32` deterministic generic + `8` rigid-equality $`D > 0`$ jets, and **100%** of coarse `n = 80, m = 32` `cases` (all `16` rows including barycentric radial differentiation, 32-point azimuthal DFT, raw vs. endpoint-corrected `fixed` area derivatives, and boundary integral `edge`).
  - *Package 442:* **100%** of `seq` (both `52`-step cyclic Singer-set preparations, exhaustive `52×52` pair and triple counts, exact `52`-point DFT cross-spectrum difference `fft`, and exact sums/charges/quartets) and **100%** of coarse `n = 8, m = 96` characteristic-patch `cases` across all `3` peak speeds (`0.4, 0.8, 0.96`: both vector Picard transport and angular Stokes-holonomy solver).
  - *Package 443:* **100%** of closed-form analytic identities across all `96` `cases` (`w, p, mu, direct, seq, total, rate, mean, translation, harmonic`), PLUS independent pure-stdlib 3D Fourier-grid complex-step Euler-projection recomputation at `n = 9` across all `5` geometries (`line, cross, node, above, skew`) in both `graph` and `lab` frames at $`a = 0.6, \sigma = +1`$.
  - *Package 444:* **100%** of the entire package in exact `fractions.Fraction` arithmetic — regenerating all `64` `conversion` rows, all `64` `elastic` rows, all `6` `special` rows (`line, node, rest, pure, moving threshold, above threshold`), exact rational vertices, exact prime-`1000003` modular ranks (`23, 22, 23`), and exact frequency-square drop `67128813/70756000`.
  - *Package 445:* **100%** of `modes` (all `24` rows, $`n = 48, 80`$) and **100%** of `beams` (all `6` rows, $`n = 128, 192`$) via pure-stdlib Gauss–Legendre quadrature, PLUS exact pure-stdlib `4×4` metric verification of the null plane wave and deterministic `surface` and `trace` jets.
- **Audited directly against archived `raw/data.json`:** the finer `n = 128, 176` 2D quadratures of Package `438`; the finite-difference `first, curvature, half` and finer `n = 144, m = 16` 3D quadratures of Package `440`; the numpy-PCG64 `points` summary and finer `n = 120, 160, 200` 2D grids of Package `441`; the finer `n = 12, m = 144` characteristic patches of Package `442`; the remaining `86` `n = 9, 11` 3D FFT rows of Package `443`; and the numpy-PCG64 `80`-direction maxima in `surface` and `trace` of Package `445`.

> [Line omitted in this extract.]

---

<a id="p438"></a>
## 2. Package 438: Forced Relative Counterflow, Short Triple Energy Crossing, and Matched-Budget Turning Selection

### 2.1 Tier I — Exact Continuum Theorems (Package 438 `SOURCE.md`, `BACK.md`, `TWIN.md`, `REJECTED.md`)

On open $`\mathbb{R}^3`$ with quiet $`N = e_3`$ outside a compact set, consider smooth Cauchy data satisfying the exact pointwise null-aligned velocity condition $`V = N_t = -Z = -N_z`$ everywhere at $`t = 0`$ (implying pointwise $`p_z = Z^\top \Lambda_0 Z \ge 0`$, without asserting any spectral absence of counter-propagating linear modes). In a local orthonormal frame of $`T_N S^2`$, write $`L = (N_x, N_y)`$, $`C = I_2 + L L^\top`$, $`d_0 = \sqrt{\det C}`$, $`\Lambda_0 = d_0 C^{-1}`$, $`d = \sqrt{\det(C + Z Z^\top - V V^\top)} > 0`$, $`\Lambda = d(C + Z Z^\top - V V^\top)^{-1}`$, $`\Pi = \Lambda V`$, $`h = d + V^\top\Pi`$, $`e = h - 1`$, $`p_i = -N_i^\top \Pi`$. Define the non-negative longitudinal energy-minus-momentum decomposition and transverse second moment (about the transverse energy centre with $`P_\perp = 0`$):

```math
b = e - p_z = (d_0 - 1) + \delta, \qquad \delta = h + \Pi\cdot Z - d_0 \ge 0, \qquad B = \int b = E - P_z,
```

```math
I = \int \lvert r\rvert^2 e\,d^3x, \qquad K = \int \left(\frac{2 + \lvert L\rvert^2}{d_0} - 2\right) d^3x \ge 0, \qquad \mathcal{R} = \sum_{i \in \{x,y\}} D_i(\Lambda_0 N_i), \qquad H = h C^{-1}\big\rvert_{t=0}, \qquad Y = D_t(V + Z)\big\rvert_{t=0},
```

where $`r = (x, y)`$ and $`D_i`$ denotes the spherical covariant derivative.

**Theorem 2.1 (Forced Second Derivative of Relative Counterflow and Transverse Contraction Bound).**
1. *(Exact initial acceleration of $`\delta`$.)* As established in Paper CV (Package `437`), $`\delta = 0`$ holds if and only if $`V + Z = 0`$. On any local smooth $`D > 0`$ evolution launched from compact $`V = -Z`$ initial data, $`\delta(0) = 0`$, $`H Y = \mathcal{R}`$, and
   ```math
   \left.\frac{d^2}{dt^2}\int \delta\,d^3x\right\rvert_{t=0} = \int \mathcal{R}^\top H^{-1}\mathcal{R}\,d^3x = -\left.\frac{d^2}{dt^2}\int (d_0 - 1)\,d^3x\right\rvert_{t=0}.
   ```
   Here the initial growth of $`\int \delta`$ is an exact internal redistribution of conserved $`B = E - P_z`$ from transverse section energy $`\int(d_0 - 1)`$, valid at full tangent rank.
2. *(Compulsory contraction and positive lower floor.)* For $`P_\perp = 0`$, integrating the conservation laws twice yields $`I''(0) = -2K`$ (since $`-(2 + \lvert L\rvert^2)/d_0 + 2`$ equals the initial transverse stress trace) and $`\int (Lr)\cdot \mathcal{R}\,d^3x = K`$. By Cauchy–Schwarz with weight $`H`$ and the eigenvalue bound $`h(1 - d_0^{-2}) \le 2(h - 1)`$ (using $`h \ge d_0`$),
   ```math
   I''(0) = -2K, \qquad \left(\int \delta\right)''(0) \ge \frac{K^2}{\int (Lr)^\top H (Lr)\,d^3x} \ge \frac{K^2}{2I(0)}.
   ```
   For every **nontrivial compact** initial datum on $`\mathbb{R}^3`$, $`K > 0`$ is compulsory: $`K = 0`$ forces every transverse slice to be conformal, hence harmonic in stereographic coordinates and constant everywhere by compact support (Paper CV, Package `437`). Thus whenever $`\dot I(0) = 0`$, both transverse contraction ($`I''(0) < 0`$) and positive relative-counterflow acceleration ($`(\int\delta)''(0) > 0`$) are mandatory.

**Theorem 2.2 (Short-Range Triple Energy Crossing, Work-Velocity Labels, and Matched-Budget Selection).**
1. *(Triple crossing across a fixed detector plane.)* Fix a nonconstant compact transverse profile $`n(r)`$ at $`z = 0`$ (zero transverse degree so it extends smoothly to compact support in $`\mathbb{R}^3`$) and prescribe on a central strip $`N(0, r, z) = \exp_{n(r)}(-\frac{1}{2}\lambda z^2 Y(r))`$ with $`V = -Z`$ everywhere ($`Y = H^{-1}\mathcal{R}\rvert_{z=0}`$, $`B_0(r) = Y^\top \Lambda_0 Y`$, $`J_B = \int B_0\,d^2r > 0`$, distinct from angular momentum $`J`$). Across a fixed plane $`z = \ell > 0`$ (with small $`\ell`$ chosen after the data) on $`t = \tau\ell, 0 \le \tau \le 6`$, the full Euler–Lagrange evolution gives
   ```math
   p_z(t, r, \ell) = \ell^2 B_0(r)\,q_\lambda(\tau) + O(\ell^3), \qquad q_\lambda(\tau) = \lambda(1 - \tau)\bigl[\lambda + (1 - \lambda)\tau\bigr].
   ```
   At $`\lambda = 4/3`$, $`q_{4/3}(\tau) = \frac{4}{9}(1 - \tau)(4 - \tau)`$ has two simple roots near $`\tau = 1, 4`$, giving exact half-space work change $`E_>(\tau\ell) - E_>(0) = \ell^3 J_B Q(\tau) + O(\ell^4)`$ with $`Q(1) = 22/27`$, $`Q(4) = -32/27`$, $`Q(6) = 8/3`$.
2. *(Work-velocity labels vs. vanishing total share.)* Tracking work labels along the **single total-flux velocity** $`p/e`$ on $`e > 0`$ (noting Paper CV / Package `435`'s caveat that arbitrary hidden causal flux splittings do not yield unique label identity), trajectories launched from compact patches with $`e_0, B_0 > 0`$ at $`z(0) = \ell - \ell^3 (B_0/e_0) b`$ ($`0 < b < 22/27`$) satisfy $`r(t) = r(0) + O(\ell^2)`$ and $`z(\tau\ell) - \ell = \ell^3 (B_0(r(0))/e_0(r(0)))[Q(\tau) - b] + O(\ell^4)`$, crossing $`z = \ell`$ three times. As $`\ell \downarrow 0`$, the fraction of the first forward pass $`(22/27)J_B\ell^3 + O(\ell^4)`$ guaranteed to cross thrice tends to `1`, while its share of total energy $`E`$ vanishes as $`O(\ell^3)`$.
3. *(Three connected matched-budget preparations and linear-control sign flip.)* On the exact great-circle reduction $`N = (\cos\phi, \sin\phi, 0)`$ with axisymmetric phase $`\Phi_\lambda(\rho, z) = f(\rho) - \frac{1}{2}\lambda z^2 Y(\rho)`$ ($`Y = f''/(1 + f'^2) + f'/\rho`$, $`f(\rho) = \rho^2/2`$ on $`2 \le \rho \le 3`$), cutting off the central curvature term over $`\lvert z\rvert \le \eta`$ and applying four compactly supported compensators in $`1 < \lvert z\rvert < 2`$ (on $`(2, 3)`$, where normalized variational densities of $`B, K, I`$ are linearly independent rational functions $`1`$, $`x(x+4)/[(x+1)(x+2)]`$, $`x(3x+4)/(x+2)`$ with $`x = \rho^2`$) and on the slope $`2 < \lvert z\rvert < 3`$ (for $`P_z`$) constructs, by the inverse function theorem, three connected preparations ($`\lambda = 0, 1/2, 4/3`$) sharing identical $`E, P, J, Q, I, \dot I, \ddot I`$ and identical $`(N, \Pi)`$ on $`z = 0`$, yet exhibiting `0`, `1`, and `2` axial flux reversals on $`0 \le t \le 6\ell`$. On the annulus $`2 \le \rho \le 3`$ at $`\lambda = 4/3`$, the linear wave control $`\phi_{tt} = \Delta\phi`$ launched from the identical initial $`(\phi, \phi_t)`$ has effective ratio $`\lambda_{\mathrm{lin}} = \frac{\lambda}{2}(1 + (1 + \rho^2)^{-1}) \in [11/15, 4/5]`$, producing strictly negative flux at $`\tau = 6`$ while the full nonlinear equation yields strictly positive flux. $`\square`$

### 2.2 Tier II — Verified Numerical & Exact-Rational Certificates (Package 438 `raw/data.json`, Tables 1–3)

**100%** of `series` (order-`6` exact rational Taylor series in `fractions.Fraction`), **100%** of `variation` (`3×3` exact rational coefficients), and coarse `n = 80` 2D Gauss–Legendre `integrals` are recomputed independently from scratch in pure Python stdlib; `n = 128, 176` integrals are audited directly against `packet_438/raw/data.json`.

**Table 1 (Package 438 — Leading Axial Flux Coefficient $`p_z/\ell^2`$ at $`\rho_0 = 12/5`$ Across Nonlinear and Linear Controls (`series`)).**
*Exact rational Taylor expansion through degree `6` verifies zero PDE divergence residual through degree `4` in all four models. At $`\lambda = 4/3, \tau = 6`$, the full nonlinear flux coefficient is strictly positive (`+2.252548676`) whereas the linear control on identical initial phase and velocity is strictly negative (`-33.26805395`).*

| Model | $`\lambda`$ | Flux at $`\tau = 0`$ | Flux at $`\tau = 2`$ | Flux at $`\tau = 6`$ |
|---|---:|---:|---:|---:|
| `Nonlinear (lam=0)` | `0` | `0` | `0` | `0` |
| `Nonlinear (lam=1/2)` | `0.5` | `0.126705863` | `-0.3801175891` | `-4.434705206` |
| `Nonlinear (lam=4/3)` | `1.333333333` | `0.9010194704` | `-0.4505097352` | `2.252548676` |
| `Linear (lam=4/3)` | `1.333333333` | `2.342650623` | `-3.779637345` | `-33.26805395` |

**Table 2 (Package 438 — Exact Rational Work-Velocity Label Displacement at $`\lambda = 4/3, \rho_0 = 12/5`$ (`series`)).**
*Leading cubic normal offset $`z_3(\tau)`$ alternates signs $`-, +, -, +`$ at $`\tau = 0, 1, 4, 6`$, certifying three crossings of $`z = \ell`$, alongside fifth-order normal correction $`z_5(\tau)`$ and second-order radial drift.*

| $`\tau`$ | Cubic Offset $`z_3`$ | Fifth-Order Offset $`z_5`$ | Radial Drift $`r_2`$ |
|---:|---:|---:|---:|
| `0` | `-0.1583823288` | `0` | `0` |
| `1` | `0.09972220701` | `-0.001489364642` | `-0.7726445152` |
| `4` | `-0.5338071081` | `2.038516632` | `-1.766044606` |
| `6` | `0.6863234247` | `-26.93259367` | `-1.324533455` |

**Table 3 (Package 438 — Compact 3D Initial Balance, Contraction $`K`$, and Forced Counterflow Acceleration vs. Sharp Cauchy Floor (`integrals`)).**
*Across resolutions $`n \in \{80, 128, 176\}`$ and amplitudes `0.25, 1, 2` (coarse `80` vs. `128` differed by $`\sim 10^{-4}`$ on `gain` at amplitude `2`, retained transparently; refined `128` vs. `176` agrees to $`\le 1.307 \times 10^{-9}`$), forced counterflow acceleration `gain` exceeds both the sharp metric Cauchy floor $`K^2/M_H`$ (`3.319207482` at amplitude `2`) and the global-moment floor $`K^2/(2I)`$ (`1.713680519` at amplitude `2`). Audit maxima (`packet_438/raw/data.json`): `budget` $`\le 3.553 \times 10^{-15}`$, `trace` $`\le 4.275 \times 10^{-7}`$, `exchange` $`\le 1.978 \times 10^{-8}`$, `refinement` $`\le 1.307 \times 10^{-9}`$.*

| $`n`$ | Amp | $`E`$ | $`P_z`$ | $`I`$ | $`K`$ | Gain $`(\int\delta)''(0)`$ | Sharp Floor $`K^2/M_H`$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `80` | `0.25` | `0.3489906522` | `0.1632206682` | `0.1246580817` | `0.01335665896` | `11.71197765` | `0.000994822478` |
| `80` | `1` | `4.554893729` | `2.374624799` | `1.512896849` | `0.9355707749` | `77.56989433` | `0.4951333453` |
| `80` | `2` | `14.17651117` | `8.178066136` | `4.334658478` | `3.854405216` | `138.8242195` | `3.319207481` |
| `128` | `0.25` | `0.3489906522` | `0.1632206682` | `0.1246580817` | `0.01335665896` | `11.71197765` | `0.000994822478` |
| `128` | `1` | `4.554893729` | `2.374624799` | `1.512896849` | `0.9355707749` | `77.56989454` | `0.4951333453` |
| `128` | `2` | `14.17651117` | `8.178066136` | `4.334658478` | `3.854405217` | `138.8243196` | `3.319207482` |
| `176` | `0.25` | `0.3489906522` | `0.1632206682` | `0.1246580817` | `0.01335665896` | `11.71197765` | `0.000994822478` |
| `176` | `1` | `4.554893729` | `2.374624799` | `1.512896849` | `0.9355707749` | `77.56989454` | `0.4951333453` |
| `176` | `2` | `14.17651117` | `8.178066136` | `4.334658478` | `3.854405217` | `138.8243196` | `3.319207482` |

---

<a id="p439"></a>
## 3. Package 439: Macroscopic Three-Crossing Work Fractions, Fixed-Energy Scaling, and Fourth-Order Nonlinear Flux Bias

### 3.1 Tier I — Exact Continuum Theorems (Package 439 `CORE.md`, `SHARE.md`, `BIAS.md`, `SCALE.md`, `REJECTED.md`)

On open $`\mathbb{R}^3`$ with quiet $`N = e_3`$ outside compact support and initial null-aligned velocity $`N_t = -N_z`$ everywhere ($`p_z \ge 0`$ pointwise), choose transverse-longitude winding $`N = (\sin\theta\cos x, \sin\theta\sin x, \cos\theta)`$ with compact smooth initial polar profile $`\theta(0, x, y, z) = \varepsilon \chi(\rho) g(z)`$ ($`\rho^2 = x^2 + y^2`$, $`\theta_t = -\theta_z`$): at $`m = 1/3, L = 5.1`$, $`g(z) = e^{mz}`$ on $`\lvert z\rvert \le 5.05`$ (smoothly mollified linear ramp to `0` supported in $`\lvert z\rvert \le 7.15`$, total initial axial length $`\le 14.3`$) and $`\chi(\rho) = 1`$ on $`\rho \le 45`$, `0` on $`\rho \ge 47`$, $`\lvert\chi'\rvert \le 1/1.8`$. Because the induced metric $`g = \eta + dN^\top dN`$ has characteristic cone inside the Minkowski light cone, inside the causal interior $`\rho \le 40, \lvert z\rvert \le 0.35`$ over $`0 \le t \le 4.66`$ (since $`40 + 4.66 < 45`$ and $`0.35 + 4.66 < 5.05`$), the exact solution agrees with the $`x`$-independent reduced PDE ($`b(\theta) = \sqrt{1 + \sin^2\theta}`$, $`d = \sqrt{1 + \theta_z^2 - \theta_t^2}`$, $`p_\perp \equiv 0`$):

```math
(1 + \theta_z^2)\theta_{tt} - (1 - \theta_t^2)\theta_{zz} - 2\theta_t\theta_z\theta_{tz} + d^2 \frac{b'(\theta)}{b(\theta)} = 0, \qquad e = \frac{b(1 + \theta_z^2)}{d} - 1, \qquad p_z = -\frac{b\theta_t\theta_z}{d}.
```

**Theorem 3.1 (Macroscopic Nonvanishing Three-Crossing Fraction, Open Stability, Fixed-Energy Scaling, and Late Decay).**
1. *(Leading macroscopic three-crossing exchange.)* For $`0 < m < 1`$, $`\omega = \sqrt{1 - m^2}`$, $`\delta = \arcsin m`$, and $`F(t) = \cos(\omega t + \delta)/\omega`$, the interior solution expands uniformly on compact $`(t, z)`$ as $`\theta = \varepsilon e^{mz}F(t) + O(\varepsilon^3)`$, giving $`e = \varepsilon^2 e^{2mz} H(t) + O(\varepsilon^4)`$ ($`H = \frac{1}{2} + m^2 F^2`$) and $`p_z = -m\varepsilon^2 e^{2mz} F F' + O(\varepsilon^4)`$ with successive simple zeros of the leading flux at $`t_k = (k\pi/2 - \delta)/\omega`$ ($`k = 1, 2, 3`$, $`t_3 < 4.66`$ for $`m`$ near $`1/3`$, not throughout $`0<m<1`$). These are turning times, not the times at which individual labels cross the plane. Under the single work-velocity rule $`p/e`$ (with Paper CV / Package `435`'s splitting caveat), every label staying in the protected interior obeys $`z(t) = z_0 + \frac{1}{2m}\log(H(0)/H(t)) + O(\varepsilon^2)`$. At $`m = 1/3`$, the stage displacements are $`+\frac{3}{2}\log(11/9)`$, $`-\frac{3}{2}\log(45/44) - \frac{3}{2}\log(11/9) = -\frac{3}{2}\log(5/4)`$, and $`+\frac{3}{2}\log(5/4)`$ (inter-turn travel $`\approx 0.334715327 > 0.32`$), carrying every label in the initial disk $`\rho \le 40, -1/4 \le z_0 \le -1/20`$ across $`z = 0`$ three times. Letting $`g_0`$ denote the pre-mollification piecewise profile ($`e^{mz}`$ on $`[-L, L]`$ with linear ramps of length `2` to zero on both ends) and defining $`U = \int(g_0'^2 + g_0^2/2)\,dz = (m^2 + \frac{1}{2})\frac{e^{2mL} - e^{-2mL}}{2m} + \frac{5}{6}(e^{2mL} + e^{-2mL})`$ and $`V = \int g_0^2\,dz = \frac{e^{2mL} - e^{-2mL}}{2m} + \frac{2}{3}(e^{2mL} + e^{-2mL})`$ (which bound the mollified norms by Cauchy–Schwarz), this disk accounts for a guaranteed nonvanishing share of the **entire** compact energy $`E`$:
   ```math
   \liminf_{\varepsilon \to 0}\frac{E_{\mathrm{three}}}{E} \ge \left(\frac{40}{47}\right)^2 \frac{(\frac{1}{2} + m^2)(e^{-m/10} - e^{-m/2})}{2m\bigl(U + V/(2\cdot 1.8^2)\bigr)} > 0.001.
   ```
2. *(Open-neighbourhood stability vs. late-time dispersion.)* Both the three crossings and the share lower bound $`> 0.001`$ persist in an open smooth neighbourhood of normalized initial profiles (allowing small symmetry-breaking perturbations of both tangent components while preserving $`N_t = -N_z`$). However, the exchange is already driven by linear dispersion (constant longitude with the same initial $`\theta`$ produces pure forward travel without reversal), and for every fixed sufficiently small $`\varepsilon > 0`$, Paper XCVI (Package `365`) conformal-cylinder continuation proves $`\lvert\partial N\rvert = O(t^{-3})`$ and local energy density $`e = O(t^{-6})`$ on every fixed spatial ball as $`t \to \infty`$ — ruling out permanent trapping.
3. *(Fixed-total-energy scaling family.)* Rescaling space and time by $`l \ge 1`$ ($`\kappa = l^{-2}`$) gives rescaled action density $`[1 - \sqrt{-\det(\eta + \kappa\,dN^\top dN)}]/\kappa`$ smooth down to $`\kappa = 0`$ and total physical energy $`E_{\mathrm{phys}} = l[C_2\varepsilon^2 + O(\varepsilon^4)]`$. For any prescribed $`E_* > 0`$ and all sufficiently large $`l`$, solving $`\varepsilon^2 = E_*/(l C_2) + O(l^{-2})`$ yields a finite compact release of exact energy $`E_*`$ carrying more than $`E_*/1000`$ through $`z = 0`$ three times with inter-turn travel $`> 0.32 l`$ within $`4.66 l`$ (at the cost of enlarging preparation size and lowering density).

**Theorem 3.2 (Fourth-Order Nonlinear Flux Imbalance and Curvature-Determinant Decomposition).**
Expanding $`\theta = \varepsilon e^{mz}F(t) + \varepsilon^3 e^{3mz}G(t) + O(\varepsilon^5)`$ with zero-preparation data $`G(0) = G'(0) = 0`$ yields $`G'' + (1 - 9m^2)G = \kappa(1 + m^2)F + \frac{2}{3}F^3`$. At $`m = 1/3`$ (where $`1 - 9m^2 = 0`$), $`G = G_p - G_p(0) - t G_p'(0)`$ with $`G_p'(0) = \frac{13}{48} + \frac{5\kappa}{12}`$ ($`11/16`$ at $`\kappa = 1`$). Integrating the axial flux from the first to the third actual simple flux zero $`[t_1^\varepsilon, t_3^\varepsilon]`$ at $`z = 0`$ (where the $`O(\varepsilon^2)`$ linear term integrates to zero between the leading zeros and endpoint shifts contribute only $`O(\varepsilon^6)`$) yields
```math
\frac{1}{\kappa}\int_{t_1^\varepsilon}^{t_3^\varepsilon} p_{z,\mathrm{phys}}(t, 0)\,dt_{\mathrm{scaled}} = 2m\varepsilon^4\int_{t_1}^{t_3} F G'\,dt + O(\varepsilon^6) = \left(\frac{13}{32} + \frac{5\kappa}{8}\right)\varepsilon^4 + O(\varepsilon^6) > 0,
```
reducing at $`\kappa = 1`$ to the exact forward bias $`\frac{33}{32}\varepsilon^4 + O(\varepsilon^6)`$ (the coefficient varies continuously and remains positive near $`m = 1/3`$). Consequently, each fixed interior slab $`[z_1, z_2]`$ loses net energy $`\frac{33}{32}\varepsilon^4(e^{4mz_1} - e^{4mz_2}) + O(\varepsilon^6) < 0`$ over the exchange cycle. While the target-sphere curvature term $`\frac{13}{32}`$ survives at $`\kappa \to 0`$, the whole-disk integrated physical bias scales as $`O(l\varepsilon^4) = O(1/l)`$ at fixed $`E_*`$. $`\square`$

### 3.2 Tier II — Verified Numerical Certificates (Package 439 `raw/data.json`, Tables 4–7)

**100%** of Package `439` (`6` `cases`, `2` `costs`, `6` `scaled`) is recomputed independently from scratch in pure Python stdlib.

**Table 4 (Package 439 — Leading Flux-Reversal Times $`t_1, t_2, t_3`$ and Work-Velocity Stage Displacements Across $`m \in \{0.33, 1/3, 0.34\}`$ (`cases`)).**
*For all three tabulated profiles, the last leading zero satisfies $`t_3 < 4.66`$ inside the causal cone, and inter-turn displacements exceed `0.32` for these profiles and in a sufficiently small neighbourhood of $`m=1/3`$. Audit maxima (`packet_439/raw/data.json`): `events` `0` (exact), `flow` $`\le 2.221 \times 10^{-16}`$, `travel` $`\le 4.441 \times 10^{-16}`$.*

| $`n`$ | $`m`$ | $`t_1`$ | $`t_2`$ | $`t_3`$ | Forward | Back | Again |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `24` | `0.33` | `1.307751788` | `2.971764559` | `4.635777331` | `0.298554473` | `-0.3313138748` | `0.3313138748` |
| `24` | `0.3333333333` | `1.305629627` | `2.971710729` | `4.637791831` | `0.3010060432` | `-0.334715327` | `0.334715327` |
| `24` | `0.34` | `1.301410386` | `2.971714343` | `4.642018301` | `0.3058666229` | `-0.3415267747` | `0.3415267747` |
| `40` | `0.33` | `1.307751788` | `2.971764559` | `4.635777331` | `0.298554473` | `-0.3313138748` | `0.3313138748` |
| `40` | `0.3333333333` | `1.305629627` | `2.971710729` | `4.637791831` | `0.3010060432` | `-0.334715327` | `0.334715327` |
| `40` | `0.34` | `1.301410386` | `2.971714343` | `4.642018301` | `0.3058666229` | `-0.3415267747` | `0.3415267747` |

**Table 5 (Package 439 — Order-$`\varepsilon^2`$ Flux Passages and Order-$`\varepsilon^4`$ Nonlinear Bias Across Three Independent Formulas (`cases`)).**
*At $`m = 1/3`$, the direct flux integral (`full`), reduced integral $`2m\int FG'`$ (`short`), and slab energy-density drop (`loss`) agree to exact `33/32 = 1.03125`. Audit maxima (`packet_439/raw/data.json`): `source` $`\le 5.552 \times 10^{-16}`$, `flux form` $`\le 8.105 \times 10^{-15}`$, `energy difference` $`\le 5.108 \times 10^{-15}`$, `closed form` $`\le 9.993 \times 10^{-15}`$, `G` $`\le 2.177 \times 10^{-14}`$, `Gprime` $`\le 6.662 \times 10^{-15}`$, `refinement` $`\le 4.652 \times 10^{-14}`$.*

| $`n`$ | $`m`$ | First ($`O(\varepsilon^2)`$) | Back ($`O(\varepsilon^2)`$) | Second ($`O(\varepsilon^2)`$) | Full ($`O(\varepsilon^4)`$) | Short ($`O(\varepsilon^4)`$) | Loss ($`O(\varepsilon^4)`$) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `24` | `0.33` | `0.165` | `-0.1851644035` | `0.1851644035` | `1.094653677` | `1.094653677` | `1.094653677` |
| `24` | `0.3333333333` | `0.1666666667` | `-0.1875` | `0.1875` | `1.03125` | `1.03125` | `1.03125` |
| `24` | `0.34` | `0.17` | `-0.1922207146` | `0.1922207146` | `0.8869959599` | `0.8869959599` | `0.8869959599` |
| `40` | `0.33` | `0.165` | `-0.1851644035` | `0.1851644035` | `1.094653677` | `1.094653677` | `1.094653677` |
| `40` | `0.3333333333` | `0.1666666667` | `-0.1875` | `0.1875` | `1.03125` | `1.03125` | `1.03125` |
| `40` | `0.34` | `0.17` | `-0.1922207146` | `0.1922207146` | `0.8869959599` | `0.8869959599` | `0.8869959599` |

**Table 6 (Package 439 — Compact Total Budget Majorant and Guaranteed Three-Crossing Work Share at $`m = 1/3, L = 5.1`$ (`costs`)).**
*The explicit majorant bounds the limiting three-crossing share of total compact work $`E`$ from below by `0.001283634605` (`> 0.001`, nearest displayed value `0.001283634606`). Audit maxima (`packet_439/raw/data.json`): `price U` $`\le 7.106 \times 10^{-14}`$, `price V` $`\le 1.137 \times 10^{-13}`$, `price slab` $`\le 1.137 \times 10^{-13}`$, `price total` $`\le 5.821 \times 10^{-10}`$, `price share` $`\le 1.952 \times 10^{-18}`$, `cost refinement` $`\le 9.896 \times 10^{-10}`$.*

| $`n`$ | $`U`$ | $`V`$ | Total Majorant | Inner Slab | Guaranteed Share |
|---:|---:|---:|---:|---:|---:|
| `24` | `52.43439398` | `64.89440571` | `433381.9486` | `556.3040668` | `0.001283634606` |
| `40` | `52.43439398` | `64.89440571` | `433381.9486` | `556.3040668` | `0.001283634606` |

**Table 7 (Package 439 — Fixed-Energy Scale-Family Decomposition $`\frac{13}{32} + \frac{5\kappa}{8}`$ at $`m = 1/3`$ Across $`\kappa \in \{0, 0.25, 1\}`$ (`scaled`)).**
*Separates pure $`S^2`$ target-curvature bias (`0.40625` at $`\kappa = 0`$) from the determinantal contribution (`+0.625` at $`\kappa = 1`$). Audit maxima (`packet_439/raw/data.json`): `scaled source` $`\le 5.552 \times 10^{-16}`$, `scaled coefficient` $`\le 9.993 \times 10^{-15}`$, `scaled refinement` $`\le 1.910 \times 10^{-14}`$.*

| $`n`$ | Scale $`\kappa`$ | Full | Short | Loss |
|---:|---:|---:|---:|---:|
| `24` | `0` | `0.40625` | `0.40625` | `0.40625` |
| `24` | `0.25` | `0.5625` | `0.5625` | `0.5625` |
| `24` | `1` | `1.03125` | `1.03125` | `1.03125` |
| `40` | `0` | `0.40625` | `0.40625` | `0.40625` |
| `40` | `0.25` | `0.5625` | `0.5625` | `0.5625` |
| `40` | `1` | `1.03125` | `1.03125` | `1.03125` |

---

<a id="p440"></a>
## 4. Package 440: Relative Two-Channel Scattering Impulse, 4× Separation-Error Amplification, Small Overlap, and Angular Delay Memory

### 4.1 Tier I — Exact Continuum Theorems (Package 440 `SCATTER.md`, `IMPULSE.md`, `TESTPOINT.md`, `REJECTED.md`)

On open $`\mathbb{R}^3`$ with quiet vacuum $`n = e_3`$ and geodesic normal coordinates $`N = \exp_n y`$, launch two initially static smooth compact radial bumps polarized along mutually orthogonal tangent axes:

```math
y(0, x) = \varepsilon\bigl(a(\lvert x - c_1\rvert),\, a(\lvert x - c_2\rvert)\bigr), \qquad y_t(0, x) = 0, \qquad c_1 = -\tfrac{1}{2} d e_z, \qquad c_2 = +\tfrac{1}{2} d e_z, \qquad d > 6R,
```

where $`a`$ is supported in the ball of radius $`R`$. Varying $`d`$ at fixed midpoint leaves total energy $`2\int(\sqrt{1 + \varepsilon^2\lvert\nabla a\rvert^2} - 1)\,dx`$ invariant and maintains $`P = J = K_0 = Q = 0`$. Define quadratic channel observables $`e_j = \frac{1}{2}(y_{j,t}^2 + \lvert\nabla y_j\rvert^2)`$, $`E_j = \int e_j`$, $`P_j = -\int y_{j,t}\nabla y_j`$, $`X_j = E_j^{-1}\int x e_j`$, $`Z = (X_2 - X_1)_z`$, and normalized overlap $`B(t) = (E_1 E_2)^{-1/2}\int\sqrt{e_1 e_2}\,dx \in [0, 1]`$.

**Theorem 4.1 (Global Conformal Control and Exact Fourth-Order Attractive Scattering Impulse).**
1. *(Global channel tracking.)* By Paper XCVI (Package `365`) conformal-cylinder continuation with weight $`\Omega = 2/(\langle t - r_0\rangle\langle t + r_0\rangle)`$ ($`r_0 = \lvert x\rvert`$) and Minkowski boost generators $`\Lambda_i = x_i\partial_t + t\partial_i`$, for fixed $`d > 6R`$ and sufficiently small $`\varepsilon > 0`$, the free solution satisfies $`\lvert y\rvert + \lvert\partial y\rvert + \lvert \Lambda_i y\rvert \lesssim_d \varepsilon\Omega`$ and $`\lvert(\partial_t^2 - \Delta)y\rvert \lesssim_d \varepsilon^3\Omega^3`$ (differentiable once in $`d`$), implying uniformly for all $`t \ge 0`$:
   ```math
   E_j(t) = \varepsilon^2 E_* + O_d(\varepsilon^4), \qquad P_j(t) = P_j^\infty + O_d\left(\frac{\varepsilon^4}{1 + t}\right), \qquad X_j(t) = c_j + t\frac{P_j^\infty}{E_j^\infty} + O_d(\varepsilon^2),
   ```
   where $`E_* = \frac{1}{2}\int\lvert\nabla a\rvert^2\,dx = 4\pi M`$ ($`M = \int F'^2\,du > 0`$, $`F(u) = \frac{1}{2}u a(\lvert u\rvert)`$). Both $`E_j^\infty`$ and $`P_j^\infty`$ are read directly on the outgoing radiation field $`\mathcal{R}(\omega, b) = \lim_{r_0\to\infty} r_0 y(r_0 + b, r_0\omega)`$ independently of how total energy is partitioned inside the overlap region.
2. *(Exact quartic interaction convolution and attractive sign.)* On the linear pair $`w = (f, g)`$ with $`Q_{ij} = \eta^{-1}(dw_i, dw_j)`$, the mixed quartic Lagrangian $`L_{12} = \frac{1}{6}(f^2 Q_{22} + g^2 Q_{11} - 2fg Q_{12}) + \frac{1}{2}Q_{12}^2 - \frac{1}{4}Q_{11}Q_{22}`$ yields $`(P_2^\infty)_z = \varepsilon^4\mathcal{I}'(d) + O_d(\varepsilon^6)`$ (while single bumps and linear superpositions give zero impulse), where $`\mathcal{I}(d) = \int_{t\ge 0} L_{12}\,dx\,dt = \mathcal{I}_S + \mathcal{I}_D`$ reduces on $`\lvert u\rvert, \lvert v\rvert \le R, l \ge d`$ ($`r = (l + u - v)/2, s = (l - u + v)/2, t = (l - u - v)/2`$) to
   ```math
   \mathcal{I}_D(d) = \frac{8\pi M^2}{5d^2} + O(d^{-4}), \qquad \mathcal{I}_S(d) = \frac{4\pi A^2}{3d^4} + O(d^{-6}), \qquad A = \int F^2\,du,
   ```
   differentiable twice in $`d`$ for $`2R/d \le 1/2`$. Thus $`\mathcal{I}'(d) < 0`$ and $`\mathcal{I}''(d) > 0`$ for all sufficiently large $`d`$: the waves attract during passage, with impulse weakening as $`d^{-3}`$.

**Theorem 4.2 (4× Common-Clock Error Amplification, Small Overlap Ceiling, and Angular Delay Recovery).**
1. *(4× separation-error gain at common crossing clock.)* With relative asymptotic velocity $`V = 2(P_2^\infty)_z/E_2^\infty = -\frac{8M}{5d^3}\varepsilon^2 + O(d^{-5}\varepsilon^2) + O_d(\varepsilon^4) < 0`$, the centre separation $`Z(t, d) = d + t V + O_d(\varepsilon^2)`$ crosses zero within $`O_d(1)`$ of $`t_c = -d/V`$ with nonzero passing speed $`\dot Z \approx V < 0`$ and diverges thereafter. Measuring a perturbed release at the **same clock** $`t_c`$ amplifies any small initial separation error by
   ```math
   \left.\partial_d Z(t, d)\right\rvert_{t = t_c} = 1 - \frac{d\,\mathcal{I}''(d)}{\mathcal{I}'(d)} + O_d(\varepsilon^2) = 4 + O(d^{-2}) + O_d(\varepsilon^2),
   ```
   in the iterated limit $`\varepsilon \downarrow 0`$ first, then $`d \to \infty`$ at fixed profile.
2. *(Overlap ceiling and angular delay memory.)* Even if each release re-selects its own optimal time, normalized channel overlap obeys $`\sup_{t\ge 0} B(t) \le \frac{R}{d}(1 + \frac{2R}{d - 4R}) + O_d(\varepsilon^2)`$, while the ray-wise mean outgoing delay difference $`\bar b_2(\omega) - \bar b_1(\omega) = -\omega\cdot(c_2 - c_1) + O_d(\varepsilon^2)`$ recovers the initial vector separation via $`-\frac{3}{4\pi}\int_{S^2}\omega(\bar b_2 - \bar b_1)\,d\omega`$ to $`O_d(\varepsilon^2)`$, cancelling arbitrary ray-dependent clock shifts and global translations identically. $`\square`$

### 4.2 Tier II — Verified Numerical Certificates (Package 440 `raw/data.json`, Tables 8–10)

**100%** of `profile` ($`n = 96, 144`$), **100%** of `distance` and `B` across all `8` `cases`, and coarse-grid ($`n = 96, m = 12`$) 3D quadratures `S, D, direct, slope` across all four separations are recomputed independently from scratch in pure Python stdlib; finite-difference `first, curvature, half` and finer `n = 144, m = 16` 3D quadratures are audited directly against `packet_440/raw/data.json`.

**Table 8 (Package 440 — Free Radial Single-Channel Reference Integrals (`profile`)).**
*Verifies $`E_* = 4\pi M`$ and total variation $`\int\lvert F'\rvert = 4\,\mathrm{peak}`$ across both quadratures. Audit maxima (`packet_440/raw/data.json`): `free energy` $`\le 1.017 \times 10^{-15}`$, `variation` $`\le 1.593 \times 10^{-14}`$, `profile grid` $`\le 1.953 \times 10^{-14}`$.*

| $`n`$ | $`m`$ | $`E_*`$ | $`M`$ | $`A`$ | Variation | Peak $`F`$ |
|---:|---:|---:|---:|---:|---:|---:|
| `96` | `12` | `4.367782288` | `0.3475770708` | `0.02825431211` | `0.7179486923` | `0.1794871731` |
| `144` | `16` | `4.367782288` | `0.3475770708` | `0.02825431211` | `0.7179486923` | `0.1794871731` |

**Table 9 (Package 440 — Fourth-Order Action Convolutions and Separation Derivatives Across $`d = 8..64`$ (`cases`)).**
*Confirms exact reduction of the spherical integral (`direct` vs. `S`), agreement between physical translation derivative (`slope`) and $`d`$-derivative (`first`), and step-halving convergence of second derivative (`curvature` vs. `half`). Audit maxima (`packet_440/raw/data.json`): `sphere integral` $`\le 6.341 \times 10^{-14}`$, `translation` $`\le 1.207 \times 10^{-11}`$, `step` $`\le 4.087 \times 10^{-10}`$, `grid` $`\le 3.047 \times 10^{-10}`$.*

| $`n`$ | $`d`$ | $`\mathcal{I}_S`$ | Direct $`\mathcal{I}_S`$ | $`\mathcal{I}_D`$ | Slope | First $`\mathcal{I}'`$ | Curvature $`\mathcal{I}''`$ | Half-Step $`\mathcal{I}''`$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `96` | `8` | `8.244973065e-07` | `8.244973065e-07` | `0.00950639188` | `-0.002381548239` | `-0.002381548239` | `0.0008954705724` | `0.0008954705721` |
| `96` | `16` | `5.114928119e-08` | `5.114928119e-08` | `0.002373214774` | `-0.0002968048421` | `-0.0002968048421` | `5.568762613e-05` | `5.568762611e-05` |
| `96` | `32` | `3.190970708e-09` | `3.190970708e-09` | `0.0005930936915` | `-3.707312379e-05` | `-3.707312379e-05` | `3.476176699e-06` | `3.476176699e-06` |
| `96` | `64` | `1.993445229e-10` | `1.993445229e-10` | `0.0001482603201` | `-4.633283903e-06` | `-4.633283903e-06` | `2.17194101e-07` | `2.171941009e-07` |
| `144` | `8` | `8.244973065e-07` | `8.244973065e-07` | `0.00950639188` | `-0.00238154824` | `-0.002381548239` | `0.0008954705725` | `0.0008954705723` |
| `144` | `16` | `5.114928119e-08` | `5.114928119e-08` | `0.002373214774` | `-0.0002968048421` | `-0.0002968048421` | `5.568762614e-05` | `5.568762612e-05` |
| `144` | `32` | `3.190970708e-09` | `3.190970708e-09` | `0.0005930936915` | `-3.707312379e-05` | `-3.707312379e-05` | `3.476176699e-06` | `3.476176699e-06` |
| `144` | `64` | `1.993445229e-10` | `1.993445229e-10` | `0.0001482603201` | `-4.633283903e-06` | `-4.633283903e-06` | `2.17194101e-07` | `2.17194101e-07` |

**Table 10 (Package 440 — Normalized Large-$`d`$ Asymptotics, Error Gain $`\partial_d Z\rvert_{t_c} \to 4`$, Delay Recovery, and Asymptotic Linear Overlap $`B`$ (`cases`)).**
*At $`d = 16`$ (`R = 1`), sensitivity reaches `4.001979388` while the exact asymptotic/crossing-time linear overlap $`B = (\int\lvert F'\rvert)^2/(2dM)`$ stays `0.04634316819` (strictly below the Theorem 4.2 ceiling $`(R/d)(1 + 2R/(d - 4R)) = 7/96`$); at $`d = 64`$, sensitivity reaches `4.000123186`, $`B = 0.01158579205 < 31/1920`$, and all normalized asymptotics agree with `1` (or `4`) to $`\le 1.523 \times 10^{-4}`$. Audit maxima (`packet_440/raw/data.json`): `overlap` $`\le 3.190 \times 10^{-14}`$, `clock` $`\le 6.662 \times 10^{-16}`$, `normalization` $`\le 4.087 \times 10^{-10}`$, `large d` $`\le 1.523 \times 10^{-4}`$.*

| $`n`$ | $`d`$ | Norm $`\mathcal{I}_S`$ | Norm $`\mathcal{I}_D`$ | Norm Force | Norm Second | Gain | Clock Distance | Overlap $`B`$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `96` | `8` | `1.009929605` | `1.001898195` | `1.003985071` | `1.006671846` | `4.008028332` | `8` | `0.09268633638` |
| `96` | `16` | `1.002446906` | `1.000471947` | `1.000987931` | `1.001648378` | `4.001979387` | `16` | `0.04634316819` |
| `96` | `32` | `1.000609553` | `1.000117826` | `1.000246471` | `1.000410898` | `4.00049316` | `32` | `0.02317158409` |
| `96` | `64` | `1.000152253` | `1.000029447` | `1.000061586` | `1.00010265` | `4.000123185` | `64` | `0.01158579205` |
| `144` | `8` | `1.009929605` | `1.001898195` | `1.003985071` | `1.006671847` | `4.008028333` | `8` | `0.09268633638` |
| `144` | `16` | `1.002446906` | `1.000471947` | `1.000987931` | `1.001648378` | `4.001979388` | `16` | `0.04634316819` |
| `144` | `32` | `1.000609553` | `1.000117826` | `1.000246471` | `1.000410898` | `4.00049316` | `32` | `0.02317158409` |
| `144` | `64` | `1.000152253` | `1.000029447` | `1.000061586` | `1.00010265` | `4.000123186` | `64` | `0.01158579205` |

---

<a id="p441"></a>
## 5. Package 441: Causal Energy-Minus-Area Drift Cone, Rigid Transport Floor, and Strong Degree-3 Opposite Relative Motion

### 5.1 Tier I — Exact Continuum Theorems (Package 441 `CONE.md`, `PLACE.md`, `PAIR.md`, `REJECTED.md`)

Using the colour-area two-form $`F_{\mu\nu} = N\cdot(\partial_\mu N\times\partial_\nu N)`$, $`B = (F_{yz}, F_{zx}, F_{xy})`$, $`E_i = F_{ti}`$, define for any constant unit spatial vector $`l`$ the oriented section area density $`m = l\cdot B`$ and flux $`j = l\times E`$ obeying $`\partial_t m + \nabla\cdot j = 0`$.

**Theorem 5.1 (Pointwise Causal Energy-Minus-Area Cone, Rigid Beam Equality, and Sharp Drift Bound).**
1. *(Pointwise causal cone.)* For every smooth $`D > 0`$ state, every unit spatial $`n`$, and every subluminal constant velocity $`\lvert v\rvert < 1`$:
   ```math
   e - p\cdot n \ge \lvert B + n\times E\rvert, \qquad e - m \ge \lvert p - j\rvert, \qquad e - v\cdot p \ge \sqrt{1 - \lvert v\rvert^2}\,\lvert B\rvert, \qquad e \ge \sqrt{\lvert p\rvert^2 + \lvert B\rvert^2}.
   ```
   The first bound follows from the exact identity $`(c + u)^2 - (c + s)D = (u - s)^2 + (c + s)[A, w]^2 \ge 0`$ (with $`A = N_n, w = A + T, C = H - A A^\top`$) and singular-value inequality $`(1 + a^2)(1 + b^2) = (1 + ab)^2 + (a - b)^2`$. Along a regular fibre ($`l = B/\lvert B\rvert, j = \lvert B\rvert U`$), this controls work leakage through any colour-following wall ($`\nu \perp B`$): $`\lvert(p - eU)\cdot\nu\rvert \le (1 + \lvert U\cdot\nu\rvert)(e - \lvert B\rvert)`$.
2. *(Straight-beam minimum work, rigid co-motion, and sharp drift bound.)* On a straight beam along $`l = e_z`$ (open transverse plane, $`z`$-periodic or $`z`$-independent, transverse degree $`k > 0`$, geometric area $`Q = \int m = 4\pi k`$, $`W = \int e`$, $`P = \int p`$, integrals per unit axial length, finite first moments and decaying boundary fluxes), $`W \ge \sqrt{\lvert P\rvert^2 + Q^2}`$ holds. Equality forces rigid translation at $`v=P/W`$ with $`N_t=-dN(v)`$, $`v_z=0`$, $`N_z=0`$, $`B=m e_z`$, $`m\ge0`$, and equal singular values on the transverse plane after contracting the direction of motion by $`\sqrt{1-\lvert v\rvert^2}`$. In particular $`e=\gamma m, p=ve, j=vm`$ with $`\gamma=(1-\lvert v\rvert^2)^{-1/2}`$, so the normalized distributions agree. Conversely, these pointwise identities imply equality upon integration. For any constant transverse $`v`$, the boosted residual current $`(d_v, s_v) = (\gamma(e - v\cdot p) - m,\ \gamma(p - \mathsf{T}v) - j)`$ is conserved and causal ($`d_v \ge \lvert s_v\rvert`$). At positive laboratory excess $`\Delta = W - Q > 0`$, $`\lVert e/W - m/Q\rVert_1 \le 2\Delta/Q`$ and energy/area centres $`X_e = W^{-1}\int x_\perp e`$, $`X_m = Q^{-1}\int x_\perp m`$ ($`V = P_\perp/W`$) satisfy
   ```math
   \dot X_e = V, \qquad \lvert\dot X_m - \dot X_e\rvert \le (1 + \lvert V\rvert)\frac{\Delta}{Q},
   ```
   where the coefficient `1` at $`P = 0`$ cannot be reduced uniformly across all straight beams. In contrast, for a closed compact 3D tube, $`\int m = 0`$ for fixed $`l`$, and tracking variable $`l = B/\lvert B\rvert`$ introduces the curvature-stretching source $`\partial_t\lvert B\rvert + \nabla\cdot(\lvert B\rvert U) = -\lvert B\rvert U\cdot(l\cdot\nabla)l`$.

**Theorem 5.2 (Strong Degree-$`k \ge 3`$ Matched-Slice Pair With Opposite Relative Motion on a Common Short Clock).**
On the static degree-$`k \ge 3`$ conformal beam $`f_0(r) = 2\arctan(r^k)`$ ($`e = k^2`$ at $`r = 1`$), perturbing $`f = f_0 + \delta h_1(r)`$ inside a compact annulus $`0 < r_- < r < r_+ < \infty`$ and prescribing time-reversed canonical momenta $`(\Pi_f, \Pi_\theta) = \sigma((q - c\eta)\cos\phi + \lambda q\cos 2\phi,\ q\sin\phi)`$ ($`\sigma = \pm 1`$, $`q = (a - b)/\sqrt{1 + b^2}`$, $`c`$ tuned to set $`P_x = 0`$) creates two smooth Cauchy data sets sharing identical $`N`$, identical pointwise energy density $`e`$, identical $`W`$, and $`P = J_z = Q_{\mathrm{int}} = 0`$. With $`A_0 = 1 + b_0^2`$, $`w = h_1' - k\cos f_0\,h_1/r`$, $`I = \int r w^2/A_0\,dr`$, $`J = \int r w^2/A_0^{3/2}\,dr`$, $`K = \int r^2 w^2/A_0\,dr`$, $`C = \pi K/(2Q)`$, $`F = 2\pi J/Q`$, local hyperbolic evolution (Paper XCVI, Package `365`) on a short interval $`\lvert t\rvert < t_0`$ gives
```math
Z_\sigma(t) = (X_e - X_m)_x = \delta^2\bigl[C\lambda - \sigma F t + O(t^2 + \lvert\delta\rvert)\bigr].
```
At $`\lambda = 0`$, $`Q\lvert\dot Z\rvert/\Delta \to J/I`$ (approaching `1` on outer low-gradient annuli, proving sharpness of the coefficient `1` in Theorem 5.1). For any sufficiently short **common** clock $`\tau > 0`$ and small $`\delta \neq 0`$, a single choice $`\lambda(\tau, \delta) = \tau(F/C + O(\tau + \lvert\delta\rvert))`$ drives $`\sigma = +1`$ to exact passing coincidence $`Z_+(\tau) = 0`$ ($`\dot Z_+(\tau) = -\delta^2(F + O(\tau + \lvert\delta\rvert)) < 0`$) while nearly doubling separation for $`\sigma = -1`$ ($`Z_-(\tau) = \delta^2\tau(2F + O(\tau + \lvert\delta\rvert))`$). $`\square`$

### 5.2 Tier II — Verified Numerical Certificates (Package 441 `raw/data.json`, Tables 11–12)

**100%** of `coeff` ($`n = 80..200`$), independent pure-stdlib checks of the pointwise identities on `32` generic + `8` rigid-equality jets, and **100%** of coarse `n = 80, m = 32` `cases` (including raw, endpoint-corrected `fixed`, and `edge`) are recomputed independently from scratch in pure Python stdlib; `points` (`256` PCG64 jets) and `n = 120, 160, 200` 2D grids are audited directly against `packet_441/raw/data.json`.

**Table 11 (Package 441 — Degree-3 Annulus Coefficients and Raw vs. Endpoint-Corrected Area-Derivative Residuals Across $`n = 80..200`$ (`coeff`, `cases`, `points`)).**
*Pointwise audit across `256` $`D > 0`$ jets (`minD = 0.003457970725`) confirms `det` $`\le 9.483 \times 10^{-15}`$, `square` $`\le 2.754 \times 10^{-14}`$, `cone` $`\le 3.684 \times 10^{-16}`$, and `rigid` $`\le 3.257 \times 10^{-16}`$. Transparent diagnostic record: the initial `raw` barycentric derivative at $`n = 80`$ failed (`0.003116907631 > 10^{-4}`) due to nonzero endpoint interpolation of $`T`$; factoring exact vanishing $`T = (1 - u^2)Y`$ (`fixed`) cuts errors to $`\le 7.596 \times 10^{-12}`$ on all four grids, and the explicit boundary integral explains `raw - fixed` to $`\le 1.391 \times 10^{-12}`$. Audit maxima (`packet_441/raw/data.json`): `det` $`\le 9.483 \times 10^{-15}`$, `square` $`\le 2.754 \times 10^{-14}`$, `cone` $`\le 3.684 \times 10^{-16}`$, `rigid` $`\le 3.257 \times 10^{-16}`$, `limits` $`\le 1.388 \times 10^{-17}`$, `raw n>=120` $`\le 2.110 \times 10^{-5}`$, `raw grid` $`\le 1.176 \times 10^{-6}`$.*

| $`n`$ | $`I`$ | $`J`$ | $`K`$ | $`F`$ | $`C`$ | Max `raw` Err | Max `fixed` Err | Max `edge` Rem |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `80` | `1.361093386` | `0.5111625689` | `1.467105984` | `0.08519376149` | `0.06112941598` | `0.003116907631` | `7.068096108e-13` | `1.390663626e-12` |
| `120` | `1.361093386` | `0.5111625689` | `1.467105984` | `0.08519376149` | `0.06112941598` | `2.109165882e-05` | `7.225844922e-12` | `9.187623163e-13` |
| `160` | `1.361093386` | `0.5111625689` | `1.467105984` | `0.08519376149` | `0.06112941598` | `1.162179401e-06` | `7.595882257e-12` | `6.2653829e-13` |
| `200` | `1.361093386` | `0.5111625689` | `1.467105984` | `0.08519376149` | `0.06112941598` | `1.310515706e-08` | `3.171338192e-12` | `7.426904289e-13` |

**Table 12 (Package 441 — Finest-Grid ($`n = 200, m = 80`$) Strong Degree-3 Pair Excess Budgets $`\Delta/\delta^2`$, Offset $`Z(0)/\delta^2`$, and Relative Velocity $`\dot Z(0)/\delta^2`$ (`cases`)).**
*Across all `16` sign/amplitude/harmonic combinations, $`\sigma = \pm 1`$ preserves $`\Delta, Z(0), \text{min } D, \text{min } m`$ exactly while reversing $`\dot Z(0)/\delta^2`$ identically (`reversal` `0` exact), reaching fraction $`Q\lvert\dot Z(0)\rvert/\Delta \approx 0.375553`$ of the drift ceiling at $`\lambda = 0`$. Audit maxima (`packet_441/raw/data.json`): `grid` $`\le 1.309 \times 10^{-10}`$, `zeros` $`\le 5.460 \times 10^{-17}`$, `symmetric` $`\le 1.342 \times 10^{-12}`$, `fraction` $`\le 1.111 \times 10^{-16}`$, `fixed` $`\le 7.596 \times 10^{-12}`$, `edge` $`\le 1.391 \times 10^{-12}`$, `reversal` `0` (exact), `even relative` $`\le 1.144 \times 10^{-5}`$.*

| $`\delta`$ | $`\lambda`$ | $`\sigma`$ | $`\Delta/\delta^2`$ | $`Z(0)/\delta^2`$ | $`\dot Z(0)/\delta^2`$ | `fixed` $`\dot Z(0)/\delta^2`$ | Bound Share | Min $`D`$ | Min $`m`$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.002` | `0` | `-1` | `8.566378301` | `1.357310485e-14` | `0.08551021658` | `0.08551021658` | `0.3763152998` | `22.96080921` | `3.791743858` |
| `0.002` | `0` | `1` | `8.566378301` | `1.357310485e-14` | `-0.08551021658` | `-0.08551021658` | `0.3763152998` | `22.96080921` | `3.791743858` |
| `0.002` | `0.2` | `-1` | `8.651688521` | `0.01219710531` | `0.08550762204` | `0.08550762204` | `0.3725933266` | `22.96080921` | `3.791743858` |
| `0.002` | `0.2` | `1` | `8.651688521` | `0.01219710531` | `-0.08550762204` | `-0.08550762204` | `0.3725933266` | `22.96080921` | `3.791743858` |
| `-0.002` | `0` | `-1` | `8.537955764` | `3.41540225e-14` | `0.08488505997` | `0.08488505997` | `0.3748076774` | `22.96080921` | `3.791743858` |
| `-0.002` | `0` | `1` | `8.537955764` | `3.41540225e-14` | `-0.08488505997` | `-0.08488505997` | `0.3748076774` | `22.96080921` | `3.791743858` |
| `-0.002` | `0.2` | `-1` | `8.623684895` | `0.01225444161` | `0.08488769256` | `0.08488769256` | `0.371093176` | `22.96080921` | `3.791743858` |
| `-0.002` | `0.2` | `1` | `8.623684895` | `0.01225444161` | `-0.08488769256` | `-0.08488769256` | `0.371093176` | `22.96080921` | `3.791743858` |
| `0.001` | `0` | `-1` | `8.559148669` | `3.48830334e-13` | `0.08535101337` | `0.08535101337` | `0.3759319441` | `22.96080921` | `3.791743858` |
| `0.001` | `0` | `1` | `8.559148669` | `3.48830334e-13` | `-0.08535101337` | `-0.08535101337` | `0.3759319441` | `22.96080921` | `3.791743858` |
| `0.001` | `0.2` | `-1` | `8.644563875` | `0.01221152161` | `0.08534971132` | `0.08534971133` | `0.3722117575` | `22.96080921` | `3.791743858` |
| `0.001` | `0.2` | `1` | `8.644563875` | `0.01221152161` | `-0.08534971132` | `-0.08534971133` | `0.3722117575` | `22.96080921` | `3.791743858` |
| `-0.001` | `0` | `-1` | `8.544937794` | `2.417181589e-14` | `0.08503844796` | `0.08503844796` | `0.3751781508` | `22.96080921` | `3.791743858` |
| `-0.001` | `0` | `1` | `8.544937794` | `2.417181589e-14` | `-0.08503844796` | `-0.08503844796` | `0.3751781508` | `22.96080921` | `3.791743858` |
| `-0.001` | `0.2` | `-1` | `8.630562456` | `0.01224018991` | `0.08503975952` | `0.08503975952` | `0.3714617004` | `22.96080921` | `3.791743858` |
| `-0.001` | `0.2` | `1` | `8.630562456` | `0.01224018991` | `-0.08503975952` | `-0.08503975952` | `0.3714617004` | `22.96080921` | `3.791743858` |

---

<a id="p442"></a>
## 6. Package 442: Matched Triple Statistics, Fourth-Order Directional Memory, and 3D Ring Width Splitting

### 6.1 Tier I — Exact Continuum Theorems (Package 442 `PREP.md`, `RESPONSE.md`, `RING.md`, `REJECTED.md`)

On a periodic line embedded in three dimensions (explicitly declared periodicity in Theorem 6.1; compact free 3D ring in Theorem 6.2), start from constant $`N(0) = e_3`$ with an even smooth pulse $`b`$ supported in $`[-r, r]`$ ($`0 < r < 1/4`$, $`0 < b < 1`$, $`A = \int b \le 1/3`$). Setting $`b_*(s) = \sum_{i\in\mathbb{Z}} b(s - i)`$, $`c(s) = \sqrt{1 - b_*^2(s)}`$, $`x_0(s) = \int_0^s c(a)\,da`$, $`\ell = x_0(1)`$, define two `52`-cell periodic preparations by alternating orthogonal tangent axes with signs from the cyclic Singer difference sets $`S_1 = \{0, 1, 3, 9\}`$ and $`S_2 = \{0, 1, 4, 6\} \pmod{13}`$:

```math
d_i = \sigma_i\bigl(\cos(i\pi/2),\, \sin(i\pi/2)\bigr), \qquad N_t(0, x_0(s)) = \sum_{i\in\mathbb{Z}} b(s - i)\,d_i, \qquad \sigma_i = \begin{cases} +1 & i \bmod 13 \in S, \\ -1 & \text{otherwise.} \end{cases}
```

**Theorem 6.1 (Matched Triple Statistics & Spectra vs. Fourth-Order Spherical-Holonomy Stress Splitting).**
1. *(Exact mechanical, spectral, and triple-statistics matching.)* Both $`S_1`$ and $`S_2`$ have sum `-5` and constant autocorrelation `+1` on all `12` nonzero shifts mod `13`, while shifting by `26` inverts every $`d_i`$. Therefore the two `52`-cell preparations have identical pointwise initial $`T^{\mu\nu}`$, zero total momentum and internal charge, identical `1`-, `2`-, and `3`-point shift-averaged distributions across all spatial displacements, and identical full cross-spectral matrices at every spatial frequency — differing only from fourth order onward, captured by the frame- and orientation-independent quartet invariant $`C_4 = \frac{1}{13}\sum_{i=0}^{12} \sigma_i\sigma_{i+1}\sigma_{i+2}\sigma_{i+3} = -3/13`$ vs. `+5/13` (measurable as $`[d_i, d_{i+1}][d_{i+2}, d_{i+3}]`$).
2. *(Exact longitudinal identity vs. transverse stress splitting.)* In the energy coordinate $`ds = h\,dx - p_x\,dt`$ (Paper CV, Package `431`), $`X(t, s) = \frac{1}{2}(x_0(s - t) + x_0(s + t))`$ and longitudinal mechanics $`(h, p_x, T_{xx})`$ are **identical** for both preparations at all times, with zero energy flux across cell walls $`s = i + 1/2`$, while $`n(t, s) = N(t, X(t, s))`$ solves the smooth spherical wave map $`n_{tt} - n_{ss} \parallel n`$. Writing $`L = n_t + n_s, R = n_t - n_s`$, the mean transverse stress $`\mathcal{P} = \frac{1}{52\ell}\int_0^{52}(X_s - X_s^2 - \frac{b_*^2(u) + b_*^2(v)}{4} + \frac{1}{2}L\cdot R)\,ds`$ agrees identically throughout $`0 \le 2t \le 3 - 2r`$ (and for all times if motion is confined to a single great circle). On the first four-pulse window $`2t = 3 + \xi`$ ($`\lvert\xi\rvert < 2r`$), the parallel-transport angle satisfies the exact Stokes holonomy identity $`\phi(u, v) = \phi_0 - \frac{1}{4}\int_{u \le a \le b' \le v} b_*(a)b_*(b')\sin\phi(a, b')\,da\,db' \pmod{2\pi}`$, forcing a strictly negative finite-amplitude stress difference ($`C_b(\xi) = \int b(y)b(y + \xi)\,dy`$):
   ```math
   \left\lvert \mathcal{P}_2 - \mathcal{P}_1 + \frac{A^2 C_b(\xi)}{13\ell}\right\rvert \le \eta_A\,\frac{A^2 C_b(\xi)}{13\ell}, \qquad \eta_A = \frac{8}{3}A^2(1 + 2A^2) \le \frac{88}{243} < 1 \quad \bigl(A \le \tfrac{1}{3}\bigr).
   ```

**Theorem 6.2 (Free Compact Three-Dimensional Ring Width Splitting).**
Wrapping the periodic line around a free compact 3D ring of radius $`2\pi R = 52 m \ell`$ ($`m \in \mathbb{Z}_+`$, $`H = R^{1/2}`$, $`h_0 = H^{1/2}`$) via $`N_t(0, \rho, \varphi, z) = \chi(\rho, z) N_t^{\mathrm{line}}(0, R\varphi)`$ (with no boundary walls during evolution) preserves identical pointwise initial $`T^{\mu\nu}`$, total work $`W`$, $`P = J = Q = 0`$, angular cross-spectra, and azimuthally averaged 3D Cartesian cross-spectra. Local hyperbolic comparison against 1D reference solutions on balls of fixed radius (Paper XCVI, Package `365`) proves uniformly on $`[0, T]`$ ($`T > 3/2`$, $`V_R = 2\pi R(2H)^2`$) that $`V_R^{-1}\int_{\mathbb{R}^3}(T_{zz,2} - T_{zz,1})\,d^3x = \mathcal{P}_2 - \mathcal{P}_1 + O_T((H + 1)/R + (h_0 + T)/H)`$. Integrating $`\ddot Z = 2W^{-1}\int T_{zz}\,d^3x`$ for the global axial second moment $`Z = W^{-1}\int z^2 e\,d^3x`$ yields
```math
\lim_{m\to\infty}(Z_2 - Z_1)(3/2) = \frac{2\ell}{1 - \ell}\int_{3/2 - r}^{3/2}\left(\frac{3}{2} - t\right)(\mathcal{P}_2 - \mathcal{P}_1)(t)\,dt < 0,
```
establishing a definite width-squared difference at sufficiently large finite $`m`$ (while its relative share of $`H^2`$ vanishes as $`m \to \infty`$). $`\square`$

### 6.2 Tier II — Verified Numerical Certificates (Package 442 `raw/data.json`, Tables 13–14)

**100%** of `seq` (`52×52` pair/triple enumeration and `52`-point DFT cross-spectrum) and **100%** of coarse `n = 8, m = 96` characteristic-patch `cases` (all `3` amplitudes) are recomputed independently from scratch in pure Python stdlib; `n = 12, m = 144` patches are audited directly against `packet_442/raw/data.json`.

**Table 13 (Package 442 — Characteristic-Patch Profile Integrals and Vector vs. Holonomy Consistency Across Peak Speeds `0.4, 0.8, 0.96` (`cases`, `seq`)).**
*Both `52`-step sequences match all `16` pair and `64` triple counts identically (`pair = triple = 0`), have exact `sum = -5`, `charge = (0, 0, 0)`, and quartets `-3` vs. `+5`, and match full cross-spectral matrices to `fourier` $`\le 3.473 \times 10^{-18}`$. Audit maxima (`packet_442/raw/data.json`): `fourier` $`\le 3.473 \times 10^{-18}`$, `vectors` $`\le 4.441 \times 10^{-16}`$, `angle` $`\le 3.331 \times 10^{-16}`$.*

| $`n`$ | $`m`$ | Peak Speed | $`A`$ | $`B = C_b(0)`$ | Cell $`\ell`$ | Vector Err | Angle Err | Rel $`g`$ Err |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `8` | `96` | `0.4` | `0.0965520258` | `0.03146818601` | `0.9837378978` | `4.440892099e-16` | `2.220446049e-16` | `0.002327528762` |
| `8` | `96` | `0.8` | `0.1931040516` | `0.1258727441` | `0.9257328657` | `4.440892099e-16` | `3.330669074e-16` | `0.0092722691` |
| `8` | `96` | `0.96` | `0.2317248619` | `0.1812567514` | `0.8769306421` | `4.440892099e-16` | `2.220446049e-16` | `0.01331876615` |
| `12` | `144` | `0.4` | `0.0965520258` | `0.03146818601` | `0.9837378978` | `4.440892099e-16` | `2.220446049e-16` | `0.002327528762` |
| `12` | `144` | `0.8` | `0.1931040516` | `0.1258727441` | `0.9257328657` | `4.440892099e-16` | `2.220446049e-16` | `0.0092722691` |
| `12` | `144` | `0.96` | `0.2317248619` | `0.1812567514` | `0.8769306421` | `4.440892099e-16` | `3.330669074e-16` | `0.01331876615` |

**Table 14 (Package 442 — Mean Transverse Stress $`\mathcal{P}_1, \mathcal{P}_2`$ at $`t = 3/2`$, Direct vs. Quartet Difference, and Leading Formula (`cases`)).**
*At every amplitude up to peak speed `0.96`, direct vector transport (`direct`) and single-quartet projection (`quartet`) agree to $`< 8 \times 10^{-15}`$ relative error and remain well inside the analytical error envelope $`\eta_A`$. Audit maxima (`packet_442/raw/data.json`): `leading` `0` (exact), `coefficient bound fraction` $`\le 9.192 \times 10^{-2}`$, `pressure bound fraction` $`\le 2.887 \times 10^{-2}`$, `sphere` $`\le 7.994 \times 10^{-15}`$, `quartet` $`\le 5.219 \times 10^{-15}`$, `grid` $`\le 1.908 \times 10^{-13}`$.*

| $`n`$ | Peak Speed | $`\mathcal{P}_1`$ | $`\mathcal{P}_2`$ | Direct $`\Delta\mathcal{P}`$ | Quartet $`\Delta\mathcal{P}`$ | Leading $`-A^2 B/(13\ell)`$ |
|---:|---:|---:|---:|---:|---:|---:|
| `8` | `0.4` | `-0.0005240941724` | `-0.0005470497951` | `-2.295562279e-05` | `-2.295562279e-05` | `-2.293885491e-05` |
| `8` | `0.8` | `-0.01202466074` | `-0.01241580782` | `-0.0003911470838` | `-0.0003911470838` | `-0.0003900187061` |
| `8` | `0.96` | `-0.03652272285` | `-0.03738000743` | `-0.0008572845786` | `-0.0008572845786` | `-0.0008537502782` |
| `12` | `0.4` | `-0.0005240941724` | `-0.0005470497951` | `-2.295562279e-05` | `-2.295562279e-05` | `-2.293885491e-05` |
| `12` | `0.8` | `-0.01202466074` | `-0.01241580782` | `-0.0003911470838` | `-0.0003911470838` | `-0.0003900187061` |
| `12` | `0.96` | `-0.03652272285` | `-0.03738000743` | `-0.0008572845786` | `-0.0008572845786` | `-0.0008537502782` |

---

<a id="p443"></a>
## 7. Package 443: Four-Wave Resonant Exchange on a Rotor and Two Exact Cancellation Loci

### 7.1 Tier I — Exact Continuum Theorems (Package 443 `FRAME.md`, `VERTEX.md`, `BEAT.md`, `TIME.md`, `MEAN.md`, `REJECTED.md`)

On a spatially periodic cell (explicitly declared periodicity) over the uniform equatorial rotor $`N = (\cos f\cos\phi, \cos f\sin\phi, \sin f)`$ with background $`f = 0, \phi = at`$ ($`0 < a < 1, s = \sqrt{1 - a^2}, m = a/s, g = a/s^2`$), let $`W = \langle h - s - aq\rangle`$ be the conserved rotor-subtracted work per unit volume (Paper CV, Package `431`). Introducing graph coordinates $`\tau = (t - a\phi)/s, u = (\phi - at)/s`$ (invertible for $`1 + a u_\tau > 0`$) gives exact induced metric $`\tilde g = \eta + du^2 + df^2 - s^{-2}\sin^2 f(du + a\,d\tau)^2`$ and Taylor expansion ($`U = du, F = df`$):

```math
L_2 = -\tfrac{1}{2}(U^2 + F^2 + m^2 f^2), \qquad L_3 = -g f^2 \dot u, \qquad L_{22} = \tfrac{1}{2}(U\cdot F)^2 - \tfrac{1}{4}U^2 F^2 + \frac{f^2 U^2}{2 s^2} - m^2 f^2\bigl(\tfrac{1}{2}\dot u^2 + \tfrac{1}{4}U^2\bigr).
```

Phase waves have graph-frame dispersion $`w = \lvert k\rvert`$ and latitude waves $`w = \sqrt{\lvert p\rvert^2 + m^2}`$ (multiplied by $`s`$ in laboratory time). A nonzero phase wave cannot resonate with two latitude waves. The pure phase branch has no cubic interaction term. In the zero-mean-momentum sector the exact Noether constraint $`\langle L_{\dot u}\rangle = \langle q - ah\rangle/s = 0`$ fixes the mean phase drift $`\langle\dot u\rangle = g\langle f^2\rangle + O(\varepsilon^3)`$ (translating to the laboratory frame by adding $`a(I_u + I_f)`$ to the unshifted second-order laboratory mean velocity).

**Theorem 7.1 (Exact Marked Mixed Quartic Amplitude and Two Exact Cancellation Loci).**
For four incoming on-shell waves $`K_{1,2} = (w_{1,2}, k_{1,2})`$ (phase, $`K_{1,2}^2 = 0`$) and $`K_{3,4} = (w_{3,4}, k_{3,4})`$ (latitude, $`K_{3,4}^2 = -m^2`$) with $`\sum_{i=1}^4 K_i = 0`$, $`X = K_1\cdot K_3`$, $`Y = K_1\cdot K_4`$ ($`XY \neq 0`$ whenever $`w_1 w_2 \neq 0`$), eliminating the forced second-order response $`y_2 = D_0^{-1}\mathcal{E}L_3(y_1)`$ in $`\mathcal{A}_4 = \overline{L_4(y_1) + J\cdot D_0^{-1}J/2}`$ gives the exact combined mixed vertex $`M = M_{\mathrm{dir}} + M_{\mathrm{seq}}`$:
```math
M = 2(XY - m^2 w_1 w_2)\left(\frac{X + Y}{s^2 XY} - 1\right).
```
For two counter-propagating pairs $`K_{1,2} = (w, \pm k)`$ and $`K_{3,4} = (-w, \mp p)`$ with common frequency $`w = \lvert k\rvert = \sqrt{\lvert p\rvert^2 + m^2}`$ and transverse squared wavenumber $`b = \lvert p\rvert^2 - (k\cdot p)^2/w^2`$, this simplifies to
```math
M = 2 w^2 b\left(\frac{2}{a^2 + s^2 b} - 1\right),
```
which vanishes identically on **two exact cancellation loci** — collinear $`b = 0`$ (and indeed across all 1D mixed 4-wave encounters, even at unequal frequencies) and the oblique node $`s^2 b = 2 - a^2`$ — despite both direct and sequential pieces being individually nonzero on both loci, and changes sign across $`s^2 b = 2 - a^2`$.

**Theorem 7.2 (Slow-Time Work Exchange on a Fixed Periodic Cell and Analytic-Norm Justification).**
For perpendicular ($`p\ne0, p \perp k`$) or commensurate collinear ($`p \parallel k, 0 < \lvert p\rvert < \lvert k\rvert`$) counter-propagating standing pairs on a fixed periodic cell, no new 3-wave or 4-wave harmonics enter the resonant set at order $`\varepsilon^3`$, and the modulated amplitudes $`A_\pm, B_\pm(T)`$ ($`T = \varepsilon^2\tau`$) satisfy $`-2iw\,\partial_T C = \partial_{\bar C}\mathcal{A}_4`$ with $`I_f = 2w^2(\lvert B_+\rvert^2 + \lvert B_-\rvert^2)`$, $`I_u = 2w^2(\lvert A_+\rvert^2 + \lvert A_-\rvert^2)`$, $`Z = A_+ A_-\bar B_+\bar B_-`$:
```math
\partial_T I_f = -4w M\,\mathrm{Im}\,Z = -\partial_T I_u.
```
Using a normal-form cutoff at $`N_* = \kappa/\varepsilon`$ on the mean-subtracted state $`Y = (\lvert\nabla\rvert u, P_*\dot u, \Omega f, \dot f)`$ in shrinking analytic norms $`\lvert\cdot\rvert_{r(\tau)}`$ ($`r(\tau) = r_0 - L\varepsilon^2\tau \ge r_0/2`$), there exist $`T_0 > 0`$ and $`\varepsilon_0 > 0`$ (depending on $`a`$, cell periods, and initial amplitudes) such that for all $`0 \le t \le T_0/(s\varepsilon^2)`$, laboratory branch energies track the modulation ODE uniformly:
```math
W_j(t) = s\varepsilon^2 I_j(\varepsilon^2 s t) + O(\varepsilon^3), \qquad j \in \{u, f\}.
```
In particular, launching matched-budget opposite-phase pairs ($`A_\pm(0) = i, B_\pm(0) = e^{i\sigma\pi/4}, \sigma = \pm 1`$, identical pointwise initial $`h`$ and $`q`$, $`P = 0, Q_\perp = 0`$) transfers an $`O(1)`$ fraction of work in opposite directions with initial slow-time rates $`\partial_T I_f(0)=-4wM\sigma`$ and $`\partial_T I_u(0)=4wM\sigma`$ whenever $`M \neq 0`$, whereas on both cancellation loci ($`M = 0`$) the transfer remains $`O(\varepsilon^3)`$, and on pure-latitude initial data ($`A_\pm = 0`$) the forced phase branch stays $`O(\varepsilon^4)`$ in work despite a visible $`O(\varepsilon^2)`$ harmonic of amplitude $`g w/(2m^2)`$. $`\square`$

### 7.2 Tier II — Verified Numerical Certificates (Package 443 `raw/data.json`, Tables 15–16)

**100%** of closed-form identities across all `96` rows (`n = 9, 11`, both frames) AND `10` independent pure-stdlib 3D Fourier-grid complex-step Euler-projection runs at `n = 9` (all `5` geometries in both `graph` and `lab` frames at $`a = 0.6, \sigma = +1`$) are recomputed from scratch; the remaining `86` 3D FFT rows are audited directly against `packet_443/raw/data.json`.

**Table 15 (Package 443 — Graph-Frame Four-Wave Exchange Rates Across Five Geometries at Finest Grid $`n = 11`$ (`cases`)).**
*Demonstrates exact direct-vs.-sequential cancellation on `line` (`-16.23797632 + 16.23797632 = 0` at $`a = 0.6`$) and `node` (`-24.85922278 + 24.85922278 = 0`), sign reversal with phase $`\sigma = \pm 1`$ on `cross` (`-3.085215501` vs. `+3.085215501`) and `skew`, sign flip above the node (`+111.6360872` at $`a = 0.6`$, `+420.539085` at $`a = 0.8`$), and zero work rate on real phase ($`\sigma = 0`$) and pure-latitude starts ($`\sigma = 2`$). Audit maxima (`packet_443/raw/data.json`): `geometry` `0` (exact), `source` $`\le 3.614 \times 10^{-14}`$, `work sum` $`\le 2.729 \times 10^{-12}`$, `parts` $`\le 2.843 \times 10^{-14}`$, `rate` $`\le 2.274 \times 10^{-12}`$, `direct` $`\le 1.081 \times 10^{-12}`$, `sequential` $`\le 4.548 \times 10^{-13}`$, `zero` $`\le 4.548 \times 10^{-13}`$.*

| Kind | $`a`$ | $`\sigma`$ | $`w`$ | Direct | Sequential | Total $`\partial_T I_f`$ | $`\partial_T I_u`$ | Mean $`\dot u`$ | Forced Harm. |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `line` | `0.6` | `1` | `0.8660254038` | `-16.23797632` | `16.23797632` | `-2.131628207e-14` | `3.552713679e-15` | `3.75` | `0.7216878365` |
| `line` | `0.6` | `-1` | `0.8660254038` | `16.23797632` | `-16.23797632` | `1.065814104e-14` | `0` | `3.75` | `0.7216878365` |
| `cross` | `0.6` | `1` | `0.8660254038` | `-15.26369774` | `12.17848224` | `-3.085215501` | `3.085215501` | `3.75` | `0.7216878365` |
| `cross` | `0.6` | `-1` | `0.8660254038` | `15.26369774` | `-12.17848224` | `3.085215501` | `-3.085215501` | `3.75` | `0.7216878365` |
| `cross` | `0.6` | `0` | `0.8660254038` | `6.833168308e-16` | `-1.195804454e-15` | `-5.124876231e-16` | `1.366633662e-15` | `3.75` | `0.7216878365` |
| `cross` | `0.6` | `2` | `0.8660254038` | `6.833168308e-16` | `-6.833168308e-16` | `0` | `0` | `3.75` | `0.7216878365` |
| `node` | `0.6` | `1` | `1.767766953` | `-24.85922278` | `24.85922278` | `0` | `-7.105427358e-15` | `3.75` | `1.473139127` |
| `node` | `0.6` | `-1` | `1.767766953` | `24.85922278` | `-24.85922278` | `3.552713679e-15` | `2.131628207e-14` | `3.75` | `1.473139127` |
| `above` | `0.6` | `1` | `2.165063509` | `81.1898816` | `30.4462056` | `111.6360872` | `-111.6360872` | `3.75` | `1.804219591` |
| `above` | `0.6` | `-1` | `2.165063509` | `-81.1898816` | `-30.4462056` | `-111.6360872` | `111.6360872` | `3.75` | `1.804219591` |
| `skew` | `0.6` | `1` | `0.8660254038` | `-15.37195092` | `12.52643888` | `-2.845512041` | `2.845512041` | `3.75` | `0.7216878365` |
| `skew` | `0.6` | `-1` | `0.8660254038` | `15.37195092` | `-12.52643888` | `2.845512041` | `-2.845512041` | `3.75` | `0.7216878365` |
| `line` | `0.8` | `1` | `1.539600718` | `-162.1966188` | `162.1966188` | `-5.684341886e-14` | `-8.526512829e-14` | `8.888888889` | `0.9622504486` |
| `line` | `0.8` | `-1` | `1.539600718` | `162.1966188` | `-162.1966188` | `5.684341886e-14` | `8.526512829e-14` | `8.888888889` | `0.9622504486` |
| `cross` | `0.8` | `1` | `1.539600718` | `-144.8956462` | `121.6474641` | `-23.24818203` | `23.24818203` | `8.888888889` | `0.9622504486` |
| `cross` | `0.8` | `-1` | `1.539600718` | `144.8956462` | `-121.6474641` | `23.24818203` | `-23.24818203` | `8.888888889` | `0.9622504486` |
| `cross` | `0.8` | `0` | `1.539600718` | `1.093306929e-14` | `-1.229970295e-14` | `-1.366633662e-15` | `-1.503297028e-14` | `8.888888889` | `0.9622504486` |
| `cross` | `0.8` | `2` | `1.539600718` | `1.093306929e-14` | `-5.466534646e-15` | `5.466534646e-15` | `0` | `8.888888889` | `0.9622504486` |
| `node` | `0.8` | `1` | `2.357022604` | `-186.2338848` | `186.2338848` | `0` | `8.526512829e-14` | `8.888888889` | `1.473139127` |
| `node` | `0.8` | `-1` | `2.357022604` | `186.2338848` | `-186.2338848` | `4.547473509e-13` | `0` | `8.888888889` | `1.473139127` |
| `above` | `0.8` | `1` | `2.886751346` | `192.4500897` | `228.0889952` | `420.539085` | `-420.539085` | `8.888888889` | `1.804219591` |
| `above` | `0.8` | `-1` | `2.886751346` | `-192.4500897` | `-228.0889952` | `-420.539085` | `420.539085` | `8.888888889` | `1.804219591` |
| `skew` | `0.8` | `1` | `1.539600718` | `-146.8179765` | `125.123106` | `-21.6948705` | `21.6948705` | `8.888888889` | `0.9622504486` |
| `skew` | `0.8` | `-1` | `1.539600718` | `146.8179765` | `-125.123106` | `21.6948705` | `-21.6948705` | `8.888888889` | `0.9622504486` |

**Table 16 (Package 443 — Laboratory-Frame Cross-Check and Noether-Integral Mean-Velocity Translation at $`n = 11`$ (`cases`)).**
*Individual direct and sequential pieces depend on coordinates (even flipping sign on `above`), yet total exchange rates agree across both frames to $`\le 2.956 \times 10^{-12}`$, and translating the zero-mode integral $`\langle L_{\dot u}\rangle = \langle q - ah\rangle/s = 0`$ converts the unshifted lab mean `old` (`0.15` at $`a = 0.6`$, `cross`) to the exact graph-frame mean `3.75` (`8.888888889` at $`a = 0.8`$) without altering total exchange (`unchanged` $`\le 9.095 \times 10^{-13}`$). Audit maxima (`packet_443/raw/data.json`): `mean` $`\le 1.244 \times 10^{-14}`$, `translation` $`\le 7.106 \times 10^{-15}`$, `unchanged` $`\le 9.095 \times 10^{-13}`$, `harmonic` $`\le 3.331 \times 10^{-15}`$, `clocks` $`\le 2.956 \times 10^{-12}`$, `grid` $`\le 2.956 \times 10^{-12}`$.*

| Kind | $`a`$ | $`\sigma`$ | Direct | Sequential | Total $`\partial_T I_f`$ | Unshifted Mean | Translated Mean | Forced Harm. |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `line` | `0.6` | `1` | `-19.04389863` | `19.04389863` | `-3.552713679e-15` | `0.15` | `3.75` | `0.7216878365` |
| `line` | `0.6` | `-1` | `19.04389863` | `-19.04389863` | `7.105427358e-15` | `0.15` | `3.75` | `0.7216878365` |
| `cross` | `0.6` | `1` | `-18.06962005` | `14.98440455` | `-3.085215501` | `0.15` | `3.75` | `0.7216878365` |
| `cross` | `0.6` | `-1` | `18.06962005` | `-14.98440455` | `3.085215501` | `0.15` | `3.75` | `0.7216878365` |
| `cross` | `0.6` | `0` | `0` | `-3.416584154e-16` | `-3.416584154e-16` | `0.15` | `3.75` | `0.7216878365` |
| `cross` | `0.6` | `2` | `1.366633662e-15` | `0` | `1.366633662e-15` | `1.95` | `3.75` | `0.7216878365` |
| `node` | `0.6` | `1` | `-124.2961139` | `124.2961139` | `0` | `-11.25` | `3.75` | `1.473139127` |
| `node` | `0.6` | `-1` | `124.2961139` | `-124.2961139` | `0` | `-11.25` | `3.75` | `1.473139127` |
| `above` | `0.6` | `1` | `-192.8259688` | `304.462056` | `111.6360872` | `-18.75` | `3.75` | `1.804219591` |
| `above` | `0.6` | `-1` | `192.8259688` | `-304.462056` | `-111.6360872` | `-18.75` | `3.75` | `1.804219591` |
| `skew` | `0.6` | `1` | `-18.17787323` | `15.33236118` | `-2.845512041` | `0.15` | `3.75` | `0.7216878365` |
| `skew` | `0.6` | `-1` | `18.17787323` | `-15.33236118` | `2.845512041` | `0.15` | `3.75` | `0.7216878365` |
| `line` | `0.8` | `1` | `-250.7775989` | `250.7775989` | `-8.526512829e-14` | `-6.281481481` | `8.888888889` | `0.9622504486` |
| `line` | `0.8` | `-1` | `250.7775989` | `-250.7775989` | `2.842170943e-14` | `-6.281481481` | `8.888888889` | `0.9622504486` |
| `cross` | `0.8` | `1` | `-233.4766263` | `210.2284442` | `-23.24818203` | `-6.281481481` | `8.888888889` | `0.9622504486` |
| `cross` | `0.8` | `-1` | `233.4766263` | `-210.2284442` | `23.24818203` | `-6.281481481` | `8.888888889` | `0.9622504486` |
| `cross` | `0.8` | `0` | `1.77662376e-14` | `-2.733267323e-15` | `1.503297028e-14` | `-6.281481481` | `8.888888889` | `0.9622504486` |
| `cross` | `0.8` | `2` | `5.466534646e-15` | `1.639960394e-14` | `2.186613859e-14` | `1.303703704` | `8.888888889` | `0.9622504486` |
| `node` | `0.8` | `1` | `-931.1694238` | `931.1694238` | `0` | `-26.66666667` | `8.888888889` | `1.473139127` |
| `node` | `0.8` | `-1` | `931.1694238` | `-931.1694238` | `2.273736754e-13` | `-26.66666667` | `8.888888889` | `1.473139127` |
| `above` | `0.8` | `1` | `-1860.350867` | `2280.889952` | `420.539085` | `-44.44444444` | `8.888888889` | `1.804219591` |
| `above` | `0.8` | `-1` | `1860.350867` | `-2280.889952` | `-420.539085` | `-44.44444444` | `8.888888889` | `1.804219591` |
| `skew` | `0.8` | `1` | `-235.3989566` | `213.7040861` | `-21.6948705` | `-6.281481481` | `8.888888889` | `0.9622504486` |
| `skew` | `0.8` | `-1` | `235.3989566` | `-213.7040861` | `21.6948705` | `-6.281481481` | `8.888888889` | `0.9622504486` |

---

<a id="p444"></a>
## 8. Package 444: Five Smooth Continuous-Momentum Collision Invariants, Isolated Rest Mode, and Local Small-Shift Split

### 8.1 Tier I — Exact Continuum Theorems (Package 444 `SHELL.md`, `WEIGHTS.md`, `ZERO.md`, `LOCAL.md`, `REJECTED.md`)

On the rotor background of Section 7 ($`0 < a < 1, s = \sqrt{1 - a^2}, m = a/s, g = a/s^2`$) in continuous three-dimensional momentum space, label the positive-frequency shells $`U(k) = (\lvert k\rvert, k)`$ ($`k \in \mathbb{R}^3\setminus\{0\}`$) and $`F(p) = (\Omega_p, p)`$ ($`p \in \mathbb{R}^3`$, $`\Omega_p = \sqrt{m^2 + \lvert p\rvert^2}`$). Because 3-wave and 1-to-3 encounters are kinematically forbidden or vanish identically (collinear $`U \to U + U + U`$ has zero contractions in $`L_{40}`$), every nontrivial first-order encounter is 2-to-2 with nonzero marked vertex $`M \neq 0`$. Seek real action weights $`\Phi_U = A(k), \Phi_F = B(p)`$ satisfying $`\Phi_1 + \Phi_2 = \Phi_3 + \Phi_4`$ on every allowed encounter (preserving weighted wave action $`n = 2\omega\lvert C\rvert^2`$ across all phase preparations).

**Theorem 8.1 (Five Smooth Continuous-Momentum Invariants and Independent Local 6-to-5 Split).**
1. *(Global conversion-fibre classification.)* Restricting solely to strictly above-threshold pair conversions $`U + U \leftrightarrow F + F`$ ($`-\mathcal{P}^2 = 4h^2 > 4m^2`$) parameterized by Lorentz boosts from rest, the zeros of $`M`$ exclude only finite level curves on the direction sphere, so every pair of directions connects through a common allowed partner — proving $`B(p) + B(q)`$ depends only on $`F(p) + F(q)`$ for all $`p, q \neq 0, p \neq q`$. Chord-additivity on spacelike momentum transfers yields Cauchy-additive $`L, J`$ with $`B(p) = c + L(p) + J(\Omega_p)`$ ($`p \neq 0`$) and $`A(k) = c + L(k) + J(\lvert k\rvert)`$ ($`k \neq 0`$). Whenever $`B`$ is locally bounded on $`\mathbb{R}^3\setminus\{0\}`$ and continuous at $`p = 0`$ (no isotropy or smoothness of $`A`$ assumed), the complete solution is the **five-parameter family**
   ```math
   A(k) = c + \beta\cdot k + \gamma\lvert k\rvert, \qquad B(p) = c + \beta\cdot p + \gamma\sqrt{m^2 + \lvert p\rvert^2} \qquad (c, \gamma \in \mathbb{R},\ \beta \in \mathbb{R}^3),
   ```
   corresponding to total wave action $`N_U + N_F`$, three spatial momenta, and total quadratic wave energy (four parameters in 2D). This is a first-order resonant law, not a claim of exact all-orders conservation of $`N_U + N_F`$.
2. *(Local small-shift elastic classification and threshold 6-to-5 split.)* On any nonempty connected open sets $`D_U \subset \mathbb{R}^3\setminus\{0\}`$ and $`D_F \subset \mathbb{R}^3`$ for $`C^1`$ weights, near-forward mixed elastic encounters $`U(k) + F(p) \to U(k + z) + F(p - z)`$ have continued vertex $`2\lvert k\rvert^2[(\Omega_p - n\cdot p)^2 - m^2]`$ nonzero on an open dense set, forcing $`\nabla A(k) - \nabla B(p) \parallel n - v`$ ($`n = k/\lvert k\rvert, v = p/\Omega_p`$) and hence common $`(\beta, \gamma)`$ with **two independent action constants** $`c_U, c_F`$ (**6 parameters**). Below the conversion threshold $`0 < \lvert k\rvert < m`$, all near-forward elastic encounters remain available (allowing frequency and work exchange) while $`U + U \leftrightarrow F + F`$ is forbidden, realizing all `6` parameters; adding a single allowed conversion forces $`2c_U = 2c_F`$ and collapses to `5`.

**Theorem 8.2 (Isolated Rest Latitude Mode Cancellation and Dimensional / Zero-Momentum Contrasts).**
At the zero-momentum latitude mode $`F(0) = (m, 0)`$:
1. Every mixed encounter containing $`F(0)`$ obeys $`XY = m^2 w_1 w_2`$, giving $`M = 0`$ identically;
2. Every pure-latitude four-wave encounter $`F(0) + F + F + F`$ satisfies exact direct-vs.-sequential cancellation
   ```math
   M_{\mathrm{dir}} = 4 m^4 + 4 m^2 = 4 g^2, \qquad M_{\mathrm{seq}} = -\frac{2 g^2}{m}\sum_{j=2}^4(m + w_j) = -4 g^2, \qquad M_{\mathrm{dir}} + M_{\mathrm{seq}} = 0.
   ```
Consequently, dropping continuity at $`p = 0`$ leaves $`B(0)`$ as an arbitrary isolated pointwise invariant — reflecting exact conservation of the transverse $`SO(3)`$ Noether charge $`\lvert\mathbf{Q}_\perp\rvert^2 = (\partial_\tau\bar f)^2 + m^2\bar f^2 + O(\varepsilon^3)`$ (uniform tilt of the rotor plane). By contrast, restricting all waves to one line allows arbitrary weights (zero nontrivial 4-wave exchange), and restricting to zero-momentum head-on pairs spuriously preserves $`\omega^2`$, which is broken by moving asymmetric conversions such as (in units of $`m`$) $`(\frac{5}{2}, \frac{5}{2}, 0, 0) + (\frac{5}{8}, -\frac{5}{8}, 0, 0) \to (\frac{25}{16}, \frac{15}{16}, \pm\frac{3}{4}, 0)`$ at $`a = 3/5`$ ($`m = 3/4`$, exact vertex $`575 m^4/128`$, frequency-square drop $`225 m^2/128`$). $`\square`$

### 8.2 Tier II — Verified Exact-Rational Certificates (Package 444 `raw/data.json`, Tables 17–18)

**100%** of Package `444` (`64` `conversion`, `64` `elastic`, `6` `special`, exact rational vertices, prime-`1000003` ranks, and exact frequency-square gap) is recomputed independently from scratch in exact `fractions.Fraction` arithmetic in pure Python stdlib.

**Table 17 (Package 444 — Exact Rational Quadratic-Weight Constraint Ranks Modulo Prime $`P = 1000003`$ (`conversion`, `elastic`, `combined`)).**
*Across the `28`-parameter quadratic basis on $`(U, F)`$, `64` above-threshold conversions enforce exact rank `23` (leaving `5` free invariants), `64` sub-threshold elastic encounters enforce exact rank `22` (leaving `6` free invariants), and adding one conversion collapses rank to `23` (`5` invariants). On the first conversion row, the sum-of-squares frequency gap equals exact `67128813/70756000` in units of $`m^2`$. Exact certificates (`packet_444/raw/data.json`): `conversion` `23`, `elastic` `22`, `combined` `23`, `prime` `1000003`, `gap` `67128813/70756000`.*

| Encounter Set | Rows | Exact Rank (mod `1000003`) | Free Quadratic Weights |
|---|---:|---:|---:|
| `conversion` | `64` | `23` | `5` |
| `elastic` | `64` | `22` | `6` |
| `combined` | `65` | `23` | `5` |

**Table 18 (Package 444 — Exact Rational Marked Quartic Amplitudes in Units of $`m^4`$ Across Four Cancellation Loci and Two Controls (`special`)).**
*Certifies exact direct-vs.-sequential cancellation on `line`, `node`, `rest`, and `pure` (4 exact zeros with nonzero individual parts) and strictly nonzero total vertices on `moving threshold` (`-41/8`) and `above threshold` (`575/128`). Exact certificates (`packet_444/raw/data.json`): `zeros` `4`, `allowed` `130`.*

| Test Case | $`a^2`$ | Direct | Sequential | Total |
|---|---:|---:|---:|---:|
| `line` | `9/25` | `625/36` | `-625/36` | `0` |
| `node` | `18/25` | `50/9` | `-50/9` | `0` |
| `rest` | `9/25` | `625/36` | `-625/36` | `0` |
| `pure` | `9/25` | `100/9` | `-100/9` | `0` |
| `moving threshold` | `9/25` | `881/72` | `-625/36` | `-41/8` |
| `above threshold` | `9/25` | `17975/1152` | `-100/9` | `575/128` |

---

<a id="p445"></a>
## 9. Package 445: Open-3D Uniform Moving-Ball Decay Below Phase Speed, Local Width-Mode Price, and Phase-Speed Obstruction

### 9.1 Tier I — Exact Continuum Theorems (Package 445 `FRAME.md`, `SLOW.md`, `PRICE.md`, `LIGHT.md`, `REJECTED.md`)

On open $`\mathbb{R}^3`$ over the uniform equatorial rotor $`N = (\cos f\cos\phi, \cos f\sin\phi, \sin f)`$, $`\phi = at + su`$ ($`0 < a < 1, s = \sqrt{1 - a^2}, m = a/s`$), consider a smooth compactly supported free perturbation without external input, **conditional on smooth continuation with uniform smallness** $`\lvert f\rvert + \lvert\partial_{t,x} f\rvert + \lvert\partial_{t,x} u\rvert \le \varepsilon`$ across the observation horizon (global smallness from initial data is not proved). Conserved total rotor-subtracted work $`W = \int(h - s - aq)\,d^3x \in (0, \infty)`$ yields $`\lVert u\rVert_\infty \le C_a(\varepsilon W)^{1/3}`$ and translates to graph-frame conserved energy $`E = \int e = W/s`$ obeying exact one-sided coercivity for every unit spatial $`n`$ at small $`\varepsilon`$:

```math
e - S\cdot n \ge c_a\bigl(\lvert\dot Y + \partial_n Y\rvert^2 + \lvert\nabla_{\perp n} Y\rvert^2 + f^2\bigr), \qquad Y = (u, f).
```

Define the uniform moving-ball average work fraction for fixed radius $`L`$ and velocity $`V`$:

```math
M(T) = \sup_{x_*,\, t_0 \ge 0}\frac{1}{TW}\int_{t_0}^{t_0 + T}\!\!\int_{\lvert x - x_* - V t\rvert < L} w\,d^3x\,dt.
```

**Theorem 9.1 (Uniform Moving-Ball Decay Below Phase Speed and Necessary Local Width-Mode Price).**
1. *(Uniform decay for $`\lvert V\rvert < s`$ under small $`\varepsilon`$ and $`\varepsilon W`$.)* Passing to the ball rest frame via Lorentz boost $`v = V/s`$ in $`(\tau, x)`$ coordinates (preserving $`L`$ with boosted covector $`d\tau`$), define the localized virial $`G_R = \int\zeta^2\{(x - x_*)\cdot p - u P_u - \frac{3}{2} f P_f\}`$ ($`\lvert G_R\rvert \le C R W`$) and the bilinear spatial-difference moment $`K_R = \int P_f \zeta H(\zeta f)`$ ($`H g = g - \rho * g`$, $`V(g) = \int g Hg = \frac{1}{2}\iint\rho(y)\lvert g(x) - g(x - y)\rvert^2\,dx\,dy`$, $`\lvert K_R\rvert \le CW`$, controlling low-frequency $`\dot f^2`$ in 3D without high derivatives!). For $`\varepsilon \le c(a, V)`$ and $`\varepsilon W \le c(a, V)`$, choosing $`\lambda > 0`$ gives $`(G_R + \lambda K_R)' \ge c_2(\mathcal{B} + \mathcal{V}) - C(W/R^2 + \sqrt{W D_R})`$. Selecting a low-energy annulus $`D_R \le CW/N`$ among $`N`$ dyadic shells $`R = 2^j R_0`$ yields
   ```math
   \frac{1}{T}\int_I\!\!\int_{B_l} d_*^2 \le C(1 + l^2) W\left(\frac{2^N R_0}{T} + \frac{1}{R_0^2} + \frac{1}{\sqrt{N}}\right), \qquad \lim_{T\to\infty} M(T) = 0,
   ```
   for every fixed $`\lvert V\rvert < s`$ (including stationary balls $`V = 0`$), without any minimum frequency or spatial second-moment assumption at infinity.
2. *(Necessary local latitude price without small $`\varepsilon W`$.)* Dropping $`\varepsilon W \le c(a, V)`$ while keeping uniform first-derivative smallness $`\varepsilon`$, define the Coulomb-kernel concentration measure $`A_R = \sup_x \frac{1}{4\pi}\int b_R(y)^2/\lvert x - y\rvert\,dy`$ ($`b_R^2 = 1_{B_{2R}}(f^2 + \dot f^2)`$) obeying $`\int b_R^2 h^2 \le A_R\int\lvert\nabla h\rvert^2`$. Sustaining $`\limsup_{T\to\infty} M(T) \ge \mu_0 > 0`$ forces $`A_{R_{\max}}(t) > \eta_*`$ on a positive time fraction of the intervals, and optimizing $`A_{R_{\max}} \le C(\varepsilon U)^{2/3}`$ forces a local latitude-mode budget $`\int_{B_{2R_{\max}}}(f^2 + \dot f^2) \ge c(a, V)/\varepsilon`$ on every such slice — impossible inside a ball of radius $`< c/\varepsilon`$ and unachievable from a distant pure-phase reservoir.

**Theorem 9.2 (Supercritical Decay, Phase-Speed High-Derivative Obstruction, and Finite-Horizon Pure-Phase Control).**
Without assuming small $`\varepsilon W`$:
1. *(Supercritical balls $`\lvert V\rvert > s`$.)* Direct one-sided flux gives $`M(T) = O(1/T)`$ at any fixed gap $`\lvert V\rvert - s > 0`$.
2. *(Phase-speed cone $`\lvert V\rvert = s`$.)* For $`R\ge1`$ and $`T\ge4R`$, setting $`\eta = 4R/T + \lvert 1 - \lvert v\rvert\rvert`$, moving-slab flux integration and radial-annulus comparison yield $`\frac{1}{T}\int_I\int_{B_{2R}}\lvert Y\rvert^2 \le C E R^2 \eta\log(2/\eta)`$. Consequently, for every fixed smoothing scale $`\lambda \le R`$, $`\frac{1}{TE}\int_I\int_{B_R}\lvert\psi_\lambda * Y_z\rvert^2 \le C_\psi(R/\lambda)^2\eta\log(2/\eta) \to 0`$, and the moving-ball share $`\mu = (TE)^{-1}\int_I\int_{B_R} e`$ obeys
   ```math
   \mu \le C\Bigl(\eta\log(2/\eta) + R\sqrt{\eta\log(2/\eta)\,D_2}\Bigr), \qquad D_2 = \frac{1}{TE}\int_I\!\!\int_{B_{2R}}\lvert\partial_z^2 Y\rvert^2.
   ```
   At fixed radius, maintaining $`\mu \ge \mu_0 > 0`$ at $`\lvert V\rvert = s`$ therefore forces $`D_2 \ge c\mu_0^2 T/[R^3\log(T/R)] \to \infty`$, excluding all solutions with uniformly bounded mean squared second longitudinal derivative.
3. *(Finite-horizon pure-phase counter-control.)* Conversely, for any **pre-assigned** finite time $`T`$ and any target retention fraction $`< 1`$, launching a pure-phase ($`f \equiv 0`$) high-frequency packet $`\delta N^{-1} b(y, z - \tau)\cos(N(z - \tau))`$ ($`N \gg T`$, then sufficiently small $`\delta(T, N)`$) keeps arbitrarily close to `100%` of its total work inside the moving ball over $`[0, T]`$ with zero wave exchange, proving that finite-horizon work retention at $`\lvert V\rvert = s`$ does not certify exchange-driven self-sustenance. $`\square`$

### 9.2 Tier II — Verified Numerical Certificates (Package 445 `raw/data.json`, Tables 19–22)

**100%** of `modes` (`24` rows, $`n = 48, 80`$) and **100%** of `beams` (`6` rows, $`n = 128, 192`$) plus exact `4×4` metric checks on the null plane wave and deterministic `surface`/`trace` directions are recomputed independently from scratch in pure Python stdlib; the `80`-direction PCG64 maxima in `surface` and `trace` are audited directly against `packet_445/raw/data.json`.

**Table 19 (Package 445 — One-Sided Graph-Frame Energy-Flux Coercivity and Determinant/Current Identity (`surface`)).**
*Confirms exact vanishing on the null plane wave (`zero` $`\le 1.827 \times 10^{-17}`$), strictly positive coercivity ratio (`0.357133193` at $`a = 0.6`$, `0.5001144781` at $`a = 0.8`$), and machine-precision graph-to-laboratory determinant and current identities. Audit maxima (`packet_445/raw/data.json`): `zero` $`\le 1.827 \times 10^{-17}`$, `det` $`\le 5.552 \times 10^{-16}`$, `current` $`\le 7.717 \times 10^{-16}`$.*

| $`a`$ | Null Gap `zero` | Min Coercivity Ratio | Max `det` Err | Max `current` Err |
|---:|---:|---:|---:|---:|
| `0.6` | `1.826880661e-17` | `0.357133193` | `4.440892099e-16` | `5.425889772e-16` |
| `0.8` | `1.826880661e-17` | `0.5001144781` | `5.551115123e-16` | `7.716673437e-16` |

**Table 20 (Package 445 — Boosted Virial Trace Quadratic (`even`) and Cubic (`odd`) Finite-Difference Verification (`trace`)).**
*At step $`h = 0.001, 0.0005`$, quadratic `even` errors drop cleanly by `4×` (confirming $`O(h^2)`$), while cubic `odd` errors show expected float64 $`h^{-3}`$ roundoff growth from `7.636679611e-07` to `3.128534558e-06` (no claim of float64 convergence to zero as $`h \downarrow 0`$). Audit maxima (`packet_445/raw/data.json`): `even` $`\le 1.002 \times 10^{-6}`$, `odd` $`\le 3.129 \times 10^{-6}`$.*

| $`a`$ | Boost $`v`$ | Step $`h`$ | Max `even` Err | Max `odd` Err |
|---:|---:|---:|---:|---:|
| `0.6` | `0` | `0.001` | `7.01841816e-07` | `3.585384801e-07` |
| `0.6` | `0` | `0.0005` | `1.750676487e-07` | `2.946027248e-06` |
| `0.6` | `0.5` | `0.001` | `6.980602176e-07` | `6.408934284e-07` |
| `0.6` | `0.5` | `0.0005` | `1.722903805e-07` | `2.550278875e-06` |
| `0.8` | `0` | `0.001` | `9.606382168e-07` | `6.161588582e-07` |
| `0.8` | `0` | `0.0005` | `2.410382141e-07` | `2.534157983e-06` |
| `0.8` | `0.5` | `0.001` | `1.001291959e-06` | `7.636679611e-07` |
| `0.8` | `0.5` | `0.0005` | `2.497861233e-07` | `3.128534558e-06` |

**Table 21 (Package 445 — Bilinear Difference-Operator Symbol $`V(k)`$, Second Moment $`M`$, and Positivity Ratio at Finest Grid $`n = 80`$ (`modes`)).**
*Across four decades of wavenumber $`k = 0.001..8`$, $`V(k)/k^2 \to M = 0.055847827`$ as $`k \to 0`$ while the combined quadratic symbol ratio stays strictly above `0.892` for both $`a = 0.6`$ and $`a = 0.8`$. Audit maxima (`packet_445/raw/data.json`): `symbol` `0` (exact), `moment` $`\le 1.222 \times 10^{-9}`$, `modes grid` $`\le 3.165 \times 10^{-12}`$.*

| $`k`$ | $`a`$ | Symbol $`V(k)`$ | Moment $`M`$ | Positivity Ratio |
|---:|---:|---:|---:|---:|
| `0.001` | `0.6` | `5.584782579e-08` | `0.055847827` | `0.9968585542` |
| `0.001` | `0.8` | `5.584782579e-08` | `0.055847827` | `0.9900714921` |
| `0.05` | `0.6` | `0.0001396119707` | `0.055847827` | `0.9968447695` |
| `0.05` | `0.8` | `0.0001396119707` | `0.055847827` | `0.9900580764` |
| `0.5` | `0.6` | `0.0138862126` | `0.055847827` | `0.9954869809` |
| `0.5` | `0.8` | `0.0138862126` | `0.055847827` | `0.9887367387` |
| `1` | `0.6` | `0.05464670335` | `0.055847827` | `0.9914614526` |
| `1` | `0.8` | `0.05464670335` | `0.055847827` | `0.9848203602` |
| `3` | `0.6` | `0.4140608495` | `0.055847827` | `0.9560060347` |
| `3` | `0.8` | `0.4140608495` | `0.055847827` | `0.9504149353` |
| `8` | `0.6` | `1.042841357` | `0.055847827` | `0.8947993045` |
| `8` | `0.8` | `1.042841357` | `0.055847827` | `0.8928190827` |

**Table 22 (Package 445 — Phase-Speed High-Frequency Pure-Phase Control Wave ($`f \equiv 0`$) Energy and Residual Scaling (`beams`)).**
*As frequency $`N`$ increases from `8` to `32`, normalized energy approaches `0.4754832204` (`0.60%` gap at $`N = 32`$) while $`N`$-scaled wave residual converges to `9.296422594` (`1.35e-06` relative gap at $`N = 32`$). Audit maxima (`packet_445/raw/data.json`): `energy relative` $`\le 6.009 \times 10^{-3}`$, `res relative` $`\le 1.350 \times 10^{-6}`$, `beams grid` $`\le 8.705 \times 10^{-13}`$.*

| $`n`$ | $`N`$ | Energy | Limit Energy | $`N`$-Scaled Residual | Limit Residual |
|---:|---:|---:|---:|---:|---:|
| `128` | `8` | `0.5218163939` | `0.4754832204` | `9.264578394` | `9.296422594` |
| `128` | `16` | `0.4869878457` | `0.4754832204` | `9.295195657` | `9.296422594` |
| `128` | `32` | `0.4783403186` | `0.4754832204` | `9.296435139` | `9.296422594` |
| `192` | `8` | `0.5218163939` | `0.4754832204` | `9.264578394` | `9.296422594` |
| `192` | `16` | `0.4869878457` | `0.4754832204` | `9.295195657` | `9.296422594` |
| `192` | `32` | `0.4783403186` | `0.4754832204` | `9.296435139` | `9.296422594` |

---

## 10. Structural Synthesis Across Packages 438–445

Viewed together strictly within their stated hypotheses on the unmodified pure-root action $`\mathcal{L}_0 = 1 - \sqrt{D}`$, Packages `438–445` map a complete diagnostic arc from **short-range counterflow and macroscopic return**, through **relative position and directional memory**, to **resonant rotor exchange, exact collision invariants, and open-space dispersion obstructions**:

1. **Counterflow generation and macroscopic three-crossing return vs. true self-sustenance (§§2–3):** Even when pointwise initial backward flux is completely forbidden ($`N_t = -N_z`$), nontrivial compact data force positive counterflow acceleration $`(\int\delta)''(0) \ge K^2/(2I(0)) > 0`$ (§2) and the construction in §3 can return more than `0.1%` of total compact work across `> 2%` of the preparation length — even at arbitrary fixed total energy $`E_*`$ (§3). Yet both constructions cleanly separate **return** from **self-sustained trapping**: linear wave dispersion already carries the leading macroscopic return, nonlinear fourth-order bias ($`\frac{33}{32}\varepsilon^4`$) drains the interior slab rather than refilling it, and every fixed small-$`\varepsilon`$ release disperses as $`O(t^{-6})`$ on fixed balls.
2. **Genuine nonlinear interaction and directional memory without restoring stability (§§4–6):** Two-channel scattering (§4) delivers a genuine attractive quartic impulse ($`\mathcal{I}' < 0`$) that brings centres to exact coincidence, yet amplifies infinitesimal separation errors by a factor tending to `4` at the common clock as $`\varepsilon\downarrow0`$ then $`d\to\infty`$ while keeping overlap $`O(R/d)`$. On a strong degree-`3` beam (§5), exact causal energy-minus-area cones ($`e - m \ge \lvert p - j\rvert`$) lock rigid co-motion at the work floor $`W = \sqrt{\lvert P\rvert^2 + Q^2}`$, yet the small-excess regime $`\Delta = W - Q > 0`$ allows matched-density preparations to either cross or approximately double their gap on a common short clock. Meanwhile, fourth-order spherical parallel-transport holonomy (§6) splits transverse stress and 3D ring width even when all pointwise initial stresses, cross-spectra, and triple statistics coincide identically.
3. **Resonant four-wave rotor exchange, five exact collision invariants, and open-3D dispersion walls (§§7–9):** For the matched mixed preparations of Theorem 7.2 on a periodic rotor cell, genuine $`O(1)`$ slow-time work transfer occurs between phase and latitude branches up to $`t = T_0/(s\varepsilon^2)`$ outside two exact cancellation loci ($`b = 0`$ and $`s^2 b = 2 - a^2`$). Across continuous 3D momentum space (§8), these quartic encounters leave exactly **five** smooth additive invariants (total action $`N_U + N_F`$, momentum, energy; **six** below conversion threshold, with a separate pointwise weight allowed only upon dropping continuity at the zero-momentum latitude tilt $`F(0)`$). Lifting the periodic box to open $`\mathbb{R}^3`$ (§9) shows why cell-level exchange alone does not yield localized retention: under continued uniform smallness, weak perturbations with small $`\varepsilon W`$ disperse from every subluminal moving ball ($`\lvert V\rvert < s`$), sustained mean retention at those speeds without the small-work condition demands an $`\Omega(1/\varepsilon)`$ local latitude reservoir, and phase-speed retention ($`\lvert V\rvert = s`$) requires unbounded second-derivative cascade $`D_2 \gtrsim T/\log T`$.

---

## 11. Tier III — Unified Exclusion & `OPEN` Ledger (Packages 438–445)

Every open problem and negative exclusion from Packages `438–445` is carried forward verbatim in scope and polarity, without claiming closure of any item below. Key negative boundaries established in Tier I (`REJECTED.md` across all `8` packages) include: (i) pointwise $`N_t = -N_z`$ does not eliminate counter-propagating linear spectral modes, and work-velocity $`p/e`$ label crossings do not fix label identity under arbitrary hidden causal splittings (§§2–3); (ii) macroscopic `> 0.001` three-crossing work return does not imply self-sustained trapping, and fourth-order bias cannot be extrapolated linearly over many cycles (§3); (iii) attractive scattering coincidence does not imply positional stability, and single-clock re-selection hides small overlap and nonzero passing speed (§4); (iv) centre coincidence does not imply rigid transport, and closed 3D tubes cannot drop the curvature-stretching source (§5); (v) matching all initial cross-spectra and triple statistics does not determine fourth-order holonomy response, while longitudinal 1D mechanics remains unchanged (§6); (vi) direct and sequential quartic pieces are coordinate-dependent, and pure-latitude starts do not pump $`O(1)`$ phase work on the proved slow horizon (§7); (vii) total wave action conservation is a first-order resonant law, not a claimed all-orders exact PDE invariant, and finite-grid ranks do not replace continuum proofs (§8); and (viii) open-3D decay is strictly conditional on continued uniform smallness, and finite-horizon phase-speed retention can be mimicked by a single non-interacting pure-phase wave (§9).

**Table 23 (Unified `26`-Item `OPEN` Ledger Across Packages `438–445`).**
*All `26` open pure-PDE problems (`4` each in Packages `438–439`, `3` each in Packages `440–445`) are preserved verbatim in polarity and scope with direct provenance pointers to `PAPER_CVI_PRIMARY_INPUTS.zip`.*

| Open ID | Pkg | Unresolved Pure-PDE Problem | Archive Source | Status |
|---|---:|---|---|---|
| `OPEN-438.1` | 438 | Determine whether, after two reversals over a finite distance, the compatibility between longitudinal curvature and transverse acceleration can spontaneously re-emerge on a new section, distinguishing genuine profile return from repeated label passage. | `packet_438/OPEN.md` | OPEN |
| `OPEN-438.2` | 438 | Find the sharp upper bound on the fraction of total work that can cross a fixed plane three times at controlled transverse width, fixed energy $`E`$, and fixed regularity margin, beyond the vanishing-share short-range example. | `packet_438/OPEN.md` | OPEN |
| `OPEN-438.3` | 438 | Determine what survives when the pointwise initial ban $`N_t + N_z = 0`$ is replaced by an asymptotic spectral ban on counter-propagating free data, including compatibility with compact spatial support. | `packet_438/OPEN.md` | OPEN |
| `OPEN-438.4` | 438 | Establish whether a positive quantitative lower bound on repeatedly crossing mass exists across all admissible causal flux splittings (Paper CV, Package `435`) in three dimensions, without fixing the single velocity $`p/e`$. | `packet_438/OPEN.md` | OPEN |
| `OPEN-439.1` | 439 | Determine whether a positive lower-bounded share of strictly additional counter-propagating work can be achieved after subtracting the linear wave evolution while preserving finite total energy and macroscopic travel distance, where whole-disk bias currently vanishes at fixed $`E`$. | `packet_439/OPEN.md` | OPEN |
| `OPEN-439.2` | 439 | Establish whether an upper bound limits the number of consecutive plane crossings at prescribed work share, spatial size, and axial travel distance when general profile shapes replace the truncated exponential. | `packet_439/OPEN.md` | OPEN |
| `OPEN-439.3` | 439 | Determine which macroscopic return criterion survives when counter-propagating components are removed from the asymptotic free initial spectrum, and test its compatibility with spatial localization. | `packet_439/OPEN.md` | OPEN |
| `OPEN-439.4` | 439 | Obtain sharp bounds on the repeatedly crossing work fraction under arbitrary admissible causal splittings of the total energy current in three dimensions beyond the single-velocity $`p/e`$ trajectories. | `packet_439/OPEN.md` | OPEN |
| `OPEN-440.1` | 440 | Determine whether the fourth-order interaction convolution preserves the signs $`\mathcal{I}'(d) < 0, \mathcal{I}''(d) > 0`$ across all non-overlapping ball separations $`d > 2R`$ where the convolution formula still holds but large-$`d`$ asymptotics lose uniformity. | `packet_440/OPEN.md` | OPEN |
| `OPEN-440.2` | 440 | Determine whether the relative scattering response can be extracted cleanly without choosing an ad-hoc energy partition in the overlap region when initial tangent polarizations are non-orthogonal and linear interference alters the energy distribution. | `packet_440/OPEN.md` | OPEN |
| `OPEN-440.3` | 440 | Test independent shifts, common-clock recovery of relative position and velocity, and retained work share in the overlap region on a strong-field or confining background, where no autonomous repetition mechanism is obtained here. | `packet_440/OPEN.md` | OPEN |
| `OPEN-441.1` | 441 | Determine whether, inside a closed compact 3D tube, the curvature-stretching source $`-\lvert B\rvert U\cdot(l\cdot\nabla)l`$ admits an integral bound purely in terms of initial work excess and geometry over times of order the radius of curvature, including critical points. | `packet_441/OPEN.md` | OPEN |
| `OPEN-441.2` | 441 | Find the optimal drift-rate constant replacing `1` in $`\lvert\dot X_m - \dot X_e\rvert \le (1 + \lvert V\rvert)\Delta/Q`$ for an orientation-preserving straight beam whose spatial gradient is bounded below on the active annulus. | `packet_441/OPEN.md` | OPEN |
| `OPEN-441.3` | 441 | Determine whether the strong degree-`3` pair survives smoothly to a second relative-motion reversal, which requires post-crossing velocity control and separation of core annulus work from radiated work beyond the short-time horizon. | `packet_441/OPEN.md` | OPEN |
| `OPEN-442.1` | 442 | Identify the next compulsory higher-order directional statistic governing later multi-pulse encounters (such as six-factor even products) and prove that its averaged stress coefficient survives cancellation. | `packet_442/OPEN.md` | OPEN |
| `OPEN-442.2` | 442 | Determine whether a compact 3D pattern in open space can match full cross-spectral matrices at every individual Cartesian wavevector without azimuthal averaging while still producing distinct global width evolution. | `packet_442/OPEN.md` | OPEN |
| `OPEN-442.3` | 442 | Determine the work and timescale cost required for an $`O(1)`$ relative width change on a free compact ring, since the proved width-squared difference vanishes as a relative fraction of $`H^2`$ in the large-radius limit. | `packet_442/OPEN.md` | OPEN |
| `OPEN-443.1` | 443 | Quantify the maximum frequency detuning compatible with substantial branch work transfer over a complete slow oscillation cycle, incorporating nonlinear frequency shifts and global control beyond short $`T_0`$. | `packet_443/OPEN.md` | OPEN |
| `OPEN-443.2` | 443 | Determine whether the oblique cancellation node $`s^2 b = 2 - a^2`$ remains an obstruction at the next perturbation order once nonlinear frequency shifts and additional harmonics are included. | `packet_443/OPEN.md` | OPEN |
| `OPEN-443.3` | 443 | Determine what fraction of the resonant four-wave transfer survives on an open rotor background with finite excess work when a shared interaction region is maintained, where spatial dispersion of weak packets may outrun exchange. | `packet_443/OPEN.md` | OPEN |
| `OPEN-444.1` | 444 | Determine whether total wave action $`N_U + N_F`$ survives the next genuinely allowed higher-order resonant process with unequal incoming and outgoing wave counts, after separating iterated lower-order encounters. | `packet_444/OPEN.md` | OPEN |
| `OPEN-444.2` | 444 | Characterize how the invariant space behaves on a fixed discrete spatial lattice as the accessible frequency range grows, since large finite mode sets do not automatically yield open direction sets. | `packet_444/OPEN.md` | OPEN |
| `OPEN-444.3` | 444 | Determine whether an analogous invariant classification holds under a restricted angular aperture when small directional shifts are forbidden, outside the connected open-region local theorem. | `packet_444/OPEN.md` | OPEN |
| `OPEN-445.1` | 445 | Determine whether the intrinsic dynamics of a single smooth weak solution moving at phase speed $`s`$ can actually transfer a positive work share into ever finer longitudinal scales ($`D_2 \gtrsim T/\log T`$), or whether first-derivative energy budgets enforce compactness. | `packet_445/OPEN.md` | OPEN |
| `OPEN-445.2` | 445 | Determine whether the local latitude-mode price $`\Omega(1/\varepsilon)`$ at $`\lvert V\rvert < s`$ and $`W \gtrsim 1/\varepsilon`$ is dynamically realizable on a positive fraction of time slices while preserving uniform weak smallness, or whether phase cancellations tighten the virial estimates. | `packet_445/OPEN.md` | OPEN |
| `OPEN-445.3` | 445 | Derive global uniform smallness and regularity directly from broad weak initial Cauchy data, distinguish uniform family estimates from single-solution decay, and extend the bounds to accelerated trajectories and expanding balls. | `packet_445/OPEN.md` | OPEN |

---
