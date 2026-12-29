# Study CIII

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. Local notation, section and equation numbers belong to this study. Verify the action and the exterior in each argument. The common starting point is [A–C](../base/CORE.md). References to original tables and computations describe the source edition. A missing line is marked below.

## 1. Model Setup, Provenance, and Epistemological Framework

### 1.1 Unmodified Pure-Root Action and Exact Conserved Currents

We study smooth classical maps $`N : \mathcal{M} \to S^2 \subset \mathbb{R}^3`$ ($`\lvert N\rvert = 1`$) on flat Minkowski spacetime $`(\mathbb{R}^{1,3}, \eta)`$ — on the flat spatial three-torus $`\mathbb{R}_t \times (\mathbb{R}/L\mathbb{Z})^3`$ in §2 (with periodicity explicitly declared), on open three-dimensional space with a rational conformal column background in §6, and on open three-dimensional space $`\mathbb{R}^{1,3}`$ with quiet infinity $`N_\infty`$ (or uniform equatorial rotor $`N_\infty(t)`$ in §4) in §§3–5 and §§7–9 — using signature $`(-, +, +, +)`$ and the unmodified, potential-free determinantal root action at $`\alpha = 0`$:

```math
\mathcal{L}_0(N, \partial N) = 1 - \sqrt{D}, \qquad D = -\det(g_{\mu\nu}) > 0, \qquad g_{\mu\nu} = \eta_{\mu\nu} + \partial_\mu N \cdot \partial_\nu N.
```

In any local orthonormal frame of $`T_{N(t,x)} S^2`$, writing $`V = N_t`$, spatial gradient matrix $`G = (N_x, N_y, N_z)`$, spatial pullback $`C = I_2 + G G^\top`$, spacetime pullback $`M = C - V V^\top = I_2 + \partial_\mu N \otimes \partial^\mu N`$, $`d = \sqrt{\det M} = \sqrt{D} > 0`$, and $`\Lambda = d M^{-1}`$ ($`\det\Lambda = 1`$), the canonical momentum, total Hamiltonian density, vacuum-subtracted energy density $`e`$, momentum/energy flux $`S`$, spatial stress $`T`$, topological area-form vector $`\mathbf{B}`$, and internal $`SO(3)`$ Noether current $`\mathbf{J}^\mu`$ are

```math
\Pi = \Lambda V, \qquad h = 1 + e = d + \Pi\cdot V = \sqrt{\det C + \Pi^\top C \Pi}, \qquad S_i = -\Pi\cdot N_i, \qquad T^{\mu\nu} = \eta^{\mu\nu} - \sqrt{D}\,g^{\mu\nu},
```

```math
B_i = \tfrac{1}{2}\epsilon_{ijk}\,N\cdot(N_j\times N_k), \qquad \mathbf{J}^\mu = -\sqrt{D}\,g^{\mu\nu}\,N\times \partial_\nu N, \qquad \partial_\mu T^{\mu\nu} = 0, \qquad \partial_\mu \mathbf{J}^\mu = 0.
```

**Normalization and symbol-disambiguation notice across §§2–9:** Because Packages `414–421` span periodic three-tori (§2), open three-balls (§3), equatorial rotors (§4), compact 13-integral Cauchy slices (§5), open-plane columns (§6), retained long-time limits (§§7, 9), and linked-reflection assemblies (§8), every local symbol reused across sections ($`a, b, c, d, g, h, j, k, l, p, q, s, u, w, A, B, C, H, I, J, K, L, M, P, Q, R, S, U, W, Y`$) is defined locally at the opening of each section without cross-section collision.

### 1.2 Sealed Provenance, Curated Archive, and Two-Tier Verification Scope

This monograph is the series' seventh **eight-package** consolidation, uniting eight consecutive sealed preregistered primary packages:

- **Package 414** (`packet_414/`, sealed commit `4ef03ab6c6536d6e119c73a2aaf0ece253ef61e0`, preregistration `45db75fa96323399fd0e75374af26e2a934ca52d`, stages `fd1949f98`, `b1f6892cf`, `dfe784fe2`, scientific parent `e108eb6e93cc5a4aa06d96f4c9248cd244c1c42c`),
- **Package 415** (`packet_415/`, sealed commit `82e288c4d1449ec2b21a556e388330bf52c8108f`, preregistration `e441141955ec8a4e6a53ac45418575eddf1949be`, stages `9a05e74a9`, `8f318f898`, `ba2724b08`, scientific parent `4ef03ab6c6536d6e119c73a2aaf0ece253ef61e0`),
- **Package 416** (`packet_416/`, sealed commit `3883ecbce5e20e2c7e0782d7d98f761b0dfcf8e8`, preregistration `9e223d5599bbc119492401881b734f263e92f8a6`, stages `84d2d161d`, `1894bb009`, `87d217002`, scientific parent `82e288c4d1449ec2b21a556e388330bf52c8108f`),
- **Package 417** (`packet_417/`, sealed commit `b2a49a3c70a8b4aa71a35171d91cf6a31a7fe8ec`, preregistration `2d0f625b31948547fa447f5623823b03eb1b2889`, stages `417716b88`, `e97997769`, `ee81968cc`, scientific parent `3883ecbce5e20e2c7e0782d7d98f761b0dfcf8e8`),
- **Package 418** (`packet_418/`, sealed commit `2d48d078c8f783850b247f8a95ab69279c1eecef`, preregistration `8e3f6281db3f58abed375a7d8f7e1b30a44689f6`, stages `f4b8136e1`, `b563c846e`, `b90b50256`, scientific parent `b2a49a3c70a8b4aa71a35171d91cf6a31a7fe8ec`),
- **Package 419** (`packet_419/`, sealed commit `08d55d6bd80a8d09b356994595e37428fa8075c7`, preregistration `4c21dafc10a9e817621595dc17bdb6d1990a6eca`, stages `a4999d9af`, `5f66547fa`, `b921a9a2c`, scientific parent `2d48d078c8f783850b247f8a95ab69279c1eecef`),
- **Package 420** (`packet_420/`, sealed commit `60ad3008872af135827d841e84e7ca09b794a16b`, preregistration `6833e8c68740181216c05dea69e037ef9fa2a90f`, stages `2b8d09c41`, `05c7038b6`, `f90848c0b`, scientific parent `08d55d6bd80a8d09b356994595e37428fa8075c7`),
- **Package 421** (`packet_421/`, sealed commit `a5c56780316747ef546916151b1498c45b06e59f`, preregistration `136fec1584760beb98c86dddd82f1f0f19516c93`, stages `bb7326f98`, `672efb905`, `05cfbd7a3`, scientific parent `60ad3008872af135827d841e84e7ca09b794a16b`).

The accompanying archive `PAPER_CIII_PRIMARY_INPUTS.zip` is a deterministic **curated primary-evidence subset** bundling **61 of 165** source `SHA256SUMS` entries (`53` clean verbatim pure-PDE `.md` derivations, open ledgers, exclusion records, and test summaries — including all `8` `packet_414..421/OPEN.md` files — plus all `8` clean verbatim primary numerical certificates `packet_414..421/raw/data.json`), together with all `8` clean verbatim package `SHA256SUMS` manifests and root `manifest.json` (`70` ZIP members total, fixed UTC timestamp `2026-12-17 00:00:00`, `extra_len=0`, zero macOS resource forks, zero staging placeholders). All `104` omitted entries — nine setup files whose headers carry an internal repository cross-link (`414/BALANCE.md`, `415/INDEX.md`, `415/PASS.md`, `416/CONE.md`, `417/LAYER.md`, `418/PULSE.md`, `419/STAY.md`, `420/RESPONSE.md`, `421/EDGE.md`), workflow-linked plans/freeze/readmes/reproduction/tables/vocabulary notes, `INPUTS.sha256`, `source table`, and `science/*` scripts — are itemized by exact SHA-256 and concise neutral reason in `manifest.json`. None of the bundled JSON files contains auxiliary comparison keys or arrays, and all pure-PDE setups and theorems from the nine omitted setup files are reproduced cleanly in Sections 2–9.

**Honest scope of independent recomputation vs. primary-archive audit (`verify_paper_ciii.py`):**

- **Recomputed independently from scratch in pure Python stdlib:**
  - *Package 414:* **100%** of `jets` (`8` derivative jets via exact `4×4` Minkowski determinant, inverse, Hodge star, and null currents $`D_\pm^\mu`$), **100%** of `columns` (`n = 64, 128` alternating fourth-order pole sums and derivatives vs. closed-form hyperbolic identity), exact coarse `lattice(n = 4, res = 32)` 2D quadrature (`4096` grid points), and exact continuum limit integrals $`1/(8\pi^2)`$, $`C(0.25)`$, and $`C'(0.25)`$.
  - *Package 415:* **100%** of `trace` (`28` records across `pass` and `jet`, `m = ±1`, `n = 32, 64`: Gauss–Legendre step profile, Brent root-finding for emerging rings, Hopf-lift winding, Jacobian, disk integral, gaps, and rotated-map clearance) and **100%** of coarse `slices` (`n = 24`, all `15` rows across `Unmodified` and `Outer Cutoff` at $`\rho = 1..1/64`$).
  - *Package 416:* **100%** of the entire package — all `192` `points` (`4×4` Lorentzian metric, both exact sum-of-squares identities, tilt and floor bounds), all `4` `equal` counterexamples, all `8` `waves` (including finite-difference continuity), all `5` `clocks` (golden-section/Brent optimization), `sources`, all `24` `disks` (`N = 32, 64` Gauss–Legendre integrals plus independent 64-node GL check of the analytic column integral), and all `3` `collar` records.
  - *Package 417:* **100%** of `jets` (`24`-point rescaling sums, finite-difference derivatives, and normalized margins across all `6` steps), **100%** of `exterior` (exact rank-`13` `13×50` matrix and weighted sum), **100%** of `frames` (`6` framed-loop lift computations), and `profiles` at `N = 64` (2D Gauss–Legendre quadrature with `math.erfc` and Brent root-finding for `k`).
  - *Package 418:* **100%** of `optics` (`12` points, exact `4×4` inverse metric and 4th-order finite-difference log-Laplacian), **100%** of `mixed` (`4` points), **100%** of `motion` (`14` points, exact `4×4` metric, quadratic cone roots, ray, and null residual), **100%** of `boost` (`8` rows across `N = 32, 64` GL quadrature), **100%** of `apertures` (`5` disks via 64-node GL), and `rings` at `N = 64` (1D radial GL quadrature for `work` with analytical azimuthal factor $`2\pi`$, plus `16×64` composite GL and exact `math.gamma` kernel projections).
  - *Package 419:* **100%** of `jets` (`48` points: exact `4×4` metric for `d`, `e`, and `3×3` symmetric eigenvalues `pressure` via Jacobi rotation, while verifying all `14` tensor identities from `data.json`), **100%** of `affine` (`8` rows), **100%** of `logs` (`16` rows across `N = 48, 96`: GL `cost`, Legendre-polynomial `moments`, and exact 50-digit `Decimal` closed-form analytical `Dirichlet` integral via integration by parts), **100%** of `caps` (`5` rows), and `cuts` at `N = 64` (2D GL quadrature of both templates and four-ball sums).
  - *Package 420:* **100%** of the entire package — all `24` `angles` (`n = 10, 20` 2D GL + complex-step derivatives), all `16` `jets` (`3×3` static metric, reflection checks, and finite-difference volume-preserving shear), and both `groups` (`icosa` `60` rotations and `euler` `384` rotations via cubic roots of $`y^3 - y^2 + y/5 - 1/105 = 0`$, exact `Fraction` rank-`8` trace `573091/6300`, full Chebyshev Hilbert–Schmidt `norm2`, `moments`, and minimum separation `minsep`).
> [Line omitted in this extract.]
- **Audited directly against archived `raw/data.json`:** the finer `n >= 8` or `res = 64` 2D lattice rows of Package `414`, the finer `n = 48, 80` 2D slice quadratures of Package `415`, the finer `N = 128` 2D quadratures of Packages `417`, `418`, and `419`.

> [Line omitted in this extract.]

---

<a id="p414"></a>
## 2. Package 414: Slow Transverse Compression Bounds, Zero Static Cost, and Local Causal Area Drift

### 2.1 Tier I — Exact Continuum Theorems (Package 414 `BALANCE.md`, `RATE.md`, `ARRAY.md`, `PAIR.md`, `FREE.md`, `FROZEN.md`, `REJECTED.md`)

On the periodic three-torus $`[0, L]^3`$ (no external walls; individual micro-cells are unconstrained after perturbation), let every smooth transverse section carry positive topological degree $`d > 0`$, with area density $`\beta = B_z = N\cdot(N_x \times N_y)`$ and section integral $`M = \int_{[0,L]^2} \beta\,dx\,dy = 4\pi d > 0`$. Define the conserved global excess in the chosen longitudinal frame and the local transverse pullback determinant $`A = \det(I_2 + N_x N_x^\top + N_y N_y^\top)`$:

```math
\mathcal{G} = E - P_z - LM = \int_{[0,L]^3} (e - S_z - \beta)\,d^3x \ge 0, \qquad e - S_z - \beta \ge \sqrt{A} - 1 - \beta = \frac{\lvert N_y - N\times N_x\rvert^2}{\sqrt{A} + 1 + \beta}.
```

On the exact equality sector $`\mathcal{G} = 0`$, write section averages with respect to $`\beta\,dx\,dy/M`$ as $`\langle\cdot\rangle`$, slow coordinate $`\tau = u/L = (t - z)/L`$, dimensionless transverse coordinate $`r = (x, y)/L`$, and section integrals $`K = \int S_z = \int\lvert N_u\rvert^2`$, $`p = \int S_\perp`$, $`Q = \int N\times N_u`$, $`J = \int(I_3 - N N^\top)`$ ($`J > 0`$ since $`d > 0`$).

**Theorem 2.1 (Equality Characterization, Sharp Rate Floor, Zero Static Cost, and Frozen-Stretch Contrast).**
1. *(Exact unidirectional holomorphic sector.)* $`\mathcal{G} = 0`$ holds if and only if pointwise $`N_z = -N_t`$, $`N_y = N\times N_x`$, $`\beta = \lvert N_x\rvert^2`$, and $`\Pi = N_t`$. Conversely, **every** smooth periodic $`u = t - z`$ family of holomorphic sections satisfies the full Euler–Lagrange equations of $`\mathcal{L}_0`$ with $`D = (1 + \beta)^2 \ge 1`$, $`e = \beta + \lvert N_u\rvert^2`$, $`S_z = \lvert N_u\rvert^2`$, $`S_\perp = -B_\perp = -(N_x\cdot N_u, N_y\cdot N_u)`$, $`T_{ab} = 0`$ ($`a, b \in \{x, y\}`$), $`T_{az} = S_a`$, and $`\partial_u\beta + \nabla_\perp\cdot S_\perp = 0`$.
2. *(Orthogonal subtraction and sharp kinetic rate floor.)* On any section with $`\mathcal{G} = 0`$, setting rigid translation velocity $`c = p/M`$, rigid internal angular velocity $`\Omega = J^{-1}Q`$, and residual rate $`R = N_u + c\cdot\nabla_\perp N - \Omega\times N`$ gives the exact orthogonal decomposition and probe-rate inequality for every smooth periodic probe $`H(r)`$:
   ```math
   K_{\mathrm{rel}} = \int \lvert R\rvert^2 = K - \frac{\lvert p\rvert^2}{M} - Q^\top J^{-1} Q \ge 0, \qquad A_H = \frac{d}{d\tau}\langle H(r)\rangle - c\cdot\langle\nabla_r H\rangle, \qquad A_H^2 \le V_H\,\frac{K_{\mathrm{rel}}}{M},
   ```
   where $`V_H = \langle\lvert\nabla_r H - \langle\nabla_r H\rangle\rvert^2\rangle`$. Rigid internal rotations contribute a divergence-free current $`(-\partial_y, \partial_x)(\Omega\cdot N)`$ to $`S_\perp`$ and positive kinetic work to $`K`$ without altering $`\beta`$.
3. *(Zero static cost and asymptotic rate saturation.)* For even $`n`$, $`L = n\ell`$, $`w = x + iy`$, $`\lvert\eta\rvert \le \eta_0 < 1`$, and $`Z_{jk} = L X_\eta(j/n) + ik\ell`$ with $`X_\eta(a) = a - \frac{\eta}{2\pi}\sin(2\pi a)`$, the alternating fourth-order pole array $`W_\eta(w) = b\sum_{j,k\in\mathbb{Z}} (-1)^k \ell^4 (w - Z_{jk})^{-4}`$ ($`b > 0`$ fixed) defines a smooth periodic degree-$`4n^2`$ exact solution with **zero** static compression excess for every finite $`\eta`$. As $`n \to \infty`$, coarse measures converge to $`\int_0^1\!\!\int_0^1 H(X_\eta(a), b)\,da\,db`$ with $`O_H(L^{-2})`$ error, first harmonic $`C_n(\eta) \to C(\eta) = \int_0^1\cos(2\pi a - \eta\sin 2\pi a)\,da`$ ($`C'(\eta) > 0`$), and the kinetic rate cost saturates the lower bound for the adapted weight $`H' = \psi(r_x) = -\sin(2\pi X_\eta^{-1}(r_x))/(2\pi)`$:
   ```math
   \frac{K_{\mathrm{rel}}}{M} = I_n(\eta)\dot\eta^2 \longrightarrow \frac{\dot\eta^2}{8\pi^2} = \lim_{n\to\infty}\frac{A_H^2}{V_H}.
   ```
4. *(Frozen-stretch shear penalty and equal-budget opposite curvature.)* Literally stretching the undeformed profile $`N^{\mathrm{f}}(x, y) = N_0(L X_\eta^{-1}(x/L), y)`$ achieves the identical coarse limit density yet pays strictly positive static shear excess $`\mathcal{G}_{\mathrm{f}}/(LM) = \frac{1}{M}\int d_*(s - 1)^2[\sqrt{(1 + d_*)(1 + s^2 d_*)} + 1 + s d_*]^{-1}\,dx\,dy \to \frac{\eta^2}{4}\frac{\overline{d_*/(1 + d_*)}}{\overline{d_*}} + O(\eta^3) > 0`$ ($`s = (1 - \eta\cos 2\pi a)^{-1}`$). Releasing the shape via $`s_n(\eta_\pm(\tau)) = \pm d_0(1 - \cos 2\pi\tau)`$ ($`ds_n/d\eta = \sqrt{I_n(\eta)}`$) with identical shift $`Y_n(\tau)`$ and rotation $`\theta(u)`$ yields two exact solutions with identical period budgets $`E, P, Q = 0`$, identical section-by-section kinetic splits, and identical $`(N, \Pi)`$ on $`z = 0, t = 0`$, yet strictly opposite temporal curvatures $`\frac{d^2}{dt^2}\lvert C_n\rvert\rvert_0 = \pm\frac{4\pi^2 d_0}{L^2}C'_n(\eta_*)/\sqrt{I_n(\eta_*)}`$, which reflect pre-encoded longitudinal data rather than a restoring force.

**Theorem 2.2 (Pointwise Causal Area Bound and Neighbour-Free Co-Moving Drift Ceiling).**
Dropping all symmetry and conformality hypotheses, let $`J_\beta = (-F_{ty}, F_{tx})`$ and $`B_\perp = (F_{yz}, F_{zx})`$ ($`F_{\mu\nu} = N\cdot(\partial_\mu N\times\partial_\nu N)`$) and $`\Delta_\pm = e - S_z \mp \beta \ge 0`$. Using future-causal currents $`D_\pm^\mu = -(T^{\mu\nu} \pm \mathsf{B}^{\mu\nu})k_\nu`$ ($`k = (1, 0, 0, 1)`$, $`\mathsf{B}^{\mu\nu} = \frac{1}{2}\epsilon^{\mu\nu\rho\sigma}F_{\rho\sigma}`$ with $`\epsilon^{0123} = 1`$), every smooth $`D > 0`$ map satisfies pointwise
```math
\lvert J_\beta + B_\perp\rvert^2 \le \Delta_+\Delta_- = (e - S_z)^2 - \beta^2,
```
with sharp constant `1` (ratio $`1/(1 + d'^2) \to 1`$ on reverse waves $`N(x - d(t + z), y)`$). Consequently, for any smooth periodic probe $`\Psi(r, \zeta)`$ on $`[0, L]^3`$ with $`C_\Psi(t) = \frac{1}{LM}\int \Psi((x, y)/L, (z - t)/L)\,\beta\,d^3x`$ and global excess ratio $`\gamma = \mathcal{G}/(LM)`$,
```math
\lvert C_\Psi(t) - C_\Psi(0)\rvert \le \frac{\lvert t\rvert}{L}\lVert\nabla_r\Psi\rVert_\infty\sqrt{\gamma(2 + \gamma)}.
```
This rules out $`O(1)`$ spontaneous coarse reorganization within one period $`L`$ at small $`\gamma`$, without asserting restoring forces or pointwise stability of fine gradients. $`\square`$

### 2.2 Tier II — Verified Numerical Certificates (Package 414 `raw/data.json`, Tables 1–4)

All `8` `jets`, both `columns` (`64, 128`), the coarse `lattice(n = 4, res = 32)` quadrature, and all analytic limit integrals are recomputed independently from scratch in pure Python stdlib.

**Table 1 (Package 414 — Local Causal Area Bound $`\lvert J_\beta + B_\perp\rvert^2 \le \Delta_+\Delta_-`$ Across Eight Derivative Jets (`jets`)).**
*Cases `1–2` are generic oblique jets, Cases `3–5` are forward holomorphic waves ($`p = 1, 0.1, 0.01`$, giving exact zero for $`\lvert J_\beta + B_\perp\rvert^2`$ whereas the wrong sign $`\lvert J_\beta - B_\perp\rvert^2 = 4p^2`$ reaches `4`; Case `5`'s tiny negative values $`\Delta_+ = -2.220446049\times 10^{-16}`$ and $`\Delta_+\Delta_- = -4.440892099\times 10^{-16}`$ are IEEE-754 float64 roundoff around exact zero), and Cases `6–8` are reverse waves approaching local sharpness with ratio $`\lvert J_\beta + B_\perp\rvert^2/(\Delta_+\Delta_-) = 1/(1 + p^2)`$ equal to `0.5`, `0.9900990099`, and `0.99990001`. Audit maxima (`packet_414/raw/data.json`): `metric` $`\le 2.221 \times 10^{-16}`$, `bound violation` $`\le 4.441 \times 10^{-16}`$, `forward gap` $`\le 2.221 \times 10^{-16}`$, `forward current` `0` (exact), `wrong sign` `0` (exact), `reverse gap` $`\le 2.441 \times 10^{-16}`$, `reverse ratio` $`\le 1.221 \times 10^{-12}`$.*

| Case | $`D`$ | $`\Delta_+`$ | $`\Delta_-`$ | $`\lvert J_\beta + B_\perp\rvert^2`$ | $`\lvert J_\beta - B_\perp\rvert^2`$ | $`\Delta_+\Delta_-`$ |
|---:|---:|---:|---:|---:|---:|---:|
| `1` | `2.18208` | `0.3694337378` | `1.213433738` | `0.33970576` | `0.01560976` | `0.4482833614` |
| `2` | `3.07768899` | `1.485513905` | `0.1015139052` | `0.05866084` | `0.65009764` | `0.1508003177` |
| `3` | `4` | `0` | `2` | `0` | `4` | `0` |
| `4` | `4` | `2.220446049e-16` | `2` | `0` | `0.04` | `4.440892099e-16` |
| `5` | `4` | `-2.220446049e-16` | `2` | `0` | `0.0004` | `-4.440892099e-16` |
| `6` | `4` | `2` | `4` | `4` | `0` | `8` |
| `7` | `4` | `0.02` | `2.02` | `0.04` | `0` | `0.0404` |
| `8` | `4` | `0.0002` | `2.0002` | `0.0004` | `0` | `0.00040004` |

**Table 2 (Package 414 — Relaxed vs. Frozen Transverse Compression at $`\eta = 0.25`$ Across $`n = 4..32`$ and `32, 64` Nodes per Cell (`rows`)).**
*For the relaxed holomorphic array ($`b = 1/256`$), static excess $`\mathcal{G}/(LM) = 0`$ identically at every $`n`$, whereas literal frozen stretching of the same coarse density pays positive shear cost $`\mathcal{G}_{\mathrm{f}}/(LM) \approx 0.0002299582892`$; both harmonics converge toward $`C(0.25) = \int_0^1 \cos(2\pi a - 0.25\sin 2\pi a)\,da \approx 0.1240259773`$. Audit maxima (`packet_414/raw/data.json`): `pole sum 64` $`\le 5.777 \times 10^{-8}`$, `pole derivative 64` $`\le 2.555 \times 10^{-10}`$, `pole sum 128` $`\le 3.668 \times 10^{-9}`$, `pole derivative 128` $`\le 4.638 \times 10^{-12}`$, `mass 32` $`\le 1.780 \times 10^{-8}`$, `mass 64` $`\le 2.221 \times 10^{-16}`$, `grid mass` $`\le 1.780 \times 10^{-8}`$, `grid C` $`\le 2.415 \times 10^{-9}`$, `grid Cf` $`\le 2.487 \times 10^{-9}`$, `grid frozen` $`\le 3.183 \times 10^{-9}`$, `grid j` $`\le 2.324 \times 10^{-10}`$, `limit C` $`\le 8.290 \times 10^{-5}`$.*

| $`n`$ | Nodes / $`\ell`$ | Area / $`M`$ | $`C_n`$ | Frozen $`C`$ | Frozen $`\mathcal{G}_{\mathrm{f}}/(LM)`$ | $`j_n`$ |
|---:|---:|---:|---:|---:|---:|---:|
| `4` | `32` | `1.000000018` | `0.1184786624` | `0.123881572` | `0.0002298864374` | `0.004323741832` |
| `4` | `64` | `1` | `0.1184786604` | `0.1238815695` | `0.0002298835155` | `0.0043237416` |
| `8` | `32` | `1.000000016` | `0.1227037237` | `0.1240259798` | `0.0002299614709` | `0.004319519916` |
| `8` | `64` | `1` | `0.1227037213` | `0.1240259773` | `0.0002299582889` | `0.004319519727` |
| `16` | `32` | `1.000000015` | `0.1236945913` | `0.1240259798` | `0.0002299614712` | `0.004318524684` |
| `16` | `64` | `1` | `0.1236945913` | `0.1240259773` | `0.0002299582892` | `0.004318524549` |
| `32` | `32` | `1.000000016` | `0.1239430796` | `0.1240259798` | `0.0002299614712` | `0.004318251276` |
| `32` | `64` | `1` | `0.1239430795` | `0.1240259773` | `0.0002299582892` | `0.004318251124` |

**Table 3 (Package 414 — Unit Compression-Rate Cost $`I_n`$, Sharp Lower Bound $`A_H^2/V_H`$, and Harmonic Derivative $`C'_n`$ on Finest `64`-Node Grid (`rows`)).**
*Both $`I_n`$ and the adapted-probe lower bound $`A_H^2/V_H`$ converge monotonically toward the exact continuum limit $`1/(8\pi^2) \approx 0.01266514796`$, with the gap shrinking from `0.001194010253` ($`n = 4`$) to `1.927220193e-05` ($`n = 32`$). Audit maxima (`packet_414/raw/data.json`): `orthogonal` $`\le 8.835 \times 10^{-18}`$, `bound` `0` (exact), `sign size` `0` (exact), `grid I` $`\le 2.161 \times 10^{-10}`$, `grid rate` $`\le 2.072 \times 10^{-10}`$, `grid var` $`\le 2.263 \times 10^{-10}`$, `grid bound` $`\le 2.057 \times 10^{-10}`$, `grid C1` $`\le 8.058 \times 10^{-9}`$, `grid curvature` $`\le 3.639 \times 10^{-8}`$, `derivative` $`\le 5.997 \times 10^{-8}`$, `extrapolation` $`\le 4.441 \times 10^{-15}`$, `limit I` $`\le 2.167 \times 10^{-7}`$, `limit bound` $`\le 1.949 \times 10^{-5}`$, `limit slope` $`\le 3.260 \times 10^{-4}`$.*

| $`n`$ | $`I_n`$ | Bound $`A_H^2/V_H`$ | $`I_n - A_H^2/V_H`$ | $`C'_n`$ | $`C'_n/\sqrt{I_n}`$ |
|---:|---:|---:|---:|---:|---:|
| `4` | `0.01266090323` | `0.01146689298` | `0.001194010253` | `0.4640099523` | `4.1237749` |
| `8` | `0.01266225666` | `0.0123567805` | `0.0003054761621` | `0.483132497` | `4.293492358` |
| `16` | `0.01266431296` | `0.01258736584` | `7.694712281e-05` | `0.4870291429` | `4.327769602` |
| `32` | `0.01266493127` | `0.01264565907` | `1.927220193e-05` | `0.4880061154` | `4.336345183` |

**Table 4 (Package 414 — Matched-Budget Combined Section Velocities ($`K/M = 0.0896`$) With Opposite Compression Rates (`rows`)).**
*At fixed total kinetic budget $`K/M = 0.0896`$ (combining shift speed `0.16`, rotational speed `0.24`, and compression speed `0.08`), the two branches share all section budgets identically yet drive $`dC_n/d\tau`$ in opposite directions (`-0.3469076146` vs. `+0.3469076146` at $`n = 32`$). Audit maxima (`packet_414/raw/data.json`): `budget` $`\le 4.556 \times 10^{-10}`$, `joint budget` $`\le 1.388 \times 10^{-17}`$, `joint rate` $`\le 5.552 \times 10^{-17}`$, `direction` $`\le 5.552 \times 10^{-17}`$.*

| $`n`$ | $`K_-/M`$ | $`K_+/M`$ | Rate $`dC_-/d\tau`$ | Rate $`dC_+/d\tau`$ |
|---:|---:|---:|---:|---:|
| `4` | `0.0896` | `0.0896` | `-0.329901992` | `0.329901992` |
| `8` | `0.0896` | `0.0896` | `-0.3434793887` | `0.3434793887` |
| `16` | `0.0896` | `0.0896` | `-0.3462215682` | `0.3462215682` |
| `32` | `0.0896` | `0.0896` | `-0.3469076146` | `0.3469076146` |

---

<a id="p415"></a>
## 3. Package 415: Relative Hopf Integer, Boundary-Wall Transfer Law, and Flux-Free Pair Birth

### 3.1 Tier I — Exact Continuum Theorems (Package 415 `INDEX.md`, `WALL.md`, `PASS.md`, `BIRTH.md`, `LIMIT.md`, `REJECTED.md`)

Given two smooth open-space histories $`N`$ and $`n`$ of the single unmodified action $`\mathcal{L}_0`$ compared in a shared spatial and target frame on an oriented three-ball $`X`$ with smooth (or smoothly rounded) boundary $`\partial X`$, impose **only** the antipodal boundary clearance $`1 + N\cdot n > 0`$ on $`\partial X`$. Doubling $`X`$ via short normalized geodesics $`(1 - s)N + sn`$ on $`\partial X`$ defines the signed relative Hopf integer $`I(N, n; X) \in \mathbb{Z}`$. Lifting $`N, n`$ on the contractible ball to unit spinors $`Z, Y : X \to S^3 \subset \mathbb{C}^2`$ ($`P(Z)_1 + i P(Z)_2 = 2\bar Z_1 Z_2`$, $`P(Z)_3 = \lvert Z_1\rvert^2 - \lvert Z_2\rvert^2`$), set $`s = \bar Y_1 Z_1 + \bar Y_2 Z_2`$ and $`q = Y_1 Z_2 - Y_2 Z_1`$ ($`\lvert s\rvert^2 + \lvert q\rvert^2 = 1`$, $`\lvert s\rvert^2 = (1 + n\cdot N)/2`$).

**Theorem 3.1 (Doubling-Free Relative Hopf Formula and Lateral-Wall Transfer Law).**
1. *(Intrinsic ball formula.)* For regular antipodal curves $`C \subset \{s = 0\} = \{N = -n\}`$ oriented so that $`(\mathrm{Re}\,s, \mathrm{Im}\,s, \dot C)`$ matches $`dx\wedge dy\wedge dz`$, and any oriented spanning surface $`D \subset X`$ with $`\partial D = C`$,
   ```math
   I(N, n; X) = \sum_{C \subset \{s = 0\}} \frac{1}{2\pi}\oint_C d\arg q = \frac{1}{4\pi}\int_D (N^*\omega + n^*\omega) = D\cdot\{N = n\}.
   ```
   Swapping $`(N, n)`$ or reversing spatial orientation reverses the sign of $`I`$; a simultaneous target reflection of both maps leaves $`I`$ unchanged; and splitting $`X`$ along internal cuts satisfying $`1 + N\cdot n > 0`$ is strictly additive (unlike cutting a single equipped fibre in Paper LXXXIII / Package `310`).
2. *(Boundary-only transfer law.)* On a moving ball history with lateral cylinder $`\mathcal{S} \simeq [t_0, t_1]\times S^2`$ oriented by time followed by outward boundary normal, assuming $`1 + N\cdot n > 0`$ at both endpoints $`t_0, t_1`$ (allowing arbitrary interior crossings in between), the curves $`C_- = \{N = -n\}`$ and $`C_+ = \{N = n\}`$ on $`\mathcal{S}`$ with any spanning chain $`D_- \subset \mathcal{S}`$ ($`\partial D_- = C_-`$) determine the exact integer jump solely from boundary data:
   ```math
   I_1 - I_0 = \sum_{C \subset C_-}\frac{1}{2\pi}\oint_C d\arg q = \frac{1}{4\pi}\int_{D_-} (N^*\omega + n^*\omega) = D_-\cdot C_+.
   ```
   Excluding either $`C_-`$ or $`C_+`$ everywhere on $`\mathcal{S}`$ forces $`I_1 = I_0`$. However, $`C_-`$ alone (even with orientation) does not fix the sign without $`q`$-winding or $`C_+`$, and boundary data alone never fix the absolute initial value $`I_0`$.

**Theorem 3.2 (Flux-Free Relative Pair Birth, Frame Dependence, No Scale-Free Energy Floor, and Non-Additivity).**
1. *(Free pair birth with zero crossing fluxes.)* On open $`\mathbb{R}^{1,3}`$, taking $`f(r) = 2\arctan r`$ with the radial and axial cutoffs of `packet_415/PASS.md`, $`\Theta(z) = \frac{3\pi}{8} + \frac{\pi}{8}[F(z) - F(z - 4)]`$, $`b(z) = v[F(z) - F(z - 4)]`$ ($`0 < v < 1`$, $`F(0) = 1, F''(0) < 0`$), with $`F`$ a smooth even bump supported on $`[-1,1]`$ and strictly decreasing on $`[0,1]`$, longitudes $`m\varphi + \sigma\Theta(z)`$, and initial velocities $`V = \sigma b(z) e_3\times N_\sigma`$ ($`m, \sigma = \pm 1`$), both initial data sets satisfy $`D \ge 1 - v^2 > 0`$, equal total energy $`E`$, exact $`P = J = Q = 0`$, and individual Hopf degrees $`H(N_+) = H(N_-) = 0`$. The unmodified construction gives a local statement near the inner event. For the global absence assertion below, replace $`\Theta(z)`$ in the longitude by $`\Theta(z)-(\pi/8)d(r)`$, where $`d`$ rises smoothly from zero at $`r=2`$ to one at $`r=4`$ and is constant outside that annulus. This excludes the outer event while preserving the initial bounds and cancellations (`LIMIT.md`). Local strict hyperbolicity produces a common smooth solution on $`(-a_*, a_*)`$: for $`t < 0`$, **no antipodal points exist anywhere** ($`I_{\mathrm{left}} = I_{\mathrm{right}} = 0`$), whereas for small $`t > 0`$ two simple rings emerge at $`z_\pm(t) = \pm\sqrt{vt/\kappa} + O(t^{3/2})`$ ($`\kappa = -\pi F''(0)/16 > 0`$), producing $`(0, 0) \to (-m, +m)`$ across $`z = 0`$ while $`z`$-parity enforces pointwise $`S_z \equiv 0`$ and $`\mathbf{j}_z \equiv 0`$ on the entire dividing plane $`z = 0`$ (persisting under $`z`$-even axisymmetric-breaking perturbations $`f \mapsto f + \varepsilon\chi(r)\cos 2\varphi`$).
2. *(Frame necessity, zero energy floor, sparse blindness, and three-map non-additivity.)* Globally rotating $`N_-`$ by $`\pi`$ around $`e_3`$ leaves both individual mechanical histories and axial currents pointwise identical yet removes all antipodal rings ($`I \equiv 0`$). Subtracting the radial phase correction $`(\pi/8)d(r)`$ isolates the inner birth globally, and rescaling spatial arguments $`x \mapsto x/\rho`$ at fixed velocity $`v`$ yields $`E = O(\rho) \to 0`$ with $`D(0)\ge 1-v^2`$ (no universal positive energy floor without scale, and any finite set of fixed boundary sensors misses the birth at small $`\rho`$). Finally, three mutually clear maps on $`r \le 2, z \in [0, 1]`$ with longitudes $`\varphi + j b(z)`$ ($`j = 0, 1, 2`$, $`b \in [\pi/12, 2\pi/3]`$) satisfy $`I(2, 1) = I(1, 0) = 0`$ yet $`I(2, 0) = -1`$, proving pairwise $`I`$ is not a difference of single-map absolute integers in general. A common continuous open hemisphere on the boundary suffices for additivity. $`\square`$

### 3.2 Tier II — Verified Numerical Certificates (Package 415 `raw/data.json`, Tables 5–8)

All `28` `trace` rows (`n = 32, 64`) and all `15` coarse `slices` rows (`n = 24`) are recomputed independently from scratch in pure Python stdlib; `n = 48, 80` slices are audited directly against `raw/data.json`.

**Table 5 (Package 415 — Relative Hopf Indices $`(I_{\mathrm{left}}, I_{\mathrm{right}})`$ on Non-Contact Slices ($`t \neq 0`$, Finest `64`-Point Grid, `trace`)).**
*Both the passing-pair family (`pass`) and the flux-free birth jet (`jet`) transition from $`(0, 0)`$ at $`t < 0`$ to $`(-m, m)`$ at $`t > 0`$ with positive boundary gap $`\lvert s\rvert > 0`$; rotating the second map by $`\pi`$ preserves both individual mechanical histories while keeping $`\min\lvert s\rvert > 0.7`$ and eliminating all antipodal events. Audit maxima (`packet_415/raw/data.json`): `volume` $`\le 2.221 \times 10^{-16}`$, `position` $`\le 3.352 \times 10^{-15}`$, `index` $`\le 2.221 \times 10^{-16}`$, `swap sign` $`\le 2.221 \times 10^{-16}`$, `swap s` $`\le 2.641 \times 10^{-17}`$, `anti` $`\le 2.795 \times 10^{-16}`$.*

| Family | $`m`$ | $`t`$ | Cut Gap $`\lvert s\rvert`$ | $`I_{\mathrm{left}}`$ | $`I_{\mathrm{right}}`$ | Rotated Min $`\lvert s\rvert`$ |
|---|---:|---:|---:|---:|---:|---:|
| `pass` | `-1` | `-0.25` | `0.3131143805` | `0` | `0` | `0.7071067812` |
| `pass` | `1` | `-0.25` | `0.3131143805` | `0` | `0` | `0.7071067812` |
| `pass` | `-1` | `0.25` | `0.3131143805` | `1` | `-1` | `0.7071067812` |
| `pass` | `1` | `0.25` | `0.3131143805` | `-1` | `1` | `0.7071067812` |
| `jet` | `-1` | `-0.005` | `0.001999998667` | `0` | `0` | `0.9238795325` |
| `jet` | `1` | `-0.005` | `0.001999998667` | `0` | `0` | `0.9238795325` |
| `jet` | `-1` | `0.005` | `0.001999998667` | `1` | `-1` | `0.9238795325` |
| `jet` | `1` | `0.005` | `0.001999998667` | `-1` | `1` | `0.9238795325` |
| `jet` | `-1` | `0.00125` | `0.0004999999792` | `1` | `-1` | `0.9238795325` |
| `jet` | `1` | `0.00125` | `0.0004999999792` | `-1` | `1` | `0.9238795325` |

**Table 6 (Package 415 — Contact-Slice Wall Index vs. Disk-Area Control at $`t = 0`$ (Finest `64`-Point Grid, `trace`)).**
*At the contact instant $`t = 0`$, individual half-volume indices are undefined (gap $`\lvert s\rvert \approx 6.123234 \times 10^{-17}`$), while the lateral-wall loop index and independent disk-area integral agree to $`-m`$. Audit maxima (`packet_415/raw/data.json`): `disk` $`\le 2.665 \times 10^{-15}`$, `wall index` $`\le 2.221 \times 10^{-16}`$, `wall vs disk` $`\le 2.443 \times 10^{-15}`$, `contact` $`\le 6.124 \times 10^{-17}`$, `gap jet` $`\le 1.163 \times 10^{-16}`$.*

| Family | $`m`$ | Cut Gap $`\lvert s\rvert`$ | Left Wall Index | Disk Control | Wall Jacobian |
|---|---:|---:|---:|---:|---:|
| `pass` | `-1` | `6.123233996e-17` | `1` | `1` | `1.30151289` |
| `pass` | `1` | `6.123233996e-17` | `-1` | `-1` | `1.30151289` |
| `jet` | `-1` | `6.123233996e-17` | `1` | `1` | `0.4` |
| `jet` | `1` | `6.123233996e-17` | `-1` | `-1` | `0.4` |

**Table 7 (Package 415 — Positive Emerging Antipodal Ring of the Birth Jet ($`v = 0.4, m = 1, n = 64`$, `trace`)).**
*Positive axial ring positions follow $`z_+(t) = \sqrt{vt/\kappa} + O(t^{3/2})`$ ($`\kappa = \pi/8`$, relative error `0.00379691` at $`t = 0.005`$ and `0.000953497` at $`t = 0.00125`$), while swapping the two histories reverses the ring index from `+1` to `-1`. Audit maxima (`packet_415/raw/data.json`): `derivative` $`\le 5.460 \times 10^{-11}`$, `derivative grid` $`\le 5.326 \times 10^{-9}`$, `jet scaling 0.005` $`\le 3.797 \times 10^{-3}`$, `jet scaling 0.00125` $`\le 9.535 \times 10^{-4}`$.*

| $`t`$ | Root $`z_+`$ | Jacobian | Ring Index | Swapped Index |
|---:|---:|---:|---:|---:|
| `0.005` | `0.07109399859` | `-0.05640584548` | `1` | `-1` |
| `0.00125` | `0.03564845919` | `-0.02806953128` | `1` | `-1` |

**Table 8 (Package 415 — Compact Cauchy-Slice Budgets ($`m = \sigma = 1`$) Across Scales $`\rho = 1..1/64`$ and Quadratures `24, 48, 80` (`slices`)).**
*Total energy scales linearly as $`E = O(\rho)`$ (dropping from `1487.266587` at $`\rho = 1`$ to `8.53262393` at $`\rho = 0.015625`$ on `80` nodes) with $`D \ge 0.84`$ everywhere, exact zero total $`P, J, Q`$, exact zero normal energy and charge fluxes on $`z = 0`$, and substantial single-cap charge $`Q_3 \approx 32.53486794`$ (`Unmodified`, `n = 80`) cancelled by the remote partner cap. Audit maxima (`packet_415/raw/data.json`): `Q` $`\le 1.283 \times 10^{-15}`$, `P` $`\le 9.666 \times 10^{-16}`$, `J` $`\le 1.283 \times 10^{-15}`$, `flow` $`\le 1.268 \times 10^{-14}`$, `wall` `0` (exact), `error` `0` (exact), `energy match` `0` (exact), `layer sign` `0` (exact), `grid E 48` $`\le 5.025 \times 10^{-5}`$, `grid layer 48` $`\le 9.427 \times 10^{-5}`$, `grid E 80` $`\le 2.167 \times 10^{-5}`$, `grid layer 80` $`\le 3.775 \times 10^{-5}`$.*

| Variant | $`\rho`$ | Nodes $`n`$ | $`E`$ | First-Cap $`Q_3`$ | Total $`Q_3`$ | $`P_z`$ | Node Min $`D`$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| `Unmodified` | `1` | `24` | `1477.292714` | `32.53487791` | `5.853896447e-16` | `3.480140743e-16` | `0.9880384607` |
| `Outer Cutoff` | `1` | `24` | `1487.272597` | `32.46816846` | `7.519230984e-16` | `3.488814361e-16` | `0.9880384607` |
| `Outer Cutoff` | `0.25` | `24` | `181.6499548` | `0.9705802221` | `-4.665603729e-18` | `9.599280793e-17` | `1` |
| `Outer Cutoff` | `0.0625` | `24` | `35.27254811` | `0.01944939768` | `5.27221427e-19` | `7.954924813e-18` | `1` |
| `Outer Cutoff` | `0.015625` | `24` | `8.532867835` | `0.0003145559821` | `1.359591265e-20` | `5.756985003e-19` | `1` |
| `Unmodified` | `1` | `48` | `1477.286705` | `32.53486793` | `-7.312130502e-16` | `-5.68094658e-17` | `0.9786324661` |
| `Outer Cutoff` | `1` | `48` | `1487.266585` | `32.46815847` | `-6.201907477e-16` | `-6.814615476e-17` | `0.9786324661` |
| `Outer Cutoff` | `0.25` | `48` | `181.6556984` | `0.9705955142` | `-2.926340014e-18` | `-8.709875911e-18` | `1` |
| `Outer Cutoff` | `0.0625` | `48` | `35.27271632` | `0.01944952393` | `-3.875109559e-19` | `-1.362183345e-18` | `1` |
| `Outer Cutoff` | `0.015625` | `48` | `8.53243908` | `0.0003145263312` | `-8.743221526e-21` | `-1.275221499e-19` | `1` |
| `Unmodified` | `1` | `80` | `1477.286707` | `32.53486794` | `-1.282578983e-15` | `-9.619863553e-16` | `0.9786393777` |
| `Outer Cutoff` | `1` | `80` | `1487.266587` | `32.46815848` | `-1.254823407e-15` | `-9.665942145e-16` | `0.9786393777` |
| `Outer Cutoff` | `0.25` | `80` | `181.6556778` | `0.97059545` | `-2.996418756e-17` | `-3.696563179e-17` | `1` |
| `Outer Cutoff` | `0.0625` | `80` | `35.27286995` | `0.01944965779` | `-1.106389638e-18` | `-3.612751965e-18` | `1` |
| `Outer Cutoff` | `0.015625` | `80` | `8.53262393` | `0.0003145382019` | `-2.778740077e-20` | `-2.029718212e-19` | `1` |

---

<a id="p416"></a>
## 4. Package 416: Causal Graph-Cone Transport, Rotor Work Bounds, Sharp Contact Time, and Pre-Birth Disk-Stack Cost

### 4.1 Tier I — Exact Continuum Theorems (Package 416 `CONE.md`, `PAST.md`, `STACK.md`, `SHARP.md`, `TIME.md`, `REJECTED.md`)

Fix an equatorial rotor background $`N_\infty(t) = (\cos at, \sin at, 0)`$ with $`0 \le a < 1`$ (including quiet vacuum $`a = 0`$), $`c = \sqrt{1 - a^2}`$, $`A = a e_3\times N`$, $`\ell = \sqrt{1 - \lvert A\rvert^2} \ge c`$, and conserved rotor-co-rotating work and flux

```math
w = h - A\cdot\Pi - c \ge \sqrt{\det(C - A A^\top)} - c \ge \lvert B\rvert + \ell - c \ge 0, \qquad J = -G^\top\Lambda(V - A), \qquad \partial_t w + \mathrm{div}\,J = 0.
```

Set $`R = V - A`$, $`Y = wV + GJ`$, $`w_* = w + c - \ell`$, and define the product metric $`d_\times((x, N), (y, n))^2 = \lvert x - y\rvert^2 + \arccos^2(N\cdot n)`$ together with the graph measure $`\mu_t`$ weighted by $`w(t, x)\,d^3x`$.

**Theorem 4.1 (Dual Sum-of-Squares Cone Identities, Measure Transport, and Sharp First-Contact Time).**
1. *(Two exact non-additive causal bounds.)* On every admissible $`D > 0`$ derivative jet,
   ```math
   \lvert J\rvert^2 + \lvert Y\rvert^2 \le w^2, \qquad \lvert J\rvert^2 + \lvert B\rvert^2 \le w_*^2 \le w^2, \qquad w - U\cdot J \ge \sqrt{1 - \lvert U\rvert^2}\,\lvert B\rvert \quad (\lvert U\rvert < 1),
   ```
   proved by explicit exact nonnegative sum-of-squares identities for $`w^2 - \lvert J\rvert^2 - \lvert Y\rvert^2`$ and $`w_*^2 - \lvert J\rvert^2 - \lvert B\rvert^2`$. The two additives cannot be combined: at an equatorial jet with $`GG^\top = \lambda(I_2 - AA^\top)`$ and $`V = A`$, $`J = 0`$, $`w = \lvert B\rvert = \lambda c`$, and $`\lvert Y\rvert = aw`$, giving excess $`a^2 w^2 > 0`$ for every $`a > 0`$. On the exact equatorial wave $`\phi = at + f(x - ct)`$ ($`p = f', c + ap > 0`$), $`w = p^2/(c + ap)`$, $`J_x = cw`$, $`Y = wA`$ saturate the unit graph cone while naive energy subtraction $`h - h_\infty = (p^2 - ap/c)/(c + ap)`$ turns strictly negative for $`0 < p < a/c`$.
2. *(Graph-cone measure transport, contact time, and displacement-area ceiling.)* Regularizing $`(w, J)`$ by $`\varepsilon(h, S)`$ and taking $`\varepsilon \downarrow 0`$ proves for every closed bounded $`K \subset \mathbb{R}^3 \times S^2`$ and interval $`T > 0`$:
   ```math
   \mu_T(K) \le \mu_0(K^{[T]}), \qquad \int_0^T dt \int_{\Omega_t} \lvert B\rvert\,dx \le \sqrt{T^2 - R^2}\int_{A_0} w(0, x)\,dx,
   ```
   whenever all visiting work labels undergo net displacement at least $`R \in [0, T]`$ from start to end. If two histories $`N, n`$ have initial antipodal gap $`\ge g > 0`$ on the domain of dependence and at least one is $`L`$-Lipschitz in angle, any antipodal contact at time $`T`$ requires
   ```math
   T \ge \frac{g}{2\sqrt{1 + L^2}}.
   ```
   This bound is sharp: exact affine equatorial pairs with longitude $`Lx + vt`$ for $`N`$ and longitude $`Lx + g - vt`$ for the antipode $`-n`$ ($`0 < v < \sqrt{1 + L^2}`$, smoothly cut off outside the cone for small $`g`$) attain $`T = g/(2v) \downarrow g/(2\sqrt{1 + L^2})`$ (violating the naive $`g/2`$ stationary bound for all $`v > 1`$, while carrying $`B = 0`$ and zero disk degree).

**Theorem 4.2 (Pre-Separation Disk-Stack Work Floor and Future-Collar Certificate).**
Let $`D_0`$ be an oriented disk at time $`T`$ with boundary $`C \subset \{N = -n\}`$ and glued-sphere degree $`k = \frac{1}{4\pi}\int_{D_0} (N^*\omega + n^*\omega)`$. For disjoint parallel translates $`D_s = D_0 + s e_z`$ over $`s \in I`$ with $`0\in I`$ of thickness $`l = \lvert I\rvert`$ ($`U = \bigcup_{s\in I} D_s`$), if the boundary arrows $`N`$ and $`-n`$ admit short geodesic collars over $`[t, T]`$ avoiding a closed target region $`\Gamma \subset S^2`$, then on every slice in $`[t, T]`$
```math
\mu_t^N(U\times\Gamma) + \mu_t^{-n}(U\times\Gamma) \ge l\lvert k\rvert\,\mathrm{area}(\Gamma),
```
and consequently the same sum must reside inside $`(U\times\Gamma)^{[t - t_0]}`$ at every earlier time $`t_0 \le t`$. On a future-slice collar with local Lipschitz constant $`L`$ around $`P(\varphi) = N(T, C(\varphi))`$, the single-slice condition $`L h_0 + \tau\sqrt{1 + L^2} < \delta < \pi/2`$ suffices to guarantee $`\Gamma`$ outside the $`\delta`$-collar of $`P`$ throughout $`[T - \tau, T]`$ and $`\lvert s\rvert \le h_0`$. The coefficient `1` is sharp on exact conformal columns $`f = 2\arctan((r/\rho)^j)`$ with $`j = \lvert m\rvert \ge 1`$, $`\phi_\pm = m\varphi \pm (\pi/2 + \varepsilon u/\rho)`$ as $`\varepsilon \downarrow 0`$, where $`E_{\mathrm{pair}}/l \to 4\pi\lvert m\rvert`$. Conversely, graph-cone transport alone is necessary but not sufficient for the PDE: spatially uniform motion along a small circle on $`S^2`$ obeys work conservation and both cones yet violates the Euler–Lagrange Noether-current law. $`\square`$

### 4.2 Tier II — Verified Numerical Certificates (Package 416 `raw/data.json`, Tables 9–12)

**100%** of Package `416` (`192` `points`, `4` `equal`, `8` `waves`, `5` `clocks`, `sources`, `24` `disks`, `3` `collar`) is recomputed independently from scratch in pure Python stdlib.

**Table 9 (Package 416 — Equatorial Saturation Wave ($`p = +0.15 c`$) on Rotor Backgrounds $`a = 0..0.99`$ (`waves`)).**
*Across all four rotor speeds, graph-transport speed equals unity while simple background energy subtraction $`h - h_\infty`$ turns strictly negative for every $`a > 0`$ (reaching `-0.9138132989` at $`a = 0.99`$), confirming that rotor-co-rotating work $`w = h - A\cdot\Pi - c > 0`$ is essential. Also covers all `192` derivative `points` and all `4` `equal` counterexamples proving $`\lvert J\rvert^2 + \lvert Y\rvert^2 + \lvert B\rvert^2 - w^2 = a^2 w^2 > 0`$ for $`a > 0`$. Audit maxima (`packet_416/raw/data.json`): `metric` $`\le 1.066 \times 10^{-14}`$, `one` $`\le 3.020 \times 10^{-14}`$, `two` $`\le 2.066 \times 10^{-14}`$, `raw cone` $`\le 3.020 \times 10^{-14}`$, `tilt` `0` (exact), `minimum` $`\le 2.776 \times 10^{-17}`$, `cone` `0` (exact), `equal area` $`\le 5.552 \times 10^{-16}`$, `equal work` $`\le 4.441 \times 10^{-16}`$, `rest` $`\le 2.221 \times 10^{-16}`$, `false sum` $`\le 1.888 \times 10^{-15}`$, `wave work` $`\le 1.133 \times 10^{-15}`$, `wave flux` $`\le 1.553 \times 10^{-16}`$, `wave charge` $`\le 5.418 \times 10^{-14}`$, `simple energy` $`\le 7.772 \times 10^{-16}`$, `unit speed` $`\le 6.440 \times 10^{-15}`$, `continuity` $`\le 9.204 \times 10^{-12}`$.*

| Rotor $`a`$ | Work $`w`$ | $`h - h_\infty`$ | Flux $`J_x`$ | Graph Speed |
|---:|---:|---:|---:|---:|
| `0` | `0.0225` | `0.0225` | `0.0225` | `1` |
| `0.3` | `0.0205393608` | `-0.0246020915` | `0.01959330144` | `1` |
| `0.8` | `0.01205357143` | `-0.1665178571` | `0.007232142857` | `1` |
| `0.99` | `0.002763618281` | `-0.9138132989` | `0.0003898563343` | `1` |

**Table 10 (Package 416 — Sharp First-Contact Time Bound $`T \ge g/(2\sqrt{1 + L^2})`$ at Gap $`g = 0.71`$ (`clocks`)).**
*Affine equatorial pairs with longitude $`Lx + vt`$ for $`N`$ and $`Lx + g - vt`$ for the antipode $`-n`$ approach the product-cone lower bound arbitrarily closely as $`v \uparrow \sqrt{1 + L^2}`$ (`0.08610875776` vs. `0.08610014689` at $`L = 4`$, `99.99%` of $`v_{\max}`$, far below the naive stationary bound $`g/2 = 0.355`$). Audit maxima (`packet_416/raw/data.json`): `minimum distance` $`\le 1.666 \times 10^{-16}`$, `position` $`\le 5.266 \times 10^{-9}`$, `contact` $`\le 1.943 \times 10^{-16}`$.*

| Slope $`L`$ | Optimal $`y - z`$ | Lower Bound | `80%` $`v_{\max}`$ | `99%` $`v_{\max}`$ | `99.99%` $`v_{\max}`$ |
|---:|---:|---:|---:|---:|---:|
| `0` | `3.079885766e-09` | `0.355` | `0.44375` | `0.3585858586` | `0.3550355036` |
| `0.5` | `0.284` | `0.3175216528` | `0.396902066` | `0.3207289422` | `0.3175534081` |
| `1` | `0.3550000053` | `0.2510229073` | `0.3137786342` | `0.2535584922` | `0.2510480121` |
| `2` | `0.284` | `0.1587608264` | `0.198451033` | `0.1603644711` | `0.1587767041` |
| `4` | `0.1670588211` | `0.08610014689` | `0.1076251836` | `0.08696984534` | `0.08610875776` |

**Table 11 (Package 416 — Pair Work per Unit Stack Thickness vs. Cap Floor $`2\lvert k\rvert\cdot 2\pi(1 - \sin\varepsilon)`$ (`disks`, $`N = 64`$)).**
*For every degree $`m \in \{-3, -1, 1, 2\}`$, tilt $`\varepsilon`$, and scale $`\rho`$, both the exact quiet conformal column and the $`a = 0.8`$ rotor Cauchy slice satisfy the cap lower bound and converge to the sharp coefficient $`4\pi\lvert m\rvert`$ (`12.56640095` and `12.56662012` vs. cap floor `12.53495472` at $`m = 1, \varepsilon = 0.0025, \rho = 1/64`$). Audit maxima (`packet_416/raw/data.json`): `degree` $`\le 3.553 \times 10^{-15}`$, `cap` $`\le 2.487 \times 10^{-14}`$, `quiet` $`\le 4.264 \times 10^{-14}`$, `grid quiet` $`\le 4.264 \times 10^{-14}`$, `grid live` $`\le 4.264 \times 10^{-14}`$, `reflect quiet` `0` (exact), `reflect live` `0` (exact).*

| $`m`$ | $`\varepsilon`$ | $`\rho`$ | Cap Floor | Quiet Column | Rotor Slice ($`a = 0.8`$) |
|---:|---:|---:|---:|---:|---:|
| `-3` | `0.0025` | `1` | `37.60486416` | `37.69912942` | `39.30170465` |
| `-3` | `0.0025` | `0.125` | `37.60486416` | `37.69912942` | `37.72432804` |
| `-3` | `0.0025` | `0.015625` | `37.60486416` | `37.69912942` | `37.69951454` |
| `-1` | `0.0025` | `1` | `12.53495472` | `12.56640095` | `13.42829455` |
| `-1` | `0.0025` | `0.125` | `12.53495472` | `12.56640095` | `12.58134871` |
| `-1` | `0.0025` | `0.015625` | `12.53495472` | `12.56640095` | `12.56662012` |
| `1` | `0.25` | `1` | `9.457400771` | `12.8697655` | `13.59936781` |
| `1` | `0.25` | `0.125` | `9.457400771` | `12.8697655` | `12.73211013` |
| `1` | `0.25` | `0.015625` | `9.457400771` | `12.8697655` | `12.7169436` |
| `1` | `0.025` | `1` | `12.25224407` | `12.56940456` | `13.43000047` |
| `1` | `0.025` | `0.125` | `12.25224407` | `12.56940456` | `12.58285476` |
| `1` | `0.025` | `0.015625` | `12.25224407` | `12.56940456` | `12.56812186` |
| `1` | `0.0025` | `1` | `12.53495472` | `12.56640095` | `13.42829455` |
| `1` | `0.0025` | `0.125` | `12.53495472` | `12.56640095` | `12.58134871` |
| `1` | `0.0025` | `0.015625` | `12.53495472` | `12.56640095` | `12.56662012` |
| `2` | `0.0025` | `1` | `25.06990944` | `25.13276364` | `26.4714713` |
| `2` | `0.0025` | `0.125` | `25.06990944` | `25.13276364` | `25.15408269` |
| `2` | `0.0025` | `0.015625` | `25.06990944` | `25.13276364` | `25.13308584` |

**Table 12 (Package 416 — Future-Collar Certificate on Package 415 Birth Data at $`\delta = 0.3, L = 4`$ (`collar`)).**
*Conditional on existence of a smooth evolution over $`[-\tau, 0]`$, the first two windows pass $`4h_0 + \sqrt{17}\,\tau < 0.3`$ and certify prior pair work at least `0.7082203338` and `0.3541101669` (Table 12 displays nearest values) before any antipodal ring exists; the third row (`0.324924225 >= 0.3`) fails the collar inequality so the test is silent (column `5` records the nominal formula $`8\pi h_0(1 - \sin 0.3)`$ only). Audit maxima (`packet_416/raw/data.json`): `collar` $`\le 2.776 \times 10^{-17}`$, `price` `0` (exact).*

| Outcome | Half-Thickness $`h_0`$ | Window $`\tau`$ | Angular Bound | Nominal Cap Formula |
|---|---:|---:|---:|---:|
| `Certified` | `0.04` | `0.02` | `0.2424621125` | `0.7082203339` |
| `Certified` | `0.02` | `0.04` | `0.244924225` | `0.3541101669` |
| `Silent (>= 0.3)` | `0.04` | `0.04` | `0.324924225` | `0.7082203339` |

---

<a id="p417"></a>
## 5. Package 417: Constrained 13-Integral Cauchy Level Sets and Sharp Critical-Norm Loop Parity

### 5.1 Tier I — Exact Continuum Theorems (Package 417 `LAYER.md`, `SIGN.md`, `THRESHOLD.md`, `TINY.md`, `REJECTED.md`)

Consider smooth compactly supported Cauchy data $`(N, \Pi)`$ on $`\mathbb{R}^3`$ with fixed vacuum $`(e_3, 0)`$ outside a compact set (common compact support for each parametric family, no quotient by global rotations). Write $`A = \lvert G\rvert^2 + \lvert\Pi\rvert^2`$, $`L^2 = \lvert B\rvert^2 + \lvert S\rvert^2`$, $`h^2 = 1 + A + L^2`$, $`e = h - 1`$, and the thirteen canonical integrals

```math
\mathcal{I}(N, \Pi) = \int_{\mathbb{R}^3} (e,\, S,\, q,\, x\times S,\, x e)\,d^3x = (E,\, P,\, Q,\, J,\, K) \in \mathbb{R}^{13}, \qquad q = N\times\Pi.
```

**Theorem 5.1 (13-Integral Level-Set Homotopy Equivalence and Framed-Lift Parity).**
1. *(Exact boundary and weak homotopy equivalence.)* Each compact parameter family has a common compact support. For every nontrivial smooth compact datum, $`E > \lvert P\rvert`$ strictly ($`E = \lvert P\rvert > 0`$ forces $`B = 0`$ and vanishing transverse derivatives everywhere, hence vacuum by compact support). For every fixed target $`b = (E, P, Q, J, K)`$ with $`E > \lvert P\rvert`$, the inclusion of the constrained level set $`\mathcal{I}^{-1}(b)`$ into unconstrained smooth compact Cauchy data induces a bijection on components ($`H \in \mathbb{Z}`$) and isomorphisms on all homotopy groups $`\pi_k`$ in $`C^\infty`$ topology — proved by coordinate-momentum rescaling $`x \mapsto x/r, \Pi \mapsto \Pi/r`$ ($`r = \xi/(\xi + D_0)`$ with $`D_0 = \lvert f_E - E\rvert + \lvert f_P - P\rvert + \lvert f_Q - Q\rvert + \lvert f_J - J\rvert + \lvert f_K - K\rvert`$, $`\delta = 1 - r`$, giving $`g_r = r^3(\sqrt{1 + A/r^2 + L^2/r^4} - 1) \le r e`$ and positive normalized margin $`E - \lvert P\rvert - \xi > 0`$) coupled with a uniform remote rank-`13` exterior compensation map (extending Paper LXXX / Package `299`) that leaves points already on $`\mathcal{I}^{-1}(b)`$ strictly fixed.
2. *(Exact $`\mathbb{Z}_2`$ loop parity in every $`H`$.)* By Paper L (`178.2`), every Hopf sector $`H \in \mathbb{Z}`$ on $`\mathcal{I}^{-1}(b)`$ has exact fundamental group $`\pi_1 = \pi_4(S^2) = \mathbb{Z}_2`$. Lifting a smooth loop of compact data via the Hopf map to $`g : S^1 \times S^3 \to S^3`$ ($`g = 1`$ at infinity) and summing the $`\pi_1(SO(4)) = \mathbb{Z}_2`$ framing twist $`\tau(C)`$ over regular preimage circles $`C`$ yields the homotopy invariant
   ```math
   \nu = H + \sum_C (1 + \tau(C)) \pmod 2.
   ```
   A full $`2\pi`$ spatial rotation carries $`\nu = H \bmod 2`$; exchanging two identical degree-$`h_0`$ cores without individual spin carries $`\nu = h_0 \bmod 2`$, while adding one $`2\pi`$ core turn adds $`h_0 \bmod 2`$. In particular, at $`H = 0`$ (two $`+1`$ cores plus two $`-1`$ cores), pure exchange has $`\nu = 1`$ whereas exchange with one $`2\pi`$ turn has $`\nu = 0`$, while global rotation of the entire $`H = 0`$ configuration is contractible ($`\nu = 0`$). Every point on such a preparation loop launches a local free evolution, whereas an exact full-state return by a single nonzero compact free evolution is already excluded by Paper C / Package `395`.

**Theorem 5.2 (Exact Critical Continuity Threshold $`p = 3`$ and Fixed-Ball Constant-Budget Family).**
Keep smooth fixed-$`H`$, fixed-budget ($`\mathcal{I} = b`$) states with common compact support, varying only the parameter-continuity topology:
```math
N - e_3 \in W^{1,p}, \qquad \Pi \in L^p, \qquad (e, S, B, q) \in L^1 \qquad (1 \le p < \infty).
```
1. *(Critical preservation at $`p \ge 3`$.)* For every $`p \ge 3`$ (including the critical borderline $`p = 3`$ where $`W^{1,3} \not\hookrightarrow C^0`$), uniform $`L^3`$ Poincaré oscillation control on small balls guarantees mollified lengths $`> 1/2`$ uniformly across any compact family, yielding a continuous smoothing homotopy back to $`C^\infty`$ and preserving $`\pi_1 = \mathbb{Z}_2`$ (and every fixed smooth $`F`$ has a $`W^{1,3}`$-ball in which every loop has $`\nu = 0`$).
2. *(Universal collapse for $`1 \le p < 3`$.)* For every $`1 \le p < 3`$, placing fixed $`+H`$ and $`-H`$ templates at scales $`\delta`$ and $`r\delta`$ alongside the $`r`$-shrunk datum ($`\lVert\nabla N_s\rVert_p^p + \lVert\Pi_s\rVert_p^p = s^{3-p}(\lVert\nabla N\rVert_p^p + \lVert\Pi\rVert_p^p) \to 0`$) with remote budget compensation contracts **every** compact fixed-$`H`$, fixed-$`b`$ family to a single point (losing joint space-parameter continuity at $`r = 0`$). Explicitly, using $`g = \cos f(r) + \hat x\sin f(r)`$ ($`f(r) = \pi\,\mathrm{erfc}(r/\sqrt{1 - r^2})`$) for four cores at scale $`s \in (0, 1]`$ inside radius `7` plus a momentum shell $`\Pi = \lambda(s)\mu\psi(r)e_1`$ ($`\mu = \cos\vartheta`$, $`\psi(r) = \exp(1 - 1/[1 - (r - 6)^2])`$) on $`5 < r < 7`$ matching $`E_* = 4U(1) + 1`$ (with $`U(1)`$ the unit-scale single-core energy), two loops with identical endpoints, center tracks, $`H = 0`$, and all `13` integrals carry opposite smooth parities $`\nu = 1`$ vs. $`\nu = 0`$, converge to the single shell datum in every $`p < 3`$ norm as $`s \downarrow 0`$, yet retain strictly positive invariant $`\int\lvert\nabla N\rvert^3 > 0`$ for all $`s > 0`$. $`\square`$

### 5.2 Tier II — Verified Numerical Certificates (Package 417 `raw/data.json`, Tables 13–15)

All `6` `jets` rows, the rank-`13` `exterior` system, all `6` `frames` lifts, and the `N = 64` 2D Gauss–Legendre `profiles` quadrature are recomputed independently from scratch in pure Python stdlib; `N = 128` `profiles` is audited directly against `raw/data.json`.

**Table 13 (Package 417 — Coordinate-Momentum Rescaling Margin Approaching Fixed-Budget Level Set (`jets`, `exterior`)).**
*Across six steps $`t = 1..10^{-5}`$ toward the target 13-vector, the normalized energy-momentum margin strictly exceeds $`\xi`$ while the limiting 13-row exterior compensation matrix achieves full rank `13` with smallest positive quadratic weight `0.007921296296`. Audit maxima (`packet_417/raw/data.json`): `target` $`\le 1.111 \times 10^{-16}`$, `distance` $`\le 5.422 \times 10^{-20}`$, `margin` $`\le 9.715 \times 10^{-17}`$, `ratio` $`\le 1.111 \times 10^{-16}`$, `formula` $`\le 6.662 \times 10^{-16}`$, `derivative` $`\le 4.459 \times 10^{-11}`$, `restored` $`\le 1.388 \times 10^{-17}`$, `scaled` $`\le 1.111 \times 10^{-16}`$, `sum` $`\le 2.221 \times 10^{-16}`$, `matrix` $`\le 2.221 \times 10^{-16}`$.*

| Step $`t`$ | Scale $`r`$ | Margin $`\xi`$ | Normalized $`E - \lvert P\rvert`$ | Analytic $`dE_r/dr`$ |
|---:|---:|---:|---:|---:|
| `1` | `0.1106581289` | `0.7191093558` | `1.444217287` | `1.440638003` |
| `0.1` | `0.5829838543` | `0.8079491227` | `1.758347933` | `1.735963003` |
| `0.01` | `0.9335640797` | `0.8121224834` | `1.848827047` | `1.903222758` |
| `0.001` | `0.992927801` | `0.8114159815` | `1.860194914` | `1.923100675` |
| `0.0001` | `0.9992881593` | `0.8113127172` | `1.861358103` | `1.925100857` |
| `1e-05` | `0.9999287694` | `0.8113020124` | `1.861474688` | `1.92530096` |

**Table 14 (Package 417 — Fixed-Budget Four-Core + Outer-Shell Family ($`E_* = 160.3465781`$, $`N = 128`$, `profiles`)).**
*All scales $`s \in \{1, 0.25, 0.0625, 0.015625, 0\}`$ lie inside the fixed radius-`7` ball with $`H = 0, P = Q = J = K = 0`$; as $`s \downarrow 0`$, the $`L^p`$ gradient integral $`\int\lvert\nabla N\rvert^p`$ vanishes for $`p < 3`$, remains strictly invariant at `3328.081505` for critical $`p = 3`$ ($`s > 0`$; `s = 0` is the pure-shell limit map, not the right-hand limit), and diverges for $`p > 3`$. Audit maxima (`packet_417/raw/data.json`): `degree` $`\le 1.077 \times 10^{-14}`$, `budget` $`\le 8.243 \times 10^{-13}`$, `charge` $`\le 1.436 \times 10^{-15}`$, `moment` $`\le 3.636 \times 10^{-15}`$, `grid E` $`\le 2.473 \times 10^{-9}`$, `grid k` $`\le 3.206 \times 10^{-10}`$, `grid shell` $`\le 9.557 \times 10^{-10}`$, `power` $`\le 2.221 \times 10^{-16}`$, `grid gradient` $`\le 1.180 \times 10^{-12}`$, `grid area` $`\le 6.627 \times 10^{-10}`$.*

| Scale $`s`$ | Four Cores | Outer Shell | $`\lambda(s)`$ | $`p = 2`$ | $`p = 2.9`$ | $`p = 3`$ | $`p = 4`$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `1` | `159.3465781` | `1` | `0.1160398976` | `455.6067048` | `2720.350814` | `3328.081505` | `25617.95828` |
| `0.25` | `37.3243981` | `123.02218` | `1.395949166` | `113.9016762` | `2368.202934` | `3328.081505` | `102471.8331` |
| `0.0625` | `9.240345554` | `151.1062326` | `1.571747083` | `28.47541905` | `2061.640398` | `3328.081505` | `409887.3325` |
| `0.015625` | `2.307660088` | `158.038918` | `1.61348591` | `7.118854762` | `1794.76221` | `3328.081505` | `1639549.33` |
| `0` | `0` | `160.3465781` | `1.627253093` | `0` | `0` | `0` | `0` |

**Table 15 (Package 417 — Framed-Lift Parity Formula $`\nu = H + \sum_C (1 + \tau(C)) \pmod 2`$ Across Six Reference Loops (`frames`)).**
*At $`H = 0`$ (two $`+1`$ cores plus two $`-1`$ cores), pure exchange (`exchange`) collapses `4` vertical circles into `3` untwisted circles giving non-contractible $`\nu = 1`$, whereas adding a single $`2\pi`$ turn (`exchange-turn`) introduces one negative lift (`-1`), restoring contractible $`\nu = 0`$. Audit maxima (`packet_417/raw/data.json`): `lift` $`\le 1.333 \times 10^{-15}`$.*

| Loop | Components | Negative Lifts | Endpoint Sum | Parity $`\nu`$ |
|---|---:|---:|---:|---:|
| `rest` | `4` | `0` | `4` | `0` |
| `rotation` | `4` | `4` | `-4` | `0` |
| `exchange` | `3` | `0` | `3` | `1` |
| `exchange-turn` | `3` | `1` | `1` | `0` |
| `twice` | `4` | `0` | `4` | `0` |
| `single` | `1` | `1` | `-1` | `1` |

---

<a id="p418"></a>
## 6. Package 418: Inverse Transverse Optics and Inertia From One Far Pulse, Moving Cones, and Aperture Bounds

### 6.1 Tier I — Exact Continuum Theorems (Package 418 `PULSE.md`, `READ.md`, `FREE.md`, `LIMIT.md`, `FINITE.md`, `REJECTED.md`)

On open $`\mathbb{R}^2_X \times \mathbb{R}_z`$ ($`X = x + iy`$), fix a static rational conformal column $`n(X)`$ defined in stereographic coordinate by $`W(X) = P(X)/Q(X)`$ ($`\max(\deg P, \deg Q) = d \ge 1`$, $`\gcd(P, Q) = 1`$, $`H = \lvert P\rvert^2 + \lvert Q\rvert^2`$, area density $`b = 4\lvert P'Q - PQ'\rvert^2/H^2`$, energy per unit length $`M = \int b\,dx\,dy = 4\pi d`$). Define the area-subtracted work $`w = h - 1 - B \ge \lvert S_z\rvert`$ and flux $`F = S - (-N\cdot(V\times N_y), N\cdot(V\times N_x), 0)`$ obeying $`\partial_t w + \mathrm{div}\,F = 0`$.

**Theorem 6.1 (Far Null-Strip Projection, Exact Inverse Optics, and Nonlinear Moving Characteristic Cone).**
1. *(Gapless null-strip selection and zero-mode dimension.)* For tangent perturbations $`N = n + \varepsilon u + O(\varepsilon^2)`$, both polarizations obey $`u_{tt} - u_{zz} + L u = 0`$ with $`L = A^* f A`$ ($`A = D_x + \mathcal{J} D_y`$, $`\mathcal{J} u = n\times u`$, $`f = (1 + b)^{-1}`$) and short-wave dispersion $`\omega^2 = k_z^2 + f(k_x^2 + k_y^2)`$ ($`c_\perp = (1 + b)^{-1/2}`$). The finite-norm kernel $`\ker L`$ consists of $`\delta W = p(X)/Q(X)^2`$ with $`\deg p \le 2d - 2`$, of exact real dimension $`4d - 2`$ (`2` translations + `4d - 4` internal modes), and every kernel vector lifts to a genuine small-amplitude unidirectional exact wave $`W(t - z, X)`$. From a compact initial kick $`N(0) = n, \Pi(0) = \varepsilon U(X)g(z)`$, without assuming any spectral gap above $`0`$, along any bounded right null strip $`\zeta = z - t`$ as $`t \to +\infty`$, the quadratic densities converge in $`L^1`$ over the plane and strip. The share below assumes the strip contains the support of $`g`$.
   ```math
   w_2,\ F_{2z} \longrightarrow I(X, \zeta) = \tfrac{1}{4} g(\zeta)^2\lvert\mathcal{P} U(X)\rvert^2, \qquad \text{right-front share} = \frac{\lVert\mathcal{P} U\rVert_2^2}{2\lVert U\rVert_2^2},
   ```
   where $`\mathcal{P}`$ is the orthogonal projection onto $`\ker L`$.
2. *(Strength-free inverse recovery and boost inertia.)* For a single coherent strip-integrated intensity that is not identically zero, $`I_*(X) = C\lvert p(X)\rvert^2/H(X)^2`$ ($`C > 0`$), in distributions $`-\frac{1}{2}\Delta_\perp\log I_* = b - 2\pi\sum_j l_j\delta_{X_j}`$ at isolated zeros $`X_j`$ of $`p`$ of multiplicity $`l_j`$; removing those point masses extends $`b`$ smoothly across every zero, while on any compact set where $`I_* \ge \sigma > 0`$ (avoiding zeros of $`p`$) the weak pairing $`\int b\psi = -\frac{1}{2}\int\log I_*\,\Delta_\perp\psi`$ recovers $`b`$ without differentiating noisy measurements, yielding
   ```math
   b = -\tfrac{1}{2}\Delta_\perp\log I_*, \qquad c_\perp = \bigl(1 - \tfrac{1}{2}\Delta_\perp\log I_*\bigr)^{-1/2}, \qquad M = \int b\,dx\,dy = 4\pi d, \qquad \dim_{\mathbb{R}}\ker L = \frac{M}{\pi} - 2.
   ```
   Under an exact transverse Lorentz boost at speed $`v`$, the column carries laboratory energy and momentum per unit length $`(\gamma M, \gamma M v)`$, confirming that $`M`$ is the genuine transverse inertia per unit length.
3. *(Exact all-amplitude moving cone.)* On any smooth unidirectional moving rational column $`W(t - z, X)`$, $`\Pi = N_u`$, $`w = F_z = \lvert N_u\rvert^2`$, $`F_x = F_y = 0`$, and $`B = -\frac{1}{2}\Delta_\perp\log w`$ holds **exactly at arbitrary amplitude** in every active phase away from zeros of $`w`$. Writing $`a_i = N_i\cdot N_u`$ ($`\lvert a\rvert^2 = Bw`$), the short-wave metric cone $`g(\dot x, \dot x) = -1 + s^2 + (1 + B)\lvert v + \frac{a}{1 + B}(1 - s)\rvert^2 + \frac{w}{1 + B}(1 - s)^2 \le 0`$ yields exact axial speed range
   ```math
   \frac{w - 1 - B}{w + 1 + B} \le s \le 1.
   ```
   Local counter-propagation ($`s < 0`$) is possible if and only if $`w < 1 + B`$ (requiring nonzero lateral tilt $`v`$ whenever $`1 \le w < 1 + B`$). Reversing internal rotation on $`W = e^{\pm i\theta(u)}(X/\lambda)^d`$ ($`d \ge 2`$) keeps $`B, w`$ and the axial interval identical while flipping the lateral tilt $`v`$ (refuting full-cone reconstruction from intensity alone).

**Theorem 6.2 (Matched-Budget Blindness, Aperture Supremum, Incoherent Bias, and Finite-Range Tail Bound).**
1. *(Identical-budget contrast.)* On $`W = X^3`$, two compact ring kicks $`\delta W = \chi(r)e^{ij\varphi}`$ with $`j = 1`$ vs. $`j = 5`$ share identical pointwise $`w(0), h(0)`$ at every finite $`\varepsilon`$ and identical vanishing total budget differences $`P, Q, J, K`$, yet $`j = 1`$ projects positively onto $`\ker L`$ while $`j = 5`$ is orthogonal to $`\ker L`$ (zero far null share).
2. *(Aperture ceiling, incoherent bias, and gapless finite-range bound.)* Among kicks supported in a transverse patch $`O`$, the supremum two-front share equals $`\lambda_{\max}(C(O))`$ ($`C_{ij} = \int_O u_i^* u_j`$), equalling $`R^2/(R^2 + \lambda^2)`$ on a central radius-$`R`$ disk at $`W = X/\lambda`$. Summing incoherent longitudinal phases yields $`-\frac{1}{2}\Delta\log I_* = b - 2(\lVert p\rVert^2\lVert p'\rVert^2 - \lvert p^\dagger p'\rvert^2)/\lVert p\rVert^4 \le b`$ (giving `-2` instead of `0` at the origin for $`W = X^2, p = (1, X)`$). Finally, truncating any $`U_0 \in \ker L`$ smoothly outside radius $`R`$ ($`\epsilon_R^2 = \int_{\lvert X\rvert > R}\lvert U_0\rvert^2/\lVert U_0\rVert_2^2`$, total kick energy $`W_0 = \frac{1}{2}\lVert U_0\rVert_2^2\int g^2`$) satisfies the exact finite-range bound $`\lVert I_t - I_0^*\rVert_{L^1} \le W_0(\sqrt{2}\epsilon_R + \epsilon_R^2)`$ between the finite-time right-strip density $`I_t`$ and the exact zero-mode target strip density $`I_0^*`$ for all $`2t > \mathrm{diam}\,\mathrm{supp}\,g`$ without any spectral gap. $`\square`$

### 6.2 Tier II — Verified Numerical Certificates (Package 418 `raw/data.json`, Tables 16–20)

All `12` `optics` points, `4` `mixed` points, `14` `motion` points, `8` `boost` rows, `5` `apertures`, and `N = 64` `rings` are recomputed independently from scratch in pure Python stdlib; `N = 128` `rings` is audited directly against `raw/data.json`.

**Table 16 (Package 418 — Identical-Budget Ring Kicks on Degree-3 Column $`W = X^3`$ ($`j = 1`$ vs. $`j = 5`$, `rings`)).**
*Both azimuthal harmonics share identical pointwise initial density (`work = 1.63649633` at $`\varepsilon g = 1`$, quadratic work `1.685417132` $`= \mathrm{norm}/2`$) and identical vanishing total differences $`P, Q, J, K`$, yet $`j = 1`$ delivers `38.85892276%` (`0.3885892276`) of quadratic work to each far null front while $`j = 5`$ delivers zero (`4.709708242e-33` at $`N = 128`$). Audit maxima (`packet_418/raw/data.json`): `zero integrals` $`\le 6.506 \times 10^{-16}`$, `normalization` $`\le 4.841 \times 10^{-14}`$ (exact composite Gauss–Legendre), `projection` $`\le 5.344 \times 10^{-12}`$, `fraction` $`\le 7.870 \times 10^{-13}`$, `grid work` $`\le 4.308 \times 10^{-14}`$, `grid norm` $`\le 8.571 \times 10^{-14}`$, `grid share` $`\le 7.910 \times 10^{-13}`$, `same work` `0` (exact), `same norm` `0` (exact), `same peak` `0` (exact).*

| Mode $`j`$ | Nodes $`N`$ | Work ($`\varepsilon g = 1`$) | Quadratic Norm | Right-Front Share | Two-Front Sum |
|---:|---:|---:|---:|---:|---:|
| `1` | `64` | `1.63649633` | `3.370834264` | `0.3885892276` | `0.7771784551` |
| `1` | `128` | `1.63649633` | `3.370834264` | `0.3885892276` | `0.7771784551` |
| `5` | `64` | `1.63649633` | `3.370834264` | `1.735990423e-32` | `3.471980845e-32` |
| `5` | `128` | `1.63649633` | `3.370834264` | `4.709708242e-33` | `9.419416485e-33` |

**Table 17 (Package 418 — Inverse Area Density $`b = -\frac{1}{2}\Delta_\perp\log I_*`$ and Short-Wave Speed $`c_\perp = (1 + b)^{-1/2}`$ on Static Columns (`optics`, `mixed`)).**
*Twelve test points across rational columns of degrees `1, 2, 3` verify exact inverse recovery at step $`h = 0.001`$, whereas incoherent phase-averaging of $`p = (1, X)`$ on $`W = X^2`$ yields `-2` at the origin where exact $`b = 0`$. Audit maxima (`packet_418/raw/data.json`): `area` $`\le 7.106 \times 10^{-15}`$, `cone` $`\le 1.111 \times 10^{-16}`$, `read 0.002` $`\le 3.151 \times 10^{-10}`$, `read 0.001` $`\le 8.887 \times 10^{-10}`$, `mixed` $`\le 6.273 \times 10^{-10}`$.*

| Degree $`d`$ | $`x`$ | $`y`$ | Exact $`b`$ | Log-Laplacian ($`h = 0.001`$) | Speed $`c_\perp`$ |
|---:|---:|---:|---:|---:|---:|
| `1` | `0` | `0` | `4` | `3.999999999` | `0.4472135955` |
| `1` | `0.3` | `0.2` | `3.132586733` | `3.132586733` | `0.4919138058` |
| `1` | `-0.6` | `0.7` | `1.168736304` | `1.168736304` | `0.6790419816` |
| `1` | `1.1` | `-0.1` | `0.8116224332` | `0.8116224341` | `0.742961236` |
| `2` | `0` | `0` | `0` | `0` | `1` |
| `2` | `0.3` | `0.2` | `2.011438879` | `2.011438879` | `0.5762527003` |
| `2` | `-0.6` | `0.7` | `4.583744979` | `4.583744979` | `0.4231917694` |
| `2` | `1.1` | `-0.1` | `3.152386275` | `3.152386275` | `0.4907396248` |
| `3` | `0` | `0` | `0.1561971599` | `0.1561971591` | `0.9300023605` |
| `3` | `0.3` | `0.2` | `1.159903315` | `1.159903317` | `0.6804290462` |
| `3` | `-0.6` | `0.7` | `10.31098431` | `10.31098431` | `0.2973375783` |
| `3` | `1.1` | `-0.1` | `4.159786845` | `4.159786846` | `0.4402345461` |

**Table 18 (Package 418 — Exact Characteristic Cone of a Moving Conformal Column $`s_- = (w - 1 - B)/(w + 1 + B)`$ (`motion`)).**
*Counter-propagation ($`s_- < 0`$) is possible iff $`w < 1 + B`$, requiring nonzero transverse tilt whenever $`1 \le w < 1 + B`$ (e.g., $`B = 4, w = 1.5`$ gives $`s_- = -0.5384615385`$ at $`v_x = -0.7536891516`$, whereas $`w = 6 > 5`$ forces $`s_- = +0.09090909091 > 0`$); rows `13–14` ($`B = 4, w = 2.25`$) share identical $`s_- = -0.3793103448`$ while flipping lateral tilt $`v_y = \pm 0.8275862069`$. Audit maxima (`packet_418/raw/data.json`): `D` $`\le 1.777 \times 10^{-14}`$, `work` $`\le 9.770 \times 10^{-15}`$, `null` $`\le 9.993 \times 10^{-16}`$, `ends` $`\le 1.111 \times 10^{-15}`$, `energy` $`\le 7.994 \times 10^{-15}`$, `flow` $`\le 7.994 \times 10^{-15}`$, `tilt` $`\le 6.662 \times 10^{-16}`$.*

| $`B`$ | $`w`$ | $`S_x`$ | $`S_y`$ | Min Axial $`s_-`$ | Tilt $`v_x`$ | Tilt $`v_y`$ |
|---:|---:|---:|---:|---:|---:|---:|
| `0` | `0.25` | `0` | `0` | `-0.6` | `0` | `0` |
| `0` | `1.5` | `0` | `0` | `0.2` | `0` | `0` |
| `0` | `1` | `0` | `0` | `0` | `0` | `0` |
| `0` | `6` | `0` | `0` | `0.7142857143` | `0` | `0` |
| `1` | `0.25` | `-0.5` | `0` | `-0.7777777778` | `-0.4444444444` | `0` |
| `1` | `1.5` | `-1.224744871` | `0` | `-0.1428571429` | `-0.6998542122` | `0` |
| `1` | `2` | `-1.414213562` | `0` | `9.983673088e-17` | `-0.7071067812` | `0` |
| `1` | `6` | `-2.449489743` | `0` | `0.5` | `-0.6123724357` | `0` |
| `4` | `0.25` | `-1` | `0` | `-0.9047619048` | `-0.380952381` | `0` |
| `4` | `1.5` | `-2.449489743` | `0` | `-0.5384615385` | `-0.7536891516` | `0` |
| `4` | `5` | `-4.472135955` | `0` | `3.408203262e-16` | `-0.894427191` | `0` |
| `4` | `6` | `-4.898979486` | `0` | `0.09090909091` | `-0.8907235428` | `0` |
| `4` | `2.25` | `0` | `3` | `-0.3793103448` | `0` | `0.8275862069` |
| `4` | `2.25` | `0` | `-3` | `-0.3793103448` | `0` | `-0.8275862069` |

**Table 19 (Package 418 — Exact Transverse Lorentz Boost of Degree-1 Column Confirming Inertia $`M = 4\pi`$ (`boost`, $`N = 64`$)).**
*Across four transverse boost speeds $`v \in \{-0.7, 0, 0.45, 0.9\}`$, energy and momentum per unit laboratory length obey $`(E, P_x) = (\gamma M, \gamma M v)`$ with invariant $`\sqrt{E^2 - P_x^2} = 4\pi \approx 12.56637061`$. Audit maxima (`packet_418/raw/data.json`): `boost E` $`\le 4.497 \times 10^{-10}`$, `boost P` $`\le 4.919 \times 10^{-9}`$.*

| Boost $`v`$ | $`E`$ / Length | $`P_x`$ / Length | $`\sqrt{E^2 - P_x^2}`$ |
|---:|---:|---:|---:|
| `-0.7` | `17.59643851` | `-12.31750695` | `12.56637062` |
| `0` | `12.56637061` | `0` | `12.56637061` |
| `0.45` | `14.0716336` | `6.332235117` | `12.56637062` |
| `0.9` | `28.82923136` | `25.94630823` | `12.56637061` |

**Table 20 (Package 418 — Degree-1 Circular Aperture Supremum $`R^2/(R^2 + \lambda^2)`$ and Finite-Range Tail Bound $`\sqrt{2}\epsilon_R + \epsilon_R^2`$ (`apertures`)).**
*At $`R = 0.1, \lambda = 1`$, a small disk captures less than `1%` (`0.009900990099`) of two-front quadratic work, whereas matched scaling $`R = \lambda = 0.1`$ preserves `0.5` and $`R = 16, \lambda = 1`$ tightens the finite-range $`L^1`$ bound to `0.09210726886` without any spectral gap. Audit maxima (`packet_418/raw/data.json`): `aperture` $`\le 2.110 \times 10^{-15}`$.*

| Radius $`R`$ | Scale $`\lambda`$ | Two-Front Upper Share | Relative Bound $`\sqrt{2}\epsilon_R + \epsilon_R^2`$ |
|---:|---:|---:|---:|
| `0.1` | `1` | `0.009900990099` | `2.397294099` |
| `0.1` | `0.1` | `0.5` | `1.5` |
| `1` | `1` | `0.5` | `1.5` |
| `4` | `1` | `0.9411764706` | `0.4018206997` |
| `16` | `1` | `0.9961089494` | `0.09210726886` |

---

<a id="p419"></a>
## 7. Package 419: Sustained Retention Activity Bounds, Colour Equipartition, and Compulsory Concentration

### 7.1 Tier I — Exact Continuum Theorems (Package 419 `STAY.md`, `COLOUR.md`, `CAP.md`, `SHORT.md`, `FOCUS.md`, `REJECTED.md`)

On open $`\mathbb{R}^{1,3}`$ with fixed quiet infinity $`N_\infty`$, consider a smooth compactly supported free evolution with total energy $`E`$. Writing activity density $`K = \Pi\cdot V`$, distortion $`b = \mathrm{tr}\,\Lambda - 2 = q + 1/q - 2 \ge 0`$ ($`q \ge 1`$ the ratio of singular lengths of $`M`$), $`U = G^\top \Lambda G`$, and $`T = U + (1 - d)I_3`$, exact pointwise identities give $`2e = K + \mathrm{tr}\,U + b`$, $`2K = e + b + \mathrm{tr}\,T`$, $`e^2 = \lvert S\rvert^2 + \lvert\mathbf{B}\rvert^2 + hb`$, and $`b \le (1 - 1/q)e`$. For normalized nonnegative time-averaging weights $`\rho(t)`$ of total variation $`v_\rho \to 0`$ ($`[f] = \int\rho(t)\int f\,dx\,dt`$), extract a joint weak limit of the measures $`\rho\,dt\,(e, K, b, T, S)\,dx`$ on $`\mathbb{R}^3 \times S^2`$ on **fixed compacts first**, and then expand radius $`R \to \infty`$ to define retained total masses $`M_*, K_*, A_*`$ (automatically discarding escaping waves without tail assumptions).

**Theorem 7.1 (Retained Virial Band, Target-Sphere Colour Equipartition, and Cap-Raised Activity Floor).**
1. *(Finite-window balance and retained band.)* With linear cutoff $`\chi_R`$ supported in $`B_{2R}`$ ($`\chi_R = 1`$ on $`B_R`$), annulus energy $`s = [1_{R < r < 2R} e]`$, and $`\delta_R = 2s + 2R E v_\rho`$, every finite interval satisfies $`\lvert 2k - m - a\rvert \le \delta_R`$. Passing $`v_\rho \to 0`$ at fixed $`R`$ and then $`R \to \infty`$ yields
   ```math
   2K_* = M_* + A_*, \qquad \frac{M_*}{2} \le K_* \le M_*, \qquad \int d\mu_T = 0, \qquad \int d\mu_S = 0.
   ```
2. *(Colour equipartition at the lower edge.)* Using $`\partial_\mu(f(N)T^{\mu\nu}) = df((I - \Lambda)\partial^\nu N)`$, $`(I - \Lambda)^2 = b\Lambda`$, the internal balance $`\partial_\mu(X\cdot L^\mu) = \nabla X : Z`$ ($`L^\mu = \Lambda\partial^\mu N`$, $`Z = dI - \Lambda`$), and the 3D Hardy bound $`\int \lvert N - N_\infty\rvert^2/(1 + r^2)\,dx \le (\sqrt{2} + 2)^2 E`$, any retained limit with $`M_* > 0`$ and $`K_* = M_*/2`$ ($`A_* = 0`$) satisfies **exact uniform equipartition over the target sphere** (with an explicit finite-time colour-balance error bound on every smooth zero-mean $`f`$):
   ```math
   d\mu_e = \frac{M_*}{4\pi}\,d\omega, \qquad d\mu_K = \tfrac{1}{2} d\mu_e, \qquad d\mu_T = 0, \qquad d\mu_S = 0.
   ```
3. *(Cap-raised activity and forced distortion.)* Without assuming $`A_* = 0`$, the retained vector moment identity $`\int_{S^2} N\,d\mu_{\mathrm{tr}\,U} = \int_{S^2} N\,d\mu_K`$ proves that for any unit axis $`p`$, cap height $`h_0 \in [0, 1]`$, and exit defect $`D_p = \int (h_0 - p\cdot N)_+\,d\mu_e`$,
   ```math
   K_* \ge \max\left(\frac{M_*}{2},\, \frac{3h_0 M_* - 2 D_p}{1 + 3h_0}\right), \qquad \text{and for } D_p = 0,\ q_0 \ge 1:\quad \text{retained share with } q > q_0 \ge \left(1 - \frac{2q_0}{1 + 3h_0}\right)_+.
   ```
   At $`h_0 = 2/3, D_p = 0`$, $`K_* \ge \frac{2}{3} M_*`$ and at least $`\frac{1}{6} M_*`$ of retained work lies at distortion $`q > 5/4`$.

**Theorem 7.2 (Compulsory Spatial Concentration at the Lower Edge and Short-Time Zero-Flux Counterexample).**
1. *(Concentration and strict-gap corollary.)* Combining colour equipartition ($`K_* = M_*/2, M_* > 0`$) with a 2D logarithmic cutoff $`f(N) = \beta(\log(s/\eta)/\ell)`$ around $`N_\infty`$ ($`s = \lvert N - N_\infty\rvert`$, $`\ell = \log(\delta/\eta)`$, $`\int\lvert df\rvert^2 d\omega \le 8\pi/\ell`$) and the 3D vector field $`Y_R(x) = \frac{x}{3}\min(1, R^3/r^3)`$ ($`\mathrm{div}\,Y_R = 1_{B_R}`$, $`\lVert Y_R\rVert_2^2 = 8\pi R^5/15`$) forces on **every** fixed ball $`B_R`$, for every $`0 < \delta < 2`$ and finite density ceiling $`L > 0`$,
   ```math
   [1_{B_R} 1_{\lvert N - N_\infty\rvert \ge \delta}] \to 0, \qquad [1_{B_R} \min(e, L)] \to 0, \qquad [1_{B_R}(\lvert\nabla N\rvert + \lvert\Pi\rvert)] \to 0.
   ```
   In particular, mean absolute Noether charge density in every fixed ball vanishes, and **whenever $`e`$ is uniformly integrable on any fixed ball carrying positive retained mass, strict inequality $`K_* > M_*/2`$ holds unconditionally**.
2. *(Short-time zero-flux counterexample.)* On the great circle $`N = (\cos u, \sin u, 0)`$, the spatial slope $`u = \kappa x_1, p = 0`$ and temporal turn $`u = \kappa t/c, p = \kappa`$ ($`c = \sqrt{1 + \kappa^2}`$) share identical pointwise $`e = c - 1`$ and exact zero flux $`S = 0`$ inside any interior window while producing $`K/e = 0`$ vs. $`1 + 1/c`$ (both outside $`[1/2, 1]`$), balanced by opposite boundary tractions. Four separated compact balls match all canonical budgets $`E, P, J, Q, K_{\mathrm{boost}}, H`$ identically, and phase scaling $`u_\lambda(t, x) = \lambda u(t/\lambda, x/\lambda)`$ extends the interior mismatch to any prescribed finite time at energy cost $`O(\lambda^3)`$. $`\square`$

### 7.2 Tier II — Verified Numerical Certificates (Package 419 `raw/data.json`, Tables 21–24)

All `48` `jets` (`d`, `e`, and `3×3` Jacobi eigenvalues `pressure`, with the `14` tensor identities audited from `data.json`), `8` `affine` rows, `16` `logs` rows (GL `cost`, Legendre-polynomial `moments`, and exact 50-digit `Decimal` closed-form analytical `Dirichlet` integral via integration by parts), `5` `caps` rows, and `N = 64` `cuts` are recomputed independently from scratch in pure Python stdlib; `N = 128` `cuts` is audited directly against `raw/data.json`.

**Table 21 (Package 419 — Short-Time Equal-Energy Zero-Flux Counterexample (Spatial Slope vs. Temporal Turn) (`affine`, `jets`)).**
*At every $`\kappa \in \{0.2, 1, 3, 15\}`$, both affine great-circle solutions share identical pointwise energy density $`e = \sqrt{1 + \kappa^2} - 1`$ and exact zero energy flux, yet exhibit $`K/e = 0`$ vs. $`1 + 1/c`$ (both outside the retained limit interval $`[1/2, 1]`$), balanced entirely by opposite boundary tractions (`-0.178511302` vs. `+0.2928932188` at $`\kappa = 1`$). Also covers all `48` pointwise derivative `jets`. Audit maxima (`packet_419/raw/data.json`): `mechanical` $`\le 1.294 \times 10^{-13}`$, `stress` $`\le 1.480 \times 10^{-14}`$, `energy` $`\le 1.196 \times 10^{-14}`$, `transfer` $`\le 1.028 \times 10^{-14}`$, `square` $`\le 6.684 \times 10^{-17}`$, `internal` $`\le 1.056 \times 10^{-14}`$, `ztrace` $`\le 1.455 \times 10^{-13}`$, `harmonic` $`\le 1.975 \times 10^{-16}`$, `grad` $`\le 2.542 \times 10^{-15}`$, `trace` $`\le 1.490 \times 10^{-13}`$, `pressure` `0` (exact), `constraint` $`\le 3.553 \times 10^{-15}`$, `ratio` $`\le 5.862 \times 10^{-14}`$, `D` $`\le 1.120 \times 10^{-13}`$, `same density` $`\le 1.244 \times 10^{-14}`$, `plateau work flux` `0` (exact), `activity` $`\le 1.422 \times 10^{-14}`$, `affine pressure` $`\le 6.329 \times 10^{-15}`$, `boundary` $`\le 2.843 \times 10^{-14}`$.*

| Mode | $`\kappa`$ | $`e`$ | $`K/e`$ | Unit-Sphere Traction | Flux $`\lvert S\rvert`$ |
|---|---:|---:|---:|---:|---:|
| `Slope` | `0.2` | `0.01980390272` | `0` | `-0.006729493709` | `0` |
| `Turn` | `0.2` | `0.01980390272` | `1.980580676` | `0.01941932431` | `0` |
| `Slope` | `1` | `0.4142135624` | `0` | `-0.178511302` | `0` |
| `Turn` | `1` | `0.4142135624` | `1.707106781` | `0.2928932188` | `0` |
| `Slope` | `3` | `2.16227766` | `0` | `-1.213594362` | `0` |
| `Turn` | `3` | `2.16227766` | `1.316227766` | `0.683772234` | `0` |
| `Slope` | `15` | `14.03329638` | `0` | `-9.044370589` | `0` |
| `Turn` | `15` | `14.03329638` | `1.066519011` | `0.9334809895` | `0` |

**Table 22 (Package 419 — Four-Ball Compact Assembly Matching All Canonical Budgets (`cuts`)).**
*Swapping the central observer's template between spatial slope (`A`) and temporal turn (`B`) preserves total energy $`E`$, zero $`P, J, Q, H`$, and identical energy first moment $`K_{\mathrm{boost}}`$ (`1353.077289` at $`\kappa = 3, N = 128`$). Audit maxima (`packet_419/raw/data.json`): `swap` $`\le 2.274 \times 10^{-13}`$, `budget` $`\le 4.441 \times 10^{-16}`$, `grid es` $`\le 1.261 \times 10^{-8}`$, `grid et` $`\le 7.281 \times 10^{-16}`$, `grid q` $`\le 1.740 \times 10^{-15}`$.*

| $`\kappa`$ | Nodes $`N`$ | Assembly A $`E`$ | Assembly B $`E`$ | Assembly A Moment | Assembly B Moment |
|---:|---:|---:|---:|---:|---:|
| `0.1` | `64` | `0.4819251956` | `0.4819251956` | `3.614438967` | `3.614438967` |
| `0.1` | `128` | `0.4819251956` | `0.4819251956` | `3.614438967` | `3.614438967` |
| `1` | `64` | `36.18128144` | `36.18128144` | `271.3596108` | `271.3596108` |
| `1` | `128` | `36.18128144` | `36.18128144` | `271.3596108` | `271.3596108` |
| `3` | `64` | `180.4103067` | `180.4103067` | `1353.0773` | `1353.0773` |
| `3` | `128` | `180.4103051` | `180.4103051` | `1353.077289` | `1353.077289` |

**Table 23 (Package 419 — Spherical-Cap Retained Activity Floor $`K_*/M_*`$ and High-Distortion Fraction ($`q > 1.25`$, $`D_p = 0`$, `caps`)).**
*Confining retained work to $`p\cdot N \ge h_0`$ raises the activity floor strictly above $`1/2`$ for every $`h_0 > 1/3`$ (reaching $`2/3`$ and high-distortion fraction $`\ge 1/6`$ at $`h_0 = 2/3`$, and $`3/4`$ with fraction $`\ge 3/8`$ as $`h_0 \to 1`$). Audit maxima (`packet_419/raw/data.json`): `constraint on moments` `0` (exact), `angular` $`\le 1.111 \times 10^{-16}`$, `first` $`\le 1.111 \times 10^{-16}`$, `price` `0` (exact), `fraction` $`\le 1.111 \times 10^{-16}`$.*

| Cap $`h_0`$ | Min $`K_*/M_*`$ | Min $`A_*/M_*`$ | Min Share ($`q > 1.25`$) |
|---:|---:|---:|---:|
| `0.3333333333` | `0.5` | `0` | `0` |
| `0.5` | `0.6` | `0.2` | `0` |
| `0.6666666667` | `0.6666666667` | `0.3333333333` | `0.1666666667` |
| `0.9` | `0.7297297297` | `0.4594594595` | `0.3243243243` |
| `1` | `0.75` | `0.5` | `0.375` |

**Table 24 (Package 419 — Logarithmic Target-Pole Cutoff Dirichlet Integral vs. $`8\pi/\ell`$ ($`\delta = 0.75, R = 3, N = 96`$, `logs`)).**
*The two-dimensional spherical Dirichlet energy drops from `8.49010679` ($`\ell = 1`$) to `0.1402496646` ($`\ell = 64`$), staying strictly below $`8\pi/\ell`$ while the polar cap area fraction equals exact $`\delta^2/4 = 0.140625`$. Audit maxima (`packet_419/raw/data.json`): `moments` $`\le 4.272 \times 10^{-15}`$, `cap area` `0` (exact), `norm` $`\le 1.111 \times 10^{-15}`$, `Dirichlet` $`\le 3.932 \times 10^{-15}`$ (exact analytical closed-form reference), `grid cost` $`\le 4.867 \times 10^{-15}`$.*

| $`\ell`$ | Dirichlet Integral | Bound $`8\pi/\ell`$ | Cap Area Fraction |
|---:|---:|---:|---:|
| `1` | `8.49010679` | `25.13274123` | `0.140625` |
| `4` | `2.232458833` | `6.283185307` | `0.140625` |
| `16` | `0.5609799628` | `1.570796327` | `0.140625` |
| `64` | `0.1402496646` | `0.3926990817` | `0.140625` |

---

<a id="p420"></a>
## 8. Package 420: Linked Spatial-Target Reflection Invariance and Finite Rotational Isotropy vs. Pointwise Obstruction

### 8.1 Tier I — Exact Continuum Theorems (Package 420 `RESPONSE.md`, `AXES.md`, `BUILD.md`, `ORDER.md`, `REJECTED.md`)

On open $`\mathbb{R}^{1,3}`$ with fixed quiet infinity $`e_1`$, consider spatial inversion $`P : x \mapsto -x`$ and target reflection $`C : (N_1, N_2, N_3) \mapsto (N_1, N_2, -N_3)`$. Both are individual symmetries of $`\mathcal{L}_0`$, and $`S\cdot B \equiv 0`$ identically at every point. For smooth compact data released from rest ($`\Pi = 0`$), introduce the spherical-shell spatial correlation ($`\mathcal{A}_r`$ denoting component-wise average over shifts of radius $`r`$)

```math
C_r(t) = \int_{\mathbb{R}^3} S(t, x)\cdot(\mathcal{A}_r B)(t, x)\,d^3x, \qquad \mathcal{X} = \int_{\mathbb{R}^3} \dot S(0, x)\cdot\Delta B(0, x)\,d^3x = -\int_{\mathbb{R}^3} \partial_j T^{ji}(0, x)\,\Delta B_i(0, x)\,d^3x.
```

**Theorem 8.1 (Short-Time Linked-Reflection Readout, Icosahedral $`PC`$-Invariant Assembly, and Unique Rest Slice).**
1. *(Short-time expansion, covariance, and energy-variation identity.)* On any smooth compact rest release,
   ```math
   C_r(t) = \frac{t r^2}{6}\bigl[\mathcal{X} + O(t^2 + r^2)\bigr], \qquad \mathcal{X}' = (\det R)(\det O)\,\mathcal{X}
   ```
   under $`N'(x) = O N(R^{-1}(x - y))`$ ($`R, O \in O(3)`$). Equivalently, $`\mathcal{X}`$ equals the first variation $`\delta E = \int T^{ji}\partial_j u_i\,dx`$ under the volume-preserving spatial precomposition flow $`u = \Delta B`$ ($`\nabla\cdot B = 0`$).
2. *(Explicit $`PC`$-invariant, $`P`$- and $`C`$-broken rest state.)* In equal-area coordinates $`N = (\sqrt{1 - v^2}\cos f, \sqrt{1 - v^2}\sin f, v)`$ with $`v = \delta g`$, $`\Pi = 0`$, expanding gives $`\mathcal{X}(\delta) = \delta\int g D_f\,dx + O(\delta^3)`$ with $`D_f = \nabla f\cdot\Delta(\nabla H_f\times\nabla f)`$ ($`H_f = \mathrm{div}(\nabla f/\sqrt{1 + \lvert\nabla f\rvert^2})`$). On the local polynomial $`f = f_0 + Z + X^2/2 + Y^2 + X^3 Y/6`$, $`D_f(0) = 2(H_f)_{XY}(0) = \sqrt{2} \neq 0`$. Replicating this cap across the `120`-element full icosahedral orbit $`\mathcal{G} = \mathcal{I}\cup(-\mathcal{I})`$ (transforming $`f`$ as a scalar and $`g`$ as a pseudoscalar with $`\det R`$) on a constant radial plateau produces a smooth compact rest datum obeying on its entire smooth lifespan
   ```math
   N(t, Rx) = N(t, x) \quad (R \in \mathcal{I}), \qquad N(t, -x) = C N(t, x),
   ```
   with exact $`P = J = Q = H = 0`$, `120` additive positive contributions to $`\mathcal{X}`$, identical pointwise $`T^{\mu\nu}`$ for mirror histories $`\pm\delta`$, and strictly broken $`P`$ and $`C`$ individually.
3. *(Non-identification across rotations, shifts, and times.)* By the strict monotonicity of Paper C's Gaussian virial functional $`\mathcal{B}_\lambda`$ (Package `395`), no spatial isometry, constant target orthogonal map, or time shift can identify two distinct slices of a compact smooth evolution (nor identify the $`+\delta`$ and $`-\delta`$ mirror histories at any pair of dates); in particular, the full-rest slice $`\Pi = 0`$ is unique in each history.

**Theorem 8.2 (Finite-Rank Rotational Isotropy vs. Pointwise Full-$`SO(3)`$ Obstruction).**
1. *(Icosahedral rank-`5` and Euler arbitrary-rank isotropy.)* On the icosahedral assembly, every radially weighted spatial tensor integral up to rank `5` inclusive has exclusively $`SO(3)`$-invariant components throughout the entire smooth evolution (symmetric traceless invariant dimensions `1, 0, 0, 0, 0, 0, 1` for $`l = 0..6`$; full tensor traces `1, 0, 1, 1, 3, 6, 16` vs. $`SO(3)`$ `1, 0, 1, 1, 3, 6, 15`, splitting first at rank `6`). For any prescribed finite rank $`k \ge 1`$, an equal-weight Euler-angle quadrature design on $`SO(3)`$ (explicitly `384` rotations from the roots of $`y^3 - y^2 + y/5 - 1/105 = 0`$ for $`k = 7`$, splitting at rank `8` to exact $`573091/6300 \neq 91`$) replicated with $`C`$-inverted antipodal copies yields exact $`SO(3)`$ isotropy of all radially weighted local tensors up to rank $`k`$ together with $`\mathcal{X} \neq 0`$ on the causal separation interval before neighbouring cones meet.
2. *(Sharp pointwise full-$`SO(3)`$ obstruction.)* Conversely, if the **entire stress-energy tensor $`T^{\mu\nu}`$** is pointwise $`SO(3)`$-invariant around a smooth center on even a single slice, metric reconstruction from $`T^{\mu\nu}`$ (Paper CII / Package `408`: $`K^\mu{}_\nu = \delta^\mu{}_\nu - T^{\mu\rho}\eta_{\rho\nu}`$, $`g = \sqrt{D}\,\eta K^{-1}`$) forces the angular target-sphere metric on each radius-$`r`$ sphere to equal $`\lambda(r)\,d\Omega^2`$, whose Gaussian curvature constraint $`1/\lambda = 1`$ whenever $`\lambda > 0`$ cannot continuously bridge from $`\lambda = O(r^2)`$ at the smooth center — forcing $`\lambda \equiv 0`$, radial $`N`$, $`B \equiv 0`$, and $`\mathcal{X} = 0`$. $`\square`$

### 8.2 Tier II — Verified Numerical Certificates (Package 420 `raw/data.json`, Tables 25–27)

**100%** of Package `420` (`24` `angles`, `16` `jets`, and both `icosa` `60`-rotation and `euler` `384`-rotation `groups`) is recomputed independently from scratch in pure Python stdlib.

**Table 25 (Package 420 — Local Pseudoscalar Kernel $`D_f(0) = \pm\sqrt{2}`$ Across $`s = \pm 1`$ and $`r = 0.1..0.0003`$ ($`n = 20`$, `angles`)).**
*Both the mixed second derivative $`2 H_{XY}`$ (`1.4142129`) and the scaled spherical average $`6\mathcal{A}_r/r^2`$ (`1.414213314`) converge to exact $`\pm\sqrt{2} \approx \pm 1.414213562`$ at $`r = 0.0003`$ with exact sign reversal under reflection $`s \mapsto -s`$. Audit maxima (`packet_420/raw/data.json`): `kernel` `0` (exact), `grid mixed` `0` (exact), `grid scaled` $`\le 2.221 \times 10^{-15}`$, `limit mixed` $`\le 6.626 \times 10^{-7}`$, `limit scaled` $`\le 2.482 \times 10^{-7}`$, `mirror mixed` `0` (exact), `mirror scaled` $`\le 1.333 \times 10^{-15}`$.*

| Sign $`s`$ | Radius $`r`$ | $`2 H_{XY}`$ | Angular Mean | $`6 \cdot \mathrm{Mean}/r^2`$ |
|---:|---:|---:|---:|---:|
| `1` | `0.1` | `1.344232203` | `0.002311912945` | `1.387147767` |
| `1` | `0.03` | `1.407663334` | `0.0002117603744` | `1.41173583` |
| `1` | `0.01` | `1.413483206` | `2.356563071e-05` | `1.413937843` |
| `1` | `0.003` | `1.414147804` | `2.121283115e-06` | `1.414188743` |
| `1` | `0.001` | `1.414206256` | `2.357018008e-07` | `1.414210805` |
| `1` | `0.0003` | `1.4142129` | `2.121319971e-08` | `1.414213314` |
| `-1` | `0.1` | `-1.344232203` | `-0.002311912945` | `-1.387147767` |
| `-1` | `0.03` | `-1.407663334` | `-0.0002117603744` | `-1.41173583` |
| `-1` | `0.01` | `-1.413483206` | `-2.356563071e-05` | `-1.413937843` |
| `-1` | `0.003` | `-1.414147804` | `-2.121283115e-06` | `-1.414188743` |
| `-1` | `0.001` | `-1.414206256` | `-2.357018008e-07` | `-1.414210805` |
| `-1` | `0.0003` | `-1.4142129` | `-2.121319971e-08` | `-1.414213314` |

**Table 26 (Package 420 — Tensor-Power Traces and Squared Irreducible Norm Averages for $`SO(3)`$, `60`-Element Icosahedral Group, and `384`-Rotation Euler Design (`groups`)).**
*The `60`-element icosahedral group matches $`SO(3)`$ identically through rank `5` (splitting at rank `6`: `16` vs. `15`, minimum centre separation `0.02524574158`), while the `384`-rotation Euler design matches $`SO(3)`$ through rank `7` (splitting at rank `8` to exact $`573091/6300 \approx 90.9668254`$ vs. `91`, minimum centre separation `0.0007234136883`). Audit maxima (`packet_420/raw/data.json`): `vertices` $`\le 3.141 \times 10^{-16}`$, `rot det` $`\le 4.441 \times 10^{-16}`$, `rot orth` $`\le 4.441 \times 10^{-16}`$, `trace icosa` $`\le 3.553 \times 10^{-15}`$, `matrix icosa` $`\le 6.904 \times 10^{-16}`$, `trace euler` $`\le 5.685 \times 10^{-14}`$, `matrix euler` $`\le 1.106 \times 10^{-16}`$.*

| Rank $`k`$ | $`SO(3)`$ Trace | Icosa Trace | Euler Trace | Icosa Norm$`^2`$ | Euler Norm$`^2`$ |
|---:|---:|---:|---:|---:|---:|
| `0` | `1` | `1` | `1` | `1` | `1` |
| `1` | `0` | `1.480297366e-17` | `0` | `1.221245327e-17` | `-4.457275598e-18` |
| `2` | `1` | `1` | `1` | `1.055945455e-16` | `4.535579088e-17` |
| `3` | `1` | `1` | `1` | `-3.330669074e-17` | `-5.131890283e-17` |
| `4` | `3` | `3` | `3` | `1.33226763e-17` | `7.702955268e-17` |
| `5` | `6` | `6` | `6` | `-4.144832625e-17` | `-4.739168163e-17` |
| `6` | `15` | `16` | `15` | `1` | `1.105585049e-16` |
| `7` | `36` | `42` | `36` | `5.107025913e-16` | `-3.425476531e-17` |
| `8` | `91` | `119` | `90.9668254` | `6.903120051e-16` | `0.2410552028` |

**Table 27 (Package 420 — Volume-Preserving Precomposition Energy-Variation Identity Across `16` Derivative Jets (`jets`)).**
*Direct stress contraction $`\sum T^{ji}\partial_j u_i`$ agrees with central finite-difference energy variation ($`a = 10^{-5}`$) while $`T`$ is strictly invariant under target reflection $`C`$ and $`B`$ reverses sign cleanly. Audit maxima (`packet_420/raw/data.json`): `orth` $`\le 7.106 \times 10^{-15}`$, `mechanical` $`\le 7.106 \times 10^{-15}`$, `oriented` `0` (exact), `shear` $`\le 8.918 \times 10^{-10}`$.*

| Jet $`i`$ | $`\lvert B\rvert`$ | Stress Contraction | Central FD Energy |
|---:|---:|---:|---:|
| `0` | `0.2711375596` | `0.6948225694` | `0.6948225693` |
| `1` | `0.9437977275` | `-0.04367418534` | `-0.04367418531` |
| `2` | `0.9083446412` | `0.828870727` | `0.8288707268` |
| `3` | `0.06373916497` | `0.2160739588` | `0.2160739587` |
| `4` | `0.1633944986` | `-2.518586391` | `-2.518586391` |
| `5` | `0.6459873669` | `-0.435285104` | `-0.4352851039` |
| `6` | `0.2427255667` | `0.555666936` | `0.555666936` |
| `7` | `3.251502602` | `-0.08998453424` | `-0.08998453422` |
| `8` | `5.065985994` | `4.967815437` | `4.967815436` |
| `9` | `2.627939707` | `0.2842962849` | `0.2842962848` |
| `10` | `9.222267934` | `0.1631183914` | `0.1631183912` |
| `11` | `12.06435094` | `-5.08802581` | `-5.08802581` |
| `12` | `8.640845571` | `5.942552743` | `5.942552744` |
| `13` | `15.56511697` | `2.227599596` | `2.227599595` |
| `14` | `20.09870883` | `12.90264487` | `12.90264487` |
| `15` | `17.47582419` | `0.7575835129` | `0.7575835113` |

---

<a id="p421"></a>
## 9. Package 421: Upper Retained-Activity Edge, Internal Clock, Universal Cap Law, and Released Compact Ball

### 9.1 Tier I — Exact Continuum Theorems (Package 421 `EDGE.md`, `CLOCK.md`, `TURN.md`, `BALL.md`, `REJECTED.md`)

Keeping the open-space framework, quiet infinity $`N_\infty`$, and retained limit ordering of §7, introduce the complementary nonnegative deficits $`w = e - b`$, $`u = \mathrm{tr}\,U`$, and $`l = w + u \ge 0`$, satisfying the exact pointwise identities

```math
h\Lambda = I_2 + \mathrm{cof}(G G^\top) + \Pi\Pi^\top, \qquad w = \frac{e + \lvert S\rvert^2 + \lvert\mathbf{B}\rvert^2}{h}, \qquad u = \frac{\lvert G\rvert^2 + 2\lvert\mathbf{B}\rvert^2 + \lvert S\rvert^2}{h},
```

```math
K = e + w - u, \qquad \mathrm{tr}\,T = 3w - 2u, \qquad l = w + u = 5(e - K) + 2\,\mathrm{tr}\,T.
```

**Theorem 9.1 (Upper-Edge Transport & Characteristic Arrest, Unit-Frequency Clock, and Universal Cap Bound).**
1. *(Deficit bounds, transport arrest, and characteristic speed collapse.)* On any finite spacetime window with $`L = \int l`$, $`H = \int h`$, and $`F = \sqrt{HL}`$,
   ```math
   \int \lvert G\rvert,\ \int\lvert S\rvert,\ \int\lvert\mathbf{B}\rvert,\ \int\bigl\lvert\lvert\Pi\rvert - e\bigr\rvert \le F, \qquad \int\lvert\Lambda G\rvert \le \sqrt{2}\,F, \qquad \int\lVert T\rVert_{\mathrm{op}},\ \int\lvert K - e\rvert \le L, \qquad \int e\,\sup_c \lvert c\rvert^2 \le 4L,
   ```
   where $`(1, c)`$ ranges over all local characteristic rays of $`g_{\mu\nu}`$. At the upper retained-activity edge $`K_* = M_* > 0`$, in the selected time averages on each fixed compact, integrals of $`l`$ vanish (forcing $`e\,1_{e \le H_0} \le (1 + H_0)w \to 0`$, so concentration is also mandatory here), spatial energy and charge fluxes vanish in $`L^1`$, mean Noether charge magnitude $`\lvert q\rvert = \lvert\Pi\rvert`$ approaches $`e`$ (opposite to §7's lower edge), and work-weighted maximal local characteristic speeds collapse to zero. Both $`w`$ and $`u`$ are essential: static rank-1 slopes have tiny $`w/e`$ yet $`\max c^2 = 1`$, while lightlike waves have local $`K = e`$ yet $`w = u = \lvert S\rvert = e`$ and $`\max c^2 = 1`$.
2. *(Unit-frequency internal clock and rigid colour rotation.)* Fix a bounded spatial domain $`\Omega`$ and compute $`L,H,F`$ on $`[t_0,t_0+\tau]\times\Omega`$. For any smooth window compactly supported in $`\Omega`$, $`\psi \in [0, 1]`$ ($`g_\psi = \lVert\nabla\psi\rVert_\infty`$), the exact embedded identities $`\partial_t(eN) + \partial_i(S_i N) = \Pi - V`$ and $`\partial_t\Pi - \partial_i(\Lambda N_i) = (u - K)N`$ prove that $`A = \int\psi eN`$ and $`P = \int\psi\Pi`$ obey the unit-frequency oscillator on $`[t_0, t_0 + \tau]`$:
   ```math
   \left\lvert\binom{A(t_0 + s)}{P(t_0 + s)} - \begin{pmatrix}\cos s & \sin s \\ -\sin s & \cos s\end{pmatrix}\binom{A_0}{P_0}\right\rvert \le \bigl[\sqrt{2} + (1 + \sqrt{2})g_\psi\bigr]F + \tfrac{5}{2} L.
   ```
   Fix a constant unit target vector $`p`$ and let $`R_p(s)`$ be generated by $`N\mapsto p\times N`$. When both the integrated deficit and the initial window charge deficit are small, with $`d_0 = m_\psi(t_0) - p\cdot Q(t_0) \approx 0`$ (window mass $`m_\psi = \int\psi e`$ and window Noether charge $`Q = \int\psi(N\times\Pi)`$), the **entire** work-weighted colour distribution approximately follows $`R_p(s)`$ (with the test-function bound below) and concentrates in the saturation limit on the equator $`p\cdot N = 0`$. On the upper edge, sampling $`t_0`$ from the time weight $`\rho`$ of the selected sequence, the expected interval deficit $`\mathbb{E}_{t_0} L \le \tau[1_\Omega l] + \frac{3}{2} E\tau^2 v_\rho \to 0`$ vanishes for each fixed $`\tau`$. This is an averaged statement, not a bound for every starting time. More precisely, for $`0\le s\le\tau`$ and smooth $`f`$ on the sphere, set $`J_f=F+\tau[(d_0)_++(1+\sqrt2)g_\psi F]`$. Testing the transported colour against $`f`$ gives the estimate from `CLOCK.md` (7),
   ```math
   \begin{aligned}
   &\left|\int\psi e(t_0+s)f(N(t_0+s))-\int\psi e(t_0)f(R_p(s)N(t_0))\right|\\
   &\quad\le g_\psi\lVert f\rVert_\infty F
    +\lVert df\rVert_\infty\left[(1+\sqrt2)F+L/2+\sqrt{2(\tau E+F)J_f}\right].
   \end{aligned}
   ```
3. *(Tensor-divergence balance and sharp universal spherical-cap bound.)* Every upper-edge conditional direction measure on $`(N, Y)`$ ($`Y = \Pi/\lvert\Pi\rvert`$, $`J = N\times Y`$, total mass $`M_\psi = \langle 1\rangle`$, and limit charge $`\bar Q = \lim[\psi q]`$) satisfies $`\langle Y\cdot\nabla_Y X\rangle = 0`$ for every smooth tangent vector field $`X`$ on $`S^2`$, yielding $`\langle N\rangle = 0`$, $`\langle Y Y^\top\rangle = \langle N N^\top\rangle`$, $`(p\cdot\bar Q)^2 \le M_\psi(M_\psi - 2\langle(p\cdot N)^2\rangle)`$, uniform distribution if confined to a single great circle, and for **every** cap of angular radius $`0 < c < \pi/2`$ (even at zero net charge $`\bar Q = 0`$),
   ```math
   \frac{\langle 1_{\theta \le c}\rangle}{M_\psi} \le \gamma(c) = \frac{\tan c}{\tan c + \pi - c}.
   ```
   This bound is **sharp** on the class of tensor-balanced measures: meridians on $`[c, \pi]`$ (weight $`1`$) plus the parallel circle at $`\theta = c`$ (weight $`\tan c`$) satisfy $`\langle Y\cdot\nabla_Y X\rangle = 0`$ identically and attain exact cap share $`\gamma(c)`$, proving that the tensor balance alone does not force great-circle mixtures.

**Theorem 9.2 (Conditional Core Retention and Compulsory $`\Omega(a^{-2})`$ Transition Layer of a Released Compact Ball).**
Fix total energy $`E > 0`$ and radius $`0 < a < 1`$, and launch the smooth equatorial ball $`N(0) = e_1`$, $`\Pi(0) = p\,\beta((r - a)/a^4)e_2`$ ($`h_0 = \sqrt{1 + p^2} \sim 3E/(4\pi a^3)`$, $`v = p/h_0`$, $`E_0 = \frac{4\pi}{3} a^3(h_0 - 1) \le E \le E_0(1 + a^3)^3`$).
1. *(Conditional protected interior.)* **If** the free smooth $`D > 0`$ solution persists over $`[0, T]`$ with $`T < a h_0`$, characteristic uniqueness forces inside the shrinking ball $`r < R(t) = a - t/h_0`$
   ```math
   N(t, r) = (\cos vt, \sin vt, 0), \qquad E_{\mathrm{in}}(t) = E_0\left(1 - \frac{t}{a h_0}\right)^3, \qquad E_{\mathrm{out}}(t) = E - E_{\mathrm{in}}(t) = O_{E,T}(a^2).
   ```
2. *(Compulsory steep transition wall.)* Under the same smoothness hypothesis up to $`0 < t \le T`$, writing the equatorial angle lift $`N = (\cos\phi, \sin\phi, 0)`$ ($`\phi = 0`$ at infinity) and testing $`e \ge z\lvert\phi_r\rvert - z^2`$ with $`z = (R/r)^2(1 + \eta\,1_{r \ge R(1 + \eta)})`$ forces
   ```math
   \left(\int_R^\infty \lvert\phi_r\rvert\,dr - vt\right) + \eta\int_{R(1 + \eta)}^\infty \lvert\phi_r\rvert\,dr \le \frac{E_{\mathrm{out}}}{4\pi R^2} + 4R - vt = O_{E,T}(a),
   ```
   compelling $`\max\lvert\partial_r N\rvert \ge c(E, T, t)/a^2`$ inside an outer layer of width $`R\eta = O_{E,T,t}(a^2)`$. Thus there is a strict dichotomy: either smoothness breaks before $`t`$, or the released ball pays for its near-complete retention and turning by forming a radial gradient of at least order $`a^{-2}`$ for fixed positive time and sufficiently small $`a`$ at its boundary. $`\square`$

### 9.2 Tier II — Verified Numerical Certificates (Package 421 `raw/data.json`, Tables 28–31)

**100%** of Package `421` (`40` `jets`, `10` `pairs`, `10` `nets`, `10` `balls`) is recomputed independently from scratch in pure Python stdlib.

**Table 28 (Package 421 — Pointwise Activity $`K/e`$, Complementary Deficits $`w/e, u/e`$, Flux $`\lvert S\rvert/e`$, and Maximal Characteristic Speed Squared (`jets`)).**
*Both $`w`$ and $`u`$ are indispensable: pure turning (`turn`, $`p = 64`$) drives $`\max c^2 = 1/4097 \approx 0.0002440810349`$, whereas a pure static slope (`slope`) achieves the identical tiny $`w/e \approx 0.015623093`$ yet retains $`u/e \approx 1.015623093`$ and luminal $`\max c^2 = 1`$, and a lightlike wave (`light`) satisfies $`K/e = 1`$ locally with $`w/e = u/e = \lvert S\rvert/e = \max c^2 = 1`$. Also covers all `24` generic `mixed` derivative jets. Audit maxima (`packet_421/raw/data.json`): `cone` $`\le 2.830 \times 10^{-16}`$, `metric` $`\le 1.559 \times 10^{-12}`$, `canonical` $`\le 1.275 \times 10^{-14}`$, `dual` $`\le 1.261 \times 10^{-14}`$, `stress` $`\le 4.299 \times 10^{-14}`$, `traceErr` $`\le 2.466 \times 10^{-16}`$, `weighted` $`\le 1.155 \times 10^{-15}`$, `algebra` $`\le 5.428 \times 10^{-14}`$, `loss` $`\le 1.444 \times 10^{-15}`$, `loss2` `0` (exact), `work` $`\le 5.531 \times 10^{-14}`$, `trace` $`\le 1.642 \times 10^{-12}`$, `price` $`\le 3.008 \times 10^{-12}`$, `anisotropy` $`\le 1.474 \times 10^{-16}`$, `root` $`\le 7.106 \times 10^{-15}`$, `charge` `0` (exact), `causal` `0` (exact), `cases` $`\le 4.441 \times 10^{-16}`$, `axial` $`\le 2.221 \times 10^{-16}`$.*

| Regime | Scale $`t`$ | $`e`$ | $`K/e`$ | $`w/e`$ | $`u/e`$ | $`\lvert S\rvert/e`$ | Max $`c^2`$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| `turn` | `1` | `0.4142135624` | `1.707106781` | `0.7071067812` | `0` | `0` | `0.5` |
| `turn` | `4` | `3.123105626` | `1.242535625` | `0.242535625` | `0` | `0` | `0.05882352941` |
| `turn` | `16` | `15.03121954` | `1.062378286` | `0.06237828616` | `0` | `0` | `0.003891050584` |
| `turn` | `64` | `63.00781202` | `1.015623093` | `0.015623093` | `0` | `0` | `0.0002440810349` |
| `light` | `1` | `1` | `1` | `1` | `1` | `1` | `1` |
| `light` | `4` | `16` | `1` | `1` | `1` | `1` | `1` |
| `light` | `16` | `256` | `1` | `1` | `1` | `1` | `1` |
| `light` | `64` | `4096` | `1` | `1` | `1` | `1` | `1` |
| `slope` | `1` | `0.4142135624` | `0` | `0.7071067812` | `1.707106781` | `0` | `1` |
| `slope` | `4` | `3.123105626` | `0` | `0.242535625` | `1.242535625` | `0` | `1` |
| `slope` | `16` | `15.03121954` | `0` | `0.06237828616` | `1.062378286` | `0` | `1` |
| `slope` | `64` | `63.00781202` | `0` | `0.015623093` | `1.015623093` | `0` | `1` |
| `cross` | `1` | `0.7320508076` | `0.7886751346` | `0.5773502692` | `0.7886751346` | `0` | `0.6666666667` |
| `cross` | `4` | `3.582575695` | `0.9745743122` | `0.2182178902` | `0.243643578` | `0` | `0.2380952381` |
| `cross` | `16` | `15.52271164` | `0.9981390619` | `0.06052275327` | `0.06238369137` | `0` | `0.06227106227` |
| `cross` | `64` | `63.50581369` | `0.9998793636` | `0.01550247866` | `0.01562311506` | `0` | `0.01562124489` |

**Table 29 (Package 421 — Two-Ball Homogeneous Turning Core at $`t = \pi/2`$ (`pairs`, Aligned $`s = +1`$ vs. Opposed $`s = -1`$)).**
*At large amplitude $`p = 256`$, aligned turning rotates the entire energy-weighted colour vector ($`A_2/e \approx 0.9999999999`$), whereas opposed turning cancels total charge ($`Q = 0`$) and drives $`\lvert A\rvert/e \approx 1.198408776 \times 10^{-5}`$ at $`t = \pi/2`$ without losing any work, while the clock error stays strictly within the analytic clock bound of Theorem 9.1(2). Audit maxima (`packet_421/raw/data.json`): `Q` `0` (exact), `phase` $`\le 8.882 \times 10^{-16}`$, `turn derivative` $`\le 1.298 \times 10^{-10}`$, `bound` $`\le 4.403 \times 10^{-16}`$, `cost` $`\le 7.188 \times 10^{-16}`$, `clock` `0` (exact), `shift` `0` (exact).*

| $`p`$ | Sign $`s`$ | $`Q/e`$ | $`A_1/e`$ | $`A_2/e`$ | Clock Error / $`e`$ | Clock Bound / $`e`$ |
|---:|---:|---:|---:|---:|---:|---:|
| `1` | `1` | `2.414213562` | `0.4440158403` | `0.8960189359` | `2.236991279` | `6.228419776` |
| `4` | `1` | `1.280776406` | `0.04688285932` | `0.9989003942` | `0.4041091159` | `2.209453294` |
| `16` | `1` | `1.064451221` | `0.003058997795` | `0.9999953213` | `0.0912570055` | `0.8179367177` |
| `64` | `1` | `1.015747063` | `0.0001917124944` | `0.9999999816` | `0.02227138618` | `0.3412097101` |
| `256` | `1` | `1.003913879` | `1.198408776e-05` | `0.9999999999` | `0.005535087329` | `0.154451219` |
| `1` | `-1` | `0` | `0.4440158403` | `0` | `1.245046289` | `6.228419776` |
| `4` | `-1` | `0` | `0.04688285932` | `0` | `0.2832746263` | `2.209453294` |
| `16` | `-1` | `0` | `0.003058997795` | `0` | `0.06451879924` | `0.8179367177` |
| `64` | `-1` | `0` | `0.0001917124944` | `0` | `0.01574821116` | `0.3412097101` |
| `256` | `-1` | `0` | `1.198408776e-05` | `0` | `0.003913897641` | `0.154451219` |

**Table 30 (Package 421 — Sharp Meridian-Plus-Parallel Measure Test of the Universal Cap Bound $`\gamma(c) = \tan c/(\tan c + \pi - c)`$ ($`n = 32`$, `nets`)).**
*Across five cap radii $`c \in \{0.05, 0.3, 0.8, 1.3, 1.55\}`$, opposite arc and ring first moments ($`\mp\sin c`$) cancel to zero while the exponential Hessian sum vanishes to $`< 2 \times 10^{-15}`$, certifying that the cap bound is exact on the class of tensor-balanced measures of Theorem 9.1(3). Audit maxima (`packet_421/raw/data.json`): `cap` $`\le 6.939 \times 10^{-18}`$, `remove` $`\le 6.662 \times 10^{-16}`$, `Hessian` $`\le 1.034 \times 10^{-15}`$, `circle` $`\le 1.065 \times 10^{-15}`$, `turn 2` $`\le 2.165 \times 10^{-15}`$, `axis 2` $`\le 2.221 \times 10^{-15}`$, `net grid` $`\le 3.813 \times 10^{-15}`$.*

| Cap $`c`$ | Cap Share $`\gamma(c)`$ | Arc Moment | Ring Moment | Exp-Hessian Sum |
|---:|---:|---:|---:|---:|
| `0.05` | `0.01592855903` | `-0.04997916927` | `0.04997916927` | `-1.970645869e-15` |
| `0.3` | `0.09817303377` | `-0.2955202067` | `0.2955202067` | `-1.998401444e-15` |
| `0.8` | `0.3054191459` | `-0.7173560909` | `0.7173560909` | `-1.665334537e-15` |
| `1.3` | `0.6617017266` | `-0.9635581854` | `0.9635581854` | `-6.661338148e-16` |
| `1.55` | `0.9679567094` | `-0.9997837642` | `0.9997837642` | `-3.330669074e-16` |

**Table 31 (Package 421 — Conditional Retention and Compulsory Transition-Layer Gradient Bound for a Released Compact Ball at $`E = t = 1`$ (`balls`, $`n = 96`$)).**
***Strictly conditional on smooth $`D > 0`$ evolution surviving to $`t = 1`$ (no dynamical existence proof to $`t = 1`$ is claimed):** as ball radius shrinks from $`a = 0.04`$ to $`0.0025`$, the protected interior retains up to `0.9999214388` of total energy while the exterior layer narrows to `5.162007217e-05` and forces a compulsory radial gradient $`\max\lvert\partial_r N\rvert \ge 9686.15460`$ (Table 31 gives the rounded floor `9686.15461`). Audit maxima (`packet_421/raw/data.json`): `ball start` $`\le 2.221 \times 10^{-16}`$, `ball clock` $`\le 1.111 \times 10^{-16}`$, `ball cone` $`\le 7.090 \times 10^{-13}`$, `ball cost` $`\le 5.552 \times 10^{-16}`$, `wall` $`\le 1.111 \times 10^{-16}`$, `ball grid` $`\le 1.716 \times 10^{-8}`$.*

| Radius $`a`$ | $`h_0`$ | $`a h_0`$ | Inside Work | Outside Work | Layer Width | Min Max $`\lvert\partial_r N\rvert`$ |
|---:|---:|---:|---:|---:|---:|---:|
| `0.04` | `3730.835977` | `149.2334391` | `0.9799376151` | `0.02006238491` | `0.01352931425` | `36.95678679` |
| `0.02` | `29842.19374` | `596.8438749` | `0.9949700375` | `0.00502996249` | `0.003350652105` | `149.2246835` |
| `0.01` | `238733.0565` | `2387.330565` | `0.9987423945` | `0.001257605489` | `0.0008315080262` | `601.3171061` |
| `0.005` | `1909859.959` | `9549.299795` | `0.9996856863` | `0.0003143137033` | `0.0002069690441` | `2415.820212` |
| `0.0025` | `15278875.18` | `38197.18795` | `0.9999214388` | `7.856119255e-05` | `5.162007217e-05` | `9686.15461` |

---

## 10. Structural Synthesis Across Packages 414–421

Viewed together strictly within their stated hypotheses on the unmodified pure-root action $`\mathcal{L}_0 = 1 - \sqrt{D}`$, Packages `414–421` establish a sharp structural separation between **what is locally conserved or topologically invariant**, **what is causally paid**, and **what requires explicit scale, norm, or frame control**:

1. **Zero static stiffness vs. irreducible dynamical & causal costs (§§2, 4, 6):** On periodic holomorphic sectors (§2) and open rational columns (§6), static deformations carry zero transverse stress ($`T_{ab} = 0`$) and zero excess work, and the alternating periodic array of §2 attains the limiting normalized rate cost $`\dot\eta^2/(8\pi^2)`$, while moving columns tilt their characteristic cones to $`s_- = (w - 1 - B)/(w + 1 + B)`$, and pre-separation disk stacks with the degree and collar conditions of Theorem 4.2 pay at least $`l\lvert k\rvert\lvert\Gamma\rvert`$ inside the past product cone $`d_\times`$ (§4).
2. **Relative topology, critical norms, and absence of scale-free energy floors (§§3, 5):** The relative indices in §3 can change with zero normal energy and charge fluxes through the dividing plane. The isolated birth data have energy $`O(\rho)`$ with a shrinking spatial scale. In §5, by contrast, the exchange loops lie on a fixed thirteen-integral level and keep their total energy. Only the cores shrink away in the subcritical topology, leaving the compensating shell. The critical exponent $`p=3`$ governs continuity of loop parity for the specified norms, while the collar hypothesis of §4 supplies a quantitative work bound for a different question.
3. **Both edges of the retained-activity band $`[M_*/2, M_*]`$ force concentration, with opposite internal signatures (§§7, 9):** On open-space globally smooth solutions with positive retained mass $`M_* > 0`$, the virial identity traps retained activity in $`M_*/2 \le K_* \le M_*`$. Remarkably, **both** endpoints in the selected long-time averages force spatial density concentration (excluding bounded-density states), yet with diametrically opposite internal PDE signatures: the lower edge $`K_* = M_*/2`$ forces uniform target-sphere colour equipartition and vanishing mean absolute Noether charge $`\lvert q\rvert \to 0`$ (§7), whereas the upper edge $`K_* = M_*`$ forces transport and characteristic-cone arrest, maximal charge saturation $`\lvert q\rvert \to e`$, a unit-frequency oscillator estimate on fixed finite intervals, and the sharp spherical-cap ceiling $`\gamma(c) = \tan c/(\tan c + \pi - c)`$ (§9).
4. **Directional vs. orientation visibility (§§6, 8):** The area density, motion intensity and axial speed range agree for the opposite rotations in §6, although the lateral tilts reverse. The complete pointwise stress tensor agrees for the linked-$`PC`$ mirror histories (§8), yet a coherent far null pulse recovers the exact static area density away from intensity zeros by $`b = -\frac{1}{2}\Delta_\perp\log I_*`$ (§6), and short-time non-local shell correlations $`C_r(t)`$ extract the linked spatial-target parity sign $`\mathcal{X}`$ while preserving exact $`SO(3)`$ isotropy up to rank `5` globally (and any finite rank $`k`$ before cone overlap) right up to the sharp pointwise-$`SO(3)`$ obstruction $`B \equiv 0`$ (§8).

---

## 11. Tier III — Unified Exclusion & `OPEN` Ledger (Packages 414–421)

Every open question and negative exclusion from Packages `414–421` is carried forward verbatim in scope and polarity, without claiming closure of any item below. Key negative boundaries established in Tier I (`REJECTED.md` across all `8` packages) include: (i) frozen-stretch stiffness does not measure relaxed transverse modulus, and fixed-slice return does not prove restoring forces (§2); (ii) boundary antipodal curves without $`q`$-winding do not determine sign, pairwise $`I`$ is not a difference of absolute single-map integers, and zero crossing flux does not exclude relative pair birth (§3); (iii) naive background energy subtraction can go negative on a rotor, the two cone additives $`\lvert Y\rvert^2`$ and $`\lvert B\rvert^2`$ cannot be summed, and measure-cone transport alone does not enforce the Euler–Lagrange Noether law (§4); (iv) preparation loops at fixed 13 integrals are not single-release dynamical orbits, and $`p < 3`$ strong norms collapse $`\pi_1`$ without singular points by losing joint continuity (§5); (v) matched initial work and canonical budgets do not fix far null yield, and incoherent phase sums bias the log-Laplacian downward (§6); (vi) zero boundary inflow over finite time does not control boundary traction, and neither retention edge constructs a globally smooth open-space witness (§§7, 9); and (vii) pointwise $`S\cdot B \equiv 0`$ does not rule out short-range linked-reflection readout, whereas pointwise full-$`SO(3)`$ stress symmetry forces $`B \equiv 0`$ (§8).

**Table 32 (Unified `32`-Item `OPEN` Ledger Across Packages `414–421`).**
*All `32` open pure-PDE problems (`4` per package across Packages `414–421`) are preserved verbatim in polarity and scope with direct provenance pointers to `PAPER_CIII_PRIMARY_INPUTS.zip`.*

| Open ID | Pkg | Unresolved Pure-PDE Problem | Archive Source | Status |
|---|---:|---|---|---|
| `OPEN-414.1` | 414 | Determine what governs large-scale measure evolution at positive excess $`\gamma > 0`$ over the timescale $`L/\sqrt{\gamma}`$ beyond the one-period drift ceiling; restoration, loss, or irreversibility is not fixed by the local bound. | `packet_414/OPEN.md` | OPEN |
| `OPEN-414.2` | 414 | Determine whether the holomorphic pole array can be replaced by a general smooth 2D transport of an arbitrary prescribed density achieving the sharp minimum kinetic rate simultaneously across all probe weights $`H`$. | `packet_414/OPEN.md` | OPEN |
| `OPEN-414.3` | 414 | Establish what survives of the compression-rate floor when arbitrary prescribed section charge, counter-propagating waves, and departures from transverse conformality act simultaneously. | `packet_414/OPEN.md` | OPEN |
| `OPEN-414.4` | 414 | Extend the long-time coarse-measure control to an open finite three-dimensional body with free closure and zero net through-flux, where $`LM`$ normalization breaks down and end caps, lateral exchange, and rotating propagation axes must be tracked together. | `packet_414/OPEN.md` | OPEN |
| `OPEN-415.1` | 415 | Obtain a positive lower bound on how long two dynamically tracked post-birth regions maintain the antipodal clearance $`1 + N\cdot n > 0`$ when their boundaries evolve with the field and interact with incoming exterior waves. | `packet_415/OPEN.md` | OPEN |
| `OPEN-415.2` | 415 | Determine whether a canonical reference map can be reconstructed uniquely by local dynamics from a single field history so that the relative Hopf sign becomes intrinsic rather than dependent on a shared comparison frame. | `packet_415/OPEN.md` | OPEN |
| `OPEN-415.3` | 415 | Identify the additional periods and continuation data required when the spatial domain has handles, changes topology in time, or carries nonzero-degree periodic sections rather than a three-ball. | `packet_415/OPEN.md` | OPEN |
| `OPEN-415.4` | 415 | Determine whether exact dynamical solutions of $`\mathcal{L}_0`$ on a fixed boundary wall can remain indistinguishable across finitely many complete boundary snapshots separated by nonzero time intervals while producing different relative transfers. | `packet_415/OPEN.md` | OPEN |
| `OPEN-416.1` | 416 | Find the sharp joint lower bound on contact time and local work for the genuine birth of a nonzero relative index with prescribed collar scale, angular gap, and empty antipodal past (separately saturated by affine pairs and conformal columns). | `packet_416/OPEN.md` | OPEN |
| `OPEN-416.2` | 416 | Determine what additional observables beyond measure-cone transport and stress-energy suffice to certify realizability of a graph history by the full $`\mathcal{L}_0`$ PDE (ruling out small-circle false films excluded by Noether currents). | `packet_416/OPEN.md` | OPEN |
| `OPEN-416.3` | 416 | Determine the optimal work lower bound for arbitrary nodal curves filled by multi-sheeted or non-parallel spanning surfaces without selecting a fixed slicing plane, and whether stress histories alone can replace boundary collar tracking. | `packet_416/OPEN.md` | OPEN |
| `OPEN-416.4` | 416 | Establish whether free evolution provides any feedback preserving the stack thickness after relative-pair birth; zero midplane flux leaves lateral boundary losses unconstrained beyond the short verified interval. | `packet_416/OPEN.md` | OPEN |
| `OPEN-417.1` | 417 | Determine whether the 13-integral level-set homotopy equivalence persists for families of non-compactly supported decaying tails where the exterior linearization kernel rank may vary across the parameter space. | `packet_417/OPEN.md` | OPEN |
| `OPEN-417.2` | 417 | Determine the fate of the Cauchy-loop parity $`\nu \in \mathbb{Z}_2`$ when critical control is imposed only on the area density $`B \in L^{3/2}`$ while keeping gradients merely in $`L^2`$, where shrinking does not vanish yet $`W^{1,3}`$ oscillation control fails. | `packet_417/OPEN.md` | OPEN |
| `OPEN-417.3` | 417 | Classify what survives of the framed-loop parity after quotienting Cauchy configurations by global spatial rotations while tracking nontrivial symmetry stabilizers. | `packet_417/OPEN.md` | OPEN |
| `OPEN-417.4` | 417 | Determine the minimal dynamical work cost over a finite free-evolution interval for an approximate local return with prescribed exterior field history, given that preparation-space compensation does not guarantee causal reachability in one release. | `packet_417/OPEN.md` | OPEN |
| `OPEN-418.1` | 418 | Establish whether a genuine nonlinear asymptotic limit exists on the axial null front for a fixed nonzero compact kick amplitude, since linear spectral dispersion does not rule out long-time cumulative nonlinear exchange. | `packet_418/OPEN.md` | OPEN |
| `OPEN-418.2` | 418 | Determine the relaxation timescale for a measurable far null profile launched from an arbitrary small transverse patch given only its size and kernel projection, beyond the nearly aligned truncated-zero-mode bound. | `packet_418/OPEN.md` | OPEN |
| `OPEN-418.3` | 418 | Determine what survives of the inverse log-Laplacian optics formula when the background column is released beyond exact conformal sections or closed into a finite open-space structure. | `packet_418/OPEN.md` | OPEN |
| `OPEN-418.4` | 418 | Determine whether finitely many oriented probe measurements alongside $`B`$ and $`w`$ suffice to reconstruct the full moving-column transverse tilt vector across an entire null passage including critical points. | `packet_418/OPEN.md` | OPEN |
| `OPEN-419.1` | 419 | Determine whether a single globally smooth free evolution can reach the lower retention edge $`A_* = 0, M_* > 0`$ via infinite-time density concentration, or whether simultaneous colour-tensor and area-form constraints exclude such solutions. | `packet_419/OPEN.md` | OPEN |
| `OPEN-419.2` | 419 | Find an optimal quantitative excess $`K_* - M_*/2 > 0`$ expressed purely in terms of spatial radius, retained fraction, and a uniform energy-density ceiling rather than case-by-case colour-cutoff tests. | `packet_419/OPEN.md` | OPEN |
| `OPEN-419.3` | 419 | Determine how the sustained retention activity bounds modify when energy is measured relative to a live rotor background or an infinite through-flux column where finite total positive energy is unavailable. | `packet_419/OPEN.md` | OPEN |
| `OPEN-419.4` | 419 | Identify sufficient Cauchy-data criteria producing long-lived approximate recurrence after partial radiative escape, which neither virial balance nor colour equipartition alone constructs. | `packet_419/OPEN.md` | OPEN |
| `OPEN-420.1` | 420 | Determine what constraints follow from purely radial energy density or locally averaged isotropic spatial stresses without assuming pointwise full-$`SO(3)`$ invariance of the entire stress-energy tensor $`T^{\mu\nu}`$. | `packet_420/OPEN.md` | OPEN |
| `OPEN-420.2` | 420 | Determine whether arbitrary-order finite rotational moment isotropy survives after the causal cones of the `384`-site Euler assembly intersect, where non-group structure no longer protects symmetry beyond rank `5`. | `packet_420/OPEN.md` | OPEN |
| `OPEN-420.3` | 420 | Establish what can be stably recovered about the linked-reflection sign from a late incomplete spacetime region that no longer contains the unique rest slice $`\Pi = 0`$. | `packet_420/OPEN.md` | OPEN |
| `OPEN-420.4` | 420 | Determine whether a nonzero local linked-reflection response can emerge dynamically in one subsystem from globally zero-response data compensated elsewhere, rather than being encoded at initial preparation. | `packet_420/OPEN.md` | OPEN |
| `OPEN-421.1` | 421 | Determine the actual smooth $`D > 0`$ lifespan of the released compact equatorial ball as a function of radius $`a`$, since the interior cone horizon $`a h_0 \to \infty`$ does not exclude early shell breakdown. | `packet_421/OPEN.md` | OPEN |
| `OPEN-421.2` | 421 | Determine whether any single globally smooth open-space solution with positive retained mass $`M_* > 0`$ actually attains the upper activity edge $`K_* = M_*`$, where concentration and vanishing fixed-scale transport are forced. | `packet_421/OPEN.md` | OPEN |
| `OPEN-421.3` | 421 | Characterize which target direction measures satisfy all full Euler–Lagrange constraints beyond the tensor-divergence balance of Theorem 9.1(3), and whether the sharp measure cap bound $`\gamma(c)`$ tightens for true long-time PDE limits. | `packet_421/OPEN.md` | OPEN |
| `OPEN-421.4` | 421 | Determine what happens to the compulsory outer transition layer after a full $`2\pi`$ core turn when small out-of-equator perturbations break the real-valued angle lift, leaving only spherical distance bounds below $`\pi`$. | `packet_421/OPEN.md` | OPEN |

---
