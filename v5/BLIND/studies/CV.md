# Study CV

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. Local notation, section and equation numbers belong to this study. Verify the action and the exterior in each argument. The common starting point is [A–C](../base/CORE.md). References to original tables and computations describe the source edition. A missing line is marked below.

## 1. Model Setup, Provenance, and Epistemological Framework

### 1.1 Unmodified Pure-Root Action and Exact Conserved Currents

We study smooth classical maps $`N : \mathcal{M} \to S^2 \subset \mathbb{R}^3`$ ($`\lvert N\rvert = 1`$) on flat Minkowski spacetime $`(\mathbb{R}^{1,3}, \eta)`$ — in open three-dimensional space in §§2, 4, 8, and §§9.1/9.3, on one active spatial line (densities per unit transverse area) in §§3, 6, 7, on a prescribed long periodic longitudinal circle in §5, and on a prescribed flat transverse two-torus in §9.2 — using signature $`(-, +, +, +)`$ and the unmodified, potential-free determinantal root action at $`\alpha = 0`$:

```math
\mathcal{L}_0(N, \partial N) = 1 - \sqrt{D}, \qquad D = -\det(g_{\mu\nu}) > 0, \qquad g_{\mu\nu} = \eta_{\mu\nu} + \partial_\mu N \cdot \partial_\nu N.
```

In any local orthonormal frame of $`T_{N(t,x)} S^2`$, writing $`V = N_t`$, spatial gradient matrix $`G = (N_x, N_y, N_z)`$, spatial pullback $`C = I_2 + G G^\top`$, spacetime pullback $`M = C - V V^\top = I_2 + \partial_\mu N \otimes \partial^\mu N`$, $`d = \sqrt{\det M} = \sqrt{D} > 0`$, and $`\Lambda = d M^{-1}`$ ($`\det\Lambda = 1`$), the canonical momentum, total Hamiltonian density, vacuum-subtracted energy density $`e`$, momentum/energy flux $`S`$, spatial stress $`T`$, topological area two-form $`F_{\mu\nu}`$, and internal $`SO(3)`$ Noether current $`\mathbf{J}^\mu`$ are

```math
\Pi = \Lambda V, \qquad h = 1 + e = d + \Pi\cdot V = \sqrt{\det C + \Pi^\top C \Pi}, \qquad S_i = -\Pi\cdot N_i, \qquad T^{\mu\nu} = \eta^{\mu\nu} - \sqrt{D}\,g^{\mu\nu},
```

```math
F_{\mu\nu} = N\cdot(\partial_\mu N \times \partial_\nu N), \qquad B_i = \tfrac{1}{2}\epsilon_{ijk}\,F_{jk}, \qquad \mathbf{J}^\mu = -\sqrt{D}\,g^{\mu\nu}\,N\times \partial_\nu N, \qquad \partial_\mu T^{\mu\nu} = 0, \qquad \partial_\mu \mathbf{J}^\mu = 0.
```

Over an equatorial rotor background $`N_\infty(t) = R_3(at)e_1`$ ($`0 < a < 1`$, $`s = \sqrt{1 - a^2}`$, background Hamiltonian density $`h_\infty = 1/s`$, axial charge density $`q_\infty = a/s`$), the conserved rotor-co-rotating work density and work flux are

```math
w = h - s - a q, \qquad q = (N\times\Pi)_3, \qquad F_i = S_i - a(N\times\mathcal{L}_{N_i})_3, \qquad \partial_t w + \nabla\cdot F = 0.
```

**Normalization and symbol-disambiguation notice across §§2–9:** Because Packages `430–437` span 3D local jets and moving faces (§2), 1D moving relative cycles (§3), 2D/3D equatorial phase fronts (§4), linearized transverse height scattering (§5), 1D mechanical environments (§6), causal current-splitting ledgers (§7), 3D cylindrical rim balances (§8), and speed-`1` transverse flux locking (§9), every local symbol reused across sections ($`a, b, c, d, e, f, g, h, j, k, l, m, p, q, r, s, u, v, w, A, B, C, D, E, F, G, H, J, K, L, M, P, Q, R, S, T, U, V, W, X, Y, Z`$) is defined locally at the opening of each section without cross-section collision.

### 1.2 Sealed Provenance, Curated Archive, and Two-Tier Verification Scope

This monograph is the series' ninth **eight-package** consolidation, uniting eight consecutive sealed preregistered primary packages:

- **Package 430** (`packet_430/`, sealed commit `6c1d50725696633120faf30a7d6266900fe6e35d`, preregistration `5658df31b6cf96e0a638fb01e5d6c5cb08aee315`, stages `dac7d8b0b`, `2375527cf`, `be32eebfe`, scientific parent `ebe1c72538de32ffc5e13554d30a6286e061fc69`),
- **Package 431** (`packet_431/`, sealed commit `8985d1059ceb515a2d3f63cc6d92956fab2ab1fe`, preregistration `5be3b204abcf803bc379e70c08936faf3099f773`, stages `0896491ca`, `c85c0a80a`, `48e710bfd`, `46b532260`, `8c42f5860`, scientific parent `6c1d50725696633120faf30a7d6266900fe6e35d`),
- **Package 432** (`packet_432/`, sealed commit `9d738285a5c0401183f4be76b045cc793b9642c0`, preregistration `81a62e48c8de728a1195692f4ba3a9682b6e1130`, stages `2e6b5601a`, `b35216a8b`, `0e61b463e`, scientific parent `8985d1059ceb515a2d3f63cc6d92956fab2ab1fe`),
- **Package 433** (`packet_433/`, sealed commit `0d066c58dc5ac9961601d2d363f0243873128151`, preregistration `263c8b6eda9867bbe605fad6b34ed7a7de800dd9`, stages `fa7188af0`, `917b56ba2`, `980027530`, scientific parent `9d738285a5c0401183f4be76b045cc793b9642c0`),
- **Package 434** (`packet_434/`, sealed commit `f4e9722f6876db91ac591fe1f0fa8f5f05c9fc3b`, preregistration `d0f6edbcb1d3e53d87acac299cff835425151c41`, stages `9b1d31395`, `1f3546c2e`, `8d9268ff7`, scientific parent `0d066c58dc5ac9961601d2d363f0243873128151`),
- **Package 435** (`packet_435/`, sealed commit `f6f29ff4d62f9f39682e32fa48a45123557e88e2`, preregistration `496b0d87815ce183eba6e38f864bdf9f5f751513`, stages `01573bf9f`, `1cdb682e1`, scientific parent `f4e9722f6876db91ac591fe1f0fa8f5f05c9fc3b`),
- **Package 436** (`packet_436/`, sealed commit `db423a146115d4b3850d2639d3a88b99692f2a24`, preregistration `3f52b2945fab73a6cba60e7f181445028df531e1`, stages `ce1cf5680`, `3f9367a10`, scientific parent `f6f29ff4d62f9f39682e32fa48a45123557e88e2`),
- **Package 437** (`packet_437/`, sealed commit `a5f2dc9f9f96727ae3e02f64cd87be5d828ac2a1`, preregistration `6a83144b9ada23a207bad9912bb758095e5dabfb`, stages `02ff59441`, `25c2f02d1`, scientific parent `db423a146115d4b3850d2639d3a88b99692f2a24`).

The accompanying archive `PAPER_CV_PRIMARY_INPUTS.zip` is a deterministic **curated primary-evidence subset** bundling **63 of 155** source `SHA256SUMS` entries (`54` clean verbatim pure-PDE `.md` derivations, open ledgers, exclusion records, correction records, and test summaries — including all `8` `packet_430..437/OPEN.md` files — plus all `9` clean verbatim primary numerical certificates `packet_430..437/raw/data.json` and `packet_433/raw/first.json`), together with all `8` clean verbatim package `SHA256SUMS` manifests and root `manifest.json` (`72` ZIP members total, fixed UTC timestamp `2026-12-18 00:00:00`, `extra_len=0`, zero macOS resource forks, zero staging placeholders). All `92` omitted entries — four setup files carrying an internal repository cross-link (`430/LEVELS.md`, `430/LOAD.md`, `436/BALANCE.md`, `437/LOCK.md`), `40` workflow-linked plans/freeze/readmes/reproduction/tables notes, `16` `INPUTS.sha256`/`source table` metadata files, and `32` `science/*` scripts — are itemized by exact SHA-256 and concise neutral reason in `manifest.json`. None of the bundled JSON files contains auxiliary comparison keys or arrays, and all pure-PDE setups and theorems from the four omitted setup files are reproduced cleanly in Sections 2, 8, and 9.

**Honest scope of independent recomputation vs. primary-archive audit (`verify_paper_cv.py`):**

- **Recomputed independently from scratch in pure Python stdlib:**
  - *Package 430:* **100%** of the entire package — all `12` exact 6th-order `Fraction` polynomial Cauchy-jet expansions (`jets`), all `21` exact `4×4` Lorentzian metric determinants/inverses and moving-face tractions (`stress`), all `36` rank-one full-cycle Gauss–Legendre quadratures (`n = 16, 32, 64`) and AGM complete elliptic integrals $`K(q), E(q)`$ (`cycles`), and all `10` separatrix evaluations (`sep`).
  - *Package 431:* **100%** of `exact` (both Gaussian-rational Hirota expansions with all `81` exact zero bilinear residuals each), exact Brent root-finding for the equal-work splitting parameter $`\lambda(\varepsilon)`$, and independent pure-stdlib RK4 frame/charge ODE integration across `one`, `joined`, `odd`, and `opposite` (`level = 0`), while verifying all `24` rotating-frame slices (`level = 0, 1`) and all `21` error statistics against `raw/data.json`.
  - *Package 432:* **100%** of `bound` (`M = 64` causal-cone bounds), **100%** of `cases` (`48` implicit 3×3 pairwise-delay linear solves, Hessians, equation residuals, work and flux identities), **100%** of `peaks` (`8` composite 16-node Gauss–Legendre spectral integrals across `H = 16, 32`), and **100%** of `retarded` at `n = 22` (`10,648`-point 3D Gauss–Legendre quadrature for $`J, K`$, moments `0..4`, and all `12` `(t, R)` runs).
  - *Package 433:* **100%** of `metric` (`9` 2×2 coordinate-graph metric and normal-mass checks), **100%** of `budget` (`8` 3×3 Lorentzian metric, canonical momentum, work, and local momentum checks), **100%** of `first.json` negative control and `old factor` ratio (`1/M`), exact Gauss–Legendre integrals $`D_1, P_2`$ and analytical $`C_2, C_3`$ across all `64` `cases`, plus independent pure-stdlib `n = 40` Volterra scattering recomputations across all four `k` ($`k = 0, 0.9, k_*, 2`$, $`\varepsilon = 0.001`$, both phases).
  - *Package 434:* **100%** of the entire package — all `12` local derivative/work checks (`points`), all `10` segment confinement-cost and label-spacing bounds (`prices`), all `24` three-regime focusing tracks and equal-budget delayed-twin compensations (`n = 32, 48`, composite GL + Brent), and all `18` bounded-density clock-arrest and frozen-null-slice limits (`n = 32, 48`, composite GL + analytic tail + Brent).
  - *Package 435:* **100%** of `graphs` at `n = 10` (`9` pure-stdlib `heapq` Dijkstra shortest-path event graphs), **100%** of `cycles` (`4` periodic-environment return and transit controls at `n = 32, 48` via GL + Brent), and **100%** of `tilts` (`18` tilted-slice stability and retention bounds at `n = 24, 40` via composite GL).
  - *Package 436:* **100%** of `plane` (`6` exact `4×4` Lorentzian metric, cycle-return, and work/flux checks), **100%** of `rim` at `n = 32` (`m = 0, 8` 2D polar GL quadrature), and **100%** of `arc` at `n = 64` (`H = 1, 2, 4, 6` 2D GL quadrature).
  - *Package 437:* **100%** of the entire package — all `128` derivative-jet `4×4` Lorentzian metric and exact defect-square identities (`jets`), all `6` degree-zero torus cell quadratures and closed-loop impulse runs (`cell`, `n = 64, 96`), and all `12` drifting open conformal support runs (`boost`, `n = 64, 96`).
- **Audited directly against archived `raw/data.json`:** the remaining `20` ODE slices of Package `431`, the finer `n = 30` 3D quadrature of Package `432`, the remaining `56` Volterra rows (`n = 40, 64`) of Package `433`, the finer `n = 20` Dijkstra event graphs of Package `435`, and the finer `n = 48` `rim` and `n = 96` `arc` 2D quadratures of Package `436`.

> [Line omitted in this extract.]

---

<a id="p430"></a>
## 2. Package 430: Sixth-Order Fibre Birth, Fourth-Order Shear Precursor, and Zero-Work-Flux Traction Bounds

### 2.1 Tier I — Exact Continuum Theorems (Package 430 `SIX.md`, `LEVELS.md`, `LOAD.md`, `SHEAR.md`, `REJECTED.md`)

On an open spatial region $`\Omega \subset \mathbb{R}^3`$ at $`t = 0`$, initialize constant colour $`N(0, x) = N_0 \in S^2`$ and tangent canonical momentum $`\Pi(0, x) = P n(x)`$ with constant positive magnitude $`P > 0`$ and unit tangent direction $`n(x) = E_1\cos\beta(x) + E_2\sin\beta(x)`$ ($`E_2 = N_0 \times E_1`$, smooth local lift $`\beta`$). Set initial constants $`h = \sqrt{1 + P^2}`$, $`v = P/h`$, and spatial derivatives $`g = \nabla\beta`$, $`H = \nabla^2\beta`$, $`L = \Delta\beta`$. At $`t = 0`$, spatial rank is identically `0`, $`N_t = vn`$, $`D = h^{-2}`$, $`e = h - 1`$ (arbitrarily large at finite $`P`$), $`S = 0`$, and $`T = (1 - 1/h)I_3`$ independently of $`\beta`$. Writing $`N = N_0\cos f + (E_1\cos\psi + E_2\sin\psi)\sin f`$ with smooth signed odd $`f(t, x)`$ and even $`\psi(t, x)`$ near $`t = 0`$, Paper CIV (Package `426`) gave $`f = vt - \frac{v}{6h^2}\lvert g\rvert^2 t^3 + O(t^5)`$, $`\psi = \beta + \frac{L}{6h^2}t^2 + O(t^4)`$, and $`\mathcal{F} = \sin f\,d_x f \wedge d_x\psi = -\frac{v^2}{6h^2}t^4\,d_x\lvert g\rvert^2 \wedge d_x\beta + O(t^6)`$.

**Theorem 2.1 (Sixth-Order Area-Form Classification, Fourth-Order Shear Precursor, and Toroidal Closed-Ring Fibre Birth).**
Restrict to smooth initial data in the constant-$`(N_0, P)`$ class above with **constant positive slope** $`\lvert g\rvert = k > 0`$ throughout an open region $`\Omega`$ (so all data agree through $`\lvert\nabla n\rvert = k`$ and the $`O(t^4)`$ area two-form vanishes identically).
1. *(Exact sixth-order area form and fourth-order shear precursor.)* Solving the polar induced-metric graph equation $`g_{\mathrm{ind}}^{\mu\nu}(f_{\mu\nu} - \sin f\cos f\,\psi_\mu\psi_\nu) = 0`$ ($`g_{\mathrm{ind}} = \eta + df^2 + \sin^2 f\,d\psi^2`$, Paper CIV / Package `427`) through $`O(t^6)`$ using $`\Delta\lvert g\rvert^2 = 0 \implies g\cdot\nabla L = -\mathrm{tr}(H^2)`$ yields, on every compact subset of $`\Omega`$ over a short smooth interval,
   ```math
   \mathcal{F} = \frac{v^2}{180 h^4}\,t^6\,d_x\mathcal{R}\wedge d_x\beta + O(t^8), \qquad \mathcal{R} = 3\,\mathrm{tr}(H^2) + L^2,
   ```
   and, for unit level normal $`\nu = g/k`$ and any unit level tangent $`m \perp \nu`$ (fixed laboratory axes), the earlier fourth-order mixed shear stress precursor
   ```math
   T_{\nu m} = \frac{v^2 k}{6 h^3}\,(\partial_m L)\,t^4 + O(t^6)
   ```
   (shared identically by the moving-face traction tensor $`T - S S^\top/e`$ because $`S = O(t^3)`$).
2. *(Exact open-neighborhood equivalence.)* Possibly after shrinking the open region $`\Omega`$, the following four local conditions are **equivalent**:
   - (a) spatial rank stays $`\le 1`$ throughout $`\Omega`$ on a common short positive interval $`(0, t_0)`$;
   - (b) $`d_x\mathcal{R}\wedge d_x\beta \equiv 0`$ identically on $`\Omega`$;
   - (c) $`[t^4]T_{\nu m} \equiv 0`$ for every level tangent $`m`$ identically on $`\Omega`$ (pointwise vanishing at one isolated point is strictly weaker);
   - (d) the level surfaces of $`\beta`$ are parallel planes, concentric spheres, or coaxial circular cylinders, with $`\beta = \mathrm{const} \pm k r_{\mathrm{dist}}`$.
   *(Proof sketch.)* From $`H\nu = 0`$, normals are straight and parallel-offset principal curvatures evolve as $`\kappa_i(\ell) = \kappa_i/(1 + \ell\kappa_i)`$, so $`\mathcal{R}(\ell)/k^2 = 3\sum_i \kappa_i(\ell)^2 + (\sum_i \kappa_i(\ell))^2`$ has non-cancelling poles at $`-1/\kappa_i`$ of leading weight $`3m + m^2`$ for multiplicity $`m`$; constancy along connected level pieces fixes both principal curvatures identically, and the Gauss–Codazzi equations ($`(\nabla_1 S)e_2 = (\nabla_2 S)e_1`$) force either $`\kappa_1 = \kappa_2`$ (planes/spheres) or $`\kappa_1\kappa_2 = 0`$ with constant zero-curvature axis (coaxial cylinders). Conversely, under (d) symmetry and finite speed preserve spatial rank $`\le 1`$ until boundary arrival. For inhomogeneous $`v(x) > 0`$, the earliest test drops to $`\mathcal{F} = t^2 v\,d_x v\wedge d_x\beta + O(t^4)`$.
3. *(Toroidal closed-circle regular preimages vs. matched-2-jet cylinder control.)* On a nested toroidal layer $`s = \sqrt{(\rho - R)^2 + z^2}`$ ($`0 < s_1 < s < s_2 < R`$) with $`\beta = ks`$, at the top point $`\gamma = \pi/2`$ (local Cartesian $`x`$ along $`\rho`$, $`y`$ azimuthal, $`z`$ vertical) one has exact leading coefficients
   ```math
   [t^4]T_{zx} = \frac{v^2 k^2}{6 h^3 s R}, \qquad [t^6]\mathcal{F}_{xz} = \frac{v^2 k^3}{90 h^4 s^2 R},
   ```
   whereas the paired cylindrical control $`\beta = k\sqrt{x^2 + (s + z)^2}`$ shares identical $`(\beta, \nabla\beta, \nabla^2\beta)`$ at the origin yet has both coefficients identically `0`. By axial symmetry and Sard's theorem, for every sufficiently small $`t > 0`$ the toroidal evolution (also smoothly cut off in $`P`$ to finite total energy inside a wider axisymmetric torus) contains an open set of regular target values whose preimage components are smooth unlinked closed circles — without asserting nonzero Hopf degree, fixed target colour across $`t`$, or a uniform lifespan as $`P \to \infty`$.

**Theorem 2.2 (Universal Zero-Work-Flux Traction Bound and Sign-Reversing Exact Rank-One Cycles).**
1. *(Moving-face normal traction bound.)* At any smooth point with $`e > 0`$ and unit face normal $`m`$, moving the measuring face at the zero-relative-work-flux speed $`S_m/e`$ removes advective momentum transfer and yields the normal momentum transfer
   ```math
   p_* = T_{mm} - \frac{S_m^2}{e} = 1 - \frac{\det(I_2 + G_\parallel^\top G_\parallel)}{h} - \frac{S_m^2}{he} \le \frac{e}{1 + e} < 1, \qquad h = 1 + e,
   ```
   where $`G_\parallel`$ collects derivatives tangent to the face ($`\det(I_2 + G_\parallel^\top G_\parallel) = 1 + \mathrm{tr}(G_\parallel^\top G_\parallel) + \mathcal{F}_{12}^2`$). Equality holds iff $`G_\parallel = 0`$ and $`S_m = 0`$; at spatial rank `2` the upper bound is strict for every face. At spatial rank $`\le 1`$, the exact sharp range is
   ```math
   -e \le p_* \le \frac{e}{h},
   ```
   attaining $`-e`$ at $`\Pi = 0`$ with tangential slope $`a^2 = h^2 - 1`$: positive pressure without work inflow is universally capped below `1` in action units, whereas tension can grow linearly with $`e`$.
2. *(Exact rank-one cycles and sign-switching full-cycle transverse pressure.)* Initializing $`N_0 = e_3`$, $`\Pi = P(\cos kx, \sin kx, 0)`$ yields the exact globally rank-$`\le 1`$ solution $`N = (\sin f(t)\cos kx, \sin f(t)\sin kx, \cos f(t))`$ with $`f(0) = 0`$, $`\dot f(0) = v = P/h`$, $`h^2\dot f^2 = P^2 - k^2\sin^2 f`$, $`\sqrt{D} = (1 + k^2\sin^2 f)/h`$, $`e = h - 1`$, $`S \equiv 0`$, $`T_{xx} = e/h`$, and $`T_{yy} = T_{zz} = 1 - (1 + k^2\sin^2 f)/h = 1 - h c_y^2`$ (where graph characteristic speeds satisfy $`c_x^2 = 1/h^2`$, $`c_y^2 = 1 - \dot f^2`$).
   - *Rotating branch ($`0 < k < P`$, $`q = k/P`$):* period $`4h K(q)/P`$ and cycle mean $`\overline{T_{yy}} = \frac{e - P^2[1 - E(q)/K(q)]}{h}`$, strictly decreasing from $`e/h > 0`$ to $`-e < 0`$ with a unique zero at each $`P`$.
   - *Separatrix ($`k = P`$):* $`\sin f = \tanh(vt)`$ and $`T_{yy}(t) = -e + (P^2/h)\,\mathrm{sech}^2(vt)`$, crossing zero at $`t_* = \mathrm{arctanh}(1/\sqrt{h + 1})/v`$ and approaching $`-e`$ asymptotically.
   - *Oscillating branch ($`k > P`$, $`q = P/k`$):* period $`4h K(q)/k`$ and cycle mean $`\overline{T_{yy}} = \frac{e - k^2[1 - E(q)/K(q)]}{h}`$, strictly increasing with $`k`$ from $`-e`$ to $`-e^2/(2h) < 0`$.
   Finally, for compactly supported $`P(x)`$ at constant $`(N_0, n)`$ (preserving spatial rank $`\le 1`$ on a great circle), integrating $`\frac{d}{dt}\int_{x\cdot m > 0} S_m\,d^3x = \int_{x\cdot m = 0} T_{mm}\,dA`$ with initial right-hand side $`\int_{x\cdot m = 0}(1 - 1/\sqrt{1 + P^2})\,dA > 0`$ demonstrates short-time opposite half-space momentum transfer without colour fibres (without proving closed-shell net force or equilibrium). $`\square`$

### 2.2 Tier II — Verified Numerical Certificates (Package 430 `raw/data.json`, Tables 1–4)

**Table 1 (Package 430 — Exact Rational Sixth-Order Area-Form and Fourth-Order Shear Jet Coefficients (`jets`)).**
All `12` rational 6th-order Cauchy expansions across three $`(P, k, R, s)`$ sets (`h = 5/4, 61/11, 841/41`) and four geometries (`torus, cylinder, sphere, plane`), independently recomputed via exact `Fraction` polynomial arithmetic. All `5` exact rational residual statistics vanish identically: `area` `0` (exact), `stress` `0` (exact), `shear` `0` (exact), `flux` `0` (exact), `work` `0` (exact). Note that $`\mathcal{F}_{xz} = -F_{zx}`$, and `cylinder` matches the `torus` initial 2-jet while having zero $`T_{zx}`$ and $`\mathcal{F}_{xz}`$.

| Geometry | $`P`$ | $`k`$ | $`R`$ | $`s`$ | $`[t^4]T_{zx}`$ | $`[t^6]\mathcal{F}_{xz}`$ |
|---|---:|---:|---:|---:|---:|---:|
| torus | `3/4` | `2` | `3` | `1` | `128/3125` | `1024/234375` |
| cylinder | `3/4` | `2` | `3` | `1` | `0` | `0` |
| sphere | `3/4` | `2` | `3` | `1` | `0` | `0` |
| plane | `3/4` | `2` | `3` | `1` | `0` | `0` |
| torus | `60/11` | `3` | `5` | `2` | `718740/844596301` | `790614/51520374361` |
| cylinder | `60/11` | `3` | `5` | `2` | `0` | `0` |
| sphere | `60/11` | `3` | `5` | `2` | `0` | `0` |
| plane | `60/11` | `3` | `5` | `2` | `0` | `0` |
| torus | `840/41` | `1` | `4` | `1` | `2026277400/420707233300201` | `5538491560/353814783205469041` |
| cylinder | `840/41` | `1` | `4` | `1` | `0` | `0` |
| sphere | `840/41` | `1` | `4` | `1` | `0` | `0` |
| plane | `840/41` | `1` | `4` | `1` | `0` | `0` |

**Table 2 (Package 430 — Zero-Work-Flux Moving-Face Traction $`p_* = T_{mm} - S_m^2/e`$ Across Ranks `0, 1, 2` (`stress`)).**
Representative `7` of `21` `4×4` Lorentzian metric tests (`j = 0, 1, 2` at rank `0`; `j = 0, 6` at ranks `1, 2`), all `21` independently recomputed in pure stdlib. Outward residual ceilings across all `21` tests: `upper` $`\le 1.111 \times 10^{-16}`$, `lower` `0` (exact), `traction` $`\le 2.492 \times 10^{-13}`$, `subtract` `0` (exact), `metric` $`\le 1.933 \times 10^{-12}`$, `rest` $`\le 1.111 \times 10^{-16}`$.

| Rank | $`j`$ | $`e`$ | Flux $`S_m`$ | $`T_{mm}`$ | $`p_*`$ | Transverse Formula | Ceiling $`e/(1 + e)`$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `0` | `0` | `0.8055733131` | `0` | `0.4461592932` | `0.4461592932` | `0.4461592932` | `0.4461592932` |
| `0` | `1` | `1.037508582` | `0` | `0.5092045213` | `0.5092045213` | `0.5092045213` | `0.5092045213` |
| `0` | `2` | `1.293721989` | `0` | `0.5640273735` | `0.5640273735` | `0.5640273735` | `0.5640273735` |
| `1` | `0` | `1.795334504` | `-1.12046494` | `0.7276306902` | `0.02835059577` | `0.02835059577` | `0.6422610609` |
| `1` | `6` | `37.24226602` | `23.58856831` | `14.01821522` | `-0.9223513485` | `-0.9223513485` | `0.9738509219` |
| `2` | `0` | `2.573762809` | `-1.249005216` | `0.3249588238` | `-0.2811630861` | `-0.2811630861` | `0.7201828847` |
| `2` | `6` | `76.34164557` | `26.24827756` | `-21.94436979` | `-30.96922207` | `-30.96922207` | `0.9870703553` |

**Table 3 (Package 430 — Exact Rank-One Rotating and Oscillating Full-Cycle Transverse Pressure (`cycles`, $`n = 64`$)).**
All `12` finest-grid (`n = 64`) cycles across $`P = 1, 12`$ and $`k/P \in \{0.2, 0.75, 0.98, 1.05, 1.5, 4\}`$ (all `36` rows at `n = 16, 32, 64` independently recomputed via GL + AGM elliptic integrals). Outward ceilings across all `36` cycles: `longitudinal` $`\le 2.110 \times 10^{-15}`$, `transverse` $`\le 2.221 \times 10^{-15}`$, `period` $`\le 2.678 \times 10^{-7}`$, `average` $`\le 6.595 \times 10^{-8}`$, `grid` $`\le 2.678 \times 10^{-7}`$.

| $`P`$ | $`k`$ | Cycle Period | Quadrature Mean $`\overline{T_{yy}}`$ | Analytic Elliptic Mean |
|---:|---:|---:|---:|---:|
| `1` | `0.2` | `8.976680126` | `0.278678921` | `0.278678921` |
| `1` | `0.75` | `10.81019066` | `0.07364910323` | `0.07364910323` |
| `1` | `0.98` | `17.08924607` | `-0.168423372` | `-0.168423372` |
| `1` | `1.05` | `14.07446408` | `-0.1587464249` | `-0.1587464249` |
| `1` | `1.5` | `6.824683508` | `-0.08652090969` | `-0.08652090969` |
| `1` | `4` | `2.257427399` | `-0.06351224373` | `-0.06351224373` |
| `12` | `2.4` | `6.36947309` | `0.6765631351` | `0.6765631351` |
| `12` | `9` | `7.670454728` | `-2.790889317` | `-2.790889317` |
| `12` | `11.76` | `12.12580725` | `-6.884805055` | `-6.884805055` |
| `12` | `12.6` | `9.986645282` | `-6.721149085` | `-6.721149085` |
| `12` | `18` | `4.842507178` | `-5.499675337` | `-5.499675337` |
| `12` | `48` | `1.601775141` | `-5.110554106` | `-5.110554106` |

**Table 4 (Package 430 — Exact Separatrix ($`k = P`$) Transverse Load $`T_{yy}(t) = -e + (P^2/h)\,\mathrm{sech}^2(vt)`$ (`sep`)).**
All `10` separatrix samples across $`P = 1, 12`$ and $`t \in \{0, 0.1, 0.5, 2, 4\}`$, independently recomputed. Outward residual ceiling: `separatrix` $`\le 1.999 \times 10^{-15}`$.

| $`P`$ | $`t`$ | Numerical Load $`1 - \sqrt{D}`$ | Analytic $`T_{yy}(t)`$ |
|---:|---:|---:|---:|
| `1` | `0` | `0.2928932188` | `0.2928932188` |
| `1` | `0.1` | `0.2893694367` | `0.2893694367` |
| `1` | `0.5` | `0.2113808238` | `0.2113808238` |
| `1` | `2` | `-0.2651758926` | `-0.2651758926` |
| `1` | `4` | `-0.4044011613` | `-0.4044011613` |
| `12` | `0` | `0.9169545201` | `0.9169545201` |
| `12` | `0.1` | `0.7989756328` | `0.7989756328` |
| `12` | `0.5` | `-1.621818366` | `-1.621818366` |
| `12` | `2` | `-10.18538707` | `-10.18538707` |
| `12` | `4` | `-11.02510975` | `-11.02510975` |

---

<a id="p431"></a>
## 3. Package 431: Moving-Rotor Spectral Quantization, Equal-Budget Splitting, and Half-Period Antipodal Parity

### 3.1 Tier I — Exact Continuum Theorems (Package 431 `RETURN.md`, `MODES.md`, `DOUBLE.md`, `SPLIT.md`, `OPPOSITE.md`, `PARITY.md`, `REJECTED.md`)

On one active spatial line (all integrals per unit transverse area) over a uniform equatorial rotor $`N \to R_3(at + \delta_\pm)e_1`$ ($`0 < a < 1`$, $`s = \sqrt{1 - a^2}`$, normalized to $`\delta_- = 0`$), consider smooth $`D > 0`$ exact solutions satisfying the localized moving relative-cycle condition for some $`L > 0`$ and $`\lvert u\rvert < s`$:

```math
(N, \Pi)(t + L, x + uL) = R_3(aL)(N, \Pi)(t, x),
```

with exponential decay of deviations and derivatives to the rotor limits at both ends uniformly over a period. Using the Paper XCI (Package `345`) energy coordinate $`d\sigma = h\,dx - p\,dt`$ ($`x_{tt}\rvert_\sigma = x_{\sigma\sigma}`$), the two characteristic invariants $`(1 + p)/h = A(t + \sigma)`$ and $`(1 - p)/h = B(t - \sigma)`$ become periodic with nonzero periods (since $`\lvert u\rvert < s`$) and equal asymptotic limit $`s`$, forcing pointwise background mechanics everywhere:

```math
h \equiv \frac{1}{s}, \qquad p \equiv 0, \qquad \Pi \equiv \frac{N_t}{s}, \qquad \sqrt{D} = s(1 + \lvert N_x\rvert^2).
```

Rescaling $`\tau = at`$, $`X = ax/s`$, $`N = n(\tau, X)`$ gives $`n_{\tau\tau} - n_{XX} \parallel n`$, $`\lvert n_\tau \pm n_X\rvert = 1`$, and rotor work form $`(w\,dx - F\,dt)/a = r\,dX - l\,d\tau`$ with $`r = 1 - (n\times n_\tau)_3`$, $`l = (n\times n_X)_3`$, $`\lvert l\rvert \le r`$, and total work $`W = a\int r\,dX = -a\Delta Q_3 \ge 0`$ (zero only for the bare rotor). Let $`\phi`$ be the oriented angle from $`n_\tau + n_X`$ to $`n_\tau - n_X`$ around $`n`$, in the zero-lift sector $`\phi \to 0`$ at both spatial infinities. Passing to co-moving coordinates $`b = \sinh y`$, $`c = \cosh y`$, $`u = sb/c`$, $`\tau = cT + bZ`$, $`X = bT + cZ`$, $`P = aL/c`$, the positive frame $`G = (n, e, H)`$ ($`n_\tau = \cos(\phi/2)e`$, $`n_X = -\sin(\phi/2)H`$) satisfies $`\phi_{TT} - \phi_{ZZ} + \sin\phi = 0`$ and $`G_Z = G[\Omega_Z]_\times`$, $`G_T = G[\Omega_T]_\times`$ with $`\Omega_Z = (-\phi_T/2, c\sin\frac{\phi}{2}, b\cos\frac{\phi}{2})`$ and $`\Omega_T = (-\phi_Z/2, b\sin\frac{\phi}{2}, c\cos\frac{\phi}{2})`$.

**Theorem 3.1 (Spectral Period Quantization, Equal-Phase Velocity Selection, and Equal-Budget Joint-Localization Instability).**
1. *(Exact phase-work derivative and spectral quantization.)* Lifting the frame system to $`SU(2)`$ with spectral variable $`z = e^y`$ ($`b = (z - z^{-1})/2`$, $`c = (z + z^{-1})/2`$), the transmission determinant $`A(z) = \det(L, R)`$ is analytic on $`\mathrm{Im}\,z > 0`$, approaches `1` uniformly as $`z \to 0, \infty`$ (proved via gauge transforms $`B = \exp(\mp i\phi\sigma_1/4)`$ and off-diagonal elimination), has unimodular boundary values $`e^{i\delta} = A^{-2}`$ on $`\mathbb{R}_{>0}`$, and possesses only simple zeros on $`\lvert z\rvert = 1`$ paired as $`\pm\omega_m + i\kappa_m`$ for a finite subset of **distinct** integers $`0 < m < P/(2\pi)`$ ($`\omega_m = 2\pi m/P`$, $`\kappa_m = \sqrt{1 - \omega_m^2}`$). Consequently,
   ```math
   \delta'(y) = -\frac{W(y)}{a}, \qquad \delta = 4\sum_m \arg(b + i\kappa_m) \pmod{2\pi}, \qquad W = 4ac\sum_m \frac{\kappa_m}{b^2 + \kappa_m^2}.
   ```
   Enforcing equal rotor phase at both ends ($`\delta \equiv 0 \pmod{2\pi}`$) for $`b > 0`$ requires
   ```math
   \sum_m \arctan\!\left(\frac{\kappa_m}{b}\right) = \frac{j\pi}{2} \qquad (j \in \mathbb{Z}_{>0}),
   ```
   giving exactly $`M - 1`$ positive roots $`b`$ (and $`M - 1`$ negative roots, plus $`b = 0`$) for $`M`$ active frequency pairs. Therefore **every nontrivial moving equal-phase cycle requires $`M \ge 2`$ and $`P > 4\pi`$**; no nontrivial localized periodic linear oscillation exists.
2. *(Exact smooth realization and equal-budget splitting.)* For every finite set of distinct $`0 < \omega_j = 2\pi m_j/P < 1`$ and arbitrary real centre/phase shifts $`(d_j, \beta_j)`$, the Hirota determinant $`f = \det(I + iM) = \sum_I i^{\lvert I\rvert}\prod_{l\in I} E_l \prod_{l < h \in I} a_{lh}`$ ($`p_i = \kappa_j \pm i\omega_j`$, $`a_{il} = [(p_i - p_l)/(p_i + p_l)]^2`$) is everywhere nonvanishing (by Gram-matrix similarity $`MJ = B > 0`$) and defines a smooth exact solution $`\phi = 4\arg f`$ realizing the exact mode list (with $`b^2 = \kappa_1\kappa_2`$, $`W = 8ac/(\kappa_1 + \kappa_2)`$ for two modes). Allowing distinct rapidities $`y_1 \neq y_2`$ in the same determinant preserves smoothness, zero lift, exact phase additivity $`\delta = 4\sum_j \arg(b_j + i\kappa_j)`$, and exact work additivity $`W = \sum_j 4a c_j \kappa_j/(b_j^2 + \kappa_j^2)`$. Perturbing $`\kappa_j = \lambda(\varepsilon)\kappa_{j0}`$, $`b_{1,2} = \lambda(\varepsilon)b_0 e^{\pm\varepsilon}`$ around $`(\kappa_{10}, \kappa_{20}) = (3/5, 4/5)`$ ($`P = 10\pi`$, $`b_0 = \sqrt{12}/5`$, $`c_0 = \sqrt{37}/5`$, $`W/a = 8\sqrt{37}/7`$) via the implicit function theorem ($`\partial_\lambda W\rvert_{\lambda=1} = -W/c_0^2 \neq 0`$) produces smooth initial data arbitrarily close in any Sobolev norm with **identical** $`W, p = 0, h = 1/s`$, zero transverse vector charge, and identical $`\Delta\mathbf{Q}`$, yet relative laboratory velocity $`2sb_0\varepsilon/c_0^3 + O(\varepsilon^2) \neq 0`$, so for every finite window radius $`R > 0`$ and every small $`\varepsilon \neq 0`$,
   ```math
   \limsup_{t\to\infty}\sup_z \int_{z-R}^{z+R} w\,dx \le \max(W_1, W_2) \longrightarrow \tfrac{1}{2}W.
   ```
   Joint localization of the two-mode cycle is therefore unstable under equal-budget perturbations, even though each component persists individually with a lengthening phase-shifted rotor strip between them.

**Theorem 3.2 (Necessary Odd Parity and Exact Shortest Moving Half-Period Antipodal Cycle).**
Impose exact half-period antipodal reversal on the moving relative-cycle class above:
```math
(N, \Pi)(t + L/2, x + uL/2) = -(N, \Pi)(t, x) \qquad \forall\,(t, x) \in \mathbb{R}^2.
```
1. *(Parity obstruction.)* Asymptotics at infinity force $`K = cP/(2\pi)`$ (the number of background rotor turns in the co-moving frame over a full period) to be an **odd integer**, while sign reversal of oriented area $`N\cdot(N_t\times N_x) = -a^2\sin\phi/(2s)`$ forces $`\phi(T + P/2, Z) = -\phi(T, Z)`$. Half-period spectral monodromy satisfies $`ML = e^{-ic_{\mathrm{sp}}P/4}\sigma_3 L`$, $`MR = -e^{ic_{\mathrm{sp}}P/4}\sigma_3 R`$ with spectral parameter $`c_{\mathrm{sp}} = (z + z^{-1})/2`$ (distinct from the physical boost factor $`c = \cosh y`$ in $`K = cP/(2\pi)`$, and equal to $`\pm 2\pi m/P`$ at a zero of $`A(z)`$), so at every zero of $`A(z)`$ one has $`e^{ic_{\mathrm{sp}}P/2} = -1`$, forcing **every** active mode integer $`m`$ to be **odd**.
2. *(Unique shortest moving parameters and charge/area symmetry.)* For $`u \neq 0`$ on equal asymptotic phases, at least two distinct positive odd integers $`m < n`$ are required, forcing $`K \ge P/(2\pi) > 3`$, hence $`K \ge 5`$. At the minimal odd triple $`(m, n, K) = (1, 3, 5)`$, $`B^2 = (K^4 - m^2 n^2)/(2K^2 - m^2 - n^2) = 77/5`$, fixing the minimum laboratory period and its corresponding speed magnitude and rotor work in this moving sector:
   ```math
   L_{\min} = \frac{10\pi}{a}, \qquad \frac{\lvert u\rvert}{s} = \sqrt{\frac{48}{125}}, \qquad \frac{W}{a} = 2\sqrt{10},
   ```
   with $`\kappa_1^2 = 72/77`$, $`\kappa_2^2 = 32/77`$, $`b^2 = 48/77`$, $`c^2 = 125/77`$, achieved explicitly by the Hirota construction (with arbitrary free component shifts, and equally subject to the equal-budget splitting of Theorem 3.1). Under the half-period reversal $`(N, \Pi) \mapsto -(N, \Pi)`$, the Noether vector charge density $`N\times\Pi`$ and flux $`N\times\mathcal{L}_{N_x}`$ are **strictly pointwise even** (no opposite conserved charges arise from half-period shifting), whereas the oriented area density $`N\cdot(N_t\times N_x)`$ is **strictly pointwise odd**; comparing at identical background rotor phase reduces antipodal reversal to vertical reflection $`D_3 = \mathrm{diag}(1, 1, -1)`$. $`\square`$

### 3.2 Tier II — Verified Numerical Certificates (Package 431 `raw/data.json`, Tables 5–7)

**Table 5 (Package 431 — Exact Gaussian-Rational Bilinear Verification of Two-Frequency Hirota Determinant (`exact`)).**
Both rational-scale checks (`scale = 3, 2`) independently recomputed in pure stdlib `Fraction` arithmetic over $`\mathbb{Q}(i)`$: all `16` exponential terms and all `81` bilinear PDE residuals vanish identically.

| Scale Numerator | Active Terms | Mixed 4-Factor Coefficient | Exact Zero Bilinear Residuals |
|---:|---:|---:|---:|
| `3` | `16` | `1/2401` | `81` |
| `2` | `16` | `1369/375769` | `81` |

**Table 6 (Package 431 — Direct Rotating-Frame Reconstruction of All Twelve Localized Relative-Cycle Slices (`runs`, Finest `level = 1`)).**
All `12` slices at finest ODE tolerance (`level = 1`; `one, joined, odd, opposite` at `level = 0` also independently integrated via pure-stdlib RK4, and equal-work splitting `scale` independently solved via Brent). Outward residual ceilings across all `24` slices (`level = 0, 1`): `frame` $`\le 3.984 \times 10^{-10}`$, `phase` $`\le 2.010 \times 10^{-10}`$, `work` $`\le 8.237 \times 10^{-9}`$, `transverse` $`\le 6.253 \times 10^{-9}`$, `sphere` $`\le 8.496 \times 10^{-10}`$, `tangent` $`\le 2.733 \times 10^{-10}`$, `constraints` $`\le 6.736 \times 10^{-10}`$, `charge` `0` (exact), `area` $`\le 5.552 \times 10^{-17}`$, `refine probes` $`\le 4.069 \times 10^{-10}`$, `refine Q` $`\le 8.168 \times 10^{-9}`$, `refine edge` $`\le 3.980 \times 10^{-10}`$, `same phase` $`\le 2.010 \times 10^{-10}`$, `fixed work` $`\le 8.237 \times 10^{-9}`$, `shortest` $`\le 3.056 \times 10^{-9}`$, `full turn` $`\le 1.857 \times 10^{-10}`$, `turn area` $`\le 2.144 \times 10^{-10}`$, `phase slope` $`\le 2.526 \times 10^{-8}`$.

| Slice | Modes | $`\tau`$ | $`b_1`$ | $`b_2`$ | Asymptotic Phase $`\delta`$ | $`\Delta Q_3`$ | Probe-1 Area |
|---|---:|---:|---:|---:|---:|---:|---:|
| one | `1` | `0.61` | `0.692820323` | `—` | `2.854897516` | `-3.475864303` | `0.2976300643` |
| joined | `2` | `0.61` | `0.692820323` | `0.692820323` | `5.298346312e-13` | `-6.951728606` | `-0.05780006895` |
| separated | `2` | `2.1` | `0.692820323` | `0.692820323` | `1.002938151e-12` | `-6.951728606` | `0.2990662831` |
| period | `2` | `38.82912416` | `0.692820323` | `0.692820323` | `1.149075262e-12` | `-6.951728606` | `-0.05780006895` |
| half | `2` | `19.71956208` | `0.692820323` | `0.692820323` | `-7.668575635e-13` | `-6.951728606` | `0.4860634595` |
| open | `2` | `0.61` | `0.842820323` | `0.842820323` | `-0.7711696054` | `-6.031619777` | `0.1161801776` |
| minus | `2` | `0.61` | `0.692720323` | `0.692720323` | `0.0005714698133` | `-6.95240662` | `-0.05793270449` |
| plus | `2` | `0.61` | `0.692920323` | `0.692920323` | `-0.0005713873337` | `-6.95105068` | `-0.05766744908` |
| split | `2` | `0.61` | `0.7377522432` | `0.6286709918` | `3.561143593e-13` | `-6.951728606` | `-0.06946118766` |
| late | `2` | `110` | `0.7377522432` | `0.6286709918` | `4.056098191e-13` | `-6.951728606` | `0.006945803368` |
| odd | `2` | `0.61` | `0.789542034` | `0.789542034` | `-4.138214721e-13` | `-6.32455532` | `-0.4263456221` |
| opposite | `2` | `16.31796327` | `0.789542034` | `0.789542034` | `-4.103599772e-13` | `-6.32455532` | `0.4263456221` |

**Table 7 (Package 431 — Half-Period Antipodal Reversal (`1, 3, 5` Odd Modes) vs. Mixed-Parity Control (`3, 4` Modes, `level = 1`)).**
All `4` probe points comparing `odd` vs. `opposite` (exact sign flip of $`n`$ and oriented area, exact preservation of $`(n\times n_\tau)_3`$) against the `joined` vs. `half` mixed-parity control (nonzero $`\max\lvert n_{\mathrm{joined}} + n_{\mathrm{half}}\rvert > 1.08`$). Outward ceilings across both levels: `antipode` $`\le 4.497 \times 10^{-15}`$, `even charge` $`\le 1.818 \times 10^{-15}`$, `odd area` $`\le 1.111 \times 10^{-15}`$.

| Probe | $`n_1`$ (`odd`) | $`n_1`$ (`opposite`) | $`q_3`$ (`odd`) | $`q_3`$ (`opposite`) | Area (`odd`) | Area (`opposite`) | Control $`\lVert n_{\mathrm{joined}} + n_{\mathrm{half}}\rVert_\infty`$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `1` | `0.7451319377` | `-0.7451319377` | `0.6664375291` | `0.6664375291` | `-0.4263456221` | `0.4263456221` | `1.19297736` |
| `2` | `-0.6572160163` | `0.6572160163` | `0.08899115229` | `0.08899115229` | `0.1596959673` | `-0.1596959673` | `1.205960146` |
| `3` | `-0.8848938004` | `0.8848938004` | `-0.001591037307` | `-0.001591037307` | `-0.009142594491` | `0.009142594491` | `1.191385428` |
| `4` | `-0.0563946469` | `0.0563946469` | `0.03775781011` | `0.03775781011` | `0.3353290975` | `-0.3353290975` | `1.088707937` |

---

<a id="p432"></a>
## 4. Package 432: Three-Forward-Front Cubic Return Flow and Coherent Reverse-Frequency Selection

### 4.1 Tier I — Exact Continuum Theorems (Package 432 `FRONTS.md`, `THREE.md`, `WINDOW.md`, `RHYTHM.md`, `REJECTED.md`)

On the exact equatorial invariant submanifold $`N = (\cos\Phi, \sin\Phi, 0)`$ over a uniform rotor $`0 < a < 1`$ ($`s = \sqrt{1 - a^2}`$) in open three-dimensional space, apply the Lorentz graph rotation $`T = (t - a\Phi)/s`$, $`f = (\Phi - at)/s`$ (regular whenever $`1 + af_T > 0`$). The exact Euler–Lagrange equation reduces to the quasilinear scalar wave equation

```math
\square f = \frac{\partial^\mu f\,\partial^\nu f\,f_{\mu\nu}}{\Delta}, \qquad \square = -\partial_T^2 + \nabla^2, \qquad \Delta = 1 - f_T^2 + \lvert\nabla f\rvert^2,
```

while the Paper LXXVII (Package `287`) rotor work density and flux satisfy $`F_i\,dt = s P_i\,dT`$ and $`w = s[e_f - af_T\lvert\nabla f\rvert^2/((1 + af_T)\sqrt{\Delta})]`$ with $`e_f = (1 + \lvert\nabla f\rvert^2)/\sqrt{\Delta} - 1`$ and $`P_i = -f_T f_i/\sqrt{\Delta}`$.

**Theorem 4.1 (Two-Front Non-Return Obstruction, Three-Forward-Front Compact Cubic Source, and Genuine Backward Influx After Exact Silence).**
1. *(Two-front exact pairwise delay and single-projection obstruction.)* For any two non-collinear unit directions $`\nu_i, \nu_j`$ ($`D_{ij} = 1 - \nu_i\cdot\nu_j`$) and small smooth compact profiles $`g_i = \varepsilon G_i(u_i)`$ ($`u_i = T - \nu_i\cdot\mathbf{x}`$), the implicit graph $`u_i = \alpha + \frac{1}{2}D_{ij}\int_{-\infty}^\beta g_j'^2`$, $`u_j = \beta + \frac{1}{2}D_{ij}\int_{-\infty}^\alpha g_i'^2`$, $`f_{ij} = g_i(\alpha) + g_j(\beta)`$ solves the exact nonlinear PDE with **zero** post-collision radiation (only constant phase delays). Independently of amplitude, any exact history of the form $`f(T - cx, y, z)`$ with a single $`c > 0`$ has $`P_x = c f_T^2/\sqrt{\Delta} \ge 0`$ everywhere, excluding negative work flux across any fixed $`x`$-plane.
2. *(Three forward fronts, nonvanishing backward Radon projection, and algebraic tail.)* Take three forward unit directions in the $`(x, y)`$-plane, $`\nu_1 = (c, d)`$, $`\nu_2 = (c, -d)`$ ($`0 < c < 1`$, $`d = \sqrt{1 - c^2}`$), and $`\nu_3 = (1, 0)`$, with Jacobian $`J = 2d(1 - c) > 0`$ and nonzero smooth compactly supported profiles $`G_1, G_2, G_3`$. Defining the implicit three-front pairwise control $`u_i = \alpha_i + \frac{1}{2}\sum_{j\neq i} D_{ij}\int_{-\infty}^{\alpha_j} g_j'^2`$, $`f_{\mathrm{pair}} = \sum_i g_i(\alpha_i)`$ (exact outside the compact triple overlap), the true solution launched prior to triple overlap satisfies $`f = f_{\mathrm{pair}} + \varepsilon^3 U + O(\varepsilon^5)`$ on any fixed finite causal cone (closed via standard $`H^m`$ energy estimates, $`m \ge 5`$), where $`U`$ has zero initial data and solves
   ```math
   (\partial_T^2 - \partial_x^2 - \partial_y^2)U = S, \qquad S = -2\sum_{i=1}^3 D_{ij}D_{ik}\,G_i''(u_i)G_j'(u_j)G_k'(u_k).
   ```
   Omitting any single input makes $`S \equiv 0`$. Setting $`\lambda = (1, 1, -1 - c)/(1 - c)`$ ($`q = T + x = \lambda\cdot u`$) and $`B(q) = \int \delta(q - \lambda\cdot u)\prod_i G_i(u_i)\,d^3u`$, the exact backward Radon projection is
   ```math
   S_-(q) = \int S\,\delta(q - T - x)\,dT\,dx\,dy = K\,B^{(4)}(q), \qquad K = \frac{6(1 + c)^2}{J(1 - c)^2} > 0,
   ```
   which is **never identically zero** for any nonzero smooth compactly supported $`G_i`$ (as the product of three nonzero entire Fourier transforms cannot vanish identically). At a receiver $`x = -R, y = O(1), T = R + \sigma`$ (limit order: fix compact $`I`$, take $`R`$ large, then $`\varepsilon`$ small),
   ```math
   U = R^{-1/2}A(\sigma) + O(R^{-3/2}), \qquad A(\sigma) = \frac{1}{2\pi\sqrt{2}}\int_{-\infty}^\sigma \frac{S_-(q)}{\sqrt{\sigma - q}}\,dq, \qquad U_T, U_x = R^{-1/2}A'(\sigma) + O(R^{-3/2}),
   ```
   with $`U_y = O(R^{-3/2})`$ and late algebraic tail $`A(\sigma) \sim C\sigma^{-9/2 - l}`$ ($`C \neq 0`$, $`l = \sum l_i`$ the sum of first nonvanishing moment orders of $`G_i`$), ruling out exact compact profile reproduction in the leading far waveform.
3. *(Finite-energy 3D launch and exact empty intermediate window.)* Cutting off the initial data smoothly outside a causal ball of radius $`(M + 1)R + C`$ at $`T_0 = -MR`$ ($`M`$ large enough that $`-v(M - v) + \sqrt{1 - v^2}\sqrt{(M + 1)^2 - (M - v)^2} < 0`$ for all $`v \in [c, 1]`$) places the entire finite-energy ($`O(\varepsilon^2)`$) 3D Cauchy data strictly left of the receiving cylinder $`-R - h < x < -R`$, $`y^2 + z^2 < 1`$. After forward passage of all three fronts ($`F_x \ge 0`$), the cylinder returns to the **exact** bare rotor ($`w \equiv 0`$) throughout an interval around $`t = 0`$, before the backward wave enters across the right face $`x = -R`$ and increases cylinder work by
   ```math
   \Delta W_{\mathrm{cyl}} = \frac{\pi s\varepsilon^6}{R}\int_I A'(\sigma)^2\,d\sigma + O_h(\varepsilon^6/R^2) + O_{R,h,M}(\varepsilon^8) > 0,
   ```
   while side-wall flux is $`O(R^{-2})`$ and the far end $`x = -R - h`$ remains empty on $`I`$. Flipping the sign of one input flips $`U \mapsto -U`$ at unchanged leading work influx; no cycle capture or microscopic label identity across the same disk is claimed.

**Theorem 4.2 (Coherent Reverse-Frequency Selection and Non-Commensurability).**
For $`\xi > 0`$, the Fourier transform of the far backward derivative $`A'(\sigma)`$ obeys the exact factorized law
```math
\widehat{A'}(\xi) = \frac{K}{2\sqrt{2\pi}}\,e^{i\pi/4}\xi^{9/2}\,\widehat G_1\!\left(\frac{\xi}{1 - c}\right)\widehat G_2\!\left(\frac{\xi}{1 - c}\right)\widehat G_3\!\left(-\frac{1 + c}{1 - c}\xi\right).
```
For modulated compact packets $`G_j(u) = g(u/H)\cos(\Omega_j u + \beta_j)`$ ($`\int g > 0`$) with oblique frequency $`\Omega_1 = \Omega_2 = \Omega`$ and axial frequency $`\Omega_3 = \Lambda`$, simultaneous phase-and-wavenumber matching holds at
```math
\Lambda = (1 + c)\Omega, \qquad \xi = (1 - c)\Omega,
```
where the $`H^{-3}`$-normalized spectral product obeys $`H^{-3}\widehat G_1\widehat G_2\widehat G_3 \to (\frac{1}{2}\int g)^3 e^{i(\beta_1 + \beta_2 - \beta_3)}`$ as $`H \to \infty`$ (so dividing further by $`(\frac{1}{2}\int g)^3`$ yields the unit-modulus factor approaching $`\pm e^{i(\beta_1 + \beta_2 - \beta_3)}`$ in Table 10; e.g., `(3, 3, 5) -> 1` at $`c = 2/3`$, continuously tunable over irrational ratios and distinct in mechanism from Package `431`'s background rotor winding $`K = 5`$). At any detuned fixed angle $`c \neq \Lambda/\Omega - 1`$, the entire positive-frequency spectrum decays faster than every inverse power of $`H`$ in both $`L^\infty`$ and $`L^2`$, while remaining strictly nonzero at every finite $`H`$ by Theorem 4.1. $`\square`$

### 4.2 Tier II — Verified Numerical Certificates (Package 432 `raw/data.json`, Tables 8–10)

**Table 8 (Package 432 — Three-Forward-Front Implicit Pairwise-Delay Residual vs. Cubic Source $`S`$ (`cases`, `off = -1`)).**
All `12` active three-front samples across $`(c, a) \in \{(0.6, 0.5), (0.25, 0.8), (0.8, 0.3)\}`$ and $`\varepsilon = 0.04..0.005`$ (all `48` active and single-disabled cases plus the `M = 64` causal-cone bounds `-26.57345737` and `-63` independently recomputed). Outward ceilings across all `48` cases and `bound`: `cutoff` `0` (exact), `work` $`\le 4.444 \times 10^{-16}`$, `flux` $`\le 1.479 \times 10^{-17}`$, `convergence` $`\le 7.983 \times 10^{-2}`$, `cubic relative` $`\le 1.977 \times 10^{-4}`$, `pair` $`\le 1.284 \times 10^{-16}`$, `off` `0` (exact).

| $`c`$ | $`\varepsilon`$ | Exact Cubic $`S`$ | Residual / $`\varepsilon^3`$ | $`\Delta`$ | $`D`$ |
|---:|---:|---:|---:|---:|---:|
| `0.6` | `0.04` | `-52.15383512` | `-51.70665929` | `1.020229872` | `0.8194254301` |
| `0.6` | `0.02` | `-52.15383512` | `-52.04062727` | `1.005019546` | `0.7799080253` |
| `0.6` | `0.01` | `-52.15383512` | `-52.12544408` | `1.001252528` | `0.7638086862` |
| `0.6` | `0.005` | `-52.15383512` | `-52.14673179` | `1.000312985` | `0.7566239987` |
| `0.25` | `0.04` | `-139.1540322` | `-137.4400271` | `1.030783736` | `0.4143627624` |
| `0.25` | `0.02` | `-139.1540322` | `-138.7168055` | `1.007605811` | `0.3831639302` |
| `0.25` | `0.01` | `-139.1540322` | `-139.0441743` | `1.001895859` | `0.3706465799` |
| `0.25` | `0.005` | `-139.1540322` | `-139.1265332` | `1.000473616` | `0.3650967846` |
| `0.8` | `0.04` | `-14.8344936` | `-14.76217809` | `1.011179892` | `0.958612737` |
| `0.8` | `0.02` | `-14.8344936` | `-14.81629187` | `1.002783445` | `0.9313404951` |
| `0.8` | `0.01` | `-14.8344936` | `-14.82993545` | `1.000695143` | `0.9199499225` |
| `0.8` | `0.005` | `-14.8344936` | `-14.83335358` | `1.000173741` | `0.9147971857` |

**Table 9 (Package 432 — Retarded Backward Radiation Kernel on $`y = 1`$ at $`c = 0.6`$ (`retarded`, $`n = 30`$)).**
All `12` `(t, R)` runs at finest 3D quadrature `n = 30` (`n = 22` independently recomputed in pure stdlib; fourth moment `774.0158869` matches exact $`24 \cdot 150 \cdot (2^{17}/(17\binom{16}{8}))^3`$). Outward ceilings across `n = 22, 30`: `jacobian` $`\le 1.111 \times 10^{-16}`$, `K` $`\le 2.843 \times 10^{-14}`$, `lambda` $`\le 3.553 \times 10^{-15}`$, `moments` $`\le 3.598 \times 10^{-14}`$, `fourth` $`\le 4.321 \times 10^{-12}`$, `projection` $`\le 2.249 \times 10^{-13}`$, `flux ratio` `0` (exact), `side` `0` (exact), `side scaled` $`\le 9.977 \times 10^{-1}`$, `far` $`\le 5.006 \times 10^{-3}`$, `refinement` $`\le 3.114 \times 10^{-13}`$.

| $`\sigma`$ | $`R`$ | Far $`A'(\sigma)`$ | $`\sqrt{R}\,U_T`$ | $`\sqrt{R}\,U_x`$ | Flux Ratio $`U_T U_x/(A')^2`$ | Lateral / Axial $`U_y/U_x`$ |
|---:|---:|---:|---:|---:|---:|---:|
| `12` | `40` | `-0.0001519031406` | `-0.000143462605` | `-0.0001396464752` | `0.8682307927` | `-0.02177195933` |
| `12` | `160` | `-0.0001519031406` | `-0.0001496666583` | `-0.0001485450829` | `0.9634958235` | `-0.006026711458` |
| `12` | `640` | `-0.0001519031406` | `-0.0001513355779` | `-0.0001510427805` | `0.9906209424` | `-0.001548162055` |
| `12` | `2560` | `-0.0001519031406` | `-0.0001517607135` | `-0.0001516867033` | `0.9976388802` | `-0.0003897226982` |
| `16` | `40` | `-2.849492647e-05` | `-2.636433334e-05` | `-2.545211439e-05` | `0.8264290585` | `-0.02088083317` |
| `16` | `160` | `-2.849492647e-05` | `-2.791800326e-05` | `-2.763521341e-05` | `0.9501935879` | `-0.005956536223` |
| `16` | `640` | `-2.849492647e-05` | `-2.83476511e-05` | `-2.82726647e-05` | `0.9870717905` | `-0.001543494709` |
| `16` | `2560` | `-2.849492647e-05` | `-2.845791272e-05` | `-2.843888114e-05` | `0.9967367432` | `-0.0003894263282` |
| `24` | `40` | `-2.880881012e-06` | `-2.567002253e-06` | `-2.443819857e-06` | `0.7558659763` | `-0.01929516299` |
| `24` | `160` | `-2.880881012e-06` | `-2.792485948e-06` | `-2.750489359e-06` | `0.9254443819` | `-0.005820544674` |
| `24` | `640` | `-2.880881012e-06` | `-2.85806355e-06` | `-2.846592064e-06` | `0.9802717186` | `-0.001534216764` |
| `24` | `2560` | `-2.880881012e-06` | `-2.875130008e-06` | `-2.872195497e-06` | `0.9949948715` | `-0.0003888332469` |

**Table 10 (Package 432 — Coherent Reverse-Frequency Selection for $`\Omega = 3, \Lambda = 5, \xi = 1`$ (`peaks`)).**
All `8` normalized complex spectral factors comparing matched $`c = 2/3`$ (approaching $`\pm e^{-0.6i}`$) against detuned $`c = 3/5`$ across packet widths $`H = 16, 32`$ and input sign reversal, all `8` independently recomputed. Outward ceilings: `matched` $`\le 3.459 \times 10^{-11}`$, `reverse` `0` (exact), `detuned` $`\le 6.939 \times 10^{-6}`$.

| $`c`$ | $`H`$ | Input Sign | $`\mathrm{Re}`$ | $`\mathrm{Im}`$ | Modulus |
|---:|---:|---:|---:|---:|---:|
| `0.6666666667` | `16` | `1` | `0.8253356149` | `-0.5646424734` | `1.000000000` |
| `0.6666666667` | `16` | `-1` | `-0.8253356149` | `0.5646424734` | `1.000000000` |
| `0.6666666667` | `32` | `1` | `0.8253356149` | `-0.5646424734` | `1.000000000` |
| `0.6666666667` | `32` | `-1` | `-0.8253356149` | `0.5646424734` | `1.000000000` |
| `0.6` | `16` | `1` | `-5.726459244e-06` | `3.917681547e-06` | `6.93834016e-06` |
| `0.6` | `16` | `-1` | `5.726459244e-06` | `-3.917681547e-06` | `6.93834016e-06` |
| `0.6` | `32` | `1` | `6.555117809e-14` | `-4.484597381e-14` | `7.942366345e-14` |
| `0.6` | `32` | `-1` | `-6.555117809e-14` | `4.484597381e-14` | `7.942366345e-14` |

---

<a id="p433"></a>
## 5. Package 433: Phase-Sensitive Transverse Receiver Work Exchange and Threshold-Order Shift

### 5.1 Tier I — Exact Continuum Theorems (Package 433 `REMOVE.md`, `EXCHANGE.md`, `RING.md`, `CORRECTION.md`, `REJECTED.md`)

On the rotor $`0 < a < 1`$ ($`s = \sqrt{1 - a^2}`$, $`b = a/s`$) in $`(t, x, y)`$ (averaging over a transverse period per unit length in $`y`$, with a prescribed long periodic longitudinal circle of period $`H \gg l`$ in Theorem 5.2; this periodic return geometry does not replace open-space 3D return from §4), parametrize $`N = (\sqrt{1 - h^2}\cos\Phi, \sqrt{1 - h^2}\sin\Phi, h)`$ for sufficiently small pulse slopes (so the coordinates are regular) around the exact counter-propagating equatorial pair $`\Phi = bT + (F(\alpha) + G(\beta))/s`$, $`st = T + a(F + G)`$, $`T - x = \alpha + I_G(\beta)`$, $`T + x = \beta + I_F(\alpha)`$ ($`I_F' = p^2`$, $`I_G' = q^2`$, $`p = F'`$, $`q = G'`$).

**Theorem 5.1 (Exact Single-Pulse Elimination, Pure Interaction Potential, and Threshold-Order Shift).**
1. *(Mode-adapted null reparametrization.)* Linearizing a single transverse elevation mode $`h = \delta Y(y) u(\alpha, \beta) + O(\delta^3)`$ ($`-Y_{yy} = k^2 Y`$, $`\langle Y^2\rangle = 1`$, even-in-$`\delta`$ data for $`\Phi`$) yields $`4u_{\alpha\beta} + [(b + P)(b + Q) + k^2(1 - pq)^2]u = 0`$ with $`P = 2p/s + bp^2`$, $`Q = 2q/s + bq^2`$. Setting $`M^2 = b^2 + k^2`$ and defining $`k`$-adapted coordinates $`\xi'(\alpha) = A = 1 + bP/M^2 > 0`$, $`\eta_1'(\beta) = B = 1 + bQ/M^2 > 0`$, $`\tau = (\xi + \eta_1)/2`$, $`z = (\eta_1 - \xi)/2`$ eliminates **every** single-pulse term (including quadratic $`p^2, q^2`$ clock delays) identically, giving the exact equation
   ```math
   u_{\tau\tau} - u_{zz} + (M^2 + V)u = 0, \qquad AB\,V = k^2 pq\left[\frac{4}{s^2 M^2} - 2 + \frac{2b}{sM^2}(p + q) + \left(1 + \frac{b^2}{M^2}\right)pq\right].
   ```
   Consequently, any single pulse ($`p \equiv 0`$ or $`q \equiv 0`$) leaves free mode energy $`\mathcal{E} = \frac{1}{2}\int(u_\tau^2 + u_z^2 + M^2 u^2)\,dz`$ identically unchanged (only shifting $`(\tau, z)`$), and at $`k = 0`$ even two colliding pulses have $`V \equiv 0`$ identically in the linearized elevation sector (extending Paper LXXXIX / Package `334` to general longitudinal envelopes).
2. *(Leading quadratic and threshold cubic work transfer.)* For equal pulses $`F = G = \varepsilon f`$ with real smooth even nonzero compactly supported nonnegative $`f`$ supported in $`[-l, l]`$ and $`Ml < \pi/2`$, setting $`D_1 = M\int f\cos(M\alpha)\,d\alpha > 0`$ and $`P_2 = \int f'^2\cos(M\alpha)\,d\alpha > 0`$, a receiver oscillation close to $`u_0 = \cos(M\tau + \theta)`$ (within $`\rho`$) across the compact collision experiences exact free-energy change $`\Delta\mathcal{E} = -\iint V u u_\tau\,d\tau\,dz = \varepsilon^m[C_m(\theta) + O(\varepsilon + \rho)]`$ where $`m = 2`$ for $`k > 0, k \neq k_*`$ and $`m = 3`$ at the exact threshold $`k_*^2 = (2 - a^2)/s^2`$:
   ```math
   C_2(\theta) = -\frac{M k^2}{4}\left(\frac{4}{s^2 M^2} - 2\right)D_1^2\sin(2\theta), \qquad C_3\big\rvert_{k_*}(\theta) = -\frac{b k_*^2}{sM}D_1 P_2\cos(2\theta).
   ```
   Because the scattered difference $`w = u - u_{\mathrm{free}} = O(\varepsilon^m)`$ has self-energy $`O(\varepsilon^{2m})`$, the leading gain or loss arises from the phase-sensitive cross term $`\int(u_{\mathrm{free},\tau}w_\tau + u_{\mathrm{free},z}w_z + M^2 u_{\mathrm{free}}w)\,dz`$; an initially quiet receiver ($`h = h_t = 0`$) remains identically zero to all orders. Note that the preregistered first calculation (`packet_433/CORRECTION.md`, `raw/first.json`) detected a missing $`1/M`$ factor in the initial draft of $`C_3`$ (`-9.161639935` vs. numerical `-5.182517518`), leading to the verified formula above (`-5.18260618`) while preserving `raw/first.json` verbatim as a negative audit control.

**Theorem 5.2 (Single-Cauchy-Slice Long-Circle Return and Equal-Budget Opposite-Sign Exchange).**
Repeating $`F, G`$ with period $`H \gg l`$ ($`J = \varepsilon^2\int f'^2`$, spatial period $`L_x = H - J`$, adapted period $`L_z = H + b^2 J/M^2`$) and initializing the wide receiver packet $`h_i = \delta Y(y)\chi(x/D_H)\cos\theta_i`$, $`\partial_t h_i = -sM\delta Y(y)\chi(x/D_H)\sin\theta_i`$ ($`D_H = H^{3/4}`$, $`k > 0`$, $`Y = \sqrt{2}\cos(ky)`$) inside window $`\lvert x\rvert \le H/8`$ at $`st_i = -3H/4`$ launches both pulses outward to collide on the far side (outside the support of $`u`$) and return through the receiver near $`t = 0`$, exiting again by $`st_f = H/4`$. On both control slices the background inside the window is **exactly** $`\Phi = at`$ (shifted in adapted clock by $`-k^2 J/M^2`$), free dispersion outside $`\lvert z\rvert \le H/8`$ is $`O_N(H^{-N})`$, and full nonlinear evolution on the finite interval yields
```math
\frac{W_{\mathrm{win}}(t_f) - W_{\mathrm{win}}(t_i)}{s\delta^2} = \varepsilon^m\bigl[C_m(\theta) + O(\varepsilon + H^{-1/2})\bigr] + O_N(H^{-N}) + O_{H,\varepsilon}(\delta^2), \qquad \theta = \theta_i + \frac{3MH}{4},
```
balancing identically against the exterior via $`F_x = \mathcal{L}_{N_x}\cdot(N_t - ae_3\times N)`$. For sufficiently small $`\varepsilon>0`$, take $`H`$ of order $`\varepsilon^{-2}`$ with bounded adjustment for phase, then take $`\delta>0`$ sufficiently small. Choosing $`\theta_i = \pm\pi/4`$ (with $`3MH/4 \equiv 0 \pmod\pi`$ for $`k > 0, k \neq k_*`$ and $`\equiv \pi/4 \pmod\pi`$ for $`k = k_*`$) yields two Cauchy preparations with **identical** initial map $`N`$, identical pointwise $`(\mathcal{H}, Q_3, w)`$, identical total momenta and vector charges, yet strictly opposite-sign net window work exchange. $`\square`$

### 5.2 Tier II — Verified Numerical Certificates (Package 433 `raw/data.json` & `raw/first.json`, Tables 11–13)

**Table 11 (Package 433 — Single-Encounter Linearized Height-Mode Work Transfer Across $`k = 0, 0.9, k_*, 2`$ (`cases`, $`n = 64`$)).**
All `32` finest-grid (`n = 64`) scattering runs at $`a = 0.6, s = 0.8, l = 0.55`$ (all `9` `metric` checks, all `64` $`D_1, P_2, C_m`$ integrals, and `8` representative `n = 40` Volterra solves independently recomputed). Outward ceilings across all `64` `cases` and `9` `metric` rows: `metric` $`\le 1.111 \times 10^{-16}`$, `normal mass` $`\le 4.441 \times 10^{-16}`$, `scale` `0` (exact), `mass` $`\le 8.882 \times 10^{-16}`$, `operator` $`\le 3.450 \times 10^{-15}`$, `single` $`\le 8.882 \times 10^{-16}`$, `Volterra` $`\le 8.471 \times 10^{-22}`$, `exit` $`\le 2.033 \times 10^{-20}`$, `coefficient` `0` (exact), `projection` $`\le 1.666 \times 10^{-16}`$, `transparent` $`\le 1.228 \times 10^{-11}`$, `own fraction` $`\le 9.312 \times 10^{-5}`$, `leading relative` $`\le 3.950 \times 10^{-4}`$, `phase reversal` $`\le 6.862 \times 10^{-7}`$, `refinement` $`\le 2.028 \times 10^{-8}`$.

| $`k`$ | $`\theta`$ | $`\varepsilon`$ | Order $`m`$ | Analytic $`C_m`$ | Integral $`\Delta\mathcal{E}/\varepsilon^m`$ | Exit-Flux $`\Delta\mathcal{E}/\varepsilon^m`$ | Self-Energy $`w`$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `0` | `0.7853981634` | `0.008` | `2` | `0` | `2.014478196e-13` | `2.014478196e-13` | `4.626502555e-34` |
| `0` | `0.7853981634` | `0.004` | `2` | `0` | `8.504897264e-13` | `8.504897264e-13` | `5.591476631e-34` |
| `0` | `0.7853981634` | `0.002` | `2` | `0` | `4.043372058e-12` | `4.043372058e-12` | `7.931926202e-34` |
| `0` | `0.7853981634` | `0.001` | `2` | `0` | `9.340064617e-12` | `9.340064617e-12` | `4.171404049e-34` |
| `0` | `-0.7853981634` | `0.008` | `2` | `0` | `-2.014478196e-13` | `-2.014478196e-13` | `3.95890596e-34` |
| `0` | `-0.7853981634` | `0.004` | `2` | `0` | `-8.504897264e-13` | `-8.504897264e-13` | `4.520822191e-34` |
| `0` | `-0.7853981634` | `0.002` | `2` | `0` | `-4.043372058e-12` | `-4.043372058e-12` | `5.754685212e-34` |
| `0` | `-0.7853981634` | `0.001` | `2` | `0` | `-9.340064617e-12` | `-9.340064617e-12` | `2.61312683e-34` |
| `0.9` | `0.7853981634` | `0.008` | `2` | `-0.06101982153` | `-0.05947300982` | `-0.05947300982` | `3.54452425e-10` |
| `0.9` | `0.7853981634` | `0.004` | `2` | `-0.06101982153` | `-0.06063377424` | `-0.06063377424` | `1.834484987e-11` |
| `0.9` | `0.7853981634` | `0.002` | `2` | `-0.06101982153` | `-0.06092339137` | `-0.06092339137` | `1.035838755e-12` |
| `0.9` | `0.7853981634` | `0.001` | `2` | `-0.06101982153` | `-0.06099572415` | `-0.06099572415` | `6.141086523e-14` |
| `0.9` | `-0.7853981634` | `0.008` | `2` | `0.06101982153` | `0.05948115291` | `0.05948115291` | `1.449739077e-10` |
| `0.9` | `-0.7853981634` | `0.004` | `2` | `0.06101982153` | `0.06063574334` | `0.06063574334` | `1.179584978e-11` |
| `0.9` | `-0.7853981634` | `0.002` | `2` | `0.06101982153` | `0.06092387948` | `0.06092387948` | `8.311751311e-13` |
| `0.9` | `-0.7853981634` | `0.001` | `2` | `0.06101982153` | `0.06099584591` | `0.06099584591` | `5.501528821e-14` |
| `1.600781059` | `0` | `0.008` | `3` | `-5.18260618` | `-5.176746525` | `-5.176746525` | `4.341625246e-11` |
| `1.600781059` | `0` | `0.004` | `3` | `-5.18260618` | `-5.181167774` | `-5.181167774` | `6.771335569e-13` |
| `1.600781059` | `0` | `0.002` | `3` | `-5.18260618` | `-5.182249888` | `-5.182249888` | `1.057535073e-14` |
| `1.600781059` | `0` | `0.001` | `3` | `-5.18260618` | `-5.182517518` | `-5.182517518` | `1.652208713e-16` |
| `1.600781059` | `1.570796327` | `0.008` | `3` | `5.18260618` | `5.176843377` | `5.176843377` | `2.558327569e-12` |
| `1.600781059` | `1.570796327` | `0.004` | `3` | `5.18260618` | `5.181179865` | `5.181179865` | `4.004641327e-14` |
| `1.600781059` | `1.570796327` | `0.002` | `3` | `5.18260618` | `5.182251399` | `5.182251399` | `6.260058204e-16` |
| `1.600781059` | `1.570796327` | `0.001` | `3` | `5.18260618` | `5.182517707` | `5.182517707` | `9.782431503e-18` |
| `2` | `0.7853981634` | `0.008` | `2` | `0.4348120322` | `0.4450085767` | `0.4450085767` | `9.689093733e-10` |
| `2` | `0.7853981634` | `0.004` | `2` | `0.4348120322` | `0.43736061` | `0.43736061` | `6.842402103e-11` |
| `2` | `0.7853981634` | `0.002` | `2` | `0.4348120322` | `0.4354491122` | `0.4354491122` | `4.548516672e-12` |
| `2` | `0.7853981634` | `0.001` | `2` | `0.4348120322` | `0.4349712942` | `0.4349712942` | `2.931673315e-13` |
| `2` | `-0.7853981634` | `0.008` | `2` | `-0.4348120322` | `-0.44496337` | `-0.44496337` | `1.570897058e-09` |
| `2` | `-0.7853981634` | `0.004` | `2` | `-0.4348120322` | `-0.4373495548` | `-0.4373495548` | `8.73395402e-11` |
| `2` | `-0.7853981634` | `0.002` | `2` | `-0.4348120322` | `-0.4354463638` | `-0.4354463638` | `5.140476424e-12` |
| `2` | `-0.7853981634` | `0.001` | `2` | `-0.4348120322` | `-0.434970608` | `-0.434970608` | `3.116733499e-13` |

**Table 12 (Package 433 — Equal-Budget Opposite-Velocity Local Height-Mode Density Control (`budget`)).**
All `8` exact 3×3 Lorentzian metric controls across $`\delta = 0.08..0.01`$ and velocity sign $`\pm 1`$, all `8` independently recomputed. Outward ceilings: `same budget` `0` (exact), `opposite local p` `0` (exact), `work error ratio` $`\le 1.469 \times 10^{-1}`$, `quadratic work` $`\le 3.885 \times 10^{-7}`$.

| $`\delta`$ | Sign | $`\mathcal{H}`$ | $`q_3`$ | Rotor Work $`w`$ | Quadratic Term | Local Momentum $`p_x`$ |
|---:|---:|---:|---:|---:|---:|---:|
| `0.08` | `1` | `1.253050978` | `0.7510607125` | `0.002414550827` | `0.002414608` | `-0.001320878446` |
| `0.08` | `-1` | `1.253050978` | `0.7510607125` | `0.002414550827` | `0.002414608` | `0.001320878446` |
| `0.04` | `1` | `1.250763091` | `0.7502657371` | `0.0006036482905` | `0.000603652` | `-0.0003305047381` |
| `0.04` | `-1` | `1.250763091` | `0.7502657371` | `0.0006036482905` | `0.000603652` | `0.0003305047381` |
| `0.02` | `1` | `1.250190794` | `0.7500664693` | `0.000150912766` | `0.000150913` | `-8.264404355e-05` |
| `0.02` | `-1` | `1.250190794` | `0.7500664693` | `0.000150912766` | `0.000150913` | `8.264404355e-05` |
| `0.01` | `1` | `1.2500477` | `0.7500166195` | `3.772823534e-05` | `3.772825e-05` | `-2.066212768e-05` |
| `0.01` | `-1` | `1.2500477` | `0.7500166195` | `3.772823534e-05` | `3.772825e-05` | `2.066212768e-05` |

**Table 13 (Package 433 — Preregistered Negative Control vs. Corrected Cubic Coefficient at $`k = k_*`$ (`first.json` vs. `cases[51]`)).**
Direct comparison of the preserved initial failed check (`packet_433/raw/first.json`, missing factor $`1/M`$ with $`M = 1.767766953`$) against the corrected formula at $`k = k_* = 1.600781059, \theta = 0, \varepsilon = 0.001, n = 64`$. Outward ceiling: `old factor` $`\le 2.221 \times 10^{-16}`$.

| Record | $`k_*`$ | $`M`$ | $`\varepsilon`$ | Analytic Formula | Numerical $`\Delta\mathcal{E}/\varepsilon^3`$ | Cross Term / $`\varepsilon^3`$ |
|---|---:|---:|---:|---:|---:|---:|
| Initial Draft (`first.json`) | `1.600781059` | `1.767766953` | `0.001` | `-9.161639935` | `-5.182517518` | `-5.182517683` |
| Corrected (`cases[51]`) | `1.600781059` | `1.767766953` | `0.001` | `-5.18260618` | `-5.182517518` | `-5.182517683` |

---

<a id="p434"></a>
## 6. Package 434: Mechanical Confinement Cost, Label-Spacing Bounds, and Bounded-Density Clock Arrest

### 6.1 Tier I — Exact Continuum Theorems (Package 434 `PRICE.md`, `LABELS.md`, `FOCUS.md`, `TWINS.md`, `CLOCK.md`, `REJECTED.md`)

On one active spatial line (work per unit transverse area) over an equatorial rotor $`0 < a < 1`$ ($`s = \sqrt{1 - a^2}`$, excluding transverse exchange from §5), apply the Paper LXXXIX (Package `334`) and Paper XCI (Package `345`) exact splitting on any smooth $`D > 0`$ solution:

```math
q_* = \frac{\lvert\Pi + N_x\rvert + \lvert\Pi - N_x\rvert}{2}, \qquad w = h - s - aq = w_0 + w_1, \qquad w_0 = h - s - aq_* \ge 0, \qquad w_1 = a(q_* - q) \ge 0.
```

In energy coordinate $`d\sigma = h\,dx - p\,dt`$ ($`\xi = t + \sigma`$, $`\zeta = t - \sigma`$), the mechanical invariants $`A(\xi) = (1 + p)/h`$ and $`B(\zeta) = (1 - p)/h`$ (on the branch $`-1 < A, B < 1, A + B > 0`$, without assuming a uniform positive lower bound on $`A + B`$) satisfy $`C_i = \sqrt{1 - i^2}`$ and

```math
2\,dx = A\,d\xi - B\,d\zeta, \qquad 2\,dT = C_A\,d\xi + C_B\,d\zeta, \qquad 2\,dX = C_A\,d\xi - C_B\,d\zeta,
```

separating the map into $`N = n(T, X)`$ ($`n_{TT} - n_{XX} \parallel n`$, $`\lvert n_T \pm n_X\rvert = 1`$) with independently conserved currents $`w_1\,dx - F_1\,dt = a(r\,dX - l\,dT)`$ and $`w_0\,dx\rvert_t = \frac{1}{2}(L_A + L_B)\,d\sigma`$, $`L_i = 1 - si - aC_i = \frac{1}{2}[(i - s)^2 + (C_i - a)^2]`$.

**Theorem 6.1 (Sharp Local Confinement Cost, Label-Spacing Inequalities, and Finite-Environment Non-Arrest Theorem).**
1. *(Sharp slice confinement cost.)* On any laboratory interval $`I`$ at fixed $`t`$ with length $`\ell = \lvert I\rvert`$, total density integral $`L = \int_I h\,dx`$, capacity $`d = \int_I q_*\,dx = \Delta X`$, mechanical cost $`E = \int_I w_0\,dx = L - s\ell - ad`$, and internal-time tilt $`\Delta T = T_{\mathrm{right}} - T_{\mathrm{left}}`$,
   ```math
   \ell^2 + d^2 + (\Delta T)^2 + \left(\int_I p\,dx\right)^2 \le L^2, \qquad E \ge \sqrt{\ell^2 + d^2} - s\ell - ad,
   ```
   equivalently $`(a\ell - sd)^2 + (\Delta T)^2 + (\int_I p\,dx)^2 \le 2LE - E^2`$, with equality in $`E \ge \sqrt{\ell^2 + d^2} - s\ell - ad`$ attained on constant $`A = B = \ell/\sqrt{\ell^2 + d^2}`$.
2. *(Equal-internal-time label-spacing bounds and clock-drift ceiling.)* For any two ordered causal internal trajectories $`X_1(T) \le X_2(T)`$ ($`\lvert dX_i/dT\rvert \le 1`$, including any two quantile levels of $`w_1`$ when $`0 < \int r\,dX < \infty`$) intersecting slice $`t`$ at $`(T_1, X_1)`$ and $`(T_2, X_2)`$ with equal-time separation $`g = X_2(T_1) - X_1(T_1)`$,
   ```math
   \lvert g - d\rvert \le \lvert T_2 - T_1\rvert, \qquad 0 \le g \le d + \lvert\Delta T\rvert \le L, \qquad E \ge (1 - a)g - s\ell,
   ```
   and $`\lvert a\ell - sg\rvert \le \sqrt{1 + s^2}\sqrt{2LE - E^2}`$, $`L \le (E + s\ell)/(1 - a)`$. Thus holding unbounded $`g`$ inside any moving window of width $`\ell`$ requires $`\sup_I h \ge g/\ell \to \infty`$. Moreover, if the total mechanical environment work $`J = \int_{\mathbb{R}} w_0\,dx < \infty`$ is finite (with no compact-support assumption), then along every causal trajectory
   ```math
   \lvert\Delta T_i - a\Delta t\rvert \le \sqrt{2J\Delta t}.
   ```
   Consequently, **at finite $`J < \infty`$, uniform boundedness of laboratory quantile spacing across all future times is equivalent to boundedness of internal quantile spacing**, and any linearly diverging internal state $`g(T) = uT + o(T)`$ ($`u > 0`$, including the equal-budget splitting of Package `431`) necessarily diverges in the laboratory as $`\ell(t) = su\,t + o(t)`$ ($`\ell/g \to s/a`$). If $`g(T)\ge uT-C`$ for all $`T\ge0`$ and $`T_1(0)=0`$, then at observation time $`t`$ the spacing obeys $`J + s\ell + (1 - a)C \ge (1 - a)u(at - \sqrt{2Jt})`$.

**Theorem 6.2 (Infinite-Work Focusing Environments, Equal-Budget Delayed Twins, and Bounded-Density Clock Arrest).**
Keep the identical internal two-component diverging map of Package `431` ($`v_1 < v_2`$, e.g. $`b_1 = 3/5, b_2 = 4/5`$, $`v_j = b_j/\sqrt{1 + b_j^2}`$) and vary only the mechanical profiles $`(A, B)`$ (with bounded initial density $`h(0, x) \le 2/s`$ everywhere).
1. *(Three asymptotic laboratory regimes at infinite $`J`$ and linear horizon cost.)* Taking symmetric power-law tails $`A(w) = B(w) = P(w)`$ equal to $`s`$ for $`w \le 0`$ and $`\lambda(1 + w)^{-\nu}`$ for $`w \ge 2`$ ($`0 < \lambda \le s`$, $`\nu > 0`$) gives smooth global evolution with $`h(0, x) \le 2/s`$ and $`x_j(t) = t^{1-\nu}[X_\nu(v_j) + o(1)]`$, $`X_\nu(v) = \frac{\lambda}{2}\int_{1-v}^{1+v} r^{-\nu}\,dr`$:
   - for $`0 < \nu < 1`$, laboratory spacing grows as $`t^{1-\nu}`$;
   - for $`\nu = 1`$, the internal work measure concentrates weakly onto two fixed points, $`w_1(t, x)\,dx \rightharpoonup W_1\delta_{\lambda\mathrm{arctanh}\,v_1} + W_2\delta_{\lambda\mathrm{arctanh}\,v_2}`$, at finite limiting spacing $`\lambda(\mathrm{arctanh}\,v_2 - \mathrm{arctanh}\,v_1)`$;
   - for $`\nu > 1`$, spacing collapses to `0` as both masses concentrate at the origin.
   In all cases, the inter-label mechanical price saturates Theorem 6.1's floor asymptotically, $`\frac{1}{t}\int_{x_1(t)}^{x_2(t)} w_0\,dx \to (1 - a)(v_2 - v_1)`$, without altering the internal velocities $`v_j`$. Truncating $`P`$ after $`2S + C`$ and adding a smooth compensating plateau ($`s < P < 1`$) so $`\int (\sqrt{1 - P^2} - a) = 0`$ reproduces the exact evolution up to any finite horizon $`S`$ on a single phase-matched rotor at finite total cost $`J = O(S)`$; shifting the identical external trains away from the core produces an equal-budget delayed twin sharing identical initial core data, identical total energy excess $`J/s^2`$, zero total momentum, identical mechanical capacity excess $`aJ/s^2 = \int(q_* - a/s)\,dx`$, and identical total vector charge excess $`\Delta\mathbf{Q}_{\mathrm{int}} + (aJ/s^2)e_3`$ (whose axial internal component is $`-W_1/a < 0`$), yet exhibiting linear separation $`s(v_2 - v_1)S + O(1)`$ up to $`S`$ (after which both finite-train evolutions diverge by Theorem 6.1).
2. *(Bounded-density internal-clock arrest.)* Choosing $`B \equiv s`$ and $`A(\xi) \ge s`$ smoothly transitioning to $`C_A(\xi) = a e^{-\xi}`$ for $`\xi \ge 1`$ keeps $`2/(1 + s) \le h \le 1/s`$ uniformly at all times (with $`J = \infty`$), while $`K(\xi) = \int_0^\xi C_A \to K_* < \infty`$ and $`D_0(\xi) = \int_0^\xi (1 - A) \to D_* < \infty`$ truncate the accessible internal plane at the null line $`T + X = K_*`$. Along every unit-speed frame $`y = x - t = \mathrm{const}`$, internal time freezes at a finite limit $`T \to (K_* + a\zeta)/2`$ ($`\zeta = -(2y + D_*)/(1 + s)`$) and the laboratory density converges uniformly on compact $`y`$-sets to the single frozen null slice
   ```math
   w_1(t, t + y) \longrightarrow \frac{a^2}{1 + s}(r + l)(T, X),
   ```
   retaining full internal mass inside a unit-speed window without density blowup, yet halting internal oscillation completely. Distinguishing genuine binding from external focusing or clock arrest therefore requires monitoring spacing $`\ell`$, local mechanical cost $`E`$, and accumulated internal time $`\Delta T`$ jointly. $`\square`$

### 6.2 Tier II — Verified Numerical Certificates (Package 434 `raw/data.json`, Tables 14–16)

**Table 14 (Package 434 — Sharp Local Confinement-Cost Inequality $`E \ge \sqrt{\ell^2 + d^2} - s\ell - ad`$ Across Ten Segments (`prices`)).**
All `10` segments (`j = 0, 1` constant-$`A = B`$ saturation cases; `j = 2..9` nonuniform profiles; all `12` local `points` and all `10` `prices` independently recomputed at $`a = 0.8, s = 0.6`$). Outward ceilings across `points` and `prices`: `full h` $`\le 3.553 \times 10^{-15}`$, `full p` $`\le 2.970 \times 10^{-15}`$, `capacity` $`\le 3.553 \times 10^{-15}`$, `inner work` $`\le 1.777 \times 10^{-15}`$, `price` $`\le 8.882 \times 10^{-16}`$, `attained` $`\le 8.882 \times 10^{-16}`$, `norm defect` $`\le 1.089 \times 10^{-14}`$, `labels` $`\le 1.480 \times 10^{-14}`$.

| Segment $`j`$ | $`L`$ | $`\ell`$ | $`d`$ | Mechanical Cost $`E`$ | Sharp Floor $`\sqrt{\ell^2 + d^2} - s\ell - ad`$ | Label Gap $`g`$ |
|---:|---:|---:|---:|---:|---:|---:|
| `0` | `7` | `1.4` | `6.85857128` | `0.6731429762` | `0.6731429762` | `6.85857128` |
| `1` | `7` | `4.2` | `5.6` | `-7.771561172e-16` | `0` | `5.6` |
| `2` | `7` | `3.629197705` | `5.517260564` | `0.4086729255` | `0.01255361164` | `5.601940245` |
| `3` | `7` | `3.51599823` | `5.658031347` | `0.363975985` | `0.02547448527` | `5.88472318` |
| `4` | `7` | `2.626427053` | `6.173152486` | `0.4856217796` | `0.194267744` | `5.996778161` |
| `5` | `7` | `3.603218044` | `5.450356786` | `0.477783745` | `0.01150927984` | `5.345609234` |
| `6` | `7` | `2.724971781` | `6.001663668` | `0.5636859975` | `0.155001343` | `6.347115154` |
| `7` | `7` | `3.942595739` | `5.259461915` | `0.4268730246` | `1.948680293e-07` | `5.165355054` |
| `8` | `7` | `3.228099944` | `5.725587864` | `0.4826697424` | `0.05556755356` | `5.914505363` |
| `9` | `7` | `3.29047813` | `5.642397022` | `0.5117955047` | `0.04355564071` | `5.654169476` |

**Table 15 (Package 434 — Three-Regime Laboratory Spacing ($`\nu = 0.5, 1, 1.5`$) vs. Equal-Budget Delayed-Twin Reference (`levels[1].tracks`, $`n = 48`$)).**
All `12` finest-quadrature (`n = 48`) horizon runs at $`a = 0.8, s = 0.6`$ ($`v_1 = 3/\sqrt{34}, v_2 = 4/\sqrt{41}`$, asymptotic rate $`(1 - a)(v_2 - v_1) = 0.02203985843`$; both `n = 32, 48` independently recomputed). Outward ceilings across both resolutions: `quadrature` $`\le 4.548 \times 10^{-13}`$, `trajectory` $`\le 7.772 \times 10^{-16}`$, `measure` `0` (exact), `compressed price` $`\le 6.834 \times 10^{-18}`$, `outer phase` $`\le 5.552 \times 10^{-17}`$, `budget` $`\le 1.555 \times 10^{-15}`$, `untouched` `0` (exact), `spacing asymptotic` $`\le 1.773 \times 10^{-3}`$, `cost asymptotic` $`\le 4.643 \times 10^{-4}`$.

| $`\nu`$ | Horizon $`t`$ | Focused Spacing $`\ell`$ | Delayed-Twin Spacing | Left Density $`h`$ | $`E/t`$ | Total $`J/t`$ |
|---:|---:|---:|---:|---:|---:|---:|
| `0.5` | `128` | `0.9748563936` | `9.963305635` | `16.99689288` | `0.02059150383` | `0.4459395076` |
| `0.5` | `512` | `1.791369477` | `35.35322254` | `33.67124539` | `0.02070537387` | `0.4810350001` |
| `0.5` | `2048` | `3.504803881` | `136.9128902` | `67.17158305` | `0.02120127512` | `0.5007769621` |
| `0.5` | `8192` | `6.971447257` | `543.1515607` | `134.2539117` | `0.02157561897` | `0.5112793711` |
| `1` | `128` | `0.1089388206` | `9.963305635` | `161.6077239` | `0.02446723793` | `0.5096615573` |
| `1` | `512` | `0.1010039622` | `35.35322254` | `632.2403707` | `0.02265513134` | `0.5181454398` |
| `1` | `2048` | `0.09898306062` | `136.9128902` | `2514.604535` | `0.02219421743` | `0.5209866191` |
| `1` | `8192` | `0.09847543712` | `543.1515607` | `10044.01911` | `0.0220784822` | `0.5218789921` |
| `1.5` | `128` | `0.0130527529` | `9.963305635` | `1453.369856` | `0.02491714701` | `0.5180859759` |
| `1.5` | `512` | `0.006114038419` | `35.35322254` | `11199.58971` | `0.02276729416` | `0.521171567` |
| `1.5` | `2048` | `0.003003703073` | `136.9128902` | `88741.29501` | `0.02222262832` | `0.5219806367` |
| `1.5` | `8192` | `0.001495129517` | `543.1515607` | `708219.259` | `0.02208566139` | `0.522187686` |

**Table 16 (Package 434 — Bounded-Density Internal-Clock Arrest and Frozen Null-Slice Density Limit (`levels[1].clock`, $`n = 48`$)).**
All `9` samples across $`y = x - t \in \{-1, 0, 1\}`$ and $`t \in \{3, 5, 8\}`$ (all `18` across `n = 32, 48` independently recomputed; omitting the $`l`$ current term produces an error exceeding `0.102` at $`y = 0`$, retained as an explicit negative control in `verify_paper_cv.py`). Outward ceilings across `n = 32, 48`: `time limit` $`\le 1.346 \times 10^{-7}`$, `null density` $`\le 6.216 \times 10^{-8}`$.

| $`x - t`$ | $`t`$ | Internal $`T`$ | Limit $`T_\infty`$ | Bounded $`h`$ | Internal $`w_1`$ | Frozen Null Limit $`\frac{a^2}{1 + s}(r + l)`$ |
|---:|---:|---:|---:|---:|---:|---:|
| `-1` | `3` | `0.8771003901` | `0.8800612694` | `1.250013719` | `0.4846404264` | `0.4832707955` |
| `-1` | `5` | `0.8800069998` | `0.8800612694` | `1.250000005` | `0.4832958719` | `0.4832707955` |
| `-1` | `8` | `0.8800611349` | `0.8800612694` | `1.25` | `0.4832708577` | `0.4832707955` |
| `0` | `3` | `0.3792125189` | `0.3800612694` | `1.250001126` | `0.4425607882` | `0.4418418044` |
| `0` | `5` | `0.3800457208` | `0.3800612694` | `1.25` | `0.4418549616` | `0.4418418044` |
| `0` | `8` | `0.3800612309` | `0.3800612694` | `1.25` | `0.4418418371` | `0.4418418044` |
| `1` | `3` | `-0.1201819384` | `-0.1199387306` | `1.250000092` | `0.189767877` | `0.1896517813` |
| `1` | `5` | `-0.1199431854` | `-0.1199387306` | `1.25` | `0.1896539069` | `0.1896517813` |
| `1` | `8` | `-0.1199387416` | `-0.1199387306` | `1.25` | `0.1896517865` | `0.1896517813` |

---

<a id="p435"></a>
## 7. Package 435: Sharp Causal Current-Replacement Accounting, Multi-Current Separation, and Tilted-Slice Kink Stability

### 7.1 Tier I — Exact Continuum Theorems (Package 435 `LEDGER.md`, `BOUND.md`, `CYCLE.md`, `STABILITY.md`, `REJECTED.md`)

On one active spatial line over a rotor $`0 < a < 1`$ ($`s = \sqrt{1 - a^2}`$, allowing an asymptotic phase difference $`\pi`$ between the ends), decompose the total rotor work 1-form into its **three independently closed, nonnegative, causal** 1-forms in characteristic coordinates $`u = X + T`$, $`v = X - T`$:

```math
w\,dx - F\,dt = \underbrace{\frac{L_A}{2 C_A}\,du}_{\omega_A} + \underbrace{\frac{L_B}{2 C_B}\,dv}_{\omega_B} + \underbrace{a(r\,dX - l\,dT)}_{\omega_1}, \qquad L_i = 1 - si - aC_i \ge 0, \qquad \lvert l\rvert \le r.
```

**Theorem 7.1 (Exact Causal Decomposition Range via Strip Path Metric, Unimodal Profile Floor, and Multi-Current Return vs. Transit).**
1. *(Exact McShane–Whitney causal accounting bounds.)* For any smooth conserved 1D current $`\omega = \rho\,dX - j\,dT = dM`$ ($`\lvert j\rvert \le \rho`$) on a finite spacetime strip, weak causal decompositions into conserved nonnegative "old" (initially inside the marked window) and "new" parts correspond bijectively to functions $`H = 2U - M`$ obeying $`\lvert H_u\rvert \le M_u`$, $`\lvert H_v\rvert \le M_v`$, i.e. $`\lvert H(p) - H(q)\rvert \le d(p, q)`$ in the strip path pseudometric
   ```math
   d(p, q) = \inf_{\gamma : p \to q} \int_\gamma \bigl(M_u\lvert du\rvert + M_v\lvert dv\rvert\bigr) \ge \lvert\Delta M\rvert,
   ```
   where piecewise-smooth test curves $`\gamma`$ inside the strip may traverse $`T`$ in either direction (an accounting test, not physical backward signalling or microscopic objects). Given initial signed mass $`H_0`$ ($`+1`$ inside the initial window, $`-1`$ outside) and final window endpoints $`p, q`$, setting $`L_i = \sup_z[H_0(z) - d(z, i)]`$ and $`B_i = \inf_z[H_0(z) + d(z, i)]`$, the **exact sharp range** of old mass present at the final slice (allowing intermediate exit and re-entry) is
   ```math
   \frac{M(q) - M(p) + h}{2}, \qquad \max\bigl(-d(p, q),\, L_q - B_p\bigr) \le h \le \min\bigl(d(p, q),\, B_q - L_p\bigr).
   ```
   For purely null currents ($`M_v \equiv 0`$ or $`M_u \equiv 0`$), $`U`$ depends solely on $`u`$ or $`v`$ and there is zero ambiguity.
2. *(Exact unimodal internal-profile retention floor.)* For any positive even nonincreasing profile $`r(X)`$ on $`X \ge 0`$ with $`j = 0`$ and $`m(X) = \int_0^X r`$, including the exact Paper XCI static kink $`n_1 + i n_2 = i e^{iT}\tanh X`$, $`n_3 = -\mathrm{sech}\,X`$ ($`r = \mathrm{sech}^2 X`$, $`m(X) = \tanh X`$), the edge-to-edge path cost from $`(0, L)`$ to $`(D, L)`$ equals $`2[m(L + D/2) - m(L)]`$, pinning the surviving old internal fraction in $`[-L, L]`$ after internal time $`D > 0`$ to the sharp attainable interval
   ```math
   \max\!\left(0,\, 2 - \frac{m(L + D/2)}{m(L)}\right) \le \text{old internal fraction at } T = D \le 1.
   ```
   For $`r = \mathrm{sech}^2 X`$, when $`\tanh L < 1/2`$ the lower bound hits `0` at finite duration $`D_* = 2[\mathrm{arctanh}(2\tanh L) - L]`$, when $`\tanh L = 1/2`$ it tends to zero only as $`D\to\infty`$, and when $`\tanh L > 1/2`$ a strictly positive old internal fraction persists for all $`D > 0`$ (e.g. $`> 96.26\%`$ for $`L = 2`$ at every $`D`$).
3. *(Four accounting answers on one finite-horizon periodic-environment kink vs. pure-transit control.)* Coupling the static kink above to smooth finite-horizon symmetric periodic mechanical streams $`A(w) = B(w) = P(w) = \cos\beta(w)`$ ($`\beta(w) = \beta_0 + \lambda\cos(2\pi w/H)`$, $`H = 2\pi/\langle\sin\beta\rangle`$, smoothly matched to $`s`$ outside the causal strip of $`n`$ cycles) yields exact full-state return of $`(N, \Pi)`$ inside $`\lvert X\rvert \le L < \pi`$ at every $`t = nH`$ (observation duration $`D_{\mathrm{obs}} = T = 2\pi n`$), even though both counter-propagating mechanical streams replace `100%` of their labels on every cycle ($`\omega_A, \omega_B`$ intervals disjoint after 1 cycle):
   - single-velocity total-current tracking (Paper LXXXIX / Package `334`) yields `100%` old return;
   - unconstrained causal splitting of the total current yields the full range `[0%, 100%]` once $`2\pi n\kappa = \kappa D_{\mathrm{obs}} \ge 2 m_0`$ ($`\kappa = \min_w (1 - sP - a\sin\beta)/\sin\beta`$, $`m_0 = a\tanh L + \int_0^{K^{-1}(L)}(1 - sP - a\sin\beta)\,dw`$);
   - separate causal accounting across the three currents $`(\omega_A, \omega_B, \omega_1)`$ restricts surviving old work to $`[\max(0, 2 - \tanh(L + \pi n)/\tanh L) \cdot (a\tanh L/m_0),\, a\tanh L/m_0]`$;
   - separate ordered tracking across the three currents pins surviving old work to $`a\tanh L/m_0`$.
   Replacing $`n`$ by the bare rotor $`(\cos T, \sin T, 0)`$ preserves the exact $`(t, x)`$ mechanical tensor and `100%` total-current return while dropping $`r = l \equiv 0`$ (`0%` three-current retention), proving that local $`(N, \Pi)`$ recurrence alone cannot distinguish a persistent internal kink from pure transit.

**Theorem 7.2 (Tilted-Slice Kink Orbital Stability and Compulsory Two-Slice Overlap Without Periodic Environments).**
In the single-winding sector $`\phi \to (0, 2\pi)`$ of $`\phi_{TT} - \phi_{XX} + \sin\phi = 0`$ with sine-Gordon energy $`\int e\,dX = 8 + \Delta`$ and finite internal mass $`\mathcal{M} = \int r\,dX < \infty`$, let any physical slice $`t = \mathrm{const}`$ appear in internal coordinates as $`T = \psi(X)`$ with uniform slope bound $`\lvert\psi'\rvert \le \gamma < 1`$ ($`\gamma = \sup\lvert C_A - C_B\rvert/(C_A + C_B)`$, requiring no environment periodicity). Writing $`\varphi(X) = \phi(\psi(X), X)`$ and $`f = \phi_X - 2\sin(\phi/2)`$, completing the square yields
```math
\Delta = \int (e - p\psi')\,dX - 8 = \frac{1}{2}\int \Bigl[(f + \psi'\phi_T)^2 + (1 - \psi'^2)\phi_T^2\Bigr]\,dX,
```
so $`\lVert\varphi' - 2\sin(\varphi/2)\rVert_2 \le \sqrt{2\Delta}`$ on every physical slice. Around any crossing $`\varphi(X_c) = \pi`$, Gronwall's inequality against $`\varphi_0(X) = 4\arctan e^{X - X_c}`$ gives $`\sup_{\lvert X - X_c\rvert \le L}\lvert\varphi - \varphi_0\rvert \le e^L\sqrt{2L\Delta}`$, and the captured internal work in $`\lvert X - X_c\rvert \le L`$ obeys
```math
\frac{W_{1,\mathrm{win}}}{a} = \int_{\lvert X - X_c\rvert \le L} (r - l\psi')\,dX \ge (1 - \gamma)\Bigl[2\bigl(L - \log\cosh L\bigr) - L e^L\sqrt{2L\Delta}\Bigr] = B.
```
Whenever $`2B > \mathcal{M}`$, **any** two physical slices necessarily share at least $`a(2B - \mathcal{M}) > 0`$ of common old internal work even under arbitrary causal splitting (and under ordered transport, the interval $`[a(\mathcal{M} - B), aB]`$ never leaves the moving window on any slice). In 1D this stability comes solely from the internal topological sector, not from passing mechanical trains. $`\square`$

### 7.2 Tier II — Verified Numerical Certificates (Package 435 `raw/data.json`, Tables 17–19)

**Table 17 (Package 435 — Exact Event-Graph Shortest-Path Cost and Sharp Causal Old-Weight Bounds (`graphs`, $`n = 20`$)).**
All `9` finest-grid (`n = 20`) Dijkstra event graphs across $`L \in \{0.3, 1, 2\}`$ and $`D \in \{0.4, 1.2, 3.2\}`$ (all `9` `n = 10` graphs independently recomputed via pure-stdlib `heapq` Dijkstra). Outward ceilings across all `18` graphs (`n = 10, 20`): `leg` $`\le 2.221 \times 10^{-16}`$, `across` $`\le 6.662 \times 10^{-16}`$, `minimum` $`\le 2.221 \times 10^{-16}`$, `maximum` $`\le 2.221 \times 10^{-16}`$, `step` $`\le 2.221 \times 10^{-16}`$.

| $`L`$ | $`D`$ | Vertices | Edge Path Cost $`d((0, L), (D, L))`$ | Sharp Lower Fraction | Sharp Upper Fraction |
|---:|---:|---:|---:|---:|---:|
| `0.3` | `0.4` | `369` | `0.3416090896` | `0.413672675` | `1` |
| `0.3` | `1.2` | `1425` | `0.8499705155` | `0` | `1` |
| `0.3` | `3.2` | `6305` | `1.329849691` | `0` | `1` |
| `1` | `0.4` | `621` | `0.1441209021` | `0.9053820851` | `1` |
| `1` | `1.2` | `2125` | `0.3201487969` | `0.7898166665` | `1` |
| `1` | `3.2` | `8125` | `0.4548664925` | `0.7013721226` | `1` |
| `2` | `0.4` | `981` | `0.02343109991` | `0.9878472876` | `1` |
| `2` | `1.2` | `3125` | `0.04999964425` | `0.9740673165` | `1` |
| `2` | `3.2` | `10725` | `0.06896072451` | `0.9642330127` | `1` |

**Table 18 (Package 435 — Eight-Cycle Exact State Return and Three-Current Decomposition (`cycles`, $`n = 48`$)).**
Both windows ($`L = 0.3, 2`$) at finest quadrature `n = 48` ($`a = 0.6, s = 0.8, \beta_0 = 1.1, \lambda = 0.05`$; all `4` rows across `n = 32, 48` independently recomputed; total-current causal floor $`\kappa = 0.0939440217`$, eight-cycle total-current path budget `4.722141575 > W` confirming `[0%, 100%]` single-current ambiguity). Outward ceilings across `n = 32, 48`: `center` `0` (exact), `return` $`\le 6.218 \times 10^{-15}`$, `transit` $`\le 1.333 \times 10^{-15}`$, `passage` $`\le 8.882 \times 10^{-16}`$, `mechanical` $`\le 3.331 \times 10^{-16}`$, `internal` $`\le 3.997 \times 10^{-15}`$, `floor` `0` (exact), `cost` `0` (exact), `quadrature` $`\le 2.665 \times 10^{-15}`$.

| $`L`$ | Period $`H`$ | Total Window $`W`$ | Two Streams $`W_0`$ | Internal $`W_1`$ | 3-Current Causal Min / $`W`$ | 3-Current Max / $`W`$ |
|---:|---:|---:|---:|---:|---:|---:|
| `0.3` | `7.054603027` | `0.431905419` | `0.08233028405` | `0.3495751349` | `0` | `0.8093789047` |
| `2` | `7.054603027` | `1.658781706` | `0.5019486102` | `1.156833096` | `0.6713759791` | `0.6973992369` |

**Table 19 (Package 435 — Tilted-Slice Kink Stability and Compulsory Two-Slice Overlap at $`L = 2`$ in Units of $`a`$ (`tilts`, $`n = 40`$)).**
All `9` finest-quadrature (`n = 40`) tilted slices across kink speed $`v \in \{0, 0.0004, -0.0004\}`$ and slice slope $`c \in \{-0.1, 0, 0.1\}`$ (all `18` across `n = 24, 40` independently recomputed). Outward ceilings across `n = 24, 40`: `energy` $`\le 2.665 \times 10^{-15}`$, `square` $`\le 2.665 \times 10^{-15}`$, `mass` $`\le 6.662 \times 10^{-16}`$, `captured` $`\le 1.064 \times 10^{-13}`$, `analytic bound` $`\le 2.221 \times 10^{-16}`$, `necessary` `0` (exact), `tilt refinement` $`\le 1.049 \times 10^{-13}`$.

| Speed $`v`$ | Slope $`c`$ | Excess $`\Delta`$ | Total $`\mathcal{M}`$ | Captured $`W_{1,\mathrm{win}}/a`$ | Lower Floor $`B`$ | Compulsory Overlap $`2B - \mathcal{M}`$ |
|---:|---:|---:|---:|---:|---:|---:|
| `0` | `-0.1` | `0` | `2` | `1.92805516` | `1.214995055` | `0.4299901095` |
| `0` | `0` | `0` | `2` | `1.92805516` | `1.349994505` | `0.6999890106` |
| `0` | `0.1` | `0` | `2` | `1.92805516` | `1.214995055` | `0.4299901095` |
| `0.0004` | `-0.1` | `6.400000768e-07` | `1.99999984` | `1.928066332` | `1.193714572` | `0.3874293038` |
| `0.0004` | `0` | `6.400000768e-07` | `1.99999984` | `1.928055029` | `1.326349524` | `0.6526992087` |
| `0.0004` | `0.1` | `6.400000768e-07` | `1.99999984` | `1.928043724` | `1.193714572` | `0.3874293038` |
| `-0.0004` | `-0.1` | `6.400000768e-07` | `1.99999984` | `1.928043724` | `1.193714572` | `0.3874293038` |
| `-0.0004` | `0` | `6.400000768e-07` | `1.99999984` | `1.928055029` | `1.326349524` | `0.6526992087` |
| `-0.0004` | `0.1` | `6.400000768e-07` | `1.99999984` | `1.928066332` | `1.193714572` | `0.3874293038` |

---

<a id="p436"></a>
## 8. Package 436: Finite-Time Zero-Momentum Moving Patches, Rim Azimuthal Compensation, and Conditional Cycle Inertia

### 8.1 Tier I — Exact Continuum Theorems (Package 436 `BALANCE.md`, `RIM.md`, `PATCH.md`, `REJECTED.md`)

In open three-dimensional space over the equatorial rotor $`R_3(at)e_1`$ ($`0 < a < 1`$, $`s = \sqrt{1 - a^2}`$), write $`V = N_t`$, $`L_i = N_i`$, $`K = e_3\times N`$, $`A = I_2 + L L^\top`$, $`d = \sqrt{\det(A - VV^\top)} > 0`$, $`\Lambda = d(A - VV^\top)^{-1}`$, $`G = L^\top\Lambda L`$, background-subtracted energy $`e = h - 1/s`$, momentum $`p = -L^\top\Pi`$, stress $`T = G + (s - d)I_3`$, rotor work $`w = e - a(q - a/s)`$, and work flux $`F = p - aj`$.

**Theorem 8.1 (Moving-Window Boundary Moments, Cylindrical Rim-Compensation Identity, and Conditional Inertia Floor).**
1. *(Moving-window moment balances and global cycle inertia.)* For a window $`\Omega`$ translating at $`u e_z`$ ($`0 < u < s`$, co-moving coordinate $`y = x - ut e_z`$) over duration $`S`$, let $`[\cdot]`$ denote space-time average over $`\Omega \times [0, S]`$ and $`D_i(b, J) = S^{-1}\Delta\int_\Omega y_i b + S^{-1}\int_0^S\oint_{\partial\Omega} y_i(J - u e_z b)\cdot\nu`$. Exact conservation laws yield two independent boundary-moment checks:
   ```math
   \mathcal{P} = u\mathcal{E} + D_z(e, p), \qquad u\mathcal{P} = \bigl[G_{zz} - \tfrac{1}{2}(G_{xx} + G_{yy})\bigr] - D_z(p_z, T_{z\cdot}) + \tfrac{1}{2}\sum_{i=x,y} D_i(p_i, T_{i\cdot}).
   ```
   Surface first moments $`D_i`$ can be large even when net boundary fluxes vanish. For a **full** smooth 3D relative cycle with integrable $`(e, p, T, w, F, G)`$ over space and period (excluding uncompensated dipole phase tails $`(b\cdot x)/\lvert x\rvert^3`$ of Paper LXXXVIII / Package `331`), cutoff removal forces
   ```math
   P = uE e_z, \qquad [T] = u^2 E\,e_z e_z^\top, \qquad [F] = uW e_z,
   ```
   giving exact transverse rotational inertia $`\delta P_\perp/\delta v_\perp = E`$ under spatial rotation (longitudinal inertia along a velocity family additionally involves $`u\,dE/du`$).
2. *(Exact cylindrical rim-compensation identity and exterior work floor.)* For any cylinder $`\rho < R`$ along the entire $`z`$-axis, defining interior mean transverse pressure deficit $`C_R = [d - s - (G_{\rho\rho} + G_{\theta\theta})/2]_{\rho < R}`$ and weighted radial momentum $`M_R(t) = \int x_\perp\min(1, R^2/\rho^2)\cdot p\,d^3x`$, testing momentum balance (with vanishing boundary cutoff at infinity) yields
   ```math
   \frac{\Delta M_R}{S} = -2 C_R + \left[\left(\frac{R}{\rho}\right)^2 (G_{\theta\theta} - G_{\rho\rho})\right]_{\rho > R}.
   ```
   Hence **any full returning cycle with $`C_R > 0`$ must carry a strictly larger weighted exterior azimuthal gradient $`G_{\theta\theta}`$ than radial gradient $`G_{\rho\rho}`$** — excluding azimuthally independent full return outright ($`\Delta M_R/S \le -2C_R < 0`$) and forcing exterior azimuthal support $`[G_{\theta\theta}]_{\rho \ge kR} \ge 2k^2 C_R`$ if compensation is pushed beyond $`kR`$. Using $`2w \ge G_{\rho\rho} + G_{\theta\theta} + 2\lvert F_z\rvert`$, full return with $`X = [G_{xx}] = [G_{yy}] = [d - s]`$, core work $`W_c`$, exterior work $`W_o`$, and core flux $`F_c`$ enforces
   ```math
   X \ge C_R, \qquad W_o \ge C_R + \lvert uW - F_c\rvert, \qquad X \le (1 - u)W
   ```
   (requiring $`W_o \ge C_R/(1 - u)`$ whenever $`F_c = uW_c`$, ruling out a thin low-work rim).
3. *(Measurable inertia floor via Paper LXXXV defect $`Z`$.)* Using Paper LXXXV (Package `319`)'s nonnegative local defect $`Z = s^2 e - (s - d) - s^2\mathrm{tr}\,G = a^2 d + s^2\mathrm{tr}\,\Lambda - 2s \ge 0`$ (with $`Z_c = [Z]_{\rho < R}`$), full return satisfies $`s^2(1 - u^2)E = (3s^2 - 1)X + [Z]`$, whence
   ```math
   s^2(1 - u^2)E \ge Z_c + \begin{cases} (3s^2 - 1)\max(0, C_R), & 3s^2 \ge 1, \\ -(1 - 3s^2)(1 - u)W, & 3s^2 < 1. \end{cases}
   ```
   Whenever $`3s^2 \ge 1`$ ($`a^2 \le 2/3`$), every nontrivial localized returning cycle necessarily has $`E > 0`$ and positive co-moving momentum $`P_z = uE > 0`$.

**Theorem 8.2 (Arbitrarily Long Finite-Horizon Zero-Momentum Moving Patches at Arbitrarily Small Positive Global Energy).**
Consider Paper XCI's exact moving 1D kink patch $`N_1 + iN_2 = e^{iT_0}(v + ic\tanh\xi)`$, $`N_3 = -c\,\mathrm{sech}\,\xi`$ ($`0 < v < 1, c = \sqrt{1 - v^2}, u = sv, T_0 = at, X = az/s, \xi = (X - vT_0)/c`$), which repeats every $`2\pi/a`$ with exact pointwise $`p = 0`$, $`e = 0`$, $`w = G_{zz} = d - s = (a^2/s)\mathrm{sech}^2\xi`$, $`F_z = uw`$, $`T_{zz} = 0`$, $`T_{xx} = T_{yy} = -w`$, $`Z = a^2 w`$, and work per unit transverse area $`2ac > 0`$. For **any** prescribed finite horizon $`S > 0`$, any finite moving observation window around the kink, and any $`\eta > 0`$, there exists a smooth compactly supported 3D Cauchy preparation on the single rotor such that on $`[0, S]`$:
1. inside the entire causal cone of the moving window, the exact 3D solution coincides with the moving 1D kink above (up to a constant $`e_3`$-rotation), so local recurrence is exact with zero local momentum;
2. globally, $`P \equiv 0`$, $`0 < E < \eta`$, and $`0 < W < \infty`$ (obtained by embedding the kink inside a longitudinal zero-net-angle family $`\lambda \in [0, 1]`$ with $`\lvert n_{T_0} \pm n_X\rvert = 1`$ and applying a logarithmic radial cutoff $`\lambda(\rho) = \ell(\log(\rho/R_0)/H)`$, yielding $`0 < E \le \frac{\pi}{aH}\sup_\lambda\int\lvert n_\lambda\rvert^2 dX\int_0^1\lvert\ell'\rvert^2 d\tau = O(1/H)`$ with $`p \equiv 0`$ on $`t = 0`$, while large $`R_0`$ ensures smooth existence up to $`S`$ via local $`H^6 \times H^5`$ strictly hyperbolic energy estimates);
3. full 3D return is nevertheless strictly excluded because axial symmetry keeps $`G_{\theta\theta} \equiv 0`$ while $`C_R > 0`$ inside $`R < R_0 - S`$, forcing $`M_R(t)`$ to decrease strictly from `0` by Theorem 8.1. (No uniform upper bound on global $`W`$ holds as $`S \to \infty`$ or $`\eta \downarrow 0`$, and existence of a genuine 3D cycle remains open.) $`\square`$

### 8.2 Tier II — Verified Numerical Certificates (Package 436 `raw/data.json`, Tables 20–22)

**Table 20 (Package 436 — Exact 1D Zero-Momentum Moving Kink Patch Verified via 4×4 Lorentzian Metric (`plane`)).**
All `6` combinations of $`a \in \{0.4, 0.6, 0.9\}`$ and $`v \in \{0.2, 0.7\}`$, all `6` independently recomputed ($`W = 2a\sqrt{1 - v^2}`$, $`F = \sqrt{1 - a^2}\,v W`$). Outward ceilings: `metric` $`\le 1.777 \times 10^{-15}`$, `return` $`\le 1.910 \times 10^{-15}`$, `work` $`\le 5.552 \times 10^{-15}`$, `flux` $`\le 1.166 \times 10^{-15}`$.

| $`a`$ | $`v`$ | Work / Area $`W`$ | Flux / Area $`F`$ | Pointwise Metric Residual | Full-Cycle Return Residual |
|---:|---:|---:|---:|---:|---:|
| `0.4` | `0.2` | `0.7838367177` | `0.1436796437` | `2.220446049e-16` | `3.330669074e-16` |
| `0.4` | `0.7` | `0.5713142743` | `0.3665327271` | `2.220446049e-16` | `1.512678871e-15` |
| `0.6` | `0.2` | `1.175755077` | `0.1881208122` | `2.393918397e-16` | `3.330669074e-16` |
| `0.6` | `0.7` | `0.8569714114` | `0.4799039904` | `2.393918397e-16` | `7.494005416e-16` |
| `0.9` | `0.2` | `1.763632615` | `0.1537499268` | `1.776356839e-15` | `1.776356839e-15` |
| `0.9` | `0.7` | `1.285457117` | `0.3922224369` | `1.776356839e-15` | `1.909887632e-15` |

**Table 21 (Package 436 — Cylindrical Radial-Moment Balance $`\dot M_R = -2 C_R + [(R/\rho)^2(G_{\theta\theta} - G_{\rho\rho})]_{\rho > R}`$ (`rim`)).**
All `4` rows across azimuthal mode $`m \in \{0, 8\}`$ and quadrature `n = 32, 48` ($`s = 0.8, R = 0.7`$; `n = 32` independently recomputed in pure stdlib). Outward ceilings: `moment` $`\le 1.449 \times 10^{-14}`$, `ring refinement` $`\le 9.659 \times 10^{-15}`$.

| Mode $`m`$ | Nodes $`n`$ | Core Deficit $`C_R`$ | Weighted $`G_{\theta\theta}`$ | Weighted $`G_{\rho\rho}`$ | Moment Rate $`\dot M_R`$ | Exterior Work $`W_o`$ |
|---:|---:|---:|---:|---:|---:|---:|
| `0` | `32` | `9.541952502e-06` | `0` | `0.02999681946` | `-0.03001590337` | `0.04576766492` |
| `8` | `32` | `0.006377054403` | `0.9287158598` | `0.1181004369` | `0.7978613141` | `1.224191373` |
| `0` | `48` | `9.541952502e-06` | `0` | `0.02999681946` | `-0.03001590337` | `0.04576766492` |
| `8` | `48` | `0.006377054403` | `0.9287158598` | `0.1181004369` | `0.7978613141` | `1.224191373` |

**Table 22 (Package 436 — Logarithmic Transverse-Cutoff Energy Decay $`E = O(1/H)`$ at Zero Momentum (`arc`)).**
All `8` rows across quadrature `n = 64, 96` and log-width $`H \in \{1, 2, 4, 6\}`$ ($`a = 0.6, s = 0.8, v = 0.6`$; `n = 64` independently recomputed). Outward ceilings: `momentum` $`\le 1.735 \times 10^{-17}`$, `bound scaling` $`\le 3.331 \times 10^{-16}`$, `limit scaling` $`\le 4.441 \times 10^{-16}`$, `arc refinement` $`\le 8.490 \times 10^{-12}`$.

| Nodes $`n`$ | Log-Width $`H`$ | Global Excess $`E`$ | Analytic Upper Bound $`B`$ | Asymptotic $`H E`$ Limit | Max $`\lvert p\rvert`$ | Max Slope $`\lvert c\ell f_X\rvert`$ |
|---:|---:|---:|---:|---:|---:|---:|
| `64` | `1` | `0.6429668771` | `0.652638796` | `0.6439633094` | `1.734723476e-17` | `0.6940465564` |
| `64` | `2` | `0.3219181825` | `0.326319398` | `0.6439633094` | `1.734723476e-17` | `0.6940465564` |
| `64` | `4` | `0.1609879827` | `0.163159699` | `0.6439633094` | `1.734723476e-17` | `0.6940465564` |
| `64` | `6` | `0.1073268607` | `0.1087731327` | `0.6439633094` | `1.734723476e-17` | `0.6940465564` |
| `96` | `1` | `0.6429668771` | `0.652638796` | `0.6439633094` | `1.304760245e-17` | `0.6943044241` |
| `96` | `2` | `0.3219181825` | `0.326319398` | `0.6439633094` | `1.301720212e-17` | `0.6943044241` |
| `96` | `4` | `0.1609879827` | `0.163159699` | `0.6439633094` | `1.301132462e-17` | `0.6943044241` |
| `96` | `6` | `0.1073268608` | `0.1087731327` | `0.6439633094` | `1.301063785e-17` | `0.6943044241` |

---

<a id="p437"></a>
## 9. Package 437: Speed-One Transverse Flux Locking, Degree-Zero Torus Impulses, Drifting-Support Subtraction, and Defect Bounds

### 9.1 Tier I — Exact Continuum Theorems (Package 437 `LOCK.md`, `CELL.md`, `PASSAGE.md`, `NEAR.md`, `REJECTED.md`)

On flat Minkowski spacetime with transverse coordinates $`(x, y)`$, longitudinal coordinate $`z`$, and quiet vacuum subtraction ($`T_{ij} = N_i^\top\Lambda N_j + (1 - d)\delta_{ij}`$), measure across a fixed plane $`z = \mathrm{const}`$ the transverse momentum flux $`P = (T_{zx}, T_{zy})`$ and oriented area-transport flux $`A = (-F_{ty}, F_{tx})`$ alongside section area density $`f = F_{xy}`$, obeying $`\partial_t f + \mathrm{div}_\perp A = 0`$ and $`\partial_t(-B_\perp) + \partial_z A + (\partial_y F_{tz}, -\partial_x F_{tz}) = 0`$ identically from $`dF = 0`$. Set $`L = (N_x, N_y)`$, $`C = I_2 + L L^\top`$, $`d_0 = \sqrt{\det C}`$, $`\Lambda_0 = d_0 C^{-1}`$.

**Theorem 9.1 (Speed-One Unidirectional Locking, Open-Plane Pointwise Flux Identity, and Periodic-Torus Degree Dichotomy).**
Consider a smooth speed-`1` relative cycle along $`+z`$ over a static $`z`$-independent support (open plane or arbitrary flat transverse torus; open $`\zeta = z - t`$) whose mechanical densities repeat in $`(x, y, \zeta)`$ after period $`S`$ and whose excess currents $`(\delta b, \delta J)`$ for $`(b, J) = (h - 1 - p_z, p - T_{z\cdot})`$ are $`L^1`$-integrable over space and period.
1. *(Unidirectional reduction.)* The moving-frame first-moment balance
   ```math
   \Delta\int_\Omega \zeta\,\delta b + \int_0^S\oint_{\partial\Omega} \zeta(\delta J - e_z\delta b)\cdot\nu = -\int_0^S\int_\Omega (V + Z)^\top\Lambda(V + Z)
   ```
   (passing to infinity via $`\zeta\chi(\lvert(x, y, \zeta)\rvert/R)`$) forces $`V + Z \equiv 0`$, hence $`N = M(x, y, u)`$ ($`u = t - z`$), excluding any independent internal oscillation at fixed $`\zeta`$. Every $`u`$-slice is a stationary map of $`\int (d_0 - 1)\,dx\,dy`$, with $`p_\perp = P = -L^\top\Lambda_0 U`$, $`B_\perp = -A`$, $`h - 1 = d_0 - 1 + U^\top\Lambda_0 U`$, and $`p_z = U^\top\Lambda_0 U`$ ($`U = M_u`$).
2. *(Open-plane pointwise flux lock and finite-3D-energy exclusion.)* On the open plane with $`\int (d_0 - 1)\,dx\,dy < \infty`$ at each $`u`$, testing the divergence-free transverse stress $`T_\perp = L^\top\Lambda_0 L + (1 - d_0)I_2`$ (whose trace satisfies $`2 - (2 + \lvert L\rvert^2)/d_0 \le 0`$) against $`(x, y)\chi(\rho/R)`$ forces pointwise conformality $`N_y = \epsilon N\times N_x`$ with a single constant sign $`\epsilon = \pm 1`$ across every nonconstant connected slice (and across all $`u`$ for smooth compactifiable nonzero degree), locking **pointwise without averaging**
   ```math
   A = \epsilon P
   ```
   (deriving Paper XCVII / Package `366`'s holomorphic identity from recurrence and finite section energy). Conversely, finite total 3D energy with quiet infinity excludes all nontrivial smooth compactifiable speed-`1` cycles.
3. *(Flat-torus constant-stress dichotomy and degree-zero closed-loop impulse.)* On any flat transverse torus, the symmetric positive unit-determinant matrix $`H = d_0(I_2 + L^\top L)^{-1} = I_2 - T_\perp`$ is divergence-free, hence every nonzero Fourier mode is rank-`1` orthogonal to $`k`$, giving $`\det\bar H = \overline{\det H} = 1`$ and forcing **$`H`$ to be spatially constant** at every $`u`$.
   - If $`H = I_2`$ (including every nonzero-degree slice), the section is conformal and $`A = \epsilon P`$ holds pointwise.
   - If $`H \neq I_2`$ (degree zero), principal axes give $`N_X = a_1 e`$, $`N_Y = b_1(N\times e)`$, $`a_1^2 = c(1 + b_1^2) - 1`$ ($`c > 1`$), whose connection 1-form $`\omega_X = -c\,\partial_Y b_1/a_1`$, $`\omega_Y = \partial_X b_1/a_1`$ has exact periodic primitives, forcing **zero cell-averaged area density and area flux at every instant**:
     ```math
     \bar f \equiv 0, \qquad \overline{F_{ui}} \equiv 0, \qquad \bar A \equiv 0.
     ```
   Thus $`\bar P = 0, \bar A \neq 0`$ is excluded in both torus sectors. Conversely, taking the explicit smooth degree-zero torus map $`n = (\sin f_0\cos ky, \sin f_0\sin ky, \cos f_0)`$ with $`f_0'(x) = \sqrt{b(1 + k^2\sin^2 f_0) - 1}`$ ($`b > 1, k > 0`$) and rotating $`M = R(u)n`$ along a closed rectangular path $`R = R_x(\alpha_1)R_y(\beta_1)`$ of corners $`(0, 0) \to (0, B) \to (A_0, B) \to (A_0, 0) \to (0, 0)`$ returns $`(N, \Pi)`$ identically to $`(n, 0)`$ (zero net angle turns) while transmitting nonzero opposite-sign cell-averaged transverse momentum at zero mean area:
   ```math
   \int \bar P_y\,du = -k I_3 A_0 \sin B \neq 0, \qquad \int \bar A\,du = 0, \qquad I_\perp = \tfrac{1}{2}\bigl(b^{-1/2} + \sqrt{b}\,\overline{\cos^2 f_0}\bigr), \qquad I_3 = \sqrt{b}\,\overline{\sin^2 f_0}, \qquad \overline{p_z} = I_\perp(\Omega_1^2 + \Omega_2^2) + I_3\Omega_3^2,
   ```
   where reversing path orientation flips the sign of transmitted momentum at identical energy cost, and stretching duration by $`\lambda`$ divides cell energy by $`\lambda`$.

**Theorem 9.2 (Open-Plane Passage Moment, Drifting-Support Subtraction, and Quantitative Non-Recurrent Defect Bound).**
1. *(Open-plane passage moment and drifting conformal support.)* On any plane $`z`$ without speed assumptions, $`\int_{t_0}^{t_1}\int_D A = \Delta\int_D x_\perp f + \int_{t_0}^{t_1}\oint_{\partial D} x_\perp(A\cdot\nu)`$, so nonzero integrated $`A`$ over a full open-plane passage requires either a net shift of the first moment of $`f`$ or a boundary contribution. Boosting a degree-`1` conformal wave $`n(x' - X(u), y)`$ ($`G = 4\pi`$, $`\Delta = X(+\infty) - X(-\infty)`$, $`K = \int (X')^2 du`$) transversely at speed $`b \in (0, 1)`$ ($`\gamma = (1 - b^2)^{-1/2}`$) yields laboratory integrals (with displaced-background area subtraction $`\gamma b g`$)
   ```math
   \mathcal{P}_x = \gamma G(\Delta + bK), \qquad \mathcal{A}_x = \gamma G\Delta, \qquad \int p_z\,dt\,dx\,dy = \gamma G(K + b\Delta).
   ```
   Hence $`\Delta = 0, K > 0`$ gives full return with $`\mathcal{P}_x \neq 0, \mathcal{A}_x = 0`$, whereas $`\Delta = -bK \neq 0`$ gives $`\mathcal{P}_x = 0, \mathcal{A}_x \neq 0`$ (requiring a sign flip $`1 + bX' < 0`$ in $`f`$ for single-sign $`X'`$, but achievable with strictly positive $`1 + bX' > 0`$ using sign-changing $`X' = c h_1 - 2c h_2`$). Subtracting uniform support drift directly restores the **exact pointwise** conformal lock:
   ```math
   P_x - b p_z = A_x - b f = \frac{g X'}{\gamma}.
   ```
2. *(Quantitative defect bound without recurrence.)* For any smooth regular jet, orientation choice $`\epsilon = \pm 1`$, and conserved excess $`\mu = h - p_z - 1 - \epsilon f`$, defining $`\delta = h + \Pi\cdot Z - d_0`$ and $`R = \Pi + d_0 C^{-1}Z`$ yields two exact nonnegative squares:
   ```math
   \delta(h + d_0 - \Pi\cdot Z) = R^\top C R \ge 0, \qquad (\mu - \delta)(d_0 + 1 + \epsilon f) = \lvert N_y - \epsilon N\times N_x\rvert^2 \ge 0.
   ```
   Consequently $`\mu \ge 0`$, and wherever $`h \le H`$,
   ```math
   \lvert P - \epsilon A\rvert \le K_H\sqrt{(h - 1)\mu}, \qquad K_H = \sqrt{H + 1}\Bigl[(2 + H^2)\sqrt{3H} + (1 + 3H)\sqrt{2H}\Bigr],
   ```
   integrating over any aperture and positive weight to $`\lvert\int P - \epsilon\int A\rvert^2 \le K_H^2 \int (h - 1)\int \mu`$. $`\square`$

### 9.2 Tier II — Verified Numerical Certificates (Package 437 `raw/data.json`, Tables 23–25)

**Table 23 (Package 437 — Exact Defect Squares and Conformal-Locking Bound Across Representative Derivative Jets (`jets`)).**
Representative `10` of `128` derivative jets (`j = 0, 1` generic at $`\epsilon = +1`$; `j = 48..51` conformal/perturbed at $`\epsilon = +1`$; `j = 56, 57, 62, 63` at $`\epsilon = -1`$; all `128` independently recomputed via exact `4×4` Lorentzian metric). Outward ceilings across all `128` jets: `null` $`\le 2.443 \times 10^{-15}`$, `one` $`\le 2.303 \times 10^{-14}`$, `two` $`\le 1.860 \times 10^{-14}`$, `bound` $`\le 1.388 \times 10^{-17}`$, `conformal` $`\le 9.156 \times 10^{-16}`$, `price` $`\le 1.777 \times 10^{-15}`$.

| Jet $`j`$ | Sign $`\epsilon`$ | $`h`$ | $`d`$ | $`\delta`$ | $`\mu`$ | $`\lvert P - \epsilon A\rvert`$ | Upper Bound $`K_h\sqrt{(h - 1)\mu}`$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `0` | `1` | `1.582537865` | `1.287221695` | `0.4435779986` | `0.5731393713` | `0.3593219452` | `18.6086617` |
| `1` | `1` | `1.916574494` | `1.713859047` | `0.5632701648` | `0.9817927111` | `0.3720681676` | `43.44760778` |
| `48` | `1` | `2.48` | `1` | `-6.661338148e-16` | `0` | `0` | `0` |
| `49` | `1` | `2.479702464` | `1.000119993` | `1.239702407e-08` | `1.739702493e-08` | `0.0001216406546` | `0.01227686389` |
| `50` | `1` | `2.49` | `1.01` | `4.440892099e-16` | `-2.15105711e-16` | `1.387778781e-17` | `0` |
| `51` | `1` | `2.489708973` | `1.010119993` | `1.232382751e-08` | `1.727432287e-08` | `0.0001212879709` | `0.01237800117` |
| `56` | `-1` | `2.48` | `1` | `-6.661338148e-16` | `0` | `0` | `0` |
| `57` | `-1` | `2.479702464` | `1.000119993` | `1.239702407e-08` | `1.739702493e-08` | `0.0001216406546` | `0.01227686389` |
| `62` | `-1` | `6.48` | `5` | `1.776356839e-15` | `1.776356839e-15` | `9.155133597e-16` | `7.219330982e-05` |
| `63` | `-1` | `6.479825294` | `5.000119994` | `6.479670134e-09` | `7.479670217e-09` | `0.0001467800729` | `0.1481275891` |

**Table 24 (Package 437 — Degree-Zero Periodic Torus Closed-Loop Transverse Impulse at Zero Mean Area (`cell`, $`n = 96`$)).**
All `9` finest-quadrature (`n = 96`) closed-loop runs across $`(b, k) \in \{(1.4, 0.7), (2, 1), (3, 1.6)\}`$ ($`A_0 = 0.7, B = 0.45`$; all `6` cell structures across `n = 64, 96` independently recomputed). Local `rms` of $`A`$ at unit $`\Omega_3`$ is strictly positive while cell mean $`\bar A = 0`$. Outward ceilings across `n = 64, 96`: `cell zero` $`\le 2.221 \times 10^{-16}`$, `cell impulse` $`\le 2.221 \times 10^{-16}`$, `cell energy` $`\le 2.221 \times 10^{-16}`$, `closed loop` $`\le 5.552 \times 10^{-17}`$, `reversal` $`\le 2.221 \times 10^{-16}`$, `cell refinement` $`\le 5.948 \times 10^{-12}`$.

| $`b`$ | $`k`$ | Nodes $`n`$ | Local $`A`$ RMS | Loop Dir. | Duration Scale | Transmitted $`\int\bar P_y\,du`$ | Cell Energy $`W`$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `1.4` | `0.7` | `96` | `0.6263095245` | `1` | `1` | `-0.1105491311` | `1.382049736` |
| `1.4` | `0.7` | `96` | `0.6263095245` | `-1` | `1` | `0.1105491311` | `1.382049736` |
| `1.4` | `0.7` | `96` | `0.6263095245` | `1` | `3` | `-0.1105491311` | `0.4606832452` |
| `2` | `1` | `96` | `1.026636003` | `1` | `1` | `-0.1861840227` | `1.393793613` |
| `2` | `1` | `96` | `1.026636003` | `-1` | `1` | `0.1861840227` | `1.393793613` |
| `2` | `1` | `96` | `1.026636003` | `1` | `3` | `-0.1861840227` | `0.464597871` |
| `3` | `1.6` | `96` | `1.734135547` | `1` | `1` | `-0.3412908948` | `1.491317102` |
| `3` | `1.6` | `96` | `1.734135547` | `-1` | `1` | `0.3412908948` | `1.491317102` |
| `3` | `1.6` | `96` | `1.734135547` | `1` | `3` | `-0.3412908948` | `0.4971057007` |

**Table 25 (Package 437 — Drifting Open Conformal Support Comparing Raw vs. Drift-Subtracted Fluxes (`boost`, $`n = 96`$)).**
All `6` finest-quadrature (`n = 96`) drift regimes (`return`, `fold`, `mix`) at $`b = 0.5, 0.8`$ (all `12` across `n = 64, 96` independently recomputed). Note that `fold` flips $`1 + bX' < 0`$ (`edge = -0.2269718071`), whereas `mix` zeroes $`\mathcal{P}_x`$ at nonzero $`\mathcal{A}_x`$ while keeping $`1 + bX' \ge 0.5092112772 > 0`$. Outward ceilings across `n = 64, 96`: `drift P` $`\le 7.106 \times 10^{-15}`$, `drift power` $`\le 2.843 \times 10^{-14}`$, `drift A` $`\le 7.106 \times 10^{-15}`$, `drift rel` $`\le 7.106 \times 10^{-15}`$, `local` $`\le 1.830 \times 10^{-13}`$, `closed area` $`\le 3.553 \times 10^{-15}`$, `cancel` $`\le 4.608 \times 10^{-15}`$, `drift refinement` $`\le 1.286 \times 10^{-10}`$.

| Mode | Drift $`b`$ | Nodes $`n`$ | Shift $`\Delta`$ | Cost $`K`$ | Raw $`\mathcal{P}_x`$ | Subtracted $`\mathcal{A}_x`$ | Power $`\int p_z`$ | Drift-Subtracted $`\int (A_x - bf)`$ | Min $`1 + bX'`$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| return | `0.5` | `96` | `1.001661184e-17` | `0.9833808129` | `7.134621973` | `0` | `14.26924395` | `-8.881784197e-16` | `0.5001324838` |
| fold | `0.5` | `96` | `-1.481225146` | `2.962450292` | `3.053113318e-15` | `-21.49316183` | `32.23974274` | `-16.11987137` | `-0.2269718071` |
| mix | `0.5` | `96` | `-0.2962450292` | `0.5924900584` | `0` | `-4.298632365` | `6.447948548` | `-3.223974274` | `0.5092112772` |
| return | `0.8` | `96` | `1.001661184e-17` | `0.9833808129` | `16.47670367` | `-3.552713679e-15` | `20.59587958` | `0` | `0.200211974` |
| fold | `0.8` | `96` | `-0.9257657163` | `1.157207145` | `1.998401444e-15` | `-19.38919182` | `8.72513632` | `-6.980109056` | `-0.2269718071` |
| mix | `0.8` | `96` | `-0.1851531433` | `0.2314414291` | `-8.881784197e-16` | `-3.877838364` | `1.745027264` | `-1.396021811` | `0.5092112772` |

---

## 10. Cross-Package Synthesis: Local Density, Moving Recurrence, Causal Accounting, and Boundary-Moment Diagnostics

Taken together across Packages `430–437`, five structural laws emerge cleanly within the unmodified pure-root $`\alpha = 0`$ action $`\mathcal{L}_0 = 1 - \sqrt{D}`$:

1. **Local density alone never fixes fibre topology, traction sign, or momentum:** High initial work density at constant colour and constant direction-gradient slope admits zero initial spatial rank and identical pointwise mechanics, yet splits sharply by third-derivative level geometry ($`[t^4]T_{\nu m}`$ and $`[t^6]\mathcal{F}`$, §2), while moving-face normal pressure without work inflow is capped universally below `1` even as tension grows linearly with $`e`$.
2. **Exact moving recurrence quantizes internal periods on a rotor yet remains jointly fragile and non-autonomous without exterior closure:** On an active line, nontrivial equal-phase moving recurrence with the decay and zero-lift assumptions of §3 forces pointwise background mechanics and quantizes velocities to a finite spectral list at fixed internal period with minimal half-period antipodal triple $`(1, 3, 5)`$ (§3), yet equal-budget perturbations split joint localization without restoring force. In open three-dimensional space, local recurrence inside any finite moving window can even be imitated over any finite horizon at zero global momentum and arbitrarily small global energy excess (§8), whereas a genuine full 3D returning cycle with positive core transverse deficit $`C_R > 0`$ demands exterior azimuthal gradient compensation and exterior work $`W_o \ge C_R+\lvert uW-F_c\rvert`$ (hence $`W_o\ge C_R/(1-u)`$ if $`F_c=uW_c`$), certifying positive inertia $`E > 0`$ whenever $`3s^2 \ge 1`$.
3. **Genuine open-space return and phase-sensitive receiver exchange require higher-order multi-front interactions:** Two forward equatorial fronts produce only exact phase delays, whereas three forward fronts generate a non-vanishing compact cubic backward source with algebraic far tail and coherent frequency selection $`\Lambda = (1 + c)\Omega, \xi = (1 - c)\Omega`$ (§4). At a transverse receiver on a long periodic circle, single-pulse delays cancel identically in adapted null coordinates, allowing, for the pulse and receiver preparations of Theorems 5.1–5.2, phase-sensitive work exchange at order $`s\delta^2\varepsilon^2`$ (shifting to $`s\delta^2\varepsilon^3`$ at $`k_*^2 = (2 - a^2)/s^2`$) dominated by cross-interference rather than self-energy of the scattered field (§5).
4. **Laboratory spacing, local recurrence, and total-current tracking cannot substitute for multi-current and clock accounting:** No finite-work 1D mechanical environment can permanently halt unbounded internal divergence, whereas infinite-work bounded-initial-density environments can focus, collapse, or freeze the internal clock onto a single null slice (§6). Similarly, exact full-state recurrence across periodic counter-propagating streams can hide 100% mechanical stream replacement, so distinguishing a persistent internal kink from pure transit requires separating the three conserved currents $`(\omega_A, \omega_B, \omega_1)`$ and applying the sharp strip-metric causal accounting bounds or tilted-slice orbital stability (§7).
5. **Boundary geometry and frame subtraction govern whether momentum and area fluxes lock:** For speed-`1` relative cycles over static supports, finite open-plane section energy forces pointwise conformality and exact lock $`A = \epsilon P`$, whereas a degree-zero flat torus forces zero cell-averaged area flux $`\bar A \equiv 0`$ while admitting closed-loop nonzero impulse transmission; on a transversely drifting conformal support, raw integrals decouple $`\mathcal{P}_x`$ and $`\mathcal{A}_x`$, and pointwise locking is restored only after subtracting uniform support drift, with quantitative finite-aperture error governed by the conserved defect $`\mu = h - p_z - 1 - \epsilon f \ge 0`$ (§9).

---

## 11. Tier III — Unified `30`-Item `OPEN` Ledger (Packages 430–437)

Every unresolved pure-PDE question recorded across `packet_430..437/OPEN.md` is reproduced in full below with exact archive provenance (`packet_430/OPEN.md` through `packet_437/OPEN.md`, all bundled verbatim inside `PAPER_CV_PRIMARY_INPUTS.zip`). None of these `30` items is claimed closed, settled, or solved in this monograph.

**Table 26 (Unified `30`-Item `OPEN` Ledger Across Packages `430–437`).**
Complete `30`-item inventory (`4 + 4 + 4 + 4 + 3 + 3 + 4 + 4 = 30`) directly anchored to the verbatim `OPEN.md` files bundled inside `PAPER_CV_PRIMARY_INPUTS.zip`.

| Open ID | Pkg | Unresolved Pure-PDE Problem | Archive Source | Status |
|---|---:|---|---|---|
| `OPEN-430.1` | 430 | Classify the general level-dependent slope case $`\lvert\nabla\beta\rvert^2 = F(\beta) > 0`$, where the fourth-order area-form coefficient still vanishes but spatial derivatives of the cubic $`f`$-correction do not all drop out of the sixth-order calculation. | `packet_430/OPEN.md` | OPEN |
| `OPEN-430.2` | 430 | Starting from initial spatial rank `1`, characterize which tangent-motion components preserve spatial rank $`\le 1`$ under nonzero normal momentum transfer beyond fixed great-circle images and symmetric rank-one cycles. | `packet_430/OPEN.md` | OPEN |
| `OPEN-430.3` | 430 | For a finite high-density region, determine over what duration an exterior region actually absorbs the calculated momentum without shape breakdown, accounting for full boundary motion, lateral fluxes, and exterior-pattern backreaction. | `packet_430/OPEN.md` | OPEN |
| `OPEN-430.4` | 430 | Determine the joint asymptotics as both initial momentum magnitude $`P \to \infty`$ and gradient slope $`k \to \infty`$ grow simultaneously; small fixed-$`k`$ coefficients do not control evolution over durations growing with density. | `packet_430/OPEN.md` | OPEN |
| `OPEN-431.1` | 431 | Determine how the minimum moving-cycle period changes when the right-end lifted angle $`\phi`$ is nonzero; half-period antipodal symmetry forces zero right lift, whereas general non-antipodal return requires modifying the spectral endpoint normalizations. | `packet_431/OPEN.md` | OPEN |
| `OPEN-431.2` | 431 | Determine the timescale on which small transverse perturbations destroy joint 1D moving transport, noting that the 1D construction has infinite total 3D work and the decoupled $`(A, B)`$ transport system is no longer closed once transverse neighbours are freed. | `packet_431/OPEN.md` | OPEN |
| `OPEN-431.3` | 431 | Determine whether a different solution class can distinguish two organizations carrying opposite conserved internal integrals on a shared asymptotic rotor phase, rather than a half-period shift of one solution whose compensating current has not escaped. | `packet_431/OPEN.md` | OPEN |
| `OPEN-431.4` | 431 | Determine how much additional selection information full spectral data provide under separate bounds on internal integrals, since equal-budget splitting preserves physical budgets while altering spectral parameters without explaining how exact commensurability arises. | `packet_431/OPEN.md` | OPEN |
| `OPEN-432.1` | 432 | Determine what fraction of a genuine cubic backward wave is re-absorbed upon striking a localized internal oscillation once transverse layer instability is included, beyond the equatorial phase-channel return established here. | `packet_432/OPEN.md` | OPEN |
| `OPEN-432.2` | 432 | Remove the transverse $`z`$-plateau and derive an analogue of the backward Radon projection when all three spatial coordinates are active along the entire path, where three linear phases intersect non-compactly and edge control is essential. | `packet_432/OPEN.md` | OPEN |
| `OPEN-432.3` | 432 | Determine whether a comparable $`O(1)`$ work fraction can return as coherent interaction length $`H`$ grows without seeding an initial backward wave; the spectral coefficient formula is not uniform in $`H`$ for the full nonlinear evolution. | `packet_432/OPEN.md` | OPEN |
| `OPEN-432.4` | 432 | Determine what fraction of exact $`w`$-current flowline labels exiting through a specific receiving disk later re-enter through the same disk, which volumetric balance across the full dividing plane does not determine. | `packet_432/OPEN.md` | OPEN |
| `OPEN-433.1` | 433 | Determine the leading work transfer produced by a single genuine open-space backward wave from the three-front mechanism, since a single planar wave leaves only coordinate shifts and transverse corrections plus simultaneous core outflow must be computed directly. | `packet_433/OPEN.md` | OPEN |
| `OPEN-433.2` | 433 | Determine whether a short localized receiver retains its net work gain after dispersing into free components and completing a subsequent long-circle transit, given that the analytic window grows with $`H`$ and no fixed-window sign guarantee holds over those times. | `packet_433/OPEN.md` | OPEN |
| `OPEN-433.3` | 433 | Determine the cumulative phase and work law across many encounters including backreaction on both phase pulses, noting that distinct transverse wavenumbers $`k`$ induce distinct adapted time coordinates and non-identical delays even for identical pulses. | `packet_433/OPEN.md` | OPEN |
| `OPEN-433.4` | 433 | Determine whether a substantial absorption fraction can be achieved at small receiver budget without fine-tuning encounter phase $`\theta`$, since shifting $`\theta`$ by $`\pi/2`$ flips the sign of the leading work transfer. | `packet_433/OPEN.md` | OPEN |
| `OPEN-434.1` | 434 | When free transverse exchange couples the sectors, the two positive work reserves need no longer be separately conserved; determine what lower bound survives on laboratory spacing change after subtracting transport and composition shift at both ends. | `packet_434/OPEN.md` | OPEN |
| `OPEN-434.2` | 434 | Determine the exact sharp minimum total environment cost required to maintain bounded laboratory width over a prescribed horizon $`S`$ when density compression and internal-clock slowing act simultaneously; only the linear order in $`S`$, not the optimal prefactor, is known. | `packet_434/OPEN.md` | OPEN |
| `OPEN-434.3` | 434 | Determine what survives of the focusing limit measures when $`\lvert\Pi \pm N_x\rvert`$ vanishes on open sets along the incoming fronts so that the characteristic coordinate change ceases to be automatically invertible while local price densities remain well defined. | `packet_434/OPEN.md` | OPEN |
| `OPEN-435.1` | 435 | Determine the exact minimum old-work fraction that **never exits** the window at any intermediate time under permitted counter-propagating causal decompositions with continuous causal paths, beyond the endpoint-presence formula and repeated-crossing edge bound. | `packet_435/OPEN.md` | OPEN |
| `OPEN-435.2` | 435 | Determine which additional local map observables beyond the three conserved 1D currents $`(\omega_A, \omega_B, \omega_1)`$ further tighten admissible causal accounting ranges under joint transport, without assigning physical carrier status to arbitrary decompositions. | `packet_435/OPEN.md` | OPEN |
| `OPEN-435.3` | 435 | Under small transverse spatial dependence, determine whether the internal current $`\omega_1`$ remains approximately conserved over the timescale of counter-propagating stream replacement, and whether compact 3D patterns can be retained. | `packet_435/OPEN.md` | OPEN |
| `OPEN-436.1` | 436 | Determine whether the cylindrical rim-compensation balance can be satisfied simultaneously at all radii $`R`$ with positive central deficit $`C_R > 0`$ while preserving full 3D return, localization, and peripheral azimuthal gradients — or prove a stronger exclusion. | `packet_436/OPEN.md` | OPEN |
| `OPEN-436.2` | 436 | Determine whether the imitation horizon $`S`$ of a finite-time zero-momentum moving patch admits a sharp upper bound given fixed global rotor work $`W`$ and fixed moving window size when exterior Cauchy data are unconstrained. | `packet_436/OPEN.md` | OPEN |
| `OPEN-436.3` | 436 | In the fast-rotor regime $`3s^2 < 1`$, determine whether the full 3D equations admit a nontrivial localized relative cycle with $`E = 0`$ and vanishing surface corrections, which the negative/zero right-hand side of the inertia floor does not decide. | `packet_436/OPEN.md` | OPEN |
| `OPEN-436.4` | 436 | In the presence of a nonvanishing asymptotic phase-dipole tail, determine which finite-cylinder measurements suffice to reconstruct operational inertia by comparing tilted spacetime sections. | `packet_436/OPEN.md` | OPEN |
| `OPEN-437.1` | 437 | Determine the fate of degree-zero torus flux separation under free perturbations outside the unidirectional speed-`1` class, checking the dynamical stability of the periodic support and the propagating signal separately. | `packet_437/OPEN.md` | OPEN |
| `OPEN-437.2` | 437 | Determine whether nonzero integrated area transfer at zero momentum transfer is achievable on a **stationary** support under a different motion law with a localized net change in $`f`$ (requiring a first-moment shift of $`f`$ when boundary flux vanishes). | `packet_437/OPEN.md` | OPEN |
| `OPEN-437.3` | 437 | Determine what survives of the closed-loop torus impulse transmission when the periodic transverse pattern is cut off to finite total 3D energy and observed after boundary signals arrive from the cutoff rim. | `packet_437/OPEN.md` | OPEN |
| `OPEN-437.4` | 437 | Improve the quantitative non-recurrent defect inequality to an integral test free of the pointwise upper ceiling $`h \le H`$ and weighted solely by excess wave motion relative to the support rather than full $`h - 1`$. | `packet_437/OPEN.md` | OPEN |

---
