# Study CII

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. Local notation, section and equation numbers belong to this study. Verify the action and the exterior in each argument. The common starting point is [A–C](../base/CORE.md). References to original tables and computations describe the source edition. A missing line is marked below.

## 1. Model Setup, Provenance, and Epistemological Framework

### 1.1 Unmodified Pure-Root Action and Exact Conserved Currents

We study smooth classical maps $`N : \mathcal{M} \to S^2 \subset \mathbb{R}^3`$ ($`\lvert N\rvert = 1`$) on flat Minkowski spacetime $`(\mathbb{R}^{1,3}, \eta)`$ — with explicitly declared spatial periodicity on periodic strips $`\mathbb{R}_t \times S^1_{x,2\ell} \times S^1_{y,2\pi/k}`$ (§2), $`\mathbb{R}_t \times S^1_{x,L}`$ (§§3, 7), periodic/open 1+1D null trains (§4), open $`x`$-axis twisted strips $`\mathbb{R}_t \times \mathbb{R}_x \times S^1_{y,2\pi/k}`$ (§§5, 6), open 1+1D rotor backgrounds (§8), and open 3+1D Minkowski space with quiet vacuum boundary (§9) — using signature $`(-, +, +, +)`$ and the unmodified, potential-free determinantal root action at $`\alpha = 0`$:

```math
\mathcal{L}_0(N, \partial N) = 1 - \sqrt{D}, \qquad D = -\det(g_{\mu\nu}) > 0, \qquad g_{\mu\nu} = \eta_{\mu\nu} + \partial_\mu N \cdot \partial_\nu N.
```

In any local orthonormal frame of $`T_{N(t,x)} S^2`$, writing $`V = \partial_t N`$, spatial derivative matrix $`G = (\partial_1 N, \partial_2 N, \partial_3 N)`$, spatial pullback $`S_{\mathrm{sp}} = I_2 + G G^\top`$, and spacetime pullback $`M = I_2 + G G^\top - V V^\top`$, the matrix determinant lemma gives $`D = \det M > 0`$. Setting $`\Lambda = \sqrt{D}\,M^{-1}`$ ($`\det\Lambda = 1`$), the Euler–Lagrange PDE takes the covariant divergence and minimal-graph forms

```math
D_\mu(\Lambda\,\partial^\mu N) = 0, \qquad g^{\mu\nu}\bigl(N_{\mu\nu} + (N_\mu \cdot N_\nu)N\bigr) = 0, \qquad \Pi = \Lambda V, \qquad h = 1 + e = \frac{\det(I_2 + G G^\top)}{\sqrt{D}}.
```

The exact vacuum-subtracted stress-energy tensor $`T^{\mu\nu}`$ and internal $`SO(3)`$ Noether current $`\mathbf{J}^\mu`$ are

```math
T^{\mu\nu} = \eta^{\mu\nu} - \sqrt{D}\,g^{\mu\nu}, \qquad e = T^{00} = h - 1, \qquad p_i = T^{0i} = -\Pi \cdot \partial_i N, \qquad \mathbf{J}^\mu = -\sqrt{D}\,g^{\mu\nu}\,N \times \partial_\nu N,
```

satisfying $`\partial_\mu T^{\mu\nu} = 0`$ and $`\partial_\mu \mathbf{J}^\mu = 0`$ identically on every smooth solution.

**Normalization and symbol-disambiguation notice across §§2–9:** Because Packages `406–413` span periodic twisted strips (§§2, 3), periodic/open 1+1D moving-frame waves (§§3, 4, 7, 8), open-axis twisted collisions (§§5, 6), and open 3+1D space (§9), every reused symbol is explicitly scoped locally at the opening of each section and disambiguated globally in §10:
- In §§2–8, energies, momenta, and charges are normalized **per unit transverse area**; in §9 (Package 413), all global integrals are finite total 3D volume integrals over $`\mathbb{R}^3`$ above the quiet vacuum.
- In §3 (Package 407), the Floquet spectral index is denoted $`\mathcal{I}_{\mathrm{Fl}}`$, whereas in §7 (Package 411) the conserved moving-frame integral is denoted $`\mathcal{I}_{\mathrm{mf}}`$ (matching primary symbol $`\mathcal{I}`$ in each respective package without collision).
- Similarly, local scalar parameters ($`\lambda, \kappa, d, \delta, B, C, W, J, L, S, Z`$) are declared locally in each section before use.

### 1.2 Sealed Provenance, Curated Archive, and Two-Tier Verification Scope

This monograph is the series' sixth **eight-package** consolidation, uniting eight consecutive sealed preregistered primary packages:

- **Package 406** (`packet_406/`, sealed commit `5dc50c188fb451c3a1434e7fc73eaf186f40ff54`, preregistration `a5ba217470a3d5534e73f4f93b8003497ad97018`, stages `a72b418d9`, `a7619ce8c`, `653d2a870`, scientific parent `61aefd295f861c1279657046c87f25b845787cc6`),
- **Package 407** (`packet_407/`, sealed commit `02af64a200846842b20fc58c7bd359080061b939`, preregistration `ac5aacb037f75dd3eb6fa5e47632c17628745285`, stages `4af3094f0`, `6b2f9b851`, `0c1e82340`, `4b427377f`, scientific parent `5dc50c188fb451c3a1434e7fc73eaf186f40ff54`),
- **Package 408** (`packet_408/`, sealed commit `99f4617b71adabd94902d10418dae22fa841fdfa`, preregistration `72fcae1484f45722496c18680bc12a359e3c4c3e`, stages `396d3a9dc`, `fe1e8b0a6`, `c24b9d1fa`, scientific parent `02af64a200846842b20fc58c7bd359080061b939`),
- **Package 409** (`packet_409/`, sealed commit `99cf232a34a700339a62d3d564951b4ba0fef631`, preregistration `6a1bb22ec4bd7c380222b5a76ebd774867aa2269`, stages `750a97c2a`, `75f3ecc10`, `4d88922f1`, scientific parent `99f4617b71adabd94902d10418dae22fa841fdfa`),
- **Package 410** (`packet_410/`, sealed commit `74eaddbb1473766b0405c165e1b564b63d5dfc43`, preregistration `7d2c65ed86a6be4df2797eb781c26ff3125dea7b`, stages `f5b70b2e6`, `e57759211`, `713131a10`, `d420301b3`, scientific parent `99cf232a34a700339a62d3d564951b4ba0fef631`),
- **Package 411** (`packet_411/`, sealed commit `4ff9f96915a865a921ea159e807c43d37095459a`, preregistration `af79fea09354870f3c4d2549b869f91310b057c7`, stages `62a5a66d0`, `250398cfc`, `c2fc7a047`, `1b702efa3`, scientific parent `74eaddbb1473766b0405c165e1b564b63d5dfc43`),
- **Package 412** (`packet_412/`, sealed commit `f981f5b61756a6cb93573d429631f1048d8bcedc`, preregistration `e6b4c6aacd9f72b1965d1b598dea24b33c21c203`, stages `c3d12ecb1`, `021b0fae3`, `753eab3bd`, scientific parent `4ff9f96915a865a921ea159e807c43d37095459a`),
- **Package 413** (`packet_413/`, sealed commit `e108eb6e93cc5a4aa06d96f4c9248cd244c1c42c`, preregistration `b5fbed3a14af0e33394aaaa72aad3f2bcde108d0`, stages `36eb3c8e6`, `5949b785c`, `6972de25c`, scientific parent `f981f5b61756a6cb93573d429631f1048d8bcedc`).

The accompanying archive `PAPER_CII_PRIMARY_INPUTS.zip` is a deterministic **curated primary-evidence subset** bundling **64 of 162** source `SHA256SUMS` entries (`56` clean verbatim pure-PDE `.md` derivations, open ledgers, exclusion records, and test summaries — including all `8` `packet_406..413/OPEN.md` files — plus all `8` clean verbatim primary numerical certificates `packet_406..413/raw/data.json`), together with all `8` clean verbatim package `SHA256SUMS` manifests and root `manifest.json` (`73` ZIP members total, fixed UTC timestamp `2026-12-17 00:00:00`, `extra_len=0`, zero macOS resource forks, zero staging placeholders). All `98` omitted entries — eight glossary-linked setup files (`406/BALANCE.md`, `407/CYCLE.md`, `408/GRAM.md`, `409/MEETING.md`, `410/DEFICIT.md`, `411/FRAME.md`, `412/CURRENT.md`, `413/WAVE.md`), two glossary notes (`412/VOCABULARY.md`, `413/VOCABULARY.md`), workflow-linked plans/freeze/readmes/reproduction/tables notes, `INPUTS.sha256`, `source table`, and `science/*` scripts — are itemized by exact SHA-256 and concise neutral reason in `manifest.json`. None of the bundled JSON files contains auxiliary comparison arrays or staging placeholders, and all pure-PDE setups and proofs from the omitted setup files are derived cleanly in Sections 2–9.

**Honest scope of independent recomputation vs. primary-archive audit (`verify_paper_cii.py`):**

- **Recomputed independently from scratch in pure Python stdlib:**
  - *Package 406:* **100%** of elliptic half-periods $`\ell`$ (via 50-digit `decimal.Decimal` AGM), `t0`, exact Jacobi amplitude `base(x)` + DFT spatial derivatives + Brent `offset` and `startMargin` across all `12` `rejected` rows (`n = 64, 128`) and all `12` coarse `n = 64` accepted `rows` (`k = 1, 2`, `flat = 0, 1`, `lam = 0.04, 0.02, 0.01`), plus exact analytical initial force, boundary speeds, and force-derivative checks across all `36` `rows` (`72` trajectories).
  - *Package 407:* **100%** of `L = A(T)` (64-node Gauss–Legendre), **100%** of all `102` `rows` (`n = 128, 256`, `j = 0, 1, 2`, `i = 0..16`: exact field evaluation, `D`, `norm`, `long`, `E, P, Q`, Simpson half-cell impulses, Brent centre root `xg, vg`, `transverse`, and 5-point finite-difference `EL` / `pressure balance` residuals at `h = 0.01, 0.005`), **100%** of `modes` (`j = 0, 1, 2, 5` via pure-stdlib Dormand–Prince RK5(4) and closed-form monodromy), and **100%** of `twist` (`k = 0.1, 0.3, 0.4`).
  - *Package 408:* **100%** of all `6` `rows` (`lam = 0, 0.01, 0.02`, `n = 256, 512`: `A, C` arc profiles, `ACACCACA` assembly, exact `4×4` Lorentzian stress-tensor inversion `G = sqrt(-det C) C^{-1} - eta`, Simpson vector charge `Q`, exact `chi` integral, RK4 Cartesian parallel transport, `M^6`, `Mr^3 M^3`, `Mr M^5`, and `gap`).
  - *Package 409:* **100%** of all `12` `rows` (`N = 256, 512`, `eps = 0.08, 0.04`, `short/zero/long`: bump integrals `I, J, W0`, Brent roots `c` and `W_root`, pure-stdlib radix-2 FFT `primitive`, past-cone `grad`, `pressure`, `impulse`, `moment`, `direct`, `shift`, `shape`, `coordErr`, `velErr`, `mid`, and `asymErr`).
  - *Package 410:* **100%** of all `8` `n = 128` `rows` (`eps = 0.06, 0.03`, `direct/reverse/mirror/single`: 128-node Gauss–Legendre weights and Legendre antiderivative matrix, 2D Newton solve for `(q, l)`, exact `E, mean, moment, L, L1, B, C, free, shape, shift, gap, tension, cut, acc`, direct double-integral `source` for `Z` and `Zerr`, and both `T_1, T_2` `cone`, `pred`, `delayErr`, `originErr` checks).
  - *Package 411:* **100%** of all `5` `modesdata` rows (`(0.8, 1), (1, 1), (1.2, 1), (1, 3), (1, 2)`: AGM `ellipk`, Dormand–Prince RK5(4) with dense output, 5-point `pressure` curvature at `h = 0.01, 0.005`, and full `measure()` with `SO(3)`-to-quaternion lift signs across all `9` samples), **100%** of `clocks` (`N = 64, 128`, `target = 3, 4`: Brent root for `eta`, AGM `ellipk`, and RK5(4) endpoint verification), and exact $`\tau = 0`$ initial `measure()` checks on `mod` (`N = 48, 96`).
  - *Package 412:* **100%** of all `24` `n = 2048` `grid` checks and all `48` `edge` checks (`n = 64, 128`, including `omit_speed` and `omit_correction`) across $`k \in \{0.6, \sqrt{3}/2, 1, 1.4\}`$ and $`T \in \{0, 0.4, 1.1, 2.4, 6, 12\}`$, plus **100%** of both `trains` records (`n = 64, 128`).
  - *Package 413:* **100%** of all `12` `jets` (exact `4×4` Lorentzian metric inversion and all `7`/`8` residual identities), **100%** of all `3` `turns` (`u = -0.6, 0, 0.6`, both steps `0.002, 0.001`), **100%** of `one_norm` (`n = 128, 256`), **100%** of `rows` `C` (`n = 64, 128`) and `residual`, and **100%** of all `18` `n = 2880` RK4 `track` trajectories.
- **Audited directly against archived `raw/data.json`:** the `72` DOP853 time-evolved PDE trajectories of Package 406 (`n = 64, 128, 256`); the fine `n = 192` `rows` of Package 410; the `tau > 0` DOP853 spectral trajectories of `mod` (`N = 48, 96`) in Package 411; the fine `n = 4096` trapezoid `grid` checks of Package 412; and the fine `n = 5760` RK4 `track` trajectories of Package 413.

> [Line omitted in this extract.]

---

<a id="p406"></a>
## 2. Package 406: Internal-Motion Force Reversal, Zero-Latitude Cancellation, and Simultaneous Geometric-Versus-Energy-Centre Turning

### 2.1 Tier I — Exact Continuum Theorems (Package 406 `RELEASE.md`, `TURN.md`, `BOTH.md`, `ZERO.md`, `REJECTED.md`)

On the prescribed periodic strip $`S^1_{x,2\ell} \times S^1_{y,2\pi/k}`$ ($`k > 0`$, homogeneous in $`z`$, integrals per unit transverse area), consider the invariant class

```math
N(t, x, y) = R_3(ky)\,n(t, x), \qquad n = (R\sin\theta,\, v,\, R\cos\theta), \qquad R = \sqrt{1 - v^2}, \qquad m = n_3 = R\cos\theta.
```

Eliminating the $`y`$-row of the spacetime determinant with $`K = e_3 \times n`$ and $`F^2 = 1 + k^2\lvert K\rvert^2 = 1 + k^2(1 - m^2)`$ induces the tangent-plane metric $`B(U, V) = U\cdot V - k^2(K\cdot U)(K\cdot V)/F^2`$. Setting $`u = n_x`$, $`w = n_t`$, $`A = 1 + B(u, u)`$, $`J = B(u, w)`$, and $`L = 1 - B(w, w)`$, the action root is $`\sqrt{D} = F\sqrt{A L + J^2}`$, and the exact longitudinal densities $`h = 1 + H`$ (with $`H`$ the energy above vacuum), $`P`$ ($`x`$-momentum and energy flux), and $`S`$ (longitudinal stress in the convention of Paper CI §9) satisfy

```math
h = \frac{F A}{\sqrt{A L + J^2}}, \qquad P = \frac{-F J}{\sqrt{A L + J^2}}, \qquad S = 1 - \frac{F L}{\sqrt{A L + J^2}} = 1 + \frac{P^2 - F^2}{h}, \qquad h_t = -P_x, \quad P_t = -S_x.
```

Imposing the invariant reflection symmetry $`(x, y) \mapsto (-x, -y)`$ with $`n_1 \mapsto -n_1`$ ($`\theta`$ odd with $`2\pi`$ advance, $`v`$ even) enforces $`P(t, 0) = P(t, \ell) = 0`$ on every smooth time slice, conserving each half-cell energy $`E = \int_0^\ell H\,dx`$ separately while permitting momentum exchange through

```math
X_H = \frac{1}{E}\int_0^\ell x H\,dx, \qquad E\ddot X_H = \mathcal{F} = S(0) - S(\ell), \qquad S(j\ell) = 1 - \frac{1 + k^2 v(j\ell)^2}{h(j\ell)} \quad (j = 0, 1).
```

Take the static meridional half-cell profile $`\Theta(x)`$ of Paper CI §9 ($`\Theta(0) = 0`$, $`\Theta(x + \ell) = \Theta(x) + \pi`$, $`U = \Theta' = \sqrt{d + k^2\sin^2\Theta}/C > 0`$, $`d = 1 - C^2`$, $`0 < C < 1`$), an odd-at-ends / even-at-midpoint ($`x_* = \ell/2`$) displacement function $`f`$ positive on $`(0, \ell)`$ with $`f(x + \ell) = -f(x)`$, $`f'(0) > 0`$, $`f(x_*) = 1`$, $`f''(x_*) < 0`$, and the paired release family ($`\epsilon > 0`$, $`b, c > 0`$, $`\eta = \epsilon^2 r`$, $`0 \le \lambda \le 1`$, $`\sigma = \pm 1`$):

```math
v = \epsilon b, \qquad \theta = \Theta(x - \eta f(x)), \qquad h_\eta^2 = Z_0 + \epsilon^2 c^2 + \lambda(Z_\eta - Z_0) + q, \qquad n_t = \sigma e\,\frac{\sqrt{h_\eta^2 - Z_\eta}}{h_\eta},
```

where $`Z_\eta = 1 + k^2(1 - R^2\cos^2\theta) + R^2(1 + k^2\sin^2\theta)\theta_x^2`$ is the static $`h^2`$ on that map, $`e`$ is the smooth $`B`$-unit tangent vector orthogonal to $`n_x`$ with $`dv(e) > 0`$, and $`q = O(\eta^2)`$ (even in $`\eta`$) equalizes $`\int_0^\ell h_\eta\,dx`$.

**Theorem 2.1 (Single-Polarization Protection, Direction-Sensitive Stress Rate, and Zero-Latitude Cancellation).**
1. *(Exact symmetry obstruction for a single growing mode.)* If initial data satisfy the half-period shift-flip $`n(x + \ell) = R_2(\pi)n(x)`$ (preserved by the full PDE with $`y \mapsto -y`$), then $`h, P, S`$ are $`\ell`$-periodic and $`m`$ changes sign across $`\ell`$; consequently $`\mathcal{F}(t) \equiv 0`$ identically and two continuing simple zeros of $`m`$ keep exact separation $`\ell`$ at all orders even at finite exit from the meridian.
2. *(Paired release budgets and first direction-sensitive derivative.)* For any $`\sigma = \pm 1`$ in the paired release family above, both launches share the identical initial map $`N`$, pointwise densities $`(h, P, S)`$ (with $`P(0, x) \equiv 0`$), equal half-cell energy $`E`$, and zero global $`(P_x, P_y, \mathbf{Q})`$ (local transverse currents and conjugate momenta reverse with $`\sigma`$). Differentiating $`\mathcal{F}`$ at $`t = 0`$ yields
   ```math
   \dot{\mathcal{F}}(0) = -2k^2\left[\frac{v v_t}{h}\right]_{0-\ell},
   ```
   and with $`D_* = R^2 U(0)^2 f'(0) > 0`$, $`B_* = 1 + k^2\epsilon^2 b^2 + R^2 U(0)^2 + \epsilon^2 c^2`$, $`\mathcal{K}_\sigma(t) = \partial_\eta \mathcal{F}(t)\rvert_{\eta = 0}`$,
   ```math
   \mathcal{K}_\sigma(0) = -2(1 + k^2\epsilon^2 b^2)\lambda D_* B_*^{-3/2}, \qquad \dot{\mathcal{K}}_\sigma(0) = -4\sigma k^2 b R D_*\left[\frac{1 - \lambda}{c B_*} + \frac{2\lambda\epsilon^2 c}{B_*^2}\right].
   ```
3. *(Exact zero-latitude cancellation.)* If $`v(0, x) \equiv 0`$ with $`P(0, x) = 0`$ and all initial velocity directed along $`v`$, then on the polar cuts $`x = 0, \ell`$ both $`S_t = 0`$ and the $`\theta_x^2`$ contribution to $`S_{tt}`$ cancels identically:
   ```math
   S_{tt} = -2k^2\frac{1 - h^{-2}}{h} + \frac{h_{xx}}{h^4}.
   ```
   Hence at $`b = 0, \lambda = 0`$ (where $`h(0, x)`$ is $`\ell`$-periodic), all odd orders vanish by time-reversal plus $`v \mapsto -v`$ symmetry and $`\mathcal{F}(t) = O(t^4)`$.

**Theorem 2.2 (Short-Time Energy-Centre Reversal and Simultaneous Geometric-Centre Reversal).**
1. *(Energy-centre and impulse reversal at fixed $`f`$.)* Define $`A_{\mathrm{tr}} = 2 U(0)^2 f'(0) C^3`$, $`B_{\mathrm{tr}} = 4 k^2 b U(0)^2 f'(0) C^2/c`$, and $`T_* = A_{\mathrm{tr}}/B_{\mathrm{tr}} = C c/(2k^2 b) > 0`$. On a short common smoothness window $`t = \lambda T`$ (fixed $`T > 0`$, small $`\lambda > 0`$, then sufficiently small $`\epsilon, \lvert r\rvert`$),
   ```math
   \frac{\mathcal{F}_\sigma(\lambda T)}{\eta\lambda} = -A_{\mathrm{tr}} - \sigma B_{\mathrm{tr}} T + O(\lambda + \epsilon^2 + r^2), \qquad \frac{\int_0^\ell P(\lambda T, x)\,dx}{\eta\lambda^2} = -A_{\mathrm{tr}} T - \tfrac{1}{2}\sigma B_{\mathrm{tr}} T^2 + O(\lambda + \epsilon^2 + r^2).
   ```
   For $`\eta > 0`$, only the meridian-bound launch ($`\sigma = -1`$) reverses $`\mathcal{F}`$ through a simple root at $`t_{\mathrm{turn}} = \lambda(T_* + O(\lambda + \epsilon^2 + r^2))`$ and reverses half-cell impulse by $`T = 3T_*`$ while $`(X_H - x_*)/(\eta\lambda) > 0`$ remains shortened, whereas the geometric zero $`X_g`$ of $`m`$ (obeying $`h m_{tt} + 2 P m_{tx} + (S - 1)m_{xx} = 0`$ on $`m = 0`$) retains restoring acceleration $`\ddot X_g(\lambda T)/\eta = C^2 f''(x_*)/(1 + k^2) + O(\epsilon^2 + r^2 + \lambda) < 0`$.
2. *(Simultaneous reversal for flat-centre displacement $`f_\lambda`$.)* Replacing $`f`$ by $`f_\lambda = \sin\Theta\,[1 + (1 - \lambda)\cos^2\Theta/2]`$ ($`f_\lambda''(x_*) = -\lambda U_*^2`$, $`U_* = \Theta'(x_*)`$, $`J_* = 1 + k^2`$) scales the initial restoring geometric acceleration to $`O(\eta\lambda)`$. Differentiating $`m(t, X_g(t)) = 0`$ three times at $`t = 0`$ gives $`X_g''' = -2 l\ddot X_g - 2 J_* l_x/h^2 + 2 P_t l/h`$ ($`l = -v v_t/[R^2(1 + k^2\sin^2\theta)]`$), yielding for $`\lvert\eta\rvert \le \lambda`$ (or after linearizing in $`\eta`$)
   ```math
   \frac{\ddot X_g(\lambda T)}{\eta\lambda} = -\frac{C^2 U_*^2}{J_*} - \sigma\,\frac{4 k^2 b C U_*^2}{c\,J_*^{3/2}}\,T + O(\lambda + \epsilon^2 + r^2).
   ```
   Thus at $`\sigma = -1`$ **both** energy-centre and geometric-centre accelerations and velocities reverse sign on the same short window, with leading turning-time ratio
   ```math
   \frac{T_g}{T_*} = \frac{\sqrt{1 + k^2}}{2}, \qquad T_g = \frac{C c\sqrt{1 + k^2}}{4 k^2 b},
   ```
   which crosses `1` at $`k = \sqrt{3}`$ ($`T_g < T_*`$ for $`k < \sqrt{3}`$, $`T_g > T_*`$ for $`k > \sqrt{3}`$).

*Proof sketch:* Direct Schur-complement algebra yields $`S = 1 + (P^2 - F^2)/h`$, $`\dot{\mathcal{F}}(0)`$, and the polar-cut identity $`S_{tt}`$. Regularity in $`(\epsilon, r, \lambda)`$ around the smooth static solution ($`D > 0`$) follows from local hyperbolicity and even/odd symmetries under $`v \mapsto -v`$ and midpoint reflection, giving the asymptotic expansions for $`\mathcal{F}_\sigma`$ and $`\ddot X_g`$. The full proof is bundled verbatim in `packet_406/RELEASE.md`, `TURN.md`, `BOTH.md`, and `ZERO.md`. $`\square`$

### 2.2 Tier II — Verified Numerical Certificates (Package 406 `packet_406/raw/data.json`, Tables 1–3)

All `36` accepted runs ($`\epsilon = 0.05`$, $`b = c = 1`$, $`r = 0.025`$ at $`k = 1, d = 1/4`$ and $`r = 0.002`$ at $`k = 2, d = 1/2`$, `shape 0` $`= \sin\Theta`$, `shape 1` $`= f_\lambda`$) and all `12` pre-root rejected starts ($`k = 2, r = 0.025`$) are bound below; a value `-1` in Table 1 denotes no sign reversal within $`[0, 3t_0]`$.

**Table 1 (Package 406 — Reversal Times $`t_{\mathrm{force}}/t_0`$ and $`t_{\mathrm{level}}/t_0`$ at $`\sigma = -1`$ and Balance Error Across $`k, \mathrm{shape}, \lambda, n`$ (`rows`)).**
*Source: `packet_406/raw/data.json` (`rows`). Audited ceilings: `time` `0`, `pair energy` `0`, `pair start FAILED coarse` $`\le 3.776 \times 10^{-5}`$, `pair start fine` $`\le 3.805 \times 10^{-8}`$, `energy` $`\le 8.882 \times 10^{-16}`$, `cell` $`\le 1.777 \times 10^{-15}`$, `charge` $`\le 2.089 \times 10^{-14}`$, `flux` $`\le 6.664 \times 10^{-14}`$, `total` $`\le 1.216 \times 10^{-17}`$, `velocityError` $`\le 1.409 \times 10^{-11}`$, `rootError` $`\le 4.886 \times 10^{-12}`$, `balance coarse` $`\le 2.634 \times 10^{-2}`$, `balance fine` $`\le 1.232 \times 10^{-6}`$, `initial force` $`\le 5.796 \times 10^{-7}`$, `force derivative coarse` $`\le 3.104 \times 10^{-3}`$, `force derivative fine` $`\le 7.968 \times 10^{-6}`$, `energy turn` $`\le 5.052 \times 10^{-2}`$, `geometric turn` $`\le 2.807 \times 10^{-2}`$, `turn grid` $`\le 1.145 \times 10^{-5}`$, `sample grid` $`\le 5.661 \times 10^{-6}`$. Across all accepted nodes, $`D > 1.33`$, $`\theta_x > 0.577`$, and minimum initial margin $`> 0.001480`$; at $`\lambda = 0.01`$, `shape 1`, `n = 256`, $`t_{\mathrm{level}}/t_0`$ matches $`\sqrt{2}/2 \approx 0.707107`$ at $`k = 1`$ (`0.712857`) and $`\sqrt{5}/2 \approx 1.118034`$ at $`k = 2`$ (`1.123685`). Coarse `64`-node failures at $`k = 2`$ are preserved transparently and resolved on `128, 256` nodes.*

| $`k`$ | Shape | $`\lambda`$ | Nodes $`n`$ | $`t_{\mathrm{force}}/t_0`$ | $`t_{\mathrm{level}}/t_0`$ | Balance Error |
|---:|---:|---:|---:|---:|---:|---:|
| `1` | `0` | `0.04` | `64` | `1.043306624` | `-1` | `1.031561825e-06` |
| `1` | `0` | `0.04` | `128` | `1.0433076` | `-1` | `4.046859296e-09` |
| `1` | `0` | `0.04` | `256` | `1.043307603` | `-1` | `2.887065807e-09` |
| `1` | `0` | `0.02` | `64` | `1.02239325` | `-1` | `2.336646726e-06` |
| `1` | `0` | `0.02` | `128` | `1.022393695` | `-1` | `7.118142932e-09` |
| `1` | `0` | `0.02` | `256` | `1.022393732` | `-1` | `6.611975778e-09` |
| `1` | `0` | `0.01` | `64` | `1.012200659` | `-1` | `4.966270822e-06` |
| `1` | `0` | `0.01` | `128` | `1.012200882` | `-1` | `1.573280123e-08` |
| `1` | `0` | `0.01` | `256` | `1.012200974` | `-1` | `1.736503551e-08` |
| `1` | `1` | `0.04` | `64` | `1.043265919` | `0.7294765619` | `4.098443559e-07` |
| `1` | `1` | `0.04` | `128` | `1.043266743` | `0.7294678756` | `2.576084013e-09` |
| `1` | `1` | `0.04` | `256` | `1.043266747` | `0.7294680817` | `2.898365184e-09` |
| `1` | `1` | `0.02` | `64` | `1.02237305` | `0.7182490923` | `8.99864146e-07` |
| `1` | `1` | `0.02` | `128` | `1.022373216` | `0.7182474447` | `7.039807969e-09` |
| `1` | `1` | `0.02` | `256` | `1.02237324` | `0.7182477759` | `1.057059435e-08` |
| `1` | `1` | `0.01` | `64` | `1.012185186` | `0.7128456617` | `1.86743539e-06` |
| `1` | `1` | `0.01` | `128` | `1.012185069` | `0.7128568549` | `1.823215507e-08` |
| `1` | `1` | `0.01` | `256` | `1.012185128` | `0.7128567475` | `1.366498725e-08` |
| `2` | `0` | `0.04` | `64` | `1.050222168` | `-1` | `0.00556830409` |
| `2` | `0` | `0.04` | `128` | `1.050519016` | `-1` | `1.764708544e-07` |
| `2` | `0` | `0.04` | `256` | `1.05051933` | `-1` | `1.230665718e-07` |
| `2` | `0` | `0.02` | `64` | `1.028867744` | `-1` | `0.01251580219` |
| `2` | `0` | `0.02` | `128` | `1.029225179` | `-1` | `4.791303634e-07` |
| `2` | `0` | `0.02` | `256` | `1.02922582` | `-1` | `1.764215424e-07` |
| `2` | `0` | `0.01` | `64` | `1.018496136` | `-1` | `0.0263385433` |
| `2` | `0` | `0.01` | `128` | `1.018885646` | `-1` | `1.231974164e-06` |
| `2` | `0` | `0.01` | `256` | `1.018886803` | `-1` | `6.118193657e-07` |
| `2` | `1` | `0.04` | `64` | `1.050496359` | `1.134421899` | `0.0003449969506` |
| `2` | `1` | `0.04` | `128` | `1.050514436` | `1.141205808` | `2.891365388e-07` |
| `2` | `1` | `0.04` | `256` | `1.05051464` | `1.141204468` | `2.264201585e-07` |
| `2` | `1` | `0.02` | `64` | `1.029210202` | `1.113577627` | `0.000921619807` |
| `2` | `1` | `0.02` | `128` | `1.029222309` | `1.129351887` | `3.445184634e-07` |
| `2` | `1` | `0.02` | `256` | `1.029222729` | `1.129340445` | `3.109652965e-07` |
| `2` | `1` | `0.01` | `64` | `1.018874607` | `1.089966447` | `0.002096670702` |
| `2` | `1` | `0.01` | `128` | `1.018883182` | `1.123687488` | `8.170864487e-07` |
| `2` | `1` | `0.01` | `256` | `1.018884043` | `1.123684872` | `1.201396632e-06` |

**Table 2 (Package 406 — Normalized Late-Time Observables at $`t = 3t_0, \lambda = 0.01, n = 256`$ Comparing $`\sigma = \pm 1`$ (`rows`)).**
*Source: `packet_406/raw/data.json` (`rows`, `n = 256, lam = 0.01`). Every $`\sigma = +1`$ run keeps strictly negative (restoring) force, impulse, $`V_g`$, and $`A_g`$ through $`3t_0`$, whereas $`\sigma = -1`$ reverses force and impulse for both shapes and reverses $`V_g, A_g`$ for `shape 1` while both $`X_H`$ and $`X_g`$ remain displaced.*

| $`k`$ | Shape | $`\sigma`$ | Force | Impulse | $`X_H`$ | $`X_g`$ | $`V_g`$ | $`A_g`$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `1` | `0` | `-1` | `0.4889106988` | `0.3599141673` | `0.8663782591` | `0.9999484048` | `-1.813051572` | `-0.5830288851` |
| `1` | `0` | `1` | `-0.9864622344` | `-1.852789308` | `0.8663591256` | `0.9999460037` | `-1.941104873` | `-0.6683902406` |
| `1` | `1` | `-1` | `0.7309217889` | `0.5380874526` | `0.986043312` | `1.00000021` | `0.02047208419` | `0.01977348364` |
| `1` | `1` | `1` | `-1.474730173` | `-2.769904551` | `0.9860147073` | `0.9999987232` | `-0.05881001579` | `-0.033083943` |
| `2` | `0` | `-1` | `1.375016263` | `1.001759913` | `0.8203092269` | `0.9999968727` | `-2.649799286` | `-0.8645474809` |
| `2` | `0` | `1` | `-2.789005671` | `-5.244082323` | `0.820308073` | `0.999996785` | `-2.762101257` | `-0.9394152788` |
| `2` | `1` | `-1` | `2.055653321` | `1.49763853` | `0.9292061087` | `0.9999999965` | `0.009049156922` | `0.01504297024` |
| `2` | `1` | `1` | `-4.169559451` | `-7.839906087` | `0.9292043839` | `0.9999999401` | `-0.06322742442` | `-0.03314162941` |

**Table 3 (Package 406 — Preserved Pre-Root Rejected Starts at $`k = 2, r = 0.025`$ (`rejected`)).**
*Source: `packet_406/raw/data.json` (`rejected`). All `12` preregistered starts at $`k = 2, r = 0.025`$ violate $`h_\eta^2 - Z_\eta > 0`$ (`-0.0102487` to `-0.00760484`) prior to square-root evaluation and are preserved verbatim; accepted $`k = 2`$ runs reduce only $`r`$ to `0.002` uniformly across both signs and shapes.*

| Shape | $`\lambda`$ | Nodes $`n`$ | Min Margin $`h^2 - Z`$ |
|---:|---:|---:|---:|
| `0` | `0.04` | `64` | `-0.009862390523` |
| `0` | `0.04` | `128` | `-0.009862390522` |
| `0` | `0.02` | `64` | `-0.0101199362` |
| `0` | `0.02` | `128` | `-0.0101199362` |
| `0` | `0.01` | `64` | `-0.01024870898` |
| `0` | `0.01` | `128` | `-0.01024870898` |
| `1` | `0.04` | `64` | `-0.007604842257` |
| `1` | `0.04` | `128` | `-0.007790991799` |
| `1` | `0.02` | `64` | `-0.007793690893` |
| `1` | `0.02` | `128` | `-0.007969460817` |
| `1` | `0.01` | `64` | `-0.00788778353` |
| `1` | `0.01` | `128` | `-0.00805814542` |

### 2.3 Tier III — Exclusions & Scope Boundaries (Package 406 `REJECTED.md`)

- **No static-price sign reversal:** The reversal relies on the prepared internal velocity direction ($`\sigma = -1`$) and small softening $`\lambda`$; it does not alter the static meridional convexity proved in Paper CI §9.
- **Not pointwise tensor identity beyond $`(h, P, S)`$:** The paired launches share $`N, h, P, S`$ pointwise and global $`E, P_x = P_y = \mathbf{Q} = 0`$, but differ in conjugate momentum and local transverse currents (time-reversal pair).
- **Short-time local validity only:** No long-time binding, stability, or permanent collapse follows from the short-window reversal; the four open problems are tracked as `OPEN-406.1`–`OPEN-406.4` in Table 27.

---

<a id="p407"></a>
## 3. Package 407: Full-Cycle Meridional Return, Floquet Spectral Index $`2\pi`$, Hidden Nonlinear Escape, and Twisted-Strip Persistence

### 3.1 Tier I — Exact Continuum Theorems (Package 407 `REPEAT.md`, `INDEX.md`, `ESCAPE.md`, `TWIST.md`, `BRIDGE.md`, `REJECTED.md`)

On the $`k = 0`$ periodic strip $`S^1_{x,L}`$ (homogeneous in $`y, z`$, integrals per unit transverse area), introduce the energy coordinate $`d\sigma = h\,dx - P\,dt`$ of period $`\Sigma = L + E`$. For any $`0 < m = 2\pi/\Sigma < 1`$, $`0 < \delta < 1`$ with $`m(1 + \delta) < 1`$, define

```math
b(s) = m(1 + \delta\cos ms), \qquad a(s) = \sqrt{1 - b(s)^2}, \qquad A(s) = \int_0^s a, \qquad B(s) = ms + \delta\sin ms, \qquad L = A(\Sigma),
```

and $`x = (A_+ + A_-)/2`$, $`X = (B_+ + B_-)/2`$, $`\tau = (B_+ - B_-)/2`$ (subscripts $`\pm`$ denoting $`\sigma \pm t`$). Any map $`n(\tau, X) \in S^2`$ obeying $`n_{\tau\tau} - n_{XX} \parallel n`$, $`\lvert n_\tau\rvert^2 + \lvert n_X\rvert^2 = 1`$, $`n_\tau \cdot n_X = 0`$, $`n(\tau, X + 2\pi) = n(\tau, X)`$ produces an exact smooth solution $`N(t, x(t, \sigma)) = n(\tau, X)`$ of the pure-root PDE with

```math
h = \frac{1}{x_\sigma}, \qquad P = \frac{x_t}{x_\sigma}, \qquad S = 1 + \frac{P^2 - 1}{h}, \qquad \Pi\,dx = N_t\rvert_\sigma\,d\sigma, \qquad \sqrt{D} = \frac{1 + \lvert N_x\rvert^2}{h} \ge \min a > 0.
```

**Theorem 3.1 (Neutral Meridional Return, Exact Floquet Index $`2\pi`$, and Hidden Nonlinear Escape at $`k = 0`$ ).**
1. *(Exact periodic return and neutrality inside the meridional class.)* For every smooth $`k = 0`$ meridional motion ($`N = (\sin\theta, 0, \cos\theta)`$) with $`x_\sigma \pm x_t > 0`$, both $`x`$ and $`\theta`$ satisfy the free 1+1D wave equation in $`(t, \sigma)`$, so after one period $`\Sigma = L + E`$ the map returns identically up to global shifts $`\Delta x = P_{\mathrm{tot}}`$ and $`\Delta\theta = Q_2`$. At $`P_{\mathrm{tot}} = Q_2 = 0`$ and fixed $`E`$, the return map is the **exact identity** on this open meridional family: small budget-preserving spacing errors repeat forever without correction. For the cosine cycle $`n_0 = (\sin X, 0, \cos X)`$, both equatorial centres $`N_3 = 0`$ and half-cell energy centres return. The first half-cell energy centre satisfies $`E_I \ddot x_H = S(0) - S(L/2) = a(\Sigma/2 + t) - a(t)`$ ($`E_I = (\Sigma - L)/2`$) with zero boundary energy flux and exact return after $`\Sigma`$.
2. *(Phase- and orientation-independent Floquet spectral index.)* Releasing the normal component $`v`$ around $`n_0`$ leaves the first variation of $`(h, P, S)`$ identically zero and reduces the linearized normal PDE to
   ```math
   v_{\tau\tau} - v_{XX} - v = 0, \qquad \mathcal{I}_{\mathrm{Fl}} = \log\max\bigl\{r(M_t),\, r(M_t^{-1})\bigr\} = 2\pi,
   ```
   where $`M_t = U(t + \Sigma, t)`$ is the full-cycle monodromy in $`H^1 \times L^2`$. Harmonics $`\lvert j\rvert \ge 2`$ are neutrally oscillatory, $`j = \pm 1`$ carries a linear Jordan shear (`2π`), and $`j = 0`$ gives $`e^{\pm\tau}`$ with spectral radius $`r(M_t) = r(M_t^{-1}) = e^{2\pi}`$ (amplitude factor $`\cosh(2\pi)`$ from rest).
3. *(Nonlinear hidden escape with identical longitudinal histories.)* For every integer $`j \ge 1`$, the exact non-meridional solution
   ```math
   n_*(\tau, X) = (q\sin X,\, p,\, q\cos X), \qquad q = -\tanh(\tau - 2\pi j), \qquad p = \mathrm{sech}(\tau - 2\pi j),
   ```
   starts within $`O(e^{-2\pi j})`$ of $`n_0`$ in every $`C^k`$ norm, preserves the **entire** spacetime history of $`(h, P, S)`$, total $`E = \Sigma - L`$, $`P_{\mathrm{tot}} = 0`$, $`\mathbf{Q} = 0`$, and both geometric-centre paths across all $`j - 1`$ prior cycles, yet collapses simultaneously to the uniform colour $`N \equiv (0, 1, 0)`$ ($`N_x \equiv 0`$) at $`t = j\Sigma`$ with smooth velocity $`\lvert N_t\rvert = b(\sigma)`$, $`D = a(\sigma)^2 > 0`$, and transverse stress jump $`\Delta T^{yy} = 1/a_{\min} - a_{\min}`$, before passing to the $`\pi`$-rotated meridian. This refutes orbital stability of the periodic meridian even modulo global rotations, shifts, and cycle phase.

**Theorem 3.2 (Twisted-Strip Obstruction, Finite-Interval Normal Growth, and Exact Initial-Budget Matching at $`k > 0`$ ).**
1. *(Exact longitudinal disclosure at $`k > 0`$.)* In the invariant class $`N = R_3(ky)n(t, x)`$, the identity $`1 - n_3^2 = [h(1 - S) + P^2 - 1]/k^2`$ ties $`n_3^2`$ directly to longitudinal stress, blocking exact hiding of distinct $`n_3^2`$ paths.
2. *(Normal instability of moving meridians near static equilibrium.)* Let $`\theta(t, x), v = 0`$ be any smooth meridional solution remaining within $`C^3`$-distance $`\epsilon`$ of the static profile $`\Theta`$ of Paper CI §9 on an arbitrary interval of length $`s`$, and choose $`\gamma_0 > 0`$ with $`\max(0, -\lambda_2) < \gamma_0^2 < \gamma^2 < \Gamma^2`$ and $`\gamma > \Omega`$. For sufficiently small $`\epsilon`$, an invariant energy cone $`Z + \lvert y_-\rvert \le \lvert y_+\rvert`$ proves a normal perturbation growing in energy norm by at least $`c_* e^{\gamma s}`$ ($`c_* > 0`$ independent of $`s`$). If the meridional orbit is periodic with period $`T`$ sufficiently close to $`2\pi/\Omega`$, its Floquet index strictly exceeds $`2\pi`$.
3. *(Exact pointwise $`h, P`$ matching on a twisted strip.)* At $`t = 0`$ with $`u = \theta_x = b/a > 0`$, $`F^2 = 1 + k^2\sin^2\theta`$, and constant $`\sin\zeta = p = \mathrm{sech}(2\pi j)`$, setting
   ```math
   \pi_\zeta = \pm p\sqrt{u^2 - \frac{k^2\cos^2\theta}{F^2}} \qquad (0 < k < \min u)
   ```
   matches pointwise initial $`(h, P)`$ and zero global $`(P_x, P_y, \mathbf{Q})`$ identically to the $`v = 0`$ meridian, and for any fixed $`j`$ and sufficiently small $`k > 0`$ remains $`O_j(k^2)`$-close in $`C^1`$ to the $`k = 0`$ collapse trajectory over $`[0, j\Sigma]`$.

*Proof sketch:* Conformal pullback yields $`n_{\tau\tau} - n_{XX} = (q^2 - p^2)n`$ directly for $`n_*`$ and $`v_{\tau\tau} - v_{XX} - v = 0`$ for normal variations. At $`k > 0`$, dividing the variable-coefficient normal PDE by $`a_1`$ isolates the leading positive eigenfunction $`\phi`$ of $`L_0`$ and yields the invariant cone without operator-norm comparison of distinct wave speeds; local hyperbolic continuation in $`k^2`$ proves the $`O_j(k^2)`$ finite-time shadow. Full proofs are bundled in `packet_407/REPEAT.md`, `INDEX.md`, `ESCAPE.md`, `TWIST.md`, and `BRIDGE.md`. $`\square`$

### 3.2 Tier II — Verified Numerical Certificates (Package 407 `packet_407/raw/data.json`, Tables 4–7)

Parameters: $`m = 0.55`$, $`\delta = 0.4`$, $`\Sigma = 2\pi/m \approx 11.42397329`$, $`L = A(\Sigma) \approx 9.292685507`$, total energy $`E = \Sigma - L \approx 2.131287779`$, $`a_{\min} = \sqrt{1 - 0.77^2} = \sqrt{0.4071}`$.

**Table 4 (Package 407 — First-Half-Cell Exact Periodic Return Trajectory ($`j = 0, n = 256`$) Over One Full Cycle $`t/\Sigma \in [0, 1]`$ (`rows`)).**
*Source: `packet_407/raw/data.json` (`rows`, `n = 256, j = 0, i = 0..8`). Audited ceilings: `period` `0`, `norm` $`\le 4.441 \times 10^{-16}`$, `long` $`\le 7.772 \times 10^{-16}`$, `energy` $`\le 1.777 \times 10^{-15}`$, `P` $`\le 1.586 \times 10^{-16}`$, `Q` $`\le 1.041 \times 10^{-16}`$, `pressure` $`\le 3.331 \times 10^{-16}`$, `opposite` $`\le 2.221 \times 10^{-16}`$, `stop` $`\le 6.134 \times 10^{-16}`$, `roots` $`\le 1.593 \times 10^{-15}`$, `centres` `0`, `return` $`\le 3.553 \times 10^{-15}`$, `velocity` $`\le 3.163 \times 10^{-16}`$, `equilibrium` $`\le 3.109 \times 10^{-15}`$. Both centre position and velocity return to $`1.503860093`$ and $`0`$ at $`t = \Sigma`$ with midpoint equilibrium $`L/4 \approx 2.323171377`$ at $`t/\Sigma = 0.25, 0.75`$.*

| $`t/\Sigma`$ | Centre $`x_g`$ | Velocity $`v_g`$ | Half-Cell Impulse | Force $`\mathcal{F}`$ |
|---:|---:|---:|---:|---:|
| `0` | `1.503860093` | `0` | `0` | `0.3059370464` |
| `0.125` | `1.732774281` | `0.3115616319` | `0.3895667334` | `0.2102764869` |
| `0.25` | `2.323171377` | `0.4693734867` | `0.5459809791` | `0` |
| `0.375` | `2.913568473` | `0.3115616319` | `0.3895667334` | `-0.2102764869` |
| `0.5` | `3.142482661` | `0` | `1.029252466e-16` | `-0.3059370464` |
| `0.625` | `2.913568473` | `-0.3115616319` | `-0.3895667334` | `-0.2102764869` |
| `0.75` | `2.323171377` | `-0.4693734867` | `-0.5459809791` | `-1.110223025e-16` |
| `0.875` | `1.732774281` | `-0.3115616319` | `-0.3895667334` | `0.2102764869` |
| `1` | `1.503860093` | `-1.239248028e-16` | `-2.102726518e-16` | `0.3059370464` |

**Table 5 (Package 407 — Full-Cycle Comparison of Periodic Meridian ($`j = 0`$) vs. Hidden-Escape Orbits ($`j = 1, 2`$) at $`t/\Sigma \in \{0, 1, 2\}`$ (`n = 256`, `rows`)).**
*Source: `packet_407/raw/data.json` (`rows`, `n = 256`). Audited ceilings: `p` `0`, `slope` $`\le 6.117 \times 10^{-16}`$, `launch` `0`, `momentum` $`\le 8.674 \times 10^{-19}`$, `vmax` `0`, `collapse D` $`\le 5.552 \times 10^{-17}`$, `transverse` $`\le 2.221 \times 10^{-16}`$, `EL n128 step0` $`\le 9.760 \times 10^{-10}`$, `pressure balance n128 step0` $`\le 2.355 \times 10^{-8}`$, `EL n128 step1` $`\le 6.102 \times 10^{-11}`$, `pressure balance n128 step1` $`\le 2.357 \times 10^{-8}`$, `EL n256 step0` $`\le 9.760 \times 10^{-10}`$, `pressure balance n256 step0` $`\le 1.448 \times 10^{-9}`$, `EL n256 step1` $`\le 6.102 \times 10^{-11}`$, `pressure balance n256 step1` $`\le 1.469 \times 10^{-9}`$. Dash (`—`) marks uniform-colour collapse at $`t = j\Sigma`$ where simple zeros vanish (`max p = 1`, `vmax = 0.77`, `min D = 0.4071`, transverse stress jump `0.9292464254`); for $`j = 2`$, an initial shift `6.974684712e-06` reaches `1` after two cycles.*

| $`j`$ | $`t/\Sigma`$ | Centre $`x_g`$ | $`\max p`$ | $`\max\lvert N_x\rvert`$ | $`\max\lvert N_t\rvert`$ | $`\min D`$ | $`\Delta T^{yy}`$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `0` | `0` | `1.503860093` | `0` | `1.20681354` | `0` | `1.122208506` | `0` |
| `0` | `1` | `1.503860093` | `0` | `1.20681354` | `4.187483414e-16` | `1.122208506` | `0` |
| `0` | `2` | `1.503860093` | `0` | `1.20681354` | `7.740669387e-16` | `1.122208506` | `0` |
| `1` | `0` | `1.503860093` | `0.003734872439` | `1.206805122` | `0.002875851778` | `1.122205097` | `1.296231127e-05` |
| `1` | `1` | — | `1` | `3.295703731e-16` | `0.77` | `0.4071` | `0.9292464254` |
| `1` | `2` | `1.503860093` | `0.003734872439` | `1.206805122` | `0.002875851778` | `1.122205097` | `1.296231127e-05` |
| `2` | `0` | `1.503860093` | `6.974684712e-06` | `1.206813539` | `5.370507228e-06` | `1.122208506` | `4.520428476e-11` |
| `2` | `1` | `1.503860093` | `0.003734872439` | `1.206805122` | `0.002875851778` | `1.122205097` | `1.296231127e-05` |
| `2` | `2` | — | `1` | `6.116606636e-16` | `0.77` | `0.4071` | `0.9292464254` |

**Table 6 (Package 407 — Full-Cycle Linear Normal-Variation Monodromy Matrix $`M(2\pi)`$ Across Harmonics $`j \in \{0, 1, 2, 5\}`$ (`modes`)).**
*Source: `packet_407/raw/data.json` (`modes`). Audited ceilings: `expansion` $`\le 5.025 \times 10^{-11}`$, `transition` $`\le 2.519 \times 10^{-11}`$. Harmonic `0` realizes $`\cosh(2\pi) \approx 267.7467615`$ and $`M_{11} + M_{12} = e^{2\pi}`$; harmonic `1` exhibits the exact Jordan shear $`2\pi \approx 6.283185307`$ despite unit eigenvalues.*

| Harmonic | $`M_{11}`$ | $`M_{12}`$ | $`M_{21}`$ | $`M_{22}`$ |
|---:|---:|---:|---:|---:|
| `0` | `267.7467615` | `267.744894` | `267.744894` | `267.7467615` |
| `1` | `1` | `6.283185307` | `0` | `1` |
| `2` | `-0.1125391852` | `-0.5736825289` | `1.721047587` | `-0.1125391852` |
| `5` | `0.8052314622` | `-0.1210375789` | `2.904901894` | `0.8052314622` |

**Table 7 (Package 407 — Pointwise Equal-Budget Twisted-Strip Starts Across $`k \in \{0.1, 0.3, 0.4\}`$ (`twist`)).**
*Source: `packet_407/raw/data.json` (`twist`). Audited ceilings: `twist margin` $`\le 1.388 \times 10^{-17}`$, `twist density` $`\le 4.441 \times 10^{-16}`$, `twist charge` $`\le 1.664 \times 10^{-19}`$. For $`k = 0.1, 0.3`$, initial $`(h, P)`$ matches to machine precision with zero axial charge $`Q_3`$; $`k = 0.4 > \min u`$ yields negative radical margin `-0.03779149366` and is transparently rejected (`—`).*

| $`k`$ | Radical Margin | $`h, P`$ Mismatch | Axial Charge $`Q_3`$ |
|---:|---:|---:|---:|
| `0.1` | `0.1122085063` | `2.220446049e-16` | `1.663145303e-19` |
| `0.3` | `0.03220850634` | `4.440892099e-16` | `-7.055767951e-20` |
| `0.4` | `-0.03779149366` | — | — |

### 3.3 Tier III — Exclusions & Scope Boundaries (Package 407 `REJECTED.md`)

- **Cycle return does not certify persistence:** Identical centre positions and velocities over $`j - 1`$ cycles fail to detect the hidden collapse at $`t = j\Sigma`$; longitudinal stress identity does not imply transverse stress equality (`0.9292464254` jump).
- **Unit eigenvalues do not imply boundedness:** Harmonic `1` has unit diagonal eigenvalues yet linear growth (`2π` off-diagonal shear).
- **No non-periodic or global-$`k`$ continuation claim:** Exact equal-budget matching fails above $`k = \min u`$ (`k = 0.4` rejected), and no exact periodic meridional orbit is proved at fixed $`k > 0`$; open questions are `OPEN-407.1`–`OPEN-407.4` in Table 27.

---

<a id="p408"></a>
## 4. Package 408: Full Stress-Tensor Reconstruction Limits, Rank Classification, Neutral Null Trains, and Intrinsic Parallel-Transport Readout

### 4.1 Tier I — Exact Continuum Theorems (Package 408 `TRAIN.md`, `PROBE.md`, `LIMIT.md`, `REJECTED.md`)

Given the complete 4D vacuum-subtracted stress-energy tensor $`T^{ab} = \eta^{ab} - \sqrt{D}\,g^{ab}`$ at every point of a smooth region, define $`C^{ab} = \eta^{ab} - T^{ab}`$. Because spacetime dimension is `4`, $`\det C = -D`$, so the full stress tensor algebraically inverts to the positive-semidefinite spacetime Gram matrix

```math
G_{ab} = \partial_a N \cdot \partial_b N = \sqrt{-\det C}\,(C^{-1})_{ab} - \eta_{ab}.
```

**Theorem 4.1 (Rank-Stratified Reconstruction from the Full 4D Stress Tensor and Flat-Junction Freedom).**
1. *(Rank `2` and non-null rank `1` rigidity.)* On any connected open region where $`\mathrm{rank}(G) = 2`$ (equivalently $`\mathrm{rank}(dN) = 2`$), $`G`$ uniquely determines $`N`$ up to a single global $`O(3)`$ transformation (local spherical isometry rigidified by geodesics). On any connected open region of constant rank `1`, writing locally $`N = \gamma(s)`$ ($`G = ds \otimes ds`$, $`X = \eta^{ab} s_a s_b`$, $`D = 1 + X > 0`$), the minimal-graph PDE $`g^{ab}\nabla_a\partial_b N = 0`$ splits into
   ```math
   g^{ab} s_{ab} = 0, \qquad \frac{\kappa X}{1 + X} = 0, \qquad \kappa = \gamma \cdot (\gamma' \times \gamma'').
   ```
   Hence wherever $`X \neq 0`$, the geodesic curvature $`\kappa`$ vanishes identically (great-circle motion) and $`G`$ again determines $`N`$ up to global $`O(3)`$.
2. *(Null rank `1` freedom and sufficient intrinsic invariants.)* Whenever $`X = 0`$ on an open region, **every** smooth unit-speed spherical curve $`\gamma(s)`$ solves the PDE ($`D = 1`$), and $`T^{ab}`$ leaves precisely one scalar function undetermined: the signed geodesic curvature $`\kappa`$ (modulo global reflection $`\kappa \sim -\kappa`$). On any connected region where $`dN \neq 0`$, supplementing $`G_{ab}`$ with $`F_{ab} = N\cdot(N_a \times N_b)`$ and $`K_{a;b} = N\cdot(N_a \times \partial_b N_a)`$ (no sum on $`a`$) determines $`N`$ up to global $`SO(3)`$. Along a regular one-parameter null train ($`w = \lvert\gamma'\rvert > 0`$, $`b = w\kappa`$), frame drift between two curves of identical $`w`$ obeys the quantitative stability bound $`\lVert R_1(u) R_2(u)^\top - I\rVert_{\mathrm{op}} \le \int_{u_0}^u \lvert b_1 - b_2\rvert\,ds`$.
3. *(Flat-junction frame freedom.)* Across a smooth flat junction where all derivatives of $`N`$ vanish, rotating the subsequent block by an arbitrary angle $`\psi`$ about the junction vector preserves **all** finite-order pointwise $`SO(3)`$ invariants (including $`G, F, K`$) and even the net rotation of a single full-train probe, yet rotates inter-block dot products by $`\cos\psi`$ (detectable only by relative probe-frame comparison inside the second block).

**Theorem 4.2 (Mechanically Indistinguishable Neutral Null Trains and Intrinsic Parallel-Transport Readout).**
1. *(Zero-charge everywhere-regular null block.)* On $`u = t - x`$, take the smooth arcs $`C`$ ($`f = 0, g = s`$, end rotation $`C = \mathrm{diag}(-1, -1, 1)`$) and $`A`$ ($`g = s + (\pi - 2s)h(s/\pi)`$, $`f = \lambda(s - \pi/2)\exp(1 - 1/(1 - z^2))`$, $`0 < \lambda \le 1/50`$, end rotation $`A = \mathrm{diag}(1, -1, -1)`$) on $`0 \le s \le \pi`$. Concatenating the `8`-arc word `ACACCACA` ($`B = 8\pi`$) places each of $`I, A, C, AC`$ exactly once before `A` and once before `C`; since $`I + A + C + AC = 0`$, the vector Noether charge $`\mathbf{Q} = \int \gamma \times d\gamma = 0`$ **vanishes identically for every $`\lambda`$**, while $`w(u) > 0`$ everywhere.
2. *(Full-stress indistinguishability vs. inter-block misalignment.)* Letting `+` denote this block and `−` its $`J = \mathrm{diag}(1, 1, -1)`$ reflection, the two $`6B`$-periodic trains `++++++` and `+++---` have **identical full 4D stress tensor $`T^{ab}`$ everywhere**, zero charge per block, zero area form $`F \equiv 0`$, and identical local $`O(3)`$ jets of all orders, yet `+++---` fails single-$`O(3)`$ block recurrence across the `+/-` seam via $`\gamma(u)\cdot\gamma(u + B) = 1 - 2\gamma_3(u)^2 < 1`$.
3. *(Intrinsic counter-propagating probe separation.)* A weak counter-propagating $`S^2`$ variation $`\xi`$ on $`g = -du\,dv + w(u)^2 du^2 + dy^2 + dz^2`$ obeys $`D_v(D_u + w^2 D_v)\xi = 0`$, giving $`\xi(u, v) = \mathcal{P}_{u_0 \to u}\,F(v - \int_{u_0}^u w^2\,d\tilde u)`$ with identical delay and envelope on both trains, while one `+` block rotates the tangent plane by
   ```math
   \chi = -4\int_0^\pi \sin f(s)\,g'(s)\,ds \pmod{2\pi}, \qquad 0 < \chi \le 2\lambda\pi^2, \qquad 6\chi < \pi.
   ```
   Without any external reference axis, the scalar inner product $`(\xi_{\mathrm{in}}\cdot\xi_{\mathrm{out}})/(\lvert\xi_{\mathrm{in}}\rvert\lvert\xi_{\mathrm{out}}\rvert)`$ equals $`\cos(6\chi)`$ on `++++++`, $`\cos(4\chi)`$ on `+++++-`, and `1` on `+++---` (a compact flat-ended `6`-block version has finite work per unit transverse area and identical holonomy).

*Proof sketch:* Direct `4×4` inversion gives $`G_{ab}`$; Cartan moving-frame integration proves sufficiency of $`(G, F, K)`$ and the operator-norm drift bound; prefix cancellation $`I + A + C + AC = 0`$ enforces $`\mathbf{Q} = 0`$; and $`N_v = 0 \implies \delta g^{uu} = 0`$ yields $`D_v(D_u + w^2 D_v)\xi = 0`$ with Gauss–Bonnet/connection rotation $`\chi`$. Full proofs are bundled in `packet_408/TRAIN.md`, `PROBE.md`, and `LIMIT.md`. $`\square`$

### 4.2 Tier II — Verified Numerical Certificates (Package 408 `packet_408/raw/data.json`, Tables 8–9)

**Table 8 (Package 408 — Neutral `ACACCACA` Block Geometry, Stress Inversion, Zero Noether Charge, and Inter-Block Gap Across $`\lambda, n`$ (`rows`)).**
*Source: `packet_408/raw/data.json` (`rows`). Audited ceilings: `unit` $`\le 3.331 \times 10^{-16}`$, `seam` $`\le 1.225 \times 10^{-16}`$, `stress` $`\le 2.665 \times 10^{-15}`$, `Q` `0`, `null` $`\le 2.221 \times 10^{-16}`$, `refine work` $`\le 3.553 \times 10^{-15}`$, `refine gap` $`\le 1.490 \times 10^{-9}`$. The `λ = 0` control exhibits the expected stopping point (`min w = 0`) and zero holonomy; both `λ = 0.01, 0.02` remain strictly regular (`min w = λ`) with exact zero vector charge.*

| $`\lambda`$ | Steps $`n`$ | $`\min w`$ | Block Work | Stress Error | Charge $`\lvert \mathbf{Q}\rvert`$ | Max Dot-Product Gap |
|---:|---:|---:|---:|---:|---:|---:|
| `0` | `256` | `0` | `26.70377376` | `1.998401444e-15` | `0` | `2.220446049e-16` |
| `0` | `512` | `0` | `26.70377376` | `2.664535259e-15` | `0` | `2.220446049e-16` |
| `0.01` | `256` | `0.01` | `26.70437638` | `2.220446049e-15` | `0` | `6.358713639e-05` |
| `0.01` | `512` | `0.01` | `26.70437638` | `2.220446049e-15` | `0` | `6.358750871e-05` |
| `0.02` | `256` | `0.02` | `26.70618429` | `1.998401444e-15` | `0` | `0.0002543404589` |
| `0.02` | `512` | `0.02` | `26.70618429` | `1.998401444e-15` | `0` | `0.0002543419481` |

**Table 9 (Package 408 — Block Parallel-Transport Angle $`\chi`$ and Six-Block Probe Projections (`++++++`, `+++++-`, `+++---`) Across $`\lambda, n`$ (`rows`)).**
*Source: `packet_408/raw/data.json` (`rows`). Audited ceilings: `block 256` $`\le 3.751 \times 10^{-9}`$, `balanced 256` $`\le 2.251 \times 10^{-8}`$, `endpoint 256` $`\le 1.860 \times 10^{-9}`$, `six 256` $`\le 2.251 \times 10^{-8}`$, `flip 256` $`\le 2.251 \times 10^{-8}`$, `block 512` $`\le 2.338 \times 10^{-10}`$, `balanced 512` $`\le 1.403 \times 10^{-9}`$, `endpoint 512` $`\le 1.164 \times 10^{-10}`$, `six 512` $`\le 1.403 \times 10^{-9}`$, `flip 512` $`\le 1.403 \times 10^{-9}`$, `refine chi` $`\le 1.259 \times 10^{-11}`$, `refine six` $`\le 2.111 \times 10^{-8}`$, `refine swap` $`\le 2.111 \times 10^{-8}`$. Cartesian RK4 parallel transport agrees with $`\cos(6\chi)`$, $`\cos(4\chi)`$, and `1` to $`\le 1.403 \times 10^{-9}`$ on `512` steps per arc (`16x` fourth-order convergence from `256`).*

| $`\lambda`$ | Steps $`n`$ | Rotation $`\chi`$ | Six `+` (`++++++`) | Five `+`, One `−` (`+++++-`) | Three `+`, Three `−` (`+++---`) |
|---:|---:|---:|---:|---:|---:|
| `0` | `256` | `0` | `0.9999999775` | `0.9999999775` | `0.9999999775` |
| `0` | `512` | `0` | `0.9999999986` | `0.9999999986` | `0.9999999986` |
| `0.01` | `256` | `0.04606797855` | `0.9620419189` | `0.9830698968` | `0.9999999776` |
| `0.01` | `512` | `0.04606797854` | `0.9620419394` | `0.9830699176` | `0.9999999986` |
| `0.02` | `256` | `0.09213489745` | `0.8510527098` | `0.9328544368` | `0.9999999781` |
| `0.02` | `512` | `0.09213489744` | `0.8510527289` | `0.9328544567` | `0.9999999986` |

### 4.3 Tier III — Exclusions & Scope Boundaries (Package 408 `REJECTED.md`)

- **Full stress + zero charge + $`F = 0`$ are insufficient:** None distinguishes `++++++` from `+++---`, and a single total probe angle cannot distinguish permutations preserving net `+`/`−` count (e.g. `+++---` vs. `+-+-+-`) or flat-junction rotations.
- **Zero charge does not mean zero momentum flux:** All work of the null train propagates at unit speed in one direction; no energy trapping, self-assembly, or spontaneous decoherence is claimed (`OPEN-408.1`–`OPEN-408.4` in Table 27).

---

<a id="p409"></a>
## 5. Package 409: Hidden-Orientation Open-Axis Collision Delay, Vanishing Linear Control, Sign Reversal, and Shape Obstruction

### 5.1 Tier I — Exact Continuum Theorems (Package 409 `SHIFT.md`, `SIGN.md`, `CONE.md`, `REJECTED.md`)

On the open $`x`$-axis with transverse twist $`k`$ ($`\kappa = k^2`$, homogeneous in $`z`$, integrals per unit transverse area) inside the meridional class $`N = (\sin\theta\cos ky, \sin\theta\sin ky, \cos\theta)`$, $`\mathcal{L} = 1 - \sqrt{1 + \kappa\sin^2\theta}\sqrt{1 + \theta_x^2 - \theta_t^2}`$, transforming to energy coordinates $`d\sigma = h\,dx - P\,dt`$ gives

```math
x_\sigma = \frac{1}{h}, \qquad x_t = \frac{P}{h}, \qquad x_{tt} = \partial_\sigma\bigl[(1 + \kappa U)x_\sigma\bigr], \qquad U = \sin^2\theta.
```

For any smooth compactly supported $`f \in C_c^\infty((-R, R))`$ with $`2\lVert f'\rVert_\infty < 1`$, set $`a(s) = \sqrt{1 - 4 f'(s)^2}`$, $`A(s) = \int_0^s a`$, $`u = t - \sigma`$, $`v = t + \sigma`$, $`b(s) = \sin 2f(s)`$, $`B = \int b`$, $`C = \int a b`$, and $`E_0 = \int (1 - a)/2`$. At $`t = -T`$ ($`T > R`$), launch the two paired initial data sets ($`s = \pm 1`$) obtained from the exact $`k = 0`$ solution $`x_0 = [A(v) - A(u)]/2`$, $`\theta_s^0 = f(u) + s f(v)`$: before collision, reversing $`s`$ is a constant $`\pi`$ polar rotation of the left pulse alone, so **every component of the initial 4D stress tensor $`T^{ab}`$ matches pointwise**, while global $`(P, \mathbf{Q})`$ vanish and half-energy $`E`$ is conserved identically on $`x > 0`$ by reflection $`x \mapsto -x, \theta \mapsto s\theta`$.

**Theorem 5.1 (Zero-Twist Obstruction, Post-Collision Relative Delay, Past-Cone Balance, and Shape Obstruction).**
1. *(Exact $`k = 0`$ obstruction.)* At $`k = 0`$, $`x_{tt} = x_{\sigma\sigma}`$ forces any two regular 1+1D maps sharing initial $`(h, P)`$ to share identical longitudinal histories $`(h, P, S)`$ regardless of internal orientation.
2. *(Exact finite-twist past-cone balance and leading post-collision shift.)* Writing $`\Delta`$ for ($`s = +1`$) minus ($`s = -1`$) and $`M(t) = \int_0^\infty x H\,dx`$, $`d_H = 2M/E`$, at any finite $`\kappa`$ while smooth, $`L_\kappa = \Delta(U x_\sigma)`$ obeys the exact cone identities
   ```math
   \Delta M(t) = -\frac{\kappa}{2}\int_{-T}^t\int_{-(t-s)}^{t-s} L_\kappa(s, \xi)\,d\xi\,ds, \qquad \Delta\dot M(t) = -\kappa G(t), \qquad \Delta S(t, 0) = -\kappa\dot G(t),
   ```
   where $`G(t) = \int_{-T}^t L_\kappa(s, t - s)\,ds`$. Expanding $`\Delta x\rvert_\sigma = \kappa z + O(\kappa^2)`$ on a fixed finite window $`[-T, T']`$ ($`T' > R`$), $`\Delta U = \sin^2(f(u)+f(v)) - \sin^2(f(u)-f(v)) = b(u)b(v)`$ yields $`z_{tt} - z_{\sigma\sigma} = \partial_\sigma[b(u)b(v)(a(u)+a(v))/2]`$, whence on the right half-line for $`R < t \le T'`$
   ```math
   z_R(u) = -\tfrac{1}{8}\,b(u)\bigl[a(u)B + C\bigr], \qquad \Delta d_H = -\frac{k^2 B C}{2 E_0} + O(k^4), \qquad \Delta\dot d_H = O(k^4),
   ```
   with $`\Delta M(t) = -\kappa B_t C_t/4 + O(\kappa^2)`$ ($`B_t = \int_{ -\infty }^t b`$, $`C_t = \int_{ -\infty }^t a b`$) throughout the encounter (zero leading net impulse, nonzero first time moment $`\int_{-T}^t t'\Delta S(t', 0)\,dt' = k^2 B C/4 + O(k^4)`$).
3. *(Pure-shift shape obstruction.)* Comparing equal cumulative energy fractions $`p = (\sigma - x)/E`$ where $`d(u) = (1 - a(u))/2 > 0`$ gives $`\Delta x\rvert_p = k^2 z_R(u)/d(u) + O(k^4)`$. A pure rigid shift $`z_R(u) \equiv l\,d(u)`$ for a nonzero smooth compact profile with $`\max\lvert f\rvert < \pi/2`$ forces $`B = C = l = 0`$: **no nonzero post-collision centre shift can occur without distinct internal energy-profile deformation**.

**Theorem 5.2 (Vanishing Linear Control, Two-Sign Reversal, and Finite-Twist False-Return Matching).**
For the linear Klein–Gordon control $`\theta_{tt} - \theta_{xx} + \kappa\theta = 0`$ with the identical laboratory initial profile $`g(t - x) = f(u)`$, the post-collision $`O(\kappa)`$ energy-density difference vanishes identically whenever the laboratory mean $`\int g = \int f(1 + a)/2 = 0`$. Taking the three-lobe family
```math
f(s) = \epsilon\bigl[\phi((s - 6W)/W) + \phi((s + 6W)/W) - c\,\phi(s/(4W))\bigr], \qquad c = \tfrac{1}{2} + O(\epsilon^2),
```
($`\phi \ge 0`$ smooth compact on $`[-1, 1]`$) enforces $`\int g = 0`$ exactly and yields, with $`I = \frac{3}{2}W\int\phi^3`$, $`J = \frac{63}{32W}\int\phi(\phi')^2`$,
```math
B = 2\epsilon^3\bigl(J - \tfrac{2}{3}I\bigr) + O(\epsilon^5), \qquad C = 2\epsilon^3\bigl(-J - \tfrac{2}{3}I\bigr) + O(\epsilon^5), \qquad B C = 4\epsilon^6\bigl(\tfrac{4}{9}I^2 - J^2\bigr) + O(\epsilon^8).
```
In the ordered limit $`k \downarrow 0`$ at fixed small $`\epsilon > 0`$ (then $`\epsilon`$ small, not a joint $`(k, \epsilon) \to (0, 0)`$ limit), for $`W`$ outside the threshold $`W_* = \sqrt{63\int\phi(\phi')^2/(32\int\phi^3)}`$, $`\Delta d_H`$ changes sign cleanly ($`> 0`$ for $`W < W_*`$, $`< 0`$ for $`W > W_*`$) while the linear control vanishes identically. Near the simple root $`B = 0`$ (where $`C < 0`$), the implicit function theorem produces a nearby width $`W(\kappa) = W(0) + O_\epsilon(\kappa)`$ where $`\Delta d_H = 0`$ **identically at a chosen post-collision slice for small finite $`k > 0`$** while internal energy-fraction differences remain nonzero.

*Proof sketch:* Direct D'Alembert integration on the characteristic rectangle yields $`z_R`$, $`\Delta M(t)`$, and the exact cone identities; evaluating $`z_R = l\,d`$ at a nonzero extremum of $`f`$ forces $`B + C = 0`$ and non-constancy of $`b`$ forces $`B = C = l = 0`$; Taylor expanding $`a = 1 - 2f'^2 + O(\epsilon^4)`$ and $`\sin 2f = 2f - \frac{4}{3}f^3 + O(\epsilon^5)`$ gives $`B, C`$. Full proofs are bundled in `packet_409/SHIFT.md`, `SIGN.md`, and `CONE.md`. $`\square`$

### 5.2 Tier II — Verified Numerical Certificates (Package 409 `packet_409/raw/data.json`, Tables 10–12)

Here $`\phi(x) = \exp(1 - (1 - x^2)^{-1})`$ on $`(-1, 1)`$, giving $`W_* \approx 1.721150071`$.

**Table 10 (Package 409 — Zero-Laboratory-Mean Three-Lobe Collision Inputs on Finest Grid $`N = 512`$ (`rows`)).**
*Source: `packet_409/raw/data.json` (`rows`, `N = 512`). Audited ceilings: `lab mean` $`\le 4.778 \times 10^{-17}`$, `linear` `0`, `width` `0`, `root` $`\le 9.579 \times 10^{-17}`$, `grid B` $`\le 9.579 \times 10^{-17}`$, `grid C` $`\le 2.871 \times 10^{-16}`$, `grid W` $`\le 1.102 \times 10^{-13}`$, `grid W0` $`\le 2.221 \times 10^{-16}`$, `grid mean` $`\le 4.778 \times 10^{-17}`$, `grid E` $`\le 3.661 \times 10^{-16}`$, `grid c` $`\le 5.552 \times 10^{-17}`$. Across all `12` rows, $`\min a > 0.914`$ and the linear control vanishes identically.*

| $`\epsilon`$ | Width $`W`$ | Balance $`c`$ | $`\min a`$ | $`E_0`$ | $`B`$ | $`C`$ | Lab Mean $`\int g`$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.08` | `0.8605750355` | `0.4953516608` | `0.9149719199` | `0.04772682733` | `0.002330575202` | `-0.003839358159` | `2.388575547e-17` |
| `0.08` | `1.725509803` | `0.4988656199` | `0.9795401192` | `0.02330569742` | `9.57850356e-17` | `-0.003019013398` | `0` |
| `0.08` | `3.442300142` | `0.4997162492` | `0.9948986636` | `0.01162450459` | `-0.002256618784` | `-0.003763134458` | `4.777151094e-17` |
| `0.04` | `0.8605750355` | `0.4988598306` | `0.9794352473` | `0.01168276276` | `0.0002845979241` | `-0.0004729958947` | `0` |
| `0.04` | `1.722231856` | `0.4997166061` | `0.9949050866` | `0.005808589412` | `0` | `-0.0003768427076` | `-1.195038413e-17` |
| `0.04` | `3.442300142` | `0.4999291419` | `0.9987271087` | `0.002902541716` | `-0.0002823945102` | `-0.0004707230434` | `4.777151094e-17` |

**Table 11 (Package 409 — Mid-Collision First-Lobe Moment, Post-Collision First Moment ($`z`$ vs. $`S`$), Distance Coefficient $`\Delta d_H/k^2`$, and Shape Obstruction on $`N = 512`$ (`rows`)).**
*Source: `packet_409/raw/data.json` (`rows`, `N = 512`). Audited ceilings: `endpoint formula` $`\le 9.148 \times 10^{-20}`$, `shift` `0`, `surface 512` $`\le 4.798 \times 10^{-15}`$, `first lobe 512` $`\le 6.246 \times 10^{-16}`$, `grid direct` $`\le 2.330 \times 10^{-20}`$, `grid shift` $`\le 2.809 \times 10^{-17}`$, `grid mid` $`\le 2.168 \times 10^{-13}`$, `grid shape` $`\le 5.733 \times 10^{-18}`$, `grid surface` $`\le 3.473 \times 10^{-12}`$. Even though the mid-collision first-lobe moment is strictly negative in every row, post-collision $`\Delta d_H/k^2`$ flips sign from `+9.374091489e-05` to `-0.0003652611532` at $`\epsilon = 0.08`$, while the `B = 0` root retains shape mismatch `6.012297503e-05`.*

| $`\epsilon`$ | Width $`W`$ | Mid-Lobe $`\Delta M`$ | $`\Delta M`$ from $`z`$ | $`\Delta M`$ from $`S`$ | $`\Delta d_H/k^2`$ | Shape Mismatch |
|---:|---:|---:|---:|---:|---:|---:|
| `0.08` | `0.8605750355` | `-0.006732664091` | `2.236978229e-06` | `2.236978229e-06` | `9.374091489e-05` | `3.004707435e-05` |
| `0.08` | `1.725509803` | `-0.0274613819` | `2.338501846e-20` | `-3.00173741e-15` | `6.203983097e-18` | `6.012297503e-05` |
| `0.08` | `3.442300142` | `-0.1096711255` | `-2.122989976e-06` | `-2.12298998e-06` | `-0.0003652611532` | `0.0001198820363` |
| `0.04` | `0.8605750355` | `-0.001715405617` | `3.365341243e-08` | `3.365341232e-08` | `5.761207881e-06` | `1.881970771e-06` |
| `0.04` | `1.722231856` | `-0.00689428344` | `-1.458787125e-21` | `-7.166595628e-16` | `0` | `3.764408706e-06` |
| `0.04` | `3.442300142` | `-0.02756632191` | `-3.323240082e-08` | `-3.323240348e-08` | `-2.289882735e-05` | `7.523144852e-06` |

**Table 12 (Package 409 — Characteristic-Cone Moment/Impulse Residuals and Asymptotic Scaling Across $`N = 256, 512`$ and $`\epsilon = 0.08, 0.04`$ (`rows`)).**
*Source: `packet_409/raw/data.json` (`rows`). Audited ceilings: `surface 256` $`\le 3.478 \times 10^{-12}`$, `impulse 256` $`\le 1.265 \times 10^{-13}`$, `first lobe 256` $`\le 2.175 \times 10^{-13}`$, `coordErr 256` $`\le 3.478 \times 10^{-12}`$, `velErr 256` $`\le 2.574 \times 10^{-11}`$, `impulse 512` $`\le 2.098 \times 10^{-16}`$, `coordErr 512` $`\le 5.677 \times 10^{-15}`$, `velErr 512` $`\le 1.468 \times 10^{-13}`$, `asym 0.08` $`\le 1.930 \times 10^{-2}`$, `asym 0.04` $`\le 4.593 \times 10^{-3}`$. Halving the mesh reduces both `coordErr` and `velErr` by more than `100x`; halving $`\epsilon`$ reduces the asymptotic discrepancy by `4x` (`0.0193 -> 0.0046`).*

| $`N`$ | $`\epsilon`$ | Width $`W`$ | Moment Error | Impulse Error | Net Impulse | Asymptotic Error |
|---:|---:|---:|---:|---:|---:|---:|
| `256` | `0.08` | `0.8605750355` | `2.235594433e-13` | `6.376531833e-12` | `-3.247353405e-14` | `0.01929791674` |
| `256` | `0.08` | `1.725509803` | `8.797404912e-13` | `1.28765823e-11` | `-6.373373269e-14` | `0.002529825822` |
| `256` | `0.08` | `3.442300142` | `3.4776034e-12` | `2.5732081e-11` | `-1.264260821e-13` | `0.0009384500744` |
| `256` | `0.04` | `0.8605750355` | `5.472710666e-14` | `1.609129081e-12` | `-7.949331215e-15` | `0.004592351429` |
| `256` | `0.04` | `1.722231856` | `2.175726285e-13` | `3.225829813e-12` | `-1.580760117e-14` | `0.000628326824` |
| `256` | `0.04` | `3.442300142` | `8.697737527e-13` | `6.450387309e-12` | `-3.15973051e-14` | `0.0002349401166` |
| `512` | `0.08` | `0.8605750355` | `7.254299327e-16` | `3.631486659e-14` | `-6.431811595e-17` | `0.01929791674` |
| `512` | `0.08` | `1.725509803` | `3.022511029e-15` | `7.331611958e-14` | `-2.097430513e-16` | `0.002529825822` |
| `512` | `0.08` | `3.442300142` | `5.676015213e-15` | `1.467256409e-13` | `-8.613483689e-17` | `0.0009384500743` |
| `512` | `0.04` | `0.8605750355` | `1.08154818e-16` | `9.145321799e-15` | `-1.667464667e-17` | `0.004592351429` |
| `512` | `0.04` | `1.722231856` | `7.167992711e-16` | `1.83377309e-14` | `-5.197551282e-17` | `0.0006283268241` |
| `512` | `0.04` | `3.442300142` | `2.676964025e-15` | `3.667150892e-14` | `-9.432455506e-17` | `0.0002349401168` |

### 5.3 Tier III — Exclusions & Scope Boundaries (Package 409 `REJECTED.md`)

- **Pointwise initial stress equality does not fix future $`k > 0`$ dynamics:** The tensor misses relative orientation between separated pulses, and a mid-collision sign does not predict the post-collision sign.
- **No free binding or finite-$`k`$ long-time extrapolation:** All numbers certify the $`O(k^2)`$ coefficient on a fixed finite post-collision window where both pulses continue separating at speed near `2`; long-time finite-$`k`$ tails remain open (`OPEN-409.1`–`OPEN-409.4` in Table 27).

---

<a id="p410"></a>
## 6. Package 410: Post-Collision Shape-Induced Speed Deficit, Order-Reversal Sign Flip, Pure Nonlinear Gap Tension, and All-Amplitude Turnaround Bounds

### 6.1 Tier I — Exact Continuum Theorems (Package 410 `ANGLE.md`, `ORDER.md`, `TENSION.md`, `BOUND.md`, `REJECTED.md`)

In the exact open-axis meridional collision setup of §5 ($`p = \theta_x`$, $`w = \theta_t\rvert_x`$, $`G = \sqrt{1 + p^2 - w^2} > 0`$, $`F = \sqrt{1 + \kappa\sin^2\theta}`$, $`\kappa = k^2`$), the right-half energy-momentum deficit obeys the exact nonnegative identity

```math
H - P = (F - 1) + \frac{F(1 + p^2)(w + p)^2}{G\bigl(1 + p^2 + p w + G\bigr)} \ge 0.
```

Set $`r = (1 + a)/2`$, $`b = \sin 2f`$, $`c = \cos 2f`$, $`L = \int r b = (B + C)/2`$, $`L_1 = \int u r(u)b(u)\,du`$, $`D_1(u) = [B(1 - c) + C(1 - a c)]/8`$, and $`I_1(u) = \int_{ -\infty }^u D_1(q)\,dq`$.

**Theorem 6.1 (Intrinsic Shape-Induced Speed Deficit, Preparation-Time Removal, and Order-Reversal Sign Flip).**
1. *(Exact $`O(k^4)`$ speed-difference formula.)* Let $`Z = \partial_\kappa\Delta\theta\rvert_{0,\sigma}`$ and $`\eta = \partial_\kappa\Delta\theta\rvert_{0,x} = Z + f'z/r`$ on the right exit ($`v > R`$). Including the mandatory incoming left-pulse wake $`\psi = -\frac{1}{8}\int(u + 2T + q)r(q)b(q)\,dq`$ on $`-2T + R < u < -R`$, integrating $`4Z_{uv} = (\partial_v - \partial_u)W - Y`$ gives
   ```math
   Z = -\frac{L(u + 2T) + L_1}{4} + I_1 + \frac{B f' b}{4}, \qquad \eta = -\frac{L(u + 2T) + L_1}{4} + I_1 + \frac{(B - C)f' b}{8 r}.
   ```
   Because $`w + p = 0`$ at $`\kappa = 0`$ and its $`O(\kappa)`$ correction is common to both signs, the quadratic second term in $`H - P`$ drops out at $`O(\kappa^2)`$, leaving the exact speed-deficit identity (confirmed independently by the past-cone formula of §5)
   ```math
   \Delta P_R = k^4 J + O(k^6), \qquad \Delta\dot d_H = \frac{2 k^4 J}{E_0} + O(k^6), \qquad J = -\tfrac{1}{2}\int r b\,\eta\,du = \frac{T L^2 + L L_1}{4} - \tfrac{1}{2}\int r b I_1\,du.
   ```
   Any pure $`O(\kappa)`$ rigid shift adds a multiple of $`f'/r`$ to $`\eta`$ and drops out via $`\int b f' = 0`$.
2. *(Zero-$`L`$ preparation-time elimination and order-reversal sign flip.)* Under the preparation condition $`L = \int r b = 0`$ ($`C = -B`$), writing $`K(u) = \int_{ -\infty }^u r b`$, all launch-time $`T`$ dependence disappears from $`J`$ and any bounded-speed cut inside the quiet gap $`u, v > R`$ leaves all leading coefficients invariant:
   ```math
   \Delta d_H = \frac{k^2 B^2}{2 E_0} + O(k^4), \qquad \Delta\dot d_H = \frac{2 k^4 J}{E_0} + O(k^6), \qquad J = -\frac{B}{16}\int K(u)c(u)\bigl(1 - a(u)\bigr)\,du.
   ```
   Spatially reversing both pulses ($`f(u) \mapsto f(-u)`$, without time reversal) preserves $`E_0, B`$ and the coefficient of $`k^2`$ in $`\Delta d_H`$ while sending $`K(u) \mapsto -K(-u)`$ and sending $`J`$ to $`-J`$ (a strict sign flip if $`J\ne0`$). On the three-lobe zero-mean ($`\int r f = L = 0`$) family $`f = \epsilon[\frac{1}{2}\phi(u+4) + \frac{3}{2}\phi(u) - q\phi((u-4)/l)]`$ ($`q_0 = \sqrt{7}/2, l_0 = 4/\sqrt{7}`$, $`B = \frac{63}{16}\epsilon^3\int\phi(\phi')^2 + O(\epsilon^5) > 0`$), $`J < 0`$ for `direct` and $`J > 0`$ for `reverse` while the linear Klein–Gordon control vanishes identically at both $`O(k^2)`$ and $`O(k^4)`$.

**Theorem 6.2 (Pure Nonlinear $`O(k^6)`$ Tensile Gap Stress and Exact All-Amplitude Turnaround Bounds).**
1. *(Pure nonlinear tensile stress after eliminating linear wakes.)* Under $`L = 0`$, the post-collision gap $`u, v > R`$ carries a spatially and temporally constant leading trace $`\theta_+ = \kappa Z_g + O(\kappa^2)`$, $`\theta_- = O(\kappa^2)`$, with
   ```math
   Z_g = -\tfrac{1}{4}L_1 - \frac{B}{8}\int c(1 - a)\,du, \qquad H_+ = -S_+ = \tfrac{1}{2}k^6 Z_g^2 + O(k^8), \qquad \Delta\ddot d_H = -\frac{k^6 Z_g^2}{E_0} + O(k^8).
   ```
   Mirror-doubling the preceding tuned zero-mean profile via $`f(u) = f_0(u - h) + f_0(-u - h)`$ ($`h > R_0`$) enforces $`\int r f = L = L_1 = J = 0`$ and kills the linear Klein–Gordon $`O(k^6)`$ wake, isolating pure nonlinear deceleration $`\Delta\ddot d_H = -\frac{k^6 B^2}{64 E_0}[\int c(1 - a)]^2 + O(k^8) < 0`$; however, $`S_+`$ at leading order is independent of launch separation $`T`$ and intra-profile spacing $`h`$, so $`-\Delta\ddot d_H/\Delta d_H > 0`$ is **not** a restoring Hookean stiffness in current separation.
2. *(Exact nonperturbative turnaround obstructions.)* At arbitrary amplitude and any finite $`k \ge 0`$ while smooth, oddness of $`\theta_-`$ and evenness of $`\theta_+`$ on $`x = 0`$ ($`P = 0`$) yield
   ```math
   S_-(t, 0) = 1 - \frac{1}{\sqrt{1 + p_-^2}} \ge 0, \qquad S_+(t, 0) = 1 - \sqrt{(1 + k^2\sin^2\theta_+)(1 - w_+^2)} \ge -b_k, \qquad b_k = \sqrt{1 + k^2} - 1.
   ```
   Hence in the odd branch ($`s = -1`$), $`\ddot d_H \ge 0`$ everywhere: once separating ($`\dot d_H > 0`$), the energy centres can **never** slow down or turn around. In the even branch ($`s = +1`$), tension occurs iff $`w_+^2 < k^2\sin^2\theta_+/(1 + k^2\sin^2\theta_+)`$, and for $`k>0`$ from right-centre speed $`V > 0`$ at $`t_0`$, any hypothetical stop requires time $`\ge E V/b_k`$ and extra separation $`\ge E V^2/b_k`$. For fixed nonzero preparation on the specified outgoing slice, $`V\to1`$, $`E\to E_0>0`$, so the lower bound is $`\Omega(1/k^2)`$ as $`k\downarrow0`$. At $`k=0`$ the centre cannot decelerate.

*Proof sketch:* Direct algebra establishes $`H - P \ge 0`$, the exact central stress inequalities, and integration of $`\dot V \ge -b_k/E`$; integrating the characteristic PDE with the incoming left-wave trace $`\psi`$ gives $`Z, \eta, J, Z_g`$; mirror symmetry kills $`L_1, \int \beta g, J`$ while doubling $`B`$. Full proofs are bundled in `packet_410/ANGLE.md`, `ORDER.md`, `TENSION.md`, and `BOUND.md`. $`\square`$

### 6.2 Tier II — Verified Numerical Certificates (Package 410 `packet_410/raw/data.json`, Tables 13–16)

**Table 13 (Package 410 — Input Profiles and Exact Zero-Mean / Zero-$`L`$ Controls Across `direct`, `reverse`, `mirror`, `single` at $`n = 192`$ (`rows`)).**
*Source: `packet_410/raw/data.json` (`rows`, `n = 192`). Audited ceilings: `free` $`\le 2.119 \times 10^{-15}`$, `L` $`\le 3.654 \times 10^{-17}`$, `mean` $`\le 4.310 \times 10^{-17}`$, `balance` $`\le 9.232 \times 10^{-17}`$, `same B` $`\le 1.974 \times 10^{-17}`$, `same energy` $`\le 1.388 \times 10^{-17}`$, `linear moment` $`\le 1.015 \times 10^{-16}`$, `mirror L1` $`\le 5.208 \times 10^{-17}`$, `grid q` $`\le 5.774 \times 10^{-15}`$, `grid l` $`\le 6.440 \times 10^{-15}`$, `grid energy` $`\le 2.276 \times 10^{-15}`$, `grid B` $`\le 3.498 \times 10^{-15}`$, `grid C` $`\le 3.470 \times 10^{-15}`$, `grid cut` $`\le 4.386 \times 10^{-15}`$. At $`\epsilon = 0.06`$, $`(q, l) \approx (1.323377467, 1.505409225)`$; at $`\epsilon = 0.03`$, $`(q, l) \approx (1.322992548, 1.510286935)`$.*

| Case | $`\epsilon`$ | $`\min a`$ | $`E_0`$ | Lab Mean | $`L`$ | $`B`$ | $`C`$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| `direct` | `0.06` | `0.9205858292` | `0.04071225261` | `1.193551107e-17` | `3.614206165e-17` | `0.001123610904` | `-0.001123610904` |
| `reverse` | `0.06` | `0.9205858292` | `0.04071225261` | `2.53152495e-18` | `4.206373557e-17` | `0.001123610904` | `-0.001123610904` |
| `mirror` | `0.06` | `0.9205858292` | `0.08142450522` | `4.017307862e-17` | `6.56755466e-17` | `0.002247221808` | `-0.002247221808` |
| `single` | `0.06` | `0.9655115556` | `0.01102401882` | `0.07213343728` | `0.1440213149` | `0.1445819826` | `0.1434606472` |
| `direct` | `0.03` | `0.9807494926` | `0.01001396617` | `-5.449009246e-18` | `-3.250621615e-17` | `0.0001376288265` | `-0.0001376288265` |
| `reverse` | `0.03` | `0.9807494926` | `0.01001396617` | `-9.346865199e-18` | `-3.035405988e-17` | `0.0001376288265` | `-0.0001376288265` |
| `mirror` | `0.03` | `0.9807494926` | `0.02002793234` | `-9.594342194e-18` | `-2.131304302e-17` | `0.000275257653` | `-0.000275257653` |
| `single` | `0.03` | `0.9914903635` | `0.002731696367` | `0.03617219532` | `0.07231363542` | `0.07238324867` | `0.07224402216` |

**Table 14 (Package 410 — Leading Distance Shift $`\Delta d_H/k^2`$, Speed-Deficit Coefficients $`J(T_1), J(T_2)`$, and Normalized Speed Difference $`2J(T_1)/E_0`$ at $`n = 192`$ (`rows`)).**
*Source: `packet_410/raw/data.json` (`rows`, `n = 192`). Audited ceilings: `shift` `0`, `same shift` $`\le 3.219 \times 10^{-19}`$, `reverse` $`\le 1.589 \times 10^{-20}`$, `mirror J` $`\le 6.206 \times 10^{-22}`$, `preparation` $`\le 1.215 \times 10^{-17}`$, `grid shift` $`\le 2.354 \times 10^{-14}`$, `grid shape` $`\le 7.179 \times 10^{-20}`$. Note $`T_1 = R + 2, T_2 = R + 5`$ ($`R = 14`$ for `mirror`, `6` otherwise): on `single` ($`L \neq 0`$), $`J`$ jumps from `0.04146089685` to `0.05701750121` at $`\epsilon = 0.06`$ (`+0.75 L^2`), whereas on `direct`/`reverse` ($`L = 0`$), $`J`$ is $`T`$-independent and strictly opposite (`∓4.438722089e-05` in $`2J/E_0`$) at identical $`\Delta d_H/k^2 \approx 1.550517821\times 10^{-5}`$ to leading order as $`k\to0`$.*

| Case | $`\epsilon`$ | $`\Delta d_H/k^2`$ | $`J(T_1)`$ | $`J(T_2)`$ | $`2J(T_1)/E_0`$ |
|---|---:|---:|---:|---:|---:|
| `direct` | `0.06` | `1.550517821e-05` | `-9.035518746e-07` | `-9.035518746e-07` | `-4.438722089e-05` |
| `reverse` | `0.06` | `1.550517821e-05` | `9.035518746e-07` | `9.035518746e-07` | `4.438722089e-05` |
| `mirror` | `0.06` | `3.101035642e-05` | `5.864710543e-22` | `6.625716707e-22` | `1.440527155e-20` |
| `single` | `0.06` | `-0.9407560501` | `0.04146089685` | `0.05701750121` | `7.52192055` |
| `direct` | `0.03` | `9.457638246e-07` | `-1.371848058e-08` | `-1.371848059e-08` | `-2.739869569e-06` |
| `reverse` | `0.03` | `9.457638246e-07` | `1.371848059e-08` | `1.371848059e-08` | `2.739869569e-06` |
| `mirror` | `0.03` | `1.891527649e-06` | `1.89734553e-23` | `1.990403349e-23` | `1.894699361e-21` |
| `single` | `0.03` | `-0.9571446307` | `0.0104570538` | `0.0143790002` | `7.656087937` |

**Table 15 (Package 410 — Post-Collision Gap Trace $`Z_g`$, Tensile Stress $`-S_+/k^6`$, and Deceleration $`\Delta\ddot d_H/k^6`$ for $`L = 0`$ Inputs at $`n = 192`$ (`rows`)).**
*Source: `packet_410/raw/data.json` (`rows`, `n = 192`). Audited ceilings: `gap relation` $`\le 2.780 \times 10^{-17}`$, `pressure` `0`, `acceleration` `0`, `gap` $`\le 2.276 \times 10^{-15}`$, `relative gap` $`\le 2.541 \times 10^{-10}`$, `single trace` $`\le 1.371 \times 10^{-16}`$, `grid gap` $`\le 8.716 \times 10^{-15}`$, `grid tension` $`\le 3.123 \times 10^{-15}`$, `grid acc` $`\le 7.017 \times 10^{-14}`$. Dash (`—`) marks `single` where $`L \neq 0`$; on `mirror`, eliminating linear wakes reduces $`-S_+/k^6`$ from `6.45e-02` to the pure nonlinear `1.039270435e-09` ($`\epsilon = 0.06`$) and `9.481291463e-13` ($`\epsilon = 0.03`$, scaling as $`\epsilon^{10}`$, ratio $`\approx 1096`$).*

| Case | $`\epsilon`$ | Gap Trace $`Z_g`$ | Tension $`-S_+/k^6`$ | Deceleration $`\Delta\ddot d_H/k^6`$ |
|---|---:|---:|---:|---:|
| `direct` | `0.06` | `0.3591134534` | `0.0644812362` | `-3.167657502` |
| `reverse` | `0.06` | `-0.3591362489` | `0.06448942264` | `-3.168059663` |
| `mirror` | `0.06` | `-4.559101743e-05` | `1.039270435e-09` | `-2.552721524e-08` |
| `single` | `0.06` | — | — | — |
| `direct` | `0.03` | `0.1806702061` | `0.01632086169` | `-3.259619897` |
| `reverse` | `0.03` | `-0.1806708946` | `0.01632098608` | `-3.259644742` |
| `mirror` | `0.03` | `-1.377046946e-06` | `9.481291463e-13` | `-9.4680682e-11` |
| `single` | `0.03` | — | — | — |

**Table 16 (Package 410 — Independent Source-Integral, Shape-Projection, Past-Cone, and Analytic Checks of $`Z`$ and $`J`$ at $`T_1`$ Across $`n = 128, 192`$ (`rows`)).**
*Source: `packet_410/raw/data.json` (`rows`). Audited ceilings: `angle 128` $`\le 3.109 \times 10^{-15}`$, `angle 192` $`\le 2.776 \times 10^{-16}`$, `cone` $`\le 6.993 \times 10^{-18}`$, `predicted` $`\le 7.125 \times 10^{-17}`$, `delay` $`\le 1.032 \times 10^{-17}`$, `origin` $`\le 1.735 \times 10^{-18}`$, `order` $`\le 9.188 \times 10^{-17}`$, `relative J` $`\le 1.384 \times 10^{-10}`$. Direct source integration matches the analytic formula for $`Z`$ to $`\le 2.776 \times 10^{-16}`$ on `192` Gauss–Legendre nodes.*

| $`n`$ | Case | $`\epsilon`$ | $`Z`$ Formula Error | $`J`$ (Shape) | $`J`$ (Cone) | $`J`$ (Analytic) |
|---:|---|---:|---:|---:|---:|---:|
| `128` | `direct` | `0.06` | `1.221245327e-15` | `-9.035518747e-07` | `-9.035518747e-07` | `-9.035518746e-07` |
| `128` | `reverse` | `0.06` | `1.387778781e-15` | `9.035518747e-07` | `9.035518747e-07` | `9.035518746e-07` |
| `128` | `mirror` | `0.06` | `2.572579076e-15` | `4.658104203e-22` | `1.940652313e-22` | `8.237461733e-22` |
| `128` | `single` | `0.06` | `3.108624469e-15` | `0.04146089685` | `0.04146089685` | `0.04146089685` |
| `128` | `direct` | `0.03` | `1.110223025e-16` | `-1.371848058e-08` | `-1.371848058e-08` | `-1.371848058e-08` |
| `128` | `reverse` | `0.03` | `1.665334537e-16` | `1.371848058e-08` | `1.371848059e-08` | `1.371848058e-08` |
| `128` | `mirror` | `0.03` | `3.094405746e-16` | `3.461373285e-24` | `4.154168287e-24` | `-2.953373829e-23` |
| `128` | `single` | `0.03` | `4.440892099e-16` | `0.0104570538` | `0.0104570538` | `0.0104570538` |
| `192` | `direct` | `0.06` | `2.220446049e-16` | `-9.035518746e-07` | `-9.035518746e-07` | `-9.035518746e-07` |
| `192` | `reverse` | `0.06` | `2.220446049e-16` | `9.035518746e-07` | `9.035518746e-07` | `9.035518746e-07` |
| `192` | `mirror` | `0.06` | `9.181159522e-17` | `5.864710543e-22` | `6.220398206e-22` | `2.101038756e-22` |
| `192` | `single` | `0.06` | `1.110223025e-16` | `0.04146089685` | `0.04146089685` | `0.04146089685` |
| `192` | `direct` | `0.03` | `1.665334537e-16` | `-1.371848058e-08` | `-1.371848059e-08` | `-1.371848058e-08` |
| `192` | `reverse` | `0.03` | `1.942890293e-16` | `1.371848059e-08` | `1.371848058e-08` | `1.371848058e-08` |
| `192` | `mirror` | `0.03` | `9.306901563e-17` | `1.89734553e-23` | `1.991695819e-23` | `-4.937234279e-24` |
| `192` | `single` | `0.03` | `5.551115123e-17` | `0.0104570538` | `0.0104570538` | `0.0104570538` |

### 6.3 Tier III — Exclusions & Scope Boundaries (Package 410 `REJECTED.md`)

- **No capture or restoring stiffness:** Neither the $`T`$-dependent `single`-pulse drift (`0.04146 -> 0.05702`) nor the $`T, h`$-independent `mirror` gap tension proves a restoring force law in current distance or prevents $`\Omega(1/k^2)`$ expansion of total work centres.
- **Boundary-renormalization trap:** Re-normalizing the centre mass on a moving cut inside the gap injects arbitrary $`O(k^6)`$ errors from captured $`H_+`$; only momentum flux or the exact symmetry cut is invariant (`OPEN-410.1`–`OPEN-410.4` in Table 27).

---

<a id="p411"></a>
## 7. Package 411: Moving-Frame Organization Floors, Three Exact Regimes, Equal-Budget Clock Detuning, and Two-Uniform-Slice Return

### 7.1 Tier I — Exact Continuum Theorems (Package 411 `FLOOR.md`, `NEAR.md`, `CLOCK.md`, `DETUNE.md`, `TWICE.md`, `REJECTED.md`)

On the $`k = 0`$ periodic strip $`S^1_{x,L}`$ with **both** $`S^2`$ polarizations free and energy coordinate $`d\sigma = h\,dx - P\,dt`$ (period $`\Sigma = L + E`$), $`D_\mp(N_t \pm N_\sigma) = 0`$ implies $`b_\pm = \lvert N_t \pm N_\sigma\rvert = b_\pm(\sigma \pm t)`$. Requiring $`b_\pm > 0`$ and equal integral windings $`\int_0^\Sigma b_\pm\,d\sigma = 2\pi\lambda`$ ($`\lambda > 0`$) defines regular conformal coordinates $`X = [B_+(\sigma+t) + B_-(\sigma-t)]/2`$ ($`2\pi`$-periodic), $`\tau = [B_+(\sigma+t) - B_-(\sigma-t)]/2`$ ($`B_\pm' = b_\pm/\lambda`$) in which $`n(\tau, X) = N(t, x(t, \sigma))`$ obeys

```math
D_\tau n_\tau = D_X n_X, \qquad \lvert n_\tau\rvert^2 + \lvert n_X\rvert^2 = \lambda^2, \qquad n_\tau \cdot n_X = 0, \qquad \mathbf{Q} = \int_0^{2\pi} n \times n_\tau\,dX.
```

The moving orthonormal frames $`(n, e_\pm, r_\pm)`$ ($`e_\pm = (n_\tau \pm n_X)/\lambda`$, $`r_\pm = n \times e_\pm`$, $`d = \lvert n_X\rvert^2/\lambda^2`$, $`\omega_\pm = r_\pm \cdot \partial_X e_\pm`$) remain globally well-defined even when $`n_X \equiv 0`$ everywhere. The local oriented angle $`\phi`$ from $`e_+`$ to $`e_-`$ ($`\cos\phi = 1 - 2d`$) obeys $`\phi_{\tau\tau} - \phi_{XX} = -\lambda^2\sin\phi`$ and yields the exact conserved moving-frame integral (angle brackets denoting $`X`$-average over $`[0, 2\pi]`$)

```math
\mathcal{I}_{\mathrm{mf}} = \left\langle\frac{\phi_\tau^2 + \phi_X^2}{4} + \lambda^2 d\right\rangle = \left\langle\frac{\omega_+^2 + \omega_-^2}{2} + \lvert n_X\rvert^2\right\rangle,
```

along with two homotopy-invariant quaternion-lift signs $`s_\pm \in \{-1, +1\}`$ of $`(n, e_\pm, r_\pm)`$ in $`\mathrm{Spin}(3)`$.

**Theorem 7.1 (Exact Moving-Frame Floor, Minimal Classification, and Uniform Stability vs. Weak-Control Failure).**
1. *(Exact nonnegative floor decomposition at $`\mathbf{Q} = 0`$.)* Setting $`D_0 = \langle\lvert n_X\rvert^2\rangle`$, $`W = \lvert\langle n \times n_X\rangle\rvert`$, and $`P_\pm = \langle\lvert\partial_X r_\pm\rvert^2\rangle - 1 + W^2/\lambda^2 = \sum_{\lvert j\rvert \ge 2}(j^2 - 1)\lvert r_{\pm, j}\rvert^2 \ge 0`$,
   ```math
   \mathcal{I}_{\mathrm{mf}} - 1 = \frac{P_+ + P_-}{2} + \lambda^2\,\mathrm{Var}(d) + \frac{D_0^2 - W^2}{\lambda^2} \ge 0,
   ```
   and with $`\varepsilon = \mathcal{I}_{\mathrm{mf}} - 1`$, every slice $`\tau`$ obeys $`\sum_{\lvert j\rvert \ge 2}(j^2 - 1)\lvert r_{\pm,j}\rvert^2 \le 2\varepsilon`$, $`\mathrm{Var}(d) \le \varepsilon/\lambda^2`$, and $`\sum_{\lvert j\rvert \ge 2} j^2\lvert n_j\rvert^2 \le 2\lambda\sqrt{\varepsilon}`$.
2. *(Exact minimal classification and uniform $`C^1 \times C^0`$ proximity.)* Equality $`\mathcal{I}_{\mathrm{mf}} = 1`$ holds if and only if (up to global $`SO(3)`$ and $`X`$-shift)
   ```math
   n(\tau, X) = \cos\theta(\tau)\,e_3 + \sin\theta(\tau)\,e(X), \qquad e(X) = e_1\cos X + e_2\sin X, \qquad \theta'' = -\sin\theta\cos\theta, \qquad (\theta')^2 + \sin^2\theta = \lambda^2,
   ```
   which splits into three exact regimes from the uniform pole $`\theta(0) = 0, \theta'(0) = \lambda`$: oscillatory return ($`0 < \lambda < 1`$, full period $`4\mathbf{K}(\lambda^2)`$), the Package 407 separatrix ($`\lambda = 1`$, $`\sin\theta = \tanh\tau`$, no second uniform slice), and full rotation ($`\lambda > 1`$, period $`4\mathbf{K}(1/\lambda^2)/\lambda`$), with uniform-lab identity $`(2\pi\lambda)^2 = E(E + 2L)`$. As $`\mathcal{I}_{\mathrm{mf}} \downarrow 1`$ at fixed $`\lambda`$ and $`\mathbf{Q} = 0`$, the $`C^1 \times C^0`$ distance of $`(n, n_\tau)`$ to this entire family tends to zero **uniformly across all smooth $`\tau`$** (including colour-collapse slices), and $`\mathcal{I}_{\mathrm{mf}} < 2`$ locks uniform-slice velocity winding to $`\lvert l\rvert = 1`$.
3. *(Counterexample to $`C^0`$ velocity control.)* On a uniform slice $`n \equiv e_3`$ with $`n_\tau = \lambda(\cos\psi, \sin\psi, 0)`$ and $`\psi = X + \beta\sin(jX)`$ ($`j \ge 2`$ even), $`\mathbf{Q} = 0`$ and $`\mathcal{I}_{\mathrm{mf}} = 1 + \frac{1}{2}\beta^2 j^2`$; taking $`\beta = j^{-1/2}`$ makes the $`C^0`$ velocity error vanish while $`\mathcal{I}_{\mathrm{mf}} \to \infty`$.

**Theorem 7.2 (Multi-Winding Ambiguity, Equal-Budget Clock Detuning, and Two-Uniform-Slice Return).**
1. *(Multi-winding initial-stress ambiguity.)* Replacing $`e(X)`$ by $`e(jX)`$ ($`j \in \mathbb{N}`$) gives exact solutions with $`\mathcal{I}_{\mathrm{mf}} = j^2`$ sharing identical initial arrows, complete initial stress tensor $`T^{ab}`$, zero $`\mathbf{Q}`$, and full longitudinal history, and matching lift parity $`(-1)^j`$ for $`j = 1, 3`$, yet separating via transverse stress curvature $`\partial_t^2 T^{yy}\rvert_0 = -2 m^4 j^2\lambda^2/a`$.
2. *(Equal-budget clock detuning at constant $`\mathcal{I}_{\mathrm{mf}} = 1`$.)* Fixing $`(E, L, P = 0, \mathbf{Q} = 0)`$ at $`\lambda(0) = \sqrt{\Sigma^2 - L^2}/(2\pi) = 1`$ and varying $`a(s) = a_0 + \eta\cos ms`$ strictly lowers $`\lambda(\eta) = (2\pi)^{-1}\int_0^\Sigma \sqrt{1 - a^2}\,ds < 1`$ by concavity, so $`T_i/(2\pi) = 2\mathbf{K}(\lambda^2)/\pi`$ is continuous, strictly decreasing in $`\eta`$, and tends to $`+\infty`$ as $`\eta \downarrow 0`$ (sweeping an upper ray $`(T_{\min}/(2\pi), \infty)`$ with $`T_{\min}/(2\pi) > 1`$): arbitrarily close to the non-returning separatrix ($`\eta = 0`$) lie both exact rational laboratory returns ($`2\pi l \in T_i\mathbb{Z}`$) and irrational quasiperiodic orbits with arbitrarily close recurrences, **all with unchanged minimal organization $`\mathcal{I}_{\mathrm{mf}} = 1`$**.
3. *(Unconditional two-uniform-slice return.)* On any periodic spatial domain in arbitrary dimension with no external input, if a smooth Cauchy solution becomes globally uniform at two distinct laboratory times $`N(t_i, x) \equiv c_i \in S^2`$ ($`i = 0, 1`$, $`t_1 - t_0 = T > 0`$), then $`\pi`$-rotation-plus-time-reversal symmetry ($`R_i = 2 c_i c_i^\top - I`$) forces
   ```math
   (N, \Pi)(t + 2T, x) = R_1 R_0\,(N, \Pi)(t, x)
   ```
   for all $`t`$, yielding exact return of the entire state after $`2T`$ whenever $`c_1 = \pm c_0`$.

*Proof sketch:* Direct computation of $`\lvert\partial_X r_\pm\rvert^2 = \omega_\pm^2 + \lambda^2 d(1 - d)`$ and Parseval's identity yields the floor decomposition; 1D $`H^1 \hookrightarrow C^0`$ compactness proves uniform $`C^1 \times C^0`$ proximity; strict concavity of $`\sqrt{1 - a^2}`$ yields clock detuning; Cauchy uniqueness under $`R_i N(2t_i - t, x)`$ proves the two-slice return identity. Full proofs are bundled in `packet_411/FLOOR.md`, `NEAR.md`, `CLOCK.md`, `DETUNE.md`, and `TWICE.md`. $`\square`$

### 7.2 Tier II — Verified Numerical Certificates (Package 411 `packet_411/raw/data.json`, Tables 17–19)

**Table 17 (Package 411 — Exact Uniform-Frame Families Across $`(\lambda, j)`$ at $`a = 0.8`$ (`modesdata`)).**
*Source: `packet_411/raw/data.json` (`modesdata`). Audited ceilings: `length` $`\le 1.111 \times 10^{-16}`$, `elliptic` $`\le 3.731 \times 10^{-13}`$, `transverse` $`\le 5.552 \times 10^{-17}`$, `constraints` $`\le 3.310 \times 10^{-13}`$, `invariant` $`\le 2.088 \times 10^{-12}`$, `charge` $`\le 7.441 \times 10^{-16}`$, `split` $`\le 1.108 \times 10^{-12}`$, `pressure 0` $`\le 9.437 \times 10^{-8}`$, `pressure 1` $`\le 5.889 \times 10^{-9}`$, `mid` $`\le 1.091 \times 10^{-13}`$, `end` $`\le 3.742 \times 10^{-13}`$. Dash (`—`) marks the $`\lambda = j = 1`$ separatrix (no period); $`j = 1`$ and $`j = 3`$ at $`\lambda = 1`$ share identical initial transverse pressure `0.2` and lift sign `-1`, yet separate sharply in $`\partial_t^2 T^{yy}\rvert_0`$ (`-0.324` vs. `-2.916`).*

| $`\lambda`$ | $`j`$ | Period $`T_\tau`$ | Lift Sign | $`\mathcal{I}_{\mathrm{mf}}`$ | $`\partial_t^2 T^{yy}\rvert_0`$ | ODE Error |
|---:|---:|---:|---:|---:|---:|---:|
| `0.8` | `1` | `7.981211111` | `-1` | `1` | `-0.5062499999` | `1.09023901e-13` |
| `1` | `1` | — | `-1` | `1` | `-0.3239999999` | `1.350031198e-13` |
| `1.2` | `1` | `6.890849771` | `-1` | `1` | `-0.225` | `3.730349363e-13` |
| `1` | `3` | `2.156515647` | `-1` | `9` | `-2.915999994` | `1.034727859e-13` |
| `1` | `2` | `3.37150071` | `1` | `4` | `-1.295999999` | `3.697042672e-14` |

**Table 18 (Package 411 — Modulated Single-Winding Evolution ($`\lambda = 1, \beta = 0.18, j = 2, N = 96`$) Showing Conserved Excess and Decomposition Redistribution (`mod`)).**
*Source: `packet_411/raw/data.json` (`mod`, `n = 96`). Audited ceilings: `grid D0` $`\le 2.221 \times 10^{-16}`$, `grid gap` $`\le 3.331 \times 10^{-16}`$, `grid variance` $`\le 3.123 \times 10^{-17}`$, `grid tail` $`\le 4.554 \times 10^{-17}`$, `grid I` $`\le 1.777 \times 10^{-15}`$. Total excess $`\mathcal{I}_{\mathrm{mf}} - 1 = 0.0648`$ is strictly conserved while migrating from $`(P_+ + P_-)/2`$ into $`\lambda^2\mathrm{Var}(d)`$ and $`(D_0^2 - W^2)/\lambda^2`$ with higher spatial harmonics bounded by $`2\lambda\sqrt{\varepsilon} \approx 0.5091`$.*

| $`\tau`$ | $`\mathcal{I}_{\mathrm{mf}}`$ | $`(P_+ + P_-)/2`$ | $`\lambda^2\mathrm{Var}(d)`$ | $`(D_0^2 - W^2)/\lambda^2`$ | Higher-Harmonic Tail |
|---:|---:|---:|---:|---:|---:|
| `0` | `1.0648` | `0.0648` | `0` | `0` | `0` |
| `0.25` | `1.0648` | `0.06355641859` | `0.0008220605628` | `0.0004215208457` | `0.003690163606` |
| `0.5` | `1.0648` | `0.0541060198` | `0.007004919814` | `0.003689060388` | `0.00785835109` |
| `0.75` | `1.0648` | `0.04378424726` | `0.01285812494` | `0.008157627795` | `0.006648254645` |
| `1` | `1.0648` | `0.04222724782` | `0.009747176876` | `0.01282557531` | `0.00593314534` |
| `1.25` | `1.0648` | `0.0408356657` | `0.002980001136` | `0.02098433317` | `0.01047316405` |
| `1.5` | `1.0648` | `0.03568380217` | `3.646636162e-05` | `0.02907973147` | `0.01594240688` |

**Table 19 (Package 411 — Equal-Budget $`(E, L, P, \mathbf{Q})`$ Clock-Detuning Roots Achieving Exact `3`- and `4`-Cycle Laboratory Return Across $`N = 64, 128`$ (`clocks`)).**
*Source: `packet_411/raw/data.json` (`clocks`). Audited ceilings: `ratio` $`\le 8.483 \times 10^{-13}`$, `sine` $`\le 5.329 \times 10^{-12}`$, `cosine` `0`, `velocity` `0`, `clock grid` $`\le 7.450 \times 10^{-15}`$.*

| Nodes $`N`$ | Target Cycles | Modulation $`\eta`$ | $`\lambda(\eta)`$ | $`2\mathbf{K}(\lambda^2)/\pi`$ | Endpoint $`\sin\theta`$ |
|---:|---:|---:|---:|---:|---:|
| `64` | `3` | `0.01830330114` | `0.9993526409` | `3` | `-5.416828749e-13` |
| `64` | `4` | `0.003803151664` | `0.9999720968` | `4` | `-5.328278589e-12` |
| `128` | `3` | `0.01830330114` | `0.9993526409` | `3` | `-5.416828749e-13` |
| `128` | `4` | `0.003803151664` | `0.9999720968` | `4` | `-5.328278589e-12` |

### 7.3 Tier III — Exclusions & Scope Boundaries (Package 411 `REJECTED.md`)

- **Uniform slices and lift parity are insufficient alone:** One uniform slice guarantees only time-reversal symmetry around itself, not return; lift parity `-1` misses `j = 1` vs. `j = 3`; positive excess (`I = 9` at `j = 3, λ = 1`) does not imply irreversible decay.
- **No mechanical-energy stability or open-volume localization:** Arbitrary excess can hide at vanishing $`C^0`$ velocity error; removing spatial periodicity destroys the global frame and Poincaré inequality (`OPEN-411.1`–`OPEN-411.5` in Table 27).

---

<a id="p412"></a>
## 8. Package 412: Open-Support Two-Current Persistence, Higher-Current Criterion, and Equal-Budget Complete Work Replacement

### 8.1 Tier I — Exact Continuum Theorems (Package 412 `WINDOW.md`, `CUT.md`, `REPLACE.md`, `SWAP.md`, `REJECTED.md`)

On the open $`x`$-axis over a uniform asymptotic rotor of rate $`0 < a < 1`$ ($`s = \sqrt{1 - a^2}`$, axis $`b`$), relative work $`w = h - s - a\,b\cdot(N \times \Pi)`$ splits as in Paper XCI (Package 345) into two nonnegative conserved currents $`w = w_0 + w_1`$, where $`w_0`$ is carried purely by the free characteristic invariants $`A(t + \sigma) = (1 + P)/h`$, $`B(t - \sigma) = (1 - P)/h`$ ($`A, B \equiv s`$ outside finite trains), and $`w_1 = a[q_* - b\cdot(N \times \Pi)]`$ obeys

```math
\frac{w_1\,dx - F_1\,dt}{a} = r\,dX - l\,dT, \qquad r = 1 - b\cdot(n \times n_T), \qquad l = b\cdot(n \times n_X), \qquad \lvert l\rvert \le r,
```

in conformal coordinates $`2dx = A\,d\xi - B\,d\zeta`$, $`2dT = C_A\,d\xi + C_B\,d\zeta`$, $`2dX = C_A\,d\xi - C_B\,d\zeta`$ ($`C_i = \sqrt{1 - i^2}`$, $`N = n(T, X)`$, $`\lvert n_T \pm n_X\rvert = 1`$). The oriented angle $`\phi`$ between $`e_+`$ and $`e_-`$ obeys $`\phi_{TT} - \phi_{XX} = -\sin\phi`$ ($`U = 1 - \cos\phi = 2\lvert n_X\rvert^2`$, $`v = \phi_T`$, $`p = \phi_X`$, $`\epsilon = (v^2 + p^2)/2 + U`$, $`\pi = -v p`$) together with the higher-order signed local conservation law

```math
d = 2\epsilon - \rho - 4\partial_X(\sin\phi\,p) = U(v^2 + 5p^2) + U^2 + \frac{v^4 + 6v^2 p^2 + p^4}{4} - 4p^2 - 4(v_X^2 + p_X^2), \qquad d_T + (j_d)_X = 0,
```

where $`\rho = \frac{1}{2}\sum_\pm(A_\pm^* + B_\pm^*)`$, $`A_\pm^* = (\partial_\pm v_\pm)^2 - v_\pm^4/4`$, $`B_\pm^* = \cos\phi\,v_\pm^2`$, $`j_d = 2\pi - j + 4\partial_T(\sin\phi\,p)`$, and on any moving open window $`I(T) = [u(T), z(T)]`$, $`\frac{d}{dT}\int_I d = -[j_d - X'_{\mathrm{edge}} d]_u^z`$.

**Theorem 8.1 (Corrected Frame Identity and Open-Support Two-Current Joint Concentration Criterion).**
1. *(Exact frame-derivative identity.)* For $`Z = (n_X,\, n \times n_T - b)`$, the corrected identity (resolving an excess $`u(1 - u)`$ term noted in `packet_412/CUT.md`) is exact:
   ```math
   \lvert Z\rvert^2 = 2r, \qquad \lvert Z_X\rvert^2 = \lvert n_{XX}\rvert^2 + \lvert n_{TX}\rvert^2 + \lvert n_X\rvert^2\lvert n_T\rvert^2 = \frac{\epsilon}{2}, \qquad \lvert Z_{XX}\rvert \le 2\sqrt{g} + 2\epsilon + 10\sqrt{\epsilon} \quad (g = v_X^2 + p_X^2).
   ```
2. *(Joint concentration from positive $`\int_I d`$ and necessary-and-sufficient criterion under $`\int_I d \ge -B`$.)* On any interval $`I`$ of length $`\ge 1`$ where $`\int_I \epsilon \le H`$ and $`\int_I d \ge D_* > 0`$, setting $`M = 6H + 5H^2`$, $`G_* = 5HM/2`$, $`C = 2\sqrt{G_*} + 2\sqrt{HM} + 10\sqrt{H}`$, $`A_* = \sqrt{D_*/(20H)}`$, and $`\ell = \min(1/2, A_*^2/(4C^2))`$, there exists a **single** short subinterval $`J \subset I`$ of length $`\ell`$ capturing both currents simultaneously:
   ```math
   \int_J \epsilon \ge \frac{A_*^2 \ell}{4}, \qquad \int_J r \ge \frac{A_*^2 \ell^3}{96}
   ```
   (transferable to laboratory time slices $`\lvert dT/dX\rvert \le \beta < 1`$ within radius $`\ell/[2(1 - \beta)]`$ by causal bounds $`\lvert l\rvert \le r, \lvert\pi\rvert \le \epsilon`$). More generally, when $`\int_I \epsilon \le H`$ and $`\int_I d \ge -B`$ ($`B \ge 0`$) hold uniformly over slices, weak slicewise persistence of a common short interval is **necessary and sufficient** for $`\inf_{\mathrm{slices}}\sup_I \epsilon > 0`$. Dropping the lower bound on $`\int d`$ fails via high-frequency ripples $`f = m^{-1}\chi(X)\sin mX`$ ($`\int_0^1 \epsilon \to 1`$, $`\int r = O(m^{-2}) \to 0`$, $`\int d \to -\infty`$), while a long tilted-rotor plateau has $`r > 0`$ with $`\epsilon = 0`$.

**Theorem 8.2 (Global-Integral Indeterminacy and Equal-Budget 100% Work-Label Replacement with Continuous Persistence).**
1. *(Shared positive $`\mathcal{D}`$ across bound/critical/splitting regimes and global-swap counterexample.)* On the exact zero-winding family of Paper LXXVII (Package 287), $`\phi = -4\arctan(g(T)\mathrm{sech}\,kX)`$ ($`g'' = (k^2 - 1)g`$, $`g(0) = 0, g'(0) = k > 0`$),
   ```math
   \mathcal{H} = \int \epsilon = 16k, \qquad \mathcal{P} = 0, \qquad \mathcal{D} = \int d = \frac{128 k^3}{3} > 0, \qquad \int r = \frac{4}{k}, \qquad \frac{\int_{-L}^L r\,dX}{4/k} = \frac{\tanh(kL)}{1 + g^2\mathrm{sech}^2(kL)}
   ```
   for **all** $`k > 0`$ ($`k < 1`$ periodic breather, $`k = 1`$ logarithmic separation, $`k > 1`$ ballistic splitting). Placing two smoothly cut-off non-overlapping launches ($`0 < k_1 < 1 < k_2`$) on the line and swapping their positions preserves $`N`$ and the **complete** initial 4D stress tensor pointwise plus the listed global integrals ($`E, P, \mathbf{Q}, W, \mathcal{H}, \mathcal{P}, \mathcal{D}, \int r`$), without requiring matched first moments. Work in $`[-L,L]`$ stays bounded below in one order. For any prescribed tolerance, choose $`S`$ sufficiently late and then the cutoff radius sufficiently large to make work in that window smaller than the tolerance in the other order.
2. *(Equal-budget 100% total-work replacement with unchanged inner labels and continuous overlap persistence.)* On the $`k < 1`$ breather, superposing two free characteristic trains $`A, B`$ of integral vector $`(h_i, g_i) = -2J(s, a)`$ ($`a J = 2\pi n`$, $`J > 4a/k`$, carrying total $`E = 2J, P = 0, \mathbf{Q} = -(4/k)b, W = 2J + 4a/k`$) leaves $`X = ax/s`$ unshifted on plateaus and advances $`T`$ by $`-2\pi n`$ per train. Comparing two equal-budget runs differing only in initial train placement (only $`A`$ crosses the window in run 1; both $`A`$ and $`B`$ cross symmetrically in run 2, with $`a\sqrt{1-k^2}\,\Delta t\in2\pi\mathbb Z`$ and $`aJ\sqrt{1-k^2}\in2\pi\mathbb Z`$) produces **identical initial and final local window data relative to the rotor** and identical inner-work $`w_1`$ label intervals, while shifting the cumulative total-work $`w`$ label interval by $`J > 4a/k`$ into a **100% disjoint interval** in run 1 vs. full return in run 2. Subdividing each train pair into $`M`$ compressed pairs bounds $`\lvert X - ax/s\rvert \le C_0/M`$ uniformly, proving that local organization ($`r > 0, \epsilon > 0`$) persists **continuously throughout the entire crossing**.

*Proof sketch:* Direct algebra yields $`d \le 10\epsilon^2 - 4g`$, the $`L^2`$-Sobolev bound on $`Z_{XX}`$, and the exact lower bounds on $`\int_J \epsilon, \int_J r`$. Finite-speed causal cones establish the swap counterexample, and exact characteristic coordinate shifts prove both plateau matching and continuous $`O(1/M)`$ localization during replacement. Full proofs are bundled in `packet_412/WINDOW.md`, `CUT.md`, `REPLACE.md`, and `SWAP.md`. $`\square`$

### 8.2 Tier II — Verified Numerical Certificates (Package 412 `packet_412/raw/data.json`, Tables 20–22)

**Table 20 (Package 412 — Conserved Open-Line Integrals and Window Share in $`[-3, 3]`$ Across $`k \in \{0.6, \sqrt{3}/2, 1, 1.4\}`$ and $`T = 0..12`$ (`n = 4096`, `rows`)).**
*Source: `packet_412/raw/data.json` (`rows`, `n = 4096`). Audited ceilings: `H` $`\le 7.106 \times 10^{-15}`$, `P` $`\le 1.777 \times 10^{-15}`$, `D` $`\le 4.264 \times 10^{-14}`$, `R` $`\le 1.777 \times 10^{-15}`$, `work` $`\le 2.576 \times 10^{-14}`$, `density` $`\le 5.685 \times 10^{-14}`$, `frame` $`\le 5.330 \times 10^{-15}`$, `bound` `0`, `l` `0`, `pi` `0`. All four $`k`$ values preserve $`\mathcal{D} = 128 k^3/3 > 0`$ to $`\le 4.264 \times 10^{-14}`$ while the $`[-3, 3]`$ work share oscillates near `0.90–0.99` for $`k < 1`$ and drops to `0.411` ($`k = 1`$) and `1.335e-07` ($`k = 1.4`$) by $`T = 12`$.*

| $`k`$ | $`T`$ | $`\mathcal{H}`$ | $`\mathcal{P}`$ | $`\mathcal{D}`$ | $`\int r\,dX`$ | Share in $`[-3, 3]`$ |
|---:|---:|---:|---:|---:|---:|---:|
| `0.6` | `0` | `9.6` | `0` | `9.216` | `6.666666667` | `0.9468060128` |
| `0.6` | `0.4` | `9.6` | `-2.220446049e-16` | `9.216` | `6.666666667` | `0.9413797887` |
| `0.6` | `1.1` | `9.6` | `0` | `9.216` | `6.666666667` | `0.9151388415` |
| `0.6` | `2.4` | `9.6` | `0` | `9.216` | `6.666666667` | `0.9004916705` |
| `0.6` | `6` | `9.6` | `-2.775557562e-17` | `9.216` | `6.666666667` | `0.8950661696` |
| `0.6` | `12` | `9.6` | `1.110223025e-16` | `9.216` | `6.666666667` | `0.9451328861` |
| `0.8660254038` | `0` | `13.85640646` | `0` | `27.71281292` | `4.618802154` | `0.9889853359` |
| `0.8660254038` | `0.4` | `13.85640646` | `0` | `27.71281292` | `4.618802154` | `0.9864264527` |
| `0.8660254038` | `1.1` | `13.85640646` | `0` | `27.71281292` | `4.618802154` | `0.9715404254` |
| `0.8660254038` | `2.4` | `13.85640646` | `2.220446049e-16` | `27.71281292` | `4.618802154` | `0.9355696897` |
| `0.8660254038` | `6` | `13.85640646` | `0` | `27.71281292` | `4.618802154` | `0.9876925606` |
| `0.8660254038` | `12` | `13.85640646` | `-4.440892099e-16` | `27.71281292` | `4.618802154` | `0.9839364897` |
| `1` | `0` | `16` | `0` | `42.66666667` | `4` | `0.9950547537` |
| `1` | `0.4` | `16` | `-4.440892099e-16` | `42.66666667` | `4` | `0.9934864698` |
| `1` | `1.1` | `16` | `0` | `42.66666667` | `4` | `0.9833160205` |
| `1` | `2.4` | `16` | `-4.440892099e-16` | `42.66666667` | `4` | `0.9415481057` |
| `1` | `6` | `16` | `0` | `42.66666667` | `4` | `0.734261654` |
| `1` | `12` | `16` | `1.110223025e-16` | `42.66666667` | `4` | `0.4110591604` |
| `1.4` | `0` | `22.4` | `0` | `117.0773333` | `2.857142857` | `0.9995503665` |
| `1.4` | `0.4` | `22.4` | `0` | `117.0773333` | `2.857142857` | `0.9992539065` |
| `1.4` | `1.1` | `22.4` | `-8.881784197e-16` | `117.0773333` | `2.857142857` | `0.9964644514` |
| `1.4` | `2.4` | `22.4` | `0` | `117.0773333` | `2.857142857` | `0.9522306994` |
| `1.4` | `6` | `22.4` | `1.776356839e-15` | `117.0773333` | `2.857142857` | `0.01676904696` |
| `1.4` | `12` | `22.4` | `0` | `117.0773333` | `2.857142857` | `1.335395454e-07` |

**Table 21 (Package 412 — Moving-Window ($`v_{\mathrm{edge}} = 0.17`$) Higher-Current Balance for $`\mathcal{D}`$ at $`T = 1.1, n = 128`$ (`edge`)).**
*Source: `packet_412/raw/data.json` (`edge`, `T = 1.1, n = 128`). Audited ceilings: `edge H 64` $`\le 9.585 \times 10^{-12}`$, `grid H` $`\le 2.132 \times 10^{-13}`$, `edge D 64` $`\le 4.029 \times 10^{-10}`$, `grid D` $`\le 1.848 \times 10^{-12}`$, `edge R 64` $`\le 1.239 \times 10^{-12}`$, `grid R` $`\le 3.287 \times 10^{-14}`$, `edge H 128` $`\le 1.281 \times 10^{-11}`$, `edge D 128` $`\le 9.755 \times 10^{-11}`$, `edge R 128` $`\le 3.626 \times 10^{-12}`$. Negative controls confirm mandatory moving-edge and flux-correction terms: omitting edge speed gives mismatch `omit_speed = 5.82640842`, and omitting the total-derivative flux correction gives mismatch `omit_correction = 14.14101564`.*

| $`k`$ | Window $`\mathcal{D}`$ | Time Rate | Flux Jump | Edge Advection | Residual |
|---:|---:|---:|---:|---:|---:|
| `0.6` | `11.40386817` | `-1.720632756` | `1.534638937` | `-0.1859938184` | `-1.00103259e-12` |
| `0.8660254038` | `33.61344582` | `-1.260546033` | `0.6804226919` | `-0.5801233416` | `1.715805276e-11` |
| `1` | `50.9586418` | `1.152902006` | `-1.84958805` | `-0.6966860441` | `3.999700571e-11` |
| `1.4` | `132.6710905` | `20.19009236` | `-19.79116414` | `0.3989282224` | `8.451755962e-11` |

**Table 22 (Package 412 — Equal-Budget Free-Train Work-Label Intervals on Plateau Window $`[-3, 3]`$ ($`k = \sqrt{3}/2, a = 0.8, s = 0.6, n = 128`$, `trains`)).**
*Source: `packet_412/raw/data.json` (`trains`, `n = 128`). Audited ceilings: `train h` $`\le 2.843 \times 10^{-14}`$, `train g` $`\le 7.106 \times 10^{-15}`$, `train free` $`\le 1.777 \times 10^{-14}`$, `train crossed` $`\le 1.777 \times 10^{-14}`$, `train energy` $`\le 2.310 \times 10^{-14}`$, `train momentum` $`\le 1.422 \times 10^{-14}`$, `train charge` $`\le 1.502 \times 10^{-14}`$, `train total` $`\le 2.132 \times 10^{-14}`$, `duration` $`\le 1.020 \times 10^{-13}`$, `stretch` $`\le 5.685 \times 10^{-14}`$, `phase` $`\le 6.395 \times 10^{-13}`$, `shift` $`\le 1.954 \times 10^{-14}`$, `inner` $`\le 2.132 \times 10^{-14}`$, `labels` $`\le 3.553 \times 10^{-14}`$. Total work $`W \approx 35.11096826`$, per-train work $`J = 5\pi \approx 15.70796327`$, window work `3.65434208`; after `1` passed train the new left total-work label `31.43627636` strictly exceeds the initial right label `19.38265517` (100% disjoint replacement), while inner-work $`w_1`$ labels return identically.*

| Trains Passed | $`w_1`$ Left | $`w_1`$ Right | $`w`$ Left | $`w`$ Right |
|---:|---:|---:|---:|---:|
| `0` | `0.02034982168` | `3.674691901` | `15.72831309` | `19.38265517` |
| `1` | `0.02034982168` | `3.674691901` | `31.43627636` | `35.09061844` |
| `2` | `0.02034982168` | `3.674691901` | `15.72831309` | `19.38265517` |

### 8.3 Tier III — Exclusions & Scope Boundaries (Package 412 `REJECTED.md`)

- **No single-worldline or global-budget guarantee:** Positive global $`\mathcal{D}`$ holds across splitting regimes and equal-budget swaps can empty any fixed window; local boundary fluxes must be tracked.
- **One-dimensional scope only:** Cumulative left-to-right label ordering, characteristic coordinates $`(T, X)`$, and the 1D $`H^1`$ embedding do not extend automatically to open 3D space (where the flat breather also has the transverse bending instability of Paper LXXVII / Package 288; `OPEN-412.1`–`OPEN-412.3` in Table 27).

---

<a id="p413"></a>
## 9. Package 413: Three-Dimensional Energy-Label Turning Without Colour Slip, Free-Wave Overlap Criterion, and Residual Transverse Displacement

### 9.1 Tier I — Exact Continuum Theorems (Package 413 `LOCAL.md`, `TURN.md`, `PAIR.md`, `AFTER.md`, `REJECTED.md`)

In open 3+1D Minkowski space above the quiet vacuum ($`e = h - 1`$, $`S = -G^\top\Pi`$, $`B_i = \frac{1}{2}\epsilon_{ijk} N\cdot(N_j \times N_k)`$, energy-label velocity $`v = S/e`$ where $`e > 0`$), recall from Paper XCII (Package 347) the exact local defect and label-colour transport identities:

```math
\delta = e^2 - \lvert S\rvert^2 - \lvert B\rvert^2 = h(\mathrm{tr}\,\Lambda - 2) \ge 0, \qquad (\partial_t + v\cdot\nabla)N = \frac{\Pi - V}{e}, \qquad \lvert\Pi - V\rvert^2 = \frac{\delta\,(\Pi\cdot V)}{h}.
```

At $`V \neq 0`$, $`\delta = 0`$ ($`\Lambda = I`$) is equivalent to zero colour change along energy labels (and zero side traction across colour fibres by Paper LXXXII / Package 309); if $`\delta = 0`$ on the base slice and colour never changes on labels inside the past cone, then $`\delta \equiv 0`$ throughout the cone.

**Theorem 9.1 (Exact Free-Wave Prediction Criterion, Quantitative $`L^2`$ Defect Bound, and 2D-vs.-3D Label-Turning Dichotomy).**
1. *(Exact free-wave criterion on a causal cone.)* Let $`N`$ be a smooth solution on a truncated unit-speed causal cone $`K`$ ($`0 \le t \le \tau`$) lying inside a valid conformal chart $`W`$ on $`S^2`$. Solving **two linear free wave equations** $`\Box L_1 = \Box L_2 = 0`$ ($`\Box = -\partial_t^2 + \Delta`$) from the initial data $`(L_1, \partial_t L_1)_0 = (W, W_t)_0`$ and $`(L_2, \partial_t L_2)_0 = (W^2, 2 W W_t)_0`$ predicts exact colour-on-label preservation across $`K`$ without solving the nonlinear PDE (for the converse $`R \equiv 0 \implies \delta \equiv 0`$, assuming the values of the free-wave candidate $`L_1`$ remain inside the valid conformal chart $`W`$):
   ```math
   \delta \equiv 0 \text{ in } K \quad\Longleftrightarrow\quad R \equiv L_1^2 - L_2 \equiv 0 \text{ in } K.
   ```
   Moreover, when $`\Lambda = I`$ on the base $`t = 0`$, for every smooth compact test weight $`\psi`$ inside $`K`$,
   ```math
   \left\lvert\int_K \psi R\right\rvert \le \lVert\psi\rVert_2\bigl(C_{W^2} + \lVert L_1 + W\rVert_\infty C_W\bigr)\left(\int_K \delta\right)^{1/2}, \qquad C_A = \left\lVert\sqrt{\mathrm{tr}\,\Lambda/h}\right\rVert_\infty\bigl(\tau\lVert dA\rVert_\infty\lVert\partial N\rVert_\infty + \tau^2\lVert\mathrm{Hess}\,A\rVert_\infty\bigr).
   ```
2. *(Instantaneous local ambiguity vs. full-stress history.)* At one point on one slice, fixing $`N`$, $`e = 1`$, $`S = (1/2, 0, 0)`$, and the direction of $`B`$ does **not** determine $`\delta`$ or the label-colour derivative: the rank-2 data $`(k^2, l^2) = (1, 3/4)`$ ($`B^2 = 3/4, \delta = 0`$, colour derivative `0`) and $`(1/2, 7/6)`$ ($`B^2 = 7/12, \delta = 1/6`$, colour derivative $`-e_1/(4\sqrt{2})`$) match all four inputs. Determining whether $`\delta = 0`$ instantaneously requires adding the scalar $`\lvert B\rvert^2`$ (whereas knowing the complete 4D stress tensor history on a connected rank-2 domain recovers $`N`$ up to global $`O(3)`$ as in §4).
3. *(2D straight-line rigidity vs. 3D curved label turning at $`\delta \equiv 0`$.)* Wherever $`\delta \equiv 0`$ on an open set with $`e > 0`$, setting $`b = B/e`$ ($`v \cdot b = 0, \lvert v\rvert^2 + \lvert b\rvert^2 = 1`$, $`T = e(v v^\top - b b^\top)`$) gives the exact MHD-like balance
   ```math
   (\partial_t + v\cdot\nabla)v = (b\cdot\nabla)b, \qquad (\partial_t + v\cdot\nabla)b = (b\cdot\nabla)v.
   ```
   In two active spatial dimensions ($`z`$-independent, rank `2`), $`b \parallel \hat z`$ forces $`(b\cdot\nabla)b = 0`$ so every energy label moves uniformly in a straight line. In three dimensions, the exact single-wave holomorphic solution $`W = x + i y - \lambda f(z - t)`$ ($`p = \lambda f'(z - t)`$) has $`v = (-p, 0, p^2)/(1 + p^2)`$, $`b = (p, 0, 1)/(1 + p^2)`$, producing **nonzero curved label acceleration** while keeping $`\delta \equiv 0`$ and zero colour change everywhere on its cone (returning labels to identical $`(x, y)`$ after the wave passes while shifting $`z`$ by $`\lambda^2\int f'^2`$).

**Theorem 9.2 (Compact 3D Colliding vs. Separating Pair, Forced Colour Slip, and Opposite-Sign Residual Transverse Label Displacement).**
Let $`F`$ be a smooth even bump on $`[-1, 1]`$ strictly decreasing on $`(0, 1)`$, set $`f(z) = F(z+3) - F(z+9)`$, $`g(z) = -F(z-3) + F(z-15)`$, and define the compact finite-energy 3D stereographic pair $`Z = \mu W`$ with smooth radial/axial cutoff $`\chi \equiv 1`$ on $`x^2 + y^2 \le 25^2, \lvert z\rvert \le 25`$ (vanishing by radius/height `30`):
```math
W_0 = \chi\bigl(x + i y - \lambda f(z) - \lambda g(z)\bigr), \qquad W_t\rvert_0 = \pm\lambda\chi\bigl(f'(z) - g'(z)\bigr).
```
1. *(Matched initial budgets and free-wave overlap separation.)* Both launches share identical pointwise initial $`(N, e, B, T_{ij})`$, equal finite total energy $`E`$, identical energy first moment, and zero total $`(P, J, \mathbf{Q})`$ (with reversed initial energy flux). On the truncated causal cone $`K`$ ($`0 \le t \le 18`$, base radius `21`), the separating launch (`−`) has non-overlapping waves, $`W \equiv L_1`$, and $`\delta \equiv 0`$ identically (zero colour change on every label), whereas the colliding launch (`+`) has
   ```math
   L_1^2 - L_2 = 2\lambda^2 f(z - t) g(z + t),
   ```
   forcing $`\delta > 0`$ and genuine label colour slip inside the past cone of every overlap point.
2. *(Residual transverse displacement and scale separation in the ordered limit.)* On $`K`$ for fixed small $`\lambda > 0`$ and sufficiently small $`\mu > 0`$, $`W = L_1 + O_{C^1}(\mu^2)`$, $`\delta = 64\mu^4 p^2 q^2 + O(\mu^6)`$, $`e = 4\mu^2 H + O(\mu^4)`$ ($`p = \lambda f'(z-t), q = \lambda g'(z+t), H = 1 + p^2 + q^2`$), and
   ```math
   (\partial_t + v\cdot\nabla)W = -\frac{2 p q(p - q)}{H} + O(\mu^2), \qquad z(t) + \lambda^2\left[\int_{ -\infty }^{z(t)-t} f'^2 + \int_{ -\infty }^{z(t)+t} g'^2\right] = \mathrm{const} + O_\lambda(\mu^2).
   ```
   Because $`\int f'^2 = \int g'^2`$, as $`\mu \downarrow 0`$ then $`\lambda \downarrow 0`$ at $`t = 18`$, the stationary field returns at leading order ($`W(18) = x + i y + O_\lambda(\mu^2)`$, physical $`N`$ change $`O(\mu^3)`$) and the net longitudinal label shift vanishes ($`z(18) - z_0 \to 0`$), whereas energy labels starting at $`(0, 0, z_0)`$ undergo a residual transverse shift
   ```math
   \Delta x = \Delta_{\mathrm{label}}\mathrm{Re}\,W = \lambda^3 C(z_0) + O(\lambda^5) + O_\lambda(\mu^2), \qquad C(z_0) = -2\int_0^{18} f'(z_0 - t)g'(z_0 + t)\bigl[f'(z_0 - t) - g'(z_0 + t)\bigr]\,dt,
   ```
   which is strictly negative on $`(1/2, 1)`$, strictly positive on $`(-1, -1/2)`$, and vanishes at $`z_0 = 0`$ (even though $`L_1^2 - L_2 = -2\lambda^2`$ is maximal there!), with physical $`S^2`$ colour change $`O(\mu\lambda^3)`$.

*Proof sketch:* For any harmonic $`A`$ on $`S^2`$, $`\Box A(N) = -\partial_\mu[dA(\Lambda - I)\partial^\mu N] - \mathrm{Hess}_{S^2}A:(\Lambda - I)`$, which yields both the equivalence $`\delta \equiv 0 \iff L_1^2 - L_2 \equiv 0`$ (via $`\partial L_1 \cdot \partial L_1 = 0 \implies M = (1 + c)I`$ and hyperbolic uniqueness) and the $`L^2`$ energy-test bound using $`\lvert\Lambda - I\rvert_F^2 = (\mathrm{tr}\,\Lambda)\delta/h`$. Differentiating the first integral for $`z(t)`$ gives $`H\dot z = p^2 - q^2`$, and sign analysis on $`u + b = 2z_0 > 1`$ proves $`C(z_0) < 0`$ on $`(1/2, 1)`$. Full proofs are bundled in `packet_413/LOCAL.md`, `TURN.md`, `PAIR.md`, and `AFTER.md`. $`\square`$

### 9.2 Tier II — Verified Numerical Certificates (Package 413 `packet_413/raw/data.json`, Tables 23–26)

**Table 23 (Package 413 — Local 4D Determinant Jet Verification at $`p = 0.5`$ Across $`q \in \{0, -0.25, 0.25i, 0.5\}`$ and $`\mu \in \{0.08, 0.02, 0.005\}`$ (`jets`)).**
*Source: `packet_413/raw/data.json` (`jets`). Audited ceilings: `det` $`\le 2.221 \times 10^{-16}`$, `metric` $`\le 4.441 \times 10^{-16}`$, `delta` $`\le 1.085 \times 10^{-19}`$, `area` `0`, `orthogonal` $`\le 4.066 \times 10^{-20}`$, `scale` $`\le 3.082 \times 10^{-3}`$, `delta scale` $`\le 1.478 \times 10^{-1}`$, `change scale` $`\le 2.544 \times 10^{-3}`$, `solo` $`\le 2.773 \times 10^{-13}`$, `solo delta` $`\le 2.771 \times 10^{-11}`$, `delta fine` $`\le 6.000 \times 10^{-4}`$, `change fine` $`\le 1.012 \times 10^{-5}`$. At $`q = 0`$ (single wave), $`\delta/\mu^4`$ vanishes analytically (`-2.77e-11` numerical cancellation at $`\mu = 0.005`$) and label colour rate vanishes; at $`p = q = 0.5`$, $`\delta/\mu^4 \to 4`$ while instantaneous $`(\partial_t + v\cdot\nabla)W = 0`$ because $`V = 0`$ there.*

| $`\mathrm{Re}\,q`$ | $`\mathrm{Im}\,q`$ | $`\mu`$ | $`D`$ | $`\delta/\mu^4`$ | $`\mathrm{Re}\,\dot W_{\mathrm{label}}`$ | $`\mathrm{Im}\,\dot W_{\mathrm{label}}`$ |
|---:|---:|---:|---:|---:|---:|---:|
| `0` | `0` | `0.08` | `1.05185536` | `3.917527381e-13` | `3.941291737e-15` | `0` |
| `0` | `0` | `0.02` | `1.00320256` | `4.499862532e-14` | `3.330669074e-16` | `0` |
| `0` | `0` | `0.005` | `1.00020001` | `-2.770856529e-11` | `-2.772226892e-13` | `0` |
| `-0.25` | `0` | `0.08` | `1.03872768` | `0.9951216716` | `0.1403139249` | `0` |
| `-0.25` | `0` | `0.02` | `1.00240128` | `0.9996996809` | `0.142695426` | `0` |
| `-0.25` | `0` | `0.005` | `1.000150005` | `0.9999812488` | `0.1428470245` | `0` |
| `0` | `0.25` | `0.08` | `1.0518144` | `0.9826924432` | `0.04669311118` | `-0.09295186363` |
| `0` | `0.25` | `0.02` | `1.0032024` | `0.9989011589` | `0.04756015963` | `-0.09509184013` |
| `0` | `0.25` | `0.005` | `1.000200009` | `0.9999312545` | `0.04761536308` | `-0.09522894081` |
| `0.5` | `0` | `0.08` | `1.07811072` | `3.852226462` | `0` | `0` |
| `0.5` | `0` | `0.02` | `1.00480512` | `3.99042362` | `0` | `0` |
| `0.5` | `0` | `0.005` | `1.00030002` | `3.999400092` | `0` | `0` |

**Table 24 (Package 413 — Exact Single-Wave 3D Label-Turning Acceleration and Balance Residuals at $`u \in \{-0.6, 0, 0.6\}`$ (`turns`)).**
*Source: `packet_413/raw/data.json` (`turns`). Audited ceilings: `turn` $`\le 9.507 \times 10^{-14}`$, `turn grid` $`\le 1.377 \times 10^{-9}`$. All three positions verify nonzero 3D label acceleration (`0.3929438725` at $`u = \pm 0.6`$, `0.2` at $`u = 0`$) satisfying $`(\partial_t + v\cdot\nabla)v = (b\cdot\nabla)b`$ and $`(\partial_t + v\cdot\nabla)b = (b\cdot\nabla)v`$ with exact $`\delta \equiv 0`$ and zero colour slip.*

| Argument $`u`$ | FD Step $`h`$ | Acceleration $`\lvert \dot v\rvert`$ | $`v`$-Balance Residual | $`b`$-Balance Residual |
|---:|---:|---:|---:|---:|
| `-0.6` | `0.002` | `0.3929438738` | `1.645905634e-14` | `1.645905634e-14` |
| `-0.6` | `0.001` | `0.3929438725` | `9.506284648e-14` | `9.506284648e-14` |
| `0` | `0.002` | `0.2` | `0` | `0` |
| `0` | `0.001` | `0.2` | `2.775557562e-14` | `2.775557562e-14` |
| `0.6` | `0.002` | `0.3929438738` | `1.293409824e-14` | `1.293409824e-14` |
| `0.6` | `0.001` | `0.3929438725` | `5.062616992e-14` | `5.062616992e-14` |

**Table 25 (Package 413 — Free-Wave Overlap Residual at $`t = 3, \lambda = 1`$ and Transverse-Shift Coefficient $`C(z_0)`$ Across $`z_0 \in \{-0.75, 0, 0.75\}`$ (`rows`)).**
*Source: `packet_413/raw/data.json` (`rows`). Audited ceilings: `single norm grid` $`\le 2.079 \times 10^{-13}`$, `C grid` $`\le 8.349 \times 10^{-14}`$, `product` $`\le 5.552 \times 10^{-17}`$, `opposite` `0`. The centre $`z_0 = 0`$ attains maximal overlap residual `-2` yet exact zero $`C(0) = 0`$, whereas $`z_0 = \mp 0.75`$ carry exact opposite shifts $`\pm 8.311108422`$.*

| $`z_0`$ | $`\mathrm{Re}(L_1^2 - L_2)/\lambda^2`$ ($`t = 3`$) | $`C(z_0)`$ (`64` GL Nodes) | $`C(z_0)`$ (`128` GL Nodes) |
|---:|---:|---:|---:|
| `-0.75` | `-0.152852574` | `8.311108422` | `8.311108422` |
| `0` | `-2` | `0` | `0` |
| `0.75` | `-0.152852574` | `-8.311108422` | `-8.311108422` |

**Table 26 (Package 413 — Limiting Energy-Label Tracking at $`t = 18, N = 5760`$ Across $`z_0, \mathrm{mode}, \lambda`$ (`rows`)).**
*Source: `packet_413/raw/data.json` (`rows`, `steps = 5760`). Audited ceilings: `longitudinal` $`\le 7.448 \times 10^{-11}`$, `shift vs color` $`\le 2.409 \times 10^{-12}`$, `scaled grid` $`\le 2.251 \times 10^{-8}`$, `coefficient` $`\le 3.487 \times 10^{-2}`$, `relative fine` $`\le 3.508 \times 10^{-4}`$, `zero x` $`\le 1.698 \times 10^{-14}`$, `zero color` `0`. Single-wave passage (`one`) shifts $`\Delta z \approx 0.06052923539`$ with zero $`\Delta x`$ and zero colour change; colliding waves (`both`) cancel $`\Delta z`$ identically while shifting neighbouring labels transversely by $`\Delta x/\lambda^3 \approx \pm 8.31402381`$ at $`\lambda = 0.0125`$ (within `< 0.036%` of $`\pm 8.311108422`$; last halving improves error by `3.79x`).*

| $`z_0`$ | Mode | $`\lambda`$ | $`\Delta z`$ | $`\Delta x`$ | $`\Delta x/\lambda^3`$ | $`\Delta\mathrm{Re}\,W/\lambda^3`$ |
|---:|---|---:|---:|---:|---:|---:|
| `-0.75` | `both` | `0.1` | `-7.882583475e-15` | `0.00833274801` | `8.33274801` | `8.332748009` |
| `-0.75` | `both` | `0.05` | `-4.440892099e-16` | `0.001043246771` | `8.34597417` | `8.345974169` |
| `-0.75` | `both` | `0.025` | `-3.330669074e-16` | `0.000130033626` | `8.322152064` | `8.322152062` |
| `-0.75` | `both` | `0.0125` | `-1.110223025e-16` | `1.623832775e-05` | `8.31402381` | `8.314023809` |
| `-0.75` | `one` | `0.1` | `0.06052923539` | `1.367001862e-17` | `1.367001862e-14` | `0` |
| `-0.75` | `out` | `0.1` | `0` | `0` | `0` | `0` |
| `0` | `both` | `0.1` | `2.964601872e-17` | `-2.214527633e-16` | `-2.214527633e-13` | `0` |
| `0` | `both` | `0.05` | `-4.659540182e-18` | `1.372218537e-16` | `1.09777483e-12` | `0` |
| `0` | `both` | `0.025` | `1.716124128e-18` | `-2.749602122e-17` | `-1.759745358e-12` | `0` |
| `0` | `both` | `0.0125` | `-2.548075054e-19` | `8.705763848e-19` | `4.45735109e-13` | `0` |
| `0` | `one` | `0.1` | `0.06052923539` | `5.384336424e-18` | `5.384336424e-15` | `0` |
| `0` | `out` | `0.1` | `0` | `0` | `0` | `0` |
| `0.75` | `both` | `0.1` | `7.105427358e-15` | `-0.00833274801` | `-8.33274801` | `-8.332748009` |
| `0.75` | `both` | `0.05` | `8.881784197e-16` | `-0.001043246771` | `-8.34597417` | `-8.345974169` |
| `0.75` | `both` | `0.025` | `-2.220446049e-16` | `-0.000130033626` | `-8.322152064` | `-8.322152062` |
| `0.75` | `both` | `0.0125` | `1.110223025e-16` | `-1.623832775e-05` | `-8.31402381` | `-8.314023809` |
| `0.75` | `one` | `0.1` | `0.06052923539` | `5.025218346e-17` | `5.025218346e-14` | `0` |
| `0.75` | `out` | `0.1` | `0` | `0` | `0` | `0` |

### 9.3 Tier III — Exclusions & Scope Boundaries (Package 413 `REJECTED.md`)

- **Curved turning does not force colour slip, and $`\delta = 0`$ at $`t = 0`$ does not persist:** Exact 3D single-wave turning keeps $`\delta \equiv 0`$, whereas colliding zero-defect inputs break $`\delta = 0`$ inside the causal cone.
- **Zero shift at a point does not mean no reorganization, and label displacement does not imply permanent field memory:** $`C(0) = 0`$ misses opposite shifts at $`z_0 = \pm 0.75`$, and stationary field changes scale as $`O(\mu^3)`$ vs. $`O(\mu\lambda^3)`$ on moving labels; no finite-amplitude threshold for $`\mu`$ or permanent post-cutoff remnant is proved (`OPEN-413.1`–`OPEN-413.4` in Table 27).

---

## 10. Unified Synthesis Across Packages 406–413

Across eight consecutive sealed pure-PDE packages inside the unmodified potential-free root action $`\mathcal{L}_0 = 1 - \sqrt{D}`$, a coherent structural picture emerges separating **mechanical currents and coordinate markers** from **intrinsic internal $`S^2`$ field organization**:

1. **Short-time response vs. full-cycle stability on periodic strips (§§2, 3, 7):** Continuing Paper CI §9 (Package 405), Package 406 proves that while single-mode half-period symmetry locks spacing identically ($`\mathcal{F} \equiv 0`$) and for the zero-latitude preparation at $`\lambda=0`$ the two values of $`S_{tt}(0)`$ coincide, giving $`\mathcal F=O(t^4)`$, prepared internal velocity toward the meridian ($`\sigma = -1`$) with the flat-centre displacement reverses both energy-centre and geometric-centre restoring forces on a short window with ratio $`T_g/T_* = \sqrt{1 + k^2}/2`$. Yet Package 407 proves that at $`k = 0`$ full-cycle meridional return is strictly neutral inside the meridian and exponentially unstable normal to it ($`\mathcal{I}_{\mathrm{Fl}} = 2\pi`$), admitting exact hidden escapes with identical $`(h, P, S)`$ that collapse simultaneously to one colour before inverting, while $`k > 0`$ admits finite-interval normal growth near static equilibrium (index $`>2\pi`$ for periods sufficiently close to $`2\pi/\Omega`$). Package 411 resolves what actually survives colour collapse at $`k = 0`$: the regular moving frames $`(n, e_\pm, r_\pm)`$ under the positivity, equal-winding and zero-charge assumptions of Theorem 7.1 define a conserved floor $`\mathcal{I}_{\mathrm{mf}} \ge 1`$ whose minimum $`\mathcal{I}_{\mathrm{mf}} = 1`$ unifies oscillatory return, the Package 407 separatrix, and full rotation, cleanly separating **lost geometric readout** (uniform slice), **lost return timing** (equal-budget clock detuning at fixed $`\mathcal{I}_{\mathrm{mf}} = 1`$), and **genuine structural deformation** ($`\mathcal{I}_{\mathrm{mf}} > 1`$).
2. **What the full 4D stress tensor sees — and what it misses (§§4, 5, 6):** Package 408 proves that the full 4D stress tensor $`T^{ab}`$ algebraically recovers the exact Gram matrix $`G_{ab}`$, locking $`N`$ up to global $`O(3)`$ on rank-2 and non-null rank-1 domains, yet leaving signed geodesic curvature $`\kappa`$ free on null rank-1 waves ($`X = 0`$) and independent relative rotations free across flat junctions — exposed explicitly by neutral `ACACCACA` trains distinguished by intrinsic counter-propagating parallel-transport holonomy $`\chi`$. Packages 409–410 show that once two separated pulses carrying identical pointwise initial 4D stress tensors collide at small transverse twist $`k > 0`$, their hidden relative orientation drives a hierarchy of distinct post-collision mechanical signatures: a sign-changing $`O(k^2)`$ distance shift ($`\Delta d_H = -k^2 B C/(2E_0)+O(k^4)`$, impossible without internal profile deformation), an $`O(k^4)`$ shape-induced speed deficit ($`\Delta\dot d_H = 2 k^4 J/E_0+O(k^6)`$) whose leading coefficient flips sign for the tuned reversed profiles at equal leading shift, and a pure nonlinear $`O(k^6)`$ tensile gap stress ($`S_+ = -\frac{1}{2}k^6 Z_g^2+O(k^8)`$ for the mirror-doubled example) — while exact nonperturbative stress bounds prove convex separation for the odd branch and an $`\Omega(1/k^2)`$ minimum expansion barrier for the even branch at fixed preparation with outgoing speed tending to one.
3. **Open-support persistence, complete work replacement, and 3D transverse colour slip (§§8, 9):** Leaving spatial periodicity behind, Package 412 establishes on the open 1+1D rotor background a local two-current concentration criterion ($`\lvert I\rvert\ge1,\ \int_I \epsilon \le H, \int_I d \ge D_* > 0 \implies`$ common short interval capturing both $`\epsilon`$ and $`r`$) and constructs an exact equal-budget demonstration in which total work $`w`$ labels undergo 100% disjoint replacement while inner-work $`w_1`$ labels return and local organization persists continuously throughout the crossing. Finally, Package 413 opens all three spatial dimensions above the quiet vacuum, proving that two linear free wave equations ($`L_1^2 - L_2 \equiv 0`$) exactly predict colour-on-label preservation ($`\delta \equiv 0`$) on truncated cones satisfying the chart hypotheses of Theorem 9.1, separating 2D straight-line rigidity from exact 3D curved turning without colour slip, and demonstrating on a compact finite-energy 3D collision pair that encounters with vanishing limiting longitudinal shift leave strictly opposite residual transverse displacements ($`\Delta x \sim \lambda^3 C(z_0)`$) on neighbouring energy labels even as the stationary field returns at leading order.
4. **Honest remaining boundary:** Across all eight packages, **no** unconditional 3D self-trapped or permanently bound localized state is claimed: every periodic strip imposes spatial periodicity, the odd collision branch cannot stop after separation starts, the even branch has only a lower bound on expansion before a possible turnaround (§6), and the 3D label-slip theorem of §9 holds on a fixed causal cone prior to cutoff arrival in the ordered small-amplitude limit. All `32` unresolved mathematical questions are recorded explicitly in Table 27.

---

## 11. Tier III — Unified `32`-Item `OPEN` Ledger (Packages 406–413)

Every unresolved pure-PDE question from `packet_406..413/OPEN.md` is preserved verbatim in scope and polarity (`4 + 4 + 4 + 4 + 4 + 5 + 3 + 4 = 32` items total):

**Table 27 (Unified `32`-Item `OPEN` Ledger Across Packages `406–413`).**

| Open ID | Pkg | Unresolved Pure-PDE Problem | Archive Source | Status |
|---|---:|---|---|---|
| `OPEN-406.1` | 406 | For zero initial latitude $`v(0,x) \equiv 0`$ at $`\lambda = 0`$, the boundary pressure difference vanishes through third order in $`t`$; determine whether the full PDE preserves an even higher-order cancellation or identify the leading nonvanishing term breaking it. | `packet_406/OPEN.md` | OPEN |
| `OPEN-406.2` | 406 | Determine whether the small initial restoring force ($`\lambda \ll 1`$) and velocity-compression preparation coupling can be removed; for $`\lambda = O(1)`$ with equal internal velocity before and after spacing change, reversal coefficients remain undetermined. | `packet_406/OPEN.md` | OPEN |
| `OPEN-406.3` | 406 | Beyond the short-time reversal window, compare accumulated spacing change against polar-approach motion on the Paper CI §9 growth timescale and determine whether either geometric centre can cease to be a simple zero before a subsequent turnaround. | `packet_406/OPEN.md` | OPEN |
| `OPEN-406.4` | 406 | Determine whether an early direction-sensitive reversal analogue exists for an open transverse cross-section and free (non-reflection) cuts where relative energy fluxes are nonzero and individual half-cell energies are no longer separately conserved. | `packet_406/OPEN.md` | OPEN |
| `OPEN-407.1` | 407 | Determine whether a genuine smooth periodic meridional orbit near $`\Theta`$ with period close to $`2\pi/\Omega`$ exists at fixed $`k > 0`$ (Theorem 3.2 rules out its linear stability in the wider class if it exists, but resonance control for existence remains open). | `packet_407/OPEN.md` | OPEN |
| `OPEN-407.2` | 407 | At fixed nonzero twist $`k > 0`$, determine the timescale on which longitudinal flux and spacing differences become substantial after freeing the internal form (the finite-cycle bridge fixes $`j`$ first and then takes $`k \downarrow 0`$, not $`j \to \infty`$ at fixed $`k`$). | `packet_407/OPEN.md` | OPEN |
| `OPEN-407.3` | 407 | Determine the nonlinear post-collapse fate after the first near-uniform slice at $`k > 0`$ (at $`k = 0`$ the exact solution transitions between two meridian orientations, without proving persistence of that transition at long times or under general 3D symmetry breaking). | `packet_407/OPEN.md` | OPEN |
| `OPEN-407.4` | 407 | Determine whether an alternative periodic or open-axis support admits simultaneous boundedness in both longitudinal and normal channels (zero spectral index alone does not exclude Jordan growth, and opening the $`x`$-axis removes the periodic return argument). | `packet_407/OPEN.md` | OPEN |
| `OPEN-408.1` | 408 | Determine whether the full 4D stress-tensor history over a full period suffices for global reconstruction when two counter-propagating directions remain active yet rank `2` drops intermittently (extending relative orientation across components where rank drops is not resolved by local isometry alone). | `packet_408/OPEN.md` | OPEN |
| `OPEN-408.2` | 408 | Determine whether an unprepared loss of relative orientation alignment can arise dynamically between two co-tracked regions sharing identical full stress tensor and zero net momentum (unidirectional null trains test observability under block replacement only). | `packet_408/OPEN.md` | OPEN |
| `OPEN-408.3` | 408 | Determine what survives of the intrinsic parallel-transport probe readout $`\cos(6\chi)`$ vs. `1` at finite probe amplitude where the probe backreacts nonlinearly on the carrier map (currently proved only in first variation over a fixed finite passage window). | `packet_408/OPEN.md` | OPEN |
| `OPEN-408.4` | 408 | Determine what boundary control is required when localizing in both transverse directions with finite total 3D work (open-volume self-confinement does not follow from 1+1D null trains). | `packet_408/OPEN.md` | OPEN |
| `OPEN-409.1` | 409 | Determine the leading nonzero late-time relative velocity difference and inter-pulse wake at fixed finite twist $`k > 0`$ (vanishing of the $`O(k^2)`$ post-collision velocity difference after direct passage does not settle fixed-$`k`$ long-time asymptotics). | `packet_409/OPEN.md` | OPEN |
| `OPEN-409.2` | 409 | Determine whether a nontrivial collision family achieves simultaneous vanishing of both position shift and shape distortion together with dynamic recovery after a small perturbation (the condition $`B = C = 0`$ cancels only the $`O(k^2)`$ outgoing difference). | `packet_409/OPEN.md` | OPEN |
| `OPEN-409.3` | 409 | Determine how the post-collision delay and shape obstruction change under arbitrary relative internal rotation angles and with both $`S^2`$ polarizations active during the encounter (the $`k = 0`$ obstruction persists, while the $`O(k^2)`$ formulas rely on a shared meridian and reflection). | `packet_409/OPEN.md` | OPEN |
| `OPEN-409.4` | 409 | Determine what relative exchange survives when both transverse directions are opened without prescribed $`y`$-periodicity (finite work per unit transverse area does not establish 3D localization). | `packet_409/OPEN.md` | OPEN |
| `OPEN-410.1` | 410 | Determine the evolution of the post-collision gap on timescales of order $`O(1/k)`$ or $`O(1/k^2)`$ when the leading gap field itself varies nonlinearly (constant $`O(k^6)`$ tensile stress cannot be integrated to arbitrarily late times). | `packet_410/OPEN.md` | OPEN |
| `OPEN-410.2` | 410 | Determine the long-time half-cell impulse of the even (`+`) branch after removing linear wakes, including whether shape recovery or genuine dependence of force on an independent spacing perturbation occurs (the ratio $`-\Delta\ddot d_H/\Delta d_H`$ is not a distance derivative). | `packet_410/OPEN.md` | OPEN |
| `OPEN-410.3` | 410 | Determine what survives of the tensile stress sign when releasing the second $`S^2`$ polarization and dropping the midpoint reflection symmetry fixing $`x = 0`$ (requiring impulse balance with relative flux through a moving cut). | `packet_410/OPEN.md` | OPEN |
| `OPEN-410.4` | 410 | Determine whether separating total-work centres in the open-axis meridional class can leave behind a small self-contained central remnant, and determine the lateral flux budget when the transverse cross-section is opened. | `packet_410/OPEN.md` | OPEN |
| `OPEN-411.1` | 411 | Determine which moving-frame bounds survive once transverse spatial dependence is restored (the transport of two unit directions and the circular Poincaré inequality are strictly 1+1D; no 3+1D analogue of $`\mathcal{I}_{\mathrm{mf}}`$ is established). | `packet_411/OPEN.md` | OPEN |
| `OPEN-411.2` | 411 | When characteristic speeds $`b_\pm > 0`$ have unequal nonzero integral windings (so $`X, \tau`$ close with a time shift), determine whether an equally sharp conserved organization floor exists, and treat points where either $`b_\pm`$ vanishes. | `packet_411/OPEN.md` | OPEN |
| `OPEN-411.3` | 411 | At small positive excess $`\mathcal{I}_{\mathrm{mf}} - 1 > 0`$ with $`\mathbf{Q} = 0`$, determine how typical a second full uniform slice is (shape bounds and consequences of two uniform slices are proved, but existence of recurrences for general small modulations remains open). | `packet_411/OPEN.md` | OPEN |
| `OPEN-411.4` | 411 | Classify which inter-slice angles between two full uniform slices $`c_0, c_1 \in S^2`$ are realized by exact smooth solutions beyond $`c_1 = \pm c_0`$ (the conditional rotation product $`R_1 R_0`$ does not settle existence for general angles). | `packet_411/OPEN.md` | OPEN |
| `OPEN-411.5` | 411 | Determine what boundary flux and exterior-data controls are required on a finite open region undergoing exchange (periodic-strip control does not imply a stable localized body). | `packet_411/OPEN.md` | OPEN |
| `OPEN-412.1` | 412 | Determine whether an initial-data condition at zero angle winding guarantees a single continuous worldtube of common short intervals $`J(T)`$ with bounded width and small exterior work (current bounds guarantee existence of $`J`$ on each slice, while two-front splitting directly prevents single-tube mass transport). | `packet_412/OPEN.md` | OPEN |
| `OPEN-412.2` | 412 | Determine whether complete replacement of **both** inner-work $`r`$ labels and angular $`\epsilon`$ labels inside a single bounded window with persistent local concentration is possible without an externally prepared incoming train chain (on the full line at finite work, unbounded one-way replacements of fixed mass require label reuse). | `packet_412/OPEN.md` | OPEN |
| `OPEN-412.3` | 412 | Determine what survives of the local frame identity $`2\lvert Z_X\rvert^2 = \epsilon`$ and joint concentration bound under transverse exchange in 3D, including the nonlinear post-linear fate of the transverse breather bending instability of Paper LXXVII. | `packet_412/OPEN.md` | OPEN |
| `OPEN-413.1` | 413 | Determine the duration and magnitude of the residual 3D label displacement at fixed nonzero amplitudes $`(\mu, \lambda)`$ after signals from the outer cutoff boundary arrive (the verified cone horizon $`t = 18`$ strictly precedes cutoff arrival, and moving the cutoff alters initial data). | `packet_413/OPEN.md` | OPEN |
| `OPEN-413.2` | 413 | Establish a non-asymptotic lower bound for finite colour change along a single energy-label trajectory during a 3D encounter, controlling possible cancellation over subsequent passes and providing effective quantitative error bounds for the double-asymptotic $`\lambda^3 C(z_0)`$ formula. | `packet_413/OPEN.md` | OPEN |
| `OPEN-413.3` | 413 | Determine what residual signature of a 3D label-slip encounter can be read out by a new independent free probe without recording the prior velocity history $`v(t, x)`$ (energy-label displacement alone does not create an independent local state variable). | `packet_413/OPEN.md` | OPEN |
| `OPEN-413.4` | 413 | Formulate a chart-independent multi-patch version of the free-wave criterion $`L_1^2 - L_2 \equiv 0`$ without a priori control of a single conformal chart deep inside the cone, and classify all open-3D solutions maintaining $`\delta \equiv 0`$ globally. | `packet_413/OPEN.md` | OPEN |

---
