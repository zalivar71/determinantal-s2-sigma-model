# Study CIV

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. Local notation, section and equation numbers belong to this study. Verify the action and the exterior in each argument. The common starting point is [A–C](../base/CORE.md). References to original tables and computations describe the source edition. A missing line is marked below.

## 1. Model Setup, Provenance, and Epistemological Framework

### 1.1 Unmodified Pure-Root Action and Exact Conserved Currents

We study smooth classical maps $`N : \mathcal{M} \to S^2 \subset \mathbb{R}^3`$ ($`\lvert N\rvert = 1`$) on flat Minkowski spacetime $`(\mathbb{R}^{1,3}, \eta)`$ with signature $`(-, +, +, +)`$ — in open three-dimensional space in §§2–7 (with exact one-dimensional planar symmetry treated solely as a contrast control in §2, and an excised-center exterior static solution treated solely as a boundary-necessity counterexample in §4) and on open straight static columns in §§8–9 (compactly cut off outside the finite causal cone in §8; infinite along $`z`$ with finite excess work in §9) — governed by the unmodified, potential-free determinantal root action at $`\alpha = 0`$:

```math
\mathcal{L}_0(N, \partial N) = 1 - \sqrt{D}, \qquad D = -\det(g_{\mu\nu}) > 0, \qquad g_{\mu\nu} = \eta_{\mu\nu} + \partial_\mu N \cdot \partial_\nu N.
```

In any local orthonormal frame of $`T_{N(t,x)} S^2`$, writing $`V = N_t`$, spatial gradient matrix $`G = (N_x, N_y, N_z)`$, spatial pullback $`C = I_2 + G G^\top`$, spacetime pullback $`M = C - V V^\top`$, $`\sqrt{D} = \sqrt{\det M} > 0`$, and $`\Lambda = \sqrt{D}\,M^{-1}`$ ($`\det\Lambda = 1`$), the canonical momentum, total Hamiltonian density $`h`$, vacuum-subtracted energy (work) density $`e`$, momentum/energy flux $`S`$, conjugate spatial flux $`L_i`$, spatial stress $`T_{ij}`$, spatial area form $`\mathcal{F}_{ij}`$, and internal $`SO(3)`$ Noether current $`\mathbf{J}^\mu`$ satisfy

```math
\Pi = \Lambda V, \qquad h = 1 + e = \sqrt{\det C + \Pi^\top C \Pi}, \qquad V = \frac{C\Pi}{h}, \qquad \sqrt{D} = \frac{\det C}{h}, \qquad S_i = -\Pi\cdot G_i,
```

```math
L_i = \frac{(\mathrm{adj}\,C + \Pi\Pi^\top)G_i}{h}, \qquad T^{\mu\nu} = \eta^{\mu\nu} - \sqrt{D}\,g^{\mu\nu}, \qquad \mathbf{J}^\mu = -\sqrt{D}\,g^{\mu\nu}\,N\times \partial_\nu N, \qquad \partial_\mu T^{\mu\nu} = 0, \qquad \partial_\mu \mathbf{J}^\mu = 0.
```

**Normalization and symbol-disambiguation notice across §§2–9:** Because Packages `422–429` treat radial equatorial releases (§2), radial two-direction turning (§3), global radial means (§4), azimuthal sector rings (§5), local strip compression (§6), closed colour-transport tubes (§7), and static degree-1 and degree-2 columns (§§8–9), every local symbol reused across sections ($`a, b, c, d, f, g, h, k, l, m, n, p, q, s, u, v, w, x, y, z, A, B, C, D, E, F, G, H, I, J, K, L, M, P, Q, R, S, T, U, V, W, X, Y, Z, \beta, \delta, \epsilon, \eta, \theta, \lambda, \xi, \rho, \sigma, \tau, \phi, \psi, \Phi, \Theta`$) is declared explicitly at the opening of each section without cross-section collision.

### 1.2 Sealed Provenance, Curated Archive, and 100% Pure-Stdlib Verification Scope

This monograph is the series' eighth **eight-package** consolidation, uniting eight consecutive sealed preregistered primary packages:

- **Package 422** (`packet_422/`, sealed commit `e5480149ca225c4dc78f05071d881e99d4abb216`, preregistration `4fb2d0cbc7bd7c5f5ffd21e957580b97f354965b`, stages `b68d7c103`, `69373a5d2`, `e018db50c`, scientific parent `a5c56780316747ef546916151b1498c45b06e59f`),
- **Package 423** (`packet_423/`, sealed commit `fd110c861ca23af36e212fb1c95b48a7bae555d0`, preregistration `f63e6a5e8cb4515220a843eaffec0da55e98596f`, stages `ac6231472`, `8f282fd74`, `22399a97b`, `d922afee4`, scientific parent `e5480149ca225c4dc78f05071d881e99d4abb216`; includes explicit audit self-correction `CORRECTION.md` at `d922afee4`),
- **Package 424** (`packet_424/`, sealed commit `3f7f3089cfbc8d111a2f7468ea13f3576dd11ab5`, preregistration `601dfe09b2db6fdf6232124584bf6e145a0e04a8`, stages `0a32b74be`, `3e9b007f7`, `0829c5f30`, scientific parent `fd110c861ca23af36e212fb1c95b48a7bae555d0`),
- **Package 425** (`packet_425/`, sealed commit `a9a7f65d5b7c0d0ac53b4a193297890215613a26`, preregistration `9409c320b672d9a97a5d76009bc92998aa2762fa`, stages `5ba2c2a3f`, `a91215dc9`, `78581e6f3`, scientific parent `3f7f3089cfbc8d111a2f7468ea13f3576dd11ab5`),
- **Package 426** (`packet_426/`, sealed commit `e6c1815f5bdd499bab83d16f50b1d74a37a78044`, preregistration `0b43208dc87ef96f51442d04b96e86bed581c170`, stages `bc7cc9df6`, `94b0c14f3`, scientific parent `a9a7f65d5b7c0d0ac53b4a193297890215613a26`),
- **Package 427** (`packet_427/`, sealed commit `9d926b085f2e10d5d5c69f80470d7078611da826`, preregistration `720ea7306da681ae79366effdee638adfab9c083`, stages `19bd4edaf`, `f67469945`, scientific parent `e6c1815f5bdd499bab83d16f50b1d74a37a78044`),
- **Package 428** (`packet_428/`, sealed commit `76834440ae633f425138107c1f41f8863c339737`, preregistration `571ce34ff354a5ffcb585e79d6aaadfc6dbc2c92`, stages `559653289`, `a73c36537`, scientific parent `9d926b085f2e10d5d5c69f80470d7078611da826`),
- **Package 429** (`packet_429/`, sealed commit `ebe1c72538de32ffc5e13554d30a6286e061fc69`, preregistration `245fd6e2ff8637cb8edca1873043c87f794263b2`, stages `2a258201c`, `cb8eb98ef`, `c41ff1187`, scientific parent `76834440ae633f425138107c1f41f8863c339737`).

The accompanying archive `PAPER_CIV_PRIMARY_INPUTS.zip` is a deterministic **curated primary-evidence subset** bundling **53 of 156** source `SHA256SUMS` entries (`45` clean verbatim pure-PDE `.md` derivations, open ledgers, exclusion records, correction logs, and test summaries — including all `8` `packet_422..429/OPEN.md` files and `packet_423/CORRECTION.md` — plus all `8` clean verbatim primary numerical certificates `packet_422..429/raw/data.json`), together with all `8` clean verbatim package `SHA256SUMS` manifests and root `manifest.json` (`62` ZIP members total, fixed UTC timestamp `2026-12-18 00:00:00`, `extra_len=0`, zero macOS resource forks, zero staging placeholders). All `103` omitted entries — setup/comparison notes carrying internal repository or cross-line links (`422/RAYS.md`, `423/LOCAL.md`, `423/COMPARE.md`, `424/BALANCE.md`, `424/CENTER.md`, `424/COMPARE.md`, `424/REJECTED.md`, `425/FLUX.md`, `425/COMMON.md`, `426/LOCAL.md`, `426/WHOLE.md`, `427/MATCH.md`, `427/REJECTED.md`, `428/INPUT.md`, `429/SYSTEM.md`), workflow-linked plans/freeze/readmes/reproduction/tables notes, `INPUTS.sha256`, `source table`, and `science/*` scripts — are itemized by exact SHA-256 and concise neutral reason in `manifest.json`. None of the bundled JSON files contains auxiliary comparison keys or arrays, and every omitted setup, theorem, counterexample, and boundary is reproduced cleanly in Sections 2–11.

**Exact scope of independent pure-stdlib recomputation (`verify_paper_civ.py`):**

- **100% of every array and record in all 8 primary JSON files is recomputed independently from scratch in pure Python stdlib** (zero skipped gates, zero external libraries):
  - *Package 422:* all `48` `jets` (complex-step `cmath` divergence derivatives and characteristic compatibility), all `32` `bounds` (barrier angles and limiting parametrization derivatives), all `18` `balls` (finite certificate bounds), and all `12` `planar` records (`n = 64, 128` composite Gauss–Legendre quadratures).
  - *Package 423:* all `32` `jets` (complex-step `cmath` verification of the restored `2uk/r` spherical-area term and characteristic identities), all `28` `order` records (`n = 64, 128` piecewise GL quadratures across all five profile families), and all `24` `thin` records (`n = 64, 128` narrowing-turn GL quadratures).
  - *Package 424:* all `64` `jets` (complex-step `cmath` verification of all radial balances, wrong-sign sensitivity, exponential-weight margin, and characteristic ray equations) and all `24` `shells` (`n = 16, 32` nested GL quadratures for the excised-center static exterior solution).
  - *Package 425:* all `32` `jets` (`2×2` linear algebra and exact tangent invariants), both `blocks` (`y = 0, 0.01`, complex-step `cmath` exact `6×6` Jacobian determinants and pure-stdlib 8-step RK4 continuation matching `DOP853` to $`< 10^{-14}`$), and all `9` `split` records (`n = 80, 128, 176` GL quadratures and central finite differences).
  - *Package 426:* all `12` `jets` (exact `fractions.Fraction` 4-variable truncated polynomial Cauchy series up to order `4`) and all `3` `profiles` (`n = 80, 128, 176` separable 3D GL quadratures).
  - *Package 427:* all `4` `round` slices (`4×4` Minkowski inverse and slip test), all `40` `tube` records (`4×4` Jacobian inverse, full Hessian tensor contractions, wave operator, and graph-metric EOM), and all `9` `integral` records (`n = 48, 80, 112` piecewise GL loop invariants and overlap integral).
  - *Package 428:* all `15` `jets` (`4×4` complex/real graph-metric inverse and probe-speed derivatives), all `3` `radial` records (exact `fractions.Fraction` series division for $`P_0..P_3, (HP)_0, (H^2 P)_0`$), and all `12` `inputs` (`n = 48, 80, 128` GL retarded convolutions and pre-loaded linear imitation).
  - *Package 429:* all `21` `jets` (`4×4` complex/real graph-metric inverse), all `3` `radial` records (`n = 64, 96, 144` GL spectral moments and complex-step $`(HP)_r`$), all `18` `kernel` records (`n = 16, 24, 32` triangular 2D GL with pure-stdlib convergent series for $`{}_0F_1(j+1; z)`$), and all `18` `budget` records (`n = 128, 224, 320` spectral GL quadratures).

> [Line omitted in this extract.]

---

<a id="p422"></a>
## 2. Package 422: Rim-First Radial Fold, Material-Energy Parametrization, and Planar Contrast

### 2.1 Tier I — Exact Continuum Theorems (Package 422 `RAYS.md`, `LOWER.md`, `UPPER.md`, `FOLD.md`, `PLANE.md`, `CERT.md`, `REJECTED.md`)

Take the released compact equatorial ball family of Paper CIII (Package `421`): fix a smooth nonincreasing cutoff $`\beta`$ with $`\beta \equiv 1`$ on $`(-\infty, 0]`$, $`\beta \equiv 0`$ on $`[1, \infty)`$, and $`0 \le \beta \le 1`$. For small radius $`a > 0`$, transition width $`a\delta`$ ($`\delta > 0`$, specifically $`\delta = k a^3`$ for fixed $`k > 0`$ and fixed total energy $`E > 0`$), set $`N(0) = e_1`$, $`\Pi(0, r) = p\,\beta((r - a)/(a\delta)) e_2`$ ($`p > 0`$, $`h_0 = \sqrt{1 + p^2} \sim 3E/(4\pi a^3)`$) in open three-dimensional space with no walls or inflow. By spatial rotational symmetry and third-component reflection, uniqueness keeps the solution in the radial equatorial lift $`\phi(t, r)`$ for as long as it remains smooth with $`D > 0`$.

Introduce dimensionless variables $`\tau = t/a`$, $`x = r/a`$, $`\Phi = \phi/a`$, slope $`m = \Phi_x = \tan\lambda`$, axial Noether charge density $`P = \Phi_\tau/\sqrt{D} = \tan b`$ ($`-\pi/2 < \lambda, b < \pi/2`$), $`h = 1 + e = (\cos\lambda\cos b)^{-1}`$, $`D = \cos^2 b/\cos^2\lambda`$, $`S = -m P`$, and characteristic angles $`B = \pi/2 - \lambda - b`$, $`C = \pi/2 + \lambda - b`$ (here $`B`$ denotes a characteristic angle; the spatial area form vanishes identically). Then the Euler–Lagrange and compatibility equations take the exact diagonal form

```math
D_- = \partial_\tau - \sin C\,\partial_x, \qquad D_+ = \partial_\tau + \sin B\,\partial_x, \qquad D_- B = D_+ C = \frac{\cos C - \cos B}{x} =: F,
```

```math
D_- \Phi = \cos C, \qquad D_+ \Phi = \cos B, \qquad d = \sin B + \sin C = 2\cos\lambda\cos b = \frac{2}{h},
```

with nondecreasing initial profile $`B(0, x) = C(0, x) = \gamma(x) = \pi/2 - \arctan(p\,\beta((x - 1)/\delta)) \in [\gamma_0, \pi/2]`$, $`\gamma_0 = \arcsin(1/h_0)`$. For $`\tau < h_0`$, the inner ball $`x \le R(\tau) = 1 - \tau/h_0`$ evolves as the exact homogeneous turning core, while $`x \ge 1 + \delta + \tau`$ stays quiescent.

**Theorem 2.1 (Sharp Rim-First Breakdown Time, Finite Certificate, and Charge-Sign Reversal Before Fold).**
Let $`T_a > 0`$ be the maximal lifespan of the smooth $`D > 0`$ radial solution for the monotone release above.
1. *(Exact continuation criterion via characteristic gap $`d`$.)* Setting $`U = d B_x`$ and $`V = d C_x`$, quadratic gradient products cancel identically:
   ```math
   D_- U = \frac{(\cos B + \cos C)F}{d} U + \frac{\sin B\,U - \sin C\,V}{x} - \frac{d F}{x}, \qquad D_+ V = \frac{(\cos B + \cos C)F}{d} V + \frac{\sin B\,U - \sin C\,V}{x} - \frac{d F}{x}.
   ```
   Consequently, on any finite interval where $`R(\tau) \ge r_0 > 0`$ and $`d`$ stays bounded away from zero, all derivatives stay bounded and the smooth $`D > 0`$ solution continues; breakdown requires $`\inf d \to 0`$.
2. *(Lower and upper lifespan bounds.)* With $`r_0 = 1 - t/h_0 > 0`$ and $`z = t/r_0 \le 1.005`$, characteristic barriers give $`\gamma_0 e^{-s/r_0} \le C(s) \le 2\arctan(1 + s/r_0)`$ and $`0 < B \le \pi + 2\arctan(0.005)`$ with $`0 < B + C < 2\pi`$, yielding the universal lower bound $`T_a/a \ge (1 + 1/h_0)^{-1}`$ and proving that any breakdown inside $`z \le 1.005`$ satisfies $`B - C \to \pi`$, $`\lambda \to -\pi/2`$, $`\Phi_x \to -\infty`$, and $`D = \cos^2 b/\cos^2\lambda \to \infty`$ (never $`D \to 0`$). Introducing the accumulated total-energy coordinate $`y(s, x) = \int_0^x z^2 h(s, z)\,dz`$ ($`y_s = -x^2 S`$, $`D_\pm y = \pm x^2`$) and phase lag $`L(s, x) = s - \Phi(s, x) \ge 0`$, the incoming-angle integral obeys $`I = t\gamma_0 + \frac{\pi(1 + \delta)^2}{4 r_0^2}\delta`$, $`L_m(s) \le I\exp(s/r_0)`$, and along the rim minus-characteristic $`X(0) = 1 + \delta`$ comparing against $`W_*(s) = \pi + 2\arctan(s - 1)`$ yields
   ```math
   B(t, X(t)) - C(t, X(t)) \ge \pi + 2\arctan(t - 1) - \mathcal{E}(t), \qquad \mathcal{E}(t) = e^t\left(2 t \delta + \frac{I e^{t/r_0}}{r_0}\right) + I\left(\frac{1}{t} + \frac{e^{t/r_0}}{r_0}\right).
   ```
   Since $`B - C < \pi`$ on every smooth graph, $`2\arctan(t - 1) \ge \mathcal{E}(t)`$ excludes smoothness up to $`t`$. In particular, as $`\delta + 1/h_0 \to 0`$, $`T_a/a = 1 + O(\delta + 1/h_0)`$ ($`T_a = a(1 + O_E(a^3))`$ at fixed $`E`$ and $`\delta = k a^3`$), and whenever $`\epsilon = \delta + 1/h_0 \le 10^{-4}`$ the closed certificate holds:
   ```math
   \frac{1}{1 + 1/h_0} \le \frac{T_a}{a} \le 1 + 12\epsilon.
   ```
   Using the explicit lower bound $`h_- = 1 + 3E/(4\pi a^3(1 + \delta)^3) \le h_0`$ and $`\epsilon_- = \delta + 1/h_-`$, $`t_+ = 1 + 12\epsilon_-`$, $`r_- = 1 - t_+/h_-`$, breakdown occurs in $`r_- \le r/a \le t_+`$ with $`C_{\lim} \le 2\arctan(t_+/r_- - 1)`$ while at least $`(r_-/(1 + \delta))^3 = 1 - O_E(a^3)`$ of the initial work remains inside the homogeneous core (closing the conditional $`t = 1`$ retention scenario of Paper CIII / Package `421` in the smooth branch for small $`a`$). Moreover, along the breakdown sequence $`b \to -C_{\lim} < 0`$, so $`P \to -\tan C_{\lim} < 0`$ forces an open region of negative axial charge density before the first fold despite nonnegative initial $`P`$.

**Theorem 2.2 (Smooth Material-Energy Fold Resolution vs. Global Smooth Planar Control).**
1. *(Material-energy parametrization and projection reversal.)* Rewriting the radial equations in $`(s, y)`$ ($`s = \tau`$, $`V = (\sin B - \sin C)/2`$) yields the non-singular system
   ```math
   (\partial_s - x^2 \partial_y) B = F, \qquad (\partial_s + x^2 \partial_y) C = F, \qquad x_s = \frac{\sin B - \sin C}{2}, \qquad \Phi_s = \frac{\cos B + \cos C}{2},
   ```
   ```math
   2 x^2 x_y = \sin B + \sin C, \qquad 2 x^2 \Phi_y = \cos B - \cos C,
   ```
   which propagates both constraints identically and continues smoothly past the first fold $`x_y = 0`$ (where $`\Phi_y = -\cos C/x^2 \neq 0`$). For any fixed $`H > 1`$ and sufficiently small $`\delta + 1/h_0`$, along the right characteristic $`x = 1 + O_H(\delta + 1/h_0)`$ and as $`\delta + 1/h_0 \to 0`$ on $`0 < s \le H`$,
   ```math
   x_y \longrightarrow \frac{1 - s}{1 + (s - 1)^2}, \qquad \Phi_y \longrightarrow -\frac{1}{1 + (s - 1)^2},
   ```
   turning strictly negative for $`s > 1`$ while $`x_y > 0`$ persists at the inner core rim — diagnosing the first singularity as a genuine projection fold rather than loss of regularity in $`(s, y)`$ (without selecting any weak continuation rule beyond the fold).
2. *(Exact global planar contrast.)* Restricting to one-dimensional planar dependence on $`x`$ (no $`x^2`$ spherical divergence factor, hence $`F \equiv 0`$) for any smooth compactly supported axial momentum $`P_0(x)`$ of arbitrary sign, with $`y(0, x) = \int_0^x h(0, z)\,dz`$, $`X = y(0, \cdot)^{-1}`$, $`\gamma(y) = \pi/2 - \arctan P_0(X(y))`$, $`L' = \cos\gamma`$, $`X' = \sin\gamma`$, the exact solution
   ```math
   B = \gamma(y + t), \qquad C = \gamma(y - t), \qquad x = \tfrac{1}{2}\bigl[X(y + t) + X(y - t)\bigr], \qquad \phi = \tfrac{1}{2}\bigl[L(y + t) - L(y - t)\bigr]
   ```
   satisfies $`x_y = (\sin B + \sin C)/2 \ge (\sup h(0, \cdot))^{-1} > 0`$ globally for all $`t \in \mathbb{R}`$. Once $`2t > y_+ - y_-`$, the two counter-propagating $`D = 1`$ pulses carry exactly $`E/2`$ work and $`Q/2`$ axial charge each (per unit transverse area), leaving a quiescent interior zone of constant angle shift $`Q/2`$ with zero work, zero charge, and zero flux (restoring initial colour iff $`Q \in 4\pi\mathbb{Z}`$). $`\square`$

### 2.2 Tier II — Verified Numerical Certificates (Package 422 `raw/data.json`, Tables 1–3)

All `48` `jets`, all `32` `bounds`, all `18` `balls`, and all `12` `planar` records (`n = 64, 128`) are recomputed independently from scratch in pure Python stdlib.

**Table 1 (Package 422 — Finite-Time Rim-Fold Certificate Bounds Across `18` Compact Ball Releases (`balls`, `jets`)).**
*Every parameter triple satisfies $`\epsilon_- < 10^{-4}`$ and positive contradiction margin $`2\arctan(t_+ - 1) - \mathcal{E}(t_+) > 2\epsilon_-`$; at $`E = 1, a = 0.01, \delta = a^3`$, the outward-rounded certificate gives $`0.9999958112 \le T_a/a \le 1.000062266`$ with core work share $`\ge 0.999984432`$ (table columns below list nearest-rounded `10`-significant-digit certificate endpoints). Audit maxima (`packet_422/raw/data.json`): `gap d` $`\le 3.886 \times 10^{-16}`$, `det` $`\le 3.331 \times 10^{-16}`$, `source` $`\le 5.552 \times 10^{-16}`$, `speed` $`\le 1.553 \times 10^{-12}`$, `null` $`\le 4.752 \times 10^{-12}`$, `angular` $`\le 8.882 \times 10^{-16}`$, `phase` $`\le 2.388 \times 10^{-12}`$, `energy` $`\le 2.282 \times 10^{-16}`$, `deriv` $`\le 1.222 \times 10^{-15}`$, `mass` $`\le 2.502 \times 10^{-12}`$, `chart` $`\le 8.878 \times 10^{-13}`$, `compat` $`\le 8.882 \times 10^{-16}`$, `width` `0` (exact), `initial` $`\le 1.111 \times 10^{-16}`$, `smallness` `0` (exact), `times` $`\le 2.221 \times 10^{-16}`$, `layer` `0` (exact), `error` $`\le 2.221 \times 10^{-16}`$, `obstruction` $`\le 4.469 \times 10^{-15}`$, `core` $`\le 2.221 \times 10^{-16}`$, `angle` `0` (exact).*

| $`a`$ | $`E`$ | $`\delta/a^3`$ | $`\epsilon_-`$ | Lower $`T_a/a`$ | Upper $`T_a/a`$ | Margin | Core Share $`\ge`$ | $`C_{\lim} \le`$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.015` | `0.25` | `1` | `5.992104269e-05` | `0.9999434572` | `1.000719053` | `0.0007609853217` | `0.9998201263` | `0.001551365905` |
| `0.015` | `0.25` | `3` | `6.667218768e-05` | `0.999943456` | `1.000800066` | `0.0008271419381` | `0.9997998631` | `0.00171341391` |
| `0.015` | `1` | `1` | `1.751211022e-05` | `0.9999858631` | `1.000210145` | `0.0002153693817` | `0.9999474559` | `0.0004485771428` |
| `0.015` | `1` | `3` | `2.426239649e-05` | `0.9999858628` | `1.000291149` | `0.0002817016304` | `0.999927203` | `0.0006105891567` |
| `0.015` | `4` | `1` | `6.909315029e-06` | `0.9999964657` | `1.000082912` | `7.876028984e-05` | `0.9999792714` | `0.0001728933875` |
| `0.015` | `4` | `3` | `1.36593866e-05` | `0.9999964656` | `1.000163913` | `0.0001451363704` | `0.9999590211` | `0.0003348963909` |
| `0.01` | `0.25` | `1` | `1.775493035e-05` | `0.9999832454` | `1.000213059` | `0.0002257455027` | `0.9999467255` | `0.0004596430236` |
| `0.01` | `0.25` | `3` | `1.975503088e-05` | `0.9999832452` | `1.00023706` | `0.0002454020657` | `0.9999407243` | `0.0005076472436` |
| `0.01` | `1` | `1` | `5.188785225e-06` | `0.9999958112` | `1.000062265` | `6.383515005e-05` | `0.999984433` | `0.0001329094941` |
| `0.01` | `1` | `3` | `7.188810358e-06` | `0.9999958112` | `1.000086266` | `8.350710273e-05` | `0.9999784327` | `0.0001809105494` |
| `0.01` | `4` | `1` | `2.047199596e-06` | `0.9999989528` | `1.000024566` | `2.333957396e-05` | `0.9999938583` | `5.122729459e-05` |
| `0.01` | `4` | `3` | `4.047205879e-06` | `0.9999989528` | `1.000048566` | `4.301537207e-05` | `0.9999878583` | `9.922755842e-05` |
| `0.005` | `0.25` | `1` | `2.219391501e-06` | `0.9999979056` | `1.000026633` | `2.823053428e-05` | `0.9999933417` | `5.745441091e-05` |
| `0.005` | `0.25` | `3` | `2.469393072e-06` | `0.9999979056` | `1.000029633` | `3.069011435e-05` | `0.9999925917` | `6.345447688e-05` |
| `0.005` | `1` | `1` | `6.485986978e-07` | `0.9999994764` | `1.000007783` | `7.980406591e-06` | `0.9999980542` | `1.661358299e-05` |
| `0.005` | `1` | `3` | `8.985990905e-07` | `0.9999994764` | `1.000010783` | `1.044022696e-05` | `0.9999973042` | `2.261359948e-05` |
| `0.005` | `4` | `1` | `2.558997259e-07` | `0.9999998691` | `1.000003071` | `2.917593716e-06` | `0.9999992323` | `6.403394514e-06` |
| `0.005` | `4` | `3` | `5.05899824e-07` | `0.9999998691` | `1.000006071` | `5.377474151e-06` | `0.9999984823` | `1.240339864e-05` |

**Table 2 (Package 422 — Limiting Right-Characteristic Material Parametrization Across the Fold $`s = 1`$ (`bounds`)).**
*Across $`s = 1`$, $`x_y = \frac{1}{2}\sin W_*(s) = (1 - s)/(1 + (s - 1)^2)`$ crosses cleanly from positive to negative (`6.123233996e-17` at $`s = 1`$ is IEEE-754 float64 roundoff of $`\frac{1}{2}\sin\pi`$), reaching `-0.2352941176` at $`s = 1.25`$, while $`\Phi_y = -1/(1 + (s - 1)^2)`$ remains strictly negative (`-1` at $`s = 1`$, `-0.9411764706` at $`s = 1.25`$). Audit maxima (`packet_422/raw/data.json`): `low angle` $`\le 4.441 \times 10^{-15}`$, `high angle` `0` (exact), `ode` $`\le 9.306 \times 10^{-11}`$, `projection` $`\le 1.388 \times 10^{-16}`$, `profile` $`\le 2.221 \times 10^{-16}`$.*

| $`s`$ | Derivative $`x_y`$ | Derivative $`\Phi_y`$ |
|---:|---:|---:|
| `0.25` | `0.48` | `-0.64` |
| `0.5` | `0.4` | `-0.8` |
| `0.75` | `0.2352941176` | `-0.9411764706` |
| `0.9583333333` | `0.04159445407` | `-0.9982668977` |
| `1` | `6.123233996e-17` | `-1` |
| `1.041666667` | `-0.04159445407` | `-0.9982668977` |
| `1.25` | `-0.2352941176` | `-0.9411764706` |

**Table 3 (Package 422 — Global Smooth Planar-Symmetry Control at $`n = 128`$ (`planar`)).**
*For both the asymmetric one-signed (`one`) and odd two-signed (`opposite`) compact momentum profiles, exact global transmission separates completely by $`t = 1.25`$, splitting total work identically (`0.7071936275` per side for `one`, `0.5152783293` per side for `opposite`) and axial charge (`0.8446349754` per side vs. `0` per side within $`10^{-14}`$) with vanishing outgoing-wave residual (`leak`). Audit maxima (`packet_422/raw/data.json`): `E` $`\le 3.707 \times 10^{-10}`$, `Q` $`\le 4.046 \times 10^{-10}`$, `P` $`\le 3.706 \times 10^{-10}`$, `sum` $`\le 2.221 \times 10^{-16}`$, `rest` $`\le 6.662 \times 10^{-16}`$, `grid` $`\le 4.055 \times 10^{-10}`$, `split` $`\le 4.045 \times 10^{-10}`$.*

| Profile | $`t`$ | Work $`E`$ | Charge $`Q`$ | Left Work | Right Work | Left Charge | Right Charge | Outgoing Residual |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `one` | `0` | `1.414387255` | `1.689269951` | `0.6598036972` | `0.7545835578` | `0.8181982383` | `0.8710717125` | `1.414387255` |
| `one` | `0.4` | `1.414387255` | `1.689269951` | `0.6642603569` | `0.7501268981` | `0.8186196774` | `0.8706502734` | `0.6863861843` |
| `one` | `1.25` | `1.414387255` | `1.689269951` | `0.7071936275` | `0.7071936275` | `0.8446349754` | `0.8446349754` | `3.584021021e-16` |
| `opposite` | `0` | `1.030556659` | `-3.330669074e-16` | `0.5152783293` | `0.5152783293` | `-0.7647062265` | `0.7647062265` | `1.030556659` |
| `opposite` | `0.4` | `1.030556659` | `-6.938893904e-17` | `0.5152783293` | `0.5152783293` | `-0.4415425307` | `0.4415425307` | `0.6216604929` |
| `opposite` | `1.25` | `1.030556659` | `-5.551115123e-17` | `0.5152783293` | `0.5152783293` | `4.996003611e-15` | `-5.051514762e-15` | `4.033490151e-16` |

---

<a id="p423"></a>
## 3. Package 423: Two-Direction Radial Turning, Self-Corrected Characteristic Law, and Equal-Charge Ordering Separation

### 3.1 Tier I — Exact Continuum Theorems (Package 423 `CORRECTION.md`, `LOCAL.md`, `TIME.md`, `SIGN.md`, `ORDER.md`, `REJECTED.md`)

In full radial symmetry of $`\mathcal{L}_0`$ with **both** tangent directions of $`S^2`$ active, write $`V = N_t`$, $`G = N_r`$, $`S = -G\cdot\Pi`$, $`h = \sqrt{1 + \lvert G\rvert^2 + \lvert\Pi\rvert^2 + S^2}`$, $`d = \sqrt{D} = (1 + \lvert G\rvert^2)/h`$, $`L = (G - S\Pi)/h`$, $`T_{rr} = 1 + (S^2 - 1)/h`$, and $`T_\perp = 1 - d`$. Introducing the total-energy label coordinate $`y = \int_0^r z^2 h\,dz`$ ($`y_t = -r^2 S`$) with covariant fixed-$`y`$ derivatives denoted by dots, set $`u = \dot r = S/h`$, $`k = r^2 r_y = 1/h`$, $`W = \dot N = \Pi/h`$, $`Z = r^2 N_y = G/h`$, characteristic speeds $`c_\pm = u \pm k`$, tangent vectors $`A_\pm = W \pm Z`$, and covariant characteristic derivatives $`\mathcal{D}_\pm = \partial_t\rvert_y \pm r^2 \partial_y = \partial_t\rvert_r + c_\pm \partial_r`$.

**Explicit Audit Self-Correction (`packet_423/CORRECTION.md`, commit `d922afee4`):** In the initial draft `ac6231472`, differentiating $`k = r^2 r_y`$ omitted the spherical-area term $`2uk/r`$. Direct numerical testing against the divergent Euler–Lagrange equations exposed a residual of `0.6105618064` across 32 local jets. Commit `d922afee4` restored $`2uk/r`$ in the label and characteristic systems below, withdrew the earlier pointwise one-sided sign claim for individual label velocities across the plateau, and replaced it with the exact inverse-radius convexity identity of Theorem 3.1(1). All asymptotic limits in Theorem 3.1(3) and Theorem 3.2 remain unaffected because $`u = O(t^3)`$ at $`t = 0`$ and $`2uk/X = O_L(H^{-2})`$ on the $`\sigma`$-scale.

**Theorem 3.1 (Corrected Characteristic System, Inverse-Radius Convexity, Local Jet Hierarchy, and Thin-Turn Lifespan).**
1. *(Corrected label/characteristic equations and inverse-radius balance.)* Every smooth $`D > 0`$ radial solution obeys
   ```math
   \dot u = r^2 k_y - \frac{2\lvert Z\rvert^2}{r}, \qquad \dot k = r^2 u_y + \frac{2uk}{r}, \qquad \dot W = D_y(r^4 N_y), \qquad \dot Z = r^2 D_y W + \frac{2uZ}{r},
   ```
   ```math
   \mathcal{D}_\mp c_\pm = -\frac{\lvert A_+ - A_-\rvert^2}{2r} \pm \frac{2uk}{r}, \qquad \mathcal{D}_\mp A_\pm = \pm\frac{c_\pm(A_+ - A_-)}{r}, \qquad c_\pm^2 + \lvert A_\pm\rvert^2 = 1.
   ```
   Integrating $`\dot u`$ over any fixed label interval $`[y_1, y_2]`$ yields the exact inverse-radius convexity law
   ```math
   \frac{d^2}{dt^2}\int_{y_1}^{y_2}\frac{dy}{r} = k(y_1) - k(y_2) + 2\int_{y_1}^{y_2}\frac{u^2 + \lvert Z\rvert^2}{r^3}\,dy,
   ```
   so, starting from rest in the radial coordinate, any nontrivial internal rearrangement between unperturbed equal-$`k`$ plateau endpoints strictly increases $`\frac{d}{dt}\int_{y_1}^{y_2} r^{-1}\,dy`$ above zero; returning to zero requires a measurable boundary difference $`k(y_1) - k(y_2)`$.
2. *(Local short-time distinction on an equal-density plateau.)* On an open annulus where initially $`N(0) \equiv n`$, $`G = 0`$, $`h = H > 1`$, $`\Pi = \sqrt{H^2 - 1}\,E(r)`$ ($`E' = \theta'\,n\times E`$, $`v = \sqrt{1 - H^{-2}}`$), all initial mechanical densities $`e, S, T`$ coincide independently of $`\theta`$, while locally
   ```math
   N\cdot(N_t\times N_r) = v^2\theta' t + O(t^3), \qquad (n\times E)\cdot(N\times\Pi) = \sqrt{H^2 - 1}\left(1 - \frac{\theta'^2}{2H^2}t^2\right) + O(t^4),
   ```
   ```math
   T_\perp = 1 - \frac{1}{H} - \frac{v^2\theta'^2}{H}t^2 + O(t^4), \qquad u = -\frac{2v^2\theta'^2}{3rH^2}t^3 + O(t^5), \qquad r(t, y) - s = -\frac{v^2\theta'(s)^2}{6sH^2}t^4 + O(t^6),
   ```
   with $`h(t, r(t, y))/H = 1 + \frac{v^2}{6H^2 s^2}\frac{d}{ds}(s\theta'(s)^2)t^4 + O(t^6)`$ ($`s = r(0, y)`$), so radial inward drift $`u < 0`$ can either raise or lower local density depending on the gradient of $`s\theta'^2`$.
3. *(Thin-turn fold lifespan and fold-point charge/orientation.)* Set $`\sigma = Ht/R`$, $`z = H(y - y_R)/R^3`$ ($`y_R = H R^3/3`$), $`X = r/R`$ on an initial plateau $`0 \le r \le 2R`$ ($`0 < R \le R_{\max}`$, with smooth monotone exterior decay outside $`2R`$ at constant direction $`E_r`$). Let $`E`$ turn monotonically along an arc of fixed length $`0 < \Theta \le \pi`$ from $`E_l`$ to $`E_r`$ inside $`\lvert z\rvert \le \eta(H) \to 0`$ ($`D_E = \lvert E_l - E_r\rvert = 2\sin(\Theta/2)`$). As $`H \to \infty`$ at fixed $`\Theta > 0`$ (no uniformity as $`\Theta \to 0`$), the smooth $`D > 0`$ maximal lifespan $`T`$ obeys
   ```math
   \frac{HT}{R} \longrightarrow \frac{4}{D_E^2} = \frac{1}{\sin^2(\Theta/2)},
   ```
   whereas the constant-direction control ($`E \equiv E_r`$) has the identical initial mechanical tensor and survives to at least $`2R/(1 + 1/H)`$ by Theorem 2.1(2). Along sequences approaching the first fold ($`Hk \to 0`$, then $`H \to \infty`$),
   ```math
   Hu \to -1, \qquad k N_r \to \frac{E_r - E_l}{2}, \qquad k\Pi \to \frac{E_r + E_l}{2}, \qquad \frac{\lvert N\times\Pi\rvert}{h} \to \cos(\Theta/2), \qquad \frac{N\cdot(N_t\times N_r)}{h} \to \tfrac{1}{2}\,n\cdot(E_l\times E_r),
   ```
   while $`\sqrt{D} = k + \lvert Z\rvert^2/k \to \infty`$ and the total work inside the bounded-$`z`$ transition layer is only $`O(H^{-2})`$ of total energy.

**Theorem 3.2 (Two-Ray Gap Formula and Equal-Charge, Equal-Distribution Lifespan Separation).**
For any smooth $`H`$-independent direction profile $`E(z)`$ constant outside a compact $`z`$-interval on the same plateau, on any fixed $`\sigma`$-interval before the first fold,
```math
H k = J(\sigma, z) + o(1), \qquad J(\sigma, z) = 1 + \frac{1}{4}\bigl[E(z + \sigma) - E(z - \sigma)\bigr]\cdot\int_{z-\sigma}^{z+\sigma} E(q)\,dq = 1 - \frac{\sigma^4}{6}\partial_z\lvert E'\rvert^2 + O(\sigma^6).
```
Where $`J > 0`$ uniformly on $`[0, \sigma_0]`$, smoothness persists to $`\sigma_0`$; any point with $`J(\sigma_1, z_1) < 0`$ bounds the smooth lifespan strictly above by $`\sigma_1 R/H`$ as $`H \to \infty`$. On a uniform helix $`E = (\cos\kappa z, \sin\kappa z)`$, $`J \equiv 1`$ identically at leading order. Taking $`f(u) = \exp(4 - 1/(u(1 - u)))`$ on $`(0, 1)`$ ($`0`$ outside) and comparing (i) the single slow turn $`\theta = \pi f(z/200)`$ on $`(0, 200)`$ against (ii) `1000` contiguous copies on subintervals of length `0.2`, both open-space preparations have **identical** pointwise initial $`e, S, T`$, identical zero total $`P, J, H`$, identical volume distribution of every function of $`E`$, and identical total internal charge vector $`4\pi\int r^2 N\times\Pi\,dr`$. Yet for all sufficiently large $`H`$, the slow turn satisfies $`J \ge 1 - \lVert E'\rVert_\infty^2 \sigma^3/3 > 0.43`$ on $`0 \le \sigma \le 3`$ (remaining smooth past $`3R/H`$), whereas the repeated preparation satisfies $`J(2, -1.9) \le -0.9`$ (`-0.9616389515` numerically), forbidding smooth survival to $`2R/H`$. $`\square`$

### 3.2 Tier II — Verified Numerical Certificates (Package 423 `raw/data.json`, Tables 4–6)

All `32` `jets`, all `28` `order` records (`n = 64, 128`), and all `24` `thin` records (`n = 64, 128`) are recomputed independently from scratch in pure Python stdlib.

**Table 4 (Package 423 — Self-Correction Diagnostic: Omitted Spherical-Area Term $`2uk/r`$ vs. Restored Characteristic Residuals (`jets`, First `5` of `32`)).**
*Dropping $`2uk/r`$ from $`\dot k`$ produces a residual matching $`\lvert 2uk/r\rvert`$ to $`< 5.3 \times 10^{-16}`$ (reaching `0.6105618064` at $`i = 3`$), whereas the restored characteristic equations hold to machine precision. Audit maxima across all `32` jets (`packet_423/raw/data.json`): `omission identified` $`\le 5.274 \times 10^{-16}`$, `energy` $`\le 1.891 \times 10^{-16}`$, `momentum` $`\le 3.420 \times 10^{-16}`$, `label` $`\le 1.236 \times 10^{-15}`$, `plus` $`\le 1.333 \times 10^{-15}`$, `minus` $`\le 1.180 \times 10^{-15}`$, `flux` $`\le 1.194 \times 10^{-15}`$.*

| Jet $`i`$ | Omitted-Term Residual | Exact $`\lvert 2uk/r\rvert`$ | Restored $`c_+`$ Residual | Restored $`c_-`$ Residual |
|---:|---:|---:|---:|---:|
| `0` | `0.3400072251` | `0.3400072251` | `2.220446049e-16` | `2.220446049e-16` |
| `1` | `0.1285108092` | `0.1285108092` | `2.220446049e-16` | `5.551115123e-17` |
| `2` | `0.4660878824` | `0.4660878824` | `1.110223025e-16` | `2.775557562e-16` |
| `3` | `0.6105618064` | `0.6105618064` | `4.440892099e-16` | `3.330669074e-16` |
| `4` | `0.4213766139` | `0.4213766139` | `4.440892099e-16` | `3.885780586e-16` |

**Table 5 (Package 423 — Two-Ray Gap $`J(\sigma, z)`$ and Fourth-Order Coefficient Across Five Profile Families at $`n = 128`$ (`order`)).**
*At $`\sigma = 0.003`$, `jet` and `rev` match $`\mp 1/3`$ to `-0.3333328127` and `+0.3333328127`, `uniform` gives exact `J = 1`, `slow` maintains $`J = 0.9972551857 > 0.43`$ at $`\sigma = 3`$, and `fast` drops to $`J = -0.9616389515 \le -0.9`$ at $`z = -1.9, \sigma = 2`$, while the final two rows verify identical direction integrals across `slow` ($`[0, 200]`$) and `1000` copies of `fast` ($`[0, 0.2]`$). Audit maxima (`packet_423/raw/data.json`): `gap` $`\le 1.111 \times 10^{-16}`$, `order grid` $`\le 3.437 \times 10^{-14}`$, `fourth` $`\le 5.207 \times 10^{-7}`$, `uniform` `0` (exact), `exact` $`\le 2.776 \times 10^{-17}`$, `same sum` $`\le 7.106 \times 10^{-14}`$.*

| Family | $`z`$ | $`\sigma`$ | $`b_+`$ | $`b_-`$ | $`J(\sigma, z)`$ | $`(J - 1)/\sigma^4`$ |
|---|---:|---:|---:|---:|---:|---:|
| `jet` | `0` | `0.05` | `0.9999146056` | `-1.000081231` | `0.9999979181` | `-0.3331111111` |
| `jet` | `0` | `0.01` | `0.99999933` | `-1.000000663` | `0.9999999967` | `-0.3333244458` |
| `jet` | `0` | `0.003` | `0.999999982` | `-1.000000018` | `0.999999999973` | `-0.3333328127` |
| `rev` | `0` | `0.05` | `0.9999187695` | `-1.000085394` | `1.000002082` | `0.3331111111` |
| `rev` | `0` | `0.01` | `0.9999993367` | `-1.00000067` | `1.000000003` | `0.3333244347` |
| `rev` | `0` | `0.003` | `0.999999982` | `-1.000000018` | `1.000000000027` | `0.3333328127` |
| `uniform` | `0` | `0.05` | `0.9996673327` | `-1.000332667` | `1` | `0` |
| `uniform` | `0` | `0.01` | `0.9999973335` | `-1.000002666` | `1` | `0` |
| `uniform` | `0` | `0.003` | `0.999999928` | `-1.000000072` | `1` | `0` |
| `slow` | `100` | `3` | `0.9998978832` | `-1.000102117` | `1` | `0` |
| `slow` | `44` | `3` | `0.95603717` | `-1.038473201` | `0.9972551857` | `-3.388659569e-05` |
| `fast` | `-1.9` | `2` | `-2.961638951` | `-1.038361049` | `-0.9616389515` | `-0.1226024345` |
| `slow` | `100` | `100` | `-75.72209703` | `-77.72209703` | `1` | `0` |
| `fast` | `0.1` | `0.1` | `0.923277903` | `-1.076722097` | `1` | `0` |

**Table 6 (Package 423 — Narrowing-Turn Limit Across Four Oriented Angles and Three Transition Widths at $`n = 128`$ (`thin`)).**
*Mirror angles $`\pm\pi/2`$ share identical critical time `2` and normalized charge `0.7071067812` while reversing spacetime orientation (`+0.5` vs. `-0.5`); at $`\Theta = \pi`$, both charge and orientation vanish to float64 roundoff (`6.123233996e-17` = $`\cos(\pi/2)`$). Audit maxima (`packet_423/raw/data.json`): `time` `0` (exact), `orientation` $`\le 4.191 \times 10^{-31}`$, `charge` $`\le 1.111 \times 10^{-16}`$, `thin integral` $`\le 3.609 \times 10^{-16}`$, `thin gap` `0` (exact), `thin grid` $`\le 4.441 \times 10^{-16}`$.*

| Angle $`\Theta`$ | Width $`\eta`$ | Limit $`\sigma_*`$ | $`b_+`$ | $`b_-`$ | Gap $`K = (b_+ - b_-)/2`$ | Norm. Charge | Orientation |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `1.047197551` | `0.1` | `4` | `-0.9685935768` | `-1.018593577` | `0.025` | `0.8660254038` | `0.4330127019` |
| `1.047197551` | `0.01` | `4` | `-0.9968593577` | `-1.001859358` | `0.0025` | `0.8660254038` | `0.4330127019` |
| `1.047197551` | `0.001` | `4` | `-0.9996859358` | `-1.000185936` | `0.00025` | `0.8660254038` | `0.4330127019` |
| `1.570796327` | `0.1` | `2` | `-0.9386249941` | `-1.038624994` | `0.05` | `0.7071067812` | `0.5` |
| `1.570796327` | `0.01` | `2` | `-0.9938624994` | `-1.003862499` | `0.005` | `0.7071067812` | `0.5` |
| `1.570796327` | `0.001` | `2` | `-0.9993862499` | `-1.00038625` | `0.0005` | `0.7071067812` | `0.5` |
| `-1.570796327` | `0.1` | `2` | `-0.9386249941` | `-1.038624994` | `0.05` | `0.7071067812` | `-0.5` |
| `-1.570796327` | `0.01` | `2` | `-0.9938624994` | `-1.003862499` | `0.005` | `0.7071067812` | `-0.5` |
| `-1.570796327` | `0.001` | `2` | `-0.9993862499` | `-1.00038625` | `0.0005` | `0.7071067812` | `-0.5` |
| `3.141592654` | `0.1` | `1` | `-0.9` | `-1.1` | `0.1` | `6.123233996e-17` | `6.123233996e-17` |
| `3.141592654` | `0.01` | `1` | `-0.99` | `-1.01` | `0.01` | `6.123233996e-17` | `6.123233996e-17` |
| `3.141592654` | `0.001` | `1` | `-0.999` | `-1.001` | `0.001` | `6.123233996e-17` | `6.123233996e-17` |

---

<a id="p424"></a>
## 4. Package 424: Uniform Radial Local Mean Decay, Cap-Free Annular Emptying, and Central Concentration Constraint

### 4.1 Tier I — Exact Continuum Theorems (Package 424 `BALANCE.md`, `TAIL.md`, `ANNULUS.md`, `CENTER.md`, `FINITE.md`, `REJECTED.md`)

In full two-direction radial symmetry with $`p = T_{rr} = (e + S^2)/h \ge e/h`$, $`b = e - p = (e^2 - S^2)/h \ge 0`$, $`U = G\cdot L = (\lvert G\rvert^2 + S^2)/h`$, $`K = V\cdot\Pi = (\lvert\Pi\rvert^2 + S^2)/h`$ ($`K + U = e + p`$, $`2T_\perp = 2(p - U) = K - U - b`$), accumulated radial work $`m(t, r) = \int_0^r s^2 e(t, s)\,ds`$ ($`m_t = -r^2 S`$), $`\Phi = N - n`$, $`F = r^2 p + r\Phi\cdot L + \frac{1}{2}\lvert\Phi\rvert^2`$, $`\mathcal{P} = r^2 S - r\Phi\cdot\Pi`$, and enclosed Noether charge $`Q(t, r) = \int_0^r s^2 N\times\Pi\,ds`$ ($`Q_t = r^2 N\times L`$), every regular-center smooth $`D > 0`$ radial solution obeys the exact identities

```math
(m S)_t + (m p)_r = r^2 b - \frac{2m U}{r}, \qquad \mathcal{P}_t + F_r = -r b + \frac{r}{2}\lvert\Phi\rvert^2(K - U) + \Phi\cdot(G - L),
```

```math
F = \frac{1}{2}r^2 K + \frac{1}{2}\Bigl\lvert\Phi + \frac{r G}{\sqrt{h}}\Bigr\rvert^2 + \frac{r^2 S^2}{2h} - \frac{1}{2}r^2 b + r\Phi\cdot\left(L - \frac{G}{\sqrt{h}}\right), \qquad r\Phi\cdot L = \frac{1}{r}\partial_t\bigl[(n\times N)\cdot Q\bigr] - \frac{1}{r}(n\times V)\cdot Q.
```

**Theorem 4.1 (Uniform Long-Interval Radial Mean Decay and Cap-Free Annular Emptying).**
Let $`N`$ be a globally smooth ($`t \ge 0`$) free radial $`D > 0`$ solution of $`\mathcal{L}_0`$ with regular center, quiet infinity $`n`$, and bounded total work $`E = \sup_{t \ge 0}\int_0^\infty r^2 e(t, r)\,dr < \infty`$ (note that finite $`E`$ already forces $`\lvert\Phi(t, r)\rvert \le \sqrt{2E/r} + E/r^2`$ and time-independent $`n`$).
1. *(Uniform ball decay under local density cap.)* If $`e`$ is bounded uniformly in time on every fixed ball $`[0, B]`$, then for every $`B < \infty`$,
   ```math
   \lim_{T \to \infty}\sup_{a \ge 0}\frac{1}{T}\int_a^{a+T} 4\pi\int_0^B r^2 e(t, r)\,dr\,dt = 0.
   ```
   In particular, no positive-work stationary, time-periodic, or relative-periodic (constant target rotation) radial solution exists in this class. (The limit is taken first on fixed compacts along any sequence $`[a_j, a_j + T_j]`$, $`T_j \to \infty`$, without swapping with $`R \to \infty`$: the $`m`$-weighted balance gives $`\int_R^\infty r^2 \bar b\,dr \le 4E M(R)/R^3`$, the Noether-charge identity eliminates any $`O(1/r)`$ static tail via $`R M(R) \to 0`$ and $`R\int_R^\infty \overline{\lvert\Phi\rvert^2}\,dr \to 0`$, dyadic iteration forces $`M(R) \equiv 0`$ on an exterior region, and $`\bar p' \ge -4 H_B \bar p/r`$ propagates zero down to $`r = 0`$.)
2. *(Cap-free annular decay and finite-interval exterior control.)* Dropping **all** density bounds while retaining global smoothness, $`D > 0`$, regular center, and $`E < \infty`$, the exponential weight $`f = \exp(\lambda m)`$ ($`\lambda > 0`$) satisfies
   ```math
   \partial_t(r^4 f S) + \partial_r(r^4 f p) \ge r^3 f(\lambda r^3 - 2)b, \qquad \partial_t(r^5 f S) + \partial_r(r^5 f p) = r^4 f\bigl[(\lambda r^3 - 2)b + 2K + p\bigr].
   ```
   Taking weak-$`*`$ measure limits on $`(0, \infty)`$ yields uniform emptying of every fixed annulus $`0 < d < B < \infty`$:
   ```math
   \lim_{T \to \infty}\sup_{a \ge 0}\frac{1}{T}\int_a^{a+T}\int_d^B r^2 e(t, r)\,dr\,dt = 0,
   ```
   so full-ball decay is equivalent to the no-central-concentration condition $`\lim_{\epsilon\downarrow 0}\limsup_{T\to\infty}\sup_{a\ge 0}\frac{1}{T}\int_a^{a+T}\int_0^\epsilon r^2 e\,dr\,dt = 0`$. On any finite interval of length $`T`$ with $`\lambda = 3/d^3`$ and $`\mathcal{E}_{s,t} = \frac{1}{T}\int_I\int_s^t r^2 e\,dr\,dt_{\mathrm{time}}`$,
   ```math
   \mathcal{E}_{d,B} \le e^{3E/d^3}\left[\frac{8B^2}{d^2}\mathcal{E}_{B,2B} + \frac{16B^3}{d^2 T} E\right].
   ```

**Theorem 4.2 (Upper-Edge Confinement of Any Uncapped Central Residue and Excised-Center Counterexample).**
1. *(Characteristic sign bounds and Paper CIII upper-edge confinement.)* Under the cap-free assumptions of Theorem 4.1(2), the corrected radial characteristic equations of Theorem 3.1(1) exclude $`c_+ \le 0`$ (forward along minus-rays) and $`c_- > r/t`$ (backward along plus-rays to $`r = 0`$), giving $`c_+ > 0`$, $`c_- \le r/t`$, $`-1 < S \le 1 + h r/t`$, and $`p \le 3 + 2h r^2/t^2`$ for all $`t > 0`$. Consequently, both $`\int_0^B r^2 p\,dr`$ and (via $`\partial_t(r^3 S) + \partial_r(r^3 p) = r^2(3p - 2U)`$) $`\int_0^B r^2 U\,dr`$ vanish in uniform long-interval mean, forcing the same uniform long-interval mean decay of $`\int_0^B r^2 \lvert K - e\rvert\,dr`$ — so any nonvanishing uncapped central residue must concentrate at $`r = 0`$ strictly on Paper CIII's upper retained-activity edge $`K_* = M_*`$ (Package `421`; existence of such a global smooth solution remains open).
2. *(Necessity of the regular center: excised-center static exterior counterexample.)* Removing the ball $`r < r_0`$ ($`r_0 > \sqrt{\lvert q\rvert}`$) admits the exact static finite-work exterior equatorial solution $`\phi'(r) = -q/\sqrt{r^4 - q^2}`$ ($`q \neq 0`$), which has $`S \equiv 0`$, strictly positive annular work on every $`[r, 2r]`$, constant internal torque flux $`r^2 N\times L \equiv -q e_3`$ violating the regular-center $`Q`$-identity, and asymptotic static tail $`r\phi \to q`$ with $`r^4 F = q^4/8 + O_q(r^{-2})`$. $`\square`$

### 4.2 Tier II — Verified Numerical Certificates (Package 424 `raw/data.json`, Tables 7–8)

All `64` `jets` and all `24` `shells` (`n = 16, 32`) are recomputed independently from scratch in pure Python stdlib.

**Table 7 (Package 424 — Pointwise Radial Balances, Wrong-Sign Temporal Sensitivity, and Exponential-Weight Margin (`jets`, Sampled `10` of `64`)).**
*Reversing the temporal derivative sign in the $`F`$-balance raises the normalized error to `0.7025239538` at jet `i = 0` (and above `1` across the full `64`-jet suite), while the exact balances hold to `< 5e-16` and the exponential-weight margin matches $`2K/h`$. Audit maxima across all `64` jets (`packet_424/raw/data.json`): `sum` $`\le 8.527 \times 10^{-14}`$, `budget` `0` (exact), `weight` $`\le 4.138 \times 10^{-12}`$, `energy` $`\le 2.082 \times 10^{-16}`$, `momentum` $`\le 2.993 \times 10^{-16}`$, `defect` $`\le 3.859 \times 10^{-16}`$, `F` $`\le 4.562 \times 10^{-16}`$, `square` $`\le 1.248 \times 10^{-16}`$, `Q` $`\le 7.714 \times 10^{-17}`$, `current` $`\le 3.662 \times 10^{-17}`$, `finite` $`\le 4.138 \times 10^{-12}`$, `rays` $`\le 7.772 \times 10^{-15}`$, `ineq` `0` (exact).*

| Jet $`i`$ | $`e`$ | $`p`$ | $`b = e - p`$ | $`m`$-Balance Err | $`F`$-Balance Err | Wrong-Sign Err | Weight Margin |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `0` | `1.167464769` | `1.115435817` | `0.05202895217` | `3.858335978e-16` | `3.165041232e-16` | `0.7025239538` | `1.065887144` |
| `7` | `5.791584736` | `5.437775219` | `0.3538095174` | `2.030022493e-16` | `6.496071979e-17` | `0.2483967644` | `1.602054729` |
| `14` | `16.04237033` | `15.74864457` | `0.2937257559` | `1.134245268e-16` | `1.61034822e-17` | `0.04401458113` | `1.924711703` |
| `21` | `21.58767785` | `21.15425068` | `0.4334271674` | `2.597926414e-17` | `2.672866599e-17` | `0.01738257219` | `1.950731785` |
| `28` | `29.86797814` | `28.70750526` | `1.160472879` | `1.535397434e-16` | `1.575706197e-17` | `0.02695150597` | `1.859156637` |
| `35` | `68.58573077` | `68.4935813` | `0.09214947081` | `1.856003372e-16` | `8.327883983e-19` | `0.01063079187` | `1.970928` |
| `42` | `84.39469072` | `83.98487494` | `0.4098157825` | `9.001338925e-17` | `2.75335073e-18` | `0.002997968479` | `1.966871595` |
| `49` | `1.733236199` | `1.48327922` | `0.2499569785` | `6.503293546e-17` | `4.314380109e-16` | `0.3679923462` | `1.546508527` |
| `56` | `99.52630135` | `98.4248672` | `1.101434147` | `9.398639019e-17` | `7.503420283e-19` | `0.004343042666` | `1.956755647` |
| `63` | `190.4010746` | `190.3627316` | `0.03834295947` | `7.764805703e-17` | `1.721649744e-18` | `0.002397281161` | `1.989534165` |

**Table 8 (Package 424 — Excised-Center Static Exterior Counterexample Across $`q = \pm 1`$ and $`r = 1.2..128`$ at $`n = 32`$ (`shells`)).**
*With the center removed, zero energy flux coexists with constant internal torque flux `-q`, positive annular energy (`0.2472455394` on $`[1.2, 2.4]`$), $`r\phi \to q`$, and $`r^4 F \to 1/8 = 0.125`$ (`0.1250072057` at $`r = 128`$). Audit maxima (`packet_424/raw/data.json`): `current sign` `0` (exact), `F integral` $`\le 2.363 \times 10^{-12}`$, `pressure` $`\le 1.111 \times 10^{-16}`$, `boundary` `0` (exact), `F consistency` $`\le 1.111 \times 10^{-16}`$, `grid` $`\le 2.382 \times 10^{-12}`$, `tail` $`\le 3.726 \times 10^{-10}`$, `coefficient` $`\le 7.206 \times 10^{-6}`$, `mirror` `0` (exact).*

| $`q`$ | $`r`$ | Annulus Work | Torque Flux | $`r\phi`$ | $`r^4 p`$ | $`r^3\Phi\cdot L`$ | $`r^4 F`$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `-1` | `1.2` | `0.2472455394` | `1` | `-1.061974241` | `0.5815487408` | `-0.9286816717` | `0.260505022` |
| `-1` | `2` | `0.1273408753` | `1` | `-1.006418886` | `0.5080666152` | `-0.9644792319` | `0.1577198412` |
| `-1` | `4` | `0.06257108588` | `1` | `-1.000391262` | `0.5004892373` | `-0.9899949311` | `0.1325253157` |
| `-1` | `16` | `0.01562506929` | `1` | `-1.000001526` | `0.5000019074` | `-0.9993506084` | `0.1254616696` |
| `-1` | `64` | `0.003906250068` | `1` | `-1.000000006` | `0.5000000075` | `-0.9999593164` | `0.1250288242` |
| `-1` | `128` | `0.001953125002` | `1` | `-1.00000000037` | `0.5000000005` | `-0.9999898279` | `0.1250072057` |
| `1` | `1.2` | `0.2472455394` | `-1` | `1.061974241` | `0.5815487408` | `-0.9286816717` | `0.260505022` |
| `1` | `2` | `0.1273408753` | `-1` | `1.006418886` | `0.5080666152` | `-0.9644792319` | `0.1577198412` |
| `1` | `4` | `0.06257108588` | `-1` | `1.000391262` | `0.5004892373` | `-0.9899949311` | `0.1325253157` |
| `1` | `16` | `0.01562506929` | `-1` | `1.000001526` | `0.5000019074` | `-0.9993506084` | `0.1254616696` |
| `1` | `64` | `0.003906250068` | `-1` | `1.000000006` | `0.5000000075` | `-0.9999593164` | `0.1250288242` |
| `1` | `128` | `0.001953125002` | `-1` | `1.00000000037` | `0.5000000005` | `-0.9999898279` | `0.1250072057` |

---

<a id="p425"></a>
## 5. Package 425: Angular-Sector Flux Rigidity, Multi-Patch Second-Order Counterexamples, and Third-Order Separation

### 5.1 Tier I — Exact Continuum Theorems (Package 425 `FLUX.md`, `COMMON.md`, `PATCH.md`, `THIRD.md`, `DEGREE.md`, `REJECTED.md`)

On a compact ring supported away from the axis $`\rho = 0`$ with quiescent exterior, consider smooth initial Cauchy data $`N = (\sin f\cos\psi, \sin f\sin\psi, \cos f)`$, $`f = f(\rho, z)`$, $`\psi = \chi(\rho, z) + \theta(\varphi)`$, $`u = \theta'(\varphi)`$, $`\int_0^{2\pi} u\,d\varphi = 2\pi m`$ ($`m \in \mathbb{Z}`$), and $`K = e_3\times N`$. With meridional area element $`dA = d\rho\,dz`$, $`M = I_2 + G_\rho G_\rho^\top + G_z G_z^\top`$, $`A = \det M`$, $`B = K^\top(\mathrm{adj}\,M)K`$, $`q = \Pi\cdot K`$, $`c = A + \Pi^\top M\Pi`$, $`b = B + q^2`$, and $`h^2 = c + b u^2/\rho^2`$, the work $`W`$ and axial Noether charge $`Q`$ per radian obey at $`t = 0`$

```math
W_t = \partial_\varphi I, \qquad Q_t = \partial_\varphi J, \qquad I = u\int \frac{q}{\rho}\,dA, \qquad J = u\int \frac{b}{\rho h}\,dA,
```

```math
I_t = R + \partial_\varphi Z, \qquad R = 2\int T_{\rho\varphi}\frac{dA}{\rho}, \qquad Z = \int T_{\varphi\varphi}\frac{dA}{\rho}, \qquad T_{\varphi\varphi} = 1 - \frac{A - u^2 q^2/\rho^2}{h}.
```

**Theorem 5.1 (Sector Sign Rigidity and Single-Amplitude Common-Profile Uniformity).**
1. *(Sign rigidity and common-profile step locking.)* Whenever $`K \not\equiv 0`$, $`J/u > 0`$ strictly on every meridian; hence $`Q_t = 0`$ on every azimuthal sector forces $`u \equiv 0`$ if $`m = 0`$ and strict sign $`m u(\varphi) > 0`$ everywhere if $`m \neq 0`$. If $`(c, b)`$ share a common meridional profile across all azimuths (or any single strictly monotone response $`J(u)`$ without flat intervals), then $`\frac{dJ}{du} = \int \frac{bc}{\rho(c + b u^2/\rho^2)^{3/2}}\,dA > 0`$ forces $`u \equiv m`$. The same strict monotonicity holds when initial velocity $`V`$ with $`V^\top M^{-1} V < 1`$ is prescribed instead of $`\Pi`$ (replacing $`b, h`$ by $`D_1, \sqrt{D}`$).
2. *(Arbitrary-polarization single-amplitude rigidity with nonzero shear.)* Let $`\Pi = C(\varphi)Y(\rho, z)`$ for any smooth compactly supported tangent field $`Y \not\equiv 0`$ rotated with $`N`$ (allowing arbitrary two-component polarization, open zeros of $`Y`$, and nonzero shear $`R`$) and any smooth real $`C(\varphi)`$. Writing $`x = C^2`$, $`l = Y^\top M Y`$, $`k = (Y\cdot K)^2`$, the partial derivative $`Z_x > 0`$ holds strictly, and the **two** sector conditions $`Q_t = 0`$ and $`W_{tt} = 0`$ (even without requiring $`W_t = 0`$) force $`u \equiv m`$ and $`C \equiv \mathrm{const}`$: fixing $`J`$ yields a smooth single-valued graph $`u(x)`$, integrating $`\partial_\varphi Z = I_t - R(u(x), x)`$ around the closed circle gives
   ```math
   \int_0^{2\pi} (\partial_\varphi Z)^2\,d\varphi = \oint \bigl(I_t - R(u(x), x)\bigr)\,d\bigl[Z(u(x), x)\bigr] = 0,
   ```
   forcing $`Z`$ constant on the image of $`x`$. When $`J = 0`$ ($`u \equiv 0`$) or $`k \equiv 0`$, $`Z(u(x), x)`$ is strictly increasing in $`x`$ directly; in the remaining branch $`J \neq 0`$ and $`k \not\equiv 0`$, analytic continuation to $`c_* = \sqrt{x} \to \infty`$ satisfies $`u = O(1/c_*)`$ and $`c_*(Z_\infty - Z) \to +\infty`$ (via Fatou's lemma on horizontal segments terminating at $`\partial\{Y \neq 0\}`$), ruling out any nondegenerate constant interval of $`Z(u(x), x)`$.

**Theorem 5.2 (Nonuniform Multi-Patch Counterexamples Through Second Order and Third-Order Subdivision Separation).**
1. *(Arbitrary small nonuniform step with matched $`W, Q`$ and vanishing first/second derivatives.)* For any $`m \neq 0`$, place three disjoint pairs of smooth equatorial momentum patches inside an odd-$`z`$ plateau $`f = \pi/2`$ (at two distinct radii $`\rho_1 \neq \lvert m\rvert`$ and $`\rho_2`$, with two distinct baseline amplitudes at $`\rho_1`$, guaranteeing full rank `3` for neutral $`y = 0`$ and full rank `6` for shifted charged pairs $`(p_i + y_i, -p_i + y_i)`$). Solving the smooth ODE in $`u`$ yields, for **any** smooth $`u(\varphi)`$ sufficiently close to $`m`$ with mean $`m`$, smooth compact Cauchy data matching the uniform-$`u = m`$ control in $`W, Q, J, Z, I`$ (with zero or nonzero $`Q`$, and zero full-vector transverse charge by odd-$`z`$ symmetry) and obeying
   ```math
   W = W_*, \qquad Q = Q_*, \qquad W_t = Q_t = W_{tt} = Q_{tt} = 0
   ```
   at every azimuth. Placing the same patches inside an upper flattened band of a smooth meridional map of degree $`\pm 1`$ ($`\chi = \pm\gamma`$ modified smoothly inside the flat $`f = \pi/2`$ band with odd-$`z`$ $`T_{\rho\varphi}`$, giving $`R = 0`$) extends the axial-charge construction directly to nonzero meridional degree.
2. *(Third-order separation by fine $`z`$-subdivision.)* Adding a fourth $`u`$-independent pair and replacing each of its patches by $`n`$ compressed $`z`$-copies of identical amplitude preserves every initial budget and every derivative through second order identically, while changing the third-order axial-charge derivative per radian by
   ```math
   Q_n^{(3)} - Q_1^{(3)} = -2(n^2 - 1) u'(\varphi) \int_{\text{4th pair}\;\cup\;\text{refl.}} \frac{P_z^2}{\rho\,d^3(1 + P^2)^{5/2}}\,dA \qquad (d = \sqrt{1 + u^2/\rho^2}),
   ```
   integrated over the fourth pair together with its odd-$`z`$ reflection in the zero-degree odd-$`z`$ ring (or over the single upper fourth pair alone in the nonzero-degree upper-band construction of Theorem 5.2(1)). For any nonconstant $`u`$, comparing $`n = 1`$ and $`n = 2`$ guarantees that at least one smooth preparation breaks sector constancy at $`O(t^3)`$. $`\square`$

### 5.2 Tier II — Verified Numerical Certificates (Package 425 `raw/data.json`, Tables 9–11)

All `32` `jets`, both `blocks` (`y = 0, 0.01`), and all `9` `split` records (`n = 80, 128, 176`) are recomputed independently from scratch in pure Python stdlib.

**Table 9 (Package 425 — Local Sector Axial Current, Strict Monotonicity $`dJ/du > 0`$, Azimuthal Stress, and Amplitude Derivative $`\partial_x T_{\varphi\varphi} > 0`$ (`jets`, Sampled `8` of `32`)).**
*Across all `32` tangent jets of both signs of $`u`$, $`J u > 0`$, $`dJ/du > 0`$, and $`\partial_x T_{\varphi\varphi} > 0`$ hold strictly with identity residuals below $`10^{-15}`$. Audit maxima (`packet_425/raw/data.json`): `determinant` $`\le 8.882 \times 10^{-16}`$, `sign` $`\le 4.441 \times 10^{-16}`$, `stress` $`\le 8.882 \times 10^{-16}`$, `law` $`\le 6.662 \times 10^{-16}`$, `monotone` $`\le 2.221 \times 10^{-16}`$, `stress_x` $`\le 2.221 \times 10^{-16}`$.*

| Jet $`i`$ | Step $`u`$ | Local Current $`J`$ | Slope $`dJ/du`$ | Stress $`T_{\varphi\varphi}`$ | Derivative $`\partial_x T_{\varphi\varphi}`$ |
|---:|---:|---:|---:|---:|---:|
| `0` | `1.555145438` | `1.053867869` | `0.1662691671` | `1.169539064` | `0.9740140796` |
| `4` | `0.730649484` | `0.07875664738` | `0.1055053658` | `-1.011572553` | `0.29500537` |
| `8` | `-0.2846957822` | `-0.06316425459` | `0.2206638491` | `-0.6554342868` | `0.2816363165` |
| `12` | `-1.225677081` | `-0.6400370885` | `0.4408830467` | `-0.217226858` | `0.3875639572` |
| `16` | `-1.846505374` | `-0.5002891605` | `0.223314468` | `0.4108324781` | `0.2576525686` |
| `20` | `-1.985017196` | `-0.0003978536303` | `0.0002003909363` | `-0.7231613512` | `0.02281204424` |
| `24` | `-1.605032562` | `-0.3303287376` | `0.1931558511` | `0.06142232708` | `0.2495885625` |
| `28` | `-0.8058053671` | `-0.2588807652` | `0.3133179876` | `-0.5096327523` | `0.2022121915` |

**Table 10 (Package 425 — Three-Pair Six-Amplitude Point-Sample Jacobian Determinants and Level-Set Continuation Over $`\Delta u = 0.001`$ (`blocks`)).**
*Both $`3\times 3`$ diagonal blocks and the full $`6\times 6`$ matrix are strictly nonsingular (`0.1712885328` at $`y = 0`$, `0.1711753159` at $`y = 0.01`$ with $`Q = 0.04, I = 0.007222222222`$), while all five conserved sector levels remain invariant to `< 9e-16` along a smooth amplitude shift `> 0.0123`. Audit maxima (`packet_425/raw/data.json`): `blocks` `0` (exact), `charge` $`\le 4.788 \times 10^{-16}`$, `flux` $`\le 7.373 \times 10^{-17}`$, `level` $`\le 8.882 \times 10^{-16}`$, `Lt` $`\le 2.939 \times 10^{-16}`$, `local` $`\le 8.882 \times 10^{-16}`$, `residual` $`\le 4.702 \times 10^{-15}`$.*

| Shift $`y`$ | $`Q`$ | $`I`$ | Block `1` Det | Block `2` Det | Full `6×6` Det | $`\lVert\Delta x\rVert`$ | Max Level Residual |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `0` | `4.440892099e-16` | `0` | `-0.1759112385` | `-0.9737213735` | `0.1712885328` | `0.0123059276` | `8.881784197e-16` |
| `0.01` | `0.04` | `0.007222222222` | `-0.1758094278` | `-0.9735967927` | `0.1711753159` | `0.01231095793` | `8.881784197e-16` |

**Table 11 (Package 425 — Fine $`z`$-Subdivision Scaling of the Third-Order Charge Derivative Across $`n = 1, 2, 3`$ and `80, 128, 176` Nodes (`split`)).**
*Holding $`W`$ (`0.5398586762`) and $`J`$ (`1.041606233`) fixed across $`n = 1, 2, 3`$, both halves of the $`L_{tt}`$ integral agree (`-0.6032680139`, `-2.413072056`, `-5.429412125`) and their $`u`$-derivative scales strictly as $`n^2`$ (`-0.7903139657`, `-3.161255863`, `-7.112825692`). Audit maxima (`packet_425/raw/data.json`): `halves` $`\le 4.667 \times 10^{-11}`$, `IBP` $`\le 4.667 \times 10^{-11}`$, `d_du` $`\le 7.445 \times 10^{-11}`$, `level_z` $`\le 2.776 \times 10^{-15}`$, `scale` $`\le 1.111 \times 10^{-11}`$.*

| Nodes | Copies $`n`$ | $`W`$ (no $`\rho`$) | $`J`$ | First Term $`X`$ | Second Term $`Y`$ | Sum Derivative $`\partial_u(X + Y)`$ |
|---:|---:|---:|---:|---:|---:|---:|
| `80` | `1` | `0.5398586762` | `1.041606233` | `-0.6032680139` | `-0.6032680139` | `-0.7903139657` |
| `80` | `2` | `0.5398586762` | `1.041606233` | `-2.413072056` | `-2.413072056` | `-3.161255863` |
| `80` | `3` | `0.5398586762` | `1.041606233` | `-5.429412125` | `-5.429412125` | `-7.112825692` |
| `128` | `1` | `0.5398586762` | `1.041606233` | `-0.6032680139` | `-0.6032680139` | `-0.7903139657` |
| `128` | `2` | `0.5398586762` | `1.041606233` | `-2.413072056` | `-2.413072056` | `-3.161255863` |
| `128` | `3` | `0.5398586762` | `1.041606233` | `-5.429412125` | `-5.429412125` | `-7.112825692` |
| `176` | `1` | `0.5398586762` | `1.041606233` | `-0.6032680139` | `-0.6032680139` | `-0.7903139657` |
| `176` | `2` | `0.5398586762` | `1.041606233` | `-2.413072056` | `-2.413072056` | `-3.161255863` |
| `176` | `3` | `0.5398586762` | `1.041606233` | `-5.429412125` | `-5.429412125` | `-7.112825692` |

---

<a id="p426"></a>
## 6. Package 426: Fourth-Order Strip Compression, Matched-Stress Sign Reversal, Axis-Ward Rarefaction, and Emergent Rank-2 Form

### 6.1 Tier I — Exact Continuum Theorems (Package 426 `LOCAL.md`, `STRIP.md`, `WHOLE.md`, `REJECTED.md`)

In laboratory Cartesian coordinates with physical volume $`d^3x`$, work density $`e > 0`$, causal work velocity $`b = S/e`$ ($`\lvert S\rvert \le e`$), and integral moments $`M_w = \int w e\,d^3x`$ ($`\dot M_w = \int \partial_i w\,S_i`$, $`\ddot M_w = \int \partial_{ij} w\,T_{ij}`$), define the physical-volume work-flow compression along $`\dot X(t, x) = b(t, X)`$, $`X(0, x) = x`$, by

```math
C(t, x) = \log\frac{e(t, X(t, x))}{e(0, x)} = -\int_0^t \mathrm{div}\,b(\tau, X)\,d\tau = -\log\det D_x X.
```

Pure shear, rigid rotation, and any incompressible transport satisfy $`C \equiv 0`$. On a smooth locally homogeneous open patch inside a compactly supported finite-work toroidal tube (e.g., inside the south-pole core disk $`s < s_1`$ of a degree-$`\pm 1`$ meridional tube with disjoint smooth azimuthal strips and optional opposite-$`\Pi`$ $`z`$-copies for exact zero internal charge at every azimuth), set initially $`N(0) \equiv N_0`$, $`G_i = 0`$, and $`\Pi(0, x) = P\,[E_1\cos\beta(x) + E_2\sin\beta(x)]`$ with constant $`P > 0`$, $`h_0 = \sqrt{1 + P^2}`$, $`v = P/h_0`$, $`e_0 = h_0 - 1`$, and orthonormal $`E_1, E_2 \in T_{N_0} S^2`$. Every choice of smooth $`\beta(x)`$ produces **identical** pointwise initial $`e = e_0`$, $`S = 0`$, $`T = (1 - 1/h_0)I`$, and identical integral moments through second order (and third derivative of $`e`$ vanishes by time-reversal plus target-$`\pi`$-rotation parity).

**Theorem 6.1 (Fourth-Order Work-Flow Compression Law, Matched-Stress Reversal, and Axis-Ward Azimuthal Rarefaction).**
Let $`g = \nabla\beta`$, Euclidean Hessian $`H = \nabla^2\beta`$, $`\sigma = (\mathrm{tr}\,H)^2 - \mathrm{tr}(H^2)`$, $`A = g\otimes g - \lvert g\rvert^2 I`$, and $`F = \mathrm{div}\,A = g\,\Delta\beta - H g`$ ($`\mathrm{div}\,F = \sigma`$). Before signals from the patch boundary arrive,
```math
T = \left(1 - \frac{1}{h_0}\right)I + \frac{v^2}{h_0}t^2 A + O(t^4), \qquad S = -\frac{v^2}{3 h_0}t^3 F + O(t^5), \qquad e = e_0 + \frac{v^2}{12 h_0}t^4\sigma + O(t^6),
```
```math
X = x - \frac{v^2}{12 h_0 e_0}t^4 F + O(t^6), \qquad C(t, x) = \frac{h_0 + 1}{12 h_0^3}t^4\sigma + O(t^6).
```
In particular:
1. *(Matched-gradient opposite compression.)* Inside a local ball on the toroidal plateau with tangent coordinate $`y`$, the two preparations $`\beta_\pm = \frac{\lambda}{2}(x^2 \pm z^2)`$ ($`\lambda \neq 0`$) share identical $`\lvert\nabla\beta_\pm\rvert^2 = \lambda^2(x^2 + z^2)`$ and fixed center yet yield opposite leading compression $`\sigma_\pm = \pm 2\lambda^2`$ entirely within the cross-section (zero $`y`$-transport).
2. *(Axis-ward drift with rarefaction.)* For a purely azimuthal profile $`\beta = B(\varphi)`$ in cylindrical coordinates, the covariant Euclidean Hessian yields $`F = (B'^2/\rho^3)e_\rho`$ and $`\sigma = -2 B'^2/\rho^4 < 0`$ everywhere $`B' \neq 0`$: leading work flux points radially inward toward the axis while physical work density **decreases** (inner layers drift inward faster than outer layers; azimuthal arc shortening offsets only one-third of radial stretching at leading order). By contrast, linear $`\beta = k y`$ gives $`\sigma = 0`$ and exact zero compression before boundary arrival.

**Theorem 6.2 (Global Two-Sign Necessity, Label-Free Concentration, and Emergent Spatial Rank-2 Area Form).**
1. *(Compulsory two-sign structure and label-free variance growth.)* For any nonconstant smooth $`\beta`$ compactly supported strictly inside the homogeneous plateau, two integrations by parts give, for every center $`x_* \in \mathbb{R}^3`$,
   ```math
   \int \sigma\,d^3x = 0, \qquad \int \lvert x - x_*\rvert^2\sigma\,d^3x = -4\int \lvert\nabla\beta\rvert^2\,d^3x < 0,
   ```
   forcing both open compression ($`\sigma > 0`$) and open rarefaction ($`\sigma < 0`$) zones. Before boundary signals arrive, comparing against the homogeneous control ($`\beta \equiv 0`$, $`\delta e = e_\beta - e_{\mathrm{ref}}`$) yields without trajectories
   ```math
   \int \lvert x - x_*\rvert^2 \delta e\,d^3x = -\frac{v^2}{3 h_0}t^4\int \lvert\nabla\beta\rvert^2\,d^3x + O(t^6), \qquad \int (e_\beta^2 - e_{\mathrm{ref}}^2)\,d^3x = \frac{v^4}{144 h_0^2}t^8\int \sigma^2\,d^3x + O(t^{10}) > 0,
   ```
   excluding any volume-preserving rearrangement of densities.
2. *(Decoupling of work compression from emergent spatial rank `2`.)* With orientation $`E_2 = N_0\times E_1`$, the spatial area form $`\mathcal{F}_{ij} = N\cdot(G_i\times G_j)`$ obeys
   ```math
   \mathcal{F} = -\frac{v^2}{6 h_0^2}t^4\,d_x\lvert g\rvert^2 \wedge d_x\beta + O(t^6).
   ```
   Thus the compressing preparation $`\beta_+`$ maintains $`\mathcal{F} \equiv 0`$ locally, whereas the rarefying saddle preparation $`\beta_-`$ births spatial rank `2` via $`\mathcal{F}_{xz} = \frac{2v^2}{3 h_0^2}\lambda^3 x z\,t^4 + O(t^6)`$ wherever $`xz \neq 0`$ (proving local rank creation without asserting closed fibres or Hopf linking). $`\square`$

### 6.2 Tier II — Verified Numerical Certificates (Package 426 `raw/data.json`, Tables 12–13)

All `12` exact rational Cauchy series `jets` (`fractions.Fraction` up to degree `4`) and all `3` separable 3D `profiles` (`n = 80, 128, 176`) are recomputed independently from scratch in pure Python stdlib.

**Table 12 (Package 426 — Exact Rational Cauchy Series Coefficients $`e_4`$, $`S_3`$, and Spatial Area Form $`\mathcal{F}_4`$ Without Factorial Factors Across `12` Local Preparations (`jets`)).**
*Every rational entry is derived directly from the 3D embedded Euler–Lagrange Cauchy recursion and matches Theorems 6.1–6.2 with **exact zero** rational residual (`plus` vs. `minus`: $`e_4 = \pm 6/125`$ at $`P = 3/4`$ and $`\pm 120/2197`$ at $`P = 12/5`$, with $`\mathcal{F}_{4,zx} = 0`$ vs. `-192/625` and `-4800/28561`; `angular` at $`\rho = 2, B' = 4, B'' = 12`$ gives inward $`S_{3,x} = -24/125`$ and rarefying $`e_4 = -6/125`$). Audit maxima (`packet_426/raw/data.json`): `normalization` `0` (exact), `work` `0` (exact), `stress` `0` (exact), `flow` `0` (exact), `area` `0` (exact), `pair` `0` (exact), `xz` `0` (exact), `inward` `0` (exact), `volume` `0` (exact).*

| Case | $`P`$ | $`e_4`$ | $`S_{3,x}`$ | $`S_{3,y}`$ | $`S_{3,z}`$ | $`\mathcal{F}_{4,yz}`$ | $`\mathcal{F}_{4,zx}`$ | $`\mathcal{F}_{4,xy}`$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `plus` | `3/4` | `6/125` | `-12/125` | `0` | `-24/125` | `0` | `0` | `0` |
| `minus` | `3/4` | `-6/125` | `12/125` | `0` | `24/125` | `0` | `-192/625` | `0` |
| `angular` | `3/4` | `-6/125` | `-24/125` | `0` | `0` | `0` | `0` | `192/625` |
| `line` | `3/4` | `0` | `0` | `0` | `0` | `0` | `0` | `0` |
| `center` | `3/4` | `18/125` | `0` | `0` | `0` | `0` | `0` | `0` |
| `mixed` | `3/4` | `-66/125` | `12/125` | `48/125` | `36/125` | `336/625` | `-336/625` | `336/625` |
| `plus` | `12/5` | `120/2197` | `-240/2197` | `0` | `-480/2197` | `0` | `0` | `0` |
| `minus` | `12/5` | `-120/2197` | `240/2197` | `0` | `480/2197` | `0` | `-4800/28561` | `0` |
| `angular` | `12/5` | `-120/2197` | `-480/2197` | `0` | `0` | `0` | `0` | `4800/28561` |
| `line` | `12/5` | `0` | `0` | `0` | `0` | `0` | `0` | `0` |
| `center` | `12/5` | `360/2197` | `0` | `0` | `0` | `0` | `0` | `0` |
| `mixed` | `12/5` | `-1320/2197` | `240/2197` | `960/2197` | `720/2197` | `8400/28561` | `-8400/28561` | `8400/28561` |

**Table 13 (Package 426 — Compactly Supported 3D Bump Integrals Confirming Theorem 6.2(1) Across `80, 128, 176` Nodes (`profiles`)).**
*For $`\beta(x, y, z) = \prod_{i=1}^3 \exp(1 - (1 - x_i^2)^{-1})`$, $`\int\sigma\,d^3x \to 0`$, $`\int\lvert x\rvert^2\sigma\,d^3x = -4\int\lvert\nabla\beta\rvert^2\,d^3x = -35.12043602`$ (`8.780109004` gradient integral), and $`\int\sigma^2\,d^3x = 1922.583987 > 0`$. Audit maxima (`packet_426/raw/data.json`): `zero mass` $`\le 7.116 \times 10^{-10}`$, `moment` $`\le 8.710 \times 10^{-10}`$, `grid` $`\le 7.365 \times 10^{-9}`$.*

| Nodes $`n`$ | $`\int \lvert\nabla\beta\rvert^2`$ | $`\int \sigma`$ | $`\int \lvert x\rvert^2 \sigma`$ | $`\int \sigma^2`$ |
|---:|---:|---:|---:|---:|
| `80` | `8.780109004` | `7.115836809e-10` | `-35.12043602` | `1922.583987` |
| `128` | `8.780109004` | `4.618527782e-14` | `-35.12043602` | `1922.583987` |
| `176` | `8.780109004` | `-1.634248292e-13` | `-35.12043602` | `1922.583987` |

---

<a id="p427"></a>
## 7. Package 427: Coincident Work-and-Colour Transport, Smooth Closed Moving Tube, and Finite Loop Lifetime Bound

### 7.1 Tier I — Exact Continuum Theorems (Package 427 `MATCH.md`, `BOUND.md`, `LOOP.md`, `REJECTED.md`)

In the laboratory frame on an open spacetime region where $`N`$ has spatial rank `2`, $`D > 0`$, and $`V = N_t \neq 0`$ (or $`\{V \neq 0\}`$ is dense), write $`G = d_x N`$, $`A = G G^\top`$, $`b = S/e`$, and stereographic coordinate $`w`$.

**Theorem 7.1 (Pointwise Isotropy Criterion, Wave-Map Null-Square System, and Instantaneous Circular Departure).**
1. *(Event-wise and open-region equivalence.)* Using $`V + G S/e = (e I - A)\Pi/(he)`$, exact co-transport of colour by the work velocity holds at an event with $`V \neq 0`$ if and only if the target spacetime pullback is positive isotropic:
   ```math
   V + G\frac{S}{e} = 0 \quad \Longleftrightarrow \quad A - V V^\top = \lambda I \quad (\lambda > 0),
   ```
   in which case $`\sqrt{D} = 1 + \lambda`$, $`\Pi = V`$, $`e = \lambda + \lvert V\rvert^2`$, and $`\lvert b\rvert^2 = \lvert V\rvert^2/e < 1`$. On an open spacetime region with dense $`V \neq 0`$, $`L_i = G_i`$, so the full $`\mathcal{L}_0`$ Euler–Lagrange system with exact co-transport is equivalent to the overdetermined stereographic pair
   ```math
   \partial w \cdot \partial w = 0, \qquad \Box w = 0
   ```
   (bilinear Minkowski contraction without conjugation).
2. *(Immediate departure on a curved circular slice.)* Taking $`w = \gamma(\rho - R) + iz`$, $`w_t = -\gamma c`$ ($`0 < \lvert c\rvert < 1`$, $`\gamma = (1 - c^2)^{-1/2}`$) on a toroidal neighbourhood of $`\rho = R, z = 0`$ satisfies the event-wise criterion identically with $`b = c e_\rho`$, yet the full graph-metric Euler–Lagrange equation immediately produces
   ```math
   w_{tt} = \frac{\gamma/\rho}{1 + \lvert V\rvert^2/(1 + \lambda)}, \qquad \partial_t(\partial w\cdot\partial w) = 2\gamma c\,w_{tt} \neq 0,
   ```
   breaking co-transport instantaneously (unlike the straight planar wave $`w = \gamma(x - ct) + iz`$).

**Theorem 7.2 (Finite Co-Transport Lifetime Ceiling on Any Closed Regular Colour Loop and Smooth Moving-Tube Realization).**
1. *(Compulsory bend separation and strict finite lifetime bound.)* Suppose exact co-transport holds on an open spacetime neighbourhood of the entire history of one closed regular preimage component over duration $`T > 0`$. Setting $`p_{\mathrm{n}} = \partial^\sharp w`$, $`H = \partial^2 w`$, and null sheet tangents $`k_+, k_-`$ ($`k_+\cdot k_- = -1`$), differentiating $`\partial w\cdot\partial w = 0`$ gives $`0 = \frac{1}{2}\Box(\partial w\cdot\partial w) = 2 H(k_+, k_+) H(k_-, k_-)`$, forcing both zero mean curvature $`\mathrm{II}_{+-} = 0`$ and pointwise vanishing of at least one pure null second fundamental form ($`\mathrm{II}_{++} = 0`$ or $`\mathrm{II}_{--} = 0`$). Parametrizing the moving closed spatial loop $`X(t, \sigma)`$ with $`X_t\cdot X_\sigma = 0`$ and $`d\sigma = d\ell/\sqrt{1 - \lvert b\rvert^2} = (e/\lvert B\rvert)\,d\ell`$ conserves both the work-per-colour-area period $`L`$ and the loop-averaged drift $`p = \frac{1}{L}\oint b\,d\sigma`$ ($`\lvert p\rvert < 1`$), solves $`X(t, \sigma) = \frac{1}{2}(a(\sigma + t) + d(\sigma - t))`$ with $`\lvert a'\rvert = \lvert d'\rvert = 1`$, and forces the exact bend-avoidance law
   ```math
   \lvert a''(\sigma + t)\rvert\,\lvert d''(\sigma - t)\rvert = 0.
   ```
   Since neither $`a'`$ nor $`d'`$ can be constant on a closed regular curve, projecting $`d'`$ onto a constant arc of length $`2T`$ forces $`L\lvert p\rvert > 4T - L`$ (equality ruled out by continuity), yielding the strict universal lifetime ceiling
   ```math
   T < \frac{L(1 + \lvert p\rvert)}{4} < \frac{L}{2} \qquad \bigl(T < L/4 \text{ when } p = 0\bigr).
   ```
   In particular, no real-analytic closed colour loop admits continuous co-transport on any positive time interval.
2. *(Smooth compactly supported finite-work moving tube with exact closed-loop co-transport.)* Taking $`0 < \delta < L/8`$ and smooth flat-ended half-period $`\pi`$-turns $`\alpha_1, \alpha_2`$ staggered by $`L/4`$, $`a'(s) = (\cos\alpha_1, 0, \sin\alpha_1)`$, $`d'(s) = (0, \cos\alpha_2, \sin\alpha_2)`$ defines an embedded closed sheet $`Y(t, \sigma) = (t, \frac{1}{2}(a(\sigma + t) + d(\sigma - t)))`$ with $`u\cdot v = 0`$ on $`\lvert t\rvert < L/8 - \delta`$, zero total normal holonomy $`\oint \omega = 0`$ (hence a periodic parallel normal frame $`n_1, n_2`$), and normal coordinates $`Z = Y + y^1 n_1 + y^2 n_2`$ whose shape operator satisfies $`S_y^2 = 0`$ and $`\det(I - S_y) = 1`$. Consequently $`w = y^1 + i y^2`$ solves $`\partial w\cdot\partial w = 0`$ and $`\Box w = 0`$ identically in a thin open tube of neighbouring closed loops; extending $`w`$ smoothly to the opposite pole via $`h(r) e^{i\arg w}`$ outside a larger radius and cutting off $`\Pi`$ smoothly inside yields finite-work quiescent-infinity Cauchy data whose exact free evolution exhibits closed-loop co-transport on a positive open time interval (without asserting persistence up to the sheet's formal bend-overlap time). $`\square`$

### 7.2 Tier II — Verified Numerical Certificates (Package 427 `raw/data.json`, Tables 14–16)

All `4` `round` slices, all `40` `tube` records, and all `9` `integral` records (`n = 48, 80, 112`) are recomputed independently from scratch in pure Python stdlib.

**Table 14 (Package 427 — Instantaneous Circular Slice at $`\rho = 2`$ Confirming Zero Initial Slip and Immediate Null-Square Departure (`round`)).**
*Across $`c \in \{-0.8, 0.2, 0.6, 0.9\}`$, initial slip vanishes to `< 3.6e-15`, while $`\partial_t(\partial w\cdot\partial w) = 2\gamma c w_{tt}`$ takes nonzero values of both signs (`-0.9174311927` to `+1.07398568`) and a short $`2\times 10^{-4}`$ acceleration step creates immediate slip `7.898695978e-07` to `8.807812859e-06`. Audit maxima across `round` and `tube` (`packet_427/raw/data.json`): `slip` $`\le 3.553 \times 10^{-15}`$, `iso` $`\le 1.333 \times 10^{-15}`$, `flux` $`\le 3.873 \times 10^{-13}`$, `weight` $`\le 3.242 \times 10^{-14}`$, `Pi` $`\le 4.264 \times 10^{-14}`$, `det` $`\le 5.063 \times 10^{-14}`$, `acc` $`\le 5.274 \times 10^{-15}`$, `loss` $`\le 2.199 \times 10^{-14}`$, `speed` $`\le 7.772 \times 10^{-16}`$.*

| Speed $`c`$ | Initial Slip | Acceleration $`w_{tt}`$ | $`\partial_t(\partial w\cdot\partial w)`$ | Step Slip Probe |
|---:|---:|---:|---:|---:|
| `-0.8` | `4.440892099e-16` | `0.3440366972` | `-0.9174311927` | `8.807812859e-06` |
| `0.2` | `3.330669074e-16` | `0.4938487385` | `0.2016129032` | `7.898695978e-07` |
| `0.6` | `0` | `0.4310344828` | `0.6465517241` | `6.206306915e-06` |
| `0.9` | `3.552713679e-15` | `0.2600775026` | `1.07398568` | `8.42618808e-06` |

**Table 15 (Package 427 — Local Normal-Coordinate Verification Inside the Moving Closed Tube at $`y = (0.021, -0.016)`$ (`tube`, Sampled `7` of `40`)).**
*Despite nonzero off-sheet metric shear (`0.05026548246` to `0.07490108024`), the null-coordinate Jacobian determinant stays $`1/4`$ (`volume` error `< 1.2e-16`), and the wave operator, graph-metric Euler–Lagrange residual, and colour-transport slip all vanish to `< 8e-15`. Audit maxima across all `40` tube points (`packet_427/raw/data.json`): `box` $`\le 3.553 \times 10^{-15}`$, `inverse` $`\le 6.662 \times 10^{-16}`$, `volume` $`\le 1.111 \times 10^{-16}`$, `graph` $`\le 7.439 \times 10^{-15}`$.*

| $`\sigma`$ | $`t`$ | Metric Shear | Volume Error | Wave Residual | Graph EOM | Slip |
|---:|---:|---:|---:|---:|---:|---:|
| `7.64` | `0` | `0.06000303203` | `5.551115123e-17` | `7.401350428e-31` | `3.893639722e-16` | `2.220446049e-16` |
| `1.82` | `0` | `0.06345845279` | `0` | `4.440892099e-16` | `1.887379142e-15` | `2.497050205e-16` |
| `4` | `0` | `0.05026548246` | `0` | `3.447219236e-47` | `1.757605741e-15` | `2.220446049e-16` |
| `6.13` | `0` | `0.0571653704` | `5.551115123e-17` | `6.902532921e-31` | `6.77236045e-15` | `8.881784197e-16` |
| `0.02` | `0.3` | `0.07490108024` | `5.551115123e-17` | `1.48041094e-32` | `2.766847774e-15` | `2.220446049e-16` |
| `3.34` | `0.3` | `0.06000303203` | `1.110223025e-16` | `4.104908482e-31` | `1.425428594e-15` | `6.661338148e-16` |
| `6.12` | `0.3` | `0.06345845279` | `5.551115123e-17` | `3.944304526e-31` | `7.438494265e-15` | `4.440892099e-16` |

**Table 16 (Package 427 — Closed-Loop Invariants Before Overlap ($`t = 0, 0.3`$) vs. Curvature Overlap Breakdown at Formal Continuation $`t = 0.9`$ (`integral`)).**
*At $`L = 8, \delta = 1/2`$, pre-overlap slices $`t = 0, 0.3`$ preserve loop closure, zero drift $`p = 0`$, zero normal holonomy with total variation `12.56637061` = $`4\pi`$, spatial length `5.656854249` = $`8/\sqrt{2}`$, and exact zero curvature overlap; formally continuing the 1D sheet to $`t = 0.9`$ violates $`u\cdot v = 0`$ (leaving the normal frame undefined, marked `—`) and produces curvature overlap `230.1715691`. Audit maxima (`packet_427/raw/data.json`): `closure` $`\le 1.537 \times 10^{-12}`$, `drift` $`\le 1.921 \times 10^{-13}`$, `period` $`\le 1.510 \times 10^{-14}`$, `angle` $`\le 1.555 \times 10^{-9}`$, `variation` $`\le 4.407 \times 10^{-9}`$, `length` $`\le 2.043 \times 10^{-14}`$, `orthogonal` $`\le 6.517 \times 10^{-17}`$, `disjoint` `0` (exact), `grid` $`\le 1.820 \times 10^{-10}`$.*

| Nodes | $`t`$ | Closure | Drift $`\lvert p\rvert`$ | Holonomy | Variation | Length | Period $`L`$ | Overlap |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `48` | `0` | `1.442702674e-12` | `1.803622627e-13` | `-1.466164899e-09` | `12.56637062` | `5.656854249` | `8` | `0` |
| `48` | `0.3` | `1.536889702e-12` | `1.920978567e-13` | `-1.554775068e-09` | `12.56637062` | `5.656854249` | `8` | `0` |
| `48` | `0.9` | `1.199994965e-15` | `1.499993706e-16` | — | — | `5.348667935` | `8` | `230.1715691` |
| `80` | `0` | `3.915054045e-16` | `2.781656199e-17` | `-6.709628513e-14` | `12.56637061` | `5.656854249` | `8` | `0` |
| `80` | `0.3` | `7.751503432e-16` | `9.68937929e-17` | `-6.721316212e-14` | `12.56637061` | `5.656854249` | `8` | `0` |
| `80` | `0.9` | `9.304894095e-16` | `1.163111762e-16` | — | — | `5.348667935` | `8` | `230.1715691` |
| `112` | `0` | `6.434197793e-16` | `1.350034993e-16` | `-3.429006211e-15` | `12.56637061` | `5.656854249` | `8` | `0` |
| `112` | `0.3` | `1.954491256e-15` | `2.44311407e-16` | `-1.105344115e-14` | `12.56637061` | `5.656854249` | `8` | `0` |
| `112` | `0.9` | `9.969984365e-16` | `1.246248046e-16` | — | — | `5.348667935` | `8` | `230.1715691` |

---

<a id="p428"></a>
## 8. Package 428: Late Transverse-Speed Probe After Compensated Phase Pulses on a Regular Column

### 8.1 Tier I — Exact Continuum Theorems (Package 428 `INPUT.md`, `WRITE.md`, `READ.md`, `REJECTED.md`)

On the static regular degree-1 conformal column $`w = \tan(f/2) e^{i\psi} = k(x + iy)`$ ($`k > 0`$, $`l = 4k^2`$, $`f_0 = 2\arctan(kr)`$, $`\psi_0 = \varphi`$, $`b = f_0' = \sin f_0/r`$, $`d = 1 + b^2`$, smoothly cut off to vacuum outside a large cylinder containing the past causal cone of the experiment so total work is finite), launch two spatially separated compactly supported zero-integral phase-velocity pulses ($`F`$ supported in $`(-3, -1)`$, $`G`$ in $`(1, 3)`$, $`s = \pm 1`$, $`\delta > 0`$, small $`\epsilon`$) with unchanged initial map and zero initial slope velocity:

```math
f(0) = f_0, \qquad f_t(0) = 0, \qquad \psi(0) = \varphi, \qquad \beta_t(0, z) = 2\epsilon\bigl[F'(z/\delta) + s G'(z/\delta)\bigr].
```

Equivariance preserves the axis pole $`N(t, 0, 0, z) \equiv \text{const}`$ and represents $`w = k(x + iy)\exp(a + i\beta)`$ with axis logarithmic slope $`A(t, z) = a\rvert_{r=0} = \log\lim_{r\downarrow 0}[\tan(f/2)/(kr)]`$. Across $`s = \pm 1`$, initial $`N`$, pointwise energy $`e`$, and spatial stresses $`T`$ are identical (and for symmetric-bump pairs, all total internal charges and angular momenta vanish identically). In scaled variables $`\tau = t/\delta`$, $`Z = z/\delta`$, $`\xi = Z - \tau`$, $`\eta = Z + \tau`$, $`B_F = F(\eta) - F(\xi)`$, $`B_G = G(\eta) - G(\xi)`$, the first-order wave $`\beta = \epsilon\delta(B_F + s B_G) + O_\delta(\epsilon^3)`$ vanishes identically inside the post-passage window $`\xi < -3, \eta > 3`$ (e.g., $`Z = 0, 4 < \tau < 5`$).

**Theorem 8.1 (Second-Order Retarded Axis-Slope Expansion and Critical Sign-Reversal Threshold $`k^2 = 1/8`$):**
Expanding $`a = \epsilon^2\delta^2 U + O_\delta(\epsilon^4)`$ by taking the $`\epsilon \to 0`$ limit first at fixed $`\delta > 0`$ (no uniform simultaneous limit $`(\epsilon, \delta) \to (0, 0)`$ is claimed):
1. *(Action-varied radial source and retarded series.)* Varying the exact coupling coefficient $`C(f, f_r) = \frac{1}{2}\sin^2 f\sqrt{(1 + f_r^2)/(1 + \sin^2 f/r^2)}`$ **before** substituting $`f_r = \sin f_0/r`$ yields
   ```math
   (D_0 + \delta^2 H) U = P(r)(B_\tau^2 - B_Z^2), \qquad P(r) = \frac{\cos f_0 - b^4}{(1 + b^2)^2}, \qquad H = -\frac{1}{r\sin^2 f_0}\partial_r\left(\frac{r\sin^2 f_0}{d}\partial_r\right), \qquad D_0 = \partial_\tau^2 - \partial_Z^2,
   ```
   with exact finite expansion $`U = \frac{1}{2}P B^2 - \frac{\delta^2}{2}(HP) R B^2 + \frac{\delta^4}{2}(H^2 P) R^2 B^2 + O(\delta^6)`$ on bounded $`(\tau, Z)`$ (error controlled by 5D-equivalent energy estimates and Sobolev embedding in $`y = r/\delta`$).
2. *(Post-passage mixed signal and zero-area sixth-order persistence.)* Inside the post-passage window ($`\xi < -3, \eta > 3`$), subtracting the two $`s = \pm 1`$ histories removes all single-pulse nonlinear wakes and yields ($`I_F = \int F`$, $`M_F = \int s F(s)\,ds`$, and similarly for $`G`$)
   ```math
   \lim_{\epsilon\to 0}\frac{\Delta A}{\epsilon^2} = \frac{\delta^4}{2}(HP)_0 I_F I_G - \frac{\delta^6}{8}(H^2 P)_0(M_F - \xi I_F)(\eta I_G - M_G) + O(\delta^8),
   ```
   ```math
   (HP)_0 = \frac{16 k^2(1 - 2l)}{(1 + l)^3}, \qquad (H^2 P)_0\Big\rvert_{l = 1/2} = -\frac{112}{81}.
   ```
   Thus the $`O(\delta^4)`$ coefficient flips sign across $`k^2 = 1/8`$ ($`l = 1/2`$), where a strictly positive $`O(\delta^6)`$ signal persists for positive bumps; even when both travelling phase profiles have zero area ($`I_F = I_G = 0`$), the constant-in-window sixth-order term $`\frac{\delta^6}{8}(H^2 P)_0 M_F M_G`$ ($`-14\delta^6 M_F M_G/81`$ at $`k^2 = 1/8`$) remains nonzero for shifted bump differences.

**Theorem 8.2 (Fresh Transverse Curvature Probe Readout and Linear Pre-Loaded Imitation Boundary).**
1. *(Transverse vs. longitudinal probe readout.)* On the axis $`r = 0`$ inside the post-passage window, $`N_t = N_z = 0`$, $`S = 0`$, $`e = l e^{2A}`$, and the graph metric is $`g = \mathrm{diag}(-1, 1 + l e^{2A}, 1 + l e^{2A}, 1)`$. Injecting a fresh compactly cut-off curvature probe $`\frac{1}{2}\nu x^2 E`$ (zero value, zero first derivatives, zero velocity at the probe event) into both late Cauchy copies produces identical unit longitudinal speed (`1`) yet distinct transverse accelerations $`\nu c_\perp^2 E`$ with
   ```math
   c_\perp^2 = (1 + l e^{2A})^{-1}, \qquad \lim_{\epsilon\to 0}\frac{\Delta c_\perp^2}{\epsilon^2} = -\frac{2l}{(1 + l)^2}\lim_{\epsilon\to 0}\frac{\Delta A}{\epsilon^2}.
   ```
2. *(Exact linear pre-loaded imitation boundary.)* Because $`H(1) = 0`$, a pre-loaded radially constant $`O(\epsilon^2)`$ slope velocity $`a_t(0, z) = \epsilon^2 q(z)`$ solves $`a_{tt} - a_{zz} = 0`$ and imitates any constant late shift $`A`$ (even with $`\int q = 0`$ via outside-cone compensation). Distinguishing nonlinear collision writing from linear pre-loading requires controlling initial slope velocity through second order $`O(\epsilon^2)`$ (and independent sign reversal of the second pulse). $`\square`$

### 8.2 Tier II — Verified Numerical Certificates (Package 428 `raw/data.json`, Tables 17–19)

All `15` `jets`, all `3` exact rational `radial` series, and all `12` `inputs` (`n = 48, 80, 128`) are recomputed independently from scratch in pure Python stdlib.

**Table 17 (Package 428 — Three-Way Verification of Source Coefficient $`P(r)`$ and Probe Speed Sensitivity $`dc_\perp^2/dA`$ (`jets`, Sampled `8` of `15`)).**
*Across all `15` $`(k, r)`$ pairs, spatial, temporal, and action-variation evaluations of $`P(r)`$ agree to `< 4e-16`, longitudinal probe sensitivity vanishes identically (`0`), and transverse sensitivity matches $`-2l/(1 + l)^2`$ (`-0.4444444444` = $`-4/9`$ at $`k = 1/\sqrt{8}`$). Audit maxima (`packet_428/raw/data.json`): `base` $`\le 4.441 \times 10^{-16}`$, `null` $`\le 1.666 \times 10^{-16}`$, `along` `0` (exact), `space` $`\le 3.331 \times 10^{-16}`$, `time` $`\le 3.331 \times 10^{-16}`$, `action` $`\le 3.331 \times 10^{-16}`$, `trans` $`\le 1.375 \times 10^{-11}`$.*

| $`k`$ | $`r`$ | Space $`P(r)`$ | Time $`P(r)`$ | Action $`P(r)`$ | $`dc_\perp^2/dA`$ | $`dc_\parallel^2/dA`$ |
|---:|---:|---:|---:|---:|---:|---:|
| `0.2` | `0.2` | `0.7225210271` | `0.7225210271` | `0.7225210271` | `-0.2378121284` | `0` |
| `0.2` | `1` | `0.6838930811` | `0.6838930811` | `0.6838930811` | `-0.2378121284` | `0` |
| `0.2` | `4` | `0.1924011676` | `0.1924011676` | `0.1924011676` | `-0.2378121284` | `0` |
| `0.3535533906` | `0.7` | `0.3297267327` | `0.3297267327` | `0.3297267327` | `-0.4444444444` | `0` |
| `0.3535533906` | `2` | `0.1900826446` | `0.1900826446` | `0.1900826446` | `-0.4444444444` | `0` |
| `0.9` | `0.2` | `-0.5087753531` | `-0.5087753531` | `-0.5087753531` | `-0.3604485582` | `0` |
| `0.9` | `1` | `-0.220702932` | `-0.220702932` | `-0.220702932` | `-0.3604485582` | `0` |
| `0.9` | `4` | `-0.8292087465` | `-0.8292087465` | `-0.8292087465` | `-0.3604485582` | `0` |

**Table 18 (Package 428 — Exact Rational On-Axis Series Coefficients $`P_0..P_3`$, $`(HP)_0`$, and $`(H^2 P)_0`$ Across $`l = 4k^2 \in \{1/4, 1/2, 1\}`$ (`radial`)).**
*Exact rational series division certifies the sign change of $`(HP)_0`$ (`32/125` to `0` to `-1/2`) across the critical point $`l = 1/2`$ ($`k^2 = 1/8`$) and exact nonzero $`(H^2 P)_0 = -112/81`$. Audit maxima (`packet_428/raw/data.json`): `P0` `0` (exact), `P1` `0` (exact), `P2` `0` (exact), `P3` `0` (exact), `H` `0` (exact), `HH` `0` (exact).*

| $`l = 4k^2`$ | $`P_0`$ | $`P_1`$ | $`P_2`$ | $`P_3`$ | $`(HP)_0`$ | $`(H^2 P)_0`$ |
|---:|---:|---:|---:|---:|---:|---:|
| `1/4` | `3/5` | `-16/25` | `-56/125` | `32/25` | `32/125` | `-544/3125` |
| `1/2` | `1/3` | `0` | `-28/27` | `104/81` | `0` | `-112/81` |
| `1` | `0` | `1/2` | `-1` | `1/2` | `-1/2` | `-11/4` |

**Table 19 (Package 428 — Retarded Derivative Convolutions $`R_1, R_2, R_3`$ and Linear Pre-Loaded Imitation Across `48, 80, 128` Nodes (`inputs`)).**
*For zero-area `pair` pulses ($`I_1 = 0`$), both $`R_1`$ and $`R_2`$ vanish to float64 roundoff while $`R_3 = 0.00487089845`$ stays nonzero and constant across $`\tau = 4, 5`$ (matching the linear pre-loaded step imitation identically to `< 3.3e-11`); for `single` pulses, $`R_2 = -0.03044311532`$ is constant while $`R_3`$ evolves from `-0.03044311532` to `-0.06849700946`. Audit maxima (`packet_428/raw/data.json`): `center` $`\le 1.111 \times 10^{-16}`$, `cancel` $`\le 9.602 \times 10^{-19}`$, `R1` $`\le 2.513 \times 10^{-33}`$, `R2` $`\le 3.384 \times 10^{-9}`$, `R3` $`\le 7.613 \times 10^{-9}`$, `prepared` $`\le 3.201 \times 10^{-11}`$, `grid` $`\le 7.572 \times 10^{-9}`$, `zero` `0` (exact).*

| Nodes | Mode | $`\tau`$ | $`I_1`$ | $`M_1`$ | $`R_1`$ | $`R_2`$ | $`R_3`$ | Linear Imitation |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| `48` | `single` | `4` | `0.265518071` | `-0.531036142` | `-2.539331109e-35` | `-0.03044311195` | `-0.03044311195` | `-0.03044311535` |
| `48` | `single` | `5` | `0.265518071` | `-0.531036142` | `-2.539331109e-35` | `-0.03044311195` | `-0.06849700189` | `-0.06849700953` |
| `48` | `pair` | `4` | `0` | `-0.2124144568` | `0` | `4.16000868e-32` | `0.004870897912` | `0.004870898456` |
| `48` | `pair` | `5` | `0` | `-0.2124144568` | `0` | `-9.244463733e-33` | `0.004870897912` | `0.004870898456` |
| `80` | `single` | `4` | `0.2655180709` | `-0.5310361419` | `-2.512059341e-33` | `-0.03044311532` | `-0.03044311532` | `-0.03044311532` |
| `80` | `single` | `5` | `0.2655180709` | `-0.5310361419` | `-2.512059341e-33` | `-0.03044311532` | `-0.06849700946` | `-0.06849700946` |
| `80` | `pair` | `4` | `0` | `-0.2124144567` | `0` | `-6.9333478e-33` | `0.004870898451` | `0.00487089845` |
| `80` | `pair` | `5` | `0` | `-0.2124144567` | `0` | `1.540743956e-33` | `0.004870898451` | `0.00487089845` |
| `128` | `single` | `4` | `0.2655180709` | `-0.5310361419` | `1.359191035e-34` | `-0.03044311532` | `-0.03044311532` | `-0.03044311532` |
| `128` | `single` | `5` | `0.2655180709` | `-0.5310361419` | `1.359191035e-34` | `-0.03044311532` | `-0.06849700946` | `-0.06849700946` |
| `128` | `pair` | `4` | `0` | `-0.2124144567` | `0` | `1.38666956e-32` | `0.00487089845` | `0.00487089845` |
| `128` | `pair` | `5` | `0` | `-0.2124144567` | `0` | `-1.617781153e-32` | `0.00487089845` | `0.00487089845` |

---

<a id="p429"></a>
## 9. Package 429: Delayed Phase Wake, Fourth-Order Conversion Identity, and Compulsory Polarity Reversal

### 9.1 Tier I — Exact Continuum Theorems (Package 429 `SYSTEM.md`, `KERNEL.md`, `WORK.md`, `REVERSAL.md`, `REJECTED.md`)

On the open static degree-2 conformal column $`w = [k(x + iy)]^2`$ ($`k > 0`$, $`n = 2`$, $`b = f_0' = 2\sin f_0/r`$, $`d = 1 + b^2`$, $`s = \sin f_0`$, measure $`dm = 2\pi r s^2\,dr`$, finite phase inertia $`M = \int dm = \pi^2/k^2`$, inner product $`\langle X, Y\rangle = \int X Y\,dm`$; note $`M = \infty`$ for $`n = 1`$), launch two initially disjoint counter-propagating smooth compact phase waves $`u = t - z`$, $`v = t + z`$, $`B = F(u) + G(v)`$, $`\beta(0) = \epsilon B`$, $`\beta_t(0) = \epsilon B_t`$, $`f(0) = f_0`$, $`f_t(0) = 0`$. Each single pulse is an exact nonlinear solution of $`\mathcal{L}_0`$ at arbitrary amplitude with finite excess work $`\epsilon^2 M \int F'^2\,du`$ or $`\epsilon^2 M \int G'^2\,dv`$ and zero integrated axial charge. Expanding on any fixed finite time window as $`\epsilon \to 0`$ (without claiming a uniform $`\epsilon`$-threshold for $`t \to \infty`$) gives $`a = \log[\tan(f/2)/(kr)^2] = \epsilon^2 U + O(\epsilon^4)`$, $`\beta = \epsilon B + \epsilon^3 W + O(\epsilon^5)`$, and projected phase $`C = \langle 1, W\rangle/M`$, governed by $`J = B_t^2 - B_z^2 = 4 F' G'`$, $`P = (\cos f_0 - b^4/2)/d^2`$ (with exact static moment $`\langle 1, P\rangle = -M/2`$), $`D_4 = \int \frac{s^2}{8d}\,dm`$, and the nonnegative self-adjoint radial operator $`H = -(r s^2)^{-1}\partial_r((r s^2/d)\partial_r)`$ with spectral measure $`d\mu(\lambda) = \langle P, dE_H(\lambda) P\rangle`$ (having finite positive moments $`m_1 = \int P_r^2 dm/d`$, $`m_2 = \int (HP)^2 dm`$, $`m_3 = \int (HP)_r^2 dm/d`$):

```math
(\partial_t^2 - \partial_z^2 + H) U = P J, \qquad C_{uv} = -\partial_u(K G') - \partial_v(K F'), \qquad K = \frac{\langle P, U\rangle + 2 D_4 J}{M}.
```

**Theorem 9.1 (Causal Phase-Wake Kernel, Outgoing $`O(\epsilon^6)`$ Wake Work, and Exact Fourth-Order Loss-to-Shape Conservation).**
1. *(Spectral causal kernel and delayed wake behind both pulses.)* For $`v > \sup\mathrm{supp}\,G`$, the completed $`F`$-directed third-order wake splits into an instantaneous profile shift plus a strictly causal convolution:
   ```math
   C_F(u) = -\frac{8 D_4}{M}\lVert G'\rVert_2^2 F'(u) - \int_{-\infty}^u F(x)\,k_G(u - x)\,dx, \qquad k_G(s) = \frac{1}{4M}\int \lambda\,d\mu(\lambda)\int_{\mathbb{R}} \lvert\widehat G(q)\rvert^2 \cos\!\left(\frac{\lambda s}{4q}\right)\frac{dq}{2\pi}.
   ```
   The even extension of $`k_G`$ is positive-definite with $`\lvert k_G(s)\rvert \le k_G(0) = m_1\lVert G\rVert_2^2/(4M)`$, $`k_G(s) \to 0`$ as $`s \to +\infty`$, $`k_G'(0+) = -m_2(\int G)^2/(32 M)`$, and whenever $`G\not\equiv0`$ and $`\int G = 0`$, $`k_G'(0+) = 0`$ and $`k_G''(0+) = -\frac{m_3}{64 M}\lVert\int_{-\infty}^v G(y)\,dy\rVert_2^2 < 0`$. Behind both direct pulses ($`u > \sup\mathrm{supp}\,F, v > \sup\mathrm{supp}\,G`$), the projected phase work and signed axial flux have the following coefficients at order $`\epsilon^6`$
   ```math
   E_{\mathrm{phase}} = M\bigl(C_F'(u)^2 + C_G'(v)^2\bigr), \qquad S_{\mathrm{phase}} = M\bigl(C_F'(u)^2 - C_G'(v)^2\bigr),
   ```
   with nonnegative work but no fixed sign for the net flux. For fixed $`G\not\equiv0`$ and sufficiently short support $`[0,h]`$ of $`F`$, the work coefficient is positive on $`h<u<2h`$ both for $`\int G\ne0`$ with nonzero nonnegative $`F`$ ($`C_F < 0, C_F' > 0`$) and for the following zero-area pairs ($`\int F = \int G = 0`$, with $`C_F' > 0`$ for a positive bump minus its right translate). By azimuthal-reflection and conjugation symmetry, an equivariant shape perturbation with $`\beta \equiv \mathrm{const}, \beta_t \equiv 0`$ never self-excites phase: the delayed wake is generated while the recorded shape $`U`$ overlaps the outgoing direct wave $`G`$.
2. *(Exact fourth-order conversion identity.)* For **any** two nonzero smooth compactly supported profiles $`F, G`$ (including zero-area profiles), the fourth-order direct-wave phase losses $`L_F = -2M\int F' C_F'\,du`$ and $`L_G = -2M\int G' C_G'\,dv`$ are strictly positive and their sum equals the exact post-collision forced-oscillator shape energy $`\mathcal{E}_U = \frac{1}{2}\int dz\int (U_t^2 + U_z^2 + U_r^2/d)\,dm`$ (regardless of spectral type of $`H`$):
   ```math
   L_F = \frac{1}{4}\int \lambda\,d\mu(\lambda)\int_{\mathbb{R}} \lvert\widehat G(q)\rvert^2 \Bigl\lvert p\,\widehat F(p)\Bigr\rvert^2 \frac{dq}{2\pi} > 0 \quad \left(p = \frac{\lambda}{4q}\right), \qquad L_F + L_G = \mathcal{E}_U.
   ```
   (Here $`L_F`$ is the full outgoing direct-packet fourth-order loss in the sequential limit $`\epsilon \to 0`$ first, then $`v \to +\infty`$; the $`O(\epsilon^6)`$ wake work cannot restore the $`O(\epsilon^4)`$ loss.)

**Theorem 9.2 (Compulsory Delayed Polarity Reversal via Zero Abel Limit).**
For **every** nonzero smooth compactly supported profile $`G`$ (whether $`\int G \neq 0`$ or $`\int G = 0`$), dominated convergence via $`\frac{\lambda a}{4(a^2 + (\lambda/(4q))^2)} \le \frac{\lvert q\rvert}{2}`$ yields the exact zero Abel limit
```math
\int_0^\infty e^{-as} k_G(s)\,ds = \frac{1}{M}\int d\mu(\lambda)\int_{\mathbb{R}} \frac{dq}{2\pi}\,\lvert\widehat G(q)\rvert^2\,\frac{\lambda}{4}\,\frac{a}{a^2 + (\lambda/(4q))^2} \longrightarrow 0 \qquad (a \downarrow 0).
```
Because $`k_G(0) > 0`$ and $`k_G`$ is continuous, $`k_G`$ **must** attain a strictly negative value on some open interval around a positive delay $`s_* > 0`$. Choosing a nonzero nonnegative smooth $`F`$ supported on $`[0, h]`$ with $`h < s_*/2`$ sufficiently short yields at least one polarity reversal behind the direct wave:
```math
C_F(3h/2) < 0, \qquad C_F(s_*) > 0, \qquad C_F(+\infty) = 0,
```
with strictly positive and subsequently strictly negative $`C_F'`$ (readable on any finite late window $`v`$ large enough that $`\lvert C_G(v)\rvert`$ is subdominant, then choosing $`\epsilon > 0`$ sufficiently small; no periodicity or multi-cycle repetition is claimed, and an $`O(\epsilon^3)`$ pre-loaded wave $`\epsilon^3 D(t - z)`$ must be excluded by controlling single-pulse runs and $`xy^2`$ amplitude scaling). $`\square`$

### 9.2 Tier II — Verified Numerical Certificates (Package 429 `raw/data.json`, Tables 20–22)

All `21` `jets`, all `3` `radial` moment rows (`n = 64, 96, 144`), all `18` `kernel` rows (`n = 16, 24, 32`), and all `18` `budget` rows (`n = 128, 224, 320`) are recomputed independently from scratch in pure Python stdlib.

**Table 20 (Package 429 — Degree-2 Cross-Section Phase Inertia $`M = \pi^2`$, Static Mean $`\langle 1, P\rangle/M = -1/2`$, and Spectral Moments $`m_1, m_2, m_3`$ at $`k = 1`$ (`radial`, `jets`)).**
*Quadrature convergence across `64, 96, 144` nodes confirms $`M = 9.869604401`$ ($`\pi^2`$), mean `-0.5`, integration-by-parts identity $`m_1 = \langle P, HP\rangle = 0.8484954606`$, $`m_2 = 6.001223729`$, and $`m_3 = 458.1891225`$. Audit maxima (`packet_429/raw/data.json`): `static` $`\le 2.221 \times 10^{-16}`$, `null` $`\le 1.777 \times 10^{-15}`$, `space` $`\le 3.331 \times 10^{-16}`$, `time` $`\le 3.331 \times 10^{-16}`$, `action` $`\le 3.331 \times 10^{-16}`$, `mass` $`\le 1.599 \times 10^{-13}`$, `mean` $`\le 1.089 \times 10^{-14}`$, `form` $`\le 4.203 \times 10^{-9}`$, `moments` $`\le 5.842 \times 10^{-7}`$.*

| Nodes $`n`$ | $`M`$ | Mean $`\langle 1, P\rangle/M`$ | $`m_1`$ | $`\langle P, HP\rangle`$ | $`m_2`$ | $`m_3`$ |
|---:|---:|---:|---:|---:|---:|---:|
| `64` | `9.869604401` | `-0.5` | `0.8484954621` | `0.8484954579` | `6.001222928` | `458.1893901` |
| `96` | `9.869604401` | `-0.5` | `0.8484954606` | `0.8484954606` | `6.001223729` | `458.1891225` |
| `144` | `9.869604401` | `-0.5` | `0.8484954606` | `0.8484954606` | `6.001223729` | `458.1891225` |

**Table 21 (Package 429 — Single-$`\lambda`$ Unit-Weight Causal Kernel $`K(0), K'(0+), K''(0+), K(10)`$ and Late Wake $`C, C'`$ at $`n = 32`$ (`kernel`)).**
*At $`\lambda = 0`$, the delayed wake vanishes identically; at $`\lambda = 0.75, 3`$, both nonzero-area (`False`) and zero-area (`True`) profiles yield positive initial kernel, exact zero-area $`K'(0+) = 0, K''(0+) < 0`$, nonzero late slope $`C' > 0`$ (`0.003521523123` and `0.0002236996332` at $`\lambda = 3`$), and explicit negative delayed kernel at $`s = 10`$ for $`\lambda = 3`$ (`-0.08268733374` and `-0.5809598499`, chosen post-hoc solely to illustrate the spectral integrand, whereas Theorem 9.2 proves reversal for the full measure unconditionally). Audit maxima (`packet_429/raw/data.json`): `K` $`\le 6.662 \times 10^{-15}`$, `K1` $`\le 8.882 \times 10^{-16}`$, `slope` $`\le 5.688 \times 10^{-10}`$, `zero mode` $`\le 4.346 \times 10^{-29}`$, `grid` $`\le 4.433 \times 10^{-10}`$, `zero` $`\le 3.912 \times 10^{-17}`$, `K2` $`\le 3.886 \times 10^{-16}`$.*

| $`\lambda`$ | Zero-Area | $`K(0)`$ | $`K'(0+)`$ | $`K''(0+)`$ | $`K(10)`$ | $`C`$ | Slope $`C'`$ |
|---:|---|---:|---:|---:|---:|---:|---:|
| `0` | `False` | `0` | `0` | `0` | `0` | `-4.106314202e-31` | `0` |
| `0` | `True` | `0` | `0` | `0` | `0` | `-4.345372631e-29` | `0` |
| `0.75` | `False` | `0.09306350669` | `-0.008175640543` | `0.0004500839237` | `0.0308850416` | `-0.002525356588` | `0.0002222907533` |
| `0.75` | `True` | `0.6345239093` | `6.938893904e-18` | `-0.003271763907` | `0.5127763302` | `2.136235294e-07` | `3.551408232e-06` |
| `3` | `False` | `0.3722540268` | `-0.1308102487` | `0.02880537112` | `-0.08268733374` | `-0.009942207459` | `0.003521523123` |
| `3` | `True` | `2.538095637` | `1.110223025e-16` | `-0.2093928901` | `-0.5809598499` | `1.356095128e-05` | `0.0002236996332` |

**Table 22 (Package 429 — Exact Fourth-Order Phase-Loss vs. Forced-Oscillator Shape-Energy Conservation for Gaussian Inputs (`budget`, $`a = 1, b = 0.75`$)).**
*Across $`\lambda \in \{2, 5, 8\}`$ and `128, 224, 320` quadrature nodes, $`L_F + L_G = \mathcal{E}_U`$ holds cleanly (`1.501050156 + 2.001400208 = 3.502450364` at $`\lambda = 5`$), and swapping $`(a, b)`$ exchanges $`L_F \leftrightarrow L_G`$ with exact zero error. Audit maxima (`packet_429/raw/data.json`): `conservation` $`\le 5.753 \times 10^{-8}`$, `swap` `0` (exact), `budget_grid` $`\le 3.288 \times 10^{-8}`$.*

| Nodes | $`\lambda`$ | $`a`$ | $`b`$ | Phase Loss $`L_F`$ | Phase Loss $`L_G`$ | Shape Energy $`\mathcal{E}_U`$ |
|---:|---:|---:|---:|---:|---:|---:|
| `128` | `2` | `1` | `0.75` | `0.7397695723` | `0.9863594298` | `1.72612906` |
| `128` | `5` | `1` | `0.75` | `1.501050156` | `2.001400208` | `3.502450364` |
| `128` | `8` | `1` | `0.75` | `1.24753827` | `1.66338436` | `2.91092263` |
| `224` | `2` | `1` | `0.75` | `0.739769597` | `0.9863594626` | `1.72612906` |
| `224` | `5` | `1` | `0.75` | `1.501050156` | `2.001400208` | `3.502450364` |
| `224` | `8` | `1` | `0.75` | `1.24753827` | `1.66338436` | `2.91092263` |
| `320` | `2` | `1` | `0.75` | `0.739769597` | `0.9863594626` | `1.72612906` |
| `320` | `5` | `1` | `0.75` | `1.501050156` | `2.001400208` | `3.502450364` |
| `320` | `8` | `1` | `0.75` | `1.24753827` | `1.66338436` | `2.91092263` |

---

## 10. Structural Synthesis Across Packages 422–429

Viewed together strictly within their stated hypotheses on the unmodified pure-root action $`\mathcal{L}_0 = 1 - \sqrt{D}`$, Packages `422–429` resolve a coherent progression of radial lifespan, long-time dispersion, angular-strip organization, colour-transport lifetime, and delayed nonlinear phase-shape exchange:

1. **Spherical geometry drives early folds whereas globally smooth radial states empty annuli in mean (§§2–4):** On Paper CIII's released compact equatorial ball (§2), spherical divergence turns the outer transition rim into a projection fold ($`x_y \to 0, \Phi_x \to -\infty, D \to \infty`$) at $`T_a = a(1 + O_E(a^3))`$, closing the smooth $`t = 1`$ retention scenario while exact planar symmetry remains globally smooth forever. The thin monotone turn of Theorem 3.1(3) (§3) accelerates folding to $`T \sim R/(H\sin^2(\Theta/2))`$ and proves that spatial ordering of internal momentum directions — invisible to pointwise $`e, S, T`$, total charge, and direction distribution — separates smooth survival (`> 3R/H`) from early breakdown (`< 2R/H`). Conversely, under Theorem 4.1(2), work on each fixed annulus vanishes in long-interval mean uniformly over starting times, without a density cap. Any surviving central residue is confined to the upper activity edge of Paper CIII. Excising the centre allows the static counterexample in Theorem 4.2(2).
2. **Low-order mechanical matching hides higher-order internal structure and spatial rank creation (§§5–6):** On compact rings (§5), single-amplitude tangent momentum locks the azimuthal step rigidly to $`u = m`$ via $`Q_t = W_{tt} = 0`$, yet multi-patch meridional momentum matches the listed sector integrals and the first two derivatives of work and axial charge for any smooth $`u(\varphi)`$ of mean $`m\ne0`$ sufficiently close to $`m`$ before separating at $`O(t^3)`$ under $`z`$-subdivision ($`\propto n^2`$). On homogeneous strip patches (§6), identical pointwise $`e, S, T`$ and identical $`\lvert\nabla\beta\rvert`$ separate at $`O(t^4)`$ via the Hessian invariant $`\sigma`$, proving that inward radial work drift can rarefy density and that emergent spatial rank-2 colour forms occur on the rarefying saddle while vanishing on the compressing preparation.
3. **Finite lifetime of exact closed colour transport vs. delayed causal phase-shape memory (§§7–9):** Exact co-transport of work and colour on a closed regular loop (§7) is realized smoothly on a positive open time interval via flat-ended staggered bends, yet the overdetermined system $`\partial w\cdot\partial w = 0, \Box w = 0`$ imposes the universal ceiling $`T < L(1 + \lvert p\rvert)/4 < L/2`$ (excluding all real-analytic closed loops). On regular static columns (§§8–9), counter-propagating phase waves leave a measurable delayed imprint even when linear waves vanish and central colour never moves: a fresh transverse probe detects the shifted speed $`c_\perp^2`$ at $`O(\epsilon^2)`$ across the critical sign reversal $`k^2 = 1/8`$ (§8), while on a finite-inertia degree-2 column (§9) the excited shape feeds back an outgoing $`O(\epsilon^3)`$ phase wake whose causal kernel obeys exact fourth-order conversion $`L_F + L_G = \mathcal{E}_U`$ and has a negative lobe by its zero Abel limit, forcing polarity reversal for the short nonnegative inputs of Theorem 9.2.

---

## 11. Tier III — Unified Exclusion & `OPEN` Ledger (Packages 422–429)

Every open question and negative exclusion from Packages `422–429` is carried forward verbatim in scope and polarity, without claiming closure of any item below. Key negative boundaries established in Tier I (`REJECTED.md` across all `8` packages, together with `423/CORRECTION.md`) include: (i) the interior characteristic horizon $`a h_0`$ does not predict smooth lifespan, first breakdown occurs via $`D \to \infty`$ rather than $`D \to 0`$, and planar transmission does not carry over to spherical geometry (§2); (ii) the omitted $`2uk/r`$ spherical-area term rules out any general pointwise sign claim on individual plateau label speeds (`CORRECTION.md`), identical pointwise initial mechanics plus total charge and direction distribution do not determine smooth lifespan, and target reflection flips orientation without altering fold time (§3); (iii) uniform local mean decay rules out positive-work stationary or periodic radial retention yet does not prove pointwise decay or exclude rare late returns, and zero energy inflow does not replace a regular center with zero inner torque flux (§4); (iv) zero sector drift allows nonzero constant cross-face flux, a single azimuthal amplitude does not exhaust single-polarization meridional freedom, and matching through second order does not enforce equal third-order evolution (§5); (v) inward radial drift does not imply volume compression, work compression does not equate to spatial rank-2 concentration, and fourth-order moment decrease does not prove long-time localization (§6); (vi) pointwise or single-sheet co-transport does not yield the normal-derivative bend obstruction, work-colour co-transport does not advect Noether charge as matter, and bend overlap does not imply loop destruction (§7); (vii) zero integral of phase velocity allows nonzero travelling-profile areas, $`k^2 = 1/8`$ marks only a leading-order coefficient zero rather than a physical minimum, and late probe shifts cannot exclude pre-loaded $`O(\epsilon^2)`$ slope waves without initial second-order velocity control (§8); and (viii) negative late kernel values do not make direct-wave loss negative, $`O(\epsilon^6)`$ outgoing wake work does not refund $`O(\epsilon^4)`$ direct-wave loss or establish a closed cycle, and equivariant shape perturbations with constant zero-velocity phase never self-start phase motion (§9).

**Table 23 (Unified `31`-Item `OPEN` Ledger Across Packages `422–429`).**
*All `31` open pure-PDE problems (`4` each in Packages `422–425` and `427–429`, and `3` in Package `426`) are preserved verbatim in polarity and scope with direct provenance pointers to `PAPER_CIV_PRIMARY_INPUTS.zip`.*

| Open ID | Pkg | Unresolved Pure-PDE Problem | Archive Source | Status |
|---|---:|---|---|---|
| `OPEN-422.1` | 422 | Determine the fate of rim-first graph loss when equatorial symmetry is broken freely in the radial setting, checking whether rotation between the two tangent directions can compensate or alter breakdown. | `packet_422/OPEN.md` | OPEN |
| `OPEN-422.2` | 422 | Identify which non-monotone initial transition layers still admit the same upper lifespan bound, since monotonicity is essential for both the incoming-angle integral and the lower angular barrier. | `packet_422/OPEN.md` | OPEN |
| `OPEN-422.3` | 422 | Determine how rim-first breakdown changes when spatial spherical symmetry is broken and two distinct principal curvatures replace the equal-curvature spherical sum. | `packet_422/OPEN.md` | OPEN |
| `OPEN-422.4` | 422 | If smoothness is relaxed past the fold, determine which weak continuations preserve the Euler–Lagrange equations and conservation laws in the original variables; no branch-selection, crossing, or dissipation law is established. | `packet_422/OPEN.md` | OPEN |
| `OPEN-423.1` | 423 | Determine how the location and exact time of first breakdown depend on profile shape when $`J(\sigma, z)`$ touches zero tangentially without becoming strictly negative, requiring the next-order correction. | `packet_423/OPEN.md` | OPEN |
| `OPEN-423.2` | 423 | Determine the joint limit of small turn angle $`\Theta \to 0`$ and large plateau density $`H \to \infty`$ when comparing interior turn breakdown against outer-rim breakdown, since Theorem 3.1 fixes $`\Theta > 0`$. | `packet_423/OPEN.md` | OPEN |
| `OPEN-423.3` | 423 | Establish how long a rearrangement with vanishing leading two-ray correction (such as a uniform helix) remains smooth on growing intervals once radius variation and boundary arrivals enter. | `packet_423/OPEN.md` | OPEN |
| `OPEN-423.4` | 423 | Determine whether the fold-point normalized charge and spacetime area signatures survive breaking radial symmetry when the spatial area form is nonzero, without claiming any post-fold continuation law. | `packet_423/OPEN.md` | OPEN |
| `OPEN-424.1` | 424 | Determine whether a globally smooth finite-work radial history with nonzero limiting central mass and unbounded late peak heights exists at the upper activity edge (violating the no-central-concentration condition). | `packet_424/OPEN.md` | OPEN |
| `OPEN-424.2` | 424 | Establish whether sparse late returns can be excluded to prove pointwise-in-time decay of local radial work, as well as the full late asymptotics of outgoing waves and internal angular motion. | `packet_424/OPEN.md` | OPEN |
| `OPEN-424.3` | 424 | Obtain an effective quantitative decay timescale on a fixed radius range solely from independent density bounds, without requiring knowledge of the exterior annular work or non-quantitative infinity limits. | `packet_424/OPEN.md` | OPEN |
| `OPEN-424.4` | 424 | Determine what replaces positive radial pressure once angular spatial structure is allowed, including sectors with nonzero Hopf linking that radial maps cannot realize. | `packet_424/OPEN.md` | OPEN |
| `OPEN-425.1` | 425 | Determine whether any nonuniform step $`u(\varphi)`$ at $`m \neq 0`$ can keep sector work $`W`$ and axial charge $`Q`$ strictly constant over an open time interval, since third-order subdivision separates two preparations without ruling out all continuations. | `packet_425/OPEN.md` | OPEN |
| `OPEN-425.2` | 425 | Determine the minimal number of independently varying meridional amplitudes needed to break sector rigidity in smooth parity-constrained classes (one is excluded; three pairs suffice). | `packet_425/OPEN.md` | OPEN |
| `OPEN-425.3` | 425 | Determine whether a nonzero-degree meridional cross-section admits a nonuniform step satisfying sector constancy simultaneously for all three internal charge components, beyond the single axial component controlled in §5. | `packet_425/OPEN.md` | OPEN |
| `OPEN-425.4` | 425 | Establish the longer-time size evolution and stability of the multi-patch ring data beyond local hyperbolic existence and initial third-order separation. | `packet_425/OPEN.md` | OPEN |
| `OPEN-426.1` | 426 | Determine whether an equally sharp matched-stress compression separation exists on a regular rank-2 initial cross-section where pointwise $`N`$ and $`S`$ already determine $`\Pi`$ via $`G^\top\Pi = -S`$, requiring weakened integral flux matching. | `packet_426/OPEN.md` | OPEN |
| `OPEN-426.2` | 426 | Identify the first dynamical separation order inside a restricted observation patch where $`\sigma \equiv 0`$ while $`\beta`$ is nonlinear, since global two-sign identity requires observing the entire compact perturbation. | `packet_426/OPEN.md` | OPEN |
| `OPEN-426.3` | 426 | Determine what survives of the opposite-sign compression and rarefaction zones after signals from the plateau boundary and neighbouring azimuthal strips arrive, requiring end-flux and cross-section balances. | `packet_426/OPEN.md` | OPEN |
| `OPEN-427.1` | 427 | Determine the optimal closed-loop co-transport lifespan for prescribed $`(L, p)`$ incorporating embeddedness, zero normal holonomy, and exterior field continuation beyond the necessary bend-separation ceiling $`T < L(1 + \lvert p\rvert)/4`$. | `packet_427/OPEN.md` | OPEN |
| `OPEN-427.2` | 427 | Determine how the co-transport criterion and lifetime ceiling change when one open portion of a closed tube is stationary ($`V \equiv 0`$) while another portion moves, since kinematic matching ceases to force isotropy on stationary open sets. | `packet_427/OPEN.md` | OPEN |
| `OPEN-427.3` | 427 | Establish a quantitative lower bound on accumulated work-colour slip beyond the lifetime ceiling $`L(1 + \lvert p\rvert)/4`$ under prescribed rank and smoothness margins, beyond exact contradiction for zero slip. | `packet_427/OPEN.md` | OPEN |
| `OPEN-427.4` | 427 | Determine the actual free Cauchy evolution of regular colour preimages after the first bend-overlap violation of the formal 1D sheet; loop destruction does not follow from loss of exact co-transport. | `packet_427/OPEN.md` | OPEN |
| `OPEN-428.1` | 428 | Determine the long-time fate of the mixed second-order variation $`U`$ at fixed pulse width $`\delta`$ and growing observation time on the open transverse plane beyond the finite retarded expansion. | `packet_428/OPEN.md` | OPEN |
| `OPEN-428.2` | 428 | Obtain a rigorous remainder estimate for the joint limit $`(\epsilon, \delta) \to (0, 0)`$ at prescribed relative rates, since §8 takes $`\epsilon \to 0`$ first at fixed $`\delta`$. | `packet_428/OPEN.md` | OPEN |
| `OPEN-428.3` | 428 | Determine what survives of the late transverse-speed probe when joint axial symmetry is dropped, requiring tracking of a moving colour fibre and separation of centre drift from slope change. | `packet_428/OPEN.md` | OPEN |
| `OPEN-428.4` | 428 | Determine whether a spatially resolved late probe can distinguish nonlinear collision imprints from linear pre-loaded waves inside an explicitly restricted class of admissible false inputs, given that arbitrary late state re-preparation cannot be excluded locally. | `packet_428/OPEN.md` | OPEN |
| `OPEN-429.1` | 429 | Decompose the complete sixth-order energy budget — including non-constant radial phase modes, next-order shape corrections, and direct-wave deformations — to quantify what fraction of shape energy feeds the delayed phase wake. | `packet_429/OPEN.md` | OPEN |
| `OPEN-429.2` | 429 | Obtain a remainder estimate uniform over growing time intervals beyond the sequential limit that extracts the perturbative coefficient at $`\epsilon = 0`$ before sending the readout slice to infinity. | `packet_429/OPEN.md` | OPEN |
| `OPEN-429.3` | 429 | Separate transverse radial radiation from longitudinal propagation in the post-collision shape energy $`\mathcal{E}_U = L_F + L_G`$, and determine how the balance modifies under finite compact closure and broken axial symmetry. | `packet_429/OPEN.md` | OPEN |
| `OPEN-429.4` | 429 | Derive a quantitative upper or lower bound on the first polarity-reversal delay $`s_*`$ directly from measurable column data, since the zero Abel limit establishes existence of $`s_*`$ without fixing its scale. | `packet_429/OPEN.md` | OPEN |

---
