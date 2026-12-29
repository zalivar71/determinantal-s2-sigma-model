# Study XLIII

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. Local notation, section and equation numbers belong to this study. Verify the action and the exterior in each argument. The common starting point is [A–C](../base/CORE.md). References to original tables and computations describe the source edition. A missing line is marked below.

## 1. Exact Action, Co-Rotating Background, and Epistemic Separation

> [Line omitted in this extract.]
```math
D = \frac{\det(\eta_{\mu\nu} + \partial_\mu N \cdot \partial_\nu N)}{\det(\eta)} = (1 + l_\mu l^\mu)(1 + \cos^2 l\,\theta_\mu\theta^\mu) - \cos^2 l\,(l_\mu\theta^\mu)^2.
```
Relative to the homogeneous equatorial co-rotating background $`\theta_0(t) = at`$ ($`0 \le \lvert a\rvert < 1`$, $`b = 1 - a^2 > 0`$, $`s = \sqrt{b}`$, $`d = 2\alpha`$), the potential-free Lagrangian density is
```math
\mathcal{L}_\alpha(N, \partial N) = -\bigl[F_\alpha(D) - F_\alpha(b)\bigr], \qquad
F_\alpha(D) = \frac{\sqrt{D} + \alpha D}{1 + 2\alpha} \qquad (\alpha \ge 0).
```
Axial symmetry $`\theta \mapsto \theta + \mathrm{const}`$ yields the conserved current $`J^\mu = -2F'_\alpha(D)\cos^2 l\,[(1 + l_\lambda l^\lambda)\theta^\mu - (l_\lambda\theta^\lambda)l^\mu]`$, background charge density $`j(a) = a f_b`$ with $`f_b = (s^{-1} + d)/(1 + d)`$, reduced work $`W = E - aQ`$ (vacuum density subtracted), and variational momentum $`P_i = -\int \pi\cdot\partial_i N\,\mathrm{d}^3x`$.

We maintain a strict three-tier epistemic separation across all four sealed source packages (`archive_150/`, `archive_151/`, `archive_152/`, `archive_153/`):
- **Tier I (Theorems 2.1–5.2):** Exact continuum PDE, variational, topological, retarded, and geometric theorems with explicit hypotheses.
- **Tier II (Tables 1–7):** Primary-JSON verified numerical certificates bound directly to `PAPER_XLIII_PRIMARY_INPUTS.zip`.
- **Tier III (Section 6, Table 8):** Honest mathematical exclusions and the complete `OPEN` ledger with verbatim archive provenance.

---

<a id="p150"></a>
## 2. Open-Space Helical Obstruction, Free-Angle Pair Merger, Finite-Shell Balance, and Polar-Wall Bound (Package 150)

### Theorem 2.1 (Constrained Exterior Morse-Index Obstruction and Relaxed Curved-Ring Root-Line Survival)

*Provenance: `archive_150/RESULT.md`, `archive_150/EXTERIOR-INDEX.md`, `archive_150/LINE.md`, `archive_150/RING.md`, `archive_150/TRACE.md`, `archive_150/source table`, `archive_150/measurements.json`.*

1. **Infinite constrained exterior Morse index at $`\nu \neq 0`$.** Let a hypothetical regular localized helical critical point on open space possess multipliers $`(v, \nu)`$ with $`\nu \neq 0`$ relative to $`J = L_z/m`$ ($`m \ge 2`$), and assume its canonical jet approaches the normal equatorial co-rotating background uniformly as $`r \to \infty`$. On a single sufficiently distant ring of radius $`L`$, the tangent longitude–momentum variation
   ```math
   \delta\psi = L^{-1} f(r/L, z/L)\cos(m\varphi), \qquad
   \delta p = \mathrm{sgn}(\nu) L^{-2} f(r/L, z/L)\frac{\sin(m\varphi)}{c_f}
   ```
   carries **squared-amplitude coefficient** $`\le C'/L`$ in $`W`$, $`0`$ in $`P_z`$, and $`\mathrm{sgn}(\nu)`$ in $`J = L_z/m`$, giving reduced quadratic coefficient $`\le C'/L - \lvert\nu\rvert < 0`$ for sufficiently large $`L`$. Next, taking the $`(k+d)`$-dimensional span of $`k+d`$ sufficiently large pairwise disjoint distant rings and **intersecting with the kernels of the $`d`$ linear constraint differentials** $`(\mathrm{d}P_z, \mathrm{d}L_z, \mathrm{d}Q_{\mathrm{ax}})`$ annihilates the first variations of the fixed budgets while leaving a $`\ge k`$-dimensional negative-definite subspace of the reduced second variation. Finally, under **constraint regularity** (surjective differential of the independent constraints, allowing $`O(\varepsilon^2)`$ local lifts onto the constrained level set) and **admissibility of free far-zone compact variations** in the comparison class, no local work minimum exists on the constrained level set (`EXTERIOR-INDEX.md`). Independently, an explicit $`H = 0`$ far-zone phase wave carries fixed $`L_z`$ at work $`O(L^{-1})`$ while keeping $`P_z = 0`$ and $`\Delta Q = 0`$ (`RING.md`).
2. **Finite-domain stationary ring relaxation vs. domain-expansion action loss.** At $`a = 0.00784, \alpha = 0.003095, aP = 73.44923`$, joint relaxation of the meridional profile and two wave quadratures converges for $`m = 2, 3, 4`$ (`aR = 1.04546, 1.04866` at $`m = 2, a^2 J = 0.13075`$; $`\pm 10\%`$ initial-radius perturbations agree within `< 0.000011`), and integer interval arithmetic certifies degree `+1` and strictly positive triangle determinants across the entire continuous azimuth (`LINE.md`). Along the bounded-domain stationary branch, $`Q_J = -0.33662, -0.33608`$ matches $`-\nu_a = -0.33659, -0.33610`$, and the bordered Hessian gives $`aM_\parallel = -377.80, -387.29`$ (matching $`\pm 1\%`$ central differences `-377.81, -387.28`). However, expanding meridional box size from `6` to `8` to `10` drops the fraction of $`J`$ inside `2.5` from `0.60896` to `0.09725` to `0.00661` (`n = 18/30`) and drops $`\nu/a`$ (`0.42032` to `0.37374` to `0.30410`), while the nonlinear phase-cone trace $`Z_h`$ remains nonzero (`TRACE.md`).
3. **Extended free-release root-line survival through $`\sigma = 8`$.** On extended grids (`wide-16`, `wide-24`, `long-24`), discrete angular sections retain a single north-pole preimage root line through $`\sigma = 8`$ (strict outward enclosures `[65.72%, 65.94%]` on `wide-16` and `[66.62%, 66.82%]` on `wide-24` of initial $`j`$ inside moving sphere `2.5`; `long-16` exceeds the `2%` work tolerance after $`\sigma = 7.3`$). The strict all-angle continuous-azimuth integer interval certificate at $`\sigma = 8`$ (`degree = +1`, `LINE.md`, `line_degree`) is established specifically for the **two saved `wide-24` slices with negative and zero kicks** (`wide-24-2--.003` and `wide-24-2-0`, without claiming temporal continuity between saved slices). Dynamical inertia $`aM`$ from paired kicks stays negative on every window (`-607.25 / -584.16` on `[2, 4]`, `-383.56 / -330.27` on `[5, 7]`, `-366.04 / -437.55` on `[6, 8]`, outward enclosure `[-607.26, -330.26]`), but its magnitude shifts in opposite directions across resolutions between `[5, 7]` and `[6, 8]`.

### Theorem 2.2 (Free-Angle $`H = 1 + 1`$ Pair Merger and Exact Finite-Shell Radial Balance)

*Provenance: `archive_150/RESULT.md`, `archive_150/PAIR.md`, `archive_150/BALANCE.md`, `archive_150/measurements.json`.*

1. **Free-angle $`H = 1 + 1`$ pair merger.** Preparing the pair, left single, and right single under matched northern gradient relaxation (`PAIR.md`), at $`R/\sqrt{\alpha} = 7`$ bracketed angular minima in relative interaction work $`U`$ appear at $`\beta = 3.84769`$ ($`U = -1.81337`$, $`96^3`$) and $`\beta = 3.92439`$ ($`U = -1.72669`$, $`128^3`$) with positive radial slope $`\partial_R U`$ (`+6.3737` at $`128^3`$, `0.9R`–`1.1R`). At $`R/\sqrt{\alpha} = 8.5`$, initial $`\beta = 3.67268`$ on $`128^3`$ fails two-sided bracketing and refits to $`\beta = 3.77268`$ ($`U = -0.81009`$, coarse `3.60065`, $`U = -0.87719`$). Under free evolution at $`R/\sqrt{\alpha} = 7`$, all three preimage targets merge from `[2]` to `[1]` components (vacuum first `[1,1,1]` at $`t = 0.8`$ on $`96^3`$ and $`t = 1.0`$ on $`128^3`$; weak bath $`t = 0.8`$ on both), while an integer hemisphere certificate on every full step plus two rational link projections certify continuous interpolant Hopf index `+2`.
2. **Exact finite-time, finite-radius weak radial balance.** With spherical averages $`T_r = \langle T_{rr}\rangle`$, $`T_t = (\langle\mathrm{tr}_3 T\rangle - T_r)/2`$, $`\sigma = T_r - T_t`$, and $`p = (T_r + 2T_t)/3`$, local conservation $`\partial_t\langle g_r\rangle + \partial_r T_r + 2\sigma/r = 0`$ integrates between $`r`$ and $`b`$ on $`[t_0, t_1]`$ to the exact identity (`BALANCE.md`)
   ```math
   \bar p(r) = \bar T_r(b) - \frac{2}{3}\bar\sigma(r) + \int_r^b \left(\frac{2\bar\sigma(u)}{u} + \frac{[\langle g_r\rangle](u)}{t_1 - t_0}\right)\mathrm{d}u,
   ```
   which applies linearly to the three-way difference `(core + bath) - core - bath`. At $`r = 1.125, t \in [1, 1.5], \rho = 0.01`$, mixed radial flux $`4\pi r^2\delta S_r`$ equals `-0.00808` (`96^3`) and `-0.00521` (`128^3`) for seed `149`, and `+0.00268` / `+0.00159` for seed `311`, reversing sign at $`r = 2.125`$ (`+0.000130` / `+0.000134` vs `-0.000673` / `-0.000652`). At high density $`\rho = 0.4`$ (seed `149`), stagewise minimum $`D`$ shrinks from `9.54e-5` ($`96^3`$) to `1.43e-5` ($`128^3`$).

### Theorem 2.3 (Normal-Traction Wall Obstruction, Sharp Mean-Slope Lower Bound, and Smooth Pole Opening)

*Provenance: `archive_150/RESULT.md`, `archive_150/WALL.md`, `archive_150/POLE-BOUND.md`, `archive_150/measurements.json`.*

1. **Normal-traction and rigid-pole obstructions.** Any stationary planar wall connecting homogeneous equatorial ends $`a_1, a_2`$ obeys $`\partial_x T_{xx} = 0`$, while any zero-mean-momentum-accumulation periodic planar wall obeys normal-traction balance **in the time mean**, $`\partial_x \overline{T_{xx}} = 0`$ (assuming boundary and time averages exist in the same order; `WALL.md`). Both force $`F_\alpha(1 - a_1^2) = F_\alpha(1 - a_2^2)`$ and hence $`\lvert a_1\rvert = \lvert a_2\rvert`$ by strict monotonicity of $`F_\alpha`$. If two rigid halves $`R_3(a_\pm t)N_\pm(0,x)`$ meet steadily at the north pole $`N_3 = +1`$ with $`a_1 \neq a_2`$, equivariance forces $`\partial_x N(0,0) = 0`$, giving $`T_{xx}(0) = F_\alpha(b) - F_\alpha(1) \neq T_{xx}(\infty)`$ (`WALL.md`).
2. **Sharp mean-slope lower bound and exact equal-rate saturator.** For any planar solution maintaining $`N(t, 0) = e_3`$ with homogeneous right end $`a`$ and zero mean half-layer momentum accumulation, $`T_{xx}(0) - T_{xx}(\infty) = G_\alpha(\lvert\partial_x N(t, 0)\rvert^2) - [F_\alpha(1) - F_\alpha(1 - a^2)]`$, where
   ```math
   G_\alpha(u) = \frac{1 - (1 + u)^{-1/2} + \alpha u}{1 + 2\alpha}
   ```
   is strictly increasing and strictly concave on $`u \ge 0`$. Jensen's inequality therefore yields the sharp lower bound (`POLE-BOUND.md`)
   ```math
   \bigl\langle \lvert\partial_x N(t, 0)\rvert^2 \bigr\rangle \ge G_\alpha^{-1}\!\bigl(F_\alpha(1) - F_\alpha(1 - a^2)\bigr),
   ```
   which at $`\alpha = 0`$ equals $`a^2/(1 - a^2)`$ (`1/24` at $`a = 0.2`$, i.e. $`\lvert\partial_x N\rvert \ge 1/\sqrt{24} = 0.20412415`$). On the equal-rate branch, the exact quadrature profile $`\sin\theta(x) = \tanh(\lvert a\rvert x/\sqrt{b})`$ ($`\alpha = 0`$) saturates the bound pointwise.
3. **Smooth disappearance of a quadratic opposite-rate touch.** For initial data $`q(0, x) = (x^2 + O(x^4), 0)`$, $`q_t(0,0) = 0`$ bridging $`a_1 = -a_2 = 0.2`$, the leading center PDE is $`q_{tt} = q_{xx}`$, yielding $`q(t,0) = (t^2, 0) + O(t^3)`$; on grids `512` and `1024`, the pole angle opens to `1.57134` and `1.57115` by $`t = 3`$ ($`\min D = 0.13975, 0.13836`$), while the symmetry-protected control holds the pole below `4.5e-16`.

### Table 1 · Package 150: Curved-Ring Stationary Branches, Exterior Index, and Free-Release Survival

*Provenance: `archive_150/measurements.json` (`rings`, `traces`, `response`, `exterior_index`, `releases`, `kick_response`).*

| Subsystem / Quantity | Parameters | First / Coarse | Second / Fine | Control / Status |
|---|---|---:|---:|---|
| Stationary ring $`(aR, aB)`$ ($`m = 2`$) | $`a^2 J = 0.130754`$, domain `6`, $`n \in \{18, 24\}`$ | `1.04546` / `-5.18165` | `1.04866` / `-5.62964` | $`\nu/a = 0.42032`$ / `0.42413` |
| Domain expansion $`(aR, \nu/a)`$ | $`m = 2`$, domain `8` (`n = 24`) $`\to`$ `10` (`n = 30`) | `1.05239` / `0.373745` | `1.05564` / `0.304105` | Action in `2.5`: `0.09725` $`\to`$ `0.00661` |
| Variational response $`(aM_\parallel, Q_J, -\nu_a)`$ | $`m = 2`$, $`n = 18 \to 24`$ | `-377.802` / `-0.336617` | `-387.286` / `-0.336078` | $`-\nu_a = -0.336592`$ / `-0.336099` |
| Exterior Hessian (`sgn = +1`, $`\nu = 0.0032928`$) | $`A = 0.1`$, $`L \in \{1024, 4096, 16384\}`$ | `0.0087566` (`1024`) | `-0.0002804` (`4096`) | `-0.0025397` (`16384`, negative) |
| Extended free release (`wide`, $`\sigma = 8`$) | $`m = 2`$, `n = 16` $`\to`$ `24` (zero kick) | $`aR = 0.99615`$ (`0.65828`) | $`aR = 1.01712`$ (`0.66720`) | All-angle cert. at $`\sigma = 8`$ (`wide-24`, zero & neg. kick) |
| Paired-kick dynamical $`aM`$ (`wide`) | `n = 16` / `24`, $`\sigma \in [2, 4]`$ vs $`[6, 8]`$ | `-607.254` / `-366.042` | `-584.159` / `-437.548` | $`[5, 7]`$: `-383.556` / `-330.267` |

### Table 2 · Package 150: Free-Angle $`H = 1 + 1`$ Pair, Finite-Shell Balance, and Polar-Wall Bound / Touch

*Provenance: `archive_150/measurements.json` (`mixed`, `pairs`, `shell`, `shell_stages`, `pole_bound`, `walls`).*

| Subsystem / Quantity | Parameters | First / Coarse | Second / Fine | Control / Status |
|---|---|---:|---:|---|
| Free-angle pair $`(\beta, U)`$ ($`R/\sqrt{\alpha} = 7`$) | $`96^3 \to 128^3`$, matched N-prep | `3.84769` / `-1.81337` | `3.92439` / `-1.72669` | First `[1,1,1]`: `0.8` / `1.0` (vac) |
| Free-angle pair $`(\beta, U)`$ ($`R/\sqrt{\alpha} = 8.5`$) | $`96^3`$ vs refit $`128^3`$ | `3.60065` / `-0.87719` | `3.77268` / `-0.81009` | First `[1,1,1]`: `1.4` / `1.8` (vac) |
| Weak mixed radial flux ($`r = 1.125, 2.125`$) | $`\rho = 0.01`$, $`t \in [1, 1.5]`$, seed `149` (`96^3 / 128^3`) | `-0.008078` / `-0.005208` | `0.000130` / `0.000134` | Residual: `9.04%` $`\to`$ `4.09%` (`P`) |
| Weak mixed radial flux ($`r = 1.125, 2.125`$) | $`\rho = 0.01`$, $`t \in [1, 1.5]`$, seed `311` (`96^3 / 128^3`) | `0.002685` / `0.001594` | `-0.000673` / `-0.000652` | Residual: `3.54%` $`\to`$ `2.89%` (`P`) |
| High-density stagewise $`\min D`$ | $`\rho = 0.4`$, seed `149`, $`96^3 \to 128^3`$ | `9.538e-05` | `1.435e-05` | Work error `< 1e-15` (14 repeats) |
| Polar-wall sharp bound & opposite touch | $`a = 0.2`$, $`\alpha = 0`$ (`pole_bound`) / `512, 1024` (`t = 3`) | `0.204124` (`1/sqrt(24)`) | `1.57134` / `1.57115` | Protected pole `< 4.5e-16` |

---

<a id="p151"></a>
## 3. Non-Contractible $`H = 0`$ Odd Cycle, Prepared-Pair Separation, Spherical-Shell Dispersion, and 3D Parity Splitting (Package 151)

### Theorem 3.1 (Nontrivial $`\pi_4(S^2)`$ Odd Cycle, Mid-Slice Prepared $`H = \pm 1`$ Pair Separation, and Spherical-Shell Dispersion)

*Provenance: `archive_151/RESULT.md`, `archive_151/CYCLE.md`, `archive_151/FRAGMENTS.md`, `archive_151/RADIATION.md`, `archive_151/SHELL.md`, `archive_151/source table`, `archive_151/measurements.json`.*

1. **Real-analytic $`S^4 \to S^2`$ seed, $`C^\infty`$ flat-cutoff spacetime loop, and exact mid-slice bounds.** On $`(h, z_1, z_2) \in S^4 \subset \mathbb{R}\times\mathbb{C}^2`$, set $`A = h + i(\lvert z_1\rvert^2 - \lvert z_2\rvert^2)`$, $`B = 2\bar z_1 z_2`$, $`d = \lvert A\rvert^2 + \lvert B\rvert^2 \ge 3/4`$, and
   ```math
   n = \frac{\bigl(\lvert A\rvert^2 - \lvert B\rvert^2,\; 2\Re(\bar A B),\; 2\Im(\bar A B)\bigr)}{d}.
   ```
   This seed map $`n : S^4 \to S^2`$ is real-analytic on $`S^4`$ (whereas a non-constant real-analytic map on $`\mathbb{R}^{1+3}`$ could not coincide identically with the vacuum on an open time interval). Pulling it back to $`\mathbb{R}^{1+3}`$ via four-dimensional ellipsoidal coordinates $`(y/R, z/R, x/R, (t - T/2)/44)`$ and a $`C^\infty`$ flat-cutoff radial profile $`\Theta(q)`$ ($`\Theta = \pi(1 - q)`$ for $`q \le 0.68`$, flatly vanishing at $`q = 1`$) at $`\alpha = 0.01, a = 0`$ yields a **$`C^\infty`$-smooth, globally non-analytic** $`H = 0`$ spacetime homotopy loop generating $`\pi_4(S^2) = \mathbb{Z}_2`$, with exact $`L_z = 0`$, $`\lvert n_t\rvert < 1`$, $`D > 0`$, and mid-slice bounds $`\lVert j\rVert_{3/2} > 1/2`$ and $`W \ge K/\sqrt{8}`$ ($`K = 2\sqrt{\alpha(1 + 2\alpha\sqrt{b})}/(1 + 2\alpha)`$). Because the trial history contains an open vacuum time interval (and $`W(t)`$ varies under $`\delta n = f(t) n_t`$), uniqueness of the smooth Cauchy problem excludes it as an exact periodic PDE orbit (`CYCLE.md`).
2. **Mid-slice prepared $`H = \pm 1`$ pair and further separation under free PDE evolution.** On the prepared mid-slice $`t = T/2`$, $`z_2`$ is real and proportional to $`x`$, so $`x = 0`$ maps strictly to $`N = e_1`$ (`FRAGMENTS.md`). Closing each half-space $`x < 0`$ and $`x > 0`$ at $`N = e_1`$, the $`S^3`$ lift $`(A, B)/\sqrt{d}`$ **already has** a unique regular preimage of $`(0, 1)`$ on each side of $`x = 0`$ ($`r = R/2, z = 0, y = x = \pm R/(2\sqrt{2})`$), carrying opposite unit Hopf degrees $`H = +1`$ (left) and $`H = -1`$ (right). Launching free PDE evolutions from this prepared mid-slice through $`t = 7.5`$ establishes **further spatial separation** of the prepared pair: the two components persist inside disjoint balls of radius `0.76`, carrying `85.41%` (`v = 0`) and `86.55%` (`v = 0.2` canonical boost) of total work on fine Cartesian `h = 0.03375` (`87.61%` and `87.65%` on meridian `h = 0.015`), with two independent rational link projections verifying $`H = +1`$ and $`H = -1`$.
3. **Spherical-shell anisotropy, timelike-touch exclusion, and radial dispersion.** On any spherical evolution with $`D > 0`$, the radial–tangential stress difference satisfies $`\sigma = T_{rr} - T_{\theta\theta} = 2F'(D)\lvert N_r\rvert^2(1 - \lvert N_{t,\perp}\rvert^2) \ge 0`$ ($`\sigma = 0 \iff N_r = 0`$), forcing $`\lvert a_{\mathrm{in}}\rvert > \lvert a_{\mathrm{out}}\rvert`$ for any nontrivial periodic radial balance between homogeneous ends (`SHELL.md`). Moreover, no smooth timelike moving surface $`r = R(t)`$ ($`\lvert R'\rvert < 1`$) can preserve a quadratic pole touch ($`N_r = 0, N_{rr} \neq 0`$), since differentiating along $`r = R(t)`$ forces $`(1 - R'^2)N_{rr} = 0`$. For the tested spherical data $`q \approx (r - 5)^2`$, the central angle opens as $`2t^2 + O(t^3)`$ (`coeff = 1.98968` on `h = 0.010417`), and shells launched at initial integral-balance radii $`R_{\mathrm{eq}} = 22.96803`$ ($`a_{\mathrm{out}} = 0.2`$) and $`20.75169`$ ($`a_{\mathrm{out}} = 0`$) disperse to `7.85%` / `13.64%` work in $`\lvert r - R\rvert < 3`$ at $`t = 15`$ and outward-enclosed `[2.63%, 2.66%]` / `[8.80%, 9.05%]` at $`t = 24`$.

### Theorem 3.2 (Intrinsic $`H_{\mathrm{bg}} = 0`$ Spatial Chirality, Parity Antisymmetry $`\Delta W(+1) = -\Delta W(-1)`$, and Common-Longitude $`\lambda\varphi^2`$ Selection)

*Provenance: `archive_151/RESULT.md`, `archive_151/PARITY.md`, `archive_151/COMMON-PHASE.md`, `archive_151/FIRST-VARIATION.md`, `archive_151/measurements.json`.*

1. **Intrinsic $`H_{\mathrm{bg}} = 0`$ spatial chirality and mirror antisymmetry.** On a quiet Cauchy slice ($`N_t = 0`$, $`D = 1 + \lvert\nabla N\rvert^2 + j^2 \ge 1`$), superposing three smooth compact bumps along the positive $`x, y, z`$ axes with target azimuths $`0, 2\pi/3, 4\pi/3`$ and a common radial envelope $`\exp(-\lvert x\rvert^2/0.36)`$ eliminates the affine-plane reflection symmetry (`PARITY.md`), yielding a chiral background with $`H_{\mathrm{bg}} = 0`$. Under coordinate swap $`S: (y, z) \mapsto (z, y)`$ combined with core inversion, pairing orientation $`R`$ on $`H = +1`$ with $`-SR`$ on $`H = -1`$ gives exact antisymmetry $`\Delta W(+1) = -\Delta W(-1)`$ across any matched orientation family (`parity-56`, `parity-72`, `handed-parity-56`, `handed-parity-72`). On `128` azimuths, independent quadrature measures $`\Delta W = -0.00024088`$ ($`A = 0.12`$) and $`-0.00037187`$ ($`A = 0.24`$) (`-0.00023937` and `-0.00036187` at `96` azimuths).
2. **Common-longitude $`\lambda\varphi^2`$ parity selection.** When both mirrors share identical longitude $`\varphi`$ with latitude $`\chi g + \lambda\varphi^2`$ ($`\chi = \pm 1`$), at $`\lambda = 0`$ the composite target–space reflection $`N \mapsto C(N \circ S)`$ ($`C = \mathrm{diag}(1, 1, -1)`$) preserves background and work while flipping $`H \mapsto -H`$, forcing **exact equality of sector infima whenever the admissible configuration sets are closed (complete) under this composite reflection** (`cell_delta = -3.225e-9` at $`A = 0.12`$ and `-1.483e-8` at $`A = 0.24`$ on `96` azimuths). Turning on $`\lambda = 1`$ breaks the composite mirror (`COMMON-PHASE.md`), allowing nonzero splitting; on a symmetry-closed compact rotation orbit of an **exact stationary seed map** with a **regular bounded Hessian** on the compact support, the splitting at bounded $`\lambda`$ satisfies the cubic upper bound $`O(\lvert\lambda\rvert\lvert A\rvert^3)`$ (its cubic coefficient may vanish, while a nonzero stationarity residual of an archive profile permits an $`O(\lvert\lambda\rvert A^2)`$ term), and is measured at `+8.119e-5` ($`A = 0.12`$) and `+4.9225e-4` ($`A = 0.24`$) on `96` azimuths.

### Table 3 · Package 151: Odd Cycle, Free $`H = \pm 1`$ Separation at $`t = 7.5`$, and Spherical-Shell Dispersion

*Provenance: `archive_151/measurements.json` (`cycle`, `spectra`, `fragments`, `balance`, `early`), `archive_151/source table`.*

| Subsystem / Quantity | Parameters | Left ($`H = +1`$) / First | Right ($`H = -1`$) / Second | Control / Retained Fraction |
|---|---|---:|---:|---|
| Odd-cycle spatial extremum ($`R, I, W_1 r_{\mathrm{rms}}/I`$) | $`a = 0, \alpha = 0.01, T = 100`$ (`order = 38`) | `0.56722` (`R`) | `0.92673` (`I`) | Ratio `9.52034`; $`\int\lvert Z_2\rvert^2 = 0.23635`$ |
| Cartesian $`v = 0`$ split ($`x`$, $`W`$, $`P_x`$) at $`t = 7.5`$ | $`h = 0.03375, r = 0.76`$ | `-2.2106` / `39.255` / `-7.6221` | `2.6156` / `39.461` / `11.480` | `85.41%` inside balls (`14.59%` out) |
| Canonical boost $`v = 0.2`$ ($`x`$, $`W`$, $`P_x`$) at $`t = 7.5`$ | $`h = 0.03375, r = 0.76`$ | `-1.2656` / `38.210` / `-5.8189` | `3.8644` / `43.219` / `20.926` | `86.55%` inside balls (`13.45%` out) |
| Meridian $`v = 0`$ split ($`x`$, $`W`$, $`P_x`$) at $`t = 7.5`$ | $`h = 0.015, r = 0.76`$ | `-1.9575` / `38.171` / `-9.3040` | `2.1525` / `38.463` / `10.408` | `87.61%` inside balls (`12.39%` out) |
| Meridian $`v = 0.2`$ tilt ($`x`$, $`W`$, $`P_x`$) at $`t = 7.5`$ | $`h = 0.015, r = 0.76`$ | `-0.3075` / `37.131` / `-1.0237` | `3.6825` / `41.921` / `19.862` | `87.65%` inside balls (`12.35%` out) |
| Spherical shell ($`a_{\mathrm{in}} = 0.6`$, $`a_{\mathrm{out}} = 0.2, 0.0`$) | $`R_{\mathrm{eq}} = 22.96803, 20.75169`$, `h = 0.04167` | `0.07854` / `0.02637` (`t = 15, 24`) | `0.13644` / `0.08802` (`t = 15, 24`) | Early $`2t^2`$: `1.98968` (`h = 0.01042`) |

### Table 4 · Package 151: 3D Spatial Parity Splitting and Common-Longitude $`\lambda\varphi^2`$ Control

*Provenance: `archive_151/measurements.json` (`gauss`, `parity`, `common`) and `archive_151/source table` (`common_longitude`).*

| Subsystem / Quantity | Parameters | $`A = 0.12`$ | $`A = 0.24`$ | Symmetry / Quadrature Control |
|---|---|---:|---:|---|
| 3D chiral parity $`\Delta W`$ (indep. quad.) | `n = 128` azimuths | `-0.00024088` | `-0.00037187` | `min_eig = 0.00834 / 0.01692` |
| 3D chiral parity $`\Delta W`$ (indep. quad.) | `n = 96` azimuths | `-0.00023937` | `-0.00036187` | `min_eig = 0.01294 / 0.03767` |
| Exact mirror-paired 3D parity (`56^3`) | `handed-parity` (`56`), $`\Delta W(+)`$ / $`\Delta W(-)`$ | `-0.00048264` / `0.00048264` | `-0.00394662` / `0.00394662` | $`\Delta W(+) + \Delta W(-) = 0`$ |
| Exact mirror-paired 3D parity (`72^3`) | `handed-parity` (`72`), $`\Delta W(+)`$ / $`\Delta W(-)`$ | `0.00019706` / `-0.00019706` | `-0.00342959` / `0.00342959` | $`\Delta W(+) + \Delta W(-) = 0`$ |
| Common-longitude $`\lambda = 0`$ (`n = 96`) | Search $`\Delta W`$ / cell $`\Delta W`$ | `-2.9481e-09` / `-3.2250e-09` | `-1.3758e-08` / `-1.4830e-08` | Composite parity zero |
| Common-longitude $`\lambda = 1`$ (`n = 96`) | Search $`\Delta W`$ / cell $`\Delta W`$ | `7.8015e-05` / `8.1190e-05` | `0.00048209` / `0.00049225` | $`\lambda\varphi^2`$ warp opens gap |

---

<a id="p152"></a>
## 4. Separated $`H = \pm 1`$ Cores vs Matched Singles, Excess Shedding, and Axial-Inertia Phase Rotation (Package 152)

### Theorem 4.1 (Aperture Mass Monotonicity, Ellipsoid Boost Calibration, and First-Order Axial-Inertia Rotation Law)

*Provenance: `archive_152/RESULT.md`, `archive_152/BALANCE.md`, `archive_152/ROTATION-CONTROL.md`, `archive_152/source table`, `archive_152/measurements.json`.*

1. **Nested-ball mass monotonicity and Lorentz ellipsoid calibration.** On the quiet background ($`c_0 = 1`$), the energy density $`w = T^{00}`$ and momentum density $`\mathbf{g}`$ satisfy $`w \ge \lvert\mathbf{g}\rvert`$ pointwise (`BALANCE.md`), because for tangent-plane singular values $`s_1, s_2`$ of $`B = \mathrm{d}_x N`$, $`\lvert B^\top C u\rvert^2 \le (A - 1)(A - D)`$ implies $`(A - \sqrt{D})^2 - (A - 1)(A - D) = A(\sqrt{D} - 1)^2 \ge 0`$ in the root term and $`(A - 1 + A - D)^2 - 4(A - 1)(A - D) = (D - 1)^2 \ge 0`$ in the linear term. Consequently, the 4-momentum difference between concentric nested balls is future-causal and $`m_B = \sqrt{W_B^2 - P_B^2}`$ is nondecreasing in ball radius. Moreover, boosting a stationary core to velocity $`v`$ over a lab ball $`r`$ integrates over a rest ellipsoid $`x_{\mathrm{rest}}^2/\gamma^2 + \rho^2 < r^2`$ with rest integrals $`U = \int w_0`$ and $`S = \int \Pi_{xx}`$, giving
   ```math
   W_B = \gamma(U + v^2 S), \qquad P_B = \gamma v(U + S), \qquad W_B^2 - P_B^2 = U^2 - v^2 S^2.
   ```
   Hence velocity-matched isolated singles on the same aperture and grid are required to isolate true pair interaction excesses.
2. **$`>95\%`$ excess shell shedding and persistent shape match through $`t = 12`$.** On the finest meridian run (`h = 0.015`, $`r = 0.76`$, separation `6.4437` at $`t = 12`$), the two disjoint balls hold `87.21%` of total work (`37.98638` and `-9.24664` for $`H = +1`$; `38.29606` and `+10.36162` for $`H = -1`$; `11.19216` exterior). Subtracting velocity-matched isolated singles shows that between $`t = 3`$ and $`t = 12`$, excess mass $`\Delta m`$ falls from `2.05047` to `0.06550` (`96.81%` shed) for $`H = +1`$ and from `1.86070` to `0.08729` (`95.31%` shed) for $`H = -1`$, with moving-boundary flux reproducing $`\Delta m_B`$. After aligning centers and global phase, southern-cap ($`N_1 < 0`$) relative $`L^2`$ shape discrepancy at $`t = 12`$ is `0.03359` ($`H = +1`$) and `0.01559` ($`H = -1`$) on meridian `h = 0.015`, and `0.03929` / `0.01531` on 3D `h = 0.03375`.
3. **Spontaneous opposite axial charges and first-order axial-inertia rotation law.** Even with global axial charge $`Q_{\mathrm{total}} = 2.555\times 10^{-7}`$, the separated $`r = 0.76`$ balls at $`t = 12`$ (`h = 0.015`) carry **opposite residual axial charges** $`Q_{\mathrm{pair}} = -0.16410`$ ($`H = +1`$) and $`+0.28722`$ ($`H = -1`$), balanced by $`-0.12312`$ exterior. For a rigid internal rotation $`u = \Omega(e\times N)`$ boosted to velocity $`v`$, first-order Noether current integration over the lab-frame ellipsoid yields (`BALANCE.md`, `ROTATION-CONTROL.md`)
   ```math
   \int (j^0 - v j^x)\,\mathrm{d}^3 x = \frac{\Omega I_B(v)}{\gamma^2} + O(\Omega^3), \qquad
   \dot\phi_{\mathrm{lab}} = \frac{\Omega}{\gamma} = \frac{\gamma}{I_B(v)}\int(j^0 - v j^x)\,\mathrm{d}^3 x + O(\Omega^3).
   ```
   Integrating over $`t \in [7.5, 12]`$ predicts excess phase rotations `+1.48565 rad` ($`H = -1`$) and `-0.85311 rad` ($`H = +1`$), matching independent field phase markers (`+1.32871 / +1.32990 rad` and `-0.93817 / -0.85211 rad`) in sign and scale, and corroborated in full 3D (`h = 0.03375`: `+1.17298 / +1.20665 rad` vs `-0.12423 / -0.08255 rad`, with left-core magnitude remaining grid-sensitive).

### Table 5 · Package 152: Separated $`H = \pm 1`$ Cores vs Matched Singles, Excess Shedding, Axial Charges, and Phase Rotations ($`t = 12`$)

*Provenance: `archive_152/measurements.json` (`partition`, `long`, `edge`, `new-comparisons`, `phase`, `phase_crops`, `cart_runs`).*

| Subsystem / Quantity | Parameters | Left ($`H = +1`$) | Right ($`H = -1`$) | Control / Consistency |
|---|---|---:|---:|---|
| Partition at $`t = 12`$ ($`W_B`$, $`P_B`$) | Mer `h = 0.015`, $`r = 0.76`$, `sep = 6.4437` | `37.9864` / `-9.2466` | `38.2961` / `10.3616` | `87.21%` in balls (`11.1922` ext.) |
| Excess mass $`\Delta m(3) \to \Delta m(12)`$ | Mer `h = 0.015`, $`r = 0.76`$ | `2.05047` $`\to`$ `0.06550` (`96.81%`) | `1.86070` $`\to`$ `0.08729` (`95.31%`) | Both `>95%` excess shed |
| Excess mass $`\Delta m(3) \to \Delta m(12)`$ | Mer `h = 0.0225`, $`r = 0.76`$ | `1.52176` $`\to`$ `0.05630` | `1.56683` $`\to`$ `0.08871` | `outer = 18`: `0.05629` / `0.08870` |
| 3D excess mass $`\Delta m(3) \to \Delta m(12)`$ | 3D `h = 0.03375`, $`r = 0.76`$ | `1.66288` $`\to`$ `0.17123` | `1.32225` $`\to`$ `0.16347` | `min D = 6.480e-07`, `Pdrift = 0.04557` |
| Southern-cap $`L^2`$ shape discrepancy | $`t = 12`$, Mer `0.015` / 3D `0.03375` | `0.03359` / `0.03929` | `0.01559` / `0.01531` | Alt quad: `0.03317` / `0.03786` (`H=+1`) |
| Residual axial charge $`Q_{\mathrm{pair}}`$ / $`\Delta Q`$ | Mer `h = 0.015`, $`r = 0.76, t = 12`$ | `-0.16410` / `-0.16653` | `0.28722` / `0.28440` | $`Q_{\mathrm{ext}} = -0.12312`$, `Q_tot = 2.555e-07` |
| Phase markers vs inertia ($`t \in [7.5, 12]`$) | Mer `h = 0.015`, $`r = 0.76`$ | `-0.93817` / `-0.85211` (`-0.85311`) | `1.32871` / `1.32990` (`1.48565`) | Co-moving $`\Delta\int = -0.15525 / 0.26334`$ |
| 3D phase rotation ($`t \in [7.5, 12]`$) | 3D `h = 0.03375` vs `0.045` | `-0.12423` / `-0.08255` | `1.17298` / `1.20665` | `h = 0.045`: `-0.25360` / `1.03276` |

---

<a id="p153"></a>
## 5. Compactified Wave-Gradient Response, Retarded Current Factor, Uncut Multi-Core Balance, and Free-vs-Frozen Dynamics (Package 153)

### Theorem 5.1 (Integrable $`u^{\lvert m\rvert+1}`$ Tail Control, Sector Response Crossings, $`Q'_H(0) = -2 W S_H`$, and Exact Retarded Factor $`G(\chi)`$)

*Provenance: `archive_153/RESULT.md`, `archive_153/STATIC.md`, `archive_153/EXTERIOR.md`, `archive_153/SOURCE.md`, `archive_153/RETARDED-RATIO.md`, `archive_153/NEAR-FIELD.md`, `archive_153/FINITE-RAY.md`, `archive_153/source table`, `archive_153/static.json`, `archive_153/crossings.json`, `archive_153/retarded-ratio.json`, `archive_153/finite-ray.json`.*

1. **Compactified $`H = 1, 2`$ wave-gradient susceptibility & integrable tail control.** Setting $`G = I + \sum_i B_i B_i^\top`$, $`A = \det G`$, $`C = \mathrm{adj}\,G`$, and $`f(A) = 2F'_\alpha(A)`$, attaching a weak plane wave $`\phi(t, x)`$ ($`\partial_t\phi = v, \nabla\phi = -v\ell`$) shifts the determinant to $`A - 2v Z^\top C B_\ell - v^2 \lvert Z\times B_\ell\rvert^2`$ ($`Z = k\times N`$), giving frozen acceleration coefficient $`C_\ell = K_\ell/(2W)`$ with directional dependence $`C(\vartheta) = C_\perp + (C_\parallel - C_\perp)\cos^2\vartheta`$ and probe couplings $`\chi_z = \frac{1}{2}`$, $`\chi_\psi = \frac{1}{2(1 + 2\alpha)}`$ (`STATIC.md`). Fixing $`N(0) = e`$ at a single point permits a linear $`O(u)`$ ($`u = R/r`$) tail term whose $`S`$ integral diverges linearly in $`r`$ (`EXTERIOR.md`); repeating all relaxations in the integrable $`u^{\lvert m\rvert+1}`$ exterior space (`119/122` accepted static profiles on `Q2 64/40/64`) yields $`C_1/C_2`$ decreasing from `1.17365` ($`\alpha = 0.01`$) to `0.93368` ($`\alpha = 2`$). Opposite-sign brackets on consistent finite-element grids (`Q2 40` and `Q2 64`) locate transitions in `[0.070461, 0.076461]` ($`C_{\perp,1} - C_{\perp,2} = 0`$), `[0.179643, 0.185643]` ($`\langle C\rangle_1 - \langle C\rangle_2 = 0`$), and `[1.847896, 1.897896]` ($`H = 1`$) / `[1.709649, 1.759649]` ($`H = 2`$) for $`\chi_\psi/\langle C\rangle = 2`$ (`crossings.json`), whereas **exact continuum roots and root uniqueness remain `OPEN`** (`RESULT.md`, `OPEN.md`).
2. **Rotational charge susceptibility $`Q'_H(0) = -2 W S_H`$ and sector non-proportionality.** On any differentiable stationary branch at $`a = 0`$, $`\partial_a W = -Q`$ gives $`Q'_H(0) = -2 W S_H`$. At $`\alpha = 0.1`$ (`Q2 64/40/64`), $`S_1 = +0.00151427`$ ($`T_1 = -0.33192`$) and $`S_2 = -0.01761944`$ ($`T_2 = +6.33626`$) have opposite signs, excluding universal proportionality to $`W`$; at $`\alpha = 2`$ on the fine quartet, $`S_1 \in [0.046077, 0.046515]`$ and $`S_2 \in [-0.072062, -0.072015]`$ (strict outward enclosures).
3. **Leading-order retarded gradient factor $`G(\chi)`$ and near-field vs. finite-ray limits.** At leading order of the weak linearized exterior Milne problem with no incoming wave, assuming $`\sigma(\tau) = \dot Q_H = T_H \dot a(\tau) \neq 0`$ and assuming the late-time power law $`a(\tau) = C/\tau^3`$ (and adiabatic source law) holds across the entire accessed segment of the past light cone $`\tau_r \in [\tau e^{-\chi}, \tau]`$ (`SOURCE.md`, `RETARDED-RATIO.md`), the retarded exterior radial gradient relative to instantaneous $`\sigma/(4\pi R_A^2)`$ ($`R_A = \tau\sinh\chi`$) is algebraically
   ```math
   \frac{\partial_{\hat r}\psi}{\sigma(\tau)/(4\pi R_A^2)} = e^{4\chi}(\cosh\chi - 4\sinh\chi) = G(\chi), \qquad G'(\chi) = -15 e^{4\chi}\sinh\chi < 0 \;\; (\chi > 0),
   ```
   which flips sign uniquely at $`\chi = \mathrm{artanh}(1/4)`$ (giving `0.74757` at $`R = 2.4`$ and `0.48663` at $`R = 3.2`$ for $`\tau_0 = 16`$; this leading formula does not transfer to fixed-$`\tau, R_A \to \infty`$ across the early preparation front). In the conditional adiabatic near-field limit ($`\chi \ll 1`$, `NEAR-FIELD.md`), frozen core acceleration carries the combination $`16 C_i + 10 S_i`$ with local probe ratio $`4\kappa_l(1)/(16 C_i + 10 S_i)`$, while finite-ray path integration (`FINITE-RAY.md`) at $`B = 2.4, 3.2`$ gives $`\delta n_x/\delta v_x = -2.06798, -31.65310`$ ($`H = 1`$) and $`-3.66072, -56.03200`$ ($`H = 2`$) for the latitudinal probe.

### Theorem 5.2 (Transitively Symmetric Uncut Multi-Core Balance and $`96^3`$ Long-Wave Free-vs-Frozen Dynamics)

*Provenance: `archive_153/RESULT.md`, `archive_153/CYCLIC.md`, `archive_153/GROUP-OUTCOME.md`, `archive_153/DYNAMICS.md`, `archive_153/IDENTICAL-START.md`, `archive_153/source table`, `archive_153/group-verdict.json`, `archive_153/triangle.json`.*

1. **Group-invariant uncut-tail multi-core pairs & triples.** Transitive permutation of vertex centers by a finite rotation subgroup $`G \subset SO(3)`$ alone is not sufficient for equal local charge histories; equality $`\int w(g^{-1}x)\Delta J^0\,\mathrm{d}^3 x = \int w(x)\Delta J^0\,\mathrm{d}^3 x`$ on smooth evolutions holds when the **entire initial Cauchy pair $`(N_0, \pi_0)`$ is $`G`$-invariant** (satellite cores generated by $`G`$ acting on the spatial argument with coinciding exterior tails, $`G`$-invariant initial Milne radial phase and radial velocity, and $`G`$-invariant target-space generator and axial-charge axis; `CYCLIC.md`). Preserving full tails inside the causal cube (`uncut-groups.json`, `group-verdict.json`), at $`R = 2.4`$ pairs ($`n = 2`$), odd local charge derivatives fall in the strict 5-digit outward enclosures `[-0.04871, -0.02490]` ($`H = 1`$, opposite in sign to stationary prediction `+0.00413`) and `[-0.26300, -0.12899]` ($`H = 2`$, vs `-0.07880`). Under Package 153's polygon sign convention, **the positive radial direction points inward toward the polygon center** (`CYCLIC.md`, `GROUP-OUTCOME.md`). Accordingly, for `H = 2, R = 3.2, n = 3`, the resolved negative windowed momentum derivative (strict 5-digit outward enclosure `[-0.03295, -0.00975]`, nominal `-0.02868`, shift sum `0.02621`) is directed **outward (away from the polygon center)**, while the sign of its centroid acceleration remains **unresolved** (`[-0.000439, +0.000687]`, `sign = 0`). Across all 12 uncut `(H, R, n)` configurations, `128^3` refinement on the $`H = 2, R = 2.4`$ triple reverses sign across apertures (`+0.001060` at $`r = 0.75`$ vs `-0.005083` at $`r = 1.0`$, spread `0.010434`), leaving zero systems with a passed signed centroid acceleration across resolutions and apertures (`acc_sign = 0` on 11/12 and rejected at `128^3` on the 12th).
2. **$`96^3`$ identical-start long-wave free-vs-frozen acceleration and $`k = 10`$ probe ratio.** Starting from identical `Q2 64 R8` profiles at $`\alpha = 0.1`$ on `96^3` (`T = 0.6, r = 1.6, G = 0.00021294`), $`H = 2`$ free centroid acceleration $`A_2/G = -0.0199421`$ (spread `0.0151971`) separates cleanly from frozen `+0.0246451` (diff `-0.0445872`), whereas $`H = 1`$ free $`A_1/G = +0.0075920`$ (spread `0.0273145`) flips sign across radii (frozen `+0.0274951`, diff `-0.0199031`), and inter-sector $`(A_1 - A_2)/G = +0.0275341`$ exceeds its spread `0.0162221` (vs frozen `0.0028501`). Short wave packets at $`k = 10`$ bend by `+5.7522e-05` (phase) and `+6.9018e-05` (latitudinal), giving polarization ratio `1.1999` (near $`1 + 2\alpha = 1.2`$), with `angle / (T A_1) = +59.30, +71.15` and `angle / (T A_2) = -22.58, -27.09`.

### Table 6 · Package 153: Compactified Static Crossings, Retarded Gradient Factor, and Uncut Multi-Core Balance

*Provenance: `archive_153/static.json`, `archive_153/crossings.json`, `archive_153/retarded-ratio.json`, `archive_153/finite-ray.json`, `archive_153/group-verdict.json`, `archive_153/triangle.json`, `archive_153/source table`.*

| Subsystem / Quantity | Parameters | $`H = 1`$ / Left | $`H = 2`$ / Right | Bracket / Control |
|---|---|---:|---:|---|
| Static response ratio $`\langle C_1/C_2\rangle`$ (`Q2 64`) | $`\alpha = 0.01 \to 2.0`$ (`p = 2, factor = 8`) | `1.17365` (`0.01`) | `0.93368` (`2.0`) | Min ratio: `1.14785` $`\to`$ `0.89068` |
| Sector zero crossings ($`C_{\perp,1} - C_{\perp,2}`$, $`\langle C\rangle_1 - \langle C\rangle_2`$) | Agreed `40/64` brackets (`target = 0`) | `0.073461` (`[0.070461, 0.076461]`) | `0.182643` (`[0.179643, 0.185643]`) | `119/122` accepted static profiles |
| Optical-ratio crossing $`\chi_\psi/\langle C\rangle = 2`$ | `Q2 64` at $`\alpha = 2`$; bracket (`target = 2`) | `1.90093` (`[1.847896, 1.897896]`) | `1.76905` (`[1.709649, 1.759649]`) | Parallel at $`\alpha = 2`$: `2.05112` / `2.12166` |
| Charge susceptibility $`S_H`$ & $`T_H`$ | $`\alpha = 0.1`$ (`Q2 64`); $`\alpha = 2`$ (`S` range) | `0.00151427` / `-0.33192` | `-0.01761944` / `6.33626` | $`\alpha = 2`$: `[0.046077, 0.046515]` / `[-0.072062, -0.072015]` |
| Retarded gradient factor $`G(\chi)`$ & finite-ray | $`R \in \{2.4, 3.2\}`$ ($`\tau_0 = 16`$); latitudinal `z` ray `n = 32` | `0.74757` / `0.48663` (`G`) | `-2.06798` / `-31.65310` (`H=1`) | $`H = 2`$ ray: `-3.66072` / `-56.03200` |
| Uncut $`R = 2.4`$ pair charge rate (5-digit outward) & $`H = 2`$ triple | $`\alpha = 0.1`$, `uncut-groups`, `128^3` triple | `[-0.04871, -0.02490]` (`H=1`) | `[-0.26300, -0.12899]` (`H=2`) | `128^3` triple: `0.001060` / `-0.005083` (`0.010434`) |

### Table 7 · Package 153: $`96^3`$ Identical-Start Long-Wave Free-vs-Frozen Acceleration and $`k = 10`$ Probe Ratio

*Provenance: `archive_153/source table` (`identical_maps`, `identical_difference`, `same_map_angle_ratios`).*

| Subsystem / Quantity | Parameters | $`H = 1`$ / Phase (`p = 1`) | $`H = 2`$ / Latitudinal (`p = 2`) | Control / Difference |
|---|---|---:|---:|---|
| Free vs frozen acceleration $`A/G`$ | `96^3`, `T = 0.6, r = 1.6`, $`G = 0.00021294`$ | `0.0075920` / `0.0274951` | `-0.0199421` / `0.0246451` | Diffs: `-0.0199031` / `-0.0445872` |
| Control spread & inter-sector $`(A_1 - A_2)/G`$ | Same window (`dt/2`, `Q2 64 R8`) | `0.0273145` (not sep.) | `0.0151971` (separated) | $`(A_1 - A_2)/G = 0.0275341`$ (spread `0.0162221`, frz `0.0028501`) |
| Short-packet $`k = 10`$ bending angle | `96^3`, `r = 1.6, T = 0.6` | `5.7522e-05` | `6.9018e-05` | Ratio `1.1999` (near `1.2`) |
| Normalized angle / $`(T A_H)`$ | `96^3`, `k = 10`, wide window | `59.30` / `71.15` (`T A_1`) | `-22.58` / `-27.09` (`T A_2`) | Sign flips on smaller window |

---

## 6. Tier III · Honest Exclusions and Explicit `OPEN` Ledger

In strict adherence to our three-tier epistemic discipline, every theorem in Sections 2–5 is scoped strictly to its stated PDE hypotheses, and every unresolved wall across sealed source Packages 150, 151, 152, and 153 is recorded below without overclaiming:

1. **Open-space curved-ring saddle branch & late inertia (Package 150).** Infinite constrained Morse index rules out any local work minimum at $`\nu \neq 0`$ on open space with uniformly normal far field under constraint regularity and admissibility of free far-zone compact variations, bounded-domain relaxed rings lose enclosed action upon domain expansion (`6` $`\to`$ `8` $`\to`$ `10`), and dynamical inertia $`aM`$ shifts oppositely between `[5, 7]` and `[6, 8]` across resolutions; existence of a radiating-zero saddle branch and asymptotic remnant inertia remain `OPEN`.
2. **Continuum pair merger, finite-shell asymptotic law, & oscillating opposite-rate polar walls (Package 150).** Integer homotopy certifies interpolant index `+2` through merger at $`R/\sqrt{\alpha} = 7`$, and finite-shell radial balance holds linearly on finite windows, while continuum merger times, asymptotic binding, high-density continuum $`D > 0`$, and nonrigid oscillating opposite-rate polar walls remain `OPEN`.
3. **Exact periodic $`\pi_4(S^2)`$ orbit, late $`H = \pm 1`$ remnant, spherical shell return, & global $`SO(3)`$ parity certificate (Package 151).** The flat-cutoff $`C^\infty`$ (globally non-analytic) odd cycle has an open vacuum interval and nonzero variational residual; the prepared mid-slice $`H = \pm 1`$ fragments separate further through $`t = 7.5`$, spherical shells disperse even from equilibrium radii, and chiral parity $`\Delta W(+1) = -\Delta W(-1)`$ is measured on finite grids/orientations, while exact odd periodic orbits, infinite-time remnant fate, other slip-capable periodic shells, and a continuous global $`SO(3)`$ certificate on a relaxed profile remain `OPEN`.
4. **Asymptotic stationary convergence & continuum phase-rate limit of separated cores (Package 152).** Disjoint moving balls shed `>95%` of excess mass through $`t = 12`$ and exhibit opposite residual axial charges with inertial-calibrated phase rotation, while $`t \to \infty`$ convergence to boosted stationary solitons, universal threshold energy, late-time persistence of internal rotation, spectral width, and arbitrary non-axisymmetric continuum limits remain `OPEN`.
5. **Non-axisymmetric continuum branches, uncut multi-core $`1/R^2`$ force law, & asymptotic $`A/G`$ convergence (Package 153).** Exact `O(u)` tail divergence in $`S`$ is eliminated in the integrable $`u^{\lvert m\rvert+1}`$ space (`119/122` accepted static profiles), and `H = 2` free acceleration separates from frozen at `96^3`, while exact 3D rotating non-axisymmetric branches, unique continuum crossing coordinates, universal $`1/R^2`$ multi-core attraction (removed at `128^3` for the sole triple candidate), $`H = 1`$ radius-convergent free acceleration sign, and infinite-wave / zero-amplitude continuum limits remain `OPEN`.

### Table 8 · Explicit `OPEN` Ledger and Sealed source Archive Provenance

| Open Wall / Problem | Exact Status & Obstruction | Primary Archive Provenance |
|---|---|---|
| Open-domain curved-ring saddle branch & asymptotic remnant inertia | Infinite constrained Morse index excludes open-space local minimum at $`\nu \neq 0`$ under constraint regularity and admissibility of free far-zone compact variations; domain expansion `6 -> 8 -> 10` sheds enclosed $`J`$ (`0.60896 -> 0.09725 -> 0.00661`), and late $`aM`$ shifts oppositely across grids; zero-trace saddle branch and asymptotic inertia remain open | `archive_150/OPEN.md`, `archive_150/EXTERIOR-INDEX.md`, `archive_150/RING.md`, `archive_150/REJECTED.md`, `archive_150/source table` |
| Continuum $`H = 1+1`$ merger, infinite-time shell stress law, & nonrigid oscillating opposite-rate polar wall | Interpolant Hopf index `+2` certified across finite merger (`0.8/1.0` vac); $`\rho = 0.4`$ minimal $`D`$ drops `9.54e-5 -> 1.43e-5`; smooth quadratic pole touches open (`1.57134 / 1.57115`); continuum merger, high-density asymptotics, and breathing opposite-rate walls remain open | `archive_150/OPEN.md`, `archive_150/PAIR.md`, `archive_150/WALL.md`, `archive_150/POLE-BOUND.md`, `archive_150/REJECTED.md`, `archive_150/source table` |
| Exact odd periodic $`\pi_4(S^2)`$ orbit, late $`H = \pm 1`$ fate, & slip-capable periodic spherical shells | Explicit flat-cutoff $`C^\infty`$ odd cycle has vacuum interval and nonzero residual; prepared $`H = \pm 1`$ fragments separate further carrying `[85.40%, 87.65%]` work at $`t = 7.5`$; spherical shells disperse (`7.85% / 13.64%` at $`t = 15`$); exact odd periodic solution, asymptotic remnant, and slip-capable shells remain open | `archive_151/OPEN.md`, `archive_151/CYCLE.md`, `archive_151/SHELL.md`, `archive_151/REJECTED.md`, `archive_151/source table` |
| Global continuous $`SO(3)`$ parity certificate on relaxed profiles | Chiral $`H_{\mathrm{bg}} = 0`$ parity gives $`\Delta W(+1) = -\Delta W(-1)`$ (`-0.00024088`, `-0.00037187` on `128` az.) and $`\lambda = 0`$ vs $`\lambda = 1`$ common-longitude control; continuous global $`SO(3)`$ certificate and relaxed-profile drift control remain open | `archive_151/OPEN.md`, `archive_151/PARITY.md`, `archive_151/COMMON-PHASE.md`, `archive_151/FIRST-VARIATION.md`, `archive_151/REJECTED.md` |
| Asymptotic $`t \to \infty`$ convergence, excitation threshold, & continuum phase rate of separated $`H = \pm 1`$ cores | Disjoint balls shed `>95%` excess mass by $`t = 12`$ (`96.81%`, `95.31%`), carry opposite charges (`-0.16410`, `+0.28722`), and match inertial phase rotation (`-0.93817 / -0.85211` vs `-0.85311`; `1.32871 / 1.32990` vs `1.48565`); asymptotic stationary convergence, persistence of rotation, and continuum limits remain open | `archive_152/OPEN.md`, `archive_152/BALANCE.md`, `archive_152/ROTATION-CONTROL.md`, `archive_152/REJECTED.md`, `archive_152/source table` |
| Non-axisymmetric continuum branches, uncut multi-core force law, & asymptotic $`A/G`$ / ray limits | Integrable $`u^{\lvert m\rvert+1}`$ brackets give crossings `[0.070461, 0.076461]` and `[0.179643, 0.185643]`, and $`H = 2`$ separates from frozen (`-0.0199421` vs `+0.0246451`), while `128^3` removes the sole uncut triple acceleration sign and $`H = 1`$ flips sign with radius; universal $`1/R^2`$ attraction, $`H = 1`$ continuum acceleration, and eikonal limit remain open | `archive_153/OPEN.md`, `archive_153/EXTERIOR.md`, `archive_153/GROUP-OUTCOME.md`, `archive_153/DYNAMICS.md`, `archive_153/REJECTED.md`, `archive_153/source table` |

---
