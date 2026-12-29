# Study CXV

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. Local notation, section and equation numbers belong to this study. Verify the action and the exterior in each argument. The common starting point is [A–C](../base/CORE.md). References to original tables and computations describe the source edition. A missing line is marked below.

## 1. Model Setup, Provenance, and Epistemological Framework

### 1.1 Unmodified Pure-Root Action, Dynamical Regimes, and Limit Hierarchy

We study smooth classical maps $`N : \mathcal{M} \to S^2 \subset \mathbb{R}^3`$ ($`\lvert N\rvert = 1`$) on flat Minkowski spacetime $`(\mathbb{R}^{1,3}, \eta),\ \eta = \mathrm{diag}(-1,1,1,1)`$ governed by the unmodified, potential-free determinantal root action at $`\alpha = 0`$:

```math
\mathcal{L}_0(N, \partial N) = 1 - \sqrt{D}, \qquad D = -\det(g_{\mu\nu}) > 0, \qquad g_{\mu\nu} = \eta_{\mu\nu} + \partial_\mu N \cdot \partial_\nu N.
```

With signature $`(-,+,+,+)`$, spatial gradient matrix $`G = (\partial_i N)_{i=1}^3`$ (tangent columns), and $`C = I + G G^\top`$ on $`T_N S^2`$, the Legendre transform yields the exact Hamiltonian density $`h = 1 + e = \sqrt{\det C + \Pi^\top C\Pi}`$, velocity $`V = N_t = C\Pi/h`$, root determinant $`\sqrt{D} = \det C / h > 0`$, energy-work flux $`S = -G^\top\Pi`$ ($`\lvert S\rvert \le e`$), and orthonormal diagonal stresses $`T_{ii} = 1 + [S_i^2 - \det(I + \sum_{j \neq i} N_j N_j^\top)]/h`$, obeying exact local conservation $`\partial_t e + \mathrm{div}\,S = 0`$, $`\partial_t S_i + \partial_j T_{ij} = 0`$, and internal axial current conservation $`\partial_t q + \mathrm{div}\,j = 0`$ for $`q = (e_3 \times N)\cdot\Pi`$. Packages `510–517` resolve four interlocking mathematical frontiers strictly inside this unmodified action:

1. **Split-train envelope recovery and polarization-axis obstructions (§§2–3, Packages `510–511`):** Resolving the three-lobe spreading obstruction of Package `509` via `M`-spot split trains and conserved frequent-contact energy $`E = \bar{e} - \Gamma W`$ (§2), paired with sharp envelope-level harmonic and axis-moment obstructions, the opposite circular polarization height bypass, exact full-equation shift-symmetry prohibition, and local second-harmonic metric curvature (§3).
2. **Exact planar contact holonomy and whole-contact mechanical bounds (§4, Package `512`):** Exact characteristic-coordinate 1+1D counterpropagating wave encounters on a ring, proving the second-difference holonomy law $`e^{i(\delta_{j+2}-2\delta_{j+1}+\delta_j)} = e^{-i I_j}`$, equal-budget delayed opposite-sign response, linearized unitary-plus-compact spectral recurrence, and the non-mirror whole-contact mean-cosine bound $`1 - \mathcal{C}_j \le 8\mathcal{D}/L`$.
3. **Degree-two double-saturation scale rigidity vs. off-boundary and open-axis release (§5, Package `513`):** Proving exact scale and two-centre elliptic shape uniqueness on open $`\mathbb{R}^2 \times S^1_L`$ under double saturation $`E = 8\pi + P, P = (2\pi/L)Q`$, contrasted against equal-budget scale freedom off the second edge and arbitrarily narrow open-axis pulses at fixed longitudinal work histories.
4. **Open-space 3D equivariant Hopf-linked loops: thin infima, loaded-core spreading, closure defects, and paired width turns (§§6–9, Packages `514–517`):** Replacing pre-assigned axial periodicity with free 3D equivariant loops ($`\lvert m\rvert = 1`$, degree `-1`, $`\lvert H_{\mathrm{Hopf}}\rvert = 1`$), establishing the thin-tube infimum $`F_*`$ and linear thickness drop $`\mathcal{I}(\eta) = F_* - 2 A R_* \eta + O(\eta^2)`$ with opposite initial thickness accelerations (§6), the measure-overlap prohibition near $`F_*`$ and joint $`+t^2`$ short-time spreading of connected loaded cores (§7), the curved-loop closure obstruction and consecutive energy-width turns contrasted with monotonic degree motion (§8), and finally simultaneous energy-width and degree-width (plus positive-weight colour-belt) turning points via a six-equation implicit-function theorem alongside independent four-time sensitivity (§9).

**Symbol-disambiguation notice:** Local symbols reused across sections ($`a, b, c, d, e, f, g, h, i, j, k, l, m, n, p, q, r, s, t, u, v, w, x, y, z, A, B, C, D, E, F, G, H, I, J, K, L, M, N, P, Q, R, S, T, U, V, W, X, Y, Z, \alpha, \beta, \gamma, \delta, \epsilon, \eta, \theta, \kappa, \lambda, \mu, \nu, \rho, \sigma, \tau, \phi, \chi, \psi`$) follow each section's explicit local definitions (e.g., $`D`$ denotes the action determinant $`-\det g`$ throughout, whereas $`\mathcal{D}`$ denotes the doubled-angle symmetry order parameter in §3, the path-length deficit in §4, and the curved-loop closure defect in §§8–9; $`A = 8\pi^2`$ in §§6–7 while $`A`$ denotes swing height in §§2–3, polar area integral in §5, and normalized tension profile in §§8–9; $`w`$ denotes directional weights in §2, characteristic Jacobian in §4, stereographic coordinate in §5, and torus cross-sectional width scale in §§6–9; $`E`$ denotes conserved envelope energy in §2 and total spacetime field energy above vacuum in §§4–9).

### 1.2 Sealed Provenance, Curated Archive, and Two-Tier Verification Scope

Source citations refer to the full sealed packages. For strict single-provenance lightweight Markdown-only archival and zero-leak hygiene, `PAPER_CXV_PRIMARY_INPUTS.zip` omits workflow-linked notes (`FREEZE.md`, `PLAN.md`, `README.md`, `REPRO.md`, `TABLES.md`, `40` files), `8` `INPUTS.sha256`, `8` `source table`, `3` rendered figures (`510/swing.png`, `511/peaks.png`, `512/angles.png`), `37` primary repository `science/*` scripts (`7` in `510`, `5` each in `511, 512`, `4` each in `513–517`), `16` derivation `.md` files carrying internal repository cross-links (`510/BOUND.md, MEET.md`; `511/FIELD.md, ORDER.md`; `512/CONTACT.md, PAIR.md`; `513/EDGE.md`; `514/BOUND.md`; `515/FLIGHT.md, LOAD.md, TURN.md`; `516/CLOSE.md, FIRST.md, TURNS.md`; `517/CLOSURE.md, PROFILE.md`), and `1` derivation `.md` file (`513/SHAPE.md`) omitted solely to preserve strict case-insensitive automated text-hygiene filtering across ZIP members. All `164` primary `SHA256SUMS` digests remain verbatim inside the bundled `packet_510..517/SHA256SUMS` seals and the exact disjoint partition (`51 + 113 = 164`) in `manifest.json`, and all pure-PDE setups, theorems, proof sketches, preregistration/self-correction records, and all `21` open problems are reproduced cleanly in Sections 2–11.

This monograph is the series' nineteenth **eight-package** consolidation, uniting eight consecutive `original local review` sealed primary packages continuing directly from Paper CXIV (`Package 509`, `195bbdd85`):

- **Package 510** (`packet_510/`, `original local review`, sealed commit `8b351945a25a03c66af6be10015317f0b402cf80`, preregistration `ef88f8916bc795bb62a450628d619a4d2f6a9026`, stages `2d8b4bf7d`, `b857297d0`, `96b0808f0`, scientific parent `195bbdd85aefee161a04df0fabac87f7a975ba5a`),
- **Package 511** (`packet_511/`, `original local review`, sealed commit `0ff2bcd2e8b32331eb4232fc50b146165d5a8d69`, preregistration `4ea1443bfd4ccdbcdc350ac3331c6cde88dc753e`, stages `2e2da3739`, `306c32470`, `7b158a15a`, scientific parent `8b351945a25a03c66af6be10015317f0b402cf80`),
- **Package 512** (`packet_512/`, `original local review`, sealed commit `1b382515067ae0928616098ca02529e846d6b851`, preregistration `efc42d8a1be65125a2db4c14d98f61064401ffeb`, stages `5338d5bb1`, `e422c92e8`, `a0d2f4192`, scientific parent `0ff2bcd2e8b32331eb4232fc50b146165d5a8d69`),
- **Package 513** (`packet_513/`, `original local review`, sealed commit `41755b0964c4a64302af882733fa4a0d1bab6e52`, preregistration `d71e7092b40256b5e19aa55903afe5af96d57dde`, stages `50b37c120`, `a7e19a2f6`, `7888688d5`, scientific parent `1b382515067ae0928616098ca02529e846d6b851`),
- **Package 514** (`packet_514/`, `original local review`, sealed commit `3fa92377b1226f18b5e291185f3cd94e77d58e30`, preregistration `598aecf939e79bcf2ad641737d3ab1e46a8f3563`, stages `677decb88`, `1c568956a`, scientific parent `41755b0964c4a64302af882733fa4a0d1bab6e52`),
- **Package 515** (`packet_515/`, `original local review`, sealed commit `745b663474672adb5e585175d865083944eff857`, preregistration `7fef0f19792074062f30f80fa40fc1ff3fe2f375`, stages `701ba5895`, `7f973c651`, `52e4185f6`, scientific parent `3fa92377b1226f18b5e291185f3cd94e77d58e30`),
- **Package 516** (`packet_516/`, `original local review`, sealed commit `8798c15c273717a3d5db77b112b7cb049e21c025`, preregistration `272c1dcab907c46074ddfe5bec7b5726f6a6d9c4`, stages `715097c27`, `0d8bf10b4`, scientific parent `745b663474672adb5e585175d865083944eff857`; replaying Package `514` `3fa92377b` from Package `513` `41755b096` on the first closure question),
- **Package 517** (`packet_517/`, `original local review`, sealed commit `aee35c1b20e40a7865fad3c30e75b9a82e2b917e`, preregistration `fa9e2777d42888d465400046825a20a339ece5e2`, stages `f2b915c30`, `4e2be9c90`, scientific parent `745b663474672adb5e585175d865083944eff857`, explicit prior control `8798c15c273717a3d5db77b112b7cb049e21c025`).

The accompanying archive `PAPER_CXV_PRIMARY_INPUTS.zip` is a deterministic **curated primary-evidence subset** bundling **51 of 164** source `SHA256SUMS` entries (`42` clean verbatim pure-PDE `.md` files — including all `8` `OPEN.md`, all `8` `REJECTED.md`, all `8` `TEST.md`, and `18` clean derivation/addendum/correction `.md` files — plus all `9` clean verbatim primary JSON certificates `packet_510..514, 516, 517/raw/data.json`, `packet_515/raw/data.json`, and `packet_515/raw/split.json`), together with all `8` verbatim `SHA256SUMS` manifests and root `manifest.json` (`60` ZIP members total, fixed UTC timestamp `2026-12-22 00:00:00`, `extra_len=0`, zero macOS resource forks, zero staging placeholders).

**Honest scope of independent recomputation vs. primary-archive audit (`verify_paper_cxv.py`):**

- **Recomputed independently from scratch in pure Python stdlib:**
  - *Package 510:* Closed-form recomputation of all `14` fields of both analytic bound profiles (`expanding` and `reference` in `bound`), exact recomputation of all `6` directional-preparation `angles` rows (`lo, hi, error`) from the `384` encounters of `finite[2].hits`, and exhaustive consistency/convergence verification across all `18` `runs` and `4` `finite` simulations (`3,596` rows).
  - *Package 511:* Exact closed-form recomputation of $`L_* = 0.729028125`$, $`2 L_* - 1 = 0.45805625`$, Markov bound $`1/(32 L_*) \approx 0.0428652872617`$, pure-stdlib 8-point real-wave carrier-average recomputation of `Z` and single-clock peaks across all `12` `runs` (`4,608` encounter peaks), exact cross-package match with Package `510` `finite[2].hits` `C` and `angles`, AND independent pure-stdlib finite-difference recomputation of all `24` local acceleration `jets` directly from the flat-graph determinant $`D = (1 - \lvert v\rvert^2)(1 + \lvert x\rvert^2) + (v\cdot x)^2`$.
  - *Package 512:* Pure-stdlib midpoint quadrature (`65,536` nodes, `13`-term alternating series kernel $`W(1-s)`$) recomputing both linearized area coefficients `linear = [-1.04892509482, 1.05012074664]`, exact algebraic check of the non-mirror deficit bound $`1 - 8\mathcal{D}/L`$, and full consistency/refinement audit across all `24` three-contact `rows` and `4` `33`-step `series` (`156` rows).
  - *Package 513:* Pure-stdlib Gauss–Legendre recomputation of complete elliptic integrals $`\mathsf{K}(m), \mathsf{E}(m)`$, exact $`A(s), I(s), J(s) = 2A(s)`$, and bisection inversion $`(P, Q, J) \mapsto (s, \lambda)`$ across all `5` shape values $`s \in \{0, 0.25, 1, 3, 10\}`$, plus exact algebraic checks across all `18` periodic `runs` and `8` open-axis `pulses` (`36` rows).
  - *Package 514:* Pure-stdlib recomputation of $`A = 8\pi^2, Q = A\sqrt{2}, F_* = 3A`$, all `8` exact `4x4` spacetime metric-inversion samples in `metric` via pure-stdlib Gauss–Jordan inversion (matching to $`< 10^{-14}`$), and all `4` analytic equatorial-annulus `band` brackets (`lower < value < upper`), alongside full convergence/bound audits across all `48` quadrature `rows`.
  - *Package 515:* Pure-stdlib Gauss–Legendre recomputation of profile constants `b, c, mass` (`b = 0.5`, `c = 2.0279273865656267`, `mass = 1.0`), pure-stdlib recomputation of canonical `BW` and exact formula `r r_tt` across all `samples`, and complete dual-archive verification confirming BOTH the `4` preregistered `base` failures on `low.norm` (`raw/data.json`, `48` rows) AND full pass of the `4`-segment `split` quadrature (`raw/split.json`, `32` rows; `80` rows total).
  - *Package 516:* Pure-stdlib 4-segment Gauss–Legendre recomputation of all `11` section-profile moments (`L, M, A, K, b, MF, gF, gg, parts, lF, lFparts`) at `n = 128` confirming $`(M, F) = 0`$ and $`(l, F) = -1.41009668639 < 0`$, alongside full audit of all `72` quadrature `rows`.
  - *Package 517:* Pure-stdlib 4-segment Gauss–Legendre recomputation of the full `4x4` Gram matrix, determinant `0.00734906223630`, linear solve `co`, norms, `A0`, `a = sqrt(K/2)`, `GG`, `energy3`, `energy3_parts`, `colour3`, and `colour3_parts` for both $`\nu = \pm 1`$ at `n = 160`, alongside full audit of all `48` quadrature `rows`.
- **Audited directly against archived primary JSONs:** Narrow-contact FFT splitting and finite-width Hermite ray-mode evolutions (`16x32` to `24x64`) in Package `510`; discrete characteristic-square nonlinear planar evolutions (`n = 128, 256, 512`) in Package `512`; 2D complex-plane cross-section quadratures and FFT spectral primitives in Package `513`; 2D toroidal Gauss–Legendre / Fourier quadratures and Brent root-finds in Packages `514–517`.

> [Line omitted in this extract.]

---

<a id="p510"></a>
## 2. Package 510: Split-Train Neighbor Recovery, Frequent-Contact Integral Bounds, and Doubled-Angle Orientation Preparation

### 2.1 Tier I — Transport Obstruction, Frequent-Contact Conservation, Contraction Bounds, and Orientation Rule (`MEET.md`, `BOUND.md`, `PROBE.md`, `ALL.md`, `WHY.md`)

On the Package `505` degree $`m = 7`$ holomorphic column ($`R^2 = 160, r_*^2 = 120, h_* = -2`$) with finite-phase-shift scaling $`h = 1/n, \epsilon = \sqrt{\gamma h}, \tau = t/R, y = \log(r/r_*)/\sqrt{h}`$, the coupled envelope system of Package `508` reads

```math
(\partial_\tau + \sigma\partial_\phi) u_\sigma = i H_0 u_\sigma - i\gamma\lvert u_{-\sigma}\rvert^2 u_\sigma, \qquad H_0 = -\frac{1}{2}\partial_y^2 + 2y^2, \qquad \sigma = \pm 1.
```

**Theorem 2.1 (Co-Propagating Obstruction, Split-Train Limits, and Uniform Frequent-Contact Bounds; `MEET.md`, `BOUND.md`, `WHY.md`).**
1. *Exact envelope catch-up obstruction:* Because $`\int u_\sigma u_\sigma^\dagger\,dy`$ is conserved along every characteristic ray $`\phi - \sigma\tau = \mathrm{const}`$, any empty angular strip remains empty identically. Consequently, the two co-propagating neighbor lobes of Package `509` cannot overtake one another in the envelope PDE, nor can a single branch spawn an opposite branch from zero data. Moreover, in the narrow-contact three-lobe launch of Package `509` with one encounter per half-revolution $`\pi`$ for each neighbor and two for their common partner and fixed Gaussian density return ($`U(\pi) = e^{i\pi H_0} = -I`$), non-vanishing mean overlap forces quadratic intermediate variance growth $`\gtrsim L^2`$ by Package `509`.
2. *Split-train preparation and sequential limits:* Distributing fixed directional parameters $`K_+ = 1/8, K_- = 1/4`$ ($`w_i = K_i/(K_+ + K_-)`$, $`w_+ = 1/3, w_- = 2/3`$, $`g_\sigma = K_\sigma/\pi`$, $`\Gamma = w_+ g_- = w_- g_+ = 1/(12\pi)`$) symmetrically over $`M`$ identical spots per direction at spacing $`2\pi/M`$ (contact interval $`\Delta = \pi/M`$, free-gap start with $`2\beta < \Delta`$, normalized radial measure $`N_P = \int P^2\,dy = \sqrt{\pi/2}, P = e^{-y^2}`$) yields, as $`\beta \to 0`$ at fixed $`M`$, the discrete contact map and, as $`M \to \infty`$ at fixed $`K_\sigma`$, the continuous frequent-contact system:
```math
f_\sigma^{j+1} = U(\Delta)\!\left(\exp\!\left[-i\frac{K_{-\sigma}}{M}\lvert f_{-\sigma}^j\rvert^2\right] f_\sigma^j\right), \qquad \dot{f}_\sigma = i H_0 f_\sigma - i g_{-\sigma}\lvert f_{-\sigma}\rvert^2 f_\sigma.
```
On any fixed horizon $`T`$ with smooth data (four oscillator derivatives), the splitting error between the discrete map and the continuous limit is $`O_T(\Delta)`$. For the continuous limit, $`\|f_\sigma\| = 1`$ and the envelope integral $`E = \bar{e} - \Gamma W`$ ($`\bar{e} = \sum w_i e_i, e_i = \langle f_i, H_0 f_i\rangle, W = \int\rho_+\rho_-\,dy/N_P, \rho_i = \lvert f_i\rvert^2`$) are conserved exactly.
3. *All-time width, contraction, and coherence bounds in the frequent-contact limit:* From $`0 \le \|f' + a(2F - 1)f\|^2`$ ($`F(y) = \int_{-\infty}^y \lvert f\rvert^2\,dy/N_P`$) follows $`\int\lvert f\rvert^4\,dy/N_P \le N_P\|f'\|/\sqrt{3}`$ and hence $`W \le D\sqrt{\bar{e}}`$ with $`D = \sqrt{\pi/3}(4 w_+ w_-)^{-1/4}`$, giving all-time bounds independent of encounter count:
```math
\bar{e} \le B = \left(\frac{\Gamma D + \sqrt{(\Gamma D)^2 + 4E}}{2}\right)^2, \qquad W \le W_* = D\sqrt{B}, \qquad 1 \le e_i \le B_i = 1 + \frac{B - 1}{w_i},
```
```math
L_i = \frac{B_i - \sqrt{B_i^2 - 1}}{4} \le \sigma_i^2 \le V_i \le U_i = \frac{B_i + \sqrt{B_i^2 - 1}}{4}, \qquad \left\lvert\int \frac{f_+ f_-}{N_P}\,dy\right\rvert \ge 1 - \frac{B - 1}{2\min_i w_i}.
```
The weighted second moment $`V = \sum w_i V_i`$ obeys $`\ddot{V} + 16V = 4E + 2\Gamma W`$, implying the exact quarter-period contraction identity
```math
V(t) + V(t + \pi/4) = \frac{E}{2} + \frac{\Gamma}{2}\int_0^{\pi/4}\sin(4u)\,W(t+u)\,du \le S = \frac{E}{2} + \frac{\Gamma W_*}{4}, \qquad V(\pi/4) - V_{\mathrm{free}} \le \frac{\Gamma}{4}(W_* - 2 W_0),
```
and individual moment ceilings $`V_i(t + \pi/4) \le [S - V(t) - w_{-i} L_{-i}]/w_i`$. On Gaussian expanding data $`f_i = s^{-1/2} P((y - X_i)/s) e^{-i\lambda(y - X_i)^2}`$ ($`X_+ = w_- b, X_- = -w_+ b`$), the initial relative separation acceleration is $`\ddot{b}(0) + 4b = -2(g_+ + g_-) b W_0/s^2`$, strictly restoring for both signs of $`b`$. At small coupling $`\eta K_\sigma`$ on the ground profile $`P`$, the coefficient of $`\eta`$ in the `M`-contact sum over $`\pi`$ projects onto oscillator level $`r`$ as $`-i K_{-\sigma}\langle P_r, P^3\rangle M^{-1}\sum_{j=0}^{M-1} e^{-2\pi i r j/M}`$ with $`\langle P_{2l}, P^3\rangle = ((-1)^l/\sqrt{2})\sqrt{(2l)!}/(4^l l!)`$, cancelling all radial levels not divisible by $`M`$.

**Theorem 2.2 (Mid-Contact Relative Orientation Rule and Two-Turn Preparation; `PROBE.md`, `ALL.md`).**
At the encounter of positive spot $`j`$ and negative spot $`k`$ ($`\phi_j = 2\pi j/M`$, $`2\tau \equiv \phi_k - \phi_j \pmod{2\pi}`$) in the normal frame with $`h_* = -2`$, free frame transport rotates initial angles $`\alpha_j^+, \alpha_k^-`$ to $`\alpha_j^+ + 2\tau`$ and $`\alpha_k^- - 2\tau`$, so the actual relative orientation angle at contact is

```math
\delta_{jk} = \alpha_k^- - \alpha_j^+ - 4\tau \equiv (\alpha_k^- - 2\phi_k) - (\alpha_j^+ - 2\phi_j) \pmod{2\pi}.
```

Consequently:
1. If all spots within each direction share one common orientation ($`\alpha_j^+ = \alpha_+, \alpha_k^- = \alpha_-`$), contact index $`i`$ rotates the interference angle to $`\delta - 4\pi i/M`$, forcing deep mid-interval dips (down to the incoherent floor $`1/\sqrt{2}`$ whenever $`i \equiv 2 \pmod 4`$ at $`M = 16, \delta = 0`$) even under perfect radial overlap.
2. Uniform relative orientation $`\delta_{jk} \equiv \delta`$ across all $`M \times M`$ pairings holds if and only if $`\alpha_j^+ = 2\phi_j + \alpha_+`$ and $`\alpha_k^- = 2\phi_k + \alpha_-`$ ($`\alpha_- - \alpha_+ = \delta`$), i.e., two orientation turns per revolution in this frame. Because the envelope PDE is scalar in internal orientation, assigning these angles once in the initial data leaves every radial profile, width, and impulse unchanged while setting the relative swing height $`\mathcal{A}^2 = \tfrac{1}{2}(1 + 2\sqrt{w_+ w_-}\lvert\cos\delta\rvert\,\lvert C\rvert)`$ across every contact. Initial angle errors $`\delta = \pm 0.3`$ rad remain uncorrected along rays; full-field transfer remains conditional on the Package `508` gradient bound.

### 2.2 Tier II — Preregistered Controls, Post-Detection Preparation Stage, and Tables 1–6

**Transparent preregistration disclosure (`ALL.md`, `EXTRA.md`, `TEST.md`):** Initial registration (`ef88f8916`), derivation (`2d8b4bf7d`), and numerical plan (`b857297d0`) preceded all runs. Deep mid-interval swing dips discovered during the first $`M = 16`$ finite-width test motivated the explicit post-detection derivation (`ALL.md`) and preregistered follow-up control (`EXTRA.md`, commit `96b0808f0`), comparing `turn = 0` vs. `turn = 2` on the exact same scalar envelopes across all `256` initial pairings (`384` encounters); `WHY.md` is an analytical follow-up.

Primary JSON certificate (`packet_510/raw/data.json`, `3,596` rows, `12` mutations rejected) satisfies all eight strict outward-rounded ceilings: `narrow_grid` $`\le 4.957 \times 10^{-13}`$, `limit_step` $`\le 6.778 \times 10^{-6}`$, `limit_drift` $`\le 2.174 \times 10^{-6}`$, `finite_refine` $`\le 3.503 \times 10^{-5}`$, `finite_pair` $`\le 1.414 \times 10^{-8}`$, `finite_norm` $`\le 8.798 \times 10^{-13}`$, `finite_tail` $`\le 2.035 \times 10^{-9}`$, and `angle_err` $`\le 5.737 \times 10^{-14}`$. In the resolved finite-width run (`M = 16, beta = 0.04, 24 rays x 64 modes`), `378` of `384` contacts have restoring `kick * d <= 0` while `6` contacts (`0`-based indices `114, 153, 192, 223, 372, 380`, identical across all three finite grids) show small positive `kick * d` up to `2.26949091398e-07`, and `d` oscillates without damping to `-0.0938891424927` at `24` half-turns.

**Table 1 (Package 510 — Analytic Frequent-Contact Integral Bounds and Quarter-Period Contraction Margins (`bound`)).**

Closed-form bounds for the expanding launch (`s = 1.24, lambda = 0.05, b = 0.1`, initial $`V = 0.386622222222`$) and reference ground launch (`s = 1, lambda = 0, b = 0.1`): `q_+` and `q_-` are the quarter-period variance ceilings (`0.209976995631` and `0.189403002456`, RMS widths `< 0.459`), `add = -0.000134779137433 < 0` proves strict interaction-enhanced contraction beyond `free = 0.163552050989` (frequent-limit numerical $`V(\pi/4) = 0.160495615642`$), and `C = 0.827743516976` gives an all-time swing floor `0.934223872036` at $`\delta = \pm 0.3`$ (`0.969987262398` for the reference launch).

| `profile` | `W` | `V` | `E` | `B` | `Wmax` | `S` | `C` | `add` | `free` | `acc` | `q_+` | `q_-` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `expanding` | `0.56655075307` | `0.386622222222` | `1.08532032094` | `1.11483765535` | `1.11277729103` | `0.550039494073` | `0.827743516976` | `-0.000134779137433` | `0.163552050989` | `-0.00879643790942` | `0.209976995631` | `0.189403002456` |
| `reference` | `0.700070951157` | `0.252222222222` | `0.985874485713` | `1.01402561253` | `1.0612724783` | `0.49997502456` | `0.978961581209` | `-0.0022471976623` | `0.25` | `-0.0167129628587` | `0.335840425359` | `0.278010622485` |

**Table 2 (Package 510 — Narrow-Contact Splitting (`M = 2..64`) and Frequent-Contact Limit (`M = 128, 256`) Across 24 Half-Turns (`runs`)).**

Increasing contact multiplicity $`M`$ at fixed directional budgets $`K_+ = 1/8, K_- = 1/4`$ suppresses radial excitation (`peak` drops from `9.91401917921` at `M = 4` to `1.13732101794` at `M = 16` and `1.12935896369` in the limit); `narrow_grid` $`\le 4.957 \times 10^{-13}`$ between `n = 1024` and `n = 2048`, `limit_step` $`\le 6.778 \times 10^{-6}`$, `limit_drift` $`\le 2.174 \times 10^{-6}`$. Note that `M = 2` hides strong intermediate excitation (`peak = 6.7977135578`) behind periodic density return.

| $`M`$ | `n` | `s` | `b` | `peak` | `minchi` | `bad` | `norm` | `edge` | `drift` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `2` | `1024` | `1.24` | `0.1` | `6.7977135578` | `0.727343218625` | `0` | `4.4408920985e-16` | `1.05635387217e-29` | `2.81850121014` |
| `2` | `2048` | `1.24` | `0.1` | `6.7977135578` | `0.727343218625` | `0` | `6.66133814775e-16` | `9.00077204324e-30` | `2.81850121014` |
| `4` | `1024` | `1.24` | `0.1` | `9.91401917921` | `0.659533841593` | `2` | `1.68753899743e-14` | `4.54773309582e-13` | `7.03124004019` |
| `4` | `2048` | `1.24` | `0.1` | `9.91401917921` | `0.659533841593` | `2` | `1.39888101103e-14` | `2.63483479666e-19` | `7.0312400402` |
| `8` | `1024` | `1.24` | `0.1` | `1.66711673623` | `0.725921234346` | `4` | `4.66293670343e-14` | `4.27418248272e-18` | `0.530354515951` |
| `8` | `2048` | `1.24` | `0.1` | `1.66711673623` | `0.725921234346` | `4` | `2.86437540353e-14` | `3.46054056109e-26` | `0.530354515951` |
| `12` | `1024` | `1.24` | `0.1` | `1.18237268161` | `0.726179810628` | `5` | `6.06181771445e-14` | `3.01949528885e-22` | `0.0607017246452` |
| `12` | `2048` | `1.24` | `0.1` | `1.18237268161` | `0.726179810628` | `5` | `4.28546087505e-14` | `4.74119459737e-29` | `0.0607017246452` |
| `16` | `1024` | `1.24` | `0.1` | `1.13732101794` | `0.72608526678` | `6` | `4.7517545454e-14` | `3.43953325585e-25` | `0.00984385385765` |
| `16` | `2048` | `1.24` | `0.1` | `1.13732101794` | `0.72608526678` | `6` | `4.86277684786e-14` | `4.31363386867e-29` | `0.00984385385764` |
| `32` | `1024` | `1.24` | `0.1` | `1.1297332122` | `0.72587503481` | `11` | `8.72635297355e-14` | `9.54655172853e-29` | `0.00101860830073` |
| `32` | `2048` | `1.24` | `0.1` | `1.1297332122` | `0.72587503481` | `11` | `7.7049477909e-14` | `9.41187749407e-29` | `0.00101860830073` |
| `64` | `1024` | `1.24` | `0.1` | `1.12982230401` | `0.723418623276` | `20` | `2.54019028034e-13` | `3.41502712305e-28` | `0.000502934189689` |
| `64` | `2048` | `1.24` | `0.1` | `1.12982230401` | `0.723418623276` | `20` | `1.96065386149e-13` | `2.13497076165e-28` | `0.000502934189689` |
| `16` | `1024` | `1.24` | `-0.1` | `1.13732101794` | `0.72608526678` | `6` | `4.64073224293e-14` | `3.4400062827e-25` | `0.00984385385765` |
| `16` | `1024` | `1` | `0.1` | `1.01004379955` | `1.37210049029` | `0` | `4.68514116392e-14` | `4.2690747864e-29` | `0.000837889555052` |
| `128` | `1024` | `1.24` | `0.1` | `1.12935389888` | `0.725625744048` | `3` | `5.04263297785e-13` | `3.8081434738e-28` | `8.695232107e-06` |
| `256` | `1024` | `1.24` | `0.1` | `1.12935896369` | `0.725625807851` | `3` | `8.0024875615e-13` | `4.90023519599e-28` | `2.173148691e-06` |

**Table 3 (Package 510 — Finite-Width Envelope Controls at `M = 16, beta = 0.04` (`finite`)).**

Four finite-width runs (`16x32`, `24x48`, `24x64` at `b = 0.1`, plus sign-reversed control `24x48` at `b = -0.1`): `finite_refine` $`\le 3.503 \times 10^{-5}`$ between `24x48` and `24x64`, `finite_pair` $`\le 1.414 \times 10^{-8}`$, `finite_norm` $`\le 8.798 \times 10^{-13}`$, `finite_tail` $`\le 2.035 \times 10^{-9}`$.

| $`M`$ | $`\beta`$ | `rays` | `m` | `b` | `norm` | `peak` | `tail` | `pair` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `16` | `0.04` | `16` | `32` | `0.1` | `1.14619425062e-12` | `1.13629998003` | `4.71570866787e-07` | `7.81592629627e-07` |
| `16` | `0.04` | `24` | `48` | `0.1` | `1.090905144e-12` | `1.13673384797` | `2.20354055681e-08` | `9.82308818731e-08` |
| `16` | `0.04` | `24` | `64` | `0.1` | `8.79740724713e-13` | `1.13675954026` | `2.03480912369e-09` | `1.41352022032e-08` |
| `16` | `0.04` | `24` | `48` | `-0.1` | `1.09734443754e-12` | `1.13673384797` | `2.20354055681e-08` | `9.82308818916e-08` |

**Table 4 (Package 510 — Directional Orientation Preparation Across All 384 Contacts (`angles`)).**

Comparing common per-direction angles (`turn = 0`) against the doubled-angle preparation (`turn = 2`) on the identical scalar envelopes of `finite[2]`: at $`\delta = \pm 0.3`$, minimum peak `lo` rises from `0.795234210507` to `0.963330141415` (`hi = 0.974595001247`), and at $`\delta = 0`$ from `0.707106781187` to `0.973660556236` (`hi = 0.98532529786`), with transport check `angle_err` $`\le 5.737 \times 10^{-14}`$.

| `turn` | $`\delta`$ | `lo` | `hi` | `error` |
|---:|---:|---:|---:|---:|
| `0` | `-0.3` | `0.795234210507` | `0.974595001247` | `1.43133756942e-14` |
| `0` | `0` | `0.707106781187` | `0.98532529786` | `2.62543902422e-16` |
| `0` | `0.3` | `0.795234210507` | `0.974595001247` | `1.43056232522e-14` |
| `2` | `-0.3` | `0.963330141415` | `0.974595001247` | `5.73622541296e-14` |
| `2` | `0` | `0.973660556236` | `0.98532529786` | `5.39569532171e-14` |
| `2` | `0.3` | `0.963330141415` | `0.974595001247` | `5.16730106577e-14` |

**Table 5 (Package 510 — Half-Turn Diagnostic Trace in the Resolved Finite-Width Run (`24 rays x 64 modes, b = 0.1`)).**

All `25` integer half-turn slices $`t/\pi = 0 \dots 24`$ from `finite[2].rows`: RMS widths compress to `0.399020052915` and `0.401666860563` at $`t/\pi = 0.25`$ (off-integer quarter slice) and remain `0.574123631729` and `0.629801683339` (`Vp = 0.329617944509`, `Vm = 0.396650160336`) at $`t/\pi = 24`$, while `d` oscillates from `0.1` to `-0.0938891424927` and radial overlap `C` stays above `0.983981496379` on these integer half-turn slices (`min C = 0.950383076551` across all `384` intermediate contacts in `finite[2].hits`).

| $`t/\pi`$ | `d` | `p` | `kick` | `Vp` | `Vm` | `V` | `e` | `C` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0` | `0.1` | `-1.90819582357e-17` | `-0.001727102275` | `0.3844` | `0.3844` | `0.386622222222` | `1.10034854642` | `0.99540893021` |
| `1` | `0.0984514432068` | `-0.0189734481714` | `-0.00169590906631` | `0.384986301505` | `0.38491418408` | `0.387092153593` | `1.10033338204` | `0.995961734714` |
| `2` | `0.095377981207` | `-0.0375602259743` | `-0.00163715640726` | `0.385243342388` | `0.385555320039` | `0.387472873999` | `1.10036650094` | `0.99649851329` |
| `3` | `0.0908281232814` | `-0.0554297323548` | `-0.00155181347033` | `0.385160933386` | `0.386316872436` | `0.387764836748` | `1.10044731892` | `0.997005096866` |
| `4` | `0.0848743881032` | `-0.0722645065095` | `-0.00144125190176` | `0.384729033864` | `0.387187979783` | `0.387969144867` | `1.1005747852` | `0.997462784777` |
| `5` | `0.0776121001817` | `-0.0877658163012` | `-0.00130722749987` | `0.383938862788` | `0.388153879221` | `0.388087459987` | `1.10074739037` | `0.997849612707` |
| `6` | `0.0691578060421` | `-0.101658897618` | `-0.00115185702953` | `0.382784206707` | `0.389196454793` | `0.388121883684` | `1.10096317934` | `0.998141929935` |
| `7` | `0.0596473389616` | `-0.113697752368` | `-0.000977590076548` | `0.381262826844` | `0.390294879578` | `0.388074818677` | `1.10121976864` | `0.998316171265` |
| `8` | `0.0492335669617` | `-0.123669422383` | `-0.000787175897185` | `0.379377856669` | `0.391426317986` | `0.387948818462` | `1.10151436783` | `0.998350695301` |
| `9` | `0.0380838637933` | `-0.131397667444` | `-0.000583625323542` | `0.377139078126` | `0.392566652623` | `0.387746434608` | `1.10184380439` | `0.998227556516` |
| `10` | `0.0263773467988` | `-0.136745987469` | `-0.000370167936932` | `0.374563969162` | `0.39369120051` | `0.387470071044` | `1.10220455221` | `0.997934083577` |
| `11` | `0.0143019287934` | `-0.139619941425` | `-0.000150204901816` | `0.371678427215` | `0.39477538592` | `0.387121854166` | `1.10259276375` | `0.997464149644` |
| `12` | `0.00205123349245` | `-0.139968728298` | `7.27419563862e-05` | `0.368517091886` | `0.395795341473` | `0.386703526624` | `1.10300430644` | `0.996819040581` |
| `13` | `-0.0101785744192` | `-0.137786008328` | `0.000295084066657` | `0.365123214054` | `0.396728415129` | `0.386216371077` | `1.10343480415` | `0.996007852665` |
| `14` | `-0.0221919926806` | `-0.133109955454` | `0.000513222107902` | `0.361548046537` | `0.397553567794` | `0.385661168384` | `1.10387968483` | `0.995047380951` |
| `15` | `-0.0337973663369` | `-0.126022544377` | `0.000723603065672` | `0.357849761302` | `0.398251654053` | `0.385038192463` | `1.10433423524` | `0.993961491375` |
| `16` | `-0.0448100027312` | `-0.116648087777` | `0.000922777277113` | `0.354091928281` | `0.398805586384` | `0.384347241759` | `1.10479366386` | `0.992780002534` |
| `17` | `-0.0550551664812` | `-0.105151050915` | `0.00110745439028` | `0.350341619063` | `0.399200390731` | `0.383587704921` | `1.10525317251` | `0.991537135319` |
| `18` | `-0.0643709062145` | `-0.0917331820456` | `0.0012745572102` | `0.346667223398` | `0.399423167881` | `0.382758656068` | `1.10570803669` | `0.990269618487` |
| `19` | `-0.0726106674` | `-0.0766300077747` | `0.00142127248648` | `0.343136085944` | `0.399462980422` | `0.381858973156` | `1.10615369399` | `0.98901456411` |
| `20` | `-0.0796456488378` | `-0.0601067525196` | `0.00154509780191` | `0.339812083723` | `0.399310688735` | `0.380887471371` | `1.10658583913` | `0.987807246607` |
| `21` | `-0.0853668642939` | `-0.0424537505805` | `0.00164388383238` | `0.336753270533` | `0.398958761333` | `0.379843042515` | `1.10700052298` | `0.986678930896` |
| `22` | `-0.0896868753653` | `-0.0239814277794` | `0.00171587135391` | `0.334009712631` | `0.398401084781` | `0.378724790867` | `1.10739425257` | `0.985654897336` |
| `23` | `-0.0925411669387` | `-0.00501493705031` | `0.00175972246197` | `0.331621630446` | `0.397632796531` | `0.377532156187` | `1.1077640877` | `0.984752802637` |
| `24` | `-0.0938891424927` | `0.0141114614434` | `0.0017745455389` | `0.329617944509` | `0.396650160336` | `0.3762650153` | `1.10810772964` | `0.983981496379` |

**Table 6 (Package 510 — First Sixteen Contacts at Error `delta = +0.3` Comparing `turn = 0` (`simple`) vs. `turn = 2` (`prepared`)).**

Direct contact-by-contact audit of `finite[2].hits[:16]` showing the periodic mid-interval dips (`simple = 0.795411798817, 0.795360699608, 0.795409812725, 0.795330968325` at `i = 2, 6, 10, 14`) eliminated by the initial doubled-angle preparation (`prepared >= 0.963588333769`).

| `i` | `d` | `kick` | `C` | `simple` | `prepared` |
|---:|---:|---:|---:|---:|---:|
| `0` | `0.1` | `-0.001727102275` | `0.99540893021` | `0.973797900925` | `0.973797900925` |
| `1` | `0.0920574427108` | `-0.00171985212779` | `0.97994853228` | `0.953200780376` | `0.970216348331` |
| `2` | `0.0697709756572` | `-0.0018257174142` | `0.952410791901` | `0.795411798817` | `0.963803996073` |
| `3` | `0.0365131730012` | `-0.00159153016496` | `0.967507059971` | `0.844270278913` | `0.96732452996` |
| `4` | `-0.00260832851075` | `0.000157312003357` | `0.99838389297` | `0.974485570004` | `0.974485570004` |
| `5` | `-0.0413033594956` | `0.00219061330894` | `0.981052061343` | `0.953442104491` | `0.970472429704` |
| `6` | `-0.0732904216225` | `0.00234056346197` | `0.951827291272` | `0.795360699608` | `0.963667662305` |
| `7` | `-0.0936712215473` | `0.00194959877823` | `0.965827452536` | `0.844051475372` | `0.96693346987` |
| `8` | `-0.0994184039849` | `0.00171499505076` | `0.99568665391` | `0.973862117909` | `0.973862117909` |
| `9` | `-0.0897019907788` | `0.00167930576765` | `0.979343234994` | `0.953068385613` | `0.970075856298` |
| `10` | `-0.0660080194272` | `0.00173568447344` | `0.952388112066` | `0.795409812725` | `0.963798697334` |
| `11` | `-0.0319328015127` | `0.00140178068652` | `0.96834452074` | `0.844379354283` | `0.967519455448` |
| `12` | `0.00727251029848` | `-0.000442463779567` | `0.998580703977` | `0.974531046182` | `0.974531046182` |
| `13` | `0.0452866588795` | `-0.00238450165288` | `0.980122666453` | `0.953238864788` | `0.970256761833` |
| `14` | `0.0759492446221` | `-0.00240828380572` | `0.951487807722` | `0.795330968325` | `0.963588333769` |
| `15` | `0.0945878628159` | `-0.00195950052515` | `0.966474174148` | `0.844135730927` | `0.967084063665` |

---

<a id="p511"></a>
## 3. Package 511: Polarization-Axis Coherence Obstructions, Opposite Circular Bypass, and Full-Determinant Second-Harmonic Curvature

### 3.1 Tier I — Envelope Harmonic & Axis Obstructions, Circular Bypass, Symmetry Prohibition, and Local Second-Harmonic Source (`ORDER.md`, `FIELD.md`, `AXES.md`)

**Theorem 3.1 (Envelope Coherence Obstructions and Opposite Circular Polarization Bypass; `ORDER.md`, `AXES.md`).**
Consider the Package `510` `M`-spot split-train geometry ($`\phi_j = 2\pi j/M`$, $`\tau_i = \pi i/M`$, weights $`w_+ = 1/3, w_- = 2/3, \kappa = 2\sqrt{w_+ w_-} = 2\sqrt{2}/3`$) governed by the coupled envelope PDE of Package `508`.
1. *Identical-scalar harmonic lower bound:* Writing normalized complex spot polarizations $`a_j^\sigma \in \mathbb{C}^2`$ ($`\|a_j^\sigma\| = 1`$) in frame-compensated form $`b_j^\sigma = R_{-2\phi_j} a_j^\sigma`$ with discrete Fourier weights $`\widehat{b}_p^\sigma = M^{-1}\sum_j b_j^\sigma e^{-i p \phi_j}`$, $`P_p^\sigma = \|\widehat{b}_p^\sigma\|^2`$ ($`\sum_p P_p^\sigma = 1`$), the encounter factor $`Z_i = M^{-1}\sum_j (b_j^+)^\top b_{j+i}^-`$ and common-clock swing height $`A_i^2 = (1 + \kappa\lvert C_i\rvert\,\lvert Z_i\rvert)/2`$ obey, over any $`M`$ consecutive encounters regardless of radial restructuring,
```math
\frac{1}{M}\sum_{i=0}^{M-1}\lvert Z_i\rvert^2 = \sum_p \lvert(\widehat{b}_{-p}^+)^\top \widehat{b}_p^-\rvert^2 \le \sum_p P_{-p}^+ P_p^- \le \min_\sigma \max_p P_p^\sigma.
```
Hence maintaining $`A_i \ge A_* > 1/\sqrt{2}`$ across all $`M`$ contacts necessitates initial harmonic concentration $`\max_p P_p^\sigma \ge L_* = ((2 A_*^2 - 1)/\kappa)^2`$ in BOTH directions; when $`L_* > 1/2`$, the dominant harmonics must carry conjugate indices ($`p = 0`$ or, for even $`M`$, $`p = M/2`$ for real axes). For independent uniform real angles, $`\mathbb{E}\lvert Z_i\rvert^2 = 1/(2M)`$, giving the Markov upper bound $`1/(2 M L_*)`$.
2. *Unequal evolving profiles and arbitrary spot weights:* Allowing arbitrary per-spot work shares $`p_j, q_k \ge 0`$ ($`\sum p_j = \sum q_k = 1`$) and distinct evolving scalar profiles (with arbitrary local phases) while retaining one real polarization axis per spot ($`x_j = \alpha_j^+ - 2\phi_j, y_k = \alpha_k^- - 2\phi_k`$), the reduced height $`B_i = (2 A_i^2 - 1)/\kappa`$ satisfies, over any $`M`$ consecutive encounters,
```math
\frac{1}{M}\sum_{i=0}^{M-1} B_i^2 \le \sum_{j,k} p_j q_k \cos^2(y_k - x_j) = \frac{1 + \Re(\bar{S}_+ S_-)}{2}, \qquad S_+ = \sum_j p_j e^{2 i x_j}, \quad S_- = \sum_k q_k e^{2 i y_k}.
```
Maintaining $`A_i \ge A_*>1/\sqrt{2}`$ throughout a block of $`M`$ contacts requires $`\Re(\bar{S}_+ S_-) \ge 2 L_* - 1`$ already at launch. Whenever either axis moment $`S_\pm = 0`$, every block of $`M`$ encounters contains a peak capped by $`\sqrt{(1 + \kappa/\sqrt{2})/2} = \sqrt{5/6} \approx 0.912870929175`$.
3. *Opposite circular polarization bypass:* Assigning spatially uniform elliptical polarizations $`a^\pm = (1, \pm i\rho)/\sqrt{1 + \rho^2}`$ across all spots yields $`Z_i = \cos(4\tau_i) - i[2\rho/(1 + \rho^2)]\sin(4\tau_i)`$. At $`\rho = 1`$ (opposite circular helicities), $`\lvert Z_i\rvert \equiv 1`$ identically — reproducing the exact `turn = 2` peak heights without any doubled-angle spatial pattern (frame rotation converts into a pure peak-time shift $`-\arg Z_i / 2 \pmod\pi`$), whereas identical circular helicities (`same_circle`) annihilate interference ($`Z_i \equiv 0`$, $`A_i \equiv 1/\sqrt{2}`$).

**Theorem 3.2 (Full-Equation Equivariant Symmetry Prohibition and Local Second-Harmonic Metric Source; `FIELD.md`).**
1. *Exact and approximate symmetry obstruction:* Simultaneous spatial rotation by $`2\pi/M`$ and target-sphere rotation by $`2\pi m/M`$ is an exact symmetry of $`\mathcal{L}_0`$. For any smooth solution whose initial data are invariant under a step of $`g`$ spots ($`g \mid M`$) with $`(M/g)`$ not dividing `4` (including $`g = 1, 2`$ at $`M = 16`$), the doubled-angle order parameter
```math
\mathcal{D} = \frac{\left\lvert\sum_j e^{-4 i \phi_j}\int \zeta_j^2\right\rvert}{\sum_j\int \lvert\zeta_j\rvert^2}
```
with $`\zeta_j=B_1+iB_2`$ for a covariant two-component readout in the rotated frame and matched windows, vanishes wherever its denominator is positive ($`\mathcal{D} = 0`$) on the entire smooth existence horizon at arbitrary nonlinearity. Without exact symmetry, if $`r \le 1/2`$ denotes the squared-norm fraction of $`\zeta`$ outside `g`-invariant modes at the measurement time, Cauchy–Schwarz yields $`\mathcal{D} \le 2\sqrt{r(1-r)}`$, requiring $`r \ge (1 - \sqrt{1 - d^2})/2`$ to achieve $`\mathcal{D} \ge d`$.
2. *Local second-harmonic excitation without global selection:* Breaking shift symmetry on the static column via initial normal-graph data $`Y = 0, Y_t = v_j(s) = a e^{i\theta_j} + \lambda e^{i\beta_j}\sin(Ks)`$ ($`s = R(\phi - \phi_j), a, \lambda > 0, a + \lambda < 1`$, compactly cut off around each spot) produces, as $`K \to \infty`$ at spot centers $`s = 0`$, the exact mixed-metric second time derivative:
```math
V_{tt}(0) = (1 - \lvert v\rvert^2) v_{ss} + 2(v\cdot v_s) v_s + O(K + 1), \qquad \frac{V_{tt}}{a K^2} = \lambda^2\left(e^{i\theta_j} + e^{i(2\beta_j - \theta_j)}\right) + O(K^{-1}), \qquad \frac{\partial_t^2\arg V}{K^2} = \lambda^2\sin(2\beta_j - 2\theta_j) + O(K^{-1}).
```
With uniform $`\theta_j = 0`$ and first-harmonic gradient $`\beta_j = \pm\phi_j`$, the full determinant generates harmonic $`\pm 2`$ at rate $`\lambda^2`$. However, perturbing around the target doubled pattern $`\theta_j = 2\phi_j + \theta_0`$ with $`\beta_j = \phi_j`$ yields angular acceleration proportional to $`-\sin(2\phi_j + 2\theta_0)`$ whose error derivative $`-2\lambda^2\cos(2\phi_j + 2\theta_0)`$ takes BOTH restoring and destabilizing signs across sectors, proving that local second-harmonic creation does not constitute automatic directional selection.

### 3.2 Tier II — Self-Correction Note, Numerical Verification, and Tables 7–8

**Transparent audit self-correction (`TEST.md`):** The initial draft of the `AXES` check erroneously tested equality for unaligned spots (ignoring strict loss when summing distinct cosines); it was corrected to the proved inequality prior to acceptance while retaining exact height verification.

Primary JSON certificate (`packet_511/raw/data.json`, `4,608` encounter peaks across `12` preparations + `24` determinant jets, `5` mutations rejected) satisfies all four outward-rounded ceilings: `carrier_err` $`\le 1.280 \times 10^{-15}`$ (exact compensated `math.fsum` pure-stdlib summation, matching vectorized primary `audit.py`'s `1.343e-15` at machine roundoff), `jet_err_004` $`\le 4.634 \times 10^{-6}`$, `jet_err_002` $`\le 1.159 \times 10^{-6}`$, and `jet_err_001` $`\le 2.895 \times 10^{-7}`$ (clean `4.00x` quadratic convergence per step halving). Note that the `12` polarization runs reuse the exact `384` scalar overlaps `C` from Package `510` `finite[2].hits`, matching all `6` Package `510` `angles` rows identically.

**Table 7 (Package 511 — Complete 384-Encounter Swing Heights and Harmonic-Weight Bounds Across All Twelve Polarization Preparations (`runs`)).**

For $`A_* = 0.95`$, the required single-harmonic concentration is $`L_* = 0.729028125`$ (`axes` $`\ge 0.45805625`$, independent uniform angles at $`M=16`$, upper bound approximately `0.0428652872617`). Unaligned random real data (`independent`, seed `511`) collapse to `lo = 0.708256046433, hi = 0.827992729867`; opposite circular polarization (`ellipse1.0`) matches `turn2_0.0` identically (`lo = 0.973660556236, hi = 0.98532529786`), while `same_circle` collapses to `0.707106781187` everywhere.

| `name` | `p` | `q` | `bound` | `mean` | `lo` | `hi` |
|---|---:|---:|---:|---:|---:|---:|
| `independent` | `0.122773493095` | `0.118287562947` | `0.0600828803726` | `0.0286819333491` | `0.708256046433` | `0.827992729867` |
| `turn0_-0.3` | `0.5` | `0.5` | `0.5` | `0.5` | `0.795234210507` | `0.974595001247` |
| `turn0_0.0` | `0.5` | `0.5` | `0.5` | `0.5` | `0.707106781187` | `0.98532529786` |
| `turn0_0.3` | `0.5` | `0.5` | `0.5` | `0.5` | `0.795234210507` | `0.974595001247` |
| `turn2_-0.3` | `1` | `1` | `1` | `0.912667807455` | `0.963330141415` | `0.974595001247` |
| `turn2_0.0` | `1` | `1` | `1` | `1` | `0.973660556236` | `0.98532529786` |
| `turn2_0.3` | `1` | `1` | `1` | `0.912667807455` | `0.963330141415` | `0.974595001247` |
| `ellipse0.0` | `0.5` | `0.5` | `0.5` | `0.5` | `0.707106781187` | `0.98532529786` |
| `ellipse0.5` | `0.9` | `0.9` | `0.82` | `0.82` | `0.926505209384` | `0.98532529786` |
| `ellipse0.8` | `0.987804878049` | `0.987804878049` | `0.975907198096` | `0.975907198096` | `0.968032895414` | `0.98532529786` |
| `ellipse1.0` | `1` | `1` | `1` | `1` | `0.973660556236` | `0.98532529786` |
| `same_circle` | `1` | `1` | `7.58063338658e-32` | `9.66052943112e-97` | `0.707106781187` | `0.707106781187` |

**Table 8 (Package 511 — Full-Determinant Second-Harmonic Local Acceleration Jet Convergence and Opposite-Sector Curvature (`jets`)).**

Finite-difference differentiation of the unmodified flat-graph determinant at $`a = 0.4, \lambda = 0.35`$ ($`\lambda^2 = 0.1225`$) confirms quadratic convergence (`error` drops by `4.00x` per halving of `step`) and strictly opposite angular acceleration signs in sectors `j = 0` and `j = 4` for both `offset = +0.001` and `offset = -0.001` around the doubled-angle rule.

| `step` | `error` | `a0(+0.001)` | `a4(+0.001)` | `a0(-0.001)` | `a4(-0.001)` |
|---:|---:|---:|---:|---:|---:|
| `0.004` | `4.63389732594e-06` | `-0.000244995938579` | `0.000244997308952` | `0.000244995938579` | `-0.000244997308937` |
| `0.002` | `1.15852829838e-06` | `-0.00024499886208` | `0.000244999204761` | `0.00024499886208` | `-0.000244999204761` |
| `0.001` | `2.89465033498e-07` | `-0.000244999593045` | `0.000244999678827` | `0.000244999593045` | `-0.000244999678578` |

---

<a id="p512"></a>
## 4. Package 512: Exact Planar Contact Holonomy, Delayed Opposite-Sign Angle Response, and Whole-Contact Mean-Cosine Bound

### 4.1 Tier I — Characteristic Wave Equations, Second-Difference Holonomy, Linearized Recurrence, and Whole-Contact Bound (`CONTACT.md`, `PAIR.md`, `WHOLE.md`)

**Theorem 4.1 (Planar Characteristic Contact Law, Stress-Area Angle Readout, and Second-Difference Holonomy; `CONTACT.md`, `PAIR.md`).**
Consider 1+1D planar solutions $`N(t, x) \in S^2`$ of $`\mathcal{L}_0 = 1 - \sqrt{D}`$ on a periodic $`x`$ ring (with equal-width separated counterpropagating pulses tracing paths $`A, B`$ between common endpoints $`p, q`$) in null-graph coordinates $`u = t - s, v = t + s`$, $`X = x = (G(v) - F(u))/2`$, $`l = F' = \sqrt{1 - 4a^2}`$, $`r = G' = \sqrt{1 - 4b^2}`$, $`w = X_s = (l + r)/2 > 0`$, $`M(u, v) = N(t, X)`$.
1. *Exact separation of longitudinal and transverse mechanics:* The PDE reduces inside each contact rectangle to $`M_{uv} = -(M_u \cdot M_v)M`$ with exact conservation $`\lvert M_u\rvert = a(u), \lvert M_v\rvert = b(v)`$ and $`X_{uv} = 0`$. All longitudinal stress-energy components ($`1 + T^{tt} = 1/w, T^{tx} = X_t/w, T^{xx} = 1 + (X_t^2 - w^2)/w`$) are determined solely by $`a, b`$ at all times. Inside overlap ($`ab > 0`$), transverse pressure $`T^{yy} = 1 - \sqrt{D}`$ and oriented area density determine the exact relative tangent angle $`\theta = \angle(M_u, M_v)`$:
```math
e^{i\theta} = \frac{w^2 + a^2 + b^2 - w(1 - T^{yy}) + i w\,N\cdot(N_t \times N_x)}{2ab}.
```
2. *Exact second-difference holonomy law:* Assuming one-sided limiting unit tangents and taking angles modulo $`2\pi`$, letting $`\delta_j`$ be the one-sided leading-edge angle of contact $`j`$ (`j >= 0`), $`H_j`$ the parallel-transport angle along $`A_j`$ and back along $`B_j`$, and $`I_j = \iint M\cdot(M_u \times M_v)\,du\,dv = \iint N\cdot(N_t \times N_x)\,dt\,dx`$ the oriented spherical area swept during contact $`j`$, parallel transport of leading tangents along the outgoing paths yields $`\delta_{j+1} - \delta_j = H_j`$, $`H_j - H_{j+1} = I_j`$, and
```math
e^{i(\delta_{j+2} - 2\delta_{j+1} + \delta_j)} = e^{-i I_j}.
```
3. *Equal-budget opposite-sign delayed response and linearized recurrence:* For sufficiently small $`\epsilon>0`$ and mirror-symmetric longitude-1 curves $`B(s) = (\sqrt{1 - z^2}\cos s, \sqrt{1 - z^2}\sin s, z)`$, $`A = \mathcal{R}B`$ ($`\mathcal{R}(x,y,z) = (x,y,-z)`$), $`z = \epsilon h_\pm(s)`$ with $`h_\pm(s) = \sin(8\pi s)/(8\pi)`$ on $`[0, 1/4]`$ and $`\pm 6\sin(8\pi(s - 1/4)/3)`$ on $`[1/4, 1]`$ (smoothly reparametrized with zero derivatives at joints), BOTH preparations share identical pointwise speeds, longitudinal mechanics, internal angular momentum $`Q = 2 e_3\int_0^1 (1 - z^2)\,ds`$, initial holonomy $`H_0 = 0`$, and first two angles $`\delta_1 = \delta_0 = 2\arctan\epsilon`$. The first variation $`Z_{uv} = -Z`$ ($`Z(u,0) = -h(u), Z(0,v) = h(v)`$) gives $`I_0 = \epsilon C[h] + O(\epsilon^3)`$ and $`\delta_2 = (2 - C[h])\epsilon + O(\epsilon^3)`$, where
```math
C[h] = 2\int_0^1 h(s) W(1 - s)\,ds, \qquad W(x) = K'(x) + \int_0^x K(t)\,dt, \qquad K(x) = \int_0^1 J(vx)\,dv, \qquad J(x) = \sum_{m=0}^\infty \frac{(-x)^m}{(m!)^2}.
```
Alternating-series bounds $`1/2 \le W' \le 7/6`$ prove analytically that $`0.53 < C[h_+] < 1.26`$ and $`-1.26 < C[h_-] < -0.53`$, strictly reducing $`\lvert\delta_2\rvert`$ for $`h_+`$ and amplifying it for $`h_-`$ at identical budgets. Furthermore, the exact mirror-class invariant $`\mathcal{D} = \mathrm{length}(B) - Q_3/2 = \tfrac{1}{2}\int_B (\lvert B_l - e_3\times B\rvert^2 + B_3^2)\,dl`$ precludes global convergence to the equatorial state whenever $`\mathcal{D} > 0`$, while the linearized operator $`T h(v) = Z(1, v)`$ is unitary on $`H_0^1(0,1)`$ with $`T - I`$ compact, forcing arbitrary-precision $`H^1`$ recurrence of first variations along a subsequence of contact numbers.

**Theorem 4.2 (Whole-Contact Non-Mirror Mean-Cosine Bound; `WHOLE.md`).**
For any planar periodic counterpropagating pair (without mirror symmetry or small-amplitude restriction) with equal path lengths $`L>0`$ and conserved total internal angular momentum $`Q`$, letting $`c = Q/\lvert Q\rvert`$ (arbitrary unit vector if $`Q = 0`$), $`K = c \times M`$, and arclength parameters $`u, v \in [0, L]`$, the nonnegative densities $`P = 1 - K\cdot M_u, R = 1 - K\cdot M_v`$ satisfy exact conservation $`\partial_v P + \partial_u R = 0`$ with constant input flux $`2L - \lvert Q\rvert = 2\mathcal{D}`$. Weighting by $`2L - u - v`$ yields $`\iint (P + R)\,du\,dv \le 4 L \mathcal{D}`$ and the uniform all-contact bound

```math
1 - \mathcal{C}_j = \frac{1}{2L^2}\iint \lvert M_u - M_v\rvert^2\,du\,dv \le \frac{8\mathcal{D}}{L}, \qquad \mathcal{C}_j = \frac{1}{L^2}\iint \cos\theta\,du\,dv = \frac{1}{L^2}\iint_{\mathrm{contact}}\left(T^{yy} - 1 + w + \frac{a^2 + b^2}{w}\right)dt\,dx,
```

measurable purely from $`T^{yy}`$ without division by $`2ab`$. Thus near-maximal $`\lvert Q\rvert \approx 2L`$ preserves high mean alignment across arbitrarily many contacts even when the leading-edge angle $`\delta_j`$ diverges strongly.

### 4.2 Tier II — Holonomy Bug Self-Correction, 33-Contact Audit, and Tables 9–12

**Transparent bug correction and post-test addition (`TEST.md`, `WHOLE.md`):** Sign verification caught a geometric error in the first holonomy computation (a triangle fan from the north pole appended two spurious closing meridians contributing $`\sim 2`$ rad); replacing it with direct great-circle parallel transport reduced `area_boundary = |H + I|` to $`\le 3.904 \times 10^{-17}`$. The `33`-contact series and Theorem 4.2 (`WHOLE.md`, stage `a0d2f4192`) were added after the initial 3-contact test revealed large subsequent growth of the leading-edge angle.

Primary JSON certificate (`packet_512/raw/data.json`, `156` rows, `7` mutations rejected) satisfies all six outward-rounded ceilings: `contact_res` $`\le 4.536 \times 10^{-8}`$, `area_boundary` $`\le 3.904 \times 10^{-17}`$, `edge_defect` $`\le 8.244 \times 10^{-15}`$, `charge_defect` $`\le 8.471 \times 10^{-11}`$, `series_C_diff` $`\le 2.440 \times 10^{-7}`$, and `series_d_diff` $`\le 2.421 \times 10^{-4}`$.

**Table 9 (Package 512 — Linearized Area-Response Coefficients (`linear`)).**

Exact midpoint quadrature (`65,536` intervals, `13`-term alternating series for $`K`$) independently reproduced in pure Python stdlib: `C[h_-] = -1.04892509482` and `C[h_+] = 1.05012074664`, strictly inside the analytic intervals $`(-1.26, -0.53)`$ and $`(0.53, 1.26)`$.

| `sign` | `C[h]` |
|---:|---:|
| `-1` | `-1.04892509482` |
| `1` | `1.05012074664` |

**Table 10 (Package 512 — Three-Contact Holonomy, Sign Split, and Mesh Refinement (`rows`)).**

All `24` runs across both preparations (`sign = -1, +1`), four amplitudes ($`\epsilon = 0.004, 0.002, 0.001, -0.001`$), and three grids (`n = 128, 256, 512`): identical `d0`, nearly identical `d1`, opposite third-contact ratios (`1.52446411252` vs. `0.474939469935` at $`\epsilon = \pm 0.001, n = 512`$), `4x` quadratic convergence of `I`, and `contact_res` $`\le 4.536 \times 10^{-8}`$.

| `sign` | $`\epsilon`$ | `n` | `d0` | `d1` | `d2` | `ratio` | `slope` | `res` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `-1` | `0.004` | `128` | `0.0079977191441` | `0.00799776315063` | `0.0121935861419` | `1.52463295124` | `-1.0489334077` | `4.53539169363e-08` |
| `-1` | `0.004` | `256` | `0.00799981091139` | `0.00799981502645` | `0.0121966146351` | `1.52461286525` | `-1.04919619366` | `1.07189275338e-08` |
| `-1` | `0.004` | `512` | `0.00799994807888` | `0.00799994887649` | `0.0121969998492` | `1.52463487625` | `-1.0492618843` | `2.63792733143e-09` |
| `-1` | `0.002` | `128` | `0.00399887555812` | `0.00399889755723` | `0.00609627078328` | `1.52449624768` | `-1.04866427841` | `2.26701161957e-08` |
| `-1` | `0.002` | `256` | `0.0039999214546` | `0.0039999235118` | `0.006097785209` | `1.5244762374` | `-1.04892714105` | `5.35788845148e-09` |
| `-1` | `0.002` | `512` | `0.00399999003919` | `0.00399999043781` | `0.0060979778569` | `1.52449826054` | `-1.04899285088` | `1.31870958771e-09` |
| `-1` | `0.001` | `128` | `0.00199943977734` | `0.00199945077638` | `0.00304807011713` | `1.52446207767` | `-1.04859700751` | `1.133419538e-08` |
| `-1` | `0.001` | `256` | `0.00199996272718` | `0.00199996375571` | `0.0030488273523` | `1.52444208628` | `-1.04885988927` | `2.67878928935e-09` |
| `-1` | `0.001` | `512` | `0.00199999701958` | `0.00199999721894` | `0.0030489236815` | `1.52446411252` | `-1.04892560388` | `6.59322121638e-10` |
| `-1` | `-0.001` | `128` | `-0.00199943977734` | `-0.00199945077638` | `-0.00304807011713` | `1.52446207767` | `-1.04859700751` | `1.133419538e-08` |
| `-1` | `-0.001` | `256` | `-0.00199996272718` | `-0.00199996375571` | `-0.0030488273523` | `1.52444208628` | `-1.04885988927` | `2.67878928935e-09` |
| `-1` | `-0.001` | `512` | `-0.00199999701958` | `-0.00199999721894` | `-0.0030489236815` | `1.52446411252` | `-1.04892560388` | `6.59322121638e-10` |
| `1` | `0.004` | `128` | `0.0079977191441` | `0.00799777954401` | `0.00379738122168` | `0.474808023796` | `1.05012537473` | `4.27766673888e-08` |
| `1` | `0.004` | `256` | `0.00799981091139` | `0.00799981912529` | `0.00379827330568` | `0.47479538551` | `1.05039102751` | `1.00765360656e-08` |
| `1` | `0.004` | `512` | `0.00799994807888` | `0.00799994990138` | `0.00379812446337` | `0.474768639237` | `1.05045743441` | `2.47713157972e-09` |
| `1` | `0.002` | `128` | `0.00399887555812` | `0.00399890575157` | `0.00189924504646` | `0.474944773564` | `1.04985614301` | `2.13874746828e-08` |
| `1` | `0.002` | `256` | `0.0039999214546` | `0.0039999255608` | `0.00189969096062` | `0.474932066088` | `1.05012187224` | `5.03809759016e-09` |
| `1` | `0.002` | `512` | `0.00399999003919` | `0.0039999909502` | `0.00189961650332` | `0.474905308441` | `1.05018829826` | `1.23862122815e-09` |
| `1` | `0.001` | `128` | `0.00199943977734` | `0.00199945487323` | `0.000949691816277` | `0.474978955126` | `1.0497888465` | `1.06936509513e-08` |
| `1` | `0.001` | `256` | `0.00199996272718` | `0.0019999647802` | `0.000949914757448` | `0.474966230389` | `1.05005459479` | `2.51901720273e-09` |
| `1` | `0.001` | `512` | `0.00199999701958` | `0.0019999974751` | `0.000949877524351` | `0.474939469935` | `1.05012102558` | `6.19304492237e-10` |
| `1` | `-0.001` | `128` | `-0.00199943977734` | `-0.00199945487323` | `-0.000949691816277` | `0.474978955126` | `1.0497888465` | `1.06936509513e-08` |
| `1` | `-0.001` | `256` | `-0.00199996272718` | `-0.0019999647802` | `-0.000949914757448` | `0.474966230389` | `1.05005459479` | `2.51901720273e-09` |
| `1` | `-0.001` | `512` | `-0.00199999701958` | `-0.0019999974751` | `-0.000949877524351` | `0.474939469935` | `1.05012102558` | `6.19304492237e-10` |

**Table 11 (Package 512 — Thirty-Three-Encounter Trajectory for Amplifying Preparation (`sign = -1, epsilon = 0.001, n = 256`)).**

Selected milestones from `series[1]` ($`L = 1.00046679447`$, conserved deficit `0.000480292294421`, analytic bound $`1 - 8\mathcal{D}/L \approx 0.99615945439`$): the leading angle grows over `100x` from `0.00199996272718` to peak `+0.20248025146` at `j = 26`, yet the whole-contact mean cosine stays strictly above `0.999078153680` (`j = 25`).

| `j` | `d` | `H` | `C` | `deficit` |
|---:|---:|---:|---:|---:|
| `0` | `0.00199996272718` | `-1.55229375496e-18` | `0.999079009639` | `0.000480292294421` |
| `1` | `0.00199996375571` | `0.00104885988927` | `0.999079467004` | `0.0004802922944` |
| `2` | `0.0030488273523` | `0.00219669296685` | `0.99908069717` | `0.000480292294338` |
| `3` | `0.00524552804528` | `0.0034157774696` | `0.999082807492` | `0.00048029229424` |
| `4` | `0.00866132005727` | `0.00467613039037` | `0.999085829556` | `0.000480292294109` |
| `6` | `0.019283751346` | `0.00719379282665` | `0.99909430006` | `0.000480292293782` |
| `8` | `0.0348642499548` | `0.00949299714991` | `0.999104646054` | `0.000480292293427` |
| `12` | `0.078179489968` | `0.0124972257814` | `0.999120735502` | `0.000480292292893` |
| `16` | `0.128990526086` | `0.0122978854261` | `0.999116598544` | `0.000480292292843` |
| `20` | `0.173667978265` | `0.00861513274734` | `0.999094946582` | `0.00048029229319` |
| `24` | `0.199369007355` | `0.00241861061429` | `0.99907877288` | `0.000480292293554` |
| `25` | `0.201790391756` | `0.000686831658092` | `0.99907815368` | `0.000480292293603` |
| `26` | `0.20248025146` | `-0.00105018689841` | `0.999079141309` | `0.000480292293629` |
| `27` | `0.201433347955` | `-0.00275725768196` | `0.99908163356` | `0.000480292293629` |
| `28` | `0.198679627976` | `-0.00439974199946` | `0.999085406972` | `0.000480292293604` |
| `30` | `0.188343365783` | `-0.00735987446579` | `0.999095418728` | `0.000480292293487` |
| `32` | `0.172374298045` | `-0.00969374503985` | `0.999105876038` | `0.000480292293299` |

**Table 12 (Package 512 — Thirty-Three-Encounter Trajectory for Initially Reducing Preparation (`sign = +1, epsilon = 0.001, n = 256`)).**

Selected milestones from `series[3]` ($`L = 1.00046679447`$): after dropping to `0.000949914757448` (`47.5%`) at `j = 2`, the leading angle reverses sign at `j = 3` (`-0.00124866486804`) and reaches `-0.198450539595` at `j = 26`, while mean cosine stays above `0.999078153994` (`j = 25`).

| `j` | `d` | `H` | `C` | `deficit` |
|---:|---:|---:|---:|---:|
| `0` | `0.00199996272718` | `1.55229375496e-18` | `0.999079007423` | `0.000480292294421` |
| `1` | `0.0019999647802` | `-0.00105005459479` | `0.999079466466` | `0.0004802922944` |
| `2` | `0.000949914757448` | `-0.002198585374` | `0.999080698823` | `0.000480292294338` |
| `3` | `-0.00124866486804` | `-0.00341792706056` | `0.999082811077` | `0.00048029229424` |
| `4` | `-0.00466658780455` | `-0.00467815899951` | `0.99908583413` | `0.000480292294109` |
| `6` | `-0.015292590911` | `-0.00719471415977` | `0.999094301954` | `0.000480292293782` |
| `8` | `-0.0308740117733` | `-0.00949212230016` | `0.999104638518` | `0.000480292293426` |
| `12` | `-0.0741798025857` | `-0.0124928019268` | `0.999120702703` | `0.000480292292891` |
| `16` | `-0.124970400984` | `-0.0122926158211` | `0.999116564837` | `0.000480292292841` |
| `20` | `-0.169629886163` | `-0.0086129814035` | `0.999094940001` | `0.000480292293184` |
| `24` | `-0.195330292993` | `-0.00242242744764` | `0.999078777539` | `0.000480292293543` |
| `25` | `-0.19775536793` | `-0.000692275011841` | `0.999078153994` | `0.000480292293591` |
| `26` | `-0.198450539595` | `0.00104316704187` | `0.999079134349` | `0.000480292293615` |
| `27` | `-0.197410519449` | `0.00274876496199` | `0.999081616914` | `0.000480292293613` |
| `28` | `-0.194665150573` | `0.00438993218205` | `0.999085379024` | `0.000480292293587` |
| `30` | `-0.184349321602` | `0.00734808975068` | `0.999095367431` | `0.000480292293467` |
| `32` | `-0.16840407836` | `0.00968113202147` | `0.999105807736` | `0.000480292293278` |

---

<a id="p513"></a>
## 5. Package 513: Degree-Two Double-Saturation Scale Rigidity, Exact Elliptic Inversion, and Off-Boundary / Open-Axis Release

### 5.1 Tier I — Double-Saturation Rigidity, Elliptic Inversion, Equal-Budget Release, and Open-Axis Pulses (`EDGE.md`, `SHAPE.md`, `RELEASE.md`, `OPEN_AXIS.md`)

On open transverse $`\mathbb{R}^2`$ ($`\zeta = x + iy`$, $`N \to e_3`$ at infinity, transverse degree $`d > 0`$) with axial period $`L`$ ($`k = 2\pi/L`$), define per-unit-length energy $`E`$, longitudinal momentum $`P = -\langle\Pi\cdot N_z\rangle > 0`$, internal axial moment $`Q = \langle\Pi\cdot(e_3 \times N)\rangle > 0`$, and spatial axial moment $`J = -\langle\Pi\cdot\partial_\phi N\rangle`$.

**Theorem 5.1 (Double-Saturation Rigidity and Exact Degree-Two Elliptic Inversion; `EDGE.md`, `SHAPE.md`).**
1. *First saturation (energy-momentum edge):* From the exact tangent-plane identity $`2(e - f - p_z) = \mathrm{tr}\,\Lambda - 2 + \lvert\sqrt{\Lambda} X + N\times\sqrt{\Lambda} Y\rvert^2 + \lvert\sqrt{\Lambda}(V + Z)\rvert^2`$ follows $`E \ge 4\pi d + P`$. Equality holds if and only if $`N = m_\xi(\zeta)`$ ($`\xi = t - z`$) is holomorphic in $`\zeta`$ at each $`\xi`$ with $`\Pi = V = -Z`$, $`\sqrt{D} = 1 + f`$, and $`e = f + \lvert V\rvert^2`$. Every smooth rational family with integrable tails solves the full PDE identically.
2. *Second saturation (spectral edge and minimality of $`d = 2`$):* On the first edge, decomposing $`U = N_1 + i N_2`$ in Fourier modes $`U_j e^{i j k \xi}`$ yields
```math
P - kQ = \langle N_{3,\xi}^2\rangle + k^2\int_{\mathbb{R}^2}\sum_{j\in\mathbb{Z}} j(j - 1)\lvert U_j\rvert^2\,dx\,dy \ge 0.
```
Equality $`P = kQ`$ forces $`N_{3,\xi} = 0`$ and $`w = e^{ik\xi} w_0(\zeta)`$ globally by meromorphic uniqueness, with constant weighted area $`I(\xi) = \int_{\mathbb{R}^2}(1 - N_3^2)\,dx\,dy = Q/k = Q^2/P`$. Because a non-vanishing $`1/\zeta`$ term makes $`I`$ logarithmically divergent, **degree $`d = 1`$ is excluded**; $`d = 2`$ is the minimal positive degree permitting double saturation. On the first edge with finite $`\bar I`$ away from the second equality, $`\bar{I} \ge Q^2/P`$ and $`R(\xi) = \sqrt{I(\xi)}`$ obeys $`\max R - \min R \le (L/2)\sqrt{P - Q^2/\bar{I}}`$.
3. *Exact degree-two elliptic inversion:* Up to spatial translations, rotations, and phase, every finite-integral ($`I < \infty`$) degree-2 double-saturation solution takes the form $`w = \lambda e^{i\Omega\xi}/(\zeta^2 - b)`$ ($`\Omega=k, \lambda > 0, b \ge 0, s = b/\lambda, m = s^2/(1 + s^2)`$). With $`A = \int(1 - N_3)\,dx\,dy`$, exact identities $`I = \lambda\partial_\lambda A, J = 2\Omega A, Q = \Omega I`$ yield
```math
\frac{J}{Q} = \frac{2}{2 - \mathsf{E}(m)/\mathsf{K}(m)} \in (1, 2], \qquad \lambda = \frac{Q^2\sqrt{1 + s^2}}{2\pi P(2\mathsf{K}(m) - \mathsf{E}(m))}, \qquad b = s\lambda,
```
uniquely determining the entire geometry and separation $`2\sqrt{b}`$ from $`(P, Q, J)`$. Without fixing $`J`$, sending $`s \to \infty`$ at fixed $`P, Q`$ splits the map into two shrinking degree-1 spikes ($`\ell = \lambda/(2\sqrt{b}) \asymp (\log s)^{-1/2} \to 0`$) while keeping $`I = Q^2/P`$ constant.

**Theorem 5.2 (Off-Edge Equal-Budget Release and Open-Axis Pulse Concentration; `RELEASE.md`, `OPEN_AXIS.md`).**
1. *Periodic off-edge non-uniqueness:* Varying $`w = e^{i\psi(\xi)}/[(\zeta/r(\xi))^2 - s]`$ on the first edge gives $`P = G\overline{r'^2} + I_0\overline{r^2\psi'^2}, Q = I_0\overline{r^2\psi'}, J = 2 A_0\overline{r^2\psi'}`$. Here $`I_0,A_0`$ are the unit-scale values and $`G=\int\lvert xN_x+yN_y\rvert^2\,dx\,dy`$ at unit scale. Set $`Q>0,\ \psi=k\xi,\ r_*=\sqrt{Q/(kI_0)}`$ for the following harmonics. For any $`P = kQ(1 + \delta)`$ ($`\delta > 0`$) and any integer $`j \ge 1`$ satisfying $`G j^2 > 3\delta I_0`$ (ensuring $`0 < a_j^2 < 1`$ and strictly positive $`r_j(\xi)`$), harmonics $`r_j(\xi) = r_*(1 + a_j\cos(j k\xi))/\sqrt{1 + a_j^2/2}`$ ($`a_j^2 = 2\delta I_0/(G j^2 - \delta I_0)`$) share identical $`E, P, Q, J, \bar{I}`$ and winding `+1` with distinct radius ranges. In shape-space coordinate $`a = r e^{i\gamma\psi}`$ ($`\gamma = \sqrt{I_0/G}`$), zero-winding ellipses $`a = C + D_0(\cos k\xi + i\eta\sin k\xi)`$ ($`C > D_0 > 0, (\eta + \eta^{-1})/2 = n\gamma, n > 1/\gamma`$) preserve identical $`E, P, Q, J`$ ($`P = n k Q`$) while sweeping the slice half-work radius $`\propto C - D_0`$ across $`(0, \infty)`$. Adding a static tail $`w = (c\zeta + e^{ik\xi})/\zeta^2`$ makes $`I = \infty`$ while $`P - kQ \to 0`$ as $`c \downarrow 0`$.
2. *Open-axis pulses and core concentration:* Removing axial periodicity $`L`$, any smooth pulse with $`\mathcal P>0`$ on the first edge supported on length $`T`$ that restores the same static map at both ends obeys the sharp strict inequality $`T > 2\pi\lvert\mathcal{Q}\rvert/\mathcal{P}`$. Choosing the zero-winding circle family $`a = a_0[1 + e^{i\beta}(e^{i\theta} - 1)]`$ ($`\pi/3 < \beta \le 2\pi/3`$, monotone smooth $`\theta : [0, T] \to [0, 2\pi]`$) keeps $`\mathcal{P}, \mathcal{Q}, \mathcal{J}`$ and the entire per-slice longitudinal work profile $`\int_\perp p_z = G a_0^2 \theta'^2`$ strictly invariant while driving the core minimum $`r_{\min} = a_0(2\sin(\beta/2) - 1) \to 0`$ at $`\theta_{\min} = (\pi - \beta)/2`$, accompanied by genuine radial work flux $`\int_0^{2\pi} \rho p_\rho\,d\phi = (r'/r)\rho^2\int_0^{2\pi} f\,d\phi`$.

### 5.2 Tier II — Quadrature Resolution Caveat and Tables 13–15

**Transparent resolution disclosure (`TEST.md`, `OPEN_AXIS.md`):** On `s = 10`, the coarser `n = 192` quadrature exhibits inversion error `1.72e-6` (`ratio` approaches `1` slowly as $`s \to \infty`$), dropping to `8.01e-13` at `n = 384`. In the open-axis pulse test (`OPEN_AXIS.md`, stage `7888688d5`), nodal sampling `grid` at `gap = 0.001` severely overestimates the sharp core neck (`0.00159631602087` at `n = 4096` and `0.000868088195587` at `n = 16384` vs. exact `rmin = 0.000865900367702`), so exact evaluation at $`\theta_{\min} = (\pi - \beta)/2`$ is audited explicitly.

Primary JSON certificate (`packet_513/raw/data.json`, `36` rows, `7` mutations rejected) satisfies all five outward-rounded ceilings: `inv_err_384` $`\le 8.012 \times 10^{-13}`$, `scale_err_384` $`\le 4.774 \times 10^{-14}`$, `shape_err_384` $`\le 5.934 \times 10^{-13}`$, `pulse_flow_err` $`\le 1.638 \times 10^{-11}`$, and `pulse_Q_err` $`\le 2.843 \times 10^{-14}`$.

**Table 13 (Package 513 — Degree-Two Cross-Sectional Integrals and Exact Elliptic Inversion (`shapes`)).**

Comparing 2D complex-plane quadratures (`n = 192, 384`) against exact elliptic integrals $`\mathsf{K}(m), \mathsf{E}(m)`$ across $`s \in \{0, 0.25, 1, 3, 10\}`$ with inversion tested at scaled inputs $`\lambda = 1.7, \Omega = 1.3`$: `B = 8 pi = 25.1327412287`, `ratio = J/I` decreases strictly from `2` to `1.15909455325`, and `inv_err_384` $`\le 8.012 \times 10^{-13}`$.

| `s` | `n` | `B` | `A` | `I` | `G` | `ratio` | `inv` | `scale` | `error` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0` | `192` | `25.1327412287` | `9.86960440109` | `9.86960440109` | `39.4784176044` | `2` | `0` | `1.7` | `2.09610107049e-13` |
| `0` | `384` | `25.1327412287` | `9.86960440109` | `9.86960440109` | `39.4784176044` | `2` | `0` | `1.7` | `5.54223333893e-13` |
| `0.25` | `192` | `25.1327412287` | `9.72058877655` | `10.0086549127` | `40.0882212217` | `1.9424365934` | `0.25` | `1.7` | `2.13162820728e-13` |
| `0.25` | `384` | `25.1327412287` | `9.72058877655` | `10.0086549127` | `40.0882212217` | `1.9424365934` | `0.25` | `1.7` | `5.64881474929e-13` |
| `1` | `192` | `25.1327412287` | `8.23743674985` | `10.4741208451` | `48.0060212371` | `1.57291229912` | `1` | `1.7` | `2.23820961764e-13` |
| `1` | `384` | `25.1327412287` | `8.23743674985` | `10.4741208451` | `48.0060212371` | `1.57291229912` | `1` | `1.7` | `5.9330318436e-13` |
| `3` | `192` | `25.1327412287` | `5.12245673148` | `8.04981704379` | `87.803856767` | `1.27268898252` | `3` | `1.7` | `1.88293824976e-13` |
| `3` | `384` | `25.1327412287` | `5.12245673148` | `8.04981704379` | `87.803856767` | `1.27268898252` | `3` | `1.7` | `4.90274487674e-13` |
| `10` | `192` | `25.1327399281` | `2.31358977104` | `3.99206394845` | `256.586699825` | `1.15909454403` | `10.0000017192` | `1.70000021082` | `2.89115344998e-08` |
| `10` | `384` | `25.1327412287` | `2.31358977268` | `3.99206391954` | `256.586712834` | `1.15909455325` | `10` | `1.7` | `2.6556534749e-13` |

**Table 14 (Package 513 — Fixed-Period Equal-Budget Release Families Across `n = 16384, 32768` (`runs`)).**

At $`s = 1, k = 1.3`$ ($`J/Q = 1.57291229912`$), `rotation` (`wind = 3`) and all five zero-winding ellipses (`shift1.01` to `shift101.0`) share identical $`P = 270.914044036, Q = 69.4651394965, J = 109.262572274`$ while varying minimum radius `lo` across four orders of magnitude (`0.01` to `100`); `near1, near2, near5` (`P = 1.01 kQ = 91.2077281589`, `wind = 1`, identical `meanI = 53.4347226896`) exhibit distinct radius oscillations.

| `name` | `n` | `lo` | `hi` | `P` | `Q` | `J` | `meanI` | `wind` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `rotation` | `16384` | `1.30404435188` | `1.30404435188` | `270.914044036` | `69.4651394965` | `109.262572274` | `17.8115742299` | `3` |
| `shift1.01` | `16384` | `0.01` | `2.62995101009` | `270.914044036` | `69.4651394965` | `109.262572274` | `45.6603721576` | `9.39419482375e-16` |
| `shift1.1` | `16384` | `0.1` | `2.67341211206` | `270.914044036` | `69.4651394965` | `109.262572274` | `47.6494077061` | `-8.5401771125e-17` |
| `shift2.0` | `16384` | `1` | `3.24553184589` | `270.914044036` | `69.4651394965` | `109.262572274` | `76.8722048638` | `0` |
| `shift11.0` | `16384` | `10` | `12` | `270.914044036` | `69.4651394965` | `109.262572274` | `1302.34434374` | `-1.06752213906e-17` |
| `shift101.0` | `16384` | `100` | `102` | `270.914044036` | `69.4651394965` | `109.262572274` | `106881.482462` | `-1.33440267383e-18` |
| `near1` | `16384` | `2.10700223447` | `2.40540917292` | `91.2077281589` | `69.4651394965` | `109.262572274` | `53.4347226896` | `1` |
| `near2` | `16384` | `2.18345324824` | `2.33265671746` | `91.2077281589` | `69.4651394965` | `109.262572274` | `53.4347226896` | `1` |
| `near5` | `16384` | `2.22873181584` | `2.28841320353` | `91.2077281589` | `69.4651394965` | `109.262572274` | `53.4347226896` | `1` |
| `rotation` | `32768` | `1.30404435188` | `1.30404435188` | `270.914044036` | `69.4651394965` | `109.262572274` | `17.8115742299` | `3` |
| `shift1.01` | `32768` | `0.01` | `2.62995102844` | `270.914044036` | `69.4651394965` | `109.262572274` | `45.6603721576` | `1.11022302463e-15` |
| `shift1.1` | `32768` | `0.1` | `2.67341211206` | `270.914044036` | `69.4651394965` | `109.262572274` | `47.6494077061` | `-8.5401771125e-17` |
| `shift2.0` | `32768` | `1` | `3.24553184589` | `270.914044036` | `69.4651394965` | `109.262572274` | `76.8722048638` | `-4.27008855625e-17` |
| `shift11.0` | `32768` | `10` | `12` | `270.914044036` | `69.4651394965` | `109.262572274` | `1302.34434374` | `-3.20256641719e-17` |
| `shift101.0` | `32768` | `100` | `102` | `270.914044036` | `69.4651394965` | `109.262572274` | `106881.482462` | `-1.33440267383e-18` |
| `near1` | `32768` | `2.10700223447` | `2.40540917292` | `91.2077281589` | `69.4651394965` | `109.262572274` | `53.4347226896` | `1` |
| `near2` | `32768` | `2.18345324824` | `2.33265671746` | `91.2077281589` | `69.4651394965` | `109.262572274` | `53.4347226896` | `1` |
| `near5` | `32768` | `2.22873181584` | `2.28841320353` | `91.2077281589` | `69.4651394965` | `109.262572274` | `53.4347226896` | `1` |

**Table 15 (Package 513 — Open-Axis Finite-Pulse Core Concentration at Identical Longitudinal Work Histories (`pulses`)).**

Across `gap = 0.8, 0.1, 0.01, 0.001` (`T = 1, s = 1, a_0 = 1`), all eight rows preserve identical total $`\mathcal{P} = 3719.41137621, \mathcal{Q} = 140.89205867, \mathcal{J} = 221.610851931`$ and strict duration bound `transit = 0.238008336104 < 1`, while `rmin` shrinks from `0.595553348281` to `0.000865900367702` (`pulse_flow_err` $`\le 1.638 \times 10^{-11}`$).

| `n` | `gap` | `rmin` | `grid` | `P` | `Q` | `J` | `error` | `transit` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `4096` | `0.8` | `0.595553348281` | `0.595553878429` | `3719.41137621` | `140.89205867` | `221.610851931` | `1.27329258248e-11` | `0.238008336104` |
| `4096` | `0.1` | `0.0853167208919` | `0.0853225026712` | `3719.41137621` | `140.89205867` | `221.610851931` | `1.27329258248e-11` | `0.238008336104` |
| `4096` | `0.01` | `0.00864771797954` | `0.00865101671148` | `3719.41137621` | `140.89205867` | `221.610851931` | `1.63709046319e-11` | `0.238008336104` |
| `4096` | `0.001` | `0.000865900367702` | `0.00159631602087` | `3719.41137621` | `140.89205867` | `221.610851931` | `1.27329258248e-11` | `0.238008336104` |
| `16384` | `0.8` | `0.595553348281` | `0.59555335821` | `3719.41137621` | `140.89205867` | `221.610851931` | `1.09139364213e-11` | `0.238008336104` |
| `16384` | `0.1` | `0.0853167208919` | `0.0853171815065` | `3719.41137621` | `140.89205867` | `221.610851931` | `1.45519152284e-11` | `0.238008336104` |
| `16384` | `0.01` | `0.00864771797954` | `0.00865101671148` | `3719.41137621` | `140.89205867` | `221.610851931` | `1.27329258248e-11` | `0.238008336104` |
| `16384` | `0.001` | `0.000865900367702` | `0.000868088195587` | `3719.41137621` | `140.89205867` | `221.610851931` | `1.45519152284e-11` | `0.238008336104` |

---

<a id="p514"></a>
## 6. Package 514: Free Equivariant Loop Thin-Limit Infimum, Finite-Thickness Reduction, and Opposite-Sign Thickness Accelerations

### 6.1 Tier I — Local Energy-Moment Bounds, Thin Infimum, Linear Thickness Reduction, and Initial Accelerations (`BOUND.md`, `DATA.md`, `TIME.md`, `THICKNESS.md`)

On open $`\mathbb{R}^3`$ (vacuum outside a compact torus $`\mathcal{T}(R, w): (\rho - R)^2 + z^2 < w^2, 0 < w < R`$), consider equivariant data $`N = R_3(m\phi) n(t, \rho, z)`$ ($`\lvert m\rvert = 1`$, meridional degree $`-1`$, $`\lvert H_{\mathrm{Hopf}}\rvert = 1`$, exact conservation $`J = -mQ`$). Set $`A = 8\pi^2, g(r) = \sqrt{1 + m^2/r^2}, q_0 = \lvert Q\rvert > 0`$, degree-weighted radius $`R_f = \int \rho\lvert f\rvert\,d\rho\,dz/\int\lvert f\rvert\,d\rho\,dz`$, degree length $`L_f = 2\pi R_f`$, and charge-weighted radius $`R_q = \int\rho\lvert q\rvert\,dV/\int\lvert q\rvert\,dV`$. Here $`f=N\cdot(N_\rho\times N_z)`$ and $`q=\Pi\cdot(e_3\times N)`$.

**Theorem 6.1 (Equivariant Loop Bounds, Thin-Limit Infimum, and Linear Finite-Thickness Drop; `BOUND.md`, `DATA.md`, `THICKNESS.md`).**
1. *Pointwise and global bounds:* From the canonical Hamiltonian $`h^2 = \det C + \Pi^\top C\Pi`$ follow the exact pointwise bounds $`h^2 \ge 1 + (\lvert f\rvert + g(\rho)\lvert q\rvert)^2`$ and $`e \ge \lvert f\rvert + \lvert m q\rvert/\rho`$, integrating by convexity of $`g`$ and $`1/\rho`$ to
```math
E \ge A R_f + \frac{\lvert J\rvert}{R_q}, \qquad E + 2\pi^2 R w^2 > A R_f + g(R_q) q_0.
```
2. *Three sharp regimes of the thin-limit minimum $`F_*`$:* Define $`F(R) = A R + q_0 g(R)`$ and its unique strictly convex minimum $`F_* = \min_{R>0} F(R)`$ attained at $`A = q_0 m^2/(R_*^3 g(R_*))`$.
   - *Zero-thickness limit:* For any sequence of tubes with $`w/R \to 0`$ at fixed $`q_0 > 0`$, $`\liminf E \ge F_*`$, and approaching $`F_*`$ forces $`R \to R_*`$ with $`\lvert R - R_*\rvert^2 \le C(E - F_* + C' w)`$, while zero-thickness saturation cannot be smooth ($`\sup\lvert f\rvert \ge 4/w^2`$).
   - *Finite relative thickness $`w/R \le \eta`$:* Letting $`\mathcal{I}(\eta)`$ denote the energy infimum over equivariant data supported in some tube $`\mathcal{T}(R, w)`$ with $`w \le \eta R`$ at fixed $`q_0 > 0`$, separating the degree layer inward and charge layer outward yields the exact linear reduction
```math
\mathcal{I}(\eta) = F_* - 2 A R_* \eta + O(\eta^2) \qquad (\eta \downarrow 0),
```
   and families with $`E=F_*-2AR_*\eta+O(\eta^2)`$ must push both layers to opposite edges ($`R_f - (1-\eta)R = O(\eta^2)`$, $`(1+\eta)R - R_q = O(\eta^2)`$). Conversely, keeping $`R_q \le R_f - cw`$ ($`c > 0`$) enforces strict $`E > F_*`$ for small $`w`$. Smooth two-disk preparations with centers $`R_1 = R, R_2 = R + \sigma d`$ ($`\sigma = \pm 1, s = d^2/8, w = 2d`$, quiet gap permitted) give $`E = F(R) + \sigma d q_0 g'(R) + O(d^2)`$, smoothly realizing $`E < F_*`$ (`outer`), $`E = F_*`$ (`edge`, $`R - R_* \sim \sqrt{2 A d / F''(R_*)}`$), and equal-energy pairs (`inner` vs. `matched`) at identical $`E, P = 0, Q, J, \lvert H_{\mathrm{Hopf}}\rvert = 1`$.
   - *No tube localization:* Dropping the single-tube constraint collapses the infimum at identical $`Q, J, H`$ to `0` (shrinking a static degree-1 core to $`O(\epsilon)`$ while dispersing $`Q`$ on a wide ring of radius $`L \to \infty`$ at energy $`O(1/L)`$).

**Theorem 6.2 (Free Radial Acceleration and Opposite Initial Thickness Tendencies; `TIME.md`).**
1. *General saturation acceleration:* On any smooth horizon $`0 \le t \le T`$ with $`W = w + T < R/2`$, finite speed of propagation keeps support inside $`\mathcal{T}(R, W)`$. Take $`R`$ near $`R_*`$, $`P_z=0`$ and the initial axial energy centroid at zero. Use $`\kappa=\lvert m\rvert/\rho`$ and $`V_\perp=E^{-1}\int[(\rho-\bar\rho)^2+z^2]e\,dV`$. For sufficiently large fixed $`C`$ and small $`\epsilon_T`$, setting $`\Delta = E - F_*`$ (conserved) and $`\epsilon_T = \Delta + C(w + T)`$, variational energy-defect bounds give $`L^1`$ stress control $`T_{\phi\phi} = -\lvert f\rvert + (\kappa^2/g)\lvert q\rvert + O_{L^1}(\sqrt{\epsilon_T})`$ and $`\|T_{\rho\rho} + T_{zz}\|_{L^1} = O(\sqrt{\epsilon_T})`$, yielding
```math
E\bar{\rho}'' = \int \frac{T_{\phi\phi}}{\rho}\,dV = -F'(R) + O(\sqrt{\epsilon_T}), \qquad \frac{E}{2} V_\perp'' + E(\bar{\rho}')^2 = \int\!\left(T_{\rho\rho} + T_{zz} + \frac{\rho - \bar{\rho}}{\rho} T_{\phi\phi}\right)dV = O(E\sqrt{\epsilon_T}).
```
2. *Opposite-sign thickness accelerations at equal budgets:* On the separated two-disk data (`DATA.md`, prior to causal contact $`t < (d - 2s)/2`$), initial layer accelerations satisfy $`E_1\bar{\rho}_1'' = -A + O(s)`$ and $`E_2\bar{\rho}_2'' = -q_0 g'(R_2) + O(s)`$, giving at $`t=0`$ as $`d\downarrow0`$ and $`R \to R_*`$
```math
\bar{\rho}_1'' \to -\frac{1}{R_*}, \qquad \bar{\rho}_2'' \to \frac{1}{R_*(1 + R_*^2)}, \qquad \frac{V_\perp''}{d} \to \frac{2\sigma A}{F_*}.
```
Thus at identical $`E, P = 0, Q, J, \lvert H_{\mathrm{Hopf}}\rvert = 1`$ (`inner` vs. `matched`), the mean-square work thickness $`V_\perp`$ can initially contract ($`\sigma = -1`$) or expand ($`\sigma = +1`$) even while bulk acceleration is small and the two sub-layers accelerate oppositely.

### 6.2 Tier II — Pre-Acceptance Equatorial-Annulus Bug Fix, FP64 Conditioning, and Tables 16–20

**Transparent bug correction and FP64 disclosure (`TEST.md`, `REPRO.md`):** Before acceptance, an audit discovered that the first quadrature omitted the static equatorial annulus $`s/8 < r < s/4`$ of disk 2 (where $`\Pi = 0`$ yet $`e = g(\rho) - 1 > 0`$), which mesh refinement alone could not detect. The first dataset was rejected, the annulus was added with an explicit analytic bracket test (`band`, Table 20), shifting `E` by at most `1.61e-6` and `V_perp''/d` by `< 2.05e-7` with zero sign changes. Additionally, because nodal `Dmin` reaches `9.991697504e-25` at `d = 1/64`, direct subtraction $`1 - V^\top C^{-1} V`$ loses accuracy in FP64; exact positivity uses the canonical formula $`D = (\det C/h)^2`$, while direct `4x4` spacetime metric inversion is verified independently on `8` moderate-conditioning samples (`metric_err` $`\le 2.196 \times 10^{-15}`$, Table 19).

Primary JSON certificate (`packet_514/raw/data.json`, `48` quadrature rows + `8` metric samples + `4` band checks, `12` mutations rejected) satisfies all four outward-rounded ceilings: `grid_err` $`\le 2.962 \times 10^{-11}`$, `radius_diff` $`\le 0`$, `metric_err` $`\le 2.196 \times 10^{-15}`$, and `root_res` $`\le 3.585 \times 10^{-16}`$.

**Table 16 (Package 514 — Equivariant Loop Integrals, Degree Length, Thickness, and Energy Gap at Finest Grid (`n = 256`)).**

Test calibration $`R_* = 1, A = 8\pi^2 = 78.9568352087, Q = A\sqrt{2} = 111.661827194, F_* = 3A = 236.870505626`$: `edge` hits $`E = F_*`$ across an eightfold change in `d` (`root_res` $`\le 3.585 \times 10^{-16}`$), while `inner` and `matched` at `d = 0.015625` share identical $`E = 238.129838858, Q, J, H`$ at distinct degree lengths `6.28318530718` vs. `7.27542960846`.

| `case` | `d` | `R` | `L` | `E` | `Q` | `J` | `V` | `gap` | `Dmin` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `inner` | `0.125` | `1` | `6.28318530718` | `248.591844051` | `111.661827194` | `-111.661827194` | `0.00338685248605` | `1.18761988309` | `1.50315903075e-17` |
| `outer` | `0.125` | `1` | `6.28318530718` | `228.434411992` | `111.661827194` | `-111.661827194` | `0.00353429141618` | `-0.854754992294` | `1.92884774149e-17` |
| `edge` | `0.125` | `1.25027683669` | `7.8557210502` | `236.870505626` | `111.661827194` | `-111.661827194` | `0.00379837447533` | `-2.87972124063e-15` | `2.46160235588e-17` |
| `matched` | `0.125` | `1.48121841229` | `9.30676976481` | `248.591844051` | `111.661827194` | `-111.661827194` | `0.0038930575258` | `1.18761988309` | `3.04781236623e-17` |
| `inner` | `0.0625` | `1` | `6.28318530718` | `242.236453449` | `111.661827194` | `-111.661827194` | `0.000858249269664` | `1.08736836957` | `6.24853650349e-20` |
| `outer` | `0.0625` | `1` | `6.28318530718` | `232.315232051` | `111.661827194` | `-111.661827194` | `0.000876419465562` | `-0.923091420877` | `7.07994891487e-20` |
| `edge` | `0.0625` | `1.19014046057` | `7.47787305536` | `236.870505626` | `111.661827194` | `-111.661827194` | `0.000934913964167` | `-5.75944248125e-15` | `8.54390422394e-20` |
| `matched` | `0.0625` | `1.32399765464` | `8.31892261037` | `242.236453449` | `111.661827194` | `-111.661827194` | `0.000958289363792` | `1.08736836957` | `9.71874598204e-20` |
| `inner` | `0.03125` | `1` | `6.28318530718` | `239.442128613` | `111.661827194` | `-111.661827194` | `0.000215837304607` | `1.04223953962` | `2.51822827903e-22` |
| `outer` | `0.03125` | `1` | `6.28318530718` | `234.500894642` | `111.661827194` | `-111.661827194` | `0.000218100539287` | `-0.960367158618` | `2.68061304134e-22` |
| `edge` | `0.03125` | `1.14117631938` | `7.17022228283` | `236.870505626` | `111.661827194` | `-111.661827194` | `0.000230171316157` | `-1.15188849625e-14` | `3.0847651358e-22` |
| `matched` | `0.03125` | `1.22485496191` | `7.69599070007` | `239.442128613` | `111.661827194` | `-111.661827194` | `0.000235123391745` | `1.04223953962` | `3.34875875828e-22` |
| `inner` | `0.015625` | `1` | `6.28318530718` | `238.129838858` | `111.661827194` | `-111.661827194` | `5.41093366165e-05` | `1.02077706942` | `9.991697504e-25` |
| `outer` | `0.015625` | `1` | `6.28318530718` | `235.661634421` | `111.661827194` | `-111.661827194` | `5.43919902877e-05` | `-0.979874091414` | `1.03088550426e-24` |
| `edge` | `0.015625` | `1.10325648269` | `6.93196492208` | `236.870505626` | `111.661827194` | `-111.661827194` | `5.67653487815e-05` | `-6.91133097751e-14` | `1.14272876292e-24` |
| `matched` | `0.015625` | `1.1579205853` | `7.27542960846` | `238.129838858` | `111.661827194` | `-111.661827194` | `5.77462578167e-05` | `1.02077706942` | `1.20631933661e-24` |

**Table 17 (Package 514 — Initial Layer and Thickness Accelerations Across All Four Configurations (`n = 256`)).**

At `d = 0.015625`, `inner` and `outer` approach `a1 -> -1`, `a2 -> +0.5`, and `ratio = V''/d -> -2/3` (`-0.672554048199`) vs. `+2/3` (`+0.660915742084`), while equal-budget `matched` maintains opposite thickness acceleration `+0.577421047106` (`acc = +0.00902220386104` vs. `-0.0105086570031`).

| `case` | `d` | `a1` | `a2` | `a` | `acc` | `ratio` |
|---|---:|---:|---:|---:|---:|---:|
| `inner` | `0.125` | `-0.999999033474` | `0.646737500149` | `0.123704640049` | `-0.0897622679897` | `-0.718098143918` |
| `outer` | `0.125` | `-0.999999033474` | `0.391776631214` | `-0.089283583494` | `0.0780011914888` | `0.62400953191` |
| `edge` | `0.125` | `-0.799822369216` | `0.250914684305` | `-0.186991320222` | `0.0630657437771` | `0.504525950217` |
| `matched` | `0.125` | `-0.675119584778` | `0.173342518421` | `-0.225826008199` | `0.0519913102415` | `0.415930481932` |
| `inner` | `0.0625` | `-0.999999939592` | `0.567568559986` | `0.0566203216773` | `-0.0431934731882` | `-0.691095571011` |
| `outer` | `0.0625` | `-0.999999939592` | `0.441954315079` | `-0.0481219557828` | `0.0402764707239` | `0.644423531583` |
| `edge` | `0.0625` | `-0.84023692201` | `0.310594607578` | `-0.145955930133` | `0.0342477344456` | `0.54796375113` |
| `matched` | `0.0625` | `-0.755288320969` | `0.246658278672` | `-0.185738215678` | `0.0305319120482` | `0.488510592771` |
| `inner` | `0.03125` | `-0.999999996224` | `0.532475397723` | `0.0271365472179` | `-0.0212057489494` | `-0.678583966381` |
| `outer` | `0.03125` | `-0.999999996224` | `0.469898797841` | `-0.02501854484` | `0.0204779786648` | `0.655295317274` |
| `edge` | `0.03125` | `-0.876288773363` | `0.359157117529` | `-0.110796758361` | `0.018156273616` | `0.58100075571` |
| `matched` | `0.03125` | `-0.816423191794` | `0.308798565694` | `-0.145678492228` | `0.0168873000305` | `0.540393600975` |
| `inner` | `0.015625` | `-0.999999999764` | `0.51592635589` | `0.0132898604915` | `-0.0105086570031` | `-0.672554048199` |
| `outer` | `0.015625` | `-0.999999999764` | `0.484666786533` | `-0.0127607700192` | `0.0103268084701` | `0.660915742084` |
| `edge` | `0.015625` | `-0.906407544843` | `0.396878924864` | `-0.0824074914349` | `0.00945926936063` | `0.60539323908` |
| `matched` | `0.015625` | `-0.863617084381` | `0.358444542871` | `-0.110744430802` | `0.00902220386104` | `0.577421047106` |

**Table 18 (Package 514 — Grid-Refinement Convergence (`n = 64, 128, 256`) at Extreme Layer Spacings `d = 1/8` and `d = 1/64`).**

Confirming `grid_err` $`\le 2.962 \times 10^{-11}`$ between `n = 128` and `n = 256` across all `48` rows (extreme spacings shown; all intermediate spacings audited identically).

| `n` | `case` | `d` | `R` | `E` | `ratio` |
|---:|---|---:|---:|---:|---:|
| `64` | `inner` | `0.125` | `1` | `248.591844065` | `-0.718098144116` |
| `64` | `outer` | `0.125` | `1` | `228.434412007` | `0.624009531802` |
| `64` | `edge` | `0.125` | `1.2502768363` | `236.870505626` | `0.504525950397` |
| `64` | `matched` | `0.125` | `1.48121841218` | `248.591844065` | `0.415930482089` |
| `64` | `inner` | `0.015625` | `1` | `238.129838858` | `-0.672554048325` |
| `64` | `outer` | `0.015625` | `1` | `235.66163442` | `0.660915741956` |
| `64` | `edge` | `0.015625` | `1.1032564827` | `236.870505626` | `0.605393238936` |
| `64` | `matched` | `0.015625` | `1.1579205853` | `238.129838858` | `0.577421046959` |
| `128` | `inner` | `0.125` | `1` | `248.591844051` | `-0.718098143933` |
| `128` | `outer` | `0.125` | `1` | `228.434411992` | `0.624009531918` |
| `128` | `edge` | `0.125` | `1.25027683669` | `236.870505626` | `0.504525950247` |
| `128` | `matched` | `0.125` | `1.48121841229` | `248.591844051` | `0.415930481974` |
| `128` | `inner` | `0.015625` | `1` | `238.129838858` | `-0.672554048198` |
| `128` | `outer` | `0.015625` | `1` | `235.661634421` | `0.660915742085` |
| `128` | `edge` | `0.015625` | `1.10325648269` | `236.870505626` | `0.605393239082` |
| `128` | `matched` | `0.015625` | `1.1579205853` | `238.129838858` | `0.577421047108` |
| `256` | `inner` | `0.125` | `1` | `248.591844051` | `-0.718098143918` |
| `256` | `outer` | `0.125` | `1` | `228.434411992` | `0.62400953191` |
| `256` | `edge` | `0.125` | `1.25027683669` | `236.870505626` | `0.504525950217` |
| `256` | `matched` | `0.125` | `1.48121841229` | `248.591844051` | `0.415930481932` |
| `256` | `inner` | `0.015625` | `1` | `238.129838858` | `-0.672554048199` |
| `256` | `outer` | `0.015625` | `1` | `235.661634421` | `0.660915742084` |
| `256` | `edge` | `0.015625` | `1.10325648269` | `236.870505626` | `0.60539323908` |
| `256` | `matched` | `0.015625` | `1.1579205853` | `238.129838858` | `0.577421047106` |

**Table 19 (Package 514 — Independent 4x4 Spacetime Metric Inversion Verification (`metric`)).**

Direct inversion of $`g_{\mu\nu} = \eta_{\mu\nu} + W^\top W`$ across `8` moderate-conditioning samples (recomputed from scratch in pure Python stdlib) matches canonical $`(h, \Pi, S, T_{ii})`$ to `metric_err` $`\le 2.196 \times 10^{-15}`$.

| `sample` | `h` | `D` | `error` |
|---:|---:|---:|---:|
| `1` | `568859.396528` | `323601013019` | `2.05602593815e-15` |
| `2` | `6647756.91255` | `4.41926719684e+13` | `2.19566284324e-15` |
| `3` | `1360698.36861` | `1.85150005034e+12` | `8.3202286555e-16` |
| `4` | `1.3379549532` | `1.79012345679` | `0` |
| `5` | `1.49587911309` | `1.43209876543` | `8.89644870059e-17` |
| `6` | `2.99175822619` | `0.358024691358` | `1.48029736617e-16` |
| `7` | `6.82225841467` | `0.0688509021842` | `6.54611369807e-16` |
| `8` | `2.32260629466` | `2.13549259616` | `1.65549599684e-16` |

**Table 20 (Package 514 — Analytic Bracket Verification of the Static Equatorial Annulus `s/8 < r < s/4` (`band`)).**

Confirming the post-correction annulus integral lies strictly between `lower` and `upper` volume-times-price bounds across all four `d` values.

| `d` | `lower` | `value` | `upper` |
|---:|---:|---:|---:|
| `0.125` | `1.60015969772e-06` | `1.60164107429e-06` | `1.60312435184e-06` |
| `0.0625` | `9.55512641925e-08` | `9.55722164926e-08` | `9.55931751273e-08` |
| `0.03125` | `5.83934656599e-09` | `5.83965851474e-09` | `5.83997048641e-09` |
| `0.015625` | `3.60916596013e-10` | `3.60921355657e-10` | `3.60926115388e-10` |

---

<a id="p515"></a>
## 7. Package 515: Loaded-Core Overlap Obstruction, Preregistered Quadrature Self-Correction, and Joint Short-Time Spreading

### 7.1 Tier I — Overlap Prohibition Near $`F_*`$, Loaded-Core Equilibrium, and Joint Short-Time Spreading (`LOAD.md`, `TURN.md`, `FLIGHT.md`, `CURRENT.md`, `RADIUS.md`)

Keeping the open-space ($`\mathbb{R}^3`$) equivariant class of Package `514` ($`m = 1`$, degree `-1`, $`\lvert H_{\mathrm{Hopf}}\rvert = 1`$, $`J = -Q`$, $`A = 8\pi^2`$), define the measure overlap $`\mathcal{O} = \int \min(\mu_{\lvert f\rvert}, \mu_{\rho\lvert q\rvert})`$ between the normalized absolute-degree and absolute-charge densities in the meridional half-plane.

**Theorem 7.1 (Overlap Prohibition Near the Thin Infimum and Connected Loaded-Core Equilibrium; `LOAD.md`, `TURN.md`, `RADIUS.md`).**
1. *Exact overlap obstruction near Package `514`'s infimum:* Sharpening the local energy inequality prior to dropping $`l = \sin u \le 1`$ yields $`h \ge \lvert f\rvert + \sqrt{l^{-2} + \rho^{-2}}\,\lvert q\rvert`$. For fixed $`Q>0`$ and $`R`$ in a compact subinterval of $`(0,\infty)`$, on tubes with $`w < R/2`$ and defect $`D_* = E - F(R) + Cw`$, the positive latitude penalty $`\sqrt{l^{-2} + \rho^{-2}} - g(\rho) \ge c_0 N_3^2`$ forces $`\int N_3^2\lvert q\rvert\,dV + (\int\lvert f\rvert\,d\rho\,dz - 4\pi) \le C_1 D_*`$. Splitting along an equatorial band $`\lvert N_3\rvert \le \delta`$ and optimizing $`\delta`$ proves
```math
\mathcal{O} = O(D_*^{1/3}) \qquad (D_* \to 0).
```
Thus as $`w\to0`$ and $`E\to F_*`$, the overlap tends to zero between degree and internal momentum, forcing $`q`$ onto a shrinking equatorial belt.
2. *Connected full-overlap preparation ($`\mathcal{O} = 1`$) and major-radius root:* Use $`H(v)=[1+\exp(1/v-1/(1-v))]^{-1}`$ on $`0<v<1`$, extended by zero to the left and one to the right. Setting $`u = U(r/w)`$, $`U(x)=\pi[1-H(2x-1/2)]`$ (smoothly decreasing from $`\pi`$ to `0` on $`x = r/w \in (1/4, 3/4)`$), $`\psi = \phi + \theta`$, and $`\Pi = p e_\psi`$ with $`p = -\mu u_r/(\rho r)`$ ($`\mu > 0`$) puts all activity into one gapless layer with exact $`q = \mu\lvert f\rvert/\rho, Q = A\mu, S_r = 0, S_\theta = -q/r, S_\phi = -q/\rho, P_z = 0`$, imposing the sharp higher energy cost $`E \ge Q/w`$. Putting $`l = \sin u, k^2 = r^{-2} + \rho^{-2}, H = 1 + l^2 k^2, B = 1 + u_r^2, h^2 = H(B + p^2), W = H B / (B + p^2)`$ (giving strict hyperbolicity $`D = B W > 0`$), and writing $`\langle v\rangle = \int v(x)\lvert U'\rvert\sin U\,dx/2`$, $`b_1 = \langle x\rangle = 1/2`$, $`c_1 = \langle 1/x\rangle`$, as $`w \to 0`$ uniformly on compact $`R > 0`$:
```math
\frac{w E}{Q} \to c_1, \qquad \frac{V_\perp(0)}{w^2} \to \frac{b_1}{c_1}, \qquad Z_w(R) := \frac{E\bar{\rho}''(0)}{A w} \to b_1\!\left(\frac{\mu}{R^3} - \frac{R}{\mu}\right), \qquad Z_w'(R) \to -b_1\!\left(\frac{3\mu}{R^4} + \frac{1}{\mu}\right),
```
```math
V_\perp''(0) \to 2, \qquad r r_{tt} = \frac{l^2/r^2 - W}{H} + \frac{r}{H}\!\left[\left(\frac{l^2}{\rho^2} - W\right)\frac{\cos\theta}{\rho} - \frac{W u_{rr}}{B u_r} + \frac{\cos u\,(W - 1)}{l u_r}\right] \to 1.
```
Hence there is for small $`w`$ a unique local restoring zero of the initial major-radius acceleration near $`\sqrt\mu`$, $`R_w \to \sqrt{\mu}`$ with weak restoring slope $`\partial_R\bar{\rho}''(0)\vert_{R_w} = -4 b_1 w^2/(\mu^2 c_1) + o(w^2)`$, while the cross-section passes a strict local minimum of both work thickness $`V_\perp`$ and regular colour-fibre radii at fixed interior labels $`r(t, \theta)`$.

**Theorem 7.2 (Conditional Short-Time Joint Spreading of Work, Signed Degree, and Internal Moment; `FLIGHT.md`, `CURRENT.md`).**
For fixed $`\mu > 0, U, K > 0`$ and compact $`R > 0`$, on the portion of $`\lvert t\rvert \le K w`$ connected to $`t = 0`$ by a smooth $`D > 0`$ solution, setting $`\Lambda = 1 + \lvert\log w\rvert`$, comparison against the free tangential transport field $`v_0 = -\chi(\lvert y_0\rvert/w) e_{\theta_0}`$ via the relative energy functional $`I = \int [(1 + \lvert v\rvert^2)e/2 - v\cdot S]\,dV`$ proves $`I(t) = O_K(w\Lambda)`$ and simultaneous outward spreading of all three transverse second moments (about fixed $`R`$ for $`M_f, M_q`$ and moving $`\bar{\rho}`$ for $`V_\perp`$):

```math
\bar{\rho}(t) = \bar{\rho}(0) + O_K(w^4\Lambda), \qquad V_\perp(t) = V_\perp(0) + t^2[1 + O_K(w^2\Lambda)],
```
```math
M_f(t) = M_f(0) + t^2 + O_K(w^3\Lambda), \qquad M_q(t) = M_q(0) + t^2 + O_K(w^3\Lambda).
```

Consequently, setting $`s = \sqrt{V_\perp}`$, $`s`$ is also strictly convex ($`4 s^3 s'' = 4 V_\perp(0) + o_K(w^2) > 0`$), ruling out a second turnaround on $`\lvert t\rvert \le K w`$ at small $`w`$. Uniform (in $`w`$) smooth existence up to $`K w`$ remains open.

### 7.2 Tier II — Transparent Preregistered Quadrature Failure & Split-Grid Pass, and Tables 21–24

**Transparent preregistration failure & self-correction (`REFINE.md`, `TEST.md`):** On the initial unsplit Gauss quadrature (`packet_515/raw/data.json`, `n = 64, 128, 256`), the `128/256` refinement check **FAILED** the preregistered `1e-8` threshold on `low.norm` ($`\mu = 1, R = 0.8`$) across **all four widths** (`1.21x` to `1.72x` threshold; `base_fail_max = 1.71951270437e-08`, `failed = 4`). Rather than hiding the failure or relaxing the tolerance, `raw/data.json` is preserved verbatim and marked REJECTED; an independent `4`-segment split Gauss quadrature registered before rerun (`REFINE.md`, commit `52e4185f6`, `packet_515/raw/split.json`) passed (`split_grid` $`\le 9.973 \times 10^{-9}`$, `cross_grid` $`\le 6.809 \times 10^{-11}`$). Direct `4x4` spacetime determinant evaluation also suffered cancellation (`det_rel_loss` $`\le 6.657 \times 10^{-7}`$ vs. canonical `BW`), so canonical `BW` is used for `D` while `metric_err` on `r r_tt` reaches $`\le 2.010 \times 10^{-14}`$.

Both primary JSON certificates (`packet_515/raw/data.json` + `packet_515/raw/split.json`, `80` rows combined, `14` mutations rejected) satisfy all eight outward-rounded ceilings: `base_fail_max` $`\le 1.720 \times 10^{-8}`$ (documented failure), `split_grid` $`\le 9.973 \times 10^{-9}`$, `cross_grid` $`\le 6.809 \times 10^{-11}`$, `radius_diff` $`\le 0`$, `root_res` $`\le 2.957 \times 10^{-16}`$, `metric_err` $`\le 2.010 \times 10^{-14}`$, `det_rel_loss` $`\le 6.657 \times 10^{-7}`$, and `thin_limit_err` $`\le 1.674 \times 10^{-3}`$.

**Table 21 (Package 515 — Loaded-Core Integrals, Work/Degree Moments, and Flux Defect (`split`, `n = 256`)).**

With profile constants $`b_1 = 0.5, c_1 = 2.02792738657, A = 78.9568352087`$: loaded cases (`low, high, root`, $`\mu = 1`$) preserve $`Q = -J = A, \mathrm{degree} = -1`$ while energy scales as $`E \approx Q c_1 / w`$ (`20496.6400401` at `w = 1/128`), contrasted with the unloaded control (`bare`, $`\mu = 0, E = 78.9617025028`$).

| `case` | `w` | `R` | `mean` | `E` | `Q` | `J` | `degree` | `V` | `Mf` | `defect` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `low` | `0.0625` | `0.8` | `0.799999433201` | `2571.12585539` | `78.9568352087` | `-78.9568352087` | `-1` | `0.000963615734331` | `0.000989732162703` | `9.22619977083` |
| `high` | `0.0625` | `1.2` | `1.20000029821` | `2571.03073121` | `78.9568352087` | `-78.9568352087` | `-1` | `0.000963613732865` | `0.000989732162703` | `9.13107559028` |
| `root` | `0.0625` | `1.00273649743` | `1.00273649811` | `2570.86997913` | `78.9568352087` | `-78.9568352087` | `-1` | `0.000963610488625` | `0.000989732162703` | `8.97032350848` |
| `bare` | `0.0625` | `1` | `1.00049471106` | `79.1799975847` | `0` | `0` | `-1` | `0.000990202331008` | `0.000989732162703` | `79.1799975847` |
| `low` | `0.03125` | `0.8` | `0.799999964593` | `5128.84188457` | `78.9568352087` | `-78.9568352087` | `-1` | `0.000240817562303` | `0.000247433040676` | `5.04257332869` |
| `high` | `0.03125` | `1.2` | `1.2000000188` | `5128.79692244` | `78.9568352087` | `-78.9568352087` | `-1` | `0.000240817436775` | `0.000247433040676` | `4.99761119543` |
| `root` | `0.03125` | `1.00149134263` | `1.00149134263` | `5128.7154269` | `78.9568352087` | `-78.9568352087` | `-1` | `0.000240817232109` | `0.000247433040676` | `4.91611565588` |
| `bare` | `0.03125` | `1` | `1.00012371297` | `79.0199007543` | `0` | `0` | `-1` | `0.00024747496429` | `0.000247433040676` | `79.0199007543` |
| `low` | `0.015625` | `0.8` | `0.79999999779` | `10250.3336599` | `78.9568352087` | `-78.9568352087` | `-1` | `6.01975781171e-05` | `6.18582601689e-05` | `2.73503739132` |
| `high` | `0.015625` | `1.2` | `1.20000000118` | `10250.3118818` | `78.9568352087` | `-78.9568352087` | `-1` | `6.01975705972e-05` | `6.18582601689e-05` | `2.71325935115` |
| `root` | `0.015625` | `1.00079433919` | `1.00079433919` | `10250.2708035` | `78.9568352087` | `-78.9568352087` | `-1` | `6.01975575964e-05` | `6.18582601689e-05` | `2.67218100858` |
| `bare` | `0.015625` | `1` | `1.00003092933` | `78.9744427264` | `0` | `0` | `-1` | `6.18617287002e-05` | `6.18582601689e-05` | `78.9744427264` |
| `low` | `0.0078125` | `0.8` | `0.799999999862` | `20496.6713715` | `78.9568352087` | `-78.9568352087` | `-1` | `1.50488736854e-05` | `1.54645650422e-05` | `1.47412648893` |
| `high` | `0.0078125` | `1.2` | `1.20000000007` | `20496.6606713` | `78.9568352087` | `-78.9568352087` | `-1` | `1.50488732339e-05` | `1.54645650422e-05` | `1.46342637934` |
| `root` | `0.0078125` | `1.000414755` | `1.000414755` | `20496.6400401` | `78.9568352087` | `-78.9568352087` | `-1` | `1.50488724111e-05` | `1.54645650422e-05` | `1.44279516952` |
| `bare` | `0.0078125` | `1` | `1.00000773232` | `78.9617025028` | `0` | `0` | `-1` | `1.54648384567e-05` | `1.54645650422e-05` | `78.9617025028` |

**Table 22 (Package 515 — Initial Major-Radius Reaction and Transverse Thickness Curvature (`split`, `n = 256`)).**

Confirming restoring major-radius acceleration (`a > 0` at `R = 0.8`, `a < 0` at `R = 1.2`, exact zero `root_res` $`\le 2.957 \times 10^{-16}`$ at $`R_w = 1.000414755`$ for `w = 1/128`), universal outward curvature `acc -> 2` (`1.9997334395`), `price -> 2.02792738657`, and `var -> 0.246557151559`, whereas unloaded `bare` shows negative `a = -0.999984537312` and negative `acc = -0.000214007413326`.

| `case` | `w` | `R` | `a` | `force` | `norm` | `acc` | `price` | `var` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `low` | `0.0625` | `0.8` | `0.00112031232901` | `0.0364815026794` | `0.583704042871` | `1.98661317097` | `2.03523058564` | `0.246685627989` |
| `high` | `0.0625` | `1.2` | `-0.000586539430101` | `-0.0190991811649` | `-0.305586898638` | `1.986768539` | `2.03515528802` | `0.246685115613` |
| `root` | `0.0625` | `1.00273649743` | `-5.49255668668e-19` | `-1.78840110006e-17` | `-2.8614417601e-16` | `1.98701465876` | `2.03502804122` | `0.246684285088` |
| `bare` | `0.0625` | `1` | `-0.999015140591` | `-1.00183874151` | `-16.0294198642` | `-0.00923134340596` | `0.0626766490319` | `0.253491796738` |
| `low` | `0.03125` | `0.8` | `0.000278991021469` | `0.0181225708015` | `0.579922265647` | `1.99630825109` | `2.02992316586` | `0.246597183799` |
| `high` | `0.03125` | `1.2` | `-0.000148060432344` | `-0.00961755733665` | `-0.307761834773` | `1.99634434261` | `2.02990537048` | `0.246597055257` |
| `root` | `0.03125` | `1.00149134263` | `-1.30073427984e-19` | `-8.44904174498e-18` | `-2.7036933584e-16` | `1.99640736082` | `2.0298731157` | `0.24659684568` |
| `bare` | `0.03125` | `1` | `-0.999752928688` | `-1.00055146581` | `-32.0176469059` | `-0.00267772054604` | `0.0312749604521` | `0.253414363433` |
| `low` | `0.015625` | `0.8` | `6.95947970802e-05` | `0.00903493521716` | `0.578235853898` | `1.99899277833` | `2.02846863115` | `0.246569279968` |
| `high` | `0.015625` | `1.2` | `-3.7200301974e-05` | `-0.00482940705923` | `-0.309082051791` | `1.99900141787` | `2.02846432143` | `0.246569249166` |
| `root` | `0.015625` | `1.00079433919` | `-2.64908546618e-20` | `-3.43907444341e-18` | `-2.20100764378e-16` | `1.99901737501` | `2.02845619231` | `0.246569195915` |
| `bare` | `0.015625` | `1` | `-0.999938168014` | `-1.00016115604` | `-64.0103139867` | `-0.00076229627511` | `0.0156284844034` | `0.253385640756` |
| `low` | `0.0078125` | `0.8` | `1.73772666214e-05` | `0.00451102329939` | `0.577410982322` | `1.99972731581` | `2.02807324618` | `0.246560746461` |
| `high` | `0.0078125` | `1.2` | `-9.32420414589e-06` | `-0.00242050036458` | `-0.309824046666` | `1.99972942288` | `2.02807218744` | `0.246560739064` |
| `root` | `0.0078125` | `1.000414755` | `7.01540900578e-22` | `1.82115092057e-19` | `2.33107317833e-17` | `1.9997334395` | `2.02807014605` | `0.246560725584` |
| `bare` | `0.0078125` | `1` | `-0.999984537312` | `-1.00004618136` | `-128.005911214` | `-0.000214007413326` | `0.00781298160156` | `0.253375913274` |

**Table 23 (Package 515 — Regular Colour-Fibre Radial Acceleration Spread `r r_tt` Across Latitudes and Directions (`split`, `n = 256`)).**

Minimum `lo` and maximum `hi` across `12` regular sample points ($`x \in \{0.4, 0.5, 0.6\}, \theta \in \{0, \pi/2, \pi, 3\pi/2\}`$): the scaled accelerations at these fixed sample points converge to `1` (`0.99981589638` to `0.99995422478` at `root, w = 1/128`), with `metric_err` $`\le 2.010 \times 10^{-14}`$ against the analytic formula.

| `case` | `w` | `lo` | `hi` |
|---|---:|---:|---:|
| `low` | `0.0625` | `0.987848432726` | `0.996969138148` |
| `high` | `0.0625` | `0.988024824825` | `0.996995695119` |
| `root` | `0.0625` | `0.988310040741` | `0.997075008855` |
| `bare` | `0.0625` | `-0.0466036522087` | `0.0302114803625` |
| `low` | `0.03125` | `0.996966153936` | `0.999230766223` |
| `high` | `0.03125` | `0.997000495884` | `0.999241858827` |
| `root` | `0.03125` | `0.99705993779` | `0.999267871983` |
| `bare` | `0.03125` | `-0.0210577359004` | `0.0164160257622` |
| `low` | `0.015625` | `0.999243227252` | `0.999806148613` |
| `high` | `0.015625` | `0.999250520783` | `0.999809577299` |
| `root` | `0.015625` | `0.999263866637` | `0.999816912895` |
| `bare` | `0.015625` | `-0.00995477158831` | `0.00879193655055` |
| `low` | `0.0078125` | `0.99981109104` | `0.999951337674` |
| `high` | `0.0078125` | `0.999812750691` | `0.999952283266` |
| `root` | `0.0078125` | `0.99981589638` | `0.99995422478` |
| `bare` | `0.0078125` | `-0.00483272385642` | `0.00454186428253` |

**Table 24 (Package 515 — Transparent Preregistered Quadrature Failure (`base`) vs. 4-Segment Split Quadrature Pass (`split`) on `low` and `root`).**

Side-by-side comparison of `n = 128, 256` across `base` (where `low.norm` misses `1e-8` at all `4` widths, max `1.71951270437e-08`) and `split` (max `9.97206556980e-09 <= 1e-8`, cross-agreement `6.80892925666e-11`).

| `series` | `n` | `case` | `w` | `R` | `norm` | `acc` |
|---|---:|---|---:|---:|---:|---:|
| `base` | `128` | `low` | `0.0625` | `0.8` | `0.583704015636` | `1.9866131708` |
| `base` | `128` | `root` | `0.0625` | `1.00273649053` | `1.05985834235e-16` | `1.98701465864` |
| `base` | `128` | `low` | `0.03125` | `0.8` | `0.579922244611` | `1.99630825106` |
| `base` | `128` | `root` | `0.03125` | `1.00149132891` | `3.55702872358e-17` | `1.99640736076` |
| `base` | `128` | `low` | `0.015625` | `0.8` | `0.578235834694` | `1.99899277832` |
| `base` | `128` | `root` | `0.015625` | `1.00079432801` | `-3.82726623625e-17` | `1.999017375` |
| `base` | `128` | `low` | `0.0078125` | `0.8` | `0.57741096117` | `1.99972731581` |
| `base` | `128` | `root` | `0.0078125` | `1.0004147488` | `2.80014398283e-17` | `1.9997334395` |
| `base` | `256` | `low` | `0.0625` | `0.8` | `0.583704042868` | `1.98661317097` |
| `base` | `256` | `root` | `0.0625` | `1.00273649743` | `-2.72214860316e-16` | `1.98701465876` |
| `base` | `256` | `low` | `0.03125` | `0.8` | `0.579922265626` | `1.99630825109` |
| `base` | `256` | `root` | `0.03125` | `1.00149134263` | `-1.26242662419e-16` | `1.99640736082` |
| `base` | `256` | `low` | `0.015625` | `0.8` | `0.578235853924` | `1.99899277833` |
| `base` | `256` | `root` | `0.015625` | `1.00079433923` | `-1.73830829283e-16` | `1.99901737501` |
| `base` | `256` | `low` | `0.0078125` | `0.8` | `0.577410982374` | `1.99972731581` |
| `base` | `256` | `root` | `0.0078125` | `1.00041475492` | `3.13958866337e-17` | `1.9997334395` |
| `split` | `128` | `low` | `0.0625` | `0.8` | `0.58370403532` | `1.98661317093` |
| `split` | `128` | `root` | `0.0625` | `1.00273649375` | `-2.16014245894e-16` | `1.9870146587` |
| `split` | `128` | `low` | `0.03125` | `0.8` | `0.579922273479` | `1.9963082511` |
| `split` | `128` | `root` | `0.03125` | `1.00149133801` | `-2.95635444747e-16` | `1.9964073608` |
| `split` | `128` | `low` | `0.015625` | `0.8` | `0.578235865346` | `1.99899277833` |
| `split` | `128` | `root` | `0.015625` | `1.00079433734` | `7.89181419093e-17` | `1.99901737501` |
| `split` | `128` | `low` | `0.0078125` | `0.8` | `0.577410987898` | `1.99972731581` |
| `split` | `128` | `root` | `0.0078125` | `1.00041475225` | `-6.69661738696e-17` | `1.9997334395` |
| `split` | `256` | `low` | `0.0625` | `0.8` | `0.583704042871` | `1.98661317097` |
| `split` | `256` | `root` | `0.0625` | `1.00273649743` | `-2.8614417601e-16` | `1.98701465876` |
| `split` | `256` | `low` | `0.03125` | `0.8` | `0.579922265647` | `1.99630825109` |
| `split` | `256` | `root` | `0.03125` | `1.00149134263` | `-2.7036933584e-16` | `1.99640736082` |
| `split` | `256` | `low` | `0.015625` | `0.8` | `0.578235853898` | `1.99899277833` |
| `split` | `256` | `root` | `0.015625` | `1.00079433919` | `-2.20100764378e-16` | `1.99901737501` |
| `split` | `256` | `low` | `0.0078125` | `0.8` | `0.577410982322` | `1.99972731581` |
| `split` | `256` | `root` | `0.0078125` | `1.000414755` | `2.33107317833e-17` | `1.9997334395` |

---

<a id="p516"></a>
## 8. Package 516: Curved-Loop Closure Obstruction, Consecutive Energy-Width Turns, and Monotonic Degree-Moment Counter-Check

### 8.1 Tier I — Curved-Loop Closure Defect, Gapless Scale Freedom, Two Energy-Width Turns, and Degree Counter-Check (`FIRST.md`, `CLOSE.md`, `TURNS.md`, `COLOURS.md`)

**Theorem 8.1 (Curved-Loop Closure Obstruction, Sharp Thin Closure Defect, and Gapless Scale Freedom; `FIRST.md`, `CLOSE.md`).**
Consider the open-space ($`\mathbb{R}^3`$) equivariant loop class $`N = R_3(m\phi) n(t, \rho, z)`$ ($`\lvert m\rvert = 1`$, compact support inside $`\mathcal{T}(R, w)`$, arbitrary nonzero meridional degree $`d`$).
1. *Single-slice and dynamic closure obstructions:* With $`X=N_\rho,\ Y=N_z`$, choose signs satisfying $`\sigma f=\lvert f\rvert`$ and $`\tau S_\phi=\lvert S_\phi\rvert`$ at the point. Writing $`2(e - \lvert f\rvert - \lvert q\rvert/\rho) = \mathrm{tr}\,\Lambda - 2 + \lvert\sqrt{\Lambda} X + \sigma N \times \sqrt{\Lambda} Y\rvert^2 + \lvert\sqrt{\Lambda}(V_0 + \tau Z)\rvert^2`$ ($`Z = m K_3/\rho`$), exact saturation on a full compact slice forces the stereographic map $`W`$ to be harmonic on the component containing vacuum and therefore trivial. On an open regular patch away from poles with fixed signs and initial $`C_\sigma=0,\ V_0=-\tau Z`$, differential rotation $`\lambda(\rho) = -\tau m/\rho`$ immediately destroys meridional conformality $`C_\sigma = Y - \sigma N\times X`$:
```math
\partial_t C_\sigma = \lambda e_3 \times C_\sigma - \sigma\lambda' N \times K_3, \qquad \lvert C_\sigma(t)\rvert^2 = \frac{1 - N_3^2}{\rho^4} t^2 + O(t^3).
```
2. *Sharp thin-tube closure defect:* Integrating $`1 + e \ge \lvert f\rvert + g(\rho)\lvert q\rvert`$ ($`g(\rho) = \sqrt{1 + \rho^{-2}}`$) gives the exact closure defect lower bound
```math
\mathcal{D} = \int\!\left(e - \lvert f\rvert - \frac{\lvert q\rvert}{\rho}\right)dV_3 \ge \lvert Q\rvert\!\left[g(R - w) - \frac{1}{R - w}\right] - 2\pi^2 R w^2 \xrightarrow{w \to 0} \frac{\lvert Q\rvert}{\sqrt{1 + 1/R^2} + 1/R},
```
which is sharp for every fixed degree multiplicity $`\lvert d\rvert`$.
3. *Gapless connected scale-and-thickness freedom (`FIRST.md`):* Releasing the scaling relation $`R = w^3`$ around the large-width connected family below (`TURNS.md`, $`\delta = 0`$), choosing $`b(R) = Q/(4\pi^2 R\|l\|)`$ and solving strictly monotone $`E(a) = E_0`$ varies $`R`$ and $`w`$ independently in an open neighborhood at identical $`E, P = 0, J, Q, \lvert H_{\mathrm{Hopf}}\rvert = 1`$ without any quiet gap, with true helical fibre length $`L_{x_0} = \int_0^{2\pi}\sqrt{(R + w x_0\cos\theta)^2 + w^2 x_0^2}\,d\theta`$ strictly increasing in $`R`$.

**Theorem 8.2 (Two Consecutive Energy-Width Turns vs. Monotonic Degree Moment; `TURNS.md`, `COLOURS.md`).**
In the large-width regime $`w \gg 1, R = w^3`$ with transition $`U(x) = \pi[1 - H(2x - 1/2)]`$ on $`x = r/w \in (1/4, 3/4)`$, $`\psi = \phi + \theta`$, inner product $`(h, k) = \int_{1/4}^{3/4} x h k\,dx`$, $`l=\sin U,\ c=\cos U,\ d = U', M = x d, F = d' + d/x - l c/x^2, K = \|(d^2 - l^2/x^2)/2\|^2 > 0`$, exact integration gives $`(M, F) = 0`$. Setting initial canonical momentum

```math
\Pi_u + i\Pi_\psi = \frac{R}{\rho w^2}\!\left[a(\sigma A + \delta B) + i b L\right], \qquad A = \frac{F}{\|F\|}, \quad B = \frac{M}{\|M\|}, \quad L = \frac{l}{\|l\|}, \quad b = \sqrt{K/2}, \quad \sigma = \pm 1,
```

yields $`Q = 4\pi^2 R b\|l\|, J_z = -Q, P = 0`$, exact initial work-width velocity $`E V'/(8\pi^2 R) = -a\delta\|M\|`$, normalized curvature $`W = E w^2 V''/(8\pi^2 R) = a^2(1 + \delta^2) + b^2 - K + O(w^{-2})`$ with unique simple root $`a_w = b + O(w^{-2})`$ at $`\delta = 0`$, and non-vanishing third derivative $`C_w = E w^2 V'''(0)/(8\pi^2 R) = 2\sigma a_w\|F\| + O(w^{-2})`$. Adjusting $`a(\delta, \sigma)`$ smoothly to keep $`E(a, \delta, \sigma) = E(a_w, 0, +)`$ at fixed finite large $`w`$, $`Y = E w^2 V'/(8\pi^2 R)`$ obeys

```math
Y(t, \delta) = -w^2 a_w\|M\|\delta + \frac{1}{2} C_w t^2 + O_w(\delta^2 + \lvert\delta t\rvert + \lvert t\rvert^3).
```

Hence for sufficiently small $`\delta`$ at identical $`E, Q, J, P, H`$, $`\sigma\delta > 0`$ produces **two simple turning points** $`t_\pm = \pm\sqrt{2 w^2 a_w\|M\|\lvert\delta\rvert/\lvert C_w\rvert} + O_w(\lvert\delta\rvert)`$ (for $`\sigma = +1, \delta > 0`$: expansion $`\to`$ maximum $`\to`$ contraction $`\to`$ minimum $`\to`$ expansion, width swing $`O(\lvert\delta\rvert^{3/2})`$), while $`\sigma\delta < 0`$ produces zero turns on the same interval. However, because $`(l, F) = -\int c(x)[x d(x)^2 + l(x)^2/x]\,dx < 0`$ strictly for this profile, the signed degree moment satisfies at $`\delta=0`$ the formula $`M_f'(0) = \sigma a_w(l, F)/\|F\| + O(w^{-2}) \neq 0`$, and by continuity remains strictly monotone (with each individual regular colour fibre having $`F(x) \neq 0`$ moving monotonically) across both energy-width turns for sufficiently small $`\delta`$.

### 8.2 Tier II — Nodal Minimum Caveat, Replay Disclosure, and Tables 25–27

**Transparent provenance and nodal-minimum disclosure (`FIRST.md`, `TEST.md`, `REJECTED.md`):** Package `516` explicitly replayed and verified Package `514` (`3fa92377b`, `48` rows, `12` mutations, zero diff in `513`) before constructing its own closure and two-turn tests (`FIRST.md` also records that Package `514`'s git parent `d6df81362` differed from its scientific parent `41755b096`). In the new `72`-row quadrature, nodal minimum `Dmin` differs by `node_Dmin_diff` $`\le 8.222 \times 10^{-7}`$ between `n = 48` and `n = 96` (`> 1e-8`) and is transparently classified as positivity-only (not a converged minimum), while strict global positivity holds analytically via $`D = (B_1 H_1/h)^2 > 0`$.

Primary JSON certificate (`packet_516/raw/data.json`, `72` quadrature rows + `4` profile grids, `16` mutations rejected) satisfies all seven outward-rounded ceilings: `grid_err` $`\le 3.553 \times 10^{-14}`$, `radius_diff` $`\le 0`$, `coef_err` $`\le 1.238 \times 10^{-11}`$, `moment_err` $`\le 4.901 \times 10^{-12}`$, `root_res` $`\le 4.974 \times 10^{-14}`$, `ratio_err` $`\le 5.624 \times 10^{-3}`$, and `node_Dmin_diff` $`\le 8.222 \times 10^{-7}`$.

**Table 25 (Package 516 — Section Profile Norms, Orthogonality, and Integration-by-Parts Verification (`profile`)).**

Confirming $`(M, F) = 0`$ (`MF` $`\le 4.974 \times 10^{-14}`$ for $`n \ge 48`$), $`\|F\| = 34.07515163`$, $`K = 490.993662577`$, $`b = 15.668338498`$, exact agreement of `gF = gg = parts = 1161.11595861`, and strictly negative $`(l, F) = -1.41009668639`$ (`lF = lFparts`), all independently reproduced in pure Python stdlib.

| `n` | `L` | `M` | `A` | `K` | `b` | `MF` | `gF` | `gg` | `parts` | `lF` | `lFparts` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `24` | `0.257411120203` | `2.06727460007` | `34.0751516298` | `490.993662577` | `15.668338498` | `1.06745723372e-11` | `1161.1159586` | `1161.1159586` | `1161.11595861` | `-1.41009668639` | `-1.41009668639` |
| `48` | `0.257411120203` | `2.06727460007` | `34.07515163` | `490.993662577` | `15.668338498` | `3.90798504668e-14` | `1161.11595861` | `1161.11595861` | `1161.11595861` | `-1.41009668639` | `-1.41009668639` |
| `96` | `0.257411120203` | `2.06727460007` | `34.07515163` | `490.993662577` | `15.668338498` | `4.97379915032e-14` | `1161.11595861` | `1161.11595861` | `1161.11595861` | `-1.41009668639` | `-1.41009668639` |
| `128` | `0.257411120203` | `2.06727460007` | `34.07515163` | `490.993662577` | `15.668338498` | `-4.26325641456e-14` | `1161.11595861` | `1161.11595861` | `1161.11595861` | `-1.41009668639` | `-1.41009668639` |

**Table 26 (Package 516 — Equal-Budget Work, Moments, and Closure Defect Across `w = 32..256` (`n = 96`)).**

At each $`w`$, all six $`(\sigma, \delta)`$ launches share identical $`E, Q = 4.03320456449, J = -Q, \mathrm{degree} = -1, P_z = 0`$ (`E = 8.21843436949` at `w = 256`), while `a_w` approaches `b = 15.668338498` (`15.6462036202` at `w = 256`, `ratio_err` $`\le 5.624 \times 10^{-3}`$).

| `w` | $`\sigma`$ | $`\delta`$ | `a` | `E` | `Q` | `J` | `degree` | `Pz` | `Dgap` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `32` | `1` | `0` | `14.3833398501` | `8.20932896218` | `4.03320456449` | `-4.03320456449` | `-1` | `8.97862660864e-18` | `6.20920587853` |
| `32` | `1` | `-0.015625` | `14.3829203837` | `8.20932896218` | `4.03320456449` | `-4.03320456449` | `-1` | `9.32657553323e-18` | `6.20920587853` |
| `32` | `1` | `0.015625` | `14.3801286187` | `8.20932896218` | `4.03320456449` | `-4.03320456449` | `-1` | `6.80884622206e-18` | `6.20920587853` |
| `32` | `-1` | `0` | `14.3833398501` | `8.20932896218` | `4.03320456449` | `-4.03320456449` | `-1` | `6.62418792097e-18` | `6.20920587853` |
| `32` | `-1` | `-0.015625` | `14.3801286187` | `8.20932896218` | `4.03320456449` | `-4.03320456449` | `-1` | `1.05120477471e-17` | `6.20920587853` |
| `32` | `-1` | `0.015625` | `14.3829203837` | `8.20932896218` | `4.03320456449` | `-4.03320456449` | `-1` | `6.20260058804e-18` | `6.20920587853` |
| `64` | `1` | `0` | `15.3226974877` | `8.21778893292` | `4.03320456449` | `-4.03320456449` | `-1` | `3.65955380167e-18` | `6.21777354747` |
| `64` | `1` | `-0.015625` | `15.3212082158` | `8.21778893292` | `4.03320456449` | `-4.03320456449` | `-1` | `4.44556471707e-18` | `6.21777354747` |
| `64` | `1` | `0.015625` | `15.3204126401` | `8.21778893292` | `4.03320456449` | `-4.03320456449` | `-1` | `3.31756263251e-18` | `6.21777354747` |
| `64` | `-1` | `0` | `15.3226974877` | `8.21778893292` | `4.03320456449` | `-4.03320456449` | `-1` | `5.37864347228e-18` | `6.21777354747` |
| `64` | `-1` | `-0.015625` | `15.3204126401` | `8.21778893292` | `4.03320456449` | `-4.03320456449` | `-1` | `4.78384264484e-18` | `6.21777354747` |
| `64` | `-1` | `0.015625` | `15.3212082158` | `8.21778893292` | `4.03320456449` | `-4.03320456449` | `-1` | `4.94666664699e-18` | `6.21777354747` |
| `128` | `1` | `0` | `15.5802343744` | `8.21839509476` | `4.03320456449` | `-4.03320456449` | `-1` | `1.99562162419e-18` | `6.21839317158` |
| `128` | `1` | `-0.015625` | `15.5784313737` | `8.21839509476` | `4.03320456449` | `-4.03320456449` | `-1` | `1.74743432747e-18` | `6.21839317158` |
| `128` | `1` | `0.015625` | `15.5782255445` | `8.21839509476` | `4.03320456449` | `-4.03320456449` | `-1` | `2.30674780742e-18` | `6.21839317158` |
| `128` | `-1` | `0` | `15.5802343744` | `8.21839509476` | `4.03320456449` | `-4.03320456449` | `-1` | `2.88967479372e-18` | `6.21839317158` |
| `128` | `-1` | `-0.015625` | `15.5782255445` | `8.21839509476` | `4.03320456449` | `-4.03320456449` | `-1` | `1.86271728717e-18` | `6.21839317158` |
| `128` | `-1` | `0.015625` | `15.5784313737` | `8.21839509476` | `4.03320456449` | `-4.03320456449` | `-1` | `2.54372685273e-18` | `6.21839317158` |
| `256` | `1` | `0` | `15.6462036202` | `8.21843436949` | `4.03320456449` | `-4.03320456449` | `-1` | `5.00378716746e-19` | `6.21843412909` |
| `256` | `1` | `-0.015625` | `15.6443188818` | `8.21843436949` | `4.03320456449` | `-4.03320456449` | `-1` | `1.32841029119e-18` | `6.21843412909` |
| `256` | `1` | `0.015625` | `15.6442669762` | `8.21843436949` | `4.03320456449` | `-4.03320456449` | `-1` | `1.15834031257e-18` | `6.21843412909` |
| `256` | `-1` | `0` | `15.6462036202` | `8.21843436949` | `4.03320456449` | `-4.03320456449` | `-1` | `1.41150491347e-18` | `6.21843412909` |
| `256` | `-1` | `-0.015625` | `15.6442669762` | `8.21843436949` | `4.03320456449` | `-4.03320456449` | `-1` | `1.10238049713e-18` | `6.21843412909` |
| `256` | `-1` | `0.015625` | `15.6443188818` | `8.21843436949` | `4.03320456449` | `-4.03320456449` | `-1` | `1.154320638e-18` | `6.21843412909` |

**Table 27 (Package 516 — Initial Width Derivatives, Energy-Match Residual, and Opposing Degree-Moment Slope (`n = 96`)).**

At $`\delta = 0`$, `W` and `Vp` vanish to $`< 1.5 \times 10^{-14}`$; at $`\delta = \pm 1/64`$, `Vp` takes opposite signs (`+0.122974696296` vs. `-0.122974288284` at `w = 256, sigma = +1`) with energy match residual `|match|` $`\le 1.222 \times 10^{-14}`$ across Table 27 ($`\le 9.993 \times 10^{-15}`$ at `w = 256`), while `Mfprime` keeps one fixed sign (`-0.588173640765` to `-0.708130931224` for $`\sigma = +1`$).

| `w` | $`\sigma`$ | $`\delta`$ | `shift` | `var` | `Vp` | `W` | `Mfprime` | `match` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `32` | `1` | `0` | `0.000122182903643` | `0.264181362139` | `-5.19319514836e-15` | `1.42108547152e-14` | `-0.637248459856` | `-1.02329028361e-16` |
| `32` | `1` | `-0.015625` | `0.000122171358357` | `0.264205027886` | `0.113184669695` | `-0.0357997692185` | `-0.57878707593` | `-8.65973959208e-15` |
| `32` | `1` | `0.015625` | `0.000122194422305` | `0.264157753151` | `-0.113162700235` | `0.0390504306158` | `-0.695537287254` | `4.32986979604e-15` |
| `32` | `-1` | `0` | `0.000122182903643` | `0.264181362139` | `5.19319135599e-15` | `1.42108547152e-14` | `0.637248459856` | `-1.02329028361e-16` |
| `32` | `-1` | `-0.015625` | `0.000122194422305` | `0.264157753151` | `0.113162700235` | `0.0390504306158` | `0.695537287254` | `4.21884749358e-15` |
| `32` | `-1` | `0.015625` | `0.000122171358357` | `0.264205027886` | `-0.113184669695` | `-0.0357997692185` | `0.57878707593` | `-8.32667268469e-15` |
| `64` | `1` | `0` | `3.17749846888e-05` | `0.264076655536` | `-6.05248122384e-15` | `-1.42108547152e-14` | `-0.645823167579` | `-4.43040031254e-16` |
| `64` | `1` | `-0.015625` | `3.17741833646e-05` | `0.264083220406` | `0.120444291819` | `-0.0114617808188` | `-0.586143321519` | `-1.22124532709e-14` |
| `64` | `1` | `0.015625` | `3.1775784366e-05` | `0.2640701042` | `-0.120438037576` | `0.0124855235438` | `-0.705340819496` | `-1.99840144433e-15` |
| `64` | `-1` | `0` | `3.17749846888e-05` | `0.264076655536` | `6.05248048806e-15` | `-1.42108547152e-14` | `0.645823167579` | `-4.43040031254e-16` |
| `64` | `-1` | `-0.015625` | `3.1775784366e-05` | `0.2640701042` | `0.120438037576` | `0.0124855235438` | `0.705340819496` | `-1.99840144433e-15` |
| `64` | `-1` | `0.015625` | `3.17741833646e-05` | `0.264083220406` | `-0.120444291819` | `-0.0114617808188` | `0.586143321519` | `-1.22124532709e-14` |
| `128` | `1` | `0` | `8.02857881839e-06` | `0.264044709173` | `-6.05203262301e-15` | `7.1054273576e-15` | `-0.647762082675` | `1.32865633339e-16` |
| `128` | `1` | `-0.015625` | `8.02852733679e-06` | `0.264046396129` | `0.1224573621` | `-0.00305676059423` | `-0.587779612173` | `0` |
| `128` | `1` | `0.015625` | `8.02863019854e-06` | `0.264043025542` | `-0.122455744138` | `0.00332867885537` | `-0.707585279694` | `6.66133814775e-15` |
| `128` | `-1` | `0` | `8.02857881839e-06` | `0.264044709173` | `6.0520324254e-15` | `7.1054273576e-15` | `0.647762082675` | `1.32865633339e-16` |
| `128` | `-1` | `-0.015625` | `8.02863019854e-06` | `0.264043025542` | `0.122455744138` | `0.00332867885537` | `0.707585279694` | `6.66133814775e-15` |
| `128` | `-1` | `0.015625` | `8.02852733679e-06` | `0.264046396129` | `-0.1224573621` | `-0.00305676059423` | `0.587779612173` | `0` |
| `256` | `1` | `0` | `2.01258803297e-06` | `0.26403630309` | `-6.05200341348e-15` | `-1.37767631991e-32` | `-0.648231546628` | `-4.44809348544e-16` |
| `256` | `1` | `-0.015625` | `2.01258479283e-06` | `0.26403672778` | `0.122974696296` | `-0.00077678581394` | `-0.588173640765` | `9.99200722163e-15` |
| `256` | `1` | `0.015625` | `2.01259126679e-06` | `0.264035879226` | `-0.122974288284` | `0.000845816069337` | `-0.708130931224` | `8.881784197e-16` |
| `256` | `-1` | `0` | `2.01258803297e-06` | `0.26403630309` | `6.05200343882e-15` | `-1.83388666979e-32` | `0.648231546628` | `-4.44809348544e-16` |
| `256` | `-1` | `-0.015625` | `2.01259126679e-06` | `0.264035879226` | `0.122974288284` | `0.000845816069337` | `0.708130931224` | `8.881784197e-16` |
| `256` | `-1` | `0.015625` | `2.01258479283e-06` | `0.26403672778` | `-0.122974696296` | `-0.00077678581394` | `0.588173640765` | `9.7699626167e-15` |

---

<a id="p517"></a>
## 9. Package 517: Simultaneous Energy-Width and Signed-Degree-Width Turns, Positive-Weight Colour-Belt Strengthening, and Timing Sensitivity

### 9.1 Tier I — Log-Symmetric Profile, Six-Equation Joint-Turn Theorem, Positive Colour Belt, and Four-Time Decoupling (`CLOSURE.md`, `PROFILE.md`, `JOINT.md`, `BELT.md`, `TIMING.md`)

**Theorem 9.1 (Log-Symmetric Dual Orthogonality and Simultaneous Energy-Width and Degree-Width Turns; `CLOSURE.md`, `PROFILE.md`, `JOINT.md`).**
Retaining the open-space ($`\mathbb{R}^3`$) equivariant class ($`m = 1`$, degree `-1`, $`\lvert H_{\mathrm{Hopf}}\rvert = 1`$, independent closure obstruction `CLOSURE.md`), replace the radial transition by the log-symmetric profile $`U(x) = \pi[1 - H(v)]`$ with $`v = (1 + \log x/\log 2)/2`$ on $`x = r/w \in [1/2, 2]`$ ($`R = \kappa w^3, \epsilon = 1/w, s = t/w`$). Under the inner product $`(h, k) = \int_{1/2}^2 x h k\,dx`$, define $`B = x d, F = d' + d/x - l c/x^2, Z = d^2 - l^2/x^2, K = (Z, Z)/4`$, the symmetric linearized radial-tension operator $`\mathcal{J} p = p'' + p'/x - (c^2 - l^2) p / x^2`$ (distinct from the conserved angular momentum $`J = -Q`$), $`G = 2 c F - l Z = c F + \mathcal{J} l`$, and $`H_3 = 4 c F - l Z = 3 c F + \mathcal{J} l`$.
1. *Dual orthogonality and Gram non-degeneracy:* Inversion $`x \mapsto 1/x`$ makes $`\log x \mapsto -\log x`$ odd, forcing BOTH $`(B, F) = 0`$ AND $`(l, F) = 0`$ identically! Hats denote normalization to unit norm and $`h`$ denotes distance to the nearer endpoint. Edge asymptotics ($`\lvert d\rvert/l \asymp h^{-2}, \lvert F\rvert/l \asymp h^{-4}, H_3/F \to 4c`$) prove linear independence of $`(\widehat{B}, \widehat{l}, \widehat{F}, \widehat{H}_3)`$ and $`G \not\equiv 0`$. Define $`A_0`$ in their span with inner products $`(0, 0, 1, \nu)`$ ($`\nu = \pm 1`$), $`A = \widehat{A_0}`$, and six-parameter initial data $`U_\lambda = U + \lambda\widehat{G}`$, $`\Pi_u + i\Pi_\psi = (R/(\rho w^2))(P + i b\widehat{l})`$, $`P = a A + u\widehat{B} + v_1\widehat{l}`$.
2. *Uniform scaled local existence and asymptotic balances:* In rescaled coordinates $`(X_0, s)`$ ($`X_0 = y/w`$), the quasilinear PDE stays uniformly strictly hyperbolic across $`\epsilon = 0`$ on a common interval $`\lvert s\rvert \le s_0 < 1/4`$, yielding smooth dependence on parameters and, for $`I = E/(4\pi^2 R)`$, $`Y = I V'/2`$, and signed degree variance $`M = -(4\pi)^{-1}\int\lvert y - \bar{y}_f\rvert^2 f\,d^2y`$:
```math
w^2 Y'(t) = \|P + t F_\lambda\|^2 + b^2 - K_\lambda + O(\epsilon^2), \qquad w^2 Y''(t) = 2(F_\lambda, P + t F_\lambda) + O(\epsilon^2),
```
```math
M'(0) = (l_\lambda, P) + O(\epsilon^2), \qquad M''(0) = (l_\lambda, F_\lambda) + O(\epsilon^2), \qquad w^2 M'''(t) = (H_{3,\lambda}, P + t F_\lambda) + O(\epsilon^2).
```
3. *Six-equation implicit-function theorem for simultaneous turns:* Set $`I_0=\tfrac12\int_{1/2}^2 x(d^2+l^2/x^2)\,dx`$. Solving the six conditions $`A_\tau Y = 0, A_\tau M' = 0, w^2 B_\tau Y = 0, B_\tau M' = 0`$ (symmetric midpoint averages and divided differences at $`\pm\tau`$) together with fixed budgets $`E/(4\pi^2 w^3) = I_0, Q/(4\pi^2 w^3) = b_0\|l\|`$ ($`a_0 = b_0 = \sqrt{K/2}`$) around $`(\lambda, \kappa, b, a, u, v_1) = (0, 1, b_0, a_0, 0, 0)`$ has an invertible block-triangular Jacobian at $`\epsilon = \tau = 0`$. Thus there exist a fixed small $`T > 0`$ and smooth free solutions for all sufficiently large $`w`$ and small $`0 < \tau < T/2`$ such that:
   - for $`\nu = +1`$, BOTH $`w^2 Y'' > 0`$ and $`w^2 M''' > 0`$ on $`[-T, T]`$, so energy width $`V`$ and signed degree width $`M`$ simultaneously attain a strict maximum at $`-\tau`$ and a strict minimum at $`+\tau`$ (expanding before $`-\tau`$ and after $`+\tau`$), with relative swing $`O(\tau^3/w^4)`$;
   - for $`\nu = -1`$, at the EXACT SAME budgets $`E, Q, J, P, H`$ and turn instants $`\pm\tau`$, $`w^2 Y'' > 0`$ while $`w^2 M''' < 0`$, so $`V`$ passes a maximum while $`M`$ passes a minimum and vice versa.

**Theorem 9.2 (Positive-Weight Colour-Belt Strengthening and Independent Four-Time Sensitivity; `BELT.md`, `TIMING.md`).**
1. *Orientation-cancellation-free colour belt:* Replacing $`f`$ by $`\Phi_\eta(N_3) f`$ and using its own centroid with $`L_\eta=\Phi_\eta(c)l`$ for a smooth even nonnegative weight $`\Phi_\eta`$ constant on $`\lvert c\rvert\le 1-2\eta`$ with a fixed-shape taper, supported on $`\lvert N_3\rvert \le 1 - \eta`$ (strictly away from poles, $`\int_{-1}^1 \Phi_\eta = 2`$) preserves $`(L_\eta, F) = 0`$ by $`x \mapsto 1/x`$ symmetry and converges in all six Jacobian entries and third-derivative forms as $`\eta \downarrow 0`$. For each small fixed $`\eta`$, the implicit-function theorem retunes the data at the same budgets and yields simultaneous turns of $`V`$ and the positive-weight variance $`M_\eta`$ of negatively oriented single-sheet colour filaments, proving the geometric turn is not an artifact of polar folding or opposite-sign cancellation. The thresholds may depend on $`\eta`$. No common preparation for all three variances is asserted.
2. *Four-time decoupling and sensitivity:* Replacing common $`\pm\tau`$ in the six-equation system by sufficiently small times $`t_1 \pm \tau_1`$ for $`Y`$ and $`t_2 \pm \tau_2`$ for $`M'`$ with $`\tau_1,\tau_2>0`$ preserves the exact same invertible Jacobian at zero. Hence all four turn instants vary independently at identical $`E, Q, J, P, H`$ (including arbitrary small relative delays of either sign), with sensitivity at synchrony to the perturbation $`h=A_\tau M'`$ of the second condition at $`h=0`$ given by $`\lvert\partial t_*/\partial h\rvert \asymp w^2/\tau`$, proving that simultaneous turning is prepared rather than enforced by conservation laws.

### 9.2 Tier II — Base-Profile Scope Disclosure and Tables 28–31

**Transparent numerical scope disclosure (`TEST.md`, `REJECTED.md`):** Package `517` explicitly records Package `515` (`745b66347`) as its scientific parent and Package `516` (`8798c15c2`) as its prior control. All tabulated numbers evaluate the analytic base profiles and limiting third-derivative coefficients *before* applying the implicit-function shift (for example, at `w = 512, nu = +1, sign = +1`, the nonzero base residuals `Mp = -7.99329094026e-06` and `W = 0.00314949597868` decay as $`O(w^{-2})`$). Existence of the exact equal-budget simultaneous branches, positive-weight colour-belt strengthening (`BELT.md`), and timing decoupling (`TIMING.md`) are analytical theorems; no PDE time-stepping was run.

Primary JSON certificate (`packet_517/raw/data.json`, `48` quadrature rows + `8` profile rows, `17` mutations rejected) satisfies all six outward-rounded ceilings: `grid_err` $`\le 7.929 \times 10^{-12}`$, `radius_diff` $`\le 0`$, `profile_err` $`\le 1.648 \times 10^{-13}`$, `moment_err` $`\le 1.581 \times 10^{-13}`$, `by_parts_err` $`\le 7.165 \times 10^{-14}`$, and `large_w_res` $`\le 2.635 \times 10^{-4}`$.

**Table 28 (Package 517 — Four-Function Gram Determinant, Tension Norms, and Third-Derivative Coefficients (`profile`)).**

All `8` profile rows (`n = 32, 64, 128, 160`, $`\nu = +1, -1`$), independently reproduced in pure Python stdlib: `det = 0.0073490622363`, `K = 46.8185324537`, `a = 4.8383123325`, `GG = 528.154862287`, matching positive third-derivative coefficients `energy3 = 21.215749883, colour3 = 40.5568045745` for $`\nu = +1`$ and opposite-sign `70.521735339, -134.811932369` for $`\nu = -1`$, with integration-by-parts agreement `by_parts_err` $`\le 7.165 \times 10^{-14}`$.

| `n` | $`\nu`$ | `det` | `K` | `a` | `GG` | `energy3` | `energy3_parts` | `colour3` | `colour3_parts` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `32` | `1` | `0.0073490622363` | `46.8185324537` | `4.8383123325` | `528.154862287` | `21.215749883` | `21.215749883` | `40.5568045745` | `40.5568045745` |
| `32` | `-1` | `0.0073490622363` | `46.8185324537` | `4.8383123325` | `528.154862287` | `70.521735339` | `70.521735339` | `-134.811932369` | `-134.811932369` |
| `64` | `1` | `0.0073490622363` | `46.8185324537` | `4.8383123325` | `528.154862287` | `21.215749883` | `21.215749883` | `40.5568045745` | `40.5568045745` |
| `64` | `-1` | `0.0073490622363` | `46.8185324537` | `4.8383123325` | `528.154862287` | `70.521735339` | `70.521735339` | `-134.811932369` | `-134.811932369` |
| `128` | `1` | `0.0073490622363` | `46.8185324537` | `4.8383123325` | `528.154862287` | `21.215749883` | `21.215749883` | `40.5568045745` | `40.5568045745` |
| `128` | `-1` | `0.0073490622363` | `46.8185324537` | `4.8383123325` | `528.154862287` | `70.521735339` | `70.521735339` | `-134.811932369` | `-134.811932369` |
| `160` | `1` | `0.0073490622363` | `46.8185324537` | `4.8383123325` | `528.154862287` | `21.215749883` | `21.215749883` | `40.5568045745` | `40.5568045745` |
| `160` | `-1` | `0.0073490622363` | `46.8185324537` | `4.8383123325` | `528.154862287` | `70.521735339` | `70.521735339` | `-134.811932369` | `-134.811932369` |

**Table 29 (Package 517 — Base Equal-Sign and Opposite-Sign Preparations: Work, Moments, and Closure Defect (`n = 128`)).**

All `16` finest-grid base rows across $`w = 64, 128, 256, 512`$, $`\nu = \pm 1`$, `sign = ±1`: exact $`Q = 2.99008157398 = -J, \mathrm{degree} = -1, P_z = 0`$, and common $`w \to \infty`$ limiting normalized energy $`I \to I_0 = 6.01547687205`$ (`defect -> I_0 - 2 = 4.01547687205`; at finite `w = 512`, `I = 6.01547687505` and `defect = 4.01547685277` for $`\nu = +1`$).

| `w` | $`\nu`$ | `sign` | `I` | `Q` | `J` | `degree` | `Pz` | `defect` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `64` | `1` | `1` | `6.01548910953` | `2.99008157398` | `-2.99008157398` | `-1` | `1.13077146693e-18` | `4.01547770327` |
| `64` | `1` | `-1` | `6.01548910953` | `2.99008157398` | `-2.99008157398` | `-1` | `1.6735887879e-18` | `4.01547770327` |
| `64` | `-1` | `1` | `6.01548715275` | `2.99008157398` | `-2.99008157398` | `-1` | `1.56859571486e-18` | `4.0154757465` |
| `64` | `-1` | `-1` | `6.01548715275` | `2.99008157398` | `-2.99008157398` | `-1` | `2.15479066797e-18` | `4.0154757465` |
| `128` | `1` | `1` | `6.01547763854` | `2.99008157398` | `-2.99008157398` | `-1` | `8.90846323779e-19` | `4.01547621275` |
| `128` | `1` | `-1` | `6.01547763854` | `2.99008157398` | `-2.99008157398` | `-1` | `8.6917170171e-19` | `4.01547621275` |
| `128` | `-1` | `1` | `6.01547751629` | `2.99008157398` | `-2.99008157398` | `-1` | `7.90638752218e-19` | `4.01547609051` |
| `128` | `-1` | `-1` | `6.01547751629` | `2.99008157398` | `-2.99008157398` | `-1` | `1.02031097463e-18` | `4.01547609051` |
| `256` | `1` | `1` | `6.01547691999` | `2.99008157398` | `-2.99008157398` | `-1` | `3.5348442461e-19` | `4.01547674176` |
| `256` | `1` | `-1` | `6.01547691999` | `2.99008157398` | `-2.99008157398` | `-1` | `4.87179978901e-19` | `4.01547674176` |
| `256` | `-1` | `1` | `6.01547691235` | `2.99008157398` | `-2.99008157398` | `-1` | `4.35251925238e-19` | `4.01547673412` |
| `256` | `-1` | `-1` | `6.01547691235` | `2.99008157398` | `-2.99008157398` | `-1` | `5.1584059338e-19` | `4.01547673412` |
| `512` | `1` | `1` | `6.01547687505` | `2.99008157398` | `-2.99008157398` | `-1` | `1.9523855141e-19` | `4.01547685277` |
| `512` | `1` | `-1` | `6.01547687505` | `2.99008157398` | `-2.99008157398` | `-1` | `2.20813347266e-19` | `4.01547685277` |
| `512` | `-1` | `1` | `6.01547687457` | `2.99008157398` | `-2.99008157398` | `-1` | `2.19576406754e-19` | `4.0154768523` |
| `512` | `-1` | `-1` | `6.01547687457` | `2.99008157398` | `-2.99008157398` | `-1` | `2.52937644404e-19` | `4.0154768523` |

**Table 30 (Package 517 — Base Initial Second Moments and Pre-Implicit-Function Residuals (`n = 128`)).**

All `16` finest-grid rows showing exact $`Y = 0`$ ($`\le 1.581 \times 10^{-13}`$), odd sign reversal of `Mp` under `sign -> -sign`, and clean $`O(w^{-2})`$ decay of base residuals `Mp` (`-7.99329094026e-06` at `w = 512, nu = +1`) and `W` (`0.00314949597868`), satisfying `large_w_res` $`\le 2.635 \times 10^{-4}`$.

| `w` | $`\nu`$ | `sign` | `V` | `M` | `Y` | `Mp` | `W` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `64` | `1` | `1` | `1.07451093965` | `1.05296703644` | `1.57651662255e-13` | `-0.00050993267017` | `0.200713532439` |
| `64` | `1` | `-1` | `1.07451093965` | `1.05296703644` | `-1.57651665475e-13` | `0.00050993267017` | `0.200713532439` |
| `64` | `-1` | `1` | `1.07424276956` | `1.05296703644` | `-1.34614546351e-13` | `-6.4486108314e-05` | `0.168646355925` |
| `64` | `-1` | `-1` | `1.07424276956` | `1.05296703644` | `1.34614544029e-13` | `6.4486108314e-05` | `0.168646355925` |
| `128` | `1` | `1` | `1.07433852332` | `1.05296703644` | `1.58095756778e-13` | `-0.00012779516962` | `0.0503409338409` |
| `128` | `1` | `-1` | `1.07433852332` | `1.05296703644` | `-1.58095757369e-13` | `0.00012779516962` | `0.0503409338409` |
| `128` | `-1` | `1` | `1.07427146101` | `1.05296703644` | `-1.34559031887e-13` | `-1.62783478529e-05` | `0.0423287729307` |
| `128` | `-1` | `-1` | `1.07427146101` | `1.05296703644` | `1.34559031297e-13` | `1.62783478529e-05` | `0.0423287729307` |
| `256` | `1` | `1` | `1.0742953095` | `1.05296703644` | `1.580957582e-13` | `-3.19682896111e-05` | `0.0125954318655` |
| `256` | `1` | `-1` | `1.0742953095` | `1.05296703644` | `-1.58095758454e-13` | `3.19682896111e-05` | `0.0125954318655` |
| `256` | `-1` | `1` | `1.0742785427` | `1.05296703644` | `-1.34559031074e-13` | `-4.07939304593e-06` | `0.0105926770191` |
| `256` | `-1` | `-1` | `1.0742785427` | `1.05296703644` | `1.34559030814e-13` | `4.07939304593e-06` | `0.0105926770191` |
| `512` | `1` | `1` | `1.07428449918` | `1.05296703644` | `1.57651669362e-13` | `-7.99329094026e-06` | `0.00314949597868` |
| `512` | `1` | `-1` | `1.07428449918` | `1.05296703644` | `-1.57651669417e-13` | `7.99329094026e-06` | `0.00314949597868` |
| `512` | `-1` | `1` | `1.0742803074` | `1.05296703644` | `-1.34614541825e-13` | `-1.02046121114e-06` | `0.00264882503827` |
| `512` | `-1` | `-1` | `1.0742803074` | `1.05296703644` | `1.34614541772e-13` | `1.02046121114e-06` | `0.00264882503827` |

**Table 31 (Package 517 — Grid Convergence Across `n = 32, 64, 128` at `w = 512`).**

All `12` rows at `w = 512` confirming `grid_err` $`\le 7.929 \times 10^{-12}`$ between `n = 64` and `n = 128`.

| `n` | `w` | $`\nu`$ | `sign` | `I` | `W` | `Mp` |
|---:|---:|---:|---:|---:|---:|---:|
| `32` | `512` | `1` | `1` | `6.01547687505` | `0.00314949598835` | `-7.99329095125e-06` |
| `32` | `512` | `1` | `-1` | `6.01547687505` | `0.00314949598835` | `7.99329095125e-06` |
| `32` | `512` | `-1` | `1` | `6.01547687457` | `0.00264882504586` | `-1.02046120225e-06` |
| `32` | `512` | `-1` | `-1` | `6.01547687457` | `0.00264882504586` | `1.02046120225e-06` |
| `64` | `512` | `1` | `1` | `6.01547687505` | `0.00314949598539` | `-7.99329095413e-06` |
| `64` | `512` | `1` | `-1` | `6.01547687505` | `0.00314949598539` | `7.99329095413e-06` |
| `64` | `512` | `-1` | `1` | `6.01547687457` | `0.00264882504622` | `-1.02046120044e-06` |
| `64` | `512` | `-1` | `-1` | `6.01547687457` | `0.00264882504622` | `1.02046120044e-06` |
| `128` | `512` | `1` | `1` | `6.01547687505` | `0.00314949597868` | `-7.99329094026e-06` |
| `128` | `512` | `1` | `-1` | `6.01547687505` | `0.00314949597868` | `7.99329094026e-06` |
| `128` | `512` | `-1` | `1` | `6.01547687457` | `0.00264882503827` | `-1.02046121114e-06` |
| `128` | `512` | `-1` | `-1` | `6.01547687457` | `0.00264882503827` | `1.02046121114e-06` |

---

## 10. Cross-Package Synthesis: What Packages `510–517` Establish Together

Across eight consecutive `original local review` sealed packages, a sharp structural portrait emerges for how the unmodified pure-root action $`\mathcal{L}_0 = 1 - \sqrt{D}`$ separates *prepared local recurrence* from *spontaneous self-organization*:

1. **Multi-contact envelope confinement succeeds under split-train preparation, but directional coherence cannot self-assemble at envelope order (§§2–3):** Splitting directional budgets across $`M`$ spots unlocks a conserved frequent-contact energy $`E = \bar{e} - \Gamma W`$ that bounds widths and coherence globally in the $`M \to \infty`$ limit and compresses expanding finite-width profiles over `384` encounters (§2). The doubled-angle law characterizes uniform relative angles over all pairings. It is not necessary for high peaks alone. For identical scalar profiles the harmonic concentration bound applies, while opposite circular polarizations also allow high peaks. In the full PDE the shift symmetry of Theorem 3.2 rules out the measured second harmonic wherever defined. The symmetry-breaking example produces opposite angular accelerations (§3).
2. **Hidden internal geometry controls post-contact evolution even when every pre-contact mechanical tensor matches identically, and near-maximal internal momentum suffices for bulk alignment (§4):** In exact 1+1D planar encounters, longitudinal stress-energy components are blind to internal paths, while transverse stress and oriented area encode the exact holonomy recurrence $`e^{i(\delta_{j+2} - 2\delta_{j+1} + \delta_j)} = e^{-i I_j}`$, causing equal-budget mirror pairs to either halve or amplify their third-contact angle. By contact index 26 the measured absolute leading-edge angles have grown roughly a hundredfold even while near-maximal internal angular momentum enforces $`1 - \mathcal{C}_j \le 8\mathcal{D}/L`$ across the entire contact (§4).
3. **Exact scale and shape rigidity holds on the doubly saturated periodic boundary (§5):** On open $`\mathbb{R}^2 \times S^1_L`$, simultaneous saturation $`E = 8\pi + P, P = (2\pi/L)Q`$ at positive $`Q`$ fixes up to translation, rotation and phase the degree-2 two-centre geometry from $`(P, Q, J)`$ via exact elliptic inversion ($`d = 1`$ excluded). At $`P=1.01 kQ`$ the periodic harmonics give distinct radius ranges at equal budgets. The zero-winding ellipses at $`P=3 kQ`$ in the example permit arbitrarily small minima. The separate open-axis pulse construction also preserves the entire longitudinal work history as the core minimum tends to zero (§5).
4. **In open 3D space without imposed periodicity, Hopf-linked equivariant loops separate energy-infimum localization, core overlap, and simultaneous width reversal into sharply distinct regimes (§§6–9):** Closing the loop into open $`\mathbb{R}^3`$ replaces pre-assigned period $`L`$ with variable circumference $`2\pi\rho`$, giving at fixed radius, charge and degree a sharp limiting lower bound on the closure defect of $`\lvert Q\rvert/(\sqrt{1 + 1/R^2} + 1/R)`$ (§8) and a unique thin-tube infimum $`F_*`$ whose finite-thickness reduction $`\mathcal{I}(\eta) = F_* - 2 A R_* \eta + O(\eta^2)`$ allows opposite initial thickness accelerations at equal budgets with global infimum zero when tube localization is removed (§6). In the thin limit near $`F_*`$, normalized overlap tends to zero ($`\mathcal{O} = O(D_*^{1/3})`$), whereas the prescribed full-overlap layer ($`\mathcal{O} = 1`$) costs $`E \ge Q/w`$ and on smooth intervals gives a common leading $`+t^2`$ increment on $`\lvert t\rvert \le K w`$ (§7). Passing to the large-width connected regime ($`w \gg 1, R = w^3`$) first yields two consecutive energy-width turns against monotonic degree motion (§8), and finally — via log-symmetric dual orthogonality $`(B, F) = (l, F) = 0`$ and a six-equation implicit-function theorem — proves local existence of free smooth solutions whose energy width turns together with the signed degree width or, for separately prepared data, with a positive-weight regular colour-belt variance at $`\pm\tau`$, alongside equal-budget opposite-phase and timing-shifted preparations showing that synchrony is allowed by $`\mathcal{L}_0`$ rather than forced by conservation laws (§9).

---

## 11. Tier III — Unified `21`-Item `OPEN` Ledger Across Packages `510–517`

Every unresolved pure-PDE question recorded in `packet_510..517/OPEN.md` is preserved verbatim in scope and polarity below (`21` open problems, `0` promoted to closed claims).

**Table 32 (Unified `21`-Item `OPEN` Ledger Across Packages `510–517`).**

Complete archive-bound inventory of all `21` open mathematical problems across `packet_510/OPEN.md` through `packet_517/OPEN.md`.

| Open ID | Pkg | Unresolved Pure-PDE Problem | Archive Source | Status |
|---|---|---|---|---|
| `OPEN-510.1` | 510 | Removing spot-to-spot identity, determine what survives non-uniform work shares, spacings, and phases from neighbor to neighbor, testing whether the split-train regime withstands a localized error on one strip without periodic angular replication. | `packet_510/OPEN.md` | OPEN |
| `OPEN-510.2` | 510 | Determine whether the next asymptotic order of the full $`S^2`$ PDE supplies an action driving internal orientations toward the doubled-angle rule (prohibited within the leading envelope PDE). | `packet_510/OPEN.md` | OPEN |
| `OPEN-510.3` | 510 | At fixed finite $`M`$ and nonzero contact width $`\beta > 0`$, determine how long high radial-mode growth stays suppressed, paired with full-map gradient bounds on the same horizon and control of axial escape. | `packet_510/OPEN.md` | OPEN |
| `OPEN-511.1` | 511 | From a non-symmetric start with nonzero per-spot work, derive the first accumulated `M`-contact full-equation contribution to both directional polarization matrices (subtracting single-direction passes) and test simultaneous growth of axis alignment or opposite circular polarization alongside the minimum block peak without work loss across both error signs. | `packet_511/OPEN.md` | OPEN |
| `OPEN-511.2` | 511 | For waves with near-zero initial axis moment $`S_\sigma`$, determine the dynamical origin of the required symmetry-breaking norm fraction $`r`$ outside the symmetric sector across varied small symmetry-breaking initial perturbations (beyond single-instant initial curvature). | `packet_511/OPEN.md` | OPEN |
| `OPEN-512.1` | 512 | Without near-maximal internal angular momentum $`\lvert Q\rvert \approx 2L`$, determine whether free evolution can sustain long-term alignment in the energy-work measure by comparing the length-measure mean cosine against work-weighted strong-contact response along a single history. | `packet_512/OPEN.md` | OPEN |
| `OPEN-512.2` | 512 | Identify an open-space dynamical mechanism producing repeated encounters without a pre-assigned periodic spatial direction (not supplied by planar longitudinal mechanics). | `packet_512/OPEN.md` | OPEN |
| `OPEN-512.3` | 512 | Establish or refute full nonlinear state recurrence at fixed nonzero amplitude $`\epsilon > 0`$ (beyond spectral recurrence of the linearized first-variation operator $`T`$). | `packet_512/OPEN.md` | OPEN |
| `OPEN-513.1` | 513 | At fixed $`L, Q`$ and $`1 < J/Q < 2`$, determine whether two-centre recovery from bounded-region measurements after translation remains stable as $`E - 8\pi - P \to 0`$ and $`P - kQ \to 0`$ without assuming rapid global decay, controlling distant low-amplitude leakage of $`J`$. | `packet_513/OPEN.md` | OPEN |
| `OPEN-513.2` | 513 | Determine what replaces the pre-assigned axial period $`L`$ under free 3D closure without imposed identification (explored for planar equivariant loops in Packages `514–517`, remaining open without equivariance or a planar loop axis). | `packet_513/OPEN.md` | OPEN |
| `OPEN-514.1` | 514 | When internal momentum $`q`$ is supported directly inside the region of nonzero transverse degree $`f`$, determine whether its own transport can sustain the cross-section beyond the internal crossing time as $`E \to F_*`$ and $`w/R \to 0`$, testing compatibility with full-sphere covering and a uniform smooth lifetime. | `packet_514/OPEN.md` | OPEN |
| `OPEN-514.2` | 514 | Determine the exact energy infimum at fixed nonzero relative thickness $`\eta > 0`$ without prescribed layer ordering or fixed cross-sectional shape, and independently investigate the transition from equivariant rotation to a non-planar axis. | `packet_514/OPEN.md` | OPEN |
| `OPEN-515.1` | 515 | Determine whether a uniform smooth-existence lower bound $`c w`$ ($`c > 0`$) holds for the connected loaded-core family as $`w \to 0`$, controlling the polar transition edges where the azimuth coordinate $`\psi`$ degenerates. | `packet_515/OPEN.md` | OPEN |
| `OPEN-515.2` | 515 | Retaining full measure overlap $`\mathcal{O} = 1`$ while releasing the rigid constraint $`\partial_\theta N = e_3 \times N`$ via cross-sectional deformation, determine whether both signs of thickness reaction can occur near zero radial force at identical $`E, Q, J`$ without near-saturated tangential energy flux. | `packet_515/OPEN.md` | OPEN |
| `OPEN-515.3` | 515 | Determine the long-time behavior on horizons large compared to $`w`$ at finite thickness with free ambient exchange, testing whether the full distribution can return and execute a subsequent contraction. | `packet_515/OPEN.md` | OPEN |
| `OPEN-516.1` | 516 | Determine whether two consecutive turning points can occur simultaneously for energy width and preimage geometry (resolved locally in Package `517` for a log-symmetric profile; retaining general profile derivatives and simultaneous major-radius balance remains open). | `packet_516/OPEN.md` | OPEN |
| `OPEN-516.2` | 516 | Determine whether free dynamics after the second energy-width turn can spontaneously re-prepare the turning configuration at comparable amplitude (beyond small intervals shrinking as $`\delta \to 0`$, testing full profile return and frequency locking). | `packet_516/OPEN.md` | OPEN |
| `OPEN-516.3` | 516 | For an arbitrary non-planar loop axis without joint rotational equivariance, determine the exact closure defect replacing the axisymmetric local-conformality and thin-tube bounds. | `packet_516/OPEN.md` | OPEN |
| `OPEN-517.1` | 517 | Determine the finite width $`w`$ and swing amplitude up to which exact solutions of the six-equation simultaneous-turn system remain regular, verifying the perturbed initial data and subsequent time evolution directly beyond base-profile quadratures. | `packet_517/OPEN.md` | OPEN |
| `OPEN-517.2` | 517 | Determine whether a subsequent joint turnaround occurs without re-preparation at identical budgets, and whether free dynamics can restore timing synchrony once lost under small equal-budget detuning. | `packet_517/OPEN.md` | OPEN |
| `OPEN-517.3` | 517 | Characterize the additional obstructions imposed by requiring every individual regular colour filament to reverse synchronously while holding the major radius fixed, and extend the analysis to a non-equivariant non-planar loop axis. | `packet_517/OPEN.md` | OPEN |

---
