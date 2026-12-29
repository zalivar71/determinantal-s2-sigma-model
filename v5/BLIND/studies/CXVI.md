# Study CXVI

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. Local notation, section and equation numbers belong to this study. Verify the action and the exterior in each argument. The common starting point is [A–C](../base/CORE.md). References to original tables and computations describe the source edition. A missing line is marked below.

## 1. Model Setup, Provenance, and Epistemological Framework

### 1.1 Unmodified Pure-Root Action, Dynamical Regimes, and Limit Hierarchy

We study smooth classical maps $`N : \mathcal{M} \to S^2 \subset \mathbb{R}^3`$ ($`\lvert N\rvert = 1`$) on open four-dimensional Minkowski spacetime $`(\mathbb{R}^{1,3}, \eta)`$, $`\eta = \mathrm{diag}(-1, 1, 1, 1)`$, governed exclusively by the unmodified, potential-free determinantal pure-root action at $`\alpha = 0`$:

```math
\mathcal{L}_0(N, \partial N) = 1 - \sqrt{D}, \qquad D = -\det(g_{\mu\nu}) > 0, \qquad g_{\mu\nu} = \eta_{\mu\nu} + \partial_\mu N \cdot \partial_\nu N.
```

Write $`V = N_t`$ and $`X = G = (\partial_i N)_{i=1}^3`$ with tangent vectors as columns on $`T_N S^2`$. On the two-dimensional tangent plane, $`C = I + X X^\top`$, $`M = C - V V^\top \succ 0`$, $`d = \sqrt{\det M} = \sqrt{D}`$, $`\Lambda = d M^{-1}`$ ($`\det\Lambda = 1`$, $`b = \mathrm{tr}\,\Lambda - 2 \ge 0`$), canonical momentum $`\Pi = \Lambda V`$, $`N_t = C\Pi/H`$, energy density above vacuum $`e = H - 1 = d - 1 + V\cdot\Pi`$ with $`H^2 = \det C + \lvert\Pi\rvert^2 + \lvert S\rvert^2`$ and $`D = (\det C / H)^2`$, energy-momentum flux $`S = -X^\top\Pi`$, and spatial stress tensor $`T_{ij} = G_i\cdot\Lambda G_j + (1 - d)\delta_{ij}`$ ($`T_{ii} = 1 + [S_i^2 - \det(I + \sum_{j\neq i} X_j X_j^\top)]/H`$ in orthonormal axes). Exact spacetime translation invariance gives $`\partial_t e + \mathrm{div}\,S = 0`$ and $`\partial_t S + \mathrm{div}\,T = 0`$, with pointwise bounds $`\lvert S\rvert \le e`$ and $`-e I \le T \le e I`$. Independently, $`g(\zeta,\zeta)\le0`$ implies $`\eta(\zeta,\zeta)\le0`$ since the added term is $`\lvert dN(\zeta)\rvert^2`$. Packages `518–525` investigate four tightly coupled open-space three-dimensional frontiers of this single unmodified action:

1. **Balanced-stress tubes, free two-layer encounters, and active-rotor currents (§§2–4, Packages `518–520`):** Initial stress-trace sign control and local reversal at zero radial force across rank-1 and rank-2 angular-moment classes (§2); free counterpropagating passage of finite linked tubes with signed lateral impulse and early curved-slice flat-model departure (§3); and exact directional jet admissibility, sharp available-flux ceilings, repeat velocity-rotation bounds, and dipole-tail surface obstructions over the uniform equatorial rotor (§4).
2. **Counteroriented area regeneration and label-free work-quantile return costs (§§5–6, Packages `521–522`):** Complete contact erasure of oriented area followed by finite-horizon repeated turnarounds and curvature-driven radial desynchronization on finite annuli (§5); label-free moving work-quantile cuts, global small-data last-encounter theorems, equal-energy opposite-acceleration radial counterpairs, and full disclosure of strong-amplitude origin-focusing refusals (§6).
3. **Axis-free compression envelopes and unidentified moving-window work ceilings (§§7–8, Packages `523–524`):** Upper-envelope axis rotation, causal moving-plane stress history and Radon exit tomography contrasted with a two-compression single-overlap counterexample (§7); and target-field virial bounds on the total mean work of arbitrary disjoint unidentified moving regions, speed-independent transverse-gradient bounds, and sharp lateral-gradient / traction-moment counterexamples (§8).
4. **Exterior plane-transport regeneration and storage balances (§9, Package `525`):** Exact Radon plane-transport retarded formulas under initial exterior silence, nonnegative exterior storage remainder $`C`$ coupling interior gain to incoming plane square, bidirectional radial controls separating flux sign from exterior regeneration, and first-angular-order dipole storage at vanishing sphere trace (§9).

**Symbol-disambiguation notice:** Local symbols reused across sections follow each section's explicit local definitions (e.g., $`b`$ denotes target-frame velocity amplitude in §2, rotor parameter $`\sqrt{1-a^2}`$ in §4, cut offset in §§6–7, and trace excess $`\mathrm{tr}\,\Lambda - 2`$ in §§6–8; $`h`$ denotes $`1+e`$ in §§2–3, cut stress integral $`\int T_{nn}\,dA`$ in §§6–7, and LP cost ratio $`(W-g_X)/e`$ in §8; $`\eta`$ denotes the flat-profile amplitude parameter in §5 and dipole source coefficient in §9 while the action parameter remains strictly $`\alpha = 0`$ throughout; $`U`$ denotes static trace cost in §2, normalized left-half area in §5, and combined interior-plus-exterior balance $`E_R + C`$ in §9).

### 1.2 Sealed Provenance, Curated Archive, and Two-Tier Verification Scope

Source citations refer to the full sealed packages. For strict single-provenance lightweight Markdown-only archival and zero-leak hygiene, `PAPER_CXVI_PRIMARY_INPUTS.zip` omits the `40` workflow/table notes (`FREEZE.md`, `PLAN.md`, `README.md`, `REPRO.md`, `TABLES.md`), `8` `INPUTS.sha256`, `8` `source table`, `34` primary repository `science/*` scripts (`4` each in `518, 519, 520, 521, 524, 525`; `5` each in `522, 523`), `1` archived initial Python script text (`524/raw/first.txt`, omitted for strict zero-`U+0040` matrix-operator hygiene while its rejected JSON output `524/raw/failed.json` is archived verbatim), and `12` derivation `.md` files carrying internal relative repository cross-links (`518/BALANCE.md`; `519/DATA.md`; `522/CUT.md`; `523/AXES.md, CAUSE.md, SHELLS.md, TRACE.md`; `524/BALANCE.md`; `525/PLANES.md, PULSE.md`) or a Russian ordinal homonym of an internal filter token (`520/RETURN.md`; `521/LAW.md`). All `165` primary `SHA256SUMS` digests remain verbatim inside the bundled `packet_518..525/SHA256SUMS` seals and the exact disjoint partition (`62 + 103 = 165`) in `manifest.json`, and all pure-PDE setups, theorems, proof sketches, preregistration/self-correction records, archived refusals, and `32` open problems are reproduced cleanly in Sections 2–11.

This monograph is the series' twentieth **eight-package** consolidation, uniting eight consecutive `original local review` sealed primary packages forming an unbroken parent chain from Paper CXV (`Package 517`, `aee35c1b2`):

- **Package 518** (`packet_518/`, `original local review`, sealed commit `441c04829c66a0a8ecffc6030474e2851cab978a`, preregistration `e6b5e633df0d7eac864c733f078156b4058e1647`, stages `036995972`, `e87b71f10`, `4bdf206e3`, `0e802c597`, `16a7db982`, scientific parent `aee35c1b20e40a7865fad3c30e75b9a82e2b917e`),
- **Package 519** (`packet_519/`, `original local review`, sealed commit `edf3a658449120f661dd43a8e4fe070214fd99fe`, preregistration `87630a83051ec6445f4f85bbafa648c52a48e136`, stages `2b873e39e`, `237101adc`, scientific parent `441c04829c66a0a8ecffc6030474e2851cab978a`),
- **Package 520** (`packet_520/`, `original local review`, sealed commit `ceb0113970a0820644c45fdc5d9cc19b914ea7be`, preregistration `bb9496f256b1dda7bfe91ee6b1ebf9ea45da5507`, stage `de65dcd01`, scientific parent `edf3a658449120f661dd43a8e4fe070214fd99fe`),
- **Package 521** (`packet_521/`, `original local review`, sealed commit `48c9ce65ad0407792de9bd1ddd1c51d894a2235e`, preregistration `e4db989a408ebd363f529ee4c453044cfa089eca`, stage `a9b78cabb`, scientific parent `ceb0113970a0820644c45fdc5d9cc19b914ea7be`),
- **Package 522** (`packet_522/`, `original local review`, sealed commit `232ecf68512523cd502be37bfb2bb140db9e72e3`, preregistration `50bbe0041462407938e6791c7342da889dcb5d69`, stages `96804999e`, `4557701b0`, `4c2fffcc2`, scientific parent `48c9ce65ad0407792de9bd1ddd1c51d894a2235e`),
- **Package 523** (`packet_523/`, `original local review`, sealed commit `1638b97eb8ace97a576fd51be1c5a3e85ec3496f`, preregistration `7b6822bc5dd5d75aa6b2b45cad0b99fbabbc5b78`, stages `9e57fa00a`, `ca97d8d9d`, scientific parent `232ecf68512523cd502be37bfb2bb140db9e72e3`),
- **Package 524** (`packet_524/`, `original local review`, sealed commit `41d0b1c528c3b458fd5a0bd06a784ce9bcfe6738`, preregistration `5d10f7905f2fcd52454d2f416b53aa8a8191c1f2`, stages `147d79133`, `bd61950ac`, scientific parent `1638b97eb8ace97a576fd51be1c5a3e85ec3496f`),
- **Package 525** (`packet_525/`, `original local review`, sealed commit `9dd98b4a7d60ee33e95b15e1590999af4e4f7a6f`, preregistration `b310287b8bd354041e04d2284f4f97525a88d74c`, stages `3f37280e3`, `d40c3ff5e`, scientific parent `41d0b1c528c3b458fd5a0bd06a784ce9bcfe6738`).

The accompanying archive `PAPER_CXVI_PRIMARY_INPUTS.zip` is a deterministic **curated primary-evidence subset** bundling **62 of 165** source `SHA256SUMS` entries (`47` clean verbatim pure-PDE `.md` files — including all `8` `OPEN.md`, all `8` `REJECTED.md`, and `31` derivation, correction, refusal, and test notes — plus all `15` clean verbatim raw JSON certificates across `packet_518..525/raw/*.json`, including every archived failed/refused run), together with all `8` verbatim `SHA256SUMS` manifests and root `manifest.json` (`71` ZIP members total, fixed UTC timestamp `2026-12-22 00:00:00`, `extra_len=0`, zero macOS resource forks, zero staging placeholders).

**Honest scope of independent recomputation vs. primary-archive audit (`verify_paper_cxvi.py`):**

- **Recomputed independently from scratch in pure Python stdlib:**
  - *Package 518:* Pure-stdlib Gauss–Legendre (`n = 24, 48, 96`) recomputation of the outer-layer profile constant $`B_0 = 8.10397274146`$ and integration-by-parts identity `parts`, exact algebraic verification of $`Q = 2\sqrt{2}`$, all `448` rows across `offplan`, `plan`, and `outer` (`trace = inside + shell = (motion - static)/d^4 = W + mean*force/d^4`, `plus / minus`, asymptotic limits), and exact reproduction of all `22` rejected comparison pairs (`4` `offplan`, `18` `plan`) and `0` `outer` failures.
  - *Package 519:* Pure-stdlib Simpson quadrature recomputation of $`P = 3.23381650806`$ and $`m = (2\pi/10)^2 = 0.394784176044`$, exact closed-form lateral impulses $`I_\sigma = -(\sigma(2\pi)^2 + P^2)/(2P)`$, flat timing milestones (`entry = 2, middle = 13.616908254, exit = 25.2338165081`), Simpson integration of curved `R_accel`, and exact post-hoc central-slice shift $`(-12 + I_\sigma/2)/R`$, alongside exhaustive audits of all `16` full PDE runs (`1,808` rows).
  - *Package 520:* Complete 100% pure-stdlib recomputation from scratch of all `256` deterministic 3+1 jets (`D`, `ref`, `direct`, `matrix`, `identity`, `gap`, `cone`), exact feasibility/exclusion margins (`bad = 1/16`), all `4` `weak` and `8` `strong` aligned rotor jets, and all `8` Gauss–Legendre dipole surface rows (`n = 16, 32; R = 4, 8, 16, 32`).
  - *Package 521:* Exact pure-stdlib recomputation of $`\pi/\sqrt{1-\eta^2} = 13\pi/5 = 8.16814089933`$, contact velocity `-24/13 = -1.84615384615`, all `36` `quad` model targets and `41` `limit` trajectory rows, exact closure identity $`P^2 = 4 U(\eta^2 - l^2 U)`$, and all `3` curvature-desynchronization `split` rows ($`M = 10^4, 10^6, 10^8`$), alongside exhaustive audits of all `6` full pure-root straight-geometry evolutions (`246` rows, `O(k^2)` ratio `4.04194271915`).
  - *Package 522:* Pure-stdlib Simpson quadrature recomputation of analytic initial energies `input_E` and initial opposite median accelerations for both Profile A ($`T_{nn} = -e`$) and Profile B ($`T_{nn} = e/(1+e)`$) across both `early` (`a = 0.001`) and `weak` (`a = 0.00001`), alongside exhaustive audits of all `6` archived `refused` failures, all `8` `early` runs (`136` rows), and all `8` `weak` runs (`520` rows).
  - *Package 523:* Pure-stdlib Simpson quadrature recomputation of $`J`$, $`E = 4\pi J = 34.9422583057`$, exact analytic gap bound at `R = 16`, all `15` `shells[2]` (`n = 256`) rows (`direct`, `prediction`, `independent`, `control`), and all `3` skew-line `turn` rows (`exact = 25 / L(0.5)^3 = 0.00318414494638`), alongside exhaustive audits of all `4` `shells` and `4` `exit` tomography grids.
  - *Package 524:* Complete 100% pure-stdlib recomputation from scratch of all `256` deterministic 3+1 jets, the exact greedy fractional-share LP dual (`relaxation`: `work = upper = 77.8686454726`, `error = 0`), and all `4` moving-cylinder and periodic-train Simpson grids (`n = 128, 256, 512`), plus verification of the archived `packet_524/raw/failed.json` first-run coding errors.
  - *Package 525:* Pure-stdlib recomputation from scratch of `shoulder`, 60-step bisection `root()` (`-0.0822107065123`), `late(10, 2048, 0)` and `late(12, 2048, 0)`, and `dipole(x, 2048, 0)` (both root and peak), plus exact SHA-256 and payload-prefix verification of archived `packet_525/raw/first.json` (`495f81ef58c66b4f16a76eadef2c0a3296ca94921a56453063459cf8dbdb721a`) against the first `4` grids of `packet_525/raw/data.json`.
- **Audited directly against archived `raw/*.json`:** Nonlinear root-finding two-dimensional radial/angular quadratures (`448` rows) in Package `518`; fourth-order RK4 curved central-slice PDE evolutions (`16` runs) in Package `519`; sixth-order finite-difference RK4 straight-geometry pure-root evolutions (`6` runs) in Package `521`; fourth-order RK4 direct and regularized `w = r u` radial PDE evolutions (`22` runs across `refused`, `early`, `weak`) in Package `522`; and two-dimensional space-time Simpson moving-plane integrals across `4` grids in Package `523`.

> [Line omitted in this extract.]

---

<a id="p518"></a>
## 2. Package 518: Balanced-Stress Tube Reversals, Moment-Rank Separation, and Concentric-Series Self-Correction

### 2.1 Tier I — Exact Stress-Trace Split, Two-Moment Rank, Displaced-Ring Reversal, and Gap-Free Connection (`BALANCE.md`, `TUBE.md`, `SIGN.md`, `CHANGE.md`, `JOIN.md`)

In cylindrical coordinates $`(\rho, \phi, z)`$ on $`\mathbb{R}^3`$ with smooth compact initial support away from the axis ($`D > 0`$), let $`\bar\rho = E^{-1}\int \rho e\,dV_3`$, $`V = \mathrm{Var}_e\rho + \mathrm{Var}_e z`$, $`K_3 = e_3 \times N`$, $`q = \Pi\cdot K_3`$, $`Q = \int q\,dV_3`$, $`J_z = \int \rho S_\phi\,dV_3`$, and $`A = 3 + 2\lvert X\rvert^2 + \lvert\mathcal{B}\rvert^2`$ ($`h_0 = \sqrt{\det C}`$, $`h = 1 + e`$).

**Theorem 2.1 (Exact Stress-Trace Decomposition, Two-Moment Rank, and Zero-Force Width Acceleration; `BALANCE.md`, `TUBE.md`, `SIGN.md`).**
1. *Exact pointwise trace decomposition and rejection of universal $`\gamma \ge 1/2`$:* The spatial stress trace obeys
```math
\mathrm{tr}\,T = 3 + \frac{\lvert S\rvert^2 - A}{h} = -\underbrace{\left(\frac{A}{h_0} - 3\right)}_{U} + \underbrace{\frac{\lvert S\rvert^2}{h} + \frac{\gamma}{h}(\lvert\Pi\rvert^2 + \lvert S\rvert^2)}_{B}, \qquad \gamma = \frac{A}{h_0(h + h_0)} \ge \frac{h_0}{h + h_0},
```
with $`U \ge h_0 - 1 \ge 0`$ and $`B \ge 0`$. The preliminary universal lower bound $`\gamma \ge 1/2`$ is **false**: on an equatorial plateau with $`X = 0`$ and $`\Pi \parallel K_3`$, $`B = 3(h - 1)/h < \lvert\Pi\rvert^2/(2h)`$ whenever $`h > 5`$ ($`D = h^{-2} > 0`$). For arbitrary compact support $`\mathcal{T}`$, Cauchy–Schwarz bounds $`\int B`$ from below by both the separated sum $`Q^2/\int_{\mathcal{T}} h\lvert K_3\rvert^2/\gamma + J_z^2/\int_{\mathcal{T}} h\rho^2/(1+\gamma)`$ and the joint quadratic form $`(c_1 Q + c_2 J_z)^2 \le \int B \int_{\mathcal{T}} h \lvert M_x^{-1/2}(c_1 a_1 + c_2 a_2)\rvert^2`$ ($`M_x = \gamma I + (1+\gamma) X X^\top, a_1 = K_3, a_2 = -\rho X_\phi`$). A term with zero denominator in the separated bound is omitted, since its numerator then vanishes.
2. *Exact zero-force width acceleration and symmetry-class rank:* Conservation yields $`\mathcal{F} = E\bar\rho'' = \int (T_{\phi\phi}/\rho)\,dV_3`$ and $`W_2 := E V''/2 = \int \mathrm{tr}\,T - \bar\rho\,\mathcal{F} - E[(\bar\rho')^2 + (\bar z')^2]`$, so at resting centers with $`\mathcal{F} = 0`$, the sign of $`V''`$ is determined solely by comparing $`\int B`$ against $`\int U`$. In rotationally equivariant class (a) ($`N = R_3(\phi) n`$), $`a_2 = -a_1`$ enforces $`J_z = -Q`$ (rank `1`, yielding `2` independent continuous scalar Noether budgets with $`E`$). In modulated class (b) ($`\psi = \phi + \beta\sin(3\phi)/3`$ on the charge ring, $`\beta = d^3/2`$), $`(Q, J_z)`$ attains rank `2` (`3` independent scalar budgets with $`E`$) even when numerical equality $`J_z = -Q`$ is preserved for direct comparison.
3. *Concentric obstruction and displaced-ring realization of all three signs:* With $`C_0 = 4\pi^2`$, $`q_0 = Q/C_0 = 2\sqrt{2}`$, $`E/C_0 = 6 + d^4`$, $`J_z = -Q`$, $`\mathbf{P} = 0`$, degree `-1` core at scale $`s = d^6/16`$, charge-carrying equatorial plateau centered at $`R_2 = R - \delta d^4`$ ($`0 \le \delta < 1/2`$), and neutral outer polar shell on $`1 < r/(\lambda d) < 2`$ ($`a = c\sqrt{1-k}, b = \pm c\sqrt{k}, 1/8 \le k \le 1/2`$), setting $`R = 1 + \xi d^4`$ yields
```math
\frac{E/C_0 - 6}{d^4} = 2\delta + \frac{c^2}{2} + O(d^2), \qquad
\frac{\mathcal{F}}{C_0 d^4} = -5(\xi - \delta) + \frac{c^2(2k-1)}{2} + O(d^2), \qquad
\frac{W_2}{C_0 d^4} = -2\delta + c^2 k + O(d^2).
```
Enforcing $`E/C_0 = 6 + d^4`$ and $`\mathcal{F} = 0`$ gives $`c = c_* + O(d^2)`$, $`c_* = \sqrt{2(1-2\delta)}`$, $`\xi = \delta + (1-2\delta)(2k-1)/5 + O(d^2)`$, and $`W_2/(C_0 d^4) = -2\delta + 2(1-2\delta)k + O(d^2)`$. In the concentric case $`\delta = 0`$, the inner term $`-R F'(R)`$ cancels the negative outer pressure, forcing $`W_2/(C_0 d^4) = 2 k + O(d^2) > 0`$ for $`1/8\le k\le 1/2`$ at sufficiently small $`d>0`$ (refuting the preliminary `k = 1/4` sign-change prediction). At $`\delta = 1/5`$, both classes (a) and (b) attain strictly negative (limiting normalized value $`-1/4`$ at $`k = 1/8`$), strictly positive (limiting normalized value $`+1/5`$ at $`k = 1/2`$), and exact zero ($`k_d = 1/3 + O(d^2)`$) width acceleration at identical conserved budgets $`(E, Q, J_z, \mathbf{P}, H)`$, while $`\bar\rho`$ and $`V`$ remain independently variable via $`(k, \lambda)`$.

**Theorem 2.2 (Local Free-Evolution Acceleration Reversal and Gap-Free Connected Preparation; `CHANGE.md`, `JOIN.md`).**
1. *First time derivative at zero acceleration:* At the $`\delta = 1/5`$ zero-acceleration root $`k = k_d`$, time-reversal symmetry annihilates the inner-core stress derivatives, while covariant Hamiltonian evolution of the neutral outer polar shell yields
```math
W_2'(0) = \int \left[\partial_t(T_{\rho\rho} + T_{zz}) + \frac{\rho - \bar\rho}{\rho} \partial_t T_{\phi\phi}\right] dV_3, \qquad \frac{W_2'(0)}{C_0 d^3} = \frac{2 a b B_0}{\lambda} + O(d),
```
where $`B_0 = \|U_0'' + U_0'/x\|_{x\,dx} > 0`$. Flipping the sign of $`b`$ reverses $`W_2'(0)`$ at identical initial $`N, e, W_2(0) = 0`$ and conserved budgets.
2. *Local smooth-time width turnaround:* Fix sufficiently small $`d > 0`$ and a smooth local existence interval where the layers remain causally separated. For $`b < 0`$ and $`k = k_d + \varepsilon`$ ($`\varepsilon > 0`$ small, re-enforcing $`E`$ and $`\mathcal{F} = 0`$), the implicit function theorem produces a simple zero of $`W_2(t)`$ at $`t_c = -(\partial_k W_2(0, k_d)/W_2'(0, k_d))\varepsilon + O_d(\varepsilon^2) > 0`$ and a strict maximum of $`V(t)`$ (expansion turning into compression) at $`2 t_c + O_d(\varepsilon^2)`$; conversely $`b > 0, k = k_d - \varepsilon`$ reverses compression into expansion. Neither periodicity nor simultaneous geometric reversal of the linked core alone is claimed.
3. *Removal of silent gaps (`JOIN.md`):* Smoothly extending the outer polar angle inward with compensated momentum preserving $`V'(0) = 0`$ and bridging the vacuum gaps by narrow north-hemisphere static strips with non-collinear phase gradients and zero added momentum produces a single connected active support preserving all conserved budgets, symmetry classes, strict signs, and the local-time turnaround.

### 2.2 Tier II — Pre-Run Corrections, Archived Grid Refusals, and Tables 1–5

**Transparent preregistration & grid-refusal disclosure (`OFFSET.md`, `ANGLES.md`, `TEST.md`):** Before any numerical run, two preliminary bounds were refuted analytically (`e87b71f10`, `4bdf206e3`): the universal $`\gamma \ge 1/2`$ lower bound and concentric sign reversal at $`k = 1/4`$; the displaced-ring branch $`\delta = 1/5`$ was registered in `OFFSET.md` prior to computation. In the first numerical run (`raw/offplan.json`), a coding bug produced angular node counts `8, 16, 32` instead of the planned `8, 12, 16`, and `4/56` pairs still exceeded the `1e-8` tolerance (`offplan_grid` $`\le 3.783 \times 10^{-7}`$). Restoring the exact planned schedule (`raw/plan.json`) resulted in `18/56` grid failures (`plan_grid` $`\le 1.417 \times 10^{-5}`$). Because $`\rho`$ varies by up to `75%` across the wide outer layer while inner disks have width $`\le 6s`$, `ANGLES.md` registered an outer-layer-only angular refinement (`32, 48` nodes in $`\theta`$ at `n = 48, 96`; `raw/outer.json`), which passed `0/56` failures with `outer_grid` $`\le 8.784 \times 10^{-10}`$, `outer_radius` $`\le 0`$ (exact zero), `outer_moment` $`\le 4.441 \times 10^{-16}`$, `outer_roots` $`\le 1.122 \times 10^{-11}`$, `outer_stress` $`\le 7.256 \times 10^{-12}`$, `outer_parts` $`\le 2.051 \times 10^{-11}`$, and `outer_vs_offplan` $`\le 1.531 \times 10^{-11}`$. Two `outer` rows (`d = 0.1, delta = 0, k = 0.5`, classes `a` and `b`) terminated with solver `status = 5` at residuals below `6.56e-12` (well under `1e-8`); the sign-changing $`\delta = 1/5`$ branch has `status = 1` throughout. All `18` primary audit mutations were rejected.

**Table 1 (Package 518 — Series-Level Grid Convergence, Verification Metrics, and Archived Failures (`offplan`, `plan`, `outer`)).**

Aggregate verification ceilings across the three archived quadrature series (`offplan`: incorrect angular schedule `8, 16, 32`, `4/56` failed pairs; `plan`: preregistered `8, 12, 16`, `18/56` failed pairs; `outer`: outer-layer angular refinement `32, 48` at `n = 48, 96`, `0/56` failed pairs). Cross-comparison between `outer` and `offplan` at `n = 96` agrees to `1.53027994957e-11` (`outer_vs_offplan` $`\le 1.531 \times 10^{-11}`$). `stagnant` counts rows returning solver `status = 5` with residuals below `6.56e-12`.

| `series` | `rows` | `grid` | `failed` | `radius` | `moment` | `roots` | `stress` | `parts` | `limit` | `amp` | `stagnant` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `offplan` | `168` | `3.78209913345e-07` | `4` | `0` | `4.4408920985e-16` | `1.12125864149e-11` | `7.45109515864e-12` | `2.05038709379e-11` | `0.0540396092441` | `0.0206752279565` | `2` |
| `plan` | `168` | `1.41694410475e-05` | `18` | `0` | `4.4408920985e-16` | `9.26007991294e-12` | `7.45109515864e-12` | `2.05038709379e-11` | `0.0540396092441` | `0.0206752279565` | `4` |
| `outer` | `112` | `8.78340600704e-10` | `0` | `0` | `4.4408920985e-16` | `1.12125864149e-11` | `7.25587637622e-12` | `2.05038709379e-11` | `0.0540395294006` | `0.0206752219558` | `2` |

**Table 2 (Package 518 — Accepted `outer` Fine Grid (`n = 96`) Parameters, Conserved Budgets, and Transverse Dimensions).**

All `56` fine-grid configurations (`d in {1/4, 1/6, 1/8, 1/10}`, symmetry classes `a` with $`\beta = 0`$ and `b` with $`\beta = d^3/2`$, charge-ring inward displacement $`\delta \in \{0, 0.2\}`$, outer-layer width scale $`\lambda \in \{1, 1.5\}`$, kinetic mixture $`k`$). Every row matches $`Q/C_0 = 2\sqrt{2} = 2.82842712475`$, $`J_z/C_0 = -2.82842712475`$, and $`E/C_0 = 6 + d^4`$ (`6.00390625`, `6.00077160494`, `6.00024414062`, `6.0001`).

| $`d`$ | `case` | $`\delta`$ | $`\lambda`$ | $`k`$ | `shift` | `c` | `E` | `Q` | `J` | `mean` | `V` |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.25` | `a` | `0` | `1` | `0.125` | `-0.13820966886` | `1.37489452903` | `6.00390625` | `2.82842712475` | `-2.82842712475` | `0.999492057417` | `9.00836212641e-05` |
| `0.25` | `a` | `0` | `1` | `0.5` | `0.010455191016` | `1.34636691869` | `6.00390625` | `2.82842712475` | `-2.82842712475` | `1.00003856344` | `9.02859911301e-05` |
| `0.25` | `a` | `0` | `1.5` | `0.125` | `-0.12133666697` | `1.34990250577` | `6.00390625` | `2.82842712475` | `-2.82842712475` | `0.999593277911` | `0.000203093650062` |
| `0.25` | `b` | `0` | `1` | `0.125` | `-0.137288472026` | `1.37193922997` | `6.00390625` | `2.82842712475` | `-2.82842712475` | `0.999495524078` | `8.9706440864e-05` |
| `0.25` | `b` | `0` | `1` | `0.5` | `0.0107835058807` | `1.34350636895` | `6.00390625` | `2.82842712475` | `-2.82842712475` | `1.0000398525` | `8.99079812883e-05` |
| `0.25` | `b` | `0` | `1.5` | `0.125` | `-0.120479969288` | `1.34703957761` | `6.00390625` | `2.82842712475` | `-2.82842712475` | `0.999596344501` | `0.000202243284238` |
| `0.25` | `a` | `0.2` | `1` | `0.125` | `0.116630205925` | `1.03303367439` | `6.00390625` | `2.82842712475` | `-2.82842712475` | `0.999953324045` | `5.1615618044e-05` |
| `0.25` | `a` | `0.2` | `1` | `0.5` | `0.203230835797` | `1.01423404838` | `6.00390625` | `2.82842712475` | `-2.82842712475` | `1.00027186596` | `5.17116672658e-05` |
| `0.25` | `a` | `0.2` | `1.5` | `0.125` | `0.126595768986` | `1.01733534736` | `6.00390625` | `2.82842712475` | `-2.82842712475` | `1.00001241125` | `0.000116192150621` |
| `0.25` | `a` | `0.2` | `1` | `0.474405006232` | `0.197606489471` | `1.01518592179` | `6.00390625` | `2.82842712475` | `-2.82842712475` | `1.00025118226` | `5.17058995161e-05` |
| `0.25` | `b` | `0.2` | `1` | `0.125` | `0.117558914305` | `1.02918306025` | `6.00390625` | `2.82842712475` | `-2.82842712475` | `0.999956817374` | `5.12382519798e-05` |
| `0.25` | `b` | `0.2` | `1` | `0.5` | `0.203542855703` | `1.01047929105` | `6.00390625` | `2.82842712475` | `-2.82842712475` | `1.00027309213` | `5.13336085121e-05` |
| `0.25` | `b` | `0.2` | `1.5` | `0.125` | `0.127454988747` | `1.01357372723` | `6.00390625` | `2.82842712475` | `-2.82842712475` | `1.0000154852` | `0.000115341386243` |
| `0.25` | `b` | `0.2` | `1` | `0.477988348676` | `0.198741616418` | `1.01129254362` | `6.00390625` | `2.82842712475` | `-2.82842712475` | `1.00025543537` | `5.13286864076e-05` |
| `0.166666666667` | `a` | `0` | `1` | `0.125` | `-0.144949330731` | `1.3978394742` | `6.00077160494` | `2.82842712475` | `-2.82842712475` | `0.999891169544` | `8.22558397429e-06` |
| `0.166666666667` | `a` | `0` | `1` | `0.5` | `0.00486285025426` | `1.38447650867` | `6.00077160494` | `2.82842712475` | `-2.82842712475` | `1.00000366043` | `8.23111572524e-06` |
| `0.166666666667` | `a` | `0` | `1.5` | `0.125` | `-0.140025045802` | `1.38770578702` | `6.00077160494` | `2.82842712475` | `-2.82842712475` | `0.999898601122` | `1.85171704034e-05` |
| `0.166666666667` | `b` | `0` | `1` | `0.125` | `-0.14452557088` | `1.3965728032` | `6.00077160494` | `2.82842712475` | `-2.82842712475` | `0.999891491164` | `8.21086445947e-06` |
| `0.166666666667` | `b` | `0` | `1` | `0.5` | `0.00502298890432` | `1.38323018793` | `6.00077160494` | `2.82842712475` | `-2.82842712475` | `1.00000378412` | `8.21638597273e-06` |
| `0.166666666667` | `b` | `0` | `1.5` | `0.125` | `-0.139609086684` | `1.38645664466` | `6.00077160494` | `2.82842712475` | `-2.82842712475` | `0.999898910223` | `1.84840344111e-05` |
| `0.166666666667` | `a` | `0.2` | `1` | `0.125` | `0.112887216044` | `1.06880111149` | `6.00077160494` | `2.82842712475` | `-2.82842712475` | `0.99998600854` | `4.83985147197e-06` |
| `0.166666666667` | `a` | `0.2` | `1` | `0.5` | `0.201520003102` | `1.06005089375` | `6.00077160494` | `2.82842712475` | `-2.82842712475` | `1.00005256643` | `4.84267809615e-06` |
| `0.166666666667` | `a` | `0.2` | `1.5` | `0.125` | `0.11591703958` | `1.06254294222` | `6.00077160494` | `2.82842712475` | `-2.82842712475` | `0.99999048067` | `1.08886852757e-05` |
| `0.166666666667` | `a` | `0.2` | `1` | `0.387359874587` | `0.175335778288` | `1.06218674645` | `6.00077160494` | `2.82842712475` | `-2.82842712475` | `1.00003290392` | `4.84184999922e-06` |
| `0.166666666667` | `b` | `0.2` | `1` | `0.125` | `0.113312482899` | `1.06716069819` | `6.00077160494` | `2.82842712475` | `-2.82842712475` | `0.999986331275` | `4.82513053306e-06` |
| `0.166666666667` | `b` | `0.2` | `1` | `0.5` | `0.201678070418` | `1.05843031386` | `6.00077160494` | `2.82842712475` | `-2.82842712475` | `1.00005268852` | `4.82794834508e-06` |
| `0.166666666667` | `b` | `0.2` | `1.5` | `0.125` | `0.116333678212` | `1.06091866041` | `6.00077160494` | `2.82842712475` | `-2.82842712475` | `0.999990790248` | `1.08555459989e-05` |
| `0.166666666667` | `b` | `0.2` | `1` | `0.388541234603` | `0.175847633135` | `1.0605379234` | `6.00077160494` | `2.82842712475` | `-2.82842712475` | `1.00003329168` | `4.82713153138e-06` |
| `0.125` | `a` | `0` | `1` | `0.125` | `-0.147192286439` | `1.40522371923` | `6.00024414062` | `2.82842712475` | `-2.82842712475` | `0.999964613662` | `1.48361353228e-06` |
| `0.125` | `a` | `0` | `1` | `0.5` | `0.00277711258899` | `1.39757002825` | `6.00024414062` | `2.82842712475` | `-2.82842712475` | `1.00000066886` | `1.48385359391e-06` |
| `0.125` | `a` | `0` | `1.5` | `0.125` | `-0.144750634907` | `1.39963448074` | `6.00024414062` | `2.82842712475` | `-2.82842712475` | `0.999965884072` | `3.33895502678e-06` |
| `0.125` | `b` | `0` | `1` | `0.125` | `-0.146951322543` | `1.40452071623` | `6.00024414062` | `2.82842712475` | `-2.82842712475` | `0.999964671948` | `1.48213996009e-06` |
| `0.125` | `b` | `0` | `1` | `0.5` | `0.00287038411399` | `1.3968736462` | `6.00024414062` | `2.82842712475` | `-2.82842712475` | `1.00000069164` | `1.48237975772e-06` |
| `0.125` | `b` | `0` | `1.5` | `0.125` | `-0.144511774556` | `1.39893699829` | `6.00024414062` | `2.82842712475` | `-2.82842712475` | `0.999965941175` | `3.33563868027e-06` |
| `0.125` | `a` | `0.2` | `1` | `0.125` | `0.111613515806` | `1.08067387533` | `6.00024414062` | `2.82842712475` | `-2.82842712475` | `0.999995024578` | `8.80588711747e-07` |
| `0.125` | `a` | `0.2` | `1` | `0.5` | `0.200871951888` | `1.07567252107` | `6.00024414062` | `2.82842712475` | `-2.82842712475` | `1.00001648429` | `8.80703213468e-07` |
| `0.125` | `a` | `0.2` | `1.5` | `0.125` | `0.113139911952` | `1.07724004906` | `6.00024414062` | `2.82842712475` | `-2.82842712475` | `0.999995797199` | `1.98115313031e-06` |
| `0.125` | `a` | `0.2` | `1` | `0.362462502363` | `0.168410321178` | `1.07720138796` | `6.00024414062` | `2.82842712475` | `-2.82842712475` | `1.00000867981` | `8.80660173109e-07` |
| `0.125` | `b` | `0.2` | `1` | `0.125` | `0.111854955757` | `1.07976487258` | `6.00024414062` | `2.82842712475` | `-2.82842712475` | `0.999995082978` | `8.79115097123e-07` |
| `0.125` | `b` | `0.2` | `1` | `0.5` | `0.200964689458` | `1.07476989306` | `6.00024414062` | `2.82842712475` | `-2.82842712475` | `1.00001650694` | `8.79229391728e-07` |
| `0.125` | `b` | `0.2` | `1.5` | `0.125` | `0.113378987322` | `1.0763360569` | `6.00024414062` | `2.82842712475` | `-2.82842712475` | `0.999995854351` | `1.97783668033e-06` |
| `0.125` | `b` | `0.2` | `1` | `0.363068315332` | `0.168700278025` | `1.07628969034` | `6.00024414062` | `2.82842712475` | `-2.82842712475` | `1.00000874988` | `8.79186617569e-07` |
| `0.1` | `a` | `0` | `1` | `0.125` | `-0.148212535528` | `1.40852593251` | `6.0001` | `2.82842712475` | `-2.82842712475` | `0.999985324313` | `3.91296640412e-07` |
| `0.1` | `a` | `0` | `1` | `0.5` | `0.00178962319517` | `1.40358666835` | `6.0001` | `2.82842712475` | `-2.82842712475` | `1.00000017746` | `3.91270901328e-07` |
| `0.1` | `a` | `0` | `1.5` | `0.125` | `-0.146734601616` | `1.40497512804` | `6.0001` | `2.82842712475` | `-2.82842712475` | `0.999985652084` | `8.80546600384e-07` |
| `0.1` | `b` | `0` | `1` | `0.125` | `-0.148057573178` | `1.40807886132` | `6.0001` | `2.82842712475` | `-2.82842712475` | `0.999985339718` | `3.91049424026e-07` |
| `0.1` | `b` | `0` | `1` | `0.5` | `0.00185030466622` | `1.40314234372` | `6.0001` | `2.82842712475` | `-2.82842712475` | `1.00000018353` | `3.91023698258e-07` |
| `0.1` | `b` | `0` | `1.5` | `0.125` | `-0.146580440428` | `1.40453031632` | `6.0001` | `2.82842712475` | `-2.82842712475` | `0.999985667295` | `8.79990283098e-07` |
| `0.1` | `a` | `0.2` | `1` | `0.125` | `0.111029626591` | `1.08605563237` | `6.0001` | `2.82842712475` | `-2.82842712475` | `0.999997856584` | `2.33169345498e-07` |
| `0.1` | `a` | `0.2` | `1` | `0.5` | `0.200563106146` | `1.08283106594` | `6.0001` | `2.82842712475` | `-2.82842712475` | `1.00000672222` | `2.33150545227e-07` |
| `0.1` | `a` | `0.2` | `1.5` | `0.125` | `0.111960529019` | `1.0838792068` | `6.0001` | `2.82842712475` | `-2.82842712475` | `0.999998056878` | `5.24597258627e-07` |
| `0.1` | `a` | `0.2` | `1` | `0.351642587715` | `0.165324043209` | `1.08390592499` | `6.0001` | `2.82842712475` | `-2.82842712475` | `1.00000323284` | `2.33157529806e-07` |
| `0.1` | `b` | `0.2` | `1` | `0.125` | `0.111184783598` | `1.08547791792` | `6.0001` | `2.82842712475` | `-2.82842712475` | `0.999997872008` | `2.32922126474e-07` |
| `0.1` | `b` | `0.2` | `1` | `0.5` | `0.200623591433` | `1.08225598144` | `6.0001` | `2.82842712475` | `-2.82842712475` | `1.00000672827` | `2.32903344373e-07` |
| `0.1` | `b` | `0.2` | `1.5` | `0.125` | `0.112114777767` | `1.08330353053` | `6.0001` | `2.82842712475` | `-2.82842712475` | `0.999998072097` | `5.24040934465e-07` |
| `0.1` | `b` | `0.2` | `1` | `0.352014798381` | `0.165510277469` | `1.08332709691` | `6.0001` | `2.82842712475` | `-2.82842712475` | `1.00000325134` | `2.32910304467e-07` |

**Table 3 (Package 518 — Accepted `outer` Fine Grid (`n = 96`) Stress-Trace Decomposition, Acceleration Signs, and Free-Evolution Slopes).**

Exact stress-trace split `trace = inside + shell` and normalized width acceleration `W = W_2/(C_0 d^4)` alongside free-evolution time-derivative slopes `plus / minus` ($`\pm 2abB_0/\lambda`$). At $`d = 0.1, \delta = 0.2, \lambda = 1`$, class `a` spans `-0.266800076999` (`k = 1/8`), root `k = 0.351642587715`, and `+0.172482152868` (`k = 1/2`), while class `b` spans `-0.266950056711`, root `k = 0.352014798381`, and `+0.171865600862`.

| $`d`$ | `case` | $`\delta`$ | $`\lambda`$ | $`k`$ | `force` | `inside` | `shell` | `trace` | `W` | `plus` | `minus` | `status` |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.25` | `a` | `0` | `1` | `0.125` | `3.00540842213e-16` | `0.578103802778` | `-0.459162212365` | `0.118941590413` | `0.118941590413` | `10.1327136082` | `-10.1327136082` | `1` |
| `0.25` | `a` | `0` | `1` | `0.5` | `-4.33680868994e-17` | `-0.165522541948` | `0.944490411721` | `0.778967869773` | `0.778967869773` | `14.6901028298` | `-14.6901028298` | `1` |
| `0.25` | `a` | `0` | `1.5` | `0.125` | `3.59955121265e-17` | `0.493676255055` | `-0.391026449641` | `0.102649805414` | `0.102649805414` | `6.5117924251` | `-6.5117924251` | `1` |
| `0.25` | `b` | `0` | `1` | `0.125` | `-6.59194920871e-17` | `0.57544460687` | `-0.457150221117` | `0.118294385752` | `0.118294385752` | `10.0892004293` | `-10.0892004293` | `1` |
| `0.25` | `b` | `0` | `1` | `0.5` | `1.46042032634e-16` | `-0.165210946451` | `0.940761448094` | `0.775550501643` | `0.775550501643` | `14.627746679` | `-14.627746679` | `1` |
| `0.25` | `b` | `0` | `1.5` | `0.125` | `6.93889390391e-18` | `0.49134049494` | `-0.389334614014` | `0.102005880927` | `0.102005880927` | `6.48420076622` | `-6.48420076622` | `1` |
| `0.25` | `a` | `0.2` | `1` | `0.125` | `4.00937963385e-16` | `-0.096272367229` | `-0.25665146378` | `-0.352923831009` | `-0.352923831009` | `5.7202624845` | `-5.7202624845` | `1` |
| `0.25` | `a` | `0.2` | `1` | `0.5` | `-4.88975179791e-16` | `-0.52939906995` | `0.553428091296` | `0.0240290213461` | `0.0240290213462` | `8.33631935243` | `-8.33631935243` | `1` |
| `0.25` | `a` | `0.2` | `1.5` | `0.125` | `2.47198095327e-17` | `-0.146124101497` | `-0.220158065333` | `-0.36628216683` | `-0.36628216683` | `3.69848626206` | `-3.69848626206` | `1` |
| `0.25` | `a` | `0.2` | `1` | `0.474405006232` | `2.70372916764e-16` | `-0.501275097728` | `0.501275097728` | `-4.67403893367e-14` | `-1.15973241725e-13` | `8.34102421256` | `-8.34102421256` | `1` |
| `0.25` | `b` | `0.2` | `1` | `0.125` | `-2.99022959172e-16` | `-0.0989668080422` | `-0.254710898973` | `-0.353677707015` | `-0.353677707015` | `5.67769761486` | `-5.67769761486` | `1` |
| `0.25` | `b` | `0.2` | `1` | `0.5` | `3.62530101425e-16` | `-0.529006192778` | `0.5495127687` | `0.0205065759215` | `0.0205065759214` | `8.27471046165` | `-8.27471046165` | `1` |
| `0.25` | `b` | `0.2` | `1.5` | `0.125` | `3.77302356025e-17` | `-0.148470518702` | `-0.218511273456` | `-0.366981792158` | `-0.366981792158` | `3.67118635572` | `-3.67118635572` | `1` |
| `0.25` | `b` | `0.2` | `1` | `0.477988348676` | `7.33300139361e-16` | `-0.504998263449` | `0.504998263449` | `2.28927987678e-13` | `4.11552004385e-14` | `8.2799998908` | `-8.2799998908` | `1` |
| `0.166666666667` | `a` | `0` | `1` | `0.125` | `2.88180937447e-16` | `0.674474355744` | `-0.484317559993` | `0.190156795751` | `0.190156795751` | `10.4737354792` | `-10.4737354792` | `1` |
| `0.166666666667` | `a` | `0` | `1` | `0.5` | `4.44773612471e-16` | `-0.0746445623215` | `0.979242670192` | `0.90459810787` | `0.90459810787` | `15.533493997` | `-15.533493997` | `1` |
| `0.166666666667` | `a` | `0` | `1.5` | `0.125` | `3.15936513062e-16` | `0.649849234673` | `-0.457169476253` | `0.19267975842` | `0.192679758419` | `6.8816176639` | `-6.8816176639` | `1` |
| `0.166666666667` | `b` | `0` | `1` | `0.125` | `-5.72458747072e-17` | `0.673223042632` | `-0.483428836378` | `0.189794206254` | `0.189794206254` | `10.4547622476` | `-10.4547622476` | `1` |
| `0.166666666667` | `b` | `0` | `1` | `0.5` | `3.61737278586e-16` | `-0.0745771978751` | `0.977529365793` | `0.902952167918` | `0.902952167918` | `15.5055397462` | `-15.5055397462` | `1` |
| `0.166666666667` | `b` | `0` | `1.5` | `0.125` | `-3.72965547335e-17` | `0.648636949676` | `-0.456340614967` | `0.192296334709` | `0.192296334709` | `6.86923427353` | `-6.86923427353` | `1` |
| `0.166666666667` | `a` | `0.2` | `1` | `0.125` | `1.76833374332e-16` | `-0.0147441169068` | `-0.281542101503` | `-0.296286218409` | `-0.29628621841` | `6.12323311768` | `-6.12323311768` | `1` |
| `0.166666666667` | `a` | `0.2` | `1` | `0.5` | `9.91706174645e-18` | `-0.45793026008` | `0.580889156717` | `0.122958896637` | `0.122958896637` | `9.10649816944` | `-9.10649816944` | `1` |
| `0.166666666667` | `a` | `0.2` | `1.5` | `0.125` | `-3.06829214813e-17` | `-0.0298946442285` | `-0.267203080491` | `-0.297097724719` | `-0.297097724719` | `4.03449073987` | `-4.03449073987` | `1` |
| `0.166666666667` | `a` | `0.2` | `1` | `0.387359874587` | `-4.22107010803e-16` | `-0.327006676141` | `0.32700667614` | `-5.4701555785e-13` | `5.31282642535e-17` | `8.90819588384` | `-8.90819588384` | `1` |
| `0.166666666667` | `b` | `0.2` | `1` | `0.125` | `2.05727362229e-16` | `-0.0160027459199` | `-0.28067097544` | `-0.29667372136` | `-0.296673721361` | `6.10445146679` | `-6.10445146679` | `1` |
| `0.166666666667` | `b` | `0.2` | `1` | `0.5` | `1.2046841389e-16` | `-0.457852547189` | `0.579144120325` | `0.121291573136` | `0.121291573136` | `9.07867586913` | `-9.07867586913` | `1` |
| `0.166666666667` | `b` | `0.2` | `1.5` | `0.125` | `-6.13062118432e-16` | `-0.0311101166772` | `-0.26638295723` | `-0.297493073907` | `-0.297493073906` | `4.02216532534` | `-4.02216532534` | `1` |
| `0.166666666667` | `b` | `0.2` | `1` | `0.388541234603` | `-5.14982479403e-16` | `-0.328698020794` | `0.328698020793` | `-7.02844032974e-13` | `-3.54045202208e-14` | `8.88551324346` | `-8.88551324346` | `1` |
| `0.125` | `a` | `0` | `1` | `0.125` | `1.59296404192e-16` | `0.707668861195` | `-0.4917482175` | `0.215920643695` | `0.215920643694` | `10.5846851425` | `-10.5846851425` | `1` |
| `0.125` | `a` | `0` | `1` | `0.5` | `4.63740374226e-16` | `-0.0421962774469` | `0.98910559433` | `0.946909316883` | `0.946909316881` | `15.8286956357` | `-15.8286956357` | `1` |
| `0.125` | `a` | `0` | `1.5` | `0.125` | `1.14871220175e-16` | `0.695460022305` | `-0.476838933295` | `0.218621089009` | `0.218621089009` | `7.00043467353` | `-7.00043467353` | `1` |
| `0.125` | `b` | `0` | `1` | `0.125` | `-1.41813644161e-16` | `0.706952220935` | `-0.491252193634` | `0.2157000273` | `0.215700027301` | `10.5740972141` | `-10.5740972141` | `1` |
| `0.125` | `b` | `0` | `1` | `0.5` | `-2.79944389068e-17` | `-0.0421743535968` | `0.98813482422` | `0.945960470623` | `0.945960470623` | `15.8129253014` | `-15.8129253014` | `1` |
| `0.125` | `b` | `0` | `1.5` | `0.125` | `-3.8380756906e-16` | `0.694753901932` | `-0.476361773287` | `0.218392128645` | `0.218392128647` | `6.99345933271` | `-6.99345933271` | `1` |
| `0.125` | `a` | `0.2` | `1` | `0.125` | `3.81341009117e-16` | `0.0136284816509` | `-0.289806464482` | `-0.276177982831` | `-0.276177982833` | `6.26002843319` | `-6.26002843319` | `1` |
| `0.125` | `a` | `0.2` | `1` | `0.5` | `-3.70216078388e-16` | `-0.432670467288` | `0.589566410289` | `0.156895943001` | `0.156895943002` | `9.3768748633` | `-9.3768748633` | `1` |
| `0.125` | `a` | `0.2` | `1.5` | `0.125` | `5.02663232219e-17` | `0.00599627890877` | `-0.281978024224` | `-0.275981745315` | `-0.275981745315` | `4.14687288649` | `-4.14687288649` | `1` |
| `0.125` | `a` | `0.2` | `1` | `0.362462502363` | `-3.71786477472e-16` | `-0.270361315098` | `0.270361315097` | `-1.16812115536e-12` | `3.54729474312e-13` | `9.04078590464` | `-9.04078590464` | `1` |
| `0.125` | `b` | `0.2` | `1` | `0.125` | `-1.1064689746e-15` | `0.0129095010617` | `-0.289316515541` | `-0.276407014479` | `-0.276407014475` | `6.24950168687` | `-6.24950168687` | `1` |
| `0.125` | `b` | `0.2` | `1` | `0.5` | `7.82573739968e-17` | `-0.432645874507` | `0.588586240147` | `0.155940365641` | `0.15594036564` | `9.36114465064` | `-9.36114465064` | `1` |
| `0.125` | `b` | `0.2` | `1.5` | `0.125` | `-4.26904605416e-18` | `0.00528912260756` | `-0.281503727255` | `-0.276214604647` | `-0.276214604647` | `4.13991590857` | `-4.13991590857` | `1` |
| `0.125` | `b` | `0.2` | `1` | `0.363068315332` | `5.97375068249e-16` | `-0.271322844184` | `0.271322844183` | `-1.18899334822e-12` | `-3.63586303739e-12` | `9.02873548331` | `-9.02873548331` | `1` |
| `0.1` | `a` | `0` | `1` | `0.125` | `-1.53414607407e-17` | `0.722951220004` | `-0.494898020543` | `0.22805319946` | `0.228053199461` | `10.6344906734` | `-10.6344906734` | `1` |
| `0.1` | `a` | `0` | `1` | `0.5` | `7.10129129572e-17` | `-0.0270669632069` | `0.993259698539` | `0.966192735332` | `0.966192735331` | `15.9652763595` | `-15.9652763595` | `5` |
| `0.1` | `a` | `0` | `1.5` | `0.125` | `2.55519347001e-16` | `0.715561406284` | `-0.48543843259` | `0.230122973694` | `0.230122973691` | `7.05396033664` | `-7.05396033664` | `1` |
| `0.1` | `b` | `0` | `1` | `0.125` | `-3.50075328968e-16` | `0.722488881415` | `-0.494582104813` | `0.227906776602` | `0.227906776605` | `10.6277408938` | `-10.6277408938` | `1` |
| `0.1` | `b` | `0` | `1` | `0.5` | `-5.51367414927e-16` | `-0.0270578705337` | `0.992636797826` | `0.965578927293` | `0.965578927298` | `15.9551699046` | `-15.9551699046` | `5` |
| `0.1` | `b` | `0` | `1.5` | `0.125` | `-4.64499315747e-16` | `0.715103073861` | `-0.485130252002` | `0.229972821859` | `0.229972821864` | `7.04949451022` | `-7.04949451022` | `1` |
| `0.1` | `a` | `0.2` | `1` | `0.125` | `2.10565614424e-16` | `0.0267357434327` | `-0.293535820429` | `-0.266800076997` | `-0.266800076999` | `6.32253358086` | `-6.32253358086` | `1` |
| `0.1` | `a` | `0.2` | `1` | `0.5` | `-4.38289151744e-16` | `-0.420934376857` | `0.593416529721` | `0.172482152864` | `0.172482152868` | `9.50209538188` | `-9.50209538188` | `1` |
| `0.1` | `a` | `0.2` | `1.5` | `0.125` | `3.02038396464e-16` | `0.0220811761817` | `-0.288584339847` | `-0.266503163665` | `-0.266503163668` | `4.19814573684` | `-4.19814573684` | `1` |
| `0.1` | `a` | `0.2` | `1` | `0.351642587715` | `-8.94026335168e-17` | `-0.244738612448` | `0.244738612451` | `3.12555157537e-12` | `4.01958080078e-12` | `9.09220295864` | `-9.09220295864` | `1` |
| `0.1` | `b` | `0.2` | `1` | `0.125` | `1.42965608969e-16` | `0.0262724421628` | `-0.293222498872` | `-0.266950056709` | `-0.266950056711` | `6.31580897594` | `-6.31580897594` | `1` |
| `0.1` | `b` | `0.2` | `1` | `0.5` | `6.96909909881e-16` | `-0.420924303401` | `0.592789904271` | `0.171865600869` | `0.171865600862` | `9.49200506059` | `-9.49200506059` | `1` |
| `0.1` | `b` | `0.2` | `1.5` | `0.125` | `-1.07024306951e-16` | `0.0216224164221` | `-0.288277355408` | `-0.266654938986` | `-0.266654938985` | `4.19368743364` | `-4.19368743364` | `1` |
| `0.1` | `b` | `0.2` | `1` | `0.352014798381` | `-3.50691968954e-16` | `-0.24535729103` | `0.245357291026` | `-3.14364419912e-12` | `3.63286892607e-13` | `9.0846914997` | `-9.0846914997` | `1` |

**Table 4 (Package 518 — All Twenty-Two Archived Rejected Grid-Comparison Pairs Across `offplan` and `plan`).**

Every `n = 48` vs. `n = 96` comparison pair exceeding the preregistered `1e-8` tolerance in `offplan` (`4` pairs, max `3.78209913345e-07`) and `plan` (`18` pairs, max `1.41694410475e-05`), preserved verbatim alongside the accepted `outer` series.

| `series` | $`d`$ | $`\delta`$ | $`\beta`$ | $`\lambda`$ | `k0` | `error` |
|---|---:|---:|---:|---:|---:|---:|
| `offplan` | `0.25` | `0` | `0` | `1.5` | `0.125` | `3.78209913345e-07` |
| `offplan` | `0.25` | `0` | `0.0078125` | `1.5` | `0.125` | `3.77526733373e-07` |
| `offplan` | `0.25` | `0.2` | `0` | `1.5` | `0.125` | `2.64793821723e-07` |
| `offplan` | `0.25` | `0.2` | `0.0078125` | `1.5` | `0.125` | `2.62931247499e-07` |
| `plan` | `0.25` | `0` | `0` | `1` | `0.125` | `2.40683344229e-08` |
| `plan` | `0.25` | `0` | `0` | `1` | `0.5` | `2.11795738307e-08` |
| `plan` | `0.25` | `0` | `0` | `1.5` | `0.125` | `1.41694410475e-05` |
| `plan` | `0.25` | `0` | `0.0078125` | `1` | `0.125` | `2.40106865513e-08` |
| `plan` | `0.25` | `0` | `0.0078125` | `1` | `0.5` | `2.1259131799e-08` |
| `plan` | `0.25` | `0` | `0.0078125` | `1.5` | `0.125` | `1.41320981602e-05` |
| `plan` | `0.25` | `0.2` | `0` | `1` | `0.125` | `1.79469917988e-08` |
| `plan` | `0.25` | `0.2` | `0` | `1` | `0.5` | `3.81129898966e-08` |
| `plan` | `0.25` | `0.2` | `0` | `1.5` | `0.125` | `9.78246365035e-06` |
| `plan` | `0.25` | `0.2` | `0` | `1` | `0` | `4.96584945146e-08` |
| `plan` | `0.25` | `0.2` | `0.0078125` | `1` | `0.125` | `1.78056395611e-08` |
| `plan` | `0.25` | `0.2` | `0.0078125` | `1` | `0.5` | `3.81828143467e-08` |
| `plan` | `0.25` | `0.2` | `0.0078125` | `1.5` | `0.125` | `9.70453136171e-06` |
| `plan` | `0.25` | `0.2` | `0.0078125` | `1` | `0` | `4.95406720312e-08` |
| `plan` | `0.166666666667` | `0` | `0` | `1.5` | `0.125` | `3.04915675785e-08` |
| `plan` | `0.166666666667` | `0` | `0.00231481481481` | `1.5` | `0.125` | `3.04496244405e-08` |
| `plan` | `0.166666666667` | `0.2` | `0` | `1.5` | `0.125` | `2.66800357485e-08` |
| `plan` | `0.166666666667` | `0.2` | `0.00231481481481` | `1.5` | `0.125` | `2.65721150446e-08` |

**Table 5 (Package 518 — Outer-Layer Profile Normalization Constant $`B_0`$ and Integration-by-Parts Control).**

Pure-quadrature verification of $`B_0 = \|U_0'' + U_0'/x\| = 8.10397274146`$ against the integration-by-parts identity `parts` $`= -\langle L_1, U_0'\rangle`$ across radial Gauss–Legendre orders `n = 24, 48, 96` (`outer_parts` $`\le 2.051 \times 10^{-11}`$).

| Order `n` | `B` | `parts` |
|---:|---:|---:|
| `24` | `8.1039727414` | `8.10397274159` |
| `48` | `8.10397274146` | `8.10397274146` |
| `96` | `8.10397274146` | `8.10397274146` |

### 2.3 Tier III — Exclusions & Scope Boundaries (`packet_518/REJECTED.md`, `OPEN.md`)

- Universal lower replacement $`\gamma \ge 1/2`$ is refuted at $`X = 0, h > 5`$; concentric sign reversal by outer kinetic mixture alone is refuted once $`\mathcal{F} = 0`$ is enforced.
- Changing constant winding $`m`$ rescales $`J_z = -m Q`$ without raising moment rank, while numerical coincidence $`J_z = -Q`$ does not imply rotational equivariance.
- Zero initial trace yields no temporal equilibrium; no periodicity, automatic stabilization, or simultaneous turning of the linked core's own cross-section is established (`OPEN-518.1`–`OPEN-518.4`).

---

<a id="p519"></a>
## 3. Package 519: Free-Encounter Two-Stream Exit, Signed Lateral Impulse, and Central-Slice Curvature Deviation

### 3.1 Tier I — Exact Conformal Two-Stream Passage, Finite-Tube Error Bounds, and Signed Impulse (`DATA.md`, `FLOW.md`, `ERROR.md`, `ORBITS.md`, `EXIT.md`)

Inside class (a) on $`\rho = R + x, \phi, z`$ with $`Z = R^{2/3}`$, $`L_z = R^{1/3}`$, fixed $`C > L > 0`$, and smooth monotone transition $`U(y) = 2\pi H((y+L)/(2L))`$ ($`p = U'^2`$, $`P = \int p\,dy`$, $`m = \max p = (2\pi/L)^2 < 1`$), launch two initially separated counterpropagating layers with $`u = \sigma U(x+C), \Pi = -N_x`$ (right-moving inner layer, $`\sigma = \pm 1`$) and $`u = U(x-C), \Pi = N_x`$ (left-moving outer layer), tapered smoothly to vacuum in $`\lvert z\rvert \in [Z, Z + L_z]`$ so that $`\lvert H_{\mathrm{Hopf}}\rvert = 1`$, $`Q = 4\pi^2(R+C)\int_{\mathrm{left}}\cos\beta\sin^2\beta\,dz > 0`$, $`J_z = -Q`$, $`\mathbf{P} = 0`$, and $`\bar z' = (\mathrm{Var}_e z)' = 0`$. Rotating the inner layer alone by $`\pi`$ switches $`\sigma = +1 \leftrightarrow -1`$ while keeping every pre-contact mechanical density and conserved sum identical. Here $`H(v)=[1+\exp(1/v-1/(1-v))]^{-1}`$ on $`(0,1)`$ with constant extensions zero and one. For $`h_z=H((\lvert z\rvert-Z)/L_z)`$ set $`\beta=\pi(1+\sigma\,\mathrm{sgn}(z)h_z)/2`$ on the inner layer and $`\beta=\pi(1-h_z)/2`$ on the outer one. In the rotating frame take $`n=b\cos\beta+\sin\beta(d\cos u+e_1\sin u)`$ with $`b=(0,\sin\beta,\cos\beta),\ d=(0,-\cos\beta,\sin\beta)`$.

**Theorem 3.1 (Exact Flat Two-Stream Closure, Finite-Tube Approximation, and Absence of Bounded Orbits; `FLOW.md`, `ERROR.md`, `ORBITS.md`).**
1. *Exact flat conformal solution:* Defining $`s = y + \int_0^y p`$, $`B(s) = 2y(s) - s`$ ($`B' = (1-p)/(1+p) > 0`$), $`d = C + P/2 - t`$, $`X(v, d) = \tfrac{1}{2}[B(v+d) + B(v-d)]`$, and $`u(v, d) = \sigma U(y(v+d)) + U(y(v-d))`$ yields an exact single-valued solution ($`X_v \ge (1-m)/(1+m) > 0`$) of the flat pure-root PDE with exact stress-energy measures
```math
e\,dX = [w(v+d) + w(v-d)]\,dv, \qquad T_{xx}\,dX = \frac{A + D_1 - 2 A D_1}{H_1}\,dv, \qquad T_{zz}\,dX = T_{\phi\phi}\,dX = -\frac{2 a b(1+ab)}{H_1}\,dv,
```
where $`w(s) = p/(1+p)`$, $`j(s) = U'/(1+p)`$, $`a = \sigma U'(y(v+d))`$, $`b = U'(y(v-d))`$, $`A = a^2, D_1 = b^2, H_1 = (1+A)(1+D_1)`$. The longitudinal mechanics along $`x`$ is independent of $`\sigma`$, whereas both transverse stresses depend on $`\sigma`$.
2. *Closed mechanical ODEs and finite-tube error:* With correlations $`C_h(d) = \int h(v+d)h(v-d)\,dv`$, $`K_x(d) = 1 - 2 C_w(d)/P`$, and $`K_\perp(d) = -[\sigma C_j(d) + C_w(d)]/P`$, the flat model satisfies $`\dot d = -1, \dot r_\pm = \pm K_x(d), \ddot{\mathcal{R}} = K_\perp(d)/R, \ddot V_x = 2 K_x(d), \ddot V_z = 2 K_\perp(d)`$. On any fixed horizon $`[0, T]`$ and sufficiently large $`R`$, local $`H^{s+1} \times H^s`$ ($`s \ge 5`$) energy estimates on shrinking unit-speed cones control the full three-dimensional solution including tapered end-caps, giving $`R\lvert\Delta\mathcal{R}''\rvert + \lvert\Delta V_x''\rvert + \lvert\Delta V_z''\rvert \le C_T \gamma_T`$ with $`\gamma_T = R^{-1} + (L_z + 2T)/Z`$ (and $`1/R`$ on the central strip $`\lvert z\rvert \le Z - T`$).
3. *No-cycle theorem and signed lateral impulse:* Because $`1 \ge K_x(d) \ge (1-m)/(1+m) > 0`$, $`V_x`$ is strictly convex in the flat model, excluding bounded or periodic model orbits even under layer permutation. For each fixed $`T`$ the finite tube retains strict convexity on $`[0,T]`$ for sufficiently large $`R=R(T)`$ or larger, without an assertion on growing horizons. In the model the two layers emerge intact with delay $`P`$ ($`t_i = C-L`$, $`t_* = C + P/2`$, $`t_o = C + L + P`$) and carry signed lateral impulse
```math
I_\sigma = \int_0^{t_o} K_\perp(d_0 - t)\,dt = -\frac{\sigma(2\pi)^2 + P^2}{2 P}, \qquad R\Delta\dot{\mathcal{R}} = I_\sigma + O_{t_o}(\gamma_{t_o}), \qquad \Delta\dot V_z = 2 I_\sigma + O_{t_o}(\gamma_{t_o}).
```
Because $`2 L P \ge (2\pi)^2`$ implies $`I_- < L < C`$ while $`R\dot{\mathcal{R}}(0) = -C + O(\gamma_T)`$, even the positive $`\sigma = -1`$ impulse does not reverse the inward radial motion of the ring; for $`\sigma = +1`$, the model combined width acceleration $`(V_x + V_z)''/2 = 1 - (3 C_w + C_j)/P`$ vanishes twice during the single encounter. For large finite radii the signs persist away from the two model zeros on fixed time intervals. The approximation alone gives no exact zero count for the full field.

**Theorem 3.2 (Post-Hoc Central-Slice Outer Work-Fraction Shift; `EXIT.md`).**
On the central slice ($`\partial_z N = 0`$, $`t_o < t \le T < Z`$), directional saturation loss obeys $`e - \epsilon S_x = O_T(R^{-2})`$ for $`\epsilon = \mathrm{sgn}\,x`$ after exit (and opposite sign at entry), yielding $`2 f_+(t) - 1 = \dot{\mathcal{R}}(t) + O_T(R^{-2})`$. Expanding in curvature $`\lambda = 1/R`$ under the exact involution $`(\lambda, x, u, p_c) \mapsto (-\lambda, -x, 2\pi(1+\sigma) - \sigma u, -\sigma p_c)`$ forces $`f_+ - 1/2`$ and $`\mathcal{R} - R`$ to be odd in $`\lambda`$, eliminating the $`O(R^{-2})`$ remainder and yielding
```math
f_+(t) - f_+(0) = \frac{-C + I_\sigma/2}{R} + O_T(R^{-3}), \qquad t > t_o.
```
Both signs produce net inward transfer across $`x = 0`$, modulated by $`\sigma`$; this estimate applies strictly to the central slice and does not include end-cap derivative terms along $`z`$.

### 3.2 Tier II — Early Flat-Model Tolerance Failure, Post-Hoc Scaling, and Tables 6–10

**Transparent preregistration & post-hoc disclosure (`TEST.md`, `EXIT.md`):** On the curved central-slice PDE at `C = 12, L = 10` (`P = 3.23381650806, m = 0.394784176044`, flat entry `2`, midpoint `13.616908254`, exit `25.2338165081`), all four runs (`R = 256, 512`, $`\sigma = \pm 1`$) **exceeded** the preregistered `1e-3` flat-model error ceiling well before midpoint: at `t = 7.25` for `R = 256` and `t = 8` for `R = 512`, confirmed across spatial grids (`n = 8, 16, 32`) and outer cutoffs (`edge = 56, 64`) with strictly positive `margin`. All numerical convergence and conservation controls passed (`quadrature` $`\le 1.963 \times 10^{-9}`$, `coarse_max` $`\le 3.056 \times 10^{-6}`$, `grid_max` $`\le 1.914 \times 10^{-7}`$, `outer_max` $`\le 2.443 \times 10^{-15}`$, `energy_drift` $`\le 1.123 \times 10^{-11}`$, `flux_balance` $`\le 6.312 \times 10^{-10}`$, `compat_max` $`\le 4.809 \times 10^{-9}`$, `exit_res_512` $`\le 4.847 \times 10^{-6}`$). The `EXIT.md` outer-fraction formula was derived *after* observing the primary data (explicitly disclosed as post-hoc, with no threshold relaxation or re-scoring of first-violation times). All `11` audit mutations were rejected.

**Table 6 (Package 519 — First Sample Exceeding the $`10^{-3}`$ Flat-Model Tolerance on the Central Slice).**

All four curved central-slice PDE runs (`C = 12, L = 10, P = 3.23381650806, m = 0.394784176044`, flat entry `t = 2`, midpoint `13.616908254`, exit `25.2338165081`) exceed the preregistered `1e-3` tolerance well before midpoint: at `t = 7.25` for `R = 256` and `t = 8` for `R = 512`, with strictly positive resolution margin `margin` after subtracting twice the grid difference.

| $`R`$ | $`\sigma`$ | `first` | `before` | `error0` | `error1` | `error2` | `margin` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `256` | `-1` | `7.25` | `0.000990380940504` | `-0.00088282367103` | `-1.70999901137e-06` | `-0.00106114110525` | `9.58761390091e-06` |
| `256` | `1` | `7.25` | `0.000989035998027` | `-0.00104764336741` | `-1.69589851984e-06` | `-0.00105913194656` | `1.09325563625e-05` |
| `512` | `-1` | `8` | `0.000787676943879` | `-0.00101217941639` | `-2.61272460335e-07` | `-0.000322193276869` | `1.21493481811e-05` |
| `512` | `1` | `8` | `0.00095684376916` | `-0.00124399427294` | `-2.554143356e-07` | `-0.000320852464747` | `4.31260162034e-05` |

**Table 7 (Package 519 — Peak Flat-Model Deviations Over $`t \in [0, 28]`$).**

Supremum normalized deviations over the full window `t in [0, 28]` for outer work fraction (`peaks0`), normalized radial center shift (`peaks1`), and normalized radial variance (`peaks2`).

| $`R`$ | $`\sigma`$ | `peaks0` | `peaks1` | `peaks2` |
|---:|---:|---:|---:|---:|
| `256` | `-1` | `0.0452503966284` | `1.11205430264e-05` | `0.0122253560034` |
| `256` | `1` | `0.0733568818275` | `0.000111039046231` | `0.0203318403404` |
| `512` | `-1` | `0.022631916183` | `1.3933572636e-06` | `0.00305595126604` |
| `512` | `1` | `0.0367537779699` | `1.38633719598e-05` | `0.00508573207145` |

**Table 8 (Package 519 — Grid Convergence, Window Independence, Conservation, and Hyperbolicity Margin on the Central Slice).**

Convergence across spatial resolutions (`n = 8, 16, 32`) and outer cutoffs (`edge = 56, 64`) on `t in [0, 28]`, together with energy drift, `x = 0` flux-balance error, compatibility error `compat`, and minimum determinant `D` (`>= 0.188405285903`).

| $`R`$ | $`\sigma`$ | `coarse` | `grid` | `outer` | `energy` | `flux` | `compat` | `D` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `256` | `-1` | `3.05379175658e-06` | `1.91243628711e-07` | `6.66133814775e-16` | `8.87045992215e-12` | `3.19727209985e-10` | `4.80825945726e-09` | `0.188629368238` |
| `256` | `1` | `3.05110525178e-06` | `1.91075628209e-07` | `6.66133814775e-16` | `1.12239106898e-11` | `6.31133936779e-10` | `4.80815309789e-09` | `0.987325391879` |
| `512` | `-1` | `3.05512022103e-06` | `1.91326664067e-07` | `2.44249065418e-15` | `1.67466041034e-12` | `1.61058028025e-10` | `4.80782189061e-09` | `0.188405285903` |
| `512` | `1` | `3.05445255377e-06` | `1.91284874385e-07` | `2.22044604925e-15` | `2.26285656879e-12` | `3.2896401575e-10` | `4.80887549312e-09` | `0.994182732549` |

**Table 9 (Package 519 — Cumulative Mechanical Response, Signed Lateral Impulse, and Radial Variance Minimum Over $`t \in [0, 28]`$).**

Exact flat lateral impulse `theory` ($`I_- = +4.48708953093`$, $`I_+ = -7.72090603899`$) versus curved central-slice Simpson integral `impulse` (`+4.48761557882` and `-7.71245715121` at `R = 512`), pointwise pressure gap, strictly positive minimum `Txx_min >= 0.529679809474`, radial variance minimum at `t = 13.5`, and terminal values `end_V, end_X` at `t = 28`.

| $`R`$ | $`\sigma`$ | `theory` | `impulse` | `pressure_gap` | `Txx_min` | `min_V` | `at_min` | `end_V` | `end_X` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `256` | `-1` | `4.48708953093` | `4.48922023896` | `0.000770034763583` | `0.530356716186` | `3.4305580185` | `13.5` | `170.597175997` | `-0.468185205759` |
| `256` | `1` | `-7.72090603899` | `-7.68705332885` | `0.0027221119234` | `0.531418096571` | `3.43652159899` | `13.5` | `169.786527563` | `-1.15286979068` |
| `512` | `-1` | `4.48708953093` | `4.48761557882` | `0.000191404921751` | `0.529679809474` | `3.39613666484` | `13.5` | `170.604276083` | `-0.23405637285` |
| `512` | `1` | `-7.72090603899` | `-7.71245715121` | `0.00068033574737` | `0.529945404551` | `3.39762885807` | `13.5` | `170.401298003` | `-0.576852085213` |

**Table 10 (Package 519 — Post-Hoc Outer Work-Fraction Shift at $`t = 28`$ and $`O(R^{-3})`$ Residual Scaling).**

Post-hoc central-slice exit shift `posthoc` $`= (-12 + I_\sigma/2)/R`$ compared against measured `end_fraction_change`. Doubling `R` from `256` to `512` reduces `residual` by approximately `8x` for both signs (`-3.01130004867e-06 -> -3.75942728652e-07` and `3.86811021335e-05 -> 4.84634598132e-06`).

| $`R`$ | $`\sigma`$ | `end_fraction_change` | `posthoc` | `residual` |
|---:|---:|---:|---:|---:|
| `256` | `-1` | `-0.03811416456` | `-0.0381111532599` | `-3.01130004867e-06` |
| `256` | `1` | `-0.0619162135053` | `-0.0619548946074` | `3.86811021335e-05` |
| `512` | `-1` | `-0.0190559525727` | `-0.01905557663` | `-3.75942728652e-07` |
| `512` | `1` | `-0.0309726009577` | `-0.0309774473037` | `4.84634598132e-06` |

### 3.3 Tier III — Exclusions & Scope Boundaries (`packet_519/REJECTED.md`, `OPEN.md`)

- Closed orbits on the $`m < 1`$ branch are excluded on any fixed finite horizon for large $`R`$; predicting lateral response from pre-contact mechanics and conserved sums is refuted by the $`\sigma = \pm 1`$ pair.
- Zero leading net flux at $`x = 0`$ conceals complete two-stream swap of work $`P`$ in each direction, while finite curvature adds genuine net inward transfer on the central slice.
- Formal extrapolation of $`V_z \to 0`$ ($`O(Z^2)`$) or $`\mathcal{R} \to 0`$ ($`O(R^2)`$) proves no smooth breakdown, and the central-slice PDE runs do not simulate the charged end-caps where $`Q`$ resides (`OPEN-519.1`–`OPEN-519.4`).

---

<a id="p520"></a>
## 4. Package 520: Joint Rotor-Background Currents, Sharp Flux-Work Bounds, and Dipole-Tail Surface Obstructions

### 4.1 Tier I — Exact Jet Projection, Sharp Flux Gap, Repeat Laws, and Dipole Obstruction (`JET.md`, `EDGE.md`, `RETURN.md`, `TAIL.md`)

Over the uniform equatorial rotor background $`N_1 + i N_2 = e^{iat}, N_3 = 0`$ ($`\lvert a\rvert < 1, b = \sqrt{1-a^2}, H_0 = 1/b, q_0 = a/b`$), define $`u = H - H_0`$, $`r = q - q_0`$, available work density $`w = u - a r = H - a q - b \ge 0`$, and available flux $`F = S - a j`$ where $`H j = q S - X^\top (\mathrm{adj}\,C) K`$ ($`K = e_3 \times N`$).

**Theorem 4.1 (Exact Directional Jet Admissibility and Sharp Available-Flux Ceilings; `JET.md`, `EDGE.md`).**
1. *Exact directional projection:* For any unit vector $`n \in S^2`$, a quadruple $`(H > 0, q, s = S_n, l = j_n)`$ is realized by a single smooth jet $`(N, X, \Pi)`$ if and only if there exists $`d \in [1, H - \lvert s\rvert]`$ satisfying both paired inequalities
```math
H^2 \ge (s + d)^2 + \left(q + \frac{q s - H l}{d}\right)^2, \qquad
H^2 \ge (s - d)^2 + \left(q - \frac{q s - H l}{d}\right)^2.
```
Recovery is constructive on the equator with $`K = e_1`$; conversely, $`(H, q, s, l) = (2, 3/4, 0, 3/4)`$ satisfies both individual directional inequalities yet fails the paired test across all $`d \in [1, 2]`$ with margin $`\min(1 + (7/4)^2, 9/4 + 9/4) - 4 = 1/16 = 0.0625 > 0`$.
2. *Exact flux-work gap and sharp limits:* In this directional reduction only, let $`Y=X|_{n^\perp},\ M=I+YY^\top,\ d=\sqrt{\det M},\ Z=M^{-1/2}X_n,\ p=M^{1/2}\Pi/d,\ k=M^{-1/2}K,\ \sigma=s/d,\ h_*=H/d`$. Writing $`G = H - s`$, $`g = G/d \ge 1`$, and $`B = (g p + Z)/h_*`$, the exact identity
```math
G^2 - (q - l)^2 = d^2\left[1 + (g^2 - 1)\frac{\lvert Z\rvert^2 + \sigma^2}{h_*^2} + \lvert B\rvert^2 - (k\cdot B)^2\right]
```
implies $`w - F_n \ge \sqrt{1 + (q-l)^2} - a(q-l) - b \ge 0`$ (strict whenever $`a \neq 0, w > 0`$). For every $`0 < \lvert a\rvert < 1`$, there exists $`c(a) > 0`$ such that $`w - \lvert F\rvert \ge c(a) w/(1+w)`$, with sharp endpoint asymptotics
```math
\limsup_{w \to 0} \frac{\lvert F\rvert}{w} = b, \qquad \liminf_{w \to \infty} (w - \lvert F\rvert) = 1 - b.
```
Moreover, for any $`W_* > 0`$, two-copy antisymmetrized compact smooth Cauchy data achieve $`\int r = \int j = 0`$, zero first moments of $`u, r, S, j`$, $`\int w = W_*`$, and $`\int S/W_* \to e_z`$ via increasing gradients (showing that unit speed cannot be uniformly bounded below `1` without amplitude control).

**Theorem 4.2 (Necessary Relative-Repeat Balance Laws and Smooth Dipole-Tail Obstruction; `RETURN.md`, `TAIL.md`).**
1. *Global repeat laws:* If a smooth free solution on $`\mathbb{R}^3`$ repeats $`(N, \Pi)`$ over $`[0, T]`$ up to translation $`v T`$ and a target rotation compatible with the rotor ($`R_3(aT)`$ for $`a \neq 0`$) with $`0 < W = \int w < \infty`$, then without requiring finiteness of first moments,
```math
\left\langle \int F \right\rangle = v W, \qquad 1 - \lvert v\rvert \ge \frac{c(a)}{W} \left\langle \int \frac{w}{1+w} \right\rangle \quad (a \neq 0),
```
and $`\lvert v\rvert < 1`$ also at $`a = 0`$. When the integrals exist and the separate $`u`$ and $`r`$ boundary terms vanish, $`P = v E`$ and $`\langle\int j\rangle = v Q`$; for a repeating conserved density and flux $`(c,f)`$ such as $`(w,F)`$ with finite spacetime $`L^1`$ norms and integrable absolute first moments, $`\mathrm{sym}\langle\int y \otimes (f - v c)\rangle = 0`$ ($`y = x - vt`$), and, assuming these moments for the work pair, the antisymmetric combined angular momentum $`\Lambda = \langle\int z \times F\rangle`$ ($`z = y - W^{-1}\langle\int y w\rangle`$) obeys the following for a unit axis $`e`$ with finite $`I_e`$ (omit the rotation term if $`I_e=0`$)
```math
\frac{(e\cdot\Lambda)^2}{I_e W} + \lvert v\rvert^2 \le \frac{1}{W} \left\langle \int_{w>0} \frac{\lvert F\rvert^2}{w} \right\rangle \le 1, \qquad I_e = \left\langle \int \lvert e \times z\rvert^2 w \right\rangle.
```
2. *Dipole-tail surface obstruction:* Smooth equatorial data with $`\Pi = q_0 K`$ and harmonic exterior phase $`\theta(x) = \ell\cdot x / \lvert x\rvert^3`$ outside a ball have $`r = 0`$, $`u = w = O(\lvert x\rvert^{-6})`$, $`F = O(\lvert x\rvert^{-9})`$, and vanishing unweighted boundary fluxes, yet nonvanishing coordinate-weighted spherical surface integrals
```math
\lim_{R\to\infty} \int_{\partial B_R} x_i j\cdot n\,dA = \frac{8\pi}{3 b}\ell_i, \qquad \lim_{R\to\infty} \int_{\partial B_R} x_i S\cdot n\,dA = \frac{8\pi a}{3 b}\ell_i,
```
which match the exact discrepancy between spherical-exhaustion momentum $`P = -4\pi a\ell/(3b)`$ and $`\int x u_t = -4\pi a\ell/b`$ and persist on any fixed short smooth time interval by local hyperbolic energy estimates ($`O_T(R^{-6})`$ derivative difference).

### 4.2 Tier II — Independent Pure-Stdlib Recomputations and Tables 11–14

All `256` deterministic 3+1 jets, the exact feasibility/infeasibility controls, all `12` aligned weak/strong jets, and all `8` Gauss–Legendre dipole surface evaluations are independently recomputed from scratch in pure Python stdlib inside `verify_paper_cxvi.py`. Every registered ceiling passed with zero threshold changes: `jet_matrix` $`\le 8.793 \times 10^{-15}`$, `jet_identity` $`\le 1.225 \times 10^{-15}`$, `tail_grid` $`\le 4.797 \times 10^{-14}`$, `tail_green` $`\le 3.908 \times 10^{-14}`$, `tail_w_32` $`\le 8.193 \times 10^{-9}`$, and `weak_ratio_err` $`\le 8.791 \times 10^{-8}`$. All `9` audit mutations were rejected.

**Table 11 (Package 520 — Summary of `256` Deterministic Jet Tests and Dipole Tail-Surface Controls).**

Worst-case Legendre-matrix and exact-identity residuals alongside minimum admissibility margins (`gap`, `cone`, `D`) across all `256` deterministic 3+1 jets, paired with dipole surface quadrature convergence (`grid`, `green`).

| `matrix` | `identity` | `gap` | `cone` | `D` | `grid` | `green` |
|---:|---:|---:|---:|---:|---:|---:|
| `8.79203360535e-15` | `1.22461860103e-15` | `0.00619356296062` | `0.00423098322089` | `0.231171758822` | `4.79616346638e-14` | `3.90798504668e-14` |

**Table 12 (Package 520 — Small-Amplitude Aligned Rotor Jets Approaching the Weak Speed Ceiling $`b = 0.8`$ at $`a = 0.6`$).**

Weak aligned perturbations $`x = -b^2\epsilon, p = a/b + \epsilon`$ for $`\epsilon \in \{1/16, 1/64, 1/256, 1/1024\}`$ at $`a = 0.6, b = 0.8`$: `ratio` $`= \lvert F\rvert/w`$ exceeds `0.8` slightly at finite amplitude (`0.800359268323`) and converges to `0.8` as $`w \to 0`$ (`0.800000087902`).

| $`a`$ | `x` | `p` | `w` | `F` | `ratio` | `loss` |
|---:|---:|---:|---:|---:|---:|---:|
| `0.6` | `-0.04` | `0.8125` | `0.00200087243088` | `0.00160141679479` | `0.800359268323` | `0.000399455636092` |
| `0.6` | `-0.01` | `0.765625` | `0.000125003489108` | `0.000100005603505` | `0.800022497122` | `2.49978856028e-05` |
| `0.6` | `-0.0025` | `0.75390625` | `7.81251370696e-06` | `6.25002195196e-06` | `0.800001406255` | `1.562491755e-06` |
| `0.6` | `-0.000625` | `0.7509765625` | `4.88281303612e-07` | `3.9062508581e-07` | `0.800000087902` | `9.76562178017e-08` |

**Table 13 (Package 520 — Large-Amplitude Aligned Rotor Jets and Vacuum Travelling Waves Approaching Unit Ratio).**

Aligned jets $`x = -p, p \in \{1, 4, 16, 64\}`$ at active rotor $`a = 0.6`$ (constant directional deficit `loss` $`= w - F = 1 - b = 0.2`$, `ratio` reaching `0.999950712209`) contrasted with vacuum $`a = 0`$ (`loss = 0`, `ratio = 1` identically).

| $`a`$ | `x` | `p` | `w` | `F` | `ratio` | `loss` |
|---:|---:|---:|---:|---:|---:|---:|
| `0.6` | `-1` | `1` | `0.6` | `0.4` | `0.666666666667` | `0.2` |
| `0.6` | `-4` | `4` | `13.8` | `13.6` | `0.985507246377` | `0.2` |
| `0.6` | `-16` | `16` | `246.6` | `246.4` | `0.999188969992` | `0.2` |
| `0.6` | `-64` | `64` | `4057.8` | `4057.6` | `0.999950712209` | `0.2` |
| `0` | `-1` | `1` | `1` | `1` | `1` | `0` |
| `0` | `-4` | `4` | `16` | `16` | `1` | `0` |
| `0` | `-16` | `16` | `256` | `256` | `1` | `0` |
| `0` | `-64` | `64` | `4096` | `4096` | `1` | `0` |

**Table 14 (Package 520 — Coordinate-Weighted Dipole Surface Integrals and Green Balance Across Grids and Radii).**

Gauss–Legendre spherical surface integrals (`n = 16, 32; R = 4, 8, 16, 32`) for the smooth harmonic phase dipole $`\theta(x) = z/\lvert x\rvert^3`$ at $`a = 0.6, b = 0.8`$: `u` $`= 2\pi = 6.28318530718`$, `r` $`\to 10\pi/3 = 10.471975512`$, available-flux surface term `w` $`= O(R^{-6})`$ (`8.19234056361e-09` at `R = 32`), spherical momentum `P` $`= -\pi = -3.14159265359`$, and exact Green balance `green = balance` $`= -3\pi = -9.42477796077`$.

| `n` | $`R`$ | `u` | `r` | `w` | `P` | `green` | `balance` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `16` | `4` | `6.28318530718` | `10.4683982017` | `0.00214638615085` | `-3.14159265359` | `-9.42477796077` | `-9.42477796077` |
| `16` | `8` | `6.28318530718` | `10.4719195861` | `3.35555397664e-05` | `-3.14159265359` | `-9.42477796077` | `-9.42477796077` |
| `16` | `16` | `6.28318530718` | `10.4719746381` | `5.24309768575e-07` | `-3.14159265359` | `-9.42477796077` | `-9.42477796077` |
| `16` | `32` | `6.28318530718` | `10.4719754983` | `8.19234054938e-09` | `-3.14159265359` | `-9.42477796077` | `-9.42477796077` |
| `32` | `4` | `6.28318530718` | `10.4683982017` | `0.00214638615085` | `-3.14159265359` | `-9.42477796077` | `-9.42477796077` |
| `32` | `8` | `6.28318530718` | `10.4719195861` | `3.35555397662e-05` | `-3.14159265359` | `-9.42477796077` | `-9.42477796077` |
| `32` | `16` | `6.28318530718` | `10.4719746381` | `5.24309767991e-07` | `-3.14159265359` | `-9.42477796077` | `-9.42477796077` |
| `32` | `32` | `6.28318530718` | `10.4719754983` | `8.19234056361e-09` | `-3.14159265359` | `-9.42477796077` | `-9.42477796077` |

### 4.3 Tier III — Exclusions & Scope Boundaries (`packet_520/REJECTED.md`, `OPEN.md`)

- Separate directional inequalities do not guarantee joint jet realizability; neither $`b`$ nor any uniform constant below `1` bounds $`\lvert F\rvert/w`$ without an amplitude ceiling (finite-amplitude weak jets at `a = 0.6` already exceed `0.8`).
- Finite available work and $`L^1`$ integrability of first moments of $`u, r`$ do not eliminate the coordinate-weighted boundary terms in the separate first-moment balances; no dynamical existence of a translating repeating orbit is established (`OPEN-520.1`–`OPEN-520.4`).

---

<a id="p521"></a>
## 5. Package 521: Counteroriented Area Erasure, Repeated Annular Turnarounds, and Curvature Desynchronization

### 5.1 Tier I — Contact Erasure Law, Exact Sine-Gordon Closure, 3D Annular Lift, and Desynchronization (`CONTACT.md`, `LAW.md`, `LIFT.md`, `STABILITY.md`)

Let $`B_{\mu\nu} = N\cdot(\partial_\mu N \times \partial_\nu N)`$ be the pullback sphere-area 2-form ($`dB = 0`$).

**Theorem 5.1 (Second-Order Area Recovery from Velocity Rotation and Exact Limiting Closure; `CONTACT.md`, `LAW.md`).**
1. *Area recovery at complete erasure:* If $`N(0, x) = N_0`$ is constant on an open region while initial velocity $`V = \Pi/\sqrt{1+\lvert\Pi\rvert^2}`$ is free, then $`B_{ij} = \partial_t B_{ij} = B_{ti} = 0`$ at $`t = 0`$, and the first possible recovery terms are
```math
\frac{1}{2}\partial_t^2 B_{ij} = N_0\cdot(\partial_i V \times \partial_j V), \qquad \partial_t B_{ti} = N_0\cdot(V \times \partial_i V),
```
in the causal domain of the constant initial patch, accompanied by exact time-reversal symmetry $`N(-t, x) = R_{N_0}(\pi) N(t, x)`$, $`\Pi(-t, x) = -R_{N_0}(\pi)\Pi(t, x)`$.
2. *Exact limiting closure on helical annuli:* In cylindrical coordinates with $`\xi = kz, \tau = kt, s = k\rho - M`$, $`\lambda = m/M,\ m\in\mathbb Z\setminus\{0\},\ \eta>0`$, and smooth compactly tapered radial plateau $`\chi_M(s)`$ ($`\lvert s\rvert \le L = \sqrt{M}`$), consider $`N_1 + i N_2 = \sin u(\tau, \xi, s) e^{im\phi}`$, $`u(0) = 0`$, $`u_\tau(0) = 2\eta\,\mathrm{sech}(\eta\xi)\chi_M(s)`$ ($`2k\eta < 1`$). Total linear momentum, spatial/internal angular momentum, and total oriented area vanish identically, and the initial stress-energy tensor is independent of $`m`$. As $`k \to 0, M \to \infty`$, with $`m/M`$ fixed, the pure-root PDE on the plateau interior reduces on fixed time intervals to $`u_{\tau\tau} - u_{\xi\xi} + \lambda^2\sin u\cos u = 0`$ with exact solution $`u = 2\arctan(c(\tau)\,\mathrm{sech}(\eta\xi))`$, where $`c(0)=0,\ c'(0)=\eta,\ c''+(\lambda^2-\eta^2)c=0`$. Its normalized left-half area $`U = (1 - N_3(\tau, \rho, 0))/2 = c^2/(1+c^2)`$, right-half momentum $`P = \int_0^\infty S_*\,d\xi`$ with $`S_*=-u_\tau u_\xi`$, and right-half center $`X=(2\eta)^{-1}\int_0^\infty \xi e_*\,d\xi`$ with $`2e_*=u_\tau^2+u_\xi^2+\lambda^2\sin^2 u`$ obey the exact closed law
```math
P^2 = 4 U(\eta^2 - \lambda^2 U), \qquad U' = (1-U)P, \qquad P' = 2(1-U)(\eta^2 - 2\lambda^2 U), \qquad X - X(0) = -\frac{\log(1-U)}{2\eta}.
```
Three distinct regimes occur at identical initial mechanics: repeated turnarounds ($`\lvert\lambda\rvert > \eta`$, period of $`U`$ equal to $`\pi/\sqrt{\lambda^2-\eta^2}`$, $`U_{\max} = \eta^2/\lambda^2 < 1`$), logarithmic separation ($`\lvert\lambda\rvert = \eta`$), and linear escape ($`\lvert\lambda\rvert < \eta`$, where central pressure $`P'`$ turns negative for $`\eta/\sqrt{2} < \lvert\lambda\rvert \le \eta`$ without reversing $`P > 0`$).

**Theorem 5.2 (Finite-Horizon 3D Annular Lift, Equal-Energy Stability, and Curvature Desynchronization; `LIFT.md`, `STABILITY.md`).**
1. *Prescribed finite turnarounds in 3D:* Fix any $`T > 0`$ and $`\lvert\lambda\rvert > \eta > 0`$. For sufficiently small $`k`$ and large $`M`$, the full three-dimensional pure-root PDE admits a smooth finite-energy solution on $`\lvert\tau\rvert \le T`$ obeying $`\lvert\partial^{\le 2}_{\tau,\xi,s}(u - u_{\lambda_0})\rvert \le C_T e^{-\beta\lvert\xi\rvert}(k^2 + M^{-1})`$ for $`0<\beta<\eta`$ near each interior radius $`\lvert s_0\rvert\le L-T-2`$ ($`\lambda_0 = m/(M+s_0)`$), realizing, by first choosing $`T`$ to contain the desired turns in its interior, any prescribed finite number of genuine right-half center turnarounds in the full 3D energy distribution.
2. *Equal-energy desynchronization stability (`STABILITY.md`):* Perturbing $`u(0) = \delta b(\xi, s)`$ ($`b(0,0) \neq 0, b = 0`$ near $`(0,1)`$) while rescaling initial speed by $`h = 1 + O(\delta^2)`$ to hold exact total energy $`E`$ fixed destroys simultaneous map erasure at $`\tau = 0`$ yet preserves every simple zero of $`P`$ (a turn of the half-center) on $`[0, T]`$ for sufficiently small $`\delta`$.
3. *Exclusion of exact global map return:* When $`k^2 = o(M^{-1/2})`$, the first positive return zeros of $`u(\tau, 0, s_\pm)`$ at $`s_\pm = \pm L/2`$ separate by
```math
\tau_+ - \tau_- = \frac{\pi\lambda^2}{(\lambda^2 - \eta^2)^{3/2}} \frac{L}{M} + O_T(k^2 + M^{-1}) > 0,
```
proving that differing ring circumferences at a common integer winding $`m`$ within each annulus preclude exact homogeneous return of the full map near the first positive limiting return even as the integral half-center repeatedly turns around.

### 5.2 Tier II — Straight-Geometry Pure-Root Controls, Desynchronization Scaling, and Tables 15–18

All preregistered limiting quadratures (`36` rows), straight-geometry full pure-root evolutions (`6` runs, `246` time slices), and curvature-splitting evaluations (`M = 10^4, 10^6, 10^8`) passed every registered threshold with zero modifications: `limit_quad` $`\le 1.951 \times 10^{-9}`$, `limit_grid` $`\le 2.929 \times 10^{-8}`$, `limit_outer` $`\le 2.221 \times 10^{-15}`$, `limit_residual` $`\le 6.662 \times 10^{-16}`$, `full_coarse` $`\le 3.554 \times 10^{-6}`$, `full_grid` $`\le 2.081 \times 10^{-7}`$, `full_outer` $`\le 8.882 \times 10^{-16}`$, `full_drift_40` $`\le 3.299 \times 10^{-11}`$, `full_compat_40` $`\le 5.135 \times 10^{-13}`$, and `split_rel_1e8` $`\le 2.146 \times 10^{-7}`$. Full-PDE deviations from the exact limiting path shrink by `4.04194271915x` upon halving `k` from `0.02` to `0.01`, confirming $`O(k^2)`$ convergence. All `10` audit mutations were rejected.

**Table 15 (Package 521 — Exact Limiting-PDE Right-Half Observables on the Fine Quadrature Grid (`n = 64, R = 32`)).**

Limiting sine-Gordon observables at $`\eta = 12/13`$ across the bound ($`\lambda = l = 1`$, period $`13\pi/5 = 8.16814089933`$, return contact velocity `-1.84615384615`), threshold ($`\lambda = l = 12/13`$), and escape ($`\lambda = l = 11/13`$) branches. At `t = 5`, $`\lambda = l = 11/13`$, central pressure is negative (`-0.0183781137686`) while right-half momentum remains strictly positive (`+0.762834550868`), refuting pressure-sign return criteria.

| $`\tau`$ | $`\lambda`$ | `U` | `P` | `shift` | `pressure` | `E` |
|---:|---:|---:|---:|---:|---:|---:|
| `1` | `1` | `0.447780975447` | `0.850960362117` | `0.321647367055` | `-0.0480330537616` | `3.69230769231` |
| `1` | `0.923076923077` | `0.46006389806` | `0.920127796119` | `0.333831589075` | `0.0734926354255` | `3.69230769231` |
| `1` | `0.846153846154` | `0.471300440942` | `0.98497886025` | `0.34522309559` | `0.187361697085` | `3.69230769231` |
| `5` | `1` | `0.83537089334` | `-0.236226906581` | `0.977199259238` | `-0.26955407844` | `3.69230769231` |
| `5` | `0.923076923077` | `0.955160519961` | `0.382064207984` | `1.68169423241` | `-0.0695602174419` | `3.69230769231` |
| `5` | `0.846153846154` | `0.983479611875` | `0.762834550868` | `2.22254500851` | `-0.0183781137686` | `3.69230769231` |
| `9` | `1` | `0.362967174375` | `0.842682944069` | `0.244255965123` | `0.160706383395` | `3.69230769231` |
| `9` | `0.923076923077` | `0.985717907521` | `0.219048423894` | `2.30140559973` | `-0.0236434982462` | `3.69230769231` |
| `9` | `0.846153846154` | `0.9991637882` | `0.739132133769` | `3.83859050582` | `-0.000967805180459` | `3.69230769231` |

**Table 16 (Package 521 — Full Pure-Root Straight-Geometry Evolutions Across Scale $`k`$, Grid $`n`$, and Cutoff $`R`$).**

Direct integration of the exact pure-root equation on the bound branch ($`\eta = 12/13, \lambda = 1`$), verifying the first return zero (`zero`), negative momentum at $`\tau = 5`$ (`P5`), positive post-contact momentum at $`\tau = 9`$ (`P9`), uniform distance `error` to the exact limiting path (`4.04194271915x` drop from `k = 0.02` to `k = 0.01`), hyperbolicity `D >= 0.994546745562`, energy drift, and compatibility error.

| $`k`$ | `n` | $`R`$ | `zero` | `P5` | `P9` | `error` | `D` | `drift` | `compat` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.02` | `10` | `32` | `8.20131079177` | `-0.230145526985` | `0.837342078079` | `0.0558038371285` | `0.998636686391` | `9.37887478791e-09` | `3.78586051397e-14` |
| `0.02` | `20` | `32` | `8.20131006457` | `-0.23014567067` | `0.837340025616` | `0.0558029864557` | `0.998636686391` | `5.46583001082e-10` | `1.37390099297e-13` |
| `0.02` | `40` | `32` | `8.20131002992` | `-0.230145673591` | `0.837339915869` | `0.0558030138383` | `0.998636686391` | `3.29252181075e-11` | `4.94382312866e-13` |
| `0.02` | `40` | `40` | `8.20131002992` | `-0.230145673591` | `0.837339915869` | `0.0558030138383` | `0.998636686391` | `3.29253291298e-11` | `4.94382312866e-13` |
| `0.04` | `40` | `32` | `8.30357219283` | `-0.211893270864` | `0.808626283307` | `0.230027225119` | `0.994546745562` | `3.19864135179e-11` | `5.13422637738e-13` |
| `0.01` | `40` | `32` | `8.17639135484` | `-0.234706783979` | `0.841520897867` | `0.0138059882873` | `0.999659171598` | `3.29850591285e-11` | `3.25572901971e-13` |

**Table 17 (Package 521 — Quadrature, Full-PDE Convergence, and $`O(k^2)`$ Scaling Summary).**

Global convergence ceilings for limiting-PDE quadratures (`quad`, `grid`, `outer`, `residual`) and full pure-root evolutions (`coarse`, `full_grid`, `full_outer`), with quadratic scale-convergence ratio `4.04194271915` (`k = 0.02` vs. `k = 0.01`).

| `quad` | `grid` | `outer` | `residual` | `coarse` | `full_grid` | `full_outer` | `ratio` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `1.95067628717e-09` | `2.92851045636e-08` | `2.22044604925e-15` | `6.66133814775e-16` | `3.55368612359e-06` | `2.08017628012e-07` | `8.881784197e-16` | `4.04194271915` |

**Table 18 (Package 521 — Curvature-Induced Return-Time Desynchronization Across Annulus Radii $`M`$).**

Local return-time splitting `dt` $`= \tau_+ - \tau_-`$ between $`s_\pm = \pm\sqrt{M}/2`$ versus the leading analytic formula $`\pi\lambda^2/[(\lambda^2-\eta^2)^{3/2}\sqrt{M}]`$ (`leading`), showing $`O(1/M)`$ relative accuracy (`relative = 2.14560672118e-07` at $`M = 10^8`$).

| $`M`$ | `dt` | `leading` | `relative` |
|---:|---:|---:|---:|
| `10000` | `0.553354405158` | `0.552166324795` | `0.00215167117212` |
| `1000000` | `0.055217817241` | `0.0552166324795` | `2.14566053285e-05` |
| `100000000` | `0.00552166443268` | `0.00552166324795` | `2.14560672118e-07` |

### 5.3 Tier III — Exclusions & Scope Boundaries (`packet_521/REJECTED.md`, `OPEN.md`)

- Vanishing spatial area and vanishing first time derivative do not prevent opposite-sign area creation; mechanical contact data plus global conserved sums do not select between return and escape.
- Negative central stress at the interface (`pressure = -0.0183781137686` at `t = 5`, $`\lambda = l = 11/13`$) does not guarantee turnaround (`P = +0.762834550868 > 0`).
- Exact full-map return is excluded on the finite-annulus scaling by radial desynchronization, and no fixed-energy infinite-return periodic orbit is constructed (`OPEN-521.1`–`OPEN-521.4`).

---

<a id="p522"></a>
## 6. Package 522: Moving Work-Quantile Cuts, Global Small-Data Last Encounter, and Archived Focusing Refusals

### 6.1 Tier I — Label-Free Moving-Cut Acceleration, Global Small-Data Separation, and Equal-Energy Counterpair (`CUT.md`, `TOGETHER.md`, `SMALL.md`, `DERIVATION.md`, `PAIR.md`)

For any smooth solution with $`0<E<\infty`$ and compact data (on finite intervals, tails with finite first absolute work moment and vanishing boundary terms also suffice) on $`\mathbb{R}^3`$ with unit axis $`n`$, coordinate $`z = n\cdot x`$, planar integrals $`m(t,z) = \int e\,dA`$, $`p(t,z) = \int S_n\,dA`$, $`h(t,z) = \int T_{nn}\,dA`$, and work-share split $`0 < \alpha_c < 1`$, $`\beta_c = 1 - \alpha_c`$, define the moving quantile cut $`b_c(t)`$ as the left generalized inverse specified by $`\int_{z < b_c} m\,dz = \alpha_c E`$ and the inter-center separation $`X(t)`$ between the right and left share centroids.

**Theorem 6.1 (Exact Moving-Cut Acceleration Law and Necessary Reversal Cost; `CUT.md`, `TOGETHER.md`).**
1. *Exact balance with moving boundary:* The left quantile is `1`-Lipschitz by $`\lvert p\rvert\le m`$. The velocity formula applies where $`m>0`$. The separation identities hold almost everywhere with $`P_+=\int_{z>b_c}p\,dz,\ P_n=\int p\,dz`$ and $`p^2/m=0`$ at $`m=0`$. On smooth compact histories the right-hand side for the acceleration extends continuously across empty cuts.
```math
\dot b_c = \frac{p}{m}\quad(m>0), \qquad X' = \frac{P_+ - \beta_c P_n}{E\alpha_c\beta_c}, \qquad X'' = \frac{\mathcal{T}}{E\alpha_c\beta_c}, \qquad \mathcal{T} = \left.\left(h - \frac{p^2}{m}\right)\right|_{b_c},
```
The exact decomposition uses $`K=V^\top\Lambda V,\ U=G^\top\Lambda G`$ and assigns zero to each local quotient whose denominator vanishes ($`u = S_n/e`$, $`U_\parallel = S_n^2/K`$, $`U_\perp = U_{nn} - U_\parallel \ge 0`$)
```math
\mathcal{T} = \int_{z=b_c} \left(T_{nn} - \frac{S_n^2}{e}\right) dA + \int_{z=b_c} e(u - \dot b_c)^2\,dA, \qquad T_{nn} - \frac{S_n^2}{e} = U_\perp + (d - 1)\left(\frac{U_\parallel}{e} - 1\right).
```
Consequently, reversing separation ($`X' > 0`$) into approach ($`X' < 0`$) strictly requires $`D > 1`$ and nonzero transverse spatial gradients on the moving cut; the nonnegative velocity variance term on the cut bounds the local two-way exchange term $`4\mathcal{F}^2/m`$ ($`\mathcal{F} = \tfrac{1}{2}\int\lvert S_n - \dot b_c e\rvert\,dA`$) from above by Cauchy–Schwarz (zero exchange term on empty cuts). Every resolved count $`N_-`$ of transitions from $`X' \ge v_*`$ to $`X' \le -v_*`$ obeys $`2 v_* E \alpha_c \beta_c N_- \le \int [-\mathcal{T}]_+\,dt \le \int dt\int_{z=b_c}(d - 1)_+\,dA`$.
2. *Spatial concentration and full Cauchy-pair return diagnostic:* For a median split $`\alpha_c=\beta_c=1/2`$ and any center $`a \in \mathbb{R}^3`$ and unit direction $`n`$, $`X_n/2 \le E^{-1}\int\lvert x-a\rvert e\,d^3 x`$; for three orthogonal medians ($`\alpha_c = \beta_c = 1/2`$) intersecting at $`c`$, $`E^{-1}\int\lvert x-c\rvert e\,d^3 x \le \tfrac{1}{2}\sum_{i=1}^3 X_{n_i}`$. In coordinates with $`N_\infty=e_3`$ let $`A=(N_1+iN_2,\Pi_1+i\Pi_2)`$ and $`B=(N_3-1,\Pi_3)`$ be square integrable. Distinguishing energetic recurrence from full field return up to a single target rotation around $`N_\infty`$ is certified by the phase-minimized squared $`L^2`$ distance $`\mathcal{D} = \|B_2 - B_1\|_2^2 + \|A_2\|_2^2 + \|A_1\|_2^2 - 2\lvert\int A_1^\dagger A_2\rvert`$, which vanishes iff both $`N`$ and $`\Pi`$ coincide globally up to that single rotation.

**Theorem 6.2 (Global Small-Data Last-Encounter Theorem and Equal-Energy Opposite-Acceleration Counterpair; `SMALL.md`, `DERIVATION.md`, `PAIR.md`).**
1. *Global small-data late separation:* Let nontrivial compact smooth Cauchy data supported in $`B_R(0)`$ ($`R \ge 1`$) have sufficiently small stereographic norm $`\epsilon = \|u(0)\|_{H^{13}} + \|u_t(0)\|_{H^{12}}`$. Commuted Klainerman vector-field energy estimates ($`\lvert I\rvert \le 12`$) together with weighted Hardy and Sobolev decay $`\|f(t)\|_2 \le C_R A(t)^3 (1+t)^{-2}`$ close globally in time and yield, for all $`t \ge 4(R+1)^2`$,
```math
\int_{\lvert r-t\rvert > R + 2\sqrt{t}} e \le \frac{C_R\epsilon^2}{t}, \qquad \sup_{\omega\in S^2} \int_0^\infty e(t, r\omega) r^2\,dr \le C_R\epsilon^2, \qquad \int \left\lvert S - \frac{x}{t} e\right\rvert \le \frac{C_R\epsilon^2}{\sqrt{t}}.
```
For each fixed split, with $`B = \max(1, C_R\epsilon^2/E)`$ and $`h = 1/(64\pi B)`$, for every $`t \ge t_* = \max\{2(R+1), 3/h, 2\sqrt{B}, 4B/(\alpha_c\beta_c h)\}^2`$, all directions $`n`$ satisfy $`X'(t) \ge h/4 > 0`$ simultaneously, bounding the total number of resolved encounters on the entire future history and forcing the work fraction inside any moving ball of radius $`o(t)`$ to vanish as $`t \to \infty`$.
2. *Equal-density counterpair and insufficiency of $`D > 1`$:* On the great circle $`N = (\sin u, 0, \cos u)`$ with smooth compact radial $`F(r) = a b'(r^2)`$ ($`\int r F\,dr = 0`$), using $`p`$ here for scalar canonical momentum, profiles A ($`u = F(r), p = 0`$) and B ($`u = 0, p = F'(r)`$) share identical $`e = \sqrt{1 + F'^2} - 1`$ and $`S = 0`$ everywhere and zero $`\mathbf{P}, \mathbf{J}, \mathbf{Q}`$, yet have opposite initial median accelerations (on the median plane where $`e>0`$, $`T_{nn} = -e < 0`$ in A vs. $`T_{nn} = e/(1+e) > 0`$ in B); for sufficiently small $`a`$, A later reverses into permanent expansion. Conversely, the longitudinal profile $`u = z\psi(\lvert x\rvert^2), p = 0`$ has $`D = 1 + \psi^2 > 1`$ where $`\psi\ne0`$ on the median plane yet nonnegative $`T_{nn} = 1 - 1/\sqrt{1+\psi^2} \ge 0`$, proving $`D > 1`$ alone is insufficient for compression.

### 6.2 Tier II — Archived Full-Time Refusals, Separate Weak Control, and Tables 19–22

**Transparent refusal disclosure (`AXIS.md`, `FOCUS.md`, `REJECTED.md`):** The original preregistered full-time (`t <= 2`) plan at `a = 0.001` **failed and was rejected** in both numerical formulations (`packet_522/raw/refused.json`): the direct radial stencil exceeded `1e-4` energy drift at slices `15, 31, 22` (A) and `15, 31, 23` (B, with NaN at `n = 512`), and the preregistered regularized `w = r u` formulation (`AXIS.md`) lost hyperbolicity (`minD <= 0`) near `t ~ 0.95` at steps `483, 969, 1944` (`n = 128, 256, 512`) for both A and B. Neither smooth continuation beyond `t ~ 0.95` nor finite-time singularity is claimed (`OPEN-522.3`). Two separate post-refusal checks were registered in `FOCUS.md`: (i) pre-focus `early` (`a = 0.001, t <= 1/2`), which confirmed opposite accelerations (`-2.62300981541` vs. `+2.62058272606`) and velocity reversal of A at `t = 0.15625` while explicitly recording the failed discrete reconstructed initial energy gap `5.55885299569e-07` (`early_gridX` $`\le 1.070 \times 10^{-6}`$, `early_gridV` $`\le 3.690 \times 10^{-7}`$, `early_gridA` $`\le 1.807 \times 10^{-5}`$, `early_outer` $`\le 8.882 \times 10^{-16}`$, `early_drift` $`\le 2.992 \times 10^{-7}`$, `early_balance` $`\le 2.677 \times 10^{-7}`$, `early_charge` $`\le 6.036 \times 10^{-11}`$); and (ii) the separate `weak` pair (`a = 0.00001, t <= 2`, matched discrete initial derivative giving exact `pair_gap = 0`), which passed all thresholds cleanly (`weak_gridX` $`\le 6.999 \times 10^{-6}`$, `weak_gridV` $`\le 1.067 \times 10^{-4}`$, `weak_gridA` $`\le 4.025 \times 10^{-3}`$, `weak_outer` $`\le 3.553 \times 10^{-15}`$, `weak_drift` $`\le 4.197 \times 10^{-7}`$, `weak_balance` $`\le 2.331 \times 10^{-6}`$, `weak_charge` $`\le 2.748 \times 10^{-16}`$), reversing A from `-2.62294013667` to positive expansion by `t = 0.15625` and reaching `VA = 0.998659342416, VB = 0.998512376811` at `t = 2`. All `10` audit mutations were rejected.

**Table 19 (Package 522 — Archived Full-Time Refusals for the Direct Radial Stencil and Regularized $`w = r u`$ Formulation (`a = 0.001, R = 4`)).**

Complete failure ledger for the rejected original `a = 0.001` full-time (`t <= 2`) plan: direct radial stencil first exceeds `1e-4` energy drift at slice `index` (`t`), while the regularized `w = r u` scheme loses hyperbolicity (`minD <= 0`) around `t ~ 0.95` at step `step` (`483, 969, 1944`) across both profiles `A` and `B`.

| `case` | `n` | `index` | $`t`$ | `drift` | `step` | `minD` |
|---|---:|---:|---:|---:|---:|---:|
| `A` | `128` | `15` | `0.46875` | `0.0001020498696` | `483` | `-0.00760411134942` |
| `A` | `256` | `31` | `0.96875` | `0.0610754961338` | `969` | `-0.00106561134838` |
| `A` | `512` | `22` | `0.6875` | `0.00021678808157` | `1944` | `-0.00104622849898` |
| `B` | `128` | `15` | `0.46875` | `0.000100681393173` | `483` | `-0.0175125275578` |
| `B` | `256` | `31` | `0.96875` | `0.0472618323529` | `969` | `-0.00423456931847` |
| `B` | `512` | `23` | `0.71875` | `4.83748752947` | `1944` | `-0.00032701603761` |

**Table 20 (Package 522 — Fine-Grid (`n = 512, R = 4`) Summary for the Early (`a = 0.001, t <= 1/2`) and Separate Weak (`a = 0.00001, t <= 2`) Equal-Energy Pairs).**

Initial energy, initial median separation (`0.788901...` / `0.788918...`), opposite initial accelerations (`-2.62300981541 / +2.62058272606` in `early`, `-2.62294013667 / +2.6229398934` in `weak`), minimum separation, first negative-to-nonnegative velocity crossing `first` (`V < 0` to `V >= 0`: `0.15625` for A; Profile B starts expanding, crosses downward to `V < 0` at `0.15625`, and crosses back upward to `V >= 0` at `0.28125`), and terminal velocity `last` (`0.998659342416` and `0.998512376811` at `t = 2` in `weak`).

| `mode` | `case` | `energy` | `initial` | `force` | `minimum` | `first` | `last` |
|---|---|---:|---:|---:|---:|---:|---:|
| `early` | `A` | `0.00203840158952` | `0.788901072842` | `-2.62300981541` | `0.781987105721` | `0.15625` | `0.0107727675307` |
| `early` | `B` | `0.00203840272264` | `0.788901144714` | `2.62058272606` | `0.788901144714` | `0.28125` | `0.0213229100365` |
| `weak` | `A` | `2.03940142326e-07` | `0.78891807334` | `-2.62294013667` | `0.782014137874` | `0.15625` | `0.998659342416` |
| `weak` | `B` | `2.03940142326e-07` | `0.78891807334` | `2.6229398934` | `0.78891807334` | `0.28125` | `0.998512376811` |

**Table 21 (Package 522 — Convergence, Conservation, Hyperbolicity, and Pair-Energy Gap Verification (`n = 512, R = 4`)).**

Mesh convergence (`gridX`, `gridV`, `gridA`), outer cutoff independence (`outer`), minimum `D`, energy drift, integrated-acceleration balance `balance`, charge conservation `charge`, and discrete initial pair energy gap `pair_gap` (`5.55885299569e-07` failed reconstructed gap in `early`; exact `0` in `weak`).

| `mode` | `case` | `gridX` | `gridV` | `gridA` | `outer` | `D` | `drift` | `balance` | `charge` | `pair_gap` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `early` | `A` | `1.06926102372e-06` | `3.68963361502e-07` | `1.80609462763e-05` | `8.881784197e-16` | `0.98194116684` | `2.99125465286e-07` | `2.6764661365e-07` | `6.0359760737e-11` | `5.55885299569e-07` |
| `early` | `B` | `5.81029007241e-07` | `3.05430664274e-07` | `9.82879871231e-06` | `6.66133814775e-16` | `0.983113754385` | `2.9880268293e-07` | `2.62289126109e-07` | `2.42701421749e-11` | `5.55885299569e-07` |
| `weak` | `A` | `6.99819163064e-06` | `0.000105753865053` | `0.00357645089778` | `3.5527136788e-15` | `0.999798591825` | `4.19670697083e-07` | `2.33080008394e-06` | `2.74764215701e-16` | `0` |
| `weak` | `B` | `6.95219113922e-06` | `0.000106639642768` | `0.0040240713714` | `8.881784197e-16` | `0.999790436887` | `2.98577161995e-07` | `1.86226390575e-06` | `2.03506451768e-16` | `0` |

**Table 22 (Package 522 — Weak-Pair (`a = 0.00001, n = 512, R = 4`) Median Separation and Velocity History Through Reversal to Late Expansion).**

Co-tabulated median separation and velocity of initially compressing profile `A` (`XA, VA`) and initially expanding profile `B` (`XB, VB`) from `t = 0` to `t = 2`: `A` compresses to `0.782014137874` (`t = 0.125`), reverses to positive velocity by `t = 0.15625`, and joins late expansion (`VA = 0.998659342416, VB = 0.998512376811` at `t = 2`).

| $`t`$ | `XA` | `VA` | `XB` | `VB` |
|---:|---:|---:|---:|---:|
| `0` | `0.78891807334` | `0` | `0.78891807334` | `0` |
| `0.03125` | `0.787765083091` | `-0.0666542247722` | `0.79007343549` | `0.0669501903216` |
| `0.0625` | `0.785327517757` | `-0.0807520401101` | `0.792541792037` | `0.0827005322013` |
| `0.09375` | `0.783129805868` | `-0.0554390132455` | `0.794845696501` | `0.0604644789348` |
| `0.125` | `0.782014137874` | `-0.0154553156929` | `0.796174384821` | `0.0240455275465` |
| `0.15625` | `0.782093396233` | `0.0180448706569` | `0.79641278761` | `-0.0064599566369` |
| `0.1875` | `0.782938283433` | `0.0324695734436` | `0.795964353142` | `-0.0188065923383` |
| `0.21875` | `0.783928037119` | `0.0286323780665` | `0.795429425298` | `-0.0131259427303` |
| `0.25` | `0.78466465812` | `0.0187108429862` | `0.795217739927` | `-0.000353142219693` |
| `0.28125` | `0.785159740822` | `0.0143455640801` | `0.795366644127` | `0.00892913417601` |
| `0.3125` | `0.785637666786` | `0.0171714051183` | `0.795731775378` | `0.0141646624633` |
| `0.5` | `0.790449815986` | `0.0108917698857` | `0.799703216146` | `0.0215186660751` |
| `1` | `1.00925227117` | `0.950441689892` | `1.01038195674` | `0.944053926393` |
| `1.5` | `1.50309317209` | `0.99648255439` | `1.50342481386` | `0.996066762891` |
| `2` | `2.00201572396` | `0.998659342416` | `2.00222462832` | `0.998512376811` |

### 6.3 Tier III — Exclusions & Scope Boundaries (`packet_522/REJECTED.md`, `OPEN.md`)

- Full-slice energy density and flux $`(e, S)`$ fail to determine the next sign of width motion; $`D > 1`$ on the cut is necessary but not sufficient for approach.
- Unboundedly late resolved encounters and persistent localization inside moving balls of radius $`o(t)`$ are excluded in the small-data $`H^{13} \times H^{12}`$ class, without transferring `weak` passage results to the rejected `a = 0.001` pair (`OPEN-522.1`–`OPEN-522.4`).

---

<a id="p523"></a>
## 7. Package 523: Axis-Free Compression Envelope, Causal Moving-Plane Tomography, and Two-Compression Single Overlap

### 7.1 Tier I — Upper-Envelope Rotation Cost, Causal Moving-Plane Identities, and Two-Compression Counterexample (`AXES.md`, `TURN.md`, `CAUSE.md`, `SHELLS.md`, `TRACE.md`)

For compact data of positive work, with $`Z=\int x e\,dx`$, given $`0 < \beta < 1`$ and $`K = E\beta(1-\beta)`$, define $`F(n, b, t) = \int (n\cdot x - b)_+ e\,dx + \beta(b E - n\cdot Z)`$, $`X_n = \min_b F/K`$, and the axis-free maximal inter-centroid separation $`L(t) = \max_{\lvert n\rvert = 1} X_n(t)`$ ($`L/2 \le \min_c\langle\lvert x-c\rvert\rangle_e \le 3L/2`$ at $`\beta = 1/2`$).

**Theorem 7.1 (Axis-Free Upper-Envelope Acceleration and Exact Causal Moving-Plane Tomography; `AXES.md`, `TURN.md`, `CAUSE.md`, `TRACE.md`).**
1. *Nonnegative rotation cost and jump convexity:* Let $`J=\int_{n\cdot x>b}S\,dx-\beta\int S\,dx`$, $`J_\perp=J-(J\cdot n)n`$ and $`q=\int_\Sigma y S_n\,dA`$. Along any smooth maximizing branch $`(n(t), b(t))`$ with $`m > 0`$, $`\bar x = \int_\Sigma x e / m`$, $`y = x - \bar x`$, $`\mathcal{C} = \int_\Sigma y y^\top e`$, and $`K L I - \mathcal{C} \succeq 0`$,
```math
(K L I - \mathcal{C}) n' = J_\perp + q, \qquad K L'' = h - \frac{p^2}{m} + (n')^\top (K L I - \mathcal{C}) n'.
```
For two separated non-interacting groups moving on skew lines (`TURN.md`), $`L'' = [\lvert v_1 - v_2\rvert^2 - (n\cdot(v_1 - v_2))^2]/L > 0`$. Even across discontinuous axis jumps, $`K L(t) + \int_0^t (t-s) B_*(s)\,ds`$ ($`B_*(t) = \max_n [-\mathcal{T}_n]_+`$) is convex, so axis-switching alone cannot create approach from separation: every resolved turn $`L' \ge v_* \to L' \le -v_*`$ requires $`\int B_*\,dt \ge 2 K v_*`$.
2. *Causal moving-plane identity and exit tomography:* For initially separated inputs A, B with independent sum of observables indexed `0`, joint evolution indexed `1`, and difference $`\Delta = 1 - 0`$, sweeping any plane $`\Sigma_s: n\cdot x = b + c(s - t)`$ backward at constant speed $`c`$ yields
```math
\Delta F(n, b, t) = \int_0^t (t-s) \int_{\Sigma_s} \Delta(T_{nn} - 2c S_n + c^2 e)\,dA\,ds, \qquad -\Delta F(n_0, b, t) \ge K[L_0(t) - L_1(t)],
```
where the inequality takes $`n_0`$ maximizing the independent separation and $`b`$ minimizing the joint functional at that axis. Also $`L_0(t) \ge \lvert a_A - a_B + t(v_A - v_B)\rvert`$ for $`\beta = E_A/E`$. At any post-contact exit time $`t`$, the scalar and vector moving-plane history integrals $`A_1(n, b) = \int_{t_i}^t (t-s)\int_{\Sigma_s}\Delta(T_{nn} - 2c S_n + c^2 e)\,dA\,ds`$ and $`A_0(n, b) = \int_{t_i}^t\int_{\Sigma_s}\Delta(T n - c S)\,dA\,ds`$ are independent of $`c`$ and for all planes recover the exit differences $`\Delta e,\Delta S`$ via Radon/Fourier inversion:
```math
\partial_b^2 A_1 = \int_{n\cdot x = b} \Delta e\,dA, \qquad -\partial_b A_0 = \int_{n\cdot x = b} \Delta S\,dA.
```

**Theorem 7.2 (Two Full-Direction Compressions from a Single Overlap; `SHELLS.md`).**
For the median split $`\beta=1/2`$ at $`R = 16, C = 5/4`$, let $`f(y) = y\exp(1 - 1/(1-y^2))`$ on $`\lvert y\rvert < 1`$ and take stereographic data $`u=2(N_1+iN_2)/(1+N_3)`$ at $`t = -C`$ matching the separated spherical shells $`u_{\mathrm{lin}} = \varepsilon[f(r - R - t) + e^{i\theta} f(r - R + t)]/r`$ ($`J = 2\int f'^2`$, $`E_{\mathrm{lin}} = 4\pi\varepsilon^2 J`$). For small $`\varepsilon`$, the full pure-root solution obeys $`u - u_{\mathrm{lin}} = O_{R,C}(\varepsilon^3)`$ in $`C^2`$, yielding leading-order size
```math
L_0(t) = R + \frac{1}{2 J}\int f(y)^2 \left(\frac{1}{R+y+t} + \frac{1}{R+y-t}\right) dy, \qquad L_1(t) = L_0(t) + \frac{\cos\theta}{J} \int \frac{f(y-t) f(y+t)}{R+y}\,dy.
```
At $`\theta = 0`$, $`L_0(t)`$ attains a strict global minimum at $`t = 0`$, whereas $`L_1(\pm 1/2) < L_0(0) < L_1(0)`$ with explicit strict gap $`J[L_1(1/2) - L_0(0)] \le [(1/4)(2/3)]/[(R-1)((R-1)^2-1/4)] - (3/32)e^{-18/7}/(R+1/2) < 0`$. Thus a **single** wave crossing generates two full-direction compressions below the independent-sum control minimum, persisting on an open set of small non-parallel perturbations, while $`A_0 = A_1 = 0`$ at $`O(\varepsilon^2)`$ after separation at $`t = 5/4`$ (so any genuine nonlinear exit difference enters at $`O(\varepsilon^4)`$ at earliest).

### 7.2 Tier II — Quadrature Controls, Exit Cancellation, and Tables 23–27

All preregistered moving-plane, interference, rotation, and post-contact tomography tests (`ca97d8d9d`) passed with zero tolerance failures: `profiles_fine` $`\le 7.106 \times 10^{-15}`$, `profiles_grid` $`\le 3.472 \times 10^{-12}`$, `profiles_outer` $`\le 3.553 \times 10^{-15}`$, `plane_fine` $`\le 7.959 \times 10^{-11}`$, `plane_grid` $`\le 8.679 \times 10^{-10}`$, `exit_fine` $`\le 9.347 \times 10^{-16}`$, `exit_grid` $`\le 2.369 \times 10^{-11}`$, `exit_outer` $`\le 3.701 \times 10^{-17}`$, and `turn_err` $`\le 1.446 \times 10^{-9}`$. At `t = 1/2, c = ±1`, omitting the cut-velocity terms produces a discrepancy `3.546e-06` (`-0.0108856122703` vs. `-0.0108891586417`), confirming their structural necessity. All `8` audit mutations were rejected.

**Table 23 (Package 523 — Two-Shell Single-Overlap Leading-Order Size $`L`$ Across Times and Relative Phases (`n = 256, R = 16`)).**

Measured leading-order size `direct` vs. analytic `prediction`, independent-sum `independent` vs. `control`, and normalized energy `E = 34.9422583057`. For `phase = 0` ($`\theta = 0`$), a single overlap produces two minima at `t = ±0.5` (`16.0012988398`) strictly below the control minimum `16.0025428732` (threshold `16.0024736795`, measured gap `0.00124403338341`), separated by the `t = 0` maximum `16.0050857464`, while `phase = 0.5` cancels interference and `phase = 1` reverses it (`16` at `t = 0`).

| $`t`$ | `phase` | `direct` | `prediction` | `independent` | `control` | `E` |
|---:|---:|---:|---:|---:|---:|---:|
| `-1.25` | `0` | `16.0025585693` | `16.0025585693` | `16.0025585693` | `16.0025585693` | `34.9422583057` |
| `-1.25` | `0.5` | `16.0025585693` | `16.0025585693` | `16.0025585693` | `16.0025585693` | `34.9422583057` |
| `-1.25` | `1` | `16.0025585693` | `16.0025585693` | `16.0025585693` | `16.0025585693` | `34.9422583057` |
| `-0.5` | `0` | `16.0012988398` | `16.0012988398` | `16.0025453716` | `16.0025453716` | `34.9422583057` |
| `-0.5` | `0.5` | `16.0025453716` | `16.0025453716` | `16.0025453716` | `16.0025453716` | `34.9422583057` |
| `-0.5` | `1` | `16.0037919033` | `16.0037919033` | `16.0025453716` | `16.0025453716` | `34.9422583057` |
| `0` | `0` | `16.0050857464` | `16.0050857464` | `16.0025428732` | `16.0025428732` | `34.9422583057` |
| `0` | `0.5` | `16.0025428732` | `16.0025428732` | `16.0025428732` | `16.0025428732` | `34.9422583057` |
| `0` | `1` | `16` | `16` | `16.0025428732` | `16.0025428732` | `34.9422583057` |
| `0.5` | `0` | `16.0012988398` | `16.0012988398` | `16.0025453716` | `16.0025453716` | `34.9422583057` |
| `0.5` | `0.5` | `16.0025453716` | `16.0025453716` | `16.0025453716` | `16.0025453716` | `34.9422583057` |
| `0.5` | `1` | `16.0037919033` | `16.0037919033` | `16.0025453716` | `16.0025453716` | `34.9422583057` |
| `1.25` | `0` | `16.0025585693` | `16.0025585693` | `16.0025585693` | `16.0025585693` | `34.9422583057` |
| `1.25` | `0.5` | `16.0025585693` | `16.0025585693` | `16.0025585693` | `16.0025585693` | `34.9422583057` |
| `1.25` | `1` | `16.0025585693` | `16.0025585693` | `16.0025585693` | `16.0025585693` | `34.9422583057` |

**Table 24 (Package 523 — Moving-Plane History Integral at $`t = 1/2`$ ($`\theta = 0`$) vs. Omitted-Speed Distortion (`n = 256`)).**

Exact invariance of the moving-plane history integral `full` across plane speeds `c in {-1, 0, 1}` matching `target = -0.0108891586417` (`plane_fine` $`\le 7.959 \times 10^{-11}`$), whereas omitting the velocity terms (`omitted`) introduces a `3.546e-06` error at `c = ±1`.

| $`c`$ | `full` | `target` | `omitted` |
|---:|---:|---:|---:|
| `-1` | `-0.0108891585622` | `-0.0108891586417` | `-0.0108856122703` |
| `0` | `-0.0108891585622` | `-0.0108891586417` | `-0.0108891585622` |
| `1` | `-0.0108891585622` | `-0.0108891586417` | `-0.0108856122703` |

**Table 25 (Package 523 — Post-Contact Exit Tomography $`A_0, A_1`$ at $`t = 5/4`$ Showing Leading-Order Cancellation (`n = 256`)).**

Both time-weighted (`A1`) and unweighted (`A0`) moving-plane exit integrals vanish to machine precision (`exit_fine` $`\le 9.347 \times 10^{-16}`$) across `c in {-1, 0, 1}` once the linear shells separate, establishing that any residual mechanical difference on the full nonlinear map enters at $`O(\varepsilon^4)`$ at earliest.

| $`c`$ | `A0` | `A1` |
|---:|---:|---:|
| `-1` | `2.04472006975e-16` | `8.50913249549e-16` |
| `0` | `7.93073608315e-16` | `9.34624946262e-16` |
| `1` | `2.04472006975e-16` | `8.50913249549e-16` |

**Table 26 (Package 523 — Axis-Rotation Positive Acceleration Without Interaction at $`t = 1/2`$).**

Exact positive second derivative $`L''(1/2) = 25 / L(1/2)^3 = 0.00318414494638`$ for two separated non-interacting groups moving on skew lines ($`L(t) = \sqrt{(20 - t/4)^2 + (t/4)^2}`$) versus centered finite differences (`fd`) across step sizes `0.25, 0.125, 0.0625` (`turn_err` $`\le 1.446 \times 10^{-9}`$).

| `step` | `exact` | `fd` |
|---:|---:|---:|
| `0.25` | `0.00318414494638` | `0.00318416806601` |
| `0.125` | `0.00318414494638` | `0.00318415072661` |
| `0.0625` | `0.00318414494638` | `0.0031841463915` |

**Table 27 (Package 523 — Quadrature Accuracy and Grid/Outer-Cutoff Convergence Across All Three Tests).**

Fine-grid accuracy (`fine`), coarse-to-medium (`coarse`), medium-to-fine (`grid`), and outer-cutoff (`outer`) maximum discrepancies across `profiles`, `plane`, and `exit` (`plane` outer discrepancy is exact `0`).

| `test` | `fine` | `coarse` | `grid` | `outer` |
|---|---:|---:|---:|---:|
| `profiles` | `7.1054273576e-15` | `1.01597663615e-08` | `3.47100126419e-12` | `3.5527136788e-15` |
| `plane` | `7.95882491855e-11` | `1.90639208067e-07` | `8.67848992323e-10` | `0` |
| `exit` | `9.34624946262e-16` | `4.63729217947e-07` | `2.3687177879e-11` | `3.70074341542e-17` |

### 7.3 Tier III — Exclusions & Scope Boundaries (`packet_523/REJECTED.md`, `OPEN.md`)

- Two full-direction compressions of $`L`$ lying strictly below the independent-sum control do not certify two separate collisions or dynamical replenishment; dropping cut-velocity terms breaks the exact moving-plane history identity.
- Vanishing exit $`\Delta e = \Delta S = 0`$ does not imply equality of full stress tensors or Cauchy maps; no positive finite-energy renewed encounter after genuine separation is constructed here (`OPEN-523.1`–`OPEN-523.4`).

---

<a id="p524"></a>
## 8. Package 524: Unidentified Moving-Window Work Bounds, Speed-Independent Transverse Estimate, and Boundary Counterexamples

### 8.1 Tier I — Target-Field Virial Law, Unidentified-Region Ceilings, Transverse Bound, and Sharp Counterexamples (`BALANCE.md`, `BOUNDS.md`, `TRANSVERSE.md`, `EXAMPLES.md`)

For any smooth fixed tangent vector field $`X`$ on $`S^2`$, define $`J^\mu = X\cdot\Lambda\partial^\mu N`$ ($`J^0 = -X\cdot\Pi`$) and the algebraic density $`g_X = e - \mathrm{tr}\,T_{ij} - \partial_\mu J^\mu = 2b + (I - \nabla X):(dI - \Lambda)`$. Choosing $`X = \nabla_{S^2}(1 - c)`$ ($`c = N\cdot N_\infty`$) gives $`g_X = 2b + (1-c)[2(d-1) - b]`$, which is quartic $`O(\varepsilon^2 e)`$ near vacuum.

**Theorem 8.1 (Disjoint Unidentified Moving-Region Work Bounds and Sharp Dual Relaxation; `BALANCE.md`, `BOUNDS.md`).**
Let $`\{\Omega_i(t)\}`$ be a family with well-defined boundary traces and transport identities (omit zero-mean-work regions) of almost-everywhere pairwise disjoint moving regions on $`[0, T]`$ with arbitrary constant frame velocities $`\lvert v_i\rvert \le 1`$, co-moving coordinate $`y = x - a_i - v_i t`$, time-averaged work $`M_i = \langle\int_{\Omega_i} e\rangle`$, momentum $`P_i = \langle\int_{\Omega_i} S\rangle`$, and $`M_* = \sum M_i`$. With $`L_i^\mu = y_j(T^{\mu j} - v_{i,j} T^{\mu 0}) + J^\mu`$ and $`I_i(t) = \int_{\Omega_i}[y\cdot(S - v_i e) - X\cdot\Pi]`$, exact divergence yields
```math
R_i = \left\langle \int_{\Omega_i} (A + e\lvert v_i - S/e\rvert^2) \right\rangle = M_i - \frac{\lvert P_i\rvert^2}{M_i} + M_i\left\lvert v_i - \frac{P_i}{M_i}\right\rvert^2 = \left\langle \int_{\Omega_i} g_X \right\rangle + r_i,
```
where $`B`$ is the outward normal boundary speed, $`A = e - \lvert S\rvert^2/e`$ (zero in vacuum) and $`r_i = [I_i(T) - I_i(0)]/T + \langle\int_{\partial\Omega_i}(\nu_j L_i^j - B L_i^0)\rangle`$ includes the boundary traction moment. Whenever $`\sum r_i \le \delta`$ and $`G_* = \langle\int [g_X]_+\rangle + \delta`$, without knowing the locations, shapes, or count of $`\Omega_i`$,
```math
\sum (1 - \lvert v_i\rvert)^2 M_i \le G_*, \qquad \sum (1 - \lvert P_i/M_i\rvert^2) M_i \le G_*, \qquad M_* \le \lambda\delta + \left\langle \int [e - \lambda(W - g_X)]_+ \right\rangle \quad (\forall\lambda \ge 0),
```
where $`W = A + e[\lvert S\rvert/e - u]_+^2`$ for any velocity ceiling $`u \le 1`$. If additionally the work dipoles $`D_i = \int_{\Omega_i} y e`$ return with summed weighted boundary flux $`\le \delta_1`$, then $`\sum(1 - \lvert v_i\rvert^2)M_i \le G_* + 2\delta_1`$. The infimum over $`\lambda \ge 0`$ is exact for arbitrary measurable fractional shares $`0 \le f(t,x) \le 1`$ obeying $`\int f(W - g_X)\,dt\,dx/T \le \delta`$.

**Theorem 8.2 (Speed-Independent Transverse-Gradient Bound and Boundary Counterexamples; `TRANSVERSE.md`, `EXAMPLES.md`).**
1. *Speed-independent ceiling:* For every unit vector $`n`$, exact expansion of $`H_0^2 = \det(I + G G^\top) + \lvert\Pi\rvert^2 + \lvert S\rvert^2`$ yields $`\lvert G_\perp\rvert^2 \le B_0 - 1 \le (2+e)(e - \lvert S\cdot n\rvert)`$. With $`Z_n = \tfrac{1}{2}\xi\lvert G_n\rvert^2 - n(G_n\cdot\partial_\xi N)`$ ($`\xi = (I - n n^\top)(x - o(t))`$, $`\mathrm{div}\,Z_n = \lvert G_n\rvert^2 - \partial_{nn} N\cdot\partial_\xi N`$), summed lateral boundary trace $`\langle\sum\int_{\partial\Omega_i} Z_{n_i}\cdot\nu\rangle \le \delta_b`$, and global integrals $`\mathcal{H} = \langle\int (2+e)\lvert x - o\rvert^2\lvert\nabla_x^2 N\rvert^2\rangle`$, $`\mathcal{P} = \langle\int\lvert\Pi\rvert^2\rangle`$,
```math
M_* \le G_* + \sqrt{\mathcal{P}\left(\sqrt{\mathcal{H} G_*} + \delta_b\right)}.
```
On any fixed smooth small-amplitude slab ($`O(\varepsilon)`$ with two derivatives, $`E \asymp \varepsilon^2`$, $`G_* = O(\varepsilon^4)`$, $`\mathcal{H}, \mathcal{P} = O(\varepsilon^2)`$, quiet boundaries $`\delta = \delta_b = 0`$), this forces $`M_*/E = O(\sqrt{\varepsilon})`$ uniformly across all region counts, shapes, and speeds up to unity.
2. *Necessity of both boundary corrections:* Compactifying the exact great-circle null wave $`u = f(z - t)`$ ($`d = 1, g_X = A = 0`$) outside the backward causal cones of the observation cylinders gives: (i) a moving unit cylinder $`\lvert z - v t\rvert \le 2`$ (`0 <= v <= 1`) with zero normal work flux, zero traction, $`\Delta I_1/T = (1-v)^2 M_1`$, $`\Delta D_1/T = (1-v) M_1 \hat z`$, and lateral gradient trace $`\int_{\partial\Omega} Z_{\hat z}\cdot\nu = M_1`$ (violating the speed-independent bound if $`\delta_b`$ is dropped); and (ii) a stationary cylinder $`0 < z < 2\pi, T = 2\pi`$ carrying $`f = \varepsilon\sin(z-t)`$ with exact endpoint recurrence ($`\Delta I = 0`$) and zero net work flux at every instant, yet one cylinder work content entering and one leaving over the period and boundary traction moment $`\langle\int_{\partial\Omega} \nu_j L^j\rangle = M_1`$ (violating the speed-dependent bound if the traction moment is dropped).

### 8.2 Tier II — Archived First-Run Bug Disclosure, Complete Pure-Stdlib Recomputations, and Tables 28–33

**Transparent first-run rejection disclosure (`REJECTED.md`, `packet_524/raw/failed.json`):** Prior to the accepted run, the initial computation (`bd61950ac`, output preserved verbatim in `packet_524/raw/failed.json`) was rejected for two coding bugs: (i) using the wrong sign `y + (1 - v)t` in the co-moving argument, yielding `dD = -0.5` and `dI = -0.25` at `v = 0.5`; and (ii) failing to zero fractional shares above the cut index (`f[cut+1:] = 0`), yielding a spurious relaxation gap `0.09903269234099443`. Both implementation bugs were fixed without altering any formula, window, or threshold. Every single value in `packet_524/raw/data.json` (`256` jets, LP dual, and `4` window grids) is recomputed from scratch in pure stdlib inside `verify_paper_cxvi.py`, satisfying `jet_root` $`\le 8.882 \times 10^{-15}`$, `jet_eval` $`\le 7.772 \times 10^{-16}`$, `jet_energy` $`\le 7.855 \times 10^{-15}`$, `jet_trace` $`\le 4.441 \times 10^{-15}`$, `jet_square` $`\le 1.111 \times 10^{-15}`$, `ratio_err_512` $`\le 8.327 \times 10^{-17}`$, `ratio_err_512_r3` $`\le 2.776 \times 10^{-17}`$, `window_grid` $`\le 1.999 \times 10^{-14}`$, and `window_outer` $`\le 1.111 \times 10^{-16}`$. All `8` audit mutations were rejected.

**Table 28 (Package 524 — Moving-Cylinder Null-Wave Counterexample Ratios Across Frame Speeds (`n = 512, radius = 2`)).**

Compactified null wave in a unit-radius cylinder moving at speed `v in {1, 0.9, 0.5}`: mass `M = 0.1485610947` is conserved (`end = 1`), lateral gradient boundary ratio `Z = 1` stays nonzero despite vanishing normal flux/traction, while co-moving dipole and virial-integral shifts match exact `dD = 1 - v` and `dI = (1 - v)^2` (`0, 0.1, 0.5` and `0, 0.01, 0.25`).

| `M` | `Z` | `dD` | `dI` | `end` | $`v`$ |
|---:|---:|---:|---:|---:|---:|
| `0.1485610947` | `1` | `0` | `0` | `1` | `1` |
| `0.1485610947` | `1` | `0.1` | `0.01` | `1` | `0.9` |
| `0.1485610947` | `1` | `0.5` | `0.25` | `1` | `0.5` |

**Table 29 (Package 524 — Stationary Periodic-Train Window Counterexample Ratios (`n = 512`, $`T = 2\pi`$)).**

Periodic wave train in a stationary cylinder (`v = 0`, $`T = 2\pi`$): exact endpoint recurrence (`start = end = 1, dI = 0`) and zero net work flux (`net = -9.01299524742e-18`), yet `100%` replacement (`incoming = 1`) and unit traction-moment boundary integral (`traction = 1`).

| `dI` | `end` | `incoming` | `net` | `start` | `traction` |
|---:|---:|---:|---:|---:|---:|
| `0` | `1` | `1` | `-9.01299524742e-18` | `1` | `1` |

**Table 30 (Package 524 — Minimum Pointwise Admissibility and Positivity Margins Across `256` Deterministic Jets).**

Strict positivity margins across all `256` deterministic 3+1 jets (`D >= 1.72050482516`, `e >= 0.409739918165`, `area >= 0.00429953113639`, `cone >= 0.187408070116`, `transverse >= 0.104371550619`).

| `D` | `e` | `area` | `cone` | `transverse` |
|---:|---:|---:|---:|---:|
| `1.72050482516` | `0.409739918165` | `0.00429953113639` | `0.187408070116` | `0.104371550619` |

**Table 31 (Package 524 — Maximum Pointwise Identity Residuals Across `256` Deterministic Jets).**

Worst-case identity residuals across all `256` deterministic jets for determinant factor (`root`), Legendre current (`jet`), energy identity (`energy`), virial trace (`trace`), and moving-frame square completion (`square`).

| `root` | `jet` | `energy` | `trace` | `square` |
|---:|---:|---:|---:|---:|
| `8.881784197e-15` | `7.77156117238e-16` | `7.85482789922e-15` | `4.4408920985e-15` | `1.11022302463e-15` |

**Table 32 (Package 524 — Fractional-Share Dual Relaxation Saturation Test (`256` Jets, Zero Duality Gap)).**

Exact saturation of the fractional-share linear-program upper bound (`work = upper = 77.8686454726` at `delta = 18.7322204975, multiplier = 1.74155170855`, `error = 0`), contrasting with the archived rejected first-run bug `0.099032692341` in `packet_524/raw/failed.json`.

| $`\delta`$ | `error` | `multiplier` | `upper` | `work` |
|---:|---:|---:|---:|---:|
| `18.7322204975` | `0` | `1.74155170855` | `77.8686454726` | `77.8686454726` |

**Table 33 (Package 524 — Window-Ratio Convergence Across Grids and Cylinder Half-Lengths).**

Maximum deviation across all moving-pulse and stationary-train normalized ratios (`n = 128, 256, 512`, cylinder half-length `radius = 2, 3`), with fine-pair discrepancy `1.99840144433e-14` (`window_grid` $`\le 1.999 \times 10^{-14}`$) and half-length extension discrepancy `1.11022302463e-16` (`window_outer` $`\le 1.111 \times 10^{-16}`$).

| `n` | `radius` | `error` |
|---:|---:|---:|
| `128` | `2` | `4.09491149322e-10` |
| `256` | `2` | `1.99840144433e-14` |
| `512` | `2` | `8.32667268469e-17` |
| `512` | `3` | `2.77555756156e-17` |

### 8.3 Tier III — Exclusions & Scope Boundaries (`packet_524/REJECTED.md`, `OPEN.md`)

- Total momentum cannot replace the sum of regional momentum norms; signed net work flux across a window boundary does not control boundary traction moments, and vanishing normal flux does not imply spatial silence on the boundary.
- The upper bounds apply to time-averaged work on a finite smooth slab and certify neither existence of returning regions nor dynamical self-organization of renewed encounters (`OPEN-524.1`–`OPEN-524.4`).

---

<a id="p525"></a>
## 9. Package 525: Exterior Plane-Transport Regeneration, Storage Balance, and Dipole Remainder

### 9.1 Tier I — Exact Retarded Plane Transport, Exterior Storage Remainder, and Bidirectional Controls (`PLANES.md`, `STORE.md`, `PULSE.md`, `DIPOLE.md`)

Under initial exterior silence ($`N = N_\infty, N_t = 0`$ for $`r>R_0`$ with $`R_0<R`$), work with the logarithmic coordinate $`u = \log_{N_\infty} N`$ on $`r \ge R`$ where the map avoids the antipode (or $`N - N_\infty`$ globally), effective source $`F = (\partial_t^2 - \Delta) u`$ (which is cubic $`O(\lvert\partial u\rvert^2\lvert\partial^2 u\rvert + \lvert u\rvert\lvert\partial u\rvert^2)`$ in logarithmic coordinates), and exterior Radon plane-transport fields ($`\lvert s\rvert \ge R`$)
```math
A(t, n, s) = \frac{1}{4\pi} \partial_s \mathcal{R}(u_t - \partial_n u), \qquad B(t, n, s) = \frac{1}{4\pi} \partial_s \mathcal{R} F, \qquad (\partial_t + \partial_s) A = B.
```

**Theorem 9.1 (Retarded Exterior Origin, Nonnegative Storage Remainder, and Replenishment Ceiling; `PLANES.md`, `STORE.md`).**
1. *Exact retarded incoming amplitude and post-exit isolation:* For $`a_R(t, n) = A(t, n, -R)`$, $`i_R = \int \lvert a_R\rvert^2\,d\Omega_n`$, $`o_R = \int \lvert A(t, n, R)\rvert^2\,d\Omega_n`$, and $`X_\pm^2(t) = \int_{\pm s > R} \lvert A\rvert^2\,ds\,d\Omega_n`$,
```math
a_R(t, n) = \int_0^t B(\tau, n, -R - t + \tau)\,d\tau, \qquad \left(X_-^2(t_1) + \int_{t_0}^{t_1} i_R\,dt\right)^{1/2} \le X_-(t_0) + \frac{1}{2} \int_{t_0}^{t_1} \|F(t)\|_{L^2(r>R)}\,dt,
```
with $`X_-(0) = 0`$. Whenever $`t > 2 t_* + R_0 - R`$, every contributing source in $`a_R(t, n)`$ acts strictly after $`t_*`$.
2. *Exact sphere-plus-storage balance:* Write $`E_R=\int_{r<R} e\,dx,\ p=(u_t,\nabla u),\ q=(F,0),\ E_{0,\mathrm{ext}}=\tfrac12\int_{r>R}\lvert p\rvert^2\,dx,\ S_{0,r}=-u_t\cdot u_r`$. With $`K`$ the plane transform $`(v,H)\mapsto(4\pi)^{-1}\partial_s\mathcal R(v-Hn)`$ (zero extension of exterior data, then restriction to $`\lvert s\rvert>R`$), put $`\mathcal C(p,q)=\tfrac12\langle p,q\rangle-\langle Kp,Kq\rangle`$ using unweighted real integrals. The exterior quadratic remainder $`C = E_{0,\mathrm{ext}} - X_-^2 - X_+^2 \ge 0`$ and combined functional $`U = E_R + C \ge E_R`$ satisfy the exact identity
```math
\dot U = i_R - o_R + m_R + 2\mathcal{C}(p, q), \qquad m_R = \int_{r=R} (S_{0,r} - S_r)\,dA, \qquad \lvert 2\mathcal{C}(p, q)\rvert \le \sqrt{2 C}\,\|F\|_{L^2(r>R)},
```
yielding for $`L_I = \int_I \|F\|_{L^2(r>R)}`$, $`M_I = \int_I [m_R]_+`$, and $`Y = \max_I \sqrt{U}`$ both the future interior ceiling $`\sqrt{E_R(t)} \le Y \le L_I/\sqrt{2} + \sqrt{U(t_0) + (X_-(t_0) + L_I/2)^2 + M_I + L_I^2/2}`$ and the finite-replenishment count bound
```math
N W \le \left(X_-(t_0) + \frac{L_I}{2}\right)^2 + M_I + \sqrt{2}\,Y L_I
```
over any $`N`$ disjoint intervals on which $`E_R`$ increases by at least $`W>0`$ without net depletion of $`C`$. For arbitrary smooth compact small data $`O(\varepsilon)`$ in $`r < R_0`$, in logarithmic coordinates on a fixed smooth interval ending at $`T`$, after direct exit ($`t_0 > R + R_0`$), $`U(t_0), X_-^2(t_0) = O_T(\varepsilon^6)`$, $`L_{[t_0, T]} = O_T(\varepsilon^3)`$, and $`M_{[t_0, T]} = O_T(\varepsilon^{12})`$, bounding all subsequent interior work and $`C`$ restoring gains by $`O_T(\varepsilon^6)`$ ($`O_T(\varepsilon^4)`$ of initial energy if $`E\asymp\varepsilon^2`$).

**Theorem 9.2 (Bidirectional Radial Separation of Flux vs. Signal and Dipole Velocity Storage; `PULSE.md`, `DIPOLE.md`).**
1. *Radial controls:* On a single great circle with $`w_* = r u`$, $`C(t) = 2\pi R u(t, R)^2`$ and $`\dot E_R = (i_R - o_R - \dot C)/\sqrt{1 + u_r^2 - u_t^2}`$. Use $`u=\varepsilon w+\varepsilon^3 z+O_T(\varepsilon^5)`$ for data scaled linearly in the angle and its time derivative. For a nonnegative nontrivial outgoing radial bump $`w = f(r-t)/r`$ ($`f \ge 0, f \not\equiv 0`$, `supp f` in $`(a, b) \subset (0, R_0)`$): (i) on the rising shoulder $`0 < f' < f/R`$, interior work increases at $`O(\varepsilon^2)`$ ($`[\varepsilon^2]\dot E_R = 4\pi(f f'/R - f'^2) > 0`$) while $`[\varepsilon^2]i_R = 0`$ (funded strictly by $`[\varepsilon^2]\dot C = -4\pi f f'/R < 0`$); (ii) after direct exit ($`t > R + b`$), cubic exterior self-source generates a genuine incoming signal $`[\varepsilon^3] a_R = Z(t+R)/2`$ with $`Z(h) = -16\int f f'^2 (h+s)^{-4}\,ds + \frac{128}{3}\int f^3(h+s)^{-6}\,ds = -16 h^{-4}\int f f'^2\,ds + O(h^{-5}) < 0`$ for sufficiently large fixed $`t`$ ($`h = t + R`$), where $`z_t > 0, z_r < 0`$ forces interior work to decrease strictly at $`O(\varepsilon^6)`$.
2. *First-angular-order dipole storage:* For $`u = x_3\phi(r)`$, $`u_t = x_3\psi(r)`$, and $`J_\psi(r) = \int_r^\infty \rho\psi(\rho)\,d\rho`$, exact integration gives
```math
C = \frac{2\pi}{3}\left[R J_\psi(R)^2 + 2 R^3 \phi(R)^2\right].
```
For a quiet-start outgoing dipole $`w = \partial_3[f(r-t)/r]`$, $`J_\psi(R) = f'(R-t)/R`$, so at the rising-shoulder zero-crossing $`f'(R-t) = f(R-t)/R \neq 0`$, the leading sphere value vanishes ($`\phi(R) = 0`$, $`u(t, R) = O(\varepsilon^3)`$) and $`[\varepsilon^2] i_R = 0`$, yet $`[\varepsilon^2]C = 2\pi f'^2/(3R) > 0`$ at second order, proving that sphere-trace value alone misses exterior stored work.

### 9.2 Tier II — Archived Dipole Grid Refusal, Preregistered Refinement, and Tables 34–38

**Transparent initial-grid rejection disclosure (`REFINE.md`, `packet_525/raw/first.json`):** The first dipole calculation at `n = 512` (preserved verbatim in `packet_525/raw/first.json`, SHA-256 `495f81ef58c66b4f16a76eadef2c0a3296ca94921a56453063459cf8dbdb721a`, matching the first four grids of `packet_525/raw/data.json` identically) failed both `Jerr` (`1.05001984885e-09 > 1e-9`) and `step` (`4.28767388355e-06 > 1e-7`) due to cancellation between quantities exceeding `1352`. Preregistered refinement (`d40c3ff5e`, `REFINE.md`) adding `n = 1024, 2048` at unchanged formulas and tolerances passed every check cleanly: `shoulder_inc` $`\le 2.421 \times 10^{-33}`$, `shoulder_bal` $`\le 0`$ (exact zero), `rad_ray_2048` $`\le 1.950 \times 10^{-16}`$, `rad_flow_2048` $`\le 2.129 \times 10^{-16}`$, `rad_step_2048` $`\le 9.290 \times 10^{-16}`$, `rad_outer_2048` $`\le 9.290 \times 10^{-16}`$, `dip_Cerr_2048` $`\le 9.604 \times 10^{-12}`$, `dip_Jerr_2048` $`\le 6.252 \times 10^{-14}`$, `dip_step_2048` $`\le 1.460 \times 10^{-10}`$, and `dip_outer_2048` $`\le 2.274 \times 10^{-13}`$. An early zero-mutation division-by-zero edge case in the audit metric was repaired by returning infinite relative error for zero denominators without modifying tolerances or data. All `8` audit mutations were rejected.

**Table 34 (Package 525 — Direct-Pass Second-Order Shoulder Balance (`s = (3 - 1/32)/2, R = 3`)).**

On the rising shoulder of an outgoing radial pulse, sphere work grows at second order (`direct = balance = +0.32686486493`) while incoming plane amplitude vanishes (`incoming = 2.42019494585e-33`); the increase is funded strictly by depletion of the exterior storage remainder (`dC = -0.523598275605`, `outgoing = 0.196733410675`).

| `balance` | `dC` | `direct` | `incoming` | `outgoing` |
|---:|---:|---:|---:|---:|
| `0.32686486493` | `-0.523598275605` | `0.32686486493` | `2.42019494585e-33` | `0.196733410675` |

**Table 35 (Package 525 — Late Third-Order Exterior Signal and Sixth-Order Sphere Balance (`n = 2048, pad = 0`)).**

After the direct radial wave exits ($`t = 10, 12`$), exterior cubic nonlinearity generates a strictly nonzero incoming signal (`ray = parts = -0.000466568637084` and `-0.000278126128216`; `incoming = 2.73552663689e-06` and `9.72060831961e-07`), yet sphere work strictly decreases (`direct = balance = -6.36640129128e-05` and `-9.06932224158e-06`).

| $`t`$ | `ray` | `parts` | `incoming` | `outgoing` | `dC` | `direct` | `balance` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `10` | `-0.000466568637084` | `-0.000466568637084` | `2.73552663689e-06` | `0.000197768882524` | `-0.000131369342974` | `-6.36640129128e-05` | `-6.36640129128e-05` |
| `12` | `-0.000278126128216` | `-0.000278126128216` | `9.72060831961e-07` | `3.6319826992e-05` | `-2.62784439185e-05` | `-9.06932224158e-06` | `-9.06932224158e-06` |

**Table 36 (Package 525 — First-Angular-Order Dipole Exterior Remainder $`C > 0`$ at Vanishing Sphere Value and Peak (`n = 2048, pad = 0`)).**

Quiet-start outgoing dipole evaluated at the sphere zero-crossing (`x = -0.0822107065123, t = 1.54110535326`, where `phi = 2.08166817117e-17` and `i = 3.30437283273e-30`) and at the pulse peak (`x = 0, t = 1.5`, where `J = 2.77062082767e-14`): in both cases `diff = e0 - xp - xm` matches the analytic formula `edge` (`0.0765216732609` vs. `0.0765216732515` and `0.155140377963` vs. `0.155140377955`).

| `x` | $`t`$ | $`\phi`$ | `J` | `e0` | `xp` | `diff` | `edge` | `i` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `-0.0822107065123` | `1.54110535326` | `2.08166817117e-17` | `0.110357612115` | `1352.58113192` | `1352.50461025` | `0.0765216732609` | `0.0765216732515` | `3.30437283273e-30` |
| `0` | `1.5` | `-0.037037037037` | `2.77062082767e-14` | `1341.4897517` | `1341.33461132` | `0.155140377963` | `0.155140377955` | `0` |

**Table 37 (Package 525 — Radial Late-Signal Relative-Error Convergence (`n = 512` and `n = 2048`)).**

Relative discrepancies between ray-integral and integration-by-parts cubic amplitudes (`ray`), exact vs. direct sixth-order balance (`flow`), grid halving (`step`), and padding extension (`outer`) at both preregistered (`n = 512`) and refined (`n = 2048`) resolutions.

| `n` | `ray` | `flow` | `step` | `outer` |
|---:|---:|---:|---:|---:|
| `512` | `1.0885740432e-12` | `9.3395396557e-16` | `1.6695186708e-12` | `1.12074475868e-15` |
| `2048` | `1.94911959448e-16` | `2.1287579177e-16` | `9.28924912481e-16` | `9.28924912481e-16` |

**Table 38 (Package 525 — Dipole Absolute-Error Convergence Showing Rejected Grid `512` and Accepted Grid `2048`).**

Absolute discrepancies for the dipole exterior remainder (`Cerr`, `Jerr`, `step`, `outer`): the initial `n = 512` run (`packet_525/raw/first.json`) failed both `Jerr` (`1.05001984885e-09 > 1e-9`) and `step` (`4.28767388355e-06 > 1e-7`), whereas the preregistered refinement to `n = 2048` passed every threshold (`Cerr <= 9.604e-12`, `Jerr <= 6.252e-14`, `step <= 1.460e-10`, `outer <= 2.274e-13`).

| `n` | `Cerr` | `Jerr` | `step` | `outer` |
|---:|---:|---:|---:|---:|
| `512` | `3.99424661401e-09` | `1.05001984885e-09` | `4.28767388355e-06` | `0` |
| `2048` | `9.60317936283e-12` | `6.25194340742e-14` | `1.45973899635e-10` | `2.27373675443e-13` |

### 9.3 Tier III — Exclusions & Scope Boundaries (`packet_525/REJECTED.md`, `OPEN.md`)

- Neither inward sphere work flux nor nonzero incoming plane square implies the other; arbitrary nonzero initial exterior velocities cannot be misattributed to initially silent exterior evolution.
- The exterior remainder $`C`$ and plane squares are coordinate-dependent diagnostics (in $`N - N_\infty`$, a normal quadratic correction enters), not independently conserved object works, and neither `i_R` nor `C`-restoration certifies full Cauchy-pair reconstruction (`OPEN-525.1`–`OPEN-525.4`).

---

## 10. Cross-Package Synthesis Across Packages `518–525`

Viewed together, Packages `518–525` establish a unified diagnostic and obstruction architecture for open three-dimensional localization, encounters, and recurrence inside the unmodified pure-root action $`\mathcal{L}_0 = 1 - \sqrt{D}`$:

1. **Mechanical underdetermination across all four regimes:** Identical global Noether budgets $`(E, Q, J_z, \mathbf{P}, H)`$ plus zero radial force admit all three signs of initial width acceleration in both symmetry classes (§2); identical pre-contact mechanical densities and sums admit opposite-sign lateral impulses (§3); identical contact stress-energy tensors admit repeated turnarounds, logarithmic separation, or linear escape in the limiting model depending on target-velocity rotation (§5); and identical full-slice $`(e, S)`$ profiles admit opposite initial median accelerations (§6).
2. **Sharp structural costs of reversal and return:** Turning a moving work-quantile cut from separation to approach strictly requires $`D > 1`$ and transverse gradients (§6); maximizing over all axes adds only nonnegative rotation cost without permitting jump-driven approach (§7); relative repetition on an active rotor with finite positive work enforces $`1 - \lvert v\rvert \ge c(a)\langle\int w/(1+w)\rangle/W`$ and, under the moment hypotheses, joint rotation-translation ceilings (§4); and returning unidentified moving regions obey both speed-weighted and speed-independent transverse-gradient bounds (§8), provided boundary traction moments and lateral gradient traces are accounted for.
3. **False recurrence and exterior storage diagnostics:** Two full-direction compressions below the independent-sum control can arise from a single wave overlap with vanishing $`O(\varepsilon^2)`$ exit tomography (§7); inward work flux on a sphere can be paid strictly by exterior storage depletion $`\dot C < 0`$ with zero quadratic coefficient of the incoming square, while genuine exterior cubic regeneration can arrive during interior work loss (§9); and on the annuli of Theorem 5.2 with $`k^2=o(M^{-1/2})`$, curvature-driven radial desynchronization blocks exact global map return near the first positive limiting return even while integral half-centers repeatedly turn around (§5).
4. **Global small-data dispersion vs. strong-field open frontier:** Nontrivial small smooth compact data satisfy global smoothness, $`O(t^{-1})`$ shell localization, finite last-encounter horizons per fixed split in all directions (§6), $`O(\sqrt{\varepsilon})`$ returning work shares on fixed smooth slabs small through two derivatives with $`E\asymp\varepsilon^2,\ \delta=\delta_b=0`$ (§8), and $`O_T(\varepsilon^6)`$ post-exit exterior regeneration ceilings in logarithmic coordinates on fixed intervals (§9). Whether a single fixed finite-energy strong preparation can sustain unboundedly many smooth turnarounds without radial desynchronization, core loss, or origin-focusing breakdown remains the central open frontier captured by the `32` items of Section 11.

---

## 11. Unified Tier-III `OPEN` Ledger (Packages `518–525`, `32` Items)

**Table 39 (Unified `32`-Item `OPEN` Ledger Across Packages `518–525`).**

Complete cross-package inventory of all `32` unresolved pure-PDE questions recorded verbatim in the bundled `packet_518..525/OPEN.md` primary ledgers (`4` items per package).

| Open ID | Pkg | Unresolved Pure-PDE Problem | Archive Source | Status |
|---|---:|---|---|---|
| `OPEN-518.1` | 518 | Determine whether, under identical zero initial radial force and fixed budgets, the intrinsic geometric cross-section of the linked core itself can reverse simultaneously with total work variance, since the current outer shell carries little work yet dominates the transverse second moment. | `packet_518/OPEN.md` | OPEN |
| `OPEN-518.2` | 518 | Analyze the post-exchange evolution across the intermediate surface using both boundary flux terms while tracking smooth existence time under plateau compression, where small outer-layer scale `d` may permit only a very short smooth horizon. | `packet_518/OPEN.md` | OPEN |
| `OPEN-518.3` | 518 | In symmetry class (b), rank two of the axial moments is achieved at arbitrarily small azimuthal modulation; determine the minimal work cost of sustaining a fixed nonzero `J_z + Q` as the modulation vanishes, beyond the profile-dependent Cauchy bound. | `packet_518/OPEN.md` | OPEN |
| `OPEN-518.4` | 518 | Establish whether repeated reversals can be stabilized and resolve the unseparated regime where the bulk of the transverse second moment belongs directly to the degree and charge-carrying support rather than a separate outer layer. | `packet_518/OPEN.md` | OPEN |
| `OPEN-519.1` | 519 | Assess whether repeated encounters require a comparable fraction of internal charge `Q` inside the active overlap region, since the present two-layer tube stores `Q` in the end-caps (`Q/E = O(L_z/Z) -> 0`) and end-cap signals reach the center on time scales `O(Z)` beyond the current error bound. | `packet_519/OPEN.md` | OPEN |
| `OPEN-519.2` | 519 | Evaluate the difference between entry and exit end-cap contributions of order `L_z^{-2}` weighted by `L_z/Z` (net `O(1/R)`) before extending the post-hoc central-slice outer-fraction shift coefficient to the full three-dimensional volume. | `packet_519/OPEN.md` | OPEN |
| `OPEN-519.3` | 519 | Distinguish loss of single-valued graph invertibility from genuine smooth-graph flux reversal as the peak gradient parameter `m` approaches unity and the uniform lower bound on `X_v` degenerates. | `packet_519/OPEN.md` | OPEN |
| `OPEN-519.4` | 519 | Resolve whether a balanced small tube of Package 518 can self-prepare a second counterpropagating encounter on a controlled horizon, contrasting with the present large-radius control where flux arrangement excludes return. | `packet_519/OPEN.md` | OPEN |
| `OPEN-520.1` | 520 | Determine the sharp attainable speed range for genuinely repeating solutions on the active rotor background, since current results prove necessary conditions and single-slice sharpness (`Q = 0`) without constructing even a single dynamic repeat. | `packet_520/OPEN.md` | OPEN |
| `OPEN-520.2` | 520 | With fixed nonzero `Q` and vanishing surface terms, determine whether the translation speed can approach unity under bounded available work and controlled spatial tail, given that charge placed in a wide weak region with zero `j` supplies no average current `v Q`. | `packet_520/OPEN.md` | OPEN |
| `OPEN-520.3` | 520 | Test global period-wide compatibility of a far-field `O(R^{-2})` phase dipole with the full PDE for a translating repeating solution; short-time admissibility is proved, while persistence, recurrence, or exclusion over a full period remains open. | `packet_520/OPEN.md` | OPEN |
| `OPEN-520.4` | 520 | Determine sharpness of the joint translation-rotation inequality for a prescribed nonzero combined angular momentum with non-uniform flux direction `F`, incorporating the symmetric first-moment constraint and stress-tensor balance. | `packet_520/OPEN.md` | OPEN |
| `OPEN-521.1` | 521 | Determine how many subsequent encounters occur for a fixed finite energy budget and a single fixed finite annulus geometry, since the finite-annulus lift re-selects `k, M` with growing energy `E ~ 16 pi eta M^{3/2}/k` as the target horizon `T` increases. | `packet_521/OPEN.md` | OPEN |
| `OPEN-521.2` | 521 | Determine the time scale on which radial energy exchange alters the curvature-induced return-time shift across radii, and distinguish intrinsic dynamical suppression from artificial initial tuning of `(m/(M+s))^2 - eta(s)^2 = const`. | `packet_521/OPEN.md` | OPEN |
| `OPEN-521.3` | 521 | Investigate whether counteroriented velocity rotation can survive or emerge after several passes once the exact helical symmetry is removed, going beyond finite-turn stability within the symmetric class. | `packet_521/OPEN.md` | OPEN |
| `OPEN-521.4` | 521 | Analyze long-time recurrence in the presence of weaker radiative energy emission, since an energy budget below two full transitions forbids separation of two complete transitions in the straight model without ruling out partial radiation. | `packet_521/OPEN.md` | OPEN |
| `OPEN-522.1` | 522 | Determine whether strong-data negative moving-cut stress can accumulate over an unbounded sequence of turnarounds for a single bounded region (including a single fixed Package 521 tube), requiring global smoothness and signed stress-accumulation estimates. | `packet_522/OPEN.md` | OPEN |
| `OPEN-522.2` | 522 | Calibrate explicit numerical values for the energy-inequality constants and smallness threshold in the global small-data last-encounter theorem, where early resolved encounter counts still depend on resolution thresholds and history. | `packet_522/OPEN.md` | OPEN |
| `OPEN-522.3` | 522 | Resolve the origin-focusing behavior of the rejected `a = 0.001` equal-energy pair near `t ~ 0.95` using independent incoming-characteristic velocity and hyperbolicity diagnostics to distinguish genuine loss of smoothness from coordinate/numerical breakdown. | `packet_522/OPEN.md` | OPEN |
| `OPEN-522.4` | 522 | Develop boundary-flux diagnostics for a weak inner core surrounded by expanding outer work, since the global spatial median is dominated by distant work shares and cannot detect internal core reorganization alone. | `packet_522/OPEN.md` | OPEN |
| `OPEN-523.1` | 523 | Construct a single finite-energy positive example of a genuinely new encounter after true separation where the causal moving-plane inequality strictly excludes independent arrival while controls remain separated, and quantify the required early-change fraction reaching the next cut. | `packet_523/OPEN.md` | OPEN |
| `OPEN-523.2` | 523 | Compute the leading `O(epsilon^4)` post-exit mechanical residual in the two-shell overlap family and distinguish genuine dynamical reshaping from pure passage-time delay via full exit-parameter and post-exit trajectory controls. | `packet_523/OPEN.md` | OPEN |
| `OPEN-523.3` | 523 | Provide practical criteria on finite slice tables to distinguish near-degenerate competition among multiple optimal cut axes from genuine reversal of underlying work fluxes during axis jumps of the upper envelope `L`. | `packet_523/OPEN.md` | OPEN |
| `OPEN-523.4` | 523 | Extend late-time control to strong configurations exchanging work with an outer layer, where initial global sums do not bound the dynamics and full-map versus core-scale tracking require distinct boundary surfaces. | `packet_523/OPEN.md` | OPEN |
| `OPEN-524.1` | 524 | Determine whether the `O(epsilon^{1/2})` small-amplitude quiet-boundary scaling exponent for returning work share is sharp for actual free PDE solutions, since fractional-share LP saturation does not establish dynamical attainability. | `packet_524/OPEN.md` | OPEN |
| `OPEN-524.2` | 524 | Replace the common-center weighted Hessian `H` in the speed-independent bound by an integral that remains controlled as multiple moving regions separate, without losing the essential lateral-gradient boundary term exposed by the moving-cylinder counterexample. | `packet_524/OPEN.md` | OPEN |
| `OPEN-524.3` | 524 | Identify global full-space observables that guarantee smallness of both the virial boundary defect and lateral-gradient boundary trace for a given region-selection rule, given that free window choice already defeats work-balance-only bounds. | `packet_524/OPEN.md` | OPEN |
| `OPEN-524.4` | 524 | Bridge the gap between recurrence of the single scalar integral `I` and full Cauchy-data replenishment of two outgoing waves, and test whether strong fields on growing horizons (where the upper bound may exceed `E`) actually self-organize renewed encounters. | `packet_524/OPEN.md` | OPEN |
| `OPEN-525.1` | 525 | Establish whether a fixed strong preparation admits global future control of the integrated exterior `L^2` source norm and positive boundary-mismatch integral on all smooth future times, which does not follow from initial exterior silence and finite energy alone. | `packet_525/OPEN.md` | OPEN |
| `OPEN-525.2` | 525 | Sharpen the finite-replenishment count bound when the exterior storage remainder `C` drops during each interior gain but refills on adjacent intervals, via total-variation bounds on `C` or an explicit inter-interval exchange budget. | `packet_525/OPEN.md` | OPEN |
| `OPEN-525.3` | 525 | Determine whether full-cone exterior plane-transport histories for arbitrary angular dependence can be replaced by two-sphere observations with explicit error bounds in terms of finitely many angular integrals. | `packet_525/OPEN.md` | OPEN |
| `OPEN-525.4` | 525 | Formulate a verified criterion for full Cauchy-pair reconstruction after substantial interior work arrival in the strong-field regime, since neither the incoming plane square `i_R` nor replenishment of `C` certifies restoration of the full map and conjugate momentum. | `packet_525/OPEN.md` | OPEN |

---

## 12. Living Series Context & Verification Protocol

> [Line omitted in this extract.]

To verify the entire 6-file release deterministically in pure Python stdlib (zero third-party dependencies, zero `ast.Assert`, Python `3.9`–`3.14+`):

```sh
shasum -a 256 -c SHA256SUMS_PAPER_CXVI.txt
PYTHONDONTWRITEBYTECODE=1 python3 -B verify_paper_cxvi.py
PYTHONDONTWRITEBYTECODE=1 python3 -B -O verify_paper_cxvi.py --self-test-tamper
```
