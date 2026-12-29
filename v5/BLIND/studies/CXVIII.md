# Study CXVIII

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. Local notation, section and equation numbers belong to this study. Verify the action and the exterior in each argument. The common starting point is [A–C](../base/CORE.md). References to original tables and computations describe the source edition. A missing line is marked below.

## 1. Model Setup, Provenance, and Epistemological Framework

### 1.1 Unmodified Pure-Root Action and Problem Architecture

Throughout Sections 2–9 (Packages `534–541`), we study smooth classical maps $`N : \mathcal{M} \to S^2 \subset \mathbb{R}^3`$ ($`\lvert N\rvert = 1`$) on flat Minkowski spacetime $`(\mathbb{R}^{1,3}, \eta)`$ ($`\eta = \mathrm{diag}(-1, 1, 1, 1)`$) or periodic 3-torus spatial domains $`\mathbb{T}^3`$, governed strictly by the unmodified, potential-free determinantal root action at $`\alpha = 0`$:

```math
\mathcal{L}_0(N, \partial N) = 1 - \sqrt{D}, \qquad D = -\det(g_{\mu\nu}) > 0, \qquad g_{\mu\nu} = \eta_{\mu\nu} + \partial_\mu N \cdot \partial_\nu N.
```

Writing $`V = \partial_t N`$, $`G_i = \partial_i N`$, $`d = \sqrt{D} > 0`$, $`B = I + G G^\top`$ on $`T_N S^2`$, $`M = B - V V^\top`$, and $`P^\mu = -d g^{\mu\nu}\partial_\nu N`$, the canonical momentum is $`\Pi = P^0 = d M^{-1} V`$, Hamiltonian density is $`H = 1 + e = \sqrt{\det B + \Pi^\top B \Pi} = \det B / d`$, energy-work flux is $`S_i = -\Pi\cdot G_i`$ ($`\lvert S\rvert \le e`$), stress-energy tensor is $`T^{\mu\nu} = \eta^{\mu\nu} - d g^{\mu\nu}`$ ($`\partial_\mu T^{\mu\nu} = 0`$), internal axial current is $`q^\mu = N \times P^\mu`$ ($`\partial_\mu q^\mu = 0`$, with density $`\mathbf{q} = N \times \Pi`$), and the oriented area 2-form is $`F_{\mu\nu} = N \cdot (\partial_\mu N \times \partial_\nu N)`$. No external potentials, boundary walls, gauge fields, or empirical constants are added anywhere in Packages `534–541`.

Packages `534–541` advance four linked pure-PDE frontiers:

1. **Longitudinal exchange costs and inverse contact reconstruction (§§2–3, Packages `534–535`):** Sharp exterior work bounds $`(2n + 1)W`$ and $`(4n + 1)W`$, lateral 3D stress reserves, internal variation drift at fixed longitudinal triples $`(e,p,h)`$ (§2), and exact holonomy-corrected rank-one planar reconstruction, bi-Lipschitz finite-window inversion, four-sign loop obstruction, and 3D linear-operator rank-one compatibility (§3).
2. **Multi-direction resonant slow dynamics, sixth-order shape selection, and confluent coalescence (§§4–5, Packages `536–537`):** Signed odd-shell slow equations on $`\mathbb{T}^3`$ with opposite transfer at identical invariants, exact three-branch classification of small zero-momentum rotating branches near unit frequency with vanishing quadratic detuning via mandatory cubic harmonic feedback $`W_3`$ (§4), and singular coalescence of two sine-Gordon breather pairs on an equatorial rotor separating return, logarithmic separation, linear splitting, single-visit integrals, and equal-integral instability (§5).
3. **Canonical pairing rigidity, scale-consistent refinement, and toroidal spin-transport envelopes (§§6–7, Packages `538–539`):** Proving global rigidity of derivative-free local canonical pairings whenever $`F_{0i} \neq 0`$ at one point via the non-cone skew Hessian term, paired with exact torus-cycle action/shear and $`\ell^{-1}`$ scaled seam refinement (§6), followed by the exact toroidal spin-transport energy envelope, full-sphere traveling threshold $`A(r)`$, sharp one-sided cube-root cusp at every integer winding, great-circle zero-winding minimum, and dual momentum elimination (§7).
4. **Stationary and time-averaged null-threshold rotating exteriors (§§8–9, Packages `540–541`):** For differentiable first-order tails, nonlinear angular classification and axisymmetric bifurcation with nonzero area flux at finite $`W`$, contrasted against global core stress obstructions excluding nontrivial absolute cores and constraining spherical dipoles (§8). The time-dependent analysis uses divergence-free stream control $`K = \langle S + aJ\rangle`$, stretched-ring metric/area asymptotics, super-polynomial decay of periodic oscillations under symbol bounds, and dispersive minimal-graph separation (§9).

**Symbol-disambiguation notice:** Local symbols reused across sections ($`a, b, c, d, e, f, g, h, i, j, k, l, m, n, p, q, r, s, t, u, v, w, x, y, z, A, B, C, D, E, F, G, H, I, J, K, L, M, N, P, Q, R, S, T, U, V, W, X, Y, Z, \alpha, \beta, \gamma, \delta, \epsilon, \varepsilon, \eta, \theta, \kappa, \lambda, \mu, \nu, \rho, \sigma, \tau, \phi, \chi, \psi, \omega`$) follow each section's explicit local definitions (e.g., $`h`$ denotes longitudinal stress $`T_{zz}`$ in §§2–3, angle energy or step size in §§5, 7, and Hamiltonian density $`1 + e`$ in §§7–9; $`R`$ denotes transverse cutoff radius in §2, rank-one compatibility matrix in §3, separation half-distance in §5, and $`\sqrt{D}`$ in §§8–9; $`m`$ denotes shell radius squared in §4, odd period integer in §5, elliptic modulus in §6, closed sphere loop in §7, and exterior monopole flux in §9; $`w`$ denotes characteristic slope in §2, relative work density in §§5, 9, and azimuthal coordinate in §7).

### 1.2 Sealed Provenance, Curated Archive, and Honest Pure-Stdlib Verification Scope

Source citations refer to the full sealed packages. For strict single-provenance lightweight Markdown-only archival and zero-leak hygiene, `PAPER_CXVIII_PRIMARY_INPUTS.zip` omits `40` workflow-linked metadata notes (`FREEZE.md`, `PLAN.md`, `README.md`, `REPRO.md`, `TABLES.md`), `8` `INPUTS.sha256`, `8` `source table`, `32` primary `science/*` scripts (`4` per package), `12` derivation/boundary `.md` files carrying internal relative repository cross-links (`534/RETURN.md`; `535/LAW.md, LIFT.md, VOLUME.md`; `536/REJECTED.md`; `537/DISTANCE.md, FAMILY.md`; `539/BOUND.md`; `540/LAW.md`; `541/EXAMPLES.md, FAR.md, MEAN.md`), and `2` derivation `.md` files triggering the strict automated privacy/lexical filter (`536/MEASURE.md, SIGNS.md`). All `163` primary `SHA256SUMS` digests remain verbatim inside the bundled `packet_534..541/SHA256SUMS` seals and the exact disjoint partition (`61 + 102 = 163`) in `manifest.json`, and all pure-PDE setups, theorems, proof sketches, preserved failure/self-correction records, and all `33` open problems are reproduced cleanly in Sections 2–11.

This monograph is the series' twenty-second **eight-package** consolidation, uniting eight consecutive `original local review` sealed primary packages continuing directly from Paper CXVII (`Package 533`, `f3d7b8563654e8ee186838bb3a5162ba29eee690`):

- **Package 534** (`packet_534/`, `original local review`, sealed commit `6f7fdb7224252861f5bf9767e9e10d5bfea12561`, preregistration `a37b9c84931f05856e63d0c8295ddb8efaefae0b`, stage `71d3780711c43c60ec30280fc9f367e4bca3128d`, scientific parent `f3d7b8563654e8ee186838bb3a5162ba29eee690`),
- **Package 535** (`packet_535/`, `original local review`, sealed commit `bed6d4edb3c3448308b6a4b1f41f3ad438219103`, preregistration `aa7c9f4124a8e551d49ec50b2b51cb963beb4010`, stage `ddde151885354b44b807d018213e0af9eec85fcd`, scientific parent `6f7fdb7224252861f5bf9767e9e10d5bfea12561`),
- **Package 536** (`packet_536/`, `original local review`, sealed commit `d013b43e6a9005b1d56f5a5031f0298ff5d6ee9e`, preregistration `e3ecfcd3364b40b492faeb6de65463535c4d6470`, stage `ec8e15643140913afb1b2c6ca7d43518f740fd32`, scientific parent `bed6d4edb3c3448308b6a4b1f41f3ad438219103`),
- **Package 537** (`packet_537/`, `original local review`, sealed commit `853035074e0e2b79e0c8f7db225cb9b2c2ca9a52`, preregistration `cc42b13ddcd014730518c9c77b9b2750f8b8e883`, stages `9dc7aaf648394dc0c1579352c5493a0770ac6be9`, `f2f371124595d9eadc16886c81f2ebcaf1af904e`, `7c3e9b8d5c4cfafcfc640e67a163d87875cf0ec2`, scientific parent `d013b43e6a9005b1d56f5a5031f0298ff5d6ee9e`),
- **Package 538** (`packet_538/`, `original local review`, sealed commit `21338bebf1f57ca3cb043798e6d56a52702fbb6b`, preregistration `29f6bc2e85788353ac2035ab7785d492e4ab0d2e`, stage `feb4cde50676b1124523389f7a13f18213b096f6`, scientific parent `853035074e0e2b79e0c8f7db225cb9b2c2ca9a52`),
- **Package 539** (`packet_539/`, `original local review`, sealed commit `fcbdf3beb580c1ccdbd0312d8e18b6894f776c75`, preregistration `93bcc4300d31ee53e5e854df52975c16bb3825b7`, stages `68ba02ae37fa2179696cac46f8480b246d4d245b`, `c55f3a1100e6285768acec83c68ea1f481e81695`, `85bcf566bdddfd626698c62ce2b6a4c5e5078b44`, `3487317d23b48dba07ea5121040a4aa80daf3e90`, scientific parent `21338bebf1f57ca3cb043798e6d56a52702fbb6b`),
- **Package 540** (`packet_540/`, `original local review`, sealed commit `5460b47414fc849bffe978b4e26d74e7a4c40231`, preregistration `942ebcb803d53b82cd019dcea40a1f52bd42c413`, stages `6035326fd5f2bc5f57f61ddd03e82d90a3c71585`, `80d8b64427fe18052ca3468538aeb84c5965e52a`, scientific parent `fcbdf3beb580c1ccdbd0312d8e18b6894f776c75`),
- **Package 541** (`packet_541/`, `original local review`, sealed commit `6831039f16700d3bc78eff2e5c8e98caae01a013`, preregistration `23bd4ceb3c9b220281fad2b580b024a87e05ca9a`, stage `8e27757128975d0a7738db522a6eddc3af948a18`, scientific parent `5460b47414fc849bffe978b4e26d74e7a4c40231`).

The accompanying archive `PAPER_CXVIII_PRIMARY_INPUTS.zip` is a deterministic **curated primary-evidence subset** bundling **61 of 163** source `SHA256SUMS` entries (`49` clean verbatim pure-PDE `.md` files — including all `8` `OPEN.md`, `7` `REJECTED.md`, `537/CORRECTION.md`, `539/PRECISION.md, RESOLUTION.md, ZERO.md`, `540/UNIT.md`, and `29` clean derivation `.md` files — plus all `12` clean verbatim primary JSON certificates `packet_534..541/raw/data.json`, `packet_537/raw/first.json`, `packet_539/raw/precision.json`, `packet_539/raw/resolution.json`, and `packet_539/raw/zero.json`), together with all `8` verbatim `SHA256SUMS` manifests and root `manifest.json` (`70` ZIP members total, fixed UTC timestamp `2026-12-22 00:00:00`, `extra_len=0`, zero macOS resource forks, zero staging placeholders).

**Honest scope of independent recomputation vs. primary-archive audit (`verify_paper_cxviii.py`):**

- **Recomputed independently from scratch in pure Python stdlib:**
  - *Package 534:* Complete pure-stdlib recomputation of `margin` (`B, target, margin`), all `3` `middle` Gauss–Legendre mid-cut transfer grids (`nodes = 16, 32, 64`), all `128` 3D principal-algebra `jets` (`4x4` Gauss–Jordan inversion, `minD, tensor, area, slack, minh, peak`), Gauss–Legendre `slab` at `nodes = 16` across all `6` snapshots (`W, impulse, phase, E, P, radius, empty, minD, identity`), and radix-2 FFT + RK4 `variation` at `m = 16, n = 64` for both `d = 0` and `d = 0.002` — alongside full convergence audits across all fine grids (`nodes = 32, 64` and `m = 32, 64`).
  - *Package 535:* Complete pure-stdlib recomputation of `signs` (`failure, margin`, all `4` triple completions), all `128` 4D `jets` (`minD, residual, reverse, area` for both orientations), `linear` two-arc compatibility at `n = 16, 32`, `back` round-trip cancellation at `n = 16, 32`, and `cases` forward+inverse `n = 16` four-contact reconstruction for both Series 1 and Series 2 — alongside full convergence audits through `n = 64, 128`.
  - *Package 536:* Complete pure-stdlib recomputation of all `3` `shell` algebraic channels on the `48`-mode $`m = 5`$ shell (`phi, phaseRate, slope, target, laws, moment`), exact sixth-order shape targets `(4 sum n_j^3 - sum n_j^2)/16` across all `4` directions and all `9` stencil offsets, and full-root `n = 12` 3D grid evaluation (`direct, indirect, sixth, fourth, proj` and `eps = 0.16, 0.08, 0.04` values + exact `4x4` determinant `metric` check) at the `3` critical center points `(1,0,0), (1,1,0), (1,1,1)` — alongside full `n = 12, 16` spectral-grid and Hessian audits across all `36` stencil points.
  - *Package 537:* Complete pure-stdlib recomputation of exact period selector `(z, P)` (`m = 127`), all `6` confluent-limit `limits` entries (both real `z` and imaginary `1j/64` across `div = 1, 2, 4` on `601` points), exact `R = 40, h = 0.04` RK4 frame integration at `case = 0, t = 0` for BOTH corrected `f_0` (`data.json`) AND rejected first-run `f_0` (`first.json`, reproducing `M = 24.2854274867`, `H = 19.4781570259`, `edge = 0.732055265458`), and exact corrected vs. rejected `pred` distance formulas across all `4` asymptotic rows — alongside full `3`-grid (`R = 40, 48`, `h = 0.04, 0.02`) convergence and flux audits.
  - *Package 538:* Complete pure-stdlib recomputation of literally 100% of `packet_538/raw/data.json`: all `3` 4D root-Hessian `jets` (`4x4` inversion, 3-step finite differences, Cholesky, `2x2` Jacobi singular values, all `8` algebraic checks), all `9` `cycles` (`m = 0.2, 0.6, 0.9`, `n = 64, 128, 256` including `T, S, canon, fromP, dT, res, transfer, fixed, sweep, minimum`), all `3` RK4 variational `evolution` integrations (`n = 128, 256, 512`), and all `4` seam `cuts` (`n = 3, 6, 12, 24`, pure-stdlib cyclic Jacobi spectra).
  - *Package 539:* Complete pure-stdlib recomputation of all `11` great-circle `circle` cases and all `6` full-sphere `sphere` cases at BOTH `N = 512, 1024`, both `zero.json` rows (`N = 512, 1024`, `n = 0` at `Q = P = 0.4`), exact threshold constant `(48/pi^2)^{1/3}`, and pure-stdlib radix-2 FFT `pulse(4096, n, 0.00625)` for both failed coarse rows `n = 1, 2` (reproducing both preserved spectral derivative failures `6.029091065923027e-08` and `1.2058182131846054e-07`, non-spectral `rest`, and cancellation-free `precision.json` ratios) — alongside full `N = 4096, 8192, 16384` resolution audits across all `4` bundled JSON certificates.
  - *Package 540:* Complete pure-stdlib recomputation of all `4` `far` nonlinear angular-system rows (`s = 20, 40, 80, 160`), both `flux` Gauss–Legendre rows (`n = 64, 128`), all `24` rotated minimal-graph `graphs` rows (`k = 0, 0.4, 0.6`, `n = 32, 64`, `s = 20, 40, 80, 160`), all `3` `spectral` axisymmetric bifurcation eigensolvers (`n = 12, 20, 28` via Sturm bisection + cyclic Jacobi + Legendre recurrence + `96`-node Gauss–Legendre), and the `3` exact background jets (`k = 0, 0.4, 0.6`) — alongside full audits of all `192` archived jets in `packet_540/raw/data.json`.
  - *Package 541:* Complete pure-stdlib recomputation of all `4` `time` oriented-area average rows (`n = 16, 32`, `full = True, False`), all `8` stretched-ring dipole `pair` rows (`n = 32, 64`, `r = 16, 32, 64, 128`), and an independent deterministic pure-stdlib check of the exact null/non-null jet and minimal-graph isometry identities — alongside full audits of all `256` archived jets and `64` archived chart rows in `packet_541/raw/data.json`.
- **Audited directly against archived primary JSONs:** Fine-grid `nodes = 32, 64` slab quadratures and `m = 32, 64` variations in Package `534`; fine-grid `n = 32, 64, 128` 2D Volterra contact grids in Package `535`; 4D `8 x 16^3` FFT shell projections and `n = 16` full 36-point stencil forms in Package `536`; full `R = 40, 48`, `h = 0.02` RK4 frames and `t > 0` slices in Package `537`; `N = 8192, 16384` FFT pulse diagnostics in Package `539`; PRNG-seeded random jets in Packages `540` (`189` non-background jets) and `541` (`256` jets and `64` chart Jacobians).

> [Line omitted in this extract.]

---

<a id="p534"></a>
## 2. Package 534: Mutual Longitudinal Exchange Costs, Lateral 3D Reserves, and Internal Variation Drift

### 2.1 Tier I — Planar Return Period, Sharp Exterior Cost, Internal Drift, and 3D Lateral Bounds (`RETURN.md`, `COST.md`, `INSIDE.md`, `MARGIN.md`, `SPACE.md`, `OUTSIDE.md`)

On flat $`\mathbb{R}^{1,3}`$ with $`V = N_t`$, $`G_i = N_i`$, $`d = \sqrt{D} > 0`$, $`H = 1 + e`$, $`p = S_z = -\Pi\cdot G_z`$, $`h = T_{zz}`$, and transverse area determinant $`C = \det(I + G_x G_x^\top + G_y G_y^\top) = 1 + \lvert G_x\rvert^2 + \lvert G_y\rvert^2 + \Im(\bar{G}_x G_y)^2 \ge 1`$, the Schur complement of the $`(t, z)`$ block of $`g^{-1}`$ yields the exact 3D identity

```math
H(h - 1) = p^2 - C, \qquad \lvert p\rvert \le e, \qquad e \ge 0.
```

Consider a smooth solution that is planar (depends only on $`t, z`$, hence $`C = 1`$) on a strip $`0 \le z \le L`$ over an observed interval $`[0, T]`$ where two stationary observed cuts obey pointwise zero energy flux $`S_z(t, 0) = S_z(t, L) = 0`$ (an observed property of the free history, with no walls or boundary conditions added to the action).

**Theorem 2.1 (Exact Planar Return Period, Sharp Exterior Work Cost, and Non-Determination of the Next Cycle; `RETURN.md`, `COST.md`).**
1. *Exact return and directed stress law:* With constant strip work $`W = \int_0^L e\,dz`$ per unit transverse area and total mass-length $`\ell = L + W`$, the coordinate $`s(t, z) = \int_0^z H(t, r)\,dr`$ ($`s_t = -p`$) has inverse $`z = Z(t, s)`$ solving $`Z_s = 1/H`$, $`Z_t = p/H`$, and the linear wave equation
```math
Z_{tt} = Z_{ss}, \qquad Z(t, 0) = 0, \qquad Z(t, \ell) = L,
```
with d'Alembert representation $`Z(t, s) = \frac{1}{2}[F(t + s) - F(t - s)]`$, $`w = F'`$ periodic with period $`2\ell`$, $`\int_0^{2\ell} w\,dr = 2L`$, and $`w \le 1`$. If zero end flux persists for at least one full period $`P = 2\ell = 2(L + W)`$, then $`w > 0`$ everywhere and $`\lvert p\rvert < 1`$ throughout the strip. The period need not be minimal. Within the observed interval, every full period $`P`$ reproduces $`e, p, h`$ pointwise; half-period reflection $`Z(t + \ell, \ell - s) = L - Z(t, s)`$ swaps the works of the two halves $`W_A(t + \ell) = W - W_A(t)`$ (with identically zero mid-cut transfer over a full period if and only if $`w`$ is periodic with period $`\ell`$). Over every full period on any fixed cut $`z \in [0, L]`$,
```math
\int_t^{t+P} p\,dt' = 0, \qquad \int_t^{t+P} h\,dt' = 2W, \qquad \int_t^{t+P} [p]_+\,dt' = \int_t^{t+P} [-p]_+\,dt' \le W.
```
2. *Sharp open-line exterior work cost:* On the full open line with smooth compactly supported deviations from silence sustaining the strip conditions for $`n`$ full cycles, left and right exterior works $`E_\pm`$ and momenta $`P_\pm`$ obey $`E_\pm(t) = E_\pm(0)`$, $`P_\pm(nP) = P_\pm(0) \pm 2nW`$, and $`E_\pm \ge \max\{\lvert P_\pm(0)\rvert, \lvert P_\pm(0) \pm 2nW\rvert\}`$, forcing total open-line work per unit area
```math
E \ge (2n + 1)W, \qquad \text{and} \qquad E \ge (4n + 1)W \quad \text{when } P_-(0) = P_+(0) = 0 \text{ separately}.
```
(Zero total momentum alone does not force the second bound; an infinite series with $`W > 0`$ at finite $`E`$ is impossible on the line.)
3. *Exact smooth saturation and future indeterminacy from interior snapshots:* Choosing a smooth angle $`a(s)`$ on $`[0, \ell]`$ vanishing near endpoints with $`\lvert a\rvert < \pi/2`$ (extended evenly with period $`2\ell`$, $`w = \cos a`$, $`W = \ell - \int_0^\ell w`$), taking $`A=B=a`$ on $`[0,\ell]`$, setting $`B = a`$ on $`[-T, 0]`$ and $`A = a`$ on $`[\ell, \ell + T]`$ ($`T = 2n\ell`$), and choosing the remaining two exterior segments either both zero (first case) or both equal to $`a`$ (second case), with both profiles zero beyond these three segments, defines an exact global smooth great-circle solution
```math
Z(t, s) = \frac{1}{2}\left[\int_0^{s+t}\cos A + \int_0^{s-t}\cos B\right], \qquad \phi(t, s) = \frac{1}{2}\left[\int_0^{s+t}\sin A - \int_0^{s-t}\sin B\right], \qquad N = (\cos\phi, \sin\phi, 0),
```
with $`e\,dz = \frac{1}{2}(2 - \cos A(s + t) - \cos B(s - t))\,ds`$ and $`p\,dz = \frac{1}{2}(\cos A(s + t) - \cos B(s - t))\,ds`$. Both bounds $`(2n + 1)W`$ and $`(4n + 1)W`$ are saturated exactly (and full work $`W`$ transfers back and forth without phase rotation when $`\int_0^{2\ell}\sin a = 0`$ and support lies in $`(0, \ell/4)`$). Because $`A`$ on $`s > \ell + T`$ and $`B`$ on $`s < -T`$ never enter the strip during $`[0, T]`$, an internal snapshot after return cannot determine whether the next cycle repeats.

**Theorem 2.2 (Internal Variation Drift at Fixed Mechanical Densities and 3D Open-Space Realization vs. Lateral Stress Bounds; `INSIDE.md`, `MARGIN.md`, `SPACE.md`, `OUTSIDE.md`).**
1. *Internal variation mismatch at identical $`(e, p, h)`$:* On $`\ell = \pi`$ with $`w(s) = c + d_1\cos s`$ ($`0 < c < 1`$, $`0 < d_1 < \min(c, 1 - c)`$, $`L = \pi c`$, $`W = \pi(1 - c)`$, $`P = 2\pi`$), mid-cut work transfers by $`2y`$ over the first half-cycle and back over the second where $`y = (d_1/c)\cos y \in (0, \pi/2)`$. Solving conformal $`U_{tt} - U_{ss} = (\lvert U_s\rvert^2 - \lvert U_t\rvert^2)U`$ from $`U(0, s) = e_1`$ and $`U_t(0, s) = \sqrt{1 - w(s)^2}\exp(i\beta\cos s)`$ in the $`(e_2, e_3)`$ tangent frame yields IDENTICAL $`(e, p, h)`$ for all $`\beta`$, yet at $`d_1 = 0`$ ($`a = \sqrt{1 - c^2}`$, $`\omega = \sqrt{1 + a^2}`$) the $`\beta`$ variation $`Y = \partial_\beta U_3\rvert_{\beta=0}`$ obeys
```math
\partial_\beta\bigl[U_3(P, 0) - U_3(P, \pi)\bigr]_{\beta = 0} = \frac{2a\sin(2\pi\sqrt{1 + a^2})}{\sqrt{1 + a^2}} \neq 0.
```
With explicit Volterra/Grönwall perturbation bound $`U(t) = \sup_s\lvert Y - Y_0\rvert \le B(t) = \eta\sinh(\sqrt{v}\,t)/\sqrt{v} + (\delta a/(\omega v))(\cosh(\sqrt{v}\,t) - 1)`$ ($`\delta = 2cd_1 + d_1^2`$, $`v = a^2 + \delta`$, $`\eta = \delta/(a + \sqrt{a^2 - \delta})`$), strict positivity $`a\lvert\sin(\omega P)\rvert/\omega > B(P)`$ guarantees nonzero endpoint arrow separation at finite nonzero exchange $`d_1 > 0`$ and small $`\beta \neq 0`$, irremovable by any global rotation.
2. *3D finite-time realization, full-plane transfer identity, and lateral reserve bound:* Cutting off the second-case great-circle initial velocity transversely via $`\chi(x_\perp/R)v(z)`$ for a smooth compact cutoff equal to one on the unit disk and sufficiently large $`R>T`$ yields smooth compactly supported finite-work 3D data whose exact free evolution agrees identically with the planar exchange inside the disk $`\lvert x_\perp\rvert < R - T`$ for any prescribed finite $`T = nP`$ (proved analytically via local $`H^6 \times H^5`$ energy comparison and finite propagation speed; no 3D numerical evolution is claimed). Across any complete fixed plane in $`\mathbb{R}^3`$ with restored half-space momenta,
```math
\int\frac{e + p^2}{1 + e}\,dA\,dt = \int\frac{C - 1}{1 + e}\,dA\,dt, \qquad \int\lvert p\rvert\,dA\,dt \le \int\frac{C - 1 + (e - \lvert p\rvert)(\lvert p\rvert - 1)_+}{1 + e}\,dA\,dt,
```
so $`C \equiv 1`$ on the plane forbids any nonzero exchange. Finally (a post-numerics analytical consequence), sustaining the planar process inside a transverse window $`\mathcal{A}`$ of area $`A_0`$ ($`\mathcal{E} = A_0 W`$) over $`T = nP`$ in any finite-work 3D history forces the lateral region $`\mathcal{B} = \{0 < z < L,\ x_\perp \notin \mathcal{A}\}`$ to carry average work and negative longitudinal stress bounded below by
```math
\overline{E}_{\mathcal{B}} \ge \frac{1}{T}\int_0^T\int_{\mathcal{B}}[-h]_+\,dx\,dt \ge \frac{L}{L + W}\,\mathcal{E} - \frac{L(E - \mathcal{E})}{T},
```
implying the finite duration ceiling $`T \le L(E - \mathcal{E}) / ((1 + L/(L + W))\mathcal{E} - E)`$ whenever $`E/\mathcal{E} < 1 + L/(L + W)`$.

### 2.2 Tier II — Verified Three-Cycle Cost, Mid-Cut Transfer, Variation Drift, and 3D Jet Certificates (Tables 1–5)

Primary JSON certificate (`packet_534/raw/data.json`, `10` mutations rejected) passes all preregistered fine-grid tolerances (`slab_grid_err` $`\le 4.850 \times 10^{-12}`$, `slab_id_err` $`\le 2.665 \times 10^{-15}`$, `cut_grid_err` $`\le 2.221 \times 10^{-16}`$, `cut_id_err` $`\le 2.221 \times 10^{-16}`$, `gap_grid_err` $`\le 3.045 \times 10^{-7}`$, `gap_fine_err` $`\le 3.245 \times 10^{-7}`$, `jet_tensor_err` $`\le 5.330 \times 10^{-15}`$, `jet_area_err` $`\le 8.882 \times 10^{-16}`$). Transparently, as recorded in `REJECTED.md`, the coarsest `m = 16, n = 64` spectral-RK4 grid has homogeneous variation error `gap_coarse_16_err` $`\le 5.321 \times 10^{-6}`$ (exact `5.32087611493e-06`), whereas the preregistered `1e-6` gate applies to `m = 32, 64` and passes with `3.24495332882e-07`.

**Table 1 (Package 534 — Three-Cycle Slab Cost, Impulse, and Phase Closure Across Quadrature Grids (`slab`)).**

Gauss–Legendre quadrature over `nodes = 16, 32, 64` per panel (`cycles = 3`, $`\ell = \pi`$): `W = 0.143909123595`, `impulse = 0.86345474157 = 6W`, and vanishing phase drift `phase = 6.94965981718e-17` (`slab_grid_err` $`\le 4.850 \times 10^{-12}`$, `slab_id_err` $`\le 2.665 \times 10^{-15}`$).

| `nodes` | `W` | `impulse` | `phase` |
|---:|---:|---:|---:|
| `16` | `0.143909122399` | `0.863454734394` | `3.11004154998e-16` |
| `32` | `0.143909123596` | `0.863454741575` | `4.96655093727e-17` |
| `64` | `0.143909123595` | `0.86345474157` | `6.94965981718e-17` |

**Table 2 (Package 534 — Three-Region Work and Longitudinal Impulse Snapshots at `nodes = 64` (`snapshots`)).**

Comparison of moving-exterior (`rest = 0`, total work `7W`, `left = right = 0.431727370785 = 3W`) and initially motionless exterior (`rest = 1`, total work `13W`, `left = right = 0.86345474157 = 6W`) across $`t = 0, \pi, 6\pi`$ (`cell = 0.143909123595`, `empty = 0`, `radius = 0`).

| `rest` | `t` | `left` | `cell` | `right` | `pL` | `pC` | `pR` | `empty` | `radius` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0` | `0` | `0.431727370785` | `0.143909123595` | `0.431727370785` | `0.431727370785` | `0` | `-0.431727370785` | `0` | `0` |
| `0` | `3.14159265359` | `0.431727370785` | `0.143909123595` | `0.431727370785` | `0.28781824719` | `7.61318207941e-17` | `-0.28781824719` | `0` | `0` |
| `0` | `18.8495559215` | `0.431727370785` | `0.143909123595` | `0.431727370785` | `-0.431727370785` | `0` | `0.431727370785` | `0` | `0` |
| `1` | `0` | `0.86345474157` | `0.143909123595` | `0.86345474157` | `0` | `0` | `0` | `0` | `0` |
| `1` | `3.14159265359` | `0.86345474157` | `0.143909123595` | `0.86345474157` | `-0.143909123595` | `7.61318207941e-17` | `0.143909123595` | `0` | `0` |
| `1` | `18.8495559215` | `0.86345474157` | `0.143909123595` | `0.86345474157` | `-0.86345474157` | `0` | `0.86345474157` | `0` | `0` |

**Table 3 (Package 534 — Nonzero Mid-Cut Transfer and Fixed-Cut Balance Across Grids (`middle`)).**

Gauss–Legendre verification on $`w = 0.9 + 0.002\cos s`$ (`W = 0.314159265359`, `impulse = 0.628318530718 = 2W`, one-way `transfer = 0.00444443347057` matching `first = -0.00444443347057` and `second = 0.00444443347057`, `cut_grid_err` $`\le 2.221 \times 10^{-16}`$, `cut_id_err` $`\le 2.221 \times 10^{-16}`$).

| `nodes` | `W` | `transfer` | `first` | `second` | `impulse` | `root` |
|---:|---:|---:|---:|---:|---:|---:|
| `16` | `0.314159265359` | `0.00444443347057` | `-0.00444443347057` | `0.00444443347057` | `0.628318530718` | `2.22044604925e-16` |
| `32` | `0.314159265359` | `0.00444443347057` | `-0.00444443347057` | `0.00444443347057` | `0.628318530718` | `2.22044604925e-16` |
| `64` | `0.314159265359` | `0.00444443347057` | `-0.00444443347057` | `0.00444443347057` | `0.628318530718` | `2.22044604925e-16` |

**Table 4 (Package 534 — Endpoint Internal-Variation Gap Across Spectral-RK4 Grids (`variation`)).**

Endpoint variation difference $`Y(2\pi, 0) - Y(2\pi, \pi)`$ at $`d = 0`$ (approaching analytic `target = 0.431898074112`, coarse `gap_coarse_16_err` $`\le 5.321 \times 10^{-6}`$, fine `gap_fine_err` $`\le 3.245 \times 10^{-7}`$) and at nonzero exchange $`d = 0.002`$ (`gap = 0.431852381167`, `gap_grid_err` $`\le 3.045 \times 10^{-7}`$).

| `m` | `n` | `d` | `gap` |
|---:|---:|---:|---:|
| `16` | `64` | `0` | `0.431892753236` |
| `32` | `128` | `0` | `0.431897749617` |
| `64` | `256` | `0` | `0.431898054099` |
| `16` | `64` | `0.002` | `0.431847085457` |
| `32` | `128` | `0.002` | `0.431852076989` |
| `64` | `256` | `0.002` | `0.431852381167` |

**Table 5 (Package 534 — Analytical Variation Margin and 128-Jet 3D Principal-Algebra Controls (`margin`, `jets`)).**

Volterra bound `B = 0.126458667608`, `target = 0.431898074112`, strict `margin = 0.0894903694487 > 0`, and 128-jet 3D identity audit (`minD = 0.200720189566`, `jet_tensor_err` $`\le 5.330 \times 10^{-15}`$, `jet_area_err` $`\le 8.882 \times 10^{-16}`$, `slack = -4.4408920985e-16`, `peak = 1.72200600242`).

| `B` | `target` | `margin` | `count` | `minD` | `tensor` | `area` | `slack` | `minh` | `peak` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.126458667608` | `0.431898074112` | `0.0894903694487` | `128` | `0.200720189566` | `5.3290705182e-15` | `8.881784197e-16` | `-4.4408920985e-16` | `0.107782018917` | `1.72200600242` |

---

<a id="p535"></a>
## 3. Package 535: Area-Corrected Planar Contact Reconstruction, Finite-Window Inversion, and 3D Compatibility

### 3.1 Tier I — Holonomy-Corrected Rank-One Factorization, Finite Windows, Coarsening Obstruction, and 3D Compatibility (`LAW.md`, `INVERSE.md`, `WINDOWS.md`, `TESTS.md`, `VOLUME.md`, `LIFT.md`)

On a simply connected planar region require smooth data, $`H=1+e\ge1`$, $`H_t+p_z=p_t+h_z=0`$ and $`H(h-1)=p^2-1`$. Assume the coordinate change is one-to-one onto a full closed characteristic rectangle and restrict to the positive branch below. Use $`e = T^{00}, p = T^{0z}, h = T^{zz}, k = T^{xx} = T^{yy} = 1 - d < 1`$, with the other independent components zero. The test $`C = \eta^{-1} - T`$, $`G = d C^{-1} - \eta`$ checks planarity directly in 4D. The mechanical characteristic coordinates $`ds = H\,dz - p\,dt`$, $`u = t + s`$, $`v = t - s`$, $`Z = \frac{1}{2}(A(u) - B(v))`$ ($`a = A', b = B' \in (0, 1]`$, $`l = (a + b)/2 > 0`$, $`dt\,dz = \frac{l}{2}\,du\,dv`$) bring the induced metric to $`q(-dt^2 + ds^2)`$ ($`q = ld = l^2 + \lvert N_u - N_v\rvert^2`$), with $`\lvert N_u\rvert = r = \frac{1}{2}\sqrt{1 - a^2}`$ and $`\lvert N_v\rvert = s_1 = \frac{1}{2}\sqrt{1 - b^2}`$. In an oriented orthonormal tangent frame $`(E_1, E_2 = N \times E_1)`$ with complex components $`X, Y`$ of $`N_u, N_v`$, and $`k_0 = 1 - (l^2 + r^2 + s_1^2)/l`$, $`F_{tz} = N\cdot(N_t\rvert_z \times N_z) = -2F_{uv}/l`$:

```math
C_*(u, v) = \frac{l}{2}(k - k_0 - i F_{tz}) = N_u\cdot N_v + i F_{uv} = \bar{X} Y.
```

**Theorem 3.1 (Area-Corrected Rank-One Characterization, Bi-Lipschitz Finite-Window Inversion, and Global Reconstruction; `LAW.md`, `INVERSE.md`, `WINDOWS.md`).**
1. *Exact holonomy factorization and global planar test:* Transporting $`(E_1, E_2)`$ parallel along the bottom edge $`v = v_0`$ and then along $`v`$ yields $`\partial_v \omega_u = \Im(\bar{X} Y)`$, $`\partial_v X = 0`$, $`\partial_u Y = -i\omega_u Y`$. Setting $`\Psi(u, v) = \int_{u_0}^u\int_{v_0}^v \Im C_*\,d\eta\,d\xi = -\int F_{tz}\,dt\,dz`$ produces the exact rank-one factorization
```math
K(u, v) = e^{i\Psi(u, v)} C_*(u, v) = \overline{f(u)}\,g(v), \qquad f(u) = X(u, v_0), \quad g(v) = Y(u_0, v).
```
On a full rectangle $`I \times J`$ where both families are active somewhere, the conditions
```math
\lvert C_*\rvert^2 = r^2 s_1^2 \qquad \text{and} \qquad K(u, v) K(u', v') = K(u, v') K(u', v) \quad \forall\, u, u' \in I,\ v, v' \in J
```
are **necessary and sufficient** for realizability by a single smooth free solution of $`\mathcal{L}_0`$, unique up to one global proper $`\mathrm{SO}(3)`$ rotation even across rank drops. If a family is empty, the shape of the remaining curve is free. Conversely, any smooth inputs with $`\lvert f\rvert, \lvert g\rvert < 1/2`$ solve the global Picard integral equation $`\Psi(u, v) = \int_{u_0}^u\int_{v_0}^v \Im(\overline{f(\xi)} g(\eta) e^{-i\Psi(\xi, \eta)})\,d\eta\,d\xi`$ uniquely with iteration bound $`(AB)^j/(j!)^2`$ ($`A = \int_I\lvert f\rvert, B = \int_J\lvert g\rvert`$). Indeed, at $`K_*=K(u_*,v_*)\ne0`$ choose $`f(u_*)=r(u_*)`$, set $`g(v)=K(u_*,v)/r(u_*)`$ and $`\overline{f(u)}=K(u,v_*)/g(v_*)`$. The minors give the factorization everywhere. With $`X=f`$, $`Y=e^{-i\Psi}g`$, $`\omega_v=0`$ and $`\omega_u=\partial_u\Psi`$, the frame equations are compatible by the curvature identity above. Integrating them fixes the solution up to the initial frame.
2. *Bi-Lipschitz finite-window inversion:* For known longitudinal coordinates and known smooth signed real profiles on disjoint ordered intervals within each family, flat at both endpoints, take $`f = \sum_i e^{i\lambda_i} f_i`$, $`g = \sum_j e^{i\mu_j} g_j`$ ($`\lvert f_i\rvert, \lvert g_j\rvert < 1/2`$, unknown mutual phases $`z_{ij} = e^{i(\mu_j - \lambda_i)}`$) and choose partial initial windows on the first positive legs. Write $`A_{<i}=\sum_{k<i}\int|f_k|`$ and $`B_{<j}=\sum_{k<j}\int|g_k|`$. For windows $`\Omega_{ij}`$ of angle lengths $`x = \int f_i > 0, y = \int g_j > 0`$ satisfying $`h = xy \le 1/8`$ and $`\lambda = x B_{<j} + y A_{<i} \le 1/8`$, the complex window average
```math
m_{ij} = \frac{1}{xy}\int_{\Omega_{ij}}(k - k_0 - i F_{tz})\,dt\,dz = \frac{1}{xy}\int_0^x\int_0^y z_{ij} e^{-i\Psi(\xi, \eta)}\,d\eta\,d\xi
```
at fixed prior history and entry phase $`c_0=\Psi_{\rm entry}`$ satisfies $`e^{ic_0} m(z) = z + r(z)`$ with $`\mathrm{Lip}\,r \le q = \lambda + h + \frac{h}{1 - h} \le \frac{11}{28} < 1`$, giving uniform bi-Lipschitz recovery $`(1 - q)\lvert z - z'\rvert \le \lvert m(z) - m(z')\rvert \le (1 + q)\lvert z - z'\rvert`$. Starting at the corner and updating the entry data at each inversion, measuring the first row and first column ($`p + q_1 - 1`$ windows) uniquely determines all $`z_{ij} = z_{i1} z_{1j}/z_{11}`$ and predicts every remaining contact.

**Theorem 3.2 (Coarsening Cancellation, Four-Sign Global Obstruction, 3D Rank-One Compatibility, and Open-Space Lift; `TESTS.md`, `VOLUME.md`, `LIFT.md`).**
1. *Full-contact erasure vs. global loop obstruction:* If each pulse has zero total integral (returns along its own geodesic arc), then $`\Psi = 0`$ on every exit edge and $`\int_{\Omega_{\mathrm{full}}} (k - k_0 - i F_{tz})\,dt\,dz = 0`$ identically for all $`z_{ij}`$, so arbitrarily many full-contact integrals fail to distinguish relative orientations while connected-tree partial windows invert independently. The four-sign matrix $`(z_{ij}) = ((1, 1), (1, -1))`$ produces smooth $`(T, F \equiv 0)`$ satisfying all conservation laws, every local jet identity, and every 3-of-4-contact subset, yet violates global rank-one compatibility with product `-1` and robust finite-window rejection margin $`2 - 4\varepsilon/(1 - 15/56) > 0`$ (for $`\varepsilon<41/112`$, using zero earlier net arcs and $`xy\le1/8`$. At $`\varepsilon = 0.1`$, `margin = 1.45365853659`). Conversely, two positive arcs in each family of length $`h \le 1/4`$ with $`z_{ij} = i`$ satisfy $`xy\cos(4h^2) \le \Psi(x, y) \le xy`$, generating a genuine raw-minor failure at contact `(2, 2)` removed identically by holonomy correction $`e^{i\Psi}`$.
2. *3D linear-operator rank-one test and finite-width lift:* Given a full 3D smooth symmetric stress tensor $`T`$ on $`[0, T_*]\times\mathbb{R}^3`$ (compactly supported deviations, $`C = \eta^{-1} - T`$ Lorentzian, $`\partial_\mu T^{\mu\nu} = 0`$, $`d=\sqrt{-\det C}`$, $`G = d C^{-1} - \eta \succeq 0`$, $`\mathrm{rank}\,G \le 2`$) and separated smooth initial patches on one common stationary background with data known up to independent $`\mathrm{SO}(2)`$ rotations fixing $`n`$, every realization obeys the KNOWN linear strictly hyperbolic wave equation
```math
\mathcal{L}_T U = \partial_\mu(C^{\mu\nu}\partial_\nu U) + (C^{\mu\nu} G_{\mu\nu}) U = 0.
```
Evolving $`N_3`$ into $`U`$ and each patch's transverse complex data into $`v_i`$, global realizability is equivalent to existence of a single Hermitian matrix $`R = R^* \succeq 0`$ with $`R_{ii} = 1`$ and $`\mathrm{rank}\,R = 1`$ satisfying $`U^2 + \Re\sum_{ij} R_{ij}\bar{v}_i v_j = 1`$ and $`U_\mu U_\nu + \Re\sum_{ij} R_{ij}\overline{\partial_\mu v_i}\partial_\nu v_j = G_{\mu\nu}`$ everywhere (unit diagonal and positivity without rank `1` are insufficient). Finally (post-numerics refinement `LIFT.md`), consistent finite schedules of the specified smooth planar pulses lift via transverse cutoff $`\lambda = \chi(x_\perp/R)`$ to smooth compactly supported 3D free solutions matching identically inside $`\lvert x_\perp\rvert < R_0`$ on $`[t_-, t_+]`$. The transverse scale must be sufficiently large for the chosen profiles and time interval, with $`R>R_0+t_+-t_-`$.

### 3.2 Tier II — Verified Contact Reconstruction, Round-Trip Cancellation, Obstruction, and Linear Compatibility Certificates (Tables 6–10)

Primary JSON certificate (`packet_535/raw/data.json`, `10` mutations rejected) passes all preregistered tolerances with zero anomalies: `inv_change_err` $`\le 7.731 \times 10^{-8}`$, on fine grids `n >= 64` (`n = 64, 128`) `inv_fine_err` $`\le 7.731 \times 10^{-8}`$, `pred_fourth_err` $`\le 3.222 \times 10^{-8}`$, and `linear_err` $`\le 1.661 \times 10^{-6}`$, alongside all-grid `iter_last_err` $`\le 4.337 \times 10^{-19}`$, `back_exit_err` $`\le 6.939 \times 10^{-18}`$, `back_total_err` $`\le 1.735 \times 10^{-19}`$, and `jet_res_err` $`\le 5.274 \times 10^{-16}`$.

**Table 6 (Package 535 — Series 1 and Series 2 Four-Contact Forward and Three-Contact Inverse Reconstruction (`cases`)).**

Series 1 (equal phases $`f = (0, 0), g = (\pi/2, \pi/2)`$: `corner = 0.0399964446257`, nonzero `raw = 0.0399937787234` vs. holonomy-corrected `fixed = 1.11022886193e-16`) and Series 2 ($`f = (0, 0.7), g = (1.1, -0.4)`$: `corner = 0.0354844281857`, fourth-contact prediction `pred = 3.22115786632e-08` at `n = 64` and `3.72380122987e-16` at `n = 128`; `inv_change_err` $`\le 7.731 \times 10^{-8}`$, on fine grids `n >= 64` `inv_fine_err` $`\le 7.731 \times 10^{-8}`$ and `pred_fourth_err` $`\le 3.222 \times 10^{-8}`$, all-grid `iter_last_err` $`\le 4.337 \times 10^{-19}`$).

| `series` | `n` | `corner` | `raw` | `fixed` | `observed` | `error` | `pred` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `1` | `16` | `0.0399964309469` | `0.0399937650472` | `4.01692182854e-18` | `1.62287289324e-06` | `1.62372818298e-06` | `3.76602097654e-08` |
| `1` | `32` | `0.0399964413712` | `0.0399937754695` | `1.63997987319e-18` | `3.86339174645e-07` | `3.86541979064e-07` | `8.95484237689e-09` |
| `1` | `64` | `0.0399964439749` | `0.0399937780727` | `2.71219277596e-18` | `7.72648784487e-08` | `7.73053968797e-08` | `1.79037464418e-09` |
| `1` | `128` | `0.0399964446257` | `0.0399937787234` | `1.11022886193e-16` | `0` | `1.11121199774e-16` | `0` |
| `2` | `16` | `0.0354844199583` | `0.035482558321` | `1.11022302463e-16` | `5.53017324313e-07` | `8.64584038436e-07` | `6.76121265546e-07` |
| `2` | `32` | `0.0354844262282` | `0.03548256459` | `1.57009245868e-16` | `1.31658726363e-07` | `2.05884712044e-07` | `1.61042564348e-07` |
| `2` | `64` | `0.0354844277943` | `0.0354825661558` | `1.57009245868e-16` | `2.63311420343e-08` | `4.1178510982e-08` | `3.22115786632e-08` |
| `2` | `128` | `0.0354844281857` | `0.0354825665472` | `2.28878339926e-16` | `0` | `3.51083346858e-16` | `3.72380122987e-16` |

**Table 7 (Package 535 — Finest-Grid (`n = 128`) Complex Window Averages for Series 1 and Series 2 (`m`)).**

Complex partial-window averages $`m_{ij}`$ at `n = 128` showing memory rotation in Series 1 (`m_{11}` real part `0.00249998610274` rising to `0.062441365794` at `(2, 2)`) and full complex phase reconstruction in Series 2 (`0.42403938143` and `-0.90563573767` at `(2, 2)`).

| `series` | `i` | `j` | `re` | `im` |
|---:|---:|---:|---:|---:|
| `1` | `1` | `1` | `0.00249998610274` | `0.999994443127` |
| `1` | `1` | `2` | `0.0124990969995` | `0.999894439091` |
| `1` | `2` | `1` | `0.0124990969995` | `0.999894439091` |
| `1` | `2` | `2` | `0.062441365794` | `0.997996148819` |
| `2` | `1` | `1` | `0.455578738946` | `0.89019332496` |
| `2` | `1` | `2` | `0.917941232876` | `-0.396689614407` |
| `2` | `2` | `1` | `0.924839702295` | `0.3803140889` |
| `2` | `2` | `2` | `0.42403938143` | `-0.90563573767` |

**Table 8 (Package 535 — Complete Round-Trip Arc Cancellation vs. Partial-Window Signal (`back`)).**

Zero-integral round-trip pulse at $`z = e^{1.1i}`$: partial first-half window retains `local = 0.99999807159`, while full-contact integral and exit holonomy vanish (`back_total_err` $`\le 1.735 \times 10^{-19}`$, `back_exit_err` $`\le 6.939 \times 10^{-18}`$).

| `n` | `local` | `full` | `exit` |
|---:|---:|---:|---:|
| `16` | `0.999998003589` | `1.73472347598e-19` | `4.11996825544e-18` |
| `32` | `0.999998055446` | `6.01853107621e-36` | `6.93889390391e-18` |
| `64` | `0.999998068364` | `4.33680868994e-20` | `6.72205346941e-18` |
| `128` | `0.99999807159` | `2.87991202066e-21` | `6.12574227454e-18` |

**Table 9 (Package 535 — Global Four-Sign Obstruction and 128-Jet Exact Metric/Orientation Recovery (`signs`, `jets`)).**

Global obstruction of $`((1, 1), (1, -1))`$ (`failure = 2`, robust `margin = 1.45365853659`; every 3-of-4 completion has zero determinant) and 128-jet 4D Gram/orientation check (`minD = 0.824859890758`, `jet_res_err` $`\le 5.274 \times 10^{-16}`$, `reverse = 0`, `area = 0.0964194747049`).

| `failure` | `margin` | `n` | `minD` | `residual` | `reverse` | `area` |
|---:|---:|---:|---:|---:|---:|---:|
| `2` | `1.45365853659` | `128` | `0.824859890758` | `5.27355936697e-16` | `0` | `0.0964194747049` |

**Table 10 (Package 535 — Two-Arc Linearized Compatibility Matrix Test (`linear`)).**

Linear wave-operator recovery on two arcs along one great circle: `R = 0.999999584758` converges to `1` (on fine grids `n >= 64`: `linear_err` $`\le 1.661 \times 10^{-6}`$) while the rank-2 identity matrix `R = I` fails unitarity (`wrong = 0.924176707575`).

| `n` | `map` | `unit` | `R` | `wrong` |
|---:|---:|---:|---:|---:|
| `16` | `1.00724546159e-06` | `2.01503656849e-06` | `0.999973424609` | `0.92417861259` |
| `32` | `2.51811986152e-07` | `5.03760587467e-07` | `0.999993356128` | `0.924177161151` |
| `64` | `6.29530353402e-08` | `1.25940237128e-07` | `0.99999833903` | `0.92417679829` |
| `128` | `1.57382612498e-08` | `3.14850647776e-08` | `0.999999584758` | `0.924176707575` |

---

<a id="p536"></a>
## 4. Package 536: Multi-Direction Signed Slow Shell Dynamics and Sixth-Order Rotating-Branch Selection

### 4.1 Tier I — Signed Odd-Shell Slow Dynamics, Exact Rotating-Branch Classification, and Soft-Mode Spectrum (`SHELL.md`, `ROTATE.md`, `SELECT.md`, `SPECTRUM.md`, `SIGNS.md`, `MEASURE.md`)

On the fixed periodic 3-torus $`\mathbb{T}^3 = (\mathbb{R}/2\pi\mathbb{Z})^3`$, introduce stereographic coordinate $`u = 2(N_1 + i N_2)/(1 + N_3)`$ ($`r = \lvert u\rvert^2`$, $`\lambda = (1 + r/4)^{-2}`$, $`X = \partial u\cdot\partial\bar{u}`$, $`Y = \partial u\cdot\partial u`$ under $`\eta`$), giving the analytic expansion

```math
D = (1 + \tfrac{1}{2}\lambda X)^2 - \tfrac{1}{4}\lambda^2\lvert Y\rvert^2, \qquad \mathcal{L}_0 = -\tfrac{1}{2} X + \underbrace{\tfrac{1}{4} r X + \tfrac{1}{8}\lvert Y\rvert^2}_{L_4} + \underbrace{\bigl(-\tfrac{3}{32} r^2 X - \tfrac{1}{8} r\lvert Y\rvert^2 - \tfrac{1}{16} X\lvert Y\rvert^2\bigr)}_{L_6} + O_8.
```

**Theorem 4.1 (Signed Odd-Shell Slow System, Full-PDE Approximation, and Equal-Invariant Opposite Transfer; `SHELL.md`, `SIGNS.md`).**
1. *Exact slow closure on an odd shell:* Fix odd $`m \in \mathbb{Z}_{>0}`$ with non-empty shell $`\{k \in \mathbb{Z}^3 : \lvert k\rvert^2 = m\}`$, $`\Omega = \sqrt{m}`$, both signs $`\sigma = \pm 1`$, $`p = (\sigma\Omega, k)`$, and $`\theta_p = k\cdot x - \sigma\Omega t`$. Setting $`u = \varepsilon\sum_p a_p(\tau)e^{i\theta_p} + O(\varepsilon^3)`$ on slow time $`\tau = \varepsilon^2 t/(4\Omega)`$ (imposing $`\pi`$ shift oddness $`u(t, x + (\pi, \pi, \pi)) = -u(t, x)`$ to exclude zero spatial frequency), third-harmonic $`\pm 3\Omega`$ resonances vanish identically and the leading slow evolution closes to
```math
\dot{a}_p = i\sigma_p \partial_{\bar{a}_p}\Phi, \qquad \Phi = \sum_h f(s_h)\lvert B_h\rvert^2, \qquad B_h = \sum_{\{p, q\}:\, p+q=h,\, p \neq q} a_p a_q, \qquad f(s) = \tfrac{1}{2} s^2 - s,
```
where $`s_h = h_0^2 - \lvert\mathbf{h}\rvert^2`$. This system globally conserves $`\Phi`$, $`I_\pm = \sum_{\sigma = \pm 1}\lvert a_p\rvert^2`$, and $`\sum_p \sigma_p k_p\lvert a_p\rvert^2`$; for fixed initial amplitudes, matching the leading fast sum and its fast time derivative at launch, and for any fixed $`T > 0`$ and $`s \ge 5`$, sufficiently small $`\varepsilon > 0`$ yields exact smooth full-root solutions agreeing to $`O_T(\varepsilon^3)`$ in $`H^{s+1}\times H^s`$ on $`\lvert\tau\rvert \le T`$ (with $`(\langle e\rangle, \langle S\rangle, \langle q_3\rangle) = \varepsilon^2\sum_p(\Omega^2, \sigma_p\Omega k_p, -\sigma_p\Omega)\lvert a_p\rvert^2 + O(\varepsilon^4)`$). (Unlike Packages `529–530`, where an amplitude law was postulated standalone, here the homogeneous odd-shell slow system is derived directly from $`\mathcal{L}_0`$; spatial modulation and Floquet instability from Package `530` do NOT transfer automatically.)
2. *Equal-invariant opposite transfer:* On any odd shell containing two non-collinear opposite pairs, using both frequency signs on the full shell, let $`p_*=(+\Omega,k_*)`$ and let $`m_h`$ count unordered distinct-mode pairs summing to $`h`$. Taking unit-modulus amplitudes with $`a_{p_*} = +i`$ vs. $`a_{p_*} = -i`$ (all other $`a_p = 1`$) links the two full-root histories by exact symmetry $`u(t, x) \mapsto \overline{u(-t, -x)}`$, matching the exact full-field integrals ($`E, \mathbf{P}, Q_3`$). They also match $`I_+, I_-, \Phi`$ of the slow system and the quadratic stress averaged over space and one fast period while driving strictly opposite initial slow weight rates $`\frac{d}{d\tau}\lvert a_{p_*}\rvert^2\rvert_0 = \pm 2\sum_{q \neq p_*} f(s_{p_*+q})(m_{p_*+q} - 1) \neq 0`$. The slope is for the slow amplitudes. The full-field comparison gives opposite accumulated changes at a fixed small positive slow time, without identifying instantaneous fast-time derivatives.

**Theorem 4.2 (Complete Classification of Small Zero-Momentum Exact Rotating Branches, Soft-Mode Spectrum, and Observable Splitting; `ROTATE.md`, `SELECT.md`, `SPECTRUM.md`, `MEASURE.md`).**
1. *Exact three-branch classification with mandatory cubic feedback:* Consider exact rotating full-root solutions $`u = e^{-i\omega t}v(x)`$ with $`\omega \to 1`$, $`0 < \|v\|_{H^{s+2}} \to 0`$ ($`s \ge 4`$), $`\langle S\rangle = 0`$, and vanishing leading frequency shift $`\nu = \omega^2 - 1 = o(\varepsilon^2)`$ (where $`\varepsilon`$ is the norm of the $`m = 1`$ shell projection $`U = \varepsilon V`$). After spatial translations, zero momentum forces exact standing pairs $`V = \sqrt{2}\sum_{j=1}^3 c_j\cos x_j`$ ($`\sum n_j = 1, n_j = \lvert c_j\rvert^2`$), fourth-order stationarity forces $`C = \sum c_j^2\to0`$ (the reduced normal equation gives $`C=O(\lvert\nu\rvert+\varepsilon^2)`$). On the limiting manifold $`C=0`$ ($`c = (a + i b)/\sqrt{2}`$, unit normal $`\ell = a \times b`$, $`y_j = \ell_j^2`$, $`n_j = (1 - y_j)/2`$), exact Lyapunov–Schmidt elimination of the orthogonal complement yields cubic higher-harmonic correction at $`\nu=0`$ (with $`P`$ the first-shell projection and $`Y=(\nabla V)^2+V^2`$) $`W_3 = (1 - P)(\bar{V} Y)/4`$ contributing positively to the sixth-order reduced action
```math
\mathcal{R} = \langle L_6(V)\rangle + \frac{1}{32}\langle\lvert\nabla(\bar{V} Y)\rvert^2 - \lvert\bar{V} Y\rvert^2\rangle = \frac{4\sum_j n_j^3 - \sum_j n_j^2}{16} = \frac{-1 + \sum_j(5y_j^2 - 2y_j^3)}{64}.
```
(Computing $`\langle L_6(V)\rangle`$ without $`W_3`$ gives the WRONG negative sign on all three branches.) On the shape sphere $`\lvert\ell\rvert = 1`$, the critical condition for indices with $`y_i y_j>0`$ is $`(y_i - y_j)(10 - 6(y_i + y_j)) = 0`$ and the constrained second variation yields non-degenerate Hessian eigenvalues $`\frac{1}{16k}(10 - 12/k)`$ ($`k - 1`$ times) and $`-\frac{1}{32}(10/k - 6/k^2)`$ ($`3 - k`$ times) and classifies ALL limiting shapes up to translations, axis permutations, reflections, and overall phase into exactly three smooth global full-root families ($`\nu = -6\mathcal{R}\varepsilon^4 + O(\varepsilon^6)`$):
   - $`k = 1`$ (weights $`0, 1/2, 1/2`$, $`\mathcal{R} = 1/32`$, $`\omega^2 - 1 = -3\varepsilon^4/16 + O(\varepsilon^6)`$, shape maximum with Hessian $`(-1/8, -1/8)`$),
   - $`k = 2`$ (weights $`1/2, 1/4, 1/4`$, $`\mathcal{R} = 1/64`$, $`\omega^2 - 1 = -3\varepsilon^4/32 + O(\varepsilon^6)`$, shape saddle with Hessian $`(1/8, -7/64)`$),
   - $`k = 3`$ (weights $`1/3, 1/3, 1/3`$, $`\mathcal{R} = 1/144`$, $`\omega^2 - 1 = -\varepsilon^4/24 + O(\varepsilon^6)`$, shape minimum with Hessian $`(1/8, 1/8)`$).
   Any other $`C = 0`$ normal (such as $`(1, 2, 3)/\sqrt{14}`$ with weights $`13/28, 10/28, 5/28`$) has nonzero shape gradient and admits NO exact rotating branch.
2. *Soft-mode linearization spectrum and observable separation:* In the invariant even-parity subspace of the co-rotating full-PDE linearization, Schur reduction yields the characteristic pair ($`\sigma^2 = -\det H`$):
```math
\lambda_\pm = \begin{cases} \pm i\,\varepsilon^4(1/8 + O(\varepsilon^2)), & k \in \{1, 3\}, \\ \pm \varepsilon^4(\sqrt{14}/32 + O(\varepsilon^2)), & k = 2. \end{cases}
```
Hence the $`k = 2`$ branch is exponentially unstable (in first order at fixed conserved energy, momentum, and axial charge), while $`k = 1, 3`$ admit one purely oscillatory pair (neither full-spectrum nor nonlinear stability is claimed). Finally (post-numerics consequence `MEASURE.md`), $`dE = \omega\,dJ`$ ($`J = -\langle(e_3 \times N)\cdot\Pi\rangle = \varepsilon^2 + O(\varepsilon^4)`$) separates the three branches at identical small $`J`$ via $`\lim_{J \downarrow 0} (J - E)/J^3 \in \{1/32, 1/64, 1/144\}`$, and exact all-order stress isotropy $`\langle T^{11}\rangle = \langle T^{22}\rangle = \langle T^{33}\rangle`$ uniquely selects the $`k = 3`$ branch.

### 4.2 Tier II — Verified 48-Mode Shell Transfer, Sixth-Order Selection, and Trial Full-Root Certificates (Tables 11–14)

Primary JSON certificate (`packet_536/raw/data.json`, `10` mutations rejected) passes all preregistered tolerances with zero anomalies: `shell_grad_err` $`\le 5.612 \times 10^{-12}`$, `shell_phi_err` $`\le 2.911 \times 10^{-11}`$, `shell_third_err` $`\le 1.711 \times 10^{-12}`$ (across all `n = 12, 16`), `algebra_err` $`\le 4.469 \times 10^{-14}`$, `metric_err` $`\le 6.662 \times 10^{-16}`$, `form_grid_err` $`\le 6.065 \times 10^{-8}`$, `curv_err` $`\le 2.622 \times 10^{-4}`$, and `amp_small_err` $`\le 4.466 \times 10^{-5}`$. Note transparently (`REJECTED.md`) that Table 14 evaluates the full root action at $`\omega = 1`$ on cubic-corrected trial profiles (not exact branches) to verify the sixth-order value, gradient, and shape-sphere Hessian convergence.

**Table 11 (Package 536 — 48-Mode Signed Shell (`m = 5`) Slow-Dynamics Invariants and Opposite-Transfer Rates (`shell`)).**

Conjugate single-mode preparations (`case = 0, 1`: `Phi = 220152`, exact opposite `slope = 13032` and `-13032`, zero `laws = 0`, `moment = 0`, `phaseRate = 0`) alongside generic non-symmetric `case = 2` (`Phi = 75153.638896`, `slope = -555.661564116`).

| `case` | `count` | $`\Phi`$ | `slope` | `laws` | `moment` | `phaseRate` |
|---:|---:|---:|---:|---:|---:|---:|
| `0` | `48` | `220152` | `13032` | `0` | `0` | `0` |
| `1` | `48` | `220152` | `-13032` | `0` | `0` | `0` |
| `2` | `48` | `75153.638896` | `-555.661564116` | `5.22959453519e-12` | `1.7763568394e-15` | `0` |

**Table 12 (Package 536 — Cubic Action-Derivative and Third-Harmonic Null Verification on `n = 12, 16` (`shell.rows`)).**

4D spectral projection (`8 x n^3`) confirming slow-gradient identity (`shell_grad_err` $`\le 5.612 \times 10^{-12}`$), quartic energy (`shell_phi_err` $`\le 2.911 \times 10^{-11}`$), and vanishing third-harmonic $`\pm 3\Omega`$ projection across `n = 12, 16` (`shell_third_err` $`\le 1.711 \times 10^{-12}`$).

| `case` | `n` | `gradient` | `change` | `third` | `phiError` |
|---:|---:|---:|---:|---:|---:|
| `0` | `12` | `3.70137527082e-12` | `0` | `1.05418883711e-12` | `0` |
| `0` | `16` | `5.57413417124e-12` | `7.74119924585e-12` | `1.66336917156e-12` | `0` |
| `1` | `12` | `3.74994272135e-12` | `0` | `1.71003295651e-12` | `0` |
| `1` | `16` | `5.61139851014e-12` | `7.3556789703e-12` | `1.32021039132e-12` | `2.91038304567e-11` |
| `2` | `12` | `2.76158995246e-12` | `0` | `4.88316424997e-13` | `1.45519152284e-11` |
| `2` | `16` | `3.05899994761e-12` | `3.85865922646e-12` | `4.5229826534e-13` | `2.91038304567e-11` |

**Table 13 (Package 536 — Sixth-Order Shape Selection Decomposition: Direct `L_6` vs. Cubic Feedback `W_3` (`forms`, `n = 16`)).**

Decomposition across `case = 1, 2, 3` (critical shapes $`k = 1, 2, 3`$) and non-critical `case = 4` ($`\ell = (1, 2, 3)/\sqrt{14}`$): omitting `indirect` ($`W_3`$) flips every coefficient negative (`-0.03125`, `-0.046875`, `-0.0486111111111`), whereas `direct + indirect` matches `target` (`0.03125`, `0.015625`, `0.00694444444444`, `0.0143950437318`, `algebra_err` $`\le 4.469 \times 10^{-14}`$, `metric_err` $`\le 6.662 \times 10^{-16}`$).

| `case` | `direct` | `indirect` | `sixth` | `target` | `residual` |
|---:|---:|---:|---:|---:|---:|
| `1` | `-0.03125` | `0.0625` | `0.03125` | `0.03125` | `5.59319125286e-15` |
| `2` | `-0.046875` | `0.0625` | `0.015625` | `0.015625` | `2.16661381518e-14` |
| `3` | `-0.0486111111111` | `0.0555555555556` | `0.00694444444444` | `0.00694444444444` | `3.14844158062e-14` |
| `4` | `-0.0456450437318` | `0.0600400874636` | `0.0143950437318` | `0.0143950437318` | `3.85028162105e-14` |

**Table 14 (Package 536 — Full-Root Action and Shape-Sphere Curvature on Cubic-Corrected Trial Profiles (`forms`, `n = 16`)).**

Full-root evaluation across $`\varepsilon = 0.16, 0.08, 0.04`$ (`amp_small_err` $`\le 4.466 \times 10^{-5}`$, `form_grid_err` $`\le 6.065 \times 10^{-8}`$, `curv_err` $`\le 2.622 \times 10^{-4}`$): critical branches `1, 2, 3` converge to Hessian eigenvalues `(-1/8, -1/8)`, `(-7/64, 1/8)` (`speed = 0.116954644723` toward $`\sqrt{14}/32 \approx 0.116926793337`$), and `(1/8, 1/8)`, while non-critical `case = 4` retains nonzero `slope = 0.031348908986`.

| `case` | $`\varepsilon`$ | `value` | `slope` | `low` | `high` | `speed` |
|---:|---:|---:|---:|---:|---:|---:|
| `1` | `0.16` | `0.0316959613044` | `0` | `-0.123294869451` | `-0.123294869362` | `0.123294869407` |
| `1` | `0.08` | `0.0313669088443` | `1.29202204491e-13` | `-0.124477287602` | `-0.124477286661` | `0.124477287131` |
| `1` | `0.04` | `0.0312795720254` | `0` | `-0.124790097573` | `-0.124790068807` | `0.12479008319` |
| `2` | `0.16` | `0.0162993256475` | `3.23158168085e-13` | `-0.115367373244` | `0.122846064759` | `0.119048006303` |
| `2` | `0.08` | `0.015801579272` | `4.13592771142e-12` | `-0.110827948602` | `0.124360518702` | `0.11739940875` |
| `2` | `0.04` | `0.0156696537675` | `1.65435720678e-11` | `-0.109637116397` | `0.124760568062` | `0.116954644723` |
| `3` | `0.16` | `0.00717692354915` | `1.45468010958e-05` | `0.129762346274` | `0.129762347598` | `0.129762346936` |
| `3` | `0.08` | `0.00700617809656` | `1.51339600025e-05` | `0.126149758965` | `0.126149760535` | `0.12614975975` |
| `3` | `0.04` | `0.00696010808726` | `1.52879520812e-05` | `0.125200238948` | `0.125200257665` | `0.125200248307` |
| `4` | `0.16` | `0.0148812943832` | `0.0319538875341` | `-0.0298216222898` | `0.0969078050991` | `0.0537582362118` |
| `4` | `0.08` | `0.0145227324659` | `0.0314735850291` | `-0.0295076675391` | `0.0966998840358` | `0.0534171136359` |
| `4` | `0.04` | `0.0144273558071` | `0.031348908986` | `-0.029431965094` | `0.096654310321` | `0.053335975547` |

---

<a id="p537"></a>
## 5. Package 537: Confluent Double-Breather Coalescence, Separation Law, and Preserved First-Run Correction

### 5.1 Tier I — Exact Confluent Limit, Three-Branch Discriminant, Single-Visit Integral, and Equal-Integral Splitting (`FAMILY.md`, `DISTANCE.md`, `VISIT.md`, `STABILITY.md`, `CORRECTION.md`)

On the $`1+1`$ equatorial-rotor background ($`N_\infty = (\cos T, \sin T, 0)`$, $`0 < a < 1`$, $`s = \sqrt{1 - a^2}`$, $`T = at`$, $`X = ax/s`$) with positive frame $`G = (N, E, F)`$ ($`G \to R_3(T)`$ at $`X \to -\infty`$) satisfying $`N_T = C E`$, $`N_X = S F`$, $`E_T = -CN + \frac{1}{2}\phi_X F`$, $`E_X = \frac{1}{2}\phi_T F`$, $`C + iS = e^{i\phi/2}`$, the compatibility equation in this sector reduces exactly to $`\phi_{TT} - \phi_{XX} + \sin\phi = 0`$ with $`\sqrt{D} = (1 - a^2 C^2)/s \ge s`$, relative work density $`w = (a^2/s)\rho`$ ($`\rho = 1 - C F_3`$, $`J = -S E_3`$, $`\rho_T + J_X = 0`$, $`M = \int\rho\,dX = W/a = -\Delta Q_3`$), and additional exact Cauchy integral $`H = \int[\frac{1}{2}(\phi_T^2 + \phi_X^2) + 1 - \cos\phi]\,dX`$.

**Theorem 5.1 (Confluent Two-Pair Family, Exact Discriminant, and Uniform Separation Law; `FAMILY.md`, `DISTANCE.md`).**
1. *Non-singular coalescence at fixed relative work $`M`$:* Fix $`0 < k_0 < 1`$. For small nonzero real or purely imaginary $`z`$, let $`k = \cos\beta > 0`$ solve $`k^2 - k_0 k\cos z - \sin^2 z = 0`$ ($`\omega = \sin\beta`$, $`A = \frac{1}{2}\tan\beta`$, $`B = \tan^2\beta`$), with Hirota entries $`p_\pm = e^{i(\beta \pm z)}`$, $`U_\pm = \pm A e^{l(\beta \pm z)}/(2z)`$ ($`l(b) = X\cos b + iT\sin b`$) and their conjugates in $`f = \sum_{I \subset \{1,2,3,4\}} i^{\lvert I\rvert}\prod_{j\in I} U_j \prod_{j < h \in I} ((p_j - p_h)/(p_j + p_h))^2`$, $`C + iS = f/\bar{f}`$. As $`z \to 0`$, poles cancel identically and $`f \to f_0`$ with $`\lvert f_0\rvert \ge 1`$:
```math
f_0 = 1 + 2i\Re(ud) - \frac{1}{2}\Re(u^2) + \lvert u\rvert^2\bigl(B\lvert d\rvert^2 + B'\Re d + \tfrac{1}{4} B''\bigr) - \frac{i}{2}\Re\bigl(u^2\bar{u}(B^2\bar{d} + B B')\bigr) + \frac{1}{16} B^4\lvert u\rvert^4,
```
where $`u = A e^{l(\beta)}`$ and $`d = -\omega X + ikT`$. Primes denote derivatives of $`B`$ with respect to $`\beta`$ at coalescence. Across all three branches (zero phase jump modulo $`2\pi`$ and zero total angle momentum),
```math
M = \frac{8k\cos z}{k^2 - \sin^2 z} = \frac{8}{k_0}, \qquad H = 32k\cos z, \qquad \frac{MH}{256} - 1 = \frac{(1 - k^2)\sin^2 z}{k^2 - \sin^2 z}.
```
2. *Separation law and three dynamical regimes:* Defining $`L = \lvert\sin(kT\sin z)/z\rvert`$ ($`L = k\lvert T\rvert`$ at $`z = 0`$), $`R = k^{-1}\log(2L/\sqrt{B})`$, and $`X_c = k^{-1}\log(2/(BA))`$, as $`L \to \infty`$ (uniformly in $`T`$ for real $`z`$, and on bounded $`\lvert\eta T\rvert`$ for $`z = i\eta`$), the relative work splits in $`L^1((1 + \lvert X\rvert)\,dX)`$ into two identical even breather profiles (depending on the common time phase) of mass $`4/k`$ centered at $`X_c \pm R`$, yielding
```math
\mathcal{D}(T) = \frac{2}{M}\inf_y\int\lvert X - y\rvert\rho\,dX = 2R + o(1), \qquad \frac{2}{M}\int\lvert X\rvert\rho\,dX = 2R + o(1).
```
Consequently, at identical $`M = 8/k_0`$:
   - $`MH > 256`$ ($`z > 0`$): quasiperiodic (and for odd integers $`m = \omega\cos z/(k\sin z)`$, exact periodic with $`P = \pi/(k\sin z)`$) return up to $`R_3(P)`$, with the following transfer on the odd sequence. For each $`0<\epsilon<1`$ choose $`d=d(\epsilon)`$ so the confluent initial window contains more than $`(1-\epsilon/2)M`$. For all sufficiently large odd $`m`$ the net transfer out of this window over the first half-period and back over the second exceeds $`(1-\epsilon)M`$. Indeed the initial masses converge and the half-period mass vanishes by separation. The time-averaged occupancy tends to zero for each fixed window.
   - $`MH = 256`$ ($`z = 0`$): zero relative speed yet unbounded logarithmic separation $`\pm k_0^{-1}\log\lvert T\rvert + O(1)`$, destroying recurrence.
   - $`MH < 256`$ ($`z = i\eta`$): transition to linear splitting at physical speeds $`\pm s\tanh\lvert\eta\rvert`$.

**Theorem 5.2 (Finite Single-Visit Integral and Loss of Recurrence at Fixed $`(M, H)`$; `VISIT.md`, `STABILITY.md`).**
1. *Finite single-visit integral (post-control consequence):* Along the commensurate odd $`m`$ sequence ($`B_d(T) = \int_{-d}^d \rho\,dX`$), dominated convergence via $`B_d(T) \le C'_d (1 + \log(2 + L))^6/(1 + L^2)`$ yields
```math
\lim_{m \to \infty,\ m\text{ odd}} \int_{-P_m/2}^{P_m/2} B_d^{(m)}(T)\,dT = \int_{\mathbb{R}} B_d^{(0)}(T)\,dT = I_d < \infty,
```
so the mean fraction of total work inside the window decays as $`I_d/(M P_m) + o(P_m^{-1})`$.
2. *Non-universality of $`MH > 256`$ at fixed $`(M, H)`$:* For any returning $`z > 0`$ orbit, introducing opposite-sign boost parameters $`b_\pm=\sinh\eta_\pm`$, $`b_\pm = \pm r K_\pm`$ and adjusting the two inverse widths $`(K_+, K_-)`$ by the implicit-function theorem (with $`\kappa_\pm=\cos(\beta\pm z)`$ and Jacobian $`64(\kappa_-^{-2} - \kappa_+^{-2}) \neq 0`$ at $`r = 0`$) preserves BOTH $`M`$ and $`H`$ (and zero phase jump and zero mechanical spatial momentum) identically for arbitrarily small $`r \neq 0`$ while generating nonzero angle momentum $`16r(K_+^2 - K_-^2)`$ and linear separation. Hence no return criterion depends solely on $`(M, H)`$ outside the two-branch family.

### 5.2 Tier II — Preserved First-Run Failure Record (`first.json`) vs. Corrected Acceptance Certificates (Tables 15–19)

**Transparent First-Run Failure & Self-Correction Record (`CORRECTION.md`, `packet_537/raw/first.json`):** The preserved first run (`packet_537/raw/first.json`, SHA-256 `8e2dc964869f8da5f67c7255b1c2fe325e8366522e3a366f19076c4bd6dee887`, commit `f2f371124`) failed both confluent-limit and distance gates before pre-replay correction (`7c3e9b8d5`, with zero parameter or tolerance changes):
1. Omitting the $`i^2 = -1`$ sign on the same-side two-entry term of $`f_0`$ (writing $`+\frac{1}{2}\Re(u^2)`$ instead of $`-\frac{1}{2}\Re(u^2)`$, shifting $`f_0(0, 0)`$ by $`A^2 = 0.25`$ at $`A = 1/2`$) caused right-boundary frame closure failure `first_edge_fail` $`\le 7.321 \times 10^{-1}`$ (exact `0.732055290496` at `R = 40, h = 0.02`, `0.732055290063` at `R = 48, h = 0.02`, `M = 26.8354666165` vs. `11.313708499`, `H = 19.4781570259` vs. `22.627416998`) and non-convergent confluent-limit ratios stuck near `0.477` (`first_limit_fail` $`\le 4.775 \times 10^{-1}`$, exact `0.477427227232`).
2. Inverting a factor and omitting the center shift in $`R`$ offset the predicted asymptotic span by $`2\log(4)/k_0 \approx 3.9210340372`$ (`first_dist_fail` $`\le 3.929 \times 10^{0}`$, exact `3.92879185038` at `case = 1, t = P/2`).

After correcting only those two formulas, `packet_537/raw/data.json` (`10` mutations rejected) passes all preregistered tolerances: `grid_err` $`\le 1.006 \times 10^{-6}`$, `radius_err` $`\le 1.565 \times 10^{-8}`$, across fine-step grids `h = 0.02` (`R = 40, 48`) `mass_err` $`\le 4.527 \times 10^{-8}`$, `energy_err` $`\le 2.040 \times 10^{-10}`$, `edge_err` $`\le 1.655 \times 10^{-8}`$, `charge_err` $`\le 4.358 \times 10^{-7}`$, `norm_err` $`\le 6.296 \times 10^{-10}`$, and `metric_err` $`\le 1.958 \times 10^{-10}`$, together with `flux_err` $`\le 9.300 \times 10^{-8}`$.

**Table 15 (Package 537 — Preserved First-Run Failures (`first.json`) vs. Corrected Acceptance (`data.json`) Summary).**

Commensurate `m = 127` selector (`z = 0.00787238943712`, `P = 564.316074881`), flux-balance probe at $`T = 12 \pm 0.001`$ (`left = 5.23765351979`, `right = 5.23700181883`, `out = 0.325850572328`, `flux_err` $`\le 9.300 \times 10^{-8}`$), half-period transfer fraction `loss = 0.779585494029`, and preserved rejected first-run failures (`first_edge_fail` $`\le 7.321 \times 10^{-1}`$, `first_dist_fail` $`\le 3.929 \times 10^{0}`$, `first_limit_fail` $`\le 4.775 \times 10^{-1}`$).

| `z` | `P` | `left` | `right` | `out` | `loss` | `first_edge` | `first_dist` | `first_limit` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.00787238943712` | `564.316074881` | `5.23765351979` | `5.23700181883` | `0.325850572328` | `0.779585494029` | `0.732055290496` | `3.92879185038` | `0.477427227232` |

**Table 16 (Package 537 — Three-Branch Slice Integrals, Sign Discriminant, and Localization on Finest Box (`R = 48, h = 0.02`)).**

Finest-box comparison of confluent `case = 0` ($`M = 11.3137084956`$, $`H = 22.6274169979`$, `span = 18.619855335` at $`t = 512`$), returning `case = 1` (`sign = 6.19575759744e-05`, full-period return `change = 1.68087765928e-13`, `B4` dropping from `9.68403810096` to `0.86403507148` and back), and splitting `case = 2` (`sign = -0.000244399424663`); across fine-step grids `h = 0.02` (`R = 40, 48`, Tables 16–17): `mass_err` $`\le 4.527 \times 10^{-8}`$, `energy_err` $`\le 2.040 \times 10^{-10}`$, `edge_err` $`\le 1.655 \times 10^{-8}`$, `charge_err` $`\le 4.358 \times 10^{-7}`$, `norm_err` $`\le 6.296 \times 10^{-10}`$, and `metric_err` $`\le 1.958 \times 10^{-10}`$.

| `case` | `t` | `M` | `H` | `sign` | `B4` | `span` | `change` | `edge` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0` | `0` | `11.3137084956` | `22.6274169979` | `-3.00352742677e-10` | `9.68470631965` | `4.7767929023` | `0` | `1.69135156716e-09` |
| `0` | `64` | `11.3137085245` | `22.627416998` | `2.25825669276e-09` | `2.41095370488` | `12.7505057516` | `1.69617715172` | `9.05177495596e-09` |
| `0` | `512` | `11.3137085401` | `22.6274169982` | `3.63907259882e-09` | `0.0926715134004` | `18.619855335` | `1.70957819493` | `1.08226135051e-08` |
| `1` | `0` | `11.3137084956` | `22.6288189445` | `6.19575726515e-05` | `9.68403810096` | `4.77736800517` | `0` | `1.6911334957e-09` |
| `1` | `282.158037441` | `11.3137085219` | `22.6288189446` | `6.19598975686e-05` | `0.86403507148` | `15.6681471823` | `1.70792904943` | `8.77963376917e-09` |
| `1` | `564.316074881` | `11.3137084956` | `22.6288189446` | `6.19575759744e-05` | `9.68403810096` | `4.77736800517` | `1.68087765928e-13` | `1.69109776127e-09` |
| `2` | `0` | `11.3137084956` | `22.621886877` | `-0.000244399424663` | `9.68732807273` | `4.77452938699` | `0` | `1.69123324854e-09` |
| `2` | `192` | `11.3137085442` | `22.621886877` | `-0.000244395126369` | `0.163390129277` | `17.6888475749` | `1.70921535104` | `1.06344381971e-08` |

**Table 17 (Package 537 — Three-Branch Grid and Box Convergence Across (`R = 40, h = 0.04`) and (`R = 40, h = 0.02`)).**

Step-halving (`grid_err` $`\le 1.006 \times 10^{-6}`$) and box-extension (`radius_err` $`\le 1.565 \times 10^{-8}`$) convergence controls across all `8` time slices of the three branches.

| `R` | `h` | `case` | `t` | `M` | `H` | `B4` | `span` | `edge` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `40` | `0.04` | `0` | `0` | `11.3137084724` | `22.6274169979` | `9.68470642443` | `4.77679311383` | `2.63864459664e-08` |
| `40` | `0.04` | `0` | `64` | `11.3137089765` | `22.627416998` | `2.41095385564` | `12.750506431` | `1.45638981643e-07` |
| `40` | `0.04` | `0` | `512` | `11.313709269` | `22.6274169982` | `0.0926716121215` | `18.6198562132` | `1.79269706752e-07` |
| `40` | `0.04` | `1` | `0` | `11.3137084724` | `22.6288189452` | `9.68403820547` | `4.77736821666` | `2.63810856799e-08` |
| `40` | `0.04` | `1` | `282.158037441` | `11.3137089268` | `22.6288189446` | `0.864035166665` | `15.6681477413` | `1.43454562559e-07` |
| `40` | `0.04` | `1` | `564.316074881` | `11.3137084724` | `22.6288189452` | `9.68403820547` | `4.77736821666` | `2.63810676264e-08` |
| `40` | `0.04` | `2` | `0` | `11.3137084724` | `22.6218868769` | `9.68732817861` | `4.77452959861` | `2.64061519073e-08` |
| `40` | `0.04` | `2` | `192` | `11.313709346` | `22.621886877` | `0.163390258363` | `17.6888485647` | `1.72147826058e-07` |
| `40` | `0.02` | `0` | `0` | `11.3137084951` | `22.6274169979` | `9.68470631957` | `4.77679289853` | `1.05557142031e-09` |
| `40` | `0.02` | `0` | `64` | `11.3137085231` | `22.627416998` | `2.41095370498` | `12.7505057422` | `9.94346284877e-09` |
| `40` | `0.02` | `0` | `512` | `11.3137085378` | `22.6274169982` | `0.0926715136587` | `18.6198553209` | `1.65490705646e-08` |
| `40` | `0.02` | `1` | `0` | `11.3137084951` | `22.6288189445` | `9.68403810089` | `4.77736800139` | `1.05175959077e-09` |
| `40` | `0.02` | `1` | `282.158037441` | `11.3137085206` | `22.6288189446` | `0.864035071758` | `15.6681471742` | `1.2007751912e-08` |
| `40` | `0.02` | `1` | `564.316074881` | `11.3137084951` | `22.6288189446` | `9.68403810089` | `4.77736800139` | `1.05172443035e-09` |
| `40` | `0.02` | `2` | `0` | `11.3137084951` | `22.621886877` | `9.68732807266` | `4.77452938321` | `1.06954348613e-09` |
| `40` | `0.02` | `2` | `192` | `11.3137085417` | `22.621886877` | `0.163390129478` | `17.6888475592` | `1.47765036673e-08` |

**Table 18 (Package 537 — Asymptotic Separation Distance Comparison: Corrected vs. Rejected First-Run `pred` (`R = 48, h = 0.02`)).**

Direct span vs. corrected `pred` (within `0.036` at all four slices: `18.619855335` vs. `18.6249047259` at `t = 512`, `15.6681471823` vs. `15.6616007922` at `t = P/2`) contrasted against preserved rejected `first_pred` (`8.82232329122` to `14.703872152`, `first_dist_fail` $`\le 3.929 \times 10^{0}`$).

| `case` | `t` | `L` | `span` | `pred` | `first_pred` |
|---:|---:|---:|---:|---:|---:|
| `0` | `64` | `45.2548339959` | `12.7505057516` | `12.7433558651` | `8.82232329122` |
| `0` | `512` | `362.038671968` | `18.619855335` | `18.6249047259` | `14.703872152` |
| `1` | `282.158037441` | `127.026236188` | `15.6681471823` | `15.6616007922` | `11.739355332` |
| `2` | `192` | `262.925631282` | `17.6888475749` | `17.7245703038` | `13.8083200468` |

**Table 19 (Package 537 — Confluent-Limit Convergence Under Parameter Halving (`limits`) vs. Rejected First Run (`first.json`)).**

Second-order $`O(\lvert z\rvert^2)`$ convergence to corrected `f_0` (`0.00134129921125 -> 0.000335303615457 -> 8.38245721443e-05` for `case = 1`, `0.005281648158 -> 0.00132074712654 -> 0.000330207490492` for `case = 2`) contrasted against non-convergent rejected `first_start` and `first_quarter` stuck near `0.477` (`first_limit_fail` $`\le 4.775 \times 10^{-1}`$).

| `case` | `start` | `half` | `quarter` | `first_start` | `first_quarter` |
|---:|---:|---:|---:|---:|---:|
| `1` | `0.00134129921125` | `0.000335303615457` | `8.38245721443e-05` | `0.477427227232` | `0.477309077079` |
| `2` | `0.005281648158` | `0.00132074712654` | `0.000330207490492` | `0.47680270269` | `0.477270131749` |

---

<a id="p538"></a>
## 6. Package 538: Canonical Symplectic-Pairing Rigidity, Exact Torus Cycle, and Scale-Consistent Seam Refinement

### 6.1 Tier I — Non-Cone Hessian Rigidity, Exact Periodic Cycle Action/Shear, and Seam-Norm Scaling (`PAIR.md`, `RIGID.md`, `CYCLE.md`, `REFINE.md`)

For smooth $`3+1`$ solutions of $`\mathcal{L}_0 = 1 - \sqrt{D}`$ in local sphere coordinates $`q^A`$ ($`P_A^\mu = \partial \mathcal{L}_0 / \partial q^A_\mu`$, $`p_A = P_A^0`$), two linearized variations $`u = (u_q, u_p)`$, $`v = (v_q, v_p)`$ generate the canonical conserved antisymmetric current

```math
j^\mu(u, v) = u_q^A\,\delta_v P_A^\mu - v_q^A\,\delta_u P_A^\mu, \qquad \partial_\mu j^\mu = 0, \qquad j^0 = u_q\cdot v_p - v_q\cdot u_p,
```
yielding $`j^\mu = (\mathbf{a} \times \mathbf{b})\cdot(N \times P^\mu)`$ for rotations $`u_q = \mathbf{a}\times N, v_q = \mathbf{b}\times N`$ and $`j^0(\partial_t, v) = \delta_v h_{\mathrm{en}} + \partial_i(P^i\cdot v_q)`$ for time translations. Under an additive action-difference phase map $`Z(\Delta S) = \exp(i\lambda\Delta S)`$, continuous seam variation forces a single $`\lambda`$ across joined regions whenever $`p \neq 0`$, without selecting any distinguished nonzero scale $`\lambda`$.

**Theorem 6.1 (Local Canonical Pairing Rigidity via Non-Cone Skew Hessian Coupling; `PAIR.md`, `RIGID.md`).**
1. *Non-cone skew coupling:* At a target point in orthonormal coordinates let $`Q_{A\mu}=q^A_\mu`$. Differentiating $`P_A^\mu`$ gives
```math
\mathcal{L}_{q_\mu^A q_\nu^B} = -\sqrt{D}\,\bigl(g^{\mu\nu} K_{AB} + d_A^\mu d_B^\nu - d_A^\nu d_B^\mu\bigr), \qquad K = (I + Q\eta^{-1}Q^\top)^{-1} \succ 0, \quad d = KQ\eta^{-1}.
```
Although the skew $`(\mu, \nu)`$ term drops from the principal symbol, normalizing the $`00`$ block to $`I`$ produces the spatial-temporal antisymmetric coupling $`B^i = b_i J`$ ($`J_{12} = 1 = -J_{21}`$) with the following exact amplitude and commutator identity for real symmetric $`M`$
```math
\lvert b_i\rvert = \frac{\lvert F_{0i}\rvert}{\sqrt{D}\,(-g^{00})}, \qquad \|[M, B^i]\|_{\mathrm{Frob}} = 2\lvert b_i\rvert\,\|M - \tfrac{1}{2}(\mathrm{tr}\,M) I\|_{\mathrm{Frob}}.
```
2. *Global rigidity theorem:* Let $`\mathcal{W} = ((U, M), (-M^\top, Z))`$ be any smooth local antisymmetric bilinear pairing of $`(\delta q, \delta p)`$ **without spatial derivatives of variations** whose spatial integral is conserved for all compactly supported pairs of linearized solutions on small time slabs of a connected smooth $`3+1`$ history ($`D > 0`$). Use canonically paired normalized coordinates with unit temporal Hessian. Integrating the skew part by parts in the second variation gives a skew connection $`\Gamma_\mu`$ and symmetric potential $`V`$. Write the momentum variation as $`\pi=r+(B^i\partial_i+C)y`$ in terms of normalized displacement $`y`$ and reduced momentum $`r`$ (here $`C`$ is order zero). Then $`Z = 0`$, $`M = M^\top`$, $`U'=U+M(B^i\partial_i+C)-(B^i\partial_i+C)^*M=0`$, and
```math
\partial_\mu M + [\Gamma_\mu, M] = 0, \qquad [M, V] = 0, \qquad [M, B^i] = 0.
```
To see this, test conservation on arbitrary compact Cauchy data. The second-order spatial symbol forces $`Z=0`$ and $`M=M^\top`$. In the reduced variables the mixed equation forces $`[M,B^i]=0`$ at first order and $`U^\prime=0`$ in its skew part. Commutation with the covariant spatial operator gives spatial parallelism at first order and $`[M,V]=0`$ at order zero. The symmetric mixed equation then gives temporal parallelism. If $`F_{0i} = N\cdot(N_t \times N_i) \neq 0`$ holds at even ONE point of the connected history, then $`M`$ is forced to be a SINGLE constant scalar multiple of $`I`$ everywhere (even across quiet or static subdomains), so the pairing is globally a single real constant multiple of $`j^0`$. (If a smooth finite-jet rule applies uniformly across all histories, one single constant governs every history. Conversely, on a single fixed static vacuum or homogeneous equatorial rotor where $`F_{0i} \equiv 0`$ everywhere, at least two independent canonical weights survive.)

**Theorem 6.2 (Exact Periodic Torus Cycle, Action-Period Derivative, Jordan Shear, and Scale-Consistent Seam Refinement; `CYCLE.md`, `REFINE.md`).**
1. *Exact torus cycle and variational shear:* For $`k>0`$ on a 3-torus of length $`V = 2\pi/k`$ along $`x`$ (unit transverse area), the exact smooth periodic solution $`N_1 + i N_2 = \sin f(t)\,e^{ikx}`$, $`N_3 = \cos f(t)`$ has conserved $`b = \sqrt{1 + k^2 m}`$ ($`0 < m < 1`$), $`\sin f = \sqrt{m}\sin\theta`$, $`dt = b\,d\theta/(k\sqrt{1 - m\sin^2\theta})`$, $`\sqrt{D} \ge 1/b`$, period $`T = (4b/k)\int_0^{\pi/2}(1 - m\sin^2\theta)^{-1/2}\,d\theta`$, and nonzero $`F_{0x} = k\dot{f}\sin f`$ inside each open quarter-period. Choose $`\theta(0)=0`$ with $`\cos f>0`$. The auxiliary angle traverses one turn per period, and $`kx`$ one turn per spatial cell. For $`\tau=T/2`$, the half-period action $`S_{1/2}`$ and closed-cycle canonical integral satisfy
```math
S_{1/2} = \frac{1}{2}\oint\int p\,dq\,d^3x - V(b - 1)\frac{T}{2} < 0, \qquad \frac{dS_{1/2}}{db} = -V(b - 1)\tau'(b) < 0,
```
varying continuously to `0` as $`m \to 0`$ (forcing $`\lambda = 0`$ if an endpoint-only phase depended solely on boundary maps across all such half-periods). At zero energy flux the second internal component on $`|x|<\pi/(2k)`$ is $`2\sqrt m\cos\theta`$. The net outward transfer through both cuts during the first half-period is $`4\sqrt{m}`$ in the original normalization, also obtained by integrating $`2(k/b)\sin f\cos f`$ in time. It varies with $`m`$ at fixed turn counts and reverses in the next half-period, while shifting cuts by $`c(t)`$ adds the exact sweep term in the derivative of the enclosed moment $`-2k\sqrt{m}\,\dot{c}\cos\theta\sin(kc)`$. The fixed-period return derivative $`B`$ on $`(u = \partial_t, v = \partial_b)`$ ($`\Omega(u, v) = V`$) obeys the exact Jordan shear $`Bu = u`$, $`Bv = v - T'(b)u`$ ($`T'(b) > 0`$).
2. *Scale-consistent seam refinement:* Partitioning the circle into $`n\ge2`$ equal intervals of length $`\ell = V/n`$ with first-quarter complex seam currents $`I(x) = \int_0^{T/4}(q_2^x - i q_1^x)\,dt = -i\sqrt{m}\,e^{ikx}`$ and weighted seam residuals $`r_j = (c_{j+1} - c_j)I(x_{j+1/2})`$ obeys the exact discrete spectral inequality
```math
\sum_j \lvert r_j\rvert^2 = m\sum_j \lvert c_{j+1} - c_j\rvert^2 \ge 4m\sin^2(\pi/n)\sum_j \lvert c_j - \bar{c}\rvert^2, \qquad \ell\sum_j \lvert c_j - \bar{c}\rvert^2 \le \frac{\ell^2}{4m\sin^2(\pi/n)}\sum_j \frac{\lvert r_j\rvert^2}{\ell}.
```
Raw squared residuals decay as $`O(1/n)`$ on fixed-amplitude smooth weight drift (creating false agreement under an unscaled tolerance), whereas the $`\ell^{-1}`$ scaled seam energy controls the variance with limiting inequality coefficient $`1/(mk^2)`$ (generalizing to unequal intervals $`\ell_j`$ with coefficient $`(k^{-2} + \max_j\ell_j^2/6)/m`$, while full-period integration annihilates $`I_j = 0`$ identically).

### 6.2 Tier II — Verified Root-Hessian, Torus-Cycle, Return-Matrix, and Seam-Refinement Certificates (Tables 20–24)

Primary JSON certificate (`packet_538/raw/data.json`, `10` mutations rejected) passes all preregistered fine-grid tolerances (`jet_worst_err` $`\le 2.221 \times 10^{-16}`$, `cycle_grid_err` $`\le 1.148 \times 10^{-7}`$, all-grid `action_err` $`\le 5.330 \times 10^{-15}`$ across `n = 64, 128, 256`, at `n = 256` `flux_err` $`\le 7.651 \times 10^{-9}`$ and `moving_err` $`\le 1.657 \times 10^{-8}`$, on fine grids `n >= 128` `deriv_err` $`\le 1.379 \times 10^{-8}`$, at finest `n = 512` `rk_err` $`\le 2.813 \times 10^{-8}`$ and `omega_err` $`\le 4.703 \times 10^{-11}`$, and all-partition `seam_err` $`\le 6.662 \times 10^{-16}`$). Transparently, at steep amplitude `m = 0.9`, coarse `n = 64` Simpson quadrature exhibits `deriv_coarse_64_err` $`\le 5.827 \times 10^{-4}`$ (exact `0.000582625578886`) before dropping by four orders of magnitude to `8.47545322813e-09` (`n = 128`) and `1.3781125574e-08` (`n = 256`).

**Table 20 (Package 538 — Root-Action Hessian Finite-Difference Convergence and Non-Cone Coupling Sensitivity (`jets`)).**

Three 4D jets confirming second-order Hessian finite-difference convergence (`4x` reduction per halving), all `8` algebraic checks (`jet_worst_err` $`\le 2.221 \times 10^{-16}`$), and exact commutator singular values `low = high = pred = 2 ||b||` (`0.36022908438`, `0.6606464276`, and `0` when $`F_{0i} = 0`$).

| `case` | `D` | `coarse` | `medium` | `fine` | `worst` | `low` | `high` | `pred` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0` | `2.465975` | `6.98974121027e-07` | `1.7474327918e-07` | `4.36858316188e-08` | `5.55111512313e-17` | `0.36022908438` | `0.36022908438` | `0.36022908438` |
| `1` | `2.0971` | `7.90903993098e-06` | `1.97725432249e-06` | `4.9431002358e-07` | `2.22044604925e-16` | `0.6606464276` | `0.6606464276` | `0.6606464276` |
| `2` | `0.84` | `1.4395848511e-06` | `3.59895666824e-07` | `8.99739533988e-08` | `0` | `0` | `0` | `0` |

**Table 21 (Package 538 — Exact Periodic Torus Cycle Action, Canonical Loop Integral, and Period Derivative (`cycles`)).**

Simpson convergence across `m = 0.2, 0.6, 0.9` and `n = 64, 128, 256` (`k = 2, V = pi`): exact `S = fromP < 0 < canon` (across all `n = 64, 128, 256`: `action_err` $`\le 5.330 \times 10^{-15}`$; `n = 128 -> 256` `cycle_grid_err` $`\le 1.148 \times 10^{-7}`$), fine `n >= 128` (`n = 128, 256`) `deriv_err` $`\le 1.379 \times 10^{-8}`$ (with coarse `m = 0.9, n = 64` `deriv_coarse_64_err` $`\le 5.827 \times 10^{-4}`$).

| `m` | `n` | `T` | `S` | `canon` | `fromP` | `dT` | `res` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.2` | `64` | `4.45323742027` | `-0.362411145688` | `4.05482044285` | `-0.362411145688` | `4.22676320539` | `1.6007239978e-10` |
| `0.2` | `128` | `4.45323742027` | `-0.362411145688` | `4.05482044285` | `-0.362411145688` | `4.22676320544` | `1.3068923721e-10` |
| `0.2` | `256` | `4.45323742027` | `-0.362411145688` | `4.05482044285` | `-0.362411145688` | `4.22676320539` | `1.6007239978e-10` |
| `0.6` | `64` | `7.18965061671` | `-3.01373391807` | `13.0338631035` | `-3.01373391807` | `7.57255879029` | `8.80682193838e-10` |
| `0.6` | `128` | `7.18965061674` | `-3.01373391815` | `13.0338631035` | `-3.01373391815` | `7.57255879145` | `7.41760430856e-10` |
| `0.6` | `256` | `7.18965061674` | `-3.01373391815` | `13.0338631035` | `-3.01373391815` | `7.57255879145` | `7.19555970363e-10` |
| `0.9` | `64` | `11.0587518558` | `-9.2424051632` | `21.2865855195` | `-9.2424051632` | `26.7988759185` | `0.000582625578886` |
| `0.9` | `128` | `11.0587831416` | `-9.24247154141` | `21.2865652786` | `-9.24247154141` | `26.8008586832` | `8.47545322813e-09` |
| `0.9` | `256` | `11.0587831422` | `-9.24247154273` | `21.2865652782` | `-9.24247154273` | `26.8008587609` | `1.3781125574e-08` |

**Table 22 (Package 538 — Half-Period Fixed and Quarter-Period Moving-Interface Moment Transfer (`cycles`, `n = 256`)).**

Exact half-period transfer `4 sqrt(m)` (`1.78885438561`, `3.09838668321`, `3.79473319985`; `flux_err` $`\le 7.651 \times 10^{-9}`$) and quarter-period moving-cut balance `fixed - sweep = 2 sqrt(m)` (`moving_err` $`\le 1.657 \times 10^{-8}`$, showing `sweep` is strictly nonzero).

| `m` | `minimum` | `transfer` | `fixed` | `sweep` |
|---:|---:|---:|---:|---:|
| `0.2` | `0.555555555556` | `1.78885438561` | `0.770932571872` | `-0.123494626937` |
| `0.6` | `0.294117647059` | `3.09838668321` | `1.33529438369` | `-0.213898968317` |
| `0.9` | `0.217391304348` | `3.79473319985` | `1.63539494823` | `-0.261971664442` |

**Table 23 (Package 538 — Variational Period-Return Matrix and Symplectic Area Conservation (`evolution`, `m = 0.6`)).**

Fourth-order RK4 variational integration over one full period `T = 7.18965061674`: at finest `n = 512`, return matrix error `rk_err` $`\le 2.813 \times 10^{-8}`$, symplectic determinant preservation `omega_err` $`\le 4.703 \times 10^{-11}`$, and Jordan shear `slope = 7.57255879017` matching `reference = 7.57255879145`.

| `n` | `err` | `omega` | `slope` | `reference` |
|---:|---:|---:|---:|---:|
| `128` | `6.31410416019e-06` | `4.80973840755e-08` | `7.57255879642` | `7.57255879145` |
| `256` | `4.31544122659e-07` | `1.50443901781e-09` | `7.5725587912` | `7.57255879145` |
| `512` | `2.81203196284e-08` | `4.70263827879e-11` | `7.57255879017` | `7.57255879145` |

**Table 24 (Package 538 — Scale-Consistent Seam Refinement Across `n = 3, 6, 12, 24` Subintervals (`cuts`, `m = 0.6`)).**

Exact spectral gap $`4m\sin^2(\pi/n)`$ (`1.8 -> 0.0408890084531`, `rank = n - 1`, `seam_err` $`\le 6.662 \times 10^{-16}`$): raw residual energy `loss` collapses from `0.108` to `0.0196267240575` at fixed `variance = 0.0628318530718`, while `scaled = loss / ell` stabilizes to `0.149937127222`.

| `n` | `rank` | `gap` | `expected` | `loss` | `scaled` | `variance` | `recovered` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `3` | `2` | `1.8` | `1.8` | `0.108` | `0.103132403124` | `0.0628318530718` | `5.55111512313e-17` |
| `6` | `5` | `0.6` | `0.6` | `0.072` | `0.137509870831` | `0.0628318530718` | `7.5127256517e-17` |
| `12` | `11` | `0.160769515459` | `0.160769515459` | `0.0385846837101` | `0.147382635362` | `0.0628318530718` | `7.43174646046e-17` |
| `24` | `23` | `0.0408890084531` | `0.0408890084531` | `0.0196267240575` | `0.149937127222` | `0.0628318530718` | `1.48781119834e-16` |

---

<a id="p539"></a>
## 7. Package 539: Toroidal Spin-Transport Energy Envelope, Cube-Root Cusp Threshold, and Preserved Resolution Records

### 7.1 Tier I — Universal Envelope, Full-Sphere Threshold $`A(r)`$, One-Sided Cusp, Great-Circle Branches, and Dual Elimination (`BOUND.md`, `LOOPS.md`, `CUSP.md`, `CIRCLE.md`, `FREE.md`, `TIME.md`, `ZERO.md`)

On a flat 3-torus with volume averages $`\langle N \times \Pi\rangle = q e_3`$, $`\langle\mathbf{p}\rangle = p e`$ ($`\mathbf{p}_i = -\Pi\cdot N_i`$, $`q, p \ge 0`$, $`\lvert e\rvert = 1`$), define the minimal average work $`I(q, p; e) = \inf\langle h - 1\rangle`$ over all smooth periodic pairs $`(N, \Pi)`$ ($`h^2 = 1 + \lvert\Pi\rvert^2 + \lvert G\rvert^2 + \sum_{i < j} F_{ij}^2 + \lvert\mathbf{p}\rvert^2`$).

**Theorem 7.1 (Universal Energy Envelope, Exact Full-Sphere Transport Threshold, and One-Sided Cube-Root Cusp; `BOUND.md`, `LOOPS.md`, `CUSP.md`).**
1. *Universal envelope and reciprocal-lattice gap:* For all smooth periodic data on $`\mathbb{T}^3`$,
```math
I(q, p; e) \ge I_0(q, p) = \begin{cases} \sqrt{(1 + q^2)(1 + p^2/q^2)} - 1, & 0 \le p < q^2, \\ p, & p \ge q^2. \end{cases}
```
For $`0 < p < q^2`$, equality $`I = I_0`$ holds if and only if $`(p/q)e`$ lies in the reciprocal lattice (attained uniquely up to azimuth by the exact equatorial spiral $`N_1 + i N_2 = \exp(i\Omega t - i(p/q)e\cdot x)`$, $`\Omega = q\sqrt{1 + (p/q)^2}/\sqrt{1 + q^2}`$); otherwise $`I > I_0`$ strictly. For $`q = 0, p > 0`$, $`I = p`$ on every axis (attained on rational axes, strict infimum on irrational axes).
2. *Exact threshold $`b \ge A(r)`$ on $`S^2`$:* For $`q, p > 0`$ along a primitive reciprocal vector $`\kappa e`$ ($`\kappa > 0`$, $`r = q/\kappa`$, $`b = p/\kappa^2`$), let $`A(r) = \min\{\langle\lvert m'\rvert^2\rangle : m : S^1 \to S^2,\ \langle m \times m'\rangle = r e_3\}`$. Then
```math
I(q, p; e) = p \iff b \ge A(r),
```
always attained by exact smooth traveling waves $`N = m(-\kappa e\cdot x + \kappa t)`$, $`\Pi = \kappa m'`$ ($`D \equiv 1`$). At $`b = A(r)`$, constant speed $`\lvert m'\rvert^2 = A(r)`$ is forced and smooth minimizers obey $`m'' + b_* m = \lambda m_3(m \times m')`$ for non-integer $`r`$ (here $`b_*=A(r)`$); for $`b > A(r)`$, positive speed reparametrizations tuned to $`\langle|m^\prime|^2\rangle=b`$ attain $`I = p`$. With $`n = \lfloor r\rfloor`$, $`(2n + 1)r - n(n + 1) \le A(r) \le \lceil r\rceil r`$, giving exact $`A(r) = r`$ on $`0 < r < 1`$ (two constant latitudes $`z = \pm\sqrt{1 - r}`$) and strict lower inequality on $`n < r < n + 1`$ for $`n \ge 1`$.
3. *Sharp one-sided cube-root cusp at every integer $`n \ge 1`$:* As $`\epsilon \downarrow 0`$,
```math
A(n - \epsilon) = n(n - \epsilon), \qquad A(n + \epsilon) = n^2 + n\left(\frac{48}{\pi^2}\right)^{1/3}\epsilon^{1/3} + o(\epsilon^{1/3}).
```
Below $`n`$, constant latitude is exact for small $`\epsilon`$. Above $`n`$, local azimuthal reversal ($`n + \varphi' < 0`$ on measure $`\mu \asymp \epsilon^{1/3}`$) is required, and every sequence optimal up to $`o(\epsilon^{1/3})`$ in cost obeys the universal asymptotic excess partition $`\langle z'^2\rangle/\sigma \to 1/3`$ and $`\langle\varphi'^2\rangle/\sigma \to 2/3`$ ($`\sigma = A(n + \epsilon) - n^2`$, $`(48/\pi^2)^{1/3} \approx 1.69426171527`$).

**Theorem 7.2 (Great-Circle Branches, Dual Momentum Elimination, and Threshold Orbital Stability vs. Concentration; `CIRCLE.md`, `FREE.md`, `TIME.md`, `ZERO.md`).**
1. *Exact great-circle branches and planar lower bound:* On a rectangular torus with $`e`$ along the first axis of period $`2\pi/\kappa`$, restricting $`N`$ and $`\Pi`$ to the equator with longitudinal winding $`n \in \mathbb{Z}`$ ($`k = n\kappa`$) yields the exact minimum
```math
(1 + I_n)^2 = 1 + p^2 + q^2 + k^2 + 2\lvert p - qk\rvert,
```
attained at $`p=qk`$ by constant $`u=q`$, $`-\partial_e\theta=k`$ (where $`\Pi=u(e_3\times N)`$), and otherwise by exact smooth traveling-rotating waves $`\theta(t, x) = \theta_0(x - \delta s t) + d t`$, $`u(t, x) = u_0(x - \delta s t)`$ ($`\delta = \mathrm{sign}(p - qk)`$, $`s = (1 + \delta p)/(1 + I_n)`$, $`d = (q - \delta k)/(1 + I_n)`$), switching between adjacent windings $`k, K = k + \kappa`$ at $`p_c = \frac{1}{2}q(k + K) + \frac{1}{4}(K^2 - k^2)`$ for $`n\ge0`$ and $`q > (k + K)/2`$. Even with unrestricted tangent $`\Pi`$ on any fixed great circle, $`(1 + I_{\mathrm{plane}})^2 \ge (1 + p)^2 + \mathrm{dist}(q, \kappa\mathbb{Z})^2`$, whereas full-sphere competitors lie strictly below this planar lower bound both on $`p \ge \kappa^2 A(q/\kappa)`$ (non-integer $`q/\kappa`$) and, for $`0 < q < \kappa`$, just below threshold at $`p=\kappa q(1-\eta^2/2)`$ for sufficiently small nonzero $`\eta`$. Indeed set $`r=q/\kappa`$, $`s=-\kappa e\cdot x`$, $`N_1+iN_2=\sqrt r\exp(i(s+\eta\sin(2s)/2))`$, $`N_3=\sqrt{1-r}`$ and $`\Pi=(e_3\times N)q(1-\eta\cos(2s))/r`$. The mean constraints follow by integration and the strict gap at $`\eta=0`$ persists by continuity. No optimality of the trial for $`\eta\ne0`$ is claimed.
2. *Exact dual momentum elimination and threshold stability:* For any fixed smooth periodic map $`N`$ ($`B=I+GG^\top`$ on the tangent plane, $`L_N\Pi=(N\times\Pi,-G^\top\Pi)`$, $`C = \det B`$, $`Y = \omega \times N - Gv`$, $`\rho = Y^\top B^{-1}Y`$),
```math
\inf_{\Pi:\,\langle L_N\Pi\rangle = (q e_3, p e)} \langle h\rangle = \sup_{\omega, v:\,\rho \le 1\text{ everywhere}} \Bigl[\omega\cdot q e_3 + v\cdot p e + \bigl\langle\sqrt{C}\sqrt{1 - \rho}\bigr\rangle\Bigr],
```
with both sides infinite for infeasible data. The primal infimum is attained smoothly iff some constant multiplier pair has $`\rho < 1`$ everywhere and the following momentum meets the prescribed means, namely $`\Pi_* = \sqrt{C}\,B^{-1}Y/\sqrt{1 - \rho}`$ (yielding $`N_t = Y`$; joint minimizers with surjective differential of the six constraints evolve rigidly as $`\exp(t[\omega]_\times)(N, \Pi)(0, x - vt)`$). At exact threshold $`p = \kappa^2 A(q/\kappa)`$ (or on attainable spirals $`p < q^2`$), for fixed means and any specified tolerance, sufficiently small excess $`\langle h - 1\rangle - I < \delta`$ ($`I=p`$ at threshold and $`I=I_0>p`$ on the lower spiral branch) enforces uniform orbital closeness in $`W^{1,1}\times L^1`$ to the minimizing set throughout smooth evolution (protecting mean latitude sign on $`0 < q < \kappa`$), whereas for $`b > A(r)`$, narrow speed-bump reparametrizations carry finite excess $`\kappa^2(b - A)`$ with $`\max\lvert\nabla N\rvert \asymp \ell^{-1/2} \to \infty`$ at exact price $`p`$, breaking compactness.

### 7.2 Tier II — Preserved Resolution, Cancellation, and Zero-Winding Records with Verified Certificates (Tables 25–31)

**Transparent Self-Correction, Cancellation, and Coarse-Failure Records (`PRECISION.md`, `RESOLUTION.md`, `ZERO.md`):**
1. *Original coarse spectral-derivative gate FAILED (`RESOLUTION.md`, `packet_539/raw/resolution.json`):* On the original `N = 4096` grid at narrowest width `h = 0.00625`, the spectral derivative check exceeded the `1e-8` tolerance in two rows (`n = 1`: `6.029091065923027e-08`; `n = 2`: `1.2058182131846054e-07`, `coarse_spectral_fail` $`\le 1.206 \times 10^{-7}`$), retained verbatim in `packet_539/raw/data.json`. Diagnostic separation confirmed that every non-spectral identity stays below `1.843e-13` on `N = 4096` (`diag_rest_err` $`\le 4.641 \times 10^{-13}`$ across all three grids), while refined grids `N = 8192` and `N = 16384` pass the `1e-8` spectral derivative gate cleanly (`fine_spectral_err` $`\le 8.499 \times 10^{-12}`$).
2. *Cancellation-free cusp cross-check (`PRECISION.md`, `packet_539/raw/precision.json`):* Because direct `4096 -> 8192` ratio drift reached `pulse_grid_err` $`\le 9.402 \times 10^{-7}`$ (exact `9.40132005134e-07`, close to the `1e-6` gate) due to subtracting near-equal numbers, a cancellation-free algebraic evaluation was preregistered before rerun, achieving `alt_grid_err` $`\le 2.023 \times 10^{-13}`$ (`4096 -> 8192`) and `stable_grid_err` $`\le 2.665 \times 10^{-15}`$ (`8192 -> 16384`), while `compare_err` $`\le 1.042 \times 10^{-6}`$ (`< 2e-6`) and `refined_grid_err` $`\le 4.505 \times 10^{-7}`$ (`8192 -> 16384`).
3. *Zero-winding great-circle correction (`ZERO.md`, `packet_539/raw/zero.json`):* An intermediate note misidentified `work = 0.523154621173` (`n = 1`) as the great-circle minimum at `Q = P = 0.4, kappa = 1`. The true great-circle minimum is `n = 0` with `work = sqrt(2.12) - 1 = 0.456021977856` (`zero_err` $`\le 1.777 \times 10^{-15}`$), strictly between full-sphere `0.4` and `n = 1` `0.523154621173`, matching the planar lower bound.

All remaining preregistered gates pass (`algebra_err` $`\le 7.443 \times 10^{-13}`$, `price_grid_err` $`\le 9.604 \times 10^{-15}`$, `10` mutations rejected).

**Table 25 (Package 539 — Exact Great-Circle Branches Including Corrected Zero-Winding Minimum (`circle`, `zero.json`, `N = 1024`)).**

All `11` preregistered great-circle rows (`data.json`) plus the corrected zero-winding minimum row (`zero.json`, `Q = P = 0.4, n = 0`: `work = 0.456021977856 < 0.523154621173`, `zero_err` $`\le 1.777 \times 10^{-15}`$), including exact switch tie at `Q = 2.4, P = 4.35` (`work = 4.53014466357` for `n = 1, 2`, `algebra_err` $`\le 7.443 \times 10^{-13}`$, `price_grid_err` $`\le 9.604 \times 10^{-15}`$).

| `Q` | `P` | `n` | `work` | `speed` | $`\omega`$ | `D` | `err` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `1.5` | `1` | `1` | `1.5` | `0` | `1` | `0.0648435705557` | `1.50990331349e-14` |
| `1` | `1.6` | `1` | `1.6` | `1` | `0` | `1` | `1.86517468137e-14` |
| `2.4` | `4.35` | `1` | `4.53014466357` | `0.967424963626` | `0.253157934407` | `0.149826342053` | `6.53699316899e-13` |
| `2.4` | `4.35` | `2` | `4.53014466357` | `0.605770771616` | `0.795639222421` | `0.134470340662` | `4.79616346638e-14` |
| `1.5` | `1.5` | `1` | `1.5495097568` | `0.980580675691` | `0.196116135138` | `0.615384615385` | `2.22044604925e-15` |
| `0.4` | `0.2` | `0` | `0.264911064067` | `0.948683298051` | `0.316227766017` | `0.580246604376` | `8.881784197e-16` |
| `0.4` | `0.4` | `1` | `0.523154621173` | `0.919145030018` | `-0.393919298579` | `1.72413793103` | `6.05071548421e-15` |
| `2.4` | `4.34` | `1` | `4.5204709944` | `0.967308768657` | `0.253601549835` | `0.149765073165` | `7.44293515709e-13` |
| `2.4` | `4.34` | `2` | `4.52409268568` | `0.604624178131` | `0.796510893346` | `0.131528484851` | `4.35207425653e-14` |
| `2.4` | `4.36` | `1` | `4.53981949164` | `0.967540550389` | `0.2527158154` | `0.149888583141` | `6.78568312651e-13` |
| `2.4` | `4.36` | `2` | `4.53620808857` | `0.606913603362` | `0.794767813927` | `0.137501558105` | `4.79616346638e-14` |
| `0.4` | `0.4` | `0` | `0.456021977856` | `0.961523947641` | `0.274721127897` | `0.533570722891` | `1.7763568394e-15` |

**Table 26 (Package 539 — Full-Sphere Traveling, Sub-Threshold Trial, and Dual-Momentum Certificates (`sphere`, `N = 1024`)).**

Full-sphere traveling waves (`case = 0, 2, 4, 5`: exact `work = p`, `D = 1`), sub-threshold trial (`case = 1`: `p = 0.398`, `work = 0.400858890343 < sqrt(1.398^2 + 0.4^2) - 1 = 0.454099033766`), and dual-elimination test (`case = 3`: `work = 0.242539253685`, `D = 1.036`).

| `case` | `q` | `qt` | `p` | `work` | `D` | `err` |
|---:|---:|---:|---:|---:|---:|---:|
| `0` | `0.4` | `4.94433875584e-17` | `0.4` | `0.4` | `1` | `6.05071548421e-15` |
| `1` | `0.4` | `5.98750506023e-17` | `0.398` | `0.400858890343` | `0.89218328841` | `4.4408920985e-16` |
| `2` | `0.4` | `9.67669790605e-18` | `0.45` | `0.45` | `1` | `6.66133814775e-16` |
| `3` | `0.172277749443` | `1.87851270928e-17` | `0.175197009807` | `0.242539253685` | `1.036` | `4.4408920985e-16` |
| `4` | `0.97` | `4.80790376013e-18` | `0.97` | `0.97` | `1` | `1.99840144433e-14` |
| `5` | `1.97` | `9.81587832142e-18` | `3.94` | `3.94` | `1` | `2.3758772727e-14` |

**Table 27 (Package 539 — Dual Momentum-Elimination Identity at Fixed Map (`sphere[3]`, `N = 1024`)).**

Exact coincidence of primal `work = 0.242539253685` and dual `dual = 0.242539253685` with strict interior margin `1 - max rho = 0.924210526316 > 0`.

| `margin` | `work` | `dual` |
|---:|---:|---:|
| `0.924210526316` | `0.242539253685` | `0.242539253685` |

**Table 28 (Package 539 — One-Sided Cusp Upper Profiles at `N = 8192` (`tests[1].pulse`)).**

Converging smooth cusp profiles for `n = 1, 2` across `h = 0.05, 0.025, 0.0125, 0.00625`: local azimuthal reversal (`minimum < 0`), universal excess shares converging to `a -> 1/3` (`0.333996894236`, `0.333994166963`) and `b -> 2/3` (`0.666000391346`, `0.665994953077`), and `ratio` converging to `(48/pi^2)^{1/3} = 1.69426171527` (`1.69767672157`, `1.69769102693`).

| `n` | `h` | $`\epsilon`$ | $`\sigma`$ | `turns` | `minimum` | `transverse` | `a` | `b` | `ratio` | `err` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `1` | `0.05` | `4.79981736903e-05` | `0.062663080146` | `1` | `-0.968169011382` | `0.000158654510039` | `0.338646919837` | `0.661124640297` | `1.72426296721` | `2.37172775329e-12` |
| `1` | `0.025` | `6.31502498161e-06` | `0.0315792331799` | `1` | `-0.984084505691` | `1.98788728968e-05` | `0.3359907278` | `0.663960267825` | `1.70847996038` | `2.34206715242e-12` |
| `1` | `0.0125` | `8.09145669134e-07` | `0.0158523478651` | `1` | `-0.992042252845` | `2.48631415145e-06` | `0.334661137573` | `0.665327552073` | `1.70118426065` | `2.35399650553e-12` |
| `1` | `0.00625` | `1.0237982373e-07` | `0.00794193727739` | `1` | `-0.996021126423` | `3.10834479125e-07` | `0.333996894236` | `0.666000391346` | `1.69767672157` | `2.07582601827e-12` |
| `2` | `0.05` | `0.00038398362123` | `0.250848180164` | `2` | `-1.93633802276` | `0.00062906849431` | `0.338382507939` | `0.66060844124` | `1.72561295419` | `3.93464913851e-12` |
| `2` | `0.025` | `5.0520191897e-05` | `0.126336236642` | `2` | `-1.96816901138` | `7.93362240793e-05` | `0.335939389093` | `0.663858816033` | `1.70874114227` | `4.53526939226e-12` |
| `2` | `0.0125` | `6.47316606495e-06` | `0.063411565792` | `2` | `-1.98408450569` | `9.93957549173e-06` | `0.334649662311` | `0.665304738525` | `1.70124253254` | `4.20339944849e-12` |
| `2` | `0.00625` | `8.19037949018e-07` | `0.0317680085133` | `2` | `-1.99204225285` | `1.24315923825e-06` | `0.333994166963` | `0.665994953077` | `1.69769102693` | `4.15978619734e-12` |

**Table 29 (Package 539 — Cusp Leading-Order Scaling and Cancellation-Free Ratio Cross-Check (`precision.json`, `N = 8192`)).**

Leading scaling coefficients `cubic = eps / h^3` (approaching $`4n^3/(3\pi)`$: `0.424413...` and `3.395305...`) and `linear = sigma / h` (approaching $`4n^2/\pi`$: `1.273239...` and `5.092958...`), comparing direct `ratio` vs. cancellation-free `alternate` (`compare_err` $`\le 1.042 \times 10^{-6}`$, `pulse_grid_err` $`\le 9.402 \times 10^{-7}`$, `alt_grid_err` $`\le 2.023 \times 10^{-13}`$, `refined_grid_err` $`\le 4.505 \times 10^{-7}`$, `stable_grid_err` $`\le 2.665 \times 10^{-15}`$).

| `n` | `h` | `cubic` | `linear` | `ratio` | `alternate` |
|---:|---:|---:|---:|---:|---:|
| `1` | `0.05` | `0.383985389522` | `1.25326160292` | `1.72426296721` | `1.72426296904` |
| `1` | `0.025` | `0.404161598823` | `1.2631693272` | `1.70847996038` | `1.70847997254` |
| `1` | `0.0125` | `0.414282582597` | `1.26818782921` | `1.70118426065` | `1.70118417422` |
| `1` | `0.00625` | `0.419347757997` | `1.27070996438` | `1.69767672157` | `1.69767731226` |
| `2` | `0.05` | `3.07186896984` | `5.01696360327` | `1.72561295419` | `1.72561295464` |
| `2` | `0.025` | `3.23329228141` | `5.05344946568` | `1.70874114227` | `1.70874114533` |
| `2` | `0.0125` | `3.31426102525` | `5.07292526336` | `1.70124253254` | `1.70124251094` |
| `2` | `0.00625` | `3.35477943918` | `5.08288136212` | `1.69769102693` | `1.69769117494` |

**Table 30 (Package 539 — Preserved Coarse Spectral Failures (`N = 4096`) vs. Refined Resolution Diagnosis (`resolution.json`)).**

Direct comparison at narrowest `h = 0.00625` across `N = 4096, 8192, 16384`: exact preserved coarse spectral failures `6.02909106592e-08` (`n = 1`) and `1.20581821318e-07` (`n = 2`, `coarse_spectral_fail` $`\le 1.206 \times 10^{-7}`$) vs. clean refined convergence (`fine_spectral_err` $`\le 8.499 \times 10^{-12}`$, `diag_rest_err` $`\le 4.641 \times 10^{-13}`$).

| `N` | `n` | `h` | `spectral` | `rest` | `ratio` | `alternate` |
|---:|---:|---:|---:|---:|---:|---:|
| `4096` | `1` | `0.00625` | `6.02909106592e-08` | `6.32827124036e-14` | `1.6976776617` | `1.69767731226` |
| `4096` | `2` | `0.00625` | `1.20581821318e-07` | `1.26565424807e-13` | `1.69769126227` | `1.69769117494` |
| `8192` | `1` | `0.00625` | `2.07582601827e-12` | `1.06803454969e-13` | `1.69767672157` | `1.69767731226` |
| `8192` | `2` | `0.00625` | `4.15978619734e-12` | `2.14050999148e-13` | `1.69769102693` | `1.69769117494` |
| `16384` | `1` | `0.00625` | `4.24859861416e-12` | `1.88293824976e-13` | `1.69767627114` | `1.69767731226` |
| `16384` | `2` | `0.00625` | `6.99347428922e-12` | `3.74367203904e-13` | `1.69769091616` | `1.69769117494` |

**Table 31 (Package 539 — Three-Grid Resolution Gate Summary (`N = 4096, 8192, 16384`)).**

Summary of `failed` counts against the `1e-8` spectral derivative gate (`2` at `N = 4096`, `0` at `N = 8192`, `0` at `N = 16384`).

| `N` | `spectral` | `rest` | `failed` |
|---:|---:|---:|---:|
| `4096` | `1.20581821318e-07` | `1.84297022088e-13` | `2` |
| `8192` | `4.53526939226e-12` | `3.03312930328e-13` | `0` |
| `16384` | `8.49815240898e-12` | `4.64073224293e-13` | `0` |

---

<a id="p540"></a>
## 8. Package 540: Stationary Null-Threshold Rotating Exteriors, Nonlinear Angular Bifurcation, and Global Core Obstructions

### 8.1 Tier I — Coupled Nonlinear Angular PDE, Integral Convergence Criteria, Global Stress Obstruction, and Sub-Null Limit (`LAW.md`, `ANGULAR.md`, `TAIL.md`, `CORE.md`, `LIMIT.md`, `UNIT.md`)

For exact stationary rotating solutions $`N(t, x) = R_3(at)N(0, x)`$ ($`U_0 = a e_3 \times N`$, $`R = \sqrt{D} \ge b = \sqrt{1 - a^2} > 0`$, $`0<a<1,\ 0 \le k \le a`$, $`d = \sqrt{b^2 + k^2}`$) converging uniformly at infinity to the helical background $`\theta_0 = at - kz`$ ($`N_3 = u`$, $`N_1 + i N_2 = \sqrt{1 - u^2}\,e^{i(\theta_0 + v)}`$, $`p = -k e_z + \nabla v`$, $`l = \nabla u`$), the stationary exterior PDE is the Euler–Lagrange system of $`\int R\,dx`$: $`\mathrm{div}\,R_l = R_u`$, $`\mathrm{div}\,R_p = 0`$, with exact temporal oriented area $`F_{ti} = a\partial_i u`$. Here $`u,v\to0`$ on the exterior lift, $`A=1-u^2`$ and $`R^2=1+A(|p|^2-a^2)+|l|^2/A+|l\times p|^2-a^2|l|^2`$. Deviations subtract $`(h_0,S_0,\mathbf q_0)=((1+k^2)/d,(ak/d)e_z,(a/d)e_3)`$, with the unit included in $`h`$.

**Theorem 8.1 (Null-Threshold Nonlinear Angular System, Sign-Changing Bifurcation with Nonzero Flux, and Integral Convergence Classification; `LAW.md`, `ANGULAR.md`, `TAIL.md`).**
1. *Nonlinear angular criterion at $`k = a`$:* Under the budget $`W = \int(h - 1 - S_z) < \infty`$ and the following far-field expansion for some $`\delta>0`$ (each of up to three spatial derivatives gains one inverse power) $`(u, v) = s^{-1}(U, V)(\nu) + O_3(s^{-1-\delta})`$ ($`y = (x_1, x_2, z/b)`$, $`s = \lvert y\rvert`$, $`\nu = y/s`$, $`t_* = \nu_3`$, $`c = a/b`$, $`X = \nabla_{S^2} t_*\cdot\nabla_{S^2}`$), the leading sphere pair obeys the coupled nonlinear angular PDE
```math
\Delta_{S^2} V = -c(X - 2t_*)U^2, \qquad \Delta_{S^2} U = 2c U(X - t_*)V,
```
and EVERY smooth solution $`(U, V)`$ on $`S^2`$ is realized by a genuine smooth nonlinear full-root exterior solution (constructed via weighted cylindrical contraction on $`\tau = \log s`$). Any nontrivial $`U`$ MUST change sign (since constant-sign $`U`$ yields $`0 \le \int\lvert\nabla\log\lvert U\rvert\rvert^2 = -c^2\int(1 - t_*^2)U^2 < 0`$). Nevertheless, axisymmetric bifurcation where the simple second axisymmetric eigenvalue of $`\Delta_{S^2}+\lambda t_*`$ crosses zero at $`\lambda=\lambda_*>0`$ constructs smooth sign-changing exteriors with **nonzero** asymptotic area flux $`\Phi_\infty = -ab\int_{S^2} U(\nu)(1 - a^2 t_*^2)^{-1}\,d\Omega_\nu \neq 0`$ for every $`a \in (0, 1)`$ outside a discrete set of zeros.
2. *Spherical vs. absolute integral convergence:* At $`k = a`$ with finite $`W`$ and the expansion in part 1, limits over expanding Euclidean balls of the integrals of all components of $`(\delta h,\delta S,\delta\mathbf q)`$ exist if and only if $`u \in L^2`$ (forcing $`U = 0`$, $`V = C`$, $`\Phi_\infty = 0`$; every $`C \in \mathbb{R}`$ is realized by an exact rotated equatorial minimal graph). Absolute $`L^1`$ convergence of all components holds if and only if $`u \in L^1`$ and both phase monopole $`m_0 = -4\pi b C`$ and dipole $`d_1 = \int P - \int x f_0`$ vanish (realized by exterior nonlinear quadrupoles $`O_3(s^{-3})`$). For the moments use $`M=\mathrm{diag}(1,1,b^2)`$, $`\delta J=R_p+a e_z`$, $`P=M\nabla v-\delta J`$ and $`f_0=\mathrm{div}\,\delta J`$. Extend the exterior phase and current deviation by smooth cutoffs inside, retaining the true current for a global solution.

**Theorem 8.2 (Global Core Stress Obstructions and Sub-Null Exponential Decay; `CORE.md`, `LIMIT.md`, `UNIT.md`).**
1. *Pointwise nonnegative stress combination and global core obstructions:* For every smooth stationary jet ($`0<a<1,\ 0 \le k \le a`$, $`\gamma = d^2/b^2`$),
```math
\mathcal{P} = -\frac{1}{2}\delta(T_{11} + T_{22}) - \gamma\delta T_{zz} \ge 0,
```
with equality only on the equatorial background jet up to a constant phase. Use the expansion in Theorem 8.1 at $`k=a`$ and $`u,v=O_3(r^{-1})`$ at $`k<a`$. Consequently, for ANY smooth global stationary rotating solution on all of $`\mathbb{R}^3`$ (arbitrary core amplitude):
   - Under absolute convergence, ONLY the background exists ($`\mathcal{P} \equiv 0`$).
   - Under spherical convergence, $`m_0 = 0`$ (eliminating all $`1/r`$ field terms!) and $`\int_{\mathbb{R}^3}\mathcal{P}\,dx = -(kd/b^2)(d_1)_z`$, excluding all nontrivial cores at $`k = 0`$ and forcing strictly negative longitudinal dipole $`(d_1)_z < 0`$ for nontrivial solutions at $`k > 0`$ (existence of a large core with $`(d_1)_z < 0`$ is NOT claimed). Globally, $`d_1=\int(M_k\nabla v-d\,\delta J)`$ with $`M_k=\mathrm{diag}(1,1,b^2/d^2)`$ and $`\delta J=J+(k/d)e_z`$, using the true axial current $`J`$ (equal to $`R_p`$ on the tail) and a cutoff phase.
   - At $`k=a`$ under finite $`W`$ and the expansion of Theorem 8.1, zero core axial flux forces $`b\int_{S^2}(-V + c t_* U^2)\,d\Omega = 0`$, excluding the $`\lambda_*`$ bifurcation branch from smooth core continuation; moreover, a virial/scaling system excludes all sufficiently small global cores ($`\sup(\lvert u\rvert + \lvert\nabla u\rvert + \lvert\nabla v\rvert)`$ small relative to $`a`$).
2. *Sub-null exponential decay ($`0 \le k < a`$) and pre-run flux normalization:* For every fixed $`k < a`$ with $`u,v=O_3(r^{-1})`$, $`u`$ obeys an elliptic equation with positive mass $`\mu^2 = a^2 - k^2`$, forcing exponential decay of $`u`$ and finite $`W_k = \int[\delta h - (k/a)\delta S_z - ((a^2 - k^2)/a)\delta q_3]`$ with $`\Phi_\infty = 0`$, while the limit $`k \uparrow a`$ is nonuniform ($`1/\mu \to \infty`$). Pre-run note `UNIT.md` distinguished the normalized flux $`d\,\Phi_J \to -4\pi b C_*`$ from the raw flux $`\Phi_J=\int_{\partial B_r}\delta J\cdot n\,dS \to -4\pi b C_*/d`$ on rotated minimal graphs for $`k < a`$.

### 8.2 Tier II — Verified Stationary Jet, Far-Field, Rotated-Graph, and Bifurcation Certificates (Tables 32–36)

Primary JSON certificate (`packet_540/raw/data.json`, `10` mutations rejected) passes all preregistered tolerances with zero failures: `jet_err` $`\le 1.777 \times 10^{-14}`$, `far_160_err` $`\le 3.984 \times 10^{-5}`$ (`rate = 3.99982151546`), `sphere_err` $`\le 7.550 \times 10^{-15}`$, across `n = 32, 64` `graph_flux_err` $`\le 2.034 \times 10^{-12}`$, and at `n >= 20` (`n = 20, 28`) `spectral_err` $`\le 6.730 \times 10^{-15}`$. Pre-run normalization correction (`UNIT.md`) is recorded directly in Table 35 via `flow`, `normalized`, and `initial`.

**Table 32 (Package 540 — Stationary 64-Jet Root-Action Identities and Positive Stress Combination (`jets`)).**

Exact positivity of $`\mathcal{P} \ge 0`$ and `D >= b^2 = 0.64` across `64` jets per $`k \in \{0, 0.4, 0.6\}`$ (`a = 0.6, b = 0.8`, `jet_err` $`\le 1.777 \times 10^{-14}`$).

| `k` | `minD` | `min_pressure` | `err` |
|---:|---:|---:|---:|
| `0` | `0.64` | `-1.11022302463e-16` | `1.7763568394e-14` |
| `0.4` | `0.8` | `0` | `4.88498130835e-15` |
| `0.6` | `1` | `-4.57966997658e-16` | `1.50990331349e-14` |

**Table 33 (Package 540 — Far-Field Nonlinear Angular System Convergence Across `s = 20, 40, 80, 160` (`far`)).**

Quadratic $`O(s^{-2})`$ convergence (`rate = 3.99982151546`, `far_160_err` $`\le 3.984 \times 10^{-5}`$) of the exact $`s^3`$ rescaled full-root operators to the coupled nonlinear angular PDE targets `U0 = 0.04224`, `V0 = 0.04188`.

| `s` | `u` | `U0` | `v` | `V0` | `err` |
|---:|---:|---:|---:|---:|---:|
| `20` | `0.0419453952686` | `0.04224` | `0.0393328674458` | `0.04188` | `0.00254713255418` |
| `40` | `0.0421670580351` | `0.04224` | `0.0412427592114` | `0.04188` | `0.000637240788643` |
| `80` | `0.0422218089133` | `0.04224` | `0.0417206613295` | `0.04188` | `0.000159338670469` |
| `160` | `0.042235455004` | `0.04224` | `0.0418401635548` | `0.04188` | `3.98364451647e-05` |

**Table 34 (Package 540 — Physical vs. Scaled Angular Flux Integral (`flux`)).**

Gauss–Legendre verification (`n = 64, 128`) of the physical-sphere vs. $`y`$ sphere Jacobian identity yielding exact `-2.09048264669 = -4 pi (0.8)(0.3) atanh(0.6)` (`sphere_err` $`\le 7.550 \times 10^{-15}`$).

| `n` | `physical` | `scaled` |
|---:|---:|---:|
| `64` | `-2.09048264669` | `-2.09048264669` |
| `128` | `-2.09048264669` | `-2.09048264669` |

**Table 35 (Package 540 — Rotated Minimal Graph Flux: Corrected `flow`, Normalized `d delta J`, and Pre-Correction Discrepancy (`graphs`, `n = 64`)).**

Rotated minimal graph at $`C_* = 0.75`$ across $`k = 0, 0.4, 0.6`$ and $`s = 20, 40, 80, 160`$: `normalized = -7.53982236862 = -4 pi b C_*` vs. unscaled `flow = -4 pi b C_* / d` (`-9.42477796077`, `-8.42977767725`, `-7.53982236862`), preserving pre-`UNIT.md` discrepancies `initial` (`-1.88495559215`, `-0.889955308634`; across `n = 32, 64`: `graph_flux_err` $`\le 2.034 \times 10^{-12}`$, with displayed `n = 64` `err <= 7.79820652497e-13`).

| `k` | `s` | `flow` | `normalized` | `initial` | `err` | `height` |
|---:|---:|---:|---:|---:|---:|---:|
| `0` | `20` | `-9.42477796077` | `-7.53982236862` | `-1.88495559215` | `0` | `2.63672261247e-07` |
| `0` | `40` | `-9.42477796077` | `-7.53982236862` | `-1.88495559215` | `0` | `1.64794937696e-08` |
| `0` | `80` | `-9.42477796077` | `-7.53982236862` | `-1.88495559215` | `0` | `1.02996833284e-09` |
| `0` | `160` | `-9.42477796077` | `-7.53982236862` | `-1.88495559215` | `0` | `6.43729514138e-11` |
| `0.4` | `20` | `-8.42977767725` | `-7.53982236862` | `-0.889955308633` | `3.5527136788e-15` | `2.63672261247e-07` |
| `0.4` | `40` | `-8.42977767725` | `-7.53982236862` | `-0.889955308633` | `2.30926389122e-14` | `1.64794937696e-08` |
| `0.4` | `80` | `-8.42977767725` | `-7.53982236862` | `-0.889955308634` | `1.4921397451e-13` | `1.02996833284e-09` |
| `0.4` | `160` | `-8.42977767725` | `-7.53982236862` | `-0.889955308634` | `7.79820652497e-13` | `6.43729514138e-11` |
| `0.6` | `20` | `-7.53982236862` | `-7.53982236862` | `-2.57571741713e-14` | `2.57571741713e-14` | `2.63672261247e-07` |
| `0.6` | `40` | `-7.53982236862` | `-7.53982236862` | `-1.33226762955e-14` | `1.33226762955e-14` | `1.64794937696e-08` |
| `0.6` | `80` | `-7.53982236862` | `-7.53982236862` | `4.50306458788e-13` | `4.50306458788e-13` | `1.02996833284e-09` |
| `0.6` | `160` | `-7.53982236862` | `-7.53982236862` | `1.32338584535e-13` | `1.32338584535e-13` | `6.43729514138e-11` |

**Table 36 (Package 540 — Linearized Axisymmetric Bifurcation Eigenvalue and Nonzero-Flux Mode (`spectral`)).**

Legendre-Galerkin convergence (`n = 12, 20, 28`) of the second eigenvalue `lam = 14.5280034094`, nonzero mean `zero = 0.557004346146`, positivity `slope = 0.436162359362`, and nonzero flux integral `flux = 0.768541644679` at $`a = 0.6`$ (contrasting coarse `n = 12` `error = 1.25326088096e-08` against `n >= 20` (`n = 20, 28`) `spectral_err` $`\le 6.730 \times 10^{-15}`$).

| `n` | $`\lambda`$ | `zero` | `slope` | `flux` | `error` |
|---:|---:|---:|---:|---:|---:|
| `12` | `14.5280034094` | `0.557004346146` | `0.436162359362` | `0.768541644679` | `1.25326088096e-08` |
| `20` | `14.5280034094` | `0.557004346146` | `0.436162359362` | `0.768541644679` | `6.72923747347e-15` |
| `28` | `14.5280034094` | `0.557004346146` | `0.436162359362` | `0.768541644679` | `3.30578854018e-15` |

---

<a id="p541"></a>
## 9. Package 541: Time-Averaged Null-Background Far Fields, Stream Control, Periodic Rapid Decay, and Dispersive Separation

### 9.1 Tier I — Divergence-Free Stream Lemma, Ring Classification, Periodic Rapid Decay, and Dispersive Isometry (`MEAN.md`, `STREAM.md`, `FAR.md`, `RETURN.md`, `EXAMPLES.md`)

Consider fully time-dependent smooth free solutions of $`\mathcal{L}_0`$ on the null background $`\theta_0 = a(t - z)`$ ($`0 < a < 1, b^2 = 1 - a^2`$, $`d = a(dt - dz)`$), with uniform small tail lift $`(u, v) \to 0`$, first jets sufficiently small on the tail relative to $`a`$, uniformly bounded first derivatives and locally uniformly bounded higher derivatives, $`R = \sqrt{D}`$ bounded away from `0`, and $`\int\langle w\rangle < \infty`$ ($`w = h - 1 - S_z \ge 0`$), where $`\langle\cdot\rangle`$ denotes either period average (for $`N(t + T) = R_3(aT)N(t)`$) or long-time limit average. All local averages and required derivatives use the same intervals of diverging length or one common convergent subsequence. A true period requires $`aT=2\pi n`$, whereas a return up to the specified rotation implies periodic lifted tails without imposing this integer condition. In the exterior chart set $`A=1-u^2`$, $`p=d+\mathrm dv`$, $`l=\mathrm du`$, $`F=p\wedge l`$, $`J_i=R_{p_i}`$, where $`R^2=1+Ap^2+l^2/A+p^2l^2-(p\cdot l)^2`$ uses the background spacetime contraction.

**Theorem 9.1 (Divergence-Free Stream-Control Lemma and Stretched-Ring Far-Field Classification; `MEAN.md`, `STREAM.md`, `FAR.md`).**
1. *Exact averaged identities and stream control:* Time-averaging yields $`\mathrm{div}\,K = 0`$ for $`K = \langle S + a J\rangle`$ (zero on the background) and exact oriented-area identity
```math
\langle F_{ti}\rangle = \partial_i(aU + B), \qquad U = \langle u\rangle, \quad B = \langle u v_t\rangle,
```
so at the kinematic level $`U = 0`$ alone does NOT annihilate $`\langle F_{ti}\rangle`$. Writing $`e = A v_z^2 + u_z^2/A`$, $`E = \langle e\rangle`$, $`W_* = \langle w + u^4\rangle`$, and $`H_*(r) = \int_{r_0 < \lvert x\rvert < r} E`$, the exact cancellation $`K = E e_z + B_*`$ ($`\lvert B_*\rvert \le C(W_* + \sqrt{E W_*})`$) implies: whenever $`\int W_* < \infty`$, $`H_*(\infty) < \infty`$ is **equivalent** to $`H_*(r) = o(r)`$ (implied by the tail envelope without derivative gain $`\lvert u\rvert + \lvert u_z\rvert + \lvert v_z\rvert \le C/r`$, or by uniform integrability of $`r^2 E(rx)`$ on rings). Under absolute budgets $`\int\langle\lvert\delta\mathbf{q}\rvert + \lvert\delta S\rvert + \lvert\delta h\rvert\rangle < \infty`$, the tail envelope is removed unconditionally.
2. *Stretched-ring classification and global speed-bounded rigidity:* Assume spherical limits over Euclidean balls of the integrated means of $`\delta q_3,\delta S_z`$ together with $`\int W_*<\infty`$ and $`H_*(r)=o(r)`$, or the absolute budgets of part 1. Set $`V=\langle v\rangle`$, $`M=\mathrm{diag}(1,1,b^2)`$, $`\mathcal L=\mathrm{div}(M\nabla)`$, $`P=M\nabla V-\langle\delta J\rangle`$ and $`f_0=\mathrm{div}\langle\delta J\rangle`$ after smooth interior extension, keeping the true current for a global solution. With $`\Gamma = -(4\pi b\sqrt{\lvert x_\perp\rvert^2 + z^2/b^2})^{-1}`$, $`\mathcal{L} V = f_0 + \mathrm{div}\,P`$, $`m = \int f_0`$, $`c = \int P - \int x f_0`$, and distributional ring notation $`o_*(r^{-j})`$ ($`r^j f(rx) \to 0`$ against smooth compactly supported ring tests):
   - *Oriented area:* Under spherical limits of $`\langle\delta q_3\rangle, \langle\delta S_z\rangle`$ (plus stream control), $`\langle F_{ti}\rangle = o_*(r^{-5/2})`$ and $`\langle F_{ij}\rangle = o_*(r^{-5/2})`$ with zero limit, if it exists, for the flux $`\int_{\partial B_r}\langle F_{ti}\rangle n_i`$ on spheres; under absolute budgets, both upgrade to $`o_*(r^{-4})`$. If $`\int\lvert x f\rvert < \infty`$ ($`f = \langle R_u\rangle`$), then $`U = c_u\cdot\nabla\Gamma + o_*(r^{-2})`$. Here $`Q_i=(M\nabla U)_i-\langle R_{l_i}\rangle`$ on the tail. Extend $`U,Q`$ by cutoff, set $`f=\mathcal L U-\mathrm{div}\,Q`$ inside and take $`c_u=\int Q-\int x f`$.
   - *Metric perturbation:* Jointly across all components,
```math
\langle\delta g\rangle = \mathcal{S}\bigl(d,\, m\nabla\Gamma + (\nabla\nabla\Gamma)c\bigr) + o_*(r^{-3}), \qquad \mathcal{S}(p, q) = p\otimes q + q\otimes p.
```
   For any full-space solution in these classes, $`m = 0`$ (removing the order $`r^{-2}`$ coefficient of the averaged metric in this distributional expansion); under absolute budgets, $`m = c = 0`$ even on exteriors.
   - *Global core stress identity:* Globally, $`\int\langle\mathcal{P}\rangle = -a c_z/b^2`$ where $`\mathcal{P} = -\frac{1}{2}\delta(T_{11} + T_{22}) - \delta T_{zz}/b^2 \ge 0`$ pointwise whenever $`\lvert N_t\rvert \le a`$. Hence under absolute budgets ($`c_z = 0`$) and $`\lvert N_t\rvert \le a`$, exact recurrence (periodic up to $`R_3(aT)`$) forces ONLY the background everywhere; any nontrivial recurrent core under absolute budgets MUST attain $`\sup\lvert N_t\rvert > a`$.

**Theorem 9.2 (Super-Polynomial Decay of Periodic Oscillations, Nonlinear Exterior Dipoles/Octupoles, and Dispersive Separation of Limits; `RETURN.md`, `EXAMPLES.md`).**
1. *Periodic super-polynomial oscillation decay and pointwise dipoles:* For exact rotating-periodic solutions in either class of Theorem 9.1(2) whose spatial derivatives of $`(u, v, u_t, v_t)`$ of every order $`j`$ obey $`O(r^{-1-j})`$ uniformly, bootstrap differentiation of the graphical PDE $`g^{\mu\nu}(\partial_{\mu\nu} y^j + \Gamma^j_{kl}\partial_\mu y^k \partial_\nu y^l) = 0`$ forces the entire oscillatory part $`(u - U, v - V)`$ to decay faster than EVERY negative power of $`r`$, upgrading $`(V, U)`$ at $`m = 0`$ to pointwise dipoles $`V = c\cdot\nabla\Gamma + o_1(r^{-2})`$, $`U = c_u\cdot\nabla\Gamma + o_1(r^{-2})`$. Conversely, any exterior dipole pair $`(c, c_u)`$ (and $`O_3(r^{-4})`$ absolute-class degree-three octupoles with nonzero area) is realized nonlinearly on exteriors.
2. *Exact dispersive minimal-graph isometry separating spatial and temporal limits:* Setting $`U' = s - y_z, V' = s + y_z`$ and $`t - z = U'`$, $`t + z = V' + 2a w_0 + a^2 U'`$, $`x_\perp = y_\perp`$, $`\theta = w_0 + a U'`$ maps global smooth solutions with nontrivial sufficiently small smooth compactly supported Cauchy data $`w_0(s, y)`$ of the scalar minimal-graph PDE $`\Box w_0 = (1 + \partial w_0\cdot\partial w_0)^{-1}\partial^\mu w_0 \partial^\nu w_0 \partial_{\mu\nu} w_0`$ (proved global with $`O((1 + \lvert s\rvert)^{-1})`$ decay via 12th-order vector-field energy estimates) isometrically to exact global full-space solutions of $`\mathcal{L}_0`$ with compact perturbation on every fixed $`t`$ slice, conserved $`W > 0`$, and identically vanishing local time averages ($`\int\langle w\rangle = 0`$).

### 9.2 Tier II — Verified Time-Dependent Jet, Oriented-Area Average, Ring-Dipole, and Isometry Certificates (Tables 37–40)

Primary JSON certificate (`packet_541/raw/data.json`, `10` mutations rejected) passes all preregistered tolerances on the first run with zero anomalies: `jet_err` $`\le 5.552 \times 10^{-16}`$, `time_err` $`\le 2.299 \times 10^{-17}`$, `pair_grid_err` $`\le 5.806 \times 10^{-16}`$, and `graph_err` $`\le 8.882 \times 10^{-16}`$.

**Table 37 (Package 541 — Scaled 64-Jet Exact Identities and Quadratic Linearization Remainder (`jets`)).**

Exact null (`i < 32`: $`w = 0`$) and general (`i >= 32`) jet identities (`jet_err` $`\le 5.552 \times 10^{-16}`$) across `scale = 1, 0.5, 0.25, 0.125`, confirming quadratic linearization decay `order_ratio = 4.06857850986` (`0.00131617065307 / 0.000323496437362`).

| `scale` | `minD` | `linear` | `err` |
|---:|---:|---:|---:|
| `1` | `0.785967847095` | `0.0234745775947` | `4.4408920985e-16` |
| `0.5` | `0.890084209398` | `0.00545160838927` | `3.33066907388e-16` |
| `0.25` | `0.944302202397` | `0.00131617065307` | `5.55111512313e-16` |
| `0.125` | `0.971964201484` | `0.000323496437362` | `4.4408920985e-16` |

**Table 38 (Package 541 — Full-Period vs. Finite-Interval Oriented-Area Time Averages (`time`)).**

Kinematic verification with $`U = \langle u\rangle = 0`$ yet nonzero $`\nabla B`$: full-period average (`full = 1`) yields `(0.0075, 0.0025, 0.005)` with `end = 0`, whereas finite-interval average (`full = 0`) carries exact endpoint contribution `end = 0.039646395739` (`time_err` $`\le 2.299 \times 10^{-17}`$).

| `n` | `full` | `x` | `y` | `z` | `end` | `err` |
|---:|---:|---:|---:|---:|---:|---:|
| `16` | `1` | `0.0075` | `0.0025` | `0.005` | `0` | `3.46944695195e-18` |
| `32` | `1` | `0.0075` | `0.0025` | `0.005` | `0` | `6.07153216592e-18` |
| `16` | `0` | `0.021612462962` | `0.0283599181261` | `-0.0492318602605` | `0.039646395739` | `1.30104260698e-18` |
| `32` | `0` | `0.021612462962` | `0.0283599181261` | `-0.0492318602605` | `0.039646395739` | `2.29850860567e-17` |

**Table 39 (Package 541 — Stretched-Ring Dipole Approximation Convergence Across `r = 16, 32, 64, 128` (`pair`)).**

Gauss–Legendre stretched-ring RMS error (`n = 32, 64`, `pair_grid_err` $`\le 5.806 \times 10^{-16}`$) confirming $`O(r^{-2})`$ dipole convergence (`radial_ratio = 3.9997361989`, `rms = 1.21196715093e-05` at `r = 128`).

| `n` | `r` | `rms` |
|---:|---:|---:|
| `32` | `16` | `0.000774588683612` |
| `32` | `32` | `0.000193850847737` |
| `32` | `64` | `4.84754888553e-05` |
| `32` | `128` | `1.21196715097e-05` |
| `64` | `16` | `0.000774588683612` |
| `64` | `32` | `0.000193850847737` |
| `64` | `64` | `4.84754888547e-05` |
| `64` | `128` | `1.21196715093e-05` |

**Table 40 (Package 541 — Null-Background Metric Isometry Verification Summary (`graphs`, `64` samples)).**

Exact metric-pullback and determinant verification across `64` Jacobian samples (`min_abs_det = 0.891036752277`, `graph_err` $`\le 8.882 \times 10^{-16}`$) alongside quadratic jet (`order_ratio = 4.06857850986`) and dipole (`radial_ratio = 3.9997361989`) scaling ratios.

| `count` | `min_abs_det` | `max_err` | `order_ratio` | `radial_ratio` |
|---:|---:|---:|---:|---:|
| `64` | `0.891036752277` | `8.881784197e-16` | `4.06857850986` | `3.9997361989` |

---

## 10. Cross-Package Synthesis, Transparent Anomaly Record, and Scope Boundaries

Across Packages `534–541`, eight consecutive sealed investigations map exact nonlinear conservation, reconstruction, selection, and far-field boundaries strictly inside unmodified $`\mathcal{L}_0 = 1 - \sqrt{D}`$:

- **Package `534` (Mutual Exchange Costs & Lateral Reserves):** Zero pointwise end energy flux on a planar strip forces mechanical return period $`2(L + W)`$, sharp open-line costs $`(2n + 1)W`$ and $`(4n + 1)W`$ (the latter for separately vanishing exterior momenta at launch), and lateral 3D work/negative-stress reserves for unbounded cycles, while identical mechanical triples $`(e, p, h)`$ admit internal arrow drift (`margin = 0.0894903694487`, coarse `m = 16` `gap_coarse_16_err` $`\le 5.321 \times 10^{-6}`$ vs. fine `gap_fine_err` $`\le 3.245 \times 10^{-7}`$). Post-numerics analytical bounds (`OUTSIDE.md`) and 3D finite-time realization (`SPACE.md`) involve no 3D numerical PDE integration.
- **Package `535` (Planar Contact Reconstruction & 3D Compatibility):** Holonomy-corrected cross-derivatives $`K = e^{i\Psi} C_*`$ have rank at most `1` and, together with the modulus and mechanical tests on a full rectangle, characterize global planar reconstruction (with bi-Lipschitz partial-window inversion $`\mathrm{Lip}\,r \le 11/28`$), whereas full round-trip integrals erase orientation identically (`back_total_err` $`\le 1.735 \times 10^{-19}`$) and the four-sign table $`((1,1),(1,-1))`$ passes every 3-of-4 subset while failing globally (`margin = 1.45365853659`). In 3D, full $`T`$ and the prescribed initial patch data reduces compatibility to a single rank-1 positive-semidefinite Hermitian matrix $`R`$; `LIFT.md` is a post-numerics analytical 3D lift.
- **Package `536` (Multi-Direction Slow Selection):** On $`\mathbb{T}^3`$, signed odd-shell slow equations derived from $`\mathcal{L}_0`$ produce opposite initial slow weight slopes (`±13032`) at identical exact invariants (`48` modes, `m = 5`), while small zero-momentum rotating branches near unit frequency with vanishing quadratic detuning classify completely via mandatory cubic feedback $`W_3`$ into $`k = 1, 2, 3`$ (`sixth = 1/32, 1/64, 1/144`; $`k = 2`$ exponentially unstable; $`k = 3`$ uniquely stress-isotropic). Omitting $`W_3`$ flips all signs negative; `MEASURE.md` is post-numerics; full-spectrum stability of $`k = 1, 3`$ remains open.
- **Package `537` (Confluent Coalescence & Preserved First-Run Repair):** Merging two breather pairs at fixed $`M = 8/k_0`$ separates return ($`MH > 256`$, arbitrary-fraction transfer on the odd sequence after choosing the window with finite single-visit integral $`I_d`$), logarithmic non-return ($`MH = 256`$), and linear splitting ($`MH < 256`$), while opposite-rapidity perturbations split linearly even at identical $`(M, H)`$. Preserved rejected first run `packet_537/raw/first.json` (`8e2dc964869f8da5f67c7255b1c2fe325e8366522e3a366f19076c4bd6dee887`) failed due to an omitted $`i^2 = -1`$ sign (`first_edge_fail` $`\le 7.321 \times 10^{-1}`$, exact `0.732055290496`, `first_limit_fail` $`\le 4.775 \times 10^{-1}`$) and right-center offset (`first_dist_fail` $`\le 3.929 \times 10^{0}`$, exact `3.92879185038`), both corrected before replay with unchanged tolerances (`grid_err` $`\le 1.006 \times 10^{-6}`$).
- **Package `538` (Canonical Pairing Rigidity & Seam Refinement):** Non-cone skew Hessian coupling $`\lvert b_i\rvert = \lvert F_{0i}\rvert/(\sqrt{D}(-g^{00}))`$ enforces global scalar rigidity of derivative-free local canonical pairings whenever $`F_{0i} \neq 0`$ at one point (independent weights survive on vacuum and homogeneous rotor examples with $`F_{0i} \equiv 0`$), without fixing any nonzero action-phase scale $`\lambda`$. Torus-cycle half-period action obeys $`dS_{1/2}/db < 0`$ (coarse `n = 64` at `m = 0.9` gives `deriv_coarse_64_err` $`\le 5.827 \times 10^{-4}`$ vs. fine `n >= 128` `deriv_err` $`\le 1.379 \times 10^{-8}`$), and $`\ell^{-1}`$ scaled seam energy prevents $`1/n`$ false convergence under refinement.
- **Package `539` (Spin-Transport Cusp & Preserved Resolution/Zero-Winding Records):** On a primitive reciprocal axis the full-sphere traveling threshold $`I = p \iff b \ge A(r)`$ exhibits exact linear segment $`A(r) = r`$ on $`(0, 1)`$ and sharp one-sided cube-root cusp $`A(n + \epsilon) = n^2 + n(48/\pi^2)^{1/3}\epsilon^{1/3} + o(\epsilon^{1/3})`$ with universal `(1/3, 2/3)` excess partition, paired with dual momentum elimination and threshold orbital stability. All three primary self-correction/resolution records are retained verbatim: two coarse `N = 4096` spectral derivative failures at `h = 0.00625` (`6.02909106592e-08`, `1.20581821318e-07`, `coarse_spectral_fail` $`\le 1.206 \times 10^{-7}`$, resolved at `N = 8192, 16384` to `fine_spectral_err` $`\le 8.499 \times 10^{-12}`$), cancellation-free cusp cross-check (`pulse_grid_err` $`\le 9.402 \times 10^{-7}`$ vs. `alt_grid_err` $`\le 2.023 \times 10^{-13}`$), and zero-winding minimum correction at `Q = P = 0.4` (`n = 0` `work = 0.456021977856` vs. intermediate `n = 1` `0.523154621173`).
- **Package `540` (Stationary Null Exteriors & Global Stress Obstruction):** At $`0<k=a<1`$ with the differentiable expansion of Theorem 8.1, finite $`W`$ admits sign-changing nonlinear exteriors with nonzero area flux $`\Phi_\infty \neq 0`$ (axisymmetric bifurcation from `lam = 14.5280034094`), whereas global smooth core continuation via nonnegative $`\mathcal{P} \ge 0`$ excludes all nontrivial absolute cores, eliminates all $`1/r`$ terms and enforces $`(d_1)_z < 0`$ for nontrivial solutions under spherical convergence, excludes the $`\lambda_*`$ branch, and excludes small global cores. Pre-run note `UNIT.md` corrected rotated minimal graph flux normalization (`flow = -4 pi b C_*/d` vs. `normalized = -4 pi b C_*`, across `n = 32, 64` `graph_flux_err` $`\le 2.034 \times 10^{-12}`$); existence of a large global core with $`(d_1)_z < 0`$ is NOT claimed.
- **Package `541` (Time-Averaged Null Far Fields & Dispersive Separation):** Divergence-free stream vector $`K = \langle S + aJ\rangle`$ under $`\int W_*<\infty`$ upgrades sublinear longitudinal growth to gradient integrability. With the spherical limits of Theorem 9.1 this gives $`\langle F\rangle = o_*(r^{-5/2})`$ (zero spherical flux limit if it exists; $`o_*(r^{-4})`$ under absolute budgets) and removes the order $`r^{-2}`$ coefficient of the mean metric on rings for global solutions ($`m = 0`$), while $`\int\langle\mathcal{P}\rangle = -a c_z/b^2`$ rules out nontrivial recurrent absolute cores with $`\lvert N_t\rvert \le a`$. Exact minimal-graph isometry (`graph_err` $`\le 8.882 \times 10^{-16}`$) separates spatial and temporal limits ($`\int\langle w\rangle = 0`$ at conserved $`W > 0`$).

---

## 11. Tier III — Unified Open Problems Ledger (Packages 534–541)

All `33` unresolved pure-PDE questions recorded verbatim across `packet_534/OPEN.md` through `packet_541/OPEN.md` are preserved without omission or premature closure.

**Table 41 (Unified `33`-Item `OPEN` Ledger Across Packages `534–541`).**

| Open ID | Pkg | Unresolved Pure-PDE Problem | Archive Source | Status |
|---|---:|---|---|---|
| `OPEN-534.1` | 534 | Determine whether a single smooth finite-work 3D solution can sustain negative lateral longitudinal stress in the side volume over many cycles and restore it after each exchange; pointwise negativity on a spatial jet does not prove persistence. | `packet_534/OPEN.md` | OPEN |
| `OPEN-534.2` | 534 | Quantify how the persistence time of approximate planar reflection degrades under small sign-changing boundary work fluxes and transverse momentum losses when pointwise zero end flux fails. | `packet_534/OPEN.md` | OPEN |
| `OPEN-534.3` | 534 | Classify which general two-component internal sphere profiles in the conformal strip wave equation return up to a global rotation after multiple mechanical cycles beyond the perturbative mismatch proof. | `packet_534/OPEN.md` | OPEN |
| `OPEN-534.4` | 534 | Establish whether the lateral-reserve coefficient in the 3D duration bound is sharp for genuinely 3D free evolutions; pointwise saturation of negative stress does not prove global exterior compatibility. | `packet_534/OPEN.md` | OPEN |
| `OPEN-535.1` | 535 | Determine on which subclass of planar histories the full stress tensor alone (without signed oriented area) fixes all global signs up to overall reflection across zeros of the area density. | `packet_535/OPEN.md` | OPEN |
| `OPEN-535.2` | 535 | Determine the sharp upper bound on first-segment window size beyond the small-window contraction regime before distinct mutual angles produce identical complex window averages on monotonic arcs. | `packet_535/OPEN.md` | OPEN |
| `OPEN-535.3` | 535 | Characterize general missing-contact observation patterns that still permit unique global reconstruction under nonzero encounter memory beyond first-row-and-column schedules and round-trip trees. | `packet_535/OPEN.md` | OPEN |
| `OPEN-535.4` | 535 | Determine whether initial per-patch internal geometry can be dropped in the 3D compatibility test while retaining a finite check, and bound matrix ambiguity under noisy stress averages over fixed-size regions. | `packet_535/OPEN.md` | OPEN |
| `OPEN-535.5` | 535 | Given the known linear 3D wave operator from stress history, characterize which wave-overlap patterns guarantee uniqueness of the rank-one compatibility matrix when some patch pairs never touch directly. | `packet_535/OPEN.md` | OPEN |
| `OPEN-536.1` | 536 | Derive the nonlinear slow modulation PDE governing arbitrary shapes near the cancelled manifold on the quartic timescale while controlling departures from cancellation, higher temporal harmonics, and neutral directions. | `packet_536/OPEN.md` | OPEN |
| `OPEN-536.2` | 536 | Determine whether either the two-axis or isotropic three-axis rotating branch is spectrally and nonlinearly stable against all small perturbations on the cubic torus, and how stability changes on larger cells or open space. | `packet_536/OPEN.md` | OPEN |
| `OPEN-536.3` | 536 | Classify resonant closures coupling both frequency signs across multiple odd shells while preserving control of the spatial zero mode beyond single-shell shift symmetry. | `packet_536/OPEN.md` | OPEN |
| `OPEN-536.4` | 536 | Classify exact rotating continuations with nonzero leading frequency shift, nonzero mean momentum, or multiple interacting resonant groups, and determine which shape selection survives period deformations. | `packet_536/OPEN.md` | OPEN |
| `OPEN-536.5` | 536 | Determine how to measure the mechanical response of the isotropic three-axis branch under slow cell-geometry deformation once exact rigid rotation is broken. | `packet_536/OPEN.md` | OPEN |
| `OPEN-537.1` | 537 | Identify the minimal set of conserved observables that separates opposite-speed splitting from bound return at fixed relative work, fixed angle energy, and zero angle momentum beyond two-pair families. | `packet_537/OPEN.md` | OPEN |
| `OPEN-537.2` | 537 | Determine whether the finite single-visit integral law survives small distributed radiative perturbations over timescales of order the inverse parameter splitting. | `packet_537/OPEN.md` | OPEN |
| `OPEN-537.3` | 537 | Determine what portion of double-breather return survives finite transverse width and full 3D transverse freedom over silence without imposing planar translation invariance. | `packet_537/OPEN.md` | OPEN |
| `OPEN-538.1` | 538 | Classify conserved local antisymmetric pairings when spatial derivatives of variations are permitted modulo divergences of skew tensors while preserving corner boundary data on partitioned domains. | `packet_538/OPEN.md` | OPEN |
| `OPEN-538.2` | 538 | Establish a joint quantitative recovery bound for the canonical pairing weight from limited noisy observations combining local small-area sensitivity loss and long-chain refinement loss. | `packet_538/OPEN.md` | OPEN |
| `OPEN-538.3` | 538 | Analyze all remaining non-family perturbation directions around the exact periodic torus cycle beyond the two-dimensional time-shift and amplitude-shear sector. | `packet_538/OPEN.md` | OPEN |
| `OPEN-538.4` | 538 | Classify all smooth histories with identically vanishing temporal oriented area according to holonomy of the induced connection and commutation with the symmetric potential in the rigidity equations. | `packet_538/OPEN.md` | OPEN |
| `OPEN-539.1` | 539 | Determine the full set of globally minimal closed sphere loops for non-integer spin ratios above unity, including where optimal winding switches and whether minimizers can cross the poles. | `packet_539/OPEN.md` | OPEN |
| `OPEN-539.2` | 539 | In strict-gap regimes above the universal envelope, determine whether the dual-eliminated functional attains a smooth minimizer over sphere maps or whether 3D redistribution beats 1D profiles or concentrates. | `packet_539/OPEN.md` | OPEN |
| `OPEN-539.3` | 539 | Strengthen threshold orbital closeness in integral norms to explicit distance and phase bounds under small perturbations, contrasting exact threshold compactness with above-threshold bump concentration. | `packet_539/OPEN.md` | OPEN |
| `OPEN-539.4` | 539 | Classify the exact shape and number of azimuthal-reversal intervals for true cusp minimizers just above each positive integer winding beyond total reversal measure and asymptotic shares. | `packet_539/OPEN.md` | OPEN |
| `OPEN-540.1` | 540 | Determine whether a large-amplitude smooth global stationary rotating core exists with strictly negative longitudinal dipole under spherical integral convergence and zero phase monopole. | `packet_540/OPEN.md` | OPEN |
| `OPEN-540.2` | 540 | Determine whether the coupled null-threshold angular PDE admits other sign-changing branches having simultaneously nonzero asymptotic area flux and zero net core axial flux integral. | `packet_540/OPEN.md` | OPEN |
| `OPEN-540.3` | 540 | Characterize far-field asymptotics forced solely by finite null work excess without prescribing a fixed inverse-radius angular profile, including slowly varying radial amplitudes. | `packet_540/OPEN.md` | OPEN |
| `OPEN-540.4` | 540 | Match sub-null exponentially decaying height exteriors to the nonlinear null-threshold angular zone across growing spatial scales as the background wavenumber approaches the rotation frequency. | `packet_540/OPEN.md` | OPEN |
| `OPEN-541.1` | 541 | Establish sublinear growth of integrated longitudinal gradient squares solely from signed spherical limits and finite mean null work without excluding narrowing axial cones or adding quartic height budgets. | `packet_541/OPEN.md` | OPEN |
| `OPEN-541.2` | 541 | Determine whether the height-equation mean source necessarily possesses a finite first absolute moment under general time averages at zero monopole without assuming exact periodicity and symbol tails. | `packet_541/OPEN.md` | OPEN |
| `OPEN-541.3` | 541 | Construct or exclude nontrivial global recurrent solutions under absolute budgets exceeding the background speed bound or under spherical limits carrying a compatible longitudinal dipole. | `packet_541/OPEN.md` | OPEN |
| `OPEN-541.4` | 541 | Determine whether super-polynomial radial decay of periodic oscillations forces exact vanishing of all oscillations, and whether genuinely time-dependent exteriors exist with two independent nonzero dipoles. | `packet_541/OPEN.md` | OPEN |

---
