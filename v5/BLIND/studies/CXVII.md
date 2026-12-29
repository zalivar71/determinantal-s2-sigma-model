# Study CXVII

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. Local notation, section and equation numbers belong to this study. Verify the action and the exterior in each argument. The common starting point is [A–C](../base/CORE.md). References to original tables and computations describe the source edition. A missing line is marked below.

## 1. Model Setup, Provenance, and Epistemological Framework

### 1.1 Unmodified Pure-Root Action, Standalone Amplitude Reduction, and Problem Architecture

Throughout Sections 2–4 and 7–9 (Packages `526–528` and `531–533`), we study smooth classical maps $`N : \mathcal{M} \to S^2 \subset \mathbb{R}^3`$ ($`\lvert N\rvert = 1`$) on flat Minkowski spacetime $`(\mathbb{R}^{1,3}, \eta)`$, $`\eta = \mathrm{diag}(-1, 1, 1, 1)`$, governed strictly by the unmodified, potential-free determinantal root action at $`\alpha = 0`$:

```math
\mathcal{L}_0(N, \partial N) = 1 - \sqrt{D}, \qquad D = -\det(g_{\mu\nu}) > 0, \qquad g_{\mu\nu} = \eta_{\mu\nu} + \partial_\mu N \cdot \partial_\nu N.
```

With $`G_i = \partial_i N`$, $`V = \partial_t N`$, $`d = \sqrt{D} > 0`$, $`C = I + G G^\top`$ on $`T_N S^2`$, $`M = I + G G^\top - V V^\top`$, and $`\Lambda = d M^{-1}`$, the exact Legendre transform yields canonical momentum $`\Pi = \Lambda V`$, Hamiltonian density $`H = 1 + e = \sqrt{\det C + \Pi^\top C \Pi} = (1 + \lvert G\rvert^2 + \lvert\wedge^2 G\rvert^2)/d`$, energy-work flux $`S = -G^\top\Pi`$ ($`\lvert S\rvert \le e`$), spatial stress tensor $`T_{ij} = G_i\cdot\Lambda G_j + (1 - d)\delta_{ij}`$, conserved principal matrix $`A^{\mu\nu} = d g^{\mu\nu} = \eta^{\mu\nu} - T^{\mu\nu}`$ ($`\partial_\mu A^{\mu\nu} = 0`$), and internal axial current $`(q, j)`$ with $`q = (e_3 \times N)\cdot\Pi`$ (or $`(N\times\Pi)\cdot N_\infty`$), $`j_i = -(N\times\Lambda G_i)\cdot N_\infty`$, obeying $`\partial_t e + \mathrm{div}\,S = 0`$ and $`\partial_t q + \mathrm{div}\,j = 0`$. In Sections 5–6 (Packages `529–530`), we analyze a **standalone closed finite-direction complex amplitude system** on $`V \subset S^2`$ with quartic resonant coupling $`\Phi`$ and parameter $`K > 0`$; as explicitly recorded in those packages, no transfer of the discrete amplitude theorems back to the full $`S^2`$ PDE is assumed or asserted.

Packages `526–533` resolve four tightly linked mathematical frontiers:

1. **Axial-moment separation and joint-mean / far-field obstructions on silence and equatorial rotor backgrounds (§§2–4, Packages `526–528`):** Separating pointwise-neutral radial launches into admissible well-separated finite schedules of opposite axial moments and works (§2), establishing exact joint-mean covariance/cone inequalities contrasted with split-signature Cauchy boxes and rotor temporal-area scaling laws (§3), and proving the two-slice $`C/r + L^2`$ rotor phase theorem contrasted against opposite-flux exact exteriors, surface-dependent exhaustions, and oscillating area flux with zero smooth-exhaustion limit (§4).
2. **All-wavevector spectral classification and nonlinear homoclinic instability in closed finite-direction amplitude systems (§§5–6, Packages `529–530`):** Classifying all wavevector $`k`$ spectral stability for isotropic vertex-disjoint active exchange groups to the unique zero-frequency octahedral equilateral-triangle family at $`K = 1`$ (§5), then proving that every exchanging homogeneous cycle in the same octahedral system has exact Floquet maximum $`\exp(4B\tau) > 1`$ and admits an exact spatially periodic nonlinear excursion returning asymptotically to the same orbit with fractional period delay $`\arccos(2B/I)/\pi`$ (§6).
3. **Long-time moving-shell exclusion across all subluminal speeds (§7, Package `531`):** Under the uniform regularity and determinant bounds of Theorem 7.1, proving that no nonzero moving time-average of relative work $`w = H - aq - b`$ can be enclosed by an empty spherical shell at any speed $`\lvert u\rvert < 1`$ (combining boosted Carleman weights below $`b`$, forward Gronwall cones above $`b`$, and a shift-invariant measure + transverse Poincaré absorption of a possible quartic critical-speed flux deficit at $`\lvert u\rvert = b`$), contrasted with an exact transversely unlocalized traveling planar layer.
4. **Future-cone hyperboloid scales, Hopf-linked concentration, timelike continuation, and fixed-radius switching (§§8–9, Packages `532–533`):** For smooth global future solutions of positive finite laboratory energy, proving the universal log-time preimage-length gap $`\limsup S_*^{-1}\int_0^{S_*}(\mathcal{L}/\mathcal{E})\,ds \le 1 - \delta_* \approx 0.941339261178`$, common almost-everywhere ray trace, and conditional hyperbolic Biot–Savart concentration under compact initial support and $`\mathscr{H} \neq 0`$ (§8), followed by strictly subluminal majority-plus-area tube tracking, variational Hopf-price sufficiency, spanning components, hyperboloid transfer, and a smooth free fixed-radius switching counterexample approaching work fraction `1/2` from below (§9).

**Symbol-disambiguation notice:** Local symbols reused across sections ($`a, b, c, d, e, f, g, h, i, j, k, l, m, n, p, q, r, s, t, u, v, w, x, y, z, A, B, C, D, E, F, G, H, I, J, K, L, M, N, P, Q, R, S, T, U, V, W, X, Y, Z, \alpha, \beta, \gamma, \delta, \epsilon, \varepsilon, \eta, \theta, \kappa, \lambda, \mu, \nu, \rho, \sigma, \tau, \phi, \chi, \psi, \omega`$) follow each section's explicit local definitions (e.g., $`D`$ denotes $`-\det g`$ throughout except where $`D_{st} = \delta e(t) - \delta e(s)`$ in §4, $`D_k`$ denotes the advection diagonal in §§5–6, $`D_1 = E - B`$ in §8, and $`D_0, D_H`$ denote tracking tube radii in §9; $`E, B`$ denote oriented area components $`F_{0i}, (F_{23}, F_{31}, F_{12})`$ in §3 while $`e`$ is work density, whereas $`E, \mathcal{E}`$ denote laboratory energy density/total energy in §§2, 4, 8, 9 and $`B = \lvert\wedge^2 G\rvert`$ in §§8–9 or pair-sum modulus in §6; $`h`$ denotes null-wave amplitude in §3, surface profile in §4, off-diagonal coupling in §5, homoclinic coefficient in §6, and Hopf invariant or center shift in §9).

### 1.2 Sealed Provenance, Curated Archive, and Honest Pure-Stdlib Verification Scope

Source citations refer to the full sealed packages. For strict single-provenance lightweight Markdown-only archival and zero-leak hygiene, `PAPER_CXVII_PRIMARY_INPUTS.zip` omits `40` workflow-linked metadata notes (`FREEZE.md`, `PLAN.md`, `README.md`, `REPRO.md`, `TABLES.md`), `8` `INPUTS.sha256`, `8` `source table`, `33` primary `science/*` scripts (`4` each in `526–531, 533`, plus `5` in `532`), and `15` derivation `.md` files carrying internal relative repository cross-links (`526/COST.md, SYNTHESIS.md`; `527/GROWTH.md, JOINT.md, SPLIT.md`; `528/AREA.md, LAW.md`; `530/RETURN.md`; `531/MEAN.md, SLOW.md`; `532/MEASURE.md`; `533/PRICE.md, SLICE.md, SWITCH.md, TRACK.md`). All `153` primary `SHA256SUMS` digests remain verbatim inside the bundled `packet_526..533/SHA256SUMS` seals and the exact disjoint partition (`49 + 104 = 153`) in `manifest.json`, and all pure-PDE setups, theorems, proof sketches, preserved failure/self-correction records, and all `30` open problems are reproduced cleanly in Sections 2–11.

This monograph is the series' twenty-first **eight-package** consolidation, uniting eight consecutive `original local review` sealed primary packages continuing directly from Paper CXVI (`Package 525`, `9dd98b4a7d60ee33e95b15e1590999af4e4f7a6f`):

- **Package 526** (`packet_526/`, `original local review`, sealed commit `cbb56e2d1c760e920aeb3c577a1bcbe5c147aca5`, preregistration `7e478527fa2d2398130356e4d5735e149fd943cd`, stages `f181f527e48e79482bad6f90c56c72c99369d842`, `db62337d8f589411b55d9e8febcd7ded84794de4`, scientific parent `9dd98b4a7d60ee33e95b15e1590999af4e4f7a6f`),
- **Package 527** (`packet_527/`, `original local review`, sealed commit `bbc79c59c78fdd18b926c2c73aa2102d1fc606a1`, preregistration `57ca03a6d9cb59eff4baf6b596de1321d03ef28a`, stages `80858e962227e60343f3936f7a81f4c7c48d07e8`, `4c359b9cc0f73ad2018e15d8b415b634f3be4b22`, scientific parent `cbb56e2d1c760e920aeb3c577a1bcbe5c147aca5`),
- **Package 528** (`packet_528/`, `original local review`, sealed commit `17c19ab7992abc4512078fce5d6ab21e3df294fc`, preregistration `10c2764d2d46a780dae6d1eeda7be43d4b125abf`, stage `38f8fb41bfdc0d17cb87193883f1e91a28ca3c45`, scientific parent `bbc79c59c78fdd18b926c2c73aa2102d1fc606a1`),
- **Package 529** (`packet_529/`, `original local review`, sealed commit `62072202b4ab3c0f045fec7e56b3c2865d548f9d`, preregistration `d7ef930306c330f0b5fdc598d55c6e5f743fbc4a`, stage `626f490d8ca659dcc6257546b3f987a16e9f93c3`, scientific parent `17c19ab7992abc4512078fce5d6ab21e3df294fc`),
- **Package 530** (`packet_530/`, `original local review`, sealed commit `f0db706fd33f24daee15e8f503d161b7966891b4`, preregistration `5bcb98ec340c41a0a3b3b1c3b989d9ff02780ceb`, stage `e8429980eef98e423e033bdab02020753c0abe75`, scientific parent `62072202b4ab3c0f045fec7e56b3c2865d548f9d`),
- **Package 531** (`packet_531/`, `original local review`, sealed commit `b318a874fd1eccc623b6641159941b9bc7201de7`, preregistration `02201820f6348bfa241c5e4fad1bc5f6a5f06228`, stage `0cb864c1b0cef82c373fe390f1eb893a21b58dd7`, scientific parent `f0db706fd33f24daee15e8f503d161b7966891b4`),
- **Package 532** (`packet_532/`, `original local review`, sealed commit `2f90ea00199d9b43272002db576e1e8c482e65c3`, preregistration `f2d12b839674db9466dbdcae8cc81ade76f0efc4`, stages `9a89afa5912c20f2a68fddb20292e591c800026d`, `938def5db190ba0c1699facc2a6c535916cd7ea9`, scientific parent `b318a874fd1eccc623b6641159941b9bc7201de7`),
- **Package 533** (`packet_533/`, `original local review`, sealed commit `f3d7b8563654e8ee186838bb3a5162ba29eee690`, preregistration `a257d8a121713084166e27a24d98e2db38740b44`, stage `9bd2db6df257dbf73b1ca54fec6b9d3f6ebca072`, scientific parent `2f90ea00199d9b43272002db576e1e8c482e65c3`).

The accompanying archive `PAPER_CXVII_PRIMARY_INPUTS.zip` is a deterministic **curated primary-evidence subset** bundling **49 of 153** source `SHA256SUMS` entries (`39` clean verbatim pure-PDE `.md` files — including all `8` `OPEN.md`, all `8` `REJECTED.md`, `532/CORRECTION.md`, and `22` clean derivation `.md` files — plus all `10` clean verbatim primary JSON certificates `packet_526..533/raw/data.json`, `packet_527/raw/first.json`, and `packet_532/raw/first.json`), together with all `8` verbatim `SHA256SUMS` manifests and root `manifest.json` (`58` ZIP members total, fixed UTC timestamp `2026-12-22 00:00:00`, `extra_len=0`, zero macOS resource forks, zero staging placeholders).

**Honest scope of independent recomputation vs. primary-archive audit (`verify_paper_cxvii.py`):**

- **Recomputed independently from scratch in pure Python stdlib:**
  - *Package 526:* Complete Simpson recomputation of the `n = 64, pad = 0` two-shell pair (`B, K, Q, Qthin, qmin, E, C, budget, rev, same, surface, volume, meanPhi, errorThin`), plus `n = 256, pad = 0` recomputation of `B, K, meanPhi, Qthin, errorThin` and the complete sharp-boundary control `edge` across all four grid rows (`n = 64, 128, 256` and `pad = 1`), alongside full convergence and balance audits across all four rows of `packet_526/raw/data.json`.
  - *Package 527:* Complete pure-stdlib recomputation of all `256` trigonometric jets at both $`a = -0.6`$ and $`a = +0.6`$ (`4x4` Gauss–Jordan inversion, all `7` local identities, `gaps`, `cost`, `null`, `temporal`, `spatial`, and Hermitian covariance min-eigenvalue via pure-stdlib Jacobi eigensolver, plus exact reproduction of the rejected `first_fail_err = 6.211143749715612` from reversed $`T^{00}, T^{0i}`$ signs and bit-for-bit check of `first.json` vs. `data.json`), pure-stdlib recomputation of `split` at `(n = 128, k = 8)` (both analytic axis and full Cartesian quadrature plus `gap` and `3x3` Schur eigenvalues), and pure-stdlib recomputation of `rotor` (`R = 64`, both sharp and smooth, at `(n = 128, k = 8)` plus exact smooth `limit` at `(512, 16)`).
  - *Package 528:* Complete pure-stdlib Simpson recomputation of the entire finest-grid (`n = 1024, pad = 0`) dataset — all `4` opposite-flux `pair` radii, all `12` deformed-surface `shape` combinations, and all `4` temporal-area `oscillation` controls (including both direct and integration-by-parts smooth averages) — alongside full multi-grid refinement and window-extension audits across all `4` grid records.
  - *Package 529:* Complete pure-stdlib complex-matrix recomputation of octahedral closure (`outside = 0`), all `5` rotation points (`mu, d, B, stationary, moment, tensor, diagonal, frequency, adjoint, difference, matrix, square`, plus `27`-point Hermiticity at `t, K = 1`), exact closed-form two-speed block predictions `(h, p, d, gamma, delta)` for all `3` unstable cases, and full pure-stdlib `512`-step classical RK4 integration of the homogeneous nonlinear system for both `sign = -1, +1` matching `period, rate, change, error, drift, impulse, weights, amplitude`.
  - *Package 530:* Complete pure-stdlib recomputation of `tau, cap, shift, delay, checks, rate`, exact asymptotic `tails` (`before, after` at `R = 4, 8, 12` for both `B = 1, 2`), single-vector `128`-step RK4 Floquet integration on basis vector `e_0` (`zero` nilpotency) and exact eigenmode (`centre` residual) at `B = 1`, and pure-stdlib `N = 12, steps = 256` DFT+RK4 nonlinear evolution for `B = 1, 2` matching `peak` and `error` — alongside exhaustive spectrum/SVD/convergence audits across all `8` modes and `8` nonlinear runs in `packet_530/raw/data.json`.
  - *Package 531:* Complete pure-stdlib recomputation of literally 100% of `packet_531/raw/data.json`: all `256` jets at `a = 0, 0.6, -0.6` (`identity, quadratic`, `64`-point `null` line, and `3`-step quartic deficit `ratio` vs. `target`), all `9` moving-layer grids (`N = 128, 256, 512`, `R = 1, 2, 4`), and all `8` 4D Gauss–Hermite weighted commutator integrals (`N = 4, 6`, `nu = 1, 0.36`, `lam = 1, 3`) using pure-stdlib Gauss–Hermite quadrature nodes and weights.
  - *Package 532:* Complete pure-stdlib recomputation of all `512` jets and all `4` boost rapidities (`chi = 0, 0.5, 2, 4`) for BOTH `data.json` and preserved rejected `first.json` (reproducing `first_sign = -3.126605955596509` and corrected `transform, second, joint, derivative`), exact threshold root `delta_*` and `bound`, all `8` infinite-column `column` rows, both `99`-point `kernel` rows, both `hopf` rows, and pure-stdlib Gauss–Legendre recomputation of `small` at `n = 48` (all `4` values of `eps` for the 3-panel split in `data.json`, plus `eps = 1/8, n = 48` unsplit in `first.json`) alongside full convergence verification of `first_grid_fail > 1e-6` vs. `split_grid_err < 1e-6`.
  - *Package 533:* Complete pure-stdlib recomputation of literally 100% of `packet_533/raw/data.json`: all `9` `shell` rows (`eps = 1/8, 1/32, 1/128`, `N = 32, 64, 128`, including `mass, whole, third, fraction, jets, rates, hessian`), all `128` `core` two-tangent jets (`4x4` metric inversion, `minD, energy, moment, peak, point, total`), and both discrete reachability `paths`.
- **Audited directly against archived primary JSONs:** Fine-grid (`n = 128, 256`) two-layer outer/inner quadrature runs in Package `526`; fine-grid `(256, 12), (512, 16)` 3D split/rotor quadratures in Package `527`; full `12x12` LAPACK eigenvalue spectra at $`L = 2^{12}, 2^{16}, 2^{20}`$ in Package `529`; fine-step (`256, 512`) `12x12` Floquet spectra/SVDs and `N = 24, 48` (`512, 1024`-step) nonlinear FFT evolutions in Package `530`; fine-order (`n = 96, 192`) 2D hyperboloid-copy quadratures in Package `532`.

> [Line omitted in this extract.]

---

<a id="p526"></a>
## 2. Package 526: Separated Axial-Moment Recovery from Pointwise Neutral Data

### 2.1 Tier I — Non-Spherical Bound, Neutral Radial Synthesis, Brouwer Recovery, and Late Fixed-Profile Sign (`COST.md`, `SYNTHESIS.md`, `PAIR.md`, `RETURN.md`, `LATE.md`)

Fix a static center ($`r = \lvert x\rvert`$) and an oriented orthonormal frame $`(e_1, e_2, N_\infty)`$ in target space, setting $`p = N_1 + i N_2`$ and $`\pi_c = \Pi_1 + i \Pi_2`$ so that the axial internal-moment density $`q = \Im(\bar{p}\pi_c) = (N \times \Pi)\cdot N_\infty`$ is independent of frame rotation and reverses sign under orientation reversal. Full solid angles ($`4\pi`$) are retained without division. Rotational invariance of $`\mathcal{L}_0`$ together with symmetry of $`\Lambda(GG^\top - VV^\top)`$ yields exact local conservation laws

```math
j_i = -(N \times \Lambda G_i)\cdot N_\infty, \qquad \partial_t q + \partial_i j_i = 0, \qquad \partial_t e + \partial_i S_i = 0.
```

For compact initial deviation from $`N_\infty`$ with $`q(0) = 0`$ everywhere, finite propagation speed implies $`\sum_j Q_j(t) = -Q_{\mathrm{rem}}(t)`$ for any disjoint family of spatial regions.

**Theorem 2.1 (Non-Spherical Axial-Moment Cost Bound, Neutral Synthesis, and Exact Finite-Schedule Recovery; `COST.md`, `SYNTHESIS.md`, `RETURN.md`).**
1. *General non-spherical budget inequality:* For any smooth solution and any disjoint subregions contained in $`B_R`$, defining the boundary deviation term $`C_p = (2R)^{-1}\int_{r=R}\lvert p\rvert^2\,dA`$,
```math
\frac{\pi}{2R}\sum_j \lvert Q_j\rvert \le E_R + \frac{1}{2}\int_{B_R} e^2\,dx + C_p.
```
*Proof sketch:* From $`2e + e^2 \ge \lvert\Pi\rvert^2 + \lvert\nabla N\rvert^2 \ge \lvert\pi_c\rvert^2 + \lvert\nabla p\rvert^2`$ and radial Wirtinger expansion of $`\int_0^R \lvert w' - k\cot(kr) w\rvert^2\,dr \ge 0`$ for $`w = rp`$ and $`k = \pi/(2R)`$ (where $`\cot(kR) = 0`$ and $`w(0) = 0`$), we get $`k^2\int_0^R \lvert w\rvert^2\,dr \le \int_0^R r^2\lvert\partial_r p\rvert^2\,dr + R\lvert p(R)\rvert^2`$. Integrating over directions and applying $`2k\lvert q\rvert \le k^2\lvert p\rvert^2 + \lvert\pi_c\rvert^2`$ yields the bound. (On a quiet boundary $`p(R) = 0`$, $`k = \pi/R`$ applies; here $`\pi`$ is the quarter- or half-sinusoid length, not an internal turn count. Without $`e^2`$ control, $`\lvert p\rvert \le 1`$ and Cauchy–Schwarz still give $`\sum_j \lvert Q_j\rvert \le \sqrt{E_R(E_R + 2\lvert B_R\rvert)}`$. Without $`C_p`$, no universal finite constant $`c`$ obeys $`\lvert Q_R\rvert \le c R E_R`$ even on the late radial family below.)
2. *Pointwise neutral radial synthesis with identical initial mechanics:* Fix $`0 < a < b < R`$ and finitely many disjoint radial shells inside $`(a, b)`$. In normal coordinates $`u = \log_{N_\infty} N \in \mathbb{C}`$, set
```math
u(0, r) = \varepsilon d_\ell\,\frac{f_{\varepsilon,\ell}(r)}{r}, \qquad u_t(0, r) = -\varepsilon d_\ell\,\frac{f_{\varepsilon,\ell}'(r)}{r}, \qquad \lvert d_\ell\rvert = 1,
```
where $`f_{\varepsilon,\ell} = f_\ell + \beta_\ell h_{0,\ell}`$ with $`\int f_\ell = 0`$ and $`\int h_{0,\ell} \neq 0`$. Because each shell moves along a single meridian, $`q(0) \equiv 0`$ and $`j(0) \equiv 0`$ hold pointwise; choosing $`\beta_\ell = O(\varepsilon^2)`$ by the implicit-function theorem independently of $`d_\ell`$ also annihilates the full 3D vector moment $`\int N \times \Pi\,dx = 0`$ per shell. Independent rotations of $`d_\ell`$ preserve the entire initial mechanical stress-energy tensor pointwise. For any compact interval $`H \subset (b, \infty)`$ and $`t > 3R + b`$ with $`[t - R, t + R] \subset H`$, the outgoing linear waves remain disjoint forever while their local cubic self-interactions generate the cubic late field expansion on this fixed interval (sixth order in the quadratic densities)
```math
u(t, r) = \varepsilon^3 z(t, r) + O(\varepsilon^5), \qquad z(t, r) = \frac{1}{2}\int_{-1}^1 Z(t + \nu r)\,d\nu, \qquad Z(\tau) = \sum_\ell d_\ell K_{f_\ell}(\tau),
```
```math
K_f(\tau) = -16\int \frac{f(s) f'(s)^2}{(\tau + s)^4}\,ds + \frac{128}{3}\int \frac{f(s)^3}{(\tau + s)^6}\,ds.
```
Choose a smooth nonnegative, nonzero bump $`\chi`$ supported in $`[-1,1]`$. Using scaled asymmetric zero-mean bumps $`\Phi(x) = \chi(x + 2) - \frac{1}{2}\chi((x - 2)/2)`$ ($`B = \int\Phi(\Phi')^2 = \frac{15}{16}\int\chi(\chi')^2 > 0`$) and paired unit directions $`e^{i\theta}(x \pm i\sqrt{1 - x^2})`$, finite-dimensional affine families of target functions over compact parameter sets $`Z`$ are approximated uniformly in $`C^m(H; \mathbb{C})`$ by varying only the angles $`d_\ell`$ continuously on one common set of radial profiles.
3. *Exact finite-schedule recovery (Brouwer theorem) and sharpness:* Partition $`B_R`$ into finitely many concentric parts of positive volumes $`V_j`$, pick finitely many times $`t_l > 3R + b`$ separated by strictly more than $`2R`$, and assign targets $`e_{lj} > 0, q_{lj} \in \mathbb{R}, A_l > 0`$ inside the strict sufficient region $`\lvert q_{lj}\rvert < A_l\sqrt{2 e_{lj} V_j}`$. Then for every sufficiently small $`\varepsilon > 0`$ there exist smooth pointwise-neutral starts ($`q = j = 0`$, zero per-shell vector moment) whose full-equation integrals satisfy **exactly**
```math
E_j(t_l) = \varepsilon^6 e_{lj}, \qquad Q_j(t_l) = \varepsilon^6 q_{lj}, \qquad \lvert u(t_l, R)\rvert = \varepsilon^3 A_l.
```
For two layers with $`q_1 = -q_2 \neq 0`$ across three slices $`(e_j, q_j, A) \to (\gamma^2 e_j, \gamma^2 q_j, \gamma A) \to (e_j, q_j, A)`$ ($`0 < \gamma < 1`$), works, opposite axial moments, and boundary remainder $`C = 2\pi R\lvert u(R)\rvert^2`$ dip and recover simultaneously while enforcing net inward boundary work $`\Delta(E_R + C) = \int(i_R - o_R)\,dt + O_T(\varepsilon^{12}) = (1 - \gamma^2)\varepsilon^6(\sum_j e_j + 2\pi R A^2) > 0`$ and nonzero integrated axial transfer across the inner cut. Choosing the smooth control slice $`r z = \sin(kr), z_t = i k z`$ ($`k = \pi/(2R)`$) and extending via $`Z(t_l \pm r) = \partial_r(rz)(t_l, r) \pm r z_t(t_l, r)`$ saturates the $`\pi/(2R)`$ bound asymptotically to ratio `1`. (Scope: the sufficient region is not claimed maximal, Brouwer's theorem proves existence without a constructive angle-tuning algorithm, and preparation cost grows nonuniformly with schedule length.) At finite amplitude the radial trace term is $`C_p=2\pi R\sin^2\lvert u(R)\rvert`$, so $`C`$ and $`C_p`$ agree to leading order.

**Theorem 2.2 (Minimal Two-Shell Pair and Late Common Sign for a Fixed Preparation; `PAIR.md`, `LATE.md`).**
1. *Two-shell pair without multi-parameter tuning:* Two narrow shells at $`s_1 < s_2`$ with directions $`1, i`$ produce normalized zero-width scalar responses $`z_j(t, r) = (x_j^2 + r^2/3)/(x_j^2 - r^2)^3`$ ($`x_j = t + s_j > r`$) satisfying $`\partial_x^2\log z \ge 4/x^2 > 0`$, hence $`z_1 z_{2,t} - z_2 z_{1,t} > 0`$ everywhere in $`B_R`$. At each fixed $`t>3R+b`$, for sufficiently narrow widths and small $`\varepsilon`$, the full solution has $`Q_R > 0`$ and $`Q_{\mathrm{ext}} = -Q_R < 0`$ despite $`q = j = 0`$ at launch; swapping directions flips the sign, whereas any collinear pair forces $`q \equiv 0`$ identically by great-circle invariance.
2. *Eventual uniform sign and finite level crossings for one fixed preparation:* Fix profiles and non-collinear directions among nonzero profiles first, take $`\varepsilon \to 0`$ to extract sixth-order coefficients, and then send $`t \to \infty`$. Integrating by parts twice gives $`Z(\tau) = \sum_{k \ge 4} b_k \tau^{-k}`$ ($`\tau > b`$). The coefficients are nonzero multiples of successive moments of $`G=(16/5)\sum_\ell d_\ell f_\ell(2f_\ell f_\ell^{\prime\prime}-(f_\ell^\prime)^2)`$. Each nonzero profile contributes on its own support, since otherwise $`\sqrt{\lvert f_\ell\rvert}`$ would be affine on each nonzero component with zero endpoint values. Polynomial density then rules out collinearity of all moments. Letting $`p`$ be the first nonzero index and $`d`$ the first index with $`\Im(\bar{b}_p b_d) \neq 0`$, uniformly on $`r \le R`$:
```math
[\varepsilon^6] q = (p - d)\Im(\bar{b}_p b_d)\,t^{-p - d - 1} + O_R(t^{-p - d - 2}), \qquad [\varepsilon^6] e = \frac{1}{2} p^2 \lvert b_p\rvert^2 t^{-2p - 2} + O_R(t^{-2p - 3}).
```
Consequently, at sufficiently late times the leading sixth-order density $`q`$ has a single uniform sign throughout $`B_R`$ and strictly decreases in magnitude; moreover, real-analyticity on $`t > 3R + b`$ implies that any fixed nonzero moment or positive work level is attained only finitely many times. (This order of limits — $`\varepsilon \to 0`$ before $`t \to \infty`$ — is distinct from fixed nonzero $`\varepsilon > 0`$ asymptotics, which remain open in `OPEN-526.3`.)

### 2.2 Tier II — Verified Sixth-Order Pair, Balance, and Sharp-Slice Certificates (Tables 1–4)

Primary JSON certificate (`packet_526/raw/data.json`, `4` grid/window rows, `8` mutations rejected) passes all preregistered tolerances with zero anomalies: `step_max` $`\le 3.287 \times 10^{-11}`$, `outer_max` $`\le 2.414 \times 10^{-15}`$, `balance_err` $`\le 2.193 \times 10^{-12}`$, `edge_ratio_err` $`\le 8.727 \times 10^{-14}`$, `thin_err` $`\le 5.962 \times 10^{-14}`$, and `mean_phi_err` $`\le 4.145 \times 10^{-15}`$. At $`R = 3, t = 12, s_1 = 1, s_2 = 2, l = 1/32`$, raw sixth-order coefficients are `Q = 1.27415913594e-06` and `E = 5.69868489578e-06` (`K = 16 B = 19.2946521246`).

**Table 1 (Package 526 — Two-Layer Neutral Launch Sixth-Order Pair Coefficients (`grids`)).**

Simpson quadrature across `n = 64, 128, 256` and extended window `pad = 1` at `n = 256` (`Q, Qthin, qmin, E, C` normalized by $`K^2`$, `K = 19.2946521246`): `Q = 3.42254972783e-09 > 0` (`qmin = 2.11106907561e-11 > 0`), zero-width limit `Qthin = 3.23501276809e-09`, and leading-order budget ratio `budget = 0.0261976019047 <= 1`.

| `n` | `pad` | `B` | `K` | `Q` | `Qthin` | `qmin` | `E` | `C` | `budget` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `64` | `0` | `1.20591579558` | `19.2946527294` | `3.42254972859e-09` | `3.23501276942e-09` | `2.11106907523e-11` | `1.53073755818e-08` | `5.30974674769e-08` | `0.0261976019122` |
| `128` | `0` | `1.20591575779` | `19.2946521246` | `3.42254972791e-09` | `3.23501276817e-09` | `2.11106907561e-11` | `1.53073755777e-08` | `5.30974674855e-08` | `0.0261976019052` |
| `256` | `0` | `1.20591575779` | `19.2946521246` | `3.42254972783e-09` | `3.23501276809e-09` | `2.11106907561e-11` | `1.53073755773e-08` | `5.30974674855e-08` | `0.0261976019047` |
| `256` | `1` | `1.20591575779` | `19.2946521246` | `3.42254972783e-09` | `3.23501276809e-09` | `2.11106907561e-11` | `1.53073755773e-08` | `5.30974674855e-08` | `0.0261976019047` |

**Table 2 (Package 526 — Orientation Swap, Collinear Null Check, and Surface–Volume Flux Balance (`grids`)).**

Swapping directions flips `Q` exactly to `rev = -3.42254972783e-09`, collinear directions yield exact `same = 0`, surface and volume derivatives agree to `balance_err` $`\le 2.193 \times 10^{-12}`$ (`surface = -2.74131435039e-09` vs. `volume = -2.7413143504e-09`), zero-mean profile check satisfies `mean_phi_err` $`\le 4.145 \times 10^{-15}`$, and antiderivative vs. rational thin-kernel check satisfies `thin_err` $`\le 5.962 \times 10^{-14}`$.

| `n` | `pad` | `rev` | `same` | `surface` | `volume` | `meanPhi` | `errorThin` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `64` | `0` | `-3.42254972859e-09` | `0` | `-2.7413143498e-09` | `-2.74131435134e-09` | `5.17531989116e-08` | `1.01030295241e-14` |
| `128` | `0` | `-3.42254972791e-09` | `0` | `-2.74131435039e-09` | `-2.74131435049e-09` | `6.71362965221e-11` | `2.3758772727e-14` |
| `256` | `0` | `-3.42254972783e-09` | `0` | `-2.74131435039e-09` | `-2.7413143504e-09` | `4.07081775696e-15` | `5.96189764224e-14` |
| `256` | `1` | `-3.42254972783e-09` | `0` | `-2.74131435039e-09` | `-2.7413143504e-09` | `4.14483262527e-15` | `5.96189764224e-14` |

**Table 3 (Package 526 — Sharp Boundary-Slice Saturation Control (`edge`)).**

Unit-amplitude saturation slice $`rz = \sin(kr), z_t = ikz`$ ($`k = \pi/(2R)`$, $`R = 3`$): `C = 2.09439510239`, `E = 3.07331767766`, `Q = 9.86960440109`, saturating $`kQ/(E + C) = 1`$ to `edge_ratio_err` $`\le 8.727 \times 10^{-14}`$ at `n = 256` with reconstruction residual `1.11022302463e-16`.

| `n` | `pad` | `C` | `E` | `Q` | `ratio` | `residual` |
|---:|---:|---:|---:|---:|---:|---:|
| `64` | `0` | `2.09439510239` | `3.07331767754` | `9.86960440109` | `1.00000000002` | `1.11022302463e-16` |
| `128` | `0` | `2.09439510239` | `3.07331767765` | `9.86960440109` | `1` | `1.11022302463e-16` |
| `256` | `0` | `2.09439510239` | `3.07331767766` | `9.86960440109` | `1` | `1.11022302463e-16` |
| `256` | `1` | `2.09439510239` | `3.07331767766` | `9.86960440109` | `1` | `1.11022302463e-16` |

**Table 4 (Package 526 — Relative Grid-Refinement and Window-Extension Convergence (`convergence`)).**

Relative changes from `n = 128` to `n = 256` (`step_max` $`\le 3.287 \times 10^{-11}`$) and from `pad = 0` to `pad = 1` at `n = 256` (`outer_max` $`\le 2.414 \times 10^{-15}`$).

| `field` | `step` | `outer` |
|---|---:|---:|
| `B` | `6.10941514267e-13` | `1.84129449749e-16` |
| `Q` | `2.46756052933e-11` | `6.04213728312e-16` |
| `E` | `2.9336604836e-11` | `2.16152170142e-16` |
| `surface` | `1.22207125949e-14` | `2.41396791998e-15` |
| `volume` | `3.28691906903e-11` | `4.52618984995e-16` |
| `Qthin` | `2.4217886161e-11` | `0` |

---

<a id="p527"></a>
## 3. Package 527: Joint-Mean Signature Obstructions, Split-Signature Boxes, and Rotor Area Scaling

### 3.1 Tier I — Principal-Cone Dispersion Identities, Split-Signature Theorem, Rotor Scaling, and Gradient Spikes (`JOINT.md`, `SPLIT.md`, `GROWTH.md`, `SPIKES.md`)

Let $`Y_\mu = \partial_\mu N`$, $`K_{\mu\nu} = Y_\mu\cdot Y_\nu`$, oriented area $`F_{\mu\nu} = N\cdot(Y_\mu\times Y_\nu)`$ with temporal part $`E_i = F_{0i}`$ and spatial part $`B = (F_{23}, F_{31}, F_{12})`$, while work density is $`e = H - 1`$. Fix the divergence-free principal representative **before** averaging with any common normalized positive measure $`\langle\cdot\rangle`$:

```math
A^{\mu\nu} = d g^{\mu\nu} = \eta^{\mu\nu} - T^{\mu\nu}, \qquad T^{00} = e, \qquad T^{0i} = S_i, \qquad T^{ij} = G_i\cdot\Lambda G_j + (1 - d)\delta_{ij}.
```

**Theorem 3.1 (Joint-Mean Covariance, Null/Temporal Cone Decompositions, and Split-Signature Counterexample; `JOINT.md`, `SPLIT.md`).**
1. *Covariance and oriented-area ceiling:* In an oriented tangent frame $`a_\mu = Y_\mu\cdot e_1 + i Y_\mu\cdot e_2`$ with $`m_\mu = \langle a_\mu\rangle`$, Hermitian positivity $`\mathcal{R}_{\mu\nu} = \bar{K}_{\mu\nu} + i\bar{F}_{\mu\nu} - m_\mu^* m_\nu \succeq 0`$ implies
```math
2\sqrt{\lvert\bar{E}\rvert^2 + \lvert\bar{B}\rvert^2 + 2\lvert\bar{E}\cdot\bar{B}\rvert} \le \mathrm{tr}_{\mathrm{Eucl}}\,\bar{K},
```
even though pointwise $`E\cdot B = 0`$ does not force $`\bar{E}\cdot\bar{B} = 0`$.
2. *Exact null-direction and temporal dispersion identities:* From $`d^2 = 1 + \mathrm{tr}(\eta^{-1} K) + \lvert B\rvert^2 - \lvert E\rvert^2`$ and $`A(v^\flat, v^\flat) = d\,\eta(v, v) - d^{-1}[\lvert Yv\rvert^2 + \eta^{-1}(i_v F, i_v F)]`$, for every flat null vector $`v = (1, n)`$ ($`\lvert n\rvert = 1`$) with $`P_n=I-nn^\top`$, $`Z_n = (V + Gn, P_n(E - n\times B))`$ and for temporal $`Z = (1, G, B)`$:
```math
-\bar{d}\,\bar{A}(v^\flat, v^\flat) = \lvert\bar{V} + \bar{G}n\rvert^2 + \lvert P_n(\bar{E} - n\times\bar{B})\rvert^2 + \bar{d}\left\langle d\left\lvert\frac{Z_n}{d} - \frac{\bar{Z}_n}{\bar{d}}\right\rvert^2\right\rangle,
```
```math
\bar{H}\bar{d} = 1 + \lvert\bar{G}\rvert^2 + \lvert\bar{B}\rvert^2 + \bar{d}\left\langle d\left\lvert\frac{Z}{d} - \frac{\bar{Z}}{\bar{d}}\right\rvert^2\right\rangle.
```
Hence $`\bar{A}(v^\flat, v^\flat) = 0`$ holds if and only if $`\partial_v N = 0`$ almost everywhere (and on an open spacetime region with positive weight forces straight null rays along $`v`$; no such future propagation follows from a single Cauchy slice).
3. *Sharp Lorentzian-mean threshold and equal-mean split-signature boxes:* The Schur complement $`W = I - \overline{T^{ij}} + \bar{S}\bar{S}^\top/\bar{H}`$ is positive definite whenever $`\bar{e} < 1`$ (sharp at $`\bar{e} = 1`$, where two disjoint counterpropagating equatorial null waves give $`\bar{A}^{zz} = 1 - \bar{e}`$). Above threshold, combining six unit static intervals with paired slopes $`\pm\sqrt{\alpha} f\sqrt{2+\alpha f^2}`$ for entries $`\alpha`$ of triples $`I = (0, 3, 3)`$ versus $`II = (1, 1, 4)`$ (matching $`\sum a`$ and $`\sum a^2`$ while separating the sums of the three static $`A^{zz}`$ values by the following amount at $`x_*=f^2>0`$ before doubling, integrating and averaging, namely $`12 x_*^3/[(1 + x_*)(1 + 3x_*)(1 + 4x_*)] > 0`$), two counterpropagating null waves of matched amplitude $`h`$, and one common genuinely 2D target insert $`u = \lambda f(z)(x, y), u_t = \lambda f'(z)(-y, x)`$ yields two smooth, locally hyperbolic Cauchy boxes sharing **identical** $`\bar{Y}_\mu, \bar{K}, \bar{F}, \bar{e}, \bar{S}, \bar{d}`$ and rank-4 mean area ($`\bar{E}\cdot\bar{B} < 0`$) yet having strictly **opposite signs** for the minimal eigenvalue of $`W`$ (`+0.0154163736214` vs. `-0.0154163736214`). Both boxes extend smoothly on a short time interval; arithmetic averaging of $`A`$ does not determine homogenized wave speeds or imply loss of local hyperbolicity.

**Theorem 3.2 (Growing-Region Convergence on Silence and Rotor, Sharp Temporal Area Rates, and Gradient Spikes; `GROWTH.md`, `SPIKES.md`).**
1. *Exact rotor excess identity and area/principal-matrix bounds:* On $`N_\infty = (\cos at, \sin at, 0)`$ ($`\lvert a\rvert < 1, b = \sqrt{1 - a^2}`$, including silence $`a = 0`$), with $`L = e_3 \times N`$, $`q=L\cdot\Pi`$, $`w = H - aq - b \ge 0`$, $`P = \Pi - aHL`$, and $`\mathcal{E} = E - a\nabla N_3`$:
```math
2Hw = (bH - 1)^2 + \lvert P\rvert^2 + \lvert G\rvert^2 + \lvert B\rvert^2 + \lvert S\rvert^2 + a^2 H^2 N_3^2, \qquad b\lvert B\rvert \le w, \qquad \lvert\mathcal{E}\rvert \le w.
```
With $`m = \bar{w}`$, the spatial principal block obeys $`\langle\|A^{ij} - bI\|_{\mathrm{op}}\rangle \le 6m + \sqrt{2m}`$ (with the componentwise estimate $`\langle\lvert A^{\mu\nu} - \eta^{\mu\nu}\rvert\rangle \le m`$ at $`a = 0`$), forbidding continuation of a second negative axis of $`\bar{A}`$ across growing volumes at finite $`W = \int w`$. By contrast, constraining only signed $`\int\Delta e = 0`$ fails to force $`\bar{A}^{ij} \to bI`$.
2. *Sharp temporal area scaling on the rotor:* For $`0 < \lvert a\rvert < 1`$, integrating the gradient term $`a\nabla N_3`$ yields
```math
\lvert\langle E\rangle_{B_R}\rvert \le C_a\left(\frac{W}{R^3} + \frac{\sqrt{W_R}}{R^2}\right), \qquad \lvert\langle E\rangle_{\rho_R}\rvert \le \frac{\|\rho\|_\infty W}{R^3} + \frac{\sqrt{2W}\|\nabla\rho\|_2}{R^{5/2}},
```
where $`W_R = \int_{R-1 < r < R} w`$. Both uniform exponents ($`R^{-2}`$ for sharp balls, $`R^{-5/2}`$ for smooth compact weights $`\rho_R(x) = R^{-3}\rho(x/R)`$) are sharp across families of uniform-budget Cauchy slices $`N = (\cos\theta, 0, \sin\theta), V = aL`$ (where $`B = 0, E = a\nabla\sin\theta`$ exactly).
3. *Unbounded raw gradient squares at finite energy:* Because large single-circle gradients cost linearly in $`e \le \lvert\nabla u\rvert`$ while $`K_{11} = u_1^2`$, compactly supported oscillatory bumps achieve arbitrarily large $`\bar{K}_{11}`$ at bounded energy on a fixed ball, and an infinite non-compact sequence of disjoint cubes ($`l_j = 2^{-2j}, M_j = 2^{5j}, \delta_j = 2^{-j}`$) has finite total work while $`\bar{K}_{11}`$ grows at least as $`2^j`$ on balls of radius $`2^{j+1}`$ (a single-slice Cauchy construction; finite $`\int e^2`$ suffices to restore $`\bar{K}`$ control on one slice).

### 3.2 Tier II — Preserved First-Run Sign Failure, Split-Signature Boxes, and Rotor Scaling Certificates (Tables 5–8)

**Transparent primary failure and repair record (`REJECTED.md`, `packet_527/raw/first.json`):** The first preregistered run (`packet_527/raw/first.json`, SHA-256 `f7c71bd97691996d4776c0ad67b8fc22683c7ccff32ee2424c0c821faf9c7bdb`) **FAILED** the $`A - \eta + T = 0`$ identity check with error `6.21114374971561` (`first_fail_err` $`\le 6.212 \times 10^{0}`$) because the independent stress-energy assembly reversed the signs of the first row and column ($`T^{00}`$ and $`T^{0i}`$). Correcting strictly those two expressions ($`T^{00} = d - 1 + V\cdot\Pi`$, $`T^{0i} = -G_i\cdot\Pi`$) without altering any formula, grid, or tolerance passed all checks (`jet_id_err` $`\le 1.777 \times 10^{-14}`$) while reproducing every other entry of `first.json` bit-for-bit. Across `packet_527/raw/data.json` (`8` mutations rejected): `split_match_err` $`\le 1.333 \times 10^{-15}`$, `split_insert_err` $`\le 1.400 \times 10^{-15}`$, `split_gap_err` $`\le 2.387 \times 10^{-15}`$, `split_grid_err` $`\le 7.396 \times 10^{-11}`$, `rotor_grid_err` $`\le 6.647 \times 10^{-12}`$, `rotor_outer_err` $`\le 1.111 \times 10^{-16}`$, and `rotor_parts_err` $`\le 6.030 \times 10^{-13}`$.

**Table 5 (Package 527 — Trigonometric 256-Jet Local Identity Audits and Preserved First-Run Sign Failure (`jets`, `first.json`)).**

Accepted local/null/temporal identities (`jet_id_err` $`\le 1.777 \times 10^{-14}`$, positive covariance/cost/spatial margins) juxtaposed directly against the preserved rejected first-run error `first_fail = 6.21114374972` (`first_fail_err` $`\le 6.212 \times 10^{0}`$).

| `a` | `minD` | `first_fail` | `local_max` | `covariance` | `cost` | `null` | `temporal` | `spatial` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `-0.6` | `1.72050482516` | `6.21114374972` | `1.7763568394e-14` | `0.202345237729` | `3.18300605636` | `4.88498130835e-15` | `1.7763568394e-15` | `10.3957927333` |
| `0.6` | `1.72050482516` | `6.21114374972` | `1.19348975147e-14` | `0.202345237729` | `3.18300605636` | `4.88498130835e-15` | `1.7763568394e-15` | `10.4339364969` |

**Table 6 (Package 527 — Equal-Lower-Mean Split-Signature Boxes and Rank-Four Oriented Area (`split`)).**

Two locally hyperbolic boxes matching across $`\bar{Y}, \bar{K}, \bar{F}, \bar{e}, \bar{S}, \bar{d}`$ to `split_match_err` $`\le 1.333 \times 10^{-15}`$ (`e = 1.43058657299`, `d = 1.65570748133`, `h = 0.758432111127`, `pf = -1.53237598171e-07 < 0`) with strictly opposite minimal Schur eigenvalues `minI = 0.0154163736214` vs. `minII = -0.0154163736214` (`split_insert_err` $`\le 1.400 \times 10^{-15}`$, `split_gap_err` $`\le 2.387 \times 10^{-15}`$, `split_grid_err` $`\le 7.396 \times 10^{-11}`$).

| `n` | `k` | `h` | `e` | `d` | `pf` | `minI` | `minII` | `insert` | `gap` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `128` | `8` | `0.758432536107` | `1.43058657299` | `1.65570748152` | `-1.53237426743e-07` | `0.0154163736214` | `-0.0154163736214` | `4.15407418129e-16` | `4.99600361081e-16` |
| `256` | `12` | `0.758432111201` | `1.43058657299` | `1.65570748133` | `-1.53237598141e-07` | `0.0154163736214` | `-0.0154163736214` | `8.38200002224e-16` | `2.38697950294e-15` |
| `512` | `16` | `0.758432111127` | `1.43058657299` | `1.65570748133` | `-1.53237598171e-07` | `0.0154163736214` | `-0.0154163736214` | `1.39993796699e-15` | `1.49880108324e-15` |

**Table 7 (Package 527 — Sharp-Ball Rotor Temporal Area Scaling at $`R^2`$ Across $`R = 8, 16, 32, 64`$ (`rotor`, sharp)).**

Sharp-boundary rotor slices ($`a = 0.6`$, `n = 512, k = 16`): $`R^2\langle E_z\rangle`$ converges to `limit = 0.6` (`direct = 0.59998535169` at `R = 64`) at uniformly bounded joint excess `W = 5.99850634278` (`rotor_grid_err` $`\le 6.647 \times 10^{-12}`$, `rotor_outer_err` $`\le 1.111 \times 10^{-16}`$, `rotor_parts_err` $`\le 6.030 \times 10^{-13}`$).

| `R` | `W` | `direct` | `boundary` | `limit` | `grid` | `outer` | `parts` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `8` | `6.04974881236` | `0.599063023007` | `0.599063023007` | `0.6` | `6.64646115922e-12` | `1.11022302463e-16` | `6.02962124674e-13` |
| `16` | `6.01062924156` | `0.599765657694` | `0.599765657695` | `0.6` | `6.06747985188e-12` | `0` | `5.87307980027e-13` |
| `32` | `6.00092688851` | `0.599941408293` | `0.599941408294` | `0.6` | `5.82767167856e-12` | `1.11022302463e-16` | `5.83422199441e-13` |
| `64` | `5.99850634278` | `0.59998535169` | `0.59998535169` | `0.6` | `5.72031311208e-12` | `0` | `5.82534021021e-13` |

**Table 8 (Package 527 — Smooth-Weight Rotor Temporal Area Scaling at $`R^{5/2}`$ Across $`R = 8, 16, 32, 64`$ (`rotor`, smooth)).**

Smooth compact-weight rotor slices ($`a = 0.6`$, `n = 512, k = 16`): $`R^{5/2}\langle E_z\rangle`$ converges to `limit = 0.177674562376` (`direct = 0.177674556932` at `R = 64`) at uniformly bounded joint excess `W = 0.0139856363831`.

| `R` | `W` | `direct` | `boundary` | `limit` | `grid` | `outer` | `parts` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `8` | `0.0234884016803` | `0.177671774938` | `0.177671774938` | `0.177674562376` | `4.0800696155e-15` | `0` | `1.38777878078e-16` |
| `16` | `0.0162482783148` | `0.177674213944` | `0.177674213944` | `0.177674562376` | `4.0800696155e-15` | `5.55111512313e-17` | `1.66533453694e-16` |
| `32` | `0.014438172473` | `0.177674518822` | `0.177674518822` | `0.177674562376` | `4.0800696155e-15` | `5.55111512313e-17` | `1.66533453694e-16` |
| `64` | `0.0139856363831` | `0.177674556932` | `0.177674556932` | `0.177674562376` | `4.0800696155e-15` | `3.46944695195e-18` | `1.38777878078e-16` |

---

<a id="p528"></a>
## 4. Package 528: Two-Slice Rotor Phase Law, Opposite-Flux Exteriors, and Exhaustion Dependence

### 4.1 Tier I — Flux Decomposition, Two-Slice Monopole Theorem, Exterior Classification, and Area Flux (`LAW.md`, `TWO.md`, `PAIR.md`, `LIMITS.md`, `AREA.md`)

Consider two smooth solutions of $`\mathcal{L}_0`$ on $`[0, T] \times \mathbb{R}^3`$ converging uniformly to a common equatorial rotor $`N_\infty = (\cos at, \sin at, 0)`$ ($`0 < \lvert a\rvert < 1, b = \sqrt{1 - a^2}, q_0 = a/b`$) with finite conserved joint excesses $`W_1, W_2 < \infty`$, and write $`\delta`$ for their difference. Outside a common ball, set $`N_1 + i N_2 = \sqrt{1 - u^2}\exp(i(at + f))`$, $`u = N_3`$, choosing the lift with $`f \to 0`$ at infinity and smoothly cutting it off inside.

**Theorem 4.1 (Flux Decomposition, Smooth Exhaustion Criterion, and Two-Slice Phase Theorem; `LAW.md`, `TWO.md`).**
1. *Time-invariance of phase modulo $`L^2`$ and smooth-exhaustion law:* On each slice,
```math
S = -q_0\nabla f + J, \qquad J \in L^1(\mathbb{R}^3), \qquad \nabla f, f_t \in L^2 + L^1, \qquad u \in L^2,
```
implying $`f(t) - f(0) \in L^2(\mathbb{R}^3)`$: the phase class modulo $`L^2`$ cannot be created from compact initial differences on any finite smooth horizon. For any smooth compact cutoff $`\chi`$ equal to `1` near `0` ($`\chi_R(x) = \chi(x/R)`$, $`M_\chi(t, R) = \int\chi_R\delta e(t)`$, $`F = \delta f(0)`$),
```math
M_\chi(t, R) - M_\chi(0, R) = q_0 t\int F\Delta\chi_R\,dx + O_{T,\chi}(R^{-1/2}).
```
Given a finite limit at $`t = 0`$, convergence at any $`t > 0`$ is equivalent to existence of $`\lim_{R\to\infty}\int F\Delta\chi_R`$, giving an affine time law $`\lim M_\chi(t, R) = M(0) - 4\pi q_0 C t`$ when $`F = C/r + L^2`$.
2. *Two-slice monopole determination:* If at two distinct times $`s < t`$ the change $`D_{st} = \delta e(t) - \delta e(s)`$ satisfies $`\int(1 + \sqrt{r})\lvert D_{st}\rvert\,dx < \infty`$ (in particular, if $`\delta e`$ is compactly supported on two slices), then on **every** slice $`\tau \in [0, T]`$:
```math
\delta f(\tau, x) = \frac{C}{\lvert x\rvert} + L^2(\mathbb{R}^3), \qquad N^{(1)} - N^{(2)} = \frac{C}{r}(e_3 \times N_\infty(\tau)) + L^2(\mathbb{R}^3), \qquad C = -\frac{\int D_{st}\,dx}{4\pi q_0(t - s)}.
```
*Proof sketch:* Distributional time integration gives $`\Delta(F + h) = D_{st}/[q_0(t-s)] + \mathrm{div}\,P`$ ($`h \in L^2, P \in L^1`$). Write $`\Gamma=-1/(4\pi r)`$ and $`K=\Gamma*\rho`$ for a smooth compactly supported unit-mass mollifier. The smoothed equation gives $`\rho*(F+h)=K*D_{st}/[q_0(t-s)]+\nabla K*P`$ by decay of the harmonic difference at infinity. Here $`\nabla K*P\in L^2`$. Also $`F-\rho*F\in L^2`$ by the translation formula with $`\nabla F\in L^2+L^1`$ and boundedness of the difference. Since $`K-\Gamma\in L^2`$, the scale-invariant shift bound $`\|K(\cdot - y) - K\|_2 \le c_\rho \lvert y\rvert^{1/2}`$ extracts $`\Gamma\int D_{st}/[q_0(t-s)] + L^2`$, and Hardy's inequality $`\|v/r\|_2 \le 2\|\nabla v\|_2`$ applied to the smoothed phases upgrades the remainder to Cartesian components $`N^{(1)} - N^{(2)}`$. (Scope: norm statement, not pointwise $`o(1/r)`$; inapplicable at $`a = 0`$ where $`q_0 = 0`$ and separate energies are conserved.)

**Theorem 4.2 (Opposite-Flux Exterior Pair, Exhaustion with Initial Energy Equal to the Background, and Temporal Area Flux; `PAIR.md`, `LIMITS.md`, `AREA.md`).**
1. *Exact radial equatorial classification:* On $`r > R, 0 \le t \le T`$, two radial equatorial solutions matching both $`H`$ and $`w`$ are either identical there or the exact static-profile pair ($`r^2 > \lvert k\rvert > 0`$)
```math
\phi_\pm = at \mp b k\int_r^\infty \frac{ds}{\sqrt{s^4 - k^2}}, \qquad d = \frac{b}{\sqrt{1 - k^2/r^4}}, \qquad S_{\pm, r} = \mp\frac{ak}{r^2}, \qquad j_{\pm, r} = \mp\frac{k}{r^2}, \qquad w = d - b.
```
Smoothly cut off inside $`r < R`$ for small $`k`$, they generate full finite-horizon solutions whose $`H - H_0, q - q_0, w = O(r^{-4})`$ are absolutely integrable while $`C = -2bk`$ drives linear drifts $`\frac{d}{dt}\int\delta e = 8\pi ak`$, $`\frac{d}{dt}\int\delta q = 8\pi k`$, and $`\frac{d}{dt}\int\delta w = 0`$ (in the unchanged exterior $`r>R+t`$, exact flux cancellation $`S - aj = 0`$). Against the homogeneous rotor itself, matching $`H = H_0`$ on $`r > R`$ over an open time interval forces $`c = 0`$ and triviality.
2. *Background initial energy and exhaustion dependence:* Compare small smooth equatorial data to the rotor on a fixed finite horizon. Take $`F\to0`$ at infinity, with the tail cut off smoothly inside, $`\nabla F`$ small in $`H^s`$ for $`s\ge5`$ and $`\|\nabla F\|_\infty<|q_0|`$. Choosing $`f(0) = F`$, $`q(0) = \mathrm{sgn}(a)\sqrt{H_0^2/(1 + \lvert\nabla F\rvert^2) - 1}`$ sets $`H(0) \equiv H_0`$ identically (so $`\delta e(0)=0`$, but $`w(0)=a(q_0-q(0))`$ need not vanish) yet yields, for $`F = r^{-\sigma}Y(n)`$ ($`\sigma > 1/2`$), $`\delta e(t) = q_0 t r^{-\sigma - 2}[\sigma(\sigma - 1)Y + \Delta_{S^2} Y] + O_T(r^{-\sigma - 4})`$. Thus: (i) $`\sigma = 3/2`$ with constant nonzero $`Y`$ proves the moment threshold `1/2` cannot be lowered uniformly; (ii) $`\sigma = 1`$ yields deformed-surface limits $`r < R h(n)`$ differing from spheres by $`q_0 t\int_{S^2}(\Delta_{S^2} Y)\log h\,d\Omega`$; (iii) $`F = \kappa r^{-2}\sin r \in L^2`$ gives smooth-exhaustion limit `0` while sharp-ball integrals oscillate for $`\kappa\sin(bt)\ne0`$ as $`4\pi q_0\kappa\cos R\,\sin(bt)/b + O_T(R^{-1})`$. Separately, on a single spatially constant equatorial map at one time, take $`\tanh\xi_0=a`$ and a small smooth bounded decaying $`h\in L^2\setminus L^1`$. Then $`q_\pm = \sinh(\xi_0 \pm h)`$ gives $`\delta w \equiv 0`$ with non-integrable $`\delta e = 2q_0\sinh h`$.
3. *Zero limiting temporal area flux vs. mechanical-preserving oscillation:* Because $`\mathcal{E} = a\nabla u + J_E`$ ($`J_E \in L^1, au \in L^2`$), $`\int\chi_R\mathrm{div}\,\delta\mathcal{E}\,dx \to 0`$, so any limiting spherical flux $`\Phi(r) = \int_{\lvert x\rvert = r}\delta\mathcal{E}\cdot n\,dA`$ must vanish. Yet $`N_3 \mapsto -N_3`$ reflection preserves the entire mechanical tensor while producing oscillating $`\Phi(R, t) = 8\pi a\kappa\cos R\cos t + O_T(R^{-1})`$ for $`u = \kappa r^{-2}\sin r`$.

### 4.2 Tier II — Opposite-Flux, Deformed-Surface, and Area-Flux Certificates (Tables 9–12)

Primary JSON certificate (`packet_528/raw/data.json`, `4` grid/window records at $`a = 3/5, b = 4/5, k = 3/4, \kappa = 1/10`$, `8` mutations rejected) passes all preregistered checks with zero anomalies: `pair_grid_err` $`\le 7.106 \times 10^{-15}`$, `shape_grid_err` $`\le 5.552 \times 10^{-17}`$, `osc_grid_err` $`\le 3.093 \times 10^{-13}`$, `osc_outer_err` $`\le 8.674 \times 10^{-19}`$, `osc_parts_err` $`\le 1.460 \times 10^{-16}`$, `pair_match_err` $`\le 1.111 \times 10^{-16}`$, and `shape_lim_err_64` $`\le 2.063 \times 10^{-10}`$.

**Table 9 (Package 528 — Exact Opposite-Flux Exterior Solutions Across $`R = 8, 16, 32, 64`$ (`pair`, `n = 1024`)).**

Exact exterior pair ($`a = 3/5, b = 4/5, k = 3/4`$): `energy = 11.3097335529` ($`8\pi ak`$) and `moment = 18.8495559215` ($`8\pi k`$) hold at every radius while `phase` $`R\delta f \to -2bk = -1.2`$ (`-1.20000000402` at `R = 64`), `work` $`R W_{r>R} \to 2\pi b k^2 = 2.82743338823`$ (`2.82743340245`), and density mismatch satisfies `pair_match_err` $`\le 1.111 \times 10^{-16}`$.

| `R` | `phase` | `work` | `energy` | `moment` | `slope` | `matched` | `D` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `8` | `-1.20001648044` | `2.82749163527` | `11.3097335529` | `18.8495559215` | `11.3098888774` | `1.11022302463e-16` | `0.640087902697` |
| `16` | `-1.20000102997` | `2.82743702845` | `11.3097335529` | `18.8495559215` | `11.3097432602` | `1.11022302463e-16` | `0.640005493211` |
| `32` | `-1.20000006437` | `2.82743361574` | `11.3097335529` | `18.8495559215` | `11.3097341596` | `0` | `0.640000343323` |
| `64` | `-1.20000000402` | `2.82743340245` | `11.3097335529` | `18.8495559215` | `11.3097335908` | `1.11022302463e-16` | `0.640000021458` |

**Table 10 (Package 528 — Preparation with Initial Energy Equal to the Background Under Deformed Surfaces $`r = R e^{\lambda n_z}`$ (`shape`, `n = 1024`)).**

For $`F = \kappa n_z/r`$ ($`\kappa = 1/10`$) with $`H(0) \equiv H_0`$, spherical flux vanishes (`0` at $`\lambda = 0`$) while deformed surfaces $`\lambda = \pm 1/3`$ converge to `limit = ∓0.209439510239` (`flux = ∓0.209439510446` at `R = 64`, `shape_lim_err_64` $`\le 2.063 \times 10^{-10}`$).

| `R` | $`\lambda`$ | `flux` | `angular` | `limit` |
|---:|---:|---:|---:|---:|
| `8` | `-0.333333333333` | `0.209440354952` | `0.209439510239` | `0.209439510239` |
| `8` | `0` | `1.45327854084e-17` | `0` | `0` |
| `8` | `0.333333333333` | `-0.209440354952` | `-0.209439510239` | `-0.209439510239` |
| `16` | `-0.333333333333` | `0.209439563034` | `0.209439510239` | `0.209439510239` |
| `16` | `0` | `0` | `0` | `0` |
| `16` | `0.333333333333` | `-0.209439563034` | `-0.209439510239` | `-0.209439510239` |
| `32` | `-0.333333333333` | `0.209439513539` | `0.209439510239` | `0.209439510239` |
| `32` | `0` | `0` | `0` | `0` |
| `32` | `0.333333333333` | `-0.209439513539` | `-0.209439510239` | `-0.209439510239` |
| `64` | `-0.333333333333` | `0.209439510446` | `0.209439510239` | `0.209439510239` |
| `64` | `0` | `0` | `0` | `0` |
| `64` | `0.333333333333` | `-0.209439510446` | `-0.209439510239` | `-0.209439510239` |

**Table 11 (Package 528 — Sharp Oscillating vs. Smoothly Averaged Temporal Area Flux (`oscillation`, `n = 1024`)).**

Initial reflected data $`u = \pm \kappa r^{-2}\sin r`$ at $`R = (2m + \mathrm{odd})\pi`$: sharp spherical flux oscillates at `±1.50796447372` (`±8π a κ`) while smooth radial averaging suppresses it to `5.4694889115e-06` at $`R = 17\pi`$ (`53.407075111`), matching integration by parts to `osc_parts_err` $`\le 1.460 \times 10^{-16}`$.

| `m` | `odd` | `R` | `sharp` | `smooth` | `parts` |
|---:|---:|---:|---:|---:|---:|
| `4` | `0` | `25.1327412287` | `1.50796447372` | `0.00156640005049` | `0.00156640005049` |
| `4` | `1` | `28.2743338823` | `-1.50796447372` | `-0.00130573174736` | `-0.00130573174736` |
| `8` | `0` | `50.2654824574` | `1.50796447372` | `0.00478812712355` | `0.00478812712355` |
| `8` | `1` | `53.407075111` | `-1.50796447372` | `5.4694889115e-06` | `5.46948891136e-06` |

**Table 12 (Package 528 — Finest-Pair Grid Refinement, Window Extension, and Integration-by-Parts Errors).**

Maximum differences between `n = 512` and `n = 1024` (`pair_grid_err` $`\le 7.106 \times 10^{-15}`$, `shape_grid_err` $`\le 5.552 \times 10^{-17}`$, `osc_grid_err` $`\le 3.093 \times 10^{-13}`$), window extension (`osc_outer_err` $`\le 8.674 \times 10^{-19}`$), and direct vs. by-parts smooth averaging (`osc_parts_err` $`\le 1.460 \times 10^{-16}`$).

| `pair_grid` | `shape_grid` | `osc_grid` | `osc_outer` | `osc_parts` |
|---:|---:|---:|---:|---:|
| `7.1054273576e-15` | `5.55111512313e-17` | `3.09247419339e-13` | `8.67361737988e-19` | `1.45933612417e-16` |

---

<a id="p529"></a>
## 5. Package 529: Spectral Rotation Classification for Closed Finite-Direction Amplitude Systems

### 5.1 Tier I — All-Wavevector Hermite Criterion, Two-Speed Necessary Bound, Vertex-Disjoint Classification, and Homogeneous Transfer (`SYMBOL.md`, `PAIR.md`, `CLASS.md`, `NEAR.md`, `TRANSFER.md`)

**Scope boundary (`FREEZE.md`, `README.md`):** Packages `529–530` study the standalone closed finite-direction complex amplitude system on finite $`V \subset S^2`$ (closed under $`v + w - u \in V`$ whenever $`\lvert v + w - u\rvert = 1`$):

```math
(\partial_T + v\cdot\nabla_X)a_v = i\partial_{\bar{a}_v}\Phi, \qquad \Phi = \sum_h f\!\left(K(4 - \lvert h\rvert^2)\right)\left\lvert\sum_{v < w,\, v + w = h} a_v a_w\right\rvert^2, \qquad f(s) = \frac{s^2}{2} - s, \quad K > 0.
```

No applicability or transfer back to an underlying full-field $`S^2`$ PDE is assumed in Sections 5–6. Write $`g_h = f(K(4 - \lvert h\rvert^2))`$, $`b_h = \sum_{v < w,\, v+w=h} c_v c_w`$, $`R_{hv} = \partial_{c_v} b_h`$, $`G = \mathrm{diag}(g_h)`$.

**Theorem 5.1 (All-Wavevector Hermite Criterion, Two-Speed Obstruction, and Vertex-Disjoint Classification; `SYMBOL.md`, `PAIR.md`, `CLASS.md`).**
1. *Exact existence and all wavevector $`k`$ algebraic stability test:* A common rotation $`a_v = c_v e^{i\mu T}`$ ($`c_v \neq 0`$) exists if and only if $`R^* G b = \mu c`$ ($`\mu = 2\sum_h g_h\lvert b_h\rvert^2 / \sum_v \lvert c_v\rvert^2 \in \mathbb{R}`$). For modes $`e^{i\lambda T-ik\cdot X}`$ put $`D_k=\mathrm{diag}(k\cdot v)`$ and $`J=\mathrm{diag}(I_n,-I_n)`$. Linearizing $`a = e^{i\mu T}(c + z)`$ gives the $`2n \times 2n`$ symbol (Hermitian with respect to $`J`$)
```math
\mathcal{L}(k) = \begin{pmatrix} D_k + A & B \\ -\bar{B} & D_k - \bar{A} \end{pmatrix}, \qquad A = R^* G R - \mu I, \qquad B_{vu} = g_{v+u} b_{v+u}\ (u \neq v),\quad B_{vv} = 0.
```
All eigenvalues of $`\mathcal{L}(k)`$ are real for every $`k \in \mathbb{R}^3`$ if and only if the real symmetric Hermite matrix $`H_{ij}(k, s) = \mathrm{tr}(L(k, s)^{i+j})`$ ($`L(k, s) = \mathrm{diag}(D_k, D_k) + s\mathcal{L}(0)`$, $`0 \le i, j < 2n`$) is positive semidefinite across the sphere $`\lvert k\rvert^2 + s^2 = 1`$ (equivalently, none of the finitely many real polynomial critical systems for principal minors has a negative solution). This spectral test permits Jordan growth.
2. *Two-speed necessary condition:* Under all-wavevector spectral stability, whenever $`A_{vv} = d`$ is uniform across $`V`$ — ensured automatically by zero first moment $`\sum \rho_v v = 0`$ and isotropic second moment $`\sum \rho_v v v^\top = (I_0/3) I_3`$ ($`\rho_v = \lvert c_v\rvert^2`$, $`d = \mu_0 - \mu`$, $`\mu_0 = (8K^2/3 - 2K)I_0`$) — every pair $`v \neq u`$ with $`p = \lvert B_{vu}\rvert > 0`$ and $`h = \lvert A_{vu}\rvert`$ must satisfy
```math
h \ge \lvert d\rvert + p.
```
Choosing $`k = L m + 2\delta(v - u)/\lvert v - u\rvert^2`$ ($`m \perp v - u`$, separating the selected common projection from all others) isolates the 4x4 block $`\lambda^2 = (d \pm \sqrt{h^2 + \delta^2})^2 - p^2`$ as $`L \to \infty`$; any violation of $`h \ge \lvert d\rvert + p`$ generates an open set of finite $`k`$ with exponential growth arbitrarily close to $`\gamma = \sqrt{p^2 - [h - \lvert d\rvert]_+^2}`$ at $`\delta^2 = [d^2 - h^2]_+`$.
3. *Complete classification for vertex-disjoint active exchange groups:* Call a sum $`h`$ an *active group* if it contains at least two distinct unordered pairs and $`g_h \neq 0`$. Assume a common rotation with zero first moment and isotropic second moment and that each direction belongs to at most one active group. If no active group exists, the spectrum is real for all $`k`$ (triangular phase transport, allowing linear phase growth). If at least one active group exists, all wavevector $`k`$ spectral stability holds **if and only if**, up to $`O(3)`$ rotation and relabeling,
```math
V = \{\pm e_1, \pm e_2, \pm e_3\}, \qquad K = 1, \qquad \lvert c_v\rvert^2 = \rho > 0, \qquad \sum_{j=1}^3 c_{+j} c_{-j} = 0.
```
In this unique equilateral-triangle family, $`\mu = 0`$, $`B = 0`$, $`A = 4 R_0^* R_0`$, and linear evolution is unitary for every $`k \in \mathbb{R}^3`$. Consequently, **every** active-exchange rotation with strictly nonzero frequency $`\mu \neq 0`$ in the vertex-disjoint class is exponentially unstable. (Scope: does not extend automatically to intersecting active groups such as the eight cube directions; see `OPEN-529.1`.)

**Theorem 5.2 (Asymmetric Instability Departure and Exact Reversible Homogeneous Transfer; `NEAR.md`, `TRANSFER.md`).**
1. *Asymmetric growth on both sides of $`K = 1`$:* Perturbing $`K = 1 + \varepsilon`$ in the triangular octahedral state ($`\rho = 1`$) yields isolated-block growth $`2\varepsilon + O(\varepsilon^2)`$ for $`\varepsilon > 0`$ (optimal $`\delta > 0`$) versus $`\sqrt{3}\lvert\varepsilon\rvert + O(\varepsilon^2)`$ for $`\varepsilon < 0`$ (optimal $`\delta = 0`$). Keeping $`K = 1`$ with equal phases $`c_v = 1`$ yields $`\mu = 12, \mathcal{L}(0)^2 = 0`$ (invisible at $`k = 0`$) yet large wavevector $`k`$ growth $`\gamma = 12`$ at $`\delta = \sqrt{48}`$; setting $`K = 1/2`$ turns off pair exchange ($`L_0 = 0`$) and yields a nilpotent Jordan block $`\mathcal{L}(0)^2 = 0`$.
2. *Reversible homogeneous weight transfer:* In the stable $`K = 1`$ octahedral family, rotating $`c_{+1}`$ by $`\theta`$ triggers immediate weight exchange $`D_{\pm 1}\lvert a_{\pm 1}\rvert^2 = -8\rho^2\sin\theta`$. For any homogeneous data with $`2\lvert b_*\rvert < I`$ ($`I=\sum_v\lvert a_v(0)\rvert^2`$, $`b_* = \sum_j a_{+j}(0)a_{-j}(0)`$, $`\omega = 2\sqrt{I^2 - 4\lvert b_*\rvert^2}`$), the exact nonlinear solution
```math
a_v(T) = e^{2iIT}\left[\left(\cos\omega T - \frac{2i I}{\omega}\sin\omega T\right)a_v(0) + \frac{4i b_*}{\omega}\sin\omega T\,\bar{a}_{-v}(0)\right]
```
returns all weights identically at period $`\pi/\omega`$ and all amplitudes up to global phase $`-e^{2iI\pi/\omega}`$, with uniform orbital stability in the homogeneous sector near the equilateral-triangle state $`b_*=0`$ (explicitly noting that spatial gradients break homogeneous conservation of $`b`$).

### 5.2 Tier II — Full-Symbol, Two-Speed Growth, and Homogeneous RK4 Certificates (Tables 13–15)

Primary JSON certificate (`packet_529/raw/data.json`, `5` rotation points, `9` high parameter $`L`$ spectral samples, `6` RK4 runs, `10` mutations rejected) passes every preregistered check with zero anomalies: `rot_stat_err` $`\le 2.893 \times 10^{-15}`$, `rot_diff_err` $`\le 1.156 \times 10^{-9}`$, `unitary_imag_err` $`\le 3.046 \times 10^{-15}`$, `pair_growth_err` $`\le 3.794 \times 10^{-11}`$, `rk4_field_err` $`\le 1.204 \times 10^{-10}`$, and `rk4_weight_err` $`\le 2.052 \times 10^{-10}`$.

**Table 13 (Package 529 — Five Octahedral Rotation Configurations: Stationarity, Linearization, and Nilpotency (`cases`)).**

Triangular (`t`) at $`K = 1, 0.8, 1.2, 0.5`$ and equal-phase (`s`) at $`K = 1`$: `rot_stat_err` $`\le 2.893 \times 10^{-15}`$, `rot_diff_err` $`\le 1.156 \times 10^{-9}`$, `t, K = 1` Hermiticity error `3.20237283399e-15` and `unitary_imag_err` $`\le 3.046 \times 10^{-15}`$ across `27` wavevectors $`\{-3, 0, 3\}^3`$, and nilpotent $`\mathcal{L}(0)^2 = 0`$ at `t, K = 0.5` (`square = 1.66533453694e-16`) and `s, K = 1` (`square = 0`).

| `kind` | `K` | $`\mu`$ | `d` | `B` | `stationary` | `difference` | `matrix` | `square` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `t` | `1` | `2.13649828497e-31` | `4` | `1.60118641699e-15` | `1.60118641699e-15` | `6.02814872327e-10` | `4` | `96` |
| `t` | `0.8` | `-1.28` | `1.92` | `0.32` | `8.89505840856e-16` | `2.97994403599e-10` | `2.09838032778` | `24.576` |
| `t` | `1.2` | `1.92` | `6.72` | `0.48` | `2.89259685456e-15` | `1.15503737725e-09` | `6.72` | `258.048` |
| `t` | `0.5` | `-2` | `0` | `0.5` | `2.22044604925e-16` | `2.15506085363e-10` | `0.5` | `1.66533453694e-16` |
| `s` | `1` | `12` | `-8` | `12` | `0` | `7.77420398927e-10` | `12` | `0` |

**Table 14 (Package 529 — High-Wavevector Two-Speed Spectral Growth Convergence Across $`L = 2^{12}, 2^{16}, 2^{20}`$ (`series`)).**

Full `12x12` symbol eigenvalues inside radius `50` of the isolated two-speed center confirm exact asymptotic limits `0.26566983017` (`K = 0.8`, measured `0.265669830132`), `0.48` (`K = 1.2`, measured `0.479999999994`), and `12` (`s, K = 1`, measured `12`), with `pair_growth_err` $`\le 3.794 \times 10^{-11}`$ at $`L = 2^{20}`$.

| `kind` | `K` | `h` | `p` | $`\delta`$ | `L` | `count` | $`\gamma`$ | `growth` | `error` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `t` | `0.8` | `2.09838032778` | `0.32` | `0` | `4096` | `4` | `0.26566983017` | `0.265669783041` | `4.71288409964e-08` |
| `t` | `0.8` | `2.09838032778` | `0.32` | `0` | `65536` | `4` | `0.26566983017` | `0.265669829986` | `1.83852932878e-10` |
| `t` | `0.8` | `2.09838032778` | `0.32` | `0` | `1048576` | `4` | `0.26566983017` | `0.265669830132` | `3.79331011047e-11` |
| `t` | `1.2` | `6.49331964406` | `0.48` | `1.73066461222` | `4096` | `4` | `0.48` | `0.479999842077` | `1.57922618871e-07` |
| `t` | `1.2` | `6.49331964406` | `0.48` | `1.73066461222` | `65536` | `4` | `0.48` | `0.479999999385` | `6.1549981778e-10` |
| `t` | `1.2` | `6.49331964406` | `0.48` | `1.73066461222` | `1048576` | `4` | `0.48` | `0.479999999994` | `5.76833025789e-12` |
| `s` | `1` | `4` | `12` | `6.92820323028` | `4096` | `4` | `12` | `11.9999999981` | `1.91899651725e-09` |
| `s` | `1` | `4` | `12` | `6.92820323028` | `65536` | `4` | `12` | `12` | `2.22399876293e-12` |
| `s` | `1` | `4` | `12` | `6.92820323028` | `1048576` | `4` | `12` | `12` | `3.43973738381e-11` |

**Table 15 (Package 529 — Exact Homogeneous Phase-Perturbation Weight Transfer and Return (`runs`)).**

Classical RK4 integration (`128, 256, 512` steps) of the full homogeneous right-hand side for $`\theta = \pm\pi/6`$ (`period = 0.265785787741`, `rate = ∓4`, `change = 0.185239796694`): fourth-order convergence (`> 8x` per doubling) to `rk4_field_err` $`\le 1.204 \times 10^{-10}`$ and `rk4_weight_err` $`\le 2.052 \times 10^{-10}`$.

| `sign` | `steps` | `period` | `rate` | `change` | `error` | `drift` | `impulse` | `weights` | `amplitude` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `-1` | `128` | `0.265785787741` | `4` | `0.185236438681` | `3.12489196293e-08` | `1.15760445674e-09` | `2.44249065418e-15` | `5.26863763728e-08` | `3.12489198921e-08` |
| `-1` | `256` | `0.265785787741` | `4` | `0.185236440398` | `1.93439911637e-09` | `3.61835006402e-11` | `4.88498130835e-15` | `3.28614646605e-09` | `1.93439935967e-09` |
| `-1` | `512` | `0.265785787741` | `4` | `0.185239796694` | `1.2030885754e-10` | `1.12976294986e-12` | `6.66133814775e-15` | `2.05141459375e-10` | `1.20309118386e-10` |
| `1` | `128` | `0.265785787741` | `-4` | `0.185236440035` | `3.11240251204e-08` | `1.15761333852e-09` | `5.10702591328e-15` | `5.19072209659e-08` | `3.11240253849e-08` |
| `1` | `256` | `0.265785787741` | `-4` | `0.185236440453` | `1.93064182179e-09` | `3.61823904171e-11` | `2.6645352591e-15` | `3.26179305787e-09` | `1.93064210319e-09` |
| `1` | `512` | `0.265785787741` | `-4` | `0.185239796694` | `1.20192926277e-10` | `1.12554410236e-12` | `4.88498130835e-15` | `2.04379624336e-10` | `1.20193191983e-10` |

---

<a id="p530"></a>
## 6. Package 530: Sharp Floquet Instability of All Exchanging Octahedral Cycles and Exact Nonlinear Return

### 6.1 Tier I — Homogeneous Nilpotency, Exact All-Wavevector Spectral Maximum, and Zero-Truncation Nonlinear Pulse (`RETURN.md`, `GROWTH.md`, `PULSE.md`)

Continuing the standalone octahedral $`K = 1`$ system $`D_v a_v = 4i b \bar{a}_{-v}`$ ($`(Pa)_v=a_{-v}`$, $`b = \frac{1}{2}a^\top P a, \Phi = 4\lvert b\rvert^2`$), let $`c`$ be arbitrary homogeneous initial data with $`I = \sum\lvert c_v\rvert^2`$, $`b(c) = B`$ (by global phase choice), $`0 < 2B < I`$, $`\omega = 2\sqrt{I^2 - 4B^2}`$, and weight period $`\tau = \pi/\omega`$. In the co-rotating frame $`x = e^{-2iIT}a`$, $`x(T + \tau) = -x(T)`$ and $`a(T + \tau) = e^{i\theta}a(T)`$ ($`\theta = 2I\tau + \pi`$).

**Theorem 6.1 (Homogeneous Nilpotency vs. Exact All-Wavevector Floquet Maximum; `RETURN.md`, `GROWTH.md`).**
1. *Homogeneous fixed-time return:* The linearized fixed-time return map $`M(0) = e^{-i\theta} DF_\tau(c)`$ of the homogeneous flow $`F_T`$ at fixed $`\tau,\theta`$ satisfies
```math
M(0)h = h + i c\,d\theta[h] - \dot{a}(0)\,d\tau[h], \qquad (M(0) - 1)^2 = 0,
```
with rank-2 perturbation in real dimension `12` (all multipliers equal `1`, zero exponential growth). Differentiate $`F_{\tau(c)}(c)=e^{i\theta(c)}c`$. The two differentials of period and phase are independent since $`dI,d\lvert b\rvert`$ are independent for $`0<2B<I`$, $`\partial_B\tau\ne0`$ and $`d\theta=2\tau\,dI+2I\,d\tau`$. Both annihilate the independent phase and time directions by conservation of the two invariants. This gives rank two and square zero for the perturbation.
2. *Exact all wavevector $`k`$ maximum growth:* For every $`0 < 2B < I`$ (in particular, every cycle with changing weights — noting that $`0 < 2B < I`$ also admits constant-weight solutions such as $`c_+ = (a, a, a), c_- = (b, b, b)`$ with $`a,b>0`$ and $`a \neq b`$), the $`12\times 12`$ linearized flow norm over $`[0, T]`$ is bounded above by $`\exp(4BT)`$ for all wavevectors, with equality at the resonant diagonal, giving the exact Floquet spectral-radius maximum
```math
\max_{k \in \mathbb{R}^3} r(M(k)) = \exp(4B\tau) > 1.
```
*Proof sketch:* The diagonal blocks of the linearized generator are skew-Hermitian and its Hermitian part has eigenvalues $`\pm4B`$, so the squared norm grows at most by $`\exp(8BT)`$. Because $`\mathrm{span}_{\mathbb{C}}\{u(T), w(T)\}`$ ($`u = x_+, w = \bar{x}_-`$) is constant and at most two-dimensional, choose unit $`d \in \mathbb{C}^3`$ with $`u^\dagger d = w^\dagger d = 0`$. On $`k = q(1, 1, 1)`$ (and sign-flipped diagonals), the physical perturbation $`z_+ = p d e^{-ik\cdot X}, \bar{z}_- = r d e^{-ik\cdot X}`$ enforces $`\delta b \equiv 0`$ identically and reduces the $`12\times 12`$ ODE to the constant-coefficient $`2\times 2`$ block $`\gamma^2 = 16B^2 - (q - 2I)^2`$, yielding multipliers $`-\exp(\pm\gamma\tau)`$ on $`\lvert q - 2I\rvert < 4B`$ and attaining exact growth rate $`4B`$ at $`q = 2I, p = ir`$. By continuity of $`M(k)`$, growth persists on an open 3D wavevector set. On a small ball isolate a growing spectral cluster by a contour outside the unit circle. Fourier data in its spectral subspace, paired with the conjugate data at opposite wavevectors, give growing finite-norm packets by Plancherel.

**Theorem 6.2 (Exact Zero-Truncation Nonlinear Periodic Excursion and Delayed Homoclinic Return; `PULSE.md`).**
At $`k = 2I(1, 1, 1)`$ ($`E = e^{-ik\cdot X}`$), the ansatz $`x_+ = U + p d E`$, $`\bar{x}_- = W + r d E`$ ($`U, W \in d^\perp`$) closes the full nonlinear system with zero neglected harmonics and spatially homogeneous $`b(x) = \beta`$. Write $`n=\lvert p\rvert^2+\lvert r\rvert^2`$ for the sideband weight. Setting $`p = ir`$ ($`\beta, r \in \mathbb{R}`$) and $`Z = u - iw`$ yields the exact global solution
```math
\beta = -B\tanh(4BT), \qquad r = \frac{B}{\sqrt{I}}\,\mathrm{sech}(4BT), \qquad n = \frac{2B^2}{I}\,\mathrm{sech}^2(4BT), \qquad U = u - ihZ, \qquad W = w - hZ,
```
with $`h = (B - \beta)/I`$. Pointwise total weight $`I`$ is conserved identically while $`\Phi = 4\beta^2`$ varies. The inhomogeneous weight fraction rises from arbitrarily small early perturbations ($`T \to -\infty`$) to exact peak $`F = 2B^2/I^2 < 1/2`$ and returns asymptotically to the exact same homogeneous orbit as $`T \to +\infty`$ with uniform asymptotics
```math
a(T, X) = a^0(T) + O(e^{4BT}) \quad (T \to -\infty), \qquad a(T, X) = -i e^{-2iI\Delta} a^0(T + \Delta) + O(e^{-4BT}) \quad (T \to +\infty),
```
where $`\Delta = -\omega^{-1}\arccos(2B/I)`$. Eliminating $`B/I`$ yields the parameter-free identities linking Floquet gain $`G = \exp(4B\tau)`$, peak fraction $`F`$, and fractional period delay $`d_\tau = -\Delta/\tau = \arccos(2B/I)/\pi \in (0, 1/2)`$:
```math
\log G = \pi\cot(\pi d_\tau), \qquad F = \frac{1}{2}\cos^2(\pi d_\tau).
```
(Scope: demonstrates nonlinear orbital instability coexisting with asymptotic homoclinic return for a specially chosen spatially periodic plane modulation; neither finite-time return, repeated bursts, nor localized 3D nonlinear return is asserted.)

### 6.2 Tier II — Full Floquet Operator, Nonlinear Periodic Excursion, and Asymptotic Tail Certificates (Tables 16–21)

Primary JSON certificate (`packet_530/raw/data.json`, `2` isotropic exchanging preparations at `I = 6`, `B = 1, 2`, `8` Floquet modes, `8` nonlinear FFT+RK4 evolutions, `6` tail windows, `10` mutations rejected) passes all preregistered checks with zero anomalies: `init_check_err` $`\le 1.111 \times 10^{-16}`$, `zero_sq_err` $`\le 2.248 \times 10^{-10}`$, `floquet_fine_diff` $`\le 1.201 \times 10^{-7}`$, `eigvec_res_err` $`\le 2.115 \times 10^{-11}`$, `pulse_nl_err` $`\le 8.530 \times 10^{-10}`$, and `pulse_grid_diff` $`\le 5.943 \times 10^{-15}`$.

**Table 16 (Package 530 — Two Exchanging Cycles ($`B = 1, 2`$, $`I = 6`$) and Spatial Grid Control).**

Exact periods `tau = 0.277680183635` (`B = 1`) and `0.351240736552` (`B = 2`), sharp Floquet caps `cap = 3.03654614964` and `16.6086873435`, shifts `-0.108802468921` and `-0.0940343360568`, fractional delays `0.391826552031` and `0.267720472801`, initial checks `init_check_err` $`\le 1.111 \times 10^{-16}`$, and `24` vs. `48`-node spatial control `pulse_grid_diff` $`\le 5.943 \times 10^{-15}`$.

| `B` | `I` | `rate` | $`\tau`$ | `cap` | `shift` | `delay` | `checks` | `grid` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `1` | `6` | `8` | `0.277680183635` | `3.03654614964` | `-0.108802468921` | `0.391826552031` | `1.11022302463e-16` | `5.77556115341e-15` |
| `2` | `6` | `13.8564064606` | `0.351240736552` | `16.6086873435` | `-0.0940343360568` | `0.267720472801` | `5.63871384859e-17` | `5.94280514136e-15` |

**Table 17 (Package 530 — Homogeneous Fixed-Time Return Nilpotency and Rank-Two Jordan Structure (`zero`)).**

At $`k = 0`$, $`(M(0) - 1)^2 = 0`$ holds to `zero_sq_err` $`\le 2.248 \times 10^{-10}`$ with strictly separated rank-2 singular values (`second = 2.22144146901` and `5.61985178557` vs. `third <= 8.2981488467e-11`).

| `B` | `gain` | `square` | `second` | `third` | `coarse` | `fine` |
|---:|---:|---:|---:|---:|---:|---:|
| `1` | `2.60527770902` | `3.20572403604e-11` | `2.22144146901` | `5.24815485538e-11` | `7.332312372e-09` | `4.54359688957e-10` |
| `2` | `5.79248913988` | `2.24752115581e-10` | `5.61985178557` | `8.2981488467e-11` | `5.4477068229e-08` | `3.36348287928e-09` |

**Table 18 (Package 530 — Full `12x12` Linear Return Operator Across Nonzero Wavevector Regimes (`centre`, `side`, `tilt`)).**

Spectral radius and operator norm across `centre` ($`\ell = 0`$), `side` ($`\ell = 0.6`$), and tilted `tilt` ($`k = (2I, 2I + B, 2I - B)`$): `centre` saturates `cap` (`3.03654614964` and `16.6086873431`), all modes respect `gain <= cap`, and RK4 matrix differences converge by `> 8x` to `floquet_fine_diff` $`\le 1.201 \times 10^{-7}`$.

| `B` | `mode` | `gain` | `radius` | `coarse` | `fine` |
|---:|---|---:|---:|---:|---:|
| `1` | `centre` | `3.03654614964` | `3.03654614964` | `2.6949375642e-07` | `1.68334215158e-08` |
| `1` | `side` | `2.87353495076` | `2.43166592337` | `4.32806079113e-07` | `2.70301816542e-08` |
| `1` | `tilt` | `3.03372517899` | `2.99246731577` | `2.67946761085e-07` | `1.6735894222e-08` |
| `2` | `centre` | `16.6086873431` | `16.6086873431` | `6.54624876053e-07` | `4.08494934187e-08` |
| `2` | `side` | `11.7880832858` | `9.4682179774` | `1.92054513036e-06` | `1.20090809942e-07` |
| `2` | `tilt` | `16.4936359626` | `16.2503342516` | `6.34187668084e-07` | `3.95669940878e-08` |

**Table 19 (Package 530 — Exact Eigenmode Verification on Diagonal Wavevectors (`centre`, `side`)).**

Exact eigenvector residual `eigvec_res_err` $`\le 2.115 \times 10^{-11}`$ and nearest eigenvalue match against $`-\exp(4B\tau\sqrt{1 - \ell^2})`$.

| `B` | `mode` | $`\ell`$ | `target` | `radius` | `nearest` | `residual` |
|---:|---|---:|---:|---:|---:|---:|
| `1` | `centre` | `0` | `-3.03654614964` | `3.03654614964` | `2.02846175797e-13` | `2.03980201783e-13` |
| `1` | `side` | `0.6` | `-2.43166592337` | `2.43166592337` | `6.94033379942e-14` | `6.71544503062e-14` |
| `2` | `centre` | `0` | `-16.6086873435` | `16.6086873431` | `2.11455577881e-11` | `2.11461292574e-11` |
| `2` | `side` | `0.6` | `-9.46821797747` | `9.4682179774` | `6.93566201483e-12` | `6.9363338202e-12` |

**Table 20 (Package 530 — Free Nonlinear Periodic Excursion Over $`4BT \in [-1, 1]`$ (`runs`)).**

Unfiltered FFT+RK4 evolution (`12/256`, `24/512`, `48/1024`): peak fractions match $`2B^2/I^2`$ (`0.0555555555531` for `1/18`, `0.222222222222` for `2/9`) with joint three-slice error `pulse_nl_err` $`\le 8.530 \times 10^{-10}`$.

| `B` | `N` | `steps` | `peak` | `field` | `error` |
|---:|---:|---:|---:|---:|---:|
| `1` | `12` | `256` | `0.0555555546744` | `6.90534617029e-08` | `2.19313073426e-07` |
| `1` | `24` | `512` | `0.055555555511` | `4.27219317057e-09` | `1.36674838453e-08` |
| `1` | `48` | `1024` | `0.0555555555531` | `2.65566664432e-10` | `8.52917635799e-10` |
| `2` | `12` | `256` | `0.222222222096` | `8.09160595428e-09` | `2.37053122815e-08` |
| `2` | `24` | `512` | `0.222222222215` | `5.02904903541e-10` | `1.47856492937e-09` |
| `2` | `48` | `1024` | `0.222222222222` | `3.13446373638e-11` | `9.23191311337e-11` |

**Table 21 (Package 530 — Asymptotic Formula Comparison Against Past and Future Limit Cycles (`tails`)).**

Direct formula evaluation at $`4BT = \pm 4, \pm 8, \pm 12`$ confirms exponential convergence (`> 20x` per step of `4`, down to `7.77191763396e-06` at `R = 12`).

| `B` | `R` | `before` | `after` |
|---:|---:|---:|---:|
| `1` | `4` | `0.0107266153986` | `0.0106277186669` |
| `1` | `8` | `0.000193699796099` | `0.000193744374896` |
| `1` | `12` | `3.54738445178e-06` | `3.5473698995e-06` |
| `2` | `4` | `0.0232219874117` | `0.023372452238` |
| `2` | `8` | `0.000424446358732` | `0.00042440249423` |
| `2` | `12` | `7.77189371592e-06` | `7.77191763396e-06` |

---

<a id="p531"></a>
## 7. Package 531: Empty-Shell Exclusion for Long-Time Moving Averages

### 7.1 Tier I — Empty-Shell Theorem, Carleman Weight Below $`b`$, Critical Quartic Deficit, and Exact Traveling Layer (`MEAN.md`, `SLOW.md`, `EDGE.md`, `FAST.md`, `EXAMPLES.md`)

Let $`N`$ be a global smooth solution of full $`\mathcal{L}_0 = 1 - \sqrt{D}`$ on $`\mathbb{R}^{1,3}`$ with $`D \ge d_*^2 > 0`$ and uniformly bounded derivatives, compared against a homogeneous reference $`N^0 = (\cos at, \sin at, 0)`$ ($`\lvert a\rvert < 1, b = \sqrt{1 - a^2}`$; silence $`a = 0, b = 1`$). Define the conserved nonnegative excess current $`w = \delta e - a\delta q = H - aq - b \ge 0`$, $`F = S - aj`$ ($`\partial_t w + \mathrm{div}\,F = 0`$), co-rotating field $`m = R_3(-at)N`$ ($`w \asymp \lvert\partial_t m\rvert^2 + \lvert\nabla m\rvert^2 + a^2 m_3^2`$), and moving time averages $`\langle c\rangle_n(y) = T_n^{-1}\int_{s_n}^{s_n + T_n} c(t, x_n + ut + y)\,dt`$ for any fixed velocity $`\lvert u\rvert < 1`$ and arbitrary $`s_n,x_n`$ with $`T_n\to\infty`$.

**Theorem 7.1 (Empty-Shell Exclusion Across All Subluminal Speeds; `MEAN.md`, `SLOW.md`, `EDGE.md`, `FAST.md`).**
Assume uniformly bounded derivatives up to order `3` (order `2` suffices when $`\lvert u\rvert < b`$; order `2` together with uniform continuity of second derivatives suffices at $`\lvert u\rvert \ge b`$) and $`D \ge d_*^2 > 0`$. Then for every $`0 < R_1 < R_2 < \infty`$ and every $`\lvert u\rvert < 1`$:
```math
\int_{R_1 < \lvert y\rvert < R_2} \langle w\rangle_n\,dy \longrightarrow 0 \qquad \Longrightarrow \qquad \int_{\lvert y\rvert < R_1} \langle w\rangle_n\,dy \longrightarrow 0.
```
In particular, **no nonzero compactly supported local weak limit $`\bar{w}`$ exists** (and simultaneously compact $`\overline{\delta e}, \overline{\delta q}`$ force $`\bar{w} \equiv 0`$). Neither spatial decay at infinity, finite global energy, nor instantaneous compactness is assumed.
1. *Sub-critical quantitative control ($`\lvert u\rvert < b`$, covering all $`\lvert u\rvert < 1`$ on silence):* Boosted coordinates $`s = \gamma(bt - \lvert v\rvert z), \xi_\parallel = \gamma(z - \lvert v\rvert bt), \xi_\perp = x_\perp`$ ($`v = u/b, \nu = \gamma^{-2} = 1 - \lvert v\rvert^2`$) preserve $`\lvert(-\partial_s^2 + \Delta_\xi)m\rvert \le C(\lvert\partial_{s,\xi} m\rvert + \lvert a m_3\rvert)`$. For smooth compactly supported $`f(s,\xi)`$, with the longitudinal axis along the velocity (arbitrary at rest), $`r^2=\lvert\xi_\perp\rvert^2+\nu\xi_\parallel^2`$, $`\phi = r^2/2`$ and $`\lambda \ge 1`$, the weighted commutator identity yields
```math
\nu\lambda\int e^{2\lambda\phi}(\lvert\partial f\rvert^2 + \lvert f\rvert^2) \le \int e^{2\lambda\phi}\lvert(-\partial_s^2 + \Delta_\xi)f\rvert^2,
```
and subtracting a ring-averaged constant $`c(s)`$ (orthogonally projected onto the equatorial plane for $`a \neq 0`$) eliminates unknown phase/pole drift to yield, for $`R\ge1`$ and sufficiently large fixed $`\lambda`$ at the given speed,
```math
\int_{\lvert y\rvert < R}\langle w\rangle_T\,dy \le C e^{4\lambda R^2}\left(\int_{R < \lvert y\rvert < 2R}\langle w\rangle_T\,dy + \frac{R^4}{T}\right),
```
which excludes even non-compact nonzero limits with finite $`\int e^{4\lambda\lvert y\rvert^2}\bar{w}`$.
2. *Critical and super-critical measure proof ($`\lvert u\rvert \ge b`$) and quartic deficit absorption:* Compactness in $`C^2_{\mathrm{loc}}`$ produces a shift-invariant probability measure on entire solutions whose shell $`R_1 < \lvert y\rvert < R_2`$ is identically constant ($`m_*`$ equatorial) and is smoothly pasted to constant $`m_*`$ outside $`\lvert y\rvert \le R_1`$, obeying the planar balance $`\mathbb{E}\int_{\mathbb{R}^2}(U w - F_z)\,d^2 y_\perp = 0`$ ($`U = \lvert u\rvert`$). Put $`K=e_3\times N`$, $`P_0=V-aK`$ and $`Z=G_z`$. With zero transverse derivatives along the exact null line $`V = aK - bZ`$ on the equator, $`bw - F_z = 0`$ identically, yielding near the boundary the exact lower bound
```math
b w - F_z \ge c E_1^2 - C\lvert Z\rvert^4, \qquad E_1^2 = \lvert P_0 + bZ\rvert^2 + \lvert G_\perp\rvert^2 + N_3^2.
```
On the outer strip $`z>z_*-\delta`$ take $`\epsilon=\sup\lvert\partial_z^2 m\rvert\to0`$ as $`\delta\downarrow0`$. For $`U > b`$, $`Uw - F_z \ge (U - b)w/2`$ immediately contradicts the supremum $`z_*`$ of support; at critical speed $`U = b`$, boundary-free ray extension $`3f(-t) - 2f(-2t)`$ and transverse Poincaré inequality on the disk $`\lvert y_\perp\rvert \le R_1`$ yield $`\int_{z > z_* - \delta}\lvert Z\rvert^4 \le C R_1^2\epsilon^2\int\lvert G_\perp\rvert^2`$, absorbing the quartic term for small $`\delta`$ and forcing $`w = 0`$ throughout.
3. *Super-critical quantitative forward-tail bound ($`U > b`$):* The Gronwall cone estimate on $`e_c = \frac{1}{2}(\lvert m_t\rvert^2 + b^2\lvert\nabla m\rvert^2 + a^2 m_3^2)`$ for a weak limit with positive mass in the ball of radius $`l`$ at the origin requires forward mass $`\ge c e^{-CL}`$ in ahead-balls centered at $`uL`$ of radius $`l + bL`$, excluding forward exponential decay faster than $`C/(U - b)`$ using only second derivatives.

**Theorem 7.2 (Falsehood of Pointwise $`F_z \le bw`$ and Exact Transversely Unlocalized Critical Layer; `EXAMPLES.md`).**
1. *Quartic critical-speed flux deficit:* For $`a\ne0`$ on the equator with $`G_\perp=0`$, $`G_z = pK`$ and $`V = (a - bp - a p^2)K`$, exact expansion gives $`bw - F_z = -a^2 p^4/(2b^2) + O_a(p^5) < 0`$ for arbitrarily small $`p > 0`$, disproving any pointwise inequality $`F_z \le bw`$ and proving the transverse absorption step in Theorem 7.1 is essential.
2. *Exact traveling critical-speed planar layer:* For any nonconstant smooth compactly supported $`\psi(\xi)`$ ($`\xi = z - bt`$) with $`p=\psi^\prime`$ and $`\inf(b + a\psi') > 0`$, $`N_1 + i N_2 = \exp(i(at + \psi(\xi))), N_3 = 0`$ solves the full unmodified PDE globally with $`d = b + ap`$, $`w = p^2/d`$, $`F_z = bw`$, and $`\delta q = -p/(bd)`$, transporting constant positive work per unit transverse area forever at speed $`b`$ (the infinite transverse extent precludes an empty enclosing shell). Separately, opposite-frequency rotors $`\pm a`$ show that signed $`\delta e \equiv 0`$ alone does not control $`w = 2a^2/b > 0`$.

### 7.2 Tier II — Jet, Quartic-Deficit, Moving-Layer, and Carleman-Weight Certificates (Tables 22–25)

Primary JSON certificate (`packet_531/raw/data.json`, `3` jet ensembles of `256` jets each, `9` exact moving-layer grids, `8` 4D Gauss–Hermite controls, `10` mutations rejected) passes all preregistered tolerances with zero anomalies: `jet_id_err` $`\le 9.854 \times 10^{-16}`$, `jet_quad_err` $`\le 8.216 \times 10^{-10}`$, `null_edge_err` $`\le 2.776 \times 10^{-16}`$, `layer_law_err` $`\le 1.333 \times 10^{-15}`$, `layer_grid_err` $`\le 5.552 \times 10^{-17}`$, `layer_outer_err` $`\le 7.217 \times 10^{-16}`$, and `hermite_conv_err` $`\le 1.592 \times 10^{-12}`$.

**Table 22 (Package 531 — 256-Jet Exact Identity and Quadratic Directed-Balance Audits Across $`a = 0, \pm 0.6`$ (`jets`)).**

Exact $`2Hw`$ sum-of-squares verification (`jet_id_err` $`\le 9.854 \times 10^{-16}`$) and symmetric second-variation check of $`bw - F_z`$ (`jet_quad_err` $`\le 8.216 \times 10^{-10}`$).

| `a` | `count` | `mind` | `identity` | `quadratic` |
|---:|---:|---:|---:|---:|
| `0` | `256` | `1.00000000008` | `8.18789480661e-16` | `8.21593369726e-10` |
| `0.6` | `256` | `0.730583696573` | `9.85322934355e-16` | `8.17344955606e-10` |
| `-0.6` | `256` | `0.730573045502` | `9.85322934355e-16` | `8.17344955606e-10` |

**Table 23 (Package 531 — Critical-Speed Exact Null Line and Quartic Directed-Flux Deficit (`jets`, $`a = \pm 0.6`$)).**

Exact vanishing along $`V = aK - bZ`$ across `64` directions (`null_edge_err` $`\le 2.776 \times 10^{-16}`$) and strictly negative quartic deficit $`(bw - F_z)/p^4 \to -a^2/(2b^2) = -0.28125`$ (`-0.281033620942` and `-0.281019948906` at $`p = 1/64`$).

| `a` | `null` | `p` | `ratio` | `target` |
|---:|---:|---:|---:|---:|
| `0.6` | `2.77555756156e-16` | `0.0625` | `-0.278100694901` | `-0.28125` |
| `0.6` | `2.77555756156e-16` | `0.03125` | `-0.280411114142` | `-0.28125` |
| `0.6` | `2.77555756156e-16` | `0.015625` | `-0.281033620942` | `-0.28125` |
| `-0.6` | `2.77555756156e-16` | `0.0625` | `-0.277230831024` | `-0.28125` |
| `-0.6` | `2.77555756156e-16` | `0.03125` | `-0.280301854093` | `-0.28125` |
| `-0.6` | `2.77555756156e-16` | `0.015625` | `-0.281019948906` | `-0.28125` |

**Table 24 (Package 531 — Exact Moving Critical-Speed Layer Across $`N = 128, 256, 512`$ and $`R = 1, 2, 4`$ (`layer`)).**

Exact planar traveling wave at $`a = 0.6, b = 0.8`$ carrying constant work `0.16320632234` and axial charge `0.153005927193` per unit transverse area (`mind = 0.539557174496`, `layer_law_err` $`\le 1.333 \times 10^{-15}`$, `layer_grid_err` $`\le 5.552 \times 10^{-17}`$, `layer_outer_err` $`\le 7.217 \times 10^{-16}`$).

| `N` | `R` | `work` | `charge` | `mind` | `flux` | `law` | `price` | `qerr` | `root` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `128` | `1` | `0.16320632234` | `0.153005927193` | `0.539577605571` | `2.77555756156e-16` | `4.4408920985e-16` | `4.99600361081e-16` | `8.881784197e-16` | `2.22044604925e-16` |
| `256` | `1` | `0.16320632234` | `0.153005927193` | `0.539575236165` | `2.77555756156e-16` | `4.4408920985e-16` | `4.99600361081e-16` | `8.881784197e-16` | `2.22044604925e-16` |
| `512` | `1` | `0.16320632234` | `0.153005927193` | `0.539557174496` | `3.33066907388e-16` | `4.4408920985e-16` | `4.99600361081e-16` | `1.33226762955e-15` | `2.22044604925e-16` |
| `128` | `2` | `0.16320632234` | `0.153005927193` | `0.539577605571` | `2.77555756156e-16` | `4.4408920985e-16` | `4.99600361081e-16` | `8.881784197e-16` | `2.22044604925e-16` |
| `256` | `2` | `0.16320632234` | `0.153005927193` | `0.539575236165` | `2.77555756156e-16` | `4.4408920985e-16` | `4.99600361081e-16` | `8.881784197e-16` | `2.22044604925e-16` |
| `512` | `2` | `0.16320632234` | `0.153005927193` | `0.539557174496` | `3.33066907388e-16` | `4.4408920985e-16` | `4.99600361081e-16` | `1.33226762955e-15` | `2.22044604925e-16` |
| `128` | `4` | `0.16320632234` | `0.153005927193` | `0.539577605571` | `2.77555756156e-16` | `4.4408920985e-16` | `4.99600361081e-16` | `8.881784197e-16` | `2.22044604925e-16` |
| `256` | `4` | `0.16320632234` | `0.153005927193` | `0.539575236165` | `2.77555756156e-16` | `4.4408920985e-16` | `4.99600361081e-16` | `8.881784197e-16` | `2.22044604925e-16` |
| `512` | `4` | `0.16320632234` | `0.153005927193` | `0.539557174496` | `3.33066907388e-16` | `4.4408920985e-16` | `4.99600361081e-16` | `1.33226762955e-15` | `2.22044604925e-16` |

**Table 25 (Package 531 — 4D Gauss–Hermite Weighted Commutator Identity and Margin (`weights`)).**

Direct vs. integrated-by-parts mixed commutator term across $`\nu \in \{1, 0.36\}, \lambda \in \{1, 3\}, N \in \{4, 6\}`$ (`hermite_conv_err` $`\le 1.592 \times 10^{-12}`$, strictly positive Carleman margins `15.90178112` to `464.25`).

| `N` | $`\nu`$ | $`\lambda`$ | `left` | `right` | `mixed` | `target` | `residual` | `margin` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `4` | `1` | `1` | `7.5` | `24.75` | `12` | `12` | `1.7763568394e-15` | `17.25` |
| `6` | `1` | `1` | `7.5` | `24.75` | `12` | `12` | `3.5527136788e-15` | `17.25` |
| `4` | `1` | `3` | `76.5` | `540.75` | `180` | `180` | `0` | `464.25` |
| `6` | `1` | `3` | `76.5` | `540.75` | `180` | `180` | `1.42108547152e-13` | `464.25` |
| `4` | `0.36` | `1` | `2.312928` | `18.21470912` | `8.813312` | `8.813312` | `1.7763568394e-15` | `15.90178112` |
| `6` | `0.36` | `1` | `2.312928` | `18.21470912` | `8.813312` | `8.813312` | `0` | `15.90178112` |
| `4` | `0.36` | `3` | `21.236256` | `339.53019072` | `124.679424` | `124.679424` | `4.26325641456e-14` | `318.29393472` |
| `6` | `0.36` | `3` | `21.236256` | `339.53019072` | `124.679424` | `124.679424` | `5.68434188608e-14` | `318.29393472` |

---

<a id="p532"></a>
## 8. Package 532: Hyperboloid Scale Gaps, Common Almost-Everywhere Trace, and Conditional Hopf Concentration

### 8.1 Tier I — Conserved Laboratory Energy, Log-Time Preimage-Length Gap, Common Trace, and Hyperbolic Biot–Savart Bound (`MEASURE.md`, `LENGTH.md`, `SCALE.md`, `LINK.md`, `EXAMPLES.md`)

On future-cone hyperboloids $`\tau^2 = t^2 - \lvert x\rvert^2`$ ($`t = \tau\cosh\chi, x = \tau\sinh\chi\,n, s = \log(\tau/\tau_0), c = \cosh\chi, v = \tanh\chi, dV_\tau = \tau^3 dV_H`$), let $`(e, S, T)`$ be the observer-frame densities and stresses ($`B = \lvert\wedge^2 G\rvert`$). While observer proper energy fails to be conserved ($`\partial_s(\tau^3 e) + \mathrm{div}_H(\tau^3 S) = -\tau^3\mathrm{tr}\,T`$), projecting onto fixed laboratory translation axes yields exact conserved currents

```math
E = c(e + v S_r), \qquad F_i = c(S_i + v T_{ir}), \qquad \mathcal{P} = c(S_r + ve)n + S_\perp, \qquad \partial_s(\tau^3 E) + \mathrm{div}_H(\tau^3 F) = 0,
```
obeying $`\lvert F\rvert \le E`$ and $`E^2 - \lvert\mathcal{P}\rvert^2 = e^2 - \lvert S\rvert^2 \ge B^2`$, so, assuming finiteness on one slice, total laboratory energy $`\mathcal{E} = \int_{H^3} E\,dV_\tau < \infty`$ is conserved identically on every smooth hyperboloid slice.

**Theorem 8.1 (Log-Time Averaged Preimage-Length Gap and Common Almost-Everywhere Trace; `LENGTH.md`, `SCALE.md`).**
1. *Strict long-time gap for total sphere-integrated preimage length:* By the coarea formula, $`\mathcal{L}(\tau) = \int_{S^2}\ell_\tau(q)\,d\Omega_q = \int_{H^3} B\,dV_\tau \le \mathcal{E}`$. Although instantaneous ratios $`\mathcal{L}/\mathcal{E}`$ approach `1` arbitrarily closely on single slices (even at fixed positive energy and $`\lvert\mathscr{H}\rvert = 1`$ via multi-component shrinking copies), any smooth global future solution with $`0 < \mathcal{E} < \infty`$ satisfies
```math
\limsup_{S_*\to\infty}\frac{1}{S_*}\int_0^{S_*}\frac{\mathcal{L}(\tau_0 e^s)}{\mathcal{E}}\,ds \le 1 - \delta_* \approx 0.941339261178, \qquad \frac{20}{3}\delta_* + \frac{16}{9}\sqrt{2\delta_*} = 1, \qquad \delta_* > \frac{1}{18}.
```
*Proof sketch:* Write $`P=\mathcal{P}\cdot n`$. Combining `6` copies of the rapidity-moment inequality $`v F_r \le (v - v^3/2)P - \frac{1}{2}v^2 E + v^2 D_1`$ ($`D_1 = E - B \ge 0`$) with `1` copy of the corrected radial-boost trace inequality $`(\mathrm{tr}\,T + vS_r)/c \le -E/c^2 + 2v(P - vE) + 4(E - vP - B/c)`$ yields the pointwise bound
```math
6 v F_r + \frac{\mathrm{tr}\,T + v S_r}{c} \le -E + \frac{20}{3} D_1 + \frac{16}{9}\lvert P\rvert, \qquad \lvert P\rvert \le \sqrt{2 E D_1}.
```
Let $`\delta=S_*^{-1}\int_0^{S_*}(1-\mathcal{L}(\tau_0 e^s)/\mathcal{E})\,ds`$. Truncated-weight monotonicity handles even divergent initial $`\int(\log c)E\,dV_{\tau_0}`$ via $`\int_0^{S_*}\int vF_r\,dV_\tau\,ds \ge -\int\min(S_*, \log c)E(0)\,dV_{\tau_0}`$, giving $`1 \le \frac{20}{3}\delta + \frac{16}{9}\sqrt{2\delta} + 2/S_* + (6/\mathcal{E})\int\min(1, (\log c)/S_*)E(0)\,dV_{\tau_0}`$. (The constant $`\delta_*`$ is not claimed optimal, nor does the average bound rule out isolated near-saturated slices.)
2. *Common almost-everywhere ray limit and invariant trace:* On any bounded label set $`D \subset H^3`$ ($`V_D = \int_D dV_H, J_D = \mathcal{E} e^{\sup_D\chi}`$),
```math
\int_D\left(\lvert N_\tau\rvert + \tau^{-1}\lvert\nabla_H N\rvert\right)dV_H \le 2\left(\frac{\sqrt{2 V_D J_D}}{\tau^{3/2}} + \frac{J_D}{\tau^3}\right), \qquad \int_D\lvert N(\tau) - N_*\rvert\,dV_H \le 2\sqrt{\frac{2 V_D J_D}{\tau}} + \frac{J_D}{2\tau^2}.
```
Almost every inertial observer traverses finite arc length on $`S^2`$ to a single constant $`N_* \in S^2`$ coinciding almost everywhere with the time-independent radial trace $`N_\partial(\tau, n)`$, and average contrast vanishes on any fixed-hyperbolic-radius ball drifting with $`e^{\chi_{\mathrm{ctr}}}/\tau \to 0`$.

**Theorem 8.2 (Conditional Hyperbolic Hopf Concentration vs. Infinite-Measure Column; `LINK.md`, `EXAMPLES.md`).**
1. *Exact hyperbolic Biot–Savart kernel and concentration alternative:* For compact initial deviation with nonzero Hopf invariant $`\mathscr{H} = (4\pi)^{-2}\int\mathcal{A}\wedge N^*\Omega \neq 0`$ and $`C_* = (4\pi)^3\lvert\mathscr{H}\rvert`$, pulling back the Euclidean Biot–Savart kernel via the Poincaré ball $`z = n\tanh(\chi/2)`$ gives the exact intrinsic kernel
```math
K_\tau(r) = \frac{1}{4\tau^2\sinh^2(r/(2\tau))} \le r^{-2}, \qquad C_* \le \iint B(p)B(q)K_\tau(r(p, q))\,dV_\tau(p)\,dV_\tau(q).
```
Setting $`L = 2\mathcal{E}/\sqrt{C_*}`$, at least $`3C_*/4`$ originates within intrinsic distance $`r < L`$, enforcing $`M_\tau = \sup B \ge 3C_*/(64\pi\mathcal{E} L)`$ for $`\tau \ge L`$. For such times, whenever $`M_\tau \le M < \infty`$, setting $`l = \min(L, C_*/(64\pi M\mathcal{E}))`$ yields a ball chosen separately on each slice of fixed intrinsic radius $`L`$ (label radius $`L/\tau`$) with
```math
\sup_p \int_{r(p, q) < L} B(q)\,dV_\tau(q) \ge \frac{C_* l^2}{2\mathcal{E}} > 0,
```
and the same lower bound on laboratory energy mass; conversely, vanishing of all masses on balls of radius $`L`$ forces $`\sup B \to \infty`$. (Conditional on smooth continuation; neither eternal existence nor a single fixed ball center is proved here.)
2. *Infinite-measure exception:* The exact static straight column $`w = (x_1 + ix_2)/a`$ ($`e = \lambda^2, T_{33} = -e`$) has infinite total measure and retains arbitrary transverse radius $`a`$ forever, with slab mass $`4\pi R^2/(a^2 + R^2)`$ per unit length in $`x_3`$ (or total slab mass $`8\pi Z`$ on $`\lvert x_3\rvert < Z`$ as $`R \to \infty`$) and intrinsic radial length $`d_0\mathrm{arsinh}(a/d_0) \to a`$.

### 8.2 Tier II — Preserved Dual First-Run Failure Record, Self-Correction, and Hyperboloid Certificates (Tables 26–31)

**Transparent dual failure and self-correction record (`CORRECTION.md`, `REJECTED.md`, `packet_532/raw/first.json`):** The first preregistered run (`packet_532/raw/first.json`, commit `9a89afa59`) **FAILED** acceptance on two independent grounds, both preserved verbatim:
1. *Dropped frame-change term in the trace-moment bound:* Passing from $`(-e + v S_r)/c`$ to $`-E/c^2`$ omitted $`2v S_r/c = 2v(P - vE)`$, driving the `second` margin at $`\chi = 0.5`$ to `first_sign = -3.1266059556`! Restoring $`2v(P - vE)`$ passed pointwise (`transform_err` $`\le 2.188 \times 10^{-13}`$) and actually *strengthened* the combined inequality (`6` first-moment copies instead of `10`, coefficients `20/3` and `16/9` instead of `52/5` and $`4\sqrt{2/5}`$, raising the threshold from `1/30` to $`\delta_* \approx 0.0586607388222 > 1/18`$, `bound = 0.941339261178`).
2. *Unsplit Gauss–Legendre failure at non-smooth gradient zero:* At $`\epsilon = 1/8`$, unsplit `96/192` quadrature yielded `first_grid_fail = 6.75979050602e-06` (`first_grid_fail` $`\le 6.760 \times 10^{-6}`$, violating `1e-6`) because the area norm vanishes non-smoothly at $`\rho_* = \sqrt{2 - \sqrt{3}}, z = 0`$. Preregistering a 3-panel radial split at $`\rho_*`$ and $`\rho = 0.94`$ with quadratic clustering $`\rho = \rho_* + (r_{\mathrm{end}} - \rho_*)t^2`$ and $`z = s^2`$ at the identical orders `48, 96, 192` lowered the grid error to `split_grid_err = 2.63685961954e-10` (`split_grid_err` $`\le 2.637 \times 10^{-10}`$).

Across `packet_532/raw/data.json` (`10` mutations rejected): `tensor_id_err` $`\le 3.638 \times 10^{-12}`$, `transform_err` $`\le 2.188 \times 10^{-13}`$, `boost_deriv_err` $`\le 9.083 \times 10^{-12}`$, `col_mass_err` $`\le 5.489 \times 10^{-13}`$, `kernel_err` $`\le 1.222 \times 10^{-15}`$, and `hopf_link_err` $`\le 2.110 \times 10^{-15}`$.

**Table 26 (Package 532 — Transparent First-Run Failure Record (`first.json`) vs. Corrected Acceptance (`data.json`) and 512-Jet Summary).**

Preserved failures (`first_sign = -3.1266059556`, `first_grid = 6.75979050602e-06`, `first_grid_fail` $`\le 6.760 \times 10^{-6}`$) alongside corrected acceptance (`split_grid = 2.63685961954e-10`, `split_grid_err` $`\le 2.637 \times 10^{-10}`$, `root = 0.0586607388222`, `bound = 0.941339261178`, `last_gap = 0.000160158629337`, `tensor_id_err` $`\le 3.638 \times 10^{-12}`$).

| `first_sign` | `first_grid` | `split_grid` | `root` | `bound` | `last_gap` | `minD` | `det` | `energy` | `flow` | `axis` | `trace` | `invariant` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `-3.1266059556` | `6.75979050602e-06` | `2.63685961954e-10` | `0.0586607388222` | `0.941339261178` | `0.000160158629337` | `0.933536399338` | `4.29878355135e-13` | `2.27373675443e-13` | `1.33226762955e-13` | `8.8729024128e-13` | `3.63797880709e-12` | `3.71566143268e-14` |

**Table 27 (Package 532 — Boosted 512-Jet Moment Margins Across $`\chi = 0, 0.5, 2, 4`$ Comparing Rejected `first_second` vs. Corrected `second` (`boosts`)).**

Directly contrasts the failed `first_second = -3.1266059556` at $`\chi = 0.5`$ against the corrected strictly positive margins `second`, `joint`, and pointwise `transform` (`transform_err` $`\le 2.188 \times 10^{-13}`$, finite-difference weight derivatives `boost_deriv_err` $`\le 9.083 \times 10^{-12}`$).

| $`\chi`$ | `causal` | `length` | `first` | `first_second` | `second` | `joint` | `transform` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `0` | `3.46082482451e-08` | `3.71566143268e-14` | `0` | `8.66690375415e-07` | `8.66690375415e-07` | `2.69392161933e-06` | `0` |
| `0.5` | `5.02730609763e-08` | `3.71566143268e-14` | `1.47143645659e-07` | `-3.1266059556` | `7.68597391473e-07` | `2.79092470863e-06` | `5.10702591328e-15` |
| `2` | `1.92974643406e-07` | `3.71566143268e-14` | `1.50217648911e-06` | `-2.55853018691` | `2.30368233494e-07` | `1.11266613856e-05` | `4.35207425653e-14` |
| `4` | `1.4057906086e-06` | `3.71566143268e-14` | `1.14302322346e-05` | `-0.369383277795` | `3.1737329201e-08` | `8.26923079871e-05` | `2.18713935851e-13` |

**Table 28 (Package 532 — Small Hyperboloid Copy Instantaneous Sharpness: 3-Panel Split (`data.json`) vs. Rejected Unsplit (`first.json`) (`small`)).**

As $`\epsilon`$ shrinks from `1/8` to `1/512`, `scaled` $`\mathcal{L}/\epsilon \approx 0.436143597046`$ at the last sampled scale and relative gap $`1 - \mathcal{L}/\mathcal{E}`$ drops from `0.121349949489` to `0.000160158629337` (illustrating instantaneous sharpness despite the long-time upper bound `0.941339261178`).

| $`\epsilon`$ | `n` | `E` | `L` | `scaled` | `gap` | `first_E` | `first_L` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.125` | `48` | `0.0620949015594` | `0.0545596895033` | `0.436477516027` | `0.121349931586` | `0.0620949147799` | `0.0545558301012` |
| `0.125` | `96` | `0.0620949015577` | `0.0545596884045` | `0.436477507236` | `0.121349949258` | `0.0620949015583` | `0.0545600919404` |
| `0.125` | `192` | `0.0620949015577` | `0.0545596883901` | `0.436477507121` | `0.121349949489` | `0.0620949015577` | `0.0545597231281` |
| `0.03125` | `48` | `0.0138763586148` | `0.0136301371896` | `0.436164390066` | `0.0177439508465` | `0.013875931543` | `0.0136291737276` |
| `0.03125` | `96` | `0.0138763585046` | `0.0136301369168` | `0.436164381336` | `0.0177439627055` | `0.0138763711428` | `0.0136302376718` |
| `0.03125` | `192` | `0.0138763585045` | `0.0136301369132` | `0.436164381222` | `0.0177439629552` | `0.0138763585413` | `0.0136301455867` |
| `0.0078125` | `48` | `0.00341357670698` | `0.00340738147228` | `0.436144828452` | `0.00181488076218` | `0.00341335052116` | `0.00340714062849` |
| `0.0078125` | `96` | `0.00341357664293` | `0.00340738140411` | `0.436144819727` | `0.00181488200395` | `0.00341359651171` | `0.00340740659086` |
| `0.0078125` | `192` | `0.00341357664244` | `0.00340738140322` | `0.436144819613` | `0.00181488212067` | `0.00341357759233` | `0.00340738357142` |
| `0.001953125` | `48` | `0.000851979432095` | `0.000851842980246` | `0.436143605886` | `0.000160158619556` | `0.000851919382802` | `0.000851782769635` |
| `0.001953125` | `96` | `0.000851979415046` | `0.000851842963203` | `0.43614359716` | `0.000160158614374` | `0.000851985592715` | `0.000851849259859` |
| `0.001953125` | `192` | `0.000851979414836` | `0.000851842962981` | `0.436143597046` | `0.000160158629337` | `0.000851979913733` | `0.000851843505027` |

**Table 29 (Package 532 — Infinite-Measure Straight Column Exact Mass and Intrinsic Length (`column`)).**

Gauss quadrature (`n = 96, 192`) matching $`4\pi R^2/(1 + R^2)`$ (`col_mass_err` $`\le 5.489 \times 10^{-13}`$, tail `missing = 0.00306721274484 < 0.004` at `R = 64`) and intrinsic length $`\tau\mathrm{arsinh}(1/\tau)`$ (`0.999959314366` at `R = 64`).

| `R` | `n` | `mass` | `missing` | `err` | `distance` | `discrepancy` |
|---:|---:|---:|---:|---:|---:|---:|
| `1` | `96` | `6.28318530718` | `6.28318530718` | `4.4408920985e-15` | `0.88137358702` | `0` |
| `1` | `192` | `6.28318530718` | `6.28318530718` | `3.01980662698e-14` | `0.88137358702` | `2.22044604925e-16` |
| `4` | `96` | `11.8271723429` | `0.739198271433` | `1.95399252334e-14` | `0.989865846189` | `1.11022302463e-16` |
| `4` | `192` | `11.8271723429` | `0.739198271433` | `1.08357767203e-13` | `0.989865846189` | `1.11022302463e-16` |
| `16` | `96` | `12.5174742306` | `0.0488963837135` | `1.59872115546e-14` | `0.999350100089` | `0` |
| `16` | `192` | `12.5174742306` | `0.0488963837136` | `1.35003119794e-13` | `0.999350100089` | `1.11022302463e-16` |
| `64` | `96` | `12.5633034016` | `0.00306721274399` | `5.48894263375e-13` | `0.999959314366` | `1.11022302463e-16` |
| `64` | `192` | `12.5633034016` | `0.00306721274484` | `3.01980662698e-13` | `0.999959314366` | `1.11022302463e-16` |

**Table 30 (Package 532 — Hyperbolic Hopf-Kernel Identity Verification (`kernel`)).**

Conformal vs. intrinsic kernel across `99` radii at $`\tau = 1, 8`$ (`kernel_err` $`\le 1.222 \times 10^{-15}`$, `ceiling = 0.986411723359 <= 1`).

| $`\tau`$ | `count` | `error` | `ceiling` |
|---:|---:|---:|---:|
| `1` | `99` | `1.22124532709e-15` | `0.986411723359` |
| `8` | `99` | `1.22124532709e-15` | `0.986411723359` |

**Table 31 (Package 532 — $`S^3`$ Hopf-Form Normalization Verification (`hopf`)).**

Gauss quadrature (`n = 16, 32`) confirming $`\int\mathcal{A}\wedge d\mathcal{A} = (4\pi)^2 = 157.913670417`$ (`hopf_link_err` $`\le 2.110 \times 10^{-15}`$).

| `n` | `integral` | `link` |
|---:|---:|---:|
| `16` | `157.913670417` | `1` |
| `32` | `157.913670417` | `1` |

---

<a id="p533"></a>
## 9. Package 533: Timelike Majority Tracking, Hopf-Price Sufficiency, Spanning Components, and Fixed-Radius Switching

### 9.1 Tier I — Subluminal Tube Tracking, Variational Hopf Price, Spanning Components, Hyperboloid Transfer, and Switching Counterexample (`TRACK.md`, `PRICE.md`, `BRIDGE.md`, `SLICE.md`, `SWITCH.md`)

On flat slices of $`\mathbb{R}^{1,3}`$ with finite conserved energy $`E = \int e\,dx > 0`$, the exact balance $`\partial_t e + \mathrm{div}\,S = 0`$ and $`e^2 - \lvert S\rvert^2 \ge B^2`$ imply two-sided finite-speed monotonicity $`\int_{B_{R + \lvert t - s\rvert}(p)} e(t) \ge \int_{B_R(p)} e(s)`$.

**Theorem 9.1 (Timelike Tracking of Majority-Plus-Area Balls, Variational Hopf Price, Spanning Components, and Hyperboloid Transfer; `TRACK.md`, `PRICE.md`, `BRIDGE.md`, `SLICE.md`).**
1. *Strictly subluminal tracking tube:* Suppose that on every slice $`t`$ there exists some center $`p(t)`$ (with no prior continuity assumed) satisfying
```math
\int_{B_R(p(t))} e(t)\,dx \ge m > \frac{E}{2}, \qquad \int_{B_R(p(t))} B(t)\,dx \ge b > 0.
```
Then **every** such center selection obeys
```math
\lvert p(t) - p(s)\rvert \le (1 - \delta)\lvert t - s\rvert + 6R, \qquad \delta = 1 - \sqrt{1 - (b/E)^2} > 0,
```
and all balls $`B_R(p(t))`$ are enclosed in ONE continuously moving strictly subluminal tube $`B_{D_0}(X(t))`$ with $`\lvert\dot{X}\rvert \le 1 - \delta/2`$ almost everywhere and $`D_0 = 24R/\delta + 3R`$. (Content turnover through the moving boundary is governed separately by $`\dot{m}_{\mathrm{in}} = -\int_{\partial B}(S\cdot\nu - V_\nu e)\,dA`$, with $`O,I`$ the integrated outward and inward parts of this relative flux, $`O - I \le m_{\mathrm{in}}(s) - m`$, without identifying individual fibres.)
2. *Variational Hopf-price sufficiency:* Under compact deviation, $`h \neq 0`$, and $`\|\nabla N\|_{\mathrm{op}} \le M < \infty`$, taking smooth maps constant outside a compact set and $`I_B=\int B\,dx`$, define $`J(M) = \inf\{\int B\,dx : h \neq 0, \|\nabla N\|_{\mathrm{op}} \le M\} = J(1)/M \in (0, \infty)`$ (positivity proved via the flat Biot–Savart bound $`(4\pi)^3 \le 4\pi M I_B + (M I_B)^2`$; exact value of $`J(1)`$ unknown). Whenever $`E < 2 J(M)`$, choosing $`1 < \lambda < (2J(M)/E)^{1/3}`$ and ball-separation covering with a degree-1 spherical map $`g`$ with $`\|dg\|_{\mathrm{op}}\le\lambda`$ collapsing the polar cap $`\theta\le 2\alpha`$ to $`N_\infty`$ ($`\theta`$ is distance from $`N_\infty`$, $`\alpha>0`$ sufficiently small) yields a single ball of radius $`R_*`$ carrying all $`h`$ for $`g(N)`$ extended by $`N_\infty`$ outside the ball with $`\int B \ge J(M)/\lambda^3 > E/2`$, activating Part 1 automatically. Rescaling a near-infimum static map $`N(x) = m(x/\varepsilon)`$ proves this class non-empty on a short smooth interval.
3. *Spanning components and exact discrete-grid reachability without majority:* Removing $`E < 2J(M)`$, but retaining compact deviation, nonzero Hopf invariant and the gradient bound, take any $`\lambda>1`$ with the corresponding collapse above. On any finite slab $`[s, t_1]`$ the open set $`\mathcal{O} = \{(t, x) : \theta(N) > \alpha\}`$ admits spanning connected components meeting both ends. Restricting $`g(N)`$ to their union and setting it equal to $`N_\infty`$ elsewhere retains the full Hopf invariant $`h`$ on every intermediate slice (on each slice some ball of radius $`R_*`$ meets the spanning union in a set with $`\int B \ge J(M)/\lambda^3`$), yielding a continuous path inside $`\mathcal{O}`$ whose time coordinate may fold backward. Independently, let $`K(t)`$ consist of all centers satisfying both ball thresholds at time $`t`$, now allowing any $`m>0`$ and $`b>0`$. For fixed $`(R, m, b, v_*)`$, a Lipschitz selector of speed $`v_*`$ $`X(t) \in K(t)`$ exists if and only if the reachability recursion $`A_0 = K(t_0), A_j = K(t_j)\cap\{p : \mathrm{dist}(p, A_{j-1}) \le v_*(t_j - t_{j-1})\}`$ remains non-empty on every finite grid of a dense countable time set (non-empty adjacent transitions do not guarantee a global chain).
4. *Transfer to Package 532 hyperboloids:* Assume smooth evolution for all $`t\ge t_0>0`$ and a uniform energy lower bound $`m`$ on $`B_{D_0}(X(t))`$. For initial support inside $`\lvert x\rvert < t_0`$, a strictly subluminal tracking curve $`X(t)`$ (speed at most $`v_*<v_1<1`$, hence eventually $`\lvert X(t)\rvert \le v_1 t`$) crosses every late hyperboloid uniquely with bounded rapidity, transferring the energy lower bound $`m`$ to a ball of intrinsic radius $`D_H = 2D_0/(1 - v_1)`$ on $`H^3`$ (shrinking label radius $`D_H/\tau \to 0`$). Positive area $`B`$ is not transferred to the tilted hyperboloid by this energy-flux proof (`OPEN-533.4`).

**Theorem 9.2 (Fixed-Radius Switching Counterexample Approaching Work Fraction `1/2` From Below; `SWITCH.md`).**
For any $`0 < \epsilon < 1/4`$, there exists a smooth compact-support free history on a short interval $`[-T, T]`$ with total Hopf invariant $`h = 1`$ such that on **every** slice some unit ball $`B_1(p)`$ carries energy $`\ge m`$ and positive area $`\ge b_0/2`$, with $`m/E`$ arbitrarily close to `1/2` from below as $`\epsilon \downarrow 0`$, yet **no continuous center path $`p(t)`$ exists** on $`[-T, T]`$ at fixed radius `1`.
*Construction:* At $`t = 0`$, place two radial copies separated by distance `12` with smooth profile $`f(s) = [1 + \exp(2s/(1 - s^2))]^{-1}`$ ($`s = (r - 1)/\epsilon`$, $`\lvert s\rvert<1`$, extended by $`1`$ on the left and $`0`$ on the right), $`g=f(1-f)`$, $`\theta(r)=-\int_r^\infty g\,dr`$, $`N=(\cos\theta,\sin\theta,0)`$, $`K=\partial_\theta N`$, $`p=f\sqrt{2+f^2-(1-f)^2}/\sqrt{1+g^2}`$, $`e = f^2`$, opposite radial momenta $`\Pi = \pm p K`$ ($`S_r = \mp gp`$), and an identical small 2D-rank insert inside $`r < 1/3`$ giving $`\int_{r < 1/3} B = b_0 > 0`$ while preserving $`e \equiv 1`$ inside the insert. Put $`m=m_*=4\pi\int_0^1 e(r)r^2\,dr`$. Both copies have unique non-degenerate unit-ball work maxima at their centers with Hessian $`(4\pi/3)e'(1)I_3 = -(2\pi/(3\epsilon))I_3`$ and opposite initial maximum work rates $`M_1'(0) = +4\pi g(1)p(1) = +\pi\sqrt{8/17}`$ versus $`M_2'(0) = -\pi\sqrt{8/17}`$. Adding a distant tiny initially stationary $`h = 1`$ ball of work $`\epsilon m_*`$ gives $`h = 1`$ globally while keeping the two admissible center regions strictly separated on $`[-T, T]`$ (only copy 2 qualifies at $`-T`$, only copy 1 at $`+T`$).

### 9.2 Tier II — Switching Copies, Hessian, Core Insert, Reachability, and Coarse-Grid Note (Tables 32–35)

**Transparent coarse-grid precision note (`REPRO.md`, `TABLES.md`):** On the coarsest `N = 32` Gauss grid, the integrated unit-ball work-rate error reaches `rate_err_coarse_32 = 7.44686623477e-09` (`rate_err_coarse_32` $`\le 7.447 \times 10^{-9}`$); as preregistered in `PLAN.md`, the `1e-9` flux tolerance applies to the two finer grids `N = 64, 128`, where error drops to `rate_err_fine` $`\le 3.642 \times 10^{-14}`$. Across `packet_533/raw/data.json` (`9` shell rows, `128`-jet core insert, `2` reachability logic controls, `10` mutations rejected): `shell_id_err` $`\le 3.331 \times 10^{-16}`$, `shell_grid_err` $`\le 3.420 \times 10^{-14}`$, `hess_grid_err` $`\le 1.358 \times 10^{-14}`$, `curv_rel_err` $`\le 1.946 \times 10^{-4}`$, and `core_id_err` $`\le 1.777 \times 10^{-15}`$. The two discrete reachability controls verify that `K = [[0], [0, 5], [5]]` has adjacent steps (`[True, True]`) yet empty global reachability (`[[0], [0], []]`), whereas `K = [[0], [0, 1, 5], [2, 5]]` reaches `[2]` (`[[0], [0, 1], [2]]`).

**Table 32 (Package 533 — Two Switching Copies and Remote Third Region Across $`\epsilon = 1/8, 1/32, 1/128`$ (`shell`)).**

Unit-ball work `mass`, single-copy total `whole`, remote $`h = 1`$ ball `third = eps * mass`, and switching work fraction `fraction = mass/(2*whole + third)` rising monotonically from `0.456289646072` to `0.497186078658` (`mass = 4.15446643626`, `whole = 4.16175106281`, `shell_id_err` $`\le 3.331 \times 10^{-16}`$, `shell_grid_err` $`\le 3.420 \times 10^{-14}`$).

| $`\epsilon`$ | `N` | `mass` | `whole` | `third` | `fraction` |
|---:|---:|---:|---:|---:|---:|
| `0.125` | `32` | `3.67544780936` | `3.79782254724` | `0.45943097617` | `0.456289646072` |
| `0.125` | `64` | `3.67544780936` | `3.79782254724` | `0.45943097617` | `0.456289646072` |
| `0.125` | `128` | `3.67544780936` | `3.79782254724` | `0.45943097617` | `0.456289646072` |
| `0.03125` | `32` | `4.05332283794` | `4.08274803818` | `0.126666338686` | `0.488813729768` |
| `0.03125` | `64` | `4.05332283795` | `4.08274803818` | `0.126666338686` | `0.488813729768` |
| `0.03125` | `128` | `4.05332283795` | `4.08274803818` | `0.126666338686` | `0.488813729768` |
| `0.0078125` | `32` | `4.15446643626` | `4.16175106281` | `0.0324567690333` | `0.497186078658` |
| `0.0078125` | `64` | `4.15446643626` | `4.16175106281` | `0.0324567690333` | `0.497186078658` |
| `0.0078125` | `128` | `4.15446643626` | `4.16175106281` | `0.0324567690333` | `0.497186078658` |

**Table 33 (Package 533 — Initial Unit-Ball Work Derivatives Across `N = 32, 64, 128` (`rates`)).**

Opposite-sign initial rates `±2.15511478074` ($`\pm\pi\sqrt{8/17}`$): coarse `N = 32` error reaches `rate_err_coarse_32` $`\le 7.447 \times 10^{-9}`$ (`7.44686623477e-09` at $`\epsilon = 1/128`$), while fine grids `N = 64, 128` achieve `rate_err_fine` $`\le 3.642 \times 10^{-14}`$.

| $`\epsilon`$ | `N` | `minus` | `plus` | `error` |
|---:|---:|---:|---:|---:|
| `0.125` | `32` | `-2.15511478669` | `2.15511478669` | `5.95211480103e-09` |
| `0.125` | `64` | `-2.15511478074` | `2.15511478074` | `1.7763568394e-15` |
| `0.125` | `128` | `-2.15511478074` | `2.15511478074` | `3.37507799486e-14` |
| `0.03125` | `32` | `-2.15511478787` | `2.15511478787` | `7.13469550107e-09` |
| `0.03125` | `64` | `-2.15511478074` | `2.15511478074` | `2.22044604925e-15` |
| `0.03125` | `128` | `-2.15511478074` | `2.15511478074` | `3.64153152077e-14` |
| `0.0078125` | `32` | `-2.15511478819` | `2.15511478819` | `7.44686623477e-09` |
| `0.0078125` | `64` | `-2.15511478074` | `2.15511478074` | `2.22044604925e-15` |
| `0.0078125` | `128` | `-2.15511478074` | `2.15511478074` | `3.64153152077e-14` |

**Table 34 (Package 533 — Non-Degenerate Center-Shift Hessian Convergence at `N = 128` (`hessian`)).**

Centered difference $`2[M(h) - M(0)]/h^2`$ at $`h = \epsilon/8, \epsilon/16, \epsilon/32`$ converging to exact targets `-16.7551608191`, `-67.0206432766`, and `-268.082573106` ($`-2\pi/(3\epsilon)`$) with `curv_rel_err` $`\le 1.946 \times 10^{-4}`$ and `hess_grid_err` $`\le 1.358 \times 10^{-14}`$.

| $`\epsilon`$ | `h` | `value` | `target` | `rel` |
|---:|---:|---:|---:|---:|
| `0.125` | `0.015625` | `-16.8038745802` | `-16.7551608191` | `0.0029073884502` |
| `0.125` | `0.0078125` | `-16.7673327233` | `-16.7551608191` | `0.00072645701707` |
| `0.125` | `0.00390625` | `-16.7582033612` | `-16.7551608191` | `0.000181588355544` |
| `0.03125` | `0.00390625` | `-67.2269718277` | `-67.0206432766` | `0.00307858207546` |
| `0.03125` | `0.001953125` | `-67.0721763572` | `-67.0206432766` | `0.000768913548522` |
| `0.03125` | `0.0009765625` | `-67.0335233856` | `-67.0206432766` | `0.000192181220744` |
| `0.0078125` | `0.0009765625` | `-268.918206904` | `-268.082573106` | `0.00311707615869` |
| `0.0078125` | `0.00048828125` | `-268.291263057` | `-268.082573106` | `0.000778453999238` |
| `0.0078125` | `0.000244140625` | `-268.134731564` | `-268.082573106` | `0.000194561166252` |

**Table 35 (Package 533 — Central Two-Tangent-Direction 128-Jet Insert (`core`)).**

128 independent jets verifying constant work density $`e = 1`$ and full-metric momentum inversion (`core_id_err` $`\le 1.777 \times 10^{-15}`$, `minD = 0.250035626232`, `peak = 0.0141410276187`), plus strictly positive pointwise and summed area-flux margins `point = 0.821556178631` and `total = 137.227984828`.

| `count` | `minD` | `energy` | `moment` | `peak` | `point` | `total` |
|---:|---:|---:|---:|---:|---:|---:|
| `128` | `0.250035626232` | `1.7763568394e-15` | `1.55431223448e-15` | `0.0141410276187` | `0.821556178631` | `137.227984828` |

---

## 10. Cross-Package Synthesis and Transparent Integrity Ledger

Packages `526–533` draw four sharp global distinctions across the unmodified pure-root determinantal $`S^2`$ action and its standalone finite-direction amplitude reduction:

1. **Exact conservation vs. local invisibility (§§2–4):** Pointwise neutral initial data can conceal admissible well-separated finite late schedules of opposite axial moments and works in the relative meridian angles (§2), matching first/second/area/work averages above $`\bar{e} = 1`$ can conceal opposite principal-matrix signatures and rank-4 mean area (§3), and matching local energy density on a rotor can conceal a decaying but generally non-square-integrable $`C/r`$ phase tail that drives linear integral drift through spatial infinity while preserving $`W`$ (§4).
2. **Spectral classification vs. nonlinear homoclinic instability (§§5–6):** Inside the standalone finite-direction amplitude system, requiring all wavevector $`k`$ spectral stability for isotropic vertex-disjoint active exchange forces zero frequency on the octahedral $`K = 1`$ equilateral-triangle state (§5); throughout the nondegenerate regime ($`0 < 2B < I`$), every cycle becomes exponentially unstable to spatial modulations with maximal gain per weight period $`\exp(4B\tau)`$, yet admits an exact spatially periodic homoclinic excursion returning asymptotically to the same orbit with fractional period delay $`\arccos(2B/I)/\pi`$ (§6).
3. **Moving-shell exclusion vs. transverse/global exceptions (§§7–8):** Under the uniform regularity and determinant bounds in Theorem 7.1, long-time moving averages of relative work $`w`$ cannot be enclosed by an empty shell at any subluminal speed $`\lvert u\rvert < 1`$, even at critical speed $`b`$ where pointwise $`F_z \le bw`$ fails quartically — the exact planar layer has no empty shell surrounding a nonzero core (§7). For smooth global future solutions on hyperboloids, positive finite conserved laboratory energy forces almost-everywhere convergence to a single constant trace and a universal log-time preimage-length ratio bound $`1-\delta_*\approx 0.941339261178`$ — unless total measure is infinite (exact straight column, §8).
4. **Topological concentration vs. continuous tracking (§§8–9):** Under compact deviation and the regularity hypotheses of §§8–9, nonzero Hopf invariant enforces intrinsic-radius concentration on hyperboloids under bounded $`\sup B`$ (§8) and spanning components on flat slabs (§9), but does NOT by itself prevent fixed-radius switching below the majority work threshold `1/2`; crossing the strict majority-plus-area threshold ($`m > E/2, b > 0`$, supplied sufficiently by $`E < 2J(M)`$) converts independent slice selections into a single strictly subluminal tracking tube that transfers the energy lower bound to late hyperboloids under the future support and smoothness assumptions of Theorem 9.1(4) (§9).

**Transparent Summary of Preserved Primary Failures, Self-Corrections, and Scope Boundaries:**
- **Package `527` preserved first-run sign error (`packet_527/raw/first.json`):** Rejected $`A - \eta + T = 0`$ check (`first_fail_err = 6.21114374971561`) caused by reversed signs on $`T^{00}, T^{0i}`$ in the test assembly; fixed before replay with bit-for-bit identity on all remaining values (`jet_id_err` $`\le 1.777 \times 10^{-14}`$).
- **Packages `529–530` standalone scope boundary:** All theorems and controls apply to the standalone closed finite-direction complex amplitude system on $`V \subset S^2`$; no transfer back to the full $`S^2`$ PDE is asserted, and Package `529` uniqueness is restricted to vertex-disjoint active groups.
- **Package `532` preserved dual first-run failure (`packet_532/raw/first.json`, `CORRECTION.md`):** (a) Omitted frame-change term $`2v(P - vE)`$ caused `first_sign = -3.1266059556` at $`\chi = 0.5`$; restoring it strengthened the long-time gap threshold from `1/30` to `> 1/18` (`bound = 0.941339261178`); (b) unsplit 96/192 Gauss quadrature failed `1e-6` across the non-smooth gradient zero at $`\rho_* = \sqrt{2-\sqrt{3}}, z = 0`$ (`first_grid_fail = 6.75979050602e-06`), resolved by a preregistered 3-panel split (`split_grid_err = 2.63685961954e-10`).
- **Package `533` coarse-grid rate error & scope boundaries:** Coarse `N = 32` quadrature has `rate_err_coarse_32 = 7.44686623477e-09` while preregistered fine grids `N = 64, 128` reach `rate_err_fine` $`\le 3.642 \times 10^{-14}`$; the exact variational constant $`J(1)`$ remains unknown, and hyperboloid transfer carries energy lower bound $`m`$ without transferring positive area $`B`$.

---

## 11. Tier III — Unified `30`-Item `OPEN` Ledger Across Packages `526–533`

Every unresolved problem recorded in the sealed `OPEN.md` files of Packages `526–533` (`4 + 4 + 4 + 3 + 3 + 4 + 4 + 4 = 30` items) is preserved verbatim in scope and polarity below.

**Table 36 (Unified `30`-Item `OPEN` Ledger Across Packages `526–533`).**

| Open ID | Pkg | Unresolved Pure-PDE Problem | Archive Source | Status |
|---|---:|---|---|---|
| `OPEN-526.1` | 526 | Determine the minimal initial-work, derivative, and angle-tuning cost of increasing the number of simultaneous axial-moment recoveries with a bounded number of radial shells beyond finite-difference constructions. | `packet_526/OPEN.md` | OPEN |
| `OPEN-526.2` | 526 | Determine whether a single strong preparation can achieve simultaneous recovery that is robust to orientation errors and reproduces the mechanism of the next return rather than merely satisfying loose finite-time tolerances. | `packet_526/OPEN.md` | OPEN |
| `OPEN-526.3` | 526 | Determine when the late uniform-sign theorem transfers to growing time horizons under simultaneous amplitude reduction, including remainder bounds depending on the first non-collinear moment index (for fixed amplitude, higher orders may dominate). | `packet_526/OPEN.md` | OPEN |
| `OPEN-526.4` | 526 | Characterize the exact boundary of realizable axial-moment and work schedules under exterior-work bounds and slice separations shorter than the ball diameter, where characteristic intervals overlap and require compatibility conditions. | `packet_526/OPEN.md` | OPEN |
| `OPEN-527.1` | 527 | Characterize the full realizable domain of joint averages when, beyond Hermitian covariance and cone inequalities, the derivative columns must arise from a single $`S^2`$ map with prescribed boundary data. | `packet_527/OPEN.md` | OPEN |
| `OPEN-527.2` | 527 | Determine the principal propagation speeds of long small-amplitude perturbations when fine-scale structure evolves dynamically, given that the split-signature counterexample refutes universal replacement by arithmetic mean coefficients. | `packet_527/OPEN.md` | OPEN |
| `OPEN-527.3` | 527 | Establish whether a single smooth solution on a common positive time interval can maintain finite total work alongside persistent concentration of raw gradient-square averages on growing volumes (the infinite cube sequence proves only initial-slice admissibility). | `packet_527/OPEN.md` | OPEN |
| `OPEN-527.4` | 527 | Establish a sharp joint constraint relating nonzero mean oriented area and the onset of a second negative principal axis at work densities above the unit threshold (where the current threshold is saturated at zero area). | `packet_527/OPEN.md` | OPEN |
| `OPEN-528.1` | 528 | Classify pairs of solutions matching only $`H`$ on an open exterior time cylinder at nonzero $`C`$ without requiring matched $`w`$ (beyond the radial equatorial flux law, homogeneous-rotor comparison, and target reflection). | `packet_528/OPEN.md` | OPEN |
| `OPEN-528.2` | 528 | Formulate a tractable criterion guaranteeing absolute integrability of subsequent $`\delta e`$ for general initial data without assuming a specific asymptotic ansatz, sharpening the smoothed exhaustion criterion. | `packet_528/OPEN.md` | OPEN |
| `OPEN-528.3` | 528 | Determine how a linearly drifting signed energy difference is transported across growing volumes for eternal smooth continuations of two solutions with nonzero $`C`$ (the finite-horizon exterior pair does not prove global existence). | `packet_528/OPEN.md` | OPEN |
| `OPEN-528.4` | 528 | Determine the analogue of the two-slice phase theorem on an asymptotic background carrying nonzero spatial gradients at infinity, where homogeneity and nonzero $`q_0`$ fail. | `packet_528/OPEN.md` | OPEN |
| `OPEN-529.1` | 529 | Determine whether an isotropic spectrally stable common rotation with nonzero frequency exists when active exchange groups intersect (e.g., equal-weight cube vertices $`(\pm 1, \pm 1, \pm 1)/\sqrt{3}`$, where zero-sum and face-rectangle groups act simultaneously). | `packet_529/OPEN.md` | OPEN |
| `OPEN-529.2` | 529 | Determine whether spatially inhomogeneous motions near the stable octahedral equilateral-triangle family are nonlinearly stable, and at what timescale spatial gradients alter exact homogeneous return. | `packet_529/OPEN.md` | OPEN |
| `OPEN-529.3` | 529 | Determine the minimal unstable wavevector modulus $`\lvert k\rvert`$ as parameters approach the stable octahedral exception (the isolated two-speed pair test isolates high wavevectors and does not determine this threshold). | `packet_529/OPEN.md` | OPEN |
| `OPEN-530.1` | 530 | Determine whether spectrally stable weight-exchanging cycles exist for other closed direction sets $`V`$ and couplings $`K`$, especially when the pair space is two-dimensional and spanned by the homogeneous vectors $`u, w`$. | `packet_530/OPEN.md` | OPEN |
| `OPEN-530.2` | 530 | Determine the nonlinear fate of the homoclinic delay after a small perturbation away from exact $`p = ir`$ and $`k = 2I(1, 1, 1)`$, including whether repeated excursions occur and which data govern subsequent passes. | `packet_530/OPEN.md` | OPEN |
| `OPEN-530.3` | 530 | Determine whether a spatially localized three-dimensional packet admits nonlinear homoclinic return (multiplying the exact plane wave by a localized envelope generates new gradients and harmonics). | `packet_530/OPEN.md` | OPEN |
| `OPEN-531.1` | 531 | Determine whether finite total relative work $`W`$ of arbitrary spatial shape forces vanishing moving-ball time averages (the quantitative lower bound on distant shells is summable over dyadic radii and does not contradict finite energy). | `packet_531/OPEN.md` | OPEN |
| `OPEN-531.2` | 531 | Determine whether at critical speed $`\lvert u\rvert = b`$ an empty spherical shell can be replaced quantitatively by a small non-compact tail, or by a spatial concentration condition on second derivatives instead of compactness. | `packet_531/OPEN.md` | OPEN |
| `OPEN-531.3` | 531 | Identify an additional local observable providing positive control of the difference between two general inhomogeneous solutions sharing a common exterior without reducing one solution to a homogeneous background. | `packet_531/OPEN.md` | OPEN |
| `OPEN-531.4` | 531 | Determine the long-time moving-average fate of signed $`\overline{\delta e}`$ alone for a localized initial map difference on a homogeneous rotor background (distinct-frequency rotors do not resolve this shared-asymptotics question). | `packet_531/OPEN.md` | OPEN |
| `OPEN-532.1` | 532 | Determine the sharp supremum of the long-time log-averaged preimage-length ratio $`\mathcal{L}/\mathcal{E}`$ and whether any finite-energy global smooth solution achieves a strictly positive long-time average (existence of global linked solutions with bounded $`B`$ remains open). | `packet_532/OPEN.md` | OPEN |
| `OPEN-532.2` | 532 | Determine whether the energy concentrated in moving intrinsic-radius balls under nonzero Hopf invariant must follow a single continuous path across hyperboloids while accounting for linking transfer and boundary flux. | `packet_532/OPEN.md` | OPEN |
| `OPEN-532.3` | 532 | Determine what remains of the hyperbolic Hopf-concentration theorem for non-compact finite-energy initial deviations (an almost-everywhere radial trace alone does not continuously collapse the boundary to a point or preserve the Hopf integral). | `packet_532/OPEN.md` | OPEN |
| `OPEN-532.4` | 532 | Characterize the asymptotic map law inside rapidity-tracking windows $`\chi - \log(\tau/\tau_0) = O(1)`$, where the bounded-label convergence estimate no longer decays. | `packet_532/OPEN.md` | OPEN |
| `OPEN-533.1` | 533 | Determine whether at large total work (without the majority threshold $`m > E/2`$) the support of nonzero Hopf linking can be continued by a single forward-in-time tube of uniformly bounded intrinsic radius beyond spanning connectivity. | `packet_533/OPEN.md` | OPEN |
| `OPEN-533.2` | 533 | Determine the exact variational constant $`J(1)`$ in the Hopf-price condition $`E < 2J(M)`$ and whether substituting the explicit Biot–Savart lower bound for $`J(1)`$ still yields a non-empty class of smooth configurations. | `packet_533/OPEN.md` | OPEN |
| `OPEN-533.3` | 533 | Determine whether a global smooth solution with nonzero Hopf invariant, uniform long-time spatial-gradient bound $`M`$, and small total energy $`E < 2J(M)`$ exists beyond the short local-existence interval. | `packet_533/OPEN.md` | OPEN |
| `OPEN-533.4` | 533 | Determine whether positive oriented-area concentration $`B`$ (in addition to laboratory energy lower bound $`m`$) can be transferred onto late hyperboloids from hyperboloid tangential derivatives and charge alone. | `packet_533/OPEN.md` | OPEN |

---
