# Study CVIII

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. Local notation, section and equation numbers belong to this study. Verify the action and the exterior in each argument. The common starting point is [A–C](../base/CORE.md). References to original tables and computations describe the source edition. A missing line is marked below.

## 1. Model Setup, Provenance, and Epistemological Framework

### 1.1 Unmodified Pure-Root Action and Exact Conserved Currents

We study smooth classical maps $`N : \mathcal{M} \to S^2 \subset \mathbb{R}^3`$ ($`\lvert N\rvert = 1`$) on flat Minkowski spacetime $`(\mathbb{R}^{1,3}, \eta)`$ — on flat oriented transverse 2-tori $`T^2`$ (and large periodic $`L \times L`$ super-tori) times $`z`$ in §§2–3, on open three-dimensional space $`\mathbb{R}^{1,3}`$ with quiet exterior in §§4, 6–8, and on planar conformal strips, circles, lines, and compact 3D releases in §§5, 9 — using signature $`(-, +, +, +)`$ and the unmodified, potential-free determinantal root action at $`\alpha = 0`$:

```math
\mathcal{L}_0(N, \partial N) = 1 - \sqrt{D}, \qquad D = -\det(g_{\mu\nu}) > 0, \qquad g_{\mu\nu} = \eta_{\mu\nu} + \partial_\mu N \cdot \partial_\nu N.
```

Writing $`V = N_t`$, spatial gradient $`G = d_x N`$, target matrix $`M = I_2 + G G^\top - V V^\top > 0`$, $`d = \sqrt{\det M} = \sqrt{D} > 0`$, $`R = d M^{-1}`$ ($`\det R = 1`$), the Euler–Lagrange equation, canonical momentum, Hamiltonian/work densities, momentum flux, spatial stress, stress-energy tensor, oriented area-form $`F_{\mu\nu}`$, and internal $`SO(3)`$ Noether current are

```math
g^{\mu\nu} \nabla_\mu \partial_\nu N = 0, \qquad \Pi = R V, \qquad h = 1 + e = d + V^\top \Pi, \qquad j_i = p_i = -G_i^\top \Pi, \qquad \Sigma_{ij} = G_i^\top R G_j + (1 - d)\delta_{ij},
```

```math
T^{\mu\nu} = \eta^{\mu\nu} - \sqrt{D}\,g^{\mu\nu}, \qquad F_{\mu\nu} = N \cdot (\partial_\mu N \times \partial_\nu N), \qquad q = N \times \Pi, \qquad I_i = -N \times R G_i, \qquad \partial_\mu T^{\mu\nu} = 0.
```

**Normalization and symbol-disambiguation notice across §§2–9:** Because Packages `454–461` span rotating holomorphic columns (§§2–3), causal cone transport (§4), planar probe scattering (§5), linked toroidal shells and periodic collars (§§6–7), causal front delay budgets (§8), and hidden Cauchy velocities (§9), notation is local to each section. Symbols reused across sections ($`a, b, c, d, e, f, g, h, j, k, l, m, n, p, q, r, s, t, u, v, w, x, y, z, A, B, C, D, E, F, G, H, I, J, K, L, M, N, P, Q, R, S, T, U, V, W, X, Y, Z, \alpha, \beta, \gamma, \delta, \epsilon, \eta, \theta, \kappa, \lambda, \mu, \nu, \rho, \sigma, \tau, \phi, \varphi, \chi, \psi, \omega, \Omega`$) follow each section's explicit local definitions.

### 1.2 Sealed Provenance, Curated Archive, and Two-Tier Verification Scope

Source citations refer to the full sealed packages. The curated ZIP omits the seven setup files whose headers carry an internal repository cross-link: `454/WEIGHT.md`, `456/LAW.md`, `457/MEET.md`, `458/SHELL.md`, `459/BRIDGE.md`, `460/FRONT.md`, and `461/SLICE.md` (Package `455` has zero omitted setup files). The package numbers stand for the corresponding `packet_` directories; all hashes remain in the verbatim package seals and exclusion lists in `manifest.json`.

This monograph is the series' twelfth **eight-package** consolidation, uniting eight consecutive sealed preregistered primary packages:

- **Package 454** (`packet_454/`, sealed commit `5bef4b20b62e2e61e2316b6d840faf7738e182ce`, preregistration `82229debb4cb3eb0d1e5d0c741eaef8ecbf6e428`, stages `58dcaffd7`, `33d6c9bb4`, `4ed967a9e`, `d612d5cc1`, scientific parent `e1b51303616844dd6e091f9b0ffb10882a37716e`),
- **Package 455** (`packet_455/`, sealed commit `9aca6e9b5b46448e83151b8686f267e34aca3591`, preregistration `3063545b5549932052e7b17ec11067fbedda08ae`, stages `e81cc610e`, `bae14dae6`, `e10d40f20`, scientific parent `5bef4b20b62e2e61e2316b6d840faf7738e182ce`),
- **Package 456** (`packet_456/`, sealed commit `b963df001f1827eb3ddc9de84018cca21472ba0c`, preregistration `a28d59ceaf0f956111d661eb6eb316ada50a1992`, stages `8ddfd2636`, `e589c83b3`, scientific parent `9aca6e9b5b46448e83151b8686f267e34aca3591`),
- **Package 457** (`packet_457/`, sealed commit `9ad7bbd33a6729c102405fcd26642d24fb459f51`, preregistration `e366a9c7151162b54255926b37fb2e02ed9cc319`, stages `45e161742`, `41dd805ff`, scientific parent `b963df001f1827eb3ddc9de84018cca21472ba0c`),
- **Package 458** (`packet_458/`, sealed commit `003703471adfdffb8778e06e4b2c36f34f162900`, preregistration `7a0c1041684e3bbf8206ebf2f3724e48d4644a79`, stages `26430e6c4`, `43db49280`, scientific parent `9ad7bbd33a6729c102405fcd26642d24fb459f51`),
- **Package 459** (`packet_459/`, sealed commit `42d69601670ec446ebe495e98eeba7dbd60c645d`, preregistration `5609acd716021cbf6d9c7dda18c1e50d3de19c94`, stages `57ca7cf13`, `4649c6926`, scientific parent `003703471adfdffb8778e06e4b2c36f34f162900`),
- **Package 460** (`packet_460/`, sealed commit `a6e1ec72d079378255e1c38ac57cd9ceb20c4a0c`, preregistration `597ba7a450466ec85056db71e48bcb1d8adb833a`, stages `ce615833e`, `0f1eb3185`, scientific parent `42d69601670ec446ebe495e98eeba7dbd60c645d`),
- **Package 461** (`packet_461/`, sealed commit `5eba41b560c69019245d3eb95aebda49edbd8814`, preregistration `809700902faa885a91815cfb59f48fd98acf0a28`, stages `b38f3c0d0`, `134258c7c`, `0ee3d40ec`, scientific parent `a6e1ec72d079378255e1c38ac57cd9ceb20c4a0c`).

The accompanying archive `PAPER_CVIII_PRIMARY_INPUTS.zip` is a deterministic **curated primary-evidence subset** bundling **62 of 158** source `SHA256SUMS` entries (`53` clean verbatim pure-PDE `.md` derivations, open ledgers, exclusion records, test summaries, `packet_459/TESTS.md`, and `packet_461/CONTROL.md` — including all `8` `packet_454..461/OPEN.md` and `8` `packet_454..461/REJECTED.md` files — plus all `9` clean verbatim primary numerical certificates `packet_454..461/raw/data.json` and `packet_461/raw/centered.json`), together with all `8` clean verbatim package `SHA256SUMS` manifests and root `manifest.json` (`71` ZIP members total, fixed UTC timestamp `2026-12-19 00:00:00`, `extra_len=0`, zero macOS resource forks, zero staging placeholders). All `96` omitted entries — the `7` setup files carrying an internal repository cross-link, `40` workflow-linked plan/freeze/readme/repro/tables files, `8` `INPUTS.sha256`, `8` `source table`, and `33` `science/*` scripts — are itemized by exact SHA-256 and concise neutral reason in `manifest.json`. All pure-PDE setups, theorems, proof sketches, and control logs are reproduced cleanly in Sections 2–11.

**Honest scope of independent recomputation vs. primary-archive audit (`verify_paper_cviii.py`):**

- **Recomputed independently from scratch in pure Python stdlib:**
  - *Package 454:* **100%** of `torus` (`6` rows via pure-stdlib Gauss–Legendre quadrature and cancellation-free AGM elliptic integral $`\mathsf{K}(\mathrm{sech}^2(2t))`$), plus `12` deterministic finite-amplitude current/cone `local` jets and a deterministic `6×6` complex Hermitian `pencil` test (verifying `base`, `form`, `roots`, and `speed`/`sheet` convergence).
  - *Package 455:* **100%** of `torus` (`2` rows), **100%** of `m0` ($`2\mathsf{E}(m_*) = \mathsf{K}(m_*)`$), and **100%** of `motions` (all `12` complex ODE orbits via pure-stdlib RK4 integration), plus `12` deterministic covariant-jet `local` checks (including rotation-omission control).
  - *Package 456:* **100%** of `radial` (`0` exact), **100%** of `sphere` (all `75` rows across `a = 0.1, 0.05, 0.025` and `25` latitudes via 40-node GL quadrature and analytic power series), and **100%** of `torus` (all `22` rows), plus `12` deterministic inverse-metric `jets` checks across $`s \in \{0.8, 1, 1.1\}`$.
  - *Package 457:* **100% of the entire package** — all `5` `arcs` rows (direct $`SO(3)`$ Taylor forward/inverse recursion to order $`J = 8`$), all `4` `pair` controls (`same`, `other`, `Q`, `back`), and all `8` commutator-word `small` rows ($`n = 1..4`$).
  - *Package 458:* **100% of the entire package** — all `4` Gauss linking `link` rows ($`n = 192, 384`$), all `20` full-metric `jets` rows (verifying exact reflection symmetry across $`\sigma = \pm 1`$), all `3` polynomial-root `rays` rows ($`m = 2, 4, 6`$), and all `6` dual/primal `cost` rows ($`s_0 = 0.3, 0.65, 1`$, $`n = 128, 256`$).
  - *Package 459:* **100% of the entire package** — all `24` `shell` rows, all `8` `inside` rows, and all `8` 2D-quadrature `area` rows ($`n = 64, 128`$).
  - *Package 460:* **100%** of `fold` (`5` rows), **100%** of `rays` (`6` ODE arrival-time trajectories via pure-stdlib RK4 with exact post-pulse screen intersection), **100%** of `budgets` (all `12` 2D Gauss–Legendre compact-pulse rows at orders `96, 192`), exact analytical `local` rows `i = 24, 25`, plus `12` deterministic `local` jets.
  - *Package 461:* **100%** of `angles` (`5` rows), **100%** of `tail` (all `6` high-frequency fixed-work rows across $`k \in \{128, 512, 2048\}`$ and $`n \in \{8192, 16384\}`$), **100%** of all `10` columns of `n = 512` `wave` in **both** `raw/centered.json` (reproducing the `n = 512` centered-scheme constraint/velocity degradation) **and** `raw/data.json` (reproducing the `n = 512` characteristic-scheme pass), plus `12` deterministic rank-`0, 1, 2` `local` jets.
- **Audited directly against archived `raw/*.json`:** the numpy-PCG64 random-jet ensembles of Packages `454` (`24` `local` and `6` `pencil` rows), `455` (`20` `local` rows), `456` (`24` `jets` rows), `460` (`24` random `local` rows `0..23`), and `461` (`24` `local` rows), together with the finer $`n = 1024`$ `wave` rows of Package `461` (`raw/centered.json` and `raw/data.json`).

> [Line omitted in this extract.]

---

<a id="p454"></a>
## 2. Package 454: Null-Weight Transport, Current Disambiguation, Lifting Obstructions, and Degree-Two Branch Splitting

### 2.1 Tier I — Exact Continuum Theorems (Package 454 `WEIGHT.md`, `LIFT.md`, `SLOW.md`, `TWO.md`, `SECOND.md`, `CURRENT.md`, `REJECTED.md`)

On the product of a flat oriented transverse 2-torus $`T^2`$ with longitudinal coordinate $`z \in \mathbb{R}`$ (or periodic $`z`$ of period $`L_z`$ satisfying $`\Omega L_z\in2\pi\mathbb Z`$; continuous transverse Bloch quasimomentum $`\kappa \neq 0`$ refers to the periodic continuation on $`\mathbb{R}^2`$, whereas a single strictly periodic cell restricts to $`\kappa = 0`$), consider arbitrary (not necessarily meromorphic) smooth perturbations around the exact rotating lightlike holomorphic background $`N = R_3(\Omega(t - z))m(x, y)`$, where $`m : T^2 \to S^2`$ is nonconstant holomorphic ($`m_y = J m_x, J v = m \times v`$) of degree $`d \ge 2`$ (degree `1` is excluded on a torus by the residue-sum condition). Passing to comoving coordinates $`s = t, \xi = z - t`$ and corotated field $`N = R_3(-\Omega\xi)n`$, let $`a = m_x, b = \lvert a\rvert^2, c = 1 + b, K = e_3 \times m, T = \Omega K, h = 1 + \lvert T\rvert^2/c, l = \bar{T}a/c`$, $`D = \nabla_x + i\nabla_y`$, $`D^* = -\nabla_x + i\nabla_y`$, and for a tangent perturbation $`q = \delta n`$, define the two gauge-invariant linear defect variables $`w = q_s`$ and $`f = Dq`$.

**Theorem 2.1 (Finite-Amplitude Null-Weight Flux Identity, Closed Pair Dynamics, and Exact Lifting Obstruction).**
1. *(Exact finite-amplitude current disambiguation and cone identity.)* On the full nonlinear $`\mathscr{D} > 0`$ branch, write $`X = N_x, Y = N_y, Z = N_z, V = N_t, W = V + Z`$, $`G = I_2 + X X^\top + Y Y^\top + Z Z^\top - V V^\top`$, $`d_0 = \sqrt{\det G}`$, $`R = d_0 G^{-1}`$, $`\tilde{X} = R^{1/2}X, \tilde{Y} = R^{1/2}Y, \tilde{W} = R^{1/2}W`$, and $`L = \tilde{X} + i\tilde{Y}`$. The conserved null weight $`\mathcal{P} = e - p_z - F_{xy}`$ admits two currents with the exact same divergence,
   ```math
   j^{\mathrm{raw}} = p - \Sigma_{\cdot z} + (F_{ty}, -F_{tx}, 0), \qquad j^{\mathrm{full}} = j^{\mathrm{raw}} - (F_{yz}, F_{zx}, F_{xy}),
   ```
   where $`j^{\mathrm{raw}}`$ does **not** vanish on the background holomorphic family (initial probe residuals `raw` up to `7.480866036`, `old` up to `4.702172262`), while subtracting the identically divergence-free closed spatial area-form triple yields the exact pointwise identities
   ```math
   \mathcal{P} - j_z^{\mathrm{full}} = \lvert\tilde{W}\rvert^2, \qquad \mathcal{P} + j_z^{\mathrm{full}} = \lvert L\rvert^2 + \mathrm{tr}\,R - 2, \qquad j_x^{\mathrm{full}} + i j_y^{\mathrm{full}} = -\overline{\tilde{W}}L,
   ```
   ```math
   \mathcal{P} \ge 0, \qquad \mathcal{P}^2 - \lvert j^{\mathrm{full}}\rvert^2 = \lvert\tilde{W}\rvert^2(\mathrm{tr}\,R - 2) \ge 0.
   ```
   Hence $`\mathcal{P} = 0 \iff W = 0, R = I_2, X + iY = 0`$ (the entire comoving holomorphic family, including perturbations carrying nonzero ordinary energy), while cone saturation $`\lvert j^{\mathrm{full}}\rvert = \mathcal{P}`$ also holds at $`W = 0`$ without holomorphicity and does not force $`\mathcal{P} = 0`$.
2. *(Closed linearized pair PDE, surjectivity, and exact stationary-pair lifting sheets.)* Linearizing $`\mathcal{L}_0 + F_{xy}`$ gives $`\mathcal{L}_2 = \frac{h}{2}\lvert w\rvert^2 + \mathrm{Re}(\bar{w}Bq) - \frac{1}{2c}\lvert f\rvert^2`$ ($`B = -\partial_\xi + i\Omega m_3 - lD`$, $`C = B - B^*`$), conserved quadratic null weight $`\mathcal{E} = \frac{1}{2}(h\lvert w\rvert^2 + \lvert f\rvert^2/c)`$, laboratory current $`j_z = \mathcal{E} - \lvert w\rvert^2`$, $`j_x + i j_y = -\bar{w}(f/c + \bar{l}w)`$ satisfying $`\mathcal{E}^2 - \lvert j\rvert^2 = \lvert w\rvert^2\lvert T w - a f\rvert^2/c^2 \ge 0`$, and the closed self-adjoint system
   ```math
   h w_s = -C w - D^*(f/c), \qquad f_s = D w.
   ```
   In each Bloch block $`e^{i(\kappa_x x + \kappa_y y + k\xi - \nu s)}`$ ($`\omega = k + \nu`$, $`D_\kappa = D + i\kappa_+`$, $`\mathcal{H}_\kappa = \ker D_\kappa`$, orthogonal projector $`P_\kappa`$, $`A_\kappa = P_\kappa m_3|_{\mathcal{H}_\kappa}`$), for every $`d > 0`$ and real $`\kappa`$ the curvature identity $`D_\kappa D_\kappa^* = -\nabla_\kappa^2 + b > 0`$ forces $`D_\kappa`$ surjective, $`\ker D_\kappa^* = 0`$, smooth right inverse $`U_\kappa = D_\kappa^*(D_\kappa D_\kappa^*)^{-1}`$, and $`\dim_{\mathbb{C}}\mathcal{H}_\kappa = 2d`$. Consequently: (a) every initial pair $`(w(0), f(0))`$ lifts to $`q(s) = U_\kappa f(0) + q_0 + \int_0^s w`$, losing precisely the $`2d`$-dimensional holomorphic kernel $`q_0 \in \mathcal{H}_\kappa`$ at $`\nu = 0`$ ($`\omega = k`$) in every direction; (b) any single-frequency pair with $`\nu \neq 0`$ lifts uniquely to $`q = w/(-i\nu)`$ (non-uniformly as $`\nu \to 0`$); (c) nonzero comoving-stationary pairs ($`\nu = 0`$) exist **if and only if**
   ```math
   w \in \mathcal{H}_\kappa, \qquad (\Omega A_\kappa - k)w = 0, \qquad f = -c(D_\kappa^*)^{-1} C_{\kappa,k}w,
   ```
   forming the exact sheets $`k = \Omega\,\mathrm{eig}\,A_\kappa`$, on which **no bounded field lift exists** because $`q = U_\kappa f + q_0 + s w`$ grows linearly in $`s`$ (a Jordan-type algebraic growth, not exponential instability). At $`\kappa = k = 0`$, the universal pair $`w = a, f = T`$ saturates $`\lvert j\rvert = \mathcal{E}`$ pointwise with zero mean transverse flux and longitudinal mean velocity $`(\int\lvert T\rvert^2 - \int b)/(\int\lvert T\rvert^2 + \int b)`$ (which can vanish while $`q`$ still grows linearly).
3. *(Degenerate baselines.)* At $`\Omega = 0`$ ($`d > 0`$), all $`2d`$ sheets collapse to $`k = 0`$ with positive-weight branch $`f = 0, \nu = -2k`$ ($`\omega = -k`$). For constant $`m`$ ($`d = 0`$), on the central transverse Fourier harmonic $`D_0 = 0`$ admits stationary constant $`f \neq 0`$ pairs with no lift at $`\kappa = 0`$, whereas nonzero transverse frequency $`\kappa`$ restores invertibility on this harmonic with $`h\nu^2 - 2(\Omega m_3 - k)\nu - \lvert\kappa\rvert^2 = 0`$.

**Theorem 2.2 (Long-Wavelength Cell Reduction and Degree-Two Linear-vs.-Quadratic Branch Splitting).**
1. *(First-order slow reduction and strict subluminality.)* For fixed $`m`$ ($`d > 0`$), $`\Omega`$, and torus lattice, as $`(\kappa, k) \to 0`$ with $`\nu \to 0`$, the zero eigenspace of the self-adjoint pair operator is isolated and spanned by $`U_u = (u, f_u)`$ for $`u \in Z = \ker(\Omega A_0) \subset \mathcal{H}_0`$, where $`D^* g_u = 2i\Omega m_3 u`$ and $`f_u = -\bar{a}T u - c g_u`$. Defining Hermitian forms $`M[u] = \|u\|^2 + \|g_u\|^2 + \|T u + a g_u\|^2`$, $`I[u] = \|u\|^2`$, and $`X[u] + i Y[u] = \langle u, g_u\rangle`$, first-order spectral compression gives
   ```math
   \nu M = -2k I + 2\kappa_x X + 2\kappa_y Y, \qquad M\partial_t U + (M - 2I)\partial_z U + 2X\partial_x U + 2Y\partial_y U = 0,
   ```
   with $`O((\lvert\kappa\rvert + \lvert k\rvert)^2)`$ eigenvalue remainder and $`O(\lvert t\rvert\varepsilon^2)`$ weight-norm evolution error for data spectrally supported in an $`\varepsilon`$-ball of the small group (without controlling $`q`$). For every $`\Omega \neq 0`$, the mean flux velocity $`\mathbf{v}(u) = (2X[u], 2Y[u], M[u] - 2I[u])/M[u]`$ obeys $`1 - \lvert\mathbf{v}(u)\rvert^2 = 4(\|u\|^2\|g_u\|^2 - \lvert\langle u, g_u\rangle\rvert^2 + \|u\|^2\|Tu + a g_u\|^2)/M[u]^2 > 0`$ uniformly on the unit sphere of $`Z`$, and the tangent planes to the exact stationary sheets are $`k \in \mathrm{eig}[I^{-1}(\kappa_x X + \kappa_y Y)]`$.
2. *(Degree-two dichotomy and non-uniform quadratic sign reversal.)* On the compact double cover of the $`W`$-sphere given by $`W_\zeta^2 = W^4 - 1`$ (a square flat torus) ($`B = \|a\|^2 = 8\pi`$, $`A(\sigma) = \int \mathrm{sech}^2(\sigma + \log\lvert W\rvert)\,d^2x`$, $`\Omega \neq 0`$):
   - At unit stereographic scale $`\sigma = 0`$, quarter-turn and inversion symmetries force $`Z = \mathrm{span}_{\mathbb{C}}\{a, K\}`$, $`g_a = -\Omega K`$, and $`\langle a, g_K\rangle = 0`$, yielding **two** complex branches with isotropic first-order transverse speed:
     ```math
     \omega_\pm = k\bigl(1 - \mu^{-1} - \eta^{-1}\bigr) \pm \sqrt{k^2\bigl(\mu^{-1} - \eta^{-1}\bigr)^2 + \frac{\Omega^2 A(0)}{B\mu\eta}\lvert\kappa\rvert^2}, \qquad k_*(\kappa) = \pm\tfrac{\lvert\Omega\rvert}{2}\sqrt{A(0)/B}\,\lvert\kappa\rvert + O(\lvert\kappa\rvert^2),
     ```
     where $`\omega_\pm`$ denote the first-order terms, $`\mu = 1 + \Omega^2 A(0)/B`$ and $`\eta = M[K]/A(0) > 1`$.
   - Rescaling $`W \mapsto e^\sigma W`$ on the **same** flat torus gives $`\tau(\sigma) = A'(\sigma)/(2A(\sigma))`$ with a simple zero at $`\sigma = 0`$ and $`A''(0) = -2\int_0^\infty \rho'(t) F'(t)\,dt < 0`$ (where $`F(t) = \mathrm{sech}^2 t`$ and $`\rho(t) = \int_0^{2\pi}\sqrt{2}\,(\cosh 4t - \cos 4\theta)^{-1/2}\,d\theta`$ is the radial torus density; $`\tau'(0) < 0`$). For small $`\sigma \neq 0`$, $`Z`$ collapses to the single direction $`\mathbb{C}a_\sigma`$ (only **one** small complex branch, with zero linear transverse speed), and fourth-order-remainder Schur reduction at fixed small $`\sigma \neq 0`$ followed by $`\kappa \to 0`$ gives the exact quadratic dispersion at $`k = 0`$:
     ```math
     d_2(\sigma) = -\frac{A(0)}{4B\,\tau(\sigma)} + O(1) \quad (\sigma \to 0), \qquad \omega(\kappa, 0) = \frac{2\Omega\,d_2(\sigma)}{\mu_\sigma}\lvert\kappa\rvert^2 + O_{\sigma,\Omega}(\lvert\kappa\rvert^4).
     ```
     For fixed small $`\sigma \neq 0`$ and small $`\kappa \neq 0`$, this branch lifts boundedly in time (with monochromatic lift norm diverging as $`\lvert\kappa\rvert^{-2}`$), reverses sign across $`\sigma = 0`$, and shows that the limits $`\sigma \to 0`$ and $`\kappa \to 0`$ do not commute uniformly; transverse degree $`d = 2`$ alone fixes neither the count nor the leading order of positive-weight branches. $`\square`$

### 2.2 Tier II — Verified Numerical Certificates (Package 454 `raw/data.json`, Tables 1–3)

**100%** of `torus` (`6` rows via pure-stdlib Gauss–Legendre quadrature and AGM $`\mathsf{K}(\mathrm{sech}^2(2t))`$) plus deterministic local current/cone jets and a deterministic `6×6` complex Hermitian `pencil` check are recomputed independently from scratch in pure Python stdlib; the PCG64 `local` (`24` jets) and `pencil` (`6` rows) entries in Tables 1–2 are audited directly against `packet_454/raw/data.json`.

**Table 1 (Package 454 — Local Null-Weight Current Representatives (`raw` vs. `full`) and Finite-Amplitude Cone-Identity Residuals Across `24` Jets (`local`)).**
*Subtraction of the divergence-free spatial area-form triple collapses background residuals from `raw` $`\le 7.481 \times 10^{0}`$ (`7.480866036`) and quadratic-expansion mismatch `old` $`\le 4.703 \times 10^{0}`$ (`4.702172262`) down to `base` $`\le 3.553 \times 10^{-15}`$ and Richardson-extrapolated `extrap` $`\le 9.853 \times 10^{-9}`$ (with `fine < coarse` on every jet). Audit maxima (`packet_454/raw/data.json`): `raw` $`\le 7.481 \times 10^{0}`$, `old` $`\le 4.703 \times 10^{0}`$, `exact` $`\le 2.770 \times 10^{-15}`$, `cone` $`\le 2.310 \times 10^{-14}`$, `base` $`\le 3.553 \times 10^{-15}`$, `extrap` $`\le 9.853 \times 10^{-9}`$.*

| Jet | `raw` | `old` | `base` | `coarse` | `fine` | `extrap` | `cone` | `exact` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0` | `1.626267357` | `1.031625383` | `2.220446049e-16` | `2.404103781e-06` | `6.012126115e-07` | `3.150972989e-10` | `0` | `2.799945758e-16` |
| `1` | `0.7306416079` | `0.9210125354` | `2.220446049e-16` | `6.098557978e-06` | `1.524910961e-06` | `3.619557987e-10` | `0` | `2.367469793e-16` |
| `2` | `1.682538445` | `0.789984947` | `2.220446049e-16` | `2.112300868e-06` | `5.280681232e-07` | `4.096233353e-10` | `4.440892099e-16` | `3.990012226e-16` |
| `3` | `0.8387529697` | `0.8116060147` | `1.665334537e-16` | `0.0007351611828` | `0.0001837829064` | `9.852399785e-09` | `1.421085472e-14` | `1.097024557e-15` |
| `4` | `3.548045149` | `3.569717107` | `4.440892099e-16` | `3.808888785e-06` | `9.522016764e-07` | `6.316045464e-10` | `4.440892099e-16` | `4.786837295e-16` |
| `5` | `4.21169023` | `4.157907277` | `5.551115123e-17` | `6.98375297e-05` | `1.745931683e-05` | `2.639333196e-10` | `3.552713679e-15` | `3.737227948e-16` |
| `6` | `3.397816333` | `1.72281331` | `4.440892099e-16` | `1.565500009e-05` | `3.913892009e-06` | `3.592888209e-10` | `4.440892099e-16` | `4.440892099e-16` |
| `7` | `0.234745325` | `2.497126432` | `1.387778781e-16` | `8.867619833e-06` | `2.216884316e-06` | `2.447984038e-10` | `2.220446049e-15` | `1.265628159e-16` |
| `8` | `3.04710013` | `0.2274110867` | `8.881784197e-16` | `1.114617804e-05` | `2.787253379e-06` | `1.661620244e-09` | `8.881784197e-16` | `1.284724517e-15` |
| `9` | `1.385243262` | `4.702172262` | `4.440892099e-16` | `6.890816927e-05` | `1.722562214e-05` | `1.893569745e-09` | `1.82076576e-14` | `1.881831288e-15` |
| `10` | `0.3078576669` | `1.061651165` | `1.804112415e-16` | `1.559555671e-06` | `3.89956531e-07` | `3.681842609e-10` | `1.110223025e-16` | `4.870390742e-16` |
| `11` | `7.480866036` | `3.773483662` | `3.552713679e-15` | `1.239299e-05` | `3.092096615e-06` | `8.201181512e-09` | `1.33226763e-15` | `1.186554669e-15` |
| `12` | `2.931390861` | `2.138345283` | `0` | `6.331766706e-06` | `1.582898741e-06` | `9.400771828e-11` | `3.330669074e-16` | `6.467155845e-16` |
| `13` | `1.114117851` | `1.466956765` | `2.220446049e-16` | `9.29368228e-07` | `2.324534799e-07` | `2.091530837e-10` | `2.775557562e-17` | `2.883156686e-16` |
| `14` | `2.801799021` | `1.154298223` | `0` | `1.128680377e-06` | `2.821491988e-07` | `4.873408899e-10` | `4.440892099e-16` | `4.105382348e-16` |
| `15` | `1.061513931` | `0.3587344772` | `2.220446049e-16` | `0.0001677329917` | `4.19321775e-05` | `1.427232554e-09` | `2.309263891e-14` | `3.280999062e-16` |
| `16` | `1.184915692` | `0.5351264867` | `1.110223025e-16` | `5.422764678e-06` | `1.355087927e-06` | `8.043237187e-10` | `1.110223025e-16` | `5.866914417e-16` |
| `17` | `4.247277671` | `3.176265973` | `2.775557562e-17` | `2.178190318e-06` | `5.433869146e-07` | `1.547553308e-09` | `1.110223025e-16` | `1.139446085e-15` |
| `18` | `3.889560761` | `2.432699651` | `1.33226763e-15` | `1.027258649e-05` | `2.568804432e-06` | `1.4931123e-09` | `2.220446049e-16` | `2.769739292e-15` |
| `19` | `1.098711951` | `1.566915935` | `3.330669074e-16` | `3.328277751e-05` | `8.320703431e-06` | `7.761026266e-10` | `2.442490654e-15` | `1.159540247e-15` |
| `20` | `0.2380434644` | `0.3596023059` | `1.387778781e-16` | `3.379244278e-07` | `8.453336964e-08` | `8.213550673e-11` | `3.469446952e-18` | `8.168261642e-17` |
| `21` | `1.462202155` | `1.60312222` | `2.220446049e-16` | `6.624932977e-06` | `1.656018808e-06` | `3.398439308e-10` | `4.163336342e-16` | `1.092845085e-16` |
| `22` | `1.804613699` | `1.091595901` | `0` | `6.056375411e-07` | `1.517228575e-07` | `4.179629975e-10` | `0` | `1.105210601e-15` |
| `23` | `4.349186096` | `2.53580236` | `8.881784197e-16` | `7.788908854e-06` | `1.947137343e-06` | `4.226554939e-10` | `8.326672685e-17` | `1.256933154e-15` |

**Table 2 (Package 454 — Finite-Dimensional Hermitian Transport-Pencil Compression and Stationary-Sheet Slope Controls (`pencil`)).**
*Across all three wavevector directions `i = 0, 1, 2`, halving $`t`$ from `0.001` to `0.0005` halves both `speed` and `sheet` errors strictly, confirming $`O(t^2)`$ remainder in the compressed dispersion and exact stationary-root vanishing (`roots`). Audit maxima (`packet_454/raw/data.json`): `matrix base` $`\le 2.221 \times 10^{-16}`$, `matrix form` $`\le 2.237 \times 10^{-16}`$, `matrix roots` $`\le 9.218 \times 10^{-16}`$, `matrix sheet` $`\le 1.674 \times 10^{-4}`$, `matrix speed` $`\le 1.842 \times 10^{-4}`$.*

| Dir $`i`$ | Step $`t`$ | `base` | `form` | `roots` | `speed` | `sheet` |
|---:|---:|---:|---:|---:|---:|---:|
| `0` | `0.001` | `2.220446049e-16` | `6.206335383e-17` | `3.739413292e-16` | `0.0001841453209` | `0.0001673869772` |
| `0` | `0.0005` | `2.220446049e-16` | `6.206335383e-17` | `5.812678897e-16` | `9.205032596e-05` | `8.368034118e-05` |
| `1` | `0.001` | `2.220446049e-16` | `2.236928487e-16` | `9.21788687e-16` | `3.237622338e-05` | `6.505634075e-05` |
| `1` | `0.0005` | `2.220446049e-16` | `2.236928487e-16` | `6.870589167e-16` | `1.619362875e-05` | `3.25290228e-05` |
| `2` | `0.001` | `2.220446049e-16` | `2.221479784e-16` | `7.008511657e-16` | `8.809103485e-05` | `2.316444868e-05` |
| `2` | `0.0005` | `2.220446049e-16` | `2.221479784e-16` | `1.609356083e-16` | `4.402145684e-05` | `1.158121091e-05` |

**Table 3 (Package 454 — Square Degree-Two Torus Integrals, Sign-Reversing Scale Eigenvalue $`\tau(\sigma)`$, and Stationary-Sheet Slope (`torus`)).**
*At $`n = 128`$, $`A(0) = 10.87929159`$, $`A''(0) = -13.69901734 < 0`$, and the leading stationary-sheet slope factor is `0.328965522`, while $`\tau(\sigma)`$ reverses sign strictly (`+0.03146002224` at $`\sigma = -0.05`$ vs. `-0.03146002224` at $`\sigma = +0.05`$, with $`\tau_1 > 0 > \tau_2`$ bounded away from zero). Audit maxima (`packet_454/raw/data.json`): `slope` `0` (exact), `symmetry` $`\le 7.823 \times 10^{-9}`$, `refinement` $`\le 1.565 \times 10^{-8}`$.*

| $`n`$ | Scale $`\sigma`$ | $`A(\sigma)`$ | $`\tau(\sigma)`$ | $`\tau_1`$ | $`\tau_2`$ | $`A''(\sigma)`$ | Slope $`\frac{1}{2}\sqrt{A/(8\pi)}`$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `64` | `-0.05` | `10.86218659` | `0.03146002223` | `0.3679361` | `-0.3234950766` | `-13.60901105` | `0.3287068117` |
| `64` | `0` | `10.87929158` | `1.585818616e-18` | `0.3454668221` | `-0.3454668221` | `-13.69901733` | `0.3289655218` |
| `64` | `0.05` | `10.86218659` | `-0.03146002223` | `0.3234950766` | `-0.3679361` | `-13.60901105` | `0.3287068117` |
| `128` | `-0.05` | `10.8621866` | `0.03146002224` | `0.3679360998` | `-0.3234950764` | `-13.60901107` | `0.3287068118` |
| `128` | `0` | `10.87929159` | `3.984013349e-18` | `0.345466822` | `-0.345466822` | `-13.69901734` | `0.328965522` |
| `128` | `0.05` | `10.8621866` | `-0.03146002224` | `0.3234950764` | `-0.3679360998` | `-13.60901107` | `0.3287068118` |

---

<a id="p455"></a>
## 3. Package 455: Nonlinear Two-Scale Rotating-Cell Dynamics, Rigorous $`O(1/\epsilon)`$ Lifting, and Unique Closed Pendulum Orbit

### 3.1 Tier I — Exact Continuum Theorems (Package 455 `ROOT.md`, `PROJECTION.md`, `CHARGE.md`, `MOTION.md`, `TIME.md`, `REJECTED.md`)

Fix $`\Omega \neq 0`$ and restrict to the exact invariant $`k = 0`$ sector $`N = R_3(\Omega(t - z)) n(t, x, y)`$ over the square degree-two torus $`W_\zeta^2 = W^4 - 1`$ repeated periodically on an $`L \times L`$ super-torus ($`\epsilon = 1/L`$, slow coordinates $`(X, Y, \tau) = \epsilon(x, y, t)`$, $`\partial_\pm = \partial_X \pm i\partial_Y`$). For any current map $`n`$, set $`w = n_t`$, $`f = n_x + i n_y`$, $`D_n = \nabla_x + i\nabla_y`$, and $`\mathcal U = (w,f)`$. In the exact action below $`a=n_x`$, $`T=\Omega(e_3\times n)`$ and $`M=I_2+n_x n_x^\top+n_y n_y^\top-w T^\top-T w^\top-w w^\top`$ in a tangent frame. The expansion uses their background values at $`m`$, with $`A=A(0)`$ and $`B=\|m_x\|^2`$ from §2.

**Theorem 3.1 (Full Nonlinear Two-Scale Projection, Conserved Budgets, and Rigorous $`O(1/\epsilon)`$ Solution Lift).**
1. *(Exact nonlinear defect action and second-order preparation.)* Adding the closed form $`F_{xy}`$ gives exact $`L' = 1 - \sqrt{\det M} + F_{xy} = \mathrm{Re}(\bar{w}T) + \frac{1}{2}(\lvert w\rvert^2 - \lvert f\rvert^2) + \lvert a f - T w - (f^2 + w^2)/2\rvert^2 / (\frac{1}{2}\mathrm{tr}\,M + \sqrt{\det M})`$. Expanding $`n = \exp_m(\epsilon q + \epsilon^2 r + \epsilon^3 b + \dots)`$ with parallel transport to $`m`$ requires at $`O(\epsilon)`$ and $`O(\epsilon^2)`$: $`Dq = 0`$, $`u = q_\tau \in \mathcal{Z} = \mathrm{span}_{\mathbb{C}}\{a, K\}`$, $`U_2 = U_u = (u, f_u)`$, and the non-holomorphic profile compatibility
   ```math
   Dr = f_u - \partial_+ q - \tfrac{1}{2}\bar{a}q^2
   ```
   (always solvable by surjectivity of $`D`$; arbitrary holomorphic starts with free velocity excite fast modes unless $`r`$ is prepared).
2. *(Semilinear two-scale PDE via holomorphic-curve differentiation.)* Decomposing $`q = q_\perp + a P/\sqrt{B} + K Z/\sqrt{A}`$ ($`q_\perp \in \mathcal{H} \ominus \mathcal{Z}, (q_\perp)_\tau = 0`$, $`U = P_\tau, V = Z_\tau, y_0 = \mathrm{Im}\,Z`$), the $`O(\epsilon^3)`$ solvability condition evaluates $`\langle U_d, (\delta_q\mathcal{L})U_u\rangle = 2i\Omega\frac{d}{d\lambda}\big|_0\langle d_\lambda, (m_\lambda)_3 u_\lambda\rangle`$ along any holomorphic curve tangent to $`q`$, yielding $`D_0 = \int(1 - 3m_3^2)(1 - m_3^2) = -\frac{1}{2}A''(0) > 0`$ and the locally well-posed semilinear system
   ```math
   \mu U_\tau = v \partial_+ V, \qquad \eta V_\tau = v \partial_- U - i g y_0 V, \qquad P_\tau = U, \qquad Z_\tau = V,
   ```
   with $`v = \Omega\sqrt{A/B}`$, $`\mu = 1 + v^2`$, $`\eta = \frac{1}{A}\int(h\lvert K\rvert^2 + \lvert f_K\rvert^2/c) > 1`$, and $`g = -\Omega A''(0)/A^{3/2} = 2\Omega D_0/A^{3/2}`$ (sharing the sign of $`\Omega`$). In the cell integrals the coefficient of $`\epsilon^4`$ in the null weight is $`E = \frac{1}{2}(\mu\lvert U\rvert^2 + \eta\lvert V\rvert^2)`$ ($`j_X + i j_Y = -v\bar{V}U`$, $`j_z = E - \lvert U\rvert^2 - \lvert V\rvert^2`$). The axial charge is $`Q_3 = \Omega A + \epsilon^2[\sqrt{A}(\eta\,\mathrm{Re}\,V - \frac{g}{2}y_0^2) + \frac{\Omega}{2}H_A(q_\perp, q_\perp) + \mathrm{Re}\langle g_K, \partial_+ q_\perp\rangle] + O(\epsilon^3)`$, where $`H_A`$ is the Hessian of $`A`$ on the holomorphic family. The coefficient of $`\epsilon^2`$ in transverse momentum is $`-\mu\sqrt{B}\,U + i\Omega\sqrt{A}\,\partial_+ y_0`$. The system has exact pointwise first integrals $`C = \mu U - v\partial_+ Z`$ and $`d = \eta\,\mathrm{Re}\,V - v\,\mathrm{Re}\,\partial_- P - \frac{g}{2}y_0^2`$. Two starts with constant nonzero $`y_*`$ and identical $`q_\perp = 0, P, U, V`$ differing solely by $`Z = \pm i y_*`$ share identical leading $`E, j, Q_3, p_\perp`$ and $`U_u`$, yet have opposite rotational accelerations $`\Delta V_\tau = -2i g y_* V/\eta`$; linearizing around static $`Z = i y_*`$ reproduces the exact singular $`O(1/\sigma)`$ branch of Package `454` at $`\sigma = -\epsilon y_*/\sqrt{A}`$.
3. *(Rigorous $`O(1/\epsilon)`$ existence and error control, `TIME.md`.)* On any fixed smooth interval $`[0, T_*]`$ of the reduced system on the $`L \times L`$ super-torus ($`\epsilon = 1/L`$), iterating the formal expansion cleanly through residual $`O(\epsilon^7)`$ without inverting slow derivatives or dividing by small frequencies, compensating the spatial mixed part by a divergence term to expose symmetric hyperbolicity, and closing the $`H^{s+1}`$ ($`s \ge 7`$) bootstrap ($`S = \sum_{j=0}^{s+1}\|e_j\|_{H^{s+1-j}} = O_{T_*}(\epsilon^4) < \epsilon^3/2`$) proves that prepared exact $`k = 0`$ Cauchy data yield true free PDE solutions satisfying uniformly on $`0 \le t \le T_*/\epsilon`$:
   ```math
   \log_m n = \epsilon q + O(\epsilon^2), \qquad (w, f) = \epsilon^2 U_u + O(\epsilon^3).
   ```
   This does not claim suppression of unprepared fast components or uniform control at $`O(1)`$ map displacements.

**Theorem 3.2 (Oblique Travelling Pendulum Reduction and Unique Leading-Order Closed Orbit).**
For single-argument profiles $`s = \tau - b_X X - b_Y Y`$ with $`q_\perp = 0`$, $`C = 0`$, $`P = -(v/\mu)b_+ Z`$, and $`\eta_b = \eta - v^2\lvert b\rvert^2/\mu \neq 0`$, constant-modulus velocity solutions $`\lvert V\rvert = R > 0`$ ($`V = \delta R e^{i\theta}`$, $`\delta = \mathrm{sign}(g/\eta_b)`$) satisfy the exact pendulum ODE
```math
\theta' = -\frac{g}{\eta_b} y_0, \qquad \theta'' = -\lambda^2\sin\theta, \qquad \lambda^2 = \left\lvert\frac{g}{\eta_b}\right\rvert R, \qquad (\mathrm{Re}\,Z)' = \delta R\cos\theta
```
(on the characteristic $`\eta_b = 0`$, $`y_0 \equiv 0`$ forces real $`V`$; the separatrix $`y_0 = \pm 2\sqrt{\lvert\eta_b\rvert R/\lvert g\rvert}\,\mathrm{sech}(\lambda s)`$ has finite shift $`4\delta R/\lambda`$ relative to its asymptotic straight motion). Across the oscillatory family $`0 < m_* = \sin^2(\theta_{\max}/2) < 1`$, velocity $`(U, V)`$ returns every period $`S = 4\mathsf{K}(m_*)/\lambda`$ with constant $`E`$ and all three averaged fluxes, whereas the cycle-averaged drift $`\langle V\rangle_s = \delta R(2\mathsf{E}(m_*)/\mathsf{K}(m_*) - 1)`$ vanishes — closing both $`Z`$ and $`P`$ in the profile variable — **if and only if**
```math
2\mathsf{E}(m_*) = \mathsf{K}(m_*),
```
which has a **unique** root $`m_* \in (0, 1)`$ (rotational orbits above the separatrix have strictly negative mean $`\cos\theta`$ and never close). For the closed orbit require $`b/S`$ to belong to the reciprocal lattice of the slow torus (cycles per unit length), so the profile is spatially periodic. A drifting oblique profile cannot simply be glued on this torus. By Theorem 3.1(3), prepared exact data for the compatible closed orbit return in corotated axes after $`t = S/\epsilon`$ within $`O(\epsilon^2)`$ in $`n`$ (at $`O(\epsilon)`$ amplitude) and $`O(\epsilon^3)`$ in $`(w, f)`$ (with laboratory rotation $`\Omega S/\epsilon`$); neither dynamical attraction to $`m_*`$ nor exact eternal PDE periodicity is asserted. $`\square`$

### 3.2 Tier II — Verified Numerical Certificates (Package 455 `raw/data.json`, Tables 4–6)

**100%** of `torus` (`2` rows), **100%** of `m0` (`0.826114766`), and **100%** of `motions` (all `12` complex ODE orbits via pure-stdlib RK4), together with deterministic covariant-jet `local` checks, are recomputed independently from scratch in pure Python stdlib; the PCG64 `20`-jet `local` table is audited directly against `packet_455/raw/data.json`.

**Table 4 (Package 455 — Covariant Local Jet Verification of the Rotating-Frame Defect Equation, Canonical Momentum, and Transverse Momentum (`local`)).**
*Halving the finite-difference step cuts error by `ratio` $`\le 2.500 \times 10^{-1}`$ (`0.2499982416`), while omitting the explicit rotation term drives `omit` above `0.1` (up to `1.016180595`). Audit maxima (`packet_455/raw/data.json`): `base` $`\le 1.145 \times 10^{-16}`$, `eq` $`\le 3.411 \times 10^{-11}`$, `pi` $`\le 9.432 \times 10^{-12}`$, `p` $`\le 4.514 \times 10^{-12}`$, `ratio` $`\le 2.500 \times 10^{-1}`$.*

| Jet | `base` | `coarse` | `fine` | `eq` | `pi` | `p` | `omit` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `0` | `5.551115123e-17` | `6.937364664e-06` | `1.734336112e-06` | `6.987169129e-12` | `1.337260499e-12` | `6.407104866e-13` | `0.1908390209` |
| `1` | `0` | `8.451266697e-07` | `2.112814435e-07` | `4.267080533e-13` | `2.46748023e-13` | `8.333664617e-14` | `0.2647430646` |
| `2` | `1.387778781e-17` | `1.44606888e-06` | `3.615173559e-07` | `2.532697111e-13` | `7.762292346e-14` | `4.917235305e-14` | `0.3544034173` |
| `3` | `5.551115123e-17` | `1.922602634e-06` | `4.806502326e-07` | `6.375909344e-13` | `4.460701627e-13` | `2.129408051e-13` | `0.1907677989` |
| `4` | `0` | `1.086995421e-06` | `2.717486765e-07` | `2.418317803e-13` | `8.118845095e-14` | `5.157849318e-14` | `0.001551772585` |
| `5` | `6.938893904e-18` | `2.912405289e-06` | `7.281001436e-07` | `1.57240829e-12` | `1.733394035e-12` | `4.193040387e-13` | `0.2463226628` |
| `6` | `0` | `1.066678513e-06` | `2.666694047e-07` | `3.03747041e-13` | `5.718090662e-14` | `4.292969335e-14` | `0.2408641517` |
| `7` | `1.110223025e-16` | `2.02032643e-06` | `5.050814235e-07` | `9.202075218e-13` | `2.685321804e-13` | `1.606629283e-13` | `0.2949801197` |
| `8` | `5.551115123e-17` | `2.512479946e-06` | `6.281181672e-07` | `3.920489794e-12` | `2.429433352e-12` | `2.090382302e-12` | `1.016180595` |
| `9` | `0` | `1.278043529e-06` | `3.195102512e-07` | `1.067264271e-12` | `2.434335588e-13` | `1.404201725e-13` | `0.06776168168` |
| `10` | `0` | `7.97739898e-07` | `1.994348288e-07` | `1.950601903e-13` | `2.33409044e-14` | `1.201152799e-14` | `0.01084475453` |
| `11` | `1.387778781e-17` | `1.448264804e-05` | `3.620636544e-06` | `3.41099509e-11` | `9.431887902e-12` | `4.513575085e-12` | `0.1017653871` |
| `12` | `2.602085214e-18` | `7.963281187e-06` | `1.990813292e-06` | `9.696739712e-12` | `6.067135937e-13` | `4.276289456e-13` | `0.7613786808` |
| `13` | `1.110223025e-16` | `4.467284727e-06` | `1.116822294e-06` | `1.523286375e-12` | `1.027037461e-13` | `4.743674727e-14` | `0.4208923376` |
| `14` | `0` | `2.437803259e-06` | `6.09449794e-07` | `2.535935138e-12` | `1.305203969e-12` | `1.373339941e-12` | `0.05969675605` |
| `15` | `1.344410694e-17` | `9.219174339e-06` | `2.304786102e-06` | `1.020517272e-11` | `2.646724098e-12` | `4.387871505e-13` | `0.6389383345` |
| `16` | `1.1443917e-16` | `2.917104533e-06` | `7.292756361e-07` | `1.140798393e-12` | `4.292990124e-13` | `4.972038342e-13` | `0.2156537626` |
| `17` | `2.775557562e-17` | `3.644736293e-06` | `9.111829821e-07` | `1.57925596e-12` | `8.123445545e-13` | `1.298199634e-12` | `0.02957308494` |
| `18` | `2.775557562e-17` | `2.352947e-06` | `5.882350571e-07` | `3.341141953e-12` | `2.26034245e-12` | `1.393961754e-12` | `0.5173061522` |
| `19` | `1.387778781e-17` | `2.077182673e-07` | `5.19295439e-08` | `5.460234968e-14` | `9.878316691e-15` | `3.185745263e-14` | `0.004832687916` |

**Table 5 (Package 455 — Degree-Two Nonlinear Coupling Integral $`D_0 = -\frac{1}{2}A''(0)`$ and Package `454` Singular-Branch Cross-Check (`torus`)).**
*Refining from $`n = 64`$ to $`n = 128`$ confirms $`A(0) = 10.87929159`$ and $`D_0 = 6.849508671 > 0`$, matching both $`A''(0) = -2D_0`$ and the singular $`O(1/\sigma)`$ branch of Package `454`. Audit maxima (`packet_455/raw/data.json`): `change A` $`\le 7.823 \times 10^{-9}`$, `change D` $`\le 7.823 \times 10^{-9}`$, `second` $`\le 6.115 \times 10^{-9}`$, `match` $`\le 8.090 \times 10^{-10}`$.*

| $`n`$ | $`A(0)`$ | $`D_0`$ | $`A''(0)`$ | $`\lvert A'' + 2D_0\rvert`$ | Match Err |
|---:|---:|---:|---:|---:|---:|
| `64` | `10.87929158` | `6.849508663` | `-13.69901732` | `6.11419182e-09` | `8.089022785e-10` |
| `128` | `10.87929159` | `6.849508671` | `-13.69901734` | `5.961860339e-09` | `7.887499542e-10` |

**Table 6 (Package 455 — Direct Complex ODE Integration of the Reduced Pendulum Family Across All Four $`(\Omega, \eta_b)`$ Sign Quadrants Around $`m_* = 0.826114766`$ (`motions`)).**
*In every quadrant ($`\eta`$ varied as an identity parameter, not computed for a specific cell), $`m_* = 0.826114766`$ achieves zero drift to $`\le 4.991 \times 10^{-14}`$, while $`m_* \mp 0.03`$ gives opposite nonzero drifts $`\pm 0.0364203217`$ and $`\mp 0.03900921355`$ (sign-matched to $`\delta`$). Audit maxima (`packet_455/raw/data.json`): `energy` $`\le 9.131 \times 10^{-12}`$, `speed` $`\le 8.194 \times 10^{-13}`$, `first` $`\le 1.800 \times 10^{-12}`$, `error` $`\le 4.592 \times 10^{-12}`$, `rate` $`\le 4.991 \times 10^{-14}`$.*

| $`m_*`$ | $`\Omega`$ | $`\eta`$ | $`\eta_b`$ | $`\delta`$ | Period $`S`$ | `speed` | `energy` | `first` | Formula `drift` | Observed | `error` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.796114766` | `-0.86` | `1.4` | `-0.966` | `1` | `18.18132339` | `5.838009748e-13` | `6.535327834e-12` | `7.505107646e-13` | `0.0364203217` | `0.0364203217` | `3.033763661e-12` |
| `0.826114766` | `-0.86` | `1.4` | `-0.966` | `1` | `18.76822848` | `6.301302089e-13` | `6.567080213e-12` | `8.501532811e-13` | `7.993605777e-16` | `4.218151351e-14` | `3.195565462e-12` |
| `0.856114766` | `-0.86` | `1.4` | `-0.966` | `1` | `19.47339012` | `6.892277463e-13` | `3.007372129e-12` | `1.298294805e-12` | `-0.03900921355` | `-0.03900921355` | `3.29426605e-12` |
| `0.796114766` | `-0.86` | `1.4` | `0.896` | `-1` | `17.51019301` | `4.578359053e-13` | `3.665900916e-12` | `9.022782521e-13` | `-0.0364203217` | `-0.0364203217` | `2.319769449e-12` |
| `0.826114766` | `-0.86` | `1.4` | `0.896` | `-1` | `18.07543357` | `4.982942188e-13` | `2.961908496e-12` | `8.787970351e-13` | `-7.993605777e-16` | `-4.450325126e-14` | `2.43137004e-12` |
| `0.856114766` | `-0.86` | `1.4` | `0.896` | `-1` | `18.75456546` | `5.436853744e-13` | `3.504196933e-12` | `8.6552987e-13` | `0.03900921355` | `0.03900921355` | `2.50321734e-12` |
| `0.796114766` | `0.93` | `2.1` | `-1.449` | `-1` | `21.41306684` | `6.926340371e-13` | `8.951062114e-12` | `1.366795566e-12` | `-0.0364203217` | `-0.0364203217` | `4.26483242e-12` |
| `0.826114766` | `0.93` | `2.1` | `-1.449` | `-1` | `22.10429473` | `7.488386918e-13` | `9.130918244e-12` | `1.445288333e-12` | `-7.993605777e-16` | `-4.154616745e-14` | `4.456286245e-12` |
| `0.856114766` | `0.93` | `2.1` | `-1.449` | `-1` | `22.93479937` | `8.19367195e-13` | `6.989964163e-12` | `1.799005389e-12` | `0.03900921355` | `0.03900921355` | `4.591473456e-12` |
| `0.796114766` | `0.93` | `2.1` | `1.344` | `1` | `20.62264255` | `4.511086304e-13` | `4.994227254e-12` | `1.151745366e-12` | `0.0364203217` | `0.0364203217` | `2.694360989e-12` |
| `0.826114766` | `0.93` | `2.1` | `1.344` | `1` | `21.28835503` | `4.887157996e-13` | `4.506395257e-12` | `1.137423489e-12` | `7.993605777e-16` | `4.361443213e-14` | `2.814829679e-12` |
| `0.856114766` | `0.93` | `2.1` | `1.344` | `1` | `22.0882031` | `5.350293654e-13` | `5.644928969e-12` | `1.164290886e-12` | `-0.03900921355` | `-0.03900921355` | `2.892118525e-12` |

---

<a id="p456"></a>
## 4. Package 456: Inward-Cone Transport, Radial Finite-Life Obstruction, and Smooth Spherical/Toroidal Opening

### 4.1 Tier I — Exact Continuum Theorems (Package 456 `LAW.md`, `RADIAL.md`, `SPHERE.md`, `PASS.md`, `REJECTED.md`)

On smooth $`D > 0`$ solutions on open $`\mathbb{R}^{1,3}`$, the principal equation $`g^{\mu\nu}Q_{\mu\nu} = 0`$ ($`Q_{\mu\nu} = \nabla_\mu N_\nu`$) gives a common causal speed ellipsoid $`\lvert v\rvert^2 + \lvert V + Bv\rvert^2 = 1`$ for both tangent polarizations. Here $`B=d_x N`$. Across a fixed smooth surface $`\Sigma`$ with outer unit normal $`n`$, set $`p = Bn`$, $`A = B|_{T\Sigma}`$, $`S = I_2 + AA^\top`$, $`h = I_2 + A^\top A`$, $`s = V^\top S^{-1}V`$, $`\beta = V^\top S^{-1}p`$, $`H = 1 + p^\top S^{-1}p`$, $`\delta = \sqrt{\beta^2 + H(1 - s)}`$, $`c_\pm = (-\beta \pm \delta)/H`$, $`u(c) = -A^\top S^{-1}(V + cp)`$, $`v_\pm = c_\pm n + u(c_\pm)`$, $`B_+ = V + B v_+`$, and $`\mathcal{T} = h^{AB}Q(e_A, e_B)`$.

**Theorem 4.1 (Exact Cone Transport Law, Inward Work-Flux Floor, and General Radial Trapping Obstruction).**
1. *(Trapping criterion, inward-edge transport, and work-duration floor.)* Pointwise on $`D > 0`$, $`D = (\det h)\delta^2`$ and $`c_+ < 0 \iff s > 1, \beta > 0`$ (so $`\lvert V\rvert > 1`$ alone is insufficient for trapping). Along the inward cone edge $`v_-`$ (with second fundamental form $`\mathrm{II}(u, v) = u\cdot\nabla_v n`$, positive for a sphere), normal second derivatives cancel identically:
   ```math
   (\partial_t + v_-\cdot\nabla)c_+ = \mathrm{II}\bigl(u(c_+), u(c_-)\bigr) - \frac{\delta}{H}\,B_+\cdot\mathcal{T}, \qquad j_n = -p\cdot\Pi = -\frac{\sqrt{D}\,\beta}{\delta^2}.
   ```
   At opening ($`s = 1, \beta > 0, c_+ = 0`$), $`j_n = -\sqrt{\det h} \le -1`$ remains strictly inward; hence as long as $`c_+ \le 0`$ holds everywhere on a fixed closed surface $`\Sigma`$, work enters at rate at least $`\int_\Sigma \sqrt{\det h}\,dS \ge \lvert\Sigma\rvert`$, bounding continuous trapping duration by initial exterior work divided by $`\lvert\Sigma\rvert`$.
2. *(General radial finite-life obstruction vs. fixed-radius local opening, `RADIAL.md`.)* For any radially symmetric $`S^2`$ map $`N(t, r)`$ (dropping the great-circle restriction of Paper CIV, Packages `422–423`), $`u(c_\pm) = 0`$ and $`\mathcal{T} = 2p/r`$ give
   ```math
   (\partial_t + c_-\partial_r)c_+ = -\frac{2\delta(\delta - c_+)}{rH}\qquad (r>0).
   ```
   The right-hand side is strictly negative on $`c_+\le 0`$ because $`\delta>0`$. It vanishes on a constant map. Consequently, if $`c_+(0, R) = -b < 0`$, then $`c_+ \le -b`$ and $`r' = c_- < -b`$ persist along the inward characteristic until reaching the origin ($`p = 0, \lvert V\rvert < 1, c_+ > 0`$), proving that **no smooth $`D > 0`$ solution exists up to $`t = R/b`$** (and even $`c_+(0, R) = 0`$ immediately forces strict trapping and finite lifetime), with at least one strictly trapped sphere present on every subsequent smooth slice. Nevertheless, a single fixed radius can open smoothly: setting $`p = 1, V = 1 + \ell - 2(r - 1)`$ near $`r = 1`$ (smoothly cut off) gives $`c_+(t, 1) = -\ell + t + O((\ell + t)^2)`$, opening $`r = 1`$ by $`t = 2\ell`$ while a smaller sphere $`r = 1 - 2\ell + O(\ell^2)`$ closes more strongly.

**Theorem 4.2 (Smooth Trap-Eliminating Spherical Opening and Toroidal Ray Turnaround Without Leaving $`D > 0`$ ).**
1. *(Spherical angular release eliminating all closed trapped surfaces, `SPHERE.md`.)* Fix small $`a > 0`$ and $`0 < P < 1/2`$. Using the two-component complex potential $`F(\sigma)`$ ($`\sigma = x_3/r`$) satisfying $`\Delta_{S^2} F = -b(\sigma) = -e^{i\pi\sigma}`$ ($`\lvert b\rvert \equiv 1`$, impossible for a single real scalar), construct smooth compact-support Cauchy data on a collar of $`r = 1`$ with $`N = \exp_{\mathrm{north}}(a F)`$ on $`r = 1`$, radial geodesic slope $`p = a P e`$ ($`e`$ parallel-transported $`b`$), and $`V = (1 + \ell)\chi(r)e/\sqrt{e^\top S^{-1}e}`$ ($`0 \le \chi \le 1`$, unique maximum $`1`$ at $`r = 1`$). At $`\ell = 0`$, $`D > 0`$ globally and $`\nabla c_+ = 0`$ on $`r = 1`$, yielding uniformly on $`S^2`$:
   ```math
   \partial_t c_+ = a^2\bigl(\lvert(dF)^\top b\rvert^2 + P(1 - 2P)\bigr) + O(a^4) > 0.
   ```
   For sufficiently small $`\ell > 0`$ (chosen after $`a`$), $`r = 1`$ starts strictly trapped yet by $`t = C_a \ell`$ satisfies $`c_+(t, x) > 0`$ for **every** radial normal on an open time interval — excluding **every** smooth closed trapped surface of any shape on that slice (via its farthest point from the origin).
2. *(Non-small-$`D`$ toroidal opening with $`\lvert V\rvert < 1`$ everywhere and true null-ray outward crossing, `PASS.md`.)* Around the torus $`\rho = 3 + r\cos\theta, z = r\sin\theta`$, setting $`N = (\sin f\cos k\varphi, \sin f\sin k\varphi, \cos f)`$, $`f = \pi/4 + p(r - 1)`$, $`f_t = (1 + \ell)\chi(r)`$ with $`p = 1/8, k = 4`$ (smoothly cut off outside the collar) maintains $`D \ge p^2/2`$ globally for small $`\ell \ge 0`$. At $`r = 1, \ell = 0`$, the parallel-curvature contribution yields
   ```math
   \mathcal{T}\cdot e_f = p\left(1 + \frac{\cos\theta/\rho}{1 + 8/\rho^2}\right) - \frac{8}{\rho^2 + 8} \le \frac{3}{2}p - \frac{1}{3} < 0, \qquad d(\theta) := \partial_t c_+ = -\frac{p}{1 + p^2}\mathcal{T}\cdot e_f > 0, \qquad \partial_t\lvert V\rvert = -p\,d(\theta) < 0.
   ```
   Indeed, $`d=(8/65)[(9+3\rho/8)/(\rho^2+8)-1/4]`$ decreases on $`2\le\rho\le4`$ since the derivative has the sign of $`3-18\rho-3\rho^2/8`$. Thus $`d(\theta)=3/130`$ at $`\rho=4`$ and $`d(\theta)=9/130`$ at $`\rho=2`$. Hence for small $`\ell > 0`$, $`\lvert V(t, x)\rvert < 1`$ holds **everywhere** on $`C\ell \le t \le t_0`$ (two-sided signal access across every normal, stable to small smooth perturbations without axisymmetry). Moreover, any true future null geodesic of $`g`$ starting inside $`r = 1`$ at depth $`L\ell^2`$ ($`L > 0`$) with initial speed $`v_+`$ obeys
   ```math
   r(\lambda\ell) - 1 = \ell^2\bigl(-L - \lambda/p + \tfrac{1}{2}d(\theta)\lambda^2\bigr) + O(\ell^3),
   ```
   turning from inward to outward and crossing $`r = 1`$ smoothly while $`D > 0`$ (even though work flux $`j_n < 0`$ remains strictly inward; no deep-interior escape or global regularity is claimed). $`\square`$

### 4.2 Tier II — Verified Numerical Certificates (Package 456 `raw/data.json`, Tables 7–9)

**100%** of `radial` (`0` exact), **100%** of `sphere` (all `75` rows across `a = 0.1, 0.05, 0.025` and `25` latitudes), and **100%** of `torus` (all `22` rows), plus deterministic inverse-metric `jets` controls, are recomputed independently from scratch in pure Python stdlib; the PCG64 `24`-jet `jets` ensemble in Table 7 is audited directly against `packet_456/raw/data.json`.

**Table 7 (Package 456 — Inverse-Metric Verification of Cone Speeds, Work Flux, and Transport Law Across $`s \in \{0.8, 1, 1.1\}`$ (`jets`, `radial`)).**
*All `8` jets per $`s`$ match the sign criterion ($`c_+ > 0`$ for $`s = 0.8`$, $`c_+ = 0`$ for $`s = 1`$, $`c_+ < 0`$ for $`s = 1.1`$, $`c_- < 0`$ everywhere), while omitting the curvature term drives `omit` up to `0.1870893915`; the separate radial counter-probe confirms $`\partial_t c_+ = 1, c_+ = 0, c_- = -1`$ with `radial` `0` (exact). Audit maxima (`packet_456/raw/data.json`): `matrices` $`\le 2.665 \times 10^{-15}`$, `transport` $`\le 1.288 \times 10^{-12}`$, `radial` `0` (exact).*

| $`s`$ | Count | Min $`c_+`$ | Max $`c_+`$ | Max $`c_-`$ | Max `algebra` | Max `fine` | Max `error` | Max `omit` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.8` | `8` | `0.1363622987` | `0.1715628893` | `-0.9108351604` | `8.881784197e-16` | `1.345758628e-08` | `1.287137064e-12` | `0.12490721` |
| `1` | `8` | `0` | `0` | `-0.8845704679` | `2.664535259e-15` | `6.601935804e-09` | `1.264821581e-12` | `0.0942490772` |
| `1.1` | `8` | `-0.07405606273` | `-0.06216472581` | `-0.8898992171` | `2.220446049e-15` | `4.968788122e-09` | `9.468120732e-13` | `0.1870893915` |

**Table 8 (Package 456 — Two-Component Spherical Opening Coefficient Across $`a \in \{0.1, 0.05, 0.025\}`$ at Key Latitudes Including Both Poles (`sphere`)).**
*All `75` archived latitude evaluations ($`25`$ per $`a`$, including $`\sigma = \pm 1`$) remain strictly positive (minimum `leading = 0.125` at poles and equator; maximum `0.2682935683` at $`\sigma = \pm 7/12`$; peak $`O(a^2)`$ error at $`\sigma = \pm 5/12`$), and halving $`a`$ quarters the error cleanly (`ratio 0.05 = 0.2507817242`, `ratio 0.025 = 0.250195522`). Audit maxima (`packet_456/raw/data.json`): `geometry` $`\le 7.491 \times 10^{-12}`$, `sphere 0.1` $`\le 1.428 \times 10^{-3}`$, `sphere 0.05` $`\le 3.581 \times 10^{-4}`$, `ratio 0.05` $`\le 2.508 \times 10^{-1}`$, `sphere 0.025` $`\le 8.958 \times 10^{-5}`$, `ratio 0.025` $`\le 2.502 \times 10^{-1}`$.*

| $`a`$ | Latitude $`\sigma`$ | Leading Coeff. | Scaled $`a^{-2}\partial_t c_+`$ | `error` | `zero` |
|---:|---:|---:|---:|---:|---:|
| `0.1` | `-1` | `0.125` | `0.1248592566` | `0.0001407433833` | `1.776356839e-13` |
| `0.1` | `-0.5833333333` | `0.2682935683` | `0.2671101514` | `0.001183416852` | `7.358954081e-14` |
| `0.1` | `-0.4166666667` | `0.2393940251` | `0.2379663903` | `0.001427634853` | `2.159852751e-13` |
| `0.1` | `0` | `0.125` | `0.124165555` | `0.0008344449861` | `2.421504992e-32` |
| `0.1` | `1` | `0.125` | `0.1248592566` | `0.0001407433833` | `1.776356839e-13` |
| `0.05` | `-1` | `0.125` | `0.124964796` | `3.520399928e-05` | `1.084202172e-19` |
| `0.05` | `-0.5833333333` | `0.2682935683` | `0.2679969783` | `0.000296590017` | `5.311389586e-13` |
| `0.05` | `-0.4166666667` | `0.2393940251` | `0.2390360004` | `0.0003580247299` | `2.015781803e-12` |
| `0.05` | `0` | `0.125` | `0.1247907165` | `0.0002092834765` | `2.428858034e-32` |
| `0.05` | `1` | `0.125` | `0.124964796` | `3.520399928e-05` | `1.084202172e-19` |
| `0.025` | `-1` | `0.125` | `0.1249911979` | `8.802135082e-06` | `5.684341886e-12` |
| `0.025` | `-0.5833333333` | `0.2682935683` | `0.2682193747` | `7.419362497e-05` | `2.846038181e-12` |
| `0.025` | `-0.4166666667` | `0.2393940251` | `0.2393044489` | `8.957618419e-05` | `3.030046281e-12` |
| `0.025` | `0` | `0.125` | `0.124947637` | `5.23630445e-05` | `2.430703277e-32` |
| `0.025` | `1` | `0.125` | `0.1249911979` | `8.802135082e-06` | `5.684341886e-12` |

**Table 9 (Package 456 — Toroidal Opening Rate $`d(\theta)`$, Speed Deceleration $`\partial_t\lvert V\rvert`$, and Strictly Inward Work Flux $`j_n`$ at $`k = 0`$ vs. $`k = 4`$ (`torus`)).**
*At $`k = 4`$, $`d(\theta)`$ stays strictly positive across all `11` radii ($`3/130 \le d \le 9/130`$, with negative initial time derivative of the speed), whereas $`k = 0`$ flips both signs strictly; in both cases work flux $`j_n = -\sqrt{1 + k^2/(2\rho^2)} \le -1`$ remains strictly inward. Audit maximum (`packet_456/raw/data.json`): `torus` $`\le 4.441 \times 10^{-16}`$.*

| $`k`$ | $`\rho`$ | $`d(\theta) = \partial_t c_+`$ | Accel. $`\partial_t\lvert V\rvert`$ | Flux $`j_n`$ | `error` |
|---:|---:|---:|---:|---:|---:|
| `0` | `2` | `-0.007692307692` | `0.0009615384615` | `-1.0000000000` | `2.220446049e-16` |
| `0` | `2.2` | `-0.00979020979` | `0.001223776224` | `-1.0000000000` | `2.220446049e-16` |
| `0` | `2.4` | `-0.01153846154` | `0.001442307692` | `-1.0000000000` | `2.220446049e-16` |
| `0` | `2.6` | `-0.01301775148` | `0.001627218935` | `-1.0000000000` | `2.220446049e-16` |
| `0` | `2.8` | `-0.01428571429` | `0.001785714286` | `-1.0000000000` | `2.220446049e-16` |
| `0` | `3` | `-0.01538461538` | `0.001923076923` | `-1.0000000000` | `2.220446049e-16` |
| `0` | `3.2` | `-0.01634615385` | `0.002043269231` | `-1.0000000000` | `2.220446049e-16` |
| `0` | `3.4` | `-0.01719457014` | `0.002149321267` | `-1.0000000000` | `2.220446049e-16` |
| `0` | `3.6` | `-0.01794871795` | `0.002243589744` | `-1.0000000000` | `2.220446049e-16` |
| `0` | `3.8` | `-0.01862348178` | `0.002327935223` | `-1.0000000000` | `2.220446049e-16` |
| `0` | `4` | `-0.01923076923` | `0.002403846154` | `-1.0000000000` | `2.220446049e-16` |
| `4` | `2` | `0.06923076923` | `-0.008653846154` | `-1.732050808` | `4.440892099e-16` |
| `4` | `2.2` | `0.06340762042` | `-0.007925952552` | `-1.628770261` | `2.220446049e-16` |
| `4` | `2.4` | `0.05778175313` | `-0.007222719141` | `-1.545603083` | `4.440892099e-16` |
| `4` | `2.6` | `0.05240775485` | `-0.006550969356` | `-1.477644055` | `2.220446049e-16` |
| `4` | `2.8` | `0.04731934732` | `-0.005914918415` | `-1.421410624` | `6.938893904e-18` |
| `4` | `3` | `0.04253393665` | `-0.005316742081` | `-1.374368542` | `2.220446049e-16` |
| `4` | `3.2` | `0.03805668016` | `-0.00475708502` | `-1.334634782` | `2.220446049e-16` |
| `4` | `3.4` | `0.0338839075` | `-0.004235488438` | `-1.300784964` | `2.220446049e-16` |
| `4` | `3.6` | `0.03000587199` | `-0.003750733999` | `-1.271724794` | `4.440892099e-16` |
| `4` | `3.8` | `0.02640888523` | `-0.003301110654` | `-1.24660203` | `2.220446049e-16` |
| `4` | `4` | `0.02307692308` | `-0.002884615385` | `-1.224744871` | `4.440892099e-16` |

---

<a id="p457"></a>
## 5. Package 457: Planar Great-Circle Probe Recovery, Single-Probe $`2\pi\mathbb{Z}`$ Ambiguity, and Noise/Sign-Hiding Obstructions

### 5.1 Tier I — Exact Continuum Theorems (Package 457 `MEET.md`, `READ.md`, `NOISE.md`, `HIDE.md`, `REJECTED.md`)

In planar geometry along $`x`$ (Paper CII, Packages `409`, `411`), an unknown smooth incoming wave tracing a curve $`\gamma(u) \subset S^2`$ of finite length $`L`$ starting at known $`n \in S^2`$ carries incoming internal vector $`Q = \int \gamma \times d\gamma = \int N \times \Pi\,dx`$ (per unit transverse area). A counter-propagating probe enters along a great circle $`n\cos F(v) + e\sin F(v)`$ ($`e \perp n, \lvert e\rvert = 1, h = n \times e`$), and ONLY its outgoing curve $`P_e(F)`$ on a nonzero initial interval $`0 \le F \le T`$ is measured in common axes, with signed, unwrapped probe angle and the same incoming curve for all trials.

**Theorem 5.1 (Direct Model-Free Series Recovery From Outgoing Probes and Exact $`2\pi\mathbb{Z}`$ Single-Probe Ambiguity).**
1. *(Conformal realization and Lax-pair series recovery.)* Stretching input profiles so $`A' = \sqrt{1 - 4\lvert\gamma'\rvert^2} > 0`$ and $`B' = \sqrt{1 - 4(F')^2} > 0`$ yields a smooth $`D > 0`$ solution of $`\mathcal{L}_0`$ via $`t = (u + v)/2, x = (B(v) - A(u))/2`$, $`N_{uv} = -(N_u\cdot N_v)N`$. Parametrizing by $`(u, F)`$ with moving frame $`R = (N, E, H)`$ ($`E = N_F, H = N \times E, N_u = aE + bH`$) gives $`a_F = \kappa b, b_F = -\kappa a, \kappa(u, F) = \int_0^u b(s, F)\,ds`$, which is the compatibility condition of the spectral Lax pair $`M_u = M\lambda W, M_F = M(\kappa_o X + Z/\lambda) - (Z/\lambda)M`$ ($`W = [a e_3 - b e_2], R_o = R_i M(F, 1)`$), where $`[v]w=v\times w`$, $`X=[e_1]`$, $`Z=[e_3]`$, and $`M(F, \lambda)`$ is entire in $`\lambda`$ of exponential type $`\le L`$ and $`[Q] = R_i(0) M_\lambda(0, 1) M(0, 1)^{-1} R_i(0)^\top`$. Setting $`H_o = P_e \times P_e'`$ and $`Y(F, \lambda) = R_o(F) M(F, \lambda)^{-1} e_3 = \sum_{j \ge 0} Y_j(F)\lambda^j`$ yields the parameter-free recursion using **only** $`P_e`$ ($`Y_0 = H_o`$):
   ```math
   Y_{j+1}^{\perp H_o} = Y_j^{\perp H_o} + H_o \times \partial_F Y_j, \qquad H_o\cdot Y_{j+1} = -\tfrac{1}{2}\sum_{l=1}^j Y_l\cdot Y_{j+1-l},
   ```
   ```math
   h \times Q = \sum_{j=1}^\infty j Y_j(0), \qquad Q - (Q\cdot h)h = -h \times \sum_{j=1}^\infty j Y_j(0).
   ```
   The series converges absolutely for every finite $`L`$, recovering the full 2D projection perpendicular to the **input** normal $`h`$ (including $`n\cdot Q`$) from one probe and the complete oriented vector $`Q`$ from any two nonparallel probes $`h_1 \nparallel h_2`$ via inversion of $`2I - h_1 h_1^\top - h_2 h_2^\top`$ (minimum eigenvalue $`1 - \lvert h_1\cdot h_2\rvert`$).
2. *(Exact single-probe ambiguity and sharp length threshold $`\pi`$.)* If two finite-length inputs produce identical outgoing curves $`P_e(F)`$ on $`[0, T]`$, then $`C(\lambda) = M^{(1)}(0, \lambda) M^{(2)}(0, \lambda)^{-1}`$ is an entire rotation around $`e_3`$ with $`C(0) = C(1) = I`$ and exponential-type growth $`\le L_1 + L_2`$, forcing $`C(\lambda) = \exp(2\pi l\lambda Z)`$ and hence
   ```math
   Q^{(1)} - Q^{(2)} = 2\pi l h \qquad (l \in \mathbb{Z}),
   ```
   realized verbatim by prepending $`l`$ full turns along the probe great circle. Thus a single probe determines $`Q`$ uniquely whenever $`L \le L_* < \pi`$, and the threshold $`\pi`$ is sharp (opposite semicircles yield identical probe outputs with $`Q = \pm \pi h`$). Under any number of probes, exact backtracking segments vanish in $`M(\lambda)`$ identically, so the curve shape and length $`L`$ are never uniquely determined.

**Theorem 5.2 (Finite-Noise Constructive Recovery at Capped Length vs. Ill-Conditioning and Unrestricted-Length Sign Hiding).**
1. *(Constructive finite-sample recovery for $`L \le L_*`$, `NOISE.md`.)* Under a known cap $`L \le L_*`$ and uniform vector measurement error $`\le \delta`$ on $`[0, T]`$, truncating the series at order $`J`$ incurs tail error $`\le B_J = L_*\sum_{l \ge J} L_*^l/l!`$ (bounded by $`L_*^{J+1}/[J!(1 - L_*/(J + 1))]`$ for $`J + 1 > L_*`$), while all outgoing derivatives satisfy the $`\gamma`$-independent majorant $`\sup_{[0, T]}\lvert P_e^{(j)}\rvert \le M_j = j!\sum_{l=0}^j L_*^{j-l}/l!`$. Evaluating forward differences on $`J + 2`$ points of spacing $`h`$ ($`(J + 1)h \le T`$) with derivative radius $`d_j = 2^j\delta/h^j + j h M_{j+1}`$ yields a finite algorithm for the projection (choose truncation first, then spacing, then noise tolerance), with certified total error radius vanishing as $`\delta \to 0`$ (multiplying the two-probe radius sum by $`1/(1 - \lvert h_1\cdot h_2\rvert)`$).
2. *(No uniform Lipschitz modulus and unrestricted-length sign-hiding, `HIDE.md`.)* For any $`0 < r < 1`$, with $`\|\cdot\|_r`$ the supremum of the operator norm on $`|\lambda|\le r`$, whenever $`\|M(0, \cdot) - I\|_r < \frac{1}{2}e^{-4T/r}`$, $`\sup_{[0, T]}\lvert P_e(F) - (n\cos F + e\sin F)\rvert \le \|M(0, 1) - I\| + (T/r)e^{4T/r}\|M(0, \cdot) - I\|_r`$ uniformly across all probe directions $`e`$. In the input frame choose $`v=e_1`$ for even $`n`$ and $`v=e_2`$ or $`e_3`$ for odd $`n`$. Iterated great-circle Lie-commutator words $`W_n(t, \lambda) = I + t^n\lambda^n[v] + O_n(t^{n+1})`$ ($`\mathrm{length} \le c_n\lvert t\rvert`$) combine into
   ```math
   \Phi_n(\lambda) = \tfrac{1}{2}\lambda^n(\lambda^2 - 1)[v], \qquad U_n(t, \lambda) = W_{n+2}(t, \lambda)\,W_n\bigl(t^{(n+2)/n}, \lambda\bigr)^{-1} = I + 2t^{n+2}\Phi_n(\lambda) + O_n(t^{n+3}),
   ```
   with $`\Phi_n(1) = 0, \Phi_n'(1) = [v]`$, and $`\|\Phi_n\|_r \le (1 + r^2)r^n/2`$. Consequently, even when **all** probe directions $`e`$ are observed continuously on $`[0, T]`$: (a) at any fixed finite length cap $`L_* > 0`$, letting $`t \downarrow 0`$ and then $`n \to \infty`$ rules out any uniform Lipschitz recovery bound; (b) without a uniform cap on $`L`$ (with finite length in every experiment, and even enforcing exact loop closure, trivial parallel-transport holonomy $`M(0, 1) = I`$, and bounded total work via profile stretching), repeating $`U_n`$ $`m`$ times at $`t = (2m)^{-1/(n+2)}`$ approximates $`\exp\Phi_n(\lambda)`$ uniformly on $`|\lambda|\le2`$ for fixed $`n`$, with derivative convergence at $`1`$. Choose finite $`m`$ for each $`n`$ before increasing $`n`$ along the chosen parity. For exact closure append a word realizing the inverse residual rotation at $`\lambda=1`$. Factor it locally into three small axial rotations, realizing the first axis by conjugating a small third-axis turn by a second-axis quarter turn. The conjugators cancel when the middle angle vanishes, so the correction tends uniformly to the identity on the disk and its derivative at $`1`$ tends to zero. This last construction uses the uncapped length class. Comparing the resulting closed loop with its reverse gives opposite order-one vectors $`Q \to \pm v`$ whose outputs across all directions on $`[0, T]`$ are arbitrarily close — preventing any uniform sign guarantee at fixed finite precision $`\delta > 0`$. $`\square`$

### 5.2 Tier II — Verified Numerical Certificates (Package 457 `raw/data.json`, Tables 10–11)

**100% of Package 457** (`arcs`, `pair`, and `small`) is recomputed independently from scratch in pure Python stdlib.

**Table 10 (Package 457 — Direct Two-Probe Order-$`J = 8`$ Recursion Recovery of $`Q`$ vs. Exact $`SO(3)`$ Words (`arcs`, `pair`)).**
*All five piecewise great-circle words match the direct $`SO(3)`$ Taylor coefficients to `coeff` $`\le 1.286 \times 10^{-13}`$ and stay within `fraction of bound` $`\le 4.294 \times 10^{-1}`$ (`0.4293914754`) of the conservative truncation bound (with sign-reversed control `wrong > 0.54`). Prepending one full probe-circle turn (`pair`) leaves the same-probe Taylor jets invariant (`same` $`\le 4.011 \times 10^{-16}`$) while shifting $`Q`$ by exactly $`2\pi h`$ (`Q` $`\le 8.917 \times 10^{-16}`$), detected strongly by the orthogonal probe (`other = 1056.540465`); exact backtracking vanishes (`back` $`\le 1.408 \times 10^{-16}`$). Audit maxima (`packet_457/raw/data.json`): `coeff` $`\le 1.286 \times 10^{-13}`$, `fraction of bound` $`\le 4.294 \times 10^{-1}`$, `same` $`\le 4.011 \times 10^{-16}`$, `Q` $`\le 8.917 \times 10^{-16}`$, `back` $`\le 1.408 \times 10^{-16}`$.*

| Case | Length $`L`$ | `coeff` | $`Q_x`$ | $`Q_y`$ | $`Q_z`$ | `error` | Tail `bound` | Sign Control `wrong` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0` | `1.02` | `8.085140841e-15` | `0.1941334444` | `-0.1140591944` | `0.2213278234` | `6.47236531e-06` | `6.685757746e-05` | `0.631456113` |
| `1` | `1.174497315` | `4.447478658e-14` | `-0.195993613` | `-0.1008910546` | `0.7650907945` | `2.618520452e-05` | `0.0002426096054` | `1.59241753` |
| `2` | `1.5` | `8.103875094e-15` | `-0.2538095367` | `-0.07958812712` | `0.06866714947` | `8.210661061e-05` | `0.002288295201` | `0.5494147643` |
| `3` | `0.514781507` | `2.498606602e-14` | `0` | `0.47` | `-0.21` | `5.735203109e-08` | `1.335658353e-07` | `1.029562958` |
| `4` | `1.215465734` | `1.285728705e-13` | `0.04795542707` | `-0.3026863994` | `0.6381960469` | `9.389738426e-06` | `0.000332050261` | `1.41591922` |

**Table 11 (Package 457 — Iterated Commutator Words $`U_n(t, \lambda)`$ Exhibiting $`O(t)`$ Scaled Remainder Decay Across $`n = 1..4`$ (`small`)).**
*Halving $`t`$ from `0.08` to `0.04` cuts normalized residuals (`half`, `q`, `end`, `maxerr`) cleanly by factor $`\approx 1/2`$ across all four orders (`ratio 1 = 0.4990911091`, `ratio 2 = 0.5041609608`, `ratio 3 = 0.5127156207`, `ratio 4 = 0.5210483017`). Audit maxima (`packet_457/raw/data.json`): `ratio 1` $`\le 4.991 \times 10^{-1}`$, `ratio 2` $`\le 5.042 \times 10^{-1}`$, `ratio 3` $`\le 5.128 \times 10^{-1}`$, `ratio 4` $`\le 5.211 \times 10^{-1}`$.*

| $`n`$ | $`t`$ | Word Len. | `half` | `q` | `end` | `maxerr` |
|---:|---:|---:|---:|---:|---:|---:|
| `1` | `0.08` | `11` | `0.007073955981` | `0.3207795792` | `0.1133090693` | `0.3207795792` |
| `1` | `0.04` | `11` | `0.003535878274` | `0.160098236` | `0.05659018035` | `0.160098236` |
| `2` | `0.08` | `26` | `0.004770872084` | `0.5902522676` | `0.1651837186` | `0.5902522676` |
| `2` | `0.04` | `26` | `0.002514157528` | `0.2975821503` | `0.08372186262` | `0.2975821503` |
| `3` | `0.08` | `56` | `0.002223352581` | `0.8993787404` | `0.2050626708` | `0.8993787404` |
| `3` | `0.04` | `56` | `0.001354236343` | `0.4611255291` | `0.1064920486` | `0.4611255291` |
| `4` | `0.08` | `116` | `0.0007133123424` | `1.227595022` | `0.2344698386` | `1.227595022` |
| `4` | `0.04` | `116` | `0.0005746756906` | `0.6396363012` | `0.1243972393` | `0.6396363012` |

---

<a id="p458"></a>
## 6. Package 458: Repeated Single-Ray Crossings on a Linked $`\lvert H\rvert = 1`$ Torus, Moving-Boundary Work Law, and Exact Touching Cost

### 6.1 Tier I — Exact Continuum Theorems (Package 458 `SHELL.md`, `JET.md`, `RAY.md`, `WORK.md`, `REJECTED.md`)

On open $`\mathbb{R}^3`$ around the circle $`\rho = 3, z = 0`$ ($`\rho = 3 + r\cos\theta, z = r\sin\theta`$), build a smooth compact-support $`\lvert H\rvert = 1`$ toroidal shell $`N = (\sin f\cos\psi, \sin f\sin\psi, \cos f)`$ with $`\psi = \theta + \sigma\varphi`$ ($`\sigma = \pm 1`$), smooth $`f`$ rising from $`0`$ ($`r \le 1/2`$) to $`\pi`$ ($`r \ge 3/2`$) with $`f = \pi/2 + p(r - 1)`$ ($`p = 2`$) on a collar around $`\Sigma = \{r = 1\}`$, and initial velocity $`V = v(r, \theta) e_f`$ supported inside the $`f' = p`$ collar. The Hopf linking ($`\lvert H\rvert = 1`$) is realized directly by the closed fibres in this shell (Paper CVII, Package `453`), and $`D = \det h\,(1 + p^2 - v^2)`$, $`c_\pm = (-pv \pm \sqrt{1 + p^2 - v^2})/(1 + p^2)`$ ($`h = I + a a^\top, a = \sin f\,(1/r, \sigma/\rho)^\top`$).

**Theorem 6.1 (Arbitrary Finite Opening/Trapping Alternations and Repeated Single-Geodesic Crossings on the Fixed Linked Torus).**
1. *(Triangular jet solvability and prescribed polynomial switching, `JET.md`.)* At grazing $`v(1, \theta) = 1`$ ($`c = c_+ = 0`$, $`\alpha_* = -c_- = 2p/(1 + p^2) = 4/5`$, $`\xi = \cos\theta`$, $`K = \frac{1 + \rho^{-2} + 2\xi/\rho}{2 + \rho^{-2}} > 0`$),
   ```math
   \partial_t c = -\frac{\alpha_*}{p}\partial_r v - \frac{p^2}{1 + p^2}K, \qquad \partial_t^j c(0, 1, \theta) = -\frac{\alpha_*^j}{p}\partial_r^j v(1, \theta) + B_j(\theta) \qquad (j \ge 1),
   ```
   where $`B_j`$ depends only on initial spatial data and lower-order normal derivatives of $`v`$. Hence for any fixed real polynomial $`P`$ of degree $`m \ge 2`$ on $`[0, S]`$ and small $`\epsilon > 0`$, prescribing $`\partial_t^j c(0, 1, \theta) = \epsilon^{m-j} P^{(j)}(0)`$ ($`0 \le j \le m`$) via a polynomial in $`r - 1`$ with smooth angular coefficients and a cutoff (the finite jet map is locally invertible by its nonzero triangular diagonal at grazing) yields a uniform-$`D > 0`$ compact-support free evolution with
   ```math
   c(\epsilon s, 1, \theta) = \epsilon^m P(s) + O(\epsilon^{m+1})
   ```
   uniformly with first derivatives in $`(s, \theta, \varphi)`$ (producing any finite number of strict exit/trapping alternations on $`\Sigma`$ while keeping $`\lvert H\rvert = 1`$ and linked equatorial fibres in the collar). Simultaneously, because $`\partial_r c = pK/2 > 0`$ at $`\epsilon = 0`$, an inner fixed torus $`r = 1 - d`$ remains strictly trapped throughout the entire interval.
2. *(Repeated transverse crossings of one null geodesic, `RAY.md`.)* Taking even $`m = 2l`$, $`B(s) = -(1 + (m + 2)s)\prod_{i=1}^m (1 - s/i)`$, $`P = B'`$, $`S = m + 1`$, the null Hamiltonian geodesic ($`\mathcal{H}(t, d, y, \xi_d, \xi_y) = \max_v \xi(v)`$) starting inside at $`d(0) = r(0) - 1 = -\epsilon^{m+1}`$ with covector $`(1, 0)`$ satisfies $`z = \xi_y/\xi_d = O(\epsilon^{m+2})`$ by the uniform angular alignment of $`c`$ on $`\Sigma`$, giving
   ```math
   d(\epsilon s) = \epsilon^{m+1} B(s) + O(\epsilon^{m+2}).
   ```
   Thus **one single null geodesic** crosses $`\Sigma`$ transversely $`m`$ times at $`s = i + O(\epsilon)`$ ($`i = 1, \dots, m`$, alternating outward and inward), whereas the inward $`v_-`$ ray from the same point and the corresponding outward-extremizing ray starting at depth $`C\epsilon^{m+1}`$ ($`C > 1 + \max B`$) stay strictly inside.

**Theorem 6.2 (General Moving-Boundary Work Law, Sharp Instantaneous Touching-Cost Minimum, and Colour-Level Contrast).**
1. *(Exact moving-boundary flux identity, `WORK.md`.)* Without any symmetry, for any smooth moving surface $`\Sigma(t) = \partial U(t)`$ of outer normal speed $`b`$, $`h_0 = 1 + e`$, $`W = \sqrt{\det(I + A^\top A)}`$,
   ```math
   h_0 c_\pm = j_n \pm W, \qquad j_n - b e = h_0(c_+ - b) - W + b = h_0(c_- - b) + W + b.
   ```
   Consequently: (a) $`c_+ \le b < 1`$ forces strict work inflow ($`\int_{t_1}^{t_2}\int_{\Sigma(t)} W\,dS\,dt \le E_{\mathrm{ext}}(t_1) + \lvert U(t_2)\rvert - \lvert U(t_1)\rvert`$), and local work-impermeability $`j_n = b e`$ at $`\lvert b\rvert < 1`$ implies two-sided ray access $`c_- < b < c_+`$; (b) returning both interior work and volume over a cycle requires $`\iint h_0(c_+ - b)\,dS\,dt = \iint W\,dS\,dt`$; (c) throughout the repeated crossings of Theorem 6.1 on the fixed torus $`\Sigma`$, $`j_n = -W + O(\epsilon^m) < 0`$ everywhere, so interior work grows strictly by $`\epsilon S\int_\Sigma W(0)\,dS + O(\epsilon^2)`$.
2. *(Exact attained touching-cost minimum on the linked torus.)* Whenever $`N|_\Sigma`$ avoids the poles with $`s_0 = \inf_\Sigma \sin f > 0`$ and angular windings $`(1, \sigma)`$,
   ```math
   \int_\Sigma W\,dS \ge 4\pi^2\sqrt{9 + 5 s_0^2}, \qquad \frac{1}{4\pi^2}\int_\Sigma W\,dS \ge \max_{0 \le c < 2}\left(c s_0 + \left\langle\sqrt{\rho^2 - c^2}\sqrt{1 + s_0^2/\rho^2}\right\rangle_\theta\right),
   ```
   where the unique dual maximizer solves $`\langle c\sqrt{1 + s_0^2/\rho^2} / (s_0\sqrt{\rho^2 - c^2})\rangle_\theta = 1`$ and is attained by a smooth linked toroidal shell with constant latitude $`\sin f = s_0`$, $`\psi_\varphi = \sigma`$, and optimal meridional phase rate $`\psi_\theta`$.
3. *(Moving colour-level contrast.)* On a regular latitude level ($`\mathrm{rank}\,A = 1`$, singular value $`a`$, parallel velocity length $`q = \lvert V + b N_n\rvert`$), subluminal colour transport requires $`b^2 + q^2/a^2 < 1`$, whereas two-sided ray access requires only $`b^2 + q^2/(1 + a^2) < 1`$. For the shrinking equatorial surface $`N_3 = 0`$ of Theorem 6.1 ($`q = 0`$ initially, $`b\to-1/2`$), both ray directions remain open throughout while full-density flux and work flux have **opposite** signs. The following are the limiting values as $`\epsilon\to0`$ with $`0\le t\le\epsilon S`$. The strict signs persist by continuity:
   ```math
   W = \sqrt{2 + \rho^{-2}}, \qquad h_0 = \tfrac{5}{2}W, \qquad j_n - b h_0 = \tfrac{1}{4}W > 0, \qquad j_n - b e = \tfrac{1}{4}W - \tfrac{1}{2} < 0.
   ```
   $`\square`$

### 6.2 Tier II — Verified Numerical Certificates (Package 458 `raw/data.json`, Tables 12–15)

**100% of Package 458** (`link`, `jets`, `rays`, and `cost`) is recomputed independently from scratch in pure Python stdlib.

**Table 12 (Package 458 — Direct Gauss Linking Integral of Two Regular Shell Fibres at $`r = 0.86, 1.14`$ (`link`)).**
*Both toroidal twist signs $`\sigma = \pm 1`$ confirm exact linking $`\pm 1`$ across $`n = 192, 384`$. Audit maximum (`packet_458/raw/data.json`): `link` $`\le 2.221 \times 10^{-16}`$.*

| $`n`$ | $`\sigma`$ | Gauss Linking Integral | $`\lvert\mathrm{link} - \sigma\rvert`$ |
|---:|---:|---:|---:|
| `192` | `-1` | `-1` | `0` |
| `192` | `1` | `1.0000000000` | `2.220446049e-16` |
| `384` | `-1` | `-1.0000000000` | `2.220446049e-16` |
| `384` | `1` | `1.0000000000` | `2.220446049e-16` |

**Table 13 (Package 458 — Full-Metric Jet Solvability ($`\partial_t^2 c = \pm 1`$) and Opposite-Sign Moving Equatorial Fluxes Across `10` Poloidal Angles (`jets`)).**
*Values for $`\sigma = -1`$ and $`\sigma = +1`$ are bitwise identical (`0` difference across all `10` angles); at the limiting grazing state all angles show $`K > 0, v_r < 0`$, exact full-density outflow (`+0.3590351654` to `+0.375`), and exact work-over-vacuum inflow (`-0.1409648346` to `-0.125`, differing identically by `0.5`). Audit maxima (`packet_458/raw/data.json`): `jet` $`\le 1.696 \times 10^{-9}`$, `law` $`\le 4.441 \times 10^{-16}`$.*

| $`\theta`$ | $`K`$ | $`v_r`$ | `free` | `plus` | `minus` | `jet` | Full $`j_n - b h_0`$ | Work $`j_n - b e`$ | `law` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0` | `0.7575757576` | `-1.515151515` | `-0.6635812674` | `0.999999999991` | `-0.9999999995` | `5.676706882e-10` | `0.3590351654` | `-0.1409648346` | `2.220446049e-16` |
| `0.6283185307` | `0.721976544` | `-1.443953088` | `-0.6622349852` | `0.9999999994` | `-1.000000001` | `6.449746293e-10` | `0.3595939192` | `-0.1404060808` | `4.440892099e-16` |
| `1.256637061` | `0.6111430279` | `-1.222286056` | `-0.6515466779` | `0.9999999984` | `-1.000000001` | `1.636692226e-09` | `0.3615355784` | `-0.1384644216` | `0` |
| `1.884955592` | `0.4248766029` | `-0.8497532058` | `-0.6125421823` | `0.9999999983` | `-1.00000000044` | `1.695817597e-09` | `0.3655556595` | `-0.1344443405` | `2.220446049e-16` |
| `2.513274123` | `0.2127498661` | `-0.4254997321` | `-0.5392527734` | `0.9999999991` | `-1.00000000045` | `1.045502573e-09` | `0.371510068` | `-0.128489932` | `2.220446049e-16` |
| `3.141592654` | `0.1111111111` | `-0.2222222222` | `-0.4948148148` | `0.9999999995` | `-0.9999999996` | `4.670112075e-10` | `0.375` | `-0.125` | `2.220446049e-16` |
| `3.769911184` | `0.2127498661` | `-0.4254997321` | `-0.5392527734` | `0.9999999991` | `-1.00000000045` | `1.045502573e-09` | `0.371510068` | `-0.128489932` | `2.220446049e-16` |
| `4.398229715` | `0.4248766029` | `-0.8497532058` | `-0.6125421823` | `0.9999999983` | `-1.00000000044` | `1.695817597e-09` | `0.3655556595` | `-0.1344443405` | `2.220446049e-16` |
| `5.026548246` | `0.6111430279` | `-1.222286056` | `-0.6515466779` | `0.9999999984` | `-1.000000001` | `1.636692226e-09` | `0.3615355784` | `-0.1384644216` | `0` |
| `5.654866776` | `0.721976544` | `-1.443953088` | `-0.6622349852` | `0.9999999994` | `-1.000000001` | `6.449746293e-10` | `0.3595939192` | `-0.1404060808` | `4.440892099e-16` |

**Table 14 (Package 458 — Interlacing Polynomial Controls for $`m = 2, 4, 6`$ Repeated Geodesic Crossings (`rays`)).**
*For all three even degrees, $`P(0) < 0`$ and $`P(m + 1) < 0`$, the roots of $`P=B^\prime`$ lie one in each gap between successive roots of $`B`$ (one negative root and the integer crossing times) (`gap >= 0.2245775651`), and alternating crossing slopes remain strictly positive. Audit maximum (`packet_458/raw/data.json`): `polynomials` $`\le 1.974 \times 10^{-12}`$.*

| Crossings $`m`$ | $`P(0)`$ | $`P(m + 1)`$ | Min Interlace Gap | Min Crossing Slope | `error` |
|---:|---:|---:|---:|---:|---:|
| `2` | `-2.5` | `-23.5` | `0.265812527` | `2.5` | `8.881784197e-16` |
| `4` | `-3.916666667` | `-70.58333333` | `0.2336500211` | `1.083333333` | `9.681144775e-14` |
| `6` | `-5.55` | `-147.65` | `0.2245775652` | `0.4166666667` | `1.973532449e-12` |

**Table 15 (Package 458 — Exact Dual vs. Primal Linked-Torus Touching Cost Across Latitude Floors $`s_0 \in \{0.3, 0.65, 1\}`$ (`cost`)).**
*At $`s_0 = 1`$, optimal phase redistribution achieves `4.241854858` strictly below uniform phase `4.365418691` and strictly above elementary lower bound `3.741657387`. Audit maxima (`packet_458/raw/data.json`): `equality` $`\le 8.882 \times 10^{-16}`$, `cost 0.3` $`\le 4.441 \times 10^{-16}`$, `cost 0.65` $`\le 4.441 \times 10^{-16}`$, `cost 1.0` $`\le 8.882 \times 10^{-16}`$.*

| $`s_0`$ | $`n`$ | Dual $`c`$ | Dual `exact` | Primal `direct` | Uniform Phase | Elem. $`\sqrt{9+5s_0^2}`$ | `error` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.3` | `128` | `0.8010415884` | `3.139090801` | `3.139090801` | `3.147284522` | `3.07408523` | `0` |
| `0.3` | `256` | `0.8010415884` | `3.139090801` | `3.139090801` | `3.147284522` | `3.07408523` | `4.440892099e-16` |
| `0.65` | `128` | `1.451815888` | `3.594986542` | `3.594986542` | `3.640007345` | `3.33354166` | `0` |
| `0.65` | `256` | `1.451815888` | `3.594986542` | `3.594986542` | `3.640007345` | `3.33354166` | `4.440892099e-16` |
| `1` | `128` | `1.776016983` | `4.241854858` | `4.241854858` | `4.365418691` | `3.741657387` | `8.881784197e-16` |
| `1` | `256` | `1.776016983` | `4.241854858` | `4.241854858` | `4.365418691` | `3.741657387` | `8.881784197e-16` |

---

<a id="p459"></a>
## 7. Package 459: Freely Evolving Periodic Linked Collars, Hidden Interiors, and Secular Charge-Transfer Obstructions

### 7.1 Tier I — Exact Continuum Theorems (Package 459 `BRIDGE.md`, `INSIDE.md`, `FLUX.md`, `TESTS.md`, `REJECTED.md`)

On open $`\mathbb{R}^3`$, we study freely evolving compact-support $`\lvert H\rvert = 1`$ Cauchy releases (zero future boundary forcing) whose regular colour surface $`\Sigma(t) = \{N_3 = c\}`$ encloses $`U(t)`$ inside an open fixed collar where $`(N, \Pi)`$ repeats identically in laboratory axes with period $`T = 2\pi/\omega`$. By Paper C (Package `395`), exact global spatial return of a nontrivial compact-support state is impossible, so the exterior must differ even when the collar and interior return.

**Theorem 7.1 (Uniform-Width Analytic Collar Construction and Three Freely Evolving $`\lvert H\rvert = 1`$ Interior Fates).**
Choosing $`\omega`$ large, $`T = 2\pi/\omega`$, and exponential amplitude $`\epsilon = e^{-4\omega}`$ ensures uniform Cauchy majorants on fixed radius-$`1`$ complex time disks around every real $`t`$, so spatial Cauchy–Kowalevski continuation from a noncharacteristic hypersurface $`y = 0`$ ($`g^{yy} \neq 0`$) exists on an $`\omega`$-independent width $`\lvert y\rvert < d`$, inherits exact period $`T`$ and all symmetries, and converges smoothly to the static limit as $`\omega \to \infty`$. Taking **only** the $`t = 0`$ slice, gluing smoothly to quiet vacuum outside a bounded torus, and solving the free 3D Cauchy problem preserves the exact analytic history on a smaller open collar over an $`\omega`$-independent horizon $`\tau_* > 0`$ by finite speed of propagation ($`\lvert v\rvert \le 1`$). Choosing $`(M + 1)T < \tau_*`$ yields **any prescribed finite number $`M \ge 2`$ of exact cycles** (not eternal periodicity or attraction) with three distinct interior outcomes:
1. *(Exact interior return with sign-changing relative work flux, `INSIDE.md`.)* In the northern graph chart $`w = N_1 + i N_2`$, $`N_3=\sqrt{1-|w|^2}`$ near the circle $`\rho = 3, z = 0`$, setting $`w = e^{i\sigma\varphi}(\rho - 3)A`$, $`w_z = i e^{i\sigma\varphi}`$ on $`z = 0`$ with $`A = 1 + \epsilon\cos(\omega t)`$ yields a $`t`$-even rest-start release ($`N_t|_{t=0} = 0`$) whose breathing level $`\Sigma(t) = \{N_3 = \sqrt{1 - s^2}\}`$ (for sufficiently small $`s>0`$, outer intercept $`\rho=3+s/A`$ at $`z=0`$, linked fibres in the collar) has genuinely sign-changing relative work flux $`j_n - b e = b(1 - \sqrt{2 + s^2/\rho^2}/\sqrt{1 + (1 - b^2)A^2/(1 - s^2)})`$ at that outer intercept ($`b=-s A_t/A^2`$) when $`\cos(\omega t) = 0`$ and **exact $`T`$-periodic return of the entire interior $`U(t)`$** (while replacing $`A`$ by $`1 + \epsilon\cos(\varphi + \omega t)`$ gives a rotating-shape variant with strictly constant $`E_U`$).
2. *(Identical collar and identical interior conserved integrals with hidden interior non-return, `TESTS.md`.)* Modifying the $`t = 0`$ rest slice of (1) strictly inside two disjoint deep axisymmetric $`z`$-even rings inside $`U(0)`$ (matching initial work $`E_U(0)`$ via the implicit function theorem while preserving zero first moments, zero momenta, zero angular momenta, zero internal charges, and $`H`$) creates a second free $`\lvert H\rvert = 1`$ release whose collar history $`(N, \Pi)`$, surface $`\Sigma(t)`$, and interior integrals $`E_U, P_U, J_U, Q_U`$ coincide **identically** with (1) across all $`M`$ cycles, yet whose interior velocity at $`t = T`$ is strictly nonzero ($`\partial_\lambda w_t(T)\big|_0 = -T\frac{g^{\rho\rho}(0)}{g^{tt}(0)}e^{i\sigma\varphi} + O(T^2) \neq 0`$).
3. *(Pointwise work-impermeable periodic collar with mandatory secular charge and angular-momentum drift, `FLUX.md`.)* On any colour-preserving moving boundary ($`V = -b P`$, $`P = N_n`$, $`m = P^\top S^{-1}P`$, $`L = \sqrt{1 + (1 - b^2)m}`$),
   ```math
   j_n - b e = b(1 - W/L), \qquad I_n - b q = -(1 - b^2)(W/L)\,N \times S^{-1}P.
   ```
   On $`r = R(t) = 1 + \epsilon\cos(\omega t)`$ ($`b = R'(t)`$, $`f = \pi/2, \psi = \theta + \sigma\varphi, a = \sqrt{R^{-2} + \rho^{-2}}, W = \sqrt{1 + a^2}`$), choosing
   ```math
   P = p e_f + u e_\psi, \qquad p = \frac{a\sqrt{1 - \eta^2}}{\sqrt{1 - b^2}}, \qquad u = \frac{\eta a W}{\sqrt{1 - b^2}} \qquad (-1 < \eta < 1)
   ```
   gives $`L = W, D = W^4, g^{yy} = (1 - b^2)/W^2 > 0`$, two-sided ray access throughout, and pointwise $`j_n \equiv b e`$, yielding
   ```math
   \dot{E}_U \equiv 0, \qquad \dot{Q}_U = -\sigma \dot{J}_{z,U} = \eta\sqrt{1 - b^2}\int_{\Sigma(t)}\frac{a}{W}\,dS.
   ```
   For every $`\eta \neq 0`$, $`Q_U`$ and $`J_{z,U}`$ drift by a constant nonzero step every cycle, ruling out even a single full interior return despite exact collar periodicity and constant $`E_U`$; spatial rotation $`(x, y, z) \mapsto (x, -y, -z)`$ paired with $`N_2 \mapsto -N_2`$ flips $`\eta \to -\eta`$ while keeping $`\sigma, H, \Sigma(0)`$, initial work, and all zero initial budgets identical.

**Theorem 7.2 (General Periodic-Collar Step Law, Capacity Duration Ceiling, and Single-Slice Interior Propagation).**
1. *(Cut-independent step and capacity bound, `TESTS.md`.)* For a periodically moving domain $`U(t+T)=U(t)`$ and any autonomous local conservation law $`\partial_t q + \mathrm{div}\,I = 0`$ depending on $`T`$-periodic collar data, $`Q_U(t + jT) = Q_U(t) + j\Delta`$ with $`\Delta = -\int_t^{t+T}\int_{\partial U(s)}(I_n - b q)\,dS\,ds`$ independent of initial phase and nested periodic boundary choice inside the collar. For the component of internal charge along a fixed unit axis, assume also that interior work repeats at the chosen phase. By Paper CIII (Package `421`), $`\lvert\Pi\rvert^2 \le (1 + e)^2 - 1`$ implies $`\lvert Q_U\rvert \le \sqrt{E_U(E_U + 2\lvert U\rvert)} =: C_U`$, forcing $`M\lvert\Delta\rvert \le 2 C_U`$ (or $`C_U`$ from $`Q_U(0) = 0`$) and, for Theorem 7.1(3) at $`\eta \neq 0`$, the explicit duration ceiling
   ```math
   M T \le \frac{\sqrt{E_U(0)\bigl(E_U(0) + 2\lvert U(0)\rvert\bigr)}}{\lvert\eta\rvert\,\min_{[0, T]}\bigl(\sqrt{1 - b^2}\int_{\Sigma(t)}(a/W)\,dS\bigr)}.
   ```
   Hence, for the nonzero transfer in Theorem 7.1(3), shrinking $`T`$ permits arbitrarily many cycles $`M`$, whereas extending the same fixed-$`T`$ snapshot indefinitely is impossible.
2. *(Sufficient full-slice propagation.)* If the **entire** interior pair $`(N, \Pi)`$ coincides at one pair of times $`t_0`$ and $`t_0 + T`$ while the open collar remains $`T`$-periodic (or if data are spatially analytic across the connected interior), uniqueness propagates exact $`T`$-periodicity across the entire interior over the common collar-periodic window (without extending collar periodicity itself). $`\square`$

### 7.2 Tier II — Verified Numerical Certificates (Package 459 `raw/data.json`, Tables 16–18)

**100% of Package 459** (`shell`, `inside`, and `area`) is recomputed independently from scratch in pure Python stdlib.

**Table 16 (Package 459 — Work-Impermeable Equatorial Collar Identities, Two-Sided Ray Gap, and Steady Charge Source (`shell`)).**
*All `12` $`(\eta, \omega t)`$ configurations are bitwise identical across $`\sigma = -1`$ and $`\sigma = +1`$ (`0` difference), maintaining a wide two-sided causal ray gap (`gap >= 0.6572123980`) while matching exact $`j_n \equiv b e`$ and charge/torque transfer. Audit maximum (`packet_459/raw/data.json`): `shell` $`\le 3.553 \times 10^{-15}`$.*

| $`\eta`$ | Phase $`\omega t`$ | Min Ray `gap` | Identity `err` | Mean Charge Source |
|---:|---:|---:|---:|---:|
| `-0.6` | `0` | `0.6713082251` | `1.776356839e-15` | `-0.4338086496` |
| `-0.6` | `0.7` | `0.6648844511` | `2.664535259e-15` | `-0.4345340044` |
| `-0.6` | `2` | `0.6572123981` | `1.776356839e-15` | `-0.4383404081` |
| `-0.6` | `4` | `0.6573434101` | `2.664535259e-15` | `-0.4391390579` |
| `0` | `0` | `0.6713082251` | `1.776356839e-15` | `0` |
| `0` | `0.7` | `0.6648844511` | `3.552713679e-15` | `0` |
| `0` | `2` | `0.6572123981` | `1.776356839e-15` | `0` |
| `0` | `4` | `0.6573434101` | `3.552713679e-15` | `0` |
| `0.6` | `0` | `0.6713082251` | `1.776356839e-15` | `0.4338086496` |
| `0.6` | `0.7` | `0.6648844511` | `2.664535259e-15` | `0.4345340044` |
| `0.6` | `2` | `0.6572123981` | `1.776356839e-15` | `0.4383404081` |
| `0.6` | `4` | `0.6573434101` | `2.664535259e-15` | `0.4391390579` |

**Table 17 (Package 459 — Breathing Northern-Chart Level: Sign-Changing Work Flux, $`g^{zz} > 0`$, and Deep Acceleration Response (`inside`)).**
*Opposite half-cycle phases $`\omega t = \pi/2, 3\pi/2`$ give opposite nonzero boundary velocities $`b`$ and opposite nonzero relative work fluxes (`+1.87468574e-08` vs. `-1.87468574e-08` at $`s = 0.05`$; `+2.628116511e-07` vs. `-2.628116511e-07` at $`s = 0.12`$) with strictly positive $`g^{zz}`$ and deep response $`-g^{\rho\rho}/g^{tt}`$. Audit maximum (`packet_459/raw/data.json`): `inside` $`\le 4.441 \times 10^{-16}`$.*

| $`s`$ | Phase $`\omega t`$ | $`\sigma`$ | Speed $`b`$ | Flux $`j_n - b e`$ | $`g^{zz}`$ | $`-g^{\rho\rho}/g^{tt}`$ | `err` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.05` | `1.570796327` | `-1` | `3.354626279e-05` | `1.87468574e-08` | `0.5000671772` | `0.4993742172` | `4.440892099e-16` |
| `0.05` | `1.570796327` | `1` | `3.354626279e-05` | `1.87468574e-08` | `0.5000671772` | `0.4993742172` | `4.440892099e-16` |
| `0.05` | `4.71238898` | `-1` | `-3.354626279e-05` | `-1.87468574e-08` | `0.5000671772` | `0.4993742172` | `4.440892099e-16` |
| `0.05` | `4.71238898` | `1` | `-3.354626279e-05` | `-1.87468574e-08` | `0.5000671772` | `0.4993742172` | `4.440892099e-16` |
| `0.12` | `1.570796327` | `-1` | `8.05110307e-05` | `2.628116511e-07` | `0.5003695492` | `0.4963738888` | `2.406711163e-17` |
| `0.12` | `1.570796327` | `1` | `8.05110307e-05` | `2.628116511e-07` | `0.5003695492` | `0.4963738888` | `2.406711163e-17` |
| `0.12` | `4.71238898` | `-1` | `-8.05110307e-05` | `-2.628116511e-07` | `0.5003695492` | `0.4963738888` | `2.406711163e-17` |
| `0.12` | `4.71238898` | `1` | `-8.05110307e-05` | `-2.628116511e-07` | `0.5003695492` | `0.4963738888` | `2.406711163e-17` |

**Table 18 (Package 459 — Integrated Cycle Charge Step $`\Delta`$ and Unit-Energy Capacity Ceiling Illustration (`area`)).**
*The unit-work capacity column illustrates the ceiling inequality (not a computed interior energy of the constructed slice); odd parity under $`\eta \mapsto -\eta`$ holds to exact `0` across both $`\omega = 1, 2`$. Audit maxima (`packet_459/raw/data.json`): `area` $`\le 6.218 \times 10^{-15}`$, `ratios` $`\le 7.106 \times 10^{-15}`$, `grid 1.0` $`\le 7.106 \times 10^{-15}`$, `odd 1.0` `0` (exact), `grid 2.0` $`\le 2.776 \times 10^{-17}`$, `odd 2.0` `0` (exact).*

| $`n`$ | $`\eta`$ | $`\omega`$ | Mean Rate | Min Rate | Formula Mean | Cycle Step $`\Delta`$ | Unit-Work Cap | Cap/Min Ratio | `err` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `64` | `-0.6` | `1` | `-51.59825948` | `51.05388013` | `-51.59825948` | `-324.2014258` | `11.1271478` | `0.2179491111` | `5.329070518e-15` |
| `128` | `-0.6` | `1` | `-51.59825948` | `51.05388013` | `-51.59825948` | `-324.2014258` | `11.1271478` | `0.2179491111` | `6.217248938e-15` |
| `64` | `0.6` | `1` | `51.59825948` | `51.05388013` | `51.59825948` | `324.2014258` | `11.1271478` | `0.2179491111` | `5.329070518e-15` |
| `128` | `0.6` | `1` | `51.59825948` | `51.05388013` | `51.59825948` | `324.2014258` | `11.1271478` | `0.2179491111` | `6.217248938e-15` |
| `64` | `-0.6` | `2` | `-51.60494662` | `51.59494612` | `-51.60494662` | `-162.1217212` | `10.93227915` | `0.2118866278` | `5.329070518e-15` |
| `128` | `-0.6` | `2` | `-51.60494662` | `51.59494612` | `-51.60494662` | `-162.1217212` | `10.93227915` | `0.2118866278` | `5.329070518e-15` |
| `64` | `0.6` | `2` | `51.60494662` | `51.59494612` | `51.60494662` | `162.1217212` | `10.93227915` | `0.2118866278` | `5.329070518e-15` |
| `128` | `0.6` | `2` | `51.60494662` | `51.59494612` | `51.60494662` | `162.1217212` | `10.93227915` | `0.2118866278` | `5.329070518e-15` |

---

<a id="p460"></a>
## 8. Package 460: Exact Moving-Front Work Budget, Label-Reentry Multiplicity, and Sharp $`L^1_y`$ First-Arrival Delay Bound

### 8.1 Tier I — Exact Continuum Theorems (Package 460 `FRONT.md`, `LABEL.md`, `SHARP.md`, `LIMIT.md`, `REJECTED.md`)

Let $`N`$ be a smooth free $`D > 0`$ solution on $`[0, T] \times \mathbb{R}^3`$ ($`x = (y, z), y \in \mathbb{R}^2, k = (0, 0, 1)`$) with finite initial work over quiet vacuum and forward half-space budget $`E_+ = \int_{z > 0} e(0, x)\,d^3x`$. Let $`R \subset \{z \le t\}`$ denote the closed set of events reachable from $`\{t = 0, z \le 0\}`$ by future causal curves satisfying $`\lvert v\rvert^2 + \lvert N_t + d_x N\,v\rvert^2 \le 1`$, $`U`$ its open complement, $`\mathcal{F} = \partial R`$ the causal front, and $`\tau(y, z) = \inf\{t : (t, y, z) \in R\}`$ the first-arrival time ($`d_T(y, z) = \min(T, \tau(y, z)) - z`$ for $`0 < z < T`$, $`D_T(y) = \sup_{0 < z < T} d_T(y, z)`$).

**Theorem 8.1 (Lipschitz Moving-Front Work Balance, Label-Multiplicity Decomposition, and Sharp $`L^1_y`$ Delay Bound).**
1. *(Exact front budget through arbitrary folds and caustics, `FRONT.md`.)* By compactness of 1-Lipschitz causal paths and local open timelike cones, $`\mathcal{F}`$ is locally Lipschitz in spacetime (even where non-graphical in $`z`$) with a.e. outer unit conormal $`(-c, n)/\sqrt{1 + c^2}`$ ($`c = \max n\cdot v`$) and zero 3D volume on every fixed-$`t`$ slice. With $`d\mu = d\mathcal{H}^3_{\mathcal{F}}/\sqrt{1 + c^2}`$, $`W = \sqrt{\det(I + A^\top A)} \ge 1`$, and $`\lvert j\rvert \le e`$ (Paper CIII, Package `421`), the distributional balance $`\partial_t(e\mathbf{1}_U) + \mathrm{div}(j\mathbf{1}_U) = -(W - c)\mu`$ integrates over $`0 < t < T`$ to
   ```math
   \int_{U_T} e(T, x)\,dx + \int_{\mathcal{F},\,0 < t < T} (W - c)\,d\mu = E_+ = \int_{z > 0} e(0, x)\,d^3x.
   ```
2. *(Exact label-reentry decomposition and maximal first-arrival delay bound, `LABEL.md`.)* Projecting $`\mathcal{F}`$ onto empty-speed comparison lines $`x(t) = (y, t - u)`$ ($`u \ge 0`$, Jacobian $`\lvert n_z - c\rvert/\sqrt{1 + c^2}`$) counts the number $`m_T(y, u)`$ of entries of each line from $`R`$ into $`U`$ before $`T`$, giving $`\int_{\mathbb{R}^2}\int_0^\infty m_T(y, u)\,du\,d^2y = \int_{\mathcal{F},\,0 < t < T}(n_z - c)_+\,d\mu`$ and the exact nonnegative decomposition
   ```math
   E_+ = \int_{U_T} e(T, x)\,dx + \int_{\mathbb{R}^2}\!\int_0^\infty m_T(y, u)\,du\,d^2y + \int_{\mathcal{F},\,0 < t < T}\bigl[W - 1 + 1 - \max(n_z, c)\bigr]\,d\mu.
   ```
   Since every $`0 < u < D_T(y)`$ forces at least one entry into $`U`$,
   ```math
   \int_{\mathbb{R}^2}\sup_{0 < z < T}\bigl(\min(T, \tau(y, z)) - z\bigr)\,d^2y \le \int_{\mathbb{R}^2}\!\int_0^\infty m_T(y, u)\,du\,d^2y \le E_+.
   ```
   Consequently: (a) aperture-averaged delay over area $`A`$ is $`\le E_+/A`$, and $`\lvert\{y : D_T(y) > \delta\}\rvert \le E_+/\delta`$; (b) on a single fixed screen $`z`$, $`\int d^2y \int_z^T \mathbf{1}_U(t, y, z)\,dt \le E_+`$, and slice-inaccessible volume in $`z \le t`$ is $`\le E_+`$; (c) for $`y \in B`$, $`E_+`$ localizes to initial work at $`z > 0`$ within transverse distance $`\le T`$ of $`B`$; (d) under global smooth existence, $`D_\infty(y) < \infty`$ for a.e. $`y \in \mathbb{R}^2`$ (a null exceptional set is not excluded).

**Theorem 8.2 (Sharpness of Constant `1`, Strict Inequality on Compact Support, and Receding/Multi-Screen Contrasts).**
1. *(Exact sharpness via weak and front-reversing strong compact free pulses, `SHARP.md`.)* For an exact counter-propagating great-circle wave $`\phi = f(t + z)`$ ($`f \in C^\infty_c((0, a))`$, $`q = (f')^2, Q = \int_0^a q\,ds > 0`$, $`c = (1 - q)/(1 + q)`$, admitting $`q > 1`$ front reversal where points lose access after first arrival), every screen $`L > a`$ has exact arrival $`\tau(y, L) = L + Q`$. Truncating radially over $`\lvert y\rvert \le R`$ produces two free compact-support families approaching the constant `1` arbitrarily closely at any fixed $`E > 0`$: (a) weak pulses ($`b_R = O(R^{-1})`$ at fixed $`E, L, T > L`$, smoothness on $`[0, T]`$ for large $`R`$ by local small-data quasilinear stability on balls of radius $`T + 2`$) with $`\pi(R - T)^2 b_R^2 Q \to E`$; and (b) strong front-reversing pulses ($`b_R = 1`$, transition annulus width $`\sqrt{R}`$, local energy comparison against the exact planar wave family, rescaled to fixed $`E`$ by the great-circle symmetry $`\phi_\ell(t, x) = \ell\phi(t/\ell, x/\ell)`$ with $`\ell = (E/E_R)^{1/3}`$, scaling screen and horizon with $`\ell`$).
2. *(Strict inequality on compact support, `LIMIT.md`.)* If initial data are constant outside a compact set and $`E_+ > 0`$, equality in Theorem 8.1(2) is **impossible** on any finite smooth interval (and globally if smooth for all time): equality forces $`W \equiv 1`$ on $`\mathcal{F}`$, whence local characteristic graph continuation from $`z = t_0`$ gives $`N = \mathrm{const}`$, $`c = 1`$, and $`Z(t, y) \equiv t`$ everywhere (zero delay, contradicting $`E_+ > 0`$).
3. *(Moving-screen weight and multi-screen double counting.)* Any screen $`z = Z(t, y) > 0`$ with $`Z_t < 1`$ restricted to the causal post-empty-arrival domain $`u = t - Z(t, y) \ge 0`$ (i.e., $`Z(t, y) \le t \le T`$, starting at $`u = 0`$ or later) obeys $`\int_{\mathbb{R}^2}\!d^2y \int_{\{t \in (0, T) :\, t \ge Z(t, y)\}} \mathbf{1}_U(t, y, Z(t, y))(1 - Z_t)\,dt \le E_+`$. Without the weight $`1 - Z_t`$, in the central disk of the weak family a receding screen $`Z = (1 - b)L + bt`$ ($`0 < b < 1`$) experiences arrival $`t = L + Q_R/(1 - b)`$ with $`Q_R=b_R^2 Q`$. The laboratory delay integral over that disk is unbounded in the iterated limit $`\to E/(1 - b) \to \infty`$ as $`R\to\infty`$ first and then $`b \uparrow 1`$; similarly, summing delays over $`m`$ distinct fixed screens beyond the pulse can exceed $`m E/2`$ by repeatedly counting the same lost labels. $`\square`$

### 8.2 Tier II — Verified Numerical Certificates (Package 460 `raw/data.json`, Tables 19–22)

**100%** of `fold` (`5` rows), **100%** of `rays` (`6` ODE trajectories), **100%** of `budgets` (`12` 2D Gauss–Legendre rows at orders `96, 192`), exact analytical `local` rows `i = 24, 25`, and deterministic `local` jets are recomputed independently from scratch in pure Python stdlib; the PCG64 `local` rows `0..23` in Table 19 are audited directly against `packet_460/raw/data.json`.

**Table 19 (Package 460 — Local Front-Budget, Flux-Dominance, Projection-Jacobian, and Exact Planar-Wave Identities Across `26` Jets (`local`)).**
*Rows `0..23` test random $`D > 0`$ states spanning both signs of $`n_z - c`$; rows `24` (co-moving wave, $`c = 1`$) and `25` (counter-moving strong wave $`q = 4`$, $`c = -0.6`$) match exact analytical speeds (`forward` and `reverse` `0` exact). Audit maxima (`packet_460/raw/data.json`): `flux` $`\le 4.086 \times 10^{-14}`$, `dominance` `0` (exact), `jacobian` $`\le 3.331 \times 10^{-16}`$, `split` $`\le 4.029 \times 10^{-14}`$, `forward` `0` (exact), `reverse` `0` (exact).*

| Jet | $`D`$ | $`e`$ | $`\lvert j\rvert`$ | $`j\cdot n`$ | $`c`$ | $`n_z`$ | $`W`$ | Proj. `jac` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0` | `0.4155298259` | `5.61144646` | `3.53427829` | `3.001956063` | `0.7045830588` | `-0.1554254474` | `1.656357106` | `0.7030293986` |
| `1` | `6.832709205` | `25.80969376` | `24.50833089` | `-16.92059827` | `-0.3978063415` | `-0.09070249076` | `6.255532078` | `0.285354108` |
| `2` | `0.4824704804` | `6.124112312` | `5.15056809` | `-5.086515122` | `-0.563953725` | `-0.4253173269` | `1.068845446` | `0.1207570082` |
| `3` | `1.590072607` | `11.93313653` | `10.9133716` | `-5.267126294` | `-0.1456538551` | `0.09267518617` | `3.3833651` | `0.2358404874` |
| `4` | `0.9312358933` | `8.897493787` | `4.820579709` | `0.887094059` | `0.3978560338` | `-0.0865210874` | `3.050683564` | `0.4500648297` |
| `5` | `0.2119713954` | `3.72208732` | `2.879465217` | `2.051847058` | `0.6856389863` | `-0.9327321363` | `1.185800105` | `1.334764233` |
| `6` | `1.081990326` | `9.668591177` | `9.083020545` | `3.475341044` | `0.5803257099` | `-0.6310640004` | `2.715916705` | `1.047741743` |
| `7` | `0.5545801405` | `6.637962838` | `5.1349628` | `3.51391004` | `0.7324825156` | `0.4107141653` | `2.080764194` | `0.259580887` |
| `8` | `0.6453613176` | `7.239423951` | `6.650723895` | `3.941249469` | `0.6958556296` | `0.9799080533` | `1.792200072` | `0.2331578718` |
| `9` | `1.586641813` | `11.91917651` | `3.61918617` | `0.3355806563` | `0.3338258244` | `0.3630531417` | `3.977174094` | `0.02772336892` |
| `10` | `1.416654641` | `11.20751815` | `10.32518659` | `7.572529643` | `0.850108679` | `0.3400172478` | `2.805187486` | `0.3886378738` |
| `11` | `0.8074986294` | `8.216505386` | `6.610678621` | `5.150367074` | `0.8069855998` | `-0.1066968817` | `2.287220053` | `0.7110367873` |
| `12` | `0.846104217` | `8.434248557` | `7.338094939` | `6.530142851` | `0.9042285995` | `0.6645450333` | `2.00057451` | `0.1777811017` |
| `13` | `1.203423441` | `10.25134956` | `8.29606774` | `0.9277568316` | `0.3817039989` | `0.2975566459` | `3.366928289` | `0.07861499524` |
| `14` | `1.420406903` | `11.22367435` | `9.210218874` | `2.176550828` | `0.3296459483` | `-0.03210772164` | `1.852933896` | `0.3435678307` |
| `15` | `0.6614900621` | `7.341747623` | `5.300134325` | `-5.178181321` | `-0.3876191326` | `0.6585487931` | `1.944760343` | `0.9754511965` |
| `16` | `1.867150723` | `13.01474089` | `9.308283404` | `-3.332522437` | `-0.02637461415` | `0.7484732956` | `2.962889054` | `0.7745785503` |
| `17` | `1.002288712` | `9.268140534` | `8.546128791` | `3.083814245` | `0.5873915008` | `-0.2590568802` | `2.947604234` | `0.7298518125` |
| `18` | `0.5165721814` | `6.371585238` | `4.954108499` | `0.5102521964` | `0.3782128948` | `0.4631702001` | `2.277776396` | `0.07946375178` |
| `19` | `0.4035211103` | `5.515211435` | `4.016011672` | `-2.79561037` | `-0.1774327253` | `0.6502082898` | `1.639598649` | `0.8149127252` |
| `20` | `1.355217422` | `10.93987753` | `9.24064912` | `8.454184062` | `0.912726721` | `-0.5706851448` | `2.443661209` | `1.09565094` |
| `21` | `0.9628070982` | `9.063870182` | `7.459928751` | `1.081274228` | `0.3612774326` | `-0.5513061713` | `2.554574953` | `0.8582884555` |
| `22` | `0.4892819963` | `6.17422515` | `2.967431673` | `-0.07029392294` | `0.2636658638` | `-0.3894488968` | `1.961892194` | `0.6315316306` |
| `23` | `0.2958960617` | `4.579110674` | `4.130038067` | `0.9865701441` | `0.4679530855` | `0.06271214141` | `1.62419191` | `0.3670413659` |
| `24` | `1` | `4` | `4` | `4` | `1` | `1` | `1` | `1.110223025e-16` |
| `25` | `1` | `4` | `4` | `-4` | `-0.6` | `1` | `1` | `1.371988681` |

**Table 20 (Package 460 — Piecewise-Flat Fold Geometry Control: Total Label Multiplicity (`3`) vs. Net Displacement (`1.5`) (`fold`)).**
*This kinematic fold example checks the area-formula multiplicity identity: integrated reentry multiplicity equals `3` (`variation` `0` exact), strictly exceeding net label shift `1.5` (`net` $`\le 2.221 \times 10^{-16}`$) via triple-counted interior labels (`m = 3` on `[0.5, 1]`). Audit maxima (`packet_460/raw/data.json`): `variation` `0` (exact), `net` $`\le 2.221 \times 10^{-16}`$.*

| Seg. | Left $`u_l`$ | Right $`u_r`$ | Mult. $`m`$ | $`n_z`$ | $`c`$ | $`\Delta t`$ |
|---:|---:|---:|---:|---:|---:|---:|
| `0` | `0` | `0.25` | `1` | `0.4` | `0` | `1` |
| `1` | `0.25` | `0.5` | `2` | `0.4` | `0.6` | `1` |
| `2` | `0.5` | `1` | `3` | `0.4` | `0.1` | `1` |
| `3` | `1` | `1.25` | `2` | `0.4` | `0.8` | `1` |
| `4` | `1.25` | `1.5` | `1` | `0.4` | `-0.1` | `1` |

**Table 21 (Package 460 — Direct ODE Arrival Times Across Weak ($`B = 0.1`$) and Front-Reversing Strong ($`B = 1`$) Pulses and Receding Screens $`b \in \{0, 0.5, 0.9\}`$ (`rays`)).**
*The strong pulse reverses the front (`cmin = -0.7502015961 < 0`) and amplifies screen delay by $`1/(1 - b)`$ (`2.039576984` at $`b = 0`$, arrival `4.039576984`, vs. `20.39576984` at $`b = 0.9`$, arrival `22.39576984`). Audit maxima (`packet_460/raw/data.json`): `arrival` $`\le 3.017 \times 10^{-12}`$, `profile` `0` (exact).*

| Amp. $`B`$ | Screen $`b`$ | Work $`Q`$ | Arrival Time `hit` | Min Speed $`c_{\min}`$ | Arrival Err |
|---:|---:|---:|---:|---:|---:|
| `0.1` | `0` | `0.02039576984` | `2.02039577` | `0.8690862163` | `1.190367249e-14` |
| `0.1` | `0.5` | `0.02039576984` | `2.04079154` | `0.8690862163` | `2.380734498e-14` |
| `0.1` | `0.9` | `0.02039576984` | `2.203957698` | `0.8690862163` | `1.185440635e-13` |
| `1` | `0` | `2.039576984` | `4.039576984` | `-0.7502015961` | `2.988720382e-13` |
| `1` | `0.5` | `2.039576984` | `6.079153968` | `-0.7502015961` | `5.995204333e-13` |
| `1` | `0.9` | `2.039576984` | `22.39576984` | `-0.7502015961` | `3.016253913e-12` |

**Table 22 (Package 460 — Compact Weak ($`\mathrm{strong} = 0`$) and Rescaled Strong ($`\mathrm{strong} = 1`$) Initial-Slice Lower Delay Shares Approaching `1` (`budgets`)).**
*Delay shares are computed from initial-slice work budgets and exact planar domains of dependence (smooth continuation to $`T`$ is proved asymptotically for large $`R`$ without a numerical threshold $`R_0`$). At $`R = 10000`$, the lower delay share reaches `0.9987067727` (weak) and `0.9907354185` (strong). Audit maxima (`packet_460/raw/data.json`): `quadrature` $`\le 3.398 \times 10^{-14}`$, `unit work` $`\le 1.111 \times 10^{-15}`$, `interior` $`\le 2.221 \times 10^{-16}`$, `delay fraction` $`\le 1.111 \times 10^{-15}`$.*

| Strong | $`R`$ | GL Order | $`B`$ | $`Q`$ | $`T`$ | Core Work | Edge Work | Scale $`\ell`$ | Delay Share `ratio` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0` | `100` | `96` | `0.003933650007` | `2.039576984` | `6.039576984` | `0.9914741776` | `0.00852582237` | `1` | `0.875329035` |
| `0` | `100` | `192` | `0.003933650007` | `2.039576984` | `6.039576984` | `0.9914741776` | `0.00852582237` | `1` | `0.875329035` |
| `0` | `1000` | `96` | `0.0003948832993` | `2.039576984` | `6.039576984` | `0.9991426738` | `0.0008573261697` | `1` | `0.9871103209` |
| `0` | `1000` | `192` | `0.0003948832993` | `2.039576984` | `6.039576984` | `0.9991426738` | `0.0008573261697` | `1` | `0.9871103209` |
| `0` | `10000` | `96` | `3.950357359e-05` | `2.039576984` | `6.039576984` | `0.9999142197` | `8.578029648e-05` | `1` | `0.9987067727` |
| `0` | `10000` | `192` | `3.950357359e-05` | `2.039576984` | `6.039576984` | `0.9999142197` | `8.578029648e-05` | `1` | `0.9987067727` |
| `1` | `100` | `96` | `1` | `2.039576984` | `6.039576984` | `64075.20069` | `5316.609413` | `0.02433495764` | `0.8152141053` |
| `1` | `100` | `192` | `1` | `2.039576984` | `6.039576984` | `64075.20069` | `5316.609413` | `0.02433495764` | `0.8152141053` |
| `1` | `1000` | `96` | `1` | `2.039576984` | `6.039576984` | `6407520.069` | `165582.4155` | `0.005338384679` | `0.9630697812` |
| `1` | `1000` | `192` | `1` | `2.039576984` | `6.039576984` | `6407520.069` | `165582.4155` | `0.005338384679` | `0.9630697812` |
| `1` | `10000` | `96` | `1` | `2.039576984` | `6.039576984` | `640752006.9` | `5210834.928` | `0.001156815648` | `0.9907354185` |
| `1` | `10000` | `192` | `1` | `2.039576984` | `6.039576984` | `640752006.9` | `5210834.928` | `0.001156815648` | `0.9907354185` |

---

<a id="p461"></a>
## 9. Package 461: Single-Slice Velocity Recovery, Post-Interaction Hidden-Velocity Recurrence, and Open-Line Two-Slice Rigidity

### 9.1 Tier I — Exact Continuum Theorems (Package 461 `SLICE.md`, `RETURN.md`, `NEAR.md`, `LINE.md`, `CONTROL.md`, `REJECTED.md`)

On a spatial slice in common laboratory axes, observe the full triple $`(N, T^{\mu\nu}, F_{\mu\nu})`$ where $`T^{\mu\nu} = \eta^{\mu\nu} - \sqrt{D}\,g^{\mu\nu}`$ (including transverse stresses even for 1D fields) and $`F_{\mu\nu} = N\cdot(N_\mu \times N_\nu)`$ includes temporal components $`F_{ti}`$.

**Theorem 9.1 (Exact Single-Slice Velocity Recovery, Plateau-Direction Freedom, and Post-Interaction Hidden-Velocity Recurrence).**
1. *(Exact algebraic inversion and residual freedom, `SLICE.md`.)* Setting $`C = \eta^{-1} - T`$ yields $`D = -\det C`$ and $`dN^\top dN = \sqrt{D}\,C^{-1} - \eta`$. Whenever $`G = d_x N`$ has $`G_i \neq 0`$ (rank $`\ge 1`$), $`V = N_t|_x`$ is recovered uniquely without reflection ambiguity via
   ```math
   V = \frac{(V\cdot G_i)G_i - F_{ti}(N \times G_i)}{\lvert G_i\rvert^2}, \qquad \sum_i\bigl(\lvert\Delta g_{ti}\rvert^2 + \lvert\Delta F_{ti}\rvert^2\bigr) = \lvert G\rvert^2\lvert\Delta V\rvert^2.
   ```
   Hence two smooth histories sharing $`(N, T^{\mu\nu}, F_{\mu\nu})`$ on a slice can differ in $`V`$ **precisely** by the direction of $`V`$ on open plateaus where $`N = \mathrm{const}`$ and $`0 < \lvert V\rvert < 1`$ (seen immediately by local internal current $`N \times \Pi`$, and by $`\partial_t F_{ti}|_0 = r^2\partial_i\alpha`$ where the direction angle $`\alpha`$ varies and $`r=\lvert V\rvert`$). Without such plateaus, the smooth evolution is unique; at small nonzero $`G = O(\epsilon)`$, recovery is unique but ill-conditioned.
2. *(Post-interaction hidden-velocity recurrence on open windows, compact 3D releases, and the circle, `RETURN.md`, `NEAR.md`.)* In planar conformal coordinates $`ds = h\,dx - j\,dt`$ (Paper CII, Package `411`), $`X_{tt} = X_{ss}, M_{tt} - M_{ss} = -(\lvert M_t\rvert^2 - \lvert M_s\rvert^2)M`$, $`(X_t \pm X_s)^2 + \lvert M_t \pm M_s\rvert^2 = 1`$, $`\sqrt{D} = (X_s^2 + \lvert M_s\rvert^2)/X_s`$. Use $`x=X(t,s)`$, $`M=N(t,X)`$, and $`\gamma_i(p)=n\cos p+e_i\sin p`$ for unit $`e_i\perp n`$. Take smooth, sufficiently small profiles of half-width below $`d/4`$ with $`2\sup |f_i'|<1`$, zero values and nonzero derivatives at their centres. Use identical translated lateral profiles. Placing disjoint compactly supported profiles $`A`$ ($`\sigma = -1, M = n, V = 2f_A' e_A`$) at $`s = \pm d`$ around a shared static spatial profile $`B`$ ($`\sigma = +1, M = \gamma_B(2f_B), V = 0`$) at $`s = 0`$ gives identical initial $`(N, T, F)`$, identical work, zero momentum, zero total internal charge, and identical $`(X, h, j)`$ globally for all time across different $`e_A`$. With $`a=f_A'(0)`$, $`b=f_B'(0)`$ in centred coordinates and $`w=X_s>0`$, at the first centre meeting ($`t = d/2, s = d/2`$), the area form and transverse stress together reveal the direction relative to $`e_B`$. Both change for a parallel versus perpendicular comparison:
   ```math
   F_{tx} = \frac{2ab}{w}\,n\cdot(e_A \times e_B), \qquad \sqrt{D} = w + \frac{a^2 + b^2 + 2ab\,e_A\cdot e_B}{w}.
   ```
   At $`t = d`$, the inward halves of the two lateral $`A`$ packets meet over $`\lvert s\rvert < d/4`$ (where $`B`$ originally had $`G \neq 0`$ near the centre), re-creating exact $`M = n, M_s = 0, V = 2f_A'(s)e_A`$ — an exact $`(N, T, F)`$-hidden velocity mismatch — (a) locally on the open line (with differing outgoing $`N`$ tails at the flanks, while $`T, F`$ match everywhere), (b) locally on a finite horizon in a compact finite-work 3D release (via transverse cutoff for small fixed profiles), and (c) **globally on the entire `4d`-periodic circle** $`(B_0, A, B_1, A)`$ in the $`s`$ coordinate, recurring at $`t = d`$, re-appearing at $`t = 3d/2`$, and returning at $`t = 4d`$. Allowing the two lateral $`A`$ directions $`e_\pm`$ to differ by angle $`\delta`$ leaves all initial $`(N, T, F)`$ and budgets unchanged yet yields at $`(t = d, s = 0)`$:
   ```math
   \lvert N_x\rvert = \frac{2\lvert a\rvert}{w}\lvert\sin(\delta/2)\rvert, \qquad \lvert V\rvert = 2\lvert a\rvert\lvert\cos(\delta/2)\rvert, \qquad F_{tx} = -\frac{2a^2}{w}\,n\cdot(e_+ \times e_-),
   ```
   interpolating from pure hidden velocity ($`\delta = 0`$) to pure spatial gradient ($`\delta = \pi`$, both having $`F_{tx} = 0`$).

**Theorem 9.2 (Open-Line Finite-Work Two-Slice Rigidity vs. $`L^\infty`$-Near High-Frequency Escape).**
1. *(Exact global two-slice uniqueness and total-variation stability on the open line, `LINE.md`.)* Let two smooth free planar $`D > 0`$ solutions exist on $`[0, T] \times \mathbb{R}`$ ($`T > 0`$) with finite initial work $`E`$ per unit transverse area and identical initial $`(N, h, j)`$. Setting $`P_i = (\partial_t + \partial_s)M_i, Q_i = (\partial_t - \partial_s)M_i`$ ($`\int(a^2 + b^2)\,ds \le 4E`$) and $`F(s) = \int_0^T(\lvert P_1 - P_2\rvert^2 + \lvert Q_1 - Q_2\rvert^2)\,dt`$, blockwise characteristic energy estimates on $`[l, l + T]`$ from the vanishing right tail ($`F \in L^1`$) prove:
   - If $`N_1(T, \cdot) \equiv N_2(T, \cdot)`$ across the entire open line (no second $`T^{\mu\nu}`$, no $`F_{\mu\nu}`$, and no compact support assumed), then **$`N_1 \equiv N_2`$ on the entire strip $`[0, T] \times \mathbb{R}`$**.
   - Quantitatively, without requiring exact second-slice equality,
     ```math
     \sup_{s \in \mathbb{R}} F(s) \le 8\exp\bigl(512 T E + 3072 T^3 E\bigr)\int_{\mathbb{R}}\lvert\partial_x(N_1 - N_2)(T, x)\rvert\,dx.
     ```
2. *(Failure of uniform $`L^\infty`$ closeness to replace total variation, `NEAR.md`.)* Choosing $`f_k(r) = (\lambda_k/k)\eta(r)\sin(kr)`$ at fixed work $`E`$ gives exact $`\Delta T^{\mu\nu} = \Delta F_{\mu\nu} = 0`$ everywhere at $`t = d`$ and uniform smallness $`\|\Delta N\|_\infty \le 2\lambda_k/k \to 0`$ at $`t = d`$ ($`\le 4\lambda_k/k`$ over the entire history), while maintaining uniform $`O(1)`$ central hidden velocity difference, $`O(1)`$ first centre-meeting $`(T, F)`$ contrast, and $`O(1)`$ total variation on the outer tails.
3. *(Preserved numerical scheme contrast, `CONTROL.md`.)* On the `4d`-periodic circle test, the initial 4th-order centered finite-difference solver (`raw/centered.json`) **FAILED** two preregistered tolerances at $`n = 1024`$ (`dV` error `0.004062967258 > 0.003` at $`t = 1`$, non-halving observable error, and constraint drift `0.04439941467`); exact characteristic advection with RK4 source integration on identical grids, profiles, times, and thresholds (`raw/data.json`) **PASSED** all criteria cleanly. $`\square`$

### 9.2 Tier II — Verified Numerical Certificates (Package 461 `raw/centered.json`, `raw/data.json`, Tables 23–27)

**100%** of `angles` (`5` rows), **100%** of `tail` (all `6` rows across $`n = 8192, 16384`$), **100%** of `n = 512` `wave` in **both** `raw/centered.json` and `raw/data.json`, and deterministic rank-`0, 1, 2` `local` jets are recomputed independently from scratch in pure Python stdlib; the PCG64 `24`-jet `local` table and the finer $`n = 1024`$ `wave` rows are audited directly against `packet_461/raw/centered.json` and `packet_461/raw/data.json`.

**Table 23 (Package 461 — Single-Slice Algebraic Recovery and Exact Error Law Stratified by Rank of $`G = d_x N`$ (`local`)).**
*For rank `1` and `2` (`8` jets each), $`V`$ is reconstructed uniquely (`reconstruction` $`\le 9.238 \times 10^{-14}`$); for rank `0` (`8` jets), both sides of the error law vanish identically while the metric inversion error stays $`\le 5.552 \times 10^{-17}`$. Audit maxima (`packet_461/raw/data.json`): `reconstruction` $`\le 9.238 \times 10^{-14}`$, `projection` $`\le 1.038 \times 10^{-12}`$.*

| Rank of $`G`$ | Count | Max Recon. `err` | Max $`\lvert\mathrm{lhs} - \mathrm{rhs}\rvert`$ | Max `rhs` |
|---:|---:|---:|---:|---:|
| `0` | `8` | `5.551115123e-17` | `0` | `0` |
| `1` | `8` | `9.237055565e-14` | `1.037392394e-12` | `77.75451615` |
| `2` | `8` | `8.881784197e-15` | `1.065814104e-14` | `32.06381162` |

**Table 24 (Package 461 — Second-Contact Angle Sweep $`\delta \in [0, \pi]`$ Interpolating Pure Hidden Velocity ($`\delta = 0`$) to Pure Spatial Gradient ($`\delta = \pi`$) (`angles`)).**
*At $`a = 0.18`$, both endpoints $`\delta = 0`$ and $`\delta = \pi`$ give vanishing $`F_{tx}`$ (`0` and `-8.506020331e-18`), while transverse stress shifts monotonically from `+0.06704769682` to `-0.07186615714`. Audit maxima (`packet_461/raw/data.json`): `angle G` $`\le 6.939 \times 10^{-18}`$, `angle V` $`\le 5.552 \times 10^{-17}`$, `angle F` $`\le 1.541 \times 10^{-33}`$, `angle stress` $`\le 1.735 \times 10^{-16}`$.*

| Angle $`\delta`$ | $`\lvert N_x\rvert`$ | $`\lvert V\rvert`$ | $`F_{tx}`$ | $`T^{yy}`$ |
|---:|---:|---:|---:|---:|
| `0` | `0` | `0.36` | `0` | `0.06704769682` |
| `0.001` | `0.0001929359002` | `0.359999955` | `-6.945691541e-05` | `0.0670476621` |
| `0.3` | `0.05766396364` | `0.3559575881` | `-0.02052592542` | `0.06394550661` |
| `1.3` | `0.2335243777` | `0.2865901675` | `-0.06692579053` | `0.01617041645` |
| `3.141592654` | `0.3858718166` | `2.204364238e-17` | `-8.506020331e-18` | `-0.07186615714` |

**Table 25 (Package 461 — Preserved Initial 4th-Order Centered Finite-Difference Circle Evolution: Recorded `FAIL` Control (`raw/centered.json`, `CONTROL.md`)).**
*At $`n = 1024, t = 1`$, central velocity difference `0.5050539152` deviates from exact $`0.36\sqrt{2} = 0.5091168825`$ by `0.004062967258 > 0.003` (failing the preregistered threshold and halving test), with constraint error reaching `0.04439941467` at $`t = 1.5`$.*

| $`n`$ | $`t`$ | $`\Delta N`$ | $`\Delta T`$ | $`\Delta F`$ | $`\Delta V`$ | Contact $`\Delta F_{tx}`$ | Contact $`\Delta T^{yy}`$ | Constr. `err` | Deriv. `grad` | Min $`w`$ | Min $`D`$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `512` | `0` | `0` | `0` | `0` | `0.5091168825` | `0` | `0` | `2.220446049e-16` | `0.003056592674` | `0.8437130574` | `0.7118517233` |
| `512` | `0.5` | `0.01490075643` | `0.1076214828` | `0.1076168795` | `0.2495699787` | `-0.04216180618` | `0.0421614618` | `0.07584277118` | `0.003056592674` | `0.8887435866` | `0.8047025015` |
| `512` | `1` | `0.0006262155321` | `0.001451403737` | `0.0009082931354` | `0.5051194145` | `-0.0004932141005` | `1.197617758e-07` | `0.09239692541` | `0.003056592674` | `0.8437130574` | `0.7298223228` |
| `512` | `1.5` | `0.01484241973` | `0.09805975338` | `0.0980560563` | `0.2515700558` | `-0.03108294073` | `0.03108085236` | `0.1061375186` | `0.003056592674` | `0.8887435866` | `0.8225816223` |
| `1024` | `0` | `0` | `0` | `0` | `0.5091168825` | `0` | `0` | `2.220446049e-16` | `0.0007312553916` | `0.8418533459` | `0.7087170559` |
| `1024` | `0.5` | `0.01485657623` | `0.1128728747` | `0.1128707043` | `0.2599036796` | `-0.04550529292` | `0.04550529818` | `0.02856545445` | `0.0007312553916` | `0.8874405832` | `0.797519636` |
| `1024` | `1` | `0.0001836876906` | `0.0001690018445` | `0.0001345438397` | `0.5050539152` | `4.582280463e-05` | `7.888696363e-10` | `0.03927174748` | `0.0007312553916` | `0.8418533459` | `0.6928551548` |
| `1024` | `1.5` | `0.01485463532` | `0.1154571779` | `0.1154595485` | `0.2616823475` | `-0.033850418` | `0.03385035413` | `0.04439941467` | `0.0007312553916` | `0.8874405832` | `0.7926958248` |

**Table 26 (Package 461 — Exact Characteristic-Advection + RK4 Circle Evolution on Unchanged Inputs: Recorded `PASS` Control (`raw/data.json`)).**
*At $`n = 1024`$, observable errors drop cleanly below $`4.366 \times 10^{-7}`$ (second global coincidence at $`t = 1`$: $`\Delta N = 4.365738045 \times 10^{-7}`$, $`\Delta T = 8.10150147 \times 10^{-9}`$, $`\Delta F = 8.053393402 \times 10^{-11}`$, central $`\Delta V = 0.5091168813`$; visible contacts at $`t = 0.5`$ and $`t = 1.5`$: $`\Delta F_{tx} = -0.04538470204, -0.03380953803`$ and $`\Delta T^{yy} = +0.04538470162, +0.03380953774`$), with $`w > 0.84`$ and $`D > 0.70`$ throughout. Audit maxima (`packet_461/raw/data.json`): `observables 1024` $`\le 4.366 \times 10^{-7}`$, `constraints 1024` $`\le 1.693 \times 10^{-5}`$, `spatial derivative 1024` $`\le 7.313 \times 10^{-4}`$.*

| $`n`$ | $`t`$ | $`\Delta N`$ | $`\Delta T`$ | $`\Delta F`$ | $`\Delta V`$ | Contact $`\Delta F_{tx}`$ | Contact $`\Delta T^{yy}`$ | Constr. `err` | Deriv. `grad` | Min $`w`$ | Min $`D`$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `512` | `0` | `0` | `0` | `0` | `0.5091168825` | `0` | `0` | `2.220446049e-16` | `0.003056592674` | `0.8437130574` | `0.7118517233` |
| `512` | `0.5` | `0.0148568802` | `0.1080748775` | `0.1080731994` | `0.2596155004` | `-0.04538466122` | `0.04538469792` | `0.0001740298186` | `0.003056448363` | `0.8887435866` | `0.8059544232` |
| `512` | `1` | `3.560552809e-06` | `6.271375854e-07` | `1.357380451e-09` | `0.5091168459` | `-1.691694966e-11` | `6.0459312e-09` | `0.0002531482822` | `0.002139490536` | `0.8437130574` | `0.7118512382` |
| `512` | `1.5` | `0.01486043289` | `0.1080749857` | `0.1080732006` | `0.2612939702` | `-0.03380950974` | `0.03380953008` | `0.0003695574945` | `0.003056491924` | `0.8887435866` | `0.8059542944` |
| `1024` | `0` | `0` | `0` | `0` | `0.5091168825` | `0` | `0` | `2.220446049e-16` | `0.0007312553916` | `0.8418533459` | `0.7087170559` |
| `1024` | `0.5` | `0.0148553274` | `0.1094117619` | `0.1094093699` | `0.2596156592` | `-0.04538470204` | `0.04538470162` | `1.623508412e-05` | `0.0007056407846` | `0.8874405832` | `0.8038162726` |
| `1024` | `1` | `4.365738045e-07` | `8.10150147e-09` | `8.053393402e-11` | `0.5091168813` | `-1.047296358e-12` | `1.193179999e-10` | `3.387298684e-06` | `0.0004939530241` | `0.8418533459` | `0.7087170519` |
| `1024` | `1.5` | `0.01485576369` | `0.1094117627` | `0.1094093721` | `0.2612941351` | `-0.03380953803` | `0.03380953774` | `1.69259398e-05` | `0.0007056387402` | `0.8874405832` | `0.8038162711` |

**Table 27 (Package 461 — Fixed-Work ($`E = 0.022`$) High-Frequency Open-Line Escape: Vanishing $`\|\Delta N\|_\infty`$ vs. $`O(1)`$ Hidden Velocity and Tail Variation (`tail`)).**
*As $`k`$ increases from `128` to `2048`, uniform tail discrepancy drops by a factor of `16` (`0.002147905197` to `0.0001346638229`), while central hidden velocity contrast stays near `0.5515830312` and outer total variation stays near `0.0526748588`. Audit maxima (`packet_461/raw/data.json`): `budget` $`\le 3.470 \times 10^{-18}`$, `hidden` `0` (exact), `quadrature` `0` (exact).*

| $`k`$ | $`n`$ | $`\lambda_k`$ | $`E(\lambda_k)`$ | $`E(0.18)`$ | Peak Slope | $`\lVert\Delta N\rVert_\infty`$ | Tail Variation | Center $`\lvert\Delta V\rvert`$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `128` | `8192` | `0.1944062677` | `0.022` | `0.01878120562` | `0.1944062136` | `0.002147904483` | `0.05302290302` | `0.5498639607` |
| `128` | `16384` | `0.1944062677` | `0.022` | `0.01878120562` | `0.1944062542` | `0.002147905197` | `0.05302290806` | `0.5498639607` |
| `512` | `8192` | `0.1949749789` | `0.022` | `0.01866844589` | `0.1949741117` | `0.0005385473655` | `0.05270209926` | `0.551472519` |
| `512` | `16384` | `0.1949749789` | `0.022` | `0.01866844589` | `0.1949749125` | `0.0005385471328` | `0.05270230895` | `0.551472519` |
| `2048` | `8192` | `0.1950140509` | `0.022` | `0.01866073084` | `0.1950140316` | `0.0001346638134` | `0.05267490107` | `0.5515830312` |
| `2048` | `16384` | `0.1950140509` | `0.022` | `0.01866073084` | `0.1950140461` | `0.0001346638229` | `0.0526748588` | `0.5515830312` |

---

## 10. Structural Synthesis Across Packages 454–461

Uniting Packages `454–461` exposes three tightly linked structural laws governing transport, causal horizons, and hidden-state observability inside the unmodified pure-root action $`\mathcal{L}_0 = 1 - \sqrt{D}`$:

1. **Null-weight transport vs. field-level memory on rotating holomorphic columns (§§2–3):** Above a rotating degree-$`d \ge 2`$ holomorphic column, the exact finite-amplitude null weight $`\mathcal{P} = e - p_z - F_{xy}`$ (paired with the area-subtracted current $`j^{\mathrm{full}}`$) has a quadratic expansion whose linearized evolution closes on the defect pair $`(w, f)`$, yet forgets $`2d`$ holomorphic directions per Bloch block and hides linear-in-$`s`$ field growth on the exact spectral sheets $`k = \Omega\,\mathrm{eig}\,A_\kappa`$. Even at fixed degree $`d = 2`$, stereographic scale controls both the number of small positive-weight branches (`2` linear at $`\sigma = 0`$ vs. `1` quadratic with sign reversal at fixed sufficiently small $`\sigma \neq 0`$ for $`\Omega\ne0`$) and the first nonlinear rotational coupling $`-i g(\mathrm{Im}\,Z)V`$ on $`O(1/\epsilon)`$ intervals — where closing the corotated map itself singles out the unique pendulum modulus $`2\mathsf{E}(m_*) = \mathsf{K}(m_*)`$ invisible to velocity return, energy, and flux alone.
2. **Causal cones, repeated ray crossings, periodic linked collars, and work/charge budgets (§§4, 6–8):** Pointwise work flux and causal ray cones separate sharply across fixed and moving boundaries via $`h_0 c_\pm = j_n \pm W`$. While radial symmetry forces finite smooth lifetime under inward trapping (§4), breaking radial symmetry opens spheres (eliminating all closed trapped surfaces on a slice) and tori (turning a null ray outward even with strictly inward work flux, §4), permits any finite number of repeated single-geodesic crossings across a fixed linked $`\lvert H\rvert = 1`$ torus at strictly growing interior work (§6), and enables freely evolving $`\lvert H\rvert = 1`$ periodic linked collars over any finite cycle count with either exact interior return, hidden interior non-return at matched integrals, or steady secular transfer from zero initial charge, with $`J_{z,U}=-\sigma Q_U`$ and absolute axial charge capped by $`\sqrt{E_U(E_U + 2\lvert U\rvert)}`$ (§7). Globally, the same moving-front work density $`W - c`$ bounds the $`L^1_y`$ maximal first-arrival delay across all distances and folds sharply by the forward initial work $`E_+`$ (§8).
3. **Inverse readout, hidden Cauchy degrees of freedom, and sharp norm thresholds (§§5, 9):** Both planar great-circle probe scattering (§5) and single-slice $`(N, T^{\mu\nu}, F_{\mu\nu})`$ observation (§9) exhibit exact algebraic inversion coupled to sharp topological and functional-analytic thresholds. One probe fixes $`Q`$ up to $`2\pi\mathbb{Z}h`$ (unique below length $`\pi`$), while two nonparallel probes recover $`Q`$ completely — yet finite noise destroys uniform Lipschitz stability at capped length and allows complete sign hiding without a length cap (§5). Similarly, $`(N, T^{\mu\nu}, F_{\mu\nu})`$ fixes $`V`$ uniquely wherever $`\mathrm{rank}\,G \ge 1`$, leaving only plateau directions that can become visible during interaction and then re-hide locally in 1D/3D or globally on a circle — whereas on the whole finite-work open line with matching initial $`(N,h,j)`$, exact second-slice coincidence of $`N`$ alone enforces global uniqueness, governed sharply by total variation rather than $`L^\infty`$ closeness (§9).

---

## 11. Tier III — Unified Exclusion & `OPEN` Ledger (Packages 454–461)

All `32` open mathematical problems sealed verbatim in `packet_454..461/OPEN.md` are preserved without overclaiming closure, alongside the explicit exclusion boundaries recorded in `packet_454..461/REJECTED.md` (no eternal periodicity or dynamical attraction in §§3, 7, 9; no global smooth trap-free existence or deep-interior work escape in §§4, 6; no uniform Lipschitz noise stability or unrestricted-length sign guarantee in §5; no single-point delay bound without null-set exclusion in §8; no global 3D two-slice rigidity in §9; and preservation of the failed 4th-order centered solver record `packet_461/raw/centered.json` and `packet_461/CONTROL.md` alongside the passing characteristic solver `packet_461/raw/data.json`).

**Table 28 (Unified `32`-Item `OPEN` Ledger Across Packages `454–461`).**
*Every row binds verbatim to its bundled `packet_<NNN>/OPEN.md` source inside `PAPER_CVIII_PRIMARY_INPUTS.zip` and carries status `OPEN`.*

| Open ID | Pkg | Unresolved Pure-PDE Problem | Archive Source | Status |
|---|---:|---|---|---|
| `OPEN-454.1` | 454 | Classify the possible dimension of $`Z = \ker(\Omega A_0)`$ and the full family of first-order transport matrices $`X, Y`$ across arbitrary degree $`d \ge 2`$ and flat torus lattices beyond the two degree-two regimes. | `packet_454/OPEN.md` | OPEN |
| `OPEN-454.2` | 454 | Compute the exact elliptic coefficient $`\eta`$ and higher-order eigenprofiles explicitly on the symmetric degree-two torus, and control both nearby modes jointly in the combined limit $`(\sigma, \kappa) \to (0, 0)`$. | `packet_454/OPEN.md` | OPEN |
| `OPEN-454.3` | 454 | Determine the nonlinear fate of the linear growth of $`q`$ on stationary-pair sheets once $`q`$ reaches $`O(1)`$ amplitude, controlling the null-weight-invisible holomorphic directions under full evolution. | `packet_454/OPEN.md` | OPEN |
| `OPEN-454.4` | 454 | Determine which finite-work localized sources excite each branch on the continuous spectrum and whether inverse division by $`\nu`$ remains integrable across the exceptional stationary sheets. | `packet_454/OPEN.md` | OPEN |
| `OPEN-455.1` | 455 | Compute the next-order closure error beyond $`2\mathsf{E}(m_*) = \mathsf{K}(m_*)`$ and determine whether period and data shifts cancel it to yield an exact periodic solution of the full root PDE. | `packet_455/OPEN.md` | OPEN |
| `OPEN-455.2` | 455 | Determine the stability of the closed leading-order pendulum orbit against general perturbations breaking single-argument dependence and against small nonzero longitudinal wavenumbers $`k \neq 0`$. | `packet_455/OPEN.md` | OPEN |
| `OPEN-455.3` | 455 | Determine the evolution of an unprepared fast component of the same amplitude as the slow pair and the $`O(1)`$ map-displacement regime left open beyond $`O(\epsilon)`$ slow intervals. | `packet_455/OPEN.md` | OPEN |
| `OPEN-455.4` | 455 | Determine how the number of independent nonlinear velocity-rotation couplings changes for other holomorphic symmetries or degrees $`d > 2`$ via the general holomorphic-curve derivative operator. | `packet_455/OPEN.md` | OPEN |
| `OPEN-456.1` | 456 | Determine whether any smooth compact-support release starting from a closed inward-trapped surface opens and remains globally smooth and trap-free for all future time. | `packet_456/OPEN.md` | OPEN |
| `OPEN-456.2` | 456 | Determine whether a causal ray can exit from a fixed finite depth relative to domain size and carry out a finite fraction of the interior work while $`D`$ stays uniformly positive. | `packet_456/OPEN.md` | OPEN |
| `OPEN-456.3` | 456 | Determine which weakened symmetry classes below full radial symmetry still force a finite smooth lifetime under the cone transport law, especially single-great-circle maps with free angular gradients. | `packet_456/OPEN.md` | OPEN |
| `OPEN-456.4` | 456 | Determine whether transverse profile variations at fixed total initial mechanical budgets can reverse the opening sign on a closed surface. | `packet_456/OPEN.md` | OPEN |
| `OPEN-457.1` | 457 | Close the quantitative gap between the constructive finite-length stability estimate and the no-uniform-Lipschitz obstruction for optimal reconstruction error at fixed length cap $`L_*`$ and angle range $`T`$. | `packet_457/OPEN.md` | OPEN |
| `OPEN-457.2` | 457 | Determine whether a direct stable reconstruction algorithm exists for the third component of $`Q`$ modulo $`2\pi`$ from a single probe curve (uniqueness uses entire-function growth rather than an explicit series). | `packet_457/OPEN.md` | OPEN |
| `OPEN-457.3` | 457 | Determine how an unbounded probe angle range $`F \in [0, \infty)`$ under uniformly bounded measurement noise changes the sign-hiding obstruction, whose error estimate grows exponentially with $`T`$. | `packet_457/OPEN.md` | OPEN |
| `OPEN-457.4` | 457 | Classify all input-curve equivalences producing identical outgoing probe curves beyond reparametrization and exact backtracking segments. | `packet_457/OPEN.md` | OPEN |
| `OPEN-458.1` | 458 | Determine whether repeated opening and causal ray return on a fixed linked torus can arise from a fixed relative depth without prescribing matching normal velocity derivatives on the initial slice. | `packet_458/OPEN.md` | OPEN |
| `OPEN-458.2` | 458 | Determine whether a free release can reverse the work-flux sign repeatedly to repay the inflow accumulated during trapping, attaining the exact cycle-return flux integral balance. | `packet_458/OPEN.md` | OPEN |
| `OPEN-458.3` | 458 | Quantify how much of a finite-frequency, finite-work wave perturbation survives repeated null-geodesic crossings on the $`\epsilon`$-dependent scaling window. | `packet_458/OPEN.md` | OPEN |
| `OPEN-458.4` | 458 | Determine whether a regular colour-level moving boundary can itself close repeatedly when subluminal colour transport fails ($`b^2 + q^2/a^2 \ge 1`$) while staying inside the smooth $`D > 0`$ branch. | `packet_458/OPEN.md` | OPEN |
| `OPEN-459.1` | 459 | Determine whether exact local collar periodicity at fixed nonzero amplitude and period can survive past the causal transit time from the interior and exterior gluing regions. | `packet_459/OPEN.md` | OPEN |
| `OPEN-459.2` | 459 | Determine whether any dynamical self-restoration or orbital stability mechanism repairs perturbations directly inside the periodic linked collar. | `packet_459/OPEN.md` | OPEN |
| `OPEN-459.3` | 459 | Determine the sharp maximal smooth $`D > 0`$ lifetime of the steady charge-transferring collar ($`\eta \neq 0`$) and whether the capacity ceiling is approachable. | `packet_459/OPEN.md` | OPEN |
| `OPEN-459.4` | 459 | Identify sufficient interior observables guaranteeing full interior periodicity in the smooth non-analytic class after fast causal signals have crossed the domain. | `packet_459/OPEN.md` | OPEN |
| `OPEN-460.1` | 460 | Determine whether a finite first-arrival delay bound holds at a pre-specified single transverse point $`y_0`$ from total initial work $`E_+`$ alone under global smooth evolution (the $`L^1_y`$ bound permits a null exceptional set). | `packet_460/OPEN.md` | OPEN |
| `OPEN-460.2` | 460 | Determine whether strict inequality $`\int D_T\,d^2y < E_+`$ persists for every noncompact finite-work initial datum with $`E_+ > 0`$ when vacuum outside a compact set is dropped. | `packet_460/OPEN.md` | OPEN |
| `OPEN-460.3` | 460 | Determine whether near-saturation of $`E_+`$ by maximal delay enforces quantitative closeness to a counter-propagating planar wave beyond small integrated tangential cost and front tilt. | `packet_460/OPEN.md` | OPEN |
| `OPEN-460.4` | 460 | Classify the attainable finite or infinite label-reentry multiplicities $`m_T(y, u)`$ under free smooth PDE evolution beyond piecewise-flat kinematic fold geometry. | `packet_460/OPEN.md` | OPEN |
| `OPEN-461.1` | 461 | Determine whether the open-space finite-work two-slice uniqueness theorem extends to solutions with two or three active spatial coordinates where 1D conformal coordinates are absent. | `packet_461/OPEN.md` | OPEN |
| `OPEN-461.2` | 461 | Determine which norm weaker than total variation on the second slice controls the strip error under a quantitative high-frequency cap (uniform $`L^\infty`$ closeness of $`N`$ alone fails without such a cap). | `packet_461/OPEN.md` | OPEN |
| `OPEN-461.3` | 461 | Determine the nonlinear stability of repeated hidden-velocity recurrence on the circle under perturbations outside the exactly retraced great-circle arc family. | `packet_461/OPEN.md` | OPEN |
| `OPEN-461.4` | 461 | Determine whether a dynamical preparation can generate post-interaction hidden-velocity recurrence robustly from mismatched inputs without pre-aligned packet profiles. | `packet_461/OPEN.md` | OPEN |

---
