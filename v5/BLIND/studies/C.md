# Study C

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. Local notation, section and equation numbers belong to this study. Verify the action and the exterior in each argument. The common starting point is [A–C](../base/CORE.md). References to original tables and computations describe the source edition. A missing line is marked below.

## 1. Model Setup, Provenance, and Epistemological Framework

### 1.1 Unmodified Pure-Root Action, Conserved Currents, and Local Notation Policy

We study smooth classical maps $`N : \mathcal{M} \to S^2 \subset \mathbb{R}^3`$ ($`\lvert N\rvert = 1`$) on flat Minkowski spacetime $`(\mathbb{R}^{1,3}, \eta)`$ — or on a prescribed flat spatial cylinder $`\mathbb{R}_t \times S^1_{x,l} \times \mathbb{R}^d_y`$ ($`d = 1, 2`$) strictly in §§2–4 where periodicity is explicitly declared, and on open $`\mathbb{R}^{1,3}`$ with quiet asymptotic vacuum $`N \to e_3`$ in §§5–9 — using signature $`(-, +, +, +)`$ and the unmodified, potential-free determinantal root action at $`\alpha = 0`$:

```math
\mathcal{L}_0(N, \partial N) = 1 - \sqrt{D}, \qquad D = -\det(g_{\mu\nu}) > 0, \qquad g_{\mu\nu} = \eta_{\mu\nu} + \partial_\mu N \cdot \partial_\nu N.
```

In any local orthonormal frame of $`T_{N(t,\mathbf{x})} S^2`$, writing $`J_\mu = \partial_\mu N`$, spatial pullback matrix $`B = I_2 + J_{\mathrm{space}}^\top J_{\mathrm{space}}`$, and spacetime pullback matrix $`X = I_2 + J^\top \eta J`$, the matrix determinant lemma gives $`D = \det X > 0`$. Setting $`s = \sqrt{D}`$, canonical momentum $`\Pi = s X^{-1} J_0`$, and energy density $`e = T^{00}`$, the Euler–Lagrange PDE takes the equivalent covariant divergence and minimal-graph forms

```math
\partial_\mu(s g^{\mu\nu}\partial_\nu N) + s(g^{\mu\nu}\partial_\mu N\cdot\partial_\nu N) N = 0, \qquad g^{\mu\nu}(N_{\mu\nu} + (N_\mu\cdot N_\nu)N) = 0,
```

with exact vacuum-subtracted stress-energy tensor $`T^{\mu\nu}`$, spatial momentum density $`p_i`$, and internal $`SO(3)`$ Noether current $`\mathbf{J}^\mu`$

```math
T^{\mu\nu} = \eta^{\mu\nu} - s g^{\mu\nu}, \qquad (e + 1)^2 = \det B + \Pi^\top B \Pi, \qquad p_i = T^{0i} = -\Pi\cdot N_i, \qquad \mathbf{J}^\mu = -s g^{\mu\nu}(N\times\partial_\nu N),
```

satisfying $`\partial_\mu T^{\mu\nu} = 0`$ and $`\partial_\mu \mathbf{J}^\mu = 0`$ identically on every smooth solution.

**Explicit local symbol disambiguation across sections:** Because Packages `390–397` span cylinder relative cycles, diffraction modulation, axisymmetric rings, strong-field distortion invariants, Carleman weights, static exterior boundaries, and exterior optical geodesics, several letters carry distinct standard meanings in different sections and are explicitly re-declared at the start of each section:
- $`q`$ denotes the fixed squared cylinder wavenumber $`q = k^2 > 1/2`$ in §§2–3, the rescaled cubic NLS envelope $`q(Y, s)`$ in §4, and the principal singular-value distortion ratio $`q = x/y \ge 1`$ of $`X = I_2 + J^\top\eta J`$ in §6 (**never** Noether charge).
- $`s`$ denotes the scaled radial variable in §2, slow time $`-\tau/(2k)`$ in §4, fast time $`kt`$ in §5, the volume root $`s = \sqrt{D}`$ in §§5–6, and the signed toroidal distance coordinate $`s = \sqrt{(r - 3)^2 + z^2}`$ in §§8–9.
- $`m`$ denotes the $`d = 2`$ ground-state mass $`\int U^2`$ in §§4–5, the integer Carleman power exponent in §§7–8, the target-tilt factor $`\sqrt{1 - p^2}`$ in §2, and the poloidal boundary winding number $`m \to \infty`$ in §§8–9.
- $`p`$ denotes the rotating-frame cycle amplitude $`\sin\theta`$ in §§2–3, total slow momentum in §4, the radial metric factor $`(1 + \epsilon^2 Y_1)^{-1}`$ in §5, and the conserved azimuthal optical wave-momentum ratio $`L^2(\dot\varphi + A(\dot x))`$ in §9.
- $`B`$ denotes the spatial pullback matrix $`I_2 + J_{\mathrm{space}}^\top J_{\mathrm{space}}`$ in §1.1 and Theorem 6.2(2), the gyroscopic coupling operator in §3, the cubic mixed-harmonic corrector and moving finite-area window in §4, the autonomous free-fall NLS profile (Theorem 5.1) and volume trace invariant (Theorem 5.2) in §5, the distortion invariant $`2s - l`$ in Theorem 6.1, and the exterior boundary-layer profile $`m^2\delta^2 s^{-2m - 2}`$ in §9.

### 1.2 Sealed Provenance, Curated Archive, and Two-Tier Verification Scope

This Centennial 100th monograph is the series' fourth **eight-package** consolidation, uniting eight consecutive sealed preregistered primary packages (`original local review`):

- **Package 390** (`packet_390/`, sealed commit `df4e44572c0a2c5dd391742c572d6ab511192883`, preregistration `51665eafcb7dfe67b7eeb7dd00de7bf8e7cb90de`, stages `8665e3a24`, `10a9e93ea`, `33f73508c`, scientific parent `77deb571847f1e6b31ff4c20e4a898dbd0c3c06e`),
- **Package 391** (`packet_391/`, sealed commit `f35d0a023bdac44667b0fd9c8c52b9e1d535a07d`, preregistration `0a623df4cd50bdd65621dcfe12bbaac768a75ecd`, stages `7c74fe492`, `3ec4e0cea`, `e8f9f032d`, scientific parent `df4e44572c0a2c5dd391742c572d6ab511192883`),
- **Package 392** (`packet_392/`, sealed commit `28390f1ab158d0b1735f999bde1cf4365523a64b`, preregistration `e1807338f3678359ad9cc8393253194ce1fee3a0`, stages `01cf987a4`, `f51efd16d`, `dfef6c1d3`, scientific parent `f35d0a023bdac44667b0fd9c8c52b9e1d535a07d`),
- **Package 393** (`packet_393/`, sealed commit `d3c1201e1d06ce8c7ef855961ae77ac83cf25854`, preregistration `dbc648ae0701c1ef570e1633a5e94302b2d8974c`, stages `cc63bc7ad`, `0d0e01cd0`, `476b681c4`, scientific parent `28390f1ab158d0b1735f999bde1cf4365523a64b`),
- **Package 394** (`packet_394/`, sealed commit `a0bc2c8877b054e71cf47b218b081a8767892dbe`, preregistration `fb37f70f4d799d4b4b3a5a780976b0d12be99424`, stages `7ecbe5fd8`, `88bd4b2f2`, `c16f03ae6`, scientific parent `d3c1201e1d06ce8c7ef855961ae77ac83cf25854`),
- **Package 395** (`packet_395/`, sealed commit `c0562dfe79dd094e5c9920c648959dab0091d325`, preregistration `19e17a023a6fd8b08af27011d2b7f2199e937943`, stages `e0769f5a0`, `5cff18af4`, `a01c58785`, scientific parent `a0bc2c8877b054e71cf47b218b081a8767892dbe`),
- **Package 396** (`packet_396/`, sealed commit `e0296aeb2cb6e1d24de2b714e687588efc4346f9`, preregistration `082117f7e856cbabccabd42e6ba8639a9b69d6da`, stages `35a609cea`, `a4be09ccd`, `b595adbb4`, scientific parent `c0562dfe79dd094e5c9920c648959dab0091d325`),
- **Package 397** (`packet_397/`, sealed commit `85ed2d8ed1117eb575b30f3bd55a9fd314814399`, preregistration `a298e80dfb3389e016f8f784b44716c66a807a9b`, stages `998aea9be`, `defc69ad6`, `88f4c8723`, scientific parent `e0296aeb2cb6e1d24de2b714e687588efc4346f9`).

The accompanying archive `PAPER_C_PRIMARY_INPUTS.zip` is a deterministic **curated primary-evidence subset** bundling **57 of 154** source `SHA256SUMS` entries (`49` clean verbatim pure-PDE `.md` derivations, open ledgers, exclusion records, and test summaries plus all `8` clean verbatim primary numerical certificates `packet_390..397/raw/data.json`), together with all `8` clean verbatim package `SHA256SUMS` manifests and root `manifest.json` (`66` ZIP members total, fixed UTC timestamp `2026-12-16 00:00:00`, `extra_len=0`, zero macOS resource forks, zero staging placeholders). All `97` omitted entries — including seven glossary-linked setup derivations (`390/BAND.md`, `391/MODE.md`, `393/RING.md`, `394/DISTORTION.md`, `395/WEIGHT.md`, `396/EXTERIOR.md`, `397/LAYER.md`), two notes containing auxiliary comparison paragraphs (`390/EDGE.md`, `391/READOUT.md`), workflow-linked plans/readmes/reproduction/table notes, `INPUTS.sha256`, `source table`, and `science/*` scripts — are itemized by exact SHA-256 and concise neutral reason in `manifest.json`. None of the bundled JSON files contains auxiliary comparison keys or arrays. All omitted pure-PDE setups, theorems, proof sketches (including the exact target-tilt $`O(\sigma)`$ disk exclusion of `390/EDGE.md` and the quantile-velocity identity and great-circle counterexample of `391/READOUT.md`), and all `31` open questions are reproduced cleanly in Sections 2–11.

**Honest scope of independent recomputation vs. primary-archive audit (`verify_paper_c.py`):**

- **Recomputed independently from scratch in pure Python stdlib:**
  - *Package 390:* **100%** of all `even` and `odd` channel-contrast probes across both coarse and fine grids (`12` grid records, $`R = 12, 24, 48`$, exact Simpson quadrature of Richardson-extrapolated determinant second differences), **100%** of `ports` (both phase pairs, $`\lvert a\rvert^2 - \lvert b\rvert^2 = 1`$, incoming/outgoing waves, mean gain), plus an independent pure-stdlib RK4 shooting BVP check of the $`d = 2`$ Townes profile $`U`$ and Bessel $`J_0, J_1`$ evaluation reproducing the coarse $`R = 12`$ `circle` contrast and radial line integral $`\int U^2\,ds \approx 3.578647`$.
  - *Package 391:* **100%** of algebraic moment/frequency identities across all `4` `(R, n)` records plus an independent pure-stdlib RK4 shooting BVP ($`R = 14`$) and pure-stdlib tridiagonal / banded-saddle finite-volume solve at $`n = 1024`$ verifying $`M, I_r, I_6, E_1, \Omega/\sigma^{3/2}`$, inverse $`4\langle X, Z\rangle`$, scale-mode error, phase orthogonality, projection, and all `3` quantile radii and slopes.
  - *Package 392:* **100%** of all primary records — the exact integer Laurent polynomial identity test (`[[19, 0], [16, 0]]`), all `5` `cycle` cuts (peak, mass, moment, `delta`, and all `3` quantile radii via pure-stdlib `brentq` + composite Gauss–Legendre quadrature), all `10` `field` exponential-sum 2-jet rows ($`k = 1.0, 1.4`$, $`n = 4..8`$), and all `4` `gauss` rows ($`a = 1, 2`$, $`b = \pm 0.4`$).
  - *Package 393:* **100%** of `volume` (all `4` $`\delta = 1/8..1/64`$ Lorentzian `4×4` trace/eigenvalue checks), plus independent pure-stdlib RK4 shooting check of the $`L = 14`$ Townes mass $`m \approx 11.7008965`$, independent `residual` checks (`moving = False, True`), and independent `accel` equal-work slice check at $`L = 14, N = 512, n = 512, b = 1, 1.5`$.
  - *Package 394:* **100%** of all primary records — all `90` Lorentz-boosted `4×2` frames × `4` values of $`c`$ (`114` strict cases, `widest`, `minimum`, all `5` `distortion` error channels), all `7` `local` radial/cylindrical checks (`6` error channels and `minimum`), and all `6` `shells` rows ($`\delta = 0.2, 0.05, 0.01`$, $`N = 96, 192`$, pure-stdlib Gauss–Legendre + `brentq`).
  - *Package 395:* **100%** of all primary records — exact `Fraction` rational check of all `2898` geometric samples (`86` outside vertices, `819` boundary rays), and both $`N = 32, 64`$ quadrature grids across all `4` `weights` rows (pure-stdlib generalized Laguerre $`\alpha = 1/2`$ + Gauss–Legendre via symmetric tridiagonal QL), all `12` `log` rows, and all `3` `missing` negative-control rows (pure-stdlib Gauss–Hermite).
  - *Package 396:* **100%** of all primary records — all `4` `symbol` Schur-complement `4×4`/`3×3` matrix inversions ($`n = 0, 1, 7, 23`$) and all `8` `circles` boundary-curvature records (`one`, `two`, $`N = 128, 256`$, $`h = 2\times 10^{-4}, 5\times 10^{-5}`$).
  - *Package 397:* **100%** of all primary records — all `5` `model` conformal geodesic/curvature/Floquet records ($`m = 19, 73, 257, 1031, 4099`$) and all `20` `trial` records (`±m`, $`n = 64, 128`$, both finite-difference steps `0.01, 0.002` for `eighth` and `full` normal-bundle polarization holonomy).
- **Audited directly against archived `raw/data.json`:** the fine SciPy `solve_bvp` $`d = 2`$ `circle` probes of Package 390; the four SciPy `solve_bvp` `(R = 14, 18) × (n = 1024, 2048)` finite-volume records of Package 391; and the SciPy `solve_bvp` `cases` (`L = 14, 18`) `tests` and `acc` records of Package 393.

> [Line omitted in this extract.]

---

<a id="p390"></a>
## 2. Package 390: Symmetry Breaking, Threshold Confinement, and Radiative Gain on Cylinder Cycles

### 2.1 Tier I — Exact Continuum Theorems (Package 390 `BAND.md`, `EDGE.md`, `GAIN.md`, `PACKET.md`, `REJECTED.md`)

On the periodic-$`x`$ cylinder of period $`l = 2\pi/k`$ with fixed $`q = k^2 > 1/2`$ and $`d = 1, 2`$ open transverse coordinates $`y \in \mathbb{R}^d`$ (all integrals divided by $`l`$, and per unit third coordinate in $`d = 1`$), take the exact relative-cycle branch of Paper XCIX §9 at small $`\sigma = q - \omega^2 > 0`$, $`R = \sigma^{-1/2}`$. In rotating target coordinates $`N_1 + i N_2 = e^{i\omega t}(w_1 + i w_2)`$, $`N_3 = \sqrt{1 - \lvert w\rvert^2}`$, the stationary solution is $`w_0 = (p, 0)`$ with

```math
p = \sin\theta = R^{-1} A(y/R)\cos(kx) + O(R^{-3}), \qquad A = U/\sqrt{g}, \qquad g = \frac{q(2q - 1)}{2}, \qquad -\Delta U + U - U^3 = 0,
```

where $`U = \sqrt{2}\,\mathrm{sech}`$ in $`d = 1`$ and $`U`$ is the positive radial ground state in $`d = 2`$. Because the action is even in $`w`$, the coefficients of the linearization $`M v_{tt} + G v_t + L v = 0`$ ($`M = M^* > 0`$, $`G^* = -G`$, $`L = L^*`$) are $`l/2`$-periodic in $`x`$, splitting all perturbations cleanly into the prior odd-$`x`$-harmonic sector and the new **even-$`x`$-harmonic sector** ($`j = 0, \pm 2, \dots`$). Relative to the free vacuum operator ($`M_0 = 1, G_0 = 2\omega J, L_0 = -\partial_x^2 - \Delta_y - \omega^2`$, $`J(v_1, v_2) = (-v_2, v_1)`$), the perturbation operator $`V_\lambda`$ on $`e^{\lambda t}`$ has divergence-form coefficients $`O(R^{-2} e^{-c\lvert y\rvert/R})`$ obeying $`\lvert\langle f, V_\lambda v\rangle\rvert \le C R^{-2}\lVert f\rVert_b\lVert v\rVert_b`$ with $`b = (1 + \lvert y/R\rvert^2)^{-2}`$ and $`\lVert v\rVert_b = \lVert b v\rVert_2 + \lVert b\nabla_{x,y} v\rVert_2`$.

**Theorem 2.1 (Interior-Band Mode Exclusion, Exact Target-Tilt $`O(\sigma)`$ Disk Confinement, and Reflection-Odd Stability).**
Fix $`k`$ with $`q = k^2 > 1/2`$ and let $`\sigma = q - \omega^2 \downarrow 0`$, $`R = \sigma^{-1/2}`$, $`d \in \{1, 2\}`$.

1. *(Interior-band exclusion.)* Any localized $`H^1`$ eigenmode $`e^{(\gamma + i\nu)t} v`$ ($`\gamma > 0`$) satisfies $`\gamma^2 + \nu^2 \le \omega^2 + C R^{-2}`$. Using the $`j = 0`$ free resolvent bound $`C(1 + R/\kappa + \kappa^{-2})`$ ($`\kappa = \lvert\nu \pm \omega\rvert`$) and elliptic gaps on $`\lvert j\rvert \ge 2`$, contraction in $`\lVert\cdot\rVert_b`$ yields a constant $`K`$ independent of small $`\sigma`$ such that **no** growing localized eigenmode exists in the even-harmonic sector for $`\lvert\nu\rvert \le \omega - K/R`$, and no nontrivial purely outgoing zero-input state exists at $`\gamma = 0`$ in any fixed strictly smaller interior band.
2. *(Exact target-tilt $`O(\sigma)`$ disk confinement.)* An infinitesimal laboratory target rotation around the second axis yields the exact pointwise null identity $`P_{i\omega}(m e) = 0`$ for $`P_\lambda = \lambda^2 M + \lambda G + L`$, $`m = \sqrt{1 - p^2}`$, $`e = (1, i)^\top`$ ($`J e = -i e`$). Conjugating $`v = m u`$ suppresses the zero-derivative soft coupling to $`\lvert C_0(\lambda) e\rvert \le C\sigma b^2 \tau`$ ($`\tau = \lvert\lambda - i\omega\rvert`$). Splitting $`u = u_s + u_h`$ (soft $`j = 0, e`$ mode vs. remainder) in the adapted norm $`\mathcal{N} = \lVert b\nabla_y u_s\rVert_2 + \tau\lVert b u_s\rVert_2 + \lVert b\nabla_{x,y} u_h\rVert_2 + \lVert b u_h\rVert_2`$ closes the contraction $`\mathcal{N} \le C\sigma(R + 1/\tau)\mathcal{N}`$ whenever $`\tau \ge K_1\sigma`$. Consequently, **every** growing localized eigenmode ($`\gamma > 0`$, arbitrary angular dependence) in the even-harmonic sector must lie inside the threshold disks
   ```math
   \min(\lvert\lambda - i\omega\rvert,\, \lvert\lambda + i\omega\rvert) \le C\sigma, \qquad \lambda = \gamma + i\nu, \qquad \gamma > 0.
   ```
3. *(Threshold-safe $`x`$-reflection-odd even subsector.)* Restricting even-harmonic perturbations to be odd under reflection across a maximum of $`\cos(kx)`$ removes $`j = 0`$, leaving a spectral gap $`4k^2 - \omega^2 > 0`$, strictly positive $`L`$, and uniform linear energy boundedness **including threshold** (without implying nonlinear invariance of odd perturbations alone).

**Theorem 2.2 (Universal $`q`$-Independent Channel Contrast, Phase-Sensitive Radiative Gain, Exact Phase-Conjugate Ports, and Finite-Wavepacket Recoil).**
At $`\nu = 0`$ (physical frequency $`\omega`$ in the laboratory frame), the stationary operator $`L`$ is diagonal on real components $`v = \alpha + i\beta`$ by meridian reflection, while a single outgoing physical wave couples $`\alpha`$ and $`\beta`$ at infinity.

1. *(Universal channel contrast and phase-sensitive gain.)* Expanding the quartic static density gives the $`j = 0`$ diagonal perturbation $`\langle v, V_0 v\rangle_{00} = \int \mu[(1 - q)\lvert\nabla\alpha\rvert^2 + (q - 2q^2)\alpha^2 + q\lvert\nabla\beta\rvert^2]\,d^d y + O(R^{-3}\lVert v\rVert_b^2)`$ ($`\mu = A^2/(2R^2)`$, with exact cancellation of the $`\beta^2`$ term and spatial-area contribution to $`\lvert\nabla\beta\rvert^2`$). On the normalized regular free radial probe $`\phi(r) = \cos(\omega r)`$ ($`d = 1`$, even) or $`\sqrt{\pi\omega/2}\,J_0(\omega r)`$ ($`d = 2`$, $`\phi \sim r^{-(d-1)/2}\cos\chi`$, $`\chi = \omega r - (d-1)\pi/4`$), integrating by parts cancels $`q`$ universally in the real-channel contrast:
   ```math
   D_\alpha - D_\beta = \int_0^\infty \mu\,2q(1 - 2q)\phi^2 r^{d-1}\,dr + O(R^{-2}) = -\frac{1}{R}\int_0^\infty U(s)^2\,ds + o(R^{-1}).
   ```
   For incoming amplitude $`C/2`$ ($`C = c_1 + i c_2 \neq 0`$) and outgoing amplitude $`C/2 + D`$, Green's identity gives $`D = \frac{i}{\omega}(c_1 D_\alpha + i c_2 D_\beta) + O(\lvert C\rvert R^{-2})`$ and the identical far-field work and axial-charge ratio
   ```math
   \mathcal{G} = \frac{\lvert C/2 + D\rvert^2}{\lvert C/2\rvert^2} = 1 - \frac{2}{\omega R}\sin(2\arg C)\int_0^\infty U(s)^2\,ds + o(R^{-1}),
   ```
   giving stimulated gain at $`\arg C = -\pi/4`$ and equal-budget attenuation at $`\arg C = +\pi/4`$.
2. *(Exact phase-conjugate port algebra and two-phase mean.)* Introducing the exact unimodular real-block scattering coefficients $`S_\alpha, S_\beta`$ ($`\lvert S_\alpha\rvert = \lvert S_\beta\rvert = 1`$) and $`S = (S_\alpha + S_\beta)/2`$, $`H = (S_\alpha - S_\beta)/2`$, the physical complex outgoing amplitude obeys
   ```math
   o = a c + b_1 \bar c, \qquad a = \frac{S_\alpha S_\beta}{S}, \qquad b_1 = \frac{H}{S}, \qquad \lvert a\rvert^2 - \lvert b_1\rvert^2 = 1.
   ```
   Averaging two separate trials with phases $`c`$ and $`i c`$ on the same background yields exactly $`1 + 2\lvert b_1\rvert^2 = 1 + \frac{2}{\omega^2 R^2}(\int_0^\infty U^2\,ds)^2 + o(R^{-2})`$. In $`d = 1`$, odd probes satisfy the same leading contrast; a one-sided incoming probe from $`y > 0`$ has leading conjugate-reflection coefficient $`-2i/(\omega R) + o(R^{-1})`$ and vanishing leading conjugate transmission.
3. *(Finite-energy wavepacket and interior recoil.)* Superposing $`v`$ over a compact smooth frequency band $`\lvert\nu\rvert < \Delta < \omega/2`$ produces a finite-energy probe localized on $`r \sim \lvert t\rvert`$ as $`t \to \pm\infty`$. Perturbing the exact cycle on the branch ($`d=1`$ at fixed $`q>1/2`$, $`d=2`$ on the certified positive energy-slope interval) of Paper XCIX §9 at $`t = -T`$ by amplitude $`\epsilon`$ and taking $`\epsilon \to 0`$ at fixed $`(R, \Delta, T)`$, then $`T \to \infty`$, then $`\Delta \to 0`$ transfers the exact $`O(\epsilon^2)`$ exterior work and axial-charge gain/loss directly from/into the interior (with the odd-harmonic second-order correction bounded by $`C_{R,\Delta}(1 + T)^2`$ via Paper XCIX §9 and satisfying $`\Delta E_{\mathrm{core}} = \omega\Delta Q_{\mathrm{core}}`$ at $`O(\epsilon^2)`$). No spontaneous emission of an unperturbed cycle, threshold absence of growth, or infinite-time uniformity at fixed $`\epsilon > 0`$ is claimed. $`\square`$

### 2.2 Tier II — Verified Numerical Certificates (Package 390 `raw/data.json`, Tables 1–2)

All `12` `even`/`odd` probe grids (`R = 12, 24, 48`, coarse and fine) and both `ports` records are recomputed independently from scratch in pure Python stdlib (plus an independent RK4 shooting + Bessel check of the coarse $`R = 12`$ `circle` probe); the fine SciPy `solve_bvp` `circle` rows are audited directly against `packet_390/raw/data.json`.

**Table 1 (Package 390 — Direct Determinant Channel Contrast $`R(D_\beta - D_\alpha)`$ on Coarse and Fine Grids vs. Radial Line Integral $`\int_0^\infty U^2\,ds`$ at $`q = 1`$ (`probes`)).**
*Audit maxima (`packet_390/raw/data.json`): `contrast` `0` (exact), `sech` $`\le 2.766 \times 10^{-12}`$, `line` $`\le 1.232 \times 10^{-12}`$, `mesh` $`\le 6.528 \times 10^{-5}`$ (`0.0066%` max coarse/fine spread), `limit` $`\le 5.790 \times 10^{-4}`$ (`0.058%` max deviation from $`\int_0^\infty U^2\,ds`$ at $`R = 48`$). For `even` and `odd`, `raw/data.json` records `line = 1.999999999997234` (truncated `[0, 14]` Simpson tail defect `2.766e-12` relative to exact `2`).*

| Probe | $`R`$ | Coarse Grid Contrast | Fine Grid Contrast | Radial Integral $`\int_0^\infty U^2\,ds`$ |
|---|---:|---:|---:|---:|
| `even` | `12` | `1.981361399` | `1.981361399` | `1.999999999997` |
| `even` | `24` | `1.995363373` | `1.995363373` | `1.999999999997` |
| `even` | `48` | `1.998842163` | `1.998842163` | `1.999999999997` |
| `odd` | `12` | `1.981361399` | `1.981361399` | `1.999999999997` |
| `odd` | `24` | `1.995363373` | `1.995363373` | `1.999999999997` |
| `odd` | `48` | `1.998842163` | `1.998842163` | `1.999999999997` |
| `circle` | `12` | `3.55593167` | `3.555699563` | `3.578647074` |
| `circle` | `24` | `3.57268139` | `3.572579889` | `3.578647074` |
| `circle` | `48` | `3.577159043` | `3.577109996` | `3.578647074` |

**Table 2 (Package 390 — Exact Phase-Conjugate Scattering Port Algebra on Prescribed Phases (`ports`)).**
*Audit maxima (`packet_390/raw/data.json`): `balance` `0` (exact), `input` `0` (exact), `output` $`\le 1.001 \times 10^{-16}`$, `alpha` $`\le 2.238 \times 10^{-16}`$, `beta` $`\le 1.527 \times 10^{-16}`$, `mean` $`\le 3.331 \times 10^{-16}`$.*

| Phase Pair $`[\arg S_\alpha, \arg S_\beta]`$ | First Work Ratio | Second Work Ratio | Two-Trial Mean | Exact $`1 + 2\lvert b_1\rvert^2`$ |
|---|---:|---:|---:|---:|
| `[0.5, -0.35]` | `2.132697801` | `0.6866282384` | `1.40966302` | `1.40966302` |
| `[-0.1, 0.2]` | `0.8285264732` | `1.262840943` | `1.045683708` | `1.045683708` |

---

<a id="p391"></a>
## 3. Package 391: Slow Localized Width Oscillation, Equal-Budget Pairs, Neutral Compensation, and Quantile Readout

### 3.1 Tier I — Exact Continuum Theorems (Package 391 `MODE.md`, `RETURN.md`, `NEUTRAL.md`, `READOUT.md`, `REJECTED.md`)

On the $`d = 2`$ cylinder relative-cycle branch of Paper XCIX §9 ($`q = k^2 > 1/2`$, $`\sigma = q - \omega^2 \downarrow 0`$, $`Y = \sqrt{\sigma}\,y`$, $`E = E_* + \sigma E_1 + O(\sigma^2)`$), restrict to the analytically certified interval $`1/2 < q \le (5 + \sqrt{13})/8`$ where $`E_1 > 0`$ is proved without numerical assumption, and consider the invariant sector of perturbations $`(a, b)`$ that are $`x`$-even, carry only odd $`x`$-harmonics (preserving half-period symmetry), and are radially symmetric in $`y`$. In this sector, time-reversal/meridian reflection gives the block system

```math
M_1 a_{tt} - B^* b_t + L_1 a = 0, \qquad M_2 b_{tt} + B a_t + L_2 b = 0,
```

with $`L_2 p = 0`$, $`L_1 p_\omega = B^* p`$, and $`Q_\omega = \langle p, M_2 p\rangle + \langle B^* p, p_\omega\rangle = -2\,dE/d\sigma = -2 E_1 + O(\sigma)`$. Setting $`e^{\lambda t}`$ and $`z = \lambda^2`$, eliminating $`a = \lambda(L_1 + z M_1)^{-1} B^* b`$ leaves $`(L_2 + z W(z)) b = 0`$ ($`W(z) = M_2 + B(L_1 + z M_1)^{-1} B^*`$). Decomposing $`b = p + b_\perp`$ ($`b_\perp \perp p`$, $`D_2 = (P L_2 P)^{-1}`$) yields the reduced analytic dispersion function $`f(z) = \langle p, W(z)(p + b_\perp)\rangle`$ on $`0 < \lvert z\rvert \le c\sigma^2`$, satisfying the exact identities $`f(0) = Q_\omega`$ and $`-f'(0) = \langle p_\omega, M_1 p_\omega\rangle + \langle P W(0)p, D_2 P W(0)p\rangle`$.

**Theorem 3.1 (Isolated $`O(\sigma^{3/2})`$ Width-Oscillation Eigenmode in $`d = 2`$, $`d = 1`$ Contrast, and Equal-Budget Antiphase Pairs).**
1. *(Exact $`d = 2`$ slow eigenmode.)* Let $`\Lambda A = A + Y\cdot\nabla A`$ and $`I_r = \int_{\mathbb{R}^2}\lvert Y\rvert^2 A^2\,dY`$. In $`d = 2`$, $`\langle A, \Lambda A\rangle_Y = 0`$ and $`L_-(\lvert Y\rvert^2 A) = -4\Lambda A`$ ($`L_- = -\Delta_Y + 1 - U^2`$) give $`\langle \Lambda A, L_-^{-1}\Lambda A\rangle_Y = I_r/4`$, hence $`-f'(0) = \frac{q^2 I_r}{2\sigma^3} + O(\sigma^{-2})`$ and $`f(\sigma^3\zeta) = -2 E_1 - \frac{q^2 I_r}{2}\zeta + O(\sigma)`$ uniformly on bounded $`\zeta`$. Consequently, there exists a unique simple isolated real eigenvalue $`z = -\Omega^2`$ inside $`0 < \lvert z\rvert \ll \sigma^2`$ strictly below the odd-harmonic continuous threshold $`k - \omega = \sigma/(k + \omega)`$, with exponentially localized eigenfunction and frequency
   ```math
   \Omega^2 = \frac{4 E_1}{q^2 I_r}\,\sigma^3[1 + O(\sigma)].
   ```
   By contrast, in $`d = 1`$, $`E = (2q/g)\sqrt{\sigma} + O(\sigma^{3/2})`$ yields $`f(0) = -(2q/g)\sigma^{-1/2} + O(\sqrt{\sigma})`$ and $`\lvert f(z) - f(0)\rvert \le C\sigma^{-1/2}\lvert z\rvert/\sigma^2`$, proving there is no additional eigenmode at frequency $`o(\sigma)`$ in this sector (without ruling out modes at the gap scale $`O(\sigma)`$).
2. *(Coherent quantile oscillation and equal-budget antiphase pairs.)* Scaling the real eigenmode $`(a, b) = (a_0\cos\Omega t, b_0\sin\Omega t)`$ so that $`a_0 = \sqrt{\sigma}[(\Lambda A)\cos kx + O(\sigma)]`$ ($`b_\perp = O(\sigma^{3/2})`$), the $`x`$-averaged work density obeys $`\rho_0(Y) = \frac{q}{2} A^2 + O(\sigma)`$, $`\rho_1(t, Y) = [q A\Lambda A + O(\sigma)]\cos\Omega t`$. Because $`2 A\Lambda A = \mathrm{div}_Y(Y A^2)`$, every work-quantile radius $`R_c(t)`$ ($`0 < c < 1`$) oscillates with universal relative slope `-1`:
   ```math
   \frac{R_c(t)}{R_c^0} = 1 - \eta[1 + O_c(\sigma)]\cos\Omega t + O_{\sigma, T, c}(\eta^2)
   ```
   over any fixed finite number of slow periods $`T`$ as $`\eta \to 0`$ (with fixed small $`\sigma`$). Fixing exact $`Q = Q_0`$ via an $`O_\sigma(\eta^2)`$ phase-generator momentum adjustment yields the exact quadratic excess work
   ```math
   E(\eta) = E_0 + C_\sigma\eta^2 + O_\sigma(\eta^3), \qquad C_\sigma = \frac{E_1}{q}\,\sigma^2[1 + O(\sigma)] > 0.
   ```
   While no nearby deformed state exists at the strict constrained minimum $`(E_0, Q_0)`$, at every sufficiently small $`\Delta E > 0`$ there exist two exact time-reversible preparations $`\eta_\pm = \pm\sqrt{\Delta E/C_\sigma} + O_\sigma(\Delta E)`$ sharing identical $`E = E_0 + \Delta E`$, full vector $`\mathbf{Q} = Q_0 e_3`$, zero momentum/angular momentum, zero initial centre, and trivial topology, yet differing in width at $`O(\eta)`$ and evolving in antiphase with inward restoring initial acceleration $`-\ddot R_c(0)/(R_c(0) - R_c^0) \to \Omega^2`$.

**Theorem 3.2 (Remote Budget & Neutrality Compensation and Quantile-Velocity Counterexample).**
1. *(Remote compensation over any fixed finite horizon $`T`$.)* Relaxing half-period symmetry outside a radial cutoff leaving the causal dependence cone of the observation disks intact over $`[0, T]`$, choosing a nearby cycle with $`E(\omega') = E_0 - 2\Delta`$ ($`\Delta \sim C_\sigma\eta^2`$) and placing a remote $`x`$-independent weak compensator $`N = (\sin f, 0, \cos f)`$, $`\Pi = (0, a\sin f, 0)`$ (two opposite-signed smooth compact bumps placed behind a causal gap $`> 2T`$ from the core data, with $`S = \int\sin^2 f\,dy`$, $`a = j/S`$, $`E_{\mathrm{out}} \to j^2/(2S)`$ as bump width $`L \to \infty`$) matches **exact** $`(E_0, Q_0 e_3)`$ or **exact** $`(E_0, \mathbf{Q} = 0)`$ with zero momentum, zero angular momentum, and zero initial work centre, preserving the first-order quantile oscillation inside the core. Explicitly: the core itself remains locally charged (no rigid rotation in the cap with $`\omega \neq 0`$ has zero charge), and the compensator size and gap are strictly non-uniform as $`T \to \infty`$ or $`\Delta \to 0`$.
2. *(Exact quantile-velocity identity and global-virial counterexample.)* Defining enclosed $`x`$-averaged work $`m(r, t) = \int_{\lvert y\rvert < r}\langle e\rangle_x\,dy`$ and outward boundary flux $`j(r, t) = \int_{\lvert y\rvert = r}\langle\mathbf{F}\rangle_x\cdot\hat y\,dS`$, any centered state with $`m(R_c, t) = c E`$ and $`m_r > 0`$ obeys
   ```math
   \dot R_c = \frac{j(R_c, t)}{m_r(R_c, t)}.
   ```
   On a single great circle in $`d = 1`$ ($`h(z)`$ even, compact, two disjoint positive-$`z`$ zones of nonzero $`h_z`$), choosing an even canonical momentum $`p`$ with zero total integral and zero global flux virial $`M = -\int z p h_z = 0`$ and comparing $`(h, +p)`$ against $`(h, -p)`$ produces identical pointwise energy density $`\sqrt{(1 + h_z^2)(1 + p^2)} - 1`$, identical zero charge and momentum, identical $`M = 0`$, and identical quantile radii $`R_c`$, yet **opposite signs** of $`\dot R_c`$ wherever the quantile radius meets $`p h_z \neq 0`$. Thus matching $`E`$, $`R_c`$, and $`M`$ does not certify velocity or state return. $`\square`$

### 3.2 Tier II — Verified Numerical Certificates (Package 391 `raw/data.json`, Tables 3–4)

All algebraic moment/frequency relations across all `4` `(R, n)` records are audited directly against `packet_391/raw/data.json`, and the $`R = 14, n = 1024`$ finite-volume radial saddle solve is independently verified from scratch via pure-stdlib RK4 shooting and tridiagonal/banded linear algebra in `verify_paper_c.py`.

**Table 3 (Package 391 — Slow Width-Oscillation Coefficients at $`q = 1`$ Across Box Radii $`R = 14, 18`$ and Grids $`n = 1024, 2048`$ (`cases`)).**
*At $`q = 1`$, $`A = \sqrt{2}\,U`$ and $`E_1 = \frac{17}{12} M + \frac{1}{96} I_6`$ ($`M = \int A^2 = 23.40198992`$ at $`R = 18, n = 2048`$). Audit maxima (`packet_391/raw/data.json`): `M` $`\le 2.525 \times 10^{-5}`$, `I6` $`\le 9.846 \times 10^{-5}`$, `Ir` $`\le 7.468 \times 10^{-9}`$, `E1` $`\le 3.634 \times 10^{-5}`$, `freq` $`\le 1.818 \times 10^{-5}`$, `work` $`\le 2.665 \times 10^{-15}`$, `frequency` `0` (exact), `inverse` $`\le 5.406 \times 10^{-4}`$ (`0.055%` max relative gap between $`4\langle X, Z\rangle`$ and $`I_r`$), `alternate` `0` (exact).*

| Box $`R`$ | Cells $`n`$ | $`E_1`$ | $`I_r`$ | Inverse $`4\langle X, Z\rangle`$ | $`\Omega/\sigma^{3/2}`$ (Direct) | $`\Omega/\sigma^{3/2}`$ (Via Inverse) |
|---:|---:|---:|---:|---:|---:|---:|
| `14` | `1024` | `39.077033` | `27.78972306` | `27.7988035` | `2.371639512` | `2.371252133` |
| `14` | `2048` | `39.07617406` | `27.78972308` | `27.7919888` | `2.371613446` | `2.371516771` |
| `18` | `1024` | `39.07778105` | `27.78972323` | `27.80474634` | `2.371662204` | `2.371021404` |
| `18` | `2048` | `39.07636103` | `27.78972327` | `27.7934768` | `2.371619111` | `2.371458961` |

**Table 4 (Package 391 — Radial Scale-Mode Residual $`\lVert X - \Lambda A\rVert/\lVert\Lambda A\rVert`$ and Work-Quantile Relative Slopes at $`q = 1`$ (`cases`)).**
*Reference quantile radii at $`R = 18, n = 2048`$: $`R_{0.25} = 0.4854261993`$, $`R_{0.50} = 0.7892409949`$, $`R_{0.75} = 1.202334235`$. Audit maxima (`packet_391/raw/data.json`): `mode` $`\le 5.119 \times 10^{-4}`$ (`0.052%`), `phase` $`\le 4.389 \times 10^{-15}`$, `projection` $`\le 2.062 \times 10^{-4}`$, `radius` $`\le 6.644 \times 10^{-5}`$, `slope` $`\le 5.009 \times 10^{-4}`$ (deviation from exact `-1`).*

| Box $`R`$ | Cells $`n`$ | Mode Error $`X`$ | Slope (`25%`) | Slope (`50%`) | Slope (`75%`) |
|---:|---:|---:|---:|---:|---:|
| `14` | `1024` | `0.0003143521279` | `-1.000296663` | `-1.000202518` | `-1.000161297` |
| `14` | `2048` | `9.469133072e-05` | `-1.000099409` | `-1.000045797` | `-1.000039092` |
| `18` | `1024` | `0.0005118776432` | `-1.000500832` | `-1.000404314` | `-1.000235442` |
| `18` | `2048` | `0.0001279172896` | `-1.000134989` | `-1.000089756` | `-1.000062105` |

---

<a id="p392"></a>
## 4. Package 392: Neutral Counter-Rotating Cores, Sharp Diffraction Threshold, Moving-Window Dispersion, and Recurrent $`d = 1`$ Breather

### 4.1 Tier I — Exact Continuum Theorems (Package 392 `LIMIT.md`, `CORE.md`, `CONTROL.md`, `WINDOW.md`, `REJECTED.md`)

On the same periodic-$`x`$ cylinder ($`l = 2\pi/k`$, $`k > 0`$ fixed, $`d = 1, 2`$ open transverse coordinates $`y \in \mathbb{R}^d`$, quiet asymptotic pole $`e_3`$, average $`\langle\cdot\rangle`$ over $`x`$, work $`E = \int\langle e\rangle\,dy`$), consider half-period-symmetric small-cap maps $`N = (w, \sqrt{1 - \lvert w\rvert^2})`$ ($`w(x + l/2) = -w(x)`$) in diffraction-scale coordinates $`u = t - x`$, $`v = t + x`$, $`Y = \epsilon y`$, $`\tau = \epsilon^2 t`$:

```math
w = \epsilon[F(u, Y, \tau) + G(v, Y, \tau)] + \epsilon^3 B(u, v, Y, \tau),
```

with finite odd-harmonic sums $`F, G`$, intensities $`I_F = \langle\lvert F_u\rvert^2\rangle`$, $`I_G = \langle\lvert G_v\rvert^2\rangle`$, helicities $`L_F = \langle J F\cdot F_u\rangle`$, $`L_G = \langle J G\cdot G_v\rangle`$, total slow intensity $`I = I_F + I_G`$, quartic interaction $`W = 2 I_F I_G - L_F L_G`$, transverse kinetic energy $`K = \int\langle\lvert\nabla_Y F\rvert^2 + \lvert\nabla_Y G\rvert^2\rangle\,dY`$, slow Hamiltonian $`H = K/2 - \int W\,dY`$, and slow mass $`M = \int I\,dY`$ ($`E = \epsilon^{2 - d}[M + O(\epsilon^2)]`$).

**Theorem 4.1 (Diffraction Modulation System, Sharp First-Harmonic Threshold $`M_*`$, Moving-Window Dispersion Bound, and Neutrality Selection).**
1. *(Coupled modulation PDE and exact $`d = 2`$ virial.)* Eliminating mixed harmonics via $`B`$ yields the conservative modulation system
   ```math
   2 F_{u\tau} = \Delta F - 4 I_G F_{uu} + 2 L_G J F_u, \qquad 2 G_{v\tau} = \Delta G - 4 I_F G_{vv} + 2 L_F J G_v,
   ```
   preserving $`M`$, $`H`$, and slow momentum $`p = \int j`$ ($`j = -\langle F_u\cdot\nabla F + G_v\cdot\nabla G\rangle`$, $`I_\tau + \nabla\cdot j = 0`$). For $`V = \int\lvert Y\rvert^2 I`$, $`V' = 2\int Y\cdot j`$ and $`V'' = 2K - 2d\int W`$; in $`d = 2`$, the centered moment $`V_c = V - \lvert\int Y I\rvert^2/M`$ obeys $`V_c'' = 4 H_c`$ ($`H_c = H - \lvert p\rvert^2/(2M)`$), ruling out nonconstant periodic oscillations of that moment at the diffraction scale.
2. *(Sharp threshold and moving-window dispersion below $`M_*`$.)* For pure first-harmonic data (frequency $`k`$ on each side), $`W \le (2 + k^{-2}) I_F I_G \le \frac{1}{4}(2 + k^{-2}) I^2`$, $`K \ge k^{-2}\int\lvert\nabla\sqrt{I}\rvert^2`$, and the sharp 2D Gagliardo–Nirenberg constant $`\int f^4 \le (2/m)\int f^2\int\lvert\nabla f\rvert^2`$ ($`m = \int U^2`$) yield
   ```math
   H_c \ge \frac{1}{2k^2}\left(1 - \frac{M}{M_*}\right)\int\lvert\nabla\sqrt{I}\rvert^2, \qquad M_* = \frac{m}{2k^2 + 1},
   ```
   strictly below the linear-polarization threshold $`m/(2k^2)`$. For mass below $`M_*`$ and finite $`V(0)`$, shifting the fast argument by $`\chi(Y) = \lvert Y\rvert^2/(2\tau)`$ gives $`H_\chi = V(0)/(2\tau^2)`$ and forces every measurable moving window $`B \subset \mathbb{R}^2`$ of finite area $`\lvert B\rvert`$ to disperse as
   ```math
   \int_B I(Y, \tau)\,d^2Y \le \lvert B\rvert^{1/2}\left(\frac{2 M k^2 V(0)}{m(1 - M/M_*)}\right)^{1/2}\frac{1}{\tau}.
   ```
   At $`M = M_*`$, $`H_c = 0`$ holds if and only if all inequalities saturate simultaneously: equal-intensity opposite-circular counter-rotation ($`L_F + L_G = 0`$) with density proportional to a scaled ground state $`U^2`$, ruling out even hidden internal-rearrangement cycles at $`M = M_*`$, $`H_c = 0`$.

**Theorem 4.2 (Exact Locally-Neutral Core PDE, Pseudoconformal $`d = 2`$ Family, Recurrent $`d = 1`$ Breather, and Full-PDE Error Control).**
1. *(Exact locally-neutral counter-rotating class.)* With $`e(x) = (\cos kx, \sin kx, 0)`$, the exact equivariant ansatz $`N = e(x)\sin\theta(t, y) + e_3\cos\theta(t, y)`$ ($`A = (1 + k^2\sin^2\theta)^{1/2}`$, $`S = 1 + \lvert\nabla_y\theta\rvert^2 - \theta_t^2 > 0`$, $`D = A^2 S`$) solves the full $`\mathcal{L}_0`$ PDE identically whenever
   ```math
   \theta_{tt} - \Delta_y\theta + \frac{\theta^\mu\theta^\nu\theta_{\mu\nu}}{S} + \partial_\theta\log A = 0, \qquad N\times\Pi = (e_3\times e(x))\frac{A\theta_t}{\sqrt{S}}.
   ```
   The axial charge vanishes **pointwise** ($`J^0_3 \equiv 0`$), and the $`x`$-period average of the entire Noether vector $`\mathbf{J}^0`$ vanishes identically at every $`(t, y)`$ (whereas requiring pointwise vanishing of the entire vector $`\mathbf{J}^0 \equiv 0`$ forces $`\Pi \equiv 0`$ and prohibits motion). Expanding $`\theta = \epsilon\mathrm{Re}(C(Y, \tau) e^{ikt}) - \frac{\epsilon^3}{48}\mathrm{Re}(C^3 e^{3ikt})`$ with $`C = \frac{2 q(Y, s)}{k\sqrt{2k^2 + 1}}`$, $`s = -\tau/(2k)`$ yields the focusing cubic NLS
   ```math
   i q_s + \Delta q + 2\lvert q\rvert^2 q = 0.
   ```
2. *(Exact $`d = 2`$ pseudoconformal drift and $`d = 1`$ recurrent breather.)* In $`d = 2`$, at fixed $`M = M_*`$, $`C = \frac{\sqrt{2}}{k\sqrt{2k^2 + 1}}\frac{U(Y/b)}{b}\exp(-\frac{ikc\lvert Y\rvert^2}{2b} - \frac{i}{2k}\int_0^\tau b^{-2}\,d\tau')`$ ($`b = b_0 + c\tau > 0`$) shows both arbitrary stationary width ($`c = 0`$) and arbitrarily slow drift ($`c \neq 0`$) at equal exact work (matched via a $`1 + O(\epsilon^2)`$ scaling of initial data). In $`d = 1`$, the exact Satsuma–Yajima 2-soliton breather
   ```math
   q(Y, s) = 4 e^{is}\frac{\cosh(3Y) + 3 e^{8is}\cosh Y}{D_0(Y, s)}, \qquad D_0(Y, s) = \cosh(4Y) + 4\cosh(2Y) + 3\cos(8s) \ge 2
   ```
   has constant mass `8`, central density $`\lvert q(0, s)\rvert^2`$ cycling `4 -> 6.4 -> 16 -> 6.4 -> 4` over $`s \in [-\pi/4, 0]`$, exact window work $`\int_{-R}^R\lvert q\rvert^2\,dY = 2 D_{0,Y}(R, s)/D_0(R, s)`$, and exact moment shift $`\int Y^2(\lvert q(s)\rvert^2 - \lvert q(0)\rvert^2)\,dY = 2\int\log(D_0(s)/D_0(0))\,dY`$, compressing every centered window on the first half-cycle and restoring it on the second.
3. *(Full-PDE diffraction-horizon control.)* For smooth rapidly decaying profiles on $`0 \le \tau \le T`$, the approximate solution with third-harmonic correction leaves an $`O_T(\epsilon^5)`$ PDE residual. Weighted $`H^{m_0}_{x,Y}`$ ($`m_0 \ge 6`$) energy estimates for the difference $`r`$ against the exact full-PDE solution prove $`Z = \lVert(\partial_t r, \partial_x r, \epsilon\nabla_Y r)\rVert_{H^{m_0}} \le C_T\epsilon^3`$ and $`Z_1 \le C_T\epsilon^2`$ on the entire diffraction horizon $`0 \le t \le T/\epsilon^2`$ (preserving $`D = 1 + O_T(\epsilon^2) > 0`$, $`\lVert\rho_\epsilon - I\rVert_1 = O_T(\epsilon^2)`$, and $`\int\lvert Y\rvert^2\lvert\rho_\epsilon - I\rvert = O_T(\epsilon)`$, with fast-period averaging eliminating oscillating cross-flux $`J_{\mathrm{osc}}`$). In $`d = 1`$, a micro-shift $`\lvert\delta t_j\rvert \le \pi/k`$ restores the normalized map and momentum to $`O(\epsilon^2)`$ over any fixed finite number of breather cycles as $`\epsilon \to 0`$, without claiming eternal stability at fixed $`\epsilon > 0`$. $`\square`$

### 4.2 Tier II — Verified Numerical Certificates (Package 392 `raw/data.json`, Tables 5–7)

**100%** of Package 392 (`integer`, all `5` `cycle` cuts, all `10` `field` rows, and all `4` `gauss` rows) is independently recomputed from scratch in pure Python stdlib in `verify_paper_c.py`.

**Table 5 (Package 392 — One Full Cycle of the Exact $`d = 1`$ Neutral 2-Soliton Breather (`cycle`)).**
*Exact integer Laurent-polynomial verification of both bilinear Hirota identities (`integer`): `[[19, 0], [16, 0]]` (all `19` and `16` monomial coefficients vanish identically). Audit maxima (`packet_392/raw/data.json`): `peak` `0` (exact), `mass` `0` (exact), `moment` $`\le 8.882 \times 10^{-16}`$, `moment return` $`\le 8.882 \times 10^{-16}`$, `work` $`\le 2.354 \times 10^{-14}`$, `radius return` $`\le 5.552 \times 10^{-17}`$.*

| Cycle Fraction $`i/4`$ | Central Peak | Mass | Second Moment | $`R_{1/4}`$ | $`R_{1/2}`$ | $`R_{3/4}`$ |
|---:|---:|---:|---:|---:|---:|---:|
| `0` | `4` | `8` | `6.579736267` | `0.2554128119` | `0.5493061443` | `0.9729550745` |
| `0.25` | `6.4` | `8` | `5.416528031` | `0.1624646191` | `0.3738140716` | `0.7940604524` |
| `0.5` | `16` | `8` | `3.622669536` | `0.06412224283` | `0.1403555378` | `0.2684308629` |
| `0.75` | `6.4` | `8` | `5.416528031` | `0.1624646191` | `0.3738140716` | `0.7940604524` |
| `1` | `4` | `8` | `6.579736267` | `0.2554128119` | `0.5493061443` | `0.9729550745` |

**Table 6 (Package 392 — Full-PDE Residual Without vs. With Third-Harmonic Correction and $`\min D`$ (`field`)).**
*Order-of-decay audit over the last two amplitude halvings (`packet_392/raw/data.json`): `bare` (deviation from order `3`) $`\le 7.028 \times 10^{-2}`$, `fixed` (deviation from order `5`) $`\le 8.504 \times 10^{-3}`$; minimum determinant across all `27` sampled $`(Y, s, \text{phase})`$ triples is $`0.9704607139 > 0.9704`$.*

| $`k`$ | $`\epsilon`$ | Bare Residual ($`O(\epsilon^3)`$) | Corrected Residual ($`O(\epsilon^5)`$) | $`\min D`$ |
|---:|---:|---:|---:|---:|
| `1` | `0.0625` | `0.004002409034` | `0.003462006428` | `0.9704607139` |
| `1` | `0.03125` | `0.0004083781623` | `0.0001183010498` | `0.9924654984` |
| `1` | `0.015625` | `5.871664607e-05` | `3.784119058e-06` | `0.9981069829` |
| `1` | `0.0078125` | `7.705946474e-06` | `1.189528172e-07` | `0.9995261582` |
| `1` | `0.00390625` | `9.747684557e-07` | `3.722772857e-09` | `0.9998815028` |
| `1.4` | `0.0625` | `0.001320069017` | `0.001093732192` | `0.9817610717` |
| `1.4` | `0.03125` | `0.0001374724413` | `3.585804059e-05` | `0.9953915297` |
| `1.4` | `0.015625` | `2.014263923e-05` | `1.134415782e-06` | `0.9988448289` |
| `1.4` | `0.0078125` | `2.626316002e-06` | `3.556023313e-08` | `0.9997110163` |
| `1.4` | `0.00390625` | `3.316920261e-07` | `1.112117645e-09` | `0.9999277421` |

**Table 7 (Package 392 — Two-Dimensional Gaussian Second-Moment Velocity $`V'`$ and Acceleration $`V''`$ Across Subcritical and Supercritical Amplitudes (`gauss`)).**
*Exact analytic formulas: $`V' = \pi a^2 b`$ and $`V'' = \pi[a^2(1 + b^2) - \frac{3}{8} a^4]`$ (positive at $`a = 1`$, negative at $`a = 2`$, invariant under chirp sign flip $`b \mapsto -b`$). Audit maxima (`packet_392/raw/data.json`): `slope` $`\le 1.777 \times 10^{-15}`$, `accel` $`\le 2.665 \times 10^{-15}`$.*

| Amplitude $`a`$ | Chirp $`b`$ | Moment Velocity $`V'`$ | Moment Acceleration $`V''`$ |
|---:|---:|---:|---:|
| `1` | `-0.4` | `-1.256637061` | `2.466150233` |
| `1` | `0.4` | `1.256637061` | `2.466150233` |
| `2` | `-0.4` | `-5.026548246` | `-4.272566009` |
| `2` | `0.4` | `5.026548246` | `-4.272566009` |

---

<a id="p393"></a>
## 5. Package 393: Free $`3\mathrm{D}`$ Axisymmetric Rings, Radial Acceleration Signal, and Weak-Field Virial Obstruction

### 5.1 Tier I — Exact Continuum Theorems (Package 393 `RING.md`, `BEND.md`, `SIGNAL.md`, `VOLUME.md`, `REJECTED.md`)

Leaving prescribed cylinder periodicity behind, work on open flat Minkowski spacetime $`\mathbb{R}^{1,3}`$ with quiet asymptotic vacuum $`N \to e_3`$. In cylindrical coordinates $`(r, \varphi, z)`$, close the neutral core of Section 4 into a free axisymmetric ring with integer winding $`n \ge 1`$:

```math
N = (\sin\theta(t, r, z)\cos n\varphi,\, \sin\theta(t, r, z)\sin n\varphi,\, \cos\theta(t, r, z)), \qquad A^2 = 1 + \frac{n^2}{r^2}\sin^2\theta, \qquad S = 1 + \lvert\nabla\theta\rvert^2 - \theta_t^2 > 0,
```

where $`\nabla = (\partial_r, \partial_z)`$, compactly supported away from the axis at launch (valid until any possible axis contact; trivial Hopf degree in the small cap). The full $`\mathcal{L}_0`$ PDE reduces identically to

```math
\theta_{tt} - \Delta\theta + \frac{\theta^a\theta^b\theta_{ab}}{S} + \partial_\theta\log A - \frac{\theta_r}{r A^2} = 0, \qquad T_{\varphi\varphi} = 1 - \frac{\sqrt{S}}{A} = \frac{e - \lvert\nabla\theta\rvert^2}{1 + e},
```

with zero pointwise axial charge, zero azimuth-averaged internal vector $`N\times\Pi`$, and zero total linear and angular momentum under $`z`$-reflection.

**Theorem 5.1 (Free-Ring Radial Acceleration Law, Joint Free-Fall Limit, Equal-Work Family, and Subleading Width Signal).**
1. *(Exact radial balance.)* For total work $`E = \int e\,d^3x`$ and work-weighted mean radius $`\bar r = E^{-1}\int r e\,d^3x`$, stress-energy conservation with $`\nabla^2 r = e_\varphi\otimes e_\varphi / r`$ gives
   ```math
   E\dot{\bar r} = \int p_r\,d^3x, \qquad E\ddot{\bar r} = \int\frac{e}{r}\,d^3x - \int\frac{e^2 + \lvert\nabla\theta\rvert^2}{r(1 + e)}\,d^3x.
   ```
   On any interval where work stays in $`R(1 - \delta) < r < R(1 + \delta)`$, $`e \le \eta`$, and $`\int\lvert\nabla\theta\rvert^2 \le \gamma E`$, this forces $`[(1 + \delta)(1 + \eta)]^{-1} - \gamma/(1 - \delta) \le R\ddot{\bar r} \le (1 - \delta)^{-1}`$.
2. *(Joint free-fall modulation and full-PDE control.)* Set $`\epsilon = n^{-1/3}`$, $`R = n/k`$ ($`k \ge k_0 > 0`$), $`w = (\epsilon k)^{-1}`$, $`t_D = (\epsilon^2 k)^{-1} = \sqrt{Rw}`$, $`Y = (\epsilon k(r - R), \epsilon k z)`$, $`s = kt`$, $`\tau = \epsilon^2 s`$, $`h = k\theta`$, and $`h_a = \epsilon\mathrm{Re}(C(Y, \tau) e^{is}) - \frac{\epsilon^3}{48 k^2}\mathrm{Re}(C^3 e^{3is})`$. The leading envelope solves
   ```math
   2i C_\tau = \Delta_Y C + g\lvert C\rvert^2 C + 2 Y_1 C, \qquad g = 1 + \frac{1}{2k^2},
   ```
   transformed identically to the autonomous cubic NLS $`2i B_\tau = \Delta B + g\lvert B\rvert^2 B`$ by the free-fall map $`C(Y, \tau) = e^{-i(\tau Y_1 - \tau^3/6)} B(Y - \frac{1}{2}\tau^2 e_1, \tau)`$. Retaining the full static weight $`p^2 = (1 + \epsilon^2 Y_1)^{-2}`$ in the energy norm closes $`Z \le C_T\epsilon^3`$, $`Z_1 \le C_T\epsilon^2`$ on $`0 \le \tau \le T`$, proving that the stationary envelope family maintains its limiting comoving profile ($`B = U(Y/b)/(b\sqrt{g})\exp[-i\tau/(2b^2)]`$) while the mean radius accelerates outward as $`\bar r(t) - \bar r(0) = \frac{t^2}{2R}(1 + O_T(\epsilon))`$ (well before $`t \sim 2\pi R`$). Choosing $`k = \beta/\epsilon`$ ($`\beta > 0`$ fixed) gives finite total 3D work $`E_* = \pi m/\beta^3`$ (matched exactly at each large $`n`$ by a $`1 + O(\epsilon^2)`$ data multiplier) across distinct widths $`b`$.
3. *(Subleading width readout.)* On the constant-$`b`$ ground-state family at fixed work $`E_*`$, the exact radial balance reveals cross-section width at second order:
   ```math
   \left.\frac{1 - R\ddot{\bar r}}{\epsilon^2}\right|_0 = \frac{2 + 1/g}{b^2} + O(\epsilon^2), \qquad \left\langle\frac{1 - R\ddot{\bar r}}{\epsilon^2}\right\rangle_s = \frac{3\tau^2}{2} + \frac{1 + 1/g}{b^2} + O_T(\epsilon),
   ```
   approaching $`3/b^2`$ at launch and $`2/b^2`$ averaged over the first fast period when $`k = 1/\epsilon`$ ($`g \to 1`$): narrower cross-sections accelerate outward slightly less strongly than wider ones at identical total work.

**Theorem 5.2 (Symmetry-Free Three-Dimensional Weak-Field Virial Obstruction).**
Without assuming axisymmetry, half-period symmetry, harmonic restriction, or polarization choice, let $`N : [0, t] \times \mathbb{R}^3 \to S^2`$ be any smooth finite-work solution on quiet background satisfying uniformly $`\lvert N - e_3\rvert + \lvert\partial_{t,\mathbf{x}} N\rvert \le \delta \ll 1`$ (with vanishing spatial boundary terms at infinity). Defining $`s = \sqrt{D}`$, $`B = s g^{\mu\nu}\partial_\mu N\cdot\partial_\nu N`$, and $`K^\mu = s g^{\mu\nu}\partial_\nu N_3`$ (obeying $`\partial_\mu K^\mu = -N_3 B`$ and $`T^\mu{}_\mu = 4(1 - s) + B`$), the exact divergence identity holds:

```math
\partial_\mu(x_i T^{\mu i} - K^\mu) = e + 4(1 - s) + (1 + N_3)B = e + \mathcal{R}, \qquad 4(1 - s) + 2B = -2\left(\sqrt{\frac{X}{Y}} + \sqrt{\frac{Y}{X}} - 2\right) \le 0, \qquad \lvert\mathcal{R}\rvert \le C\delta^2 e,
```

where $`X, Y > 0`$ are the eigenvalues of $`I_2 + J^\top\eta J`$. Multiplying by a smooth cutoff $`\chi`$ ($`1`$ on $`r \le L`$, $`0`$ on $`r \ge 2L`$) and using the spherical radial Hardy inequality $`\int_{r > L}\lvert f\rvert^2/r^2 \le 4\int_{r > L}\lvert\partial_r f\rvert^2`$ yields for $`G = \int\chi(\mathbf{x}\cdot\mathbf{p} - K^0)`$ the bounds $`\lvert G\rvert \le C L E`$ and $`\dot G \ge (1 - C\delta^2)E - C E_{>L}(t)`$, whence

```math
(1 - C\delta^2) t \le C L + C\int_0^t \frac{E_{>L}(u)}{E}\,du.
```

Consequently, for sufficiently small $`\delta`$, no weak smooth solution can hold a near-unit fraction of its work inside a fixed ball of radius $`L`$ on average for times $`\gg L`$, excluding uniform localization and nontrivial exact weak-field periodic return in $`\mathbb{R}^{1,3}`$ (and likewise around any constant-velocity center with $`\lvert\mathbf{v}\rvert \le 1`$ when $`\mathbf{P} = 0`$). Strong-field or topologically nontrivial constructions (such as Paper XCVI / Package 364) lie outside the $`\delta \ll 1`$ hypothesis. $`\square`$

### 5.2 Tier II — Verified Numerical Certificates (Package 393 `raw/data.json`, Tables 8–10)

All `4` `volume` Lorentzian jet rows are recomputed independently from scratch in pure Python stdlib (plus independent RK4 shooting verification of $`m`$, residual order, and $`L = 14, n = 512`$ acceleration); the SciPy `solve_bvp` `cases` records (`L = 14, 18`) are audited directly against `packet_393/raw/data.json`.

**Table 8 (Package 393 — Equal-Work Free-Ring Initial Slice at $`k = 1/\epsilon`$ Across $`L = 14, 18`$, $`n = 512..262144`$, and $`b = 1, 1.5`$ (`acc`)).**
*Matched total 3D work $`E = \pi m \approx 36.75945056`$ ($`m = 11.70089652`$ at $`L = 14`$, `11.70089653` at $`L = 18`$). Analytic limit of $`(1 - R\ddot{\bar r})/\epsilon^2`$ is `3` at $`b = 1`$ and `4/3 = 1.333333333` at $`b = 1.5`$. Audit maxima (`packet_393/raw/data.json`): `mass` $`\le 1.553 \times 10^{-10}`$, `work` $`\le 7.106 \times 10^{-15}`$, `stress` $`\le 1.873 \times 10^{-16}`$, `conversion` `0` (exact), `limit` $`\le 1.520 \times 10^{-3}`$, `grids` $`\le 2.364 \times 10^{-7}`$.*

| Box $`L`$ | $`n`$ | Width $`b`$ | Multiplier $`\mu`$ | Total Work $`E`$ | $`R\ddot{\bar r}`$ | Signal $`(1 - R\ddot{\bar r})/\epsilon^2`$ |
|---:|---:|---:|---:|---:|---:|---:|
| `14` | `512` | `1` | `0.9998182675` | `36.75945056` | `0.954607813` | `2.905099965` |
| `14` | `512` | `1.5` | `1.001997776` | `36.75945056` | `0.9800582189` | `1.276273991` |
| `14` | `4096` | `1` | `0.9999883483` | `36.75945056` | `0.9883756362` | `2.975837134` |
| `14` | `4096` | `1.5` | `1.000531689` | `36.75945056` | `0.9948475407` | `1.319029574` |
| `14` | `32768` | `1` | `0.9999992237` | `36.75945056` | `0.9970762398` | `2.993930404` |
| `14` | `32768` | `1.5` | `1.000134911` | `36.75945056` | `0.9987014125` | `1.329753582` |
| `14` | `262144` | `1` | `0.9999999072` | `36.75945056` | `0.9992679491` | `2.998480571` |
| `14` | `262144` | `1.5` | `1.000033819` | `36.75945056` | `0.9996746977` | `1.332438039` |
| `18` | `512` | `1` | `0.999818304` | `36.75945056` | `0.9546078093` | `2.905100206` |
| `18` | `512` | `1.5` | `1.001997814` | `36.75945056` | `0.9800582173` | `1.276274093` |
| `18` | `4096` | `1` | `0.9999883868` | `36.75945056` | `0.9883756353` | `2.975837371` |
| `18` | `4096` | `1.5` | `1.000531728` | `36.75945056` | `0.9948475403` | `1.319029678` |
| `18` | `32768` | `1` | `0.9999992627` | `36.75945056` | `0.9970762396` | `2.99393064` |
| `18` | `32768` | `1.5` | `1.00013495` | `36.75945056` | `0.9987014124` | `1.329753686` |
| `18` | `262144` | `1` | `0.9999999463` | `36.75945056` | `0.999267949` | `2.998480807` |
| `18` | `262144` | `1.5` | `1.000033858` | `36.75945056` | `0.9996746977` | `1.332438151` |

**Table 9 (Package 393 — Free-Ring PDE Residual Without vs. With Free-Fall Acceleration on $`L = 18`$ (`tests`)).**
*Order-of-decay audit across both boxes $`L = 14, 18`$ (`packet_393/raw/data.json`): `frozen` (deviation from order `3`) $`\le 4.672 \times 10^{-3}`$, `moving` (deviation from order `5`) $`\le 2.750 \times 10^{-2}`$; minimum determinant across all sampled jets is $`0.9411461799 > 0.94`$.*

| $`n`$ | $`k`$ | Without Acceleration (`frozen`) | With Acceleration (`moving`) | $`\min D`$ (Both Probes) |
|---:|---:|---:|---:|---:|
| `512` | `1` | `0.003228673942` | `0.001282271419` | `0.9602644587` |
| `512` | `8` | `0.003922454263` | `0.00174366366` | `0.9411461799` |
| `4096` | `1` | `0.0004062614855` | `4.272869483e-05` | `0.9899862552` |
| `4096` | `16` | `0.0004965236326` | `5.864919324e-05` | `0.9850272543` |
| `32768` | `1` | `5.086751967e-05` | `1.357539245e-06` | `0.9974915775` |
| `32768` | `32` | `6.226675528e-05` | `1.868047213e-06` | `0.9962403746` |
| `262144` | `1` | `6.361100218e-06` | `4.26002283e-08` | `0.9993722233` |
| `262144` | `64` | `7.789691271e-06` | `5.865782603e-08` | `0.9990585236` |

**Table 10 (Package 393 — Symmetry-Free Three-Dimensional Volume Trace Identity and Quartic Remainder (`volume`)).**
*Audit maxima (`packet_393/raw/data.json`): `identity` $`\le 1.167 \times 10^{-15}`$, `quartic` (deviation from order `4`) $`\le 1.157 \times 10^{-2}`$.*

| Test Amplitude $`\delta`$ | Trace Identity Error | Maximum Remainder $`\lvert\mathcal{R}\rvert`$ |
|---:|---:|---:|
| `0.125` | `9.298117831e-16` | `0.0005490703543` |
| `0.0625` | `1.166384697e-15` | `3.459305225e-05` |
| `0.03125` | `5.334274689e-16` | `2.166465811e-06` |
| `0.015625` | `5.386858494e-16` | `1.354732002e-07` |

---

<a id="p394"></a>
## 6. Package 394: Strong-Field Distortion Thresholds, All-Amplitude Spherical No-Cycle Theorem, Thin-Ring Stress Floors, and Edge Gradients

### 6.1 Tier I — Exact Continuum Theorems (Package 394 `DISTORTION.md`, `SLICE.md`, `SPHERES.md`, `TORUS.md`, `EDGE.md`, `REJECTED.md`)

On open $`\mathbb{R}^{1,3}`$ with $`D > 0`$, $`N \to e_3`$, and finite work, drop all small-derivative hypotheses. In an orthonormal tangent frame of $`S^2`$, the positive symmetric matrix $`X = I_2 + J^\top\eta J`$ has eigenvalues $`x^2 \ge y^2 > 0`$ ($`x \ge 1`$). **Local notation (distinct from §§2–4):** set

```math
q = \frac{x}{y} \ge 1, \qquad s = x y = \sqrt{D}, \qquad l = q + \frac{1}{q}, \qquad B = 2s - l, \qquad c = \lambda N_3,
```

where $`q`$ is the Lorentz-invariant principal singular-value **distortion ratio** (not wavenumber squared or Noether charge). With $`K^\mu = s g^{\mu\nu}\partial_\nu N_3`$ ($`\partial_\mu K^\mu = -N_3 B`$) and free parameter $`\lambda \in \mathbb{R}`$, the generalized virial density is

```math
F = \partial_\mu(x_i T^{\mu i} - \lambda K^\mu) = \sum_{i=1}^3 T^{ii} + c B = e + 4 + (2c - 2)s - (1 + c)l.
```

**Theorem 6.1 (Pointwise Strong-Field Distortion Bound, Sharp $`q = 2`$ Great-Circle Boundary, and All-Amplitude Spherical No-Cycle Theorem).**
1. *(Pointwise strong-field exclusion without derivative smallness.)* Since $`s \ge 1/q`$ and $`e + 1 \ge \max(s, q)`$ identically, for $`c \ge 1/2`$ the lower bound on $`F`$ is affine on $`s \in [1/q, q]`$ and nondecreasing for $`s \ge q`$, achieving its two sharp rank-1 pure-temporal and pure-spatial endpoint values
   ```math
   F_{\mathrm{time}} = \left(1 - \frac{1}{q}\right)[3 - c(q + 1)], \qquad F_{\mathrm{space}} = \left(1 - \frac{1}{q}\right)[c(q + 1) - (2q - 1)].
   ```
   Consequently, whenever
   ```math
   \frac{2q - 1}{q + 1} < c < \frac{3}{q + 1},
   ```
   we have $`F > 0`$ at every active point (and $`F \ge c_* e`$ under uniform gaps), prohibiting simultaneous exact laboratory return of $`(N, \Pi)`$ — even at arbitrarily large derivatives along null directions or nearly isotropic strong gradients — provided $`N_3 \ge h > 0`$, $`q \le Q`$, $`2Q - 1 < 3h`$ (choosing $`\lambda \in ((2Q - 1)/(h(Q + 1)),\, 3/(Q + 1))`$). At $`\lambda = 1`$, $`F = e - 2(q + 1/q - 2) - (1 - N_3)B`$. On a great circle $`N = (\sin u, 0, \cos u)`$ replacing $`-K^\mu`$ by $`u\partial^\mu u/s`$ gives $`c = 1`$ without any cap restriction and $`F \ge (2/q - 1)e`$, proving any nontrivial smooth cycle on a great circle must reach $`\max q > 2`$ (equivalently $`D > 4`$ or $`D < 1/4`$ somewhere).
2. *(Sharpness of $`q = 2`$ for single-slice virials.)* On $`\xi = r^3 \in [1, 5]`$ (four equal-volume spherical shells on a great circle with $`a = C f(v)`$, $`q = \sqrt{1 + a^2}`$, two middle spatial shells $`u_r = a, u_t = 0`$, inner and outer temporal shells $`u_r = 0, u_t = \pm a/q`$), $`T^{0i} \equiv 0`$, total charge and angular momentum vanish, internal virial $`\dot W = \int B = 0`$ holds for all $`C`$, and all six spatial second-moment accelerations $`\ddot I_{ij} = 2\int T^{ij}`$ vanish simultaneously iff
   ```math
   \int_0^1 \frac{2(q - 1)(2 - q)}{q}\,dv = 0,
   ```
   admitting exact smooth compact solutions with $`2 < \max q < 2 + \eta`$ for every $`\eta > 0`$ (while retaining an outer radial stress jump $`T_{rr} = 1 - 1/q > 1/2`$).
3. *(Exact all-amplitude spherical-symmetry no-cycle theorem.)* Let $`N = N(t, r) \in S^2`$ be **any** smooth finite-work spherically symmetric solution on $`\mathbb{R}^{1,3}`$ ($`D > 0`$, $`N \to e_3`$, $`\partial N \to 0`$ uniformly as $`r \to \infty`$ on $`[0, P]`$; no smallness, no great-circle restriction, no compact-support assumption). If $`(N, \Pi)`$ returns everywhere in the laboratory frame after $`P > 0`$, then $`N \equiv e_3`$ identically. Indeed, period-averaging $`T_{rr} = 1 - (1 - \lvert N_t\rvert^2)/s \ge 0`$ (zero iff $`N_t = N_r = 0`$), $`K^r`$, and the exact Noether current yields
   ```math
   (r^2\overline{T_{rr}})' = 2r\overline{(1 - s)}, \qquad (r^2\overline{K^r})' = -r^2\overline{N_3 B}, \qquad r^2\overline{N\times V^r} = 0.
   ```
   Zero time-averaged radial Noether flux forces $`\overline{V^r} = \overline{(N\times V^r)\times(N - \bar N)}`$, giving the quadratic tail bound $`\lvert\overline{K^r}\rvert \le C P\bar e`$. Hence $`Z = r^2\overline{T_{rr}} - r\overline{K^r}`$ obeys $`Z' = r\overline{2 - l + (N_3 - 1)B} - \overline{K^r}`$ and $`\lvert Z'\rvert \le Z/(2r)`$ at large $`r`$: any $`Z(r_0) > 0`$ would force $`Z(r) \ge Z(r_0)\sqrt{r_0/r}`$, contradicting finite total energy $`\int r^2\bar e\,dr < \infty`$. Thus $`N`$ is identically quiet outside a ball, and inward Gronwall continuation $`\lvert(r^2\overline{T_{rr}})'\rvert \le (C_{a,b}/r)\,r^2\overline{T_{rr}}`$ forces $`N \equiv e_3`$ everywhere.

**Theorem 6.2 (Axisymmetric Ring Integral Floors and Half-Space Edge Transverse Equipartition).**
1. *(Exact ring identities and thin-ring lower bounds.)* For any axisymmetric ring of Package 393 ($`b = \sqrt{S}/A > 0`$, $`L = \int b(A^2 - 1)`$, $`X = \int\theta_r^2/b`$, $`Z = \int\theta_z^2/b`$, $`W = \int(1 - b)`$, $`C = \int(b - 1)^2/b`$, $`H = \int b(n/r)^2\theta\sin\theta\cos\theta`$) returning $`(N, \Pi)`$ after period $`P`$ with vanishing boundary terms, radial, axial, planar, and internal virials yield identically
   ```math
   \int\frac{1 - b}{r} = 0, \qquad Z = L - W, \qquad X = L - 2W, \qquad C = L + H - 2W, \qquad EP = 3L + H - 4W, \qquad X + Z - C = L - H - W.
   ```
   Defining measurable thinness $`\delta_* = (EP)^{-1}\int\lvert 1 - R/r\rvert\lvert 1 - b\rvert`$ (so $`\lvert W\rvert \le \delta_* EP`$), whenever $`\lvert\theta\rvert \le \pi/2`$ ($`0 \le H \le L`$) exact return requires
   ```math
   \frac{L}{EP} \ge \frac{1}{4} - \delta_*, \qquad \frac{X + Z}{EP} \ge \frac{1}{2} - \delta_*, \qquad \frac{C}{EP} \ge \frac{1}{3} - \frac{2}{3}\delta_*, \qquad d_+ + d_- \ge \frac{2}{3} - o(1),
   ```
   where $`d_+ = \sup(1/b - 1)_+`$ and $`d_- = \sup(1 - 1/b)_+`$ (both signs of $`1 - b`$ are mandatory).
2. *(Pointwise energy-flux inequality and half-space edge transverse equipartition.)* On every smooth map, $`B = I_2 + J_{\mathrm{space}}^\top J_{\mathrm{space}} \le (\det B) I_2`$ proves the exact pointwise cone bound
   ```math
   e^2 - \lvert p\rvert^2 = \det B + \lvert\Pi\rvert^2 + 1 - 2(e + 1) \ge \left(\sqrt{\det B} - \sqrt{1 + \lvert\Pi\rvert^2}\right)^2 \ge 0.
   ```
   For any smooth compactly supported solution on $`[0, P]`$, unit normal $`\nu`$, $`u = \nu\cdot\mathbf{x}`$, and maximal support extent $`h`$, integrating momentum with $`(u - a)_+`$ ($`d = h - a \downarrow 0`$) gives $`\int_0^P\int_{u > a} T_{\nu\nu} = [\int_{u > a}(u - a)p_\nu]_0^P`$ and $`\lvert F_{\mathrm{edge}} - G_{\mathrm{edge}}\rvert \le 2d(E_a(0) + E_a(P)) + C\delta_d^2 I_{\mathrm{edge}}`$ (where $`F_{\mathrm{edge}} = \int_0^P\int_{u > a}(\lvert N_t\rvert^2 + \lvert\partial_\nu N\rvert^2)`$, $`G_{\mathrm{edge}} = \int_0^P\int_{u > a}\lvert\nabla_\perp N\rvert^2`$, $`E_a(t) = \int_{u > a} e(t, \cdot)`$ is the half-space work at time $`t`$, $`\delta_d = \sup_{[0, P]\times\{u > a\}}\lvert\partial N\rvert`$, and $`I_{\mathrm{edge}} = \int_0^P\int_{u > a} e`$). Under exact momentum return, every spatial direction obeys $`G_{\mathrm{edge}}/(F_{\mathrm{edge}} + G_{\mathrm{edge}}) \to 1/2`$ and transverse RMS wavenumber $`(\int\lvert\nabla_\perp f\rvert^2/\int\lvert f\rvert^2)^{1/2} \ge (1 - o(1))/d`$; at the top $`z`$-edge of any ring separated from the axis ($`r \ge r_0 > 0`$), azimuthal winding contributes $`O((nd/r_0)^2)`$, forcing $`\int\theta_r^2 = (1 + o(1))\int(\theta_t^2 + \theta_z^2)`$. $`\square`$

### 6.2 Tier II — Verified Numerical Certificates (Package 394 `raw/data.json`, Table 11)

**100%** of Package 394 (`distortion`, `local`, and all `6` `shells` rows) is independently recomputed from scratch in pure Python stdlib in `verify_paper_c.py`.

**Table 11 (Package 394 — Equal-Volume Smooth Four-Shell Great-Circle Slices Approaching the Sharp $`q = 2`$ Boundary (`shells`)).**
*Strong-field distortion scan (`distortion`, `90` Lorentz-boosted frames × `4` values of $`c`$, `114` strict cases, max derivative `widest = 83.50432907`, minimum $`F/e = 0.0101010101`$): `distortion spectrum` $`\le 1.296 \times 10^{-13}`$, `distortion flux` $`\le 2.246 \times 10^{-10}`$, `distortion trace` $`\le 8.080 \times 10^{-13}`$, `distortion cone` $`\le 6.036 \times 10^{-15}`$, `distortion ends` $`\le 8.882 \times 10^{-16}`$. Local radial and ring identity scan (`local`, minimum $`T_{rr} = 0.6451132795`$): `local radial` $`\le 5.552 \times 10^{-17}`$, `local sphere` $`\le 2.832 \times 10^{-15}`$, `local ring` $`\le 1.111 \times 10^{-15}`$, `local internal` $`\le 2.096 \times 10^{-15}`$, `local pressure` $`\le 4.441 \times 10^{-16}`$, `local combined` $`\le 1.333 \times 10^{-15}`$. Shell audit maxima: `determinant` $`\le 2.776 \times 10^{-16}`$, `edge` $`\le 2.776 \times 10^{-16}`$, `layer trace` $`\le 2.097 \times 10^{-15}`$, `layer internal` $`\le 1.403 \times 10^{-15}`$, `resolution` $`\le 2.665 \times 10^{-15}`$.*

| Width $`\delta`$ | Nodes $`N`$ | $`\max q`$ | $`\min D`$ | Pair Work | Radial Stress Jump | Trace Residual | Internal Residual |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.2` | `96` | `2.059158287` | `0.235841667` | `1.637951219` | `0.514364677` | `4.163336342e-16` | `-1.16038195e-16` |
| `0.2` | `192` | `2.059158287` | `0.235841667` | `1.637951219` | `0.514364677` | `2.220446049e-16` | `-2.528592491e-16` |
| `0.05` | `96` | `2.011725375` | `0.2470942347` | `1.908565771` | `0.5029142582` | `-2.096413321e-15` | `1.402552081e-15` |
| `0.05` | `192` | `2.011725375` | `0.2470942347` | `1.908565771` | `0.5029142582` | `-1.274154393e-15` | `1.003453626e-15` |
| `0.01` | `96` | `2.002221885` | `0.249445453` | `1.981675672` | `0.5005548548` | `3.356689926e-16` | `-6.529686609e-16` |
| `0.01` | `192` | `2.002221885` | `0.249445453` | `1.981675672` | `0.5005548548` | `-8.30932545e-16` | `-3.98060279e-20` |

---

<a id="p395"></a>
## 7. Package 395: Unconditional Carleman Exclusion of Compactly Supported Return, Support Convexity, and Super-Polynomial Tail Exclusion

### 7.1 Tier I — Exact Continuum Theorems (Package 395 `WEIGHT.md`, `RADIUS.md`, `TAIL.md`, `DRIFT.md`, `REJECTED.md`)

On open $`\mathbb{R}^{1,3}`$, let $`N : [0, T]\times\mathbb{R}^3 \to S^2`$ ($`D > 0`$) be **any** smooth solution of $`\mathcal{L}_0`$ without symmetry, amplitude, target-cap, or spectral assumptions. Setting $`f = N - e_3`$ and $`\Box = -\partial_t^2 + \Delta`$, rewriting $`g^{\mu\nu}(N_{\mu\nu} + (N_\mu\cdot N_\nu)N) = 0`$ via $`g^{-1} - \eta = -\eta J(I_2 + J^\top\eta J)^{-1} J^\top\eta`$ yields the exact pointwise nonlinear wave bound

```math
\lvert\Box f\rvert \le M(t, \mathbf{x})\lvert\partial f\rvert, \qquad M = \lvert\partial f\rvert\left(\lVert g^{-1}\rVert_{\mathrm{op}} + \lVert(I_2 + J^\top\eta J)^{-1}\rVert_{\mathrm{op}}\,\lvert\partial^2 f\rvert\right).
```

**Theorem 7.1 (Gaussian-Weight Return Exclusion, Support-Radius Convexity, Rigid-Motion Exclusion, and Finite-Defect Lower Bound).**
Assume initial data $`(N - e_3, \Pi)`$ at $`t = 0`$ are compactly supported, so finite propagation speed keeps the state compactly supported on $`[0, T]`$ with $`M_0 = \sup_{[0, T]\times\mathbb{R}^3} M < \infty`$.

1. *(Gaussian-weight endpoint monotonicity.)* For any origin, $`r = \lvert\mathbf{x}\rvert`$, $`\lambda > 0`$, and $`\mathcal{B}_\lambda(t) = \int e^{\lambda r^2} f_t\cdot[4\mathbf{x}\cdot\nabla f + (4\lambda r^2 + 5)f]\,d^3x`$, conjugating $`u = e^{\lambda r^2/2} f`$ ($`e^{\lambda r^2/2}\Box f = A u - 2\lambda L u`$, $`A = \Box + \lambda^2 r^2`$, $`L = \mathbf{x}\cdot\nabla + 3/2`$) yields
   ```math
   \mathcal{B}_\lambda(0) - \mathcal{B}_\lambda(T) \ge \left(1 - \frac{M_0^2}{\lambda}\right)\int_0^T\!\!\int e^{\lambda r^2}\lvert\partial f\rvert^2\,d^3x\,dt.
   ```
   Choosing $`\lambda > M_0^2`$ excludes **exact laboratory return** of $`(N, \Pi)`$ for every nontrivial compactly supported smooth solution, excludes even **two distinct rest slices** ($`N_t = 0`$), and forbids any evolution from $`\mathcal{B}_\lambda(0) \le 0`$ to $`\mathcal{B}_\lambda(T) \ge 0`$.
2. *(Exact support-radius convexity law.)* Let $`R(t) = \sup\{\lvert\mathbf{x}\rvert : (N - e_3, \Pi)(t, \mathbf{x}) \neq 0\}`$. Using the space-time Carleman weight $`\phi = (r^2 - \beta(t - t_*)^2)/2`$ ($`0 < \beta < 1`$, $`W = r^2 - \beta^2(t - t_*)^2`$) and taking $`\lambda \to \infty`$ then $`\beta \uparrow 1`$ proves $`R(t)^2 - (t - t_*)^2 \le \max(0, R(0)^2 - t_*^2, R(T)^2 - (T - t_*)^2)`$ for all $`t_* \in \mathbb{R}`$. Optimizing $`t_* = (T^2 + R(0)^2 - R(T)^2)/(2T)`$ gives the strict inequality and sharp envelope
   ```math
   T < R(0) + R(T), \qquad R(t)^2 \le \left(1 - \frac{t}{T}\right)R(0)^2 + \frac{t}{T} R(T)^2 - t(T - t).
   ```
   Thus $`R(t)^2 - t^2`$ is convex; if $`R(0), R(T) \le L`$ then $`R(T/2) \le \sqrt{L^2 - T^2/4}`$; and every nontrivial global forward smooth solution obeys $`t - R(0) < R(t) \le t + R(0)`$, whence $`R(t)/t \to 1`$.
3. *(Strict subluminality and exclusion modulo rigid motions.)* By the pointwise cone bound of Theorem 6.2, $`\lvert\mathbf{P}\rvert = E`$ would force a rank-1 spatial differential along one fixed direction everywhere, contradicting compact support; hence every nontrivial compact state satisfies $`\lvert\mathbf{P}\rvert < E`$ strictly. If the slice at $`T`$ coincided with $`t = 0`$ up to any spatial Euclidean isometry and background-preserving target isometry, iterating $`j`$ periods would violate $`j T < 2L + j T\lvert\mathbf{P}\rvert/E`$ for large $`j`$. Thus exact return is excluded even modulo spatial translations, rotations, and target isometries fixing $`e_3`$ (in one inertial frame; Lorentz-boosted tilts of the time slice are not included).
4. *(Quantitative finite-defect bound and scale-free counterexample.)* For two slices supported in a ball of radius $`L`$ with $`A_j = \lVert\partial f(t_j)\rVert_{L^2}`$, $`\Delta = \lVert\partial f(T) - \partial f(0)\rVert_{L^2}`$, and $`e \le C_E\lvert\partial f\rvert^2`$, bilinearity of $`\mathcal{B}_\lambda`$ enforces
   ```math
   \Delta \ge \frac{(1 - M_0^2/\lambda) T E}{C_E e^{\lambda L^2} L(14 + 8\lambda L^2)(A_T + A_0)} \qquad (\lambda > M_0^2),
   ```
   together with a localized cutoff version $`v = \chi f`$ showing that small interior defect forces signal in the cutoff annulus. Conversely, scaling smooth compact great-circle rest data $`h(0, \mathbf{x}) = a_L L^{-1/2}\psi(\mathbf{x}/L)`$ at fixed work $`E > 0`$ as $`L \to \infty`$ produces $`\Delta = O(T/L) \to 0`$ at fixed $`T`$, proving no scale-free relative accuracy lower bound exists.

**Theorem 7.2 (Logarithmic Power-Weight Carleman Inequality and Super-Polynomial Tail Exclusion).**
1. *(Integer-weight logarithmic Carleman inequality.)* For every smooth time-$`T`$-periodic function $`v`$ compactly supported in $`0 < r < \infty`$ and every **integer** $`m \ge 1`$, writing $`\sigma = \log r`$, $`u = r^{m + 1/2} v`$, $`r^{m + 5/2}\Box v = (A - 2m\partial_\sigma)u`$ ($`A = \partial_\sigma^2 + \Delta_{S^2} + m^2 - 1/4 - r^2\partial_t^2`$) and using the uniform integer-to-half-integer gap $`\lvert m - (\ell + 1/2)\rvert \ge 1/2`$ yields (without any angular or temporal frequency cutoff)
   ```math
   \int_0^T\!\!\int r^{2m}\left(\lvert\partial v\rvert^2 + \frac{m^2\lvert v\rvert^2}{r^2}\right)\,d^3x\,dt \le 120\int_0^T\!\!\int r^{2m + 2}\lvert\Box v\rvert^2\,d^3x\,dt.
   ```
2. *(Super-polynomial tail exclusion.)* If a smooth time-$`T`$-periodic solution on $`\mathbb{R}^{1,3}`$ ($`D > 0`$) satisfies
   ```math
   \sup_{t \in [0, T],\, r > L} r M \longrightarrow 0, \qquad \int_0^T\!\!\int_{r > 1} r^{2m}\left(\lvert\partial f\rvert^2 + \frac{\lvert f\rvert^2}{r^2}\right)\,d^3x\,dt < \infty \qquad (m = 1, 2, \dots),
   ```
   absorbing $`240\sup_{r > L}(r M)^2 \le 1/2`$ on an annulus $`2L < r < R`$, letting $`R \to \infty`$ at fixed $`m`$, then dividing by $`b^{2m}`$ ($`b > 2L`$) and letting $`m \to \infty`$ forces $`f \equiv 0`$ on $`r > 2L`$, reducing to Theorem 7.1 and forcing $`N \equiv e_3`$ identically. By contrast, a static power-law harmonic tail $`r^{-\ell - 1} Y_\ell`$ violates the $`R \to \infty`$ step once $`m \ge \ell + 1`$, and a half-integer exponent $`m = \ell + 1/2`$ violates the uniform constant `120` (confirmed by the negative control in Table 13). $`\square`$

### 7.2 Tier II — Verified Numerical Certificates (Package 395 `raw/data.json`, Tables 12–13)

**100%** of Package 395 (exact `Fraction` `geometry` across `2898` samples, `86` outside vertices, `819` boundary rays; both `N = 32, 64` quadrature grids across `weights`, `log`, and `missing`) is independently recomputed from scratch in pure Python stdlib in `verify_paper_c.py`.

**Table 12 (Package 395 — Gaussian Spatial ($`\beta = 0`$) and Space-Time ($`\beta = 0.6`$) Carleman Weight Identities at $`N = 64`$ (`weights`)).**
*Exact rational `geometry` audit: `2898` samples, `86` outside-interval vertices, `819` boundary rays, all exact in `Fraction` arithmetic. Audit maxima across $`N = 32, 64`$ (`packet_395/raw/data.json`): `square` $`\le 2.056 \times 10^{-16}`$, `endpoint` $`\le 1.181 \times 10^{-14}`$ (exact `edge` $`= 1.8\lambda`$), `boundary` $`\le 2.752 \times 10^{-15}`$ (exact `boundary` $`= -8.7875\lambda`$), `orders` ($`N = 32`$ vs. `64`) $`\le 1.382 \times 10^{-14}`$.*

| $`\lambda`$ | $`\beta`$ | Weighted $`\lVert\Box\rVert^2`$ | Separate Squares | Mixed Volume | Edge Term | $`\lambda\Delta\mathcal{B}`$ |
|---:|---:|---:|---:|---:|---:|---:|
| `0.7` | `0` | `68.62830531` | `38.61773031` | `28.750575` | `1.26` | `-6.15125` |
| `0.7` | `0.6` | `6.275641944` | `6.443936409` | `-0.1682944652` | `0` | `0` |
| `2` | `0` | `771.443125` | `450.353125` | `317.49` | `3.6` | `-17.575` |
| `2` | `0.6` | `12.44892364` | `11.9465788` | `0.5023448353` | `0` | `0` |

**Table 13 (Package 395 — Logarithmic Power-Weight Carleman Identity ($`m = 1, 4, 12`$) and Half-Integer Negative Control ($`m = 3.5, \ell = 3`$) at $`N = 64`$ (`log` and `missing`)).**
*All `12` integer-$`m`$ rows satisfy `lhs / norm^2` $`< 120`$, whereas the last three half-integer negative-control rows ($`m = 3.5, \ell = 3`$, outside Theorem 7.2 hypotheses) blow up to `16428.54155 > 120` at width `100` (exact static norm $`24.5/\mathrm{width}^2 + 0.75/\mathrm{width}^4`$). Audit maxima (`packet_395/raw/data.json`): `log` $`\le 1.095 \times 10^{-16}`$, `static` $`\le 2.070 \times 10^{-16}`$.*

| $`m`$ | $`\ell`$ | $`\omega`$ | Width | Norm$`^2`$ | Mixed Term | LHS / Norm$`^2`$ |
|---:|---:|---:|---:|---:|---:|---:|
| `1` | `0` | `0` | `1` | `2.5625` | `0` | `1.463414634` |
| `1` | `0` | `2` | `1` | `946.8082281` | `43.49250926` | `0.01544465593` |
| `1` | `1` | `0` | `1` | `5.5625` | `0` | `1.033707865` |
| `1` | `1` | `2` | `1` | `906.3157188` | `43.49250926` | `0.0183414311` |
| `4` | `3` | `0` | `1` | `43.0625` | `0` | `1.132075472` |
| `4` | `3` | `2` | `1` | `1183.02452` | `173.970037` | `0.05039889395` |
| `4` | `4` | `0` | `1` | `55.0625` | `0` | `1.030646992` |
| `4` | `4` | `2` | `1` | `1021.054483` | `173.970037` | `0.06622871596` |
| `12` | `11` | `0` | `1` | `415.0625` | `0` | `1.042614064` |
| `12` | `11` | `2` | `1` | `2076.934631` | `521.9101111` | `0.2135951323` |
| `12` | `12` | `0` | `1` | `451.0625` | `0` | `1.012609117` |
| `12` | `12` | `2` | `1` | `1591.02452` | `521.9101111` | `0.2939132122` |
| `3.5` | `3` | `0` | `1` | `25.25` | `0` | `1.613861386` |
| `3.5` | `3` | `0` | `10` | `0.245075` | `0` | `164.25584` |
| `3.5` | `3` | `0` | `100` | `0.0024500075` | `0` | `16428.54155` |

---

<a id="p396"></a>
## 8. Package 396: Static Decaying Exterior with Periodic Active Core, Meridional Boundary Obstruction, and Global Static Exterior Tori

### 8.1 Tier I — Exact Continuum Theorems (Package 396 `EXTERIOR.md`, `PLANE.md`, `CURVE.md`, `PATCH.md`, `FAR.md`, `REJECTED.md`)

On open $`\mathbb{R}^{1,3}`$, consider a smooth time-$`T`$-periodic finite-work solution ($`D > 0`$, $`N \to e_3`$) where $`N - e_3`$ is allowed to carry a **power-law static tail** while $`W = N_t`$ decays rapidly, letting $`K`$ denote the closed spatial support of $`W`$ over the period (so $`N`$ is static outside $`K`$, not necessarily equal to $`e_3`$).

**Theorem 8.1 (Exterior Time-Derivative Vanishing, Equivariant Reduced Metric Obstruction, and Single-Meridian Closed-Curve Prohibition).**
1. *(Compactness of the active core $`K`$.)* Differentiating $`g^{\mu\nu}(N_{\mu\nu} + (N_\mu\cdot N_\nu)N) = 0`$ in time gives $`g^{\mu\nu} W_{\mu\nu} = F`$ with $`\lvert F\rvert \le C(\lvert W\rvert + \lvert\partial W\rvert)`$. If $`\lvert\partial N\rvert + \lvert\partial^2 N\rvert = o(r^{-1})`$ uniformly on $`[0, T]`$ and all power moments $`\int_0^T\int_{r > 1} r^{2m}(\lvert W\rvert^2 + \lvert\partial W\rvert^2)\,d^3x\,dt < \infty`$ ($`m \ge 0`$) are finite (or via the $`L^2`$-without-moments argument of Paper LXXXI / Package 305), then setting $`U = r W`$, $`v = (r + 1)^m U`$, and $`E_m = \lVert L v\rVert^2 + m(m + 1)(r + 1)^{-2}\lVert v\rVert^2 - \int C[d_y v, d_y v]\,dy`$ yields $`((r + 1/2)^2 E_m)' \ge 0`$ for all $`m`$ beyond a fixed radius, forcing $`E_m \le 0`$ and hence $`W \equiv 0`$ outside a compact active core $`K`$.
2. *(Equivariant Schur-complement boundary obstruction.)* Under equivariance $`N(t, r, \varphi, z) = R_3(n\varphi) F(t, r, z)`$ ($`n \in \mathbb{Z}`$), eliminating $`\partial_\varphi`$ from the inverse metric gives the reduced $`(t, r, z)`$ metric $`\widehat g_{ab} = \mathrm{diag}(-1, 1, 1)_{ab} + F_a^\top P F_b`$ and static meridional metric
   ```math
   G_{ij} = \delta_{ij} + F_i^\top P F_j, \qquad P = I_3 - \frac{u\otimes u}{r^2 + \lvert u\rvert^2}, \qquad u = n e_3\times F.
   ```
   At every outer contact point of $`K`$ (in the $`(r, z)`$ half-plane, $`r > 0`$) with a smooth curve $`\Gamma = \{s = s_0\}`$ ($`s`$ increasing outward, unit Euclidean tangent $`T`$, outward normal $`\nu`$, curvature $`\kappa`$ via $`T' = -\kappa\nu`$, $`v = F'`$, $`w = \partial_\nu F`$, $`D_1 = 1 + v^\top P v`$, $`M = w^\top P v`$), local exponential-weight Carleman continuation of $`F_t`$ forces $`\mathrm{Hess}_G s(T, T) \le 0`$, equivalently
   ```math
   \mathcal{C} := \kappa - w^\top P v' - w^\top P' v + \tfrac{1}{2} v^\top(\partial_\nu P) v + \frac{M}{2 D_1} D_1' \le 0, \qquad \oint_\Gamma \left(\kappa\sqrt{D_1} + \partial_\nu\sqrt{D_1}\right) d\sigma \le 0.
   ```
3. *(Single-meridian closed-curve prohibition and non-convex variation floor.)* If the boundary trace lies on a single meridian ($`F = (\sin\theta, 0, \cos\theta)`$ on $`\Gamma`$, even if $`w`$ and the interior leave the meridian), with $`a = \theta'`$ and $`b = w\cdot E_\theta`$, the condition collapses identically to
   ```math
   \kappa \le b(\arctan a)'.
   ```
   At any extremum of the periodic function $`a`$, $`a' = 0`$; hence **no smooth strictly positively curved closed meridional boundary ($`\kappa > 0`$) can exist** in the single-meridian boundary class (including the ring class of Package 393, even though its 3D torus of revolution has negative Gaussian curvature on the inner side). For any non-convex smooth simple closed $`\Gamma`$, integrating gives $`2\pi \le \oint b\,d(\arctan a)`$ and $`\mathrm{Var}_\Gamma(b)\,\mathrm{osc}_\Gamma(\arctan a) \ge 4\pi`$, forcing total normal-slope variation $`\mathrm{Var}_\Gamma(b) > 4`$. (Separately, no nontrivial smooth localized everywhere-static solution exists globally because the static spatial stress trace is $`\le 1 - s \le 0`$.)

**Theorem 8.2 (Local Two-Direction Collar and Global Smooth Decaying Static Exterior Tori Passing $`\mathcal{C} < 0`$ Everywhere).**
On the meridian circle $`s = \sqrt{(r - 3)^2 + z^2} = 1`$, $`\sigma = \arg(r - 3 + iz)`$, $`n = 1`$:

1. *(Single-meridian average trap vs. two-direction Cauchy–Kowalevski collar.)* On the single-meridian data $`\theta = 2\sin\sigma`$, $`b = -4\sin\sigma`$, $`w = b E_\theta + e_2`$, the loop average $`\overline{\mathcal{C}} = 3 - 2\sqrt{5} \approx -1.472135955 < 0`$ passes the integral test, yet $`\mathcal{C}(0) = \mathcal{C}(\pi) = +1 > 0`$ fails pointwise. Allowing both target directions ($`\theta = \pi/4`$, $`\psi = 2\sigma`$, $`\theta_\nu = -2`$, $`\psi_\nu = 0`$) yields an analytic static collar by Cauchy–Kowalevski with $`\mathcal{C} = 1 + 2(-2 r^4 + \frac{1}{2} r\cos\sigma)/(r^2 + 1/2)^2 < -2`$ everywhere on $`\Gamma`$.
2. *(Global smooth decaying static exterior solution.)* On the full exterior domain $`\Omega = \{s > 1\} \subset \mathbb{R}^3`$ (including the symmetry axis), let $`N = (\mathrm{Re}\,f, \mathrm{Im}\,f, \sqrt{1 - \lvert f\rvert^2})`$ with boundary trace
   ```math
   f\rvert_{s = 1} = \delta e^{i(m\sigma + \varphi)}, \qquad \delta = m^{-5/4}, \qquad f \to 0 \text{ as } \lvert\mathbf{x}\rvert \to \infty \qquad (m \to \infty).
   ```
   Using Kelvin-inversion Schauder bounds in weighted $`C^{1, 1/10}`$ space $`X`$ ($`f = O(\lvert\mathbf{x}\rvert^{-1})`$, $`df = O(\lvert\mathbf{x}\rvert^{-2})`$): the boundary norm is $`O(\delta m^{11/10}) = O(m^{-3/20})`$, contraction in $`X`$ yields a unique smooth globally decaying equivariant static solution on $`\Omega`$ differing from its harmonic extension $`f_0`$ by $`O(m^{-9/20}) = o(m\delta)`$, and $`W^{2, 4}`$ Dirichlet comparison against $`f_* = \delta\chi(s) s^{-m} e^{i(m\sigma + \varphi)}`$ proves $`\partial_\nu f = -m f + o(m\delta)`$ uniformly on $`\partial\Omega`$. Consequently,
   ```math
   \mathcal{C} = 1 - m^3\delta^2(1 + o(1)) = 1 - \sqrt{m}\,(1 + o(1)) < 0
   ```
   uniformly across the entire torus, with finite exterior work and **exact zero** net Noether charge, linear momentum, and angular-momentum flux across $`\partial\Omega`$. Explicitly: this removes the specific `PLANE.md` barrier using an authentic global decaying static exterior, without constructing any interior periodic continuation (which must also contend with the temporal-spectrum decay barrier of Paper LXXXII / Package 306). $`\square`$

### 8.2 Tier II — Verified Numerical Certificates (Package 396 `raw/data.json`, Tables 14–15)

**100%** of Package 396 (all `4` `symbol` Schur-complement checks and all `8` `circles` curvature checks) is independently recomputed from scratch in pure Python stdlib in `verify_paper_c.py`.

**Table 14 (Package 396 — Equivariant Schur-Complement Metric Inversion Across Azimuthal Winding $`n = 0, 1, 7, 23`$ (`symbol`)).**
*Audit maximum (`packet_396/raw/data.json`): `symbol` $`\le 4.061 \times 10^{-16}`$; minimum determinant across all sampled radii and velocities is $`4.8963 > 4.89`$.*

| Winding $`n`$ | $`\min D`$ | Normalized Inversion Error |
|---:|---:|---:|
| `0` | `4.8963` | `1.921805998e-17` |
| `1` | `4.943325` | `3.784942047e-17` |
| `7` | `7.200525` | `8.800183169e-17` |
| `23` | `29.772525` | `4.060944934e-16` |

**Table 15 (Package 396 — Boundary Curvature Functional $`\mathcal{C}`$ on Single-Meridian (`one`) and Two-Direction Collar (`two`) Circles (`circles`)).**
*For `one`, exact analytic values are $`\min\mathcal{C} = -7`$, $`\overline{\mathcal{C}} = 3 - 2\sqrt{5} \approx -1.472135955`$, $`\max\mathcal{C} = +1`$ (numerical fine-step maximum is `1.0000000001554312`, printed faithfully to `1.0000000002`); for `two`, $`\mathcal{C} < -2`$ everywhere. Audit maxima (`packet_396/raw/data.json`): `formula coarse` $`\le 2.760 \times 10^{-7}`$, `metric coarse` $`\le 1.157 \times 10^{-6}`$, `identity coarse` $`\le 4.660 \times 10^{-7}`$, `formula fine` $`\le 1.725 \times 10^{-8}`$, `metric fine` $`\le 7.229 \times 10^{-8}`$, `identity fine` $`\le 2.913 \times 10^{-8}`$ (factor `16` reduction on $`h/4`$), `mean` $`\le 1.439 \times 10^{-7}`$, `min` $`\le 5.332 \times 10^{-8}`$, `max` $`\le 2.500 \times 10^{-9}`$, `resolution` $`\le 2.543 \times 10^{-13}`$.*

| Case | Nodes $`N`$ | Step $`h`$ | $`\min\mathcal{C}`$ | Mean $`\mathcal{C}`$ | $`\max\mathcal{C}`$ | Formula Error | Metric Error | Identity Error |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `one` | `128` | `0.0002` | `-6.999999947` | `-1.472135811` | `1.000000002` | `2.755752588e-07` | `1.155291455e-06` | `4.659470996e-07` |
| `one` | `128` | `5e-05` | `-6.999999997` | `-1.472135946` | `1.0000000002` | `1.722443876e-08` | `7.221751513e-08` | `2.912446773e-08` |
| `one` | `256` | `0.0002` | `-6.999999947` | `-1.472135811` | `1.000000002` | `2.759248836e-07` | `1.156369531e-06` | `4.659471315e-07` |
| `one` | `256` | `5e-05` | `-6.999999997` | `-1.472135946` | `1.0000000002` | `1.724673937e-08` | `7.228107954e-08` | `2.912498864e-08` |
| `two` | `128` | `0.0002` | `-2.746556388` | `-2.54710207` | `-2.259259216` | `8.61556444e-08` | `6.268294075e-07` | `3.434054798e-07` |
| `two` | `128` | `5e-05` | `-2.746556468` | `-2.547102135` | `-2.259259257` | `5.393769875e-09` | `3.918149405e-08` | `2.146252731e-08` |
| `two` | `256` | `0.0002` | `-2.746556388` | `-2.54710207` | `-2.259259216` | `8.61556444e-08` | `6.268294075e-07` | `3.43405365e-07` |
| `two` | `256` | `5e-05` | `-2.746556468` | `-2.547102135` | `-2.259259257` | `5.393849811e-09` | `3.918149405e-08` | `2.146253841e-08` |

---

<a id="p397"></a>
## 9. Package 397: Exterior Optical Geodesics, Azimuthal Slip vs. Spatial Closure, Hyperbolic Instability, and Polarization Holonomy

### 9.1 Tier I — Exact Continuum Theorems (Package 397 `LAYER.md`, `ORBIT.md`, `PROBE.md`, `TURN.md`, `REJECTED.md`)

On the global smooth decaying static exterior solution $`N = R_3(\varphi) F(s, \sigma)`$ of Theorem 8.2 ($`s > 1`$, $`f\rvert_{s = 1} = \delta e^{im\sigma}`$, $`\delta = m^{-5/4}`$, $`m \to \infty`$), linearizing $`g^{\mu\nu}(N_{\mu\nu} + (N_\mu\cdot N_\nu)N) = 0`$ gives both normal perturbation polarizations the identical static optical metric $`g = -dt^2 + G_3`$:

```math
G_3 = G + L^2(d\varphi + A)^2, \qquad u = e_3\times F, \qquad L^2 = r^2 + \lvert u\rvert^2, \qquad A = \frac{u\cdot dF}{L^2}, \qquad G = ds^2 + s^2 d\sigma^2 + dF^2 - L^2 A^2.
```

Define the exterior boundary layer $`B(s) = m^2\delta^2 s^{-2m - 2}`$, critical radius $`s_c = m^{1/(4m + 4)}`$, and stretched radial coordinate $`\xi = (2m + 2)\log(s/s_c)`$ (so $`m B = e^{-\xi}`$, layer offset $`(\log m)/(4m)`$ outside $`s = 1`$, thickness $`O(1/m)`$).

**Theorem 9.1 (Boundary-Layer Optical Geometry, Two Interior Rays with Closed Meridional Projections, and Strong Transverse Hyperbolic Instability).**
1. *(Refined boundary-layer regularity and curvature.)* Lowering the Hölder index in Theorem 8.2 to $`1/24`$, applying $`W^{2, 16/5}`$ Dirichlet bounds (giving $`O(m^{-9/16}) = o(m^{-1/2})`$ gradient error), and rescaling $`2/m`$-balls with interior Schauder interpolation proves $`\partial^j(f - f_*) = o(m^{j - 3/2})`$ ($`0 \le j \le 3`$, $`f_* = \delta s^{-m} e^{im\sigma}`$) uniformly on $`\lvert\xi\rvert \le d`$. Against the conformal comparison metric $`G_* = (1 + B)(ds^2 + s^2 d\sigma^2)`$, we have $`\partial^j(G - G_*) = o(m^{j - 1})`$, $`A_\sigma = m^{-2}(3 + \cos\sigma)^{-2}(e^{-\xi} + o(1))`$, and
   ```math
   \mathrm{Hess}_G s(\partial_\sigma, \partial_\sigma) = 1 - e^{-\xi} + o(1), \qquad K_G = -2m e^{-\xi} + o(m),
   ```
   revealing huge negative Gaussian curvature despite $`G - G_{\mathrm{flat}} = O(1/m)`$.
2. *(Existence of two reflection-free rays with closed meridional projections.)* With conserved azimuthal optical wave-momentum ratio $`p = L^2(\dot\varphi + A(\dot x))`$ ($`G(\dot x, \dot x) = 1 - p^2/L^2`$, $`\Delta\varphi = p\int dt/L^2 - \oint A`$), minimizing length in $`G`$ ($`p = 0`$) and in $`G_3`$ (one positive $`\sigma`$-turn, zero $`\varphi`$-winding, where free azimuthal variations give constant $`\lvert p\rvert \le C m^{-2}`$) on the closed strip $`\lvert\xi\rvert \le d`$ yields two smooth strictly interior geodesics (strictly avoiding both boundaries by distributional concavity of exponential barrier functions $`h(s)`$), located at $`s = s_c + o(m^{-1})`$ with common asymptotic one-turn time
   ```math
   \mathcal{T}_m = 2\pi\left(1 + \frac{\log m}{4m} + \frac{1}{2m} + o(m^{-1})\right).
   ```
   The $`p = 0`$ ray closes in the meridional plane but incurs nonzero azimuthal slip, whereas the spatially closed $`G_3`$ geodesic closes in $`\mathbb{R}^3`$ via a compensating $`O(m^{-2})`$ momentum ratio:
   ```math
   \Delta\varphi\rvert_{p = 0} = -m^{-2}(I + o(1)), \qquad I = \int_0^{2\pi}\frac{d\sigma}{(3 + \cos\sigma)^2} = \frac{6\pi}{8^{3/2}}, \qquad p_{\mathrm{closed}} = m^{-2}(1 + o(1)).
   ```
3. *(Transverse hyperbolic instability of length minimizers.)* Eliminating the cyclic coordinate reduces fixed-$`p`$ projections to $`\int(d\ell_H + p A)`$ ($`H = (1 - p^2/L^2)G`$), whose normal Jacobi equation $`y'' + (K_H + b^2 - \partial_n b)y = 0`$ ($`b = -p *_H dA = O(m^{-3})`$) reduces uniformly to $`y'' - 2m(1 + o(1))y = 0`$ along **both** projected orbits. Monotone Volterra comparison bounds the unstable Floquet multiplier cleanly:
   ```math
   \log\Lambda_m = 2\pi\sqrt{2m}\,(1 + o(1)).
   ```
   Thus global length minimization in the loop homotopy class coexists with strong exponential transverse divergence of nearby free trajectories.

**Theorem 9.2 (High-Frequency Gaussian-Beam Readout, Core Decoupling, and Normal-Bundle Polarization Holonomy Erasure).**
1. *(Sequential Gaussian-beam limit and static-exterior decoupling.)* In the normal bundle of the static minimal graph, linearized perturbations satisfy $`-D_t^2 Z + \Delta_{G_3}^\perp Z + \mathcal{V} Z = 0`$ with symmetric zero-order $`\mathcal{V}`$ and action-density transport $`2 D_{\nabla\Phi} a + (\Box_g\Phi) a = 0`$. Fixing a large $`m`$ and a finite number of ray turns, then sending probe wavelength $`h \to 0`$ with Gaussian-beam width $`\sqrt{h}`$ (positive-imaginary-part phase Hessian $`P Q^{-1}`$ preserved through caustics by symplectic $`Q^* P - P^* Q = 2i I`$), the normalized quadratic work of the linear probe passing through any fixed open aperture around the predicted return point tends to `1` (requiring azimuthal resolution better than $`O(m^{-2})`$ to separate $`p = 0`$ from $`p_{\mathrm{closed}}`$). For the static exterior of Theorem 8.2 we have $`N_t \equiv 0`$ outside $`s = 1`$. The probe calculation requires no periodic core. No interior continuation is proved, nor can $`\mathcal{T}_m`$ be identified with an interior period.
2. *(Unit-rate polarization rotation and full-turn erasure.)* Comparing polarizations in the polar-geodesic tangent frame $`E`$ (upper block $`I - f_{\mathrm{lab}} f_{\mathrm{lab}}^\top/(1 + N_3)`$, lower row $`-f_{\mathrm{lab}}^\top`$), the orthonormal graph normals $`\mathcal{U} = (-J^\top, E)^\top C^{-1/2}`$ ($`J = E^\top d_{\mathbf{x}} N`$, $`C = I + J J^\top`$) satisfy $`z' + \Omega z = 0`$ with $`\Omega = \mathcal{U}^\top\mathcal{U}'`$. Along both meridional circuits, $`J J^\top = m^{-1}(I + o(1))`$ and $`J' = m J_0 J + o(m^{1/2})`$ give $`C' = o(1)`$ and
   ```math
   \Omega = -J_0 + o(1), \qquad z(\sigma) = R(\sigma - \sigma_0) z(\sigma_0) + o(1),
   ```
   reversing sign under $`m \mapsto -m`$ or ray reversal. Consequently, linear polarization rotates by nearly $`\pm\pi/4`$ over $`1/8`$ turn and $`\pm\pi/2`$ (orthogonal) over $`1/4`$ turn, yet accumulates asymptotically $`\pm 2\pi`$ over one closed meridional loop — nearly erasing the polarization holonomy if measured only after a full turn. $`\square`$

### 9.2 Tier II — Verified Numerical Certificates (Package 397 `raw/data.json`, Tables 16–17)

**100%** of Package 397 (all `5` `model` records and all `20` `trial` records across `±m`, `n = 64, 128`, and both finite-difference steps `0.01, 0.002`) is independently recomputed from scratch in pure Python stdlib in `verify_paper_c.py`.

**Table 16 (Package 397 — Conformal Comparison Metric $`G_*`$ Geodesic Radius, Period, Gaussian Curvature, Layer Hessians, and Floquet Exponent (`model`)).**
*Audit maxima (`packet_397/raw/data.json`): `radius` $`\le 4.441 \times 10^{-16}`$, `period` $`\le 1.777 \times 10^{-15}`$, `curvature` $`\le 3.534 \times 10^{-12}`$, `Hessian` $`\le 7.549 \times 10^{-12}`$, `log_gain` $`\le 1.005 \times 10^{-9}`$, `radial` $`\le 1.006 \times 10^{-9}`$, `time limit` (at $`m = 4099`$) $`\le 2.434 \times 10^{-4}`$.*

| $`m`$ | Radius $`s_c`$ | Period $`\mathcal{T}`$ | Curvature $`K_G`$ | Inner Hessian ($`\xi = -1`$) | Outer Hessian ($`\xi = +1`$) | Floquet $`\log\Lambda`$ |
|---:|---:|---:|---:|---:|---:|---:|
| `19` | `1.037491196` | `6.688095807` | `-33.53809278` | `-1.521071369` | `0.6596494813` | `38.73215549` |
| `73` | `1.014600354` | `6.418437371` | `-139.9116817` | `-1.669464138` | `0.6424602177` | `75.92001693` |
| `257` | `1.005391494` | `6.329339132` | `-506.5311093` | `-1.706155262` | `0.6358512904` | `142.4496636` |
| `1031` | `1.001682199` | `6.296806395` | `-2053.088719` | `-1.715814792` | `0.6332648007` | `285.3147334` |
| `4099` | `1.000507354` | `6.287139879` | `-8187.690263` | `-1.717804791` | `0.632461637` | `568.8972381` |

**Table 17 (Package 397 — Prescribed-Circle Exterior Trial Map at $`n = 128`$, Step `0.002`: Azimuthal Slip, Closure Momentum Ratio, and Polarization Holonomy in Radians (`trial`)).**
*Exact analytic limits as $`\lvert m\rvert \to \infty`$: $`m^2\Delta\varphi \to \mp 6\pi/8^{3/2} \approx \mp 0.8330405509`$, $`m^2 p \to \pm 1`$, $`1/8`$-turn angle $`\to \pm\pi/4 \approx \pm 0.7853981634`$, full-turn angle $`\to \pm 2\pi \approx \pm 6.283185307`$. Audit maxima across both grids ($`n = 64, 128`$) and both steps (`0.01, 0.002`) (`packet_397/raw/data.json`): `root` $`\le 8.515 \times 10^{-16}`$, `frame` $`\le 1.333 \times 10^{-15}`$, `reverse` `0` (exact), `angular` $`\le 1.111 \times 10^{-16}`$, `reverse angle` `0` (exact), `angle grid` $`\le 1.014 \times 10^{-8}`$, `angle step` $`\le 1.116 \times 10^{-4}`$, `shift limit` $`\le 1.005 \times 10^{-3}`$, `p limit` $`\le 3.854 \times 10^{-4}`$, `eighth` $`\le 1.308 \times 10^{-5}`$, `full` $`\le 1.046 \times 10^{-4}`$.*

| Signed $`m`$ | $`m^2\Delta\varphi`$ | $`m^2 p_{\mathrm{closed}}`$ | $`1/8`$-Turn Angle (rad) | Full-Turn Angle (rad) |
|---:|---:|---:|---:|---:|
| `19` | `-0.9096485628` | `1.011221332` | `0.7866290426` | `6.29355724` |
| `-19` | `0.9096485628` | `-1.011221332` | `-0.7866290426` | `-6.29355724` |
| `73` | `-0.8622943961` | `1.007721629` | `0.785478176` | `6.283864409` |
| `-73` | `0.8622943961` | `-1.007721629` | `-0.785478176` | `-6.283864409` |
| `257` | `-0.8437573614` | `1.003441169` | `0.7854040341` | `6.283235453` |
| `-257` | `0.8437573614` | `-1.003441169` | `-0.7854040341` | `-6.283235453` |
| `1031` | `-0.8363735819` | `1.001196771` | `0.7853980338` | `6.283184468` |
| `-1031` | `0.8363735819` | `-1.001196771` | `-0.7853980338` | `-6.283184468` |
| `4099` | `-0.8340447773` | `1.000385334` | `0.7853976645` | `6.283181327` |
| `-4099` | `0.8340447773` | `-1.000385334` | `-0.7853976645` | `-6.283181327` |

---

## 10. Structural Synthesis Across Packages 390–397

Taken together, the eight sealed packages of this Centennial 100th monograph trace a complete, strictly scoped progression from **prescribed-cylinder dynamics (§§2–4)** through **free three-dimensional rings and universal return obstructions (§§5–7)** to **static-exterior active cores and exterior optical geometry (§§8–9)** inside the unmodified pure-root action $`\mathcal{L}_0 = 1 - \sqrt{D}`$:

1. **Cylinder Dynamics — Symmetry Breaking, Width Restoration, and Neutrality Thresholds (§§2–4):** On the periodic-$`x`$ cylinder, breaking half-period symmetry opens a continuum even-harmonic scattering channel that permits stimulated phase-sensitive work/charge gain and attenuation ($`\mathcal{G} = 1 - \frac{2}{\omega R}\sin(2\arg C)\int U^2\,ds + o(R^{-1})`$) with growing localized eigenmodes in this even sector excluded outside the $`O(\sigma)`$ threshold disk (Package 390). In the protected radial, reflection-even, half-period sector with positive action slope in $`d = 2`$, the first-order action lift $`E_1 > 0`$ of Paper XCIX §9 generates an isolated internal width-oscillation eigenmode at $`\Omega \sim 2\sqrt{E_1/(q^2 I_r)}\,\sigma^{3/2}`$ (Package 391), yielding coherent first-order quantile oscillation on fixed time horizons and equal-budget antiphase pairs — while proving that neither matched total energy nor matched global flux virial certifies velocity return. Passing to the locally neutral counter-rotating sector on the same cylinder identifies the sharp $`d = 2`$ diffraction threshold $`M_* = m/(2k^2 + 1)`$ for first harmonics with finite second moment, below which work in moving windows of uniformly bounded area decays at least as fast as $`\tau^{-1}`$, while in $`d = 1`$ an exact Satsuma–Yajima 2-soliton breather achieves finite-amplitude recurrent compression with full-PDE $`O_T(\epsilon^3)`$ control over $`0 \le t \le T/\epsilon^2`$ (Package 392).
2. **Closing the Geometry in Open $`\mathbb{R}^{1,3}`$ — Free-Ring Drift and Unconditional Return Barriers (§§5–7):** Removing prescribed longitudinal periodicity by closing the neutral core into a free axisymmetric ring converts stationary confinement into outward radial acceleration $`\bar r(t) - \bar r(0) = \frac{t^2}{2R}(1 + O_T(\epsilon))`$ whose subleading defect $`(1 - R\ddot{\bar r})/\epsilon^2 \to 3/b^2`$ cleanly measures cross-section width at matched total 3D work (Package 393). Simultaneously, a three-stage hierarchy of exact 3D obstructions narrows the admissible landscape for exact periodic return on open $`\mathbb{R}^{1,3}`$ with quiet asymptotic vacuum:
   - *Weak-field symmetry-free obstruction* (Package 393 Theorem 5.2): uniformly small $`\lvert N - e_3\rvert + \lvert\partial N\rvert \le \delta \ll 1`$ forbids both uniform localization and exact periodic return.
   - *Strong-field & spherical obstructions* (Package 394 Theorems 6.1–6.2): even without derivative smallness, exact return requires escaping the pointwise distortion band $`(2q - 1)/(q + 1) < \lambda N_3 < 3/(q + 1)`$ ($`\max q > 2`$ on any great circle, sharp on one slice), is impossible under the stated uniform quiet-tail hypotheses for **all-amplitude spherically symmetric** maps $`N(t, r) \in S^2`$, imposes explicit thin-ring gradient/stress floors, and forces transverse equipartition at every compact support edge.
   - *Unconditional Carleman exclusion* (Package 395 Theorems 7.1–7.2): **every** nontrivial smooth compactly supported state obeys the support envelope of Theorem 7.1 and cannot return, even up to spatial and background-preserving target isometries. Separately, a nontrivial periodic state with tail $`r M \to 0`$ and finite moments $`\int r^{2m}(\lvert\partial f\rvert^2 + \lvert f\rvert^2/r^2) < \infty`$ for every positive integer $`m`$ is excluded by Theorem 7.2. The support envelope and the isometry argument here apply to the compact case.
3. **The Surviving Open Window — Power-Law Static Exteriors and Exterior Optical Geometry (§§8–9):** The Carleman exclusion of Package 395 pinpoints the exact mathematical gap left open in $`\mathbb{R}^{1,3}`$: a periodic active core surrounded by a **power-law static decaying exterior** ($`N - e_3 = O(r^{-p})`$, $`N_t \equiv 0`$ outside a compact active core $`K`$, Package 396 Theorem 8.1). Even here, equivariant Schur-complement Carleman continuation forbids every smooth strictly positively curved single-meridian boundary ($`\kappa \le b(\arctan a)'`$). Only by engaging **both** $`S^2`$ target directions does a global smooth decaying static exterior torus pass the curvature gate uniformly ($`\mathcal{C} = 1 - \sqrt{m}(1 + o(1)) < 0`$, zero net fluxes, Package 396 Theorem 8.2). Probing this authentic static exterior with high-frequency perturbations uncovers two reflection-free optical geodesics with closed meridional projections (a meridionally closed $`p = 0`$ ray with leading azimuthal slip $`-6\pi/(8^{3/2} m^2)`$ and a spatially closed ray with $`p_{\mathrm{closed}} \sim m^{-2}`$) that minimize length in their respective strip problems and are strongly transversely unstable ($`\log\Lambda_m \sim 2\pi\sqrt{2m}`$), carrying asymptotically unit-rate normal-bundle polarization rotation that nearly cancels after one full meridional turn (Package 397 Theorems 9.1–9.2). Whether any smooth nonlinear **interior periodic continuation** exists across the separating torus remains an explicit open problem (`OPEN-396.1`, `OPEN-397.4`).

---

## 11. Tier III — Unified Exclusions and 31-Item `OPEN` Ledger

### 11.1 Scope Exclusions Preserved Verbatim From Primary `REJECTED.md` Files

- **Package 390 (`packet_390/REJECTED.md`):** Negative rotating-frame energy does not prove dynamical growth; radiative gain is drawn from the cycle's energy and charge and requires an incident perturbation (an unperturbed cycle does not radiate spontaneously); two-phase mean gain `1 + 2|b_1|^2` compares two separate trials on the same background rather than two consecutive pulses on an already-recoiled state; zero rotating-frame frequency $`\nu = 0`$ corresponds to physical frequency $`\omega`$, not zero physical frequency; the global target tilt $`P_{i\omega}(m e) = 0`$ alters the far vacuum and is not a localized mode; threshold stability, asymptotic stability, and uniform infinite-time bounds at fixed $`\epsilon > 0`$ are not established.
- **Package 391 (`packet_391/REJECTED.md`):** No local width deformation exists at the exact constrained minimum $`(E_0, Q_0)`$ (equal-budget antiphase pairs live at $`(E_0 + \Delta E, Q_0)`$); matching quantile radii and global flux virial $`M`$ does not certify velocity or state return; breaking half-period symmetry in the core opens the Package 390 scattering channel; zero total $`\mathbf{Q}`$ via remote compensation does not produce a locally neutral core or an isolated neutral periodic object; the $`d = 1`$ exclusion rules out only $`o(\sigma)`$ modes in the same symmetry sector.
- **Package 392 (`packet_392/REJECTED.md`):** Pointwise vanishing of the entire internal Noether vector $`\mathbf{J}^0 \equiv 0`$ prohibits motion identically (the neutral core achieves pointwise $`J^0_3 \equiv 0`$ and period-averaged $`\langle\mathbf{J}^0\rangle_x \equiv 0`$); $`x`$-periodicity is prescribed (no 3D closed body is obtained); $`H`$ is a slow modulation invariant rather than a new exact full-PDE conserved integral; the $`d = 1`$ breather return is asymptotic over fixed finite cycles as $`\epsilon \to 0`$ and does not establish eternal nonlinear attraction or stability at fixed $`\epsilon > 0`$.
- **Package 393 (`packet_393/REJECTED.md`):** Zero linear momentum, angular momentum, and internal Noether vector do not arrest outward ring acceleration; the equal-work family requires growing frequency $`k = \beta/\epsilon`$ as $`n \to \infty`$ (with fixed $`k`$, work grows linearly with ring circumference); comoving cross-section preservation holds on $`t_D = \sqrt{Rw} \ll 2\pi R`$, not over a full ring traversal; the weak-field volume obstruction requires uniform smallness $`\lvert N - e_3\rvert + \lvert\partial N\rvert \le \delta \ll 1`$ and does not exclude strong-field or nontrivial-topology configurations.
- **Package 394 (`packet_394/REJECTED.md`):** Sharpness of $`q = 2`$ is proved for the single-slice six-virial plus internal-virial test on a great circle and does not construct a cycle; the all-amplitude spherical no-cycle theorem requires angular independence of the map $`N(t, r)`$ itself (not merely axisymmetric energy density) and laboratory return without target rotation; thin-ring stress floors require the stated bounds on $`\theta`$ and $`\delta_*`$; half-space edge equipartition requires compact total support over the interval.
- **Package 395 (`packet_395/REJECTED.md`):** Compact support refers to the full state $`(N - e_3, \Pi)`$, not a work-quantile radius or detector threshold; exact return is excluded in laboratory slices modulo fixed spatial Euclidean isometries and background-preserving target isometries, not for single-observable or energy-only recurrence; the nonlinear constant $`M_0`$ depends on the Hessian and lower bound of $`D > 0`$, so practical defect bounds are not uniform across arbitrarily rough data; power-law tails outside the super-polynomial moment hypothesis are not covered by Theorem 7.2.
- **Package 396 (`packet_396/REJECTED.md`):** Full periodicity applies to $`(N, \Pi)`$; exterior staticity does not imply compact support of $`N - e_3`$; the local meridional convexity barrier requires equivariance of the map itself near the contact point (not merely axisymmetric stress); positive curvature applies to the outer contour of the active region $`K`$ in $`(r, z)`$, not to an initial energy contour; neither the local collar nor the global static exterior solution of Theorem 8.2 establishes existence of an interior periodic continuation.
- **Package 397 (`packet_397/REJECTED.md`):** The closed rays live on the specific large-$`m`$ static exterior family without making $`s = 1`$ a physical mirror or proving existence of a full interior-plus-exterior periodic solution; meridional closure ($`p = 0`$) and spatial closure ($`p_{\mathrm{closed}}`$) are distinct, and $`p`$ is an optical wave-momentum ratio rather than source charge; length minimization in homotopy class coexists with strong instability ($`\Lambda_m`$ is a Jacobi return-map multiplier, not a work-amplification factor); wavepacket capture holds in the sequential limit $`m`$ fixed then $`h \to 0`$, not uniformly at fixed frequency; polarization holonomy requires comparing frames via polar-geodesic axes along partial turns.

### 11.2 Unified 31-Item `OPEN` Ledger (Packages 390–397)

**Table 18 (Unified 31-Item `OPEN` Ledger Across Sealed Primary Packages `390–397`).**
*Every item is bound verbatim to its archived primary `OPEN.md` file inside `PAPER_C_PRIMARY_INPUTS.zip` (`3` items in Package 390 + `4` items each in Packages `391–397` = `31` total).*

| ID | Package | Primary Archive Source | Status | Exact Open Mathematical Problem |
|---|---|---|---|---|
| `OPEN-390.1` | 390 | `packet_390/OPEN.md` | OPEN | Resolve the remaining $`\lambda = i\omega + O(\sigma)`$ threshold disk simultaneously retaining soft $`j = 0`$ and $`j = \pm 2`$ modes under the exact target-tilt cancellation (`x`-reflection-even subsector): determine the sign of any threshold detuning and whether soft coupling produces genuine exponential growth or dispersive escape. |
| `OPEN-390.2` | 390 | `packet_390/OPEN.md` | OPEN | Establish a complete linear spectral decomposition of an arbitrary small perturbation into scattering part, any threshold growing modes, and threshold remainder, accounting for distinct low-frequency resolvent kernels in $`d = 1`$ vs. $`d = 2`$. |
| `OPEN-390.3` | 390 | `packet_390/OPEN.md` | OPEN | Determine the late spatial distribution of finite-bandwidth, finite-amplitude recoil: whether the core relaxes onto a nearby Package 389 relative-cycle branch or excites long-lived internal rearrangement beyond second-order control. |
| `OPEN-391.1` | 391 | `packet_391/OPEN.md` | OPEN | Determine the long-time fate of the $`d = 2`$ slow width oscillation at fixed small finite amplitude over many slow periods: identify the lowest harmonic multiple entering the continuous spectrum and prove whether its radiation projection is nonzero. |
| `OPEN-391.2` | 391 | `packet_391/OPEN.md` | OPEN | Determine whether a single connected, locally neutral core with zero local internal angular momentum admits an intrinsic width-restoring oscillation without substituting a remote global compensator. |
| `OPEN-391.3` | 391 | `packet_391/OPEN.md` | OPEN | Quantify how breaking half-period symmetry inside the core itself couples the Package 391 width oscillation to the Package 390 radiative-gain channel in the presence of a symmetry-breaking component. |
| `OPEN-391.4` | 391 | `packet_391/OPEN.md` | OPEN | Analyze the spectral gap scale $`O(\sigma)`$ and threshold resonance in $`d = 1`$, where excluding $`o(\sigma)`$ eigenmodes does not yet resolve profile persistence or loss. |
| `OPEN-392.1` | 392 | `packet_392/OPEN.md` | OPEN | Determine the $`O(\epsilon^{-3})`$ scale evolution of the $`d = 2`$ critical neutral profile at fixed exact work, separating preparation-dependent corrections from intrinsic width dynamics without transferring the charged Package 391 coefficient. |
| `OPEN-392.2` | 392 | `packet_392/OPEN.md` | OPEN | Determine whether the $`d = 1`$ neutral 2-soliton breather leaks radiation at fixed arbitrarily small $`\epsilon > 0`$ beyond the $`O(\epsilon^{-2})`$ horizon via higher temporal harmonics coupled to open transverse frequencies, and prove a nonzero radiative amplitude if present. |
| `OPEN-392.3` | 392 | `packet_392/OPEN.md` | OPEN | Analyze the effect of breaking half-period symmetry and azimuthal-spatial locking in the neutral diffraction regime, where zero-mode control used in the first-harmonic bound is lost. |
| `OPEN-392.4` | 392 | `packet_392/OPEN.md` | OPEN | Determine whether supercritical data ($`M > M_*`$) with $`H_c = 0`$ can sustain a constant global second moment while periodically exchanging work between distinct internal length scales and repeating the profile. |
| `OPEN-393.1` | 393 | `packet_393/OPEN.md` | OPEN | Determine the fate of the free-ring cross-section on the longer radius timescale $`t \sim R \gg \sqrt{Rw}`$, where local wavenumber $`n/r`$ and work per unit length evolve slowly and may exit the threshold regime. |
| `OPEN-393.2` | 393 | `packet_393/OPEN.md` | OPEN | Quantify the effect of small perturbations breaking the combined spatial-target rotational equivariance of the free ring (while the volume virial obstruction remains symmetry-free, cross-section control relies on equivariance). |
| `OPEN-393.3` | 393 | `packet_393/OPEN.md` | OPEN | Determine whether finite-gradient meridional dynamics can saturate the exact radial-acceleration cancellation condition repeatedly without losing spatial localization while simultaneously balancing axial and planar stresses. |
| `OPEN-393.4` | 393 | `packet_393/OPEN.md` | OPEN | Construct a free closed version of the charged Paper XCIX §9 branch and determine its spectrum and escape rate under free centre motion (where the weak-field volume obstruction already caps fixed-ball residence). |
| `OPEN-394.1` | 394 | `packet_394/OPEN.md` | OPEN | Combine the global ring virial identities with the half-space edge transverse-gradient conditions across shrinking cuts (including target-equator crossings) to obtain a quantitative obstruction using variable meridional cross-section slope even at non-thin thickness. |
| `OPEN-394.2` | 394 | `packet_394/OPEN.md` | OPEN | Determine whether controlling angular correlations in the sphere-averaged Noether current extends the all-amplitude spherical no-cycle proof to non-spherical branches with non-compact outer patterns. |
| `OPEN-394.3` | 394 | `packet_394/OPEN.md` | OPEN | Generalize the single-parameter pointwise distortion test to general smooth target-space variations on $`S^2`$ and test whether simultaneous saturation can be excluded across hemisphere crossings and strong anisotropy. |
| `OPEN-394.4` | 394 | `packet_394/OPEN.md` | OPEN | Derive a quantitative lower bound on the finite-time recurrence defect for spherically symmetric data at fixed tail resolution, beyond the qualitative exclusion of exact periodicity. |
| `OPEN-395.1` | 395 | `packet_395/OPEN.md` | OPEN | Determine whether exact periodic return is possible with finite total work and a static power-law tail when only the time-dependent component decays faster than all powers (requiring principal-part control relative to a non-constant background). |
| `OPEN-395.2` | 395 | `packet_395/OPEN.md` | OPEN | Establish a quantitative lower bound on the fraction of total work forced to propagate to radius $`O(t)`$ in terms of initial data norms (since the support-radius law tracks arbitrarily weak edges and the Gaussian defect bound carries exponential constants). |
| `OPEN-395.3` | 395 | `packet_395/OPEN.md` | OPEN | Construct directional flux-sensitive diagnostics for local finite-window recurrence that distinguish genuine external inflow from conservative exchange with an adjacent shell (improving on unsigned cutoff errors). |
| `OPEN-395.4` | 395 | `packet_395/OPEN.md` | OPEN | Determine how the Carleman return obstructions change over non-constant static background maps whose spatial derivatives do not vanish at the boundary of the active region. |
| `OPEN-396.1` | 396 | `packet_396/OPEN.md` | OPEN | Determine whether the global smooth decaying static exterior torus of Theorem 8.2 admits a nontrivial smooth periodic interior continuation matching all jets on the separating torus (which must also evade the temporal-spectrum decay barrier of Paper LXXXII / Package 306). |
| `OPEN-396.2` | 396 | `packet_396/OPEN.md` | OPEN | Determine whether a non-convex smooth simple closed meridional boundary carrying a single-meridian trace can satisfy both the pointwise curvature inequality and the global $`\mathrm{Var}_\Gamma(b) > 4`$ floor when the normal slope is constrained by a global static exterior PDE. |
| `OPEN-396.3` | 396 | `packet_396/OPEN.md` | OPEN | Quantify the minimum gradient or work-budget cost required to transition from a weak global static exterior solution (which already passes $`\mathcal{C} < 0`$) to genuinely strong periodic interior motion while maintaining exact global conservation balances. |
| `OPEN-396.4` | 396 | `packet_396/OPEN.md` | OPEN | Formulate a replacement boundary obstruction at non-smooth active-core boundaries, at symmetry-axis contact ($`r = 0`$), or without azimuthal equivariance of the map. |
| `OPEN-397.1` | 397 | `packet_397/OPEN.md` | OPEN | Compute the returning work fraction for a finite-aperture probe in a joint large-$`m`$, high-frequency regime with uniform beam-spreading and two-dimensional transverse diffraction control beyond the single-ray return-map derivative. |
| `OPEN-397.2` | 397 | `packet_397/OPEN.md` | OPEN | Determine whether the global static exterior torus hosts any linearly stable closed optical rays outside the studied $`\lvert\xi\rvert \le d`$ boundary layer or at substantially different azimuthal momentum ratios $`p`$. |
| `OPEN-397.3` | 397 | `packet_397/OPEN.md` | OPEN | Compute the first non-integer subleading remainder of the normal-bundle polarization rotation angle on the exact spatially closed geodesic beyond the leading $`\pm 2\pi`$ full-turn cancellation. |
| `OPEN-397.4` | 397 | `packet_397/OPEN.md` | OPEN | Determine whether the global static exterior solution of Package 396 admits an active interior continuation and, if so, how an active interior responds to an exterior probe reaching the separating torus (which exterior-only rays do not distinguish at leading order). |

---
