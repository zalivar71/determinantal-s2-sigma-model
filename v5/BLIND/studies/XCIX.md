# Study XCIX

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. Local notation, section and equation numbers belong to this study. Verify the action and the exterior in each argument. The common starting point is [A–C](../base/CORE.md). References to original tables and computations describe the source edition. A missing line is marked below.

## 1. Model Setup, Provenance, and Epistemological Framework

### 1.1 Unmodified Pure-Root Action and Exact Conserved Currents

We study smooth classical maps $`N : \mathcal{M} \to S^2 \subset \mathbb{R}^3`$ ($`\lvert N\rvert = 1`$) on flat Minkowski spacetime $`(\mathbb{R}^{1,3}, \eta)`$ — or on flat spatial cylinders $`\mathbb{R}_t \times \mathbb{T}^2_{xy} \times \mathbb{R}_z`$ (§2) and $`\mathbb{R}_t \times S^1_{x,l} \times \mathbb{R}^d_y`$ (§§8–9) with explicitly declared prescribed periodicity — using signature $`(-, +, +, +)`$ and the unmodified, potential-free determinantal root action at $`\alpha = 0`$:

```math
\mathcal{L}_0(N, \partial N) = 1 - \sqrt{D}, \qquad D = -\det(g_{\mu\nu}) > 0, \qquad g_{\mu\nu} = \eta_{\mu\nu} + \partial_\mu N \cdot \partial_\nu N.
```

In any local orthonormal frame of $`T_{N(t,x)} S^2`$, writing $`U = \partial_t N`$, spatial derivatives $`N_i = \partial_i N`$ ($`i = 1, 2, 3`$), spatial pullback matrix $`S = I_2 + \sum_{i=1}^3 N_i N_i^\top`$, and spacetime pullback matrix $`M = S - U U^\top = I_2 + \partial_\mu N \otimes \partial^\mu N`$, the matrix determinant lemma gives $`D = \det M > 0`$. Setting $`L = \sqrt{D}\,M^{-1}`$ ($`\det L = 1`$), the Euler–Lagrange PDE takes the covariant divergence and minimal-graph forms

```math
\nabla_\mu(L\,\partial^\mu N) = 0, \qquad g^{\mu\nu}(N_{\mu\nu} + (N_\mu\cdot N_\nu)N) = 0, \qquad \Pi = L U, \qquad h_{\mathrm{tot}} = 1 + e = \sqrt{\det S + \Pi^\top S \Pi}.
```

The exact vacuum-subtracted stress-energy tensor $`T^{\mu\nu}`$, transverse topological area-form density $`j`$ (and dual vector $`B_i`$), and internal $`SO(3)`$ Noether current $`\mathbf{J}^\mu`$ are

```math
\begin{aligned}
T^{\mu\nu} &= \eta^{\mu\nu} - \sqrt{D}\,g^{\mu\nu}, & e &= T^{00} = h_{\mathrm{tot}} - 1, & p_i &= T^{0i} = -\Pi\cdot N_i, \\
j &= N\cdot(N_x \times N_y), & w &= T^{00} - j, & \mathbf{J}^\mu &= -\sqrt{D}\,g^{\mu\nu}\,N\times \partial_\nu N,
\end{aligned}
```

satisfying $`\partial_\mu T^{\mu\nu} = 0`$, $`\partial_\mu \mathbf{J}^\mu = 0`$, and the exact excess-work balance $`\partial_t w + \nabla\cdot F = 0`$ ($`F_i = T^{0i} + (N\cdot(N_t\times N_y), -N\cdot(N_t\times N_x), 0)_i`$) identically on every smooth solution. Because Packages `382–389` treat periodic degree-2 tori (§2), open degree-1 and degree-$`n`$ columns (§§3–7), quiet-vacuum and periodic-$`x`$ broad beams (§8), and periodic-$`x`$ relative cycles (§9), local section-specific notation is explicitly disambiguated at the start of every section.

### 1.2 Sealed Provenance, Curated Archive, and Two-Tier Verification Scope

This monograph is the series' third **eight-package** consolidation, uniting eight consecutive sealed preregistered primary packages (`original local review`):

- **Package 382** (`packet_382/`, sealed commit `cc511df04c8fb78bf3db1bf9b014b29060703b4d`, preregistration `8474b7810078b9b4660bd2d5d8324a07c2ecc79b`, stages `4e3cd76ad`, `f7dcf3924`, `76a13cc12`, `b2a8d1228`, scientific parent `df219876ae5e89f17872146f456654a35e49fba7`),
- **Package 383** (`packet_383/`, sealed commit `57d9cb843c8f94d6cd83f8dda1578a95be6a4034`, preregistration `afb63248403056fc368ddf356933c27677b2d548`, stages `f035eb88f`, `2740e1c37`, `57f6dca8b`, scientific parent `cc511df04c8fb78bf3db1bf9b014b29060703b4d`),
- **Package 384** (`packet_384/`, sealed commit `055004bcb6f5dbba951f975d0415a9f13e526645`, preregistration `3fc436fd52153f60c9fb30819f4b69d9c58c1854`, stages `278830c2e`, `456b625aa`, `cdbbb8f53`, `4ca891d31`, scientific parent `57d9cb843c8f94d6cd83f8dda1578a95be6a4034`),
- **Package 385** (`packet_385/`, sealed commit `f905f63ca6b68baac92ca78b9fe5b5c320d25349`, preregistration `5006f3f6f81d12a936fc569d0b7cf5aa268e8574`, stages `100b0f8ca`, `3af5824c0`, `342860d0c`, scientific parent `055004bcb6f5dbba951f975d0415a9f13e526645`),
- **Package 386** (`packet_386/`, sealed commit `bf4c1316f064049533b080a8268808282e1ac00d`, preregistration `d7417b69ad08b61b727339a21f91f32fb30b56ec`, stages `24e98d598`, `35c849cb2`, `1db77a6a6`, scientific parent `f905f63ca6b68baac92ca78b9fe5b5c320d25349`),
- **Package 387** (`packet_387/`, sealed commit `63c93d8078e73e242d0cd969029343ab67d8bedc`, preregistration `3a7b6c4b11449d62f9c13bafa17b8521dd7d2ac9`, stages `e779a0fcc`, `a29022438`, `675903c23`, scientific parent `bf4c1316f064049533b080a8268808282e1ac00d`),
- **Package 388** (`packet_388/`, sealed commit `c0f1f3d79d00836b2d0fad3682e41f1d9e625074`, preregistration `a731cb38f581a4c7c62a220c24fd2b5b50166528`, stages `c237b7021`, `bb600cc16`, `a1fd7ed88`, scientific parent `63c93d8078e73e242d0cd969029343ab67d8bedc`),
- **Package 389** (`packet_389/`, sealed commit `77deb571847f1e6b31ff4c20e4a898dbd0c3c06e`, preregistration `ab08eba0465ab2d60a8e54c172d0fc454877abed`, stages `a97d6353e`, `89f8f4190`, `b3361482f`, scientific parent `c0f1f3d79d00836b2d0fad3682e41f1d9e625074`).

The accompanying archive `PAPER_XCIX_PRIMARY_INPUTS.zip` is a deterministic **curated primary-evidence subset** bundling **44 of 154** source `SHA256SUMS` entries (`35` clean verbatim pure-PDE `.md` derivations, open ledgers, exclusion records, correction note, and test summaries plus `9` clean verbatim primary `.json` files: all `8` primary numerical certificates `packet_382..389/raw/data.json` and the archived pre-correction `packet_382/raw/first.json`), together with all `8` clean verbatim package `SHA256SUMS` manifests and root `manifest.json` (`53` ZIP members total, fixed UTC timestamp `2026-12-16 00:00:00`, `extra_len=0`, zero macOS resource forks, zero staging placeholders). All `110` omitted entries — including one glossary-linked setup file per package (`CUTS.md`, `OPENPLANE.md`, `ONE.md`, `KICK.md`, `FRONT.md`, `RETURN.md`, `MOMENT.md`, `BRANCH.md`), auxiliary comparison notes and supplements (`382/COMPARE.md`, `382/CORRECTION.md`, `383/COMPARE.md`, `384/COMPARE.md`, `384/BRIDGE.md`, `384/TEST.md`, `385/BOUND.md`, `385/OPEN.md`, `386/COMPARE.md`, `387/ENERGY.md`, `388/REPEAT.md`, `389/PASSAGE.md`), workflow-linked plans/readmes/reproduction/table notes, `INPUTS.sha256`, `source table`, `382/raw/first.py`, and `science/*` scripts — are itemized by exact SHA-256 and concise neutral reason in `manifest.json`. None of the bundled JSON files contains auxiliary comparison keys or arrays. All pure-PDE setups, derivations, supplements (`384` complex positive-frequency Gram determinant, `385` opposite-budget ceiling, `386` finite-harmonic radial-sensitivity lower bound, `387` leading energy-transfer vanishing, `388` periodic-$`m`$ continuation, `389` single-passage pulse balance), and the four pure-PDE open questions from `385/OPEN.md` are reproduced cleanly in Sections 2–11.

**Honest scope of independent recomputation vs. primary-archive audit (`verify_paper_xcix.py`):**

- **Recomputed independently from scratch in pure Python stdlib:**
  - *Package 382:* **100%** of the exact `Fraction`/`isqrt` rational gap certificate (`[766836761, 777460787]/256000000` and `[833545620, 840159994]/256000000` at $`\lvert\delta\rvert = 52/25`$), **100%** of `gaussian` (`5` values $`\delta = 0..4`$, both angular $`R_b(\delta)`$ and direct `erfc` quadratures plus exact $`M_f`$), **100%** of `roots` (bisection), **100%** of `compact` at $`n = 48`$ ($`\delta = 0, 4`$), **100%** of `rays` at both $`n = 192`$ and $`n = 256`$ (all `16` rows via pure-stdlib Dawson/Faddeeva quadrature), plus exact factor-`4` cross-audit of archived `raw/first.json` against `raw/data.json`.
  - *Package 383:* **100%** of `moments` ($`\lambda = 1, 2`$: `form`, `direct`, `second`, `bound`) on **both** $`n = 192`$ and $`n = 320`$ grids, plus **100%** of `rows` ($`q^2 = 2, 8, 32`$: `normal`, `node`, `B`, `C`, `spectral`, `timed`) on the coarse grid $`n = 192, \mathrm{step} = 1`$.
  - *Package 384:* **100%** of `slopes` analytical integral $`m'_0`$ ($`n = 2..5`$) on **both** radial grids ($`n_r = 192, 320`$), plus **100%** of the coarse grid ($`n_r = 192, n_a = 128, n_k = 128`$) finite-difference `slopes`, `kernel` (`norm`, `orth`, `m`, `M` for $`n = 2..5`$), and all `4` $`B`$ rows of `bands` (`real`, `complex`, `power`, `relay` via `49`-moment expansion and pure-stdlib Gauss–Hermite quadrature).
  - *Package 385:* **100%** of bump normalization `C` on **both** $`n = 16`$ and $`n = 32`$, plus **100%** of ODE ray shooting checks, exit states, full-turn return continuations, and unshifted escape controls across all `4` widths $`\ell`$ at $`n = 16`$ using a pure-stdlib Dormand–Prince (RK5(4)) integrator.
  - *Package 386:* **100%** of `checks` ($`h = 0.001, 0.0005`$: `C`, `K`, `angular`, `db`, `curvature`, `central`, `radial`) for all `3` degrees $`n = 2, 3, 5`$, plus **100%** of `areas` ($`\delta = 10^{-4}..10^{-8}`$, root-finding `cuts` and `64`-node Gauss–Legendre `mu[0]`) for all `3` degrees.
  - *Package 387:* **100%** of `determinant` (`3` polarization vectors $`\times 2`$ steps via exact `4×4` Lorentzian determinants) and **100%** of `grids` (`N = 1200` and `N = 2400`, all `3` values $`a = 0.9, 1.0, 1.1`$: `g2`, `variance`, `A`, `B`, `overlap`, `impulse`, `opposite`, `difference`, `double`).
  - *Package 388:* **100%** of `ref` ($`n = 1024, 2048`$: `S`, `D`, `critical`), plus **100%** of the `8` characteristic reflection-marching `cases` at $`n = 128`$ (`norm`, `chord`, `product`, `mixed`, `first`, `second`, `value`).
  - *Package 389:* **100%** of `trials` for $`d = 1`$ (`moments`, `F0`, and all `3` $`\sigma`$ rows `full`/`base`), plus independent pure-stdlib RK4 shooting BVP verification of the $`d = 2`$ Townes profile at $`R = 14`$ (`peak`, `moments`, `gradient`, Pohozaev) and direct $`d = 2`$ action slope evaluation at $`\sigma = 0.004, 0.002, 0.001`$.
- **Audited directly against archived `raw/data.json`:** the fine $`n = 80`$ `compact` quadrature of Package 382; the fine $`n = 320, \mathrm{step} = 0.5`$ `rows` of Package 383; the fine $`(320, 256, 256)`$ `slopes` FD, `kernel`, and `bands` of Package 384; the fine $`n = 32`$ DOP853 ray continuations of Package 385; the fine `128`-node `mu[1]` quadratures of Package 386; the fine $`n = 256, 512`$ characteristic meshes of Package 388; and the four SciPy `solve_bvp` collocation records (`R = 14, 18`, `tol = 1e-6, 1e-8`) of Package 389.

> [Line omitted in this extract.]

---

<a id="p382"></a>
## 2. Package 382: Same-Order $`O(\epsilon^4)`$ Stimulated Work Repayment on a Degree-2 Torus and Distinct Thresholds

### 2.1 Tier I — Exact Continuum Theorems (Package 382 `CUTS.md`, `REPAY.md`, `CORRECTION.md`, `REJECTED.md`)

On the unit square transverse torus $`\mathbb{T}^2`$ ($`\zeta = x + iy`$) along the open $`z`$-axis, let $`w_* = \wp(\zeta)/\wp(1/2)`$ and let $`m_b`$ be the inverse stereographic map of $`e^b w_*`$ with third component $`m_{b,3} = (1 - \lvert e^b w_*\rvert^2)/(1 + \lvert e^b w_*\rvert^2)`$ (static degree-2 conformal slices of background work $`8\pi`$ per unit $`z`$, as in Paper XC / Package 338). Varying $`b`$ along a single null coordinate yields an exact solution of $`\mathcal{L}_0`$. At $`t_i = -3LT`$, launch two separated exact counter-propagating scale pulses

```math
b = \epsilon[f(u) + f(v)], \qquad u = t - z, \quad v = t + z, \qquad f(r) = A(r/T)\cos(kr), \qquad 2k = \nu + \frac{\delta}{T},
```

with $`N = m_b`$, $`N_t = \partial_t m_b`$, where $`A \in C_c^\infty(\mathbb R)`$ has support $`[-L,L]`$, is real, even, strictly positive on $`(-L, L)`$, and decreasing on $`(0, L)`$, $`T > 0`$ is large but finite, and $`\nu > 0`$ and $`\nu^2`$ is an eigenvalue of the discrete nonnegative elliptic transverse Hessian $`H = -4\lambda^{-1}\partial_\zeta[\lambda(1 + j_0)^{-1}\partial_{\bar\zeta}]`$ ($`\lambda = 4/(1 + \lvert w_*\rvert^2)^2`$, $`j_0 = m_0\cdot(m_{0,x}\times m_{0,y})`$). The launch has zero initial normal excitation, zero total longitudinal momentum, and zero axial charge by square-rotation/target-flip symmetry. Writing $`N = \exp_{m_b}(\epsilon^2 Y + O_T(\epsilon^3))`$ on $`[t_i, t_f]`$ ($`t_f = 3LT`$, justified at fixed finite $`T`$ and small $`\epsilon`$ with $`D > 0`$ as in Paper XC), the leading transverse deformation solves

```math
(\partial_t^2 - \partial_z^2 + H) Y = S f'(u) f'(v), \qquad S = -2(2 - H)U, \qquad U = \nabla_b\partial_b m_b\rvert_0 = m_{0,3}\partial_b m_b\rvert_0,
```

with zero initial data and nonzero spectral projection $`V = P_{\nu^2} S \neq 0`$. Using the exact torus-integrated null-cut balance of Paper XCVIII §8 (using an orthonormal tangent frame, $`w = T^{00} - j`$, $`p = T^{0z}`$, $`\tau = T^{zz} + j`$, $`d_\pm = (w \pm p)/2`$, $`B = I_2 + N_x N_x^\top + N_y N_y^\top`$, $`X = B^{-1/2} N_z`$, $`Z = B^{-1/2} N_t`$, $`d = (1 + X^2)(1 - Z^2) + (X\cdot Z)^2`$, $`h = \sqrt{\det B} - 1 - j`$, $`\bar j = 8\pi`$), the exact loss ahead of any right-moving null cut $`u = cT`$ is $`L_c = \int_{t_i}^{t_f} \overline{(w - \tau)/2}(t, t - cT)\,dt \ge 0`$. Because $`f'(cT) = 0`$ at both the midpoint cut $`c = 0`$ and the trailing cut $`c = L`$, the $`\lvert X + Z\rvert^2\lvert X - Z\rvert^2`$ term in $`(w - \tau)/2 - h`$ starts at $`O_T(\epsilon^6)`$, leaving $`L_c = \epsilon^4 \ell_c + O_T(\epsilon^5)`$ with $`\ell_c = \frac{1}{2}\int_{t_i}^{t_f} \langle Y, H Y\rangle(t, t - cT)\,dt`$. Independently, the positive metric $`G = 2\sqrt{\det B}\,[(1 + X^2)/\sqrt{d} - 1](X^2 + Z^2)^{-1} B^{-1}`$ (extended by $`\sqrt{\det B}\,B^{-1}`$ at $`X=Z=0`$) and its $`L^2(G)`$-orthogonal projection $`P`$ onto parallel-transported $`\partial_b m_b`$ decompose the slice excess work positively as $`\bar w = \frac{1}{2}\sum_{i=t,z}\lVert P N_i\rVert_G^2 + W_\perp`$ with $`W_\perp = \epsilon^4 e_Y + O_T(\epsilon^5)`$, $`e_Y = \frac{1}{2}(\lVert Y_t\rVert^2 + \lVert Y_z\rVert^2 + \langle Y, H Y\rangle)`$, and $`\partial_t e_Y - \partial_z\langle Y_t, Y_z\rangle = \langle Y_t, S\rangle f'(u)f'(v)`$.

**Theorem 2.1 (Same-Order $`O(\epsilon^4)`$ Resonant-Detuned Repayment and Normalization Correction).**
Set slow coordinates $`s = t/T`$, $`y = z/T`$, $`a(s, y) = A(s - y)A(s + y)`$, $`J(s, y) = \int_{-\infty}^s a(r, y) e^{i\delta r}\,dr`$, $`b_* = \nu^2/8`$, and $`K = b_*^2\lVert V\rVert^2/8`$.

1. *(Controlled resonant envelope and corrected normalization.)* Using $`(\partial_t^2 + \nu^2)\mathrm{Im}\{T e^{i\nu t} J\} = 2\nu\mathrm{Re}(e^{i\nu t} J_s) + T^{-1}\mathrm{Im}(e^{i\nu t} J_{ss})`$ (correcting an omitted factor of $`2`$ in the preliminary derivation, thereby revising the single-branch cut normalization $`2/K`$ from `256` to `1024` at $`\nu = 1, \lVert V\rVert = 1`$), the resonant approximation $`Y_* = -\frac{b_* T}{2\nu} V\,\mathrm{Im}\{e^{i\nu t} J(s, y)\}`$ plus bounded non-resonant terms $`Y_b`$ leaves an $`O(\sqrt{T})`$ residual in $`L^1_t L^2_{z,\perp}`$. Energy and null-cut estimates transfer this bound to $`O(T^2)`$ error in both total shape work and null-cut losses:
   ```math
   \int_{\mathbb{R}} e_Y(t, z)\,dz = K T^3 M(s) + O(T^2), \qquad \ell_c = \tfrac{1}{2} K T^3 D_c + O(T^2),
   ```
   where $`M(s) = \int \lvert J(s, y)\rvert^2\,dy`$, $`D_c = \int \lvert J(y + c, y)\rvert^2\,dy`$ ($`c = 0, L`$), and $`D_L = M(3L) = M_f`$.
2. *(Exact rear-half and global shape-work balances.)* On the rear right-moving strip $`0 < u < LT`$ at $`t_f = 3LT`$ (where $`Y_* = 0`$ and opposite-going $`\bar d_-`$ contributes only $`O(T)`$ at $`O(\epsilon^4)`$), the net work change — both of total strip work and of its projected translation component — obeys
   ```math
   \Delta W_{\mathrm{rear}} = \tfrac{1}{2}\epsilon^4 K T^3(D_0 - M_f) + O(\epsilon^4 T^2) + O_T(\epsilon^5),
   ```
   while the front half changes by $`-\frac{1}{2}\epsilon^4 K T^3 D_0 + O(\epsilon^4 T^2) + O_T(\epsilon^5)`$, the $`\epsilon^4`$ coefficient of the post-midpoint integrated local exchange over the entire axis equals $`K T^3[M_f - M(0)] + O(T^2)`$, and the leading coefficients for the five regions (two front halves, two rear halves, and trailing wake $`M_f`$) sum identically to zero. Notice that $`D_0`$ and $`M(0)`$ integrate over **distinct** slices (null cut $`s = y`$ vs. constant time $`s = 0`$).

**Theorem 2.2 (Gaussian-Limit Monotonicity, Certified Two-Threshold Gap, and Compact-Support Residual Floor).**
1. *(Exact integral representation and distinct thresholds.)* For the auxiliary Gaussian envelope $`A(x) = e^{-x^2/2}`$, $`M_f = \pi\sqrt{\pi/2}\,e^{-\delta^2/2}`$, $`D_0/M_f = R_{1/2}(\delta)`$, and $`M(0)/M_f = R_{1/\sqrt{2}}(\delta)`$, where
   ```math
   R_b(\delta) = \frac{1}{\pi}\int_0^{\pi/2} \frac{\exp\bigl[\frac{1}{2}\delta^2(1 - 1/d)\bigr]}{\sqrt{d}}\,d\theta, \qquad d = 1 + 2 b^2\sec^2\theta.
   ```
   Both $`R_{1/2}`$ and $`R_{1/\sqrt{2}}`$ are strictly increasing in $`\lvert\delta\rvert`$ from $`R_{1/2}(0) = \pi^{-1}\arcsin\sqrt{2/3} < 1/2`$ and $`R_{1/\sqrt{2}}(0) = 1/4`$ to $`+\infty`$, with unique unit crossings $`\lvert\delta_D\rvert > \lvert\delta_M\rvert`$. At exact resonance ($`\delta = 0`$), both rear halves lose work while the leading shape-work envelope $`M(s)`$ grows monotonically; for any prescribed repayment fraction $`< 1`$, choosing large finite $`\lvert\delta\rvert`$, then large finite compact cutoff $`L`$ ($`A_L(x) = e^{-x^2/2}\exp[-x^2/(L^2 - x^2)]`$ on $`\lvert x\rvert < L`$), then large finite $`T`$, then small $`\epsilon > 0`$ makes the two exact repayment fractions approach their leading values $`1 - M_f/D_0`$ and $`1 - M_f/M(0)`$ and thus come arbitrarily close to $`1`$ on finite-horizon full-PDE solutions.
2. *(Exact rational gap certificate at $`\lvert\delta\rvert = 52/25 = 2.08`$.)* Substituting $`u = \sin\theta`$ gives the increasing integrand $`e^x/\sqrt{a}`$ ($`a = 1 + 2b^2 - u^2`$, $`x = (52/25)^2 b^2/a`$). Exact integer/rational `256`-subinterval Riemann bounds with `13`-term exponential Taylor bounds and geometric remainder $`x/(13 - x)`$ certify
   ```math
   \pi R_{1/2}(2.08) \in \frac{[766836761,\, 777460787]}{256000000} < 3.141 < \pi < 3.142 < \frac{[833545620,\, 840159994]}{256000000} \ni \pi R_{1/\sqrt{2}}(2.08),
   ```
   proving $`D_0 < M_f < M(0)`$ (transferred by continuity to nearby smooth compact $`A_L`$): post-midpoint shape-work decrease does **not** imply rear-half gain.
3. *(Strict residual shape-work floor and non-reimbursement in empty wake.)* For every nonzero smooth compact $`f`$, the on-shell amplitude is proportional to $`\widehat{f'}((\sqrt{\nu^2 + p^2} + p)/2)\,\widehat{f'}((\sqrt{\nu^2 + p^2} - p)/2)`$, whose isolated zeros preclude zero outgoing second-variation energy at finite $`T`$. Separately, the leading envelope coefficient satisfies $`M_f>0`$ for every nonzero compact envelope. Indeed, with $`\widehat A(k)=\int e^{-iku}A(u)\,du`$, the change of variables $`u=s-y,\ v=s+y`$ gives $`\widehat{J(\infty,\cdot)}(k)=\tfrac12\widehat A((-\delta-k)/2)\widehat A((-\delta+k)/2)`$. Neither entire factor vanishes identically, so their product has positive squared norm. Moreover, the repayment is stimulated transfer into occupied waves ($`\epsilon^2 T^2`$ ratio to total $`O(\epsilon^2 T)`$ input work vanishes in the ordered limit); in the cleared wake behind both pulses, third-order amplitude waves still cost $`O(\epsilon^6)`$ work as in Paper XCVIII §9. $`\square`$

### 2.2 Tier II — Verified Numerical Certificates (Package 382 `raw/data.json` & `raw/first.json`, Tables 1–2)

The exact `Fraction`/`isqrt` gap certificate, all `5` `gaussian` rows, both `roots`, the coarse $`n = 48`$ `compact` rows, all `16` `rays` rows (`n = 192, 256`), and the exact factor-`4` historical normalization ratio against `raw/first.json` are recomputed independently in pure Python stdlib; the fine $`n = 80`$ `compact` rows are audited directly against `packet_382/raw/data.json`.

**Table 1 (Package 382 — Compact-Bump $`L = 6`$ Repayment Coefficients and Gaussian-Limit Ratios $`R_{1/2}, R_{1/\sqrt{2}}`$ Across $`\delta`$).**
*Threshold bisections: null-cut crossing $`\lvert\delta_D\rvert = 2.11378850535948`$ and midpoint crossing $`\lvert\delta_M\rvert = 2.0518440514006215`$. Certified rational gap at $`\lvert\delta\rvert = 2.08`$: $`\pi R_{1/2} \in [766836761, 777460787]/256000000 < 3.141`$ vs. $`\pi R_{1/\sqrt{2}} \in [833545620, 840159994]/256000000 > 3.142`$. Audit maxima (`packet_382/raw/data.json`): `angle` $`\le 3.553 \times 10^{-14}`$, `final` `0` (exact), `resonance` $`\le 2.776 \times 10^{-17}`$, `root` $`\le 2.098 \times 10^{-12}`$, `power` $`\le 1.426 \times 10^{-13}`$, `compact grids` $`\le 1.015 \times 10^{-13}`$.*

| Mode / ($`n`$ or $`\delta`$) | $`D_0`$ or $`D_0/M_f`$ | $`M(0)`$ or $`M(0)/M_f`$ | $`M_f`$ | Post-Midpoint Change (`after`) | $`1 - M_f/D_0`$ | $`1 - M_f/M(0)`$ |
|---|---:|---:|---:|---:|---:|---:|
| Compact `n=48, delta=0` | `1.098476587` | `0.9029994262` | `3.611997705` | `2.708998278` | `-2.288188159` | `-3` |
| Compact `n=48, delta=4` | `0.07727871829` | `0.1135190999` | `0.001858351624` | `-0.1116607483` | `0.9759526081` | `0.9836296128` |
| Compact `n=80, delta=0` | `1.098476587` | `0.9029994262` | `3.611997705` | `2.708998278` | `-2.288188159` | `-3` |
| Compact `n=80, delta=4` | `0.07727871829` | `0.1135190999` | `0.001858351624` | `-0.1116607483` | `0.9759526081` | `0.9836296128` |
| Gaussian `delta=0` | `0.304086724` | `0.25` | `3.937402486` | `—` | `—` | `—` |
| Gaussian `delta=1` | `0.3907241034` | `0.3445415197` | `2.388155328` | `—` | `—` | `—` |
| Gaussian `delta=2` | `0.8746716428` | `0.9309762963` | `0.5328694807` | `—` | `—` | `—` |
| Gaussian `delta=3` | `4.160967268` | `5.50494476` | `0.04374059059` | `—` | `—` | `—` |
| Gaussian `delta=4` | `58.62245661` | `86.41297217` | `0.001320851385` | `—` | `—` | `—` |

**Table 2 (Package 382 — Independent Spectral Cut Normalization Check at $`n = 256`$, $`\nu = 1`$ Across $`T = 16..128`$ (`rays`)).**
*Spectral grid convergence (`n = 192` vs. `256`): `ray grids` $`\le 6.351 \times 10^{-14}`$. Finite-$`T`$ approach at $`T = 128`$: relative deviation `T128 D` $`\le 1.388 \times 10^{-1}`$ (`13.88%` at $`\delta = 4`$) and `T128 final` $`\le 1.598 \times 10^{-2}`$ (`1.60%`), confirming that Table 1 compact percentages refer strictly to leading limit coefficients. Archived pre-correction `raw/first.json` gave `0.984328` (exact factor `4` below `3.937312392` at $`\delta = 0, T = 128`$) prior to restoring the factor of `2` in $`Y_*`$.*

| $`\delta`$ | $`T`$ | Spectral Cut `0` | Limit $`D_0`$ | Spectral Full | Limit $`M_f`$ |
|---:|---:|---:|---:|---:|---:|
| `0` | `16` | `1.218919393` | `1.197311823` | `3.931737085` | `3.937402486` |
| `4` | `16` | `0.195088819` | `0.07743155302` | `0.001520373368` | `0.001320851385` |
| `0` | `32` | `1.202726791` | `1.197311823` | `3.935967113` | `3.937402486` |
| `4` | `32` | `0.1268828718` | `0.07743155302` | `0.001411294152` | `0.001320851385` |
| `0` | `64` | `1.198666393` | `1.197311823` | `3.937042418` | `3.937402486` |
| `4` | `64` | `0.0999697344` | `0.07743155302` | `0.001364018658` | `0.001320851385` |
| `0` | `128` | `1.197650517` | `1.197311823` | `3.937312392` | `3.937402486` |
| `4` | `128` | `0.08817549632` | `0.07743155302` | `0.001341952608` | `0.001320851385` |

---

<a id="p383"></a>
## 3. Package 383: Open-Plane Fourth-Order Work Repayment Without Discrete Spectrum

### 3.1 Tier I — Exact Continuum Theorems (Package 383 `OPENPLANE.md`, `HALVES.md`, `REJECTED.md`)

Remove all transverse periodicity and take the open degree-1 conformal column $`n_\lambda(x, y) = (2\lambda x, -2\lambda y, r^2 - \lambda^2)/(r^2 + \lambda^2)`$ ($`\lambda > 0`$, $`d = 4\lambda^2/(r^2 + \lambda^2)^2`$, infinite total energy $`4\pi`$ per unit $`z`$, as in Paper LXXXI §2 and Paper XCVIII §8). At $`t_i = -6R`$, launch two separated exact counter-propagating two-component centre translations $`c = \epsilon[F_R(u) + G_R(v)]`$ ($`\mathrm{supp}\,F_R, \mathrm{supp}\,G_R \subset [-2R, 2R]`$, $`N = n_\lambda(x_\perp - c)`$, $`\Pi = N_t`$, individual input works $`4\pi\epsilon^2\int\lvert F'_R\rvert^2`$ and $`4\pi\epsilon^2\int\lvert G'_R\rvert^2`$, zero total longitudinal and transverse momentum when $`G_R = \overline{F_R}`$ or $`G_R = F_R`$). Using the positive decomposition $`\bar w = W_m + W_s`$ via the $`L^2(G)`$-projection $`P`$ (with the positive metric $`G`$ of §2.1) onto $`\{N_x, N_y\}`$ (which annihilates single-wave $`W_s`$), the leading $`m = -1`$ shape deformation $`Y_R e^{-i\phi}`$ solves

```math
(\partial_t^2 - \partial_z^2 + H) Y_R = -2 S F'_R(u) G'_R(v), \qquad H = L_1^*(1 + d)^{-1} L_1, \qquad L_1 = \partial_r + \frac{1}{r} + \frac{2r}{r^2 + \lambda^2}, \qquad S = -\frac{8\lambda r(r^2 + \lambda^2)^2}{[(r^2 + \lambda^2)^2 + 4\lambda^2]^2},
```

with zero initial data, purely continuous spectrum of $`H \ge 0`$ (no eigenvalues), and shape energy $`\int W_s\,dz = \epsilon^4 \mathcal{E}(Y_R) + O_R(\epsilon^5)`$, $`\mathcal{E}(Y) = \pi\int(\lVert Y_t\rVert^2 + \lVert Y_z\rVert^2 + \lVert H^{1/2} Y\rVert^2)\,dz`$ on $`[-6R, 6R]`$ at fixed $`R`$ and small $`\epsilon`$.

**Theorem 3.1 (Open-Plane Evanescent Forced Deformation and Arbitrarily Complete Repayment).**
For any smooth nonnegative $`\rho \in C_c^\infty(1, 2)`$ with $`\int\rho = 1`$, define the auxiliary Schwartz profiles and smooth compact cutoffs ($`\chi \in C_c^\infty(-2, 2)`$ even, $`\chi \equiv 1`$ on $`[-1, 1]`$):

```math
F'(u) = \int \rho'(a) e^{iau}\,da, \qquad F(u) = \int \frac{\rho'(a)}{ia} e^{iau}\,da, \qquad G(v) = \overline{F(v)}, \qquad F_R = \chi(u/R)F, \qquad G_R = \overline{F_R}.
```

1. *(Off-shell forced response and strictly positive mid-encounter shape work at idle linear centre.)* Because opposite one-sided frequency supports enforce $`\Omega^2 - k_z^2 = -4ab < 0`$ everywhere on $`(1, 2)^2`$, the unique retarded limit solution is the rapidly decaying off-shell integral $`Y = -2\iint \rho'(a)\rho'(b) e^{iau - ibv}(H + 4ab)^{-1} S\,da\,db`$, with $`\mathcal{E}(Y)(t) = O_m(\lvert t\rvert^{-m})`$ as $`t \to +\infty`$ for every $`m`$. At $`t = z = 0`$, both linear velocities vanish ($`F'(0) = G'(0) = 0`$), yet double integration by parts gives the spectral multiplier
   ```math
   B_0(x) = -8\iint \rho(a)\rho(b)\frac{4ab - x}{(x + 4ab)^3}\,da\,db,
   ```
   which is strictly negative on $`0 \le x < 4`$ and real-analytic on $`x > 0`$; since the spectral measure $`d\sigma(q) = d\lVert P_{\sqrt{H} \le q} S\rVert^2 = \lvert I(q)\rvert^2 q\,dq`$ (Paper LXXXI) is atomless and nonzero, $`\pi\lVert H^{1/2} Y(0, 0)\rVert^2 = \pi\int q^2\lvert B_0(q^2)\rvert^2\,d\sigma(q) > 0`$ and $`E_* = \mathcal{E}(Y)(0) > 0`$.
2. *(Compact cutoff convergence and positive repayment.)* Uniformly on $`[-6R, 6R]`$, $`\mathcal{E}(Y_R - Y)^{1/2} = O_m(R^{-m})`$ for every $`m`$; hence for any target fraction $`< 1`$, choosing large finite $`R`$ and then sufficiently small $`\epsilon > 0`$ produces exact full-PDE solutions whose mid-encounter shape work approaches $`\epsilon^4 E_* > 0`$ and returns arbitrarily close to $`100\%`$ of its leading coefficient into $`W_m`$ by $`t_f = 6R`$.

**Theorem 3.2 (Null-Cut Rear-Half Gain, Spectrum-Free Radial Moment Floor, and Chirality-Switched Radiation).**
1. *(Projector-free null-cut transfer and Jensen lower bound.)* Because $`F'_R(0) = F'_R(2R) = 0`$, the exact null-cut losses $`L_c = \frac{1}{2}\int_{-6R}^{6R}\overline{w - \tau}(t, t - c)\,dt = \epsilon^4\ell_c(R) + O_R(\epsilon^5)`$ obey $`\ell_{2R}(R) = O_m(R^{-m})`$ and $`\ell_0(R) = P_* + O_m(R^{-m})`$, where
   ```math
   P_* = 4\pi^2 \int_1^2 \lvert\rho'(b)\rvert^2 \int q^2 \left[4b\int_1^2 \frac{\rho(a)}{(q^2 + 4ab)^2}\,da\right]^2 d\sigma(q)\,db \ge 64\pi^2 \mu_1 \int_1^2 \frac{b^2 \lvert\rho'(b)\rvert^2}{(\mu_2/\mu_1 + 8b)^4}\,db > 0,
   ```
   with finite positive radial moments $`\mu_j = \langle S, H^j S\rangle`$ ($`j = 1, 2`$). Bounding the opposite-going $`\bar d_-`$ contamination in $`u < 0`$ and $`0 < u < 2R`$ by $`\mathcal{E}(Y_R)(6R) = O_m(R^{-m})`$ yields for both total excess work and projected translation work:
   ```math
   \Delta W_{\mathrm{front}} = \epsilon^4[-P_* + O_m(R^{-m})] + O_R(\epsilon^5), \qquad \Delta W_{\mathrm{rear}} = \epsilon^4[+P_* + O_m(R^{-m})] + O_R(\epsilon^5).
   ```
2. *(Chirality-flipped radiation and compact-support non-transparency.)* With $`\widehat f(p)=\int e^{-ipu}f(u)\,du`$, the exact fourth-order coefficient of radiated shape work is $`E_{\mathrm{out}} = \frac{1}{2}\int_{\xi\eta > 0} \lvert\xi + \eta\rvert\,\lvert I(2\sqrt{\xi\eta})\rvert^2\,\lvert\widehat{F'}(\xi)\rvert^2\lvert\widehat{G'}(\eta)\rvert^2\,d\xi\,d\eta`$. While the limiting pair $`G = \overline{F}`$ lies strictly outside $`\xi\eta > 0`$, flipping the second wave's transverse loop orientation to $`G_R = F_R`$ keeps pointwise-in-$`z`$ input work and flux identical while placing an open rectangle inside $`\xi\eta > 0`$, forcing $`E_{\mathrm{out}} > 0`$ at every $`\lambda > 0`$. Likewise, for every **finite** $`R`$, strict compact support is incompatible with a one-sided Fourier spectrum, so $`E_{\mathrm{out}}(R) > 0`$ strictly for every nonzero compact pair (and real linear polarizations never vanish identically in the Schwartz limit). $`\square`$

### 3.2 Tier II — Verified Numerical Certificates (Package 383 `raw/data.json`, Tables 3–4)

All radial `moments` (`lam = 1, 2` on both $`n = 192`$ and $`n = 320`$) and the coarse $`n = 192, \mathrm{step} = 1`$ `rows` (`q^2 = 2, 8, 32`) are recomputed independently in pure Python stdlib; the fine $`n = 320, \mathrm{step} = 0.5`$ `rows` are audited directly against `packet_383/raw/data.json`.

**Table 3 (Package 383 — Mid-Encounter Response $`B_0(q^2)`$ and Null-Cut Integrand Verification Across $`n = 192, 320`$).**
*Normalization & quadrature audits (`packet_383/raw/data.json`): `normal` $`\le 1.111 \times 10^{-16}`$, `node` $`\le 6.522 \times 10^{-17}`$, direct vs. by-parts `parts` $`\le 2.915 \times 10^{-16}`$, finite-window time integral ($`v \in [-256, 256)`$) vs. spectral integral `cut` $`\le 1.745 \times 10^{-5}`$, `cut grids` $`\le 8.771 \times 10^{-15}`$, `node grids` $`\le 1.805 \times 10^{-16}`$ (sign change $`B_0(2) < 0 < B_0(32)`$ verified).*

| $`n`$ | $`q^2`$ | $`B_0`$ Direct | $`B_0`$ By Parts | Cut Integrand (Time Field) | Cut Integrand (Spectral) |
|---:|---:|---:|---:|---:|---:|
| `192` | `2` | `-0.042388085089` | `-0.042388085089` | `26.66117559` | `26.661640621` |
| `192` | `8` | `-0.0014461883195` | `-0.0014461883195` | `18.133707357` | `18.134017624` |
| `192` | `32` | `0.002682547211` | `0.002682547211` | `2.1354857508` | `2.1355223807` |
| `320` | `2` | `-0.042388085089` | `-0.042388085089` | `26.661175716` | `26.661640621` |
| `320` | `8` | `-0.0014461883195` | `-0.0014461883195` | `18.133707443` | `18.134017624` |
| `320` | `32` | `0.002682547211` | `0.002682547211` | `2.1354857609` | `2.1355223807` |

**Table 4 (Package 383 — Numerical Radial Moments $`\mu_1, \mu_2`$ and Spectrum-Free Jensen Lower Bound on $`P_*`$ at $`\lambda = 1, 2`$).**

These are quadratures, not outward-rounded bounds. The frequency density is proportional to $`\exp[-1/(1-16(a-3/2)^2)]`$ for $`|a-3/2|<1/4`$ and vanishes elsewhere, with unit integral.
*Radial moment audits (`packet_383/raw/data.json`): quadratic form vs. direct $`\langle S, H S\rangle`$ relative error `first` $`\le 8.882 \times 10^{-16}`$; radial grid convergence (`n = 192` vs. `320`) `radial grids` $`\le 8.882 \times 10^{-15}`$.*

| $`n`$ | $`\lambda`$ | $`\mu_1`$ (Form) | $`\mu_1`$ (Direct $`H S`$) | $`\mu_2`$ | Jensen Lower Bound on $`P_*`$ |
|---:|---:|---:|---:|---:|---:|
| `192` | `1` | `1.1373078844` | `1.1373078844` | `2.1234386035` | `5.9300777119` |
| `192` | `2` | `0.33631077819` | `0.33631077819` | `0.24605897828` | `2.492742` |
| `320` | `1` | `1.1373078844` | `1.1373078844` | `2.1234386035` | `5.9300777119` |
| `320` | `2` | `0.33631077819` | `0.33631077819` | `0.24605897828` | `2.492742` |

---

<a id="p384"></a>
## 4. Package 384: Broadband Translation Rank Creation and Second-Encounter Readout on an Asymmetric Open Column

### 4.1 Tier I — Exact Continuum Theorems (Package 384 `ONE.md`, `TWO.md`, `COMPARE.md`, `REJECTED.md`)

On open $`\mathbb{R}^3`$ ($`\alpha = 0`$), consider the static degree-$`n`$ ($`n \ge 3`$) asymmetric conformal column in stereographic coordinate $`W`$:

```math
W_s(\zeta) = \zeta^n + s\zeta \quad (\zeta = x + iy,\; s \in \mathbb{R}), \qquad \lambda_s = \frac{4}{(1 + \lvert W_s\rvert^2)^2}, \qquad d_s = \lambda_s\lvert W'_s\rvert^2, \qquad p_s = \frac{d_s}{1 + d_s},
```

with background energy $`4\pi n`$ per unit $`z`$ (infinite total energy, quiet vacuum at transverse infinity) and real transverse inner product $`\mathrm{Re}\int \lambda_s \bar f g\,dx\,dy`$. Temporal Fourier amplitudes use the complexification of this real space, independently of the complex coordinate on the target. The transverse excess-work Hessian $`H`$ has quadratic form $`4\int \lambda_s(1 + d_s)^{-1}\lvert\partial_{\bar\zeta} Y\rvert^2`$, so its $`L^2`$ kernel $`K = \ker H`$ consists of holomorphic polynomials of degree $`0 \le j \le 2n - 2`$ (orthogonal projector $`P`$). Two orthonormal directions in $`K`$ are the pure $`x`$-translation $`X = W'_s/\sqrt{4\pi n}`$ and the constant-shift shape mode $`Y = 1/\sqrt{I_s}`$ ($`I_s = \int\lambda_s\,dx\,dy`$, orthogonal to $`X`$, $`y`$-translation, planar rotation $`i\zeta W'_s`$, and target rotation $`i W_s`$; not generated by any rigid spatial or target motion). Launch two separated pure $`x`$-translations: a strong right-moving pulse $`W_s(\zeta + c(u))`$ ($`c(u) = \sqrt{B\ell}\,f(u/\ell)`$, $`f \in C_c^\infty(-1, 1)`$, $`\int f'^2 = 1`$, work $`4\pi n B`$) and a weak left-moving broadband probe $`W_s(\zeta + \eta_0 h(v)/\sqrt{4\pi n})`$ ($`h \in C_c^\infty`$ real, nonzero, work $`\eta_0^2\int h'^2`$).

**Theorem 4.1 (Short-Pulse Limit Transfer Operator, Exact Coupling Slope, and Symmetry Obstruction).**
1. *(Unitary short-pulse transfer.)* In the strictly ordered limit $`\eta_0 \to 0`$ at fixed $`(\ell, B)`$ followed by $`\ell \downarrow 0`$ at fixed $`B > 0`$, the exact inverse metric along the holomorphic shift has $`g^{uv} = -2, g^{vv} = -4(c')^2 p_s(\zeta + c), g^{uu} = g^{ui} = 0`$, and the conserved opposite-going linear flux preserves the transverse norm at every nonzero $`v`$-frequency $`k \neq 0`$. Integrating the $`O_{s,B,k}(\sqrt{\ell} + \ell/\lvert k\rvert)`$ residual against the smooth trial evolution proves strong $`L^2`$ convergence across $`u \in [-\ell, \ell]`$ to the local phase-delay operator
   ```math
   U_B(k) = \exp(-ikB p_s),
   ```
   while free static propagation across a gap $`\Delta u`$ acts as $`\exp(i H\Delta u/(4k))`$, leaving the kernel component $`P\xi`$ strictly invariant.
2. *(Exact coupling slope for $`n \ge 3`$ vs. parity obstruction for $`s = 0`$ or $`n = 2`$.)* Set $`P_X = \lvert X\rangle\langle X\rvert`$, $`Q = P - P_X`$, $`m_s = \langle Y, p_s X\rangle`$, and $`M_s = \lVert Q p_s X\rVert^2 \ge m_s^2`$. Differentiating at $`s = 0`$ and integrating by parts radially yields the exact formula
   ```math
   m'_0 = \frac{2\pi(2 - n)}{\sqrt{4\pi n I_0}}\int_0^\infty r\lambda_0 \frac{d}{(1 + d)^2}\,dr < 0 \qquad (n \ge 3),
   ```
   so every sufficiently small nonzero real asymmetry $`s`$ gives $`m_s \neq 0`$ and $`M_s > 0`$ for all $`n \ge 3`$. Conversely, for $`s = 0`$ ($`n\ge 2`$) or $`n = 2`$ (any $`s`$, since translating coordinates reduces $`\zeta^2 + s\zeta`$ to $`\zeta^2 - s^2/4`$ with odd $`X`$ and even $`p_s`$), angular selection or parity forces $`m_s = M_s = 0`$ in the short-pulse limit.

**Theorem 4.2 (Real and Complex Rank Creation and Asymptotic Second-Encounter Readout).**
For any $`n \ge 3`$ and small $`s \neq 0`$ with $`m_s \neq 0`$, let $`a(v) = \langle X, \partial_v\xi\rangle`$, $`b(v) = \langle Y, \partial_v\xi\rangle`$, frequency measure $`d\omega(k) = k^2\lvert\widehat{h}(k)\rvert^2\,dk/(2\pi\lVert h'\rVert^2)`$, positive-frequency measure $`d\omega_+ = 2\mathbf{1}_{k > 0}\,d\omega`$, and positive-frequency response vector $`t(k) = (\langle X, U_B(k) X\rangle, \langle Y, U_B(k) X\rangle)^\top`$.

1. *(Broadband rank-2 creation under both real and constant complex channel mixing.)* At small $`B > 0`$, $`a = h' - B\langle X, p_s X\rangle h'' + O(B^2)`$ and $`b = -B m_s h'' + O(B^2)`$, yielding strictly positive real and complex Gram determinants:
   ```math
   \det\mathrm{Gram}(a, b) = B^2 m_s^2 \lVert h'\rVert^2\lVert h''\rVert^2 + O(B^3) > 0, \qquad \det G_+ = \det\!\int t(k)t(k)^*\,d\omega_+(k) = B^2 m_s^2\,\mathrm{Var}_{\omega_+}(k) + O(B^3) > 0,
   ```
   with new orthogonal kernel flux share $`B^2 M_s\lVert h''\rVert^2/\lVert h'\rVert^2 + O(B^3)`$. Both strict inequalities persist at sufficiently small finite $`\ell > 0`$ and then small $`\eta_0 > 0`$ on exact full-PDE solutions. A single-frequency response to one scalar input has rank at most one in the linearized transfer problem. Broadband rank creation does not establish independent two-message encoding.
2. *(Second-encounter readout without axis choice.)* Inserting a second separated $`x`$-translation of strength $`B_2`$ after a static gap $`D`$ (removing both single-shift transmission factors $`A_j(k) = \langle X, U_{B_j}(k) X\rangle`$ from the joint amplitude $`A_{21}(k, D) = \langle X, U_{B_2}(k) e^{iHD/(4k)} U_{B_1}(k) X\rangle`$), the Riemann–Lebesgue lemma in $`1/k`$ removes all positive-spectrum contributions of $`H`$ without assuming absence of positive eigenvalues, leaving the exact asymptotic correlation shift:
   ```math
   C_\infty = \lim_{D\to\infty}\int (A_{21}(k, D) - A_2(k) A_1(k))\,d\omega(k) = \int \langle X, U_{B_2} Q U_{B_1} X\rangle\,d\omega = -B_1 B_2 M_s \frac{\lVert h''\rVert^2}{\lVert h'\rVert^2} + O(B_1 B_2(B_1 + B_2)) < 0.
   ```
   At small equal $`B_1 = B_2 = B`$, $`-C_\infty`$ equals the newly created orthogonal kernel flux share up to $`O(B^3)`$. $`\square`$

### 4.2 Tier II — Verified Numerical Certificates (Package 384 `raw/data.json`, Tables 5–6)

The analytical slope integral $`m'_0`$ on both radial grids ($`n_r = 192, 320`$) and the complete coarse-grid ($`n_r = 192, n_a = 128, n_k = 128`$) finite-difference `slopes`, `kernel`, and `49`-moment `bands` observables are recomputed independently in pure Python stdlib; the fine-grid ($`320 \times 256 \times 256`$) finite-difference `slopes`, `kernel`, and `bands` arrays are audited directly against `packet_384/raw/data.json`.

**Table 5 (Package 384 — Analytical Coupling Slope $`m'_0`$, Finite-Difference Verification, and Kernel Projections at $`s = 0.1`$ on the `320 × 256` Grid).**
*Slope & kernel audits across `(192, 128)` and `(320, 256)` (`packet_384/raw/data.json`): `analytic grid` $`\le 5.690 \times 10^{-16}`$, `difference` $`\le 3.231 \times 10^{-7}`$, `norm` $`\le 7.639 \times 10^{-14}`$, `orth` $`\le 2.875 \times 10^{-16}`$, `kernel grid` $`\le 4.840 \times 10^{-16}`$, and $`n = 2`$ parity null `parity` $`\le 5.938 \times 10^{-28}`$ (analytically $`m(0.1) = M(0.1) = 0`$ by parity; on the finite grid, `parity` bounds $`M(0.1) \le 5.938 \times 10^{-28}`$ while $`m(0.1) = 1.439950882 \times 10^{-17}`$).*

| $`n`$ | Analytic $`m'_0`$ | FD $`\pm 0.001`$ | FD $`\pm 0.0005`$ | $`m(0.1)`$ | $`M(0.1)`$ |
|---:|---:|---:|---:|---:|---:|
| `2` | `0` | `-2.27428986e-14` | `-2.847176229e-14` | `1.439950882e-17` | `5.937327413e-28` |
| `3` | `-0.0712310985` | `-0.0712309802` | `-0.07123106893` | `-0.007007752122` | `5.64584952e-05` |
| `4` | `-0.1052861161` | `-0.1052858822` | `-0.1052860576` | `-0.01030157635` | `0.0001125196914` |
| `5` | `-0.1247085896` | `-0.1247082666` | `-0.1247085088` | `-0.01215822861` | `0.0001518901991` |

**Table 6 (Package 384 — Broadband Gaussian-Spectrum Rank Determinants, New Kernel Flux Share, and Second-Encounter Readout at $`n = 3, s = 0.1`$, `320 × 256 × 256` Grid).**
*Unit-measure Gaussian test $`d\omega_+(k) = 4\pi^{-1/2} k^2 e^{-k^2}\,dk`$ ($`k > 0`$; leading $`B^2`$ coefficients $`\frac{3}{2} m_s^2`$, $`(\frac{3}{2} - \frac{4}{\pi}) m_s^2`$, $`\frac{3}{2} M_s`$, and $`-\frac{3}{2} M_s`$). Grid convergence (`(192, 128, 128)` vs. `(320, 256, 256)`): `complex grid` $`\le 1.861 \times 10^{-4}`$, `real grid` $`\le 4.330 \times 10^{-14}`$, `power grid` $`\le 2.443 \times 10^{-14}`$, `relay grid` $`\le 5.128 \times 10^{-13}`$. Relative deviations from leading $`B^2`$ asymptotics at $`B = 0.025`$: `complex asymptotic` $`\le 1.211 \times 10^{-4}`$, `real asymptotic` $`\le 1.190 \times 10^{-4}`$, `power asymptotic` $`\le 7.320 \times 10^{-5}`$, `relay asymptotic` $`\le 1.588 \times 10^{-3}`$.*

| $`B`$ | Real Gram Det | Complex Gram Det | New Kernel Flux Share (`power`) | Correlation Shift $`C_\infty`$ (`relay`) |
|---:|---:|---:|---:|---:|
| `0.2` | `2.924198768e-06` | `4.419028141e-07` | `3.371692469e-06` | `-3.052528824e-06` |
| `0.1` | `7.35228818e-07` | `1.111424612e-07` | `8.458863516e-07` | `-8.255073174e-07` |
| `0.05` | `1.840696278e-07` | `2.782745766e-08` | `2.116573756e-07` | `-2.103768491e-07` |
| `0.025` | `4.603382766e-08` | `6.959482225e-09` | `5.29259648e-08` | `-5.284582469e-08` |

---

<a id="p385"></a>
## 5. Package 385: Single-Overtake Optical Capture Into Counter-Circulating Return and Opposite-Budget Ceiling

### 5.1 Tier I — Exact Continuum Theorems (Package 385 `KICK.md`, `RETURN.md`, `BOUND.md`, `REJECTED.md`)

On the open degree-1 conformal column $`W = (x + iy)/s`$ ($`0 < s^2 < 4/27`$, $`m(r) = 1 + 4s^2/(r^2 + s^2)^2`$, $`p = 1 - 1/m`$, $`b(r) = r\sqrt{m}`$, inner circular optical orbit $`r_*`$ with $`b'(r_*) = 0`$, Paper XCVIII §6), launch one exact right-moving $`x`$-shift $`c(u) = \sqrt{B\ell}\,f(u/\ell)`$ ($`f \in C_c^\infty(-1, 1)`$, $`\int f'^2 = 1`$, $`B > 0`$, work $`4\pi B`$, physical column centre at $`-c(u)`$). For future null covectors $`\xi_v = -k < 0`$, $`\xi_\perp = k q`$, the scalar principal symbol $`g^{\mu\nu}\xi_\mu\xi_\nu = 0`$ gives the exact ray Hamiltonian in $`u`$:

```math
\dot X = \frac{q}{2m} - c' p\,e_x, \qquad \dot q = \frac{\lvert q\rvert^2}{4m^2}\nabla m + (c' q_x + c'^2)\nabla p, \qquad \dot v = \frac{\lvert q\rvert^2}{4m} + c'^2 p,
```

where $`m, p`$ are evaluated at $`(x + c, y)`$, while on static segments $`A = \lvert q\rvert^2/(4m)`$ and $`dz/dt = (A - 1)/(A + 1)`$.

**Theorem 5.1 (Single-Overtake Circular Optical Capture, Escaping Control, and Weak-Input Work Return).**
1. *(Finite-width inward kick and implicit-function circular capture.)* Across $`u \in [-2\ell, \ell]`$ on compact initial sets, smooth ODE dependence in $`\sqrt{\ell}`$ gives $`X_e = X_i + O(\sqrt{\ell})`$, $`q_e = q_i + B\nabla p(X_i) + O(\sqrt{\ell})`$, $`v_e = v_i + B p(X_i) + O(\sqrt{\ell})`$. Because $`p' < 0`$, the nonuniform delay delivers an inward radial kick. Exact circular capture ($`r_e = r_*, q_{r,e} = 0, q_{\phi,e} = \pm 2\sqrt{m_*}`$, $`dz/dt = 0`$) is achieved in the $`\ell \downarrow 0`$ limit from the outward-drifting initial launch
   ```math
   r_i = r_*, \qquad q_i = (-B p'_*, \pm 2\sqrt{m_*}), \qquad A_i = 1 + \chi, \qquad \chi = \frac{B^2(p'_*)^2}{4 m_*} > 0,
   ```
   and continues by the implicit function theorem to exact matched launches at every sufficiently small $`\ell > 0`$ (with $`y`$-reflection pairing both signs, meeting on the opposite side at elapsed time from exit $`(\pi - \phi_e)b_*`$ and crossing the central meridian again at elapsed time $`(2\pi - \phi_e)b_*`$).
2. *(Global unshifted escape control.)* At $`s = 3/8`$ ($`r_* = \sqrt{15}/8`$, $`m_* = 5`$, $`b_* = 5\sqrt{3}/8`$, $`p'_* = -2/(r_* m_*)`$) and $`B = 25\sqrt{3}/8`$, one has $`\chi = 1`$, $`dz/dt \to 1/3`$, and $`z_e, t_e \to B p_*/2 = 5\sqrt{3}/4`$. Switching off the shift leaves $`q_r^2 = 4m(r)[2 - b_*^2/b(r)^2]`$; since $`b(r)^2 > b_*^2/2 = 75/128`$ for all $`r \ge r_*`$ (for $`r^2 < 75/128`$, $`4s^2 r^2/(r^2 + s^2)^2 \ge 600/961 > 75/128`$), both unshifted branches escape monotonically to $`r \to \infty`$.
3. *(High-frequency Gaussian-beam transfer and exact $`2/(2 + \chi)`$ return fraction.)* Launching one localized $`y`$-symmetric high-frequency tangent spot ($`0 < h \ll 1`$, containing both $`\pm q_{y,i}`$ via $`\cos(k q_{y,i} Y_y/h)`$, normalized to unit initial quadratic work) in the static region at $`t_i = -2\ell`$, complex Gaussian-beam phase propagation ($`\mathrm{Im}\,Z = [(\mathcal{A} + i\mathcal{B})^{-1}]^*(\mathcal{A} + i\mathcal{B})^{-1} > 0`$, where $`(\mathcal{A}, \mathcal{B})`$ denote the symplectic ray-variation Jacobi blocks) yields an $`O_T(\sqrt{h})`$ linear $`H^1`$ error bound through any fixed finite number of orbits (and $`O_{\ell,h,T}(\epsilon^2)`$ full-PDE error at small $`\epsilon`$). Use a fixed smooth sector weight $`0\le\psi\le1`$ around $`(r_*,0,z_e)`$, equal to one near the orbit for $`|\phi|<d`$, zero beyond $`2d`$, with $`0<d<\pi/8`$ and axial half-width below $`d b_*/4`$. Here $`\Delta`$ subtracts the empty half-turn reading from the reading at $`t_1=t_e+(2\pi-\phi_e-d/2)b_*`$. Take $`\epsilon\to0`$ first, then $`h\to0`$ at fixed $`\ell`$, then $`\ell\downarrow0`$. Because the conserved nonnegative opposite-going budget $`\mathcal{D}_- = \frac{1}{2}\int(w - p_z)\,d^3x`$ vanishes identically (with zero first variation) on the right-moving shift, the weak-input work carried into the cleared exit sector $`B_{\mathrm{win}}`$ around $`(r_*, 0, z_e)`$ satisfies
   ```math
   \Delta\int \psi w\,d^3x = \epsilon^2\left[\frac{2}{2 + \chi} + O(\sqrt{\ell}) + o_h(1)\right] + O_{\ell,h,T}(\epsilon^3),
   ```
   approaching $`2/3`$ of the weak input at $`\chi = 1`$ (while the overtaking shift absorbs the missing third rather than donating energy, and the ratio to total budget $`4\pi B + \epsilon^2`$ vanishes as $`\epsilon \to 0`$).

**Theorem 5.2 (Exact Global Opposite-Budget Ceiling on Late Window Retention).**
For any smooth solution of $`\mathcal{L}_0`$ on the degree-1 column whose initial excess work $`w \ge \lvert p_z\rvert`$ is supported in $`t_i - z \le a`$ with finite $`\mathcal{D}_- = \frac{1}{2}\int(w - p_z)\,d^3x`$ and vanishing transverse boundary flux, $`J(t) = \int (t - z - a)_+ w\,d^3x`$ satisfies $`0 \le J'(t) = \int_{t - z > a}(w - p_z)\,d^3x \le 2\mathcal{D}_-`$, $`J(t_i) = 0`$. Consequently, for every finite spatial window contained in $`z \le Z`$ and every $`t > Z + a`$,

```math
W_{\mathrm{window}}(t) \le 2\mathcal{D}_-\,\frac{t - t_i}{t - Z - a}.
```

In particular, pure co-propagating holomorphic waves ($`\mathcal{D}_- = 0`$, for the entire state under the support hypothesis) must leave **zero** late work in $`z \le Z`$. On the captured family of Theorem 5.1, $`2\mathcal{D}_-/\epsilon^2 \to 1 - v_{z,i} = 2/(2 + \chi)`$, asymptotically saturating the universal constant $`1`$ in front of $`2\mathcal{D}_-`$ over arbitrarily many finite turns (re-choosing $`h, \epsilon`$ per horizon; not an infinite-time bound for fixed data). $`\square`$

### 5.2 Tier II — Verified Numerical Certificates (Package 385 `raw/data.json`, Tables 7–8)

Normalization `C` on both $`n = 16, 32`$ and all `4` width trajectories (`exit`, `entry_error`, `kick_error`, `work`, `vz`, `te`, `ze`, `phi`, `meet`, `back`, `position`, `control`) at $`n = 16`$ are recomputed independently in pure Python stdlib via Dormand–Prince RK5(4); the fine $`n = 32`$ DOP853 continuations are audited directly against `packet_385/raw/data.json`.

**Table 7 (Package 385 — Matched Circular-Capture Launches Across Four Shift Widths $`\ell`$ and Two Step Ceilings $`n = 16, 32`$, $`s = 3/8, \chi = 1`$).**
*Trajectory & normalization audits (`packet_385/raw/data.json`): `normal` $`\le 3.953 \times 10^{-14}`$, `work` $`\le 1.111 \times 10^{-16}`$, `shoot` $`\le 2.769 \times 10^{-14}`$, `grids` ($`n = 16`$ vs. `32`) $`\le 3.068 \times 10^{-12}`$, and weak-work approach to $`2/3`$ at $`\ell = 3.90625 \times 10^{-5}`$ `limit` $`\le 2.113 \times 10^{-3}`$.*

| $`n`$ | $`\ell`$ | $`r_i`$ | $`q_{x,i}`$ | $`q_{y,i}`$ | Exit Angle $`\phi_e`$ | Kick Error | Return Share (`work`) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `16` | `0.0025` | `0.4818452305` | `4.66127244` | `4.493378408` | `0.007088278214` | `0.247209966` | `0.650145982` |
| `16` | `0.000625` | `0.4835583058` | `4.561909494` | `4.477370511` | `0.001751665079` | `0.1041313543` | `0.6582993229` |
| `16` | `0.00015625` | `0.4839824392` | `4.515888851` | `4.473435618` | `0.0004354411727` | `0.04732264345` | `0.6624552856` |
| `16` | `3.90625e-05` | `0.4840878875` | `4.493736832` | `4.472459778` | `0.0001085553189` | `0.02249086894` | `0.6645539361` |
| `32` | `0.0025` | `0.4818452305` | `4.66127244` | `4.493378408` | `0.007088278214` | `0.247209966` | `0.650145982` |
| `32` | `0.000625` | `0.4835583058` | `4.561909494` | `4.477370511` | `0.001751665079` | `0.1041313543` | `0.6582993229` |
| `32` | `0.00015625` | `0.4839824392` | `4.515888851` | `4.473435618` | `0.0004354411727` | `0.04732264345` | `0.6624552856` |
| `32` | `3.90625e-05` | `0.4840878875` | `4.493736832` | `4.472459778` | `0.0001085553189` | `0.02249086894` | `0.6645539361` |

**Table 8 (Package 385 — Matched-Clock Circular Return vs. Unshifted Escape Control at $`n = 32`$ Across $`\ell`$).**
*Clock, return, and control audits (`packet_385/raw/data.json`): `clock` $`\le 1.777 \times 10^{-15}`$, 3D return position error `return` $`\le 5.210 \times 10^{-15}`$, and unshifted control clock/height consistency `control` $`\le 9.060 \times 10^{-14}`$ (exact target radius $`r_* = \sqrt{15}/8 \approx 0.4841229183`$ vs. unshifted control radius $`> 7.937`$). *

| $`\ell`$ | Exit $`t_e`$ | Opposite Contact $`t_{\mathrm{meet}}`$ | Full Return $`t_{\mathrm{back}}`$ | Returned $`r`$ | Returned $`z`$ | Unshifted $`r`$ | Unshifted $`z`$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.0025` | `2.157737865` | `5.550938386` | `8.951812194` | `0.4841229183` | `2.155237865` | `7.937141335` | `3.133576734` |
| `0.000625` | `2.160024277` | `5.559001851` | `8.959875659` | `0.4841229183` | `2.159399277` | `7.95821286` | `3.062022706` |
| `0.00015625` | `2.162211236` | `5.562613665` | `8.963487473` | `0.4841229183` | `2.162054986` | `7.967564981` | `3.025683302` |
| `3.90625e-05` | `2.16355562` | `5.564311914` | `8.965185722` | `0.4841229183` | `2.163516558` | `7.971940597` | `3.007362469` |

---

<a id="p386"></a>
## 6. Package 386: Counter-Circulating Capture of a Single Unsteered Longitudinal Front, Saddle $`\log(t)/t`$ Tail, and Uniform Aperture Bounds

### 6.1 Tier I — Exact Continuum Theorems (Package 386 `FRONT.md`, `SADDLE.md`, `LIMIT.md`, `COMPARE.md`, `REJECTED.md`)

On an open static degree-$`n`$ ($`n \ge 2`$) conformal column $`W_0(\zeta) = (\zeta/s)^n`$ ($`s>0`$, $`x_r = (r/s)^{2n}`$, $`d = 4n^2 x_r/[r^2(1 + x_r)^2]`$, $`m = 1 + d`$, $`b = r\sqrt{m}`$, $`D_0 = m(1 + x_r)^2`$, work $`4\pi n`$ per unit $`z`$), launch **one** unsteered weak left-moving centre translation $`W_0(\zeta + \epsilon h_\kappa(v)/\sqrt{4\pi n})`$ ($`h_\kappa`$ normalized $`\kappa^{-1} g_0(v)\cos(\kappa v)`$, $`\int\lvert h'_\kappa\rvert^2 = 1`$, uniform longitudinal phase across the entire transverse plane, zero initial transverse wave covector $`q_i \equiv 0`$, zero transverse excess-work flux — noting that demanding pointwise zero raw $`T^{0x} = T^{0y} = 0`$ on a rank-2 slice would force $`\Pi \equiv 0`$ identically) against one short right-moving shape wave $`W_0(\zeta) + c(u) F(\zeta)`$ ($`c(u) = \sqrt{B\ell}\,f(u/\ell)`$, $`\deg F \le n`$, finite work approaching $`B\int 4\lvert F\rvert^2/(1 + x_r)^2\,d^2\zeta`$). Take real $`0\ne g_0\in C_c^\infty(\mathbb R)`$, real $`f\in C_c^\infty(-1,1)`$ with $`\int (f^\prime)^2=1`$, and preserve degree $`n`$ throughout the pulse. In the strictly ordered limit $`\epsilon \to 0`$, then $`\kappa \to \infty`$, then $`\ell \downarrow 0`$ (with late $`t`$ taken afterward), the weak front acquires the exact transverse delay and covector kick

```math
X_e = X + O(\sqrt{\ell}), \qquad q_e = \nabla\tau(X) + O(\sqrt{\ell}), \qquad v_e = v_0 + \tau(X) + O(\sqrt{\ell}), \qquad \tau(X) = \frac{4B\lvert F(X)\rvert^2}{D_0(r)},
```

with post-encounter invariants $`A = \lvert\nabla\tau\rvert^2/(4m)`$, $`L_z = \partial_\phi\tau`$ ($`\int L_z\,d\mu = 0`$ in action measure $`d\mu = d\,d^2X/(4\pi n)`$), $`z(t) = [(A - 1)t + v_0 + \tau]/(1 + A)`$, $`d\phi/dt = L_z/[(1 + A)b(r)^2]`$, and transported work measure $`(1 + A)\,d\mu\,d\gamma`$ ($`d\gamma = g_0(v_0)^2 dv_0/\lVert g_0\rVert^2`$, propagated through caustics by partial Fourier-transform Maslov parametrix; on stopped rays $`A = 1`$, work doubles from the shape wave).

**Theorem 6.1 (Two Counter-Circulating Saddles From One Unsteered Front and $`\log(t)/t`$ Retention Law).**
Choose the two-monomial non-radial profile $`F(\zeta) = (\zeta/r_*)^{n - 1}(1 + \zeta/r_*)`$, set $`l = \log(r/r_*)`$ and $`H(l) = e^{(2n - 1)l} D_0(r_*)/D_0(r)`$, and enforce $`H'(0) = b'(r_*) = 0`$ with $`B = b_* D_0(r_*)/4`$.

1. *(Exact ring parameters, positive transverse capture, and finite-width continuation.)* The conditions solve explicitly to
   ```math
   x_* = \frac{2n + 1}{2n - 1}, \qquad r_*^2 = \frac{n^2 - 1/4}{2}, \qquad s = r_* x_*^{-1/(2n)}, \qquad m_* = 3, \qquad b_* = \sqrt{3}\,r_*,
   ```
   giving $`\tau = 2 b_* H(l)(\cosh l + \cos\phi)`$, $`\tau_l(0, \phi) \equiv 0`$, $`L_z(0, \phi) = -2 b_*\sin\phi`$, and $`A(0, \phi) = \sin^2\phi`$. At $`\phi = \pm\pi/2`$, two counter-circulating zero-drift circular orbits emerge with equal delay $`2b_*`$, meeting after elapsed times $`\pi b_*/2`$ and $`3\pi b_*/2`$ measured from exit $`t_e=z_e=b_*+v_0/2`$ for incoming label $`v_0`$ (continued to small finite $`\ell > 0`$ by the implicit function theorem in $`(r_i, a, B)`$ with $`1 + a\zeta/r_*`$). Moreover, $`C = (\log D_0)_{ll}(0) = 2 + (2n^2 - 1/2)/3`$ yields $`b_{ll}(0)/b_* = 3 - C < 0`$ (strict local maximum of $`b`$ with a unique outer minimum $`r_m > r_*`$), so the exact transversely trapped ray fraction $`\int \mathbf{1}_{r < r_m}\mathbf{1}_{I > b(r_m)}\,d\mu`$ ($`I = \lvert L_z\rvert/(2\sqrt{A})`$) lies strictly in $`(0, 1)`$.
2. *(Non-degenerate hyperbolic saddles and $`\log(t)/t`$ late slab law.)* Setting $`\psi = \phi \mp \pi/2`$, one obtains
   ```math
   A - 1 = K l^2 - \psi^2 + O((\lvert l\rvert + \lvert\psi\rvert)^3), \qquad K = (C - 1)^2 - 3 > 0.
   ```
   By Morse's lemma, for any fixed $`Z > 0`$ and two fixed small start patches around $`(0, \pm\pi/2)`$ (with action-measure density $`w_* = (n^2 - 1/4)/(4\pi n)`$ in $`dl\,d\phi`$), the late retention fractions inside $`\lvert z - z_c\rvert < Z`$ obey
   ```math
   \mathcal{F}_{\mathrm{pair}}(t) \sim \frac{8 Z w_*}{\sqrt{K}}\,\frac{\log t}{t}, \qquad \mathcal{W}_{\mathrm{pair}}(t) \sim \frac{16 Z w_*}{\sqrt{K}}\,\frac{\log t}{t},
   ```
   strictly enhancing generic $`O(t^{-1})`$ decay by a logarithmic factor.

**Theorem 6.2 (Uniform Full-Aperture Decay Ceiling and Finite-Harmonic Radial-Sensitivity Lower Bound).**
1. *(Uniform polynomial-family aperture bound and zero permanent slab fraction.)* For **any** nonnegative polynomial delay profile $`\tau = G/D_0`$ ($`G = 4\sum_j B_j \lvert F_j\rvert^2`$, $`B_j \ge 0`$, $`\deg F_j \le 2n - 2`$), writing $`A - 1`$ in $`y = r/(r + s)`$ as a rational function $`P/Q`$ of degree $`\le d_* = 20n`$ with $`P(1) = -1, Q(1) = 1`$ and applying Lagrange interpolation at $`y = 1`$ proves the coefficient-independent uniform bound
   ```math
   \mu\{\lvert A - 1\rvert \le \delta\} \le C(n, s)\,\delta^{1/(20n)}.
   ```
   Consequently, for smooth full-aperture illumination, **no** positive permanent fraction remains in any fixed finite slab $`\lvert z - z_c\rvert < Z`$ (or any subluminal co-moving slab $`\lvert v_c\rvert < 1`$) as $`t \to \infty`$; for the polynomial wave at fixed finite $`\ell > 0`$ preserving smoothness and degree, real-analyticity of $`A_e(X)`$ with $`A_e \to 0`$ at infinity preserves qualitative zero permanent retention by dominated convergence.
2. *(Finite-harmonic ring-compensation obstruction.)* For a smooth periodic delay with finite angular Fourier support near the ring, suppose at least one circular point exists ($`U=0,\,|V|=1`$). If the delay profile $`\tau`$ on the critical circle $`r_*`$ ($`b_l = 0`$) achieves exact uniform $`A \equiv 1`$ on any nonempty open arc of the ring, then $`U = \tau_l/(2b)`$ and $`V = \tau_\phi/(2b)`$ satisfy $`\lvert U + iV\rvert \equiv 1`$, forcing $`U + iV = e^{ij\phi + i\theta}`$ ($`j \in \mathbb{Z}\setminus\{0\}`$, since a constant $`V`$ has mean zero by periodicity and hence vanishes, leaving only $`U=\pm1`$ and no circular point). At all $`2\lvert j\rvert`$ circular-orbit angles ($`U = 0, V = \pm 1`$), mixed-partial equality gives $`V_l = U_\phi = -j V`$ and $`A_l = -2j`$, hence
   ```math
   \lvert (v_z)_l\rvert = \lvert j\rvert \ge 1.
   ```
   Thus uniform angular drift cancellation cannot eliminate first-order radial drift sensitivity, whereas Theorem 6.1 eliminates both $`A_l`$ and $`A_\phi`$ at the two saddle points while allowing drift at other angles. $`\square`$

### 6.2 Tier II — Verified Numerical Certificates (Package 386 `raw/data.json`, Tables 9–10)

All `checks` (`h = 0.001, 0.0005`) and all `64`-node `areas` (`cuts` + `mu[0]`) across $`n = 2, 3, 5`$ are recomputed independently in pure Python stdlib; the fine `128`-node `mu[1]` quadratures are audited directly against `packet_386/raw/data.json`.

**Table 9 (Package 386 — Critical-Ring Hessian & Saddle Finite-Difference Audits for $`n = 2, 3, 5`$, $`h = 0.001, 0.0005`$).**
*Exact values: $`n = 2`$: $`C = 4.5, K = 9.25`$; $`n = 3`$: $`C = 47/6, K = 1573/36`$; $`n = 5`$: $`C = 18.5, K = 303.25`$. Audit maxima (`packet_386/raw/data.json`): `ring` $`\le 7.106 \times 10^{-15}`$, `C` $`\le 4.024 \times 10^{-6}`$, `K` $`\le 2.041 \times 10^{-5}`$, `angle` $`\le 3.334 \times 10^{-7}`$, `b maximum` $`\le 1.273 \times 10^{-5}`$, `b slope` $`\le 1.117 \times 10^{-5}`$, `radial` $`\le 5.634 \times 10^{-5}`$, `orbit` $`\le 1.667 \times 10^{-7}`$, `delay` $`\le 2.221 \times 10^{-16}`$.*

| $`n`$ | $`h`$ | FD $`C`$ | FD $`K`$ | Angular Coeff ($`\psi^2`$) | $`\max_\phi \lvert\tau_l(0, \phi)\rvert`$ |
|---:|---:|---:|---:|---:|---:|
| `2` | `0.001` | `4.5000021043` | `9.250059166` | `-0.99999966667` | `2.2926449184e-05` |
| `2` | `0.0005` | `4.500000518` | `9.2500147972` | `-0.99999991667` | `5.7316267288e-06` |
| `3` | `0.001` | `7.8333437719` | `43.694860546` | `-0.99999966667` | `7.5274292577e-05` |
| `3` | `0.0005` | `7.8333359426` | `43.694548474` | `-0.99999991667` | `1.8818644421e-05` |
| `5` | `0.001` | `18.500074438` | `303.25618747` | `-0.99999966667` | `0.00034323683806` |
| `5` | `0.0005` | `18.500018605` | `303.25154691` | `-0.99999991667` | `8.5809890749e-05` |

**Table 10 (Package 386 — Two-Saddle Strip Measure $`\mu\{\lvert A - 1\rvert \le \delta\}`$ on $`\lvert l\rvert \le 0.02, \lvert\psi\rvert \le 0.12`$ and Logarithmic Slope Verification).**
*Quadrature convergence (`64` vs. `128` nodes): `quadrature` $`\le 2.561 \times 10^{-9}`$. Last-decade logarithmic slope $`[\mu(10^{-8})/10^{-8} - \mu(10^{-7})/10^{-7}]/\log 10`$ vs. exact saddle constant $`4 w_*/\sqrt{K}`$: $`n = 2`$ (`0.19623683647` vs. `0.19623683602`), $`n = 3`$ (`0.14045067232` vs. `0.14045066981`), $`n = 5`$ (`0.090480486939` vs. `0.090480485335`), relative error `log slope` $`\le 1.791 \times 10^{-8}`$.*

| $`n`$ | $`\delta`$ | $`\mu`$ (`64` nodes) | $`\mu`$ (`128` nodes) | $`\mu/\delta`$ (`128` nodes) |
|---:|---:|---:|---:|---:|
| `2` | `0.0001` | `0.00011773803789` | `0.00011773803789` | `1.1773803789` |
| `2` | `1e-05` | `1.629241456e-05` | `1.629241456e-05` | `1.629241456` |
| `2` | `1e-06` | `2.0810935599e-06` | `2.0810935599e-06` | `2.0810935599` |
| `2` | `1e-07` | `2.5329455743e-07` | `2.532945574e-07` | `2.532945574` |
| `2` | `1e-08` | `2.9847975896e-08` | `2.9847975884e-08` | `2.9847975884` |
| `3` | `0.0001` | `0.00010284496568` | `0.00010284496568` | `1.0284496568` |
| `3` | `1e-05` | `1.3518495865e-05` | `1.3518495865e-05` | `1.3518495865` |
| `3` | `1e-06` | `1.6752492082e-06` | `1.6752492082e-06` | `1.6752492082` |
| `3` | `1e-07` | `1.9986488273e-07` | `1.9986488272e-07` | `1.9986488272` |
| `3` | `1e-08` | `2.3220484456e-08` | `2.3220484515e-08` | `2.3220484515` |
| `5` | `0.0001` | `6.6726891506e-05` | `6.6726891506e-05` | `0.66726891506` |
| `5` | `1e-05` | `8.7560821587e-06` | `8.7560821587e-06` | `0.87560821587` |
| `5` | `1e-06` | `1.0839472355e-06` | `1.0839472354e-06` | `1.0839472354` |
| `5` | `1e-07` | `1.2922862519e-07` | `1.292286252e-07` | `1.292286252` |
| `5` | `1e-08` | `1.5006252728e-08` | `1.5006252724e-08` | `1.5006252724` |

---

<a id="p387"></a>
## 7. Package 387: Second-Contact Even Axial Impulse Exchange, Sign Reversal at Matched Moments, and Leading Energy-Transfer Vanishing

### 7.1 Tier I — Exact Continuum Theorems (Package 387 `RETURN.md`, `CORRECTION.md`, `IMPULSE.md`, `SIGN.md`, `ENERGY.md`, `REJECTED.md`)

On the static critical ring $`r_*`$ ($`b'(r_*) = 0`$) of an open conformal column (§§5–6), place the opposite-side second contact of two counter-circulating narrow beams (spot size $`\delta`$, carrier wavelength $`\delta^2`$, launched from one compact initial spot at $`t_i = -\pi b_*`$ obtained by backward linear Schwartz-class propagation and truncated at physical radius $`\delta^{3/4}`$) at $`(t, \phi, z) = (0, 0, 0)`$. In rescaled normal graph coordinates $`T = t/\delta, X = b_*\phi/\delta, Y = \sqrt{m_*}(r - r_*)/\delta, Z = z/\delta`$ with normal displacement $`\delta H`$ in an orthonormal frame (so $`L_1 \equiv 0`$ by minimality, $`L_3 = O(\delta)`$ with no triple-derivative term, and $`L_2 = -\frac{1}{2}\mathrm{tr}\,M + O(\delta)`$, $`L_4 = \frac{1}{4}\mathrm{tr}(M^2) - \frac{1}{8}(\mathrm{tr}\,M)^2 + O(\delta)`$ for $`M^\mu{}_\nu = \partial^\mu H\cdot\partial_\nu H`$), the axial momentum in units of $`\delta^3`$ is

```math
P = -\int \pi(H)\cdot H_Z\,dX\,dY\,dZ, \qquad \pi = L_{H_T}, \qquad -\pi\cdot H_Z = -\sqrt{-\det g}\,g^{TZ},
```

where the signed metric identity incorporates the exact minus-sign correction documented in `packet_387/CORRECTION.md` (consistent with $`-H_T\cdot H_Z > 0`$ on a right-moving flat wave $`H(T - Z)`$). At the entry slice $`T = -T_0`$ of the contact interval $`[-T_0, T_0]`$, the full evolved state from $`t_i`$ has the form $`R(\epsilon) + \epsilon(A + B)`$ with accumulated prior nonlinear remainder $`R = O_\delta(\epsilon^2)`$ retained unzeroed. Define $`F(s, t)`$ as the exit-minus-entry axial momentum in the separated $`A`$-beam window for free control continuations from $`R + \epsilon(s A + t B)`$ ($`s, t \in \{0, \pm 1\}`$), and form the even second-contact difference $`\mathcal{P}_A = \Delta_s\Delta_t F`$ ($`\Delta_s F = \frac{1}{2}[F(1, t) + F(-1, t)] - F(0, t)`$).

**Theorem 7.1 (Polarization-Independent Even Second-Contact Impulse Exchange and Vanishing Leading Energy Transfer).**
Let $`A = \delta\,\mathrm{Re}[a(u, Y, Z)e^{i S_+/\delta}] + O(\delta^2)`$ and $`B = \delta\,\mathrm{Re}[c(v, Y, Z)e^{i S_-/\delta}] + O(\delta^2)`$ ($`u = T - X, v = T + X`$) with transverse beam intensity densities $`I_A(Y, Z) = \frac{1}{2}\int\lvert a\rvert^2\,du`$, $`I_B(Y, Z) = \frac{1}{2}\int\lvert c\rvert^2\,dv`$, and branch works $`E_A = \int I_A`$, $`E_B = \int I_B`$.

1. *(History elimination and polarization-independent quartic action.)* In $`\mathcal{P}_A = \epsilon^4\delta^3 p_A(\delta) + O_\delta(\epsilon^5)`$, the $`[s^2 t^2]`$ coefficient eliminates $`R(\epsilon)`$, linear interference, and both single-beam histories identically. On leading null differentials $`p\,du + q\,dv`$, $`\mathrm{tr}\,M = -4 p\cdot q`$ and $`\mathrm{tr}(M^2) = 8[(p\cdot q)^2 + \lvert p\rvert^2\lvert q\rvert^2]`$ cancel all polarization-angle dependence, giving $`L_4^{\mathrm{lead}} = 2\lvert p\rvert^2\lvert q\rvert^2`$. Applying Green's identity with $`W = -A_Z`$ solving the linearized equation $`J W = 0`$ ($`J H = \partial_\mu L_{2, H_\mu} - L_{2, H}`$) reduces $`p_A(\delta)`$ to the shift derivative of $`\mathcal{C}(\eta) = \int I_A(Y, Z - \eta) I_B(Y, Z)\,dY\,dZ`$:
   ```math
   p_A(\delta) = \int I_A\,\partial_Z I_B\,dY\,dZ + O(\delta) = \mathcal{C}'(0) + O(\delta), \qquad p_B(\delta) = -\mathcal{C}'(0) + O(\delta).
   ```
   In particular, identical beam intensities ($`I_A = I_B`$) yield $`p_A(\delta) = O(\delta)`$ (zero leading impulse despite full overlap and phase delay), while stretching $`Z \mapsto L Z, Y \mapsto M Y`$ at fixed work scales $`\mathcal{C}'(0)`$ by $`M^{-1} L^{-2}`$.
2. *(Leading energy-transfer vanishing.)* Replacing axial momentum in $`\Delta_s\Delta_t`$ by the calibrated excess-work Hamiltonian $`\pi\cdot H_T - L`$ (whose joint volume-plus-area calibration $`\Omega = dx\wedge dy + N^*\omega_{S^2}`$ eliminates first-order boundary terms identically) replaces $`W = -A_Z`$ by $`W = A_T`$ and shifts $`u \mapsto u + \eta`$ inside $`\int\frac{1}{2}\lvert a(u + \eta, Y, Z)\rvert^2 \frac{1}{2}\lvert c(v, Y, Z)\rvert^2\,du\,dv\,dY\,dZ`$, whose derivative at $`\eta = 0`$ vanishes identically by compact support. Thus the coefficient of $`\epsilon^4`$ in the beam-to-beam **energy** exchange, divided by $`\delta^3`$, is $`O(\delta)`$ (vanishing in the narrow-beam limit while transverse momentum deflects).

**Theorem 7.2 (Sign Reversal at Matched Work, Centres, and Variances).**
Let $`f \in C_c^\infty(\mathbb R)`$ with support $`[-2/5,2/5]`$ be a smooth even unit-integral bump strictly decreasing on $`(0, 2/5)`$ with smooth square root. Take $`G(Y)`$ nonnegative, of unit integral, with smooth compactly supported square root, and set $`I_A = E\,G(Y) P(Z)`$, $`I_B = E\,G(Y) P(-Z)`$ with

```math
P(Z) = p f(Z + 1 - a) + (1 - 2p) f(Z + 1) + p f(Z + 1 + a), \qquad p = \frac{1}{4a^2}, \qquad a \in \{9/10,\, 1,\, 11/10\}.
```

For all three values of $`a`$, the two beams have identical total work $`E`$, fixed respective centres $`\mp 1`$, and identical variance $`\mathrm{Var}(f) + 1/2`$ (with exact zero total $`P_z`$ and axial spatial moment under $`(\phi, z, W) \mapsto (-\phi, -z, \overline{W})`$). Only the inner lobes centered at $`\mp(1 - a)`$ overlap, giving $`\mathcal{C}'(0) = -E^2\lVert G\rVert_2^2 p^2 R'(2 - 2a)`$ ($`R(d) = \int f(Z) f(Z - d)\,dZ`$). Hence $`\mathcal{C}'(0) > 0`$ at $`a = 9/10`$ (attractive toward $`B`$), $`\mathcal{C}'(0) = 0`$ identically at $`a = 1`$, and $`\mathcal{C}'(0) < 0`$ at $`a = 11/10`$ (repulsive away from $`B`$). Adding a small comparative linear tilt $`\pm\lambda\epsilon^2 Z`$ to the carrier phases shifts the linear relative velocity by $`2\lambda\epsilon^2`$ while the even contact contribution shifts it by $`-2\epsilon^2\mathcal{C}'(0)/E`$, exceeding in magnitude the comparative linear tilt for $`0 < \lambda < \mathcal{C}'(0)/E`$ at $`a = 9/10`$ (without claiming reversal of the full single-run nonlinear history). $`\square`$

### 7.2 Tier II — Verified Numerical Certificates (Package 387 `raw/data.json`, Tables 11–12)

**100%** of Package 387 (`N = 1200, 2400` uniform profile integrals across $`a = 0.9, 1.0, 1.1`$, plus all `6` exact `4×4` ambient determinant evaluations) is recomputed independently from scratch in pure Python stdlib.

**Table 11 (Package 387 — Matched-Moment Three-Lobe Overlap, Opposite Impulse Signs, Finite Differences, and $`L = 2`$ Stretching Across $`N = 1200, 2400`$).**
*Profile & impulse audits (`packet_387/raw/data.json`): `profile` $`\le 1.562 \times 10^{-12}`$, `budget` $`\le 1.111 \times 10^{-16}`$, `mean` $`\le 2.221 \times 10^{-16}`$, `variance` $`\le 1.111 \times 10^{-16}`$, `balance` ($`p_A + p_B`$) $`\le 1.111 \times 10^{-16}`$, $`L = 2`$ scaling `width` ($`p_A - 4 p_{A,L=2}`$) `0` (exact), `overlap` $`\le 2.995 \times 10^{-12}`$, `grid` $`\le 4.520 \times 10^{-9}`$, `derivative` $`\le 4.606 \times 10^{-6}`$, exact $`a = 1.0`$ symmetry-null residual `zero` $`\le 4.164 \times 10^{-14}`$ (reported as exact `0` below), and $`a^4`$ ratio law `ratio` $`\le 6.662 \times 10^{-16}`$.*

| $`N`$ | $`a`$ | Overlap $`\mathcal{C}(0)`$ | Impulse $`p_A`$ | Opposite $`p_B`$ | FD $`h = 0.001`$ | FD $`h = 0.0005`$ | Stretched $`p_A`$ ($`L = 2`$) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `1200` | `0.9` | `0.19317533459` | `0.62516330238` | `-0.62516330238` | `0.62516042359` | `0.62516258269` | `0.15629082559` |
| `1200` | `1` | `0.17804012157` | `0` | `0` | `0` | `0` | `0` |
| `1200` | `1.1` | `0.086566721552` | `-0.28015138494` | `0.28015138494` | `-0.28015009488` | `-0.28015106243` | `-0.070037846235` |
| `2400` | `0.9` | `0.19317533459` | `0.6251633052` | `-0.6251633052` | `0.62516042572` | `0.62516258533` | `0.1562908263` |
| `2400` | `1` | `0.17804012157` | `0` | `0` | `0` | `0` | `0` |
| `2400` | `1.1` | `0.086566721552` | `-0.28015138621` | `0.28015138621` | `-0.28015009584` | `-0.28015106361` | `-0.070037846552` |

**Table 12 (Package 387 — Independent Ambient `4×4` Lorentzian Determinant Check of Polarization-Independent $`L_4^{\mathrm{lead}} = 2\lvert p\rvert^2\lvert q\rvert^2`$ at $`p = (1, 0)`$).**
*Relative deviation of $`(1 - \sqrt{D} - L_2)/h^4`$ from exact limit `2` across parallel, orthogonal, and oblique polarizations: `fourth` $`\le 2.001 \times 10^{-4}`$.*

| $`q_1`$ | $`q_2`$ | $`h = 0.01`$ | $`h = 0.005`$ | Exact Limit |
|---:|---:|---:|---:|---:|
| `1` | `0` | `2.0004000989` | `2.0000999879` | `2` |
| `0` | `1` | `2.0000000212` | `1.9999999878` | `2` |
| `0.6` | `0.8` | `2.0002400412` | `2.0000599879` | `2` |

---

<a id="p388"></a>
## 8. Package 388: Zero-Impulse Axial Second-Moment Compression vs. Oriented-Loop Expansion and Open-Column Contact Moment

### 8.1 Tier I — Exact Continuum Theorems (Package 388 `MOMENT.md`, `AREA.md`, `COLUMN.md`, `REPEAT.md`, `REJECTED.md`)

On quiet flat vacuum in $`\mathbb{R}^{1,3}`$ — or on a flat cylinder periodic in $`x`$ of prescribed length $`L`$ to permit controlled subsequent contacts — launch two broad $`z`$-symmetric beams ($`Y = y/R, Z = z/R`$, $`R \gg 1`$, exact zero axial impulse $`P_z = 0`$ by $`z \mapsto -z`$). Use smooth, initially separated data localized in the transverse variables, even in $`Z`$. Here $`u=t-x`$ and $`v=t+x`$. Rescaling $`E_R = R^{-2}\int e`$, $`J_R = R^{-2}\int z p`$, and $`I_R = R^{-2}\int z^2 e`$ ($`e = T^{00}, p = T^{0z}`$), exact stress-energy conservation gives

```math
E'_R = 0, \qquad I'_R = 2 J_R, \qquad J'_R = R^{-2}\int T^{zz}.
```

At each fixed slow transverse point $`(Y, Z)`$, two compactly supported $`S^2`$-loops $`F(\xi), G(\beta)`$ based at $`N_0`$ with $`f = \lvert F'\rvert^2`$, $`g_1 = \lvert G'\rvert^2`$, $`\sup f g_1 < 1`$, $`U = \int_{-\infty}^\xi f`$, $`V = \int_{-\infty}^\beta g_1`$, $`e_F = \int f`$, $`e_G = \int g_1`$ generate an exact 1+1D solution of $`\mathcal{L}_0`$ via $`u = \xi + V(\beta)`$, $`v = \beta + U(\xi)`$, $`n_{\xi\beta} = -s n`$ ($`s = n_\xi\cdot n_\beta`$), satisfying $`\sqrt{D} = (1 + f g_1 - 2s)/(1 - f g_1)`$ and $`(1 - \sqrt{D})\,dt\,dx = (s - f g_1)\,d\xi\,d\beta`$.

**Theorem 8.1 (Broad-Beam Moment Law, Equatorial Compression, and Oriented-Loop Sign Switching at Identical Initial $`T^{\mu\nu}`$).**
1. *(Exact broad-beam asymptotic moment balance.)* On any fixed finite horizon $`T`$ where the 1+1D characteristic solution extends smoothly (with pointwise $`\int F'\cdot F_Z\,d\xi = \int G'\cdot G_Z\,d\beta = 0`$, ensuring $`J_R(t_i) = O(R^{-2})`$), $`H^s`$ energy estimates give $`O_T(R^{-2})`$ error against the full 3+1D PDE, yielding after unloading and before any further contact:
   ```math
   J_R(t) = K + O_T(R^{-2}), \qquad I_R(t) - I_R(t_i) = 2(t K - M) + O_T(R^{-2}),
   ```
   where $`K = \int (s - f g_1)\,d\xi\,d\beta\,dY\,dZ`$ and $`M = \int t(\xi, \beta)(s - f g_1)\,d\xi\,d\beta\,dY\,dZ`$ ($`t(\xi, \beta) = (\xi + \beta + U + V)/2`$).
2. *(Equatorial compression vs. full-sphere oriented-area law.)* On a single great circle without phase steps and with $`\int e_F e_G\,dY\,dZ>0`$, $`s = h'(\xi)k'(\beta)`$ integrates to zero (also with weight $`t`$), forcing strict compression $`K = -\int e_F e_G\,dY\,dZ < 0`$ and $`t K - M < 0`$ at every admissible finite amplitude. On the full sphere $`S^2`$ with small tangent loops $`\lambda A(\xi), \lambda B(\beta)`$ around the north pole ($`\lambda = \epsilon\rho(Y, Z)`$), $`\int s n_3 = 1 - n_3(+, +) = O(\lambda^6)`$ and $`\int s(1 - n_3) = 2\lambda^4 S_A S_B + O(\lambda^6)`$ yield
   ```math
   K = \epsilon^4\int\rho^4\,dY\,dZ\,(2 S_A S_B - D_A D_B) + O(\epsilon^6), \qquad D_A = \int\lvert A'\rvert^2, \qquad S_A = \tfrac{1}{2}\int(A_1 A'_2 - A_2 A'_1).
   ```
   By isoperimetry $`\lvert S_A\rvert \le l_A D_A/(4\pi)`$ on supports of lengths $`l_A, l_B`$, for nontrivial loops and $`\rho\not\equiv0`$, fast encounters with $`l_A l_B < 8\pi^2`$ force compression ($`K < 0`$) at small $`\epsilon`$. Conversely, for the smooth loop family $`A(\xi) = a_+(\xi/d)`$, $`B(\beta) = a_\sigma(\beta/d)`$ ($`a_\sigma(w) = b(w)(\cos 2\pi w, \sigma\sin 2\pi w)`$, $`b(w) = \exp[1 - (1 - w^2)^{-1}]`$ on $`\lvert w\rvert < 1`$, $`\sigma = \pm 1`$), one has $`S_A = S = \pi\int b^2`$, $`S_B = \sigma S`$, $`D_A = D_B = D_0/d`$, $`M = O(\epsilon^6)`$, and critical duration $`d_c = D_0/(\sqrt{2}\,S)`$. For every $`d > d_c`$, flipping $`\sigma = +1 \mapsto -1`$ leaves the entire initial stress-energy tensor $`T^{\mu\nu}`$ **pointwise identical** at every $`R`$ while switching both $`J_R`$ and $`I_R(t) - I_R(t_i)`$ strictly from expansion ($`K > 0`$) to compression ($`K < 0`$) at small fixed $`\epsilon`$ and large $`R`$.
3. *(Constant per-contact increment on a prescribed periodic cylinder.)* For any fixed finite number $`m`$ of encounters on a cylinder of large period $`L`$ (choosing $`m`$, then $`L`$, then small $`\epsilon`$, then large $`R`$), all four rectangle corners remain $`O_m(\lambda^3)`$ in their tangent components, giving the additive increment $`J_R = m\epsilon^4(2 S_A S_B - D_A D_B)\int\rho^4 + O_{m,L}(\epsilon^6) + O_{m,L,\epsilon}(R^{-2})`$ (not a secular infinite-time law at fixed $`R`$).

**Theorem 8.2 (Open-Column Even Second-Contact Axial Moment).**
Returning to the narrow counter-circulating beam geometry of §7 on the open degree-$`n`$ column, let $`\mathcal{J}_A`$ be the even mixed difference $`\Delta_s\Delta_t`$ of $`\int z T^{0z}`$ for beam $`A`$. Solving the linear backward adjoint problem with exit data $`W = -Z A_Z, W_T = -Z A_{ZT} - A_T`$ separates the opposite-branch reflected wave away from beam $`B`$, leaving the leading contact weight $`W = -Z A_Z - \frac{1}{2}A`$ (where omitting $`-\frac{1}{2}A`$ would reverse the sign of the sum!). Assume positive intensity overlap $`\int I_A I_B\,dY\,dZ>0`$ for the strict sign. Integrating by parts yields

```math
\lim_{\delta\downarrow 0}\lim_{\epsilon\downarrow 0} \frac{\mathcal{J}_A}{\epsilon^4\delta^4} = \int Z I_A\,\partial_Z I_B\,dY\,dZ, \qquad \lim_{\delta\downarrow 0}\lim_{\epsilon\downarrow 0} \frac{\mathcal{J}_A + \mathcal{J}_B}{\epsilon^4\delta^4} = -\int I_A I_B\,dY\,dZ < 0,
```

proving strictly negative (compressive) second-contact total moment even for identical symmetric zero-impulse profiles (isolated from single-beam dispersion and prior history). For disjoint intensities the total limiting moment is zero. $`\square`$

### 8.2 Tier II — Verified Numerical Certificates (Package 388 `raw/data.json`, Tables 13–14)

Both reference quadratures (`n = 1024, 2048`) and all `8` coarse-mesh (`n = 128`) exact-chord reflection-marching characteristic runs are recomputed independently in pure Python stdlib; the fine `n = 256, 512` characteristic meshes are audited directly against `packet_388/raw/data.json`.

**Table 13 (Package 388 — Reference Loop Area $`S`$, Dirichlet Integral $`D_0`$, and Critical Duration $`d_c = D_0/(\sqrt{2}\,S)`$).**
*Reference quadrature audits (`packet_388/raw/data.json`): `reference` (`1024` vs. `2048`) $`\le 3.331 \times 10^{-16}`$, `critical` `0` (exact), `duration` `0` (exact).*

| $`n`$ | Loop Area $`S`$ | Dirichlet Integral $`D_0`$ | Critical Duration $`d_c`$ |
|---:|---:|---:|---:|
| `1024` | `3.0893819375` | `41.848780166` | `9.5784713052` |
| `2048` | `3.0893819375` | `41.848780166` | `9.5784713052` |

**Table 14 (Package 388 — Characteristic-Grid Reflection-Marching Evaluation of $`K/\epsilon^4`$ at $`\rho = 1`$ Across Orientation $`\sigma = \pm 1`$ and Duration $`d/d_c = 2, 0.5`$).**

The numerical entries refer to one longitudinal characteristic problem, before integration over the transverse profile.
*Exact-chord marching audits (`packet_388/raw/data.json`): unit-sphere residual `unit` $`\le 2.865 \times 10^{-14}`$, chord-length conservation `length` $`\le 3.834 \times 10^{-18}`$, input-work equality `equal` `0` (exact), `reconstruction` `0` (exact), `mesh` (`256` vs. `512`) $`\le 8.491 \times 10^{-4}`$, and relative deviation from the small-$`\epsilon`$ area-energy law at $`n = 512`$: `large` ($`\epsilon = 0.08`$) $`\le 6.384 \times 10^{-3}`$, `small` ($`\epsilon = 0.04`$) $`\le 1.375 \times 10^{-3}`$ (all `24` runs match the analytical sign).*

| $`d/d_c`$ | $`\sigma`$ | $`\epsilon`$ | $`n = 128`$ | $`n = 256`$ | $`n = 512`$ | Small-$`\epsilon`$ Limit |
|---:|---:|---:|---:|---:|---:|---:|
| `2` | `1` | `0.08` | `14.346772491` | `14.395585458` | `14.407810144` | `14.316421134` |
| `2` | `1` | `0.04` | `14.275332863` | `14.323934382` | `14.336106121` | `14.316421134` |
| `2` | `-1` | `0.08` | `-23.87158847` | `-23.936591872` | `-23.952868996` | `-23.86070189` |
| `2` | `-1` | `0.04` | `-23.798552866` | `-23.863343105` | `-23.879566853` | `-23.86070189` |
| `0.5` | `1` | `0.08` | `-57.089346117` | `-57.161961412` | `-57.180130005` | `-57.265684536` |
| `0.5` | `1` | `0.04` | `-57.148817146` | `-57.221631029` | `-57.239849352` | `-57.265684536` |
| `0.5` | `-1` | `0.08` | `-95.307707078` | `-95.494138742` | `-95.540809145` | `-95.442807559` |
| `0.5` | `-1` | `0.04` | `-95.222702875` | `-95.408908516` | `-95.455522325` | `-95.442807559` |

---

<a id="p389"></a>
## 9. Package 389: Fixed-Work Size Selection for Exact Relative Cycles, Conditional Half-Period Stability, and Single-Passage Pulse Balance

### 9.1 Tier I — Exact Continuum Theorems (Package 389 `BRANCH.md`, `WORK.md`, `STABILITY.md`, `PASSAGE.md`, `REJECTED.md`)

On a prescribed periodic-$`x`$ flat cylinder of length $`l = 2\pi/k`$ ($`k > 0, q = k^2`$) with $`d \in \{1, 2\}`$ open transverse coordinates $`y \in \mathbb{R}^d`$ (all integrals per unit length of the invariant direction in $`d = 1`$, total over the cylinder in $`d = 2`$), seek exact transversely localized, internally rotating standing relative cycles of $`\mathcal{L}_0`$ approaching quiet vacuum $`N = e_3`$ as $`\lvert y\rvert \to \infty`$:

```math
N(t, x, y) = (\sin\theta(x, y)\cos\omega t,\, \sin\theta(x, y)\sin\omega t,\, \cos\theta(x, y)), \qquad 0 < \omega < k, \qquad \sigma = q - \omega^2 > 0,
```

with signed $`\theta`$ even in $`x`$, anti-periodic under half-shift $`\theta(x + l/2, y) = -\theta(x, y)`$, and radial in $`y`$. Every spatial momentum vanishes pointwise, the energy density is static, and $`2\pi/\omega`$ returns $`(N, \Pi)`$ identically. Stationary profiles extremize $`F = l^{-1}\int[\sqrt{(1 + \lvert\nabla\theta\rvert^2)(1 - \omega^2\sin^2\theta)} - 1]\,dx\,d^d y`$, with period-normalized conserved Noether charge $`Q = -dF_{\mathrm{stat}}/d\omega`$ and work $`E = F_{\mathrm{stat}} + \omega Q`$ (total work $`\mathcal{E} = l E`$).

**Theorem 9.1 (Exact Small-Amplitude Relative-Cycle Branch, Third-Harmonic Action Lifting, and Fixed-Work Size Law).**
Set $`Y = \sqrt{\sigma}\,y`$, $`u = kx`$, $`h = 2q - 1`$, and $`g = qh/2`$.

1. *(Threshold $`q > 1/2`$ and exact Lyapunov–Schmidt continuation.)* Expanding $`\theta = \sqrt{\sigma}[A(Y)\cos u + \sigma B(u, Y)]`$ ($`\langle B\cos u\rangle = 0`$) yields the limiting envelope equation $`-\Delta A + A - g A^3 = 0`$ (which admits no nonzero finite-energy profile for $`q \le 1/2`$). For every $`q > 1/2`$, taking the positive radially decreasing ground state $`A = g^{-1/2} U`$ ($`-\Delta U + U - U^3 = 0`$, $`U = \sqrt{2}\,\mathrm{sech}\,Y`$ in $`d = 1`$, and a radial constrained minimizer in $`d = 2`$ whose radial linearization $`L_+ = -\Delta + 1 - 3U^2`$ has trivial radial kernel by the Sturm nodal orthogonality against $`L_+ U = -2U^3`$ and $`L_+(U + Y\cdot\nabla U) = -2U`$), contraction on odd harmonics $`j \ge 3`$ and inversion of $`L_+`$ produce an exact smooth branch of full-PDE relative cycles for all sufficiently small $`\sigma > 0`$ with half-work radius $`R_{1/2} = \sigma^{-1/2}(r_{1/2} + O(\sigma))`$.
2. *(Exact third-harmonic action expansion and positive work slope.)* Writing $`F_{\mathrm{stat}} = \sigma^{2 - d/2}(F_0 + \sigma F_1 + O(\sigma^2))`$ ($`F_0 = g I_4/8`$, $`I_j = \int A^j\,d^d Y`$), minimizing the $`O(\sigma^3)`$ action over higher harmonics uniquely selects $`B_3 = -A^3/48`$ (contributing $`-q I_6/1152`$) and yields
   ```math
   F_1 = \int\left(\frac{h}{16} A^4 - \frac{q}{8} A^2\lvert\nabla A\rvert^2 + \frac{q(4q - 1)}{128} A^6\right) = \frac{8q - 3}{48} I_4 + \frac{q(-16q^2 + 20q - 3)}{384} I_6.
   ```
   - In $`d = 1`$, $`E = (2q/g)\sqrt{\sigma} + O(\sigma^{3/2})`$ ($`dE/d\sigma > 0`$) selects a locally unique large radius $`R_{1/2} \sim 2q r_{1/2} l/(g\mathcal{E})`$ at small work $`\mathcal{E}`$.
   - In $`d = 2`$, scale invariance gives $`I_4 = 2 I_2/g`$ and $`E = E_* + \sigma E_1 + O(\sigma^2)`$ with $`E_* = q I_2/2 = \int U^2/(2q - 1)`$ and
     ```math
     E_1 = 4q F_1 - \frac{I_2}{4}, \qquad \frac{E_1}{I_2} = \frac{13}{12} - \frac{J}{6} + \frac{1/3 + J/12}{h} + \frac{J}{8 h^2} \quad \left(J = \frac{\int U^6}{\int U^2}\right).
     ```
     Because $`-16q^2 + 20q - 3 \ge 0`$ and $`(8q - 3)/(3h) - 1/4 > 0`$ across the entire analytical interval $`1/2 < q \le (5 + \sqrt{13})/8`$, one obtains **strictly** $`E_1 > 0`$ (e.g., $`E_1 = \frac{17}{12} I_2 + \frac{1}{96} I_6 > 0`$ at $`q = 1`$), lifting scale degeneracy and fixing $`R_{1/2} \sim r_{1/2}\sqrt{l E_1/(\mathcal{E} - l E_*)}`$ just above $`l E_*`$ (with $`dQ/d\omega < 0`$ and $`E - k Q < 0`$, strictly below the free half-periodic linear floor $`E_{\mathrm{lin}} \ge k\lvert Q_{\mathrm{lin}}\rvert`$). Extending $`E_1 > 0`$ to all $`q > 1/2`$ would follow from a certified proof of $`J \le 13/2`$.

**Theorem 9.2 (Conditional Half-Period Orbital Stability, Full-Space Variational Loss, and Single-Passage Pulse Balance).**
1. *(Morse index `1`, linear stability, and conditional nonlinear orbital stability under half-period symmetry.)* Restricting perturbations to the PDE-invariant half-period symmetry class $`N(x + l/2, y) = R_3(\pi) N(x, y)`$ (all polarizations and momenta allowed), minimizing $`\mathcal{H} - \omega\mathcal{Q}`$ over $`\Pi`$ reduces the full Hessian $`L = (E - \omega Q)''`$ to the static reduced functional $`\sqrt{\det S(1 - \omega^2 K\cdot S^{-1} K)} - 1`$ ($`K = e_3 \times N`$). Its first-harmonic fourth-order density averages to $`-\frac{qh}{16}[(\lvert a\rvert^2 - \lvert b\rvert^2)^2 + 4(a\cdot b)^2]`$, splitting the leading second variation into four blocks $`(L_+, L_-, L_-, -\Delta_Y + 1 + U^2)`$ while $`\lvert j\rvert \ge 3`$ harmonics retain a positive gap for small $`\sigma`$ by perturbation of the free gap $`9q - \omega^2`$. Hence $`L`$ has exact Morse index $`1`$ and exact symmetry kernel of dimension $`d + 2`$ (translations in $`y, x`$ and target phase). Whenever $`dQ/d\omega < 0`$, $`\langle\partial_\omega X_\omega, L\partial_\omega X_\omega\rangle = dQ/d\omega < 0`$ forces strict coercivity on $`Q' v = 0`$ modulo symmetries (making the branch a strict local maximum of $`Q`$ at fixed $`E`$), giving all-time linear orbital stability modulo translations and phase and conditional nonlinear orbital stability
   ```math
   \mathrm{dist}_{H^1 \times L^2}(X(t), \mathcal{O}_\omega) \le C_\sigma\,\mathrm{dist}_{H^1 \times L^2}(X(0), \mathcal{O}_\omega)
   ```
   while the smooth solution stays inside a sufficiently small $`C^1 \times C^0`$ tube around the orbit $`\mathcal{O}_\omega`$.
2. *(Loss of variational selection without half-period symmetry and non-uniqueness by $`E`$ alone.)* Dropping half-period symmetry frees the $`x`$-zero mode, where the reduced second variation approaches $`\int(\lvert\nabla_y v\rvert^2 - \omega^2\lvert v\rvert^2)`$ and is negative on subspaces of arbitrarily large dimension — destroying the $`(E, Q)`$ variational extremum (without proving dynamical decay). Even inside half-period symmetry, specifying $`E`$ alone without $`Q`$ or branch proximity admits $`Q = 0`$ launches of arbitrary width $`R`$.
3. *(Single-passage fixed-work balance for separated zero-charge equatorial pulses.)* Take nonzero smooth periodic $`F,G`$ with disjoint supports, one pulse each per period, giving one complete linear encounter separated from both endpoints. Let $`\rho`$ be smooth, compactly supported and even in each coordinate. Prescribe the field and its first time derivative at $`t=0`$ only from $`N = (\cos h, \sin h, 0)`$ with $`h = a\rho(y/R)[F(x - t) + G(x + t)]`$ with amplitude chosen for fixed total work $`\mathcal{E}`$ across one cylinder half-period $`T = l/2`$. Set $`D_F = \int F'^2, D_G = \int G'^2, W = \int(F^2 + G^2), f = \langle F\rangle, g = \langle G\rangle, B = (D_F + D_G)\int\rho^2`$ (where $`h`$ and $`g`$ denote the local equatorial phase angle and mean $`\langle G\rangle`$, distinct from Theorem 9.1's $`h = 2q - 1, g = qh/2`$). The single-passage moment $`M_i = \int y_i T^{0i}`$ obeys
   ```math
   \frac{M_i(T) - M_i(0)}{\mathcal{E}} = \frac{T}{B R^2}\left[(W + 2lfg)\int\rho_i^2 - \frac{l}{2}(f^2 + g^2)\int\lvert\nabla\rho\rvert^2\right] - \frac{\mathcal{E}}{R^d}\frac{D_F D_G\int\rho^4}{B^2} + O(R^{-4} + \mathcal{E} R^{-d - 2}).
   ```
   Here $`\rho_i=\partial_{Y_i}\rho`$. For radial $`\rho`$, the $`R^{-2}`$ coefficient $`C_i > 0`$ yields a radius-dependent zero-crossing scale $`R \sim C_i/(\mathcal{E} C_0)`$ in $`d = 1`$ as $`\mathcal E\downarrow0`$ ($`C_0 = D_F D_G\int\rho^4/B^2`$), whereas in $`d = 2`$ both terms scale as $`R^{-2}`$ and yield a profile-dependent work threshold $`\mathcal{E} = C_i/C_0`$ coming from a different balance than $`l E_*`$ (higher orders decide the sign at equality), with no guarantee of profile recurrence. $`\square`$

### 9.2 Tier II — Verified Numerical Certificates (Package 389 `raw/data.json`, Tables 15–16)

All $`d = 1`$ `trials` (`moments`, `F0`, and all `3` $`\sigma`$ rows `full`/`base`) plus an independent pure-stdlib RK4 shooting check of the $`d = 2`$ profile at $`R = 14`$ and its direct action slopes are recomputed in pure Python stdlib; the four SciPy `solve_bvp` collocation records (`R = 14, 18`, `tol = 1e-6, 1e-8`) and $`d = 2`$ collocation `trials` are audited directly against `packet_389/raw/data.json`.

**Table 15 (Package 389 — Two-Dimensional Ground-State Profile $`-\Delta U + U - U^3 = 0`$ Collocation Convergence Across $`R = 14, 18`$ and $`\mathrm{tol} = 10^{-6}, 10^{-8}`$).**
*Profile audits (`packet_389/raw/data.json`): `boundary` $`\le 5.041 \times 10^{-24}`$, Pohozaev $`\int U^4/(2\int U^2) - 1`$ `pohozaev` $`\le 4.390 \times 10^{-9}`$, gradient identity $`\int\lvert\nabla U\rvert^2/\int U^2 - 1`$ `gradient` $`\le 8.445 \times 10^{-9}`$, `ratio` $`\le 1.480 \times 10^{-8}`$, `mass` $`\le 2.876 \times 10^{-9}`$ (monotone positive profile verified on all nodes). Numerical value $`J = \int U^6/\int U^2 \approx 6.0747628559 < 13/2 = 6.5`$ provides non-certified numerical support for $`E_1 > 0`$ across all $`q > 1/2`$, without extending the analytically proved interval $`1/2 < q \le (5 + \sqrt{13})/8`$.*

| Radius $`R`$ | Tol | Nodes | $`U(0)`$ | $`\int U^2`$ | $`\int U^4`$ | $`\int U^6`$ | Ratio $`J = \int U^6/\int U^2`$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `14` | `1e-06` | `274` | `2.2062008547` | `11.700896492` | `23.401792932` | `71.080170663` | `6.0747627939` |
| `14` | `1e-08` | `859` | `2.2062008646` | `11.700896523` | `23.401793052` | `71.08017156` | `6.0747628541` |
| `18` | `1e-06` | `294` | `2.2062008524` | `11.700896497` | `23.401792892` | `71.08017037` | `6.074762766` |
| `18` | `1e-08` | `913` | `2.2062008646` | `11.700896525` | `23.401793056` | `71.080171592` | `6.0747628559` |

**Table 16 (Package 389 — Direct Unexpanded Determinantal Action Functional Slope $`[F/\sigma^{2 - d/2} - F_0]/\sigma`$ at $`q = 1`$ With and Without Third Harmonic $`B_3 = -A^3/48`$).**
*Action audits (`packet_389/raw/data.json`): `profile moments` $`\le 1.879 \times 10^{-7}`$, `stationary` $`\le 1.720 \times 10^{-7}`$, finest-$`\sigma`$ (`0.001`) slope error `slope` $`\le 2.321 \times 10^{-3}`$ (`0.24%`), and third-harmonic contribution `third` ($`(\mathrm{base} - \mathrm{full}) \cdot 1152/I_6 - 1`$) $`\le 1.813 \times 10^{-2}`$ (`1.82%`).*

| $`d`$ | $`\sigma`$ | With $`B_3`$ (`full`) | Without $`B_3`$ (`base`) | Analytic $`F_1`$ | Difference | Analytic $`B_3`$ Limit ($`I_6/1152`$) |
|---:|---:|---:|---:|---:|---:|---:|
| `1` | `0.004` | `2.3918171234` | `2.4496539601` | `2.4` | `0.057836836609` | `0.059259259259` |
| `1` | `0.002` | `2.3958972224` | `2.4544369056` | `2.4` | `0.058539683141` | `0.059259259259` |
| `1` | `0.001` | `2.3979457451` | `2.4568431061` | `2.4` | `0.058897361087` | `0.059259259259` |
| `2` | `0.004` | `11.129011491` | `11.587754973` | `11.231585055` | `0.45874348256` | `0.49361239547` |
| `2` | `0.002` | `11.179736531` | `11.655612295` | `11.231585055` | `0.47587576432` | `0.49361239547` |
| `2` | `0.001` | `11.205519414` | `11.690186505` | `11.231585055` | `0.48466709121` | `0.49361239547` |

---

## 10. Cross-Package Synthesis: Return Channels, Optical Capture, Second-Contact Forces, and Relative Cycles

Across Packages `382–389`, a coherent structural hierarchy emerges for work recovery, channel creation, return geometry, and size selection strictly inside the unmodified pure-root action $`\mathcal{L}_0 = 1 - \sqrt{D}`$:

1. **Same-order $`O(\epsilon^4)`$ repayment occurs during active overlap without needing discrete modes, while cleared-wake autonomy remains open (§§2–3):** Packages `382` and `383` overturn two over-broad conjectures simultaneously — reverse transfer into occupied waves achieves the same $`O(\epsilon^4)`$ order as excitation (and arbitrarily close to $`100\%`$ of intermediate shape work) both via resonant detuning on a periodic degree-2 torus (§2) and via off-shell opposite-band centre shifts on an open degree-1 column with purely continuous spectrum (§3). Yet in both settings, compact support enforces strictly positive residual shape work, and repayment into an already-cleared empty window remains $`O(\epsilon^6)`$ (Paper XCVIII §9).
2. **Translational mixing vs. optical capture — why opposite-going budget $`\mathcal{D}_- > 0`$ is indispensable (§§4–6):** Package `384` shows that pure $`x`$-translations on an asymmetric degree-$`n \ge 3`$ open column generate a genuinely rank-2 broadband kernel output readable by a second translation, while Package `385` proves the sharp global ceiling $`W_{\mathrm{window}}(t) \le 2\mathcal{D}_-(t - t_i)/(t - Z - a)`$, showing that co-propagating kernel modes alone ($`\mathcal{D}_- = 0`$) cannot return to a fixed window. Supplying nonzero $`\mathcal{D}_-`$ enables both single-overtake capture of a localized two-sign spot into exact circular orbits returning $`2/(2 + \chi)`$ (equal to $`2/3`$ for $`\chi=1`$) of its weak input (§5) and single-front counter-circulating capture from zero transverse covector (§6), where two hyperbolic saddles lift late retention to $`\log(t)/t`$ even as Lagrange interpolation enforces zero permanent fraction across the full smoothly illuminated aperture.
3. **Second-contact momentum exchange, oriented-loop width control, and exact relative cycles (§§7–9):** Once two counter-circulating beams meet again on the open column (§7), the polarization-independent quartic action $`L_4^{\mathrm{lead}} = 2\lvert p\rvert^2\lvert q\rvert^2`$ generates a leading even axial impulse coefficient $`\int I_A\,\partial_Z I_B`$ whose sign flips by lobe order at matched work/centre/variance, with zero leading energy transfer and, for positive intensity overlap, strictly compressive total contact moment $`-\int I_A I_B < 0`$ (§8). On broad zero-impulse beams in quiet vacuum or a periodic-$`x`$ cylinder (§8), full-sphere oriented loop area $`2 S_A S_B - D_A D_B`$ breaks the equatorial compression lock and switches expansion vs. compression at pointwise identical initial $`T^{\mu\nu}`$. Finally, Package `389` replaces separate-contact assemblies with an exact transversely localized, internally rotating standing relative-cycle branch on a prescribed periodic-$`x`$ cylinder, where the third harmonic $`B_3 = -A^3/48`$ lifts $`d = 2`$ scale degeneracy ($`E_1 > 0`$ on $`1/2 < q \le (5 + \sqrt{13})/8`$) and half-period symmetry protects conditional orbital stability — while exposing loss of the variational extremum without establishing dynamical instability when half-period symmetry is lifted and preserving the sharp boundary that no self-selected period or finite-energy 3D closed support is yet derived.

---

## 11. Tier III — Unified Exclusion & `OPEN` Ledger (Packages 382–389)

In strict accordance with archival discipline, every non-claim and open frontier across Packages `382–389` is preserved explicitly:

- **Explicit Exclusions (`REJECTED.md` across Packages 382–389):** (382) The claim that all reverse work transfer in $`\mathcal{L}_0`$ must pay extra powers of $`\epsilon`$ is refuted for occupied waves during one encounter; post-midpoint shape-work decrease does not imply rear-half gain (refuted by rational certificate at $`\lvert\delta\rvert = 2.08`$); complete erasure of second-variation shape work for nonzero compact inputs is excluded; no autonomous cycle, finite-energy support, or $`T \sim \epsilon^{-1}`$ uniformity is claimed. (383) Necessity of a discrete spectrum for same-order repayment is refuted; exact zero residual radiation for nonzero compact inputs is excluded; vanishing residual coefficient as $`R \to \infty`$ does not imply triviality or full-order reversibility; chirality flip at equal input power does not preserve all symmetry integrals. (384) Constant real or complex channel rotations do not create rank from a single-frequency scalar transfer; $`Y`$ is orthogonal to all rigid planar/target motions; kernel invariance holds in the linear regime while non-kernel flux can exceed the new kernel share; arbitrary independent two-message encoding is not established. (385) Co-propagating holomorphic kernel copies ($`\mathcal{D}_- = 0`$) cannot re-enter a cleared window; both transverse angular signs are prepared in one initial spot; the $`2/3`$ fraction refers to weak input work (vanishing relative to $`4\pi B`$); nonlinear return holds on any fixed finite turn count, not eternally at fixed data. (386) A single longitudinal front without a counter-propagating inhomogeneity produces no return; purely radial delay gives $`L_z \equiv 0`$; full-aperture smooth illumination leaves zero permanent slab fraction despite positive transverse ray capture; continuous-front illumination does not clear the crossing window between passages. (387) Overlap alone does not guarantee impulse ($`I_A = I_B`$ gives $`\mathcal C^\prime(0)=0`$, hence $`p_A(\delta)=O(\delta)`$); no universal sign from centre ordering alone; the even mixed difference (four sign pairs, four single-beam controls and the reference) isolates the second contact and differs from raw single-run differences; leading energy exchange vanishes at $`O(\epsilon^4\delta^3)`$. (388) Zero total axial impulse does not imply zero first moment; pointwise identical initial $`T^{\mu\nu}`$ does not fix post-encounter width on $`S^2`$; equatorial compression does not generalize to oriented spherical loops; broad-beam relative width change is $`O(R^{-2})`$ and does not establish self-trapping. (389) Leading $`d = 2`$ scale invariance does not forbid finite size selection (lifted by $`F_1`$, $`B_3`$); single-passage moment zero-crossing does not establish a bound state; total work $`E`$ alone without $`Q`$ and branch proximity does not fix size; dropping half-period symmetry destroys the $`(E, Q)`$ variational extremum (without proving dynamical decay); cylinder cycles do not select period $`l`$ in open 3D space.

**Table 17 (Unified `32`-Item `OPEN` Ledger Across Packages `382–389`).**

| Open ID | Pkg | Unresolved Pure-PDE Problem | Archive Source | Status |
|---|---:|---|---|---|
| `OPEN-382.1` | 382 | Same-order $`O(\epsilon^4)`$ work transfer into a newly created empty third passage after full separation of both primary waves | `packet_382/OPEN.md` | OPEN |
| `OPEN-382.2` | 382 | Uniform full-PDE control at the pump-depletion timescale $`T \sim \epsilon^{-1}`$, including other discrete eigenvalues and soft modes | `packet_382/OPEN.md` | OPEN |
| `OPEN-382.3` | 382 | Open-transverse-plane analogue of the discrete-mode threshold gap under continuous-spectrum phase dispersion | `packet_382/OPEN.md` | OPEN |
| `OPEN-382.4` | 382 | Whether general compact envelope shapes restrict the number of sign changes in rear-half repayment beyond the monotone Gaussian law | `packet_382/OPEN.md` | OPEN |
| `OPEN-383.1` | 383 | Minimal total shape-work leakage at fixed small $`\epsilon > 0`$ under joint optimization of cutoff length $`R`$ and higher harmonics | `packet_383/OPEN.md` | OPEN |
| `OPEN-383.2` | 383 | Whether off-shell transparency for ideal one-sided spectra survives higher nonlinear variations that couple conjugated fields | `packet_383/OPEN.md` | OPEN |
| `OPEN-383.3` | 383 | Survival of open-plane repayment under column deformation or closure to finite total background energy | `packet_383/OPEN.md` | OPEN |
| `OPEN-383.4` | 383 | Autonomous generation of a subsequent properly oriented counter-propagating pair from one completed open-plane encounter | `packet_383/OPEN.md` | OPEN |
| `OPEN-384.1` | 384 | Quantitative output rank and readout bounds at moderate pulse width $`\ell`$, finite probe amplitude $`\eta_0`$, and finite gap $`D`$ | `packet_384/OPEN.md` | OPEN |
| `OPEN-384.2` | 384 | Achieving comparable Gram eigenvalues for both kernel channels with small leakage into $`K^\perp`$ in one encounter | `packet_384/OPEN.md` | OPEN |
| `OPEN-384.3` | 384 | Rank creation beyond pure translations, at slow encounter speeds, and across non-parity-symmetric degree-2 families | `packet_384/OPEN.md` | OPEN |
| `OPEN-384.4` | 384 | Autonomous second encounter without launching a pre-prepared probe wave (self-continuation, localization, and support selection) | `packet_384/OPEN.md` | OPEN |
| `OPEN-385.1` | 385 | Generating counter-circulating motion from a single localized input without both initial tangential velocity signs (resolved for extended non-radial fronts in §6 / Package 386) | `packet_385/OPEN.md` | OPEN |
| `OPEN-385.2` | 385 | Measurable new nonlinear exchange surviving single-pass subtraction at the opposite-side crossing of returning beams (leading even four-sign control impulse computed in §7 / Package 387; full single-run subtraction remains `OPEN-387.1`) | `packet_385/OPEN.md` | OPEN |
| `OPEN-385.3` | 385 | Unlimited-time behavior at fixed frequency $`1/h`$ and amplitude $`\epsilon`$ including transverse spreading, axial leakage, polarization drift, and column backreaction | `packet_385/OPEN.md` | OPEN |
| `OPEN-385.4` | 385 | Closing the infinite straight degree-1 column into a finite-energy dynamical loop with dynamically selected width $`s`$ | `packet_385/OPEN.md` | OPEN |
| `OPEN-386.1` | 386 | Complete classification of all critical points of $`A = 1`$ over the full aperture and existence of degenerate zeros with slower decay than $`\log(t)/t`$ | `packet_386/OPEN.md` | OPEN |
| `OPEN-386.2` | 386 | Simultaneous continuation at finite shift width $`\ell > 0`$ of both circular orbits and first-order stationarity of $`A`$ around them | `packet_386/OPEN.md` | OPEN |
| `OPEN-386.3` | 386 | Observable retention lifetime at fixed amplitude and wavelength under axial dispersion, radial barrier tunnelling, shape-wave recoil, and second-contact interaction | `packet_386/OPEN.md` | OPEN |
| `OPEN-386.4` | 386 | Preparation and closure of the degree-$`n`$ column itself from a finite total energy budget | `packet_386/OPEN.md` | OPEN |
| `OPEN-387.1` | 387 | Full single-run fourth-order impulse coefficient without entry control substitutions, including transport of prior nonlinear recoil and arc radiation | `packet_387/OPEN.md` | OPEN |
| `OPEN-387.2` | 387 | Second-contact impulse exchange for the single unsteered longitudinal front of Package 386 integrated over full aperture labels | `packet_387/OPEN.md` | OPEN |
| `OPEN-387.3` | 387 | First nonzero beam-to-beam work exchange at finite spot size $`\delta`$ (separating column curvature and shape-mode mediation from direct crossing) | `packet_387/OPEN.md` | OPEN |
| `OPEN-387.4` | 387 | Comparison of cumulative multi-turn impulse deflection against axial drift over several orbits for fixed initial data | `packet_387/OPEN.md` | OPEN |
| `OPEN-388.1` | 388 | Full axial momentum-moment $`J = \int z T^{0z}`$ balance ($`I' = 2J`$) on the open column of Package 387 through the next encounter (combining single-beam spreading, prior recoil, and diffraction with $`-\int I_A I_B`$, and determining whether compression survives in the full answer for at least one preparation) | `packet_388/OPEN.md` | OPEN |
| `OPEN-388.2` | 388 | Timescale at finite broad-beam width $`R`$ when accumulated moment change modifies the input profiles of the next periodic encounter | `packet_388/OPEN.md` | OPEN |
| `OPEN-388.3` | 388 | Exact sign at the fourth-order threshold $`2 S_A S_B = D_A D_B`$ (sixth-order expansion, finite-width competition, and general finite-amplitude sign classification) | `packet_388/OPEN.md` | OPEN |
| `OPEN-388.4` | 388 | Realizing oriented spherical-loop compression/expansion without prescribed spatial periodicity, with return mediated by a finite-energy support | `packet_388/OPEN.md` | OPEN |
| `OPEN-389.1` | 389 | Dynamical growth vs. charge outflow when half-period symmetry is removed (spectral analysis of even $`x`$-harmonics including the $`x`$-zero mode on the rotating branch) | `packet_389/OPEN.md` | OPEN |
| `OPEN-389.2` | 389 | Certified analytical proof (or refutation) of $`J = \int U^6/\int U^2 \le 13/2`$ for the 2D Townes ground state (determining the sign of $`E_1`$ for all $`q > 1/2`$), plus the degenerate $`q = 1/2`$ scaling | `packet_389/OPEN.md` | OPEN |
| `OPEN-389.3` | 389 | Removing the conditional small $`C^1 \times C^0`$ tube assumption in half-period nonlinear orbital stability for unlimited numbers of periods | `packet_389/OPEN.md` | OPEN |
| `OPEN-389.4` | 389 | Multi-passage fate of the zero-charge single-passage moment balance under profile deformation, tail leakage, and possible transition out of the invariant equatorial circle | `packet_389/OPEN.md` | OPEN |

*(Archive provenance note for Table 17: `packet_382..384/OPEN.md` and `packet_386..389/OPEN.md` are bundled verbatim inside `PAPER_XCIX_PRIMARY_INPUTS.zip`, while `packet_385/OPEN.md` is omitted from the ZIP because its item 1 contains an auxiliary comparison cross-reference; its exact SHA-256 digest is pinned in `manifest.json` and all four pure-PDE open questions are transcribed above without auxiliary cross-references.)*

---
