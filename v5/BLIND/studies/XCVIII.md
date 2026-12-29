# Study XCVIII

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. Local notation, section and equation numbers belong to this study. Verify the action and the exterior in each argument. The common starting point is [A–C](../base/CORE.md). References to original tables and computations describe the source edition. A missing line is marked below.

## 1. Model Setup, Provenance, and Epistemological Framework

### 1.1 Unmodified Pure-Root Action and Exact Conserved Currents

We study smooth classical maps $`N : \mathbb{R}^{1,3} \to S^2 \subset \mathbb{R}^3`$ ($`\lvert N\rvert = 1`$) on flat Minkowski spacetime $`(\mathbb{R}^{1,3}, \eta)`$ with signature $`(-, +, +, +)`$, governed by the unmodified, potential-free determinantal root action at $`\alpha = 0`$:

```math
\mathcal{L}_0(N, \partial N) = 1 - \sqrt{D}, \qquad D = -\det(g_{\mu\nu}) > 0, \qquad g_{\mu\nu} = \eta_{\mu\nu} + \partial_\mu N \cdot \partial_\nu N.
```

In any local orthonormal frame of $`T_{N(t,x)} S^2`$, writing $`U = \partial_t N`$, spatial derivatives $`N_i = \partial_i N`$ ($`i = 1, 2, 3`$), spatial pullback matrix $`C_{\mathrm{sp}} = I_2 + \sum_{i=1}^3 N_i N_i^\top`$, and spacetime pullback matrix $`M = C_{\mathrm{sp}} - U U^\top = I_2 + \partial_\mu N \otimes \partial^\mu N`$, the matrix determinant lemma gives $`D = \det M > 0`$. Defining $`L = \sqrt{D}\,M^{-1}`$ ($`\det L = 1`$), the Euler–Lagrange PDE takes the covariant divergence form

```math
\nabla_\mu(L\,\partial^\mu N) = 0, \qquad \Pi = L U, \qquad h_{\mathrm{tot}} = 1 + e = \sqrt{\det C_{\mathrm{sp}} + \Pi^\top C_{\mathrm{sp}} \Pi}, \qquad U = \frac{C_{\mathrm{sp}}\Pi}{h_{\mathrm{tot}}}, \qquad D = \left(\frac{\det C_{\mathrm{sp}}}{h_{\mathrm{tot}}}\right)^2.
```

Equivalently, projecting the zero-mean-curvature graph equation in $`\mathbb{R}^{1,3} \times S^2`$ onto $`T_N S^2`$ gives $`g^{\mu\nu}(\partial_\mu\partial_\nu N^a + \Gamma^a_{bc}(N)\,\partial_\mu N^b \partial_\nu N^c) = 0`$ (or $`g^{\mu\nu}(N_{\mu\nu} + (N_\mu\cdot N_\nu)N) = 0`$ in $`\mathbb{R}^3`$). The exact vacuum-subtracted stress-energy tensor $`T^{\mu\nu}`$, spatial area-form dual vector $`B_i`$, and internal $`SO(3)`$ Noether current $`\mathbf{J}^\mu`$ are

```math
\begin{aligned}
T^{\mu\nu} &= \eta^{\mu\nu} - \sqrt{D}\,g^{\mu\nu}, & e &= T^{00} = h_{\mathrm{tot}} - 1, & S_i &= T^{0i} = -\Pi\cdot N_i, \\
B_i &= \frac{1}{2}\epsilon_{ijk} N\cdot(N_j \times N_k), & \mathbf{J}^\mu &= -\sqrt{D}\,g^{\mu\nu}\,N\times \partial_\nu N, & \mathbf{q} &= \mathbf{J}^0 = N\times \Pi,
\end{aligned}
```

satisfying $`\partial_\mu T^{\mu\nu} = 0`$ and $`\partial_\mu \mathbf{J}^\mu = 0`$ identically on every smooth solution. Because Packages `374–381` treat equatorial null-wave backgrounds (§§2–3), quiet-vacuum radial shells (§§4–5), and open degree-1 conformal columns (§§6–9), local section-specific notation is explicitly disambiguated at the start of every section.

### 1.2 Sealed Provenance, Curated Archive, and Two-Tier Verification Scope

This monograph is the series' second **eight-package** consolidation, uniting eight consecutive sealed preregistered primary packages (`original local review`):

- **Package 374** (`packet_374/`, sealed commit `51e5342f3d7f4edbb56a62ae7f73b11c7745e0b8`, preregistration `175f44d66065d6a309f532fd6177d2a5eb49b855`, stages `b41bfdd41`, `69f3b79db`, scientific parent `6108141f50dddb470a8e596b7efb94310f42eaac`),
- **Package 375** (`packet_375/`, sealed commit `00e7e951744add215a8a688ffdedd2df8c4818a1`, preregistration `0bd245841e0990fd8ba56da88956828254c4cf36`, stages `ef1770ef1`, `5a8abbada`, scientific parent `51e5342f3d7f4edbb56a62ae7f73b11c7745e0b8`),
- **Package 376** (`packet_376/`, sealed commit `7bfa7ffd28e09a01e8d0bf957e0737949c33da22`, preregistration `ed97d8cba4939b44894438087c6748a8ecfa9ae9`, stages `0883a1827`, `bd46fed15`, scientific parent `00e7e951744add215a8a688ffdedd2df8c4818a1`),
- **Package 377** (`packet_377/`, sealed commit `81dbe6c0e67312d207c01855ad32fedcb5e7b922`, preregistration `c404f9704f8a1e35266d162fdd15a23220553224`, stages `d544932f8`, `7efc48a6e`, `af2152ad4`, scientific parent `7bfa7ffd28e09a01e8d0bf957e0737949c33da22`),
- **Package 378** (`packet_378/`, sealed commit `f53248cdd1438a8cabc95ffa00299ef51d62e2e7`, preregistration `722cda1ceec909cb12754b879a75064fb8a1636e`, stages `80dbe84cc`, `2b7670cf3`, scientific parent `81dbe6c0e67312d207c01855ad32fedcb5e7b922`),
- **Package 379** (`packet_379/`, corrected outgoing Cauchy convolution and recomputed finite-width data, sealed commit `ab2b6f6bad019ccabedc54a2161ab81c65fbed5b`, preregistration `7eade9e486c4c90acb8e0f13ca7057838b67c19b`, stages `09b330ba2`, `8928be9b1`, `f12258f06`, scientific parent `f53248cdd1438a8cabc95ffa00299ef51d62e2e7`),
- **Package 380** (`packet_380/`, retaining its original parent before the correction to Package 379, sealed commit `98ce032871a31b6db4924526c3c7eddf09d729a0`, preregistration `1df1157375638dc0120d68e33feb61e382b1fc1c`, stages `a51f5eeeb`, `d89642f83`, `b13053ebc`, scientific parent `ca181b4bff5c960a597d1f1045381a6ba381e91a`),
- **Package 381** (`packet_381/`, sealed commit `df219876ae5e89f17872146f456654a35e49fba7`, preregistration `29c1ba71a64e3241b9d2989949c84be8f4882aa6`, stages `06fc5d662`, `d103c839a`, `dfcacc830`, scientific parent `98ce032871a31b6db4924526c3c7eddf09d729a0`).

The accompanying archive `PAPER_XCVIII_PRIMARY_INPUTS.zip` is a deterministic **curated primary-evidence subset** bundling **58 of 160** source `SHA256SUMS` entries (`50` clean verbatim pure-PDE `.md` derivations, open ledgers, exclusion records, and numerical summaries plus all `8` clean verbatim primary numerical certificates `packet_374..381/raw/data.json`), together with all `8` clean verbatim package `SHA256SUMS` manifests and root `manifest.json` (`67` ZIP members total, fixed UTC timestamp `2026-12-16 00:00:00`, `extra_len=0`, zero macOS resource forks, zero staging placeholders). All `102` omitted entries — including one glossary-linked setup file per package (`AXIS.md`, `WORK.md`, `OUT.md`, `EXIT.md`, `WORK.md`, `SETUP.md`, `CUT.md`, `REVERSE.md`), auxiliary comparison notes (`379/COMPARE.md`, `380/COMPARE.md`, `381/COMPARE.md`) and the two notes linking to them (`379/CYCLE.md`, `381/OPEN.md`), workflow-linked plans/readmes/reproduction/table/vocabulary notes, `INPUTS.sha256`, `source table`, and `science/*` scripts — are itemized by exact SHA-256 and concise neutral reason in `manifest.json`. None of the eight bundled `raw/data.json` files contains any auxiliary comparison keys or arrays. All pure-PDE derivations from the omitted setup files and `379/CYCLE.md`, together with the three pure-PDE open questions from `381/OPEN.md` (without auxiliary cross-references), are reproduced cleanly in Sections 2–10.

**Honest scope of independent recomputation vs. primary-archive audit (`verify_paper_xcviii.py`):**

- **Recomputed independently from scratch in pure Python stdlib:**
  - *Package 374:* **100%** of `cone` (`3` times, both null `(1, 1)` and radial `(1, 0)` vectors via `n = 80` Gauss–Legendre), **100%** of `local` (both `n = 4, 8` sphere grids, angular means, all `3` times and `3` finite-difference steps, Richardson extrapolations, and closed-form `angular(T)`), plus the coarse `n = 24` `overlap` mass, slope, initial-slice cancellation, neutral cosine moments, and all `5` `R_0` separation rows (`weak` and `full` direct stencil).
  - *Package 375:* **100%** of `release` (`6` `(a, u)` exact `4×4` Lorentzian inversions), **100%** of `jets` (`8` `(lam, eps)` complex-step `4×4` metric inversions, exact divergences, and Richardson extrapolations), plus the coarse `n = 24, 48` `tail` moments `B, C`, direct vs. integrated radial profiles, longitudinal fields, exchanges `S, S_0`, monotonicity triples, unit-ball boundary balances, and line-integral identity.
  - *Package 376:* **100%** of `starts` (`12` `(r, kind)` exact initial-slice states), **100%** of `many` (`4×4` pole-interpolation matrix, linear solve, residual, and all `5` widths via `n = 96` Gauss–Legendre), plus the coarse `n = 24` `study` invariants `C, A`, `3` single-shell checks, and `5` two-shell `delta` rows.
  - *Package 377:* **100%** of `lambda, A_0, B_0, h` across all `3` grids (`n = 48, 96, 160`), **100%** of the `6` `n = 160` initial-slice `starts` pointwise outflow audits (`1981` grid points each), plus the coarse `n = 48` `centre` (`6` checks) and `rows` (`8` `delta` values × `5` `xi` times + boundary inflow).
  - *Package 378:* **100%** of `local` (`4` `epsilon` exact `4×4` column-jet inversions), **100%** of `orbits` (`4` `X` exact formulas + 5-point finite-difference `dV, nu2, gamma`), **100%** of `modes` (all `24` `(order, n, sign)` Gauss–Legendre residuals, energies, and fluxes), plus the `count = 32768` multi-turn velocity correlation check at `n = 16384`.
  - *Package 379:* **100%** of `ring` (all `5` angular indices from `256` to `65536`, with 128 Gauss–Legendre nodes), the first two `J_2` zeros squared (pure-stdlib Bessel and Newton iteration), four window times and asymptotic limits `target`, the full coarse `n = 32` `trial`, and 128-node direct Cauchy checks of the `n = 96` right-face data and two-ended rates (`4` windows × `6` widths).
  - *Package 380:* **100%** of `jets` (`4` exact `4×4` Lorentzian stress-block inversions), **100%** of `steering` (`6` narrowband velocity/share rows), **100%** of the `16` `spectral` sum-rule integrals (`8n` Gauss–Legendre via exact pure-stdlib half-integer Bessel $`J_{8.5}`$), plus the `n = 16` direct null-cut `J_0` integrations (`4` rows).
  - *Package 381:* **100%** of `tail` (`4` radii exact `r^3 S(r)` decay), **100%** of all `16` `loss` spectral power integrals `freq` and `R'_F(0)` derivatives (`n = 16, 24, 40, 64` via pure-stdlib $`J_{8.5}`$), **100%** of all `64` `short` leading-limit formulas, plus the coarse `n = 16` full `direct` (`loss`) and `direct`/`parts` (`short` via pure-stdlib $`J_0, J_2`$) double quadratures.
- **Audited directly against archived `raw/data.json`:** the fine `n = 48, 96, 144` `overlap` double quadratures of Package 374; the fine `n = 96, 144` `tail` quadratures of Package 375; the fine `n = 48, 96, 144` `study` quadratures of Package 376; the fine `n = 96, 160` `centre`/`rows` quadratures and `n = 48, 96` `starts` of Package 377; the `count = 65536` correlation array of Package 378; the fine `n = 64, 96` `trials` arrays of Package 379; the fine `n = 24, 36, 52` direct null-cut `J_0` quadratures of Package 380; and the fine `n = 24, 40, 64` 2D `J_0`/`J_2` quadratures of Package 381.

> [Line omitted in this extract.]

---

<a id="p374"></a>
## 2. Package 374: Fourth-Order Axial-Density Splitting — Free Odd Returning Wave vs. Even Local Wave-Operator Forcing

### 2.1 Tier I — Exact Continuum Theorems (Package 374 `AXIS.md`, `RETURN.md`, `PAIR.md`, `LIMIT.md`, `LOCAL.md`)

On the equatorial null wave $`N_b = (\cos A, \sin A, 0)`$ with $`A = a(t - x) = \lambda(T - X)`$, set $`H = \sqrt{1 + a^2}`$, $`\lambda = a/H \in (0, 1)`$, $`T = t/H`$, $`R = (X, y, z) = (H(x - a^2 t/H^2), y, z)`$, $`r = \lvert R\rvert`$, rectified graph metric $`m = -dT^2 + \lvert dR\rvert^2`$, physical metric $`\eta = m - dA^2`$, null derivative $`L = \partial_T + \partial_X`$, $`k = m^{-1} d(T - X) = -L`$, $`K = m^{-1} dA = -\lambda L`$, and wave operator $`P = \partial_T^2 - \Delta_R`$. Writing $`N = (\cos u\cos\theta, \cos u\sin\theta, \sin u)`$ with $`\theta = A + \phi`$, launch compact meridional momentum data on $`T = 0`$:

```math
N(0) = N_b(0), \qquad \Pi(0) = a e_\theta + H\epsilon g(r) e_3, \qquad g = x_1 g_1 + x_2 g_2,
```

where $`F = x_1 f + x_2 e`$ is given by $`F(l) = \frac{1}{2}\int_{\lvert l\rvert}^\infty r g(r)\,dr`$ ($`g(r) = -2F'(r)/r`$) with smooth even compactly supported nested profiles $`\mathrm{supp}\,f \subset [-b, b]`$, $`\mathrm{supp}\,e \subset [-d, -c]\cup[c, d]`$ ($`0 < b < c < d`$) satisfying $`\int_0^\infty f(r)\cos(\lambda r)\,dr = \int_0^\infty e(r)\cos(\lambda r)\,dr = 0`$. Under $`x_2 \mapsto -x_2`$, initial $`(N, T^{\mu\nu}, J_3^\nu)`$ and all global integrals match identically, with pointwise initial excess axial density $`\Delta q = 0`$ ($`q = J_3^t`$, observed as $`J_3^T = q/H`$ at $`R = 0`$) and $`\int \Delta q\,d^3r_{\mathrm{lab}} = 0`$ at all smooth times by exact divergence $`\partial_\mu J_3^\mu = 0`$. Define two subtractions: the **odd relative-sign operator** $`\mathcal{O}[Q](x_1, x_2) = \frac{1}{2}[Q(x_1, x_2) - Q(x_1, -x_2)]`$ (which automatically removes single launches by equatorial reflection) and the **full bilinear excess** $`\mathcal{B}[Q] = Q(1, 1) - Q(1, 0) - Q(0, 1) + Q(0, 0)`$. Expanding $`u = \epsilon w + \epsilon^3 z + \epsilon^5 u_5 + \cdots`$ and $`\phi = \epsilon^2 p + \epsilon^4 h + \cdots`$ on any fixed finite horizon $`[0, T]`$ (justified with $`O_T(\epsilon^6)`$ $`C^1`$ remainder via $`H^6`$ energy bounds as in Paper XCVII §9), inside the post-front interior $`T > r + d`$ one has $`w = 0`$, $`p = x_1^2 p_{11} + x_2^2 p_{22}`$, and $`P p = 0`$ (since $`f e \equiv 0`$ kills the second-order mixed Radon integrand of Paper XCVII §8).

**Theorem 2.1 (Free Odd Fourth-Order Axial Wave, Kirchhoff Overlap Identity, and Ordered-Limit Sign Separation).**

1. *(Free wave equation for the odd fourth-order axial current.)* Inside the open interior $`T > r + d`$ at any fixed $`0 < \lambda < 1`$, because $`u = O_T(\epsilon^3)`$ enters $`\mathbf{J}_3 = -\sqrt{D}\cos^2 u\,g_{\mathrm{graph}}^{-1} d\theta`$ quadratically and $`p^2`$ terms are even in each input $`x_i`$,
   ```math
   \mathcal{O}\mathbf{J}_3 = -\epsilon^4 m^{-1} d(\mathcal{O}h) + O_T(\epsilon^6), \qquad P(\mathcal{O}h) = 0, \qquad \mathcal{O}(q/H) = \epsilon^4\partial_T(\mathcal{O}h) + O_T(\epsilon^6).
   ```
2. *(Small $`\lambda`$ past-cone return and boundary-canceled overlap.)* Expanding $`p = \lambda p_* + O_T(\lambda^3)`$, $`h = \lambda h_* + O_T(\lambda^3)`$ at fixed finite $`T`$, the $`\lambda = 0`$ meridional motion obeys $`P w = 0`$ ($`(w, w_T)_0 = (0, g)`$) and $`P z = -\frac{1}{2}\partial_a(\lvert dw\rvert_m^2 w^a)`$ ($`(z, z_T)_0 = (0, -g^3/2)`$), while $`P h_* = \partial_a B^a`$ with $`B = M_4 d(T - X) + M_2 dp_*`$ supported solely on the outgoing shell $`\lvert l\rvert = \lvert \tau - r\rvert \le d`$. Along $`v = \tau + r \gg d`$, $`w = F(l)/r`$ and $`z = Z(l)/r + O(r^{-2})`$, giving leading $`B = r^{-2}(-2 F Z\,k - 2 F' Z' (dl)^\sharp k(l)) + O((1 + \log r)/r^3)`$, where $`k(l) = -(\partial_\tau + \partial_X)(\tau - r) = -(1 - X/r)`$. In Kirchhoff's divergence formula at $`R = 0`$, $`T > d`$,
   ```math
   h_*(T, 0) = \partial_T\int_0^T r\langle B^T + B^r\rangle(\tau, T - \tau)\,d\tau + \int_0^T \langle B^r\rangle(\tau, T - \tau)\,d\tau = -\frac{2 I(g)}{T^2} + O\!\left(\frac{1 + \log T}{T^3}\right),
   ```
   the second radial integral cancels the null-vector $`(dl)^\sharp`$ term identically, leaving $`\partial_T h_*(T, 0) = 4 I(g) T^{-3} + O((1 + \log T) T^{-4})`$ with $`I(g) = \int_{-d}^d F(l) Z(l)\,dl`$. Introducing $`Y(\tau, r) = r^{-1}\int_{\tau - r}^{\tau + r} F(l)\,dl`$ ($`Y_\tau = -w`$), integrating by parts cancels the initial cubic velocity $`-g^3/2`$ identically and yields the exact overlap integral
   ```math
   I(g) = \frac{1}{4}\int_0^\infty\!\!\int_0^\infty r^2 \lvert dw\rvert_m^2\,(dw\cdot dY)_m\,dr\,d\tau.
   ```
3. *(Explicit zero-charge family and nested-limit sign separation.)* Let $`\psi \ge 0`$ be smooth, even, nonzero, with $`\mathrm{supp}\,\psi \subset [-1, 1]`$. For $`R_0 > 8`$, define the compensated family
   ```math
   f_\lambda(l) = \psi(l) - \frac{\psi(l - 3) + \psi(l + 3)}{2\cos(3\lambda)}, \qquad e_\lambda(s) = \psi(s - R_0) - \frac{\cos(\lambda R_0)}{\cos(2\lambda R_0)}\psi(s - 2R_0) \;\; (s \ge 0),
   ```
   extended evenly to $`s < 0`$ (with denominators bounded from zero for small $`\lambda > 0`$ at fixed $`R_0`$). For the limiting profiles $`f=f_0`$ and $`e=e_0`$ at $`\lambda=0`$, the $`x_1^3 x_2`$ coefficient $`I_{31}`$ of $`I`$ satisfies $`I_{31} = -\frac{8}{3}\int_{-b}^b f(l) f'(l)^2\int_c^\infty e(s)(s - l)^{-3}\,ds\,dl + O(R_0^{-4})`$ and $`\lim_{R_0\to\infty} R_0^3 I_{31} = -\frac{7}{4}(\int\psi\psi'^2)(\int\psi) < 0`$. Setting $`D_\rho = [q(1, \rho) - q(1, -\rho)]/(2H)`$ and $`D^{31} = (8 D_1 - D_2)/6`$, the strictly ordered nested limit is
   ```math
   \lim_{R_0\to\infty} R_0^3 \lim_{T\to\infty} T^3 \lim_{\lambda\downarrow 0} \lambda^{-1} \lim_{\epsilon\downarrow 0} \epsilon^{-4} D^{31} = -7\left(\int \psi\psi'^2\right)\!\left(\int \psi\right) < 0.
   ```
   Consequently, choosing first $`R_0`$ sufficiently large, then small fixed $`\rho > 0`$, then sufficiently large finite $`T`$, there exist intervals of small $`\lambda > 0`$ and then small $`\epsilon > 0`$ where $`D_\rho < 0`$ in the exact full-PDE solution (while total charge excess vanishes identically).

*Proof sketch.* In $`T > r + d`$, $`-\mathbf{J}_3 = (K(1 + K\phi) + \chi^\sharp)/\sqrt{(1 + K\phi)^2 + \lvert\chi\rvert_m^2} + O_T(\epsilon^6)`$ ($`\chi = d\phi`$), whose $`O(\epsilon^4)`$ odd part is strictly linear in $`d\mathcal{O}h`$, giving $`P\mathcal{O}h = 0`$. For $`h_*`$, $`M^{ab} = \cos^2 u(\sqrt{1 + \lvert du\rvert_m^2}\,m^{ab} - u^a u^b/\sqrt{1 + \lvert du\rvert_m^2})`$ gives $`B = M_4 d(T - X) + M_2 dp_*`$; spherical averaging $`r\langle\mathrm{div}\,B\rangle = \partial_r(r\langle B^r\rangle) + \langle B^r\rangle`$ cancels $`b_T + b_r - 2 b_r = b_T - b_r = 2 F Z`$. In $`I(g)`$, substituting the radial Kirchhoff formula for $`Z(l)`$ and integrating $`Pz`$ by parts cancels $`-\frac{1}{4}\int r^2 Y(0, r) g^3\,dr`$ against $`\lvert dw\rvert_m^2 w^T\rvert_0 = g^3`$. Expanding $`I_{31}`$ in null variables $`(l, s)`$ and integrating $`\int_c^\infty E(s)(s - l)^{-4}\,ds = \frac{1}{3}\int_c^\infty e(s)(s - l)^{-3}\,ds`$ yields the asymptotic constant $`-\frac{7}{4}`$; multiplying by $`4`$ in $`\partial_T h_*`$ gives $`-7`$. $`\square`$

**Theorem 2.2 (Even Local Wave-Operator Forcing at Any Fixed Null Gradient).**
*Fix any $`0 < \lambda < 1`$ (without taking $`\lambda \downarrow 0`$) and any smooth even nonzero nested radial profiles $`F_1 = f, F_2 = e`$ with $`0 < b < c < d`$ (including the second-order invisible pair of Paper XCVII §8). Inside $`T > r + d`$, setting $`p_1 = p_{11}`$, $`p_2 = p_{22}`$, and $`B_{\mathrm{loc}} = -(K p_1)\nabla_m p_2 - (K p_2)\nabla_m p_1 - K(dp_1\cdot dp_2)`$, the single-launch-subtracted axial density satisfies*

```math
\begin{aligned}
P(\mathcal{B} h) &= \mathrm{div}_m B_{\mathrm{loc}} = -2 K^a\partial_a(dp_1\cdot dp_2), & [\epsilon^4]P\mathcal{B}(q/H) &= \partial_T(\mathrm{div}_m B_{\mathrm{loc}}) - P B_{\mathrm{loc}}^T, \\
[\epsilon^4]P\mathcal{B}(q/H)(T, 0) &= -\frac{100}{3}\lambda A_1 A_2 T^{-8} + O(T^{-10}) < 0, & A_i &= 2\lambda\int_{\mathbb{R}} F_i(l)^2\,dl > 0.
\end{aligned}
```

*For sufficiently large fixed $`T`$, $`P\mathcal{B}(q/H)(T, 0) < 0`$ holds in the exact full-PDE solution at sufficiently small $`\epsilon > 0`$, ruling out identical vanishing of $`\mathcal{B}(q/H)`$ on any open neighborhood of $`(T, 0)`$. This forcing is strictly even in each input (canceling from $`\mathcal{O}`$), does not violate exact Noether conservation $`\partial_\mu J_3^\mu = 0`$, and does not imply an autonomous local charge source.*

*Proof sketch.* Substituting the plane-section representation $`dp_i = \int_{S^2} a_n U_i(T - n\cdot R, n)\,d\Omega_n/(4\pi)`$ ($`a_n = d(T - n\cdot R)`$, $`U_i(y, n) = 2\lambda(1 - n_X)\int F_i(l)^2 (y + l)^{-3}\,dl`$) into $`B_{\mathrm{loc}}`$ with $`p = 1 - n_X`$, $`q' = 1 - n'_X`$, $`s = 1 - n\cdot n'`$ gives $`\partial_T\mathrm{div}_m B_{\mathrm{loc}} - P B_{\mathrm{loc}}^T = -2\lambda\langle s(p U_1'' U_2 + q' U_1 U_2'' - s U_1' U_2')\rangle`$. At $`R = 0`$, $`U_i = A_i p T^{-3} + O(T^{-5})`$ ($`U_i' = -3 A_i p T^{-4}`$, $`U_i'' = 12 A_i p T^{-5}`$), and exact spherical averages $`\langle s p q'(p + q')\rangle = 20/9`$, $`\langle s^2 p q'\rangle = 10/9`$ give $`-2\lambda A_1 A_2 T^{-8}(12\cdot\frac{20}{9} - 9\cdot\frac{10}{9}) = -\frac{100}{3}\lambda A_1 A_2 T^{-8}`$. $`\square`$

### 2.2 Tier II — Verified Numerical Certificates (Package 374 `raw/data.json`, Tables 1–2)

All `cone` past-cone checks (`n = 80`), all `local` sphere averages and finite-difference Richardson extrapolations (`n = 4, 8`), and the coarse `n = 24` `overlap` series are recomputed independently in pure Python stdlib; the fine `n = 48, 96, 144` `overlap` double quadratures are audited directly against `packet_374/raw/data.json`.

**Table 1 (Package 374 — Overlap Quadrature Convergence for $`n = 24, 48, 96, 144`$ and Separated $`R_0^3 I_{31}`$ Series at $`n = 144`$ ).**
*Initial-slice boundary cancellation `boundary 24` $`\le 2.862 \times 10^{-10}`$, `boundary 48` $`\le 3.199 \times 10^{-14}`$, `boundary 96` `0` (float64 exact), `boundary 144` $`\le 1.111 \times 10^{-16}`$; neutral cosine residual `neutral` $`\le 4.441 \times 10^{-16}`$; direct-vs.-weak source relative diff `source 24` $`\le 5.082 \times 10^{-2}`$, `source 48` $`\le 1.194 \times 10^{-4}`$, `source 96` $`\le 6.513 \times 10^{-9}`$, `source 144` $`\le 2.187 \times 10^{-12}`$; grid convergence `grid 24` $`\le 1.845 \times 10^{-5}`$, `grid 48` $`\le 1.489 \times 10^{-8}`$, `grid 96` $`\le 2.057 \times 10^{-13}`$, `grid 144` `0` (exact); asymptotic ratio at $`R_0 = 192`$ `asymptotic` $`\le 1.807 \times 10^{-4}`$.*

| Block / Grid or $`R_0`$ | Col 1 (Init. Free / $`R_0^3 I_{31}`$ Weak) | Col 2 (Init. Bdy / $`R_0^3 I_{31}`$ Direct) | Col 3 (Limit $`-\frac{7}{4} m s`$ / Neutral 1) | Col 4 (Max Source Rel. Diff / Neutral 2) |
|---|---:|---:|---:|---:|
| Grid `n=24` | `-0.081724695204` | `0.081724694918` | `-2.716834575` | `0.0508191` |
| Grid `n=48` | `-0.081724622681` | `0.081724622681` | `-2.71678422` | `0.000119303` |
| Grid `n=96` | `-0.081724622655` | `0.081724622655` | `-2.716784218` | `6.51209e-09` |
| Grid `n=144` | `-0.081724622655` | `0.081724622655` | `-2.716784218` | `2.18658e-12` |
| `R_0=12` (`n=144`) | `-2.87335312027` | `-2.87335312027` | `0` | `4.97819e-18` |
| `R_0=24` (`n=144`) | `-2.74976991252` | `-2.74976991252` | `0` | `2.10103e-17` |
| `R_0=48` (`n=144`) | `-2.72472486925` | `-2.72472486925` | `0` | `2.84909e-17` |
| `R_0=96` (`n=144`) | `-2.71875129963` | `-2.71875129963` | `-2.22045e-16` | `2.56551e-17` |
| `R_0=192` (`n=144`) | `-2.71727487389` | `-2.71727487389` | `2.22045e-16` | `3.59832e-17` |

**Table 2 (Package 374 — Local Wave-Operator Forcing $`T^8 P\mathcal{B}(q/H)`$ at $`n = 8`$ and Kirchhoff Past-Cone Null Cancellation at $`n = 80`$ ).**
*Angular moments: `s` error `0` (float64 exact; exact $`20/9`$), `s squared` $`\le 4.441 \times 10^{-16}`$ (exact $`10/9`$). Local finite-difference wave operator (`local[1]`): finest `step` ($`0.001 T`$) $`\le 3.075 \times 10^{-5}`$, Richardson `extrapolation` $`\le 2.479 \times 10^{-9}`$, $`T = 128`$ `local limit` vs. $`-50/3`$ $`\le 3.301 \times 10^{-3}`$. Kirchhoff past-cone balance (`cone`): null vector `(1, 1)` `cone 0` `0` (exact), radial `(1, 0)` `cone 1` $`\le 3.376 \times 10^{-11}`$, max `cone tail` over $`T \in \{8, 64, 512\}`$ (attained at $`T = 8`$) $`\le 7.477 \times 10^{-3}`$ (at $`T = 512`$, `cone tail 512` $`\le 1.810 \times 10^{-6}`$).*

| Block / $`T`$ | Col 1 (Step `0.004T` / Direct) | Col 2 (Step `0.002T` / Deriv.) | Col 3 (Step `0.001T` / Corr.) | Col 4 (Extrap. / Type) | Col 5 (Closed Form / Status) |
|---|---:|---:|---:|---:|---:|
| Local `T=8` | `-36.47844255` | `-36.49191051` | `-36.49527653` | `-36.49639853` | `-36.49639844` |
| Local `T=32` | `-17.55729044` | `-17.56221181` | `-17.56344191` | `-17.56385194` | `-17.56385191` |
| Local `T=128` | `-16.71555591` | `-16.72014085` | `-16.72128685` | `-16.72166886` | `-16.72166884` |
| Cone Null `T=8` | `0` | `-0.03799763012` | `0.03799763012` | `(1, 1)` | `exact cancel` |
| Cone Rad `T=8` | `-0.01899881506` | `-0.01899881506` | `0` | `(1, 0)` | `nonzero` |
| Cone Null `T=64` | `0` | `-0.0005893750526` | `0.0005893750526` | `(1, 1)` | `exact cancel` |
| Cone Rad `T=64` | `-0.0002946875263` | `-0.0002946875263` | `0` | `(1, 0)` | `nonzero` |
| Cone Null `T=512` | `0` | `-9.207935381e-06` | `9.207935381e-06` | `(1, 1)` | `exact cancel` |
| Cone Rad `T=512` | `-4.603967691e-06` | `-4.603967691e-06` | `0` | `(1, 0)` | `nonzero` |

---

<a id="p375"></a>
## 3. Package 375: Local Work-Transfer Reversal Without Interior Recovery and Causal Axial-Density Monotonicity

### 3.1 Tier I — Exact Continuum Theorems (Package 375 `WORK.md`, `RELEASE.md`, `TAIL.md`, `LATE.md`, `REPEAT.md`)

Retain the equatorial null-wave coordinates of §2.1 ($`V_b = a^2/(1 + a^2)`$, $`H = \sqrt{1 + a^2}`$, $`\lambda = a/H \in (0, 1)`$, $`T = t/H`$, $`R = (X, y, z) = (H(x - V_b t), y, z)`$, $`A = \lambda(T - X)`$, $`K = -\lambda L`$, $`P = \partial_T^2 - \Delta_R`$), with $`N = (\cos u\cos\theta, \cos u\sin\theta, \sin u)`$ inside the pole-free strip $`\lvert u\rvert < \pi/2`$. Subtracting the linear background derivative from $`\mathcal{L}_0`$ without altering the PDE gives $`\mathcal{L}_* = \mathcal{L}_0 - J_b^\nu \phi_\nu`$ ($`J_b = -K`$) and the exact conserved co-moving work current

```math
W^\mu = M^\mu u_T + (J^\mu - J_b^\mu)\phi_T - \delta^\mu_T \mathcal{L}_*, \qquad \partial_\mu W^\mu = 0, \qquad \int_{\mathbb{R}^3} W^T\,d^3R = H(\Delta E - V_b\Delta P_x) - \lambda\Delta Q_3,
```

where $`J^\mu = \partial\mathcal{L}_0/\partial\theta_\mu`$ and $`M^\mu = \partial\mathcal{L}_0/\partial u_\mu`$. Evaluating $`W^\mu`$ on the instantaneous normalized equatorial projection ($`u = du = 0`$, same $`\theta, d\theta`$) defines $`W_\parallel^\mu`$ and $`W_\perp^\mu = W^\mu - W_\parallel^\mu`$, with equatorial current $`J_e = -\eta^{-1} d\theta/\sqrt{1 + \lvert d\theta\rvert_\eta^2}`$ and exact operational exchange

```math
\partial_\mu W_\perp^\mu = S, \qquad \partial_\mu W_\parallel^\mu = -S, \qquad S = -\phi_T\,\partial_\mu J_e^\mu, \qquad \frac{d}{dT}\int_B W_\perp^T\,d^3R = \int_B S\,d^3R - \int_{\partial B} (\mathbf{W}_\perp\cdot n - v_n W_\perp^T)\,dA.
```

As an independent operational control sharing the same quadratic part, set $`W_0 = (\frac{1}{2}(u_T^2 + \lvert\nabla_R u\rvert^2), -u_T\nabla_R u)`$ with $`\partial_\mu W_0^\mu = u_T P u = S_0`$. Launch fixed-longitude-velocity radial data on $`T = 0`$: $`u = \phi = \phi_T = 0`$, $`u_T = \epsilon g(r)`$ ($`0 < \epsilon\lVert g\rVert_\infty < 1`$, smooth compact support $`r \le d`$, $`g(r) = -2F'(r)/r`$ with smooth even $`F \ge 0`$, $`F \not\equiv 0`$). Then $`D\rvert_0 = 1 - \epsilon^2 g^2`$, $`W_\parallel\rvert_0 = 0`$, $`W_\perp^T\rvert_0 = D^{-1/2} - 1`$, $`\Delta J_3^t\rvert_0 = a(D^{-1/2} - 1) \neq 0`$, and total initial work is $`\mathcal{W} = \frac{1}{2}\epsilon^2\int g^2\,d^3R + O(\epsilon^4) > 0`$.

**Theorem 3.1 (Early-to-Late Exchange Sign Reversal, Asymptotic Operational Ratio $`4/3`$, and Net Interior Energy Loss).**

1. *(Early outward transfer vs. canonical-start sign flip.)* On the fixed-velocity start at any fixed $`\lambda > 0`$, expanding $`u = \epsilon w + \epsilon^3 z + \cdots`$, $`\phi = \epsilon^2 p + \epsilon^4 h + \cdots`$ ($`Pw = 0`$, $`Pp = \lambda L(w^2)`$, $`(p, p_T)_0 = (0, 0)`$) gives $`[\epsilon^4]S = -\lambda p_T L(w^2) = -2\lambda^2 T^3 g^4 + O(T^4)`$, so $`\int_{\mathbb{R}^3} S < 0`$ at small fixed $`T > 0`$ and small $`\epsilon > 0`$ (transverse work flows into the equatorial projection). By contrast, reverting to the canonical-momentum start of Paper XCVII §8 ($`p_T(0) = -\lambda g^2/2`$) yields $`W_\parallel^T\rvert_0 = \frac{1}{8}\epsilon^4\lambda^2 g^4 + O(\epsilon^6)`$ and flips the early exchange sign to $`[\epsilon^4]S = +\lambda^2 T g^4 + O(T^2)`$, while leaving all late interior leading laws below unchanged.
2. *(Exterior $`O(\epsilon^6)`$ transverse arrival and genuine $`O(\epsilon^8)`$ local back-transfer.)* Inside the post-front interior $`T > r + d`$ (at any fixed $`\lambda \in (0, 1)`$), $`w = 0`$, $`Pz = 0`$, $`Pp = 0`$, $`W_\perp^T = \frac{1}{2}\epsilon^6(z_T^2 + \lvert\nabla z\rvert^2) + O_T(\epsilon^8)`$ has zero $`O(\epsilon^6)`$ exchange (the $`O(\epsilon^6)`$ transverse signal arrives from the exterior past cone and persists even at $`\lambda = 0`$ where $`S \equiv 0`$). Genuine local back-transfer begins at $`O(\epsilon^8)`$:
   ```math
   [\epsilon^8]S = p_T K(z^2) = -\lambda p_T L(z^2), \qquad [\epsilon^8]S_0 = z_T\bigl(2 z K p - 2\,dp\cdot d(K z)\bigr).
   ```
   Defining $`B = 2\int F^2\,dl > 0`$ and $`C = 16\int F (F')^2\,dl > 0`$ and writing $`\langle Q\rangle_{i, j} = \lim_{\lambda\downarrow 0}\lambda^{-j}[\epsilon^i]Q`$, uniformly on any fixed bounded ball $`B_{\mathrm{win}} \subset \mathbb{R}^3`$ at large $`T`$:
   ```math
   \begin{aligned}
   \langle W_\parallel^T\rangle_{4,2} &= \frac{5}{9} B^2 T^{-6} + O(T^{-7}), & \langle W_\perp^T\rangle_{6,0} &= 8 C^2 T^{-10} + O(T^{-11}), & \langle\partial_T W_\perp^T\rangle_{6,0} &= -80 C^2 T^{-11} + O(T^{-12}), \\
   \langle S\rangle_{8,2} &= 8 B C^2 T^{-12} + O(T^{-13}), & \langle S_0\rangle_{8,2} &= \frac{32}{3} B C^2 T^{-12} + O(T^{-13}),
   \end{aligned}
   ```
   establishing an operational coefficient ratio $`\langle S_0\rangle_{8,2}/\langle S\rangle_{8,2} = 4/3 + O(T^{-1})`$ with identical positive sign. Consequently, for any fixed ball $`B_{\mathrm{win}}`$ meeting $`\mathrm{supp}\,g`$, choosing first a sufficiently large finite window $`[T_1, 2T_1]`$, then sufficiently small $`\lambda > 0`$, and then sufficiently small $`\epsilon > 0`$, one obtains simultaneously on the exact full-PDE solution
   ```math
   \int_{B_{\mathrm{win}}} S > 0, \qquad \int_{B_{\mathrm{win}}} S_0 > 0, \qquad \frac{d}{dT}\int_{B_{\mathrm{win}}} W_\perp^T < 0,
   ```
   so genuine local back-transfer coexists with net transverse-work loss because the outward surface flux ($`O(\epsilon^6 T^{-11})`$) dominates the interior replenishment ($`O(\epsilon^8 \lambda^2 T^{-12})`$).

*Proof sketch.* Expanding $`(J - J_e)^\mu = \epsilon^6[-K^\mu(\frac{1}{2}\lvert dz\rvert_m^2 - z^2) + z^\mu K z] + O_T(\epsilon^8)`$ and taking the divergence with $`Pz = 0`$ gives $`[\epsilon^8]S = -\lambda p_T L(z^2)`$. At $`\lambda = 0`$, $`z_0(T, 0) = -16\int F(F')^2(T - l)^{-4}\,dl + \frac{128}{3}\int F^3(T - l)^{-6}\,dl = -C T^{-4} + O(T^{-6})`$ and $`z_0(T, r) = \frac{1}{2}\int_{-1}^1 z_0(T + \nu r, 0)\,d\nu`$; meanwhile the Radon representation gives $`(p_{*,T}, \partial_X p_*) = (1, \frac{1}{3}) B T^{-3} + O(T^{-5})`$, $`L p_* = \frac{4}{3} B T^{-3} + O(T^{-5})`$. Substituting into $`W_\parallel^T, W_\perp^T, S, S_0`$ produces the five asymptotic constants; high-order $`H^j`$ ($`j \ge 6`$) energy bounds justify the ordered small $`\epsilon`$ transfer on $`[T_1, 2T_1]`$. $`\square`$

**Theorem 3.2 (Causal Axial-Density Monotonicity, Line-Integral Obstruction, and Vanishing Interior Work Fraction).**
*Fix any $`\lambda \in (0, 1)`$ (not necessarily small) and any smooth compact radial launch (either fixed-velocity or canonical-momentum) with $`F \not\equiv 0`$.*

1. *(Strict causal monotonicity of $`J_3^T`$.)* For every vector $`v \in \mathbb{R}^3`$ with $`\lvert v\rvert \le 1`$ and directional derivative $`D_v = \partial_T + v\cdot\nabla_R`$, inside $`T > r + d`$ the leading axial density obeys $`D_v p_T \le -4\lambda(\int F^2)/(T + r + d)^4 < 0`$. Using the $`C^2`$ control bounds $`\lVert u - \epsilon w\rVert_{C^2} \le C\epsilon^3\tau^2`$, $`\lVert\phi - \epsilon^2 p\rVert_{C^2} \le C\epsilon^4\tau^3`$, $`\lVert\phi\rVert_{C^2} \le C\epsilon^2\tau`$ ($`\tau = 1 + T`$) on $`T \le c_*/\epsilon`$, there exists $`\delta_* > 0`$ such that throughout the growing horizon
   ```math
   T > r + d, \qquad \epsilon^2(1 + T)^7 \le \delta_*,
   ```
   the exact solution satisfies $`D_v J_3^T < 0`$ and $`J_3^T > \lambda`$ along every causal worldline (including variable velocities with $`\lvert v(T)\rvert \le 1`$). Hence exact full-state recurrence in any fixed-shape window moving at $`\lvert v\rvert \le 1`$ inside this horizon is excluded (even modulo constant internal axial rotations).
2. *(Null-ray exchange identity and vanishing work shares.)* Along any integral curve of $`L`$, $`\int_{T_1}^{T_2}[\epsilon^8]S\,dT = -\lambda[p_T z^2]_{T_1}^{T_2} + \lambda\int_{T_1}^{T_2}(L p_T) z^2\,dT`$, which is strictly negative whenever $`z`$ vanishes at both endpoints and is not identically zero between them (since $`L p_T < 0`$). Furthermore, on every bounded region $`B_{\mathrm{win}}`$ inside $`T > r + d`$, $`\epsilon^2\tau^7 \le \delta_*`$,
   ```math
   \int_{B_{\mathrm{win}}} \lvert W_\perp^T\rvert\,d^3R \le C\lvert B_{\mathrm{win}}\rvert\epsilon^6\tau^4, \qquad \int_{B_{\mathrm{win}}} \lvert W_\parallel^T\rvert\,d^3R \le C\lvert B_{\mathrm{win}}\rvert\epsilon^4\tau^2,
   ```
   so both interior work fractions relative to initial work $`\mathcal{W} \asymp \epsilon^2`$ vanish uniformly as $`\epsilon \to 0`$ throughout this horizon. $`\square`$

### 3.2 Tier II — Verified Numerical Certificates (Package 375 `raw/data.json`, Tables 3–4)

All `6` exact `release` `4×4` states, all `8` complex-step `jets` states and Richardson extrapolations, and the coarse `n = 24, 48` `tail` quadratures are recomputed independently in pure Python stdlib; the fine `n = 96, 144` `tail` quadratures are audited directly against `packet_375/raw/data.json`.

**Table 3 (Package 375 — Exact Initial-Slice Release States and Radial Tail Convergence for $`n = 24, 48, 96, 144`$ ).**
*Initial-slice `release` (`6` `(a, u)` states): `D` $`\le 2.221 \times 10^{-15}`$, `release` $`\le 2.887 \times 10^{-15}`$, `combination` $`\le 2.162 \times 10^{-15}`$, `canonical charge` $`\le 8.882 \times 10^{-16}`$, `canonical energy` $`\le 4.719 \times 10^{-16}`$. Complex-step `jets` (`8` states at $`\lambda \in \{0.3, 0.7\}, \epsilon \in \{0.2, 0.1, 0.05, 0.025\}`$): `div work` $`\le 8.674 \times 10^{-19}`$, `div J` $`\le 2.603 \times 10^{-18}`$, `exchange` $`\le 1.276 \times 10^{-18}`$, `wave law` $`\le 2.965 \times 10^{-21}`$, Richardson `extrapolation 0` $`\le 9.913 \times 10^{-6}`$, `extrapolation 1` $`\le 1.300 \times 10^{-6}`$. Tail moments: `B control` $`\le 8.214 \times 10^{-8}`$, `C control` $`\le 1.768 \times 10^{-5}`$, `line` identity $`\le 8.882 \times 10^{-16}`$, `radial 24` $`\le 2.709 \times 10^{-5}`$, `radial 48` $`\le 2.554 \times 10^{-10}`$, `radial 96` $`\le 1.255 \times 10^{-13}`$, `radial 144` $`\le 2.598 \times 10^{-14}`$.*

| Block / Case | Col 1 ($`D`$ / $`B`$) | Col 2 ($`W^T`$ / $`C`$) | Col 3 ($`\Delta T^{00}`$ / Max Radial Diff) | Col 4 ($`E_{\mathrm{can}}`$ / Line Integral) | Col 5 ($`W_{\parallel,\mathrm{can}}^T`$) |
|---|---:|---:|---:|---:|---:|
| Rel `a=0.25, u=0.1` | `0.99` | `0.005037815259` | `0.005352678713` | `0.004988290334` | `7.246077882e-07` |
| Rel `a=0.25, u=0.45` | `0.7975` | `0.1197850219` | `0.1272715858` | `0.09683709507` | `0.000229334666` |
| Rel `a=1, u=0.1` | `0.99` | `0.005037815259` | `0.01007563052` | `0.004993765576` | `6.17267764e-06` |
| Rel `a=1, u=0.45` | `0.7975` | `0.1197850219` | `0.2395700438` | `0.09880918618` | `0.002027726963` |
| Rel `a=2, u=0.1` | `0.99` | `0.005037815259` | `0.0251890763` | `0.004997502497` | `9.891052551e-06` |
| Rel `a=2, u=0.45` | `0.7975` | `0.1197850219` | `0.5989251096` | `0.1002450921` | `0.003337160495` |
| Tail `n=24` | `1.966761787` | `20.58132604` | `2.70806e-05` | `-0.0002579845452` | `—` |
| Tail `n=48` | `1.966761626` | `20.58096227` | `2.55375e-10` | `-0.0002579845195` | `—` |
| Tail `n=96` | `1.966761626` | `20.58096227` | `1.25455e-13` | `-0.0002579845195` | `—` |
| Tail `n=144` | `1.966761626` | `20.58096227` | `2.59792e-14` | `-0.0002579845195` | `—` |

**Table 4 (Package 375 — Normalized Late-Time Work & Exchange Asymptotics and Unit-Ball $`\epsilon^6 \lambda^0`$ Boundary Balance at $`n = 144`$ ).**
*Normalized rows approach exact limits `(5/9, 8, -80, 8, 32/3)` at $`T = 64`$ within `approach 0` $`\le 3.368 \times 10^{-4}`$, `approach 1` $`\le 1.309 \times 10^{-3}`$, `approach 2` $`\le 1.570 \times 10^{-3}`$, `approach 3` $`\le 1.259 \times 10^{-3}`$, `approach 4` $`\le 4.520 \times 10^{-3}`$. Algebraic checks across all grids: `longitudinal` ($`3\partial_X p_*/p_{*,T} - 1`$) $`\le 2.221 \times 10^{-16}`$, `S` `0` (float64 exact), `S0` `0` (float64 exact), monotonicity `ratio` `0` (float64 exact), unit-ball volume-vs.-surface `sphere` balance $`\le 1.777 \times 10^{-15}`$ (without factor $`4\pi`$; outward surface flux cancels volume loss exactly).*

| $`T`$ | $`T^6\langle W_\parallel^T\rangle / B^2`$ | $`T^{10}\langle W_\perp^T\rangle / C^2`$ | $`T^{11}\langle\partial_T W_\perp^T\rangle / C^2`$ | $`T^{12}\langle S\rangle / (B C^2)`$ | $`T^{12}\langle S_0\rangle / (B C^2)`$ | Ball $`\dot{E}_{\perp}`$ | Ball Outward Flux |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `4` | `0.606589492` | `11.2177879` | `-119.843924` | `11.0850179` | `28.6941906` | `-0.008070010212` | `0.008070010212` |
| `8` | `0.567715698` | `8.69983666` | `-88.4611667` | `8.67274012` | `14.0476551` | `-1.689999935e-06` | `1.689999935e-06` |
| `16` | `0.558560116` | `8.16918123` | `-82.033935` | `8.16273784` | `11.4548689` | `-6.827585483e-10` | `6.827585483e-10` |
| `32` | `0.556304507` | `8.04194488` | `-80.5035707` | `8.040354` | `10.8603293` | `-3.183378433e-13` | `3.183378433e-13` |
| `64` | `0.555742657` | `8.01046448` | `-80.1255882` | `8.010068` | `10.7148732` | `-1.536659917e-16` | `1.536659917e-16` |

---

<a id="p376"></a>
## 4. Package 376: Free Outgoing Radial Shells, Exterior Cubic Reentry, and Arbitrary Finite Sign Alternation

### 4.1 Tier I — Exact Continuum Theorems (Package 376 `OUT.md`, `CONE.md`, `SIGN.md`, `CONTROL.md`, `MANY.md`)

On quiet flat vacuum in $`\mathbb{R}^3`$, restrict to the exact reflection-invariant great-circle radial class $`N = (\cos u, \sin u, 0)`$, $`u = u(t, r)`$ ($`r = \lvert\mathbf{x}\rvert`$), governed by

```math
D = 1 + u_r^2 - u_t^2 > 0, \qquad \partial_t\!\left(\frac{u_t}{\sqrt{D}}\right) - \frac{1}{r^2}\partial_r\!\left(\frac{r^2 u_r}{\sqrt{D}}\right) = 0, \qquad e = \frac{1 + u_r^2}{\sqrt{D}} - 1, \qquad S = -\frac{u_t u_r}{\sqrt{D}},
```

with fixed-ball energy $`E_R(t) = 4\pi\int_0^R e\,r^2\,dr`$ and exact balance $`\dot{E}_R = -4\pi R^2 S(t, R)`$ (no boundary condition on $`r = R`$, no second polarization inside the great circle). Given smooth compactly supported $`F \not\equiv 0`$ on $`(a, b) \subset (0, R)`$, consider two outgoing initial slices (plus arbitrary smooth compact $`O(\epsilon^3)`$ perturbations in $`(a, b)`$ with bounded higher Sobolev norms): (i) free-wave outgoing $`u(0, r) = \epsilon F(r)/r`$, $`u_t(0, r) = -\epsilon F'(r)/r`$ (so $`(\partial_t + \partial_r)(ru) = 0`$ identically and $`w(t, r) = F(r - t)/r`$), or (ii) exact nonlinear characteristic transport $`(\partial_t + c_+\partial_r)(ru) = 0`$ on $`t = 0`$, realized by $`u_t(0, r) = -\epsilon F'(r)/(r\sqrt{1 + \epsilon^2 F(r)^2/r^4})`$. Total initial energy is $`E_\infty = 4\pi\epsilon^2\int (F')^2\,dr + O(\epsilon^4)`$, and $`E_R(2R) = O(\epsilon^6)`$ after the linear front exits. Note that $`4 r^2\sqrt{D}\,S = [(\partial_t - \partial_r)(ru) + u]^2 - [(\partial_t + \partial_r)(ru) - u]^2`$ contains geometric $`u/r`$ terms, so incoming amplitude $`(\partial_t + \partial_r)(ru) \neq 0`$ alone does not imply $`\dot{E}_R > 0`$.

**Theorem 4.1 (Unavoidable Exterior Cubic Return, Single-Sign Outflow Obstruction, and Two-Shell Energy Reentry).**

1. *(Exterior origin and non-vanishing of the cubic return signal.)* Expanding $`u = \epsilon w + \epsilon^3 z + \cdots`$, the cubic term obeys $`P z = -w^\mu w^\nu w_{\mu\nu}`$. For $`t > 3R + b`$ and $`\lvert\mathbf{x}\rvert \le R`$, every source point $`(\tau, \mathbf{y})`$ on the past light cone satisfies $`\rho = \lvert\mathbf{y}\rvert \ge (t - \lvert\mathbf{x}\rvert + s)/2 > R`$ and $`\tau \ge (t - \lvert\mathbf{x}\rvert - s)/2 > R - b`$, i.e., **strictly outside $`B_R`$ after full linear exit**. The centre profile $`Z(t) = z(t, 0)`$ ($`t > b`$) is real-analytic and given by
   ```math
   Z(t) = -16\int \frac{F(F')^2}{(t + s)^4}\,ds + \frac{128}{3}\int \frac{F^3}{(t + s)^6}\,ds = \int \frac{G(s)}{(t + s)^4}\,ds, \qquad G = \frac{16}{5} F(2 F F'' - F'^2),
   ```
   and inside $`t > r + b`$, $`z(t, r) = \frac{1}{2}\int_{-1}^1 Z(t + \nu r)\,d\nu`$, $`z_t = \frac{1}{2}\int_{-1}^1 Z'(t + \nu r)\,d\nu`$, $`z_r = \frac{r}{4}\int_{-1}^1 (1 - \nu^2) Z''(t + \nu r)\,d\nu`$. For every smooth compact $`F \not\equiv 0`$, $`Z(t) \not\equiv 0`$ on any open late interval (otherwise $`G \equiv 0`$ would force $`\sqrt{\lvert F\rvert}`$ to be affine on every support component while vanishing at both endpoints), so $`Z(t) \sim C_* t^{-m}`$ for a finite integer $`m \ge 4`$, $`C_* \neq 0`$, enforcing eventual late outflow on $`r = R`$ for every fixed $`F`$ under $`\epsilon^2(1 + t)^{m + 4} \to 0`$.
2. *(Single-sign outflow obstruction.)* Whenever $`F \ge 0`$ (or $`F \le 0`$) and $`F \not\equiv 0`$ on $`(a, b)`$, put $`x=h+s`$, $`h>b`$, $`I_p=\int |F|(F')^2 x^{-p}\,ds`$ and $`J_p=\int |F|^3 x^{-p-2}\,ds`$. The logarithmic Poincaré inequality $`I_p \ge [(p + 1)^2/9 + 4\pi^2/(9\ell^2)] J_p`$ ($`\ell = \log((h + b)/(h + a)) < \log 2`$ for $`h > b`$) yields $`Z < 0`$, $`Z' > 0`$, $`Z'' < 0`$ (or reversed signs for $`F \le 0`$). Thus for $`t > R + b`$, despite nonzero incoming amplitude $`Z(t + R) \neq 0`$, $`z_t z_r < 0`$ on $`r = R`$ and net energy flux is strictly **outward** on every fixed compact interval at sufficiently small $`\epsilon`$.
3. *(Genuine full-PDE energy reentry from two opposite-sign shells.)* Fix a nonzero smooth hump $`f \ge 0`$ and disjoint translates $`r_1 < r_2`$ ($`h = r_2 - r_1 > 0`$) inside $`(a, b) \subset (0, R)`$, and set $`F_\delta(s) = (1 - \delta)^{1/3} f(s - r_1) - f(s - r_2)`$ ($`0 < \delta < 1`$, $`C = 16\int f(f')^2 > 0`$, $`\xi = \delta t/h`$). Because the linear supports never intersect, cubic sources add linearly and interference occurs purely between returning tails:
   ```math
   [\epsilon^6]\dot{E}_R = 4\pi R^2 z_t(t, R) z_r(t, R) = \frac{320\pi}{3} C^2 R^3 t^{-11}\delta^2\bigl[(5/\xi - 1)(1 - 6/\xi) + O(\delta)\bigr],
   ```
   giving outflow on compact subintervals of $`0 < \xi < 5`$ and $`\xi > 6`$, and strict **inflow** on every closed subinterval of $`5 < \xi < 6`$. Using the full-PDE $`H^{10}`$ energy estimates $`E_{j - 2}(u - \epsilon w - \epsilon^3 z) \le C\epsilon^5(1 + t)^2`$ on $`0 \le t \le c_*/\epsilon^2`$, in the joint limit $`\delta \downarrow 0`$, $`\epsilon^2/\delta^9 \to 0`$, the exact full-PDE solution satisfies $`\dot{E}_R > 0`$ on every closed subinterval of $`5 < \xi < 6`$, with $`E_R / (\epsilon^6\delta^{12}) \to \frac{32\pi C^2 R^3}{3 h^{10}}(5/\xi - 1)^2/\xi^{10}`$ for fixed $`\xi \neq 5`$ (vs. $`E_R \asymp \epsilon^6\delta^{14}`$ at $`\xi = 5`$, so $`E_R(\xi = 6)/E_R(\xi = 5) \asymp \delta^{-2}`$ while the returned fraction of $`E_\infty`$ is $`O(\epsilon^4\delta^{12}) \to 0`$).

*Proof sketch.* Integration by parts on the past cone $`\rho = (t + s)/2`$ transforms $`P z`$ into $`Z(t)`$. For $`F \ge 0`$, substituting $`y = \log(h + s)`$ and $`U = F^{3/2} e^{-(p + 1)y/2}`$ gives $`I_p = \frac{4}{9}\int(U_y + \frac{p+1}{2} U)^2\,dy`$ and the Poincaré lower bound exceeds $`8/3, 4, 28/5`$ for $`p = 4, 5, 6`$. For $`F_\delta`$, the leading $`t^{-4}`$ coefficient cancels down to $`C\delta`$, balancing the $`-4 C h t^{-5}`$ shift term at $`\xi = 4, 5, 6`$ for $`Z, z_t, z_r`$. For the full PDE, $`g^{\mu\nu} - \eta^{\mu\nu} = O(\lvert\partial u\rvert^2)`$ gives $`\mathcal{E}_j' \le C\mathcal{E}_j^3`$ on $`t \le c_*/\epsilon^2`$ and remainder $`O(\epsilon^5 t^2) = o(\epsilon^3\delta^7)`$ whenever $`\epsilon^2/\delta^9 \to 0`$. $`\square`$

**Theorem 4.2 (Arbitrary Finite Prescribed Sequences of Flux Sign Reversals Without Boundary Data).**
*For any nonempty open interval $`I \subset (a, b)`$, any integer $`n \ge 1`$, any $`n`$ times $`t_1 < \cdots < t_n`$ with $`t_1 > 3R + b`$ and $`t_{i + 1} - t_i > 2R`$, and any prescribed nonzero sign sequence $`(\sigma_1, \dots, \sigma_n) \in \{\pm 1\}^n`$, there exists a single smooth compact outgoing profile $`F_\sigma`$ supported in $`I`$ and a threshold $`\epsilon_0 > 0`$ such that for all $`0 < \epsilon < \epsilon_0`$ the exact full-PDE solution satisfies $`\mathrm{sgn}\,\dot{E}_R(t_i) = \sigma_i`$ on open intervals around every $`t_i`$ (with zero free incoming wave on $`t = 0`$ and no boundary forcing on $`r = R`$). This achieves prescribed finite alternation by profile preparation rather than autonomous cycling: for every fixed profile, the leading late cubic flux eventually turns outward.*

*Proof sketch.* For the kernel $`k(t, R; s) = [(t + s - R)^{-3} - (t + s + R)^{-3}]/(6R)`$, the $`2n`$ rational functions $`\partial_t k(t_i, R; s)`$, $`\partial_R k(t_i, R; s)`$ have disjoint pole pairs $`-t_i \pm R`$ with opposite vs. equal leading coefficients at the fourth-order poles, hence are linearly independent on $`I`$. Choosing $`2n`$ nodes $`s_j \in I`$ with invertible evaluation matrix yields real weights $`a_j`$ matching target pairs $`(z_t, z_r)`$; smoothing with an even bump centred at zero via $`F_\sigma(s) = \sum_j (-a_j\sigma/C)^{1/3} f((s - s_j)/\sigma)`$ gives $`O(\sigma^2)`$ error from the $`(t + s)^{-6}`$ term, and small $`\epsilon`$ control transfers strict signs to exact $`\dot{E}_R`$. $`\square`$

### 4.2 Tier II — Verified Numerical Certificates (Package 376 `raw/data.json`, Tables 5–6)

All `12` exact `starts` states, the complete `many` linear system and `n = 96` Gauss–Legendre `trials`, and the coarse `n = 24` `study` block are recomputed independently in pure Python stdlib; the fine `n = 48, 96, 144` `study` blocks are audited directly against `packet_376/raw/data.json`.

**Table 5 (Package 376 — Outgoing-Shell Quadrature Convergence for $`n = 24, 48, 96, 144`$ and Two-Shell Energy Reentry at $`R = 3, n = 144`$ ).**
*Initial `starts` (`12` states at $`r \in \{0.81, 0.95, 0.98, 1, 1.02, 1.22\}`$, both modes; negative initial flux verified at $`r = 0.98`$): `D` `0` (float64 exact), `transport` $`\le 1.388 \times 10^{-17}`$, `characteristic` $`\le 3.331 \times 10^{-16}`$, `stress` $`\le 2.776 \times 10^{-17}`$, `radial` $`\le 3.071 \times 10^{-16}`$. Study convergence: `C` $`\le 1.768 \times 10^{-5}`$, `energy` $`\le 4.248 \times 10^{-6}`$, `source 24` $`\le 2.134 \times 10^{-5}`$, `source 48` $`\le 2.572 \times 10^{-10}`$, `source 96` $`\le 1.358 \times 10^{-11}`$, `source 144` $`\le 1.949 \times 10^{-12}`$, `moments 144` $`\le 2.221 \times 10^{-16}`$, `derivatives 144` $`\le 1.618 \times 10^{-6}`$, `rate` `0` (float64 exact), `boundary` $`\le 2.294 \times 10^{-13}`$, `late work` (at $`\delta = 0.0025`$) $`\le 1.248 \times 10^{-2}`$.*

| Block / Grid or $`\delta`$ | Col 1 ($`C`$ / $`E_R(\xi=5)`$) | Col 2 ($`E_\infty/\epsilon^2`$ / $`E_R(\xi=6)`$) | Col 3 (Max Source Diff / $`E_6 / E_5`$) | Col 4 (Inflow Integral) | Col 5 ($`E_R(\xi=6)/\delta^{12}`$) |
|---|---:|---:|---:|---:|---:|
| Grid `n=24` | `82.32530416` | `152.1259149` | `2.13379e-05` | `—` | `—` |
| Grid `n=48` | `82.32384909` | `152.1265621` | `2.57108e-10` | `—` | `—` |
| Grid `n=96` | `82.32384906` | `152.126561` | `1.35771e-11` | `—` | `—` |
| Grid `n=144` | `82.32384906` | `152.126561` | `1.94855e-12` | `—` | `—` |
| `delta=0.04` | `9.3019534e-21` | `5.6404838e-20` | `6.0637627` | `4.7102884e-20` | `0.00336199032` |
| `delta=0.02` | `6.2166103e-25` | `1.2673627e-23` | `20.386716` | `1.2051966e-23` | `0.00309414721` |
| `delta=0.01` | `3.9756122e-29` | `2.9566861e-27` | `74.370585` | `2.91693e-27` | `0.00295668608` |
| `delta=0.005` | `2.484644e-33` | `7.0485739e-31` | `283.68546` | `7.0237274e-31` | `0.00288709585` |
| `delta=0.0025` | `1.5346905e-37` | `1.6999784e-34` | `1107.7011` | `1.6984437e-34` | `0.0028520905` |

**Table 6 (Package 376 — Scaled Growth Rate $`\dot{E}_R/(\epsilon^6\delta^{13})`$ at $`n = 144`$ and Two-Time Prescribed Alternation at $`t = 13, 21`$ ).**
*Prescribed alternation (`many`, nodes $`s_j \in \{0.32, 1.04, 1.86, 2.64\}`$, target $`(1, 1, 1, -1)`$): condition number `778754.3227`, max $`\lvert a_j\rvert = 2.616913312 \times 10^{10}`$, linear `solve` $`\le 2.183 \times 10^{-11}`$, `residual` $`\le 2.911 \times 10^{-11}`$, `narrowest` ($`\sigma = 0.001`$) $`\le 2.368 \times 10^{-6}`$.*

| Block / $`\delta`$ or $`\sigma`$ | Col 1 ($`\xi=4`$ / $`z_t(13)`$) | Col 2 ($`\xi=5`$ / $`z_r(13)`$) | Col 3 ($`\xi=5.5`$ / $`z_t(21)`$) | Col 4 ($`\xi=6`$ / $`z_r(21)`$) | Col 5 ($`\xi=7`$) |
|---|---:|---:|---:|---:|---:|
| Rate `delta=0.04` | `-1.17559` | `0.00552594` | `0.00268975` | `-0.000850282` | `-0.001444` |
| Rate `delta=0.02` | `-1.46448` | `0.00333835` | `0.00322794` | `-0.000424751` | `-0.00135727` |
| Rate `delta=0.01` | `-1.63551` | `0.00183204` | `0.00345152` | `-0.000211952` | `-0.00131213` |
| Rate `delta=0.005` | `-1.72869` | `0.000959391` | `0.00354963` | `-0.000105823` | `-0.0012891` |
| Rate `delta=0.0025` | `-1.77735` | `0.000490889` | `0.00359495` | `-5.28668e-05` | `-0.00127747` |
| Alt `sigma=0.1` | `1.02368986` | `0.978694482` | `1.00017133` | `-0.99999214` | `—` |
| Alt `sigma=0.03` | `1.00213077` | `0.998083516` | `1.00001542` | `-0.999999293` | `—` |
| Alt `sigma=0.01` | `1.00023674` | `0.999787067` | `1.00000171` | `-0.999999921` | `—` |
| Alt `sigma=0.003` | `1.00002131` | `0.999980836` | `1.00000015` | `-0.999999993` | `—` |
| Alt `sigma=0.001` | `1.00000237` | `0.999997871` | `1.00000002` | `-0.999999999` | `—` |

---

<a id="p377"></a>
## 5. Package 377: Pointwise Outflow Rank Obstruction, Single Turning-Shell $`t^{-3}`$ Reentry, and Exact Budget Matching

### 5.1 Tier I — Exact Continuum Theorems (Package 377 `EXIT.md`, `RETURN.md`, `ONE.md`, `BUDGET.md`)

On quiet vacuum $`N_0 \in S^2`$, consider smooth radial maps in normal coordinates $`U = \log_{N_0} N \in T_{N_0} S^2`$ ($`\lvert U\rvert < \pi`$) with compact support in $`(a, b) \subset (0, R)`$, writing $`X = N_t`$, $`Y = N_r`$, $`D = (1 - \lvert X\rvert^2)(1 + \lvert Y\rvert^2) + (X\cdot Y)^2`$, $`e = (1 + \lvert Y\rvert^2)/\sqrt{D} - 1`$, $`S = -X\cdot Y/\sqrt{D}`$, and $`\dot{E}_R = -4\pi R^2 S(t, R)`$. Define the two radial outgoing start rules

```math
U(0, r) = \epsilon F(r)/r, \qquad U_t(0, r) = -c\,\epsilon F'(r)/r, \qquad c = 1 \quad\text{or}\quad c = (1 + \lvert U\rvert^2/r^2)^{-1/2},
```

where $`c = 1`$ annihilates the free incoming wave $`(\partial_t + \partial_r)(rU) = 0`$ and $`c = (1 + \lvert U\rvert^2/r^2)^{-1/2}`$ enforces exact nonlinear characteristic transport $`(\partial_t + c\partial_r)(rU) = 0`$ along the outgoing cone $`-1 + c^2 + \lvert X + c Y\rvert^2 = 0`$. Simultaneously requiring both rules forces $`F' = 0`$ wherever $`F \neq 0`$, admitting only $`F \equiv 0`$.

**Theorem 5.1 (Pointwise Radial Outflow Rank-Two Obstruction and Vector Cubic $`t^{-3}`$ Return Kernel).**

1. *(Necessity of rank 2 and local axial charge for pointwise $`S \ge 0`$.)* On any open set where $`F = f_*(\cos\theta, \sin\theta)`$ with $`f_* > 0`$, setting $`L = f_*'/f_*`$ and $`\rho = \epsilon f_*/r`$ ($`\epsilon > 0`$), the exact spherical metric yields
   ```math
   \frac{\sqrt{D}\,S}{c\rho^2} = L\!\left(L - \frac{1}{r}\right) + \mathrm{sinc}^2(\rho)\,(\theta')^2 = \left(L - \frac{1}{2r}\right)^2 + \mathrm{sinc}^2(\rho)\,(\theta')^2 - \frac{1}{4r^2}.
   ```
   At every positive maximum of $`f_*/\sqrt{r}`$, $`L = 1/(2r)`$; consequently, enforcing $`S \ge 0`$ everywhere in $`(a, b)`$ under either outgoing rule requires
   ```math
   \lvert\mathrm{sinc}(\rho)\,\theta'\rvert \ge \frac{1}{2r}, \qquad \lvert X\wedge Y\rvert = \frac{c\rho\lvert\sin\rho\,\theta'\rvert}{r} > 0, \qquad q_0 = -\frac{c\sin^2\rho\,\theta'}{\sqrt{D}}\!\left[1 - \frac{\rho^2}{r}\!\left(L - \frac{1}{r}\right)\right] \neq 0,
   ```
   excluding every great-circle or rank $`\le 1`$ radial profile except $`F \equiv 0`$ and forcing a nonzero local axial Noether charge density $`q_0 = N_0\cdot(N\times\Pi)`$ at every such maximum.
2. *(Curvature-coupled $`t^{-3}`$ cubic return channel.)* Writing $`V = (N_1, N_2) = \mathrm{sinc}(\lvert U\rvert) U = \epsilon w + \epsilon^3 z + \mathcal{R}`$ ($`N_0 = e_3`$, $`w = F(r - t)/r`$), the tangential PDE $`g^{ab}(N_{ab} + (N_a\cdot N_b)N) = 0`$ yields $`P z = -(w^a\cdot w^b) w_{ab} + w(\partial^a w\cdot\partial_a w)`$. With $`A = F(s)`$, $`B = F'(s)`$, and $`x = t + s`$, Kirchhoff integration on the exterior past cone ($`t > 3R + b`$ places all sources for $`B_R`$ outside $`r = R`$ after full linear exit) produces
   ```math
   Z(t) = z(t, 0) = \int \left\{\frac{H}{x^3} - \frac{16\lvert B\rvert^2 A}{x^4} - \frac{32\lvert A\rvert^2 B}{x^5} + \frac{96\lvert A\rvert^2 A}{x^6}\right\} ds, \qquad H = \frac{8}{3}\bigl(\lvert A\rvert^2 B - (A\cdot B)A\bigr),
   ```
   with first two vector moments $`M = \int H\,ds = 4\int \lvert A\rvert^2 B\,ds`$ and $`J = \int(-3 s H - 16\lvert B\rvert^2 A)\,ds`$ ($`Z(t) = M t^{-3} + J t^{-4} + O(t^{-5})`$). Turning inside $`S^2`$ opens the $`O(t^{-3})`$ channel $`H`$ that vanishes identically on a single great circle.

*Proof sketch.* Expanding $`d\rho^2 + \sin^2\rho\,d\theta^2`$ on $`(X, Y)`$ gives the exact flux identity; at a positive maximum of $`f_*/\sqrt{r}`$, $`L - 1/(2r) = 0`$ forces $`\lvert\mathrm{sinc}(\rho)\theta'\rvert \ge 1/(2r)`$ and $`1 - \rho^2(L - 1/r)/r = 1 + \rho^2/(2r^2) > 1`$, giving $`q_0 \neq 0`$. Integrating the two terms of $`P z`$ along $`p = (t + s)/2`$ by parts yields $`H/x^3`$ from the sphere-curvature term $`w(\partial^a w\cdot\partial_a w)`$ together with the lower-order $`x^{-4}, x^{-5}, x^{-6}`$ terms. $`\square`$

**Theorem 5.2 (Single Unimodal Turning-Shell Reentry and Exact $`(E_\infty, Q_0)`$ Budget-Matched Sign Reversal).**
*Let $`f(y) = \exp(1 - 1/(1 - y^2))`$ for $`\lvert y\rvert < 1`$ ($`0`$ outside), $`\lambda = \int f^3\,dy / (3\int y^2 f^3\,dy)`$, $`q(y) = y - \lambda y^3`$, $`p_\delta(y) = q(y)(1 - \delta y)`$, $`y = (s - s_0)/\sigma`$ ($`s_0 \in (a, b) \subset (0, R)`$), and $`F(s) = f(y)(1, \kappa p_\delta(y))`$ for sufficiently small fixed $`\kappa > 0`$, then sufficiently small fixed $`\sigma > 0`$, and $`\lvert\delta\rvert \le 1/2`$.*

1. *(Unimodal strict pointwise outflow and $`4 < \delta t / h < 5`$ reentry.)* Both $`f_* = \lvert F\rvert`$ and $`\lvert U(0, r)\rvert`$ have a unique maximum on $`(a, b)`$, and $`S(0, r) > 0`$ holds **strictly everywhere** inside $`(s_0 - \sigma, s_0 + \sigma)`$ for small $`\epsilon > 0`$ under either outgoing start rule. The moments satisfy $`M_y = 0`$, $`M_x = A_0\delta`$ ($`A_0 = -8\kappa^2\int y f^2 f' q^2\,dy > 0`$), and $`J = -B_0 e_x + O(\delta)`$ ($`B_0 = -J_x(0) > 0`$). Setting $`h = B_0/(3 A_0)`$ and $`\xi = \delta t/h`$,
   ```math
   [\epsilon^6]\dot{E}_R = 48\pi R^3 A_0^2\delta^2 t^{-9}\bigl[(4/\xi - 1)(1 - 5/\xi) + O(\delta)\bigr],
   ```
   yielding strict energy **inflow** on closed subintervals of $`4 < \xi < 5`$ for $`\delta > 0`$ and strict **outflow** throughout the same time window when $`\delta \mapsto -\delta`$. By the two-component $`H^{10}`$ full-PDE estimate $`E_{j - 2}(\mathcal{R}) \le C\epsilon^5(1 + t)^2`$ on $`0 \le t \le c_*/\epsilon^2`$, in the joint limit $`\delta \downarrow 0`$, $`\epsilon^2/\delta^8 \to 0`$, these signs and the limit $`E_R / (\epsilon^6\delta^{10}) \to \frac{6\pi R^3 A_0^2}{h^8}(4/\xi - 1)^2/\xi^8`$ ($`\xi \neq 4`$, vs. $`E_R \asymp \epsilon^6\delta^{12}`$ at $`\xi = 4`$) hold for **exact full-PDE solutions** (with returned fraction $`O(\epsilon^4\delta^{10}) \to 0`$).
2. *(Exact matching of total energy and total axial charge.)* At leading order, $`E_\infty = \frac{4\pi\epsilon^2}{\sigma}(I + \kappa^2 K_\delta) + O(\epsilon^4)`$ and $`Q_0 = -4\pi\epsilon^2\kappa W + O(\epsilon^4)`$ with $`I = \int (f')^2\,dy`$, $`K_\delta = \int ((f p_\delta)')^2\,dy = K_{-\delta}`$, and $`W = \int f^2 q'\,dy < 0`$ (by negative covariance of $`y^2`$ and $`f`$ under weight $`f^2`$). Replacing $`(\epsilon, \kappa)`$ in the $`-\delta`$ preparation by $`(\epsilon\sqrt{m}, k)`$, the divided map $`(m, k) \mapsto (E_\infty, Q_0)/(4\pi\epsilon^2)`$ has Jacobian determinant $`-W(I - \kappa^2 K_\delta)/\sigma \neq 0`$ at $`(1, \kappa)`$ for small fixed $`\kappa`$, uniformly in small $`\delta`$. By the implicit function theorem, there exist $`m = 1 + O(\epsilon^2)`$, $`k = \kappa + O(\epsilon^2)`$ (separately for each start rule) matching exact $`(E_\infty, Q_0)`$ (and zero total spatial momentum and angular momentum) identically while preserving strict pointwise outflow on $`t = 0`$ and opposite energy-flux signs on closed subintervals of $`4 < \xi < 5`$. $`\square`$

### 5.2 Tier II — Verified Numerical Certificates (Package 377 `raw/data.json`, Tables 7–8)

All `3` grid moment sets (`n = 48, 96, 160`), all `6` `n = 160` initial-slice `starts` (`1981` radial points each), and the coarse `n = 48` `centre` and `rows` blocks are recomputed independently in pure Python stdlib; the fine `n = 96, 160` `centre`/`rows` blocks and `n = 48, 96` `starts` are audited directly against `packet_377/raw/data.json`.

**Table 7 (Package 377 — Single Turning-Shell Moment Convergence at $`\sigma = 0.1, \kappa = 0.25, R = 2`$ and Initial-Slice Pointwise Outflow Audit at $`\epsilon = 0.01, n = 160`$ ).**
*Grid convergence (`n = 48, 96, 160`): `A` $`\le 4.822 \times 10^{-9}`$, `B` $`\le 9.585 \times 10^{-11}`$, `lam` $`\le 2.920 \times 10^{-12}`$, `h` $`\le 4.726 \times 10^{-9}`$, `time scale` ($`3 h A_0 / B_0 - 1`$) $`\le 1.111 \times 10^{-16}`$. Initial slice `starts`: `charge` $`\le 1.627 \times 10^{-19}`$, normalized-flux `error` $`\le 8.524 \times 10^{-16}`$, `transport` $`\le 8.327 \times 10^{-17}`$, characteristic `cone` $`\le 2.578 \times 10^{-16}`$. Note that turning ($`\kappa = 0.25`$) lifts the minimum normalized flux above `5.75`, whereas the great-circle control ($`\kappa = 0`$) drops to `-0.25125431` (negative flux).*

| Block / Case (`δ, κ, mode`) | Col 1 ($`\lambda`$ / Min Norm. $`S`$) | Col 2 ($`A_0`$ / $`y_{\min}`$) | Col 3 ($`B_0`$ / $`S(y_{\min})`$) | Col 4 ($`h`$ / $`\min D`$) |
|---|---:|---:|---:|---:|
| Grid `n=48` | `3.6406478557` | `0.01450467962` | `214.99924583` | `4940.9168038` |
| Grid `n=96` | `3.6406478557` | `0.01450467955` | `214.99924581` | `4940.9168271` |
| Grid `n=160` | `3.6406478557` | `0.01450467955` | `214.99924581` | `4940.9168271` |
| Start `0.1, 0.25, 0` | `5.9486014` | `-0.035` | `0.0005976349` | `0.99777466` |
| Start `0.1, 0.25, 1` | `5.9486014` | `-0.035` | `0.0005976046` | `0.99777604` |
| Start `-0.1, 0.25, 0` | `5.754903` | `-0.044` | `0.0005784293` | `0.99776961` |
| Start `-0.1, 0.25, 1` | `5.754903` | `-0.044` | `0.0005784` | `0.99777098` |
| Start `0, 0, 0` | `-0.25125431` | `-0.025` | `-2.521996e-05` | `0.99775128` |
| Start `0, 0, 1` | `-0.25125431` | `-0.025` | `-2.521869e-05` | `0.99775259` |

**Table 8 (Package 377 — Single-Shell Energy Reentry ($`\delta > 0`$) vs. Pure Outflow ($`\delta < 0`$) at $`R = 2, n = 160, \xi = \lvert\delta\rvert t / h`$ ).**
*Direct-vs.-compact past-cone integral: `cone integral 48` $`\le 2.605 \times 10^{-10}`$, `cone integral 96` $`\le 1.062 \times 10^{-11}`$, `cone integral 160` $`\le 9.053 \times 10^{-12}`$; first moment $`M = (\delta A_0, 0)`$: `first moment 48` $`\le 7.120 \times 10^{-12}`$, `first moment 96` $`\le 1.958 \times 10^{-16}`$, `first moment 160` $`\le 1.185 \times 10^{-16}`$; `rate` `0` (float64 exact), `energy grids` $`\le 4.747 \times 10^{-8}`$, inflow `boundary` $`\le 3.553 \times 10^{-15}`$, asymptotic `limit` at $`\xi = 5`$ $`\le 4.288 \times 10^{-4}`$. All energies and rates are leading $`O(\epsilon^6)`$ coefficients.*

| $`\delta`$ | $`E_R(\xi=4)`$ | $`E_R(\xi=5)`$ | Inflow Integral ($`4 \to 5`$) | $`\dot{E}_R(\xi=4.5)`$ |
|---:|---:|---:|---:|---:|
| `0.1` | `3.6822753e-51` | `9.1424116e-49` | `9.1055889e-49` | `2.3548556e-53` |
| `0.03` | `1.9559077e-57` | `5.4006095e-54` | `5.3986536e-54` | `4.1791039e-59` |
| `0.01` | `3.6802656e-63` | `9.1462935e-59` | `9.1459255e-59` | `2.3595069e-64` |
| `0.003` | `1.9558452e-69` | `5.4008159e-64` | `5.4007964e-64` | `4.1798841e-70` |
| `-0.1` | `5.4520144e-46` | `7.4090112e-47` | `-4.7111133e-46` | `-7.6219191e-51` |
| `-0.03` | `3.2191276e-51` | `4.3746551e-52` | `-2.781662e-51` | `-1.3501026e-56` |
| `-0.01` | `5.4516206e-56` | `7.4085104e-57` | `-4.7107695e-56` | `-7.6213675e-62` |
| `-0.003` | `3.2191343e-61` | `4.3746583e-62` | `-2.7816685e-61` | `-1.3501052e-67` |

---

<a id="p378"></a>
## 6. Package 378: Free Degree-1 Column Optical-Orbit Return vs. Global Open-Axis Escape

### 6.1 Tier I — Exact Continuum Theorems (Package 378 `WORK.md`, `ORBIT.md`, `PASS.md`, `AXIS.md`)

On open flat $`\mathbb{R}^3`$ with Cartesian coordinates $`(x, y, z)`$ and polar transverse coordinates $`(r, \phi)`$, consider the stationary free degree-1 conformal column of scale $`s > 0`$:

```math
n = (\sin\beta\cos\phi, \sin\beta\sin\phi, \cos\beta), \qquad \beta = 2\arctan(r/s), \qquad \ell = \lvert n_x\rvert = \lvert n_y\rvert = \frac{2s}{s^2 + r^2}, \qquad m = 1 + \ell^2, \qquad f = \frac{1}{m},
```

with induced metric $`g = \mathrm{diag}(-1, m, m, 1)`$ and infinite total energy $`4\pi`$ per unit $`z`$. For any smooth map $`N : \mathbb{R}^{1,3} \to S^2`$, setting $`B = N\cdot(N_x \times N_y)`$, $`H_{\mathrm{sp}} = I + \sum_i N_i N_i^\top`$, $`d = \det H_{\mathrm{sp}}`$, $`v = N_t`$, $`e = d/\sqrt{D} - 1`$, $`\Pi = d H_{\mathrm{sp}}^{-1} v/\sqrt{D}`$, and $`S_i = -\Pi\cdot N_i`$, subtracting the identically conserved transverse area current yields the **nonnegative available work** and exact balance

```math
w = e - B \ge 0, \qquad F = S - \bigl(-N\cdot(v\times N_y),\, N\cdot(v\times N_x),\, 0\bigr), \qquad \partial_t w + \nabla\cdot F = 0,
```

with $`w = F = 0`$ identically on $`n`$ (eliminating any background energy extraction; for compact differences, $`\int w = \int(e - e[n])`$). For $`N = \exp_n(\epsilon u + O(\epsilon^2))`$ with spherical covariant derivative $`D_i`$ along $`n`$, $`J v = n \times v`$, $`A = D_x + J D_y`$, and $`A^* = -D_x + J D_y`$, the exact linearized PDE and quadratic work balance are

```math
u_{tt} - u_{zz} + L u = 0, \qquad L = A^* f A, \qquad w_2 = \frac{1}{2}\bigl(\lvert u_t\rvert^2 + \lvert u_z\rvert^2 + f\lvert A u\rvert^2\bigr), \qquad F_2 = \bigl(-f\langle u_t, A u\rangle,\, -f\langle u_t, -J A u\rangle,\, -\langle u_t, u_z\rangle\bigr),
```

with energy seminorm $`\mathcal{E}(u) = (2\int w_2)^{1/2}`$ and pointwise flux bound $`\lvert F_2\rvert \le w_2`$.

**Theorem 6.1 (Optical Circular-Orbit Threshold, First-Order Almost-Complete Return, Multi-Turn Correlation, and Finite-Time Nonlinear Transfer).**

1. *(Transverse optical orbits and covariant connection shift.)* In the transverse ray metric $`m(dr^2 + r^2 d\phi^2)`$ with $`b = r\sqrt{m}`$, $`V = b^{-2} = f/r^2`$, and $`X = r^2/s^2`$, circular optical rays ($`b' = 0`$) obey $`s^2 = 4(X - 1)/(1 + X)^3`$. For $`0 < s^2 < 4/27`$, exactly two circular rays exist: a nondegenerate **stable** inner orbit at $`1 < X < 2`$ (maximum of $`b`$, strict minimum of $`V`$) and an unstable outer orbit at $`X > 2`$ (coalescing at $`s^2 = 4/27`$, $`X = 2`$; absent for $`s^2 > 4/27`$). On the stable inner radius $`r_*`$ with angular speed $`\Omega = b_*^{-1} = \sqrt{f_*}/r_*`$ and period $`T = 2\pi/\Omega`$, the radial-to-angular frequency ratio and first-order azimuthal connection shift in the complex frame $`(e_\beta, e_\phi)`$ ($`L_l = -r^{-1}\partial_r(r f\partial_r) + V l^2 + 2 V\gamma l + U_0`$, $`\gamma = \cos\beta + r f'/(2f)`$) are
   ```math
   \nu^2 = \frac{f_* V''_*}{2\Omega^4} = -\frac{r_*^2 b''_*}{b_*} = \frac{2(2 - X)}{1 + X} \in (0, 1), \qquad \gamma_* = \frac{2}{1 + X} = \frac{2 + \nu^2}{3}.
   ```
2. *(Compact 3D high $`n`$ wavepackets returning through the opposite side.)* Fix $`0 < s^2 < 4/27`$, real smooth normalized compactly supported envelopes $`G(\phi)`$ ($`\mathrm{supp}\,G \subset (-d, d)`$, $`0 < d < \pi/8`$, extended $`2\pi`$-periodically) and $`H(z)`$, and a smooth cutoff $`\chi(r)`$ equal to $`1`$ near $`r_*`$ and supported in a small annulus avoiding $`r = 0`$. With $`a_n(r) = C_n\chi(r)\exp[-n\mu(r - r_*)^2/2]`$ ($`\mu = \sqrt{V''_*/(2 f_*)} = \nu/r_*^2`$, $`\int a_n^2 r\,dr = 1`$) and $`\psi = \phi - \Omega t`$, define the exact linear solution $`u`$ from the compact initial data of
   ```math
   u^{\mathrm{app}}(t, r, \phi, z) = \frac{\sqrt{2}}{n\Omega}\,a_n(r) H(z) G(\psi)\,e^{-i\gamma_*\Omega t}\cos\!\left(n\psi - \frac{1}{2}\nu\Omega t\right).
   ```
   Then uniformly in $`t \ge 0`$, $`\|(\partial_t^2 - \partial_z^2 + L)u^{\mathrm{app}}\|_2 \le C/\sqrt{n}`$, $`\mathcal{E}(u - u^{\mathrm{app}})(t) \le C t/\sqrt{n}`$, and in $`L^1(\mathbb{R}^3)`$:
   ```math
   w_2[u] = W_n + O\!\left(\frac{1 + t}{\sqrt{n}}\right), \qquad F_2[u] = r_*\Omega\,e_\phi^{\mathrm{space}}\,W_n + O\!\left(\frac{1 + t}{\sqrt{n}}\right), \qquad W_n = 2 a_n^2 H^2 G(\psi)^2\sin^2\!\left(n\psi - \frac{1}{2}\nu\Omega t\right).
   ```
   Consequently, over any number of turns $`j = o(\sqrt{n})`$, the work fraction inside a fixed ring sector away from the axis containing $`\lvert\phi\rvert \le 2d`$ with a margin on the supports of $`\chi,H`$ and contained in $`\lvert\phi\rvert < 3d`$ alternates arbitrarily close to $`1, 0, 1, 0, 1, \dots`$ at $`0, T/2, T, 3T/2, 2T, \dots`$, exiting through the positive $`\phi`$ face during the first half-period and re-entering through the negative $`\phi`$ face during the second half-period without any wall or secondary wave (with separate positive and negative $`\phi`$ face flux accounting proved via a smooth sector weight $`\zeta`$ tapering on $`2d < \lvert\phi\rvert < 3d`$, while sharp sector boundaries use the total-window $`L^1`$ balance). Across $`j`$ turns in the fixed frame, the normalized $`L^2`$ velocity correlation obeys
   ```math
   \frac{\langle u_t(j T), u_t(0)\rangle}{\|u_t(j T)\|\,\|u_t(0)\|} = \cos(2\pi j\gamma_*)\cos(\pi j\nu) + O\!\left(\frac{1 + j}{\sqrt{n}}\right).
   ```
   At $`X = 5/3`$ ($`s = 3/8`$, $`\nu = 1/2`$, $`\gamma_* = 3/4`$), this correlation tends to $`0`$ after one turn ($`T`$) and returns to $`+1`$ after two turns ($`2T`$). For each fixed $`n`$ and finite horizon $`[0, j T]`$, taking $`N(0) = \exp_n(\epsilon u(0))`$ with matching tangent velocity gives $`w/\epsilon^2 \to w_2`$ and $`F/\epsilon^2 \to F_2`$ in $`L^1`$ as $`\epsilon \downarrow 0`$, realizing almost-complete work return on exact full-PDE solutions.

*Proof sketch.* Expanding $`L_{\pm n - i\partial_\psi}`$ around $`r_*`$ cancels $`O(n^2)`$ via $`V_* = \Omega^2`$, $`O(n)`$ angular derivative via $`\Omega`$, $`O(n)`$ connection via $`\gamma_*`$, and $`O(n)`$ radial oscillator via $`[-f_*\partial_r^2 + \frac{1}{2} n^2 V''_*(r - r_*)^2]a_n = n\nu\Omega^2 a_n + O(e^{-c n})`$ for some $`c>0`$ (the error comes from derivatives of $`\chi`$), leaving $`O(\sqrt{n})`$ before dividing by $`n`$; Duhamel's estimate gives $`\mathcal{E}(u - u^{\mathrm{app}}) \le C t/\sqrt{n}`$. High-order Sobolev bounds on the smooth uniformly hyperbolic background ($`D = m^2 \ge 1`$) transfer the finite-time $`L^1`$ work and flux balances to the full nonlinear PDE at small $`\epsilon`$. $`\square`$

**Theorem 6.2 (Global Open-Axis Linear Escape Obstruction).**
*For every **fixed** smooth compactly supported initial perturbation of the linearized column PDE $`u_{tt} - u_{zz} + L u = 0`$, every fixed width $`Z > 0`$, and every subluminal speed $`\lvert v\rvert < 1`$,*

```math
\lim_{t\to\infty} \int_{\lvert z - v t\rvert < Z} w_2(t, x, y, z)\,dx\,dy\,dz = 0,
```

*even though the integral runs over the entire transverse plane $`\mathbb{R}^2`$ and regardless of whether $`L`$ possesses bound states. Thus eternal local work retention in any fixed-width subluminal slab is strictly excluded in the linearized dynamics (whereas fixed $`\epsilon`$ nonlinear behavior beyond finite horizons remains open).*

*Proof sketch.* Closing the nonnegative quadratic form $`\int f\lvert A u\rvert^2`$ yields a self-adjoint nonnegative operator $`L`$ independent of $`z`$. Spectral direct-integral decomposition reduces the dynamics to uncoupled 1D Klein–Gordon equations $`b_{tt} - b_{zz} + \lambda b = 0`$ ($`\lambda \ge 0`$). For $`\lambda = 0`$, waves translate at $`\pm 1`$; for each $`\lambda > 0`$, approximating in energy norm by smooth compact axial-wavenumber amplitudes yields phases $`t(k v \pm\sqrt{k^2 + \lambda}) + k\zeta`$ with at most one stationary point, whose local slab energy vanishes as $`t \to \infty`$; dominated convergence over the spectral measure completes the proof. $`\square`$

### 6.2 Tier II — Verified Numerical Certificates (Package 378 `raw/data.json`, Tables 9–10)

All `4` exact `local` `4×4` column-jet inversions, all `4` `orbits` exact & 5-point finite-difference checks, all `24` `modes` Gauss–Legendre checks (`order ∈ {64, 128, 192}`), and the `count = 32768` velocity correlation check are recomputed independently in pure Python stdlib; the `count = 65536` correlation array is audited directly against `packet_378/raw/data.json`.

**Table 9 (Package 378 — Exact Area-Subtracted Available Work `local` and Circular-Ray Parameters `orbits`).**
*Local `4×4` jet check (`ell = 1.6`): area-flux `subtraction` `0` (float64 exact), `local over epsilon` $`\le 2.073 \times 10^{-1}`$ (confirming $`O(\epsilon)`$ convergence of $`(w, F)/\epsilon^2`$ to quadratic `(2)`, while at $`\epsilon = 0.02`$ the tiny axial component $`F_z/\epsilon^2`$ still has the opposite sign). Circular-ray parameters (`orbits`, $`X \in \{1.2, 5/3, 2, 3\}`$): `s` $`\le 2.776 \times 10^{-17}`$, `r` $`\le 5.552 \times 10^{-17}`$, `f` $`\le 8.327 \times 10^{-17}`$, `omega` $`\le 1.111 \times 10^{-16}`$, finite-difference `slope` $`V'(r_*)`$ $`\le 5.547 \times 10^{-12}`$, `curvature` $`\nu^2`$ $`\le 1.700 \times 10^{-8}`$, `connection` $`\gamma_*`$ $`\le 1.359 \times 10^{-12}`$.*

| Block / $`\epsilon`$ or $`X`$ | Col 1 ($`D`$ / $`s`$) | Col 2 ($`w/\epsilon^2`$ / $`r_*`$) | Col 3 ($`F_x/\epsilon^2`$ / $`\Omega`$) | Col 4 ($`F_y/\epsilon^2`$ / $`\nu^2`$) | Col 5 ($`F_z/\epsilon^2`$ / $`\gamma_*`$) | Col 6 (Max Diff / Type) |
|---|---:|---:|---:|---:|---:|---:|
| Local `0.02` | `12.81142` | `0.608314216` | `0.0916435422` | `0.0740856088` | `0.000128406134` | `0.00414473` |
| Local `0.005` | `12.70785` | `0.608140667` | `0.0928913139` | `0.0771966748` | `-0.000945362559` | `0.00103366` |
| Local `0.00125` | `12.68215` | `0.608102252` | `0.0932084376` | `0.0779720793` | `-0.00121149589` | `0.000258258` |
| Local `0.0003125` | `12.67574` | `0.608092946` | `0.0932880428` | `0.0781657825` | `-0.0012778837` | `6.45546e-05` |
| Orbit `X=1.2` | `0.274101222` | `0.300262845` | `0.961408111` | `0.72727273` | `0.909090909` | `stable` |
| Orbit `X=1.66666667` | `0.375` | `0.484122918` | `0.923760431` | `0.250000001` | `0.75` | `stable` |
| Orbit `X=2` | `0.384900179` | `0.544331054` | `0.918558654` | `1.69960068e-08` | `0.666666667` | `threshold` |
| Orbit `X=3` | `0.353553391` | `0.612372436` | `0.942809042` | `-0.499999999` | `0.5` | `unstable` |

**Table 10 (Package 378 — High $`n`$ Quasimode Residual & Flux at $`X = 5/3, s = 3/8`$ (`order = 192`) and Multi-Turn Velocity Correlation at $`n = 16384`$ ).**
*Across all `24` `modes` (`order ∈ {64, 128, 192}`, $`n \in \{16384, 65536, 262144, 1048576\}`$, sign $`\pm 1`$): energy `normalization` $`\le 1.222 \times 10^{-4}`$, azimuthal `current` vs. $`1/\sqrt{5}`$ $`\le 5.464 \times 10^{-5}`$, `scaling` `0` (float64 exact), `64..192` `quadrature` $`\le 4.279 \times 10^{-8}`$, $`4\times n`$ `halving` $`\le 3.344 \times 10^{-4}`$. Multi-turn velocity correlation (`corr`, $`n = 16384`$): `one turn` ($`T, 3T`$) $`\le 9.156 \times 10^{-5}`$, `two turns` ($`2T, 4T`$ vs. `1`) $`\le 1.111 \times 10^{-15}`$.*

| Block / ($`n`$, sign) or Count | Col 1 (Residual / $`T`$) | Col 2 ($`\sqrt{n}\cdot\mathrm{Res}`$ / $`2T`$) | Col 3 (Work / $`3T`$) | Col 4 (Azim. Flux / $`4T`$) |
|---|---:|---:|---:|---:|
| Mode `16384, +1` | `0.03601684363` | `4.610155984` | `1.000122189` | `0.4472682324` |
| Mode `16384, -1` | `0.02690939076` | `3.444402017` | `0.9999390898` | `0.4472409387` |
| Mode `65536, +1` | `0.01800411827` | `4.609054278` | `1.000030525` | `0.4472272462` |
| Mode `65536, -1` | `0.01345019731` | `3.443250511` | `0.999984749` | `0.4472204224` |
| Mode `262144, +1` | `0.009001521754` | `4.608779138` | `1.00000763` | `0.4472170076` |
| Mode `262144, -1` | `0.006724536877` | `3.442962881` | `0.9999961858` | `0.4472153017` |
| Mode `1048576, +1` | `0.004500693707` | `4.608710356` | `1.000001907` | `0.4472144485` |
| Mode `1048576, -1` | `0.003362198215` | `3.442890972` | `0.9999990464` | `0.447214022` |
| Corr `32768` | `9.155132697e-05` | `1` | `9.155132697e-05` | `1` |
| Corr `65536` | `9.155132697e-05` | `1` | `9.155132697e-05` | `1` |

---

<a id="p379"></a>
## 7. Package 379: Two-Ended Axial Work Reentry Under Global Convex Spreading and Weak-Cycle Acceleration Lower Bound

### 7.1 Tier I — Exact Continuum Theorems (Package 379 `SETUP.md`, `TORUSFREE.md`, `LIFT.md`, `SPREAD.md`, `CYCLE.md`)

On the open free degree-1 conformal column $`N_* = (\sin\beta\cos\phi, \sin\beta\sin\phi, \cos\beta)`$ ($`\beta = 2\arctan(r/s)`$) for **any** fixed $`s > 0`$ (in particular $`s = 1`$, where no circular optical ray exists), the exact slab work balance across $`\lvert z\rvert < Z`$ is

```math
\dot{W}_Z = \int_{\mathbb{R}^2} \bigl[S_z(-Z) - S_z(Z)\bigr]\,dx\,dy, \qquad S_z = -\Pi\cdot N_z,
```

with zero area-flux correction through transverse faces and zero lateral inflow once the transverse disk contains the causal support on a finite horizon. Fix any radius $`r_0 > 0`$, a smooth normalized compact transverse profile $`\psi = a(r)(\cos(n\phi) e_\beta + \sin(n\phi) e_\phi)`$ ($`a(r) = C_n p(\sqrt{n}(r - r_0))`$, $`\int_{\mathbb{R}^2} a^2 = 1`$, $`V = f/r^2`$, $`\Lambda = n\sqrt{V(r_0)}`$), scaled coordinates $`\zeta = \Lambda z`$, $`\tau = \Lambda t`$, $`Z = R/\Lambda`$, and a smooth nonnegative hump $`g \ge 0`$ with $`\mathrm{supp}\,g \subset (1, 2)`$, $`\int g = 1`$, $`g_h(y) = g(y/h)/h`$ ($`0 < 2h < R`$). Launch separated outward-moving pairs ($`\eta = \pm 1`$):

```math
u(0) = \Lambda^{-1/2}\psi\,F_\eta(\zeta), \qquad F_\eta(\zeta) = g_h(\zeta) + \eta g_h(-\zeta), \qquad u_t(0) = -\mathrm{sgn}(z)\,u_z(0),
```

lifted to full $`S^2`$ data via $`N = \exp_{N_*}(\epsilon u)`$ ($`N_t = -\mathrm{sgn}(z) N_z`$ on $`t = 0`$, so $`S_z`$ is everywhere outward or zero on each half, $`P_z = 0`$, and joint $`\pi/n`$ spatial-and-target rotation makes all initial per-slice integrals of $`w`$ and $`S_z`$ identical across $`\eta = \pm 1`$).

**Theorem 7.1 (Two-Ended Axial Work Reentry from Exterior Transverse-Operator Tails and Full-PDE Lift).**

1. *(Reduced 1D dispersive kernel and opposite-sign two-ended inflow windows.)* The reduced 1D problem $`b_{\tau\tau} - b_{\zeta\zeta} + b = 0`$ ($`b(0) = F_\eta`$, $`b_\tau(0) = -\mathrm{sgn}(\zeta) F_\eta'`$) has incoming face amplitude $`(b_\tau + b_\zeta)(\tau, R) = -\int_0^\tau b(v, R + \tau - v)\,dv`$ sourced strictly outside $`\lvert\zeta\rvert < R`$ by the transverse operator $`L`$ (vanishing if $`\Lambda = 0`$). For $`\tau > R + 2h`$, exact Bessel propagation gives $`b_\eta = \frac{1}{2}\sum_{j = \pm 1} c_j\int g_h(y)(-\tau - j\zeta + y) K(\tau^2 - (\zeta - j y)^2)\,dy`$ ($`c_+ = 1, c_- = \eta`$, $`K(q) = J_1(\sqrt{q})/\sqrt{q}`$). As $`h \downarrow 0`$ uniformly on compact subsets of $`\tau > R, \lvert\zeta\rvert \le R`$, the two-ended energy rates ($`q = \tau^2 - R^2`$) converge to
   ```math
   D_+ = -4\tau R K'(K + 2\tau^2 K'), \qquad D_- = 4\tau R K'(K - 2 R^2 K'), \qquad D_{\mathrm{sum}} = \frac{D_+ + D_-}{2} = -4\tau R(\tau^2 + R^2)(K')^2 \le 0.
   ```
   Since $`K'`$ has infinitely many simple positive zeros $`q_j`$ ($`q_j = j_{2, j}^2`$, where $`J_2(\sqrt{q_j}) = 0`$ and $`K''(q_j)/K(q_j) = -1/(4 q_j)`$), immediately to the right of every $`q_j`$ one has $`-1/(2\tau^2) < K'/K < 0`$ so $`D_+ > 0 > D_-`$ while $`D_{\mathrm{sum}} < 0`$ (both single launches lose work, whereas the even pair gains work through **both** end faces by linear-tail interference); immediately to the left of $`q_j`$, $`0 < K'/K < 1/(2 R^2)`$ reverses the signs to $`D_- > 0 > D_+`$ while $`D_{\mathrm{sum}} < 0`$. Because initial energy scales as $`E_{\mathrm{all}} = 2 h^{-3}\int (g')^2 + h^{-1}\int g^2`$, the returned fraction on each late window scales as $`O(h^3)`$.
2. *(High $`n`$ narrow-ring quasi-mode lift to the full nonlinear PDE.)* On the narrow ring around any $`r_0 > 0`$ (without needing $`V'(r_0) = 0`$), $`\|(L/\Lambda^2 - 1)\psi\|_{L^2(dx\,dy)} = O(n^{-1/2})`$, yielding uniform slab energy and end-face flux approximation
   ```math
   \int_{\lvert z\rvert < R/\Lambda} w_2\,d^3x = E_R + O(n^{-1/2}), \qquad \frac{1}{\Lambda}\int_{\mathbb{R}^2} S_{z,2}(z = \pm R/\Lambda)\,dx\,dy = -b_\tau b_\zeta(\tau, \pm R) + O(n^{-1/2}).
   ```
   Choosing first $`R`$ and any finite set of closed strict subintervals flanking zeros $`q_j`$, then $`h > 0`$ sufficiently small, then $`n`$ sufficiently large, and finally $`\epsilon > 0`$ sufficiently small, all strict two-ended inflow/outflow and single-launch-loss signs hold for **exact smooth solutions of the full pure-root PDE** on the fixed finite horizon (with physical slab width $`2R/\Lambda \asymp 1/n`$ and duration shrinking as $`1/n`$ when $`n`$ grows).

*Proof sketch.* Differentiating the 1D Klein–Gordon Riemann function $`\frac{1}{2} J_0(\sqrt{\tau^2 - (\zeta - y)^2})`$ gives the displacement term. In the coordinate $`y>0`$ the velocity on either half is $`-c_j g_h'(y)`$. For $`q=\tau^2-(\zeta-jy)^2`$, $`\partial_y J_0(\sqrt q)=-(j\zeta-y)K(q)`$. Integration by parts thus contributes $`(-j\zeta+y)K(q)`$ with zero boundary terms. The limits are $`b_+=-\tau K(\tau^2-\zeta^2)+O(h)`$ and $`b_-=-\zeta K(\tau^2-\zeta^2)+O(h)`$, also after differentiation on interior compact sets. Substitution in $`2b_\tau b_\zeta`$ at the right face yields the stated rates. Sturm comparison on $`Y(x) = x^{3/2} K(x^2)`$ ($`Y'' + (1 - 3/(4x^2))Y = 0`$) gives infinitely many simple zeros of $`K'`$. For the lift, $`U = \sqrt{\Lambda}\,u`$ has forcing $`b(L/\Lambda^2 - 1)\psi = O(n^{-1/2})`$; energy estimates for $`\Delta U`$ and $`\partial_\zeta\Delta U`$ plus $`H^1_\zeta(L^2_{xy}) \hookrightarrow C^0_\zeta(L^2_{xy})`$ control end-face traces, and smooth hyperbolic estimates around $`D_* = (1 + \beta'^2)^2 \ge 1`$ give $`O_{h, n, T}(\epsilon)`$ normalized transfer to the exact PDE. $`\square`$

**Theorem 7.2 (Global Convex Spreading in the Linearized Problem and Full Nonlinear Weak-Cycle Acceleration Lower Bound).**

1. *(Exact convexity of the modified second moment.)* For any smooth compactly supported perturbation $`u`$ of the linearized column PDE $`u_{tt} - u_{zz} + L u = 0`$, set $`I = \int z^2 w_2\,d^3x`$, $`C = I - \frac{1}{2}\int\lvert u\rvert^2\,d^3x`$, and $`P = \int S_{z,2}\,d^3x`$. Then
   ```math
   I' = 2\int z S_{z,2}\,d^3x, \qquad I'' = \int\bigl(\lvert u_t\rvert^2 + \lvert u_z\rvert^2 - f\lvert A u\rvert^2\bigr)\,d^3x, \qquad C'' = 2\int \lvert u_z\rvert^2\,d^3x \ge 0.
   ```
   For the outward pair launches above, $`C'(0) = 2\int \lvert z\rvert\,\lvert u_z(0)\rvert^2\,d^3x > 0`$, whence $`I(t) \ge I(0) + t C'(0) - \frac{1}{2}\|u(0)\|_2^2 > I(0)`$ for all $`t > \|u(0)\|_2^2/(2 C'(0)) \asymp h/\Lambda`$ — so every late two-ended inflow window occurs while the global work distribution is strictly wider than at launch (transferred to normalized $`\int z^2 w`$ on the full PDE at small $`\epsilon`$). Integrating $`C''`$ over a period also excludes any nonzero smooth compact periodic linear state (even modulo column-preserving isometries).
2. *(Full nonlinear weak-cycle acceleration lower bound.)* Consider a smooth solution of the **full pure-root PDE** around a **fixed** smooth straight conformal column $`n`$ with bounded first derivatives, written in normal coordinates $`U = \log_n N`$, in the zero-longitudinal-momentum frame centred at the work centre, with finite excess work $`W = \int w > 0`$, sufficient spatial decay (including $`U \in L^2`$), and smooth full recurrence over a cycle (allowing a constant isometry preserving $`n`$, the axis, $`z`$-slices, and the scalar integrals below). Suppose throughout the cycle
   ```math
   \lvert U\rvert + \lvert D_{xy} U\rvert + \lvert U_t\rvert + \lvert U_z\rvert \le \rho \ll 1, \qquad I = \int z^2 w \le Z^2 W.
   ```
   Then there exist constants $`c, c_1 > 0`$ depending only on $`n`$ such that whenever $`\rho(1 + Z^2) \le c_1`$, the cycle time-average satisfies
   ```math
   \frac{\left\langle\int z^2 \lvert U_{tt}\rvert^2\,d^3x\right\rangle}{W} \ge \frac{c}{\rho(1 + Z^2)},
   ```
   excluding any family of weak full cycles with uniformly bounded $`Z`$ and bounded weighted acceleration-to-work ratio (while neither proving existence nor excluding arbitrarily rapid cycles).

*Proof sketch.* For (2), set (locally for this proof) $`K = \lvert U_t\rvert^2`$, $`P = \lvert U_z\rvert^2`$, $`H = f\lvert A U\rvert^2`$, $`S = K + P + \lvert D_{xy}U\rvert^2 + \lvert U\rvert^2`$. Uniform expansion around the zero jet gives $`2w = K + P + H + O(\rho S)`$, $`2\tau = K + P - H + O(\rho S)`$, and pointwise $`w \ge c_0(K + P)`$. Hardy's inequality $`\int\lvert U\rvert^2 \le 4\int z^2 P \le C I`$ and covariant commutation $`\lvert\int\lvert A U\rvert^2 - \int\lvert D_{xy} U\rvert^2\rvert \le C\int\lvert U\rvert^2`$ absorb $`O(\rho)\int S`$ into $`\int S \le C(W + I)`$. Scaling $`U \mapsto (1 + \lambda)U`$ in $`\mathcal{L}_0 + B = \frac{1}{2}(K - P - H) + O(\rho S)`$ gives cycle-average $`\langle\int(K - P - H)\rangle = O(\rho(W + I))`$; combining with $`\langle\int\tau\rangle = 0`$ (from $`I'' = 2\int\tau`$) yields $`\langle\int P\rangle \le C\rho(1 + Z^2) W`$ and $`\langle\int K\rangle = W + O(\rho(1 + Z^2)W)`$. Integrating by parts in $`z`$ and $`t`$ gives $`\langle\int K\rangle = 2\langle\int z U_{tt}\cdot U_z\rangle`$, and Cauchy–Schwarz finishes the bound. $`\square`$

### 7.2 Tier II — Verified Numerical Certificates (Package 379 `raw/data.json`, Tables 11–12)

All `5` `ring` narrow-ring norms (`n = 256..65536`), the `4` windows around the first two Bessel `J_2` zeros with their times and asymptotic targets, and the coarse `n = 32` `trial` (`4` windows × `6` widths) are recomputed independently in pure Python stdlib; the fine `n = 64, 96` `trials` blocks are audited directly against `packet_379/raw/data.json`. For all `24` combinations of width and time at `n = 96`, an additional 128-node quadrature directly convolves the Cauchy data before integration by parts and checks the right-face field and derivatives and the two-ended rates.

**Table 11 (Package 379 — Two-Ended Axial Work-Rate Switching Around First Two Zeros of $`K'(q)`$ at $`n = 96`$ for Representative Widths $`h`$ ).**
*Across all `3` grids (`n = 32, 64, 96`), `4` windows, and `6` widths: `initial work 32` $`\le 3.847 \times 10^{-6}`$, `initial work 64` $`\le 4.123 \times 10^{-11}`$, `initial work 96` `0` (exact), `parallelogram` $`\le 3.524 \times 10^{-19}`$, `inbound` `0` (float64 exact), energy-vs.-flux `balance` $`\le 1.554 \times 10^{-10}`$, `grid rate` $`\le 4.818 \times 10^{-15}`$, `flux` `0` (float64 exact), `limit` at $`h = 0.000125`$ $`\le 3.875 \times 10^{-2}`$. At $`h=0.02`$ the single-launch sum is negative at all four window centres (at $`\tau\approx8.50`$, sum `-3.653825e-05`). At $`\tau\approx8.45281`$ both pairs lose work at this width. At $`h=0.000125`$ the pairs have opposite rates and both singles lose work at all sampled time nodes in each window.*

| Window $`\tau`$ | $`h`$ | Even Pair $`\dot{E}_+`$ | Odd Pair $`\dot{E}_-`$ | Singles Sum | $`\Delta E_+ / W`$ | $`\Delta E_- / W`$ |
|---:|---:|---:|---:|---:|---:|---:|
| `5.19370931` | `0.02` | `-0.0004068742` | `7.623401e-05` | `-0.0001653201` | `-2.85489e-12` | `5.31498e-13` |
| `5.19370931` | `0.0025` | `-0.0004231975` | `0.0003152571` | `-5.397021e-05` | `-5.79887e-15` | `4.28219e-15` |
| `5.19370931` | `0.0005` | `-0.0004254012` | `0.0003426293` | `-4.138595e-05` | `-4.66314e-17` | `3.72296e-17` |
| `5.19370931` | `0.000125` | `-0.0004258223` | `0.0003477628` | `-3.902973e-05` | `-7.29334e-19` | `5.90421e-19` |
| `5.27016285` | `0.02` | `0.0002707443` | `-0.0006119905` | `-0.0001706231` | `1.83107e-12` | `-4.18941e-12` |
| `5.27016285` | `0.0025` | `0.0002712882` | `-0.0003776756` | `-5.31937e-05` | `3.58262e-15` | `-5.04842e-15` |
| `5.27016285` | `0.0005` | `0.0002711795` | `-0.0003507683` | `-3.97944e-05` | `2.86484e-17` | `-3.75082e-17` |
| `5.27016285` | `0.000125` | `0.0002711552` | `-0.0003457203` | `-3.728255e-05` | `4.47588e-19` | `-5.77625e-19` |
| `8.45281012` | `0.02` | `-5.870541e-05` | `-1.341613e-05` | `-3.606077e-05` | `-2.52815e-13` | `-5.72314e-14` |
| `8.45281012` | `0.0025` | `-5.995185e-05` | `4.195013e-05` | `-9.00086e-06` | `-5.04238e-16` | `3.49981e-16` |
| `8.45281012` | `0.0005` | `-6.013856e-05` | `4.828523e-05` | `-5.926668e-06` | `-4.04642e-18` | `3.22254e-18` |
| `8.45281012` | `0.000125` | `-6.017459e-05` | `4.947322e-05` | `-5.350685e-06` | `-6.3263e-20` | `5.15906e-20` |
| `8.49999994` | `0.02` | `3.932703e-05` | `-0.0001124035` | `-3.653825e-05` | `1.64999e-13` | `-4.77254e-13` |
| `8.49999994` | `0.0025` | `3.945725e-05` | `-5.74561e-05` | `-8.999422e-06` | `3.23298e-16` | `-4.76425e-16` |
| `8.49999994` | `0.0005` | `3.944777e-05` | `-5.115952e-05` | `-5.855876e-06` | `2.58571e-18` | `-3.39362e-18` |
| `8.49999994` | `0.000125` | `3.944543e-05` | `-4.997853e-05` | `-5.266551e-06` | `4.03992e-20` | `-5.18009e-20` |

**Table 12 (Package 379 — Asymptotic Window Limits at First Two Zeros of $`K'(q)`$ and Narrow-Ring Transverse Residual at $`s = 1, r_0 = 1`$ ).**
*Window verification: `root` $`\le 4.150 \times 10^{-12}`$, `time` $`\le 2.557 \times 10^{-14}`$, `single limit` $`\le 1.356 \times 10^{-20}`$; narrow-ring `ring scaling` `0` (float64 exact; all scaled norms stay below `0.675` as $`n`$ increases by $`256\times`$, confirming $`O(n^{-1/2})`$ convergence without needing a circular ray).*

| Block / Window or $`n`$ | Col 1 ($`q_j`$ / Norm $`\lVert(L/\Lambda^2 - 1)\psi\rVert_2`$) | Col 2 (Side / $`\sqrt{n}\cdot\mathrm{Norm}`$) | Col 3 ($`\tau`$ / Limit $`D_+`$) | Col 4 (Limit $`D_-`$) | Col 5 (Limit $`D_{\mathrm{sum}}`$) |
|---|---:|---:|---:|---:|---:|
| Win 0 (`q_1, -1`) | `26.3746164272` | `-1` | `-0.00042596317` | `0.00034947406` | `-3.8244556e-05` |
| Win 1 (`q_1, +1`) | `26.3746164272` | `1` | `0.00027114677` | `-0.00034403739` | `-3.644531e-05` |
| Win 2 (`q_2, -1`) | `70.8499989191` | `-1` | `-6.0186675e-05` | `4.9869234e-05` | `-5.1587205e-06` |
| Win 3 (`q_2, +1`) | `70.8499989191` | `1` | `3.9444606e-05` | `-4.9584837e-05` | `-5.0701155e-06` |
| Ring `n=256` | `0.04216489` | `0.67463824` | `—` | `—` | `—` |
| Ring `n=1024` | `0.01395913` | `0.44669217` | `—` | `—` | `—` |
| Ring `n=4096` | `0.0057632958` | `0.36885093` | `—` | `—` | `—` |
| Ring `n=16384` | `0.0027086563` | `0.34670801` | `—` | `—` | `—` |
| Ring `n=65536` | `0.0013318361` | `0.34095005` | `—` | `—` | `—` |

---

<a id="p380"></a>
## 8. Package 380: Exact Null-Cut Monotonicity, Arbitrary-Disk Shape Work, Cut Sum Rules, and Orientation-Switched Steering

### 8.1 Tier I — Exact Continuum Theorems (Package 380 `CUT.md`, `WAKE.md`, `LOCAL.md`, `STEER.md`, `BILL.md`)

On the open free degree-1 conformal column $`n_\lambda = (2\lambda x, -2\lambda y, r^2 - \lambda^2)/(r^2 + \lambda^2)`$ ($`\lambda > 0`$, $`d_0 = 4\lambda^2/(r^2 + \lambda^2)^2`$), recall the exact vacuum-subtracted densities $`B = N\cdot(N_x \times N_y)`$, $`w = T^{00} - B`$, $`p = T^{0z}`$, $`\tau = T^{zz} + B`$, and non-conformal shape work

```math
h = \sqrt{\det(\delta_{ij} + N_i\cdot N_j)_{i,j = x,y}} - 1 - B = \frac{\lvert N_x + N\times N_y\rvert^2}{2 + 2B + h} \ge 0.
```

Setting $`A_\perp = 1 + B + h`$, $`M = I + N_x N_x^\top + N_y N_y^\top`$, $`U_m = M^{-1/2} N_z`$, $`V_m = M^{-1/2} N_t`$, and $`d = (1 + U_m^2)(1 - V_m^2) + (U_m\cdot V_m)^2 > 0`$, Schur elimination of the transverse block yields the exact pointwise inequalities

```math
w + \tau = \frac{A_\perp(U_m^2 + V_m^2)}{\sqrt{d}} \ge 2\lvert p\rvert, \qquad p = -\frac{A_\perp U_m\cdot V_m}{\sqrt{d}}, \qquad w - \tau = 2 h + A_\perp\!\left(\frac{2 + U_m^2 - V_m^2}{\sqrt{d}} - 2\right) \ge 2 h,
```

with equality $`w - \tau = 0`$ if and only if $`h = 0`$ and $`U_m = \pm V_m`$ pointwise. Overbars denote transverse-plane integrals; write $`D_\sigma = (w + \sigma p)/2 \ge 0`$ ($`\sigma = \pm 1`$), $`R_{\delta, \sigma}(t) = \int_{\delta z > t - a}\overline{D_\sigma}\,dz`$, and $`C_\sigma(t) = \int_{\lvert z\rvert < t - a}\overline{D_\sigma}\,dz`$.

**Theorem 8.1 (Exact Null-Cut Monotonicity and Guaranteed $`O(\epsilon^4)`$ Local Shape Work on Every Open Transverse Disk).**

1. *(Exact full-PDE null-cut monotonicity.)* On every smooth global degree-1 solution with $`D > 0`$ and vanishing transverse boundary terms, across null cuts $`z = \delta(t - a)`$ ($`a > 0`$ wider than the initial supports in null coordinates),
   ```math
   -R'_{\delta,\sigma}(t) = \begin{cases} \tfrac{1}{2}\overline{w - \tau} \ge \bar{h}, & \delta = \sigma, \\ \tfrac{1}{2}\overline{w + \tau - 2\delta p} \ge 0, & \delta = -\sigma, \end{cases} \qquad C'_\sigma(t) \ge \bar{h}(t, \sigma(t - a)) \ge 0, \qquad E_\sigma^{\mathrm{in}} - R_{\sigma,\sigma}(t_1) \ge C_\sigma(t_1) \ge \int_{t_0}^{t_1}\bar{h}(s, \sigma(s - a))\,ds
   ```
   for $`t_1 > t_0 > a`$ (once the cuts separate, with $`R_{\sigma,\sigma} = E_\sigma^{\mathrm{in}}`$ before collision for exact unidirectional shifts having $`p = \sigma w, \tau = w`$). Work already inside $`\lvert z\rvert < t - a`$ can never catch the receding null cuts on any smooth continuation.
2. *(Strict positivity of shape work behind any two counter-propagating shifts on every open disk.)* Collide **any** two nonzero smooth compact counter-propagating centre translations $`\epsilon f(z - t)`$ and $`\epsilon g(z + t)`$ (complex-valued in the transverse plane, supported strictly inside $`(-a, a)`$; each exact single launch has $`h \equiv 0`$ and work $`4\pi\epsilon^2\int\lvert f'\rvert^2`$, $`4\pi\epsilon^2\int\lvert g'\rvert^2`$). With $`U = t - z`$, $`V = t + z`$, $`F(u) = f(-u)`$, $`G(v) = g(v)`$, the $`O(\epsilon^2)`$ $`m = -1`$ shape component $`Y(r, t, z) e^{-i\phi}`$ solves (Paper LXXXI §2)
   ```math
   (\partial_t^2 - \partial_z^2 + H)Y = 2 S f'(z - t) g'(z + t), \qquad H = L^* b L, \qquad L = \partial_r + \frac{1}{r} + \frac{2r}{r^2 + \lambda^2}, \qquad b = (1 + d_0)^{-1}, \qquad S = \frac{-8\lambda r(r^2 + \lambda^2)^2}{[(r^2 + \lambda^2)^2 + 4\lambda^2]^2},
   ```
   giving $`Y(r, U, V) = K(\sqrt{H}; U, V) S`$ behind both fronts ($`U, V > a`$), where $`K(q; U, V) = -\frac{1}{2}\iint F'(u) G'(v) J_0(q\sqrt{(U - u)(V - v)})\,du\,dv`$, and $`\bar{h} = \epsilon^4\pi\|H^{1/2} Y\|^2 + O(\epsilon^5)`$. Because $`K(\cdot; U, V)`$ is entire and not identically zero at **any** $`(U, V) > (a, a)`$ (otherwise all moments of the log-convolution of two nonzero compactly supported measures would vanish), and $`H`$ has no eigenvalues (purely continuous spectrum on $`(0, \infty)`$), $`\|H^{1/2} K(\sqrt{H}) S\|^2 > 0`$ everywhere behind the fronts. Moreover, because $`S e^{-i\phi}`$ and the planar operator $`\mathcal{H}`$ are analytic on a uniform complex strip around $`\mathbb{R}^2`$ with $`O((1 + r)^{-3})`$ real decay (noting the Package 381 correction of the stated weight from `5` to `3`, which preserves $`L^2(\mathbb{R}^2)`$ and the Cauchy bound $`\|H^j S\| \le C^{j + 1} j^{2j}`$), $`\|e^{d_0\sqrt{H}} S\| < \infty`$ for some $`d_0 > 0`$, whence $`Y(\cdot, U, V)`$ is real-analytic on $`r > 0`$. Therefore **every** preselected nonempty open transverse disk $`D \subset \mathbb{R}^2`$ satisfies $`\int_D h\,d^2x > 0`$ at every $`U, V > a`$ for sufficiently small $`\epsilon > 0`$ on exact full-PDE solutions over any fixed compact post-collision spacetime region.

*Proof sketch.* The null-cut bounds follow directly from $`\partial_t\overline{D_\sigma} + \partial_z\overline{(p + \sigma\tau)/2} = 0`$ and the pointwise Schur bounds. For $`H`$, $`L Y = 0`$ gives $`1/r`$ blowup at $`r = 0`$, while for $`q > 0`$ the Liouville variable $`v = \sqrt{r b}\,Y`$ obeys $`v'' + q^2 v = O(r^{-2})v`$, forbidding $`L^2`$ decay. Real-analyticity of $`Y`$ follows by decomposing $`\sqrt{H}`$ into spectral bands $`[j, j + 1)`$, iterating the holomorphic first-order system for $`(j + 1)^{-2k} H^k Y_j`$, and summing against $`e^{-d_0 j}`$; vanishing of $`L Y`$ on any radius interval would force $`L Y \equiv 0`$, contradicting $`\|H^{1/2} Y\|^2 > 0`$. $`\square`$

**Theorem 8.2 (Front-Loss Sum Rules, Velocity-Free Null-Cut Recovery, and Orientation-Switched Narrowband Steering).**

1. *(Exact front-loss sum rules and single-cut geometric measurement.)* Define the wake spectral energy measure and axial velocity $`c = (u + v)/(u - v) \in (-1, 1)`$ (using the regular-wave projection $`I(q)`$ of $`S`$ from Paper LXXXI §2):
   ```math
   d\mu = \frac{1}{2}\mathbf{1}_{uv < 0}\,\lvert u - v\rvert\,\lvert I(2\sqrt{-uv})\rvert^2\,\lvert\widehat{f'}(u)\rvert^2\lvert\widehat{g'}(v)\rvert^2\,du\,dv.
   ```
   Then the leading front losses, accumulated interior budgets, and single-cut geometric shape-work integrals (requiring **no** velocity measurements or subtraction of nearly equal front energies) coincide identically:
   ```math
   \lim_{t\to\infty}\lim_{\epsilon\to 0}\frac{E_\sigma^{\mathrm{in}} - R_{\sigma,\sigma}(t)}{\epsilon^4} = \lim_{t\to\infty}\lim_{\epsilon\to 0}\frac{C_\sigma(t)}{\epsilon^4} = \lim_{T_0\to\infty}\lim_{\epsilon\to 0}\frac{1}{\epsilon^4}\int_{-\infty}^{T_0}\bar{h}(t, \sigma(t - a))\,dt = \int \frac{1 + \sigma c}{2}\,d\mu > 0,
   ```
   independent of the cut offset $`a`$ beyond the initial supports. In particular, both fronts always lose strictly positive $`O(\epsilon^4)`$ work, while every fixed-width subluminal slab empties as $`t \to \infty`$ at leading order because $`\mu`$ has no velocity atoms.
2. *(Orientation-switched axial steering at identical per-slice energy and flux.)* Fix any target speed $`0 < v_0 < 1`$, set $`D_0 = (1 + v_0)/(1 - v_0)`$, $`k = m D_0`$, $`l = m/D_0`$ with $`m > 0`$ small enough that $`I(2\sqrt{km}), I(2\sqrt{lm}) \neq 0`$, and choose a common nonzero real envelope $`A\in C_c^\infty(\mathbb R)`$. For each $`T`$ take $`a=a(T)`$ large enough to contain both supports strictly in $`(-a,a)`$, and use positive normalizers $`a_T,b_T`$ to define smooth normalized narrowband shifts ($`\int\lvert f_T'\rvert^2 = \int\lvert (g_T^\pm)'\rvert^2 = 1`$, $`P_z = 0`$, total input work $`8\pi\epsilon^2`$):
   ```math
   f_T(x) = a_T T^{-1/2} A(x/T)(e^{ikx} + e^{-ilx}), \qquad g_T^\pm(x) = b_T T^{-1/2} A(x/T) e^{\mp i m x}.
   ```
   Switching $`g_T^+ \mapsto g_T^-`$ reverses only the transverse loop orientation of $`g`$ while preserving its per-slice energy and flux identically. Yet in the ordered limit $`\epsilon \downarrow 0`$, then $`t \to \infty`$, then $`T \to \infty`$, the allowed $`uv < 0`$ spectral peak switches from $`(k, -m)`$ to $`(-l, m)`$, driving the normalized wake velocity distribution $`c_*(\mu_T / \mu_T(\mathbb{R}^2))`$ weakly to $`\delta_{+v_0}`$ vs. $`\delta_{-v_0}`$ and flipping the right-to-left front-loss ratio from $`D_0`$ to $`1/D_0`$ (e.g., $`3/4 : 1/4`$ vs. $`1/4 : 3/4`$ at $`v_0 = 1/2`$). $`\square`$

### 8.2 Tier II — Verified Numerical Certificates (Package 380 `raw/data.json`, Tables 13–14)

All `4` exact `4×4` Lorentzian `jets`, all `6` `steering` rows, all `16` `spectral` sum-rule integrals (`8n` Gauss–Legendre via exact pure-stdlib half-integer Bessel $`J_{8.5}`$), and the `n = 16` direct null-cut `J_0` quadratures (`4` rows) are recomputed independently in pure Python stdlib; the fine `n = 24, 36, 52` direct null-cut `J_0` quadratures are audited directly against `packet_380/raw/data.json`.

**Table 13 (Package 380 — Exact Lorentzian Stress-Block Null-Cut Identities `jets` and Narrowband Steering Limits `steering`).**
*Exact `4×4` `jets` (`4` states: right/left pure shifts `Jet 0, 1`, generic mixed `Jet 2`, static non-conformal `Jet 3`): `stress` $`\le 4.441 \times 10^{-16}`$, pure-shift `null` $`\le 5.552 \times 10^{-16}`$, pure-shift `shape` `0` (exact). Narrowband `steering` (`6` rows at $`v_0 \in \{0.2, 0.5, 0.75\}`$): `ratio` `0` (float64 exact), `speed` $`\le 1.111 \times 10^{-16}`$, `share` $`\le 1.111 \times 10^{-16}`$.*

| Block / Case | Col 1 ($`D`$ / $`u/m`$) | Col 2 ($`h`$ / $`v/m`$) | Col 3 ($`w`$ / Speed $`c`$) | Col 4 ($`p`$ / Right Loss Share) | Col 5 ($`\tau`$) | Col 6 ($`(w - \tau)/2`$) |
|---|---:|---:|---:|---:|---:|---:|
| Jet 0 (right shift) | `4` | `0` | `0.58` | `0.58` | `0.58` | `0` |
| Jet 1 (left shift) | `4` | `0` | `0.58` | `-0.58` | `0.58` | `0` |
| Jet 2 (mixed) | `3.71874824` | `0.06862645424` | `0.1487817404` | `0.05448646221` | `0.009808338704` | `0.06948670084` |
| Jet 3 (static non-conf) | `4.0625` | `0.2655644371` | `0.2655644371` | `0` | `-0.2655644371` | `0.2655644371` |
| Steer `+0.2` | `1.5` | `-1` | `0.2` | `0.6` | `—` | `—` |
| Steer `-0.2` | `-0.666666667` | `1` | `-0.2` | `0.4` | `—` | `—` |
| Steer `+0.5` | `3` | `-1` | `0.5` | `0.75` | `—` | `—` |
| Steer `-0.5` | `-0.333333333` | `1` | `-0.5` | `0.25` | `—` | `—` |
| Steer `+0.75` | `7` | `-1` | `0.75` | `0.875` | `—` | `—` |
| Steer `-0.75` | `-0.142857143` | `1` | `-0.75` | `0.125` | `—` | `—` |

**Table 14 (Package 380 — Direct Null-Cut Shape-Work Accumulation vs. Spectral Sum Rule at $`q = 2`$ Across Offsets $`a \in \{1.5, 2.25\}`$ and Grids $`n \in \{16, 24, 36, 52\}`$ ).**
*Spectral `frequency grids` $`\le 4.131 \times 10^{-14}`$; direct-vs.-spectral `cut 16` $`\le 1.348 \times 10^{-2}`$ (coarse `n = 16` overshoots by `1.35%`), `cut 24` $`\le 2.027 \times 10^{-4}`$, `cut 36` $`\le 4.688 \times 10^{-9}`$, `cut 52` $`\le 4.688 \times 10^{-9}`$; `36 -> 52` `time grids` $`\le 1.444 \times 10^{-14}`$; cut-position independence `offset` ($`a = 1.5`$ vs. $`2.25`$ at $`n = 52`$) $`\le 4.344 \times 10^{-9}`$.*

| ($`F, G`$) | $`a`$ | $`n`$ | Direct $`L=8`$ | Direct $`L=24`$ | Direct $`L=48`$ | Spectral Sum | Rel. Diff (`L=48`) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `1.0, 0.6` | `1.5` | `16` | `0.08008544992` | `0.08237288203` | `0.083482146505` | `0.082372512363` | `0.01347` |
| `1.0, 0.6` | `2.25` | `16` | `0.07646697326` | `0.08237249944` | `0.083134483856` | `0.082372512363` | `0.00925` |
| `1.0, 0.6` | `1.5` | `24` | `0.08008544991` | `0.08237251034` | `0.082389208562` | `0.082372512363` | `0.0002027` |
| `1.0, 0.6` | `2.25` | `24` | `0.07646697325` | `0.08237248955` | `0.082372517066` | `0.082372512363` | `5.71e-08` |
| `1.0, 0.6` | `1.5` | `36` | `0.08008544991` | `0.08237251034` | `0.082372512363` | `0.082372512363` | `-2.585e-13` |
| `1.0, 0.6` | `2.25` | `36` | `0.07646697325` | `0.08237248955` | `0.082372512362` | `0.082372512363` | `-2.71e-12` |
| `1.0, 0.6` | `1.5` | `52` | `0.08008544991` | `0.08237251034` | `0.082372512363` | `0.082372512363` | `-2.858e-13` |
| `1.0, 0.6` | `2.25` | `52` | `0.07646697325` | `0.08237248955` | `0.082372512362` | `0.082372512363` | `-2.737e-12` |
| `0.6, 1.0` | `1.5` | `16` | `0.1102424805` | `0.1372832299` | `0.13732550094` | `0.1372875206` | `0.0002766` |
| `0.6, 1.0` | `2.25` | `16` | `0.09652631231` | `0.1371895963` | `0.1372878067` | `0.1372875206` | `2.084e-06` |
| `0.6, 1.0` | `1.5` | `24` | `0.1102424805` | `0.1372832303` | `0.13728752056` | `0.1372875206` | `-3.406e-10` |
| `0.6, 1.0` | `2.25` | `24` | `0.09652631231` | `0.1371895964` | `0.13728751996` | `0.1372875206` | `-4.688e-09` |
| `0.6, 1.0` | `1.5` | `36` | `0.1102424805` | `0.1372832303` | `0.13728752056` | `0.1372875206` | `-3.438e-10` |
| `0.6, 1.0` | `2.25` | `36` | `0.09652631231` | `0.1371895964` | `0.13728751996` | `0.1372875206` | `-4.688e-09` |
| `0.6, 1.0` | `1.5` | `52` | `0.1102424805` | `0.1372832303` | `0.13728752056` | `0.1372875206` | `-3.439e-10` |
| `0.6, 1.0` | `2.25` | `52` | `0.09652631231` | `0.1371895964` | `0.13728751996` | `0.1372875206` | `-4.688e-09` |

---

<a id="p381"></a>
## 9. Package 381: Symmetry Obstruction, Third-Order Delayed Centre Backreaction, and Independent Front-Loss Power Balance

### 9.1 Tier I — Exact Continuum Theorems (Package 381 `REVERSE.md`, `ECHO.md`, `ACCOUNT.md`)

Retain the open degree-1 conformal column $`n_\lambda`$ and two exact compact counter-propagating centre translations $`\epsilon(F(U) + G(V))`$ ($`U = t - z, V = t + z`$, supports inside $`(-a, a)`$) of §8.1. Writing $`X_1 = \partial_x n_\lambda`$ and $`X_2 = \partial_y n_\lambda`$ for the two orthogonal translation zero-modes of $`n_\lambda`$ ($`\int_{\mathbb{R}^2}\lvert X_i\rvert^2\,d^2\mathbf{y} = 4\pi`$), near $`n_\lambda`$ define the implicit slice centre coordinate $`c(t, z) \in \mathbb{R}^2`$ uniquely by the orthogonality condition

```math
N(x, y) = \exp_{n_\lambda(\mathbf{y})} W(\mathbf{y}), \qquad \mathbf{y} = (x, y) - c, \qquad \int_{\mathbb{R}^2} X_i(\mathbf{y})\cdot W(\mathbf{y})\,d^2\mathbf{y} = 0 \;\; (i = 1, 2),
```

whose Jacobian at $`W = 0`$ is $`4\pi I_2`$ and which agrees identically with pure shift coordinates. Let $`M = \int S Y r\,dr`$ and $`B_0 = \int d_0^2/(1 + d_0)\,d^2\mathbf{y}`$, and define the spectral measure $`d\sigma(q) = \lvert I(q)\rvert^2 q\,dq`$, autocorrelation $`R_F(r) = \int \overline{F'(u + r)} F'(u)\,du`$, and retarded kernel $`k_F(x) = \int_0^\infty R_F(r)\int J_0(q\sqrt{r x})\,d\sigma(q)\,dr`$ ($`x \ge 0`$, extended by $`0`$ for $`x < 0`$).

**Theorem 9.1 (Exact $`\pi`$-Rotation Obstruction for Unseeded Release vs. Third-Order Delayed Free Centre Waves).**

1. *(Exact symmetry obstruction on purely symmetric deformation releases.)* Simultaneous transverse spatial rotation by $`\pi`$ and target rotation by $`\pi`$ around $`e_3`$ fixes $`n_\lambda`$, acts on normalized tangent perturbations as $`u(x, y) \mapsto -u(-x, -y)`$, **reverses** centre shifts ($`c \mapsto -c`$), and **fixes** the $`m = -1`$ deformation $`Y(r, z, t) e^{-i\phi}`$. Therefore, releasing purely $`\pi`$-invariant data (such as pure $`Y`$ and $`Y_t`$ with all odd components removed) preserves $`\pi`$-invariance by uniqueness of smooth solutions and enforces $`c(t, z) \equiv 0`$ identically at arbitrary finite amplitude as long as the implicit coordinate exists.
2. *(Third-order delayed free centre waves from backreaction on the outgoing fronts.)* In the actual two-shift collision (which breaks $`\pi`$-symmetry), expanding $`c = \epsilon(F + G) + \epsilon^3 C + O_T(\epsilon^5)`$ and $`W = \epsilon^2 Y e^{-i\phi} + O_T(\epsilon^3)`$ in the reduced action density $`8\pi\mathrm{Re}(\overline{c_U} c_V) + 2 B_0\lvert c_U c_V\rvert^2 - 4\pi\epsilon^2\mathrm{Re}(\overline{c_U c_V} M) + \mathcal{L}_W`$ yields
   ```math
   C_{UV} = \frac{1}{4}\bigl\{\partial_U(\overline{G'} M) + \partial_V(\overline{F'} M)\bigr\} - \frac{B_0}{4\pi}\bigl\{\partial_U(F'\lvert G'\rvert^2) + \partial_V(G'\lvert F'\rvert^2)\bigr\}.
   ```
   Integrating across the support strip $`U > a`$ (respectively $`V > a`$) yields two free travelling centre waves in the cleared interior $`U, V > a`$ ($`C_{UV} = 0`$):
   ```math
   C_V = D_G(V) = -\frac{1}{8}(k_F * G'')(V) - \frac{B_0}{4\pi}\|F'\|_2^2 G''(V), \qquad D_G(V) = -\frac{1}{8}\int k_F''(V - v) G(v)\,dv \;\; (V > \sup\mathrm{supp}\,G),
   ```
   and symmetrically $`C_U = D_F(U)`$ behind $`F`$, sourced back on the moving front strips $`F`$ and $`G`$ respectively (not instantaneously across space, and absent from $`Y`$ alone).

*Proof sketch.* Orthogonality $`\int X_i\cdot W = 0`$ kills the linear $`(c, W)`$ cross-term for arbitrary $`c`$ (including unknown $`O(\epsilon^3)`$ parts of $`W`$), leaving the exact cubic-quartic effective action in $`c`$ and $`M`$. Varying with respect to $`c`$ gives $`C_{UV}`$; integrating in $`U`$ from $`-\infty`$ to $`U > a`$ removes the local $`B_0`$ arrival-time shift once $`V > \sup\mathrm{supp}\,G`$, and substituting $`M(u, V)`$ from the $`J_0`$ retarded kernel yields $`-\frac{1}{8} k_F * G''`$. $`\square`$

**Theorem 9.2 (Constructive Non-Vanishing Delayed Echoes, Corrected $`O(r^{-3})`$ Analyticity Weight, $`O(\epsilon^6)`$ Work Floor, and Independent Front-Loss Power Identity).**

1. *(Short-bump constructive formula.)* Let $`F(u) = f(u/\delta)`$, $`G(v) = g(v/\delta)`$ with smooth compactly supported real nonnegative humps $`f, g \ge 0`$ having positive integrals and $`\delta > 0`$. Since $`k_F''(0+) = -\frac{1}{32}\|H S\|^2\lvert\int F\rvert^2 < 0`$, on every fixed compact set behind $`G`$ (choosing first the compact and small fixed $`\delta > 0`$, then small $`\epsilon > 0`$),
   ```math
   D_G(V) = \frac{\delta^3}{256}\,\|H S\|^2\left(\int f\right)^2\int g + O_T(\delta^4) > 0,
   ```
   and symmetrically for $`D_F(U)`$ — proving strictly nonzero delayed free waves in both directions even at zero total longitudinal momentum.
2. *(Fixed-width non-compact real-analytic tails and corrected $`O(r^{-3})`$ decay weight.)* At fixed pulse width, whenever the velocity-plane oriented area integral $`R'_F(0) = \int \overline{F''} F' \neq 0`$ (e.g., $`F = A(u) e^{iku}`$ gives $`R'_F(0) = -i(3k\int (A')^2 + k^3\int A^2) \neq 0`$ for $`k \neq 0`$), the low-frequency law $`I(q) = -\lambda q + o(q)`$ (Paper LXXXI §2) produces the non-meromorphic Laplace singularity
   ```math
   L_F(p) = \int_0^\infty e^{-px} k_F(x)\,dx = 4 R_F(0)\int q^{-2}\,d\sigma(q) + 8\lambda^2 R'_F(0)\,p\log(1/p) + o(p\log(1/p)) \qquad (p \downarrow 0),
   ```
   forbidding compact support of $`D_G`$ for any nonzero compact $`G`$. Furthermore, correcting the stated radial decay exponent of $`S e^{-i\phi}`$ in §8.1 from $`O(r^{-5})`$ to the exact $`O(r^{-3})`$ (numerator degree `5` over denominator degree `8`; weight `3` still belongs to $`L^2(\mathbb{R}^2)`$ on complex strips and preserves $`\|H^j S\| \le C^{j + 1} j^{2j}`$, $`\|e^{d_0\sqrt{H}} S\| < \infty`$, and Theorem 8.1(2)) proves $`D_G`$ is **real-analytic** on $`V > \sup\mathrm{supp}\,G`$, hence cannot vanish identically on **any** open interval behind $`G`$.
3. *(Sixth-order work floor and independent reproduction of the Package 380 front-loss sum rule.)* In the cleared region $`U, V > a`$, the delayed centre-translation work measures $`P_+ = 4\pi\lvert c_U\rvert^2 = 4\pi\epsilon^6\lvert D_F(U)\rvert^2 + O_T(\epsilon^8)`$ and $`P_- = 4\pi\lvert c_V\rvert^2 = 4\pi\epsilon^6\lvert D_G(V)\rvert^2 + O_T(\epsilon^8)`$ satisfy $`\int_{\mathbb{R}^2}(w - h)\,d^2x \ge (1 - O_T(\epsilon^2))(P_+ + P_-) + O_T(\epsilon^7)`$; thus the $`O(\epsilon^6)`$ delayed pair does **not** reimburse the $`O(\epsilon^4)`$ front loss at small $`\epsilon`$ (and at the crossing of the two delayed waves $`C_{UV} = 0`$, closing no autonomous cycle at this order). Finally, integrating the cross-power of $`D_G`$ against the original front $`G'`$ reproduces the exact Package 380 front-loss sum rule independently:
   ```math
   \Delta_G = 8\pi\mathrm{Re}\int \overline{G'} D_G = -\pi\mathrm{Re}\int \overline{G'}(k_F * G'') = -\frac{1}{4}\int_{\mathbb{R}} dv\,\lvert\widehat{G'}(v)\rvert^2\int \lvert\widehat{F'}(q^2/(4v))\rvert^2\,d\sigma(q) < 0,
   ```
   matching minus the left-front share ($`\lvert v\rvert/2`$) of Theorem 8.2(1) identically since $`F(x)=f(-x)`$ gives $`\widehat{F'}(q^2/(4v))=-\widehat{f'}(-q^2/(4v))`$. Thus the frequency for $`f`$ is $`u=-q^2/(4v)`$, with $`uv<0`$. $`\square`$

### 9.2 Tier II — Verified Numerical Certificates (Package 381 `raw/data.json`, Tables 15–16)

All `4` `tail` decay checks, all `16` spectral `loss` power integrals `freq` and `R'_F(0)` derivatives (`n = 16, 24, 40, 64` via exact pure-stdlib $`J_{8.5}`$), all `64` `short` leading-limit formulas, and the coarse `n = 16` full `direct` (`loss`) and `direct`/`parts` (`short` via pure-stdlib $`J_0, J_2`$) double quadratures are recomputed independently in pure Python stdlib; the fine `n = 24, 40, 64` 2D `J_0`/`J_2` double quadratures are audited directly against `packet_381/raw/data.json`.

**Table 15 (Package 381 — Front-Loss Power Cross-Check at $`n = 64`$ (`loss`) and Corrected $`O(r^{-3})`$ Source Decay at $`\lambda = 1`$ (`tail`)).**
*Front-loss cross-check (`n = 16, 24, 40, 64`): `power 16` $`\le 1.359 \times 10^{-9}`$, `power 24` $`\le 2.338 \times 10^{-13}`$, `power 40` $`\le 2.303 \times 10^{-13}`$, `power 64` $`\le 3.020 \times 10^{-14}`$; `Re R'_F(0)` `real` $`\le 8.882 \times 10^{-16}`$, `Im R'_F(0)` `turn` $`\le 1.422 \times 10^{-14}`$, simultaneous orientation flip `reflection` `0` (exact). Corrected source decay (`tail`, $`r^3 S \to -8`$): `(r^3 S + 8) r^2 - 16` `decay` $`\le 3.779 \times 10^{-1}`$ at $`r = 10`$ (vanishing as $`r \to \infty`$, reaching `-7.99999984` at $`r = 10000`$; note that reversing a single orientation at $`q = 6`$ changes the integrand from `-13.0978348239` to `-4.46825226245`).*

| Block / ($`q, k, j`$) or $`r`$ | Col 1 (Time-Domain / $`r^3 S`$) | Col 2 (Spectral Power) | Col 3 ($`\mathrm{Im}\,R'_F(0)`$) |
|---|---:|---:|---:|
| Loss `2, 0, 0` | `-0.219123550917` | `-0.219123550917` | `0` |
| Loss `6, 3, 3` | `-13.0978348239` | `-13.0978348239` | `-45.99047279` |
| Loss `6, 3, -3` | `-4.46825226245` | `-4.46825226245` | `-45.99047279` |
| Loss `6, -3, -3` | `-13.0978348239` | `-13.0978348239` | `45.99047279` |
| Tail `r=10` | `-7.8362217366` | `—` | `—` |
| Tail `r=100` | `-7.9983996002` | `—` | `—` |
| Tail `r=1000` | `-7.999984` | `—` | `—` |
| Tail `r=10000` | `-7.99999984` | `—` | `—` |

**Table 16 (Package 381 — Short-Pulse Delayed Centre Response $`D_G(V)`$ at $`n = 64`$ : Direct vs. By-Parts Integration and Leading Ratio).**
*Across grids `n = 16, 24, 40, 64`: `by parts 16` $`\le 2.602 \times 10^{-6}`$, `by parts 24` $`\le 3.113 \times 10^{-6}`$, `by parts 40` $`\le 8.241 \times 10^{-7}`$, `by parts 64` $`\le 9.094 \times 10^{-7}`$ (non-monotone due to cancellation in direct differentiation at tiny $`\delta`$), stable by-parts `grid` convergence $`\le 4.885 \times 10^{-15}`$, and `short limit` ($`1 - \mathrm{ratio}`$ at $`\delta = 0.0125`$) $`\le 6.496 \times 10^{-3}`$ (monotone approach toward `1` on every `(q, V)` pair).*

| $`q`$ | $`V`$ | $`\delta`$ | Direct $`D_G`$ | By-Parts $`D_G`$ | Ratio to Leading $`\delta^3`$ Law |
|---:|---:|---:|---:|---:|---:|
| `1` | `1` | `0.1` | `8.34405584e-07` | `8.34405584e-07` | `0.993504397` |
| `1` | `1` | `0.05` | `1.0464123e-07` | `1.0464123e-07` | `0.996748091` |
| `1` | `1` | `0.025` | `1.31014769e-08` | `1.31014773e-08` | `0.998373019` |
| `1` | `1` | `0.0125` | `1.63902002e-09` | `1.63901866e-09` | `0.999186252` |
| `1` | `2` | `0.1` | `8.28977684e-07` | `8.28977683e-07` | `0.98704154` |
| `1` | `2` | `0.05` | `1.04300697e-07` | `1.04300697e-07` | `0.993504388` |
| `1` | `2` | `0.025` | `1.30801531e-08` | `1.30801537e-08` | `0.996748091` |
| `1` | `2` | `0.0125` | `1.63768616e-09` | `1.63768467e-09` | `0.998373019` |
| `2` | `1` | `0.1` | `1.30912649e-05` | `1.30912649e-05` | `0.974213668` |
| `2` | `1` | `0.05` | `1.65795537e-06` | `1.65795537e-06` | `0.98704154` |
| `2` | `1` | `0.025` | `2.08601394e-07` | `2.08601394e-07` | `0.993504388` |
| `2` | `1` | `0.0125` | `2.61603061e-08` | `2.61603074e-08` | `0.996748091` |
| `2` | `2` | `0.1` | `1.27517058e-05` | `1.27517058e-05` | `0.948944673` |
| `2` | `2` | `0.05` | `1.63640789e-06` | `1.63640789e-06` | `0.974213541` |
| `2` | `2` | `0.025` | `2.07244419e-07` | `2.07244419e-07` | `0.987041532` |
| `2` | `2` | `0.0125` | `2.60751735e-08` | `2.60751743e-08` | `0.993504388` |

---

## 10. Tier III — Unified Exclusion & `OPEN` Ledger (Packages 374–381)

In strict accordance with archival discipline, every non-claim and open frontier across Packages `374–381` is preserved explicitly:

- **Explicit Exclusions (`REJECTED.md` across Packages 374–381):** (374) Zero second-order axial contrast does not imply all-orders coincidence; nonzero wave-operator forcing $`P\mathcal{B}(q/H) < 0`$ does not violate exact Noether conservation $`\partial_\mu J_3^\mu = 0`$ or imply an autonomous local charge source; ordered-limit powers do not establish fixed-parameter infinite-time decay. (375) Post-front transverse appearance alone does not prove local back-transfer (it persists at $`\lambda = 0`$ with $`S \equiv 0`$); positive local exchange $`S > 0`$ does not imply interior energy recovery or state recurrence; fixed-velocity and canonical-momentum starts differ in initial charge, projection energy, and early exchange sign; the work split depends on the explicit projection operation. (376) Nonzero incoming cubic amplitude does not guarantee positive energy inflow; single-shell reentry does not arise from direct shell collision (linear supports never overlap); large late energy-contrast ratios ($`O(\delta^{-2})`$) still represent vanishing initial-energy fractions ($`O(\epsilon^4\delta^{12})`$) and arbitrary finite sign alternations do not prove autonomous cycling. (377) Both outgoing transport rules simultaneously admit only $`F \equiv 0`$; a unimodal turning shell has one maximum of $`\lvert U\rvert`$, not a single polarization or single energy maximum; asymmetry reversal $`\delta \mapsto -\delta`$ is not equivalent to target reflection. (378) The degree-1 column has infinite total energy (finite excess work only); stable transverse optical orbits do not imply global column stability or width selection; local window balance requires subtracting the transverse area current $`B`$; work return, velocity correlation, and full nonlinear periodicity are distinct. (379) Zero total momentum does not immobilize the work distribution; linear-tail interference does not prove nonlinear binding; global spreading does not forbid local re-entry while weak-cycle acceleration bounds do not apply to open-window local mimicry. (380) Exact null-cut monotonicity inside $`\lvert z\rvert < t - a`$ does not imply stationary localization; individual front-loss bounds apply to $`D_\sigma = (w + \sigma p)/2`$ and not arbitrarily reversed full data; narrowband velocity concentration $`\delta_{\pm v_0}`$ is a continuous-spectrum measure limit, not a single bound body. (381) Releasing a truncated $`\pi`$-symmetric slice differs fundamentally from full two-shift evolution; $`O(\epsilon^6)`$ delayed centre waves do not reimburse $`O(\epsilon^4)`$ front losses and do not close an autonomous cycle at the computed order.

**Table 17 (Unified `27`-Item `OPEN` Ledger Across Packages `374–381`).**

| Open ID | Pkg | Unresolved Pure-PDE Problem | Archive Source | Status |
|---|---:|---|---|---|
| `OPEN-374.1` | 374 | Odd fourth-order axial contrast for the original Paper XCVII second-order invisible pair at fixed $`\lambda = 1/2`$ (even local wave forcing is proved, while nonzero odd contrast is proved on the compensated bump family) | `packet_374/OPEN.md` | OPEN |
| `OPEN-374.2` | 374 | Fixed $`\lambda`$ far-zone fourth-order axial asymptotics at simultaneously large $`T`$ (interchanging nested limits and infinite-time behavior at fixed nonzero $`\epsilon, \lambda`$ remain unproved) | `packet_374/OPEN.md` | OPEN |
| `OPEN-374.3` | 374 | Sixth-order axial backreaction from the returning cubic latitude wave of Paper XCVII §9 (sign and possible cancellation in the odd subtraction at $`O(\epsilon^6)`$) | `packet_374/OPEN.md` | OPEN |
| `OPEN-374.4` | 374 | Non-radial angular distribution, noise robustness, and maximal classification of second-order invisible preparations | `packet_374/OPEN.md` | OPEN |
| `OPEN-375.1` | 375 | Global work-share transfer including the outgoing front (interior-ball exchange reversal does not determine the sign integrated over all of $`\mathbb{R}^3`$) | `packet_375/OPEN.md` | OPEN |
| `OPEN-375.2` | 375 | Positive late interior back-transfer at arbitrary fixed $`\lambda \in (0, 1)`$ on long horizons (the formula $`[\epsilon^8]S = -\lambda p_T L(z^2)`$ holds at fixed $`\lambda`$, while the positive example used small $`\lambda`$) | `packet_375/OPEN.md` | OPEN |
| `OPEN-375.3` | 375 | Dynamics beyond $`\epsilon^2(1 + T)^7 \le \delta_*`$, near direct fronts, in rapidly growing windows, or for non-radial launches (global scattering vs. large-amplitude full recurrence) | `packet_375/OPEN.md` | OPEN |
| `OPEN-375.4` | 375 | Cycle-averaged work exchange and operational split independence on any putative full nonlinear cycle | `packet_375/OPEN.md` | OPEN |
| `OPEN-376.1` | 376 | Sharp upper bounds on returned energy fraction and number of distinguishable inflow episodes at fixed total energy and smoothness norm | `packet_376/OPEN.md` | OPEN |
| `OPEN-376.2` | 376 | Long-time flux fate beyond $`t \le c_*/\epsilon^2`$ at fixed small $`\epsilon`$ (existence or general exclusion of exact cycles) | `packet_376/OPEN.md` | OPEN |
| `OPEN-376.3` | 376 | Departures from the invariant radial great-circle class on quiet vacuum (non-radial data or nonvanishing exterior background) | `packet_376/OPEN.md` | OPEN |
| `OPEN-376.4` | 376 | Alternative nonlinear outgoing criteria beyond normal-coordinate transport (pointwise $`S \ge 0`$ under both normal-coordinate rules is resolved in §5 / Package 377) | `packet_376/OPEN.md` | OPEN |
| `OPEN-377.1` | 377 | Pointwise outflow and energy reentry with exact zero total internal vector charge $`\mathbf{Q} = 0`$ or prescribed full $`SO(3)`$ charge vector (local $`q_0 \neq 0`$ is forced, global cancellation remains open) | `packet_377/OPEN.md` | OPEN |
| `OPEN-377.2` | 377 | Upper bound on returned work fraction under bounded initial derivatives and long-time fixed $`\epsilon`$ dynamics (existence of repeated cycling) | `packet_377/OPEN.md` | OPEN |
| `OPEN-377.3` | 377 | Non-spherical geometry, alternative nonlinear outgoing definitions, and a full vector-profile analogue of the Package 376 non-vanishing cubic-tail theorem | `packet_377/OPEN.md` | OPEN |
| `OPEN-378.1` | 378 | Exact transition timescale of almost-complete orbital return at fixed frequency $`n`$ and axial width (separate roles of transverse leakage vs. axial dispersion) | `packet_378/OPEN.md` | OPEN |
| `OPEN-378.2` | 378 | Nonlinear retention at fixed small $`\epsilon`$ beyond linearized separation horizons | `packet_378/OPEN.md` | OPEN |
| `OPEN-378.3` | 378 | Closing or deforming the infinite degree-1 column along $`z`$ to finite total energy while managing area-return dynamics and free scale $`s`$ | `packet_378/OPEN.md` | OPEN |
| `OPEN-379.1` | 379 | Order-unity axial reentry fraction on a physically fixed slab length and long duration without shrinking $`Z \asymp 1/n`$ | `packet_379/OPEN.md` | OPEN |
| `OPEN-379.2` | 379 | Existence of full nonlinear cycles outside the weak-cycle acceleration bound (large deformations or rapid oscillations) | `packet_379/OPEN.md` | OPEN |
| `OPEN-379.3` | 379 | Asymmetric launches, full internal-charge matching, and finite-energy closed supports beyond the straight column | `packet_379/OPEN.md` | OPEN |
| `OPEN-380.1` | 380 | Long-time fixed-amplitude remnant inside a **non-expanding** disk and slab (fourth-order wake disperses while null-cut monotonicity gives no stationary lower bound) | `packet_380/OPEN.md` | OPEN |
| `OPEN-380.2` | 380 | Maximum transfer fraction at bounded pulse length/width and directional steering while also matching total spatial angular momentum | `packet_380/OPEN.md` | OPEN |
| `OPEN-380.3` | 380 | Supports with discrete transverse eigenvalues or higher topological degree (where absence of atoms and analyticity of $`S`$ must be revisited) | `packet_380/OPEN.md` | OPEN |
| `OPEN-381.1` | 381 | Full eighth-order shape-work balance after delayed-pass collision (accounting for all same-order fields, coordinate-invariant projections, and boundary fluxes beyond a single cubic-vertex term) | `packet_381/OPEN.md` | OPEN |
| `OPEN-381.2` | 381 | Non-compact delayed centre tails for general fixed-width real inputs without $`R'_F(0) \neq 0`$ or short-pulse compression (exact decay rate and arbitrary late-window lower bounds) | `packet_381/OPEN.md` | OPEN |
| `OPEN-381.3` | 381 | Long-time stability of small odd seeds on finite-amplitude $`\pi`$-symmetric evolution and fate of cycling at fixed finite amplitude | `packet_381/OPEN.md` | OPEN |

*(Archive provenance note for Table 17: `packet_374..380/OPEN.md` are bundled verbatim inside `PAPER_XCVIII_PRIMARY_INPUTS.zip`, while `packet_381/OPEN.md` is omitted from the ZIP because its item 1 names an omitted auxiliary comparison note; its exact SHA-256 digest is pinned in `manifest.json` and all three pure-PDE open questions are transcribed above without auxiliary cross-references.)*

---
