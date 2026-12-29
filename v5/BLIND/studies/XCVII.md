# Study XCVII

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. Local notation, section and equation numbers belong to this study. Verify the action and the exterior in each argument. The common starting point is [A–C](../base/CORE.md). References to original tables and computations describe the source edition. A missing line is marked below.

## 1. Model Setup, Provenance, and Epistemological Framework

### 1.1 Unmodified Pure-Root Action and Exact Conserved Currents

We study smooth classical maps $`N : \mathbb{R}^{1,3} \to S^2 \subset \mathbb{R}^3`$ ($`\lvert N\rvert = 1`$) on flat Minkowski spacetime $`(\mathbb{R}^{1,3}, \eta)`$ with signature $`(-, +, +, +)`$, governed by the unmodified, potential-free determinantal root action at $`\alpha = 0`$:

```math
\mathcal{L}_0(N, \partial N) = 1 - \sqrt{D}, \qquad D = -\det(g_{\mu\nu}) > 0, \qquad g_{\mu\nu} = \eta_{\mu\nu} + \partial_\mu N \cdot \partial_\nu N.
```

In any local orthonormal frame of $`T_{N(t,x)} S^2`$, writing $`U = \partial_t N`$, spatial columns $`N_i = \partial_i N`$ ($`i = 1, 2, 3`$), spatial pullback matrix $`C_{\mathrm{sp}} = I_2 + \sum_{i=1}^3 N_i N_i^\top`$, and spacetime pullback matrix $`M = C_{\mathrm{sp}} - U U^\top = I_2 + \partial_\mu N \otimes \partial^\mu N`$, the matrix determinant lemma gives $`D = \det M > 0`$. Defining the symmetric positive-definite unimodular matrix $`L = \sqrt{D}\,M^{-1}`$ ($`\det L = 1`$), the Euler–Lagrange PDE takes the covariant divergence form

```math
\nabla_\mu(L\,\partial^\mu N) = 0, \qquad \Pi = L U, \qquad h = 1 + e = \sqrt{\det C_{\mathrm{sp}} + \Pi^\top C_{\mathrm{sp}} \Pi}, \qquad U = \frac{C_{\mathrm{sp}}\Pi}{h}, \qquad D = \left(\frac{\det C_{\mathrm{sp}}}{h}\right)^2.
```

Equivalently, projecting the zero-mean-curvature graph equation in $`\mathbb{R}^{1,3} \times S^2`$ onto $`T_N S^2`$ gives $`g^{\mu\nu}(\partial_\mu\partial_\nu N^a + \Gamma^a_{bc}(N)\,\partial_\mu N^b \partial_\nu N^c) = 0`$ (or $`(I - N N^\top) g^{\mu\nu}\partial_\mu\partial_\nu N = 0`$ in $`\mathbb{R}^3`$). The exact vacuum-subtracted stress-energy tensor $`T^{\mu\nu}`$, spatial area-form dual vector $`B_i`$, and internal $`SO(3)`$ Noether current $`\mathbf{J}^\mu`$ are

```math
\begin{aligned}
T^{\mu\nu} &= \eta^{\mu\nu} - \sqrt{D}\,g^{\mu\nu}, & e &= T^{00} = h - 1, & S_i &= T^{0i} = -\Pi\cdot N_i, \\
B_i &= \frac{1}{2}\epsilon_{ijk} N\cdot(N_j \times N_k), & \mathbf{J}^\mu &= -\sqrt{D}\,g^{\mu\nu}\,N\times \partial_\nu N, & \mathbf{q} &= \mathbf{J}^0 = N\times \Pi,
\end{aligned}
```

satisfying $`\partial_\mu T^{\mu\nu} = 0`$ and $`\partial_\mu \mathbf{J}^\mu = 0`$ identically on every smooth solution. Because Packages `366–373` examine quiet-infinity holomorphic supports (§§2–3), periodic returning great-circle media (§§4–6), and open-space nonvanishing equatorial backgrounds (§§7–9), local section-specific notation (`a, b, c, d, f, g, h, k, p, q, u, w, A, B, C, D, F, G, H, K, L, M, P, Q, R, S, T, U, V, W, X, Y, Z`) is explicitly disambiguated at the start of every section.

### 1.2 Sealed Provenance, Curated Archive, and Two-Tier Verification Scope

This monograph is the series' first **eight-package** consolidation, uniting eight consecutive sealed preregistered primary packages (`original local review`):

- **Package 366** (`packet_366/`, sealed commit `d708ddfeecad4c64f7917384a142691c2e842e9d`, preregistration `750bdfe67a540ee99131531d148183abc88ef0b3`, stages `bb9b99e36`, `2edb8d19d`, `6f0204539`, `464754c6e`, scientific parent `e0cfbe9ff313a74536fc34dc0dbf44906b228fd9`),
- **Package 367** (`packet_367/`, sealed commit `f355200e7c9a3cd73148e384726bcb2fd9c31006`, preregistration `2ac6cd512069c00a814c212a036945f51b336894`, stages `3fb54e024`, `c3ef376df`, `af515c790`, `77ee19ff1`, scientific parent `d708ddfeecad4c64f7917384a142691c2e842e9d`),
- **Package 368** (`packet_368/`, sealed commit `8f228fc689e25fa77e8d71242e0493271ad3094e`, preregistration `53d306b4dd58d8168a806e3db27451086777be04`, stages `f972c29d9`, `35425baf6`, `4da62016c`, scientific parent `f355200e7c9a3cd73148e384726bcb2fd9c31006`),
- **Package 369** (`packet_369/`, sealed commit `3a75a0f368340eb74763f0e68217dec431ef878f`, preregistration `df0d5e0bc2bea2bbe8e55b6e6fcc3856a0cc6dfa`, stages `aed073370`, `a788b66b6`, `94d10946f`, `4ea1d1ce9`, scientific parent `8f228fc689e25fa77e8d71242e0493271ad3094e`),
- **Package 370** (`packet_370/`, sealed commit `f05d01e4f6850cd7840bd1c985580d33f1f8d14c`, preregistration `05edacd17dfb8c49b1b782d9deed1440dc65aee8`, stages `aff356598`, `4bed93eec`, `1d8f05b3e`, `5ee845af5`, scientific parent `3a75a0f368340eb74763f0e68217dec431ef878f`),
- **Package 371** (`packet_371/`, sealed commit `ee9ac817913c51226003dcf2852cad08cd90765d`, preregistration `aa17d340d566decc1ce2a87266bb904416a763df`, stages `06815c538`, `2b3b49857`, `afba28f30`, `3f9782e30`, `beae8f039`, scientific parent `f05d01e4f6850cd7840bd1c985580d33f1f8d14c`),
- **Package 372** (`packet_372/`, sealed commit `c641f99567d282614b84b7dfa484fcc89c7617ad`, preregistration `1a38bc0a49b52fdcd81ed7ab52132d8e7a93695b`, stages `ebf8fc10a`, `e059602f8`, `92bcd7a23`, `6d9897f32`, scientific parent `ee9ac817913c51226003dcf2852cad08cd90765d`),
- **Package 373** (`packet_373/`, sealed commit `6108141f50dddb470a8e596b7efb94310f42eaac`, preregistration `6fad7344573c3c5e466756cfaf6e59fe7151a79f`, stages `852a9ebc5`, `1233f5c67`, `3326d0fca`, `30db1a392`, `4fcf22023`, `c9d923927`, scientific parent `c641f99567d282614b84b7dfa484fcc89c7617ad`).

The accompanying archive `PAPER_XCVII_PRIMARY_INPUTS.zip` is a deterministic **curated primary-evidence subset** bundling **65 of 182** source `SHA256SUMS` entries (`57` clean verbatim pure-PDE `.md` derivations, open ledgers, exclusion records, and numerical summaries plus all `8` clean verbatim primary numerical certificates `packet_366..373/raw/data.json`), together with all `8` clean verbatim package `SHA256SUMS` manifests and root `manifest.json` (`74` ZIP members total, fixed UTC timestamp `2026-12-16 00:00:00`, `extra_len=0`, zero macOS resource forks, zero staging placeholders). All `117` omitted entries (one glossary-linked setup file per package summarized in Sections 2–9, two internal sign-correction notes `packet_370/SIGN.md` and `packet_373/SIGN.md` whose corrected signs are explained in Sections 6 and 9, workflow-linked plans/readmes/reproduction/table/vocabulary notes, `INPUTS.sha256`, `source table`, and `science/*` scripts) are itemized by exact SHA-256 and concise neutral reason in `manifest.json`. None of the eight bundled `raw/data.json` files contains any auxiliary peer-comparison arrays.

**Honest scope of independent recomputation vs. primary-archive audit (`verify_paper_xcvii.py`):**

- **Recomputed independently from scratch in pure Python stdlib:**
  - *Package 366:* **100%** of the `9` shape-integral rows via analytical angular averaging + Gauss–Legendre radial quadrature (`a ∈ {-0.8, 0.0, 0.8}`), both `3×3` determinants (`det[1,C,I]`, `det[1,k,B]`), exact Experiment A & B plateau budgets/sensitivities, exact cost projection identity $`W_{\mathrm{ang}}\mathcal{R} = Q_3^2`$, and **100%** of the `72` curved-support bending states (`pdot`, `acc`, defect rates, `M_*`, and lower bound $`m(f)`$).
  - *Package 367:* **100%** of the `28` paired `(base, boost)` `4×4` Lorentzian states (`56` states via pure-stdlib `4×4` inverse & determinant), **100%** of the `4` static equal-`(e, S)` pairs, `4` incompatible kinematic circles, `4` equal-tensor input pairs, `4` leading meeting pairs, `4` Jacobian determinants, `48` curved-support `t²` theoretical coefficients, `24` conformal-Hopf quartic predictions, and `3` Hopf volume integrals ($`16\pi^2, 8\pi^2, 16\pi^2/5`$ + pure-stdlib `n = 12, 20` Gauss–Legendre verification).
  - *Package 368:* **100%** of the exact returning-wave parameters (`L/H = \langle\cos(\epsilon\cos u)\rangle` via pure-stdlib Gauss–Legendre quadrature, $`c^2 = \frac{1}{2}(1 - L^2/H^2)`$, $`c_3 = \sqrt{1 - c^2}`$, universal Gram matrix $`G`$, exact $`\min D = \cos^2(0.64)`$, $`X(0, 0)`$, all `6` `flux` slope matrices, `clock` derivatives, all `24` long-wave analytical limits, and all `48` small-amplitude scale-crossover limits).
  - *Package 369:* **100%** of the `72` exact Akhmediev-breather evaluations ($`n = 32, 64, 128`$, $`p \in \{1/2, 1/\sqrt{3}, 1/\sqrt{2}\}`$, all `9` Fourier bands, `pair`/`one`, signed exchange source), **100%** of the `8` delayed two-channel breather evaluations, and **100%** of the `3` endpoint spacetime-area formulas.
  - *Package 370:* **100%** of the `7` adjoint & local-flux projection formulas (plus pure-stdlib `n = 64` Gauss–Legendre verification matching `projections[0]`), and **100%** of the analytical targets (`cuts`, pure-stdlib DFT `balance`, `quadratures`, `work`, exact $`H(f)`$, corrected vs. old-sign $`M`$, global winding, and rim contour degree) across all `12` `evolution` runs.
  - *Package 371:* **100%** of the `27` pointwise initial-data `4×4` Lorentzian state triples (`81` `4×4` states across `pos`, `flip`, `other`), **100%** of the `clock` transcendental root & delay-gap identities, and **100%** of the `flows` homogeneous polar-flip $`J_x`$ quadratures (`n = 32, 64, 128`), Lorentz boost identities at $`v = 0.83`$, and exact closed-form cylinder formula.
  - *Package 372:* **100%** of the `6` `audit_start` exact `4×4` null-wave initial states, **100%** of the `2` `currents` second-order `4×4` metric inversions + Richardson extrapolations, **100%** of the `3` `circle` closed-form formulas + pure-stdlib `n = 16, 64` circle quadratures, **100%** of the `4` `volume` exact formula values + pure-stdlib Gauss–Legendre verification, and the coarse `n = 24` `radial` shell mass, contact, moments, and `planes` integral.
  - *Package 373:* **100%** of the `local` full-metric cubic latitude inversion + product rule + Richardson extrapolation, the coarse `n = 24` nested-shell mass, neutral sine integrals, hidden check, contact, moments `M_0, M_1, N_0, N_1`, leading $`T^2 C`$, and all `5` scaled `112`/`122` series evaluations, plus **100%** of the `outer` corrected-vs.-old-sign `H_22` second-derivative stencil checks.
- **Audited directly against archived `raw/data.json`:** the `2D` Cartesian plane quadratures (`n = 16, 24, 32`) and finite-step `bend` traces of Package 366; the `moments` (`n = 64, 96, 128`), finite-difference `jac`/`bend`/`local` stencils, and `n = 32` volume quadrature of Package 367; the `fields` spatial-temporal grids (`n = 32, 64, 128`), `clock` roots, and DOP853 Floquet monodromy spectra (`n = 4, 7`, `24` `long` + `48` `small` runs) of Package 368; the `18` fourth-order split-step PDE evolutions (`n = 64, 128`) and `8` `12×12` full-graph residual checks of Package 369; the fine `n = 128, 256` projection quadratures and `12` 2D RK4 split-step envelope evolutions (`32×12`, `48×20`) of Package 370; the 3D `seeds` bump quadratures (`n = 32, 64, 128`), `9` 3D Gauss–Hermite `kernel` quadratures (`n = 8, 14, 20`), and numerical cylinder face quadratures of Package 371; the `n = 256` circle quadrature and fine `n = 48, 96` radial shell series & direct retarded stencils of Package 372; and the fine `n = 48, 96` `rows` series, `points` `H_12`/`H_11` direct convolution stencils, and `n = 48` `outer` `H_22` direct convolution stencils of Package 373.

> [Line omitted in this extract.]

---

<a id="p366"></a>
## 2. Package 366: Internal-Sign Transport Without Sectional Spatial Angular Momentum, Conformal Sensitivity, and Curved-Support Loss

### 2.1 Tier I — Exact Continuum Theorems (Package 366 `IDENTITY.md`, `SUPPORT.md`, `PATH.md`, `DISK.md`, `COST.md`, `BEND.md`)

Let $`(t, x, y, s)`$ be flat coordinates with $`z = x + i y = \rho e^{i\phi}`$ and characteristic variable $`u = t - s`$. Consider exact unidirectional holomorphic waves on $`\mathbb{R}^{1,3}`$ with quiet transverse infinity $`p_\infty = -e_3`$:

```math
N(t, x, y, s) = \frac{(2\mathrm{Re}\,W,\, 2\mathrm{Im}\,W,\, 1 - \lvert W\rvert^2)}{1 + \lvert W\rvert^2}, \qquad W = W(z, u),
```

where for each $`u`$, $`W(\cdot, u)`$ is a rational holomorphic map of degree $`d > 0`$ constant outside a compact interval of $`u`$ (returning to the same map at both ends), with decay $`N - p_\infty = O(\rho^{-3})`$ (preserved under $`\partial_u`$ and improved by one power of $`\rho^{-1}`$ per Cartesian transverse derivative). Writing $`U = N_u`$, $`F_{\mu\nu} = N\cdot(N_\mu \times N_\nu)`$, and $`f = F_{xy}`$, transverse holomorphicity gives $`N_y = N \times N_x`$ and $`\lvert N_x\rvert^2 = \lvert N_y\rvert^2 = f`$, while $`\partial_s N = -U`$ cancels the temporal and longitudinal squares in $`M = (1 + f)I_2`$; hence $`\sqrt{D} = 1 + f`$, $`\Pi = U`$, and **every smooth path** $`u \mapsto W(\cdot, u)`$ is an exact global solution of the full pure-root PDE (infinite static support energy $`4\pi d`$ per unit $`s`$, finite excess energy $`\mathcal{E}(u) = \int_\perp \lvert U\rvert^2\,dx\,dy`$). Pointwise and per cross-section:

```math
\begin{aligned}
e &= f + \lvert U\rvert^2, & S_i &= -U\cdot N_i, & S_s &= \lvert U\rvert^2, & T_{si} &= S_i \;\; (i = x, y, s), \\
\mathbf{q}_{\mathrm{loc}} &= \mathbf{j}_s = N\times U, & (F_{ys}, F_{sx}) &= -(S_x, S_y), & f_u + \partial_x S_x + \partial_y S_y &= 0, \\
\mathbf{q}(u) &= \int_\perp N\times U\,dx\,dy, & l(u) &= \int_\perp (x S_y - y S_x)\,dx\,dy = -\int_\perp U\cdot N_\phi\,dx\,dy = \int_\perp \rho F_{u\rho}\,dx\,dy,
\end{aligned}
```

with total conserved packet moments $`\mathbf{Q} = \int \mathbf{q}\,du`$ and $`J_s = \int l\,du`$ (identical to the total flux across any transverse plane). Set $`K = e_3 \times N`$, $`I = \int_\perp \lvert K\rvert^2`$, $`C = \int_\perp K\cdot N_\phi = 2\int_\perp(1 + N_3) > 0`$, $`G = \int_\perp \lvert N_\phi\rvert^2 = \int_\perp \rho^2 f`$, $`k = C/G`$, and $`B = I - C^2/G \ge 0`$ (with $`0 < I < C`$, $`C^2 \le I G`$, and $`B > 0`$ whenever $`W`$ is not a monomial).

**Theorem 2.1 (Area-Movie Obstruction, Exact Zero $`l`$ Axial Sign Transport, Instantaneous Finite-Aperture Conformal Sensitivity, and Optimal Angular Cost).**

1. *(Lost-coordinate obstruction and conformal sensitivity.)* Two holomorphic paths of the above class with identical transverse area movie $`f(x, y, u)`$ differ solely by an axial target rotation $`R_3(\beta(u))`$ ($`\widetilde{q} - q = I\beta'`$, $`\widetilde{l} - l = -C\beta'`$, $`\widetilde{S}_\perp - S_\perp = \beta'(-\partial_y N_3, \partial_x N_3)`$, where $`q = e_3\cdot\mathbf{q}`$). Consequently, fixing both the full area movie $`f(x, y, u)`$ and the time-resolved sectional spatial moment $`l(u)`$ uniquely determines $`q(u)`$ (making axial sign reversal impossible) and yields $`\lvert \Delta Q_3\rvert \le \sup_u(I/C)\int\lvert\Delta l\rvert\,du`$; for static $`f`$ with $`J_s = 0`$, $`Q_3 = 0`$, and for any circular monomial $`W = z^d`$, $`l = -d q`$ identically even outside the unidirectional class. Acting on an entire holomorphic path by the oriented conformal target flow $`Z_a = -\nabla_{S^2}(a\cdot N) + (p_\infty \times a)\times N`$ (which fixes $`p_\infty`$ and gives $`W \mapsto e^\lambda W`$ for $`a = e_3`$, $`W - \lambda, W - i\lambda`$ for $`e_1, e_2`$) with $`\kappa = a\cdot(N\times dN)`$ yields for **every** fixed bounded aperture $`W_{\mathrm{ap}} \subset \mathbb{R}^2`$ with outward normal $`n`$ and arc length $`d\sigma`$ the instantaneous single-section identity
   ```math
   \left.\partial_\lambda l_{W_{\mathrm{ap}}}\right|_0 = 2 a\cdot \mathbf{q}_{W_{\mathrm{ap}}} + \oint_{\partial W_{\mathrm{ap}}} \bigl[(-y, x)\cdot n\,(a\cdot U) - (x, y)\cdot n\,\kappa_u\bigr]\,d\sigma,
   ```
   and over the full plane under the $`O(\rho^{-3})`$ decay (or $`O(\rho^{-p})`$, $`p > 1`$ for $`a = e_3`$) the exact instantaneous and integrated identities $`\partial_\lambda l\rvert_0 = 2 a\cdot\mathbf{q}`$ and $`2 a\cdot\mathbf{Q} = \partial_\lambda J_s\rvert_0`$. On a centered disk, the first boundary term vanishes while the second generally persists and can exceed $`2 a\cdot\mathbf{q}`$, reversing the apparent sign if omitted.
2. *(Two closed non-winding degree-3 realizations and optimal angular cost.)* For $`W(z, u) = e^{a(u) + i\beta(u)} P(e^{i\gamma(u)} z)`$ with $`P(z) = z^3 - z`$ (degree $`d = 3`$, $`\pi`$-rotation symmetry enforcing zero transverse $`q_1, q_2`$ and transverse momentum/dipole moments in every section), the real-analytic functions $`I(a), C(a), G(a), k(a), B(a)`$ satisfy $`C_a = -2I`$, $`G_a = -2C`$, $`k_a = -2B/G < 0`$, with limits $`I/C \to 1/3, k \to 1/3, B \to 0`$ as $`a \to -\infty`$ and $`I/C \to 1, C, I, B, k \to 0`$ as $`a \to +\infty`$. Hence neither $`I(C)`$ nor $`B(k)`$ is affine on any open interval of $`a`$, so three levels $`a_1, a_2, a_3`$ give nonzero determinants $`\det[1, C, I]`$ and $`\det[1, k, B]`$. Setting $`V(h) = (h_2 - h_3, h_3 - h_1, h_1 - h_2)`$ on three $`a`$-plateaus with smooth compactly supported transitions and zero net angle shifts ($`\Delta a = \Delta\beta = \Delta\gamma = 0`$):
   - *Experiment A (identical movie, zero net $`J_s`$):* $`\gamma \equiv 0`$, $`(\Delta\beta_i) = b\,V(C)`$ yields $`J_s = 0`$, $`Q_3 = b\,I\cdot V(C) \neq 0`$, while flipping $`b \mapsto -b`$ preserves $`f, N_3, e, S_s`$ **pointwise at all times** and all global spatial budgets (differing in $`l(u)`$ and $`S_\perp`$).
   - *Experiment B (exact zero sectional $`l(u) \equiv 0`$):* $`(\Delta\beta_i) = b\,V(k)`$, $`\gamma' = -k(a)\beta'`$ yields $`l(u) \equiv 0`$ in every cross-section and $`Q_3 = b\,B\cdot V(k) \neq 0`$, while flipping $`b \mapsto -b`$ preserves $`\mathcal{E}(u)`$ and all integral spatial budgets (differing in pattern orientation $`f`$).
   - *Exact angular cost:* Along any fixed smooth non-constant $`a(u)`$ on an interval of length $`T`$ with $`l(u) \equiv 0`$ and $`\int v = \int k v = 0`$ ($`v = \beta'`$), the excess angular work $`W_{\mathrm{ang}} = \int B v^2\,du`$ (above $`\int I(a')^2\,du`$) obeys the exact sharp bound
   ```math
   \lvert Q_3\rvert^2 \le \mathcal{R}\,W_{\mathrm{ang}}, \qquad \inf_{Q_3\text{ fixed}} W_{\mathrm{ang}} = \frac{Q_3^2}{\mathcal{R}}, \qquad \mathcal{R} = \min_{p, h\in\mathbb{R}} \int \frac{(B - p - h k)^2}{B}\,du > 0,
   ```
   achieved in $`L^2`$ by $`v = Q_3(B - p - h k)/(B\mathcal{R})`$ and approximated arbitrarily closely by compactly supported smooth speeds; stretching the pulse interval by $`\lambda`$ preserves $`Q_3`$ while reducing $`W_{\mathrm{ang}}`$ by $`\lambda^{-1}`$ (no quantized charge floor without fixing duration).

*Proof sketch.* Local oriented isometry of equal-area holomorphic maps on $`S^2`$ fixing $`p_\infty`$ yields $`R_3(\beta(u))`$. For the conformal flow, $`\delta F = 2(a\cdot N) F = d\kappa`$ gives pointwise $`\partial_\lambda(\rho F_{u\rho})\rvert_0 = 2\kappa_u + \partial_\phi(a\cdot U) - \mathrm{div}_\perp((x, y)\kappa_u)`$; integrating over $`W_{\mathrm{ap}}`$ yields the boundary identity. For $`W = e^{a+i\beta}P(e^{i\gamma}z)`$, $`q = B\beta' - k l`$, $`l = -C\beta' - G\gamma'`$, $`\mathcal{E} = I(a')^2 + B(\beta')^2 + l^2/G`$, and Cauchy–Schwarz against the weighted orthogonal projection $`B - p - h k`$ proves the exact cost infimum. $`\square`$

**Theorem 2.2 (First-Step Curvature Loss on a Curved Support Tube and Meridional Global Closure Obstruction).**
*At any regular point ($`D > 0`$) with orthonormal spatial axes $`(x, y, \ell)`$, derivatives $`X = N_x, Y = N_y, V = N_\ell, U = N_t`$, $`f = N\cdot(X\times Y)`$, $`C_0 = I + X X^\top + Y Y^\top`$, $`g_0 = \det C_0`$, $`S_\ell = -\Pi\cdot V`$, and sign $`\sigma = \pm 1`$:*

1. *(Pointwise unidirectional excess.)* The excess $`\mathcal{D} = e - \sigma S_\ell - f`$ satisfies
   ```math
   \mathcal{D} \ge \sqrt{g_0} - 1 - f = \frac{\lvert X + N\times Y\rvert^2}{\sqrt{g_0} + 1 + f} \ge 0,
   ```
   vanishing if and only if both defects vanish: $`D_c = X + N\times Y = 0`$ and $`D_v = U + \sigma V = 0`$.
2. *(Mandatory second-order loss on any curved support tube.)* Along any smooth space curve of arc length $`s`$ with parallel normal frame $`(x, y)`$, metric $`dx^2 + dy^2 + H^2 ds^2`$ ($`H = 1 - \kappa_1 x - \kappa_2 y > 0`$), $`V = H^{-1} N_s`$, $`b = \nabla_\perp\log H`$, $`Z = b_1 X + b_2 Y`$, $`A = 1 + f`$, and $`w = \lvert V\rvert^2 / A`$, if $`D_c = D_v = 0`$ on an open initial patch, free evolution under the pure-root PDE gives
   ```math
   \begin{aligned}
   \nabla_t D_c &= \sigma(b_1 V + b_2 N\times V), & \nabla_t D_v &= \frac{1 - w}{1 + w} Z, & \left.\frac{\partial \Pi}{\partial U}\right|_{U = -\sigma V} &= (1 + w)I_2, \\
   \mathcal{D}(t) &= \frac{t^2}{2}\,\lvert b\rvert^2\!\left[w + \frac{f(1 - w)^2}{1 + w}\right] + O(t^3) \ge \frac{t^2}{2}\,\lvert b\rvert^2 m(f) + O(t^3),
   \end{aligned}
   ```
   where $`m(f) = f`$ for $`f \le 1/3`$ and $`m(f) = 4\sqrt{f(1 + f)} - 1 - 4f > 0`$ for $`f > 1/3`$ (the minimizing value is $`w=\max\{0,2\sqrt{f/(1+f)}-1\}`$). Whenever $`\lvert b\rvert > 0`$ and $`f + \lvert V\rvert^2 > 0`$, the quadratic coefficient is **strictly positive** for each such longitudinal speed and either sign (even at $`w = 1`$ where $`\nabla_t D_v = 0`$, $`\nabla_t D_c \neq 0`$).
3. *(Circular-ring meridional holomorphicity obstruction.)* No non-constant smooth map on $`\mathbb{R}^3`$ can satisfy $`N_r + N \times N_z = 0`$ on all circular meridians up to the symmetry axis $`r = 0`$: opposite azimuths force $`N_r = N_z = 0`$ on the axis, whence Schwarz reflection forces constancy on every connected meridian.

*Proof sketch.* Strict convexity of $`1 + e + \sigma\Pi\cdot V`$ attains its minimum $`\sqrt{g_0}`$ at $`U = -\sigma V`$. Differentiating $`X + N\times Y = 0`$ along $`s`$ yields $`\nabla_t D_c`$, while the graph-metric trace $`-(1 + w)\nabla_t U + 2 w L + (1 - w)(L + Z) = 0`$ ($`L = H^{-1}\nabla_s^{S^2} V`$) gives $`\nabla_t D_v`$. Expanding $`\mathcal{D}`$ around its smooth minimum $`D_c = D_v = 0`$ with Hessian $`M_* = (1 + w)I_2`$ gives $`\mathcal{D}(t)`$. $`\square`$

### 2.2 Tier II — Verified Numerical Certificates (Package 366 `raw/data.json`, Tables 1–2)

All shape invariants ($`a \in \{-0.8, 0.0, 0.8\}`$), both `3×3` determinants, Experiment A & B plateau formulas, cost projection $`W_{\mathrm{ang}}\mathcal{R} = Q_3^2`$, and all `72` curved-support bending states are recomputed from scratch in pure Python stdlib; the `2D` Cartesian plane quadratures (`n = 16, 24, 32`) and finite-step `bend` traces are audited directly against `packet_366/raw/data.json`.

**Table 1 (Package 366 — Degree-3 Holomorphic Shape Invariants, Determinants, Three-Plateau Experiments A & B, and Optimal Angular Cost).**
*Shape invariants at $`n = 32`$ (exact area $`12\pi = 37.6991118431`$, `shape integrals` residual $`\le 1.202 \times 10^{-9}`$, `24 -> 32` grid diff $`\le 5.685 \times 10^{-14}`$, weight derivatives $`\le 8.000 \times 10^{-10}`$); determinants $`\det[1, C, I] = 0.132921243273`$, $`\det[1, k, B] = 0.0432974115526`$. Experiment A & B totals at $`b = 0.1`$ (`oriented determinant` $`\le 3.967 \times 10^{-11}`$, `integral sensitivity` $`\le 1.213 \times 10^{-10}`$, `same movies` in A $`\le 8.527 \times 10^{-14}`$, `section spin` in B $`\le 8.941 \times 10^{-13}`$). Optimal cost projection at $`a(u) = 0.8\cos(2\pi u)`$, $`Q_3 = 1`$ (`minimum work` $`\le 1.297 \times 10^{-12}`$, `closed rotations` $`\le 6.840 \times 10^{-14}`$).*

| Block / Case | Param. (`a` / `n`) | Col 1 ($`I`$ / $`Q_3`$ / $`p`$) | Col 2 ($`C`$ / $`J_s`$ / $`h`$) | Col 3 ($`G`$ / $`W_{\mathrm{ang}}`$ / $`\mathcal{R}`$) | Col 4 ($`k`$ / $`\frac{1}{2}\partial_\lambda J_s`$ / $`W_{\min}`$) | Col 5 ($`B`$ / Status) |
|---|---:|---:|---:|---:|---:|---:|
| Shape (`n=32`) | `-0.8` | `8.95811460988` | `24.9151497844` | `80.6748182221` | `0.308834284768` | `1.2634621463` |
| Shape (`n=32`) | `0` | `5.55896198292` | `13.5527049607` | `50.6213478972` | `0.267727066222` | `1.93053604442` |
| Shape (`n=32`) | `0.8` | `3.42323006859` | `6.45263696137` | `35.068574009` | `0.184000551597` | `2.23594130845` |
| Exp. A (`b=0.1`) | `16` | `-0.013292124367` | `-3.69926311805e-12` | `27.8839597532` | `-0.0132921242457` | `det = 0.132921243273` |
| Exp. A (`b=0.1`) | `24` | `-0.0132921243273` | `-1.33226762955e-14` | `27.8839597533` | `-0.0132921242901` | identical $`f, e, S_s`$ |
| Exp. A (`b=0.1`) | `32` | `-0.0132921243271` | `-8.881784197e-15` | `27.8839597533` | `-0.0132921242901` | $`J_s = 0`$ exact |
| Exp. B (`b=0.1`) | `16` | `-0.0043297411554` | `8.94063469092e-13` | `0.000427197672486` | `-0.00432974114529` | `det = 0.0432974115526` |
| Exp. B (`b=0.1`) | `24` | `-0.00432974115526` | `1.53956708493e-17` | `0.000427197672486` | `-0.00432974115521` | $`l(u) \equiv 0`$ exact |
| Exp. B (`b=0.1`) | `32` | `-0.00432974115526` | `1.30104260698e-18` | `0.000427197672486` | `-0.00432974115535` | $`l(u) \equiv 0`$ exact |
| Cost (`Q_3=1`) | `32` | `3.97737018817` | `-8.34037369651` | `0.00909582612502` | `109.94053605` | $`W_{\min}\mathcal{R} = 1`$ |

**Table 2 (Package 366 — Finite-Aperture Conformal Sensitivity at $`n = 32`$ and Curved-Support Second-Order Bending Loss at $`b = (-0.12, 0.16), \sigma = +1`$ ).**
*Top block: finite-aperture identity $`\partial_\lambda l_W\rvert_0 = 2 q_i + \text{Rim}_1 - \text{Rim}_2`$ for $`W = z^3 - z + 0.4 + 0.3i`$ on centered disks (`r = 0.7, 1.4, ∞`) and offset disk (`center = 0.35 - 0.2i, r = 0.7`); `vector derivative` residual $`\le 2.675 \times 10^{-10}`$, `side term` $`\le 8.327 \times 10^{-16}`$, `window grids` $`\le 1.777 \times 10^{-10}`$. Notice on centered $`r = 0.7`$, axis 3 has $`q_3 = +1.08619525449 > 0`$ yet $`\partial_\lambda l_W = -0.225434476009 < 0`$ because $`\text{Rim}_2 = 2.39782498501 > 2 q_3`$. Bottom block: curved-support rates & second derivative of $`\mathcal{D}(t)`$ across all 72 states (`defect rates` $`\le 1.111 \times 10^{-16}`$, `momentum derivative` $`\le 8.882 \times 10^{-16}`$, `bending loss` $`\le 1.850 \times 10^{-7}`$).*

| Aperture / Curv. | Param. (Axis / $`w`$) | $`q_i`$ / $`D_{c1}'`$ | Rim 1 / $`D_{v1}'`$ | Rim 2 / $`D_{v2}'`$ | $`\partial_\lambda l`$ / Obs. $`\mathcal{D}''`$ | Pred. $`\mathcal{D}''`$ / Bound $`\lvert b\rvert^2 m(f)`$ |
|---|---:|---:|---:|---:|---:|---:|
| `edge r=0.7` | `1` | `-0.157854140895` | `0` | `0.288045714993` | `-0.60375399677` | exact rim-2 |
| `edge r=0.7` | `2` | `-0.175947324639` | `0` | `-0.100624789796` | `-0.251269859497` | exact rim-2 |
| `edge r=0.7` | `3` | `1.08619525449` | `0` | `2.39782498501` | `-0.225434476009` | sign flip |
| `edge r=1.4` | `3` | `4.16271091772` | `0` | `5.42067742087` | `2.90474441438` | exact rim-2 |
| `edge r=∞` | `1` | `0.210360039122` | `0` | `0` | `0.420720078154` | $`2 q_1`$ |
| `edge r=∞` | `2` | `0.00340301555755` | `0` | `0` | `0.00680603111647` | $`2 q_2`$ |
| `edge r=∞` | `3` | `5.76729832564` | `0` | `0` | `11.5345966513` | $`2 q_3`$ |
| `offset r=0.7` | `1` | `-0.0883632497567` | `0.247075032092` | `-0.251414724323` | `0.3217632569` | both rims |
| `offset r=0.7` | `2` | `-0.243487755393` | `-0.0325132639104` | `0.290756903612` | `-0.810245678307` | both rims |
| `offset r=0.7` | `3` | `0.936009826366` | `0` | `2.27168166628` | `-0.399662013534` | sign flip |
| `bend a=0.4` | `0` | `0` | `-0.048` | `0.064` | `0.00639998730241` | `0.0064` / `0.0064` |
| `bend a=0.4` | `0.35` | `-0.127436258577` | `-0.0231111111111` | `0.0308148148148` | `0.0160029461904` | `0.016002962963` / `0.0064` |
| `bend a=0.4` | `1` | `-0.215406592285` | `0` | `0` | `0.0400000060852` | `0.04` / `0.0064` |
| `bend a=1.2` | `0` | `0` | `-0.144` | `0.192` | `0.0575999971624` | `0.0576` / `0.0295135875548` |
| `bend a=1.2` | `0.35` | `-0.184824240834` | `-0.0693333333333` | `0.0924444444444` | `0.0320266757559` | `0.0320266666667` / `0.0295135875548` |
| `bend a=1.2` | `1` | `-0.312409987036` | `0` | `0` | `0.0399999811052` | `0.04` / `0.0295135875548` |
| `bend a=1.2` | `2` | `-0.441814440687` | `0.048` | `-0.064` | `0.099199815029` | `0.0992` / `0.0295135875548` |

---

<a id="p367"></a>
## 3. Package 367: Intrinsic Lorentz-Invariant Strain, Fourth-Order Static Hopf Deformation, and Closed-Fibre Zero-Strain Lifetimes

### 3.1 Tier I — Exact Continuum Theorems (Package 367 `MEASURE.md`, `BEND.md`, `REST.md`, `DATA.md`, `LIFETIME.md`, `LIMIT.md`)

To remove the fixed geometric tube axis of Section 2, minimize the pointwise unidirectional excess $`e - n\cdot(B + \sigma S)`$ over **all** unit vectors $`n \in S^2`$ at each spacetime event (using $`S\cdot B = 0`$ since $`d_x N(B) = 0`$):

```math
\delta = \min_{\lvert n\rvert = 1}\bigl(e - n\cdot(B + \sigma S)\bigr) = e - \sqrt{\lvert B\rvert^2 + \lvert S\rvert^2} \ge 0.
```

Introducing the Lorentz- and target-isometry-invariant **intrinsic strain scalar** $`X`$ via the eigenvalues $`0 < \lambda_1 \le \lambda_2`$ of $`M = I_2 + \partial_\mu N \otimes \partial^\mu N`$ and the tensor $`H^\mu{}_\nu = \delta^\mu{}_\nu - T^{\mu\alpha}\eta_{\alpha\nu}`$ ($`\det H = D`$):

```math
X = \mathrm{tr}\,L - 2 = \frac{e^2 - \lvert S\rvert^2 - \lvert B\rvert^2}{1 + e} = \frac{(\sqrt{\lambda_1} - \sqrt{\lambda_2})^2}{\sqrt{D}} = \mathrm{tr}\,H - 2\sqrt{\det H} - 2 \ge 0.
```

For $`e > 0`$, $`\delta = (1 + e) X / (e + \sqrt{\lvert B\rvert^2 + \lvert S\rvert^2})`$, so $`\delta = 0 \iff X = 0 \iff \partial_\mu N \otimes \partial^\mu N = m I_2`$ ($`m \ge 0`$; $`m < 0`$ is impossible in signature $`(-, +, +, +)`$, $`m = 0`$ forces total rank $`\le 1`$, and $`m > 0`$ forces spatial rank `2`).

**Theorem 3.1 (Curved-Support Second-vs.-Fourth-Order Strain, Static Hopf Coarea Bound, and Data Sufficiency vs. Two-Ball Ambiguity).**

1. *(Moving vs. static curved-support strain.)* For the moving case use the tube of Theorem 2.2 with $`D_c=D_v=0`$ on an open initial patch. This implies $`X(0)=0`$. Write $`A = 1 + f`$, $`w = \lvert V\rvert^2 / A`$, and identify $`P = N_x`$, $`R = N_y`$, $`V = H^{-1} N_s`$, and $`U = N_t`$ as complex scalars in an oriented parallel orthonormal tangent frame of $`T_N S^2`$ (with $`N \times`$ acting as $`i`$), choosing $`P=\sqrt f,\ R=i\sqrt f,\ U=-\sigma V`$ at the point initially. Set $`Z = P^2 + R^2 + V^2 - U^2`$ ($`X = \lvert Z\rvert^2 / (\sqrt{D}(\mathrm{tr}\,M + 2\sqrt{D}))`$):
   - *Moving longitudinal support ($`w > 0`$):* $`Z_t = 4\sigma\sqrt{f}\,\beta V / (1 + w)`$ ($`\beta = b_1 + i b_2`$), giving the following expansions after optimal pointwise axis rotation. The quadratic strain coefficient is strictly positive exactly when $`f>0`$ and $`\lvert b\rvert>0`$ in this moving case:
     ```math
     X(t) = \frac{4 f \lvert b\rvert^2 w}{A(1 + w)^2}\,t^2 + O(t^3), \qquad \delta(t) = \frac{2 f \lvert b\rvert^2 w}{(1 + w)(f + A w)}\,t^2 + O(t^3) \quad (e(0) > 0).
     ```
   - *Static start ($`U = X = 0`$ on an open initial region):* With no tube prescribed, at every regular point ($`f = \lvert B\rvert = e > 0`$, unit fibre tangent $`\tau = B/\lvert B\rvert`$, curvature $`\kappa = (\tau\cdot\nabla)\tau`$), $`S_t = f\kappa`$ rotates the optimal axis at rate $`\sigma\kappa`$, cancelling the entire fixed-axis $`O(t^2)`$ excess; the quartic strain coefficient is positive wherever the curvature is nonzero:
     ```math
     X(t, x) = \frac{f^2}{(1 + f)^2}\,\lvert\kappa\rvert^4 t^4 + O_x(t^6), \qquad \delta(t, x) = \frac{f}{2(1 + f)}\,\lvert\kappa\rvert^4 t^4 + O_x(t^6),
     ```
     while for any compactly supported spatial weight $`\psi`$, $`\frac{d^2}{dt^2}\int \psi e\rvert_0 = -\int f\,\nabla^2\psi(\tau, \tau)`$ (giving limit $`-E`$ for cutoff $`\psi_R = \lvert x\rvert^2/2`$ as $`R \to \infty`$ after differentiation).
2. *(Global static Hopf coarea lower bound.)* For any smooth finite-energy map with $`U = X = 0`$ everywhere at $`t = 0`$, constant quiet infinity, and surjective image on $`S^2`$ (in particular $`H_{\mathrm{Hopf}} \neq 0`$), defining the tensor-computable energy-dominated functional $`D_*(t) = \int e\,\min\bigl(1, (1 + e)^2 X / e^2\bigr)\,d^3x`$ with integrand set to zero at $`e=0`$, Fatou's lemma, Hölder's inequality, and Fenchel's theorem ($`\oint \lvert\kappa\rvert\,d\ell \ge 2\pi`$ on every closed fibre) enforce
   ```math
   \liminf_{t\to 0} \frac{D_*(t)}{t^4} \ge \int_{f > 0} f\lvert\kappa\rvert^4\,d^3x \ge \frac{1}{E^3}\!\left(\int_{f > 0} f\lvert\kappa\rvert\,d^3x\right)^4 \ge \frac{(8\pi^2)^4}{E^3}.
   ```
   On the smooth global conformal $`H_{\mathrm{Hopf}} = 1`$ static start $`W = 2(x + iy)/(2z + i(\lvert x\rvert^2 - 1))`$ ($`f = 16/(1 + \lvert x\rvert^2)^2`$, $`E = 16\pi^2`$, $`\mathbf{P} = \mathbf{J} = \mathbf{Q} = 0`$), $`\int f\lvert\kappa\rvert^4\,d^3x = 16\pi^2/5`$ (sharpening the general bound $`\pi^2`$), while on the unit circle $`X(t) = \frac{16}{25} t^4 + O(t^6)`$.
3. *(Initial-data sufficiency vs. equal-tensor future ambiguity.)* Pointwise $`(e, S)`$ does not determine instantaneous $`X`$ (explicit static $`\Pi = 0`$ counterexample with identical $`(e, S)`$ and distinct $`X`$). Full $`T^{\mu\nu}`$ determines $`X`$ pointwise everywhere and, on any **connected** open region of spatial rank `2`, recovers $`(N, U)`$ up to one constant target isometry, fixing future $`X`$ uniquely throughout the domain of dependence. On **disconnected** supports, two unit balls at $`(R, 0, 0)`$ and $`(0, R, 0)`$ ($`R > \sqrt{2}`$) with identical initial map $`N \equiv e_3`$, $`\Pi = \epsilon p(s) d_i`$, $`p(s) = -2A'(s)/s`$ ($`A \in C_c^\infty(-1, 1)`$ even, $`\int_0^1 A = 0`$, $`A(0) A''(0) \neq 0`$) have identical initial $`(N, T^{\mu\nu}, F_{\mu\nu})`$ and identical global $`(E, \mathbf{P}, \mathbf{J}, \mathbf{Q})`$ for parallel ($`d_1 = d_2`$) vs. orthogonal ($`d_1 \perp d_2`$) velocities, yet near the meeting event $`(R, 0)`$ the implicit function theorem (nondegenerate triangular Jacobian with diagonal $`A''(0)/R, -2 A(0)^2/R^5`$) gives an $`O(\epsilon^2)`$-shifted event where $`X_\perp = \delta_\perp = 0`$ **exactly** at rank `2` while $`X_\parallel = \epsilon^4 A(0)^4/R^8 + O(\epsilon^6) > 0`$ and $`\delta_\parallel = \epsilon^2 A(0)^2/R^4 + O(\epsilon^4) > 0`$.

*Proof sketch.* Part (1) uses $`Z_{tt} = 2\sqrt{f}(\nabla_x + i\nabla_y)\mathcal{A} - 2\mathcal{A}^2`$ with $`\mathcal{A} = \sqrt{f}\beta`$ and $`(\partial_x + i\partial_y)\beta = -\beta^2`$, and for general static $`X = 0`$ stereographic $`W`$ satisfies $`\nabla W\cdot\nabla W = 0`$, $`W_{tt} = \Delta W = -dW(\kappa)`$, $`\nabla^2 W : \nabla^2 W = (\Delta W)^2`$, giving $`\partial_\mu W\partial^\mu W = -2 t^2(dW(\kappa))^2 + O(t^4)`$. Part (2) applies coarea $`d^3x \mapsto f^{-1} d\ell\,d\Omega`$ and Fenchel's bound $`\oint\lvert\kappa\rvert\,d\ell \ge 2\pi`$. Part (3) solves $`N_{1,t}/\epsilon = 0`$ and the metric-corrected gradient orthogonality equation along $`x = y = \xi, z = 0`$. $`\square`$

**Theorem 3.2 (Closed-Fibre Zero-Strain Lifetime Bound, Global $`8\pi T < E`$ Cap, Exclusion of Rank-1 Localized Evasion, and Compactness Lower Bound).**
*Suppose $`X \equiv 0`$ on an open spacetime region of a smooth pure-root solution ($`D > 0`$).*

1. *(Closed-fibre compatibility and exact lifetime cap.)* On any regular open subset ($`m > 0`$), $`L = I_2`$ reduces the PDE locally to $`\partial W\cdot\partial W = 0`$, $`\square W = 0`$ in stereographic coordinates. Defining $`v = S/e`$, $`b = B/e`$, and the two forward lightlike worldsheet tangents $`p_\pm = (1, n_\pm)`$ ($`n_\pm = v \pm b`$, $`\lvert n_\pm\rvert = 1`$, $`dN(p_\pm) = 0`$), differentiating $`\partial W\cdot\partial W = 0`$ gives $`\nabla_{p_+} p_- = \nabla_{p_-} p_+ = 0`$, so any closed colour component that remains regular and entirely within the zero-strain region throughout the interval, parametrized by $`\partial_\sigma \mathbf{r} = b`$, $`\partial_t \mathbf{r} = v`$ has constant period $`\Lambda = \oint (e/\lvert B\rvert)\,d\ell`$ and obeys $`\mathbf{r}_{tt} = \mathbf{r}_{\sigma\sigma}`$ ($`n_+ = P(\sigma + t)`$, $`n_- = Q(\sigma - t)`$). Taking $`\frac{1}{2}\square(\partial W\cdot\partial W) = A_{\mu\nu} A^{\mu\nu} = 0`$ yields the **neighbor-compatibility law**
   ```math
   \lvert P'(\sigma + t)\rvert\,\lvert Q'(\sigma - t)\rvert = 0 \qquad \text{everywhere on the fibre worldsheet}.
   ```
   Since closure forces both $`P`$ and $`Q`$ to be non-constant ($`\oint n_\pm\cdot d\mathbf{r} = \pm\int_0^\Lambda \lvert b\rvert^2\,d\sigma \neq 0`$), their nonvanishing derivative intervals collide in relative shift $`2T`$, forcing
   ```math
   2 T < \Lambda = \oint \frac{e}{\lvert B\rvert}\,d\ell
   ```
   (and excluding any open $`X \equiv 0`$ interval altogether if the closed fibre and the first derivatives of the field along it are real analytic on an interior slice; e.g., the kinematic shrinking circle $`\mathbf{r} = R\cos(t/R)(\cos(\sigma/R), \sin(\sigma/R), 0)`$ has $`\lvert P'\rvert \lvert Q'\rvert = 1/R^2 > 0`$ and fails compatibility).
2. *(Global cap, exclusion of rank-1 localized evasion, and compactness lower bound.)* Suppose $`X \equiv 0`$ on all of $`\mathbb{R}^3 \times (0, T)`$ with uniform quiet infinity on compact time subintervals and finite conserved energy $`E`$. By Sard's theorem and the coarea formula:
   - If the map covers $`S^2`$ on an interior slice (e.g., $`H_{\mathrm{Hopf}} \neq 0`$), then $`8\pi T < E`$; more generally, any regular image subset of spherical area $`A`$ obeys $`2 A T < E`$.
   - If $`B \equiv 0`$ everywhere on the interval, then $`m = 0`$ and every target coordinate $`\varphi`$ solves $`\square\varphi = 0, (\partial\varphi)^2 = 0`$, forcing the second fundamental form of every compact regular spatial level surface to vanish identically — impossible for a closed surface in $`\mathbb{R}^3`$. Hence **the constant vacuum is the unique eternal localized smooth $`X \equiv 0`$ solution**.
   - For any non-empty family of smooth linked solutions with $`E \le E_0`$, uniform quiet decay, uniform energy tails, $`D \ge d_0 > 0`$, and uniform local bounds on all derivatives ($`C^k`$ for every $`k \ge 0`$) on compact subintervals of $`[0, T]`$ with $`T > E_0/(8\pi)`$, Arzelà–Ascoli extraction against $`8\pi T < E`$ enforces $`\inf \int_0^T D_*(t)\,dt > 0`$. $`\square`$

### 3.2 Tier II — Verified Numerical Certificates (Package 367 `raw/data.json`, Tables 3–4)

All `28` paired Lorentz-boosted states (`56` states), `4` static pairs, `4` circles, `4` equal-tensor input pairs, `4` leading meeting pairs, `4` Jacobian determinants, `48` curved-support theoretical coefficients, `24` Hopf quartic predictions, and `3` volume integrals are recomputed independently in pure Python stdlib; radial bump `moments`, finite-difference `jac`/`bend`/`local`, and `n = 32` volume quadrature are audited directly against `packet_367/raw/data.json`.

**Table 3 (Package 367 — Equal $`(e, S)`$ Instantaneous Ambiguity, Two-Ball Meeting Leading Pair & Jacobians, and Curved-Support $`t^2`$ Coefficients at $`b = (-0.12, 0.16), \sigma = +1`$ ).**
*State-algebra audit across all `56` Lorentz-paired states: `metric` $`\le 1.954 \times 10^{-14}`$, `recovered Gram` $`\le 2.088 \times 10^{-14}`$, `energy strain` $`\le 8.179 \times 10^{-15}`$, `tensor strain` $`\le 6.218 \times 10^{-15}`$, Lorentz `frame` invariance $`\le 3.331 \times 10^{-16}`$, `kinematic circle` $`\le 2.221 \times 10^{-16}`$. In `Static`, `Param. 1, 2` are $`(a, v_0)`$; in `Meeting`, $`\mu_1, \mu_2`$ are the leading $`O(\epsilon^2)`$ eigenvalues of $`M - I`$. Equal-tensor two-ball radial moment $`4\pi\int_0^1 p s^2 ds`$ at $`n = 64, 96, 128`$: $`2.776 \times 10^{-5}`$, $`-1.016 \times 10^{-8}`$, $`4.401 \times 10^{-12}`$; `equal tensor` `0`, `meeting derivative` $`\le 4.876 \times 10^{-7}`$. Curved support across all 48 states: `quadratic coefficient` $`\le 1.721 \times 10^{-7}`$; notice at $`w = 0`$ both $`X_{\mathrm{th}} = \delta_{\mathrm{th}} = 0`$ while fixed-axis excess remains nonzero.*

| Block / Case | Param. 1 | Param. 2 | Col 1 ($`e`$ / $`\mu_1`$ / $`X_{\mathrm{obs}}`$) | Col 2 ($`X_+`$ / $`\mu_2`$ / $`\delta_{\mathrm{obs}}`$) | Col 3 ($`X_-`$ / $`X_{\epsilon^4}`$ / Fix. Obs.) | Col 4 ($`\delta_+`$ / $`\delta_{\epsilon^2}`$ / $`X_{\mathrm{th}}`$) | Col 5 ($`\delta_-`$ / $`\det J`$ / Fix. Th.) |
|---|---:|---:|---:|---:|---:|---:|---:|
| Static | `0.36` | `0.6` | `0.382846920488` | `0.0942505224856` | `0.0426134344831` | `0.25541960884` | `0.0867997825508` |
| Static | `0.36` | `-0.8` | `0.355349757795` | `0.0495588692309` | `0.0890723902149` | `0.112236926056` | `0.280856752345` |
| Static | `1.13` | `0.6` | `0.749161400644` | `0.275487768776` | `0.0759438133177` | `0.467434169582` | `0.0946349937345` |
| Static | `1.13` | `-0.8` | `0.727504838186` | `0.139138675283` | `0.290672802817` | `0.190010136022` | `0.56280931187` |
| Meeting (`R=2`) | `0` (orth.) | `h=5e-5` | `0.25` | `0.25` | `0` | `0` | `1.5000007375` |
| Meeting (`R=2`) | `1` (par.) | `h=5e-5` | `0` | `0.5` | `0.0625` | `0.25` | `1.5000007375` |
| Meeting (`R=3`) | `0` (orth.) | `h=5e-5` | `0.0493827160494` | `0.0493827160494` | `0` | `0` | `0.131687366255` |
| Meeting (`R=3`) | `1` (par.) | `h=5e-5` | `0` | `0.0987654320988` | `0.00243865264441` | `0.0493827160494` | `0.131687366255` |
| Bend (`a=0.45`) | `0` | `w=0` | `4.53733085909e-13` | `-6.93889390391e-10` | `0.00404999922488` | `0` | `0.00405` |
| Bend (`a=0.45`) | `0.35` | `w=0.35` | `0.0051744051044` | `0.00673751332503` | `0.00826749606275` | `0.00517440517441` | `0.0082675` |
| Bend (`a=0.45`) | `1` | `w=1` | `0.00673596673198` | `0.00576510506001` | `0.0199999867362` | `0.00673596673597` | `0.02` |
| Bend (`a=1.2`) | `0` | `w=0` | `5.57269677031e-12` | `1.66533453694e-08` | `0.028800017926` | `0` | `0.0288` |
| Bend (`a=1.2`) | `0.35` | `w=0.35` | `0.0181339809065` | `0.0130194743875` | `0.0160133406535` | `0.0181339809755` | `0.0160133333333` |
| Bend (`a=1.2`) | `1` | `w=1` | `0.0236065573057` | `0.0148453638271` | `0.0200000016548` | `0.023606557377` | `0.02` |
| Bend (`a=1.2`) | `2` | `w=2` | `0.0209836066084` | `0.0121518128893` | `0.0495998991878` | `0.0209836065574` | `0.0496` |

**Table 4 (Package 367 — Conformal $`H_{\mathrm{Hopf}} = 1`$ Static Core Quartic Strain at $`h = 0.005`$ and Global Coarea Integrals).**
*Top block: fourth-order stencil audit across all 8 sample points at $`h = 0.005`$ (`quartic direct` across $`h \le 0.01`$ $`\le 2.880 \times 10^{-7}`$, `quartic curvature` $`\le 2.240 \times 10^{-7}`$, `signed turn` $`S_t = f\kappa`$ $`\le 6.766 \times 10^{-7}`$; on the symmetry axis $`(0, 0, z)`$, exact $`\lvert\kappa\rvert = 0`$ and $`X_{\mathrm{th}} = 0`$). Bottom block: volume quadratures vs. exact $`16\pi^2 = 157.91367041743`$, $`8\pi^2 = 78.956835208715`$, $`16\pi^2/5 = 31.582734083486`$ (`coarea` residual at $`n \ge 20`$ $`\le 3.980 \times 10^{-13}`$).*

| Point $`(x, y, z)`$ / Grid $`n`$ | $`f`$ / $`E`$ | $`\lvert\kappa\rvert`$ / $`\int f\lvert\kappa\rvert`$ | Obs. $`X/t^4`$ / $`\int f\lvert\kappa\rvert^4`$ | Theory $`X/t^4`$ / Exact | Abs. Error |
|---|---:|---:|---:|---:|---:|
| `(1, 0, 0)` | `4` | `0.999999994375` | `0.639999982002` | `0.64` | `1.79984558368e-08` |
| `(0, 1, 0)` | `4` | `0.999999994375` | `0.639999982002` | `0.64` | `1.79984380733e-08` |
| `(0, 0, 0)` | `15.9999996001` | `0` | `5.38067581768e-27` | `0` | `5.38067581768e-27` |
| `(0, 0, 0.42)` | `11.5613871411` | `0` | `2.52228995906e-28` | `0` | `2.52228995906e-28` |
| `(0.2, -0.63, 0.43)` | `6.0831060809` | `0.815124071537` | `0.325610328885` | `0.325610330948` | `2.0625e-09` |
| `(-0.8, 0.4, -0.23)` | `4.66032301554` | `0.965434929421` | `0.588900127383` | `0.58890011523` | `1.2152423734e-08` |
| `(0.5, 0.4, 0.7)` | `4.43213296091` | `0.674013076063` | `0.137390941392` | `0.137390932207` | `9.18495046687e-09` |
| `(1.3, 1.1, -0.9)` | `0.721237282536` | `0.723116194336` | `0.0480072911829` | `0.0480072907682` | `4.14730125242e-10` |
| Volume `n=12` | `157.913670417` | `78.9568352087` | `31.582734082` | `31.5827340835` | `1.450e-09` |
| Volume `n=20` | `157.913670417` | `78.9568352087` | `31.5827340835` | `31.5827340835` | `1.140e-13` |
| Volume `n=32` | `157.913670417` | `78.9568352087` | `31.5827340835` | `31.5827340835` | `3.980e-13` |

---

<a id="p368"></a>
## 4. Package 368: Returning-Wave Transverse Desynchronization, Transfer Waves, and Scale-Dependent Out-of-Circle Crossover

### 4.1 Tier I — Exact Continuum Theorems (Package 368 `RETURN.md`, `SPLIT.md`, `READ.md`, `SCALE.md`)

Consider equatorial maps $`N = (\cos\phi, \sin\phi, 0)`$ periodic in $`x`$ with cell length $`L`$ and zero winding ($`w = 0`$), where $`D = 1 + \phi_x^2 - \phi_t^2 > 0`$, $`\pi_c = \phi_t/\sqrt{D}`$, $`h = (1 + \phi_x^2)/\sqrt{D}`$, $`S = -\pi_c\phi_x`$, and cell budgets $`F = (H, P, Q) = \int_0^L (h, S, \pi_c)\,dx`$ (so $`H`$ includes vacuum $`L`$, and vacuum-subtracted work is $`H - L > 0`$). Introducing energy-flow coordinates $`ds = h\,dx - S\,dt`$, the conservation laws reduce $`\mathbf{r} = (x, \phi)`$ to the linear wave equation $`\mathbf{r}_{tt} = \mathbf{r}_{ss}`$ with exact general solution

```math
\mathbf{r}(t, s) = \frac{1}{2}\bigl[A(s + t) + B(s - t)\bigr], \qquad A' = (\cos\alpha_1, \sin\alpha_1), \quad B' = (\cos\alpha_2, \sin\alpha_2),
```

where $`\alpha_1, \alpha_2`$ are smooth $`H`$-periodic angle profiles with $`x_s > 0`$. Writing the half-sum and half-difference angles $`m = \frac{1}{2}(\alpha_1(s + t) + \alpha_2(s - t))`$ and $`d = \frac{1}{2}(\alpha_1(s + t) - \alpha_2(s - t))`$, the induced conformal metric factor is $`C = \lvert\mathbf{r}_s\rvert^2 = \cos^2 d`$ and $`\sqrt{D} = \cos d/\cos m`$. Since $`A, B`$ increment over $`H`$ by $`(L \pm P, 2\pi w \pm Q)`$, the physical state $`Z = (\phi, \pi_c)`$ satisfies the exact relative return law $`Z(t + H, x) = Z(t, x - P) + (Q, 0)`$. In the sinusoidal family $`\alpha_1(u) = \alpha_2(u) = \epsilon\cos(K u)`$ ($`H = 2\pi/K`$, $`0 < \epsilon < \pi/2`$, $`P = Q = w = 0`$), $`L/H = \langle\cos(\epsilon\cos u)\rangle_u`$ and the rank-1 intrinsic strain $`X = \sqrt{D} + 1/\sqrt{D} - 2`$ at $`x = 0`$ oscillates strictly between $`\sec\epsilon + \cos\epsilon - 2`$ at $`t = 0`$ and $`0`$ at $`t = H/4`$.

**Theorem 4.1 (Universal Long-Wavelength Transverse Desynchronization Instability vs. Transfer Waves and Pure-Shift Euler Convergence).**
*For **any** smooth periodic returning equatorial solution with $`P = Q = w = 0`$, $`0 < L < H`$, and $`x_s > 0`$ (arbitrary amplitude):*

1. *(Exact monodromy, universal Gram matrix, and three Floquet branches.)* Allowing transverse modulation $`\exp(i q y)`$ adds $`\frac{1}{2} q^2 \int_0^L u^2/\sqrt{D}\,dx`$ to the quadratic Hamiltonian. Letting $`Y = (Y_H, Y_P, Y_Q)`$ be the three symmetry-shift generators with first components $`a = (\phi_t, -\phi_x, 1)^\top`$ and $`R b = dF[b]`$ ($`R Y = 0`$), differentiating the return map gives $`M(0) = I + Y J R`$ with $`J = \mathrm{diag}(-1, 1, 1)`$ (the minus sign reflects that losing energy shortens the next period $`H`$). On $`H_x^1 \times L_x^2`$, $`M(q) = I + Y J R + q^2 K_q`$ with $`R K_0 Y = -G`$ where the integrated Gram matrix is **independent of the profile shape**:
   ```math
   G = \int_0^H \!\! \int_0^L \frac{a a^\top}{\sqrt{D}}\,dx\,dt = H^2\,\mathrm{diag}(c^2, c^2, 1 - c^2), \qquad c^2 = \frac{1}{2}\!\left(1 - \frac{L^2}{H^2}\right) \in \left(0, \frac{1}{2}\right).
   ```
   Evaluating $`\det[I - J R(\delta I - q^2 K_q)^{-1} Y] = 0`$ for $`\delta = \lvert q\rvert\lambda`$ (with symplectic pairing $`\Omega`$ pinning unit-modulus branches) yields, for all sufficiently small $`q \neq 0`$, three simple Floquet exponent pairs per unit laboratory time:
   ```math
   \pm c\lvert q\rvert + O(q^2) \;\; (\text{time desynchronization}), \qquad \pm i c\lvert q\rvert + O(q^2) \;\; (\text{position wave}), \qquad \pm i\sqrt{1 - c^2}\lvert q\rvert + O(q^2) \;\; (\text{angle wave}).
   ```
   Every nontrivial returning wave of this class is therefore linearly unstable to long-wavelength transverse modulations.
2. *(Pure-shift readout without eigenmode preparation.)* Preparing neighboring slices with a pure cosine shift $`b_0 = Y v_0`$ (zero initial linear integral differences, $`R b_0 = 0`$) and setting $`r = \lvert q\rvert`$, $`b_n = M(q)^n b_0`$, $`p_n = R b_n/r`$ yields on any bounded $`n r`$ interval $`b_n = Y v(s) + O(r)`$, $`p_n = p(s) + O(r)`$ ($`s = n r`$, $`\tau = n r H`$), solving $`v' = J p, p' = -G v, p(0) = 0`$: unit positive initial shifts in time, position, and angle evolve respectively as $`(\cosh(c\tau), \cos(c\tau), \cos(c_3\tau))`$ with scaled sectional budget shifts $`(-H c\sinh(c\tau), -H c\sin(c\tau), -H c_3\sin(c_3\tau))`$ ($`c_3 = \sqrt{1 - c^2}`$). Thus identical negative signed flux signs across the cut accompany opposite fates (runaway growth vs. oscillation) determined by $`J`$.

*Proof sketch.* In conformal $`(t, s)`$ coordinates, $`a`$ maps to $`(\sin d, -\sin m, \cos m)^\top`$ without weight; since $`(s + t, s - t)`$ double-covers the torus with Jacobian `2` and $`\langle\sin\alpha_i\rangle = 0, \langle\cos\alpha_i\rangle = L/H`$, double-angle identities yield $`G = H^2\,\mathrm{diag}(c^2, c^2, 1 - c^2)`$. The Schur-complement determinant reduces at leading order to $`\det(I + J G/\lambda^2) = 0`$, and the discrete map $`b_{n+1} = b_n + r Y J p_n + r^2 K_q b_n`$, $`p_{n+1} = p_n + r R K_q b_n`$ is an explicit Euler step converging at $`O(r)`$. $`\square`$

**Theorem 4.2 (Out-of-Circle Decoupled Linearization and Leading-Order Crossover at $`K = 1/\sqrt{2}`$).**
*Allowing both in-circle ($`w_1 = u/\sqrt{D}`$) and out-of-circle latitude ($`w_2 = \eta = \delta N_3`$) linear perturbations around the equatorial returning wave decouples the two polarizations by $`N_3 \mapsto -N_3`$ reflection symmetry:*

```math
(\partial_t^2 - \partial_s^2 + q^2 C - 2\alpha_1'\alpha_2'/C)\,w_1 = 0, \qquad (\partial_t^2 - \partial_s^2 + q^2 C - \sin\alpha_1\sin\alpha_2)\,w_2 = 0.
```

*In the small-amplitude limit $`\epsilon \downarrow 0`$ of the sinusoidal family at fixed $`K, p > 0`$ with $`q = \epsilon K p`$ on the exact invariant odd-harmonic sector (antiperiodic under $`S_0 \mapsto S_0 + \pi`$):*

1. Setting $`T = K t`$, $`S_0 = K s`$, and $`b = 1/(2 K^2)`$, the rescaled potentials are $`V_1 = p^2 + \cos(2 S_0) - \cos(2 T)`$ and $`V_2 = p^2 - b[\cos(2 S_0) + \cos(2 T)]`$. On the first spatial harmonic ($`n = 1`$), the in-circle $`\sin S_0`$ (`time`) and out-of-circle $`\cos S_0`$ (`Ncos`) sectors possess isolated simple real growth rates for $`0 < p^2 < d_*`$ ($`d_* = 1`$ for `time`, $`d_* = b`$ for `Ncos`):
   ```math
   \gamma = \frac{K \epsilon^2 p}{2}\sqrt{d_* - p^2} + O_{K,p}(K\epsilon^4),
   ```
   while for $`p^2 > d_*`$ (and throughout the `shift` and `Nsin` odd sectors) no $`O(K\epsilon^2)`$ real growth occurs.
2. For fixed $`0<p^2<\min\{1,1/(2K^2)\}`$, comparing rescaled media at identical $`q H`$ and identical pointwise $`X`$ and $`T^{\mu\nu}`$ profiles in scaled coordinates, **the leading out-of-circle latitude growth coefficient exceeds that of in-circle time desynchronization whenever** $`K < 1/\sqrt{2}`$, while the order reverses for $`K > 1/\sqrt{2}`$. At $`K=1/\sqrt2`$ the equality concerns only the leading coefficients. No higher-order claim is made at the band edges. The out-of-circle growing mode leaves $`\delta X = 0`$ and $`\delta T^{\mu\nu} = 0`$ at first order, yet produces nonzero oriented area $`\delta F_{xy} = i q\phi_x\eta`$ with leading average $`\langle\delta F_{xy}\rangle_x / (i q) = \frac{1}{2}\epsilon + O_{K,p}(\epsilon^3)`$ for unit initial cosine amplitude. $`\square`$

### 4.2 Tier II — Verified Numerical Certificates (Package 368 `raw/data.json`, Tables 5–6)

All exact returning-wave parameters, `G`, `min D`, `X`, `flux` matrices, `clock` derivatives, and all analytical Floquet/scale limits are recomputed in pure Python stdlib; the spatial-temporal `fields` grids and DOP853 Floquet monodromy matrices (`24` `long` + `48` `small`) are audited directly against `packet_368/raw/data.json`.

**Table 5 (Package 368 — Long-Wavelength Returning-Wave Floquet Spectrum and Pure-Shift Multi-Cycle Transfer at $`\epsilon = 0.64, K = 1, n = 7`$ ).**
*Background parameters ($`n = 128`$): $`L = 5.6560719162`$, $`\min D = \cos^2(0.64) = 0.643357604816`$, $`X(0, 0) = 0.0488296922935`$, $`X(H/4, 0) = 0`$, exact $`c = 0.307940510577`$, $`c_3 = 0.951405613787`$. Audit bounds: `cuts` $`\le 8.882 \times 10^{-16}`$, `gram` $`\le 1.565 \times 10^{-10}`$, `clock` $`\le 4.441 \times 10^{-12}`$, `symp7` $`\le 2.189 \times 10^{-10}`$, `unit` modulus $`\le 2.474 \times 10^{-16}`$, `cut7` flux-vs.-state $`\le 1.450 \times 10^{-11}`$, `4 -> 7` `slope resolution` $`\le 1.177 \times 10^{-6}`$. Note that selecting branches by raw maximum positive argument fails on `shift` (`match < 0.001`), whereas overlap-selected branches exceed `0.991`.*

| $`q`$ | Branch | Rate or Freq. $`/q`$ | Overlap Match | 1-Cycle $`\Delta F/q^2`$ | Cycles $`N`$ | End Shift $`v_N`$ | End $`\Delta F_N/q`$ |
|---:|---|---:|---:|---:|---:|---:|---:|
| `0.08` | `time` | `0.30534795` | `0.991158` | `-3.7398807` | `2` | `1.0474837` | `-0.6054430` |
| `0.08` | `shift` | `0.30963172` | `0.995376` | `-3.7328116` | `2` | `0.9519454` | `-0.5900308` |
| `0.08` | `Q` | `0.95143600` | `0.997016` | `-34.4203094` | `2` | `0.5764023` | `-4.8893608` |
| `0.04` | `time` | `0.30729279` | `0.997779` | `-3.7427338` | `4` | `1.0480972` | `-0.6078035` |
| `0.04` | `shift` | `0.30836496` | `0.998830` | `-3.7409611` | `4` | `0.9523333` | `-0.5896028` |
| `0.04` | `Q` | `0.95141317` | `0.999253` | `-35.4034767` | `4` | `0.5764145` | `-4.8859603` |
| `0.02` | `time` | `0.30777861` | `0.999444` | `-3.7434114` | `8` | `1.0482511` | `-0.6083968` |
| `0.02` | `shift` | `0.30804673` | `0.999707` | `-3.7429679` | `8` | `0.9524305` | `-0.5894955` |
| `0.02` | `Q` | `0.95140750` | `0.999813` | `-35.6517880` | `8` | `0.5764176` | `-4.8851152` |
| `0.01` | `time` | `0.30790004` | `0.999861` | `-3.7435785` | `16` | `1.0482896` | `-0.6085453` |
| `0.01` | `shift` | `0.30796707` | `0.999927` | `-3.7434676` | `16` | `0.9524549` | `-0.5894687` |
| `0.01` | `Q` | `0.95140609` | `0.999953` | `-35.7140241` | `16` | `0.5764183` | `-4.8849042` |

**Table 6 (Package 368 — Scale-Dependent Out-of-Circle vs. In-Circle Odd-Sector Growth Rates at $`p = 0.5, n = 7`$ ).**
*Normalized growth rate $`\gamma / (K\epsilon^2)`$ vs. exact leading limit $`\frac{1}{4}\sqrt{\max(d_* - 1/4, 0)}`$ ($`\sqrt{3}/8 = 0.21650635`$ for `time`; $`\sqrt{7}/8 = 0.33071891`$ at $`K = 0.5`$, $`1/8 = 0.125`$ at $`K = 1.0`$, and $`0`$ at $`K = 2.0`$ for `Ncos`; `shift` and `Nsin` have exact $`0`$ limit). Across all `48` runs: `scale` asymptotic gap $`\le 6.595 \times 10^{-4}`$, `area` gap vs. $`\epsilon/2`$ $`\le 1.377 \times 10^{-4}`$, `4 -> 7` `rate resolution` $`\le 8.317 \times 10^{-14}`$.*

| $`K`$ | $`\epsilon`$ | Sector | Obs. $`\gamma / (K\epsilon^2)`$ | Exact Limit | Area $`\langle\delta F_{xy}\rangle/(iq)`$ | Leading $`\epsilon/2`$ |
|---:|---:|---|---:|---:|---:|---:|
| `0.5` | `0.13` | `time` | `0.21612574` | `0.21650635` | `—` | `—` |
| `0.5` | `0.13` | `Ncos` | `0.33046406` | `0.33071891` | `0.06513762` | `0.065` |
| `0.5` | `0.065` | `time` | `0.21641110` | `0.21650635` | `—` | `—` |
| `0.5` | `0.065` | `Ncos` | `0.33065620` | `0.33071891` | `0.03251717` | `0.0325` |
| `1.0` | `0.13` | `time` | `0.21612574` | `0.21650635` | `—` | `—` |
| `1.0` | `0.13` | `Ncos` | `0.12434056` | `0.12500000` | `0.06513769` | `0.065` |
| `1.0` | `0.065` | `time` | `0.21641110` | `0.21650635` | `—` | `—` |
| `1.0` | `0.065` | `Ncos` | `0.12483501` | `0.12500000` | `0.03251718` | `0.0325` |
| `2.0` | `0.13` | `time` | `0.21612574` | `0.21650635` | `—` | `—` |
| `2.0` | `0.13` | `Ncos` | $`\lvert\cdot\rvert \le`$ `1.0e-14` | `0` | `—` | `—` |
| `2.0` | `0.065` | `time` | `0.21641110` | `0.21650635` | `—` | `—` |
| `2.0` | `0.065` | `Ncos` | $`\lvert\cdot\rvert \le`$ `1.0e-14` | `0` | `—` | `—` |

---

<a id="p369"></a>
## 5. Package 369: Nonlinear Recoil, Hidden-Band Transfer, Spacetime-Area Conversion, and Arbitrarily Long False Plateaus

### 5.1 Tier I — Exact Continuum Theorems (Package 369 `ENVELOPE.md`, `EXCHANGE.md`, `START.md`, `CONTROL.md`, `LONG.md`)

Near $`e_1 = (1, 0, 0)`$, set $`N = (\sqrt{1 - \lvert u\rvert^2}, u_1, u_2)`$, $`X = k x`$, $`T = k t`$, $`Y = \epsilon k y`$ ($`2\pi/p`$-periodic, $`z`$-independent), $`\tau = \epsilon^2 k t`$, and

```math
u = \frac{\epsilon}{k} W + O(\epsilon^3), \qquad W = \mathrm{Re}\!\left[e^{-i T}\bigl(A(Y, \tau)\sin X,\; B(Y, \tau)\cos X\bigr)\right],
```

preserving exact $`x`$-reflection ($`u_1 \mapsto -u_1, u_2 \mapsto u_2`$) and $`X \mapsto X + \pi`$ ($`u \mapsto -u`$) symmetries. Expanding $`\mathcal{L}_0 = 1 - \sqrt{-\det g}`$ to $`O(\epsilon^4)`$ yields $`P\cdot W_\tau - \frac{1}{2}\lvert W_Y\rvert^2 + \frac{1}{8}\lvert P + V\rvert^2\lvert P - V\rvert^2 + [(W\cdot P)^2 - (W\cdot V)^2]/(2 k^2)`$ ($`P = W_T, V = W_X`$). Averaging over $`(X, T)`$ produces the exact envelope system for $`S = \lvert A\rvert^2 + \lvert B\rvert^2`$, $`R = \mathrm{Re}(\bar{A} B)`$, and $`C_\pm = A \pm B`$:

```math
\begin{aligned}
i A_\tau &= -\frac{1}{2} A_{YY} - \frac{1}{4} S A - \frac{1}{4 k^2} R B, & i B_\tau &= -\frac{1}{2} B_{YY} - \frac{1}{4} S B - \frac{1}{4 k^2} R A, \\
\partial_\tau\lvert B\rvert^2 + \partial_Y \mathrm{Im}(\bar{B} B_Y) &= \frac{\mathrm{Im}[(\bar{A} B)^2]}{4 k^2}, & i C_{\pm,\tau} &= -\frac{1}{2} C_{\pm,YY} - \bigl(g\lvert C_\pm\rvert^2 + h\lvert C_\mp\rvert^2\bigr) C_\pm,
\end{aligned}
```

where $`g = \frac{1}{8} + \frac{1}{16 k^2}`$ and $`h = \frac{1}{8} - \frac{1}{16 k^2}`$. Fast diagonal $`(3, \pm 3)`$ cubic resonances vanish identically because every unidirectional null curve $`N(x \pm t)`$ solves the full PDE exactly ($`D \equiv 1`$), while off-diagonal $`(1, 3), (3, 1)`$ harmonics invert cleanly by dividing by $`\pm 8`$. Crucially, the cross-coupling $`h`$ vanishes **identically** at the exact scale crossover $`k = 1/\sqrt{2}`$ of Section 4, decoupling $`C_+`$ and $`C_-`$ into two independent focusing cubic Schrödinger equations.

**Theorem 5.1 (Exact Nonlinear Breather Exchange, Hidden-Band Loss and Return, Spacetime-Area Conversion, and Pure First-Harmonic Selection).**
*Fix $`k = 1/\sqrt{2}`$, $`0 < p < 1`$ ($`p = \sin\theta`$, $`d = \cos\theta > 0`$, $`\lambda = p d / 2`$, $`z = p Y`$, $`s = \lambda\tau`$), $`C_0 = e^{i\tau/4}`$, and the exact periodic breather*

```math
C(z, \tau) = C_0 e^{-2i\theta}\,\frac{\cosh(s - 2i\theta) - d\cos z}{\cosh s - d\cos z} \qquad (\langle\lvert C\rvert^2\rangle_Y \equiv 1).
```

1. *(Two-channel symmetric exchange and one-third hidden-band transfer.)* Setting $`C_+ = C(z, \tau)`$, $`C_- = C(z + \pi, \tau)`$ gives exact $`B`$-band share $`b(\tau) = \langle\lvert B\rvert^2\rangle_Y = 2 p^2 d^2 / (u\sqrt{u^2 - d^2})`$ ($`u = \cosh s`$), peaking at $`b_{\max} = 2 p(1 - p^2) \le 4/(3\sqrt{3})`$ ($`\tau = 0`$) and returning completely ($`A/C_0 \to e^{-4i\theta}`$, $`B \to 0`$) as $`\tau \to +\infty`$. At $`\tau = 0`$, $`C(z, 0) e^{2i\theta} = 1 - 2p - 4p\sum_{n \ge 1} r^n \cos(n z)`$ ($`r = d/(1 + p)`$), placing $`(1 - 2p)^2`$ in homogeneous $`A`$ and $`8 p^2 r^2`$ in first-harmonic $`B`$. At $`p = 1/2`$, homogeneous $`A`$ **vanishes identically** at $`\tau = 0`$, $`B`$ carries $`3/4`$ ($`2/3`$ in harmonic $`\pm 1`$ and $`1/12`$ in higher odd harmonics), and nonzero even harmonics of $`A`$ carry $`1/4`$: tracking only homogeneous $`A`$ and first-harmonic $`B`$ loses $`1/3`$ of the work, yet all of it returns.
2. *(One-channel conversion to nonzero spacetime area and non-commuting delay limits.)* Setting $`C_+ = C(z, \tau)`$, $`C_- = C_0`$ excites both polarizations $`A`$ and $`B`$ equally at leading order as $`s \to -\infty`$ and converts to the uniform wave $`(A, B)/C_0 \to e^{-2i\theta}(\cos 2\theta, -i\sin 2\theta)`$ with $`b(+\infty) = 4p^2(1 - p^2)`$ and exact spacetime pullback area $`\langle F_{tx}^2\rangle_{X,T}/\epsilon^4 \to \frac{1}{4}\sin^2(2\theta)\cos^2(2\theta)`$ ($`3/64`$ at $`p = 1/2`$) despite matching leading $`(e, S_x)`$ of the initial wave after phase shift. Setting $`C_- = e^{i D/4} C(z, \tau - D)`$ gives non-commuting limits: $`\lim_{D\to\infty}\lim_{\tau\to+\infty} b_D(\tau) = 0`$ vs. $`\lim_{\tau\to+\infty}\lim_{D\to\infty} b_D(\tau) = 4p^2(1 - p^2)`$.
3. *(Pure first-harmonic entry theorem.)* For fixed $`1/2 \le p < 1`$, $`m \ge 1`$, writing the relative channel perturbation $`C/C_0 = 1 + v`$, and taking initial data at $`\tau = -S_0`$ ($`\delta = e^{-\lambda S_0}`$) satisfying $`v(-S_0) = O_{H^m}(\delta)`$ with real spectral growing projection $`\mathcal{P}_{\mathrm{grow}} v(-S_0) = \delta a(p + i d)\cos(z - z_0) + o(\delta)`$ ($`a \ge 0`$), as $`S_0 \to \infty`$ on every fixed interval around the event each channel converges in $`H^m`$ to $`C(z - z_0, \tau + \lambda^{-1}\log(a/(4pd)))`$ for $`a > 0`$ (and to $`C_0`$ for $`a = 0`$), requiring **no** preparation of higher transverse harmonics. $`\square`$

**Theorem 5.2 (Rigorous Full-PDE $`H^m`$ Control and Arbitrarily Long Equal-Budget False Final Plateaus).**
*Fix $`k = 1/\sqrt{2}`$, $`p = 1/2`$, and smooth envelope solutions on $`[\tau_0, \tau_1]`$ with $`X \mapsto X + \pi`$ antisymmetry ($`\|v\|_{H^m} \le \|\partial_X v\|_{H^m}`$).*

1. *(Full-PDE justification on $`O(\epsilon^{-2})`$.)* Adding the non-resonant $`O(\epsilon^3)`$ correction reduces the full $`S^2`$ minimal-graph residual to $`O(\epsilon^5)`$. Assume the initial error in the field and its scaled first derivatives is $`O(\epsilon^3)`$ in the norms below. For $`m \ge 5`$, the graph-metric wave energy $`E`$ obeys $`E' \le C\epsilon^2 E + C\epsilon^5`$ in $`T`$, yielding $`\sup_{\tau_0 \le \epsilon^2 T \le \tau_1} (\|u - \epsilon W/k\|_{H^m} + \|\partial_*(u - \epsilon W/k)\|_{H^m}) \le C\epsilon^3`$ ($`\partial_* = (\partial_T, \partial_X, \epsilon\partial_Y)`$) and $`D = 1 + O(\epsilon^2)`$.
2. *(Arbitrarily close equal-budget states and arbitrarily long false plateau.)* Choosing $`R \to \infty`$ with $`R = o(\log(1/\epsilon))`$ ($`\delta = e^{-R}`$) on $`-R \le s \le 3R/2`$ ($`\Delta t = 5 R/(2\lambda k \epsilon^2)`$), compare two $`Y`$-even full-PDE preparations with exact zero global $`(\mathbf{P}, \mathbf{Q})`$ and **identically matched** exact total cell energy ($`1 + O(\epsilon^2)`$ initial scaling): Run 1 ($`C_+ = C`$, $`C_- = C_0`$) and Run 2 ($`C_+ = C`$, $`C_- = e^{i D/4} C(z, \tau - D)`$, $`\lambda D = R`$). Their initial difference is $`O(\epsilon e^{-2R})`$ in $`H^m`$, while uniform derivative bounds along the breather keep $`E_{\mathrm{err}} \le C\epsilon^3(1 + R)e^{C'R} = \epsilon^{3 - o(1)}`$. Defining the full-field observables $`\mathfrak{b}(t) = 2\epsilon^{-2}\langle(\partial_t N_3)^2 + (\partial_x N_3)^2\rangle_{X,Y}`$ and $`\mathfrak{f} = \epsilon^{-4}\langle F_{tx}^2\rangle_{X,Y,T}`$, both runs start at $`\to (0, 0)`$, spend the entire growing plateau $`R/4 \le s \le 3R/4`$ uniformly at $`\to (3/4, 3/64)`$, and then diverge at $`s = 3R/2`$: Run 1 stays at $`(3/4, 3/64)`$ while Run 2 returns to $`(0, 0)`$. Similarly, pure first-harmonic entry on $`[-R, R/2]`$ drives full-PDE `(homogeneous A, first-harmonic B)` shares to $`(0, 2/3)`$ at $`s = 0`$ and back to $`(1, 0)`$ at $`s = R/2`$. $`\square`$

### 5.2 Tier II — Verified Numerical Certificates (Package 369 `raw/data.json`, Tables 7–8)

All `72` exact breather evaluations, `8` delayed breather checks, and `3` endpoint spacetime-area evaluations are recomputed from scratch in pure Python stdlib; the `18` fourth-order split-step PDE runs (`n = 64, 128`) and `8` local full-graph `12×12` residual checks are audited directly against `packet_369/raw/data.json`.

**Table 7 (Package 369 — Exact Breather & Endpoint Area Benchmarks and Fourth-Order Split-Step PDE Midpoint Verification at $`p = 1/2, n = 128`$ ).**
*Top block: exact breather evaluations at $`n = 128`$ (`Sfine` $`\le 6.773 \times 10^{-14}`$, `Rfine` $`\le 1.687 \times 10^{-14}`$, `bfine` $`\le 3.442 \times 10^{-14}`$, `bandfine` $`\le 1.082 \times 10^{-15}`$, `exchangefine` $`\le 3.477 \times 10^{-12}`$) and `endpoint` spacetime area (`h` $`\le 2.221 \times 10^{-16}`$, `mom` $`\le 8.327 \times 10^{-17}`$, `F2` $`\le 3.470 \times 10^{-17}`$, `flip` `0`). Bottom block: fourth-order split-step integration (`n = 128, steps = 192`, `mass` $`\le 9.016 \times 10^{-14}`$, `evolve128` $`\le 2.193 \times 10^{-5}`$).*

| Block / Mode | Param. ($`p`$ / Start $`s`$) | $`b = \langle\lvert B\rvert^2\rangle`$ | Homog. $`A`$ (`pump`) | First $`B`$ (`first`) | $`\langle F_{tx}^2\rangle/\epsilon^4`$ / Field Err. | Exact / Status |
|---|---:|---:|---:|---:|---:|---:|
| Exact `pair` (`s=0`) | `0.5` | `0.75` | `0` | `0.6666666667` | `—` | $`3/4, 0, 2/3`$ |
| Exact `pair` (`s=0`) | `0.5773502692` | `0.7698003589` | `0.02393225657` | `0.7145311798` | `—` | $`4/(3\sqrt{3})`$ |
| Exact `pair` (`s=0`) | `0.7071067812` | `0.7071067812` | `0.1715728753` | `0.686291501` | `—` | $`1/\sqrt{2}`$ |
| Exact `one` (`s=15`) | `0.5` | `0.75` | `0.25` | `3.509108613e-14` | `0.046875` | $`3/64`$ exact |
| Exact `one` (`s=15`) | `0.7071067812` | `1` | `4.353043345e-27` | `4.678811484e-14` | `0` | rank-1 symmetry |
| Endpoint (`one`) | `0.9` | `—` | `—` | `—` | `0.05915916` | origin `-0.4864531221` |
| PDE `pair` (`128`) | `-3` | `0.7499993168` | `4.569e-12` | `0.6666649772` | `2.192e-05` | vs. exact `pair` |
| PDE `pair` (`128`) | `-5` | `0.7499993168` | `4.568e-12` | `0.6666649772` | `2.192e-05` | vs. exact `pair` |
| PDE `pair` (`128`) | `-7` | `0.7499993168` | `4.567e-12` | `0.6666649772` | `2.192e-05` | vs. exact `pair` |
| PDE `simple` (`128`) | `-3` | `0.7423252562` | `7.484e-05` | `0.6557424177` | `0.07633` | first-harmonic entry |
| PDE `simple` (`128`) | `-5` | `0.7497358523` | `1.051e-07` | `0.6663111949` | `0.002469` | first-harmonic entry |
| PDE `simple` (`128`) | `-7` | `0.7499921444` | `1.163e-10` | `0.6666555524` | `8.552e-05` | first-harmonic entry |
| PDE `one` (`128`) | `-7` | `0.5000005821` | `0.25` | `0.1666662443` | `2.192e-05` | vs. exact `one` |

**Table 8 (Package 369 — Delayed Second-Exchange Plateau and Full Minimal-Graph $`12\times 12`$ Local Residual Cancellation at $`h = 0.01`$ ).**
*Top block: exact delayed breather (`delayed`, $`p = 1/2, n = 128`$, `late` return $`\le 2.593 \times 10^{-13}`$). Bottom block: full $`S^2`$ minimal-graph residual at $`(\tau, Y) = (-1.3, 0.89)`$ before (`raw`, order `3`) and after (`corrected`, order `5`) adding the non-resonant $`O(\epsilon^3)`$ correction (`resonant` projection $`\le 2.824 \times 10^{-16}`$, `stepcorrected` `0.02 -> 0.01` relative diff $`\le 1.079 \times 10^{-4}`$).*

| Block / Delay $`D`$ or $`\epsilon`$ | Midpoint $`b(D/2)`$ / Raw Residual | Late $`b(D + 14)`$ / Corr. Residual | Empirical Order | $`\min D`$ (Corr.) |
|---:|---:|---:|---:|---:|
| Delay `4` | `0.756322533176` | `2.4988e-13` | `—` | `—` |
| Delay `8` | `0.750125619064` | `2.5912e-13` | `—` | `—` |
| Delay `16` | `0.750000042201` | `2.5929e-13` | `—` | `—` |
| Delay `32` | `0.750000000000` | `2.5929e-13` | `—` | `—` |
| Graph `0.16` | `0.002064875` | `8.098577e-05` | `—` | `0.98128545` |
| Graph `0.08` | `0.0002581679` | `2.435647e-06` | `5.055291` | `0.99523322` |
| Graph `0.04` | `3.235298e-05` | `7.540211e-08` | `5.013556` | `0.99880281` |
| Graph `0.02` | `4.046654e-06` | `2.350802e-09` | `5.003380` | `0.99970036` |

---

<a id="p370"></a>
## 6. Package 370: Secondary Nonlinear Exchange, Hidden Growing Quadrature at Apparent Return, and Harmonic Winding in 3D

### 6.1 Tier I — Exact Continuum Theorems (Package 370 `SETTING.md`, `TRANSFER.md`, `MATCH.md`, `WIND.md`, `FIELD.md`)

Extend the decoupled $`k = p = 1/\sqrt{2}`$ envelope reduction of Section 5 to a second slow transverse coordinate $`Z = \epsilon k z`$, setting $`s = \tau/4`$, $`\xi = p Y`$, $`\zeta = q Z`$, $`r = q^2 \downarrow 0`$, $`L = \log(1/r)`$, and $`A \pm B = e^{i s} V_\pm`$ on the $`2\pi`$-periodic 3-torus $`(X, \xi, \zeta)`$. The extra transverse gradient adds $`-\frac{1}{2}(\lvert A_Z\rvert^2 + \lvert B_Z\rvert^2)`$ to the averaged Lagrangian, yielding the exact 2D slow envelope PDE

```math
i V_s + V_{\xi\xi} + 2 r V_{\zeta\zeta} + (\lvert V\rvert^2 - 1) V = 0,
```

for $`V = V_+`$ (with $`V_-(s, \xi, \zeta) = V_+(s, \xi + \pi, \zeta)`$ preserved identically). At $`r = 0`$, the exact single-exchange breather is $`F(s, \xi) = (-\sinh s + i d\cos\xi)/(\cosh s - d\cos\xi)`$ ($`d = 1/\sqrt{2}`$). Given smooth $`2\pi`$-periodic timing lead $`f(\zeta)`$ and spatial-phase shift $`g(\zeta)`$ (periodic mod $`2\pi`$), initialize **only** the first-event profile $`U(s, \xi, \zeta) = F(s + f(\zeta), \xi + g(\zeta))`$ at $`s = -L`$ ($`V_+(-L) = U(-L)`$) with **no** externally seeded second exchange. Setting $`v_\pm = (1 \pm i)/\sqrt{2}`$, $`\sigma = s + f`$, $`\chi = \xi + g`$, the exact breather tails are

```math
U = 1 + 2 v_+ e^\sigma \cos\chi + O(e^{2\sigma}) \;\; (s \to -\infty), \qquad U = -1 - 2 v_- e^{-\sigma}\cos\chi + O(e^{-2\sigma}) \;\; (s \to +\infty),
```

where the minus sign on the outgoing tail follows directly from $`F + 1 = (e^{-s} - (1 - i)d\cos\xi)/(\cosh s - d\cos\xi)`$ and is essential for the phase of the secondary exchange.

**Theorem 6.1 (Adjoint Curvature Excitation, Independent Local Flux Readout, Hidden Quadrature Balance, and Matched Second Nonlinear Exchange).**
*Fix smooth $`2\pi`$-periodic $`f, g`$ and define the local curvature-driven amplitudes $`a(\zeta) = \frac{10}{3} f''(\zeta)`$, $`b(\zeta) = 2 g''(\zeta)`$, and $`\rho(\zeta) = \sqrt{a(\zeta)^2 + b(\zeta)^2}`$.*

1. *(Adjoint projection and independent local flux readout.)* Writing $`V = U + r W + \dots`$ ($`W(-L) = 0`$), pairing the linearized operator with the exact decaying zero modes $`P_1 = F_\sigma`$, $`P_2 = F_\chi`$ under $`\Omega(P, W) = \mathrm{Im}\langle\bar{P} W\rangle_\xi`$ gives $`\partial_s\Omega(P_j, W) = 2\,\mathrm{Re}\langle\bar{P}_j U_{\zeta\zeta}\rangle_\xi`$. All first-derivative quadratic terms $`(f', g')`$ integrate to zero over $`s \in (-\infty, \infty)`$, while $`J_1 = \int \langle\lvert P_1\rvert^2\rangle\,ds = 10/3`$ and $`J_2 = \int \langle\lvert P_2\rvert^2\rangle\,ds = 2`$ (using $`u = \cosh\sigma`$, $`\langle\lvert P_1\rvert^2\rangle = 2\sqrt{2} u^3/(2 u^2 - 1)^{5/2}`$, $`\langle\lvert P_2\rvert^2\rangle = \sqrt{2} u/(2 u^2 - 1)^{3/2}`$), forcing the growing tail of $`W`$ to equal $`2 v_+ e^{s+f}(a\cos\chi + b\sin\chi) + O(e^{s - 2L})`$. Independently, the exact local conservation laws for $`m = \langle\lvert V\rvert^2\rangle_\xi`$ and $`j = \mathrm{Im}\langle\bar{V} V_\xi\rangle_\xi`$,
   ```math
   m_s = -4 r\,\partial_\zeta \mathrm{Im}\langle\bar{V} V_\zeta\rangle_\xi, \qquad j_s = -4 r\,\partial_\zeta \mathrm{Re}\langle\bar{V}_\zeta V_\xi\rangle_\xi,
   ```
   yield at the intermediate time $`s = L/2 + O(1)`$ the flux-balance readout
   ```math
   m - 1 = -8 r f''(\zeta) + o(r), \qquad j = -8 r g''(\zeta) + o(r),
   ```
   recovering $`a = -5(m - 1)/(12 r) + o(1)`$ and $`b = -j/(4 r) + o(1)`$ directly from inter-slice fluxes without accessing the first-harmonic quadrature.
2. *(Hidden growing quadrature at the apparent midpoint minimum and matched second exchange.)* In any fixed high Sobolev norm $`H^m(\mathbb{T}^2_{\xi,\zeta})`$, uniform propagator bounds $`\|e^{t\mathcal{L}}\| \le C e^t`$ yield $`\|V - U\| \le C r(1 + L)e^s`$ and $`\|V - U - r W\| \le P(L) r^2(e^s + e^{2s})`$ on $`[-L, s_m]`$ ($`s_m = 2L/3`$). On any bounded $`\eta = s - L/2`$,
   ```math
   \begin{aligned}
   V + 1 &= 2\sqrt{r}\bigl[-v_- e^{-\eta - f}\cos\chi + v_+ e^{\eta + f}(a\cos\chi + b\sin\chi)\bigr] + o(\sqrt{r}), \\
   \langle\lvert B\rvert^2\rangle_\xi &= 2 r\bigl[e^{-2(\eta + f)} + \rho^2 e^{2(\eta + f)}\bigr] + o(r).
   \end{aligned}
   ```
   Whenever $`\rho(\zeta) > 0`$, the leading term attains its minimum $`4 r\rho`$ at $`\eta = -f - \frac{1}{2}\log\rho`$ with zero derivative and equal contributions from both quadratures. On a fixed bounded window containing that point in its interior, the measured minimum is $`4r\rho+o(r)`$. Moreover, if $`\inf_\zeta \rho(\zeta) > 0`$, defining the smooth $`2\pi`$-periodic second-exchange map
   ```math
   V^{(2)}(s, \xi, \zeta) = -F(s - L + h_2(\zeta),\; \xi + g_2(\zeta)), \qquad h_2 = f + \log\rho, \qquad e^{i g_2} = -e^{i g}\frac{a - i b}{\rho},
   ```
   the matching error at $`s_m = 2L/3`$ is $`O(P(L) r^{2/3})`$, propagating to $`\|V - V^{(2)}\| \le P(L) r^{2/3} e^{s - s_m}`$ across $`[2L/3, 7L/6]`$ ($`\le P(L) r^{1/6} \to 0`$ at $`7L/6`$) and proving a full second nonlinear exchange and subsequent return toward $`+1`$ with **no** externally added seed (stable under initial perturbations $`o(r^2)`$). $`\square`$

**Theorem 6.2 (First-Harmonic Winding Transition Through a Zero and Full-3D $`S^2`$ PDE Justification).**

1. *(Spectral winding transition at positive total $`B`$-work.)* For $`f(\zeta) = A_0\cos\zeta`$ and $`g(\zeta) = \pm\frac{5}{3} A_0\sin\zeta`$ ($`A_0 > 0`$ fixed, zero initial winding), $`\rho \equiv \frac{10}{3} A_0`$ and $`e^{i g_2} = e^{i(g \mp \zeta)}`$. For the complex first spatial harmonic $`M = \langle e^{-i s} B\,e^{-i\xi}\rangle_\xi`$, writing $`H(\sigma) = (-\sinh\sigma + i\cosh\sigma)\sqrt{2}(\cosh\sigma/\sqrt{\cosh^2\sigma - 1/2} - 1)`$ ($`\mathrm{Im}\,H > 0`$), uniform convergence gives $`M(0) = H(f)e^{i g} + o(1)`$ and $`M(L - \log\rho) = -H(f)e^{i g_2} + o(1)`$, enforcing
   ```math
   \mathrm{wind}_\zeta M : \; 0 \longrightarrow \mp 1
   ```
   for all sufficiently small $`r > 0`$. In the transition window $`\eta = s - L/2`$, $`M = \sqrt{r}\,e^{i g}[-v_- e^{-\eta - f} + v_+(a - i b)e^{\eta + f}]+o(\sqrt r)`$ has a leading profile that vanishes transversely at $`a = 0, b > 0, \eta = -f - \frac{1}{2}\log\rho`$, forcing an exact zero of $`M`$ inside a small $`(\eta, \zeta)`$ loop of degree $`\pm 1`$ while total $`\langle\lvert B\rvert^2\rangle_\xi = 4 r\rho + o(r) > 0`$ remains strictly positive (a spectral-projection zero, not a new conserved charge or singularity of $`N`$).
2. *(Full-3D $`S^2`$ PDE control at equal global budgets.)* In the joint limit $`r = q^2 \downarrow 0`$, $`\epsilon \downarrow 0`$, $`L = \log(1/r) = o(\log(1/\epsilon))`$ on $`-L \le s \le 7L/6`$, applying the Section 5 energy estimate on the fixed 3-torus $`(X, \xi, \zeta)`$ with $`\partial_* = (\partial_T, \partial_X, \epsilon p\partial_\xi, \epsilon q\partial_\zeta)`$ ($`m \ge 8`$) gives $`E_{\mathrm{err}} \le C\epsilon^3(1 + L)e^{C'L}`$, so $`E_{\mathrm{err}}/\epsilon = o(r^n)`$ for every fixed $`n`$ and $`D = 1 + O(\epsilon^2)`$. For the winding family of part 1, $`f`$ is even and $`g`$ odd. Exact symmetries ($`(\xi, \zeta) \mapsto (-\xi, -\zeta)`$, $`x`$-reflection, $`X \mapsto X + \pi`$) enforce zero global $`(\mathbf{P}, \mathbf{Q})`$ and allow exact matching of total cell energy with the synchronous control $`f = g = 0`$, while direct field observables $`4\epsilon^{-2}\langle e\rangle_{X,\xi} = m + o(r)`$, $`4(\epsilon^3 p)^{-1}\langle S_y\rangle_{X,\xi} = j + o(r)`$, and $`2\epsilon^{-2}\langle N_{3,t}^2 + N_{3,x}^2\rangle_{X,\xi} = \langle\lvert B\rvert^2\rangle_\xi + o(r)`$ reproduce Theorems 6.1–6.2 on the unmodified full $`S^2`$ PDE. $`\square`$

### 6.2 Tier II — Verified Numerical Certificates (Package 370 `raw/data.json`, Tables 9–10)

All `7` adjoint/flux projection formulas (plus pure-stdlib `n = 64` Gauss–Legendre verification) and all analytical error/winding/rim-degree targets across all `12` `evolution` runs (using pure-stdlib DFT for flux divergence) are recomputed from scratch in pure Python stdlib; the fine `n = 128, 256` projection quadratures and `12` 2D RK4 split-step envelope runs (`32×12`, `48×20`) are audited directly against `packet_370/raw/data.json`.

**Table 9 (Package 370 — Adjoint/Flux Projection Convergence and Fine-Grid $`48\times 20`$ Secondary-Exchange & Winding Runs at $`f = 0.3\cos\zeta, g = \pm 0.5\sin\zeta`$ ).**
*Top block: max error across all `7` projection integrals (`J_1 = 10/3, J_2 = 2, cross = 0, -2\cos\zeta, -2\sin\zeta, -0.6\sin\zeta, \cos\zeta`) over $`s \in [-12, 12]`$ (`n = 64, 128, 256`). Bottom block: $`48\times 20`$ (`steps = 96`) 2D split-step RK4 runs (`mass48` $`\le 1.418 \times 10^{-7}`$, `32×12 -> 48×20` `resolution` $`\le 6.175 \times 10^{-6}`$, `wind` $`\le 2.221 \times 10^{-16}`$, `degree` $`\le 5.552 \times 10^{-16}`$, `edge step` $`\le 1.544`$, rim min modulus $`/\sqrt{r} > 0.43`$; synchronous control `sgn = 0` stays flat at $`4.122 \times 10^{-9}`$).*

| Block / Grid | Param. ($`n`$ / $`L`$) | Sign $`g`$ | Col 1 (Proj. Err. / $`b`$ Pass 1) | Col 2 ($`b`$ Midpoint) | Col 3 ($`b`$ Pass 2) | Col 4 (Wind 1 / 2) | Col 5 (Rim Index) |
|---|---:|---:|---:|---:|---:|---:|---:|
| Proj. (`7` ints) | `64` | `1` | `0.01822303` | `—` | `—` | `—` | `—` |
| Proj. (`7` ints) | `128` | `1` | `1.809067e-05` | `—` | `—` | `—` | `—` |
| Proj. (`7` ints) | `256` | `1` | `9.084511e-11` | `—` | `—` | `—` | `—` |
| Evol. `48×20` | `6` | `1` | `0.66228436` | `0.010932408` | `0.64593096` | `0` / `-1` | `1` |
| Evol. `48×20` | `8` | `1` | `0.66294777` | `0.0014678946` | `0.66059866` | `0` / `-1` | `1` |
| Evol. `48×20` | `10` | `1` | `0.66303782` | `0.00019837081` | `0.66267261` | `0` / `-1` | `1` |
| Evol. `48×20` | `12` | `1` | `0.66305001` | `2.6840191e-05` | `0.66299343` | `0` / `-1` | `1` |
| Evol. `48×20` | `10` | `-1` | `0.66303782` | `0.00019837081` | `0.66267261` | `0` / `1` | `-1` |
| Evol. `48×20` | `10` | `0` | `0.70710678` | `9.0795737e-05` | `4.1223072e-09` | `0` / `0` | `0` |

**Table 10 (Package 370 — Flux Balance, Local Section Readout, Midpoint Quadratures, and Corrected vs. Old-Sign Second-Exchange Amplitude Errors at $`n = 48`$ ).**
*Every row demonstrates monotonic asymptotic convergence in $`L = \log(1/r)`$ for the corrected outgoing-tail phase (`M at s = L` drops from `0.126173` at $`L = 6`$ to `0.000422546` at $`L = 12`$), whereas the rejected opposite tail sign stays stuck above `1.169` across all $`L`$. Audit ceilings across all 12 runs: `balance48` $`\le 3.617 \times 10^{-5}`$, `cuts12` $`\le 4.246 \times 10^{-3}`$, `quadratures12` $`\le 6.088 \times 10^{-4}`$, `work12` $`\le 1.232 \times 10^{-3}`$, `exit12` $`\le 4.585 \times 10^{-4}`$.*

| $`L`$ | Sign $`g`$ | Balance Err. | Section Readout Err. | Quadratures Err. | Work Err. | $`M`$ Err. (Corr.) | $`M`$ Err. (Old Sign) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `6` | `1` | `3.61636e-05` | `0.700921` | `0.164574` | `0.452592` | `0.126173` | `1.16924` |
| `8` | `1` | `3.61221e-05` | `0.125923` | `0.0249972` | `0.0601238` | `0.0175133` | `1.17168` |
| `10` | `1` | `3.61537e-05` | `0.023512` | `0.00395067` | `0.00860357` | `0.00272523` | `1.17159` |
| `12` | `1` | `3.61591e-05` | `0.00424566` | `0.000608702` | `0.00123135` | `0.000422546` | `1.17158` |
| `10` | `-1` | `3.61537e-05` | `0.023512` | `0.00395067` | `0.00860357` | `0.00272523` | `1.17159` |
| `10` | `0` | `2.44556e-12` | `2.44543e-12` | `5.07582e-05` | `9.07978e-05` | `4.53999e-05` | `4.53999e-05` |

---

<a id="p371"></a>
## 7. Package 371: Moving-Window Background Exclusion, Growing-Scale Spiral Polar Flips, and Equal-Tensor Pair Separation

### 7.1 Tier I — Exact Continuum Theorems (Package 371 `BALANCE.md`, `SEED.md`, `PASS.md`, `WINDOW.md`, `PAIR.md`)

In open $`\mathbb{R}^3`$, consider exact homogeneous equatorial backgrounds $`N_b = (\cos\Phi, \sin\Phi, 0)`$ with linear phase $`\Phi`$ ($`1 + \partial_\mu\Phi\partial^\mu\Phi > 0`$). Subtracting the background before integration ($`\Delta\rho = \rho - \rho_b`$, $`\Delta F = F - F_b`$, compactly supported on every finite time slice), any moving bounded domain $`B_v(t) = B + v t`$ obeys the exact flux balance

```math
\frac{d}{dt}\int_{B_v(t)} \Delta\rho\,d^3x = -\int_{\partial B_v(t)} (\Delta F - v\Delta\rho)\cdot n\,d\sigma.
```

**Theorem 7.1 (Zero-Budget Background Trichotomy and Nonlinear Growing-Scale Polar Flip Over the Spatial Spiral).**

1. *(Exact exclusion on timelike rotor and null wave vs. instability on spatial spiral.)*
   - *Timelike rotor ($`\Phi = a t, \lvert a\rvert < 1`$, including quiet vacuum $`a = 0`$):* Pointwise $`h - a q - \sqrt{1 - a^2} \ge \sqrt{1 + \lvert\Pi\rvert^2} - \lvert a\rvert\lvert\Pi\rvert - \sqrt{1 - a^2} \ge 0`$ forces any compact perturbation with $`\Delta E = \Delta Q_3 = 0`$ to satisfy $`N \equiv N_b`$ identically.
   - *Null equatorial wave ($`\Phi = a(t - x)`$):* Pointwise $`h - 1 - S_x \ge \sqrt{\lvert S\rvert^2 + \lvert B\rvert^2} - S_x \ge 0`$ forces any compact perturbation with $`\Delta E = \Delta P_x = 0`$ to have spatial rank $`\le 1`$, $`N_y = N_z = 0`$, and $`\Pi = -N_x`$, hence $`N \equiv N_b`$ identically by transverse compact support.
   - *Spatial spiral ($`\Phi = k x, k > 0`$, $`H = \sqrt{1 + k^2}`$, $`c = 1/H`$, $`\mu = k/H`$):* Writing $`N = (\cos u\cos(kx + v), \cos u\sin(kx + v), \sin u)`$, let $`b \ge 0`$ be a smooth sum of two identical separated radial humps centered at opposite points on the $`x`$-axis separated by an odd multiple of $`\pi/k`$, stretched so $`K_b = \int(k^2 b^2 - b_x^2 - H^2\lvert\nabla_\perp b\rvert^2)\,d^3r > 0`$. Setting $`u = \epsilon b`$, $`v = 0`$, $`\Pi = \ell(\epsilon)\epsilon b N_u`$, there is a unique positive $`\ell(\epsilon) = \ell_0 + O(\epsilon^2)`$ ($`\ell_0 = \sqrt{K_b/\int b^2}`$) with exact $`\Delta E = 0`$, and by parity and half-period opposition **all 10 Poincaré and 3 internal Noether global integral differences vanish identically**.
2. *(Full-PDE growing-scale nonlinear polar flip.)* In rescaled coordinates $`\xi = (x/c, y, z)`$, the linearized latitude obeys $`u_{tt} - \Delta_\xi u - \mu^2 u = 0`$ while $`v_{tt} - \Delta_\xi v = 0`$. Let $`\tilde{b}(\xi) = b(c\xi_1, \xi_2, \xi_3)`$, $`A = \frac{1}{2}(1 + \ell_0/(H\mu))(\mu/(2\pi))^{3/2}\int \tilde{b}\,d^3\xi > 0`$, and define the large passage time $`T`$ by $`\epsilon A T^{-3/2} e^{\mu T} = 2`$. Using uniformly local weighted Sobolev norms $`H^j_{\mathrm{uloc}}`$ ($`j \ge 6`$) in singularity-free coordinates $`m = R_3(-k x) N = (\cos w\cos u_*, \sin w, \cos w\sin u_*)`$, there exists $`\gamma > 0`$ such that for all sufficiently small $`\epsilon > 0`$ the full $`S^2`$ PDE extends smoothly across $`-\mu^{-1}\log T \le s = t - T \le \gamma\log T`$ and satisfies uniformly in $`\mathbb{R}^3`$ (including first derivatives)
   ```math
   m(t, \xi) = (\cos U, 0, \sin U) + O(T^{-1/4}), \qquad U(s, \xi) = 2\arctan\exp\!\left(\mu s - \frac{\mu\lvert\xi\rvert^2}{2 T}\right),
   ```
   bridging the early low-frequency Gaussian growth $`(l, l_t) = \epsilon A t^{-3/2} e^{\mu t} e^{-\mu\lvert\xi\rvert^2/(2t)}(1, \mu) + O(d(t)/t)`$ to the exact homogeneous full-PDE polar-flip trajectory $`U_t = \mu\sin U`$ ($`h \equiv H`$, $`D \ge 1/(1 + k^2)`$). $`\square`$

**Theorem 7.2 (Universal Axial-Current Weakening, Moving-Window Escape vs. Intersection, Cylinder Charge Compensation, and Equal-Tensor Pair Separation).**

1. *(Silent local energy vs. universal axial-current weakening and growing-cylinder compensation.)* Setting $`\eta = \xi/\sqrt{T}`$, $`\sigma = s - \lvert\eta\rvert^2/2`$, $`Z(\sigma) = \mathrm{sech}^2(\mu\sigma)`$, and $`C = N\cdot N_b`$, the full solution obeys uniformly across $`[-\mu^{-1}\log T, \gamma\log T]`$:
   ```math
   C = -\tanh(\mu\sigma) + o(1), \qquad (\Delta h, \Delta S_i, \Delta T^{xx}, \Delta q) \to 0, \qquad \Delta j_x = \mu Z + o(1), \qquad \Delta T^{yy}, \Delta T^{zz} = k\mu Z + o(1).
   ```
   Across any bounded moving window centered at $`r_c(t) = \sqrt{T}(c\eta_1, \eta_2, \eta_3) + v(t - T)`$ ($`\lvert v\rvert < 1`$), the unit-area fluxes across $`+e_x`$ obey the universal limits (independent of $`k > 0`$, $`v`$, and bump width)
   ```math
   \int (\Delta j_x - v_x\Delta q)\,dt \longrightarrow 2, \qquad \int (\Delta S_x - v_x\Delta h)\,dt \longrightarrow 0, \qquad \int \Delta T^{yy}\,dt \longrightarrow 2 k,
   ```
   while $`C \to -1`$ for $`\frac{1}{2}\gamma\log T \le s \le \gamma\log T`$ (and Lorentz boosts along $`x`$ preserve the proper-time flux integral `2`). On the growing cylinder $`0 < x < c A\sqrt{T}, y^2 + z^2 < B^2 T`$, the rescaled excess charge obeys
   ```math
   \lim_{\epsilon\downarrow 0} \frac{\Delta Q_{\mathrm{cyl}}(T + s)}{T} = 2\pi\int_0^B \rho\,d\rho\left[\tanh\bigl(\mu(s - \rho^2/2)\bigr) - \tanh\bigl(\mu(s - (A^2 + \rho^2)/2)\bigr)\right] > 0,
   ```
   with exact opposite sign on $`-c A\sqrt{T} < x < 0`$. Outside the background characteristic cone ($`\lvert\xi\rvert > R + t`$), domain-of-dependence uniqueness forces $`N \equiv N_b`$ **identically**; hence a bounded window moving along $`x`$ at speed $`c < v_x < 1`$ starting at a hump leaves the perturbed cone in finite time and sees **exact zero** difference, whereas an identical-velocity window crossing the origin at $`t = T`$ sees the full $`C \to -1`$ flip and flux `2`.
2. *(Identical initial $`(T^{\mu\nu}, J_3^\nu, 13\text{ global budgets})`$ pair separation.)* Let $`b_0`$ be the balanced pair in Theorem 7.1. With $`b_\pm(r) = b_0(x, y - Y_0, z) \pm b_0(x, y + Y_0, z)`$ (disjoint $`y`$-shifted copies with equatorial reflection of one copy in $`b_-`$, common $`\ell(\epsilon)`$), the two preparations have identical initial $`T^{\mu\nu}`$, axial current $`J_3^\nu`$, support, centers, and all 13 global integrals. Yet $`b_-`$ suppresses the zero Fourier mode by $`-2i\sin(Y_0 p_2)`$ ($`d_-(t) = \epsilon e^{\mu t}(1 + t)^{-2}`$), so for fixed $`0 < \gamma < 1/(2\mu)`$ small enough for Theorem 7.1(2), on the entire common interval $`0 \le t \le T_+ + \gamma\log T_+`$ we have $`\|(m_- - e_1, \partial m_-)\|_\infty \le C(\epsilon + T_+^{-1/2 + \mu\gamma}) \to 0`$: in the same window crossing at $`T_+`$, the limits are $`C\to-1`$ for $`b_+`$ and $`C\to+1`$ for $`b_-`$ on $`\tfrac12\gamma\log T_+\le t-T_+\le\gamma\log T_+`$. The axial fluxes integrated over the full window of part 1 tend to 2 and 0, respectively. Separately, $`b_-`$ flips later at $`T_-`$ defined by $`\epsilon A_- T_-^{-2} e^{\mu T_-} = 2`$ ($`A_- = A_+\mu Y_0`$), giving delay
   ```math
   T_- - T_+ = \frac{\log T_+}{2\mu} - \frac{\log(\mu Y_0)}{\mu} + o(1), \qquad U_-(s, \xi) = 2\arctan\!\left[\eta_2\exp\!\left(\mu s - \frac{\mu\lvert\eta\rvert^2}{2}\right)\right] \quad \bigl(\eta = \xi/\sqrt{T_-},\; s = t - T_-\bigr),
   ```
   crossing opposite poles on $`y > 0`$ vs. $`y < 0`$ while $`N_3 \equiv 0`$ on the reflection plane $`y = 0`$. $`\square`$

### 7.2 Tier II — Verified Numerical Certificates (Package 371 `raw/data.json`, Tables 11–12)

All `27` pointwise initial `4×4` Lorentzian state triples (`81` `4×4` states across `pos`, `flip`, `other`), all `3` `clock` transcendental root/gap identities, and all `9` `flows` homogeneous polar-flip $`J_x`$ quadratures (`n = 32, 64, 128`, Lorentz boosts at $`v = 0.83`$, and exact closed-form cylinder formula) are recomputed independently in pure Python stdlib; the 3D `seeds` bump quadratures, `9` 3D Gauss–Hermite `kernel` runs, and numerical cylinder face quadratures are audited directly against `packet_371/raw/data.json`.

**Table 11 (Package 371 — Zero-Budget Compact Spiral Seeds at $`k = 1`$, Low-Frequency Kernel Convergence at $`n = 20`$, and Pair Delay Gap).**
*Top block: four-hump seed ($`r < 10`$, centers $`(\pm 9\pi/2, \pm 13, 0)`$); pointwise audit across all 27 states: `T` `0`, `reflected current` `0`, `reflected N` `0`, `h` $`\le 4.441 \times 10^{-16}`$, `P` $`\le 9.216 \times 10^{-19}`$, `J` $`\le 5.552 \times 10^{-17}`$, `pair Q` $`\le 1.527 \times 10^{-16}`$, `64 -> 128` `resolution` $`\le 3.353 \times 10^{-14}`$, `energy` bisection $`\le 7.501 \times 10^{-15}`$. Bottom block: 3D Gauss–Hermite kernel errors at $`n = 20`$ (`kernel resolution` $`\le 4.441 \times 10^{-16}`$, `odd` $`\le 1.111 \times 10^{-16}`$) and transcendental root shift $`T_- - T_+`$ (`start time` $`\le 4.784 \times 10^{-12}`$, `late time` $`\le 8.724 \times 10^{-13}`$, `delay65536` $`\le 2.031 \times 10^{-4}`$).*

| Block | Grid / $`T_+`$ | $`\epsilon`$ / $`\log\epsilon`$ | Col 1 ($`\ell_0`$ / Err. +) | Col 2 ($`\ell`$ / Vel. +) | Col 3 (Excess $`E`$ / Err. -) | Col 4 (Gap $`T_- - T_+`$) | Col 5 (Asymp. Gap) |
|---|---:|---:|---:|---:|---:|---:|---:|
| Seed | `32` | `0.05` | `0.8916115226` | `0.8913691708` | `-1.9147e-16` | `—` | `—` |
| Seed | `64` | `0.05` | `0.8916115057` | `0.8913691539` | `-5.55e-16` | `—` | `—` |
| Seed | `128` | `0.2` | `0.8916115057` | `0.8877387067` | `-7.5001e-15` | `—` | `—` |
| Seed | `128` | `0.1` | `0.8916115057` | `0.8906423396` | `1.236e-16` | `—` | `—` |
| Seed | `128` | `0.05` | `0.8916115057` | `0.8913691539` | `1.2655e-16` | `—` | `—` |
| Kernel + Clock | `4096` | `-2888.62930` | `0.0517621` | `0.03693633` | `0.02627172` | `2.746187` | `2.744292` |
| Kernel + Clock | `16384` | `-11575.47799` | `0.0132365` | `0.009449161` | `0.006710784` | `3.725193` | `3.724550` |
| Kernel + Clock | `65536` | `-46329.11105` | `0.003328022` | `0.002376029` | `0.001686806` | `4.705011` | `4.704808` |

**Table 12 (Package 371 — Homogeneous Polar-Flip Flux Integrals and Growing-Cylinder Compensation at $`n = 128, v = 0.83`$ ).**
*Across $`k \in \{0.4, 1.0, 2.0\}`$, $`\int \Delta j_x\,dt \to 2`$ identically (`transport128` $`\le 1.518 \times 10^{-10}`$), transverse pressure integral $`\int \Delta T^{yy}\,dt \to 2 k`$ (`pressure` $`\le 4.774 \times 10^{-15}`$), `energy block` $`\le 8.375 \times 10^{-15}`$, Lorentz `boost` $`\le 6.662 \times 10^{-16}`$, `observer` $`\le 8.882 \times 10^{-16}`$, `flip` `0`, and cylinder face difference at $`A = 1.6, B = 1.4, s = 0.75`$ matches the exact closed form (`cylinder` $`\le 2.303 \times 10^{-10}`$).*

| $`k`$ | $`n`$ | Sampled $`\min D`$ | Exact $`\min D`$ | $`\int \Delta j_x\,dt`$ | $`\int \Delta T^{yy}\,dt`$ | Face Diff. (Num.) | Cylinder Exact |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.4` | `128` | `0.867930` | `0.862069` | `1.99999999985` | `0.7999999999` | `2.792254733` | `2.792254733` |
| `1.0` | `128` | `0.521436` | `0.5` | `1.99999999985` | `1.9999999998` | `4.789222284` | `4.789222285` |
| `2.0` | `128` | `0.235378` | `0.2` | `1.99999999985` | `3.9999999997` | `5.640335533` | `5.640335533` |

---

<a id="p372"></a>
## 8. Package 372: Null-Wave Second-Order Radon Readout, Exact Invisibility Criterion, and Cone-Edge Charge Compensation

### 8.1 Tier I — Exact Continuum Theorems (Package 372 `FIELD.md`, `PLANES.md`, `READ.md`, `CONTROL.md`, `VOLUME.md`)

Over the exact equatorial null wave $`N_b = (\cos A, \sin A, 0)`$ with $`A = a(t - x)`$ ($`a > 0`$, $`D_b = 1`$, $`T_b^{00} = T_b^{0x} = a^2`$, $`q_b = j_b^x = a`$), introduce unit-Jacobian rectified coordinates

```math
H = \sqrt{1 + a^2}, \qquad T = \frac{t}{H}, \qquad X = H\!\left(x - \frac{a^2 t}{H^2}\right), \qquad R = (X, y, z), \qquad \lambda = \frac{a}{H}, \qquad L = \partial_T + \partial_X,
```

in which the background graph metric is flat Minkowski $`m = -dT^2 + \lvert dR\rvert^2`$, $`A = \lambda(T - X)`$, $`K = m^{-1} dA = -\lambda L`$, and $`P = \partial_T^2 - \Delta_R`$. Launch compact meridional velocity data at $`t = 0`$ ($`0\not\equiv g \in C_c^\infty(\mathbb{R}^3)`$):

```math
N = N_b, \qquad \Pi = a e_\theta + H\epsilon g(R) e_3 \qquad \bigl(e_\theta = (-\sin A, \cos A, 0)\bigr).
```

Then $`h^2 = H^4 + H^2\epsilon^2 g^2`$, $`D = H^4/h^2`$, $`S_i = S_{bi}`$, $`q = a`$, $`\Delta E > 0`$, and $`\Delta P = \Delta Q_3 = 0`$. Taking $`g = g_1 \pm g_2`$ with disjoint supports and $`\int g_i(R) e^{i\lambda X}\,d^3R = 0`$ makes initial $`(N, T^{\mu\nu}, J_3^\nu)`$ and **all 13** global Noether integrals match identically across the relative sign, while each isolated launch has identical $`(T^{\mu\nu}, J_3^\nu, \phi)`$ under $`g_i \mapsto -g_i`$.

**Theorem 8.1 (Second-Order Radon Plane-Section Readout, Necessary and Sufficient Invisibility Criterion, and Three Nested-Shell Regimes).**
*Expanding $`u = \epsilon w + \dots`$, $`\phi = \epsilon^2 p + \dots`$ gives $`P w = 0`$ ($`(w, w_T)_0 = (0, g)`$) and $`P p = \lambda L(w^2)`$ ($`(p, p_T)_0 = (0, -\lambda g^2/2)`$). Define the Radon transform $`G(n, s) = \int g(b)\,\delta(s - n\cdot b)\,d^3b`$ ($`n \in S^2`$), $`d_n = T - n\cdot R + s`$, and $`C_0 = (64\pi^3)^{-1}`$.*

1. *(Exact post-wave Radon formula and strict positivity.)* For every interior point after direct spherical waves pass ($`T > \max_{b\in\mathrm{supp}\,g}\lvert R - b\rvert`$), $`w`$ and the free part of $`p`$ vanish identically, leaving $`p = \lambda L P_+^{-1}(w^2)`$ and
   ```math
   P_+^{-1}(w^2) = C_0 \int G(n, s)^2 d_n^{-1}\,ds\,d\Omega_n, \qquad p = -\lambda C_0 \int (1 - n_X) G(n, s)^2 d_n^{-2}\,ds\,d\Omega_n, \qquad p_T = 2\lambda C_0 \int (1 - n_X) G(n, s)^2 d_n^{-3}\,ds\,d\Omega_n.
   ```
   For every nonzero $`g`$, $`p < 0`$ and $`p_T > 0`$ strictly throughout the late cone, with late inverse-distance limit
   ```math
   \lim_{T\to\infty} T^3 p_T(T, R) = 2\lambda C_0 \int G(n, s)^2\,ds\,d\Omega_n = \frac{\lambda}{16\pi^2}\iint \frac{g(b) g(h)}{\lvert b - h\rvert}\,d^3b\,d^3h > 0,
   ```
   sourced by receding meeting spheres of radius $`\ge (T - \lvert R - b\rvert)/2`$ while $`P p = 0`$ inside the late window.
2. *(Exact second-order invisibility equivalence and three nested-shell benchmarks.)* Subtracting both isolated launches, the mixed second-order axial-current density $`p_{T,\mathrm{mix}}`$ vanishes on an open subset of the late cone **if and only if**
   ```math
   G_1(n, s)\,G_2(n, s) = 0 \qquad \text{for all } (n, s) \in S^2 \times \mathbb{R}.
   ```
   Using radial shells $`b_j(r) = f(r - j d)/r`$ ($`d = \pi/\lambda`$, $`0 < \delta < d/4`$, $`f \ge 0`$ even in $`C_c^\infty(-\delta, \delta)`$, $`B_j(s) = 2\pi\int_{\lvert s\rvert}^\infty f(r - j d)\,dr`$, $`M = 2\pi\int f\,dr`$, all satisfying $`\int b_j e^{i\lambda X}\,d^3R = 0`$), the center difference $`D_{12}(T) = \frac{\lambda}{2\pi^2}\int G_1(s) G_2(s)(T + s)^{-3}\,ds`$ separates three exact regimes:
   - *Exp. 1 ($`g_1 = b_1, g_2 = b_2`$):* $`D_{12}(T) = \lambda M^2 d/(\pi^2 T^3) + O(T^{-5}) > 0`$.
   - *Exp. 2 ($`g_1 = b_1, g_2 = b_2 - b_3`$):* $`B_1(B_2 - B_3) \equiv 0`$, so $`p_{T,\mathrm{mix}} \equiv 0`$ **identically everywhere in the late cone**, despite strictly nonzero nonlinear wave contact at $`r = 3d/2, T = d/2, X = 0`$ ($`L(w_1(w_2 - w_3)) = \partial_T(w_1 w_2) = M/(18\pi d^2) > 0`$ for $`f(0) = 1`$).
   - *Exp. 3 ($`g_1 = 2 b_1 - b_2, g_2 = b_3`$):* $`\int G_1 G_2 = 0`$ kills $`T^{-3}`$ on every interior ray, yet $`\int s^2 G_1 G_2 = -4 M^2 d^3`$ gives $`D_{12}(T) = -12\lambda M^2 d^3/(\pi^2 T^5) + O(T^{-7})`$. $`\square`$

**Theorem 8.2 (Full-PDE $`H^j`$ Error Bounds and Cone-Edge Expulsion of Negative Charge Compensation).**

1. *(Full-PDE control.)* For fixed $`a > 0`$ and nonzero smooth compactly supported $`g`$, commutated graph-metric energy estimates ($`\mathcal{E}_j' \le C\mathcal{E}_j^2`$, $`j = 12`$) yield on $`0 \le T \le c_*/\epsilon`$ ($`\tau = 1 + T`$) the uniform bounds
   ```math
   \lvert u - \epsilon w\rvert + \lvert\partial(u - \epsilon w)\rvert \le C\epsilon^3\tau^2, \qquad \lvert\phi - \epsilon^2 p\rvert + \lvert\partial(\phi - \epsilon^2 p)\rvert \le C\epsilon^4\tau^3,
   ```
   making the late axial-charge density $`(q - a)/H = \epsilon^2 p_T + O(\epsilon^4\tau^3)`$ rigorously resolved in the joint limit $`T \to \infty, \epsilon \downarrow 0, \epsilon^2 T^6 \to 0`$ (and $`\epsilon^2 T^8 \to 0`$ for the $`T^{-5}`$ difference of Exp. 3).
2. *(Interior positive accumulation and expulsion of negative compensation to the cone edge.)* Integrating the exact excess axial charge over the interior ellipsoid $`\mathcal{E}_b(T) = \{\lvert R\rvert < b T\}`$ ($`0 < b < 1`$, $`d^3r = d^3R/H`$) in the joint limit $`\epsilon^2 T^6 \to 0`$ yields
   ```math
   \frac{1}{\epsilon^2}\int_{\mathcal{E}_b(T)} (q - a)\,d^3r \longrightarrow A_g\,F(b), \qquad F(b) = 2\pi\!\left(\frac{b}{1 - b^2} - \mathrm{artanh}\,b\right) > 0,
   ```
   where $`A_g = \lim T^3 p_T > 0`$. Since $`\Delta Q_3 = 0`$ globally, $`q - a > 0`$ pointwise inside $`\mathcal{E}_b(T)`$, and $`N \equiv N_b`$ identically for $`\lvert R\rvert > T + R_*`$, the entire negative compensating charge is expelled into an arbitrarily thin relative shell $`b T \le \lvert R\rvert \le T + R_*`$ near the direct light cone, while $`F(b) \to +\infty`$ as $`b \uparrow 1`$ forces $`\epsilon^{-2}\int\lvert q - a\rvert\,d^3r \to +\infty`$. $`\square`$

### 8.2 Tier II — Verified Numerical Certificates (Package 372 `raw/data.json`, Tables 13–14)

All `6` `audit_start` exact `4×4` states, both `currents` second-order inversions, all `3` `circle` closed-form formulas + `n = 16, 64` quadratures, all `4` `volume` formulas + Gauss–Legendre checks, and coarse `n = 24` radial shell integrals are recomputed in pure Python stdlib; `n = 256` circle and `n = 48, 96` radial shell series/retarded checks are audited directly against `packet_372/raw/data.json`.

**Table 13 (Package 372 — Nested-Shell Start Work, Exp. 2 Contact Derivative, and Interior-Cone Volume Factor $`F(b)`$ ).**
*Start & current audit across `audit_start`/`currents`/`circle`: `D` $`\le 1.111 \times 10^{-16}`$, `energy`/`momentum` $`\le 1.777 \times 10^{-15}`$, `charge` $`\le 3.331 \times 10^{-16}`$, `current extrapolated` $`\le 9.707 \times 10^{-10}`$, `circle 64` $`\le 5.552 \times 10^{-16}`$, `total Q` $`\le 1.175 \times 10^{-14}`$, `volume` $`\le 5.640 \times 10^{-14}`$, `work resolution` $`\le 8.217 \times 10^{-8}`$, `contact derivative` $`\le 8.592 \times 10^{-7}`$.*

| Block | Grid $`n`$ / $`b`$ | Exp. 1 Work / $`F(b)`$ Num. | Exp. 2 Work / $`F(b)`$ Exact | Exp. 3 Work | Exp. 2 Contact $`\partial_T(w_1 w_2)`$ |
|---|---:|---:|---:|---:|---:|
| Work (`ε=0.2`) | `24` | `0.44823979150` | `0.67237687390` | `1.34429809570` | `0.00355711393` |
| Work (`ε=0.2`) | `48` | `0.44823975467` | `0.67237681867` | `1.34429798524` | `0.00355711392` |
| Work (`ε=0.2`) | `96` | `0.44823975468` | `0.67237681867` | `1.34429798524` | `0.00355711392` |
| Volume | `0.15` | `0.01452829199` | `0.01452829199` | `—` | `—` |
| Volume | `0.5` | `0.7373979096` | `0.7373979096` | `—` | `—` |
| Volume | `0.75` | `4.657917783` | `4.657917783` | `—` | `—` |
| Volume | `0.9` | `20.51222885` | `20.51222885` | `—` | `—` |

**Table 14 (Package 372 — Center Axial-Current Difference $`D_{12}(T)`$ Across All Three Regimes at $`n = 96, \lambda = 1/2, d = 2\pi`$ ).**
*Exp. 2 is identically `0` in both the Radon formula and direct retarded spherical-wave stencil. Across all grids/times: `delayed absolute` $`\le 5.720 \times 10^{-13}`$, `delayed relative 0` $`\le 8.977 \times 10^{-10}`$, `delayed relative 2` $`\le 1.764 \times 10^{-7}`$, `moment0 96` $`\le 8.608 \times 10^{-16}`$, `moment2 96` $`\le 8.882 \times 10^{-16}`$.*

| $`T/d`$ | Exp. 1 ($`D_{12}`$) | Exp. 2 ($`D_{12}`$) | Exp. 3 ($`D_{12}`$) | Ratio to $`T^{-3}`$ Asymp. (1) | Ratio to $`T^{-5}`$ Asymp. (3) | Max Direct-Integral Diff. |
|---:|---:|---:|---:|---:|---:|---:|
| `4` | `0.0014414954` | `0` | `-0.0016292334` | `1.14004745` | `1.71803384` | `5.72e-13` |
| `8` | `0.0001631799` | `0` | `-3.3475711e-05` | `1.03244354` | `1.12960912` | `9.75e-14` |
| `16` | `1.9913847e-05` | `0` | `-9.5407545e-07` | `1.00796350` | `1.03022263` | `6.31e-15` |
| `32` | `2.4744588e-06` | `0` | `-2.9155226e-08` | `1.00198185` | `1.00742970` | `2.22e-15` |
| `64` | `3.0884833e-07` | `0` | `-9.0605435e-10` | `1.00049490` | `1.00184970` | `1.6e-16` |

---

<a id="p373"></a>
## 9. Package 373: Cubic Transverse Resolution of Second-Order Hidden Pairs, Orientation-Free Length Contrast, and Transient Nodes

### 9.1 Tier I — Exact Continuum Theorems (Package 373 `SETTING.md`, `CUBIC.md`, `RETURN.md`, `OTHER.md`, `CONTROL.md`)

Retain the null-wave setup of Section 8 with $`\Pi = a e_\theta + H\epsilon(x_1 g_1(r) + x_2 g_2(r)) e_3`$ ($`x_1, x_2 \in \{0, \pm 1\}`$, $`\int_0^\infty r g_i(r)\sin(\lambda r)\,dr = 0`$) and nested radial profiles

```math
F_i(l) = \frac{1}{2}\int_{\lvert l\rvert}^\infty r g_i(r)\,dr, \qquad \mathrm{supp}\,F_1 \subset [-b, b], \qquad \mathrm{supp}\,F_2 \subset [-d, -c]\cup[c, d], \qquad 0 < b < c < d,
```

so $`G_i = 4\pi F_i`$ has $`G_1 G_2 \equiv 0`$ everywhere (hence the **entire** second-order mixed axial current vanishes identically in the late cone, including Exp. 2 of Section 8 where $`F_1 \ge 0, F_2 \le 0`$). To resolve the encounter at cubic order ($`u = \epsilon w + \epsilon^3 z + \dots`$), read the local transverse latitude $`U = N\cdot e_3`$ and transverse current projection $`V = \mathbf{J}^t\cdot e_\theta/H`$ (where $`e_\theta = \partial_t N_b/a, e_3 = N_b \times e_\theta`$) via the isolated-subtracted mixed operator $`\mathcal{M} Z = \frac{1}{2}[Z(1, 1) - Z(1, -1) - Z(0, 1) + Z(0, -1)]`$, which extracts the $`x_1^2 x_2`$ coefficient at $`O(\epsilon^3)`$. Expanding the graph-metric latitude PDE yields

```math
P z = -2\nabla_m p\cdot\nabla_m(K w) + 2 w K p - w^a w^b w_{ab} + w^2 K^2 w - w(K w)^2, \qquad (z, z_T)_0 = (0, -g^3/(2 H^2)).
```

Using $`-2\nabla_m p\cdot\nabla_m(K w) = P(p K w) - (P p) K w`$, shifting $`z \mapsto z - p K w`$ leaves every source except $`2 w K p`$ purely local cubic in $`w`$, whose mixed terms vanish identically on the past light cone $`\tau + r = T > d`$ of the center $`R = 0`$ by support separation. Introducing characteristic coordinates $`l = \tau - r`$, $`v = \tau + r`$ and the retarded quadratic potentials $`H_{11} = P_+^{-1}(w_1^2)`$, $`H_{12} = P_+^{-1}(2 w_1 w_2)`$, $`H_{22} = P_+^{-1}(w_2^2)`$, angular averaging $`\langle L^2 H_{ij}\rangle = \frac{4}{3}\partial_\tau^2 H_{ij}`$ collapses the Kirchhoff integral to two characteristic terms.

**Theorem 9.1 (Exact `112` Cubic Resolution Formula, Unique Recovery of $`F_2`$, and Arbitrarily High Moment Decay).**
*For every nested radial pair of nonzero profiles with $`0 < b < c < d`$ and every $`T > d`$, setting $`B(l) = \int_c^d F_2(s)/(s - l)\,ds`$ ($`\lvert l\rvert \le b`$):*

1. *(Exact two-path cancellation and `112` formula.)* Evaluating $`r H_{12} = -\int_c^d F_2(s)\int_{-b}^l F_1(h)/(s - h)\,dh\,ds`$ ($`\lvert l\rvert \le b`$) and $`r H_{11} = \frac{1}{2}\int_{-b}^b F_1(h)^2\log((v - h)/(l - h))\,dh`$ ($`l \in [c, d]`$), the two terms of $`z_{112}(T, 0) = -\frac{4}{3}\lambda^2\int_{-T}^T [F_1(l)\partial_\tau^2 H_{12} + F_2(l)\partial_\tau^2 H_{11}]_{v = T}\,dl`$ individually decay as $`O(T^{-1})`$ with opposite signs and **cancel identically at** $`O(T^{-1})`$, collapsing to
   ```math
   A(T) = z_{112}(T, 0) = -\frac{8\lambda^2}{3}\int_{-b}^b \frac{F_1(l)^2 B(l)}{(T - l)^2}\,dl.
   ```
   For single-signed $`F_2 \le 0`$ ($`F_2 \not\equiv 0`$), $`A(T) > 0`$ and $`A'(T) < 0`$ strictly for all $`T > d`$.
2. *(Unique recovery of the entire outer profile and arbitrary-order moment decay.)* For any fixed nonzero $`F_1`$, knowing $`A(T)`$ (or $`-A'(T)`$) on **any** open subinterval of $`T > d`$ uniquely determines the **entire** outer profile $`F_2`$ by analytic continuation and polynomial density on $`[-b, b]`$ and $`[c, d]`$: no nontrivial outer profile can hide completely in $`z_{112}`$. For sign-changing $`F_2`$, if $`M_j = \int_{-b}^b l^j F_1(l)^2 B(l)\,dl`$ is the first nonzero moment, then $`A(T) = -\frac{8}{3}\lambda^2 (j + 1) M_j T^{-j - 2} + O(T^{-j - 3})`$, and $`j`$ can be made arbitrarily large while maintaining $`\int r g_2 \sin(\lambda r)\,dr = 0`$. $`\square`$

**Theorem 9.2 (Exact `122` Path, Orientation-Free Length Contrast, Transient Node with Nonzero Current, and Full-PDE $`H^{k-6}`$ Control).**

1. *(Exact `122` path with corrected outer-boundary sign and $`O(T^{-1})`$ cancellation.)* Swapping indices in $`w_1 K p_{22} + w_2 K p_{12}`$ (the free part of $`p_{22}`$ has constant integral on $`\lvert\tau - r\rvert \le b, \tau + r > d`$ and vanishes under angular average of $`K`$), differentiating the two boundaries of $`r H_{22}`$ with $`\partial_\tau l = \partial_\tau v = 1`$ gives $`\partial_l(s - l)^{-1} = +(s - l)^{-2}`$ and $`\partial_v(v + s)^{-1} = -(v + s)^{-2}`$, hence
   ```math
   \left.\partial_\tau^2 H_{22}\right|_{v = T} = \frac{1}{T - l}\int_c^d F_2(s)^2\!\left(\frac{1}{(s - l)^2} - \frac{1}{(T + s)^2}\right)ds.
   ```
   Combining with $`\partial_\tau^2 H_{12} = 2(F_2 D_1)'/(T - s)`$ ($`D_1(s) = \int_{-b}^b F_1(l)/(s - l)\,dl`$) cancels $`O(T^{-1})`$ in the `122` path as well, giving for all $`T > d`$:
   ```math
   C(T) = z_{122}(T, 0) = \frac{4\lambda^2}{3}\int_{-b}^b \!\! \int_c^d F_1(l) F_2(s)^2\left[\frac{1}{T - l}\!\left(\frac{1}{(s - l)(T - s)} + \frac{1}{(T + s)^2}\right) + \frac{1}{(T - s)^2(s - l)}\right]ds\,dl,
   ```
   with $`C(T) > 0`$, $`C'(T) < 0`$, and $`C(T) = \frac{8}{3}\lambda^2 T^{-2}\iint F_1(l) F_2(s)^2/(s - l)\,ds\,dl + O(T^{-3})`$ whenever $`F_1 \ge 0`$ and $`F_1, F_2 \not\equiv 0`$.
2. *(Orientation-free length contrast and exact transient node with nonzero current.)* Let $`\mathcal{P}`$ be the orthogonal projector perpendicular to the background equatorial plane (requiring no choice of pole), and define the reflection-invariant subtracted lengths $`D_\pm = \lvert\mathcal{P}[N(1, \pm 1) - N(1, 0) - N(0, \pm 1) + N(0, 0)]\rvert`$. Using the full-PDE $`H^{k-6}`$ bound $`E_{k-6}(u - \epsilon w - \epsilon^3 z) \le C\epsilon^5(1 + T)^4`$ on $`d < T \le c_*/\epsilon`$ ($`k \ge 12`$),
   ```math
   \mathcal{M} U = \epsilon^3 A(T) + O(\epsilon^5\tau^4), \qquad \mathcal{M} V = -\epsilon^3 A'(T) + O(\epsilon^5\tau^4), \qquad D_\pm = \epsilon^3\lvert C(T) \pm A(T)\rvert + O(\epsilon^5\tau^4).
   ```
   For nonzero profiles $`F_1 \ge 0, F_2 \le 0`$ ($`A, C > 0`$), $`D_+ - D_- \sim 2\epsilon^3\min(A_0, C_0)/T^2 > 0`$ in the joint limit $`T\to\infty,\ \epsilon\downarrow0,\ \epsilon^2 T^6 \to 0`$ (and $`\epsilon^2 T^7 \to 0`$ for $`\mathcal{M} V`$). Writing $`A = A_0 T^{-2}(1 + \alpha_1/T + O(T^{-2}))`$ and $`C = C_0 T^{-2}(1 + \gamma_1/T + O(T^{-2}))`$, since $`\alpha_1`$ is a weighted average of $`2 l \le 2 b`$ and $`\gamma_1`$ is a weighted average of $`2 s \ge 2 c`$, we have $`\gamma_1 - \alpha_1 \ge 2(c - b) > 0`$, forcing $`C(T)/A(T)`$ strictly decreasing at large $`T`$. For any fixed interval with sufficiently large endpoints $`T_1<T_2`$, rescaling $`g_2 \mapsto \rho g_2`$ for any $`\rho \in (A(T_1)/C(T_1), A(T_2)/C(T_2))`$ preserves all equal-budget and second-order invisibility identities while creating a simple zero $`T_* \in (T_1, T_2)`$ of $`W(T) = \rho^2 C(T) - \rho A(T)`$: for sufficiently small $`\epsilon > 0`$, $`C^1`$ convergence of the signed residual divided by $`\epsilon^3`$ to $`W`$ on this fixed interval gives a simple zero of that signed quantity at $`T_\epsilon\to T_*`$. The absolute value of the unscaled residual, $`D_-`$, has a cusp at this zero. At this time $`D_-(T_\epsilon)=0`$, $`D_+(T_\epsilon) > 0`$ and the subtracted transverse current $`-\epsilon^3 W'(T_*) + o(\epsilon^3) > 0`$ remains strictly nonzero. Finally, cubic sources lie at receding radii $`r = (T - l)/2`$, $`P z = 0`$ inside $`T > r + d`$, and bounded-window excess energy decays to zero even after dividing by $`\epsilon^2`$ under $`\epsilon^2 T^6 \to 0`$. $`\square`$

### 9.2 Tier II — Verified Numerical Certificates (Package 373 `raw/data.json`, Tables 15–16)

The `local` full-metric cubic latitude inversion/product-rule check, the coarse `n = 24` nested-shell mass, neutral integrals, hidden check, contact, moments `M_0, M_1, N_0, N_1`, leading $`T^2 C`$, and all `5` scaled `112`/`122` series values, plus all `outer` five-point `H_22` sign checks are recomputed independently in pure Python stdlib; the fine `n = 48, 96` `rows` series, `points` direct convolution stencils, and `n = 48` `outer` convolution stencils are audited directly against `packet_373/raw/data.json`.

**Table 15 (Package 373 — Nested-Pair Cubic Moments and $`n = 96`$ Scaled Two-Path Cancellation & Asymptotic Series at $`\lambda = 1/2, D_0 = 2\pi`$ ).**
*Local full-metric cubic expansion: `trace` `0`, `product` `0`, `extrapolation` $`\le 7.071 \times 10^{-9}`$. Nested-pair moments across $`n = 24, 48, 96`$: `neutral` $`\le 8.510 \times 10^{-16}`$, `hidden` $`F_1 F_2 = 0`$, `cancellation` ($`N_0`$) $`\le 1.152 \times 10^{-16}`$, `contact` $`\le 7.124 \times 10^{-13}`$, `112 96` $`\le 1.877 \times 10^{-14}`$, `122 96` $`\le 1.071 \times 10^{-13}`$, `derivative` $`\le 2.258 \times 10^{-8}`$, `lengths` $`\le 2.221 \times 10^{-16}`$, `time 0.01` $`\le 6.817 \times 10^{-9}`$, `angular 0.01` $`\le 8.589 \times 10^{-9}`$. Notice $`T I_1 > 0`$ and $`T I_2 < 0`$ approach opposite limits $`\approx \pm 0.0977`$, cancelling at $`O(T^{-1})`$, while $`T^2 C / (T^2 A)`$ decreases monotonically from `2.194` at $`6 D_0`$ to `1.00988` at $`96 D_0`$.*

| Block / $`n`$ or $`T/D_0`$ | Col 1 (Contact / $`T I_1`$) | Col 2 ($`M_0`$ / $`T I_2`$) | Col 3 ($`N_1`$ / $`T^2 A`$) | Col 4 ($`T^3 V_{112}`$) | Col 5 (Lim. $`T^2 C`$ / $`T^2 C`$) | Col 6 ($`T^3 A_{\mathrm{alt}}`$) |
|---|---:|---:|---:|---:|---:|---:|
| Moments `n=24` | `0.0011239281592` | `-1.311894488` | `-0.5289783759` | `—` | `0.8418761637` | `—` |
| Moments `n=48` | `0.0011239262262` | `-1.311891316` | `-0.5289772337` | `—` | `0.841874187` | `—` |
| Moments `n=96` | `0.0011239262255` | `-1.311891315` | `-0.5289772333` | `—` | `0.8418741863` | `—` |
| Series `6` | `0.065526665` | `-0.140305397` | `0.939697255` | `1.97300409` | `2.06166367` | `0.760983345` |
| Series `12` | `0.0819837119` | `-0.117809973` | `0.90041214` | `1.83303684` | `1.26244487` | `0.726574197` |
| Series `24` | `0.0897879891` | `-0.107413159` | `0.885937673` | `1.78475397` | `1.02888213` | `0.714414396` |
| Series `48` | `0.0936251466` | `-0.102377529` | `0.879885433` | `1.76543948` | `0.931367821` | `0.709488283` |
| Series `96` | `0.0955322032` | `-0.0998947687` | `0.877145833` | `1.75693693` | `0.88581216` | `0.707304127` |

**Table 16 (Package 373 — Independent Outer-Characteristic Second-Derivative Audit of $`\partial_\tau^2 H_{22}`$ at $`T = 6 D_0, n = 48, \Delta\tau = 0.04`$ ).**
*Direct five-point finite-difference differentiation of the free spherical-wave convolution confirms the corrected positive two-boundary sign (`bottom - top`) to relative error `H22 time 0.04` $`\le 8.402 \times 10^{-10}`$ and `H22 angular 0.04` $`\le 5.655 \times 10^{-9}`$, decisively rejecting the opposite sign (`-bottom - top`) across all three test positions.*

| $`l/D_0`$ | Two-Boundary Formula (`bottom - top`) | Direct 5-Point Stencil | Rejected Old Sign (`-bottom - top`) |
|---:|---:|---:|---:|
| `-1` | `9.24519912415e-05` | `9.24519912475e-05` | `-0.000129517449383` |
| `0` | `0.000236761621057` | `0.000236761621027` | `-0.000280004655555` |
| `1` | `0.000896302493343` | `0.00089630249259` | `-0.000948194134741` |

---

## 10. Tier III — Unified Exclusion Record and Open Boundary Ledger (`OPEN 366–373`)

### 10.1 Explicitly Excluded Interpretations Across Packages 366–373

The sealed primary exclusion records (`packet_366..373/REJECTED.md`, all bundled verbatim in `PAPER_XCVII_PRIMARY_INPUTS.zip`) rule out the following over-interpretations:

- **Package 366:** Zero sectional spatial angular momentum $`l(u) \equiv 0`$ does not forbid axial internal sign transport $`Q_3 \neq 0`$; zero net angle shifts $`\Delta\beta = \Delta\gamma = 0`$ do not forbid $`Q_3 \neq 0`$; matching $`(f, e)`$ does not match all components of $`F_{\mu\nu}`$ or side energy fluxes; omitting boundary terms on a finite disk can flip the sign inferred from $`\partial_\lambda l_W`$; periodic straight supports do not provide physical 3D ring closure, nor does second-order curvature loss prove finite-time collapse or forbid an alternate bent branch.
- **Package 367:** Fixed-axis second-order excess from Package 366 cancels completely on a static start once optimal pointwise axis rotation is allowed; pointwise $`(e, S)`$ does not fix instantaneous $`X`$, and equal full $`(N, T^{\mu\nu}, \text{global budgets})`$ on disconnected regions does not fix future $`X`$; single-curve wave kinematics ($`\mathbf{r}_{tt} = \mathbf{r}_{\sigma\sigma}`$) is insufficient without neighbor compatibility $`\lvert P'\rvert\lvert Q'\rvert = 0`$; $`8\pi T < E`$ caps exact zero strain, not topological linking lifetime or long-lived localization at $`X > 0`$.
- **Package 368:** Periodic latitude oscillation alone does not vary $`X`$; exact single-slice return does not imply linear stability of the coupled transverse array; equal signed flux magnitudes across a cut do not distinguish growth from oscillation without the sign of $`J`$; matching scaled $`X`$ and $`T^{\mu\nu}`$ profiles does not fix which instability dominates across $`K = 1/\sqrt{2}`$; machine-zero finite-basis real parts do not prove stability.
- **Package 369:** Two-harmonic tracking (`homogeneous A + first B`) misses $`1/3`$ of the work at $`p = 1/2`$; positive $`\lvert B\rvert`$ does not fix transfer direction without relative phase; $`b = 3/4`$ occurs in both transient pair exchange and permanent single-channel conversion (which carry distinct $`F_{tx}`$); decoupled $`C_\pm`$ invariants at $`k = 1/\sqrt{2}`$ are reduced-order quantities, not exact full-PDE conservation laws; arbitrarily long false plateaus do not establish permanent conversion or infinite-time retention at fixed $`\epsilon`$.
- **Package 370:** A small apparent minimum of $`\langle\lvert B\rvert^2\rangle`$ with zero derivative of the leading term does not signal quiescence (decaying and growing quadratures are equal there at leading order); slow event-timing lead $`f(\zeta)`$ differs from the fast-clock shift of Section 4; harmonic winding $`\mathrm{wind}_\zeta M : 0 \to \mp 1`$ is a spectral projection property, not a conserved topological charge of $`N`$ (which stays in one hemisphere); one proved secondary exchange does not establish an infinite cycle or open-space localization.
- **Package 371:** Equal initial $`(T^{\mu\nu}, J_3^\nu, 13\text{ global budgets})`$ on the spatial spiral does not fix future window evolution; nonvanishing exterior states do not universally allow zero-budget compact perturbations (timelike rotors and null waves forbid them); the universal flux integral `2` is not a trapped charge or postulated unit; observing a flip in a moving window does not distinguish tracking a body from crossing a growing transition zone.
- **Package 372:** Departure of direct waves leaves a strictly positive $`O(\epsilon^2)`$ axial-charge interior response on a null wave; nonzero wave contact does not guarantee a nonzero second-order late axial response (Exp. 2); vanishing $`T^{-3}`$ coefficient does not imply vanishing second-order response (Exp. 3 decays as $`T^{-5}`$); the $`1/\lvert b - h\rvert`$ kernel governs a decaying response from receding spheres, not a static force or persistent local charge.
- **Package 373:** Second-order axial invisibility does not render a nested encounter undetectable (cubic latitude resolves it); individual launches carry nonzero cubic traces that must be subtracted in a common frame; the `122` path decays as $`T^{-2}`$ (not $`T^{-1}`$, once the exact outer-boundary sign is enforced); an exact zero of $`D_-`$ does not indicate return (the mixed transverse current remains nonzero); cubic signals arrive from receding radii $`r = (T - l)/2`$ and do not establish local retention.

### 10.2 Unified Open Boundary Ledger (Table 17)

**Table 17 (Unified `OPEN` Boundary Ledger Across Packages 366–373 — `33` Open Problems Bound to Verbatim `OPEN.md` Archives).**
*Every row below is verified mechanically against its verbatim `packet_366..373/OPEN.md` member inside `PAPER_XCVII_PRIMARY_INPUTS.zip`.*

| ID | Package | Open Mathematical Problem | Primary Archive Path | Status |
|---|---|---|---|---|
| `OPEN-366.1` | 366 | Minimal transverse degree: whether non-axisymmetric degree-2 maps can eliminate the logarithmic tail divergence and zero transverse $`\mathbf{Q}`$ (minimality of degree 3 unproved) | `packet_366/OPEN.md` | OPEN |
| `OPEN-366.2` | 366 | Post-unidirectional sensitivity: whether colliding sign-separated profiles preserve conformal $`l`$ sensitivity once energy enters non-conformal modes ($`L \neq I_2`$) | `packet_366/OPEN.md` | OPEN |
| `OPEN-366.3` | 366 | Moving-axis curved support: whether positive bending loss can be removed relative to a freely moving cross-section on a self-consistent field-determined curve | `packet_366/OPEN.md` | OPEN |
| `OPEN-366.4` | 366 | Origin and retention: generating exact $`l(u) \equiv 0`$ axial sign transport from pointwise rest and retaining a stable post-wave localized remnant | `packet_366/OPEN.md` | OPEN |
| `OPEN-367.1` | 367 | Smooth switching in $`X \equiv 0`$: whether $`\lvert P'\rvert \lvert Q'\rvert = 0`$ forces one factor to vanish globally on a smooth (non-analytic) closed fibre on arbitrarily short open intervals | `packet_367/OPEN.md` | OPEN |
| `OPEN-367.2` | 367 | Quantitative strain floor: deriving an explicit computable lower bound for $`\int_0^T D_*(t)\,dt`$ replacing the non-constructive compactness theorem beyond $`E_0/(8\pi)`$ | `packet_367/OPEN.md` | OPEN |
| `OPEN-367.3` | 367 | Fate of energy after strain onset: whether fourth-order strain on the conformal Hopf core forces energy dispersal or permits long-lived confinement at $`X > 0`$ | `packet_367/OPEN.md` | OPEN |
| `OPEN-367.4` | 367 | Equal-tensor data across critical dividers: what fixes future $`X`$ when full $`T^{\mu\nu}`$ coincides on a single linked core whose critical loci separate the regular region | `packet_367/OPEN.md` | OPEN |
| `OPEN-368.1` | 368 | Non-great-circle returning waves: how the universal three-pair Floquet law modifies when exact periodic returns do not lie on a single great circle | `packet_368/OPEN.md` | OPEN |
| `OPEN-368.2` | 368 | Finite-amplitude and even-sector crossover: locating the in-circle vs. out-of-circle competition boundary at finite amplitude, in even sectors, and at $`K = 1/\sqrt{2}`$ next order | `packet_368/OPEN.md` | OPEN |
| `OPEN-368.3` | 368 | Nonlinear saturation beyond linear growth: distinguishing irreversible work outflow from formation of a new returning structure on logarithmic timescales | `packet_368/OPEN.md` | OPEN |
| `OPEN-368.4` | 368 | Finite-energy domain vs. lateral boundary: comparing transverse desynchronization growth time quantitatively against side-edge arrival on a bounded finite-energy domain | `packet_368/OPEN.md` | OPEN |
| `OPEN-369.1` | 369 | Self-triggering of a second exchange: whether higher-order full-PDE residuals spontaneously seed the second channel when its leading growing projection is zeroed | `packet_369/OPEN.md` | OPEN |
| `OPEN-369.2` | 369 | Detuning and broken symmetry: behavior of nonlinear exchange under finite $`k`$-detuning ($`h \neq 0`$), absent $`x`$-reflection, or multiple growing harmonics at $`p < 1/2`$ | `packet_369/OPEN.md` | OPEN |
| `OPEN-369.3` | 369 | Fixed $`\epsilon`$ long-time fate: distinguishing repeated recurrences, high-harmonic cascade, and global restructuring at fixed nonzero $`\epsilon`$ beyond $`O(\epsilon^{-2})`$ | `packet_369/OPEN.md` | OPEN |
| `OPEN-369.4` | 369 | Open finite-work environment: whether a comparable recoil-and-return episode occurs at finite total work without transverse periodicity | `packet_369/OPEN.md` | OPEN |
| `OPEN-370.1` | 370 | Degenerate curvature zeros: what triggers subsequent exchange when $`f'' = g'' = 0`$ locally or $`\rho(\zeta)`$ vanishes at isolated slices (including constant-slope profiles) | `packet_370/OPEN.md` | OPEN |
| `OPEN-370.2` | 370 | Sharp seed-isolation threshold: sharpening the $`o(r^2)`$ bound on external seeds and testing whether tuned data can suppress the second exchange without exact synchronization | `packet_370/OPEN.md` | OPEN |
| `OPEN-370.3` | 370 | Memory after the second return: fate of harmonic winding and exchange memory beyond $`7L/6`$, under longitudinal detuning, or without $`X`$-antisymmetry | `packet_370/OPEN.md` | OPEN |
| `OPEN-370.4` | 370 | Autonomous compact carrier at fixed amplitude: whether secondary-exchange winding persists on a bounded free-edge region at fixed $`\epsilon`$ | `packet_370/OPEN.md` | OPEN |
| `OPEN-371.1` | 371 | Post-flip evolution at fixed $`\epsilon`$: controlling longitude drift, gradient back-reaction, and hyperbolicity margin beyond the linked $`\epsilon \downarrow 0`$ window | `packet_371/OPEN.md` | OPEN |
| `OPEN-371.2` | 371 | Far-ray energy balance: establishing small-relative-error estimates near the interior-cone front and global spatial balance of positive and negative excess energy | `packet_371/OPEN.md` | OPEN |
| `OPEN-371.3` | 371 | Variable-asymptotic backgrounds: extending the background trichotomy to spatially varying exterior currents and positive-excess pairs over a homogeneous rotor | `packet_371/OPEN.md` | OPEN |
| `OPEN-371.4` | 371 | Late phase-boundary observability: distinguishing a uniform $`\pi`$-flipped interior without exterior reference and determining the fate of the phase wall at longer times | `packet_371/OPEN.md` | OPEN |
| `OPEN-372.1` | 372 | Fourth-order axial current on hidden pairs: computing whether the second-order invisible pair separates at $`O(\epsilon^4)`$ specifically in the axial current after single-launch subtraction | `packet_372/OPEN.md` | OPEN |
| `OPEN-372.2` | 372 | Near-cone compensation profile: resolving the fine structure of the expelled negative axial-charge layer in the joint limit $`1 - b \to 0, T \to \infty`$ | `packet_372/OPEN.md` | OPEN |
| `OPEN-372.3` | 372 | Fixed $`\epsilon`$ global asymptotics on null waves: global smoothness, absence of return, and far-field fate of total excess work at fixed nonzero $`\epsilon`$ | `packet_372/OPEN.md` | OPEN |
| `OPEN-372.4` | 372 | Robust inverse Radon recovery and ambiguity classification: reconstructing $`G^2`$ under finite noise/single-observer sampling and classifying non-nested invisible pairs | `packet_372/OPEN.md` | OPEN |
| `OPEN-372.5` | 372 | Variable null-wave profiles: extending second-order interior readout when the background null gradient varies or vanishes outside a finite strip | `packet_372/OPEN.md` | OPEN |
| `OPEN-373.1` | 373 | Fourth-order axial current vs. cubic latitude: explicitly evaluating the $`O(\epsilon^4)`$ axial-current channel (including cone deformation and front terms) for the same hidden nested pair | `packet_373/OPEN.md` | OPEN |
| `OPEN-373.2` | 373 | Non-nested hidden pairs at cubic order: determining whether every pair with $`G_1 G_2 \equiv 0`$ appears in cubic transverse latitude and characterizing any residual blind directions | `packet_373/OPEN.md` | OPEN |
| `OPEN-373.3` | 373 | Noisy finite-sample moment extraction: quantifying stability and the number of recoverable moments of $`F_2`$ from finite noisy measurements with unknown $`F_1`$ | `packet_373/OPEN.md` | OPEN |
| `OPEN-373.4` | 373 | Post-limit fate at fixed $`\epsilon`$: establishing global scattering vs. localized memory or autonomous sign retention at fixed nonzero $`\epsilon`$ beyond $`\epsilon^2 T^6 \to 0`$ | `packet_373/OPEN.md` | OPEN |

---
