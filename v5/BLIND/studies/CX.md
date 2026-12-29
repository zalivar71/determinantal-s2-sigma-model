# Study CX

Vladimir Zuikov · CC BY 4.0 · adapted mathematical extracts. Local notation, section and equation numbers belong to this study. Verify the action and the exterior in each argument. The common starting point is [A–C](../base/CORE.md). References to original tables and computations describe the source edition. A missing line is marked below.

## 1. Model Setup, Provenance, and Epistemological Framework

### 1.1 Unmodified Pure-Root Action and Exact Conserved Currents

We study smooth classical maps $`N : \mathcal{M} \to S^2 \subset \mathbb{R}^3`$ ($`\lvert N\rvert = 1`$) on flat Minkowski spacetime $`(\mathbb{R}^{1,3}, \eta)`$ — on helical open-plane columns in §2, exact equatorial planar domains over a uniformly rotating rotor $`N_{\mathrm{bg}}(t) = (\cos at, \sin at, 0)`$ ($`0 < a < 1, c = \sqrt{1 - a^2}`$) in §3, flat 2-tori $`T^2`$ in §4, axially periodic 3D columns in §§5 and 7, and compactly supported degree-one Hopf tubes and cores in open three-dimensional space in §§6, 7, 8, and 9 — using signature $`(-, +, +, +)`$ and the unmodified, potential-free determinantal root action at $`\alpha = 0`$:

```math
\mathcal{L}_0(N, \partial N) = 1 - \sqrt{D}, \qquad D = -\det(g_{\mu\nu}) > 0, \qquad g_{\mu\nu} = \eta_{\mu\nu} + \partial_\mu N \cdot \partial_\nu N.
```

Writing $`V = N_t`$, spatial gradient $`G = d_x N`$, $`M = I_2 + G G^\top`$, target matrix $`M_V = M - V V^\top > 0`$, $`d_0 = \sqrt{\det M_V} = \sqrt{D} > 0`$, canonical momentum $`\Pi = d_0 M_V^{-1} V`$, and $`Q = d_0 M_V^{-1}`$ ($`\det Q = 1`$), the Euler–Lagrange equation, Hamiltonian density, work density above quiet vacuum, momentum density, spatial stress, and oriented spherical area-form $`F_{\mu\nu}`$ obey

```math
g^{\mu\nu}\nabla_\mu \partial_\nu N = 0, \qquad h = 1 + e = \sqrt{\det M + \Pi^\top M \Pi}, \qquad V = \frac{M\Pi}{h}, \qquad D = \left(\frac{\det M}{h}\right)^2,
```

```math
p_i = -G_i^\top \Pi, \qquad \Sigma_{ij} = G_i^\top Q G_j + (1 - d_0)\delta_{ij}, \qquad \partial_t e + \partial_i p_i = 0, \qquad \partial_t p_j + \partial_i \Sigma_{ij} = 0,\qquad F_{\mu\nu}=N\cdot(\partial_\mu N\times\partial_\nu N),\qquad J=F_{xy}.
```

On the uniformly rotating equatorial background $`0 < a < 1`$ (§3), with $`q_0 = a/c`$, $`h_0 = 1/c`$, and $`c = \sqrt{1 - a^2}`$, the positive reduced free-energy density above the rotor is $`w = h - a q - c \ge 0`$ with total available work $`W = \int w\,dx = \Delta E - a\Delta Q`$.

**Normalization and symbol-disambiguation notice across §§2–9:** Because Packages `470–477` span helical columns (§2), exact planar rotor waves (§3), flat 2-tori (§4), axially periodic 3D columns (§§5, 7), curved closed tubes (§§6, 7), and cross-colour orbital cores (§§8–9), notation is local to each section. Symbols reused across sections ($`a, b, c, d, e, f, g, h, j, k, l, m, n, p, q, r, s, t, u, v, w, x, y, z, A, B, C, D, E, F, G, H, I, J, K, L, M, N, P, Q, R, S, T, U, V, W, X, Y, Z, \alpha, \beta, \gamma, \delta, \epsilon, \varepsilon, \eta, \theta, \kappa, \lambda, \mu, \nu, \rho, \sigma, \tau, \phi, \Phi, \chi, \psi, \omega, \Omega`$) follow each section's explicit local definitions.

### 1.2 Sealed Provenance, Curated Archive, and Two-Tier Verification Scope

Source citations refer to the full sealed packages. The curated ZIP omits the seven setup files whose headers carry an internal repository cross-link (`470/DATA.md`, `471/FREE.md`, `472/PRICE.md`, `473/BALANCE.md`, `474/BEND.md`, `476/PATH.md`, `477/SETUP.md`), auxiliary workflow/selection notes (`471/EXTRA.md`, `471/TASK.md`, `472/RESOLUTION.md`, `475/CHOICE.md`), workflow-linked plan/freeze/readme/repro/tables files, `INPUTS.sha256`, `source table`, and `33` `science/*` scripts. All hashes remain in the verbatim package `SHA256SUMS` seals and exact disjoint exclusion lists in `manifest.json`.

This monograph is the series' fourteenth **eight-package** consolidation, uniting eight consecutive sealed primary packages:

- **Package 470** (`packet_470/`, `original local review`, sealed commit `2e0ce74b6315e64858774dfd85d67ac0ee7d53b6`, preregistration `b11fbf29452b950d595d8fad3842df47e4b546fa`, stages `89292d7a8`, `20ffa5e33`, scientific parent `693aeb2f2665b35f5cb28af31abfe55990f39828`),
- **Package 471** (`packet_471/`, `CHECKED_WITH_REGISTRATION_GAP`, amended sealed commit `da50b446c68a8bfc394a6962cfe60783dd9c0130`, initial seal `fe6ad9aeef06f8007a3f88846c0c5654f0f6d003`, separate start registration omitted — actual independent stages `dbe52e19e`, `7996ca3bb`, `6ae4a0b74`, `20e404981`, scientific parent `2e0ce74b6315e64858774dfd85d67ac0ee7d53b6`),
- **Package 472** (`packet_472/`, `original local review`, sealed commit `d81db49166c670e36040f2e45d050451dde3c329`, preregistration `e1b24c2b149ac9b76a6ef2f918ccf61ba5e93cb7`, stages `001c3a10a`, `1daba8182`, scientific parent `da50b446c68a8bfc394a6962cfe60783dd9c0130`),
- **Package 473** (`packet_473/`, `original local review`, sealed commit `760e20381384c1859fb0748228652cad464325ec`, preregistration `bea14afaa38f15d1fa370b76fa2e62426787a27e`, stages `ddb680f88`, `e2d39bd2f`, scientific parent `d81db49166c670e36040f2e45d050451dde3c329`),
- **Package 474** (`packet_474/`, `original local review`, sealed commit `9d11e8083fba135d8b4cc8328cf6c8a010bba3fb`, preregistration `5041115e6c3fdeb635db126111e93eb30ca6ea6e`, stages `4269a5aeb`, `631f1a548`, scientific parent `760e20381384c1859fb0748228652cad464325ec`),
- **Package 475** (`packet_475/`, `original local review`, sealed commit `29b3d26a68b2eebb739c93c1dc07ed45c76e23f7`, preregistration `b5fc8d4d5d66ac1e275adfa0b3f10563f032a9dd`, stages `a50e473dd`, `d398e0ce6`, scientific parent `9d11e8083fba135d8b4cc8328cf6c8a010bba3fb`),
- **Package 476** (`packet_476/`, `original local review`, sealed commit `6cdfbbf62a8c691bf89b75724cf5f9a54cad4954`, preregistration `f23e5996aa498ca3253e8b50a24d39f6ecdd1fe2`, stages `e1a192521`, `e0f702ed8`, scientific parent `29b3d26a68b2eebb739c93c1dc07ed45c76e23f7`),
- **Package 477** (`packet_477/`, `original local review`, sealed commit `ebb75e0d56e7710a40d0cad863da051b8f5a6dc9`, preregistration `27df6d86ab0edb1175192282c4a40b88dd79ec5c`, stages `5d216f8b6`, `f2bffea7a`, scientific parent `6cdfbbf62a8c691bf89b75724cf5f9a54cad4954`).

The accompanying archive `PAPER_CX_PRIMARY_INPUTS.zip` is a deterministic **curated primary-evidence subset** bundling **57 of 156** source `SHA256SUMS` entries (`49` clean verbatim pure-PDE `.md` derivations, open ledgers, exclusion records, and test summaries — including all `8` `packet_470..477/OPEN.md`, `8` `packet_470..477/REJECTED.md`, and `8` `packet_470..477/TEST.md` files — plus all `8` clean verbatim primary numerical certificates `packet_470..477/raw/data.json`), together with all `8` clean verbatim package `SHA256SUMS` manifests and root `manifest.json` (`66` ZIP members total, fixed UTC timestamp `2026-12-19 00:00:00`, `extra_len=0`, zero macOS resource forks, zero staging placeholders). All `99` omitted entries are itemized by exact SHA-256 and concise neutral reason in `manifest.json`.

**Honest scope of independent recomputation vs. primary-archive audit (`verify_paper_cx.py`):**

- **Recomputed independently from scratch in pure Python stdlib:**
  - *Package 470:* **100%** of `base` (`24` rows) and **100%** of `match` (`8` rows) via pure-stdlib Gauss–Legendre quadrature (`m = 64, 128`) and bisection, plus `12` deterministic `jets` checks.
  - *Package 471:* **100%** of `trials` (`20` rows via composite Simpson `m = 512, 1024`) and **100%** of `contact` (`20` rows via 2D Gauss–Legendre `m = 48, 96`), plus `12` deterministic `jets` checks.
  - *Package 472:* `cells` at `(48, 2)` and `(96, 4)` (`8` rows via Weierstrass $`\wp`$ summation and phase-matching bisection), plus `16` deterministic `general` checks (both $`J`$-signs) and `14` deterministic `jets` checks (including $`v = 0`$, $`S = 0`$, and strip complex-step `1e-18` derivatives).
  - *Package 473:* **100%** of `jets` (`12` rows via 4th-order central finite differences), **100%** of `budgets` (`4` rows), **100%** of `paths` (`4` rows via pure-stdlib RK4 integration of $`p/e`$), `flux` (`256` phases), **100%** of `corr` (`7` rows via Gauss–Legendre `640` and `800`), plus `12` deterministic `general` checks.
  - *Package 474:* **100%** of `rest` (`3` rows), **100%** of `source` (`3` rows via complex-step `1e-18` + Richardson extrapolation), **100%** of exact rational `coeff` (`6` `Fraction` values), **100%** of `flux` (`4` rows), **100%** of `late` (`16` rows via Gauss–Legendre `96, 192`), plus `12` deterministic `bend` checks.
  - *Package 475:* `ref0` and `ref4` direct semi-infinite quadratures, **100%** of `oscillator` (`4` rows via factored 1D Gauss–Legendre `160`), `local` at `n = 128` (`5` rows via pure-stdlib symmetric tridiagonal eigensolver and Bessel $`J_0, J_1`$), plus spectral-sum consistency checks across `grids`, `controls`, `curves`, and `samples`.
  - *Package 476:* **100% of the entire package** — all `6` `triangle` rows, all `3` `geometry` rows, all `24` `tests` rows ($`m = 1024, \dots, 65536`$, `n = 2048, 4096`), and all `18` `kinetic` rows (`m = 1024, 16384`).
  - *Package 477:* **100%** of `coeff` (`12` rows at 70-digit `Decimal` precision), **100%** of `radial` (`7` rows), `zratio`, direct quadrature of `contacts` at `m = 24, 96` (`288` rows) and the `N = 1536, s = +1, phase = 0` slice (`36` rows), plus exact Simpson `forecast` audit across all `576` `contacts` rows.
- **Audited directly against archived `raw/data.json`:** PCG64 random-jet ensembles of Packages `470` (`64` rows), `471` (`64` rows), `472` (`general` `160` pairs and `14` `jets`), `473` (`general` `120` sets), and `474` (`12` `bend` rows); the finest `cells` rows of Package `472` (`(160, 32)` and `(320, 32)`); the larger tridiagonal grids of Package `475` (`local` `n = 256, 512` and `R = 32, 64, 80` discrete spectra); and the remaining `252` `m = 192` rows of Package `477` `contacts` (all `576` verified against exact Simpson forecasts).

> [Line omitted in this extract.]

---

<a id="p470"></a>
## 2. Package 470: Slow Helical Degree-One Columns, Tail Readout, Focus Alternative, and Matched-Budget Core Ambiguity

### 2.1 Tier I — Exact Continuum Theorems (Package 470 `DATA.md`, `LAW.md`, `CORE.md`, `PASS.md`, `REJECTED.md`)

On the open transverse plane $`\mathbb{R}^2`$ with quiet infinity ($`N = e_3, \Pi = 0`$ outside a transverse compact set, integrals per unit $`z`$-length), impose exact helical symmetry $`N(t,x,y,z) = R_3(kz)m(t,x,y)`$ (preserved by uniqueness of smooth evolution) with small twist $`\kappa = \lvert k\rvert \downarrow 0`$, $`\Lambda = \log(1/\kappa)`$, slow time $`\tau = \kappa t`$, $`K = e_3 \times m`$, $`n = m_3`$, $`L = n m - e_3`$, axial charge $`Q=\int K\cdot\Pi\,dx\,dy`$, and degree normalization $`B = \int J\,dx\,dy = 4\pi`$. Setting $`G = (m_x, m_y)`$, $`A = G G^\top + \kappa^2 K K^\top`$, $`M = I + A`$, $`H = \lvert G\rvert^2 - 2J \ge 0`$, $`C = \sum_i \lvert K \wedge G_i\rvert^2`$, $`p^2 = \Pi^\top A\Pi`$, $`d = h - 1 - J`$, and $`\epsilon = E - 4\pi = \int d`$, the exact pointwise and integral relations are

```math
2 h d = H + \kappa^2(\lvert K\rvert^2 + C) + \lvert\Pi\rvert^2 + p^2 + d^2, \qquad h - 1 \ge \lvert J\rvert + \sqrt{1 + \kappa^2\lvert K\rvert^2} - 1, \qquad E - 4\pi \ge \lvert k Q\rvert, \qquad P_z = -k Q.
```

Strict equality $`E - 4\pi = \lvert k Q\rvert`$ at $`k \neq 0`$ is **unattainable** with finite work for any degree-1 map asymptotic to $`e_3`$: equality forces positive conformality and $`V = \sigma\kappa K`$, hence a stereographic map $`w = A_0/(x + iy - z_0)`$ whose $`\int \lvert K\rvert^2`$ diverges logarithmically. Use $`w=(m_1+i m_2)/(1+n)`$. For the smoothly cut-off initial family with fixed $`A_0\ne0`$, fixed real $`\nu`$ and a smooth radial cutoff equal to one up to unit radius and zero from radius two $`w_0 = (A_0/(x+iy))\chi(r/R)`$ ($`R = C_0/\kappa`$, $`\Pi_0 = \kappa\nu K(m_0)`$, $`M_0 = 8\pi\lvert A_0\rvert^2`$), one has $`\int\lvert K_0\rvert^2 = M_0\Lambda + O(1)`$, $`Q = \kappa\nu(M_0\Lambda + O(1))`$, and $`\epsilon = \frac{1}{2}\kappa^2(1 + \nu^2)M_0\Lambda + O(\kappa^2)`$, approaching the bound as $`\lvert\nu\rvert = 1`$ without fixing any profile ansatz in time.

**Theorem 2.1 (Noether Cancellation, Slow Complex Coordinate Law, Uniform Core Recovery, and Focus Alternative; `LAW.md`, `CORE.md`).**
1. *Full-PDE slow coordinate law without an ansatz:* Let $`u(\tau) = \beta + i\gamma`$, $`U = \beta L + \gamma K`$, $`\xi = \Pi - \kappa U`$, $`\mathcal{R} = \epsilon - \kappa\int\Pi\cdot U - \frac{\kappa^2}{2}(1 - \lvert u\rvert^2)\int\lvert K\rvert^2`$, $`\mathcal{B} = \frac{1}{2}\int(H + \kappa^2 C + \lvert\xi\rvert^2 + p^2 + d^2)/h`$, $`X = \int(1 - n)^2`$, and $`\eta = \kappa^2(1 + \sqrt{\Lambda})`$. Primes act on slow-time coefficients only. For bounded $`u,u^\prime`$ on any smooth slow-time horizon $`[0, T]`$ with $`\epsilon = O(\kappa^2\Lambda)`$, the exact Hamiltonian variation generated by $`\int\Pi\cdot U`$ yields $`\lvert\mathcal{R} - \mathcal{B}\rvert \lesssim \eta`$ and
```math
\mathcal{R}' = -\kappa\int\xi\cdot\bigl[U' + 2\beta U + (1 - \lvert u\rvert^2)L\bigr] + O(\mathcal{B} + \kappa^2 X + \eta).
```
Cancelling the arbitrary linear velocity residual $`\xi`$ forces $`u' + u^2 + 1 = 0`$, i.e., $`a'' + a = 0`$ with $`a(\tau) = \cos\tau + i\nu\sin\tau`$ and $`u = a'/a`$ for $`u(0)=i\nu`$ on a fixed closed smooth slow interval starting at zero on which $`a`$ never vanishes. For the cutoff family above $`X(0)=O(1)`$ and $`\mathcal B(0)=O(\kappa^2)`$. These initial bounds are used in the next step. Gronwall's inequality closes $`\mathcal{B} + \kappa^2 X \lesssim_T \eta = o(\kappa^2\Lambda)`$ and $`\int\lvert m - m_*\rvert^2 \lesssim_T 1 + \sqrt{\Lambda} = o(\Lambda)`$ for the transported profile $`w_* = a(\tau)w_0`$.
2. *Uniform core reconstruction under preserved axial equivariance:* Assuming the additional preserved symmetry $`m_\varphi = -K`$ (so spatial axial angular momentum equals $`Q`$), fix $`0 < \alpha_1 < \alpha_2 < 1`$. The logarithmic annular readout
```math
\mathcal{A}_\kappa(\tau) = \frac{1}{2(\alpha_2 - \alpha_1)\Lambda}\int_{\kappa^{-\alpha_1}}^{\kappa^{-\alpha_2}} r e^{i\varphi}(m_1 + i m_2)\,\frac{dr}{r} = A_0 a(\tau) + o(1)
```
propagates inward to every fixed $`r_* > 0`$: $`\sup_{r_* \le r \le \kappa^{-\alpha_2}}\lvert r e^{i\varphi} w - A_0 a(\tau)\rvert \to 0`$ uniformly on the intervals of part 1, with no passage through the first focus and no uniformity as $`\nu\to0`$ across it. Consequently, the half-work radius obeys $`R_{1/2}(\tau) = \lvert A_0\rvert\sqrt{\cos^2\tau + \nu^2\sin^2\tau} + o(1)`$ (and every $`q`$-work radius $`0 < q < 1`$ scales as $`\sqrt{q/(1-q)}\,R_{1/2} + o(1)`$, with slow radius period $`\pi`$ and complex pattern period $`2\pi`$ in the limit, without claiming exact periodicity). The leading work excess and (for $`\nu \neq 0`$) moment lie across the logarithmic annulus (fraction $`\alpha_2 - \alpha_1`$ in $`[\kappa^{-\alpha_1}, \kappa^{-\alpha_2}]`$), whereas the main $`4\pi + o(1)`$ work resides at the core scale.
3. *Focus alternative at $`\nu = 0`$:* At $`\nu = 0`$, either smoothness fails strictly before $`\tau = \pi/2`$, or along any smooth sequence reaching $`\tau_\kappa \to \pi/2`$ one has $`Y(\tau_\kappa) = \int\lvert m - e_3\rvert^2 = o(\Lambda)`$ (without requiring axial equivariance); under the preserved axial equivariance $`m_\varphi = -K`$ of part 2 on the slow-column initial family, this forces $`R_q \to 0`$ for every fixed $`0 < q < 1`$ and $`\sup\lvert G\rvert \to \infty`$ (neither finite-$`\kappa`$ singularity nor post-focus rebound is proved).

**Theorem 2.2 (Realizable Finite-Work Horizon at $`\lvert\nu\rvert = 1`$ and Matched-Budget Two-Core Counterexample; `PASS.md`, `REJECTED.md`).**
1. *Causal gluing at $`\lvert\nu\rvert = 1`$:* For every preselected $`T > 0`$, taking $`C_0 > 4T + 4`$ and $`\nu = \sigma = \pm 1`$ yields an exact smooth finite-work solution on $`0 \le t \le T/\kappa`$ for all sufficiently small $`\kappa`$. Inside $`r < R - t`$, the exact null wave $`w = (A_0/(x+iy))\exp[i(kz + \sigma\kappa t)]`$ solves the full PDE with $`\Pi = V`$; for the exterior solution, smoothly extend the initial data towards the north pole inside $`R/2`$. Outside $`r > R/2 + t`$, rescaling to $`(\tau, \kappa x, \kappa y, \kappa z)`$ with period $`2\pi`$ in the last coordinate gives $`O_T(\kappa)`$ Cauchy data in $`H^{s+1}\times H^s`$ ($`s = 5`$) whose local quasilinear hyperbolic solution exists through $`T`$ and agrees identically on the non-empty overlap $`R/2 + t < r < R - t`$ (note that $`C_0`$ depends on $`T`$, not a single eternal fixed-cutoff preparation).
2. *Identical global budgets with distinct core sizes:* Adding two distant zero-degree northern rings at scale $`S = \Lambda/\kappa`$ ($`1 < r/S < 2`$ and $`3 < r/S < 4`$) with $`\Pi = \pm\kappa K`$ and weights $`L_\pm=\int_{\mathrm{ring}}\lvert K\rvert^2=O(\Lambda)`$ contributes $`\pm\kappa L_\pm`$ exactly to $`Q`$ and $`\kappa^2 L_\pm + O(\kappa^2/\Lambda)`$ to $`E`$, preserving $`O(\kappa\sqrt{\Lambda})`$ smallness in rescaled Sobolev norms and hence smooth existence through $`T`$. For any two distinct core sizes $`\lvert A_1\rvert \neq \lvert A_2\rvert`$, choosing $`L_\pm`$ by continuity matches $`E, Q, P_z`$, spatial axial angular momentum, and degree `+1` **exactly** — even while $`\lvert k Q\rvert/(E - 4\pi) \to 1`$ at common $`\sigma = +1`$, or with opposite $`\sigma_i`$ at larger excess — while keeping distinct limiting half-work radii $`\lvert A_1\rvert`$ and $`\lvert A_2\rvert`$ on the entire horizon. Separately, relaxing helical symmetry to a travelling modulation $`A(kz + \sigma\kappa t)`$ carries a smooth periodic nonzero section size on the uncut column past fixed $`z`$ via prepared longitudinal transport rather than the self-driven mechanism of Theorem 2.1.

### 2.2 Tier II — Verified Numerical Certificates (Tables 1–3)

*Preserved scope record (`packet_470/TEST.md`):* All `15` error groups passed without adjusting target budgets; quadrature doubling (`m = 64 -> 128`) changes normalized matched-budget observables by at most $`1.161 \times 10^{-9}`$. Finite-$`\kappa`$ slice integrals verify the exact algebraic and asymptotic formulas without numerically estimating the existence threshold or running a 3D time-evolution grid.

**Table 1 (Package 470 — Pointwise Residual, Dual Floor, Noether Variation, and Linear-Cancellation Summary Across `64` PCG64 Jets (`jets`)).**
*Grouped across $`\nu \in \{0, 0.5, 1, 1.5\}`$ (`16` jets each; $`d \ge 0`$, `gap >= 0` everywhere). Audit maxima (`packet_470/raw/data.json`): `err` $`\le 5.685 \times 10^{-14}`$, `dual` $`\le 1.777 \times 10^{-15}`$, `angular` $`\le 2.221 \times 10^{-16}`$, `osc` $`\le 8.882 \times 10^{-16}`$, `lin` $`\le 7.325 \times 10^{-10}`$, `noether` $`\le 8.203 \times 10^{-10}`$.*

| Regime | Count | Min $`d`$ | Min `gap` | Max $`\lvert\mathrm{err}\rvert`$ | Max $`\lvert\mathrm{dual}\rvert`$ | Max $`\lvert\mathrm{angular}\rvert`$ | Max $`\lvert\mathrm{osc}\rvert`$ | Max $`\lvert\mathrm{lin}\rvert`$ | Max Rel. `noether` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $`\nu = 0`$ | `16` | `0.4356477902` | `0.3785275998` | `5.684341886e-14` | `1.776356839e-15` | `0` | `1.110223025e-16` | `7.324049256e-10` | `8.202582112e-10` |
| $`\nu = 0.5`$ | `16` | `1.070619856` | `0.9521351337` | `1.243449788e-14` | `1.33226763e-15` | `5.551115123e-17` | `2.220446049e-16` | `2.658676055e-10` | `1.342365068e-10` |
| $`\nu = 1`$ | `16` | `0.687766763` | `0.5057843945` | `1.421085472e-14` | `8.881784197e-16` | `2.220446049e-16` | `4.440892099e-16` | `5.597790839e-12` | `1.776355109e-10` |
| $`\nu = 1.5`$ | `16` | `0.5630940365` | `0.2912056129` | `2.842170943e-14` | `1.776356839e-15` | `2.220446049e-16` | `8.881784197e-16` | `1.887943567e-10` | `7.838213433e-11` |
| All jets | `64` | `0.4356477902` | `0.2912056129` | `5.684341886e-14` | `1.776356839e-15` | `2.220446049e-16` | `8.881784197e-16` | `7.324049256e-10` | `8.202582112e-10` |

**Table 2 (Package 470 — Helical Release Budgets, Null-Bound Excess, and Inner Annular Readout Across $`\Lambda \in \{4, 8, 16\}`$, $`\nu \in \{0, 0.5, 1, 1.5\}`$, and $`m \in \{64, 128\}`$ (`base`)).**
*For $`\nu = 1`$ at $`m = 128`$, normalized $`q = Q/(\kappa M_0\Lambda)`$ approaches `1` slowly (`1.580231336`, `1.2901155`, `1.14505775`), excess $`(E - 4\pi - \kappa\lvert Q\rvert)/\kappa^2`$ stays $`O(1)`$ (`0.09613463621` to `0.09613471689`), and exact-inner readout error at $`\tau = 1`$ drops from `0.03111308148` to `2.096289595e-05` (`radius` and `err` are uncomputed `—` for $`\nu \neq 1`$, stored as `0` placeholders in JSON). Audit maxima (`packet_470/raw/data.json`): `degree` $`\le 1.777 \times 10^{-15}`$, `identity` $`\le 7.106 \times 10^{-14}`$, `zero` `0` (exact), `refine base` $`\le 5.685 \times 10^{-14}`$.*

| $`m`$ | $`\Lambda`$ | $`\nu`$ | $`J`$ | Norm. `q` | Norm. `E` | Excess | Half-Work `radius` | Amp. `err` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `64` | `4` | `0` | `12.56637061` | `0` | `1.582132854` | `79.52667121` | — | — |
| `64` | `8` | `0` | `12.56637061` | `0` | `1.291071768` | `129.7926906` | — | — |
| `64` | `16` | `0` | `12.56637061` | `0` | `1.145535885` | `230.3236557` | — | — |
| `64` | `4` | `0.5` | `12.56637061` | `0.790115668` | `1.977195509` | `19.95359568` | — | — |
| `64` | `8` | `0.5` | `12.56637061` | `0.6450577502` | `1.613600644` | `32.52027364` | — | — |
| `64` | `16` | `0.5` | `12.56637061` | `0.5725288751` | `1.431800323` | `57.65301497` | — | — |
| `64` | `4` | `1` | `12.56637061` | `1.580231336` | `3.16237521` | `0.09613463621` | `1.004120953` | `0.03111308148` |
| `64` | `8` | `1` | `12.56637061` | `1.2901155` | `2.581187271` | `0.09613471686` | `1.00000228` | `0.002267972966` |
| `64` | `16` | `1` | `12.56637061` | `1.14505775` | `2.290593635` | `0.09613471689` | `1` | `2.096289595e-05` |
| `64` | `4` | `1.5` | `12.56637061` | `2.370347004` | `5.137647164` | `19.95304188` | — | — |
| `64` | `8` | `1.5` | `12.56637061` | `1.935173251` | `4.193831643` | `32.52027345` | — | — |
| `64` | `16` | `1.5` | `12.56637061` | `1.717586625` | `3.721915823` | `57.65301497` | — | — |
| `128` | `4` | `0` | `12.56637061` | `0` | `1.582132854` | `79.52667121` | — | — |
| `128` | `8` | `0` | `12.56637061` | `0` | `1.291071768` | `129.7926906` | — | — |
| `128` | `16` | `0` | `12.56637061` | `0` | `1.145535885` | `230.3236557` | — | — |
| `128` | `4` | `0.5` | `12.56637061` | `0.790115668` | `1.977195509` | `19.95359568` | — | — |
| `128` | `8` | `0.5` | `12.56637061` | `0.6450577502` | `1.613600644` | `32.52027364` | — | — |
| `128` | `16` | `0.5` | `12.56637061` | `0.5725288751` | `1.431800323` | `57.65301497` | — | — |
| `128` | `4` | `1` | `12.56637061` | `1.580231336` | `3.16237521` | `0.09613463621` | `1.004120953` | `0.03111308148` |
| `128` | `8` | `1` | `12.56637061` | `1.2901155` | `2.581187271` | `0.09613471686` | `1.00000228` | `0.002267972966` |
| `128` | `16` | `1` | `12.56637061` | `1.14505775` | `2.290593635` | `0.09613471689` | `1` | `2.096289595e-05` |
| `128` | `4` | `1.5` | `12.56637061` | `2.370347004` | `5.137647164` | `19.95304188` | — | — |
| `128` | `8` | `1.5` | `12.56637061` | `1.935173251` | `4.193831643` | `32.52027345` | — | — |
| `128` | `16` | `1.5` | `12.56637061` | `1.717586625` | `3.721915823` | `57.65301497` | — | — |

**Table 3 (Package 470 — Matched-Budget Two-Core Counterexample at $`\lvert A_0\rvert = 1, 2`$ and $`\Lambda = 8, 16`$ (`match`)).**
*At $`\Lambda = 16, m = 128`$, both smooth releases hit identical $`Q/\kappa = 2560`$ and $`(E - 4\pi)/\kappa^2 = 2660`$ while holding distinct half-work radii `1` and `2` (distant rings at $`S = 16\Lambda/\kappa`$ carry `0.8201347492` vs. `0.3077588229` of total $`Q`$, with inner $`Q/\kappa`$ `460.455042` vs. `1772.137413`). Audit maxima (`packet_470/raw/data.json`): `moment` $`\le 9.095 \times 10^{-13}`$, `price` $`\le 1.365 \times 10^{-12}`$, `partition` $`\le 8.882 \times 10^{-13}`$, `outer` $`\le 2.776 \times 10^{-17}`$, `refine match` $`\le 1.161 \times 10^{-9}`$.*

| $`m`$ | $`\Lambda`$ | $`\lvert A_0\rvert`$ | $`L_+`$ | $`L_-`$ | $`J`$ | $`Q/\kappa`$ | $`(E-4\pi)/\kappa^2`$ | Inner `q` | Outer `fraction` | Half-Work `radius` | Amp. `err` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `64` | `8` | `1` | `1070.275413` | `49.66852503` | `12.56637061` | `1280` | `1380` | `259.3931122` | `0.7973491311` | `1.000012315` | `0.002267972966` |
| `64` | `8` | `2` | `361.8140756` | `49.70376969` | `12.56637061` | `1280` | `1380` | `967.8896941` | `0.2438361765` | `2.000024369` | `0.01766963753` |
| `64` | `16` | `1` | `2149.357696` | `49.81273808` | `12.56637061` | `2560` | `2660` | `460.455042` | `0.8201347492` | `1.000000000003` | `2.096289595e-05` |
| `64` | `16` | `2` | `837.6141937` | `49.75160697` | `12.56637061` | `2560` | `2660` | `1772.137413` | `0.3077588229` | `2.000000000005` | `0.0001676188605` |
| `128` | `8` | `1` | `1070.275413` | `49.66852509` | `12.56637061` | `1280` | `1380` | `259.3931122` | `0.7973491311` | `1.000012315` | `0.002267972966` |
| `128` | `8` | `2` | `361.8140756` | `49.70376971` | `12.56637061` | `1280` | `1380` | `967.8896941` | `0.2438361765` | `2.000024369` | `0.01766963753` |
| `128` | `16` | `1` | `2149.357696` | `49.81273811` | `12.56637061` | `2560` | `2660` | `460.455042` | `0.8201347492` | `1.000000000003` | `2.096289595e-05` |
| `128` | `16` | `2` | `837.6141937` | `49.75160698` | `12.56637061` | `2560` | `2660` | `1772.137413` | `0.3077588229` | `2.000000000005` | `0.0001676188605` |

---

<a id="p471"></a>
## 3. Package 471: Exact Planar Phase Memory, Transit-Clock Ambiguity, and Side-Independent Work Moment

### 3.1 Tier I — Exact Continuum Theorems (Package 471 `FREE.md`, `SLOW.md`, `PROBE.md`, `MOMENT.md`, `LIMIT.md`, `REJECTED.md`)

On one open spatial coordinate $`x`$ (integrals per unit transverse area) asymptotic to the uniformly rotating equatorial rotor $`N_{\mathrm{bg}}(t) = (\cos at, \sin at, 0)`$ ($`0 < a < 1, c = \sqrt{1 - a^2}`$, $`\sin A = a, \cos A = c`$), restrict to the exact reflection-invariant equatorial subspace $`N = (\cos\phi, \sin\phi, 0)`$, where $`g = \phi_x`$, $`D = 1 + g^2 - \phi_t^2 > 0`$, $`q = \phi_t/\sqrt{D}`$, $`h = \sqrt{(1+g^2)(1+q^2)}`$, $`p = -qg`$, $`j_q = -g/\sqrt{D}`$, and $`j_w = p - a j_q`$. Introducing the canonical wave coordinate $`s`$ ($`s_x = h, s_t = -p`$) linearizes the full quasilinear system identically to $`x_{tt} = x_{ss}`$, $`\Phi_{tt} = \Phi_{ss}`$ with the following exact family for smooth compactly supported angle profiles with primitives normalized at minus infinity ($`u = s + t, v = s - t`$, $`\lvert\theta_L\rvert, \lvert\theta_R\rvert \le b < \pi/2 - A \implies x_s \ge \cos(A+b) > 0, D > 0`$):

```math
x = c s + F_L(u) + F_R(v), \qquad \Phi = a t + B_L(u) + B_R(v), \qquad 2(F'_L, B'_L) = (\cos(A + \theta_L) - c, \sin(A + \theta_L) - a), \qquad 2(F'_R, B'_R) = (\cos(A - \theta_R) - c, a - \sin(A - \theta_R)).
```

Setting $`C_i = \frac{1}{2}\int(1 - \cos\theta_i)\,ds \ge 0`$ (strictly positive for nonzero profiles) and $`S_i = \frac{1}{2}\int\sin\theta_i\,ds`$ ($`i \in \{L, R\}`$), the total conserved budgets decompose additively across the two outgoing fronts: $`W = C_L + C_R`$, $`P = -c(C_L - C_R) - a(S_L + S_R)`$, $`D_\phi = 2\pi m_w = c(S_L + S_R) - a(C_L - C_R)`$, with left/right outgoing charges $`\Delta Q_L = S_L/c`$ and $`\Delta Q_R = -S_R/c`$.

**Theorem 3.1 (Exact Neutral Separation, Permanent Rotor Phase Memory, Work Transit Clocks, and Clock Ambiguity; `FREE.md`, `SLOW.md`, `PROBE.md`).**
1. *Permanent phase record vs. fleeing charge:* For charge-neutral data in this class with equal limiting phases modulo a full turn ($`\Delta Q = 0`$), the outgoing left and right fronts carry opposite charges $`+Q_*`$ and $`-Q_*`$ at exact speeds $`\mp c`$, where $`Q_* = S_L/c = S_R/c = \pi m_w - a P/(2c)`$. After separation, on every fixed spatial interval inside the middle region (expanding at rate $`2c`$), $`q = q_0`$ and $`p = w = j_w = 0`$ identically, while the rotor phase remains permanently shifted by $`\mu = B_L^\infty = \pi m_w - a W/2 \pmod{2\pi}`$ (detectable only against a reference history in fixed axes; more generally $`2\mu = D_\phi - a W + c^2\Delta Q`$).
2. *Pointwise vs. total neutrality and slow limits:* Pointwise initial neutrality ($`q \equiv q_0`$, i.e. $`\theta_L = \theta_R`$) forces $`Q_* = \pi m_w/c^2`$, $`P = -2\pi m_w a/c`$, and, for positive work, initial support length $`L \ge [(2\pi m_w)^2 - (cW)^2]/(2cW)`$ (ruling out nonzero $`Q_*`$ at $`P = 0`$). Relaxing to total-only neutrality ($`\Delta Q = 0`$) admits every triple $`(W, Q_*, m_w)`$ with $`Q_* \neq 0`$ and $`W > 2\lvert c^2 Q_* - \pi m_w\rvert/a`$, including (i) $`P = 0, m_w = \pm 1, W > 2\pi a`$ with identical residual phase $`\mu \pmod{2\pi}`$ and opposite charges $`Q_* = \pm\pi`$, and (ii) finite $`Q_* \neq 0`$ at $`m_w = 0`$ as $`c \downarrow 0`$ taken **after** full separation at each $`c > 0`$ ($`D = 0`$ excluded).
3. *Work transit clocks and exact ambiguity:* Launching a pointwise-neutral, zero-winding probe ($`\theta_L = \theta_R = \eta`$, $`\int\sin\eta\,ds = 0`$, half-work $`C_{\mathrm{p}} > 0`$) from far right or far left at matched laboratory position yields exact half-work arrival delays relative to an isolated control,
```math
T_{\leftarrow} = -\frac{F_R^\infty}{c} = C_R - a Q_*, \qquad T_{\rightarrow} = -\frac{F_L^\infty}{c} = C_L + a Q_*, \qquad T_{\rightarrow} + T_{\leftarrow} = W, \qquad c(T_{\rightarrow} - T_{\leftarrow}) = -P,
```
with zero net integral work transfer between fronts (and negative $`T_{\leftarrow}`$ allowed on slow backgrounds without superluminal signalling, since all laboratory characteristic speeds satisfy $`\lvert\mathrm{speed}\rvert \le 1`$). At $`P = 0, m_w = \pm 1, W > 2\pi a`$, both transit clocks equal $`W/2`$ identically and the residual rotor phase matches mod $`2\pi`$, so neither transit clocks nor residual phase distinguish $`Q_* = +\pi`$ from $`Q_* = -\pi`$.

**Theorem 3.2 (Side-Independent First Work Moment, Linear Out-of-Plane Klein–Gordon Decay, and 3D Winding Obstruction; `MOMENT.md`, `LIMIT.md`, `REJECTED.md`).**
1. *Side-independent interaction work moment:* Denoting by $`[f]`$ the joint launch minus the two isolated launches (after background subtraction), the post-contact first spatial moments of available work and axial charge satisfy, **identically for right-launched and left-launched probes on a fixed oriented $`x`$-axis**,
```math
\mathcal{M} = \int x[w]\,dx = -a c Q_* C_{\mathrm{p}}, \qquad \mathcal{C} = \int x[q - q_0]\,dx = \iint [j_q]\,dx\,dt = +c Q_* C_{\mathrm{p}}, \qquad \frac{d}{dt}(\mathcal{M} + a\mathcal{C}) = \int [p]\,dx = 0.
```
Thus the first moment of **total energy** ($`\mathcal{M} + a\mathcal{C}`$) vanishes identically even during contact, whereas the normalized available-work moment $`\mathcal{M}/C_{\mathrm{p}} = -a c Q_*`$ resolves the opposite outgoing charges at $`P = 0, m_w = \pm 1`$ unambiguously (requiring zero charge on each outgoing probe half; reversing the $`x`$-axis flips both $`\mathcal{M}`$ and $`Q_*`$, whereas switching launch side on fixed $`x`$ preserves the sign).
2. *Linear out-of-plane channel and 3D topological barrier:* Under the strengthened angle band $`b < \min(A, \pi/2 - A)`$, the global increasing reparametrization $`\tilde u = u + 2B_L(u)/a`$, $`\tilde v = v - 2B_R(v)/a`$ maps the linearized third-component perturbation $`y`$ exactly to $`y_{\tilde t\tilde t} - y_{\tilde s\tilde s} + a^2 y = 0`$. For smooth compactly supported Cauchy data the solution decays as $`O(t^{-1/2})`$ on fixed spatial intervals (no additional static linear out-of-plane memory, though for neutral data late history coordinates shift by $`\tilde t = t + \mu/a`$, $`c\tilde s = x + c Q_*/a`$). In open $`\mathbb{R}^3`$ with compact deviation from the uniform rotor and pointwise $`q = a/c`$, finite $`\Pi`$ excludes both poles, forcing global continuous longitude lifting and zero winding $`m_w = 0`$ on every full line (forbidding global 3D lifting of the pointwise-neutral $`m_w \neq 0`$ mechanism; finite-horizon imitation requires a distant opposite turn).

### 3.2 Tier II — Verified Numerical Certificates (Tables 4–7)

*Preserved registration-gap and sign-fix record (`packet_471/TASK.md`, `packet_471/TEST.md`):*
1. *Provenance (`CHECKED_WITH_REGISTRATION_GAP`):* A separate start-registration commit before the initial derivation (`dbe52e19e`) was omitted. The initial seal `fe6ad9aeef06f8007a3f88846c0c5654f0f6d003` erroneously cited `4815946a7` from Package `468` in place of a start registration; the amended seal `da50b446c68a8bfc394a6962cfe60783dd9c0130` removed that hash and recorded all four actual pre-computation stages (`dbe52e19e`, `7996ca3bb`, `6ae4a0b74`, `20e404981`) without altering any derivation, prediction, or raw number.
2. *Sign-fix diagnostic (`TEST.md`):* During the first computation of `M1, M2` from arrival delays, the implementation produced the opposite sign (`+0.00591624` at $`c = 0.5, m_w = 1`$), whereas the direct spacetime current integral confirmed the preregistered prediction `-0.005916237062`. Correcting the fixed-time spatial shift relation to $`\Delta x = -v\,\Delta t`$ (a positive delay shifts a left-moving profile rightward) brought shift-based and direct-integral moments into agreement within $`6.476 \times 10^{-12}`$ (`energy moment` $`\le 3.919 \times 10^{-12}`$).

**Table 4 (Package 471 — Pointwise Wave-Coordinate and Linear Klein–Gordon Identity Summary Across `64` PCG64 Jets (`jets`)).**
*All `64` jets satisfy $`D > 0, x_s > 0`$, and positive Klein–Gordon mass factor `mass > 0`. Audit maxima (`packet_471/raw/data.json`): `energy` $`\le 1.055 \times 10^{-14}`$, `Q` $`\le 1.066 \times 10^{-14}`$, `P` $`\le 2.221 \times 10^{-16}`$, `Jq` $`\le 8.938 \times 10^{-15}`$, `work` $`\le 3.054 \times 10^{-16}`$, `kg` $`\le 8.882 \times 10^{-16}`$.*

| Regime | Count | Min $`D`$ | Min $`x_s`$ | Min `mass` | Max $`\lvert\mathrm{energy}\rvert`$ | Max $`\lvert Q\rvert`$ | Max $`\lvert P\rvert`$ | Max $`\lvert J_q\rvert`$ | Max $`\lvert\mathrm{work}\rvert`$ | Max $`\lvert\mathrm{kg}\rvert`$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $`c < 0.5`$ | `16` | `0.0034487419` | `0.05865555343` | `0.6221748471` | `1.054711873e-14` | `1.065814104e-14` | `2.220446049e-16` | `8.937295348e-15` | `2.983724379e-16` | `4.440892099e-16` |
| $`c \ge 0.5`$ | `48` | `0.07194858299` | `0.2654977589` | `0.005993677082` | `9.992007222e-16` | `1.110223025e-15` | `1.387778781e-16` | `2.220446049e-16` | `3.053113318e-16` | `8.881784197e-16` |
| All jets | `64` | `0.0034487419` | `0.05865555343` | `0.005993677082` | `1.054711873e-14` | `1.065814104e-14` | `2.220446049e-16` | `8.937295348e-15` | `3.053113318e-16` | `8.881784197e-16` |

**Table 5 (Package 471 — Neutral-Start Preparations, Separated Outgoing Charges, and Permanent Phase Memory (`trials`, part 1)).**
*Kind `0`: pointwise-neutral ($`c = 0.8, 0.3, 0.08`$, $`m_w = \pm 1`$; at $`c = 0.08, m_w = 1`$: $`W = 1.486422256`$, $`Q_L = 490.8738521`$). Kind `1`: total-only neutral ambiguity pair ($`c = 0.5, m_w = \pm 1, W = 16, P = 0`$, $`Q_L = +3.141592654`$ vs. `-3.141592654`, identical $`\mu \pmod{2\pi}`$). Kind `2`: zero-winding finite-charge limit ($`m_w = 0, W = 4, Q_L = 1`$). Audit maxima (`packet_471/raw/data.json`): `neutral` $`\le 2.013 \times 10^{-11}`$, `turn` $`\le 1.333 \times 10^{-15}`$, `phase` $`\le 4.392 \times 10^{-14}`$, `q left` $`\le 1.012 \times 10^{-11}`$, `W` $`\le 4.586 \times 10^{-14}`$, `p total` $`\le 1.422 \times 10^{-14}`$, `local` $`\le 4.566 \times 10^{-13}`$, `integer` $`\le 3.908 \times 10^{-14}`$, `opposite` $`\le 1.315 \times 10^{-13}`$, `finite` $`\le 1.012 \times 10^{-11}`$, `same memory` $`\le 6.107 \times 10^{-15}`$, `switch` $`\le 6.333 \times 10^{-14}`$, `refine` $`\le 5.116 \times 10^{-12}`$.*

| $`m`$ | Kind | $`c`$ | Turn $`m_w`$ | Neutrality | $`W`$ | $`P`$ | $`Q_L`$ | $`Q_R`$ | $`\mu`$ | Rec. `turn2` | Left `share` | $`W_{\mathrm{out}}`$ | $`P_{\mathrm{out}}`$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `512` | `0` | `0.8` | `1` | `4.440892099e-16` | `1.747762185` | `-4.71238898` | `4.908738521` | `-4.908738521` | `2.617263998` | `1` | `0.8738810927` | `1.747762185` | `-4.71238898` |
| `512` | `0` | `0.8` | `-1` | `4.440892099e-16` | `1.747762185` | `4.71238898` | `-4.908738521` | `4.908738521` | `-3.665921309` | `-1` | `0.8738810927` | `1.747762185` | `4.71238898` |
| `512` | `0` | `0.3` | `1` | `1.021405183e-14` | `1.510388204` | `-19.97925591` | `34.90658504` | `-34.90658504` | `2.421183395` | `1` | `0.7551941021` | `1.510388204` | `-19.97925591` |
| `512` | `0` | `0.3` | `-1` | `1.021405183e-14` | `1.510388204` | `19.97925591` | `-34.90658504` | `34.90658504` | `-3.862001912` | `-1` | `0.7551941021` | `1.510388204` | `19.97925591` |
| `512` | `0` | `0.08` | `1` | `3.996802889e-13` | `1.486422256` | `-78.28808551` | `490.8738521` | `-490.8738521` | `2.400763618` | `1` | `0.7432111282` | `1.486422256` | `-78.28808551` |
| `512` | `0` | `0.08` | `-1` | `3.961275752e-13` | `1.486422256` | `78.28808551` | `-490.8738521` | `490.8738521` | `-3.882421689` | `-1` | `0.7432111282` | `1.486422256` | `78.28808551` |
| `512` | `1` | `0.5` | `1` | `0.3015031698` | `16` | `0` | `3.141592654` | `-3.141592654` | `-3.786610577` | `1` | `5.279300954` | `16` | `0` |
| `512` | `1` | `0.5` | `-1` | `0.2488677071` | `16` | `0` | `-3.141592654` | `3.141592654` | `-10.06979588` | `-1` | `10.72069905` | `16` | `0` |
| `512` | `2` | `0.3` | `0` | `0.0584490553` | `4` | `-0.628970902` | `1` | `-1` | `-1.907878403` | `-2.827159717e-16` | `2.094345635` | `4` | `-0.628970902` |
| `512` | `2` | `0.08` | `0` | `0.01483202867` | `4` | `-0.1605144708` | `1.000000000005` | `-0.999999999995` | `-1.993589727` | `0` | `2.006420579` | `4` | `-0.1605144708` |
| `1024` | `0` | `0.8` | `1` | `4.440892099e-16` | `1.747762185` | `-4.71238898` | `4.908738521` | `-4.908738521` | `2.617263998` | `1` | `0.8738810927` | `1.747762185` | `-4.71238898` |
| `1024` | `0` | `0.8` | `-1` | `4.440892099e-16` | `1.747762185` | `4.71238898` | `-4.908738521` | `4.908738521` | `-3.665921309` | `-1` | `0.8738810927` | `1.747762185` | `4.71238898` |
| `1024` | `0` | `0.3` | `1` | `1.021405183e-14` | `1.510388204` | `-19.97925591` | `34.90658504` | `-34.90658504` | `2.421183395` | `1` | `0.7551941021` | `1.510388204` | `-19.97925591` |
| `1024` | `0` | `0.3` | `-1` | `1.021405183e-14` | `1.510388204` | `19.97925591` | `-34.90658504` | `34.90658504` | `-3.862001912` | `-1` | `0.7551941021` | `1.510388204` | `19.97925591` |
| `1024` | `0` | `0.08` | `1` | `4.565237077e-13` | `1.486422256` | `-78.28808551` | `490.8738521` | `-490.8738521` | `2.400763618` | `1` | `0.7432111282` | `1.486422256` | `-78.28808551` |
| `1024` | `0` | `0.08` | `-1` | `4.121147867e-13` | `1.486422256` | `78.28808551` | `-490.8738521` | `490.8738521` | `-3.882421689` | `-1` | `0.7432111282` | `1.486422256` | `78.28808551` |
| `1024` | `1` | `0.5` | `1` | `0.3015031698` | `16` | `0` | `3.141592654` | `-3.141592654` | `-3.786610577` | `1` | `5.279300954` | `16` | `7.105427358e-15` |
| `1024` | `1` | `0.5` | `-1` | `0.2488677071` | `16` | `0` | `-3.141592654` | `3.141592654` | `-10.06979588` | `-1` | `10.72069905` | `16` | `1.421085472e-14` |
| `1024` | `2` | `0.3` | `0` | `0.0584490553` | `4` | `-0.628970902` | `1` | `-1` | `-1.907878403` | `-3.533949646e-16` | `2.094345635` | `4` | `-0.628970902` |
| `1024` | `2` | `0.08` | `0` | `0.01483202867` | `4` | `-0.1605144708` | `1.00000000001` | `-0.99999999999` | `-1.993589727` | `-1.413579858e-16` | `2.006420579` | `4` | `-0.1605144708` |

**Table 6 (Package 471 — Oriented Laboratory Fluxes and Pointwise-Neutral Work Transit Clocks (`trials`, part 2)).**
*Opposing large delays with small sum appear at $`c = 0.08, m_w = 1`$ ($`T_{\leftarrow} = -488.5573233`$, $`T_{\rightarrow} = 490.0437456`$), while kind `1` ($`c = 0.5, m_w = \pm 1`$) yields identical clocks `8` and `8` (`probe` $`C_{\mathrm{p}} = 0.004349056593`$). Audit maxima (`packet_471/raw/data.json`): `flux L` $`\le 2.251 \times 10^{-11}`$, `flux R` $`\le 2.240 \times 10^{-11}`$, `work L` $`\le 2.913 \times 10^{-14}`$, `work R` $`\le 3.937 \times 10^{-14}`$, `clock sum` $`\le 2.632 \times 10^{-11}`$, `clock diff` $`\le 4.483 \times 10^{-12}`$, `clock L` $`\le 3.801 \times 10^{-11}`$, `clock R` $`\le 1.266 \times 10^{-11}`$, `read` $`\le 2.862 \times 10^{-16}`$, `read2` $`\le 2.862 \times 10^{-16}`$, `half` $`\le 3.251 \times 10^{-16}`$, `half2` $`\le 2.512 \times 10^{-16}`$, `probe neutral` $`\le 4.619 \times 10^{-13}`$, `same` `0` (exact).*

| $`m`$ | Kind | $`c`$ | Turn $`m_w`$ | $`j_L`$ | $`j_R`$ | $`w_L`$ | $`w_R`$ | $`T_{\leftarrow}`$ | $`T_{\rightarrow}`$ | Probe $`C_{\mathrm{p}}`$ | `read` | `read2` | `half` | `half2` | Probe `zero` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `512` | `0` | `0.8` | `1` | `-4.908738521` | `-4.908738521` | `-0.8738810927` | `0.8738810927` | `-2.07136202` | `3.819124205` | `0.008514121322` | `0.008514121322` | `0.008514121322` | `0.004257060661` | `0.004257060661` | `3.330669074e-16` |
| `512` | `0` | `0.8` | `-1` | `4.908738521` | `4.908738521` | `-0.8738810927` | `0.8738810927` | `3.819124205` | `-2.07136202` | `0.008514121322` | `0.008514121322` | `0.008514121322` | `0.004257060661` | `0.004257060661` | `3.330669074e-16` |
| `512` | `0` | `0.3` | `1` | `-34.90658504` | `-34.90658504` | `-0.7551941021` | `0.7551941021` | `-32.54356576` | `34.05395396` | `0.002455546802` | `0.002455546802` | `0.002455546802` | `0.001227773401` | `0.001227773401` | `1.065814104e-14` |
| `512` | `0` | `0.3` | `-1` | `34.90658504` | `34.90658504` | `-0.7551941021` | `0.7551941021` | `34.05395396` | `-32.54356576` | `0.002455546802` | `0.002455546802` | `0.002455546802` | `0.001227773401` | `0.001227773401` | `1.065814104e-14` |
| `512` | `0` | `0.08` | `1` | `-490.8738521` | `-490.8738521` | `-0.7432111282` | `0.7432111282` | `-488.5573233` | `490.0437456` | `0.0006362808555` | `0.0006362808555` | `0.0006362808555` | `0.0003181404278` | `0.0003181404278` | `4.618527782e-13` |
| `512` | `0` | `0.08` | `-1` | `490.8738521` | `490.8738521` | `-0.7432111282` | `0.7432111282` | `490.0437456` | `-488.5573233` | `0.0006362808555` | `0.0006362808555` | `0.0006362808555` | `0.0003181404278` | `0.0003181404278` | `4.618527782e-13` |
| `512` | `1` | `0.5` | `1` | `-3.141592654` | `-3.141592654` | `-5.279300954` | `10.72069905` | `8` | `8` | `0.004349056593` | `0.004349056593` | `0.004349056593` | `0.002174528296` | `0.002174528296` | `1.998401444e-15` |
| `512` | `1` | `0.5` | `-1` | `3.141592654` | `3.141592654` | `-10.72069905` | `5.279300954` | `8` | `8` | `0.004349056593` | `0.004349056593` | `0.004349056593` | `0.002174528296` | `0.002174528296` | `1.998401444e-15` |
| `512` | `2` | `0.3` | `0` | `-1` | `-1` | `-2.094345635` | `1.905654365` | `0.9517151633` | `3.048284837` | `0.002455546802` | `0.002455546802` | `0.002455546802` | `0.001227773401` | `0.001227773401` | `1.065814104e-14` |
| `512` | `2` | `0.08` | `0` | `-0.9999999999861` | `-1.000000000014` | `-2.006420579` | `1.993579421` | `0.9967845576` | `3.003215442` | `0.0006362808555` | `0.0006362808555` | `0.0006362808555` | `0.0003181404278` | `0.0003181404278` | `4.618527782e-13` |
| `1024` | `0` | `0.8` | `1` | `-4.908738521` | `-4.908738521` | `-0.8738810927` | `0.8738810927` | `-2.07136202` | `3.819124205` | `0.008514121322` | `0.008514121322` | `0.008514121322` | `0.004257060661` | `0.004257060661` | `4.440892099e-16` |
| `1024` | `0` | `0.8` | `-1` | `4.908738521` | `4.908738521` | `-0.8738810927` | `0.8738810927` | `3.819124205` | `-2.07136202` | `0.008514121322` | `0.008514121322` | `0.008514121322` | `0.004257060661` | `0.004257060661` | `4.440892099e-16` |
| `1024` | `0` | `0.3` | `1` | `-34.90658504` | `-34.90658504` | `-0.7551941021` | `0.7551941021` | `-32.54356576` | `34.05395396` | `0.002455546802` | `0.002455546802` | `0.002455546802` | `0.001227773401` | `0.001227773401` | `1.065814104e-14` |
| `1024` | `0` | `0.3` | `-1` | `34.90658504` | `34.90658504` | `-0.7551941021` | `0.7551941021` | `34.05395396` | `-32.54356576` | `0.002455546802` | `0.002455546802` | `0.002455546802` | `0.001227773401` | `0.001227773401` | `1.065814104e-14` |
| `1024` | `0` | `0.08` | `1` | `-490.8738521` | `-490.8738521` | `-0.7432111282` | `0.7432111282` | `-488.5573233` | `490.0437456` | `0.0006362808555` | `0.0006362808555` | `0.0006362808555` | `0.0003181404278` | `0.0003181404278` | `4.618527782e-13` |
| `1024` | `0` | `0.08` | `-1` | `490.8738521` | `490.8738521` | `-0.7432111282` | `0.7432111282` | `490.0437456` | `-488.5573233` | `0.0006362808555` | `0.0006362808555` | `0.0006362808555` | `0.0003181404278` | `0.0003181404278` | `4.618527782e-13` |
| `1024` | `1` | `0.5` | `1` | `-3.141592654` | `-3.141592654` | `-5.279300954` | `10.72069905` | `8` | `8` | `0.004349056593` | `0.004349056593` | `0.004349056593` | `0.002174528296` | `0.002174528296` | `1.998401444e-15` |
| `1024` | `1` | `0.5` | `-1` | `3.141592654` | `3.141592654` | `-10.72069905` | `5.279300954` | `8` | `8` | `0.004349056593` | `0.004349056593` | `0.004349056593` | `0.002174528296` | `0.002174528296` | `1.998401444e-15` |
| `1024` | `2` | `0.3` | `0` | `-1` | `-1` | `-2.094345635` | `1.905654365` | `0.9517151633` | `3.048284837` | `0.002455546802` | `0.002455546802` | `0.002455546802` | `0.001227773401` | `0.001227773401` | `1.065814104e-14` |
| `1024` | `2` | `0.08` | `0` | `-0.9999999999876` | `-1.000000000012` | `-2.006420579` | `1.993579421` | `0.9967845576` | `3.003215442` | `0.0006362808555` | `0.0006362808555` | `0.0006362808555` | `0.0003181404278` | `0.0003181404278` | `4.618527782e-13` |

**Table 7 (Package 471 — Direct Spacetime Contact Integrals and Side-Independent Interaction First Moments (`contact`)).**
*At kind `1`, $`c = 0.5, m_w = \pm 1`$ ($`m = 96`$), both launch sides give identical $`\mathcal{Q}_{1,2} = +0.006831482121`$ (`-0.006831482121` for $`m_w = -1`$) and $`\mathcal{M}_{1,2} = \mathcal{W}_{1,2} = -0.005916237062`$ (`+0.005916237062` for $`m_w = -1`$), resolving the equal-clock pair unambiguously while $`\mathcal{W}_i + a\mathcal{Q}_i = 0`$. Audit maxima (`packet_471/raw/data.json`): `desired` `0` (exact), `spatial shift` $`\le 2.073 \times 10^{-15}`$, `current integral` $`\le 8.949 \times 10^{-12}`$, `work integral` $`\le 6.476 \times 10^{-12}`$, `energy moment` $`\le 3.919 \times 10^{-12}`$, `refine contact` $`\le 8.949 \times 10^{-12}`$.*

| $`m`$ | Kind | $`c`$ | Turn $`m_w`$ | Target $`c Q_* C_{\mathrm{p}}`$ | $`\mathcal{M}_1`$ | $`\mathcal{M}_2`$ | $`\mathcal{Q}_1`$ | $`\mathcal{Q}_2`$ | $`\mathcal{W}_1`$ | $`\mathcal{W}_2`$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `48` | `0` | `0.8` | `1` | `0.03343487625` | `-0.02006092575` | `-0.02006092575` | `0.03343487626` | `0.03343487626` | `-0.02006092575` | `-0.02006092575` |
| `48` | `0` | `0.8` | `-1` | `-0.03343487625` | `0.02006092575` | `0.02006092575` | `-0.03343487626` | `-0.03343487626` | `0.02006092575` | `0.02006092575` |
| `48` | `0` | `0.3` | `1` | `0.02571442598` | `-0.02452999898` | `-0.02452999898` | `0.02571442599` | `0.02571442599` | `-0.02452999899` | `-0.02452999899` |
| `48` | `0` | `0.3` | `-1` | `-0.02571442598` | `0.02452999898` | `0.02452999898` | `-0.02571442599` | `-0.02571442599` | `0.02452999899` | `0.02452999899` |
| `48` | `0` | `0.08` | `1` | `0.02498669077` | `-0.02490660501` | `-0.02490660501` | `0.02498669077` | `0.02498669077` | `-0.02490660502` | `-0.02490660502` |
| `48` | `0` | `0.08` | `-1` | `-0.02498669077` | `0.02490660501` | `0.02490660501` | `-0.02498669077` | `-0.02498669077` | `0.02490660502` | `0.02490660502` |
| `48` | `1` | `0.5` | `1` | `0.006831482121` | `-0.005916237062` | `-0.005916237062` | `0.006831482123` | `0.006831482123` | `-0.005916237064` | `-0.005916237064` |
| `48` | `1` | `0.5` | `-1` | `-0.006831482121` | `0.005916237062` | `0.005916237062` | `-0.006831482123` | `-0.006831482122` | `0.005916237064` | `0.005916237064` |
| `48` | `2` | `0.3` | `0` | `0.0007366640406` | `-0.0007027327066` | `-0.0007027327066` | `0.0007366640408` | `0.0007366640408` | `-0.0007027327068` | `-0.0007027327068` |
| `48` | `2` | `0.08` | `0` | `5.090246844e-05` | `-5.073931909e-05` | `-5.073931909e-05` | `5.090247082e-05` | `5.090246714e-05` | `-5.073931905e-05` | `-5.073931915e-05` |
| `96` | `0` | `0.8` | `1` | `0.03343487625` | `-0.02006092575` | `-0.02006092575` | `0.03343487625` | `0.03343487625` | `-0.02006092575` | `-0.02006092575` |
| `96` | `0` | `0.8` | `-1` | `-0.03343487625` | `0.02006092575` | `0.02006092575` | `-0.03343487625` | `-0.03343487625` | `0.02006092575` | `0.02006092575` |
| `96` | `0` | `0.3` | `1` | `0.02571442598` | `-0.02452999898` | `-0.02452999898` | `0.02571442598` | `0.02571442598` | `-0.02452999898` | `-0.02452999898` |
| `96` | `0` | `0.3` | `-1` | `-0.02571442598` | `0.02452999898` | `0.02452999898` | `-0.02571442598` | `-0.02571442598` | `0.02452999898` | `0.02452999898` |
| `96` | `0` | `0.08` | `1` | `0.02498669077` | `-0.02490660501` | `-0.02490660501` | `0.02498669077` | `0.02498669077` | `-0.02490660501` | `-0.02490660501` |
| `96` | `0` | `0.08` | `-1` | `-0.02498669077` | `0.02490660501` | `0.02490660501` | `-0.02498669077` | `-0.02498669077` | `0.02490660501` | `0.02490660501` |
| `96` | `1` | `0.5` | `1` | `0.006831482121` | `-0.005916237062` | `-0.005916237062` | `0.006831482121` | `0.006831482121` | `-0.005916237062` | `-0.005916237062` |
| `96` | `1` | `0.5` | `-1` | `-0.006831482121` | `0.005916237062` | `0.005916237062` | `-0.006831482121` | `-0.006831482121` | `0.005916237062` | `0.005916237062` |
| `96` | `2` | `0.3` | `0` | `0.0007366640406` | `-0.0007027327066` | `-0.0007027327066` | `0.0007366640406` | `0.0007366640406` | `-0.0007027327066` | `-0.0007027327066` |
| `96` | `2` | `0.08` | `0` | `5.090246844e-05` | `-5.073931909e-05` | `-5.073931909e-05` | `5.090246901e-05` | `5.090246952e-05` | `-5.073931908e-05` | `-5.073931909e-05` |

---

<a id="p472"></a>
## 4. Package 472: Transverse Momentum Floors, Shear-Induced Cell Transfer, Finite-Time Transport, and Concentration Suppression

### 4.1 Tier I — Exact Continuum Theorems (Package 472 `PRICE.md`, `SHEAR.md`, `TIME.md`, `STRIP.md`, `REJECTED.md`)

On a $`z`$-independent flat 2-torus $`T^2 = \mathbb{R}^2/\Lambda`$ of degree $`n > 0`$ ($`B_0 = \int J = 4\pi n`$, $`C = G G^\top + \Pi^\perp(\Pi^\perp)^\top`$, $`q^2 = \det C = J^2 + \lvert p\rvert^2`$, $`\delta = e^2 - q^2 = \mathrm{tr}\,C - 2e \ge 0`$), write $`b=-\mathrm{adj}(G)V`$ for the oriented-area current and let $`r_v = e - v\cdot p - c J \ge 0`$ ($`c = \sqrt{1 - \lvert v\rvert^2}`$, $`\gamma = 1/c`$, $`L = (I - vv^\top)^{-1/2}`$, $`g = L^2`$).

**Theorem 4.1 (Transverse Price Floor, Degree Dichotomy, First Shear Response, and Torus Alternative; `PRICE.md`, `SHEAR.md`).**
1. *Exact price and attainment dichotomy:* Over smooth data of degree $`n`$ at fixed total transverse momentum $`P`$ one has $`\inf E = \sqrt{(4\pi n)^2 + \lvert P\rvert^2}`$ and pointwise $`\lvert p - ev\rvert^2 + \lvert J - ec\rvert^2 = 2 e r_v - \delta`$. For $`\lvert n\rvert \ge 2`$, the minimum is attained if and only if $`J \ge 0`$, $`G^\top G = \lambda g`$, and $`\Pi = V = -Gv`$ with constant $`v = P/E`$, yielding exact rigid free translations $`N(t,x) = m(L(x - vt))`$ ($`m`$ holomorphic on $`L\Lambda`$, zero internal spin $`\int N\times\Pi = 0`$). For $`\lvert n\rvert = 1`$, the infimum is strictly unattained (no degree-1 biholomorphism $`T^2 \to S^2`$) and approached, for example, by concentrating cut-off disk maps with momentum corrected by $`\Pi\mapsto\Pi-G(\int G^\top G)^{-1}(P-\int p)`$.
2. *First shear response and global torus alternative:* Starting from locally saturated inhomogeneous velocity data ($`r_v = 0`$ pointwise with smooth $`\sup\lvert v\rvert < 1`$, $`n \ge 2`$), let $`D_w = \partial_t + w\cdot\nabla`$ be the free characteristic derivative ($`w(t, a + tv(a)) = v(a)`$), $`A_{ij} = \partial_j v_i`$, $`B = L A L^{-1}`$, $`S = \frac{1}{2}(B + B^\top - (\mathrm{tr}\,B)I)`$, and $`k = 2\lambda/(1 + \lambda - \lvert v\rvert^2)`$. The dot denotes $`D_w`$ at release, and $`p_f`$ is the pushforward of the initial momentum density under $`a\mapsto a+tv(a)`$. On the regular set $`J>0`$ at $`t=0`$, work velocity $`U = p/e`$, colour velocity $`u = b/J`$, and residual stress $`R = \Sigma - pp^\top/e`$ obey
```math
\dot U = 0, \qquad \dot u = \frac{2 L^{-1} S v}{\gamma(1 + \lambda - \lvert v\rvert^2)}, \qquad \dot R = -k L^{-1} S L^{-1},
```
The density identities extend across branch points without dividing by the densities, yielding global weighted torus identities
```math
\int_{T^2} \gamma v\cdot\partial_t^2(p - p_f)\big|_0 = -\int_{T^2} \gamma k\lvert S\rvert^2, \qquad \left.\frac{d^2}{dt^2}\int_{T^2} r_w\right|_0 = \int_{T^2} k\lvert S\rvert^2.
```
Because $`\lvert S\rvert^2 = \lvert B\rvert^2/2 - \det A`$ and $`\int_{T^2}\det A = 0`$, **every non-constant smooth velocity field on $`T^2`$** generates strict nonzero second-order transfer and departure from local saturation. By contrast, on an open patch, $`S \equiv 0`$ (e.g., uniform radial expansion $`v(a) = s a, \lvert sa\rvert < 1`$) produces an exact free direct-transport solution on its causal domain of dependence while the characteristic map remains smoothly invertible.

**Theorem 4.2 (Uniform Finite-Time Transport and Matched-Budget Concentration Suppression; `TIME.md`, `STRIP.md`, `REJECTED.md`).**
1. *Structure-free finite-time transport:* For a smooth comparison velocity $`\lvert v\rvert\le v_*<1`$, put $`\mathcal R(t)=\int r_w`$. Where $`e=0`$ extend $`U`$ by zero and write $`R=\Sigma-pU^\top`$. Pointwise flux control $`\lVert R\rVert + \lvert b - J U\rvert \le C_0\sqrt{\delta}`$ (holding for arbitrary smooth data, including negative $`J`$) implies $`\sqrt{\mathcal{R}(t)/E} \le \sqrt{\mathcal{R}(0)/E} + C(v_*)\int_0^t\lVert D_x w\rVert_\infty\,ds`$. Hence for any smooth solution on $`0 \le t \le \eta\ell`$ ($`\eta < 1`$, $`\lVert D_x v\rVert_\infty \le 1/\ell`$) and any density-flux pair $`(m, h_m) \in \{(e, p), (p_i, \Sigma_{i\cdot}), (f(N)J, f(N)b)\}`$ ($`\lvert f\rvert \le 1`$),
```math
\frac{1}{E}\left\lvert\int \phi(x)m(t,x)\,dx - \int \phi(a + tv(a))m(0,a)\,da\right\rvert \le C(v_*, \eta)\lVert\nabla\phi\rVert_\infty\left[t\sqrt{\mathcal{R}(0)/E} + \frac{t^2}{\ell}\right],
```
uniformly in cell count and peak spatial gradients (smooth existence up to $`t \sim \ell`$ is not separately proved).
2. *Matched-budget strip concentration suppression and pre-contact vanishing:* On $`M`$ periodic square cells of a degree-$`d`$ holomorphic map $`m(X + iy)`$ ($`s(X,y)`$ conformal area density) with shear $`v = (0, V_s(X/M))`$, $`a_s = s/(1+s)`$, $`dx=\gamma\,dX`$, $`V=V_s(X/M)`$, $`V^\prime=\partial_x V`$, $`\Pi=-V N_y`$, one has $`\dot R_{xy} = -a_s V'`$ and $`J\dot u_x = \gamma a_s V V'`$: across a vertical cut where $`V = 0, V' \neq 0`$, momentum transfer is already nonzero at $`O(t^2)`$ while area transfer vanishes at $`O(t^2)`$. Globally,
```math
-M\int V(x)\partial_t^2 p_y(0,x,y)\,dx\,dy \xrightarrow{M\to\infty} \mathcal{A}(m)\int_0^1 \frac{(\partial_\xi V_s)^2}{\gamma}\,d\xi, \qquad \mathcal{A}(m) = \int_{[0,1]^2}\frac{s}{1+s}.
```
Choosing $`W(\xi) = b_0 + b_1\sin(2\pi\xi)`$ ($`V_s = W/\sqrt{1+W^2}`$) cancels the first harmonic identically for every $`M \ge 2`$ to fix $`P_y/M = 4\pi d b_0`$, and adjusting the $`X`$-phase matches $`E/M`$ exactly across all members of the concentrating Weierstrass family $`w = \epsilon\wp(X + iy)`$ ($`d = 2`$), while $`\mathcal{A}(m) \to 0`$ as $`\epsilon \downarrow 0`$. Finally, for a local observable of two disjoint strip velocity perturbations, the 4-run mixed difference $`H_{++} - H_{+-} - H_{-+} + H_{--}`$ vanishes identically strictly before causal cones overlap ($`2t < \mathrm{dist}(\mathrm{supp}_1, \mathrm{supp}_2)`$).

### 4.2 Tier II — Verified Numerical Certificates (Tables 8–9)

*Preserved grid-refinement record (`packet_472/RESOLUTION.md`, `packet_472/TEST.md`):* Initial quadratures `(48, 2)`, `(96, 4)`, and `(160, 32)` for `(n, M)` at the sharpest concentration $`\epsilon = 0.0002`$ yielded elliptic cell areas `33.75138787`, `24.36270636`, and `25.15302777` (vs. $`8\pi \approx 25.13274123`$, relative error `0.00081 < 0.001`). Appending `(320, 32)` while preserving all coarse rows reduced relative area, energy, and momentum errors to $`3.215 \times 10^{-8}`$ without altering any preregistered threshold.

**Table 8 (Package 472 — Local Release Shear Response, Residual Stress, and Strip Identities Across `14` Jets (`jets`)).**
*Includes static ($`i = 0, \lvert v\rvert = 0`$), zero-shear ($`i = 1, S = 0`$, `cost = 1.218847344e-32`), general ($`i = 2 \dots 8`$), and five strip profiles ($`i = 9 \dots 13`$). Separately, across `160` random general pairs (`82` negative $`J`$), the pointwise flux ratio reaches `1.833992859` ($`< 40`$). Audit maxima (`packet_472/raw/data.json`): `bound` $`\le 2.061 \times 10^{-15}`$, `identities` $`\le 2.989 \times 10^{-13}`$, `dust` $`\le 1.446 \times 10^{-15}`$, `law` $`\le 1.133 \times 10^{-13}`$, `stripe` $`\le 1.055 \times 10^{-15}`$, `sign` $`\le 3.757 \times 10^{-13}`$, `cost` $`\le 4.551 \times 10^{-16}`$.*

| $`i`$ | $`\lambda`$ | $`\lvert v\rvert`$ | `cost` | `pred` | `dust` | `law` | `stripe` | `sign` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0` | `0.4723659101` | `0` | `0.5522583755` | `0.5522583755` | `1.600242842e-16` | `7.780897814e-17` | `0` | `1.430461632e-16` |
| `1` | `7.481122607` | `0.9462024847` | `1.218847344e-32` | `1.823374007e-32` | `9.087618522e-16` | `1.132975189e-13` | `0` | `3.756696359e-13` |
| `2` | `0.09342614061` | `0.7626640019` | `1.184367768` | `1.184367768` | `3.313818835e-16` | `4.3166219e-16` | `0` | `1.016516578e-16` |
| `3` | `0.9671222644` | `0.7435391051` | `0.3530492807` | `0.3530492807` | `5.049234658e-16` | `6.96205714e-16` | `0` | `1.80517494e-15` |
| `4` | `1.192535959` | `0.8462375682` | `1.900352896` | `1.900352896` | `3.923916921e-16` | `1.835419254e-15` | `0` | `3.827889448e-15` |
| `5` | `10.28380806` | `0.9238624068` | `0.9690182244` | `0.9690182244` | `1.445071186e-15` | `2.414801551e-14` | `0` | `7.826182303e-14` |
| `6` | `0.1620607198` | `0.6910592393` | `1.147242429` | `1.147242429` | `2.90290052e-16` | `1.828618793e-16` | `0` | `3.102275765e-16` |
| `7` | `0.571050803` | `0.7230441557` | `0.2384277006` | `0.2384277006` | `2.648567137e-16` | `2.668932875e-16` | `0` | `4.930628274e-16` |
| `8` | `0.03376255957` | `0.9245036405` | `0.9240572304` | `0.9240572304` | `1.32159915e-16` | `2.193273777e-16` | `0` | `6.347240133e-16` |
| `9` | `1.777473398` | `0.34` | `2.903625479` | `2.903625479` | `1.408667226e-16` | `2.83252064e-16` | `3.330669074e-16` | `6.825796362e-16` |
| `10` | `9.535499857` | `0.17` | `2.283283702` | `2.283283702` | `4.16011315e-16` | `1.159139777e-15` | `1.054711873e-15` | `1.623091698e-15` |
| `11` | `0.03498376442` | `0` | `0.003739872298` | `0.003739872298` | `1.043004425e-16` | `1.132930151e-18` | `0` | `3.154074508e-17` |
| `12` | `4.5231821` | `0.17` | `0.0380678667` | `0.0380678667` | `4.906570569e-16` | `2.077652826e-16` | `2.428612866e-17` | `7.352875028e-17` |
| `13` | `0.3303494185` | `0.34` | `0.02120062301` | `0.02120062301` | `1.337842245e-16` | `3.633934552e-17` | `3.469446952e-18` | `2.378193679e-17` |

**Table 9 (Package 472 — Elliptic Degree-Two Cell Concentration and Matched-Budget Strip Transfer Across `(n, M)` and $`\epsilon \in \{0.2, 0.02, 0.002, 0.0002\}`$ (`cells`)).**
*On the finest `(320, 32)` grid, phase matching holds $`E/M = 35.92523052`$ and $`P/M = 15.07964474`$ constant across all four $`\epsilon`$ while $`\mathcal{A}(m)`$ drops from `0.921064156` to `0.03272531263` and `response` drops from `12.51733056` to `0.4447394389` (coarse `(48, 2)` and `(96, 4)` area artifacts `33.75138787` and `24.36270636` at $`\epsilon = 0.0002`$ preserved verbatim; refined `(320, 32)` area `25.13274042`). Audit maxima (`packet_472/raw/data.json`): `area` $`\le 3.215 \times 10^{-8}`$, `energy` $`\le 3.215 \times 10^{-8}`$, `momentum` $`\le 3.215 \times 10^{-8}`$, `average` $`\le 3.759 \times 10^{-11}`$, `phase_match` $`\le 4.031 \times 10^{-13}`$, `coefficient` $`\le 2.221 \times 10^{-16}`$.*

| $`n`$ | $`M`$ | $`\epsilon`$ | Area $`B`$ | Coeff. $`\mathcal{A}`$ | Phase | $`E/M`$ | $`P/M`$ | Response | Limit | Match | Rel. `error` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `48` | `2` | `0.2` | `25.13274123` | `0.921066983` | `0.2453588384` | `35.92523052` | `15.07964474` | `12.52651022` | `12.51736898` | `1.780053887e-14` | `0.0007302839058` |
| `48` | `2` | `0.02` | `25.13274123` | `0.6272741749` | `0.2488818885` | `35.92523052` | `15.07964474` | `8.525242371` | `8.524702813` | `2.301403173e-13` | `6.329355344e-05` |
| `48` | `2` | `0.002` | `25.16629273` | `0.151612634` | `0.2473352119` | `35.97318968` | `15.09977564` | `2.112679589` | `2.060427001` | `4.030164912e-13` | `0.02536007708` |
| `48` | `2` | `0.0002` | `33.75138787` | `0.03272536436` | `0.2470843904` | `48.24489212` | `20.25083272` | `0.4472014179` | `0.444740142` | `4.335614453e-14` | `0.005534188676` |
| `96` | `4` | `0.2` | `25.13274123` | `0.9210641567` | `0.262875392` | `35.92523052` | `15.07964474` | `12.45118937` | `12.51733057` | `3.955675304e-16` | `0.005283970346` |
| `96` | `4` | `0.02` | `25.13274123` | `0.6272160105` | `0.2531948833` | `35.92523052` | `15.07964474` | `8.412635367` | `8.523912354` | `2.293419739e-15` | `0.01305468455` |
| `96` | `4` | `0.002` | `25.13273783` | `0.1516115529` | `0.2572304578` | `35.92522566` | `15.0796427` | `2.125476361` | `2.06041231` | `8.462530481e-15` | `0.03157817007` |
| `96` | `4` | `0.0002` | `24.36270636` | `0.03272533153` | `0.2578179198` | `34.82452765` | `14.61762381` | `0.4895792843` | `0.4447396958` | `9.463632485e-15` | `0.1008220965` |
| `160` | `32` | `0.2` | `25.13274123` | `0.921064156` | `0.2509775162` | `35.92523052` | `15.07964474` | `12.51733056` | `12.51733056` | `1.977837652e-16` | `3.027578188e-12` |
| `160` | `32` | `0.02` | `25.13274123` | `0.6272019115` | `0.2498712769` | `35.92523052` | `15.07964474` | `8.523720749` | `8.523720749` | `2.355966431e-16` | `5.142997139e-12` |
| `160` | `32` | `0.002` | `25.13274123` | `0.1516107688` | `0.2495727502` | `35.92523052` | `15.07964474` | `2.060401653` | `2.060401653` | `3.155820867e-16` | `6.010747455e-11` |
| `160` | `32` | `0.0002` | `25.15302777` | `0.0327253235` | `0.249828838` | `35.9542285` | `15.09181666` | `0.4447395868` | `0.4447395868` | `3.531099428e-16` | `3.196864995e-11` |
| `320` | `32` | `0.2` | `25.13274123` | `0.921064156` | `0.2505572041` | `35.92523052` | `15.07964474` | `12.51733056` | `12.51733056` | `1.977837652e-16` | `1.725730669e-12` |
| `320` | `32` | `0.02` | `25.13274123` | `0.6271999115` | `0.2502946017` | `35.92523052` | `15.07964474` | `8.523693568` | `8.523693568` | `3.155820867e-16` | `1.176936326e-11` |
| `320` | `32` | `0.002` | `25.13274123` | `0.151609762` | `0.2502079003` | `35.92523052` | `15.07964474` | `2.060387971` | `2.060387971` | `3.155820867e-16` | `2.924849252e-11` |
| `320` | `32` | `0.0002` | `25.13274042` | `0.03272531263` | `0.2502012335` | `35.92522936` | `15.07964425` | `0.4447394389` | `0.4447394389` | `2.355966506e-16` | `3.758537925e-11` |

---

<a id="p473"></a>
## 5. Package 473: Axial Stress-Ceiling Rigidity, Colour-Dependent Work Return, and Phase-Dispersion Decay

### 5.1 Tier I — Exact Continuum Theorems (Package 473 `BALANCE.md`, `RETURN.md`, `PAIR.md`, `REJECTED.md`)

Consider a smooth 3D column periodic in $`z`$ with period $`L`$ over either an open transverse plane (smooth extension to the one-point compactification, finite $`E`$, uniform tail integrability) or a flat 2-torus, with transverse degree $`n \ge 1`$ ($`B = 4\pi n`$). Write $`X=N_x,\ Y=N_y,\ Z=N_z,\ K=\lvert Z\rvert^2`$. For a full time-periodic history, define the time-averaged axial stress per period $`\tau = L^{-1}\langle\int\Sigma_{zz}\rangle`$ and the exact non-negative pointwise defect

```math
H = e - 2J - \Sigma_{zz} = \mathrm{tr}\,Q - 2 + \lvert Q^{1/2} X + N\times Q^{1/2} Y\rvert^2 \ge 0, \qquad 2(e - J \mp p_z) = H + \lvert Q^{1/2}(V \pm Z)\rvert^2.
```

**Theorem 5.1 (Periodic Stress Balance, Upper-Ceiling Saturation, and Colour-Dependent Work-Flow Return; `BALANCE.md`, `RETURN.md`).**
1. *Periodic stress ceiling and unidirectional meromorphic saturation:* On an open transverse plane, full time periodicity forces $`\langle\int\Sigma_{ij}\rangle = 0`$ ($`i \in \{x,y\}, j \in \{x,y,z\}`$) and $`P_x = P_y = 0`$ without finite second moments, whereas axial periodicity does **not** force $`\tau = 0`$. In general, $`E/L \ge B + \lvert P_z\rvert/L`$ and $`\tau = E/L - 2B - L^{-1}\langle\int H\rangle \le E/L - 2B`$. Saturation $`\tau = E/L - 2B`$ forces $`Q = I, Y = N\times X`$, and $`V = \pm Z`$ globally, hence, after orienting the axis, an exact unidirectional meromorphic travelling wave $`N = m_\xi(x + iy)`$ ($`\xi = t - z`$, $`m_{\xi+L} = m_\xi`$, with $`e = J + K`$, $`p_z = K`$, $`\Sigma_{zz} = K - J`$, $`\Sigma_{ab} = 0`$; at $`\tau = 0, E = 2BL`$, forcing $`\lvert P_z\rvert = BL`$).
2. *Colour-dependent work-flow cycles and exact return rigidity:* Along the work-flow velocity $`p/e`$ on the saturated class, $`dx_\perp/dt = U/(1+\lvert U\rvert^2)`$, $`dz/dt = \lvert U\rvert^2/(1+\lvert U\rvert^2)`$, and $`d\xi/dt = 1/(1+\lvert U\rvert^2)`$ ($`U = F_\xi`$ along a local inverse branch $`x + iy = F(\xi, a)`$ of regular colour $`a`$), leaving $`N`$ constant along every regular trajectory. Over a minimal $`r`$-period sheet cycle ($`1 \le r \le n`$),
```math
A(a) = \int_0^{rL}\lvert F_\xi\rvert^2\,d\xi = \Delta z, \qquad T(a) = r L + A(a), \qquad \int_0^{rL}\frac{\Sigma_{zz}}{J}\,d\xi = T(a) - 2rL, \qquad \Delta_a T = 4\int_0^{rL}\lvert\partial_a F_\xi\rvert^2\,d\xi \ge 0.
```
Because $`T(a)`$ is real-analytic and subharmonic on every regular colour disk, **if any set of positive work measure returns exactly to its starting position after an integer number of field periods $`L`$, then every cross-section is a pure rigid translation $`m_\xi(w) = m_0(w - b(\xi))`$** (with $`b(L) - b(0)`$ of finite order $`h`$ on a torus, $`h = 1`$ on $`\mathbb{R}^2`$, and return after $`2hL`$ at $`\tau = 0`$). The transverse sheet cycle alone advances $`z`$ by $`A(a)`$. For a rigid translation $`T=hL(1+\langle\lvert b^\prime\rvert^2\rangle_\xi)`$, so exact return at an integer multiple of $`L`$ also requires $`T/L`$ rational. For open degree $`n = 1`$, finite work admits only rigid translations. Whenever cross-sectional shape or scale varies nontrivially, almost every work label has an irrational rotation number (reversible and returning arbitrarily close, yet zero positive-measure exact return), and every pair $`f, g \in L^2(e\,d^3x)`$ obeys weak Riemann–Lebesgue correlation decay to cycle-average products:
```math
\lim_{m\to\infty}\int \overline{f}\,(g\circ\Phi_{mL})\,e\,d^3x = \int_{S^2}\sum T\,\overline{f_0(a)}\,g_0(a)\,d\Omega.
```

**Theorem 5.2 (Matched-Budget Shifting vs. Breathing Columns and Degree-Four $`-c/j^2`$ Correlation Tail; `PAIR.md`, `REJECTED.md`).**
On the open transverse plane let $`y=\lvert a\rvert^2,\ H_2=\langle\lvert h\rvert^2\rangle,\ \rho=R+A h(k\xi)`$ in the notation below. For $`m_0(a) = a^n`$ ($`n \ge 4`$), $`I_j = 4\pi n\Gamma(1 + j/n)\Gamma(1 - j/n)`$ for $`\lvert j\rvert<n`$, $`m = I_1/B`$ ($`\beta = 1/m = B/I_1`$), and a smooth unit-speed zero-mean ($`\langle h\rangle = 0`$) closed curve $`h`$ of period $`2\pi`$ ($`k = 2\pi/L`$, $`D_1 = 1/k`$, $`A = D_1/\sqrt{m}`$, $`R > A\max\lvert h\rvert`$), the shifting column $`w = D_1 h(k\xi) + R_1 a`$ (kind 1) and the breathing/rotating column $`w = (R + A h(k\xi))a`$ (kind 2) both solve the full 3D PDE identically with $`\int e = 2B`$, $`\int p_z = B`$, $`\int\Sigma_{zz} = 0`$ on every cross-section, identical total axial angular momentum over each axial period $`L`$ (via $`I_1 A^2 = B D_1^2`$, whereas the single-cross-section axial angular momentum of kind 2 carries the zero-mean oscillatory term $`I_1 k R A\,\mathrm{Im}(h'(k\xi))`$), and matched period-averaged mean squared radius by choosing $`D_1^2H_2+mR_1^2=(R^2+A^2 H_2)(m+I_2/(Bm))/2`$ (with both total axial angular momentum and internal spin vanishing when $`h`$ has zero oriented area). In kind 1, $`\Sigma_{zz} \equiv 0`$ pointwise and every regular work label returns exactly after `2` cycles; in kind 2 ($`h(s) = e^{is}`$), $`\Sigma_{zz}/J = \beta y - 1`$ takes both signs simultaneously, radial flux $`p_r = J r\,\partial_\xi\log\lvert\rho\rvert`$ alternates sign with zero cycle mean, and the radius-squared deviation $`f = \lvert w\rvert^2 - y(R^2 + A^2)`$ at $`n = 4`$ satisfies the late-cycle asymptotic correlation law (with $`W_4(u) = \beta^2(1 - u)^5/[(1 - u)^4 + \beta^4 u^4]^2`$)
```math
C_j = \frac{\int_0^1 W_4(u)\cos(2\pi j u)\,du}{\int_0^1 W_4(u)\,du} = -\frac{3\beta^2}{(2\pi j)^2\int_0^1 W_4(u)\,du} + O(j^{-4}) \quad (j \to \infty).
```
Note that repetition is supplied by the axial $`z`$-periodicity; lifting to the uncompactified cover gives an infinite-energy column without claiming compact 3D loop closure or spontaneous counterflow.

### 5.2 Tier II — Verified Numerical Certificates (Tables 10–13)

*Preserved diagnostic record (`packet_473/TEST.md`):* The first script launch halted prior to writing numbers because the constant scalar transfer speed in kind `1` required explicit broadcasting across angles and radii; after fixing the broadcast, all preregistered formulas and thresholds passed unchanged, with 4th-order PDE residuals shrinking by $`\approx 16\times`$ (`2.674e-9` to `1.672e-10`) upon halving the finite-difference step (`0.002 -> 0.001`).

**Table 10 (Package 473 — Local Tensor Identities and 4th-Order Finite-Difference PDE Residuals (`jets`)).**
*Across `120` independent random local sets (`general`), `algebra` $`\le 8.882 \times 10^{-15}`$ and `Hmin = 0.3214687388`. Audit maxima (`packet_473/raw/data.json`): `algebra` $`\le 8.882 \times 10^{-15}`$, `law` $`\le 8.789 \times 10^{-16}`$, `coarse` $`\le 2.674 \times 10^{-9}`$, `fine` $`\le 1.672 \times 10^{-10}`$.*

| $`n`$ | Kind | $`\xi`$ | $`r`$ | `law` | `coarse` | `fine` |
|---:|---:|---:|---:|---:|---:|---:|
| `4` | `1` | `0.23` | `0.85` | `6.500606504e-16` | `1.713015174e-10` | `1.069108484e-11` |
| `4` | `1` | `1.2` | `1.1` | `1.117803133e-16` | `1.482808323e-10` | `9.253532744e-12` |
| `4` | `1` | `2.3` | `1` | `6.967632944e-16` | `7.930683492e-11` | `4.958528248e-12` |
| `4` | `2` | `0.23` | `0.85` | `5.483825688e-16` | `4.905050684e-11` | `3.148208517e-12` |
| `4` | `2` | `1.2` | `1.1` | `2.034863899e-16` | `1.986951708e-10` | `1.242880426e-11` |
| `4` | `2` | `2.3` | `1` | `7.526420728e-16` | `9.371770625e-10` | `5.864012797e-11` |
| `6` | `1` | `0.23` | `0.85` | `1.222507856e-16` | `7.483774086e-10` | `4.67564593e-11` |
| `6` | `1` | `1.2` | `1.1` | `8.574311174e-17` | `8.03666681e-10` | `5.01820703e-11` |
| `6` | `1` | `2.3` | `1` | `3.692924966e-16` | `3.097456181e-10` | `1.937068638e-11` |
| `6` | `2` | `0.23` | `0.85` | `5.787425796e-16` | `1.861435619e-10` | `1.170167534e-11` |
| `6` | `2` | `1.2` | `1.1` | `8.251709887e-16` | `6.664540322e-10` | `4.165292666e-11` |
| `6` | `2` | `2.3` | `1` | `8.788757668e-16` | `2.673472492e-09` | `1.671673708e-10` |

**Table 11 (Package 473 — Matched-Budget Shifting (Kind 1) vs. Breathing (Kind 2) Column Integrals at $`n = 4, 6`$ (`budgets`)).**
*At $`n = 4`$, both columns match $`E/L = 100.5309649`$, $`P_z/L = 50.26548246`$, $`\tau = 0`$, axial spin `38.66575574`, and mean $`r^2 = 3.638528384`$ (`n = 6`: `150.7964474`, `75.39822369`, `57.9986336`, `3.365496642`). Audit maxima (`packet_473/raw/data.json`): `moments` $`\le 1.288 \times 10^{-14}`$, `match` $`\le 5.685 \times 10^{-14}`$, `axial` $`\le 8.811 \times 10^{-13}`$.*

| $`n`$ | Kind | $`E/L`$ | $`P_z/L`$ | $`\tau`$ | Axial Spin | Mean $`r^2`$ | Max `err` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `4` | `1` | `100.5309649` | `50.26548246` | `-1.743934249e-15` | `38.66575574` | `3.638528384` | `1.176836406e-14` |
| `4` | `2` | `100.5309649` | `50.26548246` | `-1.731040735e-14` | `38.66575574` | `3.638528384` | `1.243449788e-14` |
| `6` | `1` | `150.7964474` | `75.39822369` | `-2.615901374e-15` | `57.9986336` | `3.365496642` | `1.199040867e-14` |
| `6` | `2` | `150.7964474` | `75.39822369` | `-1.11407488e-15` | `57.9986336` | `3.365496642` | `1.287858709e-14` |

**Table 12 (Package 473 — Direct Tensor-Velocity ($`p/e`$) Work-Label Trajectories Over `1` and `2` Field Periods (`paths`)).**
*Kind `1` returns exactly after `2` cycles (`8.927409553e-16` at $`n = 4`$, `1.614895478e-15` at $`n = 6`$), whereas kind `2` misses by `0.3004801655` $`L`$ ($`n = 4`$) and `0.2711621452` $`L`$ ($`n = 6`$). On the $`n = 4`$ breathing cylinder at radius $`R`$, radial flux swings symmetrically between `-6.466423508` and `+6.466423508` with `mean = 0`. Audit maxima (`packet_473/raw/data.json`): `paths` $`\le 2.604 \times 10^{-13}`$, `return` $`\le 1.615 \times 10^{-15}`$, `flux` `0` (exact).*

| $`n`$ | Kind | 1-Cycle `first` | 2-Cycle `second` | Path `err` |
|---:|---:|---:|---:|---:|
| `4` | `1` | `0.5927235305` | `8.927409553e-16` | `7.552427427e-16` |
| `4` | `2` | `0.4414020088` | `0.3004801655` | `2.603362602e-13` |
| `6` | `1` | `0.5927235305` | `1.614895478e-15` | `1.464549277e-15` |
| `6` | `2` | `0.4589372789` | `0.2711621452` | `2.192604676e-13` |

**Table 13 (Package 473 — Degree-Four Breathing-Column Radius-Squared Correlation and $`-0.05390386193/j^2`$ Tail Law (`corr`)).**
*Early cycles (`j = 1, 2, 4`: `-0.3670761477`, `+0.09469010835`, `+0.01330940761`) lie outside the asymptotic regime; by `j = 64` (`-1.31584951e-05` vs. `-1.316012254e-05`), the relative discrepancy drops to `0.0001236648189`. Audit maxima (`packet_473/raw/data.json`): `quadrature` $`\le 5.951 \times 10^{-14}`$, `tail` $`\le 1.237 \times 10^{-4}`$.*

| Cycle $`j`$ | Direct $`C_j`$ | Phase $`C_j`$ | Asymptotic | Quad `err` | Rel. `rel` |
|---:|---:|---:|---:|---:|---:|
| `1` | `-0.3670761477` | `-0.3670761477` | `-0.05390386193` | `5.950795412e-14` | `5.809830216` |
| `2` | `0.09469010835` | `0.09469010835` | `-0.01347596548` | `4.067579606e-14` | `8.026591785` |
| `4` | `0.01330940761` | `0.01330940761` | `-0.003368991371` | `4.227000694e-14` | `4.950561503` |
| `8` | `-0.0005646781812` | `-0.0005646781812` | `-0.0008422478427` | `4.077554266e-14` | `0.3295581745` |
| `16` | `-0.0002101399454` | `-0.0002101399455` | `-0.0002105619607` | `3.84322294e-14` | `0.002004233039` |
| `32` | `-5.261446535e-05` | `-5.261446539e-05` | `-5.264049017e-05` | `4.253064237e-14` | `0.0004943877769` |
| `64` | `-1.31584951e-05` | `-1.315849514e-05` | `-1.316012254e-05` | `4.492948711e-14` | `0.0001236648189` |

---

<a id="p474"></a>
## 6. Package 474: Curvature-Induced Residual Acceleration and Delayed Two-Bend Shape Strain on Closed Degree-One Tubes

### 6.1 Tier I — Exact Continuum Theorems (Package 474 `BEND.md`, `MEETING.md`, `CENTER.md`, `TWO.md`, `REJECTED.md`)

On an embedded tube around a smooth curve $`r_0(s)`$ with parallel normal frame $`(e_1, e_2, l)`$ ($`h = 1 - k_1 x - k_2 y > 0`$, $`\partial_l = h^{-1}\partial_s`$, $`\kappa = (k_1 e_1 + k_2 e_2)/h`$, $`B_i = \frac{1}{2}\epsilon_{ijk} N\cdot(\partial_j N \times \partial_k N)`$, $`p\cdot B = 0`$), define the fixed-axis and direction-optimized residuals

```math
\mathcal{P}_l = e - (p + B)\cdot l, \qquad \mathcal{D} = \min_{\lvert b\rvert = 1}\mathcal{P}_b = e - \sqrt{\lvert p\rvert^2 + \lvert B\rvert^2} \ge 0.
```

**Theorem 6.1 (Curvature Residual Acceleration, Wirtinger Closure Floor, and Rest-Release Cubic Flux; `BEND.md`).**
1. *Direction-invariant curvature activation:* Initializing an open curved-tube segment with the straight-limit profile of §5 ($`Y = N\times X, \lvert X\rvert^2 = \lambda > 0, V = -Z, \lvert Z\rvert^2 = K, e = \lambda + K, H = 1 + e`$) yields $`\mathcal{P}_l(0) = \mathcal{D}(0) = \mathcal{P}_l'(0) = \mathcal{D}'(0) = 0`$ and exact free-evolution second derivatives
```math
\mathcal{P}_l''(0) = \lvert\kappa\rvert^2\frac{e + (\lambda - K)^2}{H}, \qquad \mathcal{D}''(0) = \lvert\kappa\rvert^2\frac{4\lambda K}{e H}, \qquad \mathcal{P}_l''(0) - \mathcal{D}''(0) = \lvert\kappa\rvert^2\frac{(\lambda - K)^2}{e}.
```
Wherever $`\kappa \neq 0`$ and $`K > 0`$, re-choosing the local direction cannot eliminate the residual; at fixed $`e`$ and nonzero curvature, $`\mathcal{D}''(0)`$ is maximized precisely at zero axial stress ($`K = \lambda`$). Along a closed centerline of length $`L`$, Wirtinger's inequality ($`\int\lvert k\rvert^2\,ds \ge 4\pi^2/L`$) forces $`\int \mathcal{D}''(0)\,ds \ge \frac{4\pi^2}{L}\min_s\frac{4\lambda K}{e H}`$.
2. *Rest release ($`V = Z = 0`$):* For the axially uniform conformal release from rest, $`\mathcal{D}''(0) = 0`$ (the entire second-order fixed-axis effect is pure frame rotation), and the leading longitudinal momentum flux arises at cubic order, $`p_l(t) = -\frac{t^3}{4}\partial_l(\lambda\lvert\kappa\rvert^2) + O(t^5)`$, vanishing on constant-curvature arcs with uniform cross-section.

**Theorem 6.2 (Two-Bend Release on a Closed $`\lvert H\rvert = 1`$ Tube and Delayed Central Shape Strain; `MEETING.md`, `CENTER.md`, `TWO.md`, `REJECTED.md`).**
Consider a smooth closed degree-1 tube in $`\mathbb{R}^3`$ with $`\lvert H_{\mathrm{Hopf}}\rvert = 1`$ (one full target twist placed on the far arc, exact static straight segment $`m(w) = w`$ near $`z = 0`$, $`\Pi = 0`$). Choose $`d>0`$ small enough for a smooth horizon through the observation time with the backward cone in this straight neighborhood. Introducing two localized in-plane bends on the straight segment, $`x = 2r\delta f((z+d)/\delta) + 2s\delta g((z-d)/\delta)`$ ($`0 < \delta < d/8`$, small signed $`r,s`$, smooth even $`f,g`$ supported in $`(-1,1)`$ with $`M_f M_g \neq 0`$), using unchanged profiles in orthogonal sections keeps $`E`$, zero momentum/spin, and $`\lvert H\rvert = 1`$ identical across all four sign choices $`(\pm r, \pm s)`$.
1. *Outgoing d'Alembert flux and mixed collision equation:* To first order each bend splits from rest into two shifts. The incoming pair $`F = \delta f((z-t+d)/\delta)`$, $`G = \delta g((z+t-d)/\delta)`$ gives, for the right-moving pulse from the left bend, integrated disk flux $`r^2\delta(\int_{\mathrm{disk}}\lambda\,dx\,dy)\int(f')^2 + O_\delta(r^3)`$ before contact. The opposite pulse has the opposite axial sign with the corresponding amplitude and profile. Subtracting the shifted profile $`N_* = m(x - rF - sG, y)`$, the mixed second variation $`q = \partial_r\partial_s(N - N_*)|_{0,0}`$ solves $`(\partial_t^2 - \partial_z^2 + \mathcal{A})q = 4 F_z G_z U`$ ($`X=m_x,\ U = \nabla_x X/c^2`$, $`c = 1 + \lambda`$, $`\mathcal{D}=\nabla_x+(m\times)\nabla_y,\ \mathcal{A} = \mathcal{D}^* c^{-1}\mathcal{D}`$), where single-sided shifts generate zero residual identically.
2. *Post-passage central aspect strain and two-run symmetry reduction:* After both direct fronts clear $`z = 0`$ at $`t_* = d + 2\delta`$, $`q = \frac{\delta^4}{4}M_f M_g\mathcal{A}U + O(\delta^6)`$ and $`q_t = -\frac{\delta^5}{4}M_f M_g\mathcal{A}^2 U + O(\delta^7)`$. On the axis ($`w = 0`$), angular symmetry enforces $`q = q_t = 0`$ (zero mixed shift of the central colour), while the meridional aspect strain $`S = (\lvert N_x\rvert^2 - \lvert N_y\rvert^2)/(\lvert N_x\rvert^2 + \lvert N_y\rvert^2)`$ (invariant under target rotations and isotropic scaling, and unchanged by translations at corresponding points) satisfies — in the strict limit order $`(r, s) \to 0`$ first at fixed $`\delta`$, then $`\delta \downarrow 0`$ —
```math
\partial_r\partial_s S\big|_0 = \frac{16}{125}\delta^4 M_f M_g + O(\delta^6), \qquad \partial_r\partial_s S_t\big|_0 = \frac{6144}{15625}\delta^5 M_f M_g + O(\delta^7),
```
governed by the exact rational radial coefficients $`h_0(0) = -2/25`$, $`(\mathsf{A}h_0)(0) = 32/125`$, $`(\mathsf{A}^2 h_0)(0) = -12288/15625`$. In the symmetric straight neighborhood, reflection symmetry ($`x \mapsto -x, w \mapsto -\bar w`$) implies $`S_{r,s} = S_{-r,-s}`$ and $`S_{-r,s} = S_{r,-s}`$ at $`x = 0`$, reducing the normalized four-run mixed difference to two matched-budget runs $`[(S_t)_{r,s} - (S_t)_{r,-s}]/(2rs)`$ (post-computation symmetry corollary `TWO.md`; arbitrary asymmetric contours still require four runs, and neither periodic renewal nor far-arc return is proved).

### 6.2 Tier II — Verified Numerical Certificates (Tables 14–19)

*Preserved scope record (`packet_474/TEST.md`):* All `6` exact rational operator values $`(\mathsf{A}^j h_0)(0)`$ ($`j = 0 \dots 5`$) were computed in exact `Fraction` arithmetic; quadrature doubling (`order = 96 -> 192`) shifts scaled shape and rate by at most $`1.225 \times 10^{-13}`$. At $`\delta = 1/8`$, leading-order asymptotic errors are still `4.7%` and `3.8%`, shrinking monotonically as $`O(\delta^2)`$ to `< 0.075%` and `< 0.053%` at $`\delta = 1/64`$. No full 3D grid evolution of the closed tube was executed.

**Table 14 (Package 474 — Curvature-Induced Fixed vs. Direction-Optimized Second-Order Residuals (`bend`)).**
*Covers $`K = 0`$ (`i = 0, 4, 8`: `free` vanishes while `fixed > 0`), zero axial stress $`K = \lambda`$ (`i = 1, 5, 9`: `fixed = free`), general $`K`$, and zero curvature (`i = 7`: both vanish). Audit maximum (`packet_474/raw/data.json`): `bend` $`\le 4.598 \times 10^{-12}`$.*

| $`i`$ | $`\lambda`$ | $`K`$ | $`\lvert\kappa\rvert^2`$ | Fixed $`\mathcal{P}_l^{\prime\prime}`$ | Pred. | Free $`\mathcal{D}^{\prime\prime}`$ | Best | Max `err` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0` | `3.944976237` | `0` | `2.6361024` | `10.39936133` | `10.39936133` | `-9.209637034e-18` | `0` | `1.558295056e-16` |
| `1` | `1.935344532` | `1.935344532` | `1.87023487` | `1.486257399` | `1.486257399` | `1.486257399` | `1.486257399` | `3.759006378e-13` |
| `2` | `0.321669888` | `0.6433397761` | `1.29514406` | `0.7042393126` | `0.7042393126` | `0.5653696977` | `0.5653696977` | `4.449063403e-13` |
| `3` | `0.3082898901` | `0.06165797802` | `1.86249062` | `0.5856534606` | `0.5856534606` | `0.2794203788` | `0.2794203788` | `1.379946884e-12` |
| `4` | `0.3791004556` | `0` | `0.6202951771` | `0.2351541843` | `0.2351541843` | `6.622104905e-17` | `0` | `2.471847933e-16` |
| `5` | `6.693547685` | `6.693547685` | `2.458802811` | `2.28789946` | `2.28789946` | `2.28789946` | `2.28789946` | `4.288401329e-13` |
| `6` | `8.766757698` | `17.5335154` | `1.916739649` | `7.242557452` | `7.242557452` | `1.641360095` | `1.641360095` | `4.597591082e-12` |
| `7` | `0.143479884` | `0.02869597681` | `0` | `2.710823478e-25` | `0` | `2.619064721e-25` | `0` | `2.710823478e-25` |
| `8` | `5.487444851` | `0` | `0.5864365874` | `3.218038432` | `3.218038432` | `3.238967688e-17` | `0` | `5.264167421e-16` |
| `9` | `0.1104910067` | `0.1104910067` | `1.178347279` | `0.2132656758` | `0.2132656758` | `0.2132656758` | `0.2132656758` | `5.552187238e-14` |
| `10` | `0.1914447266` | `0.3828894531` | `1.516161244` | `0.588408858` | `0.588408858` | `0.4916551663` | `0.4916551663` | `2.497462847e-13` |
| `11` | `1.685389017` | `0.3370778034` | `0.978780978` | `1.243659709` | `1.243659709` | `0.3638587967` | `0.3638587967` | `1.072770449e-12` |

**Table 15 (Package 474 — Rest-Release Cubic Longitudinal Momentum Coefficient (`rest`)).**
*Evaluated on $`m(w) = w`$ at $`k = 0.6`$ across curvature slopes `-1, 0, +1`, confirming $`p_l/t^3 = -2k\cdot\mathrm{slope}`$ (`+1.2`, `0`, `-1.2`). Audit maximum (`packet_474/raw/data.json`): `rest` $`\le 7.461 \times 10^{-14}`$.*

| Curvature `slope` | Measured $`p_l/t^3`$ | Predicted $`-2k\cdot\mathrm{slope}`$ |
|---:|---:|---:|
| `-1` | `1.2` | `1.2` |
| `0` | `0` | `0` |
| `1` | `-1.2` | `-1.2` |

**Table 16 (Package 474 — Direct Full-Root Mixed Collision Source vs. Solo-Shift Control (`source`)).**
*Complex-step `1e-18` derivatives plus Richardson extrapolation confirm exact agreement with $`-4U`$ (Euclidean `err <= 3.045e-9`, componentwise $`\ell_\infty`$ audit maximum `source` $`\le 3.038 \times 10^{-9}`$) and exact vanishing for unidirectional shifts (`solo` $`\le 6.448 \times 10^{-16}`$). Audit maxima (`packet_474/raw/data.json`): `source` $`\le 3.038 \times 10^{-9}`$, `solo` $`\le 6.448 \times 10^{-16}`$.*

| $`x`$ | $`y`$ | Mixed $`m_x`$ | Mixed $`m_y`$ | Pred. $`x`$ | Pred. $`y`$ | Mixed `err` | Solo `solo` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.23` | `0.41` | `0.1819706768` | `-0.3243825142` | `0.181970677` | `-0.3243825111` | `3.044292038e-09` | `6.107720245e-16` |
| `0.5` | `-1` | `0.4931272287` | `0.9862544584` | `0.4931272295` | `0.986254459` | `9.890113222e-10` | `4.441479779e-16` |
| `-0.2` | `0.3` | `-0.1467402123` | `-0.2201103155` | `-0.1467402102` | `-0.2201103154` | `2.086514251e-09` | `6.447555028e-16` |

**Table 17 (Package 474 — Exact Rational Radial Operator Coefficients $`(\mathsf{A}^j h_0)(0)`$ (`coeff`)).**
*Exact `Fraction` power-series recursion confirming $`h_0(0) = -2/25`$, $`(\mathsf{A}h_0)(0) = 32/125`$, and $`(\mathsf{A}^2 h_0)(0) = -12288/15625`$ (giving factors `16/125` and `6144/15625` in Theorem 6.2).*

| Order $`j`$ | Exact Rational $`(\mathsf{A}^j h_0)(0)`$ |
|---:|---:|
| `0` | `-2/25` |
| `1` | `32/125` |
| `2` | `-12288/15625` |
| `3` | `-2048/625` |
| `4` | `1344831488/9765625` |
| `5` | `-77658324992/48828125` |

**Table 18 (Package 474 — Outgoing First-Variation Longitudinal Flux Through a Disk of Radius `0.31` (`flux`)).**
*Both directions yield opposite signed fluxes `-0.4512625595` and `+0.4512625595` matching exact analytic radial integration. Audit maximum (`packet_474/raw/data.json`): `flux` $`\le 1.513 \times 10^{-12}`$.*

| Nodes $`n`$ | Direction | Scaled Flux | Quad `err` |
|---:|---:|---:|---:|
| `80` | `-1` | `-0.4512625595` | `2.775557562e-16` |
| `80` | `1` | `0.4512625595` | `2.775557562e-16` |
| `160` | `-1` | `-0.4512625595` | `2.775557562e-16` |
| `160` | `1` | `0.4512625595` | `2.775557562e-16` |

**Table 19 (Package 474 — Delayed Two-Bend Central Shape Strain and Strain Rate at $`t_* = d + 2\delta`$ (`late`)).**
*At `order = 192`, $`\delta = 1/64`$, positive pair ($`\eta = 1, \mathrm{sign} = +1`$, $`M_f M_g = 0.1971305088`$) gives scaled `shape = 0.02525162445`, `rate = 0.07747380718` while inverted pair ($`\eta = 1.6, \mathrm{sign} = -1`$, $`M_f M_g = -0.09462156094`$) reverses sign to `-0.01212064099` and `-0.03718707212`. Audit maxima (`packet_474/raw/data.json`): `shape` $`\le 7.498 \times 10^{-4}`$, `shape_quad` $`\le 4.175 \times 10^{-14}`$, `rate` $`\le 5.298 \times 10^{-4}`$, `rate_quad` $`\le 1.225 \times 10^{-13}`$.*

| Order | $`\eta`$ | Sign | $`\delta`$ | Mass $`M_f M_g`$ | Scaled `shape` | Scaled `rate` | Rel. `errS` | Rel. `errV` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `96` | `1` | `1` | `0.125` | `0.1971305088` | `0.02642074806` | `0.07456498488` | `0.04708345488` | `0.03805573384` |
| `96` | `1` | `1` | `0.0625` | `0.1971305088` | `0.02553413798` | `0.07683895779` | `0.01194611712` | `0.008719776633` |
| `96` | `1` | `1` | `0.03125` | `0.1971305088` | `0.02530831959` | `0.07734967619` | `0.002996684785` | `0.002131126063` |
| `96` | `1` | `1` | `0.015625` | `0.1971305088` | `0.02525162445` | `0.07747380718` | `0.0007497936176` | `0.0005297431447` |
| `96` | `1.6` | `-1` | `0.125` | `-0.09462156094` | `-0.0126819041` | `-0.03579740956` | `0.04709090413` | `0.03787763229` |
| `96` | `1.6` | `-1` | `0.0625` | `-0.09462156094` | `-0.01225625072` | `-0.03688352686` | `0.01194651433` | `0.008686197542` |
| `96` | `1.6` | `-1` | `0.03125` | `-0.09462156094` | `-0.01214785462` | `-0.03712770726` | `0.002996708567` | `0.002123392413` |
| `96` | `1.6` | `-1` | `0.015625` | `-0.09462156094` | `-0.01212064099` | `-0.03718707212` | `0.0007497950871` | `0.0005278506933` |
| `192` | `1` | `1` | `0.125` | `0.1971305088` | `0.02642074806` | `0.07456498488` | `0.04708345487` | `0.03805573384` |
| `192` | `1` | `1` | `0.0625` | `0.1971305088` | `0.02553413798` | `0.07683895779` | `0.01194611711` | `0.008719776635` |
| `192` | `1` | `1` | `0.03125` | `0.1971305088` | `0.02530831959` | `0.07734967619` | `0.002996684784` | `0.002131126064` |
| `192` | `1` | `1` | `0.015625` | `0.1971305088` | `0.02525162445` | `0.07747380718` | `0.0007497936161` | `0.0005297431462` |
| `192` | `1.6` | `-1` | `0.125` | `-0.09462156094` | `-0.0126819041` | `-0.03579740956` | `0.04709090413` | `0.03787763229` |
| `192` | `1.6` | `-1` | `0.0625` | `-0.09462156094` | `-0.01225625072` | `-0.03688352686` | `0.01194651433` | `0.008686197543` |
| `192` | `1.6` | `-1` | `0.03125` | `-0.09462156094` | `-0.01214785462` | `-0.03712770726` | `0.002996708567` | `0.002123392414` |
| `192` | `1.6` | `-1` | `0.015625` | `-0.09462156094` | `-0.01212064099` | `-0.03718707212` | `0.0007497950863` | `0.000527850694` |

---

<a id="p475"></a>
## 7. Package 475: Uniform Short-Wake Persistence, Forced Partial Repayment on Short Periodic Axes, and Leading-Order Orientation Neutrality

### 7.1 Tier I — Exact Continuum Theorems (Package 475 `LOCAL.md`, `TRAIN.md`, `RETURN.md`, `PHASE.md`, `REJECTED.md`)

**Theorem 7.1 (Uniform Bessel-Kernel Short-Wake Persistence on the Closed Tube; `LOCAL.md`).**
On the closed $`\lvert H\rvert = 1`$ tube of §6, representing the retarded wake via the exact spectral Bessel kernel $`b = \frac{1}{2}\int FG\,J_0\bigl(\sqrt{\mathcal{A}}\sqrt{(t-t')^2 - z'^2}\bigr)\mathcal{A}U\,dt'dz'`$ (without truncating a time-power series) proves the existence of $`T_0 > 0`$ **independent of $`\delta`$** such that for all $`2\delta \le T \le T_0`$,

```math
S_{12}(d + T) = \delta^4\left[\frac{16}{125}M_f M_g + O(T^2)\right], \qquad \dot S_{12}(d + T) = \delta^4 T\left[\frac{3072}{15625}M_f M_g + O(T^2)\right],
```

extending the sign-preserving delayed strain of Theorem 6.2 across arbitrarily many pulse widths $`\delta`$ inside the static cone (matching the leading coefficient $`\frac{6144}{15625}\delta^5 M_f M_g`$ at $`T = 2\delta`$; the full loop circumference is not spanned).

**Theorem 7.2 (Forced Partial Work Repayment on Short Periodic Axes and Leading-Order Phase/Orientation Neutrality; `TRAIN.md`, `RETURN.md`, `PHASE.md`, `REJECTED.md`).**
Consider a separate geometry: an open transverse plane with static degree-1 background $`m(w) = w`$ and periodic axial coordinate $`z`$ of period $`2h`$, launched at $`t = -h/2`$ with data and velocities from two separated counterpropagating shifts $`m(\zeta - \varepsilon C)`$, $`C = h e^{i\alpha_1} f(U/h) + h e^{i\alpha_2} g(V/h)`$ ($`U = t - z, V = t + z`$, real smooth profiles of period two supported in each reference cell on $`(-a, a), a < 1/2`$, $`M_f, M_g \neq 0`$).
1. *Exact positive work decomposition and multi-encounter shape reserve:* Projecting $`(N_t, N_z)`$ slicewise onto $`\mathrm{span}\{N_x, N_y\}`$ in the transverse inner product $`\int u\cdot Qv\,dx\,dy`$ (coefficients constant across each section) splits the conserved excess work $`E_{\mathrm{ex}} = \int(e - J) = 4\pi\varepsilon^2 h\int(f'^2 + g'^2)`$ into two nonnegative pieces $`E_{\mathrm{ex}} = E_{\mathrm{shift}} + E_{\mathrm{shape}}`$ ($`E_{\mathrm{shape}}(-h/2) = 0`$), so any reduction of $`E_{\mathrm{shape}}`$ between inter-encounter slices $`t_N = (N - 1/2)h`$ is a genuine work repayment into $`E_{\mathrm{shift}}`$. Here $`E_{\mathrm{shift}}`$ is half the axial integral of the two squared projection norms. The remainder includes half the integrated defect $`H`$ of §5 in addition to the orthogonal components. Using the continuous radial spectral measure $`d\mu(q) = \lvert I(q)\rvert^2 q\,dq`$ ($`I(q) = -q + o(q)`$ as $`q \downarrow 0`$, Paper LXXXI Package `302`) and setting $`\omega_n = \sqrt{(\pi n/h)^2 + q^2}`$ and $`b_n^\pm = (h\omega_n \pm \pi n)/2`$, the leading $`O(\varepsilon^4)`$ shape work $`E_{\mathrm{shape}}(t_N) = \varepsilon^4 W_N + o_{h,N}(\varepsilon^4)`$ satisfies
```math
W_N = \frac{\pi h^7}{32}\sum_{n\in\mathbb{Z}}\int_0^\infty q^4\lvert\widehat f(b_n^+)\widehat g(b_n^-)\rvert^2\left\lvert\sum_{j=0}^{N-1} e^{ij\theta_n}\right\rvert^2 d\mu(q) > 0, \qquad \theta_n = h\omega_n - \pi\lvert n\rvert,
```
with $`W_N/W_1 \to N^2`$ as $`h \downarrow 0`$ for every fixed $`N`$ (demonstrating coherent wake memory $`\mathcal{C} = (W_2 - 2W_1)/(2W_1) \to 1`$).
2. *Mandatory overshoot and partial repayment:* Setting $`c_n = \lvert\widehat f(\pi n)M_g\rvert^2`$ for $`n > 0`$ and $`c_n = \lvert M_f\widehat g(\pi\lvert n\rvert)\rvert^2`$ for $`n < 0`$, in the sequential limit $`\varepsilon \to 0`$ first (at fixed $`h, N`$), then $`h \downarrow 0`$ with $`N h^2 \to \tau > 0`$, both the level and one-step increment converge:
```math
\frac{W_N}{h^3} \to F(\tau) = \frac{\pi}{16}\sum_{n\neq 0}(2\pi n)^2 c_n\int_0^\infty (1 - \cos(\tau\nu_n))\,d\mu(q), \qquad \frac{W_{N+1} - W_N}{h^5} \to F'(\tau), \qquad \nu_n = \frac{q^2}{2\pi\lvert n\rvert},
```
where $`0 < F(\tau) < 2 F_\infty`$ and $`F_\infty < \infty`$. Because $`\int_0^\infty q^{-2}\,d\mu < \infty`$, the Laplace transform $`\int_0^\infty e^{-\eta\tau}(F_\infty - F(\tau))\,d\tau \to 0`$ as $`\eta \downarrow 0`$ **forces** $`F(\tau)`$ to exceed $`F_\infty`$ and subsequently decrease on an open interval $`F'(\tau) < 0`$, guaranteeing strict partial repayment $`(F(\tau_1) - F(\tau_2))/F(\tau_1) > 0`$ of accumulated shape reserve back into shift work (divided equally at this order for $`f=g`$, order $`O(\varepsilon^2 h^2)`$ of initial excess work, incomplete for fixed $`h,N`$ at sufficiently small nonzero amplitude since $`W_N > 0`$).
3. *Leading-order phase/orientation neutrality and fixed-$`h`$ growth:* Encounter position shifts are trivial spacetime translations; relative transverse orientation $`\alpha_1 - \alpha_2`$ drops out of $`W_N`$ identically; and the cubic centre-of-section equation (Paper XCVIII Package `381`) yields $`\mathrm{Im}\{e^{-i\alpha_1}(C_{3,U} - A_2)\} = 0`$, showing zero accumulated restoring rotation after stripping the endpoint term $`A_2`$. Separately, at fixed $`h`$ with $`\widehat f(\pi)\widehat g(\pi) \neq 0`$ and $`I(2\pi/h) \neq 0`$, the $`n = 0`$ harmonic forces $`W_N \ge c(h)N \to \infty`$, ruling out any bounded periodic second variation at fixed $`h`$ and confirming non-commutativity of $`N \to \infty`$ at fixed $`h`$ versus $`N h^2 = \tau`$.

### 7.2 Tier II — Verified Numerical Certificates (Tables 20–25)

*Preserved survey-selection and edge-artifact record (`packet_475/CHOICE.md`, `packet_475/TEST.md`):* Time slices `45`, `55`, and `70` were selected after an initial survey of $`F(\tau)/F_\infty`$ (`0` to `120`) without claiming global extrema. At $`\tau = 100`$, the coarse $`R = 32`$ radial grid yields the wrong slope sign (`-0.003798049156` vs. `+0.001104354999` at $`R = 80`$) and is preserved transparently while excluded from trend conclusions. Likewise, the small zero-harmonic discrete increment `d0` at $`h = 1/16`$ flips sign between $`R = 64`$ (`-7.527893253e-05`) and $`R = 80`$ (`+4.561067506e-05`), whereas repayment holds cleanly both with and without $`n = 0`$.

**Table 20 (Package 475 — Uniform Short-Wake Bessel-Kernel Verification at Fixed Delays $`T \in \{1/8, 1/16, 1/32\}`$ (`local`)).**
*At fixed $`T = 1/8`$ and $`n = 512`$, shrinking $`\delta`$ from `1/16` to `1/64` (delay equal to `8` half-widths) holds scaled `shape` at `0.02553408283` to `0.0255341814` and scaled `rate` at `0.03841908864` to `0.03843210805`. Audit maxima (`packet_475/raw/data.json`): `local_refine` $`\le 3.084 \times 10^{-5}`$, `local_small` $`\le 7.478 \times 10^{-4}`$.*

| Grid $`n`$ | Delay $`T`$ | $`\delta`$ | Scaled `shape` | Scaled `rate` | Rel. `errS` | Rel. `errV` |
|---:|---:|---:|---:|---:|---:|---:|
| `128` | `0.125` | `0.0625` | `0.02553324719` | `0.03841303017` | `0.01191081365` | `0.008886164091` |
| `128` | `0.125` | `0.03125` | `0.02553332635` | `0.03842344939` | `0.01191395096` | `0.008617332612` |
| `128` | `0.125` | `0.015625` | `0.02553334575` | `0.03842604691` | `0.01191471965` | `0.008550312543` |
| `128` | `0.0625` | `0.015625` | `0.02530747146` | `0.03867075022` | `0.002963071742` | `0.002236599958` |
| `128` | `0.03125` | `0.015625` | `0.02525078108` | `0.03873040291` | `0.0007163696362` | `0.0006974708842` |
| `256` | `0.125` | `0.0625` | `0.02553391694` | `0.03841790763` | `0.01193735657` | `0.008760318302` |
| `256` | `0.125` | `0.03125` | `0.02553399611` | `0.03842832849` | `0.01194049429` | `0.008491444302` |
| `256` | `0.125` | `0.015625` | `0.02553401551` | `0.03843092646` | `0.01194126308` | `0.008424412828` |
| `256` | `0.0625` | `0.015625` | `0.02530811254` | `0.03867565852` | `0.002988478595` | `0.002109958379` |
| `256` | `0.03125` | `0.015625` | `0.02525141497` | `0.03873531753` | `0.0007414913327` | `0.0005706663545` |
| `512` | `0.125` | `0.0625` | `0.02553408283` | `0.03841908864` | `0.01194393085` | `0.008729846429` |
| `512` | `0.125` | `0.03125` | `0.025534162` | `0.03842951004` | `0.01194706868` | `0.008460958631` |
| `512` | `0.125` | `0.015625` | `0.0255341814` | `0.03843210805` | `0.0119478375` | `0.00839392614` |
| `512` | `0.0625` | `0.015625` | `0.02530827148` | `0.0386768491` | `0.002994777676` | `0.002079239641` |
| `512` | `0.03125` | `0.015625` | `0.02525157217` | `0.03873651195` | `0.0007477212442` | `0.0005398484947` |

**Table 21 (Package 475 — Two-Encounter Single-Oscillator Phase Interference and Orientation Invariance (`oscillator`)).**
*Direct light-cone diamond integration across three orientation pairs $`(\alpha_1, \alpha_2)`$ at $`h = 0.41`$ matches the spectral formula identically (`ratio < 4`). Audit maximum (`packet_475/raw/data.json`): `oscillator` $`\le 3.413 \times 10^{-14}`$.*

| Axial $`n`$ | Spectral $`q`$ | 2-Contact `ratio` | Max `err` |
|---:|---:|---:|---:|
| `0` | `2` | `3.364442415` | `2.048611224e-14` |
| `1` | `1.3` | `3.997984921` | `2.450737384e-14` |
| `-1` | `4` | `3.84032256` | `2.265001096e-14` |
| `2` | `2.1` | `3.996553177` | `3.412116947e-14` |

**Table 22 (Package 475 — Radial Spectral Measure Quadrature Convergence Across $`R = 32, 64, 80`$ (`grids`)).**
*Compared against direct semi-infinite norms `ref0 = 0.9432128206` and `ref4 = 2.123438603`, the finest grid (`R = 80, N = 2000, cut = 11, m = 48`) gives $`F_\infty = 0.04784962681`$ and repayment fraction `0.2051365563`. Audit maxima (`packet_475/raw/data.json`): `measure` $`\le 4.129 \times 10^{-7}`$, `AS` $`\le 1.392 \times 10^{-3}`$.*

| Radius $`R`$ | Intervals $`N`$ | Cutoff | Harmonics $`m`$ | Limit $`F_\infty`$ | Norm `norm` | $`\lVert AS\rVert^2`$ `four` | Repayment `share` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `32` | `400` | `9` | `24` | `0.04778703953` | `1.625023585e-05` | `0.005419591711` | `0.2055895439` |
| `64` | `1280` | `10` | `32` | `0.04783624766` | `1.008946474e-06` | `0.002170912898` | `0.205223201` |
| `80` | `2000` | `11` | `48` | `0.04784962681` | `4.12884731e-07` | `0.001391654643` | `0.2051365563` |

**Table 23 (Package 475 — One-at-a-Time Parameter Sensitivity Controls on $`F(45)`$, $`F(70)`$, $`F'(55)`$, and Repayment `share` (`controls`)).**
*Varying $`R, N, \mathrm{cut}, m`$ individually keeps the repayment fraction in `[0.2051360002, 0.2052098572]`. Audit maxima (`packet_475/raw/data.json`): `share_spread` $`\le 7.386 \times 10^{-5}`$, `consistency` `0` (exact).*

| Radius $`R`$ | Intervals $`N`$ | Cutoff | Harmonics $`m`$ | Limit $`F_\infty`$ | $`F(45)/F_\infty`$ | $`F(70)/F_\infty`$ | $`F^{\prime}(55)/F_\infty`$ | Repayment `share` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `64` | `1280` | `10` | `48` | `0.04784959829` | `1.201143544` | `0.9546575209` | `-0.01568757645` | `0.2052094639` |
| `80` | `1600` | `10` | `48` | `0.04784962696` | `1.201142682` | `0.9546563637` | `-0.01568742258` | `0.2052098572` |
| `80` | `2000` | `10` | `48` | `0.0478496268` | `1.201097169` | `0.9547082316` | `-0.01568664555` | `0.2051365563` |
| `80` | `2000` | `11` | `48` | `0.04784962681` | `1.201097169` | `0.9547082316` | `-0.01568664561` | `0.2051365563` |
| `80` | `2000` | `11` | `64` | `0.04785068384` | `1.201071072` | `0.9546881564` | `-0.01568627672` | `0.2051360002` |

**Table 24 (Package 475 — Finite-Period Many-Encounter Sums vs. Sequential Limit Across $`h = 1/2 \dots 1/16`$ (`samples`)).**
*At $`R = 80, h = 0.0625`$ ($`N = 11520 \to 17920`$ encounters in the second-order formula), $`W_2/W_1 = 3.995975171`$ (`3.759919664` at $`h = 0.5`$), $`F_{45} = 1.201115896`$, $`F_{70} = 0.9547331061`$, `slope = -0.01563922829`, and `share = 0.2051282404` (noting grid-sensitive zero-harmonic `d0` `-7.527893253e-05` at $`R = 64`$ vs. `+4.561067506e-05` at $`R = 80`$). Audit maxima (`packet_475/raw/data.json`): `pair_gap` $`\le 4.025 \times 10^{-3}`$, `to_limit` $`\le 4.742 \times 10^{-5}`$.*

| $`R`$ | $`h`$ | $`W_2/W_1`$ | $`F_{45}`$ | $`F_{70}`$ | Diff. `slope` | Repayment `share` | $`Z_{45}`$ | $`Z_{70}`$ | Zero-Harm. `d0` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `64` | `0.5` | `3.760214156` | `1.20264392` | `0.9565622857` | `-0.01556898519` | `0.2046172021` | `0.001200239465` | `0.00108444577` | `2.34850174e-10` |
| `64` | `0.25` | `3.936780908` | `1.201757771` | `0.9554714511` | `-0.01566328177` | `0.2049384042` | `0.0002947191305` | `0.0004501670584` | `-4.474792565e-07` |
| `64` | `0.125` | `3.983978214` | `1.201539287` | `0.954986013` | `-0.01587202114` | `0.205197846` | `7.276728517e-05` | `5.805282712e-05` | `-0.0001871288334` |
| `64` | `0.0625` | `3.995980783` | `1.201492366` | `0.9549251269` | `-0.01576590101` | `0.2052174827` | `2.510924637e-05` | `1.952824716e-05` | `-7.527893253e-05` |
| `80` | `0.5` | `3.759919664` | `1.202278583` | `0.9564853689` | `-0.01556349138` | `0.2044394849` | `0.001200247079` | `0.001200129901` | `1.657600064e-08` |
| `80` | `0.25` | `3.936695288` | `1.201306017` | `0.9551225782` | `-0.01564441144` | `0.2049298308` | `0.0002119518923` | `0.0002924967158` | `1.292592865e-05` |
| `80` | `0.125` | `3.983955978` | `1.201184557` | `0.9548043508` | `-0.01567932686` | `0.2051143638` | `8.803218648e-05` | `6.715285031e-05` | `2.084310377e-07` |
| `80` | `0.0625` | `3.995975171` | `1.201115896` | `0.9547331061` | `-0.01563922829` | `0.2051282404` | `1.888233649e-05` | `1.772403679e-05` | `4.561067506e-05` |

**Table 25 (Package 475 — Limiting Normalized Shape-Work Curve $`F(\tau)/F_\infty`$ and Slope $`F'(\tau)/F_\infty`$ Across $`R = 32, 64, 80`$ (`curves`)).**
*On $`R = 80`$, $`F(\tau)/F_\infty`$ climbs to `1.201185069` at $`\tau = 45.5`$, descends through `1.11194521` (slope `-0.01568664561`) at $`\tau = 55`$ to `0.9547082316` at $`\tau = 70`$, and rises again through `0.9989680173` at $`\tau = 80`$ (coarse $`R = 32`$ edge-artifact slope `-0.003798049156` at $`\tau = 100`$ vs. `+0.001104354999` at $`R = 80`$ preserved transparently). Audit maximum (`packet_475/raw/data.json`, $`\tau \le 80`$): `curve` $`\le 4.528 \times 10^{-4}`$.*

| Radius $`R`$ | Slow Time $`\tau`$ | Norm. $`F(\tau)/F_\infty`$ | Slope $`F^{\prime}(\tau)/F_\infty`$ |
|---:|---:|---:|---:|
| `32` | `0` | `0` | `0` |
| `32` | `10` | `0.4582807718` | `0.06063064989` |
| `32` | `20` | `0.9182958925` | `0.02567736339` |
| `32` | `30` | `1.063412765` | `0.01031362557` |
| `32` | `40` | `1.17525638` | `0.009420966391` |
| `32` | `45` | `1.202839104` | `0.000792097089` |
| `32` | `45.5` | `1.202973083` | `-0.0002504512472` |
| `32` | `50` | `1.180149553` | `-0.009629225206` |
| `32` | `55` | `1.114219211` | `-0.01572918482` |
| `32` | `60` | `1.035112852` | `-0.01444823554` |
| `32` | `65` | `0.9769844877` | `-0.008262793608` |
| `32` | `70` | `0.9555479609` | `-0.0007912283145` |
| `32` | `75` | `0.968295813` | `0.005127098536` |
| `32` | `80` | `0.9990518176` | `0.007186109725` |
| `32` | `100` | `1.09002741` | `-0.003798049156` |
| `64` | `0` | `0` | `0` |
| `64` | `10` | `0.4581483869` | `0.06057894998` |
| `64` | `20` | `0.9175497468` | `0.02565520031` |
| `64` | `30` | `1.062591461` | `0.010322083` |
| `64` | `40` | `1.174234215` | `0.009370580958` |
| `64` | `45` | `1.201467473` | `0.0007247555791` |
| `64` | `45.5` | `1.201563816` | `-0.0003417854933` |
| `64` | `50` | `1.178512044` | `-0.009649924464` |
| `64` | `55` | `1.112397931` | `-0.01569250687` |
| `64` | `60` | `1.033780894` | `-0.01458534281` |
| `64` | `65` | `0.9756694719` | `-0.008084961944` |
| `64` | `70` | `0.9548984723` | `-0.0003758556075` |
| `64` | `75` | `0.9679000269` | `0.005013517975` |
| `64` | `80` | `0.9991095026` | `0.00692373192` |
| `64` | `100` | `1.086719084` | `0.001115294892` |
| `80` | `0` | `0` | `0` |
| `80` | `10` | `0.4580979413` | `0.06056431507` |
| `80` | `20` | `0.9173384855` | `0.02564880791` |
| `80` | `30` | `1.06235557` | `0.01032224604` |
| `80` | `40` | `1.173945648` | `0.009357057069` |
| `80` | `45` | `1.201097169` | `0.0007076531428` |
| `80` | `45.5` | `1.201185069` | `-0.0003585829393` |
| `80` | `50` | `1.178070201` | `-0.009659227691` |
| `80` | `55` | `1.11194521` | `-0.01568664561` |
| `80` | `60` | `1.033392484` | `-0.01456776965` |
| `80` | `65` | `0.9753845432` | `-0.00806327078` |
| `80` | `70` | `0.9547082316` | `-0.0003603626513` |
| `80` | `75` | `0.9677582714` | `0.005018082699` |
| `80` | `80` | `0.9989680173` | `0.006915544675` |
| `80` | `100` | `1.086460126` | `0.001104354999` |

---

<a id="p476"></a>
## 8. Package 476: Linked-Fibre Turnaround Obstructions and High-Frequency Cross-Colour Orbital Return on Compact Hopf Cores

### 8.1 Tier I — Exact Continuum Theorems (Package 476 `PATH.md`, `FOLD.md`, `CORE.md`, `WAVE.md`, `REJECTED.md`)

**Theorem 8.1 (Straightness of Constant-Colour Null Rays and Linked-Fibre Turnaround Obstruction; `PATH.md`, `FOLD.md`).**
1. *Straight constant-colour rays:* Along any principal-metric null geodesic $`X(l)`$ ($`g = \eta + dN^\top dN`$), $`\ddot X^\mu = -\partial^\mu N\cdot\nabla_l\dot N`$ and $`\eta(\dot X, \dot X) + \lvert\dot N\rvert^2 = 0`$. Whenever $`N`$ is constant along the ray, $`\ddot X^\mu \equiv 0`$ — the ray is a **straight spatial line**, even if the colour fibre itself moves, so two rays launched in distinct directions from a common point can never re-encounter while holding constant colour (for re-encounter at time $`T`$ after launch along the two null directions of a regular fibre, allowing colour change, $`2 c_0 T \le C_+\int_+\lvert dN\rvert + C_-\int_-\lvert dN\rvert`$). Here the affine parameters start with $`\dot t=1`$, the spatial launch velocities are $`V\pm c_0 b`$ with unit tangent $`b`$, normal velocity $`V`$ and $`c_0=\sqrt{1-\lvert V\rvert^2}>0`$. For $`B_\pm X=b\cdot x\mp c_0 t`$, set $`K_\pm=B_{\pm\mu}\partial^\mu N`$ and $`C_\pm=\sup_{0\le l\le l_\pm}(\lvert K_\pm\rvert+(l_\pm-l)\lvert\nabla_l K_\pm\rvert)`$ up to the meeting parameters $`l_\pm`$.
2. *Linked-fibre fold obstruction before single-colour re-encounter:* Allowing arbitrary principal-cone transport along a closed regular fibre $`Y(t, s)`$ in orthogonal coordinates ($`Y_t = V \perp Y_s`$, $`g = 1 - \lvert V\rvert^2 > 0`$, $`m = \lvert Y_s\rvert/\sqrt{g}`$, $`m(0, s) = 1`$, $`U=Y_s/m,\ \ell = \oint_{t=0} dl/\sqrt{g}`$, $`\partial_t(mV) - \partial_s U = mF`$, $`m_t = m V\cdot F`$), integrating over opposite null characteristic triangles from $`[a, b]`$ yields exact apex formulas
```math
2 t_\Delta = b - a + \int_\Delta m V\cdot F\,dt\,ds, \qquad 2 Y_\Delta = Y_0(a) + Y_0(b) + \int_a^b V_0\,ds + \int_\Delta m F\,dt\,ds.
```
Assume regularity and $`g>0`$ throughout. If the fibre stays regular to $`T = 3\ell/8`$ with $`J = \int_0^T\oint m\lvert F\rvert\,dt\,ds < \ell/4`$, then at slice $`\ell/4`$ the apex loop is within $`D_0 + J`$ of the double-covered midpoint curve $`Z(a) = \frac{1}{2}(Y_0(a) + Y_0(a + \ell/2)) + \frac{\ell}{4}\bar V_0`$ ($`D_0 = \frac{1}{2}\sup_a\lvert\int_a^{a+\ell/2}(V_0 - \bar V_0)\,ds\rvert`$). Consequently, any companion closed fibre oddly linked with $`Y`$ must satisfy $`\mathrm{dist}(Y, \text{neighbor}) \le D_0 + J`$. For small rest-start cores with $`\ell\asymp r`$, assume bounded derivatives through order two in $`x/r,t/r`$, both scaled spatial singular values and $`g`$ bounded away from zero on the fibre, and a uniform scaled gradient bound in a tube of radius comparable to $`r`$. For two fixed distinct oddly linked colours this gives $`D_0 = 0, J = O(r^3)`$ versus fibre separation $`\ge c_1 r`$. For sufficiently small $`r`$ the contradiction forces a regime breakdown (scale/rank/velocity/force change, not necessarily singularity) strictly **before** any single-colour re-encounter, since a full initial period requires $`2t_\Delta\ge\ell-J`$ for a meeting by the horizon.

**Theorem 8.2 (Radially Confining Cross-Colour Circle, Compact $`\lvert H\rvert = 1`$ Realization, and High-Frequency Orbital Return; `CORE.md`, `WAVE.md`, `REJECTED.md`).**
1. *Stable cross-colour orbit on compact Hopf data:* On the exact static column $`w = (x+iy)/R`$ ($`d = 4R^2/(R^2 + \rho^2)^2`$), the principal-metric azimuthal factor $`F(\rho) = (1 + d)\rho^2 = R^2 s + 4s/(1+s)^2`$ ($`s = \rho^2/R^2`$) has a unique radially confining strict local maximum $`s_* \in (1, 2)`$ ($`F''(\rho_*) < 0`$) precisely for $`0 < R^2 < 4/27`$, parametrized by $`\nu = (s_* - 1)/(s_* + 1) \in (0, 1/3)`$:
```math
R^2 = \nu(1 - \nu)^2, \qquad \rho_*^2 = \nu(1 - \nu^2), \qquad d_* = \frac{1}{\nu}, \qquad c = F_*^{-1/2} = \bigl[(1 + \nu)(1 - \nu^2)\bigr]^{-1/2}.
```
The circle runs **transversely across neighbouring colours** at angular speed $`\pm c`$. For every preselected finite horizon $`T > 0`$, the smooth compactified initial datum $`w = e^{i\phi} a/b`$ at rest ($`a = (\rho/R)\chi(\rho/L)\sigma(z/L)`$, $`L = L(T)`$ chosen large after $`T`$) uses the following cutoffs. With $`u=\rho/L,v=z/L`$, take smooth nonnegative $`\chi,\sigma`$ equal to one up to $`u=5/2,\lvert v\rvert=1`$ respectively, then decreasing to zero at $`4,3`$ respectively, with $`\sigma`$ even and $`u\chi(u)`$ single-peaked. Set $`b_0=2-u-i\beta(u)v`$, where $`\beta`$ rises smoothly from zero to one on $`[1,3/2]`$, and $`b=b_0 g(\lvert b_0\rvert^2)`$ with smooth positive $`g(x)=x^{-1/2}`$ for $`x\ge1/16`$, extended boundedly near zero. This datum has exact linking $`\lvert H\rvert = 1`$, matches the static column identically on $`\rho \le L, \lvert z\rvert \le L`$, and evolves smoothly through $`T`$ by uniform local proximity to static columns (while setting $`b \equiv 1`$ gives $`H = 0`$ with the **identical** evolution on the probe cone, proving linking is not the cause of return).
2. *Linearized operator, polarization rotation, and exact corrected oscillator shift:* For complex tangent variation $`q`$ ($`D=\nabla_x+i\nabla_y`$, quadratic coefficient of excess work $`e-J`$ with density $`\mathcal{E} = \frac{1}{2}(\lvert q_t\rvert^2 + \lvert q_z\rvert^2 + a\lvert Dq\rvert^2)`$, $`a = (1+d)^{-1}`$, azimuthal coefficient $`b = a/\rho^2 = 1/F`$, and frame connection $`\omega = \rho d'/(2d)`$),
```math
D^* a D = -\rho^{-1}\partial_\rho(\rho a\partial_\rho) - b(\partial_\phi + i A)^2 + V_0, \qquad A = \omega + \frac{\rho a'}{2a}, \qquad V_0=(a\omega)^\prime/\rho+b(\omega^2-A^2),\qquad A_* = -\frac{1}{d_*} = -\nu, \qquad B = \frac{\beta}{c} = \frac{1}{2}\sqrt{1 - 3\nu}.
```
Omitting the $`\rho a'/(2a)`$ gradient term replaces $`A_* = -\nu`$ by the frame connection $`\omega_* = -1 - \nu`$ (an $`O(1)`$ error). With smooth annular cutoff $`\chi=1`$ near the orbit and nonzero real smooth $`H(z,\theta)`$ compact in $`z`$ and supported in $`\lvert\theta\rvert<\eta<\pi/4`$, the stationary initial perturbation $`2 m^{-3/4}\chi G H\cos(m\phi)`$ ($`G(y) = e^{-\gamma y^2/2}`$, $`y = \sqrt{m}(\rho - \rho_*)`$, $`\gamma = \sqrt{b_*''/(2a_*)}`$) splits into two counter-orbiting Gaussian packets $`q_\sigma=m^{-3/4}\chi G H(z,\theta_\sigma)e^{-i\sigma c A_*t}\cos(m\theta_\sigma-\sigma\beta t)`$ with $`\theta_\sigma=\phi-\sigma ct,\ \sigma=\pm1`$ obeying the estimate $`\lVert q_{\mathrm{exact}} - q_+ - q_-\rVert_{\mathcal{E}} \le C t m^{-1/2}`$. At $`t_j = j\pi/c`$, for each fixed $`j`$, arbitrarily close to `100%` of the probe work above oriented area re-assembles inside the common window at $`\phi = j\pi`$ (asymptotically empty when both packet supports are disjoint from it), with limiting kinetic-energy share
```math
\lim_{m\to\infty} K_j = \frac{1}{2}\bigl[1 - \cos(2\pi j\nu)\cos(2\pi j B)\bigr].
```
3. *Distinguished double-stop at $`\nu = 1/4`$:* The harmonic frequency shifts $`B \pm A_*`$ have one vanishing member when $`4\nu^2 + 3\nu - 1 = 0`$, uniquely inside $`(0, 1/3)`$ at $`\nu = 1/4`$ ($`R^2 = 9/64`$, $`\rho_* = \sqrt{15}/8`$, $`A_* = -1/4`$, $`B = 1/4`$). At $`j = 2`$ (one full orbit), velocity vanishes in the energy-norm limit ($`K_2 \to 0`$) with orthogonal polarization and quarter-period carrier shift $`i\sin(m\phi)`$ (asymptotically orthonormal template projections tending to `(0, 1)`); at $`j = 4`$ (two full orbits), the initial pattern $`\cos(m\phi)`$ returns in the energy-norm limit (projections tending to `(1, 0)`). Order of limits: $`L`$ chosen for $`T`$, then a sufficiently large $`m`$ for the target accuracy, then at fixed $`T,m`$ perturbation amplitude $`\varepsilon \to 0`$ **last**.

### 8.2 Tier II — Verified Numerical Certificates (Tables 26–29)

*Preserved refutation and diagnostic correction record (`packet_476/TEST.md`):*
1. *Refuted frequency prediction and exact correction:* The initial pre-computation derivation (`e1a192521`) retained an extraneous divisor $`F_* = (1+\nu)(1-\nu^2)`$ inside the square root for $`\beta/c`$, predicting $`\beta/c = 2/\sqrt{75}`$ at $`\nu = 1/4`$ and $`11/56`$ at $`\nu = 3/11`$ (which had predicted a commensurate stop at $`j = 1232`$). Independent radial-operator and Rayleigh-quotient checks (`m = 65536`: $`B = 0.2500029806`$ at $`\nu = 1/4`$, `0.2132044646` at $`\nu = 3/11`$) refuted that simplification: $`b_*'' = -F_*''/F_*^2`$ cancels $`c^4 = 1/F_*^2`$ identically, yielding $`B = \frac{1}{2}\sqrt{1 - 3\nu}`$. Thus the old $`j = 1232`$ stop at $`\nu = 3/11`$ is **refuted** ($`B = 1/\sqrt{22}`$ is irrational, limiting $`K_{1232} = 0.7591499565`$), while $`\nu = 1/4`$ becomes the exact commensurate double-stop.
2. *Triangle script fix:* The initial numerical check of the circle-triangle identity omitted a factor $`R`$ in $`R/m`$; restoring $`Y_s = R e_\phi`$ dropped `time` and `position` residuals below $`1.946 \times 10^{-14}`$ and $`4.219 \times 10^{-15}`$ without changing any continuum identity.

**Table 26 (Package 476 — Kinematic Circle-Triangle Apex Time and Position Identities (`triangle`)).**
*Evaluated on $`R(t) = 1 + u t^2/2`$ across $`u \in \{-0.15, 0, +0.15\}`$ and arc widths `1.7` and $`\pi`$. Audit maxima (`packet_476/raw/data.json`): `time` $`\le 1.946 \times 10^{-14}`$, `position` $`\le 4.219 \times 10^{-15}`$.*

| $`u`$ | Width | Apex `top` | Flow Int. | Force Int. | Diameter `diam` |
|---:|---:|---:|---:|---:|---:|
| `-0.15` | `1.7` | `0.8371305885` | `-0.02573882309` | `0.5749155649` | `1.894881857` |
| `-0.15` | `3.141592654` | `1.492245636` | `-0.1571013823` | `1.665980444` | `1.665980444` |
| `0` | `1.7` | `0.85` | `0` | `0.6800337082` | `2` |
| `0` | `3.141592654` | `1.570796327` | `0` | `2` | `2` |
| `0.15` | `1.7` | `0.8682077065` | `0.0364154131` | `0.7931014015` | `2.113067693` |
| `0.15` | `3.141592654` | `1.695311192` | `0.24902973` | `2.431112006` | `2.431112006` |

**Table 27 (Package 476 — Stable Cross-Colour Orbital Circle Geometry at $`\nu \in \{1/6, 1/4, 3/11\}`$ (`geometry`)).**
*Confirms $`F'(\rho_*) = 0`$, $`F''(\rho_*) < 0`$, $`A_* = -\nu`$, and corrected $`B = \frac{1}{2}\sqrt{1 - 3\nu}`$ (`0.3535533906`, `0.25`, `0.2132007164`; at $`\nu = 1/4`$: $`R^2 = 0.140625`$, $`\rho_* = 0.4841229183`$, $`c = 0.9237604307`$). Audit maxima (`packet_476/raw/data.json`): `slope` $`\le 8.882 \times 10^{-16}`$, `orbit` $`\le 2.221 \times 10^{-16}`$, `rotation` $`\le 2.221 \times 10^{-16}`$, `oscillator` $`\le 4.164 \times 10^{-16}`$.*

| $`\nu`$ | $`R^2`$ | $`\rho_*`$ | $`F^{\prime}(\rho_*)`$ | $`F^{\prime\prime}(\rho_*)`$ | $`c`$ | $`\gamma`$ | $`A_*`$ | $`B = \beta/c`$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.1666666667` | `0.1157407407` | `0.4025382429` | `8.881784197e-16` | `-7` | `0.9389529557` | `4.363858992` | `-0.1666666667` | `0.3535533906` |
| `0.25` | `0.140625` | `0.4841229183` | `-8.881784197e-16` | `-2.5` | `0.9237604307` | `2.133333333` | `-0.25` | `0.25` |
| `0.2727272727` | `0.1442524418` | `0.5024358398` | `0` | `-1.696969697` | `0.9213316671` | `1.689108056` | `-0.2727272727` | `0.2132007164` |

**Table 28 (Package 476 — High-Frequency Radial Operator Residuals and Rayleigh Frequency Shifts (`tests`)).**
*Quadrupling $`m`$ (`1024 -> 4096 -> 16384 -> 65536`) halves normalized operator residuals within `0.001698` of `1/2`, and at $`m = 65536, n = 4096`$ Rayleigh half-difference/half-sum recover $`(A_*, B)`$ as `(-0.2500188344, 0.2500029806)` at $`\nu = 1/4`$ and `(-0.2727507026, 0.2132044646)` at $`\nu = 3/11`$ (frame-only $`\omega_* = -1 - \nu`$ fails by `> 0.99`). Audit maxima (`packet_476/raw/data.json`): `grid` $`\le 1.456 \times 10^{-11}`$, `by parts` $`\le 3.904 \times 10^{-16}`$, `rotation finite` $`\le 1.496 \times 10^{-3}`$, `shift finite` $`\le 2.420 \times 10^{-4}`$, `rate minus half` $`\le 1.698 \times 10^{-3}`$, `rotation at 65536` $`\le 2.343 \times 10^{-5}`$, `shift at 65536` $`\le 3.749 \times 10^{-6}`$.*

| $`\nu`$ | $`m`$ | Grid $`n`$ | Res. `+m` | Res. `-m` | Rayleigh $`A`$ | Rayleigh $`B`$ | IBP `+m` | IBP `-m` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.1666666667` | `1024` | `2048` | `0.09830294649` | `0.08810295603` | `-0.1672927419` | `0.3537639017` | `0` | `0` |
| `0.1666666667` | `1024` | `4096` | `0.09830294649` | `0.08810295603` | `-0.1672927419` | `0.3537639017` | `0` | `0` |
| `0.1666666667` | `4096` | `2048` | `0.04907426207` | `0.04397383878` | `-0.1668232831` | `0.353605966` | `0` | `0` |
| `0.1666666667` | `4096` | `4096` | `0.04907426207` | `0.04397383878` | `-0.1668232831` | `0.3536059659` | `2.518561491e-16` | `0` |
| `0.1666666667` | `16384` | `2048` | `0.02452752574` | `0.02197728331` | `-0.1667058269` | `0.3535665312` | `1.259280746e-16` | `0` |
| `0.1666666667` | `16384` | `4096` | `0.02452752574` | `0.02197728331` | `-0.1667058269` | `0.3535665312` | `1.259280746e-16` | `2.518561491e-16` |
| `0.1666666667` | `65536` | `2048` | `0.01226256363` | `0.01098743928` | `-0.1666764571` | `0.3535566755` | `0` | `2.518561491e-16` |
| `0.1666666667` | `65536` | `4096` | `0.01226256363` | `0.01098743928` | `-0.1666764571` | `0.3535566755` | `0` | `2.518561491e-16` |
| `0.25` | `1024` | `2048` | `0.1442147913` | `0.107979693` | `-0.2512027474` | `0.2501919647` | `0` | `0` |
| `0.25` | `1024` | `4096` | `0.1442147913` | `0.107979693` | `-0.2512027474` | `0.2501919647` | `0` | `2.602085214e-16` |
| `0.25` | `4096` | `2048` | `0.07203449085` | `0.05384300407` | `-0.2503011923` | `0.2500477602` | `1.301042607e-16` | `3.903127821e-16` |
| `0.25` | `4096` | `4096` | `0.07203449085` | `0.05384300407` | `-0.2503011923` | `0.2500477602` | `0` | `1.301042607e-16` |
| `0.25` | `16384` | `2048` | `0.03600832662` | `0.02690340728` | `-0.2500753297` | `0.2500119257` | `0` | `0` |
| `0.25` | `16384` | `4096` | `0.03600832662` | `0.02690340728` | `-0.2500753297` | `0.2500119257` | `3.903127821e-16` | `0` |
| `0.25` | `65536` | `2048` | `0.01800305444` | `0.01344944985` | `-0.2500188344` | `0.2500029806` | `0` | `0` |
| `0.25` | `65536` | `4096` | `0.01800305444` | `0.01344944985` | `-0.2500188344` | `0.2500029806` | `0` | `2.602085214e-16` |
| `0.2727272727` | `1024` | `2048` | `0.1746681477` | `0.1251831063` | `-0.2742224862` | `0.2134426331` | `0` | `0` |
| `0.2727272727` | `1024` | `4096` | `0.1746681477` | `0.1251831063` | `-0.2742224862` | `0.2134426331` | `1.307911121e-16` | `0` |
| `0.2727272727` | `4096` | `2048` | `0.08725912301` | `0.06237904419` | `-0.2731018949` | `0.2132608079` | `0` | `0` |
| `0.2727272727` | `4096` | `4096` | `0.08725912301` | `0.06237904419` | `-0.2731018949` | `0.2132608079` | `0` | `0` |
| `0.2727272727` | `16384` | `2048` | `0.04362056589` | `0.03116341916` | `-0.2728209796` | `0.2132157152` | `0` | `1.307911121e-16` |
| `0.2727272727` | `16384` | `4096` | `0.04362056589` | `0.03116341916` | `-0.2728209796` | `0.2132157152` | `0` | `1.307911121e-16` |
| `0.2727272727` | `65536` | `2048` | `0.02180916999` | `0.01557846095` | `-0.2727507027` | `0.2132044646` | `0` | `1.307911121e-16` |
| `0.2727272727` | `65536` | `4096` | `0.02180916999` | `0.01557846095` | `-0.2727507026` | `0.2132044646` | `2.615822243e-16` | `0` |

**Table 29 (Package 476 — Encounter Kinetic-Energy Share $`K_j`$ Across $`\nu \in \{1/6, 1/4, 3/11\}`$, $`m \in \{1024, 16384\}`$, and $`j \in \{1, 2, 4\}`$ (`kinetic`)).**
*At $`\nu = 1/4, m = 16384`$, $`K_1 = 0.5000152507`$ while both $`j = 2`$ and $`j = 4`$ attain zero-velocity stops (`6.769964506e-27` and `6.742593429e-27`). Audit maxima (`packet_476/raw/data.json`): `K at 1024` $`\le 2.545 \times 10^{-4}`$, `K at 16384` $`\le 1.603 \times 10^{-5}`$, `stop` $`\le 6.770 \times 10^{-27}`$.*

| $`\nu`$ | $`m`$ | Half-Turns $`j`$ | Kinetic Share $`K_j`$ |
|---:|---:|---:|---:|
| `0.1666666667` | `1024` | `1` | `0.6515345025` |
| `0.1666666667` | `1024` | `2` | `0.4332986334` |
| `0.1666666667` | `1024` | `4` | `0.2853725005` |
| `0.1666666667` | `16384` | `1` | `0.6514319664` |
| `0.1666666667` | `16384` | `2` | `0.4334276663` |
| `0.1666666667` | `16384` | `4` | `0.2854414274` |
| `0.25` | `1024` | `1` | `0.5002420542` |
| `0.25` | `1024` | `2` | `2.249450877e-29` |
| `0.25` | `1024` | `4` | `6.686436298e-29` |
| `0.25` | `16384` | `1` | `0.5000152507` |
| `0.25` | `16384` | `2` | `6.769964506e-27` |
| `0.25` | `16384` | `4` | `6.742593429e-27` |
| `0.2727272727` | `1024` | `1` | `0.516560981` |
| `0.2727272727` | `1024` | `2` | `0.07060775341` |
| `0.2727272727` | `1024` | `4` | `0.2466915628` |
| `0.2727272727` | `16384` | `1` | `0.5163226083` |
| `0.2727272727` | `16384` | `2` | `0.07063942079` |
| `0.2727272727` | `16384` | `4` | `0.2468003533` |

---

<a id="p477"></a>
## 9. Package 477: Mixed Cubic Orbital Phase Delay, Detuning Asymmetry, and Coherent Fourth-Radial-Mode Excitation

### 9.1 Tier I — Exact Continuum Theorems (Package 477 `SETUP.md`, `TRANSFER.md`, `ERROR.md`, `RESONANCE.md`, `REJECTED.md`)

On the Package `476` stable circle ($`0 < \nu < 1/3`$, $`A_* = -\nu`$, $`B = \frac{1}{2}\sqrt{1 - 3\nu}`$, half-turn $`\pi/c`$), parametrize perturbations by normal displacements $`u`$ of the static graph in $`\mathbb{R}^3 \times S^2`$. Use the orbit and frame of §8. Let $`G_n=G_0 H_n(\sqrt{\gamma}y)/\sqrt{2^n n!}`$ for the physicists’ Hermite polynomials and the Gaussian $`G_0=G`$ of §8. Launching two **already-separated** Hermite–Gaussian wavepackets at $`t_0 = -\pi/(2c)`$ with amplitudes $`\lambda_\pm`$ and $`m^{-3/2}`$ normalization,

```math
Z_{\sigma n} = m^{-3/2}\chi G_n(y) H(\theta_\sigma) h(z) p_\sigma(t)\exp\bigl\{i[m\theta_\sigma - \sigma(2n + 1)\beta t]\bigr\}, \qquad \theta_\sigma = \phi - \sigma c t, \qquad y = \sqrt{m}(r - r_*),
```

(nonzero real smooth envelopes $`h,H`$, $`h`$ compact in $`z`$, $`H`$ supported in $`\lvert\theta\rvert < \eta < \pi/4`$, $`p_\sigma(t)`$ a unit polarization rotating by $`-\sigma c A_* t`$), use $`\sum_\sigma\lambda_\sigma\mathrm{Re}\, Z_{\sigma0}`$ and its time derivative as initial data. Measure after $`M`$ encounters at $`t_f = (M - 1/2)\pi/c`$ the normalized Hermitian energy projection (conjugate-linear in the test, using §8 with $`q=u/\sqrt a`$ and $`L_m=(Z_{\sigma0},\mathrm{Re}\,Z_{\sigma0})_{E,t_0}`$) $`P_{\sigma n} = (Z_{\sigma n}, u)_{E, t_f}/L_m`$ and its mixed cubic Taylor coefficient $`C_{\sigma n} = [\lambda_\sigma \lambda_{-\sigma}^2] P_{\sigma n}`$ (extractable via six matched runs, taking amplitude derivatives **first** at fixed $`m, M`$, then $`m \to \infty`$ at fixed $`M`$).

**Theorem 9.1 (Quartic Mixed Cubic Transfer Limit and Suppression of Iterated Quadratics; `TRANSFER.md`, `ERROR.md`).**
1. *Suppression of iterated quadratic waves:* In normal graph coordinates, the cubic action has at most two derivatives, so the quadratic perturbation $`u_2`$ obeys $`\lVert u_2\rVert_{H^1} + \lVert\partial u_2\rVert_2 = O(m^{-5/4})`$ and $`\lVert\partial^2 u_2\rVert_2 = O(m^{-1/4})`$. Because the Gaussian packet $`f_0`$ has radial width $`m^{-1/2}`$, annular 1D trace embedding $`\sup_{r\ \mathrm{in\ the\ annulus}}\lVert u_2(r, \cdot, \cdot)\rVert_{L^2_{\phi,z}} \le C\lVert u_2\rVert_{H^1}`$ gains an extra $`m^{-1/4}`$ on the dangerous product $`u_2 \partial^2 f_0`$, suppressing all iterated quadratic contributions strictly to $`O(m^{-1}) = o(m^{-3/4})`$.
2. *Exact polarization-blind mixed cubic limit:* The surviving four-derivative quartic Lagrangian is $`\mathcal{L}_4 = \frac{1}{8}\lvert D_+ u\rvert^2 \lvert D_- u\rvert^2`$ ($`D_\pm = \partial_t \pm c\partial_\phi`$), independent of the relative polarization angle between $`p_+`$ and $`p_-`$, with **zero** limiting mixed cubic projection onto the orthogonal test $`p_\sigma^\perp`$. For every fixed $`n \ge 0`$ and $`M \ge 1`$,
```math
\lim_{m\to\infty} C_{\sigma n} = i\sigma D_n \sum_{j=0}^{M-1} e^{i\sigma 2\pi n B j}, \qquad D_n = \frac{c^2}{2}\frac{\int h^4}{\int h^2}\frac{\lvert\int H^2(v) e^{in B v}\,dv\rvert^2}{\int H^2}\,r_n, \qquad r_{2l+1} = 0, \qquad r_{2l} = \frac{(-1)^l\sqrt{(2l)!}}{\sqrt{2}\,4^l l!}.
```

**Theorem 9.2 (One-Signed Phase Delay, Detuning Asymmetry, and Irreducible Coherent Fourth-Radial-Mode Excitation; `RESONANCE.md`, `REJECTED.md`).**
1. *No bilateral resonance self-restoration at leading cubic order:* For equal nonzero launch amplitudes in the fixed phase convention and the fundamental radial mode ($`n = 0`$), $`D_0 > 0`$ shifts the fast carrier phase of each wave by a strictly one-signed delay $`s = D_0 \lambda^2/\pi > 0`$ per contact at mixed cubic order without rotating polarization. Both circular phase errors $`(d_1, d_2) = (B - \nu, B + \nu - 1/2)`$ shift equally to $`(d_1 - s, d_2 - s)`$, leaving their difference **identically invariant**:
```math
(d_2 - s) - (d_1 - s) = 2\nu - \frac{1}{2}.
```
Near $`\nu = 1/4`$ ($`\delta = \nu - 1/4`$, $`d_1 = -\frac{5}{2}\delta + O(\delta^2)`$, $`d_2 = -\frac{1}{2}\delta + O(\delta^2)`$), a sufficiently weak encounter shrinks both errors only for $`\delta < 0`$ (still obeying $`\max_i\lvert d_i - s\rvert \ge \lvert\delta\rvert`$ even at optimal $`s`$) and **enlarges** both for $`\delta > 0`$; at $`\delta = 0`$, any nonzero encounter introduces a common shift.
2. *Alternating $`n = 2`$ cancellation vs. coherent $`n = 4`$ excitation:* In the limiting mixed cubic coefficients at the exact linear return point $`\nu = 1/4`$ ($`B = 1/4`$), the $`n = 2`$ radial projection alternates sign on every contact and cancels identically for every even $`M`$, whereas the $`n = 4`$ projection accumulates coherently on every contact ($`i\sigma M D_4`$) above the universal narrow-envelope amplitude-coefficient floor
```math
\frac{D_4}{D_0} = \frac{\sqrt{6}}{16}\left\lvert\frac{\int H^2(v) e^{iv}\,dv}{\int H^2}\right\rvert^2 \ge \frac{\sqrt{6}}{16}\cos^2\eta > 0.
```
After `4` contacts ($`2`$ full orbits), the linear wave has returned in the high-frequency limit while the mixed $`n = 4`$ correction remains strictly nonzero and cannot be removed by overall time delay, polarization rotation, radial center shift ($`n = 1`$), or Gaussian width adjustment ($`n = 0, 2`$). Off resonance, the $`n = 4`$ amplitude follows the exact beat factor $`S_4(M) = \lvert\sin(4\pi M(B - 1/4))/\sin(4\pi(B - 1/4))\rvert`$ (no unbounded energy growth; long-time backreaction at $`M\lambda^2 = O(1)`$ remains `OPEN-477.1`).

### 9.2 Tier II — Verified Numerical Certificates (Tables 30–33)

*Preserved scope record (`packet_477/TEST.md`):* All `576` multi-encounter contact quadratures retain full fast phases without pre-averaging; their normalized discrepancy from Theorem 9.1 shrinks from `6.535e-4` (`m = 24`) to `6.206e-7` (`m = 96`) and `7.444e-10` (`m = 192`). The ratio `0.1483355412` at $`\nu = 1/4`$ is an amplitude-coefficient ratio (`D_4/D_0`), not a work fraction, and no direct 3D PDE evolution through `8` contacts was performed.

**Table 30 (Package 477 — 70-Digit `Decimal` Quartic Determinant Mixed Variation Across Polarization Angles (`coeff`)).**
*Confirms exact coefficient `4` for parallel test (`cross = 0`) and `0` (`<= 6.144e-31`) for orthogonal test (`cross = 1`) across all three relative polarization angles (`basis = 0, 1, 2`) and both directions $`\sigma = \pm 1`$. Audit maximum (`packet_477/raw/data.json`): `determinant` $`\le 6.144 \times 10^{-31}`$.*

| Dir. $`\sigma`$ | Basis | Cross | Quartic Coeff. |
|---:|---:|---:|---:|
| `-1` | `0` | `0` | `4` |
| `-1` | `0` | `1` | `0` |
| `-1` | `1` | `0` | `4` |
| `-1` | `1` | `1` | `6.144e-31` |
| `-1` | `2` | `0` | `4` |
| `-1` | `2` | `1` | `0` |
| `1` | `0` | `0` | `4` |
| `1` | `0` | `1` | `0` |
| `1` | `1` | `0` | `4` |
| `1` | `1` | `1` | `6.144e-31` |
| `1` | `2` | `0` | `4` |
| `1` | `2` | `1` | `0` |

**Table 31 (Package 477 — Radial Hermite Overlap Integrals $`r_n = \int G_n G_0^3 / \int G_0^2`$ (`radial`)).**
*Odd modes vanish identically; even modes match $`r_{2l} = (-1)^l\sqrt{(2l)!}/(\sqrt{2}\,4^l l!)`$ (`r_0 = 0.7071067812`, `r_2 = -0.25`, `r_4 = 0.1082531755`, `r_6 = -0.04941058844`). Axial bump ratio `zratio = 0.7806075916`. Audit maxima (`packet_477/raw/data.json`): `radial` $`\le 1.111 \times 10^{-16}`$, `z` $`\le 6.551 \times 10^{-15}`$.*

| Mode $`n`$ | Radial Overlap $`r_n`$ |
|---:|---:|
| `0` | `0.7071067812` |
| `1` | `0` |
| `2` | `-0.25` |
| `3` | `0` |
| `4` | `0.1082531755` |
| `5` | `0` |
| `6` | `-0.04941058844` |

**Table 32 (Package 477 — Multi-Encounter Mixed Cubic Projections at $`m = 192, N = 1536, \sigma = +1, \alpha_1 = 0`$ (`contacts` slice)).**
*At $`\nu = 0.25`$, $`\mathrm{Im}\,C_{+0}`$ grows linearly (`0.1212625902`, `0.2425251803`, `0.4850503605`, `0.970100721`), $`n = 2`$ cancels for even $`M`$ (`-0.04253625505` at $`M = 1`$ vs. `<= 3.247e-11` at $`M = 2, 4, 8`$), and $`n = 4`$ accumulates coherently (`0.01798755194`, `0.03597510388`, `0.07195020774`, `0.1439004155`; ratio `0.1483355412 >= 0.1148198317`). Off resonance at $`M = 4, n = 4`$, the real part flips sign (`-0.03446147935 + 0.05627507546i` at $`\nu = 0.24`$ vs. `+0.03603598899 + 0.05457866665i` at $`\nu = 0.26`$). Audit maxima (`packet_477/raw/data.json`): `invariant` $`\le 5.552 \times 10^{-17}`$, `beat` $`\le 5.727 \times 10^{-10}`$, `alternating` $`\le 3.247 \times 10^{-11}`$, `accumulation` $`\le 7.950 \times 10^{-12}`$.*

| $`\nu`$ | Mode $`n`$ | Contacts $`M`$ | $`\mathrm{Re}\,C_{+n}`$ | $`\mathrm{Im}\,C_{+n}`$ |
|---:|---:|---:|---:|---:|
| `0.24` | `0` | `1` | `-4.092437681e-18` | `0.1216049259` |
| `0.24` | `0` | `2` | `-4.41952764e-11` | `0.2432098517` |
| `0.24` | `0` | `4` | `6.604888308e-12` | `0.4864197033` |
| `0.24` | `0` | `8` | `9.646869723e-12` | `0.9728394066` |
| `0.24` | `2` | `1` | `1.348669625e-18` | `-0.04261599599` |
| `0.24` | `2` | `2` | `-0.007761829409` | `-0.0007128085681` |
| `0.24` | `2` | `4` | `-0.01475338413` | `-0.00415842233` |
| `0.24` | `2` | `8` | `-0.02294010105` | `-0.01711729905` |
| `0.24` | `4` | `1` | `-6.062947526e-19` | `0.01796997748` |
| `0.24` | `4` | `2` | `-0.006436405476` | `0.0347477239` |
| `0.24` | `4` | `4` | `-0.03446147935` | `0.05627507546` |
| `0.24` | `4` | `8` | `-0.09405386934` | `0.02793385577` |
| `0.25` | `0` | `1` | `-5.305818961e-18` | `0.1212625902` |
| `0.25` | `0` | `2` | `-4.468027933e-11` | `0.2425251803` |
| `0.25` | `0` | `4` | `-2.219260818e-18` | `0.4850503605` |
| `0.25` | `0` | `8` | `-1.889241427e-17` | `0.970100721` |
| `0.25` | `2` | `1` | `1.796089188e-18` | `-0.04253625505` |
| `0.25` | `2` | `2` | `-5.236366894e-12` | `-2.562624418e-11` |
| `0.25` | `2` | `4` | `1.363328834e-17` | `-6.938893904e-18` |
| `0.25` | `2` | `8` | `3.334385964e-17` | `-6.938893904e-18` |
| `0.25` | `4` | `1` | `-7.972682341e-19` | `0.01798755194` |
| `0.25` | `4` | `2` | `2.291538863e-12` | `0.03597510388` |
| `0.25` | `4` | `4` | `2.728231838e-17` | `0.07195020774` |
| `0.25` | `4` | `8` | `1.207441509e-16` | `0.1439004155` |
| `0.26` | `0` | `1` | `-4.071635388e-18` | `0.1209582013` |
| `0.26` | `0` | `2` | `-4.480209731e-11` | `0.2419164026` |
| `0.26` | `0` | `4` | `-1.039090252e-11` | `0.4838328049` |
| `0.26` | `0` | `8` | `-2.293676383e-11` | `0.9676656098` |
| `0.26` | `2` | `1` | `1.50604247e-18` | `-0.04246964375` |
| `0.26` | `2` | `2` | `0.008209092126` | `-0.0008009331303` |
| `0.26` | `2` | `4` | `0.01550097345` | `-0.004655690479` |
| `0.26` | `2` | `8` | `0.02327398657` | `-0.01885202447` |
| `0.26` | `4` | `1` | `-5.041766457e-19` | `0.01801061821` |
| `0.26` | `4` | `2` | `0.006831350556` | `0.03467540197` |
| `0.26` | `4` | `4` | `0.03603598899` | `0.05457866665` |
| `0.26` | `4` | `8` | `0.0911369259` | `0.01934643555` |

**Table 33 (Package 477 — Convergence and Phase-Invariance Summary Across All `576` Multi-Encounter Contact Quadratures (`contacts`)).**
*Grouped across all `8` pairs of `(m, N, phase)` (`72` rows each, covering $`\nu \in \{0.24, 0.25, 0.26\}`$, $`\sigma = \pm 1`$, $`n \in \{0, 2, 4\}`$, $`M \in \{1, 2, 4, 8\}`$). Audit maxima (`packet_477/raw/data.json`): `projection m=24` $`\le 6.535 \times 10^{-4}`$, `projection m=96` $`\le 6.206 \times 10^{-7}`$, `projection m=192` $`\le 7.444 \times 10^{-10}`$, `double grid` $`\le 3.332 \times 10^{-16}`$, `input phase` $`\le 1.574 \times 10^{-10}`$.*

| $`m`$ | Nodes $`N`$ | Phase $`\alpha_1`$ | Rows | Max Norm. Err. | $`\lvert\mathrm{Im}\,C_0\rvert_{8}`$ | $`\lvert C_2\rvert_{8}`$ | $`\lvert\mathrm{Im}\,C_4\rvert_{8}`$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `24` | `96` | `0` | `72` | `0.0006534784954` | `0.9701008202` | `7.436871535e-10` | `0.1439004107` |
| `24` | `96` | `0.71` | `72` | `0.0004359883779` | `0.9701008169` | `7.436871877e-10` | `0.1439004109` |
| `96` | `384` | `0` | `72` | `6.205072975e-07` | `0.970100721` | `8.618134869e-15` | `0.1439004155` |
| `96` | `384` | `0.71` | `72` | `4.139703944e-07` | `0.970100721` | `8.644910968e-15` | `0.1439004155` |
| `192` | `768` | `0` | `72` | `7.443123033e-10` | `0.970100721` | `3.401351041e-17` | `0.1439004155` |
| `192` | `768` | `0.71` | `72` | `4.965688266e-10` | `0.970100721` | `4.536275328e-17` | `0.1439004155` |
| `192` | `1536` | `0` | `72` | `7.443123033e-10` | `0.970100721` | `3.405820348e-17` | `0.1439004155` |
| `192` | `1536` | `0.71` | `72` | `4.965688173e-10` | `0.970100721` | `1.940136339e-17` | `0.1439004155` |

---

## 10. Structural Synthesis Across Packages 470–477

Uniting Packages `470–477` establishes three interlocking structural themes across the unmodified pure-root action $`\mathcal{L}_0 = 1 - \sqrt{D}`$:

1. **Global-budget ambiguity vs. local/relational observables (§§2–5):** Across four distinct settings, global conserved totals ($`E, Q, P, \tau`$, and even spatial angular momentum or mean squared radius) fail to determine local core structure or internal dynamics. On slow helical degree-1 columns (§2), distant outer rings match $`E,Q,P_z`$ and axial angular momentum exactly while retaining distinct limiting half-work radii `1` and `2`, whereas under axial equivariance the logarithmic annulus observable $`\mathcal{A}_\kappa(\tau)`$ reads the slow harmonic core scale directly (up to the $`\nu = 0`$ collapse alternative). On exact planar rotor backgrounds (§3), two opposite-charge neutral releases share identical transit clocks and residual rotor phase mod $`2\pi`$, yet are separated unambiguously by the launch-side-independent first available-work moment $`\mathcal{M} = -a c Q_* C_{\mathrm{p}}`$ (while total-energy moment vanishes identically). On flat 2-tori (§4), phase-matched Weierstrass strips share identical $`E/M`$ and $`P/M`$ while concentration suppresses shear transfer $`\mathcal{A}(m)`$ toward zero (even though on locally saturated data every non-constant smooth velocity field on $`T^2`$ forces strictly nonzero second-order transfer). On axially periodic 3D columns (§5), shifting and breathing columns match $`E, P_z, \tau = 0`$, axial angular momentum, and mean $`r^2`$ identically, yet exact work-label return along $`p/e`$ holds for a positive work measure in the saturated class at an integer period precisely for rigid translations with rational cycle-to-period ratio.
2. **Curvature activation, uniform wake survival, and forced partial work repayment (§§6–7):** At positive transverse density, closing a straight saturated degree-1 column into a curved tube forces strictly positive direction-optimized residual acceleration $`\mathcal{D}''(0) = \lvert\kappa\rvert^2 4\lambda K/(e H)`$ whenever $`\kappa \neq 0, K > 0`$ (maximal at zero axial stress for fixed work density and curvature), and releasing two localized bends from rest produces a sign-reversing post-passage aspect strain $`S_{12}`$ on the axis whose Bessel-kernel persistence spans an interval $`[2\delta, T_0]`$ with upper endpoint independent of pulse width $`\delta`$. On a separate short $`z`$-periodic open-plane column with exact positive decomposition $`E_{\mathrm{ex}} = E_{\mathrm{shift}} + E_{\mathrm{shape}}`$, continuous radial spectral dispersion forces $`F(\tau)`$ to overshoot $`F_\infty`$ and turn downward — proving analytically that repeated unforced encounters return a strictly positive fraction of accumulated shape work (`~20.51%` in the symmetric bump benchmark) back into shift motion in the sequential limits of Theorem 7.2. The leading exchange is orientation independent. At fixed $`h`$, the obstruction to bounded periodic second variations uses $`\widehat f(\pi)\widehat g(\pi)I(2\pi/h)\ne0`$.
3. **Cross-colour orbital return vs. single-colour obstructions and cubic detuning limits (§§8–9):** In open 3D space without axial identification, constant-colour null rays are straight lines and the scaled regularity and separation regime of Theorem 8.1 on oddly linked rest-start small cores must fail before re-encounter. Bypassing single-colour paths via transverse cross-colour motion on a radially confining static circle ($`0 < R^2 < 4/27`$) achieves arbitrarily close to `100%` linear probe-work return above oriented area on compact $`\lvert H\rvert = 1`$ (and identically $`H = 0`$) Hopf cores over any fixed finite horizon, with double-stop commensurability in the high-frequency limit at $`\nu = 1/4`$ ($`A_* = -1/4, B = 1/4`$; `j = 2` orthogonal quarter-shifted stop, `j = 4` full pattern restoration, correcting an initial extra-$`F_*`$ error). At the first surviving nonlinear order (mixed cubic amplitude Taylor derivatives at fixed $`M`$, then $`m \to \infty`$), for equal launch amplitudes and the narrow envelopes of §9, the polarization-angle-independent quartic action produces a one-signed fast-phase delay that leaves $`d_2 - d_1 = 2\nu - 1/2`$ invariant (ruling out bilateral self-locking at this order) while coherently exciting the irreducible fourth radial Hermite mode ($`D_4/D_0 \ge (\sqrt{6}/16)\cos^2\eta > 0`$) precisely at the linear return point $`\nu = 1/4`$.

---

## 11. Tier III — Unified Exclusion & `OPEN` Ledger (Packages 470–477)

All `30` open mathematical problems sealed verbatim in `packet_470..477/OPEN.md` (`4 + 4 + 4 + 3 + 3 + 4 + 4 + 4 = 30`) are preserved without overclaiming closure, alongside the explicit exclusion boundaries recorded in `packet_470..477/REJECTED.md` (no finite-work attainment of $`E - 4\pi = \lvert k Q\rvert`$, no proof of an eternal fixed-cutoff helical horizon, and no core-size determination from global budgets alone in §2; no excess charge in the phase-shifted middle, no total-energy moment shift, and no global 3D pointwise-neutral winding mechanism in §3; no attainment of the $`n = 1`$ torus infimum, no long-time suppression from early concentration smallness, and no distant interaction law from pre-contact self-response in §4; no forced $`\tau = 0`$ from periodicity alone, no compact 3D loop closure, and no positive-measure work return under shape change in §5; no second-order rest-slice curvature residual beyond frame rotation, no proof of full-loop return or periodic renewal in §6; no full-loop re-contact established on the closed tube, no complete reset at the leading shape order for fixed encounter count, and no proof of fixed-amplitude infinite-time validity in §7; no single-colour curved null geodesic, no linking-caused return, and no $`j = 1232`$ stop at $`\nu = 3/11`$ in §8; and no bilateral detuning self-correction at leading mixed cubic order, no return of shape from $`n = 2`$ cancellation, and no long-time $`M\lambda^2 = O(1)`$ locking theorem in §9).

**Table 34 (Unified `30`-Item `OPEN` Ledger Across Packages `470–477`).**
*Every row binds verbatim to its bundled `packet_<NNN>/OPEN.md` source inside `PAPER_CX_PRIMARY_INPUTS.zip` and carries status `OPEN`.*

| Open ID | Pkg | Unresolved Pure-PDE Problem | Archive Source | Status |
|---|---:|---|---|---|
| `OPEN-470.1` | 470 | For $`\nu \neq 0, \lvert\nu\rvert \neq 1`$, prove a common slow smoothness horizon or identify what regularity loss can occur without disappearance of the measured core (the Gronwall estimate does not bound higher derivatives). | `packet_470/OPEN.md` | OPEN |
| `OPEN-470.2` | 470 | At $`\nu = 0`$, identify the shorter scale emerging near $`\tau = \pi/2`$ and determine whether the first focus admits smooth passage at finite $`\kappa`$ by tracking work-fraction radii, the annular coefficient, and the residual density simultaneously. | `packet_470/OPEN.md` | OPEN |
| `OPEN-470.3` | 470 | Remove transverse axial equivariance in recovering core size from the logarithmic bound, allowing a moving core center and separating rigid translation from genuine scale loss. | `packet_470/OPEN.md` | OPEN |
| `OPEN-470.4` | 470 | Independent future free-evolution test at $`0 < \lvert\nu\rvert < 1`$: check whether at $`\tau = \pi/2`$ one observes $`R_{1/2}/\lvert A_0\rvert \to \lvert\nu\rvert`$ together with a quarter-turn rotation of the annular readout in the sign of $`\nu`$ and exchange of kinetic and helical excess shares. | `packet_470/OPEN.md` | OPEN |
| `OPEN-471.1` | 471 | At finite out-of-plane deviation from the equator (where additive separated increments no longer apply, though the first-moment balance persists), determine whether the interaction first work moment remains independent of probe launch side. | `packet_471/OPEN.md` | OPEN |
| `OPEN-471.2` | 471 | Determine whether a compact 3D preparation without a distant opposite turn can create a comparable separated charge sign from pointwise neutrality via free passage through a pole (global flat-line winding transfer is ruled out). | `packet_471/OPEN.md` | OPEN |
| `OPEN-471.3` | 471 | At a fixed rotor background, find a spatially slow separation mechanism with finite total momentum outside the exact equatorial family, or prove an obstruction to it (here separation speed is fixed by the rotor). | `packet_471/OPEN.md` | OPEN |
| `OPEN-471.4` | 471 | Independent future planar test at $`W = 16, P = 0, m_w = \pm 1`$: vary probe launch distance and zero-charge-half shape at fixed half-work $`C_{\mathrm{p}}`$ to verify equal transit delays `8` and invariant normalized work moment $`\mathcal{M}/C_{\mathrm{p}} = \mp a c \pi`$ at arbitrary separation. | `packet_471/OPEN.md` | OPEN |
| `OPEN-472.1` | 472 | Determine the evolution at fixed $`t/\ell`$ when internal moduli of each cell's holomorphic map also vary, and whether the strip transfer coefficient $`\mathcal{A}(m)`$ survives free internal reconfiguration. | `packet_472/OPEN.md` | OPEN |
| `OPEN-472.2` | 472 | Determine whether a uniform smoothness horizon of order $`\ell`$ holds under bounded initial cell energy density, and identify the primary regularity-loss mechanism under concentration. | `packet_472/OPEN.md` | OPEN |
| `OPEN-472.3` | 472 | Construct a nonzero mixed post-contact response between disjoint strips while separating measurement nonlinearity from genuine solution change, and determine its dependence on relative branch-point arrangement. | `packet_472/OPEN.md` | OPEN |
| `OPEN-472.4` | 472 | Extend the global torus shear alternative to weak limits whose velocity field is defined only on the support of the work measure (the determinant integral currently uses a smooth field on the entire torus). | `packet_472/OPEN.md` | OPEN |
| `OPEN-473.1` | 473 | At small positive integrated stress defect $`H`$, determine how long an individual colour's work-flow period can be tracked once $`p/e`$ trajectories no longer preserve $`N`$, controlling branch-point neighborhoods. | `packet_473/OPEN.md` | OPEN |
| `OPEN-473.2` | 473 | Determine whether exact return of a positive work fraction can occur alongside shape variation at strictly positive mean axial stress defect, especially at zero total axial momentum. | `packet_473/OPEN.md` | OPEN |
| `OPEN-473.3` | 473 | Determine how much of the correlation decay survives tail modification and replacement of periodic $`z`$ by a finite curved closed loop, and how to distinguish persistence of initial preparation from recovery after perturbation. | `packet_473/OPEN.md` | OPEN |
| `OPEN-474.1` | 474 | Determine the duration and spatial fate of the mixed two-bend wake on time scales comparable to the cross-sectional core size (beyond two pulse widths after center crossing). | `packet_474/OPEN.md` | OPEN |
| `OPEN-474.2` | 474 | When one or both bend profile integrals $`M_f, M_g`$ vanish, identify the next surviving mixed order after front passage that alters genuine work flux. | `packet_474/OPEN.md` | OPEN |
| `OPEN-474.3` | 474 | Determine whether a late mixed wake can renew a measurable share of neighboring-segment motion after a complete circuit around a finite free closed loop, controlling transverse escape and axis motion without axial periodicity. | `packet_474/OPEN.md` | OPEN |
| `OPEN-475.1` | 475 | Determine whether a free finite closed loop exists on which the next genuine encounter arrives before significant longitudinal path change, balancing curvature cost, encounter frequency drift, and transverse escape. | `packet_475/OPEN.md` | OPEN |
| `OPEN-475.2` | 475 | Identify the joint scaling of amplitude, period, and encounter count on which the input shift spectra themselves deform, controlling error accumulation to decide whether partial repayment continues for fixed finite-amplitude launches. | `packet_475/OPEN.md` | OPEN |
| `OPEN-475.3` | 475 | Determine whether the first orientation-dependent effect beyond cubic endpoint stripping produces a restoring torque, and how it competes with continuous-spectrum outflow when relative orientation shifts between contacts. | `packet_475/OPEN.md` | OPEN |
| `OPEN-475.4` | 475 | For zero-integral profiles where every $`c_n = 0`$ (leaving the exact spectral sum nonzero while the $`N h^2`$ scaling loses resolution), establish the appropriate distinct limit order. | `packet_475/OPEN.md` | OPEN |
| `OPEN-476.1` | 476 | Determine whether a closed transport path along a regular colour fibre can be achieved via a collective perturbation allowing transitions between nearby colours (single-colour null rays are straight and small uniform rest cores obey the fold obstruction). | `packet_476/OPEN.md` | OPEN |
| `OPEN-476.2` | 476 | For a single fixed compact preparation, estimate the leakage horizon from longitudinal dispersion, outer radial escape, and arrival of far-arc reconfiguration (the current construction grows domain size $`L`$ with the target horizon $`T`$). | `packet_476/OPEN.md` | OPEN |
| `OPEN-476.3` | 476 | At $`\nu = 1/4`$ (where linear return alternates polarizations), determine the first mixed nonlinear work transfer between counter-orbiting packets after subtracting linear return and whether it alters detuning (initiated in Package `477`). | `packet_476/OPEN.md` | OPEN |
| `OPEN-476.4` | 476 | Determine the minimal initial velocity inhomogeneity $`D_0`$ compatible with preserving fibre separation through the encounter horizon at bounded force integral $`J`$ (the fold bound is necessary; sufficiency is unknown). | `packet_476/OPEN.md` | OPEN |
| `OPEN-477.1` | 477 | Derive the coupled long-time evolution of excited radial modes ($`n \equiv 0 \pmod 4`$ at $`\nu = 1/4`$) and the fundamental wave in the joint regime $`M\lambda^2 = O(1)`$, controlling error accumulation and longitudinal spreading. | `packet_477/OPEN.md` | OPEN |
| `OPEN-477.2` | 477 | Quantify the $`O(1/m)`$ envelope-center arrival shift and determine how much of the common fast-phase delay disappears when referenced to the moving envelope center using next-order sideband frequencies. | `packet_477/OPEN.md` | OPEN |
| `OPEN-477.3` | 477 | Determine whether a returning multi-mode radial profile with nonzero higher Hermite components can absorb the $`n = 4`$ excitation into adjusted eigenfrequencies, and test its stability against unknown detuning. | `packet_477/OPEN.md` | OPEN |
| `OPEN-477.4` | 477 | Establish the joint quantitative region of $`m`$, amplitudes $`\lambda_\pm`$, and detuning $`\delta`$ where the cubic delay and $`n = 4`$ excitation are observable in a single finite-amplitude evolution without extracting amplitude Taylor derivatives. | `packet_477/OPEN.md` | OPEN |

---
